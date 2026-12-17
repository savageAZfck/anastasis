#!/usr/bin/env bash
# ANASTASIS — Phase 17 proof harness: on-chip ANE force-field training +
# reversible revtrain unlearning pair.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

COYOTE="${COYOTE:-}"
if [ -z "$COYOTE" ] || ! command -v "$COYOTE" >/dev/null 2>&1; then
  if command -v coyote-apple >/dev/null 2>&1; then
    COYOTE="$(command -v coyote-apple)"
  elif [ -x "$HOME/coyote-apple/target/release/coyote-apple" ]; then
    COYOTE="$HOME/coyote-apple/target/release/coyote-apple"
  else
    echo "error: coyote-apple not found. Set COYOTE=/path/to/coyote-apple" >&2
    exit 2
  fi
fi
export COYOTE
export PATH="$(dirname "$COYOTE"):$HOME/.cargo/bin:$PATH"

MIL_SPEC_DIR="${MIL_SPEC_DIR:-$HOME/mil_spec}"
if [ ! -d "$MIL_SPEC_DIR/crates/mil_infer" ]; then
  echo "error: mil_infer not found under $MIL_SPEC_DIR. Set MIL_SPEC_DIR=/path/to/mil_spec" >&2
  exit 2
fi
if ! command -v cargo >/dev/null 2>&1; then
  echo "error: cargo not found. Put cargo on PATH" >&2
  exit 2
fi

BUILDER="tools/ane_build/target/release/anastasis-ane-build"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis17.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

echo "anastasis — Phase 17 harness (on-chip ANE force-field training + revtrain)"
echo "engine: $COYOTE"
echo "mil_spec: $MIL_SPEC_DIR"

# --- 1. builder builds clean (no CoreML) --------------------------------------
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in \
  > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the HWX graph builder builds (release)"
else
  bad "the HWX graph builder failed to build"
  tail -30 "$TMP/cargo.log" >&2 || true
fi
grep -q 'mil_infer' tools/ane_build/Cargo.toml && ok "mil_infer is the graph runtime dependency" || bad "mil_infer missing from Cargo.toml"
if grep -qi 'coreml' tools/ane_build/Cargo.toml; then
  bad "CoreML dependency found in builder manifest"
else
  ok "no CoreML dependency in the builder manifest"
fi

# --- 2. single-source generator + reversible training program -----------------
rustc -O tools/gen_fftrain.rs -o "$TMP/gen_fftrain" >"$TMP/gen_build.log" 2>&1
if [ $? -eq 0 ]; then ok "tools/gen_fftrain.rs builds from tools/ff.rs"; else bad "gen_fftrain failed to build"; tail -20 "$TMP/gen_build.log" >&2 || true; fi
mkdir -p "$TMP/genroot/src" "$TMP/genroot/examples"
(cd "$TMP/genroot" && "$TMP/gen_fftrain") >"$TMP/gen.log" 2>&1
contains "generator reports the 8-step reversible schedule" "steps=8" "$TMP/gen.log"
if cmp -s "$TMP/genroot/src/ff_revtrain.cy" src/ff_revtrain.cy; then
  ok "src/ff_revtrain.cy is byte-identical to the generator output"
else
  bad "src/ff_revtrain.cy drifted from tools/gen_fftrain.rs"
fi
if cmp -s "$TMP/genroot/examples/ff_revtrain_grads.txt" examples/ff_revtrain_grads.txt; then
  ok "examples/ff_revtrain_grads.txt is byte-identical to the generator output"
else
  bad "examples/ff_revtrain_grads.txt drifted from the generator"
fi
contains "the generated schedule carries the birth gains" "birth 4 -3 2 1" examples/ff_revtrain_grads.txt

"$COYOTE" check src/ff_revtrain.cy >"$TMP/check.log" 2>&1
if [ $? -eq 0 ]; then ok "src/ff_revtrain.cy typechecks"; else bad "src/ff_revtrain.cy failed check"; tail -15 "$TMP/check.log" >&2 || true; fi
contains "the reversible step is sgd_step (rev host fn)" "rev host fn sgd_step" src/ff_revtrain.cy
if grep -q 'uncall sgd_step' src/ff_revtrain.cy; then ok "the program uses uncall sgd_step for unlearning"; else bad "missing uncall sgd_step"; fi

# --- 3. revcheck + revtrain ---------------------------------------------------
"$COYOTE" revcheck src/ff_revtrain.cy >"$TMP/revcheck.log" 2>&1
contains "revcheck reports max|Δ| 0.000000" "max|Δ| 0.000000" "$TMP/revcheck.log"
contains "revcheck passes inv∘f = id" "inv∘f = id on every rev pair" "$TMP/revcheck.log"

"$COYOTE" revtrain src/ff_revtrain.cy --steps 16 --json >"$TMP/revtrain.json" 2>&1
contains "revtrain verdict is pass" '"verdict":"pass"' "$TMP/revtrain.json"
contains "revtrain emits zero garbage bits" '"garbage_bits":0' "$TMP/revtrain.json"
contains "revtrain has max_diff 0.0" '"max_diff":0.0' "$TMP/revtrain.json"
contains "revtrain reports 16 steps" '"steps":16' "$TMP/revtrain.json"
"$COYOTE" revtrain src/ff_revtrain.cy --steps 16 >"$TMP/revtrain.log" 2>&1
contains "revtrain recovers the chain bit-exact" "recovered bit-exact" "$TMP/revtrain.log"
contains "revtrain chain emits zero garbage bits" "garbage 0 bits" "$TMP/revtrain.log"

"$COYOTE" run src/ff_revtrain.cy --cpu >"$TMP/run.log" 2>&1
contains "the training run reaches the trained gains" "trained -1 -2 3 1" "$TMP/run.log"
contains "uncall restores the birth gains" "recovered 1" "$TMP/run.log"
contains "the birth gains are 4 -3 2 1" "birth 4 -3 2 1" "$TMP/run.log"
contains "a tampered final gain is detected" "tamper_detected 1" "$TMP/run.log"

# --- 4. on-chip ANE HWX training ----------------------------------------------
"$BUILDER" train "$TMP/hwx1" 8 >"$TMP/train1.log" 2>&1
TRAIN_RC=$?
if [ $TRAIN_RC -eq 0 ]; then
  ok "anastasis-ane-build train runs 8 steps on ANE HWX/e5rt"
else
  bad "ANE training failed"
  tail -30 "$TMP/train1.log" >&2 || true
fi
"$BUILDER" train "$TMP/hwx2" 8 >"$TMP/train2.log" 2>&1
if cmp -s "$TMP/train1.log" "$TMP/train2.log"; then
  ok "two fresh ANE training builds produce identical receipts"
else
  bad "ANE training receipts are not deterministic"
fi

contains "8 ANE steps complete" "steps_done 8" "$TMP/train1.log"
contains "loss decreases" "loss_ratio 0.035027" "$TMP/train1.log"
contains "the live state is 4 MiB" "live_state_bytes 4194304" "$TMP/train1.log"
contains "the live state is constant across steps" "live_state_constant 1" "$TMP/train1.log"
contains "mutable runtime weight buffers are used" "mutable_weight_buffers 1" "$TMP/train1.log"
contains "execution is direct HWX/e5rt" "hw_execution e5rt" "$TMP/train1.log"
contains "no CoreML is used" "coreml_used 0" "$TMP/train1.log"
contains "restoring birth weights reproduces the output bit-for-bit" "unlearning_restored 1" "$TMP/train1.log"
contains "the checksum verifier accepts the restore" "checksum_verified 1" "$TMP/train1.log"

LIVE_STEPS="$(grep -c 'live_bytes 4194304' "$TMP/train1.log")"
if [ "$LIVE_STEPS" -eq 8 ]; then ok "all 8 training steps report exactly 4 MiB live state"; else bad "live_bytes line count $LIVE_STEPS (expected 8)"; fi
if grep -q '^loss_initial 0.17579049$' "$TMP/train1.log" && grep -q '^loss_final 0.00615733$' "$TMP/train1.log"; then
  ok "measured loss falls from 0.17579049 to 0.00615733"
else
  bad "measured loss receipt mismatch"
fi
INIT_CS="$(awk '$1=="weight_checksum_0"{print $2}' "$TMP/train1.log")"
REST_CS="$(awk '$1=="restored_weights_checksum"{print $2}' "$TMP/train1.log")"
FIN_CS="$(awk '$1=="weight_checksum_final"{print $2}' "$TMP/train1.log")"
if [ -n "$INIT_CS" ] && [ "$INIT_CS" = "$REST_CS" ]; then
  ok "birth weight checksum matches restored weight checksum ($INIT_CS)"
else
  bad "weight checksum restore mismatch ($INIT_CS vs $REST_CS)"
fi
if [ -n "$INIT_CS" ] && [ -n "$FIN_CS" ] && [ "$INIT_CS" != "$FIN_CS" ]; then
  ok "the trained weight checksum changed ($INIT_CS -> $FIN_CS)"
else
  bad "trained weight checksum did not change"
fi
if [ -f "$TMP/hwx1/graph_train.mil" ] && grep -q 'matmul' "$TMP/hwx1/graph_train.mil"; then
  ok "the emitted MIL graph uses on-chip matmul forward/adjoint ops"
else
  bad "MIL training graph missing or lacks matmul"
fi
if grep -qi 'coreml' "$TMP/hwx1/graph_train.mil"; then bad "CoreML mentioned in training graph"; else ok "training graph contains no CoreML references"; fi

# --- 5. no Python / external ML framework in the simulation path ---------------
if grep -qE 'python|coremltools|torch|jax' src/ff_revtrain.cy tools/gen_fftrain.rs tools/ane_build/src/main.rs; then
  bad "Python or external ML framework referenced in core"
else
  ok "no Python or external ML framework in the training core"
fi

# Cleanup stray generator binary path is in TMP only.
echo
if [ "$FAIL" -eq 0 ]; then
  echo "✓ Phase 17 harness passed ($PASS checks)"
  exit 0
else
  echo "✗ Phase 17 harness failed ($FAIL failed, $PASS passed)"
  exit 1
fi
