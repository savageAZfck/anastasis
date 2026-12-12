#!/usr/bin/env bash
# ANASTASIS — Phase 12 proof harness (direct-ANE tensor MD step).
#
# The packed tensor step compiles to HWX Mach-O graphs (mil_spec
# compile_graph + e5rt) and executes directly on the Apple Neural
# Engine — no CoreML anywhere in the loop. Dense incidence matmuls
# (G @ pos displacements, S @ impulses scatter) run as fp16 tensor-core
# ops on split integer chunks: every operand and every ANE output is
# an integer below fp16's exact ceiling (2048), recombined host-side
# in exact i64, so the silicon trajectory must match the Coyote
# integer reference bit-for-bit. Proves, fail-closed:
#   1. the Rust graph builder and the Coyote reference tool build clean;
#   2. the emitted graphs are portable .mil + fp16 blobs (relative
#      paths), byte-identical on rebuild;
#   3. intermediates stay inside the measured exact domain
#      (max partial force sum 2712 << 2^24; chunk asserts < 2048);
#   4. direct-ANE execution reproduces the 16-step reference
#      trajectory bit-for-bit (batch-1 and batch-256 lanes);
#   5. no Python or external scientific library is used anywhere.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

COYOTE="${COYOTE:-}"
if [ -z "$COYOTE" ]; then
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

HWX="models/hwx"
BUILDER="tools/ane_build/target/release/anastasis-ane-build"
DATA="examples/offlattice_tensor_data.txt"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis12.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

ok_if() {
  local label="$1"; shift
  if "$@" >/dev/null 2>&1; then ok "$label"; else bad "$label"; fi
}

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

echo "anastasis — Phase 12 harness (direct-ANE tensor MD step, HWX/e5rt)"
echo "engine: $COYOTE"
echo "mil_spec: $MIL_SPEC_DIR"

# --- 1. builder and reference tool build clean --------------------------------
ok_if "tools/tensor_ref.cy typechecks" "$COYOTE" check tools/tensor_ref.cy
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in \
  > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the HWX graph builder builds (release)"
else
  bad "the HWX graph builder failed to build"
  tail -30 "$TMP/cargo.log" >&2 || true
fi
ok_if "the builder binary exists" test -x "$BUILDER"

# --- 2. Coyote reference trajectory + exactness domain -------------------------
"$COYOTE" run tools/tensor_ref.cy --cpu >"$TMP/ref.log" 2>&1
contains "the reference reports 20 residues" "residues 20" "$TMP/ref.log"
contains "the reference reports 87 force terms" "force_terms 87" "$TMP/ref.log"
contains "the reference runs 16 steps" "steps 16" "$TMP/ref.log"
contains "the reference succeeds" "result ok" "$TMP/ref.log"
n_state="$(grep -c '^state ' "$TMP/ref.log")"
if [ "$n_state" -eq 120 ]; then
  ok "the reference prints the full 120-lane final state"
else
  bad "the reference printed $n_state state lanes (expected 120)"
fi
grep '^state ' "$TMP/ref.log" > "$TMP/ref_state.txt"
ref_max_abs="$(awk '$1 == "max_abs_state" { print $2; exit }' "$TMP/ref.log")"
ref_max_partial="$(awk '$1 == "max_partial_sum" { print $2; exit }' "$TMP/ref.log")"
if [ -n "$ref_max_abs" ] && [ "$ref_max_abs" -lt 12000 ]; then
  ok "reference max |state| $ref_max_abs is inside the split-chunk domain"
else
  bad "reference max |state| $ref_max_abs outside the split-chunk domain"
fi
if [ -n "$ref_max_partial" ] && [ "$ref_max_partial" -lt 16777216 ]; then
  ok "reference max partial force sum $ref_max_partial is inside the fp32 exact domain"
else
  bad "reference max partial force sum $ref_max_partial outside the fp32 exact domain"
fi

# --- 3. HWX graphs: build, structure, byte-identical rebuild -------------------
if "$BUILDER" build "$DATA" "$HWX" >"$TMP/build.log" 2>&1; then
  ok "the builder emits the ANE graphs from the packed data"
else
  bad "the builder failed to emit the graphs"
  tail -20 "$TMP/build.log" >&2 || true
fi
contains "the builder read all 87 terms" "terms=87" "$TMP/build.log"
for f in graph_a.mil graph_b.mil g.bin s.bin; do
  ok_if "$HWX/$f exists" test -f "$HWX/$f"
done
n_mm_a="$(grep -c 'matmul(x =' "$HWX/graph_a.mil")"
if [ "$n_mm_a" -eq 6 ]; then
  ok "graph A carries 6 displacement matmuls (3 coords x hi/lo chunks)"
else
  bad "graph A carries $n_mm_a matmuls (expected 6)"
fi
n_mm_b="$(grep -c 'matmul(x =' "$HWX/graph_b.mil")"
if [ "$n_mm_b" -eq 9 ]; then
  ok "graph B carries 9 scatter matmuls (3 coords x 3 chunks)"
else
  bad "graph B carries $n_mm_b matmuls (expected 9)"
fi
contains "graph A references its blob relatively" 'BLOBFILE(path = string("g.bin")' "$HWX/graph_a.mil"
contains "graph B references its blob relatively" 'BLOBFILE(path = string("s.bin")' "$HWX/graph_b.mil"
if "$BUILDER" build "$DATA" "$TMP/hwx_rebuild" >"$TMP/rebuild_build.log" 2>&1; then
  ok "the graphs rebuild into a clean directory"
else
  bad "the graph rebuild failed"
  tail -14 "$TMP/rebuild_build.log" >&2 || true
fi
for f in graph_a.mil graph_b.mil g.bin s.bin; do
  if cmp -s "$HWX/$f" "$TMP/hwx_rebuild/$f"; then
    ok "$f is byte-identical on rebuild"
  else
    bad "$f differs on rebuild"
  fi
done

# --- 4. direct ANE execution matches the reference bit-for-bit ------------------
# Fresh HWX compile: a stale cache from an interrupted emit can carry a
# corrupt .macho (observed: loadModel failed: unknown).
rm -rf "$HWX/cache_a" "$HWX/cache_b"
if "$BUILDER" run "$HWX" "$DATA" 16 1 >"$TMP/run_ane.log" 2>&1; then
  ok "the HWX graphs execute directly on the ANE (16 steps, batch 1)"
else
  bad "direct ANE execution failed"
  tail -14 "$TMP/run_ane.log" >&2 || true
fi
contains "the ANE run completes 16 steps" "steps_done 16" "$TMP/run_ane.log"
grep '^state ' "$TMP/run_ane.log" > "$TMP/run_ane_state.txt"
if cmp -s "$TMP/ref_state.txt" "$TMP/run_ane_state.txt"; then
  ok "the ANE final state matches the Coyote reference bit-for-bit"
else
  bad "the ANE final state differs from the Coyote reference"
  diff "$TMP/ref_state.txt" "$TMP/run_ane_state.txt" | head -8 >&2 || true
fi
run_max_abs="$(awk '$1 == "max_abs_state" { print $2; exit }' "$TMP/run_ane.log")"
if [ "$run_max_abs" = "$ref_max_abs" ]; then
  ok "the ANE run peaks at the reference max |state| ($ref_max_abs)"
else
  bad "the ANE run peaked at $run_max_abs (reference $ref_max_abs)"
fi

# --- 5. batch-256 lanes through the ANE graphs -----------------------------------
if "$BUILDER" run "$HWX" "$DATA" 16 256 >"$TMP/run_b256.log" 2>&1; then
  ok "256 batch lanes execute through the ANE graphs (16 steps)"
else
  bad "the batch-256 ANE run failed"
  tail -14 "$TMP/run_b256.log" >&2 || true
fi
contains "the batch run reports batch 256" "batch 256" "$TMP/run_b256.log"
grep '^state ' "$TMP/run_b256.log" > "$TMP/run_b256_state.txt"
if cmp -s "$TMP/ref_state.txt" "$TMP/run_b256_state.txt"; then
  ok "batch lane 0 matches the reference (runner asserts all lanes identical)"
else
  bad "the batch-256 lane-0 state differs from the reference"
fi

# --- 6. builder rejects degenerate batch --------------------------------------------
if "$BUILDER" run "$HWX" "$DATA" 16 0 >"$TMP/batch0.log" 2>&1; then
  bad "batch 0 was accepted by the ANE runner"
else
  ok "batch 0 is rejected by the ANE runner"
fi
contains "the batch rejection names the bound" "batch must be >= 1" "$TMP/batch0.log"

# --- 7. no Python ---------------------------------------------------------------------
if [ -z "$(git ls-files '*.py')" ]; then
  ok "the repository tracks no Python files"
else
  bad "the repository tracks Python files"
fi
if grep -rIl --include='*.sh' --include='*.cy' --include='*.rs' \
     -E '^#!.*python' src tools bin tests >/dev/null 2>&1; then
  bad "a Python interpreter shebang is present"
else
  ok "no Python interpreter shebang anywhere"
fi
if grep -rIq --include='*.cy' --include='*.sh' --include='*.rs' --include='*.toml' \
     -E '^[[:space:]]*(import|from)[[:space:]]+(numpy|Bio|scipy|pandas|torch)' \
     src tools bin tests >/dev/null 2>&1; then
  bad "an external scientific library is imported"
else
  ok "no external scientific library is imported"
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — the dense incidence step executes directly on the ANE and reproduces the exact integer trajectory\033[0m\n' "$PASS"
