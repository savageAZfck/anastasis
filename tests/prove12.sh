#!/usr/bin/env bash
# ANASTASIS — Phase 12 proof harness (silicon-compiled tensor MD step).
#
# Proves, fail-closed, that:
#   1. the Rust graph builder (tools/ane_build, on the mil_spec toolchain)
#      and the Coyote reference tool (tools/tensor_ref.cy) build cleanly;
#   2. the compiled CoreML graph's fp32 intermediates stay inside the
#      exact-integer domain (max partial force sum << 2^24);
#   3. the graph package lints, compiles to a native .mlmodelc, and the
#      CoreML compute plan is measured on every unit request;
#   4. execution on CPU, GPU-requested, and ANE-requested plans reproduces
#      the Coyote integer reference trajectory bit-for-bit over 16 steps;
#   5. a rebuilt package compiles and reproduces the same trajectory
#      (protobuf bytes are nondeterministic; behavior is not);
#   6. a batch-256 graph (256 independent systems in one dispatch)
#      builds, compiles, plans, and executes bit-exactly, all lanes
#      identical to the single-system reference;
#   7. no Python or external scientific library is used anywhere.
#
# Honesty note: `milc plan` places this graph 100% on CPU under every
# unit request on this machine (36 small fp32 ops; ANE prefers fp16
# matmul-class work and the scheduler declines gather/scatter chains).
# The checks below assert the measured placement rather than assuming
# accelerator utilization.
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
MILC="$MIL_SPEC_DIR/target/release/milc"
if [ ! -x "$MILC" ]; then
  echo "error: milc not found at $MILC. Set MIL_SPEC_DIR=/path/to/mil_spec" >&2
  exit 2
fi
if ! command -v cargo >/dev/null 2>&1; then
  echo "error: cargo not found. Set MIL_SPEC_DIR and put cargo on PATH" >&2
  exit 2
fi

PKG="models/offlattice_step.mlpackage"
COMPILED="models/compiled/offlattice_step.mlmodelc"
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

echo "anastasis — Phase 12 harness (silicon-compiled tensor MD step)"
echo "engine: $COYOTE"
echo "milc:   $MILC"

# --- 1. builder and reference tool build clean --------------------------------
ok_if "tools/tensor_ref.cy typechecks" "$COYOTE" check tools/tensor_ref.cy
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in \
  > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the ANE graph builder builds (release)"
else
  bad "the ANE graph builder failed to build"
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
if [ -n "$ref_max_abs" ] && [ "$ref_max_abs" -lt 16777216 ]; then
  ok "reference max |state| $ref_max_abs is inside the fp32 exact domain"
else
  bad "reference max |state| $ref_max_abs outside the fp32 exact domain"
fi
if [ -n "$ref_max_partial" ] && [ "$ref_max_partial" -lt 16777216 ]; then
  ok "reference max partial force sum $ref_max_partial is inside the fp32 exact domain"
else
  bad "reference max partial force sum $ref_max_partial outside the fp32 exact domain"
fi

# --- 3. graph package: build, lint, compile, plan ------------------------------
if "$BUILDER" build "$DATA" "$PKG" 1 >"$TMP/build.log" 2>&1; then
  ok "the builder emits the CoreML package from the packed data"
else
  bad "the builder failed to emit the package"
  tail -20 "$TMP/build.log" >&2 || true
fi
contains "the builder read all 87 terms" "terms=87" "$TMP/build.log"
"$MILC" lint "$PKG" >"$TMP/lint.log" 2>&1 || true
contains "milc lint analyzes the package" "ops:" "$TMP/lint.log"
rm -rf models/compiled
if "$MILC" compile "$PKG" -o models/compiled >"$TMP/compile.log" 2>&1; then
  ok "milc compiles the package to a native .mlmodelc"
else
  bad "milc compile failed"
  tail -20 "$TMP/compile.log" >&2 || true
fi
ok_if "the compiled model exists" test -d "$COMPILED"
for units in ane gpu cpu; do
  if "$MILC" plan "$COMPILED" --units "$units" >"$TMP/plan_$units.log" 2>&1; then
    ok "the compute plan resolves under --units $units"
  else
    bad "the compute plan failed under --units $units"
    tail -14 "$TMP/plan_$units.log" >&2 || true
  fi
  contains "the $units plan places all 22 graph ops" "22 ops placed" "$TMP/plan_$units.log"
done
contains "the measured placement is CPU at this graph size" "22 ops (100.0%)" "$TMP/plan_ane.log"

# --- 4. silicon execution matches the Coyote reference bit-for-bit -------------
for units in cpu gpu ane; do
  if "$BUILDER" run "$COMPILED" "$units" "$DATA" 16 1 >"$TMP/run_$units.log" 2>&1; then
    ok "the compiled graph executes under --units $units"
  else
    bad "the compiled graph failed under --units $units"
    tail -14 "$TMP/run_$units.log" >&2 || true
  fi
  contains "the $units run completes 16 steps" "steps_done 16" "$TMP/run_$units.log"
  grep '^state ' "$TMP/run_$units.log" > "$TMP/run_${units}_state.txt"
  if cmp -s "$TMP/ref_state.txt" "$TMP/run_${units}_state.txt"; then
    ok "the $units final state matches the Coyote reference bit-for-bit"
  else
    bad "the $units final state differs from the Coyote reference"
    diff "$TMP/ref_state.txt" "$TMP/run_${units}_state.txt" | head -8 >&2 || true
  fi
  run_max_abs="$(awk '$1 == "max_abs_state" { print $2; exit }' "$TMP/run_$units.log")"
  if [ "$run_max_abs" = "$ref_max_abs" ]; then
    ok "the $units run peaks at the reference max |state| ($ref_max_abs)"
  else
    bad "the $units run peaked at $run_max_abs (reference $ref_max_abs)"
  fi
done

# --- 5. a rebuilt package reproduces the same trajectory ------------------------
if "$BUILDER" build "$DATA" "$TMP/rebuild.mlpackage" 1 >"$TMP/rebuild_build.log" 2>&1 \
   && "$MILC" compile "$TMP/rebuild.mlpackage" -o "$TMP/rebuild_compiled" >"$TMP/rebuild_compile.log" 2>&1 \
   && "$BUILDER" run "$TMP/rebuild_compiled/rebuild.mlmodelc" cpu "$DATA" 16 1 >"$TMP/rebuild_run.log" 2>&1; then
  ok "a rebuilt package compiles and executes"
else
  bad "the rebuild path failed"
  tail -14 "$TMP/rebuild_build.log" "$TMP/rebuild_compile.log" "$TMP/rebuild_run.log" >&2 || true
fi
grep '^state ' "$TMP/rebuild_run.log" > "$TMP/rebuild_state.txt"
if cmp -s "$TMP/ref_state.txt" "$TMP/rebuild_state.txt"; then
  ok "the rebuilt graph reproduces the reference trajectory bit-for-bit"
else
  bad "the rebuilt graph trajectory differs from the reference"
fi

# --- 6. batch-256 graph: 256 systems in one dispatch, bit-exact ----------------
if "$BUILDER" build "$DATA" "$TMP/b256.mlpackage" 256 >"$TMP/b256_build.log" 2>&1 \
   && "$MILC" compile "$TMP/b256.mlpackage" -o "$TMP/b256_compiled" >"$TMP/b256_compile.log" 2>&1; then
  ok "the batch-256 graph builds and compiles"
else
  bad "the batch-256 graph failed to build or compile"
  tail -14 "$TMP/b256_build.log" "$TMP/b256_compile.log" >&2 || true
fi
if "$MILC" plan "$TMP/b256_compiled/b256.mlmodelc" --units gpu >"$TMP/b256_plan.log" 2>&1; then
  ok "the batch-256 compute plan resolves under --units gpu"
else
  bad "the batch-256 compute plan failed"
  tail -14 "$TMP/b256_plan.log" >&2 || true
fi
contains "the batch-256 plan places all 22 graph ops" "22 ops placed" "$TMP/b256_plan.log"
contains "the batch-256 placement is also measured CPU" "22 ops (100.0%)" "$TMP/b256_plan.log"
if "$BUILDER" run "$TMP/b256_compiled/b256.mlmodelc" gpu "$DATA" 16 256 >"$TMP/b256_run.log" 2>&1; then
  ok "the batch-256 graph executes 16 steps under --units gpu"
else
  bad "the batch-256 graph failed to execute"
  tail -14 "$TMP/b256_run.log" >&2 || true
fi
contains "the batch-256 run reports batch 256" "batch 256" "$TMP/b256_run.log"
grep '^state ' "$TMP/b256_run.log" > "$TMP/b256_state.txt"
if cmp -s "$TMP/ref_state.txt" "$TMP/b256_state.txt"; then
  ok "batch lane 0 matches the reference (all 256 lanes asserted identical by the runner)"
else
  bad "the batch-256 lane-0 state differs from the reference"
fi

# --- 7. no Python, no external scientific stack ----------------------------------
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
printf '\033[32m✓ %d checks passed — the compiled graph reproduces the exact integer trajectory on every unit request\033[0m\n' "$PASS"
