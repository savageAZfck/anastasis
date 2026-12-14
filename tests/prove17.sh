#!/usr/bin/env bash
# ANASTASIS — Phase 17 proof harness (one-command pipeline + tensor tape).
#
# Proves, fail-closed:
#   1. `anastasis tensorize <input> <stem>` emits the full stack for an
#      arbitrary normalized input — tensor model, i64 rev kernel,
#      safetensors (both), and HWX graphs — from one command;
#   2. `anastasis import-pdb --tensor` chains ingestion into the same
#      pipeline (scalar model plus tensorized artifacts);
#   3. both emitted kernels typecheck; the rev kernel trajectory and
#      the direct-ANE HWX execution match the independent Coyote
#      reference bit-for-bit;
#   4. `anastasis seal-host tensor_rev` binds the rev kernel into a
#      host tape that the *generic* verifier replays and accepts, and
#      tampering with digest, program hash, or certificate hash is
#      rejected;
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
BUILDER="tools/ane_build/target/release/anastasis-ane-build"
TAPE="tapes/offlattice_tensor_rev.tape"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis17.XXXXXX")"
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

echo "anastasis — Phase 17 harness (one-command tensor pipeline + tensor tape)"
echo "engine: $COYOTE"

# --- 1. version + builder --------------------------------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.18.0" "anastasis 0.18.0" "$TMP/version.log"
ok_if "tools/tape_tensor_rev.cy typechecks" "$COYOTE" check tools/tape_tensor_rev.cy
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in \
  > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the HWX graph builder builds (release)"
else
  bad "the HWX graph builder failed to build"
  tail -20 "$TMP/cargo.log" >&2 || true
fi

# --- 2. tensorize: full stack from one command ------------------------------------
if ./bin/anastasis tensorize examples/offlattice_1l2y12.input probe17 >"$TMP/tensorize.log" 2>&1; then
  ok "anastasis tensorize runs"
else
  bad "anastasis tensorize failed"
  tail -24 "$TMP/tensorize.log" >&2 || true
fi
contains "tensorize reports the tensorized stem" "tensorized probe17" "$TMP/tensorize.log"
for f in src/probe17_tensor.cy src/probe17_tensor_rev.cy \
         examples/probe17_tensor_data.txt \
         models/probe17_rest.safetensors models/probe17_pairs.safetensors \
         models/probe17_types.safetensors models/probe17_gains.safetensors \
         models/probe17_rev_gmat.safetensors models/probe17_rev_smat.safetensors \
         models/probe17_rev_rest.safetensors models/probe17_rev_gain87.safetensors \
         models/probe17_rev_pos0.safetensors models/probe17_rev_vel0.safetensors \
         models/probe17_hwx/graph_a.mil models/probe17_hwx/graph_b.mil \
         models/probe17_hwx/g.bin models/probe17_hwx/s.bin; do
  ok_if "$f emitted" test -f "$f"
done
ok_if "the pipelined tensor model typechecks" "$COYOTE" check src/probe17_tensor.cy
ok_if "the pipelined rev model typechecks" "$COYOTE" check src/probe17_tensor_rev.cy

"$COYOTE" run tools/tensor_ref12.cy --cpu >"$TMP/ref12.log" 2>&1
grep '^state ' "$TMP/ref12.log" | sed 's/^state/final/' > "$TMP/ref12_final.txt"
"$COYOTE" run src/probe17_tensor_rev.cy --cpu >"$TMP/probe17_rev.log" 2>&1
grep '^final ' "$TMP/probe17_rev.log" > "$TMP/probe17_rev_final.txt"
diffs="$(paste "$TMP/probe17_rev_final.txt" "$TMP/ref12_final.txt" | awk '$3 + 0 != $6 + 0 { n++ } END { print n + 0 }')"
if [ "$diffs" -eq 0 ]; then
  ok "the pipelined rev trajectory matches the reference lane-for-lane"
else
  bad "the pipelined rev trajectory differs on $diffs lanes"
fi
if "$BUILDER" run models/probe17_hwx examples/probe17_tensor_data.txt 16 1 >"$TMP/probe17_hwx.log" 2>&1; then
  ok "the pipelined HWX graphs execute directly on the ANE"
else
  bad "the pipelined HWX graphs failed to execute"
  tail -14 "$TMP/probe17_hwx.log" >&2 || true
fi
grep '^state ' "$TMP/probe17_hwx.log" | sed 's/^state/final/' > "$TMP/probe17_hwx_final.txt"
if cmp -s "$TMP/ref12_final.txt" "$TMP/probe17_hwx_final.txt"; then
  ok "the pipelined ANE trajectory matches the reference bit-for-bit"
else
  bad "the pipelined ANE trajectory differs from the reference"
fi
rm -rf src/probe17_tensor.cy src/probe17_tensor_rev.cy src/probe17_tensor_step.cy examples/probe17_tensor_data.txt \
  models/probe17_rest.safetensors models/probe17_pairs.safetensors \
  models/probe17_types.safetensors models/probe17_gains.safetensors \
  models/probe17_rev_gmat.safetensors models/probe17_rev_smat.safetensors \
  models/probe17_rev_rest.safetensors models/probe17_rev_gain87.safetensors \
  models/probe17_rev_pos0.safetensors models/probe17_rev_vel0.safetensors \
  models/probe17_hwx

# --- 3. import-pdb --tensor chains ingestion into the pipeline ----------------------
if ./bin/anastasis import-pdb examples/pdb/1L2Y_12.pdb \
      --out "$TMP/imp_scalar.cy" --input "$TMP/probeimp.input" --tensor \
      >"$TMP/import_tensor.log" 2>&1; then
  ok "import-pdb --tensor runs end to end"
else
  bad "import-pdb --tensor failed"
  tail -24 "$TMP/import_tensor.log" >&2 || true
fi
ok_if "the pipeline emitted the tensor model" test -f src/probeimp_tensor.cy
ok_if "the pipeline emitted the rev model" test -f src/probeimp_tensor_rev.cy
ok_if "the pipeline emitted HWX graphs" test -f models/probeimp_hwx/graph_a.mil
rm -rf src/probeimp_tensor.cy src/probeimp_tensor_rev.cy src/probeimp_tensor_step.cy examples/probeimp_tensor_data.txt \
  models/probeimp_rest.safetensors models/probeimp_pairs.safetensors \
  models/probeimp_types.safetensors models/probeimp_gains.safetensors \
  models/probeimp_rev_gmat.safetensors models/probeimp_rev_smat.safetensors \
  models/probeimp_rev_rest.safetensors models/probeimp_rev_gain87.safetensors \
  models/probeimp_rev_pos0.safetensors models/probeimp_rev_vel0.safetensors \
  models/probeimp_hwx

# --- 4. tensor_rev tape: seal, generic verify, tamper rejection ---------------------
if ./bin/anastasis seal-host tensor_rev >"$TMP/seal.log" 2>&1; then
  ok "seal-host tensor_rev runs"
else
  bad "seal-host tensor_rev failed"
  tail -20 "$TMP/seal.log" >&2 || true
fi
ok_if "the tensor_rev tape exists" test -f "$TAPE"
contains "the tape binds the rev program" '"program": "src/offlattice_tensor_rev.cy"' "$TAPE"
contains "the tape records 87 force terms" '"force_terms": 87' "$TAPE"
contains "the tape records recovery" '"recovered": true' "$TAPE"
if ./bin/anastasis verify "$TAPE" >"$TMP/verify.log" 2>&1; then
  ok "the generic verifier accepts the tensor_rev tape"
else
  bad "the generic verifier rejected the tensor_rev tape"
  tail -20 "$TMP/verify.log" >&2 || true
fi
contains "the verifier replays the rev trajectory" "trajectory digest reproduced" "$TMP/verify.log"

tamper() {
  local label="$1" sedexpr="$2" out="$TMP/tampered.tape"
  sed "$sedexpr" "$TAPE" > "$out"
  if ./bin/anastasis verify "$out" >"$TMP/tamper.log" 2>&1; then
    bad "$label was accepted"
  else
    ok "$label is rejected"
  fi
}
tamper "a changed trajectory digest" \
  's/"value": "[0-9a-f]\{64\}"/"value": "0000000000000000000000000000000000000000000000000000000000000000"/'
tamper "a changed program hash" \
  's/"program_sha256": "[0-9a-f]\{64\}"/"program_sha256": "0000000000000000000000000000000000000000000000000000000000000000"/'
tamper "a changed certificate hash" \
  's/"certificate_sha256": "[0-9a-f]\{64\}"/"certificate_sha256": "0000000000000000000000000000000000000000000000000000000000000000"/'

# --- 5. no Python ------------------------------------------------------------------------
if [ -z "$(git ls-files '*.py')" ]; then
  ok "the repository tracks no Python files"
else
  bad "the repository tracks Python files"
fi
if grep -rIl --include='*.sh' --include='*.cy' --include="*.rs" \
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
printf '\033[32m✓ %d checks passed — one command tensors any structure, and the rev kernel seals into a generic-verifiable tape\033[0m\n' "$PASS"
