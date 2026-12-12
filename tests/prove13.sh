#!/usr/bin/env bash
# ANASTASIS — Phase 13 proof harness (second structure, n-generic tensor MD).
#
# Proves, fail-closed, that the SAME Coyote generator, packer, and graph
# builder that produced the 20-residue Phase 11/12 artifacts produce a
# complete, verified 12-residue tensor model from a second real
# structure (1L2Y residues 1–12, sequence NLYIQWLKDGGP):
#   1. generator job plumbing is byte-idempotent through `anastasis gen13`;
#   2. the 12-residue model, data file, and safetensors regenerate
#      byte-identically (payloads decoded value-for-value);
#   3. the reversible kernel is integer-only, tensor ≡ scalar core
#      bit-for-bit, both layouts rewind exactly;
#   4. revcheck / rev_emit / therm / certify hold on the new structure;
#   5. the compiled CoreML graph for the 12-residue model reproduces the
#      Coyote reference trajectory bit-for-bit;
#   6. no Python or external scientific library is used anywhere.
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

MODEL="src/offlattice_tensor12.cy"
DATA="examples/offlattice_tensor12_data.txt"
CERT="certs/offlattice_tensor12.cert.json"
BUILDER="tools/ane_build/target/release/anastasis-ane-build"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis13.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT
mkdir -p "$TMP/root/examples" "$TMP/root/src" "$TMP/root/tools" "$TMP/root/models"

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

sha() { shasum -a 256 "$1" | awk '{print $1}'; }

echo "anastasis — Phase 13 harness (second structure, n-generic tensor MD)"
echo "engine: $COYOTE"

# --- 1. tools typecheck / build ---------------------------------------------
ok_if "tools/gen_offlattice_tensor.cy typechecks" "$COYOTE" check tools/gen_offlattice_tensor.cy
ok_if "tools/gen_safetensors.sh parses under POSIX sh" sh -n tools/gen_safetensors.sh
ok_if "tools/tensor_ref12.cy typechecks" "$COYOTE" check tools/tensor_ref12.cy
sed "s|@MIL_SPEC_DIR@|$MIL_SPEC_DIR|" tools/ane_build/Cargo.toml.in \
  > tools/ane_build/Cargo.toml
if (cd tools/ane_build && cargo build --release --quiet) >"$TMP/cargo.log" 2>&1; then
  ok "the ANE graph builder builds (release)"
else
  bad "the ANE graph builder failed to build"
  tail -20 "$TMP/cargo.log" >&2 || true
fi

# --- 2. CLI: version + gen13 byte-idempotence ---------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.14.0" "anastasis 0.14.0" "$TMP/version.log"
contains "CLI exposes the 12-residue tensor model" "src/offlattice_tensor12.cy" "$TMP/version.log"

for f in "$MODEL" "$DATA" models/offlattice12_rest.safetensors \
         models/offlattice12_pairs.safetensors models/offlattice12_types.safetensors \
         models/offlattice12_gains.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/before.sha"
if ./bin/anastasis gen13 >"$TMP/gen13.log" 2>&1; then
  ok "anastasis gen13 runs"
else
  bad "anastasis gen13 failed"
  tail -24 "$TMP/gen13.log" >&2 || true
fi
for f in "$MODEL" "$DATA" models/offlattice12_rest.safetensors \
         models/offlattice12_pairs.safetensors models/offlattice12_types.safetensors \
         models/offlattice12_gains.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/after.sha"
if cmp -s "$TMP/before.sha" "$TMP/after.sha"; then
  ok "gen13 regenerates the 12-residue artifacts byte-identically"
else
  bad "gen13 output differs from the committed artifacts"
  diff "$TMP/before.sha" "$TMP/after.sha" >&2 || true
fi

# the 20-residue artifacts must be untouched by the 12-residue job
if [ "$(sha src/offlattice_tensor.cy)" = "50557ece4485513bc65ddc6482ea5c7d9fbedb848eb43ff44a711d95accbd481" ]; then
  ok "the Phase 11 model is untouched by the Phase 13 job"
else
  bad "the Phase 11 model changed under the Phase 13 job"
fi

# --- 3. clean-root regeneration -------------------------------------------------
cp examples/offlattice_1l2y12.input "$TMP/root/examples/"
cp tools/gen_offlattice_tensor.cy tools/gen_safetensors.sh "$TMP/root/tools/"
printf '%s\n' "examples/offlattice_1l2y12.input" "src/offlattice_tensor12.cy" \
  "examples/offlattice_tensor12_data.txt" > "$TMP/root/gen_offlattice_tensor_job.txt"
if (cd "$TMP/root" && "$COYOTE" run tools/gen_offlattice_tensor.cy --cpu) >"$TMP/regen.log" 2>&1; then
  ok "the generator runs the 12-residue job in a clean root"
else
  bad "the generator failed on the 12-residue job"
  tail -24 "$TMP/regen.log" >&2 || true
fi
contains "the generator reports 46 packed terms" "total_terms 46" "$TMP/regen.log"
contains "the generator reports 16 contacts" "contacts 16" "$TMP/regen.log"
if (cd "$TMP/root" && sh tools/gen_safetensors.sh examples/offlattice_tensor12_data.txt offlattice12_ models) >"$TMP/pack.log" 2>&1; then
  ok "the packer runs the 12-residue job in a clean root"
else
  bad "the packer failed on the 12-residue job"
  tail -24 "$TMP/pack.log" >&2 || true
fi
if cmp -s "$MODEL" "$TMP/root/src/offlattice_tensor12.cy"; then
  ok "src/offlattice_tensor12.cy is byte-identical to the generator output"
else
  bad "src/offlattice_tensor12.cy does not match the generator output"
fi
if cmp -s "$DATA" "$TMP/root/examples/offlattice_tensor12_data.txt"; then
  ok "the 12-residue data file is byte-identical to the generator output"
else
  bad "the 12-residue data file does not match the generator output"
fi
for name in rest pairs types gains; do
  if cmp -s "models/offlattice12_$name.safetensors" "$TMP/root/models/offlattice12_$name.safetensors"; then
    ok "models/offlattice12_$name.safetensors is byte-identical to a fresh pack"
  else
    bad "models/offlattice12_$name.safetensors does not match a fresh pack"
  fi
done

# --- 4. safetensors12: inspection, sizes, payload values -------------------------
check_tensor() {
  local file="$1" tname="$2" shape="$3" elems="$4" payload_bytes="$5"
  "$COYOTE" weights inspect "$file" > "$TMP/inspect.log" 2>&1
  contains "$file carries tensor $tname" "$tname" "$TMP/inspect.log"
  contains "$file is I64 $shape" "I64 $shape" "$TMP/inspect.log"
  contains "$file holds $elems elements" "$elems elems" "$TMP/inspect.log"
  local hdr size expect
  hdr="$(od -An -t u1 -N 8 "$file" | awk 'NR == 1 { print $1 + $2*256 + $3*65536 + $4*16777216 }')"
  size="$(wc -c < "$file" | tr -d ' ')"
  expect=$(( 8 + hdr + payload_bytes ))
  if [ "$size" -eq "$expect" ]; then
    ok "$file size is exactly header + $payload_bytes payload bytes"
  else
    bad "$file size $size != expected $expect"
  fi
}
check_tensor models/offlattice12_rest.safetensors rest "[46x3" "138" 1104
check_tensor models/offlattice12_pairs.safetensors pairs "[46x2" "92" 736
check_tensor models/offlattice12_types.safetensors types "[46" "46" 368
check_tensor models/offlattice12_gains.safetensors gains "[4" "4" 32

payload_sum() {
  local file="$1" bytes="$2"
  local hdr
  hdr="$(od -An -t u1 -N 8 "$file" | awk 'NR == 1 { print $1 + $2*256 + $3*65536 + $4*16777216 }')"
  od -v -An -t u1 -j $((8 + hdr)) -N "$bytes" "$file" | awk '
    { for (k = 1; k <= NF; k++) {
        b[n % 8] = $k
        if (n % 8 == 7) {
          lo = b[0] + b[1]*256 + b[2]*65536 + b[3]*16777216
          hi = b[4] + b[5]*256 + b[6]*65536 + b[7]*16777216
          if (hi >= 2147483648) hi -= 4294967296
          s += lo + hi * 4294967296
        }
        n++
    } }
    END { print s + 0 }
  '
}
for spec in "rest rest 1104" "pairs pairs 736" "types ttype 368"; do
  set -- $spec
  got="$(payload_sum "models/offlattice12_$1.safetensors" "$3")"
  want="$(awk -v col="$2" '$1 == col { for (i = 3; i <= NF; i++) s += $i } END { print s + 0 }' "$DATA")"
  if [ "$got" = "$want" ]; then
    ok "the $1 safetensors payload sums to the data file ($want)"
  else
    bad "the $1 safetensors payload sum $got != data file sum $want"
  fi
done
if [ "$(payload_sum models/offlattice12_gains.safetensors 32)" = "-6" ]; then
  ok "the 12-residue gains payload sums to -6 (-2 -2 -1 -1)"
else
  bad "the 12-residue gains payload does not sum to -6"
fi

# --- 5. kernel purity -------------------------------------------------------------
ok_if "the 12-residue model typechecks" "$COYOTE" check "$MODEL"
awk '/^rev host fn step/{on=1} on{print} /^}/{if(on){exit}}' "$MODEL" > "$TMP/kernel.txt"
if [ -s "$TMP/kernel.txt" ]; then
  ok "the reversible step was extracted"
else
  bad "the reversible step was not found"
fi
sed 's://.*$::' "$TMP/kernel.txt" > "$TMP/kernel_code.txt"
for pat in '\*' '/' 'sqrt' 'float' 'ashr'; do
  if grep -q -- "$pat" "$TMP/kernel_code.txt"; then
    bad "the reversible kernel contains forbidden token: $pat"
  else
    ok "the reversible kernel contains no '$pat'"
  fi
done
if grep -qE '\b(min|max|clamp|cap|bound)\b' "$TMP/kernel_code.txt"; then
  bad "the reversible kernel contains a clamp or bound"
else
  ok "the reversible kernel contains no clamp or bound"
fi
if grep -q '^rev host fn step' "$MODEL"; then
  ok "the step is declared reversible"
else
  bad "the step is not declared reversible"
fi

# --- 6. simulation: equivalence + exact double rewind ------------------------------
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then
  ok "the 12-residue simulation is byte-for-byte deterministic"
else
  bad "the 12-residue simulation is not deterministic"
fi
contains "the simulation reports 12 residues" "residues 12" "$TMP/run1.log"
contains "the simulation has 46 packed force terms" "force_terms 46" "$TMP/run1.log"
contains "the simulation has 11 covalent bonds" "bonds 11" "$TMP/run1.log"
contains "the simulation has 10 bond-angle restraints" "angles 10" "$TMP/run1.log"
contains "the simulation has 9 dihedral restraints" "dihedrals 9" "$TMP/run1.log"
contains "the simulation has 16 nonbonded contacts" "contacts 16" "$TMP/run1.log"
contains "the flat tensor state has 72 lanes" "state_len 72" "$TMP/run1.log"
contains "tensor matches scalar bit-for-bit at n=12" "tensor_equiv_max_delta 0" "$TMP/run1.log"
contains "the scalar core recovers bit-exactly" "recovered 1" "$TMP/run1.log"
contains "the tensor kernel rewinds bit-exactly" "tensor_recovered 1" "$TMP/run1.log"
contains "the simulation succeeds" "result ok" "$TMP/run1.log"
e0="$(awk '$1 == "energy_start" { print $2; exit }' "$TMP/run1.log")"
e1="$(awk '$1 == "energy_end" { print $2; exit }' "$TMP/run1.log")"
if [ -n "$e0" ] && [ -n "$e1" ] && [ "$e1" -lt "$e0" ]; then
  ok "the force field lowers the energy ($e0 -> $e1)"
else
  bad "the force field did not lower the energy ($e0 -> $e1)"
fi

# --- 7. revcheck, therm, rev_emit ---------------------------------------------------
"$COYOTE" revcheck "$MODEL" >"$TMP/revcheck.log" 2>&1
contains "revcheck proves the inverse is exact" "max|Δ| 0.000000" "$TMP/revcheck.log"
if grep -q 'inv∘f = id' "$TMP/revcheck.log"; then
  ok "revcheck proves inv∘f = id"
else
  bad "revcheck did not prove inv∘f = id"
fi
"$COYOTE" therm "$MODEL" >"$TMP/therm.log" 2>&1
contains "the netlist has zero garbage bits" "garbage 0 bits" "$TMP/therm.log"
contains "the Landauer floor is 0 J at 300 K" "Landauer 0.000e0 J" "$TMP/therm.log"
contains "therm counts the 12-residue gate netlist" "gates 11102636" "$TMP/therm.log"
"$COYOTE" rev_emit "$MODEL" -o /dev/null >"$TMP/emit.log" 2>&1
if grep -q 'garbage=0' "$TMP/emit.log" 2>/dev/null; then
  ok "rev_emit lowered the 12-residue step with zero garbage"
else
  bad "rev_emit did not report zero garbage"
  tail -10 "$TMP/emit.log" >&2 || true
fi
if grep -qE 'step gates=11102636' "$TMP/emit.log" 2>/dev/null; then
  ok "rev_emit lowered the step to exactly 11102636 gates"
else
  bad "rev_emit gate count is not 11102636"
fi

# --- 8. certificate -------------------------------------------------------------------
if "$COYOTE" certify --check "$CERT" >"$TMP/cert.log" 2>&1; then
  ok "certify --check accepts the 12-residue certificate"
else
  bad "certify --check rejected the certificate"
  tail -20 "$TMP/cert.log" >&2 || true
fi
contains "certificate verifies" "certificate verified" "$TMP/cert.log"
for claim in compiles differential_privacy encrypted_reversible gate_reversible \
             legacy_port lineage_carrying model_artifact noninterference parity \
             replay_determinism reversible reversible_training session_types \
             thermodynamic_budget translation_validation; do
  if grep -q "\"$claim\"" "$CERT"; then
    ok "certificate carries claim: $claim"
  else
    bad "certificate is missing claim: $claim"
  fi
done

# --- 9. silicon-lite: compiled 12-residue graph ≡ Coyote reference ---------------------
"$COYOTE" run tools/tensor_ref12.cy --cpu >"$TMP/ref12.log" 2>&1
grep '^state ' "$TMP/ref12.log" > "$TMP/ref12_state.txt"
n12="$(grep -c '^state ' "$TMP/ref12_state.txt")"
if [ "$n12" -eq 72 ]; then
  ok "the 12-residue reference prints the full 72-lane final state"
else
  bad "the 12-residue reference printed $n12 state lanes (expected 72)"
fi
if "$BUILDER" build "$DATA" "$TMP/pkg12.mlpackage" 1 >"$TMP/pkg12_build.log" 2>&1 \
   && "$MILC" compile "$TMP/pkg12.mlpackage" -o "$TMP/pkg12_compiled" >"$TMP/pkg12_compile.log" 2>&1; then
  ok "the 12-residue graph builds and compiles"
else
  bad "the 12-residue graph failed to build or compile"
  tail -14 "$TMP/pkg12_build.log" "$TMP/pkg12_compile.log" >&2 || true
fi
if "$BUILDER" run "$TMP/pkg12_compiled/pkg12.mlmodelc" cpu "$DATA" 16 1 >"$TMP/pkg12_run.log" 2>&1; then
  ok "the compiled 12-residue graph executes 16 steps on cpu"
else
  bad "the compiled 12-residue graph failed to execute"
  tail -14 "$TMP/pkg12_run.log" >&2 || true
fi
grep '^state ' "$TMP/pkg12_run.log" > "$TMP/pkg12_state.txt"
if cmp -s "$TMP/ref12_state.txt" "$TMP/pkg12_state.txt"; then
  ok "the compiled 12-residue graph matches the Coyote reference bit-for-bit"
else
  bad "the compiled 12-residue graph differs from the reference"
fi
ref12_max="$(awk '$1 == "max_abs_state" { print $2; exit }' "$TMP/ref12.log")"
run12_max="$(awk '$1 == "max_abs_state" { print $2; exit }' "$TMP/pkg12_run.log")"
if [ -n "$ref12_max" ] && [ "$run12_max" = "$ref12_max" ]; then
  ok "both 12-residue trajectories peak at max |state| $ref12_max"
else
  bad "12-residue max |state| mismatch: graph $run12_max vs reference $ref12_max"
fi

# --- 10. no Python -----------------------------------------------------------------------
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
printf '\033[32m✓ %d checks passed — the n-generic generator proves a second structure end to end, in Coyote, safetensors, gates, and silicon\033[0m\n' "$PASS"
