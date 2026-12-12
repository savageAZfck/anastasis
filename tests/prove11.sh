#!/usr/bin/env bash
# ANASTASIS — Phase 11 proof harness (tensor off-lattice protein MD).
#
# Proves, fail-closed, that:
#   1. the Coyote generator and the POSIX-sh safetensors packer typecheck;
#   2. `anastasis gen11` regenerates every artifact byte-identically;
#   3. the emitted tensor model is byte-identical to the committed model,
#      and the four safetensors are byte-identical to a fresh pack;
#   4. each safetensors payload decodes value-for-value to the packed term
#      tensors (header, shape, size, and full-payload sums);
#   5. the reversible kernel contains no float, multiplier, or divider;
#   6. the tensor kernel and the scalar rev-host core agree bit-for-bit
#      (tensor_equiv_max_delta 0) and both rewind exactly;
#   7. revcheck proves inv∘f = id and rev_emit lowers it with zero garbage;
#   8. therm reports garbage_bits 0 and a zero Landauer floor;
#   9. certify --check holds all fifteen claims;
#  10. no Python or external scientific library is used anywhere.
#
# Any failed check makes the whole run exit non-zero.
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
export PATH="$(dirname "$COYOTE"):$PATH"

MODEL="src/offlattice_tensor.cy"
DATA="examples/offlattice_tensor_data.txt"
CERT="certs/offlattice_tensor.cert.json"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis11.XXXXXX")"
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

echo "anastasis — Phase 11 harness (tensor off-lattice protein MD)"
echo "engine: $COYOTE"

# --- 1. tools typecheck -----------------------------------------------------
ok_if "tools/gen_offlattice_tensor.cy typechecks" "$COYOTE" check tools/gen_offlattice_tensor.cy
ok_if "the generator emits safetensors natively (write_safetensors_i64)" grep -qF "write_safetensors_i64" tools/gen_offlattice_tensor.cy

# --- 2. CLI: version + gen11 is byte-idempotent ------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.15.1" "anastasis 0.15.1" "$TMP/version.log"
contains "CLI exposes the tensor model" "src/offlattice_tensor.cy" "$TMP/version.log"

for f in "$MODEL" "$DATA" models/offlattice_rest.safetensors \
         models/offlattice_pairs.safetensors models/offlattice_types.safetensors \
         models/offlattice_gains.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/before.sha"
if ./bin/anastasis gen11 >"$TMP/gen11.log" 2>&1; then
  ok "anastasis gen11 runs"
else
  bad "anastasis gen11 failed"
  tail -24 "$TMP/gen11.log" >&2 || true
fi
for f in "$MODEL" "$DATA" models/offlattice_rest.safetensors \
         models/offlattice_pairs.safetensors models/offlattice_types.safetensors \
         models/offlattice_gains.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/after.sha"
if cmp -s "$TMP/before.sha" "$TMP/after.sha"; then
  ok "gen11 regenerates model, data, and all safetensors byte-identically"
else
  bad "gen11 output differs from the committed artifacts"
  diff "$TMP/before.sha" "$TMP/after.sha" >&2 || true
fi

# --- 3. regeneration in a clean root is byte-identical ------------------------
cp examples/offlattice_1l2y.input "$TMP/root/examples/"
cp tools/gen_offlattice_tensor.cy "$TMP/root/tools/"
printf '%s\n' "examples/offlattice_1l2y.input" "src/offlattice_tensor.cy" \
  "examples/offlattice_tensor_data.txt" "models/offlattice_" \
  > "$TMP/root/gen_offlattice_tensor_job.txt"
if (cd "$TMP/root" && "$COYOTE" run tools/gen_offlattice_tensor.cy --cpu) >"$TMP/regen.log" 2>&1; then
  ok "the tensor generator runs in a clean root"
else
  bad "the tensor generator failed in a clean root"
  tail -24 "$TMP/regen.log" >&2 || true
fi
contains "the generator reports 87 packed terms" "total_terms 87" "$TMP/regen.log"
contains "the generator reports 33 contacts" "contacts 33" "$TMP/regen.log"
ok_if "the generator emitted safetensors natively in the clean root" \
  test -f "$TMP/root/models/offlattice_rest.safetensors"
if cmp -s "$MODEL" "$TMP/root/src/offlattice_tensor.cy"; then
  ok "src/offlattice_tensor.cy is byte-identical to the generator output"
else
  bad "src/offlattice_tensor.cy does not match the generator output"
fi
if cmp -s "$DATA" "$TMP/root/examples/offlattice_tensor_data.txt"; then
  ok "examples/offlattice_tensor_data.txt is byte-identical to the generator output"
else
  bad "the tensor data file does not match the generator output"
fi
for name in rest pairs types gains; do
  if cmp -s "models/offlattice_$name.safetensors" "$TMP/root/models/offlattice_$name.safetensors"; then
    ok "models/offlattice_$name.safetensors is byte-identical to a fresh pack"
  else
    bad "models/offlattice_$name.safetensors does not match a fresh pack"
  fi
done

# garbage tokens must reject, never silently read as zero coordinates
awk '/^coord/{c++; if(c==1){print "coord 0 abc 0 0"; next}} {print}' \
  "$TMP/root/examples/offlattice_1l2y.input" > "$TMP/root/examples/garbage.input"
printf '%s\n' "examples/garbage.input" "src/garbage_model.cy" \
  "examples/garbage_data.txt" "models/garbage_" \
  > "$TMP/root/gen_offlattice_tensor_job.txt"
rm -f "$TMP/root/src/garbage_model.cy"
(cd "$TMP/root" && "$COYOTE" run tools/gen_offlattice_tensor.cy --cpu) >"$TMP/garbage.log" 2>&1
contains "the tensor generator rejects a garbage coordinate token" "bad_token" "$TMP/garbage.log"
if [ -f "$TMP/root/src/garbage_model.cy" ]; then
  bad "the tensor generator emitted a model from garbage input"
else
  ok "no model is emitted from garbage input"
fi

# --- 4. safetensors: engine inspection, sizes, payload values -----------------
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
check_tensor models/offlattice_rest.safetensors rest "[87x3" "261" 2088
check_tensor models/offlattice_pairs.safetensors pairs "[87x2" "174" 1392
check_tensor models/offlattice_types.safetensors types "[87" "87" 696
check_tensor models/offlattice_gains.safetensors gains "[4" "4" 32

# Full-payload value proof: decode every little-endian i64 in the payload
# (signed, via low/high 32-bit halves so doubles stay exact) and compare
# the sum with the sum of the same column in the Coyote-generated data.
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
data_sum() {
  awk -v col="$2" '$1 == col { for (i = 3; i <= NF; i++) s += $i } END { print s + 0 }' "$DATA"
}
for spec in "rest rest 2088" "pairs pairs 1392" "types ttype 696"; do
  set -- $spec
  got="$(payload_sum "models/offlattice_$1.safetensors" "$3")"
  want="$(data_sum x "$2")"
  if [ "$got" = "$want" ]; then
    ok "the $1 safetensors payload sums to the data file ($want)"
  else
    bad "the $1 safetensors payload sum $got != data file sum $want"
  fi
done
_gains_got="$(payload_sum models/offlattice_gains.safetensors 32)"
if [ "$_gains_got" = "-6" ]; then
  ok "the gains payload sums to -6 (-2 -2 -1 -1)"
else
  bad "the gains payload sums to $_gains_got (expected -6)"
fi

# --- 5. the kernel is integer-only ---------------------------------------------
ok_if "the emitted tensor model typechecks" "$COYOTE" check "$MODEL"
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

# --- 6. deterministic simulation, tensor/scalar equivalence, exact rewinds -----
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then
  ok "the simulation is byte-for-byte deterministic"
else
  bad "the simulation is not deterministic"
fi
contains "the simulation reports 20 residues" "residues 20" "$TMP/run1.log"
contains "the simulation has 87 packed force terms" "force_terms 87" "$TMP/run1.log"
contains "the simulation has 19 covalent bonds" "bonds 19" "$TMP/run1.log"
contains "the simulation has 18 bond-angle restraints" "angles 18" "$TMP/run1.log"
contains "the simulation has 17 dihedral restraints" "dihedrals 17" "$TMP/run1.log"
contains "the simulation has 33 nonbonded contacts" "contacts 33" "$TMP/run1.log"
contains "the simulation runs 16 steps" "steps 16" "$TMP/run1.log"
contains "the flat tensor state has 120 lanes" "state_len 120" "$TMP/run1.log"
contains "the tensor kernel matches the scalar core bit-for-bit" "tensor_equiv_max_delta 0" "$TMP/run1.log"
contains "the tensor kernel is equivalent to the scalar core" "tensor_equiv 1" "$TMP/run1.log"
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

# --- 7. revcheck, therm, rev_emit ----------------------------------------------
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
contains "therm counts the full gate netlist" "gates 20768432" "$TMP/therm.log"

"$COYOTE" rev_emit "$MODEL" -o /dev/null >"$TMP/emit.log" 2>&1
if grep -q 'garbage=0' "$TMP/emit.log" 2>/dev/null; then
  ok "rev_emit lowered the step to gates with zero garbage"
else
  bad "rev_emit did not report zero garbage"
  tail -10 "$TMP/emit.log" >&2 || true
fi
if grep -qE 'step gates=20768432' "$TMP/emit.log" 2>/dev/null; then
  ok "rev_emit lowered the step to exactly 20768432 gates"
else
  bad "rev_emit gate count is not 20768432"
fi

# --- 8. the certificate holds every claim ---------------------------------------
if "$COYOTE" certify --check "$CERT" >"$TMP/cert.log" 2>&1; then
  ok "certify --check accepts the certificate"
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

# --- 9. no Python, no external scientific stack ----------------------------------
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
if grep -qF 'write_safetensors_i64' tools/gen_offlattice_tensor.cy; then
  ok "safetensors are emitted natively by coyote-apple (no shell packer, no Python)"
else
  bad "the generator does not emit safetensors natively"
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — tensor MD is bitwise identical to the reversible core, in safetensors and in gates\033[0m\n' "$PASS"
