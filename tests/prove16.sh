#!/usr/bin/env bash
# ANASTASIS — Phase 16 proof harness (first-class i64 tensor rev rung).
#
# Proves, fail-closed, that static-shape i64 tensor `rev fn`s are
# first-class in coyote/coyote-apple and carry the exact MD kernel:
#   1. the i64 rev kernel + its frozen incidence params generate
#      byte-identically (native safetensors emission, storage order);
#   2. revcheck proves kick/drift inverses exact (max|Δ| 0.000000);
#   3. rev_emit lowers the i64 tensor kernel directly to gates with
#      garbage_bits = 0 (kick 7,707,596 + drift 54,972 gates), and
#      therm agrees: 0 garbage bits, 0 J Landauer floor;
#   4. the composed Verlet run matches the independent Coyote
#      tensor_ref trajectory lane-for-lane and rewinds bit-exactly;
#   5. the revck i64 class rejects non-lowerable bodies (tensor x
#      tensor mul, indexing) with diagnostics, fail-closed;
#   6. certify --check holds all fifteen claims on the rev kernel;
#   7. no Python or external scientific library is used anywhere.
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

MODEL="src/offlattice_tensor_rev12.cy"
CERT="certs/offlattice_tensor_rev12.cert.json"
REV_PREFIX="models/offlattice_rev12_"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis15.XXXXXX")"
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

echo "anastasis — Phase 16 harness (i64 tensor rev rung)"
echo "engine: $COYOTE"

# --- 1. tools typecheck + zeros_i64 smoke -------------------------------------
ok_if "tools/gen_offlattice_rev.cy typechecks" "$COYOTE" check tools/gen_offlattice_rev.cy
ok_if "the generator emits safetensors natively" grep -qF "write_safetensors_i64" tools/gen_offlattice_rev.cy
cat > "$TMP/smoke.cy" <<'EOF'
rev fn kick6(vel: i64[6], force: i64[6]) -> i64[6] {
    var v = vel
    v += force
    v
}

host fn main() -> i64 {
    var z = zeros_i64(6)
    var o = zeros_i64(6)
    o = kick6(o, z)
    print("smoke", o[0])
    print("smoke ok")
    return 0
}
EOF
ok_if "zeros_i64 smoke program typechecks" "$COYOTE" check "$TMP/smoke.cy"
"$COYOTE" run "$TMP/smoke.cy" --cpu >"$TMP/smoke.log" 2>&1
contains "zeros_i64 smoke runs" "smoke ok" "$TMP/smoke.log"

# --- 2. CLI version + gen15 byte-idempotence -----------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.18.0" "anastasis 0.18.0" "$TMP/version.log"
contains "CLI exposes the i64 rev kernel" "src/offlattice_tensor_rev12.cy" "$TMP/version.log"

for f in "$MODEL" ${REV_PREFIX}gmat.safetensors ${REV_PREFIX}smat.safetensors \
         ${REV_PREFIX}rest.safetensors ${REV_PREFIX}gain87.safetensors \
         ${REV_PREFIX}pos0.safetensors ${REV_PREFIX}vel0.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/before.sha"
if ./bin/anastasis gen16 >"$TMP/gen16.log" 2>&1; then
  ok "anastasis gen16 runs"
else
  bad "anastasis gen16 failed"
  tail -24 "$TMP/gen16.log" >&2 || true
fi
for f in "$MODEL" ${REV_PREFIX}gmat.safetensors ${REV_PREFIX}smat.safetensors \
         ${REV_PREFIX}rest.safetensors ${REV_PREFIX}gain87.safetensors \
         ${REV_PREFIX}pos0.safetensors ${REV_PREFIX}vel0.safetensors; do
  printf '%s %s\n' "$(sha "$f")" "$f"
done > "$TMP/after.sha"
if cmp -s "$TMP/before.sha" "$TMP/after.sha"; then
  ok "gen15 regenerates the rev kernel and all safetensors byte-identically"
else
  bad "gen15 output differs from the committed artifacts"
  diff "$TMP/before.sha" "$TMP/after.sha" >&2 || true
fi

# --- 3. clean-root regeneration --------------------------------------------------
cp examples/offlattice_1l2y12.input "$TMP/root/examples/"
cp tools/gen_offlattice_rev.cy "$TMP/root/tools/"
printf '%s\n' "examples/offlattice_1l2y12.input" "src/offlattice_tensor_rev12.cy" \
  "models/offlattice_rev12_" > "$TMP/root/gen_offlattice_rev_job.txt"
if (cd "$TMP/root" && "$COYOTE" run tools/gen_offlattice_rev.cy --cpu) >"$TMP/regen.log" 2>&1; then
  ok "the rev generator runs in a clean root"
else
  bad "the rev generator failed in a clean root"
  tail -24 "$TMP/regen.log" >&2 || true
fi
contains "the generator reports 46 terms" "total_terms 46" "$TMP/regen.log"
if cmp -s "$MODEL" "$TMP/root/src/offlattice_tensor_rev12.cy"; then
  ok "src/offlattice_tensor_rev12.cy is byte-identical to the generator output"
else
  bad "src/offlattice_tensor_rev12.cy does not match the generator output"
fi
for name in gmat smat rest gain87 pos0 vel0; do
  if cmp -s "${REV_PREFIX}$name.safetensors" "$TMP/root/models/offlattice_rev12_$name.safetensors"; then
    ok "models/offlattice_rev12_$name.safetensors is byte-identical to a fresh emission"
  else
    bad "models/offlattice_rev12_$name.safetensors does not match a fresh emission"
  fi
done

# --- 4. safetensors: shapes + payload sums ----------------------------------------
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
check_tensor models/offlattice_rev12_gmat.safetensors gmat "[12x46" "552" 4416
check_tensor models/offlattice_rev12_smat.safetensors smat "[46x12" "552" 4416
check_tensor models/offlattice_rev12_rest.safetensors rest "[3x46" "138" 1104
check_tensor models/offlattice_rev12_gain87.safetensors gain87 "[3x46" "138" 1104
check_tensor models/offlattice_rev12_pos0.safetensors pos0 "[3x12" "36" 288
check_tensor models/offlattice_rev12_vel0.safetensors vel0 "[3x12" "36" 288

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
if [ "$(payload_sum models/offlattice_rev12_gmat.safetensors 4416)" = "0" ]; then
  ok "gmat payload sums to 0 (every term contributes -1 and +1)"
else
  bad "gmat payload sum is not 0"
fi
if [ "$(payload_sum models/offlattice_rev12_smat.safetensors 4416)" = "0" ]; then
  ok "smat payload sums to 0"
else
  bad "smat payload sum is not 0"
fi
_rest_want="$(awk '$1 == "rest" { for (i = 3; i <= NF; i++) s += $i } END { print s + 0 }' examples/offlattice_tensor12_data.txt)"
if [ "$(payload_sum models/offlattice_rev12_rest.safetensors 1104)" = "$_rest_want" ]; then
  ok "rev rest payload sums to the Phase 11 rest sum ($_rest_want)"
else
  bad "rev rest payload sum differs from the Phase 11 data"
fi
if [ "$(payload_sum models/offlattice_rev12_gain87.safetensors 1104)" = "402" ]; then
  ok "gain87 payload sums to 402 (21 terms x4 x3 + 25 terms x2 x3)"
else
  bad "gain87 payload sum is not 402"
fi
_pos_want="$(awk '$1 == "coord" { for (i = 3; i <= NF; i++) s += $i } END { print s + 0 }' examples/offlattice_tensor12_data.txt)"
if [ "$(payload_sum models/offlattice_rev12_pos0.safetensors 288)" = "$_pos_want" ]; then
  ok "pos0 payload sums to the input coordinate sum ($_pos_want)"
else
  bad "pos0 payload sum differs from the input coordinates"
fi
if [ "$(payload_sum models/offlattice_rev12_vel0.safetensors 288)" = "0" ]; then
  ok "vel0 payload is all zeros"
else
  bad "vel0 payload is not all zeros"
fi

# --- 5. revcheck: i64 tensor inverses exact -----------------------------------------
"$COYOTE" revcheck "$MODEL" >"$TMP/revcheck.log" 2>&1
contains "revcheck proves kick inverse exact" "kick ↔ kick_inv                      max|Δ| 0.000000" "$TMP/revcheck.log"
contains "revcheck proves drift inverse exact" "drift ↔ drift_inv                    max|Δ| 0.000000" "$TMP/revcheck.log"
if grep -q 'inv∘f = id' "$TMP/revcheck.log"; then
  ok "revcheck proves inv∘f = id on the i64 rung"
else
  bad "revcheck did not prove inv∘f = id"
fi

# --- 6. direct i64 gate lowering: zero garbage ---------------------------------------
"$COYOTE" rev_emit "$MODEL" --tensor -o /dev/null >"$TMP/emit.log" 2>&1
emit_rc=$?
if [ "$emit_rc" -eq 0 ]; then
  ok "rev_emit completes on the i64 tensor kernel (supported + verified)"
else
  bad "rev_emit failed on the i64 tensor kernel (rc=$emit_rc)"
  tail -14 "$TMP/emit.log" >&2 || true
fi
contains "kick lowers to exactly 7707596 gates, zero garbage" "kick gates=7707596 garbage=0" "$TMP/emit.log"
contains "drift lowers to exactly 54972 gates, zero garbage" "drift gates=54972 garbage=0" "$TMP/emit.log"
"$COYOTE" therm "$MODEL" >"$TMP/therm.log" 2>&1
contains "therm counts the i64 tensor netlist" "gates 7762568" "$TMP/therm.log"
contains "therm reports zero garbage bits" "garbage 0 bits" "$TMP/therm.log"
contains "therm reports zero Landauer floor" "Landauer 0.000e0 J" "$TMP/therm.log"

# --- 7. composed run: trajectory ≡ independent reference, exact rewind ----------------
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
grep -E '^(residues|force_terms|steps|final|recovered|result) ' "$TMP/run1.log" > "$TMP/run1.out"
grep -E '^(residues|force_terms|steps|final|recovered|result) ' "$TMP/run2.log" > "$TMP/run2.out"
if cmp -s "$TMP/run1.out" "$TMP/run2.out"; then
  ok "the i64 rev simulation is byte-for-byte deterministic (program output)"
else
  bad "the i64 rev simulation is not deterministic"
fi
contains "the rev simulation reports 12 residues" "residues 12" "$TMP/run1.log"
contains "the rev simulation has 46 force terms" "force_terms 46" "$TMP/run1.log"
contains "the rev simulation recovers bit-exactly" "recovered 1" "$TMP/run1.log"
contains "the rev simulation succeeds" "result ok" "$TMP/run1.log"
grep '^final ' "$TMP/run1.log" > "$TMP/rev_final.txt"
nfin="$(wc -l < "$TMP/rev_final.txt" | tr -d ' ')"
if [ "$nfin" -eq 72 ]; then
  ok "the rev kernel prints the full 72-lane final state"
else
  bad "the rev kernel printed $nfin final lanes (expected 72)"
fi
"$COYOTE" run tools/tensor_ref12.cy --cpu >"$TMP/ref.log" 2>&1
grep '^state ' "$TMP/ref.log" | sed 's/^state/final/' > "$TMP/ref_final.txt"
diffs="$(paste "$TMP/rev_final.txt" "$TMP/ref_final.txt" | awk '$3 + 0 != $6 + 0 { n++ } END { print n + 0 }')"
if [ "$diffs" -eq 0 ]; then
  ok "the i64 rev trajectory matches the independent tensor_ref trajectory lane-for-lane"
else
  bad "the i64 rev trajectory differs from tensor_ref on $diffs lanes"
fi

# --- 8. revck class rejects non-lowerable i64 bodies ----------------------------------
cat > "$TMP/bad_mul.cy" <<'EOF'
rev fn bad(vel: i64[4], pos: i64[4]) -> i64[4] {
    var v = vel
    let d = pos * pos
    v += d
    v
}

host fn main() -> i64 {
    print("x")
    return 0
}
EOF
if "$COYOTE" check "$TMP/bad_mul.cy" >"$TMP/bad_mul.log" 2>&1; then
  bad "tensor x tensor multiplication was accepted"
else
  ok "tensor x tensor multiplication is rejected"
fi
contains "the mul rejection names the i64 class" "i64 tensor rung" "$TMP/bad_mul.log"
cat > "$TMP/bad_idx.cy" <<'EOF'
rev fn bad(vel: i64[4], pos: i64[4]) -> i64[4] {
    var v = vel
    let d = pos[1]
    v += d
    v
}

host fn main() -> i64 {
    print("x")
    return 0
}
EOF
if "$COYOTE" check "$TMP/bad_idx.cy" >"$TMP/bad_idx.log" 2>&1; then
  bad "indexing inside an i64 rev fn was accepted"
else
  ok "indexing inside an i64 rev fn is rejected"
fi
contains "the index rejection names the i64 class" "i64 tensor rung" "$TMP/bad_idx.log"

# --- 9. certificate ---------------------------------------------------------------------
if "$COYOTE" certify --check "$CERT" >"$TMP/cert.log" 2>&1; then
  ok "certify --check accepts the i64 rev kernel certificate"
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

# --- 10. generator rejects garbage tokens (no silent zero coordinates) ------------------
awk '/^coord/{c++; if(c==1){print "coord 0 abc 0 0"; next}} {print}' \
  examples/offlattice_1l2y12.input > "$TMP/garbage.input"
printf '%s\n' "$TMP/garbage.input" "$TMP/garbage_model.cy" "$TMP/garbage_" \
  > gen_offlattice_rev_job.txt
"$COYOTE" run tools/gen_offlattice_rev.cy --cpu >"$TMP/garbage.log" 2>&1
contains "the rev generator rejects a garbage coordinate token" "bad_token" "$TMP/garbage.log"
if [ -f "$TMP/garbage_model.cy" ]; then
  bad "the rev generator emitted a model from garbage input"
else
  ok "no model is emitted from garbage input"
fi

# --- 11. no Python ------------------------------------------------------------------------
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
printf '\033[32m✓ %d checks passed — static i64 tensors are reversible at gate level with zero garbage, end to end\033[0m\n' "$PASS"
