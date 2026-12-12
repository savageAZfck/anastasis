#!/usr/bin/env bash
# ANASTASIS — Phase 18 proof harness (composed-step i64 tensor rev kernel).
#
# One `rev host fn step` over struct-of-tensors state (pos/vel as
# i64[20,3] fields) performs a whole velocity-Verlet step — half-kick,
# drift, half-kick — with the force as dense incidence matmul by
# frozen params. Proves, fail-closed:
#   1. the composed model regenerates byte-identically (clean root too);
#   2. revcheck proves step_inv∘step = id (max|Δ| 0.000000);
#   3. rev_emit lowers the composed step directly (38,229,100 gates,
#      garbage 0) and therm agrees (0 garbage bits, 0 J);
#   4. the composed trajectory matches the independent tensor_ref
#      trajectory lane-for-lane and rewinds bit-exactly;
#   5. garbage tokens reject at generation (no silent zero coords);
#   6. certify --check holds all fifteen claims;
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

MODEL="src/offlattice_tensor_step.cy"
CERT="certs/offlattice_tensor_step.cert.json"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis18.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT
mkdir -p "$TMP/root/examples" "$TMP/root/src" "$TMP/root/tools"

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

echo "anastasis — Phase 18 harness (composed-step i64 tensor rev kernel)"
echo "engine: $COYOTE"

# --- 1. tools ---------------------------------------------------------------------
ok_if "tools/gen_offlattice_step.cy typechecks" "$COYOTE" check tools/gen_offlattice_step.cy
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI exposes the composed step model" "src/offlattice_tensor_step.cy" "$TMP/version.log"

# --- 2. gen18 byte-idempotence ------------------------------------------------------
before="$(sha "$MODEL")"
if ./bin/anastasis gen18 >"$TMP/gen18.log" 2>&1; then
  ok "anastasis gen18 runs"
else
  bad "anastasis gen18 failed"
  tail -20 "$TMP/gen18.log" >&2 || true
fi
contains "the generator reports 87 terms" "total_terms 87" "$TMP/gen18.log"
if [ "$before" = "$(sha "$MODEL")" ]; then
  ok "gen18 regenerates the composed model byte-identically"
else
  bad "gen18 output differs from the committed model"
fi

# --- 3. clean-root regeneration --------------------------------------------------------
cp examples/offlattice_1l2y.input "$TMP/root/examples/"
cp tools/gen_offlattice_step.cy "$TMP/root/tools/"
printf '%s\n' "examples/offlattice_1l2y.input" "src/offlattice_tensor_step.cy" \
  > "$TMP/root/gen_offlattice_step_job.txt"
if (cd "$TMP/root" && "$COYOTE" run tools/gen_offlattice_step.cy --cpu) >"$TMP/regen.log" 2>&1; then
  ok "the step generator runs in a clean root"
else
  bad "the step generator failed in a clean root"
  tail -20 "$TMP/regen.log" >&2 || true
fi
if cmp -s "$MODEL" "$TMP/root/src/offlattice_tensor_step.cy"; then
  ok "src/offlattice_tensor_step.cy is byte-identical to the generator output"
else
  bad "src/offlattice_tensor_step.cy does not match the generator output"
fi
ok_if "the composed model typechecks (params present)" "$COYOTE" check "$MODEL"

# --- 4. revcheck: composed inverse exact ---------------------------------------------
"$COYOTE" revcheck "$MODEL" >"$TMP/revcheck.log" 2>&1
contains "revcheck proves step inverse exact" "step ↔ step_inv                      max|Δ| 0.000000" "$TMP/revcheck.log"
if grep -q 'inv∘f = id' "$TMP/revcheck.log"; then
  ok "revcheck proves inv∘f = id on the composed step"
else
  bad "revcheck did not prove inv∘f = id"
fi

# --- 5. direct gate lowering of the composed step -------------------------------------
"$COYOTE" rev_emit "$MODEL" -o /dev/null >"$TMP/emit.log" 2>&1
emit_rc=$?
if [ "$emit_rc" -eq 0 ]; then
  ok "rev_emit completes on the composed step (supported + verified)"
else
  bad "rev_emit failed on the composed step (rc=$emit_rc)"
  tail -14 "$TMP/emit.log" >&2 || true
fi
contains "step lowers to exactly 38229100 gates, zero garbage" "step gates=38229100 garbage=0" "$TMP/emit.log"
# therm retries ride out transient filesystem stalls on synced folders.
therm_ok=0
for attempt in 1 2 3; do
  if "$COYOTE" therm "$MODEL" >"$TMP/therm.log" 2>&1; then therm_ok=1; break; fi
  sleep 2
done
if [ "$therm_ok" = "1" ]; then
  ok "therm completes on the composed step"
else
  bad "therm failed on the composed step"
  tail -14 "$TMP/therm.log" >&2 || true
fi
contains "therm counts the composed netlist" "gates 38229100" "$TMP/therm.log"
contains "therm reports zero garbage bits" "garbage 0 bits" "$TMP/therm.log"
contains "therm reports zero Landauer floor" "Landauer 0.000e0 J" "$TMP/therm.log"

# --- 6. composed run: trajectory ≡ independent reference, exact rewind ----------------
"$COYOTE" run "$MODEL" --cpu >"$TMP/run1.log" 2>&1
"$COYOTE" run "$MODEL" --cpu >"$TMP/run2.log" 2>&1
grep -E '^(residues|force_terms|steps|final|recovered|result) ' "$TMP/run1.log" > "$TMP/run1.out"
grep -E '^(residues|force_terms|steps|final|recovered|result) ' "$TMP/run2.log" > "$TMP/run2.out"
if cmp -s "$TMP/run1.out" "$TMP/run2.out"; then
  ok "the composed simulation is deterministic (program output)"
else
  bad "the composed simulation is not deterministic"
fi
contains "the composed run reports 20 residues" "residues 20" "$TMP/run1.log"
contains "the composed run has 87 force terms" "force_terms 87" "$TMP/run1.log"
contains "the composed run recovers bit-exactly" "recovered 1" "$TMP/run1.log"
contains "the composed run succeeds" "result ok" "$TMP/run1.log"
grep '^final ' "$TMP/run1.log" > "$TMP/step_final.txt"
nfin="$(wc -l < "$TMP/step_final.txt" | tr -d ' ')"
if [ "$nfin" -eq 120 ]; then
  ok "the composed kernel prints the full 120-lane final state"
else
  bad "the composed kernel printed $nfin final lanes (expected 120)"
fi
"$COYOTE" run tools/tensor_ref.cy --cpu >"$TMP/ref.log" 2>&1
grep '^state ' "$TMP/ref.log" | sed 's/^state/final/' > "$TMP/ref_final.txt"
diffs="$(paste "$TMP/step_final.txt" "$TMP/ref_final.txt" | awk '$3 + 0 != $6 + 0 { n++ } END { print n + 0 }')"
if [ "$diffs" -eq 0 ]; then
  ok "the composed trajectory matches the independent reference lane-for-lane"
else
  bad "the composed trajectory differs from the reference on $diffs lanes"
fi

# --- 7. garbage tokens reject at generation ----------------------------------------------
awk '/^coord/{c++; if(c==1){print "coord 0 abc 0 0"; next}} {print}' \
  examples/offlattice_1l2y.input > "$TMP/garbage.input"
printf '%s\n' "$TMP/garbage.input" "$TMP/garbage_model.cy" \
  > gen_offlattice_step_job.txt
"$COYOTE" run tools/gen_offlattice_step.cy --cpu >"$TMP/garbage.log" 2>&1
contains "the step generator rejects a garbage token" "bad_token" "$TMP/garbage.log"
if [ -f "$TMP/garbage_model.cy" ]; then
  bad "the step generator emitted a model from garbage input"
else
  ok "no model is emitted from garbage input"
fi

# --- 8. certificate -------------------------------------------------------------------------
if "$COYOTE" certify --check "$CERT" >"$TMP/cert.log" 2>&1; then
  ok "certify --check accepts the composed step certificate"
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

# --- 9. no Python ----------------------------------------------------------------------------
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
printf '\033[32m✓ %d checks passed — one rev fn carries the whole Verlet step, gates included\033[0m\n' "$PASS"
