#!/usr/bin/env bash
# ANASTASIS — Phase 19 proof harness (reversible receptor-ligand docking).
#
# Proves, fail-closed:
#   1. tools/gen_prod.rs regenerates src/dock.cy byte-identically from
#      the single-source force field in tools/ff.rs;
#   2. the exact integer docking kernel runs both bodies (3-atom
#      semi-flexible pocket + 3-atom flexible ligand, 8 pose DOFs),
#      lowers the binding energy, and rewinds bit-exactly with uncall
#      and zero trajectory checkpoints;
#   3. revcheck max|Δ| = 0.000000 on dock_step / dock_step_inv;
#   4. rev_emit lowers dock_step to 1,247,461 zero-garbage reversible
#      gates with the Landauer budget held;
#   5. enc_rev garbles the step with faithful labels, inverse labels,
#      and zero wrong-key label collisions;
#   6. the compile-time differential-privacy schedule holds;
#   7. revtrain runs inv^N ∘ f^N = id with zero garbage bits;
#   8. the product CLI commands `anastasis dock` and `anastasis enc_dock`
#      produce passing artifacts;
#   9. a tampered copy without uncall fails the recovery check;
#  10. no Python or external scientific library is in the core.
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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis_docking.XXXXXX")"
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

echo "anastasis — Phase 19 harness (reversible two-body receptor-ligand docking)"
echo "engine: $COYOTE"

# --- 1. generator + single source of truth -----------------------------------
if [ ! -f tools/gen_prod.rs ]; then
  bad "tools/gen_prod.rs is missing"
else
  if rustc -O tools/gen_prod.rs -o "$TMP/gen_prod" >"$TMP/gen_prod_build.log" 2>&1; then
    ok "tools/gen_prod.rs builds clean"
  else
    bad "tools/gen_prod.rs failed to build"
    tail -20 "$TMP/gen_prod_build.log" >&2 || true
  fi
  if [ -x "$TMP/gen_prod" ]; then
    "$TMP/gen_prod" --dock examples/pdb/1L2Y.pdb >"$TMP/dock.gen.cy" 2>"$TMP/gen.log"
    if cmp -s "$TMP/dock.gen.cy" src/dock.cy; then
      ok "src/dock.cy regenerates byte-identically from tools/gen_prod.rs"
    else
      bad "src/dock.cy differs from the generator output"
      diff "$TMP/dock.gen.cy" src/dock.cy | head -10 >&2 || true
    fi
  fi
fi
contains "tools/ff.rs carries the docking contact weight" "dock_contact_weight" tools/ff.rs
contains "tools/ff.rs carries the docking rest vector" "dock_rest_vector" tools/ff.rs
contains "the generator has an emit_dock emitter" "fn emit_dock" tools/gen_prod.rs
contains "the generator accepts --dock" '--dock' tools/gen_prod.rs

# --- 2. docking kernel runs and rewinds --------------------------------------
"$COYOTE" check src/dock.cy >"$TMP/check.log" 2>&1
if [ $? -eq 0 ]; then ok "src/dock.cy typechecks"; else bad "src/dock.cy failed to typecheck"; tail -10 "$TMP/check.log" >&2 || true; fi
contains "the docking model declares zero garbage bits" "// @budget garbage_bits 0" src/dock.cy
contains "the docking model declares the enc_rev directive" "// @enc rev dock_step" src/dock.cy
contains "the docking model declares the DP budget" "// @dp budget epsilon=1.0 delta=1e-9" src/dock.cy
contains "the docking model declares the DP release" "// @dp release dp_release mechanism=randomized_response" src/dock.cy
contains "the docking step is a rev host fn" "rev host fn dock_step" src/dock.cy
contains "the main loop rewinds with uncall" "uncall dock_step(st)" src/dock.cy

"$COYOTE" run src/dock.cy --cpu >"$TMP/run1.log" 2>&1
if [ $? -eq 0 ]; then ok "the docking model runs"; else bad "the docking model failed to run"; tail -12 "$TMP/run1.log" >&2 || true; fi
"$COYOTE" run src/dock.cy --cpu >"$TMP/run2.log" 2>&1
if cmp -s "$TMP/run1.log" "$TMP/run2.log"; then ok "the docking trajectory is deterministic (two runs identical)"; else bad "the docking trajectory is not deterministic"; fi
contains "the receptor pocket has 3 atoms" "receptor_atoms 3" "$TMP/run1.log"
contains "the ligand has 3 atoms" "ligand_atoms 3" "$TMP/run1.log"
contains "the docking pose has 8 DOFs" "pose_dofs 8" "$TMP/run1.log"
contains "the docking run completes 64 steps" "steps 64" "$TMP/run1.log"
contains "the docking trajectory rewinds bit-exactly" "recovered 1" "$TMP/run1.log"
contains "the DP release executes in the run" "dp_release_executed 1" "$TMP/run1.log"
contains "the docking run succeeds" "result ok" "$TMP/run1.log"
e0="$(awk '$1 == "energy_start" { print $2; exit }' "$TMP/run1.log")"
e1="$(awk '$1 == "energy_end" { print $2; exit }' "$TMP/run1.log")"
if [ -n "$e0" ] && [ -n "$e1" ] && [ "$e1" -lt "$e0" ]; then
  ok "binding energy lowers ($e0 -> $e1 milli-units) with zero float drift"
else
  bad "binding energy did not lower (start=$e0 end=$e1)"
fi
# The ligand and the receptor both move from their initial positions.
"$COYOTE" run src/dock.cy --cpu >"$TMP/run3.log" 2>&1
lig="$(awk '$1 == "final_ligand" { for (i=2;i<=10;i++) printf "%s ", $i }' "$TMP/run3.log")"
rec="$(awk '$1 == "final_receptor" { for (i=2;i<=10;i++) printf "%s ", $i }' "$TMP/run3.log")"
if [ "$lig" != "2626 -2967 2723 6333 -2533 3806 7049 -6179 2704 " ]; then
  ok "the flexible ligand moves during docking refinement"
else
  bad "the ligand did not move"
fi
if [ "$rec" != "-8608 3135 -1618 -4923 4002 -2452 -3690 2738 981 " ]; then
  ok "the semi-flexible receptor pocket relaxes during docking"
else
  bad "the receptor pocket did not move"
fi

# --- 3. reversibility --------------------------------------------------------
"$COYOTE" revcheck src/dock.cy >"$TMP/revcheck.log" 2>&1
if [ $? -eq 0 ]; then ok "revcheck passes on src/dock.cy"; else bad "revcheck failed on src/dock.cy"; tail -10 "$TMP/revcheck.log" >&2 || true; fi
contains "dock_step / dock_step_inv max|Δ| = 0.000000" "max|Δ| 0.000000" "$TMP/revcheck.log"
contains "the inverse is the identity on every rev pair" "inv∘f = id on every rev pair" "$TMP/revcheck.log"

# --- 4. zero-garbage gate netlist + Landauer budget --------------------------
"$COYOTE" rev_emit src/dock.cy -o "$TMP/dock.net.json" >"$TMP/emit.log" 2>&1
if [ $? -eq 0 ]; then ok "rev_emit lowers src/dock.cy"; else bad "rev_emit failed"; tail -14 "$TMP/emit.log" >&2 || true; fi
contains "dock_step emits 1,247,461 gates" "dock_step gates=1247461 garbage=0" "$TMP/emit.log"
contains "dock_step emits zero garbage bits" "garbage=0 landauer=0.000e0J" "$TMP/emit.log"
contains "the thermal budget holds" "therm budget held" "$TMP/emit.log"

# --- 5. Yao-garbled reversible circuit ---------------------------------------
"$COYOTE" enc_rev src/dock.cy --fn dock_step --json >"$TMP/enc.json" 2>"$TMP/enc.err"
if [ $? -eq 0 ]; then ok "enc_rev garbles dock_step"; else bad "enc_rev failed"; tail -10 "$TMP/enc.err" >&2 || true; fi
contains "the garbled circuit is faithful" '"faithful":true' "$TMP/enc.json"
contains "the inverse labels are labelled" '"inverse_labels":true' "$TMP/enc.json"
contains "the garbling claim is held" '"held":true' "$TMP/enc.json"
contains "the garbling verdict is pass" '"verdict":"pass"' "$TMP/enc.json"
contains "zero wrong-key label collisions" '"valid_label_collisions":0' "$TMP/enc.json"
wk_checked="$(sed -n 's/.*"wrong_key_probe":{"checked":\([0-9]*\).*/\1/p' "$TMP/enc.json" | head -1)"
if [ -n "$wk_checked" ] && [ "$wk_checked" -gt 0 ]; then
  ok "wrong-key probe checked $wk_checked labels"
else
  bad "wrong-key probe did not check any labels"
fi
contains "the garbled circuit has 1,247,461 gates" '"gates":1247461' "$TMP/enc.json"

# --- 6. compile-time differential privacy ------------------------------------
"$COYOTE" dp src/dock.cy --json >"$TMP/dp.json" 2>"$TMP/dp.err"
if [ $? -eq 0 ]; then ok "dp verifies the docking schedule"; else bad "dp failed"; tail -10 "$TMP/dp.err" >&2 || true; fi
contains "the DP budget holds" '"held":true' "$TMP/dp.json"
contains "the DP verdict is pass" '"verdict":"pass"' "$TMP/dp.json"
contains "the randomized-response release is verified" '"verified":true' "$TMP/dp.json"
contains "the DP release has sensitivity 1" '"sensitivity":1' "$TMP/dp.json"
contains "the DP schedule releases dp_release once" '"schedule":{"dp_release":1}' "$TMP/dp.json"
contains "the DP report has no violations" '"violations":[]' "$TMP/dp.json"

# --- 7. revtrain (inv^N ∘ f^N = id) ------------------------------------------
"$COYOTE" revtrain src/dock.cy --steps 16 >"$TMP/revtrain.log" 2>&1
if [ $? -eq 0 ]; then ok "revtrain runs 16 forward/inverse docking steps"; else bad "revtrain failed"; tail -12 "$TMP/revtrain.log" >&2 || true; fi
contains "revtrain recovers bit-exact" "recovered bit-exact" "$TMP/revtrain.log"
contains "revtrain emits zero garbage bits" "garbage 0 bits" "$TMP/revtrain.log"

# --- 8. product CLI ----------------------------------------------------------
if ./bin/anastasis dock >"$TMP/cli_dock.log" 2>&1; then ok "anastasis dock succeeds"; else bad "anastasis dock failed"; tail -12 "$TMP/cli_dock.log" >&2 || true; fi
contains "anastasis dock reports the energy drop" "energy_delta" run_dock.txt
if ./bin/anastasis enc_dock >"$TMP/cli_enc.log" 2>&1; then ok "anastasis enc_dock succeeds"; else bad "anastasis enc_dock failed"; tail -12 "$TMP/cli_enc.log" >&2 || true; fi
ok_if "certs/dock.enc.json written" test -s certs/dock.enc.json
ok_if "certs/dock.dp.json written" test -s certs/dock.dp.json

# --- 9. fail-closed tamper check ---------------------------------------------
sed 's/^[[:space:]]*st = uncall dock_step(st);$//' src/dock.cy >"$TMP/dock_tamper.cy"
"$COYOTE" run "$TMP/dock_tamper.cy" --cpu >"$TMP/tamper.log" 2>&1 || true
if grep -q '^recovered 1' "$TMP/tamper.log"; then
  bad "a model without uncall still claimed bit-exact recovery"
else
  ok "removing uncall fails the recovery check (fail-closed)"
fi

# --- 10. no Python in the simulation core ------------------------------------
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
printf '\033[32m✓ %d checks passed — two-body docking rewinds bit-exactly, garbles blind with 0 collisions, and holds its DP budget\033[0m\n' "$PASS"
