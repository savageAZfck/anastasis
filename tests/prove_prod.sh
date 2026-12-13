#!/usr/bin/env bash
# ANASTASIS — production MD engine harness (src/prod_md.cy).
#
# Custom (not tests/prove.sh): md_step uses variable multiplication and
# division (LJ/Coulomb), so rev_emit reports it unsupported — the
# harness pins that honestly instead of pretending a gate claim.
# Pins are the MEASURED outcomes of the shipped configuration
# (blind fold collapses but wrong topology; refinement drifts in a
# shallow basin; ensemble decorrelates at 1L2Y's zeroed B-factors).
# Exact rewind is asserted in-program across all three phases.
set -euo pipefail
cd "$(dirname "$0")/.."

COYOTE="${COYOTE:-$HOME/coyote-apple/target/release/coyote-apple}"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis-prod.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
PASS=0; FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }
contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -5 "$3" >&2 || true; fi
}

echo "anastasis — production MD harness"
echo "model: src/prod_md.cy"

"$COYOTE" run src/prod_md.cy > "$TMP/run1.log" 2>&1 && ok "run (fold+refine+ensemble+rewinds)" || bad "run failed"
"$COYOTE" run src/prod_md.cy > "$TMP/run2.log" 2>&1
if diff -q "$TMP/run1.log" "$TMP/run2.log" >/dev/null; then ok "run is byte-for-byte deterministic"; else bad "run is not deterministic"; fi

contains "blind RMSD pinned"        "rmsd_blind 75290"        "$TMP/run1.log"
contains "refine start pinned"      "rmsd_refine_start 3015"  "$TMP/run1.log"
contains "refined RMSD pinned"      "rmsd_refined 6976"       "$TMP/run1.log"
contains "corr pinned (zeroed B-factors in 1L2Y)" "rmsf_corr_milli 0" "$TMP/run1.log"
contains "KE temp pinned"           "ke_temp_milli 126767"    "$TMP/run1.log"
contains "fold rewound exact"       "fold_rewound = 1"        "$TMP/run1.log"
contains "refine rewound exact"     "refine_rewound = 1"      "$TMP/run1.log"
contains "ensemble rewound exact"   "ens_rewound = 1"         "$TMP/run1.log"
contains "recovered birth"          "recovered 1"             "$TMP/run1.log"

"$COYOTE" revcheck src/prod_md.cy > "$TMP/revcheck.log" 2>&1 && ok "revcheck" || bad "revcheck failed"
contains "md_step inverse"    "md_step ↔ md_step_inv"    "$TMP/revcheck.log"
contains "inv o f = id"       "inv∘f = id"               "$TMP/revcheck.log"

"$COYOTE" revtrain src/prod_md.cy --steps 64 > "$TMP/revtrain.log" 2>&1 && ok "revtrain" || bad "revtrain failed"
contains "chain recovered bit-exact" "recovered bit-exact" "$TMP/revtrain.log"
contains "zero garbage"              "garbage 0 bits"      "$TMP/revtrain.log"

# Gate lowering is documented-unsupported for md_step (variable mul/div
# in LJ/Coulomb terms): rev_emit must say so, not silently pass.
"$COYOTE" rev_emit src/prod_md.cy > "$TMP/revemit.json" 2>/dev/null || true
contains "rev_emit unsupported documented" '"unsupported": 1' "$TMP/revemit.json"
contains "rev_emit verdict fail (honest)"  '"verdict": "fail"' "$TMP/revemit.json"

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — production engine verified (physics outcomes pinned as measured)\033[0m\n' "$PASS"
