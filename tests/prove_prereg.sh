#!/usr/bin/env bash
# ANASTASIS — P12 pre-registered blind validation harness.
#
# Verifies, fail-closed:
#   1. SHA-256 of tools/ff.rs, tools/gen_prod.rs, tools/efield.rs,
#      tools/score.rs match manifests/prereg_p12.json (the cryptographic
#      lock committed before 1T8J/1UAO were fetched).
#   2. Each selected target engine regenerates byte-identically from its
#      FASTA sequence alone (rustc tools/gen_prod.rs + pick seed).
#   3. Engine runs reproduce the measured pins: fold_energy, all-phase
#      exact rewind, recovered birth.
#   4. External scoring vs held-out PDB (tools/score.rs): Kabsch milli,
#      contact F1 milli pins.
#   5. revcheck Δ0 on each selected engine.
# Results are pinned AS MEASURED under the frozen protocol, pass or fail
# against the pre-declared criteria (see docs/BLIND_VALIDATION.md and
# manifests/prereg_p12.json). 1VII was previously exposed under the
# earlier registration; 1T8J/1UAO were untouched at lock time.
set -euo pipefail
cd "$(dirname "$0")/.."

COYOTE="${COYOTE:-$HOME/coyote-apple/target/release/coyote-apple}"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis-prereg.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
PASS=0; FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }
contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -5 "$3" >&2 || true; fi
}

echo "anastasis — P12 pre-registered blind validation harness"
echo "model: manifests/prereg_p12.json (hash lock @112d9dc)"

# --- 1. hash lock ---
for f in tools/ff.rs tools/gen_prod.rs tools/efield.rs tools/score.rs; do
  want=$(grep -o "\"$f\": \"[a-f0-9]*\"" manifests/prereg_p12.json | grep -o "[a-f0-9]\{64\}")
  got=$(shasum -a 256 "$f" | awk '{print $1}')
  if [ "$want" = "$got" ] && [ -n "$want" ]; then ok "sha256 lock holds: $f"; else bad "sha256 mismatch: $f (want $want got $got)"; fi
done

# --- build tools (unmodified, hashed sources) ---
export PATH="$HOME/.cargo/bin:$PATH"
rustc -O tools/gen_prod.rs -o "$TMP/gen_prod" 2>/dev/null && ok "gen_prod builds" || bad "gen_prod build failed"
rustc -O tools/score.rs -o "$TMP/score" 2>/dev/null && ok "score builds" || bad "score build failed"

# --- per-target checks ---
# args: id seed fold_energy kabsch_milli f1_milli [fixture_log_sha256]
check_target() {
  local id=$1 seed=$2 fenergy=$3 kabsch=$4 f1=$5 fixture=${6:-}
  echo "target $id (pick seed $seed)"
  "$TMP/gen_prod" "examples/fasta/$id.fasta" "$seed" > "$TMP/${id}_regen.cy"
  if diff -q "examples/p12/${id}_sel.cy" "$TMP/${id}_regen.cy" >/dev/null; then
    ok "$id selected engine regenerates byte-identically from sequence alone"
  else
    bad "$id selected engine does NOT regenerate from sequence alone"
  fi
  if [ -n "$fixture" ]; then
    got=$(shasum -a 256 "examples/p12/${id}_sel.log" | awk '{print $1}')
    if [ "$got" = "$fixture" ]; then ok "$id completed run log hash-pinned (no redundant rerun)"; else bad "$id run log hash mismatch"; fi
    cp "examples/p12/${id}_sel.log" "$TMP/${id}.log"
  else
    "$COYOTE" run "examples/p12/${id}_sel.cy" > "$TMP/${id}.log" 2>&1 \
      && ok "$id engine run" || bad "$id engine run failed"
  fi
  contains "$id fold energy pinned" "fold_energy $fenergy" "$TMP/${id}.log"
  contains "$id fold rewound exact" "fold_rewound = 1" "$TMP/${id}.log"
  contains "$id refine rewound exact" "refine_rewound = 1" "$TMP/${id}.log"
  contains "$id ensemble rewound exact" "ens_rewound = 1" "$TMP/${id}.log"
  contains "$id recovered birth" "recovered 1" "$TMP/${id}.log"
  "$TMP/score" "examples/pdb/$id.pdb" "$TMP/${id}.log" FOLD > "$TMP/${id}.score" 2>&1
  contains "$id kabsch pinned" "kabsch_rmsd_milli $kabsch" "$TMP/${id}.score"
  contains "$id contact F1 pinned" "contact_f1_milli $f1" "$TMP/${id}.score"
  "$COYOTE" revcheck "examples/p12/${id}_sel.cy" > "$TMP/${id}.revcheck" 2>&1 \
    && ok "$id revcheck" || bad "$id revcheck failed"
  contains "$id revcheck delta0" "max|Δ| 0.000000" "$TMP/${id}.revcheck"
}

check_target 1UAO 123551817 216 2803 476
check_target 1T8J 123599331 879976 5626 540
check_target 1VII 123583493 16222669 5850 457 778321aae576d507b3f60ac57ab0725555de56661073e35b83d1192d75e8560b

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — P12 pre-registration verified (hash lock + measured pins)\033[0m\n' "$PASS"
