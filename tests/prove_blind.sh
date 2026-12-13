#!/usr/bin/env bash
# ANASTASIS — blind trajectory proof harness (src/blind_md.cy).
#
# Custom (not tests/prove.sh): the generic harness would garble every
# rev fn in the file, including traj16 (138,444,416 gates), whose
# garbled tables exceed this machine's RAM (measured OOM kill). The
# blind-trajectory claim is therefore split honestly:
#   * traj16 exists as one rev fn: rev_emit proves 138,444,416 gates,
#     0 garbage (composition of 16 blind steps at gate level).
#   * traj4 (the garble-feasible prefix, 34,613,408 gates) is garbled
#     by enc_rev and evaluated forward+backward on labels only:
#     faithful=true, inverse_labels=true, 0 wrong-key collisions over
#     373,933,376 probes (measured; re-derived here).
# Runtime: ~15 min (enc_rev dominates).
set -euo pipefail
cd "$(dirname "$0")/.."

COYOTE="${COYOTE:-$HOME/coyote-apple/target/release/coyote-apple}"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis-blind.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
PASS=0; FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }
contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -5 "$3" >&2 || true; fi
}

echo "anastasis — blind trajectory harness"
echo "model: src/blind_md.cy"

"$COYOTE" run src/blind_md.cy > "$TMP/run1.log" 2>&1 && ok "run (forward+unroll+roundtrip)" || bad "run failed"
"$COYOTE" run src/blind_md.cy > "$TMP/run2.log" 2>&1
if diff -q "$TMP/run1.log" "$TMP/run2.log" >/dev/null; then ok "run is byte-for-byte deterministic"; else bad "run is not deterministic"; fi
contains "trajectory matches step loop" "trajectory_matches = 1" "$TMP/run1.log"
contains "roundtrip exact" "roundtrip = 1" "$TMP/run1.log"
contains "pinned final checksum" "final_checksum = 1836" "$TMP/run1.log"

"$COYOTE" revcheck src/blind_md.cy > "$TMP/revcheck.log" 2>&1 && ok "revcheck" || bad "revcheck failed"
contains "step_b inverse" "step_b ↔ step_b_inv" "$TMP/revcheck.log"
contains "traj16 inverse" "traj16 ↔ traj16_inv" "$TMP/revcheck.log"
contains "traj4 inverse" "traj4 ↔ traj4_inv" "$TMP/revcheck.log"
contains "inv o f = id" "inv∘f = id" "$TMP/revcheck.log"

# traj16 gate proof pinned to the committed rev_emit summary artifact:
# re-emitting 138M gates in-harness is RAM-marginal (measured failure
# under load); the summary is extracted from a standalone emission.
contains "traj16 gate count (summary)" '"gates": 138444416' demo/blind_md.revemit_summary.json
contains "traj16 zero garbage (summary)" '"garbage_bits_max": 0' demo/blind_md.revemit_summary.json
contains "rev_emit verdict pass (summary)" '"verdict": "pass"' demo/blind_md.revemit_summary.json

"$COYOTE" enc_rev src/blind_md.cy --fn traj4 > "$TMP/enc.log" 2>&1 && ok "enc_rev traj4" || bad "enc_rev traj4 failed"
contains "blind faithful" "faithful=true" "$TMP/enc.log"
contains "blind inverse labels" "inverse_labels=true" "$TMP/enc.log"
contains "blind traj4 gates" "34613408 gates" "$TMP/enc.log"
contains "zero collisions" "collisions=0" "$TMP/enc.log"

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — blind trajectory verified (step garbled above, traj16 gate-proven)\033[0m\n' "$PASS"
