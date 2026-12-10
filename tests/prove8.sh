#!/usr/bin/env bash
# ANASTASIS — Phase 8 proof harness (CLI, tape, verifier, demo).
#
# Proves the product surface is fail-closed:
#   1. the CLI reports the tape format and version;
#   2. `anastasis tape` is byte-reproducible;
#   3. `anastasis verify` re-derives program, certificate, and trajectory;
#   4. a changed digest, program hash, or certificate hash fails;
#   5. `anastasis doctor` accepts the environment;
#   6. `anastasis demo` reproduces the surface in under 10 minutes.
set -euo pipefail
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

TAPE="${TAPE:-tapes/cipher.tape}"
TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis8.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT
PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

sha() { shasum -a 256 "$1" | awk '{print $1}'; }

echo "anastasis — Phase 8 harness (CLI, tape, verifier, demo)"
echo "engine: $COYOTE"
echo "tape:   $TAPE"
echo

# --- 1. version and tape format --------------------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
if grep -q 'anastasis-tape/1' "$TMP/version.log"; then
  ok "CLI reports the tape format"
else
  bad "CLI does not report anastasis-tape/1"
fi

# --- 2. tape is byte-reproducible ------------------------------------------
before="$(sha "$TAPE")"
if ./bin/anastasis tape >"$TMP/tape.log" 2>&1; then
  ok "anastasis tape regenerates the tape"
else
  bad "anastasis tape failed"
  tail -20 "$TMP/tape.log" >&2 || true
fi
after="$(sha "$TAPE")"
if [ "$before" = "$after" ]; then
  ok "tape regeneration is byte-identical ($after)"
else
  bad "tape regeneration changed the file ($before → $after)"
fi

# --- 3. the verifier accepts the real tape ---------------------------------
if ./bin/anastasis verify "$TAPE" >"$TMP/verify.log" 2>&1; then
  ok "anastasis verify accepts the tape"
else
  bad "anastasis verify rejected the real tape"
  tail -20 "$TMP/verify.log" >&2 || true
fi
for claim in "program hash matches" "certificate hash matches" \
             "every claim in" "recovered bit-exactly" "digest reproduced"; do
  if grep -q "$claim" "$TMP/verify.log"; then
    ok "verifier checked: $claim"
  else
    bad "verifier did not report: $claim"
  fi
done

# --- 4. tampering is rejected ----------------------------------------------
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

# --- 5. doctor --------------------------------------------------------------
if ./bin/anastasis doctor >"$TMP/doctor.log" 2>&1; then
  ok "anastasis doctor accepts the environment"
else
  bad "anastasis doctor found problems"
  tail -20 "$TMP/doctor.log" >&2 || true
fi
for c in certs/*.cert.json; do
  if grep -qF "$c" "$TMP/doctor.log"; then
    ok "doctor verified $c"
  else
    bad "doctor skipped $c"
  fi
done

# --- 6. the demo is reproducible under 10 minutes ---------------------------
if ./bin/anastasis demo >"$TMP/demo.log" 2>&1; then
  ok "anastasis demo completed"
else
  bad "anastasis demo failed"
  tail -30 "$TMP/demo.log" >&2 || true
fi
if grep -q "under 10 minutes" "$TMP/demo.log"; then
  ok "$(grep 'demo wall time' "$TMP/demo.log")"
else
  bad "demo did not finish under 10 minutes"
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — the product surface is fail-closed\033[0m\n' "$PASS"
