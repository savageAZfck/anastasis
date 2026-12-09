#!/usr/bin/env bash
# ANASTASIS — fail-closed proof harness.
#
# Runs the full coyote-apple proof stack over a model and asserts every
# claim. Exits non-zero on the first broken claim.
#
#   COYOTE=/path/to/coyote-apple ./tests/prove.sh
#   MODEL=src/hp3d.cy EXPECT_FINAL_POS=… ./tests/prove.sh
#
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

MODEL="${MODEL:-src/hp2d.cy}"
EXPECT_FINAL_POS="${EXPECT_FINAL_POS:-147513736694}"
EXPECT_BEST_ENERGY="${EXPECT_BEST_ENERGY:--8}"
EXPECT_FINAL_ENERGY="${EXPECT_FINAL_ENERGY:--5}"

# --- locate the engine -------------------------------------------------------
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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0

ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

run_step() {
  local label="$1" log="$2"; shift 2
  if "$@" >"$log" 2>&1; then
    ok "$label"
  else
    bad "$label (exit $?)"
    tail -20 "$log" >&2 || true
  fi
}

contains() {
  if grep -qF -- "$2" "$3"; then
    ok "$1"
  else
    bad "$1 (missing: $2)"
    tail -20 "$3" >&2 || true
  fi
}

echo "anastasis — proof harness"
echo "engine: $COYOTE"
echo "model:  $MODEL"
echo

# --- 1. the program typechecks ----------------------------------------------
run_step "check" "$TMP/check.log" "$COYOTE" check "$MODEL"

# --- 2. it runs, deterministically ------------------------------------------
run_step "run (forward)" "$TMP/run1.log" "$COYOTE" run "$MODEL" --cpu
run_step "run (again)"   "$TMP/run2.log" "$COYOTE" run "$MODEL" --cpu
if diff -q "$TMP/run1.log" "$TMP/run2.log" >/dev/null; then
  ok "run is byte-for-byte deterministic"
else
  bad "run is not deterministic"
fi

contains "recovered initial state"  "recovered 1" "$TMP/run1.log"
if [ -n "${EXPECT_LINES:-}" ]; then
  while IFS= read -r needle; do
    [ -z "$needle" ] && continue
    contains "pinned: $needle" "$needle" "$TMP/run1.log"
  done <<< "$EXPECT_LINES"
else
  contains "pinned final state"       "final_pos $EXPECT_FINAL_POS" "$TMP/run1.log"
  contains "pinned best energy"       "best_energy $EXPECT_BEST_ENERGY" "$TMP/run1.log"
  contains "pinned final energy"      "final_energy $EXPECT_FINAL_ENERGY" "$TMP/run1.log"
fi

# --- 3. the kernel is an involution -----------------------------------------
run_step "revcheck" "$TMP/revcheck.log" "$COYOTE" revcheck "$MODEL"
contains "inv ∘ f = id" "inv∘f = id" "$TMP/revcheck.log"

# --- 4. the trajectory is a bijection ---------------------------------------
run_step "revtrain" "$TMP/revtrain.log" "$COYOTE" revtrain "$MODEL" --steps 64
contains "inv^N ∘ f^N = id" "recovered bit-exact" "$TMP/revtrain.log"
contains "zero garbage"     "garbage 0 bits"      "$TMP/revtrain.log"

# --- 5. the kernel lowers to a reversible netlist ---------------------------
run_step "rev_emit" "$TMP/revemit.log" "$COYOTE" rev_emit "$MODEL" -o "$TMP/net.json"
contains "netlist emitted" "garbage=0" "$TMP/revemit.log"

# --- 5b. the same kernel runs on ciphertext ---------------------------------
if [ "${SKIP_ENC:-0}" = "1" ]; then
  printf '  \033[90m-\033[0m enc_rev skipped for this phase\n'
else
  run_step "enc_rev" "$TMP/enc.log" "$COYOTE" enc_rev "$MODEL"
  contains "encrypted forward" "faithful=true" "$TMP/enc.log"
  contains "encrypted backward" "inverse_labels=true" "$TMP/enc.log"
  contains "no label collisions" "collisions=0" "$TMP/enc.log"
fi

# --- 6. thermodynamics -------------------------------------------------------
run_step "therm" "$TMP/therm.log" "$COYOTE" therm "$MODEL"
contains "Landauer floor 0 J" "Landauer 0.000e0 J" "$TMP/therm.log"

# --- 7. one certificate, offline re-derivation ------------------------------
run_step "certify" "$TMP/certify.log" "$COYOTE" certify "$MODEL" -o "$TMP/cert.json"
run_step "certify --check" "$TMP/certcheck.log" "$COYOTE" certify --check "$TMP/cert.json"
contains "all claims hold" "all claims hold" "$TMP/certcheck.log"

# --- 8. fail-closed: a changed byte voids the certificate -------------------
mkdir -p "$TMP/repo/$(dirname "$MODEL")" "$TMP/repo/certs"
cp "$MODEL" "$TMP/repo/$MODEL"
cp "$TMP/cert.json" "$TMP/repo/certs/cert.json"
printf '\n// tampered\n' >> "$TMP/repo/$MODEL"
if (cd "$TMP/repo" && "$COYOTE" certify --check certs/cert.json >/dev/null 2>&1); then
  bad "tampered source still verifies"
else
  ok "tampered source is rejected"
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — the run is reversible and certified\033[0m\n' "$PASS"
