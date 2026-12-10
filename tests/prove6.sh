#!/usr/bin/env bash
# ANASTASIS — Phase 6 proof harness (tensor `rev fn` rung).
#
# Proves, for the tensor stratum:
#   1. the program types and runs deterministically;
#   2. inv ∘ f = id and inv^N ∘ f^N = id over a 10,000-step chain;
#   3. every tensor `rev fn` lowers to CNOTs with 0 garbage and 0 J;
#   4. the certificate re-derives offline;
#   5. a tampered byte voids the certificate.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

MODEL="${MODEL:-src/cipher.cy}"
STEPS="${STEPS:-10000}"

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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis6.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

run_step() {
  local label="$1" log="$2"; shift 2
  if "$@" >"$log" 2>&1; then ok "$label"; else bad "$label (exit $?)"; tail -20 "$log" >&2 || true; fi
}
contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -20 "$3" >&2 || true; fi
}
absent() {
  if grep -qF -- "$2" "$3"; then bad "$1 (found: $2)"; else ok "$1"; fi
}

echo "anastasis — Phase 6 harness (tensor rev fn)"
echo "engine: $COYOTE"
echo "model:  $MODEL"
echo

# --- 1. typechecks and runs ------------- ------------------------------------
run_step "check" "$TMP/check.log" "$COYOTE" check "$MODEL"
run_step "run" "$TMP/run1.log" "$COYOTE" run "$MODEL" --cpu
run_step "run (again)" "$TMP/run2.log" "$COYOTE" run "$MODEL" --cpu
if diff -q "$TMP/run1.log" "$TMP/run2.log" >/dev/null; then
  ok "run is byte-for-byte deterministic"
else
  bad "run is not deterministic"
fi
contains "recovered initial state" "recovered 1" "$TMP/run1.log"

# --- 2. the pair and the chain are inverses ---------------------------------
run_step "revcheck" "$TMP/revcheck.log" "$COYOTE" revcheck "$MODEL"
contains "inv ∘ f = id" "inv∘f = id" "$TMP/revcheck.log"

run_step "revtrain ($STEPS steps)" "$TMP/revtrain.log" "$COYOTE" revtrain "$MODEL" --steps "$STEPS"
contains "inv^N ∘ f^N = id" "recovered bit-exact" "$TMP/revtrain.log"
contains "tensor stratum" "[tensor]" "$TMP/revtrain.log"
contains "zero garbage" "garbage 0 bits" "$TMP/revtrain.log"

# --- 3. the tensor kernel lowers to a garbage-free netlist ------------------
run_step "rev_emit --tensor" "$TMP/emit.log" "$COYOTE" rev_emit "$MODEL" --tensor -o "$TMP/net.json"
contains "netlist verdict pass" "verdict" "$TMP/net.json"
if grep -q '"verdict": "pass"' "$TMP/net.json"; then
  ok "verdict is pass"
else
  bad "verdict is not pass"
fi
if grep -q '"supported": false' "$TMP/net.json"; then
  bad "a tensor rev fn was unsupported"
else
  ok "every tensor rev fn lowered"
fi
if grep -q '"garbage_bits_max": 0' "$TMP/net.json"; then
  ok "zero garbage bits"
else
  bad "garbage bits present"
fi
# Every emitted gate is a CNOT or NOT: no Toffoli, no ancilla.
if grep -q '"toffoli": 0' "$TMP/net.json"; then
  ok "no Toffoli gates (xor-only lowering)"
else
  bad "unexpected Toffoli gates"
fi

# --- 4. thermodynamics ------------------------------------------------------
run_step "therm" "$TMP/therm.log" "$COYOTE" therm "$MODEL"
contains "Landauer floor 0 J" "Landauer 0.000e0 J" "$TMP/therm.log"
absent "no waste heat" "Landauer -" "$TMP/therm.log"

# --- 5. one certificate, offline re-derivation ------------------------------
run_step "certify" "$TMP/certify.log" "$COYOTE" certify "$MODEL" -o "$TMP/cert.json"
run_step "certify --check" "$TMP/certcheck.log" "$COYOTE" certify --check "$TMP/cert.json"
contains "all claims hold" "all claims hold" "$TMP/certcheck.log"
contains "gate claim carries tensor gates" "\"name\": \"keystream\"" "$TMP/cert.json"

# --- 6. fail-closed: a changed byte voids the certificate -------------------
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
printf '\033[32m✓ %d checks passed — the tensor rung is reversible and certified\033[0m\n' "$PASS"
