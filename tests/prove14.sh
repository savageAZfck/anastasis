#!/usr/bin/env bash
# ANASTASIS — Phase 14 proof harness (encrypted reversible MD).
#
# The exact tensor steps (20 and 12 residues) are garbled with Yao's
# protocol by `coyote-apple enc_rev`: every wire version of the
# 20,768,432-gate (resp. 11,102,636-gate) netlist gets two 128-bit
# labels, every gate becomes one-time-pad table entries, and the
# evaluator sees labels only. This harness re-derives both garblings
# and proves, fail-closed:
#   1. forward evaluation decodes to the plaintext step result
#      (faithful) on sampled inputs, for every output field;
#   2. the backward tables recover every initial label exactly
#      (inverse_labels) — uncompute in ciphertext space;
#   3. every table entry is probed with a wrong key: zero entries
#      decrypt to a valid label (no evaluator forgery surface);
#   4. the garbling is deterministic: key commitment and netlist hash
#      match the committed certificates byte-for-byte;
#   5. both proof-carrying certificates carry the
#      encrypted_reversible claim the garbling substantiates;
#   6. no Python or external scientific library is used anywhere.
#
# Runtime: each enc_rev run garbles its full netlist (minutes at
# 20M gates). That is the cost of the claim, paid in full.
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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis14.XXXXXX")"
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32m✓\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31m✗\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

contains() {
  if grep -qF -- "$2" "$3"; then ok "$1"; else bad "$1 (missing: $2)"; tail -14 "$3" >&2 || true; fi
}

count() { grep -o "$1" "$2" 2>/dev/null | wc -l | tr -d ' '; }

field() { grep -o "\"$1\":[^,}]*" "$2" | head -1 | sed 's/.*://'; }

echo "anastasis — Phase 14 harness (encrypted reversible MD)"
echo "engine: $COYOTE"

# --- 1. CLI version + certificate claims ---------------------------------------
if ./bin/anastasis version >"$TMP/version.log" 2>&1; then
  ok "anastasis version runs"
else
  bad "anastasis version failed"
fi
contains "CLI is version 0.14.0" "anastasis 0.14.0" "$TMP/version.log"
for cert in certs/offlattice_tensor.cert.json certs/offlattice_tensor12.cert.json; do
  if grep -q '"encrypted_reversible"' "$cert"; then
    ok "$cert carries the encrypted_reversible claim"
  else
    bad "$cert is missing the encrypted_reversible claim"
  fi
done

# --- garble one model and check every field of the verdict ----------------------
check_enc() {
  local model="$1" label="$2" gates="$3" wires="$4" entries="$5" fields="$6" committed="$7"
  local out="$TMP/enc_${label}.json"
  echo "garbling $model (this takes minutes at full gate count)..."
  if "$COYOTE" enc_rev "$model" --fn step --json >"$out" 2>"$TMP/enc_err.log"; then
    ok "$label enc_rev completes"
  else
    bad "$label enc_rev failed"
    tail -14 "$TMP/enc_err.log" >&2 || true
    return
  fi
  contains "$label verdict is pass" '"verdict":"pass"' "$out"
  contains "$label claim is held" '"held":true' "$out"
  contains "$label garbles exactly $gates gates" "\"gates\":$gates" "$out"
  contains "$label garbles exactly $wires wires" "\"wires\":$wires" "$out"
  contains "$label emits exactly $entries table entries" "\"table_entries\":$entries" "$out"
  contains "$label uses 128-bit labels" '"label_bits":128' "$out"
  contains "$label inverse recovers input labels" '"inverse_labels":true' "$out"

  local n_faithful
  n_faithful="$(count '"faithful":true' "$out")"
  if [ "$n_faithful" -ge 2 ]; then
    ok "$label forward evaluation is faithful ($n_faithful faithful markers)"
  else
    bad "$label faithful markers: $n_faithful (expected at least 2)"
  fi
  if grep -qF '"faithful":false' "$out"; then
    bad "$label has an unfaithful output"
  else
    ok "$label has no unfaithful output"
  fi

  local checked collisions
  checked="$(field checked "$out")"
  if [ "$checked" = "$entries" ]; then
    ok "$label wrong-key probes cover all $entries table entries"
  else
    bad "$label wrong-key checked $checked != entries $entries"
  fi
  collisions="$(field valid_label_collisions "$out")"
  if [ "$collisions" = "0" ]; then
    ok "$label wrong-key probes yield zero valid-label collisions"
  else
    bad "$label wrong-key collisions: $collisions (expected 0)"
  fi

  local n_inputs n_recovered
  n_inputs="$(count '"bits":64' "$out")"
  if [ "$n_inputs" -eq "$fields" ]; then
    ok "$label samples all $fields state fields as inputs"
  else
    bad "$label sampled $n_inputs inputs (expected $fields)"
  fi
  n_recovered="$(count '"labels_identical":true' "$out")"
  if [ "$n_recovered" -eq "$fields" ]; then
    ok "$label backward pass recovers all $fields input labels identically"
  else
    bad "$label recovered $n_recovered labels (expected $fields)"
  fi
  if grep -qF '"labels_identical":false' "$out"; then
    bad "$label has a non-identical recovered label"
  else
    ok "$label has no non-identical recovered label"
  fi

  if grep -qE '"key_commitment":"[0-9a-f]{64}"' "$out"; then
    ok "$label carries a 64-hex key commitment"
  else
    bad "$label key commitment missing or malformed"
  fi
  if grep -qE '"netlist_sha256":"[0-9a-f]{64}"' "$out"; then
    ok "$label carries a 64-hex netlist SHA-256"
  else
    bad "$label netlist SHA-256 missing or malformed"
  fi

  # determinism: the committed garbling derives the same key + netlist
  for f in key_commitment netlist_sha256 gates wires table_entries; do
    if [ "$(field "$f" "$out")" = "$(field "$f" "$committed")" ]; then
      ok "$label $f matches the committed garbling"
    else
      bad "$label $f differs from the committed garbling"
    fi
  done
}

# --- 2. encrypted 20-residue tensor step -----------------------------------------
check_enc src/offlattice_tensor.cy tensor20 20768432 1577984 222760632 120 \
  certs/offlattice_tensor.enc.json

# --- 3. encrypted 12-residue tensor step ------------------------------------------
check_enc src/offlattice_tensor12.cy tensor12 11102636 843520 119001520 72 \
  certs/offlattice_tensor12.enc.json

# --- 4. no Python --------------------------------------------------------------------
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
printf '\033[32m✓ %d checks passed — both MD steps evaluate and invert entirely in encrypted labels, with zero wrong-key collisions\033[0m\n' "$PASS"
