#!/usr/bin/env bash
# ANASTASIS — Phase 7 proof harness (scale, streaming, parallel tapes).
#
# Proves, for the tensor rung at scale:
#   1. the native schedule expands to the exact emitted CNOT netlist;
#   2. a 10^5-step chain recovers bit-exactly;
#   3. memory is bounded — live state is independent of step count;
#   4. the streaming digest is deterministic;
#   5. parallel independent tapes all recover;
#   6. the inverse runs within 2× the forward pass;
#   7. a float MD baseline drifts while the reversible run is exact.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

MODEL="${MODEL:-src/cipher.cy}"
STEPS="${STEPS:-10000}"
LANES="${LANES:-65536}"
THREADS="${THREADS:-4}"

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

TMP="$(mktemp -d "${TMPDIR:-/tmp}/anastasis7.XXXXXX")"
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
num_field() { grep -oE "\"$2\":[[:space:]]*[0-9]+" "$1" 2>/dev/null | grep -oE '[0-9]+' | head -1 || true; }

echo "anastasis — Phase 7 harness (scale, streaming, parallel tapes)"
echo "engine: $COYOTE"
echo "model:  $MODEL"
echo

# --- 1. the schedule is the emitted netlist, and it recovers ---------------
run_step "revscale (model width, 10k steps)" "$TMP/base.log" \
  "$COYOTE" revscale "$MODEL" --steps "$STEPS" --stream
contains "schedule ≡ emitted netlist" "schedule ≡ netlist" "$TMP/base.log"
contains "recovered bit-exact" "recovered 1/1 tapes bit-exact" "$TMP/base.log"
contains "verdict pass" "pass — the emitted circuit recovers" "$TMP/base.log"
refine_digest() { grep -o 'streaming sha256  [0-9a-f]*' "$1" | awk '{print $3}'; }
D1="$(refine_digest "$TMP/base.log")"

# --- 2. the streaming digest is deterministic ------------------------------
run_step "revscale (again)" "$TMP/base2.log" \
  "$COYOTE" revscale "$MODEL" --steps "$STEPS" --stream
D2="$(refine_digest "$TMP/base2.log")"
if [ -n "$D1" ] && [ "$D1" = "$D2" ]; then
  ok "streaming digest is deterministic"
else
  bad "streaming digest differs ($D1 vs $D2)"
fi

# --- 3. memory is bounded — live state independent of steps -----------------
run_step "revscale (100 steps)" "$TMP/s100.json" \
  "$COYOTE" revscale "$MODEL" --lanes "$LANES" --steps 100 --json
run_step "revscale (10000 steps)" "$TMP/s10000.json" \
  "$COYOTE" revscale "$MODEL" --lanes "$LANES" --steps 10000 --json
S100="$(num_field "$TMP/s100.json" state_bytes)"
S10000="$(num_field "$TMP/s10000.json" state_bytes)"
N100="$(num_field "$TMP/s100.json" naive_tape_bytes)"
N10000="$(num_field "$TMP/s10000.json" naive_tape_bytes)"
if [ -n "$S100" ] && [ "$S100" = "$S10000" ]; then
  ok "live state is independent of step count ($S100 B at 100 and 10000 steps)"
else
  bad "live state grew with steps ($S100 vs $S10000)"
fi
if [ -n "$N100" ] && [ -n "$N10000" ] && [ "$N10000" -gt "$N100" ]; then
  ok "naive tape grows with steps ($N100 → $N10000 B)"
else
  bad "naive tape did not grow with steps"
fi
if grep -qE '"schedule_matches_netlist":[[:space:]]*true' "$TMP/s10000.json"; then
  ok "schedule matches the netlist"
else
  bad "schedule does not match the netlist"
fi

# --- 4. parallel independent tapes all recover -----------------------------
run_step "revscale (4 tapes × $THREADS threads)" "$TMP/par.json" \
  "$COYOTE" revscale "$MODEL" --lanes "$LANES" --steps 4096 \
    --tapes 4 --threads "$THREADS" --json
if grep -qE '"tapes_recovered":[[:space:]]*4' "$TMP/par.json"; then
  ok "all four tapes recovered"
else
  bad "a parallel tape did not recover"
fi
if grep -qE '"recovered":[[:space:]]*true' "$TMP/par.json"; then
  ok "aggregate recovered"
else
  bad "aggregate not recovered"
fi

# --- 5. inverse within 2× forward ------------------------------------------
run_step "revscale (timed)" "$TMP/timed.json" \
  "$COYOTE" revscale "$MODEL" --lanes "$LANES" --steps 8192 --threads "$THREADS" --json
RATIO="$(grep -oE '"inverse_forward_ratio":[[:space:]]*[0-9]+\.[0-9]+' "$TMP/timed.json" | grep -oE '[0-9]+\.[0-9]+' | head -1 || true)"
if [ -n "$RATIO" ] && awk "BEGIN{exit !($RATIO <= 2.0)}"; then
  ok "inverse within 2× forward (ratio $RATIO)"
else
  bad "inverse slower than 2× forward (ratio $RATIO)"
fi

# --- 6. float MD drifts; the reversible run is exact -----------------------
run_step "revscale (float baseline)" "$TMP/base-md.log" \
  "$COYOTE" revscale "$MODEL" --lanes 4096 --steps 2000 --baseline
contains "float baseline ran" "float MD baseline" "$TMP/base-md.log"
contains "float baseline drifts" "residual max|Δ|" "$TMP/base-md.log"
if grep -qF "residual max|Δ| 0.000e0" "$TMP/base-md.log"; then
  bad "float baseline reported zero residual (unexpected)"
else
  ok "float baseline shows nonzero residual"
fi
contains "reversible run stays exact" "recovered 1/1 tapes bit-exact" "$TMP/base-md.log"

# --- 7. GPU forward matches the CPU forward and still recovers --------------
if "$COYOTE" revscale "$MODEL" --lanes 65536 --steps 4096 --gpu >"$TMP/gpu.log" 2>&1; then
  if grep -qF "gpu forward (Metal) matches CPU: yes" "$TMP/gpu.log"; then
    ok "GPU forward matches CPU forward, bit for bit"
  else
    bad "GPU forward diverged from the CPU forward"
    tail -20 "$TMP/gpu.log" >&2 || true
  fi
  contains "GPU tape recovers" "recovered 1/1 tapes bit-exact" "$TMP/gpu.log"
else
  bad "revscale --gpu did not run"
  tail -20 "$TMP/gpu.log" >&2 || true
fi

echo
if [ "$FAIL" -ne 0 ]; then
  printf '\033[31m✗ %d passed, %d failed\033[0m\n' "$PASS" "$FAIL"
  exit 1
fi
printf '\033[32m✓ %d checks passed — the tensor rung scales with bounded memory\033[0m\n' "$PASS"
