#!/usr/bin/env bash
# ANASTASIS — Phase 4 proof harness (3x3 reversible membrane).
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/nbody.cy \
EXPECT_LINES=$'final_x4 -4085497\nfinal_vx4 1745715' \
SKIP_ENC=1 \
./tests/prove.sh
