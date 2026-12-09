#!/usr/bin/env bash
# ANASTASIS — Phase 5 proof harness (16-bead coarse-grained polymer).
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/chain.cy \
EXPECT_LINES=$'final_x15 502825\nfinal_y15 -2473\nfinal_z15 -404\nfinal_vx15 -126736\nrg2 28011301557\nend2 116274742758' \
SKIP_ENC=1 \
./tests/prove.sh
