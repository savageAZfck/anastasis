#!/usr/bin/env bash
# ANASTASIS — counterfactual fork-replay proof harness.
# Fork at 50k, replay baseline vs x4-weighted contact, signed divergence.
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/fork_replay.cy \
EXPECT_LINES=$'FORK 50000 79704192929412834 -7\nBASELINE 181571437882020969 -3\nCOUNTERFACTUAL 39479706019825257 -7 -7\nbond_divergence 16\nenergy_cf_stock -7\ncf_rewind_to_fork = 1\nbase_rewind_to_fork = 1' \
./tests/prove.sh
