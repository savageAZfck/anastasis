#!/usr/bin/env bash
# ANASTASIS — reversible force-field training proof harness.
# Greener-style reverse-time adjoint training; episode unlearns exact.
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/ff_train.cy \
EXPECT_LINES=$'TRAINED 137 76 59 21\nBEST 59 2452\nxor_diff = 0\nrewind_to_best = 1\nexact_factory_reset = 1\nretrain_matches = 1\ntamper_detected = 1' \
./tests/prove.sh
