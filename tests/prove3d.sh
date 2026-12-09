#!/usr/bin/env bash
# ANASTASIS — Phase 2 proof harness (3D HP lattice).
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/hp3d.cy \
EXPECT_FINAL_POS=199608119809560770 \
EXPECT_BEST_ENERGY=-12 \
EXPECT_FINAL_ENERGY=-7 \
./tests/prove.sh
