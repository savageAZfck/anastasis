#!/usr/bin/env bash
# ANASTASIS — Phase 2b proof harness (annealed 3D HP folder).
# Same kernel as hp3d (4,664 gates expected); stronger folder:
# pivot+corner+end moves, annealing, checkpoint-free rewind-to-best.
set -euo pipefail
cd "$(dirname "$0")/.."

MODEL=src/hp3d_anneal.cy \
EXPECT_FINAL_POS=528405730391294237 \
EXPECT_BEST_ENERGY=-13 \
EXPECT_FINAL_ENERGY=-10 \
EXPECT_LINES=$'best_step 1592176\nrewind_to_best 1\naccepted 938064\naccepted_pivot 573739\naccepted_corner 257635\naccepted_end 106690' \
./tests/prove.sh
