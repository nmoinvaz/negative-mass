#!/usr/bin/env bash
# Development queue 8 of issue #486: queue 4's --refine rerun on the same caches with the final code (small boxes skip P7), and the mutated refine (`shiftref`: P8 fails). Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
job dev_refine2_D5_M64 0 $PY $PRS $S5_64 --threads=2 --ell=1 --refine=dev_box_D5_M32 --which=all --samebar=1e-6 --kt60 --data=$C --tag=dev_ref_D5_M64
job dev_refine_mut_shiftref 1 $PY $PRS $S5_64 --threads=2 --ell=1 --refine=dev_box_D5_M32 --which=all --samebar=1e-6 --data=$C --tag=dev_ref_D5_M64 --mutate=shiftref
