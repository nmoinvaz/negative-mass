#!/usr/bin/env bash
# Queue M of issue #486 (RAW/README.md section 8.6): the `shiftref` mutation of the M 64 chain on a real record (D = 6, l = 2), on the evaluations of `ref_D6_M64_l2` (no new determinant):
# P8 and H2 must fail, exit 1 expected. Uses ghost_dd_pairs_lib.sh. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
job mut_ref_D6_M64_l2_shiftref 1 $PY $PRS $S6_64 --threads=2 --ell=2 --refine=loc_D6_M32_l2 --samebar=1e-9 --data=$C --tag=ref_D6_M64_l2 --mutate=shiftref
