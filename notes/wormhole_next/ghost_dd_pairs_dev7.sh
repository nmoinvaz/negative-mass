#!/usr/bin/env bash
# Development queue 7 of issue #486: the mutation of P6, `fakepole` (a spurious factor multiplied out inside the box), on the dev box of queue 2 (cached evaluations). Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
BD="--re=-0.523,0.08 --imw=0.5,1.5 --plantpair=-0.2+1.4j --plantline=-0.1 --expectN=3 --lines=-0.1 --npairs=1"
prs dev_mut_fakepole dev_D5_M32_l1 1 $S5_32 1 $BD --mutate=fakepole
