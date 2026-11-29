#!/usr/bin/env bash
# Development queue 2 of issue #486: the planted control and the mutations of ghost_dd_pairs.py on D = 5, l = 1, M 32, in the narrow U0 box
# (-0.523, 0.08) x (omega/2, 3 omega/2), which holds no zero of the determinant (#350's count 0), with a planted pair -0.2 + 1.4 i and a planted line zero -0.1 + i omega.
# The evaluations are shared by all runs but `coarse`. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
BD="--re=-0.523,0.08 --imw=0.5,1.5 --plantpair=-0.2+1.4j --plantline=-0.1 --expectN=3 --lines=-0.1 --npairs=1"
prs dev_ctl_D5_M32 dev_D5_M32_l1 0 $S5_32 1 $BD
for m in noimage wrongimage shiftref lineshift coarse; do
  prs dev_mut_$m dev_D5_M32_l1 1 $S5_32 1 $BD --mutate=$m
done
