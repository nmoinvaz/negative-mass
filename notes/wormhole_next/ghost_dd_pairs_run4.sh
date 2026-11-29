#!/usr/bin/env bash
# Queue S of issue #486 (RAW/README.md section 8.5): the D = 5, l = 1 wide U0 box at M 32 at Taylor order kt = 60 (the production order is 36), after the diagnostics of queue G
# found the unpaired zero near the pole -1.5795 + i omega gone at kt = 60. Plain run (no planted zero) with the checks of the plain runs, then the same with a planted pair
# (the control, new evaluations are shared). Uses ghost_dd_pairs_lib.sh. Never edit while it runs.
# usage: ghost_dd_pairs_run4.sh S
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
case $1 in
  S) prs ctl_D5_M32_l1_kt60 loc_D5_M32_l1_kt60 0 $S5_32 1 $B5 --kt=60 --plantpair=-1.45+1.40j --expectN=6 --lines=$L5 --npairs=2 --symtol=1e-8
     prs loc_D5_M32_l1_kt60 loc_D5_M32_l1_kt60 0 $S5_32 1 $B5 --kt=60 --expectN=4 --lines=$L5 --npairs=1 --symtol=1e-8 ;;
  *) echo "unknown queue $1"; exit 2;;
esac
