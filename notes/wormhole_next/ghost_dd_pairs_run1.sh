#!/usr/bin/env bash
# Queues P1 and P2 of issue #486 (runs of record, RAW/README.md section 8): the planted controls of the four wide U0 boxes at M 32 (a planted pair p, conj(p) + 2 i omega beside
# the real zeros: N + 2, both planted zeros to 1e-9; they fill the evaluation caches of the plain runs), each with a mutated rerun on the real determinant (cached, exit 1 expected).
# The line zeros are #350's (ghost_dd.md section 2.3). Uses ghost_dd_pairs_lib.sh. Never edit while it runs.
# usage: ghost_dd_pairs_run1.sh P1 | P2
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
case $1 in
  P1) prs ctl_D5_M32_l1 loc_D5_M32_l1 0 $S5_32 1 $B5 --plantpair=-1.45+1.40j --expectN=6 --lines=$L5 --npairs=2 --symtol=1e-8
      prs ctl_D6_M32_l1 loc_D6_M32_l1 0 $S6_32 1 $B6 --plantpair=-1.45+1.50j --expectN=6 --lines=$L6a --npairs=2 --symtol=1e-8
      prs mut_D5_M32_l1_noimage loc_D5_M32_l1 1 $S5_32 1 $B5 --plantpair=-1.45+1.40j --expectN=6 --lines=$L5 --npairs=2 --symtol=1e-8 --mutate=noimage ;;
  P2) prs ctl_D6_M32_l2 loc_D6_M32_l2 0 $S6_32 2 $B6 --plantpair=-1.45+1.50j --expectN=5 --lines=$L6b --npairs=2 --symtol=1e-8
      prs ctl_D10_M32_l2 loc_D10_M32_l2 0 $S10_32 2 $B10 --plantpair=-1.45+1.80j --expectN=5 --lines=$L10 --npairs=2 --symtol=1e-8
      prs mut_D10_M32_l2_fakepole loc_D10_M32_l2 1 $S10_32 2 $B10 --plantpair=-1.45+1.80j --expectN=5 --lines=$L10 --npairs=2 --symtol=1e-8 --mutate=fakepole ;;
  *) echo "unknown queue $1"; exit 2;;
esac
