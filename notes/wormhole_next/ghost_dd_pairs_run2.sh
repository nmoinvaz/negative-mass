#!/usr/bin/env bash
# Queues L and G of issue #486 (runs of record, RAW/README.md section 8.2 and 8.3). Uses ghost_dd_pairs_lib.sh. Never edit while it runs.
#   L: the plain run of each wide U0 box at M 32 (it reads the evaluations of the planted run of queues P1/P2: no new evaluation), and the rerun of the `fakepole`
#      mutation whose first run (`mut_D10_M32_l2_fakepole`) crashed on log(0) before the guard of `lng` was added.
#   G: diagnostics for the D = 5, l = 1 box, whose planted control found an unpaired zero (-1.5484 + 1.9933 i) 0.053 from the candidate pole -1.5795 + i omega: a box around the pole
#      at M 32 (kt 36 and 60) and at M 64, the series orders at the zero, and its polish at M 64. They are not criteria; their predictions are in README 8.3.
# usage: ghost_dd_pairs_run2.sh L | G
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
ZX="-1.548422915828+1.993254752359j"; PB="--re=-1.68,-1.48 --im=1.85,2.05 --noaccount"
case $1 in
  L)  prs loc_D6_M32_l1 loc_D6_M32_l1 0 $S6_32 1 $B6 --expectN=4 --lines=$L6a --npairs=1 --symtol=1e-8
      prs loc_D6_M32_l2 loc_D6_M32_l2 0 $S6_32 2 $B6 --expectN=3 --lines=$L6b --npairs=1 --symtol=1e-8
      prs loc_D10_M32_l2 loc_D10_M32_l2 0 $S10_32 2 $B10 --expectN=3 --lines=$L10 --npairs=1 --symtol=1e-8
      prs loc_D5_M32_l1 loc_D5_M32_l1 1 $S5_32 1 $B5 --expectN=4 --lines=$L5 --npairs=1 --symtol=1e-8
      prs mut_D10_M32_l2_fakepole2 loc_D10_M32_l2 1 $S10_32 2 $B10 --plantpair=-1.45+1.80j --expectN=5 --lines=$L10 --npairs=2 --symtol=1e-8 --mutate=fakepole ;;
  G)  prs dg_D5_M32_pole dg_D5_M32_pole 0 $S5_32 1 $PB --expectN=1 --ref=$ZX
      prs dg_D5_M32_pole_kt60 dg_D5_M32_pole_kt60 0 $S5_32 1 $PB --kt=60 --expectN=1 --ref=$ZX
      job dg_sercheck_D5_M32 0 $PY $DRV $S5_32 --threads=2 --ell=1 "--sercheck=-1.548422915828,1.993254752359"
      prs dg_D5_M64_pole dg_D5_M64_pole 0 $S5_64 1 $PB --expectN=0
      job dg_polish_D5_M64 0 $PY $DRV $S5_64 --threads=2 --ell=1 --polish=-1.548422915828,1.993254752359 --data=$C --tag=dg_polish_D5_M64 ;;
  *) echo "unknown queue $1"; exit 2;;
esac
