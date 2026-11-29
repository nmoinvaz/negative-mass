#!/bin/bash
# Queue H of issue #350 (after the queues of ghost_dd.sh, ghost_dd_zeros.sh and ghost_dd_polish.sh): the U0 count at the second layout,
# the zeros of the pairs the wide counts found at D = 5 (l = 2) and D = 10 (l = 1), and the Taylor-order series. Uses ghost_dd.sh's
# helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_more.sh H
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
# zerD LOGTAG CACHETAG STATE ELL aL omega/2 [options]: the half box (-2.5, aL) x (0, omega/2)
zerD() { local tag=$1 cache=$2 st=$3 l=$4 aL=$5 hw=$6; shift 6
         job $tag 0 $PY $DRV $st --threads=2 --ell=$l --zeros --re=-2.5,$aL --im=0,$hw --panel=0.5 --gl=8 --data=$C --tag=$cache "$@"; }
case $1 in
  H)  cnt cnt_D4_M48_U0_l1 $S4_48 1 U0 --aLL=-0.4451
      zerD zer_D5_M48_l2 zer_D5_M48_l2 $S5_48 2 0.08 0.9751
      zerD zer_D5_M48_l2_plant zer_D5_M48_l2 $S5_48 2 0.08 0.9751 --plant=-0.15+0.5j
      zerD zer_D10_M48_l1 zer_D10_M48_l1 $S10_48 1 0.2593 1.2461
      zerD zer_D10_M48_l1_plant zer_D10_M48_l1 $S10_48 1 0.2593 1.2461 --plant=-0.15+0.5j
      mkdir -p "$RAW/results"
      job kt_D4_M64 0 $PY $HERE/ghost_dd_kt.py $S4_64 --out=$RAW/results/kt_constraint_D4_M64.jsonl --kts=36,48,60
      # the strip above omega/2 where D = 4's l = 1 zero is: l = 2 with the wide left edge (the least-damped l = 2 zero may lie there), then U0 at
      # the other D, layout 1, both l (aLL = mu_0 - 0.08 as for B0)
      cnt cnt_D4_M64_U0wide_l2 $S4_64 2 U0 --aLL=-2.5
      cnt cnt_D5_M48_U0_l1 $S5_48 1 U0 --aLL=-0.5230
      cnt cnt_D5_M48_U0_l2 $S5_48 2 U0 --aLL=-0.5230
      cnt cnt_D6_M48_U0_l1 $S6_48 1 U0 --aLL=-0.5852
      cnt cnt_D6_M48_U0_l2 $S6_48 2 U0 --aLL=-0.5852
      cnt cnt_D10_M48_U0_l1 $S10_48 1 U0 --aLL=-0.7061
      cnt cnt_D10_M48_U0_l2 $S10_48 2 U0 --aLL=-0.7061 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
