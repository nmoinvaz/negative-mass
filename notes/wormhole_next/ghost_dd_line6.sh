#!/bin/bash
# Queues Z1 and Z2 of issue #350: diagnosis of the D = 10 parity violation of queue V and the checks of the line zeros at D = 5, 6, 10 (written after queue V's result).
#   Z1: the line zeros of D = 5 (l = 2: 1, l = 1: 2) and D = 6 (l = 1: 2, l = 2: 1) polished in 2-D by Newton at kt = 60 from the line scan's values (a Newton step
#       converges to a zero, not to a pole: they are zeros; C6: shift below 1e-9), then the line scan of D = 10 l = 1 at step 0.025.
#   Z2: the wide U0 counts at D = 10 at layout 2 (M 32, l = 1, 2: 3 and 4 if layout 1's hold), the D = 10 line zeros polished at kt = 60 (l = 1: 2, l = 2: 1),
#       then the line scan of D = 10 l = 2 at step 0.025.
# Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_line6.sh Z1 | Z2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
pol() { local tag=$1 st=$2 l=$3 z=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$z --data=$C --tag=$tag "$@"; }
ln_() { local tag=$1 st=$2 l=$3; shift 3
        job $tag 0 $PY $HERE/ghost_dd_line.py $st --ell=$l --data=$C --tag=$tag "$@"; }
case $1 in
  Z1) pol pol_D5_M48_kt60_l2_line $S5_48 2 -2.0281069587249,1.950268962 --kt=60
      pol pol_D5_M48_kt60_l1_line_a $S5_48 1 -1.9283364989936,1.950268962 --kt=60
      pol pol_D5_M48_kt60_l1_line_b $S5_48 1 -1.0095223058198,1.950268962 --kt=60
      pol pol_D6_M48_kt60_l1_line_a $S6_48 1 -1.9541094600971,2.087795428 --kt=60
      pol pol_D6_M48_kt60_l1_line_b $S6_48 1 -1.0023984723947,2.087795428 --kt=60
      pol pol_D6_M48_kt60_l2_line $S6_48 2 -2.0091659889236,2.087795428 --kt=60
      ln_ line_D10_M48_l1_h025 $S10_48 1 --lo=-2.5 --hi=0.25 --h=0.025 ;;
  Z2) cnt cnt_D10_M32_U0wide_l1 $S10_64 1 U0 --aLL=-2.5
      cnt cnt_D10_M32_U0wide_l2 $S10_64 2 U0 --aLL=-2.5
      pol pol_D10_M48_kt60_l1_line_a $S10_48 1 -1.9935644961723,2.492260460 --kt=60
      pol pol_D10_M48_kt60_l1_line_b $S10_48 1 -0.9997960374704,2.492260460 --kt=60
      pol pol_D10_M48_kt60_l2_line $S10_48 2 -1.9999913964834,2.492260460 --kt=60
      ln_ line_D10_M48_l2_h025 $S10_48 2 --lo=-2.5 --hi=0.25 --h=0.025 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
