#!/bin/bash
# Queues A2 and B2 of issue #350: the wide U0 counts (aLL = -2.5) at l = 1, 2 and D = 5, 6, 10, layout 1 (M 48), the strip above omega/2 that decides
# whether the zeros of the half boxes are the least-damped ones. Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_wide3.sh A2|B2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  A2) cnt cnt_D5_M48_U0wide_l2 $S5_48 2 U0 --aLL=-2.5
      cnt cnt_D5_M48_U0wide_l1 $S5_48 1 U0 --aLL=-2.5
      cnt cnt_D6_M48_U0wide_l1 $S6_48 1 U0 --aLL=-2.5 ;;
  B2) cnt cnt_D10_M48_U0wide_l1 $S10_48 1 U0 --aLL=-2.5
      cnt cnt_D6_M48_U0wide_l2 $S6_48 2 U0 --aLL=-2.5
      cnt cnt_D10_M48_U0wide_l2 $S10_48 2 U0 --aLL=-2.5 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
