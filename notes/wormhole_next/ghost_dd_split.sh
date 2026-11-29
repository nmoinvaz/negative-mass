#!/bin/bash
# Queue R of issue #350: the last four jobs of ghost_dd_more.sh H in reverse order, in the slot queue Q left free, so that H (going forward)
# and R (going back) meet in the middle. The jobs and their tags are H's; `done_` makes whichever queue arrives second skip a finished one.
# Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_split.sh R
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  R)  cnt cnt_D10_M48_U0_l2 $S10_48 2 U0 --aLL=-0.7061
      cnt cnt_D10_M48_U0_l1 $S10_48 1 U0 --aLL=-0.7061
      cnt cnt_D6_M48_U0_l2 $S6_48 2 U0 --aLL=-0.5852
      cnt cnt_D6_M48_U0_l1 $S6_48 1 U0 --aLL=-0.5852 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
