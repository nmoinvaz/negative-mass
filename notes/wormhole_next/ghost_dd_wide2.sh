#!/bin/bash
# Queue W of issue #350: the wide U0 count at l = 2, D = 4 at layout 2 (M 48), the same box as `cnt_D4_M64_U0wide_l2` (aLL = -2.5). Uses
# ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_wide2.sh W
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  W)  cnt cnt_D4_M48_U0wide_l2 $S4_48 2 U0 --aLL=-2.5 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
