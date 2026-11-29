#!/bin/bash
# Queue W1 of issue #350: a third layout (M 32, CLD's resampling of down_D6.0000 by setup(M=32)) for the wide U0 counts at D = 6, l = 1 then l = 2. Layouts M 48 and M 64
# gave 6, 5 and 4, 3 (queue M2). Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_wide5.sh W1
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
S6_M32=$ARCH/hp/data/modecount_state_D6.0000_M32.npz
case $1 in
  W1) cnt cnt_D6_M32_U0wide_l1 $S6_M32 1 U0 --aLL=-2.5
      cnt cnt_D6_M32_U0wide_l2 $S6_M32 2 U0 --aLL=-2.5 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
