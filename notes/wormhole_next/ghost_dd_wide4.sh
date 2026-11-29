#!/bin/bash
# Queues M1 and M2 of issue #350: the wide U0 counts (aLL = -2.5) at the other layouts: D = 10 at M 64 (a third layout: M 48 gave 3 and 4, M 32 gave 2 and 3), then D = 5 and
# D = 6 at layout 2 (M 64, l = 2 and l = 1; layout 1 gave 1, 4 and 5, 6). Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_wide4.sh M1 | M2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
S10_M64=$ARCH/hp/data/modecount_state_D10.0000_M64.npz
case $1 in
  M1) cnt cnt_D10_M64_U0wide_l1 $S10_M64 1 U0 --aLL=-2.5
      cnt cnt_D5_M64_U0wide_l2 $S5_64 2 U0 --aLL=-2.5
      cnt cnt_D5_M64_U0wide_l1 $S5_64 1 U0 --aLL=-2.5 ;;
  M2) cnt cnt_D10_M64_U0wide_l2 $S10_M64 2 U0 --aLL=-2.5
      cnt cnt_D6_M64_U0wide_l2 $S6_64 2 U0 --aLL=-2.5
      cnt cnt_D6_M64_U0wide_l1 $S6_64 1 U0 --aLL=-2.5 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
