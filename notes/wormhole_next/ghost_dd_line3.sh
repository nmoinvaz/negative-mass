#!/bin/bash
# Queue T2 of issue #350: the l = 0 (q, y) line-scan control with the grid shifted by 0.05 (queue T's grid hit the zero lambda = i omega exactly:
# a point on a zero has a random phase, so the step test exited 1 and the jump was ambiguous). Uses ghost_dd.sh's helpers (everything before
# `case $1 in`). Never edit while it runs.
# usage: ghost_dd_line3.sh T2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  T2) job line_D4_M64_l0_qy_shift 0 $PY $HERE/ghost_dd_line.py $S4_64 --ell=0 --data=$C --tag=line_D4_M64_l0_qy_shift --lo=-0.45 --hi=0.25 --h=0.1 --qy ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
