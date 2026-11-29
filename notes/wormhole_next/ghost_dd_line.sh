#!/bin/bash
# Queue L of issue #350: the zero of the wide U0 box at l = 2, D = 4 on the line Im lambda = omega (ghost_dd_line.py), at layout 1 (kt 36),
# then at kt = 60 and layout 2. Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_line.sh L
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
ln_() { local tag=$1 st=$2 l=$3; shift 3
        job $tag 0 $PY $HERE/ghost_dd_line.py $st --ell=$l --data=$C --tag=$tag "$@"; }
case $1 in
  L)  ln_ line_D4_M64_l2 $S4_64 2 --lo=-2.5 --hi=-0.4451 --h=0.1 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
