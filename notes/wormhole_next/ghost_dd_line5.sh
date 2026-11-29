#!/bin/bash
# Queue Y of issue #350: the mutation of the line scan (criterion C9). The (q, y) form at l = 0, D = 4, M 64, grid shifted by 0.05 (as queue T2's control, whose truth
# is one pole, -0.2277, and one zero, Re = 0) with --mutate=signT (T -> -T in the map from (q, y)): its effect is computed by the first job (a development run, tag dev_*);
# the second job, written after that result, replays the same evaluations under the declared expectation. Uses ghost_dd.sh's helpers. Never edit while it runs.
# usage: ghost_dd_line5.sh Y1 | Y2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  Y1) job dev_line_D4_M64_l0_qy_signT 0 $PY $HERE/ghost_dd_line.py $S4_64 --ell=0 --data=$C --tag=dev_line_D4_M64_l0_qy_signT --lo=-0.45 --hi=0.25 --h=0.1 --qy --mutate=signT ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
