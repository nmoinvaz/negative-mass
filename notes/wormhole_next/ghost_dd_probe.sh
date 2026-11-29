#!/bin/bash
# Queue S of issue #350: are the candidate horizon poles on Im lambda = omega poles of the l = 1, 2 determinant at D = 4 (ghost_dd_poleprobe.py)?
# The wide U0 count at l = 2 gave 1 with four candidates inside; a candidate that is no pole would add a spurious zero. Uses ghost_dd.sh's
# helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_probe.sh S
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  S)  job probe_D4_M64_l2 0 $PY $HERE/ghost_dd_poleprobe.py $S4_64 --ell=2
      job probe_D4_M64_l1 0 $PY $HERE/ghost_dd_poleprobe.py $S4_64 --ell=1 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
