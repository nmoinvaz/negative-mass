#!/bin/bash
# Queues V1 and V2 of issue #350: the line scans (Im lambda = omega) of the wide U0 boxes whose counts are not yet accounted for: D = 6 l = 2 (count 5),
# D = 10 l = 2 (count 4) and D = 10 l = 1 (count 3), layout 1 (M 48). Uses ghost_dd.sh's helpers (everything before `case $1 in`) 
# a copy of queue T's `ln_`. Never edit while it runs.
# usage: ghost_dd_line4.sh V1 | V2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
ln_() { local tag=$1 st=$2 l=$3; shift 3
        job $tag 0 $PY $HERE/ghost_dd_line.py $st --ell=$l --data=$C --tag=$tag "$@"; }
case $1 in
  V1) ln_ line_D6_M48_l2 $S6_48 2 --lo=-2.5 --hi=0.3 --h=0.1
      ln_ line_D10_M48_l2 $S10_48 2 --lo=-2.5 --hi=0.25 --h=0.1 ;;
  V2) ln_ line_D10_M48_l1 $S10_48 1 --lo=-2.5 --hi=0.25 --h=0.1 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
