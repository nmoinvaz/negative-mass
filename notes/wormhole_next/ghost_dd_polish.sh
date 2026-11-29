#!/bin/bash
# Queue P of issue #350: the located D = 4 zeros of ghost_dd_zeros.sh (queues E and G) at the other layouts and at kt = 60 by Newton
# (`ghost_dd.py --polish`, CLD's `polish`), and the floor test at their neighbourhoods. Uses ghost_dd.sh's helpers (everything before
# `case $1 in`). Never edit while it runs.
# usage: ghost_dd_polish.sh P
#   zero U: the l = 1 zero in U0, -0.371265760050 + 1.414697757800 i (layout 1, kt 36, queue G)
#   zero B: the l = 1 zero in B0 with aLL = -2.5, -2.398026579562 + 0.445420020347 i (layout 1, kt 36, queue E)
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
S4_80=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M80.npz
ZU=-0.371265760050,1.414697757800
ZB=-2.398026579562,0.445420020347
pol() { local tag=$1 st=$2 l=$3 z=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$z --data=$C --tag=$tag "$@"; }
case $1 in
  P)  pol pol_D4_M48_l1_U $S4_48 1 $ZU
      pol pol_D4_M64_kt60_l1_U $S4_64 1 $ZU --kt=60
      pol pol_D4_M80_l1_U $S4_80 1 $ZU
      pol pol_D4_M48_l1_B $S4_48 1 $ZB
      pol pol_D4_M64_kt60_l1_B $S4_64 1 $ZB --kt=60
      flr floor_D4_M64_l1_U $S4_64 1 "-0.371165760050,1.414697757800;-0.371265760050,1.414797757800"
      flr floor_D4_M64_l1_B $S4_64 1 "-2.397926579562,0.445420020347;-2.398026579562,0.445520020347" ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
