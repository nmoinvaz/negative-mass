#!/bin/bash
# Queue Q of issue #350: the located l = 2 zero at D = 4 (queue E), the D = 5 l = 2 zero and the D = 10 l = 1 zero (queue H) at the
# other layouts and at kt = 60 by Newton (`ghost_dd.py --polish`), and the floor test at their neighbourhoods. Same pass rules as queue P.
# Uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_polish2.sh Q
#   zero 4: D = 4, l = 2: -0.640689550604 + 0.863581773322 i (layout 1, M 64, kt 36)
#   zero 5: D = 5, l = 2: -1.250319846341 + 0.784632275012 i (layout 1, M 48)
#   zero 10: D = 10, l = 1: -1.065425807770 + 0.788066258198 i (layout 1, M 48)
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
S4_80=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M80.npz
Z4=-0.640689550604,0.863581773322
Z5=-1.250319846341,0.784632275012
Z10=-1.065425807770,0.788066258198
pol() { local tag=$1 st=$2 l=$3 z=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$z --data=$C --tag=$tag "$@"; }
case $1 in
  Q)  pol pol_D4_M48_l2 $S4_48 2 $Z4
      pol pol_D4_M64_kt60_l2 $S4_64 2 $Z4 --kt=60
      pol pol_D5_M64_l2 $S5_64 2 $Z5
      pol pol_D10_M32_l1 $S10_64 1 $Z10
      pol pol_D5_M48_kt60_l2 $S5_48 2 $Z5 --kt=60
      pol pol_D10_M48_kt60_l1 $S10_48 1 $Z10 --kt=60
      pol pol_D4_M80_l2 $S4_80 2 $Z4
      flr floor_D4_M64_l2 $S4_64 2 "-0.640589550604,0.863581773322;-0.640689550604,0.863681773322"
      flr floor_D5_M48_l2 $S5_48 2 "-1.250219846341,0.784632275012;-1.250319846341,0.784732275012"
      flr floor_D10_M48_l1 $S10_48 1 "-1.065325807770,0.788066258198;-1.065425807770,0.788166258198" ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
