#!/bin/bash
# Queue T of issue #350: controls of the line scan at l = 0 (the (q, y) form has the zero of det T at lambda = i omega, Re = 0; CLD's (p, m) form has
# none), then the l = 2 zero on the line Im = omega at D = 4 (queue L) at the other layouts, at kt = 60 and under the floor test. Uses
# ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_line2.sh T
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
S4_80=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M80.npz
ZL=-2.1159374776091,1.8236169217554
pol() { local tag=$1 st=$2 l=$3 z=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$z --data=$C --tag=$tag "$@"; }
ln_() { local tag=$1 st=$2 l=$3; shift 3
        job $tag 0 $PY $HERE/ghost_dd_line.py $st --ell=$l --data=$C --tag=$tag "$@"; }
case $1 in
  T)  ln_ line_D4_M64_l0_qy $S4_64 0 --lo=-0.5 --hi=0.2 --h=0.1 --qy
      ln_ line_D4_M64_l0_pm $S4_64 0 --lo=-0.5 --hi=0.2 --h=0.1
      pol pol_D4_M48_l2_line $S4_48 2 $ZL
      pol pol_D4_M64_kt60_l2_line $S4_64 2 $ZL --kt=60
      pol pol_D4_M80_l2_line $S4_80 2 $ZL
      flr floor_D4_M64_l2_line $S4_64 2 "-2.1158374776091,1.8236169217554;-2.1159374776091,1.8237169217554"
      ln_ line_D4_M48_l2 $S4_48 2 --lo=-2.5 --hi=-0.4451 --h=0.1
      # the wide U0 counts at D = 5 (l = 2: 1, l = 1: 4) and D = 6 (l = 1: 6) are not zero: the zeros on the line (odd counts are line zeros)
      ln_ line_D5_M48_l2 $S5_48 2 --lo=-2.5 --hi=0.1 --h=0.1
      ln_ line_D5_M48_l1 $S5_48 1 --lo=-2.5 --hi=0.1 --h=0.1
      ln_ line_D6_M48_l1 $S6_48 1 --lo=-2.5 --hi=0.3 --h=0.1 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
