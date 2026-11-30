#!/usr/bin/env bash
# Development queue 2 of issue #485: the effect of the Taylor-order mutation kt = 8 on the wide U0 count at D = 6, l = 1, M 32 (4 at kt 36: #350's
# cnt_D6_M32_U0wide_l1), the planted control and the count's cost at kt 60 on M 32. Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev2.sh Q2
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  Q2) cnt dev_cnt_D6_M32_U0wide_l1_kt8 $N6_32 1 U0 --aLL=-2.5 --kt=8 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
