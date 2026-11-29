#!/usr/bin/env bash
# Development queue 3 of issue #485: the effect of the crate's mutations noL, signL (ghost_dd.py --mutate) on the wide U0 count at D = 6, l = 1, M 32
# (4 unmutated: #350's cnt_D6_M32_U0wide_l1; kt = 8 left it at 4, dev_cnt_D6_M32_U0wide_l1_kt8). Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev3.sh Q3
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  Q3) cnt dev_cnt_D6_M32_U0wide_l1_noL $N6_32 1 U0 --aLL=-2.5 --mutate=noL
      cnt dev_cnt_D6_M32_U0wide_l1_signL $N6_32 1 U0 --aLL=-2.5 --mutate=signL ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
