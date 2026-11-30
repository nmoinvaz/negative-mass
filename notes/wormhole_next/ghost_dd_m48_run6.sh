#!/usr/bin/env bash
# Runs of record 6 of issue #485: the l = 2 kt 60 counts of the native D = 10 and D = 6 M 48 states (plan A), one queue each, then the M 32 l = 2 references at kt 60.
# Sources ghost_dd_m48_lib.sh. NEVER edit while it runs. usage: ghost_dd_m48_run6.sh D1 | D2
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  D1) cnt2 m48_D10_N48_kt60_l2 $N10_48 2 60 $P10A $P10B
      cnt2 m48_D10_M32_kt60_l2 $N10_32 2 60 $P10A $P10B ;;
  D2) cnt2 m48_D6_N48_kt60_l2  $N6_48  2 60 $P6A  $P6B
      cnt2 m48_D6_M32_kt60_l2  $N6_32  2 60 $P6A  $P6B ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
