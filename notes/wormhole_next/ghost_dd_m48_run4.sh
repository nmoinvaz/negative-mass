#!/usr/bin/env bash
# Runs of record 4 of issue #485 (README section 5b): the D = 5 M 32 background rebuilt from the M 64 state (another plan than #486's), and its wide U0 count at kt 36 (planted run,
# then plain). Sources ghost_dd_m48_lib.sh. NEVER edit while it runs. usage: ghost_dd_m48_run4.sh E
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
S5_M32=$ARCH/hp/data/modecount_state_D5.0000_M32.npz
R5_32=$SD/D5_M32_from64/modecount_state_D5.0000_M32.npz
P5A="-1.30+1.5j"; P5B="-1.30+2.400537924j"
case $1 in
  E)  rb rb_D5_M32_from64 0 $S5_64 $SD/D5_M32_from64 --M=32 --ref=$S5_M32
      cnt2 m48_D5_R32_kt36_l1 $R5_32 1 36 $P5A $P5B ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
