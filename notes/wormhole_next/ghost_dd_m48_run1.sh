#!/usr/bin/env bash
# Run of record 1 of issue #485: the rebuilds of the M 48 backgrounds (S1) by two routes at D = 4, 6, 10 and the M 32 rebuild at D = 4 (K2). README sections 5, 8.
# Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_run1.sh R1
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  R1) rb rb_D4_from64  0 $N4_64  $SD/D4_from64  --ref=$N4_48
      rb rb_D4_from80  0 $N4_80  $SD/D4_from80  --ref=$N4_48
      rb rb_D6_from64  0 $N6_64  $SD/D6_from64  --ref=$N6_48
      rb rb_D6_from32  0 $N6_32  $SD/D6_from32  --ref=$N6_48
      rb rb_D10_from64 0 $N10_64 $SD/D10_from64 --ref=$N10_48
      rb rb_D10_from32 0 $N10_32 $SD/D10_from32 --ref=$N10_48
      rb rb_D4_M32_from64 0 $N4_64 $SD/D4_M32_from64 --M=32 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
