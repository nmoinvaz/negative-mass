#!/usr/bin/env bash
# Run of record 7 of issue #485: the plain D = 6, l = 2 kt 60 count of the native M 48 state on the cache of its planted run (queue D2's shell was stopped by PID after the planted run; README section 9).
# Sources ghost_dd_m48_lib.sh. NEVER edit while it runs. usage: ghost_dd_m48_run7.sh P
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  P)  cnt1 m48_D6_N48_kt60_l2 $N6_48 2 60 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
