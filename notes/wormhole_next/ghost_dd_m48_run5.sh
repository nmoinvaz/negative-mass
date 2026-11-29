#!/usr/bin/env bash
# Runs of record 5 of issue #485: queue A's remaining jobs (queue A's shell was stopped by PID during its D = 6 l = 1 kt 60 job, which finished as an orphan; README incidents): the plain D = 6 l = 1 kt 60
# count on the cache of the planted run, then the l = 2 kt 60 counts of the rebuilt D = 10 and D = 6 M 48 (route a). Sources ghost_dd_m48_lib.sh. NEVER edit while it runs. usage: ghost_dd_m48_run5.sh A2
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  A2) cnt1 m48_D6_R48a_kt60_l1 $R6_a 1 60
      cnt2 m48_D10_R48a_kt60_l2 $R10_a 2 60 $P10A $P10B
      cnt2 m48_D6_R48a_kt60_l2  $R6_a  2 60 $P6A  $P6B ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
