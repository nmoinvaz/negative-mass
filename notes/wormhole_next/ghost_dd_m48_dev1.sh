#!/usr/bin/env bash
# Development queue 1 of issue #485: one rebuild of the D = 6 M 48 background from the M 64 state (timing, behaviour of ghost_dd_m48.py), then
# the S1 mutations on it. Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev1.sh Q1
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  Q1) rb dev_rb_D6_from64 0 $N6_64 $SD/dev_D6_from64 --ref=$N6_48
      rb dev_rb_D6_from64_zshift 1 $N6_64 $SD/dev_D6_from64 --ref=$N6_48 --mutate=zshift
      rb dev_rb_D6_from64_dshift 1 $N6_64 $SD/dev_D6_from64 --ref=$N6_48 --mutate=dshift ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
