#!/usr/bin/env bash
# Development queue 5 of issue #485: the mutation of W0, one determinant at Taylor order kt = 35 at the point of dev_repro_D6_M48_l1 (kt 36 reproduces #350's value).
# Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev5.sh Q5
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  Q5) job dev_repro_kt35 0 $PY $DRV $N6_48 --threads=2 --ell=1 --det=1.0,0.0 --kt=35 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
