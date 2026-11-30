#!/usr/bin/env bash
# Development queue 0 of issue #485: the Taylor-block constraint of the test field (ghost_dd_kt.py) at the three layouts of D = 6 and D = 10
# (M 32, M 48 native, M 64), kt = 36 and 60, the numbers of Taylor steps per block (the segment plan) in the same output. Sources
# ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev0.sh Q0
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
KT=$HERE/ghost_dd_kt.py
mkdir -p "$RAW/results"
kt() { local tag=$1 st=$2; job $tag 0 $PY $KT $st --out=$RAW/results/$tag.jsonl --kts=36,60 --threads=2; }
case $1 in
  Q0) kt dev_kt_D6_M32 $N6_32; kt dev_kt_D6_M48 $N6_48; kt dev_kt_D6_M64 $N6_64
      kt dev_kt_D10_M32 $N10_32; kt dev_kt_D10_M48 $N10_48; kt dev_kt_D10_M64 $N10_64 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
