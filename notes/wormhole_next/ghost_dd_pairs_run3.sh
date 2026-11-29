#!/usr/bin/env bash
# Queues RA and RB of issue #486 (runs of record, RAW/README.md section 8.4): the M 64 chain (`ghost_dd_pairs.py --refine`: polish of each member of the located pair at M 64,
# a box of half-width 0.02 around it, the image offset, the kt = 60 polish) from the plain M 32 record of each box. Bars: H1 1e-9 at D = 6, 10 and 1e-6 at D = 5. Uses
# ghost_dd_pairs_lib.sh. Never edit while it runs.
# usage: ghost_dd_pairs_run3.sh RA | RB      (RA: D = 5 l = 1, D = 10 l = 2; RB: D = 6 l = 1, 2)
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
ref() { local D=$1 st=$2 l=$3 same=$4; job ref_D${D}_M64_l$l 0 $PY $PRS $st --threads=2 --ell=$l --refine=loc_D${D}_M32_l$l --samebar=$same --kt60 --data=$C --tag=ref_D${D}_M64_l$l; }
case $1 in
  RB) ref 6 $S6_64 1 1e-9; ref 6 $S6_64 2 1e-9 ;;
  RA) ref 5 $S5_64 1 1e-6; ref 10 $S10_M64 2 1e-9 ;;
  *) echo "unknown queue $1"; exit 2;;
esac
