#!/bin/bash
# Queue E of issue #350: the least-damped zeros at D = 4 (l = 1, 2), layout 1. A separate file because ghost_dd.sh was running when
# it was written; it uses ghost_dd.sh's helpers (everything before `case $1 in`). Never edit while it runs.
# usage: ghost_dd_zeros.sh E | F | G
#   G: the U0 box at D = 4, l = 1 (zeru below), plain and with a planted zero at -0.2 + 1.2 i
#   E: Delves-Lyness in the half box (-2.5, 0.08) x (0, omega/2) (the wide count found 2 = a conjugate pair, no real-axis sign change,
#      so one zero), then the same with a planted zero at -0.15 + 0.5 i in the box (the evaluations are cached; the planted zero must be
#      found to 1e-8 beside the real one).
#   F: the located zeros of E at the other layout and at kt = 60 by Newton (`--polish`), from the zero of E's record in `zeros.jsonl`
#      (arguments: queue F, layout state, tag, ell, re, im, extra options).
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
# zer LOGTAG CACHETAG STATE ELL [options]: the log is per job, the evaluation cache (counts/CACHETAG_raw.jsonl) is shared by a planted rerun
zer() { local tag=$1 cache=$2 st=$3 l=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --zeros --re=-2.5,0.08 --im=0,0.9118 --panel=0.5 --gl=8 --data=$C --tag=$cache "$@"; }
# zeru: the same in the box U0 = (-0.4451, 0.08) x (omega/2, 1.5 omega) (the two zeros of a U0 count are one zero and its image under
# lambda -> conj(lambda) + 2 i omega); panels <= 0.62 (three on a vertical edge), 8 nodes
zeru() { local tag=$1 cache=$2 st=$3 l=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --zeros --re=-0.4451,0.08 --im=0.9118,2.7354 --panel=0.62 --gl=8 --data=$C --tag=$cache "$@"; }
case $1 in
  G)  zeru zerU_D4_M64_l1 zerU_D4_M64_l1 $S4_64 1
      zeru zerU_D4_M64_l1_plant zerU_D4_M64_l1 $S4_64 1 --plant=-0.2+1.2j ;;
  E)  for l in 1 2; do
        zer zer_D4_M64_l$l zer_D4_M64_l$l $S4_64 $l
        zer zer_D4_M64_l${l}_plant zer_D4_M64_l$l $S4_64 $l --plant=-0.15+0.5j
      done ;;
  F)  shift; st=$1; tag=$2; l=$3; re=$4; im=$5; shift 5
      job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$re,$im --data=$C --tag=$tag "$@" ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
