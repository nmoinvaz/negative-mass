#!/usr/bin/env bash
# Development queue 4 of issue #486: the reference check (P8) and the M 64 chain on a known zero, D = 5, l = 1: a box of half-width 0.02 around the line zero
# -1.0095223063 + i omega at M 32 (its own Delves-Lyness zero against the polish of dev_per_D5_M32_l1line), plain and with the reference moved by 1e-6
# (`shiftref`), then --refine of that record at M 64 (polish, small box, image offset, kt 60). Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
BX="--re=-1.0295,-0.9895 --im=1.9303,1.9703 --expectN=1 --lines=-1.0095223063487 --npairs=0 --ref=-1.0095223063487+1.9502688609037j"
prs dev_box_D5_M32 dev_box_D5_M32 0 $S5_32 1 $BX
prs dev_mut_shiftref_box dev_box_D5_M32 1 $S5_32 1 $BX --mutate=shiftref
job dev_refine_D5_M64 0 $PY $PRS $S5_64 --threads=2 --ell=1 --refine=dev_box_D5_M32 --which=all --samebar=1e-6 --kt60 --data=$C --tag=dev_ref_D5_M64
