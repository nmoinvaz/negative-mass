#!/usr/bin/env bash
# Helpers of the queues of issue #486 (ghost_dd_pairs_*.sh source this file; it defines variables and functions and runs nothing).
# The image pairs of the wide upper strip at D = 5 (l = 1), D = 6 (l = 1, 2) and D = 10 (l = 2) are located by Delves-Lyness at M 32
# (ghost_dd_pairs.py) and polished at M 64 (ghost_dd.py --polish). ghost_dd.sh's helpers (job, done_, the state paths: everything between
# its `set -u` and its case statement) are used with RAW set to the I486-mac folder of the raw repository. One queue is one process at nice 10 and
# 2 threads; every job is under a 2 h limit; a job whose log ends in "exit 0" (or "exit 1 (expected)") is skipped on a restart; a log is never
# overwritten. NEVER edit a queue file while it runs: bash reads a running script incrementally.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export RAW=${RAW:-$(cd "$HERE/../../.." && pwd)/negative-mass-raw/I486-mac}
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
PRS=$HERE/ghost_dd_pairs.py
S5_32=$ARCH/hp/data/modecount_state_D5.0000_M32.npz
S6_32=$ARCH/hp/data/modecount_state_D6.0000_M32.npz
S10_32=$ARCH/hp/data/modecount_state_D10.0000_M32.npz
S10_M64=$ARCH/hp/data/modecount_state_D10.0000_M64.npz
# prs LOGTAG CACHETAG EXPECT STATE ELL ARGS...: one Delves-Lyness job (the evaluations of CACHETAG are shared by the planted, mutated and plain runs of a box)
prs() { local tag=$1 cache=$2 expect=$3 st=$4 l=$5; shift 5
        job $tag $expect $PY $PRS $st --threads=2 --ell=$l --locate --data=$C --tag=$cache "$@"; }
# per LOGTAG CACHETAG STATE ELL RE,IM [options]: the symmetry of the numerical determinant (polish of z and of its image conj(z) + 2 i omega)
per() { local tag=$1 cache=$2 st=$3 l=$4 z=$5; shift 5
        job $tag 0 $PY $PRS $st --threads=2 --ell=$l --period=$z --data=$C --tag=$cache "$@"; }
# the real boxes: the wide U0 of the counts (Re -2.5 .. aL, Im omega/2 .. 3 omega/2) and the line zeros of #350's table (real parts)
B5="--re=-2.5,0.08 --imw=0.5,1.5";    L5="-1.0095223058198,-1.9283364989936"
B6="--re=-2.5,0.30 --imw=0.5,1.5";    L6a="-1.0023984723947,-1.9541094600971"; L6b="-2.0091659889236"
B10="--re=-2.5,0.2593 --imw=0.5,1.5"; L10="-1.9999913964834"
