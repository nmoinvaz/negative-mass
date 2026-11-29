#!/usr/bin/env bash
# Helpers of the queues of issue #485 (ghost_dd_m48_*.sh source this file; it defines variables and functions and runs nothing).
# #350's helpers (job, done_, the state paths: everything between ghost_dd.sh's `set -u` and its case statement) are used with RAW set to
# the I485-mac folder of the raw repository. One queue is one process at nice 10 and 2 threads; every job is under a 2 h limit; a job whose
# log ends in "exit 0" (or "exit 1 (expected)") is skipped on a restart; a log is never overwritten (a rerun appends). NEVER edit a queue
# file while it runs: bash reads a running script incrementally.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export RAW=${RAW:-$(cd "$HERE/../../.." && pwd)/negative-mass-raw/I485-mac}
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
M48=$HERE/ghost_dd_m48.py
LOC=$HERE/ghost_dd_m48_locate.py
SD=$RAW/states
# native and neighbouring states (read-only): D = 4 (CLD's lowDn series), D = 6 and 10 (the M 48 production states and the resamples of #350)
N4_48=$S4_48; N4_64=$S4_64; N4_80=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M80.npz
N6_48=$S6_48; N6_64=$S6_64; N6_32=$ARCH/hp/data/modecount_state_D6.0000_M32.npz
N10_48=$S10_48; N10_64=$ARCH/hp/data/modecount_state_D10.0000_M64.npz; N10_32=$ARCH/hp/data/modecount_state_D10.0000_M32.npz
# rebuilt M 48 states, one folder per route (the file in each is modecount_state_D<D>_M48.npz)
R4_a=$SD/D4_from64/modecount_state_D4.0000_M48.npz;   R4_b=$SD/D4_from80/modecount_state_D4.0000_M48.npz
R6_a=$SD/D6_from64/modecount_state_D6.0000_M48.npz;   R6_b=$SD/D6_from32/modecount_state_D6.0000_M48.npz
R10_a=$SD/D10_from64/modecount_state_D10.0000_M48.npz; R10_b=$SD/D10_from32/modecount_state_D10.0000_M48.npz
# rb LOGTAG EXPECT SRC OUTDIR [options]: the rebuild of a state (ghost_dd_m48.py)
rb() { local tag=$1 expect=$2 src=$3 out=$4; shift 4
       job $tag $expect $PY $M48 $src --M=48 --out=$out --tag=$tag --threads=2 "$@"; }
# loc LOGTAG CACHETAG EXPECT STATE ELL ARGS...: one Delves-Lyness job of the wide U0 box (ghost_dd_m48_locate.py = #486's ghost_dd_pairs.py)
loc() { local tag=$1 cache=$2 expect=$3 st=$4 l=$5; shift 5
        job $tag $expect $PY $LOC $st --threads=2 --ell=$l --locate --data=$C --tag=$cache "$@"; }
B6="--re=-2.5,0.30 --imw=0.5,1.5"; B10="--re=-2.5,0.2593 --imw=0.5,1.5"
# the wide U0 counts of the rebuilt states: the planted run first (two single zeros p and its image conj(p) + 2 i omega, +2), then the plain run on the same cache.
# cnt2 TAG STATE ELL KT P1 P2 (the cache and the run names are TAG: one cache per state and kt; the cache is not keyed by layout, so never reuse a TAG)
cnt2() { local tag=$1 st=$2 l=$3 kt=$4 p1=$5 p2=$6; local ktopt=""; [ "$kt" != 36 ] && ktopt="--kt=$kt"
         job ${tag}_plant 0 $PY $DRV $st --threads=2 --ell=$l --count --boxes=U0 --data=$C --tag=$tag --plantu=$p1 --plantu=$p2 --aLL=-2.5 $ktopt
         job ${tag} 0 $PY $DRV $st --threads=2 --ell=$l --count --boxes=U0 --data=$C --tag=$tag --aLL=-2.5 $ktopt; }
# planted zeros: p = -1.30 + 1.50 i at D = 6 (omega 2.087795428: image Im 2 omega - 1.5 = 2.675590856), p = -1.30 + 1.80 i at D = 10 (omega 2.492260460: image Im 3.184520920)
P6A="-1.30+1.5j";  P6B="-1.30+2.675590856j"
P10A="-1.30+1.8j"; P10B="-1.30+3.18452092j"
# the same two outside the box (Re -3.0 < aLL = -2.5): the mutation of W1
P6Ao="-3.0+1.5j";  P6Bo="-3.0+2.675590856j"
# pol TAG STATE ELL RE,IM [options]: Newton polish of a zero (ghost_dd.py --polish), the record in $C/polish.jsonl
pol() { local tag=$1 st=$2 l=$3 z=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l --polish=$z --data=$C --tag=$tag "$@"; }
# D = 4 zeros (#350's table, M 64, kt 36): the l = 1 pair in U0, the l = 1 pair in B0, the l = 2 pair in B0, the l = 2 zero on the line Im = omega
Z4U=-0.371265760050,1.414697757800; Z4B=-2.398026579562,0.445420020347; Z42=-0.640689550604,0.863581773322; Z4L=-2.1159374776091,1.8236169217554
# cnt1 TAG STATE ELL KT: a plain count without a planted run (the references and the planted-run-free repeats)
cnt1() { local tag=$1 st=$2 l=$3 kt=$4; local ktopt=""; [ "$kt" != 36 ] && ktopt="--kt=$kt"
         job ${tag} 0 $PY $DRV $st --threads=2 --ell=$l --count --boxes=U0 --data=$C --tag=$tag --aLL=-2.5 $ktopt; }
# the native M 48 states themselves at kt 60 (their own segment plan) and the route-b rebuilds
