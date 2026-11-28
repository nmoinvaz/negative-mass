#!/bin/bash
# Runs of record of issue #350 (notes/wormhole_next/ghost_dd.md): the l = 0 control, the flat-space checks, the B0 / U0 / full
# counts with planted zeros at l = 0, 1, 2, and the zero locations, in double-double on choptuik-large-d's background, pinned at
# 794247c8 (extract in negative-mass-i350-cld). Criteria, contours and planted zeros are in RAW/README.md, written before the
# first of these runs. One queue is one process at nice 10 and 2 threads; every job is under a 2 h limit; a job whose log ends
# in "exit 0" (or "exit 1 (expected)") is skipped on a restart; a log is never overwritten (a rerun appends). NEVER edit this
# file while a queue is running: bash reads a running script incrementally.
# usage: ghost_dd.sh QUEUE        (QUEUE: a name below)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../../.." && pwd)
ARCH=${CLDARCH:-$SRC/negative-mass-i350-cld}
RAW=${RAW:-$SRC/negative-mass-raw/I350-mac}
PY=${PY:-$SRC/choptuik-large-d/.venv/bin/python}
DRV=$HERE/ghost_dd.py
export PYTHONDONTWRITEBYTECODE=1 RAYON_NUM_THREADS=2
L=$RAW/logs; C=$RAW/counts
mkdir -p "$L" "$C"
# states: the archive's, and the T79-win ones copied beside it with their digests in states/MANIFEST
ST=$ARCH/states
S4_64=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M64.npz
S4_48=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M48.npz
S5_48=$ST/down_D5.0000.npz;  S5_64=$ST/m64_D5.0000.npz
S6_48=$ST/down_D6.0000.npz;  S6_64=$ST/m64_D6.0000.npz
S10_48=$ARCH/hp/data/states/up_D10.0000.npz
S10_64=$ARCH/hp/data/modecount_state_D10.0000_M32.npz
done_() { [ -f "$L/$1.log" ] && tail -1 "$L/$1.log" | grep -qE "^== .* exit 0|^== .* exit 1 \(expected\)"; }
job() { local tag=$1; local expect=$2; shift 2; done_ "$tag" && return 0
        echo "== $tag $(date -u '+%Y-%m-%d %H:%M') UTC: $*" >> "$L/$tag.log"
        (cd "$ARCH/hp" && gtimeout 7200 nice -n 10 "$@" >> "$L/$tag.log" 2>&1)
        local rc=$?
        local note=""; [ "$rc" = "$expect" ] && [ "$expect" != 0 ] && note=" (expected)"
        echo "== $tag exit $rc$note$([ $rc = 124 ] && echo ' (stopped at the 2 h limit)') $(date -u '+%Y-%m-%d %H:%M') UTC" >> "$L/$tag.log"; }
drv() { echo $PY $DRV "$@"; }
# flat-space checks (l = 1, 2, 3) and the l = 0 control at the production layout
flat() { local D=$1 st=$2 l=$3; job flat_D${D}_l$l 0 $PY $DRV $st --threads=2 --ell=$l --flat; }
flatmut() { local D=$1 st=$2 l=$3 mu=$4; job flat_D${D}_l${l}_$mu 1 $PY $DRV $st --threads=2 --ell=$l --flat --mutate=$mu; }
# mu_0 of l = 0 from the (q, y) form against section 1.3 (the bracket brackets mu_0 +- 0.01)
mu0() { local D=$1 st=$2 tag=$3 lo=$4 hi=$5 ref=$6; job mu0_${tag} 0 $PY $DRV $st --threads=2 --ell=0 --qy --zero=$lo,$hi --ref=$ref; }
# a B0 / U0 / full count: cnt TAG STATE ELL BOXES aLL [extra options]
cnt() { local tag=$1 st=$2 l=$3 boxes=$4; shift 4
        job $tag 0 $PY $DRV $st --threads=2 --ell=$l $( [ $l = 0 ] && echo --qy ) --count --boxes=$boxes --data=$C --tag=$tag "$@"; }
cntp() { local tag=$1 st=$2 l=$3 boxes=$4 plant=$5; shift 5
        job ${tag}_plant 0 $PY $DRV $st --threads=2 --ell=$l $( [ $l = 0 ] && echo --qy ) --count --boxes=$boxes --data=$C --tag=$tag --plant="$plant" "$@"; }
# x-check against #36's float64 code (kt = 60): xchk TAG STATE BG ELL [expected rc] [options]
xchk() { local tag=$1 st=$2 bg=$3 l=$4; local expect=${5:-0}; shift 5
         job $tag $expect $PY $HERE/ghost_dd_xcheck.py $st $bg --ell=$l --kt=60 "$@"; }
BG=$SRC/negative-mass-raw/I36-mac/bg
# the series orders: sercheck TAG STATE ELL
serc() { local tag=$1 st=$2 l=$3; job $tag 0 $PY $DRV $st --threads=2 --ell=$l --sercheck="0.05,0.4;-0.2,0.3"; }
# the floor test (CLD #838): floor TAG STATE ELL POINTS
flr() { local tag=$1 st=$2 l=$3 pts=$4; shift 4; job $tag 0 $PY $DRV $st --threads=2 --ell=$l $( [ $l = 0 ] && echo --qy ) "--floor=$pts" "$@"; }
# B0 settings: five real-axis points instead of 17 (count's trend only; B0 does not use these edges)
B0OPT="--aR=1.0 --a1=0.4 --a2=0.6"
b0() { local tag=$1 st=$2 l=$3 aLL=$4 plant=${5:-}
       cnt $tag $st $l B0 --aLL=$aLL $B0OPT
       [ -n "$plant" ] && cntp $tag $st $l B0 "$plant" --aLL=$aLL $B0OPT; }
PB0="-0.15+0.5j"
case $1 in
  # queue A: D = 4 (both layouts), then D = 6
  A)  for l in 1 2 3; do flat 4 $S4_64 $l; done
      for mu in noL signL noqrec noterm; do flatmut 4 $S4_64 1 $mu; done; flatmut 4 $S4_64 2 signT; flatmut 4 $S4_64 3 signT
      job ctl0_D4_M64 0 $PY $DRV $S4_64 --threads=2 --ell=0 "--control0=-0.2,0.3;0.1,-0.5;-0.365120237200696,0.0;0.3,0.7"
      job ctl0_D4_M64_shift 1 $PY $DRV $S4_64 --threads=2 --ell=0 "--control0=-0.2,0.3" --shift=1e-13
      job ctl0_D4_M48_kt60 0 $PY $DRV $S4_48 --threads=2 --ell=0 --kt=60 "--control0=-0.2,0.3;0.1,-0.5;-0.365120237200696,0.0;0.3,0.7"
      mu0 4 $S4_64 D4_M64 -0.3751 -0.3551 -0.365120237200696
      mu0 4 $S4_48 D4_M48 -0.3751 -0.3551 -0.365120237200696
      job mu0_D4_M64_signT 1 $PY $DRV $S4_64 --threads=2 --ell=0 --qy --mutate=signT --zero=-0.3751,-0.3551 --ref=-0.365120237200696
      job mu0_D4_M64_zplant 0 $PY $DRV $S4_64 --threads=2 --ell=0 --qy --zero=-0.26,-0.15 --zplant=-0.17 --ref=-0.17
      job mu0_D4_M64_zplant_tol 1 $PY $DRV $S4_64 --threads=2 --ell=0 --qy --zero=-0.26,-0.15 --zplant=-0.17 --ref=-0.17 --tol=1e-3
      xchk xchk_D4_l1 $S4_64 $BG/bg_D4_M64.npz 1 0
      xchk xchk_D4_l2 $S4_64 $BG/bg_D4_M64.npz 2 0
      xchk xchk_D4_l1_noL $S4_64 $BG/bg_D4_M64.npz 1 1 --mutate=noL --blocks=2
      xchk xchk_D4_l1_signL $S4_64 $BG/bg_D4_M64.npz 1 1 --mutate=signL --blocks=2
      xchk xchk_D4_l1_noterm $S4_64 $BG/bg_D4_M64.npz 1 1 --mutate=noterm --blocks=2
      serc serc_D4_l1 $S4_64 1; serc serc_D4_l2 $S4_64 2
      job serc_D4_l1_kc8 1 $PY $DRV $S4_64 --threads=2 --ell=1 --kc=8 --sercheck="0.05,0.4;-0.2,0.3"
      b0 cnt_D4_M64_l1 $S4_64 1 -0.4451 $PB0
      b0 cnt_D4_M64_l2 $S4_64 2 -0.4451 $PB0
      b0 cnt_D4_M64_l0 $S4_64 0 -0.4451 $PB0
      b0 cnt_D4_M48_l1 $S4_48 1 -0.4451
      b0 cnt_D4_M48_l2 $S4_48 2 -0.4451
      b0 cnt_D4_M48_l0 $S4_48 0 -0.4451
      flr floor_D4_M64_l0 $S4_64 0 "-0.3652202372007,0.0;-0.3650202372007,0.0"
      # D = 6
      for l in 1 2 3; do flat 6 $S6_48 $l; done
      mu0 6 $S6_48 D6_M48 -0.5152 -0.4952 -0.5052240827037351
      mu0 6 $S6_64 D6_M64 -0.5152 -0.4952 -0.5052240827037351
      xchk xchk_D6_l1 $S6_48 $BG/bg_D6_M48.npz 1 0; xchk xchk_D6_l2 $S6_48 $BG/bg_D6_M48.npz 2 0
      serc serc_D6_l1 $S6_48 1; serc serc_D6_l2 $S6_48 2
      b0 cnt_D6_M48_l1 $S6_48 1 -0.5852 $PB0
      b0 cnt_D6_M48_l2 $S6_48 2 -0.5852 $PB0
      b0 cnt_D6_M48_l0 $S6_48 0 -0.5852 $PB0
      b0 cnt_D6_M64_l1 $S6_64 1 -0.5852
      b0 cnt_D6_M64_l2 $S6_64 2 -0.5852
      flr floor_D6_M48_l0 $S6_48 0 "-0.5053240827037,0.0;-0.5051240827037,0.0" ;;
  # queue B: D = 5, then D = 10
  B)  for l in 1 2 3; do flat 5 $S5_48 $l; done
      for l in 1 2 3; do flat 10 $S10_48 $l; done
      mu0 5 $S5_48 D5_M48 -0.4531 -0.4331 -0.4430361582119213
      mu0 5 $S5_64 D5_M64 -0.4531 -0.4331 -0.4430361582119213
      mu0 10 $S10_48 D10_M48 -0.6861 -0.6661 -0.676124203429
      xchk xchk_D5_l1 $S5_48 $BG/bg_D5_M48.npz 1 0; xchk xchk_D5_l2 $S5_48 $BG/bg_D5_M48.npz 2 0
      xchk xchk_D10_l1 $S10_48 $BG/bg_D10_M48.npz 1 0; xchk xchk_D10_l2 $S10_48 $BG/bg_D10_M48.npz 2 0
      serc serc_D5_l1 $S5_48 1; serc serc_D5_l2 $S5_48 2; serc serc_D10_l1 $S10_48 1; serc serc_D10_l2 $S10_48 2
      b0 cnt_D5_M48_l1 $S5_48 1 -0.5230 $PB0
      b0 cnt_D5_M48_l2 $S5_48 2 -0.5230 $PB0
      b0 cnt_D5_M48_l0 $S5_48 0 -0.5230 $PB0
      b0 cnt_D5_M64_l1 $S5_64 1 -0.5230
      b0 cnt_D5_M64_l2 $S5_64 2 -0.5230
      b0 cnt_D10_M48_l1 $S10_48 1 -0.7061 $PB0
      b0 cnt_D10_M48_l2 $S10_48 2 -0.7061 $PB0
      b0 cnt_D10_M48_l0 $S10_48 0 -0.7061 $PB0
      if [ -f "$S10_64" ]; then mu0 10 $S10_64 D10_M32 -0.6861 -0.6661 -0.676124203429
         b0 cnt_D10_M32_l1 $S10_64 1 -0.7061; b0 cnt_D10_M32_l2 $S10_64 2 -0.7061; fi
      flr floor_D5_M48_l0 $S5_48 0 "-0.4431361582119,0.0;-0.4429361582119,0.0"
      flr floor_D10_M48_l0 $S10_48 0 "-0.6762242034290,0.0;-0.6760242034290,0.0" ;;
  # queue C: the wide B0-type boxes (aLL = -2.5) for the least-damped zeros, both layouts, then the candidate of #36's
  # (aL = 0.30, D = 4) and the floor sensitivity
  C)  for l in 1 2; do
        b0 cnt_D4_M64_wide_l$l $S4_64 $l -2.5
        b0 cnt_D4_M48_wide_l$l $S4_48 $l -2.5
      done
      cnt cnt_D4_M64_cand_l1 $S4_64 1 B0 --aLL=-0.4451 --aL=0.30 $B0OPT
      cnt cnt_D4_M48_cand_l1 $S4_48 1 B0 --aLL=-0.4451 --aL=0.30 $B0OPT
      for l in 1 2; do
        b0 cnt_D5_M48_wide_l$l $S5_48 $l -2.5
        b0 cnt_D5_M64_wide_l$l $S5_64 $l -2.5
        b0 cnt_D6_M48_wide_l$l $S6_48 $l -2.5
        b0 cnt_D6_M64_wide_l$l $S6_64 $l -2.5
        b0 cnt_D10_M48_wide_l$l $S10_48 $l -2.5
      done
      if [ -f "$S10_64" ]; then for l in 1 2; do b0 cnt_D10_M32_wide_l$l $S10_64 $l -2.5; done; fi
      flr floor_D4_M64_l0_sens $S4_64 0 "-0.3652202372007,0.0;-0.3650202372007,0.0" --rel=9.094947017729282e-13 ;;
  # queue D: U0 and full at D = 4, layout 1, l = 0, 1, 2, with planted zeros (U0: two zeros of the upper strip; full: a pair)
  D)  PU="--plantu=-0.02+1.36771j --plantu=-0.02+2.27952j"
      for l in 0 1 2; do
        cnt cnt_D4_M64_U0_l$l $S4_64 $l U0 --aLL=-0.4451
        job cnt_D4_M64_U0_l${l}_plant 0 $PY $DRV $S4_64 --threads=2 --ell=$l $( [ $l = 0 ] && echo --qy ) --count --boxes=U0 --data=$C --tag=cnt_D4_M64_U0_l$l $PU --aLL=-0.4451
      done
      for l in 0 1 2; do
        cnt cnt_D4_M64_full_l$l $S4_64 $l full --aLL=-0.4451
        cntp cnt_D4_M64_full_l$l $S4_64 $l full "1.3+0.9j" --aLL=-0.4451
      done ;;
  *) echo "unknown queue $1"; exit 2;;
esac
