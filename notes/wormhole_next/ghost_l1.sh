#!/bin/bash
# Runs of record of issue #36 (notes/wormhole_next/ghost_l1.md): the l = 0 control, the real-axis scans of l = 1, 2, and the
# B0 windings with planted pairs at D = 4, 5, 6, on choptuik-large-d's background tables (read-only on CLD).
# Criteria, edges and planted pairs are in RAW/README.md, written before the first of these runs. Two queues of one process
# each at nice 10; every job under a 2 h limit; a job whose log ends in "exit 0" or "exit 1 (expected)" is skipped on a
# restart, and a log is never overwritten (a rerun appends). Every job logs CLD's commit, `git status --short hp` and the
# kernel's sha1; a change in CLD's hp/ scripts the jobs use stops it (exit 99).
# usage: ghost_l1.sh A|B
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
CLD=${CLD:-$(cd "$HERE/../../.." && pwd)/choptuik-large-d}
RAW=${RAW:-$(cd "$HERE/../../.." && pwd)/negative-mass-raw/I36-mac}
PY=${PY:-$(cd "$HERE/../../.." && pwd)/negative-mass/.venv/bin/python}
export PYTHONDONTWRITEBYTECODE=1
L=$RAW/logs; C=$RAW/counts; B=$RAW/bg; R=$RAW/results
mkdir -p "$L" "$C" "$R"
done_() { [ -f "$L/$1.log" ] && tail -1 "$L/$1.log" | grep -qE "exit 0|exit 1 \(expected\)"; }
dirty() { git -C "$CLD" status --short hp | grep -E "modecount_(wind|common)\.py|modecount_cx|hpkernel"; }
envrec() { echo "-- env: CLD $(git -C "$CLD" log -1 --format='%h %s' | cut -c1-70); hp status [$(git -C "$CLD" status --short hp | tr '\n' ';')]; modecount_wind.py sha1 $(shasum "$CLD/hp/modecount_wind.py" | cut -c1-12); python $($PY -V 2>&1)"; }
job() { local tag=$1; local expect=${2:-0}; shift 2; done_ "$tag" && return 0
        echo "== $tag $(date -u '+%Y-%m-%d %H:%M') UTC: $*" >> "$L/$tag.log"; envrec >> "$L/$tag.log"
        if [ -n "$(dirty)" ]; then echo "== $tag exit 99 (uncommitted change in CLD hp/: $(dirty | tr '\n' ';')) $(date -u '+%Y-%m-%d %H:%M') UTC" >> "$L/$tag.log"; return 99; fi
        (cd "$HERE" && gtimeout 7200 nice -n 10 "$@" >> "$L/$tag.log" 2>&1)
        local rc=$?
        local note=""; [ "$rc" = "$expect" ] && [ "$expect" != 0 ] && note=" (expected)"
        echo "== $tag exit $rc$note$([ $rc = 124 ] && echo ' (stopped at the 2 h limit)') $(date -u '+%Y-%m-%d %H:%M') UTC" >> "$L/$tag.log"; }
# exit line check: "exit 1 (expected)" is what done_ looks for in a mutation job
chk() { local D=$1 st=$2; shift 2; job chk_D$D$([ $# -gt 0 ] && echo "_${1#--mutate=}") $([ $# -gt 0 ] && echo 1 || echo 0) $PY ghost_l1_check.py $B/$st --K=48 "$@"; }
ctl() { local D=$1 st=$2 lo=$3 hi=$4 xm=$5; job ctl_D${D}_xm$xm 0 $PY ghost_l1.py $B/$st --l=0 --kf=21 --K=48 --xm=$xm --zero=$lo,$hi; }
scn() { local D=$1 st=$2 l=$3 xm=$4 step=$5; job scan_D${D}_l${l}_xm$xm 0 $PY ghost_l1.py $B/$st --l=$l --kf=21 --K=48 --xm=$xm --scan=-3.0,-0.1,$step; }
cnt() { local D=$1 st=$2 l=$3 all=$4 kf=$5 plant=${6:-}
        local tag=cnt_D${D}_l${l}_kf$kf
        job $tag 0 $PY ghost_l1.py $B/$st --l=$l --kf=$kf --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=$all
        [ -n "$plant" ] && job ${tag}_plant 0 $PY ghost_l1.py $B/$st --l=$l --kf=$kf --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=$all --plant=$plant; }
# the left edges aLL are 0.08 left of CLD's real-axis zero mu_0 (wormhole_next.md section 1.3), moved by CLD's far() rule away
# from the candidate poles' real parts: README "Contours"
case $1 in
  A)  chk 4 bg_D4_M64.npz; chk 4 bg_D4_M64.npz --mutate=noL; chk 4 bg_D4_M64.npz --mutate=signT; chk 4 bg_D4_M64.npz --mutate=noterm
      chk 5 bg_D5_M48.npz; chk 6 bg_D6_M48.npz
      for xm in 0.45 0.5 0.55; do ctl 4 bg_D4_M64.npz -0.3751 -0.3551 $xm; done
      for l in 1 2; do scn 4 bg_D4_M64.npz $l 0.5 0.05; scn 4 bg_D4_M64.npz $l 0.45 0.1; scn 4 bg_D4_M64.npz $l 0.55 0.1; done
      for l in 0 1 2; do cnt 4 bg_D4_M64.npz $l -0.4451 21 $([ $l != 0 ] && echo -0.15+0.5j); done
      cnt 4 bg_D4_M64.npz 1 -0.4451 41; cnt 4 bg_D4_M64.npz 2 -0.4451 41
      ;;
  B)  for xm in 0.45 0.5 0.55; do ctl 5 bg_D5_M48.npz -0.4530 -0.4330 $xm; ctl 6 bg_D6_M48.npz -0.5152 -0.4952 $xm; done
      for l in 1 2; do for D in 5 6; do for xm in 0.5; do scn $D bg_D${D}_M48.npz $l $xm 0.05; done; scn $D bg_D${D}_M48.npz $l 0.45 0.1; scn $D bg_D${D}_M48.npz $l 0.55 0.1; done; done
      for l in 0 1 2; do cnt 5 bg_D5_M48.npz $l -0.5230 21 $([ $l != 0 ] && echo -0.15+0.5j); done
      for l in 0 1 2; do cnt 6 bg_D6_M48.npz $l -0.5852 21 $([ $l != 0 ] && echo -0.15+0.5j); done
      ;;
  C)  # A2 (README section 8b): B0 of l = 1, 2 at D = 4 with the left edge further left, to bracket where the zeros of the
      # pilot (aLL = -2.0: 2 zeros at l = 1, 4 at l = 2) lie
      for all in -2.0 -1.2 -0.65; do for l in 1 2; do
        tag=cntA2_D4_l${l}_aLL${all}
        job $tag 0 $PY ghost_l1.py $B/bg_D4_M64.npz --l=$l --kf=21 --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=$all
      done; done
      ;;
  D)  # A3 (README section 8c): the B0 counts at D = 4 without the harmonic truncation
      tag=cntA3_D4_l1_kfnone
      job $tag 0 $PY ghost_l1.py $B/bg_D4_M64.npz --l=1 --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=-0.4451
      ;;
  E)  tag=cntA3_D4_l2_kfnone
      job $tag 0 $PY ghost_l1.py $B/bg_D4_M64.npz --l=2 --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=-0.4451
      ;;
  F)  # A3: kf = 41 at D = 5 and 6
      for l in 1 2; do cnt 5 bg_D5_M48.npz $l -0.5230 41; done
      for l in 1 2; do cnt 6 bg_D6_M48.npz $l -0.5852 41; done
      ;;
  G)  # A3 (iii): the planted pair at D = 4 without truncation (shares the evaluations of D and E)
      for l in 1 2; do
        tag=cntA3_D4_l${l}_kfnone
        job ${tag}_plant 0 $PY ghost_l1.py $B/bg_D4_M64.npz --l=$l --K=48 --hp=$CLD/hp --data=$C --tag=$tag --count --boxes=B0 --aLL=-0.4451 --plant=-0.15+0.5j
      done
      ;;
esac
