#!/bin/bash
# Prints every number quoted in indep_ownbg533.md from the logs of the raw folder (negative-mass-raw, I533-rpi5).
# usage: bash indep_ownbg533_record.sh <path to negative-mass-raw/I533-rpi5>  > indep_ownbg533_output.txt
# The runs are the stages of scripts/stage{1,2,3}_*.sh; every exit code is in logs/exits.txt (a mutated run exits 1 when
# the mutation is caught, a clean run exits 1 when a check fails). PY is the interpreter that has numpy.
RAW=${1:?usage: indep_ownbg533_record.sh <raw I533-rpi5 folder>}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$RAW" || exit 2
show() { # show <title> <glob> <egrep pattern>
  echo; echo "== $1"
  for f in $(ls $2 2>/dev/null | sort); do echo "-- $f"; grep -hE "$3" "$f" | cut -c1-260; done
}
echo "raw folder commit $(git rev-parse --short=8 HEAD)"
echo; echo "== logs/code_commit.txt (the code commit of each stage)"
cat logs/code_commit.txt
echo; echo "== logs/exits.txt"
cat logs/exits.txt
show "stage 1: gate" "logs/stage1/GATE" "."
show "stage 1: mini stars (X0-X6 on the planted star, mutations)" "logs/stage1/build_*.log" \
  '^CHECK|^SUMMARY|^MUTATION|^omega'
show "stage 1: B1 (the default path reproduces #501's base roots)" "logs/stage1/b1_*.log" \
  '^CHECK|^SUMMARY|^MUTATION|RESULT'
show "stage 1: P2 (planted zero on the mini star)" "logs/stage1/zero_*.log" \
  '^RESULT|^CHECK|^SUMMARY|^MUTATION|^FAILED'
show "stage 2: own stars and the stored-radius stars (X0-X6, mutations)" "logs/stage2/build_*.log" \
  '^CHECK|^SUMMARY|^MUTATION|^omega|^levels'
show "stage 2: A0 (background ODE residual)" "logs/stage2/bgcheck_*.log" '^residual|^background'
show "stage 2: own star against the snapshot at the collocation nodes" "logs/stage2/diff_*.log" '^DIFF'
show "stage 2: A2 (zeros on the own and mutated stars)" "logs/stage2/z1*.log" \
  '^RESULT|^CHECK|^SUMMARY|^FAILED'
show "stage 2: A4 (mutation moves the zero more than the shift found)" "logs/stage2/A4_*.log" \
  '^CHECK|^SUMMARY'
show "stage 2: D and T1 (diagnostics, no bar)" "logs/stage2/[DT]*.log" '^DIAG'
show "stage 3: counts (A3) and controls" "logs/stage3/[KTE]*.log" \
  '^COUNT|^LUCHECK|^TRACE|^CHECK|^SUMMARY|^MUTATION|^FAILED|^ok'
show "stage 3: C3 (each zero lies in its box)" "logs/stage3/C3_*.log" '^CHECK|^SUMMARY'
show "stage 4 (post hoc, not registered): profile distance of the raw 16000-cell star from the extrapolated one" \
  "logs/stage4/*.log" '^DIFF'
echo; echo "== shifts table and graph (indep_ownbg533_graph.py)"
mkdir -p graph
$PY "$HERE/indep_ownbg533_graph.py" --raw="$RAW" --svg="$RAW/graph/indep_ownbg533_shift.svg" \
  --commit="$(grep stage2_real logs/code_commit.txt | tail -n 1 | awk '{print $3}')"
echo "exit $?"
