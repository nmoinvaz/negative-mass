#!/bin/bash
# Prints every number quoted in indep_tail535.md from the logs of the raw folder (negative-mass-raw, I535-rpi5).
# usage: bash indep_tail535_record.sh <path to negative-mass-raw/I535-rpi5>  > indep_tail535_output.txt
# The runs are the stages of scripts/stage{1,2}_*.sh and scripts/stage2_extra.sh; every exit code is in logs/exits.txt
# (a mutation that is caught exits 1, a clean run exits 1 when a check fails; "want" is the expected status).
# PY is the interpreter that has numpy and scipy.
RAW=${1:?usage: indep_tail535_record.sh <raw I535-rpi5 folder>}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$RAW" || exit 2
show() { # show <title> <glob> <egrep pattern>
  echo; echo "== $1"
  for f in $(eval ls $2 2>/dev/null | sort); do echo "-- $f"; grep -hE "$3" "$f" | cut -c1-300; done
}
echo "raw folder commit $(git rev-parse --short=8 HEAD)"
echo; echo "== logs/code_commit.txt (the code commit of each stage)"
cat logs/code_commit.txt
echo; echo "== logs/exits.txt (lines whose exit differs from want are listed first)"
awk '$1 !~ /^logs\/dev\// && $2 == "exit" && $3 != $5' logs/exits.txt
echo "-- all lines"
cat logs/exits.txt
show "stage 1: gate" "logs/stage1/GATE" "."
show "stage 1: tail form, Riccati integration, star ODE, Jacobian, default path, planted star (C1 to C5, B2) and mutations" \
  "logs/stage1/{chk,sym,ricc,ode,jac,default,starbc}_*.log" '^CHECK|^SUMMARY|^MUTATION'
show "stage 1: B1 (the default path reproduces #501's logs) and B3 (the mini star and zero rebuilt bit for bit)" \
  "logs/stage1/{b1,same,build_mini,zero_mini}*.log" '^CHECK|^SUMMARY|^MUTATION|^RESULT'
show "stage 1: C6 and C7, scans of the planted zero files and their mutations" "logs/stage1/scan_*.log" \
  '^CHECK|^SUMMARY|^MUTATION'
show "stage 1: the planted zeros (L scan, R scan)" "logs/stage1/{lscan,rscan}/zero_*.log logs/stage1/lscan/*.log" '^RESULT'
show "stage 2: stars (B3r bit for bit against #533, X0 to X6, A0) and the mutations of A0" \
  "logs/stage2/{build,same,bgcheck}_*.log" '^CHECK|^SUMMARY|^MUTATION|^omega|^levels|^residual|^background'
show "stage 2: zeros of the real stars (Newton steps, result, A2p)" "logs/stage2/z1*.log" '^  it |^RESULT|^CHECK|^SUMMARY|^FAILED'
show "stage 2: A2t, A2s, A2p and their controls" "logs/stage2/A2*.log" '^CHECK|^SUMMARY'
show "stage 2: A5 (the wrong sign of M moves the zero further than the true tail)" "logs/stage2/A5_*.log" \
  '^CHECK|^SUMMARY'
show "stage 2: F1 (the flat and nolog exterior mutations)" "logs/stage2/{F1,D_F1}_*.log" '^CHECK|^SUMMARY|^DIAG'
show "stage 2: D and T1 (diagnostics, no bar)" "logs/stage2/[DT]_*.log logs/stage2/T1_*.log" '^DIAG'
show "stage 2: post hoc, added after A5 failed, no bar: the wrong sign of M on the stored-radius 1.10 star" \
  "logs/stage2/X_*.log" '^DIAG'
echo; echo "== graph of the planted R sweep (indep_tail535_graph.py)"
mkdir -p graph
$PY "$HERE/indep_tail535_graph.py" --raw="$RAW" --svg="$RAW/graph/indep_tail535_planted.svg" \
  --commit="$(grep stage1_planted logs/code_commit.txt | tail -n 1 | awk '{print $3}')"
echo "exit $?"
