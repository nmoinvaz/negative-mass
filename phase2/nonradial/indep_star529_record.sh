#!/bin/bash
# Prints every number quoted in indep_star529.md from the logs of the raw folder (negative-mass-raw, I529-rpi5).
# usage: bash indep_star529_record.sh <path to negative-mass-raw/I529-rpi5>  > indep_star529_output.txt
# The runs are the stages of scripts/launch_I529.sh; their exit codes are in logs/exit_codes.txt (a mutated run exits 1
# when the mutation is caught, a clean run exits 1 when a check fails). PY is the interpreter that has numpy.
RAW=${1:?usage: indep_star529_record.sh <raw I529-rpi5 folder>}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$RAW" || exit 2
echo "raw folder commit $(git rev-parse --short=8 HEAD)"
echo "code commit of the runs: $(cat logs/code_commit.txt)"
echo; echo "== logs/exit_codes.txt"
cat logs/exit_codes.txt
echo; echo "== eqs (E1-E4: derivation against the hand form, theta-theta, series)"
for f in $(ls logs/eqs/*.log | sort); do
  echo "-- $f"; grep -hE '^CHECK|^SUMMARY' "$f" | cut -c1-220
done
echo; echo "== planted (P1-P5)"
for f in $(ls logs/planted/*.log | sort); do
  echo "-- $f"; grep -hE '^CHECK|^SUMMARY|^ALL|^---' "$f" | cut -c1-220
done
echo; echo "== real, clean (R1-R8) and the own values"
for f in $(ls logs/real/real_1.[0-9]*_2*.log | sort); do
  echo "-- $f"; grep -hE '^mesh|omega  |M  |^CHECK|^SUMMARY' "$f" | cut -c1-220
done
echo; echo "== real, mutated (the checks each mutation fires)"
for f in $(ls logs/real/*_mut_*.log | sort); do
  echo "-- $f"; grep -hE '^CHECK .* FAIL|^SUMMARY|NOT FIRED' "$f" | cut -c1-220
done
echo; echo "== compare: snapshot against own (C1, C2) and the polishes of the snapshot (D1, D2)"
for f in $(ls logs/compare/compare_1.[0-9]*_2*.log | sort); do
  echo "-- $f"; grep -hE '^snapshot|^own |^solve_bvp|tol 1e-10|^CHECK|^SUMMARY' "$f" | cut -c1-240
done
echo; echo "== compare, mutated (C1, C2 under bgq/bglam/qeps/lameps against the snapshot)"
for f in $(ls logs/compare/*_mut_*.log | sort); do
  echo "-- $f"; grep -hE '^mutated|^CHECK|^SUMMARY' "$f" | cut -c1-240
done
echo; echo "== gap table and graph (indep_star529_graph.py)"
$PY "$HERE/indep_star529_graph.py" --raw="$RAW" --svg="$RAW/graph/indep_star529_gap.svg" \
  --commit="$(cut -c1-7 logs/code_commit.txt)"
echo "exit $?"
