#!/bin/bash
# #549: every number of the note and the posts, from the logs and data of negative-mass-raw I549-rpi5 (read only).
# usage (from phase2/nonradial): ./indep_ell3_549_record.sh [RAW_ROOT] > indep_ell3_549_output.txt
# Exit 1 if a control misbehaves (a mutation that does not fire, a planted control that fails, a script outside indep_ell3_549* changed).
# A FAIL of V at the rtol 1e-10 cell (VA) is a result, not an error.
RAW=${1:-$HOME/Source/negative-mass-raw}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
cd "$(dirname "$0")" || exit 2
bad=0
echo "# indep_ell3_549_record.sh $(git rev-parse --short=7 HEAD) raw $(git -C "$RAW" rev-parse --short=8 HEAD)"
echo "## record, real logs"
$PY indep_ell3_549_record.py --raw "$RAW"; rc=$?
echo "record exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
echo "## record --mutate exits (every mutation read as not fired: its checks must FAIL)"
out=$($PY indep_ell3_549_record.py --raw "$RAW" --mutate exits); rc=$?
echo "$out" | grep "^CHECK .* FAIL\|^SUMMARY"
echo "record --mutate exits exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
for c in C1 C2 R N1 "V mutation" "P mutation"; do
  echo "$out" | grep -q "^CHECK $c FAIL" || { echo "record --mutate exits: CHECK $c did not FAIL"; bad=1; }
done
echo "## scripts of other tasks unchanged"
ch=$(git diff --name-only origin/main...HEAD | grep -v "indep_ell3_549")
echo "changed files outside indep_ell3_549*: ${ch:-none} (want none)"; [ -z "$ch" ] || bad=1
echo "## graph table"
$PY indep_ell3_549_graph.py --data "$RAW/I549-rpi5/data" --out indep_ell3_549.svg; rc=$?
echo "graph exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
exit $bad
