#!/bin/bash
# #547: every number of the note and the posts, from the logs of negative-mass-raw I547-rpi5.
# usage (from phase2/nonradial): ./indep_ell3_547_record.sh [RAW_ROOT] > indep_ell3_547_output.txt
# Exit 1 if a check fails on the real data, or a mutation, a planted expectation or the imports check does not behave.
RAW=${1:-$HOME/Source/negative-mass-raw}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
cd "$(dirname "$0")" || exit 2
bad=0
echo "# indep_ell3_547_record.sh $(git rev-parse --short=7 HEAD) raw $(git -C "$RAW" rev-parse --short=8 HEAD)"
echo "## record, real logs"
$PY indep_ell3_547_record.py --raw "$RAW" --stage all; rc=$?
echo "record exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
declare -A WANT=([k_shift]=K [k_ell]=K [k_qsign]=K [p_shift]=P [p_ell]=P [n_L40]=NK [n_noell]=NK [grid_drop]=GRID)
for m in k_shift k_ell k_qsign p_shift p_ell n_L40 n_noell grid_drop; do
  echo "## record --mutate $m, real logs"
  out=$($PY indep_ell3_547_record.py --raw "$RAW" --stage all --mutate $m); rc=$?
  echo "$out" | grep "^CHECK\|^SUMMARY"
  echo "record --mutate $m exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
  echo "$out" | grep -q "^CHECK ${WANT[$m]} FAIL" || { echo "record --mutate $m: CHECK ${WANT[$m]} FAIL missing"; bad=1; }
done
echo "## record against planted logs"
$PY indep_ell3_547_record_planted.py --raw="$RAW" --work="${TMPDIR:-/tmp}/i547_planted_$$"; rc=$?
echo "planted exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
echo "## check I: imports of the scripts run"
R="indep_ell3_544.py indep_ell3_544_record.py indep_ell3_547_grid.py indep_ell3_547_record.py indep_ell3_547_dev.py indep_ell3_547_graph.py"
$PY indep_ell3_544_imports.py $R; rc=$?
echo "imports exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
for n in polar_solver compact_polar_zero366; do
  $PY indep_ell3_544_imports.py --plant $n $R | grep "^FORBIDDEN\|^CHECK"; rc=${PIPESTATUS[0]}
  echo "imports --plant $n exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
done
echo "## graph table"
$PY indep_ell3_547_graph.py --raw="$RAW" --commit="$(git rev-parse --short=7 HEAD)"; rc=$?
echo "graph exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
exit $bad
