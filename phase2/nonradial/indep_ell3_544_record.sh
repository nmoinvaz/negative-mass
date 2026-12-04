#!/bin/bash
# #544: every number of the note and the posts, from the logs of negative-mass-raw I544-rpi5.
# usage (from phase2/nonradial): ./indep_ell3_544_record.sh [RAW_ROOT] > indep_ell3_544_output.txt
# Exit 1 if a check fails on the real data, or a mutation or planted failure does not exit 1.
RAW=${1:-$HOME/Source/negative-mass-raw}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
cd "$(dirname "$0")" || exit 2
bad=0
echo "# indep_ell3_544_record.sh $(git rev-parse --short=7 HEAD) raw $(git -C "$RAW" rev-parse --short=8 HEAD)"
echo "## record, real logs"
$PY indep_ell3_544_record.py --raw "$RAW" --stage all; rc=$?
echo "record exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
for m in z_shift sign_neg m3_zero; do
  echo "## record --mutate $m, real logs"
  $PY indep_ell3_544_record.py --raw "$RAW" --stage C --mutate $m | grep "^CHECK\|^SUMMARY"; rc=${PIPESTATUS[0]}
  echo "record --mutate $m exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
done
echo "## record against planted logs"
$PY indep_ell3_544_record_planted.py --raw="$RAW" --work="${TMPDIR:-/tmp}/i544_planted_$$"; rc=$?
echo "planted exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
echo "## check I: imports of the scripts run"
$PY indep_ell3_544_imports.py; rc=$?
echo "imports exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
for n in polar_solver compact_polar_zero366; do
  $PY indep_ell3_544_imports.py --plant $n | grep "^FORBIDDEN\|^CHECK"; rc=${PIPESTATUS[0]}
  echo "imports --plant $n exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
done
echo "## graph table"
$PY indep_ell3_544_graph.py --raw="$RAW" --commit="$(git rev-parse --short=7 HEAD)" | grep -v "^ *\(lo\|up\) " ; rc=${PIPESTATUS[0]}
echo "graph exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
exit $bad
