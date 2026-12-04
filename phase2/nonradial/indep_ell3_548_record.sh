#!/bin/bash
# #548: every number of the note and the posts, from the logs of negative-mass-raw I547-rpi5 (read only) and I548-rpi5.
# usage (from phase2/nonradial): ./indep_ell3_548_record.sh [RAW_ROOT] > indep_ell3_548_output.txt
# Exit 1 if a check fails on the real data (it does: Z, SIGN_c04, X and XB_c04 are results), or a mutation, a planted expectation or the imports check does not behave.
RAW=${1:-$HOME/Source/negative-mass-raw}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
cd "$(dirname "$0")" || exit 2
bad=0
echo "# indep_ell3_548_record.sh $(git rev-parse --short=7 HEAD) raw $(git -C "$RAW" rev-parse --short=8 HEAD)"
echo "## record, real logs"
base=$($PY indep_ell3_548_record.py --raw "$RAW" --stage all); rc=$?
echo "$base"
echo "record exit $rc (1 on the real data: the failed checks of SUMMARY are results, none is a script error)"; [ $rc -eq 0 ] || bad=1
declare -A WANT=([grid_drop]=GRID [k_shift]=K [n_L40]=NK [n_noell]=NK [z_shift]=Z60_c03 [sign_neg]=SIGN_c03 [x_ell]=XK_lo [xp_shift]=XP_grow [xb_ell]=XB_c04 [xb_ell3]=XB_c03 [xbk_ell]=XBK_up [xbp_shift]=XBP_c04 [xbw_on]=XBW)
for m in grid_drop k_shift n_L40 n_noell z_shift sign_neg x_ell xp_shift xb_ell xb_ell3 xbk_ell xbp_shift xbw_on; do
  w=${WANT[$m]}
  echo "## record --mutate $m, real logs"
  out=$($PY indep_ell3_548_record.py --raw "$RAW" --stage all --mutate $m); rc=$?
  echo "$out" | grep "^CHECK $w \|^SUMMARY"
  was=$(echo "$base" | grep "^CHECK $w " | cut -d' ' -f3)
  echo "record --mutate $m exit $rc (want 1); CHECK $w unmutated: ${was:-missing}"
  [ $rc -eq 1 ] || bad=1
  echo "$out" | grep -q "^CHECK $w FAIL" || { echo "record --mutate $m: CHECK $w FAIL missing"; bad=1; }
done
echo "## record against planted logs"
$PY indep_ell3_548_record_planted.py --raw="$RAW" --work="${TMPDIR:-/tmp}/i548_planted_$$"; rc=$?
echo "planted exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
echo "## check I: imports of the scripts of steps 1 and 2"
R="indep_ell3_544.py indep_ell3_544_record.py indep_ell3_547_grid.py indep_ell3_547_record.py indep_ell3_548_jobs.py indep_ell3_548_record.py indep_ell3_548_graph.py indep_ell3_548_record_planted.py"
$PY indep_ell3_544_imports.py $R; rc=$?
echo "imports exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
for n in polar_solver compact_polar_zero366; do
  $PY indep_ell3_544_imports.py --plant $n $R | grep "^FORBIDDEN\|^CHECK"; rc=${PIPESTATUS[0]}
  echo "imports --plant $n exit $rc (want 1)"; [ $rc -eq 1 ] || bad=1
done
echo "## graph table"
$PY indep_ell3_548_graph.py --raw="$RAW" --commit="$(git rev-parse --short=7 HEAD)"; rc=$?
echo "graph exit $rc (want 0)"; [ $rc -eq 0 ] || bad=1
exit $bad
