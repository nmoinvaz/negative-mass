#!/bin/bash
# Collects the numbers quoted in realaxis554.md from the runs of record in the raw folder. Run from this directory:
#   bash realaxis554_output.sh > realaxis554_output.txt
RAW=${RAW:-$HOME/Source/negative-mass-raw/I554-rpi5}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
echo "## PL (planted string models): unmutated, then each mutation's verdict (raw logs/pl_v2_*.log)"
grep -E "^PL1|^PL2 .* (ref=|want)|^PL (PASS|FAIL)" $RAW/logs/pl_v2_none.log
for m in conj rate2 noise branch window window3; do echo "$m: $(grep -E '^MUTATION' $RAW/logs/pl_v2_$m.log)"; done
echo; echo "## S-code checks (raw logs/check_*.log)"
grep -E "PASS|FAIL|exit" $RAW/logs/check_none.log | tail -12
for m in moncrief ell noreal outgoing bgshift kappa; do echo "$m: $(grep -E "^MUTATION" $RAW/logs/check_$m.log)"; done
echo; echo "## kappa against rfar (dev/kappa_relax.log: |S_kappa - S| at the c04 pole and 1e-4 above, rm 20)"; cat $RAW/dev/kappa_relax.log
echo; echo "## W (alpha_0 = 1.30)"
$PY realaxis554_summary.py W
echo; echo "## W star mutations on c04 (bar of W)"
for m in qsign omega kappa swap ell moncrief noreal outgoing bgshift; do echo "$m: $($PY realaxis554_summary.py W --mutate=$m | grep -E '^MUTATION')"; done
echo; echo "## T c03"
$PY realaxis554_summary.py T c03
echo; echo "## T upper zero"
$PY realaxis554_summary.py T up
