#!/bin/bash
# Prints every number quoted in indep_polar501.md from the logs of the raw folder (negative-mass-raw, I501-rpi5).
# usage: bash indep_polar501_record.sh <path to negative-mass-raw/I501-rpi5>  > indep_polar501_output.txt
# The evaluation scripts live in that folder (scripts/); their exit codes are printed (eval_t10_t1 exits 1: kappa not seen at L = 60).
RAW=${1:?usage: indep_polar501_record.sh <raw I501-rpi5 folder>}
PY=${PY:-python3}
cd "$RAW" || exit 2
echo "raw folder commit $(git rev-parse --short=8 HEAD)"
for s in eval_t10_grid eval_t10_t1 eval_h110; do
  echo; echo "== python3 scripts/$s.py logs/t10"
  $PY scripts/$s.py logs/t10; echo "exit $?"
done
echo; echo "== background ODE residuals (B1; bar 1e-5, controls >= 1e-3)"
for f in logs/background/t10_none.log logs/background/t10_bgq.log logs/background/t10_bglam.log \
         logs/background/s110_none.log logs/background/s110_bgq.log logs/background/s110_bglam.log; do
  echo "$f: $(grep -E 'residual \(' $f | cut -d: -f2)"
done
echo; echo "== noise tests (T2, T2b) and the float32-rounded runs"
for f in mini_L50_N441 mini_L50_N441_epsscale T10_L60_N541 H_L50_N451; do
  echo "-- logs/noise/$f.log"; grep -hE 'float32-rounded|PROJECTED|LINEARITY|noise test|^exit' logs/noise/$f.log | cut -c1-200
done
echo; echo "== T2c (2 BLAS threads vs 1) and T1b"
grep -h RESULT logs/t10/T2c_t10_2thr.log logs/t10/T2c_mini_2thr.log logs/t10/T1b_base_L40.log logs/t10/T1b_kappa_L40.log | cut -c1-200
echo; echo "== regression: G_L60_N541 (99f79e6) against R_L60_N541_37ccfaa"
$PY - <<'PYEOF'
import re
def s(p):
    m = [re.search(r's = (\S+) ([+-]\S+)i', l) for l in open(p) if l.startswith('RESULT')][-1]
    return complex(float(m.group(1)), float(m.group(2)))
a, b = s('logs/t10/G_L60_N541.log'), s('logs/t10/R_L60_N541_37ccfaa.log')
print(f"G {a:.12e}  R {b:.12e}  |diff| {abs(a - b):.2e}  (bar 1e-12)")
PYEOF
echo; echo "== T2b diagnostic, 1.10 (Addenda 4 and 4b)"
for f in H_L50_N451_scan_epsscale_dev H_L50_N451_scan H_L50_N451_mask_dev H_L50_N451_mask; do
  echo "-- logs/noise/$f.log"; grep -hE '^Q[0-9]|^ *1\.0e|^ *3\.4e|^exit|^logged' logs/noise/$f.log | cut -c1-200
done
