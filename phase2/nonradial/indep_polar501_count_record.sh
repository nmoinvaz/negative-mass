#!/bin/bash
# Prints every number quoted in indep_polar501_count.md from the logs of the raw folder (negative-mass-raw, I528-rpi5).
# usage: bash indep_polar501_count_record.sh <path to negative-mass-raw/I528-rpi5>  > indep_polar501_count_output.txt
# Exit codes of the checks are the ones the logs record ("exit N" lines); the mutations exit 1 by design.
RAW=${1:?usage: indep_polar501_count_record.sh <raw I528-rpi5 folder>}
PY=${PY:-python3}
cd "$RAW" || exit 2
echo "raw folder commit $(git rev-parse --short=8 HEAD), $(git status --porcelain . | wc -l) uncommitted paths in the folder"
sel(){ grep -hE '^(COUNT|TRACE|LUCHECK|FAIL|exit)' "$@" | cut -c1-240; }
echo; echo "== A. counter on synthetic planted zeros (logs/synth_r2)"
for f in logs/synth_r2/syn*_r2.log; do echo "-- $f"; sel $f; done
echo; echo "== B. counter on the planted mini boson star, l = 2 (logs/planted_r2)"
for f in logs/planted_r2/B*.log; do echo "-- $f"; sel $f; done
echo; echo "== B5. planted trace count (logs/dev/dev_mini_trace.log)"
sel logs/dev/dev_mini_trace.log
echo; echo "== C1, C2. phase counts at the real stars (logs/real)"
for f in logs/real/C1_*.log logs/real/C2_*.log; do echo "-- $f"; sel $f; done
echo; echo "== C3. #501's Newton zero at the same (L, N)"
for f in logs/real/C3_*.log; do echo "-- $f"; grep -hE '^(RESULT|exit)' $f | cut -c1-200; done
echo; echo "== C4. trace counts"
for f in logs/real/C4_*_trace.log; do echo "-- $f"; sel $f; done
echo; echo "== D1, D1b, D2. planted l = 3 (logs/ell3)"
for f in logs/ell3/D1_*.log logs/ell3/D1b_*.log logs/ell3/D2_*.log; do
  echo "-- $f"; grep -hE '^(NEWTON|exit)' $f | cut -c1-260
done
echo; echo "== D5, D5b. counter at l = 3 (logs/ell3)"
for f in logs/ell3/D5_*.log logs/ell3/D5b_*.log; do echo "-- $f"; sel $f; done
echo; echo "== D5c. qsign at l = 3"
grep -hE '^(NEWTON|exit)' logs/ell3/D5c_qsign_L50_N441.log | cut -c1-260
echo; echo "== D6a, D6b, D6c, D7. tables (python3 scripts/table_d6.py)"
$PY scripts/table_d6.py; echo "exit $?"
echo; echo "== D8. conditioning (logs/ell3/D8_cond.log)"
grep -h '^D8' logs/ell3/D8_cond.log | sort -t '=' -k2,2n | cut -c1-220
