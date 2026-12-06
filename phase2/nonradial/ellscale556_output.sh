#!/bin/bash
# Regenerates ellscale556_output.txt from the runs of negative-mass-raw I556-rpi5 (README there). Runs nothing heavy:
# the record reads runs/*.json and runs/*.rc, the fit prints the stored registration and law.
# Usage, from phase2/nonradial: [I556_RAW=DIR] bash ellscale556_output.sh > ellscale556_output.txt
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
$PY ellscale556_record.py
echo "record exit $?"
$PY ellscale556_table.py
for m in sigma_shift count_plus; do
  $PY ellscale556_record.py --mutate=$m | tail -n 1
  echo "record --mutate=$m exit ${PIPESTATUS[0]} (1 is the pass)"
done
