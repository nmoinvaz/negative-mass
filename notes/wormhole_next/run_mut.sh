#!/bin/bash
# runs the planted test once per "round:mutation" argument, one at a time, at low priority
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
mkdir -p mut
for item in "$@"; do
  r=${item%%:*}; m=${item#*:}
  nice -n 10 ~/Source/negative-mass-venv314/bin/python mu_inf2.py --stage=plants --round=$r --mutate=$m > mut/plants_r${r}_$m.log 2>&1
  echo "round $r $m exit $?" >> mut/exits.txt
done
