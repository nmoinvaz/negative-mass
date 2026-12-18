#!/bin/bash
# runs the planted test once per mutation, one at a time, at low priority
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
for m in bias_est noise_x30 shift_plant no_shift bar_x001 perturb_w free_exponent; do
  nice -n 10 ~/Source/negative-mass-venv314/bin/python mu_inf2.py --stage=plants --mutate=$m > mut/plants_$m.log 2>&1
  echo "$m exit $?" >> mut/exits.txt
done
