#!/usr/bin/env bash
# Development queue 6 of issue #485: the Taylor segment plan (ghost_dd_m48_plan.py). The rebuilt D = 10 M 48 equals the native state to 1e-21 but gave other determinants
# than #350's run (run 2, m48_D10_R48a_kt36_l1 against I350's cnt_D10_M48_U0wide_l1): its plan has other segments. Here: the plan's sensitivity to perturbations of the
# state's low parts, and the determinants with the two plans at two points, kt 36 and kt 60. Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev6.sh Q6
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
PLN=$HERE/ghost_dd_m48_plan.py
case $1 in
  Q6) job dev_plan_sens_D10 0 $PY $PLN $N10_48 --ell=1 --sens=0,1e-30,1e-26,1e-24,1e-22,1e-20
      job dev_plan_swap_D10_kt36 0 $PY $PLN $R10_a --ell=1 --swap=$N10_48 --kt=36 "--pts=0.2593,0.0;-2.5,1.7801860426916332"
      job dev_plan_swap_D10_kt60 0 $PY $PLN $R10_a --ell=1 --swap=$N10_48 --kt=60 "--pts=0.2593,0.0;-2.5,1.7801860426916332" ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
