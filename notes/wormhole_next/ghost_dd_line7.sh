#!/bin/bash
# Queue Y2 of issue #350: the mutation of the line scan's own premise (C9). The control line_D4_M64_l0_pm (CLD's (p, m) form, l = 0: one jump, the candidate pole -0.2277, no zero,
# exit 0) with the candidate list moved by +0.3 (`--poleshift=0.3`), on the control's evaluations (tag line_D4_M64_l0_pm: all grid points cached) with `--tol=1e-3` so that the
# Illinois refinement of the now unlisted jump costs few new evaluations. Expected (from the code): the real jump is refined as an invented zero near -0.2277 and the
# shifted candidate (+0.0723) has no jump in its step, so "poles without a jump" and exit 1. Never edit while it runs.
# usage: ghost_dd_line7.sh Y2
HERE=$(cd "$(dirname "$0")" && pwd)
. <(sed -n '/^set -u/,/^case \$1 in/p' "$HERE/ghost_dd.sh" | sed '$d')
case $1 in
  Y2) job line_D4_M64_l0_pm_poleshift 1 $PY $HERE/ghost_dd_line.py $S4_64 --ell=0 --data=$C --tag=line_D4_M64_l0_pm --lo=-0.5 --hi=0.2 --h=0.1 --poleshift=0.3 --tol=1e-3 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
