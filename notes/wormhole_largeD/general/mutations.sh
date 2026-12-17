#!/bin/bash
# Each check of this directory that has a mutation: run it as is (must exit 0) and mutated (must exit 1).
#   PY=<python with numpy scipy sympy mpmath numba> bash mutations.sh > mutations.log
# A line "ok" means the exit code was the expected one. Exit 1 if any line is not ok. About 4 minutes on an rpi5.
PY=${PY:-python3}
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
bad=0
run() {  # label expected-rc command...
  local label=$1 want=$2; shift 2
  "$@" > /dev/null 2>&1; local rc=$?
  if [ "$rc" = "$want" ]; then s=ok; else s="NOT OK"; bad=1; fi
  printf '%-58s expected exit %s, got %s: %s\n' "$label" "$want" "$rc" "$s"
}
run "fit_largeD.py (wrong-slope control)" 0 $PY fit_largeD.py largeD_roots_a.csv largeD_roots_b.csv
run "fit_largeD.py --mutate=slope" 1 $PY fit_largeD.py largeD_roots_a.csv largeD_roots_b.csv --mutate=slope
M=charged_complex_D4_regen.csv; for D in 6 8 10 14 20; do M="$M charged_complex_D${D}_regen.csv"; done
run "charged_merge.py (control and planted limit)" 0 $PY charged_merge.py $M
run "charged_merge.py --mutate=nocontrol" 1 $PY charged_merge.py $M --mutate=nocontrol
run "charged_merge.py --mutate=plant" 1 $PY charged_merge.py $M --mutate=plant
for g in 0.0 0.5 1.0 3.0; do run "modes_general.py 4 $g 0 --ggs (GGS09a Table I)" 0 $PY modes_general.py 4 $g 0.0 --ggs; done
for g in 0.0 1.0; do run "modes_general.py 4 $g 0 --mutate=ggs" 1 $PY modes_general.py 4 $g 0.0 --mutate=ggs; done
run "check_results.py (quotes and numbers of RESULTS.md)" 0 $PY check_results.py
run "check_results.py --mutate=digit" 1 $PY check_results.py --mutate=digit
run "check_results.py --mutate=number" 1 $PY check_results.py --mutate=number
exit $bad
