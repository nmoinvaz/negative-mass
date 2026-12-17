#!/bin/bash
# Runs P1, P2 (as written), P2n, P2s and every mutation; writes one log per run and a table of exit codes.
# usage: bash pn_reaction12_checks.sh <outdir>   (from phase4/radiation; logs are kept in RAW I12-rpi5/checks)
set -u
OUT=${1:-pn_reaction12_checks}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$OUT"
TABLE="$OUT/exit_codes.txt"
: > "$TABLE"
run() {  # name, command...
  local name=$1; shift
  nice -n 10 "$@" > "$OUT/$name.txt" 2>&1
  printf '%-28s rc=%s\n' "$name" "$?" | tee -a "$TABLE"
}
run p1_base            $PY pn_reaction12.py --check=p1
for m in acc1pn acc25 acc35 cmq cmA35 drop_repair acc35_tiny; do
  run p1_$m            $PY pn_reaction12.py --check=p1 --mutate=$m
done
run p2_as_written      $PY pn_reaction12.py --check=p2
run p2n_base           $PY pn_reaction12.py --check=p2n
for m in acc1pn acc25 acc25v acc35b energy_v energy1pn resid_flux; do
  run p2n_$m           $PY pn_reaction12.py --check=p2n --mutate=$m
done
run p2s_base           $PY pn_reaction12_circ.py
for m in cmB25 cmB35 cmB1pn cmA2 cmP2 energy1pn energy2pn; do
  run p2s_$m           $PY pn_reaction12_circ.py --mutate=$m
done
run pt1_base           $PY pn_reaction12_run.py --check=pt1
for m in boost_nosim boost_galilean react_zero; do
  run pt1_$m           $PY pn_reaction12_run.py --check=pt1 --mutate=$m
done
run ctl_base           $PY pn_reaction12_run.py --check=ctl
run ctl_react_zero     $PY pn_reaction12_run.py --check=ctl --mutate=react_zero
run schott_base        $PY pn_reaction12_ctl_diag.py --check=schott
run schott_schott_coef $PY pn_reaction12_ctl_diag.py --check=schott --mutate=schott_coef
