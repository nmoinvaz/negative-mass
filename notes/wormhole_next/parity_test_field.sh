#!/bin/bash
# Runs parity_test_field.py in every configuration of record and checks each run's failed criteria against the
# set declared in the raw folder's README (I35-mac) before the runs.
#
#   notes/wormhole_next/parity_test_field.sh RAWDIR [NAME ...]      (from the repository root)
#
# Output of each run goes to RAWDIR/NAME_runNN.log (stdout), .err (stderr) and .rc (exit code); NN is the next free
# number, nothing is overwritten. At most one process, nice 10. Exit 1 if any run's failed set differs from the
# declared one.
set -u
RAW=${1:?raw directory}
shift
PY=${PY:-$HOME/Source/negative-mass/.venv/bin/python}
SCRIPT=notes/wormhole_next/parity_test_field.py
export PYTHONDONTWRITEBYTECODE=1

# name | arguments | declared failed criteria ("none" when every criterion passes)
CONFIGS=(
  "run_o2|--order 2|none"
  "run_o3|--order 3 --quiet|none"
  "run_o4|--order 4 --quiet|none"
  "ctl_planted|--order 2 --quiet --planted|none"
  "ctl_dc|--order 2 --quiet --mutate=dc|C3,C5"
  "ctl_cubic34|--order 2 --quiet --mutate=cubic34|C5"
  "ctl_mux|--order 2 --quiet --mutate=mux|C1,C2,C3,C5"
  "ctl_taunox|--order 2 --quiet --mutate=taunox|C1,C2,C3,C4,C5"
)
bad=0
for cfg in "${CONFIGS[@]}"; do
  IFS='|' read -r name cargs want <<<"$cfg"
  if [ $# -gt 0 ] && [[ " $* " != *" $name "* ]]; then continue; fi
  n=1
  while [ -e "$RAW/${name}_run$(printf %02d "$n").log" ]; do n=$((n + 1)); done
  base="$RAW/${name}_run$(printf %02d "$n")"
  t0=$(date +%s)
  # shellcheck disable=SC2086
  nice -n 10 "$PY" "$SCRIPT" $cargs >"$base.log" 2>"$base.err"
  rc=$?
  echo "$rc" >"$base.rc"
  got=$(sed -n 's/^FAILED: //p' "$base.log" | tail -1)
  [ -z "$got" ] && got="no verdict line"
  if [ "$got" = "$want" ]; then verdict=as-declared; else verdict=DIFFERS; bad=1; fi
  printf '%-12s exit %s  %4s s  failed: %-18s declared: %-18s %s\n' "$name" "$rc" "$(($(date +%s) - t0))" "$got" \
    "$want" "$verdict"
done
exit $bad
