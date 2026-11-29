#!/bin/bash
# Real runs of conical_params_review.py for #416, two chains of one process each, nice 10.
#   chain main : checks and my 980-pair table, comparison with the reference, the mutation controls,
#                then the R-breaks 6-10 on the full grid
#   chain R    : the R-breaks 1-5 on the full grid (tables only, nothing is read from the reference)
# Usage: conical_params_review_run.sh main|R   (run from any directory)
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="$HOME/Source/negative-mass/.venv/bin/python"
RAW="$HOME/Source/negative-mass-raw/I416-mac"
REF="$HOME/Source/negative-mass-raw/I180-rpi5/logs/eta_table.csv"
GRID="$RAW/grid_pairs.csv"
LOG="$RAW/logs"
TS="$(date +%Y%m%dT%H%M%S)"
S="$HERE/conical_params_review.py"

run() {  # run <name> args...: log to $LOG/<name>_$TS.log, exit code to .rc
  local name="$1"; shift
  nice -n 10 "$PY" -I "$S" "$@" > "$LOG/${name}_$TS.log" 2>&1
  echo $? > "$LOG/${name}_$TS.rc"
}

rbreak() {  # rbreak <mutation>: full table with the break, then (main chain only) its comparison
  run "table_$1" --mutate="$1" --only=table --table-only --grid=full --gridfile="$GRID" --logdir="$LOG"
}

case "$1" in
main)
  run main --grid=full --gridfile="$GRID" --logdir="$LOG"
  run compare --compare="$LOG/eta_review.csv" --ref="$REF" --gridfile="$GRID"
  run controls --controls --gridfile="$GRID"
  for m in R-half-v R-drop-i R-drop-ii R-drop-iii R-drop-iv R-drop-v; do rbreak "$m"; done
  echo "main chain finished" > "$LOG/chain_main_$TS.done"
  ;;
R)
  for m in R-half-i R-half-ii R-half-iii R-half-iv; do rbreak "$m"; done
  echo "R chain finished" > "$LOG/chain_R_$TS.done"
  ;;
esac
