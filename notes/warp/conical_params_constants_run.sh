#!/bin/bash
# Run of record for #418: the full check list and the controls, as two detached nice-10 processes.
# usage: bash conical_params_constants_run.sh <log directory>      (run from notes/warp)
set -u
LOG="$1"
TS=$(date +%Y%m%dT%H%M%S)
PY="$HOME/Source/negative-mass/.venv/bin/python"
mkdir -p "$LOG"
shasum -a 256 conical_params_constants.py > "$LOG/script_sha256_$TS.txt"
nohup bash -c "nice -n 10 '$PY' -I conical_params_constants.py > '$LOG/main_$TS.log' 2>&1; echo \$? > '$LOG/main_$TS.rc'" > /dev/null 2>&1 &
nohup bash -c "nice -n 10 '$PY' -I conical_params_constants.py --controls > '$LOG/controls_$TS.log' 2>&1; echo \$? > '$LOG/controls_$TS.rc'" > /dev/null 2>&1 &
echo "$TS"
