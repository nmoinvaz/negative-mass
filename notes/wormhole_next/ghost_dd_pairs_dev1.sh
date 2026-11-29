#!/usr/bin/env bash
# Development queue 1 of issue #486: omega, Delta and the candidate poles of the six states (M 32 and M 64 at D = 5, 6, 10). Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
for spec in "D5_M32 $S5_32" "D6_M32 $S6_32" "D10_M32 $S10_32" "D5_M64 $S5_64" "D6_M64 $S6_64" "D10_M64 $S10_M64"; do
  set -- $spec; job dev_poles_$1 0 $PY $HERE/ghost_dd_pairs_poles.py $2
done
