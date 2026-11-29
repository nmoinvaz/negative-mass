#!/usr/bin/env bash
# Development queue 0 of issue #486: the D = 5 M 32 state (CLD's resampling of down_D5.0000 by setup(M=32), written to the extract's hp/data as for D = 6, 10 in #350)
# and its timing. Uses ghost_dd_pairs_lib.sh. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
job dev_state_D5_M32 0 $PY $DRV $S5_48 --M=32 --threads=2 --ell=1 --det=-0.3,0.4
