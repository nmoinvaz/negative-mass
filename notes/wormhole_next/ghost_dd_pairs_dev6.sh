#!/usr/bin/env bash
# Development queue 6 of issue #486: a shorter Taylor order for the mutation of H4 (kt 20 moved the D = 5 l = 2 zero by 1e-13, kt 60 by 0): the same zero at kt 12 and kt 8,
# M 32. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
per dev_per_D5_M32_l2_kt12 dev_per_D5_M32_l2_kt12 $S5_32 2 -1.250319846341,0.784632275012 --kt=12
per dev_per_D5_M32_l2_kt8 dev_per_D5_M32_l2_kt8 $S5_32 2 -1.250319846341,0.784632275012 --kt=8
