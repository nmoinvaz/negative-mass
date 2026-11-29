#!/usr/bin/env bash
# Development queue 5 of issue #486: the effect of a short Taylor order on a located zero (the mutation of H4, kt 60 against kt 36): D = 5, l = 2, M 32, the zero
# -1.250319846 + 0.7846 i polished at kt 36 (dev_per_D5_M32_l2), at kt 20 and at kt 60. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
per dev_per_D5_M32_l2_kt20 dev_per_D5_M32_l2_kt20 $S5_32 2 -1.250319846341,0.784632275012 --kt=20
per dev_per_D5_M32_l2_kt60 dev_per_D5_M32_l2_kt60 $S5_32 2 -1.250319846341,0.784632275012 --kt=60
