#!/usr/bin/env bash
# Development queue 3 of issue #486: how well the numerical determinant keeps the symmetry lambda -> conj(lambda) + 2 i omega: a zero z of #350's table and
# its image polished at M 32 and at M 64 (D = 5), and the offset of a line zero from the line. Never edit while it runs.
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_pairs_lib.sh"
# D = 5, l = 2: the wide B0 zero -1.250319846341 + 0.784632275012 i; l = 1: the line zero -1.0095223058198 + i omega
per dev_per_D5_M32_l2 dev_per_D5_M32_l2 $S5_32 2 -1.250319846341,0.784632275012
per dev_per_D5_M32_l1line dev_per_D5_M32_l1line $S5_32 1 -1.0095223058198,1.950268861
per dev_per_D5_M64_l2 dev_per_D5_M64_l2 $S5_64 2 -1.250319846341,0.784632275012
per dev_per_D5_M64_l1line dev_per_D5_M64_l1line $S5_64 1 -1.0095223058198,1.950268962
