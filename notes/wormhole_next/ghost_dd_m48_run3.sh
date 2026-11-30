#!/usr/bin/env bash
# Runs of record 3 of issue #485 (README section 8; declared in section 5a before this queue started): after run 2's finding that the Taylor segment plan, not the state,
# differs between the native and the rebuilt M 48 (dev_plan_*), queue C: the D = 4 chain (C1R, ZR, CR, K2), then the kt 60 count on the native state (plan A) at D = 10 l = 1,
# the kt 36 count on the route-b rebuild (another plan), the M 32 references at kt 60 and the kt 36 / kt 60 counts at D = 6 l = 1. Sources ghost_dd_m48_lib.sh. NEVER edit while it runs.
# usage: ghost_dd_m48_run3.sh C | D
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  C)  job mu0_D4_R48a 1 $PY $DRV $R4_a --threads=2 --ell=0 --qy --zero=-0.3751,-0.3551 --ref=-0.365120237200696
      pol pol_D4_R48a_l1_U $R4_a 1 $Z4U
      pol pol_D4_R48a_l1_B $R4_a 1 $Z4B
      pol pol_D4_R48a_l2   $R4_a 2 $Z42
      pol pol_D4_R48a_l2_line $R4_a 2 $Z4L
      job mu0_D4_M32 0 $PY $DRV $SD/D4_M32_from64/modecount_state_D4.0000_M32.npz --threads=2 --ell=0 --qy --zero=-0.3751,-0.3551
      cnt2 m48_D10_N48_kt60_l1 $N10_48 1 60 $P10A $P10B
      cnt2 m48_D10_R48b_kt36_l1 $R10_b 1 36 $P10A $P10B
      cnt2 m48_D10_M32_kt60_l1 $N10_32 1 60 $P10A $P10B
      cnt2 m48_D6_M32_kt60_l1  $N6_32  1 60 $P6A  $P6B
      cnt2 m48_D6_R48a_kt36_l1 $R6_a 1 36 $P6A $P6B
      cnt2 m48_D6_N48_kt60_l1  $N6_48  1 60 $P6A  $P6B ;;
  D)  cnt2 m48_D10_M32_kt60_l2 $N10_32 2 60 $P10A $P10B
      cnt2 m48_D6_M32_kt60_l2  $N6_32  2 60 $P6A  $P6B
      cnt2 m48_D10_N48_kt60_l2 $N10_48 2 60 $P10A $P10B
      cnt2 m48_D6_N48_kt60_l2  $N6_48  2 60 $P6A  $P6B ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
