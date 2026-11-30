#!/usr/bin/env bash
# Runs of record 2 of issue #485 (README sections 5, 8): two queues, one process each.
#   A: the wide U0 counts (planted run, then plain) of the rebuilt D = 10 and D = 6 M 48 (route a) at kt = 60 (W3, W1)
#   B: the kt 36 counts of the rebuilt D = 10 / D = 6 (W2, W1), the location of D = 10 l = 1's extra zero (L1), the D = 4 chain (C1R, ZR, CR, K2), the M 32 counts at kt 60 (W4)
# Sources ghost_dd_m48_lib.sh. NEVER edit while it runs. usage: ghost_dd_m48_run2.sh A|B
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  A)  cnt2 m48_D10_R48a_kt60_l1 $R10_a 1 60 $P10A $P10B
      cnt2 m48_D6_R48a_kt60_l1  $R6_a  1 60 $P6A  $P6B
      cnt2 m48_D10_R48a_kt60_l2 $R10_a 2 60 $P10A $P10B
      cnt2 m48_D6_R48a_kt60_l2  $R6_a  2 60 $P6A  $P6B ;;
  B)  cnt2 m48_D10_R48a_kt36_l1 $R10_a 1 36 $P10A $P10B
      # L1: Delves-Lyness of the whole D = 10 l = 1 box at M 48 kt 36, planted pair -1.30 + 1.80 i (+2), then plain; N = 3 (#350), the two line zeros
      loc loc_D10_R48a_l1_plant m48loc_D10_R48a_l1 1 $R10_a 1 $B10 --expectN=5 --plantpair=-1.30+1.8j --lines=-0.9997960374704,-1.9935644961723
      loc loc_D10_R48a_l1 m48loc_D10_R48a_l1 1 $R10_a 1 $B10 --expectN=3 --lines=-0.9997960374704,-1.9935644961723
      # the D = 4 chain on the rebuilt M 48 (route a): mu_0 (predicted: misses §1.3 by -3.3e-8, exit 1), the four zeros, mu_0 and Delta at M 32 (K2)
      job mu0_D4_R48a 1 $PY $DRV $R4_a --threads=2 --ell=0 --qy --zero=-0.3751,-0.3551 --ref=-0.365120237200696
      pol pol_D4_R48a_l1_U $R4_a 1 $Z4U
      pol pol_D4_R48a_l1_B $R4_a 1 $Z4B
      pol pol_D4_R48a_l2   $R4_a 2 $Z42
      pol pol_D4_R48a_l2_line $R4_a 2 $Z4L
      job mu0_D4_M32 0 $PY $DRV $SD/D4_M32_from64/modecount_state_D4.0000_M32.npz --threads=2 --ell=0 --qy --zero=-0.3751,-0.3551
      cnt2 m48_D6_R48a_kt36_l1 $R6_a 1 36 $P6A $P6B
      cnt2 m48_D10_M32_kt60_l1 $N10_32 1 60 $P10A $P10B
      cnt2 m48_D6_M32_kt60_l1  $N6_32  1 60 $P6A  $P6B
      cnt2 m48_D10_M32_kt60_l2 $N10_32 2 60 $P10A $P10B
      cnt2 m48_D6_M32_kt60_l2  $N6_32  2 60 $P6A  $P6B
      cnt2 m48_D10_R48a_kt36_l2 $R10_a 2 36 $P10A $P10B
      cnt2 m48_D6_R48a_kt36_l2  $R6_a  2 36 $P6A  $P6B ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
