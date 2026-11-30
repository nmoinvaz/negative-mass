#!/usr/bin/env bash
# Development queue 4 of issue #485: the planted control and its mutation (W1) on a layout that is not the rebuilt M 48: D = 6, l = 1, M 32 (4 at kt 36), the pair
# planted inside the wide U0 box (N + 2 = 6) and outside it (N = 4). Sources ghost_dd_m48_lib.sh. usage: ghost_dd_m48_dev4.sh Q4
HERE=$(cd "$(dirname "$0")" && pwd)
. "$HERE/ghost_dd_m48_lib.sh"
case $1 in
  Q4) cnt2 dev_w1_D6_M32_l1 $N6_32 1 36 $P6A $P6B
      job dev_w1_D6_M32_l1_plantout 0 $PY $DRV $N6_32 --threads=2 --ell=1 --count --boxes=U0 --data=$C --tag=dev_w1_D6_M32_l1 --plantu=$P6Ao --plantu=$P6Bo --aLL=-2.5 ;;
  *)  echo "unknown queue $1"; exit 2;;
esac
