#!/bin/bash
# #557 runs of record.  Two lanes (at most 2 processes), nice 10, one BLAS thread each.  Usage: energy557_launch.sh LANE   (A: toy, real; B: gate)
RAW=${I557_RAW:-$HOME/Source/negative-mass-raw/I557-rpi5}
PY=$HOME/Source/negative-mass-venv314/bin/python
D=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 I557_RAW=$RAW
mkdir -p "$RAW"/{toy,gate,real,logs}
run() {  # name outprefix cmd...
  local name=$1; shift
  { echo "# $(date -u +%FT%TZ) $*"; "$@"; echo "# exit $?"; } > "$RAW/logs/$name.log" 2>&1
  tail -1 "$RAW/logs/$name.log" | sed "s/^/$name /" >> "$RAW/logs/exit_codes.txt"
}
case $1 in
A)
  for m in none drop_cross inL noBW; do
    mm=; [ $m != none ] && mm=--mutate=$m
    run toy_$m nice -n 10 $PY $D/energy557_plant.py $mm --out=$RAW/toy/toy_$m.json --cache=$RAW/toy
  done
  IDS=$($PY -c "import sys; sys.path.insert(0,'$D'); import ellscale556_lib as E; print(' '.join(E.MODE))")
  KNOWN=$($PY -c "import sys; sys.path.insert(0,'$D'); import ellscale556_lib as E; print(' '.join(i for i,m in E.MODE.items() if m['ell'] in (2,3)))")
  mkdir -p $RAW/real/none
  for id in $IDS; do run real_$id nice -n 10 $PY $D/energy557_real.py --id=$id --out=$RAW/real/none/$id; done
  for m in swapab c2 noH0p noi csign; do mkdir -p $RAW/real/$m
    run real_130l3n1_$m nice -n 10 $PY $D/energy557_real.py --id=130l3n1 --mutate=$m --out=$RAW/real/$m/130l3n1; done
  for m in Ecut3 noBW drop_H0F; do mkdir -p $RAW/real/$m
    for id in $KNOWN; do run real_${id}_$m nice -n 10 $PY $D/energy557_real.py --id=$id --mutate=$m --out=$RAW/real/$m/$id; done; done
  run summary_none nice -n 10 $PY $D/energy557_summary.py --dir=$RAW/real/none --out=$RAW/real/summary_none
  for m in Ecut3 noBW drop_H0F; do run summary_$m nice -n 10 $PY $D/energy557_summary.py --dir=$RAW/real/$m --out=$RAW/real/summary_$m; done
  ;;
B)
  for z in 130l3n1 130l3n3 130l2n1; do run gate_$z nice -n 10 $PY $D/energy557_gate.py --zero=$z --out=$RAW/gate/gate_$z.json; done
  for m in drop_H0F swapFG noH0p; do run gate_130l3n1_$m nice -n 10 $PY $D/energy557_gate.py --zero=130l3n1 --mutate=$m --out=$RAW/gate/gate_130l3n1_$m.json; done
  for z in 130l3n3 130l2n1; do run gate_${z}_drop_H0F nice -n 10 $PY $D/energy557_gate.py --zero=$z --mutate=drop_H0F --out=$RAW/gate/gate_${z}_drop_H0F.json; done
  ;;
esac
touch "$RAW/logs/lane_$1.done"
