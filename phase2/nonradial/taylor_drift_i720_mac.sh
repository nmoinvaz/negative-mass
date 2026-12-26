#!/bin/bash
# #720: the 24 realizations at (l, gamma) = (5, 1000) and (6, 1000), `base`, on this machine's Accelerate, one thread each.
# Run from phase2/nonradial of a checkout of wip/i720-floor-blas, with negative-mass-raw cloned beside the checkout:
#     bash taylor_drift_i720_mac.sh
# Environment: RAW (default ../../../negative-mass-raw), PY (default ~/Source/negative-mass/.venv/bin/python), P (processes, default 2).
# It writes RAW/I720-mac/{README.md, acc_l5/, acc_l6/, logs/}; a finished record is not rerun, so an interrupted run can be started again.
cd "$(dirname "$0")" || exit 1
RAW=$(cd "${RAW:-../../../negative-mass-raw}" && pwd) || exit 1
PY=${PY:-$HOME/Source/negative-mass/.venv/bin/python}
P=${P:-2}
O=$RAW/I720-mac
S=$RAW/I271-negative-mass-sprite2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$O/acc_l5" "$O/acc_l6" "$O/logs"
[ -x taylor_polar/target/release/taylor_polar ] || (cd taylor_polar && cargo build --release) > "$O/logs/cargo_build.log" 2>&1 || exit 1
SHA=$( (shasum -a 256 taylor_polar/target/release/taylor_polar 2>/dev/null || sha256sum taylor_polar/target/release/taylor_polar) | cut -d' ' -f1)
nice -n 10 "$PY" taylor_drift.py blas-info > "$O/blas_info.json" || exit 1
[ -f "$O/README.md" ] || cat > "$O/README.md" <<EOF
# I720-mac: the 24 realizations at (5, 1000) and (6, 1000), base, on Accelerate (floor-run, one thread each)

Machine: $(uname -n), $(uname -sm). Issue: https://github.com/nmoinvaz/negative-mass/issues/720.
Code: branch wip/i720-floor-blas, commit $(git rev-parse --short HEAD), script phase2/nonradial/taylor_drift_i720_mac.sh.
Crate binary taylor_polar sha256 $SHA. Inputs: I271-negative-mass-sprite2/{crate_star_steps.jsonl,crate_jtable_l5.jsonl,crate_jtable_l6.jsonl}.
Folders: acc_l5/ and acc_l6/ hold cplanes_l{l}_g1000_base.json, floor_l{l}_g1000_base_e0..23.jsonl and the sidecar floor_..._e<e>.blas.json of each;
logs/ the per-job logs; blas_info.json the BLAS this process loaded.
EOF
for l in 5 6; do
  [ -f "$O/acc_l$l/cplanes_l${l}_g1000_base.json" ] || nice -n 10 "$PY" taylor_drift.py floor-cplanes --out-dir="$O/acc_l$l" --l=$l --gamma=1000 --name=base > "$O/logs/cplanes_l$l.log" 2>&1 || exit 1
done
job() { # l e
  nice -n 10 "$PY" taylor_drift.py floor-run --out-dir="$O/acc_l$1" --steps="$S/crate_star_steps.jsonl" --jtable="$S/crate_jtable_l$1.jsonl" --l=$1 --gamma=1000 --name=base \
    --extra-chunks=$2 --max-seconds=1500 --record-blas > "$O/logs/floor_l$1_e$2.log" 2>&1
}
export -f job; export O S PY
for l in 5 6; do for e in $(seq 0 23); do echo "$l $e"; done; done | xargs -P "$P" -L 1 bash -c 'job $0 $1'
echo "done $(date -u +%FT%TZ)"
ls "$O/acc_l5"/floor_*e*.jsonl "$O/acc_l6"/floor_*e*.jsonl | wc -l
