#!/bin/bash
# Runs of record of issue #365, one queue per argument.  Run from this directory; raw output goes to the raw clone beside the
# checkout.  Each job is detached by the caller (nohup nice -n 10 ./ghost_indep_runs.sh <queue> &), at most two at a time.
#   controls   K1, K2, K2b and the l = 0 control (real zero against section 1.3) at D = 4 (kf 63), 5, 6, 10 (M 48, kf 47)
#   controls_u02  the same at D = 5, 6, 10 with the horizon start u0 = 0.2, K = 60 (README A6)
#   mutations  every mutation of the checks: each must exit 0 (fires)
set -u
PY=${PY:-$HOME/Source/negative-mass/.venv/bin/python}
RAW=${RAW:-$HOME/Source/negative-mass-raw/I365-mac}
L=$RAW/logs
mkdir -p "$L" "$RAW/zeros"

chk() {  # name, args...
  local name=$1; shift
  $PY -u ghost_indep_check.py "$@" --out "$L/$name.json" --evlog "$L/${name}_evals.jsonl" > "$L/$name.log" 2>&1
  echo "$name exit $?" >> "$L/exit_codes.txt"
}

case ${1:-} in
  controls)
    chk "ctl_D4_kf63" --check K1,K2,K2b,K4 --no-box --D 4 --kf 63
    for D in 5 6 10; do
      chk "ctl_D${D}_kf47" --check K1,K2,K2b,K4 --no-box --D $D --kf 47
    done ;;
  controls_u02)
    for D in 5 6 10; do
      chk "ctl_D${D}_kf47_u02" --check K1,K2,K2b,K4 --no-box --D $D --kf 47 --u0 0.2 --K 60
    done ;;
  mutations)
    chk mut_gap_D4 --check K1,K2b --D 4 --kf 63 --mutate gap
    chk mut_gap_D5 --check K1,K2b --D 5 --kf 47 --u0 0.2 --K 60 --mutate gap
    chk mut_noh_K2b --check K2b --D 4 --kf 63 --mutate noh
    chk mut_signT_K2b --check K2b --D 4 --kf 63 --mutate signT
    chk mut_omega  --check K1 --D 4 --mutate omega=1.000001
    chk mut_noh_K2 --check K2 --D 4 --kf 63 --mutate noh
    chk mut_signT_K2 --check K2 --D 4 --kf 63 --mutate signT
    chk mut_noh_K4 --check K4 --no-box --D 4 --kf 63 --mutate noh
    chk mut_signT_K4 --check K4 --no-box --D 4 --kf 63 --mutate signT
    chk mut_pf --check K4,K5 --D 4 --kf 63 --mutate pf=0.18 --preload "$L/chk_K1245_D4_kf63_evals.jsonl"
    chk mut_pshift --check K9 --kf 63 --mutate pshift=0.3 --preload "$L/chk_K69_kf63_evals.jsonl" ;;
  lscale_k6)   # no preload: the cache key of the first run (with a preload) did not include the mutation, so it tested nothing
    chk mut_lscale_K6_nopreload --check K6 --ells 1 --kf 63 --mutate lscale=1.01 ;;
  *) echo "usage: $0 controls|controls_u02|mutations|lscale_k6"; exit 2 ;;
esac
