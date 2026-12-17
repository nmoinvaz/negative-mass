#!/bin/bash
# Compares the reruns of 2026-12-17 (in the raw repository, I28-rpi5/rerun and /csv) with the logs committed here,
# number by number (compare_logs.py), and lists each rerun's exit code and time.
#   RAW=/path/to/negative-mass-raw/I28-rpi5 bash rerun_compare.sh > rerun_compare.log
# --floor=1e-9: differences below 1e-9 between two numbers that small count as equal (they are the noise of the
# data: larger-end differences, held-out residuals). Times at the end of lines ("..., 31 s", "(19 s)", "489 s; PASS") are removed before the comparison.
RAW=${RAW:-$HOME/Source/negative-mass-raw/I28-rpi5}
PY=${PY:-python3}
T=$(mktemp -d)
norm() { grep -v '^exit' "$1" | sed -E 's/, [0-9]+ s$//; s/ *\([0-9.]+ s\)//; s/^[0-9]+ s; /; /'; }
cmp() {  # label new old [compare_logs options]
  local label=$1 new=$2 old=$3; shift 3
  norm "$new" > "$T/n"; norm "$old" > "$T/o"
  printf '%-34s %s\n' "$label" "$($PY compare_logs.py "$T/n" "$T/o" "$@" | tr '\n' ' ')"
}
cmpcsv() {  # label new.csv old.csv  (first N columns)
  local label=$1
  cut -d, -f1-"$4" "$2" > "$T/n"; cut -d, -f1-"$4" "$3" > "$T/o"
  printf '%-34s %s\n' "$label" "$($PY compare_logs.py "$T/n" "$T/o" | tr '\n' ' ')"
}
for g in 1 05 3; do cmp "ggs_g1_$g.log" "$RAW/rerun/ggs_g1_$g.out" ggs_g1_$g.log --skip=Frobenius; done
cmp verify.log "$RAW/rerun/verify.out" verify.log
cmpcsv largeD_roots_a.csv "$RAW/csv/largeD_roots_a.csv" largeD_roots_a.csv 3
cmpcsv largeD_roots_b.csv "$RAW/csv/largeD_roots_b.csv" largeD_roots_b.csv 3
cmp "fit_largeD.log (committed csv)" "$RAW/rerun/fit_largeD_g1.out" fit_largeD.log
cmp "fit_largeD.log (regenerated csv)" "$RAW/rerun/fit_g1_regen.out" fit_largeD.log --floor=1e-9
cmp fit_largeD_g05.log "$RAW/rerun/fit_g05_regen.out" fit_largeD_g05.log --floor=1e-9
cmp fit_largeD_g3.log "$RAW/rerun/fit_g3_regen.out" fit_largeD_g3.log --floor=1e-9
for D in 4 6 10; do for e in 0.05 0.1 0.2 0.3; do
  [ -f charged_scan_D${D}_e$e.log ] || continue
  cmp "charged_scan_D${D}_e$e.log" "$RAW/rerun/cs_D${D}_e$e.out" charged_scan_D${D}_e$e.log
  cmpcsv "charged_scan_D${D}_e$e.csv" "$RAW/csv/charged_scan_D${D}_e$e.csv" charged_scan_D${D}_e$e.csv 5
done; done
for D in 4 10; do cmp "charged_cloud_D$D.log" "$RAW/rerun/cloud_D$D.out" charged_cloud_D$D.log; done
for D in 8 10 12 16 20; do cmp "amp_check_D$D.log" "$RAW/rerun/amp_D$D.out" amp_check_D$D.log --floor=1e-9; done
for D in 8 10 12 16 20; do  # the root line alone: the rest of an amp_check log is dominated by noise-level residuals
  grep 'root amp' "$RAW/rerun/amp_D$D.out" | sed -E 's/, cos .*//' > "$T/n"; grep 'root amp' amp_check_D$D.log | sed -E 's/, cos .*//' > "$T/o"
  printf '%-34s %s\n' "amp_check_D$D.log (root amp line)" "$($PY compare_logs.py "$T/n" "$T/o" | tr '\n' ' ')"
done
cmp "largeD_g1_1.log (D 6 line)" "$RAW/rerun/lc_D6.out" largeD_g1_1.log
echo
echo "rerun exit codes and times (raw repository, rerun/*.out last line)"
for f in "$RAW"/rerun/*.out; do printf '%-24s %s\n' "$(basename "$f" .out)" "$(tail -1 "$f")"; done
rm -r "$T"
