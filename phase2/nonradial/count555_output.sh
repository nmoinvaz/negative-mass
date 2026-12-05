#!/bin/bash
# Regenerates count555_output.txt from the run files of I555-rpi5 (the numbers quoted in count555.md and in the issue comments).
R=${R:-$HOME/Source/negative-mass-raw/I555-rpi5}
cd "$(dirname "$0")" || exit 1
{
  echo "# count555_compare.py $R/runs"
  python3 count555_compare.py "$R/runs" --out="$R/runs/summary.json"
  echo
  echo "# planted and checks (exit codes in $R/runs/*.rc)"
  for f in "$R"/logs/planted*.log "$R"/logs/chk_*.log; do [ -e "$f" ] && { n=$(basename "$f" .log); echo "## $n  exit $(cat "$R/runs/$n.rc" 2>/dev/null)"; grep -E "^(PLANTED|CHECK|MUTATION)" "$f" | tail -14; }; done
} > count555_output.txt
