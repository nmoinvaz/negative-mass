#!/bin/bash
# #550: every number of the note and the posts, from the logs and data of negative-mass-raw I550-rpi5 (read only).
# usage (from phase2/nonradial): ./indep_ell3_550_record.sh [RAW_ROOT] > indep_ell3_550_output.txt
# Exit 1 if a check fails or a mutation does not fire. Here VR B fails and the registered FL mutation is MISSED: both are results.
RAW=${1:-$HOME/Source/negative-mass-raw}
PY=${PY:-$HOME/Source/negative-mass-venv314/bin/python}
cd "$(dirname "$0")" || exit 2
echo "# indep_ell3_550_record.sh $(git rev-parse --short=7 HEAD) raw $(git -C "$RAW" rev-parse --short=8 HEAD)"
echo "## record, real logs"
$PY -I indep_ell3_550_record.py --raw "$RAW"; echo "record exit $? (VR B and the FL mutation row are reported failures)"
echo
echo "## evaluator mutations (each run is one full record on the mutated values; exit 1 = fires)"
for m in sign3 spread3 sign4 r1shift a4id vrshift; do
  out=$($PY -I indep_ell3_550_record.py --raw "$RAW" --mutate $m); rc=$?
  echo "$out" | grep '^MUTATION'; echo "  --mutate $m exit $rc (want 1)"
done
