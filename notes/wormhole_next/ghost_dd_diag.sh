#!/bin/bash
# Diagnostics run after the tier-1 queues (issue #350): where the D = 4 M 48 layout's mu_0 differs from section 1.3 by 3.3e-8 (C1 fails
# there), is it the layout (CLD's own (p, m) form shows the same) or the port. Same job conventions as ghost_dd.sh (own copy: that file
# is never edited while a queue runs).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
SRC=$(cd "$HERE/../../.." && pwd)
ARCH=${CLDARCH:-$SRC/negative-mass-i350-cld}
RAW=${RAW:-$SRC/negative-mass-raw/I350-mac}
PY=${PY:-$SRC/choptuik-large-d/.venv/bin/python}
DRV=$HERE/ghost_dd.py
export PYTHONDONTWRITEBYTECODE=1 RAYON_NUM_THREADS=2
L=$RAW/logs
done_() { [ -f "$L/$1.log" ] && tail -1 "$L/$1.log" | grep -qE "^== .* exit 0|^== .* exit 1 \(expected\)"; }
job() { local tag=$1; local expect=$2; shift 2; done_ "$tag" && return 0
        echo "== $tag $(date -u '+%Y-%m-%d %H:%M') UTC: $*" >> "$L/$tag.log"
        (cd "$ARCH/hp" && gtimeout 7200 nice -n 10 "$@" >> "$L/$tag.log" 2>&1)
        local rc=$?
        local note=""; [ "$rc" = "$expect" ] && [ "$expect" != 0 ] && note=" (expected)"
        echo "== $tag exit $rc$note $(date -u '+%Y-%m-%d %H:%M') UTC" >> "$L/$tag.log"; }
S4_48=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M48.npz
S4_80=$ARCH/hp/data/lowD_states/lowDn_D4.0000_M80.npz
case $1 in
  X)  # the (p, m) form of CLD at M 48 (no --ref: a diagnostic, not a criterion), then the (q, y) form at M 80
      job diag_mu0_D4_M48_pm 0 $PY $DRV $S4_48 --threads=2 --ell=0 --zero=-0.3751,-0.3551
      job diag_mu0_D4_M80_qy 0 $PY $DRV $S4_80 --threads=2 --ell=0 --qy --zero=-0.3751,-0.3551 ;;
  *) echo "unknown queue $1"; exit 2;;
esac
