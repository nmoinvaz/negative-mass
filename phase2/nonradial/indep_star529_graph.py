"""
Graph of #529: |snapshot - own| of omega and M along the compact phantom family, with the 1e-8 bar of C1 and C2.

Reads the own values (indep_star529_run.py --run=real, data/real_<alpha>.json of the raw folder I529-rpi5) and the snapshot
values (I6-mac/stars/snap/star_a<alpha>.npz: omega = p[0], M = y[2, -1]), writes the SVG and prints the same numbers as a
table. The official stars are 1.10 and 1.30 (pre-registered); 1.15, 1.20 and 1.25 are development stars (data/dev) drawn
with another marker.
Usage: python indep_star529_graph.py [--raw=DIR] [--snap=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I529-rpi5"))
SNAP = os.path.expanduser(opts.get("snap", "~/Source/negative-mass-raw/I6-mac/stars/snap"))
SVG = opts.get("svg", os.path.join(RAW, "graph", "indep_star529_gap.svg"))
COMMIT = opts.get("commit", "unrecorded")
BAR = 1e-8          # C1 and C2: absolute
OFFICIAL = (1.10, 1.30)
DEV = (1.15, 1.20, 1.25)


def load(alpha):
    """Own and snapshot omega, M at alpha, with the kind of star; None when no own result exists."""
    for kind, sub in (("official", "data"), ("dev", "data/dev")):
        p = os.path.join(RAW, sub, f"real_{alpha:.4f}.json")
        if os.path.exists(p) and (kind == "dev") == (alpha in DEV):
            own = json.load(open(p))
            s = np.load(os.path.join(SNAP, f"star_a{alpha:.4f}.npz"))
            wS, MS = float(s["p"][0]), float(s["y"][2, -1])
            return dict(alpha=alpha, kind=kind, w=own["omega"], M=own["M"], wS=wS, MS=MS,
                        dw=abs(wS - own["omega"]), dM=abs(MS - own["M"]))
    return None


rows = [r for r in (load(a) for a in sorted(OFFICIAL + DEV)) if r]
missing = [a for a in OFFICIAL + DEV if not any(r["alpha"] == a for r in rows)]
if not rows:
    sys.exit("no own results found under " + RAW)

W, H = 760, 0
X0, Y0, PW, PH = 92, 78, 590, 300
lo = 10 ** math.floor(math.log10(min(min(r["dw"], r["dM"]) for r in rows) / 3))
hi = 10 ** math.ceil(math.log10(max(max(r["dw"], r["dM"]) for r in rows) * 3))
hi = max(hi, 1e-7)
svg = Svg(W)
y = caption(svg, 16, 22, "snapshot minus own static star along the family",
            "|difference| of omega and M of the stored I6-mac star and the independent solve; bar 1e-8 (C1, C2); lower is better")
xmap, ymap = axes(svg, X0, Y0, PW, PH, (1.08, 1.32), (lo, hi, "log"),
                  "central amplitude alpha_0 (dimensionless)", "|snapshot - own| (omega and M units)",
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:.0e}")
svg.add(f'<line x1="{X0}" y1="{ymap(BAR):.1f}" x2="{X0 + PW}" y2="{ymap(BAR):.1f}" stroke="{INK_SOFT}" '
        f'stroke-width="1.5" stroke-dasharray="6 4"/>')
svg.text(X0 + 6, ymap(BAR) - 6, "bar 1e-8", size=11, fill=INK_SOFT)
for q, (key, name) in enumerate((("dw", "omega"), ("dM", "M"))):
    for r in rows:
        shape = "circle" if r["kind"] == "official" else "diamond"
        marker(svg, shape, xmap(r["alpha"]), ymap(r[key]), SERIES[q],
               f"{name} alpha_0 = {r['alpha']:.2f} ({r['kind']}): |snapshot - own| = {r[key]:.3e}")
for r in rows:
    if r["kind"] == "official" and r["dM"] > BAR:
        left = r["alpha"] > 1.2
        callout(svg, xmap(r["alpha"]), ymap(r["dM"]), f"M at {r['alpha']:.2f}: {r['dM']:.1e}",
                dx=-20 if left else 30, dy=26 if left else -30)
best = min((r for r in rows if r["kind"] == "official"), key=lambda r: r["dw"], default=None)
if best:
    callout(svg, xmap(best["alpha"]), ymap(best["dw"]), f"omega at {best['alpha']:.2f}: {best['dw']:.1e}",
            dx=-30 if best["alpha"] > 1.2 else 30, dy=32)
better_hint(svg, X0, Y0, PW, PH, where="right", label="smaller gap", reverse=True)
legend(svg, X0 + PW, Y0 - 12, [("omega", SERIES[0]), ("M", SERIES[1])])
svg.text(X0, Y0 - 12, "circle: official, diamond: development", size=11, fill=INK)
warns = ["1.15, 1.20, 1.25 are development stars, not pre-registered"]
if missing:
    warns.append("no own result yet for " + ", ".join(f"{a:.2f}" for a in missing))
H = footnote(svg, [f"indep_star529.py {COMMIT}", "snapshots I6-mac/stars/snap (solve_bvp tol 1e-8)"], host_specs(), warns,
             Y0 + PH + 48, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'alpha':>6} {'kind':>8} {'own omega':>16} {'snap omega':>16} {'|d omega|':>10} {'own M':>17} {'snap M':>17} "
      f"{'|d M|':>10} {'<= bar':>7}")
for r in rows:
    ok = "yes" if max(r["dw"], r["dM"]) <= BAR else ("omega" if r["dw"] <= BAR else "no")
    print(f"{r['alpha']:6.2f} {r['kind']:>8} {r['w']:16.12f} {r['wS']:16.12f} {r['dw']:10.3e} {r['M']:17.12f} "
          f"{r['MS']:17.12f} {r['dM']:10.3e} {ok:>7}")
print(f"svg {SVG}")
