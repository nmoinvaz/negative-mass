"""
Graph of #535: distance of the planted mini zero from #6's as the star's outer radius R grows, for each outer tail.

Reads the zeros written by indep_ownbg533.py zero --json (data/stage1/rscan of the raw folder I535-rpi5; star built at
outer radius R, zero found at L = 50 so the analytic exterior continues the star), takes #6's zero from S6 in
indep_tail535.py, writes the SVG and prints the same numbers as a table. The two wrong forms (sign of M reversed, M term
without 1/k) are the mutations of C7.
Usage: python indep_tail535_graph.py [--raw=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, dodge_markers, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I535-rpi5"))
SVG = opts.get("svg", os.path.join(RAW, "graph", "indep_tail535_planted.svg"))
COMMIT = opts.get("commit", "unrecorded")
RADII = [30, 35, 40, 45, 50, 55, 60]
# tag of the zero file, legend label, color slot, shape; the mutated forms come last, the gray slot holds the least
# interesting series
FORMS = [("yukawa", "u = -k - 1/r", SERIES[0], "circle"),
         ("true1", "true tail, c1", SERIES[1], "square"),
         ("true2", "true tail, c1 and c2", SERIES[2], "diamond"),
         ("true1msign", "c1 with M reversed", SERIES[3], "triangle"),
         ("true1nok", "c1 M term without 1/k", SERIES[9], "cross")]
m = re.search(r"^S6 = complex\(([^,]+), ([^)]+)\)", open(os.path.join(HERE, "indep_tail535.py")).read(), re.M)
S6 = complex(float(m.group(1)), float(m.group(2)))


def zero(tag, r):
    d = json.load(open(os.path.join(RAW, "data", "stage1", "rscan", f"{tag}_R{r}.json")))
    return complex(d["s_re"], d["s_im"])


dist = {tag: {r: abs(zero(tag, r) - S6) for r in RADII} for tag, *_ in FORMS}

W, X0, Y0, PW, PH = 800, 92, 78, 610, 330
svg = Svg(W)
caption(svg, 16, 22, "planted mini zero against the star's outer radius",
        "|s - s6| for the zero at L = 50 of a star ended at R with each outer tail; s6 is #6's printed zero; "
        "*smaller is better")
xmap, ymap = axes(svg, X0, Y0, PW, PH, (28, 62), (1e-9, 1e-1, "log"), "star outer radius R (r units)",
                  "|s - s6| (units of s)", xfmt=lambda v: f"{v:.0f}",
                  yfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "")
pix = {i: {r: (xmap(r), ymap(dist[tag][r])) for r in RADII} for i, (tag, *_) in enumerate(FORMS)}
dodged = dodge_markers(pix)
for i, (tag, label, color, shape) in enumerate(FORMS):
    for r0, r1 in zip(RADII, RADII[1:]):
        (x0, y0), (x1, y1) = pix[i][r0], pix[i][r1]
        svg.line(x0, y0, x1, y1, color, 1.5)
    for r in RADII:
        x, y = dodged[i][r]
        marker(svg, shape, x, y, color, f"{label}, R = {r}: {dist[tag][r]:.3e}")
callout(svg, *pix[0][45], f"{dist['yukawa'][45]:.1e}", dx=26, dy=-8)
callout(svg, *pix[1][60], "#6 prints 6 digits (about 5e-9)", dx=-14, dy=-24)
better_hint(svg, X0, Y0, PW, PH, where="right", label="smaller*", reverse=True)
legend(svg, X0 + PW, Y0 - 12, [(label, color) for _, label, color, _ in FORMS[:3]])
legend(svg, X0 + PW, Y0 + PH + 52, [(label, color) for _, label, color, _ in FORMS[3:]])
H = footnote(svg, [f"indep_tail535.py and indep_ownbg533.py {COMMIT}", "#6 zero from S6 in indep_tail535.py"],
             host_specs() or "rpi5-ubuntu, Raspberry Pi 5, 4 cores", [], Y0 + PH + 76, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'R':>4} " + " ".join(f"{tag:>12}" for tag, *_ in FORMS))
for r in RADII:
    print(f"{r:4d} " + " ".join(f"{dist[tag][r]:12.3e}" for tag, *_ in FORMS))
print(f"svg {SVG}")
