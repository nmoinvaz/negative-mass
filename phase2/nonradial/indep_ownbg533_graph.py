"""
Graph of #533: shift of the l = 2 zero when #501's polar solver reads #529's own star instead of the snapshot.

One row per background change, one marker per star. Reads the zeros written by indep_ownbg533.py zero --json
(data/zeros of the raw folder I533-rpi5) and #501's logs (I501-rpi5/logs/t10), writes the SVG and prints the same
numbers as a table. A thin line is the range registered in the README before the runs (rows 0 and 1 only).
Usage: python indep_ownbg533_graph.py [--raw=DIR] [--r501=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I533-rpi5"))
R501 = os.path.expanduser(opts.get("r501", "~/Source/negative-mass-raw/I501-rpi5/logs/t10"))
SVG = opts.get("svg", os.path.join(RAW, "graph", "indep_ownbg533_shift.svg"))
COMMIT = opts.get("commit", "unrecorded")
BAR = 1e-6          # A2
RES = re.compile(r"s = ([-+0-9.e]+) ([-+0-9.e]+)i")


def zero(name):
    d = json.load(open(os.path.join(RAW, "data", "zeros", name + ".json")))
    return complex(d["s_re"], d["s_im"])


def ref(name):
    for line in open(os.path.join(R501, name + ".log")):
        if line.startswith("RESULT"):
            m = RES.search(line)
            return complex(float(m.group(1)), float(m.group(2)))
    raise ValueError(name)


# star: (label, file tag of the task's (L, N), #501 log of the same (L, N))
STARS = {"1.30": ("alpha_0 = 1.30, (L, N) = (60, 541)", "z130_L60_N541", "G_L60_N541"),
         "1.10": ("alpha_0 = 1.10, (L, N) = (50, 451)", "z110_L50_N451", "H_L50_N451")}
# row label, then per marker: (star, file suffix, reference, shape, y offset in px)
ROWS = [
    ("own star vs #501 (A2)",
     [("1.30", "", "ref", "circle", -7), ("1.10", "", "ref", "circle", 7)]),
    ("#529's mesh radius vs own (T1)",
     [("1.30", "_stored", "own", "circle", -7), ("1.10", "_stored", "own", "circle", 7)]),
    ("raw 16000-cell profile vs own (D)",
     [("1.30", "_raw16000", "own", "circle", -7), ("1.10", "_raw16000", "own", "circle", 7)]),
    ("1.10 tail: flat, nolog vs yukawa (T1)",
     [("1.10", "_stored_flat", "stored", "square", 0), ("1.10", "_stored_nolog", "stored", "triangle", 14)]),
    ("qeps star vs #501 (A2 passes)",
     [("1.30", "_qeps", "ref", "circle", -7), ("1.10", "_qeps", "ref", "circle", 7)]),
    ("lameps star vs #501 (A2 fires)",
     [("1.30", "_lameps", "ref", "circle", -7), ("1.10", "_lameps", "ref", "circle", 7)]),
]
# ranges stated in the README before the runs, per star
REGISTERED = {0: {"1.30": (2e-10, 2e-8), "1.10": (5e-10, 5e-8)},
              1: {"1.30": (1e-8, 1e-5), "1.10": (1e-8, 1e-6)}}

pts = []   # (row, star, |shift|, shape, dy, description)
for r, (label, markers) in enumerate(ROWS):
    for star, suffix, versus, shape, dy in markers:
        _, tag, logname = STARS[star]
        name = "z110_L50_N451" + suffix if suffix.startswith("_stored_") else tag + suffix
        base = {"ref": lambda: ref(logname), "own": lambda: zero(tag),
                "stored": lambda: zero("z110_L50_N451_stored")}[versus]()
        pts.append((r, star, abs(zero(name) - base), shape, dy, f"{label}, {suffix or 'own'}"))

W, X0, Y0, PW, PH = 830, 330, 78, 400, 330
NROW = len(ROWS)
svg = Svg(W)
caption(svg, 16, 22, "shift of the l = 2 zero when #501 reads #529's own star",
        "|s - s_reference| at one (L, N); square: flat tail, triangle: nolog tail; "
        "*smaller is better in the top three rows only")
# whitespace tick labels reserve the width the row labels need, so the y title clears them
xmap, ymap = axes(svg, X0, Y0, PW, PH, (1e-10, 1e-5, "log"), (0, NROW), "|s - s_reference| (units of s)",
                  "background change", xfmt=lambda v: f"{v:.0e}" if f"{v:.0e}".startswith("1e") else "", yfmt=lambda v: " " * 36)


def row_y(r):
    return ymap(NROW - r - 0.5)


svg.line(xmap(BAR), Y0, xmap(BAR), Y0 + PH, INK_SOFT, 1.5)
svg.text(xmap(BAR) - 5, Y0 + 14, "A2 bar 1e-6", size=11, fill=INK_SOFT, anchor="end")
for r, (label, _) in enumerate(ROWS):
    svg.text(X0 - 10, row_y(r) + 4, label, size=11, fill=INK, anchor="end")
colors = {"1.30": SERIES[0], "1.10": SERIES[1]}
for r, star, v, shape, dy, desc in pts:
    py = row_y(r) + dy
    if r in REGISTERED and shape == "circle":
        lo, hi = REGISTERED[r][star]
        svg.add(f'<line x1="{xmap(lo):.1f}" y1="{py:.1f}" x2="{xmap(hi):.1f}" y2="{py:.1f}" stroke="{colors[star]}" '
                f'stroke-width="2" stroke-opacity="0.45"/>')
    marker(svg, shape, xmap(v), py, colors[star], f"{STARS[star][0]}: {desc}: {v:.3e}")
t1 = next(p for p in pts if p[0] == 1 and p[1] == "1.10")
callout(svg, xmap(t1[2]), row_y(1) + t1[4], "below the registered range", dx=-14, dy=26)
lam = next(p for p in pts if p[0] == 5 and p[1] == "1.30")
callout(svg, xmap(lam[2]), row_y(5) + lam[4], f"{lam[2]:.1e}", dx=-20, dy=-26)
better_hint(svg, X0, Y0, PW, PH, where="axis", label="smaller*", reverse=True)
legend(svg, X0 + PW, Y0 - 12, [("1.30", SERIES[0]), ("1.10", SERIES[1])])
svg.text(X0, Y0 - 12, "thin line: registered range", size=11, fill=INK)
H = footnote(svg, [f"indep_ownbg533.py {COMMIT}", "#501 logs I501-rpi5/logs/t10", "#529 star solver"],
             host_specs(), [], Y0 + PH + 44, repo_url="https://github.com/nmoinvaz/negative-mass")
os.makedirs(os.path.dirname(SVG), exist_ok=True)
open(SVG, "w").write(svg.finish(H))

print(f"{'row':>3} {'star':>5} {'|shift|':>10}  what")
for r, star, v, shape, dy, desc in pts:
    print(f"{r:3d} {star:>5} {v:10.3e}  {desc}")
print(f"svg {SVG}")
