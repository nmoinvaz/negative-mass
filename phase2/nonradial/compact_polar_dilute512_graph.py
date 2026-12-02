"""
Graph of #512: Re s and Im s of the growing l = 2 polar zero s1 of the compact phantom star from alpha_0 = 1.10 down to 1.0575, where the track was lost at 1.055,
with #505's stars from 1.10 to 1.20 for reference and the dilute star of #5 (alpha_c = 1.0095759485) marked. Also prints straight-line and quadratic extrapolations of the
last stars to the dilute star (extrapolations only, not results) and the loss-box counts when their logs exist.

Reads the track of the raw folder I512-rpi5 (compact_polar_dilute512.py track), writes compact_polar_dilute512.svg and prints the same numbers as a table.
Usage: python compact_polar_dilute512_graph.py [--raw=DIR] [--ref=I505.json,...] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I512-rpi5"))
REFS = [os.path.expanduser(f) for f in opts.get("ref", "~/Source/negative-mass-raw/I505-rpi5/runs/down2_s1.json,~/Source/negative-mass-raw/I505-rpi5/runs/down_s1.json").split(",")]
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_dilute512.svg"))
COMMIT = opts.get("commit", "unrecorded")
ALPHA_DILUTE = 1.0095759485
XMAX_REF = 1.20                     # #505's stars above this are not drawn
BOX_MIN_RE = 1e-5                   # below this a box count does not resolve the sign of Re s (#366, #502)

tr = json.load(open(f"{RAW}/runs/down_s1.json"))
mine = sorted((s for s in tr["stars"] if s.get("ok")), key=lambda s: s["alpha"])
have = {round(s["alpha"], 4) for s in mine}
ref = {}
for f in REFS:
    if os.path.exists(f):
        for s in json.load(open(f))["stars"]:
            if s.get("ok") and round(s["alpha"], 4) not in have and s["alpha"] <= XMAX_REF:
                ref[round(s["alpha"], 4)] = s
ref = sorted(ref.values(), key=lambda s: s["alpha"])

print("| alpha_0 | track | Re s | Im s | class | spread over 8 | move | evals |")
print("|---|---|---|---|---|---|---|---|")
rows = [(s["alpha"], "I512", s) for s in mine] + [(s["alpha"], "I505", s) for s in ref]
for al, nm, s in sorted(rows, key=lambda r: r[0]):
    sp = f"{s['spread']:.1e}" if s.get("spread") is not None else "-"
    mv = "start" if s.get("start") else f"{s.get('move', 0):.2e}"
    print(f"| {al:.4f} | {nm} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {s.get('class', '-')} | {sp} | {mv} | {s.get('nD', '-')} |")
print(f"down_s1: reached {tr.get('reached')}, lost at {tr.get('lost_at')}, given up at {tr.get('given_up_at')} ({tr.get('reason')}), bracket {tr.get('bracket')}")


def polyfit(xs, ys, deg):
    """least squares by the normal equations on centered x (stdlib only); returns the coefficients c0..cdeg of sum c_k (x - xm)^k and xm"""
    xm = sum(xs) / len(xs)
    n = deg + 1
    A = [[sum((x - xm) ** (i + j) for x in xs) for j in range(n)] + [sum(y * (x - xm) ** i for x, y in zip(xs, ys))] for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]
        for r in range(n):
            if r != i:
                f = A[r][i] / A[i][i]
                A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    return [A[i][n] / A[i][i] for i in range(n)], xm


print("\nExtrapolation of the last stars of this track to the dilute star (a line or a quadratic through the lowest stars; the spread over the choices is the only error bar; not a result):")
low = sorted(mine, key=lambda s: s["alpha"])
EX = {}
for what, name in ((0, "Re s"), (1, "Im s")):
    vals = []
    for n_last, deg in ((5, 1), (10, 1), (5, 2), (10, 2)):
        pts = low[:n_last]
        c, xm = polyfit([p["alpha"] for p in pts], [p["s"][what] for p in pts], deg)
        v = sum(ck * (ALPHA_DILUTE - xm) ** k for k, ck in enumerate(c))
        vals.append((n_last, deg, v))
    EX[name] = vals
    print(f"  {name} at alpha_0 = {ALPHA_DILUTE:.10f}:" + "".join(f" {v:+.4e} (lowest {n}, degree {d})" for n, d, v in vals) + f"; spread {min(v for *_, v in vals):+.3e} .. {max(v for *_, v in vals):+.3e}")

lb = {}
for tag, name in (("a1.0575", "lb_a1.0575"), ("a1.0550", "lb_a1.0550"), ("a1.0525", "lb_a1.0525"), ("a1.0550 ln1", "ln1_a1.0550"), ("a1.0550 ln2", "ln2_a1.0550")):
    lf = f"{RAW}/logs/{name}.log"
    if os.path.exists(lf):
        w = re.findall(r"winding = ([+-][0-9.]+)", open(lf).read())
        if w:
            lb[tag] = float(w[-1])
if lb:
    print("\nLoss boxes (wide upper box Re [-5e-4, 1.5e-3], Im [0.065, 0.125]; ln1 Re [-3e-4, 7e-4] Im [0.085, 0.095]; ln2 Re [-1e-4, 5e-4] Im [0.0885, 0.091]): "
          + ", ".join(f"{k} count {v:+.4f}" for k, v in lb.items()))

allal = [r[0] for r in rows] + [ALPHA_DILUTE]
span = max(allal) - min(allal) or 0.01
XLO, XHI = min(allal) - 0.04 * span, max(allal) + 0.04 * span


def machine():
    """host_specs() reads only x86 'model name' lines and returns '' on this aarch64 board"""
    spec = host_specs()
    if spec:
        return spec
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return ""


def scale(vmax):
    """power of ten that puts the largest |value| in [1, 10)"""
    return 0 if vmax == 0 else math.floor(math.log10(vmax))


svg = Svg(780)
svg.text(16, 26, "Re s and Im s of the growing l = 2 zero s1, alpha_0 from 1.20 down to 1.0575", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact phantom star toward the dilute star of #5 (#512)",
              "Secant continuation of #6's D(s) with a linear-extrapolation start. Gray: #505's stars. The track is lost at 1.055.")
x0p, w, h, gap = 96, 560, 140, 64
y = top + 6
for what, title, sub in [(0, "Re s of s1", "Dashed horizontal: Re s = 0. Dotted vertical: the dilute star, alpha_c = 1.0096. Circle: growing at all 8 variants."),
                         (1, "Im s of s1", "The oscillation frequency of the mode. Im s grows as alpha_0 falls.")]:
    vals = [s["s"][what] for _, _, s in rows]
    vmax = max(abs(v) for v in vals) or 1.0
    e = scale(vmax)
    lo, hi = min(min(vals), 0.0 if what == 0 else min(vals)) / 10 ** e, max(max(vals), 0.0) / 10 ** e
    pad = 0.12 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    t = caption(svg, 16, y, title, sub)
    ylabel = ("Re s" if what == 0 else "Im s") + (f" (x1e{e})" if e else "")
    xm, ym = axes(svg, x0p, t - 14, w, h, (XLO, XHI), (lo, hi), "alpha_0", ylabel, xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    py = t - 14
    if what == 0:
        svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    svg.add(f'<line x1="{xm(ALPHA_DILUTE):.1f}" y1="{py}" x2="{xm(ALPHA_DILUTE):.1f}" y2="{py + h}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 4"/>')
    for nm, acc, col in (("I505", ref, SERIES[-1]), ("I512", mine, SERIES[0])):
        pts = [(xm(s["alpha"]), ym(s["s"][what] / 10 ** e)) for s in acc]
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            svg.line(xa, ya, xb, yb, col, 2)
        for s, (px, pyy) in zip(acc, pts):
            tip = (f"{nm} alpha_0 {s['alpha']:.4f}: s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, "
                   f"spread {s.get('spread') if s.get('spread') is not None else '-'}")
            marker(svg, "triangle-down" if s.get("class") == "decaying" else "circle", px, pyy, col, tip)
    if what == 0:
        svg.text(xm(ALPHA_DILUTE) + 6, py + 12, "dilute star", size=11, fill=INK)
        last = mine[0]
        callout(svg, xm(last["alpha"]), ym(last["s"][0] / 10 ** e), f"lost at {tr.get('lost_at'):.3f} (nonconv)", dx=60, dy=-50)
        better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap + 10
legend(svg, x0p + w, y - 8, [("#512 down_s1", SERIES[0]), ("#505 down, down2", SERIES[-1])])

warn = [f"down_s1 lost at {tr.get('lost_at'):.4f}: no bracket of Re s = 0 and the dilute star is not reached", "numerical evidence, one determinant D (#6's polar_solver)"]
if any(abs(s["s"][0]) < BOX_MIN_RE for _, _, s in rows):
    warn.append("|Re s| < 1e-5 at some star: not resolved by a box count")
height = footnote(svg, [f"compact_polar_dilute512.py {COMMIT}", "#6 compact_polar.py, #366 compact_polar_zero366.py, #505 compact_polar_onset505.py", "raw I512-rpi5"],
                  machine() + ", one thread, nice 10", warn, y + 14, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
