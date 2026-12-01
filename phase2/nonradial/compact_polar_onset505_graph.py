"""
Graph of #505: Re s and Im s of the growing l = 2 polar zero s1 of the compact phantom star along the family, from the down track (1.25 to 1.165, lost at
1.1625), its predictor-start continuation down2 (1.165 to 1.10), the up track U1 (1.30 to 1.51) and the up track U2 (given up at 1.56), with #502's stars
1.26 ... 1.29 for reference. Also prints the straight-line and quadratic extrapolations of the top of the range to Re s = 0 and Im s = 0 (extrapolations only).

Reads the track files of the raw folder I505-rpi5 (compact_polar_onset505.py track), writes compact_polar_onset505.svg and prints the same numbers as a table.
Usage: python compact_polar_onset505_graph.py [--raw=DIR] [--tracks=A.json,B.json] [--ref=I502.json] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I505-rpi5"))
REF = os.path.expanduser(opts.get("ref", "~/Source/negative-mass-raw/I502-rpi5/runs/fine_s1.json"))
NAMES = ["down_s1", "down2_s1", "up1_s1", "up2_s1"]
TRACKS = opts.get("tracks", ",".join(f"{RAW}/runs/{n}.json" for n in NAMES)).split(",")
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_onset505.svg"))
COMMIT = opts.get("commit", "unrecorded")
BOX_MIN_RE = 1e-5     # below this a box count does not resolve the sign of Re s (#366, #502)

tracks = []
for f in TRACKS:
    if os.path.exists(f):
        tr = json.load(open(f))
        tr["name"] = os.path.basename(f)[:-5]
        tracks.append(tr)
ref = [s for s in json.load(open(REF))["stars"] if s.get("ok")] if os.path.exists(REF) else []


def accepted(tr):
    return sorted((s for s in tr["stars"] if s.get("ok")), key=lambda s: s["alpha"])


mine = {round(s["alpha"], 4) for tr in tracks for s in accepted(tr)}
refs = sorted((s for s in ref if round(s["alpha"], 4) not in mine), key=lambda s: s["alpha"])

print("| alpha_0 | track | Re s | Im s | class | spread over 8 | move | evals |")
print("|---|---|---|---|---|---|---|---|")
rows, seen = [], set()
for tr in tracks:
    for s in accepted(tr):
        if s.get("start") and round(s["alpha"], 4) in seen:       # a continuation's start star is the previous track's last accepted star
            continue
        seen.add(round(s["alpha"], 4))
        rows.append((s["alpha"], tr["name"], s))
rows += [(s["alpha"], "I502", s) for s in refs]
for al, nm, s in sorted(rows, key=lambda r: r[0]):
    sp = f"{s['spread']:.1e}" if s.get("spread") is not None else "-"
    mv = "start" if s.get("start") else f"{s.get('move', 0):.2e}"
    print(f"| {al:.4f} | {nm} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {s.get('class', '-')} | {sp} | {mv} | {s.get('nD', '-')} |")
for tr in tracks:
    print(f"{tr['name']}: reached {tr.get('reached')}, lost at {tr.get('lost_at')}, given up at {tr.get('given_up_at')} ({tr.get('reason')}), bracket {tr.get('bracket')}")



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


def zero_above(c, xm, x_from):
    """first zero of sum c_k (x - xm)^k above x_from, by a scan and bisection up to x_from + 2"""
    f = lambda x: sum(ck * (x - xm) ** k for k, ck in enumerate(c))
    a, fa = x_from, f(x_from)
    for i in range(1, 4001):
        b = x_from + i * 0.0005
        fb = f(b)
        if fa * fb <= 0:
            for _ in range(60):
                m = 0.5 * (a + b)
                if f(a) * f(m) <= 0:
                    b = m
                else:
                    a = m
            return 0.5 * (a + b)
        a, fa = b, fb
    return None


print("\nExtrapolation of the top of the range (a straight line or a quadratic through the highest stars of U1; the spread over the choices is the only error bar; not a result):")
top_rows = sorted(((al, s) for al, nm, s in rows if nm == "up1_s1" or s.get("start") and al >= 1.30), key=lambda r: r[0])
for what, name in ((0, "Re s"), (1, "Im s")):
    out = []
    for n_last, deg in ((5, 1), (10, 1), (10, 2), (21, 2)):
        pts = top_rows[-n_last:]
        c, xm = polyfit([p[0] for p in pts], [p[1]["s"][what] for p in pts], deg)
        z = zero_above(c, xm, top_rows[-1][0])
        out.append((n_last, deg, z))
    zs = [z for _, _, z in out if z is not None]
    print(f"  {name} = 0 at alpha_0 =" + "".join(f" {z:.3f} (last {n}, degree {d})" if z is not None else f" none above (last {n}, degree {d})" for n, d, z in out)
          + (f"; spread {min(zs):.3f} .. {max(zs):.3f}" if zs else ""))

allal = [r[0] for r in rows]
if not allal:
    sys.exit("no accepted star in any track")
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
svg.text(16, 26, "Re s and Im s of the growing l = 2 zero s1 along the compact phantom family", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact phantom star, alpha_0 from the lowest to the highest star reached (#505)",
              "Secant continuation of #6's D(s), a step is halved if it moves the root 10x more than the last. Gray: #502's stars.")
x0p, w, h, gap = 96, 560, 140, 64
colors = {"down_s1": SERIES[0], "down2_s1": SERIES[2], "up1_s1": SERIES[1], "up2_s1": SERIES[3], "I502": SERIES[-1]}
y = top + 6
panel_geom = {}
for idx, (what, title, sub) in enumerate([
        (0, "Re s of s1", "Dashed: Re s = 0. Circle: growing at all 8 variants (triangle: decaying). Shading marks a bracketing pair, if one exists."),
        (1, "Im s of s1", "The oscillation frequency of the mode.")]):
    series = [(r[0], r[1], r[2]) for r in rows]
    vals = [s["s"][what] for _, _, s in series]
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
    groups = [(tr["name"], accepted(tr)) for tr in tracks] + [("I502", refs)]
    for nm, acc in groups:
        col = colors.get(nm, SERIES[3])
        pts = [(xm(s["alpha"]), ym(s["s"][what] / 10 ** e)) for s in acc]
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            svg.line(xa, ya, xb, yb, col, 2)
        for s, (px, pyy) in zip(acc, pts):
            tip = (f"{nm} alpha_0 {s['alpha']:.4f}: s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, "
                   f"spread {s.get('spread') if s.get('spread') is not None else '-'}")
            marker(svg, "triangle-down" if s.get("class") == "decaying" else "circle", px, pyy, col, tip)
    if what == 0:
        for tr in tracks:
            br = tr.get("bracket")
            if br:
                xa, xb = xm(br[0]), xm(br[1])
                svg.add(f'<rect x="{xa:.1f}" y="{py}" width="{xb - xa:.1f}" height="{h}" fill="{SERIES[3]}" fill-opacity="0.18"/>')
                callout(svg, xm(br[1]), ym(0), f"Re s changes sign between {br[0]:.4f} and {br[1]:.4f}", dx=40, dy=-40)
        if not any(tr.get("bracket") for tr in tracks):
            lo_a, hi_a = min(allal), max(allal)
            svg.text(x0p + w - 6, py + 0.16 * h, f"no sign change on [{lo_a:.2f}, {hi_a:.2f}]: Re s stays positive", size=11, fill=INK, anchor="end", weight="bold")
        better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap + 10
items = [(tr["name"], colors.get(tr["name"], SERIES[3])) for tr in tracks] + [("#502", SERIES[-1])]
from data_graphs import legend  # noqa: E402
legend(svg, x0p + w, y - 8, items)

warn = []
if any(abs(s["s"][0]) < BOX_MIN_RE for _, _, s in rows):
    warn.append("|Re s| < 1e-5 at some star: not resolved by a box count")
for tr in tracks:
    if tr.get("lost_at") or tr.get("given_up_at"):
        warn.append(f"{tr['name']} {'lost' if tr.get('lost_at') else 'given up'} at {(tr.get('lost_at') or tr.get('given_up_at')):.4f}")
warn.append("numerical evidence, one determinant D (#6's polar_solver)")
height = footnote(svg, [f"compact_polar_onset505.py {COMMIT}", "#6 compact_polar.py, #366 compact_polar_zero366.py, #502 compact_polar_track502_fine.py", "raw I505-rpi5"],
                  machine() + ", one thread, nice 10", warn, y + 14, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
