"""
Graph of #518: Re s of the growing l = 3 needle zeros c03 and the upper zero (and c04 if it ran) of the compact star along alpha_0, from the tracks of
compact_polar_follow518.py (down from 1.30, up from 1.30), and Im s of the same zeros. One Re s panel per zero (the scales differ by 50x), one Im s panel.

Reads the track files of the raw folder I518-rpi5, writes compact_polar_follow518.svg and prints the same numbers as a table, with the straight-line and
quadratic extrapolations of Re s to zero (extrapolations only; the spread over the choices is the only error bar, and none of them is a result).
Usage: python compact_polar_follow518_graph.py [--raw=DIR] [--tracks=A.json,B.json] [--svg=OUT.svg] [--commit=HASH]
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I518-rpi5"))
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_follow518.svg"))
COMMIT = opts.get("commit", "unrecorded")
FILES = opts["tracks"].split(",") if "tracks" in opts else sorted(glob.glob(f"{RAW}/runs/track_*.json"))
NAMES = {"c03": "c03", "up": "upper zero", "c04": "c04"}
COLOR = {"c03": SERIES[0], "up": SERIES[1], "c04": SERIES[2]}

tracks = []
for f in FILES:
    if os.path.exists(f):
        tr = json.load(open(f))
        tr["name"] = os.path.basename(f)[:-5]
        if not tr.get("plant") and not tr.get("mutate"):
            tracks.append(tr)


def accepted(tr):
    return [s for s in tr["stars"] if s.get("ok")]


zeros = [z for z in ("c03", "up", "c04") if any(tr["zero"] == z for tr in tracks)]
if not zeros:
    sys.exit("no accepted star in any track")
rows = {}
for z in zeros:
    byal = {}
    for tr in tracks:
        if tr["zero"] == z:
            for s in accepted(tr):
                byal.setdefault(round(s["alpha"], 6), s)           # the up track's start star is the down track's
    rows[z] = [byal[k] for k in sorted(byal)]

print("| zero | alpha_0 | Re s | Im s | class | spread over 8 | move | evals |")
print("|---|---|---|---|---|---|---|---|")
for z in zeros:
    for s in rows[z]:
        sp = f"{s['spread']:.1e}" if s.get("spread") is not None else "-"
        mv = "start" if s.get("start") else f"{s.get('move', 0):.2e}"
        print(f"| {z} | {s['alpha']:.4f} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {s.get('class', '-')} | {sp} | {mv} | {s.get('nD', '-')} |")
for tr in tracks:
    print(f"{tr['name']}: {tr['zero']} {tr['dir']}, reached {tr.get('reached')}, lost at {tr.get('lost_at')}, given up at {tr.get('given_up_at')} ({tr.get('reason')}), "
          f"bracket {tr.get('bracket')}")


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


def first_zero(c, xm, x_from, direction):
    """first zero of sum c_k (x - xm)^k from x_from outward in the given direction (+1 up, -1 down), by a scan to 0.5 away and bisection"""
    f = lambda x: sum(ck * (x - xm) ** k for k, ck in enumerate(c))
    a, fa = x_from, f(x_from)
    for i in range(1, 1001):
        b = x_from + direction * i * 0.0005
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


print("\nExtrapolation of Re s to zero from the stars of the last 0.05 of each end (a straight line or a quadratic; the spread over the two choices is the only"
      " error bar; not a result):")
for z in zeros:
    for dirn, name in ((-1, "below"), (+1, "above")):
        rs = rows[z]
        end = rs[0]["alpha"] if dirn < 0 else rs[-1]["alpha"]
        pts = [s for s in rs if abs(s["alpha"] - end) <= 0.05 + 1e-9] if len(rs) >= 3 else rs
        if len(pts) < 3:
            print(f"  {NAMES[z]} {name} {end:.4f}: fewer than 3 stars in the last 0.05")
            continue
        out = []
        for deg in (1, 2):
            c, xm = polyfit([s["alpha"] for s in pts], [s["s"][0] for s in pts], deg)
            out.append((deg, first_zero(c, xm, end, dirn)))
        print(f"  {NAMES[z]} {name} {end:.4f} (Re s {pts[0]['s'][0] if dirn < 0 else pts[-1]['s'][0]:+.3e}):" +
              "".join(f" degree {d}: " + (f"{x:.3f}" if x is not None else f"none within 0.5 of {end:.2f}") for d, x in out))

allal = [s["alpha"] for z in zeros for s in rows[z]]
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


svg = Svg(780)
svg.text(16, 26, "Re s and Im s of the growing l = 3 needle zeros of the compact star along alpha_0", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact star, alpha_0 from the lowest to the highest star reached (#518)",
              "Compass start and secant continuation of #6's D(s); a step is halved if the root moves 10x more than the last. Circle: growing under all 8 variants.")
x0p, w, h, gap = 96, 560, 120, 62
y = top + 6
panels = [(z, 0) for z in zeros] + [(None, 1)]
last_py = y
for z, what in panels:
    if z is None:
        series = [(zz, s) for zz in zeros for s in rows[zz]]
        title, sub = "Im s of the zeros", "The oscillation frequency of each mode."
    else:
        series = [(z, s) for s in rows[z]]
        title, sub = f"Re s of {NAMES[z]}", "Dashed: Re s = 0. Shading marks a bracketing pair, if one exists."
    vals = [s["s"][what] for _, s in series]
    vmax = max(abs(v) for v in vals) or 1.0
    e = 0 if what == 1 else math.floor(math.log10(vmax))
    lo = min(min(vals), 0.0 if what == 0 else min(vals)) / 10 ** e
    hi = max(max(vals), 0.0 if what == 0 else max(vals)) / 10 ** e
    pad = 0.12 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    t = caption(svg, 16, y, title, sub)
    ylabel = ("Re s" if what == 0 else "Im s") + (f" (x1e{e})" if e else "")
    py = t - 14
    xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (lo, hi), "alpha_0", ylabel, xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    if what == 0:
        svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    for zz in ([z] if z else zeros):
        pts = [(xm(s["alpha"]), ym(s["s"][what] / 10 ** e), s) for s in rows[zz]]
        for (xa, ya, _), (xb, yb, _) in zip(pts[:-1], pts[1:]):
            svg.line(xa, ya, xb, yb, COLOR[zz], 2)
        for px, pyy, s in pts:
            tip = f"{NAMES[zz]} alpha_0 {s['alpha']:.4f}: s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, spread {s.get('spread')}"
            marker(svg, "triangle-down" if s.get("class") == "decaying" else "circle", px, pyy, COLOR[zz], tip)
    if what == 0:
        brs = [tr for tr in tracks if tr["zero"] == z and tr.get("bracket")]
        for tr in brs:
            br = tr["bracket"]
            xa, xb = xm(br[0]), xm(br[1])
            svg.add(f'<rect x="{xa:.1f}" y="{py}" width="{max(xb - xa, 2):.1f}" height="{h}" fill="{SERIES[3]}" fill-opacity="0.18"/>')
            callout(svg, xm(br[1]), ym(0), f"Re s changes sign between {br[0]:.4f} and {br[1]:.4f}", dx=40, dy=-40)
        if not brs:
            lo_a, hi_a = min(s["alpha"] for s in rows[z]), max(s["alpha"] for s in rows[z])
            svg.text(x0p + w - 6, py + 0.16 * h, f"no sign change on [{lo_a:.4f}, {hi_a:.4f}]", size=11, fill=INK, anchor="end", weight="bold")
        better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap
    last_py = y
legend(svg, x0p + w, y - 8, [(NAMES[z], COLOR[z]) for z in zeros])

warn = []
for tr in tracks:
    if tr.get("lost_at") or tr.get("given_up_at"):
        warn.append(f"{tr['name']} {'lost' if tr.get('lost_at') else 'given up'} at {(tr.get('lost_at') or tr.get('given_up_at')):.4f}")
warn.append("numerical evidence, one determinant D (#6's polar_solver)")
height = footnote(svg, [f"compact_polar_follow518.py {COMMIT}", "#6 compact_polar.py, #502 compact_polar_track502_fine.py, #505 compact_polar_onset505.py", "raw I518-rpi5"],
                  machine() + ", one thread, nice 10", warn, last_py + 4, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
