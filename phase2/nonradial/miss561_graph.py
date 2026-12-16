"""
Graph of #561 task 1 (DS): |D| and the phase of #6's D at l = 2, alpha_0 = 1.30 along the four axes through #501's (50,451) root of L2b,
from the 64 stored points of the raw folder I561-rpi5 (runs/DS.json). The dashed curves are the A2 refit of the isotropic needle model
(runs/REFIT.json) if it exists; DS itself failed its bar and is a record, not a pass.

Writes miss561_ds_profile.svg and prints the same numbers as a table.
Usage: python miss561_graph.py [--raw=DIR] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I561-rpi5"))
SVG = opts.get("svg", os.path.join(HERE, "miss561_ds_profile.svg"))
COMMIT = opts.get("commit", "unrecorded")
DIRS = ("+Re", "-Re", "+Im", "-Im")
UNIT = {"+Re": 1.0, "-Re": -1.0, "+Im": 1j, "-Im": -1j}
COLOR = dict(zip(DIRS, SERIES[:4]))
SHAPE = dict(zip(DIRS, SHAPES[:4]))
WIDTH = 2.2e-11

ds = json.load(open(f"{RAW}/runs/DS.json"))
z50 = complex(*ds["z50"])
plateau = ds["fit"]["K_plateau"]
d0 = complex(*ds["repeats"][0])
ref = None
if os.path.exists(f"{RAW}/runs/REFIT.json"):
    ref = json.load(open(f"{RAW}/runs/REFIT.json"))["best"]


def wrap(x):
    """phase in units of pi, in (-1, 1]"""
    return 1.0 - ((1.0 - x) % 2.0) if ((1.0 - x) % 2.0) != 0 else 1.0


rows = {nm: [] for nm in DIRS}
for p in ds["profile"]:
    D = complex(*p["D"])
    rows[p["dir"]].append((p["d"], abs(D) / plateau, wrap(math.atan2(*(lambda q: (q.imag, q.real))(D / d0)) / math.pi)))

print("| dir | d | \\|D\\| / plateau | (arg D - arg D(z50)) / pi |")
print("|---|---|---|---|")
for nm in DIRS:
    for d, m, ph in rows[nm]:
        print(f"| {nm} | {d:.0e} | {m:.4f} | {ph:+.3f} |")
print(f"plateau {plateau:.4e}, |D(z50)| / plateau {abs(d0) / plateau:.4f}, DS fit rms {ds['fit']['rms']:.3f} (bar 0.3)")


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


def model(nm, d):
    """the A2 best fit along one axis: D = K u / sqrt(1 + |u|^2), as a fraction of the plateau and a phase relative to D(z50)"""
    p = z50 + complex(*ref["p_off"])
    w = ref["w"]
    u = (z50 + d * UNIT[nm] - p) / w
    D = complex(*ref["K"]) * u / math.sqrt(1 + abs(u) ** 2)
    u0 = (z50 - p) / w
    D0 = complex(*ref["K"]) * u0 / math.sqrt(1 + abs(u0) ** 2)
    q = D / D0
    return abs(D) / plateau, wrap(math.atan2(q.imag, q.real) / math.pi)


svg = Svg(780)
svg.text(16, 26, "#6's D around #501's root of L2b: |D| and phase along four axes (alpha_0 = 1.30, l = 2)", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Offset d from z50 = 2.2432e-11 + 0.46189045 i, 16 offsets per axis, 3 repeats at z50 identical",
              "Dashed: the A2 refit of the needle model, if it ran. Dotted vertical: 2.2e-11, the planted width and Re s of L2b.")
x0p, w, h, gap = 96, 560, 150, 66
xl, xh = 6e-15, 2e-5
y = top + 6
last = y
for what in (0, 1):
    title = "|D| as a fraction of the plateau" if what == 0 else "Phase of D relative to D(z50), in units of pi"
    sub = "The plateau is the median |D| at d >= 1e-7, 1.629e-3." if what == 0 else "Wrapped to (-1, 1]; a jump of 2 is the wrap, a change by 1 is a sign flip of D."
    lo, hi = (0.84, 1.02) if what == 0 else (-1.15, 1.15)
    t = caption(svg, 16, y, title, sub)
    py = t - 14
    xm, ym = axes(svg, x0p, py, w, h, (xl, xh, "log"), (lo, hi), "offset d from the root (units of s, log scale)",
                  "|D| / plateau" if what == 0 else "phase / pi", xfmt=lambda v: f"{v:.0e}".replace("e-0", "e-") if abs(math.log10(v) - round(math.log10(v))) < 1e-9 and round(math.log10(v)) % 2 == 0 else "", yfmt=lambda v: f"{v:g}")
    svg.add(f'<line x1="{xm(WIDTH):.1f}" y1="{py}" x2="{xm(WIDTH):.1f}" y2="{py + h}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 3"/>')
    for nm in DIRS:
        pts = [(xm(d), ym(v[what]), d, v) for d, *v_ in rows[nm] for v in [tuple(v_)]]
        for (xa, ya, *_), (xb, yb, *_) in zip(pts[:-1], pts[1:]):
            if what == 0 or abs(ya - yb) < 0.9 * h / 2.3 * 1.5:
                svg.line(xa, ya, xb, yb, COLOR[nm], 1.5)
        for px, pyy, d, v in pts:
            marker(svg, SHAPE[nm], px, pyy, COLOR[nm], f"{nm} d {d:.0e}: |D|/plateau {v[0]:.4f}, phase/pi {v[1]:+.3f}")
        if ref:
            ds_ = [10 ** (math.log10(xl) + (math.log10(xh) - math.log10(xl)) * k / 160) for k in range(161)]
            mp = [(xm(d), ym(model(nm, d)[what])) for d in ds_]
            segs, cur = [], []
            for (xa, ya), (xb, yb) in zip(mp[:-1], mp[1:]):
                if not (py <= ya <= py + h and py <= yb <= py + h) or (what == 1 and abs(ya - yb) > h / 2):
                    if cur:
                        segs.append(cur)
                    cur = []
                    continue
                cur = cur or [(xa, ya)]
                cur.append((xb, yb))
            if cur:
                segs.append(cur)
            for sg in segs:
                svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in sg)}" fill="none" stroke="{COLOR[nm]}" stroke-width="1" stroke-dasharray="4 3"/>')
    if what == 0:
        callout(svg, xm(1e-13), ym(abs(d0) / plateau), "z50: 5 % under the plateau", dx=60, dy=-34)
    else:
        i = next(k for k, r in enumerate(rows["+Im"]) if abs(r[0] - 1e-9) < 1e-12)
        callout(svg, xm(1e-9), ym(rows["+Im"][i][2]), "+Im: phase flips by pi between 3e-10 and 1e-9", dx=-70, dy=-46)
    last = py + h + gap
    y = last
legend(svg, x0p + w, y - 8, [(f"{nm}", COLOR[nm]) for nm in DIRS])

warn = [f"DS failed its bar: needle fit rms {ds['fit']['rms']:.3f}, bar 0.3", "numerical evidence, one determinant D (#6's polar_solver); a profile, not an enclosure"]
height = footnote(svg, [f"miss561_d6.py {COMMIT}", "#6 compact_polar.py, rtol 1e-12", "raw I561-rpi5 runs/DS.json"],
                  machine() + ", one thread, nice 10", warn, last + 4, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
