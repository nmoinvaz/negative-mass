"""
Graph of #552: Re s and Im s of the upper l = 3 zero of the compact star along alpha_0, the stars of #518 (1.10 to 1.30) and the stars of #552's chains
(down from 1.10, up from 1.30), and the ring guard WIN_RING (1 - w) of the compass that the zero approaches below 1.10.

Reads the track records of the raw folders I518-rpi5 and I552-rpi5 (the chains of record: real zero, no plant, no mutation, window parameters as declared),
writes compact_polar_upper552.svg and prints the same numbers as a table.  Re s is plotted as measured; no extrapolation is drawn.
Usage: python compact_polar_upper552_graph.py [--raw=DIR] [--raw518=DIR] [--svg=OUT.svg] [--commit=HASH]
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
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I552-rpi5"))
RAW518 = os.path.expanduser(opts.get("raw518", "~/Source/negative-mass-raw/I518-rpi5"))
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_upper552.svg"))
COMMIT = opts.get("commit", "unrecorded")
ZEROS = ("up", "up110")
DECLARED = dict(WIN_FRAC=0.97, WIN_CAP=0.58, WIN_RING=0.97)


def accepted(tr):
    return [s for s in tr["stars"] if s.get("ok")]


rows = {}                                              # alpha -> (source, star); #518 first, a #552 star at the same alpha overrides
src518 = os.path.join(RAW518, "runs", "track_up_down.json")
if os.path.exists(src518):
    for s in accepted(json.load(open(src518))):
        rows[round(s["alpha"], 4)] = ("I518", s)
tracks = []
for f in sorted(glob.glob(os.path.join(RAW, "runs", "up_*.json"))):
    tr = json.load(open(f))
    tr["name"] = os.path.basename(f)[:-5]
    if "stars" not in tr or tr.get("plant") or tr.get("mutate") or tr.get("rmut") or tr["zero"] not in ZEROS:
        continue
    pre = any(abs(tr["params"].get(k, float("nan")) - v) > 1e-12 for k, v in DECLARED.items())      # a pre-A2 record (F9 fails)
    tr["pre_a2"] = pre
    tracks.append(tr)
    for s in accepted(tr):
        if not s.get("start") or round(s["alpha"], 4) not in rows:
            rows[round(s["alpha"], 4)] = ("I552 pre-A2" if pre else "I552", s)
if not rows:
    sys.exit("no accepted star")
al_sorted = sorted(rows)

print("| alpha_0 | source | Re s | Im s | class | spread over 8 |")
print("|---|---|---|---|---|---|")
for al in al_sorted:
    src, s = rows[al]
    sp = f"{s['spread']:.1e}" if s.get("spread") is not None else "-"
    print(f"| {al:.4f} | {src} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {s.get('class', '-')} | {sp} |")
for tr in tracks:
    print(f"{tr['name']}: {tr['zero']} {tr['dir']}, reached {tr.get('reached')}, lost at {tr.get('lost_at')}, given up at {tr.get('given_up_at')} ({tr.get('reason')}), "
          f"bracket {tr.get('bracket')}{', pre-A2 record (F9 fails)' if tr['pre_a2'] else ''}")

SRC_COLOR = {"I518": SERIES[0], "I552": SERIES[1], "I552 pre-A2": SERIES[1]}
XLO, XHI = min(al_sorted) - 0.01, max(al_sorted) + 0.01


def machine():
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
svg.text(16, 26, "Re s and Im s of the upper l = 3 zero of the compact star along alpha_0", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Upper zero, #518's stars and #552's chains",
              "Compass start and secant continuation of #6's D(s). Circle: growing under all 8 variants. Dashed in the lower panel: the ring guard 0.97 (1 - w).")
x0p, w, h, gap = 96, 560, 130, 62
y = top + 6
last = y
for what in (0, 1):
    vals = [rows[al][1]["s"][what] for al in al_sorted]
    if what == 1:
        vals += [rows[al][1]["wring"] for al in al_sorted if rows[al][1].get("wring")]
    vmax = max(abs(v) for v in vals) or 1.0
    e = 0 if what == 1 else math.floor(math.log10(vmax))
    lo = min(min(vals), 0.0 if what == 0 else min(vals)) / 10 ** e
    hi = max(max(vals), 0.0 if what == 0 else max(vals)) / 10 ** e
    pad = 0.12 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    title, sub = ("Re s of the upper zero", "Dashed: Re s = 0. Shading marks a bracketing pair, if one exists.") if what == 0 else ("Im s of the upper zero", "The oscillation frequency; the compass ring may not reach the branch point of k at Im s = 1 - w.")
    t = caption(svg, 16, y, title, sub)
    py = t - 14
    xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (lo, hi), "alpha_0", ("Re s" if what == 0 else "Im s") + (f" (x1e{e})" if e else ""),
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    if what == 0:
        svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    else:
        gp = [(xm(al), ym(rows[al][1]["wring"])) for al in al_sorted if rows[al][1].get("wring")]
        for (xa, ya), (xb, yb) in zip(gp[:-1], gp[1:]):
            svg.add(f'<line x1="{xa:.1f}" y1="{ya:.1f}" x2="{xb:.1f}" y2="{yb:.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    pts = [(xm(al), ym(rows[al][1]["s"][what] / 10 ** e), al) for al in al_sorted]
    for (xa, ya, _), (xb, yb, _) in zip(pts[:-1], pts[1:]):
        svg.line(xa, ya, xb, yb, INK, 1)
    for px, pyy, al in pts:
        src, s = rows[al]
        tip = f"alpha_0 {al:.4f} ({src}): s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, spread {s.get('spread')}"
        marker(svg, "triangle-down" if s.get("class") == "decaying" else "circle", px, pyy, SRC_COLOR[src], tip)
    if what == 0:
        brs = [tr for tr in tracks if tr.get("bracket")]
        for tr in brs:
            br = tr["bracket"]
            xa, xb = xm(br[0]), xm(br[1])
            svg.add(f'<rect x="{xa:.1f}" y="{py}" width="{max(xb - xa, 2):.1f}" height="{h}" fill="{SERIES[3]}" fill-opacity="0.18"/>')
            callout(svg, xm(br[1]), ym(0), f"Re s changes sign between {br[0]:.4f} and {br[1]:.4f}", dx=40, dy=-40)
        if not brs:
            svg.text(x0p + w - 6, py + 0.16 * h, f"no sign change on [{al_sorted[0]:.4f}, {al_sorted[-1]:.4f}]", size=11, fill=INK, anchor="end", weight="bold")
        better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap
    last = y
legend(svg, x0p + w, y - 8, [("#518", SERIES[0]), ("#552", SERIES[1])])

warn = []
for tr in tracks:
    if tr.get("lost_at") or tr.get("given_up_at"):
        warn.append(f"{tr['name']} {'lost' if tr.get('lost_at') else 'given up'} at {(tr.get('lost_at') or tr.get('given_up_at')):.4f}")
    if tr["pre_a2"]:
        warn.append(f"{tr['name']} ran at WIN_FRAC {tr['params']['WIN_FRAC']} (declared 0.97)")
warn.append("numerical evidence, one determinant D (#6's polar_solver)")
height = footnote(svg, [f"compact_polar_upper552.py {COMMIT}", "#518 compact_polar_follow518.py, #551 compact_polar_touch551_cls.py", "raw I518-rpi5, I552-rpi5"],
                  machine() + ", one thread, nice 10", warn, last + 4, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
