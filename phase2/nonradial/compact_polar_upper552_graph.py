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
stops = []                                             # the guess of the attempt that ended an A6 chain: (alpha, Im s of the guess, ring guard, track)
for tr in tracks:
    if tr["params"].get("A6") and (tr.get("lost_at") or tr.get("given_up_at")):
        x = [x for x in tr["attempts"] if not x.get("ok") and x.get("guess") and x.get("wring")][-1]
        stops.append((x["alpha"], x["guess"][1], x["wring"], tr["name"]))

print("| alpha_0 | source | Re s | Im s | class | spread over 8 |")
print("|---|---|---|---|---|---|")
for al in al_sorted:
    src, s = rows[al]
    sp = f"{s['spread']:.1e}" if s.get("spread") is not None else "-"
    print(f"| {al:.4f} | {src} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {s.get('class', '-')} | {sp} |")
for al, gim, wr, nm in stops:
    print(f"stopping guess of {nm}: alpha_0 {al:.4f}, Im s {gim:.7f}, ring guard {wr:.5f}, 1 - w {wr / DECLARED['WIN_RING']:.5f}")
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
              "Compass start and secant continuation of #6's D(s). Circle: growing under all 8 variants.")
x0p, w, h, gap = 96, 560, 130, 62
y = top + 6
last = y
for what in (0, 1):
    vals = [rows[al][1]["s"][what] for al in al_sorted]
    if what == 1:
        vals += [rows[al][1]["wring"] / DECLARED["WIN_RING"] for al in al_sorted if rows[al][1].get("wring")] + [s[1] for s in stops] + [s[2] / DECLARED["WIN_RING"] for s in stops]
    vmax = max(abs(v) for v in vals) or 1.0
    e = 0 if what == 1 else math.floor(math.log10(vmax))
    lo = min(min(vals), 0.0 if what == 0 else min(vals)) / 10 ** e
    hi = max(max(vals), 0.0 if what == 0 else max(vals)) / 10 ** e
    pad = 0.12 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    title, sub = ("Re s of the upper zero", "Dashed: Re s = 0. Shading marks a bracketing pair, if one exists.") if what == 0 else ("Im s of the upper zero", "Gray: 1 - w, the branch point of k. Dashed: the ring guard 0.97 (1 - w). Diamond: the guess that ended the chain.")
    t = caption(svg, 16, y, title, sub)
    py = t - 14
    xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (lo, hi), "alpha_0", ("Re s" if what == 0 else "Im s") + (f" (x1e{e})" if e else ""),
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    if what == 0:
        svg.add(f'<line x1="{x0p}" y1="{ym(0):.1f}" x2="{x0p + w}" y2="{ym(0):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
    else:
        gpa = sorted([(al, rows[al][1]["wring"]) for al in al_sorted if rows[al][1].get("wring")] + [(s[0], s[2]) for s in stops])
        gp = [(xm(al), ym(wr)) for al, wr in gpa]
        for (xa, ya), (xb, yb) in zip(gp[:-1], gp[1:]):
            svg.add(f'<line x1="{xa:.1f}" y1="{ya:.1f}" x2="{xb:.1f}" y2="{yb:.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
        bp = [(xm(al), ym(wr / DECLARED["WIN_RING"])) for al, wr in gpa]               # 1 - w, the branch point of k
        for (xa, ya), (xb, yb) in zip(bp[:-1], bp[1:]):
            svg.line(xa, ya, xb, yb, SERIES[-1], 1.5)
        svg.text(bp[-1][0] + 6, bp[-1][1] - 5, "1 - w", size=10, fill=INK)
    pts = [(xm(al), ym(rows[al][1]["s"][what] / 10 ** e), al) for al in al_sorted]
    for (xa, ya, _), (xb, yb, _) in zip(pts[:-1], pts[1:]):
        svg.line(xa, ya, xb, yb, INK, 1)
    for px, pyy, al in pts:
        src, s = rows[al]
        tip = f"alpha_0 {al:.4f} ({src}): s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, spread {s.get('spread')}"
        marker(svg, "triangle-down" if s.get("class") == "decaying" else "circle", px, pyy, SRC_COLOR[src], tip)
    if what == 1:
        for al, gim, wr, nm in stops:
            marker(svg, "diamond", xm(al), ym(gim), SERIES[3], f"stopping guess of {nm}: alpha_0 {al:.4f}, Im s {gim:.7f}, 1 - w {wr / DECLARED['WIN_RING']:.5f}, ring guard {wr:.5f}")
            callout(svg, xm(al), ym(gim), f"chain ends at {al:.4f}", dx=100, dy=14)
    if what == 0:
        brs = [tr for tr in tracks if tr.get("bracket")]
        for tr in brs:
            br = tr["bracket"]
            xa, xb = xm(br[0]), xm(br[1])
            svg.add(f'<rect x="{xa:.1f}" y="{py}" width="{max(xb - xa, 2):.1f}" height="{h}" fill="{SERIES[3]}" fill-opacity="0.18"/>')
            callout(svg, xm(br[1]), ym(0), f"Re s changes sign between {br[0]:.4f} and {br[1]:.4f}", dx=40, dy=-40)
        if not brs:
            svg.text(x0p + w - 6, py + 0.62 * h, f"no sign change on [{al_sorted[0]:.4f}, {al_sorted[-1]:.4f}]", size=11, fill=INK, anchor="end", weight="bold")
        better_hint(svg, x0p, py, w, h, "right", label="growing")
    y = py + h + gap
    last = y
legend(svg, x0p + w, y - 8, [("#518", SERIES[0]), ("#552", SERIES[1])])

warn = []
for tr in tracks:
    if tr["params"].get("A6") and (tr.get("lost_at") or tr.get("given_up_at")):
        warn.append(f"{tr['name']} ended at {(tr.get('lost_at') or tr.get('given_up_at')):.4f} ({tr.get('reason')})")
n_pre = sum(1 for tr in tracks if tr["pre_a2"])
n_lost = sum(1 for tr in tracks if (tr.get("lost_at") or tr.get("given_up_at")) and not tr["params"].get("A6"))
if n_pre or n_lost:
    warn.append(f"{n_pre} earlier records ran at WIN_FRAC 0.88 (declared 0.97), {n_lost} earlier chains lost")
warn.append("numerical evidence")
height = footnote(svg, [f"compact_polar_upper552.py {COMMIT}", "#518 compact_polar_follow518.py, #551 compact_polar_touch551_cls.py", "raw I518-rpi5, I552-rpi5"],
                  machine() + ", one thread, nice 10", warn, last + 4, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
