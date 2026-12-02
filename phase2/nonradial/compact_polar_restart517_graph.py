"""
Graph of #517: Re s and Im s of the growing l = 2 zero s1 of the compact phantom star from alpha_0 = 1.10 (#512's track) down to 1.0175 (this task's track), with the star
where it is lost and the edges of the decaying-plane method: 1 - w (the branch point s = i (1 - w) of k_-), the window 0.88 (1 - w) and 0.23 (the top edge of #5's boxes).
The dilute star of #5 (alpha_c = 1.0095759485, w = 0.7603) is marked. Reads the two raw tracks and prints the same numbers as a table.

Usage: python compact_polar_restart517_graph.py [--raw=DIR_I517] [--ref=DIR_I512] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I517-rpi5"))
REF = os.path.expanduser(opts.get("ref", "~/Source/negative-mass-raw/I512-rpi5"))
SVG = opts.get("svg", os.path.join(HERE, "compact_polar_restart517.svg"))
COMMIT = opts.get("commit", "unrecorded")
ALPHA_DILUTE, W_DILUTE = 1.0095759485, 0.7603      # w of the dilute star quoted from #512, not recomputed here
TOP_BOX = 0.23

t5 = json.load(open(f"{RAW}/runs/down_s1.json"))
t12 = json.load(open(f"{REF}/runs/down_s1.json"))
mine = [a for a in t5["attempts"] if a.get("ok") and not a.get("start")]
start = [s for s in t12["stars"] if s.get("ok")]
ref = sorted((s for s in start if round(s["alpha"], 4) not in {round(a["alpha"], 4) for a in mine}), key=lambda s: s["alpha"])
mine = sorted(mine, key=lambda s: s["alpha"])
rej = [a for a in t5["attempts"] if not a.get("ok")]
wpts = {}
for s in start + t5["attempts"]:
    wpts[round(s["alpha"], 4)] = s["ident"]["w"]
wpts[round(ALPHA_DILUTE, 10)] = W_DILUTE
wk = sorted(wpts)

print("| alpha_0 | track | Re s | Im s | w | 1 - w | window | Im s / (1 - w) | status |")
print("|---|---|---|---|---|---|---|---|---|")
rows = [(s["alpha"], "I512", s) for s in ref] + [(s["alpha"], "I517", s) for s in mine]
for al, nm, s in sorted(rows, key=lambda r: r[0], reverse=True):
    w = s["ident"]["w"]
    wim = s.get("wim", min(0.5, 0.88 * (1 - w)))
    print(f"| {al:.4f} | {nm} | {s['s'][0]:+.4e} | {s['s'][1]:+.9f} | {w:.6f} | {1 - w:.6f} | {wim:.6f} | {s['s'][1] / (1 - w):.4f} | accepted |")
for a in sorted(rej, key=lambda r: r["alpha"], reverse=True):
    w = a["ident"]["w"]
    print(f"| {a['alpha']:.4f} | I517 | {a['s'][0]:+.4e} | {a['s'][1]:+.9f} | {w:.6f} | {1 - w:.6f} | {a['wim']:.6f} | {a['s'][1] / (1 - w):.4f} | {a['reason']} (not a root, or the guess) |")
print(f"down_s1: reached {t5.get('reached')}, lost at {t5.get('lost_at')}, given up at {t5.get('given_up_at')} ({t5.get('reason')})")

XLO, XHI = ALPHA_DILUTE - 0.004, 1.1 + 0.004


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
svg.text(16, 26, "Re s and Im s of the growing l = 2 zero s1, alpha_0 from 1.10 down to the dilute star", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact phantom star toward the dilute star of #5 (#517)",
              "Gray: #512's track to 1.0575. Blue: this track, from 1.0575 to 1.0175. Not a root: the 1.0125 guess.")
x0p, w, h, gap = 96, 560, 150, 64
y = top + 6
for what, title, sub in [(0, "Re s of s1", "Re s stays above 1.6e-4 at every accepted star. Dotted vertical: the dilute star, alpha_c = 1.0096."),
                         (1, "Im s of s1 against the edges of the method", "Dashed: 1 - w and the window 0.88 (1 - w). Dotted horizontal: 0.23, the top edge of #5's boxes.")]:
    pts_all = [s["s"][what] for _, _, s in rows]
    if what == 0:
        e = math.floor(math.log10(max(abs(v) for v in pts_all)))
        lo, hi = 0.0, max(pts_all) / 10 ** e * 1.15
        ylabel, yfmt = f"Re s (x1e{e})", (lambda v: f"{v:g}")
    else:
        e = 0
        lo, hi = 0.0, 0.74
        ylabel, yfmt = "Im s", (lambda v: f"{v:g}")
    t = caption(svg, 16, y, title, sub)
    py = t - 14
    xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (lo, hi), "alpha_0", ylabel, xfmt=lambda v: f"{v:.2f}", yfmt=yfmt)
    svg.add(f'<line x1="{xm(ALPHA_DILUTE):.1f}" y1="{py}" x2="{xm(ALPHA_DILUTE):.1f}" y2="{py + h}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 4"/>')
    if what == 1:
        for fn, col in ((lambda wv: 1 - wv, SERIES[1]), (lambda wv: 0.88 * (1 - wv), SERIES[2])):
            ks = [k for k in wk if k >= XLO]
            for ka, kb in zip(ks[:-1], ks[1:]):
                x1, x2 = xm(ka), xm(kb)
                svg.add(f'<line x1="{x1:.1f}" y1="{ym(fn(wpts[ka])):.1f}" x2="{x2:.1f}" y2="{ym(fn(wpts[kb])):.1f}" stroke="{col}" stroke-width="2" stroke-dasharray="5 3"/>')
        svg.add(f'<line x1="{x0p}" y1="{ym(TOP_BOX):.1f}" x2="{x0p + w}" y2="{ym(TOP_BOX):.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 4"/>')
    for nm, acc, col in (("I512", ref, SERIES[-1]), ("I517", mine, SERIES[0])):
        pts = [(xm(s["alpha"]), ym(s["s"][what] / 10 ** e)) for s in acc]
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            svg.line(xa, ya, xb, yb, col, 2)
        for s, (px, pyy) in zip(acc, pts):
            tip = f"{nm} alpha_0 {s['alpha']:.4f}: s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i, class {s.get('class', '-')}, spread {s.get('spread', '-')}"
            marker(svg, "circle", px, pyy, col, tip)
    if what == 1:
        g = next(a for a in rej if a["status"] == "timeout")
        marker(svg, "triangle-down", xm(g["alpha"]), ym(g["s"][1]), SERIES[3], f"1.0125: the predictor's guess, not a root: s = {g['s'][0]:+.6e} {g['s'][1]:+.9f}i; timeout at 7200 s")
        callout(svg, xm(g["alpha"]), ym(g["s"][1]), "1.0125: guess, timeout", dx=60, dy=-72)
        last = mine[0]
        callout(svg, xm(last["alpha"]), ym(last["s"][1]), "last accepted, 1.0175", dx=60, dy=40)
        svg.text(xm(ALPHA_DILUTE) + 6, py + 12, "dilute star", size=11, fill=INK)
    y = py + h + gap + 10
legend(svg, x0p + w, y - 8, [("#517 track", SERIES[0]), ("#512 track", SERIES[-1]), ("1 - w", SERIES[1]), ("window 0.88 (1 - w)", SERIES[2])])
warn = [f"down_s1 given up at {t5.get('given_up_at'):.4f} (timeout at 7200 s): the dilute star is not reached", "numerical evidence, one determinant D (#6's polar_solver)"]
height = footnote(svg, [f"compact_polar_restart517.py {COMMIT}", "#6 compact_polar.py, #502, #505, #512", "raw I517-rpi5, I512-rpi5"],
                  machine() + ", one thread, nice 10", warn, y + 14, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
