"""
Graph of #567: c03 followed through the branch point k = 0 (Im s = 1 - w) on the k sheet, beside the control, s1's sign change of Re s above 1 - w.
Top: Re s of c03.  Middle: Im s / (1 - w) of c03.  Bottom: Re s of s1 against Im s / (1 - w), the crossing #520 found, with how far c03 reached.
Reads the two raw tracks and prints the same numbers as a table.

Usage: python ksheet567_graph.py [--raw=DIR_I567] [--svg=OUT.svg] [--commit=HASH]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(opts.get("raw", "~/Source/negative-mass-raw/I567-rpi5"))
SVG = opts.get("svg", os.path.join(RAW, "ksheet567.svg"))
COMMIT = opts.get("commit", "unrecorded")

c03 = json.load(open(f"{RAW}/runs/track_c03.json"))
ext = json.load(open(f"{RAW}/runs/track_c03_ext.json"))      # starts at the stored 1.11741; its first star is that anchor
c03["stars"] = c03["stars"] + ext["stars"][1:]
c03["brackets"] = c03.get("brackets", []) + ext["brackets"]
s1 = json.load(open(f"{RAW}/runs/track_s1.json"))
st = sorted((r for r in c03["stars"] if r.get("ok") and "a" in r), key=lambda r: r["alpha"])
cs = sorted((r for r in s1["stars"] if r.get("ok") and "a" in r), key=lambda r: r["ratio"])
lost = [r for r in c03["stars"] if not r.get("ok")]
br = c03["brackets"][0]
xc = 0.5 * (br["alpha_lo"] + br["alpha_hi"])
x0 = next(a["alpha"] + (b["alpha"] - a["alpha"]) * a["x"] / (a["x"] - b["x"]) for a, b in zip(st[::-1][:-1], st[::-1][1:]) if a["x"] > 0 > b["x"])
cross = 0.5 * (s1["brackets"][0]["hi"]["ratio"] + s1["brackets"][0]["lo"]["ratio"])
reach = st[0]["ratio"]
CLS = {"growing": (SERIES[0], "circle"), "decaying": (SERIES[1], "square"), "undetermined": (SERIES[-1], "diamond")}

print("| alpha_0 | Re s | Im s / (1-w) | class |")
print("|---|---|---|---|")
for r in st[::-1]:
    print(f"| {r['alpha']:.5f} | {r['re_s']:+.4e} | {r['ratio']:.7f} | {r['class']} |")
print(f"x = 0 at alpha_0 = {x0:.6f}; s1 crossing at Im s / (1-w) = {cross:.4f}; c03 reached {reach:.4f}"
      + (f"; attempt {lost[0]['alpha']:.5f} lost ({lost[0].get('status')})" if lost else ""))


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


def dotted_v(svg, x, y0, h):
    svg.add(f'<line x1="{x:.1f}" y1="{y0}" x2="{x:.1f}" y2="{y0 + h}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 4"/>')


def dotted_h(svg, x0p, w, y):
    svg.add(f'<line x1="{x0p}" y1="{y:.1f}" x2="{x0p + w}" y2="{y:.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="1 4"/>')


svg = Svg(780)
svg.text(16, 26, "c03 through the branch point on the k sheet, and s1's sign change as the control", size=15, fill=INK, weight="bold")
top = caption(svg, 16, 50, "Compact phantom star, l = 3 zero c03 and l = 2 zero s1 (#567)",
              "Gray dotted verticals: k = 0 (Im s = 1 - w) and the end of the track. Dashed: Im s = 1 - w.")
x0p, w, h, gap = 96, 560, 140, 62
y = top + 6
XLO, XHI = st[0]["alpha"] - 0.0015, st[-1]["alpha"] + 0.0015

# panel 1: Re s of c03
t = caption(svg, 16, y, "Re s of c03", "Re s > 0 through k = 0 (%.4f) and changes sign at alpha_0 = %.5f, Im s/(1-w) = %.4f." % (x0, xc, 0.5 * (br["hi"]["ratio"] + br["lo"]["ratio"])))
py = t - 14
e = -8
xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (-16.0, 8.0), "alpha_0", "Re s (x1e-8)", xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:g}")
dotted_v(svg, xm(x0), py, h)
pts = [(xm(r["alpha"]), ym(r["re_s"] / 10.0 ** e)) for r in st]
for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
    svg.line(xa, ya, xb, yb, SERIES[0], 2)
for r, (px, pyy) in zip(st, pts):
    col, sh = CLS[r["class"]]
    marker(svg, sh, px, pyy, col, f"alpha_0 {r['alpha']:.5f}: s = {r['re_s']:+.5e} {r['im_s']:+.7f}i, Im s/(1-w) {r['ratio']:.6f}, class {r['class']}, spread {r.get('spread', 0):.1e}")
svg.text(xm(x0) + 6, py + 12, "k = 0", size=11, fill=INK)
dotted_h(svg, x0p, w, ym(0.0))
callout(svg, xm(xc), ym(0.0), "sign change", dx=-50, dy=40)
y = py + h + gap

# panel 2: Im s / (1 - w) of c03
t = caption(svg, 16, y, "Im s / (1 - w) of c03", "Below 1 the pole is below the branch point; Re s changed sign at %.4f (c03) and %.4f (control s1)." % (0.5 * (br["hi"]["ratio"] + br["lo"]["ratio"]), cross))
py = t - 14
lo2, hi2 = 0.98, 1.05
xm, ym = axes(svg, x0p, py, w, h, (XLO, XHI), (lo2, hi2), "alpha_0", "Im s / (1 - w)", xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.3f}")
dotted_v(svg, xm(x0), py, h)
svg.add(f'<line x1="{x0p}" y1="{ym(1.0):.1f}" x2="{x0p + w}" y2="{ym(1.0):.1f}" stroke="{SERIES[1]}" stroke-width="2" stroke-dasharray="5 3"/>')
dotted_h(svg, x0p, w, ym(cross))
pts = [(xm(r["alpha"]), ym(r["ratio"])) for r in st]
for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
    svg.line(xa, ya, xb, yb, SERIES[0], 2)
for r, (px, pyy) in zip(st, pts):
    col, sh = CLS[r["class"]]
    marker(svg, sh, px, pyy, col, f"alpha_0 {r['alpha']:.5f}: Im s/(1-w) {r['ratio']:.7f}, Re s {r['re_s']:+.5e}, class {r['class']}")
svg.text(x0p + w - 4, ym(cross) - 5, "s1 crossed here", size=11, fill=INK, anchor="end")
svg.text(x0p + w - 4, ym(1.0) - 5, "Im s = 1 - w", size=11, fill=SERIES[1], anchor="end")
y = py + h + gap

# panel 3: the control
t = caption(svg, 16, y, "Control: Re s of s1 against Im s / (1 - w)", "Re s changes sign between %.5f and %.5f (alpha_0), above 1 - w; c03 stops at the dotted vertical." %
            (s1["brackets"][0]["alpha_lo"], s1["brackets"][0]["alpha_hi"]))
py = t - 14
vals = [r["re_s"] for r in cs]
e3 = -6
lo3, hi3 = min(vals) / 10.0 ** e3 * 1.15, max(vals) / 10.0 ** e3 * 1.15
rlo, rhi = min(r["ratio"] for r in cs) - 0.004, max(max(r["ratio"] for r in cs), reach) + 0.004
xm, ym = axes(svg, x0p, py, w, h, (rlo, rhi), (lo3, hi3), "Im s / (1 - w)", "Re s (x1e-6)", xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:g}")
dotted_h(svg, x0p, w, ym(0.0))
svg.add(f'<line x1="{xm(1.0):.1f}" y1="{py}" x2="{xm(1.0):.1f}" y2="{py + h}" stroke="{SERIES[1]}" stroke-width="2" stroke-dasharray="5 3"/>')
dotted_v(svg, xm(reach), py, h)
for r in cs:
    col, sh = CLS[r["class"]]
    marker(svg, sh, xm(r["ratio"]), ym(r["re_s"] / 10.0 ** e3), col,
           f"s1 alpha_0 {r['alpha']:.5f}: Re s {r['re_s']:+.4e}, Im s {r['im_s']:.7f}, Im s/(1-w) {r['ratio']:.6f}, class {r['class']}")
bx = xm(cross)
callout(svg, bx, ym(0.0), "sign change", dx=-70, dy=-40)
svg.text(xm(reach) - 6, py + 12, "c03 reached", size=11, fill=INK, anchor="end")
y = py + h + gap + 8
legend(svg, x0p + w, y - 8, [("growing (Re s > 0)", SERIES[0]), ("decaying (Re s < 0)", SERIES[1]), ("Im s = 1 - w", SERIES[1])])
warn = ["numerical evidence, one determinant D (#6's polar_solver)", "c03's track ends at %.5f; the attempt at %.5f timed out before Amendment 4 (not a root)" % (st[0]["alpha"], lost[0]["alpha"]) if lost else "c03's track ends at %.5f" % st[0]["alpha"]]
height = footnote(svg, [f"ksheet567.py {COMMIT}", "#6 compact_polar.py, #520, #565", "raw I567-rpi5"], machine() + ", one thread, nice 10", warn, y + 14, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
