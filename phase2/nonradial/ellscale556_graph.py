"""
Graph of #556: the growth rate Re s of each mode against the angular index l, with the registered F1 and FR predictions for l = 4, 5.

Circles are the rates of record (#554's ladder, 1e-9 member; 130l2n1 is the known value, README A1). A line joins the modes of one
series (README, Laws and series). Diamonds are the registered F1 prediction (the issue's (2l + 2) ln(sigma R) law, one constant from
the l = 2, 3 members) and squares the registered FR prediction (size fitted). Grey circles belong to no series. Reads runs/LAW.json and
runs/PRED.json of the raw folder; prints the same numbers as a table.

Run: ellscale556_graph.py [--svg=RAW/ellscale556_rates.svg] [--commit=HASH]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(os.environ.get("I556_RAW", "~/Source/negative-mass-raw/I556-rpi5"))
SVG = opts.get("svg", os.path.join(RAW, "ellscale556_rates.svg"))
COMMIT = opts.get("commit", "unrecorded")
law = json.load(open(os.path.join(RAW, "runs", "LAW.json")))
pred = json.load(open(os.path.join(RAW, "runs", "PRED.json")))
rate, series = law["rate"], law["series"]
GREY = SERIES[-1]


def machine():
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return host_specs()


def ell_of(mid):
    return int(mid[mid.index("l") + 1])


def yfmt(v):
    """label the decades only; the 2 and 5 gridlines stay unlabeled so 13 decades fit the panel"""
    e = round(math.log10(v))
    return f"1e{e}" if abs(v / 10 ** e - 1) < 1e-9 else ""


svg = Svg(840)
W, X0, PW = 840, 96, 640
y = 22
print("star  series   mode      l  Re s observed  F1 pred       FR pred       observed/F1")
for star, name, ymax, ph in (("1.30", "alpha_0 = 1.30", 1e2, 300), ("1.10", "alpha_0 = 1.10", 1e2, 230)):
    y = caption(svg, 16, y, f"Growth rate against l, {name}",
                "circle: rate of record; diamond: registered F1 prediction; square: registered FR prediction; a line joins one series; grey: in no series")
    xm, ym = axes(svg, X0, y, PW, ph, (1.5, 5.5), (1e-11, ymax, "log"), "angular index l", "growth rate Re s", xfmt=lambda v: str(int(v)) if abs(v - round(v)) < 1e-9 else "", yfmt=yfmt)
    names = [k for k in series if k.startswith(star + "-")]
    members = {m for k in names for m in series[k]}
    spots = {}
    for k, nm in enumerate(names):
        col = SERIES[k]
        dx = (k - (len(names) - 1) / 2) * 0.09
        pts = []
        for mid in series[nm]:
            ell = ell_of(mid)
            px, py = xm(ell + dx), ym(rate[mid])
            pts.append((px, py))
            marker(svg, "circle", px, py, col, f"{mid} (series {nm}), l = {ell}: Re s = {rate[mid]:.4e}")
            spots[mid] = (px, py)
            p = pred["pred"].get(mid)
            if p and p.get("rate"):
                for shape, f in (("diamond", "F1"), ("square", "FR")):
                    marker(svg, shape, px, ym(p["rate"][f]), col, f"{mid}: registered {f} prediction {p['rate'][f]:.3e}, observed {rate[mid]:.3e}")
                    spots[(f, mid)] = (px, ym(p["rate"][f]))
                svg.line(px, py, px, ym(p["rate"]["F1"]), col, 1)
                print(f"{star}  {nm}  {mid:8s}  {ell}  {rate[mid]:.4e}     {p['rate']['F1']:.4e}    {p['rate']['FR']:.4e}    {rate[mid] / p['rate']['F1']:.3e}")
            else:
                print(f"{star}  {nm}  {mid:8s}  {ell}  {rate[mid]:.4e}")
        for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
            svg.line(x1, y1, x2, y2, col, 1.5)
    for mid in sorted(rate):
        if mid.startswith(star.replace(".", "")) and mid not in members:
            px, py = xm(ell_of(mid)), ym(rate[mid])
            marker(svg, "circle", px, py, GREY, f"{mid} (no series), l = {ell_of(mid)}: Re s = {rate[mid]:.4e}")
            spots[mid] = (px, py)
            print(f"{star}  none  {mid:8s}  {ell_of(mid)}  {rate[mid]:.4e}")
    better_hint(svg, X0, y, PW, ph, "right", "faster growth")
    if star == "1.30":
        callout(svg, *spots[("F1", "130l5n1")], f"F1 predicted {pred['pred']['130l5n1']['rate']['F1']:.0f} at l = 5", -34, 6)
        callout(svg, *spots["130l4n1"], f"130l4n1 / 130l3n1 = {rate['130l4n1'] / rate['130l3n1']:.2f}", -40, -34)
    y += ph + 56
height = footnote(svg, [f"ellscale556_graph.py {COMMIT}", "ellscale556_real.py (#554 estimators), ellscale556_fit.py", "raw I556-rpi5"], machine() + ", one thread, nice 10",
                  ["numerical evidence", "the l = 2 rate of 130l2n1 is the known value (R1 fails on the sigma = 0 window, README A1)", "F1 prediction above 1 is outside the model's range"],
                  y, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
