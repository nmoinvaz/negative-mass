"""
Graph of #562's DP3: which starts recover a planted needle with route 3.

One panel per needle width. x: the start's distance from the zero in widths. y: share of runs that recover the zero (error within
max(1e-12, 1e-4 w), last step within 1e-10). Colour: direction of the start (Re axis, Im axis, diagonals). Shape: the second point of
the secant (circle 1e-10, the registered step; square 1e-11; diamond 1e-12). Pools both modes, both Re s of the plant and three seeds.
Reads runs/DP3.json of the raw folder; prints the same numbers as a table.

Run: ell4slow562_graph.py [--svg=RAW/ell4slow562_dp3_map.svg] [--commit=HASH]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(os.environ.get("I562_RAW", "~/Source/negative-mass-raw/I562-rpi5"))
SVG = opts.get("svg", os.path.join(RAW, "ell4slow562_dp3_map.svg"))
COMMIT = opts.get("commit", "unrecorded")
dp3 = json.load(open(os.path.join(RAW, "runs", "DP3.json")))
rows = dp3["rows"]
CLASSES = (("Re axis", ("+Re", "-Re"), SERIES[0]), ("Im axis", ("+Im", "-Im"), SERIES[1]), ("diagonals", ("+Re+Im", "-Re+Im", "-Re-Im", "+Re-Im"), SERIES[2]))
STEPS = ((1e-10, "circle"), (1e-11, "square"), (1e-12, "diamond"))
RELS = (0.5, 1.0, 2.0, 5.0)
WIDTHS = (5e-8, 4e-10, 1e-11)


def machine():
    try:
        model = open("/proc/device-tree/model").read().strip("\0\n ")
        mem = next(int(line.split()[1]) for line in open("/proc/meminfo") if line.startswith("MemTotal")) // 1024 ** 2
        return f"{model}, {os.cpu_count()} cores, {mem} GB, Linux {os.uname().release}"
    except (OSError, StopIteration, ValueError):
        return host_specs()


def share(w, step, rel, dirs):
    rs = [r for r in rows if r["w"] == w and r["step"] == step and r["rel"] == rel and r["dir"] in dirs]
    return sum(r["ok"] for r in rs), len(rs)


svg = Svg(840)
X0, PW, PH = 96, 640, 170
y = 22
print("w        step    start  class      ok/runs   share")
for w in WIDTHS:
    y = caption(svg, 16, y, f"Planted needle, width {w:.0e}",
                "circle: second point 1e-10 (registered); square: 1e-11; diamond: 1e-12" + ("; the registered step exceeds the width here" if w < 1e-10 else ""))
    legend(svg, X0 + PW, y - 28, [(nm, col) for nm, _, col in CLASSES])
    xm, ym = axes(svg, X0, y, PW, PH, (0.35, 7.0, "log"), (-5, 105), "start distance from the zero (widths)", "runs recovering the zero (%)",
                  xfmt=lambda v: f"{v:g}" if v in (0.5, 1, 2, 5) else "", yfmt=lambda v: f"{v:.0f}" if v in (0, 25, 50, 75, 100) else "")
    spots = {}
    for k, (nm, dirs, col) in enumerate(CLASSES):
        for j, (step, shape) in enumerate(STEPS):
            dx = 1.0 + 0.045 * ((k * 3 + j) - 4)
            for rel in RELS:
                ok, n = share(w, step, rel, dirs)
                px, py = xm(rel * dx), ym(100.0 * ok / n)
                marker(svg, shape, px, py, col, f"{nm}, w {w:.0e}, step {step:.0e}, start {rel:g} w: {ok} of {n} runs recover the zero")
                spots[(nm, step, rel)] = (px, py)
                print(f"{w:.0e}  {step:.0e}  {rel:4g}   {nm:9s}  {ok:3d}/{n:<3d}   {100.0 * ok / n:5.1f} %")
    better_hint(svg, X0, y, PW, PH, "right", "more recovered")
    if w == 4e-10:
        callout(svg, *spots[("Im axis", 1e-10, 2.0)], "Im starts fail from 2 w", 30, 30)
    if w == 5e-8:
        ok, n = share(w, 1e-12, 5.0, ("+Re", "-Re"))
        callout(svg, *spots[("Re axis", 1e-12, 5.0)], f"noise-limited: {ok} of {n} at step 1e-12", -40, 10)
    y += PH + 64
height = footnote(svg, [f"ell4slow562_graph.py {COMMIT}", "ell4slow562_plant.py (#551 Needle, K 5.1e-3, noise 3e-5)", "raw I562-rpi5"], machine() + ", one thread, nice 10",
                  ["numerical evidence", f"DP3 {'passes' if dp3['ok'] else 'fails'}: PB1 {dp3['pb1_bad']} of {dp3['pb1_n']} and PB2 {dp3['pb2_bad']} of {dp3['pb2_n']} barred runs fail"], y, "https://github.com/nmoinvaz/negative-mass")
open(SVG, "w").write(svg.finish(height))
print(f"wrote {SVG}")
