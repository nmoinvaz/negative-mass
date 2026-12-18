#!/usr/bin/env python3
"""Figure of #42 (second_window.md): first-event lifetime T of every member of the three families against |A|, h = 0.005, D = 4.

    python3 second_window_graph.py [MAP.csv [OUT.svg]]

MAP defaults to second_window_map.csv beside this file (the output of `second_window.py analyze --csv`). OUT defaults to second_window.svg. Circle: A > 0 (expansion
event), square: A < 0 (collapse event); colour: family. Drawing primitives: phase2/nonradial/data_graphs.py (the arriba graph-data skill's, unchanged). There is no better
direction for a lifetime, so no better arrow. Prints the plotted numbers.
"""
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg  # noqa: E402

MAP = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "second_window_map.csv")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "second_window.svg")
rows = list(csv.DictReader(open(MAP)))
FAMS = [("S", "S (symmetric, x_c = 3)"), ("O", "O (one-sided, x_c = 3)"), ("S15", "S1.5 (symmetric, x_c = 1.5)")]
COL = {f: dg.SERIES[k] for k, (f, _) in enumerate(FAMS)}
SHAPE = {1: "circle", -1: "square"}
data = {}
for f, _ in FAMS:
    for sgn in (1, -1):
        data[(f, sgn)] = sorted((abs(float(r["A"])), float(r["T_h2"]), r["cls_h2"], float(r["E0"])) for r in rows
                                if r["fam"] == f and (float(r["A"]) > 0) == (sgn > 0))

print("family  side   n   T range (h = 0.005)      classes")
for (f, sgn), pts in data.items():
    print(f"{f:<6}  {'A>0' if sgn > 0 else 'A<0'}  {len(pts):>3}  [{min(p[1] for p in pts):.3f}, {max(p[1] for p in pts):.3f}]   {sorted({p[2] for p in pts})}")

svg = dg.Svg(760)
X0, PW, PH = 86, 600, 300
y = dg.caption(svg, 16, 28, "First-event lifetime of the three families, both signs of A",
               "D = 4, h = 0.005, 150 amplitudes per family; circle: A > 0 expands, square: A < 0 collapses; no member changes class above |A| = 1e-3")
xm, ym = dg.axes(svg, X0, y, PW, PH, (1e-3, 1.0, "log"), (0.0, 12.0), "|A| (amplitude of the phi Gaussian)", "t of the first event (a)",
                 xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
pts = {k: {i: (xm(p[0]), ym(p[1])) for i, p in enumerate(v)} for k, v in data.items()}
dod = dg.dodge_markers(pts, step=6.0)
for (f, sgn), v in data.items():
    for i, p in enumerate(v):
        px, py = dod[(f, sgn)][i]
        dg.marker(svg, SHAPE[sgn], px, py, COL[f], f"{f}, A = {sgn * p[0]:+.6g}: {p[2]}, t = {p[1]:.4f}, E0 = {p[3]:.4g}")
dg.legend(svg, X0 + PW, y - 10, [(name, COL[f]) for f, name in FAMS])
top = data[("O", 1)][0]
dg.callout(svg, xm(top[0]), ym(top[1]), f"O, A = +1e-3: t = {top[1]:.2f} (the longest)", dx=40, dy=-26)

try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"second_window_graph.py at negative-mass {commit}", "map: second_window_map.csv (negative-mass-raw I42-rpi5/map.csv)"],
                     "runs on rpi5-ubuntu (aarch64, 4 cores, shared)", [], y + PH + 56, repo_url="https://github.com/nmoinvaz/negative-mass")
open(OUT, "w").write(svg.finish(height))
print("wrote", OUT)
