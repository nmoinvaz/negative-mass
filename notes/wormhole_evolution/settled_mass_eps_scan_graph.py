#!/usr/bin/env python3
"""Figure of #323: M - predicted at the held-out nine (N1 to N3, X1 to X3, Y1 to Y3) against the departure threshold eps, after refitting the frozen form over the fifteen at each eps (h = 0.005).
usage: python3 settled_mass_eps_scan_graph.py [OUT.svg]     (numbers from the same functions as settled_mass_eps_scan.py analyze; stored runs read from ~/Source/negative-mass-raw)
Lines run through the fine grid (eps = 1e-3 x 10^(k/8), post hoc); marks are the four declared eps. Panels: reference reading, WJ, and each with B0's reading at the same eps subtracted (#296's V3).
The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "settled_mass_eps_scan.svg")
sys.argv = ["x"]
import settled_mass_eps_scan as S         # noqa: E402

P, B0 = S.load("record")
fifteen = S.REFERENCE_NAMES
Mv = {p["name"]: p["M"] for p in P}
epss = tuple(sorted(set(S.GRID_FINE) | set(S.GRID)))
res = {}
for eps in epss:
    R, _, _ = S.reading_sets(P, B0, eps)
    for k in S.READ4:
        res[(eps, k)] = S.scan(R[k], Mv, fifteen, S.HELD)["res"]
print("reading  eps       " + "  ".join(S.HELD))
for k in S.READ4:
    for eps in S.GRID:
        print(f"{k:7s} {eps:8.4g}  " + "  ".join(f"{x:+.2e}" for x in res[(eps, k)]))

lim = 1.05 * max(float(np.max(np.abs(v))) for v in res.values())
lim = float(np.ceil(lim / 1e-4) * 1e-4)
svg = dg.Svg(780)
X0, PW, PH = 92, 600, 150
y = 28
titles = {"REF": "reference reading", "WJ": "WJ (member fitted jointly)", "REF-V3": "reference, B0's second-order part subtracted", "WJ-V3": "WJ, B0's second-order part subtracted"}
SH = ("circle", "square", "triangle")
colors = {"N": dg.SERIES[-1], "X": dg.SERIES[1], "Y": dg.SERIES[0]}
y1 = y
for k in S.READ4:
    y = dg.caption(svg, 16, y, f"M - predicted against the departure threshold: {titles[k]}", "h = 0.005; refit of the frozen form over the fifteen at each eps; dashed: the bar 6e-5; mark shape = member 1, 2, 3 of its group")
    dg.legend(svg, X0 + PW, y - 10, [("N1 to N3", colors["N"]), ("X1 to X3", colors["X"]), ("Y1 to Y3", colors["Y"])])
    xm, ym = dg.axes(svg, X0, y, PW, PH, (1e-3, 1e-2, "log"), (-lim, lim), "departure threshold eps", "M - predicted", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "0" if abs(v) < 1e-12 else f"{v * 1e4:+.0f}e-4")
    for s_ in (+6e-5, -6e-5):
        svg.add(f'<line x1="{X0}" y1="{ym(s_):.1f}" x2="{X0 + PW}" y2="{ym(s_):.1f}" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"><title>bar {s_:+.0e}</title></line>')
    svg.line(X0, ym(0.0), X0 + PW, ym(0.0), "#9aa0a6", 1)
    for q, nm in enumerate(S.HELD):
        G = nm[0]
        pts = " ".join(f"{xm(e_):.1f},{ym(res[(e_, k)][q]):.1f}" for e_ in epss)
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{colors[G]}" stroke-width="1.5" opacity="0.8"/>')
        for e_ in S.GRID:
            dg.marker(svg, SH[q % 3], xm(e_), ym(res[(e_, k)][q]), colors[G], f"{nm} under {k} at eps = {e_:g}: M - predicted = {res[(e_, k)][q]:+.2e}")
    y += PH + 56
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"settled_mass_eps_scan.py at negative-mass {commit}", "chain: #41 via #253", "member: #225 via #266", "speed: #267, #255", "refit: #295, frozen before the runs", "WJ: #314", "V3: #296"], dg.host_specs(),
                     ["marks are the declared eps (1e-3, 2e-3, 5e-3, 1e-2); the lines through the finer grid are post hoc"], y + 10, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
