#!/usr/bin/env python3
"""Figure of #318: the second-order part of the departure reading at seven members against B = 0's, and the first-order mode of e12.
usage: python3 settled_mass_second_graph.py RAW [OUT.svg]     (numbers from the same functions as settled_mass_second.py analyze; RAW = negative-mass-raw/I318-mac)
The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import io
import os
import sys
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402
raw = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "settled_mass_second.svg")
sys.argv = ["x"]
import settled_mass_second as S           # noqa: E402

d0 = S.d_b0()
rows = []
for n in S.NAMES:
    d = S.diff(S.newpair(raw, n), S.stored(n))
    rows.append((n, d, S.ratios(d, d0)))
pr = S.parse296()
with redirect_stdout(io.StringIO()):
    p1 = S.part1(pr)
need_v, need_r = S.NEED_V, S.NEED_R
print("member    gamma_1   rho_r(A)  rho_r(B)  rho_v   (needed rho_v / rho_r at X1-X3: 1.19/2.05, 1.41/3.2, 1.44/3.3)")
for n, d, q in rows:
    print(f"{n:<8} {d['s']['g1']:.5f}   {q['rr']:.4f}   {q['rf']:.4f}   {q['rv']:.4f}")
print("part 1 (S at e12, x1e-6): " + ", ".join(f"{k} {v * 1e6:+.0f}" for k, v in p1["S_pa"].items()) + "; crossing times: " + ", ".join(f"{k} {v * 1e6:+.0f}" for k, v in p1["life"]["S"].items()))

svg = dg.Svg(760)
X0, PW, PH = 86, 600, 190
y = 28
y = dg.caption(svg, 16, y, "The second-order part of the reading at seven members against B = 0's",
               "h = 0.005; ratio = (new pair at delta = 1e-9 read at eps = 1e-3) - (stored pair at 1e-8 read at 1e-2) over B = 0's difference; lines: 10 %; A: the reader as is, B: r_th on the locus's grid")
xm, ym = dg.axes(svg, X0, y, PW, PH, (-0.5, 6.5), (0.85, 1.10), "member", "ratio to B = 0's", xfmt=lambda v: "", yfmt=lambda v: f"{v:.2f}")
for j, (n, d, q) in enumerate(rows):
    svg.text(xm(j), y + PH + 16, f"{n}", size=12, anchor="middle")
    svg.text(xm(j), y + PH + 30, f"g1 {d['s']['g1']:.3f}", size=10, anchor="middle")
for v in (0.9, 1.1):
    svg.line(X0, ym(v), X0 + PW, ym(v), dg.SERIES[-1], 1)
svg.line(X0, ym(1.0), X0 + PW, ym(1.0), "#9aa0a6", 1)
for j, (n, d, q) in enumerate(rows):
    dg.marker(svg, "circle", xm(j) - 12, ym(q["rv"]), dg.SERIES[0], f"{n}: rdot_th ratio {q['rv']:.4f}")
    dg.marker(svg, "square", xm(j), ym(q["rr"]), dg.SERIES[1], f"{n}: r_th ratio, reader as is (A) {q['rr']:.4f}")
    dg.marker(svg, "triangle", xm(j) + 12, ym(q["rf"]), dg.SERIES[2], f"{n}: r_th ratio on the locus's grid (B) {q['rf']:.4f}")
dg.legend(svg, X0 + PW, y - 10, [("rdot_th", dg.SERIES[0]), ("r_th, A", dg.SERIES[1]), ("r_th, B", dg.SERIES[2])])

y1 = y + PH + 70
y = dg.caption(svg, 16, y1, "At X1 to X3: the ratio of rdot_th's part measured, and the ratio that would close #317's miss",
               "needed = 1 + residual / (r_th' c |B = 0's part|) in V3's frozen fit; the measured ratio is 1.00 to 1.01")
xm2, ym2 = dg.axes(svg, X0, y, PW, 150, (-0.5, 2.5), (0.95, 1.5), "member", "ratio of rdot_th's part to B = 0's", xfmt=lambda v: ("X1", "X2", "X3")[int(round(v))] if abs(v - round(v)) < 1e-9 and 0 <= round(v) < 3 else "",
                   yfmt=lambda v: f"{v:.2f}")
svg.line(X0, ym2(1.0), X0 + PW, ym2(1.0), "#9aa0a6", 1)
for k in range(3):
    q = rows[4 + k][2]
    dg.marker(svg, "circle", xm2(k) - 8, ym2(q["rv"]), dg.SERIES[0], f"X{k + 1}: measured {q['rv']:.4f}")
    dg.marker(svg, "diamond", xm2(k) + 8, ym2(need_v[k]), dg.SERIES[3], f"X{k + 1}: needed to close the miss {need_v[k]}")
dg.legend(svg, X0 + PW, y - 10, [("measured", dg.SERIES[0]), ("needed", dg.SERIES[3])])

y2 = y + 150 + 70
y = dg.caption(svg, 16, y2, "Part 1: the shift of e12's residual predicted from the first-order mode in the pair's mean",
               "S = change of M - predicted at eps = 1e-2 (x1e-6); target +374e-6 and its factor 2 (lines); PA: stored bisections, LIFE: crossing times of the two sides (post hoc)")
labels = [("PA1", p1["S_pa"]["PA1"]), ("PA2s", p1["S_pa"]["PA2s"]), ("PA2b", p1["S_pa"]["PA2b"])] + [(k.split("(")[1].rstrip(")"), v) for k, v in p1["life"]["S"].items()]
xm3, ym3 = dg.axes(svg, X0, y, PW, 150, (-0.5, len(labels) - 0.5), (-500e-6, 800e-6), "predictor", "S at e12", xfmt=lambda v: "", yfmt=lambda v: f"{v * 1e6:+.0f}e-6")
for j, (lab, v) in enumerate(labels):
    svg.text(xm3(j), y + 150 + 16, lab, size=11, anchor="middle")
for v in (187e-6, 748e-6):
    svg.line(X0, ym3(v), X0 + PW, ym3(v), dg.SERIES[-1], 1)
svg.line(X0, ym3(374e-6), X0 + PW, ym3(374e-6), "#9aa0a6", 1)
svg.line(X0, ym3(0.0), X0 + PW, ym3(0.0), "#9aa0a6", 1)
for j, (lab, v) in enumerate(labels):
    dg.marker(svg, "circle", xm3(j), ym3(v), dg.SERIES[0 if j < 3 else 1], f"{lab}: S = {v * 1e6:+.1f}e-6")
dg.legend(svg, X0 + PW, y - 10, [("stored bisections", dg.SERIES[0]), ("crossing times", dg.SERIES[1])])
import subprocess
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"settled_mass_second.py at negative-mass {commit}", "readings: #266, #267 via #296", "V3 fit: #317 (frozen_v3.json)", "bisections: #267, #253"], dg.host_specs(),
                     [f"the largest |ratio - 1| of rdot_th is {max(abs(q['rv'] - 1) for _, _, q in rows):.1e}; r_th (A) reaches {min(q['rr'] for _, _, q in rows):.3f} at X3, from the reader's linear interpolation of the rows"],
                     y + 150 + 36, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
