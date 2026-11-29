#!/usr/bin/env python3
"""Figure of #437: RD6 and |diff/u_V| of #379's reduction against the cutoff V, for four grid orders N.
usage: python3 omega7_g9_followups_437_graph.py --raw=DIR [OUT.svg]
Reads DIR/run_02_stage2.log (the stage-2 run of record, raw I437-mac): the scan lines `N n V v at 140 digits: RD6 r, diff/u_V d` and the
`N 40 V v at 200 digits: ... E2_ind e` lines. The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402

args = [a for a in sys.argv[1:] if not a.startswith("--")]
raw = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--raw=")), os.path.expanduser("~/Source/negative-mass-raw/I437-mac"))
out = args[0] if args else os.path.join(HERE, "omega7_g9_followups_437_rd6.svg")
text = open(os.path.join(raw, "run_02_stage2.log")).read()
scan = {}
for n, v, r, d in re.findall(r"^\s+N (\d+) V (\d+) at 140 digits: RD6 (-?[\d.]+), diff/u_V (\S+) ", text, re.M):
    scan.setdefault(int(n), {})[int(v)] = (max(float(r), 0.0), abs(float(d)))
tail = {int(v): float(e) for v, e in re.findall(r"^\s+N 40 V (\d+) at 200 digits: diff \S+, E2_grid \S+, E2_ind (\S+),", text, re.M)}
NS = sorted(scan)
VS = sorted(scan[NS[0]])
SHAPE = ["circle", "square", "diamond", "triangle"]
u = lambda v: math.sqrt(math.expm1(v * v))
lg = lambda d: math.log10(max(d, 1e-155))
print("N, V: RD6, |diff/u_V|")
for n in NS:
    for v in VS:
        print(f"  {n:3d} {v:3d}: {scan[n][v][0]:6.2f}  {scan[n][v][1]:.3e}")
print("honest tail E2_ind/u_V:", ", ".join(f"V {v}: {e / u(v):.3e}" for v, e in sorted(tail.items())))

svg = dg.Svg(760)
X0, PW, PH = 92, 560, 230
y = 28
y = dg.caption(svg, 16, y, "RD6 against the cutoff V: the shortfall at V >= 18 falls with the grid order",
               "RD6 = smaller of the digits at Omega_7 = 0, 1/2; 140 digits, w = 1/2, N nodes per panel. Dashed: 30 digits (NS2's bar).")
xm, ym = dg.axes(svg, X0, y, PW, PH, (13, 25), (0, 60), "cutoff V", "RD6 (digits)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
svg.add(f'<line x1="{X0}" y1="{ym(30):.1f}" x2="{X0 + PW}" y2="{ym(30):.1f}" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
for i, n in enumerate(NS):
    pts = " ".join(f"{xm(v):.1f},{ym(scan[n][v][0]):.1f}" for v in VS)
    svg.add(f'<polyline fill="none" stroke="{dg.SERIES[i]}" stroke-width="1.5" points="{pts}"/>')
pa = dg.dodge_markers({i: {v: (xm(v), ym(scan[n][v][0])) for v in VS} for i, n in enumerate(NS)}, step=7.0)
for i, n in enumerate(NS):
    for v in VS:
        dg.marker(svg, SHAPE[i], pa[i][v][0], pa[i][v][1], dg.SERIES[i], f"N {n}, V {v}: RD6 {scan[n][v][0]:.2f}")
dg.legend(svg, X0 + PW, y - 10, [(f"N {n}", dg.SERIES[i]) for i, n in enumerate(NS)])
dg.callout(svg, xm(18), ym(scan[40][18][0]), f"{scan[40][18][0]:.1f}: #379's shortfall (N 40, V 18)", dx=-60, dy=78)
dg.better_hint(svg, X0, y, PW, PH, "right", label="more digits")

y1 = y + PH + 70
y = dg.caption(svg, 16, y1, "The floor |diff/u_V| against V: the grid's end-integral error, then the tail",
               "u_V = sqrt(e^(V^2) - 1). Cross: the independent tail E2_ind/u_V (200 digits).")
xm2, ym2 = dg.axes(svg, X0, y, PW, PH, (13, 25), (-155, -60), "cutoff V", "log10 |diff/u_V|", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for i, n in enumerate(NS):
    pts = " ".join(f"{xm2(v):.1f},{ym2(lg(scan[n][v][1])):.1f}" for v in VS)
    svg.add(f'<polyline fill="none" stroke="{dg.SERIES[i]}" stroke-width="1.5" points="{pts}"/>')
pb = dg.dodge_markers({i: {v: (xm2(v), ym2(lg(scan[n][v][1]))) for v in VS} for i, n in enumerate(NS)}, step=7.0)
for i, n in enumerate(NS):
    for v in VS:
        dg.marker(svg, SHAPE[i], pb[i][v][0], pb[i][v][1], dg.SERIES[i], f"N {n}, V {v}: |diff/u_V| {scan[n][v][1]:.3e}")
for v, e in sorted(tail.items()):
    dg.marker(svg, "cross", xm2(v), ym2(lg(e / u(v))), dg.SERIES[-1], f"E2_ind/u_V at V {v}: {e / u(v):.3e}")
dg.callout(svg, xm2(18), ym2(lg(tail[18] / u(18))), f"{tail[18] / u(18):.1e}: the tail at V 18", dx=-70, dy=40)
dg.better_hint(svg, X0, y, PW, PH, "right", label="smaller floor", reverse=True)
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"omega7_g9_followups_437_graph.py at negative-mass {commit}", "run_02_stage2.log (raw I437-mac), omega7_g9_followups_437_s2.py"],
                     dg.host_specs(), [], y1 + PH + 100, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
