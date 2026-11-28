#!/usr/bin/env python3
"""Figure of #342: the frozen V3 prediction's miss at the twelve held-out members against leverage in V3's design, and the four frozen predictors at the two routes of leverage 0.1 to 0.8 (Y of #313 and
the new route Z), h = 0.005.
usage: python3 settled_mass_route6_graph.py [RAWDIR [OUT.svg]]     (RAWDIR defaults to ~/Source/negative-mass-raw/I342-mac, OUT to settled_mass_route6.svg here; numbers from the same functions as
settled_mass_route6.py analyze)
The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402
raw = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Source/negative-mass-raw/I342-mac")
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "settled_mass_route6.svg")
sys.argv = ["x"]
import settled_mass_route6 as s6          # noqa: E402

bl, E, r = s6.bl, s6.E, s6.r
fz = json.load(open(s6.FROZEN))
fits = {k: s6.fit_dict(k, fz) for k in s6.PRED_KEYS}
rt = fz["route"]
points = tuple((nm, (B, rt["xc"], rt["w"]), tg) for nm, B, tg in zip(s6.NEWNAMES, rt["B"], rt["targets"]))
names = s6.NEWNAMES
for nm, spec, _ in points:
    for h in s6.H2:
        E._E[(nm, h)] = r.load_point(os.path.join(raw, "runs"), spec, h)
bl.seed_x()
ynames = s6.stored_Y()
held = E.THREE + bl.XN + ynames + names
P1 = {n: E.read(n, s6.EPS_A) for n in held}
P2 = {n: E.read(n, s6.EPS_B) for n in held}
Pv_tr, G, train = s6.v3_design()
_, _, dr, dv = s6.v3_offsets()
L, _ = bl.leverage({**Pv_tr, **bl.apply_offsets(P2, dr, dv)}, train, held)
res = {k: bl.resid(fits[k], P2 if fits[k]["eps"] == s6.EPS_B else P1, held)[0] for k in s6.PRED_KEYS}
print("member  leverage | " + "  ".join(f"{k:>10s}" for k in s6.PRED_KEYS))
for i, n in enumerate(held):
    print(f"{n:6s}  {L[i]:.3f}    | " + "  ".join(f"{res[k][i]:+.3e}" for k in s6.PRED_KEYS))

svg = dg.Svg(760)
X0, PW, PH = 86, 600, 190
ROUTE = {"N": dg.SERIES[0], "X": dg.SERIES[1], "Y": dg.SERIES[2], "Z": dg.SERIES[3]}
LEG = [("#295 N", ROUTE["N"]), ("#305 X", ROUTE["X"]), ("#313 Y", ROUTE["Y"]), ("Z (new)", ROUTE["Z"])]
y = 28
y = dg.caption(svg, 16, y, "V3's miss at the twelve held-out members, against leverage in V3's design",
               "h = 0.005; V3 (eps = 1e-2, B = 0's offsets subtracted) frozen over fourteen members; grey lines: bar 6e-5; vertical: the fitted maximum 0.415 and L = 1")
xm0, ym = dg.axes(svg, X0, y, PW, PH, (0.0, 1.95), (-1.0e-4, 1.0e-4), "sqrt of the leverage L = a^T (A^T A)^-1 a", "M - predicted (V3)", xfmt=lambda v: f"{v:.1f}", yfmt=lambda v: f"{v:+.0e}")
xm = lambda lv: xm0(np.sqrt(lv))          # noqa: E731
for s_ in (+6e-5, -6e-5):
    svg.line(X0, ym(s_), X0 + PW, ym(s_), dg.SERIES[-1], 1)
svg.line(X0, ym(0.0), X0 + PW, ym(0.0), "#9aa0a6", 1)
for lv in (0.415, 1.0):
    svg.line(xm(lv), y, xm(lv), y + PH, "#c8ccd0", 1)
for i, n in enumerate(held):
    col = ROUTE[n[0]]
    dg.marker(svg, "circle", xm(L[i]), ym(res["V3"][i]), col, f"{n}: leverage {L[i]:.3f}, M - V3 = {res['V3'][i]:+.2e}")
    if n[0] in "XZ" or n in ("Y3",):
        svg.text(xm(L[i]) + 9, ym(res["V3"][i]) + 4, n, size=11)
dg.legend(svg, X0 + PW, y - 10, LEG)
svg.text(xm(1.0) + 4, y + 12, "L = 1", size=10)

y1 = y + PH + 80
y = dg.caption(svg, 16, y1, "The four frozen predictors at the two routes of leverage 0.1 to 0.8",
               "h = 0.005; Y (#313, stored) and Z (new): M - predicted; V3 at eps = 1e-2, the three triples at eps = 1e-3; grey lines: bar 6e-5")
xm2, ym2 = dg.axes(svg, X0, y, PW, PH, (-0.6, 5.6), (-8e-5, 8e-5), "member (leverage in V3's design)", "M - predicted", xfmt=lambda v: "", yfmt=lambda v: f"{v:+.0e}")
for s_ in (+6e-5, -6e-5):
    svg.line(X0, ym2(s_), X0 + PW, ym2(s_), dg.SERIES[-1], 1)
svg.line(X0, ym2(0.0), X0 + PW, ym2(0.0), "#9aa0a6", 1)
SHAPE = {"V3": "circle", "ALL24": "square", "ALL23": "diamond", "P15": "triangle"}
COL = {"V3": dg.SERIES[0], "ALL24": dg.SERIES[1], "ALL23": dg.SERIES[2], "P15": dg.SERIES[3]}
sel = list(ynames) + list(names)
for j, n in enumerate(sel):
    i = held.index(n)
    cx = xm2(j)
    svg.text(cx, y + PH + 15, f"{n}  (L {L[i]:.2f})", size=11, anchor="middle", fill=dg.INK)
    for q, k in enumerate(s6.PRED_KEYS):
        dg.marker(svg, SHAPE[k], cx + (q - 1.5) * 14, ym2(res[k][i]), COL[k], f"{n}, {s6.PRED_LABEL[k]}: M - predicted = {res[k][i]:+.2e}")
dg.legend(svg, X0 + PW, y - 10, [(lab, COL[k]) for k, lab in (("V3", "V3"), ("ALL24", "ALL 24"), ("ALL23", "ALL 23"), ("P15", "fifteen's P4"))])
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
warn = []
for i, n in enumerate(held):
    if n not in names:
        continue
    dM = abs(E.read(n, s6.EPS_A, 0.01)["M"] - P1[n]["M"])
    for k in s6.PRED_KEYS:
        margin = 6e-5 - abs(res[k][i])
        if margin < dM:
            warn.append(f"{n}, {k}: the margin to the bar ({margin:.1e}) is smaller than M's change between h = 0.01 and 0.005 ({dM:.1e})")
height = dg.footnote(svg, [f"settled_mass_route6.py at negative-mass {commit}", "frozen file I342-mac f132e58c", "V3: #317", "triples: #343, #295", "chain: #41, member: #225, speed: #267"], dg.host_specs(),
                     warn, y1 + PH + 100, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
