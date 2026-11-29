#!/usr/bin/env python3
"""Figure of #324 (departure_lifetime.md): the slope of the departure-time lifetime against r_th(tau_dep)/W, and its deviation, in windows of two decades, D = 4, 5, 6.

    python3 departure_lifetime_graph.py [RAW [OUT.svg]]

RAW is the negative-mass-raw clone (default ~/Source/negative-mass-raw); it reads I324-dh610/runs/pairs (the pairs of record) and the stored pairs of #225, #228 and #255 through
departure_lifetime.py's own reader (the windows of `analyze`, eps = 0.1, the finest h of each D). OUT defaults to departure_lifetime.svg beside this file. Drawing primitives:
phase2/nonradial/data_graphs.py (the arriba graph-data skill's, unchanged). Prints the plotted numbers.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg  # noqa: E402
import departure_lifetime as dl  # noqa: E402

RAW = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Source/negative-mass-raw")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "departure_lifetime.svg")

S = dl.load_records(os.path.join(RAW, "I324-dh610", "runs", "pairs"), dl.HKS_REC)
FIN = {D: dl.finest(S, D) for D in (4, 5, 6)}
COL = {4: dg.SERIES[0], 5: dg.SERIES[1], 6: dg.SERIES[2]}
SHAPE = {True: "square", False: "circle"}
NAME = {True: "deviation eps r_th (REL)", False: "deviation eps (ABS)"}

print("D  h          definition  window  slope    r_th/W   slope/(r_th/W) - 1")
for D, R in FIN.items():
    for rel in (True, False):
        for x in R["ws"][(dl.CRIT["eps_ref"], rel)]:
            if x["ok"]:
                print(f"{D}  {R['h']:<9g}  {'REL' if rel else 'ABS'}         e {x['a']:g}-{x['b']:g}  {x['slope']:.4f}  {x['Rw']:.4f}  {dg.fmt_pct(100 * x['rel'])}")

svg = dg.Svg(760)
X0, PW, PH = 86, 600, 230
y = 28
y = dg.caption(svg, 16, y, "Slope of the departure time against the throat's own e-fold",
               "windows of two decades, e = 3-5 to 9-11, eps = 0.1, finest h; line: equality; square: eps r_th (the issue), circle: eps (#228)")
xm, ym = dg.axes(svg, X0, y, PW, PH, (0.5, 1.1), (0.5, 1.1), "r_th(tau_dep)/W (a)", "dtau_dep/dln(1/delta) (a)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
svg.line(xm(0.5), ym(0.5), xm(1.1), ym(1.1), dg.INK_SOFT, 1.5)
pts = {(D, rel): [(xm(x["Rw"]), ym(x["slope"])) for x in FIN[D]["ws"][(dl.CRIT["eps_ref"], rel)] if x["ok"]] for D in FIN for rel in (True, False)}
keys = list(pts)
dod = dg.dodge_markers({k: dict(enumerate(v)) for k, v in pts.items()}, step=7.0)
for D, R in FIN.items():
    for rel in (True, False):
        ws = [x for x in R["ws"][(dl.CRIT["eps_ref"], rel)] if x["ok"]]
        for i, x in enumerate(ws):
            px, py = dod[(D, rel)][i]
            dg.marker(svg, SHAPE[rel], px, py, COL[D], f"D = {D}, {NAME[rel]}, e {x['a']:g}-{x['b']:g}: slope {x['slope']:.4f}, r_th/W {x['Rw']:.4f} ({dg.fmt_pct(100 * x['rel'])})")
dg.legend(svg, X0 + PW, y - 10, [("D = 4", COL[4]), ("D = 5", COL[5]), ("D = 6", COL[6])])
w6 = [x for x in FIN[6]["ws"][(dl.CRIT["eps_ref"], True)] if x["ok"]][3]
dg.callout(svg, xm(w6["Rw"]), ym(w6["slope"]), f"D = 6, eps r_th: {dg.fmt_pct(100 * w6['rel'])}", dx=-120, dy=-34)

y1 = y + PH + 78
y = dg.caption(svg, 16, y1, "Deviation of that slope from r_th/W",
               "bars: +-2 %; D = 6, e = 9-11: uncertain by 0.8 % (the new pair's mean radius, B2 against B); square eps r_th, circle eps")
xm2, ym2 = dg.axes(svg, X0, y, PW, PH, (2.5, 9.5), (-3.0, 7.0), "window start e = log10(1/delta) (windows [e, e + 2])", "slope / (r_th/W) - 1 (%)",
                   xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for bar in (-2.0, 2.0):
    svg.line(xm2(2.5), ym2(bar), xm2(9.5), ym2(bar), dg.INK, 1)
pts2 = {(D, rel): {x["a"]: (xm2(x["a"]), ym2(100 * x["rel"])) for x in FIN[D]["ws"][(dl.CRIT["eps_ref"], rel)] if x["ok"]} for D in FIN for rel in (True, False)}
dod2 = dg.dodge_markers(pts2, step=7.0)
for D, R in FIN.items():
    for rel in (True, False):
        for x in R["ws"][(dl.CRIT["eps_ref"], rel)]:
            if x["ok"]:
                px, py = dod2[(D, rel)][x["a"]]
                dg.marker(svg, SHAPE[rel], px, py, COL[D], f"D = {D}, {NAME[rel]}, e {x['a']:g}-{x['b']:g}: {dg.fmt_pct(100 * x['rel'])}")
dg.legend(svg, X0 + PW, y - 10, [("D = 4", COL[4]), ("D = 5", COL[5]), ("D = 6", COL[6])])
a6 = [x for x in FIN[6]["ws"][(dl.CRIT["eps_ref"], False)] if x["ok"]][-1]
dg.callout(svg, xm2(a6["a"]), ym2(100 * a6["rel"]), f"D = 6, eps: {dg.fmt_pct(100 * a6['rel'])}", dx=-80, dy=-46)
r6 = [x for x in FIN[6]["ws"][(dl.CRIT["eps_ref"], True)] if x["ok"]][3]
dg.callout(svg, xm2(r6["a"]), ym2(100 * r6["rel"]), f"D = 6, eps r_th: {dg.fmt_pct(100 * r6['rel'])}", dx=60, dy=-6)

try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
raw_commit = subprocess.run(["git", "-C", RAW, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "?"
height = dg.footnote(svg, [f"departure_lifetime_graph.py at negative-mass {commit}", f"pairs: negative-mass-raw I324-dh610 ({raw_commit}), I225-dh610, I228-dh610, I255-dh610"],
                     "runs on dh610-fedora (Fedora, 20 threads, shared)",
                     ["D = 6: REL fails the 2 % bar in every window; ABS in the last three; see departure_lifetime.md"],
                     y1 + PH + 96, repo_url="https://github.com/nmoinvaz/negative-mass")
open(OUT, "w").write(svg.finish(height))
print("wrote", OUT)
