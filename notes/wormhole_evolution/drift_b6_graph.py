#!/usr/bin/env python3
"""Figure of #325: the local drift speed of the D = 6 throat of family G against B, and its local exponent (nine B, h = 0.0025 and 0.00125).
usage: python3 drift_b6_graph.py [OUT.svg]     (records: negative-mass-raw I325-dh610 and I228-dh610, as drift_b6.py analyze reads them; OUT defaults to drift_b6.svg here)
The numbers are those of drift_b6.py's functions (load_all, entry_values, expo_table). The graph primitives are phase2/nonradial/data_graphs.py (the arriba graph-data skill's), unchanged."""
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))
import data_graphs as dg                  # noqa: E402
import drift_b6 as b                      # noqa: E402
import g_d6                               # noqa: E402
import throat_drift as td                 # noqa: E402

out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "drift_b6.svg")
g_d6.merged()
I2, _ = td.pulse_integrals(4)
ents = b.load_all(os.path.join(b.RAW325, "runs"), os.path.join(b.RAW228, "runs"))
Vs = {k: b.entry_values(e, I2) for k, e in sorted(ents.items())}
Bs = sorted({B for B, _ in Vs})
rows = b.expo_table(Vs, Bs)
HC = {1: dg.SERIES[0], 2: dg.SERIES[1]}       # h = 0.0025, 0.00125
HL = {1: "h = 0.0025", 2: "h = 0.00125"}

print("B      h        rdot(8)      rdot(10)     rdot_inf (converged)   t_L")
for (B, hk), V in sorted(Vs.items()):
    print(f"{B:<6g} {V['h']:<8g} {b.val(V, 'rd8'):<12.5g} {b.val(V, 'rd10'):<12.5g} {b.val(V, 'inf'):<22.5g} {V['tL']}")
print("B_a/B_b   alpha(rdot(8)) at the finest h  window  resolution  Richardson")
for r in rows:
    x = r["q"]["rd8"]
    print(f"{r['Bb']:g}-{r['Ba']:g}   {x['fine']:.3f} (hk {x['fhk']})   {x['win']:.3f}   {x['res']:+.3f}   {x['rich']:.3f}")

svg = dg.Svg(760)
X0, PW, PH = 86, 600, 230
y = 28
y = dg.caption(svg, 16, y, "Local drift speed of the throat radius against the normal amplitude B (D = 6, family G)",
               "dr_th/dtau at t = 8 where the pair is linear (|odd| <= 3e-4); diamonds: fitted rdot_inf where it converges. Through B = 0.04: B^2 dashed, B^3 dotted.")
xm, ym = dg.axes(svg, X0, y, PW, PH, (0.008, 0.26, "log"), (1e-4, 0.4, "log"), "normal amplitude B", "throat speed dr_th/dtau (a per proper time)",
                 xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
anc = b.val(Vs[(0.04, 2)], "rd8")
for p, dash in ((2, "5 4"), (3, "1.5 3")):
    Blo = max(0.008, 0.04 * (1e-4 / anc) ** (1 / p))              # the guide stays inside the frame (1e-4 to 0.4)
    Bhi = min(0.26, 0.04 * (0.4 / anc) ** (1 / p))
    pts = [(B, anc * (B / 0.04) ** p) for B in (Blo, Bhi)]
    svg.add(f'<polyline fill="none" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="{dash}" points="' + " ".join(f"{xm(B):.1f},{ym(v):.1f}" for B, v in pts) + '"/>')
for (B, hk), V in sorted(Vs.items()):
    v8 = b.val(V, "rd8")
    if v8 == v8:
        dg.marker(svg, "circle" if hk == 1 else "square", xm(B), ym(v8), HC[hk], f"B = {B:g}, {HL[hk]}: rdot(8) = {v8:.5g}")
    vi = b.val(V, "inf")
    if vi == vi:
        dg.marker(svg, "diamond", xm(B), ym(vi), dg.SERIES[2], f"B = {B:g}, {HL[hk]}: fitted rdot_inf = {vi:.5g}")
dg.legend(svg, X0 + PW, y - 10, [("rdot(8), h = 0.0025", HC[1]), ("rdot(8), h = 0.00125", HC[2]), ("fitted rdot_inf", dg.SERIES[2])])
y1 = y + PH + 66
y = dg.caption(svg, 16, y1, "Local exponent of the speed, a ~ B^alpha between neighbouring B",
               "rdot(8) at the finest h; bars: window plus resolution part. Band: the linear response's B^2 (1.8 to 2.3). Dotted: 3.16 (D = 5, #255).")
xm2, ym2 = dg.axes(svg, X0, y, PW, PH, (0.008, 0.26, "log"), (0.5, 3.5), "geometric mean of the two B", "exponent alpha of rdot(8)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
lo, hi = b.C["alpha_lin"]
svg.add(f'<rect x="{X0}" y="{ym2(hi):.1f}" width="{PW}" height="{ym2(lo) - ym2(hi):.1f}" fill="{dg.SERIES[2]}" fill-opacity="0.12"/>')
svg.add(f'<line x1="{X0}" y1="{ym2(3.16):.1f}" x2="{X0 + PW}" y2="{ym2(3.16):.1f}" stroke="{dg.INK_SOFT}" stroke-width="1" stroke-dasharray="1.5 3"/>')
for r in rows:
    x = r["q"]["rd8"]
    if x["fhk"] is None:
        continue
    xg = math.sqrt(r["Ba"] * r["Bb"])
    err = (0.0 if x["win"] != x["win"] else x["win"]) + (0.0 if x["res"] != x["res"] else abs(x["res"]))
    if err > 0:
        svg.line(xm2(xg), ym2(x["fine"] - err), xm2(xg), ym2(x["fine"] + err), dg.INK, 1.5)
    dg.marker(svg, "circle" if x["fhk"] == 1 else "square", xm2(xg), ym2(x["fine"]), HC[x["fhk"]], f"B {r['Bb']:g} to {r['Ba']:g}: alpha = {x['fine']:.3f} ({HL[x['fhk']]}); window {x['win']:.3f}, resolution {x['res']:+.3f}")
    if x["rich"] == x["rich"]:
        dg.marker(svg, "diamond", xm2(xg), ym2(x["rich"]), dg.SERIES[2], f"B {r['Bb']:g} to {r['Ba']:g}: Richardson alpha = {x['rich']:.3f}")
dg.legend(svg, X0 + PW, y - 10, [("h = 0.0025", HC[1]), ("h = 0.00125", HC[2]), ("Richardson", dg.SERIES[2])])
try:
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
except (subprocess.SubprocessError, OSError):
    commit = "?"
height = dg.footnote(svg, [f"drift_b6_graph.py at negative-mass {commit}", "pairs: g_d6.py drift stall (#228, #325), p*_h to 1e-12", "linear band: #272, ellis_spectrum.py at n = 4"],
                     dg.host_specs(), ["rdot(10) and rdot(12) are outside the linear window of the pair at B <= 0.04 (declared, README of I325-dh610)"],
                     y1 + PH + 100, repo_url="https://github.com/nmoinvaz/negative-mass")
open(out, "w").write(svg.finish(height))
print("wrote", out)
