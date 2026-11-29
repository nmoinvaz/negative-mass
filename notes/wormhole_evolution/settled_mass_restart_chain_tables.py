#!/usr/bin/env python3
"""Tables for the note of #387 (reports, gating nothing): the headline residuals at both h, the arms against each other, the number of pair reads and the miss of the first delta',
the run times, and least-squares lines through M(r_th). usage: settled_mass_restart_chain_tables.py --raw=<negative-mass-raw>/I387-mac [--hs=0.01,0.005]"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
raw = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--raw=")][0]
hs = tuple(float(x) for x in ([a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--hs=")] or ["0.01,0.005"])[0].split(","))
sys.argv = ["x"]
import settled_mass_restart_chain as ch  # noqa: E402

P = ch.CRIT
M = ch.load_members(raw, hs)
refs = {h: ch.ref267(h) for h in hs}
GATE = (26.0, 30.0, 34.0, 38.0)


def resid(h, m):
    return m["plat1"] - refs[h]["M"] - P["slope"] * (m["r_th"] - refs[h]["r_th"])


print("== The issue's test, grid arm: residual M - [M(1e-12) + 0.277 (r_th - r_th(1e-12))] (bar 6e-5)")
print("  t_dep   " + "   ".join(f"h = {h:<6g} r_th(t_dep)  M          residual   issue-literal" for h in hs) + "   verdict")
for t in GATE:
    cells, ok = [], True
    for h in hs:
        m = M[(h, "grid", t)]
        r = resid(h, m)
        lit = m["plat1"] - refs[h]["M"] - P["slope"] * (m["r_th"] - P["r_ref_issue"])
        ok &= abs(r) <= P["bar_pred"]
        cells.append(f"{m['r_th']:.6f}       {m['plat1']:.6f}  {r:+.2e}  {lit:+.2e}      ")
    print(f"  {t:5g}   " + "   ".join(cells) + ("met" if ok else "NOT met"))
print("\n== References (#267's e12 at the same h): " + "; ".join(f"h = {h:g}: t_dep {refs[h]['t_dep']:.3f}, r_th {refs[h]['r_th']:.6f}, M {refs[h]['M']:.6f}" for h in hs))

print("\n== Arms: resolve minus grid, M and r_th (gating members; the resolve arm at 38 is post hoc)")
for h in hs:
    print(f"  h = {h:g}: " + ", ".join(f"t = {t:g}: dM {M[(h, 'resolve', t)]['plat1'] - M[(h, 'grid', t)]['plat1']:+.1e}, dr {M[(h, 'resolve', t)]['r_th'] - M[(h, 'grid', t)]['r_th']:+.1e}" for t in GATE))

print("\n== h-difference of the plateau (0.01 minus 0.005) and of r_th(t_dep), grid arm, all t_dep")
if len(hs) == 2:
    for t in sorted(list(P["t_gate"]) + list(P["t_sup"])):
        a, b = M[(hs[0], "grid", t)], M[(hs[1], "grid", t)]
        print(f"  t_dep {t:5g}: dM {a['plat1'] - b['plat1']:+.2e}, dr_th {a['r_th'] - b['r_th']:+.2e}, residuals {resid(hs[0], a):+.2e} / {resid(hs[1], b):+.2e}")

print("\n== Pair reads to the target, and the first delta' (from #284's final bracket) against the converged one")
for h in hs:
    for arm in ("grid", "resolve"):
        reads, miss = [], []
        for t in list(P["t_gate"]) + list(P["t_sup"]):
            m = M[(h, arm, t)]
            reads.append(len(m["iters"]))
            miss.append(m["iters"][0]["t_dep"] - t)
        print(f"  h = {h:g}, {arm}: reads {min(reads)} .. {max(reads)}; first-guess t_dep - target: " + ", ".join(f"{x:+.2f}" for x in miss))

print("\n== Run time per member (s) and the chain's columns / levels (grid arm)")
for h in hs:
    ss = [M[(h, "grid", t)]["secs"] for t in GATE]
    print(f"  h = {h:g}: " + ", ".join(f"t = {t:g}: {s:.0f} s ({M[(h, 'grid', t)]['cols']} columns, {M[(h, 'grid', t)]['levels']} levels)" for t, s in zip(GATE, ss)))

print("\n== Least-squares line M = a + b r_th over the restart members t_dep = 26 .. 38 (grid arm; post hoc), and the mean dM/dt_dep")
for h in hs:
    r = np.array([M[(h, "grid", t)]["r_th"] for t in GATE])
    y = np.array([M[(h, "grid", t)]["plat1"] for t in GATE])
    b_, a_ = np.polyfit(r, y, 1)
    pr = np.array([M[(h, "grid", t)]["r_th"] for t in sorted(P["t_gate"] + P["t_sup"]) if t >= 26.0])
    py = np.array([M[(h, "grid", t)]["plat1"] for t in sorted(P["t_gate"] + P["t_sup"]) if t >= 26.0])
    b2, a2 = np.polyfit(pr, py, 1)
    td_ = np.array([M[(h, "grid", t)]["t_dep"] for t in sorted(P["t_gate"] + P["t_sup"]) if t >= 26.0])
    c3 = np.polyfit(td_, py, 1)
    print(f"  h = {h:g}: slope {b_:.4f} (the four t_dep), {b2:.4f} (t_dep = 26 .. 38, seven members); dM/dt_dep {c3[0]:.3e} per unit t, i.e. {2 * c3[0]:.2e} per decade of delta; the line's rms {np.sqrt(np.mean((np.polyval([b2, a2], pr) - py) ** 2)):.1e}")
    print(f"    extending the last local slope ({(M[(h, 'grid', 38.0)]['plat1'] - M[(h, 'grid', 36.0)]['plat1']) / (M[(h, 'grid', 38.0)]['r_th'] - M[(h, 'grid', 36.0)]['r_th']):.4f}) to r_th = 1.0344 (#284's pair at t = 40): M = {M[(h, 'grid', 38.0)]['plat1'] + (M[(h, 'grid', 38.0)]['plat1'] - M[(h, 'grid', 36.0)]['plat1']) / (M[(h, 'grid', 38.0)]['r_th'] - M[(h, 'grid', 36.0)]['r_th']) * (1.0344 - M[(h, 'grid', 38.0)]['r_th']):.5f} (an extrapolation, not measured); #284's 0.245 is the 0.277 line at r_th = 1.0344: {refs[h]['M'] + P['slope'] * (1.0344 - refs[h]['r_th']):.5f}")
