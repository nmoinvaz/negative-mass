#!/usr/bin/env python3
"""Tables of #396 from analysis_real.json: M = r_AH / 2 of the last trapped stretch of family G at the start, maximum and end, the log fit, the declared error bars
(the O(h^2) bar of the reader on planted Schwarzschild, the h difference, the X difference) and the sliding-window slopes.
usage: python3 settled_mass_prompt_gap_table.py ~/Source/negative-mass-raw/I396-mac/analysis_real.json  > settled_mass_prompt_gap_table_output.txt
Pure arithmetic on the stored analysis; imports bar_r from settled_mass_prompt_gap.py."""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import settled_mass_prompt_gap as GAP                       # noqa: E402

G = json.load(open(sys.argv[1]))["grids"]
NAMES = list(G)


def short(n):
    g = G[n]
    return f"B {g['B']:g} h {g['h']:g} X {g['X']:g}"


def arr(g, k):
    return np.asarray(g[k], float)


print("A. M = r_AH / 2 at the start, maximum and end of the last trapped stretch, at the smallest included d (r_AH = 2 M)")
print(f"{'series':<20s}{'n':>4s}{'RC':>4s}{'LTd':>4s}{'d_lo':>10s}{'d_hi':>10s}{'M_start':>9s}{'M_max':>9s}{'M_end':>9s}{'r_AH max':>9s}{'min M_max':>10s}{'at d':>10s}")
for n in NAMES:
    g = G[n]
    d = arr(g, "d")
    i = int(np.argmin(d))
    lab = g["label"]
    mx = arr(g, "M_max")
    j = int(np.argmin(mx))
    print(f"{short(n):<20s}{len(d):4d}{lab.count('RC'):4d}{lab.count('LTd'):4d}{d[i]:10.2e}{d.max():10.2e}{g['M_start'][i]:9.4f}{g['M_max'][i]:9.4f}{g['M_end'][i]:9.4f}{2 * g['M_max'][i]:9.4f}{mx[j]:10.4f}{d[j]:10.2e}")

print("\nB. Verdict quantity M_max: the declared test, the logarithmic fit M = c + kappa ln d over d <= 1e6 d_lo, and the local slopes")
print(f"{'series':<20s}{'outcome':>8s}{'S1':>7s}{'M_gap':>8s}{'kappa6':>9s}{'c6':>8s}{'rrel6':>8s}{'gam3':>9s}{'rms3':>9s}{'dM/decade':>10s}")
for n in NAMES:
    t = G[n]["tests"]["M_max"]
    print(f"{short(n):<20s}{t['outcome']:>8s}{t['s1']:7.3f}{t['M_gap']:8.4f}{t['kappa6']:9.5f}{t['c6']:8.4f}{t['rrel6']:8.4f}{t['gam3']:9.5f}{t['rms3']:9.1e}{-t['kappa6'] * math.log(10):10.4f}")
print("kappa6: dM/d ln d over the six lowest decades (negative: M rises toward the edge); dM/decade = -kappa6 ln 10; gam3: log-log slope over the three lowest decades;")
print("S1: (max - min) / mean of M_max over the three lowest decades (bar 0.05 for LIMIT); rrel6: rms of the log fit over the mean.")

print("\nC. Error bars on M_max")
print("(1) reader bias on planted Schwarzschild, bar_r = 0.5 (h x+ / r^2)^2 + 2e-4 on r_AH / r, evaluated at the point of the smallest d (x_max, r_max); M error = M_max x bar")
print(f"{'series':<20s}{'x_max':>8s}{'r_max':>8s}{'bar_r':>10s}{'M err':>10s}")
for n in NAMES:
    g = G[n]
    i = int(np.argmin(arr(g, "d")))
    b = float(GAP.bar_r(g["h"], g["x_max"][i], g["r_max"][i]))
    print(f"{short(n):<20s}{g['x_max'][i]:8.3f}{g['r_max'][i]:8.4f}{b:10.2e}{g['M_max'][i] * b:10.2e}")


def interp_diff(a, b):
    """|M_max(a) - M_max(b)| over the common d span, b interpolated in ln d at a's points. A point is `agree` when both bracketing points of b carry a's label,
    otherwise it lies at a label boundary (the merge gap, RC against LTd) and is counted apart."""
    da, ma, la = arr(G[a], "d"), arr(G[a], "M_max"), np.asarray(G[a]["label"])
    db, mb, lb = arr(G[b], "d"), arr(G[b], "M_max"), np.asarray(G[b]["label"])
    o = np.argsort(db)
    db, mb, lb = db[o], mb[o], lb[o]
    ok = (da >= db.min()) & (da <= db.max())
    ag, dg, dd_ag, dd_dg = [], [], [], []
    for i in np.where(ok)[0]:
        k = int(np.searchsorted(db, da[i]))
        k = min(max(k, 1), len(db) - 1)
        mi = float(np.interp(math.log(da[i]), np.log(db[[k - 1, k]]), mb[[k - 1, k]]))
        same = lb[k - 1] == la[i] and lb[k] == la[i]
        (ag if same else dg).append(abs(ma[i] - mi))
        (dd_ag if same else dd_dg).append(da[i])
    return ag, dg, dd_dg, float(da[ok].min()), float(da[ok].max())


print("(2) the h difference: |M_max(h = 0.005) - M_max(h = 0.01)|, the h = 0.01 series interpolated in ln d at the h = 0.005 distances (X = 30); `agree`: both neighbors carry the same label,")
print("    `boundary`: a neighbor has the other label (RC against LTd at the merge gap, where the label flips between the h)")
print(f"{'B':<8s}{'n agree':>8s}{'max':>10s}{'median':>10s}{'n bdry':>8s}{'max':>10s}{'d of boundary points':>26s}{'d from':>10s}{'d to':>10s}")
for B in (0.175, 0.2, 0.155):
    a, b = f"X30_B{B:g}_h0.005", f"X30_B{B:g}_h0.01"
    if a in G and b in G:
        ag, dg, ddg, lo, hi = interp_diff(a, b)
        print(f"{B:<8g}{len(ag):8d}{max(ag):10.2e}{float(np.median(ag)):10.2e}{len(dg):8d}{max(dg) if dg else float('nan'):10.2e}{(f'{min(ddg):.2e} .. {max(ddg):.2e}' if ddg else '-'):>26s}{lo:10.2e}{hi:10.2e}")

print("(3) the X difference: |M_max(X = 60) - M_max(X = 30)| at the same A (the same d), h = 0.01, where the X = 30 stretch ends before x+ = 29")
print(f"{'B':<8s}{'max':>10s}{'median':>10s}{'n common':>10s}{'n gated':>9s}")
for B in (0.175, 0.2):
    a, b = G.get(f"X30_B{B:g}_h0.01"), G.get(f"X60_B{B:g}_h0.01")
    if not a or not b:
        continue
    ib = {round(math.log(d), 9): i for i, d in enumerate(b["d"])}
    diffs, ncom = [], 0
    for i, d in enumerate(a["d"]):
        j = ib.get(round(math.log(d), 9))
        if j is not None:
            ncom += 1
            if a["x_end"][i] < 29.0:
                diffs.append(abs(a["M_max"][i] - b["M_max"][j]))
    print(f"{B:<8g}{max(diffs) if diffs else float('nan'):10.2e}{float(np.median(diffs)) if diffs else float('nan'):10.2e}{ncom:10d}{len(diffs):9d}")

print("\nD. Sliding three-decade windows of the log-log slope gam of M_max against d (window k covers d_lo 10^(k-1) to d_lo 10^(k+2); negative: M rises toward the edge)")
print(f"{'series':<20s}" + "".join(f"{'w' + str(k):>9s}" for k in range(8)) + "   (n points in the window)")
for n in NAMES:
    row = G[n]["slopes"]
    print(f"{short(n):<20s}" + "".join(f"{r[3]:9.4f}" for r in row) + "   (" + " ".join(str(r[2]) for r in row) + ")")
print("window row layout in the analysis: [d_from, d_to, n, gam, intercept, rms]")

print("\nE. M_max against the start x+ of the stretch over the six lowest decades (d <= 1e6 d_lo): linear fit M_max = a + b x_start, and x_start against ln d (the #382 law, slope s)")
print(f"{'series':<20s}{'n':>4s}{'b':>10s}{'rms':>10s}{'s':>9s}{'rms':>8s}{'x_start range':>16s}")
for n in NAMES:
    g = G[n]
    d = arr(g, "d")
    k = d <= 1e6 * d.min()
    xs, mm, ld = arr(g, "x_start")[k], arr(g, "M_max")[k], np.log(d[k])
    b, a = np.polyfit(xs, mm, 1)
    s, c = np.polyfit(ld, xs, 1)
    print(f"{short(n):<20s}{int(k.sum()):4d}{b:10.5f}{float(np.std(mm - (a + b * xs))):10.1e}{s:9.4f}{float(np.std(xs - (c + s * ld))):8.3f}{xs.min():8.2f} .. {xs.max():.2f}")
print("b: dM_max per unit x+ of the start; s: d x_start / d ln d; the rms are the spreads about each line (not errors of b or s)")

print("\nF. The rise against the flat part, the reader bias, and the two rise forms extrapolated to M_max = 1 (r_AH = 2 a); flat = median M_max over 1e-7 <= d <= 1e-3")
print(f"{'series':<20s}{'flat':>8s}{'M(d_lo)':>9s}{'rise':>8s}{'rise/flat':>10s}{'bias M err':>11s}{'bias/rise':>10s}{'rms6 ln-ln':>11s}{'rrel6 log':>10s}{'d(M=1) log':>12s}{'d(M=1) pow':>12s}")
for n in NAMES:
    g = G[n]
    t = g["tests"]["M_max"]
    d, mm = arr(g, "d"), arr(g, "M_max")
    i = int(np.argmin(d))
    f = float(np.median(mm[(d >= 1e-7) & (d <= 1e-3)]))
    rise = mm[i] - f
    bias = mm[i] * float(GAP.bar_r(g["h"], g["x_max"][i], g["r_max"][i]))
    d1_log = math.exp((1.0 - t["c6"]) / t["kappa6"]) if t["kappa6"] < -1e-4 else float("nan")
    d1_pow = d[i] * math.exp(math.log(1.0 / mm[i]) / t["gam3"]) if t["gam3"] < -1e-3 else float("nan")
    print(f"{short(n):<20s}{f:8.4f}{mm[i]:9.4f}{rise:8.4f}{rise / f:10.3f}{bias:11.1e}{bias / rise:10.3f}{t['rms6']:11.1e}{t['rrel6']:10.1e}{d1_log:12.1e}{d1_pow:12.1e}")
print("rise: M_max at d_lo minus the flat part; bias M err: the planted-Schwarzschild bar (section C) times M_max at d_lo; rms6 ln-ln: rms of the growth-power fit, rrel6 log: relative rms of the log fit (both over six decades);")
print("d(M=1): where each form fitted over the lowest decades reaches M_max = 1 (log: c6 + kappa6 ln d; power: M(d_lo) (d / d_lo)^gam3). Rows with a bend inside the six decades (h = 0.005) extrapolate the wrong slope.")
