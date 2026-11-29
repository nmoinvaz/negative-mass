#!/usr/bin/env python3
"""Scan #401's formation split toward the onset, and the onset's h dependence (#478).

Stored runs only; nothing is evolved. Imports `settled_mass_first_law.py` (#401) unchanged; its `CRIT["F_refs"]` is set from this file. Two parts.

Part 1 (the split). #401 split the settled mass of the stall members of family G (D = 4, B = 0.1; #387's grid arm, #400, and #267's chains) as M_end = M_ref + I_late + closure at a label of the horizon,
either the first trapped cell (onset) or the column where F = e^{-f} reaches F_ref = 2 (smooth). The onset column moves by 3 to 9 columns between h = 0.01 and 0.005, so M_start and I_flux are not h-stable (HX).
Here the label is scanned, F_ref = 1.01, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 10: per label the h agreement of M_ref and I_late of each member, the closure, and the shares (with bootstrap intervals and the verdict
rule of #401) of the fall of ln (M_end / r_th) and of dM_end / dr_th carried by the formation part M_ref and by the flux I_late.

Part 2 (the onset). The stored horizon series start at the first trapped cell. r_+ is 0 on the horizon by construction and the grid is not stored, so r_+ near the onset is not available; the stored field that
crosses zero there is r_- on the horizon (`rm`, below -1e-2 for the first trapped cell, which needs r_+ and r_- below -1e-2). LV, the level model: both h start at the same level of a stored horizon field, so the
shift of the first column between the two h is the shift of that level's crossing, S_LV = Delta / s, Delta the difference of the field between the two h at the later start, s the crossing slope.
S_LV is compared with the measured S = x+_0(h = 0.01) - x+_0(h = 0.005).

    python3 settled_mass_first_law_split.py planted [--mutate=NAME]
    python3 settled_mass_first_law_split.py analyze --states=FILE [--dev] [--hs=0.01,0.005] [--twin=H] [--out=DIR] [--mutate=NAME] [--rich=FILE]

Units as #401: a = 1 is the throat radius, 8 pi G = 1, D = 4, t = (x+ + x-)/sqrt2. Every number is numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_first_law as fl      # noqa: E402  (#401, unchanged)

F_REFS = (1.01, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0)
fl.CRIT["F_refs"] = F_REFS
MUT = None
RAWROOT = fl.RAWROOT
I401 = f"{RAWROOT}/I401-mac"

# --------------------------------------------------------------------------------------------------------------------
# declared criteria (the raw README of I478-mac, written before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
K = dict(
    bar_hxf=3e-4,               # the issue's: M_ref and I_late of a member at the two h
    hxf_gate_from=2.0,          # HXF gates for F_ref >= this (F = 2 agreed to 5.5e-5 in #401); below it the smallest passing F_ref is the answer
    bar_close=1.5e-4,           # |plat1 - M_ref - I_late| (#401's CLOS)
    bar_close_share=0.2,        # closure's share of a slope (#401's CLSH was 0.15 from its development set; here the development set reads up to 0.156 at F_ref = 1.5: second order in h)
    bar_share_h=0.1,            # shares at the two h (#401's VERDH)
    bar_repr=1e-12,             # F = 2 and cell values against #401's output of record
    pl_hs=(0.02, 0.01, 0.005),
    bar_plx=1e-5,               # planted M_ref and I_late at every F_ref (the issue's)
    bar_xtrue=5e-5,             # planted x_ref against the independent root of the spline of ln F
    bar_xh=5e-4,                # planted x_ref spread over h
    bar_psh={0.02: 2e-3, 0.01: 5e-4, 0.005: 1.5e-4},   # planted shares against the numpy polyfit of the planted numbers: the interpolation error of M_ref (2e-6 at h = 0.02, second order) over the planted signal
    bar_psh_dm=1e-4,            # planted shares of the fall of dM/dr_th
    margin=0.1,                 # a planted verdict is compared only at labels whose truth shares are this far from every threshold of the rule
    p2_min_S=0.05,              # the level model is gated on pairs with |S| >= 5 columns of the coarser h
    p2_tol=0.2,                 # the issue's 20 %
    p2_band=0.01,               # one column of the coarser h: what the grid can resolve (PP1)
    p2_id=0.02,                 # |S_LV - S_root| <= p2_id |S| + 1e-4
    bar_pp=1e-3,                # planted S_LV against the planted level-crossing shift (PP2, with a level difference of 2e-3: 2e-3)
    bar_pp5=8e-3,               # the same on the real shapes of the development set (coarse h = 0.04 there: the level of the late start lies up to a column below L and the shift depends on the level through the slope: 0.2 of a coarse column; development 6.2e-3)
    boot_note="bootstrap and verdict rule of #401",
)
P2FIELDS = ("rm", "F", "r", "phip", "Mcell")
P2_GATE = "rm"


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# part 1: the table of the split at F_ref
# --------------------------------------------------------------------------------------------------------------------
def defined(s, Fr):
    """F_ref lies inside the stored series: the first stored column has F <= F_ref (below it ref_split clamps to the first column)."""
    return bool(mut("undef_clamp") or s["F"][0] <= Fr)


def ref_of(m, Fr):
    """x_ref, M_ref, I_late, closure of a member at F_ref, from #401's `ref_split`. Mutations: label_shift (the table of the next label), late_tail (I_late without the part after F = 20),
    hxf_scale (development twin: the second h's M_ref scaled by 1.001, I_late by the opposite amount)."""
    k = F_REFS.index(Fr)
    Fq = F_REFS[min(k + 1, len(F_REFS) - 1)] if mut("label_shift") else Fr
    q = dict(m["ref"][Fq])
    if mut("late_tail"):
        q["I_late"] -= m["I_tail"]
        q["close"] = m["plat1"] - q["M_ref"] - q["I_late"]
    if mut("hxf_scale") and m.get("twin"):
        q["M_ref"] *= 1.001
        q["I_late"] -= 0.001 * q["M_ref"]
    return q


def view(m, Fr):
    """The member as #401's analysis reads it at label F_ref: ref[Fr] is the (possibly mutated) table."""
    v = dict(m)
    v["ref"] = {Fr: ref_of(m, Fr)}
    return v


def gate267(m):
    return m["set"] != "267" or m["label"] >= 7


def pair_up(members, hs):
    pairs = {}
    for m in members:
        pairs.setdefault((m["set"], m["label"]), {})[m["h"]] = m
    return {k: v for k, v in pairs.items() if len(v) == 2 and gate267(dict(set=k[0], label=k[1]))}


# --------------------------------------------------------------------------------------------------------------------
# planted (part 1): the exact Schwarzschild chain with a planted flux of known integral, a narrow pulse at each F_ref
# --------------------------------------------------------------------------------------------------------------------
def x_true(base, Fr):
    """The point where F = F_ref, from a cubic spline of ln F (independent of #401's linear interpolation in ln F)."""
    x, F = base["xp"], base["F"]
    lF = CubicSpline(x, np.log(F))
    j = int(np.argmax(F >= Fr))
    return float(brentq(lambda t: float(lF(t)) - math.log(Fr), x[j - 1], x[j], xtol=1e-14))


def planted_at(h, Fr, M0=0.5, main=-0.26):
    """A planted series on the Schwarzschild base at h with the narrow pulse (w = 0.15, dM = -0.01) at x_true(F_ref), and the exact answers."""
    base = fl.schw_base(h)
    xt = x_true(base, Fr)
    s, tr = fl.planted_series(base, M0, main, tail=-1e-3, mid=-0.01, xc=(2.0, 7.0, xt))
    return s, tr, xt


def planted_p1():
    pl = K
    rows = {}
    for h in pl["pl_hs"]:
        for Fr in F_REFS:
            s, tr, xt = planted_at(h, Fr)
            b = fl.bookkeep(s, h)
            q = b["ref"][Fr]
            Mx = tr["Mfun"](xt)
            rows[(h, Fr)] = dict(xt=xt, x_ref=q["x_ref"], eM=abs(q["M_ref"] - Mx), eI=abs(q["I_late"] - (tr["M_end"] - Mx)), eMq=abs(q["M_ref"] - tr["Mfun"](q["x_ref"])), q=q)
    for h in pl["pl_hs"]:
        print(f"    PX1 h = {h:g}: " + "  ".join(f"F={Fr:g}: M {rows[(h, Fr)]['eM']:.1e} I {rows[(h, Fr)]['eI']:.1e} x {abs(rows[(h, Fr)]['x_ref'] - rows[(h, Fr)]['xt']):.1e}" for Fr in F_REFS))
    eM = max(r["eM"] for r in rows.values())
    eI = max(r["eI"] for r in rows.values())
    eX = max(abs(r["x_ref"] - r["xt"]) for r in rows.values())
    fl.check("PX1", "planted narrow pulse (w = 0.15) at each F_ref: M_ref equals the exact M at the root of the spline of ln F = F_ref, every F_ref and h", eM <= pl["bar_plx"], f"max {eM:.1e} (bar {pl['bar_plx']:g}), h = {pl['pl_hs']}, F_ref = {F_REFS}")
    fl.check("PX2", "planted pulse at each F_ref: I_late equals the exact M_end - M(x_ref)", eI <= pl["bar_plx"], f"max {eI:.1e} (bar {pl['bar_plx']:g})")
    fl.check("PX3", "planted: x_ref (linear in ln F) equals the root of the spline of ln F = F_ref", eX <= pl["bar_xtrue"], f"max {eX:.1e} (bar {pl['bar_xtrue']:g})")
    sp = max(max(rows[(h, Fr)]["x_ref"] for h in pl["pl_hs"]) - min(rows[(h, Fr)]["x_ref"] for h in pl["pl_hs"]) for Fr in F_REFS)
    fl.check("PX4", "planted: the split column x_ref is the same point at h = 0.02, 0.01, 0.005 at every F_ref (not a grid column)", sp <= pl["bar_xh"], f"max spread {sp:.1e} (bar {pl['bar_xh']:g})")
    # PX5: a series that starts above F_ref has no split there; the table must say so
    base = fl.schw_base(0.01)
    i0 = int(np.argmax(base["F"] >= 1.2)) + 1
    n = len(base["xp"])
    tb = {k: (v[i0:] if isinstance(v, np.ndarray) and len(v) == n else v) for k, v in base.items()}
    F0 = float(tb["F"][0])
    s, tr = fl.planted_series(tb, 0.5, -0.05, tail=-1e-3, mid=-0.01, xc=(3.6, 7.0, x_true(tb, 3.0)))
    flags = [(Fr, defined(s, Fr)) for Fr in F_REFS]
    want = [(Fr, Fr >= F0) for Fr in F_REFS]
    b = fl.bookkeep(s, 0.01)
    ok_def = max([abs(b["ref"][Fr]["M_ref"] - tr["Mfun"](b["ref"][Fr]["x_ref"])) for Fr, d in flags if d] + [0.0])
    fl.check("PX5", "planted series trimmed to start at F = %.4f: the F_ref below it are flagged undefined (clamping would give the first column's mass), the others are exact" % F0, flags == want and ok_def <= K["bar_plx"],
             f"flagged defined {[Fr for Fr, d in flags if d]}, want {[Fr for Fr, d in want if d]}; max error at the defined {ok_def:.1e} (bar {K['bar_plx']:g})")
    return rows


# --------------------------------------------------------------------------------------------------------------------
# planted shares at every F_ref: three families whose formation and flux shares are planted (#401's PLS families), truth from numpy polyfit with the root of the spline for x_ref
# --------------------------------------------------------------------------------------------------------------------
FAM = dict(
    A=lambda t, r: (0.5 * r * (1.0 - 0.00005 * (t - 30.0)), -0.524, -0.01),
    B=lambda t, r: (0.5 * r * 0.99, -0.524 * (1.0 + 0.000045 * (t - 30.0)), -0.01),
    C=lambda t, r: (0.5 * r * (1.0 - 0.000025 * (t - 30.0)), -0.524 * (1.0 + 0.0000227 * (t - 30.0)), -0.01),
    D=lambda t, r: (0.5 * r * 0.99, None, -0.01 * (r / 1.02) * (1.0 + 0.0012 * (t - 30.0))),     # the fall sits in the narrow pulse at x = 3.4: after the labels F_ref <= 1.2, before those >= 5
)


def planted_D_series(base, M0, frac_b, narrow, tail=-1e-3, xcn=3.4, F_b=1.1):
    """A planted series with directly controlled pulses: the broad pulse (x = 2) brings M from M0 to M0 (1 + frac_b) at the column where F reaches F_b; the narrow pulse (x = xcn, w = 0.15) changes M
    by `narrow` between there and F = 20 (the exact ODE with this pulse and the broad one); the pulse at x = 7 by `tail`. M(x) is the exact solution of #401's ODE (DOP853, 1e-12)."""
    from scipy.integrate import solve_ivp
    x, F, rm = base["xp"], base["F"], base["rm"]
    lF, lR = CubicSpline(x, np.log(F)), CubicSpline(x, np.log(-rm))
    jb, i20 = int(np.argmax(F >= F_b)), int(np.argmax(F >= fl.CRIT["F_cut"]))
    xc, w = (2.0, 7.0, xcn), (0.7, 0.7, 0.15)

    def phi(xx, A, A3, A2):
        return A * np.exp(-((xx - xc[0]) / w[0]) ** 2) + A3 * np.exp(-((xx - xc[2]) / w[2]) ** 2) + A2 * np.exp(-((xx - xc[1]) / w[1]) ** 2)

    def solve(A, A3, A2):
        def rhs(xx, M):
            ph = float(phi(xx, A, A3, A2))
            return -0.5 * (2 * M[0]) ** 2 * math.exp(float(lR(xx)) - float(lF(xx))) * ph * ph
        sol = solve_ivp(rhs, (x[0], x[-1]), [M0], t_eval=x, rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
        solve.sol = sol
        return sol.y[0]
    A = brentq(lambda a: solve(a, 0.0, 0.0)[jb] - M0 * (1.0 + frac_b), 0.0, 50.0, xtol=1e-12)
    base_i20 = solve(A, 0.0, 0.0)[i20]
    A3 = brentq(lambda a: solve(A, a, 0.0)[i20] - base_i20 - narrow, 0.0, 50.0, xtol=1e-12)
    base_end = solve(A, A3, 0.0)[-1]
    A2 = brentq(lambda a: solve(A, A3, a)[-1] - base_end - tail, 0.0, 50.0, xtol=1e-12)
    M = solve(A, A3, A2)
    Mfun = lambda xx: float(solve.sol.sol(xx)[0])        # noqa: E731
    s = {k: v.copy() for k, v in base.items()}
    s["M"], s["r"], s["phip"], s["phip1"] = M, 2.0 * M, phi(x, A, A3, A2), np.zeros_like(x)
    return s, dict(M_end=float(M[-1]), Mfun=Mfun)


def rule_verdict(sf, sx):
    """The verdict rule of #401 on noiseless shares."""
    if sf >= fl.CRIT["carry_lo"] and sx <= fl.CRIT["carry_other_hi"]:
        return "formation"
    if sx >= fl.CRIT["carry_lo"] and sf <= fl.CRIT["carry_other_hi"]:
        return "flux"
    if sf >= fl.CRIT["both_lo"] and sx >= fl.CRIT["both_lo"]:
        return "both"
    return "undetermined"


def far_from_thresholds(sf, sx):
    th = (fl.CRIT["carry_lo"], fl.CRIT["carry_other_hi"], fl.CRIT["both_lo"])
    return all(abs(v - t) >= K["margin"] for v in (sf, sx) for t in th)


def planted_shares(h, ts=None):
    ts = ts or [30.0 + 2.0 * k for k in range(13)]
    base = fl.schw_base(h)
    xts = {Fr: x_true(base, Fr) for Fr in F_REFS}
    fams, truth = {}, {}
    for name, fn in FAM.items():
        ms = []
        for t in ts:
            r_th = 1.02 + 0.004 * (t - 30.0)
            M0, frac, mid = fn(t, r_th)
            if frac is None:                  # D: the narrow pulse carries the fall
                s, tr = planted_D_series(base, M0, -0.45, mid)
                m = dict(set="400", h=h, label=t, t_dep=float(t), r_th=r_th, g1=0.047, speed=1.5e-3, plat_stored=tr["M_end"], s=s)
            else:
                m, tr = fl.planted_member(h, t, M0, frac * M0, r_th)
                m["plat_stored"] = tr["M_end"]
                m["set"] = "400"
            ms.append(fl.fill(m))
            for Fr in F_REFS:
                Mx = tr["Mfun"](xts[Fr])
                truth.setdefault((name, Fr), []).append((t, math.log(Mx / r_th), math.log(tr["M_end"] / Mx), math.log(tr["M_end"] / r_th)))
        fams[name] = ms
    return fams, truth


def planted_p1_shares(h, fams, truth):
    err, bad = {}, []
    for name, ms in fams.items():
        for Fr in F_REFS:
            r = fl.ratio_shares([view(m, Fr) for m in ms], Fr)
            T = np.array(truth[(name, Fr)])
            sl = [np.polyfit(T[:, 0], T[:, j], 1)[0] for j in (1, 2, 3)]
            sf, sx = sl[0] / sl[2], sl[1] / sl[2]
            e = max(abs(r["shares"]["form"] - sf), abs(r["shares"]["flux"] - sx))
            err[(name, Fr)] = (e, r["verdict"], sf, sx)
            if far_from_thresholds(sf, sx) and r["verdict"] != rule_verdict(sf, sx):
                bad.append((name, Fr, r["verdict"], rule_verdict(sf, sx)))
    mx = max(v[0] for v in err.values())
    for name in fams:
        print(f"    PX6 h = {h:g} {name}: " + "  ".join(f"F={Fr:g}: {err[(name, Fr)][2]:+.3f}/{err[(name, Fr)][3]:+.3f} {err[(name, Fr)][1]}" for Fr in F_REFS))
    fl.check(f"PX6[{h:g}]", "planted shares recovered at every F_ref: the pipeline's formation and flux shares of ln (M_end / r_th) equal the slopes of the planted ln (M_ref / r_th), ln (M_end / M_ref) over the total (numpy polyfit, exact M(x_true))",
             mx <= K["bar_psh"][h], f"max difference {mx:.1e} (bar {K['bar_psh'][h]:g}); four families, {len(F_REFS)} labels")
    fl.check(f"PX7[{h:g}]", "planted verdicts at every F_ref equal the rule applied to the planted shares (labels at least 0.1 from a threshold)", not bad, f"mismatches {bad}")
    dv = [err[("D", Fr)][1] for Fr in F_REFS]
    okd = all(v == "flux" for v, Fr in zip(dv, F_REFS) if Fr <= 1.2) and all(v == "formation" for v, Fr in zip(dv, F_REFS) if Fr >= 5.0)
    fl.check(f"PX9[{h:g}]", "planted D (the fall sits in a pulse at x = 3.4): the verdict is flux for F_ref <= 1.2 and formation for F_ref >= 5", okd, f"verdicts {dict(zip(F_REFS, dv))}")


def planted_p1_dm(h=0.02):
    """PLD at every F_ref: the planted fall of dM/dr_th carried by the flux. Truth: the polyfit slopes of the planted M(x_true), M_end - M(x_true) against r_th in the two windows."""
    base = fl.schw_base(h)
    xts = {Fr: x_true(base, Fr) for Fr in F_REFS}
    ms, trs = [], []
    for k, t in enumerate([30.0 + 2.0 * k for k in range(13)]):
        r_th = 1.02 + 0.003 * (t - 30.0)
        M0 = 0.5 * 0.99 * r_th
        dI = -0.26 - 0.2 * (r_th - 1.02) - 3.0 * (r_th - 1.02) ** 2
        m, tr = fl.planted_member(h, t, M0, dI * 1.0, r_th)
        m["plat_stored"] = tr["M_end"]
        m["set"] = "400"
        ms.append(fl.fill(m))
        trs.append(tr)
    A = [i for i, m in enumerate(ms) if 30.0 <= m["t_dep"] <= 38.0]
    B = [i for i, m in enumerate(ms) if 46.0 <= m["t_dep"] <= 54.0]
    worst, out = 0.0, []
    for Fr in F_REFS:
        dm = fl.dMdr_shares([view(ms[i], Fr) for i in A], [view(ms[i], Fr) for i in B], Fr)
        r = np.array([m["r_th"] for m in ms])
        Mf = np.array([tr["Mfun"](xts[Fr]) for tr in trs])
        Me = np.array([tr["M_end"] for tr in trs])

        def sl(y, idx):
            return np.polyfit(r[idx], y[idx], 1)[0]
        fall = {"form": sl(Mf, B) - sl(Mf, A), "flux": sl(Me - Mf, B) - sl(Me - Mf, A), "tot": sl(Me, B) - sl(Me, A)}
        e = max(abs(dm["shares"]["form"] - fall["form"] / fall["tot"]), abs(dm["shares"]["flux"] - fall["flux"] / fall["tot"]))
        worst = max(worst, e)
        out.append(f"F={Fr:g}: {fall['form'] / fall['tot']:+.2f}/{fall['flux'] / fall['tot']:+.2f} {dm['verdict']}")
    print("    PX8 shares of the fall of dM/dr_th (formation/flux, planted truth) and verdict: " + "  ".join(out))
    fl.check("PX8", "planted fall of dM/dr_th at every F_ref: the pipeline's shares equal the planted ones (polyfit of the planted M(x_true), M_end - M(x_true) against r_th)", worst <= K["bar_psh_dm"], f"max difference {worst:.1e} (bar {K['bar_psh_dm']:g})")


# --------------------------------------------------------------------------------------------------------------------
# part 2: the level model
# --------------------------------------------------------------------------------------------------------------------
def lv(xC, yC, xF, yF):
    """The level model for one field on the two h (C the coarser, F the finer). Both series are stored from their first trapped column. The later start is (xl, yl); the earlier series has the value
    spe(xl) there. Delta = spe(xl) - yl. If both series start at the same level, the earlier one passed yl at x_cross = xl - S_LV with S_LV = Delta / s (s: the slope of the earlier series at
    the middle of [x_cross, xl], one fixed-point step from the slope at xl). S_root = xl - x_cross by root finding (the identity LVID). S = x0(C) - x0(F), the measured shift."""
    x0C, x0F = float(xC[0]), float(xF[0])
    kC, kF = xC <= xC[0] + 1.0, xF <= xF[0] + 1.0                                  # the first 1.0 of x+ of each series (rm falls to -1e6 at the end of the chain)
    xC, yC, xF, yF = xC[kC], yC[kC], xF[kF], yF[kF]
    if mut("onset_second"):
        x0C = float(xC[1])
    S = x0C - x0F
    if x0C >= x0F:
        sign, xl, yl, xe, ye = 1.0, x0C, float(yC[0]), xF, yF
    else:
        sign, xl, yl, xe, ye = -1.0, x0F, float(yF[0]), xC, yC
    if mut("level_swap"):
        yl = float(ye[0])
    sp = CubicSpline(xe, ye)
    D = float(sp(xl)) - yl
    if mut("delta_sign"):
        D = -D
    s1 = float(sp(xl, 1))
    x1 = xl - D / s1
    s = float(sp(0.5 * (x1 + xl), 1))
    if mut("slope_x2"):
        s *= 2.0
    S_LV = sign * D / s
    g = lambda t: float(sp(t)) - yl                                                        # noqa: E731
    lo, hi = xe[0] - 0.15, xl + 0.15
    try:
        xc = brentq(g, lo, hi, xtol=1e-12) if g(lo) * g(hi) < 0 else float("nan")
    except ValueError:
        xc = float("nan")
    return dict(S=S, S_LV=S_LV, S_root=sign * (xl - xc), D=D, s=s, xl=xl, level=yl, x0C=x0C, x0F=x0F, sign=sign, L_C=float(yC[0]), L_F=float(yF[0]))


def synth(h, off, f, L_c, xs, x_hi=0.9):
    """A planted horizon series: columns x = xs - 0.5 + off + (c + 1/2) h, started at the first column where the field f is at or below L_c (a level-crossing onset)."""
    x = xs - 0.5 + off + (np.arange(int((x_hi + 0.5) / h)) + 0.5) * h
    y = f(x)
    i = int(np.argmax(y <= L_c))
    return x[i:], y[i:]


def planted_p2():
    """Planted horizon fields of the size of the stored rm: the level L_c = -0.025 reached at x_s with slope s0 (0.041, #401's stored rm near the onset at h = 0.02), curvature c2."""
    Lc, xs = -0.025, 29.5
    field = lambda s0, c2: (lambda x: Lc - s0 * (x - xs) - c2 * (x - xs) ** 2)            # noqa: E731

    def case(s0=0.041, D0=2.0e-3, D1=2.0e-3, dL=0.0, offC=0.0031, offF=0.0013, c2=0.033):
        fF = field(s0, c2)
        fC = lambda x: fF(x) + D0 + D1 * (x - xs)                                        # noqa: E731
        xF, yF = synth(0.005, offF, fF, Lc, xs)
        xC, yC = synth(0.01, offC, fC, Lc + dL, xs)
        r = lv(xC, yC, xF, yF)
        xs_F = brentq(lambda x: fF(x) - Lc, xs - 0.2, xs + 1.0, xtol=1e-14)
        xs_C0 = brentq(lambda x: fC(x) - Lc, xs - 0.2, xs + 1.0, xtol=1e-14)
        xs_C = brentq(lambda x: fC(x) - (Lc + dL), xs - 0.2, xs + 1.0, xtol=1e-14)
        r["S_field"] = xs_C0 - xs_F                                                       # the planted shift of one level between the two fields
        r["S_lvl"] = xs_C - xs_C0                                                         # the planted shift from the two start levels differing by dL
        return r
    offs = ((0.0031, 0.0013), (0.0077, 0.0041), (0.0009, 0.0033), (0.0062, 0.0007), (0.0049, 0.0021))
    cases = [case(offC=o1, offF=o2) for o1, o2 in offs]
    e1 = max(abs(c["S_LV"] - c["S_field"]) for c in cases)
    b1 = max(abs(c["S"] - c["S_LV"]) for c in cases)
    r0 = cases[0]
    print(f"    PP1: planted shift {r0['S_field']:+.5f}; S_LV {[round(c['S_LV'], 5) for c in cases]}; S measured {[round(c['S'], 4) for c in cases]}; S_root {[round(c['S_root'], 5) for c in cases]}")
    fl.check("PP1", "planted equal start level, field difference 2e-3 (slope 0.041): S_LV equals the planted level-crossing shift", e1 <= K["bar_pp"], f"max {e1:.1e} (bar {K['bar_pp']:g}), five grid offsets")
    fl.check("PP1b", "planted equal start level: the measured shift S is within one column of the coarser h (0.01) of S_LV (what the grid resolves)", b1 <= K["p2_band"], f"max |S - S_LV| {b1:.1e} (band {K['p2_band']:g})")
    idm = max(abs(c["S_LV"] - c["S_root"]) for c in cases)
    fl.check("PP1c", "planted: S_LV (difference over slope) equals the root-finding shift S_root (the identity LVID)", idm <= K["p2_id"] * abs(r0["S_field"]) + 1e-4, f"max {idm:.1e}")
    c2 = case(dL=-2.0e-3)
    miss = abs(c2["S_LV"] - c2["S"]) > K["p2_tol"] * abs(c2["S"]) and abs(c2["S_LV"] - c2["S"]) > K["p2_band"]
    print(f"    PP2: S {c2['S']:+.5f}, S_LV {c2['S_LV']:+.5f}, planted field part {c2['S_field']:+.5f}, level part {c2['S_lvl']:+.5f}")
    fl.check("PP2", "planted level difference 2e-3 between the two h: S_LV recovers the field part (to 2e-3), S - S_LV the level part (to 5e-3), and the 20 % gate reports a miss",
             abs(c2["S_LV"] - c2["S_field"]) <= 2 * K["bar_pp"] and abs((c2["S"] - c2["S_LV"]) - c2["S_lvl"]) <= 5e-3 and miss,
             f"S_LV error {abs(c2['S_LV'] - c2['S_field']):.1e}, level part error {abs((c2['S'] - c2['S_LV']) - c2['S_lvl']):.1e}, miss {miss}")
    c3 = case(D0=0.0, D1=0.0)
    fl.check("PP3", "planted equal field and level: S_LV = 0", abs(c3["S_LV"]) <= K["bar_pp"] and abs(c3["S"]) <= K["p2_band"], f"S_LV {c3['S_LV']:+.1e}, S {c3['S']:+.4f}")
    a, b = case(0.04, 2.0e-3, 0.0, c2=0.0), case(0.02, 2.0e-3, 0.0, c2=0.0)
    rr = b["S_LV"] / a["S_LV"]
    fl.check("PP4", "planted: halving the crossing slope doubles S_LV (the slope enters)", abs(rr - 2.0) <= 0.1, f"ratio {rr:.3f} (want 2 within 0.1)")


def onset_gate(rows):
    """ONSET: |S_LV - S| <= 20 % |S| for every pair with |S| >= p2_min_S. Returns (ok or None, list of relative misses)."""
    big = [r for r in rows if abs(r["S"]) >= K["p2_min_S"]]
    errs = [abs(r["S_LV"] - r["S"]) / abs(r["S"]) for r in big]
    return (all(e <= K["p2_tol"] for e in errs) if big else None), errs


def planted_p2_gate():
    """PP6: the ONSET gate on planted pairs of the size of the stored ones (field difference 2.6e-3, shift 0.064): equal start level passes at every grid offset, a level difference of 2e-3 fails."""
    Lc, xs = -0.025, 29.5
    fF = lambda x: Lc - 0.041 * (x - xs) - 0.033 * (x - xs) ** 2                              # noqa: E731
    rows = []
    for D0, dL, offs in ((2.6e-3, 0.0, ((0.0031, 0.0013), (0.0077, 0.0041), (0.0009, 0.0033), (0.0062, 0.0007), (0.0049, 0.0021))), (2.6e-3, -2.0e-3, ((0.0031, 0.0013),))):
        grp = []
        for oC, oF in offs:
            xF, yF = synth(0.005, oF, fF, Lc, xs)
            xC, yC = synth(0.01, oC, lambda x, D0=D0: fF(x) + D0 + 2e-3 * (x - xs), Lc + dL, xs)
            grp.append(lv(xC, yC, xF, yF))
        rows.append(grp)
    ok_eq, e_eq = onset_gate(rows[0])
    ok_ne, e_ne = onset_gate(rows[1])
    fl.check("PP6", "the ONSET gate on planted pairs (field difference 2.6e-3, |S| = 0.06): equal start levels pass at five grid offsets, a level difference of 2e-3 fails", ok_eq is True and ok_ne is False,
             f"equal level: worst miss {max(e_eq):.2f} of S (bar {K['p2_tol']:g}); level difference: miss {e_ne[0] if e_ne else float('nan'):.2f}")


def planted_p2_real(members):
    """PP5 on the real rm(x+) of the stored members: C is every second column of F (h -> 2h) with rm + planted Delta(x) = 1.5e-3 + 2e-3 (x - x0), started at the first such column at or below
    F's start level; the planted truth by linear interpolation on a dense grid (a different interpolator from the cubic spline of `lv`)."""
    errs = []
    for m in members:
        s = m["s"]
        x, y = s["xp"], s["rm"]
        if len(x) < 40:
            continue
        D = lambda t, x0=x[0]: 1.5e-3 + 2.0e-3 * (t - x0)                              # noqa: E731
        for o in (0, 1):
            xc, yc = x[o::2], y[o::2] + D(x[o::2])
            L = float(y[0])
            i = int(np.argmax(yc <= L))
            xc, yc = xc[i:], yc[i:]
            xd = np.linspace(x[0], x[0] + 1.0, 200001)
            yd = np.interp(xd, x, y) + D(xd)
            xs_C = float(xd[int(np.argmax(yd <= L))])
            r = lv(xc, yc, x, y)
            errs.append(abs(r["S_LV"] - (xs_C - x[0])))
    fl.check("PP5", "planted difference on the real rm(x+) of the development members (coarse = every second column): S_LV equals the planted level-crossing shift (linear interpolation on a dense grid)", max(errs) <= K["bar_pp5"] if errs else None,
             f"max {max(errs) if errs else float('nan'):.1e} (bar {K['bar_pp5']:g}), {len(errs)} pairs")


# --------------------------------------------------------------------------------------------------------------------
# the planted block
# --------------------------------------------------------------------------------------------------------------------
def planted_all(members=None):
    print("== Planted truth, part 1: a planted flux at every F_ref")
    planted_p1()
    for h in K["pl_hs"]:
        fams, truth = planted_shares(h)
        planted_p1_shares(h, fams, truth)
    planted_p1_dm()
    print("\n== Planted truth, part 2: the level model")
    planted_p2()
    planted_p2_gate()
    if members:
        planted_p2_real(members)


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored members
# --------------------------------------------------------------------------------------------------------------------
def fmt_ci(ci):
    return f"[{ci[0]:+.2f}, {ci[2]:+.2f}]"


def analyze_p1(members, hs, dev, outdir):
    res = {}
    pairs = pair_up(members, hs)
    h0, h1 = hs[0], hs[1]
    print("\n== Part 1: the split at F_ref, h agreement of M_ref and I_late member by member (pairs: %d; #267 e = 7 .. 12 as in HX)" % len(pairs))
    print("  F_ref  n_def(h0/h1)   max|dM_ref|  max|dI_late|  max|dx_ref|  med|dM_ref|  max closure(h0, h1)   x_ref range at h1 (min .. max)")
    tab = {}
    for Fr in F_REFS:
        rows = []
        for k, v in pairs.items():
            a, b = v[h0], v[h1]
            if defined(a["s"], Fr) and defined(b["s"], Fr):
                qa, qb = ref_of(a, Fr), ref_of(b, Fr)
                rows.append((k, abs(qa["M_ref"] - qb["M_ref"]), abs(qa["I_late"] - qb["I_late"]), abs(qa["x_ref"] - qb["x_ref"])))
        nd = [sum(1 for m in members if m["h"] == h and defined(m["s"], Fr)) for h in hs]
        nt = [sum(1 for m in members if m["h"] == h) for h in hs]
        cl = [max((abs(ref_of(m, Fr)["close"]) for m in members if m["h"] == h and gate267(m) and defined(m["s"], Fr)), default=float("nan")) for h in hs]
        xr = [ref_of(m, Fr)["x_ref"] for m in members if m["h"] == h1 and defined(m["s"], Fr)]
        tab[Fr] = dict(rows=rows, n_def=nd, n_tot=nt, close=cl)
        if rows:
            dM, dI, dx = [r[1] for r in rows], [r[2] for r in rows], [r[3] for r in rows]
            print(f"  {Fr:<6g} {nd[0]:2d}/{nt[0]:2d} {nd[1]:2d}/{nt[1]:2d}  {max(dM):.2e}    {max(dI):.2e}    {max(dx):.2e}    {float(np.median(dM)):.2e}    {cl[0]:.1e}, {cl[1]:.1e}   {min(xr):.3f} .. {max(xr):.3f}")
            tab[Fr].update(dM=max(dM), dI=max(dI), dx=max(dx))
        else:
            print(f"  {Fr:<6g} {nd[0]:2d}/{nt[0]:2d} {nd[1]:2d}/{nt[1]:2d}  no pair defined at both h")
    cell = [(abs(v[h0]["M_start"] - v[h1]["M_start"]), abs(v[h0]["I_all"] - v[h1]["I_all"])) for v in pairs.values()]
    res["cell"] = dict(dM=max(c[0] for c in cell), dI=max(c[1] for c in cell))
    print(f"  cell   (first trapped cell, #401's HX) max|dM_start| {max(c[0] for c in cell):.2e}, max|dI_flux| {max(c[1] for c in cell):.2e}")
    for Fr in F_REFS:
        t = tab[Fr]
        if "dM" not in t:
            continue
        gate = Fr >= K["hxf_gate_from"]
        fl.check(f"HXF[{Fr:g}]", "M_ref and I_late of the same member at the two h agree" + ("" if gate else " (reported: below the gated labels)"), max(t["dM"], t["dI"]) <= K["bar_hxf"],
                 f"max |dM_ref| {t['dM']:.1e}, max |dI_late| {t['dI']:.1e} (bar {K['bar_hxf']:g}); {len(t['rows'])} pairs", ph=not gate)
    ok = [Fr for Fr in F_REFS if "dM" in tab[Fr] and max(tab[Fr]["dM"], tab[Fr]["dI"]) <= K["bar_hxf"]]
    Fmin = None
    for Fr in reversed(F_REFS):
        if Fr in ok:
            Fmin = Fr
        else:
            break
    print(f"  smallest F_ref from which HXF passes at every larger one: {Fmin}; passing labels {ok}")
    res["Fmin"] = Fmin
    # closure, shares, verdicts
    print("\n== Part 1: which part carries the fall (pooled stall members t_dep = 30 .. 54 of #387 and #400, per h; shares of the slope, bootstrap 5 - 95 % in brackets)")
    shares = {}
    for Fr in F_REFS:
        for h in hs:
            mh = [view(m, Fr) for m in members if m["h"] == h and defined(m["s"], Fr)]
            r = fl.analyze_members(mh, h, Fr)
            shares[(h, Fr)] = r
            rt, d = r["rat"], r["dm"]
            sl, sh, ci = rt["slopes"], rt["shares"], rt["ci"]
            print(f"  F_ref {Fr:<5g} h = {h:g}: {len(r['pool'])} members; ln (M_end/r_th) slope {sl['tot'][0]:+.3e} +- {sl['tot'][1]:.1e}: formation {sh['form']:+.2f} {fmt_ci(ci['form'])}, flux {sh['flux']:+.2f} {fmt_ci(ci['flux'])}, "
                  f"closure {sh['close']:+.3f}; verdict {rt['verdict']}")
            if d is not None:
                print(f"        dM_end/dr_th a {d['wa']['tot'][0]:.4f} -> b {d['wb']['tot'][0]:.4f} (fall {d['fall']['tot']:+.4f}): formation {d['wa']['form'][0]:.4f} -> {d['wb']['form'][0]:.4f} (share {d['shares']['form']:+.2f} {fmt_ci(d['ci']['form'])}), "
                      f"flux {d['wa']['flux'][0]:+.4f} -> {d['wb']['flux'][0]:+.4f} (share {d['shares']['flux']:+.2f} {fmt_ci(d['ci']['flux'])}), closure {d['shares']['close']:+.3f}; verdict {d['verdict']}")
            else:
                print(f"        dM_end/dr_th windows: fewer than 3 members in a window (a {r['nA']}, b {r['nB']})")
            fl.check(f"CLOSF[{h:g},{Fr:g}]", "the settled mass is M_ref + I_late: |plat1 - M_ref - I_late| (absolute), every member", tab[Fr]["close"][hs.index(h)] <= K["bar_close"], f"max {tab[Fr]['close'][hs.index(h)]:.2e} (bar {K['bar_close']:g})")
            fl.check(f"CLSH[{h:g},{Fr:g}]", "the closure carries no slope (its share of the slope of ln (M/r_th) and of the fall of dM/dr_th)",
                     abs(sh["close"]) <= K["bar_close_share"] and (d is None or abs(d["shares"]["close"]) <= K["bar_close_share"]), f"{sh['close']:+.3f}, {d['shares']['close'] if d else float('nan'):+.3f} (bar {K['bar_close_share']:g})")
    det = lambda v: v not in ("undetermined", "none")                                   # noqa: E731
    for Fr in F_REFS:
        a, b = shares.get((h0, Fr)), shares.get((h1, Fr))
        if not (a and b):
            continue
        ok_v = all((not (det(x) and det(y))) or x == y for x, y in ((a["rat"]["verdict"], b["rat"]["verdict"]), (a["dm"]["verdict"] if a["dm"] else "none", b["dm"]["verdict"] if b["dm"] else "none")))
        dsh = max(abs(a["rat"]["shares"][k] - b["rat"]["shares"][k]) for k in ("form", "flux"))
        fl.check(f"VERDH[{Fr:g}]", "the two h give no opposite determined verdicts and the shares of ln (M/r_th) agree within 0.1", ok_v and dsh <= K["bar_share_h"],
                 f"ln(M/r_th): {a['rat']['verdict']} / {b['rat']['verdict']}, dM/dr_th: {a['dm']['verdict'] if a['dm'] else '-'} / {b['dm']['verdict'] if b['dm'] else '-'}; share difference {dsh:.3f} (bar {K['bar_share_h']:g})")
    res["cell_shares"] = {}
    print("\n  the first trapped cell (#401's split) for comparison")
    for h in hs:
        r = fl.analyze_members([m for m in members if m["h"] == h], h, "cell")
        res["cell_shares"][h] = r
        rt, d = r["rat"], r["dm"]
        print(f"  cell h = {h:g}: ln (M_end/r_th): formation {rt['shares']['form']:+.2f} {fmt_ci(rt['ci']['form'])}, flux {rt['shares']['flux']:+.2f} {fmt_ci(rt['ci']['flux'])}; verdict {rt['verdict']}"
              + (f"; dM/dr_th: formation {d['shares']['form']:+.2f} {fmt_ci(d['ci']['form'])}, flux {d['shares']['flux']:+.2f} {fmt_ci(d['ci']['flux'])}; verdict {d['verdict']}" if d else ""))
    print("\n  verdict table (ln (M_end/r_th) | dM_end/dr_th), per h")
    print("  F_ref   " + "   ".join(f"h = {h:g}".ljust(34) for h in hs))
    for Fr in F_REFS:
        row = []
        for h in hs:
            r = shares[(h, Fr)]
            row.append(f"{r['rat']['verdict']:13s} | {r['dm']['verdict'] if r['dm'] else '-':13s}".ljust(34))
        print(f"  {Fr:<7g} " + "   ".join(row))
    res["shares"] = shares
    res["tab"] = tab
    return res


def analyze_p2(members, hs, outdir):
    pairs = pair_up(members, hs)
    h0, h1 = hs[0], hs[1]
    named = {("400", 46), ("400", 50), ("387", 32)}
    print("\n== Part 2: the level model on the stored horizon series (S = x+_0(h = %g) - x+_0(h = %g); S_LV = Delta / s; level terms; pairs %d)" % (h0, h1, len(pairs)))
    print("  member       x0(h0)   x0(h1)       S        S_LV     S_root    S_LV/S   Delta(xl)    s        cols/1e-4   L(h0)     L(h1)    level term (S - S_LV)")
    rows = []
    for k in sorted(pairs, key=lambda k: (k[0], float(k[1]) if str(k[1]).replace('.', '').isdigit() else 0)):
        v = pairs[k]
        r = lv(v[h0]["s"]["xp"], v[h0]["s"][P2_GATE], v[h1]["s"]["xp"], v[h1]["s"][P2_GATE])
        r["key"] = k
        r["named"] = k in named or (k[0], k[1]) in named
        rows.append(r)
        flag = " *" if (k[0], k[1]) in named else ""
        print(f"  {k[0]:3s} {str(k[1]):5s}{flag:2s} {r['x0C']:8.4f} {r['x0F']:8.4f}  {r['S']:+.4f}  {r['S_LV']:+.4f}  {r['S_root']:+.4f}  {r['S_LV'] / r['S'] if r['S'] else float('nan'):6.2f}  {r['D']:+.2e}  {r['s']:+.4f}  {1e-4 / (abs(r['s']) * h0):7.2f}  {r['L_C']:+.5f}  {r['L_F']:+.5f}  {r['S'] - r['S_LV']:+.4f}")
    big = [r for r in rows if abs(r["S"]) >= K["p2_min_S"]]
    okg, errs = onset_gate(rows)
    fl.check("ONSET", f"level model on r_- of the horizon: the shift of the first trapped column between the two h equals Delta / s to 20 %, every pair with |S| >= {K['p2_min_S']:g}", okg,
             f"{sum(1 for e in errs if e <= K['p2_tol'])} of {len(big)} within 20 %; worst {max(errs) if errs else float('nan'):.2f}; band-aware (|S - S_LV| <= max(20 %, {K['p2_band']:g})): {sum(1 for r in rows if abs(r['S_LV'] - r['S']) <= max(K['p2_tol'] * abs(r['S']), K['p2_band']))} of {len(rows)}")
    fl.check("LVID", "S_LV (difference over slope) equals the root-finding shift, every pair", all(abs(r["S_LV"] - r["S_root"]) <= K["p2_id"] * abs(r["S"]) + 1e-4 for r in rows if math.isfinite(r["S_root"])),
             f"max {max(abs(r['S_LV'] - r['S_root']) for r in rows if math.isfinite(r['S_root'])):.1e}; {sum(1 for r in rows if not math.isfinite(r['S_root']))} pairs without a root")
    print("\n  the named members (the issue's: #400 t_dep = 46, 50 and #387 t_dep = 32):")
    for r in rows:
        if (r["key"][0], r["key"][1]) in named:
            e = abs(r["S_LV"] - r["S"])
            print(f"    {r['key'][0]} {r['key'][1]}: S {r['S']:+.4f}, S_LV {r['S_LV']:+.4f}, miss {e:.4f} ({e / abs(r['S']) if r['S'] else float('nan'):.0%} of S; band {K['p2_band']:g}), Delta {r['D']:+.2e}, s {r['s']:+.4f}")
    # other fields (post hoc)
    print("\n  other stored horizon fields (post hoc): median and max |S_LV - S| / |S| over the pairs with |S| >= %g, and the number within 20 %%" % K["p2_min_S"])
    for fld in P2FIELDS:
        rr = []
        for k, v in pairs.items():
            r = lv(v[h0]["s"]["xp"], v[h0]["s"][fld], v[h1]["s"]["xp"], v[h1]["s"][fld])
            if abs(r["S"]) >= K["p2_min_S"]:
                rr.append(abs(r["S_LV"] - r["S"]) / abs(r["S"]))
        if rr:
            print(f"    {fld:6s}: median {float(np.median(rr)):.2f}, max {max(rr):.2f}, within 20 %: {sum(1 for e in rr if e <= K['p2_tol'])} of {len(rr)}")
    return rows


def rich_cmd(path_dev_states, states_rec, out=None):
    """Post hoc: the field difference Delta(x) of rm between h = 0.02 and 0.01 and between 0.01 and 0.005 at the same x+ (second order in h: a ratio of 4), the members of the development set."""
    sd = json.load(open(path_dev_states))
    sr = json.load(open(states_rec))
    md = fl.load_members((0.02,), sd, True)
    mr = fl.load_members((0.01, 0.005), sr, False)
    by = {}
    for m in md + mr:
        by.setdefault((m["set"], m["label"]), {})[m["h"]] = m
    print("\n== Post hoc: Delta of rm on the horizon between h = 0.02 / 0.01 and 0.01 / 0.005 at the same x+ (second order in h: ratio 4)")
    print("  member       x+ (past the three starts)   Delta(0.02-0.01)   Delta(0.01-0.005)   ratio")
    rat = []
    for k, v in sorted(by.items(), key=lambda kv: (kv[0][0], str(kv[0][1]))):
        if len(v) != 3:
            continue
        xs = max(v[h]["s"]["xp"][0] for h in v)
        sp = {h: CubicSpline(v[h]["s"]["xp"], v[h]["s"]["rm"]) for h in v}
        for off in (0.15, 0.5):
            x = xs + off
            da, db = float(sp[0.02](x) - sp[0.01](x)), float(sp[0.01](x) - sp[0.005](x))
            rat.append((k, off, da, db))
            print(f"  {k[0]:3s} {str(k[1]):5s}   {x:8.3f}           {da:+.3e}          {db:+.3e}        {da / db if db else float('nan'):6.2f}")
    rs = [r[2] / r[3] for r in rat if r[3] != 0]
    print(f"  ratio: median {float(np.median(rs)):.2f}, 10 - 90 %: {np.percentile(rs, 10):.2f} .. {np.percentile(rs, 90):.2f}, {len(rs)} readings")
    return rat


def analyze_cmd(states_file, hs, dev, outdir, twin, rich, ref=None):
    t0 = time.time()
    states = json.load(open(states_file))
    members = fl.load_members(hs, states, dev)
    if twin is not None:
        members = members + [dict(m, h=twin, twin=True) for m in members]
        hs = tuple(hs) + (twin,)
    print(f"{len(members)} stored members at h = {hs} ({'development' if dev else 'record'})")
    for m in members:
        fl.fill(m)
    hs_pair = hs
    print("== Planted truth first (same code path)")
    planted_all([m for m in members if m["h"] == hs[0]] if dev else None)
    if len(hs_pair) < 2:
        return fl.finish(t0)
    print("\n== Stored members")
    refpath = ref or (None if dev else f"{I401}/runs/records/first_law_members.json")
    if refpath and os.path.exists(refpath):
        rep = json.load(open(refpath))
        mx, nm = 0.0, 0
        for r in rep:
            m = next((m for m in members if (m["set"], str(m["label"]), m["h"]) == (r["set"], str(r["label"]), r["h"])), None)
            if m is None:
                continue
            nm += 1
            q = r["ref"]["2.0"]
            mx = max(mx, abs(m["M_start"] - r["M_start"]), abs(m["I_all"] - r["I_all"]), abs(m["ref"][2.0]["M_ref"] - q["M_ref"]), abs(m["ref"][2.0]["I_late"] - q["I_late"]), abs(m["plat1"] - r["plat1"]))
        fl.check("REPR", "this run's M_start, I_flux, plateau, and the F = 2 split equal the reference (#401's output of record; in development the unmutated run's own file), every member", mx <= K["bar_repr"] and nm == len(rep), f"max {mx:.1e} (bar {K['bar_repr']:g}), {nm} of {len(rep)} rows")
    res = analyze_p1(members, hs_pair, dev, outdir)
    rows = analyze_p2(members, hs_pair, outdir)
    if rich and not dev:
        rich_cmd(rich[0], rich[1])
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        json.dump([dict(set=m["set"], label=m["label"], h=m["h"], t_dep=m["t_dep"], r_th=m["r_th"], M_start=m["M_start"], I_all=m["I_all"], plat1=m["plat1"], F0=float(m["s"]["F"][0]), x0=float(m["s"]["xp"][0]),
                         ref={str(Fr): m["ref"][Fr] for Fr in F_REFS}) for m in members], open(os.path.join(outdir, "split_members.json"), "w"), indent=1, default=float)
        def ser(r):
            return dict(rat=dict(slopes={k: list(v) for k, v in r["rat"]["slopes"].items()}, shares=r["rat"]["shares"], ci={k: list(v) for k, v in r["rat"]["ci"].items()}, verdict=r["rat"]["verdict"], n=len(r["pool"])),
                        dm=None if r["dm"] is None else dict(fall=r["dm"]["fall"], shares=r["dm"]["shares"], ci={k: list(v) for k, v in r["dm"]["ci"].items()}, verdict=r["dm"]["verdict"],
                                                              wa={k: list(v) for k, v in r["dm"]["wa"].items()}, wb={k: list(v) for k, v in r["dm"]["wb"].items()}))
        json.dump(dict(F_refs=list(F_REFS), Fmin=res["Fmin"], cell=res["cell"],
                       hxf={str(Fr): {k: v for k, v in res["tab"][Fr].items() if k in ("dM", "dI", "dx", "close", "n_def", "n_tot")} for Fr in F_REFS},
                       shares={f"{h:g}_{Fr:g}": ser(r) for (h, Fr), r in res["shares"].items()},
                       cell_shares={f"{h:g}": ser(r) for h, r in res["cell_shares"].items()},
                       onset=[{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()} for r in rows]),
                  open(os.path.join(outdir, "split_scan.json"), "w"), indent=1, default=float)
    return fl.finish(t0)


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["planted", "analyze"])
    ap.add_argument("--states", default=None)
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--twin", type=float, default=None)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--ref", default=None, help="REPR reference: a members json (default for records: #401's first_law_members.json)")
    ap.add_argument("--rich", default=None, help="DEVSTATES,RECSTATES: the post hoc Delta scaling over h = 0.02, 0.01, 0.005")
    a = ap.parse_args()
    MUT = a.mutate
    fl.MUT = a.mutate
    hs = tuple(float(x) for x in a.hs.split(","))
    t0 = time.time()
    if a.cmd == "planted":
        planted_all()
        return 1 if fl.finish(t0) else 0
    return 1 if analyze_cmd(a.states, hs, a.dev, a.out, a.twin, a.rich.split(",") if a.rich else None, a.ref) else 0


if __name__ == "__main__":
    sys.exit(main())
