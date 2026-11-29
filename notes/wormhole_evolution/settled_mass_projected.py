#!/usr/bin/env python3
"""The settled-mass members read with the pair's first-order mode projected out (#341). D = 4, family G, h = 0.005.

A pair is centred on p*_h and run at p*_h -/+ delta (a collapses, b expands). Its mean carries the first-order mode, mean = tuned + m1 odd, odd = (r_b - r_a)/2 (#318). #340 measures m1 of
each pair from the later crossing times of its two throats and finds e12's (-4.7 %) to be a roundoff realization of the pair. The projection removes it: with w_a = (1 + m1)/2 and
w_b = (1 - m1)/2, the tuned member's fields are w_a (side a) + w_b (side b), exactly for the fields linear in the mode,
  locus  r_tuned = w_a r_a + w_b r_b, tau_tuned = w_a tau_a + w_b tau_b   (the departure time, the speed d r/d tau),
  rows   r_th = r_th(mean) - m1 (r_th(mean) - r_th(a))                    (the row's throat radius; exact),
         s_th = s(mean) - m1 (s(mean) - s(a))                              (the fitted profile's s, first order: the profile fit is not linear in the throat radius).
With m1 = 0 the reading is #266's/#267's reference reading bit for bit (check PROJ0). The readings and the fit are those of #296/#343: P4, y = M / r_th - M_0 = a g + b g^2 + c rdot,
plain least squares, M_0 = 0.223086, V3 (B = 0's r_th - 1 and rdot at the same eps subtracted).

    python3 settled_mass_projected.py planted [--mutate=NAME]                    the planted checks (PLP0, PLP1, PLP2, PLREC*), no real e11/e12 projected reading
    python3 settled_mass_projected.py analyze --raw=DIR [--part=dev|dryrun|record] [--mutate=NAME] [--baseline=FILE]
                         dev: no real e11/e12 projected reading; dryrun: the record's code path with m1 = 0 (reads nothing new); record: needs the raw README declared and pushed

Status words as in AGENTS.md: every number is numerical evidence. Writes DIR/projected_data.json (the table behind the graph).
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_b as b                 # noqa: E402
import settled_mass_eps as E               # noqa: E402
import settled_mass_eps_scan as es         # noqa: E402
import settled_mass_member as m            # noqa: E402
import settled_mass_mode1 as M1            # noqa: E402
import settled_mass_refit24 as r24         # noqa: E402
import settled_mass_second as S2           # noqa: E402

SQ2 = math.sqrt(2.0)
RAW_ROOT = M1.RAW_ROOT
RAW = os.path.join(RAW_ROOT, "I341-mac")
H = 0.005
EPS = 1e-2                                  # the issue's eps
EPS_T = 1e-3                                # #343's table
BAR_E12, BAR_14 = 6e-5, 5e-6                # the issue's: e12's in-sample error, the change of the other fourteen
BAR_PL = 0.05                               # the planted mode recovered to 5 %
SD_PL = 0.004                               # #340's PL3: the scatter of one measurement of m1
SCATTER_285 = 9.6e-5                        # #285: e12's P4 residual over eight roundoff realizations
KB = -1.41                                  # the planted second-order part (#318's PL1 B = 0 value)
KAPPA_S = -0.038                            # planted odd part of s: ds = KAPPA_S q / r_t, i.e. d gamma_1 = -3.8e-4 per unit m1 at eps = 1e-2 (#318's model)
DELTA12 = 1e-12
DELTA = {"e7": 1e-7, "B0.1": 1e-8, "e9": 1e-9, "e10": 1e-10, "e11": 1e-11, "e12": 1e-12}
M1_NAMES = ("e11", "e12")
MUT = None
PART = "record"
BASE = set()
results = []


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'REPORTED, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} reported, gating nothing), {nfail} gating checks failed, {nph} non-gating checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        want = sorted(set(MUTATIONS.get(MUT, [])) - BASE)
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# the projection
# --------------------------------------------------------------------------------------------------------------------
def m1_eff(m1, part):
    """m1 as used by one part of the reading (the mutations act here)."""
    if mut("m1_sign"):
        m1 = -m1
    if mut("m1_half"):
        m1 = 0.5 * m1
    if mut("proj_off"):
        return 0.0
    if (part, True) in (("loc", mut("locus_off")), ("rdot", mut("rdot_off")), ("rth", mut("rows_off")), ("s", mut("s_off"))):
        return 0.0
    if part == "s" and mut("s_sign"):
        return -m1
    if part == "loc" and mut("w_bias"):
        return m1 + 1e-9
    return m1


def weights(m1):
    wa, wb = 0.5 * (1.0 + m1), 0.5 * (1.0 - m1)
    return (wb, wa) if mut("w_swap") else (wa, wb)


def fit_s(row, name, rth):
    """s_th of the stored profile of the row ('m' the pair's mean, 'a' the collapse side) by #225's fit at the throat radius rth (not cached: the planted rows reuse keys)."""
    rr = np.array(row[f"rr_{name}"])
    if len(rr) < 3:
        return float("nan")
    return E.tl.fit_asym(b.ND, rth * (1.001 if mut("s_fit_radius") else 1.0), rr, np.array(row[f"Mp_{name}"]), np.array(row[f"Mm_{name}"]))[0]


def read_proj(e, eps, m1, weight_tau=True, weight_loc=True):
    """The member at departure (eps), with the pair's first-order mode m1 projected out of the locus and the rows; the throat's speed there. m1 = 0 is es.ref_read bit for bit.
    Returns dict(t_dep, g1, rth, rdot, s)."""
    nan = dict(t_dep=float("nan"), g1=float("nan"), rth=float("nan"), rdot=float("nan"), s=float("nan"))
    loc = e["loc"]
    sa, sb = loc["s_a"], loc["s_b"]
    common = np.intersect1d(sa, sb)
    ia, ib = np.searchsorted(sa, common), np.searchsorted(sb, common)
    ra, rb = loc["r_a"][ia], loc["r_b"][ib]
    odd = 0.5 * (rb - ra)
    wa, wb = weights(m1_eff(m1, "loc")) if weight_loc else (0.5, 0.5)
    td_ = b.departure_time(loc["t_a"][ia], wa * ra + wb * rb, odd, eps)
    rows = e["m"]["rows"]
    ts = np.array([x["t"] for x in rows])
    if not np.isfinite(td_) or td_ < ts[0] or td_ > ts[-1]:
        nan["t_dep"] = td_
        return nan
    k = min(max(int(np.searchsorted(ts, td_)), 1), len(rows) - 1)
    r0, r1 = rows[k - 1], rows[k]
    w = (td_ - r0["t"]) / (r1["t"] - r0["t"])
    mr, ms = m1_eff(m1, "rth"), m1_eff(m1, "s")
    vals = []
    for row in (r0, r1):
        rm, sm_ = row["r_th"] + 0.0, fit_s(row, "m", row["r_th"])
        if mr != 0.0:
            rm = rm - mr * (rm - row["r_th_a"])
        if ms != 0.0:
            sm_ = sm_ - ms * (sm_ - fit_s(row, "a", row["r_th_a"]))
        vals.append((rm, sm_))
    rt = vals[0][0] + w * (vals[1][0] - vals[0][0])
    st = vals[0][1] + w * (vals[1][1] - vals[0][1])
    t_mean = 0.5 * (loc["t_a"][ia] + loc["t_b"][ib])
    wa, wb = weights(m1_eff(m1, "rdot"))
    if weight_tau:
        tau = wa * loc["tau_a"][ia] + wb * loc["tau_b"][ib]
    else:
        tau = 0.5 * (loc["tau_a"][ia] + loc["tau_b"][ib])
    rd = E.td.rdot_local(tau, wa * ra + wb * rb)
    ok = np.isfinite(rd)
    rdot = float(np.interp(td_, t_mean[ok], rd[ok]))
    return dict(t_dep=td_, g1=b.gamma_of_s(st), rth=rt, rdot=rdot, s=st)


def m1_of_pair(name, T=None, fit=None):
    """#340's measurement for the stored pair name at h = 0.005: the two crossing pairs' m1 and their mean."""
    if mut("m1_trend_off"):
        M1.MUT = "trend_off"
    elif mut("m1_lam_off"):
        M1.MUT = "lam_off"
    else:
        M1.MUT = None
    if T is None:
        T, fit = M1.mac_scan(H)
    e = int(name[1:])
    v = M1.m1_of(T[e], e, fit)
    M1.MUT = None
    return v, 0.5 * (v[0] + v[1])


# --------------------------------------------------------------------------------------------------------------------
# planted pairs with both sides (the rows carry the collapse side's throat and profile)
# --------------------------------------------------------------------------------------------------------------------
def planted_sided(delta, K, m1=0.0, h=H, kap=KAPPA_S):
    """The mean throat locus r_t + K eps^2 r_t + m1 q, odd q = Q0 delta e^{lambda t} r_t (as #318's planted_pair); rows every 0.5 in t from the exact static member of the mean's and of the collapse
    side's (r_th, s): r_th(mean) = r_t + K eps^2 r_t + m1 q, r_th(a) = r_th(mean) - q, s(mean) = s_0 + m1 ds, s(a) = s(mean) - ds, ds = kap q / r_t."""
    dt = h / SQ2
    t = np.arange(2.0, 34.0, dt)
    rt, _ = m.planted_traj(t)
    q = m.Q0 * delta * np.exp(m.LAM_T * t) * rt
    sh = K * (q / rt) ** 2 * rt + m1 * q
    s = np.arange(len(t))
    loc = dict(s_a=s, s_b=s, t_a=t, t_b=t, tau_a=0.97 * t, tau_b=0.97 * t, r_a=rt + sh - q, r_b=rt + sh + q)
    r_pts = np.array(E.tl.STALL["r_pts"], float)
    rows = []
    for tk in np.arange(3.0, 30.0 + 1e-9, 0.5):
        rk, gk = (float(x[()]) for x in m.planted_traj(np.array(tk)))
        qk = m.Q0 * delta * math.exp(m.LAM_T * tk) * rk
        r_m = rk + K * (qk / rk) ** 2 * rk + m1 * qk
        r_a = r_m - qk
        dsk = kap * qk / rk
        s0 = gk / math.sqrt(1.0 + gk * gk)
        s_m = s0 + m1 * dsk
        s_a = s_m - dsk
        Mp_m, Mm_m = E.tl.member_M(2, r_m, s_m, r_pts * r_m)
        Mp_a, Mm_a = E.tl.member_M(2, r_a, s_a, r_pts * r_a)
        rows.append(dict(s=int(round(tk * SQ2 / h)), t=float(tk), r_th=r_m, r_th_a=r_a, rr_m=(r_pts * r_m).tolist(), Mp_m=Mp_m.tolist(), Mm_m=Mm_m.tolist(),
                         rr_a=(r_pts * r_a).tolist(), Mp_a=Mp_a.tolist(), Mm_a=Mm_a.tolist(), s_m_true=s_m, s_a_true=s_a))
    return dict(h=h, loc=loc, m=dict(rows=rows))


def planted_model(delta, K, m1, eps, kap=KAPPA_S):
    """The shifts of the reading by the mode, evaluated analytically from the planted formulas (independent of the reader): t_dep of the tuned pair, the rows' linear interpolation of
    m1 q, d(m1 q)/d tau at t_dep, and m1 ds mapped to gamma_1."""
    def q_of(tt):
        rt = float(m.planted_traj(np.array(tt))[0][()])
        return m.Q0 * delta * math.exp(m.LAM_T * tt) * rt, rt

    def f(tt):
        q, rt = q_of(tt)
        return q / (rt + K * (q / rt) ** 2 * rt) - eps

    tdep = brentq(f, 5.0, 25.0, xtol=1e-14)         # q / r_t = 1.6e-2 delta e^{1.15 t} crosses eps near t = 23.6 at delta = 1e-12
    tk0 = 3.0 + 0.5 * math.floor((tdep - 3.0) / 0.5)
    w = (tdep - tk0) / 0.5
    qk = [q_of(tk0)[0], q_of(tk0 + 0.5)[0]]
    rk = [q_of(tk0)[1], q_of(tk0 + 0.5)[1]]
    dr = m1 * (qk[0] + w * (qk[1] - qk[0]))
    ds = [kap * qk[j] / rk[j] for j in (0, 1)]
    dsm = m1 * (ds[0] + w * (ds[1] - ds[0]))
    g0 = float(m.planted_traj(np.array(tk0))[1][()])
    s0 = g0 / math.sqrt(1.0 + g0 * g0)
    dg = dsm * (1.0 - s0 * s0) ** -1.5
    hh = 1e-5
    dqdt = (q_of(tdep + hh)[0] - q_of(tdep - hh)[0]) / (2 * hh)
    dv = m1 * dqdt / 0.97
    return dict(t_dep=tdep, dr=dr, dg=dg, dv=dv)


CO15 = None


def co15():
    global CO15
    if CO15 is None:
        CO15 = np.array([x[0] for x in S2.parse296()["co15"]], float)
    return CO15


def fval(rd):
    """The form's predicted M at a reading dict (g1, rth, rdot): r_th (M_0 + a g + b g^2 + c rdot) with #296's fifteen coefficients (the planted checks' weights)."""
    a, b_, c = co15()
    return rd["rth"] * (E.M0 + a * rd["g1"] + b_ * rd["g1"] ** 2 + c * rd["rdot"])


def sdev(rd, r0):
    """The change of the form's residual M - predicted by the mode: minus the change of the prediction against the reading r0 without the mode."""
    return -(fval(rd) - fval(r0))


# --------------------------------------------------------------------------------------------------------------------
# readings of the members with the projection
# --------------------------------------------------------------------------------------------------------------------
def proj_sets(P, B0, eps, m1map):
    """name -> (gamma_1, r_th, rdot_th) of REF-V3 at eps, the members in m1map read with their mode projected out (the others with m1 = 0, i.e. as es.reading_sets); also the raw reads."""
    b_ref = es.ref_read(B0, eps)
    R, raw = {}, {}
    for p in P:
        n = p["name"]
        mm = m1map.get(n, 0.0)
        if PART != "record" and n in M1_NAMES and mm != 0.0:
            raise RuntimeError(f"part {PART}: {n} must not be read with m1 != 0")
        rd = read_proj(p["e"], eps, mm)
        raw[n] = rd
        R[n] = (rd["g1"], rd["rth"] - (b_ref["rth"] - 1.0), rd["rdot"] - b_ref["rdot"])
    return R, raw


def acc_eval(R, Mv, names):
    """e12's in-sample error in the fit over `names` and the change of the other names' in-sample errors against the fit over `names` without e12."""
    sc = r24.scan_fit(R, Mv, names, ())
    f14 = tuple(n for n in names if n != "e12")
    sc14 = r24.scan_fit(R, Mv, f14, ())
    ins14 = np.array([sc["ins"][j] for j, n in enumerate(names) if n != "e12"])
    return dict(e12=float(sc["ins"][names.index("e12")]), ch14=ins14 - sc14["ins"], co=sc["co"], co14=sc14["co"], ins=sc["ins"], ins14=sc14["ins"], loo=sc["loo"])


# --------------------------------------------------------------------------------------------------------------------
# the planted checks
# --------------------------------------------------------------------------------------------------------------------
M_PL = (-0.14, -0.05, -0.045, 0.045, 0.05, 0.14)
_PAIRS = {}


def pair(delta, K, m1):
    key = (delta, K, m1, KAPPA_S * (1.2 if mut("plant_kappa") else 1.0))
    if key not in _PAIRS:
        _PAIRS[key] = planted_sided(delta, K, m1 * (1.2 if mut("plant_scale") else 1.0), kap=key[3])
    return _PAIRS[key]


def check_plp0():
    """PLP0: the planted rows' profile fit returns the planted s of the mean and of the collapse side."""
    pr = pair(DELTA12, KB, -0.05)
    worst = 0.0
    for row in pr["m"]["rows"][::6]:
        worst = max(worst, abs(fit_s(row, "m", row["r_th"]) - row["s_m_true"]), abs(fit_s(row, "a", row["r_th_a"]) - row["s_a_true"]))
    check("PLP0", "the planted rows' profile fit (every sixth row, mean and collapse side) returns the planted s to 1e-8", worst <= 1e-8, f"max |fit - planted| {worst:.1e}")


def check_plp1():
    """PLP1: a planted first-order mode m1 in the mean through the reader without and with the projection (m1 supplied): the unprojected shifts equal the analytic model to 5 %
    (the plant is the mode), the projected reading differs from the reading without the mode by under 5 % of that shift in r_th, rdot_th, gamma_1 and in the form's residual."""
    ok, det, worst_u, worst_p = True, [], 0.0, 0.0
    base = pair(DELTA12, KB, 0.0)
    r0 = read_proj(base, EPS, 0.0)
    for m_pl in M_PL:
        pl = pair(DELTA12, KB, m_pl)
        ru, rp = read_proj(pl, EPS, 0.0), read_proj(pl, EPS, m_pl)
        mod = planted_model(DELTA12, KB, m_pl, EPS)
        su, sp_ = sdev(ru, r0), sdev(rp, r0)
        for key, model in (("rth", mod["dr"]), ("rdot", mod["dv"]), ("g1", mod["dg"])):
            eu = abs((ru[key] - r0[key]) - model) / abs(model)
            ep = abs(rp[key] - r0[key]) / abs(model)
            worst_u, worst_p = max(worst_u, eu), max(worst_p, ep)
            ok = ok and eu <= BAR_PL and ep <= BAR_PL
        worst_p = max(worst_p, abs(sp_) / abs(su))
        ok = ok and abs(sp_) <= BAR_PL * abs(su)
        det.append(f"m1 {m_pl:+.3f}: unprojected d(r_th, rdot, g1) {ru['rth'] - r0['rth']:+.2e}, {ru['rdot'] - r0['rdot']:+.2e}, {ru['g1'] - r0['g1']:+.2e} (model {mod['dr']:+.2e}, "
                   f"{mod['dv']:+.2e}, {mod['dg']:+.2e}); S {su:+.2e} -> {sp_:+.1e}")
    check("PLP1", "a planted first-order mode m1 = -0.14, -0.05, -0.045, +0.045, +0.05, +0.14 (delta = 1e-12, K = -1.41, eps = 1e-2) shifts the unprojected reading as the analytic model (5 %) and the projection "
          "with m1 supplied removes it to 5 % in r_th, rdot_th, gamma_1 and the residual S", ok, f"worst unprojected-vs-model {worst_u:.1e}, worst projected remainder {worst_p:.1e}")
    for d_ in det:
        print("    " + d_)


def planted_m1_chain(m_pl, nseed=16, h=H):
    """#340's PL3 ensemble: the scan e7-e10 planted with m1 = 0, e12 planted with m_pl, random sub-step phases; the measured m1 (mean of the two crossing pairs) per seed."""
    out = []
    for sd in range(nseed):
        rng = np.random.default_rng(3400 + sd)
        if mut("m1_plant_scale"):
            M1.MUT = "plant_scale"
        Tsc = {e: M1.times(*M1.planted_cross(e, 0.0, h, rng), h) for e in M1.FIT_E}
        if mut("m1_trend_off"):
            M1.MUT = "trend_off"
        elif mut("m1_lam_off"):
            M1.MUT = "lam_off"
        else:
            M1.MUT = None
        fit = M1.fit_scan([-e for e in M1.FIT_E], [Tsc[e] for e in M1.FIT_E])
        if mut("m1_plant_scale"):
            M1.MUT = "plant_scale"
        T = M1.times(*M1.planted_cross(12, m_pl, h, rng), h)
        M1.MUT = "trend_off" if mut("m1_trend_off") else ("lam_off" if mut("m1_lam_off") else None)
        v = M1.m1_of(T, 12, fit)
        M1.MUT = None
        out.append(0.5 * (v[0] + v[1]))
    return np.array(out)


def check_plp2():
    """PLP2: the planted mode through the whole chain: planted crossing times -> m1 (#340) -> the projection of the planted pair."""
    base = pair(DELTA12, KB, 0.0)
    r0 = read_proj(base, EPS, 0.0)
    ok, rows, worst = True, [], 0.0
    for m_pl in (-0.14, -0.045, 0.045, 0.14):
        pl = pair(DELTA12, KB, m_pl)
        mh = planted_m1_chain(m_pl)
        su = sdev(read_proj(pl, EPS, 0.0), r0)
        sp_ = np.array([sdev(read_proj(pl, EPS, float(x)), r0) for x in mh])
        err, sd = abs(mh.mean() - m_pl), float(mh.std(ddof=1))
        rem = abs(float(sp_.mean())) / abs(su)
        worst = max(worst, err / abs(m_pl), rem)
        this = err <= BAR_PL * abs(m_pl) and sd <= SD_PL and rem <= BAR_PL
        ok = ok and this
        rows.append(f"m1 {m_pl:+.3f}: recovered mean {mh.mean():+.4f} (error {err / abs(m_pl):.1%}, sd {sd:.4f}); S unprojected {su:+.2e}, projected mean {sp_.mean():+.1e} (sd {sp_.std(ddof=1):.1e}); "
                    f"remainder {rem:.1%}")
    check("PLP2", "planted m1 = -0.14, -0.045, +0.045, +0.14 through the chain (planted crossing times, 16 phases, #340's measurement, the projection): m1 recovered to 5 % in the mean over phases, "
          "scatter <= 0.004, and the mean remainder of the mode's effect on the residual <= 5 %", ok, f"worst relative error or remainder {worst:.1%}")
    for r_ in rows:
        print("    " + r_)


def plrec_sets(P, B0, m_pl, eps=EPS, mhat=None):
    """The planted record: the fifteen's V3 readings (the real ones) with e12's replaced by the planted pair's; the plateau of every member from the exact law with #296's fifteen's coefficients
    at its own reading (the planted e12's at its reading without the mode). Returns the readings with the mode and without, projected (m1 = mhat or m_pl) and not, and M."""
    names = r24.FIFTEEN
    Rbase = es.reading_sets(P, B0, eps)[0]["REF-V3"]
    b_ref = es.ref_read(B0, eps)
    v3 = lambda r: (r["g1"], r["rth"] - (b_ref["rth"] - 1.0), r["rdot"] - b_ref["rdot"])      # noqa: E731
    base, pl = pair(DELTA12, KB, 0.0), pair(DELTA12, KB, 0.0 if mut("plant_off") else m_pl)
    mh = m_pl if mhat is None else mhat
    R0 = {n: Rbase[n] for n in names}
    R0["e12"] = v3(read_proj(base, eps, 0.0))
    a, b_, c = co15()
    Mv = {n: R0[n][1] * (E.M0 + a * R0[n][0] + b_ * R0[n][0] ** 2 + c * R0[n][2]) for n in names}
    if mut("plateau_kick"):
        Mv["B0.05"] += 1e-4
    Ru, Rp = dict(R0), dict(R0)
    Ru["e12"] = v3(read_proj(pl, eps, 0.0))
    Rp["e12"] = v3(read_proj(pl, eps, mh))
    return R0, Ru, Rp, Mv


def check_plrec(P, B0):
    """PLREC: the acceptance criteria on a planted record, same functions as the record's ACC2 and ACC3: the fifteen's V3 readings of eps = 1e-2 (e12's planted with the mode m1), the plateau from an exact law."""
    names = r24.FIFTEEN
    ok0 = ok_u = ok2 = ok3 = True
    rows = []
    for m_pl in (-0.047, 0.047, -0.14):
        R0, Ru, Rp, Mv = plrec_sets(P, B0, m_pl)
        a0, au, ap = (acc_eval(R_, Mv, names) for R_ in (R0, Ru, Rp))
        z = max(abs(a0["e12"]), float(np.max(np.abs(a0["ins"]))))
        ok0 = ok0 and z <= 1e-12
        ok_u = ok_u and abs(au["e12"]) > BAR_E12 and float(np.max(np.abs(au["ch14"]))) > BAR_14
        ok2 = ok2 and abs(ap["e12"]) <= BAR_E12
        ok3 = ok3 and float(np.max(np.abs(ap["ch14"]))) <= BAR_14
        rows.append(f"m1 {m_pl:+.3f}: without the mode max |in-sample| {z:.1e}; with the mode e12 {au['e12']:+.2e}, fourteen's change max {np.max(np.abs(au['ch14'])):.1e}; "
                    f"projected e12 {ap['e12']:+.1e}, fourteen's change max {np.max(np.abs(ap['ch14'])):.1e}")
    check("PLREC0", "the planted record without the mode: the fit returns the law's in-sample errors under 1e-12", ok0, rows[0].split(';')[0])
    check("PLREC_U", "the planted record with the mode, unprojected: e12's in-sample error exceeds 6e-5 and the change of the fourteen exceeds 5e-6 (the plant bites)", ok_u)
    check("PLREC2", "the planted record, mode projected out with m1 supplied: e12's in-sample error is <= 6e-5", ok2)
    check("PLREC3", "the planted record, mode projected out with m1 supplied: the fourteen's in-sample errors change by <= 5e-6 against the fit of the fourteen", ok3)
    for r_ in rows:
        print("    " + r_)
    # noisy m1 through the chain: reported
    m_pl = -0.047
    mh = planted_m1_chain(m_pl)
    e12s, chs = [], []
    for x in mh:
        R0, Ru, Rp, Mv = plrec_sets(P, B0, m_pl, mhat=float(x))
        ap = acc_eval(Rp, Mv, names)
        e12s.append(ap["e12"])
        chs.append(float(np.max(np.abs(ap["ch14"]))))
    e12s = np.array(e12s)
    check("PLREC_N", "the planted record with m1 = -0.047 measured through the chain (16 phases): e12's in-sample error rms, and the fourteen's largest change", float(np.sqrt(np.mean(e12s ** 2))) <= BAR_E12,
          f"rms {np.sqrt(np.mean(e12s ** 2)):.1e}, max |e12| {np.max(np.abs(e12s)):.1e}; fourteen's change max over phases {max(chs):.1e}", ph=True)


# --------------------------------------------------------------------------------------------------------------------
# the real members
# --------------------------------------------------------------------------------------------------------------------
def parse343():
    """#343's printed REF-V3 'with e12' leave-the-delta-route-out misses at eps = 1e-3 (the fixed text of its output)."""
    import re
    out = None
    for ln in open(os.path.join(HERE, "settled_mass_refit24_output.txt")):
        if "[FAIL] PLO_delta_REF-V3_with" in ln:
            mt = re.search(r"\(M - pred (.*)\)", ln)
            out = [E.pnum(x.strip()) for x in mt.group(1).replace("+", "").split(",")]      # (value, half a unit of the printed last digit)
    return out


def t12(R, Mv):
    """#296's T1 (fit the nine of #267, predict #283's six) and T2 (fit the fifteen, predict #295's three) on the readings R: the signed misses M - pred."""
    nine, six, three = E.TRAIN9, E.SIX, E.THREE
    return np.array(r24.scan_fit(R, Mv, nine, six)["res"], float), np.array(r24.scan_fit(R, Mv, nine + six, three)["res"], float)


def check_real_reproductions(P, B0, byname):
    members = tuple(p["name"] for p in P)
    # PROJ0: m1 = 0 is the reference reading bit for bit, every member, eps = 1e-3 and 1e-2
    bad = []
    for eps in (EPS_T, EPS):
        for p in P:
            ref = es.ref_read(p, eps)
            rd = read_proj(p["e"], eps, 0.0)
            for k in ("t_dep", "g1", "rth", "rdot"):
                if not np.array_equal(np.array(ref[k]), np.array(rd[k]), equal_nan=True):
                    bad.append(f"{p['name']}@{eps:g} {k}")
    check("PROJ0", "with m1 = 0 the projected reading (t_dep, gamma_1, r_th, rdot_th) of every one of the 24 members at eps = 1e-3 and 1e-2 equals es.ref_read bit for bit", not bad, f"differing {bad[:4]}" if bad else f"{2 * 4 * len(P)} numbers")
    # REP15: the fifteen at eps = 1e-2, REF: #296's printed coefficients and in-sample errors
    p296 = S2.parse296()
    R = es.reading_sets(P, B0, EPS)[0]["REF"]
    Mv = {p["name"]: p["M"] for p in P}
    fifteen = tuple(n for n in r24.FIFTEEN if not (mut("rep15_drop") and n == "B0.05"))
    sc = r24.scan_fit(R, Mv, fifteen, ())
    dco = float(np.max(np.abs(sc["co"] - np.array([x[0] for x in p296["co15"]]))))
    din = max(abs(1e6 * float(sc["ins"][j]) - p296["ins15"][n]) for j, n in enumerate(fifteen))
    check("REP15", "the fifteen's refit at eps = 1e-2 (REF) has #296's printed (a, b, c) to 5e-7 and in-sample errors (x1e-6, integers) to 0.5", dco <= 5e-7 and din <= 0.5, f"max coefficient difference {dco:.1e}, in-sample {din:.2f} x1e-6; e12 {1e6 * sc['ins'][fifteen.index('e12')]:+.1f} x1e-6")
    # REP343: LO_delta at eps = 1e-3, REF-V3: #343's printed misses
    R3 = es.reading_sets(P, B0, EPS_T)[0]["REF" if mut("rep343_ref") else "REF-V3"]
    fit = tuple(n for n in members if n not in r24.ROUTES_FULL["delta"])
    sc = r24.scan_fit(R3, Mv, fit, r24.ROUTES_FULL["delta"])
    p343 = parse343()
    dd = max(abs(float(x) - y[0]) / y[1] for x, y in zip(sc["res"], p343))
    check("REP343", "the 19 outside the delta route at eps = 1e-3, REF-V3, predict e7, e9, e10, e11, e12 as #343 printed (each within half a unit of its printed last digit)", dd <= 1.0,
          f"max difference {dd:.2f} half-units; misses {', '.join(f'{x:+.2e}' for x in sc['res'])}")
    # REP296V3: T1 and T2 under V3 at eps = 1e-2 without a projection: #296's printed 7.76e-5 and 3.65e-5
    R32 = es.reading_sets(P, B0, EPS)[0]["REF" if mut("rep296_ref") else "REF-V3"]
    t1, t2 = t12(R32, Mv)
    d1, d2 = abs(float(np.max(np.abs(t1))) - 7.76e-5), abs(float(np.max(np.abs(t2))) - 3.65e-5)
    check("REP296V3", "T1 and T2 of #296 under V3 at eps = 1e-2 (fixed M_0, no projection): max |M - pred| 7.76e-5 and 3.65e-5 as printed (each within half a unit of the last digit)", d1 <= 5.0e-8 and d2 <= 5.0e-8,
          f"T1 {float(np.max(np.abs(t1))):.3e}, T2 {float(np.max(np.abs(t2))):.3e}")
    return R, Mv


def check_config():
    bar = 7e-5 if mut("cfg_off") else BAR_E12
    ok = abs(E.M0 - 0.223086) < 1e-12 and bar == 6e-5 and BAR_14 == 5e-6 and EPS == 1e-2 and len(r24.FIFTEEN) == 15 and M1.FIT_E == (7, 8, 9, 10) and E.H_FIN == H
    check("CFG", "M_0 = 0.223086, the bars 6e-5 and 5e-6, eps = 1e-2, the fifteen of #295, the trend points e7-e10, h = 0.005", ok, f"M_0 {E.M0}, bars {BAR_E12}, {BAR_14}")


def git_declared():
    """The record refuses to run until the raw README with 'Stage 2: criteria declared' is committed and pushed in the raw clone."""
    readme = os.path.join(RAW, "README.md")
    if not os.path.exists(readme) or "Stage 2: criteria declared" not in open(readme).read():
        return False, "README.md missing or without 'Stage 2: criteria declared'"
    g = lambda *a: subprocess.run(["git", "-C", RAW_ROOT] + list(a), capture_output=True, text=True)       # noqa: E731
    if g("status", "--porcelain", "I341-mac/README.md").stdout.strip():
        return False, "I341-mac/README.md has uncommitted changes"
    if g("log", "origin/main..HEAD", "--oneline", "--", "I341-mac/README.md").stdout.strip():
        return False, "I341-mac/README.md is committed but not pushed"
    return True, "committed and pushed"


def fmt(x):
    return f"{x:+.2e}"


def record_checks(P, B0, byname, R_ref, Mv, raw):
    """ACC2, ACC3 and the reported comparisons on the real e11/e12 pairs, the record's only use of a nonzero m1."""
    members = tuple(p["name"] for p in P)
    T, fit = M1.mac_scan(H)
    m1v = {}
    for n in M1_NAMES:
        v, mean = m1_of_pair(n, T, fit)
        if PART == "dryrun":
            mean = 0.0                      # the code path of the record with m1 = 0: reads nothing new
        m1v[n] = mean
        print(f"    m1({n}) = {v[0]:+.5f}, {v[1]:+.5f}; mean {mean:+.5f}")
    names = r24.FIFTEEN
    R_p, rawp = proj_sets(P, B0, EPS, m1v)
    u, p = acc_eval(R_ref_v3(P, B0, EPS), Mv, names), acc_eval(R_p, Mv, names)
    f14 = tuple(n for n in names if n != "e12")
    # reported readings
    for n in M1_NAMES:
        r0, r1 = es.ref_read(byname[n], EPS), rawp[n]
        print(f"    {n} at eps = 1e-2: unprojected t_dep {r0['t_dep']:.4f}, g1 {r0['g1']:.6f}, r_th {r0['rth']:.7f}, rdot {r0['rdot']:+.6e}; projected t_dep {r1['t_dep']:.4f}, g1 {r1['g1']:.6f}, "
              f"r_th {r1['rth']:.7f}, rdot {r1['rdot']:+.6e}")
    check("ACC2", "e12's in-sample error of the fifteen's refit at eps = 1e-2 (REF-V3), e11 and e12 with their mode projected out, is <= 6e-5", abs(p["e12"]) <= BAR_E12,
          f"e12 {fmt(p['e12'])} (unprojected {fmt(u['e12'])}); (a, b, c) = {p['co'][0]:+.5f}, {p['co'][1]:+.5f}, {p['co'][2]:+.5f}; unprojected {u['co'][0]:+.5f}, {u['co'][1]:+.5f}, {u['co'][2]:+.5f}")
    ch = np.array(p["ch14"])
    check("ACC3", "the other fourteen's in-sample errors in that fit change by <= 5e-6 against the fit of the fourteen without e12 (the issue's 'change', read as the effect of bringing e12 back)",
          float(np.max(np.abs(ch))) <= BAR_14, f"max {float(np.max(np.abs(ch))):.2e} ({names[int(np.argmax(np.abs(np.insert(ch, names.index('e12'), 0.0))))] if len(ch) else ''}); unprojected e12 in the fifteen: max change {float(np.max(np.abs(u['ch14']))):.2e}")
    # the other reading of 'change': against the unprojected fifteen
    ch_u = np.array([p["ins"][j] - u["ins"][j] for j, n in enumerate(names) if n != "e12"])
    check("ACC3b", "the other reading of the issue: the fourteen's in-sample errors change by <= 5e-6 between the unprojected and the projected fifteen", float(np.max(np.abs(ch_u))) <= BAR_14, f"max {float(np.max(np.abs(ch_u))):.2e}", ph=True)
    # #296's T1 and T2, V3, with the projection (the issue's 'Why': 8e-5 with e12, 2e-5 without)
    R_u = R_ref_v3(P, B0, EPS)
    t1u, t2u = t12(R_u, Mv)
    t1p, t2p = t12(R_p, Mv)
    for lab, a_, b_, tn in (("T1", t1u, t1p, E.SIX), ("T2", t2u, t2p, E.THREE)):
        check(f"{lab}V3", f"{lab} of #296 under V3 at eps = 1e-2 with e11 and e12 projected: max |M - pred| <= 6e-5", float(np.max(np.abs(b_))) <= BAR_E12,
              f"unprojected {float(np.max(np.abs(a_))):.2e}, projected {float(np.max(np.abs(b_))):.2e}; projected " + ", ".join(f"{n} {fmt(x)}" for n, x in zip(tn, b_)), ph=True)
    # the third reading of 'the other fourteen change': their readings' effect on the prediction of the projected fifteen
    def pm(Rn, co, n):
        g, r, v = Rn[n]
        return r * (E.M0 + co[0] * g + co[1] * g * g + co[2] * v)
    dm = {n: pm(R_p, p["co"], n) - pm(R_u, p["co"], n) for n in names if n != "e12"}
    nz = [n for n in dm if dm[n] != 0.0]
    worst = max(dm, key=lambda n: abs(dm[n]))
    check("ACC3c", "the third reading of the issue: the fourteen's readings change the fifteen's prediction by <= 5e-6", abs(dm[worst]) <= BAR_14,
          f"only {', '.join(nz)} change; {worst} by {fmt(dm[worst])} (m1 {m1v.get(worst, 0.0):+.4f})", ph=True)
    return m1v, R_p, rawp, u, p, T, fit


def R_ref_v3(P, B0, eps):
    return es.reading_sets(P, B0, eps)[0]["REF-V3"]


def lo_delta(R, Mv, members):
    fit = tuple(n for n in members if n not in r24.ROUTES_FULL["delta"])
    sc = r24.scan_fit(R, Mv, fit, r24.ROUTES_FULL["delta"])
    return sc["res"], sc["co"]


def analyze(raw):
    t0 = time.time()
    global PART
    if PART == "record" and MUT is None:
        ok, why = git_declared()
        if not ok:
            raise SystemExit(f"the record refuses to run: {why}")
    es.PART = "record"
    P, B0 = es.load("record")
    byname = {p["name"]: p for p in P}
    members = tuple(p["name"] for p in P)
    print(f"== part {PART}: {len(members)} members, B0, h = {H}, eps = {EPS:g} (and {EPS_T:g} for #343's table), mutation {MUT}")
    check_config()
    check_plp0()
    check_plp1()
    check_plp2()
    check_plrec(P, B0)
    R_ref, Mv = check_real_reproductions(P, B0, byname)
    if PART == "dev":
        return finish(t0)
    print("\n== the real pairs")
    m1v, R_p, rawp, u, p, T, fit = record_checks(P, B0, byname, R_ref, Mv, raw)
    names = r24.FIFTEEN
    print("\n== the fifteen's in-sample errors at eps = 1e-2 (REF-V3, x1e-6): unprojected -> projected")
    for j, n in enumerate(names):
        print(f"    {n:7s} {1e6 * u['ins'][j]:+8.1f} -> {1e6 * p['ins'][j]:+8.1f}   loo {1e6 * u['loo'][j]:+8.1f} -> {1e6 * p['loo'][j]:+8.1f}")
    print(f"    max |in-sample| {1e6 * np.max(np.abs(u['ins'])):.1f} -> {1e6 * np.max(np.abs(p['ins'])):.1f}; max |loo| {1e6 * np.max(np.abs(u['loo'])):.1f} -> {1e6 * np.max(np.abs(p['loo'])):.1f}")
    # T3: the delta route left out, both eps
    data = dict(m1=m1v, names=list(names), ins_u=[float(x) for x in u["ins"]], ins_p=[float(x) for x in p["ins"]], loo_u=[float(x) for x in u["loo"]], loo_p=[float(x) for x in p["loo"]],
                co_u=[float(x) for x in u["co"]], co_p=[float(x) for x in p["co"]], delta={k: v for k, v in DELTA.items()}, lo={})
    print("\n== T3 (reported): the 19 outside the delta route predict e7, e9, e10, e11, e12; #285's roundoff scatter of e12's residual is 9.6e-5")
    for eps in (EPS_T, EPS):
        Rb = R_ref_v3(P, B0, eps)
        Rq, rq = proj_sets(P, B0, eps, m1v)
        res_u, co_u = lo_delta(Rb, Mv, members)
        res_p, co_p = lo_delta(Rq, Mv, members)
        dn = list(r24.ROUTES_FULL["delta"])
        print(f"    eps {eps:g}: unprojected misses " + ", ".join(f"{n} {fmt(x)}" for n, x in zip(dn, res_u)))
        print(f"    eps {eps:g}: projected misses   " + ", ".join(f"{n} {fmt(x)}" for n, x in zip(dn, res_p)))
        i12 = dn.index("e12")
        check(f"T3_{eps:g}", f"leaving the delta route out at eps = {eps:g} (REF-V3), e12's projected miss against #285's roundoff scatter 9.6e-5 and the 6e-5 bar", abs(res_p[i12]) <= SCATTER_285,
              f"e12 {fmt(res_p[i12])} (unprojected {fmt(res_u[i12])}); largest |miss| over the five {float(np.max(np.abs(res_p))):.2e} (unprojected {float(np.max(np.abs(res_u))):.2e}); inside 6e-5 bar: {float(np.max(np.abs(res_p))) <= BAR_E12}", ph=True)
        data["lo"][f"{eps:g}"] = dict(names=dn, unprojected=[float(x) for x in res_u], projected=[float(x) for x in res_p])
    # post hoc
    print("\n== POST HOC (declared in the README, gates nothing)")
    ph_m1_sensitivity(P, B0, Mv, m1v, T, fit, data)
    ph_tau_and_eps(P, B0, Mv, m1v, byname)
    os.makedirs(raw, exist_ok=True)
    json.dump(data, open(os.path.join(raw, "projected_data.json"), "w"), indent=1)
    return finish(t0)


def ph_m1_sensitivity(P, B0, Mv, m1v, T, fit, data):
    """e12's in-sample error and its leave-the-delta-route-out miss against the m1 used, the m1 that zeroes the in-sample error, and each crossing pair's m1 on its own."""
    names = r24.FIFTEEN
    v12, mean12 = m1_of_pair("e12", T, fit)
    if PART == "dryrun":
        v12, mean12 = (0.0, 0.0), 0.0
    print("    e12's in-sample error (fifteen, eps = 1e-2) and leave-delta-out miss (eps = 1e-3, 1e-2) against the m1 projected out (e11 at its measured value):")
    rows = []
    for lab, x in (("0", 0.0), ("pair 1", v12[0]), ("pair 2", v12[1]), ("mean", mean12), ("2 x mean", 2 * mean12)) + ((("-0.02", -0.02), ("-0.07", -0.07), ("-0.10", -0.10)) if PART == "record" else ()):
        mm = dict(m1v)
        mm["e12"] = x
        Rq, _ = proj_sets(P, B0, EPS, mm)
        a = acc_eval(Rq, Mv, names)
        row = [lab, x, a["e12"], float(np.max(np.abs(a["ch14"])))]
        for eps in (EPS_T, EPS):
            Rq2, _ = proj_sets(P, B0, eps, mm)
            res, _ = lo_delta(Rq2, Mv, tuple(p["name"] for p in P))
            row.append(float(res[-1]))
        rows.append(row)
        print(f"      m1 {lab:9s} {x:+.4f}: in-sample e12 {fmt(a['e12'])}, fourteen's change max {row[3]:.2e}; leave-delta-out e12 miss {fmt(row[4])} (1e-3), {fmt(row[5])} (1e-2)")
    # the m1 at which e12's in-sample error is zero
    def f_(x):
        mm = dict(m1v)
        mm["e12"] = x
        Rq, _ = proj_sets(P, B0, EPS, mm)
        return acc_eval(Rq, Mv, names)["e12"]
    if PART != "record":
        print("      (dry run: the root of e12's in-sample error is not searched)")
        data["m1_scan"] = rows
        return
    try:
        x0 = brentq(f_, -0.3, 0.1, xtol=1e-6)
        print(f"      m1 at which e12's in-sample error is zero: {x0:+.4f} (measured {mean12:+.4f}; the realizations' sd at delta = 1e-12 is 0.0875 (#340))")
        data["m1_zero"] = x0
    except ValueError:
        print("      no root of e12's in-sample error for m1 in [-0.3, 0.1]")
    data["m1_scan"] = rows


def ph_tau_and_eps(P, B0, Mv, m1v, byname):
    """The speed read with tau unweighted (the plant does not exercise the weights of tau), and e12's in-sample error at the other eps of the grid."""
    for n in M1_NAMES:
        e = byname[n]["e"]
        a, b_ = read_proj(e, EPS, m1v[n]), read_proj(e, EPS, m1v[n], weight_tau=False)
        print(f"    {n}: rdot at eps = 1e-2 with tau projected {a['rdot']:+.8e}, tau unweighted {b_['rdot']:+.8e}; difference {a['rdot'] - b_['rdot']:+.1e}")
        c_ = read_proj(e, EPS, m1v[n], weight_loc=False)
        print(f"    {n}: t_dep with the locus weighted {a['t_dep']:.6f}, unweighted {c_['t_dep']:.6f}; difference {a['t_dep'] - c_['t_dep']:+.1e}; r_th {a['rth'] - c_['rth']:+.1e}, rdot {a['rdot'] - c_['rdot']:+.1e}")
    names = r24.FIFTEEN
    for eps in es.GRID:
        Rb = R_ref_v3(P, B0, eps)
        Rq, _ = proj_sets(P, B0, eps, m1v)
        ub, pq = acc_eval(Rb, Mv, names), acc_eval(Rq, Mv, names)
        print(f"    eps {eps:g}: e12 in-sample {fmt(ub['e12'])} -> {fmt(pq['e12'])}; max |in-sample| {float(np.max(np.abs(ub['ins']))):.2e} -> {float(np.max(np.abs(pq['ins']))):.2e}")


# Effects computed in the development sweep (raw dev/mut/<name>.3.log, baseline dev/analyze_dev.3.log), declared before the record. A mutation's effect is the set of checks it newly fails, reported
# ones included. ACC2 and ACC3 act on real e11/e12 with m1 != 0, which the development partition refuses: their effects are declared equal to PLREC2 and PLREC3's, on the planted record.
# locus_off is blind: the locus weights move only the departure time, by about m1 eps (4e-4 in t at e12), below every bar of the planted checks.
_PL = ["PLP1", "PLP2", "PLREC2", "PLREC3", "PLREC_N"]
MUTATIONS = {
    "cfg_off": ["CFG"],
    "m1_sign": _PL, "m1_half": _PL, "proj_off": _PL, "rdot_off": _PL, "rows_off": _PL, "w_swap": _PL, "plant_scale": _PL,
    "locus_off": [],
    "s_off": ["PLP1"], "s_sign": ["PLP1", "PLREC3"], "plant_kappa": ["PLP1"],
    "s_fit_radius": ["PLP0", "PROJ0"], "w_bias": ["PROJ0"],
    "m1_trend_off": ["PLP2"], "m1_lam_off": ["PLP2", "PLREC_N"], "m1_plant_scale": ["PLP2", "PLREC_N"],
    "plant_off": ["PLREC2", "PLREC3", "PLREC_N", "PLREC_U"], "plateau_kick": ["PLREC0"],
    "rep15_drop": ["REP15"], "rep343_ref": ["REP343"], "rep296_ref": ["REP296V3"],
}


def main():
    global MUT, PART
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 2
    cmd = args[0]
    raw = RAW
    for a in args[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        if a.startswith("--part="):
            PART = a.split("=", 1)[1]
            if PART not in ("dev", "record", "dryrun"):
                raise SystemExit("--part=dev|record|dryrun")
        if a.startswith("--raw="):
            raw = os.path.expanduser(a.split("=", 1)[1])
        if a.startswith("--baseline="):
            for ln in open(a.split("=", 1)[1]):
                if ln.startswith("[FAIL] "):
                    BASE.add(ln[7:].split(":", 1)[0])
    print(f"settled_mass_projected.py {cmd} {args[1:]}: numpy {np.__version__}, mutation {MUT}, part {PART}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "planted":
        t0 = time.time()
        es.PART = "record"
        P, B0 = es.load("record")
        check_config()
        check_plp0()
        check_plp1()
        check_plp2()
        check_plrec(P, B0)
        return finish(t0)
    if cmd == "analyze":
        return analyze(raw)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
