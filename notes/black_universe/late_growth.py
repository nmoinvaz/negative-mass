#!/usr/bin/env python3
"""Datum G of #258, evolved, carried on two null rays into the (p, sigma) chart of #232 and followed to t = 20 (#279).

The Kruskal chart of #248 (V, U) and the double-null chart of #232 (p, sigma) cover the same member c = -1 with V = alpha e^{b p}, U = -Q(sigma)/alpha, b = sqrt2 kappa,
Q(sigma) = sinh(b (sigma* - sigma))/sinh(b sigma*), sigma* = 16, alpha = 1. The map is a relabelling of the null coordinates, fixed by the background, so
(dr, dF, dphi) of the Kruskal solver are (dr, df, dphi) of the linear solver (f = F - ln V_p - ln U_sigma; the extra terms are background only). The two rays of the
(p, sigma) rectangle, which meets the slice V + U = 0 at the corner (V, U) = (alpha, -1/alpha) = (1, -1):
  ray A: p = 0     (V = alpha, U from -1/alpha to the horizon U = 0)   the evolved Kruskal solution on the line V = alpha, interpolated to the sigma nodes
  ray B: sigma = 0 (U = -1/alpha, V from alpha on)                    exactly zero for data supported in 0 <= s <= 1/alpha (domain of dependence)

    late_growth.py repro                                                         reproduce #258's c2 of G and a stored #232 run, unchanged
    late_growth.py warm --cache=DIR [--items=G,R,O1,mode,gauge] [--hs=0.01,...]  evolve the cases and store the readouts (npz)
    late_growth.py check --cache=DIR [--only=T1,..] [--mutate=NAME]              the checks; exit 1 when a control fails, 3 when only the class R decay is not met as worded
    late_growth.py table --cache=DIR                                             the numbers of the note
    late_growth.py mutations DIR PREFIX                                          fired sets of stored logs DIR/PREFIX<name>.log against the declared ones

Mutations: map_b df_map interp_lin corner_in k_off t_unit gauge_B R_O1 no_rich b_off quote.
Reads horizon_sector.py, linear.py, full_slice.py, horizon_basis.py, remainder.py (read-only imports). Python: ~/venv/bin/python.
"""
import math
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
import linear as lin  # noqa: E402
import full_slice as fs  # noqa: E402
import horizon_basis as hb  # noqa: E402
import remainder as rem  # noqa: E402
sys.argv = _ARGV

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
CACHE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--cache=")), None)
ITEMS = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--items=")), None)
HSEL = next((tuple(float(x) for x in a.split("=", 1)[1].split(",")) for a in sys.argv[1:] if a.startswith("--hs=")), None)
KNOWN = ("map_b", "df_map", "interp_lin", "corner_in", "k_off", "t_unit", "gauge_B", "R_O1", "no_rich", "b_off", "quote")
assert MUT is None or MUT in KNOWN, MUT

KAPPA = 2.0 / math.pi
SQ2 = math.sqrt(2.0)
B = SQ2 * KAPPA
SS = 16.0
PMAX = 14.2                                  # t = sqrt2 p = 20.08 at x = 0
ALPHA = 1.5 if MUT == "corner_in" else 1.0
BMAP = B * (1.01 if MUT == "map_b" else 1.0)
TUNIT = SQ2 if MUT == "t_unit" else 1.0
EPS = -1.0
HS_REC = HSEL or (0.01, 0.005, 0.0025, 0.00125)
XS = (-0.5, 0.0, 0.5, 1.0)                   # observers x = const; x = 0 is Pi = 1, rho = 1
BETA = 2e-3                                  # the exact growing mode: c2 = BETA/2
AMP_GAUGE = 1e-3
WIN = (8.0, 20.0)                            # the reader's primary window in t
WINS = ((6.0, 20.0), (8.0, 20.0), (10.0, 20.0), (12.0, 20.0), (14.0, 20.0), (16.0, 20.0))
C2_258 = -6.653514770e-4 * (1.001 if MUT == "quote" else 1.0)      # full_slice_output.txt
BG = fs.bgc()
hb._chart = lambda: BG.kc                    # horizon_basis' chart reaches Pi = 1e12 (V up to 3.4e5 on the ray U = -1)
LCH = lin.Chart(-1.0, rho_c=1.0, sig_star=SS, p_max=PMAX, q_int=0.05)
RESULTS = []                                 # (id, ok, is_control)
LINES = {}


def sci(x):
    return f"{x:.3e}"


def want(cid):
    return ONLY is None or cid in ONLY or any(cid.startswith(o) for o in ONLY)


def check(cid, text, ok, detail="", control=True):
    RESULTS.append((cid, bool(ok), control))
    tag = "pass" if ok else ("FAIL" if control else "NOT MET")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# the map between the charts
# ----------------------------------------------------------------------------------------------------------------------
def Qs(sig):
    return np.sinh(B * (SS - np.asarray(sig, float))) / math.sinh(B * SS)


def U_of_sig(sig):
    return -Qs(sig) / ALPHA


def sig_of_U(U):
    """sigma with U = -Q(sigma)/alpha (U < 0)."""
    Q = -ALPHA * np.asarray(U, float)
    return SS - np.arcsinh(Q * math.sinh(B * SS)) / B


def V_of_p(p):
    return ALPHA * np.exp(BMAP * np.asarray(p, float))


def jets_compare(pts):
    """The member in the two charts at the points (p, sigma): rho, e^{-f}, f_p, f_sigma of linear.bg against the Kruskal jets mapped by the relabelling. Worst relative differences."""
    w = np.zeros(4)
    for p, s in pts:
        rho, d, rp, rs, emf, fp, fsg = lin.bg(p, s, LCH.par, LCH.tab, 0.0)
        V, U = float(V_of_p(p)), float(U_of_sig(s))
        Qd = -B * math.cosh(B * (SS - s)) / math.sinh(B * SS)
        x, dd, r, rV, rU, pV, pU, V0, V1, V2, E, FV, FU, rhoV, rhoU = hs.jetsK(V, U, BG.par, BG.tab, 0.0)
        emf_k = -B * Qd * math.exp(B * p) * E
        fp_k = FV * B * V - B
        fs_k = FU * (-Qd / ALPHA) + B * math.tanh(B * (SS - s))
        for k, (a, b_) in enumerate(((rho, x), (emf, emf_k), (fp, fp_k), (fsg, fs_k))):
            w[k] = max(w[k], abs(a - b_) / max(abs(a), abs(b_), 1e-12))
    return w


# ----------------------------------------------------------------------------------------------------------------------
# the Kruskal side: the evolved solution on the line V = alpha, and its transfer to the sigma nodes
# ----------------------------------------------------------------------------------------------------------------------
def transfer_rayA(ray, Jn, hK, sig):
    """ray[q, k] on the Kruskal line V = alpha at U = (k - Jn) hK (k = 0..Jn; U = 0 at k = Jn) -> the nodes U(sigma) of the (p, sigma) rectangle, degree-5 Lagrange
    (the sliver U > 0 beyond the horizon node, which only reaches the interior, by the last six nodes). Returns (3, len(sig)) = (dr, df, dphi)."""
    deg = 2 if MUT == "interp_lin" else 6
    x = U_of_sig(sig) / hK + Jn
    k0 = np.clip(np.floor(x).astype(int) - (deg // 2 - 1), 0, Jn + 1 - deg)
    d = x[None, :] - (k0[None, :] + np.arange(deg)[:, None])
    w = np.ones_like(d)
    for m in range(deg):
        for l in range(deg):
            if l != m:
                w[m] *= d[l] / (m - l)
    out = np.zeros((3, len(sig)))
    for q in range(3):
        for m in range(deg):
            out[q] += w[m] * ray[q, k0 + m]
    if MUT == "df_map":
        out[1] = 0.0
    if MUT == "k_off":
        out = np.roll(out, 1, axis=1)
        out[:, 0] = 0.0
    return out


def kmarch_rayA(fn, h):
    """right-half Kruskal march of the slice data fn at step h to V = alpha; returns the line V = alpha (3, J + 1) and J."""
    Ua, J = fs.run_half(BG, fn, h, vmax=ALPHA)
    ray = Ua[:, J, :J + 1].copy()
    del Ua
    return ray, J


def kmarch_zero_line(fn, h, vmax=3.0):
    """max |U| of the evolved Kruskal solution on the line U = -1/alpha, V from alpha to vmax (the data of ray B)."""
    Ua, J = fs.run_half(BG, fn, h, vmax=vmax)
    i = int(round(-1.0 / ALPHA / h))
    j0 = int(round(ALPHA / h))
    m = float(np.max(np.abs(Ua[:, j0:J + 1, i + J])))
    del Ua
    return m


def gauge_vec():
    """the planted pure gauge: xi^V = V psi(ln V / b) (xi^p bounded), eta^U a polynomial in U; both smooth in the Kruskal nodes. Returns xi(V), eta(U) -> (value, derivative)."""
    a0, a1, w = 0.3, 0.2, 0.7

    def XI(V):
        L = math.log(V) / B
        return AMP_GAUGE * V * (a0 + a1 * math.sin(w * L)), AMP_GAUGE * ((a0 + a1 * math.sin(w * L)) + a1 * w * math.cos(w * L) / B)

    def ETA(U):
        return AMP_GAUGE * (0.03 + 0.5 * U - 0.3 * U * U + 0.15 * U ** 3), AMP_GAUGE * (0.5 - 0.6 * U + 0.45 * U * U)
    return XI, ETA


def gauge_at(V, U):
    XI, ETA = gauge_vec()
    return hs.gaugeK(BG.par, BG.tab, V, U, *XI(V), *ETA(U))


def gauge_psig(p, sig):
    """the same gauge solution from linear.gauge_solution: xi^p = xi^V/V_p, d xi^p/dp = xi^V' - xi^V/V; eta^s = eta^U/U_s, d eta^s/dsigma = eta^U' - eta^U b^2 U / U_s^2."""
    XI, ETA = gauge_vec()
    V, U = float(V_of_p(p)), float(U_of_sig(sig))
    xv, dxv = XI(V)
    eu, deu = ETA(U)
    Us = B * math.cosh(B * (SS - sig)) / (ALPHA * math.sinh(B * SS))
    return lin.gauge_solution(LCH.par, LCH.tab, p, sig, xv / (BMAP * V), dxv - xv / V, eu / Us, deu - eu * B * B * U / (Us * Us))


# ----------------------------------------------------------------------------------------------------------------------
# the (p, sigma) side
# ----------------------------------------------------------------------------------------------------------------------
def psig_run(UL, UR, h, xs=XS):
    su = lin.Setup(-1.0, h, PMAX, {}, rho_c=1.0, sig_star=SS)
    assert UL.shape == su.UL.shape and UR.shape == su.UR.shape, (UL.shape, su.UL.shape, UR.shape, su.UR.shape)
    su.UL, su.UR = UL, UR
    return su, su.run(xs=xs)


def ray_constraint(U, h, idx, axis):
    """C = dr'' + f' dr' + r' df' + (eps/2) phi'^2 dr + eps r phi' dphi' along a ray ((') = d/dsigma on ray A, axis 1; d/dp on ray B, axis 0), 4th-order differences at the nodes idx.
    Returns the worst |C| / (largest term) and the worst |C|."""
    worst, wabs = 0.0, 0.0
    for n in idx:
        s = n * h
        p, sg = (0.0, s) if axis == 1 else (s, 0.0)
        rho, d, rp, rs, emf, fp, fsg = lin.bg(p, sg, LCH.par, LCH.tab, 0.0)
        r = math.sqrt(rho * rho + 1.0)
        rd_ = rs if axis == 1 else rp
        fd = fsg if axis == 1 else fp
        rr = rho / r * rd_
        ph = SQ2 / (1.0 + rho * rho) * rd_

        def f(q, k):
            return U[q, n + k]

        def d1(q):
            return (-f(q, 2) + 8 * f(q, 1) - 8 * f(q, -1) + f(q, -2)) / (12 * h)

        def d2(q):
            return (-f(q, 2) + 16 * f(q, 1) - 30 * f(q, 0) + 16 * f(q, -1) - f(q, -2)) / (12 * h * h)
        terms = [d2(0), fd * d1(0), rr * d1(1), 0.5 * EPS * ph * ph * f(0, 0), EPS * r * ph * d1(2)]
        c = abs(sum(terms))
        worst = max(worst, c / max(max(abs(x) for x in terms), 1e-300))
        wabs = max(wabs, c)
    return worst, wabs


CPT_U = (-0.9, -0.7, -0.5, -0.3, -0.2, -0.1, -0.05)         # points of ray A (U at alpha = 1; scaled by 1/alpha)


def cpt_nodes(h, Ns):
    return [int(round(float(s) / h)) for s in sig_of_U(np.array(CPT_U) / ALPHA)]


# ----------------------------------------------------------------------------------------------------------------------
# the cases
# ----------------------------------------------------------------------------------------------------------------------
def datum_fn(name):
    return {"G": lambda: fs.G_datum().slice_fn(), "R": lambda: fs.datum("R").slice_fn(), "O1": lambda: fs.datum("O1").slice_fn()}[name]()


def case_data(name, h):
    """(UL, UR) of a case at step h: UL on ray A (3, Ns + 1), UR on ray B (3, Np + 1)."""
    su0 = lin.Setup(-1.0, h, PMAX, {}, rho_c=1.0, sig_star=SS)
    Ns, Np = su0.Ns, su0.Np
    sig, p = np.arange(Ns + 1) * h, np.arange(Np + 1) * h
    UR = np.zeros((3, Np + 1))
    if name in ("G", "R", "O1"):
        src = "O1" if (name == "R" and MUT == "R_O1") else name
        ray, J = kmarch_rayA(datum_fn(src), h)
        return transfer_rayA(ray, J, h, sig), UR
    if name == "gauge":
        J = int(round(ALPHA / h))
        ray = np.zeros((3, J + 1))
        for k in range(J + 1):
            ray[:, k] = gauge_at(ALPHA, (k - J) * h)
        UL = transfer_rayA(ray, J, h, sig)
        if MUT != "gauge_B":
            Vp = V_of_p(p)
            for j in range(Np + 1):
                UR[:, j] = gauge_at(float(Vp[j]), -1.0 / ALPHA)
        return UL, UR
    if name == "mode":
        rect = (0.05, ALPHA, -1.0 / ALPHA, 0.06)
        UL0, UR0 = hb.growing_ray_data(rect, h, BETA)
        Uk = hs.march_K(UL0, UR0, rect[0], rect[2], BG.par, BG.tab, h, h)
        jA = int(round((ALPHA - rect[0]) / h))
        nA = int(round(1.0 / ALPHA / h)) + 1
        ray = Uk[:, jA, :nA].copy()
        del Uk
        UL = transfer_rayA(ray, nA - 1, h, sig)
        Vs = V_of_p(p)
        xi = hb.xi_line(Vs, -1.0 / ALPHA, rect[0])
        for j in range(Np + 1):
            UR[:, j] = BETA * np.array(hb.g_fields(float(Vs[j]), -1.0 / ALPHA, xi[0, j], xi[1, j]))
        return UL, UR
    raise KeyError(name)


def jh_c2(Yh, p, pmax=4.0):
    """c1, c2 of the horizon values Y_h = c1 + c2 V (V = alpha e^{b p}), least squares over p in [0, pmax]."""
    m = p <= pmax
    return hs.horizon_fit(Yh[m], V_of_p(p[m]))


def run_case(name, h):
    """evolve one case at step h; the readouts are stored in CACHE/<name>_<h>.npz."""
    fn = os.path.join(CACHE, f"{name}_{h}.npz") if CACHE else None
    if fn and os.path.exists(fn):
        return dict(np.load(fn))
    t0 = time.time()
    UL, UR = case_data(name, h)
    t1 = time.time()
    su, r = psig_run(UL, UR, h)
    out = dict(p=r["p"], t=r["t"], Y=r["Y"], Yh=r["Yh"], xs=np.array(XS), wall=np.array([t1 - t0, time.time() - t1]))
    cn = cpt_nodes(h, su.Ns)
    out["cA"] = np.array(ray_constraint(UL, h, cn, 1))
    out["cB"] = np.array(ray_constraint(UR, h, list(range(3, 40)) + list(range(1000, su.Np - 3, max(1, su.Np // 10))), 0))
    out["rayA_scale"] = np.array([np.max(np.abs(UL[0])), np.max(np.abs(UL[1])), np.max(np.abs(UL[2]))])
    if fn:
        np.savez(fn, **out)
    print(f"# case {name} h = {h}: data {t1 - t0:.1f} s, march {time.time() - t1:.1f} s, ray constraint A {sci(out['cA'][0])}, B {sci(out['cB'][0])}", flush=True)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# the reader (fixed before the runs of record)
# ----------------------------------------------------------------------------------------------------------------------
def basis(t, lam):
    return np.vstack([np.exp(lam * t), np.ones_like(t), np.exp(-lam * t)]).T


def fit3(t, Y, lam, weighted=True):
    """amplitudes (a, b, d) of Y = a e^{lam t} + b + d e^{-lam t} over the nodes; weights 1/|Y| (relative errors) when weighted. Returns the amplitudes and the residual norm."""
    w = 1.0 / np.maximum(np.abs(Y), 1e-300) if weighted else np.ones_like(Y)
    M = basis(t, lam) * w[:, None]
    cs = np.linalg.norm(M, axis=0)
    co = np.linalg.lstsq(M / cs, Y * w, rcond=1e-13)[0] / cs
    return co, float(np.linalg.norm(M @ co - Y * w))


def rate_model(t, Y, t1, t2, nc=3):
    """the rate: lam minimizing the weighted residual of Y = a e^{lam t} + b + d e^{-lam t} (nc = 3) or a e^{lam t} + b (nc = 2) on [t1, t2]; grid 0.05 then bounded refinement."""
    from scipy.optimize import minimize_scalar
    m = (t >= t1) & (t <= t2) & np.isfinite(Y) & (Y != 0)

    def f(lam):
        M = basis(t[m], lam)[:, :nc] if nc == 3 else basis(t[m], lam)[:, :2]
        w = 1.0 / np.abs(Y[m])
        Mw = M * w[:, None]
        cs = np.linalg.norm(Mw, axis=0)
        co = np.linalg.lstsq(Mw / cs, Y[m] * w, rcond=1e-13)[0] / cs
        return float(np.linalg.norm(Mw @ co - Y[m] * w))
    g = np.arange(0.2, 1.2001, 0.05)
    k = int(np.argmin([f(x) for x in g]))
    r = minimize_scalar(f, bounds=(max(0.2, g[k] - 0.05), min(1.2, g[k] + 0.05)), method="bounded", options=dict(xatol=1e-12))
    return float(r.x)


def rate_log(t, Y, t1, t2):
    return lin.window_rate(t, np.abs(Y), t1, t2)


def local_slopes(t, Y, centers, width=2.0):
    return [lin.window_rate(t, np.abs(Y), c - width / 2, c + width / 2) for c in centers]


def series(c, ix=1):
    """(t, Y) of the observer ix of a stored case, with the time unit of the reader (mutation t_unit rescales t)."""
    return c["t"][ix] * TUNIT, c["Y"][ix]


def rich(a, b):
    """Richardson of the readouts at h and h/2 on the common nodes (the second has twice as many)."""
    if MUT == "no_rich":
        return b[::2]
    return (4.0 * b[::2] - a) / 3.0


def reader(t, Y):
    """rate by the primary model on WIN, with the error bar: window spread of the model, model spread (two or three amplitudes, the log slope on [16, 20])."""
    lam = rate_model(t, Y, *WIN)
    lams = [rate_model(t, Y, *w) for w in WINS]
    lam2 = rate_model(t, Y, *WIN, nc=2)
    lg = rate_log(t, Y, 16.0, 20.0)
    return dict(lam=lam, win=max(lams) - min(lams), model=abs(lam2 - lam), log=lg)


def Rfun(x):
    rho = lin.rho_of_x(x, LCH.par, LCH.tab, 0.0)[0]
    return rho, math.sqrt(1.0 + rho * rho)


# ----------------------------------------------------------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------------------------------------------------------
def ratios(vals):
    return [vals[k] / vals[k + 1] for k in range(len(vals) - 1)]


def get(name, hl=None):
    return {h: run_case(name, h) for h in (hl or HS_REC)}


def ratio_ok(errs, lo=3.5, hi=4.5):
    """errs in order of decreasing h: every ratio >= lo, the last one in [lo, hi] (hi = inf: no upper bound)."""
    r = [errs[k] / errs[k + 1] for k in range(len(errs) - 1)]
    return (len(r) > 0 and all(x >= lo for x in r) and lo <= r[-1] <= hi), r


def last2():
    return HS_REC[-2], HS_REC[-1]


def c2_of(c):
    c1, c2, res = jh_c2(c["Yh"], c["p"])
    return c2, c1, res


def amp(c, ix=1, weighted=False, t0=WIN[0], t1=WIN[1]):
    """(a, b, d) of Y = a V + b + d / V at the observer ix, V = e^{kappa (t + x)}, over t in [t0, t1]."""
    t = c["t"][ix] + XS[ix]
    m = (c["t"][ix] >= t0) & (c["t"][ix] <= t1)
    return fit3(t[m], c["Y"][ix][m], KAPPA, weighted)[0]


def q_pred_x(x):
    return rem.Q_pred(Rfun(x)[0])


def check_T0():
    d = fs.G_datum()
    txt = open(os.path.join(HERE, "full_slice_output.txt")).read()
    quoted = "-6.653514770e-04" in txt
    check("T0a", "#258's c2 of datum G, full_slice.py unchanged, against the value quoted in full_slice_output.txt (-6.653514770e-04)", quoted and abs(d.c2 - C2_258) <= 1e-9 * abs(C2_258),
          f"c2 {d.c2:.9e}, relative difference {abs(d.c2 - C2_258) / abs(C2_258):.1e}; c2 from the right start {d.c2_2:.9e}")


def check_T1():
    pts = [(0.3, 0.4), (1.0, 5.0), (2.0, 12.0), (5.0, 15.0), (8.0, 15.9), (3.0, 16.0), (3.0, 16.01), (0.0, 3.0), (14.0, 16.0), (10.0, 2.0), (12.0, 15.5), (0.0, 0.0)]
    w = jets_compare(pts)
    check("T1", "the member in the two charts: rho, e^{-f}, f_p, f_sigma of linear.bg against the Kruskal jets under V = alpha e^{bp}, U = -Q/alpha, at 12 points (horizon and interior included)",
          bool(np.all(w <= 1e-9)), "worst relative differences " + ", ".join(sci(x) for x in w) + " (bar 1e-9)")


def check_T2():
    outs, ok = [], True
    for h in (0.005, 0.0025):
        J = int(round(ALPHA / h))
        ray = np.zeros((3, J + 1))
        for kk in range(J + 1):
            ray[:, kk] = gauge_at(ALPHA, (kk - J) * h)
        su = lin.Setup(-1.0, h, PMAX, {}, rho_c=1.0, sig_star=SS)
        sig = np.arange(su.Ns + 1) * h
        UL = transfer_rayA(ray, J, h, sig)
        m = sig <= SS
        ex = np.array([gauge_at(ALPHA, float(U_of_sig(s))) for s in sig]).T
        ea = max(float(np.max(np.abs(UL[q, m] - ex[q, m])) / np.max(np.abs(ex[q, m]))) for q in range(3))
        sel = [i for i in range(su.Ns + 1) if U_of_sig(sig[i]) <= -0.05]
        dd = np.array([gauge_psig(0.0, sig[i]) for i in sel]).T
        eb = max(float(np.max(np.abs(UL[q, sel] - dd[q])) / np.max(np.abs(dd[q]))) for q in range(3))
        ok = ok and ea <= 1e-8 and eb <= 1e-8
        outs.append(f"h = {h}: against the Kruskal exact values {sci(ea)}, against linear.gauge_solution (U <= -0.05) {sci(eb)}")
    check("T2", "planted pure gauge through the transfer (Kruskal values on the line V = alpha at the Kruskal nodes, interpolated to the sigma nodes) equals the exact gauge solution of the Kruskal chart "
          "and of linear.gauge_solution (xi^p = xi^V/V_p, eta^s = eta^U/U_s) to 1e-8", ok, "; ".join(outs))


def check_T3():
    cs = get("G")
    errs = [cs[h]["cA"][0] for h in HS_REC]
    ok, r = ratio_ok(errs)
    mm = get("mode")
    check("T3", "constraint residual C_sigma sigma of the transferred data of G on ray A (7 nodes, U = -0.9 ... -0.05), worst |C| / largest term, falls by 4 per halving of h (every ratio >= 3.5, the last in [3.5, 4.5]) "
          "and is <= 1e-4 at h = 0.0025", ok and errs[min(2, len(errs) - 1)] <= 1e-4 if len(errs) > 2 else ok, "residuals " + ", ".join(sci(x) for x in errs) + "; ratios " + ", ".join(f"{x:.2f}" for x in r)
          + f"; the exact mode's ray A at the same h: " + ", ".join(sci(mm[h]["cA"][0]) for h in HS_REC) + f"; ray B of G: {sci(cs[HS_REC[-1]]['cB'][0])} (zero data)")


def check_T4():
    outs, ok = [], True
    for nm in ("G", "R"):
        for h in (0.005, 0.0025):
            m = kmarch_zero_line(datum_fn(nm), h)
            ok = ok and m <= 1e-13
            outs.append(f"{nm} h = {h}: {sci(m)}")
    check("T4", f"ray B carries zero: the evolved Kruskal solution of G and of R on the line U = -1/alpha, V in [{ALPHA}, 3], max |dr|, |dF|, |dphi| <= 1e-13", ok, "; ".join(outs))


def check_T5():
    cs = get("G")
    c2s = {h: c2_of(cs[h])[0] for h in HS_REC}
    errs = [abs(c2s[h] - C2_258) / abs(C2_258) for h in HS_REC]
    ok_r, r = ratio_ok(errs)
    ha, hb_ = last2()
    cr = rich(cs[ha]["Yh"], cs[hb_]["Yh"])
    c2r = jh_c2(cr, cs[ha]["p"])[1]
    er = abs(c2r - C2_258) / abs(C2_258)
    check("T5", "c2 read in the (p, sigma) chart (horizon values Y_h = c1 + c2 V, p in [0, 4]) equals #258's c2 = -6.653514770e-4: raw at the finest h <= 1e-5, Richardson of the two finest h <= 1e-6, "
          "raw errors fall by 4 per halving", ok_r and errs[-1] <= 1e-5 and er <= 1e-6,
          "raw " + ", ".join(f"{c2s[h]:.9e}" for h in HS_REC) + "; relative errors " + ", ".join(sci(x) for x in errs) + "; ratios " + ", ".join(f"{x:.2f}" for x in r) + f"; Richardson ({ha}, {hb_}) {c2r:.9e}, relative {sci(er)}")


def check_A1():
    cs = get("G")
    ha, hb_ = last2()
    rd = {h: reader(*series(cs[h])) for h in (ha, hb_)}
    dl = abs(rd[ha]["lam"] - rd[hb_]["lam"])
    err = max(rd[hb_]["win"], rd[hb_]["model"], dl)
    dev = abs(rd[hb_]["lam"] - KAPPA)
    check("A1", "rate of Y(x = 0, t) of G over t in [8, 20] (model a e^{lt} + b + d e^{-lt}) equals kappa = 2/pi to 1e-3, window and model spread and the change between the two finest h <= 1e-4",
          dev <= 1e-3 and err <= 1e-4,
          f"rate {rd[ha]['lam']:.7f} (h = {ha}), {rd[hb_]['lam']:.7f} (h = {hb_}); kappa {KAPPA:.7f}; |rate - kappa| = {sci(dev)}; error bar = max(window spread {sci(rd[hb_]['win'])}, model spread {sci(rd[hb_]['model'])}, "
          f"change between h {sci(dl)}) = {sci(err)}; log slope on [16, 20] {rd[hb_]['log']:.7f}")


def check_A2():
    cs = get("G")
    ha, hb_ = last2()
    c2 = c2_of(cs[hb_])[0]
    outs, ok = [], True
    for ix, x in enumerate(XS):
        ar = amp(cs[hb_], ix)[0]
        ra = amp(cs[ha], ix)[0]
        R = Rfun(x)[1]
        v = ar / (c2 * R)
        pred = 1.0 + q_pred_x(x)
        ok = ok and abs(v - pred) <= 2e-3
        outs.append(f"x = {x:+.1f} (rho = {Rfun(x)[0]:.4f}): a/(c2 R) = {v:.6f} (h = {ha}: {ra / (c2_of(cs[ha])[0] * R):.6f}), 1 + Q = {pred:.6f}, difference {sci(v - pred)}")
    check("A2", "late profile at four fixed rho: Y = a V + b + d/V with a/(c2 R) = 1 + Q(rho) = Y_inf / Y_ref of #262, as #322 found in the Kruskal chart, to 2e-3", ok, "; ".join(outs))


def check_P1():
    cm = get("mode")
    errs, rates = [], []
    for h in HS_REC:
        t, Y = series(cm[h])
        t0 = cm[h]["t"][1]
        ex = (BETA / 2) * math.sqrt(2.0) * np.exp(KAPPA * t0)
        m = (t0 >= WIN[0]) & (t0 <= WIN[1])
        errs.append(float(np.max(np.abs(Y[m] / ex[m] - 1.0))))
        rates.append(reader(t, Y)["lam"])
    ok_r, r = ratio_ok(errs)
    c2e = [abs(c2_of(cm[h])[0] - BETA / 2) / (BETA / 2) for h in HS_REC]
    ok_c, rc = ratio_ok(c2e)
    dev = [abs(x - KAPPA) for x in rates]
    check("P1", "planted exact growing mode of #262 (Y = c2 V R, c2 = 1e-3; Kruskal ray data evolved to V = 1, transferred, rays closed by the exact data on U = -1): max |Y/Y_exact - 1| over t in [8, 20] "
          "<= 2e-5 at h = 0.0025 and falls by 4 per halving; c2 of the horizon values the same; the reader's rate = kappa to 1e-5 at the two finest h",
          ok_r and ok_c and errs[min(2, len(errs) - 1)] <= 2e-5 and all(x <= 1e-5 for x in dev[-2:]),
          "Y error " + ", ".join(sci(x) for x in errs) + "; ratios " + ", ".join(f"{x:.2f}" for x in r) + "; c2 error " + ", ".join(sci(x) for x in c2e) + "; ratios " + ", ".join(f"{x:.2f}" for x in rc)
          + "; rate - kappa " + ", ".join(sci(x) for x in dev))


def check_P2():
    cg, cG = get("gauge"), get("G")
    ag = [abs(amp(cg[h])[0]) for h in HS_REC]
    aG = abs(amp(cG[HS_REC[-1]])[0])
    ok_r, r = ratio_ok(ag)
    ymax = [float(np.max(np.abs(cg[h]["Y"][1][(cg[h]["t"][1] >= 8) & (cg[h]["t"][1] <= 20)]))) for h in HS_REC]
    rt, _ = ratio_ok(ymax)
    check("P2", "planted pure gauge (Y = 0 exactly, amplitude 1e-3) through the same transfer, evolution and reader: the numerical Y(x = 0) is truncation error only; its coefficient of e^{kappa t} "
          "is <= 1e-4 of G's at the finest h and falls by 4 per halving, and so does max |Y| on [8, 20]", ok_r and rt and ag[-1] <= 1e-4 * aG,
          "|a| " + ", ".join(sci(x) for x in ag) + f" against G's {sci(aG)}; ratios " + ", ".join(f"{x:.2f}" for x in r) + "; max |Y| on [8, 20] " + ", ".join(sci(x) for x in ymax))


def check_P3():
    """the decay rule of R2b on planted series with known constants (no solver): a decaying series plus a growing seed is met, a constant plus a decaying series is not."""
    t = np.arange(0.0, 20.2, 0.0141 * SQ2)
    seed = 1e-9 * np.exp(KAPPA * t)
    y1 = 1.2e-3 * np.exp(-KAPPA * t) + seed
    y2 = -1.5e-3 + 1.2e-3 * np.exp(-KAPPA * t) + seed
    y3 = 1e-3 * np.exp(-KAPPA * t) + 2e-6 + seed
    m1, r1 = decay_rule(y1, t)
    m2, r2 = decay_rule(y2, t)
    m3, r3 = decay_rule(y3, t)
    check("P3", "the decay rule of R2b on planted series: decaying + seed met (b = 0), constant -1.5e-3 + decaying not met, a constant of 2e-6 against 1e-3 not met",
          m1 and not m2 and not m3, f"|b|/max|Y|: {sci(r1)} (met), {sci(r2)} (not met), {sci(r3)} (not met)")


def decay_rule(Y, t):
    """R2b: the constant b of Y = a e^{kt} + b + d e^{-kt} on [8, 20] is <= 1e-3 of max |Y| over [8, 12]; returns (met, ratio)."""
    m = (t >= WIN[0]) & (t <= WIN[1])
    co = fit3(t[m], Y[m], KAPPA, False)[0]
    if MUT == "b_off":
        co[1] = 0.0
    m2 = (t >= 8) & (t <= 12)
    s = float(np.max(np.abs(Y[m2]))) or 1e-300
    return abs(co[1]) <= 1e-3 * s, abs(co[1]) / s


def check_R1():
    cr, cG = get("R"), get("G")
    d = fs.datum("R")
    c2r = [abs(c2_of(cr[h])[0]) for h in HS_REC]
    ok_r, r = ratio_ok(c2r)
    rel = c2r[-1] / abs(c2_of(cG[HS_REC[-1]])[0])
    check("R1", "class R (one-sided, support s in [0.55, 1.0], built as G): c2 = 0 on the slice (<= 1e-15), and in the (p, sigma) chart the horizon fit is the truncation seed: <= 1e-5 of G's at the finest h, "
          "falls by 4 per halving", abs(d.c2) <= 1e-15 and ok_r and rel <= 1e-5,
          f"slice c2 {d.c2:.1e}; (p, sigma) |c2| " + ", ".join(sci(x) for x in c2r) + "; ratios " + ", ".join(f"{x:.2f}" for x in r) + f"; relative to G {sci(rel)}")


def check_R2a():
    cr, cG = get("R"), get("G")
    ar = [abs(amp(cr[h])[0]) for h in HS_REC]
    aG = abs(amp(cG[HS_REC[-1]])[0])
    ok_r, r = ratio_ok(ar, hi=float("inf"))
    check("R2a", "class R: the coefficient of e^{kappa t} in Y(x = 0) over [8, 20] is the seed: <= 1e-4 of G's at the finest h, falls by at least 3.5 per halving", ok_r and ar[-1] <= 1e-4 * aG,
          "|a| " + ", ".join(sci(x) for x in ar) + f" against G's {sci(aG)}; ratios " + ", ".join(f"{x:.2f}" for x in r))


def check_R2b():
    cr, cG = get("R"), get("G")
    ha, hb_ = last2()
    Yr = rich(cr[ha]["Y"][1], cr[hb_]["Y"][1])
    t = cr[ha]["t"][1]
    met, ratio = decay_rule(Yr, t)
    ar = abs(amp(cr[hb_])[0])
    aG = abs(amp(cG[hb_])[0])
    grow = ar <= 1e-4 * aG
    m = (t >= WIN[0]) & (t <= WIN[1])
    co = fit3(t[m], Yr[m], KAPPA, False)[0]
    sel = [int(np.argmin(abs(t - x))) for x in (8, 12, 16, 20)]
    check("R2b", "class R decays: no growth (the R2a bound at the finest h) and the constant b of Y(x = 0) = a e^{kappa t} + b + d e^{-kappa t} over [8, 20] (Richardson of the two finest h) is <= 1e-3 of max |Y| over t in [8, 12]",
          met and grow, f"b = {co[1]:.4e}, |b| / max|Y| = {sci(ratio)}; |a| / |a_G| = {sci(ar / aG)}; Y at t = 8, 12, 16, 20: " + ", ".join(sci(float(Yr[i])) for i in sel), control=False)


CHECKS = [("T0", check_T0), ("T1", check_T1), ("T2", check_T2), ("T4", check_T4), ("T3", check_T3), ("T5", check_T5), ("A1", check_A1), ("A2", check_A2), ("P1", check_P1), ("P2", check_P2), ("P3", check_P3),
          ("R1", check_R1), ("R2a", check_R2a), ("R2b", check_R2b)]


def run_checks():
    for cid, fn in CHECKS:
        if want(cid):
            fn()
    ctrl = [(c, ok) for c, ok, is_c in RESULTS if is_c]
    bad = [c for c, ok in ctrl if not ok]
    res = [(c, ok) for c, ok, is_c in RESULTS if not is_c]
    print(f"{len(ctrl) - len(bad)} of {len(ctrl)} controls and gated checks pass" + (f"; failed: {', '.join(bad)}" if bad else ""))
    for c, ok in res:
        print(f"acceptance 2 (class R decays as worded, {c}): " + ("MET" if ok else "NOT MET"))
    if bad:
        sys.exit(1)
    if any(not ok for c, ok in res):
        sys.exit(3)


def run_warm():
    names = ITEMS or ["G", "R", "O1", "mode", "gauge"]
    for nm in names:
        for h in HS_REC:
            run_case(nm, h)


def run_repro():
    check_T0()
    ref = open(os.path.join(HERE, "linear_output.txt")).read()
    line = next(l for l in ref.splitlines() if l.startswith("[pass] R3:"))
    t0 = time.time()
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "linear.py"), "check", "--only=R3"], capture_output=True, text=True, cwd=HERE, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1"))
    new = next((l for l in r.stdout.splitlines() if l.startswith("[pass] R3:") or l.startswith("[FAIL] R3:")), "")
    check("T0b", "a stored #232 run, linear.py check --only=R3 unchanged (data G of #232, h = 0.01 and 0.005): the verdict line equals the line of linear_output.txt", new == line and r.returncode == 0,
          f"{time.time() - t0:.0f} s; {new[:200]}")
    bad = [c for c, ok, _ in RESULTS if not ok]
    sys.exit(1 if bad else 0)


def run_table():
    cs = {nm: get(nm) for nm in ("G", "R", "O1", "mode", "gauge") if os.path.exists(os.path.join(CACHE, f"{nm}_{HS_REC[-1]}.npz"))}
    ha, hb_ = last2()
    print("== wall times (data transfer s, march s)")
    for nm, c in cs.items():
        print(f"   {nm}: " + ", ".join(f"h = {h}: {c[h]['wall'][0]:.1f}, {c[h]['wall'][1]:.1f}" for h in HS_REC))
    print("== c1, c2 of the horizon values (p in [0, 4])")
    for nm, c in cs.items():
        print(f"   {nm}: " + "; ".join(f"h = {h}: c2 {c2_of(c[h])[0]:.9e}, c1 {c2_of(c[h])[1]:.2e}" for h in HS_REC))
    O1 = fs.datum("O1")
    print(f"   #258 slice values: G {fs.G_datum().c2:.9e}, R {fs.datum('R').c2:.1e}, O1 {O1.c2:.9e}")
    print("== rate of Y(x = 0): the reader (a e^{lt} + b + d e^{-lt} on windows), log slope [16, 20], local slopes (width 2) centred at 9, 11, ..., 19")
    for nm in ("G", "O1", "mode"):
        if nm in cs:
            for h in HS_REC:
                if h in cs[nm]:
                    t, Y = series(cs[nm][h])
                    rd = reader(t, Y)
                    ls = local_slopes(t, Y, (9, 11, 13, 15, 17, 19))
                    print(f"   {nm} h = {h}: rate {rd['lam']:.8f} (kappa {KAPPA:.8f}, diff {rd['lam'] - KAPPA:+.2e}), window spread {sci(rd['win'])}, model spread {sci(rd['model'])}, log slope {rd['log']:.8f}; local slopes "
                          + ", ".join(f"{x:.5f}" for x in ls))
    if "G" in cs:
        print("== G: fixed-rho profile a/(c2 R) of Y = a V + b + d/V over [8, 20] against 1 + Q(rho)")
        for ix, x in enumerate(XS):
            for h in (ha, hb_):
                a, b, d = amp(cs["G"][h], ix)
                c2 = c2_of(cs["G"][h])[0]
                R = Rfun(x)[1]
                print(f"   x = {x:+.1f} rho = {Rfun(x)[0]:.4f} h = {h}: a/(c2 R) {a / (c2 * R):.6f}, 1 + Q {1 + q_pred_x(x):.6f}; b {b:.4e}, d {d:.3e}")
        print("== G: Y(x = 0, t) at t = 8, 12, 16, 20 (finest h)")
        t, Y = series(cs["G"][hb_])
        print("   " + ", ".join(f"t = {x}: {Y[int(np.argmin(abs(t - x)))]:.6e}" for x in (4, 8, 12, 16, 20)))
    if "R" in cs:
        print("== class R: Y(x, t) over t in [8, 20], Y = a V + b + d / V (V = e^{kappa (t + x)}), raw at each h and Richardson of the two finest")
        rhos = [Rfun(x)[0] for x in XS]
        f0 = rem.static_profile(rhos)
        bs = []
        for ix, x in enumerate(XS):
            for h in HS_REC:
                a, b, d = amp(cs["R"][h], ix)
                print(f"   x = {x:+.1f} rho = {rhos[ix]:.4f} h = {h}: a {a:.3e}, b {b:.5e}, d {d:.3e}")
            Yr = rich(cs["R"][ha]["Y"][ix], cs["R"][hb_]["Y"][ix])
            t = cs["R"][ha]["t"][ix]
            tt = t + x
            m = (t >= WIN[0]) & (t <= WIN[1])
            a, b, d = fit3(tt[m], Yr[m], KAPPA, False)[0]
            bs.append(b)
            print(f"   x = {x:+.1f} Richardson: a {a:.3e}, b {b:.5e}, d {d:.3e}; Y at t = 8, 12, 16, 20: " + ", ".join(f"{float(Yr[int(np.argmin(abs(t - s)))]):.4e}" for s in (8, 12, 16, 20))
                  + f"; f0(rho) {f0[rhos[ix]]:.6f}, b / f0 {b / f0[rhos[ix]]:.5e}")
        Yr0 = rich(cs["R"][ha]["Y"][1], cs["R"][hb_]["Y"][1])
        t0 = cs["R"][ha]["t"][1]
        print("   x = 0 Richardson: the constant b over the six windows of the reader (a e^{kt} + b + d e^{-kt}), and the two-amplitude model (a e^{kt} + b): "
              + ", ".join(f"[{w[0]:.0f}, {w[1]:.0f}]: {fit3(t0[(t0 >= w[0]) & (t0 <= w[1])], Yr0[(t0 >= w[0]) & (t0 <= w[1])], KAPPA, False)[0][1]:.5e}" for w in WINS))
        m = (t0 >= WIN[0]) & (t0 <= WIN[1])
        print("   x = 0 Richardson: b of the two-amplitude model over [8, 20]: " + f"{np.linalg.lstsq(basis(t0[m], KAPPA)[:, :2], Yr0[m], rcond=None)[0][1]:.5e}"
              + f"; |Y(t = 20)| / |Y(t = 8)| = {abs(Yr0[int(np.argmin(abs(t0 - 20)))] / Yr0[int(np.argmin(abs(t0 - 8)))]):.4f}; |Y(t = 20)| / |b| = {abs(Yr0[int(np.argmin(abs(t0 - 20)))] / bs[1]):.4f}")
        print("   x = 0 raw at each h: Y(t = 20) " + ", ".join(f"h = {h}: {float(cs['R'][h]['Y'][1][int(np.argmin(abs(cs['R'][h]['t'][1] - 20)))]):.4e}" for h in HS_REC))
        ratio = [b / f0[r] for b, r in zip(bs, rhos)]
        print(f"   constant over f0 across the four rho: spread {(max(ratio) - min(ratio)) / abs(np.mean(ratio)):.3e} (relative to the mean {np.mean(ratio):.5e})")
    if "gauge" in cs:
        print("== planted gauge (Y = 0): the seed")
        for h in HS_REC:
            a, b, d = amp(cs["gauge"][h])
            print(f"   h = {h}: a {a:.3e}, b {b:.3e}, d {d:.3e}; max |Y| on [8, 20] {np.max(np.abs(cs['gauge'][h]['Y'][1][(cs['gauge'][h]['t'][1] >= 8) & (cs['gauge'][h]['t'][1] <= 20)])):.3e}")


DECLARED = {                                 # the fired sets of the design table, computed in the development runs before they were declared
    "map_b": ["T1", "T2", "T5", "A2", "P1", "P2"],
    "df_map": ["T2", "T3", "T5", "P1", "P2", "R1", "R2a"],
    "interp_lin": ["T2", "T3", "R1", "R2a"],
    "k_off": ["T2", "T3", "T5", "P1", "P2", "R1", "R2a"],
    "corner_in": ["T4", "T5", "A2", "P1", "R1", "R2a"],
    "t_unit": ["A1", "P1"],
    "gauge_B": ["P2"],
    "R_O1": ["R1", "R2a"],
    "no_rich": ["T5"],
    "b_off": ["P3"],
    "quote": ["T0a", "T5"],
}


def report_mutations(raw, prefix):
    n = 0
    for name, want_ in DECLARED.items():
        fn = os.path.join(raw, f"{prefix}{name}.log")
        if not os.path.exists(fn):
            print(f"  {name:12s} no log")
            continue
        txt = open(fn).read()
        fired = sorted(re.findall(r"^\[FAIL\] (\w+):", txt, flags=re.M))
        eq = fired == sorted(want_)
        n += eq
        print(f"  {name:12s} fired {fired}  declared {sorted(want_)}  {'equal' if eq else 'DIFFERENT'}")
    print(f"{n} of {len(DECLARED)} fired sets equal the declared ones")


def main():
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    if cmd == "repro":
        run_repro()
    elif cmd == "warm":
        run_warm()
    elif cmd == "check":
        run_checks()
    elif cmd == "table":
        run_table()
    elif cmd == "mutations":
        args = [a for a in sys.argv[1:] if not a.startswith("--")]
        report_mutations(args[1], args[2])
    else:
        print(__doc__)


if __name__ == "__main__":
    main()
