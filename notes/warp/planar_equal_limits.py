#!/usr/bin/env python3
"""Planar closure data and equal limits (#170).

Closure data: g2 = -2 exp(2 H(p) J(q)) dp dq, K = 2 H'(p) J'(q) exp(-2 H J).  The Gaussian normal chart of
S0 = {p + q = -2} is the PG chart -dt^2 + (dx + b dt)^2 with t = tau, A_tt = K A, A(0) = 1, A_t(0) = 0,
L'(t) = int A_t ds = b_- - b_+, L''(t) = int K A ds.  Equal limits on an interval means L' = 0 there.

Checks (each has a --mutate= control whose effect was computed before the first real run):
  P0 profile derivative     P1 planted Theorem E     P2 A against a finite-difference Jacobian
  P3 late-time identity     P4 focusing time         P5 linear cancellation (no ODE)
  P6 O(eps^4) residual      P7 corrected live interval     P8 band margin of the s-integration (amendment A1)

usage: planar_equal_limits.py [--mutate=NAME] [--only=P1,P2] [--skip=P7] [--no-controls] [--list]
exit status 0 iff every selected check passes (controls: iff every control fires).
"""
import os
import subprocess
import sys
import time

import numpy as np
from numpy.polynomial import chebyshev as Cheb
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

R2 = np.sqrt(2.0)
MUT = None

MUTATIONS = {
    "bump-deriv": ("P0", ("P0.deriv",), "Prof.d drops the Chebyshev-derivative term of every bump with k >= 1"),
    "plant-h": ("P1", ("P1.value",), "the planted data use h = 1.4 while the target stays 2 h j = 4.5"),
    "kernel-sign": ("P1", ("P1.value", "P1.monotone", "P1.Amin"), "K -> -K in the Jacobi equation"),
    "coarse-quad": ("P1", ("P1.spread",), "the planted check compares 4 and 8 panels in s in place of 48 and 96"),
    "kernel-exp": ("P2", ("P2.jacobian",), "the factor exp(-2 H J) is dropped from K in the Jacobi equation"),
    "jacobi-factor": ("P2", ("P2.jacobian",), "K = H' J' exp(-2 H J) (the factor 2 is dropped)"),
    "stencil-2nd": ("P2", ("P2.order",), "the finite-difference derivative is the second-order central difference"),
    "theta-half": ("P3", ("P3.theta",), "the identity is tested as theta = Phi' (factor 2 dropped)"),
    "sum-rule-half": ("P3", ("P3.sum",), "the sum rule is tested as L'(inf) = Delta H Delta J"),
    "zero-linear": ("P4", ("P4.estimator",), "the first zero is the linear interpolation between grid points"),
    "bound-pi": ("P4", ("P4.geodesic",), "the focusing bound uses pi / sqrt(kappa) in place of pi / (2 sqrt(kappa))"),
    "kappa-scale": ("P4", ("P4.closed",), "the closed-form kappa is multiplied by 0.01"),
    "shift-D": ("P5", ("P5.cancel",), "the second J lobe sits at D + 0.3, so the cross rectangles no longer cancel"),
    "lin-asym": ("P5", ("P5.cancel",), "the second J lobe has amplitude 1.2 eps"),
    "dead-lin": ("P5", ("P5.live",), "the window is c in (3.9, 5.7), the gap before the cross rectangles, where K = 0"),
    "eps-flat": ("P6", ("P6.slope",), "the second J lobe has amplitude 1.2 eps (residual O(eps^2) instead of O(eps^4))"),
    "dead-nonzero": ("P6", ("P6.nonzero",), "the window is c in (3.9, 5.7), where the data are an exact chart (L' = 0)"),
    "no-correction": ("P7", ("P7.residual", "P7.lpp"), "the corrected solve uses N = 0 parameters"),
    "dead-window": ("P7", ("P7.live",), "the verification window is the gap before the cross rectangles, where K = 0"),
    "lam-zero": ("P7", ("P7.amp",), "the Tikhonov parameter is 1e-9 in place of 1e-3 (the correction grows)"),
    "coarse-b": ("P7", ("P7.spread",), "the two verification quadratures use 24 and 36 panels in place of 96 and 144"),
    "band-narrow": ("P8", ("P8.band",), "the wide band has margin -0.3: it shrinks inside the supports of H' and J'"),
    "chart-early": ("P7", ("P7.chart",), "the chart is examined at t = 6.5, inside the cross rectangles, where K != 0"),
}

RESULTS = []


def mut(name):
    return MUT == name


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------
# Fixed criteria.  Written to the raw README before the first real run.
# ---------------------------------------------------------------------------------------------
TOL_DERIV = 1e-8  # P0   max |Prof.d - central difference|
TOL_PLANT = 1e-9  # P1   |L'(10) - 2 h j|, h = j = 3/2
TOL_SPREAD = 1e-10  # P1   max |L'(48 panels) - L'(96 panels)|
TOL_MONO = 1e-12  # P1   L' nondecreasing, A >= 1 up to this slack
TOL_FD = 1e-5  # P2   max |A - (-p_s / pdot)| at the finest step, Richardson stencil
ORD_LO, ORD_HI = 12.0, 20.0  # P2   error ratio between steps delta and delta/2 (fourth order: 16)
TOL_SUM = 1e-9  # P3   |L'(T) - 2 DH DJ|
TOL_THETA = 1e-6  # P3   max |A_t(T,s) - 2 Phi'(s)|
KAPPA_SLACK = 1e-3  # P4   relative slack on the focusing bounds (grid estimate of kappa, tau_a)
TOL_ZERO = 1e-8  # P4   planted estimator: first zero of cos(sqrt(k) t)
TOL_CONV = 1e-12  # P5   max |F*G| over the window, relative to max int |F||G|
LIVE_LIN = 0.1  # P5   min over the window of int |F| |G| dc, in units of eps^2
SLOPE_LO, SLOPE_HI = 3.8, 4.2  # P6   log2 R(2 eps) / R(eps)
R_MIN = 1e-7  # P6   the linear data are not an exact chart: R(0.1) above this
TOL_B = 1e-7  # P7   max |L'| over the fresh verification grid
TOL_B_SPREAD = 1e-10  # P7   |L'(96 panels) - L'(144 panels)| on the verification grid
TOL_LPP = 1e-6  # P7   max |L''| = max |int K dx| on the verification grid (the uncorrected value is printed)
LIVE_B = 1e-3  # P7   min over the window of int |K| A ds, in units of eps^2
AMP_B = 0.25  # P7   max |correction to H| in units of eps
TOL_BAND = 1e-10  # P8   |L'(margin 0.05) - L'(margin 0.5)| on the verification points of P7
MARGIN_WIDE = 0.5  # P8
MARGIN_NARROW = -0.3  # P8 control
N_B = 44  # P7   correction bumps
LAM_B = 1e-3  # P7   Tikhonov parameter relative to the largest singular value of the linear response
ITER_B = 4  # P7   Gauss-Newton steps with the frozen linear response
PAN_FIT, PAN_A, PAN_B = 96, 96, 144  # P7   s-panels of the fit and of the two verification evaluations
EPS_B = 0.05

# live-interval data: H = H1(p) - H1(p - D), H1 = step_0 - step_d (a bump), J = J1(q) + J1(q - D)
D_LAB, D_LOBE, W_LOBE = 6.0, 1.0, 1.0
WINDOW = (6.6, 8.4)  # values of c = p + q
DEAD = (3.9, 5.7)  # control window before the cross rectangles, where K = 0
CORR_A, CORR_B, CORR_HW = 5.0, 9.0, 0.2  # correction bumps: support [CORR_A, CORR_B], width CORR_HW


# ---------------------------------------------------------------------------------------------
# profiles: sums of smooth steps and Chebyshev bumps built on S(x) = f(x) / (f(x) + f(1 - x))
# ---------------------------------------------------------------------------------------------
def _f(y):
    y = np.asarray(y, float)
    out = np.zeros_like(y)
    m = y > 0
    out[m] = np.exp(-1.0 / y[m])
    return out


def _df(y):
    y = np.asarray(y, float)
    out = np.zeros_like(y)
    m = y > 0
    out[m] = np.exp(-1.0 / y[m]) / y[m] ** 2
    return out


def S(x):
    a, b = _f(x), _f(1 - np.asarray(x, float))
    return a / (a + b)


def dS(x):
    x = np.asarray(x, float)
    a, b, da, db = _f(x), _f(1 - x), _df(x), _df(1 - x)
    return (da * b + a * db) / (a + b) ** 2


class Prof:
    """terms (kind, amp, c, w, k): 'step' amp S((p-c)/w);  'bump' amp S(u) S(1-u) T_k(2u-1), u = (p-c)/w;
    'bumps0' with arrays amp, c: sum_j amp_j S(u_j) S(1-u_j), one common width w."""

    def __init__(self, terms):
        self.terms = list(terms)

    def __call__(self, p):
        p = np.asarray(p, float)
        out = np.zeros_like(p)
        for kind, amp, c, w, k in self.terms:
            if kind == "bumps0":
                u = (np.asarray(p)[..., None] - c) / w
                out += (S(u) * S(1 - u)) @ amp
                continue
            u = (p - c) / w
            if kind == "step":
                out += amp * S(u)
            else:
                out += amp * S(u) * S(1 - u) * Cheb.chebval(2 * u - 1, [0] * k + [1])
        return out

    def d(self, p):
        p = np.asarray(p, float)
        out = np.zeros_like(p)
        for kind, amp, c, w, k in self.terms:
            if kind == "bumps0":
                u = (np.asarray(p)[..., None] - c) / w
                out += (dS(u) * S(1 - u) - S(u) * dS(1 - u)) @ amp / w
                continue
            u = (p - c) / w
            if kind == "step":
                out += amp * dS(u) / w
            else:
                tk = Cheb.chebval(2 * u - 1, [0] * k + [1])
                dtk = Cheb.chebval(2 * u - 1, Cheb.chebder([0] * k + [1])) if k > 0 else 0.0 * u
                if mut("bump-deriv"):
                    dtk = 0.0 * u
                su, s1 = S(u), S(1 - u)
                out += amp / w * (dS(u) * s1 * tk - su * dS(1 - u) * tk + su * s1 * 2 * dtk)
        return out

    def hull(self):
        act = []
        for kind, a, c, w, _k in self.terms:
            if kind == "bumps0":
                act += [(cj, w) for aj, cj in zip(a, c) if aj != 0]
            elif a != 0:
                act.append((c, w))
        return min(c for c, w in act), max(c + w for c, w in act)

    def total(self):
        return sum(a for kind, a, c, w, k in self.terms if kind == "step")

    def range(self, n=4001):
        lo, hi = self.hull()
        v = self(np.linspace(lo - 0.5, hi + 0.5, n))
        return v.min(), v.max()


def gl_nodes(lo, hi, panels, order=10):
    x, w = leggauss(order)
    e = np.linspace(lo, hi, panels + 1)
    s = np.concatenate([(e[i] + e[i + 1]) / 2 + (e[i + 1] - e[i]) / 2 * x for i in range(panels)])
    ww = np.concatenate([(e[i + 1] - e[i]) / 2 * w for i in range(panels)])
    return s, ww


# ---------------------------------------------------------------------------------------------
# normal geodesics of S0 and the Jacobi field
# ---------------------------------------------------------------------------------------------
def kern(H, J, p, q):
    """K = 2 H'(p) J'(q) exp(-2 H(p) J(q))."""
    e = 1.0 if mut("kernel-exp") else np.exp(-2 * H(p) * J(q))
    fac = 1.0 if mut("jacobi-factor") else 2.0
    sg = -1.0 if mut("kernel-sign") else 1.0
    return sg * fac * H.d(p) * J.d(q) * e


def geodesics(H, J, s, tgrid, rtol=1e-12, atol=1e-13, phi=False):
    """State per geodesic: p, q, w = 1/pdot, A, A_t [, Phi = int H' J dp].  Requires sigma = 0 near S0."""
    n = len(s)
    p0 = -1 - s / R2
    q0 = -1 + s / R2
    nv = 6 if phi else 5
    y0 = np.concatenate([p0, q0, R2 * np.ones(n), np.ones(n), np.zeros(n)] + ([np.zeros(n)] if phi else []))

    def rhs(t, Y):
        p, q, w, A = Y[:n], Y[n:2 * n], Y[2 * n:3 * n], Y[3 * n:4 * n]
        Jv = J(q)
        out = [1 / w, w * np.exp(-2 * H(p) * Jv) / 2, 2 * H.d(p) * Jv, Y[4 * n:5 * n], kern(H, J, p, q) * A]
        if phi:
            out.append(H.d(p) * Jv / w)
        return np.concatenate(out)

    sol = solve_ivp(rhs, (0, float(tgrid[-1])), y0, method="DOP853", t_eval=tgrid, rtol=rtol, atol=atol)
    assert sol.success, sol.message
    Y = sol.y.reshape(nv, n, len(tgrid))
    out = dict(p=Y[0], q=Y[1], w=Y[2], A=Y[3], At=Y[4])
    if phi:
        out["Phi"] = Y[5]
    return out


def band(H, J, margin=0.05):
    a_h, b_h = H.hull()
    a_j, b_j = J.hull()
    return (a_j - b_h) / R2 - margin, (b_j - a_h) / R2 + margin


def Lprime(H, J, tgrid, panels, order=10, margin=0.05):
    lo, hi = band(H, J, margin)
    s, w = gl_nodes(lo, hi, panels, order)
    G = geodesics(H, J, s, tgrid)
    K = kern(H, J, G["p"], G["q"])
    return dict(Lp=(G["At"] * w[:, None]).sum(0), Lpp=(K * G["A"] * w[:, None]).sum(0),
                live=(np.abs(K) * G["A"] * w[:, None]).sum(0), Amin=G["A"].min(), Amin_t=G["A"].min(0), G=G, s=s, K=K)


def rich(stencil_s0, delta, H, J, tgrid, phi=False):
    """Geodesics at s0 -/+ delta, s0 -/+ delta/2 and s0, in that order per s0."""
    offs = np.array([-delta, -delta / 2, 0.0, delta / 2, delta])
    s = (np.asarray(stencil_s0)[:, None] + offs[None, :]).ravel()
    G = geodesics(H, J, s, tgrid, phi=phi)
    n0 = len(stencil_s0)
    return {k: (v.reshape(n0, 5, -1) if isinstance(v, np.ndarray) else v) for k, v in G.items()}


def richardson(f, delta):
    """f: [n0, 5, nt] at offsets -d, -d/2, 0, d/2, d.  Fourth-order central derivative at the middle."""
    d1 = (f[:, 4] - f[:, 0]) / (2 * delta)
    d2 = (f[:, 3] - f[:, 1]) / delta
    if mut("stencil-2nd"):
        return d2
    return (4 * d2 - d1) / 3


# ---------------------------------------------------------------------------------------------
# data sets
# ---------------------------------------------------------------------------------------------
def stepsP(spec, w=1.0):
    return Prof([("step", a, c, w, 0) for a, c in spec])


def corr_centers(m):
    """Left edges of the m correction bumps (width CORR_HW) tiling [CORR_A, CORR_B]."""
    return np.linspace(CORR_A, CORR_B - CORR_HW, m)


def live_data(eps, x=(), j2=1.0, shiftD=0.0):
    """Linear live interval: H = H1(p) - H1(p-D), J = J1(q) + j2 J1(q-D); plus eps^3 sum_j x_j bump_j(p)."""
    d, D, w = D_LOBE, D_LAB, W_LOBE
    th = [("step", eps, 0, w, 0), ("step", -eps, d, w, 0), ("step", -eps, D, w, 0), ("step", eps, D + d, w, 0)]
    if len(x):
        th.append(("bumps0", eps ** 3 * np.asarray(x, float), corr_centers(len(x)), CORR_HW, 0))
    tj = [("step", eps, 0, w, 0), ("step", j2 * eps, D + shiftD, w, 0)]
    return Prof(th), Prof(tj)


def cgrid(lo, hi, n):
    return (np.linspace(lo, hi, n) + 2) / R2  # c = p + q = sqrt(2) t - 2


# ---------------------------------------------------------------------------------------------
# focusing helpers
# ---------------------------------------------------------------------------------------------
def first_zero(t, A, At):
    """First downward zero of each row of A (Hermite cubic through A, A_t); inf if none."""
    out = np.full(A.shape[0], np.inf)
    for i in range(A.shape[0]):
        neg = np.nonzero(A[i] <= 0)[0]
        if len(neg) == 0:
            continue
        j = neg[0]
        if j == 0:
            out[i] = 0.0
            continue
        if mut("zero-linear"):
            a0, a1 = A[i, j - 1], A[i, j]
            out[i] = t[j - 1] + (t[j] - t[j - 1]) * a0 / (a0 - a1)
            continue
        sp = CubicHermiteSpline(t[j - 1:j + 1], A[i, j - 1:j + 1], At[i, j - 1:j + 1])
        out[i] = brentq(sp, t[j - 1], t[j], xtol=1e-14)
    return out


def kappa_closed(H, J):
    """Closed-form sup of K_- from the data: 2 max (H' J')_- exp(2 max (H J)_-)."""
    hmin, hmax = H.range()
    jmin, jmax = J.range()
    dh = H.d(np.linspace(H.hull()[0], H.hull()[1], 4001))
    dj = J.d(np.linspace(J.hull()[0], J.hull()[1], 4001))
    m_neg = max(dh.max() * (-dj).max(), (-dh).max() * dj.max(), 0.0)
    pmin = min(hmin * jmin, hmin * jmax, hmax * jmin, hmax * jmax)
    return (0.01 if mut("kappa-scale") else 1.0) * 2 * m_neg * np.exp(2 * max(-pmin, 0.0))


# ---------------------------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------------------------
def P0():
    H = Prof([("step", 0.4, 0, 1, 0), ("bump", 0.3, 0.5, 3.0, 0), ("bump", -0.2, 0.2, 2.5, 1),
              ("bump", 0.1, 1.0, 2.0, 3), ("bump", 0.05, -0.5, 4.0, 8)])
    p = np.linspace(-0.6, 3.6, 4001)
    h = 1e-5
    fd = (H(p + h) - H(p - h)) / (2 * h)
    err = np.abs(H.d(p) - fd).max()
    check("P0.deriv", err <= TOL_DERIV, f"max |H' - central difference| = {err:.3e} (tol {TOL_DERIV:g})")


def P1():
    h = j = 1.5
    H = stepsP([(1.4 if mut("plant-h") else h, 0)])
    J = stepsP([(j, 0)])
    tg = np.array([0, 2, 4, 6, 8, 10.0])
    pa, pb = (4, 8) if mut("coarse-quad") else (48, 96)
    r48 = Lprime(H, J, tg, pa)
    r96 = Lprime(H, J, tg, pb)
    target = 2 * 1.5 * 1.5
    e = r96["Lp"][-1] - target
    check("P1.value", abs(e) <= TOL_PLANT, f"L'(10) - 2 h j = {e:.3e} (tol {TOL_PLANT:g}); L' = {np.array2string(r96['Lp'], precision=8)}")
    sp = np.abs(r48["Lp"] - r96["Lp"]).max()
    check("P1.spread", sp <= TOL_SPREAD, f"max |L'({pa} panels) - L'({pb} panels)| = {sp:.3e} (tol {TOL_SPREAD:g})")
    dmin = np.diff(r96["Lp"]).min()
    check("P1.monotone", dmin >= -TOL_MONO, f"min diff L' = {dmin:.3e}; L'' after the lump = {r96['Lpp'][-1]:.3e}")
    check("P1.Amin", r96["Amin"] >= 1 - TOL_MONO, f"min A = {r96['Amin']:.12f} (A >= 1 for K >= 0)")


RICH_H = [(0.5, 0.0), (-0.9, 1.1), (0.6, 2.0)]
RICH_J = [(0.4, 0.0), (-0.7, 0.8), (0.5, 1.9)]
MIX_H = [(0.30, 0.0), (-0.15, 1.2), (0.25, 2.4)]
MIX_J = [(0.25, 0.0), (-0.10, 1.5), (0.20, 3.0)]


def P2():
    H, J = stepsP(RICH_H), stepsP(RICH_J)
    lo, hi = band(H, J)
    s0 = np.linspace(lo + 0.4, hi - 0.4, 9)
    tg = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    errs = {}
    for delta in (0.01, 0.005, 0.0025):
        G = rich(s0, delta, H, J, tg)
        A_fd = -richardson(G["p"], delta) * G["w"][:, 2]
        errs[delta] = np.abs(G["A"][:, 2] - A_fd).max()
    Kv = kern(H, J, G["p"][:, 2], G["q"][:, 2])
    check("P2.jacobian", errs[0.0025] <= TOL_FD,
          f"max |A - (-p_s / pdot)| = {errs[0.01]:.3e}, {errs[0.005]:.3e}, {errs[0.0025]:.3e} at delta = 0.01, 0.005, 0.0025 "
          f"(tol {TOL_FD:g} at the last); |A| in [{np.abs(G['A'][:, 2]).min():.3f}, {np.abs(G['A'][:, 2]).max():.3f}], "
          f"K in [{Kv.min():.3f}, {Kv.max():.3f}]")
    ratio = errs[0.005] / max(errs[0.0025], 1e-300)
    check("P2.order", ORD_LO <= ratio <= ORD_HI,
          f"error ratio delta 0.005 / 0.0025 = {ratio:.2f} in [{ORD_LO:g}, {ORD_HI:g}] (stencil truncation, fourth order)")


def P3():
    H, J = stepsP(MIX_H), stepsP(MIX_J)
    dh, dj = H.total(), J.total()
    lo, hi = band(H, J)
    T = 13.0
    tg = np.array([T])
    rr = Lprime(H, J, np.linspace(0, T, 27), 96)
    target = (1 if mut("sum-rule-half") else 2) * dh * dj
    e = rr["Lp"][-1] - 2 * dh * dj if not mut("sum-rule-half") else rr["Lp"][-1] - target
    kk = rr["K"]
    check("P3.sum", abs(e) <= TOL_SUM, f"L'({T:g}) - {'1' if mut('sum-rule-half') else '2'} DH DJ = {e:.3e} (tol {TOL_SUM:g}); "
          f"DH = {dh:g}, DJ = {dj:g}, L' = {rr['Lp'][-1]:.9f}; min A = {rr['Amin']:.4f}; K in [{kk.min():.3f}, {kk.max():.3f}]")
    s0 = np.linspace(lo + 0.4, hi - 0.4, 9)
    delta = 0.01
    G = rich(s0, delta, H, J, tg, phi=True)
    dphi = richardson(G["Phi"], delta)[:, 0]
    theta = G["At"][:, 2, 0]
    fac = 1.0 if mut("theta-half") else 2.0
    err = np.abs(theta - fac * dphi).max()
    check("P3.theta", err <= TOL_THETA, f"max |A_t(T,s) - {fac:g} Phi'(s)| = {err:.3e} (tol {TOL_THETA:g}); "
          f"theta in [{theta.min():.4f}, {theta.max():.4f}]")


def P4():
    # planted estimator: first zero of cos(sqrt(k) t) is pi / (2 sqrt k)
    k = 3.7
    t = np.linspace(0, 2, 201)
    z = first_zero(t, np.cos(np.sqrt(k) * t)[None, :], (-np.sqrt(k) * np.sin(np.sqrt(k) * t))[None, :])[0]
    e = z - np.pi / (2 * np.sqrt(k))
    check("P4.estimator", abs(e) <= TOL_ZERO, f"first zero - pi / (2 sqrt k) = {e:.3e} (tol {TOL_ZERO:g})")
    sets = {
        "NEG (h = 0.8, J = -0.8)": (stepsP([(0.8, 0)]), stepsP([(-0.8, 0)])),
        "DIP (eps = 0.5)": live_data(0.5),
    }
    for name, (H, J) in sets.items():
        lo, hi = band(H, J)
        s, _ = gl_nodes(lo, hi, 24)
        tg = np.arange(0, 12.0 + 1e-9, 0.01)
        G = geodesics(H, J, s, tg)
        K = kern(H, J, G["p"], G["q"])
        tf = first_zero(tg, G["A"], G["At"])
        kap_cf = kappa_closed(H, J)
        bound_cf = (np.pi if mut("bound-pi") else np.pi / 2) / np.sqrt(kap_cf)
        Tf = tf.min()
        check(f"P4.closed[{name}]", Tf >= bound_cf * (1 - KAPPA_SLACK),
              f"first focusing time {Tf:.4f} >= pi/(2 sqrt kappa) = {bound_cf:.4f} (kappa_cf = {kap_cf:.3f}, ratio {Tf / bound_cf:.3f}); "
              f"measured max K_- = {max(0.0, -K.min()):.3f}")
        ok = True
        worst = np.inf
        for i in np.nonzero(np.isfinite(tf))[0]:
            neg = K[i] < -1e-14
            if not neg.any():
                ok = False
                continue
            ta = tg[np.argmax(neg)]
            kap = -K[i].min()
            b = ta + (np.pi if mut("bound-pi") else np.pi / 2) / np.sqrt(kap)
            worst = min(worst, tf[i] / b)
            ok &= tf[i] >= b * (1 - KAPPA_SLACK)
        check(f"P4.geodesic[{name}]", ok, f"{int(np.isfinite(tf).sum())} of {len(tf)} geodesics focus before t = 12; "
              f"min T_f / (tau_a + pi/(2 sqrt kappa_s)) = {worst:.4f}")


def conv_window(H, J, c, panels=256):
    """int H'(p) J'(c - p) dp and the same with absolute values (linear order, no ODE)."""
    a_h, b_h = H.hull()
    p, w = gl_nodes(a_h, b_h, panels)
    out = np.zeros(len(c))
    ab = np.zeros(len(c))
    hp = H.d(p)
    for i, ci in enumerate(c):
        g = J.d(ci - p)
        out[i] = (w * hp * g).sum()
        ab[i] = (w * np.abs(hp) * np.abs(g)).sum()
    return out, ab


def P5():
    eps = 0.1
    j2 = 1.2 if mut("lin-asym") else 1.0
    H, J = live_data(eps, j2=j2, shiftD=0.3 if mut("shift-D") else 0.0)
    win = DEAD if mut("dead-lin") else WINDOW
    c = np.linspace(*win, 201)
    v, ab = conv_window(H, J, c)
    v2, _ = conv_window(H, J, c, 128)
    check("P5.cancel", np.abs(v).max() <= TOL_CONV * ab.max(),
          f"max |F*G| = {np.abs(v).max():.3e} over c in {win}, max int |F||G| = {ab.max():.3e} (rel tol {TOL_CONV:g}); "
          f"256 vs 128 panels differ by {np.abs(v - v2).max():.2e}")
    check("P5.live", ab.min() >= LIVE_LIN * eps ** 2,
          f"min int |F||G| = {ab.min():.3e} = {ab.min() / eps ** 2:.3f} eps^2 (bound {LIVE_LIN:g} eps^2)")


def window_Lp(eps, panels, tg, x=(), j2=1.0, margin=0.05):
    H, J = live_data(eps, x=x, j2=j2)
    return Lprime(H, J, tg, panels, margin=margin)


def P6():
    j2 = 1.2 if mut("eps-flat") else 1.0
    tg = cgrid(*(DEAD if mut("dead-nonzero") else WINDOW), 41)
    R = {}
    sp = 0.0
    for eps in (0.05, 0.1):
        a = window_Lp(eps, 48, tg, j2=j2)
        b = window_Lp(eps, 96, tg, j2=j2)
        R[eps] = np.abs(b["Lp"]).max()
        sp = max(sp, np.abs(a["Lp"] - b["Lp"]).max())
        print(f"       eps = {eps}: max |L'| over the window = {R[eps]:.4e}, min A = {b['Amin']:.4f}", flush=True)
    slope = np.log2(R[0.1] / R[0.05]) if R[0.05] > 0 else float("nan")
    check("P6.slope", SLOPE_LO <= slope <= SLOPE_HI, f"log2 R(0.1)/R(0.05) = {slope:.4f} in [{SLOPE_LO}, {SLOPE_HI}]; "
          f"R/eps^4 = {R[0.05] / 0.05 ** 4:.3f}, {R[0.1] / 0.1 ** 4:.3f}; resolution spread {sp:.2e}")
    check("P6.nonzero", R[0.1] >= R_MIN, f"R(0.1) = {R[0.1]:.3e} >= {R_MIN:g}: the linear data are not an exact chart")


def lin_response(J, c, m, eps):
    """Linear response of L'(c) to the m correction bumps (unit amplitude x eps^3): 2 int phi_j(p) J'(c - p) dp."""
    B = np.zeros((len(c), m))
    for j, a in enumerate(corr_centers(m)):
        p, w = gl_nodes(a, a + CORR_HW, 6, 8)
        u = (p - a) / CORR_HW
        phi = S(u) * S(1 - u)
        for i, ci in enumerate(c):
            B[i, j] = 2 * eps ** 3 * (w * phi * J.d(ci - p)).sum()
    return B


def fit_x(eps, win, lam_rel, n_par):
    """Frozen-Jacobian Tikhonov Gauss-Newton: the correction x (units eps^3) of H on the fit grid of the window."""
    cfit = np.linspace(*win, 41)
    tfit = (cfit + 2) / R2
    x = np.zeros(n_par)
    hist = []
    lpp0 = float("nan")
    if n_par:
        _, J = live_data(eps)
        B = lin_response(J, cfit, n_par, eps)
        U, sv, Vt = np.linalg.svd(B, full_matrices=False)
        lam = lam_rel * sv[0]
        filt = sv / (sv ** 2 + lam ** 2)
        for it in range(ITER_B + 1):
            wl = window_Lp(eps, PAN_FIT, tfit, x=x)
            r = wl["Lp"]
            hist.append(np.abs(r).max())
            if it == 0:
                lpp0 = np.abs(wl["Lpp"]).max()
            if it < ITER_B:
                x = x - Vt.T @ (filt * (U.T @ r))
        print("       max |L'| on the fit grid by Gauss-Newton step: " + ", ".join(f"{h:.2e}" for h in hist), flush=True)
    return x, hist, lpp0


def P7():
    eps = EPS_B
    lam_rel = 1e-9 if mut("lam-zero") else LAM_B
    n_par = 0 if mut("no-correction") else N_B
    win = DEAD if mut("dead-window") else WINDOW
    pan_a, pan_b = (24, 36) if mut("coarse-b") else (PAN_A, PAN_B)
    tver = cgrid(*win, 103)[1:-1]
    x, hist, lpp0 = fit_x(eps, win, lam_rel, n_par)
    a = window_Lp(eps, pan_a, tver, x=x)
    b = window_Lp(eps, pan_b, tver, x=x)
    resid = np.abs(b["Lp"]).max()
    lpp = np.abs(b["Lpp"]).max()
    sp = np.abs(a["Lp"] - b["Lp"]).max()
    amp = eps ** 3 * np.abs(x).max() / eps if n_par else 0.0
    check("P7.residual", resid <= TOL_B, f"max |L'| on {len(tver)} fresh points in c in {win} = {resid:.3e} (tol {TOL_B:g}), "
          f"N = {n_par}, uncorrected {hist[0] if hist else float('nan'):.3e}")
    check("P7.spread", sp <= TOL_B_SPREAD, f"max |L'({pan_a} panels) - L'({pan_b} panels)| = {sp:.3e} (tol {TOL_B_SPREAD:g})")
    check("P7.lpp", lpp <= TOL_LPP, f"max |L''| = max |int K dx| on the same points = {lpp:.3e} (tol {TOL_LPP:g}); "
          f"uncorrected on the fit grid {lpp0 if hist else float('nan'):.3e}")
    check("P7.live", b["live"].min() >= LIVE_B * eps ** 2,
          f"min int |K| A ds = {b['live'].min():.3e} = {b['live'].min() / eps ** 2:.4f} eps^2 (bound {LIVE_B:g} eps^2)")
    check("P7.amp", amp <= AMP_B, f"max |correction to H| = {amp:.4f} eps (bound {AMP_B:g} eps); max |x| = {np.abs(x).max() if n_par else 0:.2f} eps^3")
    H, J = live_data(eps, x=x)
    T_end = 6.5 if mut("chart-early") else 13.0
    tg = np.linspace(0, T_end, 131)
    c = Lprime(H, J, tg, PAN_A)
    th = c["G"]["At"][:, -1]
    A13 = c["G"]["A"][:, -1]
    neg = th < 0
    t_late = T_end + (A13[neg] / -th[neg]).min() if neg.any() else np.inf
    k_end = np.abs(c["K"][:, -1]).max()
    check("P7.chart", c["Amin"] > 0 and abs(c["Lp"][-1]) <= 1e-9 and k_end == 0.0,
          f"min A over t <= {T_end:g} = {c['Amin']:.4f} > 0, L'({T_end:g}) = {c['Lp'][-1]:.3e} (sum rule: 0), max_s |K({T_end:g})| = {k_end:.1e} "
          f"(0: every geodesic is past the support, A affine); min_s A_t = {th.min():.3e}, max_s = {th.max():.3e}; "
          f"first focusing time {t_late:.1f} (window t in [{(win[0] + 2) / R2:.2f}, {(win[1] + 2) / R2:.2f}])")


def P8():
    eps = EPS_B
    x, _, _ = fit_x(eps, WINDOW, LAM_B, N_B)
    tver = cgrid(*WINDOW, 103)[1:-1]
    H, J = live_data(eps, x=x)
    lo0, hi0 = band(H, J)
    m = MARGIN_NARROW if mut("band-narrow") else MARGIN_WIDE
    lo1, hi1 = band(H, J, m)
    pan = int(np.ceil(PAN_B * (hi1 - lo1) / (hi0 - lo0)))
    a = window_Lp(eps, PAN_B, tver, x=x)
    b = window_Lp(eps, pan, tver, x=x, margin=m)
    d = np.abs(a["Lp"] - b["Lp"]).max()
    check("P8.band", d <= TOL_BAND, f"max |L'(margin 0.05, {PAN_B} panels) - L'(margin {m:g}, {pan} panels)| over {len(tver)} points "
          f"= {d:.3e} (tol {TOL_BAND:g}); s in [{lo0:.3f}, {hi0:.3f}] against [{lo1:.3f}, {hi1:.3f}]; "
          f"max |L'| = {np.abs(a['Lp']).max():.3e}, {np.abs(b['Lp']).max():.3e}")


CHECKS = {"P0": P0, "P1": P1, "P2": P2, "P3": P3, "P4": P4, "P5": P5, "P6": P6, "P7": P7, "P8": P8}


def main():
    global MUT
    args = sys.argv[1:]
    only = skip = None
    controls = True
    for a in args:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        elif a.startswith("--only="):
            only = a.split("=", 1)[1].split(",")
        elif a.startswith("--skip="):
            skip = a.split("=", 1)[1].split(",")
        elif a == "--no-controls":
            controls = False
        elif a == "--list":
            for k, (t, e, d) in MUTATIONS.items():
                print(f"{k:14s} {t}  fires {', '.join(e):34s} {d}")
            return 0
        else:
            print(f"unknown argument {a}")
            return 2
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    names = [k for k in CHECKS if (only is None or k in only) and (skip is None or k not in skip)]
    if MUT is not None and only is None:
        names = [MUTATIONS[MUT][0]]
    t0 = time.time()
    for k in names:
        print(f"== {k} ==", flush=True)
        CHECKS[k]()
    bad = [n for n, ok in RESULTS if not ok]
    print(f"== {len(RESULTS) - len(bad)} of {len(RESULTS)} checks passed in {time.time() - t0:.0f} s ==")
    rc = 1 if bad else 0
    if MUT is None and controls and only is None and skip is None:
        fired = 0
        for name, (target, expect, desc) in MUTATIONS.items():
            out = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), f"--mutate={name}"],
                                 capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
            fl = [ln for ln in out.stdout.splitlines() if ln.startswith("[FAIL]")]
            ok = all(any(ln[7:].startswith(e) for ln in fl) for e in expect)
            tag = "FIRED" if out.returncode != 0 and ok else "SILENT"
            fired += tag == "FIRED"
            print(f"[{tag}] --mutate={name} ({target}): {desc}")
            for ln in fl[:3]:
                print("         " + ln[:240])
        print(f"== controls: {fired} of {len(MUTATIONS)} fired ==")
        rc = rc or (0 if fired == len(MUTATIONS) else 1)
    return rc


if __name__ == "__main__":
    sys.exit(main())
