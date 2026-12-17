#!/usr/bin/env python3
"""Finite-amplitude Phi' = 0 for planar closure data (#435).

Data: g2 = -2 exp(2 H(p) J(q)) dp dq, K = 2 H'(p) J'(q) exp(-2 H J), H = J = 0 on (-inf, 0], H', J' of compact
support.  Unit normal geodesics of S0 = {p + q = -2}, labelled by s (q - p = sqrt(2) s before the lump).  With
w = 1/pdot and l = ln(w / sqrt 2), a geodesic in the "time" q is (p, l) with

    dp/dq = exp(2 H J - 2 l),   dl/dq = 2 H'(p) J(q) exp(2 H J - 2 l),   l = 0 before the lump,

and Phi(s) = l(+inf) / 2 = int H'(p) J(q_s(p)) dp (planar_equal_limits.md, Proposition 2).  (p, Z = e^l) are canonical
for the Hamiltonian ht(p, Z, q) = -exp(2 H(p) J(q)) / Z, which gives the area sum rule of planar_phi435.md section 3.

Checks (each has a --mutate= control):
  S1 geodesic system from the metric (sympy)        S2 Hamiltonian form, flux identity, end values (sympy)
  S3 integration by parts and the late-region l (sympy)
  N0 second derivative of the step profile          N1a, N1b planted area sum rule (known answer, nonzero, zero)
  N2 planted linear limit of Phi (reference without ODE)     N3 corner signs of Phi at finite amplitude (Theorem C)

usage: planar_phi435.py [--mutate=NAME] [--only=S1,N1a] [--no-controls] [--list]
exit status 0 iff every selected check passes (with controls: iff also every control fires).
"""
import os
import subprocess
import sys
import time

import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp

R2 = np.sqrt(2.0)
MUT = None

MUTATIONS = {
    "metric-exp1": ("S1", ("S1",), "the Christoffel symbols are computed for -2 exp(sigma) dp dq"),
    "ham-sigma": ("S2", ("S2",), "the Hamiltonian is -exp(sigma)/Z"),
    "late-sign": ("S3", ("S3",), "the late-region l is 2 Phi - 2 DJ (H - DH)"),
    "d2-drop": ("N0", ("N0",), "the second term of S'' is dropped"),
    "area-noflux": ("N1a", ("N1a",), "the right side of the area sum rule is 0 for every data set"),
    "area-exp2": ("N1b", ("N1b",), "the left side of the area sum rule uses exp(2 l) - 1"),
    "lin-shift": ("N2", ("N2",), "the linear reference evaluates J at p - sqrt(2) s"),
    "corner-flip": ("N3", ("N3",), "the predicted corner signs are reversed"),
}

RESULTS = []


def mut(name):
    return MUT == name


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------
# Fixed criteria.  Written to the raw README (I435-mac) before the first run of record.
# ---------------------------------------------------------------------------------------------
TOL_D2 = 1e-8  # N0   max |S'' - fourth-order difference of S'| on (0, 1), step 1e-4
TOL_AREA = 1e-9  # N1a, N1b   |B_num - B_exact| / max(1, int |e^l - 1| |dP|), at every (data, q_f)
TOL_AREA_SPREAD = 1e-10  # N1a, N1b   the same quantity between N and 2N panels in p0
TOL_LIN = 1e-3  # N2   max |Phi/eps^2 - Phi_2| / max |Phi_2| at eps = 0.005
LIN_LO, LIN_HI = 1.8, 2.2  # N2   log2 of that error at eps = 0.01 over eps = 0.005 (O(eps^2): 2)
N3_EPS = (0.05, 0.5, 1.0)  # N3   amplitudes of the live data
N3_X = (0.2, 0.3, 0.4, 0.6, 0.8)  # N3   distance of the crossing point from the corner
N3_MIN_PREMISE = 3  # N3   at each eps and corner the premise must hold at the 3 smallest distances at least
TOL_AB = 1e-9  # N3   max |Phi(a) - Phi(b)| / max |Phi| on the profile
Q_START = -0.05  # every geodesic starts at q = Q_START, where sigma = 0 (J = 0 for q <= 0)


# ---------------------------------------------------------------------------------------------
# step profiles: sum_k a_k S(x - c_k), S(x) = f(x) / (f(x) + f(1 - x)), f = exp(-1/x)
# ---------------------------------------------------------------------------------------------
def _f(y):
    y = np.asarray(y, float)
    out = np.zeros_like(y)
    m = y > 0
    out[m] = np.exp(-1.0 / y[m])
    return out


def _f1(y):
    y = np.asarray(y, float)
    out = np.zeros_like(y)
    m = y > 0
    out[m] = np.exp(-1.0 / y[m]) / y[m] ** 2
    return out


def _f2(y):
    y = np.asarray(y, float)
    out = np.zeros_like(y)
    m = y > 0
    out[m] = np.exp(-1.0 / y[m]) * (1 - 2 * y[m]) / y[m] ** 4
    return out


def S0(x):
    x = np.asarray(x, float)
    a, b = _f(x), _f(1 - x)
    return a / (a + b)


def S1(x):
    x = np.asarray(x, float)
    a, b, a1, b1 = _f(x), _f(1 - x), _f1(x), -_f1(1 - x)
    return (a1 * b - a * b1) / (a + b) ** 2


def S2(x):
    x = np.asarray(x, float)
    a, b, a1, b1, a2, b2 = _f(x), _f(1 - x), _f1(x), -_f1(1 - x), _f2(x), _f2(1 - x)
    first = (a2 * b - a * b2) / (a + b) ** 2
    if mut("d2-drop"):
        return first
    return first - 2 * (a1 * b - a * b1) * (a1 + b1) / (a + b) ** 3


class Steps:
    """sum_k a_k S(x - c_k) and its first two derivatives; total = sum a_k; hull of the support of the derivative."""

    def __init__(self, spec):
        self.spec = [(float(a), float(c)) for a, c in spec]

    def __call__(self, x):
        return sum(a * S0(x - c) for a, c in self.spec)

    def d(self, x):
        return sum(a * S1(x - c) for a, c in self.spec)

    def d2(self, x):
        return sum(a * S2(x - c) for a, c in self.spec)

    def total(self):
        return sum(a for a, _ in self.spec)

    def hull(self):
        return min(c for _, c in self.spec), max(c + 1 for _, c in self.spec)


def gl_nodes(lo, hi, panels, order=10):
    x, w = leggauss(order)
    e = np.linspace(lo, hi, panels + 1)
    s = np.concatenate([(e[i] + e[i + 1]) / 2 + (e[i + 1] - e[i]) / 2 * x for i in range(panels)])
    ww = np.concatenate([(e[i + 1] - e[i]) / 2 * w for i in range(panels)])
    return s, ww


# ---------------------------------------------------------------------------------------------
# data sets
# ---------------------------------------------------------------------------------------------
def data_E():
    """Theorem E of planar_closure.md: H = 3/2 S(p), J = 3/2 S(q) (K >= 0, Delta H Delta J = 9/4)."""
    return Steps([(1.5, 0.0)]), Steps([(1.5, 0.0)])


def data_bump():
    """H = S(p) - S(p - 1) (a bump, Delta H = 0), J = S(q): K changes sign and the geodesics focus inside the lump."""
    return Steps([(1.0, 0.0), (-1.0, 1.0)]), Steps([(1.0, 0.0)])


def data_live(eps):
    """planar_equal_limits.md section 4: H = H1(p) - H1(p - 6), H1 = eps (S(p) - S(p - 1)); J = eps (S(q) + S(q - 6))."""
    H = Steps([(eps, 0.0), (-eps, 1.0), (-eps, 6.0), (eps, 7.0)])
    J = Steps([(eps, 0.0), (eps, 6.0)])
    return H, J


# ---------------------------------------------------------------------------------------------
# geodesics in the time q
# ---------------------------------------------------------------------------------------------
def flow(H, J, p0, qs, var=False, psi=False, rtol=1e-12, atol_p=1e-13, atol_l=1e-13):
    """Integrate (p, l) [and d/dp0 of both] [and psi = -int H(p) J'(q) dq] from q = Q_START, p = p0, l = 0 to the
    times qs.  Returns arrays [n, len(qs)]."""
    p0 = np.asarray(p0, float)
    n = len(p0)
    y0 = [p0, np.zeros(n)]
    atol = [np.full(n, atol_p), np.full(n, atol_l)]
    if var:
        y0 += [np.ones(n), np.zeros(n)]
        atol += [np.full(n, atol_p), np.full(n, atol_l)]
    if psi:
        y0 += [np.zeros(n)]
        atol += [np.full(n, atol_l)]

    def rhs(q, Y):
        p, l = Y[:n], Y[n:2 * n]
        qa = np.array([q])
        Jq = float(J(qa)[0])
        Hp, H1 = H(p), H.d(p)
        E = np.exp(2 * Hp * Jq - 2 * l)
        out = [E, 2 * H1 * Jq * E]
        if var:
            P1, L1 = Y[2 * n:3 * n], Y[3 * n:4 * n]
            out += [E * (2 * H1 * Jq * P1 - 2 * L1), 2 * Jq * E * ((H.d2(p) + 2 * H1 ** 2 * Jq) * P1 - 2 * H1 * L1)]
        if psi:
            out += [-Hp * float(J.d(qa)[0])]
        return np.concatenate(out)

    qs = np.atleast_1d(np.asarray(qs, float))
    sol = solve_ivp(rhs, (Q_START, float(qs[-1])), np.concatenate(y0), method="DOP853", t_eval=qs, rtol=rtol,
                    atol=np.concatenate(atol))
    assert sol.success, sol.message
    Y = sol.y.reshape(len(y0), n, len(qs))
    out = dict(p=Y[0], l=Y[1])
    if var:
        out.update(P1=Y[2], L1=Y[3])
    if psi:
        out.update(psi=Y[-1])
    return out


def p0_of_s(s):
    return Q_START - R2 * np.asarray(s, float)


def phi_of_s(H, J, s, **kw):
    """Phi(s) two ways, from the flow to q_f = (end of supp J') + 0.01: (a) l(q_f)/2 plus the exact late-region part,
    (b) DH DJ + psi = DH DJ - int H(P_s(q)) J'(q) dq (Lemma 3).  (a) is the definition; near the top-left corner it
    is a difference of O(eps^2) terms, (b) is not."""
    qf = J.hull()[1] + 0.01
    G = flow(H, J, p0_of_s(s), [qf], psi=True, **kw)
    pf, lf = G["p"][:, 0], G["l"][:, 0]
    return 0.5 * (lf + 2 * J.total() * (H.total() - H(pf))), H.total() * J.total() + G["psi"][:, 0]


# ---------------------------------------------------------------------------------------------
# S1-S3: symbolic steps
# ---------------------------------------------------------------------------------------------
pS, qS = sp.symbols("p q", real=True)
HS, JS = sp.Function("H"), sp.Function("J")


def christoffel(g, X):
    gi = g.inv()
    n = len(X)
    return [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, c], X[b]) + sp.diff(g[d, b], X[c]) - sp.diff(g[b, c], X[d]))
                              for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]


def S1check():
    sig = HS(pS) * JS(qS)
    k = 1 if mut("metric-exp1") else 2
    g = sp.Matrix([[0, -sp.exp(k * sig)], [-sp.exp(k * sig), 0]])
    G = christoffel(g, [pS, qS])
    want = {(0, 0, 0): 2 * sp.diff(sig, pS), (1, 1, 1): 2 * sp.diff(sig, qS)}
    bad_chr = [(a, b, c) for a in range(2) for b in range(2) for c in range(2)
               if sp.simplify(G[a][b][c] - want.get((a, b, c), 0)) != 0]
    # velocities u = pdot, v = qdot; geodesic accelerations from G
    u, v, ell = sp.symbols("u v ell", real=True)
    vel = [u, v]
    acc = [-sum(G[a][b][c] * vel[b] * vel[c] for b in range(2) for c in range(2)) for a in range(2)]
    # unit normalization 2 exp(2 sigma) u v = 1 and w = 1/u = sqrt(2) e^l
    sub = {u: 1 / (sp.sqrt(2) * sp.exp(ell))}
    vn = sp.exp(-2 * sig) / (2 * u)
    Qp = (vn / u).subs(sub)  # dq/dp
    r1 = sp.simplify(Qp - sp.exp(2 * ell - 2 * sig))
    # dl/dtau = -udot/u, so dl/dp = -udot/u^2
    dldp = sp.simplify((-acc[0] / u ** 2).subs(v, vn).subs(sub))
    r2 = sp.simplify(dldp - 2 * sp.diff(sig, pS))
    # second derivative of q(p) along the geodesic, from the accelerations ...
    Qpp_geo = ((acc[1] * u - v * acc[0]) / u ** 3).subs(v, vn).subs(sub)
    # ... and from differentiating dq/dp = exp(2 l - 2 sigma(p, q)) with dl/dp = 2 sigma_p, dq/dp = Qp
    Qpp_sys = sp.exp(2 * ell - 2 * sig) * (2 * 2 * sp.diff(sig, pS) - 2 * sp.diff(sig, pS) - 2 * sp.diff(sig, qS) * Qp)
    r3 = sp.simplify(Qpp_geo - Qpp_sys)
    # q-time form: dp/dq = 1/Qp, dl/dq = (dl/dp)/Qp
    r4 = sp.simplify(1 / Qp - sp.exp(2 * sig - 2 * ell))
    r5 = sp.simplify(2 * sp.diff(sig, pS) / Qp - 2 * sp.diff(HS(pS), pS) * JS(qS) * sp.exp(2 * sig - 2 * ell))
    ok = not bad_chr and all(r == 0 for r in (r1, r2, r3, r4, r5))
    check("S1", ok, f"nonzero Christoffels as expected: {not bad_chr} (bad {bad_chr}); dq/dp, dl/dp, q'' from the "
                    f"geodesic equation, q-time form: residuals {[r1, r2, r3, r4, r5]}")


def S2check():
    ell, Z, s = sp.symbols("ell Z s", real=True)
    sig = HS(pS) * JS(qS)
    ht = -sp.exp((1 if mut("ham-sigma") else 2) * sig) / Z
    pdot = sp.exp(2 * sig - 2 * ell)  # dp/dq of S1
    ldot = 2 * sp.diff(HS(pS), pS) * JS(qS) * sp.exp(2 * sig - 2 * ell)  # dl/dq of S1
    r1 = sp.simplify(sp.diff(ht, Z).subs(Z, sp.exp(ell)) - pdot)
    r2 = sp.simplify((-sp.diff(ht, pS)).subs(Z, sp.exp(ell)) - sp.exp(ell) * ldot)  # dZ/dq = Z dl/dq
    # flux identity along a curve (P(s), Zc(s)) at fixed q: Zdot P_s - Z_s Pdot = -d/ds ht(P(s), Zc(s), q)
    P, Zc = sp.Function("P")(s), sp.Function("Zc")(s)
    hz = sp.diff(ht, Z).subs({pS: P, Z: Zc})
    hp = sp.diff(ht, pS).subs({pS: P, Z: Zc})
    r3 = sp.simplify(-hp * sp.diff(P, s) - sp.diff(Zc, s) * hz + sp.diff(ht.subs({pS: P, Z: Zc}), s))
    # end values at Z = 1: far right H = DH (sigma = DH J(q)), far left H = 0
    DH = sp.symbols("DH", real=True)
    r4 = sp.simplify(ht.subs({HS(pS): DH, Z: 1}) + sp.exp(2 * DH * JS(qS)))
    r5 = sp.simplify(ht.subs({HS(pS): 0, Z: 1}) + 1)
    # d B / dq = -(ht(p0 -> +inf) - ht(p0 -> -inf)) = exp(2 DH J) - 1
    r6 = sp.simplify(-(ht.subs({HS(pS): DH, Z: 1}) - ht.subs({HS(pS): 0, Z: 1})) - (sp.exp(2 * DH * JS(qS)) - 1))
    ok = all(r == 0 for r in (r1, r2, r3, r4, r5, r6))
    check("S2", ok, f"Hamilton equations of -exp(2 sigma)/Z, flux identity, end values, dB/dq: residuals "
                    f"{[r1, r2, r3, r4, r5, r6]}")


def S3check():
    Q = sp.Function("Q")(pS)
    r1 = sp.simplify(sp.diff(HS(pS) * JS(Q), pS)
                     - (sp.diff(HS(pS), pS) * JS(Q) + HS(pS) * sp.diff(JS(Q), pS)))
    # the chain rule term is H J'(Q) Q'
    r1b = sp.simplify(sp.diff(JS(Q), pS) - sp.Subs(sp.diff(JS(qS), qS), qS, Q).doit() * sp.diff(Q, pS))
    Phi, DJ, DH = sp.symbols("Phi DJ DH", real=True)
    sgn = -1 if mut("late-sign") else 1
    ell_late = 2 * Phi + sgn * 2 * DJ * (HS(pS) - DH)
    r2 = sp.simplify(sp.diff(ell_late, pS) - 2 * DJ * sp.diff(HS(pS), pS))  # dl/dp = 2 H' J with J = DJ
    r3 = sp.simplify(ell_late.subs(HS(pS), DH) - 2 * Phi)  # l -> 2 Phi beyond supp H'
    # the curve at q >= sup supp J', Phi = 0, DH = 0: Z = exp(l) = exp(2 DJ H(p))
    r4 = sp.simplify(sp.exp(ell_late.subs({Phi: 0, DH: 0})) - sp.exp(2 * DJ * HS(pS)))
    ok = all(r == 0 for r in (r1, r1b, r2, r3, r4))
    check("S3", ok, f"d(H J(Q))/dp, chain rule, late-region l, its limit, Z on the late curve: residuals "
                    f"{[r1, r1b, r2, r3, r4]}")


# ---------------------------------------------------------------------------------------------
# N0-N3: numerical checks
# ---------------------------------------------------------------------------------------------
def N0():
    x = np.linspace(0.002, 0.998, 499)
    h = 1e-4
    fd = (-S1(x + 2 * h) + 8 * S1(x + h) - 8 * S1(x - h) + S1(x - 2 * h)) / (12 * h)
    err = np.max(np.abs(S2(x) - fd))
    sc = np.max(np.abs(S2(x)))
    check("N0", err <= TOL_D2, f"max |S'' - D4 S'| = {err:.3e} on (0, 1), max |S''| = {sc:.3e} (tolerance {TOL_D2:g})")


def area_rule(H, J, qfs, panels):
    """At each q_f of qfs: B_num = int (e^l - 1) dP/dp0 dp0, B_exact = int_{Q_START}^{q_f} (exp(2 DH J) - 1) dq,
    the scale int |e^l - 1| |dP/dp0| dp0 and min dP/dp0.  One flow for all q_f; p0 covers every geodesic with
    l != 0 at the largest q_f (left of it the geodesic is still at p < 0, right of it p0 > sup supp H')."""
    a, b = H.hull()
    lo, hi = Q_START - max(qfs) - 0.05, b + 0.05
    x, w = gl_nodes(lo, hi, panels)
    G = flow(H, J, x, qfs, var=True)
    k = 2 if mut("area-exp2") else 1
    out = []
    for i, qf in enumerate(qfs):
        l, P1 = G["l"][:, i], G["P1"][:, i]
        integrand = (np.exp(k * l) - 1) * P1
        jq, jw = gl_nodes(0.0, qf, max(8, int(8 * qf) + 8))  # J = 0 below q = 0
        Be = 0.0 if mut("area-noflux") else float(np.sum(jw * (np.exp(2 * H.total() * J(jq)) - 1)))
        out.append((float(np.sum(w * integrand)), Be, float(np.sum(w * np.abs(integrand))), float(P1.min())))
    return out


def _area_cases(name, H, J, qfs, pan):
    worst = worst_sp = 0.0
    r1, r2 = area_rule(H, J, qfs, pan), area_rule(H, J, qfs, 2 * pan)
    for qf, (Bn, Be, sc, m1), (Bn2, _, _, _) in zip(qfs, r1, r2):
        r = abs(Bn - Be) / max(1.0, sc)
        rs = abs(Bn - Bn2) / max(1.0, sc)
        worst, worst_sp = max(worst, r), max(worst_sp, rs)
        print(f"  {name:8s} q_f = {qf:4.1f}: B_num = {Bn:+.12e}  B_exact = {Be:+.12e}  rel diff {r:.2e}  "
              f"spread {rs:.2e}  scale {sc:.4e}  min dP/dp0 {m1:+.4f}", flush=True)
    return worst, worst_sp


def N1a():
    """Theorem E's data, Delta H Delta J = 9/4: the right side is nonzero."""
    worst, worst_sp = _area_cases("E", *data_E(), (0.5, 1.0, 2.0), 128)
    check("N1a", worst <= TOL_AREA and worst_sp <= TOL_AREA_SPREAD,
          f"area sum rule, Theorem E data: worst |B_num - B_exact| / max(1, scale) = {worst:.2e} (tolerance "
          f"{TOL_AREA:g}), worst panel spread {worst_sp:.2e} (tolerance {TOL_AREA_SPREAD:g})")


def N1b():
    """A bump H = S(p) - S(p - 1), J = S(q): Delta H = 0, the right side is 0; the geodesics focus."""
    worst, worst_sp = _area_cases("bump", *data_bump(), (0.5, 1.5, 3.0), 800)
    check("N1b", worst <= TOL_AREA and worst_sp <= TOL_AREA_SPREAD,
          f"area sum rule, bump data (focusing): worst |B_num - B_exact| / max(1, scale) = {worst:.2e} (tolerance "
          f"{TOL_AREA:g}), worst panel spread {worst_sp:.2e} (tolerance {TOL_AREA_SPREAD:g})")


def phi2_lin(Ht, Jt, s):
    """Leading order Phi/eps^2 = int Ht'(p) Jt(p + sqrt(2) s) dp, by quadrature on supp Ht' (no ODE)."""
    a, b = Ht.hull()
    x, w = gl_nodes(a, b, 256)
    sh = -1.0 if mut("lin-shift") else 1.0
    return np.array([np.sum(w * Ht.d(x) * Jt(x + sh * R2 * si)) for si in s])


def N2():
    Ht, Jt = data_live(1.0)
    sBR, sTL = (0.0 - Ht.hull()[1]) / R2, (Jt.hull()[1] - 0.0) / R2
    s = np.linspace(sBR, sTL, 61)
    ref = phi2_lin(Ht, Jt, s)
    errs = {}
    for eps in (0.005, 0.01):
        H, J = data_live(eps)
        ph = phi_of_s(H, J, s, atol_l=1e-18)[0]
        errs[eps] = np.max(np.abs(ph / eps ** 2 - ref)) / np.max(np.abs(ref))
        print(f"  eps = {eps}: max |Phi/eps^2 - Phi_2| / max |Phi_2| = {errs[eps]:.4e}  (max |Phi_2| = "
              f"{np.max(np.abs(ref)):.4e})", flush=True)
    sl = np.log2(errs[0.01] / errs[0.005])
    check("N2", errs[0.005] <= TOL_LIN and LIN_LO <= sl <= LIN_HI,
          f"relative error {errs[0.005]:.3e} at eps = 0.005 (tolerance {TOL_LIN:g}), log2 ratio {sl:.4f} "
          f"(window {LIN_LO} to {LIN_HI})")


def N3():
    """Theorem C on the live data: bottom-right corner (h1, j0) = (8, 0), pair (H', J), H' > 0 on (7, 8), J > 0 on
    (0, 1): Phi > 0, read by route (a).  Top-left corner (h0, j1) = (0, 7), pair (H, J'), H > 0 on (0, 1), J' > 0 on
    (6, 7): Phi - DH DJ < 0, read by route (b).  Premise: the geodesic piece with p < h1, q > j0 (resp. p > h0,
    q < j1) lies in the unit corner square.  Also: routes (a) and (b) agree on a profile of 151 values of s."""
    flip = -1.0 if mut("corner-flip") else 1.0
    ok = True
    worst_ab = 0.0
    for eps in N3_EPS:
        H, J = data_live(eps)
        h0, h1 = H.hull()
        j0, j1 = J.hull()
        sBR, sTL = (j0 - h1) / R2, (j1 - h0) / R2
        for corner, s, want, qprem in (("BR", sBR + np.array(N3_X) / R2, +1.0, j0 + 1.0),
                                       ("TL", sTL - np.array(N3_X) / R2, -1.0, j1)):
            pa, pb = phi_of_s(H, J, s, atol_l=1e-24, atol_p=1e-14)
            ph = pa if corner == "BR" else pb - H.total() * J.total()
            G = flow(H, J, p0_of_s(s), [qprem], atol_l=1e-24)
            pq = G["p"][:, 0]
            # BR: by q = j0 + 1 the geodesic is past p = h1;  TL: at q = j1 it is still below p = h0 + 1
            prem = pq >= h1 if corner == "BR" else pq <= h0 + 1.0
            sign_ok = np.sign(ph) == flip * want
            n_prem = int(np.sum(prem[:N3_MIN_PREMISE]))
            good = n_prem == N3_MIN_PREMISE and bool(np.all(sign_ok[prem])) and bool(np.all(ph[prem] != 0))
            ok &= good
            vals = ", ".join(f"{v:+.3e}{'' if pr else '*'}" for v, pr in zip(ph, prem))
            print(f"  eps = {eps:4.2f} {corner}: {'Phi' if corner == 'BR' else 'Phi - DH DJ'} at x = {N3_X}: "
                  f"{vals}  (* premise fails)  predicted sign {'+' if flip * want > 0 else '-'}: "
                  f"{'ok' if good else 'NO'}", flush=True)
        # profile over all s: both signs means Phi' takes both signs, so no global chart (Theorem A)
        sp_ = np.linspace(sBR, sTL, 151)
        pa, pb = phi_of_s(H, J, sp_, rtol=1e-13)
        d_ab = float(np.max(np.abs(pa - pb)) / np.max(np.abs(pa)))
        worst_ab = max(worst_ab, d_ab)
        print(f"  eps = {eps:4.2f} profile: max Phi = {pa.max():+.4e} at s = {sp_[pa.argmax()]:+.3f}, "
              f"min Phi = {pa.min():+.4e} at s = {sp_[pa.argmin()]:+.3f}; routes (a), (b) differ by "
              f"{d_ab:.2e} of max |Phi|", flush=True)
    ok &= worst_ab <= TOL_AB
    check("N3", ok, f"corner signs at eps = {N3_EPS}, distances {N3_X}: as predicted where the premise holds, "
                    f"premise at the {N3_MIN_PREMISE} smallest distances; routes (a), (b) agree to {worst_ab:.2e} "
                    f"(tolerance {TOL_AB:g})")


CHECKS = {"S1": S1check, "S2": S2check, "S3": S3check, "N0": N0, "N1a": N1a, "N1b": N1b, "N2": N2, "N3": N3}


def main():
    global MUT
    only, controls = None, True
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        elif a.startswith("--only="):
            only = a.split("=", 1)[1].split(",")
        elif a == "--no-controls":
            controls = False
        elif a == "--list":
            for k, (t, e, d) in MUTATIONS.items():
                print(f"{k:12s} {t}  fires {', '.join(e):6s} {d}")
            return 0
        else:
            print(f"unknown argument {a}")
            return 2
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    names = [k for k in CHECKS if only is None or k in only]
    if MUT is not None and only is None:
        names = [MUTATIONS[MUT][0]]
    t0 = time.time()
    for k in names:
        print(f"== {k} ==", flush=True)
        t1 = time.time()
        CHECKS[k]()
        print(f"   ({time.time() - t1:.1f} s)", flush=True)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"== {len(RESULTS) - len(bad)} of {len(RESULTS)} checks passed in {time.time() - t0:.0f} s ==", flush=True)
    rc = 1 if bad else 0
    if MUT is None and controls and only is None:
        fired = 0
        for name, (target, expect, desc) in MUTATIONS.items():
            out = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), f"--mutate={name}"],
                                 capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
            fl = [ln for ln in out.stdout.splitlines() if ln.startswith("[FAIL]")]
            hit = all(any(ln[7:].startswith(e) for ln in fl) for e in expect)
            tag = "FIRED" if out.returncode != 0 and hit else "SILENT"
            fired += tag == "FIRED"
            print(f"[{tag}] --mutate={name} ({target}): {desc}", flush=True)
            for ln in fl[:3]:
                print("         " + ln[:240])
        print(f"== controls: {fired} of {len(MUTATIONS)} fired ==")
        rc = rc or (0 if fired == len(MUTATIONS) else 1)
    return rc


if __name__ == "__main__":
    sys.exit(main())
