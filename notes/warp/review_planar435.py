#!/usr/bin/env python3
"""Independent review of #435 (planar_phi435.md): Lemma 3, Theorem C, Proposition H, Corollaries H1, H2. Issue #585.

Own code throughout. It does not import or read planar_phi435.py, planar_equal_limits.py or planar_closure.py.
From the notes it takes only the definitions: g2 = -2 exp(2 H(p) J(q)) dp dq, the unit normal geodesics of
S0 = {p + q = -2}, l = ln(w/sqrt2), w = 1/pdot, Phi = l(+inf)/2.

Checks (each can fail; each has a --mutate=NAME control, see MUTATIONS). Criteria were written before the first run
(raw README of I585-negative-mass-sprite1):
  geo      sympy: geodesic equations from the Euler-Lagrange equations of L = -e^{2 sigma} pdot qdot and, separately,
           from Christoffel symbols of the metric; they agree; the constraint is preserved; then
           dl/dp = 2 H' J and dq/dp = e^{2l - 2 sigma} from w = 1/pdot.            criterion: residuals exactly 0
  ham      sympy: reduced Hamiltonian with q as time from the geodesic Hamiltonian 1/2 g^{ab} pi_a pi_b = -1/2;
           Z = -sqrt2 pi_p = e^l gives dp/dq = e^{2 sigma - 2 l}, dZ/dq = 2 H' J e^{2 sigma - l}; h = -e^{2 sigma}/Z
           has dp/dq = dh/dZ, dZ/dq = -dh/dp.                                        criterion: residuals exactly 0
  parts    sympy: d[H J(Q)] = H' J dp + H J' dq (Lemma 3's step).                    criterion: residual exactly 0
  late     sympy: l = 2 Phi + 2 dJ (H(p) - dH) solves dl/dp = 2 dJ H', has the limit 2 Phi.   criterion: exactly 0
  flux     sympy: Z_q P_p0 - Z_p0 P_q = -d/dp0 h(P, Z, q) under Hamilton's equations, and
           d/dq[(Z-1) P_p0] = d/dp0[(Z-1) P_q] + that.                              criterion: residual exactly 0
  geo_num  numbers: the geodesic ODE of the metric in the affine time (own Christoffel code, state p q pdot qdot)
           against the l-form in p-time, in w_inf = sqrt2 e^{2 Phi}, on data of own choice. criterion: rel diff <= 1e-9
  lemma1   numbers: |2 l - 2 sigma| <= M along 200 geodesics at an amplitude with focusing.   criterion: holds
  loc      numbers: for random (p*, q*) near corner (h1, j0), Lemma 2's geodesic (brentq) and the localization
           bounds of Theorem C's proof (p_b > h1 - delta, q_e < j0 + delta, and the two Lemma-1 inequalities).
                                                                                    criterion: all hold
  focus    numbers: the data used for the area rule and the corners do focus (dP/dp0 < 0 somewhere).  criterion: min < 0
  corner   numbers: Theorem C on four own data sets (sets A-D), amplitudes 0.5 and 1.5 (focusing at 1.5): Phi = 0 for
           s <= s_BR, Phi = dH dJ for s >= s_TL, premises hold on the corner squares, the predicted sign of Phi (or
           Phi - dH dJ) at distance x = 0.3, 0.5, 0.8 from the corner, three routes for Phi (p-time with the
           integrand H' J, the same ODE with the second form of Lemma 3, q-time Hamiltonian form with the late
           formula), agreeing to 1e-6 relative.       criterion: all signs as predicted; |Phi| > 0; routes agree
  area     numbers: Proposition H on set D at amplitude 1.5 (focusing) at three q_f; B against the right side,
           the variational dP/dp0 against central differences.   criterion: |B - rhs| <= 1e-8 scale at both of two
           resolutions (sets N and G); variational vs difference <= 1e-6
  c2       numbers: Corollary C2's data, retyped with own steps: H = e[S(p) - S(p-1) - S(p-6) + S(p-7)],
           J = e[S(q) + S(q-6)], e = 0.5 and 1, also with a random correction of H supported in [5, 9] (10 bumps,
           |coefficient| <= 0.3 e): premises (i), (ii), (iii) hold and (iv) does not, and the signs at distance
           0.3, 0.5, 0.8: Phi > 0 near (8, 0), Phi < 0 near (0, 7).   criterion: as stated
  latenum  numbers: l(q, p0) = 2 Phi(s) + 2 dJ (H(P) - dH) at q_f = 1.05 >= j1 on set N (focusing), 25 geodesics,
           Phi from the p-time route.   criterion: residual <= 1e-7 and max |H(P) - dH| > 0.05 (not vacuous)
  h1h2     numbers: e^x - 1 >= x on the data; H2 on the data with dH = 0; a planted H with dH = 0, int(e^{2 dJ H} - 1)
           = 0 and dJ int H < 0 (the condition of H1 can hold when H2's hypothesis fails).  criterion: as stated
Usage: review_planar435.py [--mutate=NAME] [--only=a,b]. Exit 1 if a check fails.
"""
import sys
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
RT = float(OPTS.get("rtol", 1e-10))  # ODE relative tolerance
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

MUTATIONS = {
    "geo-metric": (["geo"], "metric exponent e^{sigma} in place of e^{2 sigma} (the claimed forms keep 2)"),
    "ham-claim": (["ham"], "the claimed Hamiltonian -e^{sigma}/Z in place of -e^{2 sigma}/Z"),
    "parts-sign": (["parts"], "d[H J(Q)] written as H' J dp - H J' dq"),
    "late-sign": (["late"], "l = 2 Phi - 2 dJ (H - dH)"),
    "flux-sign": (["flux"], "flux identity with +d/dp0 h"),
    "geo-num": (["geo_num"], "affine-time ODE with Gamma^p_pp = sigma_p in place of 2 sigma_p"),
    "lemma1-M": (["lemma1"], "M and the bound on l with the total variation of H replaced by 0"),
    "c2-flip": (["c2"], "the predicted signs reversed"),
    "latenum-sign": (["latenum"], "l = 2 Phi - 2 dJ (H(P) - dH)"),
    "loc-slope": (["loc"], "the Lemma 1 slope bound taken as 1 (straight lines)"),
    "focus-amp": (["focus"], "the amplitude divided by 20 (no focusing)"),
    "corner-flip": (["corner"], "the predicted signs reversed"),
    "corner-parts": (["corner"], "second form of Lemma 3 with +I in place of -I"),
    "area-exp2": (["area"], "integrand (e^{2 l} - 1) dP/dp0"),
    "area-var": (["area"], "variational equation for l without the factor 2 in the e^{-2 l} term"),
    "h2-ineq": (["h1h2"], "the inequality e^x - 1 >= 2 x in place of >= x"),
}
if MUT is not None and MUT not in MUTATIONS:
    sys.exit(f"unknown mutation {MUT}; known: {', '.join(MUTATIONS)}")

RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


# ---------------------------------------------------------------------------------------------------------------
# symbolic checks
# ---------------------------------------------------------------------------------------------------------------
def check_geo():
    c = 1 if MUT == "geo-metric" else 2  # metric exponent: g_pq = -e^{c sigma}
    p, q, pd, qd = sp.symbols("p q pd qd")
    Hf, Jf = sp.Function("H"), sp.Function("J")
    sig = Hf(p) * Jf(q)
    # route 1: Euler-Lagrange of L = -e^{c sigma} pd qd, with pdd, qdd unknowns
    pdd, qdd = sp.symbols("pdd qdd")

    def ddt(expr):  # total derivative along a curve with accelerations pdd, qdd
        return sp.diff(expr, p) * pd + sp.diff(expr, q) * qd + sp.diff(expr, pd) * pdd + sp.diff(expr, qd) * qdd

    L = -sp.exp(c * sig) * pd * qd
    el_p = ddt(sp.diff(L, pd)) - sp.diff(L, p)
    el_q = ddt(sp.diff(L, qd)) - sp.diff(L, q)
    sol = sp.solve([el_p, el_q], [pdd, qdd], dict=True)[0]
    # route 2: Christoffel symbols from the metric g_ab, coordinates (p, q)
    X = [p, q]
    g = sp.Matrix([[0, -sp.exp(c * sig)], [-sp.exp(c * sig), 0]])
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[cc]) + sp.diff(g[d, cc], X[b]) - sp.diff(g[b, cc], X[d])) for d in range(2)) / 2
             for cc in range(2)] for b in range(2)] for a in range(2)]
    v = [pd, qd]
    acc = [-sum(Gam[a][b][cc] * v[b] * v[cc] for b in range(2) for cc in range(2)) for a in range(2)]
    r_el = [sp.simplify(sol[pdd] - acc[0]), sp.simplify(sol[qdd] - acc[1])]
    # the Christoffel symbols read off: Gamma^p_pp = c sigma_p, Gamma^q_qq = c sigma_q, the rest 0
    r_gp = sp.simplify(Gam[0][0][0] - c * sp.diff(sig, p))
    r_gq = sp.simplify(Gam[1][1][1] - c * sp.diff(sig, q))
    r_rest = [sp.simplify(Gam[a][b][cc]) for a in range(2) for b in range(2) for cc in range(2)
              if (a, b, cc) not in ((0, 0, 0), (1, 1, 1))]
    # constraint 2 e^{c sigma} pd qd = 1 is preserved: derivative of e^{c sigma} pd qd along the flow
    cons = ddt(sp.exp(c * sig) * pd * qd)
    r_con = sp.simplify(cons.subs({pdd: acc[0], qdd: acc[1]}))
    # forms of the claim: w = 1/pd, l = ln(w / sqrt2); constraint gives qd = e^{-c sigma} /(2 pd)
    ell_p = (-acc[0] / pd**2) / (1 / pd) / pd  # d l / d p = (wdot / w) / pd, wdot = -pdd / pd^2
    r_l = sp.simplify(ell_p - 2 * sp.diff(sig, p))
    w = 1 / pd
    dq_dp = (sp.exp(-c * sig) / (2 * pd)) / pd
    ell = sp.log(w / sp.sqrt(2))
    r_q = sp.simplify(dq_dp - sp.exp(2 * ell - 2 * sig))
    ok = all(x == 0 for x in r_el + [r_gp, r_gq, r_con, r_l, r_q] + r_rest)
    check("geo", ok, f"EL = Christoffel geodesics: {r_el}; Gamma^p_pp - c sigma_p = {r_gp}; Gamma^q_qq - c sigma_q = {r_gq}; "
                     f"other Gamma = 0: {all(x == 0 for x in r_rest)}; constraint derivative {r_con}; "
                     f"dl/dp - 2 H' J = {r_l}; dq/dp - e^(2l - 2 sigma) = {r_q}")


def check_ham():
    c = 2
    p, q, pip, piq = sp.symbols("p q pip piq")
    Hf, Jf = sp.Function("H"), sp.Function("J")
    sig = Hf(p) * Jf(q)
    ginv_pq = -sp.exp(-c * sig)
    Hm = ginv_pq * pip * piq  # 1/2 g^{ab} pi_a pi_b, g^{pq} = g^{qp}
    pd, qd = sp.diff(Hm, pip), sp.diff(Hm, piq)  # d/dtau
    pipd = -sp.diff(Hm, p)
    # constraint H = -1/2 solved for piq; q as time
    piq_c = sp.solve(sp.Eq(Hm, -sp.Rational(1, 2)), piq)[0]
    dp_dq = sp.simplify((pd / qd).subs(piq, piq_c))
    dpip_dq = sp.simplify((pipd / qd).subs(piq, piq_c))
    Z = sp.symbols("Z", positive=True)
    sub = {pip: -Z / sp.sqrt(2)}
    dp_dq_Z = sp.simplify(dp_dq.subs(sub))
    dZ_dq = sp.simplify(-sp.sqrt(2) * dpip_dq.subs(sub))
    ell = sp.log(Z)
    claim_p = sp.exp(2 * sig - 2 * ell)
    claim_Z = 2 * sp.diff(sig, p) * sp.exp(2 * sig - ell)
    r1 = sp.simplify(dp_dq_Z - claim_p)
    r2 = sp.simplify(dZ_dq - claim_Z)
    # the claimed canonical Hamiltonian in (p, Z)
    h = -sp.exp((1 if MUT == "ham-claim" else 2) * sig) / Z
    r3 = sp.simplify(sp.diff(h, Z) - claim_p)
    r4 = sp.simplify(-sp.diff(h, p) - claim_Z)
    # the reduced Hamiltonian in (p, pip): h_red = -piq, and h = -sqrt2 h_red on Z = -sqrt2 pip
    h_red = -piq_c
    r5 = sp.simplify(sp.diff(h_red, pip) - dp_dq)
    r6 = sp.simplify(-sp.diff(h_red, p) - dpip_dq)
    r7 = sp.simplify((h - (-sp.sqrt(2) * h_red.subs(pip, -Z / sp.sqrt(2)))))
    ok = all(x == 0 for x in (r1, r2, r3, r4, r5, r6, r7))
    check("ham", ok, f"dp/dq - e^(2 sigma - 2 l) = {r1}; dZ/dq - 2 H' J e^(2 sigma - l) = {r2}; dh/dZ - dp/dq = {r3}; "
                     f"-dh/dp - dZ/dq = {r4}; h_red = -pi_q canonical in (p, pi_p): {r5}, {r6}; h = -sqrt2 h_red: {r7}")


def check_parts():
    p = sp.symbols("p")
    Hf, Jf, Qf = sp.Function("H"), sp.Function("J"), sp.Function("Q")
    F = Hf(p) * Jf(Qf(p))
    sgn = -1 if MUT == "parts-sign" else 1
    rhs = sp.diff(Hf(p), p) * Jf(Qf(p)) + sgn * Hf(p) * sp.diff(Jf(Qf(p)), p)  # H' J dp + H J' dq, dq = Q' dp
    r = sp.simplify(sp.diff(F, p) - rhs)
    check("parts", r == 0, f"d[H J(Q(p))]/dp - (H' J + H J'(Q) Q') = {r}")


def check_late():
    p, dJ, dH, Phi = sp.symbols("p dJ dH Phi")
    Hf = sp.Function("H")
    s = -1 if MUT == "late-sign" else 1
    ell = 2 * Phi + s * 2 * dJ * (Hf(p) - dH)
    r1 = sp.simplify(sp.diff(ell, p) - 2 * dJ * sp.diff(Hf(p), p))
    lim = sp.simplify(ell.subs(Hf(p), dH) - 2 * Phi)
    check("late", r1 == 0 and lim == 0, f"dl/dp - 2 dJ H' = {r1}; limit H -> dH minus 2 Phi = {lim}")


def check_flux():
    q, p0 = sp.symbols("q p0")
    Hf, Jf = sp.Function("H"), sp.Function("J")
    P, Zf = sp.Function("P")(q, p0), sp.Function("Z")(q, p0)
    Zs = sp.symbols("Zs")
    ps = sp.symbols("ps")
    h = -sp.exp(2 * Hf(ps) * Jf(q)) / Zs
    hP = h.subs({ps: P, Zs: Zf})
    h_p = sp.diff(h, ps).subs({ps: P, Zs: Zf})
    h_Z = sp.diff(h, Zs).subs({ps: P, Zs: Zf})
    # Hamilton's equations: P_q = h_Z, Z_q = -h_p
    Pq, Zq = h_Z, -h_p
    flux = Zq * sp.diff(P, p0) - sp.diff(Zf, p0) * Pq
    s = 1 if MUT == "flux-sign" else -1
    # total derivative of h(P, Z, q) in p0 (q fixed)
    dh = sp.diff(h, ps).subs({ps: P, Zs: Zf}) * sp.diff(P, p0) + sp.diff(h, Zs).subs({ps: P, Zs: Zf}) * sp.diff(Zf, p0)
    r1 = sp.simplify(flux - s * dh)
    # the by-parts rearrangement, with generic P, Z (no Hamilton equations)
    lhs = sp.diff((Zf - 1) * sp.diff(P, p0), q)
    rhs = sp.diff((Zf - 1) * sp.diff(P, q), p0) + (sp.diff(Zf, q) * sp.diff(P, p0) - sp.diff(Zf, p0) * sp.diff(P, q))
    r2 = sp.simplify(lhs - rhs)
    check("flux", r1 == 0 and r2 == 0, f"Z_q P_p0 - Z_p0 P_q + d/dp0 h = {r1}; by-parts rearrangement residual {r2}")


# ---------------------------------------------------------------------------------------------------------------
# data: smooth steps and profiles (own choice of data; steps S = f(x)/(f(x) + f(1 - x)), f = exp(-1/x))
# ---------------------------------------------------------------------------------------------------------------
_x = sp.symbols("x")
_f = lambda t: sp.exp(-1 / t)
_S = _f(_x) / (_f(_x) + _f(1 - _x))
_S_f, _S1_f, _S2_f = (sp.lambdify(_x, e, "numpy") for e in (_S, sp.diff(_S, _x), sp.diff(_S, _x, 2)))
_LO, _HI = 1e-3, 1 - 1e-3  # outside (_LO, _HI) the step differs from 0 or 1 by less than e^-1000


def _eval(fn, z, lo_val, hi_val):
    z = np.asarray(z, float)
    zc = np.clip(z, _LO, _HI)
    with np.errstate(all="ignore"):
        v = fn(zc)
    return np.where(z <= _LO, lo_val, np.where(z >= _HI, hi_val, v))


def step0(z):
    return _eval(_S_f, z, 0.0, 1.0)


def step1(z):
    return _eval(_S1_f, z, 0.0, 0.0)


def step2(z):
    return _eval(_S2_f, z, 0.0, 0.0)


class Prof:
    """sum_i c_i S((x - a_i)/w_i)"""

    def __init__(self, terms):
        self.t = terms
        self.lo = min(a for _, a, _ in terms)
        self.hi = max(a + w for _, a, w in terms)
        self.D = sum(c for c, _, _ in terms)

    def v(self, x):
        return sum(c * step0((x - a) / w) for c, a, w in self.t)

    def d1(self, x):
        return sum(c / w * step1((x - a) / w) for c, a, w in self.t)

    def d2(self, x):
        return sum(c / w**2 * step2((x - a) / w) for c, a, w in self.t)

    def tv(self):  # total variation of the profile
        g = np.linspace(self.lo, self.hi, 40001)
        return np.trapezoid(np.abs(self.d1(g)), g)

    def sup(self):
        g = np.linspace(self.lo - 0.1, self.hi + 0.1, 40001)
        return np.max(np.abs(self.v(g)))


def dataset(name, amp):
    """name -> (H, J). All have H, J = 0 on (-inf, 0]."""
    a = amp
    if name == "A":  # dH != 0, dJ = 0; J changes sign
        return Prof([(a, 0.0, 1.3)]), Prof([(a, 0.4, 1.0), (-2 * a, 1.9, 1.0), (a, 3.4, 1.0)])
    if name == "B":  # dH = 0, dJ != 0
        return Prof([(a, 0.0, 1.0), (-2 * a, 1.2, 1.0), (a, 2.4, 1.0)]), Prof([(a, 0.0, 1.0)])
    if name == "C":  # dH = dJ = 0: all four variants apply
        return (Prof([(a, 0.0, 1.0), (-2 * a, 1.2, 1.0), (a, 2.4, 1.0)]),
                Prof([(a, 0.4, 1.0), (-2 * a, 1.9, 1.0), (a, 3.4, 1.0)]))
    if name == "D":  # dH != 0, dJ != 0
        return Prof([(a, 0.0, 1.3)]), Prof([(a, 0.4, 1.0), (-0.5 * a, 1.9, 1.0)])
    if name == "E":  # dH = 0 with int H > 0 (only H is used)
        return Prof([(a, 0.0, 1.0), (-a, 1.5, 1.0)]), Prof([(a, 0.0, 1.0)])
    if name == "G":  # dH = 0, dJ = -a, focusing: right side of the area rule is 0
        return Prof([(a, 0.0, 1.0), (-a, 1.2, 1.0)]), Prof([(-a, 0.0, 1.0)])
    if name == "N":  # dH = a, dJ = -a, K <= 0 everywhere: geodesics focus
        return Prof([(a, 0.0, 1.0)]), Prof([(-a, 0.0, 1.0)])
    raise KeyError(name)


# ---------------------------------------------------------------------------------------------------------------
# numerical geodesics
# ---------------------------------------------------------------------------------------------------------------
def solve_ptime(Hp, Jp, svals, p_end=None, dense=None):
    """p-time: y = (q, l, I) per geodesic. dq = e^{2l - 2 sigma}, dl = 2 H' J, dI = H J' dq. Returns arrays at p_end."""
    svals = np.atleast_1d(np.asarray(svals, float))
    n = len(svals)
    p_i = Hp.lo - 0.5
    p_end = Hp.hi + 0.5 if p_end is None else p_end

    def rhs(p, y):
        qq, ll = y[:n], y[n:2 * n]
        Hv, H1 = Hp.v(p), Hp.d1(p)
        Jv, J1 = Jp.v(qq), Jp.d1(qq)
        dq = np.exp(2 * ll - 2 * Hv * Jv)
        return np.concatenate([dq, 2 * H1 * Jv, Hv * J1 * dq])

    y0 = np.concatenate([p_i + np.sqrt(2) * svals, np.zeros(n), np.zeros(n)])
    atol = np.concatenate([np.full(n, 1e-13), np.full(2 * n, 1e-24)])
    sol = solve_ivp(rhs, (p_i, p_end), y0, method="DOP853", rtol=RT, atol=atol, t_eval=dense)
    assert sol.success
    return sol


def phi_routes(Hp, Jp, svals):
    """Phi of each geodesic by three routes."""
    svals = np.atleast_1d(np.asarray(svals, float))
    n = len(svals)
    dHdJ = Hp.D * Jp.D
    sol = solve_ptime(Hp, Jp, svals)
    l_end, I_end = sol.y[n:2 * n, -1], sol.y[2 * n:, -1]
    phi1 = l_end / 2
    sgn = +1 if MUT == "corner-parts" else -1  # Phi = H(p_end) J(q_end) - int H J' dq
    # H(p_end) = dH; the rest of the curve is the late part: Phi = dH J(q_end) - I (the parts identity up to p_end)
    phi2 = Hp.D * Jp.v(sol.y[:n, -1]) + sgn * I_end
    # route 3: q-time Hamiltonian form, state (p, Y = Z - 1), then the late formula l/2 + dJ (dH - H(P))
    q_i = Jp.lo - 0.5
    q_end = Jp.hi + 0.5

    def rhs(qt, y):
        pp, Y = y[:n], y[n:]
        Z = 1 + Y
        e2 = np.exp(2 * Hp.v(pp) * Jp.v(qt))
        return np.concatenate([e2 / Z**2, 2 * Hp.d1(pp) * Jp.v(qt) * e2 / Z])

    y0 = np.concatenate([q_i - np.sqrt(2) * svals, np.zeros(n)])
    atol = np.concatenate([np.full(n, 1e-13), np.full(n, 1e-24)])
    s3 = solve_ivp(rhs, (q_i, q_end), y0, method="DOP853", rtol=RT, atol=atol)
    assert s3.success
    P_end, Y_end = s3.y[:n, -1], s3.y[n:, -1]
    phi3 = 0.5 * np.log1p(Y_end) + Jp.D * (Hp.D - Hp.v(P_end))
    return phi1, phi2, phi3


# ---------------------------------------------------------------------------------------------------------------
def check_geo_num():
    """Affine-time geodesic of the metric (own Christoffel code, 4 states) against the l-form."""
    Hp, Jp = dataset("D", 0.6)
    k = 1.0 if MUT == "geo-num" else 2.0  # Gamma^p_pp = k sigma_p; the true value is 2 sigma_p
    svals = np.array([-3.1, -1.7, -0.4, 0.9, 2.3, 3.6])
    n = len(svals)

    def rhs(t, y):
        pp, qq, pd, qd = y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:]
        sp_ = Hp.d1(pp) * Jp.v(qq)  # sigma_p
        sq_ = Hp.v(pp) * Jp.d1(qq)  # sigma_q
        return np.concatenate([pd, qd, -k * sp_ * pd**2, -2 * sq_ * qd**2])

    # start on S0: p = -1 - s/sqrt2, q = -1 + s/sqrt2, pdot = qdot = 1/sqrt2, at tau = 0; integrate to tau = +T
    y0 = np.concatenate([-1 - svals / np.sqrt(2), -1 + svals / np.sqrt(2), np.full(n, 1 / np.sqrt(2)), np.full(n, 1 / np.sqrt(2))])
    sol = solve_ivp(rhs, (0, 30.0), y0, method="DOP853", rtol=1e-13, atol=1e-14)
    pp, qq, pd, qd = sol.y[:n, -1], sol.y[n:2 * n, -1], sol.y[2 * n:3 * n, -1], sol.y[3 * n:, -1]
    cons = np.max(np.abs(2 * np.exp(2 * Hp.v(pp) * Jp.v(qq)) * pd * qd - 1))
    phi1, _, _ = phi_routes(Hp, Jp, svals)
    # after both left the supports: w_inf = 1/pdot = sqrt2 e^{2 Phi}
    out = (pp > Hp.hi) & (qq > Jp.hi)
    w_inf = 1 / pd
    err = np.max(np.abs(w_inf - np.sqrt(2) * np.exp(2 * phi1)) / w_inf)
    ok = bool(out.all()) and err <= 1e-9 and cons <= 1e-9
    check("geo_num", ok, f"affine-time ODE (state p q pdot qdot) at tau = 30: all left the lump {bool(out.all())}; "
                         f"max |2 e^(2 sigma) pdot qdot - 1| = {cons:.1e}; max rel |1/pdot - sqrt2 e^(2 Phi)| = {err:.2e} (<= 1e-9); "
                         f"Phi = {np.array2string(phi1, precision=4)}")


def check_lemma1():
    ok, txt = True, []
    for name, amp in (("A", 1.5), ("N", 0.8)):
        Hp, Jp = dataset(name, amp)
        tvH = 0.0 if MUT == "lemma1-M" else Hp.tv()
        ell_bound = 2 * Jp.sup() * tvH
        M = 2 * Hp.sup() * Jp.sup() + 4 * Jp.sup() * tvH
        svals = np.linspace(-6, 5, 200)
        pg = np.linspace(Hp.lo - 0.5, Hp.hi + 0.5, 2000)
        sol = solve_ptime(Hp, Jp, svals, dense=pg)
        n = len(svals)
        qq, ll = sol.y[:n], sol.y[n:2 * n]
        sig = Hp.v(pg)[None, :] * Jp.v(qq)
        ex = np.max(np.abs(2 * ll - 2 * sig))
        lmax = np.max(np.abs(ll))
        ok &= bool(ex <= M and lmax <= ell_bound)
        txt.append(f"set {name} amplitude {amp}: max |2 l - 2 sigma| = {ex:.4f} <= M = {M:.4f}; max |l| = {lmax:.4f} <= 2 sup|J| TV(H) = {ell_bound:.4f}")
    check("lemma1", ok, "200 geodesics each; " + "; ".join(txt))


def Qs_at(Hp, Jp, s, pstar):
    sol = solve_ptime(Hp, Jp, [s], p_end=pstar)
    return sol.y[0, -1]


def check_loc():
    rng = np.random.default_rng(585)
    ok_all, worst, count = True, [], 0
    for name, amp in (("A", 1.5), ("N", 0.8)):
        Hp, Jp = dataset(name, amp)
        # sup |2 l - 2 sigma| over the data, via the same bound M as the note's Lemma 1 (it is the thing under test)
        M = 2 * Hp.sup() * Jp.sup() + 4 * Jp.sup() * Hp.tv()
        em = 1.0 if MUT == "loc-slope" else np.exp(M)
        h1, j0 = Hp.hi, Jp.lo
        delta_p = 0.15
        for _ in range(4):
            ps = h1 - rng.uniform(0.02, delta_p)
            qs = j0 + rng.uniform(0.02, delta_p)
            g = lambda s: Qs_at(Hp, Jp, s, ps) - qs
            s0 = (qs - ps) / np.sqrt(2)
            root = brentq(g, s0 - 8, s0 + 8, xtol=1e-14)  # Lemma 2: a sign change exists
            sol = solve_ptime(Hp, Jp, [root], p_end=h1)
            q_e = sol.y[0, -1]  # q where the geodesic crosses p = h1
            p_b = j0 - np.sqrt(2) * root  # crosses q = j0 on the straight part
            c1 = (ps - p_b) <= (qs - j0) * em * (1 + 1e-9) and p_b < ps
            c2 = (q_e - qs) <= (h1 - ps) * em * (1 + 1e-9) and q_e > qs
            delta = (delta_p + delta_p * em)  # delta = delta' (1 + e^M)
            c3 = p_b > h1 - delta and q_e < j0 + delta
            ok_all &= bool(c1 and c2 and c3)
            count += 1
            worst.append(((ps - p_b) / max((qs - j0), 1e-300), (q_e - qs) / max((h1 - ps), 1e-300)))
    wr = np.max(np.array(worst), axis=0)
    check("loc", ok_all, f"{count} random points near (h1, j0), sets A (1.5) and N (0.8): Lemma 2 root found by brentq, "
                         f"(p* - p_b)/(q* - j0) <= e^M and (q_e - q*)/(h1 - p*) <= e^M and p_b > h1 - delta, q_e < j0 + delta; "
                         f"max ratios {wr[0]:.3f}, {wr[1]:.3f} against e^M = {np.exp(M):.1f} (mutation uses 1)")


def p0_min_dP(Hp, Jp, qf, q0=-0.3):
    """min over p0 of dP/dp0 at time qf, by the variational equations on a grid."""
    p0 = np.linspace(Hp.lo - 3.0 * (qf - q0) * 0 - 1.0, Hp.hi, 3001)
    n = len(p0)

    def rhs(qt, y):
        P, l, dP, dl = y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:]
        return var_rhs(Hp, Jp, qt, P, l, dP, dl)

    y0 = np.concatenate([p0, np.zeros(n), np.ones(n), np.zeros(n)])
    sol = solve_ivp(rhs, (q0, qf), y0, method="DOP853", rtol=RT, atol=1e-12)
    return np.min(sol.y[2 * n:3 * n, -1]), p0[np.argmin(sol.y[2 * n:3 * n, -1])]


def var_rhs(Hp, Jp, qt, P, l, dP, dl):
    Jq = Jp.v(qt)
    H0, H1, H2 = Hp.v(P), Hp.d1(P), Hp.d2(P)
    e = np.exp(2 * H0 * Jq - 2 * l)
    fac = 1.0 if MUT == "area-var" else 2.0
    inner = 2 * H1 * Jq * dP - fac * dl
    return np.concatenate([e, 2 * H1 * Jq * e, e * inner, 2 * Jq * e * (H2 * dP + H1 * inner)])


def check_focus():
    amp = 0.8 / (20 if MUT == "focus-amp" else 1)
    res = []
    for name in ("N",):
        Hp, Jp = dataset(name, amp)
        m = min(p0_min_dP(Hp, Jp, qf)[0] for qf in (1.0, 1.5, 2.5, 4.0))
        res.append((name, m))
    ok = all(m < 0 for _, m in res)
    check("focus", ok, f"amplitude {amp}: min over p0 and q_f in (1, 1.5, 2.5, 4) of dP/dp0: " + ", ".join(f"set {n}: {m:.3f}" for n, m in res))


# ---------------------------------------------------------------------------------------------------------------
def predicted(name, Hp, Jp):
    """Return a list of (label, corner, variant, premise-test, sign of (Phi or Phi - dH dJ))."""
    out = []
    h0, h1, j0, j1 = Hp.lo, Hp.hi, Jp.lo, Jp.hi
    dHdJ = Hp.D * Jp.D
    d = 0.9
    gp = lambda a, b: np.linspace(a, b, 201)[1:-1]

    def one_sign(f, a, b):
        v = f(gp(a, b))
        tol = 1e-12 * np.max(np.abs(v))  # the step's derivative has rounding noise where it is ~0
        return (np.all(v >= -tol) or np.all(v <= tol)), (1 if np.sum(v) > 0 else -1)

    # (i): H' on (h1 - d, h1), J on (j0, j0 + d); sign H'J
    a, sa = one_sign(Hp.d1, h1 - d, h1)
    b, sb = one_sign(Jp.v, j0, j0 + d)
    if a and b:
        out.append(("(i)  H',J at (h1,j0)", "BR", sa * sb))
    # (ii): needs dH = 0: H on (h1 - d, h1), J' on (j0, j0 + d); sign -H J'
    if abs(Hp.D) < 1e-14:
        a, sa = one_sign(Hp.v, h1 - d, h1)
        b, sb = one_sign(Jp.d1, j0, j0 + d)
        if a and b:
            out.append(("(ii) H,J' at (h1,j0)", "BR", -sa * sb))
    # (iii): H on (h0, h0 + d), J' on (j1 - d, j1); sign of Phi - dHdJ is -H J'
    a, sa = one_sign(Hp.v, h0, h0 + d)
    b, sb = one_sign(Jp.d1, j1 - d, j1)
    if a and b:
        out.append(("(iii) H,J' at (h0,j1)", "TL", -sa * sb))
    # (iv): needs dJ = 0: H' on (h0, h0 + d), J on (j1 - d, j1); sign H'J
    if abs(Jp.D) < 1e-14:
        a, sa = one_sign(Hp.d1, h0, h0 + d)
        b, sb = one_sign(Jp.v, j1 - d, j1)
        if a and b:
            out.append(("(iv) H',J at (h0,j1)", "TL", sa * sb))
    return out


EXPECT = {"A": ["(i)", "(iii)", "(iv)"], "B": ["(i)", "(ii)", "(iii)"], "C": ["(i)", "(ii)", "(iii)", "(iv)"], "D": ["(i)", "(iii)"], "N": ["(i)", "(iii)"]}


def check_corner():
    ok_all = True
    lines = []
    xs = (0.3, 0.5, 0.8)
    for name, amp in [(n_, a_) for a_ in (0.5, 1.5) for n_ in "ABCD"] + [("N", 0.4), ("N", 0.8)]:
        if True:
            Hp, Jp = dataset(name, amp)
            h0, h1, j0, j1 = Hp.lo, Hp.hi, Jp.lo, Jp.hi
            s_BR, s_TL = (j0 - h1) / np.sqrt(2), (j1 - h0) / np.sqrt(2)
            dHdJ = Hp.D * Jp.D
            pr = predicted(name, Hp, Jp)
            labels = [p_[0].split()[0] for p_ in pr]
            prem_ok = labels == EXPECT[name]
            # exact values outside the corner window
            far_lo = np.array([s_BR - 0.4, s_BR - 1.5, s_BR])
            far_hi = np.array([s_TL, s_TL + 0.4, s_TL + 1.5])
            f1, f2, f3 = phi_routes(Hp, Jp, far_lo)
            g1, g2, g3 = phi_routes(Hp, Jp, far_hi)
            ex_br1 = np.max(np.abs(f1))  # Phi = 0 for s <= s_BR; route 1 is exactly 0, routes 2 and 3 carry the ODE error
            ex_br = max(ex_br1, np.max(np.abs(f2)), np.max(np.abs(f3)))
            ex_tl = max(np.max(np.abs(g1 - dHdJ)), np.max(np.abs(g2 - dHdJ)), np.max(np.abs(g3 - dHdJ)))
            exact = max(ex_br, ex_tl)
            exact_ok = ex_br1 <= 1e-20 and max(ex_br, ex_tl) <= 10 * RT * (1 + abs(dHdJ))
            # near the corners
            sv_br = s_BR + np.array(xs) / np.sqrt(2)
            sv_tl = s_TL - np.array(xs) / np.sqrt(2)
            r_br = phi_routes(Hp, Jp, sv_br)
            r_tl = phi_routes(Hp, Jp, sv_tl)
            sg_ok, rt_ok = True, True
            sg_txt = []
            for label, corner, sgn in pr:
                if MUT == "corner-flip":
                    sgn = -sgn
                rr = r_br if corner == "BR" else r_tl
                off = 0.0 if corner == "BR" else dHdJ
                val = rr[0] - off
                sgn_ok = bool(np.all(np.sign(val) == sgn) and np.all(val != 0))
                sg_ok &= sgn_ok
                sg_txt.append(f"{label.split()[0]} {'+' if sgn > 0 else '-'}:{'ok' if sgn_ok else 'WRONG'}")
            floor = 10 * RT * (1 + abs(dHdJ))  # Phi - dH dJ is a difference of numbers of size |dH dJ|: ODE error floor
            d12 = d13 = 0.0
            for rr, off in ((r_br, 0.0), (r_tl, dHdJ)):
                val = rr[0] - off
                tol = np.maximum(1e-6 * np.abs(val), floor)
                d12 = max(d12, np.max(np.abs(rr[0] - rr[1]) / tol))
                d13 = max(d13, np.max(np.abs(rr[0] - rr[2]) / tol))
                rt_ok &= bool(d12 <= 1 and d13 <= 1 and np.all(np.abs(val) > 100 * floor))
            mags = (np.abs(r_br[0]).min(), np.abs(r_tl[0] - dHdJ).min())
            ok = prem_ok and exact_ok and sg_ok and rt_ok
            ok_all &= ok
            lines.append(f"  amp {amp} set {name} (dH={Hp.D:+.2f}, dJ={Jp.D:+.2f}): premises {labels} {'as listed' if prem_ok else 'DIFFER from ' + str(EXPECT[name])}; "
                         f"outside window max |Phi - exact| = {exact:.1e} (s <= s_BR side {ex_br:.0e}, s >= s_TL side {ex_tl:.1e}); signs {', '.join(sg_txt)}; "
                         f"routes agree within max(1e-6 |val|, {floor:.0e}) and |val| > 100 floor: {rt_ok} (max diff/tol {max(d12, d13):.2f}); smallest |Phi - exact| at x=0.8..0.3: {mags[0]:.2e}, {mags[1]:.2e}")
    print("\n".join(lines))
    check("corner", ok_all, f"Theorem C on sets A-D, N at amplitudes 0.5 and 1.5, x = {xs}")


# ---------------------------------------------------------------------------------------------------------------
def gl_nodes(a, b, panels, order=10):
    xg, wg = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(a, b, panels + 1)
    mid, half = (edges[1:] + edges[:-1]) / 2, (edges[1:] - edges[:-1]) / 2
    x = (mid[:, None] + half[:, None] * xg[None, :]).ravel()
    w = (half[:, None] * wg[None, :]).ravel()
    return x, w


def area_B(Hp, Jp, qf, panels, q0=-0.3):
    # lower end of p0: a geodesic that is still left of h0 at q_f carries nothing
    L = max(1.0, qf - q0)
    while True:
        lo = Hp.lo - L
        sol = solve_ivp(lambda qt, y: var_rhs(Hp, Jp, qt, y[0:1], y[1:2], y[2:3], y[3:4]), (q0, qf), np.array([lo, 0, 1, 0.0]),
                        method="DOP853", rtol=RT, atol=1e-14)
        if sol.y[0, -1] < Hp.lo - 1e-9:
            break
        L *= 2
    x, w = gl_nodes(lo, Hp.hi, panels)
    n = len(x)

    def rhs(qt, y):
        return var_rhs(Hp, Jp, qt, y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:])

    y0 = np.concatenate([x, np.zeros(n), np.ones(n), np.zeros(n)])
    sol = solve_ivp(rhs, (q0, qf), y0, method="DOP853", rtol=RT, atol=1e-13)
    P, l, dP = sol.y[:n, -1], sol.y[n:2 * n, -1], sol.y[2 * n:3 * n, -1]
    fac = 2 if MUT == "area-exp2" else 1
    integrand = (np.exp(fac * l) - 1) * dP
    return np.sum(w * integrand), np.sum(w * np.abs(integrand)), np.min(dP), lo


def check_area():
    q0 = -0.3
    ok_all = True
    # variational vs central difference at a few nodes (set N)
    Hp, Jp = dataset("N", 0.8)
    p0 = np.array([-0.4, 0.3, 0.6, 0.9, 1.5])

    def run(pv, qf=3.0):
        nn = len(pv)
        s = solve_ivp(lambda qt, y: var_rhs(Hp, Jp, qt, y[:nn], y[nn:2 * nn], y[2 * nn:3 * nn], y[3 * nn:]), (q0, qf),
                      np.concatenate([pv, np.zeros(nn), np.ones(nn), np.zeros(nn)]), method="DOP853", rtol=1e-13, atol=1e-14)
        return s.y[:nn, -1], s.y[2 * nn:3 * nn, -1]

    hh = 1e-5
    dPv = run(p0)[1]
    vdiff = np.max(np.abs((run(p0 + hh)[0] - run(p0 - hh)[0]) / (2 * hh) - dPv) / np.maximum(np.abs(dPv), 1))
    ok_all &= bool(vdiff <= 1e-6)
    txt = [f"variational dP/dp0 against a central difference (h = 1e-5): max rel {vdiff:.1e} (<= 1e-6)"]
    for name, amp, qfs in (("N", 0.8, (0.7, 1.5, 2.5)), ("G", 1.0, (1.5, 3.0))):
        Hp, Jp = dataset(name, amp)
        for qf in qfs:
            rhs_val = quad(lambda t: np.exp(2 * Hp.D * float(Jp.v(t))) - 1, q0, qf, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
            B1, S1, m1, lo = area_B(Hp, Jp, qf, 300)
            B2, S2, m2, _ = area_B(Hp, Jp, qf, 500)
            e1, e2 = abs(B1 - rhs_val) / S1, abs(B2 - rhs_val) / S2
            ok_all &= bool(e1 <= 1e-8 and e2 <= 1e-8)
            txt.append(f"set {name} (dH = {Hp.D:+.1f}, dJ = {Jp.D:+.1f}, amplitude {amp}) q_f = {qf}: rhs = {rhs_val:+.10f}; B(300 panels) = {B1:+.10f}, B(500) = {B2:+.10f}; "
                       f"|B - rhs|/scale = {e1:.1e}, {e2:.1e} (scale {S1:.2f}); min dP/dp0 on the nodes {m2:.2f}; p0 from {lo:.2f}")
    check("area", ok_all, "Proposition H on set N (dH != 0: right side nonzero) and set G (dH = 0: right side 0), both focusing\n    " + "\n    ".join(txt))


# ---------------------------------------------------------------------------------------------------------------
def check_c2():
    rng = np.random.default_rng(435)
    ok_all, lines = True, []
    xs = np.array([0.3, 0.5, 0.8])
    for eps in (0.5, 1.0):
        for corrected in (False, True):
            Hterms = [(eps, 0.0, 1.0), (-eps, 1.0, 1.0), (-eps, 6.0, 1.0), (eps, 7.0, 1.0)]
            if corrected:
                for a0 in 5.0 + 0.4 * np.arange(10):
                    c = rng.uniform(-0.3, 0.3) * eps
                    Hterms += [(c, a0, 0.2), (-c, a0 + 0.2, 0.2)]
            Hp = Prof(Hterms)
            Jp = Prof([(eps, 0.0, 1.0), (eps, 6.0, 1.0)])
            pr = predicted("L", Hp, Jp)
            labels = [p_[0].split()[0] for p_ in pr]
            prem_ok = labels == ["(i)", "(ii)", "(iii)"] and abs(Hp.D) < 1e-14 and abs(Jp.D - 2 * eps) < 1e-14 \
                and abs(Hp.lo) < 1e-14 and abs(Hp.hi - (9.0 if corrected else 8.0)) < 1e-14 and abs(Jp.hi - 7.0) < 1e-14
            # (i), (ii) at (h1, j0) are about the unmodified-corner pair only when h1 = 8: with the correction h1 = 9 and
            # the premise test above decides whether (i), (ii) still hold; the theorem needs only (iii) there
            if corrected:
                prem_ok = "(iii)" in labels and abs(Hp.D) < 1e-14 and abs(Hp.lo) < 1e-14
            s_BR, s_TL = (Jp.lo - Hp.hi) / np.sqrt(2), (Jp.hi - Hp.lo) / np.sqrt(2)
            r_br = phi_routes(Hp, Jp, s_BR + xs / np.sqrt(2))
            r_tl = phi_routes(Hp, Jp, s_TL - xs / np.sqrt(2))
            flip = -1 if MUT == "c2-flip" else 1
            sg_tl = bool(np.all(r_tl[0] * flip < 0) and np.all(r_tl[1] * flip < 0) and np.all(r_tl[2] * flip < 0))
            if not corrected:
                sg_br = bool(np.all(r_br[0] * flip > 0) and np.all(r_br[1] * flip > 0) and np.all(r_br[2] * flip > 0))
            else:
                sg_br = True  # the corner (9, 0) of the corrected data is not covered by the claim
            ok = prem_ok and sg_tl and sg_br
            ok_all &= ok
            lines.append(f"  eps {eps} {'corrected' if corrected else 'live     '}: premises {labels} (h1 = {Hp.hi}); "
                         f"Phi near (0,7) at x = 0.3, 0.5, 0.8: {np.array2string(r_tl[0], precision=3)} (all < 0: {sg_tl}); "
                         f"Phi near (8,0): {np.array2string(r_br[0], precision=3)} (all > 0: {sg_br if not corrected else 'not claimed'})")
    check("c2", ok_all, "Corollary C2's data with own steps\n" + "\n".join(lines))


def check_latenum():
    amp = 0.8
    Hp, Jp = dataset("N", amp)
    q0, qf = -0.3, 1.05
    p0 = np.linspace(-1.0, 1.3, 25)
    n = len(p0)
    sol = solve_ivp(lambda qt, y: var_rhs(Hp, Jp, qt, y[:n], y[n:2 * n], y[2 * n:3 * n], y[3 * n:]), (q0, qf),
                    np.concatenate([p0, np.zeros(n), np.ones(n), np.zeros(n)]), method="DOP853", rtol=1e-12, atol=1e-14)
    P, ell = sol.y[:n, -1], sol.y[n:2 * n, -1]
    svals = (q0 - p0) / np.sqrt(2)
    phi = phi_routes(Hp, Jp, svals)[0]
    sgn = -1 if MUT == "latenum-sign" else 1
    pred = 2 * phi + sgn * 2 * Jp.D * (Hp.v(P) - Hp.D)
    res = np.max(np.abs(ell - pred))
    live = np.max(np.abs(Hp.v(P) - Hp.D))  # the term must not vanish, or the check could not fail
    check("latenum", res <= 1e-7 and live > 0.05, f"set N amplitude {amp}, q_f = {qf} >= j1, 25 geodesics (max |H(P) - dH| = {live:.3f} > 0.05): max |l - (2 Phi + 2 dJ (H(P) - dH))| = {res:.2e} (<= 1e-7); "
                                  f"l ranges over [{ell.min():.3f}, {ell.max():.3f}]")


def check_h1h2():
    c = 2.0 if MUT == "h2-ineq" else 1.0
    lines, ok_all = [], True
    # H2 on data with dH = 0 (set B and C's H), at several dJ: int(e^{2 dJ H} - 1) >= 2 dJ int H, strict for H != 0
    for amp in (0.3, 1.5):
        for name in ("B", "C", "E"):
            Hp, _ = dataset(name, amp)
            g = np.linspace(Hp.lo - 0.1, Hp.hi + 0.1, 20001)
            Hv = Hp.v(g)
            intH = np.trapezoid(Hv, g)
            for dJ in (-1.0, -0.2, 0.2, 1.0):
                lhs = np.trapezoid(np.exp(2 * dJ * Hv) - 1, g)
                rhs = c * 2 * dJ * intH
                ok = lhs >= rhs - 1e-12
                strict = lhs > rhs + 1e-6 if np.max(np.abs(Hv)) > 0 else True
                ok_all &= ok and strict
                if not ok or not strict:
                    lines.append(f"  amp {amp} {name} dJ {dJ}: lhs {lhs:.6e} rhs {rhs:.6e}")
            lines.append(f"  amp {amp} set {name}'s H: int H = {intH:+.3e}; for dJ in (-1, -0.2, 0.2, 1) int(e^(2 dJ H) - 1) >= {'2x' if c == 2 else ''}2 dJ int H held: {ok_all}")
    # planted: H = b1 bump (positive) - b2 bump (negative), dH = 0, dJ = 1: tune b2 so int(e^{2 dJ H} - 1) = 0
    dJ = 1.0

    Hp = lambda b2: Prof([(0.3, 0.0, 1.0), (-0.3 - b2, 2.0, 1.0), (b2, 4.0, 1.0)])
    gg = np.linspace(-0.1, 5.1, 30001)

    def f2(b2):
        Hv = Hp(b2).v(gg)
        return np.trapezoid(np.exp(2 * dJ * Hv) - 1, gg)

    # at b2 = 0 the valley is -0.8 wide (2, 4)?; scan for a sign change
    bs = np.linspace(0.0, 3.0, 61)[1:]
    vals = np.array([f2(b) for b in bs])
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if len(idx) == 0:
        lines.append("  planted: no sign change of int(e^{2 dJ H} - 1) found")
        ok_all = False
    else:
        i = idx[0]
        b2 = brentq(f2, bs[i], bs[i + 1], xtol=1e-14)
        Hv = Hp(b2).v(gg)
        intH = np.trapezoid(Hv, gg)
        fz = np.trapezoid(np.exp(2 * dJ * Hv) - 1, gg)
        ok = abs(fz) <= 1e-10 and dJ * intH < 0 and abs(Hp(b2).D) < 1e-14
        ok_all &= ok
        lines.append(f"  planted: dH = {Hp(b2).D:.1e}, dJ = 1, b2 = {b2:.6f}: int(e^(2 dJ H) - 1) = {fz:.1e} (H1's condition holds), "
                     f"dJ int H = {dJ * intH:+.4f} < 0 (H2's hypothesis fails): {ok}")
    check("h1h2", ok_all, "e^x - 1 >= x on the data; H2's strictness; a planted H with H1's condition and not H2's hypothesis\n" + "\n".join(lines))


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("geo", check_geo), ("ham", check_ham), ("parts", check_parts), ("late", check_late), ("flux", check_flux),
          ("geo_num", check_geo_num), ("lemma1", check_lemma1), ("loc", check_loc), ("focus", check_focus),
          ("corner", check_corner), ("area", check_area), ("c2", check_c2), ("latenum", check_latenum), ("h1h2", check_h1h2)]

if __name__ == "__main__":
    t0 = time.time()
    print(f"review_planar435.py  mutate={MUT}", flush=True)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"    ({name}: {time.time() - t1:.1f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS) - len(failed)}/{len(RESULTS)} checks pass; failed: {failed or 'none'}; total {time.time() - t0:.0f} s")
    if MUT is not None:
        print(f"control {MUT}: intended target {MUTATIONS[MUT][0]}; failing {failed}")
    sys.exit(1 if failed else 0)
