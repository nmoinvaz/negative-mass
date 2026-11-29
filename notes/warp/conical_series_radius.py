#!/usr/bin/env python3
"""Radius of convergence of the conical series through F(0) = +-1 (issue #375).

N(F, F', F''; eta) = 0 is det_classify.conical_N(), cubic in F''. The series through F(0) = 1 with F'(0) = g != 0 and the even
series F = 1 + 2/5 eta^2 - ... are solved order by order in exact rationals (the recursion of conical_global.md section 2; own code).
Their radius is estimated by Domb-Sykes (L1, ratios against 1/k) and, where the ratios do not settle, by the nearest stable pole of
the diagonal Pade approximants (L2). Each is checked on planted series with a known radius first. The ODE is then integrated from
eta = +-0.01 and compared with the series inside the radius.
  A1 n_printed      N against the printed a_3 .. a_0 of conical_global.md section 1
  B1 planted_series L1 and L2 on exact planted series (real, pair, two singularities, even), and a planted collapse
  B2 planted_ode    the engine, L1, L2 and the integrator on a planted cubic ODE with a known solution
  C1 taylor         the coefficients: typed targets, slope 12 j (j + 1) g^3, linearity, N = 0 exactly
  C2 symmetry       the four sign combinations of (F(0), F'(0)) are mirror images (computed, not assumed)
  D1 radius         L1 and L2 for every member, the verdict, L1 against L2
  D2 integrate      the ODE from +-0.01 against the series
Usage: conical_series_radius.py [--no-controls] [--control=NAME] [--mutate=NAME] [--only=a,b] [--members=even,1,1/2] [--K=60]
       [--dump=DIR] [--cache=DIR] [--map]. With no flag: the checks, then every control in its own process (declared failing set
       against the measured one). --map prints which controls cover which check. Exit 1 if a check fails or a control does not fire."""
import hashlib
import json
import math
import os
import pickle
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
KMAX = int(OPTS.get("K", 60))
DUMP = OPTS.get("dump")
CACHE = OPTS.get("cache")

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

_argv, sys.argv = sys.argv, [sys.argv[0]]  # det_classify parses sys.argv at import
sys.path.insert(0, HERE)
import det_classify as dc  # noqa: E402
sys.argv = _argv

F0S, F1S, F2S, ETAS = dc.F0_, dc.F1_, dc.F2_, dc.ETA

# name: (checks the control runs, members it runs them on, checks that must fail and no others among them (None: not measured yet),
# what the mutation does)
MUTATIONS = {
    "n-c33": ("n_printed", "1", ["n_printed"], "N built with c33 = 3 instead of 2 (a wrong coefficient of N)"),
    "ds-index": ("planted_series,planted_ode,radius", "even,1/2,2", ["planted_series", "planted_ode", "radius"], "L1 ratio c_k / c_(k-2) instead of c_k / c_(k-1) (R^2 instead of R)"),
    "ds-window": ("planted_series,planted_ode,radius", "even,1/2,2", ["planted_series", "radius"], "L1 fits k >= 4..12 instead of 20..40"),
    "ds-settle": ("planted_series,radius", "even,1/2,2", ["planted_series", "radius"], "L1 settles without the sign test and the half-range"),
    "pade-scale": ("planted_series,planted_ode,radius", "even,1/2,2", ["planted_series", "planted_ode", "radius"], "Pade input c_k 2^k (radius halved)"),
    "pade-stable": ("planted_series,radius", "even,1/2,2", ["planted_series", "radius"], "Pade accepts any nearest pole (no stability filter)"),
    "pade-double": ("planted_series,pade_precision", "even,1/2,2", ["planted_series", "pade_precision"], "Pade input coefficients rounded to double precision (the 300-digit reference is not mutated)"),
    "even-map": ("planted_series", "", ["planted_series"], "R_eta = R_z instead of sqrt(R_z) for a series in z = eta^2"),
    "plant-series": ("planted_ode", "", ["planted_ode"], "planted ODE series c_7 scaled by 1.001"),
    "ode-coef": ("planted_ode,integrate", "even,1/2,2", ["planted_ode", "integrate"], "one coefficient of the integrated ODE scaled by 1 + 1e-4"),
    "tay-a2": ("taylor", "1,1/2", ["taylor"], "typed target a_2 = 1/12 - g^2 instead of 1/12 - g^2/2"),
    "tay-slope": ("taylor", "1,1/2", ["taylor"], "typed slope 12 j (j+2) g^3 instead of 12 j (j+1) g^3"),
    "tay-even": ("taylor", "even", ["taylor"], "typed even coefficient -21/125 instead of -22/125"),
    "sym-sign": ("symmetry", "", ["symmetry"], "mirror targets with the sign of the F(0) = -1 images flipped"),
}

RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


# ---------------------------------------------------------------------------------------------------------------
# N as monomials, and the typed a_3 .. a_0 of conical_global.md section 1
# ---------------------------------------------------------------------------------------------------------------
def terms_of(expr):
    """[(a, b, c, m, coef)] with F0^a F1^b F2^c eta^m, coef an integer"""
    P = sp.Poly(sp.expand(expr), F0S, F1S, F2S, ETAS)
    out = []
    for (a, b, c, m), co in zip(P.monoms(), P.coeffs()):
        assert co == int(co)
        out.append((a, b, c, m, int(co)))
    return sorted(out)


def n_terms(c33=2):
    return terms_of(dc.conical_N(c33=3 if MUT == "n-c33" else c33))


PRINTED = {  # conical_global.md section 1, typed from the note (F = F0, F' = F1, F'' = F2, eta)
    3: "2*F*eta**2*(F**2 - eta**2 - 1)",
    2: "F1*eta*(4*F**3 + F**2*F1*eta**3 + 6*F**2*F1*eta - 6*F*eta**2 - 4*F - F1*eta**5 - 3*F1*eta**3 - 2*F1*eta)",
    1: "2*F1**2*(F**3 + F**2*F1*eta**3 + 6*F**2*F1*eta + 2*F*F1**2*eta**4 + 4*F*F1**2*eta**2 - 3*F*eta**2 - F - F1*eta**5 "
       "- 3*F1*eta**3 - 2*F1*eta)",
    0: "F1**3*(F**2*F1*eta**2 + 2*F**2*F1 + 4*F*F1**2*eta**3 + 8*F*F1**2*eta - 2*F*eta + F1**3*eta**6 + 4*F1**3*eta**4 "
       "+ 4*F1**3*eta**2 - F1*eta**4 - 3*F1*eta**2 - 2*F1)",
}


def c_n_printed():
    terms = n_terms()
    bad = []
    for c in range(4):
        got = sum(co * F0S**a * F1S**b * ETAS**m for a, b, cc, m, co in terms if cc == c)
        want = sp.sympify(PRINTED[c], locals={"F": F0S, "F1": F1S, "eta": ETAS})
        if sp.expand(got - want) != 0:
            bad.append(c)
    check("n_printed", not bad, f"{len(terms)} monomials; the coefficients of F''^3, F''^2, F'', 1 equal the printed a_3, a_2, a_1, a_0 "
          f"of conical_global.md section 1: differ at powers {bad}")


# ---------------------------------------------------------------------------------------------------------------
# the engine: exact power series, order by order
# ---------------------------------------------------------------------------------------------------------------
def smul(x, y, M):
    r = [Fraction(0)] * (M + 1)
    for i, xi in enumerate(x):
        if i > M:
            break
        if xi == 0:
            continue
        for j, yj in enumerate(y):
            if i + j > M:
                break
            if yj:
                r[i + j] += xi * yj
    return r


def nser(coef, M, terms):
    """series of N(F, F', F''; eta) through eta^M, F = sum coef[i] eta^i (missing coefficients are 0)"""
    n = len(coef)
    f = [coef[i] if i < n else Fraction(0) for i in range(M + 1)]
    d1 = [(i + 1) * coef[i + 1] if i + 1 < n else Fraction(0) for i in range(M + 1)]
    d2 = [(i + 2) * (i + 1) * coef[i + 2] if i + 2 < n else Fraction(0) for i in range(M + 1)]
    cache = {}

    def pw(name, s, k):
        if (name, k) not in cache:
            cache[(name, k)] = [Fraction(1)] + [Fraction(0)] * M if k == 0 else smul(pw(name, s, k - 1), s, M)
        return cache[(name, k)]

    tot = [Fraction(0)] * (M + 1)
    for a, b, c, m, co in terms:
        if m > M:
            continue
        t = smul(smul(pw("f", f, a), pw("d1", d1, b), M - m), pw("d2", d2, c), M - m)
        for i in range(M + 1 - m):
            tot[i + m] += co * t[i]
    return tot


def solve_series(coef0, schedule, terms):
    """schedule [(index, order)]: coef[index] is the unknown that enters N linearly at `order` (nothing beyond index enters below it).
    Three trial values, so linearity is tested at every step. Returns (coef, slopes, nonlinear)."""
    top = max(i for i, _ in schedule)
    coef = list(coef0) + [Fraction(0)] * (top + 1 - len(coef0))
    slopes, nonlin = {}, []
    for idx, order in schedule:
        v = []
        for t in (0, 1, 2):
            coef[idx] = Fraction(t)
            v.append(nser(coef, order, terms)[order])
        slope = v[1] - v[0]
        if v[2] - v[0] != 2 * slope:
            nonlin.append(idx)
        slopes[idx] = slope
        coef[idx] = -v[0] / slope
    return coef, slopes, nonlin


def member_schedule(kind, K):
    """(initial coefficients, schedule) for the family through F(0) = f0 with F'(0) = g, or the even solution"""
    if kind[0] == "fam":
        _, f0, g = kind
        return [Fraction(f0), Fraction(g)], [(m, m - 1) for m in range(2, K + 1)]
    return [Fraction(1), Fraction(0), Fraction(2, 5)], [(2 * k, 2 * k + 2) for k in range(2, K // 2 + 1)]


MEMBER_NAMES = ["even", "1/10", "1/4", "1/2", "3/4", "1", "2", "4"]


def member_kind(name):
    return ("even",) if name == "even" else ("fam", Fraction(1), Fraction(name))


def get_series(name, K, terms):
    """(coef, slopes, nonlinear) of a member through eta^K (even: through eta^(2K), i.e. K terms in z = eta^2)"""
    kind = member_kind(name)
    Keta = 2 * K if kind[0] == "even" else K
    key = None
    if CACHE:
        key = hashlib.sha256(repr((name, Keta, terms)).encode()).hexdigest()[:20]
        p = os.path.join(CACHE, f"series_{name.replace('/', '_')}_{Keta}_{key}.pkl")
        if os.path.exists(p):
            return pickle.load(open(p, "rb"))
    c0, sch = member_schedule(kind, Keta)
    out = solve_series(c0, sch, terms)
    if CACHE:
        os.makedirs(CACHE, exist_ok=True)
        pickle.dump(out, open(p, "wb"))
    return out


# ---------------------------------------------------------------------------------------------------------------
# estimators: L1 Domb-Sykes, L2 Pade
# ---------------------------------------------------------------------------------------------------------------
DS_K1 = (20, 25, 30, 35, 40)
DS_DEG = (1, 2, 3)
DS_CENTRE = (30, 2)
PADE_N = tuple(range(20, 31))
PADE_STABLE_TOL = 0.02
TOL = {"ds_halfrange": 0.02, "pade_halfrange": 0.02, "planted_err": 0.02, "agree": 0.05, "ode": 1e-10, "exponent": 0.05,
       "pade_dps": 1e-12}


def ds_estimates(c):
    """L1: the ratios r_k = c_k / c_{k-1}, k >= 2, fitted by a polynomial in u = 1/k over k1 <= k <= K; the intercept is 1/x_s.
    Returns dict with the estimates (x_s, exponent a = -1 - a1/a0 of f ~ (x_s - x)^a), the sign test and the half-range."""
    K = len(c) - 1
    ks = np.arange(2, K + 1)
    r = np.array([float(c[k] / c[k - 1]) if c[k - 1] != 0 else np.nan for k in ks])
    if MUT == "ds-index":
        r = np.array([float(c[k] / c[k - 2]) if c[k - 2] != 0 else np.nan for k in ks])
    k1s = DS_K1 if MUT != "ds-window" else (4, 6, 8, 10, 12)
    ests = {}
    for k1 in k1s:
        for d in DS_DEG:
            sel = ks >= k1
            u = 1.0 / ks[sel]
            co = np.polyfit(u, r[sel], d)[::-1]  # a0 + a1 u + ...
            ests[(k1, d)] = (1.0 / co[0] if co[0] != 0 else np.inf, -1.0 - co[1] / co[0] if co[0] != 0 else np.nan)
    tail = r[-20:]
    signs_ok = bool(np.all(tail > 0) or np.all(tail < 0))
    xs = np.array([v[0] for v in ests.values()])
    cen = ests[DS_CENTRE] if DS_CENTRE in ests else list(ests.values())[0]
    ex = np.array([v[1] for v in ests.values()])
    mag = np.abs(xs)
    half = (mag.max() - mag.min()) / (2 * abs(cen[0])) if signs_ok and np.all(np.isfinite(mag)) else np.inf
    if MUT == "ds-settle":  # the settle test of L1 ignores the sign and the half-range
        signs_ok, half = True, 0.0
    return {"x_s": cen[0], "R": abs(cen[0]), "lo": mag.min(), "hi": mag.max(), "half": half, "signs_ok": signs_ok,
            "exp": cen[1], "exp_lo": float(np.nanmin(ex)), "exp_hi": float(np.nanmax(ex)), "tail": tail}


PADE_DPS = 150


def pade_poles(c, n, dps=None):
    """the poles (roots of the denominator) of the [n/n] Pade approximant of sum c_k x^k, nearest first"""
    mutated = MUT == "pade-double" and dps is None
    dps = dps or PADE_DPS
    with mp.workdps(dps):
        cc = [mp.mpf(float(x)) if mutated else mp.mpf(x.numerator) / x.denominator for x in c]
        if MUT == "pade-scale":
            cc = [x * 2**k for k, x in enumerate(cc)]
        A = mp.matrix(n, n)
        b = mp.matrix(n, 1)
        for i in range(n):
            m = n + 1 + i
            for j in range(1, n + 1):
                A[i, j - 1] = cc[m - j] if 0 <= m - j < len(cc) else 0
            b[i] = -cc[m]
        q = mp.lu_solve(A, b)
        co = [mp.mpf(1)] + [q[i] for i in range(n)]
        with mp.workdps(dps + 60):
            rts = mp.polyroots(co[::-1], maxsteps=3000, extraprec=100)
        return sorted([complex(z) for z in rts], key=abs)


def pade_estimate(c, ns=PADE_N, dps=None):
    """L2: for each n, the modulus of the nearest pole of the [n/n] approximant that is stable: the next two diagonal
    approximants each have a pole within PADE_STABLE_TOL |p| of it. Returns the estimates, their range and the nearest pole's angle."""
    ns = [n for n in ns if 2 * n <= len(c) - 1]
    P = {n: pade_poles(c, n, dps=dps) for n in ns}
    est, ang = {}, {}
    for n in ns:
        if n + 2 not in P:
            continue
        for p in P[n]:
            tol = PADE_STABLE_TOL if MUT != "pade-stable" else 1e9
            if all(any(abs(q - p) <= tol * abs(p) for q in P[m]) for m in (n + 1, n + 2)):
                est[n] = abs(p)
                ang[n] = math.atan2(p.imag, p.real)
                break
    v = np.array(list(est.values()))
    if len(v) < 5:
        return {"R": np.nan, "lo": np.nan, "hi": np.nan, "half": np.inf, "n_ok": len(v), "est": est, "angle": np.nan, "poles": P}
    cen = float(np.median(v))
    return {"R": cen, "lo": float(v.min()), "hi": float(v.max()), "half": float((v.max() - v.min()) / (2 * cen)), "n_ok": len(v),
            "est": est, "angle": float(np.median(list(ang.values()))), "poles": P}


def to_eta(r, even):
    """radius in eta from the radius of the series in z = eta^2 (even solution) or in eta"""
    return math.sqrt(r) if even and MUT != "even-map" else r


def verdict(l1, l2):
    """which level settles: L1 if the ratios keep one sign and its 15 estimates have half-range <= tol, else L2 if >= 5 stable
    estimates with half-range <= tol, else COLLAPSED"""
    s1 = l1["signs_ok"] and l1["half"] <= TOL["ds_halfrange"]
    s2 = l2["n_ok"] >= 5 and l2["half"] <= TOL["pade_halfrange"]
    return ("L1" if s1 else "L2" if s2 else "COLLAPSED"), s1, s2


# ---------------------------------------------------------------------------------------------------------------
# planted series with a known radius (exact rationals)
# ---------------------------------------------------------------------------------------------------------------
def poch_series(s, w, K):
    """coefficients of (1 - w x)^(-s), w and s rational"""
    c = [Fraction(1)]
    for k in range(1, K + 1):
        c.append(c[-1] * (Fraction(s) + k - 1) / k * Fraction(w))
    return c


def pair_series(s, R, p, q, K):
    """Re (1 - x e^{i theta}/R)^(-s) with e^{i theta} = (p + i q)/sqrt(p^2 + q^2) a Pythagorean pair, so the coefficients are rational"""
    h = int(round(math.isqrt(p * p + q * q)))
    assert h * h == p * p + q * q
    c, z = [], (Fraction(1), Fraction(0))
    pk = Fraction(1)
    for k in range(K + 1):
        if k > 0:
            pk = pk * (Fraction(s) + k - 1) / k
            z = (z[0] * Fraction(p, h) - z[1] * Fraction(q, h), z[0] * Fraction(q, h) + z[1] * Fraction(p, h))
        c.append(pk * z[0] / Fraction(R) ** k)
    return c


def collapse_series(K, seed=7):
    state, c = seed, []
    for _ in range(K + 1):
        state = (state * 1103515245 + 12345) % 2147483648
        c.append(Fraction(state % 2001 - 1000, 1000))
    return c


def planted_cases(K=60):
    """name: (coefficients, true radius of the variable they are in, expected verdict, exponent a of (x_s - x)^a or None)"""
    cases = {}
    cases["real+ (1-x/R)^(-1/2), R = 3/2"] = (poch_series(Fraction(1, 2), Fraction(2, 3), K), 1.5, "L1", -0.5)
    cases["real- (1+x/R)^(-1/2), R = 10/19"] = (poch_series(Fraction(1, 2), Fraction(-19, 10), K), 10 / 19, "L1", -0.5)
    cases["real- (1+x/R)^(+2/5), R = 1/2"] = (poch_series(Fraction(-2, 5), Fraction(-2), K), 0.5, "L1", 0.4)
    cases["pair near -axis, Re(1 - x e^{i th}/R)^(-1/2), R = 1, th = pi - 0.2838"] = (pair_series(Fraction(1, 2), 1, -24, 7, K), 1.0, "L2", None)
    cases["pair near +axis, R = 0.37, th = 0.2838"] = (pair_series(Fraction(1, 2), Fraction(37, 100), 24, 7, K), 0.37, "L2", None)
    a = pair_series(Fraction(1, 2), Fraction(85, 100), -3, 4, K)
    b = poch_series(Fraction(3, 2), Fraction(-1, 1), K)
    cases["pair R = 0.85 th = pi - 0.927 beside real- at 1 (the even solution's picture)"] = ([x + y / 3 for x, y in zip(a, b)], 0.85, "L2", None)
    a = poch_series(Fraction(1, 2), Fraction(-19, 10), K)
    b = pair_series(Fraction(1, 2), Fraction(7, 10), 3, 4, K)
    cases["real- R = 10/19 under a farther pair R = 0.7"] = ([x + y for x, y in zip(a, b)], 10 / 19, "L1", None)
    return cases


def c_planted_series():
    cases = planted_cases(KMAX)
    rows, ok = [], True
    for name, (c, R, want, ex) in cases.items():
        l1, l2 = ds_estimates(c), pade_estimate(c)
        vd, s1, s2 = verdict(l1, l2)
        best = l1 if vd == "L1" else l2
        err = abs(best["R"] - R) / R if vd != "COLLAPSED" else np.inf
        err2 = abs(l2["R"] - R) / R if l2["n_ok"] >= 5 else np.inf
        exok = ex is None or abs(l1["exp"] - ex) <= TOL["exponent"]
        good = vd == want and err <= TOL["planted_err"] and err2 <= TOL["planted_err"] and exok
        ok &= good
        rows.append(f"    {name}: true {R:.5g}; L1 {l1['R']:.5g} [{l1['lo']:.5g}, {l1['hi']:.5g}] signs {l1['signs_ok']} half {l1['half']:.2g}; "
                    f"L2 {l2['R']:.5g} [{l2['lo']:.5g}, {l2['hi']:.5g}] half {l2['half']:.2g} n_ok {l2['n_ok']}; verdict {vd} "
                    f"(want {want}); error {err:.2g}, L2 error {err2:.2g}; exponent {l1['exp']:.4g} [{l1['exp_lo']:.4g}, {l1['exp_hi']:.4g}] "
                    f"(true {ex}, tolerance {TOL['exponent']}): {good}")
    c = collapse_series(KMAX)
    l1, l2 = ds_estimates(c), pade_estimate(c)
    vd, _, _ = verdict(l1, l2)
    colok = vd == "COLLAPSED"
    ok &= colok
    rows.append(f"    planted collapse (seeded pseudo-random coefficients): L1 signs {l1['signs_ok']} half {l1['half']:.2g}; L2 n_ok {l2['n_ok']} "
                f"half {l2['half']:.2g}; verdict {vd} (want COLLAPSED): {colok}")
    # the even map: a z-series with a singularity at z = -rho has eta-radius sqrt(rho)
    z = poch_series(Fraction(1), Fraction(-4), KMAX)
    l1 = ds_estimates(z)
    eta_R = to_eta(l1["R"], True)
    evok = abs(eta_R - 0.5) <= TOL["planted_err"] * 0.5
    ok &= evok
    rows.append(f"    planted even map: 1/(1 + 4 z), z = eta^2: R_z {l1['R']:.5g}, R_eta = sqrt(R_z) = {eta_R:.5g} (true 1/2): {evok}")
    check("planted_series", ok, f"{len(cases)} planted series through the same L1, L2 and verdict code, tolerance {TOL['planted_err']}:\n" + "\n".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# the integrator: N = 0 as F'' = root of a cubic, tracked against the series
# ---------------------------------------------------------------------------------------------------------------
class OdeSolver:
    def __init__(self, terms, coef):
        self.A = [[(a, b, m, co) for a, b, c, m, co in terms if c == k] for k in range(4)]
        if MUT == "ode-coef":  # one coefficient of the integrated ODE scaled by 1 + 1e-4
            a, b, m, co = self.A[2][-1]
            self.A[2][-1] = (a, b, m, co * 1.0001)
        self.c = np.array([float(x) for x in coef])
        self.d1 = np.array([k * float(x) for k, x in enumerate(coef)][1:])
        self.d2 = np.array([k * (k - 1) * float(x) for k, x in enumerate(coef)][2:])
        self.worst_gap = np.inf
        self.nroots = set()

    def ser(self, x, d=0):
        return float(np.polynomial.polynomial.polyval(x, [self.c, self.d1, self.d2][d]))

    def coeffs(self, eta, F, Fp):
        return [sum(co * F**a * Fp**b * eta**m for a, b, m, co in self.A[k]) for k in range(4)]

    def root(self, eta, F, Fp):
        A = self.coeffs(eta, F, Fp)
        guess = self.ser(eta, 2)
        r = np.roots(A[::-1])
        r = r[np.abs(r.imag) <= 1e-9 * (1 + np.abs(r.real))].real
        x = float(r[np.argmin(np.abs(r - guess))])
        for _ in range(3):
            p = ((A[3] * x + A[2]) * x + A[1]) * x + A[0]
            dp = (3 * A[3] * x + 2 * A[2]) * x + A[1]
            x -= p / dp
        self.nroots.add(len(r))
        if len(r) > 1:
            self.worst_gap = min(self.worst_gap, float(np.min(np.abs(np.delete(r, np.argmin(np.abs(r - guess))) - x)) / (1 + abs(x))))
        return x

    def integrate(self, x0, xs, rtol=1e-13):
        """state (F, F') from the series at x0, integrated to each x in xs (all on one side of x0)"""
        y0 = [self.ser(x0), self.ser(x0, 1)]
        s = solve_ivp(lambda t, y: [y[1], self.root(t, y[0], y[1])], (x0, xs[-1]), y0, method="DOP853", rtol=rtol, atol=rtol * 1e-3,
                      t_eval=xs)
        assert s.success and s.y.shape[1] == len(xs), s.message
        return s.y


def c_planted_ode():
    # F = (1 - b eta)^(-1/2) solves F F'' - 3 F'^2 = 0; times a factor with two other real roots F'' = -1 - eta, -4 F
    b = Fraction(19, 10)
    eta, F, F1, F2 = ETAS, F0S, F1S, F2S
    Np = sp.expand((F * F2 - 3 * F1**2) * (F2 + 1 + eta) * (F2 + 4 * F))
    terms = terms_of(Np)
    K = KMAX
    # a_2 is a root of the cubic order-0 equation; it is supplied and N_p = 0 at order 0 is part of the residual check
    c, slopes, nonlin = solve_series([Fraction(1), b / 2, 3 * b * b / 8], [(m, m - 2) for m in range(3, K + 1)], terms)
    exact = poch_series(Fraction(1, 2), b, K)
    same = c == exact
    if MUT == "plant-series":
        c = list(c)
        c[7] = c[7] * Fraction(1001, 1000)
    resid = nser(c, K - 2, terms)
    resid_ok = all(x == 0 for x in resid)
    l1, l2 = ds_estimates(c), pade_estimate(c)
    vd, _, _ = verdict(l1, l2)
    Rt = 1 / float(b)
    ds_ok = abs(l1["R"] - Rt) / Rt <= TOL["planted_err"] and abs(l2["R"] - Rt) / Rt <= TOL["planted_err"] and vd == "L1"
    sol = OdeSolver(terms, c)
    xs = [0.01 + (0.5 * Rt - 0.01) * i / 6 for i in range(1, 7)]
    worst = 0.0
    for side in (1, -1):
        y = sol.integrate(side * 0.01, [side * x for x in xs])
        for i, x in enumerate(xs):
            xe = side * x
            ex = (1 - float(b) * xe) ** -0.5
            ex1 = 0.5 * float(b) * (1 - float(b) * xe) ** -1.5
            worst = max(worst, abs(y[0, i] - ex), abs(y[1, i] - ex1))
    ode_ok = worst <= TOL["ode"]
    check("planted_ode", same and resid_ok and ds_ok and ode_ok and not nonlin,
          f"cubic N_p = (F F'' - 3 F'^2)(F'' + 1 + eta)(F'' + 4F), exact F = (1 - 19/10 eta)^(-1/2): engine coefficients equal the binomial series through "
          f"eta^{K}: {same}; N_p = 0 through eta^{K - 2}: {resid_ok}; linear at every step: {not nonlin}; L1 R = {l1['R']:.5g}, L2 R = {l2['R']:.5g} "
          f"(true {Rt:.5g}), verdict {vd}: {ds_ok}; integration from +-0.01 to +-{0.5 * Rt:.4g} against the closed form: max |dF|, |dF'| = {worst:.2e} "
          f"(tolerance {TOL['ode']:g}); roots near the path: {sorted(sol.nroots)} real, closest other root {sol.worst_gap:.2g}: {ode_ok}")


# ---------------------------------------------------------------------------------------------------------------
# the members
# ---------------------------------------------------------------------------------------------------------------
def members():
    sel = OPTS.get("members")
    names = sel.split(",") if sel else MEMBER_NAMES
    return names


SERIES = {}


def series_of(name):
    if name not in SERIES:
        SERIES[name] = get_series(name, KMAX, n_terms())
    return SERIES[name]


def c_taylor():
    terms = n_terms()
    rows, ok = [], True
    for name in members():
        t0 = time.time()
        coef, slopes, nonlin = series_of(name)
        kind = member_kind(name)
        SERIES[name] = (coef, slopes, nonlin)
        good = not nonlin
        what = ""
        if kind[0] == "fam":
            g = kind[2]
            a2 = Fraction(1, 12) - g * g / 2  # F''(0) = 1/6 - g^2, conical_global.md section 2
            if MUT == "tay-a2":
                a2 = Fraction(1, 12) - g * g
            slope_t = all(slopes[m] == (12 * (m - 1) * m * g**3 if MUT != "tay-slope" else 12 * (m - 1) * (m + 1) * g**3) for m in slopes)
            good &= coef[2] == a2 and slope_t
            what = f"a_2 = {coef[2]} (target 1/12 - g^2/2 = {a2}): {coef[2] == a2}; slope of order j in a_(j+1) is 12 j (j+1) g^3 for j = 1 .. {KMAX - 1}: {slope_t}"
            K = len(coef) - 1
            resid = nser(coef, K - 1, terms)
        else:
            tg = [Fraction(1), Fraction(2, 5), Fraction(-22, 125), Fraction(998, 10625)]
            if MUT == "tay-even":
                tg[2] = Fraction(-21, 125)
            got = [coef[0], coef[2], coef[4], coef[6]]
            good &= got == tg
            what = f"1, 2/5, -22/125, 998/10625 (conical_global.md): {got == tg}; coefficients to z^{(len(coef) - 1) // 2}"
            K = len(coef) - 1
            resid = nser(coef, K, terms)
            good &= all(coef[i] == 0 for i in range(1, K + 1, 2))
        rz = all(x == 0 for x in resid)
        good &= rz
        ok &= good
        rows.append(f"    {name}: {what}; N = 0 exactly through eta^{len(resid) - 1}: {rz}; linear at every step: {not nonlin}; {time.time() - t0:.0f} s: {good}")
    check("taylor", ok, f"{len(members())} members, K = {KMAX}\n" + "\n".join(rows))


def c_symmetry():
    terms = n_terms()
    K = min(KMAX, 30)
    ok, rows = True, []
    for g in (Fraction(1), Fraction(1, 2)):
        ref, _, _ = get_series(str(g), K, terms)
        sgn = 1 if MUT != "sym-sign" else -1
        good = True
        for f0, gg in ((1, -g), (-1, g), (-1, -g)):
            c, _, nl = solve_series([Fraction(f0), Fraction(gg)], [(m, m - 1) for m in range(2, K + 1)], terms)
            # (1, -g): F(-eta); (-1, g): -F(-eta); (-1, -g): -F(eta)
            if (f0, gg) == (1, -g):
                want = [(-1) ** k * ref[k] for k in range(K + 1)]
            elif (f0, gg) == (-1, g):
                want = [-sgn * (-1) ** k * ref[k] for k in range(K + 1)]
            else:
                want = [-sgn * ref[k] for k in range(K + 1)]
            good &= c == want and not nl
        ok &= good
        rows.append(f"g = {g}: (F(0), F'(0)) = (1, -g), (-1, g), (-1, -g) computed independently equal F(-eta), -F(-eta), -F(eta) of (1, g) through eta^{K}: {good}")
    check("symmetry", ok, "; ".join(rows))


def c_pade_precision():
    """the stable-pole estimates at PADE_DPS digits against 300 digits on [22/22] .. [26/26] (the spurious doublets are not compared)"""
    ok, rows = True, []
    for name in members():
        coef, _, _ = series_of(name)
        z = coef[::2] if name == "even" else coef
        ns = (22, 23, 24, 25, 26)
        a = pade_estimate(z, ns=ns)["est"]
        b = pade_estimate(z, ns=ns, dps=300)["est"]
        d = max((abs(a[n] - b[n]) / b[n] for n in a if n in b), default=np.inf)
        good = d <= TOL["pade_dps"] and sorted(a) == sorted(b) and len(a) > 0
        ok &= good
        rows.append(f"    {name}: stable estimates at n = {sorted(a)} ({PADE_DPS} digits{', input rounded to double' if MUT == 'pade-double' else ''}) and n = {sorted(b)} (300 digits): "
                    f"max relative difference {d:.1e}: {good}")
    check("pade_precision", ok, f"tolerance {TOL['pade_dps']:g}\n" + "\n".join(rows))


def c_radius():
    rows, ok = [], True
    out = {}
    for name in members():
        coef, _, _ = series_of(name)
        z = coef[::2] if name == "even" else coef
        t0 = time.time()
        l1, l2 = ds_estimates(z), pade_estimate(z)
        vd, s1, s2 = verdict(l1, l2)
        out[name] = (l1, l2, vd)
        var = "z = eta^2" if name == "even" else "eta"
        conv = lambda r: to_eta(r, name == "even")  # noqa: E731
        best = l1 if vd == "L1" else l2
        agree = None
        if s1 and s2:
            agree = bool(abs(l1["R"] - l2["R"]) / l2["R"] <= TOL["agree"])
        good = vd != "COLLAPSED" and agree is not False and best["lo"] > 0
        ok &= good
        if l1["signs_ok"]:
            t1 = (f"L1 R = {l1['R']:.5g} [{l1['lo']:.5g}, {l1['hi']:.5g}] half-range {l1['half']:.2g} (settled: {s1}), singularity at "
                  f"{'x > 0' if l1['x_s'] > 0 else 'x < 0'}, exponent {l1['exp']:.3g} [{l1['exp_lo']:.3g}, {l1['exp_hi']:.3g}]")
        else:
            t1 = "L1 ratios change sign over the last 20 (no estimate)"
        info = ""
        if s1 and name != "even":  # information only: the exponent of an F -> 0 singularity at eta* (conical_global.md, #167)
            info = f"; #167's alpha = 2/(eta*^2 + 4) at eta* = {l1['x_s']:.5g}: {2 / (l1['x_s'] ** 2 + 4):.4g}"
        rows.append(f"    {name} (series in {var}): {t1}; L2 R = {l2['R']:.5g} [{l2['lo']:.5g}, {l2['hi']:.5g}] half-range {l2['half']:.2g} from "
                    f"{l2['n_ok']} of {len(PADE_N) - 2} n (settled: {s2}), angle of the pole {l2['angle']:.3f}; verdict {vd}; L1 against L2: {agree}; "
                    f"R_eta = {conv(best['R']):.5g} [{conv(best['lo']):.5g}, {conv(best['hi']):.5g}]{info}: {good} ({time.time() - t0:.0f} s)")
    check("radius", ok, "\n" + "\n".join(rows))
    RADIUS.update(out)


RADIUS = {}


def c_integrate():
    terms = n_terms()
    rows, ok = [], True
    for name in members():
        coef, _, _ = series_of(name)
        if name not in RADIUS:
            z = coef[::2] if name == "even" else coef
            l1, l2 = ds_estimates(z), pade_estimate(z)
            vd, _, _ = verdict(l1, l2)
            RADIUS[name] = (l1, l2, vd)
        l1, l2, vd = RADIUS[name]
        best = l1 if vd == "L1" else l2
        Rlo = to_eta(best["lo"], name == "even")
        xmax = 0.5 * Rlo
        xs = [0.01 + (xmax - 0.01) * i / 6 for i in range(1, 7)]
        sol = OdeSolver(terms, coef)
        worst, wherep = 0.0, None
        for side in (1, -1):
            y = sol.integrate(side * 0.01, [side * x for x in xs])
            for i, x in enumerate(xs):
                xe = side * x
                d = max(abs(y[0, i] - sol.ser(xe)), abs(y[1, i] - sol.ser(xe, 1)))
                if d > worst:
                    worst, wherep = d, xe
        tail = abs(float(coef[-1])) * xmax ** (len(coef) - 1)
        good = worst <= TOL["ode"]
        ok &= good
        rows.append(f"    {name}: eta from +-0.01 to +-{xmax:.4g} (= R_lo/2), 6 points per side: max |dF|, |dF'| = {worst:.2e} at {wherep:.4g}; real roots on the path {sorted(sol.nroots)}, "
                    f"closest other root (relative) {sol.worst_gap:.2g}; series tail at the end {tail:.1e}: {good}")
    check("integrate", ok, f"DOP853 rtol 1e-13, F'' the real root nearest the series' F'', tolerance {TOL['ode']:g}\n" + "\n".join(rows))


CHECKS = [("n_printed", c_n_printed), ("planted_series", c_planted_series), ("planted_ode", c_planted_ode), ("taylor", c_taylor),
          ("symmetry", c_symmetry), ("pade_precision", c_pade_precision), ("radius", c_radius), ("integrate", c_integrate)]


def run_controls(only_mut=None):
    """each control in its own process: the checks it runs, on its members; the failing set must equal the declared one"""
    ok, n_on = True, 0
    for name, (only, mem, fails, what) in MUTATIONS.items():
        if only_mut and name != only_mut:
            continue
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--only={only}", f"--K={KMAX}"]
        if mem:
            cmd.append(f"--members={mem}")
        if CACHE:
            cmd.append(f"--cache={CACHE}")
        t0 = time.time()
        out = subprocess.run(cmd, capture_output=True, text=True).stdout
        line = [ln for ln in out.splitlines() if " failed [" in ln]
        got = sorted(eval(line[-1].split(" failed ", 1)[1].split("; ")[0])) if line else None
        want = None if fails is None else sorted(fails)
        good = got is not None and want is not None and got == want and bool(want)
        n_on += good
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] control {name}: runs {only} on {mem or '-'}; declared to fail {want}, failed {got}; "
              f"{what}; {time.time() - t0:.0f} s", flush=True)
    print(f"{n_on} of {sum(1 for k in MUTATIONS if not only_mut or k == only_mut)} controls fire on target", flush=True)
    return ok


def print_map():
    allchecks = [n for n, _ in CHECKS]
    cover = {n: [m for m, (o, _, f, _) in MUTATIONS.items() if f and n in f] for n in allchecks}
    declared = {n: [m for m, (o, _, _, _) in MUTATIONS.items() if n in o.split(",")] for n in allchecks}
    for n in allchecks:
        print(f"{n}: runs under {declared[n]}; declared to fail under {cover[n]}")
    return all(cover[n] for n in allchecks)


def main():
    t0 = time.time()
    sha = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
    print(f"conical_series_radius.py sha256 {sha}; python {sys.version.split()[0]}, sympy {sp.__version__}, mpmath {mp.__version__}, "
          f"numpy {np.__version__}, scipy {__import__('scipy').__version__}; K = {KMAX}; mutate = {MUT}", flush=True)
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    if "map" in OPTS:
        return 0 if print_map() else 1
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"    ({name}: {time.time() - t1:.0f} s)", flush=True)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s", flush=True)
    if DUMP:
        os.makedirs(DUMP, exist_ok=True)
        dump = {}
        for name in members():
            if name in SERIES:
                dump[name] = {"coef": [str(x) for x in SERIES[name][0]]}
        json.dump(dump, open(os.path.join(DUMP, "series.json"), "w"))
    rc = 1 if bad else 0
    if MUT is None and ONLY is None and "no-controls" not in OPTS and "control" not in OPTS:
        rc |= 0 if run_controls() else 1
    elif "control" in OPTS:
        rc |= 0 if run_controls(OPTS["control"]) else 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
