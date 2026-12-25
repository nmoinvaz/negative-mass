#!/usr/bin/env python3
"""Does the c = -1 growing mode Y = c2 V R have finite energy at S? (#328)

The perturbation is #321's particular solution of the log-extended linearized system with Y = V R (c2 = 1), double-null
gauge, N = 7, kappa = 2/pi, b = 1; theta = phi/sqrt2. Fields: sum (f_ij + g_ij ln|V|) V^i U^j. The design (planted cases, closed
forms, grids, bars and the fire set of each mutation) is Sec. 1 of mode_energy.md and was written before any run of record.

    mode_energy.py plant  [--mutate=NAME]        P1-P4: planted functions and series, no solver
    mode_energy.py series [--mutate=NAME]        R1-R9: #321's solution (log_at_S.py, imported, read-only)
    mode_energy.py mutations DIR PREFIX          fired sets of the stored logs DIR/PREFIX<name>.log against the declared ones

Status words as in AGENTS.md. Exit 1 when a check fails.
"""
import math
import os
import random
import re
import sys
import time

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
ARGS = sys.argv[1:]
MUT = next((a.split("=", 1)[1] for a in ARGS if a.startswith("--mutate=")), None)
RESULTS = []
T0 = time.time()
NDEG = 7


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def info(text):
    print(f"       {text}", flush=True)


def rel(x, y):
    return abs(x - y) / max(abs(y), mp.mpf(10) ** -30)


def fm(x, n=4):
    return mp.nstr(x, n)


# ----------------------------------------------------------------------------------------------------------------------
# integrator (the production quadrature) and the divergence detector
# ----------------------------------------------------------------------------------------------------------------------
def quad0a(f, a):
    """integral of f over (0, a], f with an integrable endpoint singularity at 0"""
    a = mp.mpf(a)
    if MUT == "gl":
        xs, ws = _GL
        return sum(w * f(a * (x + 1) / 2) for x, w in zip(xs, ws)) * a / 2
    return mp.quad(f, [0, a])


def _gauss_legendre(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** -38:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


_GL = _gauss_legendre(20) if MUT == "gl" else None


def quad_sym(f, a):
    """integral of f over (-a, a), f singular only at 0"""
    return quad0a(lambda s: f(s) + f(-s), a)


def quad_smooth(f, lo, hi):
    return mp.quad(f, [lo, hi])


def tails(f2, k0=3, k1=12):
    """decade integrals T_k of f2 over 10^-(k+1) < |s| < 10^-k, k0 <= k <= k1 (both signs)"""
    out = {}
    for k in range(k0, k1 + 1):
        lo, hi = mp.mpf(10) ** -(k + 1), mp.mpf(10) ** -k
        out[k] = mp.quad(lambda s: f2(s) + f2(-s), [lo, hi])
    return out


def flagged(f2):
    """divergence detector: True when the decade integrals do not fall (T_12 / T_8 > 0.1)"""
    if MUT == "detect":
        return False
    T = tails(f2)
    return T[12] / T[8] > mp.mpf(1) / 10


# ----------------------------------------------------------------------------------------------------------------------
# Laurent-log polynomials in one variable s: {(p, k): c} = sum c s^p ln^k|s|
# ----------------------------------------------------------------------------------------------------------------------
class Diverges(Exception):
    pass


def lp_add(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + cb * v
    return {k: v for k, v in out.items() if v != 0}


def lp_mul(a, b):
    out = {}
    for (p, k), v in a.items():
        for (q, m), w in b.items():
            out[(p + q, k + m)] = out.get((p + q, k + m), 0) + v * w
    return {k: v for k, v in out.items() if v != 0}


def lp_scale(a, c):
    return {k: v * c for k, v in a.items()}


def lp_diff(a):
    out = {}
    for (p, k), v in a.items():
        if p != 0:
            out[(p - 1, k)] = out.get((p - 1, k), 0) + v * p
        if k > 0:
            out[(p - 1, k - 1)] = out.get((p - 1, k - 1), 0) + v * k
    return {k: v for k, v in out.items() if v != 0}


def lp_eval(a, s):
    """value at s (either sign); ln|s|"""
    s = mp.mpf(s)
    ls = mp.log(abs(s))
    return sum(v * s ** p * ls ** k for (p, k), v in a.items())


def int_0a(p, k, a):
    """integral over (0, a] of s^p ln^k s"""
    m = p + 1
    if m <= 0:
        raise Diverges(f"s^{p} ln^{k} s")
    a = mp.mpf(a)
    L = mp.log(a)
    return a ** m * sum((-1) ** n * mp.factorial(k) / mp.factorial(k - n) * L ** (k - n) / mp.mpf(m) ** (n + 1) for n in range(k + 1))


def lp_int_sym(a_, f):
    """exact integral of f over (-a, a): odd powers cancel"""
    tot = mp.mpf(0)
    for (p, k), v in f.items():
        if p % 2 == 0:
            tot += 2 * v * int_0a(p, k, a_)
        elif p + 1 <= 0:
            raise Diverges(f"s^{p} ln^{k} s")
    return tot


def lp_int_0a(a_, f):
    return sum(v * int_0a(p, k, a_) for (p, k), v in f.items())


# ----------------------------------------------------------------------------------------------------------------------
# series of delta-theta in (V, U): {(i, j, k): c} = c V^i U^j ln^k|V|; slice, horizon and V = const restrictions
# ----------------------------------------------------------------------------------------------------------------------
def d_V(ser):
    out = {}
    for (i, j, k), c in ser.items():
        if i != 0:
            out[(i - 1, j, k)] = out.get((i - 1, j, k), 0) + c * i
        if k > 0:
            out[(i - 1, j, k - 1)] = out.get((i - 1, j, k - 1), 0) + c * k
    return {key: v for key, v in out.items() if v != 0}


def d_U(ser):
    out = {}
    for (i, j, k), c in ser.items():
        if j != 0:
            out[(i, j - 1, k)] = out.get((i, j - 1, k), 0) + c * j
    return {key: v for key, v in out.items() if v != 0}


def ser_add(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + cb * v
    return {k: v for k, v in out.items() if v != 0}


def on_slice(ser):
    """V = s, U = -s: c s^(i+j) (-1)^j ln^k|s|"""
    out = {}
    for (i, j, k), c in ser.items():
        out[(i + j, k)] = out.get((i + j, k), 0) + c * (-1) ** j
    return {key: v for key, v in out.items() if v != 0}


def on_Uzero(ser):
    """U = 0: c V^i ln^k|V| (j = 0 terms)"""
    out = {}
    for (i, j, k), c in ser.items():
        if j == 0:
            out[(i, k)] = out.get((i, k), 0) + c
    return out


def on_Vzero_poly(ser):
    """V = 0 limit as a polynomial in U: terms with i = 0 and k = 0; raises when an i = 0 (or i < 0) log term exists"""
    out = {}
    for (i, j, k), c in ser.items():
        if i < 0 or (i == 0 and k > 0):
            raise Diverges(f"V^{i} U^{j} ln^{k} V at V = 0")
        if i == 0 and k == 0:
            out[j] = out.get(j, 0) + c
    return out


def ser_eval(ser, V, U):
    V, U = mp.mpf(V), mp.mpf(U)
    lv = mp.log(abs(V)) if V != 0 else mp.mpf(0)
    return sum(c * V ** i * U ** j * lv ** k for (i, j, k), c in ser.items())


def stencil(f, x, h):
    """5-point first derivative of a scalar function of one variable"""
    return (-f(x + 2 * h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2 * h)) / (12 * h)


SQ2 = mp.sqrt(2)


def read_AB(th):
    """(A, B, B_V, C_U) from the series of delta-theta: dN(dphi) = A ln|s| + B, dV(dphi) = A ln|s| + B_V, dU(dphi) = C_U"""
    sl = on_slice(ser_add(d_V(th), d_U(th)))
    A = SQ2 * sl.get((0, 1), 0)
    B = SQ2 * sl.get((0, 0), 0)
    slv = on_slice(d_V(th))
    slu = on_slice(d_U(th))
    return A, B, SQ2 * slv.get((0, 0), 0), SQ2 * slu.get((0, 0), 0)


def wser_to_lp(wc):
    """weight as a series in Pi = s^2 -> LP"""
    return {(2 * n, 0): c for n, c in enumerate(wc) if c != 0}


def E1_exact(th, a):
    fN = lp_scale(on_slice(ser_add(d_V(th), d_U(th))), SQ2)
    return lp_int_sym(a, lp_mul(fN, fN))


def E2_exact(th, wc, a):
    fV = lp_scale(on_slice(d_V(th)), SQ2)
    fU = lp_scale(on_slice(d_U(th)), SQ2)
    return lp_int_sym(a, lp_mul(wser_to_lp(wc), lp_add(lp_mul(fV, fV), lp_mul(fU, fU))))


def E1_quad(th, a):
    def fN(s):
        s = mp.mpf(s)
        h = abs(s) * mp.mpf(10) ** -5
        return SQ2 * stencil(lambda t: ser_eval(th, s + t, -s + t), mp.mpf(0), h)
    return quad_sym(lambda s: fN(s) ** 2, a)


def E2_quad(th, wfun, a):
    """E2 = 1/2 int w [(d_N dphi)^2 + (d_T dphi)^2] ds; MUT half drops the tangential term"""
    def dens(s):
        s = mp.mpf(s)
        h = abs(s) * mp.mpf(10) ** -5
        fN = SQ2 * stencil(lambda t: ser_eval(th, s + t, -s + t), mp.mpf(0), h)
        fT = SQ2 * stencil(lambda t: ser_eval(th, s + t, -s - t), mp.mpf(0), h) if MUT != "half" else 0
        return wfun(s * s) * (fN ** 2 + fT ** 2) / 2
    return quad_sym(dens, a)


def FU_quad(th, rfun, a):
    def dens(V):
        V = mp.mpf(V)
        h = V * mp.mpf(10) ** -5
        fV = SQ2 * stencil(lambda t: ser_eval(th, V + t, 0), mp.mpf(0), h)
        return rfun(mp.mpf(0)) ** (1 if MUT == "rweight" else 2) * fV ** 2
    return quad0a(dens, a)


def FV_quad(th, rfun, eps, u):
    """flux through V = eps: int r^2 (dphi_U)^2 dU over (-u, u); MUT swapuv: dphi_V instead"""
    eps = mp.mpf(eps)

    def dens(U):
        U = mp.mpf(U)
        if MUT == "swapuv":
            h = eps * mp.mpf(10) ** -5
            g = SQ2 * stencil(lambda t: ser_eval(th, eps + t, U), mp.mpf(0), h)
        else:
            h = mp.mpf(10) ** -6
            g = SQ2 * stencil(lambda t: ser_eval(th, eps, U + t), mp.mpf(0), h)
        return rfun(-eps * U) ** (1 if MUT == "rweight" else 2) * g ** 2
    return quad_smooth(dens, -u, u)


def FV_exact(th, rc, eps, u):
    """F_V(eps) = int r^2 (sqrt2 d_U dtheta(eps, U))^2 dU over (-u, u), exactly: polynomial in U with ln eps"""
    eps = mp.mpf(eps)
    le = mp.log(eps)
    g = {}
    for (i, j, k), c in d_U(th).items():
        g[j] = g.get(j, 0) + c * eps ** i * le ** k
    r = {}
    for n, c in enumerate(rc):
        r[n] = c * (-eps) ** n
    rr = {}
    for n, c in r.items():
        for m, c2 in r.items():
            rr[n + m] = rr.get(n + m, 0) + c * c2
    if MUT == "rweight":
        rr = r
    q = {}
    for n, w in rr.items():
        for j, c in g.items():
            for j2, c2 in g.items():
                q[n + j + j2] = q.get(n + j + j2, 0) + 2 * w * c * c2
    return sum(c * (u ** (p + 1) - (-u) ** (p + 1)) / (p + 1) for p, c in q.items())


def FV0_exact(th, rc, u):
    """F_V(0) = int (sqrt2 d_U dtheta(0, U))^2 r(0)^2 dU: exact polynomial"""
    poly = on_Vzero_poly(d_U(th))
    q = {}
    for j, c in poly.items():
        for j2, c2 in poly.items():
            q[j + j2] = q.get(j + j2, 0) + 2 * c * c2
    return rc[0] ** 2 * sum(c * (u ** (p + 1) - (-u) ** (p + 1)) / (p + 1) for p, c in q.items())


def leading_E1(A, B, a):
    L = mp.log(mp.mpf(a))
    return 2 * a * (A * A * (L * L - 2 * L + 2) + 2 * A * B * (L - 1) + B * B)


def leading_E2(A, BV, CU, w0, a):
    L = mp.log(mp.mpf(a))
    return 2 * a * w0 * (A * A * (L * L - 2 * L + 2) + 2 * A * BV * (L - 1) + BV * BV + CU * CU)


def leading_FU(A, BV, a):
    L = mp.log(mp.mpf(a))
    return a * (A * A * (L * L - 2 * L + 2) + 2 * A * BV * (L - 1) + BV * BV)


def horner(c, x):
    r = mp.mpf(0)
    for ci in reversed(c):
        r = r * x + ci
    return r


# ----------------------------------------------------------------------------------------------------------------------
# plant: P1 - P4
# ----------------------------------------------------------------------------------------------------------------------
def plant_P1():
    A, B, C = mp.mpf("-1.3"), mp.mpf("0.7"), mp.mpf("2.1")
    s = sp.Symbol("s", positive=True)
    worst, rows = mp.mpf(0), []
    for a in (mp.mpf(1), mp.mpf(1) / 2, mp.mpf(1) / 1000):
        sa = {1: sp.Integer(1), 0.5: sp.Rational(1, 2), 0.001: sp.Rational(1, 1000)}[float(a)]
        for tag, fn, sym in (("A ln|s| + B + C s", lambda x: A * mp.log(abs(x)) + B + C * x, (-sp.Rational(13, 10) * sp.log(s) + sp.Rational(7, 10)) ** 2 + sp.Rational(21, 10) ** 2 * s ** 2),
                             ("ln^2|s|", lambda x: mp.log(abs(x)) ** 2, sp.log(s) ** 4)):
            # the odd cross term C s (A ln|s| + B) cancels over (-a, a); sym is the even part of f^2 on s > 0
            exact = 2 * sp.integrate(sym, (s, 0, sa))
            exact = mp.mpf(sp.N(exact, 45))
            val = quad_sym(lambda x: fn(x) ** 2, a)
            d = rel(val, exact)
            worst = max(worst, d)
            rows.append(f"{tag}, a={fm(a, 3)}: {fm(d, 2)}")
    check("P1", "planted log functions: the production quadrature against sympy's integrals over (-a, a)", worst < mp.mpf(10) ** -12, f"worst relative difference {fm(worst, 2)}; " + "; ".join(rows))


def plant_P2():
    cases = [("|s|^-1/2", lambda s: 1 / abs(s), True), ("1/s", lambda s: 1 / s ** 2, True), ("ln|s|", lambda s: mp.log(abs(s)) ** 2, False),
             ("ln^2|s|", lambda s: mp.log(abs(s)) ** 4, False), ("|s|^-0.2", lambda s: abs(s) ** mp.mpf("-0.4"), False)]
    ok, rows = True, []
    for name, f2, want in cases:
        T = tails(f2)
        got = flagged(f2)
        ok &= got == want
        rows.append(f"{name}: T12/T8 = {fm(T[12] / T[8], 2)}, flagged {got} (want {want})")
    check("P2", "divergence detector: |s|^-1/2 and 1/s are flagged, ln, ln^2 and |s|^-0.2 are not", ok, "; ".join(rows))


PLANT = {(1, 0, 1): mp.mpf("-0.8"), (1, 0, 0): mp.mpf("0.3"), (0, 1, 0): mp.mpf("-0.5"), (1, 1, 0): mp.mpf("0.4"), (2, 0, 0): mp.mpf("0.25"),
         (2, 1, 1): mp.mpf("0.6"), (1, 1, 1): mp.mpf("0.7")}


def planted_sympy():
    """the planted series as a sympy expression in V, U and the symbol Lv = ln|V|; returns (expr, dV, dU)"""
    V, U, Lv = sp.symbols("V U Lv")
    expr = sum(sp.Rational(str(c)) * V ** i * U ** j * Lv ** k for (i, j, k), c in PLANT.items())
    dV = sp.diff(expr, V) + sp.diff(expr, Lv) / V
    dU = sp.diff(expr, U)
    return V, U, Lv, dV, dU


def plant_P3():
    th = dict(PLANT)
    A, B, BV, CU = read_AB(th)
    q, f10, f01 = PLANT[(1, 0, 1)], PLANT[(1, 0, 0)], PLANT[(0, 1, 0)]
    wantAB = (SQ2 * q, SQ2 * (f10 + q + f01), SQ2 * (f10 + q), SQ2 * f01)
    dAB = max(abs(x - y) for x, y in zip((A, B, BV, CU), wantAB))
    V, U, Lv, dV, dU = planted_sympy()
    s = sp.Symbol("s", positive=True)
    a = sp.Rational(1, 1000)
    out = {"E1": 0, "E2": 0}
    for sign in (1, -1):
        sb = {V: sign * s, U: -sign * s, Lv: sp.log(s)}
        dv, du = dV.subs(sb), dU.subs(sb)
        out["E1"] += sp.integrate(sp.expand(2 * (dv + du) ** 2), (s, 0, a))
        out["E2"] += sp.integrate(sp.expand((1 + 2 * s ** 2) * 2 * (dv ** 2 + du ** 2)), (s, 0, a))
    out = {k: mp.mpf(sp.N(v, 45)) for k, v in out.items()}
    am = mp.mpf(1) / 1000
    wc = [mp.mpf(1), mp.mpf(2)]
    e1x, e2x = E1_exact(th, am), E2_exact(th, wc, am)
    e1q, e2q = E1_quad(th, am), E2_quad(th, lambda p: 1 + 2 * p, am)
    d = max(rel(e1x, out["E1"]), rel(e1q, out["E1"]), rel(e2x, out["E2"]), rel(e2q, out["E2"]))
    ok = dAB < mp.mpf(10) ** -14 and d < mp.mpf(10) ** -12
    check("P3", "planted series through the series -> slice code: A, B, B_V, C_U and E1, E2 (weight 1 + 2 s^2) at a = 1e-3 by exact antiderivative, by quadrature of the numerical derivative, and by sympy",
          ok, f"reading error {fm(dAB, 2)}; E1 {fm(out['E1'], 8)}, E2 {fm(out['E2'], 8)}; worst relative difference {fm(d, 2)}")


def plant_P4():
    th = dict(PLANT)
    V, U, Lv, dV, dU = planted_sympy()
    e, u = sp.symbols("e u", positive=True)
    u0 = sp.Rational(1, 20)
    rfun = lambda Pi: mp.sqrt(1 + 3 * Pi)  # noqa: E731
    ok, rows = True, []
    for eps, se in ((mp.mpf(10) ** -3, sp.Rational(1, 1000)), (mp.mpf(10) ** -6, sp.Rational(1, 10 ** 6))):
        ex = 2 * (1 - 3 * V * U) * dU ** 2
        ex = ex.subs({V: se, Lv: sp.log(se)})
        exact = mp.mpf(sp.N(sp.integrate(sp.expand(ex), (U, -u0, u0)), 45))
        val = FV_quad(th, rfun, eps, mp.mpf(1) / 20)
        d = rel(val, exact)
        ok &= d < mp.mpf(10) ** -12
        rows.append(f"eps={fm(eps, 1)}: {fm(d, 2)}")
    F0x = FV0_exact(th, [mp.mpf(1)], mp.mpf(1) / 20)
    F0 = (SQ2 * PLANT[(0, 1, 0)]) ** 2 * 2 * mp.mpf(1) / 20
    okL = rel(F0x, F0) < mp.mpf(10) ** -14
    ex = (2 * (1 - 3 * V * U) * dU ** 2).subs({V: e, Lv: sp.log(e)})
    full = sp.expand(sp.integrate(sp.expand(ex), (U, -u0, u0)))
    coeff = sp.expand(full).coeff(e, 1).coeff(sp.log(e), 1)
    coeff1 = sp.expand(full).coeff(e, 1).coeff(sp.log(e), 0)
    eps_v = mp.mpf(10) ** -9
    dev = FV_quad(th, rfun, eps_v, mp.mpf(1) / 20) - F0x
    cl = mp.mpf(sp.N(coeff, 40)) * eps_v * mp.log(eps_v) + mp.mpf(sp.N(coeff1, 40)) * eps_v
    okE = coeff != 0 and abs(dev - cl) / abs(dev) < mp.mpf(10) ** -6
    check("P4", "planted flux through V = eps (weight 1 + 3 Pi): quadrature against sympy at eps = 1e-3, 1e-6 (1e-12); the limit F_V(0) polynomial; the first-order terms (c1 eps ln eps + c2 eps) at eps = 1e-9 (1e-6)",
          ok and okL and okE, "; ".join(rows) + f"; F_V(0) {fm(F0x, 8)}; c1 {sp.N(coeff, 8)}, c2 {sp.N(coeff1, 8)}; deviation {fm(dev, 5)} against {fm(cl, 5)}")


def run_plant():
    for fn in (plant_P1, plant_P2, plant_P3, plant_P4):
        fn()


# ----------------------------------------------------------------------------------------------------------------------
# series: R1 - R9 on #321's solution
# ----------------------------------------------------------------------------------------------------------------------
def load_solution():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import log_at_S as L
    L.MUT = None
    L.ONLY = None
    t = time.time()
    P = L.Problem(1, NDEG, 1, L.get_ops())
    res = L.log_solve(P, L.F3, "VR")
    if not res["consistent"]:
        raise SystemExit("the log system with Y = V R is inconsistent")
    kap = 2 / mp.pi
    cache = {}

    def num(x):
        key = str(x)
        if key not in cache:
            ex = L.DOM.to_sympy(x)
            cache[key] = mp.mpf(0) if ex == 0 else sp.lambdify(L.KAP, ex, "mpmath")(kap)
        return cache[key]

    cols = res["cols"]
    fields = {}
    for n, (f, i, j, k) in enumerate(cols):
        fields.setdefault(f, []).append((n, i, j, k))
    xp = {f: {(i, j, k): num(res["xp"][n]) for n, i, j, k in lst if res["xp"][n] != L.DOM.zero} for f, lst in fields.items()}
    nb = []
    for row in res["Nb"].values():
        vec = {}
        for f, lst in fields.items():
            for n, i, j, k in lst:
                v = row.get(n)
                if v is not None and v != L.DOM.zero:
                    vec.setdefault(f, {})[(i, j, k)] = num(v)
        nb.append(vec)
    for vec in nb:
        mx = max(abs(c) for f in vec.values() for c in f.values())
        for f in vec:
            vec[f] = {key: c / mx for key, c in vec[f].items()}
    bg = {"r": [num(x) for x in P.bg["r"]], "Om": [num(x) for x in P.bg["Om"]]}
    info(f"exact solve of #321's system: N = {NDEG}, nullity {res['nullity']}, {len(cols)} unknowns, {time.time() - t:.0f} s")
    return xp, nb, bg, kap


def scale_logs(ser, c):
    return {key: (v * c if key[2] > 0 else v) for key, v in ser.items()}


def log_terms_table(xp, nb):
    rows = []
    for f in ("dr", "dOm", "dth"):
        lo_p = min([i + j for (i, j, k) in xp.get(f, {}) if k > 0], default=None)
        lo_n = min([i + j for v in nb for (i, j, k) in v.get(f, {}) if k > 0], default=None)
        v0 = [(i, j) for (i, j, k) in xp.get(f, {}) if k > 0 and i + j == lo_p] if lo_p is not None else []
        rows.append(f"{f}: lowest log degree {lo_p} in the particular solution {v0}, {lo_n} over the null vectors")
    return rows


def run_series():
    xp, nb, bg, kap = load_solution()
    th = dict(xp["dth"])
    nbth = [dict(v.get("dth", {})) for v in nb]
    if MUT == "qseries":
        th = scale_logs(th, mp.mpf("1.01"))
        nbth = [scale_logs(v, mp.mpf("1.01")) for v in nbth]
    if MUT == "logV0":
        th = ser_add(th, {(0, 2, 1): mp.mpf(1)})
    qA = mp.mpf("1.01") if MUT == "qscale" else mp.mpf(1)
    bsc = mp.mpf("1.01") if MUT == "bscale" else mp.mpf(1)
    A_claim = -(mp.pi / SQ2) * qA
    rc, Om = bg["r"], bg["Om"]
    rfun = lambda Pi: horner(rc, Pi)  # noqa: E731
    Omfun = lambda Pi: horner(Om, Pi) * (2 if MUT == "omega" else 1)  # noqa: E731
    wfun = lambda Pi: rfun(Pi) ** 2 / mp.sqrt(2 * Omfun(Pi))  # noqa: E731
    wc = mp.taylor(wfun, 0, 6)
    w0 = mp.sqrt(kap / 2)
    A, B, BV, CU = read_AB(th)
    info(f"slice constants of the particular solution: A = {fm(A, 12)} (claimed {fm(A_claim, 12)}), B = {fm(B, 8)}, B_V = {fm(BV, 8)}, C_U = {fm(CU, 8)}; w(0) = {fm(wc[0], 10)} (closed form {fm(w0, 10)})")
    # R1
    check("R1", "coefficient of ln|s| in d_N dphi along the slice, from the exact solution, equals -(pi/sqrt2) c2", rel(A, A_claim) < mp.mpf(10) ** -12, f"{fm(A, 14)} against {fm(A_claim, 14)}, relative {fm(rel(A, A_claim), 2)}")
    # R2
    worst = mp.mpf(0)
    rows = []
    for a in (mp.mpf(10) ** -2, mp.mpf(10) ** -4):
        ex, qd = E1_exact(th, a), E1_quad(th, a)
        d = rel(qd, ex)
        worst = max(worst, d)
        rows.append(f"a={fm(a, 1)}: E1 {fm(ex, 10)} vs {fm(qd, 10)} ({fm(d, 2)})")
    check("R2", "E1 of the series by the exact antiderivative and by quadrature of the numerical-derivative evaluator", worst < mp.mpf(10) ** -12, "; ".join(rows))
    # R3
    devs, ok, rows = {}, True, []
    for a in (mp.mpf(10) ** -4, mp.mpf(10) ** -5, mp.mpf(10) ** -6):
        cf = leading_E1(A_claim, B * bsc, a)
        qd = E1_quad(th, a)
        devs[a] = rel(qd, cf)
        rows.append(f"a={fm(a, 1)}: closed form {fm(cf, 10)}, series {fm(qd, 10)}, relative difference {fm(devs[a], 3)}")
    a5, a6, a4 = mp.mpf(10) ** -5, mp.mpf(10) ** -6, mp.mpf(10) ** -4
    ok = devs[a5] < mp.mpf(10) ** -6 and devs[a6] < mp.mpf(10) ** -6
    ratio = devs[a5] / devs[a6] if devs[a6] != 0 else mp.inf
    okr = 30 < ratio < 300
    check("R3", "the closed form of E1 (A = -(pi/sqrt2) c2, B from the series) against the series integral, a = 1e-5, 1e-6", ok and okr, "; ".join(rows) + f"; ratio of differences 1e-5 / 1e-6 = {fm(ratio, 4)} (a^2 scaling: 100)")
    # R4
    rng = random.Random(328)
    Bs, ok, rows = [], True, []
    for t in range(6):
        w = [rng.randint(-3, 3) for _ in nbth]
        comb = dict(th)
        for wi, v in zip(w, nbth):
            if wi:
                comb = ser_add(comb, v, wi)
        Ac, Bc, _, _ = read_AB(comb)
        cf = leading_E1(A_claim, Bc * bsc, a5)
        qd = E1_quad(comb, a5)
        d = rel(qd, cf)
        okA = rel(Ac, A_claim) < mp.mpf(10) ** -12
        ok &= okA and d < mp.mpf(10) ** -6
        Bs.append(Bc)
        rows.append(f"#{t}: A rel {fm(rel(Ac, A_claim), 2)}, B {fm(Bc, 6)}, E1(1e-5) {fm(qd, 8)}, closed form diff {fm(d, 2)}")
    spread = max(Bs) - min(Bs)
    oks = spread > mp.mpf(1) / 1000 * abs(A_claim)
    check("R4", "6 random combinations of #321's null vectors added: A unchanged, E1 closed form with its own B, and B differs between them", ok and oks, "; ".join(rows) + f"; spread of B {fm(spread, 4)}")
    # R5
    ok, rows = True, []
    for a in (mp.mpf(10) ** -5, mp.mpf(10) ** -6):
        cf = leading_E2(A_claim, BV * bsc, CU, w0, a)
        qd = E2_quad(th, wfun, a)
        d = rel(qd, cf)
        ok &= d < mp.mpf(10) ** -6
        rows.append(f"a={fm(a, 1)}: closed form {fm(cf, 10)}, series {fm(qd, 10)}, difference {fm(d, 3)}")
    check("R5", "the closed form of E2 (w0 from the background, B_V, C_U from the series) against the series integral, a = 1e-5, 1e-6", ok, "; ".join(rows))
    # R6
    u = mp.mpf(1) / 20
    bad = []
    for name, ser in [("particular", th)] + [(f"null{n}", v) for n, v in enumerate(nbth)] + [("particular dr", xp.get("dr", {}))] + [(f"null{n} dr", v.get("dr", {})) for n, v in enumerate(nb)]:
        for (i, j, k), c in ser.items():
            if k > 0 and i == 0:
                bad.append((name, i, j))
    try:
        F0 = FV0_exact(th, rc, u)
        okx, rows, fl = True, [], {}
        for e in range(3, 12):
            eps = mp.mpf(10) ** -e
            fl[e] = FV_quad(th, rfun, eps, u)
            dx = rel(fl[e], FV_exact(th, rc, eps, u))
            okx &= dx < mp.mpf(10) ** -12
            rows.append(f"1e-{e}: {fm(fl[e], 3)}")
        dec = all(fl[e + 1] < fl[e] for e in range(8, 11))
        ok = okx and dec and abs(F0) < mp.mpf(10) ** -30 and abs(fl[10] - F0) < mp.mpf(10) ** -6 and abs(fl[11] - F0) < mp.mpf(10) ** -6
        f21, g21 = th.get((2, 1, 0), mp.mpf(0)), th.get((2, 1, 1), mp.mpf(0))
        info("leading term of F_V(eps) in the particular solution, 4 u eps^4 (f21 + g21 ln eps)^2 (f21 = %s, g21 = %s; no bar): ratio F_V / leading at eps = 1e-3, 1e-6, 1e-9: %s" % (
            fm(f21, 6), fm(g21, 6), ", ".join(fm(fl[e] / (4 * u * mp.mpf(10) ** (-4 * e) * (f21 + g21 * mp.log(mp.mpf(10) ** -e)) ** 2), 8) for e in (3, 6, 9))))
        check("R6", "particular solution: flux through V = eps tends to the closed polynomial F_V(0) (= 0: no data on H-), quadrature = exact polynomial to 1e-12 at 9 values, falling, |F_V - F_V(0)| < 1e-6 at 1e-10, 1e-11",
              ok, f"F_V(0) = {fm(F0, 3)}; F_V(eps) per c2^2 (u = 0.05): " + ", ".join(rows))
    except Diverges as ex:
        check("R6", "particular solution: flux through V = eps", False, f"F_V(0) does not exist: {ex}")
    h0 = {}
    for n, v in enumerate(nbth):
        js = sorted(j for (i, j, k) in v if i == 0 and k == 0)
        if js:
            h0[n] = js
    info("terms of delta-theta on V = 0 (data on H-) in the particular solution: %s; in the %d null vectors: %s" % (
        sorted(j for (i, j, k) in th if i == 0), len(nbth), "; ".join(f"null{n}: U^{js}" for n, js in h0.items())))
    ok, rows, F0s = True, [], []
    rng6 = random.Random(3280)
    for t in range(6):
        w = [rng6.randint(-3, 3) for _ in nbth]
        comb = dict(th)
        for wi, v in zip(w, nbth):
            if wi:
                comb = ser_add(comb, v, wi)
        try:
            F0c = FV0_exact(comb, rc, u)
        except Diverges as ex:
            ok = False
            rows.append(f"#{t}: {ex}")
            continue
        dv = [abs(FV_quad(comb, rfun, mp.mpf(10) ** -e, u) - F0c) for e in (9, 10, 11)]
        ok &= dv[2] < mp.mpf(10) ** -6 and dv[1] < mp.mpf(10) ** -6 and dv[2] < dv[1] < dv[0]
        F0s.append(F0c)
        rows.append(f"#{t}: F_V(0) {fm(F0c, 5)}, deviations at 1e-9, 1e-10, 1e-11: {fm(dv[0], 2)}, {fm(dv[1], 2)}, {fm(dv[2], 2)}")
    okn = max(F0s, default=0) > mp.mpf(1) / 1000
    check("R6b", "6 random combinations of null vectors (data on H- from a translation of V, which moves S): the flux through V = eps tends to the closed F_V(0) > 0 (at least one combination > 1e-3), deviations < 1e-6 at 1e-10, 1e-11 and falling",
          ok and okn, "; ".join(rows))
    # R7
    ok, rows = True, []
    for a in (mp.mpf(10) ** -9, mp.mpf(10) ** -10):
        cf = leading_FU(A_claim, BV * bsc, a)
        qd = FU_quad(th, rfun, a)
        d = rel(qd, cf)
        ok &= d < mp.mpf(10) ** -6
        rows.append(f"a={fm(a, 1)}: closed form {fm(cf, 10)}, series {fm(qd, 10)}, difference {fm(d, 3)}")
    check("R7", "the closed form of the flux through H+ (U = 0, 0 < V < a) against the series integral, a = 1e-9, 1e-10", ok, "; ".join(rows))
    # R8
    fN = lp_scale(on_slice(ser_add(d_V(th), d_U(th))), SQ2)
    f2nd = lp_mul(lp_diff(fN), lp_diff(fN))
    f2nd_fn = lambda s: lp_eval(f2nd, s)  # noqa: E731
    fVs = lp_scale(on_slice(d_V(th)), SQ2)
    fUs = lp_scale(on_slice(d_U(th)), SQ2)
    e1_dens = lp_mul(fN, fN)
    e2_dens = lp_mul(wser_to_lp(wc), lp_add(lp_mul(fVs, fVs), lp_mul(fUs, fUs)))
    flag2 = flagged(f2nd_fn)
    flag1 = flagged(lambda s: lp_eval(e1_dens, s))
    flagE2 = flagged(lambda s: lp_eval(e2_dens, s))
    Tk = tails(f2nd_fn, 10, 10)[10]
    pred = 18 * A_claim ** 2 * mp.mpf(10) ** 10
    dT = rel(Tk, pred)
    check("R8", "the second-order integrand (d/ds d_N dphi)^2 is flagged divergent with decade integral 18 A^2 10^k (1e-3 at k = 10); the E1 and E2 integrands are not flagged",
          flag2 and not flag1 and not flagE2 and dT < mp.mpf(1) / 1000, f"flagged: second-order {flag2}, E1 {flag1}, E2 {flagE2}; T_10 = {fm(Tk, 8)} against {fm(pred, 8)} ({fm(dT, 2)})")
    # R9
    tab = log_terms_table(xp, nb)
    for r in tab:
        info(r)
    check("R9", "no V^0 U^j ln V term in delta-theta or delta-r, in the particular solution or any null vector", not bad, f"found: {bad[:4]}" if bad else "none found; d_U dphi is finite on V = 0")


# ----------------------------------------------------------------------------------------------------------------------
MUTATIONS = {
    "qscale": ("series", {"R1", "R3", "R4", "R5", "R7", "R8"}),
    "qseries": ("series", {"R1", "R3", "R4", "R5", "R7", "R8"}),
    "bscale": ("series", {"R3", "R4", "R5", "R7"}),
    "gl": ("plant,series", {"P1", "P3", "R2", "R3", "R4", "R5", "R7"}),
    "half": ("series", {"R5"}),
    "omega": ("series", {"R5"}),
    "swapuv": ("plant,series", {"P4", "R6", "R6b"}),
    "detect": ("plant,series", {"P2", "R8"}),
    "logV0": ("series", {"R6", "R6b", "R9"}),
    "rweight": ("plant", {"P4"}),
}


def report_mutations(raw, prefix):
    good = 0
    for name, (cmds, decl) in MUTATIONS.items():
        fired = set()
        found = []
        for cmd in cmds.split(","):
            fn = os.path.join(raw, f"{prefix}{name}_{cmd}.log")
            if not os.path.exists(fn):
                continue
            found.append(cmd)
            for line in open(fn):
                m = re.match(r"\[FAIL\] (\w+):", line)
                if m:
                    fired.add(m.group(1))
        ok = bool(found) and len(found) == len(cmds.split(",")) and fired == decl
        good += ok
        print(f"{name:8s} ({cmds}): fired {','.join(sorted(fired)) or '-'}; declared {','.join(sorted(decl))}: {'equal' if ok else 'DIFFERENT'}")
    print(f"{good} of {len(MUTATIONS)} fired sets equal the declared ones")


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "mutations":
        report_mutations(ARGS[1], ARGS[2])
        return
    if MUT is not None and (MUT not in MUTATIONS or cmd not in MUTATIONS[MUT][0].split(",")):
        sys.exit(f"mutation {MUT} is not declared for {cmd}")
    if cmd == "plant":
        run_plant()
    elif cmd == "series":
        run_series()
    else:
        sys.exit(__doc__)
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - len(bad)} pass; failed: {bad}; mutation {MUT}; {time.time() - T0:.0f} s", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
