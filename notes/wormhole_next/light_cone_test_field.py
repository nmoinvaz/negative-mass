#!/usr/bin/env python3
"""Does the light cone select mu for the test field with dc = 0? The outer transport of choptuik-large-d's
Proposition 3 carried to a test field psi (sympy, mpmath).

n = D - 2, eps = 1/n, h = sqrt(eps), x the self-similar radius, theta = omega tau, and a perturbation
e^{mu tau} f(theta) so that d_tau -> mu + omega d_theta. With G = (n-1) c (b-1) the exact equations
(choptuik-large-d README, hp/src/model.rs) are
    E1  x c_x = G                                    E2  x b_x = b (p^2 + m^2) - (n-1) b (b-1)
    E3  x (x-c) p_x + x d_tau p = G p - c p + (n/2) c (p+m)
    E4  x (x+c) m_x + x d_tau m = -G m + c m - (n/2) c (p+m)
The test field obeys E3, E4 on the frozen background (c, b); E1, E2 take nothing from it at linear order
(delta b = delta c = 0). The full linearization (CLD's Proposition 3) keeps delta b, delta c.

Background (Proposition 1): p = h x F(theta), m = -p + h^3 m3, c = 1 - h^2 F^2 (1-x^2) + h^4 c2,
b = 1 + 2 h^4 x^2 F^2 + h^6 b3 (m3, c2, b3 unknown). Perturbation: e^{-n Phi} (A + eps a1 + eps^2 a2) for p and
(B + eps b1 + eps^2 b2) for m, delta b = h^3 beta + h^5 beta2, delta c = h^3 gamma + h^5 gamma2.

Parts (--parts=A,F,N,D). A failing check exits 1; --mutate=NAME[,NAME] breaks a check once on purpose (the
declared effects are in the raw folder's README, written before the runs).
  A  CLD's Proposition 3 through code of my own, on both fields, mu symbolic
       R0 background E1, E2 to O(eps), c(1) = 1          R1 leading roots {0, 1/(x(1-x^2))}, matrix singular
       R2 null vector B = A (1-x)/(1+x)                   R3 half-integer orders vanish
       R4 delta b, delta c fixed (full field)             R5 order-1 combination = -2/(1+x) x transport target
       R6 beta, gamma absent from R5 (full field)         R7 closed form along characteristics, round trip
  F  exact Frobenius exponent of E3 at x = 1 against the closed form's exponent, through O(1)
  N  order eps^-1 (h^4): the solvability equation of the test field and what the full linearization adds
  D  F = 0: C(n,s) through my own ODE and Frobenius matching against CLD's Gamma form, the zero and pole
     set, the shape of the transport mode against the exact fast branch
Mutations: phi nexp dcord bgc char mux frob null dc cwrong ode ode2 lowdps.

    python3 light_cone_test_field.py [--parts=A,F,N,D] [--mutate=...] [--cld PATH] [--stop SECONDS]
"""
import argparse
import os
import random
import re
import signal
import subprocess
import sys
import time
from types import SimpleNamespace

import mpmath
import numpy
import sympy as sp
from sympy.core.function import AppliedUndef

ap = argparse.ArgumentParser()
ap.add_argument("--parts", default="A,F,N,D")
ap.add_argument("--mutate", default="")
ap.add_argument("--cld", default=os.path.expanduser("~/Source/negative-mass-i363-cld"))
ap.add_argument("--stop", type=int, default=1200, help="wall seconds allowed for the h^4 expansion")
args = ap.parse_args()
PARTS = set(args.parts.split(","))
MUT = set(filter(None, args.mutate.split(",")))
KNOWN = {"phi", "nexp", "dcord", "bgc", "char", "mux", "frob", "null", "dc", "cwrong", "ode", "ode2", "lowdps"}
if MUT - KNOWN:
    sys.exit(f"unknown mutation {sorted(MUT - KNOWN)}")
FAILS = []


def say(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    say(f"  {name}: {'PASS' if ok else 'FAIL'} {detail}")
    if not ok:
        FAILS.append(name)


x = sp.symbols("x", positive=True)
th, w = sp.symbols("theta omega", real=True)
h = sp.symbols("h", positive=True)
mu = sp.symbols("mu", real=True)
n = 1 / h**2
F = sp.Function("F")(th)
A, B, a1, b1, a2, b2, be, ga, be2, ga2, m3, c2, b3 = (
    sp.Function(s)(x, th) for s in "A B a1 b1 a2 b2 beta gamma beta2 gamma2 m3 c2 b3".split())
PP = sp.Symbol("PP")
PHIP = 1 / (x * (1 - x**2))
if "phi" in MUT:
    PHIP = 1 / (x * (1 + x**2))
GAP = PP * (1 - h**2) if "nexp" in MUT else PP
KAP = -2 / (1 + x)


def flat(e):
    """replace each undefined function and derivative by a plain symbol, so cancel decides zero"""
    e = sp.sympify(e).doit()
    rep = {}
    for d in e.atoms(sp.Derivative):
        if isinstance(d.expr, AppliedUndef):
            tag = "".join(str(v)[0] * c for v, c in d.variable_count)
            rep[d] = sp.Symbol(f"{d.expr.func.__name__}_{tag}")
    e = e.xreplace(rep)
    return e.xreplace({f: sp.Symbol(f.func.__name__) for f in e.atoms(AppliedUndef)})


def red(e):
    return sp.cancel(sp.together(flat(e)))


def zero(e):
    return red(e) == 0


def dep(e, name):
    """does e (after cancellation) depend on the function called name or its derivatives"""
    return any(re.fullmatch(name + r"(_[xt]+)?", s.name) for s in red(e).free_symbols)


def Tgt(f):
    """transport target: x(1-x^2) f_x - 2 x^2 (mu f + omega f_theta) - (1 + x - 2 x^2 F^2) f"""
    return (x * (1 - x**2) * sp.diff(f, x) - 2 * x**2 * (mu * f + w * sp.diff(f, th))
            - (1 + x - 2 * x**2 * F**2) * f)


def build(field):
    p0 = h * x * F
    m0 = -h * x * F + h**3 * m3
    c0 = 1 - (2 if "bgc" in MUT else 1) * h**2 * F**2 * (1 - x**2) + h**4 * c2
    b0 = 1 + 2 * h**4 * x**2 * F**2 + h**6 * b3
    G0 = (n - 1) * c0 * (b0 - 1)

    def Dx(f):
        return sp.diff(f, x) - n * GAP * f

    def Dt(f):
        return (0 if "mux" in MUT else mu) * f + w * sp.diff(f, th)

    dpp = A + h**2 * a1 + h**4 * a2
    dmm = B + h**2 * b1 + h**4 * b2
    if field == "test":
        dbb = dcc = sp.Integer(0)
    elif "dcord" in MUT:
        dbb, dcc = h * be, h * ga
    else:
        dbb, dcc = h**3 * be + h**5 * be2, h**3 * ga + h**5 * ga2
    dG = (n - 1) * (dcc * (b0 - 1) + c0 * dbb)
    L1 = x * Dx(dcc) - (n - 1) * (dcc * (b0 - 1) + c0 * dbb)
    L2 = (x * Dx(dbb) - dbb * (p0**2 + m0**2) - 2 * b0 * (p0 * dpp + m0 * dmm)
          + (n - 1) * dbb * (2 * b0 - 1))
    L3 = (x * (x - c0) * Dx(dpp) - x * dcc * sp.diff(p0, x) + x * Dt(dpp)
          - (dG * p0 + G0 * dpp) + dcc * p0 + c0 * dpp - (n / 2) * dcc * (p0 + m0) - (n / 2) * c0 * (dpp + dmm))
    L4 = (x * (x + c0) * Dx(dmm) + x * dcc * sp.diff(m0, x) + x * Dt(dmm)
          + (dG * m0 + G0 * dmm) - dcc * m0 - c0 * dmm + (n / 2) * dcc * (p0 + m0) + (n / 2) * c0 * (dpp + dmm))
    return SimpleNamespace(field=field, p0=p0, m0=m0, c0=c0, b0=b0, G0=G0, L1=L1, L2=L2, L3=L3, L4=L4)


def orders(expr, shift, kmax):
    """coefficients of h^k in expr * h^shift for k <= kmax"""
    e = sp.expand(sp.expand(expr) * h**shift)
    out = {}
    for key, c in sp.collect(e, h, evaluate=False).items():
        k = 0 if key == 1 else key.as_base_exp()[1]
        if k <= kmax:
            out[int(k)] = sp.expand(c.subs(PP, PHIP))
    return out


def with_orders(bs, kmax):
    bs.O3 = orders(bs.L3, 2, kmax)
    bs.O4 = orders(bs.L4, 2, kmax)
    return bs


def part_A(bs):
    say(f"\nA  Proposition 3 through my own code, field={bs.field}, mu symbolic")
    E1b = x * sp.diff(bs.c0, x) - bs.G0
    E2b = x * sp.diff(bs.b0, x) - bs.b0 * (bs.p0**2 + bs.m0**2) + (n - 1) * bs.b0 * (bs.b0 - 1)
    o1, o2 = orders(E1b, 0, 4), orders(E2b, 0, 4)
    say(f"  E1 residual orders present (<= h^4): {sorted(k for k, v in o1.items() if not zero(v))}; "
        f"E2: {sorted(k for k, v in o2.items() if not zero(v))}")
    check("R0 E1 and E2 residuals vanish through h^2",
          all(zero(o1.get(k, 0)) and zero(o2.get(k, 0)) for k in (0, 1, 2)))
    check("R0 c(1) = 1", zero(bs.c0.subs(x, 1) - 1 - h**4 * c2.subs(x, 1)))

    O3, O4 = bs.O3, bs.O4
    P = sp.symbols("P")
    lead3 = -x * (x - 1) * P * A - sp.Rational(1, 2) * (A + B)
    lead4 = -x * (x + 1) * P * B + sp.Rational(1, 2) * (A + B)
    det = sp.factor(sp.Matrix([[sp.diff(lead3, A), sp.diff(lead3, B)], [sp.diff(lead4, A), sp.diff(lead4, B)]]).det())
    roots = sp.solve(det, P)
    say(f"  leading determinant in P = Phi': {det}; roots {roots}")
    check("R1 roots are 0 and 1/(x(1-x^2))",
          set(sp.simplify(r) for r in roots) == {0, sp.simplify(1 / (x * (1 - x**2)))})
    M = sp.Matrix([[sp.diff(O3[0], A), sp.diff(O3[0], B)], [sp.diff(O4[0], A), sp.diff(O4[0], B)]])
    check("R1 the leading matrix used is singular", zero(M.det()), f"(det = {sp.simplify(M.det())})")
    sol = sp.solve([O3[0], O4[0]], [B], dict=True)
    Bsol = sol[0][B] if sol else None
    say(f"  leading null vector: B = {Bsol}")
    check("R2 B = A (1-x)/(1+x)", Bsol is not None and zero(Bsol - A * (1 - x) / (1 + x)))
    odd = [O3.get(k, 0) for k in (1, 3)] + [O4.get(k, 0) for k in (1, 3)]
    check("R3 odd orders of h^2 E3, h^2 E4 vanish", all(zero(v) for v in odd))

    out = None
    if bs.field == "full":
        L1o, L2o = orders(bs.L1, -1, 4), orders(bs.L2, -1, 4)
        lo, lo2 = min(L1o), min(L2o)
        say(f"  delta b, delta c: E1 lowest order h^{lo + 1}, E2 lowest order h^{lo2 + 1}")
        bsol = sp.solve(L2o[lo2].subs(B, A * (1 - x) / (1 + x)).doit(), be)
        gsol = sp.solve(L1o[lo].subs(be, bsol[0]), ga) if bsol else []
        say(f"  beta = {bsol}, gamma = {gsol}")
        check("R4 E1, E2 start at the order of delta b, delta c, no lower forcing", lo == 0 and lo2 == 0,
              f"(lowest shifted orders {lo}, {lo2})")
        check("R4 beta and gamma are fixed", len(bsol) == 1 and len(gsol) == 1)
        out = (bsol[0], gsol[0]) if bsol and gsol else None

    S1 = ((1 + x) * O3[2] - (1 - x) * O4[2]).subs(B, A * (1 - x) / (1 + x)).doit()
    say("  depends on a1, b1, beta, gamma, m3, c2, b3: "
        + str({s: dep(S1, s) for s in ("a1", "b1", "beta", "gamma", "m3", "c2", "b3")}))
    check("R5 a1 and b1 absent", not (dep(S1, "a1") or dep(S1, "b1")))
    say(f"  combination / target = {sp.factor(red(S1 / Tgt(A)))}")
    check("R5 combination = -2/(1+x) x transport target", zero(S1 - KAP * Tgt(A)))
    check("R5 background corrections m3, c2, b3 absent", not any(dep(S1, s) for s in ("m3", "c2", "b3")))
    if bs.field == "full":
        check("R6 beta, gamma absent from the h^2 combination", not (dep(S1, "beta") or dep(S1, "gamma")))
        S2 = (1 + x) * O3[4] - (1 - x) * O4[4]
        say(f"  beta, gamma first appear at h^4 of the combination: {dep(S2, 'beta') or dep(S2, 'gamma')}")
    return out


def part_A_closed():
    say("\nA  closed form along characteristics (field independent)")
    th0 = sp.Symbol("theta0", real=True)
    aa, kk = sp.symbols("a k")
    Ag = x**aa * sp.exp(kk * th)
    curve = th0 + w * sp.log(1 - x**2)
    along = x * (1 - x**2) * sp.diff(Ag.subs(th, curve), x)
    opAg = (x * (1 - x**2) * sp.diff(Ag, x) - 2 * w * x**2 * sp.diff(Ag, th)).subs(th, curve)
    r7a = sp.simplify(along - opAg)
    say(f"  R7a chain-rule residual on x^a e^(k theta): {r7a}")
    check("R7a transport operator = x(1-x^2) d/dx on theta = theta0 + omega ln(1-x^2)", r7a == 0)
    Q, Ft2 = sp.Function("Q")(x), sp.Function("Ft2")(x)
    Atil = x / (1 - x) * (1 - x**2)**(-mu) * sp.exp(-Q)
    r7b = x * (1 - x**2) * sp.diff(Atil, x) - 2 * x**2 * mu * Atil - (1 + x - 2 * x**2 * Ft2) * Atil
    r7b = sp.simplify(sp.powsimp(sp.expand((r7b / Atil).subs(sp.Derivative(Q, x), 2 * x * Ft2 / (1 - x**2))),
                                 force=True))
    say(f"  R7b ODE residual with Q' = 2 x F^2/(1-x^2): {r7b}")
    check("R7b closed form solves the characteristic ODE", r7b == 0)

    mpmath.mp.dps = 30
    sgn = 1 if "char" in MUT else -1
    Fn = lambda q: 1 + mpmath.mpf("0.3") * mpmath.cos(q) + mpmath.mpf("0.2") * mpmath.sin(2 * q)
    A0n = lambda q: 1 + mpmath.mpf("0.5") * mpmath.cos(q)
    wn, mun = mpmath.mpf("3.82"), mpmath.mpf("0.37")

    def Anum(xx, tt):
        t0 = tt + sgn * wn * mpmath.log(1 - xx**2)
        Jn = mpmath.quad(lambda s: 2 * s * Fn(t0 + wn * mpmath.log(1 - s**2))**2 / (1 - s**2), [0, xx])
        return A0n(t0) * xx / (1 - xx) * (1 - xx**2)**(-mun) * mpmath.exp(-Jn)

    random.seed(363)
    worst = rt = 0
    for _ in range(4):
        xx, tt = mpmath.mpf(random.uniform(0.2, 0.8)), mpmath.mpf(random.uniform(0, 6))
        Ax = mpmath.diff(lambda q: Anum(q, tt), xx)
        At = mpmath.diff(lambda q: Anum(xx, q), tt)
        Av = Anum(xx, tt)
        res = xx * (1 - xx**2) * Ax - 2 * xx**2 * (mun * Av + wn * At) - (1 + xx - 2 * xx**2 * Fn(tt)**2) * Av
        worst = max(worst, abs(res / Av))
        # the map A0 -> A at fixed x inverted explicitly: multiplier and a pure shift of theta
        t0 = tt - wn * mpmath.log(1 - xx**2)
        Jn = mpmath.quad(lambda s: 2 * s * Fn(t0 + wn * mpmath.log(1 - s**2))**2 / (1 - s**2), [0, xx])
        mult = xx / (1 - xx) * (1 - xx**2)**(-mun) * mpmath.exp(-Jn)
        rt = max(rt, abs(Av / mult - A0n(t0)))
    say(f"  R7c worst |residual / A| over 4 points: {mpmath.nstr(worst, 3)}")
    check("R7c closed form solves the PDE numerically (< 1e-18)", worst < mpmath.mpf("1e-18"))
    say(f"  R7d worst |A / multiplier - A0(theta0)| over 4 points: {mpmath.nstr(rt, 3)}")
    check("R7d the map A0 -> A is inverted by the multiplier and the shift (< 1e-18)", rt < mpmath.mpf("1e-18"))


def part_F():
    say("\nF  exact Frobenius exponent of E3 at x = 1 against the closed form")
    u, Lam, s_, m0c, m1, p1 = sp.symbols("u Lambda s m0c m1 p1")
    F0, b31 = sp.symbols("F0 b31", positive=True)
    bs = build("test")
    cF = bs.c0.subs({c2: 0}).subs(F, F0).subs(x, 1 - u)
    k = -sp.diff(cF, u).subs(u, 0)
    g = bs.G0.subs({c2: 0, b3: b31}).subs(F, F0).subs(x, 1).doit()
    cc = (1 + k * u) if "frob" in MUT else (1 - k * u)
    xx = 1 - u
    f = 1 + p1 * u
    hm = m0c + m1 * u
    gg = g
    # E3 and E4 with p = u^Lam f, m = u^Lam hm; p_x = -p_u, divided by u^Lam
    R3 = (xx * (xx - cc) * (-(Lam * f / u + sp.diff(f, u))) + xx * s_ * f - gg * f + cc * f
          - (n / 2) * cc * (f + hm))
    R4 = (xx * (xx + cc) * (-(Lam * hm / u + sp.diff(hm, u))) + xx * s_ * hm + gg * hm - cc * hm
          + (n / 2) * cc * (f + hm))
    e3 = sp.expand(R3 * u)
    e4 = sp.expand(R4 * u)
    m0sol = sp.solve(e4.coeff(u, 0), m0c)
    say(f"  E4 at u^(Lam-1): m0 = {m0sol} (Lam != 0)")
    check("F2 m has no u^Lam term: E4 forces it to zero", m0sol == [0])
    m1sol = sp.solve(e4.subs(m0c, 0).coeff(u, 1), m1)
    say(f"  E4 at u^Lam: m1 = {m1sol}")
    check("F2 m = u^(Lam+1) m1 with m1 = n/(4(Lam+1)) at leading order in u",
          len(m1sol) == 1 and zero((m1sol[0] - n / (4 * (Lam + 1))).subs(F0, 0).subs(b31, 0)))
    ind = e3.subs(m0c, 0).coeff(u, 1)
    Lsol = sp.solve(ind, Lam)
    Lex = Lsol[0]
    say(f"  E3 indicial equation: {sp.simplify(ind)} = 0, Lambda = {sp.simplify(Lex)}")
    Lex_h = sp.series(sp.simplify(Lex), h, 0, 3).removeO()
    # closed form (F constant): exponent of (1-x) read off the logarithmic derivative
    t = sp.symbols("t", positive=True)
    J = sp.integrate(2 * t * F0**2 / (1 - t**2), (t, 0, x))
    Phi = sp.log(x) - sp.log(1 - x**2) / 2
    lnA = -n * Phi + sp.log(x / (1 - x)) - s_ * sp.log(1 - x**2) - J
    Lcl = sp.simplify(-sp.limit(sp.simplify((1 - x) * sp.diff(lnA, x)), x, 1, "-"))
    say(f"  closed-form exponent: {Lcl}")
    diff = sp.expand(sp.series(sp.expand(Lex_h - Lcl), h, 0, 3).removeO())
    low = min((sp.degree(term, h) if term.has(h) else 0) for term in sp.Add.make_args(diff)) if diff != 0 else 99
    say(f"  exact - closed form = {diff}")
    check("F1 exact exponent = closed-form exponent n/2 - 1 - s + F^2 through O(1), difference O(eps)",
          diff == 0 or low >= 2, f"(lowest power of h in the difference: {low})")
    check("F1 the O(1) term of the exact exponent is F0^2 - s - 1",
          zero(sp.expand(Lex_h - n / 2).coeff(h, 0) - (F0**2 - s_ - 1)))


class Stop(Exception):
    pass


def _alarm(*_):
    raise Stop()


def part_N():
    say("\nN  order eps^-1 (h^4) of the test field and of the full linearization")
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(args.stop)
    reached = "start"
    try:
        Ful = with_orders(build("full"), 4)
        bg = part_N_beta_gamma(Ful)
        reached = "full built"
        Tst = Ful if "dc" in MUT else with_orders(build("test"), 4)
        reached = "test built"
        part_N_core(Tst, Ful, bg)
    except Stop:
        say(f"  STOPPED at {args.stop} s of wall time, reached: {reached}")
        FAILS.append("N not finished")
    finally:
        signal.alarm(0)


def part_N_beta_gamma(Ful):
    L1o, L2o = orders(Ful.L1, -1, 1), orders(Ful.L2, -1, 1)
    bsol = sp.solve(L2o[0].subs(B, A * (1 - x) / (1 + x)).doit(), be)[0]
    gsol = sp.solve(L1o[0].subs(be, bsol), ga)[0]
    return bsol, gsol


def reduce_h2(bs):
    nullv = (1 + x) / (1 - x) if "null" in MUT else (1 - x) / (1 + x)
    Bn = A * (1 - x) / (1 + x)
    e3 = bs.O3[2].subs(B, Bn).doit()
    e4 = bs.O4[2].subs(B, Bn).doit()
    b1sol = sp.solve(e3, b1)[0]
    return Bn, nullv, e4, b1sol


def part_N_core(Tst, Ful, bg):
    t0 = time.time()
    Bn, nullv, e4_2, b1sol = reduce_h2(Tst)
    b1p = b1sol - nullv * a1
    check("N0 b1 = null vector x a1 + b1p(A): b1p free of a1", not dep(b1p, "a1"))
    r = sp.factor(red(e4_2.subs(b1, b1sol).doit() / Tgt(A)))
    say(f"  E4 at h^2 with b1 solved / transport target = {r}")
    check("N0 E4 at h^2 is the transport equation (ratio a function of x alone, non-zero)",
          r != 0 and r.free_symbols <= {x})

    def comb4(bs, b1s):
        c4 = ((1 + x) * bs.O3[4] - (1 - x) * bs.O4[4]).subs(B, Bn).doit()
        return c4.subs(b1, b1s).doit()

    ct = comb4(Tst, b1sol)
    say(f"  [{time.time() - t0:.0f} s] test field h^4 combination built")
    check("N1 a2, b2 absent from the h^4 combination", not (dep(ct, "a2") or dep(ct, "b2")))
    rem = ct - KAP * Tgt(a1)
    S4 = rem.subs(a1, 0).doit()
    check("N1 a1 enters only as kappa x transport operator on a1 (kappa = -2/(1+x))", zero(rem - S4))
    ax_coef = sp.diff(red(ct), sp.Symbol("a1_x"))
    say(f"  coefficient of a1_x: {sp.factor(ax_coef)}")
    check("N2 coefficient of a1_x is kappa x (1-x^2), non-zero on 0 < x < 1",
          zero(ax_coef - KAP * x * (1 - x**2)))
    say("  S (the a1-free part) depends on: "
        + str({s: dep(S4, s) for s in ("A", "F", "c2", "b3", "m3", "beta", "gamma", "beta2", "gamma2")}))

    cf = comb4(Ful, reduce_h2(Ful)[3])
    say(f"  [{time.time() - t0:.0f} s] full linearization h^4 combination built")
    check("N3a full and test fields give the same b1 at h^2", zero(reduce_h2(Ful)[3] - b1sol))
    cf_s = cf.subs({be: bg[0], ga: bg[1]}).doit()
    ct_s = ct.subs({be: bg[0], ga: bg[1]}).doit()
    d = sp.factor(red(cf_s - ct_s))
    say(f"  full - test at h^4 = {d}")
    check("N3 full minus test = 8 x^2 (1-x) F^2 A, exactly and non-zero",
          zero(cf_s - ct_s - 8 * x**2 * (1 - x) * F**2 * A) and d != 0)
    check("N3 the test field has no beta, gamma at h^4", not (dep(ct, "beta") or dep(ct, "gamma")))
    check("N3 beta2, gamma2 absent from the full h^4 combination", not (dep(cf_s, "beta2") or dep(cf_s, "gamma2")))
    check("N3 the full linearization has the same a1-structure",
          zero((cf_s - KAP * Tgt(a1)).subs(a1, 0).doit() - (cf_s - KAP * Tgt(a1))))
    say(f"  elapsed in part N: {time.time() - t0:.0f} s")


def part_D():
    say("\nD  F = 0: C(n,s) through my own ODE and Frobenius matching")
    mp = mpmath.mp
    mp.dps = 120
    nn, ss = sp.symbols("n s")
    P_, M_, y0, y1 = sp.symbols("P M y0 y1")
    csg = -1 if "ode" in MUT else 1
    cpl = (nn + 1) / 2 if "ode2" in MUT else nn / 2
    # exact E3, E4 at c = 1, G = 0 (the test field on the F = 0 background), solved for p', m'
    dP = (-P_ + cpl * (P_ + M_) - x * ss * P_) / (x * (x - 1))
    dM = (csg * M_ - cpl * (P_ + M_) - x * ss * M_) / (x * (x + 1))
    yp = sp.expand(dP - dM)
    al, be_ = sp.diff(yp, P_), sp.diff(yp, M_)
    ypp = sp.diff(al, x) * P_ + sp.diff(be_, x) * M_ + al * dP + be_ * dM
    Psol = (y1 + be_ * y0) / (al + be_)
    ypp = sp.cancel(ypp.subs({M_: P_ - y0}).subs(P_, Psol))
    f1, f2 = sp.cancel(sp.diff(ypp, y0)), sp.cancel(sp.diff(ypp, y1))
    d2 = x**2 * (1 - x**2)
    mine = (sp.cancel(d2), sp.cancel(-f2 * d2), sp.cancel(-f1 * d2))
    cld = (d2, x * (nn - 2 - 2 * (ss + 1) * x**2), -(nn - 2 + ss * (ss + 1) * x**2))
    say(f"  my ODE for y = p - m: {mine[0]} y'' + ({mine[1]}) y' + ({mine[2]}) y = 0")
    check("D4 my ODE from E3, E4 equals CLD's Proposition 2 ODE", all(sp.cancel(a - b) == 0 for a, b in zip(mine, cld)))

    def polyx(e):
        e = sp.cancel(e)
        num, den = sp.fraction(e)
        return sp.Poly(num, x) if not den.has(x) else None

    c1p, c0p = polyx(mine[1] / x), polyx(mine[2])
    if c1p is None or c0p is None or c1p.degree() > 2 or c0p.degree() > 2:
        check("D1 my ODE has the polynomial form needed for the series", False)
        return
    a0, a2c = c1p.coeff_monomial(1), c1p.coeff_monomial(x**2)
    b0c, b2c = c0p.coeff_monomial(1), c0p.coeff_monomial(x**2)
    say(f"  a0 = {a0}, a2 = {a2c}, b0 = {b0c}, b2 = {b2c}")

    # the same ODE in z = x^2 and in w = 1 - z, as t^2 Q2 Y'' + t Q1 Y' + Q0 Y = 0 with polynomial Q
    z = sp.symbols("z", positive=True)
    Y0, Y1, Y2 = sp.symbols("Y0 Y1 Y2")
    ode_z = sp.expand((d2 * (2 * Y1 + 4 * x**2 * Y2) + x * (a0 + a2c * x**2) * (2 * x * Y1) + (b0c + b2c * x**2) * Y0)
                      .subs(x, sp.sqrt(z)))
    PZ = [sp.expand(ode_z.coeff(Y2)), sp.expand(ode_z.coeff(Y1)), sp.expand(ode_z.coeff(Y0))]
    wv = sp.symbols("wv", positive=True)
    PW = [sp.expand(PZ[0].subs(z, 1 - wv)), sp.expand(-PZ[1].subs(z, 1 - wv)), sp.expand(PZ[2].subs(z, 1 - wv))]

    def frob_form(Pl, t):
        for j in range(3):
            q2, q1, q0 = (sp.cancel(t**j * Pl[0] / t**2), sp.cancel(t**j * Pl[1] / t), sp.cancel(t**j * Pl[2]))
            if all(not sp.fraction(q)[1].has(t) for q in (q2, q1, q0)):
                out = []
                for q in (q2, q1, q0):
                    cs = sp.Poly(q, t).all_coeffs()[::-1]
                    out.append([sp.lambdify((nn, ss), c, "mpmath") for c in cs])
                return out
        raise ValueError("no Frobenius form")

    ZQ, WQ = frob_form(PZ, z), frob_form(PW, wv)

    def frob(Qs, rho, K, nv, sv):
        Q = [[f(nv, sv) for f in lst] for lst in Qs]

        def I(j, r):
            return (Q[0][j] * r * (r - 1) if j < len(Q[0]) else 0) + (Q[1][j] * r if j < len(Q[1]) else 0) \
                + (Q[2][j] if j < len(Q[2]) else 0)

        J = max(len(q) for q in Q) - 1
        b = [mp.mpf(1)]
        for kk in range(1, K + 1):
            tot = sum(b[kk - j] * I(j, rho + kk - j) for j in range(1, min(kk, J) + 1))
            b.append(-tot / I(0, rho + kk))
        return b

    def series(b, rho, t):
        val = der = 0
        tp = t**rho
        for kk, bk in enumerate(b):
            val += bk * tp
            der += bk * (rho + kk) * tp / t
            tp *= t
        return val, der

    half = mp.mpf(1) / 2

    def Cmine(nv, sv, extra=0):
        nv, sv = mp.mpf(nv), mp.mpf(sv)
        digits = 120 if "lowdps" in MUT else 120 + int(0.4 * nv)
        with mp.workdps(digits + extra):
            Lam = nv / 2 - 1 - sv
            K = int(max(420, 5 * nv + 200))
            Yv, Yz = series(frob(ZQ, half, K, nv, sv), half, half)
            v0, d0 = series(frob(WQ, mp.mpf(0), K, nv, sv), mp.mpf(0), half)
            vL, dL = series(frob(WQ, Lam, K, nv, sv), Lam, half)
            Yw = -Yz
            return (v0 * Yw - d0 * Yv) / (v0 * dL - d0 * vL)

    def Cclosed(nv, sv):
        nv, sv = mp.mpf(nv), mp.mpf(sv)
        den = mp.gamma((1 + sv) / 2) * mp.gamma(sv / 2 if "cwrong" in MUT else (2 + sv) / 2)
        return mp.gamma((nv + 1) / 2) * mp.gamma(sv + 1 - nv / 2) / den

    # D4b: x 2F1 solves my ODE, and my regular series equals x 2F1
    nv0, sv0 = mp.mpf("18.5"), mp.mpf("0.6")
    yf = lambda xx: xx * mp.hyp2f1((1 + sv0) / 2, (2 + sv0) / 2, (nv0 + 1) / 2, xx**2)
    xx = mp.mpf("0.6")
    mf = [sp.lambdify((x, nn, ss), c, "mpmath") for c in mine]
    res = (mf[0](xx, nv0, sv0) * mp.diff(yf, xx, 2) + mf[1](xx, nv0, sv0) * mp.diff(yf, xx)
           + mf[2](xx, nv0, sv0) * yf(xx))
    say(f"  D4b residual of x 2F1 in my ODE at x = 0.6: {mp.nstr(abs(res), 3)}")
    check("D4b x 2F1((1+s)/2,(2+s)/2;(n+1)/2;x^2) solves my ODE (< 1e-60)", abs(res) < mp.mpf("1e-60"))
    Ys, _ = series(frob(ZQ, half, 420, nv0, sv0), half, xx**2)
    check("D4b my regular series equals x 2F1 at x = 0.6 (relative < 1e-60)",
          abs(Ys - yf(xx)) < mp.mpf("1e-60") * abs(yf(xx)))

    say("  D1 C through my chain against CLD's closed form")
    worst = 0
    for nv, sv in [("18.5", "0.6"), ("18.5", "-0.5"), ("18.5", "-2.3"), ("40.3", "0.7"), ("7.3", "-1.2"),
                   ("100.7", "0.2")]:
        cm, cc = Cmine(nv, sv), Cclosed(nv, sv)
        rel = abs(cm - cc) / abs(cc)
        worst = max(worst, rel)
        say(f"    n = {nv:>6}, s = {sv:>5}: mine {mp.nstr(cm, 20)}  CLD {mp.nstr(cc, 20)}  rel diff {mp.nstr(rel, 3)}")
    check("D1 relative difference below 1e-40 at every sample", worst < mp.mpf("1e-40"),
          f"(worst {mp.nstr(worst, 3)})")

    def scan(Cf, nv, label):
        lo, step = mp.mpf("-4.5"), mp.mpf("0.0371")
        grid = []
        i = 0
        while lo + i * step <= 2:
            grid.append(lo + i * step)
            i += 1
        vals = [Cf(nv, sv) for sv in grid]
        zeros, poles, bad = [], [], []
        for i in range(len(grid) - 1):
            if mp.sign(vals[i]) == mp.sign(vals[i + 1]):
                continue
            a, b_, fa = grid[i], grid[i + 1], vals[i]
            for _ in range(80):
                mid = (a + b_) / 2
                fm = Cf(nv, mid)
                if mp.sign(fm) == mp.sign(fa):
                    a, fa = mid, fm
                else:
                    b_ = mid
            mid = (a + b_) / 2
            fm = abs(Cf(nv, mid))
            lo_, hi_ = min(abs(vals[i]), abs(vals[i + 1])), max(abs(vals[i]), abs(vals[i + 1]))
            if fm < mp.mpf("1e-10") * lo_:
                zeros.append(mid)
            elif fm > mp.mpf("1e10") * hi_:
                poles.append(mid)
            else:
                bad.append(mid)
        say(f"    {label} n = {nv}: zeros {[mp.nstr(v, 14) for v in zeros]}")
        say(f"    {label} n = {nv}: poles {[mp.nstr(v, 14) for v in poles]}; unclassified {[mp.nstr(v, 8) for v in bad]}")
        return zeros, poles, bad

    for nv in ("18.5", "40.3"):
        zm, pm, bm = scan(Cmine, nv, "mine")
        zc, pc, bc = scan(Cclosed, nv, "CLD")
        nvv = mp.mpf(nv)
        zexp = [mp.mpf(-k) for k in range(1, 5)]
        pexp = sorted([nvv / 2 - 1 - j for j in range(0, 60) if -4.5 <= nvv / 2 - 1 - j <= 2])
        tol = mp.mpf("1e-12")
        okz = len(zm) == len(zexp) and all(abs(a - b) < tol for a, b in zip(sorted(zm), sorted(zexp)))
        okp = len(pm) == len(pexp) and all(abs(a - b) < tol for a, b in zip(sorted(pm), pexp))
        check(f"D2 n = {nv}: every sign change classified; zeros -1..-4 and poles n/2-1-j, each to 1e-12, no other",
              okz and okp and not bm, f"(zeros {len(zm)}, poles {len(pm)}, unclassified {len(bm)})")
        check(f"D3 n = {nv}: my zeros equal #34's heat-equation zeros -1, -2, -3 to 1e-11",
              all(any(abs(v - zz) < mp.mpf("1e-11") for v in zm) for zz in zexp[:3]))
        okc = (len(zc) == len(zm) and len(pc) == len(pm) and not bc
               and all(abs(a - b) < tol for a, b in zip(sorted(zc), sorted(zm)))
               and all(abs(a - b) < tol for a, b in zip(sorted(pc), sorted(pm))))
        check(f"D2b n = {nv}: CLD's closed form has the same zeros and poles as my C", okc)

    say("  D5 large n at real s = 0.6: r = -C sin(pi Lam) Gamma(1+s) / (sqrt(pi/2) n^(s+1/2))")
    sv = mp.mpf("0.6")
    rr = {}
    for nv in ("100.7", "400.7", "1600.7"):
        nvv = mp.mpf(nv)
        Lam = nvv / 2 - 1 - sv
        rr[nv] = -Cmine(nv, sv) * mp.sin(mp.pi * Lam) * mp.gamma(1 + sv) / (mp.sqrt(mp.pi / 2) * nvv**(sv + mp.mpf(1) / 2))
        say(f"    n = {nv}: r = {mp.nstr(rr[nv], 12)}, n (r - 1) = {mp.nstr(nvv * (rr[nv] - 1), 8)}")
    pred = -(sv + mp.mpf(1) / 2)**2
    for nv in ("400.7", "1600.7"):
        c1, c2_ = Cmine(nv, sv), Cmine(nv, sv, extra=60)
        agree = abs(c1 - c2_) / abs(c2_)
        check(f"D5p n = {nv}: C agrees between working precisions d and d + 60 to 30 digits",
              agree < mp.mpf("1e-30"), f"(relative difference {mp.nstr(agree, 3)})")
    check("D5 |r - 1| < 0.03 at n = 100.7", abs(rr["100.7"] - 1) < mp.mpf("0.03"))
    check("D5 n (r - 1) within 10% of -(s+1/2)^2 at n = 1600.7",
          abs(mp.mpf("1600.7") * (rr["1600.7"] - 1) / pred - 1) < mp.mpf("0.1"), f"(prediction {mp.nstr(pred, 5)})")

    say("  D0 the transport mode against the exact fast branch at n = 100.7, s = 1.37")
    nv, sv = mp.mpf("100.7"), mp.mpf("1.37")
    Lam = nv / 2 - 1 - sv
    # the transport equation from the combination at h^2, F = 0, theta-independent; its own solution
    bsT = with_orders(build("test"), 2)
    S1 = ((1 + x) * bsT.O3[2] - (1 - x) * bsT.O4[2]).subs(B, A * (1 - x) / (1 + x)).doit()
    Af = sp.Function("Af")(x)
    S1 = S1.subs(F, 0).subs(A, Af).doit().subs(sp.Derivative(Af, th), 0).subs(a1, 0).subs(b1, 0).doit()
    cA1, cA0 = sp.diff(S1, sp.Derivative(Af, x)), sp.diff(S1, Af)
    real = lambda e: e.replace(sp.log, lambda a: sp.log(sp.Abs(a)))
    Asol = sp.exp(-real(sp.integrate(sp.apart(sp.cancel(cA0 / cA1), x), x)))
    Phi = real(sp.integrate(sp.apart(PHIP, x), x))
    yW = sp.lambdify((x, mu, nn), sp.simplify(Asol * 2 * x / (1 + x) * sp.exp(-nn * Phi)), "mpmath")
    Kk = int(max(420, 5 * nv + 200))
    bL = frob(WQ, Lam, Kk, nv, sv)
    ratios = []
    for xv in ("0.5", "0.65", "0.8"):
        xv = mp.mpf(xv)
        yex, _ = series(bL, Lam, 1 - xv**2)
        ratios.append(yex / yW(xv, sv, nv))
    spread = (max(ratios) - min(ratios)) / min(ratios)
    say(f"    y_exact / y_transport at x = 0.5, 0.65, 0.8: {[mp.nstr(r, 8) for r in ratios]}; spread {mp.nstr(spread, 4)}")
    check("D0 the transport mode follows the exact fast branch: ratio varies by < 15% over x in {0.5, 0.65, 0.8}",
          spread < mp.mpf("0.15"))


def header():
    say(f"python {sys.version.split()[0]} sympy {sp.__version__} numpy {numpy.__version__} mpmath {mpmath.__version__}")
    cld = subprocess.run(["git", "-C", args.cld, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    say(f"CLD (read only) {args.cld} at {cld}")
    say(f"parts={sorted(PARTS)} mutate={sorted(MUT)}")


header()
T0 = time.time()


def run_part(name, fn, *a):
    try:
        return fn(*a)
    except Exception as e:
        say(f"  {name} raised {type(e).__name__}: {str(e)[:200]}")
        FAILS.append(f"{name} raised {type(e).__name__}")


if "A" in PARTS:
    for fld in ("full", "test"):
        run_part(f"A[{fld}]", lambda f=fld: part_A(with_orders(build(f), 4)))
    run_part("A closed form", part_A_closed)
if "F" in PARTS:
    run_part("F", part_F)
if "N" in PARTS:
    run_part("N", part_N)
if "D" in PARTS:
    run_part("D", part_D)
say(f"\nelapsed {time.time() - T0:.1f} s; failed: {FAILS if FAILS else 'none'}")
sys.exit(1 if FAILS else 0)
