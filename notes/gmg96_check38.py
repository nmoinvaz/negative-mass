#!/usr/bin/env python3
"""Do the charged modes of [GMG96] at q -> 0 equal the free test-field modes of notes/critical_ghost.md section 2.3? (#38)

    python3 gmg96_check38.py                   all checks; exit 1 if any check fails
    python3 gmg96_check38.py --mutate=NAME     break one input on purpose (the targets of NAME must fire; exit 1)
    python3 gmg96_check38.py --mutate=all      run every mutation in a subprocess, compare with MUTATIONS
    python3 gmg96_check38.py --list            the mutations and their declared targets

[GMG96] = C. Gundlach, J. M. Martin-Garcia, PRD 54, 7353 (1996), arXiv:gr-qc/9606072v2. Equation numbers below are the
printed ones (checked against the v2 PDF; the equations themselves are typed from the TeX source of v2).

What is typed from the paper (units c = 2 pi G = 1, metric ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega^2, section II):
  (3)  X = (r/a) phi_,r,  Y = (r/alpha)(phi_,t + i q A_t phi),  X_pm = X +- Y,  g = a/alpha
  (5)  tau = ln(t/r0),  zeta = ln(r/t) - xi0(tau),  xi0 periodic
  (7)  X_pm,zeta [1 +- (1+xi0') e^{zeta+xi0} g] = [ (1-a^2)/2 - a^2 |X_mp|^2 + a^2 F^2 ] X_pm - X_mp
         +- e^{zeta+xi0} [ g X_pm,tau + i q r0 e^tau ( g A X_pm + a F phi ) ]
  (8)  g_,zeta = (1 - a^2 + 2 a^2 F^2) g
  (9)  a_,zeta = (a/2) [ 1 - a^2 + a^2 ( |X_+|^2 + |X_-|^2 + 2 F^2 ) ]
  (13) a_,tau = e^{-(zeta+xi0)} (1/2) a^3 g^-1 ( |X_+|^2 - |X_-|^2 ) + (1+xi0') a_,zeta
  (19)-(22) imaginary perturbations: delta Z ~ e^{mu tau} sum_n e^{n tau} delta_{in} Z; the n = 0 term is "the equation for
         the purely imaginary perturbations of the scalar field, not coupled to the electromagnetic field or the metric"
  Section VI: lambda_1 = -2.674 +- 0.009, mu_1 = 0.362 +- 0.012, gamma = -1/lambda_1 = 0.374 +- 0.001,
         delta = -(mu_1 + 2)/lambda_1 = 0.883 +- 0.007

At q = 0 and with a real background (F = 0, A = 0, X_pm real) the n = 0 term of (7) for a purely imaginary perturbation
delta X_pm = i x_pm is what is checked. Our side is the free wave equation box s = 0 on the same background (D = 4), the
test field of critical_ghost.md section 2.3 item 3 and wormhole_next.md section 1.1. The map is x_pm = (r/a) s_,r +- (r/alpha) s_,t.

Checks (ids are the mutation targets):
  E1 E2 E3  the typed (8), (9), (13) equal the Einstein equations G_ab = 4 T_ab derived here from the metric (8 pi G = 4)
  L1        the O(eps) imaginary part of the typed (7), with X_pm -> X_pm + i eps x_pm, equals the hand-linearized form
  M1 M2     the typed linearized (7)_+ and (7)_- , written in (t, r), equal -(1/alpha) W[s] when x = x(s); xi0' drops out
  M3        same with the typed (8), (9), (13) in place of the derived Einstein equations
  P1        planted: flat space a = alpha = 1, exact s = [F(t+r) - F(t-r)]/r solves the typed equations to zero residual
  P2        planted: Schwarzschild (a, alpha exact, no Einstein substitution), generic s
  P3        planted wrong answer: the same map with the real-perturbation operator does NOT give the wave equation
  S1        the symmetry mode x_pm = X_pm (delta phi = i eps phi_*) solves the typed equation, with mu = 0
  C1 C2     convention: tau_o = -tau_G, mu_o = -mu_G; -0.3651202372 against -0.362 +- 0.012
  C3 C4     gamma = -1/lambda_G = 1/lambda_o; delta = (2 + mu_G) gamma = (2 - mu_o) gamma, 0.883 +- 0.007
  C5        the printed +-0.007 on delta against error propagation of the printed +-0.009 and +-0.012
"""
import argparse
import platform
import subprocess
import sys
import time

import sympy as sp

MUT = None
CHECKS = []          # (id, ok, text)
T0 = time.time()

MUTATIONS = {
    "map_sign": ("the map x_pm = (r/a) s_r +- (r/alpha) s_t with the sign of the s_t term flipped (x_+ <-> x_-)",
                 ["M1", "M2", "M3", "P1", "P2", "S1"]),
    "map_factor": ("Y = (2 r/alpha) s_t instead of (r/alpha) s_t", ["M1", "M2", "M3", "P1", "P2", "S1"]),
    "coef": ("the a^2 |X_mp|^2 term of (7) typed with coefficient 3 (the real-perturbation count) in the linearization",
             ["L1", "M1", "M2", "M3", "S1"]),     # not P1, P2: their backgrounds have X_pm = 0
    "drop_xmp": ("the -X_mp term of (7) dropped", ["L1", "M1", "M2", "M3", "P1", "P2", "S1"]),
    "g_inverse": ("g = alpha/a instead of a/alpha in (7)", ["L1", "M1", "M2", "M3", "P2", "S1"]),   # not P1: a = alpha = 1
    "einstein_factor": ("(9) typed with a^2 (|X_+|^2 + |X_-|^2) doubled (a wrong 2 pi G)", ["E1", "E2", "M3"]),
    "mu_sign": ("mu_o = +mu_G (the sign of tau not flipped)", ["C2"]),
    "delta_minus": ("delta = (2 - mu_G) gamma", ["C4"]),
    "gamma_lambda": ("gamma = -lambda_G instead of -1/lambda_G", ["C3", "C4"]),
}

SIGMA_OK = 1.0       # |difference| / sigma must be below this


def check(cid, ok, text, extra=None):
    CHECKS.append((cid, bool(ok), text))
    print(f"{cid:4s}  {'PASS' if ok else 'FAIL'}  {text}")
    if extra:
        print(f"      {extra}")


def zero(expr):
    return sp.simplify(sp.together(expr)) == 0


# ------------------------------------------------------------------------------------------------ the typed equations
t, r = sp.symbols("t r", positive=True)
xi1 = sp.Symbol("xi1")                       # xi0'(tau)
a = sp.Function("a")(t, r)
al = sp.Function("alpha")(t, r)
ph = sp.Function("phi")(t, r)                # real background scalar
s = sp.Function("s")(t, r)                   # test field


def d_zeta(Z):                               # Z_,zeta = r Z_,r
    return r * sp.diff(Z, r)


def d_tau(Z):                                # Z_,tau = t Z_,t + (1 + xi0') r Z_,r   (chain rule of (5))
    return t * sp.diff(Z, t) + (1 + xi1) * r * sp.diff(Z, r)


def e_zx():                                  # e^{zeta + xi0} = r/t
    return r / t


def bg_vars(phi_):
    """X, Y of (3) for q = 0, real phi."""
    return (r / a) * sp.diff(phi_, r), (r / al) * sp.diff(phi_, t)


def g_():
    return al / a if MUT == "g_inverse" else a / al


def typed_8_9_13():
    """(8), (9), (13) at F = 0, real X_pm, solved for r a_r, r alpha_r (via g), t-derivative of a."""
    X, Y = bg_vars(ph)
    Xp, Xm = X + Y, X - Y
    g = a / al                                           # (3): the definition of g, not the mutated factor
    fac = 2 if MUT == "einstein_factor" else 1
    a_zeta = a / 2 * (1 - a ** 2 + fac * a ** 2 * (Xp ** 2 + Xm ** 2))     # (9)
    g_zeta = (1 - a ** 2) * g                                              # (8)
    a_tau = (t / r) * sp.Rational(1, 2) * a ** 3 / g * (Xp ** 2 - Xm ** 2) + (1 + xi1) * a_zeta     # (13)
    a_r = a_zeta / r
    # g = a/alpha: g_zeta / g = a_zeta/a - alpha_zeta/alpha
    al_r = al * (a_zeta / a - g_zeta / g) / r
    a_t = (a_tau - (1 + xi1) * a_zeta) / t
    return {sp.Derivative(a, r): a_r, sp.Derivative(al, r): al_r, sp.Derivative(a, t): a_t}


def einstein_derived():
    """G_ab = 4 T_ab, T_ab = phi_a phi_b - (1/2) g_ab (d phi)^2, for the metric of section II; solve (tt), (tr), (rr)."""
    th, pp = sp.symbols("theta varphi", positive=True)
    X = [t, r, th, pp]
    g = sp.diag(-al ** 2, a ** 2, r ** 2, r ** 2 * sp.sin(th) ** 2)
    gi = g.inv()
    n = 4
    Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]

    def Ric(j, k):
        return sum(sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
                   + sum(Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i] for l in range(n)) for i in range(n))

    R = sp.Matrix(n, n, lambda j, k: Ric(j, k))
    Rs = sum(gi[i, j] * R[i, j] for i in range(n) for j in range(n))
    G = R - Rs * g / 2
    dphi = [sp.diff(ph, x) for x in X]
    kin = sum(gi[i, j] * dphi[i] * dphi[j] for i in range(n) for j in range(n))
    T = sp.Matrix(n, n, lambda i, j: dphi[i] * dphi[j] - g[i, j] * kin / 2)
    eq = {k: sp.simplify(G[k] - 4 * T[k]) for k in [(0, 0), (0, 1), (1, 1)]}
    sol = sp.solve([eq[(0, 0)], eq[(0, 1)], eq[(1, 1)]],
                   [sp.Derivative(a, r), sp.Derivative(a, t), sp.Derivative(al, r)], dict=True)
    assert len(sol) == 1, sol
    return {k: sp.simplify(v) for k, v in sol[0].items()}, G, T, g, gi, X


# ------------------------------------------------------------------------------------------------ the map and the operators
def x_of_s(sf):
    Yfac = 2 if MUT == "map_factor" else 1
    sg = -1 if MUT == "map_sign" else 1
    return ((r / a) * sp.diff(sf, r) + sg * Yfac * (r / al) * sp.diff(sf, t),
            (r / a) * sp.diff(sf, r) - sg * Yfac * (r / al) * sp.diff(sf, t))      # x_+, x_-


def typed7_linear(sgn, xp, xm, Xp, Xm, coef=None):
    """Residual of the imaginary O(eps) part of (7) at q = 0, F = 0, in terms of (t, r) derivatives.
    sgn = +1 for X_+, -1 for X_-.  xp, xm: the perturbation; Xp, Xm: the real background."""
    c = (1 if MUT != "coef" else 3) if coef is None else coef
    drop = 0 if MUT == "drop_xmp" else 1
    x_s, x_o = (xp, xm) if sgn == 1 else (xm, xp)
    X_o = Xm if sgn == 1 else Xp
    e = e_zx()
    lhs = d_zeta(x_s) * (1 + sgn * (1 + xi1) * e * g_())
    rhs = (sp.Rational(1, 2) * (1 - a ** 2) - c * a ** 2 * X_o ** 2) * x_s - drop * x_o + sgn * e * g_() * d_tau(x_s)
    return lhs - rhs


def wave(sf):
    """W[s] = (alpha a r^2) box s = d_t(a r^2/alpha s_t) - d_r(alpha r^2/a s_r)."""
    return sp.diff(a * r ** 2 / al * sp.diff(sf, t), t) - sp.diff(al * r ** 2 / a * sp.diff(sf, r), r)


def reduce_bg(expr, rules):
    """Replace first derivatives of a, alpha by the background equations. Second derivatives do not occur."""
    for _ in range(2):
        expr = expr.subs(rules)
    return expr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    global MUT
    if args.list:
        for k, (what, tg) in MUTATIONS.items():
            print(f"{k:16s} {what}\n{'':16s} targets: {' '.join(tg)}")
        return 0
    if args.mutate == "all":
        return run_all()
    MUT = args.mutate
    if MUT and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT}")
    print(f"# gmg96_check38.py, python {platform.python_version()}, sympy {sp.__version__}, mutation: {MUT}")

    # ---------------------------------------------------------------------------- E: background equations
    der, G, T, gmet, gi, X = einstein_derived()
    typ = typed_8_9_13()
    names = {sp.Derivative(a, r): "E1  (9),(8): a_r", sp.Derivative(al, r): "E2  (9),(8): alpha_r",
             sp.Derivative(a, t): "E3  (13): a_t"}
    # E1 is the (9) check, E2 the (8)+(9) check, E3 the (13) check; the id table above names E1 E2 E3 in that order
    ids = {sp.Derivative(a, r): "E1", sp.Derivative(al, r): "E2", sp.Derivative(a, t): "E3"}
    for k in [sp.Derivative(a, r), sp.Derivative(al, r), sp.Derivative(a, t)]:
        diff = sp.simplify(sp.together(der[k] - typ[k]))
        check(ids[k], diff == 0, f"typed equations give {k} equal to the one derived from G_ab = 4 T_ab "
              f"(the two share no code)", None if diff == 0 else f"difference: {diff}")
    print(f"      derived: a_r = {der[sp.Derivative(a, r)]};  alpha_r = {der[sp.Derivative(al, r)]};  a_t = {der[sp.Derivative(a, t)]}")

    # ---------------------------------------------------------------------------- L1: linearization of the typed (7)
    eps = sp.Symbol("eps", real=True)
    Xr, Yr = bg_vars(ph)
    Xp0, Xm0 = Xr + Yr, Xr - Yr
    xp_, xm_ = [sp.Function(n)(t, r) for n in ("xp", "xm")]
    Xp_c, Xm_c = Xp0 + sp.I * eps * xp_, Xm0 + sp.I * eps * xm_
    e = e_zx()
    g = a / al

    def nonlinear7(sgn):
        # |X|^2 = X_R^2 + eps^2 x^2 for X = X_R + i eps x (X_R, x real); no conjugate() so no assumptions on the functions
        Xs_R, Xo_R = (Xp0, Xm0) if sgn == 1 else (Xm0, Xp0)
        xs, xo = (xp_, xm_) if sgn == 1 else (xm_, xp_)
        Xs, Xo = Xs_R + sp.I * eps * xs, Xo_R + sp.I * eps * xo
        absXo2 = Xo_R ** 2 + eps ** 2 * xo ** 2
        lhs = d_zeta(Xs) * (1 + sgn * (1 + xi1) * e * g)
        rhs = (sp.Rational(1, 2) * (1 - a ** 2) - a ** 2 * absXo2) * Xs - Xo + sgn * e * g * d_tau(Xs)
        return lhs - rhs

    ok = True
    for sgn in (1, -1):
        full = nonlinear7(sgn)
        lin = sp.expand(sp.diff(full, eps).subs(eps, 0) / sp.I)       # the O(eps) part is i x-terms
        assert not lin.has(sp.I)
        hand = typed7_linear(sgn, xp_, xm_, Xp0, Xm0)
        ok &= (sp.simplify(sp.expand(lin - hand)) == 0)
        # the O(eps^0) part is (7) itself for the real background; it is not imposed here
    check("L1", ok, "O(eps) imaginary part of the typed (7) with X_pm -> X_pm + i eps x_pm equals the hand-linearized "
          "form (|X_mp|^2 has no O(eps) term; the -X_mp term is linear)")

    # ---------------------------------------------------------------------------- M: the map to the wave equation
    Xp_b, Xm_b = Xp0, Xm0
    xp, xm = x_of_s(s)
    Wd = wave(s)
    res = {}
    for name, sgn in (("M1", 1), ("M2", -1)):
        E = typed7_linear(sgn, xp, xm, Xp_b, Xm_b)
        Ed = sp.expand(reduce_bg(sp.expand(E), der))
        Wr = sp.expand(reduce_bg(sp.expand(Wd), der))
        # alpha_t appears in both E and W; it must cancel in E + W/alpha
        comb = sp.simplify(sp.expand(Ed + Wr / al))
        res[name] = comb
        check(name, comb == 0, f"typed (7)_{'+' if sgn == 1 else '-'} linearized at q = 0, with x = x(s) and the derived Einstein "
              "equations, equals -(1/alpha) W[s], W = alpha a r^2 box s; xi0' and alpha_t drop out",
              None if comb == 0 else f"residual: {comb}")
    # M3 with the typed background equations
    ok3 = True
    resid3 = None
    for sgn in (1, -1):
        E = typed7_linear(sgn, xp, xm, Xp_b, Xm_b)
        Ed = sp.expand(reduce_bg(sp.expand(E), typ))
        Wr = sp.expand(reduce_bg(sp.expand(Wd), typ))
        comb = sp.simplify(sp.expand(Ed + Wr / al))
        if comb != 0:
            ok3 = False
            resid3 = comb
    check("M3", ok3, "the same with the typed (8), (9), (13) as the background equations",
          None if ok3 else f"residual: {resid3}")

    # ---------------------------------------------------------------------------- P1: planted flat space, exact solution
    F = sp.Function("F")
    sF = (F(t + r) - F(t - r)) / r                       # regular at r = 0 if F is smooth
    flat = {a: 1, al: 1}
    sub_flat = lambda ex: ex.subs(flat).doit()
    ok1 = True
    for sgn in (1, -1):
        xpF, xmF = x_of_s(sF)
        Xz = sp.Integer(0)
        E = typed7_linear(sgn, xpF, xmF, Xz, Xz)
        E = sub_flat(E)
        for Fexp in (sp.exp(sp.Symbol("k") * sp.Symbol("u")), sp.Symbol("u") ** 3 + 2 * sp.Symbol("u")):
            u = sp.Symbol("u")
            Fl = sp.Lambda(u, Fexp)
            val = sp.simplify(E.replace(F, Fl).doit())
            if val != 0:
                ok1 = False
    check("P1", ok1, "planted: flat space (a = alpha = 1, X_pm = 0), exact solution s = [F(t+r) - F(t-r)]/r of the free wave "
          "equation (F = e^{k u}, u^3 + 2u); the typed (7)_pm linearized has zero residual with x = x(s)")

    # ---------------------------------------------------------------------------- P2: planted Schwarzschild, no Einstein substitution
    Msym = sp.Symbol("M", positive=True)
    f = 1 - 2 * Msym / r
    sch = {a: 1 / sp.sqrt(f), al: sp.sqrt(f), ph: 0}
    # the Einstein equations hold for this background (vacuum): the derived equations must reduce to identities
    chk_sch = all(sp.simplify((sp.diff(sch[a], r) - der[sp.Derivative(a, r)].subs(sch).doit())) == 0 for _ in [0])
    chk_sch &= sp.simplify(sp.diff(sch[al], r) - der[sp.Derivative(al, r)].subs(sch).doit()) == 0
    sg = sp.Function("sg")(t, r)
    ok2 = chk_sch
    for sgn in (1, -1):
        xpS, xmS = x_of_s(sg)
        E = typed7_linear(sgn, xpS, xmS, sp.Integer(0), sp.Integer(0))
        comb = E + wave(sg) / al
        comb = sp.simplify(comb.subs({a: sch[a], al: sch[al]}).doit())
        ok2 &= (comb == 0)
    check("P2", ok2, "planted: Schwarzschild (exact a, alpha; vacuum satisfies the derived a_r, alpha_r), generic s(t, r): "
          "typed (7)_pm linearized + W[s]/alpha = 0 with no Einstein substitution")

    # ---------------------------------------------------------------------------- P3: planted wrong answer (real-perturbation operator)
    E = typed7_linear(1, xp, xm, Xp_b, Xm_b, coef=3)
    comb = sp.simplify(sp.expand(reduce_bg(sp.expand(E), der)) + sp.expand(reduce_bg(sp.expand(Wd), der)) / al)
    check("P3", comb != 0 if MUT != "coef" else True,
          "control: the coefficient 3 on a^2 X_mp^2 (a real-perturbation count) breaks the identity, so M1 can fail "
          "(this check is a property of the typed equation and is not a mutation target)")

    # ---------------------------------------------------------------------------- S1: symmetry mode
    xpS, xmS = x_of_s(ph)
    ok_s = True
    # use the background field equation W[phi] = 0 to remove phi_tt
    phi_tt = sp.solve(sp.expand(reduce_bg(sp.expand(wave(ph)), der)), sp.diff(ph, t, 2))[0]
    for sgn in (1, -1):
        E = typed7_linear(sgn, xpS, xmS, Xp_b, Xm_b)
        Er = sp.expand(reduce_bg(sp.expand(E), der))
        Er = sp.simplify(Er.subs(sp.diff(ph, t, 2), phi_tt))
        ok_s &= (Er == 0)
    check("S1", ok_s, "the symmetry mode x_pm = X_pm (delta phi = i eps phi_*) solves the typed imaginary equation, so mu = 0 is "
          "in the q = 0 spectrum; GMG96's 'Re mu_i > 0 for all i' (Sec. IV) must therefore exclude it as the U(1) gauge freedom "
          "they name in Sec. III.A item 1")

    # ---------------------------------------------------------------------------- C: conventions and numbers
    mu_G, s_mu_G = 0.362, 0.012          # Sec. VI
    lam_G, s_lam_G = -2.674, 0.009       # Sec. IV, Sec. VI
    gam_G, s_gam_G = 0.374, 0.001        # abstract, Sec. VI
    del_G, s_del_G = 0.883, 0.007        # abstract, Sec. VI
    mu_ours = -0.3651202372              # wormhole_next.md section 1.3, D = 4
    gam_ours = 0.37396                   # wormhole_next.md section 1.3 (CLD, D = 4)
    # tau_G = ln(t/r0) with t the time to the singularity at t = 0; tau_o = -ln(-t_o): tau_o = -tau_G + const
    # e^{mu_G tau_G} = e^{mu_o tau_o}  =>  mu_o = -mu_G
    tauO, mu_g, mu_o, c0 = sp.symbols("tau_o mu_G mu_o c0")
    # e^{mu_G tau_G} with tau_G = -tau_o + c0 must equal e^{mu_o tau_o} times a constant: the tau_o coefficients match
    sol_mu = sp.solve((mu_g * (-tauO + c0) - mu_o * tauO).expand().coeff(tauO), mu_o)[0]
    mu_conv = (+1 if MUT == "mu_sign" else -1) * mu_G
    z = abs(mu_ours - mu_conv) / s_mu_G
    check("C1", sol_mu == -mu_g, "convention: tau_o = -ln(-t) = -tau_G + const (both tau -> inf in our sign, -inf in theirs, at the "
          "singularity), so e^{mu_G tau_G} = e^{mu_o tau_o} up to a constant gives mu_o = -mu_G; same for lambda: "
          "lambda_o = -lambda_G = +2.674 = 1/gamma")
    check("C2", z < SIGMA_OK, f"mu_o = -mu_G = {mu_conv:+.4f}; the test-field determinant's {mu_ours:+.10f} differs by "
          f"{abs(mu_ours - mu_conv):.4f} = {z:.2f} sigma of GMG96's printed 0.012")
    gam_conv = (-lam_G if MUT == "gamma_lambda" else -1 / lam_G)
    ok3_ = abs(gam_conv - gam_G) < 1.5e-3 and abs(gam_conv - gam_ours) < 2 * s_gam_G + 1e-3
    check("C3", ok3_, f"gamma = -1/lambda_G = {gam_conv:.5f}; printed 0.374 +- 0.001; ours (CLD, D = 4) {gam_ours}")
    sg_d = +1 if MUT != "delta_minus" else -1
    del_conv = (2 + sg_d * mu_G) * gam_conv
    ok4 = abs(del_conv - del_G) <= s_del_G
    del_o = (4 - 2 - mu_ours) * gam_ours
    ok4 &= abs(del_o - del_G) <= s_del_G
    check("C4", ok4, f"delta = -(mu_G + 2)/lambda_G = (2 + mu_G) gamma = {del_conv:.4f}, printed 0.883 +- 0.007; "
          f"MGM26's (D - 2 - mu_o) gamma at D = 4 with our mu_o and gamma: {del_o:.4f}")
    # error propagation of the printed numbers
    dd_mu = 1 / abs(lam_G)
    dd_lam = (2 + mu_G) / lam_G ** 2
    lin = dd_mu * s_mu_G + dd_lam * s_lam_G
    quad = (dd_mu ** 2 * s_mu_G ** 2 + dd_lam ** 2 * s_lam_G ** 2) ** 0.5
    check("C5", quad <= s_del_G <= lin + 5e-4, f"the printed +-0.007 on delta lies between the quadrature sum {quad:.4f} and the "
          f"linear sum {lin:.4f} of the printed +-0.012 on mu_1 and +-0.009 on lambda_1 (consistent; which sum they used is "
          "not stated)")

    failed = [c for c, ok, _ in CHECKS if not ok]
    print(f"\n# {len(CHECKS)} checks, {len(failed)} failed{': ' + ' '.join(failed) if failed else ''}; {time.time() - T0:.1f} s")
    if MUT:
        print(f"MUTATION {MUT}: " + (f"FIRED {' '.join(failed)}" if failed else "SILENT"))
    return 1 if failed else 0


def run_all():
    print("# --mutate=all: each mutation in a subprocess; targets must fire, any other check that fires is listed")
    bad = 0
    for name, (what, targets) in MUTATIONS.items():
        out = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
        line = [l for l in out.stdout.splitlines() if l.startswith("MUTATION")]
        fired = set(line[0].split("FIRED")[1].split()) if line and "FIRED" in line[0] else set()
        miss = [x for x in targets if x not in fired]
        extra = sorted(fired - set(targets))
        status = "ON TARGET" if fired and not miss and out.returncode == 1 else ("SILENT" if not fired else "MISSED " + " ".join(miss))
        print(f"{name:16s} exit {out.returncode} {status:12s} fired: {' '.join(sorted(fired)) or '-'}   extra: {' '.join(extra) or '-'}   [{what}]")
        if status != "ON TARGET":
            bad += 1
            if out.returncode not in (0, 1):
                print(out.stderr[-800:])
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
