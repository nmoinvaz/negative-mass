#!/usr/bin/env python3
"""Independent review of #346's two by-hand existence arguments (#459).

Re-derives, with its own sympy, (class 1) the exact branch II of B = 0 in (phi, pi, rho = 1/T) near (3/2, 3/4, 0) and
(class 2) the system in (u, eps) near (-2/5, 0): fixed points, Jacobians, eigenvalues, and smoothness (the radicand of D
positive, the implicit-function derivative nonzero). Imports nothing of conical_classes*.py or conical_eta0.py.
Shared with #346: the polynomial B(F, P, Q) = (F^2 - 1) Q^2 + 2 F P^2 Q + 2 F P^3 + 2 P^4 and the printed text of
D = P^3 (F^2 P + 2 (1 - F^2)(F + P)) and of Q = (F P^2 + sr sqrt(D))/(1 - F^2), both as text, used only to compare.
Everything else (the scalings, the vector fields, the Jacobians) is derived here from B.

Usage (from notes/warp, python -I):
    python -I review_conical_classes459.py                 all checks
    python -I review_conical_classes459.py --mutate=NAME   one mutation of one check's input (exit 1 expected)
    python -I review_conical_classes459.py --controls      nominal, then every mutation, against the declared table
"""
import argparse
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

R = sp.Rational
MUT = ""

# one changed input per mutation; each changes only the named check
MODS = {
    "c1.scaling": dict(e=2),          # (F^2 - 2) Q^2 in B
    "c1.field": dict(texp=R(1, 3)),   # F = phi T^(-1/3)
    "c1.fixed": dict(c=3),            # 3 F P^3
    "c1.smooth": dict(c=-2),          # -2 F P^3
    "c1.jac": dict(b=3),              # 3 F P^2 Q
    "c1.eig": dict(rate=2),           # rho_sigma = -2 rho
    "c1.stable": dict(rate=-1),       # rho_sigma = +rho
    "c1.tail": dict(d=3),             # 3 P^4
    "c1.table": dict(d=6),            # 6 P^4 (d = 3 moves the predicted slope by 0.053 and survives the 0.1 tolerance)
    "c1.num": dict(c=3),              # 3 in the printed D
    "c2.scaling": dict(b=3),          # 3 F P^2 Q
    "c2.field": dict(qpow=2),         # Q = v F^2
    "c2.fixed": dict(b=3),            # 3 F P^2 Q
    "c2.smooth": dict(c=-2),          # -2 F P^3
    "c2.jac": dict(e=2),              # (F^2 - 2) Q^2
    "c2.eig": dict(n=3),              # eps = F^(-3)
    "c2.num": dict(c=3),              # 3 in the printed D
}


def base():
    """The unmutated inputs, for the closed-form path that witnesses a check."""
    return dict(e=1, b=2, c=2, d=2, rate=1, texp=R(1, 2), n=2, qpow=1)


def co(check):
    d = base()
    if MUT == check:
        d.update(MODS[check])
    return d


def Bexpr(F, P, Q, k):
    """B = (F^2 - e) Q^2 + b F P^2 Q + c F P^3 + d P^4 (e = 1, b = c = d = 2 is #346's B)."""
    return (F**2 - k["e"]) * Q**2 + k["b"] * F * P**2 * Q + k["c"] * F * P**3 + k["d"] * P**4


def Dprint(F, P, k):
    """The text of #346 for D, with its 2 as k['c']."""
    return P**3 * (F**2 * P + k["c"] * (1 - F**2) * (F + P))


# ---------------------------------------------------------------------------------------------------------------------
# class 1: (phi, pi, rho), sigma = ln T, T = -t = -ln eta
phi, pi_, q, rho, r = sp.symbols("phi pi q rho r", positive=True)
FP1 = (R(3, 2), R(3, 4), R(0))  # claimed fixed point (phi, pi, rho)
Q1 = R(9, 8)                      # q there (derived below, checked)
J1_CLAIM = sp.Matrix([[R(1, 2), -1, 0], [-R(3, 8), -R(3, 4), -R(153, 64)], [0, 0, -1]])  # by hand, before the run
EIG1_CLAIM = {R(3, 4): 1, -1: 2}


def G1(k):
    """B / r^10 with F = phi r, P = pi r^3, Q = q r^5, r^2 = rho."""
    B = Bexpr(phi * r, pi_ * r**3, q * r**5, k)
    G = sp.expand(sp.cancel(B / r**10))
    assert not any(p % 2 for (p,) in sp.Poly(G, r).monoms()), "odd powers of r"
    return sp.expand(G.subs(r, sp.sqrt(rho)))


def jac1(k):
    """Jacobian at the claimed fixed point from implicit differentiation of G = 0 (path A)."""
    G = G1(k)
    sub = {phi: FP1[0], pi_: FP1[1], rho: FP1[2], q: Q1}
    Gq = sp.diff(G, q).subs(sub)
    qx = {x: -sp.diff(G, x).subs(sub) / Gq for x in (phi, pi_, rho)}
    J = sp.zeros(3, 3)
    J[0, :] = sp.Matrix([[R(1, 2), -1, 0]])
    J[1, :] = sp.Matrix([[-qx[phi], R(3, 2) - qx[pi_], -qx[rho]]])
    J[2, :] = sp.Matrix([[0, 0, -k["rate"]]])
    return J, Gq, qx


def qroot_closed(k):
    """The root of G = 0 with limit +sqrt(2 phi pi^3) at rho = 0 (path B) and the radicand of its square root."""
    G = G1(k)
    a, b1, c1 = [sp.expand(G).coeff(q, i) for i in (2, 1, 0)]
    Rad = sp.expand((b1 / 2) ** 2 - a * c1)
    roots = [(-b1 / 2 + s * sp.sqrt(Rad)) / a for s in (1, -1)]
    pt = {phi: FP1[0], pi_: FP1[1], rho: 0}
    good = [x for x in roots if sp.simplify(x.subs(pt) - Q1) == 0]
    return (good[0] if good else roots[0]), Rad, G


RESULTS = {}
ORDER = []


def check(name):
    def deco(fn):
        ORDER.append(name)

        def run():
            try:
                ok, txt = fn(co(name))
            except Exception as ex:  # a check that cannot run is a failure
                ok, txt = False, f"exception {type(ex).__name__}: {ex}"
            RESULTS[name] = ok
            print(f"[{'PASS' if ok else 'FAIL'}] {name}: {txt}")
            return ok

        run.name = name
        return run

    return deco


RUNS = []


def reg(fn):
    RUNS.append(fn)
    return fn


@reg
@check("c1.scaling")
def _(k):
    G = G1(k)
    G0 = sp.expand(G.subs(rho, 0))
    want = -(q**2) + 2 * phi * pi_**3
    Grho = sp.expand(sp.diff(G, rho).subs(rho, 0))
    want_rho = phi**2 * q**2 + 2 * phi * pi_**2 * q + 2 * pi_**4
    ok = sp.expand(G0 - want) == 0 and sp.expand(Grho - want_rho) == 0 and sp.degree(G, rho) == 1
    return ok, f"B/r^10 = {G0} + rho*({Grho}), exact polynomial in rho of degree 1"


@reg
@check("c1.field")
def _(k):
    s = sp.symbols("s", real=True)
    T = sp.exp(s)
    ph, pn = sp.Function("ph")(s), sp.Function("pn")(s)
    F = ph * T ** (-k["texp"])
    P = pn * T ** R(-3, 2)
    Qs = q * T ** R(-5, 2)
    Ft = sp.diff(F, s) / (-T)  # dt = -dT = -T ds
    Pt = sp.diff(P, s) / (-T)
    sol = sp.solve([Ft - P, Pt - Qs], [ph.diff(s), pn.diff(s)], dict=True)[0]
    d_ph = sp.simplify(sol[ph.diff(s)].subs({ph: phi, pn: pi_}))
    d_pn = sp.simplify(sol[pn.diff(s)].subs({ph: phi, pn: pi_}))
    ok = sp.simplify(d_ph - (phi / 2 - pi_)) == 0 and sp.simplify(d_pn - (R(3, 2) * pi_ - q)) == 0
    return ok, f"phi_sigma = {d_ph}, pi_sigma = {d_pn}, rho_sigma = -rho (rho = e^-sigma)"


@reg
@check("c1.fixed")
def _(k):
    G = G1(k)
    G0 = G.subs(rho, 0)
    sols = sp.solve([phi / 2 - pi_, R(3, 2) * pi_ - q, G0], [phi, pi_, q], dict=True)
    pos = [(s[phi], s[pi_], s[q]) for s in sols]
    ok = pos == [(R(3, 2), R(3, 4), R(9, 8))]
    return ok, f"positive solutions of the leading system: {pos}"


@reg
@check("c1.smooth")
def _(k):
    qB, Rad, G = qroot_closed(k)
    pt = {phi: FP1[0], pi_: FP1[1], rho: 0}
    rad_fp = Rad.subs(pt)
    Gq = sp.diff(G, q).subs({**pt, q: Q1})
    # unscaled discriminant of B in Q (quarter of it) against the printed D, and its scaled form
    F, P, Qs = sp.symbols("F P Qs")
    B = Bexpr(F, P, Qs, k)
    a, b1, c1 = [sp.expand(B).coeff(Qs, i) for i in (2, 1, 0)]
    Delta = sp.expand((b1 / 2) ** 2 - a * c1)
    same_printed = sp.expand(Delta - sp.expand(Dprint(F, P, k))) == 0
    scaled = sp.expand(Delta.subs({F: phi * r, P: pi_ * r**3}) - r**10 * Rad.subs(rho, r**2)) == 0
    on_branch = sp.simplify(G.subs(q, qB)) == 0
    lim = sp.simplify(qB.subs(pt))
    ok = rad_fp == R(81, 64) and Gq == -R(9, 4) and same_printed and scaled and on_branch and lim == Q1
    return ok, (f"radicand at (3/2, 3/4, 0) = {rad_fp} (>0), G_q = {Gq} (!= 0), D(printed) == disc/4 of B: {same_printed}, "
                f"D = r^10 radicand: {scaled}, G(q_B) = 0: {on_branch}, q_B(fixed point) = {lim}")


@reg
@check("c1.jac")
def _(k):
    J, Gq, qx = jac1(k)
    qB, Rad, G = qroot_closed(base())  # closed form from the unmutated B, so path B is its own witness
    pt = {phi: FP1[0], pi_: FP1[1], rho: 0}
    xs = (phi, pi_, rho)
    JB = sp.zeros(3, 3)
    JB[0, :] = sp.Matrix([[R(1, 2), -1, 0]])
    JB[1, :] = sp.Matrix([[-sp.diff(qB, x).subs(pt) for x in xs]]) + sp.Matrix([[0, R(3, 2), 0]])
    JB[2, :] = sp.Matrix([[0, 0, -1]])
    JB = sp.simplify(JB)
    okA = sp.simplify(J - J1_CLAIM) == sp.zeros(3, 3)
    okB = sp.simplify(JB - J1_CLAIM) == sp.zeros(3, 3)
    return okA and okB, (f"path A (implicit) {J.tolist()}; path B (closed form) {JB.tolist()}; "
                         f"q_phi, q_pi, q_rho = {[qx[x] for x in xs]}; equal to the by-hand matrix {J1_CLAIM.tolist()}: "
                         f"{okA}, {okB}")


@reg
@check("c1.eig")
def _(k):
    J, _, _ = jac1(k)
    ev = J.eigenvals()
    lam = sp.symbols("lam")
    cp = sp.factor(J.charpoly(lam).as_expr())
    ok = ev == EIG1_CLAIM
    return ok, f"eigenvalues {ev}, characteristic polynomial {cp}"


@reg
@check("c1.stable")
def _(k):
    J, _, _ = jac1(k)
    ev = J.eigenvals()
    nneg = sum(m for l, m in ev.items() if l < 0)
    npos = sum(m for l, m in ev.items() if l > 0)
    I3 = sp.eye(3)
    rank_JpI = (J + I3).rank()
    gen = (J + I3) ** 2
    ns = gen.nullspace()  # generalized eigenspace of -1 (tangent plane of the stable manifold)
    has_rho = any(v[2] != 0 for v in ns)
    ns_in_rho0 = sp.Matrix.hstack(*ns)[:2, :].rank() if ns else 0  # intersection with rho = 0
    vec34 = (J - R(3, 4) * I3).nullspace()
    unstable_in_rho0 = len(vec34) == 1 and vec34[0][2] == 0
    ok = (len(ns) == 2 and nneg == 2 and npos == 1 and has_rho and unstable_in_rho0 and rank_JpI == 2)
    return ok, (f"{nneg} stable and {npos} unstable eigenvalues; dim of the generalized -1 eigenspace {len(ns)} with a "
                f"vector of rho != 0: {has_rho}; rank(J + I) = {rank_JpI} (a Jordan block, one eigenvector); the +3/4 "
                f"eigenvector {list(vec34[0]) if vec34 else None} lies in rho = 0: {unstable_in_rho0}")


def tail_slope(k):
    """Exact coefficient of sigma e^-sigma in phi - 3/2 from d' = A d + beta e^-sigma at the resonance."""
    J, _, _ = jac1(k)
    A, beta = J[:2, :2], J[:2, 2]
    r_ = (A + sp.eye(2)).nullspace()[0]
    l_ = (A.T + sp.eye(2)).nullspace()[0]
    kappa = (l_.dot(beta)) / (l_.dot(r_))
    z = kappa * r_
    return z, kappa


@reg
@check("c1.tail")
def _(k):
    z, kappa = tail_slope(k)
    zphi = float(z[0])
    qB, Rad, G = qroot_closed(base())
    qf = sp.lambdify((phi, pi_, rho), qB, "numpy")

    def f(sg, y):
        return [y[0] / 2 - y[1], 1.5 * y[1] - qf(y[0], y[1], y[2]), -y[2]]

    s0 = float(np.log(1e9))
    ts = [1e4, 1e5, 1e6]
    sg = [np.log(t) for t in ts]
    sol = solve_ivp(f, [s0, sg[0]], [1.5, 0.75, 1e-9], method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True)
    g = [t * (sol.sol(s)[0] - 1.5) for t, s in zip(ts, sg)]
    sl = [(g[i + 1] - g[i]) / (sg[i + 1] - sg[i]) for i in range(2)]
    ok = zphi != 0 and all(abs(x - zphi) <= 0.02 * abs(zphi) for x in sl[1:]) and abs(sl[0] - zphi) <= 0.05 * abs(zphi)
    return ok, (f"predicted coefficient of sigma/T in phi - 3/2: {z[0]} = {zphi:.6f} (resonance coefficient {kappa}); "
                f"T (phi - 3/2) on a backward-integrated orbit at T = 1e4, 1e5, 1e6: {g[0]:.5f}, {g[1]:.5f}, {g[2]:.5f}; "
                f"slopes per unit sigma {sl[0]:.5f}, {sl[1]:.5f}")


@reg
@check("c1.table")
def _(k):
    # F ratios printed in #346 section 2 for F0 = 0.5 at T = 1e3, 1e4, 1e5 (text, shared)
    rat = {1e3: 0.99809, 1e4: 0.99960, 1e5: 0.99994}
    z, kappa = tail_slope(k)
    pred = float(z[0]) / 1.5  # the ratio F T^(1/2)/(3/2) deviates by (z_phi / (3/2)) sigma/T
    Ts = sorted(rat)
    y = [(rat[T] - 1.0) * T for T in Ts]
    sl = [(y[i + 1] - y[i]) / np.log(Ts[i + 1] / Ts[i]) for i in range(2)]
    ok = abs(sl[0] - pred) <= 0.1  # declared before the run: the printed 5 digits give +-0.03 at 1e3..1e4
    return ok, (f"predicted slope of T (ratio - 1) against sigma: {pred:.4f}; from the printed ratios {sl[0]:.3f} "
                f"(1e3 to 1e4, tolerance 0.1) and {sl[1]:.3f} (1e4 to 1e5, +-0.3 from rounding, not tested)")


def pathC1(k):
    mp.mp.dps = 100
    kk = mp.mpf(k["c"])

    def field(x):
        ph, pn, rh = x
        T = 1 / rh
        F, P = ph * mp.sqrt(rh), pn * mp.power(rh, R(3, 2))
        D = P**3 * (F**2 * P + kk * (1 - F**2) * (F + P))
        Qv = (F * P**2 + mp.sqrt(D)) / (1 - F**2)
        dph = -T * (P * mp.sqrt(T) - F / (2 * mp.sqrt(T)))
        dpn = -T * (Qv * mp.power(T, R(3, 2)) - R(3, 2) * P * mp.sqrt(T))
        return [dph, dpn, -rh]

    x0 = [mp.mpf(3) / 2, mp.mpf(3) / 4, mp.mpf("1e-20")]
    h = mp.mpf("1e-25")
    J = mp.zeros(3, 3)
    for j in range(3):
        xp, xm = list(x0), list(x0)
        xp[j] += h
        xm[j] -= h
        fp, fm = field(xp), field(xm)
        for i in range(3):
            J[i, j] = (fp[i] - fm[i]) / (2 * h)
    return J, field(x0)


@reg
@check("c1.num")
def _(k):
    J, f0 = pathC1(k)
    dev = max(abs(J[i, j] - mp.mpf(J1_CLAIM[i, j].p) / J1_CLAIM[i, j].q) for i in range(3) for j in range(3))
    # characteristic polynomial coefficients against (x - 3/4)(x + 1)^2
    lam = sp.symbols("lam")
    cpt = sp.Poly(sp.expand((lam - R(3, 4)) * (lam + 1) ** 2), lam).all_coeffs()
    tr = J[0, 0] + J[1, 1] + J[2, 2]
    minors = (J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]) + (J[0, 0] * J[2, 2] - J[0, 2] * J[2, 0]) + (J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1])
    det = mp.det(J)
    cpn = [1, -tr, minors, -det]
    dcp = max(abs(mp.mpf(c.p) / c.q - x) for c, x in zip(cpt, cpn))
    ok = dev < 1e-9 and dcp < 1e-9
    return ok, (f"finite-difference Jacobian of the field built from the printed sqrt(D) formula at rho = 1e-20: "
                f"max entry difference to the by-hand matrix {mp.nstr(dev, 3)}, characteristic polynomial coefficients "
                f"differ by {mp.nstr(dcp, 3)}, field at the point {[mp.nstr(x, 3) for x in f0]}")


# ---------------------------------------------------------------------------------------------------------------------
# class 2: (u, eps) = (P/F, F^-2), v = Q/F
u, eps, v = sp.symbols("u eps v")
FP2 = (-R(2, 5), R(0))
V2 = R(4, 25)
J2_CLAIM = sp.Matrix([[R(1, 2), R(1, 25)], [0, R(4, 5)]])  # by hand, before the run
EIG2_CLAIM = {R(1, 2): 1, R(4, 5): 1}


def G2(k):
    f = sp.symbols("f", positive=True)
    B = Bexpr(f, u * f, v * f**k["qpow"], k)
    G = sp.expand(sp.cancel(B / f**4))
    G = sp.expand(G.subs(f, eps ** R(-1, 2)))
    return G


@reg
@check("c2.scaling")
def _(k):
    G = G2(k)
    want = (1 - eps) * v**2 + 2 * u**2 * v + 2 * u**3 + 2 * u**4
    ok = sp.expand(G - want) == 0
    return ok, f"B/F^4 with P = uF, Q = vF, eps = F^-2: {G}"


@reg
@check("c2.field")
def _(k):
    F, P, Qs = sp.symbols("F P Qs", positive=True)
    # u = P/F, eps = F^-n ; F_t = P, P_t = Q
    uu = P / F
    ut = sp.diff(uu, F) * P + sp.diff(uu, P) * Qs
    et = sp.diff(F ** (-2), F) * P
    sub = {P: u * F, Qs: v * F ** k["qpow"]}
    ut_s = sp.simplify(ut.subs(sub))
    et_s = sp.simplify(et.subs(sub).subs(F, eps ** R(-1, 2)))
    ok = sp.simplify(ut_s - (v - u**2)) == 0 and sp.simplify(et_s + 2 * u * eps) == 0
    return ok, f"u_t = {ut_s}, eps_t = {et_s}"


@reg
@check("c2.fixed")
def _(k):
    G = G2(k)
    G0 = G.subs(eps, 0)
    sols = sp.solve([v - u**2, G0], [u, v], dict=True)
    pts = sorted((s[u], s[v]) for s in sols)
    ok = (-R(2, 5), R(4, 25)) in pts
    return ok, f"solutions of v = u^2, G(eps = 0) = 0: {pts}; eps_t = 0 forces eps = 0 (F -> infinity)"


@reg
@check("c2.smooth")
def _(k):
    G = G2(k)
    a, b1, c1 = [sp.expand(G).coeff(v, i) for i in (2, 1, 0)]
    Rad = sp.expand((b1 / 2) ** 2 - a * c1)
    pt = {u: FP2[0], eps: FP2[1]}
    rad_fp = Rad.subs(pt)
    Gv = sp.diff(G, v).subs({**pt, v: V2})
    # printed D against the quarter-discriminant of B; D = F^6 * radicand
    F, P, Qs = sp.symbols("F P Qs", positive=True)
    B = Bexpr(F, P, Qs, k)
    aa, bb, cc = [sp.expand(B).coeff(Qs, i) for i in (2, 1, 0)]
    Delta = sp.expand((bb / 2) ** 2 - aa * cc)
    same_printed = sp.expand(Delta - sp.expand(Dprint(F, P, k))) == 0
    scaled = sp.simplify(Delta.subs(P, u * F) - F**6 * Rad.subs(eps, F**-2)) == 0
    # the branch through v = 4/25 is (-b/2 + sqrt)/a... pick it and test it solves G = 0
    roots = [(-b1 / 2 + s * sp.sqrt(Rad)) / a for s in (1, -1)]
    good = [x for x in roots if sp.simplify(x.subs(pt) - V2) == 0]
    on_branch = bool(good) and sp.simplify(G.subs(v, good[0])) == 0
    ok = rad_fp == R(64, 625) and Gv == R(16, 25) and same_printed and scaled and on_branch
    return ok, (f"radicand at (u, eps) = (-2/5, 0) = {rad_fp} (>0), G_v = {Gv} (!= 0), D(printed) == disc/4 of B: "
                f"{same_printed}, D = F^6 radicand: {scaled}, the root with v = 4/25 solves G = 0: {on_branch}")


def jac2(k):
    G = G2(k)
    pt = {u: FP2[0], eps: FP2[1], v: V2}
    Gv = sp.diff(G, v).subs(pt)
    vu = -sp.diff(G, u).subs(pt) / Gv
    ve = -sp.diff(G, eps).subs(pt) / Gv
    J = sp.Matrix([[vu - 2 * FP2[0], ve], [0, -k["n"] * FP2[0]]])  # u_t = v - u^2, eps_t = -n u eps
    return J, vu, ve


@reg
@check("c2.jac")
def _(k):
    J, vu, ve = jac2(k)
    qk = base()  # path B from the unmutated B
    G = G2(qk)
    a, b1, c1 = [sp.expand(G).coeff(v, i) for i in (2, 1, 0)]
    Rad = sp.expand((b1 / 2) ** 2 - a * c1)
    vB = (-b1 / 2 - sp.sqrt(Rad)) / a
    pt = {u: FP2[0], eps: FP2[1]}
    if sp.simplify(vB.subs(pt) - V2) != 0:
        vB = (-b1 / 2 + sp.sqrt(Rad)) / a
    JB = sp.Matrix([[sp.diff(vB, u).subs(pt) - 2 * FP2[0], sp.diff(vB, eps).subs(pt)], [0, 4 * R(1, 5) * 1]])
    JB = sp.simplify(JB)
    okA = sp.simplify(J - J2_CLAIM) == sp.zeros(2, 2)
    okB = sp.simplify(JB - J2_CLAIM) == sp.zeros(2, 2)
    return okA and okB, (f"path A (implicit) {J.tolist()}; path B (closed form) {JB.tolist()}; v_u = {vu}, v_eps = {ve}; "
                         f"equal to the by-hand matrix {J2_CLAIM.tolist()}: {okA}, {okB}")


@reg
@check("c2.eig")
def _(k):
    J, _, _ = jac2(k)
    ev = J.eigenvals()
    ok = ev == EIG2_CLAIM
    p = J[1, 1] / 2  # eps ~ e^(J11 t), F = eps^(-1/2) ~ eta^(-J11/2)
    return ok and p == R(2, 5), (f"eigenvalues {ev}; both > 0: a source in t, so a sink as t -> -infinity; "
                                 f"F = eps^(-1/2) ~ eta^(-{p}), the balance exponent 2/5")


def pathC2(k):
    mp.mp.dps = 100
    kk = mp.mpf(k["c"])

    def field(x):
        uu, ee = x
        F = 1 / mp.sqrt(ee)
        P = uu * F
        D = P**3 * (F**2 * P + kk * (1 - F**2) * (F + P))
        Qv = (F * P**2 - mp.sqrt(D)) / (1 - F**2)  # sr = -1
        return [Qv / F - uu**2, -2 * P / F**3]

    x0 = [-mp.mpf(2) / 5, mp.mpf("1e-20")]
    h = mp.mpf("1e-25")
    J = mp.zeros(2, 2)
    for j in range(2):
        xp, xm = list(x0), list(x0)
        xp[j] += h
        xm[j] -= h
        fp, fm = field(xp), field(xm)
        for i in range(2):
            J[i, j] = (fp[i] - fm[i]) / (2 * h)
    return J, field(x0)


@reg
@check("c2.num")
def _(k):
    J, f0 = pathC2(k)
    dev = max(abs(J[i, j] - mp.mpf(J2_CLAIM[i, j].p) / J2_CLAIM[i, j].q) for i in range(2) for j in range(2))
    ok = dev < 1e-9
    return ok, (f"finite-difference Jacobian of the field built from the printed sqrt(D) formula (sr = -1) at eps = 1e-20: "
                f"max entry difference to the by-hand matrix {mp.nstr(dev, 3)}, field at the point "
                f"{[mp.nstr(x, 3) for x in f0]}")


# ---------------------------------------------------------------------------------------------------------------------
def run_all():
    RESULTS.clear()
    for fn in RUNS:
        fn()
    return dict(RESULTS)


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default="")
    ap.add_argument("--controls", action="store_true")
    a = ap.parse_args()
    if a.controls:
        MUT = ""
        base = run_all()
        bad = [n for n, ok in base.items() if not ok]
        print(f"\nnominal: {len(base) - len(bad)} of {len(base)} checks pass")
        rows = []
        for m in MODS:
            MUT = m
            print(f"\n--- mutation {m}: {MODS[m]}")
            res = run_all()
            failed = [n for n, ok in res.items() if not ok]
            rows.append((m, failed))
        print("\ncontrols:")
        allok = not bad
        for m, failed in rows:
            fired = failed == [m]
            allok &= fired
            print(f"  {m:12s} fails {failed}  {'FIRES ON ITS TARGET ONLY' if fired else 'NOT as declared'}")
        print("all controls fire on their target only" if allok else "SOME CONTROL DID NOT BEHAVE AS DECLARED")
        return 0 if allok else 1
    if a.mutate:
        if a.mutate not in MODS:
            sys.exit(f"unknown mutation {a.mutate}; one of {list(MODS)}")
        MUT = a.mutate
        print(f"mutation {MUT}: {MODS[MUT]}")
    res = run_all()
    failed = [n for n, ok in res.items() if not ok]
    print(f"\n{len(res) - len(failed)} of {len(res)} checks pass")
    if MUT:
        fired = MUT in failed
        print(f"mutation target {MUT} {'fired' if fired else 'SURVIVED'}; failed checks: {failed}")
        return 1 if fired else 3
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
