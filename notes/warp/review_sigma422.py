#!/usr/bin/env python3
"""Independent review of #422 (sigma_sign422.md): the sign of Sigma on N = 0 and its tangential zero. Issue #581.

Own code throughout. It does not import or read sigma_sign422.py, conical_degeneration.py or conical_closure.py.
What it takes from the notes is only the definitions, typed here again:
  - the metric ds^2 = -dt^2 + (dx + u dt)^2 + d rho^2 + rho^2 d phi^2 with u = F(x/rho) (det_classify.md Setup, #172),
  - N = 8 det R3 and Sigma = 4 h S11 (S11 = the Schur complement of R3 at h), as #172 and #374 define them.
det_classify.conical_N() is imported once, as a comparison target for N, as #172 does.

Checks (each can fail; each has a --mutate=NAME control, see MUTATIONS):
  derive     own Ricci tensor of the metric -> R3 -> N, Sigma, against the printed block, the printed polynomial of
             #374 section 1, #185's N0 + s N2 + s^2 N4 and det_classify.conical_N
  ident      (I1), (I2) and l2 - (E + 1) l1 = 2 E p F, in (eta, F, p, q)
  ineq       the variables (s, tau, E), N linear in F^2, the two square identities of Theorem 1
  lens       Theorem 1's inference on random points of the lens Q < 0: L1 > 0 and L2 > 0
  zeros      Z1, Z2 in N = 0 and Sigma = 0, N_q there, N(q = 0), theta q on Z1, theta phi2 on Z2, N(F' = 0),
             L2 at s2 and the values 4/((E+1)(E+2)^2)
  symm       the symmetries of N, Sigma used to normalize a side
  lead0      own series solution of N = 0: a2, a3, a4, and the leading terms of l1, l2, q, phi2
  pole       D = h (S00 S11 - S01^2), and the finiteness of w L1 where S11 has an even zero
  sample_n0  Sigma/scale at real roots F'' of N = 0 at random (eta, F, F') (own root finder), and near Z2
  members    own continuation of N = 0 on 9 members and on the minus side / negative F(0): classes P, B, A
Usage: review_sigma422.py [--mutate=NAME] [--only=a,b] [--nsamp=N].  Exit 1 if a check fails.
"""
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

_argv = sys.argv
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
NSAMP = int(OPTS.get("nsamp", 200000))

MUTATIONS = {
    "der-ricci": (["derive"], "the Ricci contraction without its last quadratic term Gamma^a_cd Gamma^d_ab"),
    "id-i1": (["ident"], "(I1) with p^3 (2F + p) in place of p^3 (2F + p (1 + eta^2))"),
    "id-l2": (["ident"], "l2 with (eta^2 + 2) in place of (eta^2 + 1)"),
    "ineq-sq": (["ineq"], "the second square with ((E + 1)(E + 3) a - 2)^2"),
    "lens-l2": (["lens"], "L2 with +2s in place of -2s"),
    "zeros-q": (["zeros"], "Z2's q with (E + 1)^3 in the denominator"),
    "lead-a3": (["lead0"], "a3 with 4 f^2 g^2 in place of 3 f^2 g^2 in its numerator"),
    "symm-eta": (["symm"], "the mirror eta -> -eta without F' -> -F'"),
    "pole-id": (["pole"], "D/h = S00 S11 + S01^2"),
    "samp-n": (["sample_n0"], "N with 3 in place of 2 on the monomial F^3 F''^3 eta^2"),
    "flow-sig": (["members", "members_roots"], "Sigma with 1 in place of 2 on the term 2 F'^2 eta^2 F F'' (in the members check only)"),
    "flow-phi2": (["members", "members_roots"], "phi2 with (E + 1)(E + 3) in place of (E + 1)(E + 2)"),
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
# Definitions typed from the notes (the printed block of #172 / det_classify.md; Sigma of #374 section 1)
# ---------------------------------------------------------------------------------------------------------------
eta, F, F1, F2, p, q, E = sp.symbols("eta F F1 F2 p q E")


def printed_block():
    w = F1 + eta * F2
    P = -(F1**2 + F * F2)
    Q = -eta * w / 2
    Z = -w / 2
    Y = -(eta * F1**2 + F * w / 2)
    h = eta**2 * F1**2 / 2
    R3 = sp.Matrix([[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]])
    return R3, h


R3P, hP = printed_block()
NP = sp.expand(8 * R3P.det())
S00P = sp.cancel(R3P[0, 0] - R3P[0, 2] ** 2 / hP)
S01P = sp.cancel(R3P[0, 1] - R3P[0, 2] * R3P[1, 2] / hP)
S11P = sp.cancel(R3P[1, 1] - R3P[1, 2] ** 2 / hP)
SIGP = sp.expand(sp.cancel(4 * hP * S11P))
# the polynomial printed in #374 section 1
SIG374 = F1**2 * eta**2 * (2 * F * F2 - F1**2 * eta**2 + 2 * F1**2) - (F * F1 + F * F2 * eta + 2 * F1**2 * eta) ** 2
SUBPQ = {F1: p / eta, F2: (q - p) / eta**2}
Npq = sp.cancel(NP.subs(SUBPQ, simultaneous=True))  # N in (eta, F, p, q)
Mpq = sp.expand(sp.cancel(eta**4 * Npq))  # eta^4 N, a polynomial
Spq = sp.cancel(SIGP.subs(SUBPQ, simultaneous=True))  # Sigma in (eta, F, p, q)


def ell1(e=eta, Fv=F, pv=p, qv=q):
    return (e**2 + 2) * pv**2 + 2 * Fv * qv - 2 * pv * Fv


def ell2(e=eta, Fv=F, pv=p, qv=q, c=1):
    return (e**2 + c) * ell1(e, Fv, pv, qv) + 2 * e**2 * pv * Fv


# ---------------------------------------------------------------------------------------------------------------
def check_derive():
    t, x, r, ph = X = sp.symbols("t x r ph")
    u = sp.Function("u")(x, r)
    g = sp.Matrix([[-1 + u**2, u, 0, 0], [u, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, r**2]])
    gi = g.inv().applyfunc(sp.cancel)
    n = 4
    dg = [[[sp.diff(g[b, c], X[a]) for c in range(n)] for b in range(n)] for a in range(n)]
    Gam = [[[sp.cancel(sum(gi[a, d] * (dg[b][d][c] + dg[c][d][b] - dg[d][b][c]) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Ric = sp.zeros(n, n)
    for b in range(n):
        for c in range(b, n):
            s = 0
            for a in range(n):
                s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][a][b], X[c])
                for d in range(n):
                    s += Gam[a][a][d] * Gam[d][b][c]
                    if MUT != "der-ricci":
                        s -= Gam[a][c][d] * Gam[d][a][b]
            Ric[b, c] = Ric[c, b] = sp.cancel(s)
    # frame vectors e0 = d_t - u d_x, e1 = d_x, e2 = d_r (dual to dt, dx + u dt, dr)
    ev = [sp.Matrix([1, -u, 0, 0]), sp.Matrix([0, 1, 0, 0]), sp.Matrix([0, 0, 1, 0])]
    R3 = sp.Matrix(3, 3, lambda a, b: sp.cancel((ev[a].T * Ric * ev[b])[0, 0]))
    fphi = [sp.cancel((ev[a].T * Ric * sp.Matrix([0, 0, 0, 1]))[0, 0]) for a in range(3)]
    # jets of u = F(x/r) at r = 1, by hand; verified against sympy below
    Fj = {u: F, sp.Derivative(u, x): F1, sp.Derivative(u, r): -eta * F1, sp.Derivative(u, (x, 2)): F2,
          sp.Derivative(u, x, r): -(F1 + eta * F2), sp.Derivative(u, (r, 2)): 2 * eta * F1 + eta**2 * F2}

    def jets(expr):
        e1 = expr
        for k in (sp.Derivative(u, (x, 2)), sp.Derivative(u, x, r), sp.Derivative(u, (r, 2)),
                  sp.Derivative(u, x), sp.Derivative(u, r)):
            e1 = e1.subs(k, Fj[k])
        e1 = e1.subs(u, F).subs(r, 1).subs(x, eta)
        return sp.cancel(e1)

    R3o = R3.applyfunc(jets)
    # the jets against sympy's own derivatives of F(x/r) for two test functions
    okj = True
    for Ft in (lambda z: z**3 + 2 * z**2 - z + 5, lambda z: sp.exp(z) * sp.sin(z)):
        uu = Ft(x / r)
        zz = sp.Symbol("zz")
        pt = {x: sp.Rational(7, 5), r: 1}
        vals = [sp.diff(uu, *v).subs(pt) for v in ((x,), (r,), (x, x), (x, r), (r, r))]
        Fs = [sp.diff(Ft(zz), zz, k).subs(zz, sp.Rational(7, 5)) for k in (1, 2)]
        e0 = sp.Rational(7, 5)
        mine = [Fs[0], -e0 * Fs[0], Fs[1], -(Fs[0] + e0 * Fs[1]), 2 * e0 * Fs[0] + e0**2 * Fs[1]]
        okj &= all(sp.simplify(a - b) == 0 for a, b in zip(vals, mine))
    d_block = sp.simplify(R3o - R3P) == sp.zeros(3, 3)
    d_phi = all(sp.simplify(jets(v)) == 0 for v in fphi)
    h = sp.cancel(R3o[2, 2])
    S11 = sp.cancel(R3o[1, 1] - R3o[1, 2] ** 2 / h)
    Nown = sp.expand(8 * R3o.det())
    Sown = sp.expand(sp.cancel(4 * h * S11))
    dN = sp.expand(Nown - NP)
    dS = sp.expand(Sown - SIG374)
    # #185 section 1: eta^4 N = N0 + s N2 + s^2 N4 in P = eta F', Q = eta^2 F'' + eta F'
    Af = F * (p - q) - p**2
    Bf = (F**2 - 1) * q**2 + 2 * F * p**2 * q + 2 * F * p**3 + 2 * p**4
    N0 = -2 * Af * Bf
    N2 = F**2 * p**2 * q**2 + 4 * F * p**4 * q - 2 * F * q**3 + 4 * p**6 - 3 * p**2 * q**2
    N4 = p**2 * (p**4 - q**2)
    d185 = sp.expand(Mpq - (N0 + eta**2 * N2 + eta**4 * N4))
    # det_classify.conical_N, as a comparison target only
    sys.path.insert(0, "/home/sprite/w581/notes/warp")
    keep = sys.argv
    sys.argv = keep[:1]
    import det_classify as dc  # noqa: E402
    sys.argv = keep
    typed = dc.conical_N().subs({dc.F0_: F, dc.F1_: F1, dc.F2_: F2, dc.ETA: eta})
    dT = sp.expand(typed - NP)
    ok = okj and d_block and d_phi and dN == 0 and dS == 0 and d185 == 0 and dT == 0
    check("derive", ok, f"jets of F(x/r) vs sympy {okj}; own R3 = printed block {d_block}; R(e_phi, .) = 0 {d_phi}; "
          f"N(own) - N(printed) = {dN}; Sigma(own) - #374 polynomial = {dS}; eta^4 N - (N0 + s N2 + s^2 N4) of #185 = {d185}; "
          f"N - det_classify.conical_N = {dT}")


# ---------------------------------------------------------------------------------------------------------------
def check_ident():
    I1rhs = -(F * q + p**2) ** 2 - p**3 * (2 * F + p * (1 + eta**2))
    if MUT == "id-i1":
        I1rhs = -(F * q + p**2) ** 2 - p**3 * (2 * F + p)
    r1 = sp.expand(sp.cancel(eta**2 * Spq) - sp.expand(I1rhs))
    l1 = ell1()
    l2 = ell2(c=2 if MUT == "id-l2" else 1)
    r2 = sp.expand(sp.cancel(eta**2 * Spq * l1 + q**2 * l2 + Mpq))
    r3 = sp.expand(l2 - (eta**2 + 1) * l1 - 2 * eta**2 * p * F)
    check("ident", r1 == 0 and r2 == 0 and r3 == 0,
          f"(I1) residual {r1}; (I2) residual has {len(sp.Add.make_args(r2)) if r2 != 0 else 0} terms; l2 - (E+1) l1 - 2EpF = {r3}")


# ---------------------------------------------------------------------------------------------------------------
def check_ineq():
    s, tau, a = sp.symbols("s tau a")
    Ee = eta**2
    Fs = F
    # p = s F, q = F (tau - s^2)
    sub = {p: s * Fs, q: Fs * (tau - s**2)}
    Qf = tau**2 + s**3 * (2 + (E + 1) * s)
    L1 = E * s**2 - 2 * s + 2 * tau
    L2 = (E + 1) * (E * s**2 + 2 * tau) - 2 * s
    r_sig = sp.expand(sp.cancel((eta**2 * Spq).subs(sub) + Fs**4 * Qf.subs(E, Ee)))
    r_l1 = sp.expand(ell1().subs(sub) - Fs**2 * L1.subs(E, Ee))
    r_l2 = sp.expand(ell2().subs(sub) - Fs**2 * L2.subs(E, Ee))
    rN = sp.expand(sp.cancel(Mpq.subs(sub) - Fs**4 * (Fs**2 * L1 * Qf - (tau - s**2) ** 2 * L2).subs(E, Ee)))
    polyF = sp.Poly(sp.expand(Mpq.subs(sub)), Fs)
    degF = sorted({m[0] for m in polyF.monoms()})
    # the squares, with s = -a
    D = a**3 * (2 - (E + 1) * a)
    sq1 = sp.expand((E * a**2 + 2 * a) ** 2 - 4 * D - a**2 * (((E + 2) * a - 2) ** 2 + 8 * E * a))
    c3 = (E + 3) if MUT == "ineq-sq" else (E + 2)
    sq2 = sp.expand(((E + 1) * E * a**2 + 2 * a) ** 2 - 4 * (E + 1) ** 2 * D - a**2 * ((E + 1) * c3 * a - 2) ** 2)
    # Q < 0 is tau^2 < D, L1 and L2 as written in the proof
    rL1 = sp.expand(L1.subs(s, -a) - (E * a**2 + 2 * a + 2 * tau))
    rL2 = sp.expand(L2.subs(s, -a) - ((E + 1) * E * a**2 + 2 * a + 2 * (E + 1) * tau))
    rQ = sp.expand(Qf.subs(s, -a) - (tau**2 - D))
    ok = all(v == 0 for v in (r_sig, r_l1, r_l2, rN, sq1, sq2, rL1, rL2, rQ)) and set(degF) <= {0, 4, 6}
    check("ineq", ok, f"eta^2 Sigma = -F^4 Q: {r_sig}; l1 = F^2 L1: {r_l1}; l2 = F^2 L2: {r_l2}; eta^4 N = F^4 (F^2 L1 Q - (tau - s^2)^2 L2): {rN}; "
          f"powers of F in eta^4 N: {degF}; square 1: {sq1}; square 2: {sq2}; L1, L2, Q at s = -a: {rL1}, {rL2}, {rQ}")


# ---------------------------------------------------------------------------------------------------------------
def check_lens():
    rng = np.random.default_rng(581)
    n = 400000
    Ev = 10 ** rng.uniform(-4, 4, n)
    a = 10 ** rng.uniform(-6, 4, n)
    # the lens needs D = a^3 (2 - (E + 1) a) > 0, i.e. a < 2/(E + 1); then tau^2 < D
    amax = 2 / (Ev + 1)
    a = np.minimum(a, amax * rng.uniform(0.0, 1.0, n) ** 0.3)
    D = a**3 * (2 - (Ev + 1) * a)
    tau = np.sqrt(D) * rng.uniform(-1, 1, n) * (1 - 1e-9)
    s = -a
    Qv = tau**2 + s**3 * (2 + (Ev + 1) * s)
    sg = 1.0 if MUT == "lens-l2" else -1.0
    L1 = Ev * s**2 - 2 * s + 2 * tau
    L2 = (Ev + 1) * (Ev * s**2 + 2 * tau) + sg * 2 * s
    lens = Qv < 0
    nl = int(lens.sum())
    bad1 = int((L1[lens] <= 0).sum())
    bad2 = int((L2[lens] <= 0).sum())
    # relative margins at the worst point, for the record
    m1 = float(np.min(L1[lens] / (Ev[lens] * s[lens] ** 2 + 2 * a[lens] + 2 * np.abs(tau[lens]))))
    m2 = float(np.min(L2[lens] / ((Ev[lens] + 1) * (Ev[lens] * s[lens] ** 2 + 2 * np.abs(tau[lens])) + 2 * a[lens])))
    # targeted: a near the touch point a2 = 2/((E+1)(E+2)), tau just inside the lens at -sqrt(D)
    n2 = 200000
    E2 = 10 ** rng.uniform(-4, 4, n2)
    a2_ = 2 / ((E2 + 1) * (E2 + 2)) * (1 + rng.choice([-1, 1], n2) * 10 ** rng.uniform(-4, -1, n2))
    D2 = a2_**3 * (2 - (E2 + 1) * a2_)
    t2 = -np.sqrt(D2) * (1 - 10 ** rng.uniform(-9, -3, n2))
    s2_ = -a2_
    ok2 = (t2**2 + s2_**3 * (2 + (E2 + 1) * s2_)) < 0
    L2b = (E2 + 1) * (E2 * s2_**2 + 2 * t2) + sg * 2 * s2_
    L1b = E2 * s2_**2 - 2 * s2_ + 2 * t2
    bad2 += int(((L2b <= 0) & ok2).sum())
    bad1 += int(((L1b <= 0) & ok2).sum())
    nl += int(ok2.sum())
    check("lens", nl > 1000 and bad1 == 0 and bad2 == 0,
          f"{nl} random points with Q < 0 (tau^2 < D): L1 <= 0 at {bad1}, L2 <= 0 at {bad2}; min L1/(its positive scale) {m1:.3e}, "
          f"min L2/(its positive scale) {m2:.3e}")


# ---------------------------------------------------------------------------------------------------------------
def check_zeros():
    Ee = eta**2
    Z1 = {p: -2 * F / (Ee + 2), q: 0}
    q2 = -4 * F / ((Ee + 1) ** 2 * (Ee + 2))
    if MUT == "zeros-q":
        q2 = -4 * F / ((Ee + 1) ** 3 * (Ee + 2))
    Z2 = {p: -2 * F / ((Ee + 1) * (Ee + 2)), q: q2}
    r = {}
    r["M(Z1)"] = zero(Mpq.subs(Z1))
    r["M(Z2)"] = zero(Mpq.subs(Z2))
    r["Sig(Z1)"] = zero(Spq.subs(Z1))
    r["Sig(Z2)"] = zero(Spq.subs(Z2))
    # N_q, in the jets' N(eta, F, p, q) and in eta^4 N
    Nq1 = sp.factor(sp.diff(Npq, q).subs(Z1))
    Mq1 = sp.factor(sp.diff(Mpq, q).subs(Z1))
    Mq2 = sp.factor(sp.diff(Mpq, q).subs(Z2))
    r["M_q(Z1) = 64F^5/(E+2)^3"] = zero(Mq1 - 64 * F**5 / (Ee + 2) ** 3)
    r["M_q(Z2)"] = zero(Mq2 + 32 * F**3 * (F**2 * Ee + Ee + 2) / ((Ee + 1) ** 3 * (Ee + 2) ** 3))
    # Lemma B
    r["Lemma B"] = zero(Mpq.subs(q, 0) - p**4 * ((Ee + 2) ** 2 * p**2 - 4 * F**2))
    # theta q on Z1 by implicit differentiation of eta^4 N = 0 (theta(eta^4 N) = 4 eta^4 N + eta^4 theta N)
    thq = -(eta * sp.diff(Mpq, eta) + p * sp.diff(Mpq, F) + q * sp.diff(Mpq, p)) / sp.diff(Mpq, q)
    r["theta q on Z1"] = zero(thq.subs(Z1) + 4 * F * (Ee + 1) / (Ee + 2) ** 2)
    # N(F' = 0), N_F'' there
    a3 = 2 * F * eta**2 * (F**2 - eta**2 - 1)
    r["N(F'=0) = a3 F''^3"] = zero(NP.subs(F1, 0) - a3 * F2**3)
    r["N_F''(F'=0) = 3 a3 F''^2"] = zero(sp.diff(NP, F2).subs(F1, 0) - 3 * a3 * F2**2)
    r["Sigma(F'=0) = -(F F'' eta)^2"] = zero(SIGP.subs(F1, 0) + (F * F2 * eta) ** 2)
    # F = 0, F' != 0: eta^2 Sigma = -p^4 (E + 2)
    r["Sigma(F=0)"] = zero(sp.cancel(eta**2 * Spq).subs(F, 0) + p**4 * (Ee + 2))
    # phi2 and theta phi2 on Z2 (theta = eta d/d eta; s = p/F, theta s = q/F - s^2)
    s2 = -2 / ((Ee + 1) * (Ee + 2))
    th_phi = (q2 / F - s2**2) + eta * sp.diff(2 / ((Ee + 1) * (Ee + 2)), eta)
    r["theta phi2 on Z2"] = zero(th_phi + 4 * (2 * Ee**2 + 4 * Ee + 3) / ((Ee + 1) ** 2 * (Ee + 2) ** 2))
    # L2 at s2: 2 (E+1)(tau + sqrt D(s2)), sqrt D(s2) = 4/((E+1)(E+2)^2); s2^2 = sqrt D/(E+1)
    tau_, EE = sp.symbols("tau EE")
    L2 = (EE + 1) * (EE * s2.subs(eta, sp.sqrt(EE)) ** 2 + 2 * tau_) - 2 * s2.subs(eta, sp.sqrt(EE))
    sD = 4 / ((EE + 1) * (EE + 2) ** 2)
    r["L2(s2) = 2(E+1)(tau + sqrtD)"] = zero(L2 - 2 * (EE + 1) * (tau_ + sD))
    a_ = -s2.subs(eta, sp.sqrt(EE))
    r["D(s2) = sqrtD^2"] = zero(a_**3 * (2 - (EE + 1) * a_) - sD**2)
    r["s2^2 = sqrtD/(E+1)"] = zero(a_**2 - sD / (EE + 1))
    ok = all(r.values())
    bad = [k for k, v in r.items() if not v]
    check("zeros", ok, f"{len(r) - len(bad)}/{len(r)} exact identities hold; failing: {bad or 'none'}; "
          f"N_q (jets' N) on Z1 is {Nq1} (so the note's N_q values are those of eta^4 N)")


# ---------------------------------------------------------------------------------------------------------------
def check_symm():
    sgn = 1 if MUT == "symm-eta" else -1
    NF = sp.expand(NP.subs({F: -F, F1: -F1, F2: -F2}, simultaneous=True))
    SF = sp.expand(SIGP.subs({F: -F, F1: -F1, F2: -F2}, simultaneous=True))
    NM = sp.expand(NP.subs({eta: -eta, F1: sgn * F1}, simultaneous=True))
    SM = sp.expand(SIGP.subs({eta: -eta, F1: sgn * F1}, simultaneous=True))
    # N(-F,-F1,-F2) = +-N; N(-eta, -F1) = +-N
    sN1 = 1 if sp.expand(NF - NP) == 0 else (-1 if sp.expand(NF + NP) == 0 else 0)
    sN2 = 1 if sp.expand(NM - NP) == 0 else (-1 if sp.expand(NM + NP) == 0 else 0)
    ok = sN1 != 0 and sN2 != 0 and sp.expand(SF - SIGP) == 0 and sp.expand(SM - SIGP) == 0
    # s, l1, phi2 under F -> -F (p, q -> -p, -q) and q under the mirror (q(eta) -> q(-eta), p -> p)
    inv1 = zero(ell1(eta, -F, -p, -q) - ell1()) and zero((-p) / (-F) - p / F)
    check("symm", ok and inv1, f"N(-F, -F', -F'') = {sN1:+d} N; N(-eta, -F') = {sN2:+d} N; Sigma invariant under both: "
          f"{sp.expand(SF - SIGP) == 0 and sp.expand(SM - SIGP) == 0}; s, l1 invariant under F -> -F: {inv1}")


# ---------------------------------------------------------------------------------------------------------------
f_, g_ = sp.symbols("f g")
_SER = {}


def series_solution():
    """Own series of the analytic member: F = f + g eta + a2 eta^2 + ... , order by order from N = 0."""
    if "a" in _SER:
        return _SER["a"]
    a2, a3, a4, a5 = sp.symbols("a2 a3 a4 a5")
    Fs = f_ + g_ * eta + a2 * eta**2 + a3 * eta**3 + a4 * eta**4 + a5 * eta**5
    Ns = sp.expand(NP.subs({F: Fs, F1: sp.diff(Fs, eta), F2: sp.diff(Fs, eta, 2)}, simultaneous=True))
    P = sp.Poly(Ns, eta)
    co = [P.coeff_monomial(eta**k) for k in range(4)]
    sol = {}
    sol[a2] = sp.factor(sp.solve(co[0], a2)[0] if len(sp.solve(co[0], a2)) == 1 else sp.solve(co[0], a2))
    c1 = sp.factor(co[1].subs(sol))
    sol[a3] = sp.factor(sp.solve(c1, a3)[0])
    c2 = sp.factor(co[2].subs(sol))
    sol[a4] = sp.factor(sp.solve(c2, a4)[0])
    c3 = sp.factor(co[3].subs(sol))
    _SER["a"] = (sol, (a2, a3, a4, a5), co)
    return _SER["a"]


def check_lead0():
    sol, (a2, a3, a4, a5), co = series_solution()
    # the root a2: co[0] is quadratic-free in a2? list its roots to show the finite one is -g^2/f
    roots_a2 = sp.solve(co[0], a2)
    # N_F'' at eta = 0 on the finite root
    Fs = f_ + g_ * eta + a2 * eta**2
    NFpp0 = sp.simplify(sp.diff(NP, F2).subs({eta: 0, F: f_, F1: g_, F2: 2 * a2}))
    a2v = -g_**2 / (2 * f_)  # F''(0) = 2 a2 = -g^2/f
    a3_note = g_ * ((4 if MUT == "lead-a3" else 3) * f_**2 * g_**2 + f_**2 - 3 * g_**2) / (6 * f_**2 * (f_**2 - 1))
    a3_own = sol[a3]
    ok_a2 = sp.simplify(sol[a2] - a2v) == 0 or sp.simplify(sol[a2].subs(a2, a2v) - a2v) == 0
    ok_a3 = sp.simplify(a3_own - a3_note) == 0
    # leading terms
    Fs = f_ + g_ * eta + sol[a2] * eta**2 + sol[a3] * eta**3 + sol[a4] * eta**4
    Fs = sp.simplify(Fs)
    Fd1, Fd2 = sp.diff(Fs, eta), sp.diff(Fs, eta, 2)
    pv, qv = eta * Fd1, eta**2 * Fd2 + eta * Fd1
    l1 = sp.series(sp.expand((eta**2 + 2) * pv**2 + 2 * Fs * qv - 2 * pv * Fs), eta, 0, 5).removeO()
    l2 = sp.series(sp.expand(((eta**2 + 1) * ((eta**2 + 2) * pv**2 + 2 * Fs * qv - 2 * pv * Fs) + 2 * eta**2 * pv * Fs)), eta, 0, 5).removeO()
    c1 = [sp.simplify(l1.coeff(eta, k)) for k in range(4)]
    c2 = [sp.simplify(l2.coeff(eta, k)) for k in range(4)]
    ok_l1 = c1[0] == 0 and c1[1] == 0 and c1[2] == 0 and sp.simplify(c1[3] - 2 * f_ * g_ / (f_**2 - 1)) == 0
    ok_l2 = c2[0] == 0 and c2[1] == 0 and c2[2] == 0 and sp.simplify(c2[3] - 2 * f_**3 * g_ / (f_**2 - 1)) == 0
    qs = sp.series(qv, eta, 0, 3).removeO()
    ok_q = sp.simplify(qs.coeff(eta, 1) - g_) == 0
    phi2 = sp.series(pv / Fs + 2 / ((eta**2 + 1) * (eta**2 + 2)), eta, 0, 2).removeO()
    ok_phi = sp.simplify(phi2.coeff(eta, 0) - 1) == 0
    # a4 does not enter l1, l2 at eta^3: put a4 free
    a4s = sp.Symbol("a4s")
    Fs2 = f_ + g_ * eta + sol[a2] * eta**2 + sol[a3] * eta**3 + a4s * eta**4
    p2, q2 = eta * sp.diff(Fs2, eta), eta**2 * sp.diff(Fs2, eta, 2) + eta * sp.diff(Fs2, eta)
    l1b = sp.series(sp.expand((eta**2 + 2) * p2**2 + 2 * Fs2 * q2 - 2 * p2 * Fs2), eta, 0, 4).removeO()
    ok_a4 = sp.simplify(l1b.coeff(eta, 3) - c1[3]) == 0
    # sign of the leading coefficient of l1 in the classes
    check("lead0", ok_a2 and ok_a3 and ok_l1 and ok_l2 and ok_q and ok_phi and ok_a4,
          f"roots of order eta^0 of N in a2: {roots_a2}; a2 = -g^2/(2f), F''(0) = -g^2/f {ok_a2}; a3 = note's {ok_a3} (own a3 = {a3_own}); "
          f"l1 = 2fg/(f^2-1) eta^3 {ok_l1}; l2 = 2 f^3 g/(f^2-1) eta^3 {ok_l2}; q = g eta {ok_q}; phi2(0) = 1 {ok_phi}; "
          f"a4 does not enter l1 at eta^3 {ok_a4}")


# ---------------------------------------------------------------------------------------------------------------
def check_pole():
    D = sp.expand(R3P.det())
    S01 = S01P
    lhs = sp.expand(sp.cancel(hP * (S00P * S11P - S01**2)) - D)
    if MUT == "pole-id":
        lhs = sp.expand(sp.cancel(hP * (S00P * S11P + S01**2)) - D)
    # w L1 = (-S01/(h w), w, 0) with w^2 = -S11/h: its first component squared is -S00/h on N = 0 (D = 0)
    # S01^2/(h^2 w^2) = S01^2/(-h S11) ; S01^2 = S00 S11 - D/h  ->  = -S00/h + D/(h^2 S11)
    comp = sp.cancel(S01**2 / (-hP * S11P) - (-S00P / hP + D / (hP**2 * S11P)))
    ok = lhs == 0 and sp.simplify(comp) == 0
    check("pole", ok, f"D - h (S00 S11 - S01^2) = {lhs}; (w L1)_0^2 = -S00/h + D/(h^2 S11) exactly: {sp.simplify(comp) == 0}. "
          "So on N = 0, S01^2 = S00 S11, and w L1 stays finite where S11 has an even zero (S00/h finite)")


# ---------------------------------------------------------------------------------------------------------------
_poly = sp.Poly(NP, F2)
_coef = [sp.lambdify((eta, F, F1), c, "numpy") for c in _poly.all_coeffs()]  # c3, c2, c1, c0
_Nfun = sp.lambdify((eta, F, F1, F2), NP, "numpy")
_Nscale = sp.lambdify((eta, F, F1, F2), sum(sp.Abs(t) for t in sp.Add.make_args(NP)), "numpy")


def sigma_expr():
    sig = SIGP
    if MUT == "flow-sig":
        sig = sp.expand(sig - F1**2 * eta**2 * F * F2)
    return sig


_SIG = sigma_expr()
_Sfun = sp.lambdify((eta, F, F1, F2), _SIG, "numpy")
_Sscale = sp.lambdify((eta, F, F1, F2), sum(sp.Abs(t) for t in sp.Add.make_args(sp.expand(SIGP))), "numpy")


def check_sample():
    n0 = NP
    Nf, Nsc, coefs = _Nfun, _Nscale, _coef
    if MUT == "samp-n":
        n0 = sp.expand(NP + F**3 * F2**3 * eta**2)
        Nf = sp.lambdify((eta, F, F1, F2), n0, "numpy")
        Nsc = sp.lambdify((eta, F, F1, F2), sum(sp.Abs(t) for t in sp.Add.make_args(n0)), "numpy")
        coefs = [sp.lambdify((eta, F, F1), c, "numpy") for c in sp.Poly(n0, F2).all_coeffs()]
    rng = np.random.default_rng(5810)
    sfun, sscale = _Sfun if MUT != "samp-n" else sp.lambdify((eta, F, F1, F2), SIGP, "numpy"), _Sscale

    def roots_for(e, Fv, F1v):
        c = [cf(e, Fv, F1v) for cf in coefs]
        out = []
        for r_ in np.roots(c):
            if abs(r_.imag) > 1e-6 * (1 + abs(r_.real)):
                continue
            x = r_.real
            for _ in range(8):  # Newton polish on the real cubic
                v = ((c[0] * x + c[1]) * x + c[2]) * x + c[3]
                d = (3 * c[0] * x + 2 * c[1]) * x + c[2]
                if d == 0:
                    break
                x -= v / d
            if abs(Nf(e, Fv, F1v, x)) <= 1e-12 * Nsc(e, Fv, F1v, x):
                out.append(x)
        return out

    def batch(count, gen):
        mx, nroots, nbad, nclose, worst = -np.inf, 0, 0, 0, None
        for _ in range(count):
            e, Fv, F1v = gen()
            for x in roots_for(e, Fv, F1v):
                nroots += 1
                sv = sfun(e, Fv, F1v, x) / sscale(e, Fv, F1v, x)
                if sv > mx:
                    mx, worst = sv, (e, Fv, F1v, x)
                if sv > 1e-9:
                    nbad += 1
                if sv > -1e-3:
                    nclose += 1
        return mx, nroots, nbad, nclose, worst

    def gen_wide():
        e = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
        Fv = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
        F1v = rng.choice([-1, 1]) * 10 ** rng.uniform(-3, 3)
        return e, Fv, F1v

    def gen_z2():
        # on the line p = p_Z2 (1 + delta): one real root of the cubic is at q_Z2 when delta = 0
        e = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 1.5)
        Fv = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
        pz = -2 * Fv / ((e**2 + 1) * (e**2 + 2))
        delta = rng.choice([-1, 1]) * 10 ** rng.uniform(-6, -1)
        pv = pz * (1 + delta)
        return e, Fv, pv / e

    def gen_z1():
        e = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 1.5)
        Fv = rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
        pz = -2 * Fv / (e**2 + 2)
        delta = rng.choice([-1, 1]) * 10 ** rng.uniform(-6, -1)
        return e, Fv, pz * (1 + delta) / e

    nw = NSAMP
    r_w = batch(nw, gen_wide)
    r_2 = batch(max(nw // 4, 1), gen_z2)
    r_1 = batch(max(nw // 4, 1), gen_z1)
    # the test can fail: Sigma > 0 at random jets off N = 0
    cnt = 0
    for _ in range(20000):
        e, Fv, F1v = gen_wide()
        x = rng.normal() * 10 ** rng.uniform(-2, 2)
        if sfun(e, Fv, F1v, x) > 0:
            cnt += 1
    ok = all(r[0] <= 1e-9 and r[2] == 0 for r in (r_w, r_2, r_1)) and r_w[1] >= 10000 and r_2[3] >= 100 and cnt > 100
    w = r_w[4]
    check("sample_n0", ok,
          f"real roots of N = 0: wide {r_w[1]} roots, max Sigma/scale {r_w[0]:.3e}; near Z2 {r_2[1]} roots, max {r_2[0]:.3e} "
          f"({r_2[3]} above -1e-3); near Z1 {r_1[1]} roots, max {r_1[0]:.3e}; roots with Sigma/scale > 1e-9: "
          f"{r_w[2] + r_2[2] + r_1[2]}; Sigma > 0 at {cnt} of 20000 random jets off N = 0 (so the test can fail); "
          f"worst wide point (eta, F, F', F'') = {tuple(float(v) for v in w) if w else None}")


# ---------------------------------------------------------------------------------------------------------------
_fl = {}


def series_start(fv, gv, e0):
    sol, (a2, a3, a4, a5), _ = series_solution()
    if "fn" not in _fl:
        Fs = f_ + g_ * eta + sol[a2] * eta**2 + sol[a3] * eta**3 + sol[a4] * eta**4
        _fl["fn"] = sp.lambdify((eta, f_, g_), [Fs, sp.diff(Fs, eta), sp.diff(Fs, eta, 2)], "numpy")
    return _fl["fn"](e0, fv, gv)


_NDER = [sp.lambdify((eta, F, F1, F2), sp.diff(NP, v), "numpy") for v in (eta, F, F1, F2)]


def proj_f2(e, Fv, F1v, F2v):
    """Newton on F'' for N(eta, F, F', .) = 0 from the state's F''."""
    for _ in range(4):
        d = _NDER[3](e, Fv, F1v, F2v)
        if d == 0:
            break
        F2v -= _Nfun(e, Fv, F1v, F2v) / d
    return F2v


def rhs_implicit(e, y):
    """Route 1: the state (F, F', F'') with F''' from d/d eta of N = 0 (no choice of root anywhere)."""
    f2 = proj_f2(e, y[0], y[1], y[2])
    d = _NDER[3](e, y[0], y[1], f2)
    f3 = -(_NDER[0](e, y[0], y[1], f2) + y[1] * _NDER[1](e, y[0], y[1], f2) + f2 * _NDER[2](e, y[0], y[1], f2)) / d
    return [y[1], f2, f3]


def make_rhs():
    """Route 2: the state (F, F'), F'' the real root of the cubic nearest the previous one."""
    last = [0.0]

    def root(e, Fv, F1v):
        c = [cf(e, Fv, F1v) for cf in _coef]
        x = last[0]
        for _ in range(60):
            v = ((c[0] * x + c[1]) * x + c[2]) * x + c[3]
            d = (3 * c[0] * x + 2 * c[1]) * x + c[2]
            if d == 0:
                break
            dx = v / d
            x -= dx
            if abs(dx) <= 1e-15 * (1 + abs(x)):
                break
        if abs(_Nfun(e, Fv, F1v, x)) > 1e-11 * _Nscale(e, Fv, F1v, x) or abs(x - last[0]) > 0.5 * (1 + abs(last[0])):
            rs = [r_.real for r_ in np.roots(c) if abs(r_.imag) < 1e-6 * (1 + abs(r_.real))]
            if not rs:
                raise FloatingPointError("no real root")
            x = min(rs, key=lambda z: abs(z - last[0]))
        last[0] = x
        return x

    def rhs(e, y):
        return [y[1], root(e, y[0], y[1])]

    return rhs, last, root


def phi2f(e, Fv, F1v):
    c = 3 if MUT == "flow-phi2" else 2
    return e * F1v / Fv + 2 / ((e**2 + 1) * (e**2 + c))


def flow(fv, gv, sign, route, emax=40.0, e0=2e-3, rtol=1e-13):
    """Continue N = 0 from the series at sign*e0 to sign*emax, or to F = 1e-3 f, or to the solver's stall.
    Returns state(e) -> (F, F', F'') on the dense output, and the end."""
    e_start = sign * e0
    y0 = series_start(fv, gv, e_start)

    def ev_small(e, y):
        return abs(y[0]) - 1e-3 * abs(fv)

    ev_small.terminal = True
    ev_small.direction = -1
    if route == "implicit":
        sol = solve_ivp(rhs_implicit, (e_start, sign * emax), list(y0), method="DOP853", rtol=rtol, atol=1e-16,
                        dense_output=True, events=ev_small, max_step=0.05)

        def state(e):
            y = sol.sol(e)
            return y[0], y[1], proj_f2(e, y[0], y[1], y[2])
    else:
        rhs, last, root = make_rhs()
        last[0] = y0[2]
        sol = solve_ivp(rhs, (e_start, sign * emax), [y0[0], y0[1]], method="DOP853", rtol=rtol, atol=1e-16,
                        dense_output=True, events=ev_small, max_step=0.05)
        rhs2, last2, root2 = make_rhs()
        last2[0] = y0[2]

        def state(e):
            y = sol.sol(e)
            return y[0], y[1], root2(e, y[0], y[1])

    return sol, state, e_start


def analyze(fv, gv, sign, label, route="implicit", rtol=1e-13):
    sol, state, e_start = flow(fv, gv, sign, route, rtol=rtol)
    e_end = float(sol.t[-1])
    es = np.linspace(e_start, e_end * (1 - 1e-9) if route == "implicit" else e_end, 6000)
    es = es[np.argsort(abs(es))]
    if route != "implicit":  # route 2 tracks roots: reset along the sorted grid
        state = flow(fv, gv, sign, route, rtol=rtol)[1]
    St = np.array([state(e) for e in es])
    Fv, F1v, F2s = St[:, 0], St[:, 1], St[:, 2]
    Sg = _Sfun(es, Fv, F1v, F2s)
    sc = _Sscale(es, Fv, F1v, F2s)
    ratio = Sg / sc
    pv = es * F1v
    qv = es**2 * F2s + es * F1v
    l1 = (es**2 + 2) * pv**2 + 2 * Fv * qv - 2 * pv * Fv
    l2 = (es**2 + 1) * l1 + 2 * es**2 * pv * Fv
    with np.errstate(all="ignore"):
        idr = np.abs(Sg + qv**2 * l2 / (es**2 * l1)) / sc
    sel = (np.abs(es) > 1e-2) & (np.abs(Fv) > 1e-2 * abs(fv))
    ns = np.sign(fv) * 1.0
    qn = qv * ns  # q changes sign with F, not with the mirror
    phi = np.array([phi2f(e, a, b) for e, a, b in zip(es, Fv, F1v)])
    zs = []
    for i in range(len(es) - 1):
        if phi[i] * phi[i + 1] < 0:
            def fz(e):
                y = state(e)
                return phi2f(e, y[0], y[1])
            zs.append(brentq(fz, es[i], es[i + 1], xtol=1e-15, rtol=1e-14))
    iw = int(np.nanargmax(np.where(sel, idr, 0.0)))
    rec = dict(worst=(float(es[iw]), float(Fv[iw]), float(F1v[iw]), float(F2s[iw])), label=label, e_end=e_end, Fend=float(Fv[-1]), maxratio=float(np.max(ratio[sel])), sgnF1=set(np.sign(F1v)),
               qsign=set(np.sign(qn[sel])), l1sign=set(np.sign(l1[sel])), idr=float(np.max(idr[sel])), zeros=zs, route=route,
               maxratio_all=float(np.max(ratio)))
    zinfo = []
    for z in zs:
        y = state(z)
        zinfo.append((z, float(_Sfun(z, *y) / _Sscale(z, *y))))
    rec["zinfo"] = zinfo
    if zs:
        z = zs[0]
        od = []
        for d in (1e-2, 1e-3, 1e-4):
            vals = []
            for sgn in (1, -1):
                ee = z * (1 + sgn * d)
                vals.append(float(_Sfun(ee, *state(ee))))
            od.append(vals)
        rec["order"] = od
    return rec


MEMBERS = [  # (f, g, sign of eta, expected class)
    (0.5, -1.0, 1, "A"), (0.3, -0.2, 1, "A"), (0.9, -3.0, 1, "A"), (0.5, -0.05, 1, "A"), (0.7, -0.5, 1, "A"),
    (2.0, -1.0, 1, "B"), (1.5, -5.0, 1, "B"), (3.0, -0.3, 1, "B"),
    (0.5, 1.0, 1, "P"), (2.0, 1.0, 1, "P"), (0.8, 0.1, 1, "P"),
    (-0.5, 1.0, 1, "A"), (0.5, 1.0, -1, "A"), (-2.0, 1.0, 1, "B"), (2.0, 1.0, -1, "B"), (-0.5, -1.0, -1, "A"),
]


def judge(r, cl, idbar, margin_bar=1e-3):
    msgs = []
    nzero = len(r["zeros"])
    if r["idr"] > idbar:
        msgs.append(f"identity residual {r['idr']:.1e}")
    if len(r["sgnF1"]) != 1:
        msgs.append("F' changes sign")
    if cl in ("A", "B") and r["qsign"] != {-1.0}:
        msgs.append(f"q.sign(F(0)) not < 0: {r['qsign']}")
    if cl == "A":
        if r["maxratio"] > 1e-9:
            msgs.append(f"Sigma/scale up to {r['maxratio']:.2e}")
        if nzero != 1:
            msgs.append(f"{nzero} zeros of phi2")
        elif abs(r["zinfo"][0][1]) > 1e-9:
            msgs.append(f"Sigma/scale at the phi2 zero {r['zinfo'][0][1]:.2e}")
        if r["l1sign"] != {1.0}:
            msgs.append(f"l1 sign {r['l1sign']}")
    elif cl == "B":
        if r["maxratio"] > -margin_bar:
            msgs.append(f"Sigma/scale max {r['maxratio']:.2e} not < -{margin_bar}")
        if r["l1sign"] != {-1.0}:
            msgs.append(f"l1 sign {r['l1sign']}")
    else:
        if r["maxratio"] > -margin_bar:
            msgs.append(f"Sigma/scale max {r['maxratio']:.2e} not < -{margin_bar}")
    return msgs


def run_members(route, subset=None, idbar=1e-8):
    recs, bad = [], []
    for fv, gv, sg, cl in MEMBERS:
        if subset is not None and cl not in subset:
            continue
        try:
            r = analyze(fv, gv, sg, f"({fv}, {gv}) eta{'>' if sg > 0 else '<'}0", route)
        except Exception as ex:  # noqa: BLE001
            bad.append(f"({fv}, {gv}, {sg}): {type(ex).__name__} {ex}")
            continue
        r["class"] = cl
        recs.append(r)
        msgs = judge(r, cl, idbar)
        if msgs:
            bad.append(f"{r['label']}: " + "; ".join(msgs))
    return recs, bad


def show(recs):
    for r in recs:
        zi = ", ".join(f"eta_z = {z:.10f} (Sigma/scale {s:+.1e})" for z, s in r["zinfo"]) or "no zero of phi2"
        print(f"  {r['label']:<22} class {r['class']}, end eta = {r['e_end']:.6g}, F_end = {r['Fend']:.2e}, "
              f"max Sigma/scale = {r['maxratio']:+.3e}, {zi}, id. residual {r['idr']:.1e}")
    for r in recs:
        if "order" in r and r["class"] == "A":
            o = r["order"]
            rat = [abs(o[i][0]) / abs(o[i + 1][0]) for i in range(2)]
            print(f"  order of the zero, {r['label']}: Sigma at eta_z(1 +- d), d = 1e-2, 1e-3, 1e-4: "
                  + "; ".join(f"{v[0]:+.3e}, {v[1]:+.3e}" for v in o) + f"; ratios of successive |Sigma|: {rat[0]:.1f}, {rat[1]:.1f}")


def check_members():
    t0 = time.time()
    recs, bad = run_members("implicit", idbar=1e-3)
    show(recs)
    check("members", not bad and len(recs) == len(MEMBERS),
          f"{len(recs)}/{len(MEMBERS)} members continued from the series by route 1 (state F, F', F''; F''' from N = 0; "
          f"DOP853 rtol 1e-13; {time.time() - t0:.0f} s); failures: {bad or 'none'}")
    # the identity residual near the F -> 0 ends is float cancellation: redo it at 50 digits at the worst state of each side
    mp.mp.dps = 50
    fN = sp.lambdify((eta, F, F1, F2), NP, "mpmath")
    fNd = sp.lambdify((eta, F, F1, F2), sp.diff(NP, F2), "mpmath")
    fS = sp.lambdify((eta, F, F1, F2), SIGP, "mpmath")
    fSc = sp.lambdify((eta, F, F1, F2), sum(sp.Abs(t) for t in sp.Add.make_args(SIGP)), "mpmath")
    worst_mp = 0.0
    for r in recs:
        e_, Fv_, F1_, F2_ = (mp.mpf(v) for v in r["worst"])
        F2m = F2_
        for _ in range(60):  # Newton on N(eta, F, F', .) = 0 at 50 digits
            F2m -= fN(e_, Fv_, F1_, F2m) / fNd(e_, Fv_, F1_, F2m)
        pm, qm = e_ * F1_, e_**2 * F2m + e_ * F1_
        l1m = (e_**2 + 2) * pm**2 + 2 * Fv_ * qm - 2 * pm * Fv_
        l2m = (e_**2 + 1) * l1m + 2 * e_**2 * pm * Fv_
        res = abs(fS(e_, Fv_, F1_, F2m) + qm**2 * l2m / (e_**2 * l1m)) / fSc(e_, Fv_, F1_, F2m)
        worst_mp = max(worst_mp, float(res))
    print(f"  identity Sigma = -q^2 l2/(eta^2 l1) at the worst state of each of the {len(recs)} sides, at 50 digits (F'' re-solved from N = 0): "
          f"max relative residual {worst_mp:.2e}")
    if worst_mp > 1e-30:
        RESULTS.append(("members_mp", False))
        print("[FAIL] members_mp: 50-digit identity residual above 1e-30")
    # the tolerance of the identity residual near the F -> 0 ends: same flow at a tighter rtol
    tight = []
    for fv, gv in ((0.9, -3.0), (0.5, -1.0)):
        a = analyze(fv, gv, 1, "tight", "implicit", rtol=1e-13)
        b = analyze(fv, gv, 1, "tighter", "implicit", rtol=1e-14)
        tight.append((fv, gv, a["idr"], b["idr"], a["zeros"][0], b["zeros"][0]))
    print("  identity residual at rtol 1e-13 vs 1e-14: " + "; ".join(f"({a}, {b}): {c:.1e} -> {d:.1e}, eta_z {e:.12f} vs {f_:.12f}" for a, b, c, d, e, f_ in tight))


def check_members_roots():
    t0 = time.time()
    recs1, _ = run_members("implicit", idbar=1e-3)
    recs2, bad = run_members("roots", subset=("A",), idbar=1e-6)
    show(recs2)
    cmp_bad = []
    by1 = {r["label"]: r for r in recs1}
    for r in recs2:
        a = by1.get(r["label"])
        if a is None:
            continue
        if r["zeros"] and a["zeros"]:
            d = abs(r["zeros"][0] - a["zeros"][0]) / abs(a["zeros"][0])
            if d > 1e-8:
                cmp_bad.append(f"{r['label']}: eta_z differs {d:.1e}")
        elif bool(r["zeros"]) != bool(a["zeros"]):
            cmp_bad.append(f"{r['label']}: zero count differs")
    check("members_roots", not bad and not cmp_bad,
          f"route 2 (state F, F'; F'' the nearest real root of the cubic; {time.time() - t0:.0f} s): failures against the judgments: "
          f"{bad or 'none'}; eta_z of route 2 against route 1 within 1e-8 relative: {cmp_bad or 'all agree'}")


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("derive", check_derive), ("ident", check_ident), ("ineq", check_ineq), ("lens", check_lens), ("zeros", check_zeros),
          ("symm", check_symm), ("lead0", check_lead0), ("pole", check_pole), ("sample_n0", check_sample), ("members", check_members),
          ("members_roots", check_members_roots)]

if __name__ == "__main__":
    t0 = time.time()
    print(f"review_sigma422.py  mutate={MUT}  nsamp={NSAMP}", flush=True)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"    ({name}: {time.time() - t1:.1f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS) - len(failed)}/{len(RESULTS)} checks pass; failed: {failed or 'none'}; total {time.time() - t0:.0f} s")
    if MUT is not None:
        tgt = MUTATIONS[MUT][0]
        print(f"control {MUT}: intended target {tgt}; failing {failed}")
    sys.exit(1 if failed else 0)
