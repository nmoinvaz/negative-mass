#!/usr/bin/env python3
"""Orbits of the conical ODE's branch II in the algebraic class at F(0) = 0 and the F ~ eta^(-2/5) class. (issue #346)

t = ln eta, T = -t, P = F_t, Q = F_tt. Branch II of #185 is B = 0:
  B = (F^2 - 1) Q^2 + 2 F P^2 Q + 2 F P^3 + 2 P^4 = 0,  Q = (F P^2 + sr sqrt(D))/(1 - F^2),  D = P^3 (F^2 P + 2 (1 - F^2)(F + P)),
a second-order autonomous system F_t = P, P_t = Q(F, P); the terms eta^2 N2 + eta^4 N4 of #185 sec 1 are dropped and measured.
  S  symbolic         leading systems from B by sympy: fixed points, Jacobians, c and p against conical_eta0's table
  P1 planted_iia      #185's class F - f ~ c/|ln eta| through walk_t and walk_sigma: the nine printed ratios of #185
  P2 planted_selfsim  the shooter on F_tt = sqrt(2 F P^3), exact orbits F = (3/2)(T + T0)^(-1/2)
  P3 planted_big      the class-2 extraction on lambda_t = delta, delta_t = delta/2 (exact)
  R1 alg_class        shoot P0 at fixed F0 (t0 = -13.8): F ~ +-(3/2) T^(-1/2) at T = 1e5 within 1 %
  R2 big_class        orbits with F -> infinity: F ~ c eta^(-2/5) at T = 1e5 within 1 % (L = ln F carried, F never formed)
  D  dropped          eta^2 N2 + eta^4 N4 against N0 along the orbits, and B = 0 at the sampled states
Usage: conical_classes.py [--mutate=NAME] [--only=a,b] [--no-controls] [--logdir=DIR] [--dump=DIR] [--dry-controls]
Exit 1 if a check fails or a control does not fire. A control runs only the checks it names.
Controls: sym-b (S), pl-root (P1), pl-coef (P2), pl-exp (P3), alg-exp, alg-coef, alg-root (R1), big-exp, big-root (R2), drop-s (D).
"""
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

_argv, sys.argv = sys.argv, [sys.argv[0]]  # conical_eta0 and det_classify read sys.argv at import
sys.path.insert(0, HERE)
import conical_eta0 as ce  # noqa: E402
sys.argv = _argv

RESULTS = []
SERIES = {"alg": {}, "big": {}}  # information only, written by --dump=DIR for the graph; no check reads it
T0 = 13.8  # every orbit starts at t0 = -13.8 as in #185's iia_exists
P_BIG = sp.Rational(2, 5)  # class 2 coordinates lambda = L + (2/5) t; the table's root is checked in `symbolic`
SR1 = {"plain": +1.0, "pl-root": -1.0}


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


# ---------------------------------------------------------------------------------------------------------------
# the branch: Q from B = 0, own algebra (checked against conical_eta0.branch2_rate in `dropped`)
# ---------------------------------------------------------------------------------------------------------------
def disc(F, P):
    return P**3 * (F * F * P + 2 * (1 - F * F) * (F + P))


def branch_Q(F, P, sr):
    return (F * P * P + sr * math.sqrt(max(disc(F, P), 0.0))) / (1 - F * F)


def Bres(F, P, Q):
    """B and the sum of its monomials' sizes"""
    t = [(F * F - 1) * Q * Q, 2 * F * P * P * Q, 2 * F * P**3, 2 * P**4]
    return sum(t), sum(abs(x) for x in t)


def ev(fn, direction):
    def e(t, y):
        return fn(t, y)
    e.terminal = True
    e.direction = direction
    return e


def walk_t(rhs, y0, t_end, events=(), dense=True, t0=-T0, atol=1e-40):
    return solve_ivp(rhs, [t0, t_end], list(y0), method="DOP853", rtol=1e-12, atol=atol, events=list(events), dense_output=dense)


def walk_sigma(F0, P0, sr, T_end, a, b, qfun=None):
    """independent formulation: X = F T^a, Y = P T^b, b = a + 1 or 2, in sigma = ln T (T = -t), Radau."""
    qf = qfun or (lambda F, P: branch_Q(F, P, sr))

    def rhs(s, y):
        T = math.exp(s)
        F, P = y[0] * T ** (-a), y[1] * T ** (-b)
        return [a * y[0] - y[1] * T ** (a + 1 - b), b * y[1] - qf(F, P) * T ** (b + 1)]

    s0 = math.log(T0)
    sol = solve_ivp(rhs, [s0, math.log(T_end)], [F0 * T0**a, P0 * T0**b], method="Radau", rtol=1e-12, atol=1e-30, dense_output=True)
    return sol


def sigma_FP(sol, T, a, b):
    y = sol.sol(math.log(T))
    return y[0] * T ** (-a), y[1] * T ** (-b)


# ---------------------------------------------------------------------------------------------------------------
# S symbolic
# ---------------------------------------------------------------------------------------------------------------
def c_symbolic():
    E, Nt, e = ce.to_t(ce.N_expr())
    N0 = sp.Poly(Nt, e).coeff_monomial(1)
    Fs, Ps, Qs = ce.Fs, ce.Ps, ce.Qs
    A = Fs * (Ps - Qs) - Ps**2
    B = sp.cancel(N0 / (-2 * A))  # B from N itself, not from #185's hand-coded factor
    polyB = sp.fraction(B)[1] == 1
    same_as_185 = sp.expand(B - ce.AB_factors()[1]) == 0
    if MUT == "sym-b":  # B with 3 F P^3 in place of 2 F P^3
        B = B + Fs * Ps**3
    # class 1: F = phi/x, P = pi/x^3, Q = q/x^5, x = sqrt(T): the x^0 part of B x^10
    phi, pi_, q, x = sp.symbols("phi pi q x", positive=True)
    Bx = sp.expand(sp.expand(B.subs({Fs: phi / x, Ps: pi_ / x**3, Qs: q / x**5})) * x**10)
    powers = [m[0] for m in sp.Poly(sp.expand(Bx * x**20), x).monoms()]
    lead = Bx.coeff(x, 0)
    only_nonpos = max(powers) == 20
    qs = sp.solve(lead, q)
    ok1 = polyB and only_nonpos and len(qs) == 1
    fp, ev1, c_alg, pi_fp = [], None, None, None
    if ok1:
        sys1 = sp.Matrix([phi / 2 - pi_, sp.Rational(3, 2) * pi_ - qs[0]])  # sigma = ln T
        fp = [s_ for s_ in sp.solve(list(sys1), [phi, pi_], dict=True) if all(v_.is_positive for v_ in s_.values())]
        ok1 = len(fp) == 1
    al = ce.regime_alg(E, sp.Integer(0))
    c_tab = sorted(al[0]["c"]) if al else None
    if ok1:
        ev1 = sorted(sp.simplify(sys1.jacobian([phi, pi_]).subs(fp[0])).eigenvals().keys())
        c_alg, pi_fp = fp[0][phi], fp[0][pi_]
        ok1 = (ev1 == [-1, sp.Rational(3, 4)] and c_tab == [-sp.Rational(3, 2), sp.Rational(3, 2)] and c_alg in c_tab and pi_fp == c_alg / 2
               and al[0]["gamma"] == sp.Rational(1, 2))
    # class 2: P = u F, Q = v F, eps = F^-2: B / F^4 = (1 - eps) v^2 + 2 u^2 v + 2 u^3 + 2 u^4
    u, v, ep, Fp = sp.symbols("u v eps Fp", real=True)
    Bu = sp.expand(sp.expand(B.subs({Fs: Fp, Ps: u * Fp, Qs: v * Fp})) / Fp**4)
    Bu = sp.expand(Bu.subs(Fp, 1 / sp.sqrt(ep)))
    want = sp.expand((1 - ep) * v**2 + 2 * u**2 * v + 2 * u**3 + 2 * u**4)
    same_u = sp.expand(Bu - want) == 0
    fix = sp.solve(sp.expand(want.subs({ep: 0, v: u**2})), u)  # v = u^2 is u_t = 0
    ustar = [s_ for s_ in fix if s_ != 0]
    w = sp.sqrt(u**3 * (u - 2 * (1 - ep) * (1 + u)))
    vr = (-u**2 + w) / (1 - ep)  # the root of B/F^4 = 0 with v = u^2 at the fixed point
    res0 = sp.simplify(sp.expand(want.subs(v, vr)))
    ut = vr - u**2
    slope = sp.simplify(sp.diff(ut.subs(ep, 0), u).subs(u, -sp.Rational(2, 5)))
    rate = sp.simplify(2 * sp.Rational(2, 5))  # eps_t = -2 u eps at u = -2/5
    pbig = ce.regime_big(E)["roots_p"]
    ok2 = (same_u and ustar == [-sp.Rational(2, 5)] and res0 == 0 and slope == sp.Rational(1, 2) and rate == sp.Rational(4, 5)
           and sp.Rational(2, 5) in pbig and -ustar[0] == P_BIG)
    check("symbolic", polyB and same_as_185 and ok1 and ok2,
          f"B = N0/(-2A) is a polynomial: {polyB}, equals #185's B: {same_as_185}; class 1: B x^10 has no positive power of x: {only_nonpos}, x^0 part {lead} = 0 gives q = {qs}; "
          f"fixed point phi = {c_alg}, pi = {pi_fp}, c of conical_eta0.regime_alg(E, 0) = {c_tab}, gamma = {al[0]['gamma'] if al else None}, Jacobian eigenvalues {ev1} (saddle); "
          f"class 2: B/F^4 = (1 - eps) v^2 + 2 u^2 v + 2 u^3 + 2 u^4: {same_u}, fixed u* = {ustar}, root v = u^2 there solves it: {res0 == 0}, slope of u_t = {slope}, "
          f"eps_t rate {rate}, p = 2/5 in regime_big roots {sorted(pbig)}")


# ---------------------------------------------------------------------------------------------------------------
# P1 planted: #185's class F - f ~ c/T
# ---------------------------------------------------------------------------------------------------------------
IIA_PRINTED = {  # conical_eta0_output.txt, iia_exists
    (0.5, 1e-3): (0.44312, 0.9995, 1.0000, 0.9992),
    (0.25, 1e-4): (0.22177, 0.9979, 1.0000, 0.9969),
    (0.75, 1e-3): (0.71496, 0.9997, 1.0000, 0.9996)}
IIA_WORST = 0.0031


def iia_stats(FP):
    """FP(T) -> (F, P). The quantities of #185's iia_exists: f_inf, P T^2 kappa/4, slope of P^(-1/2) over sqrt(kappa)/2, c from F over 2(1 - f^2)/f."""
    Te, ta, tb = 4.0e5, 2.0e5, 4.0e5
    fT, pT = FP(Te)
    kap = 2 * fT / (1 - fT * fT)
    ratio = pT * Te * Te * kap / 4
    sl = (FP(tb)[1] ** -0.5 - FP(ta)[1] ** -0.5) / (tb - ta)
    slr = sl / (math.sqrt(kap) / 2)
    cfit = (FP(ta)[0] - FP(tb)[0]) / (1 / ta - 1 / tb)
    cr = cfit / (2 * (1 - fT * fT) / fT)
    return fT, ratio, slr, cr


def c_planted_iia():
    sr = SR1["pl-root"] if MUT == "pl-root" else SR1["plain"]
    rows, ok, worst_print, worst_int, worst_dev, worst_f = [], True, 0.0, 0.0, 0.0, 0.0
    for (f0, p0), want in IIA_PRINTED.items():
        def rhs(t, y):
            return [y[1], branch_Q(y[0], y[1], sr)]
        sol = walk_t(rhs, [f0, p0], -4.0e5)
        if sol.status != 0:
            ok = False
            rows.append(f"({f0:g}, {p0:g}): walk_t did not reach T = 4e5 (status {sol.status}, stopped at T = {-sol.t[-1]:.4g}, F = {sol.y[0, -1]:.4g}, P = {sol.y[1, -1]:.4g})")
            continue
        FPt = lambda T: (sol.sol(-T)[0], sol.sol(-T)[1])  # noqa: E731
        st = iia_stats(FPt)
        sg = walk_sigma(f0, p0, sr, 4.0e5, 0, 2)
        FPs = lambda T: sigma_FP(sg, T, 0, 2)  # noqa: E731
        ss = iia_stats(FPs)
        d_int = max(abs(FPt(4e5)[0] / FPs(4e5)[0] - 1), abs(FPt(4e5)[1] / FPs(4e5)[1] - 1))
        dev = max(abs(st[1] - 1), abs(st[2] - 1), abs(st[3] - 1))
        dev_s = max(abs(ss[1] - 1), abs(ss[2] - 1), abs(ss[3] - 1))
        d_print = max(max(abs(st[i] - want[i]) for i in (1, 2, 3)), max(abs(ss[i] - want[i]) for i in (1, 2, 3)))
        d_f = max(abs(st[0] - want[0]), abs(ss[0] - want[0]))
        worst_print = max(worst_print, d_print)
        worst_int = max(worst_int, d_int)
        worst_dev = max(worst_dev, dev, dev_s)
        worst_f = max(worst_f, d_f)
        rows.append(f"({f0:g}, {p0:g}): f_inf {st[0]:.5f}, P T^2 kappa/4 = {st[1]:.4f}, slope ratio {st[2]:.4f}, c ratio {st[3]:.4f} (walk_sigma: {ss[1]:.4f}, {ss[2]:.4f}, {ss[3]:.4f}); "
                    f"F, P at 4e5 differ between integrators by {d_int:.1e}")
    ok = ok and len(rows) == 3 and worst_print < 1e-4 and worst_f < 2e-5 and abs(worst_dev - IIA_WORST) < 2e-4 and worst_int < 1e-7
    check("planted_iia", ok, f"#185's class F - f ~ c/T, sr = {sr:+.0f}, three orbits from t = -13.8 to T = 4e5 through walk_t and walk_sigma: " + "; ".join(rows)
          + f"; worst |difference to the nine printed ratios| {worst_print:.1e} (<1e-4), f_inf {worst_f:.1e} (<2e-5), worst deviation from the balance {worst_dev:.4f} (printed {IIA_WORST}, within 2e-4: "
          f"{abs(worst_dev - IIA_WORST):.1e}), integrators agree to {worst_int:.1e} (<1e-7)")


# ---------------------------------------------------------------------------------------------------------------
# the shooter (class 1, planted P2)
# ---------------------------------------------------------------------------------------------------------------
I_LO, I_HI = 1.0, 20.0  # band of the invariant I = F^3/P (9/2 on the separatrix)


def make_events(fold):
    def inv(t, y):
        return y[0] ** 3 / y[1] if y[1] != 0 else np.inf
    return [ev(lambda t, y: fold(y[0], y[1]), -1), ev(lambda t, y: inv(t, y) - I_LO, -1), ev(lambda t, y: inv(t, y) - I_HI, +1)]


TMAX = 1e20  # shooter depth; atol 1e-50 keeps P ~ T^(-3/2) ~ 1e-30 resolved


def classify(F0, P0, qfun, fold, Tmax=TMAX, dense=False):
    rhs = lambda t, y: [y[1], qfun(y[0], y[1])]  # noqa: E731
    sol = walk_t(rhs, [F0, P0], -Tmax, events=make_events(fold), dense=dense, atol=1e-50)
    names = ["fold", "low", "high"]
    kind, Te = "end", Tmax
    for nm, te in zip(names, sol.t_events):
        if len(te):
            kind, Te = nm, -te[0]
    return kind, Te, sol


def shoot(F0, qfun, fold, Tmax=TMAX):
    """bisection on P0 between I = 15 (small P: the orbit leaves with I > 20, 'high') and I = 1.5 ('low' or 'fold')"""
    a, b = F0**3 / 15.0, F0**3 / 1.5
    ka, kb = classify(F0, a, qfun, fold, Tmax)[:2], classify(F0, b, qfun, fold, Tmax)[:2]
    if ka[0] != "high" or kb[0] not in ("low", "fold"):
        return {"ok": False, "ends": (ka, kb), "P0": None, "iters": 0}
    it, surv = 0, None
    while it < 400:
        m = 0.5 * (a + b)
        if m == a or m == b:
            break
        k = classify(F0, m, qfun, fold, Tmax)[0]
        it += 1
        if k == "high":
            a = m
        elif k in ("low", "fold"):
            b = m
        else:  # the midpoint survives to Tmax: P0 is resolved to the depth of the shooter
            surv = m
            break
    ka, kb = classify(F0, a, qfun, fold, Tmax)[:2], classify(F0, b, qfun, fold, Tmax)[:2]
    return {"ok": True, "a": a, "b": b, "P0": surv if surv is not None else 0.5 * (a + b), "ends": (ka, kb), "iters": it, "survivor": surv is not None}


def fold_branch(F, P):
    return disc(F, P)


def fold_self(F, P):
    return F * P**3


def c_planted_selfsim():
    kappa = 3.0 if MUT == "pl-coef" else 2.0
    qf = lambda F, P: math.sqrt(max(kappa * F * P**3, 0.0))  # noqa: E731
    rows, ok = [], True
    worst_p, worst_f = 0.0, 0.0
    for F0 in (0.25, 0.5):
        r = shoot(F0, qf, fold_self)
        if not r["ok"]:
            ok = False
            rows.append(f"F0 = {F0}: bracket ends {r['ends']}")
            continue
        P0 = r["P0"]
        _, Te, sol = classify(F0, P0, qf, fold_self, Tmax=1e7, dense=True)
        Pex = 2.0 / 9.0 * F0**3
        T0s = 2.25 / F0**2 - T0
        Fex = 1.5 / math.sqrt(1e5 + T0s)
        dP, dF = abs(P0 / Pex - 1), abs(sol.sol(-1e5)[0] / Fex - 1) if Te > 1e5 else np.inf
        worst_p, worst_f = max(worst_p, dP), max(worst_f, dF)
        rows.append(f"F0 = {F0}: P0 = {P0:.15e} (exact {Pex:.15e}, rel {dP:.1e}), {r['iters']} bisections, ends {r['ends'][0][0]}/{r['ends'][1][0]} leaving at T = {r['ends'][0][1]:.2e}, "
                    f"{r['ends'][1][1]:.2e}, midpoint survived to T = {TMAX:.0e}: {r['survivor']}, F(1e5) / exact - 1 = {dF:.1e}")
    ok = ok and len(rows) == 2 and worst_p < 1e-9 and worst_f < 1e-6
    check("planted_selfsim", ok, f"F_tt = sqrt({kappa:g} F P^3), exact orbits F = (3/2)(T + T0)^(-1/2), P0 = (2/9) F0^3: " + "; ".join(rows)
          + f"; worst P0 error {worst_p:.1e} (<1e-9), worst F error at T = 1e5 {worst_f:.1e} (<1e-6)")


# ---------------------------------------------------------------------------------------------------------------
# R1 class 1: F ~ +-(3/2) T^(-1/2)
# ---------------------------------------------------------------------------------------------------------------
def info_sides():
    """information only: where the two sides of the separatrix at F0 = 0.25 go (P0 at I = F^3/P of 15 and of 1.5)"""
    F0, out = 0.25, []
    for name, P0 in (("small P0 = F0^3/15", F0**3 / 15), ("large P0 = F0^3/1.5", F0**3 / 1.5)):
        sol = walk_t(lambda t, y: [y[1], branch_Q(y[0], y[1], +1.0)], [F0, P0], -1e8, events=[ev(lambda t, y: fold_branch(y[0], y[1]), -1)], dense=False, atol=1e-50)
        F, P, T = sol.y[0, -1], sol.y[1, -1], -sol.t[-1]
        if len(sol.t_events[0]):
            out.append(f"{name}: fold D = 0 at T = {-sol.t_events[0][0]:.4g} (F = {F:.3g}, P = {P:.3g})")
        else:
            kap = 2 * F / (1 - F * F)
            out.append(f"{name}: reaches T = {T:.0e} with F = {F:.6f}, P T^2 kappa/4 = {P * T * T * kap / 4:.4f} (#185's class F - f ~ c/T)")
    print("[INFO] sides of the saddle orbit at F0 = 0.25 (not a check): " + "; ".join(out), flush=True)


def c_alg():
    c_bal = 1.0 if MUT == "alg-coef" else 1.5
    gam = 1.0 / 3.0 if MUT == "alg-exp" else 0.5
    flip = -1.0 if MUT == "alg-root" else 1.0
    out, ok = [], True
    sols = {}
    for F0 in (0.5, 0.25, 0.1, -0.25):
        sr = flip * (1.0 if F0 > 0 else -1.0)
        qf = lambda F, P, sr=sr: branch_Q(F, P, sr)  # noqa: E731
        r = shoot(F0, qf, fold_branch)
        if not r["ok"]:
            ok = False
            out.append(f"F0 = {F0:+g}: bracket ends not on different sides: {r['ends']}")
            continue
        P0 = r["P0"]
        kinds = (r["ends"][0][0], r["ends"][1][0])
        surv = min(r["ends"][0][1], r["ends"][1][1])
        _, Te, sol = classify(F0, P0, qf, fold_branch, Tmax=1e8, dense=True)
        sgn = 1.0 if F0 > 0 else -1.0
        cs = sgn * c_bal

        def bal(T):
            return cs * T**-gam, cs * gam * T ** (-gam - 1), cs * gam * (gam + 1) * T ** (-gam - 2)

        row = {}
        for T in (1e3, 1e4, 1e5, 1e6, 1e7):
            if T < Te:
                F, P = sol.sol(-T)
                Q = branch_Q(F, P, sr)
                bF, bP, bQ = bal(T)
                row[T] = (F / bF, P / bP, Q / bQ)
        SERIES["alg"][str(F0)] = [(float(T), *(float(x) for x in (sol.sol(-T)[0] / bal(T)[0], sol.sol(-T)[1] / bal(T)[1], branch_Q(*sol.sol(-T), sr) / bal(T)[2])))
                                  for T in sorted(set(np.logspace(math.log10(14.0), 7, 60)) | {10.0**k for k in range(2, 8)}) if T < Te]
        rr = row.get(1e5)
        in1 = rr is not None and all(abs(x - 1) < 0.01 for x in rr)
        ends_ok = kinds[0] == "high" and kinds[1] in ("low", "fold") and surv > 1e6
        # independent integrator
        sg = walk_sigma(F0, P0, sr, 1e5, 0.5, 1.5, qfun=qf)
        Fs_ = sigma_FP(sg, 1e5, 0.5, 1.5)[0]
        d_int = abs(Fs_ / sol.sol(-1e5)[0] - 1) if Te > 1e5 else np.inf
        ok = ok and in1 and ends_ok and d_int < 1e-6
        sols[F0] = (P0, sol, Te)
        out.append(f"F0 = {F0:+g} (sr {sr:+.0f}): P0 = {P0:.15e}, {r['iters']} bisections, ends {kinds[0]}/{kinds[1]} (leave at T >= {surv:.2e}), midpoint leaves at T = {Te:.2e}; "
                   + "; ".join(f"T = {T:.0e}: F, P, Q over balance {x[0]:.5f}, {x[1]:.5f}, {x[2]:.5f}" for T, x in row.items())
                   + f"; walk_sigma F(1e5) vs walk_t {d_int:.1e}")
    if 0.25 in sols and -0.25 in sols:
        mir = abs(sols[0.25][1].sol(-1e5)[0] + sols[-0.25][1].sol(-1e5)[0]) / abs(sols[0.25][1].sol(-1e5)[0])
    else:
        mir = np.inf
    ok = ok and len(sols) == 4 and mir < 1e-9
    check("alg_class", ok, f"balance F = +-{c_bal:g} T^(-{gam:.4g}), P = c g T^(-g-1), Q = c g (g+1) T^(-g-2); shot at t0 = -13.8, F0 in (0.5, 0.25, 0.1, -0.25), read at T = 1e5 "
          f"(criterion: each of the three ratios within 1 %; 1e3 to 1e7 information): " + " || ".join(out) + f"; mirror |F(0.25) + F(-0.25)|/|F| = {mir:.1e}")
    if MUT is None:
        info_sides()


# ---------------------------------------------------------------------------------------------------------------
# R2 class 2: F -> infinity, coordinates lambda = L + (2/5) t = ln(F eta^(2/5)), delta = u + 2/5
# ---------------------------------------------------------------------------------------------------------------
def big_rhs(sr):
    sig = -sr

    def rhs(t, y):
        lam, de = y
        u = de - 0.4
        eps = math.exp(-2 * lam + 0.8 * t)
        w = math.sqrt(max(u**3 * (u - 2 * (1 - eps) * (1 + u)), 0.0))
        if sig > 0:
            # u_t = v - u^2 = (w - 2 u^2 + eps u^2)/(1 - eps), and w - 2 u^2 = -u^3 (5 de - 2 eps (1 + u))/(w + 2 u^2):
            # no cancellation, so u_t is accurate relative to de (the plain form has a 1e-17 floor)
            ut = (-u**3 * (5 * de - 2 * eps * (1 + u)) / (w + 2 * u * u) + eps * u * u) / (1 - eps)
        else:
            ut = (-2 * u * u - w + eps * u * u) / (1 - eps)
        return [de, ut]
    return rhs


def big_events():
    def w2f(t, y):
        u, eps = y[1] - 0.4, math.exp(-2 * y[0] + 0.8 * t)
        return u**3 * (u - 2 * (1 - eps) * (1 + u))
    return [ev(w2f, -1), ev(lambda t, y: math.exp(-2 * y[0] + 0.8 * t) - 0.99, +1)]


def big_walk(F0, u0, sr, T_end=1e5, rhs=None):
    lam0 = math.log(F0) - 0.4 * T0
    rr = rhs or big_rhs(sr)
    sol = solve_ivp(rr, [-T0, -T_end], [lam0, u0 + 0.4], method="DOP853", rtol=1e-12, atol=1e-40, events=big_events() if rhs is None else [], dense_output=True)
    return sol


def lnc(sol, T, p):
    """ln c of the balance F = c eta^(-p) read at depth T: ln F - p T, with ln F = lambda + (2/5) T"""
    return sol.sol(-T)[0] + (0.4 - p) * T


def c_planted_big():
    p_fit = 1.0 / 3.0 if MUT == "pl-exp" else 0.4
    d0, lam0 = 0.3, 1.7
    sol = solve_ivp(lambda t, y: [y[1], y[1] / 2], [-T0, -1e5], [lam0, d0], method="DOP853", rtol=1e-12, atol=1e-40, dense_output=True)
    lnc_exact = lam0 - 2 * d0  # lambda = lam0 + 2 (delta - delta0), delta -> 0
    d_c = abs(lnc(sol, 1e5, p_fit) - lnc_exact)
    t1, t2 = -20.0, -30.0
    rate = (math.log(sol.sol(t2)[1]) - math.log(sol.sol(t1)[1])) / (t2 - t1)
    ok = sol.status == 0 and d_c < 1e-9 and abs(rate - 0.5) < 1e-6
    check("planted_big", ok, f"lambda_t = delta, delta_t = delta/2 (exact: delta = delta0 e^((t - t0)/2), ln c = lambda0 - 2 delta0 = {lnc_exact}), balance exponent {p_fit:.4g}: "
          f"fitted ln c at T = 1e5 differs by {d_c:.2e} (<1e-9), decay rate of delta {rate:.9f} (exact 0.5, within 1e-6)")


BIG_STARTS = [(3.0, -0.4), (3.0, -0.2), (10.0, -0.6), (1.5, -0.4), (5.0, -0.1)]


def c_big():
    sr = +1.0 if MUT == "big-root" else -1.0
    p_bal = 1.0 / 3.0 if MUT == "big-exp" else 0.4
    out, reached, ok_all = [], 0, True
    TREF = 40.0
    for F0, u0 in BIG_STARTS:
        sol = big_walk(F0, u0, sr)
        if sol.status != 0 and sol.t[-1] > -1e5:
            kind = "fold" if len(sol.t_events[0]) else ("F -> 1" if len(sol.t_events[1]) else "failed")
            out.append(f"(F0, u0) = ({F0:g}, {u0:g}): {kind} at T = {-sol.t[-1]:.3f}, F = {math.exp(sol.y[0, -1] + 0.4 * (-sol.t[-1])):.4g}, u = {sol.y[1, -1] - 0.4:.4f}")
            continue
        reached += 1
        T = 1e5
        lam, de = sol.sol(-T)
        u = de - 0.4
        eps = math.exp(-2 * lam - 0.8 * T)
        w2 = u**3 * (u - 2 * (1 - eps) * (1 + u))
        v = (-u * u - sr * math.sqrt(max(w2, 0.0))) / (1 - eps)
        logr = lnc(sol, T, p_bal) - lnc(sol, TREF, p_bal)
        rat = math.expm1(logr) if logr < 700 else math.inf
        cs = [math.expm1(lnc(sol, Tx, p_bal) - lnc(sol, TREF, p_bal)) if abs(lnc(sol, Tx, p_bal) - lnc(sol, TREF, p_bal)) < 700 else math.inf for Tx in (1e2, 1e3, 1e4, 1e5)]
        pfit = (sol.sol(-1e5)[0] - sol.sol(-1e4)[0]) / 9e4 + 0.4
        drate = (math.log(abs(sol.sol(-30.0)[1])) - math.log(abs(sol.sol(-20.0)[1]))) / (-10.0) if sol.sol(-30.0)[1] != 0 else float("nan")
        SERIES["big"][f"{F0:g},{u0:g}"] = [(float(Tx), float(sol.sol(-Tx)[1]), float(lnc(sol, Tx, p_bal) - lnc(sol, TREF, p_bal)))
                                           for Tx in sorted(set(np.logspace(math.log10(14.0), 5, 60)) | {20.0, 30.0, 40.0} | {10.0**k for k in range(2, 6)})]
        # (F, P) formulation to T = 30: F, P in the original variables
        F30 = math.exp(sol.sol(-30.0)[0] + 0.4 * 30.0)
        rr = lambda t, y: [y[1], branch_Q(y[0], y[1], sr)]  # noqa: E731
        sFP = walk_t(rr, [F0, u0 * F0], -30.0, dense=False)
        d_form = abs(sFP.y[0, -1] / F30 - 1) if sFP.status == 0 else np.inf
        ok = abs(rat) < 0.01 and abs(u / -0.4 - 1) < 0.01 and abs(v / 0.16 - 1) < 0.01 and all(abs(x) < 0.01 for x in cs) and d_form < 1e-8
        ok_all = ok_all and ok
        out.append(f"(F0, u0) = ({F0:g}, {u0:g}): ln c at T_ref {lnc(sol, TREF, p_bal):.9f}; F/(c eta^-{p_bal:.4g}) - 1 at T = 1e5: {rat:.3e}; c(T)/c(T_ref) - 1 at 1e2, 1e3, 1e4, 1e5: "
                   + ", ".join(f"{x:.1e}" for x in cs) + f"; u = {u:.9f}, v = {v:.9f} (v/(4/25) - 1 = {v / 0.16 - 1:.1e}); p from F over [1e4, 1e5]: {pfit:.9f}; "
                   f"decay of delta = u + 2/5 over T in [20, 30]: e^({drate:.4f} t); (F, P) at T = 30 differs by {d_form:.1e}")
    ok = ok_all and reached >= 3
    check("big_class", ok, f"balance F = c eta^(-{p_bal:.4g}) (c := F eta^p at T_ref = {TREF:g}), sr = {sr:+.0f}, orbits from t = -13.8 to T = 1e5 (ln F ~ 4e4, F never formed), "
          f"{reached} of {len(BIG_STARTS)} starts reach it (>= 3): " + " | ".join(out))


# ---------------------------------------------------------------------------------------------------------------
# D dropped terms
# ---------------------------------------------------------------------------------------------------------------
def c_dropped():
    E, _, _ = ce.to_t(ce.N_expr())
    En = ce.E_resid_numpy(E)
    mo = ce.monos(E, (ce.Fs, ce.Ps, ce.Qs, ce.Ss))
    terms = [(float(c), m) for m, c in mo.items()]

    def scale(F, P, Q, s):
        return sum(abs(c) * abs(F) ** m[0] * abs(P) ** m[1] * abs(Q) ** m[2] * s ** m[3] for c, m in terms)

    pts = []
    # class 1: shot P0 at F0 = 0.25 (inline, cheap); iia: (0.5, 1e-3); class 2: (3, -0.4) and (10, -0.6)
    qf = lambda F, P: branch_Q(F, P, +1.0)  # noqa: E731
    r = shoot(0.25, qf, fold_branch)
    s1 = classify(0.25, r["P0"], qf, fold_branch, Tmax=1e7, dense=True)[2]
    for T in (13.8, 20.0, 40.0):
        F, P = s1.sol(-T)
        pts.append((f"class 1 F0 = 0.25", T, F, P, +1.0))
    s2 = walk_t(lambda t, y: [y[1], branch_Q(y[0], y[1], +1.0)], [0.5, 1e-3], -40.0)
    for T in (13.8, 20.0, 40.0):
        F, P = s2.sol(-T)
        pts.append(("iia (0.5, 1e-3)", T, F, P, +1.0))
    for F0, u0 in ((3.0, -0.4), (10.0, -0.6)):
        sb = big_walk(F0, u0, -1.0, T_end=40.0)
        for T in (13.8, 20.0, 40.0):
            lam, de = sb.sol(-T)
            F = math.exp(lam + 0.4 * T)
            pts.append((f"class 2 ({F0:g}, {u0:g})", T, F, (de - 0.4) * F, -1.0))
    worst_s, worst_b, worst_x = 0.0, 0.0, 0.0
    rows = []
    for name, T, F, P, sr in pts:
        Q = branch_Q(F, P, sr)
        s = math.exp(1.0 * -T) if MUT == "drop-s" else math.exp(-2 * T)
        rel = abs(En(F, P, Q, s)) / scale(F, P, Q, s)
        b, bs = Bres(F, P, Q)
        q185 = ce.branch2_rate(F, P, sr)
        dx = abs(Q / q185 - 1) if q185 else np.inf
        worst_s, worst_b, worst_x = max(worst_s, rel), max(worst_b, abs(b) / bs), max(worst_x, dx)
        rows.append((name, T, rel))
    ok = worst_s <= 1e-9 and worst_b < 1e-12 and worst_x < 1e-12
    check("dropped", ok, f"|E(F, P, Q; s)| / (sum of the monomials) at {len(pts)} sampled states (T = 13.8, 20, 40 on class 1, the iia orbit and two class-2 orbits), s = "
          f"{'e^t' if MUT == 'drop-s' else 'e^(2t)'}: worst {worst_s:.2e} (<=1e-9); B = 0 at the same states to {worst_b:.1e} relative (<1e-12); Q equals conical_eta0.branch2_rate to {worst_x:.1e}; "
          + "; ".join(f"{n} T = {T:g}: {r:.1e}" for n, T, r in rows if T == 13.8))


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("symbolic", c_symbolic), ("planted_iia", c_planted_iia), ("planted_selfsim", c_planted_selfsim), ("planted_big", c_planted_big),
          ("alg_class", c_alg), ("big_class", c_big), ("dropped", c_dropped)]
MUTATIONS = {
    "sym-b": (["symbolic"], "B with 3 F P^3 in place of 2 F P^3"),
    "pl-root": (["planted_iia"], "sr = -1 in the planted class F - f ~ c/T"),
    "pl-coef": (["planted_selfsim"], "F_tt = sqrt(3 F P^3) in place of sqrt(2 F P^3)"),
    "pl-exp": (["planted_big"], "the extraction reads the exponent 1/3 in place of 2/5"),
    "alg-exp": (["alg_class"], "the balance is c T^(-1/3) in place of c T^(-1/2)"),
    "alg-coef": (["alg_class"], "the balance coefficient is 1 in place of 3/2"),
    "alg-root": (["alg_class"], "the shot uses the root sr of the other sign"),
    "big-exp": (["big_class"], "the balance is c eta^(-1/3) in place of c eta^(-2/5)"),
    "big-root": (["big_class"], "sr = +1 in place of -1 for the class-2 orbits"),
    "drop-s": (["dropped"], "s = e^t in place of e^(2t) in the dropped-terms check"),
}


def run_controls():
    logdir = OPTS.get("logdir", ".")
    allok = True
    for name, (targets, what) in MUTATIONS.items():
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--only={','.join(targets)}"]
        if "dry-controls" in OPTS:
            print("  ", " ".join(cmd))
            continue
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        txt = p.stdout + p.stderr
        fired = p.returncode != 0 and all(f"[FAIL] {t}" in txt for t in targets)
        extra = [ln for ln in txt.splitlines() if ln.startswith("[FAIL]") and not any(ln.startswith(f"[FAIL] {t}:") for t in targets)]
        allok &= fired and not extra
        print(f"[{'PASS' if fired and not extra else 'FAIL'}] control {name} ({what}): exit {p.returncode}, fails its targets {targets}: {fired}, others: {extra}, {time.time() - t0:.0f} s", flush=True)
        with open(os.path.join(logdir, f"control_{name}.log"), "w") as fh:
            fh.write(txt)
    return allok


def main():
    t0 = time.time()
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}, scipy {__import__('scipy').__version__}, sympy {sp.__version__}; mutate = {MUT}; only = {ONLY}", flush=True)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            try:
                fn()
            except Exception as ex:  # a check that raises has failed
                import traceback
                traceback.print_exc()
                check(name, False, f"raised {type(ex).__name__}: {ex}")
            print(f"    ({name}: {time.time() - t1:.1f} s)", flush=True)
    if "dump" in OPTS and MUT is None:
        import json
        with open(os.path.join(OPTS["dump"], "series.json"), "w") as fh:
            json.dump(SERIES, fh)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass in {time.time() - t0:.0f} s" + (f"; failed: {bad}" if bad else ""))
    ctrl_ok = True
    if MUT is None and ONLY is None and "no-controls" not in OPTS:
        ctrl_ok = run_controls()
    sys.exit(0 if not bad and ctrl_ok else 1)


if __name__ == "__main__":
    main()
