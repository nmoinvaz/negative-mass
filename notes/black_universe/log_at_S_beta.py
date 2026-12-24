#!/usr/bin/env python3
"""The V ln V term of #269's exact family at finite beta, in #321's ray chart (#327).

The family (b = 1, c = -1, K = kappa = 2/pi): ingoing chart, F = A(rho) - (1 + K rho) s/(1 + s), s = beta e^{K v}. The outgoing ray
d rho/dv = F/2 in V = e^{kappa v} is  V rho_V = F/(2 kappa).  With rho = sum_n V^n P_n(ln V) the order n = 1 is the resonance
P_1' = -beta/(2 kappa); every other order is solved uniquely.  Design, planted cases and declared mutation fire sets: log_at_S_beta.md Sec. 1-5.

Reused by import from log_at_S.py (#321, read-only): Fam, Fam.ray, Fam.Fin, check_B1, growing_values, amplitudes, Pi_of, build_background.

    log_at_S_beta.py series  [--mutate=K101s|a2s]               S0-S4   exact series over Q(kappa, beta, C)
    log_at_S_beta.py check M [--mutate=NAME]                    F1, P1-P3, T1
    log_at_S_beta.py check N --beta=B [--mutate=NAME]           N1-N3 at one beta, six rays
    log_at_S_beta.py mutations DIR PREFIX                       fired sets of DIR/PREFIX<name>_*.log against the declared ones
    mutations of check: K101 beta_sign narrow fit_bias reparam_sign

Status words as in AGENTS.md. Exit 1 when a check fails.
"""
import glob
import os
import re
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import log_at_S as L  # noqa: E402

ARGS = sys.argv[1:]
MUT = next((a.split("=", 1)[1] for a in ARGS if a.startswith("--mutate=")), None)
BETA = next((a.split("=", 1)[1] for a in ARGS if a.startswith("--beta=")), None)
L.MUT = {"K101": "rate", "beta_sign": "beta"}.get(MUT)       # #321's own mutations of the family
RESULTS = []
T0 = time.time()
N_ORD = 6


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def info(text):
    print(f"       {text}", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# series: V rho_V = F/(2 kappa), rho = sum V^n P_n(L), polynomials in L as coefficient lists, in a generic ring
# ----------------------------------------------------------------------------------------------------------------------
def padd(p, q):
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(max(len(p), len(q)))]


def pmul(p, q):
    if not p or not q:
        return []
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def pscale(p, c):
    return [c * x for x in p]


def smul(a, b, N):
    out = [[] for _ in range(N + 1)]
    for i in range(1, N + 1):
        if a[i]:
            for j in range(1, N + 1 - i):
                if b[j]:
                    out[i + j] = padd(out[i + j], pmul(a[i], b[j]))
    return out


def Acoef(k, kap, Q):
    """coefficient of y^k in A(y) = -y^2 + kappa (y + (y^2 + 1) arctan y)"""
    if k == 1:
        return 2 * kap
    if k == 2:
        return Q(-101, 100) if MUT == "a2s" else Q(-1)
    if k % 2 == 1:
        m = (k - 1) // 2
        return kap * Q(2 * (-1) ** (m + 1), 4 * m * m - 1)
    return Q(0)


def solve_series(beta, kap, C, N, ring, mode="real"):
    """P_1 .. P_N. mode: real (the family), pl_res (V rho_V = rho - beta V/(2 kappa)), pl_nonres (... - beta V^2/(2 kappa))."""
    Q, simp = ring
    rho = [[] for _ in range(N + 1)]
    g = [[] for _ in range(N + 1)]
    for m in range(1, N + 1):
        g[m] = [simp((-1) ** (m + 1) * beta ** m)]
    ak = {k: Acoef(k, kap, Q) for k in range(1, N + 2)}
    for n in range(1, N + 1):
        S = []
        if mode == "real":
            pw = rho
            for k in range(2, n + 1):
                pw = smul(pw, rho, N)
                S = padd(S, pscale(pw[n], ak[k] / (2 * kap)))
            rg = smul(rho, g, N)
            S = padd(S, pscale(padd(g[n], pscale(rg[n], kap)), -1 / (2 * kap)))
        elif (mode == "pl_res" and n == 1) or (mode == "pl_nonres" and n == 2):
            S = [-beta / (2 * kap)]
        S = [simp(x) for x in S]
        if n == 1:
            if MUT == "K101s" and mode == "real":
                P = [C]
            else:
                P = [C] + [S[j] / (j + 1) for j in range(len(S))]
        else:
            P = [0] * len(S)
            for j in range(len(S) - 1, -1, -1):
                nxt = (j + 1) * P[j + 1] if j + 1 < len(S) else 0
                P[j] = (S[j] - nxt) / (n - 1)
        rho[n] = [simp(x) for x in P]
    return rho


def residual(rho, beta, kap, N, ring):
    """V rho_V - F/(2 kappa) of the family, order by order (all of rho, terms to order N)"""
    Q, simp = ring
    g = [[] for _ in range(N + 1)]
    for m in range(1, N + 1):
        g[m] = [simp((-1) ** (m + 1) * beta ** m)]
    rhs = [[] for _ in range(N + 1)]
    pw = rho
    for k in range(1, N + 1):
        if k > 1:
            pw = smul(pw, rho, N)
        for n in range(1, N + 1):
            rhs[n] = padd(rhs[n], pscale(pw[n], Acoef(k, kap, Q) / (2 * kap)))
    rg = smul(rho, g, N)
    out = []
    for n in range(1, N + 1):
        r = padd(rhs[n], pscale(padd(g[n], pscale(rg[n], kap)), -1 / (2 * kap)))
        dP = [(j + 1) * rho[n][j + 1] for j in range(len(rho[n]) - 1)]
        lhs = padd(pscale(rho[n], n), dP)
        out.append([simp(x) for x in padd(lhs, pscale(r, -1))])
    return out


def is_zero(poly):
    return all(sp.simplify(x) == 0 for x in poly)


def coef(p, j):
    return p[j] if j < len(p) else 0


def run_series():
    kap, beta, C = L.KAP, sp.Symbol("beta"), sp.Symbol("C")
    ring = (lambda p, q=1: sp.Rational(p, q), sp.expand)
    y = sp.Symbol("y")
    t = time.time()
    rho = solve_series(beta, kap, C, N_ORD, ring)
    info(f"series to order {N_ORD}: {time.time() - t:.0f} s")
    P1, P2 = rho[1], rho[2]
    info(f"P_1 = {sp.factor(sum(c * sp.Symbol('L') ** j for j, c in enumerate(P1)))}")
    info(f"P_2 = {sum(sp.factor(c) * sp.Symbol('L') ** j for j, c in enumerate(P2))}")

    # S0 planted
    Aexpr = -y ** 2 + kap * (y + (y ** 2 + 1) * sp.atan(y))
    ser = sp.series(Aexpr, y, 0, 8).removeO()
    okA = all(sp.simplify(Acoef(k, kap, ring[0]) - ser.coeff(y, k)) == 0 for k in range(1, 8))
    bg = L.build_background(1)["rho"]
    r0 = [[c.subs(beta, 0) for c in P] for P in rho]
    okB = all(sp.simplify(coef(r0[n], 0) - L.DOM.to_sympy(bg[n]) * C ** n) == 0 and all(sp.simplify(c) == 0 for c in r0[n][1:]) for n in range(1, N_ORD + 1))
    pr = solve_series(beta, kap, C, 3, ring, "pl_res")
    okC = sp.simplify(pr[1][0] - C) == 0 and sp.simplify(coef(pr[1], 1) + beta / (2 * kap)) == 0 and len(pr[1]) == 2 and all(is_zero(pr[n]) for n in (2, 3))
    pn = solve_series(beta, kap, C, 3, ring, "pl_nonres")
    okD = len(pn[1]) == 1 and sp.simplify(pn[1][0] - C) == 0 and len(pn[2]) == 1 and sp.simplify(pn[2][0] + beta / (2 * kap)) == 0 and is_zero(pn[3])
    check("S0", "planted: (a) A's closed-form coefficients = sympy series of A; (b) beta = 0: P_n = g_n C^n with g from #321's build_background, n <= %d; "
          "(c) planted resonant ODE gives P_1 = C - (beta/2kappa) L, P_n = 0; (d) planted non-resonant gives P_1 = C, P_2 = -beta/(2kappa), no L" % N_ORD,
          okA and okB and okC and okD, f"a {okA}, b {okB}, c {okC}, d {okD}")

    # S1
    c1 = coef(P1, 1)
    res = residual(rho, beta, kap, N_ORD, ring)
    okres = all(is_zero(r) for r in res)
    ok1 = sp.simplify(c1 + beta / (2 * kap)) == 0 and sp.diff(c1, C) == 0 and okres
    check("S1", "order by order: the coefficient of V ln V in rho is -beta/(2 kappa), independent of C; the ODE residual vanishes through V^%d" % N_ORD,
          ok1, f"c1 = {sp.simplify(c1)}; dc1/dC = {sp.diff(c1, C)}; residual zero at orders 1..{N_ORD}: {okres}")

    # S2: reparametrization V -> V(1 + a beta ln V), first order in a
    Ls, a, Vs_ = sp.Symbol("L"), sp.Symbol("a"), sp.Symbol("V", positive=True)
    D1 = pscale(pmul([0, 1], padd(pscale(P1, 1), [(j + 1) * P1[j + 1] for j in range(len(P1) - 1)])), beta)
    dvl, dvl2 = coef(D1, 1), coef(D1, 2)
    ell = sp.log(1 + a * beta * Ls)
    direct = 0
    for n in (1, 2, 3):
        Pn = sum(rho[n][j] * (Ls + ell) ** j for j in range(len(rho[n])))
        direct += (Vs_ * (1 + a * beta * Ls)) ** n * Pn
    dd = sp.expand(sp.diff(direct, a).subs(a, 0))
    pol = sp.Poly(sp.expand(dd), Vs_, Ls)
    d_vl, d_vl2 = pol.coeff_monomial(Vs_ * Ls), pol.coeff_monomial(Vs_ * Ls ** 2)
    ok2 = (sp.simplify(dvl - beta * (C - beta / (2 * kap))) == 0 and sp.simplify(dvl2 + beta ** 2 / (2 * kap)) == 0 and sp.diff(dvl, C) == beta
           and sp.simplify(d_vl - dvl) == 0 and sp.simplify(d_vl2 - dvl2) == 0)
    check("S2", "rho_a(V) = rho(V(1 + a beta ln V)) to first order in a: the V ln V coefficient is -beta/(2kappa) + a beta (C - beta/(2kappa)); the V ln^2 V coefficient is -a beta^2/(2kappa); "
          "the substitution computed directly equals beta L V rho_V", ok2, f"D_VL = {sp.simplify(dvl)}, D_VL2 = {sp.simplify(dvl2)}; direct substitution: {sp.simplify(d_vl)}, {sp.simplify(d_vl2)}")

    # S3: K != kappa
    dl = sp.Symbol("delta", positive=True)
    e = -beta / (2 * kap * dl)
    rho_k = C * Vs_ + e * Vs_ ** (1 + dl)
    okk1 = sp.simplify(Vs_ * sp.diff(rho_k, Vs_) - rho_k + beta * Vs_ ** (1 + dl) / (2 * kap)) == 0
    lim = sp.limit(e * (Vs_ ** (1 + dl) - Vs_), dl, 0)
    okk2 = sp.simplify(lim + beta / (2 * kap) * Vs_ * sp.log(Vs_)) == 0
    check("S3", "K = (1 + delta) kappa: the order-1 solution is C V - (beta/(2 kappa delta)) V^(1+delta), no V ln V; the limit delta -> 0 of the difference of the two powers is -(beta/2kappa) V ln V",
          okk1 and okk2, f"ODE {okk1}; limit {lim}")

    # S4: linear limit to #321's Route A
    q = sp.sqrt(2) * c1 / beta
    ok4 = sp.simplify(q + sp.sqrt(2) / kap * sp.Rational(1, 2)) == 0 and sp.simplify(q.subs(kap, 2 / sp.pi) + sp.pi / sp.sqrt(2) * sp.Rational(1, 2)) == 0
    check("S4", "beta -> 0: the ln V coefficient of d_V (delta phi) = sqrt2 c1/beta equals -(sqrt2/kappa) c2 with c2 = 1/2 (#321 Route A, q = -c2/kappa), and -(pi/sqrt2) c2 at kappa = 2/pi", ok4, f"{sp.simplify(q)}")


# ----------------------------------------------------------------------------------------------------------------------
# check: rays through #321's Fam.ray
# ----------------------------------------------------------------------------------------------------------------------
KGRID = [mp.mpf(4) + mp.mpf(i) / 2 for i in range(13)] if MUT == "narrow" else range(10, 33)
BASIS_Q = [(0, 0), (0, 1)] if MUT == "fit_bias" else [(0, 0), (0, 1)] + [(1, j) for j in range(3)] + [(2, j) for j in range(4)]
BASIS_D = [(0, 0), (0, 1), (0, 2)] if MUT == "fit_bias" else [(0, j) for j in range(3)] + [(1, j) for j in range(4)] + [(2, j) for j in range(5)]
RAYS = [(1, "-0.5"), (1, "-1"), ("0.05", "-0.5"), ("0.05", "-1"), (1, "0"), (1, "0.5")]
HSTEP = mp.mpf("1e-8")


def sample_V():
    return [mp.mpf(10) ** (-mp.mpf(k) / 2) for k in KGRID]


def lsq(Vs, vals, basis):
    """least squares of vals(V) on columns V^m L^j; returns {(m, j): coefficient}"""
    with mp.workdps(50):
        cols = [[V ** m * mp.log(V) ** j for V in Vs] for (m, j) in basis]
        sc = [max(abs(x) for x in c) for c in cols]
        A = mp.matrix(len(Vs), len(basis))
        for i in range(len(Vs)):
            for k in range(len(basis)):
                A[i, k] = cols[k][i] / sc[k]
        x, _ = mp.qr_solve(A, mp.matrix([mp.mpf(v) for v in vals]))
        return {basis[k]: x[k] / sc[k] for k in range(len(basis))}


def ray_fits(fam, beta, Vb, U, with_D=True):
    wb, rb = mp.log(Vb), -U * Vb
    sol = fam.ray(wb, rb, beta)
    Vs = sample_V()
    qv = [sol(wb - mp.log(V)) / V for V in Vs]
    fq = lsq(Vs, qv, BASIS_Q)
    out = {"sol": sol, "wb": wb, "fq": fq, "c1": fq[(0, 1)], "C": fq[(0, 0)], "Vs": Vs, "q": qv}
    if with_D:
        sg = -1 if MUT == "reparam_sign" else 1
        Dv = []
        for V in Vs:
            lv = mp.log(V)
            vp, vm = V * (1 + sg * HSTEP * beta * lv), V * (1 - sg * HSTEP * beta * lv)
            Dv.append((sol(wb - mp.log(vp)) - sol(wb - mp.log(vm))) / (2 * HSTEP) / V)
        out["fD"] = lsq(Vs, Dv, BASIS_D)
    return out


def num_ring():
    return (lambda p, q=1: mp.mpf(p) / q, lambda x: x)


def series_at(beta, kap, C, V, N=N_ORD):
    rho = solve_series(beta, kap, C, N, num_ring())
    lv = mp.log(V)
    return sum(V ** n * sum(c * lv ** j for j, c in enumerate(rho[n])) for n in range(1, N + 1))


def run_N():
    fam = L.Fam()
    kap = fam.kap
    beta = mp.mpf(BETA)
    pred = -beta / (2 * kap)
    t0 = time.time()
    rows = []
    for Vb, U in RAYS:
        Vb, U = mp.mpf(Vb), mp.mpf(U)
        r = ray_fits(fam, beta, Vb, U)
        rows.append((Vb, U, r))
        info(f"ray beta {mp.nstr(beta, 3)}, V_b {mp.nstr(Vb, 3)}, U {mp.nstr(U, 3)}: c1 {mp.nstr(r['c1'], 14)} (predicted {mp.nstr(pred, 14)}), C {mp.nstr(r['C'], 14)}, "
             f"D_VL {mp.nstr(r['fD'][(0, 1)], 12)}, D_VL2 {mp.nstr(r['fD'][(0, 2)], 12)}; {time.time() - t0:.0f} s")
    bt = mp.nstr(beta, 3)
    # N1
    errs = [abs(r["c1"] / pred - 1) for _, _, r in rows]
    check("N1", f"beta = {bt}: coefficient of V ln V in rho from the fit against -beta/(2kappa), six rays, bar 1e-6 relative", max(errs) < mp.mpf("1e-6"),
          "relative errors " + ", ".join(mp.nstr(e, 3) for e in errs))
    # N2
    worst, cerr = mp.mpf(0), mp.mpf(0)
    for Vb, U, r in rows:
        sol, wb = r["sol"], r["wb"]
        V0 = mp.mpf("1e-4")
        rho0 = sol(wb - mp.log(V0))
        Cs = mp.findroot(lambda c: series_at(beta, kap, c, V0) - rho0, r["C"])
        cerr = max(cerr, abs(Cs - r["C"]) / max(1, abs(Cs)))
        for V in (mp.mpf("1e-5"), mp.mpf("1e-6"), mp.mpf("1e-8"), mp.mpf("1e-12")):
            rn = sol(wb - mp.log(V))
            worst = max(worst, abs(series_at(beta, kap, Cs, V) / rn - 1))
    check("N2", f"beta = {bt}: the order-by-order series (N = {N_ORD}, C matched at V = 1e-4) against the ray at V = 1e-5, 1e-6, 1e-8, 1e-12, bar 1e-12; C against the fit's constant, bar 1e-10",
          worst < mp.mpf("1e-12") and cerr < mp.mpf("1e-10"), f"max relative difference {mp.nstr(worst, 3)}; max C difference {mp.nstr(cerr, 3)}")
    # N3
    errs, errs2, Cs_, Ds_ = [], [], [], []
    for _, _, r in rows:
        C, d1, d2 = r["C"], r["fD"][(0, 1)], r["fD"][(0, 2)]
        sD = abs(beta) * (abs(C) + abs(beta) / (2 * kap))
        errs.append(abs(d1 - beta * (C - beta / (2 * kap))) / sD)
        errs2.append(abs(d2 + beta ** 2 / (2 * kap)) / (beta ** 2 / (2 * kap)))
        Cs_.append(C)
        Ds_.append(d1)
    n = len(Cs_)
    mC, mD = sum(Cs_) / n, sum(Ds_) / n
    slope = sum((c - mC) * (d - mD) for c, d in zip(Cs_, Ds_)) / sum((c - mC) ** 2 for c in Cs_)
    icpt = mD - slope * mC
    okreg = abs(slope / beta - 1) < mp.mpf("1e-6") and abs(icpt + beta ** 2 / (2 * kap)) < mp.mpf("1e-6") * max(abs(beta) * abs(c) for c in Cs_)
    check("N3", f"beta = {bt}: first-order reparametrization V -> V(1 + a beta ln V): the V ln V coefficient of d_a rho is beta(C - beta/2kappa) and the V ln^2 V coefficient -beta^2/(2kappa), "
          "bar 1e-6 relative to |beta|(|C| + |beta|/2kappa); regression of D_VL on C over the six rays: slope beta, intercept -beta^2/(2kappa)",
          max(errs) < mp.mpf("1e-6") and max(errs2) < mp.mpf("1e-6") and okreg,
          f"D_VL errors {', '.join(mp.nstr(e, 3) for e in errs)}; D_VL2 errors max {mp.nstr(max(errs2), 3)}; regression slope/beta - 1 = {mp.nstr(slope / beta - 1, 3)}, "
          f"intercept {mp.nstr(icpt, 10)} vs {mp.nstr(-beta ** 2 / (2 * kap), 10)}")
    info(f"C(U) at V_b = 1: " + ", ".join(f"U {mp.nstr(U, 3)}: C {mp.nstr(r['C'], 10)}" for Vb, U, r in rows if Vb == 1) + f"; {time.time() - t0:.0f} s")


class Planted(L.Fam):
    """#321's Fam with the rate F replaced: Fin = 2 kappa y - beta V^p, so that V rho_V = rho - beta V^p/(2 kappa)"""

    def __init__(self, p):
        super().__init__()
        self.p = p

    def Fin(self, w, y, beta):
        return 2 * self.kap * y - beta * mp.e ** (self.p * w)


def planted_case(p, closed):
    fam = Planted(p)
    kap = fam.kap
    beta, Vb, U = mp.mpf("0.3"), mp.mpf(1), mp.mpf("-0.5")
    wb, rb = mp.log(Vb), -U * Vb
    r = ray_fits(fam, beta, Vb, U, with_D=False)
    sol, C = r["sol"], closed["C"](beta, kap, rb / Vb, Vb, p)
    worst = max(abs(sol(wb - mp.log(V)) / closed["rho"](beta, kap, C, V, p) - 1) for V in [mp.mpf(10) ** (-k) for k in (3, 6, 9, 12, 14, 16)])
    return worst, r["c1"]


CLOSED = {
    1: {"C": lambda b, k, c0, Vb, p: c0 + b / (2 * k) * mp.log(Vb), "rho": lambda b, k, C, V, p: V * (C - b / (2 * k) * mp.log(V))},
    2: {"C": lambda b, k, c0, Vb, p: c0 + b * Vb / (2 * k), "rho": lambda b, k, C, V, p: C * V - b * V ** 2 / (2 * k)},
    1.01: {"C": lambda b, k, c0, Vb, p: c0 + b * Vb ** (p - 1) / (2 * k * (p - 1)), "rho": lambda b, k, C, V, p: V * (C - b * V ** (p - 1) / (2 * k * (p - 1)))},
}


def run_M():
    fam = L.Fam()
    kap = fam.kap
    t0 = time.time()
    # F1: #321's B1 on the family (with the mutation of the family, if any)
    saved = L.check
    L.check = lambda cid, text, ok, detail="": check("F1", text, ok, detail)
    L.check_B1(fam)
    L.check = saved
    info(f"{time.time() - t0:.0f} s")
    beta = mp.mpf("0.3")
    for cid, p, bar in (("P1", 1, mp.mpf("1e-12")), ("P2", 2, mp.mpf("1e-12")), ("P3", mp.mpf("1.01"), None)):
        worst, c1 = planted_case(p, CLOSED[int(p) if p in (1, 2) else 1.01])
        if cid == "P1":
            pr = -beta / (2 * kap)
            ok = worst < mp.mpf("1e-20") and abs(c1 / pr - 1) < bar
            check(cid, "planted resonant ray (Fin = 2 kappa y - beta V): ray against V(C - (beta/2kappa) ln V) to 1e-20 relative at V = 1e-3 ... 1e-16; the fit returns -beta/(2kappa) to 1e-12", ok,
                  f"ray vs closed form {mp.nstr(worst, 3)}; fit relative error {mp.nstr(abs(c1 / pr - 1), 3)}")
        elif cid == "P2":
            ok = worst < mp.mpf("1e-20") and abs(c1) < bar
            check(cid, "planted non-resonant ray (Fin = 2 kappa y - beta V^2): ray against C V - beta V^2/(2kappa) to 1e-20; the fit returns no V ln V, |c1| < 1e-12", ok,
                  f"ray vs closed form {mp.nstr(worst, 3)}; c1 = {mp.nstr(c1, 3)}")
        else:
            pr = -beta / (2 * kap)
            ok = worst < mp.mpf("1e-20") and abs(c1 / pr - 1) > mp.mpf("0.05")
            check(cid, "planted near-resonant ray (Fin = 2 kappa y - beta V^1.01): ray against V(C - beta V^0.01/(2 kappa 0.01)) to 1e-20; the estimator must tell it from the resonant case, |c1/(-beta/2kappa) - 1| > 0.05", ok,
                  f"ray vs closed form {mp.nstr(worst, 3)}; fit c1/(-beta/2kappa) = {mp.nstr(c1 / pr, 6)}")
        info(f"{time.time() - t0:.0f} s")
    # T1
    Vb, U = mp.mpf(1), mp.mpf("-0.5")
    eps = mp.mpf("1e-9")
    Vs = [mp.mpf(10) ** (-k) for k in (3, 4, 5, 6, 7, 8)]
    am = L.amplitudes(fam, eps)
    c2 = am[-1][1] / am[-1][0]
    wantc = -mp.pi / mp.sqrt(2) * c2
    r321 = L.slopes(L.growing_values(fam, Vb, U, eps, Vs), Vs)[-1] / wantc
    info(f"#321: c2 = {mp.nstr(c2, 12)}, B2 reading {mp.nstr(r321, 10)}; {time.time() - t0:.0f} s")
    b5 = mp.mpf("1e-5")
    rp, rm = ray_fits(fam, b5, Vb, U), ray_fits(fam, -b5, Vb, U, with_D=False)
    clin = (rp["c1"] - rm["c1"]) / (2 * b5)
    mine = mp.sqrt(2) * clin / (-mp.pi / mp.sqrt(2) * mp.mpf(1) / 2)
    dvl = rp["fD"][(0, 1)] / b5
    kru = L.Pi_of(fam, -U * Vb) / Vb
    ok = abs(r321 - 1) < mp.mpf("1e-4") and abs(mine - 1) < mp.mpf("1e-6") and abs(dvl - kru) < mp.mpf("1e-3")
    check("T1", "beta -> 0 through #321's code: (i) its B2 reading (slope of d_V delta phi over -(pi/sqrt2) c2, V = 1e-8) within 1e-4; (ii) my fit at beta = +-1e-5, sqrt2 c_lin over -(pi/sqrt2)/2 within 1e-6; "
          "(iii) D_VL/beta at beta = 1e-5 against Pi(rho_b)/V_b within 1e-3", ok,
          f"(i) {mp.nstr(r321 - 1, 3)}; (ii) {mp.nstr(mine - 1, 3)}; (iii) D_VL/beta = {mp.nstr(dvl, 10)}, Pi(rho_b)/V_b = {mp.nstr(kru, 10)}, difference {mp.nstr(dvl - kru, 3)} (C - beta/2kappa at O(beta))")
    info(f"{time.time() - t0:.0f} s")


# ----------------------------------------------------------------------------------------------------------------------
MUTATIONS = {
    "K101s": ("series", ["S1", "S2", "S4"]), "a2s": ("series", ["S0"]),
    "K101": ("check", ["F1", "N1", "N2", "N3", "T1"]), "beta_sign": ("check", ["F1", "N1", "N2", "N3", "T1"]),
    "narrow": ("check", ["N1", "N2", "N3", "T1"]), "fit_bias": ("check", ["P2", "N1", "N2", "N3", "T1"]),
    "reparam_sign": ("check", ["N3", "T1"]),
}


def report_mutations(raw, prefix):
    good = 0
    for name, (cmd, decl) in MUTATIONS.items():
        paths = sorted(glob.glob(os.path.join(raw, f"{prefix}{name}_*.log")))
        if not paths:
            print(f"{name}: no logs {raw}/{prefix}{name}_*.log")
            continue
        fired = sorted(set(sum((re.findall(r"^\[FAIL\] (\w+):", open(p).read(), re.M) for p in paths), [])))
        ok = fired == sorted(decl)
        good += ok
        print(f"{name:12s} ({cmd}, {len(paths)} logs): fired {','.join(fired) or '-'}; declared {','.join(sorted(decl))}: {'equal' if ok else 'DIFFERENT'}")
    print(f"{good} of {len(MUTATIONS)} fired sets equal the declared ones")


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "mutations":
        report_mutations(ARGS[1], ARGS[2])
        return
    if MUT is not None and (MUT not in MUTATIONS or MUTATIONS[MUT][0] != cmd):
        sys.exit(f"mutation {MUT} is not declared for {cmd}")
    if cmd == "series":
        run_series()
    elif cmd == "check" and len(ARGS) > 1 and ARGS[1] == "M":
        run_M()
    elif cmd == "check" and len(ARGS) > 1 and ARGS[1] == "N" and BETA:
        run_N()
    else:
        sys.exit(__doc__)
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(RESULTS) - len(bad)} pass; failed: {bad}; mutation {MUT}; {time.time() - T0:.0f} s", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
