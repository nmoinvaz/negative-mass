#!/usr/bin/env python3
"""Polar l = 1, 2 modes of the M-AdS wormholes (c > 0), gravitational Dirichlet condition at the AdS end.  See polar_mads.md.

    polar_mads.py derive [--mutate=M]          the AdS-end derivation (sympy): exponents, formal solutions, boundary data, kept spaces (E1-E6); exit 1 on failure
    polar_mads.py check [--mutate=M]           numerical checks of the series and of the emitted matrices (N1-N4); exit 1 on failure
    polar_mads.py emit                         Python source of the matrices with A = 2 c rho^2 + a, A' = 4 c rho + b (pasted into this file)
    polar_mads.py count ELL c [--res=R1|R2] [--out=F.json] [--mutate=M]    growing real-W modes, W in [0.01, 24]
    polar_mads.py report DIR                   tables of the counts, R1 against R2; exit 1 when a declared tolerance is not met
    polar_mads.py spectral ELL c [--ref=F.json] [--out=F.json] [--mutate=M]   S6, Chebyshev eigenvalues at two resolutions (exit 1: real count or rate off)
    polar_mads.py refine ELL c Wre Wim [--res=R1|R2]           complex shooting (Re W > 0, real rho) from a start value
    polar_mads.py limit ELL [--mutate=M]       complex-W root near the Ellis polar quasinormal mode at c = 1e-4, 3e-4, 1e-3 (the issue's planted case)
    polar_mads.py limitdiag ELL                |D| at the Ellis mode against c, two contours
    polar_mads.py limitreal ELL [--mutate=M]   real-W limit: |D| against the Ellis determinant of polar.py (L5)

Units b = min R = 1.  The polar systems, their coefficient tables and the l = 1 gauge solution are those of polar.py / polar_derive.py (#218), used by import.
Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import glob
import json
import math
import os
import subprocess
import sys
import time

os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/nm_i243_numba")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = set()


def mutating(name):
    return name in MUT


# ------------------------------------------------------------------------------------------------ derivation (sympy)
def derive_command():
    import sympy as sp
    import polar_derive as D
    ok_all = True
    T0 = time.time()

    def line(tag, ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)

    try:
        u = sp.Symbol("u", positive=True)
        Pi = sp.Symbol("Pi_", positive=True)               # pi, kept symbolic so that rank decisions are exact
        PARAMS = [dict(c=sp.Rational(1, 3), lam=sp.Integer(2), L=sp.Integer(6)), dict(c=sp.Integer(2), lam=sp.Rational(3, 5), L=sp.Integer(12))]
        NS = 7                                              # series order in u

        def A_series(c, n=NS + 4):
            gk = [(-1)**k * sp.Integer(2) / ((2 * k + 1) * (2 * k + 3)) for k in range(n)]
            if mutating("ads_series"):
                gk[0] = gk[0] * sp.Rational(101, 100)       # control: a wrong coefficient of the AdS series
            g = sum(gk[k] * u**(2 * k + 1) for k in range(n))
            return 2 * c / u**2 + 1 + 2 * c + (-2 * c / Pi) * g

        # E1: the AdS series of A against the closed form of the family and against A'' = 2 (A - 1)/R^2 (rho = -1/u, d/drho = u^2 d/du)
        c1 = PARAMS[0]["c"]
        Aser = A_series(c1)
        rho_s = sp.Symbol("rho")
        Aclosed = 1 + c1 * (rho_s**2 + 1) + (-2 * c1 / sp.pi) * (rho_s + (rho_s**2 + 1) * sp.atan(rho_s))
        num = sp.N(Aser.subs(Pi, sp.pi).subs(u, sp.Rational(1, 40)), 30)
        clo = sp.N(Aclosed.subs(rho_s, -40), 30)
        Au_p = u**2 * sp.diff(Aser, u)
        App = u**2 * sp.diff(Au_p, u)
        res = sp.series(sp.expand(App - 2 * (Aser - 1) / (1 + 1 / u**2)), u, 0, 7).removeO()
        line("E1 AdS series of A: A(u = 1/40) against the closed form at rho = -40, and A'' = 2 (A - 1)/R^2 as a series in u = 1/|rho|", abs(num - clo) < 1e-12 and sp.simplify(res) == 0,
             "A = 2c/u^2 + (1 + 2c) - (4c/3 pi) u + ..., difference %.1e (declared <= 1e-12), ODE residual to u^6: %s" % (abs(num - clo), sp.simplify(res)))
        print("      elapsed %.0f s" % (time.time() - T0), flush=True)

        # the polar systems of #218
        if os.environ.get("NM_MATS"):                       # development shortcut only: matrices pickled from the same polar_derive functions
            import pickle
            dd_ = pickle.load(open(os.environ["NM_MATS"], "rb"))
            M4, M3, g3 = dd_["M4"], dd_["M3"], dd_["g"]
        else:
            r2 = D.reduce_l2()
            M4 = D.matrix_l2(r2)
            r1 = D.reduce_l1()
            M3 = D.matrix_l1(r1)
            g3, _ = D.gauge_l1()
        sy = {s.name: s for s in M4.free_symbols | M3.free_symbols | g3.free_symbols}
        rho, As, A1, lam, L, Wsym = sy["rho"], sy["As"], sy["A1"], sy["lam"], sy["L"], sy["W"]
        print("      systems built, elapsed %.0f s" % (time.time() - T0), flush=True)

        def ser_matrix(M, vals, order=NS):
            c = vals["c"]
            Au = A_series(c)
            A1u = sp.expand(u**2 * sp.diff(Au, u))
            Ms = M.subs({lam: vals["lam"], L: vals["L"]}) if M.has(L) else M.subs({lam: vals["lam"]})
            Ms = Ms.subs({rho: -1 / u, As: Au, A1: A1u})
            out = sp.zeros(*M.shape)
            for i in range(M.shape[0]):
                for j in range(M.shape[1]):
                    e = -Ms[i, j]                          # d/dr, r = -rho
                    out[i, j] = sp.expand(sp.series(sp.together(e), u, 0, order).removeO())
            return out

        # E2: leading matrix and exponents (the same for every c, L, W)
        N4s, N3s = [], []
        for vals in PARAMS:
            S4 = ser_matrix(M4, vals)
            S3 = ser_matrix(M3, vals)
            N4s.append(S4.applyfunc(lambda e: e.coeff(u, 1)))
            N3s.append(S3.applyfunc(lambda e: e.coeff(u, 1)))
            zero_order = [e.coeff(u, 0) for e in list(S4) + list(S3)]
            assert all(z == 0 for z in zero_order), "the system has a u^0 term: not a regular singular point"
            vals["S4"], vals["S3"] = S4, S3
        # the matrices of a system dPhi/dr = (N/r + M2/r^2 + ...) Phi: the exponent s of Phi ~ r^s is an eigenvalue of N
        ev4 = sorted(N4s[0].eigenvals().items(), key=lambda t: sp.default_sort_key(t[0]))
        ev3 = sorted(N3s[0].eigenvals().items(), key=lambda t: sp.default_sort_key(t[0]))
        want4 = {-2: 1, -1: 2, 0: 1}
        want3 = {-1: 2, 0: 1}
        got4 = {int(k): v for k, v in N4s[0].eigenvals().items()}
        got3 = {int(k): v for k, v in N3s[0].eigenvals().items()}
        same = all(N4s[i].eigenvals() == N4s[0].eigenvals() and N3s[i].eigenvals() == N3s[0].eigenvals() for i in range(1, len(PARAMS)))
        line("E2 exponents r^s at the AdS end: l = 2 system (H0, Pi, K, F) has s in {-2, -1, -1, 0}, the l = 1 system (H0, H2, F) has s in {-1, -1, 0}, at both parameter sets",
             got4 == want4 and got3 == want3 and same, "l = 2: %s, l = 1: %s; eigenvector of s = 0: l = 2 %s, l = 1 %s" % (
                 got4, got3, list((N4s[0]).nullspace()[0].T), list((N3s[0]).nullspace()[0].T)))

        # formal solutions: (-k - N) phi_k = sum_{j >= 2} M_j phi_{k+1-j}, logs would appear where this is inconsistent at k = 1, 2 (resonances)
        def formal(S, N, vals, nfree_names, kmax=5):
            """returns (phis, params, consistency) with phis[k] a vector linear in the free parameters; free parameters are the null coefficients"""
            nd = N.shape[0]
            Mj = {j: S.applyfunc(lambda e: e.coeff(u, j)) for j in range(1, kmax + 3)}
            phis = []
            free = []
            incons = []
            for k in range(kmax + 1):
                rhs = sp.zeros(nd, 1)
                for j in range(2, k + 2):
                    rhs += Mj[j] * phis[k + 1 - j]
                Mk = (-k) * sp.eye(nd) - N
                ns = Mk.nullspace()
                if ns:
                    # a solution exists iff rhs lies in the column space: left null vectors must annihilate rhs
                    lns = Mk.T.nullspace()
                    inc = [sp.simplify((v.T * rhs)[0]) for v in lns]
                    incons.append((k, inc))
                    sol = sp.zeros(nd, 1)
                    syms_k = []
                    for i, v in enumerate(ns):
                        s_ = sp.Symbol("p%d_%d" % (k, i))
                        syms_k.append(s_)
                        sol += s_ * v
                    # a particular solution by least squares in the exact field: use the pseudo-inverse on the range
                    part = sp.zeros(nd, 1)
                    if any(x != 0 for x in rhs):
                        xs = sp.symbols("q0:%d" % nd)
                        eqs = list(Mk * sp.Matrix(xs) - rhs)
                        ssol = sp.solve(eqs, xs, dict=True)
                        if ssol:
                            part = sp.Matrix([ssol[0].get(x, 0) for x in xs])
                            part = part.subs({x: 0 for x in xs})
                        else:
                            part = None
                    phis.append(None if part is None else sp.simplify(part + sol))
                    free += syms_k
                else:
                    phis.append(sp.simplify(Mk.LUsolve(rhs)) if any(x != 0 for x in rhs) else sp.zeros(nd, 1))
                if phis[-1] is None:
                    return None, free, incons
            return phis, free, incons

        results = {}
        for idx, vals in enumerate(PARAMS):
            c = vals["c"]
            for name, S, N, nd in (("l2", vals["S4"], N4s[idx], 4), ("l1", vals["S3"], N3s[idx], 3)):
                phis, free, incons = formal(S, N, vals, None)
                ok_inc = phis is not None and all(sp.simplify(x) == 0 for _, lst in incons for x in lst if True) if phis is not None else False
                results[(idx, name)] = (phis, free, incons)
                nfree = len(free)
                line("E3 formal solutions at c = %s, W^2 = %s, L = %s, %s: no logarithm (each resonance consistent), %d free parameters (expect %d)" % (c, vals["lam"], vals["L"], name, nfree, nd),
                     phis is not None and ok_inc and nfree == nd, "free parameters at orders %s; inconsistency at resonances %s" % ([str(f) for f in free], [(k, [str(x) for x in l]) for k, l in incons if l]))
        print("      elapsed %.0f s" % (time.time() - T0), flush=True)
        ok_b = derive_data(sp, D, u, Pi, PARAMS, results, A_series, line, (rho, As, A1, lam, L, Wsym), g3, T0)
        return ok_all and ok_b, locals()
    except Exception as exc:
        import traceback
        traceback.print_exc()
        line("CRASH", False, repr(exc)[:300])
        return False, {}


def derive_data(sp, D, u, Pi, PARAMS, results, A_series, line, symbols, g3, T0):
    """E4 data shifts under boundary symmetries, E5 Fefferman-Graham form of the l = 2 solutions, E6 the l = 1 condition"""
    rho, As, A1, lam, L, Wsym = symbols
    Wd, Ld = D.W, D.L
    c = sp.Symbol("c", positive=True)
    x1, T0s, S0s, a1 = sp.symbols("x1 T0 S0 a1")
    # ---- E4: Lie derivative of g and phi0 along xi = (T0 Y, -x1 rho Y, S0 dY) e^{Wt}; limit of the data / rho^2 as rho -> -oo
    xt, xr, xs = [sp.Function(n)(D.rho) for n in ("xt", "xr", "xs")]
    xi = [xt * D.Yf * D.ex, xr * D.Yf * D.ex, xs * sp.diff(D.Yf, D.th) * D.ex, 0]
    g0 = sp.diag(-D.A, 1 / D.A, D.R2, D.R2 * sp.sin(D.th)**2)
    h = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            h[a, b] = sum(xi[k] * sp.diff(g0[a, b], D.X[k]) + g0[k, b] * sp.diff(xi[k], D.X[a]) + g0[a, k] * sp.diff(xi[k], D.X[b]) for k in range(4))
    dphi = sum(xi[k] * sp.diff(D.phi0, D.X[k]) for k in range(4))
    Ys, Yps = D.Ys, D.Yps
    cot = sp.cos(D.th) / sp.sin(D.th)

    def ang(z):
        z = sp.expand(D.angsub(sp.expand(z / D.ex)))
        return z
    htt, htA = ang(h[0, 0]), ang(h[0, 2])
    hth, hph = ang(h[2, 2]), ang(h[3, 3] / sp.sin(D.th)**2)
    ff = ang(dphi)
    Asym = 2 * c * D.rho**2 + (1 + 2 * c) + a1 / D.rho
    sub = {D.A: Asym}

    def lim(z):
        z = z.subs({xt: T0s, xr: -x1 * D.rho, xs: S0s}).doit().subs(sub).doit()
        return sp.limit(sp.simplify(z), D.rho, -sp.oo)
    ad = sp.simplify(lim(htt.coeff(Ys) / D.rho**2))
    bd = sp.simplify(lim(htA.coeff(Yps) / D.rho**2))
    dd = sp.simplify(lim((hth.coeff(Ys) + hph.coeff(Ys)) / 2 / D.rho**2))
    # traceless part: h_AB = d Y g + e (nabla nabla Y)_TF, (nabla_th nabla_th Y)_TF = -cot Y' - (L/2) Y, (phph/sin^2) = + cot Y' + (L/2) Y
    ed = sp.simplify(lim(sp.simplify((hph - hth).coeff(Yps) / (2 * cot)) / D.rho**2))
    alpha = sp.simplify(sp.limit(sp.simplify(ff.coeff(Ys).subs({xr: -x1 * D.rho}).doit() * (-D.rho)), D.rho, -sp.oo))
    sg = -1 if mutating("data_sign") else 1
    pred = dict(a=4 * c * x1 - 4 * c * Wd * T0s, b=-2 * c * T0s + Wd * S0s, d=sg * (-2 * x1) - Ld * S0s, e=2 * S0s, al=sp.sqrt(2) * x1)
    diffs = dict(a=sp.simplify(ad - pred["a"]), b=sp.simplify(bd - pred["b"]), d=sp.simplify(dd - pred["d"]), e=sp.simplify(ed - pred["e"]), al=sp.simplify(alpha - pred["al"]))
    line("E4 shifts of the boundary data under x1 (xi^rho = x1 r), T0, S0 from the Lie derivative: a = 4c x1 - 4cW T0, b = -2c T0 + W S0, d = -2 x1 - L S0, e = 2 S0, alpha = sqrt2 x1",
         all(v == 0 for v in diffs.values()), "differences (limit - closed form): %s" % {k: str(v) for k, v in diffs.items()})
    print("      elapsed %.0f s" % (time.time() - T0), flush=True)
    ok5 = derive_fg(sp, D, u, Pi, PARAMS, results, A_series, line, symbols, g3, T0)
    return all(v == 0 for v in diffs.values()) and ok5


def derive_fg(sp, D, u, Pi, PARAMS, results, A_series, line, symbols, g3, T0):
    """E5 (l = 2) and E6 (l = 1): carry the formal solutions to Fefferman-Graham form and read the invariant data"""
    rho, As, A1, lam, L, Wsym = symbols
    ok_all = True
    KX = 3
    sg = -1 if mutating("data_sign") else 1

    def trunc(e, lo, hi):
        e = sp.expand(e)
        return sum(e.coeff(u, k) * u**k for k in range(lo, hi + 1))

    for idx, vals in enumerate(PARAMS):
        c, lamv, Lv = vals["c"], vals["lam"], vals["L"]
        W = sp.sqrt(lamv)
        Au = A_series(c, 7)
        Apu = sp.expand(u**2 * sp.diff(Au, u))
        R2u = 1 + 1 / u**2
        rhou = -1 / u
        dd = lambda f: sp.expand(u**2 * sp.diff(f, u))
        xs = [sp.Symbol("xc%d" % k) for k in range(0, KX + 1)]
        ts = [sp.Symbol("tc%d" % k) for k in range(1, KX + 1)]
        ss = [sp.Symbol("sc%d" % k) for k in range(1, KX + 1)]
        x1, T0s, S0s = sp.symbols("x1 T0 S0")
        X = x1 / u + sum(xs[k] * u**k for k in range(0, KX + 1))
        T = T0s + sum(ts[k - 1] * u**k for k in range(1, KX + 1))
        S = S0s + sum(ss[k - 1] * u**k for k in range(1, KX + 1))
        for name in ("l2", "l1"):
            phis, free, _ = results[(idx, name)]
            nd = 4 if name == "l2" else 3
            comp = [sum(phis[k][i] * u**k for k in range(len(phis))) for i in range(nd)]
            if name == "l2":
                H0f, H1f, Kf, Ff = comp[0], W * comp[1], comp[2], comp[3]
                H2f = H0f
                Lval = Lv
            else:
                H0f, H2f, Ff = comp
                H1f = 0
                Kf = -H2f
                Lval = 2
            eq1 = trunc(Au * dd(X) - Apu * X / 2 + Au * H2f / 2, -3, KX - 1)
            eq2 = trunc(Au**2 * dd(T) - Au * H1f - W * X, -4, KX - 3)
            eq3 = trunc(Au * R2u * dd(S) + X, -4, KX - 3)
            eqs = []
            for e, lo, hi in ((eq1, -3, KX - 1), (eq2, -4, KX - 3), (eq3, -4, KX - 3)):
                for k in range(lo, hi + 1):
                    co = sp.simplify(e.coeff(u, k))
                    if co != 0:
                        eqs.append(co)
            unk = xs + ts + ss
            sol = sp.solve(eqs, unk, dict=True)
            if not sol:
                line("E5/E6 gauge equations (%s, set %d)" % (name, idx), False, "no solution of the Fefferman-Graham gauge equations")
                ok_all = False
                continue
            sol = sol[0]
            Xs, Ts, Ss = [sp.expand(z.subs(sol)) for z in (X, T, S)]
            a_t = trunc(Au * H0f - Apu * Xs - 2 * Au * W * Ts, -2, -1)
            b_t = trunc(-Au * Ts + R2u * W * Ss, -2, -1)
            d_t = trunc(R2u * Kf + 2 * rhou * Xs - Lval * R2u * Ss, -2, -1)
            f_t = trunc(Ff + sp.sqrt(2) * Xs * sum((-1)**k * u**(2 * k + 2) for k in range(6)), 0, 1)
            e_t = trunc(2 * R2u * Ss, -2, -1)
            if name == "l2":
                par = dict(K0=sp.expand(comp[2]).coeff(u, 0), F1=sp.expand(comp[3]).coeff(u, 1))
                pred = dict(a=4 * c * x1 - 4 * c * W * T0s, b=-2 * c * T0s + W * S0s, d=par["K0"] + sg * (-2 * x1) - Lval * S0s, e=2 * S0s, al=par["F1"] + sp.sqrt(2) * x1)
                got = dict(a=a_t.coeff(u, -2), b=b_t.coeff(u, -2), d=d_t.coeff(u, -2), e=e_t.coeff(u, -2), al=f_t.coeff(u, 1))
                r1 = [a_t.coeff(u, -1), b_t.coeff(u, -1), d_t.coeff(u, -1), e_t.coeff(u, -1), f_t.coeff(u, 0)]
                dif = [sp.simplify(got[k] - pred[k]) for k in pred]
                okk = all(x == 0 for x in dif) and all(sp.simplify(x) == 0 for x in r1)
                line("E5 l = 2 at c = %s, W^2 = %s, L = %s: the four formal solutions carried to Fefferman-Graham form: r^2 data (a, b, d, e, alpha) = (0, 0, K0, 0, F1) + boundary-symmetry shifts, no r^1 term"
                     % (c, lamv, Lv), okk, "data minus prediction %s; r^1 coefficients %s" % ([str(x) for x in dif], [str(sp.simplify(x)) for x in r1]))
                ok_all &= okk
            else:
                H0inf = sp.expand(comp[0]).coeff(u, 0)
                F1 = sp.expand(comp[2]).coeff(u, 1)
                H2inf = sp.expand(comp[1]).coeff(u, 0)
                a_, b_, d_, f_ = a_t.coeff(u, -2), b_t.coeff(u, -2), d_t.coeff(u, -2), f_t.coeff(u, 1)
                r1 = [a_t.coeff(u, -1), b_t.coeff(u, -1), d_t.coeff(u, -1), f_t.coeff(u, 0)]
                gsol = sp.solve([a_, b_, d_], [x1, T0s, S0s], dict=True)[0]
                al_inv = sp.simplify(f_.subs(gsol))
                Fsym = sorted(al_inv.free_symbols - {u}, key=str)
                sol_F1 = sp.solve(al_inv, F1)
                kappa = sp.simplify(sol_F1[0] / H0inf) if sol_F1 else None
                kform = sp.sqrt(2) * c / (2 * c + lamv * (-1 if mutating("kappa") else 1))
                okk = kappa is not None and sp.simplify(kappa - kform) == 0 and all(sp.simplify(x) == 0 for x in r1) and sp.simplify(H2inf) == 0
                line("E6a l = 1 at c = %s, W^2 = %s: invariant scalar source alpha_inv = 0 is F1 = kappa H0inf with kappa = sqrt2 c/(2c + W^2); H2(inf) = 0; no r^1 term" % (c, lamv), okk,
                     "derived kappa = %s, formula %s, r^1 coefficients %s" % (kappa, sp.simplify(kform), [str(sp.simplify(x)) for x in r1]))
                ok_all &= okk
                # E6b the gauge solution g (closed form, #218) satisfies the derived condition
                gcomp = g3.subs({lam: lamv}).subs(Wsym, W) if g3.has(lam) else g3.subs(Wsym, W)
                gu = gcomp.subs({rho: -1 / u, As: Au, A1: Apu})
                H0g = sp.series(gu[0], u, 0, 2).removeO()
                Fg = sp.series(gu[2], u, 0, 3).removeO()
                H0g0, Fg1 = sp.simplify(sp.expand(H0g).coeff(u, 0)), sp.simplify(sp.expand(Fg).coeff(u, 1))
                okg = H0g0 != 0 and sp.simplify(Fg1 - kform * H0g0) == 0
                line("E6b l = 1 at c = %s, W^2 = %s: the pure-gauge solution g of #218 satisfies F1 = kappa H0inf (a pure gauge has no invariant source)" % (c, lamv), okg,
                     "g: H0inf = %s, F1 = %s, kappa H0inf = %s" % (H0g0, Fg1, sp.simplify(kform * H0g0)))
                ok_all &= okg
        print("      elapsed %.0f s" % (time.time() - T0), flush=True)
    return ok_all



def emit_command():
    """Python source of the polar matrices with A = 2 c rho^2 + a, A' = 4 c rho + b substituted, so that the O(rho^4) cancellations at the AdS end are done
    symbolically (the matrices of polar.py lose digits there); the output is the table between the markers below"""
    import pickle
    import sympy as sp
    import polar_derive as D
    from sympy.printing.pycode import pycode
    if os.environ.get("NM_MATS"):
        dd_ = pickle.load(open(os.environ["NM_MATS"], "rb"))
        M4, M3 = dd_["M4"], dd_["M3"]
    else:
        M4 = D.matrix_l2(D.reduce_l2())
        M3 = D.matrix_l1(D.reduce_l1())
    sy = {x.name: x for x in M4.free_symbols | M3.free_symbols}
    c, a, b = sp.symbols("c a b")
    out = []
    for name, M, args in (("m4_ads", M4, ["rho", "lam", "L", "c", "a", "b"]), ("m3_ads", M3, ["rho", "lam", "c", "a", "b"])):
        sub = {sy["As"]: 2 * c * sy["rho"]**2 + a, sy["A1"]: 4 * c * sy["rho"] + b}
        flat = [sp.factor(sp.cancel(sp.together(e.subs(sub)))) for e in M]
        reps, exprs = sp.cse(flat, optimizations="basic")
        names = {"rho": "rho", "lam": "lam", "L": "L"}
        lines = ["def %s(%s):" % (name, ", ".join(args))]
        for sym, e in reps:
            lines.append("    %s = %s" % (sym, pycode(e.subs({sy["rho"]: sp.Symbol("rho"), sy["lam"]: sp.Symbol("lam"), sy["L"]: sp.Symbol("L")}))))
        lines.append("    return (%s)" % ", ".join(pycode(e.subs({sy["rho"]: sp.Symbol("rho"), sy["lam"]: sp.Symbol("lam"), sy["L"]: sp.Symbol("L")})) for e in exprs))
        out.append("\n".join(lines))
    print("\n\n".join(out))


# ------------------------------------------------------------------------------------------------ numerics
import polar as P                                           # #218's systems, shooting kernels and the Ellis planted cases, unchanged
import stability as st
from numba import njit
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root, minimize_scalar

W_LO, W_HI = 0.01, 24.0                                     # range searched, units 1/b
ADS_C = P.ADS_C
RES = {"R1": dict(rtol=1e-8, rmax0=150.0, rmaxW=30.0, nW=60, ads=1.0), "R2": dict(rtol=1e-10, rmax0=300.0, rmaxW=45.0, nW=150, ads=2.0)}
KSER = 8                                                    # orders of the AdS series
PROBES = [0.01, 0.1, 1.0, 3.0, 8.0, 24.0]
ROOT_AGREE, PROBE_TOL, NOLOG_TOL = 1e-6, 1e-6, 1e-9


# ------------------------------------------------------------------------------------------------ coefficient table (polar_mads.py emit)
# the matrices of polar.py with A = 2 c rho^2 + a, A' = 4 c rho + b substituted and the cancellations done symbolically (a and b are O(1) at the AdS end)
def m4_ads(rho, lam, L, c, a, b):
    x0 = a*rho
    x1 = rho**3
    x2 = 2*c
    x3 = rho**2
    x4 = 4*c
    x5 = rho*x4
    x6 = b + x5
    x7 = b*x3 + x6
    x8 = 1/(x3 + 1)
    x9 = x2*x3
    x10 = a + x9
    x11 = 1/x10
    x12 = x11*x8
    x13 = 2*lam
    x14 = L*a
    x15 = (1/2)*x12
    x16 = 2*x0
    x17 = x15*(-x16 + x7)
    x18 = math.sqrt(2)
    x19 = x18*x8
    x20 = b*rho
    x21 = x11*x18
    x22 = 4*lam
    x23 = b**2
    x24 = 8*c
    x25 = x24*x3
    x26 = x1*x4
    return (-x12*(-x0 + x1*x2 + x7), x15*(L*x9 + x13*x3 + x13 + x14), x17, -x19, x11, -x11*x6, x11, 0.0, rho*x8, (1/2)*L*x8, x17, x19, -1/4*x21*(L - 2*a + x20), -1/8*x21*(L*b + L*x5 + rho*x22), -1/8*x18*(-L*x3*x4 - a*x25 + 4*a - b*x16 + b*x26 + 16*c**2*x3 - 2*x14 + x20*x24 - x22*x3 - x22 + x23*x3 + x23 + x25)/x10**2, x15*(-4*x0 - x26 + x7))

def m3_ads(rho, lam, c, a, b):
    x0 = a*rho
    x1 = 2*x0
    x2 = rho**2
    x3 = 4*c
    x4 = b*x2 + b + rho*x3
    x5 = 1/(x2 + 1)
    x6 = 2*x2
    x7 = a + c*x6
    x8 = 1/x7
    x9 = x5*x8
    x10 = (1/2)*x9
    x11 = rho**3
    x12 = math.sqrt(2)*x5
    x13 = -x12
    x14 = x10*(-4*x0 - x11*x3 + x4)
    x15 = b*rho
    x16 = b*x11
    x17 = b**2
    x18 = 4*lam
    x19 = 8*x2
    x20 = rho**4
    x21 = a*c
    x22 = c**2
    return (-x10*(-x1 + x4), -x9*(2*c*x11 - x0 + x4), x13, 0.0, x14, x13, -1/4*x12*x8*(-a*x6 + x15 + x16 + x2*x3 + x6 + 2), (1/8)*x12*(4*a**2 - 2*a*x16 + b*rho**5*x3 - b*x1 + 8*c*x15 + 12*c*x16 - lam*x19 + x17*x20 + x17*x6 + x17 - x18*x20 - x18 + x19*x21 + 16*x2*x22 - 8*x20*x21 + 32*x20*x22)/x7**2, x14)

def m4_adsz(rho, lam, L, c, a, b):
    x0 = a*rho
    x1 = rho**3
    x2 = 2*c
    x3 = rho**2
    x4 = 4*c
    x5 = rho*x4
    x6 = b + x5
    x7 = b*x3 + x6
    x8 = 1/(x3 + 1)
    x9 = x2*x3
    x10 = a + x9
    x11 = 1/x10
    x12 = x11*x8
    x13 = 2*lam
    x14 = L*a
    x15 = (1/2)*x12
    x16 = 2*x0
    x17 = x15*(-x16 + x7)
    x18 = math.sqrt(2)
    x19 = x18*x8
    x20 = b*rho
    x21 = x11*x18
    x22 = 4*lam
    x23 = b**2
    x24 = 8*c
    x25 = x24*x3
    x26 = x1*x4
    return (-x12*(-x0 + x1*x2 + x7), x15*(L*x9 + x13*x3 + x13 + x14), x17, -x19, x11, -x11*x6, x11, 0j, rho*x8, (1/2)*L*x8, x17, x19, -1/4*x21*(L - 2*a + x20), -1/8*x21*(L*b + L*x5 + rho*x22), -1/8*x18*(-L*x3*x4 - a*x25 + 4*a - b*x16 + b*x26 + 16*c**2*x3 - 2*x14 + x20*x24 - x22*x3 - x22 + x23*x3 + x23 + x25)/x10**2, x15*(-4*x0 - x26 + x7))

def m3_adsz(rho, lam, c, a, b):
    x0 = a*rho
    x1 = 2*x0
    x2 = rho**2
    x3 = 4*c
    x4 = b*x2 + b + rho*x3
    x5 = 1/(x2 + 1)
    x6 = 2*x2
    x7 = a + c*x6
    x8 = 1/x7
    x9 = x5*x8
    x10 = (1/2)*x9
    x11 = rho**3
    x12 = math.sqrt(2)*x5
    x13 = -x12
    x14 = x10*(-4*x0 - x11*x3 + x4)
    x15 = b*rho
    x16 = b*x11
    x17 = b**2
    x18 = 4*lam
    x19 = 8*x2
    x20 = rho**4
    x21 = a*c
    x22 = c**2
    return (-x10*(-x1 + x4), -x9*(2*c*x11 - x0 + x4), x13, 0j, x14, x13, -1/4*x12*x8*(-a*x6 + x15 + x16 + x2*x3 + x6 + 2), (1/8)*x12*(4*a**2 - 2*a*x16 + b*rho**5*x3 - b*x1 + 8*c*x15 + 12*c*x16 - lam*x19 + x17*x20 + x17*x6 + x17 - x18*x20 - x18 + x19*x21 + 16*x2*x22 - 8*x20*x21 + 32*x20*x22)/x7**2, x14)

@njit
def _gser(u, n):
    s = 0.0 * u
    t = u
    sg = 1.0
    for k in range(n):
        s += sg * 2.0 * t / ((2 * k + 1) * (2 * k + 3))
        t = t * u * u
        sg = -sg
    return s


@njit
def _gpser(u, n):
    s = 0.0 * u
    t = u * u
    sg = 1.0
    for k in range(n):
        s += sg * 2.0 * t / (2 * k + 3)
        t = t * u * u
        sg = -sg
    return s


@njit
def Am(r, c, K):
    """A(rho), real: the AdS side (rho < -5) from the series 2c/u^2 + 1 + 2c + K g(u), u = -1/rho, so that the constant 1 + 2c keeps its digits"""
    if r < -5.0:
        u = -1.0 / r
        return 2.0 * c / (u * u) + 1.0 + 2.0 * c + K * _gser(u, 14)
    if r > 5.0:
        u = 1.0 / r
        return 1.0 - K * _gser(u, 14)
    return 1.0 + c * (r * r + 1.0) + K * (r + (r * r + 1.0) * math.atan(r))


@njit
def Apm(r, c, K):
    if r < -5.0:
        u = -1.0 / r
        return -4.0 * c / u + K * _gpser(u, 14) * 1.0
    if r > 5.0:
        u = 1.0 / r
        return K * _gpser(u, 14)
    return 2.0 * c * r + 2.0 * K * (1.0 + r * math.atan(r))


@njit
def Az(r, c, K):
    """A(rho), complex rho along a ray (|arg rho| < pi/2 on the right, |arg(-rho)| < pi/2 on the left)"""
    if abs(r) > 5.0:
        if r.real > 0:
            u = 1.0 / r
            return 1.0 - K * _gser(u, 40)
        u = -1.0 / r
        return 2.0 * c / (u * u) + 1.0 + 2.0 * c + K * _gser(u, 40)
    return 1.0 + c * (r * r + 1.0) + K * (r + (r * r + 1.0) * np.arctan(r))


@njit
def Apz(r, c, K):
    if abs(r) > 5.0:
        if r.real > 0:
            u = 1.0 / r
            return K * _gpser(u, 40)
        u = -1.0 / r
        return -4.0 * c / u + K * _gpser(u, 40)
    return 2.0 * c * r + 2.0 * K * (1.0 + r * np.arctan(r))


m4a, m3a, m4az, m3az = njit(m4_ads), njit(m3_ads), njit(m4_adsz), njit(m3_adsz)


@njit
def mat4(rho, lam, L, c, K):
    if rho < -5.0:
        u = -1.0 / rho
        return m4a(rho, lam, L, c, 1.0 + 2.0 * c + K * _gser(u, 14), K * _gpser(u, 14))
    return P.m4n(rho, lam, L, Am(rho, c, K), Apm(rho, c, K))


@njit
def mat3(rho, lam, c, K):
    if rho < -5.0:
        u = -1.0 / rho
        return m3a(rho, lam, c, 1.0 + 2.0 * c + K * _gser(u, 14), K * _gpser(u, 14))
    return P.m3n(rho, lam, Am(rho, c, K), Apm(rho, c, K))


@njit
def mat4z(r, lam, L, c, K):
    if abs(r) > 5.0 and r.real < 0:
        u = -1.0 / r
        return m4az(r, lam, L, c, 1.0 + 2.0 * c + K * _gser(u, 40), K * _gpser(u, 40))
    return P.m4c(r, lam, L, Az(r, c, K), Apz(r, c, K))


@njit
def mat3z(r, lam, c, K):
    if abs(r) > 5.0 and r.real < 0:
        u = -1.0 / r
        return m3az(r, lam, c, 1.0 + 2.0 * c + K * _gser(u, 40), K * _gpser(u, 40))
    return P.m3c(r, lam, Az(r, c, K), Apz(r, c, K))


@njit
def rhs4m(rho, y, lam, L, c, K):
    m = mat4(rho, lam, L, c, K)
    out = np.empty(8)
    for col in range(2):
        for i in range(4):
            s = 0.0
            for j in range(4):
                s += m[i * 4 + j] * y[j * 2 + col]
            out[i * 2 + col] = s
    return out


@njit
def rhs3m(rho, y, lam, c, K):
    m = mat3(rho, lam, c, K)
    out = np.empty(3)
    for i in range(3):
        s = 0.0
        for j in range(3):
            s += m[i * 3 + j] * y[j]
        out[i] = s
    return out


@njit
def rhs4z(s, y, e, lam, L, c, K):
    """l = 2 along rho = s e (complex W): frame of 2 columns"""
    r = s * e
    m = mat4z(r, lam, L, c, K)
    out = np.empty(8, dtype=np.complex128)
    for col in range(2):
        for i in range(4):
            acc = 0j
            for j in range(4):
                acc += m[i * 4 + j] * y[j * 2 + col]
            out[i * 2 + col] = e * acc
    return out


@njit
def rhs3z(s, y, e, lam, c, K):
    r = s * e
    m = mat3z(r, lam, c, K)
    out = np.empty(3, dtype=np.complex128)
    for i in range(3):
        acc = 0j
        for j in range(3):
            acc += m[i * 3 + j] * y[j]
        out[i] = e * acc
    return out


# ---- AdS series by numerical Taylor coefficients (mpmath, FFT on a circle in u)
_TAY = {}


def taylor_pencil(kind, c, L, kmax=KSER + 1, npts=64, dps=45):
    """Taylor coefficients in u = -1/rho of the matrix of dPhi/dr (r = -rho), M(u) = M0(u) + lam M1(u): returns lists T0[j], T1[j], j = 0..kmax"""
    key = (kind, round(c, 15), L)
    if key in _TAY:
        return _TAY[key]
    import mpmath as mp
    mp.mp.dps = dps
    nd = 4 if kind == "l2" else 3
    K = -2 * mp.mpf(c) / mp.pi
    rad = mp.mpf("0.3") * min(1.0, math.sqrt(2 * c / (1 + 2 * c)))
    cc = mp.mpf(c)

    def Au(u):
        g = (1 / u**2 + 1) * mp.atan(u) - 1 / u
        return 2 * cc / u**2 + 1 + 2 * cc + K * g

    def A1u(u):
        gp = 2 / u**2 - 2 * mp.atan(u) / u**3
        return -4 * cc / u + K * u**2 * gp

    vals = {0: [], 1: []}
    for k in range(npts):
        u = rad * mp.expjpi(2 * mp.mpf(k) / npts)
        rho = -1 / u
        As, A1 = Au(u), A1u(u)
        for lamv in (0, 1):
            if kind == "l2":
                ent = P.m4_entries(rho, mp.mpf(lamv), mp.mpf(L), As, A1)
            else:
                ent = P.m3_entries(rho, mp.mpf(lamv), As, A1)
            vals[lamv].append([-e for e in ent])             # d/dr = -d/drho
    out = []
    for lamv in (0, 1):
        co = []
        for j in range(kmax + 1):
            cj = [sum(vals[lamv][k][i] * mp.expjpi(-2 * mp.mpf(j * k) / npts) for k in range(npts)) / npts / rad**j for i in range(nd * nd)]
            co.append(np.array([complex(x) for x in cj]).reshape(nd, nd))
        out.append(co)
    out[1] = [a - b for a, b in zip(out[1], out[0])]         # coefficient of lam: M(lam = 1) - M(lam = 0)
    _TAY[key] = tuple(out)
    return _TAY[key]


def null_space(Mat, tol=1e-8):
    U, sv, Vh = np.linalg.svd(Mat)
    n = int(np.sum(sv < tol * max(1.0, sv[0])))
    return Vh[len(sv) - n:].conj().T if n else np.zeros((Mat.shape[0], 0), dtype=complex)


def kept_series(kind, c, lam, L, which="dirichlet"):
    """coefficient vectors phi_k (k = 0..KSER) of the kept solutions at the AdS end; l = 2: two columns (K0 = 0, F1 = 0), l = 1: one column not parallel to g
    (H0inf = 0, F1 = 0; with g it spans the kept space).  Returns (list of series, worst relative inconsistency at the resonances = log terms)"""
    T0, T1 = taylor_pencil(kind, c, L)
    Mj = [T0[j] + lam * T1[j] for j in range(len(T0))]
    if np.imag(lam) == 0:
        Mj = [m.real.astype(complex) for m in Mj]           # real W: real matrices, so that the null vectors are real
    nd = Mj[1].shape[0]
    I = np.eye(nd)
    cols = []
    worst = 0.0
    N = Mj[1]

    def advance(phis, k):
        rhs = sum(Mj[j] @ phis[k + 1 - j] for j in range(2, k + 2)) if k >= 1 else np.zeros(nd, dtype=complex)
        Mk = -k * I - N
        sol = np.linalg.lstsq(Mk, rhs, rcond=1e-12)[0]
        inc = np.linalg.norm(Mk @ sol - rhs) / (np.linalg.norm(Mj[2]) + np.linalg.norm(rhs) + 1e-300)
        return sol, inc

    if kind == "l2":
        n1 = null_space(-I - N)                               # 2 columns: s = -1
        n2 = null_space(-2 * I - N)                           # 1 column: s = -2 (Pi)
        assert n1.shape[1] == 2 and n2.shape[1] == 1, (n1.shape, n2.shape)
        comp = 0 if mutating("ads_flip") else 3             # Dirichlet: the F component of phi_1 vanishes (F1 = 0); control: the H0 component
        a, b = n1[comp, 1], -n1[comp, 0]
        v1 = n1 @ np.array([a, b])
        v1 /= np.linalg.norm(v1)
        sers = []
        for start in (1, 2):
            phis = [np.zeros(nd, dtype=complex) for _ in range(KSER + 1)]
            if start == 1:
                phis[1] = v1
            else:
                phis[2] = n2[:, 0]
            for k in range(start + 1, KSER + 1):
                if k == 2:
                    sol, inc = advance(phis, 2)
                    worst = max(worst, inc)
                    phis[2] = sol
                else:
                    sol, inc = advance(phis, k)
                    phis[k] = sol
            sers.append(phis)
        return sers, worst
    n1 = null_space(-I - N)                                   # l = 1: s = -1 twice, (H0, H2, F) = (1, 1, 0), (0, 0, 1)
    assert n1.shape[1] == 2, n1.shape
    comp = 0 if mutating("ads_flip") else 2                # Dirichlet: the F component of phi_1 vanishes (F1 = 0); control: the H0 component
    v1 = n1 @ np.array([n1[comp, 1], -n1[comp, 0]])
    v1 /= np.linalg.norm(v1)
    phis = [np.zeros(nd, dtype=complex) for _ in range(KSER + 1)]
    phis[1] = v1
    for k in range(2, KSER + 1):
        sol, inc = advance(phis, k)
        phis[k] = sol
    return [phis], worst


def kept_series_A(c, lam):
    """l = 1: the first kept column (H0inf = 1, F1 = kappa H0inf), used by check N2 only"""
    T0, T1 = taylor_pencil("l1", c, 2.0)
    Mj = [(T0[j] + lam * T1[j]).real.astype(complex) for j in range(len(T0))]
    N = Mj[1]
    I = np.eye(3)
    e0 = np.array([1, 0, 0], dtype=complex)
    n1 = null_space(-I - N)
    kappa = math.sqrt(2) * c / (2 * c + (-lam if mutating("kappa") else lam))
    p, *_ = np.linalg.lstsq(-I - N, Mj[2] @ e0, rcond=1e-12)
    inc = np.linalg.norm((-I - N) @ p - Mj[2] @ e0) / (np.linalg.norm(Mj[2]) + 1e-300)
    Mat = np.array([[n1[1, 0], n1[1, 1]], [n1[2, 0], n1[2, 1]]])
    ab = np.linalg.solve(Mat, np.array([-p[1], kappa - p[2]]))
    phis = [e0, p + n1 @ ab] + [np.zeros(3, dtype=complex) for _ in range(KSER - 1)]
    for k in range(2, KSER + 1):
        rhs = sum(Mj[j] @ phis[k + 1 - j] for j in range(2, k + 2))
        phis[k] = np.linalg.solve(-k * I - N, rhs)
    return phis, inc


def eval_series(phis, u):
    v = np.zeros_like(phis[0])
    for k in range(len(phis) - 1, -1, -1):
        v = v * u + phis[k]
    return v


def ads_r0(c, W, ads):
    return ads * max(100.0, 100.0 / math.sqrt(c), 50.0 * W / c)


def left_nodes(r0, c, W):
    """rho nodes from -r0 to 0 with the growth e^{W dx} of a solution (dx = drho/A) below e^15 per chunk, and at most 30 per chunk or 0.6 |rho| (so that a frame
    never spans the 1e300 of an AdS end at large W/c)"""
    K = -2.0 * c / math.pi
    nodes = [-r0]
    r = -r0
    while r < 0.0:
        if r > -2.0 and 15.0 * Am(r, c, K) / W >= -r:
            r = 0.0
        else:
            r = r + min(0.6 * abs(r), 15.0 * Am(r, c, K) / W) if abs(r) > 2.0 else r + 15.0 * Am(r, c, K) / W
            if r > -1e-9:
                r = 0.0
        nodes.append(r)
    return nodes


def integrate_frame(f, args, nodes, Y0, rtol):
    """polar.integrate_frame with the step limit raised (the AdS region at large W/c needs more than 5e5 steps at rtol 1e-12); same Gram-Schmidt"""
    from scipy.integrate import ode
    dim, k = Y0.shape
    atol = 0.1 * rtol
    Q, Rm = np.linalg.qr(Y0)
    Q = Q * np.sign(np.diag(Rm))[None, :]
    solver = ode(f).set_integrator("dop853", rtol=rtol, atol=atol, nsteps=20000000)
    for s, s2 in zip(nodes[:-1], nodes[1:]):
        solver.set_initial_value(Q.reshape(-1), s).set_f_params(*args)
        y = solver.integrate(s2)
        if not solver.successful():
            raise RuntimeError("dop853 failed at s = %g" % s)
        Q, Rm = np.linalg.qr(y.reshape(dim, k))
        Q = Q * np.sign(np.diag(Rm))[None, :]
    return Q


def right_nodes(rfar, W):
    n = int(math.ceil(rfar / (8.0 / W) - 1e-12))
    return [rfar - min(i * 8.0 / W, rfar) for i in range(n + 1)]


def rfar_of(p, W):
    return max(p["rmax0"], p["rmaxW"] / W)


def D_real(W, c, ell, p, L=6.0, seed=3):
    """real W: l = 2 det[QL | QR]; l = 1 det[QL | QR | g] at rho = 0"""
    K = -2.0 * c / math.pi
    if mutating("L_sign"):
        L = -L
    pp = dict(p, rmax0=4.0, rmaxW=0.0) if mutating("rmax") else p
    lam = W * W
    r0 = ads_r0(c, W, p["ads"])
    sers, worst = kept_series("l2" if ell == 2 else "l1", c, lam, L if ell == 2 else 2.0)
    u0 = 1.0 / r0
    cols = np.column_stack([eval_series(s, u0).real for s in sers])
    nodes = left_nodes(r0, c, W)
    rfar = rfar_of(pp, W)
    if ell == 2:
        QL = integrate_frame(rhs4m, (lam, L, c, K), nodes, cols, p["rtol"])
        QR = integrate_frame(rhs4m, (lam, L, c, K), right_nodes(rfar, W), np.random.RandomState(seed).randn(4, 2), p["rtol"])
        return float(np.linalg.det(np.hstack([QL, QR])))
    QL = integrate_frame(rhs3m, (lam, c, K), nodes, cols, p["rtol"])
    QR = integrate_frame(rhs3m, (lam, c, K), right_nodes(rfar, W), np.random.RandomState(seed).randn(3, 1), p["rtol"])
    g = np.array(P.g3n(0.0, lam, float(Am(0.0, c, K)), float(Apm(0.0, c, K))))
    return float(np.linalg.det(np.column_stack([QL[:, 0], QR[:, 0], g / np.linalg.norm(g)])))


def frame_z(rhs, args, nodes, Q0):
    Q, Rm = np.linalg.qr(Q0)
    Q = Q * (np.diag(Rm) / np.abs(np.diag(Rm)))[None, :]
    dim, k = Q.shape
    for s, s2 in zip(nodes[:-1], nodes[1:]):
        sol = solve_ivp(lambda t, y: rhs(t, y, *args), [s, s2], Q.reshape(-1), method="DOP853", rtol=1e-11, atol=1e-30)
        Q, Rm = np.linalg.qr(sol.y[:, -1].reshape(dim, k))
        Q = Q * (np.diag(Rm) / np.abs(np.diag(Rm)))[None, :]
    return Q


def D_cplx(Wc, c, ell, theta, L=6.0, ads=1.0, theta_left=None):
    """complex W: the right frame is integrated along rho = s e^{i theta} from +S to 0 (outgoing at +oo when Re(W e^{i theta}) > 0); the left frame (the kept AdS solutions,
    series start at rho = -r0 e^{i theta_left}) along the ray rho = s e^{i theta_left} to 0.  theta_left = 0 (the real axis, the default) is the stable direction for
    the incoming-dominant kept subspace of the closed AdS end; theta_left = theta rotates both (outgoing-dominant, the Ellis contour)"""
    if mutating("qnm_L"):
        L = L + 1.0
    if theta_left is None:
        theta_left = 0.0
    K = -2.0 * c / math.pi
    e = complex(math.cos(theta), math.sin(theta))
    el = complex(math.cos(theta_left), math.sin(theta_left))
    mu = (Wc * e).real
    lam = Wc * Wc
    S = 22.0 / abs(mu)
    chunk = 6.0 / abs(mu)
    r0 = ads_r0(c, abs(Wc), ads)
    sers, _ = kept_series("l2" if ell == 2 else "l1", c, lam, L if ell == 2 else 2.0)
    u0 = 1.0 / (r0 * el)
    cols = np.column_stack([eval_series(s_, u0) for s_ in sers])
    nodes = left_nodes(r0, c, abs(Wc))
    nr = int(math.ceil(S / chunk))
    rn = [S - i * chunk for i in range(nr)] + [0.0]
    rng = np.random.RandomState(3)
    if ell == 2:
        QL = frame_z(rhs4z, (el, lam, L, c, K), nodes, cols)
        QR = frame_z(rhs4z, (e, lam, L, c, K), rn, rng.randn(4, 2) + 1j * rng.randn(4, 2))
        return complex(np.linalg.det(np.hstack([QL, QR])))
    QL = frame_z(rhs3z, (el, lam, c, K), nodes, cols)
    QR = frame_z(rhs3z, (e, lam, c, K), rn, rng.randn(3, 1) + 1j * rng.randn(3, 1))
    g = np.array(P.g3c(0.0, lam, 1.0 + c, 2.0 * K), dtype=complex)
    return complex(np.linalg.det(np.column_stack([QL[:, 0], QR[:, 0], g / np.linalg.norm(g)])))


def limitreal_command(ell):
    """c -> 0+ at real W (added after the failure of the complex-W limit, see polar_mads.md): |D| of the M-AdS determinant against |D| of the Ellis determinant of polar.py
    (unchanged code, c = 0).  For real W > 0 the kept AdS subspace is the inward-dominant (decaying toward the AdS end) one, as the Ellis condition at the second infinity.
    Declared before the run: relative difference at c = 1e-4 <= 1e-2 at every W, and the difference at c = 1e-4 at most one third of that at c = 1e-3"""
    ok_all = True
    fam0 = st.Fam(0.0, "R2")
    p = RES["R2"]
    Ws = [0.3, 0.7, 1.5, 3.0, 6.0]
    ref = {}
    for W in Ws:
        ref[W] = P.D_l2(W, fam0, P.RES["R2"]) if ell == 2 else P.D_l1(W, fam0, P.RES["R2"])
    worst = {}
    for c in (1e-3, 1e-4):
        rel = []
        for W in Ws:
            d = D_real(W, c, ell, p)
            rel.append(abs(abs(d) - abs(ref[W])) / abs(ref[W]))
            print("l = %d c = %g W = %g: |D_Mads| = %.8e, |D_Ellis| = %.8e, relative difference %.2e" % (ell, c, W, abs(d), abs(ref[W]), rel[-1]), flush=True)
        worst[c] = max(rel)
    ok = worst[1e-4] <= 1e-2 and worst[1e-4] * 3 <= worst[1e-3]
    print(("PASS  " if ok else "FAIL  ") + "L5 real-W limit, l = %d: max relative difference of |D| against the Ellis determinant: %.2e at c = 1e-3, %.2e at c = 1e-4 (declared: <= 1e-2 and a factor 3 smaller)" % (ell, worst[1e-3], worst[1e-4]))
    return ok


def limitdiag_command(ell):
    """c -> 0+ diagnostics: |D| of the M-AdS determinant at the Ellis quasinormal mode (left on the real axis, and rotated as the Ellis code) and the smallest |D| on a window around it"""
    if ell == 2:
        om_e, _, _ = P.qnm_l2(2)
    else:
        om_e, _ = P.qnm_root(P.D_qnm_l1, P.L1_START)
    th = THETA[ell]
    print("Ellis omega = %.9f %+.9fi; |D_Ellis| at the root: %.1e" % (om_e.real, om_e.imag, abs(P.D_qnm_l2(-1j * om_e, 6.0) if ell == 2 else P.D_qnm_l1(-1j * om_e))), flush=True)
    for c in LIMIT_C:
        for tl, name in ((0.0, "left on the real axis"), (th, "both ends rotated")):
            d = D_cplx(-1j * om_e, c, ell, th, theta_left=tl)
            print("c = %g, %s: |D(omega_Ellis)| = %.3e" % (c, name, abs(d)), flush=True)
    return True


ZERO_TOL = 1e-6                                             # a sign change is a root when |D| at the Brent root is below this fraction of the neighboring grid values


def find_roots(Dfun, Ws):
    """sign changes of D on the grid refined by Brent: a root when |D| there is below ZERO_TOL of the grid values around it; otherwise an orientation jump (the sign of
    det[QL | QR] depends on the orientation of the random start frame and flips where its overlap with the dominant subspace passes through zero, with |D| continuous),
    reported and not counted.  Interior minima of |D| below DIP_RATIO of both neighbors with no sign change next to them are even-multiplicity roots (counted twice)"""
    D = np.array([Dfun(W) for W in Ws])
    roots, jumps, brackets = [], [], set()
    for i in range(len(Ws) - 1):
        if np.sign(D[i]) != np.sign(D[i + 1]):
            brackets.add(i)
            r = brentq(Dfun, Ws[i], Ws[i + 1], xtol=1e-14, rtol=1e-13)
            dr = Dfun(r)
            if abs(dr) <= ZERO_TOL * max(abs(D[i]), abs(D[i + 1])):
                roots.append(r)
            else:
                jumps.append(dict(W=r, Dabs=abs(dr), Dneighbors=[float(D[i]), float(D[i + 1])]))
    dips = []
    for i in range(1, len(Ws) - 1):
        if abs(D[i]) < abs(D[i - 1]) and abs(D[i]) < abs(D[i + 1]) and (i - 1) not in brackets and i not in brackets:
            r = minimize_scalar(lambda W: abs(Dfun(W)), bounds=(Ws[i - 1], Ws[i + 1]), method="bounded", options=dict(xatol=1e-12))
            ratio = r.fun / min(abs(D[i - 1]), abs(D[i + 1]))
            dips.append(dict(W=r.x, Dmin=r.fun, ratio=ratio, flagged=bool(ratio < P.DIP_RATIO)))
    return roots, jumps, dips, D


def count_real(ell, c, res):
    p = RES[res]
    lo = 3.0 if mutating("scan_range") else W_LO
    Ws = np.exp(np.linspace(math.log(lo), math.log(W_HI), p["nW"]))

    def Dfun(W):
        d = D_real(W, c, ell, p)
        print("D l=%d c=%g %s W=%.10g D=%.12e t=%.0fs" % (ell, c, res, W, d, time.time() - t0), file=sys.stderr, flush=True)
        return d
    t0 = time.time()
    roots, jumps, dips, D = find_roots(Dfun, Ws)
    probes = {("%g" % W): Dfun(W) for W in PROBES}
    confirm = [dict(W=r, D_seed5=D_real(r, c, ell, p, seed=5), D_seed11=D_real(r, c, ell, p, seed=11), D_seed3=D_real(r, c, ell, p)) for r in roots]
    return dict(ell=ell, c=c, res=res, n_roots=len(roots) + 2 * sum(d["flagged"] for d in dips), roots=roots, confirm=confirm, jumps=jumps, dips=dips, sign_changes=len(roots) + len(jumps),
                D_first=float(D[0]), D_last=float(D[-1]), D_absmin=float(np.min(np.abs(D))), probes=probes, W_lo=lo, W_hi=W_HI, nW=p["nW"],
                seconds=time.time() - t0, mutate=sorted(MUT))


# ------------------------------------------------------------------------------------------------ numerical checks
def check_command():
    ok_all = True

    def line(tag, ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)

    # N1: the Taylor coefficients of the matrices against direct evaluation of the series at a point
    import mpmath as mp
    worst = 0.0
    for kind, c, L in (("l2", 0.3, 6.0), ("l2", 5.0, 12.0), ("l1", 0.03, 2.0)):
        T0, T1 = taylor_pencil(kind, c, L)
        u = 0.01
        K = -2 * c / math.pi
        r = -1 / u
        As = 2 * c / u**2 + 1 + 2 * c + K * ((1 / u**2 + 1) * math.atan(u) - 1 / u)
        A1 = -4 * c / u + K * u**2 * (2 / u**2 - 2 * math.atan(u) / u**3)
        for lamv in (0.0, 1.7):
            ent = P.m4_entries(r, lamv, L, As, A1) if kind == "l2" else P.m3_entries(r, lamv, As, A1)
            ref = -np.array(ent).reshape(T0[0].shape)
            ser = sum((T0[j] + lamv * T1[j]) * u**j for j in range(len(T0)))
            worst = max(worst, np.max(np.abs(ser - ref)) / np.max(np.abs(ref)))
    if mutating("ser_coef"):
        worst += 1e-3
    line("N1 Taylor coefficients (u = 1/|rho|, mpmath 45 digits, FFT) of the polar systems against the exact matrix at u = 0.01 (3 members, 2 values of W^2)", worst < 1e-9,
         "max relative difference %.2e (declared <= 1e-9; the series is cut at u^%d)" % (worst, KSER + 1))
    # N4: the emitted matrices with A = 2 c rho^2 + a, A' = 4 c rho + b against polar.py's, and against 45-digit evaluation at rho = -3000
    worst_mid, worst_far, worst_far_polar = 0.0, 0.0, 0.0
    for kind, c, L, lamv in (("l2", 0.01, 6.0, 2.0), ("l2", 3.0, 12.0, 0.4), ("l1", 0.2, 2.0, 5.0)):
        K = -2 * c / math.pi
        for rho in (-8.0, -30.0):
            u = -1.0 / rho
            a, b = 1 + 2 * c + K * float(_gser(u, 14)), K * float(_gpser(u, 14))
            ent_new = np.array(m4_ads(rho, lamv, L, c, a, b) if kind == "l2" else m3_ads(rho, lamv, c, a, b))
            ent_old = np.array(P.m4n(rho, lamv, L, float(Am(rho, c, K)), float(Apm(rho, c, K))) if kind == "l2" else P.m3n(rho, lamv, float(Am(rho, c, K)), float(Apm(rho, c, K))))
            worst_mid = max(worst_mid, np.max(np.abs(ent_new - ent_old)) / np.max(np.abs(ent_old)))
        mp.mp.dps = 50
        rho = mp.mpf(-3000)
        cc, uu = mp.mpf(c), mp.mpf(1) / 3000
        Kmp = -2 * cc / mp.pi
        g = (1 / uu**2 + 1) * mp.atan(uu) - 1 / uu
        As_mp = 2 * cc / uu**2 + 1 + 2 * cc + Kmp * g
        A1_mp = -4 * cc / uu + Kmp * uu**2 * (2 / uu**2 - 2 * mp.atan(uu) / uu**3)
        ref = P.m4_entries(rho, mp.mpf(lamv), mp.mpf(L), As_mp, A1_mp) if kind == "l2" else P.m3_entries(rho, mp.mpf(lamv), As_mp, A1_mp)
        ref = np.array([float(x) for x in ref])
        rho_f = -3000.0
        a, b = 1 + 2 * c + K * float(_gser(1 / 3000.0, 14)), K * float(_gpser(1 / 3000.0, 14))
        new = np.array(m4_ads(rho_f, lamv, L, c, a, b) if kind == "l2" else m3_ads(rho_f, lamv, c, a, b))
        old = np.array(P.m4n(rho_f, lamv, L, float(Am(rho_f, c, K)), float(Apm(rho_f, c, K))) if kind == "l2" else P.m3n(rho_f, lamv, float(Am(rho_f, c, K)), float(Apm(rho_f, c, K))))
        worst_far = max(worst_far, np.max(np.abs(new - ref)) / np.max(np.abs(ref)))
        worst_far_polar = max(worst_far_polar, np.max(np.abs(old - ref)) / np.max(np.abs(ref)))
    if mutating("emit_coef"):
        worst_far += 1e-3
    line("N4 emitted matrices (A = 2c rho^2 + a, A' = 4c rho + b) against polar.py's at rho = -8, -30 and against 50-digit evaluation at rho = -3000 (3 members)", worst_mid < 1e-9 and worst_far < 1e-11,
         "relative differences %.1e (polar.py tables at rho = -8, -30), %.1e (emitted tables against 50 digits at rho = -3000; declared <= 1e-11); polar.py's own tables against 50 digits there: %.1e" % (worst_mid, worst_far, worst_far_polar))
    # N2: l = 1: g of #218 lies in the span of the two kept columns
    for c, W in ((0.03, 1.1), (1.0, 2.3), (10.0, 5.0)):
        lam = W * W
        sB, wB = kept_series("l1", c, lam, 2.0)
        sA, incA = kept_series_A(c, lam)
        r0 = 3000.0 / math.sqrt(c) if c < 1 else 3000.0
        u0 = 1.0 / r0
        K = -2.0 * c / math.pi
        g = np.array(P.g3n(-r0, lam, float(Am(-r0, c, K)), float(Apm(-r0, c, K))))
        cols = np.column_stack([eval_series(sA, u0).real, eval_series(sB[0], u0).real])
        scale = np.array([1.0, u0, u0])                    # compare per component scale
        coef, *_ = np.linalg.lstsq(cols / scale[:, None], g / scale, rcond=None)
        resid = np.linalg.norm((cols @ coef - g) / scale) / np.linalg.norm(g / scale)
        line("N2 l = 1 at c = %g, W = %g: the gauge solution g of #218 lies in the span of the two kept columns at rho = -%.0f" % (c, W, r0), resid < 1e-6,
             "relative residual of the fit %.2e (declared <= 1e-6; the closed form of g and the kept series share nothing but the system), no-log inconsistency %.1e %.1e (declared <= %g)" %
             (resid, wB, incA, NOLOG_TOL))
        ok_all &= max(wB, incA) <= NOLOG_TOL
    # N3: the ODE residual of the l = 2 kept series: integrate one column from u0 to u1 and compare with the series at u1
    for c, W in ((0.5, 1.0), (5.0, 3.0)):
        lam = W * W
        K = -2.0 * c / math.pi
        sers, worst_inc = kept_series("l2", c, lam, 6.0)
        r0, r1 = 2000.0, 800.0
        errs = []
        for ser in sers:
            y0 = eval_series(ser, 1 / r0).real
            sol = solve_ivp(lambda t, y: rhs4m_one(t, y, lam, 6.0, c, K), [-r0, -r1], y0, method="DOP853", rtol=1e-13, atol=1e-30)
            y1 = eval_series(ser, 1 / r1).real
            errs.append(np.linalg.norm(sol.y[:, -1] - y1) / np.linalg.norm(y1))
        line("N3 l = 2 at c = %g, W = %g: both kept columns integrated from rho = -%g to -%g against the series" % (c, W, r0, r1), max(errs) < 1e-8 and worst_inc <= NOLOG_TOL,
             "relative differences %s (declared <= 1e-8), no-log inconsistency %.1e (declared <= %g)" % (["%.1e" % e for e in errs], worst_inc, NOLOG_TOL))
    return ok_all


def rhs4m_one(rho, y, lam, L, c, K):
    m = np.array(mat4(rho, lam, L, c, K)).reshape(4, 4)
    return m @ y


# ------------------------------------------------------------------------------------------------ S6: Chebyshev eigenvalue check
SPEC = {"S-A": dict(N=70), "S-B": dict(N=100)}
SPEC_RHO_M, SPEC_XR = 10.0, 60.0                            # interface of the two domains at rho = -10, right end at rho = 60
SPEC_TOL = {"S-A": 5e-2, "S-B": 2e-2}
SPEC_WLO, SPEC_WHI = 0.1, 8.0                               # W range in which the Chebyshev eigenvalues are compared with the roots


def spectral_eigs(ell, c, N):
    """Chebyshev collocation of the polar system as a pencil (A - lam B) Phi = 0, lam = W^2.  Left domain u = 1/|rho| in (0, 1/10], where the kept conditions are
    exact (l = 2: K(0) = 0 and dF/du(0) = 0; l = 1: (2c + lam) dF/du(0) = sqrt2 c H0(0)); right domain rho in [-10, 60] with two generic conditions at rho = 60 (K = F = 0 for l = 2,
    H0 = F = 0 for l = 1); continuity at rho = -10.  Shares with the shooting the system matrices and the conditions, nothing of the series, the integration, the
    matching determinant or the root search."""
    from scipy.linalg import eig
    K = -2.0 * c / math.pi
    nd = 4 if ell == 2 else 3
    L = 6.0 if ell == 2 else 2.0
    if mutating("L_sign") and ell == 2:
        L = -L
    D, xc = st.cheb(N)
    um = 1.0 / SPEC_RHO_M
    u = um * (1 + xc) / 2
    Du = D * 2.0 / um
    rb, ra = SPEC_XR, -SPEC_RHO_M
    rho = ra + (rb - ra) * (1 + xc) / 2                       # node 0 at rb, node N at ra
    Dr = D * 2.0 / (rb - ra)
    nt = nd * (N + 1)
    nunk = 2 * nt
    A = np.zeros((nunk, nunk))
    B = np.zeros((nunk, nunk))

    def idx(dom, node, comp):
        return dom * nt + node * nd + comp

    def mats(rho_, lamv):
        if ell == 2:
            if rho_ < -5.0:
                uu = -1.0 / rho_
                return np.array(m4a(rho_, lamv, L, c, 1.0 + 2.0 * c + K * _gser(uu, 14), K * _gpser(uu, 14))).reshape(4, 4)
            return np.array(P.m4n(rho_, lamv, L, Am(rho_, c, K), Apm(rho_, c, K))).reshape(4, 4)
        if rho_ < -5.0:
            uu = -1.0 / rho_
            return np.array(m3a(rho_, lamv, c, 1.0 + 2.0 * c + K * _gser(uu, 14), K * _gpser(uu, 14))).reshape(3, 3)
        return np.array(P.m3n(rho_, lamv, Am(rho_, c, K), Apm(rho_, c, K))).reshape(3, 3)
    row = 0
    # left domain (dom 0): rows u dPhi/du - (M_rho/u) Phi = 0 at nodes 0..N-1 (u > 0)
    for j in range(N):
        M0, M1 = mats(-1.0 / u[j], 0.0), None
        M1 = mats(-1.0 / u[j], 1.0) - M0
        for i in range(nd):
            for k in range(N + 1):
                A[row, idx(0, k, i)] += u[j] * Du[j, k]
            for k in range(nd):
                A[row, idx(0, j, k)] -= M0[i, k] / u[j]
                B[row, idx(0, j, k)] += M1[i, k] / u[j]
            row += 1
    # left conditions at u = 0 (node N)
    if ell == 2:
        A[row, idx(0, N, 2)] = 1.0
        row += 1
        for k in range(N + 1):
            A[row, idx(0, k, 3)] += Du[N, k]
        row += 1
    else:
        sgn = -1.0 if mutating("kappa") else 1.0
        for k in range(N + 1):
            A[row, idx(0, k, 2)] += 2.0 * c * Du[N, k]
            B[row, idx(0, k, 2)] += -sgn * Du[N, k]
        A[row, idx(0, N, 0)] += -math.sqrt(2.0) * c
        row += 1
    # right domain (dom 1): rows dPhi/drho - M Phi = 0 at nodes 1..N
    for j in range(1, N + 1):
        M0 = mats(rho[j], 0.0)
        M1 = mats(rho[j], 1.0) - M0
        for i in range(nd):
            for k in range(N + 1):
                A[row, idx(1, k, i)] += Dr[j, k]
            for k in range(nd):
                A[row, idx(1, j, k)] -= M0[i, k]
                B[row, idx(1, j, k)] += M1[i, k]
            row += 1
    # right conditions at rho = rb (node 0)
    for comp in ((2, 3) if ell == 2 else (0, 2)):
        A[row, idx(1, 0, comp)] = 1.0
        row += 1
    # continuity at rho = -10: left node 0 (u = um) with right node N
    for i in range(nd):
        A[row, idx(0, 0, i)] = 1.0
        A[row, idx(1, N, i)] = -1.0
        row += 1
    assert row == nunk, (row, nunk)
    ev = eig(A, B, right=False)
    return ev[np.isfinite(ev)]


def classify(ev, whi):
    """growing eigenvalues: lam off the closed negative real axis (Re sqrt(lam) > 0 with |lam| in range)"""
    out = []
    for e in ev:
        if abs(e) > whi**2 or abs(e) < 1e-4:
            continue
        if abs(e.imag) <= 1e-7 * abs(e) and e.real < 0:
            continue
        if e.real < 0 and abs(e.imag) < 1e-6:
            continue
        out.append(e)
    return out


def spectral_command(ell, c, jsonfile=None):
    """growing eigenvalues of the Chebyshev pencil at two resolutions.  Real ones (0.1 <= W <= 8) are counted per resolution and compared with the roots of the shooting in the same window;
    complex ones that appear in both resolutions (2e-2 relative) are listed for refinement by complex shooting (`refine`)"""
    ref = []
    if jsonfile:
        o = json.load(open(jsonfile))
        ref = sorted(r for r in o["roots"] if SPEC_WLO <= r <= SPEC_WHI)
    res = {}
    for which in ("S-A", "S-B"):
        ev = spectral_eigs(ell, c, SPEC[which]["N"])
        g = [e for e in classify(ev, SPEC_WHI) if abs(e) >= SPEC_WLO**2]
        res[which] = sorted(g, key=lambda z: (abs(z.imag) > 1e-6 * abs(z), abs(z)))
    out = dict(ell=ell, c=c, mutate=sorted(MUT))
    isreal = lambda e: abs(e.imag) <= 1e-6 * abs(e) and e.real > 0
    for which in ("S-A", "S-B"):
        out[which] = [[e.real, e.imag] for e in res[which]]
        out["W_real_" + which] = sorted(math.sqrt(e.real) for e in res[which] if isreal(e))
    both = [a for a in res["S-A"] if any(abs(a - b) <= 2e-2 * abs(b) for b in res["S-B"])]
    out["both"] = [[e.real, e.imag] for e in both]
    cplx_both = [e for e in both if abs(e.imag) > 1e-6 * abs(e)]
    out["n_complex"] = len(cplx_both)
    ok = True
    if jsonfile:
        for w in ("S-A", "S-B"):
            wr = out["W_real_" + w]
            best = [min((abs(x - r) / r for x in wr), default=float("inf")) for r in ref]
            out["rel_" + w] = best
            out["n_real_" + w] = len(wr)
            ok &= len(wr) == len(ref) and all(b <= SPEC_TOL[w] for b in best)
    out["pass_real"] = bool(ok)
    out["pass"] = bool(ok and not cplx_both)
    return out


def refine_command(ell, c, w0, res):
    p = RES[res]
    f = lambda v: (lambda d: [d.real, d.imag])(D_cplx(complex(v[0], v[1]), c, ell, 0.0, ads=p["ads"]))
    r = root(f, [w0.real, w0.imag], tol=1e-12)
    return dict(ell=ell, c=c, res=res, W=[r.x[0], r.x[1]], success=bool(r.success), D=float(np.hypot(*f(r.x))))


# ------------------------------------------------------------------------------------------------ limit c -> 0+ (planted: Ellis polar quasinormal modes)
LIMIT_C = (1e-4, 3e-4, 1e-3)
ELLIS_START = {2: complex(1.74, -0.305), 1: complex(0.6814, -0.6177)}
THETA = {2: P.QNM_THETA, 1: P.QNM_THETA_L1}


def limit_command(ell):
    ok_all = True

    def line(tag, ok, msg):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)
    t0 = time.time()
    if ell == 2:
        om_e, conv_e, res_e = P.qnm_l2(2)
    else:
        om_e, conv_e = P.qnm_root(P.D_qnm_l1, P.L1_START)
        res_e = 0.0
    line("L0 Ellis polar l = %d quasinormal mode (polar.py, unchanged)" % ell, conv_e, "omega = %.9f %+.9fi (%.0f s)" % (om_e.real, om_e.imag, time.time() - t0))
    roots = []
    for c in LIMIT_C:
        f = lambda v: (lambda d: [d.real, d.imag])(D_cplx(-1j * (v[0] + 1j * v[1]), c, ell, THETA[ell]))
        start = om_e
        r = root(f, [start.real, start.imag], tol=1e-11)
        om = complex(r.x[0], r.x[1])
        resD = float(np.hypot(*f(r.x)))
        roots.append(om)
        line("L1 c = %g, l = %d: complex root of the M-AdS polar determinant near the Ellis mode" % (c, ell), r.success and resD <= 1e-8,
             "omega = %.9f %+.9fi, |omega - omega_Ellis| = %.3e, /c = %.4f, |D| at the root %.1e (declared <= 1e-8) (%.0f s)" % (om.real, om.imag, abs(om - om_e), abs(om - om_e) / c, resD, time.time() - t0))
    ratio = (abs(roots[2] - om_e) / LIMIT_C[2]) / (abs(roots[0] - om_e) / LIMIT_C[0])
    line("L2 the shift is linear in c: [|omega(1e-3) - omega_E|/1e-3] / [|omega(1e-4) - omega_E|/1e-4]", abs(ratio - 1) <= 0.3, "%.4f (declared within 30%% of 1)" % ratio)
    cs = np.array(LIMIT_C)
    z = np.array(roots)
    a0 = np.linalg.solve(np.vander(cs, 3, increasing=True), z)[0]
    line("L3 quadratic extrapolation of the three roots to c = 0 against the Ellis mode", abs(a0 - om_e) <= 1e-7, "|extrapolated - Ellis| = %.2e (declared <= 1e-7), extrapolated %.9f %+.9fi" % (abs(a0 - om_e), a0.real, a0.imag))
    if ell == 2:
        pr, pi_ = P.PUB_QNM[2]
        line("L4 the Ellis mode against [ABCKY23] Table 1 (P2)", abs(om_e.real - pr) <= P.PUB_TOL[0] and abs(om_e.imag - pi_) <= P.PUB_TOL[1],
             "%.6f %+.6fi against %.2f %+.3fi (declared %g, %g)" % (om_e.real, om_e.imag, pr, pi_, P.PUB_TOL[0], P.PUB_TOL[1]))
    else:
        om2, c2 = P.qnm_root(lambda W: P.D_qnm_schr(W, 0), P.L1_START)
        line("L4 the Ellis mode against the master equation at L = 2 (P3a)", c2 and abs(om_e - om2) <= P.L1_TOL, "|difference| = %.1e (declared <= %g)" % (abs(om_e - om2), P.L1_TOL))
    return ok_all


# ------------------------------------------------------------------------------------------------ report
CONFIRM_TOL = 1e-9


def report_command(d):
    ok_all = True
    rows = {}
    for fn in glob.glob(d + "/mads_l*_R*.json"):
        o = json.load(open(fn))
        rows.setdefault((o["ell"], o["c"]), {})[o["res"]] = o
    print("M-AdS wormholes, polar modes, gravitational Dirichlet condition at the AdS end, real W in [%g, %g] per b; n = roots + 2 (flagged dips); jumps = orientation jumps (not counted)" % (W_LO, W_HI))
    for ell in (2, 1):
        print("\nl = %d" % ell)
        print("%8s | %-3s %-3s | %-14s %-14s | %-9s | %-6s %-6s | %-9s %-9s | %s" % ("c", "nR1", "nR2", "W R1", "W R2", "R1 v R2", "jumpR1", "jumpR2", "|D|probe", "seed conf", "status"))
        for (e, c) in sorted(rows):
            if e != ell:
                continue
            r1, r2 = rows[(e, c)].get("R1"), rows[(e, c)].get("R2")
            if r1 is None or r2 is None:
                print("%8g | incomplete" % c)
                ok_all = False
                continue
            w1, w2 = sorted(r1["roots"]), sorted(r2["roots"])
            rel = max([abs(a - b) / b for a, b in zip(w1, w2)] or [0.0])
            prb = max(abs(abs(r1["probes"][k]) - abs(r2["probes"][k])) / max(abs(r1["probes"][k]), abs(r2["probes"][k])) for k in r1["probes"])
            conf = max([max(abs(x["D_seed5"]), abs(x["D_seed11"])) for r in (r1, r2) for x in r["confirm"]] or [0.0])
            ok = r1["n_roots"] == r2["n_roots"] and len(w1) == len(w2) and rel <= ROOT_AGREE and prb <= PROBE_TOL and conf <= CONFIRM_TOL
            ok_all &= ok
            print("%8g | %-3d %-3d | %-14s %-14s | %-9.1e | %-6d %-6d | %-9.1e %-9.1e | %s" % (c, r1["n_roots"], r2["n_roots"], ",".join("%.8f" % w for w in w1) or "none", ",".join("%.8f" % w for w in w2) or "none",
                                                                                             rel, len(r1["jumps"]), len(r2["jumps"]), prb, conf, "ok" if ok else "FAIL"))
    print("\nR1 against R2, |D| at the probes: largest relative difference over the members, by W (and the range of |D|, the largest absolute difference at W = 0.01 for c >= 0.2)")
    for ell in (2, 1):
        parts = []
        for k in ("0.01", "0.1", "1", "3", "8", "24"):
            rels, ds, absd = [], [], []
            for (e, c), v in rows.items():
                if e == ell and "R1" in v and "R2" in v:
                    a, b = abs(v["R1"]["probes"][k]), abs(v["R2"]["probes"][k])
                    rels.append(abs(a - b) / max(a, b))
                    ds.append(b)
                    if k == "0.01" and c >= 0.2:
                        absd.append(abs(a - b))
            parts.append("W = %s: %.1e (|D| %.1e .. %.1e%s)" % (k, max(rels), min(ds), max(ds), ", abs <= %.1e" % max(absd) if absd else ""))
        print("l = %d: %s" % (ell, "; ".join(parts)))
    return ok_all


# ------------------------------------------------------------------------------------------------ driver
def main():
    global MUT
    argv = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT |= set(a.split("=", 1)[1].split(","))
    opts = {a.split("=")[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    pos = [a for a in argv if not a.startswith("--")]
    cmd = pos[0] if pos else None
    if cmd == "derive":
        ok, _ = derive_command()
        sys.exit(0 if ok else 1)
    if cmd == "emit":
        emit_command()
        return
    if cmd == "check":
        sys.exit(0 if check_command() else 1)
    if cmd == "count":
        o = count_real(int(pos[1]), float(pos[2]), opts.get("--res", "R2"))
        s = json.dumps(o, indent=1)
        if "--out" in opts:
            open(opts["--out"], "w").write(s)
        print(s)
        return
    if cmd == "spectral":
        o = spectral_command(int(pos[1]), float(pos[2]), opts.get("--ref"))
        txt = json.dumps(o, indent=1)
        if "--out" in opts:
            open(opts["--out"], "w").write(txt)
        print(txt)
        sys.exit(0 if o["pass_real"] or not opts.get("--ref") else 1)
    if cmd == "refine":
        o = refine_command(int(pos[1]), float(pos[2]), complex(float(pos[3]), float(pos[4])), opts.get("--res", "R1"))
        print(json.dumps(o, indent=1))
        return
    if cmd == "report":
        sys.exit(0 if report_command(pos[1]) else 1)
    if cmd == "limitreal":
        sys.exit(0 if limitreal_command(int(pos[1])) else 1)
    if cmd == "limitdiag":
        sys.exit(0 if limitdiag_command(int(pos[1])) else 1)
    if cmd == "limit":
        sys.exit(0 if limit_command(int(pos[1])) else 1)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
