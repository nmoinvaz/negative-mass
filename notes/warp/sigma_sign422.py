#!/usr/bin/env python3
"""The sign of Sigma = 4 h S11 on the analytic conical members (issue #422).

#374 (conical_degeneration.md) found no sign change of Sigma on 376 member-sides. Here, with p = eta F', q = eta^2 F'' + eta F',
ell1 = (eta^2 + 2) p^2 + 2 F q - 2 p F and ell2 = (eta^2 + 1) ell1 + 2 eta^2 p F:

    eta^2 Sigma = -(F q + p^2)^2 - p^3 (2 F + p (1 + eta^2)),        eta^2 Sigma ell1 + q^2 ell2 = -eta^4 N.

With two sum-of-squares identities this gives Sigma <= 0 at every real point of N = 0 with eta != 0, with equality only on the
surfaces Z1, Z2 (`zeros`). On a member: Sigma < 0 on its real-analytic interval J except, on the sides of class A (normalized
F(0) in (0, 1), F'(0) < 0), at the one zero of phi2 = eta F'/F + 2/((eta^2 + 1)(eta^2 + 2)), where Sigma = 0 with a zero of even order.

Checks: `ident`, `ineq`, `zeros`, `lead0` (exact, sympy); `planted_tangent`, `planted_phi2` (planted truth through the margin and phi2
code); `members_A` (route A, #374's flow, on 376 sides: the margin max Sigma/scale, the phi2 zeros); `routes_z2` (route C, #374's crate
chain, on the class A sides). Each check has a control --mutate=NAME (MUTATIONS) that must make the run exit 1.

Usage (from the repository root):
    sigma_sign422.py --run-a=plus --out=A_plus.jsonl          route A on the 188 plus sides (resumable)
    sigma_sign422.py --run-a=minus --out=A_minus.jsonl
    sigma_sign422.py --run-c --out=C.jsonl [--bin=PATH]       route C on the class A sides (resumable)
    sigma_sign422.py --records=A_plus.jsonl,A_minus.jsonl --crecords=C.jsonl [--bin=PATH]    all checks of record
    sigma_sign422.py --mutate=NAME [--records=... --crecords=...] [--bin=PATH]               one control (member checks on the control subset)
Exit 1 if a check fails."""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = _argv[:1]  # conical_degeneration and the modules it imports read sys.argv when imported
import conical_degeneration as cd  # noqa: E402
sys.argv = _argv

mp.mp.dps = 40
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
if "bin" in OPTS:
    cd.BIN = OPTS["bin"]

MUTATIONS = {
    "id-l2": ("ident", "ell2 with (eta^2 + 2) in place of (eta^2 + 1) as the factor of ell1"),
    "ineq-sq": ("ineq", "the second square ((E+1)(E+3) a - 2)^2 in place of ((E+1)(E+2) a - 2)^2"),
    "z2-q": ("zeros", "Z2's q with (eta^2 + 1)^3 in place of (eta^2 + 1)^2"),
    "lead-a2": ("lead0", "a2 = -g^2/f (the value of F''(0)) in place of -g^2/(2f)"),
    "margin-grid": ("planted_tangent", "the margin is the maximum over #374's grid |eta| = 1e-6 * 1.02^j only, no refinement"),
    "phi2-loc": ("planted_phi2", "the phi2 locator returns the sample nearest the sign change, no brentq"),
    "margin-sigma": ("members_A", "the monomial -2 F'^4 eta^2 of Sigma with the coefficient -1.99 in the margin code"),
    "crate-phi2": ("routes_z2", "route C's phi2 with 2 (1 + 1e-6) in place of 2 in its second term"),
    "samp-sig": ("sample_n0", "#374's SIGMA_BAD (2 F'^2 eta replaced in the square) in place of Sigma"),
}

RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# Symbols and the theta variables p = eta F' = theta F, q = theta p (theta = eta d/d eta)
# ---------------------------------------------------------------------------------------------------------------
eta, F0, F1, F2 = cd.eta, cd.F0, cd.F1, cd.F2
Fs, ps, qs, es, rs = sp.symbols("F p q e r")
E = es**2
TO_PQ = {F0: Fs, F1: ps / es, F2: (qs - ps) / es**2, eta: es}
NT = sp.expand(sp.cancel(cd.NCON.subs(TO_PQ) * es**4))  # eta^4 N in (F, p, q, e)
SIG2 = sp.expand(sp.cancel(cd.SIGMA.subs(TO_PQ) * es**2))  # eta^2 Sigma
L1 = (E + 2) * ps**2 + 2 * Fs * qs - 2 * ps * Fs
L2 = (E + 1) * L1 + 2 * E * ps * Fs
Z1 = {ps: -2 * Fs / (E + 2), qs: sp.Integer(0)}
Z2 = {ps: -2 * Fs / ((E + 1) * (E + 2)), qs: -4 * Fs / ((E + 1) ** 2 * (E + 2))}


def theta_q(expr_N):
    """theta q on N = 0 by implicit differentiation (theta e = e, theta F = p, theta p = q, theta q = r)."""
    thN = es * sp.diff(expr_N, es) + ps * sp.diff(expr_N, Fs) + qs * sp.diff(expr_N, ps) + rs * sp.diff(expr_N, qs)
    return sp.solve(thN, rs)[0]


def c_ident():
    l2 = L2
    if MUT == "id-l2":
        l2 = (E + 2) * L1 + 2 * E * ps * Fs
    a = sp.expand(SIG2 - (-(Fs * qs + ps**2) ** 2 - ps**3 * (2 * Fs + ps * (1 + E))))
    b = sp.expand(SIG2 * L1 + qs**2 * l2 + NT)
    c = sp.expand(l2 - (E + 1) * L1 - 2 * E * ps * Fs)
    check("ident", a == 0 and b == 0 and c == 0,
          f"eta^2 Sigma = -(Fq + p^2)^2 - p^3 (2F + p(1 + eta^2)): residual {a}; eta^2 Sigma ell1 + q^2 ell2 + eta^4 N: {len(sp.Add.make_args(b)) if b != 0 else 0} "
          f"terms left; ell2 - (eta^2+1) ell1 - 2 eta^2 p F: {c} (exact)")


def c_ineq():
    s, tau, a, EE, G = sp.symbols("s tau a E G")
    # change of variables p = F s, q = F (tau - s^2), E = eta^2
    sub = {ps: Fs * s, qs: Fs * (tau - s**2)}
    Qv = tau**2 + s**3 * (2 + (EE + 1) * s)
    r1 = sp.expand((SIG2.subs(sub) + Fs**4 * Qv).subs(es, sp.sqrt(EE)))
    r2 = sp.expand((L1.subs(sub) - Fs**2 * (EE * s**2 - 2 * s + 2 * tau)).subs(es, sp.sqrt(EE)))
    r3 = sp.expand((L2.subs(sub) - Fs**2 * ((EE + 1) * (EE * s**2 + 2 * tau) - 2 * s)).subs(es, sp.sqrt(EE)))
    # N in (s, tau): eta^4 N = F^4 [G L1 Q - (s^2 - tau)^2 L2] with G = F^2 (linear in G)
    Ct = sp.expand((NT.subs(sub) / Fs**4).subs(es, sp.sqrt(EE)).subs(Fs, sp.sqrt(G)))
    r4 = sp.expand(Ct - (G * (EE * s**2 - 2 * s + 2 * tau) * Qv - (s**2 - tau) ** 2 * ((EE + 1) * (EE * s**2 + 2 * tau) - 2 * s)))
    sq2 = ((EE + 1) * (EE + 3) * a - 2) ** 2 if MUT == "ineq-sq" else ((EE + 1) * (EE + 2) * a - 2) ** 2
    i1 = sp.expand((EE * a**2 + 2 * a) ** 2 - 4 * a**3 * (2 - (EE + 1) * a) - a**2 * (((EE + 2) * a - 2) ** 2 + 8 * EE * a))
    i2 = sp.expand(((EE + 1) * EE * a**2 + 2 * a) ** 2 - 4 * (EE + 1) ** 2 * a**3 * (2 - (EE + 1) * a) - a**2 * sq2)
    ok = all(x == 0 for x in (r1, r2, r3, r4, i1, i2))
    check("ineq", ok, f"eta^2 Sigma = -F^4 Q, ell1 = F^2 L1, ell2 = F^2 L2, eta^4 N = F^4 (G L1 Q - (s^2 - tau)^2 L2): residuals "
          f"{[int(x != 0) for x in (r1, r2, r3, r4)]}; the two squares: residuals {[int(x != 0) for x in (i1, i2)]} (exact)")


def c_zeros():
    z2 = dict(Z2)
    if MUT == "z2-q":
        z2[qs] = -4 * Fs / ((E + 1) ** 3 * (E + 2))
    out = []
    ok = True
    for nm, z in (("Z1", Z1), ("Z2", z2)):
        n = sp.simplify(NT.subs(z))
        sg = sp.simplify(SIG2.subs(z))
        nq = sp.factor(sp.diff(NT, qs).subs(z))
        ok &= n == 0 and sg == 0 and nq != 0
        out.append(f"{nm}: N {n}, Sigma {sg}, N_q {nq}")
    thq = sp.factor(theta_q(NT).subs(Z1))
    ok &= sp.simplify(thq + 4 * Fs * (E + 1) / (E + 2) ** 2) == 0
    s_ = ps / Fs
    phi2 = s_ + 2 / ((E + 1) * (E + 2))
    thphi = es * sp.diff(phi2, es) + ps * sp.diff(phi2, Fs) + qs * sp.diff(phi2, ps)
    thphi_z2 = sp.factor(thphi.subs(Z2))
    ok &= sp.simplify(thphi_z2 + 4 * (2 * E**2 + 4 * E + 3) / ((E + 1) ** 2 * (E + 2) ** 2)) == 0
    nq0 = sp.factor(NT.subs(qs, 0))
    ok &= sp.expand(nq0 - ps**4 * ((E + 2) ** 2 * ps**2 - 4 * Fs**2)) == 0
    # Lemma 1 of #374 in the jets: N(F' = 0) = a3 F''^3, so N = 0 there forces N_F'' = 3 a3 F''^2 = 0
    a3 = 2 * F0 * eta**2 * (F0**2 - eta**2 - 1)
    l1 = sp.expand(cd.NCON.subs(F1, 0) - a3 * F2**3) == 0 and sp.expand(sp.diff(cd.NCON, F2).subs(F1, 0) - 3 * a3 * F2**2) == 0
    ok &= l1
    check("zeros", ok, "; ".join(out) + f"; theta q at Z1 = {thq}; theta phi2 at Z2 = {thphi_z2}; eta^4 N(q = 0) = {nq0}; "
          f"N(F' = 0) = a3 F''^3 and N_F''(F' = 0) = 3 a3 F''^2: {l1} (exact)")


def c_lead0():
    f, g, a2, a3, a4 = sp.symbols("f g a2 a3 a4")
    Fser = f + g * es + a2 * es**2 + a3 * es**3 + a4 * es**4
    pser = sp.expand(es * sp.diff(Fser, es))
    qser = sp.expand(es * sp.diff(pser, es))

    def trunc(x, n):
        x = sp.expand(x)
        return sum(x.coeff(es, k) * es**k for k in range(n + 1))

    # eta^4 N along the series, orders 0..5 (a4 enters first at order 6)
    Nser = trunc(NT.subs({Fs: Fser, ps: pser, qs: qser}), 5)
    low = [sp.factor(Nser.coeff(es, k)) for k in range(4)]
    sol_a2 = sp.solve(Nser.coeff(es, 4), a2)
    a2v = -g**2 / f if MUT == "lead-a2" else sol_a2[0]
    sol_a3 = sp.solve(sp.expand(Nser.coeff(es, 5).subs(a2, a2v)), a3)
    a3v = sp.factor(sol_a3[0])
    sub = {a2: a2v, a3: a3v}
    l1s = trunc(L1.subs({Fs: Fser, ps: pser, qs: qser}).subs(sub), 4)
    l2s = trunc(L2.subs({Fs: Fser, ps: pser, qs: qser}).subs(sub), 3)
    c3 = sp.factor(l1s.coeff(es, 3))
    ok = (all(x == 0 for x in low) and len(sol_a2) == 1 and sp.simplify(a2v + g**2 / (2 * f)) == 0
          and all(sp.simplify(l1s.coeff(es, k)) == 0 for k in range(3)) and sp.simplify(c3 - 2 * f * g / (f**2 - 1)) == 0
          and a4 not in c3.free_symbols and sp.simplify(l2s.coeff(es, 3) - 2 * f**3 * g / (f**2 - 1)) == 0
          and sp.expand(qser.coeff(es, 1) - g) == 0)
    check("lead0", ok, f"orders 0-3 of eta^4 N vanish; a2 = {a2v}, a3 = {a3v}; ell1 = ({c3}) eta^3 + O(eta^4), ell2 = "
          f"({sp.factor(l2s.coeff(es, 3))}) eta^3 + ..., q = g eta + O(eta^2) (exact in Q(f, g))")


# ---------------------------------------------------------------------------------------------------------------
# Sigma, its scale and its derivative along a member, numerically
# ---------------------------------------------------------------------------------------------------------------
ARGS4 = (eta, F0, F1, F2)
SIG_TERMS = list(sp.Add.make_args(cd.SIGMA))  # 7 monomials
_np_terms = sp.lambdify(ARGS4, SIG_TERMS, "numpy")
_mp_terms = sp.lambdify(ARGS4, SIG_TERMS, "mpmath")
_SIG_GRAD = [sp.diff(cd.SIGMA, v) for v in ARGS4]
_np_grad = sp.lambdify(ARGS4, _SIG_GRAD, "numpy")
_IDX_MUT = [i for i, t in enumerate(SIG_TERMS) if sp.simplify(t + 2 * F1**4 * eta**2) == 0]
assert len(SIG_TERMS) == 7 and len(_IDX_MUT) == 1


def sig_scale(e, F, G, H, mut=None):
    """(Sigma, scale) with scale = the sum of the absolute values of Sigma's 7 monomials (numpy arrays or floats)."""
    T = [np.asarray(t, float) * np.ones_like(np.asarray(e, float)) for t in _np_terms(e, F, G, H)]
    if mut == "margin-sigma":
        T[_IDX_MUT[0]] = T[_IDX_MUT[0]] * (1.99 / 2.0)
    S = sum(T)
    sc = sum(np.abs(t) for t in T)
    return S, sc


def sig_scale_mp(e, st):
    T = _mp_terms(mp.mpf(e), *st)
    return mp.fsum(T), mp.fsum(abs(t) for t in T)


def dsig_deta(eq, y):
    """d Sigma / d eta along the member: Sigma_eta + F' Sigma_F + F'' Sigma_F' + F''' Sigma_F'', F''' from the equation."""
    e, F, G, H = y
    g = _np_grad(e, F, G, H)
    f3 = eq.n3_np(e, F, G, H)
    return g[0] + G * g[1] + H * g[2] + f3 * g[3]


def phi2_of(y, c2=2.0):
    e, F, G = y[0], y[1], y[2]
    EE = e * e
    return e * G / F + c2 / ((EE + 1) * (EE + 2))


def samples(res, nsub=16):
    sol = res["sol"]
    t = sol.t
    ss = np.concatenate([np.linspace(t[i], t[i + 1], nsub, endpoint=False) for i in range(len(t) - 1)] + [t[-1:]])
    return ss, sol.sol(ss)


def margin(eq, res, sgn, mut=None, top=4):
    """max Sigma/scale along a flow: on the samples, then each of the `top` largest local maxima refined by the zero of
    d Sigma/d eta (brentq) and by a bounded Brent search of Sigma/scale. Returns (margin, eta of it, [(eta, value) of local maxima])."""
    sol = res["sol"]
    if mut == "margin-grid":  # #374's grid only
        lo, hi = abs(sol.sol(sol.t[0])[0]), abs(sol.sol(res["s_end"])[0])
        grid = [x for x in 1e-6 * 1.02 ** np.arange(0, 2000) if lo < x < hi]
        Y = np.array([cd.flow_state_at_eta(res, sgn * x) for x in grid]).T
        S, sc = sig_scale(*Y, mut=mut)
        r = S / sc
        i = int(np.nanargmax(r))
        return float(r[i]), float(Y[0][i]), [(float(Y[0][i]), float(r[i]))]
    ss, Y = samples(res)
    S, sc = sig_scale(*Y, mut=mut)
    r = np.where(sc > 0, S / np.where(sc > 0, sc, 1.0), -1.0)
    n = len(r)
    loc = [i for i in range(n) if (i == 0 or r[i] >= r[i - 1]) and (i == n - 1 or r[i] >= r[i + 1])]
    loc = sorted(loc, key=lambda i: -r[i])[:top]

    def rr(s):
        y = sol.sol(s)
        a, b = sig_scale(*y, mut=mut)
        return float(a / b) if b > 0 else -1.0

    best = (float(r[loc[0]]), float(Y[0][loc[0]]))
    found = []
    for i in loc:
        a, b = ss[max(i - 1, 0)], ss[min(i + 1, n - 1)]
        cand = [(float(r[i]), ss[i])]
        if b > a:
            da, db = dsig_deta(eq, sol.sol(a)), dsig_deta(eq, sol.sol(b))
            if np.isfinite(da) and np.isfinite(db) and da * db < 0:
                sz = brentq(lambda s: dsig_deta(eq, sol.sol(s)), a, b, xtol=1e-16, rtol=1e-15, maxiter=200)
                cand.append((rr(sz), sz))
            m = minimize_scalar(lambda s: -rr(s), bounds=(a, b), method="bounded", options=dict(xatol=1e-15 * max(1.0, abs(b))))
            cand.append((-float(m.fun), float(m.x)))
        v, s = max(cand)
        found.append((float(sol.sol(s)[0]), v))
        if v > best[0]:
            best = (v, float(sol.sol(s)[0]))
    return best[0], best[1], found


def phi2_zeros(res, mut=None):
    """Zeros of phi2 along a flow: sign changes on the samples, brentq on the dense output (eta of each)."""
    sol = res["sol"]
    ss, Y = samples(res)
    v = phi2_of(Y)
    out = []
    for i in range(len(v) - 1):
        if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i] * v[i + 1] < 0:
            if mut == "phi2-loc":
                j = i if abs(v[i]) < abs(v[i + 1]) else i + 1
                out.append(float(Y[0][j]))
                continue
            sz = brentq(lambda s: phi2_of(sol.sol(s)), ss[i], ss[i + 1], xtol=1e-16, rtol=1e-15, maxiter=200)
            out.append(float(sol.sol(sz)[0]))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Planted truth
# ---------------------------------------------------------------------------------------------------------------
# F = eta^a exp(b eta + c eta^2/2) has s = theta F/F = a + b eta + c eta^2 and tau = (F q + p^2)/F^2 = theta s + 2 s^2, so
# Q = tau^2 + s^3 (2 + (eta^2 + 1) s) = -eta^2 Sigma/F^4 is a polynomial in eta. (a, b, c) solve s(1/2) = -32/45 (Z2's s at eta = 1/2),
# tau(1/2) = +256/405 (the top of the lens) and Q'(1/2) = 0: three linear equations, so Q has an exact double zero at eta = 1/2.
PL_A, PL_B, PL_C = sp.Rational(-5536, 10125), sp.Rational(1024, 10125), sp.Rational(-8704, 10125)
PL_EZ = sp.Rational(1, 2)


def planted_F(cc_=PL_C):
    return eta**PL_A * sp.exp(PL_B * eta + cc_ * eta**2 / 2)


def planted_flow(Fe, e0=0.05, e1=1.2):
    eq = cd.Eq(F2 - sp.diff(Fe, eta, 2), "planted")
    y0 = [e0] + [float(sp.N(sp.diff(Fe, eta, k).subs(eta, e0), 30)) for k in range(3)]
    res = cd.flow(eq, y0, direction=1.0, eta_max=e1)
    return eq, res


def c_planted_tangent():
    s = PL_A + PL_B * eta + PL_C * eta**2
    tau = eta * sp.diff(s, eta) + 2 * s**2
    Q = sp.expand(tau**2 + s**3 * (2 + (eta**2 + 1) * s))
    exact = [sp.simplify(Q.subs(eta, PL_EZ)), sp.simplify(sp.diff(Q, eta).subs(eta, PL_EZ)), sp.N(sp.diff(Q, eta, 2).subs(eta, PL_EZ), 20)]
    Fe = planted_F()
    sig_e = cd.SIGMA.subs({F0: Fe, F1: sp.diff(Fe, eta), F2: sp.diff(Fe, eta, 2)})
    sig_ok = abs(sp.N((sig_e + Fe**4 * Q / eta**2).subs(eta, sp.Rational(3, 10)), 30)) < 1e-25
    eq, res = planted_flow(Fe)
    m, em, _ = margin(eq, res, 1, mut=MUT)
    ok1 = exact[0] == 0 and exact[1] == 0 and exact[2] > 0 and sig_ok and m >= -1e-12 and abs(em - 0.5) <= 1e-8
    # near misses c (1 +- 1e-4): Q(1/2) of either sign; the exact maximum of Sigma/scale near 1/2 at 50 digits
    sq = s.subs(eta, PL_EZ)
    ok2, txt = True, []
    for sgn_c in (1, -1):
        cn = PL_C * (1 + sgn_c * sp.Rational(1, 10000))
        Fn = planted_F(cn)
        sn = PL_A + PL_B * eta + cn * eta**2
        qn_half = float(sp.N(((eta * sp.diff(sn, eta) + 2 * sn**2) ** 2 + sn**3 * (2 + (eta**2 + 1) * sn)).subs(eta, PL_EZ), 30))
        with mp.workdps(50):
            jets = [sp.lambdify(eta, sp.diff(Fn, eta, k), "mpmath") for k in range(3)]

            def rmp(x):
                T = _mp_terms(x, jets[0](x), jets[1](x), jets[2](x))
                return mp.fsum(T) / mp.fsum(abs(t) for t in T)
            xs = mp.findroot(lambda x: mp.diff(rmp, x), mp.mpf("0.5"))
            exact_max = float(rmp(xs))
        eqn, resn = planted_flow(Fn)
        mn, emn, _ = margin(eqn, resn, 1, mut=MUT)
        ok2 &= abs(mn) > 1e-12 and np.sign(mn) == np.sign(exact_max) and abs(mn - exact_max) <= 1e-3 * abs(exact_max)
        txt.append(f"c(1 {'+' if sgn_c > 0 else '-'} 1e-4): Q(1/2) = {qn_half:.3e}, margin {mn:.6e} at {emn:.10g}, exact {exact_max:.9e} at "
                   f"{mp.nstr(xs, 12)}")
    check("planted_tangent", ok1 and ok2,
          f"Q(1/2) = {exact[0]}, Q'(1/2) = {exact[1]}, Q''(1/2) = {exact[2]} (s(1/2) = {sq}); Sigma = -F^4 Q/eta^2: {sig_ok}; "
          f"margin {m:.3e} at eta {em:.15g} (|eta - 1/2| = {abs(em - 0.5):.1e}); near misses " + "; ".join(txt))


def c_planted_phi2():
    Fe = sp.Rational(1, 2) - eta + eta**3 / 5
    phi = eta * sp.diff(Fe, eta) / Fe + 2 / ((eta**2 + 1) * (eta**2 + 2))
    num = sp.Poly(sp.numer(sp.together(phi)), eta)
    roots = sorted(float(sp.N(r_, 30)) for r_ in num.real_roots() if 0 < sp.N(r_, 30) < 0.45)
    eq, res = planted_flow(Fe, e0=1e-3, e1=0.45)
    found = phi2_zeros(res, mut=MUT)
    err = max([abs(a - b) for a, b in zip(found, roots)] + [0.0]) if len(found) == len(roots) else float("inf")
    check("planted_phi2", len(roots) >= 1 and err <= 1e-10,
          f"F = 1/2 - eta + eta^3/5: exact zeros of phi2 in (0, 0.45) {roots}, found {found}, worst {err:.1e}")


# ---------------------------------------------------------------------------------------------------------------
# The members: classes, route A, route C
# ---------------------------------------------------------------------------------------------------------------
def side_class(f, g, sgn):
    """P: F F' eta > 0 near 0 on this side; B: < 0 with |F(0)| > 1; A: < 0 with |F(0)| < 1."""
    gn = g * np.sign(f) * sgn
    return "P" if gn > 0 else ("B" if abs(f) > 1 else "A")


CTL = [(2.0, 1.0, 1), (2.0, -1.0, 1), (3.0, -100.0, 1), (0.6, 3.0, 1), (-2.0, 0.1, -1), (1.5, -1.0, -1),
       (0.5, -1.0, 1), (0.1, 10.0, -1), (0.9, -0.3, 1), (-0.5, 1.0, 1), (0.6, -3.0, 1), (0.25, -100.0, 1)]
CTL_C = [(0.5, -1.0, 1), (0.1, 10.0, -1), (0.9, -0.3, 1), (-0.5, 1.0, 1)]


def side_A(f, g, sgn, mut=None):
    t0 = time.time()
    rec = cd.side_A(f, g, sgn)
    res = rec.pop("_res")
    eq = cd.conical_eq()
    cls = side_class(f, g, sgn)
    out = dict(f=f, g=g, sgn=sgn, cls=cls, end=rec["end"], end_kind=rec["end_kind"], eta_end=rec["eta_end"], drift=rec["drift"])
    if res is None:
        out.update(margin=None, sec=time.time() - t0)
        return out
    m, em, locs = margin(eq, res, sgn, mut=mut)
    zs = phi2_zeros(res)
    zinfo = []
    for z in zs:
        y = cd.flow_state_at_eta(res, z)
        S, sc = sig_scale(*y, mut=mut)
        zinfo.append((z, float(S / sc)))
    ss, Y = samples(res)
    e, F, G, H = Y
    sel = (np.abs(H) <= 1e6) & (np.sign(F) == np.sign(f)) & (np.abs(e) >= 1e-4)  # ell1 = O(eta^3) is below the state error near 0
    qn = (e * e * H + e * G) * np.sign(f)
    pp = e * G
    l1 = (e * e + 2) * pp**2 + 2 * F * (e * e * H + e * G) - 2 * pp * F
    out.update(margin=m, eta_margin=em, local_max=locs, phi2_zeros=zinfo, nsamp=int(len(ss)), nsel=int(sel.sum()),
               q_max=float(np.max(qn[sel])) if sel.any() else None, l1_pos=int(np.sum(l1[sel] > 0)), l1_neg=int(np.sum(l1[sel] < 0)),
               sec=time.time() - t0)
    return out


def side_C(f, g, sgn, mut=None):
    """Route C: the crate's states on the 1.05 grid, phi2 sign changes bisected with crate walks to 1e-13, Sigma at 40 digits there."""
    t0 = time.time()
    ch = cd.Chain(f, g, sgn, ratio=1.05)
    c2 = mp.mpf(2) * (1 + mp.mpf("1e-6")) if mut == "crate-phi2" else mp.mpf(2)

    def ph(x, st):
        x = mp.mpf(x)
        EE = x * x
        return x * st[1] / st[0] + c2 / ((EE + 1) * (EE + 2))
    v = [ph(x, st) for x, st in zip(ch.xs[1:], ch.sts[1:])]
    zs = []
    for i in range(len(v) - 1):
        if v[i] * v[i + 1] < 0:
            lo, hi, flo = ch.xs[i + 1], ch.xs[i + 2], v[i]
            for _ in range(80):
                m = 0.5 * (lo + hi)
                fm = ph(m, ch.state_at(m))
                if flo * fm <= 0:
                    hi = m
                else:
                    lo, flo = m, fm
                if abs(hi - lo) <= 1e-13 * abs(lo):
                    break
            z = 0.5 * (lo + hi)
            S, sc = sig_scale_mp(z, ch.state_at(z))
            zs.append((float(z), float(S / sc)))
    e = ch.end
    return dict(f=f, g=g, sgn=sgn, cls=side_class(f, g, sgn), end=e["kind"], xend=cd.eta_F_C(e), nstate=len(ch.xs), phi2_zeros=zs,
                sec=time.time() - t0)


def run(which, out, fn):
    done = set()
    if os.path.exists(out):
        with open(out) as fh:
            for ln in fh:
                r = json.loads(ln)
                done.add((r["f"], r["g"], r["sgn"]))
    if which in ("plus", "minus"):
        todo = [(f, g, 1 if which == "plus" else -1) for f, g in cd.MEMBERS]
    else:
        todo = [(f, g, sg) for f, g in cd.MEMBERS for sg in (1, -1) if side_class(f, g, sg) == "A"]
    if "part" in OPTS:  # --part=k/n: every n-th side from the k-th
        k_, n_ = map(int, OPTS["part"].split("/"))
        todo = todo[k_::n_]
    for f, g, sg in todo:
        if (f, g, sg) in done:
            continue
        r = fn(f, g, sg)
        with open(out, "a") as fh:
            fh.write(json.dumps(r, default=cd._jd) + "\n")
        print(f"side ({f}, {g}, {sg}) {r['cls']}: {r.get('end')} {r.get('eta_end', r.get('xend'))}, margin {r.get('margin')}, "
              f"phi2 zeros {r['phi2_zeros']}, {r['sec']:.1f} s", flush=True)


def load(paths):
    recs = {}
    for pth in paths:
        with open(pth) as fh:
            for ln in fh:
                r = json.loads(ln)
                recs[(r["f"], r["g"], r["sgn"])] = r
    return recs


def c_members_A(recs):
    bad = []
    n = dict(P=0, A=0, B=0)
    for k, r in recs.items():
        cls = r["cls"]
        n[cls] += 1
        if r["margin"] is None:
            bad.append((k, "no flow"))
            continue
        if r["margin"] > 1e-12:
            bad.append((k, f"margin {r['margin']:.2e} > 1e-12"))
        zs = r["phi2_zeros"]
        if cls == "A":
            if len(zs) > 1:
                bad.append((k, f"{len(zs)} phi2 zeros"))
            for z, v in zs:
                if v < -1e-12:
                    bad.append((k, f"Sigma/scale {v:.2e} at the phi2 zero {z}"))
            if r["margin"] >= -1e-10 and not any(abs(r["eta_margin"] - z) <= 1e-8 * max(1.0, abs(z)) for z, _ in zs):
                bad.append((k, f"margin place {r['eta_margin']} not at a phi2 zero {zs}"))
        else:
            if r["margin"] >= -1e-9:
                bad.append((k, f"class {cls} margin {r['margin']:.2e} >= -1e-9"))
        if cls in ("A", "B") and r["nsel"]:
            if r["q_max"] >= 0:
                bad.append((k, f"q sign(f) reaches {r['q_max']:.2e}"))
            if (cls == "A" and r["l1_neg"]) or (cls == "B" and r["l1_pos"]):
                bad.append((k, f"ell1 of the wrong sign on {r['l1_neg'] if cls == 'A' else r['l1_pos']} samples"))
    worst = max(r["margin"] for r in recs.values() if r["margin"] is not None)
    za = [r for r in recs.values() if r["cls"] == "A"]
    nz = sum(len(r["phi2_zeros"]) for r in za)
    check("members_A", not bad and len(recs) in (376, len(CTL)),
          f"{len(recs)} sides (P {n['P']}, A {n['A']}, B {n['B']}); largest margin {worst:.2e}; class A: {nz} phi2 zeros on {len(za)} sides; "
          f"failures {len(bad)}: {bad[:6]}")


def c_routes_z2(recA, recC):
    bad = []
    worst_d, worst_s = 0.0, 0.0
    for k, c in recC.items():
        a = recA.get(k)
        if a is None:
            bad.append((k, "no route A record"))
            continue
        za, zc = [z for z, _ in a["phi2_zeros"]], [z for z, _ in c["phi2_zeros"]]
        if len(za) != len(zc):
            bad.append((k, f"{len(za)} zeros on A, {len(zc)} on C"))
            continue
        for x, y in zip(za, zc):
            d = abs(x - y)
            worst_d = max(worst_d, d)
            if d > 1e-8 * max(1.0, abs(x)):
                bad.append((k, f"A {x!r} C {y!r}"))
        for _, v in c["phi2_zeros"]:
            worst_s = max(worst_s, abs(v))
            if abs(v) > 1e-12:
                bad.append((k, f"|Sigma|/scale {v:.2e} on C"))
    nz = sum(len(c["phi2_zeros"]) for c in recC.values())
    check("routes_z2", not bad and len(recC) > 0,
          f"{len(recC)} class A sides, {nz} zeros on route C; worst |eta_A - eta_C| {worst_d:.2e}, worst |Sigma|/scale on C {worst_s:.2e}; "
          f"failures {len(bad)}: {bad[:6]}")


def summary(recA, recC):
    print("\n== Margin max Sigma/scale per side (route A), and the phi2 zeros (routes A and C) ==")
    print("f g sgn class end end_kind eta_end margin eta_margin phi2_zero_A Sigma/scale_A phi2_zero_C Sigma/scale_C")
    for k in sorted(recA, key=lambda k: (k[2], k[0], k[1])):
        r = recA[k]
        c = recC.get(k)
        za = r["phi2_zeros"][0] if r["cls"] == "A" and r["phi2_zeros"] else (None, None)
        zc = c["phi2_zeros"][0] if c and c["phi2_zeros"] else (None, None)
        fmt = lambda x, s: "-" if x is None else format(x, s)
        print(f"{r['f']} {r['g']} {r['sgn']} {r['cls']} {r['end']} {r['end_kind']} {fmt(r['eta_end'], '.10g')} {fmt(r['margin'], '.3e')} "
              f"{fmt(r['eta_margin'], '.6g')} {fmt(za[0], '.13g')} {fmt(za[1], '.1e')} {fmt(zc[0], '.13g')} {fmt(zc[1], '.1e')}")
    print("\n== By class and end ==")
    groups = {}
    for r in recA.values():
        groups.setdefault((r["cls"], r["end_kind"] or r["end"]), []).append(r["margin"])
    print("class end sides min median max")
    for (cl, en), v in sorted(groups.items()):
        v = np.array(v)
        print(f"{cl} {en} {len(v)} {v.min():.3e} {np.median(v):.3e} {v.max():.3e}")
    za = [r["phi2_zeros"][0][0] for r in recA.values() if r["cls"] == "A" and r["phi2_zeros"]]
    ends = [abs(r["eta_end"]) for r in recA.values() if r["cls"] == "A" and r["phi2_zeros"]]
    if za:
        rel = [abs(z) / e for z, e in zip(za, ends)]
        print(f"class A: |eta_z| from {min(abs(np.array(za))):.4g} to {max(abs(np.array(za))):.4g}; |eta_z|/|eta_end| from {min(rel):.4f} to {max(rel):.4f}")
    nomarg = [r for r in recA.values() if r["cls"] == "A" and not r["phi2_zeros"]]
    print(f"class A sides without a phi2 zero: {len(nomarg)} {[(r['f'], r['g'], r['sgn'], r['end_kind'] or r['end'], r['margin']) for r in nomarg]}")
    away = []
    for r in recA.values():
        if r["cls"] == "A" and r["phi2_zeros"]:
            z = r["phi2_zeros"][0][0]
            o = [v for x, v in r["local_max"] if abs(x - z) > 1e-6 * max(1.0, abs(z))]
            away.append(max(o) if o else None)
    away = [a for a in away if a is not None]
    if away:
        print(f"class A, largest other local maximum of Sigma/scale among the refined ones: from {min(away):.3e} to {max(away):.3e}")


_NPOLY = sp.Poly(cd.NCON, F2)
_np_ncoef = sp.lambdify((eta, F0, F1), [_NPOLY.coeff_monomial(F2**k) for k in (3, 2, 1, 0)], "numpy")
_np_sig_bad_terms = sp.lambdify(ARGS4, list(sp.Add.make_args(cd.SIGMA_BAD)), "numpy")


def c_sample_n0(n=200000):
    """Theorem 1 tested without its proof: Sigma/scale at every real root F'' of N = 0 over random real (eta, F, F')."""
    rng = np.random.default_rng(422)
    sgn = lambda: rng.choice([-1.0, 1.0], n)
    e = sgn() * 10 ** rng.uniform(-3, 2, n)
    F = sgn() * 10 ** rng.uniform(-3, 2, n)
    G = sgn() * 10 ** rng.uniform(-3, 3, n)
    C = np.array([np.asarray(c, float) * np.ones(n) for c in _np_ncoef(e, F, G)]).T
    ee, FF, GG, HH = [], [], [], []
    for i in range(n):
        for r in np.roots(C[i]):
            if abs(r.imag) <= 1e-9 * max(abs(r), 1e-300):
                ee.append(e[i]); FF.append(F[i]); GG.append(G[i]); HH.append(r.real)
    ee, FF, GG, HH = map(np.array, (ee, FF, GG, HH))
    nres = np.array([cd.n_rel(cd.conical_eq().f, (a, b, c, d)) for a, b, c, d in zip(ee, FF, GG, HH)])
    ok_n = nres <= 1e-10
    if MUT == "samp-sig":
        T = [np.asarray(t, float) * np.ones(len(ee)) for t in _np_sig_bad_terms(ee, FF, GG, HH)]
        S, sc = sum(T), sum(np.abs(t) for t in T)
    else:
        S, sc = sig_scale(ee, FF, GG, HH)
    r = (S / sc)[ok_n]
    near = int(np.sum(r > -1e-3))
    i = int(np.argmax(r))
    check("sample_n0", r.max() <= 1e-9 and near >= 100,
          f"{n} random (eta, F, F'), {len(ee)} real roots F'', {int(ok_n.sum())} with |N|/scale <= 1e-10; max Sigma/scale {r.max():.2e} at "
          f"(eta, F, F', F'') = ({ee[ok_n][i]:.4g}, {FF[ok_n][i]:.4g}, {GG[ok_n][i]:.4g}, {HH[ok_n][i]:.4g}); {near} roots with Sigma/scale > -1e-3")


SYM_CHECKS = [("ident", c_ident), ("ineq", c_ineq), ("zeros", c_zeros), ("lead0", c_lead0),
              ("planted_tangent", c_planted_tangent), ("planted_phi2", c_planted_phi2),
              ("sample_n0", c_sample_n0)]


def main():
    if MUT is not None and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT}")
    if MUT:
        print(f"== control --mutate={MUT}: {MUTATIONS[MUT][1]} (target {MUTATIONS[MUT][0]}) ==", flush=True)
    only = OPTS["only"].split(",") if "only" in OPTS else None
    for name, fn in SYM_CHECKS:
        if only and name not in only:
            continue
        t0 = time.time()
        fn()
        print(f"   ({name}: {time.time() - t0:.1f} s)", flush=True)
    if only and not {"members_A", "routes_z2"} & set(only):
        failed = [n for n, ok in RESULTS if not ok]
        print(f"\n{len(RESULTS) - len(failed)} of {len(RESULTS)} checks pass" + (f"; FAILED: {failed}" if failed else ""))
        return failed
    live = MUT is not None or "records" not in OPTS
    if not live:
        recA = load(OPTS["records"].split(","))
        recC = load(OPTS["crecords"].split(",")) if "crecords" in OPTS else {}
    else:
        print(f"   (member checks on the control subset of {len(CTL)} sides, route C on {len(CTL_C)}, computed now)", flush=True)
        recA = {(f, g, s): side_A(f, g, s, mut=MUT) for f, g, s in CTL}
        recC = {(f, g, s): side_C(f, g, s, mut=MUT) for f, g, s in CTL_C}
    c_members_A(recA)
    c_routes_z2(recA, recC)
    if not live:
        summary(recA, recC)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} of {len(RESULTS)} checks pass" + (f"; FAILED: {failed}" if failed else ""))
    return failed


if __name__ == "__main__":
    if "run-a" in OPTS:
        run(OPTS["run-a"], OPTS["out"], side_A)
        sys.exit(0)
    if "run-c" in OPTS:
        run("A", OPTS["out"], side_C)
        sys.exit(0)
    sys.exit(1 if main() else 0)
