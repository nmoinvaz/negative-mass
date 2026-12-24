#!/usr/bin/env python3
"""H1 of #230: what fixes the expanding throat's late amplitude A (#280). Uses throat_scaling.py, expansion.py and dn.py unchanged.
The design (planted cases, bars, mutations) is section 0 of h1_amplitude.md, saved before the first run of this script.

    python3 h1_amplitude.py derive                                  S1-S5: the symbolic steps of the derivation (sympy, mpmath)
    python3 h1_amplitude.py plant                                   PL0-PL3: planted controls (wedge solver, end-value reader, column reader)
    python3 h1_amplitude.py analyze --i213=DIR --i230=DIR           the stored runs of #230 read with A from the derivation (exit 1 if a gated check fails)
    python3 h1_amplitude.py all --i213=DIR --i230=DIR               derive, plant and analyze
    add --mutate=NAME to any command; --cache=PATH (development only) keeps the summarised suite between runs

Conventions of dn.py: ds^2 = -2 e^{-f} dx+ dx- + r^2 dOmega_n^2, n = D - 2, R_ab = -d_a phi d_b phi (ghost). Units a = 1.
"""
import contextlib
import io
import math
import os
import pickle
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dn                      # noqa: E402
import expansion as ex         # noqa: E402
import throat_scaling as ts    # noqa: E402

PI = math.pi
MUT = None


def mut(name):
    return MUT == name


CRIT = dict(
    s3=dict(n_xi=41, tol=1e-15, m_max=8),
    s4=dict(n_int=range(2, 11), D_table=range(4, 11)),
    s5=dict(tol=1e-12, n_pts=200),
    pl0=dict(M=10.0, h=0.5, phi_e=1.3, T=(250.0, 1000.0, 4000.0), xi=0.9, tol=5e-3),
    pl1=dict(M=10.0, h=0.5, phi_e=1.3, T=(250.0, 1000.0, 4000.0), xi=0.8, B=3.0, L=25.0, ratio=0.35, abs_end=0.05, shift=1.05),
    pl2=dict(ns=(2, 3, 4), bs=(0.0, 0.2, -0.03), Xs=(60.0, 200.0), h=0.02, tol=1e-6),
    pl3=dict(n=3, xmax=60.0, xmin=20.0, tol=1e-6, pert=1.02, pert_min=3e-3),
    E1=1e-5, E2_x=(5.0, 10.0), E2_ratio4=0.8, E2_ratio2=0.9, E2_minX=60.0,
    sp=dict(xmin=20.0, r_rel=1e-3, phi_abs=1e-2, A_rel=3e-3), SS1=0.9,
    jt=1e-3, fam=1e-3, AF_c=0.2, AF_rt=0.8,
)

results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the derivation's output (mutable)
# --------------------------------------------------------------------------------------------------------------------
def phi_inf_closed(n):
    """The static wormhole's end value of the field, from Q^2 = n(n-1) and int_1^inf dr/(r^n sqrt(1 - r^{-2(n-1)})) = pi/(2(n-1))."""
    if mut("n_minus_1"):
        return PI / 2 * math.sqrt((n - 1.0) / n)
    return PI / 2 * math.sqrt(n / (n - 1.0))


def A_of_end(phi_end):
    """The amplitude of the late state from the edge value of the field (the wedge's circle average of a step): A = (2/pi) phi_end."""
    return phi_end * (1.0 if mut("no_2pi") else 2.0 / PI)


def A_form(n, b=0.0):
    return A_of_end(phi_inf_closed(n) + (0.0 if mut("b_off") else b))


def k_of_A(n, A):
    den = n * A * A - n - 1.0
    return 2.0 / den if den > 0 else float("inf")


def c_of_A(n, A):
    return n * n * A * A / 2.0


# --------------------------------------------------------------------------------------------------------------------
# derive: S1 - S5
# --------------------------------------------------------------------------------------------------------------------
def chk_S1_S2():
    import sympy as sp
    u, v = sp.symbols("u v", positive=True)
    A = sp.symbols("A", positive=True)
    S = u + v
    coef = (1 if mut("epd_coef") else sp.Rational(1, 2))          # S1 claims phi_uv + coef (phi_u + phi_v)/S = 0 with coef = 1/2
    bad1 = []
    x, y = sp.symbols("x y", positive=True)
    ph = sp.Function("ph")(x, y)
    for nn in range(2, 7):
        n = sp.Integer(nn)
        w = sp.Function("w", positive=True)(x, y)
        r = w ** (1 / n)
        e3 = sp.diff(ph, x, y) + n * (sp.diff(r, x) * sp.diff(ph, y) + sp.diff(r, y) * sp.diff(ph, x)) / (2 * r)         # (E3) with r_+ = d_x r ...
        cons = sp.diff(r ** n * sp.diff(ph, y), x) + sp.diff(r ** n * sp.diff(ph, x), y)                                  # d_+(r^n phi_-) + d_-(r^n phi_+)
        form = sp.diff(ph, x, y) + (sp.diff(w, x) * sp.diff(ph, y) + sp.diff(w, y) * sp.diff(ph, x)) / (2 * w)            # in w = r^n
        ok = sp.simplify(cons - 2 * w * e3) == 0 and sp.simplify(e3 - form) == 0
        # with w = x + y: the wedge equation with the claimed coefficient
        wedge = sp.diff(ph, x, y) + coef * (sp.diff(ph, x) + sp.diff(ph, y)) / (x + y)
        ok = ok and sp.simplify(form.subs(w, x + y).doit() - wedge) == 0
        if not ok:
            bad1.append(nn)
    check("S1", "(E3) is the conservation law d_+(r^n phi_-) + d_-(r^n phi_+) = 0, and with r^n = u + v it is phi_uv + (phi_u + phi_v)/(2(u+v)) = 0",
          not bad1, f"n = 2..6; failing n: {bad1}")
    phi = A * sp.asin((u - v) / S)
    res = sp.simplify(sp.diff(phi, u, v) + coef * (sp.diff(phi, u) + sp.diff(phi, v)) / S)
    F = 2 * A * sp.sqrt(u * v)
    r1 = sp.simplify(sp.diff(F, u) - S * sp.diff(phi, u))
    r2 = sp.simplify(sp.diff(F, v) + S * sp.diff(phi, v))
    check("S2", "phi = A arcsin((u-v)/(u+v)) solves the wedge equation for A free, and its flux potential is F = 2A sqrt(uv) (F_u = S phi_u, F_v = -S phi_v)",
          res == 0 and r1 == 0 and r2 == 0, f"residuals {res}, {r1}, {r2}")


def chk_S3():
    import mpmath as mp
    import sympy as sp
    c = CRIT["s3"]
    mp.mp.dps = 30
    worst = mp.mpf(0)
    for i in range(c["n_xi"]):
        xi = mp.mpf(-1) + mp.mpf(2) * (i + mp.mpf(1) / 2) / c["n_xi"]
        a0 = mp.findroot(lambda a: xi + mp.cos(a), mp.acos(-xi))                       # where X + T cos(alpha) changes sign
        avg = (mp.quad(lambda a: 1, [-a0, a0]) - mp.quad(lambda a: 1, [a0, 2 * mp.pi - a0])) / (2 * mp.pi)      # <sign(xi + cos alpha)>
        want = (1 if mut("wedge_sign") else 2) / mp.pi * mp.asin(xi)
        worst = max(worst, abs(avg - want))
    T, X = sp.symbols("T X", positive=True)
    bad = []
    for m in range(c["m_max"] + 1):
        f = sum(sp.binomial(m, j) * X ** (m - j) * T ** j * (sp.binomial(j, j // 2) / sp.Integer(2) ** j if j % 2 == 0 else 0) for j in range(m + 1))
        if sp.simplify(sp.diff(f, X, 2) - sp.diff(f, T, 2) - sp.diff(f, T) / T) != 0:
            bad.append(m)
    # the same average of s^m by quadrature, to tie the closed-form moments to the circle average itself
    mp.mp.dps = 20
    qerr = max(abs(mp.quad(lambda a: (mp.mpf("0.3") + mp.mpf("1.7") * mp.cos(a)) ** m, [0, 2 * mp.pi]) / (2 * mp.pi)
                   - sum(mp.binomial(m, j) * mp.mpf("0.3") ** (m - j) * mp.mpf("1.7") ** j * (mp.binomial(j, j // 2) / mp.mpf(2) ** j if j % 2 == 0 else 0) for j in range(m + 1)))
               for m in range(c["m_max"] + 1))
    check("S3", "the circle average <F(X + T cos a)> solves phi_XX = phi_TT + phi_T/T (F = s^m, m = 0..8), and <sign(X + T cos a)> = (2/pi) arcsin(X/T) in the wedge",
          worst <= c["tol"] and not bad and qerr < 1e-15, f"sign average: worst {float(worst):.1e} on {c['n_xi']} values (tol {c['tol']:g}); moments failing m: {bad}; moment quadrature {float(qerr):.1e}")


def chk_S4():
    import sympy as sp
    r, n, Q = sp.symbols("r n Q", positive=True)
    # static field equations, a = 1: constraint r'' + (S/n) r = 0 with S = -phi'^2 (ghost), phi' = Q/r^n; first integral r'^2 = 1 - r^{-2(n-1)}
    rpp = sp.diff(sp.sqrt(1 - r ** (-2 * (n - 1))) ** 2, r) / 2           # r'' = d(r'^2/2)/dr
    Q2 = sp.simplify(sp.solve(sp.Eq(rpp, Q ** 2 / n * r ** (1 - 2 * n)), Q ** 2)[0])
    ok_q = sp.simplify(Q2 - n * (n - 1)) == 0
    bad_int, bad_val, rows = [], [], []
    # substitution w = r^{-(n-1)}: r = w^{-1/(n-1)}; the integrand r^{-n}/sqrt(1 - w^2) dr becomes dw/((n-1) sqrt(1-w^2))
    w = sp.symbols("w", positive=True)
    def transformed(nn):
        rw = w ** (-sp.Rational(1, nn - 1))
        return sp.simplify(rw ** (-nn) / sp.sqrt(1 - w ** 2) * (-sp.diff(rw, w)) - 1 / ((nn - 1) * sp.sqrt(1 - w ** 2)))
    I1 = sp.integrate(1 / sp.sqrt(1 - w ** 2), (w, 0, 1))
    ok_sub = all(transformed(nn) == 0 for nn in CRIT["s4"]["n_int"]) and sp.simplify(I1 - sp.pi / 2) == 0
    import mpmath as mp
    for nn in CRIT["s4"]["n_int"]:
        pinf = sp.sqrt(nn * (nn - 1)) * sp.pi / (2 * (nn - 1))
        if abs(float(pinf) - phi_inf_closed(nn)) > 1e-12:
            bad_val.append(nn)
        qq = mp.quad(lambda t: 1 / (t ** nn * mp.sqrt(1 - t ** (-2 * (nn - 1)))), [1, 2, 10, mp.inf])
        if abs(float(mp.sqrt(nn * (nn - 1)) * qq) - phi_inf_closed(nn)) > 1e-6:
            bad_int.append(nn)
    for D in CRIT["s4"]["D_table"]:
        nn = sp.Integer(D - 2)
        pinf = sp.pi / 2 * sp.sqrt(nn / (nn - 1)) if not mut("n_minus_1") else sp.pi / 2 * sp.sqrt((nn - 1) / nn)
        A = (1 if mut("no_2pi") else 2 / sp.pi) * pinf
        k = sp.simplify(2 / (nn * A ** 2 - nn - 1))
        c = sp.simplify(nn ** 2 * A ** 2 / 2)
        rows.append((D, int(nn), k, c, sp.simplify(k - 2 * (nn - 1)) == 0 and sp.simplify(c - nn ** 3 / (2 * (nn - 1))) == 0))
    for D, nn, k, c, ok in rows:
        print(f"    S4 D = {D} n = {nn}: k = {k}, c = {c}, equals 2(n-1) and n^3/(2(n-1)): {ok}")
    print("    S4 (report) the step b below which nA^2 <= n + 1, so that no expanding late state exists: b_c = (pi/2)(sqrt((n+1)/n) - sqrt(n/(n-1)))")
    for D in (4, 5, 6):
        nn = D - 2
        print(f"    S4 D = {D}: b_c = {PI / 2 * (math.sqrt((nn + 1.0) / nn) - math.sqrt(nn / (nn - 1.0))):+.4f}")
    check("S4", "Q^2 = n(n-1) from the constraint, phi_inf = Q int dr/(r^n r') = (pi/2) sqrt(n/(n-1)) (n = 2..10), and A = (2/pi) phi_inf gives k = 2(n-1), c = n^3/(2(n-1)) exactly (D = 4..10)",
          ok_q and ok_sub and not bad_int and not bad_val and all(x[4] for x in rows), f"Q^2 ok {ok_q}; substitution ok {ok_sub}; quadrature failing n {bad_int}; closed form failing n {bad_val}; table ok {all(x[4] for x in rows)}")


def chk_S5():
    import mpmath as mp
    mp.mp.dps = 40
    cc = mp.mpf(1) / 2 if mut("epd_coef") else mp.mpf(1) / 4            # phi = S^{-1/2} chi, chi_uv + chi/(4 S^2) = 0
    P = (mp.mpf("7.3"), mp.mpf("4.1"))

    def K(ub, vb):
        z = (2 * P[0] * P[1] + 2 * ub * vb + (P[0] - P[1]) * (ub - vb)) / ((P[0] + P[1]) * (ub + vb))
        return mp.legenp(-mp.mpf(1) / 2, 0, z, type=3)
    rng = np.random.default_rng(5)
    worst = mp.mpf(0)
    for _ in range(12):
        ub, vb = mp.mpf(float(rng.uniform(0.5, 7.0))), mp.mpf(float(rng.uniform(0.5, 4.0)))
        res = mp.diff(K, (ub, vb), (1, 1)) + K(ub, vb) * cc / (ub + vb) ** 2
        worst = max(worst, abs(res))
    on_char = max(abs(K(P[0], mp.mpf(v)) - 1) for v in (0.3, 1.0, 3.0)) + max(abs(K(mp.mpf(u), P[1]) - 1) for u in (0.3, 1.0, 3.0))
    # the kernel for phi: (S_Q/S_P)^{1/2} K, in (0, 1] and decreasing as Q moves away along u = v
    vals = []
    for j in range(CRIT["s5"]["n_pts"]):
        t = mp.mpf(j) / CRIT["s5"]["n_pts"]
        ub, vb = P[0] * t + mp.mpf("0.01"), P[1] * t + mp.mpf("0.01")
        vals.append(mp.sqrt((ub + vb) / (P[0] + P[1])) * K(ub, vb))
    mono = all(vals[i + 1] >= vals[i] - 1e-30 for i in range(len(vals) - 1))        # grows toward P along the diagonal path to P
    inr = all(0 < x <= 1 + 1e-30 for x in vals)
    check("S5", "the kernel K = P_{-1/2}(z) of chi = S^{1/2} phi solves chi_uv + chi/(4S^2) = 0 in the source point and equals 1 on the characteristics through P; the kernel (S_Q/S_P)^{1/2} K of phi is in (0, 1]",
          worst < CRIT["s5"]["tol"] and on_char < 1e-30, f"(report) in (0,1]: {inr}, monotone along the path to P: {mono}; pde residual {float(worst):.1e} (tol {CRIT['s5']['tol']:g}); on the characteristics {float(on_char):.1e}")


def chk_S6():
    """The representation formula of Riemann's method for chi = S^{1/2} phi (chi_uv + chi/(4S^2) = 0), on the exact solution phi = A arcsin xi:
    chi(P) = K(P;Q0) chi(Q0) + int K d_u' chi(u', M) du' + int K d_v' chi(M, v') dv', Q0 = (M, M), K = P_{-1/2}(z)."""
    import mpmath as mp
    mp.mp.dps = 25
    nu = mp.mpf(0) if mut("kernel_nu") else -mp.mpf(1) / 2
    M = mp.mpf(10)
    A = mp.mpf("1.3") * 2 / mp.pi
    P = (mp.mpf("37.0"), mp.mpf("23.0"))
    chi = lambda u, v: mp.sqrt(u + v) * A * mp.asin((u - v) / (u + v))

    def K(ub, vb):
        z = (2 * P[0] * P[1] + 2 * ub * vb + (P[0] - P[1]) * (ub - vb)) / ((P[0] + P[1]) * (ub + vb))
        return mp.legenp(nu, 0, z, type=3)
    worst = mp.mpf(0)
    for P in ((mp.mpf("37.0"), mp.mpf("23.0")), (mp.mpf("18.0"), mp.mpf("41.0")), (mp.mpf("60.0"), mp.mpf("60.0"))):
        I1 = mp.quad(lambda ub: K(ub, M) * mp.diff(lambda x: chi(x, M), ub), [M, P[0]])
        I2 = mp.quad(lambda vb: K(M, vb) * mp.diff(lambda y: chi(M, y), vb), [M, P[1]])
        rep = K(M, M) * chi(M, M) + I1 + I2
        worst = max(worst, abs(rep - chi(P[0], P[1])))
    check("S6", "Riemann's representation chi(P) = K chi(Q0) + int K d_u chi du + int K d_v chi dv reproduces the exact solution chi = S^{1/2} A arcsin xi from its edge data (corner M = 10, three points P)",
          worst < 1e-15, f"worst |representation - chi(P)| {float(worst):.2e} (tol 1e-15)")


def chk_S7():
    """The wedge operator minus the exact (E3) in (u, v), when r^n = u + v + Delta (w = S + Delta), is [phi_u (Delta - S Delta_v) + phi_v (Delta - S Delta_u)]/(2 S w):
    a solution of the exact equation satisfies the wedge equation up to this source."""
    import sympy as sp
    u, v = sp.symbols("u v", positive=True)
    ph = sp.Function("ph")(u, v)
    De = sp.Function("De")(u, v)
    S = u + v
    w = S + De
    coef = 1 if mut("epd_coef") else sp.Rational(1, 2)
    exact = sp.diff(ph, u, v) + (sp.diff(w, u) * sp.diff(ph, v) + sp.diff(w, v) * sp.diff(ph, u)) / (2 * w)
    wedge = sp.diff(ph, u, v) + coef * (sp.diff(ph, u) + sp.diff(ph, v)) / S
    claim = (sp.diff(ph, u) * (De - S * sp.diff(De, v)) + sp.diff(ph, v) * (De - S * sp.diff(De, u))) / (2 * S * w)
    res = sp.simplify(wedge - exact - claim)
    check("S7", "with r^n = u + v + Delta the wedge operator minus the exact (E3) is [phi_u (Delta - S Delta_v) + phi_v (Delta - S Delta_u)]/(2 S (S + Delta)), the source of the matching estimate",
          res == 0, f"residual {res}")


def cmd_derive():
    for fn in (chk_S1_S2, chk_S3, chk_S4, chk_S5, chk_S6, chk_S7):
        try:
            fn()
        except Exception as e:
            import traceback
            traceback.print_exc()
            check(fn.__name__[4:], "check raised an exception", False, repr(e))


# --------------------------------------------------------------------------------------------------------------------
# the wedge solver (PL0, PL1): Goursat problem phi_uv + coef (phi_u + phi_v)/(u+v) = 0 on u, v >= M, phi(u, M) = g(u), phi(M, v) = -g(v)
# --------------------------------------------------------------------------------------------------------------------
def wedge_solve(M, h, g, Ts):
    """Second-order midpoint scheme on anti-diagonals (u_i + v_j = const is a slice of constant T). Returns {T: (xi, phi)} at the requested T."""
    coef = 1.0 if mut("epd_coef") else 0.5
    kmax = int(round((max(Ts) - M) * 2.0 / h))
    want = {int(round((T - M) * 2.0 / h)): T for T in Ts}
    K = kmax + 3
    u = M + h * np.arange(K)
    gv = g(u)
    old = np.zeros(K)          # diagonal k
    cur = np.zeros(K)          # diagonal k+1
    old[0] = gv[0]             # phi(M, M) = g(M) (zero by the mirror symmetry)
    cur[0], cur[1] = -gv[1], gv[1]
    out = {}
    for k in range(0, kmax + 1):
        # diagonal k+2 from k+1 (cur) and k (old)
        S_mid = 2 * M + (k + 1) * h
        ha = h * coef / S_mid
        new = np.zeros(K)
        new[1:k + 2] = (cur[1:k + 2] + cur[0:k + 1] - old[0:k + 1] * (1 - ha)) / (1 + ha)
        new[0] = -gv[k + 2]
        new[k + 2] = gv[k + 2]
        if k in want:
            i = np.arange(k + 1)
            uu, vv = M + h * i, M + h * (k - i)
            out[want[k]] = ((uu - vv) / (uu + vv), old[0:k + 1].copy())
        old, cur = cur, new
    return out


def _wedge_edge(M, phi_e, delta):
    A = 2.0 * phi_e / PI
    return lambda u: A * np.arcsin((u - M) / (u + M)) + delta(u)


def chk_PL0():
    c = CRIT["pl0"]
    g = _wedge_edge(c["M"], c["phi_e"], lambda u: 0.0 * u)
    sol = wedge_solve(c["M"], c["h"], g, c["T"])
    A = 2 * c["phi_e"] / PI
    worst, parts = 0.0, []
    for T in c["T"]:
        xi, ph = sol[T]
        sel = np.abs(xi) <= c["xi"]
        e = float(np.max(np.abs(ph[sel] - A * np.arcsin(xi[sel]))))
        parts.append(f"T={T:g}: {e:.1e}")
        worst = max(worst, e)
    check("PL0", "planted: the wedge solver reproduces the exact arcsin solution from its own edge data (h = 0.5, corner M = 10)", worst <= c["tol"], f"max |phi - A arcsin xi| {worst:.2e} (tol {c['tol']:g}); " + "; ".join(parts))


def chk_PL1():
    c = CRIT["pl1"]
    A_known = A_of_end(c["phi_e"])
    shift = c["shift"] if mut("edge_shift") else 1.0
    variants = {
        "u^-1/2 edge defect": lambda u: c["B"] * (u - c["M"]) / (u - c["M"] + c["L"]) ** 1.5,
        "oscillating layer defect": lambda u: 0.2 * np.sin(0.2 * (u - c["M"])) * np.exp(-(u - c["M"]) / 200.0),
    }
    ok_all, parts = True, []
    for name, delta in variants.items():
        g = _wedge_edge(c["M"], c["phi_e"] * shift, delta)
        sol = wedge_solve(c["M"], c["h"], g, c["T"])
        dev = []
        for T in c["T"]:
            xi, ph = sol[T]
            sel = np.abs(xi) <= c["xi"]
            dev.append(float(np.max(np.abs(ph[sel] - A_known * np.arcsin(xi[sel])))))
        ok = dev[0] > dev[1] > dev[2] and dev[2] <= c["ratio"] * dev[0] and dev[2] <= c["abs_end"]
        ok_all = ok_all and ok
        parts.append(f"{name}: " + ", ".join(f"{d:.2e}" for d in dev) + f" at T = {', '.join(f'{T:g}' for T in c['T'])}")
    check("PL1", "planted: wedge data whose edge limit is phi_e relax to (2 phi_e/pi) arcsin xi (deviation falls with T, <= 0.35 of its T = 250 value and <= 0.05 at T = 4000)",
          ok_all, "; ".join(parts))


def read_end(s, phi, n, drop_tail=None):
    """phi_end from the field's values on a null ray (nodes s, values phi): least squares of phi(s) = phi_end - sum_{j=0}^{5} c_j s^-(n-1+j) over the upper half
    of the nodes (the exterior of the static wormhole is a power series in 1/l, l = s/sqrt(2), with an offset between l and r for n >= 3).
    no_tail (mutation): the value at the last node."""
    if drop_tail is None:
        drop_tail = mut("no_tail")
    sel = s >= 0.5 * s[-1]
    ss, pp = s[sel], phi[sel]
    if drop_tail:
        return float(pp[-1])
    cols = [np.ones_like(ss)] + [-(ss / s[-1]) ** (-(n - 1.0 + j)) for j in range(6)]
    sol = np.linalg.lstsq(np.array(cols).T, pp, rcond=None)[0]
    return float(sol[0])


def chk_PL2():
    from scipy.special import erf
    c = CRIT["pl2"]
    worst, parts = 0.0, []
    for n in c["ns"]:
        for X in c["Xs"]:
            sol, q = dn.ellis_dense(n, X / math.sqrt(2.0) + 1.0)
            N = int(round(X / c["h"]))
            s = np.arange(N + 1) * c["h"]
            for b in c["bs"]:
                step = b / 2.0 * (erf((s - 3.0) / 0.5) + math.erf(6.0))
                phi = sol(s / math.sqrt(2.0))[2] + step
                truth = PI / 2 * math.sqrt(n / (n - 1.0)) + b / 2.0 * (1.0 + math.erf(6.0))
                got = read_end(s, phi, n)
                worst = max(worst, abs(got - truth))
        parts.append(f"n = {n}")
    check("PL2", "planted: the end-value reader recovers phi_end = (pi/2) sqrt(n/(n-1)) + b from planted rays (n = 2, 3, 4; b = 0, 0.2, -0.03; X = 60, 200)",
          worst <= c["tol"], f"worst |phi_end,read - truth| {worst:.2e} (tol {c['tol']:g})")


# --------------------------------------------------------------------------------------------------------------------
# readers of the stored columns
# --------------------------------------------------------------------------------------------------------------------
def column_stats(xd, rd, xcol, xm, r_col, phi_col, n, A, xmin, phi_end=None, xs=()):
    """On one column x+ = xcol: max relative error of r^n against P+ + P- (P = pfac r_diag^n, pfac = 1/2), max absolute error of phi against A arcsin,
    the fitted amplitude, and |phi_end - phi| at the x- values xs. Same selection of x- as throat_scaling.spatial_dev."""
    pfac = 1.0 / 2.2 if mut("p_half") else 0.5

    def interp(x):
        x = np.asarray(x, float)
        y = np.interp(x, xd, rd)
        return y + np.where(x > xd[-1], (rd[-1] - rd[-2]) / (xd[-1] - xd[-2]) * (x - xd[-1]), 0.0)
    P = lambda x: pfac * interp(x) ** n
    sel = (xm >= xmin) & (xm <= xcol - 3 * (xm[1] - xm[0]))
    Pp, Pm = P(xcol), P(xm[sel])
    xi = (Pp - Pm) / (Pp + Pm)
    asn = np.arcsin(xi)
    e_r = float(np.max(np.abs(r_col[sel] ** n / (Pp + Pm) - 1)))
    e_p = float(np.max(np.abs(phi_col[sel] - A * asn)))
    A_fit = float(np.dot(phi_col[sel], asn) / np.dot(asn, asn))
    j5 = int(round(5.0 / (xm[1] - xm[0])))
    dev = {}
    if phi_end is not None:
        for x in xs:
            j = int(round(x / (xm[1] - xm[0])))
            dev[x] = abs(phi_end - float(phi_col[j]))
    return dict(e_r=e_r, e_p=e_p, A_fit=A_fit, dev=dev, r5=float(r_col[j5]), rdiag=float(interp(xcol)))


def run_columns(R, n, A, phi_end):
    N, h = R["N"], R["h"]
    xd = (np.arange(N) + 0.5) * h
    rd = np.where(np.isfinite(R["r"]), R["r"], np.nan)
    good = np.isfinite(rd)
    xm = np.arange(N + 1) * h
    out = []
    for i0 in sorted(R["cols"]):
        lo, arr = R["cols"][i0]
        ii = i0 - lo
        if i0 * h < CRIT["sp"]["xmin"] + 10.0:
            continue
        st = column_stats(xd[good], rd[good], i0 * h, xm, arr[0, ii], arr[2, ii], n, A, CRIT["sp"]["xmin"], phi_end, CRIT["E2_x"])
        st["x"] = i0 * h
        out.append(st)
    if mut("af_break") and out:
        for st in out:
            st["r5"] *= (out[0]["x"] / st["x"]) ** 2
            st["rdiag"] *= (out[0]["x"] / st["x"]) ** 2
    return out


def chk_PL3():
    c = CRIT["pl3"]
    n = c["n"]
    h = 0.01
    N = int(c["xmax"] / h)
    xd = (np.arange(N) + 0.5) * h
    Pf = lambda x: 0.5 * (1.0 + 3.0 * x ** 2)
    rd = (2 * Pf(xd)) ** (1.0 / n)
    xm = np.arange(N + 1) * h
    A_known = 1.7
    Pp, Pm = Pf(c["xmax"]), Pf(xm)
    r_col = (Pp + Pm) ** (1.0 / n)
    phi_col = A_known * np.arcsin((Pp - Pm) / (Pp + Pm))
    A_used = A_of_end(A_known * PI / 2)            # the derivation's map from the edge value (A_known pi/2) to the amplitude
    st = column_stats(xd, rd, c["xmax"], xm, r_col, phi_col, n, A_used, c["xmin"])
    st2 = column_stats(xd, rd, c["xmax"], xm, r_col, A_known * c["pert"] * np.arcsin((Pp - Pm) / (Pp + Pm)), n, A_used, c["xmin"])
    ok = (abs(st["A_fit"] / A_known - 1) <= c["tol"] and abs(st["A_fit"] / A_used - 1) <= c["tol"]
          and abs(st2["A_fit"] / A_used - 1) > c["pert_min"])
    check("PL3", "planted: the column reader recovers A from the exact closed form (A_fit = A_known = the derivation's A for edge value A pi/2) and flags a 2 % amplitude change",
          ok, f"A_fit/A_known - 1 = {st['A_fit'] / A_known - 1:.1e} (tol {c['tol']:g}); A_fit/A_derived - 1 = {st['A_fit'] / A_used - 1:.1e}; with the amplitude +2 %: {st2['A_fit'] / A_used - 1:.1e} (must exceed {c['pert_min']:g})")


def cmd_plant():
    for fn in (chk_PL0, chk_PL1, chk_PL2, chk_PL3):
        try:
            fn()
        except Exception as e:
            import traceback
            traceback.print_exc()
            check(fn.__name__[4:], "check raised an exception", False, repr(e))


# --------------------------------------------------------------------------------------------------------------------
# analyze
# --------------------------------------------------------------------------------------------------------------------
def ray_of(s):
    """The '+' ray of a stored run (nodes, field), rebuilt with the call the run used. Only the field row is kept."""
    n = s["n"]
    R = s["R"]
    meta = R["meta"]
    if meta.get("b") is not None:
        d = ts.jump_data(n, R["h"], float(meta.get("X", R["N"] * R["h"])), float(meta["b"]))
    else:
        d = ex.s_data(n, R["h"], float(meta.get("X", R["N"] * R["h"])), float(meta["A"]))
    nodes = np.arange(d.N + 1) * d.h
    return nodes[nodes >= 0.5 * nodes[-1]], np.array(d.Sp[2])[nodes >= 0.5 * nodes[-1]], nodes[-1]


def summarize_run(path):
    s = ts.summarize(path)
    s["ray"] = ray_of(s)
    return s


def finalize(s):
    """Everything that depends on the derivation (and so on the mutations): the end value read from the ray, A from the derivation, the column statistics."""
    n = s["n"]
    s["bb"] = float(s["b"]) if s["b"] is not None else 0.0
    nodes, phi, last = s["ray"]
    s["phi_end"] = read_end(nodes, phi, n)
    s["A_read"] = A_of_end(s["phi_end"])
    s["A_form"] = A_form(n, s["bb"])
    s["cols"] = run_columns(s["R"], n, s["A_form"], s["phi_end"])
    return s


def load_suite(i213, i230, cache=None):
    if cache and os.path.exists(cache) and not MUT == "ts_fit_unit":
        with open(cache, "rb") as f:
            return pickle.load(f)
    runs = {}
    if i213:
        d = os.path.join(i213, "runs")
        runs["D4"] = [summarize_run(os.path.join(d, f)) for f in ("D4_tuned_h0.01.npz", "D4_A0.01_h0.01.npz", "D4_A0.05_h0.01.npz", "D4_A0.2_h0.01.npz") if os.path.exists(os.path.join(d, f))]
        runs["D5"] = [summarize_run(os.path.join(d, f)) for f in ("D5_tuned_h0.00353553.npz", "D5_A0.05_h0.00353553.npz") if os.path.exists(os.path.join(d, f))]
    if i230:
        d = os.path.join(i230, "runs")
        runs["D6"] = [summarize_run(os.path.join(d, f"D6_A{a}_h0.003_X200.npz")) for a in ts.CRIT["runs"]["D6"]["members"] if os.path.exists(os.path.join(d, f"D6_A{a}_h0.003_X200.npz"))]
        runs["D6c"] = [summarize_run(os.path.join(d, "D6_A0.05_h0.006_X200.npz"))] if os.path.exists(os.path.join(d, "D6_A0.05_h0.006_X200.npz")) else []
        runs["JT"] = []
        for D, m in sorted(ts.CRIT["jump"]["members"].items()):
            for b in m["b"]:
                p = os.path.join(d, ts.run_name(D, None, m["h"], m["X"], b) + ".npz")
                if os.path.exists(p):
                    runs["JT"].append(summarize_run(p))
        p = os.path.join(d, "D4_tuned_h0.01_X800.npz")
        runs["X800"] = [summarize_run(p)] if os.path.exists(p) else []
    if cache and not MUT:
        with open(cache, "wb") as f:
            pickle.dump(runs, f)
    return runs


def chk_R0(runs):
    stored = os.path.join(os.path.dirname(os.path.abspath(__file__)), "throat_scaling_output.txt")
    old = [ln.rstrip() for ln in open(stored)]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ts.reports({g: [s for s in runs.get(g, [])] for g in ("D4", "D5", "D6", "D6c", "X800", "JT")})
    new = [ln.rstrip() for ln in buf.getvalue().splitlines() if ln.strip()]
    pos, missing = 0, []
    for ln in new:
        try:
            pos = old.index(ln, pos) + 1
        except ValueError:
            missing.append(ln)
    check("R0", "the table lines of throat_scaling.py, from my reading of the stored runs, are those of throat_scaling_output.txt (string equality, in order)",
          not missing, f"{len(new)} lines compared; {len(missing)} not found" + (f"; first: {missing[0][:90]}" if missing else ""))


def _rel(a, b):
    return abs(a / b - 1.0)


def analyze_checks(runs):
    allS = [s for g in ("D4", "D5", "D6", "D6c", "X800", "JT") for s in runs.get(g, [])]
    fam = [s for g in ("D4", "D5", "D6", "D6c", "X800") for s in runs.get(g, [])]
    JT = runs.get("JT", [])
    chk_R0(runs)
    print("    run, n, b, phi_end(read), A_read, A_form")
    for s in allS:
        print(f"    {s['name']:30s} n={s['n']} b={s['bb']:+.3f}  phi_end {s['phi_end']:.9f}  A_read {s['A_read']:.9f}  A_form {s['A_form']:.9f}  rel {_rel(s['A_read'], s['A_form']):.1e}")
    w = max(_rel(s["A_read"], s["A_form"]) for s in allS)
    check("E1", "A from the run's own initial ray, (2/pi) phi_end(read), against A_form = (2/pi)(phi_inf + b) from the derivation", w <= CRIT["E1"], f"worst {w:.2e} over {len(allS)} runs (tol {CRIT['E1']:g})")
    # E2
    worst2, bad2, n2 = 0.0, [], 0
    for s in allS:
        cols = s["cols"]
        if len(cols) < 2 or s["X"] < CRIT["E2_minX"]:
            continue
        c0, c1 = cols[0], cols[-1]
        bar = CRIT["E2_ratio4"] if c1["x"] / c0["x"] >= 3.9 else CRIT["E2_ratio2"]
        for xm_ in CRIT["E2_x"]:
            a0, a1 = c0["dev"][xm_], c1["dev"][xm_]
            if mut("phi_end_shift"):
                # the reference shifted by 5 % of phi_end: the deviation is phi_end*1.05 - phi = dev(sign) + 0.05 phi_end, taking phi = phi_end - (signed deviation)
                a0, a1 = a0 + 0.05 * s["phi_end"], a1 + 0.05 * s["phi_end"]
            ratio = a1 / a0
            n2 += 1
            worst2 = max(worst2, ratio / bar)
            if ratio > bar:
                bad2.append((s["name"], xm_, round(ratio, 3)))
    check("E2", "edge approach: |phi_end - phi| at x- = 5 and 10 falls from the smallest stored column to x+ = X by at most 0.8 (factor-4 columns) or 0.9 (factor-2)",
          n2 > 0 and not bad2, f"{n2} (run, x-) pairs; worst ratio/bar {worst2:.3f}; failing: {bad2[:4]}")
    # SP1, SP2D, SPA, SS1
    er = max(c["e_r"] for s in allS for c in s["cols"])
    ep = max(c["e_p"] for s in allS for c in s["cols"])
    ea = max(_rel(c["A_fit"], s["A_form"]) for s in allS for c in s["cols"])
    check("SP1", f"r^n = P+ + P- on the stored columns x+ = X/4, X/2, X at x- >= {CRIT['sp']['xmin']:g} (#230's SP1)", er <= CRIT["sp"]["r_rel"], f"worst {er:.2e} (tol {CRIT['sp']['r_rel']:g}) over {len(allS)} runs")
    check("SP2D", "phi = A_form arcsin((P+ - P-)/(P+ + P-)) on the same columns, A from the derivation (#230's SP2 with its declared bar)", ep <= CRIT["sp"]["phi_abs"], f"worst {ep:.2e} (tol {CRIT['sp']['phi_abs']:g})")
    check("SPA", "A fitted to each column (least squares of phi on arcsin xi) against A_form", ea <= CRIT["sp"]["A_rel"], f"worst {ea:.2e} (tol {CRIT['sp']['A_rel']:g})")
    worst_ss, bad_ss = 0.0, []
    for s in allS:
        if len(s["cols"]) < 2 or s["X"] < CRIT["E2_minX"]:
            continue
        ratio = s["cols"][-1]["e_r"] / s["cols"][0]["e_r"]
        worst_ss = max(worst_ss, ratio)
        if ratio > CRIT["SS1"]:
            bad_ss.append((s["name"], round(ratio, 3)))
    check("SS1", "(SP): max |r^n/(P+ + P-) - 1| at x+ = X over its value at the smallest stored column is at most 0.9", not bad_ss, f"worst ratio {worst_ss:.3f}; failing: {bad_ss[:5]}")
    print("    SS1 detail: max |r^n/(P+ + P-) - 1| on each stored column (x+: value)")
    for s in allS:
        print(f"    {s['name']:30s} A^2 = {s['A_form'] ** 2:.3f}  " + "  ".join(f"{c['x']:.0f}: {c['e_r']:.2e}" for c in s["cols"]))
    bad_af, worst_lo, worst_rt = [], 9.0, 9.0
    for s in allS:
        if len(s["cols"]) < 2:
            continue
        q = [min(c["r5"], c["rdiag"]) / c["x"] for c in s["cols"]]
        worst_lo, worst_rt = min(worst_lo, min(q)), min(worst_rt, q[-1] / q[0])
        if min(q) < CRIT["AF_c"] or q[-1] / q[0] < CRIT["AF_rt"]:
            bad_af.append((s["name"], round(min(q), 3), round(q[-1] / q[0], 3)))
    check("AF1", "(AF): min(r(x+, x- = 5), r_diag(x+))/x+ on the stored columns stays above 0.2 and does not fall by more than 20 % from the smallest column to x+ = X", not bad_af,
          f"min r/x+ {worst_lo:.3f}, min last/first {worst_rt:.3f}; failing: {bad_af[:4]}")
    # the jump test
    if JT:
        tol = CRIT["jt"]
        rows = []
        for s in JT:
            A = s["A_form"]
            rows.append((s["D"], s["bb"], A, k_of_A(s["n"], A), s["kinf"], c_of_A(s["n"], A), s["c"], s["ph"]["cinf"], s["name"]))
        print("    jump test: D, b, A_form, k_pred, k_inf, c_pred, c(r=50a), c_inf")
        for D, b, A, kp, ki, cp, c50, cinf, nm in rows:
            print(f"    {D} {b:+.3f} {A:.5f} {kp:.4f} {ki:.4f} {cp:.4f} {c50:.4f} {cinf:.4f}")
        wk = max(_rel(r[4], r[3]) for r in rows)
        wc = max(_rel(r[6], r[5]) for r in rows)
        wx = max(_rel(r[7], r[5]) for r in rows)
        badc = [(r[8], round(_rel(r[6], r[5]), 5)) for r in rows if _rel(r[6], r[5]) > tol]
        check("JTK", "jump test (11 runs, D = 4, 5, 6): k_inf against 2/(nA^2 - n - 1) with A = A_form (#230's bar)", wk <= tol, f"worst {wk:.2e} (tol {tol:g})")
        check("JTC", "jump test: c at r = 50a (or 0.8 r_end) against n^2 A^2/2 with A = A_form (#230's bar)", wc <= tol, f"worst {wc:.2e} (tol {tol:g}); beyond the bar: {badc}")
        check("JTCX", "jump test: c extrapolated (limit_fit, same window) against n^2 A^2/2 with A = A_form", wx <= tol, f"worst {wx:.2e} (tol {tol:g})")
        for D in (4, 5, 6):
            rr = [r for r in rows if r[0] == D]
            if rr:
                print(f"    D = {D}: worst k {max(_rel(r[4], r[3]) for r in rr):.2e}, worst c(r=50a) {max(_rel(r[6], r[5]) for r in rr):.2e}, worst c_inf {max(_rel(r[7], r[5]) for r in rr):.2e}")
    else:
        for cid in ("JTK", "JTC", "JTCX"):
            check(cid, "no runs", None)
    if fam:
        tol = CRIT["fam"]
        wc = max(_rel(s["c"], c_of_A(s["n"], s["A_form"])) for s in fam)
        wk = max(_rel(s["ph"]["ktinf"], k_of_A(s["n"], s["A_form"])) for s in fam)
        for s in fam:
            print(f"    {s['name']:30s} c {s['c']:.5f} vs {c_of_A(s['n'], s['A_form']):.5f}; k_rel-series {s['ph']['ktinf']:.5f} vs {k_of_A(s['n'], s['A_form']):.5f}")
        check("FC", "Ellis-family runs (D = 4, 5, 6): c at r = 50a against n^2 A_form^2/2 (#230's bar)", wc <= tol, f"worst {wc:.2e} (tol {tol:g}) over {len(fam)} runs")
        check("FKT", "Ellis-family runs: the extrapolated throat-relation exponent against 2/(nA_form^2 - n - 1)", wk <= tol, f"worst {wk:.2e} (tol {tol:g})")
    else:
        for cid in ("FC", "FKT"):
            check(cid, "no runs", None)


def cmd_analyze(i213, i230, cache):
    runs = load_suite(i213, i230, cache)
    for g in runs:
        for x in runs[g]:
            finalize(x)
    analyze_checks(runs)


def main():
    global MUT
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    i213 = i230 = cache = mutname = None
    for x in rest:
        if x.startswith("--i213="):
            i213 = x.split("=", 1)[1]
        elif x.startswith("--i230="):
            i230 = x.split("=", 1)[1]
        elif x.startswith("--cache="):
            cache = x.split("=", 1)[1]
        elif x.startswith("--mutate="):
            mutname = x.split("=", 1)[1]
    known = {"no_2pi", "n_minus_1", "b_off", "no_tail", "epd_coef", "edge_shift", "phi_end_shift", "p_half", "wedge_sign", "ts_fit_unit", "af_break", "kernel_nu"}
    if mutname:
        if mutname not in known:
            sys.exit(f"unknown mutation {mutname}; known: {', '.join(sorted(known))}")
        MUT = mutname
        if mutname == "ts_fit_unit":
            ts.MUT = "fit_unit"
    print(f"h1_amplitude.py {cmd}: mutation {MUT}, numpy {np.__version__}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd in ("derive", "all"):
        cmd_derive()
    if cmd in ("plant", "all"):
        cmd_plant()
    if cmd in ("analyze", "all"):
        if not (i213 or i230):
            sys.exit("analyze needs --i213= and --i230=")
        cmd_analyze(i213, i230, cache)
    if cmd not in ("derive", "plant", "analyze", "all"):
        sys.exit(f"unknown command {cmd}")
    bad = [c for c, ok in results if ok is False]
    print(f"\n{sum(1 for _, ok in results if ok)} of {sum(1 for _, ok in results if ok is not None)} checks pass; failing: {bad}", flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
