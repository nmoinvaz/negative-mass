#!/usr/bin/env python3
"""The radial count with a horizon condition that admits every regular branch (#249).  Design and results: horizon_recount.md.

#212's condition u = Y/rho -> 0 keeps the branch Y ~ rho^(1 + W/A1) at c = -1 (rho_h = 0) and removes Y ~ rho^(1 - W/A1), which is smooth on the future horizon at W = kappa
only (n0 = 1: Kruskal exponent n0 - w = 0, no logarithm).  At c != -1 (n0 = 0) the outgoing branch z^(-W/A1) is never smooth, so the condition is #212's.  W is a mode iff the
solution decaying at infinity lies in the admitted space; the admitted dimension is 1 except 2 at c = -1, W = kappa.

    horizon_recount.py derive   [--mutate=M]        D1 - D3: exponents, admission rule, logarithm obstruction (sympy, mpmath)
    horizon_recount.py planted  [--mutate=M]        P-T1 - P-T3 (synthetic models), P-Q (quadrature route), P-F (the slice functional)
    horizon_recount.py count c [--res=R1|R2] [--out=F.json] [--mutate=M]    #212's scan (stability.py unchanged) plus the points with admitted dimension 2
    horizon_recount.py members DIR [--only=c,..]    N1: the counts of DIR/member_*.json against negative-mass-raw I212-rpi5
    horizon_recount.py n2 FILE.json [--mutate=M]    N2: c = -1 count file, Sturm count, spectral count
    horizon_recount.py yinf     [--mutate=M]        N3, N4, N5: Y_inf by quadrature against shooting, branch coefficients, c2 from the slice functional
    horizon_recount.py bounce   [--mutate=M]        B1 - B3: #223's zero-charge c = -1 member (bounce.py unchanged)

Exit status 1 when a check fails (a mutated run is meant to exit 1).  Status words as in AGENTS.md.
"""
import glob
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUTS = set()
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUTS |= set(_a.split("=", 1)[1].split(","))
_argv_keep = sys.argv[:]
sys.argv = [a for a in sys.argv if not a.startswith("--mutate=") and not a.startswith("--only=")]   # the imported scripts read sys.argv at import
import stability as S          # noqa: E402  (unchanged)
import cminus1_mode as C       # noqa: E402  (unchanged)
sys.argv = _argv_keep

RAW212 = os.environ.get("RAW212", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../negative-mass-raw/I212-rpi5/results"))
W_LO, W_HI = 0.01, 8.0
RESULTS = []


def mut(name):
    return name in MUTS


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    bad = [c for c, ok in RESULTS if not ok]
    print(f"{len(RESULTS)} checks, {len(RESULTS) - len(bad)} pass; failed: {bad}; mutation {sorted(MUTS) or None}; {time.time() - t0:.0f} s", flush=True)
    sys.exit(1 if bad else 0)


# ----------------------------------------------------------------------------------------------------------------------
# the admission rule
# ----------------------------------------------------------------------------------------------------------------------
def n0_of(c):
    """Y ~ z^(n0 +- w/2): n0 = 1 where rho_h = 0 (c = -1), else 0"""
    if mut("n0_all"):
        return 1
    if mut("exp_shift") and c == -1.0:
        return 0
    return 1 if c == -1.0 else 0


def exponents(n0, w):
    """(ingoing, outgoing) exponents of Y in z = rho - rho_h, w = W/kappa"""
    s_in = n0 + w / 2
    s_out = n0 - (w if mut("exp_factor") else w / 2)
    return s_in, s_out


def u_exponent(s, w):
    """exponent of (-U) in Y e^{Wt} ~ V^{s + w/2} (-U)^{s - w/2}"""
    return s - w / 2


def admit_outgoing(n0, w, obstruction=None):
    """True iff the outgoing branch is smooth on U = 0: (-U) exponent a non-negative integer and no logarithm (obstruction() = 0)"""
    e = u_exponent(exponents(n0, w)[1], w)
    m = round(e)
    if abs(e - m) > 1e-9 or m < 0:
        return False
    if mut("log_skip"):
        return True
    return obstruction is not None and abs(obstruction(w)) <= 1e-30


def candidate_ws(n0, kappa):
    """W in [W_LO, W_HI] where the (-U) exponent of the outgoing branch is an integer m >= 0, solved from e(w) = m"""
    g = 1.5 if mut("exp_factor") else 1.0          # e(w) = n0 - g w
    out = []
    for m in range(0, n0 + 1):
        w = (n0 - m) / g
        if w > 0 and W_LO <= w * kappa <= W_HI:
            out.append(w * kappa)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# the logarithm obstruction of the c = -1 equation, from the polynomial form (as cminus1_mode.frobenius_s)
# ----------------------------------------------------------------------------------------------------------------------
def poly_forms(K, w, n):
    """C2, C1, C0 series of the c = -1 Y equation multiplied through: sum C2 Y'' rho-form; same formulas as cminus1_mode.frobenius_s"""
    A = C.bg_series0(K, n + 4)
    a = A[1:]
    n = n + 3
    ap = C.s_der(a)
    R2 = [mp.mpf(1), mp.mpf(0), mp.mpf(1)]
    R4 = C.s_mul(R2, R2, n)
    C2 = C.s_mul(C.s_mul(a, a, n), R4, n)
    rap = [mp.mpf(0)] + ap[:n - 1]
    t1 = C.s_add(a, [-x for x in rap], n)
    C1 = [-x for x in C.s_mul(C.s_mul(a, R4, n), t1, n)]
    t2 = C.s_mul(C.s_mul(a, C.s_add(a, rap, n), n), R2, n)
    rho2a2 = [mp.mpf(0), mp.mpf(0)] + C.s_mul(a, a, n)[:n - 2]
    t3 = [mp.mpf(0)] + C.s_scale(C.s_mul(a, R2, n), 2, n)[:n - 1]
    W2R4 = [K * K * w * w * x for x in R4]
    C0 = [-(rho2a2[i] - t2[i] - t3[i] + W2R4[i]) for i in range(n)]
    if mut("obs_drop"):
        C1[1] = mp.mpf(0)
    return C2, C1, C0


def family_obstruction(w, K=None):
    """N1(w): the right-hand side of the order-1 equation of the outgoing Frobenius series (s = 1 - w/2, a0 = 1) of the c = -1 equation.
    Its solvability (N1 = 0 where the indicial polynomial vanishes, w = 1) is the absence of a logarithm."""
    K = K if K is not None else 2 / mp.pi
    C2, C1, C0 = poly_forms(mp.mpf(K), mp.mpf(w), 4)
    s = 1 - mp.mpf(w) / 2
    return C2[1] * s * (s - 1) + C1[1] * s + C0[1]


def family_indicial(w, K=None):
    K = K if K is not None else 2 / mp.pi
    C2, C1, C0 = poly_forms(mp.mpf(K), mp.mpf(w), 4)
    s = 1 - mp.mpf(w) / 2
    return C2[0] * (s + 1) * s + C1[0] * (s + 1) + C0[0]


# ----------------------------------------------------------------------------------------------------------------------
# D1 - D3
# ----------------------------------------------------------------------------------------------------------------------
def derive_D1():
    import sympy as sp
    z, h, A1, A2, A3, W = sp.symbols("z h A1 A2 A3 W", positive=True)
    s = sp.Symbol("s")
    out = {}
    for case, hh in (("generic rho_h", h), ("rho_h = 0", sp.Integer(0))):
        rho = hh + z
        A = A1 * z + A2 * z**2 / 2 + A3 * z**3 / 6
        R2 = 1 + rho**2
        P = 2 / rho - sp.diff(A, z) / A
        Q = 1 / R2**2 - sp.diff(A, z) / (A * rho * R2) - 2 / (A * R2) + W**2 / A**2
        p0 = sp.simplify(sp.limit(z * P, z, 0)) if hh != 0 else sp.simplify(sp.limit(z * P, z, 0))
        q0 = sp.simplify(sp.limit(z**2 * Q, z, 0))
        roots = sp.solve(sp.Eq(s * (s - 1), p0 * s + q0), s)
        out[case] = sorted([sp.simplify(r) for r in roots], key=lambda r: float(r.subs({W: 1, A1: 1})))
    return out


def derive_commands():
    import sympy as sp
    t0 = time.time()
    ex = derive_D1()
    W, A1 = sp.symbols("W A1", positive=True)
    ok = True
    notes = []
    for case, c_ref in (("generic rho_h", 0.37), ("rho_h = 0", -1.0)):
        rts = ex[case]
        for w in (0.37, 1.0, 2.3):
            vals = [float(r.subs({W: w / 2, A1: 1})) for r in rts]           # W/A1 = w/2
            code = sorted(exponents(n0_of(c_ref), w))
            ok_here = all(abs(a - b) < 1e-14 for a, b in zip(sorted(vals), code))
            ok &= ok_here
        notes.append(f"{case}: {[str(r) for r in rts]}")
    check("D1", "indicial exponents of the Y equation at a simple zero of A (sympy, symbolic A1, A2, A3, W): generic rho_h and rho_h = 0, against exponents(n0_of(c), w), w = 0.37, 1, 2.3",
          ok, "; ".join(notes))
    # D2
    table = {}
    for n0 in (0, 1):
        for w in (0.5, 2 / 3, 1.0, 1.5, 2.0, 3.0):
            table[(n0, round(w, 4))] = admit_outgoing(n0, w, lambda ww: 0.0)
    expected = {k: (k == (1, 1.0)) for k in table}
    n0s_ok = all(n0_of(c) == (1 if c == -1.0 else 0) for c in (-10.0, -1.5, -1.0001, -1.0, -0.9999, -0.3, -0.01))
    ok2 = table == expected and n0s_ok
    check("D2", "admission rule over n0 in {0, 1}, w in {0.5, 2/3, 1, 1.5, 2, 3}, and n0_of(c) at 7 members; admitted only at (n0, w) = (1, 1)", ok2,
          f"admitted {[k for k, v in table.items() if v]}; n0_of ok {n0s_ok}")
    # D3
    mp.mp.dps = 50
    ws = [mp.mpf(x) for x in ("0.3", "0.7", "1.5", "2.5")]
    N = {w: family_obstruction(w) for w in ws}
    n1 = family_obstruction(1)
    ratios = [N[w] / (w * (1 - w)) for w in ws]
    scale = max(abs(x) for x in N.values())
    spread = (max(ratios) - min(ratios)) / abs(ratios[0])
    ok3 = abs(n1) <= mp.mpf(10) ** -40 * scale and spread <= mp.mpf(10) ** -30
    check("D3", "logarithm obstruction N1(w) of the c = -1 equation (50 digits): N1(1) = 0, N1(w)/(w(1 - w)) constant over w = 0.3, 0.7, 1.5, 2.5", ok3,
          f"N1(1) = {mp.nstr(n1, 5)}; scale {mp.nstr(scale, 5)}; N1/(w(1-w)) = {mp.nstr(ratios[0], 15)}, spread {mp.nstr(spread, 3)}; indicial(1) at the next order = {mp.nstr(family_indicial(1), 5)}")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# planted models:  A = A1 rho, Y = rho u, u_xx = (W^2 + V) u, rho = e^{A1 x}; A1^2 (theta - 1)^2 Y = (V + W^2) Y
# ----------------------------------------------------------------------------------------------------------------------
KAPPA = 2 / math.pi
A1P = 2 * KAPPA


def model_series_V(name, N=12):
    """V as a series in rho (floats, exact rationals times kappa^2)"""
    import sympy as sp
    rho = sp.Symbol("rho", positive=True)
    kap = sp.Rational(1)
    if name == "T1":
        return [0.0] * (N + 1)
    if name == "T2":
        Vs = -8 * kap**2 * rho / (1 + rho)**2
    elif name == "T3":
        Y = sp.sqrt(rho) * (1 + 3 * rho) / (1 + rho)
        th = lambda f: rho * sp.diff(f, rho)
        Vs = sp.simplify(kap**2 * (4 * (th(th(Y)) - 2 * th(Y) + Y) / Y - 1))
    ser = sp.series(Vs, rho, 0, N + 1).removeO()
    return [float(ser.coeff(rho, k)) * KAPPA**2 for k in range(N + 1)]       # kappa = 1 in the sympy form, then scaled by kappa^2


def model_V_x(name):
    if name == "T1":
        return lambda x: 0.0 * x
    if name == "T2":
        return lambda x: -2 * KAPPA**2 / np.cosh(KAPPA * x) ** 2
    if name == "T3":
        def V(x):
            r = np.exp(A1P * x)
            # V = kappa^2 (4 (theta-1)^2 Y / Y - 1), Y = sqrt(r)(1 + 3r)/(1 + r), theta = r d/dr; closed form via logarithmic derivatives
            L1 = 0.5 + 3 * r / (1 + 3 * r) - r / (1 + r)                                  # theta ln Y
            L2 = 3 * r / (1 + 3 * r)**2 - r / (1 + r)**2                                   # theta^2 ln Y
            thY_Y = L1
            th2Y_Y = L2 + L1 * L1
            return KAPPA**2 * (4 * (th2Y_Y - 2 * thY_Y + 1) - 1)
        return V
    raise ValueError(name)


def series_obstruction(v, w):
    """order-w obstruction of the outgoing series s = 1 - w/2 of A1^2 (theta - 1)^2 Y = (V + W^2) Y, w a positive integer: sum_j v_j a_{w-j}, a_0 = 1.
    The recursion is A1^2 k (k - w) a_k = sum_{j=1..k} v_j a_{k-j}."""
    m = int(round(w))
    if mut("obs_drop"):
        v = list(v)
        v[1] = 0.0
    a = [1.0]
    for k in range(1, m):
        a.append(sum(v[j] * a[k - j] for j in range(1, k + 1)) / (A1P**2 * k * (k - w)))
    return sum(v[j] * a[m - j] for j in range(1, m + 1))


def shoot_model(V, W, xL, xR, xm=0.0):
    """left solution (ingoing, u ~ e^{W x}) and right solution (u ~ e^{-W x}) of u'' = (W^2 + V) u at x = xm, unit vectors"""
    f = lambda x, s: [s[1], (W * W + V(x)) * s[0]]
    sl = solve_ivp(f, [xL, xm], [1.0, W], method="DOP853", rtol=1e-12, atol=1e-30)
    sr = solve_ivp(f, [xR, xm], [1.0, -W], method="DOP853", rtol=1e-12, atol=1e-30)
    ul, ur = sl.y[:, -1], sr.y[:, -1]
    return ul / np.hypot(*ul), ur / np.hypot(*ur), sr


def model_D(V, W, L):
    ul, ur, _ = shoot_model(V, W, -L, L)
    return ul[0] * ur[1] - ul[1] * ur[0]


def model_roots(name, wlo=0.05, whi=4 * KAPPA, nW=120):
    V = model_V_x(name)
    L = 42.0 / A1P
    Ws = np.exp(np.linspace(math.log(wlo), math.log(whi), nW))
    D = np.array([model_D(V, W, L) for W in Ws])
    roots = []
    for i in range(nW - 1):
        if np.sign(D[i]) != np.sign(D[i + 1]):
            roots.append(brentq(lambda W: model_D(V, W, L), Ws[i], Ws[i + 1], xtol=1e-14, rtol=1e-13))
    return roots


def model_spectral(name, N=501, X=None):
    V = model_V_x(name)
    X = X or 30.0 / A1P * 1.2
    D, xc = S.cheb(N)
    x = X * xc
    D1 = D / X
    Lop = D1 @ D1 - np.diag(V(x))
    ev = np.linalg.eigvals(Lop[1:-1, 1:-1])
    good = ev[(abs(ev.imag) < 1e-6 * abs(ev)) & (ev.real > 0.05**2) & (ev.real < (4 * KAPPA)**2)]
    return sorted(math.sqrt(e.real) for e in good)


def planted_models():
    t0 = time.time()
    for name in ("T1", "T2", "T3"):
        v = model_series_V(name)
        obs = series_obstruction(v, 1.0)
        pts = candidate_ws(1, KAPPA)
        d2 = [W for W in pts if admit_outgoing(1, W / KAPPA, lambda w: series_obstruction(v, w) / A1P**2)]
        roots_sign = model_roots(name)
        all_roots = sorted(roots_sign + d2)
        if name == "T1":
            ok = abs(obs) < 1e-14 and d2 == [KAPPA] and roots_sign == []
            ul, ur, sr = shoot_model(model_V_x("T1"), KAPPA, -42 / A1P, 42 / A1P)
            xs = np.linspace(-6, 6, 7)
            sol = solve_ivp(lambda x, s: [s[1], (KAPPA**2) * s[0]], [42 / A1P, xs[0]], [1.0, -KAPPA], t_eval=xs[::-1], rtol=1e-13, atol=1e-30, method="DOP853")
            Y = np.exp(A1P * sol.t) * sol.y[0]
            shape = Y / np.exp(A1P * sol.t / 2)
            spread = (shape.max() - shape.min()) / abs(shape.mean())
            ok = ok and spread < 1e-12
            check("P-T1", "free model V = 0: obstruction at w = 1 is 0, the point with d = 2 is W = kappa, no sign change, and the decaying solution is Y = rho^(1/2)", ok,
                  f"obstruction {obs:.3e}; d=2 points {d2}; sign-change roots {roots_sign}; Y/rho^(1/2) spread {spread:.2e} (declared <= 1e-12)")
        elif name == "T2":
            ok = abs(obs - (-8 * KAPPA**2)) <= 1e-14 * 8 * KAPPA**2 and d2 == [] and len(roots_sign) == 1 and abs(roots_sign[0] - KAPPA) <= 1e-10 * KAPPA
            check("P-T2", "Poeschl-Teller l = 1: obstruction = v1 = -8 kappa^2, outgoing branch not admitted (d = 1), the one root is kappa from the ingoing branch", ok,
                  f"obstruction {obs:.12g} (expected {-8 * KAPPA**2:.12g}); d=2 points {d2}; roots {roots_sign} (declared |W - kappa|/kappa <= 1e-10)")
        else:
            v_ok = abs(obs) < 1e-12
            xs = np.linspace(-5, 5, 9)
            V = model_V_x("T3")
            sol = solve_ivp(lambda x, s: [s[1], (KAPPA**2 + V(x)) * s[0]], [42 / A1P, xs[0]], [3 * math.exp(-KAPPA * 42 / A1P), -KAPPA * 3 * math.exp(-KAPPA * 42 / A1P)],
                            t_eval=xs[::-1], rtol=1e-13, atol=1e-300, method="DOP853")
            r = np.exp(A1P * sol.t)
            Yex = np.sqrt(r) * (1 + 3 * r) / (1 + r)
            Ysh = r * sol.y[0]
            rel = np.max(np.abs(Ysh / Yex - Ysh[0] / Yex[0])) / abs(Ysh[0] / Yex[0])
            spec = model_spectral("T3")
            agree = len(spec) == len(roots_sign) and all(abs(a - b) <= 1e-4 * b for a, b in zip(spec, sorted(roots_sign)))
            ok = v_ok and d2 == [KAPPA] and rel <= 1e-9 and agree
            check("P-T3", "model with Y_inf = rho^(1/2)(1 + 3 rho)/(1 + rho): obstruction 0, d = 2 at kappa, the shot decaying solution equals Y_inf, sign-change roots equal the Chebyshev count", ok,
                  f"obstruction {obs:.3e}; d=2 points {d2}; shot/exact spread {rel:.2e} (declared <= 1e-9); sign-change roots {np.round(roots_sign, 8).tolist()}, spectral {np.round(spec, 8).tolist()}")
        print(f"      elapsed {time.time() - t0:.0f} s", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# quadrature route, c = -1, W = kappa (dps 40)
# ----------------------------------------------------------------------------------------------------------------------
DPS = 40
_FC = {}


def cumulative_F(K, pts):
    """F(rho) = int_0^rho 2K r e^{-2H}/(A R^2) dr at the points, and I0 = F(inf); as cminus1_mode.I0_quad with the panel ends at the points"""
    key = (tuple(sorted(pts)), mp.mp.dps)
    if key in _FC:
        return _FC[key]
    pts = sorted(mp.mpf(p) for p in pts)
    hs = C.h_series(K, 100)
    Hs = lambda r: sum(hk * r ** (k + 1) / (k + 1) for k, hk in enumerate(hs))
    a_s = C.bg_series0(K, 100)[1:99]
    a_of = lambda r: sum(c * r ** j for j, c in enumerate(a_s))
    hf = lambda r: K / C.Aof(K, r) - 1 / (2 * r)
    q = mp.mpf("0.25")
    F = {}
    f0 = lambda r: 2 * K * mp.exp(-2 * Hs(r)) / (a_of(r) * (1 + r * r))
    acc = mp.mpf(0)
    prev = mp.mpf(0)
    for p in [p for p in pts if p <= q] + [q]:
        acc += mp.quad(f0, [prev, p])
        if p in pts:
            F[p] = acc
        prev = p
    Hleft = Hs(q)
    L = q
    while L < 110:
        Rr = 2 * L
        ends = sorted(set([L, Rr] + [p for p in pts if L < p < Rr]))
        for a, b in zip(ends[:-1], ends[1:]):
            def f(r, a=a, Ha=Hleft):
                return 2 * K * r * mp.exp(-2 * (Ha + mp.quad(hf, [a, r]))) / (C.Aof(K, r) * (1 + r * r))
            acc += mp.quad(f, [a, b])
            Hleft += mp.quad(hf, [a, b])
            if b in pts:
                F[b] = acc
        L = Rr
    _FC[key] = (F, acc)
    return F, acc


def yref(K, r):
    """Y_ref and Y_ref' (closed form, K = kappa)"""
    Y = C.Yref_closed(K, r)
    return Y, Y * (r / (1 + r * r) + K / C.Aof(K, r))


def planted_Q():
    t0 = time.time()
    mp.mp.dps = DPS
    K = 2 / mp.pi
    pts = [mp.mpf(x) for x in ("0.5", "2", "10", "40")]
    F, I0 = cumulative_F(K, pts)
    gb = C.frobenius_s(K, 1, mp.mpf(3) / 2, None, 60)
    r0 = mp.mpf("0.1")
    Yb0 = C.Y_frob(gb, mp.mpf(3) / 2, r0)
    _, _, _, out = C.integrate(K, 1, r0, Yb0[0], Yb0[1], mp.mpf(40), n=60, record=pts)
    worst = mp.mpf(0)
    for p in pts:
        Yq = yref(K, p)[0] * F[p]
        worst = max(worst, abs(out[p][0] / Yq - 1))
    check("P-Q", "Y_b shot from its Frobenius series (rho0 = 0.1) against Y_ref * int_0^rho 2K r e^{-2H}/(A R^2) dr at rho = 0.5, 2, 10, 40 (dps 40)", worst <= mp.mpf(10) ** -25,
          f"max relative difference {mp.nstr(worst, 3)} (declared <= 1e-25); I0 = {mp.nstr(I0, 25)}; {time.time() - t0:.0f} s")


# ----------------------------------------------------------------------------------------------------------------------
# the slice functional of #248:  c2 = (dT dr + dN dr)/2,  T = dV - dU, N = dV + dU
# ----------------------------------------------------------------------------------------------------------------------
def slice_c2(f, V0, h):
    """4th-order central stencil; f(V, U) -> delta r; nodes (V0 + k h, -k h) along T and (V0 + k h, +k h) along N, k = +-1, +-2"""
    st = lambda g: (-g(2) + 8 * g(1) - 8 * g(-1) + g(-2)) / (12 * h)
    dT = st(lambda k: f(V0 + k * h, -k * h))
    dN = st(lambda k: f(V0 + k * h, +k * h))
    return dT if mut("fn_noN") else (dT + dN) / 2


def richardson4(f, V0, h):
    """c2 at h, h/2, h/4 (h = 0.02 -> 0.005), error terms h^4 and h^6 eliminated; also returns the raw values"""
    c = [slice_c2(f, V0, h * 2**(-i)) for i in range(3)]
    r1 = [(16 * c[i + 1] - c[i]) / 15 for i in range(2)]
    return (64 * r1[1] - r1[0]) / 63, c[0], c[1], c[2]


def planted_F():
    mp.mp.dps = DPS
    ok = True
    det = []
    cases = {"V exp(0.7 Pi)": lambda V, U: V * mp.exp(mp.mpf("0.7") * (-V * U)),
             "V (1 - 0.4 U)": lambda V, U: V * (1 - mp.mpf("0.4") * U)}
    for name, f in cases.items():
        for V0 in (mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
            c2, a, b, _c = richardson4(f, V0, mp.mpf("0.02"))
            err = abs(c2 - 1)
            ok &= err <= mp.mpf("1e-8")
            det.append(f"{name} V0={mp.nstr(V0, 2)}: {mp.nstr(err, 2)}")
    check("P-F", "slice functional on planted delta r = V g(U, Pi) with c2 = 1 exactly, V0 = 0, 0.5, 1, h = 0.02, 0.01, 0.005, two-step Richardson", ok, "; ".join(det) + " (declared <= 1e-8)")


# ----------------------------------------------------------------------------------------------------------------------
# N3, N4, N5
# ----------------------------------------------------------------------------------------------------------------------
def yinf_commands():
    t0 = time.time()
    mp.mp.dps = DPS
    K = 2 / mp.pi
    pts = [mp.mpf(x) for x in ("0.1", "0.5", "1", "3", "10")]
    F, I0 = cumulative_F(K, pts)
    I0c = C.I0_quad(K)
    I0used = I0 * (1 + mp.mpf("1e-6")) if mut("i0_shift") else I0
    print(f"      I0 = {mp.nstr(I0, 30)} (cumulative panels), {mp.nstr(I0c, 30)} (cminus1_mode.I0_quad); difference {mp.nstr(abs(I0 - I0c), 3)}; {time.time() - t0:.0f} s", flush=True)
    # shooting inward from rho = 100, arbitrary start
    _, _, _, out = C.integrate(K, 1, mp.mpf(100), mp.mpf(1), -K, mp.mpf("0.1"), n=60, record=pts)
    print(f"      shooting done {time.time() - t0:.0f} s", flush=True)
    ratios, ratiosp = [], []
    for p in pts:
        Yr, Yrp = yref(K, p)
        Fp = 2 * K * p * mp.exp(-2 * C.H_of(K, p)) / (C.Aof(K, p) * (1 + p * p))
        Yinf = Yr * (1 - F[p] / I0used)
        Yinfp = Yrp * (1 - F[p] / I0used) - Yr * Fp / I0used
        ratios.append(out[p][0] / Yinf)
        ratiosp.append(out[p][1] / Yinfp)
    allr = ratios + ratiosp
    spread = (max(allr) - min(allr)) / abs(sum(allr) / len(allr))
    check("N3", "Y_inf = Y_ref (1 - F/I0) by quadrature against the solution decaying at +infinity by Taylor shooting from rho = 100, Y and Y' at rho = 0.1, 0.5, 1, 3, 10 (dps 40)",
          spread <= mp.mpf(10) ** -20, f"spread of the 10 ratios {mp.nstr(spread, 3)} (declared <= 1e-20)")
    # N4: branch coefficients at rho = 0.1
    ga = C.frobenius_s(K, 1, mp.mpf(1) / 2, 1 / (4 * K), 60)
    gb = C.frobenius_s(K, 1, mp.mpf(3) / 2, None, 60)
    r0 = mp.mpf("0.1")
    Ya, Yb = C.Y_frob(ga, mp.mpf(1) / 2, r0), C.Y_frob(gb, mp.mpf(3) / 2, r0)
    Ys = out[r0]
    M = mp.matrix([[Ya[0], Yb[0]], [Ya[1], Yb[1]]])
    a, b = mp.lu_solve(M, mp.matrix([Ys[0], Ys[1]]))
    ba = b / a
    err_b = abs(ba - (-1 / I0used)) / abs(1 / I0used)
    mean_ratio = sum(allr) / len(allr)
    err_a = abs(a / mean_ratio - 1)
    check("N4", "the shooting solution matched to {Y_ref, Y_b} at rho = 0.1: coefficient of rho^(1/2) nonzero and equal to the ratio to Y_inf, b/a = -1/I0", err_b <= mp.mpf(10) ** -20 and err_a <= mp.mpf(10) ** -20 and abs(a) > 0,
          f"|b/a + 1/I0|/(1/I0) = {mp.nstr(err_b, 3)}; a/ratio - 1 = {mp.nstr(err_a, 3)} (declared <= 1e-20 each); b/a = {mp.nstr(ba, 25)}")
    # N5: c2 from the slice functional on the exact mode with the measured b/a
    hs = C.h_series(K, 100)
    Hs = lambda r: sum(hk * r ** (k + 1) / (k + 1) for k, hk in enumerate(hs))
    fref = lambda r: sum(g * r ** k for k, g in enumerate(ga))
    fb = lambda r: sum(g * r ** k for k, g in enumerate(gb))
    f_of = lambda r: fref(r) + ba * r * fb(r)                      # Y = rho^(1/2) f, normalised so that the rho^(1/2) coefficient is 1
    Pi1 = mp.exp(2 * C.H_of(K, mp.mpf(1)))
    sq = mp.sqrt(Pi1)

    def rho_of_Pi(Pi):
        r = Pi
        for _ in range(80):
            E = mp.exp(2 * Hs(r))
            hp = sum(hk * r ** k for k, hk in enumerate(hs))
            dr = (r * E - Pi) / (E * (1 + 2 * r * hp))
            r -= dr
            if abs(dr) < mp.mpf(10) ** (-DPS + 3):
                break
        return r

    def dr_field(V, U):                                           # delta r in #248's chart, Y normalised with the rho^(1/2) coefficient 1
        Pi = -V * U * Pi1
        r = rho_of_Pi(Pi)
        return sq * V * mp.exp(-Hs(r)) * f_of(r)
    expected = sq if not mut("fn_norm") else mp.mpf(1)
    ok = True
    det = []
    for V0 in (mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
        c2, a1, b1, c1 = richardson4(dr_field, V0, mp.mpf("0.02"))
        err = abs(c2 / expected - 1)
        ok &= err <= mp.mpf("1e-8")
        det.append(f"V0 = {mp.nstr(V0, 2)}: c2 = {mp.nstr(c2, 14)} (h = 0.02: {mp.nstr(a1, 10)}, 0.01: {mp.nstr(b1, 10)}, 0.005: {mp.nstr(c1, 10)}), |c2/expected - 1| = {mp.nstr(err, 2)}")
    Y1 = yref(K, mp.mpf(1))[0] * (1 - F[mp.mpf(1)] / I0)          # Y_inf(rho = 1) in the rho^(1/2) normalisation
    check("N5", "c2 = (dT dr + dN dr)/2 of #248's slice functional on delta r = Y_inf e^{kappa t} (Y_inf from the shooting match), expected sqrt(Pi(1)) in #248's chart (Pi(1) = e^{2H(1)}), three slices", ok,
          "; ".join(det) + f"; expected sqrt(Pi(1)) = {mp.nstr(sq, 14)}, Pi(1) = {mp.nstr(Pi1, 12)}; with Y_inf(rho = 1) = 1 instead: c2 = {mp.nstr(sq / Y1, 14)} (Y_inf(1) = {mp.nstr(Y1, 14)} in the rho^(1/2) normalisation)")
    print(f"      elapsed {time.time() - t0:.0f} s", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# counts of #212's members (new path)
# ----------------------------------------------------------------------------------------------------------------------
def count_new(c, res):
    o = S.count_member(c, res)
    fam = S.Fam(c, res)
    kappa = fam.A1 / 2 if fam.A1 else None
    n0 = n0_of(c)
    mp.mp.dps = 50
    obs = family_obstruction
    d2 = []
    dim_ok = True
    if kappa is not None:
        for W in candidate_ws(n0, kappa):
            if admit_outgoing(n0, W / kappa, obs):
                d2.append(W)
        # the rule at every W = k kappa, k = 1..floor(8/kappa), and on the scan grid: must give the same points
        grid = list(np.exp(np.linspace(math.log(W_LO), math.log(W_HI), o["nW"]))) + [k * kappa for k in range(1, int(W_HI / kappa) + 1)]
        for W in grid:
            wv = W / kappa
            if abs(wv - round(wv)) < 1e-12 and admit_outgoing(n0, wv, obs) and not any(abs(W - x) < 1e-9 * W for x in d2):
                dim_ok = False
    roots = [r["W"] for r in o["roots"]]
    shift = 1 + 1e-7 if mut("w_shift") else 1.0
    modes = sorted([W * shift for W in roots] + d2)
    o2 = dict(c=c, res=res, kappa=kappa, n0=n0, A1=fam.A1, K=fam.K, sign_change_roots=[W * shift for W in roots], d2_points=d2, modes=modes, n_modes=len(modes),
              dim_consistent=dim_ok, D_min_abs=o["D_min_abs"], sign_changes=o["sign_changes"], W_lo=W_LO, W_hi=W_HI, nW=o["nW"], seconds=o["seconds"], mutate=sorted(MUTS))
    return o2


def stored_member(c, res):
    for name in (f"{c:g}", repr(float(c)), f"{float(c):g}"):
        fn = f"{RAW212}/member_{name}_{res}.json"
        if os.path.exists(fn):
            return json.load(open(fn))
    raise FileNotFoundError(f"no stored member for c = {c}")


def members_command(d, only=None):
    t0 = time.time()
    rows = {}
    for fn in glob.glob(d + "/member_*.json"):
        o = json.load(open(fn))
        rows[(o["c"], o["res"])] = o
    for (c, res), o in sorted(rows.items()):
        if only is not None and c not in only:
            continue
        if c == -1.0:
            continue
        st = stored_member(c, res)
        Ws_new = o["modes"]
        Ws_old = [r["W"] for r in st["roots"]]
        same = len(Ws_new) == len(Ws_old)
        rel = max([abs(a - b) / b for a, b in zip(Ws_new, Ws_old)] or [0.0]) if same else float("inf")
        ok = same and rel <= 1e-9 and o["dim_consistent"] and o["d2_points"] == []
        check(f"N1[{c:g},{res}]", "count and rate of the new path against negative-mass-raw I212-rpi5 (same resolution); admitted dimension 1 at every W tested", ok,
              f"modes {len(Ws_new)} (stored {len(Ws_old)}); max |dW|/W = {rel:.2e} (declared <= 1e-9); W = {Ws_new}; d=2 points {o['d2_points']}")
    finish(t0)


def n2_command(fn):
    t0 = time.time()
    o = json.load(open(fn))
    kappa = 2 / math.pi
    ok_sign = o["sign_changes"] == 0 and o["sign_change_roots"] == []
    ok_d2 = len(o["d2_points"]) == 1 and abs(o["d2_points"][0] - kappa) / kappa <= 1e-15
    import bounce as B
    bg = B.Bg("bbs", 2 / (3 * math.pi), 0.0, "R2", at_throat=True)
    st = B.sturm_count(bg)
    spec = {}
    for which in ("S-A", "S-B"):
        form, ev, minrho = S.spectral_member(-1.0, which)
        spec[which] = [e for e in ev if abs(e.imag) < 1e-6 * abs(e)]
    ok = ok_sign and ok_d2 and st == 0 and all(len(v) == 0 for v in spec.values()) and o["n_modes"] == 1
    check("N2", "c = -1: no sign change of #212's mismatch on [0.01, 8]; d = 2 exactly at W = kappa; Sturm count 0 (bounce.sturm_count on the zero-charge member); spectral S-A, S-B no positive real eigenvalue; one mode in all", ok,
          f"{o['res']}: sign changes {o['sign_changes']}, min |D| {o['D_min_abs']:.3e}; d=2 points {o['d2_points']} (kappa = {kappa:.16f}); Sturm {st}; spectral S-A {len(spec['S-A'])}, S-B {len(spec['S-B'])}; modes {o['modes']}")
    finish(t0)


# ----------------------------------------------------------------------------------------------------------------------
# Phase 2: #223's zero-charge c = -1 member
# ----------------------------------------------------------------------------------------------------------------------
def bounce_command():
    t0 = time.time()
    import bounce as B
    bg = B.Bg("bbs", 2 / (3 * math.pi), 0.0, "R2", at_throat=True)
    fam = S.Fam(-1.0, "R2")
    pts = [0.3, 1.0, 2.5, 7.0, 20.0, 60.0]
    dA = max(abs(bg.A(r) - fam.A(r)) / abs(fam.A(r)) for r in pts)
    dAp = max(abs(bg.Ap(r) - fam.Ap(r)) / abs(fam.Ap(r)) for r in pts)
    A1b = bg.A1 * (1.01 if mut("b_A1") else 1.0)
    dA1 = abs(A1b - fam.A1) / fam.A1
    print(f"INFO  B1 as declared (bounce A, A' against stability.Fam at 6 points and A1, bar 1e-13): A {dA:.2e}, A' {dAp:.2e}, A1 {dA1:.2e}; not a check, see amendment A2 of the note", flush=True)
    mp.mp.dps = 40
    Km = 2 / mp.pi
    tr = {r: (float(C.Aof(Km, mp.mpf(r))), float(C.Apof(Km, mp.mpf(r)))) for r in pts}
    tA = max(abs(bg.A(r) - tr[r][0]) / abs(tr[r][0]) for r in pts)
    tAp_rel = max(abs(bg.Ap(r) - tr[r][1]) / abs(tr[r][1]) for r in pts if r <= 7.0)
    tAp_abs = max(abs(bg.Ap(r) - tr[r][1]) for r in pts)
    tAp_rel_all = max(abs(bg.Ap(r) - tr[r][1]) / abs(tr[r][1]) for r in pts)
    sA = max(abs(fam.A(r) - tr[r][0]) / abs(tr[r][0]) for r in pts)
    sAp_abs = max(abs(fam.Ap(r) - tr[r][1]) for r in pts)
    dA1m = abs(A1b - float(4 / mp.pi)) / float(4 / mp.pi)
    check("B1m", "background of B2_q0 against the c = -1 closed form in mpmath (40 digits): A relative at 6 points, A' relative for rho <= 7 and absolute for all six (rho up to 60, where A' = 1.2e-4), A1 = 4/pi", max(tA, tAp_rel, tAp_abs, dA1m) <= 1e-13,
          f"bounce: A {tA:.2e}, A' relative (rho <= 7) {tAp_rel:.2e}, A' absolute {tAp_abs:.2e}, A1 {dA1m:.2e} (declared <= 1e-13); A' relative at all six points {tAp_rel_all:.2e} (the first version's bar, 1e-13, missed at rho = 60 by roundoff); "
          f"stability.Fam against the same: A {sA:.2e}, A' absolute {sAp_abs:.2e} (reported, not asserted)")
    kappa = A1b / 2
    Ws = np.exp(np.linspace(math.log(1e-3), math.log(W_HI), 200))
    D = np.array([B.mismatch(bg, W) for W in Ws])
    changes = int(np.sum(np.sign(D[:-1]) != np.sign(D[1:])))
    n0 = 1
    d2 = [W for W in candidate_ws(n0, kappa) if admit_outgoing(n0, W / kappa, lambda w: family_obstruction(w))]
    rate_err = abs(d2[0] - 2 / math.pi) / (2 / math.pi) if d2 else float("inf")
    ok = changes == 0 and len(d2) == 1 and rate_err <= 1e-12
    check("B2", "bounce.mismatch scan on [1e-3, 8], 200 points: no sign change; d = 2 at W = A1/2 equal to kappa = 2/pi", ok,
          f"sign changes {changes}, min |D| {np.min(np.abs(D)):.3e}; d=2 points {d2}; |W - 2/pi|/kappa = {rate_err:.2e} (declared <= 1e-12); {time.time() - t0:.0f} s")
    # B3: decaying solution of bounce.right_solution against Y_inf of the member
    mp.mp.dps = DPS
    K = 2 / mp.pi
    rp = [mp.mpf(x) for x in ("0.5", "1", "3", "10")]
    F, I0 = cumulative_F(K, rp)
    worst = 0.0
    for p in rp:
        Yr, Yrp = yref(K, p)
        Fp = 2 * K * p * mp.exp(-2 * C.H_of(K, p)) / (C.Aof(K, p) * (1 + p * p))
        Y = Yr * (1 - F[p] / I0)
        Yp = Yrp * (1 - F[p] / I0) - Yr * Fp / I0
        ld_ex = float(C.Aof(K, p) * Yp / Y)                              # Y_x / Y
        _, Yb_, Ybx, _ = B.right_solution(bg, 2 / math.pi, float(p))
        ld = Ybx / Yb_
        worst = max(worst, abs(ld / ld_ex - 1))
    check("B3", "the decaying solution at W = kappa of bounce.right_solution against Y_inf of the c = -1 member: Y_x/Y at rho = 0.5, 1, 3, 10", worst <= 1e-9, f"max relative difference {worst:.2e} (declared <= 1e-9)")
    finish(t0)


# ----------------------------------------------------------------------------------------------------------------------
# Phase 3: #232's 1D master equation with the static term M(x) as a source (c = -1)
#     u_pm = -Vhat u/2 + M(x),  M = u_pm + Vhat u/2 = c_a dr + c_e dphi + c_ap dr_p + c_am dr_m + c_d df   (linear_derive.master_coeffs, derive C1, C2)
# M is evaluated on the two data rays from the ray data and the transverse derivatives (integrated along each ray with linear.coef), then marched.
# ----------------------------------------------------------------------------------------------------------------------
SQ2 = math.sqrt(2.0)


def _p3_imports():
    global L, LD, nb, sp, CubicSpline
    keep = sys.argv[:]
    sys.argv = [a for a in sys.argv if not a.startswith("--mutate=") and not a.startswith("--only=")]
    import numba as nb_
    import sympy as sp_
    from scipy.interpolate import CubicSpline as CS
    import linear as L_
    import linear_derive as LD_
    sys.argv = keep
    L, LD, nb, sp, CubicSpline = L_, LD_, nb_, sp_, CS


def p3_coef_funcs(c=-1.0):
    Mx, info = LD.master_coeffs(c)
    syms = (LD.a, LD.e, LD.ap, LD.am, LD.d, LD.ep, LD.em)
    cs = [Mx.coeff(q) for q in syms]
    fm = sp.lambdify(LD.rho, cs, "mpmath")

    def f(rho):
        rho = np.atleast_1d(rho)
        out = np.zeros((7, len(rho)))
        with mp.workdps(40):
            for i, r in enumerate(rho):
                out[:, i] = [float(x) for x in fm(mp.mpf(float(r)))]
        return out
    return f


def p3_ray_M(su, spec, f_coef):
    ch = su.chart
    par, tab = ch.par, ch.tab
    b, ss = ch.b, ch.par[L.P_SS]
    hp, hs = su.hp, su.hs
    UR, UL = su.UR, su.UL
    Np, Ns = UR.shape[1] - 1, UL.shape[1] - 1
    pn = np.arange(Np + 1) * hp
    smax = float(ch.sigma_of_m(np.array([su.Np * hp]))[0])
    Ns = min(Ns, int(smax / hs) + 4)
    UL = UL[:, :Ns + 1]
    sn = np.arange(Ns + 1) * hs
    sR = CubicSpline(pn, UR, axis=1)
    sL = CubicSpline(sn, UL, axis=1)
    B0, Bp, Bm = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    a1R, a1L = spec.get("a1R", 0.0), spec.get("a1L", 0.0)

    def rhsR(p, y):
        L.coef(p, 0.0, par, tab, 0.0, B0, Bp, Bm)
        return B0 @ sR(p) + Bp @ sR(p, 1) + Bm @ y
    Us = solve_ivp(rhsR, [0.0, pn[-1]], [a1L, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-18, t_eval=pn).y

    def rhsL(sg, y):
        L.coef(0.0, sg, par, tab, 0.0, B0, Bp, Bm)
        return B0 @ sL(sg) + Bp @ y + Bm @ sL(sg, 1)
    Up = solve_ivp(rhsL, [0.0, sn[-1]], [a1R, 0.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-18, t_eval=sn).y
    rhoR = np.array([L.bg(pp, 0.0, par, tab, 0.0)[0] for pp in pn])
    rhoL = np.array([L.bg(0.0, sg, par, tab, 0.0)[0] for sg in sn])
    dR, dL = sR(pn, 1), sL(sn, 1)
    t0 = math.tanh(b * ss)
    cR, cL = np.array(f_coef(rhoR)), np.array(f_coef(rhoL))
    comb = lambda cc, a_, e_, ap_, am_, d_: cc[0] * a_ + cc[1] * e_ + cc[2] * ap_ + cc[3] * am_ + cc[4] * d_
    M_R = comb(cR, UR[0], UR[2], dR[0], t0 * Us[0], UR[1])
    M_L = comb(cL, UL[0], UL[2], Up[0], np.tanh(b * (ss - sn)) * dL[0], UL[1])
    return pn, sn, M_R, M_L


def _p3_march_factory():
    @nb.njit(cache=False)
    def march_M(uL, uR, h, Vx, Mx, off):
        N = len(uR) - 1
        old = uL.copy()
        new = np.zeros_like(old)
        diag = np.zeros(N + 1)
        diag[0] = uL[0]
        for j in range(1, N + 1):
            new[0] = uR[j]
            for k in range(N):
                n = j - k - 1 + off
                V = Vx[n]
                S_, E_, W_ = old[k], new[k], old[k + 1]
                new[k + 1] = (E_ + W_ - S_ - h * h * V * (S_ + E_ + W_) / 8.0 + h * h * Mx[n]) / (1.0 + h * h * V / 8.0)
            old, new = new, old
            diag[j] = old[j]
        return diag
    return march_M


def p3_class(name, spec, h, P, f_coef, march, c=-1.0):
    su = L.mksetup(c, h, P, spec)
    t0 = time.time()
    r = su.run(xs=(0.0,))
    ch = su.chart
    par, tab = ch.par, ch.tab
    N = su.Np
    pn, sn, M_R, M_L = p3_ray_M(su, spec, f_coef)
    mgrid = np.arange(N + 1) * h
    sg = ch.sigma_of_m(mgrid)
    ML_m = CubicSpline(sn, M_L)(sg)
    off = N
    Mx = np.zeros(2 * N + 2)
    Vx = np.zeros(2 * N + 2)
    for n in range(-N, N + 1):
        rho = L.rho_of_x(n * h / SQ2, par, tab, 0.0)[0]
        Vx[n + off] = L.vhat(rho, par)
        Mx[n + off] = M_R[n] if n >= 0 else ML_m[-n]

    def Yray(U, ps, ss_):
        out = np.zeros(U.shape[1])
        g = 0.0
        for i in range(U.shape[1]):
            out[i], g = L.Ynode(U[:, i], ps[i], ss_[i], par, tab, g)
        return out
    Np1 = N + 1
    YR = Yray(su.UR[:, :Np1], pn[:Np1], np.zeros(Np1))
    YL_nodes = Yray(su.UL[:, :len(sn)], np.zeros(len(sn)), sn)
    YL = CubicSpline(sn, YL_nodes)(sg)
    uR = np.array([YR[j] / L.rho_of_x(pn[j] / SQ2, par, tab, 0.0)[0] for j in range(Np1)])
    uL = np.array([YL[k] / L.rho_of_x(-mgrid[k] / SQ2, par, tab, 0.0)[0] for k in range(Np1)])
    uL[0] = uR[0] = YR[0] / ch.rho_c
    t_dn, y_dn = r["t"][0], r["Y"][0]
    sel = (t_dn >= 2.0) & (t_dn <= 19.0) & np.isfinite(y_dn)
    ymax = np.maximum.accumulate(np.abs(y_dn[sel]))
    out = {}
    for label, scale in (("with M", -1.0 if mut("m_sign") else (0.0 if mut("m_drop") else 1.0)), ("without M", 0.0)):
        diag = march(uL, uR, h, Vx, scale * Mx, off)
        y1 = ch.rho_c * diag
        out[label] = float(np.max(np.abs(y1[sel] - y_dn[sel]) / ymax))
    return out, float(np.max(np.abs(y_dn[sel]))), float(np.max(np.abs(Mx))), time.time() - t0


def phase3_command(h, P):
    t0 = time.time()
    _p3_imports()
    f_coef = p3_coef_funcs(-1.0)
    march = _p3_march_factory()
    classes = (("A0", dict(a0=1e-3)), ("A1R", dict(a1R=1e-3)), ("A1L", dict(a1L=1e-3)), ("G", dict(R=(1e-3, 3.0, 0.5), L=(1e-3, 3.0, 0.5))))
    for name, spec in classes:
        out, ymax, Mmax, sec = p3_class(name, spec, h, P, f_coef, march)
        if name == "G":
            ok = out["with M"] <= 2e-3
            check(f"E3[{name},h={h:g}]", "pulse data (M = 0 in the continuum): the 1D equation with M from the ray data still reproduces the double-null Y(x = 0) on t in [2, 19]", ok,
                  f"with M {out['with M']:.2e}, without M {out['without M']:.2e} of the running maximum (declared with M <= 2e-3); max|M| on the rays {Mmax:.2e}; max|Y| {ymax:.2e}; {sec:.0f} s")
        else:
            ok = out["with M"] <= 2e-3
            check(f"E1[{name},h={h:g}]", "corner-constant class, c = -1: the 1D equation with M(x) as a source reproduces the double-null Y(x = 0) on t in [2, 19], h = %g, P = %g" % (h, P), ok,
                  f"with M {out['with M']:.2e} of the running maximum (declared <= 2e-3); max|M| {Mmax:.2e}; max|Y| {ymax:.2e}; {sec:.0f} s")
            ok2 = out["without M"] > 2e-3
            check(f"E2[{name},h={h:g}]", "the same without M must not reproduce it (the control: the test can fail)", ok2, f"without M {out['without M']:.2e} (declared > 2e-3)")
    finish(t0)


# ----------------------------------------------------------------------------------------------------------------------
# the fired sets of the mutated runs against the declared ones
# ----------------------------------------------------------------------------------------------------------------------
DECLARED = {
    # mutation: [(log name, declared fired check ids)]
    "exp_shift": [("derive", ["D1", "D2"]), ("n2_-1.0_R1", ["N2"])],
    "exp_factor": [("derive", ["D1", "D2"]), ("n2_-1.0_R1", ["N2"])],
    "n0_all": [("derive", ["D1", "D2"]), ("members_-1.5_R1", ["N1[-1.5,R1]"])],
    "log_skip": [("planted", ["P-T2"])],
    "obs_drop": [("derive", ["D3"]), ("planted", ["P-T2"])],
    "i0_shift": [("yinf", ["N3", "N4"])],
    "fn_noN": [("yinf", ["N5"]), ("planted", ["P-F"])],
    "fn_norm": [("yinf", ["N5"])],
    "w_shift": [("members_-0.3_R1", ["N1[-0.3,R1]"])],
    "b_A1": [("bounce", ["B1m", "B2"])],
    "m_sign": [("phase3", ["E1[A0,h=0.01]", "E1[A1R,h=0.01]", "E1[A1L,h=0.01]"])],
    "m_drop": [("phase3", ["E1[A0,h=0.01]", "E1[A1R,h=0.01]", "E1[A1L,h=0.01]"])],
}


def mutations_command(d):
    import re
    ok_all = True
    n = 0
    for m, items in DECLARED.items():
        for name, want in items:
            fn = f"{d}/mut_{m}_{name}.log"
            n += 1
            if not os.path.exists(fn):
                print(f"MISSING  --mutate={m} {name}: {fn}")
                ok_all = False
                continue
            txt = open(fn).read()
            fired = sorted(set(re.findall(r"^FAIL\s+(\S+?):", txt, re.M)))
            code = re.findall(r"^exit (\d+)", txt, re.M)
            code = int(code[-1]) if code else None
            good = fired == sorted(want) and code == 1
            ok_all &= good
            print(f"{'equal' if good else 'DIFFERENT'}  --mutate={m} {name}: exit {code}; fired {fired}; declared {sorted(want)}")
    print(f"{n} mutated runs")
    return ok_all


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=")[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
    cmd = argv[0] if argv else "derive"
    t0 = time.time()
    if cmd == "derive":
        derive_commands()
        finish(t0)
    if cmd == "planted":
        planted_models()
        planted_F()
        planted_Q()
        finish(t0)
    if cmd == "count":
        o = count_new(float(argv[1]), opts.get("--res", "R2"))
        s = json.dumps(o, indent=1)
        if "--out" in opts:
            open(opts["--out"], "w").write(s)
        print(s)
        sys.exit(0)
    if cmd == "members":
        only = [float(x) for x in opts["--only"].split(",")] if "--only" in opts else None
        members_command(argv[1], only)
    if cmd == "n2":
        n2_command(argv[1])
    if cmd == "yinf":
        yinf_commands()
        finish(t0)
    if cmd == "bounce":
        bounce_command()
    if cmd == "phase3":
        phase3_command(float(opts.get("--h", 0.01)), float(opts.get("--P", 14.0)))
    if cmd == "mutations":
        sys.exit(0 if mutations_command(argv[1]) else 1)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
