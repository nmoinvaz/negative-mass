#!/usr/bin/env python3
"""Independent review of #418's hand step for Theorem E (#488).

Checks the constants k1, k', k'' and the contraction eps(t) of Theorem E (conical_params.md section 5) against the hand
derivation of conical_review_constants.md section 1, with code that imports nothing of conical_params*.py or
conical_attraction.py. Shared with them: the statements of formula (1), Lemma 3's fixed-point form, Theorem A, the declared
k_zeta <= 16 + 1.01 g_hi, k_g <= 237/50 and the eight (F_inf, C, eta_R) of the eta_R table, as printed text.

Usage (from notes/warp, python -I):
    python -I conical_review_constants.py                   all checks
    python -I conical_review_constants.py --only=a,b        a subset
    python -I conical_review_constants.py --mutate=NAME     one mutation (the named checks must fail)
    python -I conical_review_constants.py --controls        nominal, then every mutation, against the declared table
"""
import argparse
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp
from mpmath import iv
from scipy.integrate import solve_ivp

mp.mp.dps = 50
iv.dps = 50

MUT = ""


def mut(name):
    return MUT == name


# ---------------------------------------------------------------------------------------------------------------------
# constants as printed in the notes
ALPHA = Fr(1, 4)                       # |zeta_0| <= 1/4 (Theorem A)
E_H = Fr(114, 100)                     # e^H <= 1.14 (Theorem A (c))
C_F = 50                               # c_f = 50 (Theorem A (c))
KZ_A, KZ_B = Fr(16), Fr(101, 100)      # k_zeta(g_hi) <= 16 + 1.01 g_hi (#418, certified)
KG = Fr(237, 50)                       # k_g <= 237/50 (#418, certified)
CASES = [(Fr(1, 1000), 0, 32), (Fr(1, 2), -100, 56), (Fr(1), 0, 45), (Fr(3), 0, 101), (Fr(12), 0, 381),
         (Fr(128), 0, 4048), (Fr(1, 10), -10**5, 4173), (Fr(1, 1000), -10**8, 1319640)]
ETA1_418 = [79, 137, 114, 323, 3596, 474767, 9526, 2936833]


def ivf(x):
    """Exact rational (or int) to an iv enclosure."""
    x = Fr(x)
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def ivmax(a, b):
    return iv.mpf([max(a.a, b.a), max(a.b, b.b)])


def kzeta_decl(ghi):
    """Declared k_zeta(g_hi) as an exact rational."""
    k = KZ_A + KZ_B * ghi
    return k / 2 if mut("halve-kz") else k


def kg_decl():
    return KG / 2 if mut("halve-kg") else KG


def k1_iv(eta0, ghi):
    """k1 = 1.14 eta0^2 max((1/4)/(1 + ln eta0), 50 ubar), ubar = e^{9 s0/2} s0 (1 + g_hi)."""
    eta0 = iv.mpf(eta0)
    s0 = 1 / (eta0 * eta0)
    ubar = iv.exp(iv.mpf(9) / 2 * s0) * s0 * (1 + ivf(ghi))
    first = ivf(ALPHA) / (1 + iv.log(eta0))
    second = C_F * ubar
    if mut("k1-first-only"):
        m = first
    elif mut("k1-second-only"):
        m = second
    else:
        m = ivmax(first, second)
    k = ivf(E_H) * eta0 * eta0 * m
    return k / 2 if mut("halve-k1") else k


def consts(F, eta0, kz=None, kg=None):
    ghi = Fr(F) ** 2
    kz = kzeta_decl(ghi) if kz is None else kz
    kg = kg_decl() if kg is None else kg
    k1 = k1_iv(eta0, ghi)
    kp = ivf(kz) * k1 if mut("kp-drop1") else ivf(kz) * (1 + k1)
    kpp = ivf(ghi) * ivf(kg) if mut("kpp-nofac2") else 2 * ivf(ghi) * ivf(kg)
    return dict(ghi=ghi, kz=kz, kg=kg, k1=k1, kp=kp, kpp=kpp)


def eps_iv(eta, kp, kpp):
    """eps(t) = k' sigma (2t + 3)/4 + k'' sigma^2/16 at t = ln eta, sigma = eta^-2 (exact), as an enclosure."""
    eta = iv.mpf(eta)
    s = 1 / (eta * eta)
    lnE = iv.log(eta)
    c = 1 if mut("eps-t1") else 3
    t2 = kpp * s * s / 16
    if mut("eps-drop2"):
        t2 = kpp * s * s / 4
    return kp * s * (2 * lnE + c) / 4 + t2


def eta1_search(kp, kpp, eta0):
    """Least integer eta >= eta0 with eps(ln eta) <= 1/2 (enclosure upper end), by doubling then bisection.
    Returns (eta1, eps_iv at eta1, eps_iv at eta1 - 1 or None)."""
    half = iv.mpf(1) / 2
    ok = lambda n: eps_iv(n, kp, kpp).b <= half.a
    if ok(eta0):
        lo, hi = eta0 - 1, eta0
    else:
        lo, hi = eta0, 2 * eta0
        while not ok(hi):
            lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid):
            hi = mid
        else:
            lo = mid
    below = eps_iv(hi - 1, kp, kpp) if hi - 1 >= eta0 else None
    return hi, eps_iv(hi, kp, kpp), below


# ---------------------------------------------------------------------------------------------------------------------
# the model f of formula (1) on the huge root, from Lemma 3's fixed-point form, generic in the number type
def newton_e(sigma, g, zeta, steps=10):
    """e = ehat/y^2 on the huge root: (1 - e)^2 (kappa(1 - e) - M) = 4 a^2 Q, kappa - M = -(2s + 2s^2 - 6bs) - (b - s) om."""
    y = 4 + zeta
    om = 2 / y
    b = g * sigma
    a2 = sigma * b
    kap = 1 - b + sigma
    cP = 1 + 2 * sigma
    km = -(2 * sigma + 2 * sigma**2 - 6 * b * sigma) - (b - sigma) * om
    if mut("phi-sign"):
        km = -km
    e = 0 * sigma
    for _ in range(steps):
        Q = om**2 + 2 * cP * (1 - e) - cP**2
        d = km - kap * e
        Phi = (1 - e) ** 2 * d - 4 * a2 * Q
        dPhi = -2 * (1 - e) * d - kap * (1 - e) ** 2 + 8 * a2 * cP
        e = e - Phi / dPhi
    return e


def ftil(zeta, sigma, g):
    """f + zeta^2/2 = y^2 e/2 - sigma y^2 (so that zeta-differences of f can be formed without cancellation)."""
    y = 4 + zeta
    return y * y * newton_e(sigma, g, zeta) / 2 - sigma * y * y


def ftil_plant(zeta, sigma, g):
    """Planted model: Lemma 5 with E = 0, f + zeta^2/2 = -sigma (28 + 4g + 15 zeta + g zeta + 2 zeta^2)."""
    return -sigma * (28 + 4 * g + 15 * zeta + g * zeta + 2 * zeta**2)


MODELS = {"real": ftil, "plant": ftil_plant}


def kz_model(model, ghi):
    """The constant k_zeta used against a model: the declared one for the real f, the exact sup 15 + g_hi for the plant."""
    if model == "plant":
        k = 15 + ghi
        return k / 2 if mut("halve-kz") else k
    return (float(KZ_A) + float(KZ_B) * ghi) / (2 if mut("halve-kz") else 1)


def kg_model(model):
    if model == "plant":
        return 4.5 / 2 if mut("halve-kg") else 4.5
    return float(kg_decl())


# ---------------------------------------------------------------------------------------------------------------------
# checks: each returns (ok, detail)
def chk_eps_form():
    """eps(t)'s closed form against sympy's exact integrals and mp.quad (bar: sympy difference == 0, quad 1e-30 relative)."""
    s_, t_ = sp.symbols("s t", positive=True)
    I1 = sp.integrate(sp.exp(-2 * s_) * (1 + s_), (s_, t_, sp.oo))
    I2 = sp.integrate(sp.exp(-4 * s_), (s_, t_, sp.oo))
    c = 1 if mut("eps-t1") else 3
    form1 = sp.exp(-2 * t_) * (2 * t_ + c) / 4
    form2 = sp.exp(-4 * t_) / 4
    d1 = sp.simplify(I1 - form1)
    d2 = sp.simplify(I2 - form2)
    worst = mp.mpf(0)
    for tt, kp, kpp in [(0.5, 3, 7), (2, 100, 5), (5, 1e4, 1e6), (9.3, 2e5, 3e3)]:
        tt, kp, kpp = mp.mpf(tt), mp.mpf(kp), mp.mpf(kpp)
        sig = lambda x: mp.e ** (-2 * x)
        # eps from its definition: k' int sigma (1 + s) ds + k'' |lambda|-factor, lambda factor = int sigma^2 / 4 ds
        q = kp * mp.quad(lambda x: sig(x) * (1 + x), [tt, mp.inf]) + kpp * mp.quad(lambda x: sig(x) ** 2 / 4, [tt, mp.inf])
        eps = kp * sig(tt) * (2 * tt + c) / 4 + kpp * sig(tt) ** 2 / 16
        if mut("eps-drop2"):
            eps = kp * sig(tt) * (2 * tt + c) / 4 + kpp * sig(tt) ** 2 / 4
        worst = max(worst, abs(q - eps) / q)
    ok = d1 == 0 and d2 == 0 and worst < mp.mpf(10) ** -30
    return ok, f"sympy diff I1: {d1}, I2: {d2}; max rel diff to mp.quad {mp.nstr(worst, 3)}"


def chk_eps_deriv():
    """d/dt [sigma (2t + 3)] = -4 sigma (t + 1) < 0 and eps decreasing on a grid (bar: derivative identity exact in sympy,
    eps strictly decreasing at 400 points of t in [0.1, 40] for the eight cases' constants)."""
    t = sp.symbols("t", real=True)
    c = 1 if mut("eps-t1") else 3
    ident = sp.simplify(sp.diff(sp.exp(-2 * t) * (2 * t + c), t) + 4 * sp.exp(-2 * t) * (t + 1))
    bad = 0
    for F, C, eR in CASES:
        cs = consts(F, eR)
        prev = None
        for tt in np.linspace(np.log(eR), np.log(eR) + 40, 400):
            sigma = mp.e ** (-2 * mp.mpf(tt))
            kp, kpp = mp.mpf(cs["kp"].a), mp.mpf(cs["kpp"].a)
            cc = 1 if mut("eps-t1") else 3
            ep = kp * sigma * (2 * mp.mpf(tt) + cc) / 4 + kpp * sigma**2 / 16
            if prev is not None and not ep < prev:
                bad += 1
            prev = ep
    return ident == 0 and bad == 0, f"derivative identity residual {ident}; non-decreasing steps {bad}"


def chk_k1_plant():
    """The planted ratio |zeta|/sigma / (k1 (1 + t)) for zeta = 1.14 (zeta0 + 50 ubar tau) e^{-2 tau}, zeta0 = 1/4: its supremum
    over t >= ln eta0 is max(first, second)/m = 1 exactly, attained at t0 or as t -> infinity. Two plants: first term
    dominating (eta0 = 32, g = 1e-6) and second dominating (eta0 = 1000, g = 1e5). Bar: sup in [1 - 1e-6, 1 + 1e-12]."""
    out = []
    ok = True
    for eta0, ghi in [(32, Fr(1, 10**6)), (1000, Fr(10**5))]:
        k1 = k1_iv(eta0, ghi)
        k1 = mp.mpf(k1.a)
        e0 = mp.mpf(eta0)
        s0 = 1 / e0**2
        ubar = mp.e ** (9 * s0 / 2) * s0 * (1 + mp.mpf(ghi.numerator) / ghi.denominator)
        t0 = mp.log(e0)
        taus = [mp.mpf(0)] + [mp.mpf(10) ** x for x in np.linspace(-3, 15, 400)]
        sup = max(mp.mpf(114) / 100 * e0**2 * (mp.mpf(1) / 4 + 50 * ubar * tau) / (k1 * (1 + t0 + tau)) for tau in taus)
        out.append(f"eta0 {eta0}: sup {mp.nstr(sup, 12)}")
        ok = ok and (1 - mp.mpf(10) ** -6 <= sup <= 1 + mp.mpf(10) ** -12)
    return ok, "; ".join(out)


def chk_eta1_plant():
    """Planted constants whose threshold is known: k'' = 0, k' = 2 (N - 1/2)^2 / (2 ln(N - 1/2) + 3) gives eta1 = N;
    k' = 0, k'' = 8 (N - 1/2)^4 gives eta1 = N; a mixed pair (k' = 5, k'' = 100) with t* from mp.findroot, eta1 = ceil(e^t*).
    Bar: exact equality in all, and eps(eta1 - 1) > 1/2 >= eps(eta1) as enclosures."""
    ok = True
    notes = []
    for N in [7, 100, 12345, 10**6]:
        h = mp.mpf(N) - mp.mpf(1) / 2
        k1p = 2 * h**2 / (2 * mp.log(h) + (1 if mut("eps-t1") else 3))
        for kp, kpp in [(iv.mpf(str(k1p)), iv.mpf(0)), (iv.mpf(0), iv.mpf(str(8 * h**4)))]:
            got, ehi, elo = eta1_search(kp, kpp, 2)
            good = got == N and ehi.b <= 0.5 and (elo is None or elo.a > 0.5)
            ok = ok and good
            notes.append(f"N={N}: {got}")
    for kp_, kpp_ in [(5, 100), (3e4, 2e9)]:
        f = lambda t: kp_ * mp.e ** (-2 * t) * (2 * t + 3) / 4 + kpp_ * mp.e ** (-4 * t) / 16 - mp.mpf(1) / 2
        lo_, hi_ = mp.mpf(0), mp.mpf(40)           # eps(0) > 1/2 > eps(40); bisection, 200 halvings
        for _ in range(200):
            mid_ = (lo_ + hi_) / 2
            lo_, hi_ = (mid_, hi_) if f(mid_) > 0 else (lo_, mid_)
        ts = (lo_ + hi_) / 2
        want = int(mp.ceil(mp.e**ts))
        got, ehi, elo = eta1_search(iv.mpf(kp_), iv.mpf(kpp_), 2)
        ok = ok and got == want
        notes.append(f"mixed({kp_},{kpp_}): {got} vs {want}")
    return ok, "; ".join(notes)


def chk_eta1_eight():
    """The eight eta1 from the reviewer's constants against #418's printed list (bar: equal in all eight; eps(eta1) <= 1/2 <
    eps(eta1 - 1) as enclosures; eps(eta_R) > 1/2)."""
    global LAST_TABLE
    rows = []
    ok = True
    for (F, C, eR), want in zip(CASES, ETA1_418):
        cs = consts(F, eR)
        e1, ehi, elo = eta1_search(cs["kp"], cs["kpp"], eR)
        e0 = eps_iv(eR, cs["kp"], cs["kpp"])
        good = e1 == want and ehi.b <= 0.5 and (elo is None or elo.a > 0.5) and e0.a > 0.5
        ok = ok and good
        rows.append((F, C, eR, cs, e1, ehi, e0, want))
    LAST_TABLE = rows
    return ok, "eta1 = " + ", ".join(str(r[4]) for r in rows) + (" (= #418's)" if ok else f" (#418: {ETA1_418})")


LAST_TABLE = []


def chk_lower_hand():
    """Hand lower bounds (note section 1.7): k_zeta(g_hi) >= 15 + g_hi and k_g >= 9/2. Evaluated with the real f (mp, 50
    digits, central differences) at sigma = 1e-9/(1 + g)^2 (k_g: 1e-9), and with the planted f (exact 15 + g, 9/2). Bar: real ratio within 1e-6 (1 + g)
    of 15 + g and within 1e-5 of 9/2; planted within 1e-10 (1 + g) and 1e-10; declared constants >= both."""
    ok = True
    notes = []
    mp.mp.dps = 50
    h = mp.mpf(10) ** -15
    for g in [mp.mpf("0.001"), mp.mpf(1), mp.mpf(100), mp.mpf(16384)]:
        sig = mp.mpf(10) ** -9 / (1 + g) ** 2        # keeps the O(u^2) part of E below 1e-9 of the first-order term
        for name, fn in [("real", ftil), ("plant", ftil_plant)]:
            fzeta = (fn(mp.mpf(0) + h, sig, g) - fn(mp.mpf(0) - h, sig, g)) / (2 * h) - 0  # d/dzeta of f + zeta^2/2; f_zeta = that - zeta
            ratio = abs(fzeta) / sig
            tol = mp.mpf(10) ** -10 * (1 + g) if name == "plant" else mp.mpf(10) ** -6 * (1 + g)
            good = abs(ratio - (15 + g)) <= tol
            ghi = Fr(str(g))
            good = good and float(kzeta_decl(ghi)) >= float(15 + g) - 1e-9 * (1 + float(g))
            ok = ok and good
            notes.append(f"{name} g={mp.nstr(g, 6)}: {mp.nstr(ratio, 10)}")
    sig = mp.mpf(10) ** -9
    for name, fn in [("real", ftil), ("plant", ftil_plant)]:
        g0 = mp.mpf(3)
        fg = (fn(mp.mpf(1) / 2, sig, g0 + h) - fn(mp.mpf(1) / 2, sig, g0 - h)) / (2 * h)
        ratio = abs(fg) / sig
        tol = mp.mpf(10) ** -10 if name == "plant" else mp.mpf(10) ** -5
        good = abs(ratio - mp.mpf(9) / 2) <= tol and float(kg_decl()) >= 4.5
        ok = ok and good
        notes.append(f"{name} k_g at zeta=1/2: {mp.nstr(ratio, 10)}")
    return ok, "; ".join(notes[:2] + notes[-2:]) + f" ({len(notes)} readings)"


def chk_root_xcheck():
    """The Newton root of the fixed-point form against mp.polyroots of P(w) = -2 a kappa w^3 - M w^2 + 4 a c w + c^2 - om^2
    (the root <= -1/(4a); e = 1 - 2 a x with x = -w). Bar: 150 random points in sigma, g, zeta: |e_newton - e_poly| <=
    1e-20 (mp, 40 digits) and the float64 e within 1e-9 of it relative."""
    rng = np.random.default_rng(4881)
    worst_mp, worst_f = 0.0, 0.0
    mp.mp.dps = 60
    for _ in range(150):
        g = float(10 ** rng.uniform(-3, 4))
        smax = 1 / (500 * (1 + g))
        sigma = float(smax * 10 ** rng.uniform(-3, 0))
        zeta = float(rng.uniform(-0.5, 0.5))
        s, gg, z = mp.mpf(sigma), mp.mpf(g), mp.mpf(zeta)
        y = 4 + z
        om = 2 / y
        b = gg * s
        a = mp.sqrt(gg) * s
        kap = 1 - b + s
        mu = 1 + 3 * s - b + 2 * s**2 - 6 * b * s
        cP = 1 + 2 * s
        M = mu + (b - s) * om
        rts = mp.polyroots([-2 * a * kap, -M, 4 * a * cP, cP**2 - om**2], maxsteps=500, extraprec=200)
        huge = min(r.real for r in rts)
        e_poly = 1 + 2 * a * huge
        e_mp = newton_e(s, gg, z, steps=14)
        worst_mp = max(worst_mp, float(abs(e_mp - e_poly)))
        e_f = float(newton_e(sigma, g, zeta))
        worst_f = max(worst_f, abs(e_f - float(e_poly)) / max(abs(float(e_poly)), 1e-300))
    mp.mp.dps = 50
    return worst_mp <= 1e-20 and worst_f <= 1e-9, f"max |e_newton - e_poly| {worst_mp:.2e} (mp), float64 relative {worst_f:.2e}"


def pair_ratio(model, n, seed):
    """Random pairs in the box: |f1 - f2| / (k_zeta(g_max)(max|zeta| + sigma)|dzeta| + k_g sigma |dg|), sigma the same."""
    rng = np.random.default_rng(seed)
    ft = MODELS[model]
    g1 = np.where(rng.random(n) < 0.1, 0.0, 10 ** rng.uniform(-3, 4.5, n))
    g2 = np.where(rng.random(n) < 0.5, g1 * (1 + 10 ** rng.uniform(-4, 0, n) * rng.choice([-1, 1], n)),
                  np.where(rng.random(n) < 0.1, 0.0, 10 ** rng.uniform(-3, 4.5, n)))
    g2 = np.maximum(g2, 0.0)
    gmax = np.maximum(g1, g2)
    sigma = 10 ** rng.uniform(-12, 0, n) / (500 * (1 + gmax))
    u = rng.random(n)
    z1 = np.where(u < 0.4, rng.uniform(-0.5, 0.5, n),
                  np.where(u < 0.7, rng.choice([-1, 1], n) * np.minimum(sigma * 10 ** rng.uniform(-2, 2, n), 0.5),
                           rng.choice([-1, 1], n) * 10 ** rng.uniform(-6, np.log10(0.5), n)))
    d = rng.choice([-1, 1], n) * 10 ** rng.uniform(-6, 0, n)
    z2 = np.where(rng.random(n) < 0.3, z1, np.clip(z1 + d, -0.5, 0.5))
    dz, dg = z1 - z2, g1 - g2
    keep = (dz != 0) | (dg != 0)
    z1, z2, g1, g2, gmax, sigma, dz, dg = [a[keep] for a in (z1, z2, g1, g2, gmax, sigma, dz, dg)]
    df = -dz * (z1 + z2) / 2 + ft(z1, sigma, g1) - ft(z2, sigma, g2)
    kz = kz_model(model, gmax)
    den = kz * (np.maximum(np.abs(z1), np.abs(z2)) + sigma) * np.abs(dz) + kg_model(model) * sigma * np.abs(dg)
    r = np.abs(df) / den
    return r.max(), len(r), float(np.mean(r > 0.9))


def chk_lip_plant():
    """Lipschitz inequality (R3)+(R4) pointwise on the planted f (exact k_zeta = 15 + g_hi, k_g = 9/2). Bar: max ratio <= 1 +
    1e-9 and >= 0.95 (the bound is tight: it must be nearly reached by the sampler)."""
    r, n, frac = pair_ratio("plant", 300000, 4882)
    return r <= 1 + 1e-9 and r >= 0.95, f"{n} pairs, max ratio {r:.6f}, fraction above 0.9: {frac:.4f}"


def chk_lip_real():
    """Same inequality with the real f and the declared k_zeta = 16 + 1.01 g_max, k_g = 4.74. Bar: max ratio <= 1 (numerical
    evidence, not a bound)."""
    r, n, frac = pair_ratio("real", 300000, 4883)
    return r <= 1.0, f"{n} pairs, max ratio {r:.6f}, fraction above 0.9: {frac:.4f}"


def traj(eta0, G0, zeta0, tau_end=10.0, npts=300):
    """Integrate z' = f/sigma, (ln G)' = sigma (4 + zeta), z = zeta/sigma, from t0 = ln eta0 for tau in [0, tau_end]."""
    t0 = np.log(eta0)
    s0 = eta0 ** -2.0

    def rhs(t, w):
        z, L = w
        sg = np.exp(-2 * t)
        zeta = sg * z
        g = np.exp(2 * L)
        return [-sg * z * z / 2 + ftil(zeta, sg, g) / sg, sg * (4 + zeta)]

    ts = np.linspace(t0, t0 + tau_end, npts)
    sol = solve_ivp(rhs, (t0, t0 + tau_end), [eta0**2 * zeta0, np.log(G0)], method="DOP853", rtol=1e-12, atol=1e-12, t_eval=ts)
    if sol.status != 0 or len(sol.t) != npts:
        raise SystemExit(f"integration failed at {eta0}, {G0}, {zeta0}: {sol.message}")
    return dict(eta0=eta0, t=sol.t, z=sol.y[0], L=sol.y[1], z0=zeta0, G0=G0, s0=s0)


def chk_class_chain():
    """Along 35 integrations of (1) in Theorem A's class (eta0 in {32, 45, 101, 381}, zeta0 in {-1/4, 0, 1/4}) and over all
    pairs with the same eta0: |z| <= k1 (1 + t) (R2), Theorem A (c), and |xi'| <= k' sigma (1 + t)|xi| + k'' |lambda| (R4) at 300
    times per trajectory, with k1 from F_inf^2 <= (G_end e^{9 sigma_end/4})^2 (the larger of the pair) and the declared
    k_zeta, k_g. Bar: all ratios <= 1 (numerical evidence)."""
    sets = {32: [0.001, 0.1], 45: [0.001, 0.5, 1.0], 101: [0.001, 1.0, 3.0], 381: [0.1, 3.0, 11.0]}
    worst_z = worst_c = worst_xi = 0.0
    ntr = npair = 0
    for eta0, Gs in sets.items():
        trs = []
        for G0 in Gs:
            for zeta0 in (-0.25, 0.0, 0.25):
                if eta0**-2.0 * (1 + G0**2) > 1 / 1000:
                    raise SystemExit(f"class violated at {eta0}, {G0}")
                trs.append(traj(eta0, G0, zeta0))
        ntr += len(trs)
        for tr in trs:
            t, z, L = tr["t"], tr["z"], tr["L"]
            sg = np.exp(-2 * t)
            ghi = (np.exp(L[-1] + 2.25 * sg[-1])) ** 2
            tr["ghi"] = ghi
            k1 = float(mp.mpf(k1_iv(eta0, Fr(float(ghi))).a))
            tr["k1"] = k1
            worst_z = max(worst_z, np.max(np.abs(z) / (k1 * (1 + t))))
            tau = t - t[0]
            ub = np.exp(4.5 * tr["s0"]) * tr["s0"] * (1 + tr["G0"] ** 2)
            bound_c = 1.14 * (abs(tr["z0"]) + 50 * ub * tau) * np.exp(-2 * tau)
            m = bound_c > 0
            worst_c = max(worst_c, np.max(np.abs(sg * z)[m] / bound_c[m]), 0.0)
            if not np.all(np.abs(sg * z)[~m] == 0):
                worst_c = max(worst_c, 2.0)
        for i in range(len(trs)):
            for j in range(i + 1, len(trs)):
                A, B = trs[i], trs[j]
                npair += 1
                t = A["t"]
                sg = np.exp(-2 * t)
                ghi = max(A["ghi"], B["ghi"])
                k1 = max(A["k1"], B["k1"])
                kz = (float(KZ_A) + float(KZ_B) * ghi) / (2 if mut("halve-kz") else 1)
                kp = kz * k1 if mut("kp-drop1") else kz * (1 + k1)
                kpp = ghi * float(kg_decl()) * (1 if mut("kpp-nofac2") else 2)
                g1, g2 = np.exp(2 * A["L"]), np.exp(2 * B["L"])
                z1, z2 = A["z"], B["z"]
                Z1 = -sg * z1**2 / 2 + ftil(sg * z1, sg, g1) / sg
                Z2 = -sg * z2**2 / 2 + ftil(sg * z2, sg, g2) / sg
                xi, lam = z1 - z2, A["L"] - B["L"]
                den = kp * sg * (1 + t) * np.abs(xi) + kpp * np.abs(lam)
                worst_xi = max(worst_xi, np.max(np.abs(Z1 - Z2) / den))
    ok = worst_z <= 1 and worst_c <= 1 and worst_xi <= 1
    return ok, f"{ntr} trajectories, {npair} pairs: max |z|/(k1(1+t)) {worst_z:.4f}, max Theorem A (c) ratio {worst_c:.4f}, max (R4) ratio {worst_xi:.4f}"


def chk_kp_plant():
    """k' = k_zeta (1 + k1) (note section 1.4): for t >= 0, 1 + k1 (1 + t) <= (1 + k1)(1 + t), with equality at t = 0. Planted ratio
    k_zeta (1 + k1 (1 + t)) / (k' (1 + t)) with the code's k' for the eight cases. Bar: its supremum over t in [0, 200] lies in
    [1 - 1e-12, 1 + 1e-12] (attained at t = 0)."""
    ok = True
    worst = []
    for F, C, eR in CASES:
        cs = consts(F, eR)
        sup = None
        for t in [0, Fr(1, 10), Fr(1, 2), 1, 2, 5, 10, 50, 200]:
            r = ivf(cs["kz"]) * (1 + cs["k1"] * (1 + ivf(t))) / (cs["kp"] * (1 + ivf(t)))
            sup = r.b if sup is None else max(sup, r.b)
        r0 = (ivf(cs["kz"]) * (1 + cs["k1"]) / cs["kp"])
        good = sup <= 1 + mp.mpf(10) ** -12 and r0.a >= 1 - mp.mpf(10) ** -12
        ok = ok and good
        worst.append(float(sup))
    return ok, f"sup over t of the planted ratio, eight cases: min {min(worst):.12f}, max {max(worst):.12f}"


def chk_kpp_plant():
    """k'' = 2 g_hi k_g (note section 1.5): |g1 - g2| <= 2 g_hi |lambda| for g_i = e^{2 L_i} <= g_hi. Planted g1 = g_hi, g2 = g_hi
    e^{-2 lam}: ratio k_g |g1 - g2| / (k'' lam) with the code's k'' and k_g, for the eight cases. Bar: supremum over lam in
    [1e-12, 3] in [1 - 1e-9, 1 + 1e-12] (attained as lam -> 0)."""
    ok = True
    worst = []
    for F, C, eR in CASES:
        cs = consts(F, eR)
        ghi = mp.mpf(cs["ghi"].numerator) / cs["ghi"].denominator
        kg = mp.mpf(cs["kg"].numerator) / cs["kg"].denominator
        kpp = mp.mpf(cs["kpp"].a)
        sup = max(kg * ghi * (1 - mp.e ** (-2 * lam)) / (kpp * lam) for lam in [mp.mpf(10) ** x for x in np.linspace(-12, np.log10(3), 60)])
        good = 1 - mp.mpf(10) ** -9 <= sup <= 1 + mp.mpf(10) ** -12
        ok = ok and good
        worst.append(float(sup))
    return ok, f"sup of the planted ratio, eight cases: min {min(worst):.12f}, max {max(worst):.12f}"


CHECKS = [("eps_form", chk_eps_form), ("eps_deriv", chk_eps_deriv), ("k1_plant", chk_k1_plant),
          ("eta1_plant", chk_eta1_plant), ("eta1_eight", chk_eta1_eight), ("lower_hand", chk_lower_hand),
          ("root_xcheck", chk_root_xcheck), ("lip_plant", chk_lip_plant), ("lip_real", chk_lip_real),
          ("class_chain", chk_class_chain), ("kp_plant", chk_kp_plant), ("kpp_plant", chk_kpp_plant)]

# mutation -> checks that must fail (declared, then confirmed in the development run and the raw README)
DECLARED = {
    "k1-first-only": ["eta1_eight", "k1_plant"],
    "k1-second-only": ["eta1_eight", "k1_plant"],
    "halve-k1": ["eta1_eight", "k1_plant", "class_chain"],
    "kp-drop1": ["eta1_eight", "kp_plant"],
    "kpp-nofac2": ["class_chain", "kpp_plant"],
    "eps-t1": ["eps_form", "eps_deriv", "eta1_plant", "eta1_eight"],
    "eps-drop2": ["eps_form", "eta1_plant"],
    "halve-kz": ["eta1_eight", "lower_hand", "lip_plant", "lip_real"],
    "halve-kg": ["lower_hand", "lip_plant", "lip_real", "class_chain"],
    "phi-sign": ["lower_hand", "root_xcheck"],
}


def run(only=None, verbose=True):
    res = {}
    for name, fn in CHECKS:
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            ok, detail = fn()
        except Exception as ex:  # a crash is a failure, with its message
            ok, detail = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        res[name] = ok
        if verbose:
            print(f"{'PASS' if ok else 'FAIL'} {name} ({time.time() - t0:.1f} s): {detail}", flush=True)
    return res


def print_table():
    print("\nF_inf  C  eta_R  g_hi  k_zeta  k1  k'  k''  eps(eta_R)  eta1  eps(eta1)  eta1/eta_R  #418's eta1")
    for F, C, eR, cs, e1, ehi, e0, want in LAST_TABLE:
        f = lambda x: mp.nstr(mp.mpf(x.a) if hasattr(x, "a") else mp.mpf(x), 7)
        print(f"{float(F):g} {C} {eR} {float(cs['ghi']):.6g} {float(cs['kz']):.6g} {f(cs['k1'])} {f(cs['kp'])} {f(cs['kpp'])} "
              f"{f(e0)} {e1} {f(ehi)} {e1 / eR:.4g} {want}")


def bracket_rows():
    """eta1 when k_zeta = 15 + g_hi, k_g = 9/2 (the hand lower bounds, a bracket and not a bound) and at eta_R = 100 for F = 3."""
    print("\nbracket (k_zeta = 15 + g_hi, k_g = 9/2) and the eta_R = 100 variant at F_inf = 3:")
    for F, C, eR in CASES:
        ghi = Fr(F) ** 2
        cs = consts(F, eR, kz=15 + ghi, kg=Fr(9, 2))
        e1 = eta1_search(cs["kp"], cs["kpp"], eR)[0]
        extra = ""
        if F == 3:
            cs2 = consts(F, 100)
            extra = f"   eta_R = 100: eta1 = {eta1_search(cs2['kp'], cs2['kpp'], 100)[0]}"
        print(f"  F_inf {float(F):g} C {C} eta_R {eR}: eta1(bracket) = {e1}{extra}")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--mutate", default="")
    ap.add_argument("--controls", action="store_true")
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    if a.controls:
        from_decl = DECLARED
        print("nominal:")
        MUT = ""
        res = run(only, verbose=False)
        bad = [k for k, v in res.items() if not v]
        print("  failing:", bad or "none")
        allok = not bad
        for m, want in from_decl.items():
            MUT = m
            res = run(only, verbose=False)
            fired = sorted(k for k, v in res.items() if not v)
            good = set(want) <= set(fired) and (not only)
            print(f"mutation {m}: fires {fired}  declared {sorted(want)}  {'OK' if set(want) <= set(fired) else 'NOT FIRED'}")
            allok = allok and set(want) <= set(fired)
        MUT = ""
        return 0 if allok else 1
    MUT = a.mutate
    print(f"conical_review_constants.py (#488), mutation: {MUT or 'none'}")
    res = run(only)
    if not MUT and LAST_TABLE:
        print_table()
        bracket_rows()
    nfail = sum(1 for v in res.values() if not v)
    print(f"\n{len(res) - nfail} of {len(res)} checks pass")
    if MUT:
        print("failing under the mutation:", sorted(k for k, v in res.items() if not v))
        return 0
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
