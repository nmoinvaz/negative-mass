#!/usr/bin/env python3
"""Independent review of the hand steps of #182 (case (c): u = A(x)R(rho) + B(x) + v, D = det R3 = 0).

Issue #460. Own sympy; imports nothing from the repository. Shares with #182 only the formula for D (det_classify.md
Setup) and, as comparison targets, the coefficients typed in sum_products_c.md section 1. Eight checks, 17 controls.

    python3 sum_products_c_review.py                 # the checks, then every control
    python3 sum_products_c_review.py --no-controls
    python3 sum_products_c_review.py --mutate=NAME
"""
import sys, time, signal, subprocess, os
import sympy as sp
from sympy import Rational as Q

A0, A1, A2, A3, B0, B1, B2 = sp.symbols('A0 A1 A2 A3 B0 B1 B2')
R, PP, S, a1, v = sp.symbols('R PP S a1 v')
x = sp.Symbol('x', positive=True)
rho = sp.Symbol('rho', positive=True)
MUT = None
TIMEOUT = 300
ITEMS = []


def rec(i, ok, text=''):
    ITEMS.append((i, bool(ok), text))
    print(('  ok   ' if ok else '  FAIL ') + i + ' ' + text, flush=True)


class Timeout(Exception):
    pass


def with_timeout(sec, fn):
    def h(sig, frm):
        raise Timeout()
    old = signal.signal(signal.SIGALRM, h)
    signal.alarm(sec)
    try:
        return fn()
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)


# ------------------------------------------------------------------ D, E, E'
def D_of(u, ux, uxx, ur, uxr, lap):
    P_ = -(ux**2 + u * uxx)
    Q_ = -lap / 2
    Z_ = uxr / 2
    Y_ = ux * ur + u * uxr / 2
    h_ = ur**2 / 2
    sgn = -1 if MUT == 'm-d-sign' else 1
    h3 = 0 if MUT == 'm-d-drop-h3' else h_**2
    return h_ * (h3 - P_**2 - Q_**2 + Y_**2 + Z_**2) - P_ * (Y_**2 - Z_**2) + sgn * 2 * Q_ * Y_ * Z_


def derive_Eprime(vv=0):
    """E = 8D from jets (R2 = 1), divided by a1^2, as a polynomial in R, PP = a1^2, S."""
    u = A0 * R + B0 + vv
    D = D_of(u, A1 * R + B1, A2 * R + B2, A0 * a1, A1 * a1, A0 * S)
    E = sp.Poly(sp.expand(8 * D), a1)
    out = 0
    for (e,), c in E.terms():
        assert e % 2 == 0 and e >= 2, 'E is not divisible by a1^2'
        out += c * PP**((e - 2) // 2)
    return sp.expand(out)


def coef(Ep, i, j, k):
    return sp.Poly(Ep, R, PP, S).coeff_monomial(R**i * PP**j * S**k)


def support(Ep):
    return {m for m, c in sp.Poly(Ep, R, PP, S).terms()}


F12 = lambda: -2 * A0**2 * (A0 * A2 + A1**2) * (2 * A0 * A2 - 7 * A1**2)


def mutate_E(Ep):
    f12 = coef(Ep, 4, 0, 0)
    f11 = coef(Ep, 3, 0, 0)
    if MUT == 'm-s2-R':
        return sp.expand(Ep - A0**4 * R * S**2)
    if MUT == 'm-p2-const':
        return sp.expand(Ep - A0**6 * PP**2 + A0**4 * PP**2)
    if MUT == 'm-p3-extra':
        return sp.expand(Ep + PP**3)
    if MUT == 'm-f12-6':
        return sp.expand(Ep - f12 * R**4 - 2 * A0**2 * (A0 * A2 + A1**2) * (2 * A0 * A2 - 6 * A1**2) * R**4)
    if MUT == 'm-f11-22':
        return sp.expand(Ep - 2 * A0**2 * A1**3 * B1 * R**3)
    if MUT == 'm-p2-zero':
        return sp.expand(Ep - A0**6 * PP**2)
    if MUT == 'm-r2p-zero':
        return sp.expand(Ep - 9 * A0**4 * A1**2 * R**2 * PP)
    if MUT == 'm-f9-quartic':
        return sp.expand(Ep + R * B0**4)
    if MUT == 'm-r5-extra':
        return sp.expand(Ep + R**5)
    return Ep


# Typed in sum_products_c.md section 1 (comparison targets only).
def typed():
    m = 2 * A0 * B1 + A1 * B0
    f11 = -2 * A0 * (4 * A0**3 * A2 * B2 - 5 * A0**2 * A1**2 * B2 - 4 * A0**2 * A1 * A2 * B1 + 4 * A0**2 * A2**2 * B0
                     - 22 * A0 * A1**3 * B1 - 11 * A0 * A1**2 * A2 * B0 - 6 * A1**4 * B0)
    return {(0, 0, 2): -A0**4, (0, 0, 1): -2 * A0 * A1 * m, (1, 0, 1): -6 * A0**2 * A1**2, (0, 2, 0): A0**6,
            (0, 1, 0): A0**2 * (m**2 + A1**2), (1, 1, 0): 6 * A0**3 * A1 * m, (2, 1, 0): 9 * A0**4 * A1**2,
            (3, 0, 0): f11, (4, 0, 0): F12()}


def Dx(expr):
    """Total x-derivative on the jets A0..A2 (A3 is a free symbol)."""
    return sp.expand(sum(sp.diff(expr, a) * b for a, b in ((A0, A1), (A1, A2), (A2, A3))))


# ------------------------------------------------------------------ C1
def check_eprime(Ep_raw, Ep):
    print('C1 eprime', flush=True)
    sup = support(Ep_raw)
    want = {(0, 0, 2), (0, 0, 1), (1, 0, 1), (0, 2, 0), (0, 1, 0), (1, 1, 0), (2, 1, 0), (0, 0, 0), (1, 0, 0),
            (2, 0, 0), (3, 0, 0), (4, 0, 0)}
    rec('C1a', sup == want and len(sup) == 12 and not Ep_raw.has(a1), 'E = 8D = a1^2 E\', 12 monomials')
    ty = typed()
    bad = [k for k, f in ty.items() if sp.expand(coef(Ep, *k) - f) != 0]
    rec('C1b', not bad, 'typed coefficients equal' + (' (differ at %s)' % bad if bad else ''))
    m = 2 * A0 * B1 + A1 * B0
    y = 3 * A0 * A1 * R + m
    u = A0 * R + B0
    Th = (A1 * R + B1)**2 + u * (A2 * R + B2)
    U1 = A1**2 + A0**4 * PP + 2 * A0**2 * Th
    U2 = y**2 + A0**4 * PP - 2 * A0**2 * Th
    U3 = A0**3 * S - A1 * y if MUT == 'm-compact-sign' else A0**3 * S + A1 * y
    rec('C1c', sp.expand(U1 * U2 - U3**2 - A0**2 * Ep) == 0, 'A^2 E\' = U1 U2 - U3^2')
    Ev = derive_Eprime(v)
    sh = -v if MUT == 'm-v-shift' else v
    rec('C1d', sp.expand(Ev - Ep_raw.subs(B0, B0 + sh)) == 0, 'v absorbed: E\'(B, v) = E\'(B + v, 0)')
    kap = sp.Symbol('kappa')
    pw = 3 if MUT == 'm-gauge-pow' else 2
    lhs = Ep.subs({A0: kap * A0, A1: kap * A1, A2: kap * A2}, simultaneous=True)
    rhs = kap**pw * Ep.subs({R: kap * R, PP: kap**2 * PP, S: kap * S}, simultaneous=True)
    rec('C1e', sp.expand(lhs - rhs) == 0, 'gauge identity')
    refl = Ep.subs({A1: -A1, B1: -B1}, simultaneous=True) if MUT != 'm-reflect-one' else Ep.subs(A1, -A1)
    rec('C1f', sp.expand(refl - Ep) == 0, 'reflection invariance')
    Ax = 1 + x**2 / 3 + x**3
    Bx = 2 - x + x**2 / 5
    Rr = rho**3 / 7 + rho**2 - 3 * rho + Q(1, 2)
    uu = Ax * Rr + Bx
    ur_ = sp.diff(uu, rho)
    D8 = 8 * D_of(uu, sp.diff(uu, x), sp.diff(uu, x, 2), ur_, sp.diff(uu, x, rho), sp.diff(uu, rho, 2) + ur_ / rho)
    Rp = sp.diff(Rr, rho)
    jet = {A0: Ax, A1: sp.diff(Ax, x), A2: sp.diff(Ax, x, 2), B0: Bx, B1: sp.diff(Bx, x), B2: sp.diff(Bx, x, 2),
           R: Rr, PP: Rp**2, S: sp.diff(Rr, rho, 2) + Rp / rho}
    rhs = Rp**2 * Ep.subs(jet)
    ok = all(sp.simplify((D8 - rhs).subs({x: p[0], rho: p[1]})) == 0
             for p in [(Q(1, 2), Q(3, 2)), (Q(7, 3), Q(2, 5)), (2, 3)])
    rec('C1g', ok, '8D from derivatives of an explicit u = R\'^2 E\' at 3 exact points')
    degs = [sp.Poly(coef(Ep, *k), B0, B1, B2).total_degree() for k in ((0, 0, 0), (1, 0, 0), (2, 0, 0))]
    rec('C1h', degs == [4, 3, 2], 'degrees of f8, f9, f10 in the B-jets: %s' % degs)


# ------------------------------------------------------------------ C2
def check_dichotomy(Ep):
    print('C2 dichotomy', flush=True)
    Pl = sp.Poly(Ep, S)
    lc = Pl.LC()
    smon = {(i, j, k) for (i, j, k), c in sp.Poly(Ep, R, PP, S).terms() if k >= 1}
    ok = (Pl.degree() == 2 and sp.simplify(lc) != 0 and not lc.has(R, PP, S) and
          smon == {(0, 0, 2), (0, 0, 1), (1, 0, 1)})
    rec('C2a', ok, 'S-degree 2, lc_S = %s free of R,P,S; S-monomials %s' % (lc, sorted(smon)))
    ratio = sp.simplify(coef(Ep, 0, 2, 0) / coef(Ep, 0, 0, 2))
    drat = sp.simplify(Dx(sp.together(ratio)) if ratio.has(A0, A1) else 0)
    ok = ratio == -A0**2 and sp.simplify(drat + 2 * A0 * A1) == 0
    rec('C2b', ok, 'f(P^2)/f(S^2) = %s, x-derivative %s (zero iff A1 = 0 for A0 != 0)' % (ratio, drat))
    c = sp.Symbol('c')
    add = sp.expand(Ep.subs({A0: 1, A1: 0, A2: 0, B1: c, B2: 0}))
    fac = sp.factor_list(add)[1]
    degS = sorted(sp.Poly(f, S).degree() for f, _ in fac)
    sigs = {sp.expand(sp.solve(f, S)[0]) for f, _ in fac}
    ok = degS == [1, 1] and sigs == {sp.expand(PP + 2 * c**2), sp.expand(-PP - 2 * c**2)}
    rec('C2c', ok, 'additive family: two prime factors of S-degree 1, sigma = %s' % sorted(map(str, sigs)))


# ------------------------------------------------------------------ C3
def weight_info(Ep, wR=1, wP=2):
    Hmax = max(i * wR + j * wP for (i, j, k) in support(Ep) if k == 0)
    Slin = max(i * wR + j * wP for (i, j, k) in support(Ep) if k == 1)
    return Hmax, Slin


def wpart(expr, w, wR=1, wP=2):
    return sum(c * R**i * PP**j for (i, j), c in sp.Poly(expr, R, PP).terms() if i * wR + j * wP == w)


def check_sigma(Ep):
    print('C3 sigma', flush=True)
    Hmax, Slin = weight_info(Ep)
    dmax = max(Slin, sp.Rational(Hmax, 2))
    dmax = int(sp.floor(dmax))
    allowed = {(i, j) for i in range(dmax + 1) for j in range(dmax + 1) if i + 2 * j <= dmax}
    rec('C3a', Hmax == 4 and Slin == 1 and dmax == 2 and allowed == {(0, 0), (1, 0), (2, 0), (0, 1)},
        'H weight %d, S-linear weight %d, d <= %d, sigma in %s' % (Hmax, Slin, dmax, sorted(allowed)))
    s0, s1, s2, s3 = sp.symbols('s0:4')
    sig = s0 + s1 * R + s2 * R**2 + s3 * PP
    G = sp.expand(Ep.subs(S, sig))
    top = wpart(G, 4)
    f12 = coef(Ep, 4, 0, 0)
    want = {(0, 2): -A0**4 * s3**2 + A0**6, (2, 1): -2 * A0**4 * s2 * s3 + 9 * A0**4 * A1**2,
            (4, 0): -A0**4 * s2**2 + f12}
    got = {m: c for m, c in sp.Poly(top, R, PP).terms()}
    ok4 = set(got) == set(want) and all(sp.expand(got[m] - want[m]) == 0 for m in want)
    t = sp.symbols('t0:6')
    sig3 = t[0] + t[1] * R + t[2] * R**2 + t[3] * PP + t[4] * R**3 + t[5] * R * PP
    G3 = sp.expand(Ep.subs(S, sig3))
    top6 = wpart(G3, 6)
    ok6 = sp.expand(top6 + A0**4 * (t[4] * R**3 + t[5] * R * PP)**2) == 0 and top6 != 0
    rec('C3b', ok4 and ok6, 'weight-4 equations are the three top ones; weight-6 part = -A^4 sigma_top^2 != 0')
    eq02 = got.get((0, 2), 0)
    s3sq = sp.solve(eq02, s3**2, dict=True)
    s3sq = s3sq[0][s3**2] if s3sq else None
    if s3sq is None:
        rec('C3c', False, 's3^2 not determined')
    else:
        dd = sp.simplify(Dx(sp.expand(s3sq))) if s3sq.has(A0, A1) else 0
        rec('C3c', s3sq == A0**2 and sp.expand(dd - 2 * A0 * A1) == 0,
            's3^2 = %s from the P^2 coefficient of E\'(R, P, sigma); sigma is x-independent so d/dx = %s must vanish: A1 = 0'
            % (s3sq, dd))
    e1 = sp.cancel(got.get((0, 2), 0) / (-A0**4))
    e2 = sp.cancel(got.get((2, 1), 0) / (-A0**4))
    e3 = -got.get((4, 0), 0)
    cert = 4 * e3 - A0**2 * (e2 * (e2 + 18 * A1**2) - 4 * s2**2 * e1)
    rec('C3d', sp.expand(cert - A0**2 * (4 * A0 * A2 - 5 * A1**2)**2) == 0,
        'certificate: A^2 (4AA\'\' - 5A\'^2)^2 = 4 e3 - A^2 [e2 (e2 + 18A\'^2) - 4 s2^2 e1], e_i read off the equations')
    # nine equations, with t A A' - 1
    eqs = [sp.factor(c) for m, c in sp.Poly(G, R, PP).terms()]
    tt = sp.Symbol('tt')
    sat = tt * A0 - 1 if MUT == 'm-no-tAA1' else tt * A0 * A1 - 1
    polys = [sp.expand(sp.numer(sp.together(e))) for e in eqs] + [sat]
    gens = [tt, A0, A1, A2, B0, B1, B2, s0, s1, s2, s3]
    t0 = time.time()
    try:
        Gb = with_timeout(TIMEOUT, lambda: sp.groebner(polys, *gens, order='grevlex'))
        unit = (Gb.exprs == [1])
        txt = 'nine equations + t A A\' - 1: groebner basis %s in %.1f s' % ('[1]' if unit else 'proper', time.time() - t0)
    except Timeout:
        unit, txt = False, 'no result in %d s' % TIMEOUT
    c = Q(3, 10)
    pt = {A0: 1, A1: 0, A2: 0, B1: c, B2: 0, s0: 2 * c**2, s1: 0, s2: 0, s3: 1}
    proper = all(sp.expand(e.subs(pt)) == 0 for e in eqs)
    rec('C3e', unit and proper, txt + '; the additive point solves the nine equations: %s' % proper)


# ------------------------------------------------------------------ C4
def lead_low(expr, w):
    n, d = sp.fraction(sp.together(sp.expand(expr)))
    pn, pd = sp.Poly(sp.expand(n), w), sp.Poly(sp.expand(d), w)
    ln = min(m[0] for m, _ in pn.terms())
    ld = min(m[0] for m, _ in pd.terms())
    return ln - ld, sp.simplify(pn.coeff_monomial(w**ln) / pd.coeff_monomial(w**ld))


def lead_high(expr, w):
    n, d = sp.fraction(sp.together(sp.expand(expr)))
    pn, pd = sp.Poly(sp.expand(n), w), sp.Poly(sp.expand(d), w)
    return pn.degree() - pd.degree(), sp.simplify(pn.LC() / pd.LC())


def lin(kind, mon, g):
    i, j, k = mon
    sx = 1 if MUT == 'm-val-exp' else 2
    return i * g + j * (2 * g - 2) + k * (g - sx)


def positive_open(alpha, beta, lo, hi):
    """alpha*g + beta > 0 for all g in (lo, hi); lo, hi may be +-oo."""
    if alpha == 0 and beta == 0:
        return False
    for e, sgn in ((lo, 1), (hi, -1)):
        if e in (sp.oo, -sp.oo):
            if alpha * (1 if e == sp.oo else -1) * 1 < 0:  # growth towards e
                return False
        else:
            if alpha * e + beta < 0:
                return False
    return True


def check_poles(Ep):
    print('C4 poles', flush=True)
    sup = support(Ep)
    c, d, g = sp.symbols('c d g')
    rec('C4a', all(sp.simplify(lin(0, m, g) - (m[0] * g + m[1] * (2 * g - 2) + m[2] * (g - 2))) == 0 for m in sup),
        'exponent formula iγ + j(2γ-2) + k(γ-2) for every monomial of the support')
    # (b) finite pole, gamma < 0
    P2 = (0, 2, 0)
    ok = P2 in sup
    bad = []
    if ok:
        for mon in sup:
            if mon == P2:
                continue
            diff = sp.expand(lin(0, mon, g) - lin(0, P2, g))
            al, be = diff.coeff(g, 1), diff.coeff(g, 0)
            if not positive_open(al, be, -sp.oo, 0):
                bad.append(mon)
    nz = sp.simplify(coef(Ep, *P2)) != 0 if ok else False
    rec('C4b', ok and nz and not bad, 'P^2 strictly least on gamma < 0; coefficient %s%s' %
        (coef(Ep, *P2) if ok else 'absent', ' (not least over %s)' % bad if bad else ''))
    # (c) leading terms at a finite pole from exact series
    good, notes = True, []
    sx = 1 if MUT == 'm-val-exp' else 2
    for (m, e) in [(1, 2), (1, 1), (3, 2), (2, 3), (3, 1)]:
        gam = -Q(m, e)
        for r0 in [0, 1, Q(5, 2)]:
            w = sp.Symbol('w', positive=True)
            rr = r0 + w**e
            Rw = c * w**(-m) * (1 + d * w)
            D1 = lambda f: sp.diff(f, w) / sp.diff(rr, w)
            R1 = D1(Rw)
            R2 = D1(R1)
            Pw, Sw = R1**2, R2 + R1 / rr
            ep, cp = lead_low(Pw, w)
            es, cs = lead_low(Sw, w)
            cs_want = c * gam**2 if r0 == 0 else c * gam * (gam - 1)
            okp = (Q(ep, e) == 2 * gam - 2 and sp.simplify(cp - c**2 * gam**2) == 0)
            oks = (Q(es, e) == gam - sx and sp.simplify(cs - cs_want) == 0)
            good = good and okp and oks
            if not (okp and oks):
                notes.append((gam, r0))
    rec('C4c', good, 'leading terms of P and S at 15 finite poles (rho0 = 0, 1, 5/2)' + (' bad: %s' % notes if notes else ''))
    # (d) pole at infinity
    gl = [Q(1, 2), Q(1, 1), Q(4, 3), Q(3, 2), Q(2, 1), Q(5, 2), Q(3, 1)]
    good, notes = True, []
    for gam in gl:
        m, e = gam.p, gam.q
        w = sp.Symbol('w', positive=True)
        rr = w**e
        Rw = c * w**m * (1 + d / w)
        D1 = lambda f: sp.diff(f, w) / sp.diff(rr, w)
        R1 = D1(Rw)
        R2 = D1(R1)
        ep, cp = lead_high(R1**2, w)
        es, cs = lead_high(R2 + R1 / rr, w)
        okp = Q(ep, e) == 2 * gam - 2 and sp.simplify(cp - c**2 * gam**2) == 0
        oks = Q(es, e) == gam - (1 if MUT == 'm-inf-exp' else 2) and sp.simplify(cs - c * gam**2) == 0
        if not (okp and oks):
            good = False
            notes.append(gam)
    rec('C4d1', good, 'P ~ c^2 g^2 rho^(2g-2), S ~ c g^2 rho^(g-2) at 7 poles at infinity' + (' bad: %s' % notes if notes else ''))
    R4 = (4, 0, 0)
    ok = R4 in sup and sp.simplify(coef(Ep, *R4)) != 0
    for mon in sup:
        if mon == R4:
            continue
        diff = sp.expand(lin(0, R4, g) - lin(0, mon, g))
        if not positive_open(diff.coeff(g, 1), diff.coeff(g, 0), 0, sp.oo):
            ok = False
    rec('C4d2', ok, 'gamma > 0: R^4 strictly greatest, coefficient c^4 f12')
    sup2 = sup - {R4}
    R3, R2P = (3, 0, 0), (2, 1, 0)
    ok = R3 in sup2
    for mon in sup2 - {R3}:
        diff = sp.expand(lin(0, R3, g) - lin(0, mon, g))
        if not positive_open(diff.coeff(g, 1), diff.coeff(g, 0), 0, 2):
            ok = False
    rec('C4e1', ok, '0 < gamma < 2 (f12 = 0): R^3 strictly greatest, so f11 = 0')
    ok = R2P in sup2 and sp.simplify(coef(Ep, *R2P)) != 0
    for mon in sup2 - {R2P}:
        diff = sp.expand(lin(0, R2P, g) - lin(0, mon, g))
        if not positive_open(diff.coeff(g, 1), diff.coeff(g, 0), 2, sp.oo):
            ok = False
    rec('C4e2', ok, 'gamma > 2: R^2 P strictly greatest, coefficient %s != 0' % (coef(Ep, *R2P) if R2P in sup else 'absent'))
    tie = sorted(mon for mon in sup2 if sp.simplify(lin(0, mon, 2) - max(lin(0, n, 2) for n in sup2)) == 0)
    # coefficients at gamma = 2 from the exact series R = c rho^2 (1 + d/rho)
    lead = {}
    for mon in tie:
        i, j, k = mon
        w = sp.Symbol('w', positive=True)
        rr = w
        Rw = c * w**2 * (1 + d / w)
        D1 = lambda f: sp.diff(f, w)
        R1 = D1(Rw)
        R2_ = D1(R1)
        lead[mon] = lead_high(sp.expand(Rw**i * (R1**2)**j * (R2_ + R1 / rr)**k), w)
    ok = tie == [R2P, R3] and lead.get(R3) == (6, c**3) and lead.get(R2P) == (6, 4 * c**4)
    f11, f2p = coef(Ep, 3, 0, 0), coef(Ep, 2, 1, 0)
    ratio = sp.simplify(-4 * c) if ok else None
    rec('C4e3', ok, 'gamma = 2: tie %s, coefficients %s; so f11 c^3 + 4 c^4 f(R^2P) = 0, f11 = -4c f(R^2P)' % (tie, lead))


# ------------------------------------------------------------------ C5
def jets_of(Ax, Bx):
    d = {}
    for nm, f in (('A', Ax), ('B', Bx)):
        for j in range(3):
            d[sp.Symbol('%s%d' % (nm, j))] = sp.diff(f, x, j)
    return d


def check_xside(Ep):
    print('C5 xside', flush=True)
    f12, f11, fR2P = coef(Ep, 4, 0, 0), coef(Ep, 3, 0, 0), coef(Ep, 2, 1, 0)
    Af = sp.Function('A')(x)
    id1 = sp.simplify(sp.diff(Af**2, x, 2) - 2 * (Af * sp.diff(Af, x, 2) + sp.diff(Af, x)**2))
    id2 = sp.simplify(sp.diff(Af**Q(-5, 2), x, 2) + Q(5, 4) * Af**Q(-9, 2) *
                      (2 * Af * sp.diff(Af, x, 2) - 7 * sp.diff(Af, x)**2))
    s = sp.Symbol('s')
    poly = sp.factor(sp.simplify(f12.subs(jets_of(x**s, sp.Integer(0))) / x**(4 * s - 4)))
    roots = sp.solve(poly, s)
    ok = id1 == 0 and id2 == 0 and set(roots) == {0, Q(1, 2), -Q(2, 5)}
    rec('C5a', ok, 'identities (A^2)\'\' and (A^(-5/2))\'\'; f12(x^s) = %s x^(4s-4), roots %s' % (poly, sorted(roots)))
    a, k, lam = sp.symbols('a k lam')
    fam = {Q(1, 2): dict(ind=Q(9, 8) * (2 * a - 1) * (2 * a + 1), sh=Q(3, 2), a_p=Q(5, 2), lam=12 * k),
           -Q(2, 5): dict(ind=-Q(72, 625) * (5 * a + 1) * (5 * a + 2), sh=6, a_p=Q(8, 5), lam=-Q(36, 5) * k)}
    okb = True
    okc = True
    msg = []
    for sA, dd in fam.items():
        Ax = x**sA
        B2c = sp.simplify(coef(Ep, 3, 0, 0).subs(jets_of(Ax, 0)).coeff(B2)) if False else None
        b2c = sp.simplify(sp.diff(f11, B2).subs(jets_of(Ax, 0)))
        val = sp.simplify(f11.subs(jets_of(Ax, x**a)) / x**(a - dd['sh']))
        okb = okb and b2c != 0 and sp.simplify(val - dd['ind']) == 0
        a_p = Q(3, 2) if MUT == 'm-fam-exp' and sA == Q(1, 2) else dd['a_p']
        lam_v = 13 * k if MUT == 'm-fam-lam' and sA == Q(1, 2) else dd['lam']
        lhs = sp.simplify(f11.subs(jets_of(Ax, k * x**a_p)) - lam_v * fR2P.subs(jets_of(Ax, 0)))
        okc = okc and lhs == 0
        msg.append('A = x^(%s): B2-coefficient %s, f11[x^a] = %s x^(a-%s)' % (sA, b2c, sp.factor(val), dd['sh']))
    rec('C5b', okb, '; '.join(msg))
    rec('C5c', okc, 'f11(k x^(5/2)) = 12k f(R^2P), f11(k x^(8/5)) = -(36/5)k f(R^2P), exactly in x')


# ------------------------------------------------------------------ C6
def family(Ep, case):
    y = sp.Symbol('y', positive=True)
    k, b1, b2 = sp.symbols('k b1 b2')
    if case == 'half':
        Ay, xs = y, y**2
        Bexp = Q(3, 2) if MUT == 'm-fam-exp' else Q(5, 2)
        By = k * y**int(2 * Bexp) + b1 * y + b2 / y
    else:
        Ay, xs = y**-2, y**5
        By = k * y**8 + b1 / y + b2 / y**2
    dx = lambda f: sp.diff(f, y) / sp.diff(xs, y)
    jet = {}
    for nm, f in (('A', Ay), ('B', By)):
        g = f
        for j in range(3):
            jet[sp.Symbol('%s%d' % (nm, j))] = sp.simplify(g)
            g = dx(g)
    E = sp.expand(Ep.subs(jet))
    pw = sp.Poly(sp.expand(E * y**200), y)
    return {m[0] - 200: sp.factor(c) for m, c in pw.terms()}, (k, b1, b2)


def check_classes(Ep):
    print('C6 classes', flush=True)
    res = {}
    for case, (n, top) in {'half': (12, 205), 'm25': (18, Q(704, 125))}.items():
        cl, (k, b1, b2) = family(Ep, case)
        res[case] = (cl, (k, b1, b2))
    cla, cl2 = res['half'][0], res['m25'][0]
    k = res['half'][1][0]
    rec('C6a', len(cla) == 12 and len(cl2) == 18, 'distinct powers of x: %d and %d' % (len(cla), len(cl2)))
    tA, tB = cla[max(cla)], cl2[max(cl2)]
    okb = sp.simplify(tA - 205 * res['half'][1][0]**4) == 0 and sp.simplify(tB - Q(704, 125) * res['m25'][1][0]**4) == 0
    # by hand: f8 at A = x^(1/2), B = k x^(5/2): top part
    kk = sp.Symbol('kk')
    Ax, Bx = sp.sqrt(x), kk * x**Q(5, 2)
    f8 = coef(Ep, 0, 0, 0).subs(jets_of(Ax, Bx))
    top_x = sp.simplify(sp.Poly(sp.expand(f8), kk).coeff_monomial(kk**4) / x**7)
    okb = okb and top_x == 205
    rec('C6b', okb, 'top classes %s and %s; the k^4 part of f8 at B = k x^(5/2) is %s k^4 x^7' % (tA, tB, top_x))
    ok = True
    for case, cl, nm in (('half', cla, 6), ('m25', cl2, -12)):
        k0 = res[case][1][0]
        lowc = [c for e, c in cl.items() if e == nm][0]
        ok = ok and sp.simplify(lowc.subs(k0, 0) - PP**2) == 0
    rec('C6c', ok, 'at k = 0 the class of y^6 (resp. y^-12) is P^2')
    tt = sp.Symbol('tt')
    allok, txt = True, []
    for case in ('half', 'm25'):
        cl, (k, b1, b2) = res[case]
        polys = [sp.expand(sp.numer(sp.together(c))) for c in cl.values()] + ([] if MUT == 'm-no-tP' else [tt * PP - 1])
        t0 = time.time()
        try:
            Gb = with_timeout(TIMEOUT, lambda: sp.groebner(polys, tt, R, PP, S, k, b1, b2, order='grevlex'))
            unit = Gb.exprs == [1]
            txt.append('%s: %s (%.1f s)' % (case, '[1]' if unit else 'proper', time.time() - t0))
        except Timeout:
            unit = False
            txt.append('%s: no result in %d s' % (case, TIMEOUT))
        allok = allok and unit
    rec('C6d', allok, 'classes + t P - 1: ' + ', '.join(txt))


# ------------------------------------------------------------------ C7
def check_plant(Ep):
    print('C7 plant', flush=True)
    c = sp.Symbol('c')
    add = sp.expand(Ep.subs({A0: 1, A1: 0, A2: 0, B1: c, B2: 0}))
    rec('C7a', sp.expand(add - ((PP + 2 * c**2)**2 - S**2)) == 0, 'E\' at A = 1, B = cx is (P + 2c^2)^2 - S^2, free of B0')
    s0, s1, s2, s3 = sp.symbols('s0:4')
    sig = s0 + s1 * R + s2 * R**2 + s3 * PP
    cv = Q(3, 10)

    def sigma_basis(jets):
        G = sp.expand(Ep.subs(S, sig).subs(jets))
        eqs = [e for m, e in sp.Poly(G, R, PP).terms()]
        return sp.groebner(eqs, s0, s1, s2, s3, order='lex')
    Gb = sigma_basis({A0: 1, A1: 0, A2: 0, B0: Q(1, 7), B1: cv, B2: 0})
    cc = (cv**2 if MUT == 'm-plant-c' else 2 * cv**2)
    want = sp.groebner([s1, s2, s0 - cc * s3, s3**2 - 1], s0, s1, s2, s3, order='lex')
    rec('C7b', Gb.exprs == want.exprs, 'sigma-system at c = 3/10: basis %s' % Gb.exprs)
    Gp = sigma_basis({A0: 1, A1: 0, A2: 0, B0: Q(2, 5), B1: Q(1, 2), B2: 0 if MUT == 'm-pert-zero' else Q(1, 5)})
    rec('C7c', Gp.exprs == [1], 'perturbed X = cx + x^2/10 at x = 1: sigma-system basis %s' % Gp.exprs)
    ok = True
    for eps in (1, -1):
        for r0 in (1, 2, 3):
            R0, R0p = Q(1, 3) + r0, Q(2, 5) - Q(r0, 7)
            dl, dlp, dlpp = (Q(r0**3, 10), Q(3 * r0**2, 10), Q(6 * r0, 10)) if MUT != 'm-pert-r0' else (0, 0, 0)
            S0 = eps * (R0p**2 + 2 * cv**2)
            val = Ep.subs({A0: 1, A1: 0, A2: 0, B0: cv * r0, B1: cv, B2: 0, R: R0 + dl, PP: (R0p + dlp)**2,
                           S: S0 + dlpp + dlp / r0})
            ok = ok and sp.simplify(val) != 0
    rec('C7d', ok, 'perturbed R + rho^3/10: E\' != 0 at 3 exact points, both eps')


# ------------------------------------------------------------------ C8
def check_strata(Ep):
    print('C8 strata', flush=True)
    sx = 1 if MUT == 'm-dg-s' else 2
    mons = [(0, 2, 0), (1, 1, 0), (4, 0, 0), (1, 1, 0), (3, 0, 0), (0, 0, 2), (0, 1, 0), (1, 0, 1), (2, 0, 0), (0, 0, 1),
            (1, 0, 0), (0, 0, 0)]
    # R'^4 = P^2, R^2 R'^2, R^4, R R'^2 (= R P), R^3, S^2, R'^2 = P, R S, R^2, S, R, 1
    mons = [(0, 2, 0), (2, 1, 0), (4, 0, 0), (1, 1, 0), (3, 0, 0), (0, 0, 2), (0, 1, 0), (1, 0, 1), (2, 0, 0), (0, 0, 1),
            (1, 0, 0), (0, 0, 0)]
    out = {}
    for g in (2, 1, Q(2, 3), Q(1, 2), 3):
        g = sp.Rational(g)
        ex = {i * g + j * (2 * g - 2) + k * (g - sx) for (i, j, k) in mons}
        out[g] = len(ex)
    want = {2: 5, 1: 7, Q(2, 3): 8, Q(1, 2): 10, 3: 11}
    rec('C8a', out == want, 'd_G for gamma = 2, 1, 2/3, 1/2, 3: %s' % list(out.values()))


# ------------------------------------------------------------------ driver
CONTROLS = ['m-d-sign', 'm-compact-sign', 'm-v-shift', 'm-gauge-pow', 'm-reflect-one', 'm-s2-R', 'm-p2-const',
            'm-p3-extra', 'm-f12-6', 'm-f11-22', 'm-fam-lam', 'm-p2-zero', 'm-r2p-zero', 'm-val-exp', 'm-plant-c',
            'm-fam-exp', 'm-dg-s', 'm-d-drop-h3', 'm-f9-quartic', 'm-inf-exp', 'm-r5-extra', 'm-no-tAA1', 'm-no-tP',
            'm-pert-zero', 'm-pert-r0']
EXPECT = {  # control -> failing items, computed in development runs (raw dev/round2) before the run of record
    'm-d-sign': ['C1b', 'C1c'],
    'm-compact-sign': ['C1c'],
    'm-v-shift': ['C1d'],
    'm-gauge-pow': ['C1e'],
    'm-reflect-one': ['C1f'],
    'm-s2-R': ['C1c', 'C1e', 'C1g', 'C2a', 'C2c', 'C3b', 'C3d', 'C3e', 'C7a', 'C7b'],
    'm-p2-const': ['C1b', 'C1c', 'C1e', 'C1g', 'C2b', 'C3b', 'C3c', 'C3d', 'C3e', 'C6c'],
    'm-p3-extra': ['C1c', 'C1e', 'C1g', 'C2c', 'C3a', 'C3b', 'C3e', 'C4b', 'C4d2', 'C4e2', 'C4e3', 'C6a', 'C7a', 'C7b'],
    'm-f12-6': ['C1b', 'C1c', 'C1g', 'C3d', 'C3e', 'C5a', 'C6a'],
    'm-f11-22': ['C1b', 'C1c', 'C1g', 'C5b', 'C5c', 'C6a'],
    'm-fam-lam': ['C5c'],
    'm-p2-zero': ['C1b', 'C1c', 'C1g', 'C2b', 'C2c', 'C3b', 'C3c', 'C3d', 'C3e', 'C4b', 'C6c', 'C7a', 'C7b'],
    'm-r2p-zero': ['C1b', 'C1c', 'C1g', 'C3b', 'C3d', 'C3e', 'C4e2', 'C4e3', 'C5c'],
    'm-val-exp': ['C4a', 'C4c'],
    'm-plant-c': ['C7b'],
    'm-fam-exp': ['C5c', 'C6a', 'C6b'],
    'm-dg-s': ['C8a'],
    'm-d-drop-h3': ['C1a', 'C1b', 'C1c', 'C2b', 'C2c', 'C3b', 'C3c', 'C3d', 'C3e', 'C4b', 'C6c', 'C7a', 'C7b'],
    'm-f9-quartic': ['C1c', 'C1e', 'C1g', 'C1h', 'C2c', 'C3e', 'C6a', 'C6b', 'C7a', 'C7b'],
    'm-inf-exp': ['C4d1'],
    'm-r5-extra': ['C1c', 'C1e', 'C1g', 'C2c', 'C3a', 'C3e', 'C4b', 'C4d2', 'C4e1', 'C4e2', 'C4e3', 'C6a', 'C7a', 'C7b'],
    'm-no-tAA1': ['C3e'],
    'm-no-tP': ['C6d'],
    'm-pert-zero': ['C7c'],
    'm-pert-r0': ['C7d'],
}


def run_checks():
    t0 = time.time()
    Ep_raw = derive_Eprime()
    Ep = mutate_E(Ep_raw)
    only = [a.split('=', 1)[1].split(',') for a in sys.argv[1:] if a.startswith('--only=')]
    only = only[0] if only else None
    for name, fn, arg in (('C1', check_eprime, (Ep_raw, Ep)), ('C2', check_dichotomy, (Ep,)), ('C3', check_sigma, (Ep,)),
                          ('C4', check_poles, (Ep,)), ('C5', check_xside, (Ep,)), ('C6', check_classes, (Ep,)),
                          ('C7', check_plant, (Ep,)), ('C8', check_strata, (Ep,))):
        if only and name not in only:
            continue
        t1 = time.time()
        try:
            fn(*arg)
        except Exception as e:  # a crash is a failure of the check
            rec(name + 'x', False, 'exception %s: %s' % (type(e).__name__, str(e)[:200]))
        print('   %s %.1f s' % (name, time.time() - t1), flush=True)
    failed = [i for i, ok, _ in ITEMS if not ok]
    print('ITEMS %d, FAILED %s, %.1f s' % (len(ITEMS), failed, time.time() - t0), flush=True)
    return failed


def main():
    global MUT
    args = sys.argv[1:]
    for a in args:
        if a.startswith('--mutate='):
            MUT = a.split('=', 1)[1]
    if MUT:
        print('MUTATION %s' % MUT)
        failed = run_checks()
        print('FAILED-SET ' + ' '.join(failed))
        sys.exit(1 if failed else 0)
    failed = run_checks()
    code = 1 if failed else 0
    if '--no-controls' not in args:
        for m in CONTROLS:
            p = subprocess.run([sys.executable, os.path.abspath(__file__), '--mutate=' + m], capture_output=True, text=True)
            fs = [l for l in p.stdout.splitlines() if l.startswith('FAILED-SET')]
            got = fs[0].split()[1:] if fs else ['<no result>']
            want = EXPECT.get(m)
            ok = (want is not None and sorted(got) == sorted(want))
            print('CONTROL %-16s failing %s expected %s %s' % (m, got, want, 'ok' if ok else 'MISMATCH'), flush=True)
            if not ok:
                code = 1
    sys.exit(code)


if __name__ == '__main__':
    main()
