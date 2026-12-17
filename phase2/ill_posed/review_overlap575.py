#!/usr/bin/env python3
"""
#578: independent review of #575's leftward overlap bound.

The staircase, the planted controls (PL), S1, F, R and the data term were written from the reviewer's own derivation
(review_overlap575.md section 1) before overlap575.md, overlap575.py or overlap575_output.txt was opened.  The note-form
run (NOTEFORM), N1, N2, D1, V1, F1s and the probe options were added after reading the note.  Shares nothing with
overlap575.py, overlap109_lib.py or modes.py, except the cross-check X3, which imports modes.psihat_unnorm.

Setting.  psi'' = (Vhat + omega^2) psi, u = psi'/psi, u' = P - u^2.  Staircase from a point left of x1 (G_0 = +oo):
on a step with a^2 >= sup P and u(y) <= G, u <= Y, Y' = a^2 - Y^2, Y(0) = G, and int u <= ln phi(d),
phi = cosh(ad) + (G/a) sinh(ad).  For sup P < 0 the oscillatory form Y' = -b^2 - Y^2 is used (the maximum of ln phi
over the step, since x_m may lie inside it).  Vhat = num/den from sympy (phi0''/phi0), psi from the closed form.

Checks (each exits non-zero on failure; --mutate=NAME breaks one input; a crash is recorded as a FAIL line):
  PL1-3 planted psi = x^{3/2} e^{-x}: Lambda >= true, gap <= 0.25, u <= G_k, rightward Lemma R at x1 = 2
  S1    Y, ln phi monotone in a, G, d (4000 samples with a d <= 8)
  F1    psi'' = (Vhat + omega^2) psi, numeric at six points;  F1s: the same as an exact rational identity (sympy)
  V1    the identity printed as Lemma V of the note equals this file's Vhat (exact)
  F2    exact root counts: den > 0, numerator has two roots, Vhat > 0 on (0, r_a] and on [r_e, oo)
  F3    psi > 0 on 800 points; x_a < x_m < x_e
  R1-4  G_k >= true u; Lambda(y_j) >= true cost; bound <= true ln a_l (mp quadrature); R_a >= sampled sup Vhat,
        true w <= Q_*, psi(x) >= psi_max e^{-cost} on every data cell
  N1,N2 the staircase in the note's form (clamp, no oscillatory branch, crude data term) reproduces the note's Lambda and
        bound (6.312, 4: 1.780, -9.920) or is stronger, and not by more than 0.05
  D1    the note's printed ln D' against the formula of Theorem O' (from the numbers printed in the note)
  X3    psi of this file against modes.psihat_unnorm

Usage (from phase2/ill_posed):  python -I -u review_overlap575.py --l 2,3,4,5 [--mutate=NAME]
Probes: --l 2,4 --probe-shift S --nsub N --start-div K  (note-form run, prints PROBE lines).
"""
import argparse
import math
import random
import sys
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
iv = mp.iv
iv.dps = 40

FAILS = []
MUT = set()


def check(name, ok, msg=""):
    print(("PASS " if ok else "FAIL ") + name + (" : " + msg if msg else ""), flush=True)
    if not ok:
        FAILS.append(name)


def hi(v):
    return mp.mpf(v.b)


def lo(v):
    return mp.mpf(v.a)


def I(q):
    if isinstance(q, Fr):
        return iv.mpf(q.numerator) / q.denominator
    return iv.mpf(q)


# ---------------------------------------------------------------- staircase (leftward comparison for u = psi'/psi)

def Y_hyp(a, d, G):
    """value at t = d of Y' = a^2 - Y^2, Y(0) = G (G None: +oo).  a, d, G intervals; an interval enclosure."""
    E = iv.exp(2 * a * d)
    if G is None:
        return a * (E + 1) / (E - 1)
    return a * ((G + a) * E + (G - a)) / ((G + a) * E - (G - a))


def Y_trig(b, d, G):
    """the same for Y' = -b^2 - Y^2: Y = b (G cos(bd) - b sin(bd)) / (b cos(bd) + G sin(bd))."""
    c, s = iv.cos(b * d), iv.sin(b * d)
    if G is None:
        return b * c / s
    return b * (G * c - b * s) / (b * c + G * s)


def lnphi_hyp(a, d, G):
    """ln(cosh(ad) + (G/a) sinh(ad)) = int_0^d Y, an enclosure (G >= 0)."""
    t = a * d
    q = G / a
    return t + iv.log((1 + q + (1 - q) * iv.exp(-2 * t)) / 2)


def lnphi_trig(b, d, G):
    return iv.log(iv.cos(b * d) + (G / b) * iv.sin(b * d))


def lnphi_peak_trig(b, d, G):
    """upper bound of max over t in [0, d] of ln(cos(bt) + (G/b) sin(bt)).  The function increases up to
    t* = atan(G/b)/b, where it equals ln sqrt(1 + (G/b)^2), and decreases after."""
    tstar = iv.atan2(G / b, iv.mpf(1)) / b
    if hi(d) <= lo(tstar):
        return lnphi_trig(b, d, G)
    return iv.log(iv.sqrt(1 + (G / b)**2))


TINY = mp.mpf('1e-12')


NOTEFORM = False
NSUB = 4


def step(Pup, dlo, dhi, G):
    """one step with Pup >= sup P on it, d in [dlo, dhi], u(y) <= G (None = +oo, else a point >= 0).
    Returns (G_next, full, peak): G_next >= u(y + d) (clamped at 0 from below), full = ln phi(dhi) and
    peak = max_{t <= dhi} ln phi(t), both upper bounds of the integral of u over (part of) the step (None if infinite)."""
    d = iv.mpf([dlo, dhi])
    dh = I(dhi)
    Gi = None if G is None else iv.mpf(G)
    if NOTEFORM and Pup <= mp.mpf('1e-6'):
        Pup = mp.mpf('1e-6')         # a >= 1e-3 where the enclosure is <= 0, no oscillatory branch
    if Pup > TINY:
        a = iv.sqrt(iv.mpf(Pup))
        Gn = hi(Y_hyp(a, d, Gi))
        if Gi is None:
            return Gn, None, None
        f = hi(lnphi_hyp(a, dh, Gi))
        return Gn, f, f
    b = iv.sqrt(iv.mpf(-Pup)) if Pup < -TINY else iv.sqrt(iv.mpf(TINY))
    if hi(b * dh) >= mp.pi / 2:
        raise ValueError("step too long in the oscillatory branch: b d >= pi/2")
    Gn = max(hi(Y_trig(b, d, Gi)), mp.mpf(0))
    if Gi is None:
        return Gn, None, None
    return Gn, hi(lnphi_trig(b, dh, Gi)), hi(lnphi_peak_trig(b, dh, Gi))


def staircase(Pups, dlo, dhi):
    """Pups[k] >= sup of P = Vhat + omega^2 on step k.  Returns (G, full, peak): G[j] >= u(y_j) (G[0] = None), and
    Lambda[j] = max over z >= y_j of the integral of Y from y_j to z (an upper bound of ln psi(x_m) - ln psi(y_j) for
    y_j <= x_m <= y_n):  Lambda[n] = 0, Lambda[j] = max(peak_j, full_j + Lambda[j+1]) for j >= 1."""
    n = len(Pups)
    G = [None]
    full, peak = [], []
    for k in range(n):
        Gn, f, pk = step(Pups[k], dlo[k], dhi[k], G[-1])
        G.append(Gn)
        full.append(f)
        peak.append(pk)
    lam = [None] * (n + 1)
    lam[n] = mp.mpf(0)
    for j in range(n - 1, 0, -1):
        lam[j] = max(peak[j], full[j] + lam[j + 1])
    return G, lam


# ---------------------------------------------------------------- planted control: psi = x^{3/2} e^{-x}, omega = 1

def planted(x1, nsteps_ratio):
    """P = 3/4/x^2 - 3/x + 1, u = 3/(2x) - 1, x_m = 3/2.  Cells geometric from x1/40 to x1 then ratio to x_m."""
    om2 = 1
    xm = Fr(3, 2)
    rat = 1 + Fr(nsteps_ratio)
    xs = []
    v = Fr(x1) / 40
    while v < Fr(x1):
        xs.append(v)
        v *= 1 + 5 * Fr(nsteps_ratio)
    xs.append(Fr(x1))
    v = Fr(x1)
    while v < xm:
        v = v * rat
        xs.append(min(v, xm))
    return xs, xm


def pl_P_sup(xa, xb, nsub=8):
    best = None
    for i in range(nsub):
        s = I(xa) + (I(xb) - I(xa)) * i / nsub
        e = I(xa) + (I(xb) - I(xa)) * (i + 1) / nsub
        x = iv.mpf([lo(s), hi(e)])
        P = iv.mpf(3) / 4 / x**2 - 3 / x + 1
        best = hi(P) if best is None else max(best, hi(P))
    return best


def run_planted():
    x1 = Fr(1, 50)
    xs, xm = planted(x1, Fr(1, 500))
    Pups, dl, dh = [], [], []
    for k in range(len(xs) - 1):
        Pm = pl_P_sup(xs[k], xs[k + 1])
        if 'sign' in MUT:
            Pm = Pm - 2
        if 'right' in MUT:
            x = I(xs[k + 1])
            Pm = hi(iv.mpf(3) / 4 / x**2 - 3 / x + 1)
        Pups.append(Pm)
        dl.append(lo(I(xs[k + 1]) - I(xs[k])))
        dh.append(hi(I(xs[k + 1]) - I(xs[k])))
    G, lam = staircase(Pups, dl, dh)
    j1 = xs.index(x1)
    true_L = (mp.mpf(3) / 2 * mp.log(mp.mpf(3) / 2 / mp.mpf(x1.numerator) * x1.denominator) - (mp.mpf(3) / 2 - mp.mpf(x1.numerator) / x1.denominator))
    # PL1, PL2
    check("PL1 planted Lambda(x1) >= true", lam[j1] >= true_L - mp.mpf('1e-12'),
          f"Lambda = {mp.nstr(lam[j1], 8)}  true = {mp.nstr(true_L, 8)}")
    check("PL2 planted gap <= 0.25", lam[j1] - true_L <= mp.mpf('0.25'),
          f"gap = {mp.nstr(lam[j1] - true_L, 6)}")
    # PL3: u <= G_k at the grid points
    ok = True
    worst = mp.mpf(10)
    for k in range(2, len(xs)):
        u = mp.mpf(3) / 2 / (mp.mpf(xs[k].numerator) / xs[k].denominator) - 1
        m = G[k] - u
        worst = min(worst, m)
        if m < 0:
            ok = False
    check("PL3a planted u <= G_k at every grid point", ok, f"min(G - u) = {mp.nstr(worst, 6)}")
    # rightward Lemma R at x1' = 2 > x_m: ln psi_max - ln psi(2) <= Q (2 - x_m), Q = sqrt(omega^2 + R(x_m)), R = sup_{x>=x_m} Vhat+ = 0
    L = mp.mpf(3) / 2 * mp.log(mp.mpf(3) / 4) + mp.mpf(1) / 2     # ln psi(3/2) - ln psi(2)
    Q = mp.mpf(1)
    check("PL3b planted rightward Lemma R at x1 = 2", L <= Q * (2 - mp.mpf(3) / 2) + mp.mpf('1e-15') and L >= 0,
          f"cost = {mp.nstr(L, 8)} <= {mp.nstr(Q * 0.5, 8)}")


# ---------------------------------------------------------------- the real problem

def chi_coeffs(l):
    """dg_proof Lemma A: c_n = (n-2)((n-4) l (l+1) + n - 1) (l-n+3)_{2n-4} / (2^n (n-1)!^2), c_1 = 3/2, c_2 = 0."""
    out = [Fr(0)] * (l + 3)
    out[1] = Fr(3, 2)
    for n in range(3, l + 3):
        poch = 1
        for j in range(2 * n - 4):
            poch *= (l - n + 3 + j)
        out[n] = Fr((n - 2) * ((n - 4) * l * (l + 1) + n - 1) * poch, 2**n * math.factorial(n - 1)**2)
    if 'chi' in MUT and l >= 3:
        out[3] *= Fr(101, 100)
    return out


class Mode:
    """one l: chi, Vhat = num/den (sympy, exact), omega, c."""

    def __init__(self, l):
        self.l = l
        self.c = (l + 2) * (l - 1)
        self.k = self.c * (self.c + 2) // 6
        self.om = Fr((l - 1) * l * (l + 1) * (l + 2), 12)
        if 'omega' in MUT:
            self.om += Fr(1, 10)
        r = sp.symbols('r', positive=True)
        self.rs = r
        co = chi_coeffs(l)
        self.chi = sum(sp.Rational(a.numerator, a.denominator) * r**n for n, a in enumerate(co))
        phi0 = (self.c * r - 6) / self.chi
        f = (r + 2) / r
        vh = sp.cancel(f * sp.diff(f * sp.diff(phi0, r), r) / phi0)
        num, den = sp.fraction(sp.together(vh))
        num, den = sp.Poly(num, r), sp.Poly(den, r)
        if den.LC() < 0:
            num, den = -num, -den
        self.num, self.den = num, den
        self.numc = [Fr(int(q.p), int(q.q)) for q in num.all_coeffs()]
        self.denc = [Fr(int(q.p), int(q.q)) for q in den.all_coeffs()]
        self.vh_expr = vh
        # psi = (-d/dx + g) Psi_DG = e^{-k r/2} (r+2)^{k-1} N(r)/D(r), N/D rational (the pole at r_s cancels)
        k = self.k
        Psi = r * (r + 2)**k * sp.exp(-sp.Rational(k, 2) * r) / (self.c * r - 6)
        g = f * sp.diff(sp.log(phi0), r) * (-1)           # psi0 = 1/phi0, so g = psi0_x/psi0 = -f phi0_r/phi0
        raw = -f * sp.diff(Psi, r) + g * Psi
        rat_ = sp.cancel(sp.simplify(raw / (sp.exp(-sp.Rational(k, 2) * r) * (r + 2)**(k - 1))))
        pn, pd = sp.fraction(sp.together(rat_))
        self.pn = [Fr(int(q.p), int(q.q)) for q in sp.Poly(pn, r).all_coeffs()]
        self.pd = [Fr(int(q.p), int(q.q)) for q in sp.Poly(pd, r).all_coeffs()]

    def vhat_iv(self, rint):
        def horner(cs):
            v = iv.mpf(0)
            for q in cs:
                v = v * rint + I(q)
            return v
        return horner(self.numc) / horner(self.denc)

    def vhat_mp(self, r):
        r = mp.mpf(r)
        def horner(cs):
            v = mp.mpf(0)
            for q in cs:
                v = v * r + mp.mpf(q.numerator) / q.denominator
            return v
        return horner(self.numc) / horner(self.denc)

    def sup_P(self, ra, rb, nsub=None):
        nsub = NSUB if nsub is None else nsub
        """upper bound of sup over r in [ra, rb] of Vhat + omega^2 (an enclosure's upper end, over nsub pieces)."""
        best = None
        A, B = I(ra), I(rb)
        for i in range(nsub):
            s = A + (B - A) * i / nsub
            e = A + (B - A) * (i + 1) / nsub
            v = hi(self.vhat_iv(iv.mpf([lo(s), hi(e)])))
            best = v if best is None else max(best, v)
        return best + (mp.mpf(self.om.numerator) / self.om.denominator)**2

    def sup_V_beyond(self, r0, r_T_factor=12, ratio=Fr(1005, 1000)):
        """upper bound of sup over r >= r0 of Vhat: interval enclosures on a geometric grid r0 .. r_T, and for r >= r_T
        Vhat = s^2 N(s)/D(s) in s = 1/r with N, D the coefficient lists read in the other direction (deg num - deg den = -2)."""
        assert len(self.numc) - len(self.denc) == -2, "tail form needs deg num - deg den = -2"
        r0 = Fr(r0)
        best = hi(self.vhat_iv(I(r0)))
        v = r0
        rT = r0 * r_T_factor
        while v < rT:
            w = v * ratio
            best = max(best, hi(self.vhat_iv(iv.mpf([lo(I(v)), hi(I(w))]))))
            v = w
        sT = iv.mpf(1) / I(v)
        C = None
        for i in range(32):
            sa = sT * i / 32
            sb = sT * (i + 1) / 32
            sv = iv.mpf([lo(sa), hi(sb)])
            def hor(cs):
                acc = iv.mpf(0)
                for q in reversed(cs):
                    acc = acc * sv + I(q)
                return acc
            val = hi(hor(self.numc) / hor(self.denc))
            C = val if C is None else max(C, val)
        tail = max(C, mp.mpf(0)) * hi(sT**2)
        return max(best, tail)

    def psi_unnorm(self, r):
        r = mp.mpf(r)
        def horner(cs):
            v = mp.mpf(0)
            for q in cs:
                v = v * r + mp.mpf(q.numerator) / q.denominator
            return v
        return mp.exp(-mp.mpf(self.k) * r / 2) * (r + 2)**(self.k - 1) * horner(self.pn) / horner(self.pd)


def x_iv(r):
    return r - 2 * iv.log(1 + r / 2)


def x_mp(r):
    r = mp.mpf(r)
    return r - 2 * mp.log(1 + r / 2)


def r_of_x_mp(x):
    return mp.findroot(lambda t: x_mp(t) - mp.mpf(x), 2 * mp.sqrt(mp.mpf(x)) + mp.mpf(x))


def fm(q):
    return mp.mpf(q.numerator) / q.denominator


def rat(v, digits=12):
    if isinstance(v, Fr):
        v = mp.mpf(v.numerator) / v.denominator
    return Fr(int(mp.nint(mp.mpf(v) * 10**digits)), 10**digits)


def run_real(l, x1=Fr(1, 50), x2=Fr(1, 20), dl=0.02, dr=0.002, start_div=20, noteform=False, r1_shift=0):
    global NOTEFORM
    NOTEFORM = noteform
    tag = 'note-form' if noteform else 'reviewer form'
    print(f"\n=== l = {l} ({tag}) ===", flush=True)
    M = Mode(l)
    om = mp.mpf(M.om.numerator) / M.om.denominator
    r = M.rs
    # ---- F1: psi'' = (Vhat + omega^2) psi, d/dx = f d/dr, relative residual (no normalisation needed)
    res = []
    f_ = lambda s_: 1 + 2 / s_
    for rv in [mp.mpf(q) for q in ('0.1', '0.3', '0.8', '1.7', '3.1', '5.0')]:
        d1 = lambda s_: f_(s_) * mp.diff(M.psi_unnorm, s_)
        d2 = f_(rv) * mp.diff(d1, rv)
        rhs = (M.vhat_mp(rv) + om**2) * M.psi_unnorm(rv)
        res.append(abs(d2 - rhs) / abs(rhs))
    check(f"F1 l={l}: psi'' = (Vhat + omega^2) psi", max(res) < mp.mpf('1e-15'), f"max rel residual {mp.nstr(max(res), 3)}")
    # ---- F1s: the same identity, symbolic and exact: u = psi_x/psi rational, u_x + u^2 = Vhat + omega^2
    Nn = sum(sp.Rational(q.numerator, q.denominator) * r**(len(M.pn) - 1 - i) for i, q in enumerate(M.pn))
    Dd = sum(sp.Rational(q.numerator, q.denominator) * r**(len(M.pd) - 1 - i) for i, q in enumerate(M.pd))
    fr_ = (r + 2) / r
    uu = fr_ * (-sp.Rational(M.k, 2) + sp.Rational(M.k - 1) / (r + 2) + sp.diff(Nn, r) / Nn - sp.diff(Dd, r) / Dd)
    om_s = sp.Rational(M.om.numerator, M.om.denominator)
    sym = sp.cancel(fr_ * sp.diff(uu, r) + uu**2 - M.vh_expr - om_s**2)
    check(f"F1s l={l}: u_x + u^2 = Vhat + omega^2 as an exact rational identity (sympy cancel)", sym == 0)
    # ---- V1: the identity printed as Lemma V of the note, tested against this file's Vhat (exact, sympy)
    chi_ = M.chi
    c_ = M.c
    chi1, chi2 = sp.diff(chi_, r), sp.diff(chi_, r, 2)
    rhs_ = (r**2 * (r + 2)**2 * (2 * chi1**2 - chi_ * chi2) * (c_ * r - 6) - 2 * c_ * r**2 * (r + 2)**2 * chi1 * chi_
            - 2 * c_ * r * (r + 2) * chi_**2 + 2 * r * (r + 2) * chi1 * chi_ * (c_ * r - 6))
    if 'vcoef' in MUT:
        rhs_ = rhs_ - 2 * r * (r + 2) * chi1 * chi_ * (c_ * r - 6)
    Wn = sp.cancel(rhs_ / (c_ * r - 6))
    diff_ = sp.cancel(Wn / (r**4 * chi_**2) - M.vh_expr)
    check(f"V1 l={l}: Lemma V of the note, W/(r^4 chi^2) with (c r - 6) W = ..., equals my Vhat (exact)", diff_ == 0)
    # ---- F2: exact sign structure of Vhat = num/den, den > 0
    B = sp.Poly(sp.cancel(M.num.as_expr() / (r + 2)), r)
    m0 = min(mon[0] for mon in M.den.monoms())
    dq = sp.Poly(sp.cancel(M.den.as_expr() / r**m0), r)
    nroots = B.count_roots(0, None)
    check(f"F2a l={l}: den = r^{m0} * q with q > 0 on [0, oo); B has exactly 2 roots in [0, oo)",
          dq.count_roots(0, None) == 0 and dq.eval(0) > 0 and dq.LC() > 0 and nroots == 2 and B.eval(0) > 0 and B.LC() > 0,
          f"roots of q: {dq.count_roots(0, None)}, roots of B: {nroots}")
    rts = [mp.mpf(str(sp.N(q, 30))) for q in sp.Poly(B, r).real_roots() if q > 0]
    rts.sort()
    r_low, r_neg = rts[0], rts[1]
    print(f"   r_low = {mp.nstr(r_low, 12)}  x_low = {mp.nstr(x_mp(r_low), 12)}   r_neg = {mp.nstr(r_neg, 12)}  x_neg = {mp.nstr(x_mp(r_neg), 12)}")
    # r_a below r_low: B > 0 on (0, r_a]; r_e above r_neg: B > 0 on [r_e, oo)
    r_a = rat(r_low * mp.mpf('0.999'), 6)
    r_e = rat(r_neg * mp.mpf('1.00001'), 8)
    if 'xe' in MUT:
        r_e = rat(r_neg * mp.mpf('0.9'), 8)
    Ba = sp.Poly(B, r)
    ok_a = Ba.count_roots(0, sp.Rational(r_a.numerator, r_a.denominator)) == 0 and Ba.eval(0) > 0
    ok_e = Ba.count_roots(sp.Rational(r_e.numerator, r_e.denominator), None) == 0 and Ba.eval(sp.Rational(r_e.numerator, r_e.denominator)) > 0
    check(f"F2b l={l}: Vhat > 0 on (0, r_a], r_a = {float(r_a):.6f}", ok_a)
    check(f"F2c l={l}: Vhat > 0 on [r_e, oo), r_e = {float(r_e):.8f}", ok_e)
    x_a = hi(x_iv(I(r_a)))
    x_e = hi(x_iv(I(r_e)))
    x_a_lo = lo(x_iv(I(r_a)))
    # ---- grid: r_start .. r1 (geometric dl) then r1 .. r_e (geometric dr)
    r1 = rat(r_of_x_mp(mp.mpf(x1.numerator) / x1.denominator) * (1 - mp.mpf('1e-9') - mp.mpf(r1_shift)), 12)   # x(r1) <= x1
    assert hi(x_iv(I(r1))) <= mp.mpf(x1.numerator) / x1.denominator
    grid = []
    v = r1 / start_div
    while v < r1:
        grid.append(rat(v))
        v *= 1 + Fr(dl).limit_denominator(1000)
    j1 = len(grid)
    grid.append(r1)
    v = r1
    ratio = 1 + Fr(dr).limit_denominator(100000)
    while v < r_e:
        v *= ratio
        grid.append(rat(min(v, r_e)))
    grid[-1] = r_e
    n = len(grid) - 1
    print(f"   grid: {n} steps, x1-index {j1}, r_start {float(grid[0]):.4g}")
    Pups, dlo, dhi = [], [], []
    for k in range(n):
        Pm = M.sup_P(grid[k], grid[k + 1])
        if 'sign' in MUT:
            Pm = Pm - 2 * om**2
        if 'right' in MUT:
            Pm = hi(M.vhat_iv(I(grid[k + 1]))) + om**2
        Pups.append(Pm)
        dd = x_iv(I(grid[k + 1])) - x_iv(I(grid[k]))
        dlo.append(lo(dd))
        dhi.append(hi(dd))
    G, lam = staircase(Pups, dlo, dhi)
    if 'startfinite' in MUT:
        # pretend u(y_0) <= 1: restart the chain from G_0 = 1
        G = [None]
        full, peak = [], []
        for k in range(n):
            Gn, f, pk = step(Pups[k], dlo[k], dhi[k], mp.mpf(1) if k == 0 else G[-1])
            G.append(Gn); full.append(f); peak.append(pk)
        lam = [None] * (n + 1)
        lam[n] = mp.mpf(0)
        for j in range(n - 1, 0, -1):
            lam[j] = max(peak[j], full[j] + lam[j + 1])
    # ---- F3, psi, true quantities (own closed form)
    pf = lambda t: M.psi_unnorm(t)
    ex = mp.sqrt(mp.quad(lambda t: pf(t)**2 * t / (t + 2), [0, 0.5, 1, 2, 4, 8, 16, 32, mp.inf]))
    psi = lambda t: pf(t) / ex
    mon = lambda t: mp.diff(lambda s: mp.log(abs(psi(s))), t) * (1 + 2 / mp.mpf(t))     # u = psi_x/psi
    # maximum: scan then refine
    ts = [mp.mpf('1e-3') * mp.mpf(6000) ** (mp.mpf(i) / 799) for i in range(800)]
    vals = [psi(t) for t in ts]
    im = max(range(len(ts)), key=lambda i: vals[i])
    r_m = mp.findroot(mon, (ts[im - 1], ts[im + 1]), solver='anderson', tol=1e-30)
    x_m = x_mp(r_m)
    check(f"F3a l={l}: psi > 0 on a scan of 800 points", all(v > 0 for v in vals))
    check(f"F3b l={l}: x_a < x_m < x_e", x_a < x_m < x_e, f"x_a={mp.nstr(x_a, 8)} x_m={mp.nstr(x_m, 8)} x_e={mp.nstr(x_e, 8)}")
    ln_psimax = mp.log(psi(r_m))
    # ---- R1: G_k >= u_true(y_k)
    worst = mp.mpf(10**9)
    okR1 = True
    for k in range(1, n + 1):
        u = mon(mp.mpf(grid[k].numerator) / grid[k].denominator)
        if G[k] < u:
            okR1 = False
        worst = min(worst, (G[k] - u) / abs(u) if u != 0 else mp.mpf(10**9))
    check(f"R1 l={l}: G_k >= true u at every grid point", okR1, f"min relative slack {mp.nstr(worst, 5)}")
    # ---- R2: Lambda(y_j) >= true
    okR2 = True
    worst = mp.mpf(10**9)
    for j in range(max(j1, 2), n + 1, max(1, n // 40)):
        yj = mp.mpf(grid[j].numerator) / grid[j].denominator
        truth = ln_psimax - mp.log(psi(yj)) if yj < r_m else mp.mpf(0)
        worst = min(worst, lam[j] - truth)
        if lam[j] < truth:
            okR2 = False
    check(f"R2 l={l}: Lambda(y_j) >= ln psi_max - ln psi(y_j)", okR2, f"min slack {mp.nstr(worst, 5)} nats")
    # ---- Lemma R (rightward), for the part of the support that may lie right of x_m:  w <= Q_* = sqrt(omega^2 + R_a) on [x_a, oo)
    R_a = max(mp.mpf(0), M.sup_V_beyond(r_a))
    Qs = mp.sqrt(om**2 + R_a)
    if 'Qlow' in MUT:
        Qs = om
    print(f"   R_a = sup_(x >= x_a) Vhat+ <= {mp.nstr(R_a, 8)}  (= {mp.nstr(R_a / om**2, 5)} omega^2)   Q_* = {mp.nstr(Qs, 8)}")
    # sampled sup of Vhat beyond r_a (a check that can fail: the bound must exceed every sample)
    samp = max(M.vhat_mp(fm(r_a) * (1 + mp.mpf(i) / 50)) for i in range(0, 4000, 3))
    check(f"R4a l={l}: R_a >= sampled sup of Vhat on [r_a, 80 r_a]", R_a >= samp, f"R_a = {mp.nstr(R_a, 6)}, sample max = {mp.nstr(samp, 6)}")
    # w = -u_true <= Q_* at samples z >= x_a (Lemma R)
    wmax = max(-mon(fm(r_a) * (1 + mp.mpf(i) / 50)) for i in range(0, 1200, 3))
    check(f"R4b l={l}: true w = -psi'/psi <= Q_* at samples beyond x_a", wmax <= Qs, f"max w = {mp.nstr(wmax, 6)}, Q_* = {mp.nstr(Qs, 6)}")
    # ---- data term: h = 1 on [x1, x2].  For x in cell j: cost(x) <= max(Lambda_j, Q_*(x - x_a)^+)   (Lambda_j valid if x <= x_m,
    # the Q term if x >= x_m >= x_a)
    x1m, x2m = mp.mpf(x1.numerator) / x1.denominator, mp.mpf(x2.numerator) / x2.denominator
    D = mp.mpf(0)
    uses_Q = False
    cost_cells = []
    for j in range(j1, n):
        xa_, xb_ = lo(x_iv(I(grid[j]))), hi(x_iv(I(grid[j + 1])))
        a_, b_ = max(xa_, x1m), min(xb_, x2m)
        if b_ > a_:
            qterm = Qs * max(mp.mpf(0), b_ - x_a_lo)
            if 'noQ' in MUT:
                qterm = mp.mpf(0)
            if qterm > lam[j]:
                uses_Q = True
            cost = max(lam[j], qterm)
            cost_cells.append((a_, b_, cost))
            D += (lo(iv.mpf(b_) - iv.mpf(a_))) * mp.exp(-cost)
    print(f"   support [x1, x2] vs x_a = {mp.nstr(x_a_lo, 6)}, x_m = {mp.nstr(x_m, 6)}: Q-term used in some cell: {uses_Q}")
    # R4c: psi(x)/psi_max >= e^{-cost} on every cell (sampled at the cell ends)
    okc = all(psi(r_of_x_mp(xq)) / psi(r_m) >= mp.exp(-cst) for (aq, bq, cst) in cost_cells for xq in (aq, bq))
    check(f"R4c l={l}: psi(x) >= psi_max e^(-cost) on every data cell", okc)
    lnxe = mp.log(x_e + 1 / (2 * om))
    lower = -lnxe / 2 + mp.log(D)
    lower_crude = -lnxe / 2 - max(lam[j1], Qs * max(mp.mpf(0), x2m - x_a_lo)) + mp.log(x2m - x1m)
    # true overlap
    a_true = mp.quad(lambda t: psi(t) * t / (t + 2), [r_of_x_mp(x1m), r_of_x_mp(x2m)])
    ln_a = mp.log(a_true)
    check(f"R3 l={l}: lower bound <= ln a_l", lower <= ln_a, f"bound = {mp.nstr(lower, 8)}, ln a = {mp.nstr(ln_a, 8)}, gap = {mp.nstr(ln_a - lower, 5)}")
    print(f"   Lambda(x1) = {mp.nstr(lam[j1], 8)}  true Lambda = {mp.nstr(ln_psimax - mp.log(psi(mp.mpf(r1.numerator)/r1.denominator)), 8)}  "
          f"-1/2 ln(x_e + 1/2w) = {mp.nstr(-lnxe / 2, 8)}  ln psi_max = {mp.nstr(ln_psimax, 8)}")
    print(f"   crude bound (ln of the length times e^-Lambda(x1)) = {mp.nstr(lower_crude, 8)}")
    if noteform:
        quoted_lam = {2: mp.mpf('6.312'), 4: mp.mpf('1.780')}     # overlap575.md §3 table, column Lambda
        if l in quoted_lam:
            dlt = quoted_lam[l] - lam[j1]
            check(f"N1 l={l}: reviewer's staircase in the note's form: Lambda <= the note's {quoted_lam[l]} (reproduced or stronger)",
                  dlt > -mp.mpf('0.001'), f"mine {mp.nstr(lam[j1], 6)}, note - mine = {mp.nstr(dlt, 4)}")
            check(f"N1b l={l}: ... and not more than 0.05 stronger (a larger difference would point at a different construction)",
                  dlt < mp.mpf('0.05'))
        if l == 2:
            dlt = lower_crude - mp.mpf('-9.920')
            check("N2 l=2: the note's bound -9.920 is reproduced or beaten in the note's form (crude data term)", dlt > -mp.mpf('0.001'),
                  f"mine {mp.nstr(lower_crude, 6)}, mine - note = {mp.nstr(dlt, 4)}")
    return dict(l=l, tag=tag, bound=lower, crude=lower_crude, ln_a=ln_a, lam=lam[j1], x_low=x_mp(r_low), x_neg=x_mp(r_neg), x_m=x_m, x_e=x_e)


def run_S1(seed=1):
    """S6 of the note, tested by me: Y(d; a, G) increasing in a and G; in d it moves toward a."""
    rng = random.Random(seed)
    bad = 0
    for _ in range(4000):
        a = mp.mpf(rng.uniform(0.05, 20))
        G = mp.mpf(rng.uniform(0.0, 40))
        d = mp.mpf(rng.uniform(0.001, 2)) if a * 2 <= 8 else mp.mpf(rng.uniform(0.001, 8)) / a   # a d <= 8: below that e^{-2ad} is resolved at 40 digits
        e = mp.mpf('1e-8')
        Y = lambda a_, d_, G_: a_ * (G_ * mp.cosh(a_ * d_) + a_ * mp.sinh(a_ * d_)) / (a_ * mp.cosh(a_ * d_) + G_ * mp.sinh(a_ * d_))
        y0 = Y(a, d, G)
        if 'noS1' in MUT:
            if not (Y(a * (1 + e), d, G) < y0 and Y(a, d, G * (1 + e)) < y0):
                bad += 1
            continue
        if not (Y(a * (1 + e), d, G) > y0 and Y(a, d, G * (1 + e)) > y0):
            bad += 1
        s = Y(a, d * (1 + e), G) - y0
        if (G > a and s > 0) or (G < a and s < 0):
            bad += 1
        # ln phi increasing in a, G, d
        lp = lambda a_, d_, G_: mp.log(mp.cosh(a_ * d_) + G_ / a_ * mp.sinh(a_ * d_))
        if not (lp(a * (1 + e), d, G) > lp(a, d, G) and lp(a, d * (1 + e), G) > lp(a, d, G) and lp(a, d, G * (1 + e)) > lp(a, d, G)):
            bad += 1
    check("S1 Y, ln phi increasing in a, G; Y monotone in d toward a (4000 samples)", bad == 0, f"{bad} violations")


def run_X3(l):
    """psi of this file vs modes.psihat_unnorm (the repository's route); records the one import."""
    sys.path.insert(0, "/home/sprite/w578/phase2/ill_posed")
    import modes as RM
    M = Mode(l)
    q = []
    for rv in ('0.3', '1.0', '2.2', '4.0'):
        a = M.psi_unnorm(rv) / M.psi_unnorm('1.0')
        b = RM.psihat_unnorm(l, mp.mpf(rv)) / RM.psihat_unnorm(l, mp.mpf('1.0'))
        q.append(abs(a / b - 1))
    check(f"X3 l={l}: psi (closed form here) = modes.psihat_unnorm up to a constant", max(q) < mp.mpf('1e-20'), f"max rel diff {mp.nstr(max(q), 3)}")


def run_D1():
    """The note's printed data term against Theorem O's formula D' = int h exp(-Q_* (x - max(x1, x_c))^+), from the numbers printed in
    overlap575.md section 3 (omega, R_*/omega^2, x_c, ln D' column), data [0.02, 0.05]."""
    printed = {2: (2, 7.724, 0.40014, -3.507, -9.920), 3: (10, 5.985, 0.07944, -3.507, -6.497),
               4: (30, 5.344, 0.02644, -4.049, -4.573), 5: (70, 5.036, 0.01133, -6.645, -6.457)}
    x1, x2 = mp.mpf('0.02'), mp.mpf('0.05')

    def lnint(Q, x0):
        if x2 <= x0:
            return mp.log(x2 - x1)
        s_ = max(x1, x0)
        return mp.log(max(mp.mpf(0), x0 - x1) + (mp.exp(-Q * (s_ - x0)) - mp.exp(-Q * (x2 - x0))) / Q)

    print("\n=== D1: the note's printed ln D' against the formula of Theorem O' ===")
    for l, (w, rs, xc, lnD, bnd) in printed.items():
        Q = w * mp.sqrt(1 + rs)
        thm = lnint(Q, mp.mpf(max(x1, xc))) if 'xc2' not in MUT else lnint(Q, mp.mpf(xc))
        from_xc = lnint(Q, mp.mpf(xc))
        dec = Q * max(mp.mpf(0), x1 - mp.mpf(xc))
        if l <= 4:
            check(f"D1 l={l}: printed ln D' = ln int h e^(-Q_*(x - max(x1, x_c))+) (x1 <= x_c: the two forms agree)", abs(thm - lnD) < mp.mpf('0.002'),
                  f"printed {lnD}, formula {mp.nstr(thm, 5)}")
        else:
            check(f"D1 l={l}: printed ln D' differs from the formula by exactly the decay term Q_*(x1 - x_c) (it uses x_c as the origin)",
                  abs((thm - lnD) - dec) < mp.mpf('0.01') and abs(from_xc - lnD) < mp.mpf('0.002'),
                  f"printed {lnD}, formula {mp.nstr(thm, 5)}, from x_c {mp.nstr(from_xc, 5)}, decay term {mp.nstr(dec, 4)}")
            print(f"   -> with the formula's D' the l = {l} bound would be {mp.nstr(mp.mpf(bnd) + dec, 5)} (printed {bnd}); the printed bound is valid, 1.49 nats weaker")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default="")
    ap.add_argument("--l", default="2")
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--probe-shift", type=float, default=None, help="note-form run with x1's grid point rounded down by this fraction of r")
    ap.add_argument("--nsub", type=int, default=4, help="sub-intervals per step in the enclosure of sup V-hat")
    ap.add_argument("--start-div", type=int, default=10, help="probe mode: the grid starts at r(x1)/start_div")
    a = ap.parse_args()
    for m in filter(None, a.mutate.split(",")):
        MUT.add(m)
    if MUT:
        print("MUTATIONS:", sorted(MUT))
    global NSUB
    NSUB = a.nsub
    if a.probe_shift is not None:
        for l in [int(q) for q in a.l.split(",")]:
            o = run_real(l, dl=0.002, dr=0.002, start_div=a.start_div, noteform=True, r1_shift=a.probe_shift)
            print(f"PROBE shift {a.probe_shift} nsub {a.nsub} start_div {a.start_div}: l={l} Lambda(x1) = {mp.nstr(o['lam'], 6)}")
        return
    run_planted()
    run_S1()
    run_D1()
    out = []
    for l in [int(s) for s in a.l.split(",")]:
        try:
            out.append(run_real(l, dl=0.05 if a.fast else 0.02, dr=0.01 if a.fast else 0.002))
            if not a.fast:
                out.append(run_real(l, dl=0.002, dr=0.002, start_div=10, noteform=True))
        except Exception as e:      # a crash is a FAIL line, not a silent exit
            check(f"CRASH l={l}", False, repr(e))
        if not MUT:
            run_X3(l)
    print("\nSUMMARY")
    for o in out:
        print(f"  l={o['l']} [{o['tag']}]: bound {mp.nstr(o['bound'], 7)}  ln a_l {mp.nstr(o['ln_a'], 7)}  gap {mp.nstr(o['ln_a'] - o['bound'], 4)}  "
              f"Lambda(x1) {mp.nstr(o['lam'], 6)}  x_low {mp.nstr(o['x_low'], 5)} x_m {mp.nstr(o['x_m'], 5)} x_neg {mp.nstr(o['x_neg'], 5)} x_e {mp.nstr(o['x_e'], 5)}")
    if FAILS:
        print("FAILED:", FAILS)
        sys.exit(1)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
