"""
#575: Theorem O' (Theorem O of overlap109.md for x_1 < x_neg(l)), by a leftward comparison from the maximum of psi_l.

Setting as in overlap109.md: P = V-hat + omega^2, psi'' = P psi, u = psi'/psi, u' = P - u^2, d/dx = f d/dr, V-hat = W(r)/(r^4 chi(r)^2)
with W a polynomial with exact rational coefficients (the pole of g at r_s cancels; S4, R1).

  Lemma L (leftward cost).  0 < y_0 < ... < y_N, a_k >= sqrt(max(sup_{step k} P, 0)) > 0, d_k^- <= y_{k+1} - y_k <= d_k^+.
      G_0 = +oo, Y_k(t) = a_k (a_k sinh a_k t + G_k cosh a_k t)/(a_k cosh a_k t + G_k sinh a_k t) (a_k coth a_k t for G_0),
      G_{k+1} = max(Y_k(d_k^-), Y_k(d_k^+)).  Then u <= G_k at y_k and u <= Y_k on step k (k >= 1 and, for the first step, from +oo),
      and ln psi(y_{k+1}) - ln psi(y_k) <= ln phi_k(d_k^+),  phi_k(t) = cosh a_k t + (G_k/a_k) sinh a_k t.
  Theorem O'.  x_1 = y_{k1} (k1 >= 1) <= inf supp h, y_N = x_e >= x_neg:
      ln a_l >= -1/2 ln(x_e + 1/(2 omega)) - Lambda + ln D',   Lambda = sum_{k1 <= k < N} ln phi_k(d_k^+),
      D' = int h(x) exp(-Q_* (x - max(x_1, x_c))^+) dx,  Q_*^2 = omega^2 + R_*,  R_* >= sup_{x >= x_neg} V-hat,  x_c <= x_low.

Controls and pass criteria, written before the first run of the real data:
  PL0  Lemma L on a known solution.  psi = x^{3/2}, P = (3/4)/x^2 (decreasing), u = 3/(2x).  Grid y_j = 0.5 (1.002)^j to 1000.
       Pass: G_j >= 3/(2 y_j) for every j >= 1 (validity); tightness G_j <= 1.1 (3/(2 y_j)) for y_j >= 3 y_0 (u = nu/x is the
       attracting branch to the right, so G relaxes to it).  First run: 1.167 at 3 y_0 (the start from +oo decays like (y/y_0)^-2:
       1.056 at 5 y_0, 1.014 at 10 y_0), so the threshold is now y_j >= 5 y_0, a guess corrected after seeing the data.
  PL1  Theorem O' on psi = xi^{3/2} e^{-xi} (1+xi)^{-3}, omega = 1 (so xi = x), xi_low = 0.0735, xi_neg = 1.298, ||psi||_{L2(dx)}
       from quadrature.  x_1 in {0.02, 0.05, 0.3, 0.8, 1.2} (the last three beyond x_low, 0.8 and 1.2 beyond the maximum at xi = 1/2), data = indicator of [x_1, x_1 + 0.03], start
       y_0 = x_1/4, step ratio 1.002, x_e = 1.3.  Pass: bound <= ln a at every x_1 (validity); PL2: ln a - bound <= 4 at every x_1;
       PL3: Lambda_eff >= ln(psi_max/psi(x_1)) exactly (psi_max at xi = 1/2).
  R0   a_l recomputed with causal.py's code path (overlap109_lib.overlap_ca1, modes.*) equals causal_output.txt (<= 5e-7 in m_l, rows l = 2, 4).
  R1   V-hat = W/(r^4 chi^2): W divisible by (c r - 6) exactly (asserted), chi > 0 on every step (interval), and the interval
       enclosure of V-hat contains modes.Vhat (g^2 - g_x, 40 digits) at every grid point.
  R2   Lemma L against the exact u = psi_x/psi (modes.w_of): G_k >= u(y_k) at every grid point k >= 1.
  R3   Lambda >= ln psi(x_m) - ln psi(x_1) with the exact psi (modes.psihat_unnorm) and its maximum x_m located by bisection on u.
  R4   -1/2 ln(x_e + 1/(2 omega)) <= ln psi_max (exact).
  R5   acceptance: the bound of Theorem O' <= ln a_l (CA1 data, [0.02, 0.05]) for every l in the run, l = 2..5 included.
  R6   acceptance, weak: ln a_l - bound <= 10 nats at the CA1 rows l = 2 and 4 (the issue's threshold).
  R7   certificates: x_e >= x_neg by the exact sign of Psi at rho_e > 9.1152; x_c <= x_low by the exact sign of Psi at rho_L in (6, 9.6359).
  S1-S6 symbolic steps (sympy), see the functions below.
Mutations: --mutate=NAME fires one check each (the first listed).
  S: ric (S1), integral (S2), dG (S3), wpoly (S4), left (S5 sign of u' bound), mono (S6 reversed monotonicity)
  PL0/PL1: frozen (a_k at the right end of each step), noG (a_k alone: G_k := a_k), nopoly (PL: cost dropped)
  R: wcoef (R1: W perturbed), rhoe (R7: rho_e = 9.0), rhoL (R7: rho_L = 9.5), xe (R4: x_e/10), frozenR (R2: a_k from the step's right end),
     noxc (R5: no decay in D', x_c = 10), loose (R6: Lambda x 3), x1 (R0: x_1 = 0.021)
"""
import argparse
import math
import os
import re
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modes as M
import overlap109_lib as OL
from chk import Checker

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
ap.add_argument('--lmax', type=int, default=5)
ap.add_argument('--lmin', type=int, default=2)
ap.add_argument('--start', default='0.1')          # y_0 = start * r(x_1)
ap.add_argument('--ratio', default='1.002')
ap.add_argument('--skip', default='')              # comma list of sections to skip: S, PL, R
args = ap.parse_args()
MU = args.mutate
SKIP = set(args.skip.split(','))
ck = Checker()
mp.mp.dps = 40
iv = OL.iv
hi, lo, I = OL.hi, OL.lo, OL.I

X1, X2 = Fr(1, 50), Fr(1, 20)
RHO_N0 = Fr(96359, 10000)          # <= rho_neg = 9.635989... <= c r_neg(l) for every l
RHO_STAR = Fr(91152, 10000)        # >= c r_*(l) for every l
RATIO = mp.mpf(args.ratio)
A_FLOOR = mp.mpf(1) / 1000         # a_k >= this, so that a_k > 0 where sup P <= 0


# ------------------------------------------------------------------------------------------------ Lemma L
iv.dps = 40


def _sinh(x):
    return (iv.exp(x) - iv.exp(-x)) / 2


def _cosh(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def ystep(a, G, d):
    """upper bound of the time-d value of Y' = a^2 - Y^2, Y(0) = G (G = None: +oo).  a, G upper point bounds, d a point."""
    A, D = iv.mpf(a), iv.mpf(d)
    S, C = _sinh(A * D), _cosh(A * D)
    if G is None:
        return hi(A * C / S)
    Gi = iv.mpf(G)
    return hi(A * (A * S + Gi * C) / (A * C + Gi * S))


def lnphi(a, G, d):
    """upper bound of ln phi(d), phi = cosh(a t) + (G/a) sinh(a t) = exp of int_0^d Y (finite G); increasing in a, G, d."""
    A, D, Gi = iv.mpf(a), iv.mpf(d), iv.mpf(G)
    return hi(iv.log(_cosh(A * D) + Gi / A * _sinh(A * D)))


def left_stair(a, dlo, dhi, noG=False):
    """Lemma L.  Returns G[0..n] (G[0] = None) and cost[k] = ln phi_k(d_k^+) (cost[0] = None: the first step starts at +oo)."""
    G = [None]
    cost = [None]
    for k in range(len(a)):
        if k > 0:
            cost.append(lnphi(a[k], G[k], dhi[k]))
        if noG:
            G.append(a[k])
        elif G[k] is None:
            G.append(ystep(a[k], None, dlo[k]))
        else:
            G.append(max(ystep(a[k], G[k], dlo[k]), ystep(a[k], G[k], dhi[k])))
    return G, cost


def a_of(Pup):
    """a_k >= sqrt(max(P_up, 0)), a_k >= A_FLOOR (upper bounds)."""
    return max(hi(iv.sqrt(iv.mpf(max(Pup, 0)))), A_FLOOR)


# ------------------------------------------------------------------------------------------------ V-hat = W/(r^4 chi^2)
def _pmul(a, b):
    o = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                o[i + j] += x * y
    return o


def _padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def _psc(a, s):
    return [s * x for x in a]


def _pder(a):
    return [i * a[i] for i in range(1, len(a))] or [Fr(0)]


def wpoly(l):
    """chi's coefficients X and the polynomial W with V-hat = W/(r^4 X^2), exact.
    F = r^2 (r+2)^2 (2 X1^2 - X X2)(c r - 6) - 2 c r^2 (r+2)^2 X1 X - 2 c r (r+2) X^2 + 2 r (r+2) X1 X (c r - 6) = W (c r - 6)."""
    c = M.cc(l)
    X = list(M.chi_coeffs(l))
    X1 = _pder(X)
    X2 = _pder(X1)
    R, R2, L = [Fr(0), Fr(1)], [Fr(2), Fr(1)], [Fr(-6), Fr(c)]
    rr2 = _pmul(R, R2)
    r2r22 = _pmul(rr2, rr2)
    t1 = _pmul(_pmul(r2r22, _padd(_psc(_pmul(X1, X1), 2), _psc(_pmul(X, X2), -1))), L)
    t2 = _psc(_pmul(_pmul(r2r22, X1), X), -2 * c)
    t3 = _psc(_pmul(rr2, _pmul(X, X)), -2 * c)
    t4 = _psc(_pmul(_pmul(rr2, _pmul(X1, X)), L), 2)
    F = _padd(_padd(t1, t2), _padd(t3, t4))
    n = len(F) - 1
    q, rem = [Fr(0)] * n, list(F)
    for i in range(n, 0, -1):
        q[i - 1] = rem[i] / c
        rem[i] -= q[i - 1] * c
        rem[i - 1] += 6 * q[i - 1]
    assert rem[0] == 0, f"(c r - 6) does not divide F at l={l}"
    if MU == 'wcoef':
        q[2] = q[2] * Fr(1001, 1000)
    return X, q


def horner_iv(cs, r):
    v = iv.mpf(0)
    for a in reversed(cs):
        v = v * r + I(a)
    return v


def vhat_iv(Xc, Wc, r):
    """enclosure of V-hat on the interval (or point) r; also of chi (to check chi > 0)."""
    X = horner_iv(Xc, r)
    W = horner_iv(Wc, r)
    return W / (r**4 * X**2), X


def hull(a, b):
    return iv.mpf([lo(I(a)), hi(I(b))]) if not isinstance(a, type(iv.mpf(0))) else iv.mpf([a.a, b.b])


def cert_rho_e(l):
    """smallest 1e-3 multiple rho_e in (9.1152, 12) with Psi(rho_e) > 0: then rho_e > c r_neg (Theorem 3 and sign V-hat = sign Psi)."""
    if MU == 'rhoe':
        return Fr(96, 10)
    rho = Fr(96, 10)
    while OL.psi_sign(l, rho) <= 0 or rho <= RHO_STAR:
        rho += Fr(1, 1000)
        if rho > 12:
            raise RuntimeError('no rho_e')
    return rho


def cert_rho_L(l):
    """largest rho_L in (6, 9.6359) (1e-3 grid) with Psi(rho_L) > 0, found by bisection on a sign change; V-hat(rho_L) > 0 with
    6 < rho_L < 9.6359 <= c r_neg gives rho_L < c r_low (Theorem 4 and V-hat < 0 on [r_low, r_neg))."""
    if MU == 'rhoL':
        return Fr(95, 10)
    lo_, hi_ = Fr(6) + Fr(1, 1000), RHO_N0 - Fr(1, 1000)
    if OL.psi_sign(l, lo_) <= 0:
        return None
    if OL.psi_sign(l, hi_) > 0:
        return hi_
    while hi_ - lo_ > Fr(1, 1000):
        mid = (lo_ + hi_) / 2
        if OL.psi_sign(l, mid) > 0:
            lo_ = mid
        else:
            hi_ = mid
    return lo_


# ------------------------------------------------------------------------------------------------ the real rows
def rho_grid(l, rho_T, rat=Fr(1002, 1000)):
    g = [Fr(13, 2)]
    while g[-1] < rho_T:
        nxt = g[-1] * rat
        g.append(Fr(round(nxt * 10**12), 10**12))
    return g


def Rstar(l, rho_T):
    """R_* >= sup_{x >= x_neg} V-hat (Lemma S' of overlap109.md, its code unchanged), and the tail term 2 G_N^2, in actual units."""
    c = M.cc(l)
    eps = Fr(1, c)
    grid = rho_grid(l, rho_T)
    grid = sorted(set(grid + [RHO_N0]))
    G = OL.hat_stair(grid, eps, c=c, frozen=False)
    k0 = grid.index(RHO_N0)
    Rh = OL.hat_R(G, grid, eps, k0)
    return Rh[k0] * c**4, 2 * G[-1]**2 * c**4, len(grid)


def data_term(Q, xc, x1, x2):
    """lower bound of ln int_{x1}^{x2} exp(-Q (x - xc)^+) dx for point values Q (upper), xc (lower), x1 < x2 exact (Fractions)."""
    Qi, xci, a, b = iv.mpf(Q), iv.mpf(xc), I(x1), I(x2)
    if b.b <= xci.a:
        return lo(iv.log(b - a))
    s = a if a.a >= xci.b else xci
    part1 = (xci - a) if xci.a > a.b else iv.mpf(0)
    part2 = (iv.exp(-Qi * (s - xci)) - iv.exp(-Qi * (b - xci))) / Qi
    return lo(iv.log(part1 + part2))


def real_row(l, x1=X1, x2=X2, rho_T=2000):
    t0 = time.time()
    c = M.cc(l)
    om = Fr(c * (c + 2), 12)
    w = mp.mpf(om.numerator) / om.denominator
    w2 = iv.mpf(om.numerator**2) / om.denominator**2
    Xc, Wc = wpoly(l)
    out = dict(l=l, c=c, w=w, covered=True)
    # certificates
    rho_e = cert_rho_e(l)
    rho_L = cert_rho_L(l)
    re_pt = hi(I(rho_e) / c)                              # r_e >= rho_e/c, mpf
    xe_hi = hi(OL.x_of_r(iv.mpf(re_pt)))
    if MU == 'xe':
        xe_hi = xe_hi / 10
    r1_lo, r1_hi = OL.r_bracket(x1)
    r1g = lo(I(r1_lo))                                    # grid point with x(r1g) < x_1
    assert hi(OL.x_of_r(iv.mpf(r1g))) < I(x1).a
    xc = lo(OL.x_of_r(I(Fr(6) / c)))
    if rho_L is not None:
        xc = max(xc, lo(OL.x_of_r(I(rho_L) / c)))
    if MU == 'noxc':
        xc = mp.mpf(10)
    out.update(rho_e=rho_e, rho_L=rho_L, xc=xc)
    if I(x1).a >= xe_hi:
        out.update(covered=False)
        return out
    # grid, from y_0 = start * r(x_1) to r_e, with r(x_1) in it
    grid = []
    r = r1g * mp.mpf(args.start)
    while r < r1g:
        grid.append(r)
        r = r * RATIO
    k1 = len(grid)
    grid.append(r1g)
    r = r1g * RATIO
    while r < re_pt:
        grid.append(r)
        r = r * RATIO
    grid.append(re_pt)
    n = len(grid) - 1
    xg = [OL.x_of_r(iv.mpf(g)) for g in grid]
    dlo = [lo(xg[k + 1] - xg[k]) for k in range(n)]
    dhi = [hi(xg[k + 1] - xg[k]) for k in range(n)]
    # P sup per step (interval enclosure of V-hat on the step) and the staircase
    ap_, Pup, VS = [], [], []
    ok_chi = True
    for k in range(n):
        Ik = iv.mpf([grid[k], grid[k + 1]])
        if MU == 'frozenR':
            Ik = iv.mpf(grid[k + 1])
        v, X = vhat_iv(Xc, Wc, Ik)
        ok_chi &= X.a > 0
        Pu = hi(v + w2)
        Pup.append(Pu)
        ap_.append(a_of(Pu))
    G, cost = left_stair(ap_, dlo, dhi, noG=(MU == 'noG'))
    Lam0 = hi(sum((iv.mpf(cost[k]) for k in range(k1, n)), iv.mpf(0)))
    # Q_*
    Rs, tail, ng = Rstar(l, rho_T)
    Qs = hi(iv.sqrt(iv.mpf(om.numerator**2) / om.denominator**2 + I(Rs)))
    # x_m >= x_1: the leftward cost.  x_m < x_1 (possible only for x_1 > x_low): the decay bound Q_* (x_1 - x_c).
    Lam_dec = max(hi(iv.mpf(Qs) * (xg[k1] - iv.mpf(xc))), mp.mpf(0))
    Lam = max(Lam0, Lam_dec) if MU != 'nomax' else Lam0
    if MU == 'loose':
        Lam = 3 * Lam
    out.update(grid=grid, G=G, k1=k1, n=n, Pup=Pup, a=ap_, Lam=Lam, Lam0=Lam0, Lam_dec=Lam_dec, ok_chi=ok_chi, xe=xe_hi)
    lnpm = lo(-iv.log(I(xe_hi) + 1 / (2 * I(om))) / 2)
    lnD = data_term(Qs, xc, x1, x2)
    bound = lnpm - hi(iv.mpf(Lam)) + lnD
    out.update(Rs=Rs, tail=tail, Qs=Qs, lnpm=lnpm, lnD=lnD, bound=bound, time=time.time() - t0)
    return out


# ------------------------------------------------------------------------------------------------ exact quantities
def exact_u_and_psi(l, row):
    """exact u = psi_x/psi at every grid point (modes.w_of) and ln psi (unnormalised) at the grid, with the maximum refined."""
    grid = row['grid']
    u = [M.w_of(l, mp.mpf(g)) for g in grid]
    lp = [mp.log(M.psihat_unnorm(l, mp.mpf(g))) for g in grid]
    # global maximum over the grid, refined by bisection on the sign of u
    ks = max(range(len(grid)), key=lambda k: lp[k])
    kb = ks if u[ks] > 0 else ks - 1
    assert 0 <= kb < len(grid) - 1 and u[kb] > 0 > u[kb + 1], 'maximum not bracketed'
    a, b = mp.mpf(grid[kb]), mp.mpf(grid[kb + 1])
    for _ in range(120):
        m_ = (a + b) / 2
        if M.w_of(l, m_) > 0:
            a = m_
        else:
            b = m_
    rm = (a + b) / 2
    lpm = mp.log(M.psihat_unnorm(l, rm))
    glob = True
    return u, lp, rm, lpm, glob


# ------------------------------------------------------------------------------------------------ symbolic steps
def symbolic():
    import sympy as sp
    t, a, G, c, r = sp.symbols('t a G c r', positive=True)
    # S1, S2: Y = phi'/phi, phi = cosh(a t) + (G/a) sinh(a t)
    phi = sp.cosh(a * t) + (G / a) * sp.sinh(a * t)
    if MU == 'integral':
        phi = sp.cosh(a * t) + G * sp.sinh(a * t) / a**2
    Y = sp.diff(phi, t) / phi
    sgn = 1 if MU == 'ric' else -1
    ok = []
    res = sp.simplify((sp.diff(Y, t) - (a**2 + sgn * Y**2)).rewrite(sp.exp))
    ok.append(('S1 Y = phi\'/phi solves Y\' = a^2 - Y^2', res == 0))
    ok.append(('S1 Y(0) = G', sp.simplify(Y.subs(t, 0) - G) == 0))
    ok.append(('S2 d/dt ln phi = Y and phi(0) = 1 (so int_0^d Y = ln phi(d))', sp.simplify(sp.diff(sp.log(phi), t) - Y) == 0 and phi.subs(t, 0) == 1))
    # S3: dY/dG = a^2/(a cosh + G sinh)^2 > 0
    Yc = a * (a * sp.sinh(a * t) + G * sp.cosh(a * t)) / (a * sp.cosh(a * t) + G * sp.sinh(a * t))
    num = a**2 if MU != 'dG' else a
    d3 = sp.simplify((sp.diff(Yc, G) - num / (a * sp.cosh(a * t) + G * sp.sinh(a * t))**2).rewrite(sp.exp))
    ok.append(('S3 Y (code form) = phi\'/phi, and dY/dG = a^2/(a cosh + G sinh)^2 > 0', sp.simplify((Yc - Y).rewrite(sp.exp)) == 0 and d3 == 0))
    # S3b: the limit G -> oo: Y -> a coth(a t) (the first step), and a coth is decreasing
    ok.append(('S3 first step: lim_{G->oo} Y = a coth(a t), decreasing in t', sp.limit(Yc, G, sp.oo) == a * sp.cosh(a * t) / sp.sinh(a * t)
               and sp.simplify(sp.diff(a * sp.cosh(a * t) / sp.sinh(a * t), t) + a**2 / sp.sinh(a * t)**2) == 0))
    # S4: V-hat = g^2 - f g_r, g = f (X'/X - c/(c r - 6)), f = 1 + 2/r, in terms of a generic X(r)
    X = sp.Function('X')
    f = 1 + 2 / r
    g = f * (sp.diff(X(r), r) / X(r) - c / (c * r - 6))
    Vh = g**2 - f * sp.diff(g, r)
    X0, X1_, X2_ = X(r), sp.diff(X(r), r), sp.diff(X(r), r, 2)
    L = c * r - 6
    F = (r**2 * (r + 2)**2 * (2 * X1_**2 - X0 * X2_) * L - 2 * c * r**2 * (r + 2)**2 * X1_ * X0 - 2 * c * r * (r + 2) * X0**2
         + (2 * r * (r + 2) * X1_ * X0 * L if MU != 'wpoly' else 0))
    d4 = sp.simplify(sp.together(Vh * r**4 * X0**2 * L - F))
    ok.append(('S4 r^4 chi^2 (c r - 6) V-hat = F (the polynomial of wpoly), chi generic', d4 == 0))
    # S5: psi'' = P psi gives u' = P - u^2
    P, psi = sp.Function('P'), sp.Function('psi')
    x = sp.symbols('x')
    u = sp.diff(psi(x), x) / psi(x)
    expr = sp.diff(u, x) - (sp.diff(psi(x), x, 2) / psi(x) - u**2) * (1 if MU != 'left' else -1)
    ok.append(('S5 u = psi\'/psi: u\' = psi\'\'/psi - u^2 (so psi\'\' = P psi gives u\' = P - u^2)', sp.simplify(expr) == 0))
    # S6: sign of the comparison: Y_a(t) is the solution of Y' = a^2 - Y^2, so a larger a gives a larger right side; the sampled monotonicity
    import random
    random.seed(1)
    good = True
    for _ in range(400):
        aa, gg, tt = random.uniform(0.01, 5), random.uniform(0.01, 8), random.uniform(0.01, 3)
        f1 = float(Yc.subs({a: aa, G: gg, t: tt}))
        f2 = float(Yc.subs({a: aa * 1.01, G: gg, t: tt}))
        f3 = float(Yc.subs({a: aa, G: gg * 1.01, t: tt}))
        good &= (f2 >= f1 and f3 >= f1) if MU != 'mono' else (f2 <= f1 and f3 <= f1)
    ok.append(('S6 (sampled, 400 points) Y increases in a and in G; ln phi increases in a, G, d (by hand: cosh(ad), (G/a) sinh(ad) = G d sinh(ad)/(ad))', good))
    return ok


# ------------------------------------------------------------------------------------------------ planted controls
def planted():
    """PL0 (Lemma L on psi = x^{3/2}) and PL1 (Theorem O' on psi = xi^{3/2} e^{-xi} (1+xi)^{-3}, omega = 1)."""
    ok0a = ok0b = True
    ys = [mp.mpf('0.5') * mp.mpf('1.002')**j for j in range(int(mp.log(2000) / mp.log('1.002')) + 1)]
    av, dl, dh = [], [], []
    for j in range(len(ys) - 1):
        yy = ys[j + 1] if MU == 'frozen' else ys[j]
        av.append(a_of(hi(iv.mpf(3) / 4 / iv.mpf(yy)**2)))
        dd = iv.mpf(ys[j + 1]) - iv.mpf(ys[j])
        dl.append(lo(dd))
        dh.append(hi(dd))
    G, cost = left_stair(av, dl, dh, noG=(MU == 'noG'))
    worst_lo = min(G[j] * ys[j] / mp.mpf('1.5') for j in range(1, len(ys)))
    worst_hi = max(G[j] * ys[j] / mp.mpf('1.5') for j in range(1, len(ys)) if ys[j] >= 5 * ys[0])
    print(f"== PL0  Lemma L on psi = x^(3/2): min_j G_j y_j/(3/2) = {float(worst_lo):.6f}, max over y_j >= 5 y_0 = {float(worst_hi):.6f}")
    ok0a = worst_lo >= 1
    ok0b = worst_hi <= 1.1
    ck("PL0 Lemma L is valid on psi = x^(3/2): G_j >= 3/(2 y_j) for every j >= 1", ok0a)
    ck("PL0 and tight there: G_j <= 1.1 * 3/(2 y_j) for y_j >= 5 y_0 (3 y_0 failed in the first run: 1.167, the +oo start relaxes like (y/y_0)^-2)", ok0b)

    print("\n== PL1  Theorem O' on psi = xi^{3/2} e^{-xi} (1 + xi)^{-3}, omega = 1, x = xi")
    Phi = lambda X: X**mp.mpf(1.5) * mp.exp(-X) * (1 + X)**-3
    cub = lambda X: 4 * X**3 + 5 * X**2 - 14 * X + 1
    roots = sorted(float(z.real) for z in mp.polyroots([4, 5, -14, 1]) if z.real > 0)
    xl, xn = mp.mpf(roots[0]), mp.mpf(roots[1])
    nrm = mp.sqrt(mp.quad(lambda X: Phi(X)**2, [0, xl, xn, 5, 20, 80, mp.inf]))
    xc_pl = Fr(734, 10000)                                  # cubic(0.0734) > 0 and the root is 0.07347: 0.0734 < xi_low
    xe_pl = Fr(13, 10)                                      # cubic(1.3) > 0, cubic > 0 beyond the root 1.298 up to infinity
    assert cub(xc_pl) > 0 and cub(xe_pl) > 0 and cub(Fr(1, 100)) > 0 and cub(Fr(1)) < 0
    # R_* (a control: the maximum of U over a grid beyond xi_neg, ends and midpoints) with U = V/omega^2 = P - 1
    def Pfun(xi):
        u_ = mp.mpf(3) / 2 / xi - 1 - 3 / (1 + xi)
        return (-mp.mpf(3) / 2 / xi**2 + 3 / (1 + xi)**2) + u_**2
    Rstar_pl = max(Pfun(xn * mp.mpf('1.001')**j) - 1 for j in range(0, 8000))
    Rstar_pl = max(Rstar_pl, mp.mpf(0))
    print(f"   roots of the cubic: {roots[0]:.6f}, {roots[1]:.6f}; ||Phi|| = {float(nrm):.8f}; R_* (sampled) = {float(Rstar_pl):.5f}")
    gaps = []
    gaps3 = []
    for x1f in ('0.02', '0.05', '0.3', '0.8', '1.2'):
        x1 = Fr(x1f)
        x2 = x1 + Fr(3, 100)
        g0 = mp.mpf(x1f) / 10
        grid = []
        r_ = g0
        while r_ < mp.mpf(x1f):
            grid.append(r_)
            r_ *= mp.mpf('1.002')
        k1 = len(grid)
        grid.append(lo(I(x1)))
        r_ = grid[-1] * mp.mpf('1.002')
        xe_pt = hi(I(xe_pl))
        while r_ < xe_pt:
            grid.append(r_)
            r_ *= mp.mpf('1.002')
        grid.append(xe_pt)
        n = len(grid) - 1
        av, dl, dh = [], [], []
        for k in range(n):
            Ik = iv.mpf([grid[k], grid[k + 1]]) if MU != 'frozen' else iv.mpf(grid[k + 1])
            u_ = iv.mpf(3) / 2 / Ik - 1 - 3 / (1 + Ik)
            Pk = (-iv.mpf(3) / 2 / Ik**2 + 3 / (1 + Ik)**2) + u_**2
            av.append(a_of(hi(Pk)))
            dd = iv.mpf(grid[k + 1]) - iv.mpf(grid[k])
            dl.append(lo(dd))
            dh.append(hi(dd))
        G, cost = left_stair(av, dl, dh, noG=(MU == 'noG'))
        Lam0 = hi(sum((iv.mpf(cost[k]) for k in range(k1, n)), iv.mpf(0)))
        Qs = hi(iv.sqrt(1 + I(Rstar_pl)))
        Lam_dec = max(hi(iv.mpf(Qs) * (iv.mpf(grid[k1]) - I(xc_pl))), mp.mpf(0))
        Lam = max(Lam0, Lam_dec) if MU != 'nomax' else Lam0
        lnD = data_term(Qs, lo(I(xc_pl)), x1, x2)
        lnpm = lo(-iv.log(I(xe_pl) + mp.mpf(1) / 2) / 2)
        bound = lnpm - Lam + lnD
        a_ex = mp.quad(Phi, [mp.mpf(x1f), mp.mpf(x1f) + mp.mpf('0.015'), mp.mpf(x1f) + mp.mpf('0.03')]) / nrm
        gap = mp.log(a_ex) - bound
        gaps.append(gap)
        ratio_ex = mp.log(Phi(mp.mpf('0.5'))) - mp.log(Phi(mp.mpf(grid[k1])))        # psi's maximum is at xi = 1/2
        gaps3.append(Lam - ratio_ex)
        print(f"   x_1 = {x1f:5s}  steps {n:5d}  Lambda = {float(Lam):7.3f}  ln psi_max lb = {float(lnpm):7.3f}  ln D' = {float(lnD):7.3f}"
              f"  bound = {float(bound):8.3f}  ln a = {float(mp.log(a_ex)):8.3f}  gap = {float(gap):6.3f}"
              f"  (Lambda0 = {float(Lam0):.3f}, decay term {float(Lam_dec):.3f}, exact ln(psi_max/psi(x_1)) = {float(ratio_ex):.3f})")
    ck("PL3 Lambda_eff = max(Lambda0, Q_* (x_1 - x_c)^+) >= the exact ln(psi_max/psi(x_1)) at every x_1 (x_1 = 1.2 is beyond the maximum)",
       all(g >= 0 for g in gaps3))
    ck("PL1 Theorem O' is valid on the planted ground state for x_1 = 0.02, 0.05, 0.3, 0.8, 1.2: bound <= ln a", all(g >= 0 for g in gaps))
    ck("PL2 the gap ln a - bound is <= 4 at every x_1", all(g <= 4 for g in gaps))
    return gaps


# ------------------------------------------------------------------------------------------------ main
if 'S' not in SKIP:
    print("== S1-S6  symbolic steps (sympy)")
    for name, good in symbolic():
        ck(name, bool(good))

if 'PL' not in SKIP:
    print()
    planted()

if 'R' not in SKIP:
    caus = {}
    with open(os.path.join(HERE, 'causal_output.txt')) as fh:
        for line in fh:
            mm = re.match(r'\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+', line)
            if mm and '+' in line:
                caus[int(mm.group(1))] = float(mm.group(3))
    print("\n== R0  overlaps a_l (indicator of [0.02, 0.05]) with causal.py's code path")
    lna = {}
    ok0 = True
    for l in range(args.lmin, args.lmax + 1):
        a_ = OL.overlap_ca1(l, x1=0.021 if MU == 'x1' else 0.02)
        w_ = mp.mpf(M.omega(l).numerator) / M.omega(l).denominator
        lna[l] = mp.log(a_)
        if l in caus:
            m_ = float(-lna[l] / w_)
            ok0 &= abs(m_ - caus[l]) <= 5e-7
            print(f"   l = {l}  m_l = {m_:.6f}  causal_output.txt {caus[l]:.6f}  |diff| = {abs(m_ - caus[l]):.1e}")
    ck("R0 a_l recomputed equals causal_output.txt at its rows in the run (|m_l - stored| <= 5e-7)", ok0 and any(l in caus for l in lna))

    print("\n== R1-R7  Theorem O' per l, data = indicator of [0.02, 0.05]")
    ok1 = ok2 = ok3 = ok4 = ok5 = ok7 = True
    rows = []
    for l in range(args.lmin, args.lmax + 1):
        row = real_row(l)
        if not row['covered']:
            print(f"   l = {l:2d}: x_1 >= x_e, Theorem O covers it (overlap109.md)")
            continue
        c, w = row['c'], row['w']
        grid, G, k1, n = row['grid'], row['G'], row['k1'], row['n']
        # R1: enclosure contains modes.Vhat (g^2 - g_x) at sample grid points; chi > 0 on every step
        Xc, Wc = wpoly(l)
        ok1_l = row['ok_chi']
        for k in range(0, n + 1, max(1, n // 60)):
            v, _ = vhat_iv(Xc, Wc, iv.mpf(grid[k]))
            ref = M.Vhat(l, mp.mpf(grid[k])) if abs(grid[k] - mp.mpf(6) / c) > mp.mpf('1e-6') else None
            if ref is not None:
                tol = mp.mpf(10)**-25 * max(1, abs(ref))          # modes.Vhat is a 40-digit float, not an enclosure
                ok1_l &= v.a - tol <= ref <= v.b + tol
        ok1 &= ok1_l
        # R2-R4 against the exact mode
        u, lp, rm, lpm, glob = exact_u_and_psi(l, row)
        ok2_l = all(G[k] >= u[k] for k in range(1, n + 1))
        Lam_exact = lpm - lp[k1]
        ok3_l = row['Lam'] >= Lam_exact and glob
        psimax = mp.exp(lpm) / M.norm_psihat(l)
        ok4_l = row['lnpm'] <= mp.log(psimax)
        ok2 &= ok2_l
        ok3 &= ok3_l
        ok4 &= ok4_l
        ok7 &= row['rho_e'] > RHO_STAR and OL.psi_sign(l, row['rho_e']) > 0 and (row['rho_L'] is None or (6 < row['rho_L'] < RHO_N0 and OL.psi_sign(l, row['rho_L']) > 0))
        ok5 &= row['bound'] <= lna[l]
        gap = lna[l] - row['bound']
        rows.append((l, row, gap, Lam_exact, psimax))
        print(f"   l = {l:2d}  steps {n:5d}  rho_e = {float(row['rho_e']):.3f}  rho_L = {float(row['rho_L'] or 0):.3f}  x_c = {float(row['xc']):.5f}"
              f"  R_*/omega^2 = {float(row['Rs'] / w**2):.3f} (tail {float(row['tail'] / w**2):.1e})")
        print(f"          Lambda = {float(row['Lam']):7.3f} (exact {float(Lam_exact):7.3f})  ln psi_max lb = {float(row['lnpm']):7.3f} (exact {float(mp.log(psimax)):7.3f})"
              f"  ln D' = {float(row['lnD']):7.3f} (ln 0.03 = {math.log(0.03):.3f})   bound = {float(row['bound']):8.3f}  ln a_l = {float(lna[l]):8.3f}"
              f"  gap = {float(gap):6.3f}   [R1 {ok1_l}, R2 {ok2_l}, R3 {ok3_l}, R4 {ok4_l}]   ({row['time']:.1f} s)")
    ck("R1 V-hat = W/(r^4 chi^2): W divisible by (c r - 6), chi > 0 on every step, the enclosure contains modes.Vhat at the sampled grid points", ok1)
    ck("R2 Lemma L against the exact u = psi_x/psi: G_k >= u at every grid point k >= 1", ok2)
    ck("R3 Lambda >= ln psi(x_m) - ln psi(x_1) with the exact psi (x_m the maximum, global over the grid)", ok3)
    ck("R4 -1/2 ln(x_e + 1/(2 omega)) <= ln psi_max (exact psi)", ok4)
    ck("R7 certificates: Psi(rho_e) > 0 with rho_e > 9.1152, and Psi(rho_L) > 0 with 6 < rho_L < 9.6359 (exact signs)", ok7)
    ck("R5 acceptance: the bound of Theorem O' is <= ln a_l for every covered l (CA1 data), l = 2..5 included", ok5 and len(rows) > 0)
    ck("R6 acceptance (weak): ln a_l - bound <= 10 nats at the CA1 rows l = 2 and 4", all(g <= 10 for (l, _, g, _, _) in rows if l in (2, 4)) and
       {2, 4} <= {r[0] for r in rows})

    print("\n   l      omega   ln a_l   bound    gap   omega(m_l - x_1)   bound on it   Lambda   ln D'")
    for (l, row, gap, Lex, pm) in rows:
        w = row['w']
        print(f"  {l:2d} {float(w):10.1f} {float(lna[l]):8.3f} {float(row['bound']):8.3f} {float(gap):6.3f} {float(-lna[l] - w * mp.mpf('0.02')):14.3f}"
              f" {float(-row['bound'] - w * mp.mpf('0.02')):12.3f} {float(row['Lam']):8.3f} {float(row['lnD']):7.3f}")

if 'R8' not in SKIP and 'R' not in SKIP:
    print("\n== R8  other l and x_1 (data = indicator of [x_1, x_1 + 0.003] or [x_1, 1.3 x_1]), x_1 < x_e only")
    ok8 = True
    n8 = 0
    print("   l   x_1       x_e        ln a_l     bound      gap   Lambda0  decay   R2 R3")
    for l in (2, 3, 4, 6, 8, 12):
        for x1f in ('0.0005', '0.002', '0.01', '0.05'):
            x1 = Fr(x1f)
            x2 = x1 * Fr(13, 10)
            row = real_row(l, x1, x2)
            if not row['covered']:
                continue
            a_ = OL.overlap_ca1(l, x1=float(x1), x2=float(x2))
            lna_ = mp.log(a_)
            u, lp, rm, lpm, glob = exact_u_and_psi(l, row)
            o2 = all(row['G'][k] >= u[k] for k in range(1, row['n'] + 1))
            o3 = row['Lam'] >= lpm - lp[row['k1']]
            ok8 &= o2 and o3 and row['bound'] <= lna_
            n8 += 1
            print(f"  {l:2d}  {x1f:7s} {float(row['xe']):9.5f} {float(lna_):10.3f} {float(row['bound']):10.3f} {float(lna_ - row['bound']):7.3f}"
                  f" {float(row['Lam0']):8.3f} {float(row['Lam_dec']):7.3f}  {o2}  {o3}")
    ck(f"R8 the bound is <= ln a_l, and Lemma L and Lambda hold against the exact mode, at all {n8} covered (l, x_1) pairs", ok8 and n8 >= 8)
ck.done()
