"""
#109: the l-uniform constant K(L_0) of Corollary U, the polynomial bound P(l) of Proposition P, and the explicit L(delta)
of Corollary D, checked against the per-l computation and the real overlaps.

  K(L_0) = 1/2 ln((1 + 2 e0) rho_e^2/48 + 1/2) - 3 (1 + 2 e0)/(4 (1 + 3 e0)) + C_hump + C_steps + T, e0 = 1/c(L_0), valid for
  every l >= L_0 with c(l) r(x_1) >= rho_e(L_0):
    rho_e(L_0) >= c r_neg(L_0) >= c r_neg(l) (certified exact sign for L_0 <= 100; rho_neg + 6.101/c for L_0 >= 500, Theorem M);
    Lemma S at e0 with step lengths (rho_{k+1}^2 - rho_k^2)/(2 (2 + e0 rho_{k+1})) (<= c^2 dx for every eps <= e0) and
    Lemma S' with V at eps = 0 (V increases in eps, S6), on rho_k = 6.5 (1.002)^k up to rho_T = 2000;
    C_hump = (sqrt(1/144 + R_k0) - 1/12)(rho_e^2/4 - 9/(1 + 3 e0)), C_steps = sum (sqrt(1/144 + R_k) - 1/12)(rho_{k+1}^2 - rho_k^2)/4;
    T = 12 (1+t)/(th^2 (th rho_T - 6)) + 48 (1 + 1/t)(1/rho_T^2 + e0/rho_T)/(1 - th^2)^2, th = 0.9, t = 1.5 (S10).
  P(l) = 16 (l^2 + l)(2 + s)/s^3 + 16/x_1^2, s = sqrt(2 x_1), for c(l) s >= 12 (S11).
  Corollary D for the CA1 indicator: a_l >= e^{-omega (x_1 + delta)} whenever
    omega delta >= 1/2 ln omega + K(L_0) + 1/2 ln(1 + P(l)/omega^2) - ln(1 - e^{-0.03 omega}),
  with K(L_0) for the largest tabulated L_0 <= l, and L(delta) is the least l >= 8 from which this holds up to l = 10^4 (the
  left side grows like l^4, the right side like ln l).

  U1 written before the run: K(6) <= 6.
  U2 the uniform staircase dominates the per-l one: R_U(k) >= R_l(k) at every shared grid point and K(6) >= K_l (the per-l K with
     the exact eps and step lengths) for every l = 6..40.
  U3 Corollary U with K(6) is <= ln a_l for every l = 6..40 (a_l recomputed with causal.py's code path).
  U4 P(l) >= sup_{x >= x_1} V-hat (dense float sample to r = 200) for l = 8..40.
  U5 for delta/x_1 in {0.1, 0.25, 0.5, 1, 2}: a_l >= e^{-omega (x_1 + delta)} for every l in [L(delta), 40] (real overlaps).
Mutations: --mutate=loose (U1: C times 2) | eps (U2: the uniform staircase at e0/2) | omega (U3: 0.99 omega in the
  exponent) | P (U4: P/100) | Ldelta (U5: + 1/2 ln omega replaced by - 1/2 ln omega in the condition)
"""
import argparse
import os
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modes as M
import fastmodes as FM
import overlap109_lib as OL
from chk import Checker

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
ap.add_argument('--lmax', type=int, default=40)
MU = ap.parse_args().mutate
ck = Checker()
mp.mp.dps = 40
iv = OL.iv

X1, X2 = Fr(1, 50), Fr(1, 20)
RHO_N0 = Fr(96359, 10000)
RHO_T = Fr(2000)
RATIO = Fr(1002, 1000)
TH, TT = Fr(9, 10), Fr(3, 2)
LMIN, LMAX = 6, ap.parse_args().lmax

grid = [Fr(13, 2)]
while grid[-1] < RHO_T:
    grid.append(grid[-1] * RATIO)
grid[-1] = RHO_T
grid = sorted(set(grid + [RHO_N0]))
k0 = grid.index(RHO_N0)
N = len(grid) - 1


def rho_e_of(L0):
    """certified upper bound of c r_neg(L0) (hence of c r_neg(l) for every l >= L0)."""
    c = M.cc(L0)
    if L0 >= 500:
        return Fr(9635989443, 10**9) + Fr(6101, 1000) / c          # Theorem M: 0 < c r_neg - rho_neg <= 6.101/c
    rr = np.linspace(9.2, 11.0, 20001) / c
    vv = FM.vhat(L0, rr)
    i0 = int(np.nonzero(vv > 0)[0][0])
    re_ = Fr(round(rr[i0] * c * 10**9) + 1, 10**9)
    assert OL.psi_sign(L0, re_) > 0 and re_ > Fr(91152, 10000)
    return re_


def tail(e0):
    return OL.hi(12 * (1 + OL.I(TT)) / (OL.I(TH)**2 * (OL.I(TH) * OL.I(RHO_T) - 6))
                 + 48 * (1 + 1 / OL.I(TT)) * (1 / OL.I(RHO_T)**2 + OL.I(e0) / OL.I(RHO_T)) / (1 - OL.I(TH)**2)**2)


def K_parts(Rh, rho_e, e0, lengths):
    """C_hump, C_steps and K from R (hat units) and the step lengths (upper bounds of c^2 dx)."""
    Lh = OL.hi(OL.I(rho_e)**2 / 4 - 9 / (1 + 3 * OL.I(e0)))
    Ch = OL.cost(Fr(1, 12), [Rh[k0]], [Lh])
    Cs = OL.cost(Fr(1, 12), Rh[k0:N], lengths[k0:N])
    T = tail(e0)
    K = OL.hi(iv.log((1 + 2 * OL.I(e0)) * OL.I(rho_e)**2 / 48 + OL.I(Fr(1, 2))) / 2
              - 3 * (1 + 2 * OL.I(e0)) / (4 * (1 + 3 * OL.I(e0))) + iv.mpf(Ch) + iv.mpf(Cs) + iv.mpf(T))
    return Ch, Cs, T, K


Lu = [OL.hi((OL.I(grid[k + 1])**2 - OL.I(grid[k])**2) / 4) for k in range(N)]

# ------------------------------------------------------------------ K(L_0)
print("== U1  K(L_0), valid for every l >= L_0 with c(l) r(x_1) >= rho_e(L_0)")
print(f"   grid: {N} steps on [6.5, {float(RHO_T):.0f}], rho_k0 = {float(RHO_N0)}, tail th = {float(TH)}, t = {float(TT)}")
print("   L_0      e0         rho_e     R(x_neg)/w^2   C_hump   C_steps    T       K(L_0)")
KU = {}
RU6 = None
for L0 in (6, 8, 12, 24, 40, 100, 1000):
    t0 = time.time()
    c0 = M.cc(L0)
    e0 = Fr(1, c0)
    eV = e0 / 2 if MU == 'eps' else e0
    rho_e = rho_e_of(L0)
    G = OL.hat_stair(grid, eV, eps_len=eV)
    Rh = OL.hat_R(G, grid, 0, k0)
    Ch, Cs, T, K = K_parts(Rh, rho_e, e0, Lu)
    if MU == 'loose':
        K = K + Ch + Cs
    KU[L0] = (K, rho_e)
    if L0 == 6:
        RU6 = Rh
    print(f"  {L0:5d}  {float(e0):.6f}  {float(rho_e):10.6f}  {float(Rh[k0]) * 144:10.3f}  {float(Ch):8.4f} {float(Cs):8.4f} {float(T):8.4f}"
          f"  {float(K):8.4f}   ({time.time() - t0:.1f} s)")
ck("U1 K(6) <= 6 (declared before the run)", KU[6][0] <= 6)

# ------------------------------------------------------------------ U2 per-l staircases on the same grid
print("\n== U2  per-l staircase (exact eps and step lengths) against the uniform one at L_0 = 6")
ok2 = True
Kl = {}
for l in range(LMIN, LMAX + 1):
    c = M.cc(l)
    eps = Fr(1, c)
    G = OL.hat_stair(grid, eps, c=c)
    Rl = OL.hat_R(G, grid, eps, k0)
    xg = [OL.x_of_r(OL.I(g / c)) for g in grid]
    Ll = [OL.hi((xg[k + 1] - xg[k]) * c**2) for k in range(N)]
    rho_e_l = rho_e_of(l)
    # the per-l K uses the exact omega-hat, x_e, x_s of this l
    omh = Fr(c + 2, 12 * c)
    xe = OL.x_of_r(OL.I(rho_e_l / c))
    xs = OL.x_of_r(OL.I(Fr(6, c)))
    Ch = OL.cost(omh, [Rl[k0]], [OL.hi((iv.mpf(xe.b) - iv.mpf(xs.a)) * c**2)])
    Cs = OL.cost(omh, Rl[k0:N], Ll[k0:N])
    om = OL.I(Fr(c * (c + 2), 12))
    K = OL.hi(iv.log(om * iv.mpf(xe.b) + OL.I(Fr(1, 2))) / 2 - om * iv.mpf(xs.a) + iv.mpf(Ch) + iv.mpf(Cs) + iv.mpf(tail(eps)))
    Kl[l] = K
    dom = all(RU6[k] >= Rl[k] for k in range(k0, N + 1))
    ok2 &= dom and K <= KU[6][0]
    if l in (6, 7, 8, 12, 16, 24, 32, 40):
        print(f"   l = {l:2d}  R_l(x_neg)/w^2 = {float(Rl[k0]) * 144 / (1 + 2 * float(eps))**2:6.3f}  K_l (with its tail) = {float(K):7.4f}"
              f"   R_U >= R_l on the grid: {dom}")
ck("U2 R_U(6) >= R_l at every grid point and K_l <= K(6), l = 6..40", ok2)

# ------------------------------------------------------------------ U3 against the real overlaps
print("\n== U3  Corollary U with K(6) against ln a_l (indicator of [0.02, 0.05])")
s_lo = Fr(mp.nstr(mp.sqrt(2 * mp.mpf(X1.numerator) / X1.denominator) * (1 - mp.mpf('1e-20')), 30))   # s_lo <= s = sqrt(2 x_1)


def Pl(l):
    return 16 * Fr(l * l + l) * (2 + s_lo) / s_lo**3 + 16 / X1**2


ok3 = True
r1_lo, r1_hi = OL.r_bracket(X1)
lna = {}
for l in range(LMIN, LMAX + 1):
    c = M.cc(l)
    assert c * r1_lo >= KU[6][1]
    om = Fr(c * (c + 2), 12)
    om_use = om * Fr(99, 100) if MU == 'omega' else om
    a = OL.overlap_ca1(l)
    lna[l] = mp.log(a)
    # R(x_1): P(l) when c s >= 12, else the uniform staircase at the last grid point <= c r(x_1)
    if c * s_lo >= 12:
        R1 = Pl(l)
    else:
        k1 = max(k for k in range(N + 1) if grid[k] <= c * r1_lo)
        R1 = OL.hi(iv.mpf(RU6[k1]) * c**4)
    O = OL.I(om)
    Q1 = iv.sqrt(O**2 + OL.I(R1))
    lnwD = OL.lo(iv.log(O * (1 - iv.exp(-Q1 * (OL.I(X2) - OL.I(X1)))) / Q1))
    Ou = OL.I(om_use)
    bound = OL.lo(-Ou * OL.I(X1) - iv.log(O) / 2 - iv.mpf(KU[6][0]) + iv.mpf(lnwD))
    ok3 &= bound <= lna[l]
    if l in (6, 8, 12, 16, 24, 32, 40):
        print(f"   l = {l:2d}  ln a_l = {float(lna[l]):12.4f}  bound = {float(bound):12.4f}  gap = {float(lna[l] - bound):6.3f}"
              f"  ln(omega D) >= {float(lnwD):8.4f}")
ck("U3 Corollary U with K(6) is <= ln a_l for every l = 6..40", ok3)

# ------------------------------------------------------------------ U4 P(l)
print("\n== U4  P(l) against sup_{x >= x_1} V-hat (x_1 = 0.02, s = sqrt(2 x_1) = 0.2, needs c s >= 12: l >= 8)")
ok4 = True
for l in range(8, LMAX + 1):
    c = M.cc(l)
    assert c * s_lo >= 12
    rd = np.geomspace(float(r1_lo), 200.0, 200001)
    sup = float(np.max(FM.vhat(l, rd)))
    P = float(Pl(l)) / (100 if MU == 'P' else 1)
    ok4 &= P >= sup
    if l in (8, 12, 16, 24, 32, 40):
        print(f"   l = {l:2d}  sup V-hat = {sup:12.1f}   P(l) = {P:14.1f}   P/sup = {P / sup:7.1f}")
ck("U4 P(l) = 16 (l^2+l)(2+s)/s^3 + 16/x_1^2 >= sup_{x >= x_1} V-hat for l = 8..40", ok4)

# ------------------------------------------------------------------ U5 L(delta)
print("\n== U5  Corollary D: L(delta) for the CA1 indicator, with the best tabulated K(L_0), L_0 <= l")
sg = -1 if MU == 'Ldelta' else 1


def Kbest(l):
    """the smallest tabulated K(L_0) with L_0 <= l (each is valid for every l >= L_0 with c r(x_1) >= rho_e(L_0))."""
    return min(KU[L0][0] for L0 in KU if L0 <= l)


def cond(l, delta):
    """the sufficient condition of Corollary D, in interval arithmetic (True only if it holds for the whole enclosure)."""
    c = M.cc(l)
    w = OL.I(Fr(c * (c + 2), 12))
    v = w * OL.I(delta) - (sg * iv.log(w) / 2 + iv.mpf(Kbest(l)) + iv.log(1 + OL.I(Pl(l)) / w**2) / 2
                           - iv.log(1 - iv.exp(-w * OL.I(Fr(3, 100)))))
    return v.a >= 0


ok5 = True
for fr in ('1/10', '1/4', '1/2', '1', '2'):
    delta = Fr(fr) * X1
    ls = [l for l in range(8, 10001)]
    good = [cond(l, delta) for l in ls]
    # least L with good[l] for every l in [L, 10^4]
    L = None
    for i in range(len(ls) - 1, -1, -1):
        if not good[i]:
            L = ls[i] + 1
            break
    L = L or 8
    wf = lambda l: mp.mpf(M.omega(l).numerator) / M.omega(l).denominator
    viol = [l for l in range(L, LMAX + 1) if not (lna[l] >= -wf(l) * (mp.mpf('0.02') + mp.mpf(delta.numerator) / delta.denominator))]
    ok5 &= not viol
    tr = [l for l in range(LMIN, LMAX + 1) if lna[l] >= -wf(l) * (mp.mpf('0.02') + mp.mpf(delta.numerator) / delta.denominator)]
    print(f"   delta = {fr:>4s} x_1:  L(delta) = {L:3d}   real overlaps satisfy the statement from l = {min(tr) if tr else None}"
          f"   violations in [L, 40]: {viol}")
ck("U5 a_l >= e^{-omega (x_1 + delta)} for every l in [L(delta), 40], delta/x_1 in {0.1, 0.25, 0.5, 1, 2}", ok5)
ck.done()
