"""
#109 planted truth, run before the real data, through the same comparison code (overlap109_lib: stair, cost, assemble,
lnD_indicator).  Controls and pass criteria, written before the first run:

  PL1 Lemma S on a known Riccati solution.  g = k/x solves g' = V - g^2 with V = (k^2 - k)/x^2 (decreasing, k = 2 and 3).
      Grid y_j = y_0 (1.002)^j, y_0 = 1, to 1000 y_0; a_j = sqrt(V(y_j)) (left end, a majorant on the step), d_j = y_{j+1} - y_j.
      Pass: G_j >= k/y_j = sup_{x >= y_j} g for every j >= 1 (validity).
  PL2 tightness of Lemma S: G_j <= 1.1 k/y_j for every y_j >= 3 y_0 (g = k/x is the attracting branch, so G relaxes to it;
      freezing V on a step of relative length 0.002 costs O(0.002)).
  PL3 Theorem O on a planted ground state.  psi = xi^{3/2} e^{-xi} (1 + xi)^{-3}, xi = omega x, is positive, in L^2 and
      ~ x^{3/2} at 0, so it is the ground state of -d^2/dx^2 + V with V = psi''/psi - omega^2
      = omega^2 * 3 (4 xi^3 + 5 xi^2 - 14 xi + 1)/(4 xi^2 (1 + xi)^2), eigenvalue -omega^2.  V > 0 on (0, x_low), V < 0 on
      (x_low, x_neg), V > 0 beyond (the two positive roots of the cubic), a hump of 0.59 omega^2 and a tail 3 omega/x (the real
      V-hat has a hump of 1.10 omega^2 and a tail ~ x^{-3/2}).  R(z) = sup_{[z, oo)} V on a grid of ratio 1.001 in xi (running
      max of the grid values, each step's sup taken as the max of the step's two ends and its midpoint: a control, not a
      certificate).  Data g = indicator of [x_1, x_1 + 0.03], x_1 = 0.02, omega in {500, 5000, 50000} (omega x_1 = 10, 100,
      1000).  Exact a = int psi g / ||psi|| by mp quadrature.
      Pass: the bound of Theorem O is <= ln a at every omega (validity).
  PL4 looseness: ln a - bound <= 4 at every omega.
  PL5 form: the looseness varies by less than 1 across the three omega (the comparison follows the true x^{-3/2} power law of
      the tail, so the gap does not grow with omega x_1).
Mutations: --mutate=frozen (PL1: a_j = sqrt(V(y_{j+1}))) | restart (PL2: G restarted at +oo on every step) | noR (PL3 and
  PL5: R = 0, so Q = omega) | loose (PL4: R -> 100 R).
"""
import argparse
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import overlap109_lib as OL
from chk import Checker

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
MU = ap.parse_args().mutate
ck = Checker()
mp.mp.dps = 30
iv = OL.iv

# ------------------------------------------------------------------ PL1, PL2
print("== PL1/PL2  Lemma S on g = k/x, V = (k^2 - k)/x^2")
ok1 = ok2 = True
for k in (2, 3):
    ys = [mp.mpf(1) * mp.mpf('1.002')**j for j in range(int(mp.log(1000) / mp.log('1.002')) + 1)]
    Vf = lambda y: (k * k - k) / iv.mpf(y)**2
    a = []
    d = []
    for j in range(len(ys) - 1):
        yy = ys[j + 1] if MU == 'frozen' else ys[j]
        a.append(OL.hi(iv.sqrt(Vf(yy))))
        d.append(OL.lo(iv.mpf(ys[j + 1]) - iv.mpf(ys[j])))
    if MU == 'restart':
        G = [None] + [OL.phi(a[j], d[j], None) for j in range(len(a))]
    else:
        G = OL.stair(a, d)
    worst_lo = min(G[j] / (k / ys[j]) for j in range(1, len(ys)))
    worst_hi = max(G[j] / (k / ys[j]) for j in range(1, len(ys)) if ys[j] >= 3)
    print(f"   k = {k}: min_j G_j y_j/k = {float(worst_lo):.6f}   max over y_j >= 3 of G_j y_j/k = {float(worst_hi):.6f}"
          f"   (G_j y_j/k at y = 10, 100, 1000: {', '.join(f'{float(G[j] * ys[j] / k):.5f}' for j in (1153, 2305, len(ys) - 1))})")
    ok1 &= worst_lo >= 1
    ok2 &= worst_hi <= 1.1
ck("PL1 Lemma S is valid on the planted Riccati solution: G_j >= k/y_j = sup_{x >= y_j} g for every j >= 1 (k = 2, 3)", ok1)
ck("PL2 Lemma S is tight there: G_j <= 1.1 k/y_j for y_j >= 3 y_0", ok2)

# ------------------------------------------------------------------ PL3-PL5
print("\n== PL3-PL5  Theorem O on psi = xi^{3/2} e^{-xi} (1 + xi)^{-3}, xi = omega x")
U = lambda X: 3 * (4 * X**3 + 5 * X**2 - 14 * X + 1) / (4 * X**2 * (1 + X)**2)      # V/omega^2 at xi = X
Phi = lambda X: X**mp.mpf(1.5) * mp.exp(-X) * (1 + X)**-3
roots = sorted(float(z.real) for z in mp.polyroots([4, 5, -14, 1]) if z.real > 0)
xl, xn = mp.mpf(roots[0]), mp.mpf(roots[1])
nrm2 = mp.quad(lambda X: Phi(X)**2, [0, xl, xn, 5, 20, 80, mp.inf])                    # int Phi^2 dxi
print(f"   roots of the cubic: xi_low = {float(xl):.6f}, xi_neg = {float(xn):.6f};  int Phi^2 dxi = {float(nrm2):.8f}")
# R on a xi grid from xi_neg to the data end, ratio 1.001 (a control: sup per step from its ends and midpoint)
x1 = mp.mpf('0.02')
x2 = x1 + mp.mpf('0.03')
gaps = []
for om in (500, 5000, 50000):
    X1, X2 = om * x1, om * x2
    xs = [xn]
    while xs[-1] < X2:
        xs.append(xs[-1] * mp.mpf('1.001'))
    loc = [max(U(xs[j]), U(xs[j + 1]), U((xs[j] + xs[j + 1]) / 2)) for j in range(len(xs) - 1)]
    run = [mp.mpf(0)] * len(loc)
    m = mp.mpf(0)
    for j in range(len(loc) - 1, -1, -1):
        m = max(m, loc[j], 0)
        run[j] = m
    tail = max(U(xs[-1]), 0)                                                            # U decreases beyond the hump
    run = [max(v, tail) for v in run]
    fac = 0 if MU == 'noR' else (100 if MU == 'loose' else 1)
    Rk = [om**2 * v * fac for v in run]                                                 # R in units of x
    # steps up to x_1 only enter the cost; Q_1 uses R at the step containing X1
    Lk = [(xs[j + 1] - xs[j]) / om for j in range(len(xs) - 1) if xs[j] < X1]
    Rc = Rk[:len(Lk)]
    j1 = max(j for j in range(len(xs) - 1) if xs[j] <= X1)
    RN = Rk[0]
    C = OL.cost(om, [RN] + Rc, [(xn - xl) / om] + Lk)
    Q1 = mp.sqrt(om**2 + Rk[j1])
    lnD = OL.lnD_indicator(Q1, x1, x2)
    bound = OL.assemble(om, xn / om, xl / om, x1, C, lnD)
    a_ex = mp.quad(Phi, [X1, (X1 + X2) / 2, X2]) / om / mp.sqrt(nrm2 / om)               # int psi g dx / ||psi||_{L^2(dx)}
    ln_a = mp.log(a_ex)
    gap = ln_a - bound
    gaps.append(gap)
    print(f"   omega = {om:6d}  omega x_1 = {float(X1):7.1f}   ln a = {float(ln_a):12.4f}   bound = {float(bound):12.4f}"
          f"   gap = {float(gap):7.4f}   cost C = {float(C):7.4f}   R(x_neg)/omega^2 = {float(RN / om**2):.4f}")
ck("PL3 Theorem O is valid on the planted ground state: bound <= ln a at omega = 500, 5000, 50000", all(g >= 0 for g in gaps))
ck("PL4 the gap ln a - bound is <= 4 at every omega", all(g <= 4 for g in gaps))
ck("PL5 the gap varies by < 1 across omega x_1 = 10, 100, 1000 (the bound follows the tail's power law)",
   max(gaps) - min(gaps) < 1)
ck.done()
