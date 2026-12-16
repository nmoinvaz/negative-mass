"""
#109: Theorem O evaluated for each l = 2..40 with Lemma S on the exact Zerilli V of that l, in interval arithmetic, and
checked against #3's CA1 overlaps.  Data as in CA1: g = indicator of [x_1, x_2] = [0.02, 0.05], psi_l the unit mode.

  For each l: c, eps = 1/c, omega = c (c + 2)/12 exact.  x_1 >= x_e >= x_neg is certified by an exact sign: Psi(rho_e) > 0
  (rational arithmetic on chi's exact coefficients; sign V-hat = sign Psi on rho > 6, dg_proof 4.2) with rho_e > 9.1152 >= c r_*,
  so rho_e > c r_neg by Theorem 3, and c r(x_1) >= rho_e.  Lemma S runs on rho_k = 6.5 (1.002)^k (plus the points 9.6359 and
  c r(x_1)), with a_k = sqrt(V(rho_k)) (upper end) and d_k the lower end of c^2 (x_{k+1} - x_k); Lemma S' turns G_k into R_k.
  The hump term uses R(x_neg) <= R_k at rho_k = 9.6359 <= rho_neg <= c r_neg (Theorems L, M and 4.3: c r_neg decreases to
  rho_neg).

  B0 the overlaps a_l, recomputed with causal.py's code path (modes.psihat_unnorm, modes.norm_psihat, the same quadrature
     points), equal causal_output.txt's -ln(a_l)/omega_l at its eight rows to 5e-7.
  B1 the hypothesis x_1 >= x_e is certified for exactly the l with c r(x_1) >= rho_e; it holds for every l >= 6, and fails for
     l = 2..5 (those rows are not covered by Theorem O).
  B2 Lemma S against the exact g: G_k >= g(rho_k) at every grid point with rho_k >= 9.1152 (float g from fastmodes.kappa_c).
  B3 Lemma S' against V-hat: R_k >= max of V-hat over a dense sample of [y_k, r = 200] at every grid point from rho = 9.6359
     (float V-hat from fastmodes.vhat).
  B4 the acceptance: the bound of Theorem O is <= ln a_l at every covered l (so B_l := -bound - omega x_1 >= omega (m_l - x_1)).
  B5 written before the run: the bound has the form -omega x_1 - 1/2 ln omega - O(1) with B_l - 1/2 ln omega_l <= 8 at every
     covered l (a bound looser than this says little at l <= 40).
  Reported, not a check: whether B_l <= ln omega_l, CA1's own statement, and the dense-sample maximum of V-hat/omega^2 beyond
  rho = 9.6359 ('hump'), against the bound R(x_neg)/omega^2.
Mutations: --mutate=x1 (B0: a_l at x_1 = 0.021) | rneg (B1: rho_e = 9.62) | frozen (B2: a_k at the right end of each step)
  | sup (B3: R_k = V-hat(rho_k) in place of Lemma S') | omega (B4: 0.9 omega in the exponent) | loose (B5: the cost times 3)
"""
import argparse
import math
import os
import re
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
LMAX = ap.parse_args().lmax
ck = Checker()
mp.mp.dps = 40
iv = OL.iv

X1, X2 = Fr(1, 50), Fr(1, 20)
RHO_N0 = Fr(96359, 10000)          # <= rho_neg = 9.635989... <= c r_neg(l) for every l
RHO_STAR = Fr(91152, 10000)        # >= c r_*(l) for every l (c r_* decreases from 9.115122 at l = 2)
RATIO = Fr(1002, 1000)


def x_iv(rho, c):
    return OL.x_of_r(OL.I(Fr(rho) / c))


psi_sign = OL.psi_sign


# ------------------------------------------------------------------ the overlaps (causal.py's code path)
caus = {}
with open(os.path.join(HERE, 'causal_output.txt')) as fh:
    for line in fh:
        mm = re.match(r'\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+', line)
        if mm and '+' in line:
            caus[int(mm.group(1))] = float(mm.group(3))


overlap = OL.overlap_ca1


rows = {}
ok0 = True
r1_lo, r1_hi = OL.r_bracket(X1)
print("== B0  overlaps a_l with the indicator of [0.02, 0.05], causal.py's code path")
for l in range(2, LMAX + 1):
    t0 = time.time()
    a = overlap(l, x1=0.021 if MU == 'x1' else 0.02)
    w = mp.mpf(M.omega(l).numerator) / M.omega(l).denominator
    m = -mp.log(a) / w
    rows[l] = dict(ln_a=mp.log(a), m=m, w=w)
    if l in caus:
        d = abs(float(m) - caus[l])
        ok0 &= d <= 5e-7
        print(f"   l = {l:2d}  m_l = {float(m):.6f}   causal_output.txt {caus[l]:.6f}   |diff| = {d:.1e}")
ck("B0 a_l recomputed equals causal_output.txt at its 8 rows (|m_l - stored| <= 5e-7)", ok0 and len(caus) == 8)

# ------------------------------------------------------------------ per l: Theorem O with Lemma S
print("\n== B1-B5  Theorem O per l (x_1 = 0.02, x_2 = 0.05)")
ok1 = ok2 = ok3 = ok4 = ok5 = True
covered = []
table = []
for l in range(2, LMAX + 1):
    t0 = time.time()
    c = M.cc(l)
    eps = Fr(1, c)
    om = Fr(c * (c + 2), 12)
    omh = om / c**2
    # rho_e: certified upper bound of c r_neg
    rr = np.linspace(9.2, 11.0, 20001) / c
    vv = FM.vhat(l, rr)
    i0 = int(np.nonzero(vv > 0)[0][0])
    rho_e = Fr(round(rr[i0] * c * 10**9) + 1, 10**9) if MU != 'rneg' else Fr(962, 100)
    cert_e = psi_sign(l, rho_e) > 0 and rho_e > RHO_STAR
    ok1 &= cert_e
    rho1_lo, rho1_hi = c * r1_lo, c * r1_hi
    hyp = cert_e and rho1_lo >= rho_e
    ok1 &= hyp == (l >= 6)
    if not hyp:
        print(f"   l = {l:2d}  c r(x_1) = {float(rho1_lo):8.3f} < rho_e = {float(rho_e):.6f}: x_1 < x_e, not covered by Theorem O"
              f"   (omega (m_l - x_1) = {float(rows[l]['w'] * (rows[l]['m'] - mp.mpf(0.02))):.3f})")
        continue
    covered.append(l)
    xe_hi = OL.hi(x_iv(rho_e, c))
    xs_lo = OL.lo(x_iv(Fr(6), c))
    # grid
    grid = [Fr(13, 2)]
    while grid[-1] < rho1_hi:
        grid.append(grid[-1] * RATIO)
    grid = sorted(set(grid + [RHO_N0, rho1_lo]))
    xg = [x_iv(g, c) for g in grid]
    G = OL.hat_stair(grid, eps, c=c, frozen=(MU == 'frozen'))      # hat units: G/c^2
    k0 = grid.index(RHO_N0)
    k1 = grid.index(rho1_lo)
    Rh = OL.hat_R(G, grid, eps, k0)                                 # hat units: R/c^4
    # B2, B3 against the exact g and V-hat
    rk = np.array([float(g) for g in grid]) / c
    gex = -FM.kappa_c(l, rk) / c**2
    sel = [k for k in range(1, len(grid)) if grid[k] >= RHO_STAR]
    selR = [k for k in range(k0, len(grid))]
    ok2_l = all(float(G[k]) >= gex[k] for k in sel)
    rd = np.geomspace(float(RHO_N0) / c, 200.0, 40001)
    vd = FM.vhat(l, rd) / c**4
    runmax = np.maximum.accumulate(vd[::-1])[::-1]
    if MU == 'sup':
        Rh = [None] * k0 + [mp.mpf(float(FM.vhat(l, np.array([rk[k]]))[0])) / c**4 for k in range(k0, len(grid))]
    ok3_l = True
    for k in selR:
        j = np.searchsorted(rd, rk[k])
        if j < len(rd):
            ok3_l &= float(Rh[k]) >= runmax[j]
    ok2 &= ok2_l
    ok3 &= ok3_l
    # cost: the hump term on [x_s, x_e] with R(x_neg) <= R(y_k0), then steps k0 .. up to x_1
    Rlist = [Rh[k0]]
    Llist = [(iv.mpf(xe_hi) - iv.mpf(xs_lo)) * c**2]
    Llist = [OL.hi(Llist[0])]
    for k in range(k0, len(grid) - 1):
        if grid[k] >= rho1_hi:
            break
        Rlist.append(Rh[k])
        Llist.append(OL.hi((xg[k + 1] - xg[k]) * c**2))
    C = OL.cost(omh, Rlist, Llist) * (3 if MU == 'loose' else 1)
    Q1 = OL.hi(iv.sqrt(OL.I(om)**2 + iv.mpf(Rh[k1]) * c**4))
    lnD = OL.lnD_indicator(Q1, X1, X2)
    om_use = om * Fr(9, 10) if MU == 'omega' else om
    bound = OL.assemble(om_use, xe_hi, xs_lo, X1, C, lnD)
    w = rows[l]['w']
    ln_a = rows[l]['ln_a']
    B = -bound - w * mp.mpf(0.02)
    true = -ln_a - w * mp.mpf(0.02)
    ok4 &= bound <= ln_a
    ok5 &= B - mp.log(w) / 2 <= 8
    RN = float(Rh[k0]) * 144 / (1 + 2 * float(eps))**2
    hump = float(np.max(vd)) * 144 / (1 + 2 * float(eps))**2          # dense-sample max of V-hat/omega^2 beyond rho = 9.6359
    table.append((l, float(w), float(mp.log(w) / 2), float(true), float(B), float(B - true), float(mp.log(w)), RN, float(C),
                  float(rows[l]['m'] / mp.mpf(0.02) - 1), float((mp.mpf(0.02) + B / w) / mp.mpf(0.02) - 1)))
    print(f"   l = {l:2d}  steps {len(grid) - 1:5d}  rho_e = {float(rho_e):.6f}  R(x_neg)/omega^2 <= {RN:.3f}  hump {hump:.3f}  cost {float(C):.3f}"
          f"  B_l = {float(B):8.3f}  omega (m_l - x_1) = {float(true):7.3f}  gap {float(B - true):6.3f}"
          f"  G >= g: {ok2_l}  R >= sup V-hat: {ok3_l}   ({time.time() - t0:.1f} s)")
ck("B1 x_1 >= x_e is certified (exact sign of Psi at rho_e > 9.1152) for exactly l >= 6; l = 2..5 are not covered", ok1)
ck("B2 Lemma S against the exact g: G_k >= g at every grid point with rho_k >= 9.1152, every covered l", ok2)
ck("B3 Lemma S': R_k >= max of V-hat over [y_k, r = 200] (dense sample) at every grid point from rho = 9.6359, every covered l", ok3)
ck("B4 acceptance: the bound of Theorem O is <= ln a_l for every covered l = 6..40 (B_l >= omega (m_l - x_1))", ok4)
ck("B5 B_l - 1/2 ln omega_l <= 8 at every covered l (the bound has the form -omega x_1 - 1/2 ln omega - O(1))", ok5)

print("\n   l     omega   1/2 ln w   w(m_l-x_1)   B_l (bound)   gap B_l - w(m_l-x_1)   ln w   B_l <= ln w   m_l/x_1-1   bound/x_1-1")
for (l, w, hl, tr, B, gap, lw, RN, C, rel, relb) in table:
    print(f"  {l:3d} {w:10.1f} {hl:9.3f} {tr:11.3f} {B:12.3f} {gap:16.3f} {lw:13.3f}   {str(B <= lw):>5s}   {rel:10.5f} {relb:12.5f}")
print("\n   CA1 rows:", ", ".join(f"l = {t[0]}: gap {t[5]:.2f}" for t in table if t[0] in caus))
ck.done()
