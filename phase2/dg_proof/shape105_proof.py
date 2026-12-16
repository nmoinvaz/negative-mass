"""
#105: the shape of V^ on (0, r_*] for every l >= 2.

Theorem 4.  For every l >= 2, V^ > 0 on (0, r_s], V^(r_s) = c^3 (c+4)/216, and V^ has exactly one zero r_low in
(r_s, r_*).  It is simple, V^ > 0 on (0, r_low) and V^ < 0 on (r_low, r_*].  With Theorem 3, V^ has exactly two zeros
on (0, oo), r_low < r_* < r_neg, both simple, and {V^ < 0} = (r_low, r_neg).

Notation as RESULTS.md section 4: rho = c r, eps = 1/c, X = c chi(rho/c) = sum a_n(eps) rho^n, N = X - (rho-6) X',
N_Z = (1+2 eps) rho^3/8 - 3 rho^2/4 + 9 rho/2 - 9, V = 8 c^4 (2 + eps rho) N_Z / (rho^4 (rho-6)^2),
d/dx = c^2 (2 + eps rho)/rho d/drho, g = psi0_x/psi0, h = sqrt(V/2), V^ = 2 g^2 - V = 2 (g - h)(g + h).

Ingredients checked here (each can fail):
  1. (W) 2 V^3 - V_x^2 = 2 c^12 (2 + eps rho)^2 P_W / (rho^12 (rho-6)^4), and P_W(5 + s, eps) has only positive
     coefficients, so W > 0 on [5, 6) and on (6, oo) for every eps >= 0.  N_Z(5 + s) likewise, so V > 0 on [5, 6).
  2. V^(r_s) = c^3 (c+4)/216 > 0 for a generic X with L1's values X'(6) = -X(6)/(12 (1+3 eps)), X''(6) = 0;
     against chi_poly for l = 2..12.
  3. V^ > 0 on (0, 5]: with A = rho sqrt(2 + eps rho), B = 2 sqrt(N_Z), w_n = a_n rho^n, k_n = 1 + n (6/rho - 1),
     A N - B X = sum_n w_n (A k_n - B).  A k_n - B >= A k_1 - B > 0 on (0, 6) (k_n increases in n; the e_1 identity),
     and w_n >= 0 for n >= 4, so A N - B X >= A N_5 - B X_5 (partial sums to n = 5).  N_5 > 0 and
     Psi_5 = rho^2 (2 + eps rho) N_5^2 - 4 N_Z X_5^2 > 0 on [2, 5] x [0, 1/4] by exact Bernstein coefficients.
     On (0, 2], N_Z < 0.
  4. planted toy for the barrier: V = 2/y^2 + 1 (W > 0), psi_A = e^-y (1 + 1/y) (V^ = 1 + 2/(1+y)^2, no zero, V^(0) = 3),
     psi_B = e^y (1 - 1/y) + 3 e^-y (1 + 1/y) (a minimum at y_*; the lemma predicts exactly one zero in (0, y_*)).
The barrier argument itself (zeros of g - h on [5, 6) cross upward, zeros of -g - h on (6, rho_*) cross downward, both
when W > 0) is by hand; RESULTS.md and shape105.md give it.
Mutations: --mutate=rho1 | vs | nf | bern | toy.
"""
import argparse
import math
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'dg_spectrum'))
sys.path.insert(0, HERE)
import mpmath as mp
import sympy as sp
import rescaled as R
from common import chi_poly, rs_

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
args = ap.parse_args()
MUT = set(m for m in args.mutate.split(',') if m)
failures = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
    if not ok:
        failures.append(name)


rho, e, s, t, u, v = sp.symbols('rho e s t u v')
NZ = (1 + 2 * e) * rho ** 3 / 8 - sp.Rational(3, 4) * rho ** 2 + sp.Rational(9, 2) * rho - 9
Vc = 8 * (2 + e * rho) * NZ / (rho ** 4 * (rho - 6) ** 2)          # V / c^4


def Dx(F):
    return (2 + e * rho) / rho * sp.diff(F, rho)                    # (d/dx) / c^2


print("== 1. (W) 2 V^3 - V_x^2 for the explicit V, symbolic in eps ==")
Wc = 2 * Vc ** 3 - Dx(Vc) ** 2                                       # W / c^12
PW = sp.expand(sp.cancel(sp.together(Wc) * rho ** 12 * (rho - 6) ** 4 / (2 * (2 + e * rho) ** 2)))
check("W1: (2 V^3 - V_x^2) rho^12 (rho-6)^4 / (2 c^12 (2 + eps rho)^2) is a polynomial P_W(rho, eps)",
      sp.Poly(PW, rho, e) is not None and sp.simplify(Wc - 2 * (2 + e * rho) ** 2 * PW / (rho ** 12 * (rho - 6) ** 4)) == 0)
print("   P_W =", sp.factor(PW))
RHO1 = sp.Rational(47, 10) if 'rho1' in MUT else sp.Integer(5)
PWs = sp.Poly(sp.expand(PW.subs(rho, RHO1 + s)), s, e)
cw = [co for _, co in PWs.terms()]
print(f"   P_W({RHO1} + s, eps): {len(cw)} coefficients, min {min(cw)}, max {max(cw)}")
check(f"W2: every coefficient of P_W({RHO1} + s, eps) is positive, so W > 0 on [{RHO1}, 6) and (6, oo) for every eps >= 0",
      all(co > 0 for co in cw))
NZs = sp.Poly(sp.expand(NZ.subs(rho, RHO1 + s)), s, e)
check(f"W3: every coefficient of N_Z({RHO1} + s, eps) is positive, so V > 0 on [{RHO1}, 6) (and P1 beyond 6)",
      all(co > 0 for _, co in NZs.terms()))
dNZ = sp.diff(NZ, rho)
disc = sp.expand(sp.discriminant(dNZ, rho))
check("W4: N_Z' = 3(1+2eps)rho^2/8 - 3rho/2 + 9/2 has discriminant -(9/4)(2 + 6 eps) < 0, so N_Z increases in rho",
      sp.simplify(disc + sp.Rational(9, 4) * (2 + 6 * e)) == 0)
check("W5: N_Z(2) = 2 eps - 2 < 0 for eps < 1, so N_Z < 0 and V < 0 on (0, 2] for every l",
      sp.expand(NZ.subs(rho, 2) - (2 * e - 2)) == 0)

print("\n== 2. V^(r_s) = c^3 (c+4)/216 ==")
D0, D3, D4, D5, cs = sp.symbols('D0 D3 D4 D5 c', positive=True)
D1 = -D0 / (12 * (1 + 3 * e))                                        # L1: chi'/chi(r_s) = -1/(r_s (r_s+2))
Xg = D0 + D1 * (rho - 6) + D3 * (rho - 6) ** 3 + D4 * (rho - 6) ** 4 + D5 * (rho - 6) ** 5     # X''(6) = 0 (L1)
phi = (rho - 6) / Xg                                                 # phi0 / c
Vh_g = sp.cancel(sp.together(Dx(Dx(phi)) / phi))                     # V^ / c^4
Vh6 = sp.simplify(sp.limit(Vh_g, rho, 6))
target = (1 + 4 * e) / 216 if 'vs' not in MUT else (1 + 3 * e) / 216
print("   lim_{rho -> 6} V^/c^4 =", sp.factor(Vh6))
check("R1: V^(r_s)/c^4 = (1 + 4 eps)/216 for every X with L1's X'(6)/X(6) and X''(6) = 0 (D3, D4, D5 free)",
      sp.simplify(Vh6 - target) == 0)
okR = True
for ll in range(2, 13):
    cc = (ll + 2) * (ll - 1)
    chi = chi_poly(ll)
    psi = chi / (cc * rs_ - 6)
    g = (1 + 2 / rs_) * sp.diff(psi, rs_) / psi
    Vh = sp.cancel(sp.together(g ** 2 - (1 + 2 / rs_) * sp.diff(g, rs_)))
    val = Vh.subs(rs_, sp.Rational(6, cc))
    want = sp.Rational(cc ** 3 * (cc + 4), 216) if 'vs' not in MUT else sp.Rational(cc ** 3 * (cc + 3), 216)
    if sp.simplify(val - want) != 0:
        okR = False
        print(f"   l = {ll}: V^(r_s) = {val}, formula {want}")
check("R2: V^(r_s) from chi_poly (V^ = g^2 - g_x) equals c^3 (c+4)/216 exactly, l = 2..12", okR)


print("\n== 3. V^ > 0 on (0, 5] for every l ==")


def a_n(n):
    """a_n(eps) of RESULTS.md 4.1 as a polynomial in eps (valid for every l; zero for n >= l+3)."""
    if n == 1:
        return sp.Rational(3, 2)
    if n == 2:
        return sp.Integer(0)
    P = sp.Integer(1)
    for a in range(0, n - 2):
        P *= 1 - (a - 1) * (a + 2) * e
    return sp.expand((n - 2) * ((n - 4) + 3 * (n - 3) * e) / (2 ** n * sp.factorial(n - 1) ** 2) * P)


NF = 4 if 'nf' in MUT else 5
okA = True
for ll in range(2, 41):
    ad, eps = R.a_dict(ll)
    for n in range(1, 8):
        if sp.Rational(ad.get(n, Fr(0)).numerator, ad.get(n, Fr(0)).denominator) != a_n(n).subs(e, sp.Rational(1, (ll + 2) * (ll - 1))):
            okA = False
check("A1: a_n(eps) as polynomials in eps equal rescaled.a_dict at eps = 1/c for l = 2..40, n = 1..7 (0 for n >= l+3)", okA)
print("   a_1..a_5:", [sp.factor(a_n(n)) for n in range(1, 6)])
k = lambda n: 1 + n * (6 / rho - 1)
okK = all(sp.simplify(a_n(n) * rho ** n * k(n) - a_n(n) * rho ** (n - 1) * (6 * n - (n - 1) * rho)) == 0 for n in range(1, 9))
okK = okK and sp.simplify(k(sp.Symbol('n') + 1) - k(sp.Symbol('n')) - (6 / rho - 1)) == 0
check("A2: N's n-th term is w_n k_n with w_n = a_n rho^n, k_n = 1 + n (6/rho - 1); k_(n+1) - k_n = 6/rho - 1 > 0 on (0, 6)", okK)
e1 = sp.expand(9 * (2 + e * rho) - NZ)
check("A3: (A k_1)^2 - B^2 = 4 [9 (2 + eps rho) - N_Z] and 9 (2 + eps rho) - N_Z = (6-rho) [(36+rho^2)/8 + eps rho (6+rho)/4]",
      sp.expand(e1 - (6 - rho) * ((36 + rho ** 2) / 8 + e * rho * (6 + rho) / 4)) == 0
      and sp.expand((rho * 6 / rho) ** 2 * (2 + e * rho) - 4 * NZ - 4 * e1) == 0)
X5 = sum(a_n(n) * rho ** n for n in range(1, NF + 1))
N5 = sum(a_n(n) * rho ** (n - 1) * (6 * n - (n - 1) * rho) for n in range(1, NF + 1))
check("A4: N_5 = X_5 - (rho-6) X_5' (the partial sums are those of X and N)", sp.expand(N5 - (X5 - (rho - 6) * sp.diff(X5, rho))) == 0)
Psi5 = sp.expand(rho ** 2 * (2 + e * rho) * N5 ** 2 - 4 * NZ * X5 ** 2)


def bernstein_min(p, a, b, emax):
    """Smallest Bernstein coefficient of p(rho, eps) on [a, b] x [0, emax], exact (every value of p on the box is >= it)."""
    q = sp.Poly(sp.expand(p.subs({rho: a + (b - a) * u, e: emax * v}, simultaneous=True)), u, v)
    d1, d2 = q.degree(u), q.degree(v)
    co = {mn: Fr(int(sp.numer(cf)), int(sp.denom(cf))) for mn, cf in q.terms()}
    best = None
    for i in range(d1 + 1):
        for j in range(d2 + 1):
            acc = Fr(0)
            for (kk, mm), cf in co.items():
                if kk <= i and mm <= j:
                    acc += cf * Fr(math.comb(i, kk) * math.comb(j, mm), math.comb(d1, kk) * math.comb(d2, mm))
            best = acc if best is None else min(best, acc)
    return best, d1, d2


# controls for the routine: a positive polynomial, and one negative at an interior point (some coefficient must be < 0)
cpos = bernstein_min(rho + e, sp.Integer(2), sp.Integer(5), sp.Rational(1, 4))[0]
cneg = bernstein_min((rho - sp.Rational(7, 2)) ** 2 + (e - sp.Rational(1, 10)) ** 2 - sp.Rational(1, 10 ** 4),
                     sp.Integer(2), sp.Integer(5), sp.Rational(1, 4))[0]
if 'bern' in MUT:
    cneg = abs(cneg)
check(f"B0: Bernstein routine: rho + eps on the box has min coefficient {cpos} > 0; a polynomial negative at (3.5, 0.1) "
      f"gets a negative one ({float(cneg):.3g})", cpos > 0 and cneg < 0)
mPsi, d1, d2 = bernstein_min(Psi5, sp.Integer(2), sp.Integer(5), sp.Rational(1, 4))
mN, _, _ = bernstein_min(N5, sp.Integer(2), sp.Integer(5), sp.Rational(1, 4))
print(f"   Psi_5: degree ({d1}, {d2}) in (rho, eps), smallest Bernstein coefficient on [2,5] x [0,1/4] = {float(mPsi):.6g}")
print(f"   N_5:   smallest Bernstein coefficient = {float(mN):.6g}")
check(f"B1: N_{NF} > 0 on [2, 5] x [0, 1/4] (all Bernstein coefficients positive)", mN > 0)
check(f"B2: Psi_{NF} > 0 on [2, 5] x [0, 1/4] (all Bernstein coefficients positive)", mPsi > 0)
print("   Hence A N_5 > B X_5 wherever N_Z >= 0 on [2, 5], so A N - B X > 0, Psi = (A N - B X)(A N + B X) > 0, V^ > 0.")

# independent control of the tail step: A N - B X >= A N_5 - B X_5 > 0 with the exact X_l, in floating point (mpmath)
mp.mp.dps = 30
X5f = sp.lambdify((rho, e), X5, 'mpmath')
N5f = sp.lambdify((rho, e), N5, 'mpmath')
okT = True
worst = mp.inf
for ll in list(range(2, 31)) + [50, 100, 300]:
    ad, eps = R.a_dict(ll)
    ep = mp.mpf(eps.numerator) / eps.denominator
    for j in range(0, 31):
        r_ = mp.mpf(2) + mp.mpf(3) * j / 30
        Xl = sum(mp.mpf(q.numerator) / q.denominator * r_ ** n for n, q in ad.items())
        Nl = sum(mp.mpf(q.numerator) / q.denominator * r_ ** (n - 1) * (6 * n - (n - 1) * r_) for n, q in ad.items())
        nz = (1 + 2 * ep) * r_ ** 3 / 8 - mp.mpf(3) / 4 * r_ ** 2 + mp.mpf(9) / 2 * r_ - 9
        if nz < 0:
            continue
        A_, B_ = r_ * mp.sqrt(2 + ep * r_), 2 * mp.sqrt(nz)
        x5, n5 = X5f(r_, ep), N5f(r_, ep)
        full, part = A_ * Nl - B_ * Xl, A_ * n5 - B_ * x5
        if not (full >= part - mp.mpf(10) ** -12 and part > 0):
            okT = False
        worst = min(worst, part)
check("T1: with the exact X_l (l = 2..30, 50, 100, 300) at 31 points of [2, 5] with N_Z >= 0: A N - B X >= A N_5 - B X_5 > 0 "
      "(floating point, a control)", okT)
print(f"   smallest A N_5 - B X_5 seen: {mp.nstr(worst, 6)}")

print("\n== 4. planted toy for the barrier lemma: V = 2/y^2 + 1 ==")
y = sp.Symbol('y', positive=True)
lead = sp.Rational(9, 5) if 'toy' in MUT else 2
Vt = lead / y ** 2 + 1
Wt = sp.factor(sp.together(2 * Vt ** 3 - sp.diff(Vt, y) ** 2))
check(f"P1: W = 2 V^3 - V_y^2 = {Wt} > 0 for y > 0", all(co > 0 for co in sp.Poly(sp.numer(Wt), y).coeffs()))
psiA = sp.exp(-y) * (1 + 1 / y)
gA = sp.diff(psiA, y) / psiA
VhA = sp.simplify(2 * gA ** 2 - (2 / y ** 2 + 1))
check("P2: psi_A = e^-y (1 + 1/y) solves psi'' = V psi, g < 0 on y > 0, V^ = 1 + 2/(1+y)^2 > 0 (no zero), V^(0) = 3 = 3 b_0",
      sp.simplify(sp.diff(psiA, y, 2) - (2 / y ** 2 + 1) * psiA) == 0 and sp.simplify(VhA - 1 - 2 / (1 + y) ** 2) == 0)
psiB = sp.exp(y) * (1 - 1 / y) + 3 * sp.exp(-y) * (1 + 1 / y)
gB = sp.lambdify(y, sp.diff(psiB, y) / psiB, 'mpmath')
VhB = sp.lambdify(y, 2 * (sp.diff(psiB, y) / psiB) ** 2 - (2 / y ** 2 + 1), 'mpmath')
ystar = mp.findroot(gB, 1.5)
grid = [ystar * j / 4000 for j in range(1, 4000)]
sg = [mp.sign(VhB(q)) for q in grid]
nchg = sum(1 for a_, b_ in zip(sg, sg[1:]) if a_ != b_)
print(f"   psi_B: minimum at y_* = {mp.nstr(ystar, 12)}, V^(0+) = {mp.nstr(VhB(mp.mpf('1e-6')), 8)}, V^(y_*) = {mp.nstr(VhB(ystar), 8)}")
check("P3: psi_B solves psi'' = V psi and V^ has exactly one sign change on (0, y_*), from + to - (as the lemma predicts)",
      sp.simplify(sp.diff(psiB, y, 2) - (2 / y ** 2 + 1) * psiB) == 0 and nchg == 1 and sg[0] > 0 and sg[-1] < 0)

sys.exit(1 if failures else 0)
