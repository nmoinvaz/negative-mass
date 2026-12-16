"""
#109: the symbolic steps of the overlap lower bound (overlap109.md), checked in sympy (exact) where the step is an
identity or a polynomial sign, and at random rational points where the step is an inequality between closed forms.

  S1  Riccati forms.  psi'' = (Vh + w^2) psi gives W = -psi'/psi with W' = W^2 - (Vh + w^2); psi0'' = V psi0 gives
      g = psi0'/psi0 with g' = V - g^2.
  S2  comparison solution.  Phi(t) = a (q e^{2at} + 1)/(q e^{2at} - 1), q = (G + a)/(G - a), solves Phi' = a^2 - Phi^2 with
      Phi(0) = G; q = 1 (G = oo) is a coth(a t); dPhi/dG > 0 and dPhi/dt < 0 for G > a > 0, t > 0 (sign of closed forms).
  S3  a coth(a d) <= a + 1/d: coth u <= 1 + 1/u since (u+1)(e^{2u} - 1) - u(e^{2u} + 1) = e^{2u} - 1 - 2u >= 0; and u coth u
      increases (derivative (sinh 2u / 2 - u)/sinh^2 u).
  S4  V/c^4 = 8 (2 + eps rho) N_Z/(rho^4 (rho - 6)^2) equals the Zerilli V of modes.Vzer (lambda = c/2) at rho = c r.
  S5  N_Z <= (1 + 2 eps) rho^3/8 for all rho: -3 rho^2/4 + 9 rho/2 - 9 has discriminant -27 + 81/4 < 0.  So V <= V+ :=
      c^4 (1 + 2 eps)(2 + eps rho)/(rho (rho - 6)^2) = c^2 (c + 2)(2 + r)/(r (c r - 6)^2).
  S6  V/c^4 increases in eps at fixed rho > 6: d/d eps [(2 + eps rho) N_Z] = rho N_Z + (2 + eps rho) rho^3/4, and
      N_Z(6 + tau) has non-negative coefficients in (tau, eps), with N_Z(6) = 27 (1 + 2 eps) > 0.
  S7  V+ decreases in r on r > r_s: the numerator of d/dr [(2 + r)/(r (c r - 6)^2)] at r = (6 + tau)/c is minus a polynomial in
      (tau, c) with non-negative coefficients.
  S8  r^2/(4 (1 + r/2)) <= x(r) <= r^2/4 (both differences vanish at 0 and have non-negative derivative), and
      c^2 dx/drho = rho/(2 + eps rho), so (rho_2^2 - rho_1^2)/(2 (2 + eps rho_2)) <= c^2 (x_2 - x_1) <= (rho_2^2 - rho_1^2)/4.
  S9  sqrt(om^2 + R) - om decreases in om (R > 0); omega x_s >= 3 (1 + 2 eps)/(4 (1 + 3 eps)), which decreases in eps.
  S10 tail integrals: int_{rT}^oo d rho/(th (th rho - 6)^2) = 1/(th^2 (th rT - 6)) and int_{rT}^oo (8/rho^3 + 4 eps/rho^2) d rho =
      4/rT^2 + 4 eps/rT, giving T = 12 (1+t)/(th^2 (th rT - 6)) + 48 (1 + 1/t)(1/rT^2 + eps/rT)/(1 - th^2)^2.
  S11 P(l): for c s >= 12, V+(s) <= 4 (c + 2)(2 + s)/s^3, and 2 (sqrt(A) + B)^2 <= 4 A + 4 B^2, so
      2 (sqrt(V+(s)) + 2/x_1)^2 <= P(l) = 16 (l^2 + l)(2 + s)/s^3 + 16/x_1^2 (checked at 2000 random rational points).
  S12 assembly: -1/2 ln(x_e + 1/(2 w)) - w (x_1 - x_s) - C + ln D = -w x_1 - 1/2 ln w - [1/2 ln(w x_e + 1/2) - w x_s + C] + ln(w D).
Mutations (each makes one check fail): --mutate=ric | phi | coth | vz | nz | deps | vplus | xlow | om | tail | P | asm
"""
import argparse
import os
import random
import sys
from fractions import Fraction as Fr

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chk import Checker

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
MU = ap.parse_args().mutate
ck = Checker()

x, t, u, a, G, d, r, c, rho, eps, tau, w, R, th, rT, T1, s, x1 = sp.symbols(
    'x t u a G d r c rho epsilon tau omega R theta rho_T t1 s x1', positive=True)


def nonneg_coeffs(expr, gens):
    p = sp.Poly(sp.expand(expr), *gens)
    return all(co >= 0 for co in p.coeffs()), p


# S1
psi = sp.Function('psi')(x)
Vh = sp.Function('Vh')(x)
W = -psi.diff(x) / psi
lhs = W.diff(x) - (W**2 - (Vh + w**2) * (-1 if MU == 'ric' else 1))
lhs = lhs.subs(psi.diff(x, 2), (Vh + w**2) * psi)
psi0 = sp.Function('psi0')(x)
V = sp.Function('V')(x)
g = psi0.diff(x) / psi0
lhs2 = (g.diff(x) - (V - g**2)).subs(psi0.diff(x, 2), V * psi0)
ck("S1 Riccati: W = -psi'/psi has W' = W^2 - (Vh + w^2); g = psi0'/psi0 has g' = V - g^2",
   sp.simplify(lhs) == 0 and sp.simplify(lhs2) == 0)

# S2
q = (G + a) / (G - a) if MU != 'phi' else (G - a) / (G + a)
E = sp.exp(2 * a * t)
Phi = a * (q * E + 1) / (q * E - 1)
ode = sp.simplify(Phi.diff(t) - (a**2 - Phi**2))
ini = sp.simplify(Phi.subs(t, 0) - G)
lim = sp.simplify(((a * (E + 1) / (E - 1)) - a * sp.coth(a * t)).rewrite(sp.exp))
# signs: with G = a + h (h > 0), q = (2a + h)/h > 1
h = sp.symbols('h', positive=True)
dG = sp.factor(sp.simplify(Phi.diff(G).subs(G, a + h)))
dt = sp.factor(sp.simplify(Phi.diff(t).subs(G, a + h)))
# dPhi/dG = 4 a^2 E/((G-a)^2 (qE - 1)^2) > 0 and dPhi/dt = -4 a^2 q E/(qE - 1)^2 < 0; test the sign at random points
rng = random.Random(109)
sgn_ok = True
for _ in range(200):
    vals = {a: Fr(rng.randint(1, 50), rng.randint(1, 20)), h: Fr(rng.randint(1, 50), rng.randint(1, 50)),
            t: Fr(rng.randint(1, 50), rng.randint(1, 50))}
    vG = dG.subs(vals)
    vt = dt.subs(vals)
    sgn_ok &= bool(vG > 0) and bool(vt < 0)
ck("S2 Phi solves Phi' = a^2 - Phi^2, Phi(0) = G, q = 1 gives a coth(a t), dPhi/dG > 0 > dPhi/dt (200 random rational points)",
   ode == 0 and ini == 0 and lim == 0 and sgn_ok, f"dPhi/dG = {dG}")

# S3
k1 = 1 if MU != 'coth' else sp.Rational(1, 2)
diff3 = sp.expand((u + k1) * (sp.exp(2 * u) - 1) - u * (sp.exp(2 * u) + 1))
ser = sp.series(diff3, u, 0, 12).removeO()
ok3 = sp.simplify(diff3 - (sp.exp(2 * u) - 1 - 2 * u)) == 0 if MU != 'coth' else False
# e^{2u} - 1 - 2u = sum_{n>=2} (2u)^n/n! >= 0: check the series coefficients up to order 11
ok3 &= all(ser.coeff(u, n) >= 0 for n in range(12))
du = sp.simplify(sp.diff(u * sp.coth(u), u) - (sp.sinh(2 * u) / 2 - u) / sp.sinh(u)**2)
ok3 &= du == 0
ck("S3 coth u <= 1 + 1/u (difference e^{2u} - 1 - 2u, series coefficients >= 0) and d(u coth u)/du = (sinh 2u/2 - u)/sinh^2 u > 0",
   ok3)

# S4
lam = c / 2
rr = rho / c
Vz = 2 * (1 + 2 / rr) * (lam**2 * (lam + 1) * rr**3 - 3 * lam**2 * rr**2 + 9 * lam * rr - 9) / (rr**3 * (lam * rr - 3)**2)
cz = 9 if MU != 'vz' else 8
NZ = (1 + 2 * eps) * rho**3 / 8 - sp.Rational(3, 4) * rho**2 + sp.Rational(9, 2) * rho - cz
Vh_form = 8 * (2 + eps * rho) * NZ / (rho**4 * (rho - 6)**2)
ck("S4 V/c^4 = 8 (2 + eps rho) N_Z/(rho^4 (rho-6)^2) equals the Zerilli V (modes.Vzer form, lambda = c/2), eps = 1/c",
   sp.simplify(Vz / c**4 - Vh_form.subs(eps, 1 / c)) == 0)

# S5
rem = -sp.Rational(3, 4) * rho**2 + sp.Rational(9, 2) * rho - (9 if MU != 'nz' else 6)
disc = sp.discriminant(rem, rho)
ck("S5 N_Z - (1+2 eps) rho^3/8 = -3 rho^2/4 + 9 rho/2 - 9 < 0 for all rho (discriminant < 0, leading coefficient < 0), so V <= V+",
   disc < 0 and sp.Poly(rem, rho).LC() < 0, f"discriminant {disc}")

# S6
NZe = (1 + (2 if MU != 'deps' else -2) * eps) * rho**3 / 8 - sp.Rational(3, 4) * rho**2 + sp.Rational(9, 2) * rho - 9
dV = sp.diff((2 + eps * rho) * NZe, eps)
ok6a, _ = nonneg_coeffs(NZe.subs(rho, 6 + tau), (tau, eps))
ok6b, _ = nonneg_coeffs(dV.subs(rho, 6 + tau), (tau, eps))
ck("S6 V/c^4 increases in eps at fixed rho > 6: N_Z(6 + tau) and d/d eps[(2 + eps rho) N_Z] at rho = 6 + tau have coefficients >= 0",
   ok6a and ok6b)

# S7
Vp = (2 + r) / (r * (c * r - 6)**2) * (r**3 if MU == 'vplus' else 1)
num = sp.numer(sp.together(sp.diff(Vp, r)))
num_t = sp.expand(-num.subs(r, (6 + tau) / c) * c**6)
ok7, _ = nonneg_coeffs(sp.numer(sp.together(num_t)), (tau, c))
ck("S7 V+ = c^2 (c+2)(2+r)/(r (c r - 6)^2) decreases in r on r > r_s (minus the derivative's numerator has coefficients >= 0 in (tau, c))",
   ok7)

# S8
xr = r - 2 * sp.log(1 + r / 2)
lowb = r**2 / (4 * (1 + r / (4 if MU == 'xlow' else 2)))
d_up = sp.simplify(sp.diff(r**2 / 4 - xr, r))
d_lo = sp.simplify(sp.diff(xr - lowb, r))
ok8 = sp.simplify(d_up - r**2 / (2 * (r + 2))) == 0
num_lo = sp.numer(sp.together(d_lo))
den_lo = sp.denom(sp.together(d_lo))
ok8 &= nonneg_coeffs(num_lo, (r,))[0] and nonneg_coeffs(den_lo, (r,))[0]
ok8 &= sp.simplify((xr - lowb).subs(r, 0)) == 0 and sp.simplify((r**2 / 4 - xr).subs(r, 0)) == 0
dxdrho = sp.simplify(c**2 * sp.diff(xr.subs(r, rho / c), rho) - rho / (2 + rho / c))
ok8 &= dxdrho == 0
ck("S8 r^2/(4 (1 + r/2)) <= x(r) <= r^2/4 (derivatives r^2/(2(r+2)) and 2 r^2/(4 (r+2)^2) >= 0) and c^2 dx/drho = rho/(2 + eps rho)",
   ok8, f"d(x - lower)/dr = {sp.factor(d_lo)}")

# S9
fom = sp.sqrt(w**2 + R) - w
dfom = sp.simplify(sp.diff(fom, w))
# dfom = w/sqrt(w^2+R) - 1 < 0  <=>  w^2 < w^2 + R
ok9 = sp.simplify(dfom - (w / sp.sqrt(w**2 + R) - 1)) == 0
if MU == 'om':
    ok9 = ok9 and bool(dfom.subs({w: 1, R: 1}) > 0)
else:
    ok9 = ok9 and bool(dfom.subs({w: 1, R: 1}) < 0) and bool(dfom.subs({w: 100, R: sp.Rational(1, 100)}) < 0)
rs = 6 * eps
xs_lo = rs**2 / (4 * (1 + rs / 2))      # in units with c = 1/eps: c^2 x_s >= 9/(1+3 eps)
om_hat = (1 + 2 * eps) / 12
gain = sp.simplify(om_hat / eps**2 * xs_lo)
ok9 &= sp.simplify(gain - 3 * (1 + 2 * eps) / (4 * (1 + 3 * eps))) == 0
ok9 &= sp.simplify(sp.diff(gain, eps) + sp.Rational(3, 4) / (1 + 3 * eps)**2) == 0
ck("S9 sqrt(w^2 + R) - w decreases in w; omega x_s >= 3 (1 + 2 eps)/(4 (1 + 3 eps)), derivative -3/(4 (1 + 3 eps)^2) < 0", ok9)

# S10
i1 = sp.integrate(1 / (th * (th * rho - 6)**2), (rho, rT, sp.oo), conds='none')
i2 = sp.integrate(8 / rho**3 + 4 * eps / rho**2, (rho, rT, sp.oo))
ok10 = sp.simplify(i1 - 1 / (th**2 * (th * rT - 6))) == 0 and sp.simplify(i2 - (4 / rT**2 + 4 * eps / rT)) == 0
tl = sp.symbols('tl', positive=True)
Tform = 6 * (2 * (1 + tl) * i1 + 2 * (1 + 1 / tl) * i2 / (1 - th**2)**2)
Tstated = 12 * (1 + tl) / ((th**(2 if MU != 'tail' else 1)) * (th * rT - 6)) + 48 * (1 + 1 / tl) * (1 / rT**2 + eps / rT) / (1 - th**2)**2
ok10 &= sp.simplify(Tform - Tstated) == 0
ck("S10 tail: the two integrals and T = 12 (1+t)/(th^2 (th rT - 6)) + 48 (1 + 1/t)(1/rT^2 + eps/rT)/(1 - th^2)^2", ok10)

# S11
okP = True
for _ in range(2000):
    xv = Fr(rng.randint(1, 400), 1000)
    sv2 = 2 * xv                      # s^2 = 2 x_1; test with s as a float-free rational bound s_lo^2 <= s^2
    import math
    sv = Fr(math.isqrt(int(sv2 * 10**12)), 10**6)   # s_lo <= s
    cmin = math.ceil(12 / sv)
    cv = rng.randint(cmin, cmin + 3000)
    Vp_s = Fr(cv**2 * (cv + 2)) * (2 + sv) / (sv * (cv * sv - 6)**2)
    bnd = 4 * Fr(cv + 2) * (2 + sv) / sv**3
    okP &= Vp_s <= bnd
    Bv = 2 / xv
    # 2 (sqrt(A) + B)^2 <= 4 A + 4 B^2  (A = bnd)
    Pl = 16 * Fr(cv + 2) * (2 + sv) / sv**3 + (16 if MU != 'P' else 8) / xv**2
    # verify 2 (sqrt(A) + B)^2 <= Pl through (sqrt A + B)^2 <= 2A + 2B^2, exact: 2A + 2B^2 - (A + B^2 + 2 B sqrt A) = (sqrt A - B)^2
    okP &= 4 * bnd + 4 * Bv**2 <= Pl
ck("S11 P(l): V+(s) <= 4 (c+2)(2+s)/s^3 for c s >= 12, and 4 A + 4 B^2 <= P(l) = 16 (l^2+l)(2+s)/s^3 + 16/x_1^2 (2000 rational points)",
   okP)

# S12
xe, xs, C, D = sp.symbols('x_e x_s C D', positive=True)
L1 = -sp.log(xe + 1 / (2 * w)) / 2 - w * (x1 - xs) - C + sp.log(D)
L2 = -w * x1 - (sp.log(w) / 2 if MU != 'asm' else 0) - (sp.log(w * xe + sp.Rational(1, 2)) / 2 - w * xs + C) + sp.log(w * D)
ck("S12 assembly: -1/2 ln(x_e + 1/(2w)) - w (x_1 - x_s) - C + ln D = -w x_1 - 1/2 ln w - K + ln(w D), K = 1/2 ln(w x_e + 1/2) - w x_s + C",
   sp.simplify(sp.expand_log(L1 - L2, force=True)) == 0)

ck.done()
