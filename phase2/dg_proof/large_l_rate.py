#!/usr/bin/env python3
"""Closed forms for the 1/c coefficients of the large-l limits (RESULTS.md §4.3-4.4):

    c r_*   = rho_*   + a1/c + O(1/c^2),   a1 =  nu(rho_*) / |N_inf'(rho_*)|
    c r_neg = rho_neg + b1/c + O(1/c^2),   b1 = -Psi_1(rho_neg) / Psi_inf'(rho_neg)

with eps = 1/c, X = X_inf + eps X_1 + O(eps^2), nu = N_1 = X_1 - (rho-6) X_1', and Psi_1 the eps-derivative of
Psi = rho^2 (2 + eps rho) N^2 - 4 N_Z X^2, N_Z = (1+2 eps) rho^3/8 - 3 rho^2/4 + 9 rho/2 - 9 (large_l_proof.py).
X_1 comes in closed form from theta = s d/ds acting on u = I0(2 sqrt s), w = sqrt(s) I1(2 sqrt s), s = rho/2:
theta(A u + B w) = (s A' + s B) u + (A + s B') w, and sum_n n^k s^n/(n-1)!^2 = theta^k (s u).

Run from this directory:  python large_l_rate.py [--mutate=coef|nz|a1]
  coef  changes 3(n-3) to 3(n-2) in the closed form's coefficient polynomial (C2 and C3 must fail)
  nz    drops the 2 eps of N_Z in b1's formula (C3 must fail)
  a1    adds 1e-9 to a1 before the remainder check (C4 must fail)
Exits 1 when a check fails.
"""
import sys

import mpmath as mp
import sympy as sp

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
if MUT not in ("", "coef", "nz", "a1"):
    sys.exit(f"unknown mutation {MUT}")
FAILED = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""), flush=True)
    if not ok:
        FAILED.append(name)


s, n, e, rho = sp.symbols("s n epsilon rho")

# ---- the theta algebra on u = I0(2 sqrt s), w = sqrt(s) I1(2 sqrt s)
def theta(AB):
    A, B = AB
    return (sp.expand(s * sp.diff(A, s) + s * B), sp.expand(A + s * sp.diff(B, s)))


def apply_poly(p):
    """p(theta) (s u), for a polynomial p in n, as (A, B) with X = A u + B w."""
    coeffs = sp.Poly(sp.expand(p), n).all_coeffs()[::-1]
    term, out = (s, sp.Integer(0)), (sp.Integer(0), sp.Integer(0))
    for c in coeffs:
        out = (out[0] + c * term[0], out[1] + c * term[1])
        term = theta(term)
    return sp.expand(out[0]), sp.expand(out[1])


p_inf = (n - 2) * (n - 4)
q_sum = (n - 2) * (n**2 - 4 * n - 3) / 3            # sum_{a=0}^{n-3} (a-1)(a+2), summed by hand
p_one = (n - 2) * (3 * ((n - 2) if MUT == "coef" else (n - 3)) - (n - 4) * q_sum)
X0 = apply_poly(p_inf)
X1 = apply_poly(p_one)

print("== closed forms (u = I0(2 sqrt s), w = sqrt(s) I1(2 sqrt s), s = rho/2) ==")
print(f"   X_inf = ({sp.factor(X0[0])}) u + ({sp.factor(X0[1])}) w")
print(f"   X_1   = ({sp.factor(X1[0])}) u + ({sp.factor(X1[1])}) w")

# C1: X_inf equals large_l_limit.py's s[(s+3) I0 - 4 sqrt(s) I1]
check("C1 theta algebra gives X_inf = s(s+3) u - 4 s w", sp.expand(X0[0] - s * (s + 3)) == 0 and sp.expand(X0[1] + 4 * s) == 0)

# C2: Taylor coefficients of the closed form against the eps-derivative of RESULTS.md §4.1's product formula
NT = 40
z = sp.Symbol("z")
u_ser = sum(z**k / sp.factorial(k)**2 for k in range(NT + 2))             # I0(2 sqrt z)
w_ser = sum(z**(k + 1) / (sp.factorial(k) * sp.factorial(k + 1)) for k in range(NT + 2))   # sqrt(z) I1(2 sqrt z)
X1_ser = sp.expand((X1[0] * u_ser + X1[1] * w_ser).subs(s, z))
bad = []
for m in range(1, NT + 1):
    if m <= 2:
        an = sp.Rational(3, 2) if m == 1 else sp.Integer(0)
    else:
        an = sp.Integer(m - 2) * ((m - 4) + 3 * (m - 3) * e) / (2**m * sp.factorial(m - 1)**2)
        for a in range(0, m - 2):
            an *= 1 - (a - 1) * (a + 2) * e
    d1 = sp.diff(an, e).subs(e, 0)                    # coefficient of rho^m in X_1
    got = X1_ser.coeff(z, m) / 2**m                   # (rho/2)^m -> rho^m
    if sp.simplify(got - d1) != 0:
        bad.append(m)
check(f"C2 closed-form X_1 equals d/deps of the product formula, exactly, rho^1 .. rho^{NT}", not bad, f"mismatch at {bad[:5]}")

# ---- numbers
mp.mp.dps = 60
uf = lambda S: mp.besseli(0, 2 * mp.sqrt(S))                                # noqa: E731
wf = lambda S: mp.sqrt(S) * mp.besseli(1, 2 * mp.sqrt(S))                   # noqa: E731
X0f = sp.lambdify(s, X0[0], "mpmath"), sp.lambdify(s, X0[1], "mpmath")
X1f = sp.lambdify(s, X1[0], "mpmath"), sp.lambdify(s, X1[1], "mpmath")
Xinf = lambda r: X0f[0](r / 2) * uf(r / 2) + X0f[1](r / 2) * wf(r / 2)      # noqa: E731
Xone = lambda r: X1f[0](r / 2) * uf(r / 2) + X1f[1](r / 2) * wf(r / 2)      # noqa: E731
D = lambda f, r, k=1: mp.diff(f, r, k)                                       # noqa: E731
Ninf = lambda r: Xinf(r) - (r - 6) * D(Xinf, r)                              # noqa: E731
Nu = lambda r: Xone(r) - (r - 6) * D(Xone, r)                                # noqa: E731
NZ0 = lambda r: r**3 / 8 - 3 * r**2 / 4 + 9 * r / 2 - 9                     # noqa: E731
Psi_inf = lambda r: 2 * r**2 * Ninf(r)**2 - 4 * NZ0(r) * Xinf(r)**2          # noqa: E731
nz_eps = 0 if MUT == "nz" else 2


def Psi_one(r):
    return r**3 * Ninf(r)**2 + 4 * r**2 * Ninf(r) * Nu(r) - 4 * nz_eps * r**3 / 8 * Xinf(r)**2 - 8 * NZ0(r) * Xinf(r) * Xone(r)


rs = mp.findroot(Ninf, mp.mpf("8.4857"))
rn = mp.findroot(Psi_inf, mp.mpf("9.636"))
a1 = Nu(rs) / abs(D(Ninf, rs))
b1 = -Psi_one(rn) / D(Psi_inf, rn)
print("\n== coefficients ==")
print(f"   rho_*   = {mp.nstr(rs, 25)}   N_inf'(rho_*)   = {mp.nstr(D(Ninf, rs), 15)}   nu(rho_*)   = {mp.nstr(Nu(rs), 15)}")
print(f"   rho_neg = {mp.nstr(rn, 25)}   Psi_inf'(rho_neg) = {mp.nstr(D(Psi_inf, rn), 15)}   Psi_1(rho_neg) = {mp.nstr(Psi_one(rn), 15)}")
print(f"   a1 = {mp.nstr(a1, 20)}")
print(f"   b1 = {mp.nstr(b1, 20)}")
check("C3 a1 and b1 round to RESULTS.md §4.3's 3.515486 and 5.839393",
      mp.nstr(a1, 7) == "3.515486" and mp.nstr(b1, 7) == "5.839393", f"{mp.nstr(a1, 7)}, {mp.nstr(b1, 7)}")
check("C3b rho_* and rho_neg equal Theorem L's 8.485700967373530 and 9.635989442586144",
      abs(rs - mp.mpf("8.485700967373530")) < 1e-15 and abs(rn - mp.mpf("9.635989442586144")) < 1e-15)

# ---- C4: direct roots of the exact N_l and Psi_l (RESULTS.md §4.1 coefficients), and the O(1/c^2) remainder
print("\n== C4: direct roots at large l, remainder R = ((c r - rho) c - coefficient) c ==")
mp.mp.dps = 90
a1u = a1 + (mp.mpf("1e-9") if MUT == "a1" else 0)
NMAX = 90


def series(l):
    ep = mp.mpf(1) / ((l + 2) * (l - 1))
    a = [mp.mpf(0)] * (NMAX + 1)
    a[1] = mp.mpf(3) / 2
    for m in range(3, min(NMAX, l + 2) + 1):
        v = mp.mpf(m - 2) * ((m - 4) + 3 * (m - 3) * ep) / (2**m * mp.factorial(m - 1)**2)
        for k in range(0, m - 2):
            v *= 1 - (k - 1) * (k + 2) * ep
        a[m] = v
    return ep, a


def roots(l):
    ep, a = series(l)
    Xl = lambda r: sum(a[m] * r**m for m in range(1, NMAX + 1))                         # noqa: E731
    Xp = lambda r: sum(m * a[m] * r**(m - 1) for m in range(1, NMAX + 1))               # noqa: E731
    Nl = lambda r: Xl(r) - (r - 6) * Xp(r)                                              # noqa: E731
    NZ = lambda r: (1 + 2 * ep) * r**3 / 8 - 3 * r**2 / 4 + 9 * r / 2 - 9               # noqa: E731
    Pl = lambda r: r**2 * (2 + ep * r) * Nl(r)**2 - 4 * NZ(r) * Xl(r)**2                # noqa: E731
    return 1 / ep, mp.findroot(Nl, rs + a1 * ep), mp.findroot(Pl, rn + b1 * ep)


stored = {100000: ("3.515486", "5.839393"), 1000000: ("3.515486", "5.839393"), 10000000: ("3.515486", "5.839393")}
print("        l     (c r_* - rho_*) c      R_*           (c r_neg - rho_neg) c   R_neg")
Rs, Rn, ok_tab = [], [], True
for l in (1000, 10000, 100000, 1000000, 10000000):
    c, x, y = roots(l)
    ps, pn = (x - rs) * c, (y - rn) * c
    Rs.append((ps - a1u) * c)
    Rn.append((pn - b1) * c)
    print(f"   {l:>8}   {mp.nstr(ps, 12):>16}   {mp.nstr(Rs[-1], 10):>12}   {mp.nstr(pn, 12):>16}   {mp.nstr(Rn[-1], 10):>12}")
    if l in stored:
        ok_tab &= (mp.nstr(ps, 7), mp.nstr(pn, 7)) == stored[l]
check("C4a (c r - rho) c at l = 1e5, 1e6, 1e7 equals threshold_isolation_output.txt's F table (6 decimals)", ok_tab)
dif = lambda R: [abs(R[i + 1] - R[i]) for i in range(len(R) - 1)]          # noqa: E731
shrink = lambda R: all(d2 < d1 for d1, d2 in zip(dif(R), dif(R)[1:]))       # noqa: E731
check("C4b the remainders R_* and R_neg settle: successive differences shrink at every step, |R| < 100",
      shrink(Rs) and shrink(Rn) and max(abs(x) for x in Rs + Rn) < 100,
      f"R_* diffs {[mp.nstr(d, 3) for d in dif(Rs)]}, R_neg diffs {[mp.nstr(d, 3) for d in dif(Rn)]}")

print("\nFAILED: " + ", ".join(FAILED) if FAILED else "\nall checks passed")
sys.exit(1 if FAILED else 0)
