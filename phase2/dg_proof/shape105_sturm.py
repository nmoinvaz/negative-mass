"""
#105: exact zero counts of V^ for l = 2..LMAX (default 100), a cross-check of Theorem 4 that shares only the
coefficients a_n (rescaled.a_dict, checked against chi_poly) with shape105_proof.py.

sign V^ = sign S / (rho - 6) on rho > 0 (vhat_structure.py, identity (S)), and S(0) = S(6) = 0, so
T = S / (rho (rho - 6)) has the sign of V^ / rho on rho > 0.  For each l, in exact integer arithmetic:
  D1. Descartes' rule on (1+y)^d T(6/(1+y)) (the image of (0, 6)): 0 sign changes, so T has no root in (0, 6); T(6) > 0.
  D2. Descartes' rule on T(6 + t): 2 sign changes, so at most 2 roots in (6, oo).
  D3. T < 0 at both ends of a certified bracket [lo, hi] of rho_* (N changes sign on it), and the leading coefficient
      of T is > 0.  With D1, D2: exactly one root in (6, lo), exactly one in (hi, oo), so V^ has exactly two sign
      changes on (0, oo), the lower one in (r_s, r_*).
  D4. exact bisection of the lower root to width 2^-44, so c r_low is bracketed for every l (table, monotone in l).
Sturm cross-check: sympy count_roots (Sturm sequences) on (0, 6], (6, lo], [hi, oo) for l = 2..SMAX (default 20).
Controls: a planted polynomial with known roots through the same counter (roots 1, 7, 8: D1 must give 1 change, D2 2).
Mutations: --mutate=coef (perturb a_5), sign (flip the expected sign at the rho_* bracket), planted (move a planted root).
"""
import argparse
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
import rescaled as R

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
ap.add_argument('--lmax', type=int, default=100)
ap.add_argument('--smax', type=int, default=20)
args = ap.parse_args()
MUT = set(m for m in args.mutate.split(',') if m)
if 'coef' in MUT:
    R.MUT.add('coef')
failures = []
t0 = time.time()


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
    if not ok:
        failures.append(name)


# integer / Fraction polynomial helpers, lists of coefficients from degree 0 upward
def pmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return out


def padd(*ps):
    n = max(len(p) for p in ps)
    out = [Fr(0)] * n
    for p in ps:
        for i, a in enumerate(p):
            out[i] += a
    return out


def pscale(p, k):
    return [k * a for a in p]


def pder(p):
    return [i * p[i] for i in range(1, len(p))]


def pdiv_linear(p, r0):
    """p / (x - r0) by synthetic division; returns (quotient, remainder)."""
    n = len(p) - 1
    q = [Fr(0)] * n
    acc = Fr(0)
    for i in range(n, 0, -1):
        acc = p[i] + acc * r0
        q[i - 1] = acc
    rem = p[0] + acc * r0
    return q, rem


def peval(p, x):
    acc = Fr(0)
    for a in reversed(p):
        acc = acc * x + a
    return acc


def taylor_shift(p, a):
    """coefficients of p(x + a)."""
    q = list(p)
    n = len(q)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            q[j] += a * q[j + 1]
    return q


def sign_changes(p):
    sg = [1 if a > 0 else -1 for a in p if a != 0]
    return sum(1 for x, y in zip(sg, sg[1:]) if x != y)


def desc_0_6(p):
    """Descartes count for roots in (0, 6): sign changes of (1+y)^d p(6/(1+y))."""
    d = len(p) - 1
    rev = [p[d - i] * Fr(6) ** (d - i) for i in range(d + 1)]      # z^d p(6/z), z = 1 + y
    return sign_changes(taylor_shift(rev, 1))


def desc_6_inf(p):
    return sign_changes(taylor_shift(p, 6))


def build_T(l):
    a, eps = R.a_dict(l)
    X = [Fr(0)] * (max(a) + 1)
    for n, v in a.items():
        X[n] = v
    X1, X2 = pder(X), pder(pder(X))
    r6 = [Fr(-6), Fr(1)]
    rr = [Fr(0), Fr(1)]
    w = [Fr(2), eps]
    N = padd(X, pscale(pmul(r6, X1), -1))
    Np = pscale(pmul(r6, X2), -1)
    S = padd(pmul(pmul(rr, X), padd(pscale(N, eps), pmul(w, Np))), pscale(pmul(pmul(w, N), padd(X, pscale(pmul(rr, X1), 2))), -1))
    q, rem6 = pdiv_linear(S, Fr(6))
    T, rem0 = pdiv_linear(q, Fr(0))
    while T and T[-1] == 0:
        T.pop()
    return T, N, rem6, rem0


print("== planted control for the counter: p = (x - 1)(x - 7)(x - 8)(x + 1), all roots real so Descartes is exact ==")
pr = Fr(13, 2) if 'planted' in MUT else Fr(1)
planted = pmul(pmul(pmul([-pr, Fr(1)], [Fr(-7), Fr(1)]), [Fr(-8), Fr(1)]), [Fr(1), Fr(1)])
c06, c6i = desc_0_6(planted), desc_6_inf(planted)
check(f"C1: Descartes on (0, 6) gives {c06} (one root, 1) and on (6, oo) gives {c6i} (two roots, 7 and 8)", c06 == 1 and c6i == 2)
tau_ = Fr(9, 2)
pl2 = pmul(pmul([-tau_, Fr(1)], [Fr(-7), Fr(1)]), [Fr(1), Fr(0), Fr(1)])
check(f"C2: a root at 9/2 with x^2 + 1: Descartes on (0, 6) gives {desc_0_6(pl2)} >= 1, odd (an upper bound with the right parity)",
      desc_0_6(pl2) >= 1 and desc_0_6(pl2) % 2 == 1)

print(f"\n== exact counts, l = 2..{args.lmax} ==")
okD = True
rows = []
for l in range(2, args.lmax + 1):
    T, N, rem6, rem0 = build_T(l)
    ser = R.make_series(l)
    guess_star, _ = R.locate(ser)
    lo, hi = R.certify_root(ser, 'N', guess_star, +1)
    lo, hi = R.refine(ser, 'N', lo, hi, +1, 10)
    d1, d2 = desc_0_6(T), desc_6_inf(T)
    T6, Tlo, Thi = peval(T, Fr(6)), peval(T, lo), peval(T, hi)
    want_sign = 1 if 'sign' in MUT else -1
    ok = (rem6 == 0 and rem0 == 0 and d1 == 0 and d2 == 2 and T6 > 0 and T[-1] > 0
          and (Tlo > 0) == (want_sign > 0) and (Thi > 0) == (want_sign > 0) and Tlo != 0 and Thi != 0)
    # bisect the lower root in (6, lo): T(6) > 0 > T(lo)
    a_, b_ = Fr(6), lo
    for _ in range(48):
        m = (a_ + b_) / 2
        if peval(T, m) > 0:
            a_ = m
        else:
            b_ = m
        if b_ - a_ < Fr(1, 2 ** 44):
            break
    rows.append((l, a_, b_, lo, hi, len(T) - 1))
    if not ok:
        okD = False
        print(f"   l = {l}: rem {rem6}, {rem0}; D1 {d1}; D2 {d2}; T(6) {float(T6):.3g}; T(lo) {float(Tlo):.3g}; T(hi) {float(Thi):.3g}")
    if l in (2, 3, 5, 10, 16, 17, 20, 30, 50, 75, 100) or l == args.lmax:
        print(f"   l = {l:3d}  deg T = {len(T) - 1:3d}  D1 = {d1}  D2 = {d2}  c r_low in [{float(a_):.12f}, {float(b_):.12f}]"
              f"  c r_* in [{float(lo):.12f}, {float(hi):.12f}]   ({time.time() - t0:.0f} s)", flush=True)
check(f"D1-D3: for every l = 2..{args.lmax}: S = rho (rho - 6) T exactly, T has no root in (0, 6] (Descartes 0, T(6) > 0), "
      f"exactly one in (6, r_* c) and one beyond (Descartes 2, T < 0 on the r_* c bracket, LC > 0)", okD)
dec = all(rows[i + 1][2] < rows[i][1] for i in range(len(rows) - 1))
check(f"D4: c r_low decreases strictly in l for l = 2..{args.lmax} (exact brackets disjoint and ordered)", dec)
print("   l, c r_low bracket (exact, width <= 2^-44):")
for l, a_, b_, lo, hi, dg in rows:
    if l <= 20 or l % 10 == 0:
        print(f"   {l:3d}  {float(a_):.13f}  {float(b_):.13f}   l^2 r_low = {float(a_) * l * l / ((l + 2) * (l - 1)):.10f}")

print(f"\n== independent isolation (sympy Poly.intervals, its own continued-fraction code), l = 2..{args.lmax} ==")
rho = sp.Symbol('rho')
okI = True
for l, a_, b_, lo, hi, dg in rows:
    T, N, _, _ = build_T(l)
    P = sp.Poly([sp.Rational(c.numerator, c.denominator) for c in reversed(T)], rho)
    iv = [(x0, x1) for (x0, x1), mlt in P.intervals() if x1 > 0]
    if len(iv) == 2:
        (p0, p1), (q0, q1) = iv
        lo_ok = p1 >= sp.Rational(a_.numerator, a_.denominator) and p0 <= sp.Rational(b_.numerator, b_.denominator)
        ok = p0 >= 6 and lo_ok and q0 >= sp.Rational(hi.numerator, hi.denominator) - 1
    else:
        ok = False
    if not ok:
        okI = False
        print(f"   l = {l}: sympy intervals {iv}")
    if l in (2, 50, args.lmax):
        print(f"   l = {l:3d}: positive isolating intervals {[(float(x0), float(x1)) for x0, x1 in iv]}   ({time.time() - t0:.0f} s)", flush=True)
check(f"I1: sympy isolates exactly two positive roots of T for every l = 2..{args.lmax}, the first meeting the bisected bracket", okI)

print(f"\n== Sturm cross-check (sympy count_roots), l = 2..{args.smax} ==")
okS = True
for l, a_, b_, lo, hi, dg in rows:
    if l > args.smax:
        break
    T, N, _, _ = build_T(l)
    P = sp.Poly([sp.Rational(c.numerator, c.denominator) for c in reversed(T)], rho)
    n06 = P.count_roots(sp.Rational(1, 10 ** 30), 6)
    n6s = P.count_roots(6, sp.Rational(lo.numerator, lo.denominator))
    nsb = P.count_roots(sp.Rational(lo.numerator, lo.denominator), sp.Rational(hi.numerator, hi.denominator))
    nbe = P.count_roots(sp.Rational(hi.numerator, hi.denominator), None)
    if (n06, n6s, nsb, nbe) != (0, 1, 0, 1):
        okS = False
        print(f"   l = {l}: Sturm counts (0,6] {n06}, (6, r_*] {n6s}, bracket {nsb}, beyond {nbe}")
    if l in (2, 10, args.smax):
        print(f"   l = {l:3d}: Sturm counts (1e-30, 6] {n06}, [6, lo] {n6s}, [lo, hi] {nsb}, [hi, oo) {nbe}   ({time.time() - t0:.0f} s)", flush=True)
check(f"S1: Sturm counts agree for l = 2..{args.smax}: 0 roots in (1e-30, 6], 1 in [6, lo], 0 on the r_* bracket, 1 beyond", okS)
print(f"total {time.time() - t0:.0f} s")
sys.exit(1 if failures else 0)
