#!/usr/bin/env python3
"""Independent review of #105 (Theorem 4 and Theorem 4L of RESULTS.md 4.6), issue #571.

Written from RESULTS.md 1 to 4.6 (statements) before shape105.md or any shape105_*.py was opened.
Shares no code with shape105_*.py or chi_poly.  Uses only the standard library (fractions), sympy
(for the symbolic identities and exact Sturm counts) and mpmath (floats and iv for the 4L checks).

Variables: rho = c r, eps = 1/c, c = (l+2)(l-1), r_s <-> rho = 6.
Every check exits non-zero if it fails; --mutate=NAME breaks one input (see MUTATIONS).
  python3 review_shape105.py                      all checks (exit 0)
  python3 review_shape105.py --mutate=NAME        one broken input, must exit 1
  python3 review_shape105.py --mutations          run the unmutated script and every mutation, report exit codes
  python3 review_shape105.py --mutations --only=none,toy,...   the same for a subset ('none' = unmutated)
"""
import sys, os, subprocess, itertools, random, time
from fractions import Fraction as F
from math import comb, factorial

MUTATIONS = ['n5_box', 'toy', 'desc_x', 'a3_coef', 'nz_const', 'w_vx_scale', 'w_coeff', 'box_eps', 'a5_sign', 'x1_ratio', 'k1_bound',
             'psi_sign', 'sturm_nz', 'barrier_thr', 'low_bracket', 'low_K', 'low_window', 'low_slope', 'low_lmin']
MUT = None
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        MUT = a.split('=', 1)[1]
        assert MUT in MUTATIONS, MUT
FAILS = []

if '--mutations' in sys.argv:
    here = os.path.abspath(__file__)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    rows = []
    allok = True
    only = [a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--only=')]
    names = ([None] + MUTATIONS) if not only else [None if n == 'none' else n for n in only[0].split(',')]
    for name in names:
        cmd = [sys.executable, '-u', here] + (['--mutate=' + name] if name else [])
        p = subprocess.run(cmd, capture_output=True, text=True, env=env)
        fails = [ln[5:].split(' : ')[0][:90] for ln in p.stdout.splitlines() if ln.startswith('FAIL ')]
        want = 0 if name is None else 1
        good = (p.returncode == want)
        allok &= good
        rows.append((name or '(unmutated)', p.returncode, want, good, fails))
        print('%-14s exit %d (expected %d) %s' % (name or '(unmutated)', p.returncode, want, 'ok' if good else 'WRONG'), flush=True)
        for f in fails:
            print('      fired: ' + f, flush=True)
        if p.returncode not in (0, 1):
            print('      stderr tail: ' + p.stderr.strip().splitlines()[-1][:200] if p.stderr.strip() else '', flush=True)
    sys.exit(0 if allok else 1)


def check(name, ok, detail=''):
    print(('PASS ' if ok else 'FAIL ') + name + ((' : ' + detail) if detail else ''), flush=True)
    if not ok:
        FAILS.append(name)
        if MUT is not None:          # a mutation has fired: stop here (the matrix only needs the exit code and the first failure)
            print('mutation %s fired; stopping' % MUT, flush=True)
            sys.exit(1)
    return ok


# ---------------------------------------------------------------------------------------------
# bivariate polynomials in (rho, eps) with Fraction coefficients: dict {(i, j): coeff}
# ---------------------------------------------------------------------------------------------
def padd(*ps):
    r = {}
    for p in ps:
        for k, v in p.items():
            r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def pscale(p, s):
    return {k: v * s for k, v in p.items()} if s != 0 else {}


def pmul(p, q):
    r = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            r[(i + k, j + l)] = r.get((i + k, j + l), 0) + a * b
    return {k: v for k, v in r.items() if v != 0}


def ppow(p, n):
    r = {(0, 0): F(1)}
    for _ in range(n):
        r = pmul(r, p)
    return r


def pdiff_rho(p):
    return {(i - 1, j): v * i for (i, j), v in p.items() if i > 0}


def peval(p, rho, eps):
    return sum(v * rho ** i * eps ** j for (i, j), v in p.items())


RHO = {(1, 0): F(1)}
EPS = {(0, 1): F(1)}
ONE = {(0, 0): F(1)}


def pconst(c):
    return {(0, 0): F(c)} if c != 0 else {}


def pshift_rho(p, a):
    """p(rho -> a + s) as a polynomial in s (variable named rho)."""
    r = {}
    for (i, j), v in p.items():
        for k in range(i + 1):
            r[(k, j)] = r.get((k, j), 0) + v * comb(i, k) * F(a) ** (i - k)
    return {k: v for k, v in r.items() if v != 0}


# ---------------------------------------------------------------------------------------------
# definitions from RESULTS.md
# ---------------------------------------------------------------------------------------------
def poch(x, m):
    r = 1
    for t in range(m):
        r *= (x + t)
    return r


def chi_coeffs(l):
    """Lemma A: c_n for n = 1..l+2 (c_1 = 3/2 by Lemma A(i); the closed form agrees at n >= 3)."""
    cs = {1: F(3, 2), 2: F(0)}
    for n in range(3, l + 3):
        cs[n] = F((n - 2) * ((n - 4) * l * (l + 1) + n - 1) * poch(l - n + 3, 2 * n - 4),
                  2 ** n * factorial(n - 1) ** 2)
    return cs


def X_poly_l(l):
    """X(rho) = c chi(rho/c) = sum c_n c^(1-n) rho^n, univariate list of Fractions (index = power)."""
    c = (l + 2) * (l - 1)
    cs = chi_coeffs(l)
    X = [F(0)] * (l + 3)
    for n, v in cs.items():
        X[n] = v * F(c) ** (1 - n)
    return X


def a_n_poly(n):
    """a_n(eps) of 4.1 as a polynomial in eps (dict {(0,j):.}), the same for every l with n <= l+2."""
    if n == 1:
        return pconst(F(3, 2))
    if n == 2:
        return {}
    pref = F(n - 2, 2 ** n * factorial(n - 1) ** 2)
    p = padd(pconst(n - 4), pscale(EPS, 3 * (n - 3)))
    for a in range(0, n - 2):
        p = pmul(p, padd(ONE, pscale(EPS, -(a - 1) * (a + 2))))
    return pscale(p, pref)


# Variant polynomials used by the checks (mutations edit them)
def NZ_poly():
    const = -9
    if MUT == 'nz_const':
        const = -5
    p = padd(pscale(pmul(padd(ONE, pscale(EPS, 2)), ppow(RHO, 3)), F(1, 8)),
             pscale(ppow(RHO, 2), F(-3, 4)), pscale(RHO, F(9, 2)), pconst(const))
    if MUT == 'w_coeff':
        p = padd(p, pscale(RHO, F(-9)))   # linear coefficient 9/2 -> -9/2
    return p


def X5_N5():
    X5, N5 = {}, {}
    for n in range(1, 6):
        an = a_n_poly(n)
        if MUT == 'a5_sign' and n == 5:
            an = pscale(an, -1)
        X5 = padd(X5, pmul(an, ppow(RHO, n)))
        # N = sum a_n rho^n (1 - n + 6n/rho)
        N5 = padd(N5, pmul(an, padd(pscale(ppow(RHO, n), 1 - n), pscale(ppow(RHO, n - 1), 6 * n))))
    return X5, N5


# ---------------------------------------------------------------------------------------------
# Bernstein positivity on a box (exact), with subdivision
# ---------------------------------------------------------------------------------------------
def bern_coeffs(P, box):
    """Bernstein coefficients of P(rho, eps) on box = ((r0, r1), (e0, e1)) at the minimal degrees."""
    (r0, r1), (e0, e1) = box
    m = max(i for i, _ in P)
    n = max(j for _, j in P)
    # substitute rho = r0 + (r1-r0) u, eps = e0 + (e1-e0) v: monomial coefficients in (u, v)
    A = [[F(0)] * (n + 1) for _ in range(m + 1)]
    for (i, j), v in P.items():
        for k in range(i + 1):
            for l in range(j + 1):
                A[k][l] += v * comb(i, k) * F(r0) ** (i - k) * F(r1 - r0) ** k * comb(j, l) * F(e0) ** (j - l) * F(e1 - e0) ** l
    B = [[F(0)] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        for j in range(n + 1):
            s = F(0)
            for k in range(i + 1):
                for l in range(j + 1):
                    s += A[k][l] * F(comb(i, k) * comb(j, l), comb(m, k) * comb(n, l))
            B[i][j] = s
    return B


def split1(vec):
    """de Casteljau split of 1D Bernstein coefficients at 1/2."""
    left, right = [], []
    cur = list(vec)
    while cur:
        left.append(cur[0])
        right.append(cur[-1])
        cur = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
    return left, right[::-1]


def split_axis(B, axis):
    m, n = len(B), len(B[0])
    if axis == 0:
        L = [[None] * n for _ in range(m)]
        R = [[None] * n for _ in range(m)]
        for j in range(n):
            l, r = split1([B[i][j] for i in range(m)])
            for i in range(m):
                L[i][j], R[i][j] = l[i], r[i]
    else:
        L, R = [], []
        for i in range(m):
            l, r = split1(B[i])
            L.append(l)
            R.append(r)
    return L, R


def bernstein_positive(P, box, maxdepth=14, strict=True):
    """True iff P > 0 on the box, proved by exact Bernstein coefficients and subdivision.
    Returns (ok, number of leaf boxes, min leaf coefficient)."""
    B0 = bern_coeffs(P, box)
    stack = [(B0, 0)]
    leaves, mn = 0, None
    while stack:
        B, d = stack.pop()
        lo = min(min(r) for r in B)
        if lo > 0:
            leaves += 1
            mn = lo if mn is None else min(mn, lo)
            continue
        if d >= maxdepth:
            return False, leaves, lo
        # a corner value (coefficient at a vertex) <= 0 means P <= 0 at that vertex: fail at once
        m, n = len(B) - 1, len(B[0]) - 1
        if min(B[0][0], B[m][0], B[0][n], B[m][n]) <= 0:
            return False, leaves, lo
        L, R = split_axis(B, d % 2 if n > 0 else 0)
        stack.append((L, d + 1))
        stack.append((R, d + 1))
    return True, leaves, mn


# ---------------------------------------------------------------------------------------------
print('# review_shape105.py  (issue #571)')
import platform
print('# python', sys.version.split()[0], ' sympy', __import__('sympy').__version__, ' mpmath', __import__('mpmath').__version__, ' host', platform.node(), ' mutation:', MUT)

import sympy as sp
import mpmath as mp
r_, e_ = sp.symbols('rho eps')


def sympify_poly(p):
    return sum(sp.Rational(v.numerator, v.denominator) * r_ ** i * e_ ** j for (i, j), v in p.items())


# ---------------------------------------------------------------------------------------------
# Step 0: my transcription of the definitions is consistent
# ---------------------------------------------------------------------------------------------
print('\n== Step 0: definitions ==')
ok = True
for l in range(2, 41):
    c = (l + 2) * (l - 1)
    cs = chi_coeffs(l)
    K = (l - 1) * l * (l + 1) * (l + 2)
    ok &= (cs[3] == F(-K, 32) and cs[4] == F(K, 96))
    ok &= all(cs[n] >= 0 for n in range(4, l + 3)) and cs[l + 2] > 0
    # 4.1: a_n(eps) with eps = 1/c reproduces X
    X = X_poly_l(l)
    for n in range(1, l + 3):
        ok &= (peval(a_n_poly(n), 0, F(1, c)) == X[n])
    # the series stops at n = l+2: a_{l+3}(1/c) = 0
    ok &= (peval(a_n_poly(l + 3), 0, F(1, c)) == 0)
check('Lemma A(i) values c3, c4, signs of c_n (n>=4), c_{l+2}>0, and 4.1 a_n(1/c) = c^{1-n} c_n, l=2..40', ok)

# the closed form n=1 value of the pochhammer formula is 3/2 (rising factorial with negative index)
check('closed form at n=1 equals 3/2 (Gamma(l)/Gamma(l+2) = 1/(l(l+1)))',
      F(-1) * F(-3) / (2 * 1) == F(3, 2))

# (Z): psi0_xx = V psi0, exactly, l = 2..14, from the definitions (independent of chi_poly)
rr = sp.symbols('r')


def check_Z(l):
    c = (l + 2) * (l - 1)
    cs = chi_coeffs(l)
    chi = sum(sp.Rational(v.numerator, v.denominator) * rr ** n for n, v in cs.items())
    psi = chi / (c * rr - 6)
    f = 1 + 2 / rr
    lam = sp.Rational(c, 2)
    V = 2 * f * (lam ** 2 * rr ** 2 * ((lam + 1) * rr - 3) + 9 * (lam * rr - 1)) / (rr ** 3 * (lam * rr - 3) ** 2)
    g = f * sp.diff(psi, rr) / psi
    psixx = f * sp.diff(f * sp.diff(psi, rr), rr)
    return sp.simplify(psixx - V * psi) == 0, sp.simplify(sp.cancel(f * sp.diff(g, rr) - (V - g ** 2))) == 0


t0 = time.time()
oks = [check_Z(l) for l in range(2, 11)]
check('(Z) psi0_xx = V psi0 and g\' = V - g^2 exactly from the definitions, l = 2..10',
      all(a and b for a, b in oks), 'chi built from Lemma A(i) closed form; %.0fs' % (time.time() - t0))

# V in the rho variables; the quadratic form Psi and V-hat = 2 g^2 - V
NZs = (1 + 2 * e_) * r_ ** 3 / 8 - sp.Rational(3, 4) * r_ ** 2 + sp.Rational(9, 2) * r_ - 9
c_ = sp.symbols('c', positive=True)
lam = c_ / 2
rcc = r_ / c_
Vdef = 2 * (1 + 2 / rcc) * (lam ** 2 * rcc ** 2 * ((lam + 1) * rcc - 3) + 9 * (lam * rcc - 1)) / (rcc ** 3 * (lam * rcc - 3) ** 2)
Vform = 8 * c_ ** 4 * (2 + r_ / c_) * NZs.subs(e_, 1 / c_) / (r_ ** 4 * (r_ - 6) ** 2)
check('V(def) = 8c^4(2+eps rho) N_Z/(rho^4 (rho-6)^2), symbolic in (rho, c)', sp.simplify(Vdef - Vform) == 0)
_m, MUT = MUT, None
check('NZ_poly() (this script, unmutated) equals the N_Z of 4.2', sp.expand(sympify_poly(NZ_poly()) - NZs) == 0)
MUT = _m


# ---------------------------------------------------------------------------------------------
# Step 1: the barrier W = 2 V^3 - V_x^2 > 0 on [5, 6) and (6, oo)
#   d/dx = f d/dr = c^2 (2 + eps rho)/rho d/d rho,  V = 8 c^4 G/(rho^4 t^2),  G = (2+eps rho) N_Z,  t = rho - 6
#   V_x = 8 c^6 (2+eps rho) D/(rho^6 t^3),  D = G' rho t - G (6 rho - 24)
#   W = 64 c^12 (2+eps rho)^2 Q/(rho^12 t^6),  Q = 16 (2+eps rho) N_Z^3 - D^2
# ---------------------------------------------------------------------------------------------
print('\n== Step 1: barrier W ==')
NZ = NZ_poly()
T6 = padd(RHO, pconst(-6))
TWOE = padd(pconst(2), pmul(EPS, RHO))
G = pmul(TWOE, NZ)
D = padd(pmul(pmul(pdiff_rho(G), RHO), T6), pscale(pmul(G, padd(pscale(RHO, 6), pconst(-24))), -1))
vx_scale = 25 if MUT == 'w_vx_scale' else 1
Q = padd(pscale(pmul(TWOE, ppow(NZ, 3)), 16), pscale(pmul(D, D), -vx_scale))


def divide_by_t(P):
    """exact division of P (poly in rho, coefficients in eps) by (rho - 6); returns (quotient, remainder)."""
    deg = max(i for i, _ in P)
    # synthetic division, coefficients are eps-polynomials
    coef = {i: {j: v for (ii, j), v in P.items() if ii == i} for i in range(deg + 1)}
    q = {}
    carry = {}
    for i in range(deg, -1, -1):
        cur = dict(coef[i])
        for j, v in carry.items():
            cur[j] = cur.get(j, 0) + v
        if i > 0:
            q[i - 1] = {j: v for j, v in cur.items() if v != 0}
            carry = {j: 6 * v for j, v in cur.items()}
        else:
            rem = {j: v for j, v in cur.items() if v != 0}
    Pq = {(i, j): v for i, d in q.items() for j, v in d.items()}
    return Pq, rem


Q1, rem1 = divide_by_t(Q)
Q2, rem2 = divide_by_t(Q1)
check('Q = 16(2+eps rho)N_Z^3 - D^2 is divisible by (rho-6)^2 exactly (W has only a 1/(rho-6)^4 pole)',
      not rem1 and not rem2, 'remainders %s, %s' % (rem1, rem2))
if not rem1 and not rem2:
    PW = pscale(Q2, 32)         # W = 2 c^12 (2+eps rho)^2 PW /(rho^12 (rho-6)^4)
    # sanity: evaluate W from the definitions at random rational points and compare with the formula
    random.seed(1)
    okw = True
    for _ in range(30):
        rho = F(random.randint(1, 4000), 100)
        eps = F(random.randint(1, 250), 1000)
        if rho == 6:
            continue
        c = 1 / eps
        # V and V_x from first principles: V(rho) = 8 c^4 (2+eps rho) NZ/(rho^4 (rho-6)^2); derivative by exact quotient rule
        Vf = lambda x: 8 * c ** 4 * (2 + eps * x) * peval(NZ_poly() if MUT is None else NZ, x, eps) / (x ** 4 * (x - 6) ** 2)
        h = F(1, 10 ** 12)
        dV = (Vf(rho + h) - Vf(rho - h)) / (2 * h)
        Vx = c ** 2 * (2 + eps * rho) / rho * dV
        Wdef = 2 * Vf(rho) ** 3 - Vx ** 2
        Wform = 2 * c ** 12 * (2 + eps * rho) ** 2 * peval(PW, rho, eps) / (rho ** 12 * (rho - 6) ** 4)
        okw &= abs(Wdef - Wform) < abs(Wform) * F(1, 10 ** 6) + F(1, 10 ** 30)
    check('W from the definition (central difference, exact rationals) matches 2c^12(2+eps rho)^2 P_W/(rho^12 (rho-6)^4)', okw)
    shift_at = 3 if MUT == 'barrier_thr' else 5
    PWs = pshift_rho(PW, shift_at)
    neg = {k: v for k, v in PWs.items() if v <= 0}
    check('P_W(%d+s, eps) has all coefficients > 0 (so W > 0 for rho >= %d, rho != 6, every eps >= 0)' % (shift_at, shift_at),
          not neg and len(PWs) > 0, '%d monomials, %d non-positive' % (len(PWs), len(neg)))
    print('   deg_s = %d, deg_eps = %d, #monomials = %d, min coeff = %s'
          % (max(i for i, _ in PWs), max(j for _, j in PWs), len(PWs), min(PWs.values())))
    # where would P_W be negative? (to show 5 is not arbitrary)
    negs = [F(k, 8) for k in range(1, 41) if peval(PW, F(k, 8), F(1, 4)) < 0]
    print('   (info) P_W(rho, 1/4) < 0 at %d of the 40 grid points rho = k/8 (k = 1..40), the largest being rho = %s; > 0 at the others'
          % (len(negs), max(negs) if negs else None))

    # W > 0 implies V > 0 where V is finite: V^3 > V_x^2/2 >= 0.  Cross-check with the sign of N_Z at 5 and 6.
    NZs5 = pshift_rho(NZ, 5)
    check('N_Z(5+s, eps) has all coefficients > 0 (so N_Z > 0 and V > 0 for rho >= 5 > rho_z, any eps >= 0)',
          all(v > 0 for v in NZs5.values()) and len(NZs5) > 0, '%d monomials, min %s' % (len(NZs5), min(NZs5.values())))
    check('N_Z(5, eps) > 0 and N_Z(6, eps) = 9 (2 + 6 eps) > 0 for eps in [0, 1/4] (V > 0 at the ends of [5,6))',
          all(peval(NZ, F(5), F(k, 40)) > 0 and peval(NZ, F(6), F(k, 40)) == 9 * (2 + 6 * F(k, 40)) for k in range(0, 11)))


# ---------------------------------------------------------------------------------------------
# Step 2: V-hat > 0 on (0, 2]: N_Z < 0 there, V < 0, V-hat = 2 g^2 - V > 0
# ---------------------------------------------------------------------------------------------
print('\n== Step 2: (0, 2] ==')
eps_max = F(1, 4) if MUT != 'box_eps' else F(3, 2)
box_eps = (F(0), eps_max)
ok2, leaves, mn = bernstein_positive(pscale(NZ, -1), ((F(0), F(2)), box_eps))
check('-N_Z > 0 on [0, 2] x [0, %s] (exact Bernstein; N_Z < 0 so V < 0 on (0, 2])' % eps_max, ok2,
      '%d leaf boxes, min Bernstein coeff %s' % (leaves, mn))
# by hand: N_Z' has negative discriminant in rho for every eps >= 0, so N_Z increases, and N_Z(2) = 2 eps - 2
dN = pdiff_rho(NZ)
disc_ok = all((F(3, 2)) ** 2 - 4 * peval({(2, 0): F(3, 8) * 1, (2, 1): F(3, 4)}, 1, F(k, 100)) * F(9, 2) < 0 for k in range(0, 101))
check('N_Z(2, eps) = 2 eps - 2 < 0 for eps < 1, and N_Z\' has negative discriminant (N_Z increasing) for eps >= 0 (spot-checked on a grid)',
      all(peval(NZ, F(2), F(k, 100)) == 2 * F(k, 100) - 2 for k in range(0, 26)) and disc_ok)

# ---------------------------------------------------------------------------------------------
# Step 3: V-hat > 0 on [2, 5]
# ---------------------------------------------------------------------------------------------
print('\n== Step 3: [2, 5] ==')
# 3a. identities
# N = X - (rho - 6) X' = sum a_n rho^n k_n, k_n = 1 + n(6/rho - 1)   (checked exactly for l = 2..40)
ok = True
for l in range(2, 41):
    c = (l + 2) * (l - 1)
    X = X_poly_l(l)
    Xd = [i * X[i] for i in range(1, len(X))]          # X'
    # N(rho) = X - (rho-6) X'
    Np = [F(0)] * (len(X) + 1)
    for i, v in enumerate(X):
        Np[i] += v
    for i, v in enumerate(Xd):
        Np[i + 1] -= v
        Np[i] += 6 * v
    # sum a_n rho^n (1-n) + 6 n a_n rho^(n-1)
    Ns = [F(0)] * (len(X) + 1)
    for n in range(1, l + 3):
        a = X[n]
        Ns[n] += a * (1 - n)
        Ns[n - 1] += 6 * n * a
    ok &= (Np == Ns)
check('N = X - (rho-6)X\' = sum a_n rho^n (1 - n + 6n/rho), exact coefficients, l = 2..40', ok)

# V-hat = g^2 - g' (g = f psi0_r/psi0, with psi0 = chi/(c r - 6)) equals 2 c^4 (2+eps rho) Psi/(rho^4 (rho-6)^2 X^2)
def vhat_def(l, rho_val):
    c = (l + 2) * (l - 1)
    cs = chi_coeffs(l)
    chi = sum(sp.Rational(v.numerator, v.denominator) * rr ** n for n, v in cs.items())
    psi = chi / (c * rr - 6)
    f = 1 + 2 / rr
    g = f * sp.diff(psi, rr) / psi
    vh = g ** 2 - f * sp.diff(g, rr)
    return vh, c


def psi_form(l):
    c = (l + 2) * (l - 1)
    X = X_poly_l(l)
    Xs = sum(sp.Rational(v.numerator, v.denominator) * r_ ** i for i, v in enumerate(X))
    Ns = sp.expand(Xs - (r_ - 6) * sp.diff(Xs, r_))
    eps = sp.Rational(1, c)
    NZl = NZs.subs(e_, eps)
    sgn = -1 if MUT == 'psi_sign' else 1
    Psi = r_ ** 2 * (2 + eps * r_) * Ns ** 2 - 4 * sgn * NZl * Xs ** 2
    return sp.expand(Psi), Xs, c, eps


_m, MUT = MUT, None
ok = True
for l in range(2, 7):
    vh, c = vhat_def(l, None)
    Psi, Xs, c, eps = psi_form(l)
    form = 2 * c ** 4 * (2 + eps * r_) * Psi / (r_ ** 4 * (r_ - 6) ** 2 * Xs ** 2)
    vhr = vh.subs(rr, r_ / c)
    for pt in [sp.Rational(1, 3), sp.Rational(5, 2), sp.Rational(11, 2), sp.Rational(7), sp.Rational(9)]:
        ok &= sp.simplify(vhr.subs(r_, pt) - form.subs(r_, pt)) == 0
MUT = _m
check('V-hat = g^2 - g\' (from psi0 = chi/(cr-6)) equals 2c^4(2+eps rho) Psi/(rho^4 (rho-6)^2 X^2) at 5 rational points, l = 2..6', ok)

# 3b. T1 / chi > 0 sanity (these are inputs, listed as hypotheses): N > 0 on (0, 6], X > 0
from sympy import Poly
ok = True
t0 = time.time()
for l in range(2, 31):
    X = X_poly_l(l)
    Xp = Poly(sum(sp.Rational(v.numerator, v.denominator) * r_ ** i for i, v in enumerate(X)), r_)
    Np = Poly(sp.expand(Xp.as_expr() - (r_ - 6) * sp.diff(Xp.as_expr(), r_)), r_)
    ok &= Np.count_roots(0, 6) == 0 and Np.eval(0) > 0 and Np.eval(6) > 0
    ok &= (Xp.count_roots(0, 10 ** 6) == 0 if False else True)
    ok &= Poly(Xp.as_expr() / r_, r_).count_roots(0, 10 ** 6) == 0 and Poly(Xp.as_expr() / r_, r_).eval(0) > 0
check('(input T1, chi > 0) exact Sturm counts: N has no root in [0, 6] and X/rho has none in [0, oo), l = 2..30', ok, '%.0fs' % (time.time() - t0))

# 3c. the polynomial claims
X5, N5 = X5_N5()
box25 = ((F(2), F(5)), (F(0), F(1, 4) if MUT != 'n5_box' else F(1)))
ok_n5, lv1, mn1 = bernstein_positive(N5, box25)
check('N_5 > 0 on [2,5] x [0,1/4] (exact Bernstein)', ok_n5, '%d leaves, min coeff %s' % (lv1, mn1))
Psi5 = padd(pmul(pmul(ppow(RHO, 2), TWOE), pmul(N5, N5)), pscale(pmul(NZ, pmul(X5, X5)), -4))
ok_p5, lv2, mn2 = bernstein_positive(Psi5, box25)
check('Psi_5 = rho^2(2+eps rho)N_5^2 - 4 N_Z X_5^2 > 0 on [2,5] x [0,1/4] (exact Bernstein)', ok_p5,
      '%d leaves, min coeff %s' % (lv2, mn2))
# planted controls for the Bernstein routine (a known-positive polynomial that needs subdivision, a known-negative one,
# and a polynomial that is positive but touches 0 on the boundary, which must not be certified)
Pp1 = padd(pmul(padd(RHO, pconst(F(-7, 2))), padd(RHO, pconst(F(-7, 2)))), pconst(F(1, 100)))
Pp2 = padd(pmul(padd(RHO, pconst(F(-7, 2))), padd(RHO, pconst(F(-7, 2)))), pconst(F(-1, 100)))
Pp3 = padd(pmul(padd(RHO, pconst(-2)), padd(RHO, pconst(-2))), pscale(EPS, 1))
r1 = bernstein_positive(Pp1, box25)
r2 = bernstein_positive(Pp2, box25)
r3 = bernstein_positive(Pp3, box25)
check('Bernstein planted controls: (rho-7/2)^2+1/100 certified (%d leaves), (rho-7/2)^2-1/100 rejected, (rho-2)^2+eps (zero at a corner) rejected'
      % r1[1], r1[0] and not r2[0] and not r3[0])
# the minimum Bernstein coefficient is a lower bound of the polynomial: compare with a grid minimum for Psi_5
gridmin = min(peval(Psi5, F(2) + F(3) * i / 30, F(1, 4) * j / 10) for i in range(31) for j in range(11))
check('min Bernstein coefficient of Psi_5 (%s) <= grid minimum of Psi_5 (%s) on a 31 x 11 grid' % (float(mn2), float(gridmin)), mn2 <= gridmin)
k1 = 9 if MUT != 'k1_bound' else 4
K1 = padd(pscale(TWOE, k1), pscale(NZ, -1))
ok_k1, lv3, mn3 = bernstein_positive(K1, box25)
check('%d (2+eps rho) - N_Z > 0 on [2,5] x [0,1/4] (this is A k_1 > B, i.e. 6A/rho > B, squared)' % k1, ok_k1,
      '%d leaves, min coeff %s' % (lv3, mn3))

# A k_1 > B: 36 (2+eps rho) - 4 N_Z = 4 (6 - rho) [(36+rho^2)/8 + eps rho (6+rho)/4]  (symbolic)
a3c = sp.Rational(1, 4) if MUT != 'a3_coef' else sp.Rational(1, 3)
lhs = 36 * (2 + e_ * r_) - 4 * NZs
rhs = 4 * (6 - r_) * ((36 + r_ ** 2) / 8 + e_ * r_ * (6 + r_) * a3c)
check('(A k_1)^2 - B^2 = 4(6-rho)[(36+rho^2)/8 + eps rho (6+rho)/4] > 0 for rho < 6, eps >= 0 (symbolic identity)',
      sp.expand(lhs - rhs) == 0)

# planted toy for the barrier lemma: V = a/y^2 + 1 with a = 2 has the solutions psi_k = e^y (1 - 1/y) + k e^-y (1 + 1/y)
ytoy = sp.symbols('ytoy', positive=True)
atoy = 2 if MUT != 'toy' else sp.Rational(3, 2)
Vtoy = atoy / ytoy ** 2 + 1
Wtoy = sp.factor(sp.simplify(2 * Vtoy ** 3 - sp.diff(Vtoy, ytoy) ** 2))
okw = sp.simplify(Wtoy - 2 * (ytoy ** 4 + 6 * ytoy ** 2 + 12) / ytoy ** 4) == 0
Wnum = sp.Poly(sp.numer(sp.together(Wtoy)), ytoy)
check('planted toy: V = %s/y^2 + 1 has W = 2(y^4+6y^2+12)/y^4 > 0 for all y > 0 (all numerator coefficients positive)' % atoy,
      okw and all(cf > 0 for cf in Wnum.all_coeffs() if cf != 0), 'W = %s' % Wtoy)
mp.mp.dps = 30
viol = 0
seen = {'g>0 up': 0, 'g<0 down': 0}
for k in [F(0), F(3, 10), F(1), F(3), F(10), F(100), F(-1, 20), F(-1, 2), F(-3)]:
    kk = mp.mpf(k.numerator) / k.denominator
    ts = [mp.mpf(i) / 200 + mp.mpf(1) / 10 ** 7 for i in range(1, 1500)]
    psi = lambda t: mp.e ** t * (1 - 1 / t) + kk * mp.e ** (-t) * (1 + 1 / t)
    dpsi = lambda t: mp.e ** t * (1 - 1 / t + 1 / t ** 2) - kk * mp.e ** (-t) * (1 + 1 / t + 1 / t ** 2)
    gs = [dpsi(t) / psi(t) for t in ts]
    hs = [mp.sqrt((atoy / t ** 2 + 1) / 2) for t in ts]
    for i in range(len(ts) - 1):
        if gs[i] * gs[i + 1] < 0 or abs(gs[i]) > 10 ** 6 or abs(gs[i + 1]) > 10 ** 6:
            continue
        if gs[i] > 0:
            a_, b_ = gs[i] - hs[i], gs[i + 1] - hs[i + 1]            # g - h
            if a_ * b_ < 0:
                if a_ < 0 < b_:
                    seen['g>0 up'] += 1
                else:
                    viol += 1
        else:
            a_, b_ = -gs[i] - hs[i], -gs[i + 1] - hs[i + 1]          # -g - h
            if a_ * b_ < 0:
                if a_ > 0 > b_:
                    seen['g<0 down'] += 1
                else:
                    viol += 1
check('planted toy: for 9 solutions psi_k, every crossing of g - h (g > 0) is upward and of -g - h (g < 0) downward, and both occur',
      viol == 0 and seen['g>0 up'] > 0 and seen['g<0 down'] > 0, 'crossings %s, violations %d' % (seen, viol))

# 3d. control for the tail drop: AN - BX >= A N_5 - B X_5 on N_Z >= 0 (floating point, mpmath), several l
import mpmath as mp
mp.mp.dps = 40
ok = True
worst = None
for l in [2, 3, 4, 5, 6, 8, 10, 20, 30, 50, 100]:
    c = (l + 2) * (l - 1)
    eps = mp.mpf(1) / c
    cs = chi_coeffs(l)
    for rho in [mp.mpf(2) + mp.mpf(3) * k / 60 for k in range(61)]:
        nz = (1 + 2 * eps) * rho ** 3 / 8 - 3 * rho ** 2 / 4 + 9 * rho / 2 - 9
        if nz < 0:
            continue
        A = rho * mp.sqrt(2 + eps * rho)
        B = 2 * mp.sqrt(nz)
        Xl = [mp.mpf(v.numerator) / v.denominator * mp.mpf(c) ** (1 - n) for n, v in cs.items()]
        ns = list(cs.keys())
        full = sum(Xl[i] * rho ** n * (A * (1 + n * (6 / rho - 1)) - B) for i, n in enumerate(ns))
        part = sum(Xl[i] * rho ** n * (A * (1 + n * (6 / rho - 1)) - B) for i, n in enumerate(ns) if n <= 5)
        ok &= (full >= part - mp.mpf(10) ** -30) and (part > 0)
        m = full - part
        worst = m if worst is None else min(worst, m)
check('control: AN - BX >= A N_5 - B X_5 > 0 at 61 points of [2,5] (where N_Z >= 0), l in {2..6,8,10,20,30,50,100}', ok,
      'smallest tail contribution %s' % mp.nstr(worst, 5))

# ---------------------------------------------------------------------------------------------
# Step 4: V-hat(r_s) = c^3 (c+4)/216 = c^4 (1 + 4 eps)/216
# ---------------------------------------------------------------------------------------------
print('\n== Step 4: V-hat at r_s ==')
# X(6 + t) = 1 + p t + 0 t^2 + q t^3 + w t^4 (X normalised to X(6) = 1; V-hat does not change under X -> kX).
# L1: X'(6)/X(6) = chi'(r_s)/(c chi(r_s)) = -1/(c r_s (r_s+2)) = -c/(12 (c+3)), X''(6) = 0.
t_, q_, w_, ee = sp.symbols('t q w ee')
p_ = -(1 / ee) / (12 * (1 / ee + 3))          # c = 1/ee
if MUT == 'x1_ratio':
    p_ = p_ * sp.Rational(11, 10)
Xt = 1 + p_ * t_ + q_ * t_ ** 3 + w_ * t_ ** 4
rho_t = 6 + t_
Nt = sp.expand(Xt - t_ * sp.diff(Xt, t_))
NZt = (1 + 2 * ee) * rho_t ** 3 / 8 - sp.Rational(3, 4) * rho_t ** 2 + sp.Rational(9, 2) * rho_t - 9
Psit = rho_t ** 2 * (2 + ee * rho_t) * Nt ** 2 - 4 * NZt * Xt ** 2
Pt = sp.Poly(sp.together(sp.expand(Psit)).as_numer_denom()[0], t_)
den_t = sp.together(sp.expand(Psit)).as_numer_denom()[1]
co = [sp.factor(Pt.coeff_monomial(t_ ** k) / den_t) for k in range(3)]
lim = sp.simplify(2 * (2 + ee * 6) * co[2] / (6 ** 4))        # V-hat / c^4 at rho = 6 (X(6) = 1)
check('Psi = O(t^2) at rho = 6 (t^0, t^1 coefficients vanish identically in eps, q, w), and the t^2 coefficient has no q, w',
      co[0] == 0 and co[1] == 0 and not co[2].has(q_) and not co[2].has(w_), 'coefficients: %s' % co)
check('V-hat(r_s)/c^4 = 2(2+6 eps) [t^2 coeff of Psi]/6^4 = (1+4 eps)/216, symbolic in eps, for any q, w',
      sp.simplify(lim - (1 + 4 * ee) / 216) == 0, 'value = %s' % lim)
ok = True
for l in range(2, 13):
    c = (l + 2) * (l - 1)
    X = X_poly_l(l)
    Xs = sum(sp.Rational(v.numerator, v.denominator) * r_ ** i for i, v in enumerate(X))
    ok &= sp.simplify(Xs.diff(r_).subs(r_, 6) / Xs.subs(r_, 6) + sp.Rational(c, 12 * (c + 3))) == 0
    ok &= sp.simplify(Xs.diff(r_, 2).subs(r_, 6)) == 0
check('L1 values X\'(6)/X(6) = -c/(12(c+3)) and X\'\'(6) = 0 hold for my X, l = 2..12 (input L1, from Lemma A closed form)', ok)
ok = True
_m, MUT = MUT, None
for l in range(2, 31):
    Psi, Xs, c, eps = psi_form(l)
    qq, rem = sp.div(Poly(Psi, r_), Poly((r_ - 6) ** 2, r_))
    val = 2 * (2 + eps * 6) * qq.eval(6) / (6 ** 4 * Xs.subs(r_, 6) ** 2)
    ok &= rem.is_zero and sp.simplify(val * c ** 4 - sp.Rational(c ** 3 * (c + 4), 216)) == 0
MUT = _m
check('V-hat(r_s) = c^3(c+4)/216 from my X directly (exact value of Psi/(rho-6)^2 at 6), l = 2..30', ok)
check('c^3(c+4)/216 > 0 for c >= 4', all(F(c ** 3 * (c + 4), 216) > 0 for c in [4, 10, 18, 28]))

# Laurent expansion of V at r_s in y = x - x_s (the note's parenthetical remark): V = 2/y^2 + 0/y + b0 + ..., V-hat(r_s) = 3 b0
_m, MUT = MUT, None
ok = True
for cc in (4, 10, 18, 28):
    rs_ = sp.Rational(6, cc)
    eps_ = sp.Rational(1, cc)
    dd, yy = sp.symbols('dd yy')
    ys = sp.series((rs_ + dd) - 2 * sp.log(1 + (rs_ + dd) / 2) - (rs_ - 2 * sp.log(1 + rs_ / 2)), dd, 0, 5).removeO()
    aa = sp.symbols('a1:5')
    dser = sum(aa[i] * yy ** (i + 1) for i in range(4))
    eq = sp.expand(sp.series(ys.subs(dd, dser), yy, 0, 5).removeO() - yy)
    sol = {}
    for k in range(1, 5):
        sol[aa[k - 1]] = sp.solve(eq.coeff(yy, k).subs(sol), aa[k - 1])[0]
    rho_y = cc * (rs_ + dser.subs(sol))
    NZy = (1 + 2 * eps_) * rho_y ** 3 / 8 - sp.Rational(3, 4) * rho_y ** 2 + sp.Rational(9, 2) * rho_y - 9
    Vy = 8 * cc ** 4 * (2 + eps_ * rho_y) * NZy / (rho_y ** 4 * (rho_y - 6) ** 2)
    ser = sp.series(Vy, yy, 0, 1).removeO()
    ok &= (sp.simplify(ser.coeff(yy, -2) - 2) == 0 and sp.simplify(ser.coeff(yy, -1)) == 0
           and sp.simplify(3 * ser.coeff(yy, 0) - sp.Rational(cc ** 3 * (cc + 4), 216)) == 0)
MUT = _m
check('V = 2/y^2 + 0/y + b0 + ... in y = x - x_s with 3 b0 = c^3(c+4)/216, for c = 4, 10, 18, 28 (exact series)', ok)

# ---------------------------------------------------------------------------------------------
# Step 5: sign count.  sympy root isolation (exact) of the positive roots of Psi/(rho-6)^2, l = 2..100
# ---------------------------------------------------------------------------------------------
print('\n== Step 5: final sign count (exact, from the definitions) ==')
t0 = time.time()
LMAX = 100
okc = True
rows = []
zero_order = set()
for l in range(2, LMAX + 1):
    Psi, Xs, c, eps = psi_form(l)
    if MUT == 'sturm_nz':
        eps2 = sp.Rational(1, c) * 3        # wrong eps in N_Z
        Psi = sp.expand(r_ ** 2 * (2 + eps * r_) * sp.expand(Xs - (r_ - 6) * sp.diff(Xs, r_)) ** 2
                        - 4 * NZs.subs(e_, eps2) * Xs ** 2)
    Pp = Poly(Psi, r_)
    qq, rr_ = sp.div(Pp, Poly((r_ - 6) ** 2, r_))
    (kz,), qq = qq.terms_gcd()                  # strip rho^kz (Psi has a zero of order kz at rho = 0)
    zero_order.add(kz)
    if not rr_.is_zero:
        okc = False
        rows.append((l, 'Psi not divisible by (rho-6)^2'))
        continue
    sf = sp.gcd(qq, qq.diff(r_)).degree() == 0                # squarefree: all roots simple
    Np = Poly(sp.expand(Xs - (r_ - 6) * sp.diff(Xs, r_)), r_)
    nint = Np.intervals(inf=6, sup=10 ** 9)                    # isolating intervals of the roots of N beyond 6
    qint = qq.intervals(inf=0, sup=10 ** 9)                    # isolating intervals of the positive roots of Psi/(rho-6)^2
    # exactly one root of N beyond 6; exactly two positive roots of qq, both beyond 6, the first below rho_*, the second above
    pos_ok = (len(nint) == 1 and len(qint) == 2 and qint[0][0][0] >= 6 and qint[0][0][1] <= nint[0][0][0]
              and qint[1][0][0] >= nint[0][0][1])
    ok_l = (len(nint) == 1 and len(qint) == 2 and sf and qq.eval(6) > 0 and pos_ok)
    okc &= ok_l
    rows.append((l, ok_l))
check('l = 2..%d: Psi/(rho-6)^2 > 0 at 6, squarefree, no root in (0, 6], exactly two positive roots, one below rho_* and one above' % LMAX,
      okc, 'order of the zero of Psi at rho = 0 (stripped): %s; %.0fs' % (sorted(zero_order), time.time() - t0))

# ---------------------------------------------------------------------------------------------
# Step 6: Theorem 4L.  rho_low = root of Psi_inf in (6, rho_*), and |c r_low - rho_low| <= K/c for l >= 562
#   Psi_inf = 2 rho^2 N_inf^2 - 4 N_Z0 X_inf^2  (eps = 0 in Psi = rho^2 (2+eps rho) N^2 - 4 N_Z X^2)
#   sign V-hat = sign Psi for rho > 6, so zeros of V-hat in (r_s, r_*) are zeros of Psi there (Theorem 4: only one).
# ---------------------------------------------------------------------------------------------
print('\n== Step 6: Theorem 4L ==')
from mpmath import iv
iv.dps = 80
mp.mp.dps = 60
MM = 70                      # series cut: terms beyond MM are enclosed by a ratio test
LMIN = 562 if MUT != 'low_lmin' else 50
EPS0 = F(1, (LMIN + 2) * (LMIN - 1))
WLO, WHI = F(613, 100), F(621, 100)
if MUT == 'low_window':
    WLO = F(6, 1) + F(1, 100)
CLAIMED_K = F(12241) if MUT != 'low_K' else F(1, 10)


def nf(x, k=6):
    x = x.mid if hasattr(x, 'mid') else x
    return '%.*g' % (k, float(x))


def fdec(q, digits):
    q = F(q)
    return ('%d.' % (q.numerator // q.denominator)) + str(int((q - (q.numerator // q.denominator)) * 10 ** digits)).zfill(digits)


def ivF(q):
    q = F(q)
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def alpha_n(n):
    return F((n - 2) * (n - 4), 2 ** n * factorial(n - 1) ** 2)


def e1_n(n):                       # sum_{a=0}^{n-3} (a-1)(a+2)
    return sum((a - 1) * (a + 2) for a in range(0, n - 2))


def alpha1_n(n):                   # first-order coefficient of a_n in eps: alpha'_n - alpha_n e1(n)
    return F(3 * (n - 2) * (n - 3), 2 ** n * factorial(n - 1) ** 2) - alpha_n(n) * e1_n(n)


if MUT == 'low_slope':
    _a1 = alpha1_n
    alpha1_n = lambda n: -_a1(n)

# closed form e1(n) = (n-2)(n^2-4n-3)/3 and a_n(eps) = alpha_n + eps alpha1_n + O(eps^2), checked exactly
ok = all(e1_n(n) == F((n - 2) * (n * n - 4 * n - 3), 3) for n in range(3, 60))
for n in (3, 4, 5, 6, 10, 20):
    an = a_n_poly(n)
    ok &= peval(an, 0, 0) == alpha_n(n)
    ok &= sum(v for (i, j), v in an.items() if j == 1) == F(3 * (n - 2) * (n - 3), 2 ** n * factorial(n - 1) ** 2) - alpha_n(n) * e1_n(n)
ok &= all(abs(peval(a_n_poly(n), 0, F(1, 10 ** 6)) - alpha_n(n) - alpha1_n(n) / 10 ** 6) <= abs(alpha_n(n) + 1) * F(1, 10 ** 12) * 10 ** 3 for n in (5, 6, 7))
check('4L: alpha_n = a_n(0), alpha1_n = d a_n/d eps (0), e1(n) closed form (exact)', ok)

# ---- series of X_inf about the centre m, as interval polynomials in s = rho - m ----
m = F(617, 100)
mi = ivF(m)


def ipadd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def ipmul(a, b):
    r = [iv.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def ipsc(a, c):
    return [x * c for x in a]


def ipder(a):
    return [i * a[i] for i in range(1, len(a))]


def ipev(a, s):
    r = iv.mpf(0)
    for cc in reversed(a):
        r = r * s + cc
    return r


def taylor_series(coef):
    """sum_{n=1}^{MM} coef(n) rho^n re-expanded in s = rho - m (interval coefficients)."""
    out = []
    cs = [ivF(coef(n)) for n in range(1, MM + 1)]
    for k in range(0, MM + 1):
        s = iv.mpf(0)
        for n in range(max(k, 1), MM + 1):
            s += cs[n - 1] * comb(n, k) * mi ** (n - k)
        out.append(s)
    return out


XS = taylor_series(alpha_n)
RHO_S = [mi, iv.mpf(1)]
T_S = [mi - 6, iv.mpf(1)]
NS = ipadd(XS, ipsc(ipmul(T_S, ipder(XS)), -1))                  # N = X - (rho-6) X'
NZ0S = ipadd(ipadd(ipsc(ipmul(RHO_S, ipmul(RHO_S, RHO_S)), iv.mpf(1) / 8), ipsc(ipmul(RHO_S, RHO_S), -iv.mpf(3) / 4)),
             ipadd(ipsc(RHO_S, iv.mpf(9) / 2), [iv.mpf(-9) if MUT != 'low_bracket' else iv.mpf('-8.999')]))
PSI = ipadd(ipsc(ipmul(ipmul(RHO_S, RHO_S), ipmul(NS, NS)), 2), ipsc(ipmul(NZ0S, ipmul(XS, XS)), -4))
PSI1 = ipder(PSI)


def tail_bound(rho_hi):
    """enclosure of every omitted term of X_inf, X_inf', X_inf'' (n > MM): a ratio test gives <= 2 x first omitted term."""
    n0 = MM + 1
    # ratio of consecutive terms |alpha_{n+1}| rho / |alpha_n| <= rho (n-1)(n-3)/((n-2)(n-4) 2 n^2) < 1/2 for n >= MM
    assert all(F(rho_hi) * (n - 1) * (n - 3) / ((n - 2) * (n - 4) * 2 * n * n) < F(1, 2) for n in (MM, 10 * MM, 1000 * MM))
    return 2 * abs(alpha_n(n0)) * F(rho_hi) ** n0 * n0 * n0


TAIL = tail_bound(WHI)
check('4L: omitted series terms (n > %d) are < 1e-90 (X, X\', X\'\' on the window, ratio test)' % MM, TAIL < F(1, 10 ** 90),
      '%.2e' % float(TAIL))

# ---- certified bracket for rho_low (width 1e-30), via sign change of Psi_inf, and unique root on the window ----
lo_r, hi_r = F(61688093673321425252744067, 10 ** 25), F(61688093673321425252744067 + 1, 10 ** 25)
sl = ipev(PSI, ivF(lo_r) - mi)
sh = ipev(PSI, ivF(hi_r) - mi)
bracket_ok = (sl.a > 0 and sh.b < 0)
print('   Psi_inf at the bracket ends: %s , %s' % (nf(sl.mid, 5), nf(sh.mid, 5)))
check('4L: Psi_inf changes sign on [%s, %s] (width 1e-25) : exact interval evaluation, tail <= 1e-90' % (fdec(lo_r, 25), fdec(hi_r, 25)),
      bracket_ok)

# refine the bracket to width 1e-30 by bisection in rationals
a_, b_ = lo_r, hi_r
if bracket_ok:
    for _ in range(25):
        mid = (a_ + b_) / 2
        v = ipev(PSI, ivF(mid) - mi)
        if v.a > 0:
            a_ = mid
        elif v.b < 0:
            b_ = mid
        else:
            break
    rho_low = (a_ + b_) / 2
    print('   rho_low in [%s, %s], width %.1e' % (fdec(a_, 32), fdec(b_, 32), float(b_ - a_)))
    check('4L: rho_low = 6.168809367332... (quoted 6.168809367332)', abs(float(rho_low) - 6.168809367332) < 1e-11)
else:
    rho_low = F(6168809367332, 10 ** 12)

# ---- slope of Psi_inf on the window: Psi_inf' <= -mu (interval Horner in s on 32 pieces) ----
NP = 32
pieces = [(WLO + (WHI - WLO) * F(i, NP), WLO + (WHI - WLO) * F(i + 1, NP)) for i in range(NP)]
slope_sup = None
for a_p, b_p in pieces:
    s_iv = iv.mpf([ivF(a_p - m).a, ivF(b_p - m).b])
    d = ipev(PSI1, s_iv)
    slope_sup = d.b if slope_sup is None else max(slope_sup, d.b)
slope_sup = slope_sup + iv.mpf(1) / 10 ** 80    # pad for the omitted tail
mu = -slope_sup
check('4L: Psi_inf\' < 0 on the whole window [%s, %s]; mu = -sup Psi_inf\' >= %s' % (float(WLO), float(WHI), nf(mu.a, 6)),
      mu.a > 0)

# ---- first-order coefficient Psi^1 and an enclosure of (Psi_l - Psi_inf)/eps for every eps <= eps0, l >= 562 ----
def b_remainder(n):
    """|omega_n| bound: a_n = alpha_n + eps alpha1_n + eps^2 omega_n for 3 <= n <= l+2, eps <= EPS0.
    a_n = pref [(n-4) + 3(n-3) eps] P_n, P_n = 1 - e1 eps + eps^2 R, |R| <= (1/2)(e1+4)^2 (1+2 eps)."""
    pref = F(n - 2, 2 ** n * factorial(n - 1) ** 2)
    Rmax = F((e1_n(n) + 4) ** 2, 2) * (1 + 2 * EPS0)
    return pref * (3 * (n - 3) * abs(e1_n(n)) + abs(n - 4) * Rmax + 3 * (n - 3) * EPS0 * Rmax)


# exact check of the remainder bound against the true a_n for small l (sanity)
ok = True
for n in range(3, 40):
    for eps in (F(1, 10 ** 6), F(1, 316404)):
        om = (peval(a_n_poly(n), 0, eps) - alpha_n(n) - eps * alpha1_n(n)) / eps ** 2
        ok &= abs(om) <= b_remainder(n)
check('4L: |omega_n| <= bound for n = 3..39 at eps = 1e-6, 1/316404 (exact; the bound is proved above for every n <= l+2)', ok)

# the remainder bounds in X and N: rX = sum |omega_n| rho^n, rN = sum |omega_n| n rho^n  (|k_n| <= n on [6, 7])
rX = sum(b_remainder(n) * WHI ** n for n in range(3, MM + 1))
rN = sum(b_remainder(n) * n * WHI ** n for n in range(3, MM + 1))
# n > MM (n <= l+2): |a_n - alpha_n - eps alpha1_n| <= eps (b_n + |alpha1_n|) with b_n = crude; absorbed as tail below
def b_crude(n):          # |a_n - alpha_n| <= eps b_crude(n)  for 3 <= n <= l+2 (Weierstrass), eps <= EPS0
    S = F((n - 2) * (n * n - 4 * n - 3), 3) + 2
    return F(n - 2, 2 ** n * factorial(n - 1) ** 2) * (abs(n - 4) * max(2, S * (1 + 2 * EPS0)) + 3 * (n - 3) * (1 + 2 * EPS0))


assert all(b_crude(n + 1) * WHI / b_crude(n) < F(1, 2) for n in range(MM, 3000))     # ratio test (and n^5 growth beyond)
TAILB = 2 * b_crude(MM + 1) * WHI ** (MM + 1) * (MM + 1) ** 2 + TAIL     # n > MM terms of the difference, incl. k_n and alpha1
check('4L: the n > %d terms of X_l - X_inf, N_l - N_inf (n <= l+2) and of alpha_n (n >= l+3) total < 1e-80' % MM, TAILB < F(1, 10 ** 80),
      '%.2e' % float(TAILB))
tail_eps2 = TAILB / EPS0 ** 2
rX += tail_eps2
rN += tail_eps2
print('   remainder bounds on the window: rX = %.3e, rN = %.3e (|X_l - X_inf - eps X1| <= eps^2 rX, same for N)' % (float(rX), float(rN)))

# enclosure on pieces
etas = []
Psi1_vals = []
Nl_min = None
for a_p, b_p in pieces:
    rho = iv.mpf([ivF(a_p).a, ivF(b_p).b])
    Xi = sum(ivF(alpha_n(n)) * rho ** n for n in range(1, MM + 1)) + iv.mpf([-1, 1]) * ivF(TAIL)
    X1i = sum(ivF(alpha_n(n)) * n * rho ** (n - 1) for n in range(1, MM + 1)) + iv.mpf([-1, 1]) * ivF(TAIL)
    Ni = Xi - (rho - 6) * X1i
    kn = lambda n: 1 + n * (6 / rho - 1)
    XA = sum(ivF(alpha1_n(n)) * rho ** n for n in range(3, MM + 1))
    NA = sum(ivF(alpha1_n(n)) * rho ** n * kn(n) for n in range(3, MM + 1))
    ep = iv.mpf([0, ivF(EPS0).b])
    nhat = NA + iv.mpf([-1, 1]) * ep * ivF(rN)
    xhat = XA + iv.mpf([-1, 1]) * ep * ivF(rX)
    NZ0v = rho ** 3 / 8 - 3 * rho ** 2 / 4 + 9 * rho / 2 - 9
    Q = (rho ** 3 * Ni ** 2 + 2 * (2 + ep * rho) * rho ** 2 * Ni * nhat + ep * rho ** 2 * (2 + ep * rho) * nhat ** 2
         - 4 * NZ0v * (2 * Xi * xhat + ep * xhat ** 2) - rho ** 3 * (Xi + ep * xhat) ** 2)
    etas.append(max(abs(Q.a), abs(Q.b)))
    Psi1_vals.append(Q)
    Nl = Ni + ep * nhat
    Nl_min = Nl.a if Nl_min is None else min(Nl_min, Nl.a)
eta = max(etas)
K = iv.mpf(eta) / mu
print('   eta = sup |Psi_l - Psi_inf|/eps <= %s ;  K = eta/mu <= %s' % (nf(eta, 6), nf(K.b, 6)))
check('4L: N_l > 0 on the window for l >= %d (so the window lies below r_*, by T2 uniqueness): min N_l >= %s' % (LMIN, nf(Nl_min, 5)),
      Nl_min > 0)
delta = min(rho_low - WLO, WHI - rho_low)
check('4L: K/c(562) < distance from rho_low to the window ends (%.4f), so Psi_l has a root in the window for every l >= %d'
      % (float(delta), LMIN), K.b * ivF(EPS0).b < ivF(delta).a, 'K*eps0 = %s' % nf(K.b * ivF(EPS0).b, 5))
check('4L: this K <= the claimed constant %s (so |c r_low - rho_low| <= %s/c is implied)' % (CLAIMED_K, CLAIMED_K),
      K.b <= ivF(CLAIMED_K).a, 'K = %s' % nf(K.b, 6))

# ---- numerical controls: exact roots of Psi_l at large l, first-order coefficient ----
def rho_low_exact(l, dps=70):
    mp.mp.dps = dps
    c = (l + 2) * (l - 1)
    eps = mp.mpf(1) / c
    top = min(l + 2, 140)
    an = []
    for n in range(1, top + 1):
        if n == 1:
            an.append(mp.mpf(3) / 2)
        elif n == 2:
            an.append(mp.mpf(0))
        else:
            pr = mp.mpf(1)
            for a in range(0, n - 2):
                pr *= (1 - (a - 1) * (a + 2) * eps)
            an.append(mp.mpf(n - 2) * ((n - 4) + 3 * (n - 3) * eps) / (mp.mpf(2) ** n * mp.factorial(n - 1) ** 2) * pr)

    def Psi_l(r):
        X = sum(an[n - 1] * r ** n for n in range(1, top + 1))
        X1 = sum(n * an[n - 1] * r ** (n - 1) for n in range(1, top + 1))
        N = X - (r - 6) * X1
        NZ = (1 + 2 * eps) * r ** 3 / 8 - 3 * r ** 2 / 4 + 9 * r / 2 - 9
        return (r ** 2 * (2 + eps * r) * N ** 2 - 4 * NZ * X ** 2) / (r - 6) ** 2
    return mp.findroot(Psi_l, (mp.mpf('6.1'), mp.mpf('6.3')), solver='illinois', tol=mp.mpf(10) ** (-(dps - 8)), maxsteps=200)


rl = {}
for l in (562, 1000, 10 ** 4, 10 ** 5, 10 ** 6):
    c = (l + 2) * (l - 1)
    r = rho_low_exact(l)
    rl[l] = (r - ivF(rho_low).mid) * c
print('   (c r_low(l) - rho_low) c  at l = 562, 1e3, 1e4, 1e5, 1e6:', [nf(v, 7) for v in rl.values()])
ok_num = all(abs(v) <= float(CLAIMED_K) for v in rl.values())
check('4L control: |c r_low - rho_low| c <= claimed %s at the exact roots l = 562..1e6' % CLAIMED_K, ok_num)
# first order coefficient from Psi^1 / Psi': (c r_low - rho_low) c -> -Psi^1(rho_low)/Psi'(rho_low)
s0 = ivF(rho_low) - mi
Psi_d0 = ipev(PSI1, s0)
rho_iv = ivF(rho_low)
Xi = sum(ivF(alpha_n(n)) * rho_iv ** n for n in range(1, MM + 1))
X1i = sum(ivF(alpha_n(n)) * n * rho_iv ** (n - 1) for n in range(1, MM + 1))
Ni = Xi - (rho_iv - 6) * X1i
XA = sum(ivF(alpha1_n(n)) * rho_iv ** n for n in range(3, MM + 1))
NA = sum(ivF(alpha1_n(n)) * rho_iv ** n * (1 + n * (6 / rho_iv - 1)) for n in range(3, MM + 1))
Psi1_at = (rho_iv ** 3 * Ni ** 2 + 4 * rho_iv ** 2 * Ni * NA - 4 * (rho_iv ** 3 / 8 - 3 * rho_iv ** 2 / 4 + 9 * rho_iv / 2 - 9) * 2 * Xi * XA
           - rho_iv ** 3 * Xi ** 2)
coef = -Psi1_at / Psi_d0
print("   -Psi^1(rho_low)/Psi'(rho_low) = %s   (quoted numerical evidence 0.173559)" % nf(coef.mid, 8))
check('4L control: first-order coefficient -Psi^1/Psi\' equals the exact-root limit (c r_low - rho_low) c at l = 1e6 to 5 digits',
      abs(coef.mid - rl[10 ** 6]) < mp.mpf('1e-4'), '%s vs %s' % (nf(coef.mid, 8), nf(rl[10 ** 6], 8)))


# ---------------------------------------------------------------------------------------------
# Step 7: exact counts with my own code (Fractions + Descartes), l = 2..100, and the c r_low table
# ---------------------------------------------------------------------------------------------
print('\n== Step 7: Descartes counts and c r_low (own code, no sympy), l = 2..100 ==')


def conv(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def shift(p, a):
    """coefficients of p(a + t) (Ruffini-Horner)."""
    p = list(p)
    n = len(p)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            p[j] += a * p[j + 1]
    return p


def sign_changes(cs):
    sg = [1 if x > 0 else -1 for x in cs if x != 0]
    return sum(1 for i in range(len(sg) - 1) if sg[i] != sg[i + 1])


def horner(p, x):
    r = F(0)
    for cf in reversed(p):
        r = r * x + cf
    return r


def psi_frac(l):
    c = (l + 2) * (l - 1)
    eps = F(1, c)
    X = X_poly_l(l)
    if MUT == 'desc_x':
        X[min(5, l + 2)] *= F(11, 10)
    Xd = [i * X[i] for i in range(1, len(X))]
    N = [F(0)] * (len(X) + 1)
    for i, v in enumerate(X):
        N[i] += v
    for i, v in enumerate(Xd):
        N[i + 1] -= v
        N[i] += 6 * v
    while N and N[-1] == 0:
        N.pop()
    NZl = [F(-9), F(9, 2), F(-3, 4), (1 + 2 * eps) / 8]
    A = conv(conv([F(0), F(0), F(2), eps], N), N)                  # rho^2 (2 + eps rho) N^2
    B = conv(NZl, conv(X, X))
    n = max(len(A), len(B))
    Psi = [(A[i] if i < len(A) else 0) - 4 * (B[i] if i < len(B) else 0) for i in range(n)]
    return Psi, N, X


def div_by_t(p):
    """p / (rho - 6): exact synthetic division; returns (quotient, remainder)."""
    n = len(p) - 1
    q = [F(0)] * n
    carry = F(0)
    for i in range(n, 0, -1):
        carry = p[i] + 6 * carry
        q[i - 1] = carry
    return q, p[0] + 6 * carry


t0 = time.time()
ok_all = True
bad_l = []
for l in range(2, 101):
    Psi, N, X = psi_frac(l)
    q1, r1 = div_by_t(Psi)
    q2, r2 = div_by_t(q1)
    if r1 != 0 or r2 != 0:
        ok_all = False
        bad_l.append((l, 'not divisible'))
        continue
    kz = next(i for i, v in enumerate(q2) if v != 0)
    q = q2[kz:]
    d = len(q) - 1
    # (0, 6): u(z) = sum q_k 6^k z^(d-k); p(y) = u(1 + y); no sign change => no root in (0, 6)
    u = [q[d - j] * F(6) ** (d - j) for j in range(d + 1)]
    sc_low = sign_changes(shift(u, F(1)))
    q6 = horner(q, F(6))
    sc_high = sign_changes(shift(q, F(6)))
    # bracket of the root of N beyond 6
    lo_n, hi_n = F(6), F(12)
    while horner(N, hi_n) >= 0:
        hi_n *= 2
    for _ in range(40):
        mid = (lo_n + hi_n) / 2
        if horner(N, mid) > 0:
            lo_n = mid
        else:
            hi_n = mid
    qa, qb = horner(q, lo_n), horner(q, hi_n)
    good = (sc_low == 0 and q6 > 0 and sc_high == 2 and qa < 0 and qb < 0 and q[-1] > 0)
    if not good:
        ok_all = False
        bad_l.append((l, sc_low, q6 > 0, sc_high, qa < 0, qb < 0))
check('l = 2..100 (Fractions + Descartes, no sympy): Psi/(rho-6)^2 divides exactly; 0 sign changes on (0,6); value > 0 at 6; '
      '2 sign changes on (6, oo); negative at both ends of a 2^-40 bracket of rho_*; so exactly two roots, one below rho_* and one above',
      ok_all, 'bad: %s; %.0fs' % (bad_l[:3], time.time() - t0))

# c r_low by exact-coefficient root solve at dps 40, table of the note, monotonicity
table = {2: 6.1799768697, 3: 6.1792215121, 4: 6.1760793602, 5: 6.1739796646, 10: 6.1703425581, 20: 6.1692195630,
         50: 6.1688773473, 100: 6.1688265461}
vals = {}
for l in range(2, 101):
    vals[l] = rho_low_exact(l, dps=40)
mp.mp.dps = 40
okt = all(abs(vals[l] - mp.mpf(v)) < mp.mpf('6e-10') for l, v in table.items())
check('c r_low (own root solve) matches the note\'s table at l = 2, 3, 4, 5, 10, 20, 50, 100 to 10 digits', okt,
      ', '.join('%d: %s' % (l, nf(vals[l], 11)) for l in (2, 3, 4, 5, 10, 100)))
rho_lo_mid = ivF(rho_low)
dec = all(vals[l + 1] < vals[l] for l in range(2, 100)) and all(vals[l] > rho_lo_mid.mid for l in vals)
check('c r_low decreases strictly for l = 2..100 and stays above rho_low (floating point at 40 digits, not a certificate)', dec)
l2r = {l: vals[l] * l * l / ((l + 2) * (l - 1)) for l in vals}
argmin = min(l2r, key=lambda l: l2r[l])
check('l^2 r_low is smallest at l = %d and increases after it for l = 4..100 (note: smallest at l = 4)' % argmin,
      argmin == 4 and all(l2r[l + 1] > l2r[l] for l in range(4, 100)))

# the shell {V-hat < 0} = (r_low, r_neg) in the limit l -> oo (for the wording of Paper I)
mp.mp.dps = 40


def psi_inf_f(r):
    r = mp.mpf(r)
    Xv = sum(mp.mpf(alpha_n(n).numerator) / alpha_n(n).denominator * r ** n for n in range(1, 140))
    X1v = sum(n * mp.mpf(alpha_n(n).numerator) / alpha_n(n).denominator * r ** (n - 1) for n in range(1, 140))
    Nv = Xv - (r - 6) * X1v
    return 2 * r ** 2 * Nv ** 2 - 4 * (r ** 3 / 8 - 3 * r ** 2 / 4 + 9 * r / 2 - 9) * Xv ** 2


rneg = mp.findroot(psi_inf_f, (mp.mpf('9.5'), mp.mpf('9.8')), solver='illinois', tol=mp.mpf(10) ** -30)
rlow = mp.findroot(psi_inf_f, (mp.mpf('6.1'), mp.mpf('6.3')), solver='illinois', tol=mp.mpf(10) ** -30)
check('rho_neg = root of Psi_inf beyond rho_* equals the quoted 9.635989442586144 (RESULTS.md 4.4) to 1e-12',
      abs(rneg - mp.mpf('9.635989442586144')) < mp.mpf('1e-12'), nf(rneg, 16))
print('   limit shell {V-hat < 0} = (r_low, r_neg) in units of r_s: r_low/r_s = %s, r_neg/r_s = %s, width/r_s = %s, r_neg/r_low = %s'
      % (nf(rlow / 6, 7), nf(rneg / 6, 7), nf((rneg - rlow) / 6, 6), nf(rneg / rlow, 6)))
c2 = 4
print('   l = 2: r_s = %s, r_low = %s' % (nf(mp.mpf(6) / c2, 5), nf(vals[2] / c2, 6)))

# ---------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------
print('\n== summary ==')
if FAILS:
    print('FAILED checks (%d):' % len(FAILS))
    for f in FAILS:
        print('  -', f)
    sys.exit(1)
print('all checks passed')
sys.exit(0)
