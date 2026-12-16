"""
#105: the lower edge r_low of {V^ < 0} as l -> oo.  rho_low = lim c r_low is the root in (6, rho_*) of
S_oo = 2 [rho X N' - N (X + 2 rho X')] with X = X_oo = s [(s+3) I0(2 sqrt s) - 4 sqrt s I1(2 sqrt s)], s = rho/2
(RESULTS.md 4.1; S_oo is the eps = 0 member of S, and V~ = phi_yy/phi of large_l_limit.py is 2 S_oo/(rho^3 X^3)).

  L1. rho_low from the Bessel closed form (mpmath, 50 digits) and from the eps = 0 series; they agree.
  L2. a certified bracket of rho_low (exact rationals, series plus tail enclosure: rescaled.S_iv with l = None).
  L3. planted cases through the same root code: X = e^(rho/2) at eps = 0, whose S root is 4 + 4 sqrt 2 exactly, and the
      finite-l polynomials X_l (l = 10, 50, 100) against exact brackets of rescaled.certify_root.
  L4. rate: for every l >= L0, |c r_low - rho_low| <= K/c, with |a_n - alpha_n| <= eps beta_n (RESULTS.md 4.4,
      re-checked here for l = 10..120), an interval enclosure of (S_l - S_oo)/eps on a window, and S_oo' <= -mu there.
      The root found is c r_low because the zero of V^ in (r_s, r_*) is unique (Theorem 4) and the window lies in
      (6, 8) while rho_*(l) > 8.48 (RESULTS.md 4.3-4.5).
  L5. numerical evidence: (c r_low - rho_low) c at l = 10^3 .. 10^6 from certified brackets.
Mutations: --mutate=planted | beta | window | eta.
"""
import argparse
import math
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp
import sympy as sp
import rescaled as R

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
args = ap.parse_args()
MUT = set(m for m in args.mutate.split(',') if m)
failures = []
t0 = time.time()
mp.mp.dps = 50


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
    if not ok:
        failures.append(name)


def S_of(Xd, rho, eps):
    """S(rho) from Xd = (X, X', X'') at rho (any number type), the definition of rescaled.S_iv."""
    X0, X1, X2 = Xd
    N = X0 - (rho - 6) * X1
    Np = -(rho - 6) * X2
    return rho * X0 * (eps * N + (2 + eps * rho) * Np) - (2 + eps * rho) * N * (X0 + 2 * rho * X1)


def root_S(Xfun, eps, a, b):
    """The root code used for the limit and for every planted case: S of X = Xfun (returning X, X', X'') on [a, b]."""
    F = lambda r: S_of(Xfun(r), r, eps)
    assert mp.sign(F(a)) != mp.sign(F(b)), "no sign change on the bracket"
    return mp.findroot(F, (mp.mpf(a), mp.mpf(b)), solver='anderson', tol=mp.mpf(10) ** -45)


def X_bessel(r):
    def X(q):
        s_ = q / 2
        z = 2 * mp.sqrt(s_)
        return s_ * ((s_ + 3) * mp.besseli(0, z) - 4 * mp.sqrt(s_) * mp.besseli(1, z))
    return X(r), mp.diff(X, r, 1), mp.diff(X, r, 2)


def X_series(coef):
    def f(r):
        return tuple(sum(mp.mpf(v.numerator) / v.denominator * math.perm(n, j) * r ** (n - j)
                         for n, v in coef.items() if n >= j) for j in range(3))
    return f


print("== L1. rho_low from the l -> oo problem ==")
rl_b = root_S(X_bessel, 0, 6.1, 6.25)
lim_coef, _ = R.a_dict(None, 140)
rl_s = root_S(X_series(lim_coef), 0, 6.1, 6.25)
print(f"   Bessel closed form: rho_low = {mp.nstr(rl_b, 30)}")
print(f"   eps = 0 series:     rho_low = {mp.nstr(rl_s, 30)}")
check("L1: the closed form and the series give the same root to 1e-30, and it rounds to 6.16881 (RESULTS.md 4.6)",
      abs(rl_b - rl_s) < mp.mpf(10) ** -30 and mp.nint(rl_b * 10 ** 5) == 616881)

print("\n== L2. certified bracket (exact rationals, 90 terms + tail enclosure) ==")
lim = R.make_series(None)
lo, hi = R.certify_root(lim, 'S', Fr(616880936733, 10 ** 11), +1)
lo, hi = R.refine(lim, 'S', lo, hi, +1, 60)
print(f"   rho_low in [{mp.nstr(mp.mpf(lo.numerator) / lo.denominator, 25)}, {mp.nstr(mp.mpf(hi.numerator) / hi.denominator, 25)}]"
      f"  width {float(hi - lo):.2e}")
check("L2: S_oo > 0 at lo and < 0 at hi (certified), width < 1e-20, and the mpmath root lies inside",
      hi - lo < Fr(1, 10 ** 20) and mp.mpf(lo.numerator) / lo.denominator <= rl_b <= mp.mpf(hi.numerator) / hi.denominator)
print(f"   to 12 digits: rho_low = {mp.nstr(rl_b, 13)}")

print("\n== L3. planted cases through root_S ==")
q_, b_ = sp.symbols('rho beta', positive=True)
Xe = sp.exp(b_ * q_)
Ne = Xe - (q_ - 6) * sp.diff(Xe, q_)
Se = 2 * (q_ * Xe * sp.diff(Ne, q_) - Ne * (Xe + 2 * q_ * sp.diff(Xe, q_)))
quad = sp.simplify(Se / (2 * Xe ** 2))
check("P0: for X = e^(beta rho), eps = 0: S/(2 X^2) = beta^2 rho^2 - (beta + 6 beta^2) rho - (1 + 6 beta) (symbolic)",
      sp.expand(quad - (b_ ** 2 * q_ ** 2 - (b_ + 6 * b_ ** 2) * q_ - (1 + 6 * b_))) == 0)
bet = mp.mpf(1) / 2 if 'planted' not in MUT else mp.mpf(51) / 100
Xexp = lambda r: (mp.exp(r / 2), mp.exp(r / 2) / 2, mp.exp(r / 2) / 4)
Xexp_b = lambda r: (mp.exp(bet * r), bet * mp.exp(bet * r), bet ** 2 * mp.exp(bet * r))
pl = root_S(Xexp_b, 0, 9, 10.5)
print(f"   X = e^(rho/2): root {mp.nstr(pl, 30)}, exact 4 + 4 sqrt 2 = {mp.nstr(4 + 4 * mp.sqrt(2), 30)}")
check("P1: root_S finds 4 + 4 sqrt 2 for the planted X = e^(rho/2) to 1e-40", abs(pl - 4 - 4 * mp.sqrt(2)) < mp.mpf(10) ** -40)
okF = True
for ll in (10, 50, 100):
    ser = R.make_series(ll)
    a_l, eps_l = R.a_dict(ll)
    flo, fhi = R.certify_root(ser, 'S', Fr(rl_b.__float__()), +1, width0=Fr(1, 10 ** 6))
    flo, fhi = R.refine(ser, 'S', flo, fhi, +1, 40)
    rr = root_S(X_series(a_l), mp.mpf(eps_l.numerator) / eps_l.denominator, 6.1, 6.25)
    inside = mp.mpf(flo.numerator) / flo.denominator <= rr <= mp.mpf(fhi.numerator) / fhi.denominator
    print(f"   l = {ll:3d}: root_S {mp.nstr(rr, 20)}, exact bracket [{float(flo):.15f}, {float(fhi):.15f}]  {'inside' if inside else 'OUTSIDE'}")
    okF = okF and inside
check("P2: root_S on the exact polynomials X_l (l = 10, 50, 100) lands inside certified brackets of the same root", okF)

print("\n== L4. rate for every l >= L0 ==")
LMIN = 10
EPS_CAP = Fr(1, (LMIN + 2) * (LMIN - 1))
fact = math.factorial


def alpha(n):
    return Fr((n - 2) * (n - 4), 2 ** n * fact(n - 1) ** 2)


def alphap(n):
    return Fr(3 * (n - 2) * (n - 3), 2 ** n * fact(n - 1) ** 2)


def Sn(n):
    return Fr((n - 2) * (n * n - 4 * n - 3), 3) + 2


def beta_t(n):
    """RESULTS.md 4.4: |a_n(eps) - alpha_n| <= eps beta_n for n >= 3 and every l >= LMIN (large_l_proof.py, step 1)."""
    sig = max(Fr(2), Sn(n) * (1 + 2 * EPS_CAP))
    b = alphap(n) * (1 + 2 * EPS_CAP) + abs(alpha(n)) * sig
    out = b if n <= LMIN + 2 else max(b, n * n * abs(alpha(n)))
    return out / 1000 if 'beta' in MUT else out


ok1 = True
for ll in range(LMIN, 121):
    a_l, eps_l = R.a_dict(ll)
    for n in range(3, ll + 13):
        if abs(a_l.get(n, Fr(0)) - alpha(n)) > eps_l * beta_t(n):
            ok1 = False
ok1 = ok1 and all(beta_t(n) * 2 ** n * fact(n - 1) ** 2 <= 3 * n ** 5 for n in range(3, 401))
check("B1: |a_n - alpha_n| <= beta_n/c for l = 10..120, 3 <= n <= l+12, and beta_n <= 3 n^5/(2^n (n-1)!^2) for n <= 400", ok1)

N1 = 60
WIN = (Fr(613, 100), Fr(621, 100)) if 'window' not in MUT else (Fr(620, 100), Fr(628, 100))


def tail_K(K, p, jshift, rho):
    ratio = Fr(N1 + 1, N1) ** p * rho / (2 * N1 ** 2)
    assert ratio <= Fr(1, 2)
    n = N1 + 1
    return 2 * Fr(K * n ** p) * rho ** (n - jshift) / (2 ** n * Fr(fact(n - 1)) ** 2)


def lim_range(j, a, b):
    """Iv of X_oo^(j) over [a, b]: each term alpha_n rho^(n-j) is monotone in rho > 0; tail 0 <= alpha_n <= 3n^2/(..)."""
    lo_, hi_ = Fr(0), Fr(0)
    for n in range(1, N1 + 1):
        v = Fr(3, 2) if n == 1 else alpha(n)
        if n < j or v == 0:
            continue
        k_ = v * math.perm(n, j)
        ta, tb = k_ * a ** (n - j), k_ * b ** (n - j)
        lo_ += min(ta, tb)
        hi_ += max(ta, tb)
    tl = tail_K(3, 2 + j, j, b)
    return R.Iv(lo_ - tl, hi_ + tl)


def D_bound(j, b):
    """sup_{rho <= b} |X_l^(j) - X_oo^(j)| / eps <= sum beta_n n^(j) b^(n-j) (+ tail, beta_n <= 3 n^5/(..))."""
    s_ = sum(beta_t(n) * math.perm(n, j) * b ** (n - j) for n in range(3, N1 + 1) if n >= j)
    return s_ + tail_K(3, 5 + j, j, b)


# (S_l - S_oo)/eps as a polynomial in (X, X', X'', d0, d1, d2, eps, rho), X_l^(j) = X^(j) + eps d_j
x0, x1, x2, d0, d1, d2, es, rs = sp.symbols('x0 x1 x2 d0 d1 d2 e r')
S_sym = lambda X0_, X1_, X2_, E_: S_of((X0_, X1_, X2_), rs, E_)
Qs = sp.expand(sp.cancel((S_sym(x0 + es * d0, x1 + es * d1, x2 + es * d2, es) - S_sym(x0, x1, x2, 0)) / es))
okQ = True
import random
random.seed(105)
for _ in range(20):
    vals = {sym: sp.Rational(random.randint(-50, 50), random.randint(1, 20)) for sym in (x0, x1, x2, d0, d1, d2, rs)}
    vals[es] = sp.Rational(random.randint(1, 50), 1000)
    lhs = (S_sym(vals[x0] + vals[es] * vals[d0], vals[x1] + vals[es] * vals[d1], vals[x2] + vals[es] * vals[d2], vals[es])
           .subs(rs, vals[rs]) - S_sym(vals[x0], vals[x1], vals[x2], 0).subs(rs, vals[rs])) / vals[es]
    if sp.simplify(lhs - Qs.subs(vals)) != 0:
        okQ = False
check("Q1: (S_l - S_oo)/eps equals the expanded polynomial Q at 20 random rational points (exact)", okQ)


def iv_eval(expr, env):
    """Evaluate a sympy polynomial with Iv / Fraction values term by term."""
    poly = sp.Poly(expr, *env.keys())
    tot = R.Iv(0)
    for mon, cf in poly.terms():
        term = R.Iv(Fr(int(sp.numer(cf)), int(sp.denom(cf))))
        for var_val, pw in zip(env.values(), mon):
            if pw:
                term = term * (var_val ** pw if isinstance(var_val, R.Iv) else R.Iv(var_val) ** pw)
        tot = tot + term
    return tot


a_w, b_w = WIN
x3 = sp.Symbol('x3')
S0 = sp.expand(S_sym(x0, x1, x2, 0))                                # S_oo in (X, X', X'', rho)
Sp_sym = sp.expand(sp.diff(S0, rs) + sp.diff(S0, x0) * x1 + sp.diff(S0, x1) * x2 + sp.diff(S0, x2) * x3)   # d S_oo / d rho
NPIECE = 40
eta, mu = Fr(0), None
for k_ in range(NPIECE):
    pa, pb = a_w + (b_w - a_w) * k_ / NPIECE, a_w + (b_w - a_w) * (k_ + 1) / NPIECE
    XW = [lim_range(j, pa, pb) for j in range(4)]
    DW = [D_bound(j, pb) for j in range(3)]
    env = {x0: XW[0], x1: XW[1], x2: XW[2], d0: R.Iv(-DW[0], DW[0]), d1: R.Iv(-DW[1], DW[1]), d2: R.Iv(-DW[2], DW[2]),
           es: R.Iv(0, EPS_CAP), rs: R.Iv(pa, pb)}
    Qiv = iv_eval(Qs, env)
    eta = max(eta, abs(Qiv.lo), abs(Qiv.hi))
    Sp = iv_eval(Sp_sym, {x0: XW[0], x1: XW[1], x2: XW[2], x3: XW[3], rs: R.Iv(pa, pb)})
    mu = -Sp.hi if mu is None else min(mu, -Sp.hi)
if 'eta' in MUT:
    eta = eta / 10 ** 5
print(f"   window [{float(a_w)}, {float(b_w)}] in {NPIECE} pieces; |X_l^(j) - X_oo^(j)|/eps <= {[f'{float(x):.4g}' for x in DW]} (last piece)")
print(f"   |S_l - S_oo| <= eta eps with eta = {float(eta):.6g};  S_oo' <= -mu with mu = {float(mu):.6g}")
print(f"   (mpmath, not used: S_oo'(rho_low) = {mp.nstr(mp.diff(lambda r_: S_of(X_bessel(r_), r_, 0), rl_b), 8)})")
check("M1: S_oo' < 0 on the whole window (mu > 0) and the certified bracket of rho_low lies inside it", mu > 0 and a_w < lo and hi < b_w)
K = eta / mu
delta = min(lo - a_w, b_w - hi)
c_need = K / delta                      # need K/c < delta
L0 = LMIN
while (L0 + 2) * (L0 - 1) <= c_need:
    L0 += 1
print(f"   K = eta/mu = {float(K):.6g}; delta = {float(delta):.4g}; valid once c > K/delta = {float(c_need):.6g}, i.e. l >= L0 = {L0}")
# verify against exact brackets at a few l >= L0 (independent of the bound: rescaled.certify_root)
okV = True
for ll in sorted(set([L0, L0 + 1, 2 * L0, 500, 3000])):
    ser = R.make_series(ll)
    cc = (ll + 2) * (ll - 1)
    flo, fhi = R.certify_root(ser, "S", (lo + hi) / 2 + Fr(1, 5 * cc), +1, width0=Fr(1, 10 ** 8))
    flo, fhi = R.refine(ser, 'S', flo, fhi, +1, 30)
    lhs = max(abs(flo - lo), abs(fhi - hi))
    ok = lhs <= K / cc + (hi - lo)
    okV = okV and ok
    print(f"   l = {ll:5d}: certified c r_low in [{float(flo):.13f}, {float(fhi):.13f}], |c r_low - rho_low| <= {float(lhs):.3e}"
          f"  vs K/c = {float(K / cc):.3e}  {'ok' if ok else 'VIOLATED'}")
check(f"M2: theorem: for every l >= {L0}, |c r_low - rho_low| <= {math.ceil(K)}/c (K = {float(K):.6g}); the certified brackets at the l tested obey it",
      okV and L0 < 10 ** 6)

print("\n== L5. numerical evidence for the next coefficient: (c r_low - rho_low) c ==")
mid = (lo + hi) / 2
for ll in (10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6):
    ser = R.make_series(ll)
    cc = (ll + 2) * (ll - 1)
    flo, fhi = R.certify_root(ser, "S", mid + Fr(1, 5 * cc), +1, width0=Fr(1, cc * 10 ** 4))
    flo, fhi = R.refine(ser, 'S', flo, fhi, +1, 40)
    print(f"   l = {ll:8d}: (c r_low - rho_low) c in [{float((flo - mid) * cc):.6f}, {float((fhi - mid) * cc):.6f}]")
print(f"total {time.time() - t0:.0f} s")
sys.exit(1 if failures else 0)
