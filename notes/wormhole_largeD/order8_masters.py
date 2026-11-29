"""Issue #377: the four weight-7 masters of #316 (<lt^4 D3>, <lt^4 th C>, <lt^3 th K2>, <lt^2 C K2>) derived by Euler sums.

    <(2 cos th)^b Re g(-e^{2 i th})> = (pi/2) G(b) sum_n a_n (-b/2)_n/(1 + b/2)_n,   g(x) = sum a_n x^n,  G(b) = Gamma(b + 1)/Gamma(b/2 + 1)^2,
for g = Li3, ln(1 - x) Li2, S12, ln(1 - x) S12 (and ln(1 - x) Li3 as a second route).  The b-expansion gives sums of n^-p times nested harmonic sums of n - 1; the stuffle
product turns them into multiple zeta values, which order8_masters_mzv.py reduces exactly to Z2 = zeta(2), zeta(3), zeta(5), zeta(7).

    python3 order8_masters.py [mzv] [series] [es] [quad] [low] [w7] [final] [masters = es quad low w7 final] [table] [--mutate=NAME] [--out=FILE]

Every check prints `CHECK id PASS|FAIL detail`; the exit status is 1 if any fails.  --mutate=NAME breaks one step on purpose (names in the raw README).
Run from notes/wormhole_largeD with the project's .venv; the raw clone beside the checkout (negative-mass-raw/I316-mac holds the target of check F)."""
import functools
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import order8_masters_mzv as Z  # noqa: E402

MUTATE = None
RAW316 = os.path.join(HERE, "..", "..", "..", "negative-mass-raw", "I316-mac")
RESULTS = []
DPS = 60


def check(cid, ok, detail=""):
    RESULTS.append((cid, bool(ok), detail))
    print(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {detail}", flush=True)


def digits(err, scale=1):
    """number of correct digits from an absolute error and a size"""
    if err == 0:
        return 999.0
    return float(-mp.log10(abs(err) / scale)) if scale else float(-mp.log10(abs(err)))


# ============================================================ nested harmonic sums and their stuffle algebra
@functools.lru_cache(maxsize=None)
def nested_sum(c, m):
    """S_c(m) = sum_{m >= k1 > ... >= 1} prod k_i^-c_i, as a Fraction"""
    if not c:
        return Fraction(1)
    return sum((Fraction(1, j ** c[0]) * nested_sum(c[1:], j - 1) for j in range(1, m + 1)), Fraction(0))


@functools.lru_cache(maxsize=None)
def _stuffle_nomerge(a, b):
    """the stuffle product without its merge term (the mutation conv_stuffle)"""
    if not a:
        return ((b, 1),)
    if not b:
        return ((a, 1),)
    d = {}
    for c, m in _stuffle_nomerge(a[1:], b):
        d[(a[0],) + c] = d.get((a[0],) + c, 0) + m
    for c, m in _stuffle_nomerge(a, b[1:]):
        d[(b[0],) + c] = d.get((b[0],) + c, 0) + m
    return tuple(d.items())


def nh_mul(A, B):
    """product of two elements {(p, comp): coeff} (n^-p S_comp(n - 1)) in the stuffle algebra"""
    out = {}
    st = _stuffle_nomerge if MUTATE == "conv_stuffle" else Z.stuffle
    for (p1, c1), v1 in A.items():
        for (p2, c2), v2 in B.items():
            for c, m in st(c1, c2):
                k = (p1 + p2, c)
                out[k] = out.get(k, 0) + v1 * v2 * m
    return {k: v for k, v in out.items() if v != 0}


def nh_add(A, B, f=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, 0) + f * v
    return {k: v for k, v in out.items() if v != 0}


def nh_eval(A, n):
    """value at the integer n >= 1 (exact)"""
    return sum((v * Fraction(1, n ** p) * nested_sum(c, n - 1) for (p, c), v in A.items()), Fraction(0))


def nh_weight(A):
    return {p + sum(c) for (p, c) in A}


NH_ONE = {(0, ()): Fraction(1)}


def N_(p):
    return {(p, ()): Fraction(1)}


def S_(*c):
    return {(0, tuple(c)): Fraction(1)}


def nh_scale(A, f):
    return {k: v * f for k, v in A.items()}


# ============================================================ the Taylor coefficients a_n of g(x) = sum a_n x^n (x = -z)
def coeff_fL2():
    t = {(1, (2,)): Fraction(1), (2, (1,)): Fraction(2)}
    if MUTATE == "an_fL2":
        t = {(1, (2,)): Fraction(1)}
    return nh_scale(t, -1)


def coeff_S12():
    if MUTATE == "an_S12":                                                  # H_n in place of H_{n-1}: S12 coefficient H_n/n^2 = H_{n-1}/n^2 + 1/n^3
        return {(2, (1,)): Fraction(1), (3, ()): Fraction(1)}
    return {(2, (1,)): Fraction(1)}


def coeff_fS12():
    t = {(1, (2, 1)): Fraction(1), (2, (1, 1)): Fraction(3)}
    if MUTATE == "an_fS12":
        t = {(1, (2, 1)): Fraction(1)}
    return nh_scale(t, -1)


def coeff_fL3():
    t = {(1, (3,)): Fraction(1), (2, (2,)): Fraction(1), (3, (1,)): Fraction(2)}
    if MUTATE == "xr_term":
        t = {(1, (3,)): Fraction(1), (2, (2,)): Fraction(1)}
    return nh_scale(t, -1)


GS = {
    "L3": dict(coef=lambda: N_(3), wg=3, title="Li3(x)"),
    "fL2": dict(coef=coeff_fL2, wg=3, title="ln(1-x) Li2(x)"),
    "S12": dict(coef=coeff_S12, wg=3, title="S12(x)"),
    "fS12": dict(coef=coeff_fS12, wg=4, title="ln(1-x) S12(x)"),
    "fL3": dict(coef=coeff_fL3, wg=4, title="ln(1-x) Li3(x)"),
}


def coeff(name):
    return GS[name]["coef"]()


# ============================================================ the expansion of (-beta)_n/(1 + beta)_n in beta (beta = b/2)
_beta, _N, _h1, _h3 = sp.symbols("beta N h1 h3")


@functools.lru_cache(maxsize=None)
def rho_poly(imax=4):
    """r_n = -beta N/(1 + beta N) exp(-2 beta h1 - (2/3) beta^3 h3 - ...) through beta^imax: list of polynomials in N, h1, h3 (index i = power of beta)"""
    ex = -2 * _beta * _h1 - (0 if MUTATE == "rho_h3" else sp.Rational(2, 3) * _beta**3 * _h3)
    r = -_beta * _N / (1 + _beta * _N) * sp.exp(ex)
    if MUTATE == "beta_sign":                                                      # (b/2)_n/(1 + b/2)_n = (b/2)/(n + b/2) in place of (-b/2)_n/(1 + b/2)_n
        r = _beta * _N / (1 + _beta * _N)
    ser = sp.series(r, _beta, 0, imax + 1).removeO()
    return [sp.expand(ser.coeff(_beta, i)) for i in range(imax + 1)]


def poly_to_nh(P):
    """a polynomial in N, h1, h3 (h1 = S_(1)(n-1), h3 = S_(3)(n-1)) as an element of the stuffle algebra"""
    out = {}
    for (pn, a, c), q in sp.Poly(P, _N, _h1, _h3).terms():
        t = N_(pn)
        for _ in range(a):
            t = nh_mul(t, S_(1))
        for _ in range(c):
            t = nh_mul(t, S_(3))
        out = nh_add(out, nh_scale(t, Fraction(int(q.p), int(q.q))))
    return out


@functools.lru_cache(maxsize=None)
def rho_nh(i):
    return poly_to_nh(rho_poly()[i])


def euler_nh(name, i):
    """the summand a_n rho_i(n) of T_i(g) as an element of the stuffle algebra"""
    return nh_mul(coeff(name), rho_nh(i))


def nh_to_mzv(A):
    """sum_n of the element: {composition: coeff} (zeta(p, c...)), all with p >= 2"""
    out = {}
    for (p, c), v in A.items():
        assert p >= 2, (p, c)
        k = (p,) + c
        out[k] = out.get(k, 0) + v
    return out


def mzv_closed(VAL, M):
    """the closed form (Z-polynomial) of a combination of MZVs"""
    tot = Z.Poly()
    for c, v in M.items():
        tot = tot + VAL[c].scale(v)
    return tot


# ============================================================ symbols and conversions to sympy
pi_, z3, z5, z7 = sp.symbols("pi_ z3 z5 z7", real=True)
ZS = {2: pi_**2 / 6, 3: z3, 4: pi_**4 / 90, 5: z5, 6: pi_**6 / 945, 7: z7}


def poly_sympy(P):
    """Z-polynomial (Z2, Z3, Z5, Z7) as a sympy expression in pi_, z3, z5, z7"""
    out = 0
    for k, v in P.d.items():
        out += sp.Rational(v.numerator, v.denominator) * (pi_**2 / 6) ** k[0] * z3 ** k[1] * z5 ** k[2] * z7 ** k[3]
    return sp.expand(out)


def num_of(expr, dps=60):
    with mp.workdps(dps):
        return sp.lambdify((pi_, z3, z5, z7), expr, "mpmath")(mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7))


# ============================================================ G(b) and the Beta moments
_b, _a = sp.symbols("b a")


def zeta_sym(k):
    return ZS[k]


def Gb_series(kmax=7):
    """G(b) = Gamma(b + 1)/Gamma(b/2 + 1)^2 as a series in b through b^kmax, coefficients in pi_, z3, z5, z7"""
    ex = 0
    for k in range(2, kmax + 1):
        cf = (-1) ** k * zeta_sym(k) * (1 - sp.Rational(1, 2 ** (k - 1))) / k
        if MUTATE == "G_coef" and k == 3:
            cf = cf * 2
        ex += cf * _b**k
    return sp.expand(sp.series(sp.exp(ex), _b, 0, kmax + 1).removeO())


def beta_table(wmax=7):
    """<lt^n th^(2j)> (n + 2j <= wmax) from (pi/2) Gamma(b + 1)/(Gamma(1 + (b + a)/2) Gamma(1 + (b - a)/2)) = sum <lt^n th^(2j)> (-1)^j b^n a^(2j)/(n! (2j)!)"""
    ex = 0
    for k in range(2, wmax + 1):
        ex += (-1) ** k * zeta_sym(k) / k * (_b**k - ((_b + _a) / 2) ** k - ((_b - _a) / 2) ** k)
    t = sp.Symbol("t")
    e = sp.expand(ex.subs({_a: _a * t, _b: _b * t}))
    ser = sp.expand(sp.series(sp.exp(e), t, 0, wmax + 1).removeO().subs(t, 1))
    P = sp.Poly(ser, _a, _b)
    out = {}
    for (ja, nb), cf in P.terms():
        if ja % 2 or nb + ja > wmax:
            continue
        j = ja // 2
        out[(nb, 2 * j)] = sp.expand((-1) ** j * sp.factorial(nb) * sp.factorial(2 * j) * cf * pi_ / 2)
    if MUTATE == "beta_moment":
        out[(5, 2)] = out[(5, 2)] + pi_**7 / 360
    return out


# ============================================================ part MZV
def part_mzv():
    mp.mp.dps = DPS
    t0 = time.time()
    # MZ1: stuffle expansions against exact nested sums
    bad = 0
    cases = 0
    for a, b in [((1,), (1,)), ((1,), (2,)), ((2,), (1,)), ((1,), (3,)), ((2, 1), (1,)), ((1, 1), (1,)), ((1,), (1, 1)), ((2,), (1, 1)), ((3,), (1,)), ((2, 1), (2,)),
                 ((1, 1), (2, 1)), ((1,), (1, 1, 1)), ((1,), (3,)), ((2,), (3,)), ((2, 1), (1, 1))]:
        for m in (12, 25):
            lhs = nested_sum(a, m) * nested_sum(b, m)
            rhs = sum(mm * nested_sum(c, m) for c, mm in Z.stuffle(a, b))
            cases += 1
            if lhs != rhs:
                bad += 1
    check("MZ1", bad == 0, f"{cases} products of nested sums at m = 12, 25 against their stuffle expansions: {bad} differ")
    # MZ2: the numeric evaluator on known values
    zv = Z.zeta_numeric_consts(DPS)
    known = {(2,): mp.pi**2 / 6, (3,): mp.zeta(3), (2, 1): mp.zeta(3), (3, 1): mp.pi**4 / 360, (2, 2): mp.pi**4 / 120, (4, 1): 2 * mp.zeta(5) - mp.zeta(2) * mp.zeta(3),
             (2, 1, 1): mp.pi**4 / 90, (4, 2): mp.zeta(3) ** 2 - mp.mpf(4) / 3 * mp.zeta(6)}
    worst = max(abs(Z.mzv_numeric(c) - v) for c, v in known.items())
    check("MZ2", worst < mp.mpf(10) ** -40, f"{len(known)} classical values, worst error {mp.nstr(worst, 3)}")
    # MZ4 and MZ3: the reduction
    VAL, infos = Z.reduce_all(7)
    ok_cons = all(i["consistent"] for i in infos.values())
    # at odd weight w one unknown (zeta(w)) stays free and is the base symbol, at even weight none; weight 2 is the base Z2
    exp_free = all(i.get("determined", False) and (w == 2 or i["unknowns"] - i["rank"] == (w % 2)) for w, i in infos.items())
    complete = len(VAL) == sum(len(Z.admissible(w)) for w in range(2, 8))
    check("MZ4", ok_cons and exp_free and complete,
          "; ".join(f"w{w}: {i['unknowns']} unknowns, {i['relations']} relations, rank {i.get('rank')}, free {i.get('free')}, consistent {i['consistent']}" for w, i in infos.items()))
    if not complete:
        check("MZ3", False, "reduction incomplete, no closed forms")
        return None
    t1 = time.time()
    worst, wc, n = mp.mpf(0), None, 0
    for w in range(2, 8):
        for c in Z.admissible(w):
            a = Z.mzv_numeric(c)
            b = VAL[c].num(zv)
            n += 1
            if abs(a - b) > worst:
                worst, wc = abs(a - b), c
    check("MZ3", worst < mp.mpf(10) ** -40, f"{n} admissible values of weight 2 .. 7 against the evaluator: worst error {mp.nstr(worst, 3)} at {wc} ({time.time() - t1:.0f} s)")
    if MUTATE == "zeta_closed":
        c7 = (4, 3)
        VAL[c7] = VAL[c7] + Z.Poly.sym("Z7").scale(Fraction(1, 7))
        VAL[(6, 1)] = VAL[(6, 1)] + Z.Poly.sym("Z7").scale(Fraction(1, 7))
        worst = abs(Z.mzv_numeric(c7) - VAL[c7].num(zv))
        check("MZ3z", worst < mp.mpf(10) ** -40, f"one closed form of weight 7 changed on purpose: error {mp.nstr(worst, 3)}")
    # MZ5: the reduction against Euler's formula zeta(q, 1) = (q/2) zeta(q + 1) - (1/2) sum_{k=1}^{q-2} zeta(k + 1) zeta(q - k), q = 2 .. 6 (a classical result, compared and not used)
    bad5 = []
    for q in range(2, 7):
        euler = mp.mpf(q) / 2 * mp.zeta(q + 1) - sum(mp.zeta(k + 1) * mp.zeta(q - k) for k in range(1, q - 1)) / 2
        e = abs(VAL[(q, 1)].num(zv) - euler)
        if e > mp.mpf(10) ** -50:
            bad5.append((q, mp.nstr(e, 3)))
    check("MZ5", not bad5, f"zeta(q, 1) for q = 2 .. 6 against Euler's formula: mismatches {bad5}")
    print(f"mzv part {time.time() - t0:.0f} s", flush=True)
    return VAL


MZVTAB = {}


def table():
    """closed forms of the MZVs (cached); None when the reduction is incomplete (a broken relation set)"""
    if not MZVTAB:
        VAL, infos = Z.reduce_all(7)
        complete = len(VAL) == sum(len(Z.admissible(w)) for w in range(2, 8))
        MZVTAB["VAL"] = VAL if complete else None
        MZVTAB["infos"] = infos
    VAL = MZVTAB["VAL"]
    if VAL is not None and MUTATE == "zeta_closed" and not MZVTAB.get("mut"):
        VAL[(4, 3)] = VAL[(4, 3)] + Z.Poly.sym("Z7").scale(Fraction(1, 7))
        VAL[(6, 1)] = VAL[(6, 1)] + Z.Poly.sym("Z7").scale(Fraction(1, 7))
        MZVTAB["mut"] = True
    return VAL


def dump_table():
    """the closed form of every admissible MZV of weight 2 .. 7 in pi, zeta(3), zeta(5), zeta(7)"""
    VAL = table()
    if VAL is None:
        print("TABLE no closed forms (the reduction is incomplete)")
        return
    for w in range(2, 8):
        for c in Z.admissible(w):
            print(f"ZETA{c} = {sp.factor(poly_sympy(VAL[c]))}")


# ============================================================ part SERIES
def Gnum(b):
    return mp.gamma(b + 1) / mp.gamma(b / 2 + 1) ** 2


def poly_g(name, theta):
    """g(x) at x = -e^{2 i theta} by mpmath's polylogarithms (independent of the coefficients)"""
    x = -mp.exp(2j * theta)
    L = mp.log(1 - x)
    if name == "L3":
        return mp.polylog(3, x)
    if name == "fL2":
        return L * mp.polylog(2, x)
    if name == "fL3":
        return L * mp.polylog(3, x)
    S = -mp.polylog(3, 1 - x) + L * mp.polylog(2, 1 - x) + mp.log(x) * L**2 / 2 + mp.zeta(3)
    if name == "S12":
        return S
    if name == "fS12":
        return L * S
    raise KeyError(name)


def series_value(name, b, nmax):
    """(pi/2) G(b) sum_{n <= nmax} a_n (-b/2)_n/(1 + b/2)_n with a_n from the stuffle-algebra definition (exact rationals); terminates for even b"""
    A = coeff(name)
    s = mp.mpf(0)
    bb = mp.mpf(b)
    r = mp.mpf(1)
    for n in range(1, nmax + 1):
        r = r * (n - 1 + (1 if MUTATE == "beta_sign" else -1) * bb / 2) / (n + bb / 2)
        if r == 0:
            break
        an = nh_eval(A, n)
        s += mp.mpf(an.numerator) / an.denominator * r
    return mp.pi / 2 * Gnum(bb) * s


def a_float(name, nmax):
    """a_n for n = 1 .. nmax as mp floats from the nested harmonic sums by recurrence (no exact Fractions)"""
    H1 = H2 = H3 = S21 = S11 = mp.mpf(0)                                      # at m = n - 1
    out = []
    for n in range(1, nmax + 1):
        nn = mp.mpf(n)
        if name == "L3":
            v = 1 / nn**3
        elif name == "fL2":
            v = -(H2 / nn + (2 if MUTATE != "an_fL2" else 0) * H1 / nn**2)
        elif name == "S12":
            v = H1 / nn**2 + (1 / nn**3 if MUTATE == "an_S12" else 0)
        elif name == "fS12":
            v = -(S21 / nn + (3 if MUTATE != "an_fS12" else 0) * S11 / nn**2)
        elif name == "fL3":
            v = -(H3 / nn + H2 / nn**2 + (2 if MUTATE != "xr_term" else 0) * H1 / nn**3)
        out.append(v)
        # advance m = n - 1 -> n
        S21 += H1 / nn**2
        S11 += H1 / nn
        H1 += 1 / nn
        H2 += 1 / nn**2
        H3 += 1 / nn**3
    return out


def tail_fit(partials, kmin, imax, nk):
    """partials: list of (N, S_N); fit S_N = S + sum_{k = kmin}^{kmin+nk-1} sum_{i=0}^{imax} c_{ki} (ln N)^i N^-k; returns S"""
    cols = [(k, i) for k in range(kmin, kmin + nk) for i in range(imax + 1)]
    m = len(cols) + 1
    pts = partials[-m:] if len(partials) >= m else partials
    assert len(pts) == m, (len(pts), m)
    A = mp.matrix(m, m)
    y = mp.matrix(m, 1)
    for r, (N, S) in enumerate(pts):
        A[r, 0] = 1
        for c, (k, i) in enumerate(cols):
            A[r, c + 1] = mp.log(N) ** i / mp.mpf(N) ** k
        y[r] = S
    sol = mp.lu_solve(A, y)
    return sol[0]


def series_r(n, order):
    """exact coefficients of beta^0 .. beta^order of (-beta)_n/(1 + beta)_n = prod_{k=1}^n (k - 1 - beta)/(k + beta) (truncated power series in Fractions)"""
    def mul(u, v):
        out = [Fraction(0)] * (order + 1)
        for i, a in enumerate(u):
            if a:
                for j, b in enumerate(v):
                    if i + j <= order:
                        out[i + j] += a * b
        return out
    acc = [Fraction(1)] + [Fraction(0)] * order
    for k in range(1, n + 1):
        num = [Fraction(k - 1), Fraction(-1)] + [Fraction(0)] * (order - 1)
        den = [Fraction((-1) ** m, k ** (m + 1)) for m in range(order + 1)]            # 1/(k + beta)
        acc = mul(mul(acc, num), den)
    return acc


def part_series():
    mp.mp.dps = DPS
    t0 = time.time()
    # BT4: G(b)
    Gs = Gb_series(7)
    worst = 0
    for bv in (mp.mpf(1) / 1000, mp.mpf(1) / 100):
        with mp.workdps(60):
            ser = sum(num_of(Gs.coeff(_b, k)) * bv**k for k in range(0, 8))
            worst = max(worst, abs(ser - Gnum(bv)) / bv**8)
    check("BT4", worst < 1, f"G(b) through b^7 against mpmath at b = 1e-3, 1e-2: error / b^8 = {mp.nstr(worst, 3)}")
    # BT3: expansion of r_n in beta
    ok = True
    detail = []
    for n in (1, 2, 7, 12):
        ser = series_r(n, 4)
        for i in range(5):
            if ser[i] != nh_eval(rho_nh(i), n):
                ok = False
                detail.append((n, i))
    check("BT3", ok, f"coefficients of beta^0 .. beta^4 of (-beta)_n/(1 + beta)_n at n = 1, 2, 7, 12 against the stuffle-algebra form: mismatches {detail}")
    # BT2: Taylor coefficients, exact against explicit convolutions, then the generating functions
    nmax = 100
    inv = lambda k: [Fraction(0)] + [Fraction(1, m**k) for m in range(1, nmax + 1)]     # noqa: E731
    lnm = [Fraction(0)] + [Fraction(-1, m) for m in range(1, nmax + 1)]                 # ln(1 - x)
    ln2sq = [Fraction(0)] * (nmax + 1)                                                  # ln^2(1 - x) by convolution
    for n in range(2, nmax + 1):
        ln2sq[n] = sum(lnm[m] * lnm[n - m] for m in range(1, n))
    S12c = [Fraction(0)] + [ln2sq[n] / (2 * n) for n in range(1, nmax + 1)]             # S12 = (1/2) int ln^2(1 - t)/t

    def conv(u, v):
        return [Fraction(0)] + [sum(u[m] * v[n - m] for m in range(1, n)) for n in range(1, nmax + 1)]
    ref = {"L3": inv(3), "fL2": conv(lnm, inv(2)), "S12": S12c, "fS12": conv(lnm, S12c), "fL3": conv(lnm, inv(3))}
    bad = []
    for name in GS:
        A = coeff(name)
        for n in range(1, nmax + 1):
            if nh_eval(A, n) != ref[name][n]:
                bad.append((name, n))
                break
    # generating functions against mpmath at x = 0.4 e^{0.7 i}
    x0 = mp.mpf("0.4") * mp.exp(0.7j)
    th0 = (mp.log(-x0) / (2j))                                                          # x = -e^{2 i th}
    gerr = {}
    for name in GS:
        A = coeff(name)
        s = sum((mp.mpf(nh_eval(A, n).numerator) / nh_eval(A, n).denominator) * x0**n for n in range(1, 101))
        gerr[name] = abs(s - poly_g(name, th0))
    gok = all(e < mp.mpf(10) ** -30 for e in gerr.values())
    check("BT2", not bad and gok, f"a_n exact against explicit convolutions, n <= {nmax}: mismatches {bad}; generating functions at |x| = 0.4, 100 terms: " + ", ".join(f"{k} {mp.nstr(v, 2)}" for k, v in gerr.items()))
    # BT1: <(2 cos th)^b Re g> against the series formula
    t1 = time.time()
    res = []
    okb = True
    for name in GS:
        for bv in (2, 4, 6):
            lhs = mp.quad(lambda th: (2 * mp.cos(th)) ** bv * mp.re(poly_g(name, th)), [0, mp.pi / 4, mp.pi / 2])
            rhs = series_value(name, bv, 8)
            e = abs(lhs - rhs)
            res.append((name, bv, e))
            if e > mp.mpf(10) ** -30:                                                 # values are O(1); some are exactly 0 (a_n = 0 for n <= b/2)
                okb = False
    check("BT1", okb, "terminating series (b = 2, 4, 6) against quadrature, absolute errors: " + "; ".join(f"{n} b{b} {mp.nstr(e, 2)}" for n, b, e in res) + f" ({time.time() - t1:.0f} s)")
    # BT1 odd b: b = 1 (rational weights) to n = 3000 with a tail fit
    resodd = []
    okodd = True
    for name in GS:
        for bv in (1, 3):
            lhs = mp.quad(lambda th: (2 * mp.cos(th)) ** bv * mp.re(poly_g(name, th)), [0, mp.pi / 4, mp.pi / 2])
            an = a_float(name, 3000)
            r = mp.mpf(1)
            s = mp.mpf(0)
            parts = []
            for n in range(1, 3001):
                r = r * (n - 1 + (1 if MUTATE == "beta_sign" else -1) * mp.mpf(bv) / 2) / (n + mp.mpf(bv) / 2)
                s += an[n - 1] * r
                if n >= 400 and n % 200 == 0:
                    parts.append((n, s))
            val = mp.pi / 2 * Gnum(bv) * tail_fit(parts, bv + 1, 3, 3)
            e = abs(lhs - val)
            resodd.append((name, bv, e))
            if e > mp.mpf(10) ** -7:
                okodd = False
    check("BT1odd", okodd, "b = 1, 3 (series to n = 3000 and a tail fit) against quadrature, absolute errors: " + "; ".join(f"{n} b{b} {mp.nstr(e, 2)}" for n, b, e in resodd))
    # BETA: table against the system of #316 and against quadrature
    tab = beta_table(7)
    import order8_reduce_mv2 as mv
    mvtab = mv.beta_family(7)
    gens = mv.GENS
    bad = []
    for (nb, tj), val in tab.items():
        key = tuple([nb, tj] + [0] * (len(gens) - 2))
        ref_ = mvtab.get(key)
        if ref_ is None or sp.simplify(val - ref_.subs({mv.pi: pi_, mv.z3: z3, mv.z5: z5, mv.z7: z7})) != 0:
            bad.append((nb, tj))
    qd = []
    for nb, tj in [(5, 2), (4, 0), (5, 0), (3, 4), (3, 2), (2, 2)]:
        lhs = mp.quad(lambda th: mp.log(2 * mp.cos(th)) ** nb * th**tj, [0, mp.pi / 4, mp.pi / 2])
        rhs = num_of(tab[(nb, tj)])
        qd.append(digits(abs(lhs - rhs), abs(lhs)))
    check("BETA", not bad and min(qd) > 30, f"{len(tab)} moments against order8_reduce_mv2.beta_family: mismatches {bad}; against quadrature, digits: " + ", ".join(f"{d:.1f}" for d in qd))
    print(f"series part {time.time() - t0:.0f} s", flush=True)


# ============================================================ part MASTERS
def T_closed(VAL, name, i):
    """the Euler sum T_i(g) = sum_n a_n rho_i(n) as a sympy expression, and the list of MZVs"""
    M = nh_to_mzv(euler_nh(name, i))
    return poly_sympy(mzv_closed(VAL, M)), M


def mean_lt_re(VAL, name, j):
    """<lt^j Re g(-e^{2 i th})> = j! [b^j] (pi/2) G(b) sum_i (b/2)^i T_i, exact"""
    Gs = Gb_series(7)
    wg = GS[name]["wg"]
    tot = 0
    for i in range(1, j + 1):
        if wg + i > 7:
            raise ValueError("weight above 7")
        T, _ = T_closed(VAL, name, i)
        tot += sp.Rational(1, 2**i) * T * Gs.coeff(_b, j - i)
    return sp.expand(sp.factorial(j) * pi_ / 2 * tot)


def _pmul(u, v, order=4):
    out = [mp.mpf(0)] * (order + 1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                if i + j <= order:
                    out[i + j] += a * b
    return out


def direct_partials(name, nmax, checkpoints, order=4):
    """partial sums of the summand a_n * [beta^i](-beta)_n/(1 + beta)_n for i = 1 .. order at the checkpoints, from the definitions: a_n by the recurrences of the nested sums,
    the beta-series of the Pochhammer ratio by n successive multiplications (no harmonic-number expansion)"""
    an = a_float(name, nmax)
    r = [mp.mpf(1)] + [mp.mpf(0)] * order
    s = [mp.mpf(0)] * (order + 1)
    parts = {i: [] for i in range(1, order + 1)}
    for n in range(1, nmax + 1):
        nn = mp.mpf(n)
        num = [nn - 1, mp.mpf(1 if MUTATE == "beta_sign" else -1)] + [mp.mpf(0)] * (order - 1)
        den = [(-1) ** m / nn ** (m + 1) for m in range(order + 1)]
        r = _pmul(_pmul(r, num, order), den, order)
        for i in range(1, order + 1):
            s[i] += an[n - 1] * r[i]
        if n in checkpoints:
            for i in range(1, order + 1):
                parts[i].append((n, s[i]))
    return parts


def part_es():
    """ES: every Euler sum T_i(g) (weight wg + i <= 7): its MZV combination evaluated numerically against its closed form (reduction), and against the partial sums of the definition"""
    mp.mp.dps = DPS
    t0 = time.time()
    VAL = table()
    if VAL is None:
        check("ES", False, "no closed forms (the reduction is incomplete)")
        return
    zv = Z.zeta_numeric_consts(DPS)
    cps = set(range(300, 3001, 150))
    rows = []
    ok1 = ok2 = True
    for name in GS:
        wg = GS[name]["wg"]
        parts = direct_partials(name, 3000, cps)
        for i in range(1, 8 - wg):
            M = nh_to_mzv(euler_nh(name, i))
            closed = mzv_closed(VAL, M)
            cnum = closed.num(zv)
            nnum = sum(mp.mpf(v.numerator) / v.denominator * Z.mzv_numeric(c) for c, v in M.items())
            d1 = digits(cnum - nnum, abs(cnum))
            direct = tail_fit(parts[i], 1, 3, 4)
            d2 = digits(cnum - direct, abs(cnum))
            rows.append((name, i, wg + i, len(M), d1, d2))
            ok1 = ok1 and d1 >= 40
            ok2 = ok2 and d2 >= 7
            print(f"T[{name},{i}] (weight {wg + i}, {len(M)} MZVs) = {poly_sympy(closed)}", flush=True)
    check("ES", ok1 and ok2, "Euler sums, digits of (closed form vs evaluator) / (closed form vs partial sums to n = 3000 with a tail fit): " + "; ".join(f"{n}{i}: {a:.0f}/{b:.1f}" for n, i, w, m, a, b in rows) + f" ({time.time() - t0:.0f} s)")


_CTX = {}


def ctx():
    """the shared inputs of the masters parts: closed forms of the MZVs, the Beta moments, the exact system of #316 and its relation for <lt^2 C K2>"""
    if "VAL" in _CTX:
        return _CTX
    mp.mp.dps = DPS
    VAL = table()
    tab = beta_table(7)
    import order8_reduce_mv2 as mv
    known, free = mv.solve(7)
    sub = {mv.pi: pi_, mv.z3: z3, mv.z5: z5, mv.z7: z7}
    gens = mv.GENS

    def key(**kw):
        return tuple(kw.get(str(g), 0) for g in gens)

    def mvk(**kw):
        v = known.get(key(**kw))
        return None if v is None else sp.sympify(v).subs(sub)
    sym = {"lt4D3": free.get(key(lt=4, D3=1)), "lt4thC": free.get(key(lt=4, th=1, C=1)), "lt3thK2": free.get(key(lt=3, th=1, K2=1)), "lt4P12": free.get(key(lt=4, P12=1))}
    sub_free = {s: sp.Symbol("F_" + n) for n, s in sym.items() if s is not None}
    rel = sp.sympify(known[key(lt=2, C=1, K2=1)]).subs(sub).subs(sub_free)
    if MUTATE == "mv_coef":
        rel = rel + sp.Symbol("F_lt4D3") / 20
    _CTX.update(VAL=VAL, tab=tab, mvk=mvk, sym=sym, free=free, rel=rel)
    return _CTX


def part_quad():
    """ID, MVq: the generators' definitions against the polylogarithm forms, and the five masters by one-dimensional quadrature of their definitions through mpmath's
    polylogarithms (independent of the Euler sums and of #316's files); the relation for <lt^2 C K2> against them"""
    t0 = time.time()
    mp.mp.dps = 45
    th_ = mp.mpf("0.4"), mp.mpf("1.1")
    errs = []
    for th in th_:
        x = -mp.exp(2j * th)
        S = poly_g("S12", th)
        K2 = mp.quad(lambda p: mp.log(2 * mp.cos(p)) ** 2, [0, th])
        P12 = mp.zeta(3) / 8 - 2 * mp.quad(lambda p: p * mp.log(2 * mp.cos(p)), [0, th])
        errs += [abs(mp.im(S) - (K2 - th**3 / 3)), abs(mp.re(S) - P12),
                 abs(-mp.im(mp.polylog(2, x)) - mp.clsin(2, mp.pi - 2 * th)), abs(mp.re(mp.polylog(3, x)) + 3 * mp.zeta(3) / 4 - mp.clcos(3, mp.pi - 2 * th) - 3 * mp.zeta(3) / 4)]
    check("ID", max(errs) < mp.mpf(10) ** -35, f"Im S12(-e^(2 i th)) = K2 - th^3/3, Re S12 = zeta(3)/8 - 2 int ph lt, C = -Im Li2, D3 = Re Li3 + 3 zeta(3)/4 at th = 0.4, 1.1: worst error {mp.nstr(max(errs), 3)}")

    def parts(th):
        x = -mp.exp(2j * th)
        lt = mp.log(2 * mp.cos(th))
        C = -mp.im(mp.polylog(2, x))
        D3 = mp.re(mp.polylog(3, x)) + 3 * mp.zeta(3) / 4
        S = poly_g("S12", th)
        return lt, C, D3, mp.re(S), mp.im(S) + th**3 / 3
    defs = {"lt4D3": lambda th: (lambda p: p[0] ** 4 * p[2])(parts(th)), "lt4thC": lambda th: (lambda p: p[0] ** 4 * th * p[1])(parts(th)),
            "lt3thK2": lambda th: (lambda p: p[0] ** 3 * th * p[4])(parts(th)), "lt4P12": lambda th: (lambda p: p[0] ** 4 * p[3])(parts(th)),
            "lt2CK2": lambda th: (lambda p: p[0] ** 2 * p[1] * p[4])(parts(th))}
    Q = {}
    for k, f in defs.items():
        Q[k] = mp.quad(f, [0, mp.pi / 4, mp.pi / 2])
        print(f"QUAD <{k}> = {mp.nstr(Q[k], 40)}", flush=True)
    _CTX["QUAD"] = Q
    C = ctx()
    rel = C["rel"]
    F = {n: sp.Symbol("F_" + n) for n in ("lt4D3", "lt4thC", "lt3thK2", "lt4P12")}
    rhs = num_of(rel.subs({F[n]: sp.Float(str(Q[n]), 45) for n in F}), 45)
    err = abs(rhs - Q["lt2CK2"])
    check("MVq", err < mp.mpf(10) ** -30, f"<lt^2 C K2> from the exact relation and the four quadrature values against its own quadrature: error {mp.nstr(err, 3)}")
    print(f"quad part {time.time() - t0:.0f} s", flush=True)


def part_low():
    """MV and LOW: the exact system of #316, and the orders j <= 3 of the same code against it (planted truth, declared before the weight-7 orders)"""
    t0 = time.time()
    C = ctx()
    VAL, tab, mvk, sym, free, rel = C["VAL"], C["tab"], C["mvk"], C["sym"], C["free"], C["rel"]
    if VAL is None:
        check("MV", len(free) == 4 and all(v is not None for v in sym.values()), "the exact system re-solved")
        check("LOW", False, "no closed forms (the reduction is incomplete)")
        return
    bm = lambda n, j: tab.get((n, j), sp.Integer(0))                                                         # noqa: E731
    lt_mean = lambda n: bm(n, 0)                                                         # noqa: E731
    ok_free = all(v is not None for v in sym.values()) and len(free) == 4
    check("MV", ok_free, "exact system of #316 re-solved: free masters " + str([n for n, v in sym.items() if v is not None]) + f"; <lt^2 C K2> = {rel}")
    badl, nl = [], 0
    A3 = -sp.Rational(3, 4) * z3

    def cmp(name, v, r):
        nonlocal nl
        nl += 1
        if r is None or sp.expand(v - r) != 0:
            badl.append(name)
    for j in (1, 2, 3):
        cmp(f"<lt^{j}D3>", mean_lt_re(VAL, "L3", j) - A3 * lt_mean(j), mvk(lt=j, D3=1))                                  # D3 = Re L3 - A3
        cmp(f"<lt^{j}thC>", mean_lt_re(VAL, "fL2", j) - bm(j + 1, 2) + pi_**2 / 12 * lt_mean(j + 1), mvk(lt=j, th=1, C=1))
        cmp(f"<lt^{j}P12>", mean_lt_re(VAL, "S12", j), mvk(lt=j, P12=1))
    for j in (1, 2):
        cmp(f"<lt^{j}thK2>", mean_lt_re(VAL, "S12", j + 1) + bm(j, 4) / 3 - mean_lt_re(VAL, "fS12", j), mvk(lt=j, th=1, K2=1))
    cmp("<thK2>", mean_lt_re(VAL, "S12", 1) + bm(0, 4) / 3, mvk(th=1, K2=1))
    for j in (2, 3):                                                                       # <lt^j D3> from f Li3 at b^(j-1)
        cmp(f"<lt^{j}D3> via fL3", mean_lt_re(VAL, "fL3", j - 1) + (-A3) * lt_mean(j) + sp.Rational(2, 3) * bm(j - 1, 4) - pi_**2 / 6 * bm(j - 1, 2), mvk(lt=j, D3=1))
    check("LOW", not badl, f"{nl} masters of weight <= 6 from the Euler sums against the exact system of #316 (no free master below weight 7): mismatches {badl}")
    print(f"low part {time.time() - t0:.0f} s", flush=True)


def part_w7(out=None):
    """the four masters of weight 7 (and <lt^4 P12>) from the Euler sums; XR; then F (only after every other check of this run passed, or under --mutate)"""
    t0 = time.time()
    C = ctx()
    VAL, tab, rel = C["VAL"], C["tab"], C["rel"]
    if VAL is None:
        for cid in ("QD", "XR"):
            check(cid, False, "no closed forms (the reduction is incomplete)")
        return None
    bm = lambda n, j: tab.get((n, j), sp.Integer(0))                                                         # noqa: E731
    lt_mean = lambda n: bm(n, 0)                                                         # noqa: E731
    A3 = -sp.Rational(3, 4) * z3
    m_D3 = sp.expand(mean_lt_re(VAL, "L3", 4) - A3 * lt_mean(4))
    m_thC = sp.expand(mean_lt_re(VAL, "fL2", 4) - bm(5, 2) + pi_**2 / 12 * lt_mean(5))
    m_P12 = sp.expand(mean_lt_re(VAL, "S12", 4))
    third = bm(3, 4) / 3 if MUTATE != "assemble_third" else 0
    m_thK2 = sp.expand(m_P12 + third - mean_lt_re(VAL, "fS12", 3))
    F = {n: sp.Symbol("F_" + n) for n in ("lt4D3", "lt4thC", "lt3thK2", "lt4P12")}
    m_CK2 = sp.expand(rel.subs({F["lt4D3"]: m_D3, F["lt4thC"]: m_thC, F["lt3thK2"]: m_thK2, F["lt4P12"]: m_P12}))
    Q = _CTX.get("QUAD")
    if Q is not None:
        with mp.workdps(45):
            qd = {k: digits(num_of({"lt4D3": m_D3, "lt4thC": m_thC, "lt3thK2": m_thK2, "lt2CK2": m_CK2, "lt4P12": m_P12}[k], 45) - Q[k], abs(Q[k])) for k in Q}
        check("QD", min(qd.values()) >= 30, "the derived masters against the quadrature of their definitions through polylogarithms (not #316's files), digits: " + ", ".join(f"{k} {v:.1f}" for k, v in qd.items()))
    xr = sp.expand(mean_lt_re(VAL, "fL3", 3) + (-A3) * lt_mean(4) + sp.Rational(2, 3) * bm(3, 4) - pi_**2 / 6 * bm(3, 2))
    check("XR", sp.expand(xr - m_D3) == 0, f"<lt^4 D3> from f Li3 at b^3 minus <lt^4 D3> from Li3 at b^4 = {sp.expand(xr - m_D3)}")
    masters = {"lt4D3": m_D3, "lt4thC": m_thC, "lt3thK2": m_thK2, "lt2CK2": m_CK2, "lt4P12": m_P12}
    for k, v in masters.items():
        print(f"DERIVED <{k}> = {sp.factor(v)}", flush=True)
    if out:
        json.dump({k: str(v) for k, v in masters.items()}, open(out, "w"), indent=1)
    print(f"w7 part {time.time() - t0:.0f} s", flush=True)
    return masters


def part_final(masters):
    """F: the comparison with #316 (read from its raw folder), made last"""
    earlier = [c for c, ok, _ in RESULTS if not ok]
    if earlier and MUTATE is None:
        check("F", False, f"not made: earlier checks failed {earlier}")
        return
    NAMES = ["lt", "u", "ui", "th", "C", "D3", "K2", "K3", "N2", "D4", "N3"]

    def k316(**kw):
        return ",".join(str(kw.get(n, 0)) for n in NAMES)
    ident = json.load(open(os.path.join(RAW316, "masters_119_ident.json")))
    quad = json.load(open(os.path.join(RAW316, "masters_119.json")))
    targets = {"lt4D3": k316(lt=4, D3=1), "lt4thC": k316(lt=4, th=1, C=1), "lt3thK2": k316(lt=3, th=1, K2=1), "lt2CK2": k316(lt=2, C=1, K2=1)}
    allok = True
    for name, k in targets.items():
        ent = ident[k]
        idv = 0
        for bkey, cf in ent["coef"].items():
            a, bb, cc, dd = eval(bkey)
            idv += sp.Rational(cf, ent["den"]) * pi_ ** (2 * a) * z3**bb * z5**cc * z7**dd
        idv = sp.expand(pi_ * idv)
        exact = sp.expand(masters[name] - idv) == 0
        with mp.workdps(140):                                                          # the quadrature strings are parsed at the working precision
            dv = num_of(masters[name], 140)
            qv = mp.mpf(quad[k])
            dg = digits(dv - qv, abs(qv))
        allok = allok and exact and dg >= 100
        print(f"F {name}: exact equal to #316's identified closed form: {exact}; derived value against the 119-digit quadrature: {dg:.1f} digits", flush=True)
    check("F", allok, "the four derived masters against #316's identified closed forms (exact) and quadrature (digits above)")


def main():
    global MUTATE
    args = sys.argv[1:]
    parts = [a for a in args if not a.startswith("--")]
    kv = dict(a[2:].split("=", 1) for a in args if a.startswith("--") and "=" in a)
    MUTATE = kv.get("mutate")
    Z.MUTATE = MUTATE
    if not parts:
        parts = ["mzv", "series", "masters", "table"]   # masters = es, quad, low, w7, final (final last)
    print(f"order8_masters.py {' '.join(args)}  mutate={MUTATE}", flush=True)
    if "mzv" in parts:
        part_mzv()
    if "series" in parts:
        part_series()
    if "es" in parts or "masters" in parts:
        part_es()
    if "quad" in parts or "masters" in parts:
        part_quad()
    if "low" in parts or "masters" in parts:
        part_low()
    if "w7" in parts or "masters" in parts:
        masters = part_w7(kv.get("out"))
        if "final" in parts or "masters" in parts:
            if masters is None:
                check("F", False, "no derived masters (the reduction is incomplete)")
            else:
                part_final(masters)
    if "table" in parts:
        dump_table()
    fails = [c for c, ok, _ in RESULTS if not ok]
    print("SUMMARY", "FAIL: " + ",".join(fails) if fails else "all checks pass", flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
