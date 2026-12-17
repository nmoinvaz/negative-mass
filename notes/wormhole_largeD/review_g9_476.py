#!/usr/bin/env python3
"""#476: a second reduction of the order-k matching integral G_k (k = 9 is G_9) to u-free monomials.

Written from README.md's order equations (E0), #264's two lemmas and the statement of the method in
omega6_reduction.md. It shares no code with order9_reduce*.py, omega7_g9*.py or order8_reduce*.py.

Ring: polynomials in the functions u = tan(theta) (negative powers allowed), th = theta, lt = ln(2 cos theta),
C = Cl2(pi-2theta), D3 = 2 int C, K2 = int lt^2, K3 = int lt^3, N2 = int K2, N3 = int K3, further cumulative
generators when a primitive needs them, the formal order functions Y_m, L_m, and constants (ln 2, pi, zeta values,
Omega_i, end values) that the derivation d/dtheta kills.  Every step of the chain is an exact identity in this
differential ring (the old integrand minus the new one equals d/dtheta of a boundary expression).
"""
import sys, os, time, itertools
from fractions import Fraction as Fr
from functools import lru_cache

# ---------------------------------------------------------------- variables
FUN = ['u', 'th', 'lt', 'C', 'D3', 'K2', 'K3', 'N2', 'N3', 'D4'] + ['G%d' % i for i in range(10)]
FUN += ['Y%d' % i for i in range(11)] + ['L%d' % i for i in range(11)]
CON = ['q', 'pi', 'z3', 'z5', 'z7', 'Om6', 'Om7', 'Om8', 'Om9', 'w', 'o', 'Lx', 'Jk2', 'Jk3', 'Jn2', 'Jn3', 'Jd4',
       'z53'] + ['J%d' % i for i in range(10)]
ID = {}
for i, n in enumerate(FUN):
    ID[n] = i
for i, n in enumerate(CON):
    ID[n] = 100 + i
NAME = {v: k for k, v in ID.items()}
CONST_MIN = 100


@lru_cache(maxsize=None)
def mmul(a, b):
    d = dict(a)
    for v, e in b:
        x = d.get(v, 0) + e
        if x:
            d[v] = x
        else:
            d.pop(v, None)
    return tuple(sorted(d.items()))


def mono(**kw):
    return tuple(sorted((ID[k], e) for k, e in kw.items() if e))


ONE = ()


class P(dict):
    """polynomial: {monomial: Fraction}"""
    pass


def padd(a, b, s=1):
    r = P(a)
    for m, c in b.items():
        x = r.get(m, 0) + s * c
        if x:
            r[m] = x
        else:
            r.pop(m, None)
    return r


def pscale(a, s):
    if s == 0:
        return P()
    return P({m: c * s for m, c in a.items()})


def pmul(a, b):
    r = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = mmul(m1, m2)
            x = r.get(m, 0) + c1 * c2
            if x:
                r[m] = x
            else:
                r.pop(m)
    return P(r)


def ppow(a, n):
    r = P({ONE: Fr(1)})
    for _ in range(n):
        r = pmul(r, a)
    return r


def V(name, e=1, c=1):
    return P({((ID[name], e),): Fr(c)})


def K(c):
    return P({ONE: Fr(c)}) if c else P()


def psum(*ps):
    r = P()
    for p in ps:
        r = padd(r, p)
    return r


# ---------------------------------------------------------------- derivation d/dtheta
MUT = set()
ELL = padd(V('lt'), V('q'), -1)          # ell = ln cos theta = lt - ln 2
LL = pscale(ELL, -2)                      # l = ln R = -2 ell
DER = {}
DER['u'] = padd(K(1), V('u', 2))
DER['th'] = K(1)
DER['lt'] = pscale(V('u'), -1)
DER['C'] = pscale(V('lt'), 2)
DER['D3'] = pscale(V('C'), 2)
DER['K2'] = V('lt', 2)
DER['K3'] = V('lt', 3)
DER['N2'] = V('K2')
DER['N3'] = V('K3')
DER['D4'] = pscale(V('D3'), 2)
GENERIC_DEF = {}   # extra generator: name -> (derivative poly)


def set_generator(name, dpoly):
    DER[name] = dpoly
    GENERIC_DEF[name] = dpoly
    _dmono.cache_clear()


OMEGA = {}  # i -> poly of constants (set by set_omegas)
SYMBOLIC_Y = True
_cm_cache = {}


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def cm_pair(m):
    """c_m = A_m + S*B_m, A_m, B_m polynomials (S = u^2/(1+u^2) kept symbolic).
    c_m = sum_{i<m} Om_i l^{m-1-i}/(m-1-i)! + (1 - (-1)^m/2) l^m/m! - S (-l)^{m-1}/(m-1)!"""
    if m in _cm_cache:
        return _cm_cache[m]
    A = P()
    for i in range(m):
        A = padd(A, pscale(pmul(OMEGA[i], ppow(LL, m - 1 - i)), Fr(1, fact(m - 1 - i))))
    coef = Fr(1) - Fr((-1) ** m, 2)
    A = padd(A, pscale(ppow(LL, m), coef / fact(m)))
    B = pscale(ppow(pscale(LL, -1), m - 1), Fr(-1, fact(m - 1)))
    if 'cm_sign' in MUT:
        B = pscale(B, -1)
    _cm_cache[m] = (A, B)
    return A, B


UIN = V('u', -1)
U1 = V('u')
INVS = padd(K(1), V('u', -2))      # 1/S = 1 + u^-2


def c_over_S(m):
    A, B = cm_pair(m)
    return padd(pmul(A, INVS), B)


def c_times_cosec(m):
    """c_m (1+u^2)/u = A (u^-1 + u) + u B"""
    A, B = cm_pair(m)
    return padd(pmul(A, padd(UIN, U1)), pmul(B, U1))


def sigma_over_S(m, Ypoly=lambda j: V('Y%d' % j)):
    r = P()
    for j in range(m):
        r = padd(r, pmul(Ypoly(j), c_over_S(m - j)))
    return r


def sigma_cosec(m):
    r = P()
    for j in range(m):
        r = padd(r, pmul(V('Y%d' % j), c_times_cosec(m - j)))
    return r


def F_poly(m):
    """F_m = sum_{j<=m} L_{m-j} l^j/j!"""
    r = P()
    for j in range(m + 1):
        r = padd(r, pscale(pmul(V('L%d' % (m - j)), ppow(LL, j)), Fr(1, fact(j))))
    return r


def setup_formal(k):
    """derivative of the formal order functions Y_m, L_m, m <= k (needs OMEGA up to k-1)"""
    _dmono.cache_clear()
    DER['Y0'] = P()
    for m in range(1, k + 1):
        DER['Y%d' % m] = pscale(pmul(U1, F_poly(m - 1)), 2)
    for m in range(0, k + 1):
        # L_m' = (2 h_m + L_m)(1+u^2)/u,  h_m = S L_{m-1} + sigma_m + Y_m/2
        r = P()
        if m >= 1:
            r = padd(r, pscale(pmul(U1, V('L%d' % (m - 1))), 2))
        r = padd(r, pscale(sigma_cosec(m), 2))
        r = padd(r, pmul(padd(V('Y%d' % m), V('L%d' % m)), padd(UIN, U1)))
        DER['L%d' % m] = r


@lru_cache(maxsize=None)
def _dmono(fm):
    """derivative of a functional monomial (no constants)"""
    r = P()
    for idx, (v, e) in enumerate(fm):
        rest = fm[:idx] + ((v, e - 1),) + fm[idx + 1:] if e != 1 else fm[:idx] + fm[idx + 1:]
        rest = tuple(x for x in rest if x[1] != 0)
        dv = DER[NAME[v]]
        r = padd(r, pscale(pmul(P({rest: Fr(1)}), dv), e))
    return r


def deriv(a):
    r = P()
    for m, c in a.items():
        k = 0
        while k < len(m) and m[k][0] < CONST_MIN:
            k += 1
        fm, cm = m[:k], m[k:]
        if not fm:
            continue
        d = _dmono(fm)
        if cm:
            d = pmul(d, P({cm: Fr(1)}))
        r = padd(r, pscale(d, c))
    return r


def pstr(a, maxterms=30):
    if not a:
        return '0'
    out = []
    for m, c in sorted(a.items(), key=lambda t: str(t[0]))[:maxterms]:
        out.append('%s*%s' % (c, '*'.join('%s^%d' % (NAME[v], e) for v, e in m) or '1'))
    return ' + '.join(out) + (' ...' if len(a) > maxterms else '')


def coeff_of(a, var):
    """split a = c0 + c1*var (linear in var): returns c1 with the var removed; asserts linearity"""
    vid = ID[var]
    r = P()
    for m, c in a.items():
        for v, e in m:
            if v == vid:
                assert e == 1, 'not linear in %s' % var
                r[tuple(x for x in m if x[0] != vid)] = c
    return r


def without(a, names):
    ids = {ID[n] for n in names}
    return P({m: c for m, c in a.items() if not any(v in ids for v, _ in m)})


# ---------------------------------------------------------------- closed forms of Omega_0 .. Omega_6 (inputs)
def _poly_from(terms):
    """terms: list of (coef, {var: exp})"""
    r = P()
    for c, d in terms:
        m = tuple(sorted((ID[k], e) for k, e in d.items() if e))
        r = padd(r, P({m: Fr(c)}))
    return r


OM_CLOSED = {
    0: [(-4, dict(q=1))],
    1: [(Fr(2, 3), dict(pi=2)), (8, dict(q=2))],
    2: [(80, dict(z3=1)), (Fr(-8, 3), dict(pi=2, q=1)), (Fr(-32, 3), dict(q=3))],
    3: [(Fr(22, 45), dict(pi=4)), (Fr(16, 3), dict(pi=2, q=2)), (Fr(32, 3), dict(q=4)), (-320, dict(z3=1, q=1)),
        (-384, dict(z3=1))],
    4: [(-10432, dict(z5=1)), (-160, dict(pi=2, z3=1)), (640, dict(z3=1, q=2)), (Fr(-64, 9), dict(pi=2, q=3)),
        (Fr(-88, 45), dict(pi=4, q=1)), (Fr(-128, 15), dict(q=5)), (Fr(-2432, 45), dict(pi=4)),
        (1536, dict(z3=1, q=1)), (3072, dict(z3=1))],
    5: [(Fr(256, 45), dict(q=6)), (Fr(64, 9), dict(pi=2, q=4)), (Fr(-2560, 3), dict(z3=1, q=3)),
        (Fr(176, 45), dict(pi=4, q=2)), (-3072, dict(z3=1, q=2)), (640, dict(pi=2, z3=1, q=1)),
        (Fr(9728, 45), dict(pi=4, q=1)), (-12288, dict(z3=1, q=1)), (41728, dict(z5=1, q=1)),
        (Fr(-38812, 315), dict(pi=6)), (3200, dict(z3=2)), (Fr(-256, 3), dict(pi=2, z3=1)), (74240, dict(z5=1)),
        (Fr(39424, 45), dict(pi=4)), (-36864, dict(z3=1))],
    6: [(Fr(155248, 315), dict(pi=6, q=1)), (Fr(7656704, 2835), dict(pi=6)), (Fr(-704, 135), dict(pi=4, q=3)),
        (Fr(-19456, 45), dict(pi=4, q=2)), (Fr(-157696, 45), dict(pi=4, q=1)), (Fr(328672, 45), dict(pi=4, z3=1)),
        (Fr(-74752, 5), dict(pi=4)), (Fr(-256, 45), dict(pi=2, q=5)), (-1280, dict(pi=2, z3=1, q=2)),
        (Fr(1024, 3), dict(pi=2, z3=1, q=1)), (30720, dict(pi=2, z3=1)), (-2176, dict(pi=2, z5=1)),
        (Fr(-1024, 315), dict(q=7)), (Fr(2560, 3), dict(z3=1, q=4)), (4096, dict(z3=1, q=3)),
        (24576, dict(z3=1, q=2)), (-83456, dict(z5=1, q=2)), (-12800, dict(z3=2, q=1)), (147456, dict(z3=1, q=1)),
        (-296960, dict(z5=1, q=1)), (36864, dict(z3=2)), (565248, dict(z3=1)), (-307200, dict(z5=1)),
        (974336, dict(z7=1))],
}
OM_CF = {i: _poly_from(t) for i, t in OM_CLOSED.items()}


def set_omegas(k, closed_upto=None):
    """Omega_i closed for i <= k-3, symbol w for Omega_{k-2}, o for Omega_{k-1}"""
    OMEGA.clear()
    _cm_cache.clear()
    for i in range(k + 1):
        if i <= k - 3:
            OMEGA[i] = OM_CF[i]
        elif i == k - 2:
            OMEGA[i] = V('w')
        else:
            OMEGA[i] = V('o')


# ---------------------------------------------------------------- series at the two ends
NMAX = 16


class Ser(dict):
    """Laurent series {n: P} in x, truncated above NMAX; coefficients are polynomials in the constants"""


def sadd(a, b, s=1):
    r = Ser(a)
    for n, p in b.items():
        x = padd(r.get(n, P()), p, s)
        if x:
            r[n] = x
        else:
            r.pop(n, None)
    return r


def sscale(a, c):
    return Ser({n: pscale(p, c) for n, p in a.items()}) if c else Ser()


def smul(a, b):
    r = {}
    for n1, p1 in a.items():
        for n2, p2 in b.items():
            n = n1 + n2
            if n > NMAX:
                continue
            r[n] = padd(r.get(n, P()), pmul(p1, p2))
    return Ser({n: p for n, p in r.items() if p})


def sconst(p, n=0):
    return Ser({n: P(p)}) if p else Ser()


def sint0(a):
    """int_0^x of a series (powers n >= 0, Lx = ln x allowed); constant of integration zero"""
    r = Ser()
    lx = ID['Lx']
    for n, p in a.items():
        assert n >= 0, 'integral of x^%d' % n
        for m, c in p.items():
            k = dict(m).get(lx, 0)
            base = tuple((v, e) for v, e in m if v != lx)
            for j in range(k + 1):
                # int_0^x s^n ln^k s ds = x^(n+1) sum_j (-1)^j k!/(k-j)! ln^(k-j) x /(n+1)^(j+1)
                co = c * Fr((-1) ** j * fact(k), fact(k - j)) / Fr(n + 1) ** (j + 1)
                mm = tuple(sorted(base + (((lx, k - j),) if k - j else ())))
                if n + 1 <= NMAX:
                    r = sadd(r, Ser({n + 1: P({mm: co})}))
    return r


ONE_S = Ser({0: P({ONE: Fr(1)})})


def tan_series(N=NMAX + 12):
    t = [Fr(0)] * (N + 1)
    for n in range(1, N + 1, 2):
        s = Fr(1) if n == 1 else Fr(0)
        for i in range(1, n - 1):
            s += t[i] * t[n - 1 - i]
        t[n] = s / n
    return t


TAN = tan_series()


def ser_from(fr_list, shift=0):
    return Ser({n + shift: P({ONE: c}) for n, c in enumerate(fr_list) if c and n + shift <= NMAX})


def cot_coeffs(tan_list):
    """cot x = x^-1 * sum b_n x^n"""
    N = len(tan_list) - 1
    a = [tan_list[n + 1] for n in range(N)]
    b = [Fr(0)] * N
    b[0] = Fr(1)
    for n in range(1, N):
        b[n] = -sum(a[i] * b[n - i] for i in range(1, n + 1))
    return b


COT = cot_coeffs(TAN)
COT_S = Ser({n - 1: P({ONE: c}) for n, c in enumerate(COT) if c and n - 1 <= NMAX})


def end_series_zero():
    S = {}
    S['th'] = Ser({1: P({ONE: Fr(1)})})
    tan = ser_from(TAN)
    S['u'] = tan
    S['u-1'] = COT_S
    S['lt'] = sadd(sconst(V('q')), sint0(sscale(tan, -1)))
    S['C'] = sint0(sscale(S['lt'], 2))
    S['D3'] = sint0(sscale(S['C'], 2))
    S['K2'] = sint0(smul(S['lt'], S['lt']))
    S['K3'] = sint0(smul(S['lt'], smul(S['lt'], S['lt'])))
    S['N2'] = sint0(S['K2'])
    S['N3'] = sint0(S['K3'])
    S['D4'] = sint0(sscale(S['D3'], 2))
    return S


def end_series_half_pi():
    S = {}
    S['th'] = Ser({0: pscale(V('pi'), Fr(1, 2)), 1: P({ONE: Fr(-1)})})
    S['u'] = COT_S
    S['u-1'] = ser_from(TAN)
    cm = Ser({n: p for n, p in COT_S.items() if n != -1})          # cot x - 1/x
    S['lt'] = sadd(sadd(sconst(V('q')), sconst(V('Lx'))), sint0(cm))
    S['C'] = sscale(sint0(S['lt']), -2)
    S['D3'] = sadd(sconst(pscale(V('z3'), Fr(7, 4))), sscale(sint0(S['C']), -2))
    S['K2'] = sadd(sconst(V('Jk2')), sscale(sint0(smul(S['lt'], S['lt'])), -1))
    S['K3'] = sadd(sconst(V('Jk3')), sscale(sint0(smul(S['lt'], smul(S['lt'], S['lt']))), -1))
    S['N2'] = sadd(sconst(V('Jn2')), sscale(sint0(S['K2']), -1))
    S['N3'] = sadd(sconst(V('Jn3')), sscale(sint0(S['K3']), -1))
    S['D4'] = sadd(sconst(V('Jd4')), sscale(sint0(S['D3']), -2))
    return S


_ES = {}
_pw = {}


def end_series(which):
    if which not in _ES:
        _ES[which] = end_series_zero() if which == 0 else end_series_half_pi()
    return _ES[which]


def eval_gen_series(which, name):
    S = end_series(which)
    if name in S:
        return S[name]
    if name.startswith('G'):
        i = int(name[1:])
        d = ser_of_poly(which, GENERIC_DEF[name])
        S[name] = sint0(d) if which == 0 else sadd(sconst(V('J%d' % i)), sscale(sint0(d), -1))
        return S[name]
    raise KeyError(name)


def ser_pow(which, name, e):
    key = (which, name, e)
    if key not in _pw:
        base, ee = (eval_gen_series(which, 'u-1'), -e) if (name == 'u' and e < 0) else (eval_gen_series(which, name), e)
        r = ONE_S
        for _ in range(ee):
            r = smul(r, base)
        _pw[key] = r
    return _pw[key]


def ser_of_poly(which, p):
    r = Ser()
    for m, c in p.items():
        s = ONE_S
        cm = []
        for v, e in m:
            if v >= CONST_MIN:
                cm.append((v, e))
            else:
                s = smul(s, ser_pow(which, NAME[v], e))
        cp = P({tuple(cm): c})
        r = sadd(r, Ser({n: pmul(cp, pp) for n, pp in s.items()}))
    return Ser({n: p2 for n, p2 in r.items() if p2})


def finite_part(which, p, strict=True, div_ok=False):
    """x^0 coefficient at an end; raises when a negative power (or, if strict, a logarithm) survives.
    div_ok: the finite part of a divergent expansion (negative powers and logs dropped)"""
    s = ser_of_poly(which, p)
    bad = {n: v for n, v in s.items() if n < 0}
    if bad and not div_ok:
        raise ValueError('divergent at end %d: %s' % (which, {n: pstr(v, 4) for n, v in list(bad.items())[:3]}))
    c0 = s.get(0, P())
    lx = ID['Lx']
    fp = P({m: c for m, c in c0.items() if not any(v == lx for v, _ in m)})
    if strict and not div_ok and len(fp) != len(c0):
        raise ValueError('log at end %d: %s' % (which, pstr(P({m: c for m, c in c0.items() if m not in fp}), 4)))
    return fp


# ---------------------------------------------------------------- integration: peeling and the u-free solve
WT = {'th': 1, 'lt': 1, 'C': 2, 'D3': 3, 'K2': 3, 'K3': 4, 'N2': 4, 'N3': 5, 'D4': 4}
for _i in range(10):
    WT['G%d' % _i] = 5


def gen_weight(m):
    return sum(WT.get(NAME[v], 0) * e for v, e in m if v < CONST_MIN)


def split_u(m):
    """(u exponent, other functional part, constant part)"""
    e = 0
    fp, cp = [], []
    for v, x in m:
        if v == ID['u']:
            e = x
        elif v < CONST_MIN:
            fp.append((v, x))
        else:
            cp.append((v, x))
    return e, tuple(fp), tuple(cp)


def deg_of(fp, name):
    for v, x in fp:
        if v == ID[name]:
            return x
    return 0


def peel(T, record=None):
    """T = F' + R with R having only u^0 and u^-1 terms; returns (F, R).
    Order: u^e (e >= 2, highest e then highest lt power), u^e (e <= -2, most negative first), then u^1.
    record: optional list that receives (kind, e, F_step) for every integration by parts."""
    F = P()
    T = P(T)
    while True:
        best = None
        for m, c in T.items():
            e, fp, cp = split_u(m)
            if e >= 2:
                key = (3, e, deg_of(fp, 'lt'))
            elif e <= -2:
                key = (2, -e, 0)
            elif e == 1:
                key = (1, 0, 0)
            else:
                continue
            if best is None or key > best[0]:
                best = (key, m, c)
        if best is None:
            return F, T
        key, m, c = best
        e, fp, cp = split_u(m)
        M = P({fp + cp: Fr(1)})
        if e >= 2:
            Fs = pscale(pmul(V('u', e - 1), M), c / (e - 1))
        elif e <= -2:
            n = -e
            Fs = pscale(pmul(V('u', -(n - 1)), M), -c / (n - 1))
        else:
            a = deg_of(fp, 'lt')
            Mr = P({tuple(x for x in fp if x[0] != ID['lt']) + cp: Fr(1)})
            Fs = pscale(pmul(V('lt', a + 1), Mr), -c / (a + 1))
        F = padd(F, Fs)
        T = padd(T, deriv(Fs), -1)
        if record is not None:
            record.append((e, Fs))


# -- u-free, lt-free primitives: echelon form of the images delta(F_i)
_ORDER = ['N3', 'N2', 'D4', 'K3', 'K2', 'D3', 'C', 'th', 'lt'] + ['G%d' % i for i in range(10)]


def okey(fm):
    """monomial order: lexicographic over the higher generators first"""
    d = dict(fm)
    return tuple(d.get(ID[n], 0) for n in (['G%d' % i for i in range(9, -1, -1)] + _ORDER[:-10]))


_PIV = {}      # leading functional monomial -> (image poly (fm->Fr), F poly (fm->Fr))
_PIV_W = [0]
_GENS_SOLVE = ['th', 'C', 'D3', 'K2', 'K3', 'N2', 'N3', 'D4']


def _candidates(w):
    """lt-free, u-free monomials of generator weight exactly w"""
    gens = [g for g in _GENS_SOLVE + [n for n in GENERIC_DEF]]
    out = []

    def rec(i, rem, cur):
        if rem == 0:
            out.append(tuple(sorted(cur)))
            return
        if i == len(gens):
            return
        g = gens[i]
        wg = WT[g]
        e = 0
        while e * wg <= rem:
            rec(i + 1, rem - e * wg, cur + ([(ID[g], e)] if e else []))
            e += 1

    rec(0, w, [])
    return out


def _delta(fm):
    """u^0, lt-containing derivative of an lt-free u-free monomial (no u appears)"""
    return deriv(P({fm: Fr(1)}))


def extend_pivots(W):
    for w in range(_PIV_W[0] + 1, W + 2):
        for fm in _candidates(w):
            img = _delta(fm)
            assert all(split_u(m)[0] == 0 for m in img), 'u in the image of an lt-free monomial'
            img = P({split_u(m)[1] + split_u(m)[2]: c for m, c in img.items()})
            Fp = P({fm: Fr(1)})
            img, Fp = _reduce_vec(img, Fp)
            if img:
                lead = max(img, key=lambda m: okey(m))
                c = img[lead]
                _PIV[lead] = (pscale(img, 1 / c), pscale(Fp, 1 / c))
        _PIV_W[0] = w


def _reduce_vec(img, Fp):
    img = P(img)
    Fp = P(Fp)
    while True:
        hit = None
        for m in img:
            if m in _PIV and (hit is None or okey(m) > okey(hit)):
                hit = m
        if hit is None:
            return img, Fp
        c = img[hit]
        pi_img, pi_F = _PIV[hit]
        img = padd(img, pi_img, -c)
        Fp = padd(Fp, pi_F, -c)


def solve_ufree(R0):
    """R0: u-free polynomial (functional part with constants). Find lt-free F with F' = R0 - leftover.
    Returns (F, leftover)."""
    if not R0:
        return P(), P()
    # group by constant part
    W = max(gen_weight(split_u(m)[1]) for m in R0)
    extend_pivots(W)
    byconst = {}
    for m, c in R0.items():
        e, fp, cp = split_u(m)
        byconst.setdefault(cp, P())[fp] = c
    F = P()
    left = P()
    for cp, poly in byconst.items():
        rem, Fp = _reduce_vec(poly, P())
        # the vector reduction subtracts multiples of pivot images and accumulates F: poly = (sum F_i') + rem
        # with Fp = -(accumulated), so F = -Fp
        for m, c in Fp.items():
            F[m + cp if False else tuple(sorted(m + cp))] = -c
        for m, c in rem.items():
            left[tuple(sorted(m + cp))] = c
    return P({m: c for m, c in F.items() if c}), left


AUTOGEN = [True]
GEN_BY_FM = {}


def new_generator(fm):
    """a generator G with G' = (the functional monomial fm); weight = weight of fm + 1"""
    if fm in GEN_BY_FM:
        return GEN_BY_FM[fm]
    i = len(GEN_BY_FM)
    assert i < 10, 'out of generator slots'
    name = 'G%d' % i
    set_generator(name, P({fm: Fr(1)}))
    GEN_BY_FM[fm] = name
    WT[name] = gen_weight(fm) + 1
    _PIV.clear()
    _PIV_W[0] = 0
    _pw.clear()
    for w in (0, 1):
        _ES.get(w, {}).pop(name, None)
    return name


def integrate(T, allow_leftover=False):
    """returns (F, leftover) with T = F' + leftover; new generators are created for what the ring cannot integrate"""
    F1, R = peel(T)
    R0 = P({m: c for m, c in R.items() if split_u(m)[0] == 0})
    R1 = P({m: c for m, c in R.items() if split_u(m)[0] != 0})
    F2, left0 = solve_ufree(R0)
    left = padd(left0, R1)
    F = padd(F1, F2)
    if left and AUTOGEN[0] and not allow_leftover:
        for m, c in list(left.items()):
            e, fp, cp = split_u(m)
            fm = tuple(sorted(fp + (((ID['u'], e),) if e else ())))
            g = new_generator(fm)
            F = padd(F, P({tuple(sorted(cp + ((ID[g], 1),))): c}))
        left = P()
    chk = padd(T, deriv(F), -1)
    chk = padd(chk, left, -1)
    assert not chk, 'integrate: identity broken: %s' % pstr(chk, 5)
    if left and not allow_leftover:
        raise ValueError('not integrable in the ring; leftover: %s' % pstr(left, 12))
    return F, left


# ---------------------------------------------------------------- the chain: E1, then the L rule and the Y rule
def subst(p, table):
    """replace variables (by name) with polynomials"""
    ids = {ID[n]: t for n, t in table.items()}
    r = P()
    for m, c in p.items():
        t = P({tuple(x for x in m if x[0] not in ids): c})
        for v, e in m:
            if v in ids:
                for _ in range(e):
                    t = pmul(t, ids[v])
        r = padd(r, t)
    return r


def prim0(T):
    """primitive of T with value 0 at theta = 0"""
    F, left = integrate(T)
    return padd(F, finite_part(0, F), -1)


def primpi(T):
    """primitive of T with finite part 0 at pi/2, strict (no divergence, no log)"""
    F, left = integrate(T)
    if 'w_const' in MUT:
        return F
    return padd(F, finite_part(1, F), -1)


def closed_forms(upto=3, log=print):
    """Y_m, L_m, m <= upto, as ring polynomials; each is checked against its differential equation"""
    Ycl, Lcl = {0: K(1)}, {0: K(-1)}
    for m in range(1, upto + 1):
        # Y_m' = 2u F_{m-1}
        Fm1 = subst(F_poly(m - 1), {'L%d' % j: Lcl[j] for j in range(m)})
        Ycl[m] = prim0(pscale(pmul(U1, Fm1), 2))
        # C_m' = 2 (h_m - Om_{m-1})/S ; h/S = L_{m-1} + sigma_m/S + Y_m INVS/2 ; L_m = -2 Om_{m-1} + u C_m
        hs = padd(Lcl[m - 1], subst(sigma_over_S(m), {'Y%d' % j: Ycl[j] for j in range(m)}))
        hs = padd(hs, pscale(pmul(Ycl[m], INVS), Fr(1, 2)))
        Cm = prim0(pscale(padd(hs, pmul(OMEGA[m - 1], INVS), -1), 2))
        Lcl[m] = padd(pscale(OMEGA[m - 1], -2), pmul(U1, Cm))
        log('closed form m=%d: Y has %d terms, L has %d terms' % (m, len(Ycl[m]), len(Lcl[m])))
    return Ycl, Lcl


HOOK = [None]


def emit(k, name, ok, detail, res=None, log=print):
    if res is not None:
        res['checks'].append((name, bool(ok), detail))
    if HOOK[0] is not None:
        HOOK[0](k, name, ok, detail)
    else:
        log('  %-10s %s %s' % (name, 'pass' if ok else 'FAIL', detail))


def run_chain(k, log=print):
    """returns dict with the final integrand over closed forms and every step's identity checked"""
    t0 = time.time()
    set_omegas(k)
    setup_formal(k)
    res = {'k': k, 'checks': []}

    def check(name, ok, detail=''):
        emit(k, name, ok, detail, res, log)

    Yk = V('Y%d' % k)
    Fk1 = F_poly(k - 1)
    # E1: G_k = int [2 L_{k-1} + 2 F_{k-1} + 2 (sigma_k - Om_{k-1})/S] + [-cot Y_k]
    I = padd(pscale(V('L%d' % (k - 1)), 2), pscale(Fk1, 2))
    I = padd(I, pscale(padd(sigma_over_S(k), pmul(OMEGA[k - 1], INVS), -1), 2))
    if 'e1_sign' in MUT:
        I = padd(I, pscale(V('L%d' % (k - 1)), -4))
    lhs = padd(padd(pscale(V('L%d' % (k - 1)), 2), pscale(sigma_over_S(k), 2)), padd(pmul(Yk, INVS), pscale(pmul(OMEGA[k - 1], INVS), -2)))
    bnd = pscale(pmul(UIN, Yk), -1)
    check('E1_%d' % k, not padd(padd(lhs, I, -1), deriv(bnd), -1), 'integrand of G_k = E1 + d(-cot Y_k)')
    B = bnd
    steps = {}
    for m in range(k - 1, 3, -1):
        # L rule
        alpha = coeff_of(I, 'L%d' % m)
        Pm = prim0(pmul(padd(alpha, K(1)) if 'alpha%d' % m in MUT else alpha, U1))
        new = padd(I, pmul(alpha, V('L%d' % m)), -1)
        twoh_S = padd(padd(pscale(V('L%d' % (m - 1)), 2), pscale(sigma_over_S(m), 2)), pmul(V('Y%d' % m), INVS))
        new = padd(new, pmul(Pm, twoh_S), -1)
        Bs = pmul(pmul(Pm, V('L%d' % m)), UIN)
        ok = not padd(padd(I, new, -1), deriv(Bs), -1)
        check('L%d' % m, ok, 'P has %d terms' % len(Pm))
        I, B = new, padd(B, Bs)
        # Y rule
        beta = coeff_of(I, 'Y%d' % m)
        Wm = primpi(padd(beta, K(1)) if 'beta%d' % m in MUT else beta)
        new = padd(I, pmul(beta, V('Y%d' % m)), -1)
        new = padd(new, pscale(pmul(pmul(U1, Wm), F_poly(m - 1)), 2), -1)
        Bs = pmul(Wm, V('Y%d' % m))
        ok = not padd(padd(I, new, -1), deriv(Bs), -1)
        check('Y%d' % m, ok, 'W has %d terms' % len(Wm))
        I, B = new, padd(B, Bs)
        steps[m] = (Pm, Wm)
        log('  level %d done, %d terms, %.0fs' % (m, len(I), time.time() - t0))
    res.update(I=I, B=B, steps=steps)
    # nothing but Y_0..Y_3, L_0..L_3 left
    left = [NAME[v] for m in I for v, e in m if v < CONST_MIN and NAME[v][0] in 'YL']
    check('LEFT', all(int(n[1:]) <= 3 for n in left), 'only Y0..Y3, L0..L3 remain')
    return res


# ---------------------------------------------------------------- numerics of the masters (fixed-point series)
import mpmath as mp

SHIFT = 340
SC = 1 << SHIFT


def fx(fr):
    return (fr.numerator * SC) // fr.denominator if fr >= 0 else -((-fr.numerator * SC) // fr.denominator)


def fxm(x):
    return int(mp.nint(x * mp.mpf(SC)))


def ishift(v):
    return v >> SHIFT if v >= 0 else -((-v) >> SHIFT)


class NumTables:
    """Every generator as a series in theta (about 0) and in x = pi/2 - theta, ln x (about pi/2), numerically.
    The two halves meet at theta0; the end values of the cumulative generators come from the matching,
    so no quadrature enters.  Fixed-point integers, SHIFT bits."""

    def __init__(self, N=100, theta0='0.6', gens=None):
        mp.mp.dps = 105
        self.N, self.t0 = N, mp.mpf(theta0)
        self.X = mp.pi / 2 - self.t0
        self.q = mp.log(2)
        self.K = 12
        self.A, self.B, self.J = {}, {}, {}
        N, K = N, self.K
        tan = [fx(c) for c in tan_series(N + 4)[:N + 1]]
        cotb = cot_coeffs(tan_series(N + 4))
        A, B = self.A, self.B
        A['th'] = [0] * (N + 1)
        A['th'][1] = SC
        A['lt'] = self.cum([-c for c in tan], fxm(self.q))
        zero = lambda: [[0] * (N + 1) for _ in range(K + 1)]
        th = zero()
        th[0][0] = fxm(mp.pi / 2)
        th[0][1] = -SC
        B['th'] = th
        cm = zero()
        for m in range(1, N):
            if m + 1 < len(cotb):
                cm[0][m] = fx(cotb[m + 1])           # cot x - 1/x = sum_{m>=1} b_{m+1} x^m
        lt = self.xint(cm)
        lt[0][0] += fxm(self.q)
        lt[1][0] += SC
        B['lt'] = lt
        self.order = ['th', 'lt']
        defs = [('C', {'lt': 1}, 1 if 'num_c' in MUT else 2), ('D3', {'C': 1}, 2), ('K2', {'lt': 2}, 1), ('K3', {'lt': 3}, 1),
                ('N2', {'K2': 1}, 1), ('N3', {'K3': 1}, 1), ('D4', {'D3': 1}, 2)]
        for g in (gens or []):
            defs.append(g)
        self.defs = defs
        for name, mon, co in defs:
            self.add_generator(name, mon, co)

    def cum(self, a, c0):
        out = [0] * (self.N + 1)
        out[0] = c0
        for n in range(self.N):
            v = a[n]
            out[n + 1] = v // (n + 1) if v >= 0 else -((-v) // (n + 1))
        return out

    def mulA(self, a, b):
        N = self.N
        out = [0] * (N + 1)
        for i, x in enumerate(a):
            if x:
                for j in range(N + 1 - i):
                    y = b[j]
                    if y:
                        out[i + j] += x * y
        return [ishift(v) for v in out]

    def xmul(self, a, b):
        N, K = self.N, self.K
        out = [[0] * (N + 1) for _ in range(K + 1)]
        for k1 in range(K + 1):
            a1 = a[k1]
            if not any(a1):
                continue
            for k2 in range(K + 1 - k1):
                b2 = b[k2]
                if not any(b2):
                    continue
                o = out[k1 + k2]
                for i, x in enumerate(a1):
                    if x:
                        for j in range(N + 1 - i):
                            y = b2[j]
                            if y:
                                o[i + j] += x * y
        return [[ishift(v) for v in row] for row in out]

    def xint(self, a):
        N, K = self.N, self.K
        out = [[0] * (N + 1) for _ in range(K + 1)]
        for k in range(K + 1):
            for n in range(N):
                c = a[k][n]
                if not c:
                    continue
                for j in range(k + 1):
                    co = Fr((-1) ** j * fact(k), fact(k - j) * (n + 1) ** (j + 1))
                    out[k - j][n + 1] += (c * co.numerator) // co.denominator
        return out

    def xeval_at(self, a, X):
        lx = mp.log(X)
        s = mp.mpf(0)
        for k, row in enumerate(a):
            t = mp.mpf(0)
            for n in reversed(range(len(row))):
                t = t * X + mp.mpf(row[n]) / SC
            s += t * lx ** k
        return s

    def xintegral(self, a):
        """int_0^X of a series"""
        X = self.X
        lx = mp.log(X)
        s = mp.mpf(0)
        for k, row in enumerate(a):
            for n, c in enumerate(row):
                if not c:
                    continue
                tot = mp.mpf(0)
                for j in range(k + 1):
                    tot += (-1) ** j * mp.factorial(k) / mp.factorial(k - j) * lx ** (k - j) / mp.mpf(n + 1) ** (j + 1)
                s += mp.mpf(c) / SC * X ** (n + 1) * tot
        return s

    def aeval(self, a, t=None):
        t = self.t0 if t is None else t
        s = mp.mpf(0)
        for c in reversed(a):
            s = s * t + mp.mpf(c) / SC
        return s

    def aintegral(self, a):
        t = self.t0
        s = mp.mpf(0)
        for n, c in enumerate(a):
            s += mp.mpf(c) / SC * t ** (n + 1) / (n + 1)
        return s

    def prod(self, mon, half):
        """product of generator series; mon: {name: exp}"""
        if half == 0:
            r = [0] * (self.N + 1)
            r[0] = SC
            for n, e in mon.items():
                for _ in range(e):
                    r = self.mulA(r, self.A[n])
            return r
        r = [[0] * (self.N + 1) for _ in range(self.K + 1)]
        r[0][0] = SC
        for n, e in mon.items():
            for _ in range(e):
                r = self.xmul(r, self.B[n])
        return r

    def add_generator(self, name, mon, co):
        """G' = co * mon (d/dtheta), G(0) = 0; G at pi/2 from the matching"""
        dA = [co * c for c in self.prod(mon, 0)]
        self.A[name] = self.cum(dA, 0)
        dB = self.prod(mon, 1)
        dB = [[co * c for c in row] for row in dB]
        val0 = self.aeval(self.A[name])
        Jv = val0 + co * (self.xintegral(self.prod(mon, 1)))
        self.J[name] = Jv
        Bg = self.xint(dB)
        Bg = [[-c for c in row] for row in Bg]
        Bg[0][0] += fxm(Jv)
        self.B[name] = Bg
        self.order.append(name)

    def master(self, mon):
        """<prod> = int_0^{pi/2} of the monomial, mon: {name: exp}"""
        a = self.prod(mon, 0)
        b = self.prod(mon, 1)
        return self.aintegral(a) + self.xintegral(b)


# ---------------------------------------------------------------- assembly: integrand, integrations by parts, boundary terms, numbers
def group_functional(p):
    """{functional monomial: polynomial in the constants}"""
    out = {}
    for m, c in p.items():
        e, fp, cp = split_u(m)
        fm = tuple(sorted(fp + (((ID['u'], e),) if e else ())))
        out.setdefault(fm, P())[cp] = c
    return out


def boundary_sum(Fstep_total):
    """sum of FP F(pi/2) - FP F(0) over the recorded primitives: polynomial in the constants"""
    tot = P()
    for fm, cpoly in group_functional(Fstep_total).items():
        mono_p = P({fm: Fr(1)})
        b = padd(finite_part(1, mono_p, strict=False, div_ok=True), finite_part(0, mono_p, strict=False, div_ok=True), -1)
        tot = padd(tot, pmul(cpoly, b))
    return tot


def numeric_constants(nt):
    mp.mp.dps = 60
    v = dict(q=mp.log(2), pi=mp.pi, z3=mp.zeta(3), z5=mp.zeta(5), z7=mp.zeta(7))
    v['Om6'] = evalc(OM_CF[6], v)
    v.update(Jk2=nt.J['K2'], Jk3=nt.J['K3'], Jn2=nt.J['N2'], Jn3=nt.J['N3'], Jd4=nt.J['D4'])
    for i in range(10):
        if 'G%d' % i in nt.J:
            v['J%d' % i] = nt.J['G%d' % i]
    return v


def evalc(p, vals):
    """numeric value of a polynomial of constants; vals: name -> number; variables absent from vals must be absent"""
    s = mp.mpf(0)
    for m, c in p.items():
        t = mp.mpf(c.numerator) / c.denominator
        for v, e in m:
            t *= vals[NAME[v]] ** e
        s += t
    return s


def master_values(R, nt, vals):
    """integral over (0, pi/2) of a u-free polynomial R, numeric; returns the number and the per-monomial table"""
    tot = mp.mpf(0)
    table = []
    for fm, cpoly in group_functional(R).items():
        mon = {NAME[v]: e for v, e in fm}
        assert 'u' not in mon, 'u left in R'
        mv = nt.master(mon)
        cv = evalc(pmul(cpoly, P({ONE: Fr(1)})), dict(vals, w=0, o=0)) if True else 0
        table.append((fm, mv, cpoly))
    return table


def solve_order(k, log=print, N=100, mutate=()):
    """G_k = 0 solved for Omega_{k-2}.  Returns a dict of results."""
    GEN_BY_FM.clear()
    for n in list(GENERIC_DEF):
        GENERIC_DEF.pop(n)
        DER.pop(n, None)
    _PIV.clear()
    _PIV_W[0] = 0
    _pw.clear()
    _ES.clear()
    MUT.clear()
    MUT.update(mutate)
    t0 = time.time()
    res = run_chain(k, log=log)
    Ycl, Lcl = closed_forms(3, log=lambda *a: None)
    tab = {}
    for m in range(4):
        tab['Y%d' % m] = Ycl[m]
        tab['L%d' % m] = Lcl[m]
    Ifin = subst(res['I'], tab)
    rec = []
    Fsum, R = peel(Ifin, rec)
    if 'ibp_coeff' in MUT:
        # one recorded primitive carries a wrong coefficient (the remainder is unchanged)
        for e0, F0 in rec:
            if boundary_sum(F0):          # the first primitive whose boundary term is not zero
                Fsum = padd(Fsum, F0, 1)
                break
    # identity in the ring: integrand = (sum of primitives)' + R, using only deriv()
    ident = not padd(padd(Ifin, deriv(Fsum), -1), R, -1)
    nsteps = len({(e, split_u(next(iter(Fs)))[1]) for e, Fs in rec})
    emit(k, 'RD2', ident, 'integrand = d(sum F) + I_final, exact in the ring: %d primitives of %d distinct functional monomials, '
         'I_final %d terms in %d functional monomials' % (len(rec), nsteps, len(R), len(group_functional(R))), res, log)
    res['n_ibp_distinct'] = nsteps
    # boundary terms of the integrations by parts
    SB = boundary_sum(Fsum)
    res.update(Ifin=Ifin, Fsum=Fsum, R=R, SB=SB, rec=rec)
    # the dependence on w = Omega_{k-2}: exact
    wid = ID['w']
    gw = {}
    for fm, cpoly in group_functional(R).items():
        part = P({tuple(x for x in m if x[0] != wid): c for m, c in cpoly.items() if any(v == wid for v, _ in m)})
        if part:
            gw[fm] = part
    sb_w = any(any(v == wid for v, _ in m) for m in SB)
    exact = (list(gw) == [()] and not sb_w and gw[()] == K(-8) and not any(e > 1 for m in R for v, e in m if v == wid))
    emit(k, 'SLOPE_X', exact, 'w enters only the monomial 1 with coefficient %s and not the boundary sum: slope = c <1> = c pi/2 (exactly -4 pi iff c = -8)'
         % (pstr(gw[()]) if list(gw) == [()] else 'other monomials ' + str([fmt_mono(f) for f in gw])), res, log)
    # throat and outer-end conditions of the chain's own boundary terms
    for m, (Pm, Wm) in res['steps'].items():
        for nm, expr, lo in (('P%d' % m, pmul(Pm, UIN), 1), ('W%d' % m, Wm, -1)):
            for which in (0, 1):
                s = ser_of_poly(which, expr)
                low = min(s) if s else 99
                need = lo if which == 0 else 1
                ok = low >= need
                res.setdefault('bnd', []).append(('BND_%s_%d' % (nm, which), ok, 'lowest power %s, need >= %d' % (low, need)))
    # numbers
    nt = NumTables(N=N, gens=[(g, {NAME[v]: e for v, e in fm}, 1) for fm, g in GEN_BY_FM.items()])
    vals = numeric_constants(nt)
    table = master_values(R, nt, vals)
    log('  masters evaluated: %d monomials, %.0fs' % (len(table), time.time() - t0))
    res['SBnum'] = evalc(SB, dict(vals, w=mp.mpf(0), o=mp.mpf(0)))
    log('  boundary sum of the integrations by parts, numeric (w = o = 0): %s' % mp.nstr(res['SBnum'], 12))

    def total(wv, ov):
        v = dict(vals, w=mp.mpf(wv), o=mp.mpf(ov))
        s = evalc(SB, v)
        for fm, mv, cpoly in table:
            s += mv * evalc(cpoly, v)
        return s
    t00, t10, t01 = total(0, 0), total(1, 0), total(0, 1)
    slope = t10 - t00
    ocoef = t01 - t00
    wsol = -t00 / slope
    res.update(slope=slope, ocoef=ocoef, omega=wsol, G0=t00, table=table, vals=vals, nt=nt)
    log('  slope dG/dOmega_%d = %s (-4 pi = %s)' % (k - 2, mp.nstr(slope, 30), mp.nstr(-4 * mp.pi, 30)))
    log('  coefficient of Omega_%d = %s' % (k - 1, mp.nstr(ocoef, 5)))
    log('  Omega_%d = %s' % (k - 2, mp.nstr(wsol, 40)))
    return res


# ---------------------------------------------------------------- numeric evaluation of ring polynomials at a point
def gen_values_at(nt, t):
    v = {'th': mp.mpf(t), 'u': mp.tan(t)}
    for n, a in nt.A.items():
        if n != 'th':
            v[n] = nt.aeval(a, t)
    return v


def eval_poly_at(p, gv, cvals):
    tot = mp.mpf(0)
    for m, c in p.items():
        term = mp.mpf(c.numerator) / c.denominator
        for var, e in m:
            nm = NAME[var]
            term *= (gv[nm] if var < CONST_MIN else cvals[nm]) ** e
        tot += term
    return tot


# ---------------------------------------------------------------- driver
CHECKS = []
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.append(s)
    sys.stdout.flush()


def chk(cid, ok, detail=''):
    CHECKS.append((cid, bool(ok), detail))
    say('  %-14s %s  %s' % (cid, 'pass' if ok else 'FAIL', detail))


def digits(a, b):
    d = abs(a - b)
    if d == 0:
        return 99.0
    return float(-mp.log10(d / max(abs(b), mp.mpf(1e-300))))


def fmt_mono(fm):
    return '*'.join(('%s^%d' % (NAME[v], e) if e != 1 else NAME[v]) for v, e in sorted(fm, key=lambda x: -x[0])) or '1'


def part_om1():
    say('OM1: closed forms of Omega_0 .. Omega_6 against the digits printed in README.md and omega6.md')
    ref = {
        0: '-2.772588722239781237668928485832706272302',
        1: '10.42336037873851714322648088',
        2: '74.3693867279333175953847',
        3: '-652.8401075700561254352393037996473610804617',
        4: '-12794.49986002319463',
        5: '40860.4553545256873',
        6: '3672259.162594390489657859369620626570276236684090990352394926781482389956927483434947129858452968847371327',
    }
    mp.mp.dps = 60
    cv = dict(q=mp.log(2), pi=mp.pi, z3=mp.zeta(3), z5=mp.zeta(5), z7=mp.zeta(7))
    for i, s in ref.items():
        r = mp.mpf(s)
        d = digits(evalc(OM_CF[i], cv), r)
        need = min(len(s.replace('-', '').replace('.', '')) - 2, 40)
        chk('OM1_%d' % i, d >= need, '%.1f digits against %d printed digits' % (d, len(s.replace('-', '').replace('.', ''))))


def part_nt1(N=100):
    say('NT1/DERN: the numeric series tables')
    nt = NumTables(N=N)
    mp.mp.dps = 45
    f = lambda t: mp.log(2 * mp.cos(t))
    C = lambda t: mp.clsin(2, mp.pi - 2 * t)
    hp = mp.pi / 2
    pairs = [
        ('C(pi/2) = 0', nt.J['C'], mp.mpf(0)),
        ('D3(pi/2) = 7 zeta(3)/4', nt.J['D3'], 7 * mp.zeta(3) / 4),
        ('K2(pi/2) = pi^3/24', nt.J['K2'], mp.pi ** 3 / 24),
        ('K3(pi/2) quad', nt.J['K3'], mp.quad(lambda t: f(t) ** 3, [0, hp])),
        ('N2(pi/2) quad', nt.J['N2'], mp.quad(lambda t: (hp - t) * f(t) ** 2, [0, hp])),
        ('<lt^4> = 19 pi^5/480', nt.master({'lt': 4}), 19 * mp.pi ** 5 / 480),
        ('<lt^2 C> quad', nt.master({'lt': 2, 'C': 1}), mp.quad(lambda t: f(t) ** 2 * C(t), [0, hp])),
        ('<th lt C> quad', nt.master({'th': 1, 'lt': 1, 'C': 1}), mp.quad(lambda t: t * f(t) * C(t), [0, hp])),
    ]
    for nm, a, b in pairs:
        if b == 0:
            chk('NT1 ' + nm, abs(a) < mp.mpf(10) ** -35, '|value| = %s' % mp.nstr(abs(a), 3))
        else:
            d = digits(a, b)
            chk('NT1 ' + nm, d >= 35, '%.1f digits' % d)
    # derivation table against the numeric derivative of the numeric generators
    t0 = nt.t0
    gv = gen_values_at(nt, t0)
    worst = 99.0
    bad = []
    for g in ['lt', 'C', 'D3', 'K2', 'K3', 'N2', 'N3', 'D4']:
        a = nt.A[g]
        dnum = sum(mp.mpf(c) / SC * n * t0 ** (n - 1) for n, c in enumerate(a) if n)
        dsym = eval_poly_at(DER[g], gv, dict(q=mp.log(2)))
        d = digits(dnum, dsym) if dsym != 0 else (99.0 if abs(dnum) < 1e-30 else 0.0)
        worst = min(worst, d)
        if d < 30:
            bad.append(g)
    chk('DERN', worst >= 30, 'worst %.1f digits over lt, C, D3, K2, K3, N2, N3, D4%s' % (worst, (' ; bad: ' + ','.join(bad)) if bad else ''))
    return nt


def part_plant_int():
    say('PLANT_INT: the integrator on d(F0) for planted weight-6 elements F0')
    GEN_BY_FM.clear()
    th, lt, C, D3, K2, K3, N2, u, ui = V('th'), V('lt'), V('C'), V('D3'), V('K2'), V('K3'), V('N2'), V('u'), V('u', -1)
    tests = {
        'u^3 lt^3 th': pmul(pmul(ppow(u, 3), ppow(lt, 3)), th),
        'u^-2 C lt': pmul(pmul(ppow(ui, 2), C), lt),
        'u K2 th^2': pmul(pmul(u, K2), pmul(th, th)),
        'u^2 D3 lt': pmul(pmul(ppow(u, 2), D3), lt),
        'u^-3 lt^2 th^2': pmul(pmul(ppow(ui, 3), pmul(lt, lt)), pmul(th, th)),
        'C th^3': pmul(C, ppow(th, 3)),
        'K3 C lt': pmul(pmul(K3, C), lt),
        'N2 lt^3 th': pmul(pmul(N2, ppow(lt, 3)), th),
        'u^4 lt^2 C': pmul(pmul(ppow(u, 4), pmul(lt, lt)), C),
        'u^-1 u... th^2 C K2': pmul(pmul(pmul(th, th), C), K2),
    }
    ok_all = True
    for nm, F0 in tests.items():
        F, left = integrate(deriv(F0), allow_leftover=True)
        diff = padd(F, F0, -1)
        const_only = all(all(v >= CONST_MIN for v, _ in m) for m in diff)
        if left or not const_only:
            ok_all = False
            say('    %s: left=%s diff=%s' % (nm, pstr(left, 3), pstr(diff, 3)))
    chk('PLANT_INT', ok_all, '%d planted elements recovered up to a constant' % len(tests))


def known_value(i):
    mp.mp.dps = 60
    return evalc(OM_CF[i], dict(q=mp.log(2), pi=mp.pi, z3=mp.zeta(3), z5=mp.zeta(5), z7=mp.zeta(7)))


OMEGA7_379 = '25545344.60539842986474372299543836025231'     # omega7_g9.md, "Ω₇ ="


def part_order(k, mutate, tag_dump=None):
    say('--- order k = %d: G_%d = 0 solved for Omega_%d' % (k, k, k - 2))
    t0 = time.time()
    HOOK[0] = lambda kk, name, ok, detail: chk('%s@k%d' % (name, kk), ok, detail)
    try:
        res = solve_order(k, log=lambda *a: say(*a), mutate=mutate)
    except Exception as e:
        import traceback
        chk('ERR_%d' % k, False, '%s: %s' % (type(e).__name__, str(e)[:300]))
        say(traceback.format_exc()[-600:])
        return None
    bnd = res.get('bnd', [])
    chk('BND@k%d' % k, all(c[1] for c in bnd), '%d end-order conditions on P and W: %d pass; %s' % (
        len(bnd), sum(c[1] for c in bnd), '; '.join(c[0] for c in bnd if not c[1])[:200]))
    # numeric identity at theta = 0.6
    nt = res['nt']
    mp.mp.dps = 60
    cvals = dict(res['vals'], w=mp.mpf('0.3'), o=mp.mpf('0.7'))
    t0n = nt.t0

    def val(poly, t):
        gv = gen_values_at(nt, t)
        return eval_poly_at(poly, gv, cvals)
    lhs = val(res['Ifin'], t0n)
    rhs = val(res['R'], t0n) + mp.diff(lambda t: val(res['Fsum'], t), t0n)
    d = digits(rhs, lhs)
    chk('RD2N@k%d' % k, d >= 25, '%.1f digits (|integrand| = %s)' % (d, mp.nstr(abs(lhs), 5)))
    chk('BSUM0@k%d' % k, abs(res['SBnum']) < mp.mpf(10) ** -28, 'sum of the boundary terms of the integrations by parts (end values numeric) = %s'
        % mp.nstr(res['SBnum'], 5))
    chk('OCANCEL@k%d' % k, abs(res['ocoef']) < mp.mpf(10) ** -35, 'coefficient of Omega_%d = %s' % (k - 1, mp.nstr(res['ocoef'], 3)))
    ds = digits(res['slope'], -4 * mp.pi)
    chk('SLOPE@k%d' % k, ds >= 30, 'dG/dOmega_%d = %s, %.1f digits from -4 pi' % (k - 2, mp.nstr(res['slope'], 25), ds))
    if k <= 8:
        ref = known_value(k - 2)
        dd = digits(res['omega'], ref)
        chk('PLANT_%d' % k, dd >= 35, 'Omega_%d = %s, %.1f digits against the closed form' % (k - 2, mp.nstr(res['omega'], 30), dd))
    else:
        ref = mp.mpf(OMEGA7_379)
        dd = digits(res['omega'], ref)
        try:
            txt = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'order9_output.txt')).read()
            line = [l for l in txt.splitlines() if l.strip().startswith('Omega7 = ')][0]
            ref315 = mp.mpf(line.split('=')[1].strip()[:120])
            d315 = digits(res['omega'], ref315)
            chk('K9b', d315 >= 40, 'Omega_7 against the 576-decimal value printed in order9_output.txt (#315, grids): %.1f digits' % d315)
        except Exception as e:
            chk('K9b', False, 'could not read order9_output.txt: %s' % e)
        chk('K9', dd >= 35, 'Omega_7 = %s, %.1f digits against omega7_g9.md' % (mp.nstr(res['omega'], 41), dd))
    if k == 9:
        nt9 = res['nt']
        pairs = [('K3(pi/2) = -3 pi zeta(3)/4', nt9.J['K3'], -3 * mp.pi * mp.zeta(3) / 4),
                 ('G1(pi/2) = <lt^4> = 19 pi^5/480', nt9.J['G1'], 19 * mp.pi ** 5 / 480),
                 ('G2(pi/2) = <th lt C> = -pi^5/1440', nt9.J['G2'], -mp.pi ** 5 / 1440),
                 ('MX(pi/2) = -8 G2 - G1 = -49 pi^5/1440', -8 * nt9.J['G2'] - nt9.J['G1'], -49 * mp.pi ** 5 / 1440)]
        for nm, a, b in pairs:
            dd9 = digits(a, b)
            chk('ENDVAL ' + nm, dd9 >= 35, '%.1f digits' % dd9)
    if k == 9:
        say('    I_final of G_9: %d u-free monomials (coefficient at w = o = 0, coefficient of w = Omega_7, master <monomial>); the exact'
            % len(res['table']))
        say('    coefficients (polynomials in ln 2, pi, zeta values and the end values) are in the raw file I_final_k9.txt')
        v0 = dict(res['vals'], w=mp.mpf(0), o=mp.mpf(0))
        v1 = dict(res['vals'], w=mp.mpf(1), o=mp.mpf(0))
        for fm, mv, cpoly in sorted(res['table'], key=lambda t: (gen_weight(tuple(x for x in t[0] if x[0] != ID['u'])), fmt_mono(t[0]))):
            c0, c1 = evalc(cpoly, v0), evalc(cpoly, v1)
            say('      %-22s coef %-30s dcoef/dw %-14s master %s' % (fmt_mono(fm), mp.nstr(c0, 14), mp.nstr(c1 - c0, 8), mp.nstr(mv, 14)))
    say('    %.0fs' % (time.time() - t0))
    return res


def plan_check_264(mutate):
    """#264's W_4 (k = 6) and P_4 (k = 7) against the ones the integrator finds"""
    say('PL264: W_4 at k = 6 and P_4 at k = 7 against identity_review.md section 4')
    HOOK[0] = lambda kk, name, ok, detail: None
    for k, which in ((6, 'W'), (7, 'P')):
        GEN_BY_FM.clear()
        MUT.clear()
        MUT.update(mutate)
        try:
            r = run_chain(k, log=lambda *a: None)
        except Exception as e:
            chk('PL264_%s4' % which, False, 'error %s' % e)
            continue
        Pm, Wm = r['steps'][4]
        ell = ELL
        Om0, Om1 = OMEGA[0], OMEGA[1]
        if which == 'W':
            exp = padd(pmul(UIN, padd(padd(pscale(pmul(ell, ell), 22), pscale(pmul(Om0, ell), -8)), pscale(Om1, -2))),
                       pscale(V('C'), 16))
            ok = not padd(Wm, exp, -1)
        else:
            ell3 = pmul(ell, pmul(ell, ell))
            exp = padd(padd(pscale(ell3, Fr(32, 3)), pscale(pmul(Om0, pmul(ell, ell)), -8)), pscale(pmul(Om1, ell), -4))
            inner = psum(pmul(U1, V('C')), pmul(ell, ell), pscale(pmul(V('q'), ell), 2), pscale(V('D3'), Fr(-1, 2)))
            ok = not padd(Pm, padd(exp, pscale(inner, -32)), -1)
        chk('PL264_%s4' % which, ok, '%s_4 at k = %d has %d terms' % (which, k, len(Wm if which == 'W' else Pm)))


def dump379(path):
    """imports #379's modules (only here, after this reduction is written down) and dumps its I_final and boundary sum as JSON.
    Run: python review_g9_476.py --dump379=PATH   (about 4 minutes)"""
    import json
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import omega7_g9 as D
    import omega7_g9_red as red
    import omega7_g9_ibp as ibp
    red.D = D
    D.MUTATE = None
    bc = red.BC()
    out = {'steps': bc.nsteps, 'GN': list(ibp.GN), 'Bsum': str(bc.Bsum.as_expr()), 'If': {}}
    for ge, c in bc.If.d.items():
        out['If'][json.dumps([ge[i] for i in range(len(ibp.GN))])] = str(c.as_expr())
    json.dump(out, open(path, 'w'))
    print('dumped %d monomials, %d integrations by parts' % (len(out['If']), bc.nsteps))


def part_compare(path, res):
    """my I_final against #379's, in #379's basis: G0 = K2 C - 2 NL, G1 + 8 G2 = 2 th C^2 - MX (NL' = lt K2, MX' = 2 C^2 - lt^4)"""
    import json
    import sympy as sp
    th = json.load(open(path))
    GN = th['GN']
    S = {n: sp.Symbol(n) for n in GN}
    pn = {'q': 'q', 'pi': 'pi_', 'z3': 'z3', 'z5': 'z5', 'z7': 'z7', 'w': 'w7', 'o': 'w8'}
    loc = {n: sp.Symbol(n) for n in set(pn.values()) | {'Jn2', 'Jn3', 'Jnl', 'Jmx', 'z53'} | {'w%d' % i for i in range(10)}}
    # end values of the cumulative generators, closed forms (checked against the numeric tables by ENDVAL)
    pi_, z3 = loc['pi_'], loc['z3']
    ends = {sp.Symbol('Jk2'): pi_ ** 3 / 24, sp.Symbol('Jk3'): -3 * pi_ * z3 / 4, sp.Symbol('J1'): 19 * pi_ ** 5 / 480,
            sp.Symbol('J2'): -pi_ ** 5 / 1440, loc['Jmx']: -49 * pi_ ** 5 / 1440}
    # theirs
    their = {}
    for key, ex in th['If'].items():
        e = tuple(json.loads(key))
        their[e] = sp.expand(sp.sympify(ex, locals=loc).subs(ends))
    # mine
    G2 = sp.Symbol('G2')
    mine_sym = 0
    for fm, cpoly in group_functional(res['R']).items():
        mon = 1
        for v, e in fm:
            n = NAME[v]
            if n == 'G0':
                f = S['K2'] * S['C'] - 2 * S['NL']
            elif n == 'G1':
                f = 2 * S['th'] * S['C'] ** 2 - S['MX'] - 8 * G2
            elif n == 'G2':
                f = G2
            else:
                f = S[n]
            mon *= f ** e
        co = 0
        for m, c in cpoly.items():
            t = sp.Rational(c.numerator, c.denominator)
            for v, e in m:
                n = NAME[v]
                t *= (loc[pn[n]] if n in pn else sp.Symbol(n)) ** e
            co += t
        mine_sym += co.subs(ends) * mon
    mine_sym = sp.expand(mine_sym)
    assert not mine_sym.has(G2), 'G2 does not cancel'
    poly = sp.Poly(mine_sym, *[S[n] for n in GN])
    mine = {tuple(m): c for m, c in poly.terms()}
    zero_theirs = sorted((k for k, v in their.items() if v == 0), key=lambda e: (sum(e), e))
    keys = sorted(set(mine) | set(their), key=lambda e: (sum(e), e))
    nd = 0
    rows = []
    for k in keys:
        d = sp.expand(mine.get(k, 0) - their.get(k, 0))
        if d != 0:
            nd += 1
            rows.append((k, d))
    names = lambda k: '*'.join('%s^%d' % (GN[i], e) if e != 1 else GN[i] for i, e in enumerate(k) if e) or '1'
    nm0 = lambda k: '*'.join('%s^%d' % (GN[i], e) if e != 1 else GN[i] for i, e in enumerate(k) if e) or '1'
    say('compare379: #379 steps %d; its monomials with coefficient 0 once Jmx = -49 pi^5/1440: %s' % (
        th['steps'], ', '.join(nm0(k) for k in zero_theirs) or 'none'))
    say('compare379: mine %d monomials (their basis), theirs %d, union %d, differing %d' % (len(mine), len(their), len(keys), nd))
    for k, d in rows[:60]:
        say('   %-24s mine - theirs = %s' % (names(k), str(d)[:150]))
    chk('CMP379', nd == 0, '%d of %d monomials differ' % (nd, len(keys)))
    return rows


def apply_mutations(mutate):
    if 'om3' in mutate:
        OM_CF[3] = padd(OM_CF[3], pscale(V('pi', 4), Fr(1, 45)))
    if 'der_C' in mutate:
        DER['C'] = V('lt')
    MUT.clear()
    MUT.update(mutate)


def dump_final(res, path):
    """coefficient of every u-free monomial of I_final (k = 9), and the boundary sum, as text"""
    lines = ['# I_final of G_9: for each monomial the coefficient polynomial in q = ln 2, pi, z3, z5, z7, w = Omega_7, o = Omega_8',
             '# and the end values Jk2 = K2(pi/2), Jk3, Jn2, Jn3, Jd4, J0, J1, J2 (generators G0, G1, G2 in the table below)',
             '# generators: ' + '; '.join("%s' = %s" % (g, fmt_mono(fm)) for fm, g in GEN_BY_FM.items()), '']
    groups = group_functional(res['R'])
    for fm in sorted(groups, key=lambda f: (gen_weight(tuple(x for x in f if x[0] != ID['u'])), fmt_mono(f))):
        lines.append('%s : %s' % (fmt_mono(fm), pstr(groups[fm], 10 ** 6).replace('*1 ', ' ')))
    lines += ['', '# boundary sum  SB = sum_F [FP F(pi/2) - FP F(0)] over the integrations by parts:', pstr(res['SB'], 10 ** 6)]
    open(path, 'w').write('\n'.join(lines) + '\n')


def main(argv):
    mutate = {a.split('=', 1)[1] for a in argv if a.startswith('--mutate=')}
    raw = [a.split('=', 1)[1] for a in argv if a.startswith('--raw=')]
    d379 = [a.split('=', 1)[1] for a in argv if a.startswith('--dump379=')]
    cmp379 = [a.split('=', 1)[1] for a in argv if a.startswith('--compare379=')]
    if d379:
        dump379(d379[0])
        return 0
    parts = [a for a in argv if not a.startswith('--')]
    t0 = time.time()
    say('review_g9_476.py  mutate=%s' % (sorted(mutate) or 'none'))
    apply_mutations(mutate)
    part_om1()
    part_nt1()
    part_plant_int()
    plan_check_264(mutate)
    res9 = None
    for k in (4, 5, 6, 7, 8, 9):
        r = part_order(k, mutate)
        if k == 9:
            res9 = r
    if res9 is not None and cmp379:
        try:
            part_compare(cmp379[0], res9)
        except Exception as e:
            chk('CMP379', False, 'comparison impossible, I_final has a generator outside the translation: %s: %s' % (type(e).__name__, str(e)[:120]))
    if res9 is not None and raw:
        dump_final(res9, os.path.join(raw[0], 'I_final_k9%s.txt' % ('_' + '_'.join(sorted(mutate)) if mutate else '')))
    bad = [c for c in CHECKS if not c[1]]
    say('')
    say('%d checks, %d pass, %d fail   (%.0fs)' % (len(CHECKS), len(CHECKS) - len(bad), len(bad), time.time() - t0))
    for c in bad:
        say('FAIL %s: %s' % (c[0], c[2]))
    if raw:
        open(os.path.join(raw[0], 'run_%s.log' % ('_'.join(sorted(mutate)) if mutate else 'nominal')), 'w').write('\n'.join(OUT) + '\n')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
