#!/usr/bin/env python3
"""#413: an independent derivation of #378's six free weight-8 masters.

Route (own code; shares with #377/#378 only the Beta integral, the idea of an Euler sum and the Data Mine table):
  1. every real generator (C, D3, P12, K2) is rewritten as a polynomial in the holomorphic functions
     L = Li2(x), Li3(x), S = S_{1,2}(x), f = ln(1-x), x = -e^{2 i theta}, with coefficients polynomial in theta
     (inversion identities; or, route B, Re/Im of a product with no inversion identity beyond Re L);
  2. the integral of lt^j theta^m H(x) over the circle is the coefficient [b^j eps^m] of
       F_H(b, eps) = a_0 G - G sum_{n>=1} a_n (v/n) prod_{j<n}(1 - v/j) / prod_{j<=n}(1 + u/j),
     u = (b+eps)/2, v = (b-eps)/2, G = Gamma(1+b) / (Gamma(1+u) Gamma(1+v));
  3. the sum is a Q-combination of zeta(p, c) (own stuffle/shuffle code), reduced with the Data Mine table
     mzvlow.h and my own duality.

Parts:  tab alg alg6 id plant plant7 masters quad cmp        (default: all but cmp)
Usage:  python3 omega7_weight8_review.py [--part=tab,alg,...] [--mutate=NAME] [--out=FILE]

#475 (all 124 weight-8 masters of #378): the engine above is unchanged except for named changes C1-C5 (see I475-mac/README.md):
  C1  13 holomorphic variables f, L, Li3, S, Li4..Li7, S13, S22, S14, S23, S32 (HV, HW, HWORD, HSIGN, NH);
  C2  gen_conj / conj_map_ext: conjugation maps of the new variables by integrating D' = -2 i D_{n-1,p} (constant at th = pi/2);
  C3  build_gens_A (route A: G4..G7, P_np, Q_np through the maps), build_gens_B (route B: C, D3, G4..G7 from Bernoulli
      polynomials), entry_forms (one master by routes A and B; at most one Nielsen factor in route B);
  C4  parts id8 plant8 all8 quadall spot cmp8; flags --stage=1|2|3|all, --json=FILE;
  C5  mutations conjgen_const conjgen_anti bern_sign G5_eta PQ_swap quad_G4_sign cmp_perturb8.
Parts of #475:  id8 plant8 all8 quadall spot cmp8
"""
import sys, re, hashlib, itertools, json, time, os
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, factorial

import mpmath as mp

# ---------------------------------------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------------------------------------
ARGS = sys.argv[1:]
MUT = set()
PARTS = None
OUTFILE = None
for a in ARGS:
    if a.startswith('--mutate='):
        MUT.add(a.split('=', 1)[1])
    elif a.startswith('--part='):
        PARTS = a.split('=', 1)[1].split(',')
    elif a.startswith('--out='):
        OUTFILE = a.split('=', 1)[1]

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE_PATH = os.environ.get('MZVLOW', os.path.expanduser('~/Source/negative-mass-raw/I414-mac/papers/datamine/mzvlow.h'))
TABLE_SHA = 'eb5a2bc80b975ff3684eb2136c56a280024e23a65ec18424fec900da41f2fea6'
WMAX = 8

LOG = []
RESULTS = []


def out(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def check(cid, ok, detail=''):
    RESULTS.append((cid, bool(ok)))
    out(('PASS ' if ok else 'FAIL ') + cid + ('  ' + detail if detail else ''))
    return ok


# ---------------------------------------------------------------------------------------------------------
# polynomial ring in I (I^2 = -1), z2 z3 z5 z7 z53 (constants), th lt (reals), f L Li3 S (holomorphic)
# ---------------------------------------------------------------------------------------------------------
HV = ('f', 'L', 'Li3', 'S', 'Li4', 'Li5', 'Li6', 'Li7', 'S13', 'S22', 'S14', 'S23', 'S32')      # #475: 4 -> 13 holomorphic variables
HW = (1, 2, 3, 3, 4, 5, 6, 7, 4, 4, 5, 5, 5)
NH = len(HV)
VARS = ('I', 'z2', 'z3', 'z5', 'z7', 'z53', 'th', 'lt') + HV
IX = {n: i for i, n in enumerate(VARS)}
NV = len(VARS)
ZV = ('z2', 'z3', 'z5', 'z7', 'z53')
ZW = (2, 3, 5, 7, 8)          # weights of z2 z3 z5 z7 z53


def mono(**e):
    t = [0] * NV
    for k, v in e.items():
        t[IX[k]] = v
    return tuple(t)


def pc(q=1, **e):
    q = Fr(q)
    return {mono(**e): q} if q else {}


def padd(*ps):
    o = {}
    for p in ps:
        for m, c in p.items():
            n = o.get(m, 0) + c
            if n:
                o[m] = n
            else:
                o.pop(m, None)
    return o


def pscale(p, q):
    q = Fr(q)
    return {m: c * q for m, c in p.items()} if q else {}


def pmul(a, b):
    o = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = [x + y for x, y in zip(m1, m2)]
            c = c1 * c2
            if m[0] >= 2:
                m[0] -= 2
                c = -c
            m = tuple(m)
            n = o.get(m, 0) + c
            if n:
                o[m] = n
            else:
                o.pop(m, None)
    return o


def ppow(a, n):
    r = pc(1)
    for _ in range(n):
        r = pmul(r, a)
    return r


def psubst(p, rep):
    """simultaneous substitution of variables by polynomials (rep: name -> poly)"""
    o = {}
    for m, c in p.items():
        base = list(m)
        fac = pc(c)
        for name, q in rep.items():
            e = base[IX[name]]
            if e:
                base[IX[name]] = 0
                fac = pmul(fac, ppow(q, e))
        o = padd(o, pmul({tuple(base): Fr(1)}, fac))
    return o


def peval(p, vals):
    tot = mp.mpc(0)
    for m, c in p.items():
        t = mp.mpf(c.numerator) / c.denominator
        for i, e in enumerate(m):
            if e:
                t *= vals[VARS[i]] ** e
        tot += t
    return tot


def weight_of(m):
    w = 0
    for i, e in enumerate(m):
        if VARS[i] in ZV:
            w += e * ZW[ZV.index(VARS[i])]
        elif VARS[i] in ('th', 'lt'):
            w += e
        elif VARS[i] in HV:
            w += e * HW[HV.index(VARS[i])]
    return w


I_ = pc(1, I=1)
TH = pc(1, th=1)
LT = pc(1, lt=1)
F_ = pc(1, f=1)
L_ = pc(1, L=1)
LI3 = pc(1, Li3=1)
S_ = pc(1, S=1)
Z2 = pc(1, z2=1)
Z3 = pc(1, z3=1)


def num(q):
    return pc(q)


# ---------------------------------------------------------------------------------------------------------
# multiple zeta values: Data Mine table + own duality + own numerical evaluator
# ---------------------------------------------------------------------------------------------------------
Z0 = (0, 0, 0, 0, 0)


def zmul(a, b):
    o = {}
    for k1, c1 in a.items():
        for k2, c2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            n = o.get(k, 0) + c1 * c2
            if n:
                o[k] = n
            else:
                o.pop(k, None)
    return o


def zadd(a, b, s=1):
    o = dict(a)
    for k, c in b.items():
        n = o.get(k, 0) + s * c
        if n:
            o[k] = n
        else:
            o.pop(k, None)
    return o


def zconst(q):
    return {Z0: Fr(q)} if q else {}


def zvar(i):
    t = [0] * 5
    t[i] = 1
    return {tuple(t): Fr(1)}


SYM = {'z2': 0, 'z3': 1, 'z5': 2, 'z7': 3, 'z5z3': 4}


def parse_expr(s):
    res = {}
    for sign, body in re.findall(r'([+-]?)([^+-]+)', s.strip()):
        q = Fr(-1 if sign == '-' else 1)
        t = {Z0: Fr(1)}
        for fac in body.split('*'):
            fac = fac.strip()
            if re.fullmatch(r'\d+(/\d+)?', fac):
                q *= Fr(fac)
            else:
                mm = re.fullmatch(r'(z\d+(?:z\d+)?)(?:\^(\d+))?', fac)
                if not mm:
                    raise ValueError('cannot parse factor ' + fac + ' in ' + s)
                v = zvar(SYM[mm.group(1)])
                for _ in range(int(mm.group(2) or 1)):
                    t = zmul(t, v)
        res = zadd(res, {k: c * q for k, c in t.items()})
    return res


TABLE = {}          # word (string of 0/1) -> zpoly


def load_table():
    txt = open(TABLE_PATH).read()
    sha = hashlib.sha256(open(TABLE_PATH, 'rb').read()).hexdigest()
    for mm in re.finditer(r'^Fill mzv(\d+)\(([01,]+)\)\s*=\s*([^;]+);', txt, re.M):
        w = int(mm.group(1))
        if w > WMAX or w < 2:
            continue
        word = mm.group(2).replace(',', '')
        assert len(word) == w, (w, word)
        TABLE[word] = parse_expr(mm.group(3))
    if 'table_z53' in MUT:      # perturb the z5z3 coefficient of zeta(6,2)
        k = '00000101'
        TABLE[k] = zadd(TABLE[k], {(0, 0, 0, 0, 1): Fr(-1, 5)})
    return sha


def dual(word):
    rv = word[::-1]
    if 'dual_noswap' in MUT:
        return rv
    return ''.join('1' if c == '0' else '0' for c in rv)


def comp_to_word(comp):
    return ''.join('0' * (s - 1) + '1' for s in comp)


def word_to_comp(word):
    assert word.endswith('1')
    return tuple(len(b) + 1 for b in word.split('1')[:-1])


@lru_cache(None)
def zeta_word(word):
    if word in TABLE:
        return TABLE[word]
    d = dual(word)
    if d in TABLE:
        return TABLE[d]
    raise KeyError('no value for word ' + word)


def zeta_poly(p, c=()):
    comp = (p,) + tuple(c)
    if comp[0] < 2:
        raise ValueError('divergent zeta' + str(comp))
    return zeta_word(comp_to_word(comp))


# numerical evaluator: iterated integrals split at 1/2, power series, reflection t -> 1 - t
def hser(word, x, N):
    if not word:
        return mp.mpf(1)
    comp = word_to_comp(word)
    r = len(comp)
    G = None
    for idx in range(r - 1, -1, -1):
        m = comp[idx]
        if idx == r - 1:
            g = [mp.mpf(0)] + [mp.mpf(n) ** (-m) for n in range(1, N + 1)]
        else:
            g = [mp.mpf(0)] + [mp.mpf(n) ** (-m) * G[n - 1] for n in range(1, N + 1)]
        if idx == 0:
            xp = mp.mpf(1)
            tot = mp.mpf(0)
            for n in range(1, N + 1):
                xp *= x
                tot += g[n] * xp
            return tot
        G = [mp.mpf(0)]
        for n in range(1, N + 1):
            G.append(G[-1] + g[n])


def zeta_num(word, N=None):
    N = N or int(mp.mp.dps * 3.4) + 30
    half = mp.mpf(1) / 2
    tot = mp.mpf(0)
    for k in range(len(word) + 1):
        u = word[:k]
        v = word[k:]
        uu = ''.join('1' if c == '0' else '0' for c in u[::-1])
        tot += hser(uu, half, N) * hser(v, half, N)
    return tot


def zpoly_num(zp):
    vals = [mp.zeta(2), mp.zeta(3), mp.zeta(5), mp.zeta(7), None]
    if any(k[4] for k in zp):
        vals[4] = zeta_num('00001001')
    tot = mp.mpf(0)
    for k, c in zp.items():
        t = mp.mpf(c.numerator) / c.denominator
        for i, e in enumerate(k):
            if e:
                t *= vals[i] ** e
        tot += t
    return tot


# ---------------------------------------------------------------------------------------------------------
# stuffle, shuffle, Taylor coefficients
# ---------------------------------------------------------------------------------------------------------
@lru_cache(None)
def qsh(c, d):
    """quasi-shuffle of index tuples: Z_N(c) Z_N(d) = sum mult * Z_N(t), Z_N(c1,...) = sum_{N>=m1>m2>...>=1}"""
    if not c:
        return ((d, 1),)
    if not d:
        return ((c, 1),)
    acc = {}
    for t, m in qsh(c[1:], d):
        k = (c[0],) + t
        acc[k] = acc.get(k, 0) + m
    for t, m in qsh(c, d[1:]):
        k = (d[0],) + t
        acc[k] = acc.get(k, 0) + m
    if 'stuffle_diag' not in MUT:
        for t, m in qsh(c[1:], d[1:]):
            k = (c[0] + d[0],) + t
            acc[k] = acc.get(k, 0) + m
    return tuple(acc.items())


@lru_cache(None)
def shf(u, v):
    if not u:
        return ((v, 1),)
    if not v:
        return ((u, 1),)
    acc = {}
    for t, m in shf(u[1:], v):
        k = u[0] + t
        acc[k] = acc.get(k, 0) + m
    if 'shuffle_drop' not in MUT:
        for t, m in shf(u, v[1:]):
            k = v[0] + t
            acc[k] = acc.get(k, 0) + m
    return tuple(acc.items())


# Elem: {(zmono(5), p, c): Fr} = sum zmono * n^-p Z_{n-1}(c)
def e_mul(a, b):
    o = {}
    for (z1, p1, c1), q1 in a.items():
        for (z2, p2, c2), q2 in b.items():
            z = tuple(x + y for x, y in zip(z1, z2))
            p = p1 + p2
            for c, m in qsh(c1, c2):
                k = (z, p, c)
                o[k] = o.get(k, 0) + q1 * q2 * m
    return {k: v for k, v in o.items() if v}


def e_add(a, b, s=1):
    for k, v in b.items():
        n = a.get(k, 0) + s * v
        if n:
            a[k] = n
        else:
            a.pop(k, None)
    return a


def e_scale(a, q):
    q = Fr(q)
    return {k: v * q for k, v in a.items()} if q else {}


def e_scalar(q):
    return {(Z0, 0, ()): Fr(q)} if q else {}


def e_sum(el):
    """sum over n >= 1: n^-p Z_{n-1}(c) -> zeta(p, c); returns a zpoly"""
    res = {}
    for (z, p, c), q in el.items():
        zp = zeta_poly(p, c)
        res = zadd(res, zmul({z: q}, zp))
    return res


# Taylor coefficients of a monomial in the holomorphic functions.  Words: f = -H(1), L = H(01), Li3 = H(001), S = H(011)
HWORD = {'f': '1', 'L': '01', 'Li3': '001', 'S': '011', 'Li4': '0001', 'Li5': '00001', 'Li6': '000001', 'Li7': '0000001',
         'S13': '0111', 'S22': '0011', 'S14': '01111', 'S23': '00111', 'S32': '00011'}
HSIGN = {'f': -1, 'L': 1, 'Li3': 1, 'S': 1, 'Li4': 1, 'Li5': 1, 'Li6': 1, 'Li7': 1, 'S13': 1, 'S22': 1, 'S14': 1, 'S23': 1, 'S32': 1}


@lru_cache(None)
def taylor(hexps):
    """hexps = (a, b, c, d) powers of (f, L, Li3, S): the n-th Taylor coefficient as an Elem (n^-p Z_{n-1}(c))"""
    words = {'': Fr(1)}
    sign = 1
    for name, e in zip(HV, hexps):
        for _ in range(e):
            nw = {}
            for w, q in words.items():
                for t, m in shf(w, HWORD[name]):
                    nw[t] = nw.get(t, 0) + q * m
            words = nw
            sign *= HSIGN[name]
    el = {}
    for w, q in words.items():
        if not w:
            raise ValueError('empty monomial has no n >= 1 coefficient')
        comp = word_to_comp(w)
        k = (Z0, comp[0], tuple(comp[1:]))
        el[k] = el.get(k, 0) + q * sign
    return {k: v for k, v in el.items() if v}


# ---------------------------------------------------------------------------------------------------------
# the generating series F_H(b, eps)
# ---------------------------------------------------------------------------------------------------------
def binom_series(k, which):
    """coefficients of u^k (which='u') or v^k ('v') as {(alpha, beta): Fr}, u = (b+eps)/2, v = (b-eps)/2"""
    o = {}
    for beta in range(k + 1):
        c = Fr(comb(k, beta), 2 ** k)
        if which == 'v' and beta % 2:
            c = -c
        o[(k - beta, beta)] = c
    return o


def s_mul(A, B, mul, add, D):
    o = {}
    for (a1, b1), x in A.items():
        for (a2, b2), y in B.items():
            if a1 + b1 + a2 + b2 > D:
                continue
            k = (a1 + a2, b1 + b2)
            t = mul(x, y)
            if k in o:
                o[k] = add(o[k], t)
            else:
                o[k] = t
    return o


def eadd(a, b):
    return e_add(dict(a), b)


def zeadd(a, b):
    return zadd(a, b)


@lru_cache(None)
def Eseries(D):
    """graded pieces E_k, k = 1..D, of E = -sum_k (v^k/k) H_{n-1}^(k) - sum_k ((-1)^(k-1) u^k/k) H_n^(k)
    with coefficients in Elem (words (k,) with p = 0 for H_{n-1}^(k) and (p = k, ()) for n^-k)"""
    Es = {}
    for k in range(1, D + 1):
        vk = binom_series(k, 'v')
        uk = binom_series(k, 'u')
        piece = {}
        for key in set(vk) | set(uk):
            cv = -Fr(1, k) * vk.get(key, 0)
            cu = -Fr((-1) ** (k - 1), k) * uk.get(key, 0)
            if 'en_shift' in MUT:         # H_n in the v product as well
                el = {(Z0, 0, (k,)): cv + cu, (Z0, k, ()): cv + cu}
            else:
                el = {(Z0, 0, (k,)): cv + cu, (Z0, k, ()): cu}
            el = {kk: vv for kk, vv in el.items() if vv}
            if el:
                piece[key] = el
        Es[k] = piece
    return Es


@lru_cache(None)
def Xseries(D):
    """X = exp(E) graded: X_d = (1/d) sum_{k=1}^d k E_k X_{d-k}"""
    Es = Eseries(D)
    X = {0: {(0, 0): e_scalar(1)}}
    for d in range(1, D + 1):
        acc = {}
        for k in range(1, d + 1):
            prod = s_mul(Es[k], X[d - k], e_mul, eadd, D)
            for key, el in prod.items():
                if key in acc:
                    acc[key] = e_add(acc[key], e_scale(el, k))
                else:
                    acc[key] = e_scale(el, k)
        X[d] = {key: e_scale(el, Fr(1, d)) for key, el in acc.items() if el}
    return X


@lru_cache(None)
def Gseries(D):
    """G(b, eps) = Gamma(1+b)/(Gamma(1+u) Gamma(1+v)) as graded {d: {(alpha, beta): zpoly}}"""
    lnG = {}
    for k in range(2, D + 1):
        zk = zeta_poly(k, ())
        s = Fr((-1) ** k, k)
        if 'G_coef' in MUT and k == 3:
            s = -s
        piece = {}
        piece[(k, 0)] = {kk: c * s for kk, c in zk.items()}
        uk = binom_series(k, 'u')
        vk = binom_series(k, 'v')
        for key in set(uk) | set(vk):
            c = -(uk.get(key, 0) + vk.get(key, 0)) * s
            if c:
                piece[key] = zadd(piece.get(key, {}), {kk: cc * c for kk, cc in zk.items()})
        lnG[k] = {key: v for key, v in piece.items() if v}
    G = {0: {(0, 0): zconst(1)}}
    for d in range(1, D + 1):
        acc = {}
        for k in range(2, d + 1):
            prod = s_mul(lnG[k], G[d - k], zmul, zadd, D)
            for key, zp in prod.items():
                sc = {kk: cc * k for kk, cc in zp.items()}
                acc[key] = zadd(acc.get(key, {}), sc)
        G[d] = {key: {kk: cc / d for kk, cc in zp.items()} for key, zp in acc.items() if zp}
    return G


def vser():
    return {(1, 0): Fr(1, 2), (0, 1): Fr(-1, 2)}


@lru_cache(None)
def FH(hexps, D):
    """F_H as {(alpha, beta): zpoly}, all total degrees <= D; hexps = (0,0,0,0) is H = 1"""
    G = Gseries(D)
    if sum(hexps) == 0:
        return {key: zp for d in G for key, zp in G[d].items()}
    T = e_mul(taylor(hexps), {(Z0, 1, ()): Fr(1)})            # a_n / n
    X = Xseries(max(D - 1, 0))
    v = vser()
    S = {}
    for d in range(0, D):
        for key, el in X[d].items():
            for vk, vc in v.items():
                k2 = (key[0] + vk[0], key[1] + vk[1])
                prod = e_mul(el, T)
                zp = e_sum(prod)
                if zp:
                    S[k2] = zadd(S.get(k2, {}), {kk: cc * vc for kk, cc in zp.items()})
    sgn = 1 if 'sign_sum' in MUT else -1
    Fo = {}
    for d in G:
        for gk, gz in G[d].items():
            for sk, sz in S.items():
                k = (gk[0] + sk[0], gk[1] + sk[1])
                if k[0] + k[1] > D:
                    continue
                Fo[k] = zadd(Fo.get(k, {}), {kk: cc * sgn for kk, cc in zmul(gz, sz).items()})
    return {k: z for k, z in Fo.items() if z}


def hweight(hexps):
    return sum(e * w for e, w in zip(hexps, HW))


def mI_pow(m):
    """(-i)^m as (eI, sign)"""
    if 'theta_phase' in MUT:
        r = m % 4
        return [(0, 1), (1, 1), (0, -1), (1, -1)][r]
    r = m % 4
    return [(0, 1), (1, -1), (0, -1), (1, 1)][r]


def integ(pol, jextra=0):
    """(1/pi) * integral over theta in (-pi/2, pi/2) of lt^jextra * pol(theta, lt, f, L, Li3, S, constants)
    -> polynomial in I and z2 .. z53"""
    res = {}
    for m, c in pol.items():
        eI = m[0]
        zexp = m[1:6]
        mth, mlt = m[6], m[7]
        hexps = tuple(m[8:8 + NH])
        j = mlt + jextra
        D = j + mth
        wH = hweight(hexps)
        if D + wH > WMAX:
            raise ValueError('term of weight above WMAX')
        Fz = FH(hexps, WMAX - wH).get((j, mth), {})
        if not Fz:
            continue
        ee, sg = mI_pow(mth)
        fac = c * factorial(j) * factorial(mth) * sg
        for zk, zc in Fz.items():
            zt = tuple(a + b for a, b in zip(zk, zexp))
            ei = eI + ee
            q = fac * zc
            if ei >= 2:
                ei -= 2
                q = -q
            key = (ei,) + zt
            n = res.get(key, 0) + q
            if n:
                res[key] = n
            else:
                res.pop(key, None)
    return res


def ipoly_add(a, b, s=1):
    o = dict(a)
    for k, c in b.items():
        n = o.get(k, 0) + s * c
        if n:
            o[k] = n
        else:
            o.pop(k, None)
    return o


def ipoly_scale(a, q):
    return {k: c * Fr(q) for k, c in a.items()} if q else {}


def re_part(a):
    return {k: c for k, c in a.items() if k[0] == 0}


def im_part(a):
    return {(0,) + k[1:]: c for k, c in a.items() if k[0] == 1}


def fmt_ipoly(a):
    if not a:
        return '0'
    names = ('i', 'z2', 'z3', 'z5', 'z7', 'z53')
    terms = []
    for k in sorted(a):
        mon = '*'.join((n if e == 1 else '%s^%d' % (n, e)) for n, e in zip(names, k) if e)
        terms.append('%s%s' % (a[k], ('*' + mon) if mon else ''))
    return ' + '.join(terms)


def coef8(a):
    """a: real ipoly of weight 8; returns (c1, c2, c3, c4) with a = c1 pi^8 + c2 pi^2 z3^2 + c3 z3 z5 + c4 z53 (z2 = pi^2/6)"""
    c = [Fr(0)] * 4
    for k, q in a.items():
        ei, e2, e3, e5, e7, e53 = k
        if ei:
            raise ValueError('imaginary part')
        if (e2, e3, e5, e7, e53) == (4, 0, 0, 0, 0):
            c[0] += q / 6 ** 4
        elif (e2, e3, e5, e7, e53) == (1, 2, 0, 0, 0):
            c[1] += q / 6
        elif (e2, e3, e5, e7, e53) == (0, 1, 1, 0, 0):
            c[2] += q
        elif (e2, e3, e5, e7, e53) == (0, 0, 0, 0, 1):
            c[3] += q
        else:
            raise ValueError('monomial outside the weight-8 basis: %s' % (k,))
    return tuple(c)


def coefW(a, W):
    """a: real ipoly of weight W (7 or 8) -> coefficients in the basis for value/pi:
    W = 7: (pi^4 z3, pi^2 z5, z7);  W = 8: (pi^8, pi^2 z3^2, z3 z5, z53)"""
    if W == 8:
        return coef8(a)
    c = [Fr(0)] * 3
    for k, q in a.items():
        ei, e2, e3, e5, e7, e53 = k
        if ei:
            raise ValueError('imaginary part')
        if (e2, e3, e5, e7, e53) == (2, 1, 0, 0, 0):
            c[0] += q / 36
        elif (e2, e3, e5, e7, e53) == (1, 0, 1, 0, 0):
            c[1] += q / 6
        elif (e2, e3, e5, e7, e53) == (0, 0, 0, 1, 0):
            c[2] += q
        else:
            raise ValueError('monomial outside the weight-7 basis: %s' % (k,))
    return tuple(c)


# ---------------------------------------------------------------------------------------------------------
# the real generators as polynomials in the holomorphic ones (inversion identities)
# ---------------------------------------------------------------------------------------------------------
def th_pow(n):
    return pc(1, th=n)


def build_gens():
    s3 = -1 if 'conjS_sign' in MUT else 1
    s2 = -1 if 'conjLi3_sign' in MUT else 1
    k3 = Fr(1, 6) if 'K2_third' in MUT else Fr(1, 3)
    g = {}
    # C = i (L - Re L), Re L = th^2 - z2/2
    g['C'] = padd(pmul(I_, L_), pscale(pmul(I_, th_pow(2)), -1), pscale(pmul(I_, Z2), Fr(1, 2)))
    # D3 = Re Li3 + 3/4 z3, conj Li3 = Li3 + 2 i z2 th - (4i/3) th^3
    g['D3'] = padd(LI3, pscale(pmul(I_, pmul(Z2, TH)), s2), pscale(pmul(I_, th_pow(3)), Fr(-2, 3)), pscale(Z3, Fr(3, 4)))
    # P12 = Re S = (S + conj S)/2, conj S = -S + Li3 - 2 i th L + (4i/3) th^3 + z3
    g['P12'] = padd(pscale(LI3, Fr(1, 2)), pscale(pmul(I_, pmul(TH, L_)), -1), pscale(pmul(I_, th_pow(3)), Fr(2, 3)),
                    pscale(Z3, Fr(s3, 2)))
    # K2 = Im S + th^3/3 = (S - conj S)/(2i) + th^3/3
    g['K2'] = padd(pscale(pmul(I_, S_), -1), pscale(pmul(I_, LI3), Fr(1, 2)), pmul(TH, L_), pscale(th_pow(3), -k3),
                   pscale(pmul(I_, Z3), Fr(s3, 2)))
    return g


def conj_map():
    s3 = -1 if 'conjS_sign' in MUT else 1
    s2 = -1 if 'conjLi3_sign' in MUT else 1
    return {
        'I': pscale(I_, -1),
        'f': padd(F_, pscale(pmul(I_, TH), -2)),
        'L': padd(pscale(L_, -1), pscale(Z2, -1), pscale(th_pow(2), 2)),
        'Li3': padd(LI3, pscale(pmul(I_, pmul(Z2, TH)), 2 * s2), pscale(pmul(I_, th_pow(3)), Fr(-4, 3))),
        'S': padd(pscale(S_, -1), LI3, pscale(pmul(I_, pmul(TH, L_)), -2), pscale(pmul(I_, th_pow(3)), Fr(4, 3)),
                  pscale(Z3, s3)),
    }


# ---------------------------------------------------------------------------------------------------------
# #475: conjugation maps and real generators of the weight-8 ring, derived (change C2, C3)
#   S_{n,p}(x) = H(0^n 1^p), x = -e^{2 i th}, d/dth S_{n,p} = 2 i S_{n-1,p}, S_{0,p} = (-f)^p/p!, S_{n,1} = Li_{n+1}.
#   conj S_{n,p} = S_{n,p}(1/x) =: D_{n,p} obeys D' = -2 i D_{n-1,p}, D_{0,p} = (-conj f)^p/p!, conj f = f - 2 i th.
#   Integrate by parts: int th^m S_{k,q} = sum_j (-1)^j m!/(m-j)! th^(m-j) S_{k+j+1,q} / (2 i)^(j+1);
#   the constant is fixed at th = pi/2 (x = 1), where D_{n,p} = S_{n,p}(1) = zeta(n+1, 1^(p-1)) for n >= 1.
# ---------------------------------------------------------------------------------------------------------
SNAME = {(1, 1): 'L', (2, 1): 'Li3', (3, 1): 'Li4', (4, 1): 'Li5', (5, 1): 'Li6', (6, 1): 'Li7', (1, 2): 'S', (1, 3): 'S13',
         (2, 2): 'S22', (1, 4): 'S14', (2, 3): 'S23', (3, 2): 'S32'}
INVS = {v: k for k, v in SNAME.items()}
Z5 = pc(1, z5=1)
Z7 = pc(1, z7=1)


def zpow(zp, e):
    r = zconst(1)
    for _ in range(e):
        r = zmul(r, zp)
    return r


def zp_to_ring(zp):
    res = {}
    for k, c in zp.items():
        if c:
            res[mono(z2=k[0], z3=k[1], z5=k[2], z7=k[3], z53=k[4])] = Fr(c)
    return res


def Sfun(n, p):
    """S_{n,p} as a ring polynomial (n >= 1: the variable; n = 0: (-f)^p/p!; p = 0: 1)"""
    if p == 0:
        return pc(1)
    if n == 0:
        return pscale(ppow(F_, p), Fr((-1) ** p, factorial(p)))
    return pc(1, **{SNAME[(n, p)]: 1})


def anti_theta(poly, last=False):
    """antiderivative in th of a polynomial linear in S_{k,q} (or without holomorphic factor) with polynomial coefficients"""
    inv2i = pscale(I_, Fr(-1, 2))
    res = {}
    for m, c in poly.items():
        mth = m[6]
        hex_ = m[8:8 + NH]
        rest = list(m)
        rest[6] = 0
        for i in range(NH):
            rest[8 + i] = 0
        rest = {tuple(rest): c}
        nh = sum(hex_)
        if nh == 0:
            res = padd(res, pmul(rest, pscale(th_pow(mth + 1), Fr(1, mth + 1))))
            continue
        assert nh == 1 or (nh == hex_[0] and nh >= 1), 'not linear in one S_{k,q}: %s' % (m,)
        if hex_[0] == nh:                       # f^q = (-1)^q q! S_{0,q}
            k, q = 0, nh
            rest = pscale(rest, Fr((-1) ** q * factorial(q)))
        else:
            k, q = INVS[HV[hex_.index(1)]]
        pw = pc(1)
        for j in range(mth + 1):
            pw = pmul(pw, inv2i)
            coef = Fr((1 if ('conjgen_anti' in MUT and last) else (-1) ** j) * (factorial(mth) // factorial(mth - j)))
            res = padd(res, pmul(rest, pmul(pscale(pw, coef), pmul(th_pow(mth - j), Sfun(k + j + 1, q)))))
    return res


def at_pi2(poly):
    """value of a polynomial (linear in S_{k,q}, k >= 1) at th = pi/2, S_{k,q} -> zeta(k+1, 1^(q-1)): a real ring polynomial;
    odd powers of pi and imaginary parts must cancel (raises otherwise)"""
    real = {}
    junk = {}
    for m, c in poly.items():
        eI, zexp, mth, mlt, hex_ = m[0], m[1:6], m[6], m[7], m[8:8 + NH]
        assert mlt == 0 and hex_[0] == 0
        hz = zconst(1)
        for name, e in zip(HV, hex_):
            if e:
                k, q = INVS[name]
                hz = zmul(hz, zpow(zeta_poly(k + 1, (1,) * (q - 1)), e))
        hz = zmul(hz, {tuple(zexp): Fr(c)})
        if mth % 2 == 0:
            hz = zmul(hz, {(mth // 2, 0, 0, 0, 0): Fr(6 ** (mth // 2), 2 ** mth)})
            if eI == 0:
                real = padd(real, zp_to_ring(hz))
            else:
                junk = padd(junk, {(1,) + k_[1:]: v for k_, v in zp_to_ring(hz).items()})
        else:                                   # pi^(mth + 2 e) / (2^mth 6^e), formal: key (eI, pi power, z3.., z53)
            for zk, zc in hz.items():
                e2 = zk[0]
                key = (eI, mth + 2 * e2) + tuple(zk[1:])
                junk = padd(junk, {key: Fr(zc) / (Fr(2) ** mth * Fr(6) ** e2)})
    if junk:
        raise ValueError('value at pi/2 not real: %s' % (list(junk.items())[:2],))
    return real


_CONJ_GEN = {}


def gen_conj(n, p):
    """conj S_{n,p} (n >= 1, p >= 1) as a ring polynomial, by the recursion above"""
    if (n, p) in _CONJ_GEN:
        return _CONJ_GEN[(n, p)]
    # D_{0,p} = sum_k S_{0,k} (2 i th)^(p-k)/(p-k)!   (conj f = f - 2 i th)
    D = {}
    for k in range(p + 1):
        D = padd(D, pmul(Sfun(0, k), pscale(pmul(ppow(I_, p - k), th_pow(p - k)), Fr(2 ** (p - k), factorial(p - k)))))
    for nn in range(1, n + 1):
        D = pscale(pmul(I_, anti_theta(D, nn == n)), -2)      # -2 i * antiderivative
        const = padd(zp_to_ring(zeta_poly(nn + 1, (1,) * (p - 1))), pscale(at_pi2(D), -1))
        if 'conjgen_const' in MUT and nn == n:
            const = pscale(const, 2)
        D = padd(D, const)
    _CONJ_GEN[(n, p)] = D
    return D


def conj_map_ext():
    """conjugation of every holomorphic variable: the hand-coded maps of #413 (f, L, Li3, S) plus the derived ones"""
    cm = conj_map()
    for (n, p), name in SNAME.items():
        if name not in cm:
            cm[name] = gen_conj(n, p)
    return cm


def bernoulli_numbers(N):
    B = [Fr(0)] * (N + 1)
    B[0] = Fr(1)
    for m in range(1, N + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    return B


_BN = bernoulli_numbers(10)


def bern_part(n):
    """Re Li_n (n even) or Im Li_n (n odd) of Li_n(-e^{2 i th}) = Li_n(e^{i phi}), phi = pi + 2 th, from the Bernoulli polynomial
    (-1)^(k-1) (2 pi)^n B_n(phi/2 pi) / (2 n!), k = floor(n/2); B_m(1/2) = (2^(1-m) - 1) B_m; pi^2 = 6 z2"""
    k = n // 2
    pref = Fr((-1) ** (k - 1), 2 * factorial(n))
    if 'bern_sign' in MUT:
        pref = -pref
    poly = {}
    for j in range(n + 1):
        mm = n - j
        if mm % 2:
            continue
        bm = _BN[mm] * (Fr(2) ** (1 - mm) - 1)
        poly = padd(poly, pscale(pmul(th_pow(j), ppow(Z2, mm // 2)), pref * comb(n, j) * bm * 2 ** n * 6 ** (mm // 2)))
    return poly


NIELSEN_GENS = {'K2': (1, 2, 'Q'), 'P12': (1, 2, 'P'), 'P13': (1, 3, 'P'), 'Q13': (1, 3, 'Q'), 'P22': (2, 2, 'P'), 'Q22': (2, 2, 'Q'),
                'P14': (1, 4, 'P'), 'Q14': (1, 4, 'Q'), 'P23': (2, 3, 'P'), 'Q23': (2, 3, 'Q'), 'P32': (3, 2, 'P'), 'Q32': (3, 2, 'Q')}
POLYLOG_GENS = ('C', 'D3', 'G4', 'G5', 'G6', 'G7')
GEN_WEIGHT = {'lt': 1, 'th': 1, 'C': 2, 'D3': 3, 'K2': 3, 'P12': 3, 'G4': 4, 'G5': 5, 'G6': 6, 'G7': 7, 'G8': 8,
              'P13': 4, 'Q13': 4, 'P22': 4, 'Q22': 4, 'P14': 5, 'Q14': 5, 'P23': 5, 'Q23': 5, 'P32': 5, 'Q32': 5}


def build_gens_A():
    """route A: every real generator as a polynomial in the holomorphic variables through the conjugation maps"""
    g = build_gens()
    cm = conj_map_ext()
    inv2i = pscale(I_, Fr(-1, 2))
    half = Fr(1, 2)

    def re_of(var):
        return pscale(padd(pc(1, **{var: 1}), cm[var]), half)

    def im_of(var):
        return pmul(inv2i, padd(pc(1, **{var: 1}), pscale(cm[var], -1)))
    g['G4'] = padd(im_of('Li4'), pscale(pmul(Z3, TH), Fr(3, 2)))
    g['G5'] = padd(re_of('Li5'), pscale(Z5, Fr(15, 16) if 'G5_eta' not in MUT else Fr(7, 8)))
    g['G6'] = im_of('Li6')
    g['G7'] = padd(re_of('Li7'), pscale(Z7, Fr(63, 64)))
    for name, (n, p, kind) in NIELSEN_GENS.items():
        if name in g:
            continue
        var = SNAME[(n, p)]
        g[name] = re_of(var) if kind == 'P' else im_of(var)
    if 'PQ_swap' in MUT:
        g['P13'], g['Q13'] = g['Q13'], g['P13']
    return g


def build_gens_B():
    """route B: the polylog-type generators from the Bernoulli polynomials (no conjugation map); the Nielsen-type ones are
    returned as (variable, kind, extra polynomial) to be taken as Re / Im of a single holomorphic function"""
    ni = pscale(I_, -1)
    g = {}
    R = {n: bern_part(n) for n in (2, 4, 6)}
    J = {n: bern_part(n) for n in (3, 5, 7)}

    def imag_even(Lv, n):
        return pmul(ni, padd(Lv, pscale(R[n], -1)))

    def real_odd(Lv, n):
        return padd(Lv, pscale(pmul(I_, J[n]), -1))
    g['C'] = pscale(imag_even(L_, 2), -1)
    g['D3'] = padd(real_odd(LI3, 3), pscale(Z3, Fr(3, 4)))
    g['G4'] = padd(imag_even(pc(1, Li4=1), 4), pscale(pmul(Z3, TH), Fr(3, 2)))
    g['G5'] = padd(real_odd(pc(1, Li5=1), 5), pscale(Z5, Fr(15, 16)))
    g['G6'] = imag_even(pc(1, Li6=1), 6)
    g['G7'] = padd(real_odd(pc(1, Li7=1), 7), pscale(Z7, Fr(63, 64)))
    return g


# ---------------------------------------------------------------------------------------------------------
# numerical definitions (mpmath); independent of the derivation
# ---------------------------------------------------------------------------------------------------------
def S12(x):
    return mp.quad(lambda s: mp.log(1 - x * s) ** 2 / s, [0, 1]) / 2


def K2num(th):
    if th <= mp.pi / 4:
        return mp.quad(lambda t: mp.log(2 * mp.cos(t)) ** 2, [0, th])
    return mp.pi ** 3 / 24 - mp.quad(lambda s: mp.log(2 * mp.sin(s)) ** 2, [0, mp.pi / 2 - th])


def realdefs(th):
    th = mp.mpf(th)
    x = -mp.exp(2j * th)
    d = {}
    d['th'] = th
    d['lt'] = mp.log(2 * mp.cos(th))
    d['C'] = mp.clsin(2, mp.pi - 2 * th)
    d['D3'] = mp.clcos(3, mp.pi - 2 * th) + mp.mpf(3) / 4 * mp.zeta(3)
    S = S12(x)
    d['S'] = S
    d['P12'] = S.real
    d['K2'] = K2num(th)
    d['x'] = x
    return d


def holvals(th):
    th = mp.mpf(th)
    x = -mp.exp(2j * th)
    v = {'I': mp.mpc(0, 1), 'th': th, 'lt': mp.log(2 * mp.cos(th)),
         'z2': mp.zeta(2), 'z3': mp.zeta(3), 'z5': mp.zeta(5), 'z7': mp.zeta(7), 'z53': mp.mpf(0) + zeta_num('00001001'),
         'f': mp.log(1 - x), 'L': mp.polylog(2, x), 'Li3': mp.polylog(3, x), 'S': S12(x)}
    return v


# ---------------------------------------------------------------------------------------------------------
# #475 numerical definitions (mpmath only, from the definitions: clcos / clsin, polylog, the integral of the Nielsen function)
# ---------------------------------------------------------------------------------------------------------
def eta_(n):
    return (1 - mp.mpf(2) ** (1 - n)) * mp.zeta(n)


def nielsen_x(n, p, x):
    """S_{n,p}(x) = (-1)^(n+p-1)/((n-1)! p!) int_0^1 ln^(n-1)(t) ln^p(1 - x t) dt/t"""
    f = lambda t: mp.log(t) ** (n - 1) * mp.log(1 - x * t) ** p / t
    return (-1) ** (n + p - 1) * mp.quad(f, [0, mp.mpf(1) / 2, 1]) / (factorial(n - 1) * factorial(p))


def nielsen_s(n, p, s):
    """S_{n,p}(e^{-2 i s}) = S_{n,p}(-e^{2 i th}), s = pi/2 - th, written so that nothing cancels as s -> 0:
    1 - x t = (1 - x) + x tau with tau = 1 - t on t in [1/2, 1], 1 - x = 2 i sin(s) e^{-i s}"""
    x = mp.expj(-2 * s)
    w = 2j * mp.sin(s) * mp.expj(-s)
    lo = lambda t: mp.log(t) ** (n - 1) * mp.log(1 - x * t) ** p / t
    hi = lambda tau: mp.log1p(-tau) ** (n - 1) * mp.log(w + x * tau) ** p / (1 - tau)
    cut = [0, min(2 * s, mp.mpf(1) / 4), mp.mpf(1) / 2] if s < mp.mpf(1) / 8 else [0, mp.mpf(1) / 2]
    return (-1) ** (n + p - 1) * (mp.quad(lo, [0, mp.mpf(1) / 2]) + mp.quad(hi, cut)) / (factorial(n - 1) * factorial(p))


def K2_s(s):
    """K2 = int_0^th ln^2(2 cos t) dt at th = pi/2 - s, from s (pi^3/24 - int_0^s ln^2(2 sin u) du for s <= pi/4)"""
    if s <= mp.pi / 4:
        return mp.pi ** 3 / 24 - mp.quad(lambda u: mp.log(2 * mp.sin(u)) ** 2, [0, s])
    return mp.quad(lambda t: mp.log(2 * mp.cos(t)) ** 2, [0, mp.pi / 2 - s])


def numgens_s(s, need):
    """real generators at th = pi/2 - s from mpmath alone, every function built from s"""
    s = mp.mpf(s)
    th = mp.pi / 2 - s
    a = 2 * s
    d = {'th': th, 'lt': mp.log(2 * mp.sin(s))}
    if 'C' in need:
        d['C'] = mp.clsin(2, a)
    if 'D3' in need:
        d['D3'] = mp.clcos(3, a) + eta_(3)
    if 'G4' in need:
        d['G4'] = -mp.clsin(4, a) + 2 * eta_(3) * th * (-1 if 'quad_G4_sign' in MUT else 1)
    if 'G5' in need:
        d['G5'] = mp.clcos(5, a) + eta_(5)
    if 'G6' in need:
        d['G6'] = -mp.clsin(6, a)
    if 'G7' in need:
        d['G7'] = mp.clcos(7, a) + eta_(7)
    if 'K2' in need:
        d['K2'] = K2_s(s)
    for name, (n, p, kind) in NIELSEN_GENS.items():
        if name in need and name != 'K2':
            S = nielsen_s(n, p, s)
            d[name] = S.real if kind == 'P' else S.imag
    return d


def holvals_ext(th):
    """values of every ring variable at th (direct definitions)"""
    th = mp.mpf(th)
    x = -mp.exp(2j * th)
    v = holvals(th)
    for n in (4, 5, 6, 7):
        v['Li%d' % n] = mp.polylog(n, x)
    for (n, p), name in SNAME.items():
        if p > 1 and name not in v:
            v[name] = nielsen_x(n, p, x)
    return v


def numgens_th(th, need):
    th = mp.mpf(th)
    return numgens_s(mp.pi / 2 - th, need)


def parse_key(k):
    out_ = {}
    if k == '1':
        return out_
    for tok in k.split('*'):
        m = re.fullmatch(r'([A-Za-z]+\d*)(?:\^(\d+))?', tok)
        if not m:
            raise ValueError('cannot parse key ' + k)
        out_[m.group(1)] = out_.get(m.group(1), 0) + int(m.group(2) or 1)
    return out_


def key_weight(mon):
    return sum(GEN_WEIGHT[g] * e for g, e in mon.items())


def n_nielsen(mon):
    return sum(e for g, e in mon.items() if g in NIELSEN_GENS)


OLD_GENS = ('lt', 'th', 'C', 'D3', 'K2', 'P12')
_GA = {}
_GB = {}


def gens_A():
    if not _GA:
        _GA.update(build_gens_A())
    return _GA


def gens_B():
    if not _GB:
        _GB.update(build_gens_B())
    return _GB


def entry_forms(key):
    """closed forms of the master <key> = int_0^{pi/2} key dth, as coefficients of value/pi in (pi^8, pi^2 z3^2, z3 z5, z53):
    route A (every generator through the conjugation maps), route B (polylog types from Bernoulli polynomials, at most one
    Nielsen type taken as Re / Im of its holomorphic function); also the parts that must vanish"""
    mon = parse_key(key)
    j = mon.get('lt', 0)
    a = mon.get('th', 0)
    gA, gB = gens_A(), gens_B()
    half = Fr(1, 2)
    polA = th_pow(a)
    polB = th_pow(a)
    for g, e in mon.items():
        if g in ('lt', 'th'):
            continue
        polA = pmul(polA, ppow(gA[g], e))
        if g in POLYLOG_GENS:
            polB = pmul(polB, ppow(gB[g], e))
    vA = integ(polA, j)
    imA = im_part(vA)
    hf = 1 if 'half_factor' in MUT else half
    cA = coef8(ipoly_scale(re_part(vA), hf))
    nN = n_nielsen(mon)
    cB = None
    extra = [imA]
    if nN == 0:
        vB = integ(polB, j)
        cB = coef8(ipoly_scale(re_part(vB), hf))
        extra.append(im_part(vB))
    elif nN == 1:
        N = [g for g in mon if g in NIELSEN_GENS][0]
        n_, p_, kind = NIELSEN_GENS[N]
        e = integ(pmul(polB, pc(1, **{SNAME[(n_, p_)]: 1})), j)
        if kind == 'P':
            B_re = re_part(e)
            extra.append(im_part(e))
        else:
            B_re = im_part(e)
            extra.append(re_part(e))
        if N == 'K2':
            e3 = integ(pmul(polB, th_pow(3)), j)
            B_re = ipoly_add(B_re, ipoly_scale(re_part(e3), Fr(1, 3)))
            extra.append(im_part(e3))
        cB = coef8(ipoly_scale(B_re, hf))
    return cA, cB, all(not x for x in extra)


def fmt_c8(c):
    names = ('π⁸', 'π²ζ₃²', 'ζ₃ζ₅', 'ζ(5,3)')
    t = ['%s %s' % (str(x), n) for x, n in zip(c, names) if x]
    return ' + '.join(t) if t else '0'


# ---------------------------------------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------------------------------------
def admissible_words(w):
    return ['0' + ''.join(t) + '1' for t in itertools.product('01', repeat=w - 2)]


def part_tab():
    out('== tab: the Data Mine table and my own duality, evaluator ==')
    sha = load_table()
    check('TAB1 sha256 of mzvlow.h', sha == TABLE_SHA, sha[:16])
    cnt = {}
    for w in TABLE:
        cnt[len(w)] = cnt.get(len(w), 0) + 1
    check('TAB1 entries per weight 2..8 = 1,1,3,4,10,16,36', [cnt.get(w, 0) for w in range(2, 9)] == [1, 1, 3, 4, 10, 16, 36],
          str([cnt.get(w, 0) for w in range(2, 9)]))
    ok = True
    ndual = 0
    nmiss = 0
    for w in range(2, 9):
        for word in admissible_words(w):
            if word in TABLE:
                continue
            if dual(word) in TABLE:
                ndual += 1
            else:
                nmiss += 1
    check('TAB2 every admissible word of weight 2..8 is direct or dual to a direct one (127 = 71 + 56)',
          nmiss == 0 and ndual == 56, 'direct %d, by duality %d, missing %d' % (len(TABLE), ndual, nmiss))
    # evaluator against classical values
    mp.mp.dps = 45
    cl = [('01', mp.zeta(2)), ('001', mp.zeta(3)), ('011', mp.zeta(3)), ('0011', mp.pi ** 4 / 360),
          ('0101', mp.mpf(3) / 4 * mp.zeta(4)), ('00101', 3 * mp.zeta(2) * mp.zeta(3) - mp.mpf(11) / 2 * mp.zeta(5)),
          ('00000001', mp.zeta(8)), ('00000011', None)]
    err = max(abs(zeta_num(w) - v) for w, v in cl if v is not None)
    check('TAB3 evaluator against 7 classical values', err < mp.mpf(10) ** -40, mp.nstr(err, 3))
    # evaluator against brute-force sums (outer index power >= 4: tail ~ N^-3)
    N = 4000
    def brute(comp):
        # nested sum by cumulative arrays in floats via mp at low precision
        r = len(comp)
        G = None
        for idx in range(r - 1, -1, -1):
            m = comp[idx]
            g = [0.0] + [n ** (-m) if idx == r - 1 else n ** (-m) * G[n - 1] for n in range(1, N + 1)]
            if idx == 0:
                return sum(g)
            G = [0.0]
            for n in range(1, N + 1):
                G.append(G[-1] + g[n])
    errs = []
    for comp in [(5, 3), (4, 4), (6, 2), (4, 2, 2), (5, 1, 2), (4, 3, 1), (7, 1)]:
        errs.append(abs(float(zeta_num(comp_to_word(comp))) - brute(comp)))
    check('TAB3b evaluator against brute-force partial sums (N = 4000), 7 values with outer power >= 4', max(errs) < 1e-9,
          '%.2e' % max(errs))
    # the 127 closed forms against the evaluator
    mp.mp.dps = 40
    worst = mp.mpf(0)
    for w in range(2, 9):
        for word in admissible_words(w):
            try:
                d = abs(zpoly_num(zeta_word(word)) - zeta_num(word))
            except KeyError:
                d = mp.mpf(1)
            worst = max(worst, d)
    check('TAB4 all 127 admissible values (table or my duality) against the evaluator, 40 digits',
          worst < mp.mpf(10) ** -33, mp.nstr(worst, 3))
    # stuffle and shuffle on the table values themselves (weight 8, products of lower weights)
    def zprod(a, b):
        return zmul(a, b)
    nbad = 0
    ntest = 0
    for (c1, c2) in [((2,), (6,)), ((3,), (5,)), ((2,), (3, 3)), ((2, 2), (4,)), ((3,), (2, 3)), ((4,), (2, 2)), ((2, 3), (3,))]:
        if sum(c1) + sum(c2) != 8:
            continue
        lhs = zprod(zeta_poly(c1[0], c1[1:]), zeta_poly(c2[0], c2[1:]))
        rhs = {}
        for t, m in qsh(c1, c2):
            rhs = zadd(rhs, {k: v * m for k, v in zeta_poly(t[0], t[1:]).items()})
        ntest += 1
        if zadd(lhs, rhs, -1):
            nbad += 1
    check('TAB6 stuffle products of table values at weight 8 (%d products, exact)' % ntest, nbad == 0)
    nbad = 0
    ntest = 0
    for (u, v) in [('01', '000001'), ('001', '00001'), ('01', '00011'), ('0011', '0101'), ('001', '00101'), ('011', '00011'),
                   ('00001', '001'), ('0001', '0011')]:
        if len(u) + len(v) != 8:
            continue
        lhs = zmul(zeta_word(u), zeta_word(v))
        rhs = {}
        for t, m in shf(u, v):
            rhs = zadd(rhs, {k: c * m for k, c in zeta_word(t).items()})
        ntest += 1
        if zadd(lhs, rhs, -1):
            nbad += 1
    check('TAB7 shuffle products of table values at weight 8 (%d products, exact)' % ntest, nbad == 0)


def nested(c, N):
    """Z_N(c) = sum_{N>=m1>m2>...>=1} prod m_i^-c_i, exact"""
    if not c:
        return Fr(1)
    return sum(Fr(1, m ** c[0]) * nested(c[1:], m - 1) for m in range(1, N + 1))


def elem_at(el, n):
    """value of an Elem (no zeta part) at n"""
    t = Fr(0)
    for (z, p, c), q in el.items():
        assert z == Z0
        t += q * Fr(1, n ** p) * nested(c, n - 1)
    return t


def part_alg():
    out('== alg: stuffle, shuffle, Taylor coefficients, the n-th term, G ==')
    # stuffle against exact nested sums
    bad = 0
    tot = 0
    tuples = [t for k in range(0, 4) for t in itertools.product((1, 2, 3), repeat=k) if sum(t) <= 6]
    for c in tuples:
        for d in tuples:
            if sum(c) + sum(d) > 8:
                continue
            for N in (7, 11):
                lhs = nested(c, N) * nested(d, N)
                rhs = sum(m * nested(t, N) for t, m in qsh(c, d))
                tot += 1
                bad += lhs != rhs
    check('ALG1 stuffle products against exact nested sums, N = 7, 11 (%d products)' % tot, bad == 0, 'bad %d' % bad)
    # shuffle: H(u) H(v) series
    NN = 14
    def hcoef(word, n):
        comp = word_to_comp(word)
        return Fr(1, n ** comp[0]) * nested(comp[1:], n - 1)
    def conv(a, b):
        return [sum(a[k] * b[n - k] for k in range(1, n)) if n >= 2 else Fr(0) for n in range(NN + 1)]
    bad = 0
    tot = 0
    words = ['1', '01', '001', '011', '0001', '0011', '0101', '0111', '1', '11', '101', '0111']
    for u in words:
        for v in words:
            a = [Fr(0)] + [hcoef(u, n) for n in range(1, NN + 1)]
            b = [Fr(0)] + [hcoef(v, n) for n in range(1, NN + 1)]
            lhs = conv(a, b)
            for n in range(2, NN + 1):
                rhs = sum(m * hcoef(t, n) for t, m in shf(u, v))
                tot += 1
                bad += lhs[n] != rhs
    check('ALG2 shuffle products against Cauchy convolutions of the series, n <= 14 (%d)' % tot, bad == 0, 'bad %d' % bad)
    # Taylor coefficients of monomials in f, L, Li3, S against series built from the definitions
    base = {
        'f': [Fr(0)] + [Fr(-1, n) for n in range(1, NN + 1)],
        'L': [Fr(0)] + [Fr(1, n ** 2) for n in range(1, NN + 1)],
        'Li3': [Fr(0)] + [Fr(1, n ** 3) for n in range(1, NN + 1)],
        'S': [Fr(0)] + [sum((Fr(1, k) for k in range(1, n)), Fr(0)) / n ** 2 for n in range(1, NN + 1)],
    }
    bad = 0
    tot = 0
    for hexps in itertools.product(range(4), range(3), range(2), range(2)):
        wH = hweight(hexps)
        if wH == 0 or wH > 8:
            continue
        ser = [Fr(1)] + [Fr(0)] * NN
        for name, e in zip(HV, hexps):
            for _ in range(e):
                ser = [sum(ser[k] * base[name][n - k] for k in range(0, n + 1)) for n in range(NN + 1)]
        tay = taylor(hexps)
        for n in range(1, NN + 1):
            tot += 1
            bad += elem_at(tay, n) != ser[n]
    check('ALG3 Taylor coefficients of the monomials of weight <= 8 against the series of the definitions, n <= 14 (%d)' % tot,
          bad == 0, 'bad %d' % bad)
    # the n-th term (v/n) prod(1 - v/j)/prod(1 + u/j) against direct expansion
    D = 7
    X = Xseries(D)
    v = vser()
    bad = 0
    tot = 0
    for n in range(1, 7):
        # direct series in (b, eps): (v/n) * prod_{j<n}(1 - v/j) * prod_{j<=n} 1/(1+u/j)
        def mul(A, B):
            o = {}
            for (a1, b1), x in A.items():
                for (a2, b2), y in B.items():
                    if a1 + b1 + a2 + b2 <= D:
                        o[(a1 + a2, b1 + b2)] = o.get((a1 + a2, b1 + b2), 0) + x * y
            return o
        ser = {(1, 0): Fr(1, 2 * n), (0, 1): Fr(-1, 2 * n)}
        for j in range(1, n):
            ser = mul(ser, {(0, 0): Fr(1), (1, 0): Fr(-1, 2 * j), (0, 1): Fr(1, 2 * j)})
        for j in range(1, n + 1):
            geo = {(0, 0): Fr(1)}
            term = {(0, 0): Fr(1)}
            for _ in range(D):
                term = mul(term, {(1, 0): Fr(-1, 2 * j), (0, 1): Fr(-1, 2 * j)})
                for k, c in term.items():
                    geo[k] = geo.get(k, 0) + c
            ser = mul(ser, geo)
        mine = {}
        for d in range(0, D):
            for key, el in X[d].items():
                val = elem_at(el, n)
                for vk, vc in v.items():
                    k2 = (key[0] + vk[0], key[1] + vk[1])
                    mine[k2] = mine.get(k2, 0) + val * vc / n
        for key in set(ser) | set(mine):
            if key[0] + key[1] > D:
                continue
            tot += 1
            bad += ser.get(key, 0) != mine.get(key, 0)
    check('ALG4 the n-th term (v/n) exp(E) against direct expansion of the product, n <= 6, degree <= 7 (%d coefficients)' % tot,
          bad == 0, 'bad %d' % bad)
    # G against mpmath
    mp.mp.dps = 30
    b, e = mp.mpf('0.013'), mp.mpf('0.021')
    G = Gseries(8)
    val = mp.mpf(0)
    for d in G:
        for (al, be), zp in G[d].items():
            val += zpoly_num(zp) * b ** al * e ** be
    u, vv = (b + e) / 2, (b - e) / 2
    exact = mp.gamma(1 + b) / (mp.gamma(1 + u) * mp.gamma(1 + vv))
    check('ALG5 G(b, eps) through degree 8 against Gamma ratio at (0.013, 0.021)', abs(val - exact) < mp.mpf(10) ** -17,
          mp.nstr(abs(val - exact), 3))
    mp.mp.dps = 40


def part_alg6():
    out('== alg6: the generating function against quadrature of its definition ==')
    # generating function F_H against quadrature.  The series stops at degree D = 8 - weight, so the residual of
    # q(t) - series(t) at the points t (b, eps) must scale as t^(D+1): a wrong coefficient of degree d <= D would
    # scale as t^d.
    mp.mp.dps = 30
    b0, e0 = mp.mpf('1'), mp.mpf('0.7')
    allok = True
    det = []
    cases = [((1, 0, 0, 0), 'f'), ((0, 1, 0, 0), 'L'), ((0, 0, 1, 0), 'Li3'), ((0, 0, 0, 1), 'S'), ((1, 1, 0, 0), 'fL'),
             ((0, 1, 1, 0), 'L Li3'), ((0, 2, 0, 0), 'L^2'), ((2, 0, 0, 0), 'f^2'), ((0, 1, 0, 1), 'L S'),
             ((1, 0, 1, 0), 'f Li3'), ((0, 0, 1, 1), 'Li3 S')]
    for hexps, name in cases:
        Dg = WMAX - hweight(hexps)
        Fz = FH(hexps, Dg)
        res = []
        for t in (mp.mpf('0.04'), mp.mpf('0.02')):
            b, e = t * b0, t * e0
            val = mp.mpf(0)
            for (al, be), zp in Fz.items():
                val += zpoly_num(zp) * b ** al * e ** be
            def integrand(x_):
                x = -mp.exp(2j * x_)
                vals = {'f': mp.log(1 - x), 'L': mp.polylog(2, x), 'Li3': mp.polylog(3, x), 'S': S12(x)}
                H = mp.mpf(1)
                for nm, ee in zip(HV, hexps):
                    H *= vals[nm] ** ee
                return (2 * mp.cos(x_)) ** b * mp.exp(1j * e * x_) * H
            q = mp.quad(integrand, [-mp.pi / 2, 0, mp.pi / 2]) / mp.pi
            res.append(abs(q - val))
        ratio = res[0] / res[1] if res[1] else mp.inf
        want = 2 ** (Dg + 1)
        ok = (res[0] < mp.mpf('1e-5')) and (0.6 * want < ratio < 1.6 * want)
        det.append('%s D=%d r=%.1f/%d' % (name, Dg, float(ratio), want))
        allok &= ok
    check('ALG6 F_H from the series (degree <= 8 - weight) against quadrature of the definition: residual scales as t^(D+1)',
          allok, '; '.join(det))
    mp.mp.dps = 40


def monomial_pol(hexps):
    p = pc(1)
    for name, e in zip(HV, hexps):
        p = pmul(p, ppow(pc(1, **{name: 1}), e))
    return p


def hmonos(maxw):
    res = []
    for a in range(maxw + 1):
        for b in range(maxw // 2 + 1):
            for c in range(maxw // 3 + 1):
                for d in range(maxw // 3 + 1):
                    if 1 <= a + 2 * b + 3 * c + 3 * d <= maxw:
                        res.append((a, b, c, d))
    return res


def part_plant():
    out('== plant: exact controls with known answers (no master of weight 7 or 8 enters) ==')
    # PL-F: H = f^m against the same integrand with f = lt + i th (n = 0 term only: G)
    bad = 0
    tot = 0
    first = []
    for m in range(1, 9):
        for j in range(0, 9 - m):
            for k in range(0, 9 - m - j):
                pol = pmul(ppow(F_, m), pmul(ppow(LT, j), ppow(TH, k)))
                a = integ(pol)
                b = integ(psubst(pol, {'f': padd(LT, pmul(I_, TH))}))
                tot += 1
                if ipoly_add(a, b, -1):
                    bad += 1
                    first.append((m, j, k))
    check('PL-F f^m against (lt + i th)^m, all lt^j th^k with j + k + m <= 8 (%d integrals, exact)' % tot, bad == 0,
          'bad %d %s' % (bad, first[:3]))
    # PL-L, PL-Li3
    bad = 0
    tot = 0
    for j in range(0, 7):
        for k in range(0, 7 - j, 1):
            if j + k + 2 <= 8 and k % 2 == 0:
                a = integ(pmul(L_, pmul(ppow(LT, j), ppow(TH, k))))
                b = integ(pmul(padd(th_pow(2), pscale(Z2, Fr(-1, 2))), pmul(ppow(LT, j), ppow(TH, k))))
                tot += 1
                bad += bool(ipoly_add(a, b, -1))
    check('PL-L even k: engine(lt^j th^k L) = integral of lt^j th^k (th^2 - z2/2)  (%d, exact)' % tot, bad == 0, 'bad %d' % bad)
    bad = 0
    tot = 0
    for j in range(0, 6):
        for k in range(0, 6 - j):
            if j + k + 3 <= 8 and k % 2 == 1:
                a = integ(pmul(LI3, pmul(ppow(LT, j), ppow(TH, k))))
                b = integ(pmul(pmul(I_, padd(pscale(pmul(Z2, TH), -1), pscale(th_pow(3), Fr(2, 3)))),
                               pmul(ppow(LT, j), ppow(TH, k))))
                tot += 1
                bad += bool(ipoly_add(a, b, -1))
    check('PL-Li3 odd k: engine(lt^j th^k Li3) = i integral of lt^j th^k (-z2 th + 2 th^3/3)  (%d, exact)' % tot, bad == 0, 'bad %d' % bad)
    # PL-CONJ
    cm = conj_map()
    bad = 0
    tot = 0
    by_w = {}
    first = []
    t0 = time.time()
    for hexps in hmonos(8):
        wH = hweight(hexps)
        H = monomial_pol(hexps)
        Hbar = psubst(H, cm)
        for W in range(max(wH, 5), 9):
            for k in range(0, W - wH + 1):
                j = W - wH - k
                base = pmul(ppow(LT, j), ppow(TH, k))
                v1 = integ(pmul(base, H))
                v2 = integ(pmul(base, Hbar))
                rel = ipoly_add(v1, v2, -1 if k % 2 == 0 else 1)
                tot += 1
                by_w[W] = by_w.get(W, 0) + 1
                if rel:
                    bad += 1
                    if len(first) < 4:
                        first.append((hexps, j, k, fmt_ipoly(rel)[:60]))
    check('PL-CONJ  int(lt^j th^k H) = (-1)^k int(lt^j th^k conj H) for every monomial H of weight <= 8, W = 5..8 (%d identities, exact; W: %s)'
          % (tot, ' '.join('%d:%d' % (w, by_w[w]) for w in sorted(by_w))), bad == 0, 'bad %d %s [%.0f s]' % (bad, first, time.time() - t0))


# ---- the masters ----
def Rr(pol, j):
    return re_part(integ(pol, j))


def Ii(pol, j):
    return im_part(integ(pol, j))


def discarded(pol, j, part):
    v = integ(pol, j)
    return im_part(v) if part == 're' else re_part(v)


def spec_values(name, j):
    """returns (A, B, extra): A and B the full-circle values / pi by routes A and B (real ipolys),
    extra: the parts route B discards, which must vanish"""
    g = build_gens()
    C, D3, P12, K2 = g['C'], g['D3'], g['P12'], g['K2']
    half = Fr(1, 2)
    zero_extra = []
    if name == 'D3':
        A = integ(pmul(D3, pc(1)), j)
        e = integ(LI3, j)
        B = ipoly_add(re_part(e), integ(pscale(Z3, Fr(3, 4)), j))
        zero_extra.append(im_part(e))
    elif name == 'thC':
        A = integ(pmul(TH, C), j)
        e = integ(pmul(F_, L_), j)
        B = ipoly_add(re_part(e), integ(padd(th_pow(2), pscale(Z2, Fr(-1, 2))), j + 1), -1)
        zero_extra.append(im_part(e))
    elif name == 'th3C':
        A = integ(pmul(th_pow(3), C), j)
        e = integ(pmul(th_pow(2), pmul(F_, L_)), j)
        B = ipoly_add(re_part(e), integ(pmul(th_pow(2), padd(th_pow(2), pscale(Z2, Fr(-1, 2)))), j + 1), -1)
        zero_extra.append(im_part(e))
    elif name == 'thK2':
        A = integ(pmul(TH, K2), j)
        e = integ(pmul(TH, S_), j)
        B = ipoly_add(im_part(e), ipoly_scale(integ(th_pow(4), j), Fr(1, 3)))
        zero_extra.append(re_part(e))
    elif name == 'CK2':
        A = integ(pmul(C, K2), j)
        e = integ(pmul(C, S_), j)
        B = ipoly_add(im_part(e), ipoly_scale(integ(pmul(th_pow(3), C), j), Fr(1, 3)))
        zero_extra.append(re_part(e))
    elif name == 'P12':
        A = integ(P12, j)
        e = integ(S_, j)
        B = re_part(e)
        zero_extra.append(im_part(e))
    elif name == 'thCP12':
        A = integ(pmul(TH, pmul(C, P12)), j)
        e = integ(pmul(TH, pmul(C, S_)), j)
        B = re_part(e)
        zero_extra.append(im_part(e))
    else:
        raise KeyError(name)
    return A, B, zero_extra


def master_coeffs(name, j, W):
    A, B, extra = spec_values(name, j)
    imA = im_part(A)
    A_re, B_re = re_part(A), B
    cA = coefW(ipoly_scale(A_re, half := Fr(1, 2)) if 'half_factor' not in MUT else A_re, W)
    cB = coefW(ipoly_scale(B_re, Fr(1, 2)) if 'half_factor' not in MUT else B_re, W)
    return cA, cB, imA, extra


SPEC7 = [('D3', 4, '<lt^4 D3>', (Fr(-43, 384), Fr(48, 384), Fr(7560, 384))),
         ('thC', 4, '<lt^4 th C>', (Fr(-43, 320), Fr(-20, 320), Fr(5400, 320))),
         ('thK2', 3, '<lt^3 th K2>', (Fr(-16, 384), Fr(48, 384), Fr(837, 384))),
         ('CK2', 2, '<lt^2 C K2>', (Fr(-19, 960), Fr(120, 960), Fr(1050, 960))),
         ('P12', 4, '<lt^4 P12>', (Fr(8, 96), Fr(12, 96), Fr(-675, 96)))]
SPEC8 = [('thCP12', 2, '<lt^2 th C P12>'), ('CK2', 3, '<lt^3 C K2>'), ('th3C', 3, '<lt^3 th^3 C>'),
         ('thK2', 4, '<lt^4 th K2>'), ('D3', 5, '<lt^5 D3>'), ('th3C_dummy', 0, '')][:5] + [('thC', 5, '<lt^5 th C>')]
REAL = {
    'D3': lambda d, j: d['lt'] ** j * d['D3'],
    'thC': lambda d, j: d['lt'] ** j * d['th'] * d['C'],
    'th3C': lambda d, j: d['lt'] ** j * d['th'] ** 3 * d['C'],
    'thK2': lambda d, j: d['lt'] ** j * d['th'] * d['K2'],
    'CK2': lambda d, j: d['lt'] ** j * d['C'] * d['K2'],
    'P12': lambda d, j: d['lt'] ** j * d['P12'],
    'thCP12': lambda d, j: d['lt'] ** j * d['th'] * d['C'] * d['P12'],
}
NEED = {'D3': ('lt', 'D3'), 'thC': ('lt', 'th', 'C'), 'th3C': ('lt', 'th', 'C'), 'thK2': ('lt', 'th', 'K2'),
        'CK2': ('lt', 'C', 'K2'), 'P12': ('lt', 'P12'), 'thCP12': ('lt', 'th', 'C', 'P12')}


def realdefs_need(th, need):
    th = mp.mpf(th)
    d = {'th': th}
    if 'lt' in need:
        d['lt'] = mp.log(2 * mp.cos(th))
    if 'C' in need:
        d['C'] = mp.clsin(2, mp.pi - 2 * th)
    if 'D3' in need:
        d['D3'] = mp.clcos(3, mp.pi - 2 * th) + mp.mpf(3) / 4 * mp.zeta(3)
    if 'P12' in need:
        d['P12'] = S12(-mp.exp(2j * th)).real
    if 'K2' in need:
        d['K2'] = K2num(th)
    return d


def quad_master(name, j, dps=25):
    mp.mp.dps = dps
    f = lambda t: REAL[name](realdefs_need(t, NEED[name]), j)
    v = mp.quad(f, [0, mp.pi / 4, mp.pi / 2]) / mp.pi
    mp.mp.dps = 40
    return v


def cnum(c, W):
    if W == 8:
        z2, z3, z5, z53 = mp.zeta(2), mp.zeta(3), mp.zeta(5), zeta_num('00001001')
        return c[0] * mp.pi ** 8 + c[1] * mp.pi ** 2 * z3 ** 2 + c[2] * z3 * z5 + c[3] * z53
    return c[0] * mp.pi ** 4 * mp.zeta(3) + c[1] * mp.pi ** 2 * mp.zeta(5) + c[2] * mp.zeta(7)


def fr_tuple(c):
    return tuple(str(x) for x in c)


def part_plant7(with_quad=True):
    out('== plant7: the five weight-7 masters of #377 (closed forms from omega6_masters.md, planted truth) ==')
    allA = allB = allIm = True
    for name, j, label, ref in SPEC7:
        cA, cB, imA, extra = master_coeffs(name, j, 7)
        if 'plant7_perturb' in MUT and label == '<lt^4 D3>':
            ref = (ref[0], ref[1], ref[2] + Fr(1, 1000))
        okA, okB = cA == ref, cB == ref
        zero = (not imA) and all(not e for e in extra)
        out('   %s: A = %s  B = %s  expected %s' % (label, fr_tuple(cA), fr_tuple(cB), fr_tuple(ref)))
        check('PL7-A %s route A (inversion identities) = #377 exactly' % label, okA)
        check('PL7-B %s route B (Re/Im, no inversion) = #377 exactly' % label, okB)
        check('PL7-Z %s imaginary / parity-odd parts vanish' % label, zero)
        if with_quad:
            t0 = time.time()
            q = quad_master(name, j)
            d = abs(q - cnum(ref, 7))
            check('PL7-Q %s own quadrature of the definition vs the closed form' % label, d < mp.mpf(10) ** -18,
                  '%s [%.0f s]' % (mp.nstr(d, 3), time.time() - t0))


def part_masters(store):
    out('== masters: the six free weight-8 masters, two routes ==')
    for name, j, label in SPEC8:
        t0 = time.time()
        cA, cB, imA, extra = master_coeffs(name, j, 8)
        out('   %s: A = %s' % (label, fr_tuple(cA)))
        out('   %s: B = %s   [%.0f s]' % (label, fr_tuple(cB), time.time() - t0))
        check('M-AB %s route A = route B (exact)' % label, cA == cB)
        check('M-Z %s imaginary / parity-odd parts vanish' % label, (not imA) and all(not e for e in extra))
        store[label] = (name, j, cA, cB)


def part_quad(store):
    out('== quad: own quadrature of the definitions against the derived closed forms (weight 8) ==')
    for label, (name, j, cA, cB) in store.items():
        t0 = time.time()
        q = quad_master(name, j)
        d = abs(q - cnum(cA, 8))
        check('M-Q %s quadrature vs closed form (route A)' % label, d < mp.mpf(10) ** -17,
              '%s [%.0f s]' % (mp.nstr(d, 3), time.time() - t0))


def part_id():
    out('== id: the polynomial forms of the generators against the definitions (numerical) ==')
    mp.mp.dps = 40
    g = build_gens()
    cm = conj_map()
    worst = {}
    for th in ['0.31', '0.77', '1.13', '1.45']:
        v = holvals(th)
        d = realdefs(th)
        vals = dict(v)
        for key in ('C', 'D3', 'P12', 'K2'):
            e = abs(peval(g[key], vals) - d[key])
            worst[key] = max(worst.get(key, 0), e)
        # f, L, Li3 against their real and imaginary parts
        e1 = abs(v['f'] - (v['lt'] + 1j * v['th']))
        e2 = abs(v['L'] - (v['th'] ** 2 - mp.zeta(2) / 2 - 1j * d['C']))
        e3 = abs(v['Li3'] - (d['D3'] - mp.mpf(3) / 4 * mp.zeta(3) + 1j * (-mp.zeta(2) * v['th'] + 2 * v['th'] ** 3 / 3)))
        worst['f=lt+i th'] = max(worst.get('f=lt+i th', 0), e1)
        worst['L = Re L - iC'] = max(worst.get('L = Re L - iC', 0), e2)
        worst['Li3 = Re + i Im'] = max(worst.get('Li3 = Re + i Im', 0), e3)
        # conjugation identities
        for nm in ('f', 'L', 'Li3', 'S'):
            lhs = mp.conj(v[nm])
            rhs = peval(cm[nm], vals)
            worst['conj ' + nm] = max(worst.get('conj ' + nm, 0), abs(lhs - rhs))
    for key, e in worst.items():
        check('ID %s' % key, e < mp.mpf(10) ** -30, mp.nstr(e, 3))
    # integral of lt^2 over the quarter circle, the constant used in K2 for theta > pi/4
    k = mp.quad(lambda t: mp.log(2 * mp.cos(t)) ** 2, [0, mp.pi / 4, mp.pi / 2])
    check('ID K2(pi/2) = pi^3/24', abs(k - mp.pi ** 3 / 24) < mp.mpf(10) ** -30, mp.nstr(abs(k - mp.pi ** 3 / 24), 3))


# ---------------------------------------------------------------------------------------------------------
# #475 parts: id8, plant8, all8, spot, cmp8
# ---------------------------------------------------------------------------------------------------------
TABLE378 = os.path.expanduser('~/Source/negative-mass-raw/I378-mac/table_270.json')
STAGE2 = ['lt^4*C^2', 'lt^3*C*K2', 'lt^3*th^3*C', 'lt^2*th^2*C^2', 'lt^2*C*Q13', 'lt^3*th^2*D3', 'lt^5*D3', 'lt^3*th*Q13',
          'lt^2*th*C*D3', 'lt^2*C*G4', 'lt^4*P22', 'lt^4*th*K2', 'lt^3*th*G4', 'lt*th*C^3', 'lt^2*D3^2', 'lt*th*C*P13',
          'lt*th*C*P22']          # master column of I439-mac/contrib_B.csv (the other columns were not read)
SPOT_SEED = 475
SPOT_N = 10
KEYS = None
JSONOUT = None
MINE = None
for _a in ARGS:
    if _a.startswith('--stage='):
        KEYS = _a.split('=', 1)[1]
    elif _a.startswith('--json='):
        JSONOUT = _a.split('=', 1)[1]
    elif _a.startswith('--mine='):
        MINE = _a.split('=', 1)[1].split(',')


def weight8_keys():
    """the weight-8 keys of #378's table.  The values are dropped at once: only the names are used before the comparison"""
    d = json.load(open(TABLE378))
    keys = list(d.keys())
    del d
    w8 = [k for k in keys if key_weight(parse_key(k)) == 8]
    return keys, w8


def stage_keys(w8, stage):
    old = [k for k in w8 if all(g in OLD_GENS for g in parse_key(k))]
    if stage == '1':
        return old
    if stage == '2':
        return [k for k in STAGE2 if k not in old]
    if stage == '3':
        return [k for k in w8 if k not in old and k not in STAGE2]
    return list(w8)


def hmonos_new(maxw):
    res = []

    def rec(i, rem, cur):
        if i == NH:
            if sum(cur) and any(cur[4:]):
                res.append(tuple(cur))
            return
        for e in range(rem // HW[i] + 1):
            rec(i + 1, rem - e * HW[i], cur + [e])
    rec(0, maxw, [])
    return res


def part_id8():
    out('== id8: conjugation maps and new real generators against their definitions (numerical, 3 nodes, 35 digits) ==')
    mp.mp.dps = 35
    cm = conj_map_ext()
    gA, gB = gens_A(), gens_B()
    need = ('C', 'D3', 'G4', 'G5', 'G6', 'G7', 'K2', 'P12') + tuple(k for k in NIELSEN_GENS if k not in ('K2', 'P12'))
    worst = {}
    for th in ('0.31', '0.77', '1.45'):
        v = holvals_ext(th)
        d = numgens_th(th, need)
        for nm in HV:
            e = abs(mp.conj(v[nm]) - peval(cm[nm], v))
            worst['conj ' + nm] = max(worst.get('conj ' + nm, 0), e)
        for k in need:
            e = abs(peval(gA[k], v) - d[k])
            worst['A ' + k] = max(worst.get('A ' + k, 0), e)
            if k in gB:
                e = abs(peval(gB[k], v) - d[k])
                worst['B ' + k] = max(worst.get('B ' + k, 0), e)
    hand = conj_map()
    for (n, p), name in ((1, 1), 'L'), ((2, 1), 'Li3'), ((1, 2), 'S'):
        check('ID8-REG generated conjugation of %s equals the hand-coded map of #413 (exact)' % name, gen_conj(n, p) == hand[name])
    for key, e in worst.items():
        check('ID8 %s' % key, e < mp.mpf(10) ** -27, mp.nstr(e, 3))
    mp.mp.dps = 40


def part_plant8():
    out('== plant8: exact conjugation identities for every monomial H with a new variable (weight <= 8) ==')
    cm = conj_map_ext()
    bad = 0
    tot = 0
    by_w = {}
    first = []
    t0 = time.time()
    monos = hmonos_new(8)
    for hexps in monos:
        wH = hweight(hexps)
        H = monomial_pol(hexps)
        Hbar = psubst(H, cm)
        for W in range(max(wH, 5), 9):
            for k in range(0, W - wH + 1):
                j = W - wH - k
                base = pmul(ppow(LT, j), ppow(TH, k))
                v1 = integ(pmul(base, H))
                v2 = integ(pmul(base, Hbar))
                rel = ipoly_add(v1, v2, -1 if k % 2 == 0 else 1)
                tot += 1
                by_w[W] = by_w.get(W, 0) + 1
                if rel:
                    bad += 1
                    if len(first) < 4:
                        first.append((hexps, j, k, fmt_ipoly(rel)[:60]))
    check('PL-CONJ8 int(lt^j th^k H) = (-1)^k int(lt^j th^k conj H), %d monomials H with a new variable, W = 5..8 (%d identities, exact; W: %s)'
          % (len(monos), tot, ' '.join('%d:%d' % (w, by_w[w]) for w in sorted(by_w))), bad == 0,
          'bad %d %s [%.0f s]' % (bad, first, time.time() - t0))


def part_all8(store):
    keys, w8 = weight8_keys()
    check('KEYS 270 keys, 124 of weight 8 (weights from my own table of generator weights)', len(keys) == 270 and len(w8) == 124,
          '%d, %d' % (len(keys), len(w8)))
    sel = stage_keys(w8, KEYS or 'all')
    out('== all8: stage %s, %d entries (keys only; no value of #378 has been read) ==' % (KEYS or 'all', len(sel)))
    for key in sel:
        t0 = time.time()
        try:
            cA, cB, zero = entry_forms(key)
        except Exception as ex:
            check('CRASH-entry %s' % key, False, '%s: %s' % (type(ex).__name__, str(ex)[:100]))
            continue
        mon = parse_key(key)
        nN = n_nielsen(mon)
        out('   <%s>  nN=%d  A = %s  B = %s  [%.1f s]' % (key, nN, fr_tuple(cA), fr_tuple(cB) if cB else '-', time.time() - t0))
        check('E-Z <%s> imaginary / parity-odd parts vanish' % key, zero)
        if cB is not None:
            check('E-AB <%s> route A = route B (exact)' % key, cA == cB)
        store[key] = (cA, cB, nN)
    if JSONOUT:
        rec = {k: {'A': fr_tuple(v[0]), 'B': fr_tuple(v[1]) if v[1] else None, 'nN': v[2]} for k, v in store.items()}
        json.dump(rec, open(JSONOUT, 'w'), indent=1, sort_keys=True)
        out('   wrote %s' % JSONOUT)


def quad_entry(key, dps):
    mon = parse_key(key)
    need = tuple(g for g in mon if g not in ('lt', 'th'))
    mp.mp.dps = dps

    def f(s):
        d = numgens_s(s, need)
        r = mp.mpf(1)
        for g, e in mon.items():
            r *= d[g] ** e
        return r
    v = mp.quad(f, [0, mp.pi / 4, mp.pi / 2]) / mp.pi
    mp.mp.dps = 40
    return v


BASIS8 = {(9, 0, 0, 0): 0, (3, 2, 0, 0): 1, (1, 1, 1, 0): 2, (1, 0, 0, 1): 3}      # exponents of (pi_, z3, z5, z53) of value = pi * (...)


def parse378(sv):
    """#378's value string (sympy style, symbols pi_ z3 z5 z53: 'a*pi_**9/b - c*pi_*z3*z5/d + ...') -> the four coefficients
    of value/pi in (pi^8, pi^2 z3^2, z3 z5, z53) as Fractions"""
    sv = sv.strip().replace(' ', '')
    if sv in ('0', ''):
        return (Fr(0),) * 4
    terms = re.findall(r'[+-]?[^+-]+(?:\*\*[+-]?\d+)?[^+-]*', sv)
    assert ''.join(terms) == sv, 'cannot split ' + sv
    c = [Fr(0)] * 4
    for t in terms:
        sg = -1 if t[0] == '-' else 1
        t = t.lstrip('+-')
        val = Fr(1)
        ex = {'pi_': 0, 'z3': 0, 'z5': 0, 'z53': 0}
        op = '*'
        for tok in re.split(r'([*/](?!\*))', t.replace('**', '^')):
            if tok in ('*', '/'):
                op = tok
                continue
            if not tok:
                continue
            nm, _, e = tok.partition('^')
            e = int(e) if e else 1
            if re.fullmatch(r'\d+', nm):
                f = Fr(int(nm)) ** e
                val = val * f if op == '*' else val / f
            elif nm in ex:
                ex[nm] += e if op == '*' else -e
            else:
                raise ValueError('unknown symbol %r in %r' % (nm, sv))
        key = (ex['pi_'], ex['z3'], ex['z5'], ex['z53'])
        if key not in BASIS8:
            raise ValueError('monomial %s outside the weight-8 basis in %r' % (key, sv))
        c[BASIS8[key]] += sg * val
    return tuple(c)


def compare8(mine, theirs):
    """positions where the coefficient tuples differ"""
    return [i for i in range(4) if Fr(mine[i]) != Fr(theirs[i])]


def part_cmp8(store):
    keys, w8 = weight8_keys()
    sel = stage_keys(w8, KEYS or 'all')
    d = json.load(open(TABLE378))          # the values of #378 are opened here, after forms_all124.json was committed
    out('== cmp8: stage %s, %d entries against #378 (values opened now) ==' % (KEYS or 'all', len(sel)))
    out('| master | mine (value / pi) | #378 (value / pi) | agree |')
    out('|---|---|---|---|')
    nd = 0
    nz_mine = nz_theirs = 0
    differ = []
    parsed = {}
    for key in sel:
        mine = store[key][0]
        if 'cmp_perturb8' in MUT and key == 'lt^2*C*Q13':
            mine = (mine[0], mine[1], mine[2] + Fr(1, 1000), mine[3])
        try:
            theirs = parse378(d[key])
        except Exception as ex:
            check('CMP8-PARSE <%s>' % key, False, '%s: %s' % (type(ex).__name__, ex))
            continue
        parsed[key] = theirs
        dif = compare8(mine, theirs)
        nz_mine += bool(mine[3])
        nz_theirs += bool(theirs[3])
        out('| <%s> | %s | %s | %s |' % (key, fmt_c8(mine), fmt_c8(theirs), 'yes' if not dif else 'NO (positions %s; #378 string %s)' % (dif, d[key])))
        check('CMP8 <%s> my four coefficients equal #378\'s' % key, not dif,
              '' if not dif else 'mine %s ; #378 %s' % (fr_tuple(mine), fr_tuple(theirs)))
        if dif:
            differ.append(key)
    # control: one coefficient of my form shifted by 1/1000, every entry and every position in turn
    fired = tot = 0
    for key, theirs in parsed.items():
        for i in range(4):
            m2 = list(theirs)
            m2[i] = m2[i] + Fr(1, 1000)
            tot += 1
            fired += compare8(m2, theirs) == [i]
    check('CMP8-CTL one coefficient shifted by 1/1000, every entry and position: the comparison fires on exactly that position (%d of %d)'
          % (fired, tot), fired == tot and tot > 0)
    out('zeta(5,3) count in this stage: mine %d, #378 %d of %d entries' % (nz_mine, nz_theirs, len(parsed)))
    if (KEYS or 'all') == 'all':
        check('CMP8-Z53 entries carrying zeta(5,3): mine %d, #378 %d, declared 98' % (nz_mine, nz_theirs), nz_mine == 98 and nz_theirs == 98)
    out('agree %d, differ %d%s' % (len(parsed) - len(differ), len(differ), (': ' + ', '.join(differ)) if differ else ''))


def part_quadall(store):
    keys, w8 = weight8_keys()
    sel = stage_keys(w8, KEYS or 'all')
    out('== quadall: independent quadrature (40 digits) of the %d entries of stage %s against my closed forms ==' % (len(sel), KEYS or 'all'))
    worst = 0
    for key in sel:
        if key not in store:
            cA, cB, zero = entry_forms(key)
            store[key] = (cA, cB, n_nielsen(parse_key(key)))
        t0 = time.time()
        q = quad_entry(key, 40)
        d = abs(q - cnum(store[key][0], 8))
        worst = max(worst, d)
        check('QUAD <%s>' % key, d < mp.mpf(10) ** -25 * max(1, abs(q)), '%s  value/pi %s [%.0f s]' % (mp.nstr(d, 3), mp.nstr(q, 22), time.time() - t0))


def part_spot(store):
    keys, w8 = weight8_keys()
    rng = __import__('random').Random(SPOT_SEED)
    pick = rng.sample(sorted(w8), SPOT_N)
    out('== spot: quadrature of %d entries drawn with random.Random(%d).sample(sorted(weight-8 keys), %d): %s ==' %
        (SPOT_N, SPOT_SEED, SPOT_N, ', '.join(pick)))
    for key in pick:
        if key not in store:
            cA, cB, zero = entry_forms(key)
            store[key] = (cA, cB, n_nielsen(parse_key(key)))
        t0 = time.time()
        q = quad_entry(key, 40)
        d = abs(q - cnum(store[key][0], 8))
        check('SPOT <%s> quadrature (40 digits) vs closed form' % key, d < mp.mpf(10) ** -25 * max(1, abs(q)),
              '%s  value/pi %s [%.0f s]' % (mp.nstr(d, 3), mp.nstr(q, 28), time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# comparison with #378's closed forms: read from the note at the end, after my values exist
# ---------------------------------------------------------------------------------------------------------
NOTE378 = os.path.join(HERE, 'omega7_weight8.md')
LABEL378 = {'<lt^2 th C P12>': 'lt^2', '<lt^3 C K2>': 'lt^3 C', '<lt^3 th^3 C>': 'th^3', '<lt^4 th K2>': 'lt^4 th', '<lt^5 D3>': 'D_3',
            '<lt^5 th C>': 'th C'}


def part_cmp(store):
    out('== cmp: comparison with #378 (omega7_weight8.md), made after the derivation ==')
    txt = open(NOTE378).read()
    sha = hashlib.sha256(open(NOTE378, 'rb').read()).hexdigest()
    out('   omega7_weight8.md sha256 %s' % sha)
    # table rows: | master | c1 | c2 | c3 | c4 | ... | with the four coefficients as rationals (unicode minus)
    names = {'\u27e8lt\u00b2\u03b8C P\u2081\u2082\u27e9': '<lt^2 th C P12>', '\u27e8lt\u00b3C K\u2082\u27e9': '<lt^3 C K2>',
             '\u27e8lt\u00b3\u03b8\u00b3C\u27e9': '<lt^3 th^3 C>', '\u27e8lt\u2074\u03b8K\u2082\u27e9': '<lt^4 th K2>',
             '\u27e8lt\u2075D\u2083\u27e9': '<lt^5 D3>', '\u27e8lt\u2075\u03b8C\u27e9': '<lt^5 th C>'}
    tab378 = {}
    for line in txt.splitlines():
        if line.startswith('|'):
            cells = [c.strip() for c in line.strip().strip('|').split('|')]
            if cells[0] in names:
                tab378[names[cells[0]]] = [c.replace('\u2212', '-') for c in cells[1:5]]
    check('CMP0 all six rows of #378 parsed from the note', sorted(tab378) == sorted(names.values()), str(len(tab378)))
    allok = True
    for label, (name, j, cA, cB) in store.items():
        ref = tuple(Fr(x) for x in tab378[label])
        if 'compare_perturb' in MUT and label == '<lt^3 th^3 C>':
            ref = (ref[0], ref[1], ref[2] + Fr(1, 1000), ref[3])
        okA, okB = cA == ref, cB == ref
        out('   %s: mine %s | #378 %s' % (label, fr_tuple(cA), fr_tuple(ref)))
        check('CMP %s mine (route A and B) equal #378 exactly' % label, okA and okB)
        allok &= okA and okB
    return allok


def main():
    t0 = time.time()
    mp.mp.dps = 40
    parts = PARTS or ['tab', 'alg', 'alg6', 'id', 'plant', 'plant7', 'masters', 'quad']
    out('omega7_weight8_review.py parts=%s mutate=%s  %s' % (','.join(parts), ','.join(sorted(MUT)) or 'none', time.strftime('%Y-%m-%d %H:%M:%S')))
    if not TABLE:
        load_table()
    store = {}

    def run(name, fn, *a):
        try:
            fn(*a)
        except Exception as ex:                       # a crash is a failed check, not a silent skip
            check('CRASH-%s' % name, False, '%s: %s' % (type(ex).__name__, str(ex)[:120]))

    if 'tab' in parts:
        TABLE.clear()
        zeta_word.cache_clear()
        run('tab', part_tab)
    if 'alg' in parts:
        run('alg', part_alg)
    if 'alg6' in parts:
        run('alg6', part_alg6)
    if 'id' in parts:
        run('id', part_id)
    if 'plant' in parts:
        run('plant', part_plant)
    if 'plant7' in parts:
        run('plant7', part_plant7, True)
    if 'masters' in parts or 'quad' in parts or 'cmp' in parts:
        run('masters', part_masters, store)
    if 'quad' in parts:
        run('quad', part_quad, store)
    if 'cmp' in parts:
        run('cmp', part_cmp, store)
    store8 = {}
    if 'id8' in parts:
        run('id8', part_id8)
    if 'plant8' in parts:
        run('plant8', part_plant8)
    if 'all8' in parts or 'spot' in parts or 'quadall' in parts or 'cmp8' in parts:
        run('all8', part_all8, store8)
    if 'cmp8' in parts:
        run('cmp8', part_cmp8, store8)
    if 'quadall' in parts:
        run('quadall', part_quadall, store8)
    if 'spot' in parts:
        run('spot', part_spot, store8)
    nfail = [c for c, ok in RESULTS if not ok]
    out('== summary: %d checks, %d FAIL  [%.0f s] ==' % (len(RESULTS), len(nfail), time.time() - t0))
    for c in nfail:
        out('FAILED ' + c)
    if OUTFILE:
        open(OUTFILE, 'a').write('\n'.join(LOG) + '\n')
    sys.exit(1 if nfail else 0)


if __name__ == '__main__':
    main()
