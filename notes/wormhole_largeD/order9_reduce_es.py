"""Euler-sum relations for issue #378: the route of order8_masters.py (issue #377) for every holomorphic monomial H of the ring, not four chosen functions.

    <(2 cos th)^b Re H(-z)> = (pi/2) G(b) sum_n a_n(H) (-b/2)_n/(1 + b/2)_n,   H(x) = sum a_n x^n,  x = -z = -e^{2 i th},  G(b) = Gamma(b + 1)/Gamma(b/2 + 1)^2.

With lt = ln(2 cos th) the coefficient of b^j is <lt^j Re H>/j!.  H is a product of f = ln(1 - x) = -Li_1(x), Li_n(x) and the Nielsen functions S_{n,p}(x) = Li_{n+1,1,..,1}(x);
as words in the letters 0 (dx/x) and 1 (dx/(1 - x)) the product is the shuffle product, and a word 0^{s1-1} 1 .. 0^{sd-1} 1 has the Taylor coefficient n^-s1 S_{s2..sd}(n-1) (nested
harmonic sums).  The b-expansion of (-b/2)_n/(1 + b/2)_n gives sums of n^-p times nested sums, which the stuffle product turns into multiple zeta values zeta(p, c); order9_reduce_mzv.py
reduces them to Z2, Z3, Z5, Z7 and Z53 = zeta(5, 3).  The relation <lt^j Re H> = (the closed form) is a row of the exact system of order9_reduce_mv.py at weight j + wt(H).
MUTATE names (set by setup) break one step on purpose."""
import functools
import os
import sys
from fractions import Fraction as Fr
from math import factorial

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order9_reduce_mv as X  # noqa: E402
import order9_reduce_mzv as M  # noqa: E402

Z0 = M.Z0
MUTATE = None
JMAX = 7                                                  # b^j for j <= JMAX: weight(H) >= 1 at total weight 8


def setup(mutate=None):
    global MUTATE
    MUTATE = mutate
    rho_nh.cache_clear()
    holo_words.cache_clear()
    VALZ.clear()


# ---------------------------------------------------------------- words and the shuffle algebra
def gen_word(name):
    """the holomorphic function name as {word: coefficient}: f = -Li_1, L_n = Li_n, S_{n,p} = Li_{n+1,1^(p-1)}"""
    if name == "f":
        return {"1": Fr(-1) if MUTATE != "es_f_sign" else Fr(1)}
    if name[0] == "L":
        n = int(name[1:])
        return {"0" * (n - 1) + "1": Fr(1)}
    n, p = int(name[1]), int(name[2:])
    if MUTATE == "es_S22" and (n, p) == (2, 2):
        return {"0" * n + "1" * p + "1": Fr(1)}                              # one 1 too many
    return {"0" * n + "1" * p: Fr(1)}


def wmul(A, B):
    out = {}
    for u, a in A.items():
        for v, b in B.items():
            for w, m in Z0.shuffle_words(u, v):
                out[w] = out.get(w, 0) + a * b * m
    return {k: v for k, v in out.items() if v}


def wpow(A, n):
    out = {"": Fr(1)}
    for _ in range(n):
        out = wmul(out, A)
    return out


@functools.lru_cache(maxsize=None)
def holo_words(a, ex):
    """the word polynomial of H = f^a prod name^k (ex: tuple of (name, k))"""
    H = wpow(gen_word("f"), a)
    for n, k in ex:
        H = wmul(H, wpow(gen_word(n), k))
    return tuple(H.items())


def taylor_nh(words):
    """a_n of a word polynomial as an element {(p, comp): coeff} of the stuffle algebra: n^-p S_comp(n - 1)"""
    out = {}
    for wd, c in words:
        comp = Z0.comp_of(wd)
        key = (comp[0], comp[1:])
        out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v}


# ---------------------------------------------------------------- the stuffle algebra of n^-p S_comp(n - 1)
def nh_mul(A, B):
    out = {}
    for (p1, c1), v1 in A.items():
        for (p2, c2), v2 in B.items():
            for c, m in M.stuffle(c1, c2):
                k = (p1 + p2, c)
                out[k] = out.get(k, 0) + v1 * v2 * m
    return {k: v for k, v in out.items() if v != 0}


def nh_add(A, B, f=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, 0) + f * v
    return {k: v for k, v in out.items() if v != 0}


def nh_scale(A, f):
    return {k: v * f for k, v in A.items()}


def N_(p):
    return {(p, ()): Fr(1)}


def S_(*c):
    return {(0, tuple(c)): Fr(1)}


# ---------------------------------------------------------------- the beta-expansion of (-beta)_n/(1 + beta)_n, beta = b/2
def rho_poly(imax=JMAX):
    """r_n = -beta N/(1 + beta N) exp(-2 sum_{j odd} beta^j h_j/j), N = 1/n, h_j = H^{(j)}_{n-1}, through beta^imax:
    list over i of {(pn, a1, a3, a5, a7): Fraction} (the monomial N^pn h1^a1 h3^a3 h5^a5 h7^a7)"""
    odd = (1, 3, 5, 7)

    def tmul(A, B):
        out = {}
        for (i1, m1), v1 in A.items():
            for (i2, m2), v2 in B.items():
                if i1 + i2 > imax:
                    continue
                k = (i1 + i2, tuple(x + y for x, y in zip(m1, m2)))
                out[k] = out.get(k, 0) + v1 * v2
        return out
    # series in beta with monomial keys (pn, a1, a3, a5, a7)
    X_ = {}
    for j in odd:
        if MUTATE == "es_rho_h5" and j == 5:
            continue
        m = [0, 0, 0, 0, 0]
        m[1 + odd.index(j)] = 1
        X_[(j, tuple(m))] = Fr(-2, j)
    E = {(0, (0, 0, 0, 0, 0)): Fr(1)}
    term = {(0, (0, 0, 0, 0, 0)): Fr(1)}
    for k in range(1, imax + 1):
        term = {kk: v / k for kk, v in tmul(term, X_).items()}
        for kk, v in term.items():
            E[kk] = E.get(kk, 0) + v
    pref = {}
    for k in range(1, imax + 1):
        pref[(k, (k, 0, 0, 0, 0))] = Fr((-1) ** k)
    R = tmul(pref, E)
    out = [dict() for _ in range(imax + 1)]
    for (i, m), v in R.items():
        if v:
            out[i][m] = out[i].get(m, 0) + v
    return out


_RHO = {}


@functools.lru_cache(maxsize=None)
def rho_nh(i):
    """rho_i(n) as an element of the stuffle algebra"""
    if not _RHO:
        _RHO["p"] = rho_poly()
    out = {}
    for (pn, a1, a3, a5, a7), q in _RHO["p"][i].items():
        t = N_(pn)
        for _ in range(a1):
            t = nh_mul(t, S_(1))
        for _ in range(a3):
            t = nh_mul(t, S_(3))
        for _ in range(a5):
            t = nh_mul(t, S_(5))
        for _ in range(a7):
            t = nh_mul(t, S_(7))
        out = nh_add(out, nh_scale(t, q))
    return out


def reset_rho():
    _RHO.clear()
    rho_nh.cache_clear()


# ---------------------------------------------------------------- Euler sums, MZVs, closed forms
VALZ = {}


def mzv_table(wmax=8):
    """closed forms of the MZVs (cached): comp -> M.Poly"""
    if not VALZ:
        VAL, infos = M.reduce_all(wmax)
        VALZ["VAL"] = VAL if len(VAL) == sum(len(M.admissible(w)) for w in range(2, wmax + 1)) else None
        VALZ["infos"] = infos
    return VALZ["VAL"]


def sum_to_mzv(A):
    """sum_n of an element of the stuffle algebra: {composition: coeff} (all with p >= 2)"""
    out = {}
    for (p, c), v in A.items():
        assert p >= 2, (p, c)
        k = (p,) + c
        out[k] = out.get(k, 0) + v
    return out


def euler_T(words, i):
    """T_i(H) = sum_n a_n(H) rho_i(n) as {composition: coeff}"""
    return sum_to_mzv(nh_mul(taylor_nh(words), rho_nh(i)))


def mzv_poly(comb):
    """the closed form (M.Poly) of a combination of MZVs; None if the table is incomplete"""
    VAL = mzv_table()
    if VAL is None:
        return None
    tot = M.Poly()
    for c, v in comb.items():
        tot = tot + VAL[c].scale(v)
    return tot


def Zpoly_to_X(P):
    """an M.Poly (Z2, Z3, Z5, Z7, Z53) as a polynomial of the exact system (pi, z3, z5, z7, z53): Z2 = pi^2/6"""
    out = {}
    for k, v in P.d.items():
        e = [0] * X.NV
        pi_pow = 2 * k[0]
        cexp = [pi_pow, k[1], k[2], k[3], k[4]]
        for q, x in enumerate(cexp):
            e[X.NG + q] = x
        key = tuple(e)
        out[key] = out.get(key, 0) + v * Fr(1, 6) ** k[0]
    return {k: v for k, v in out.items() if v}


# ---------------------------------------------------------------- G(b)
def G_series(kmax=JMAX):
    """G(b) = Gamma(b + 1)/Gamma(b/2 + 1)^2 = exp(sum_{k>=2} (-1)^k zeta(k) (1 - 2^(1-k)) b^k/k) through b^kmax: list of exact polynomials"""
    L = [{} for _ in range(kmax + 1)]
    for k in range(2, kmax + 1):
        c = Fr((-1) ** k, k) * (1 - Fr(1, 2 ** (k - 1)))
        if MUTATE == "es_G" and k == 3:
            c = c * 2
        L[k] = X.pscale(X.zeta_poly(k), c)
    res = [{} for _ in range(kmax + 1)]
    res[0] = X.const(1)
    term = [{} for _ in range(kmax + 1)]
    term[0] = X.const(1)
    for m in range(1, kmax + 1):
        new = [{} for _ in range(kmax + 1)]
        for a in range(kmax + 1):
            if not term[a]:
                continue
            for b in range(2, kmax + 1 - a):
                if L[b]:
                    new[a + b] = X.padd(new[a + b], X.pmul(term[a], L[b]))
        term = [X.pscale(t, Fr(1, m)) for t in new]
        for a in range(kmax + 1):
            res[a] = X.padd(res[a], term[a])
    return res


_G = {}


def rhs_poly(words, wH, j):
    """j! [b^j] (pi/2) G(b) sum_i T_i (b/2)^i for the word polynomial of weight wH, as an exact polynomial of the system; None without a closed-form table"""
    if "G" not in _G:
        _G["G"] = G_series()
    G = _G["G"]
    tot = {}
    for i in range(1, j + 1):
        Ti = mzv_poly(euler_T(words, i))
        if Ti is None:
            return None
        term = X.pmul(G[j - i], Zpoly_to_X(Ti))
        tot = X.padd(tot, X.pscale(term, Fr(1, 2 ** i)))
    return X.pscale(X.pmul(tot, X.PI), Fr(factorial(j), 2))


def reset_G():
    _G.clear()


# ---------------------------------------------------------------- the relations of the exact system
def holo_list(w):
    """(key, a, ex, Re H) for every holomorphic monomial H of weight w of the ring in use"""
    out = []
    for exd in X.holo_monomials(w):
        wl = sum(X.HWT[n] * k for n, k in exd.items())
        a = w - wl
        H = X.cpow(X.HOLO["f"][1], a)
        for n, k in exd.items():
            H = X.cmul(H, X.cpow(X.HOLO[n][1], k))
        key = ("f^%d" % a) + "".join("*%s^%d" % (n, k) for n, k in sorted(exd.items()))
        out.append((key, a, tuple(sorted(exd.items())), H[0]))
    return out


def es_relations(wtot, jmin=1):
    """[(tag, R, extra)]: <lt^j Re H> = closed form, for every H of weight wtot - j, j = jmin .. wtot - 1 (R: combination of the masters of weight wtot; extra: the closed form)"""
    rows = []
    for j in range(jmin, min(wtot - 1, JMAX) + 1):
        wH = wtot - j
        for key, a, ex, ReH in holo_list(wH):
            words = holo_words(a, ex)
            rhs = rhs_poly(words, wH, j)
            if rhs is None:
                continue
            R = ReH
            for _ in range(j):
                R = X.pmul(R, X.LT)
            rows.append((f"ES j={j} {key}", R, rhs))
    return rows


def reset_all():
    reset_rho()
    reset_G()
    VALZ.clear()
    holo_words.cache_clear()
