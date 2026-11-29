"""Multiple zeta values of weight <= 7 for issue #377: the quasi-shuffle (stuffle) algebra of nested harmonic sums, the exact reduction of every
admissible zeta(s1, ..., sk) = sum_{n1 > ... > nk >= 1} n1^-s1 ... nk^-sk to Z2 = zeta(2), Z3, Z5, Z7 by linear algebra over Q on the stuffle and shuffle
products of admissible pairs, duality and Hoffman's relation, and a numeric evaluator that shares nothing with the relations (iterated integrals split at 1/2,
power series).  MUTATE names break one step on purpose (set from order8_masters.py)."""
import itertools
from fractions import Fraction
from functools import lru_cache

import mpmath as mp

MUTATE = None
WMAX = 7
BASE = {2: "Z2", 3: "Z3", 5: "Z5", 7: "Z7"}


# ---------------------------------------------------------------- compositions, words
def comps(w):
    """all compositions of w (tuples of positive integers)"""
    if w == 0:
        return [()]
    out = []
    for k in range(1, w + 1):
        out += [(k,) + r for r in comps(w - k)]
    return out


def admissible(w):
    return [c for c in comps(w) if c[0] >= 2]


def word(c):
    return "".join("0" * (s - 1) + "1" for s in c)


def comp_of(wd):
    assert wd and wd[-1] == "1", wd
    out, k = [], 1
    for ch in wd:
        if ch == "0":
            k += 1
        else:
            out.append(k)
            k = 1
    return tuple(out)


def dual(c):
    wd = word(c)[::-1]
    return comp_of("".join("1" if ch == "0" else "0" for ch in wd))


# ---------------------------------------------------------------- products
@lru_cache(maxsize=None)
def stuffle(a, b):
    """quasi-shuffle product of two compositions: tuple of ((composition, multiplicity), ...)"""
    if not a:
        return ((b, 1),)
    if not b:
        return ((a, 1),)
    d = {}
    for c, m in stuffle(a[1:], b):
        d[(a[0],) + c] = d.get((a[0],) + c, 0) + m
    for c, m in stuffle(a, b[1:]):
        d[(b[0],) + c] = d.get((b[0],) + c, 0) + m
    if MUTATE != "stuffle_diag":
        for c, m in stuffle(a[1:], b[1:]):
            d[(a[0] + b[0],) + c] = d.get((a[0] + b[0],) + c, 0) + m
    return tuple(d.items())


@lru_cache(maxsize=None)
def shuffle_words(u, v):
    """shuffle product of two words: tuple of (word, multiplicity)"""
    if not u:
        return ((v, 1),)
    if not v:
        return ((u, 1),)
    d = {}
    for w_, m in shuffle_words(u[1:], v):
        d[u[0] + w_] = d.get(u[0] + w_, 0) + m
    for w_, m in shuffle_words(u, v[1:]):
        d[v[0] + w_] = d.get(v[0] + w_, 0) + m
    return tuple(d.items())


def shuffle(a, b):
    out = {}
    items = shuffle_words(word(a), word(b))
    if MUTATE == "shuffle_drop":
        items = items[1:]
    for wd, m in items:
        c = comp_of(wd)
        out[c] = out.get(c, 0) + m
    return out


# ---------------------------------------------------------------- exact reduction
def hoffman(s):
    """Hoffman's relation for the admissible s: returns {comp: coefficient} with sum LHS - RHS = 0 (weight |s| + 1)"""
    out = {}

    def add(c, v):
        out[c] = out.get(c, 0) + v
    k = len(s)
    for i in range(k):
        c = s[:i] + (s[i] + 1,) + s[i + 1:]
        add(c, 1)
    first = True
    for i in range(k):
        for j in range(0, s[i] - 1):
            c = s[:i] + (s[i] - j, j + 1) + s[i + 1:]
            add(c, -1 if not (MUTATE == "hoffman_sign" and first) else 1)
            first = False
    return out


class Poly:
    """polynomial in Z2, Z3, Z5, Z7 with Fraction coefficients: dict exponent tuple -> Fraction"""

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def sym(name):
        e = [0, 0, 0, 0]
        e["Z2 Z3 Z5 Z7".split().index(name)] = 1
        return Poly({tuple(e): Fraction(1)})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, c):
        return Poly({k: v * c for k, v in self.d.items()})

    def __mul__(self, o):
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                k = tuple(x + y for x, y in zip(k1, k2))
                d[k] = d.get(k, 0) + v1 * v2
        return Poly(d)

    def iszero(self):
        return not self.d

    def weight(self):
        return {sum(w * e for w, e in zip((2, 3, 5, 7), k)) for k in self.d}

    def num(self, zv):
        out = mp.mpf(0)
        for k, v in self.d.items():
            t = mp.mpf(v.numerator) / v.denominator
            for z, e in zip(zv, k):
                t *= z**e
            out += t
        return out

    def sympy(self):
        import sympy as sp
        Z2, Z3, Z5, Z7 = sp.symbols("Z2 Z3 Z5 Z7")
        return sum(sp.Rational(v.numerator, v.denominator) * Z2**k[0] * Z3**k[1] * Z5**k[2] * Z7**k[3] for k, v in self.d.items())

    def __repr__(self):
        return str(self.sympy())


def solve_weight(w, VAL, use_hoffman=True):
    """linear system at weight w; VAL maps compositions of lower weight to Poly. Returns (values dict comp -> Poly, info dict)."""
    U = admissible(w)
    # order so that (w,) is last (it is the free unknown at odd weight)
    U = [c for c in U if c != (w,)] + [(w,)]
    idx = {c: i for i, c in enumerate(U)}
    rows = []                                              # (dict col -> Fraction, Poly rhs)

    def prod(a, b):
        return VAL[a] * VAL[b]
    # stuffle - shuffle products of admissible pairs (both parts of weight >= 2)
    for wa in range(2, w - 1):
        wb = w - wa
        if wb < 2:
            continue
        for a in admissible(wa):
            for b in admissible(wb):
                if a > b and wa == wb:
                    continue
                P = prod(a, b)
                r = {}
                for c, m in stuffle(a, b):
                    r[idx[c]] = r.get(idx[c], 0) + Fraction(m)
                rows.append((r, P))
                r = {}
                for c, m in shuffle(a, b).items():
                    r[idx[c]] = r.get(idx[c], 0) + Fraction(m)
                rows.append((r, P))
    # duality
    for c in U:
        d = dual(c)
        if d != c and idx[c] < idx[d]:
            rows.append(({idx[c]: Fraction(1), idx[d]: Fraction(-1)}, Poly()))
    # Hoffman
    if use_hoffman and MUTATE != "no_hoffman":
        for s in admissible(w - 1) if w - 1 >= 2 else []:
            r = {}
            for c, v in hoffman(s).items():
                r[idx[c]] = r.get(idx[c], 0) + Fraction(v)
            rows.append((r, Poly()))
    # the single zeta of even weight: nothing extra; of odd weight: a free symbol
    # Gaussian elimination, exact
    n = len(U)
    piv_rows = []                                          # reduced rows: (pivot col, dict, rhs)
    nrel = len(rows)
    for r, rhs in rows:
        r = {k: v for k, v in r.items() if v != 0}
        for pc, pr, prhs in piv_rows:
            if pc in r:
                f = r[pc]
                for k, v in pr.items():
                    nv = r.get(k, 0) - f * v
                    if nv == 0:
                        r.pop(k, None)
                    else:
                        r[k] = nv
                rhs = rhs - prhs.scale(f)
        if not r:
            if not rhs.iszero():
                return None, {"consistent": False, "relations": nrel, "unknowns": n, "w": w}
            continue
        pc = min(r)
        f = r[pc]
        r = {k: v / f for k, v in r.items()}
        rhs = rhs.scale(1 / f)
        # keep reduced: eliminate pc from earlier pivot rows
        new = []
        for qc, qr, qrhs in piv_rows:
            if pc in qr:
                g = qr[pc]
                for k, v in r.items():
                    nv = qr.get(k, 0) - g * v
                    if nv == 0:
                        qr.pop(k, None)
                    else:
                        qr[k] = nv
                qrhs = qrhs - rhs.scale(g)
            new.append((qc, qr, qrhs))
        piv_rows = new + [(pc, r, rhs)]
    rank = len(piv_rows)
    free = [U[j] for j in range(n) if j not in {pc for pc, _, _ in piv_rows}]
    out = {}
    base = Poly.sym(BASE[w]) if w in BASE else None
    for pc, pr, prhs in piv_rows:
        # x_pc + sum_{k free} pr[k] x_k = rhs
        v = prhs
        for k, cf in pr.items():
            if k == pc:
                continue
            if U[k] == (w,) and base is not None:
                v = v - base.scale(cf)
            else:
                return None, {"consistent": True, "relations": nrel, "unknowns": n, "rank": rank, "free": [str(x) for x in free], "w": w, "determined": False}
        out[U[pc]] = v
    if (w,) in free:
        out[(w,)] = base
        free = [c for c in free if c != (w,)]
    info = {"consistent": True, "relations": nrel, "unknowns": n, "rank": rank, "free": [str(x) for x in free], "w": w, "determined": not free}
    return out, info


def reduce_all(wmax=WMAX, use_hoffman=True):
    """closed forms of every admissible MZV of weight 2 .. wmax: dict comp -> Poly, and the per-weight info"""
    VAL = {(2,): Poly.sym("Z2")}
    infos = {2: {"consistent": True, "relations": 0, "unknowns": 1, "rank": 0, "free": [], "w": 2, "determined": True}}
    for w in range(3, wmax + 1):
        out, info = solve_weight(w, VAL, use_hoffman)
        infos[w] = info
        if out is None:
            return VAL, infos
        VAL.update(out)
    return VAL, infos


def zeta_numeric_consts(dps):
    """numeric Z2, Z3, Z5, Z7"""
    return [mp.zeta(2), mp.zeta(3), mp.zeta(5), mp.zeta(7)]


# ---------------------------------------------------------------- numeric evaluator
_HALF = {}


def half_series(wd, L):
    """series coefficients phi_1 .. phi_L of the iterated integral over (0, x) of the word wd (letter 0: ds/s, 1: ds/(1 - s)); wd ends in 1"""
    key = (wd, L)
    if key in _HALF:
        return _HALF[key]
    assert wd[-1] == "1"
    phi = [mp.mpf(0)] + [mp.mpf(1) / n for n in range(1, L + 1)]          # last letter 1
    for ch in reversed(wd[:-1]):
        new = [mp.mpf(0)] * (L + 1)
        if ch == "0":
            for n in range(1, L + 1):
                new[n] = phi[n] / n
        else:
            run = mp.mpf(0)
            for n in range(1, L + 1):
                new[n] = run / n                                           # Phi_{n-1}/n
                run += phi[n]
        phi = new
    _HALF[key] = phi
    return phi


def half_value(wd, L, x):
    phi = half_series(wd, L)
    s, p = mp.mpf(0), mp.mpf(1)
    for n in range(1, L + 1):
        p *= x
        s += phi[n] * p
    return s


def mzv_numeric(c, L=None):
    """zeta(c) for the admissible composition c from iterated integrals split at 1/2: sum_j I[1/2,1](a_1 .. a_j) I[0,1/2](a_{j+1} .. a_w)"""
    wd = word(c)
    w = len(wd)
    if L is None:
        L = int(mp.mp.prec * 0.31 / 0.3) + 40                              # 2^-L below the working precision, plus margin for L^w growth
    x = mp.mpf(1) / 2
    split = x if MUTATE != "mid_split" else mp.mpf(6) / 10
    tot = mp.mpf(0)
    for j in range(0, w + 1):
        suffix = wd[j:]
        prefix = wd[:j]
        B = half_value(suffix, L, x) if suffix else mp.mpf(1)
        if prefix:
            flip = "".join("1" if ch == "0" else "0" for ch in prefix)[::-1]
            A = half_value(flip, L, split if (MUTATE == "mid_split" and j == w) else x)
        else:
            A = mp.mpf(1)
        tot += A * B
    return tot


def closed_numeric(VAL, c, zv):
    return VAL[c].num(zv)
