"""Multiple zeta values of weight <= 8 for issue #378: order8_masters_mzv.py's relations (stuffle and shuffle of admissible pairs, duality, Hoffman) solved exactly over Q,
now with the free symbol Z53 = zeta(5, 3) at weight 8 (at weight 8 the relations leave one value free modulo products, 63 of 64; ζ(5,3) is the one named).
Values are polynomials in Z2, Z3, Z5, Z7, Z53.  The words, products and the numeric evaluator are those of order8_masters_mzv.py (imported, unchanged).
MUTATE names (set by setup) break one step on purpose."""
import os
import sys
from fractions import Fraction

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_masters_mzv as Z0  # noqa: E402

comps, admissible, word, comp_of, dual = Z0.comps, Z0.admissible, Z0.word, Z0.comp_of, Z0.dual
stuffle, shuffle, hoffman, mzv_numeric = Z0.stuffle, Z0.shuffle, Z0.hoffman, Z0.mzv_numeric

MUTATE = None
SYMS = ["Z2", "Z3", "Z5", "Z7", "Z53"]
SWT = (2, 3, 5, 7, 8)
BASE = {2: "Z2", 3: "Z3", 5: "Z5", 7: "Z7", 8: "Z53"}
FREECOL = {3: (3,), 5: (5,), 7: (7,), 8: (5, 3)}        # the column that stays free at that weight and is named by BASE


def setup(mutate=None):
    """set the mutation in this module and in the imported relations (their products are cached)"""
    global MUTATE
    MUTATE = mutate
    Z0.MUTATE = mutate
    Z0.stuffle.cache_clear()
    Z0.shuffle_words.cache_clear()
    Z0._HALF.clear()


class Poly:
    """polynomial in Z2, Z3, Z5, Z7, Z53 with Fraction coefficients: dict exponent tuple -> Fraction"""

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}

    @staticmethod
    def sym(name):
        e = [0] * 5
        e[SYMS.index(name)] = 1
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
        return {sum(w * e for w, e in zip(SWT, k)) for k in self.d}

    def num(self, zv):
        out = mp.mpf(0)
        for k, v in self.d.items():
            t = mp.mpf(v.numerator) / v.denominator
            for z, e in zip(zv, k):
                if e:
                    t *= z**e
            out += t
        return out

    def sympy(self):
        import sympy as sp
        S = sp.symbols(" ".join(SYMS))
        return sum(sp.Rational(v.numerator, v.denominator) * sp.Mul(*[s**e for s, e in zip(S, k)]) for k, v in self.d.items())

    def __repr__(self):
        return str(self.sympy())


def numeric_consts(dps):
    """numeric Z2, Z3, Z5, Z7, Z53 (zeta(5, 3) from the iterated-integral evaluator, which shares nothing with the relations)"""
    with mp.workdps(dps + 10):
        c53 = mzv_numeric((5, 3))
    return [mp.zeta(2), mp.zeta(3), mp.zeta(5), mp.zeta(7), c53]


def solve_weight(w, VAL, use_hoffman=True):
    """linear system at weight w; VAL maps compositions of lower weight to Poly. Returns (values dict comp -> Poly, info dict)."""
    U = admissible(w)
    fc = FREECOL.get(w)
    if fc is not None:
        U = [c for c in U if c != fc] + [fc]                 # the named free value is the last column, so it is never a pivot
    idx = {c: i for i, c in enumerate(U)}
    rows = []                                                # (dict col -> Fraction, Poly rhs)
    for wa in range(2, w - 1):
        wb = w - wa
        if wb < 2:
            continue
        for a in admissible(wa):
            for b in admissible(wb):
                if a > b and wa == wb:
                    continue
                P = VAL[a] * VAL[b]
                r = {}
                for c, m in stuffle(a, b):
                    r[idx[c]] = r.get(idx[c], 0) + Fraction(m)
                rows.append((r, P))
                r = {}
                for c, m in shuffle(a, b).items():
                    r[idx[c]] = r.get(idx[c], 0) + Fraction(m)
                rows.append((r, P))
    for c in U:
        d = dual(c)
        if d != c and idx[c] < idx[d]:
            rows.append(({idx[c]: Fraction(1), idx[d]: Fraction(-1)}, Poly()))
    if use_hoffman and MUTATE != "no_hoffman":
        for s in admissible(w - 1) if w - 1 >= 2 else []:
            r = {}
            for c, v in hoffman(s).items():
                r[idx[c]] = r.get(idx[c], 0) + Fraction(v)
            rows.append((r, Poly()))
    n = len(U)
    piv_rows = []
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
        v = prhs
        for k, cf in pr.items():
            if k == pc:
                continue
            if fc is not None and U[k] == fc and base is not None:
                v = v - base.scale(cf)
            else:
                return None, {"consistent": True, "relations": nrel, "unknowns": n, "rank": rank, "free": [str(x) for x in free], "w": w, "determined": False}
        out[U[pc]] = v
    if fc is not None and fc in free:
        out[fc] = base
        free = [c for c in free if c != fc]
    info = {"consistent": True, "relations": nrel, "unknowns": n, "rank": rank, "free": [str(x) for x in free], "w": w, "determined": not free}
    return out, info


def reduce_all(wmax=8, use_hoffman=True):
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
