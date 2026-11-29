"""The masters of I_final from the exact relations of order8_reduce_mv2.py (complex Beta function, mean values of holomorphic monomials, IBP): translation of
the monomials of order8_reduce_ibp.py (lt, th, C, D3, K2, K3, N2 with K3 = -3 Q13 + (3/2) th^2 C - (3/2) th D3 + (3/4) D4) into the generators of order8_reduce_mv2.py and
their values (exact in pi, zeta(3), zeta(5), zeta(7), and four free weight-7 masters)."""
import os
import sys

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_reduce_fp as fpm  # noqa: E402
import order8_reduce_mv2 as mv  # noqa: E402

GN = fpm.GN
_SOL = {}


def solve():
    if not _SOL:
        known, free = mv.solve(7)
        _SOL["known"], _SOL["free"] = known, free
    return _SOL["known"], _SOL["free"]


def to_mv(ge):
    """a monomial of the ibp module (exponent tuple in GN order) as a sympy polynomial in the mv2 generators"""
    d = dict(zip(GN, ge))
    assert d["u"] == 0 and d["ui"] == 0 and d["N2"] == 0 and d["D4"] == 0 and d["N3"] == 0, d
    K3 = -3 * mv.Q13 + sp.Rational(3, 2) * mv.th**2 * mv.C - sp.Rational(3, 2) * mv.th * mv.D3 + sp.Rational(3, 4) * mv.G4
    return sp.expand(mv.lt ** d["lt"] * mv.th ** d["th"] * mv.C ** d["C"] * mv.D3 ** d["D3"] * mv.K2 ** d["K2"] * K3 ** d["K3"])


def value(ge):
    """the value of <monomial> from the relations: a sympy expression in pi_, z3, z5, z7 and the free masters"""
    known, free = solve()
    P = sp.Poly(to_mv(ge), *mv.GENS)
    out = 0
    for m, cf in P.terms():
        mk = tuple(m)
        if mv.par(mk):
            raise ValueError(("odd monomial", mk))
        if mk in known:
            out += cf * known[mk]
        elif mk in free:
            out += cf * free[mk]
        else:
            raise KeyError(mk)
    return sp.expand(out)


def free_names():
    known, free = solve()
    names = {}
    for m, s in free.items():
        d = {str(g): e for g, e in zip(mv.GENS, m) if e}
        names[s] = "*".join(f"{k}^{e}" if e > 1 else k for k, e in d.items())
    return names
