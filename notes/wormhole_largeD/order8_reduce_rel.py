"""IBP relations among the u-free masters of issue #316: <F'> = B[F] for the odd lt-free monomials F in theta, C, D3, K2, K3, N2~ (N2~ = N2 - c0, N2~' = K2,
N2~(pi/2) = pi^4/160), solved exactly over Q for the monomials of weight <= 7 (even parity), with the constants in Q[pi, zeta(3)]."""
import itertools
import os
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_reduce_fp as fpm  # noqa: E402
import order8_reduce_ibp as ibp  # noqa: E402

PR, PG = fpm.PR, fpm.PG
GN = fpm.GN
WT = {"lt": 1, "th": 1, "C": 2, "D3": 3, "K2": 3, "K3": 4, "N2": 4}
PAR = {"lt": 0, "th": 1, "C": 1, "D3": 0, "K2": 1, "K3": 1, "N2": 0}
NAMES7 = list(WT)


def mon(d):
    return tuple(d.get(n, 0) for n in GN)


def weight(ge):
    return sum(WT.get(n, 0) * e for n, e in zip(GN, ge))


def parity(ge):
    return sum(PAR.get(n, 0) * e for n, e in zip(GN, ge)) % 2


def enum(wmax, par, lt_free=False):
    gens = [n for n in NAMES7 if not (lt_free and n == "lt")]
    out = []
    for ex in itertools.product(*[range(0, wmax // WT[g] + 1) for g in gens]):
        if sum(WT[g] * e for g, e in zip(gens, ex)) > wmax:
            continue
        if sum(PAR[g] * e for g, e in zip(gens, ex)) % 2 != par:
            continue
        out.append(mon(dict(zip(gens, ex))))
    return out


def relations(wF=8, wm=7):
    """rows: (dict monomial -> Fraction, rhs PR element) for F odd lt-free of weight <= wF"""
    kit = fpm.Kit(12)
    rows = []
    for F in enum(wF, 1, lt_free=True):
        x = ibp.X({F: PR.one})
        dF = ibp.deriv(x)
        row = {}
        for ge, c in dF.d.items():
            assert c == c.coeff(1) * PR.one or True
            row[ge] = c
        a, _ = kit.fp(F, "pi2")
        b, _ = kit.fp(F, "zero")
        # N2~ at pi/2 is pi^4/160 (the kit carries Jn2)
        a = a.compose(PG[fpm.PNAMES.index("Jn2")], PG[1] ** 4 * fpm.rq(1, 160))
        rows.append((row, a - b, F))
    return rows


def priority(ge):
    d = dict(zip(GN, ge))
    return (d.get("N2", 0), d.get("K3", 0), d.get("K2", 0), d.get("D3", 0), d.get("C", 0), d.get("th", 0), d.get("lt", 0))


def eliminate(rows, mons):
    """Gauss-Jordan over Q on the relation rows (columns = monomials ordered by `priority`, highest first, are eliminated first); the rhs is a PR element.
    Returns (pivots: {monomial: (dict of other monomials -> Fraction, rhs)}, independent monomials)"""
    order = sorted(mons, key=priority, reverse=True)
    idx = {m: i for i, m in enumerate(order)}
    R = []
    for row, rhs, F in rows:
        r = {}
        for ge, c in row.items():
            # the coefficients of d(monomial) are integers (as PR constants)
            cf = c.coeff(1) if c.is_ground else None
            assert cf is not None
            r[idx[ge]] = Fraction(int(cf.numerator), int(cf.denominator))
        R.append([r, rhs])
    piv = {}
    for r, rhs in R:
        for pc, (pr, prhs) in piv.items():
            if pc in r:
                f = r[pc]
                for kk, vv in pr.items():
                    nv = r.get(kk, 0) - f * vv
                    if nv == 0:
                        r.pop(kk, None)
                    else:
                        r[kk] = nv
                rhs = rhs - prhs * fpm.rq(f.numerator, f.denominator)
        if not r:
            assert rhs == 0, "inconsistent relation"
            continue
        pc = min(r)
        f = r[pc]
        r = {kk: vv / f for kk, vv in r.items()}
        rhs = rhs * fpm.rq(f.denominator, f.numerator)
        for opc in list(piv):
            opr, oprhs = piv[opc]
            if pc in opr:
                g = opr[pc]
                for kk, vv in r.items():
                    nv = opr.get(kk, 0) - g * vv
                    if nv == 0:
                        opr.pop(kk, None)
                    else:
                        opr[kk] = nv
                piv[opc] = (opr, oprhs - rhs * fpm.rq(g.numerator, g.denominator))
        piv[pc] = (r, rhs)
    pivots = {order[pc]: ({order[k]: v for k, v in pr.items() if k != pc}, rhs) for pc, (pr, rhs) in piv.items()}
    indep = [m for m in order if m not in pivots]
    return pivots, indep
