"""Exact integration-by-parts relations among the u-free masters of G9 (issue #379; order8_reduce_rel.py of #316 with the generators D4, N3, NL, MX):
<F'> = B[F] for the odd lt-free monomials F in theta, C, D3, K2, K3, N2, D4, N3, NL, MX of weight <= 9, solved exactly over Q for the even monomials of
weight <= 8. The constants Jn2, Jn3, Jnl, Jmx (the values at pi/2 of the primitives N2, N3, NL, MX) stay symbols: they are true numbers, the relations hold
with them, and the final result must not depend on them."""
import itertools
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9_fp as fpm  # noqa: E402
import omega7_g9_ibp as ibp  # noqa: E402

PR, PG = fpm.PR, fpm.PG
GN = fpm.GN
WT = {"lt": 1, "th": 1, "C": 2, "D3": 3, "K2": 3, "K3": 4, "N2": 4, "D4": 4, "N3": 5, "NL": 5, "MX": 5}
PAR = {"lt": 0, "th": 1, "C": 1, "D3": 0, "K2": 1, "K3": 1, "N2": 0, "D4": 1, "N3": 0, "NL": 0, "MX": 1}
NAMES = list(WT)
PRIM = ("N2", "N3", "NL", "MX")          # the primitives outside the ring of the table: eliminated first
MUTATE = None


def mon(d):
    return tuple(d.get(n, 0) for n in GN)


def weight(ge):
    return sum(WT.get(n, 0) * e for n, e in zip(GN, ge))


def parity(ge):
    return sum(PAR.get(n, 0) * e for n, e in zip(GN, ge)) % 2


def enum(wmax, par, lt_free=False):
    gens = [n for n in NAMES if not (lt_free and n == "lt")]
    out = []
    for ex in itertools.product(*[range(0, wmax // WT[g] + 1) for g in gens]):
        if sum(WT[g] * e for g, e in zip(gens, ex)) > wmax:
            continue
        if sum(PAR[g] * e for g, e in zip(gens, ex)) % 2 != par:
            continue
        out.append(mon(dict(zip(gens, ex))))
    return out


def relations(wF=9, kit=None):
    """rows (dict monomial -> PR coefficient, rhs = FP F(pi/2) - FP F(0), F) for the odd lt-free F of weight <= wF"""
    kit = kit or fpm.Kit(12)
    rows = []
    for F in enum(wF, 1, lt_free=True):
        x = ibp.X({F: PR.one})
        dF = ibp.deriv(x)
        a, _ = kit.fp(F, "pi2")
        b, _ = kit.fp(F, "zero")
        rows.append((dict(dF.d), a - b, F))
    return rows


def priority(ge):
    d = dict(zip(GN, ge))
    return tuple(d.get(n, 0) for n in ("NL", "MX", "N3", "N2", "D4", "K3", "K2", "D3", "C", "th", "lt"))


def eliminate(rows, mons):
    """Gauss-Jordan over Q: the columns (monomials, highest priority first) are eliminated in order; rhs in PR. Returns
    (pivots {monomial: ({other monomial: Fraction}, rhs)}, independent monomials, columns missing from `mons`)"""
    order = sorted(mons, key=priority, reverse=True)
    idx = {m: i for i, m in enumerate(order)}
    R = []
    for row, rhs, F in rows:
        r = {}
        for ge, c in row.items():
            cf = c.coeff(1) if c.is_ground else None
            assert cf is not None
            if ge not in idx:
                raise KeyError(("monomial of a derivative outside the columns", ge))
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
