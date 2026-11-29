"""The by-hand chain for G9 (issue #379): E1 .. E3 at k = 9, then the two rules level by level, symbolically (order8_reduce_chain.py of #316 at k = 9).

G_k = int_0^{pi/2} [4 L_{k-1} + 2 (F_{k-1} - L_{k-1}) + 2 (S_k - Omega_{k-1})/S] dth,   S = sin^2 th, S_k = sum_{j<k} Y_j c_{k-j}   (E1)

is a functional  sum_m int (alpha_m L_m + beta_m Y_m) dth  with weights alpha_m, beta_m in the ring of generators below. Two rules lower it:

  L rule (E2, E2W):  int alpha L_m = -2 int P h_m / S,   P' = alpha u,  P(0) = 0,
                     h_m = S L_{m-1} + sum_{j<m} Y_j c_{m-j} + Y_m/2   (so alpha_{m-1} += -2P, beta_j += -2P c_{m-j}/S, beta_m += -P/S)
  Y rule (E3, E4, E5): int beta Y_m = -2 int u W F_{m-1},   W' = beta,  W(pi/2) = 0,   F_{m-1} = sum_{j<m} L_{m-1-j} l^j/j!, l = -2 ell
                     (so alpha_{m-1-j} += -2 u W l^j/j!)

applied to the levels m = k-1, ..., 4 (the L rule first, it feeds Y_m), leaving Y_0 .. Y_3, L_0 .. L_3 (closed forms, #26, #208, #220).
At k = 9 the ring needs two generators beyond #316's, both at level 4: NL = int lt K2 and MX = int (2 C^2 - lt^4).

Generators on theta in (0, pi/2), in lt = ln(2 cos th) = ell + ln 2 (so the masters have no ln 2): lt' = -u, u' = 1 + u^2, ui = cot th, ui' = -(1 + ui^2),
th' = 1, C' = 2 lt (C = Cl_2(pi - 2 th)), D3' = 2 C (D3 = Cl_3(pi - 2 th) + 3 zeta(3)/4), K2' = lt^2, K3' = lt^3,
N2' = K2, D4' = 2 D3, N3' = K3, NL' = lt K2, MX' = 2 C^2 - lt^4.
"""
import itertools
import math
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

LT, U, UI, TH, C, D3, K2, K3, N2, D4, N3, NL, MX = sp.symbols("lt u ui th C D3 K2 K3 N2 D4 N3 NL MX")
Q = sp.Symbol("q")          # ln 2
PI, Z3, Z5, Z7 = sp.symbols("pi_ z3 z5 z7")  # constants as symbols (pi_ for pi): the derivation does not touch them
JN2, JN3, JNL, JMX = sp.symbols("Jn2 Jn3 Jnl Jmx")   # the values of N2, N3, NL, MX at pi/2 (their integrals over (0, pi/2))
GENS = [LT, U, UI, TH, C, D3, K2, K3, N2, D4, N3, NL, MX]
OM = sp.symbols("w0:9")                    # Omega_0 .. Omega_8 (Omega_8 cancels in E1)
MUTATE = None
FAILED = []
DER = {LT: -U, U: 1 + U**2, UI: -(1 + UI**2), TH: sp.Integer(1), C: 2 * LT, D3: 2 * C, K2: LT**2, K3: LT**3, N2: K2, D4: 2 * D3, N3: K3, NL: LT * K2, MX: 2 * C**2 - LT**4}


def dth(e):
    """d/dtheta on the generators (ui = 1/u kept as its own symbol)"""
    return sum(sp.diff(e, g) * d for g, d in DER.items())


def norm_u(e):
    """u * ui = 1: reduce a polynomial in u, ui"""
    e = sp.expand(e)
    out = 0
    for term in sp.Add.make_args(e):
        c, m = term.as_independent(U, UI)
        pu = sp.degree(m, U) if m.has(U) else 0
        pi_ = sp.degree(m, UI) if m.has(UI) else 0
        d = min(pu, pi_)
        out += c * (U ** (pu - d)) * (UI ** (pi_ - d))
    return out


def ddth(e):
    return norm_u(dth(e))


# --- the table c_m / S (Laurent in u) ----------------------------------------------------------------------------------------
def cc_gen(m, Om, l, R, mutate=False):
    """c_m = [eps^m] { (1 + eps Om) e^{eps l} - (1/2 + eps)(1 - 1/R) e^{-eps l} - e^{-eps l}/(2R) }, Om = sum_j eps^j Om_j, for any m >= 1:
    sum_{j<m} Om_j l^{m-1-j}/(m-1-j)! + (1 - (-1)^m/2) l^m/m! - (-1)^{m-1} l^{m-1}/(m-1)! (1 - 1/R); mutate flips the sign of the 1/R term"""
    sgn = (-1) ** (m - 1)
    rsgn = -sgn if mutate else sgn
    return (sum(Om[j] * l ** (m - 1 - j) / sp.factorial(m - 1 - j) for j in range(m)) + (1 - sp.Rational((-1) ** m, 2)) * l**m / sp.factorial(m)
            - sgn * l ** (m - 1) / sp.factorial(m - 1) + rsgn * l ** (m - 1) / (sp.factorial(m - 1) * R))


def c_over_S(m, Om=OM):
    """c_m / S with l = -2 ell = -2 (lt - q), 1/R = cos^2 = 1 - S, 1/S = 1 + ui^2, 1/(R S) = ui^2"""
    r = sp.Symbol("r")
    l = -2 * (LT - Q)
    c = sp.expand(cc_gen(m, Om, l, 1 / r, mutate=(MUTATE == "c9_sign" and m == 9)))
    A, B = c.subs(r, 0), sp.expand(c).coeff(r, 1)
    assert sp.expand(c - A - B * r) == 0
    if MUTATE == "cS_drop" and m == 1:
        B = 0
    return norm_u((A + B) * (1 + UI**2) - B)


def c_plain(m, Om=OM):
    """c_m with 1/R = 1 - S, S = u^2/(1+u^2): not Laurent; only for numerical use"""
    r = sp.Symbol("r")
    return cc_gen(m, Om, -2 * (LT - Q), 1 / r)


ELL = LT - Q          # ln cos th
LL = -2 * ELL         # l


class Chain:
    """the weights alpha[m] (on L_m) and beta[m] (on Y_m), m = 0 .. k-1; the log of the rules applied"""

    def __init__(self, k, prim, om=OM):
        self.k, self.prim, self.om = k, prim, om
        self.alpha = {m: sp.Integer(0) for m in range(k)}
        self.beta = {m: sp.Integer(0) for m in range(k)}
        self.log = []
        self.cS = {m: c_over_S(m, om) for m in range(1, k + 1)}
        # E1: 4 L_{k-1} + 2 sum_{j>=1} L_{k-1-j} l^j/j! + 2 sum_{j<k} Y_j c_{k-j}/S - 2 Omega_{k-1}/S; Omega_{k-1} cancels against Y_0 c_k
        self.alpha[k - 1] += 3 if MUTATE == "l8_alpha" else 4
        for j in range(1, k):
            self.alpha[k - 1 - j] += (-2 if MUTATE == "e1_sign" else 2) * LL**j / math.factorial(j)
        for j in range(1, k):
            self.beta[j] += 2 * self.cS[k - j]
        self.beta[0] = norm_u(2 * (self.cS[k] - om[k - 1] * (1 + UI**2)))

    def Lrule(self, m):
        a = norm_u(self.alpha[m])
        P = self.prim("P", norm_u(a * U), m)
        S_inv = 1 + UI**2
        self.beta[m] = norm_u(self.beta[m] - P * S_inv)
        self.alpha[m - 1] = norm_u(self.alpha[m - 1] - 2 * P)
        for j in range(m):
            self.beta[j] = norm_u(self.beta[j] - 2 * P * self.cS[m - j])
        self.log.append(("L", m, a, P))
        self.alpha[m] = sp.Integer(0)
        return P

    def Yrule(self, m):
        b = norm_u(self.beta[m])
        W = self.prim("W", b, m)
        for j in range(m):
            self.alpha[m - 1 - j] = norm_u(self.alpha[m - 1 - j] - 2 * U * W * LL**j / math.factorial(j))
        self.log.append(("Y", m, b, W))
        self.beta[m] = sp.Integer(0)
        return W


# --- exact linear algebra over Q ----------------------------------------------------------------------------------------------
from fractions import Fraction  # noqa: E402

PARAMS = [Q, PI, Z3, Z5, Z7, JN2, JN3, JNL, JMX] + list(OM)


def to_dict(expr):
    """polynomial in GENS and PARAMS -> {gen exponents: {param exponents: Fraction}}"""
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    P = sp.Poly(expr, *GENS, *PARAMS)
    ng = len(GENS)
    out = {}
    for ex, cf in P.terms():
        out.setdefault(ex[:ng], {})[ex[ng:]] = Fraction(int(cf.p), int(cf.q))
    return out


def from_dict(d):
    out = 0
    for ge, pd in d.items():
        gm = sp.Mul(*[g**e for g, e in zip(GENS, ge)])
        for pe, cf in pd.items():
            out += sp.Rational(cf.numerator, cf.denominator) * gm * sp.Mul(*[p**e for p, e in zip(PARAMS, pe)])
    return out


def rref_solve(cols, rhss):
    """solve sum_i x_i cols[i] = rhs for each rhs in rhss (sparse vectors: dict key -> Fraction); returns the list of solutions x (free variables 0),
    or raises ValueError when one is inconsistent. Gauss-Jordan on sparse rows; the rhs vectors ride along as extra columns."""
    keys = {}
    for c in list(cols) + list(rhss):
        for k in c:
            keys.setdefault(k, len(keys))
    n, nr = len(cols), len(rhss)
    rows = [dict() for _ in keys]
    for j, c in enumerate(cols):
        for k, v in c.items():
            rows[keys[k]][j] = v
    for t, c in enumerate(rhss):
        for k, v in c.items():
            rows[keys[k]][n + t] = v
    piv = {}
    for r in rows:
        for pc, pr in piv.items():
            if pc in r:
                f = r[pc]
                for kk, vv in pr.items():
                    nv = r.get(kk, 0) - f * vv
                    if nv == 0:
                        r.pop(kk, None)
                    else:
                        r[kk] = nv
        cand = [kk for kk in r if kk < n]
        if not cand:
            if any(v != 0 for v in r.values()):
                raise ValueError("inconsistent")
            continue
        pc = min(cand)
        f = r[pc]
        r = {kk: vv / f for kk, vv in r.items()}
        for opc, opr in piv.items():
            if pc in opr:
                g = opr[pc]
                for kk, vv in r.items():
                    nv = opr.get(kk, 0) - g * vv
                    if nv == 0:
                        opr.pop(kk, None)
                    else:
                        opr[kk] = nv
        piv[pc] = r
    xs = []
    for t in range(nr):
        x = [Fraction(0)] * n
        for pc, pr in piv.items():
            x[pc] = pr.get(n + t, Fraction(0))
        xs.append(x)
    return xs


# --- the endpoint series ------------------------------------------------------------------------------------------------------
import omega7_g9_fp as fpm  # noqa: E402

_KIT = {}


def kit(order=12):
    if order not in _KIT:
        _KIT[order] = fpm.Kit(order)
    return _KIT[order]


def endpoint_const(expr, which, order=12):
    """(constant term, divergent part) of expr at 'pi2' (x^0 L^0) or 'zero' (t^0), as sympy expressions in the parameters; the divergent part is the
    sum of the terms x^n L^k with n < 0 or (n = 0, k > 0), and t^n with n < 0"""
    kt = kit(order)
    T = to_dict(expr)
    const = fpm.PR.zero
    div = {}
    for ge, pd in T.items():
        c, d = kt.fp(ge, which)
        pc = fpm.PR.zero
        for pe, cf in pd.items():
            m = fpm.PR.one
            for g, e in zip(fpm.PG, pe):
                if e:
                    m = m * g**e
            pc = pc + m * fpm.rq(cf.numerator, cf.denominator)
        const = const + pc * c
        for k, v in d.items():
            div[k] = div.get(k, fpm.PR.zero) + pc * v
    div = {k: v for k, v in div.items() if v != 0}
    return const.as_expr(), {k: v.as_expr() for k, v in div.items()}


def endpoint_series(expr, which, order=12):
    """{(n, k): coefficient} of expr at 'pi2' (x^n L^k) or 'zero' (t^n)"""
    kt = kit(order)
    T = to_dict(expr)
    tot = {}
    for ge, pd in T.items():
        ser = kt.mono(ge, which)
        pc = fpm.PR.zero
        for pe, cf in pd.items():
            m = fpm.PR.one
            for g, e in zip(fpm.PG, pe):
                if e:
                    m = m * g**e
            pc = pc + m * fpm.rq(cf.numerator, cf.denominator)
        for key, v in ser.d.items():
            tot[key] = tot.get(key, fpm.PR.zero) + pc * v
    return {k: v.as_expr() for k, v in tot.items() if v != 0}


def value_at(expr, which, order=12, strict=True):
    c, bad = endpoint_const(expr, which, order)
    if strict and bad:
        raise ValueError(f"divergent at {which}: {bad}")
    return c, bad


# --- primitives in the generator ring ------------------------------------------------------------------------------------------
WT = {LT: 1, TH: 1, C: 2, D3: 3, K2: 3, K3: 4, N2: 4, D4: 4, N3: 5, NL: 5, MX: 5}
PWT = {Q: 1, PI: 1, Z3: 3, Z5: 5, Z7: 7}


def gweight(ge):
    return sum(WT.get(g, 0) * e for g, e in zip(GENS, ge))


_DM = {}


def dmono(ge):
    if ge not in _DM:
        m = sp.Mul(*[g**e for g, e in zip(GENS, ge)])
        _DM[ge] = to_dict(ddth(m))
    return _DM[ge]


NONU = [g for g in GENS if g not in (U, UI)]


def candidates(wmax, urange=(-2, 2), gens=None):
    """all monomials of weight <= wmax in the non-algebraic generators and u^e (e in urange); exponent tuples in GENS order"""
    gens = gens or NONU
    ranges = [range(0, wmax // WT[g] + 1) for g in gens]
    out = []
    for ex in itertools.product(*ranges):
        if sum(WT[g] * e for g, e in zip(gens, ex)) > wmax:
            continue
        for e in range(urange[0], urange[1] + 1):
            d = dict(zip(gens, ex))
            out.append(tuple(max(e, 0) if g == U else max(-e, 0) if g == UI else d.get(g, 0) for g in GENS))
    return out


class NotIntegrable(Exception):
    pass


def integrate(target, wextra=1, urange=(-2, 2)):
    """an antiderivative of target in the ring (no constant), by the linear ansatz over monomials of weight <= weight(target) + wextra.
    The parameters (q, pi_, z3, ..., w_i) are carried as coefficients: the derivation has rational entries, so one elimination serves every
    parameter monomial of the target."""
    T = to_dict(target)
    if not T:
        return sp.Integer(0)
    wt = max(gweight(ge) for ge in T)
    cands = candidates(wt + wextra, urange)
    zero_pe = (0,) * len(PARAMS)
    cols = [{ge: pd[zero_pe] for ge, pd in dmono(ge0).items()} for ge0 in cands]
    assert all(len(pd) == 1 for ge0 in cands[:50] for pd in dmono(ge0).values()), "the derivation of a generator monomial carries a parameter"
    pms = sorted({pe for pd in T.values() for pe in pd})
    rhss = [{ge: pd[pe] for ge, pd in T.items() if pe in pd} for pe in pms]
    try:
        xs = rref_solve(cols, rhss)
    except ValueError:
        raise NotIntegrable(f"no antiderivative in the span of {len(cands)} monomials (weight <= {wt + wextra})")
    out = 0
    for pe, x in zip(pms, xs):
        pm = sp.Mul(*[p**e for p, e in zip(PARAMS, pe)])
        for ge, xv in zip(cands, x):
            if xv != 0:
                out += sp.Rational(xv.numerator, xv.denominator) * pm * sp.Mul(*[g**e for g, e in zip(GENS, ge)])
    out = norm_u(out)
    r = sp.expand(ddth(out) - sp.expand(target))
    assert r == 0, r
    return out


def make_prim(kind, target, m, verbose=True):
    """the primitive of `target` with the constant of the rule: kind 'P' (L rule, P' = target, P(0) = 0) or 'W' (Y rule, W' = target, W(pi/2) = 0)"""
    t0 = time.time()
    try:
        F = integrate(target)
    except NotIntegrable:
        FAILED.append((kind, m, "no antiderivative in the ring"))
        return sp.Integer(0)                                  # the rule is applied with 0: the symbolic residual and the numerical identity then fail
    c0, bad = value_at(F, "zero" if kind == "P" else "pi2", strict=False)
    if bad:
        FAILED.append((kind, m, f"divergent terms at the end: {bad}"))
    F = sp.expand(F - c0)
    if MUTATE and MUTATE.startswith(f"{kind}{m}_"):
        if MUTATE.endswith("_const"):
            F = F + sp.Rational(1, 100)
        elif MUTATE.endswith("_drop"):
            terms = sorted(sp.Add.make_args(sp.expand(F)), key=lambda t: (-max(gweight(g) for g in to_dict(t)), str(t)))
            F = sp.expand(F - terms[0])
    if verbose:
        print(f"    {kind} at level {m}: {len(sp.Add.make_args(F))} terms, constant {c0} ({time.time() - t0:.1f} s)", flush=True)
    return F


def pilot(levels=(7, 6), k=8):
    ch = Chain(k, make_prim)
    for m in levels:
        ch.Lrule(m)
        ch.Yrule(m)
    return ch


if __name__ == "__main__":
    t0 = time.time()
    ch = pilot()
    for m in sorted(ch.alpha):
        print(f"alpha[{m}] = {ch.alpha[m]}")
    for m in sorted(ch.beta):
        print(f"beta[{m}] = {sp.expand(ch.beta[m]) if m >= 5 else '...'}")
    print(f"({time.time() - t0:.0f} s)")
