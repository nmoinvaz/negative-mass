#!/usr/bin/env python3
"""Closure at eta = 0 on the conical shifts regular there (issue #349).

Shift u = F(x/rho), eta = x/rho, on N = 8 det(rho^2 R3) = 0 (conical_closure.py, det_classify.md section 6). #172 expanded the
null covectors k = u_rho (L2 + w L1), m = u_rho (L2 - w L1) of R = aa - bb at large eta; this script expands them at eta = 0,
where F is a Taylor series, for the three families of conical_global.md section 2 / conical_eta0.md that are regular there:

    generic  F(0) = f not in {0, +-1}, F'(0) = g != 0: the analytic two-parameter family (order j of N solves a_{j+2})
    pm1      F(0) = +-1, F'(0) = g != 0: the one-parameter family (order j of N solves a_{j+1})
    even     F(0) = 1, F'(0) = 0: the even solution F = 1 + 2/5 eta^2 - 22/125 eta^4 + 998/10625 eta^6 - ...

The pair and the Frobenius coefficients are conical_closure's `pair` and `EB`, imported unchanged and run on a truncated
Laurent series class `Ts` in eta (coefficients in Q(f, g), exact; the first unknown exponent is tracked through every product,
inverse, square root and derivative). h = eta^2 F'^2/2 vanishes at eta = 0, so L2 = Z/h and w have poles there: O+ = k ^ dk and
O- = m ^ dm are Laurent series in eta with the normalization of #172 (both covectors carry u_rho in d rho).

Checks (a failed check is a result; --mutate=NAME runs one control):
  hats_n         the own-Ricci hats give det_classify's N, and N(eta = 0) = 2 F'^2 (F^2 - 1)(F F'' + F'^2), dN/dF'' = 2 F'^2 F (F^2 - 1)
  planted_bessel the Bessel family u = c x + g(rho) of #162 through Ts, pair and EB: O+ + O- = 2 g'(g'^2 + 4 c^2), {O+, O-} = {O_k, O_m}
  planted_series Ts against exact rational functions (sympy) for a truncated polynomial shift off N = 0; the sqrt of a series
  taylor         the Taylor jets of the three families: N vanishes through the order the unknowns reach; #167's printed coefficients
  taylor_num     the generic jets against an independent integration of N = 0 from eta = 0 (mpmath)
  obstruction    O+- as Laurent series in eta with coefficients in Q(f, g): the leading orders and coefficients
  truncation     one more order of F changes nothing; how many orders O+- needs
  symmetry       (f, g) -> (-f, -g) maps O+- to -O+-
  zero_set       the zero sets in the (f, g) plane, order by order; the real points where every coefficient vanishes
  coord_num      O+- from numerical derivatives of the explicit covectors at 40 digits against the series
Usage: conical_closure_eta0.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--controls=n1,n2 [--skip-baseline]] [--logdir=DIR]
Exit 1 if a check fails or a control does not fire on its target only."""
import os
import subprocess
import sys
import time
from fractions import Fraction

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = _argv[:1]  # conical_closure, conical_limit and det_classify read sys.argv when imported
import conical_closure as cc  # noqa: E402
import det_classify as dc  # noqa: E402
sys.argv = _argv

R = sp.Rational
INF = 10**9
CAPREL = 40  # relative precision given to the inverse or the square root of an exact (untruncated) series

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "n-ysign": (["hats_n"], "hats with the sign of Y flipped (cc.hats(-1))"),
    "bes-sum": (["planted_bessel"], "expects O+ + O- = 2 g'(g'^2 + 2 c^2)"),
    "bes-ode": (["planted_bessel"], "the jets of g from the ODE with -eps in place of eps"),
    "ser-dr": (["planted_series"], "d/d rho of a function of eta taken as +eta f' in place of -eta f'"),
    "ser-trunc": (["planted_series"], "the truncated shift loses its second-highest coefficient (inside the claimed range)"),
    "ser-prec": (["planted_series"], "the truncated shift claims two more known orders than it has"),
    "tay-a2": (["taylor"], "a_2 = -g^2/f in place of -g^2/(2 f)"),
    "tay-even": (["taylor"], "the even solution with b1 = 1/2 in place of 2/5"),
    "num-g": (["taylor_num"], "the integration starts from 1.001 g"),
    "eb-cross": (["obstruction"], "cc.EB with the L2 ^ d(w^2) ^ L1/(2 w^2) term dropped from B"),
    "norm-scale": (["normalization"], "m^ = -(g/2) eta m' in place of -(g/2) eta^2 m'"),
    "trunc-drop": (["truncation"], "the run with F through a_{n-1} has a_{n-2} set to 0"),
    "sym-sign": (["symmetry"], "expects O+- (-f, -g) = +O+- (f, g)"),
    "zset-add": (["zero_set"], "O-'s leading coefficient on the generic family times (g - 1)"),
    "coord-u": (["coord_num"], "the coordinate components k_t = alpha - beta u"),
}

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def exact(prec):
    return prec >= INF // 2


# ---------------------------------------------------------------------------------------------------------------
# Ts: sum d[n] eta^n known for n < prec (prec is the first exponent that is not known); n may be negative
# ---------------------------------------------------------------------------------------------------------------
class Ts:
    __slots__ = ("d", "prec", "K")
    CUT = None  # when set, products drop the exponents >= CUT (a caller that needs one coefficient only)

    def __init__(self, d, prec, K):
        self.K = K
        self.prec = prec
        self.d = {k: v for k, v in d.items() if v != 0 and k < prec}

    @staticmethod
    def const(c, K):
        return Ts({0: K(c)} if c != 0 else {}, INF, K)

    def conv(s, o):
        if isinstance(o, Ts):
            return o
        if isinstance(o, (int, sp.Integer, sp.Rational)):
            o = sp.Rational(o)
            return Ts({0: s.K(int(o.p)) / s.K(int(o.q))} if o != 0 else {}, INF, s.K)
        return Ts({0: o} if o != 0 else {}, INF, s.K)  # a field element

    def val(s):
        return min(s.d, default=s.prec)

    def __add__(s, o):
        o = s.conv(o)
        r = dict(s.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return Ts(r, min(s.prec, o.prec), s.K)
    __radd__ = __add__

    def __neg__(s):
        return Ts({k: -v for k, v in s.d.items()}, s.prec, s.K)

    def __sub__(s, o):
        return s + (-s.conv(o))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        o = s.conv(o)
        if (not s.d and exact(s.prec)) or (not o.d and exact(o.prec)):
            return Ts({}, INF, s.K)
        pr = min(s.prec + o.val(), o.prec + s.val())
        top = pr if Ts.CUT is None else min(pr, Ts.CUT)
        r = {}
        for n1, v1 in s.d.items():
            for n2, v2 in o.d.items():
                if n1 + n2 < top:
                    r[n1 + n2] = r.get(n1 + n2, 0) + v1 * v2
        return Ts(r, pr, s.K)
    __rmul__ = __mul__

    def __pow__(s, n):
        assert isinstance(n, int) and n >= 1
        r = s
        for _ in range(n - 1):
            r = r * s
        return r

    def lead(s):
        assert s.d, "a series with no nonzero known coefficient has no leading term"
        v = s.val()
        return v, s.d[v]

    def inv(s):
        v, a0 = s.lead()
        rel = min(s.prec - v, CAPREL)
        mr = Ts({n - v: -c / a0 for n, c in s.d.items() if n > v}, rel, s.K)
        out = Ts({0: s.K(1)}, rel, s.K)
        term = out
        while True:  # 1/(1 + r) = sum (-r)^k, truncated at the relative precision
            term = Ts((term * mr).d, rel, s.K)
            if not term.d:
                break
            out = out + term
        return Ts({n - v: c / a0 for n, c in out.d.items()}, rel - v, s.K)

    def __truediv__(s, o):
        o = s.conv(o)
        assert o.d, "division by a series with no nonzero known coefficient"
        if len(o.d) == 1 and exact(o.prec):  # exact monomial
            (n, c), = o.d.items()
            return Ts({k - n: v / c for k, v in s.d.items()}, INF if exact(s.prec) else s.prec - n, s.K)
        return s * o.inv()

    def __rtruediv__(s, o):
        return s.conv(o) * s.inv()

    def D(s):
        """d/d eta."""
        return Ts({n - 1: n * c for n, c in s.d.items() if n}, INF if exact(s.prec) else s.prec - 1, s.K)

    def Dgen(s, gen):
        """Coefficientwise derivative with respect to a generator of the coefficient field."""
        return Ts({n: c.diff(gen) for n, c in s.d.items()}, s.prec, s.K)

    def shift(s, m):
        return Ts({n + m: c for n, c in s.d.items()}, INF if exact(s.prec) else s.prec + m, s.K)

    def sqrt(s, root):
        """sqrt for a series with even valuation whose leading coefficient a0 equals root^2 (a field element)."""
        v, a0 = s.lead()
        assert v % 2 == 0 and root * root == a0, "the leading coefficient is not root^2 or the valuation is odd"
        rel = min(s.prec - v, CAPREL)
        r = Ts({n - v: c / a0 for n, c in s.d.items() if n > v}, rel, s.K)
        out = Ts({0: s.K(1)}, rel, s.K)
        term = out
        k = 0
        while True:  # sqrt(1 + r) = sum binom(1/2, k) r^k
            k += 1
            term = Ts((term * r).d, rel, s.K)
            if not term.d:
                break
            b = sp.binomial(R(1, 2), k)
            out = out + term * (s.K(int(b.p)) / s.K(int(b.q)))
        return Ts({n + v // 2: c * root for n, c in out.d.items()}, rel + v // 2, s.K)

    def trunc(s, top):
        """The same series declared known only below `top`."""
        return Ts(s.d, min(s.prec, top), s.K)


def field_sqrt(a0, gens):
    """A square root of the field element a0 = num/den, from the irreducible factors of num and den (exponents even, constant a
    rational square); the sign is the one with a positive constant, so sqrt(f^2/g^2) = f/g."""
    out = 1
    for part, sgn in ((a0.numer, 1), (a0.denom, -1)):
        c, fl = sp.factor_list(part.as_expr())
        rc = sp.sqrt(c)
        assert rc.is_Rational, ("the constant is not a rational square", c)
        out = out * (rc ** sgn)
        for fac, e in fl:
            assert e % 2 == 0, ("an irreducible factor of odd multiplicity", fac, e)
            out = out * fac ** (sgn * e // 2)
    return a0.field.from_expr(sp.sympify(out))


# ---------------------------------------------------------------------------------------------------------------
# Exact series evaluation of the polynomials in the jets
# ---------------------------------------------------------------------------------------------------------------
def rat(c, K):
    c = sp.Rational(c)
    return K(int(c.p)) / K(int(c.q))


def eval_poly(P, base, K, cut=None):
    """Evaluate a sympy Poly in (eta, F0, F1, F2) on the series base = (F, F', F'') (Ts objects) with exact coefficients."""
    old, Ts.CUT = Ts.CUT, cut
    try:
        pw = [{0: Ts.const(1, K)}, {0: Ts.const(1, K)}, {0: Ts.const(1, K)}]

        def power(i, n):
            if n not in pw[i]:
                pw[i][n] = power(i, n - 1) * base[i]
            return pw[i][n]
        tot = Ts({}, INF, K)
        for (e, i0, i1, i2), c in P.terms():
            term = (power(0, i0) * power(1, i1) * power(2, i2)).shift(e) * rat(c, K)
            tot = tot + term
        return tot
    finally:
        Ts.CUT = old


def nsys(ysign=1):
    """N = 8 det(hats) at rho = 1 from the own-Ricci hats of conical_closure, as a polynomial in (eta, F0, F1, F2)."""
    H = cc.hats(ysign).subs(cc.rho, 1)
    return H, sp.expand(8 * H.det())


# ---------------------------------------------------------------------------------------------------------------
# Taylor jets of N = 0 at eta = 0
# ---------------------------------------------------------------------------------------------------------------
_NPOLY = {}


def npoly(ysign=1):
    if ysign not in _NPOLY:
        _NPOLY[ysign] = sp.Poly(nsys(ysign)[1], cc.eta, cc.F0, cc.F1, cc.F2)
    return _NPOLY[ysign]


def n_series(coefs, K, cut, ysign=1):
    """N(eta, F, F', F'') for F = sum coefs[k] eta^k (exact polynomial), as a Ts truncated below eta^cut."""
    F = Ts({k: c for k, c in enumerate(coefs)}, INF, K)
    d1 = F.D()
    return eval_poly(npoly(ysign), (F, d1, d1.D()), K, cut=cut)


def n_coef(coefs, K, j, ysign=1):
    return n_series(coefs, K, j + 1, ysign).d.get(j, K(0))


def taylor_jets(kind, nmax, ysign=1, mut=None):
    """The coefficients a_0..a_nmax of F = sum a_k eta^k on N = 0, in the coefficient field Q(f, g) (generic, pm1 with f = +-1)
    or Q (even). Order j of N is linear in the newest unknown a_{j+s} (s = 2 generic, 1 pm1): it is solved from the values at
    a_{j+s} = 0, 1, and linearity is checked at 2. Returns (a, K, info), info['alpha'][i] the coefficient of a_{i+2} in order
    i + 2 - s."""
    info = {"alpha": [], "lin": True}
    if kind == "generic":
        K, f, g = field("f,g", QQ)
        a, s = [f, g], 2
    elif kind in ("pm1", "pm1m"):
        K, g = field("g", QQ)
        f = K(1) if kind == "pm1" else K(-1)
        a, s = [f, g], 1
    elif kind == "even":
        K, g = field("g", QQ)
        b1 = R(1, 2) if mut == "tay-even" else R(2, 5)
        a, s = [K(1), K(0), K(b1)], None
    else:
        raise ValueError(kind)
    if kind == "even":
        # N has only even powers; F = 1 + b1 eta^2 + ..., b1 = 2/5 from order 4 (conical_global.md), then order 2k + 2 solves a_{2k}
        coefs = list(a) + [K(0)] * (nmax - 2)
        for k in range(2, nmax // 2 + 1):
            vals = []
            for v in (0, 1, 2):
                coefs[2 * k] = K(v)
                vals.append(n_coef(coefs[:2 * k + 1], K, 2 * k + 2, ysign))
            alpha = vals[1] - vals[0]
            info["lin"] &= (vals[2] - vals[0] == 2 * alpha)
            info["alpha"].append(alpha)
            coefs[2 * k] = -vals[0] / alpha
        return coefs[:nmax + 1], K, info
    for m in range(2, nmax + 1):
        j = m - s
        vals = [n_coef(a + [K(v)], K, j, ysign) for v in (0, 1, 2)]
        alpha = vals[1] - vals[0]
        info["lin"] &= (vals[2] - vals[0] == 2 * alpha)
        info["alpha"].append(alpha)
        new = -vals[0] / alpha
        if mut == "tay-a2" and m == 2 and kind == "generic":
            new = new * 2
        a.append(new)
    return a, K, info


# ---------------------------------------------------------------------------------------------------------------
# The null pair and the Frobenius coefficients on the jets
# ---------------------------------------------------------------------------------------------------------------
class Mat3:
    """A 3 x 3 container indexable like the sympy Matrix that conical_closure.pair reads."""

    def __init__(self, e):
        self.e = e

    def __getitem__(self, ij):
        return self.e[ij]


def Dx_eta(f):  # d/dx = d/d eta at rho = 1
    return f.D() if isinstance(f, Ts) else 0


def Dr_eta(f, sgn=-1):  # d/d rho of a degree-0 function of eta at rho = 1: -eta f'
    return sgn * f.D().shift(1) if isinstance(f, Ts) else 0


def as_ts(v, K):
    return v if isinstance(v, Ts) else Ts.const(int(v), K)


def core(a, K, ysign=1, drop_cross=False, rsgn=-1, exactF=False, over=0):
    """h, S11, w2, E, B (Ts in eta, rho = 1) of the Taylor coefficients a of F, through cc.pair and cc.EB."""
    H = cc.hats(ysign).subs(cc.rho, 1)
    F = Ts({k: c for k, c in enumerate(a)}, INF if exactF else len(a) + over, K)
    d1 = F.D()
    base = (F, d1, d1.D())
    R3 = Mat3({(i, j): eval_poly(sp.Poly(H[i, j], cc.eta, cc.F0, cc.F1, cc.F2), base, K) for i in range(3) for j in range(3)})
    pr = cc.pair(R3)
    L2 = [as_ts(v, K) for v in pr["L2"]]
    L1 = [as_ts(v, K) for v in pr["L1"]]
    E, B = cc.EB(L2, L1, pr["w2"], F, Dx_eta, lambda f_: Dr_eta(f_, rsgn), drop_cross=drop_cross)
    return dict(h=pr["h"], S11=pr["S11"], w2=pr["w2"], E=E, B=B, F=F, L2=L2, L1=L1)


def obstruction(a, K, wsign=1, **kw):
    """O+ = 2h(E + wB), O- = 2h(E - wB) as Ts in eta (rho = 1), w = wsign * root, root the square root of the leading coefficient
    of w2 with a positive constant (f/g on the generic family, so that k = u_rho (L2 + w L1) is the covector that is regular at
    eta = 0 when wsign = sign f)."""
    ob = core(a, K, **kw)
    v, a0 = ob["w2"].lead()
    w = ob["w2"].sqrt(wsign * field_sqrt(a0, K.gens))
    h, E, B = ob["h"], ob["E"], ob["B"]
    ob.update(w=w, Op=(E + w * B) * h * 2, Om=(E - w * B) * h * 2)
    return ob


def show(name, s, indent="    "):
    print(f"{indent}{name}: known below eta^{s.prec}" + ("" if s.d else ", no nonzero coefficient"))
    for n in sorted(s.d):
        print(f"{indent}  eta^{n}: {sp.factor(s.d[n].as_expr())}")


# ---------------------------------------------------------------------------------------------------------------
# Numeric helpers
# ---------------------------------------------------------------------------------------------------------------
def at_point(c, K, vals):
    """Value of a field element at rational generator values vals (a dict name -> Rational), as an exact sympy Rational."""
    return sp.Rational(sp.nsimplify(c.as_expr().subs(vals), rational=True)) if c != 0 else sp.Integer(0)


def ts_value(s, K, vals, e, upto=None):
    """sum d[n] e^n at the exact rational point (mpf e), over the known exponents (or n <= upto)."""
    tot = mp.mpf(0)
    for n, c in s.d.items():
        if upto is not None and n > upto:
            continue
        r = at_point(c, K, vals)
        tot += mp.mpf(r.p) / r.q * mp.mpf(e) ** n
    return tot


# ---------------------------------------------------------------------------------------------------------------
# hats_n
# ---------------------------------------------------------------------------------------------------------------
def c_hats_n():
    ys = -1 if MUT == "n-ysign" else 1
    H, Nj = nsys(ys)
    typed = dc.conical_N().subs({dc.F0_: cc.F0, dc.F1_: cc.F1, dc.F2_: cc.F2, dc.ETA: cc.eta})
    ok_a = sp.simplify(Nj - sp.expand(typed)) == 0
    N0 = sp.expand(Nj.subs(cc.eta, 0))
    want0 = 2 * cc.F1**2 * (cc.F0**2 - 1) * (cc.F0 * cc.F2 + cc.F1**2)
    ok_b = sp.simplify(N0 - sp.expand(want0)) == 0
    dN0 = sp.expand(sp.diff(Nj, cc.F2).subs(cc.eta, 0))
    ok_c = sp.simplify(dN0 - 2 * cc.F1**2 * cc.F0 * (cc.F0**2 - 1)) == 0
    check("hats_n", ok_a and ok_b and ok_c,
          f"8 det of the own-Ricci hats equals det_classify.conical_N(): {ok_a}; N(eta = 0) = 2 F'^2 (F^2 - 1)(F F'' + F'^2) "
          f"(conical_global.md L1): {ok_b}; dN/dF''(eta = 0) = 2 F'^2 F (F^2 - 1) (L2): {ok_c}")


# ---------------------------------------------------------------------------------------------------------------
# planted_bessel: u = c x + g(rho) of #162 through Ts, cc.pair and cc.EB (the same functions the real runs use)
# ---------------------------------------------------------------------------------------------------------------
def bessel_blocks():
    """The entries of the Bessel block as polynomials in (G1 = g', G2 = g'', RI = 1/rho), from cc.printed_block on u = c x + g(rho)."""
    c = sp.Symbol("c")
    g = sp.Function("g")(cc.rho)
    u = c * cc.x + g
    B = cc.printed_block(u, lambda e: sp.diff(e, cc.x), lambda e: sp.diff(e, cc.rho), cc.rho)
    G1, G2, RI = sp.symbols("G1 G2 RI")
    B = B.subs({sp.Derivative(g, (cc.rho, 2)): G2}).subs({sp.Derivative(g, cc.rho): G1}).subs(cc.rho, 1 / RI)
    return c, G1, G2, RI, B.applyfunc(sp.expand)


def bessel_O(cv, g1, rho0, eps, nser=7, ode_sign=1):
    """O+ and O- (exact, as sympy numbers) of the Bessel family at the exact jet (c, g', rho): phi = g'(rho0 + s) solves
    phi' = eps (phi^2 + 2 c^2) - phi/rho (g'' + g'/rho = eps (g'^2 + 2 c^2)); Ts in s, coefficients in Q(x)."""
    K, X = field("x", QQ)
    cs, G1, G2, RI, Bk = bessel_blocks()
    rho = Ts({0: rat(rho0, K), 1: K(1)}, INF, K)
    rinv = rho.inv()
    e = ode_sign * eps
    phi = Ts({0: rat(g1, K)}, 1, K)
    c2 = Ts.const(2 * sp.Rational(cv) ** 2, K) if False else Ts({0: rat(2 * sp.Rational(cv) ** 2, K)}, INF, K)
    for n in range(nser):
        rhs = (phi * phi + c2) * e - phi * rinv
        phi = Ts({**phi.d, n + 1: rhs.d.get(n, K(0)) / (n + 1)}, n + 2, K)
    gser = Ts({n + 1: c_ / (n + 1) for n, c_ in phi.d.items()}, phi.prec + 1, K)
    u = gser + Ts({0: rat(cv, K) * X}, INF, K)
    sub = {cs: sp.Rational(cv)}
    ev = {}
    for i in range(3):
        for j in range(3):
            P = sp.Poly(Bk[i, j].subs(sub), G1, G2, RI)
            base = {G1: phi, G2: phi.D(), RI: rinv}
            tot = Ts({}, INF, K)
            for (i1, i2, ir), co in P.terms():
                t = Ts.const(1, K)
                for _ in range(i1):
                    t = t * base[G1]
                for _ in range(i2):
                    t = t * base[G2]
                for _ in range(ir):
                    t = t * base[RI]
                tot = tot + t * rat(co, K)
            ev[(i, j)] = tot
    pr = cc.pair(Mat3(ev))
    L2 = [as_ts(v, K) for v in pr["L2"]]
    L1 = [as_ts(v, K) for v in pr["L1"]]
    E, Bq = cc.EB(L2, L1, pr["w2"], u, lambda f_: f_.Dgen(X) if isinstance(f_, Ts) else 0,
                  lambda f_: f_.D() if isinstance(f_, Ts) else 0)
    v, a0 = pr["w2"].lead()
    w = pr["w2"].sqrt(field_sqrt(a0, K.gens))
    h = pr["h"]
    out = {}
    for nm, ex in (("E", E), ("B", Bq), ("w2", pr["w2"]), ("h", h)):
        out[nm] = ex.d.get(0, K(0)).as_expr()
    Op = ((E + w * Bq) * h * 2).d.get(0, K(0)).as_expr()
    Om = ((E - w * Bq) * h * 2).d.get(0, K(0)).as_expr()
    return sp.nsimplify(Op, rational=True), sp.nsimplify(Om, rational=True), out, (w.d.get(0, K(0)).as_expr())


def c_planted_bessel():
    ok_sum, ok_w, ok_pair, ok_x = True, True, True, True
    rows = []
    for eps in (1, -1):
        for cv, gv, rv in cc.JETS_B:
            Op, Om, out, w0 = bessel_O(cv, gv, rv, eps, ode_sign=-1 if MUT == "bes-ode" else 1)
            fac = gv**2 + (2 if MUT == "bes-sum" else 4) * sp.Rational(cv) ** 2
            ok_sum &= sp.simplify(Op + Om - 2 * gv * fac) == 0
            ok_w &= sp.simplify(out["w2"] - (gv**2 + 2 * sp.Rational(cv) ** 2) / gv**2) == 0
            Wv = sp.sqrt(gv**2 + 2 * sp.Rational(cv) ** 2)
            ok_k = sp.simplify(cc.O_closed(1, eps, gv, Wv, 1 / rv, cv))
            ok_m = sp.simplify(cc.O_closed(-1, eps, gv, Wv, 1 / rv, cv))
            same = (sp.simplify(Op - ok_k) == 0 and sp.simplify(Om - ok_m) == 0) or \
                   (sp.simplify(Op - ok_m) == 0 and sp.simplify(Om - ok_k) == 0)
            ok_pair &= same
            ok_x &= not (Op.free_symbols or Om.free_symbols)
            rows.append((eps, cv, gv, str(rv), Op, Om, ok_k, ok_m))
    print("  (eps, c, g', rho, O+, O-, O_k, O_m) of #162, exact:")
    for rw in rows:
        print("   ", rw)
    check("planted_bessel", ok_sum and ok_w and ok_pair and ok_x,
          f"u = c x + g(rho) of #162 through Ts (coefficients in Q(x)), cc.pair and cc.EB at {len(cc.JETS_B)} exact jets and eps = +-1: "
          f"O+ + O- = 2 g'(g'^2 + 4 c^2): {ok_sum}; w^2 = (g'^2 + 2 c^2)/g'^2: {ok_w}; {{O+, O-}} = {{O_k, O_m}} of cc.O_closed: "
          f"{ok_pair}; x drops out: {ok_x}")


# ---------------------------------------------------------------------------------------------------------------
# planted_series: Ts against exact rational functions (sympy), for a polynomial shift off N = 0
# ---------------------------------------------------------------------------------------------------------------
def laurent_rational(expr, var, upto):
    """Exact Laurent coefficients {exponent: Rational} of a rational function of var through exponent upto (the expression is
    reduced to a quotient of polynomials in the field QQ(var), which is much faster than sympy.cancel)."""
    Kx, xv = field(var, QQ)
    q = Kx.from_expr(expr)
    dn = {m[0]: sp.Rational(c.numerator, c.denominator) for m, c in q.numer.terms()}
    dd = {m[0]: sp.Rational(c.numerator, c.denominator) for m, c in q.denom.terms()}
    m0 = min(dd)
    d0 = {k - m0: c for k, c in dd.items()}
    n0 = min(dn) if dn else 0
    out = {}
    for k in range(0, upto - (n0 - m0) + 1):
        acc = dn.get(k + n0, 0) - sum(d0[i] * out.get(k - i, 0) for i in d0 if i >= 1 and k - i >= 0)
        out[k] = sp.Rational(acc) / d0[0]
    return {k + n0 - m0: v for k, v in out.items() if v != 0}


PLANT_A = [R(3), R(2), R(-1, 3), R(5, 7), R(1, 2), R(-1, 5), R(3, 11), R(-2, 9), R(1, 13)]  # a shift off N = 0, degree 8


def exact_SP(acoef):
    """S = 4hE and P = 4h^2 (E^2 - w2 B^2) of the polynomial shift u = sum a_k (x/rho)^k, exact (cc.printed_block, cc.pair, cc.EB
    with sympy derivatives), as rational functions of x at rho = 1."""
    xs, rs = cc.x, cc.rho
    u = sum(c * (xs / rs) ** k for k, c in enumerate(acoef))
    R3 = cc.printed_block(u, lambda e: sp.diff(e, xs), lambda e: sp.diff(e, rs), rs)
    pr = cc.pair(R3)
    E, B = cc.EB(pr["L2"], pr["L1"], pr["w2"], u, lambda f_: sp.diff(f_, xs), lambda f_: sp.diff(f_, rs))
    h, w2 = pr["h"], pr["w2"]
    S = (4 * h * E).subs(rs, 1)
    P = (4 * h**2 * (E**2 - w2 * B**2)).subs(rs, 1)
    return S, P


def c_planted_series():
    K, g = field("g", QQ)
    S_ex, P_ex = exact_SP(PLANT_A)
    UP = 14
    LS, LP = laurent_rational(S_ex, cc.x, UP), laurent_rational(P_ex, cc.x, UP)
    rows, ok = [], True
    for label, acoef, exactF in (("F truncated at degree 6", PLANT_A[:7], False), ("F exact, degree 8", PLANT_A, True)):
        a = [rat(c, K) for c in acoef]
        if MUT == "ser-trunc" and not exactF:
            a[-2] = K(0)  # a coefficient inside the claimed range is dropped
        ob = core(a, K, rsgn=+1 if MUT == "ser-dr" else -1, exactF=exactF, over=2 if (MUT == "ser-prec" and not exactF) else 0)
        h, E, B, w2 = ob["h"], ob["E"], ob["B"], ob["w2"]
        S_ts, P_ts = h * E * 4, (h * h * (E * E - w2 * B * B)) * 4
        for nm, ts, ex in (("S", S_ts, LS), ("P", P_ts, LP)):
            top = min(ts.prec, UP + 1)
            first = min(ts.d) if ts.d else 0
            good = all(at_point(ts.d.get(n, K(0)), K, {}) == ex.get(n, 0) for n in range(first, top))
            ok &= good and top - first >= 2
            rows.append(f"{label}: {nm} known below eta^{ts.prec} ({'exact' if exactF else 'claimed'}), first exponent {first}, "
                        f"coefficients through eta^{top - 1} equal the exact Laurent series: {good}")
    # the square root: a perfect square and a series that is not
    sq = Ts({-2: K(2), -1: K(3), 0: K(5), 1: K(7)}, INF, K)
    r1 = (sq * sq).sqrt(K(2))
    ok_sq1 = all(r1.d.get(n, 0) == sq.d.get(n, 0) for n in range(-2, 30)) and r1.prec >= 30
    gen = Ts({-4: K(4), -3: K(3), -2: K(R(-5, 2)), -1: K(1), 0: K(7)}, 3, K)
    r2 = gen.sqrt(K(2))
    sq2 = r2 * r2
    ok_sq2 = all(sq2.d.get(n, 0) == gen.d.get(n, 0) for n in range(-4, min(sq2.prec, gen.prec))) and sq2.prec >= gen.prec - 1
    ok &= ok_sq1 and ok_sq2
    for r_ in rows:
        print("   ", r_)
    check("planted_series", ok,
          "Ts, cc.pair, cc.EB on the polynomial shift u = sum a_k (x/rho)^k (a = 3, 2, -1/3, 5/7, 1/2, -1/5, 3/11, -2/9, 1/13, off N = 0): "
          "S = 4hE and P = 4h^2 (E^2 - w^2 B^2) equal the exact rational functions (cc.printed_block, cc.pair, cc.EB with sympy "
          "derivatives) coefficient by coefficient through the tracked precision, for F truncated at degree 6 and for the exact F; "
          f"sqrt of (2/eta^2 + 3/eta + 5 + 7 eta)^2 is exact: {ok_sq1}; sqrt of a truncated series squares back: {ok_sq2}; all: {ok}")


# ---------------------------------------------------------------------------------------------------------------
# taylor, taylor_num
# ---------------------------------------------------------------------------------------------------------------
JETS = {}


def jets(kind, nmax, mut=None):
    mut = mut if mut in ("tay-a2", "tay-even") else None
    key = (kind, nmax, mut)
    if key not in JETS:
        JETS[key] = taylor_jets(kind, nmax, mut=mut)
    return JETS[key]


NMAX = {"generic": 11, "pm1": 11, "pm1m": 11, "even": 14}


def c_taylor():
    res = []
    ok = True
    # generic
    n = NMAX["generic"]
    a, K, info = jets("generic", n, mut=MUT)
    f, g = K.gens
    alpha_ok = all(al == 2 * g**2 * f * (f**2 - 1) * (i + 2) * (i + 1) for i, al in enumerate(info["alpha"]))
    a2_ok = a[2] == -g**2 / (2 * f)
    ser = n_series(a, K, n + 3)
    zero_to = all(c == 0 for e, c in ser.d.items() if e <= n - 2)
    first = min(ser.d) if ser.d else None
    gen_ok = info["lin"] and alpha_ok and a2_ok and zero_to and first == n - 1
    res.append(f"generic through a_{n}: order j of N linear in a_{{j+2}}: {info['lin']}; its coefficient is 2 g^2 f (f^2 - 1)(j + 2)(j + 1) "
               f"for j = 0..{n - 2}: {alpha_ok}; F''(0) = -g^2/f: {a2_ok}; N(F) = 0 exactly through eta^{n - 2} and first nonzero at "
               f"eta^{first}: {zero_to and first == n - 1}")
    ok &= gen_ok
    # pm1, pm1m
    for kind, sg in (("pm1", 1), ("pm1m", -1)):
        n = NMAX[kind]
        a, K, info = jets(kind, n, mut=MUT)
        g = K.gens[0]
        alpha_ok = all(al == 12 * j * (j + 1) * g**3 for j, al in zip(range(1, n), info["alpha"]))
        a2_ok = 2 * a[2] == sg * (K(R(1, 6)) - g**2)
        ser = n_series(a, K, n + 2)
        zero_to = all(c == 0 for e, c in ser.d.items() if e <= n - 1)
        first = min(ser.d) if ser.d else None
        ok &= info["lin"] and alpha_ok and a2_ok and zero_to and first == n
        res.append(f"{kind} (F(0) = {sg}) through a_{n}: order j of N linear in a_{{j+1}}: {info['lin']}; its coefficient is 12 j (j + 1) g^3 "
                   f"for j = 1..{n - 1}: {alpha_ok}; F''(0) = {sg} (1/6 - g^2) (conical_global.md section 2): {a2_ok}; N(F) = 0 exactly through "
                   f"eta^{n - 1} and first nonzero at eta^{first}: {zero_to and first == n}")
    # even
    n = NMAX["even"]
    a, K, info = jets("even", n, mut=MUT)
    printed = [K(1), K(0), K(R(2, 5)), K(0), K(R(-22, 125)), K(0), K(R(998, 10625))]
    pr_ok = a[:7] == printed
    ser = n_series(a, K, n + 5)
    zero_to = all(c == 0 for e, c in ser.d.items() if e <= n + 2)
    first = min(ser.d) if ser.d else None
    bs = [R(0), R(2, 5), R(1), R(-1, 3), R(7, 2)]
    cub_ok = all(n_coef([K(1), K(0), K(b)], K, 4) == K(64 * b**3 * (5 * b - 2)) for b in bs)
    ok &= info["lin"] and pr_ok and zero_to and first == n + 4 and cub_ok
    res.append(f"even through a_{n}: 1 + 2/5 eta^2 - 22/125 eta^4 + 998/10625 eta^6 as printed in conical_global.md: {pr_ok}; the order-4 "
               f"coefficient of N for F = 1 + b eta^2 is 64 b^3 (5 b - 2) at 5 values of b: {cub_ok}; the order of a_{{2k}} is linear: "
               f"{info['lin']}; N(F) = 0 exactly through eta^{n + 2} and first nonzero at eta^{first}: {zero_to and first == n + 4}")
    for r_ in res:
        print("   ", r_)
    check("taylor", ok, "Taylor jets of N = 0 at eta = 0 in exact arithmetic for the three families; " + " | ".join(res))


def c_taylor_num():
    """The generic jets against an independent integration of N = 0 from eta = 0 (mpmath odefun), Newton on F'' at each step."""
    n = NMAX["generic"]
    a, K, _ = jets("generic", n)
    f, g = K.gens
    Nj = nsys()[1]
    Nf = sp.lambdify((cc.eta, cc.F0, cc.F1, cc.F2), Nj, "mpmath")
    dNf = sp.lambdify((cc.eta, cc.F0, cc.F1, cc.F2), sp.diff(Nj, cc.F2), "mpmath")
    rows, worst, ok = [], mp.mpf(0), True
    mp.mp.dps = 30
    try:
        for fv, gv in ((R(2), R(1)), (R(1, 2), R(1)), (R(-3), R(1, 2))):
            gv_eff = gv * (R(1001, 1000) if MUT == "num-g" else 1)
            vals = {sp.Symbol("f"): fv, sp.Symbol("g"): gv}
            co = [at_point(c, K, vals) for c in a]
            co = [mp.mpf(c.p) / c.q for c in co]

            def ser_val(e, d=0):
                tot = mp.mpf(0)
                for k, c in enumerate(co):
                    if k >= d:
                        tot += c * mp.ff(k, d) * e ** (k - d)
                return tot

            def rhs(e, y, fv=fv):
                f2 = ser_val(e, 2)
                for _ in range(60):
                    dq = Nf(e, y[0], y[1], f2) / dNf(e, y[0], y[1], f2)
                    f2 -= dq
                    if abs(dq) < mp.mpf(10) ** -27:
                        break
                return [y[1], f2]
            sol = mp.odefun(rhs, 0, [mp.mpf(fv.p) / fv.q, mp.mpf(gv_eff.p) / gv_eff.q], tol=mp.mpf(10) ** -24, degree=12)
            for e in (mp.mpf(1) / 100, mp.mpf(1) / 50):
                y = sol(e)
                rF = abs(y[0] - ser_val(e)) / abs(ser_val(e))
                rG = abs(y[1] - ser_val(e, 1)) / abs(ser_val(e, 1))
                worst = max(worst, rF, rG)
                ok &= rF < mp.mpf("1e-11") and rG < mp.mpf("1e-11")
                rows.append(f"(f, g) = ({fv}, {gv}), eta = {mp.nstr(e, 3)}: F integrated {mp.nstr(y[0], 14)} series {mp.nstr(ser_val(e), 14)} "
                            f"(rel {mp.nstr(rF, 2)}), F' rel {mp.nstr(rG, 2)}")
    finally:
        mp.mp.dps = 40
    for r_ in rows:
        print("   ", r_)
    check("taylor_num", ok,
          f"N = 0 integrated from eta = 0 by mpmath.odefun (30 digits, tolerance 1e-24, Newton on F'' from the series' guess) for 3 (f, g), "
          f"against the exact a_0..a_{n}: F and F' agree to 1e-11 relative at eta = 1/100, 1/50 (worst {mp.nstr(worst, 3)}): {ok}")


# ---------------------------------------------------------------------------------------------------------------
# obstruction, truncation, symmetry, zero_set
# ---------------------------------------------------------------------------------------------------------------
WSIGN = {"generic": 1, "pm1": 1, "pm1m": -1, "even": 1}  # w = f/g eta^-2 (...) on the generic and pm1 families: k is the line regular at 0
OBS = {}


def obs(kind, nmax=None, mut=None, over=0):
    mut = mut if mut == "eb-cross" else None
    nmax = NMAX[kind] if nmax is None else nmax
    key = (kind, nmax, mut, over)
    if key not in OBS:
        a, K, _ = jets(kind, NMAX[kind])
        OBS[key] = (obstruction(a[:nmax + 1], K, wsign=WSIGN[kind], drop_cross=(mut == "eb-cross"), over=over), K)
    return OBS[key]


def expr_of(c):
    return sp.factor(c.as_expr())


# Declared expectations (leading exponent, leading coefficient) of O+ = k ^ dk and O- = m ^ dm in the normalization of #172
f_, g_ = sp.symbols("f g")
EXPECT = {
    ("generic", "Op"): (3, -2 * g_**3 * (f_**2 + 1) / (f_**2 - 1)),
    ("generic", "Om"): (-1, -8 * g_ * (f_**2 - 1)),
    ("pm1", "Op"): (2, -g_**2 / 3),
    ("pm1", "Om"): (0, -4 * (24 * g_**2 + 1) / 3),
    ("pm1m", "Op"): (2, g_**2 / 3),
    ("pm1m", "Om"): (0, 4 * (24 * g_**2 + 1) / 3),
    ("even", "Op"): (6, -R(288, 3125)),
    ("even", "Om"): (2, -R(3712, 125)),
}
EXPECT_LEAD = {  # leading exponents and coefficients of h, S11, w2 (the pair is real: h > 0, S11 < 0, w2 > 0)
    "generic": {"h": (2, g_**2 / 2), "S11": (-2, -f_**2 / 2), "w2": (-4, f_**2 / g_**2)},
    "pm1": {"h": (2, g_**2 / 2), "S11": (-2, -R(1, 2)), "w2": (-4, 1 / g_**2)},
    "pm1m": {"h": (2, g_**2 / 2), "S11": (-2, -R(1, 2)), "w2": (-4, 1 / g_**2)},
    "even": {"h": (4, R(8, 25)), "S11": (-2, -2), "w2": (-6, R(25, 4))},
}


def c_obstruction():
    ok = True
    rows = []
    for kind in ("generic", "pm1", "pm1m", "even"):
        ob, K = obs(kind, mut=MUT)
        print(f"  family {kind} (jets through a_{NMAX[kind]}):")
        for nm in ("h", "S11", "w2", "w", "E", "B", "Op", "Om"):
            show(nm, ob[nm], indent="      ")
        # the normalization with the d rho component 1 (#172 section 1): E +- w B
        for nm, ex in (("E + wB (k' ^ dk', k' = L2 + w L1)", ob["E"] + ob["w"] * ob["B"]), ("E - wB (m' ^ dm')", ob["E"] - ob["w"] * ob["B"])):
            if ex.d:
                n0 = min(ex.d)
                print(f"      {nm}: known below eta^{ex.prec}, first term eta^{n0}: {expr_of(ex.d[n0])}")
        lead_ok = True
        for nm, (n0, c0) in EXPECT_LEAD[kind].items():
            s_ = ob[nm]
            good = bool(s_.d) and min(s_.d) == n0 and sp.simplify(s_.d[n0].as_expr() - c0) == 0
            lead_ok &= good
        pair_ok = True
        sgn_ok = {}
        for nm in ("Op", "Om"):
            s_ = ob[nm]
            n0, c0 = EXPECT[(kind, nm)]
            first = min(s_.d) if s_.d else None
            good = first == n0 and sp.simplify(s_.d[n0].as_expr() - c0) == 0 and s_.prec > n0 + 1
            pair_ok &= good
        ok &= lead_ok and pair_ok
        rows.append(f"{kind}: leading h, S11, w2 as declared (real pair, h > 0, S11 < 0, w^2 > 0): {lead_ok}; O+ starts at eta^{EXPECT[(kind, 'Op')][0]} "
                    f"with {EXPECT[(kind, 'Op')][1]} and O- at eta^{EXPECT[(kind, 'Om')][0]} with {EXPECT[(kind, 'Om')][1]}, both known past it "
                    f"(O+ below eta^{ob['Op'].prec}, O- below eta^{ob['Om'].prec}): {pair_ok}")
    for r_ in rows:
        print("   ", r_)
    check("obstruction", ok, "O+ = k ^ dk and O- = m ^ dm (normalization of #172, rho = 1) as Laurent series in eta with coefficients in Q(f, g) "
          "from cc.pair and cc.EB on the Taylor jets: " + " | ".join(rows))


def c_truncation():
    ok = True
    rows = []
    for kind in ("generic", "pm1", "pm1m", "even"):
        a, K, _ = jets(kind, NMAX[kind])
        nfull = NMAX[kind]
        full = obs(kind)[0]
        table = {}
        agree = True
        for m in range(3, nfull + 1):
            am = list(a[:m + 1])
            if MUT == "trunc-drop" and m == nfull - 1:
                am[m - 1] = K(0)  # the control: a coefficient inside the known range is lost
            ob = obstruction(am, K, wsign=WSIGN[kind])
            for nm in ("Op", "Om"):
                s_, t_ = ob[nm], full[nm]
                top = min(s_.prec, t_.prec)
                same = all(s_.d.get(n, 0) == t_.d.get(n, 0) for n in range(min(list(s_.d) + list(t_.d) + [top]), top))
                agree &= same
                n0, c0 = EXPECT[(kind, nm)]
                if n0 in s_.d and n0 not in table.get(nm, {}) and s_.prec > n0:
                    table.setdefault(nm, {})[n0] = m
        need = {nm: min(v.values()) if v else None for nm, v in table.items()}
        # one more order: the longest run against the one with a_{nfull - 1} at the top, on the common range
        ok &= agree and all(v is not None for v in need.values()) and set(need) == {"Op", "Om"}
        rows.append(f"{kind}: runs with F through a_m, m = 3..{nfull}, agree with the m = {nfull} run on every common coefficient: {agree}; "
                    f"the leading coefficient of O+ (eta^{EXPECT[(kind, 'Op')][0]}) is first known and final at m = {need.get('Op')}, that of O- "
                    f"(eta^{EXPECT[(kind, 'Om')][0]}) at m = {need.get('Om')}; O+- known below eta^{full['Op'].prec}, eta^{full['Om'].prec} at m = {nfull}")
    for r_ in rows:
        print("   ", r_)
    check("truncation", ok, "one more order of F changes nothing, and the order the leading coefficients need: " + " | ".join(rows))


def c_symmetry():
    ok = True
    rows = []
    # F -> -F: O+- (-f, -g) = -O+- (f, g), coefficientwise, generic family
    ob, K = obs("generic")
    f, g = K.gens
    neg = []
    mirror = []
    for nm in ("Op", "Om"):
        s_ = ob[nm]
        for n, c in s_.d.items():
            c2 = K.from_expr(c.as_expr().subs({sp.Symbol("f"): -sp.Symbol("f"), sp.Symbol("g"): -sp.Symbol("g")}, simultaneous=True))
            neg.append(c2 == (c if MUT == "sym-sign" else -c))
    # eta -> -eta (g -> -g): the unordered pair: sum and product
    S = ob["Op"] + ob["Om"]
    P = ob["Op"] * ob["Om"]
    for s_ in (S, P):
        for n, c in s_.d.items():
            c2 = K.from_expr(c.as_expr().subs({sp.Symbol("g"): -sp.Symbol("g")}))
            mirror.append(c2 == (-1) ** n * c)
    ok_a, ok_b = all(neg) and len(neg) >= 8, all(mirror) and len(mirror) >= 8
    rows.append(f"generic: (f, g) -> (-f, -g) maps every one of the {len(neg)} coefficients of O+ and O- to its negative: {ok_a}; "
                f"g -> -g maps the sum O+ + O- and the product O+ O- to their values at -eta ({len(mirror)} coefficients): {ok_b}")
    # pm1 <-> pm1m
    o1, K1 = obs("pm1")
    o2, K2 = obs("pm1m")
    g1 = sp.Symbol("g")
    cmp = []
    for nm in ("Op", "Om"):
        for n, c in o1[nm].d.items():
            c2 = o2[nm].d.get(n, 0)
            cmp.append(K2.from_expr(c.as_expr().subs(g1, -g1)) == (c2 if MUT == "sym-sign" else -c2))
    ok_c = all(cmp) and len(cmp) >= 8
    rows.append(f"pm1: O+- of F(0) = -1 at g equal minus O+- of F(0) = +1 at -g ({len(cmp)} coefficients): {ok_c}")
    # even: parity
    oe, Ke = obs("even")
    par = all(n % 2 == 0 for nm in ("Op", "Om") for n in oe[nm].d)
    rows.append(f"even: O+ and O- have even exponents only: {par}")
    ok = ok_a and ok_b and ok_c and par
    for r_ in rows:
        print("   ", r_)
    check("symmetry", ok, "F -> -F (with (t, x) -> (-t, -x) orientation) and the mirror eta -> -eta act on the series as the isometries do: " + " | ".join(rows))


def real_zero_free(poly_expr):
    """True if a univariate nonconstant irreducible polynomial has no real root."""
    syms = sorted(poly_expr.free_symbols, key=str)
    if len(syms) == 0:
        return True
    if len(syms) > 1:
        return None
    return sp.Poly(poly_expr, syms[0]).count_roots() == 0 if False else len(sp.real_roots(sp.Poly(poly_expr, syms[0]))) == 0


EXCLUDED = {"generic": [f_, f_ - 1, f_ + 1, g_], "pm1": [g_], "pm1m": [g_], "even": []}


def c_zero_set():
    ok = True
    rows = []
    for kind in ("generic", "pm1", "pm1m", "even"):
        ob, K = obs(kind)
        for nm in ("Op", "Om"):
            n0 = min(ob[nm].d)
            c0 = ob[nm].d[n0].as_expr()
            if MUT == "zset-add" and kind == "generic" and nm == "Om":
                c0 = c0 * (g_ - 1)
            num, den = sp.fraction(sp.together(c0))
            cn, fl = sp.factor_list(num)
            real_factors = []
            excl_factors = []
            for fac, e in fl:
                if any(sp.simplify(fac - ex) == 0 or sp.simplify(fac + ex) == 0 for ex in EXCLUDED[kind]):
                    excl_factors.append(fac)
                    continue
                rz = real_zero_free(fac)
                if rz is not True:
                    real_factors.append(fac)
            empty = not real_factors
            ok &= empty
            lead_zero = "zero set in the (f, g) plane: " + (" or ".join(f"{fc} = 0" for fc, _ in fl if not real_zero_free(fc)) or "empty")
            rows.append(f"{kind} {nm}: first term eta^{n0}, coefficient {sp.factor(c0)}; {lead_zero}; "
                        f"inside the family (excluded loci {EXCLUDED[kind]} removed) the zero set is {'empty' if empty else real_factors}")
    for r_ in rows:
        print("   ", r_)
    check("zero_set", ok, "real zero sets of the leading coefficients; empty on every family means O+ and O- are nonzero on a punctured "
          "neighborhood of eta = 0: " + " | ".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# normalization: the covectors regular at eta = 0, and the obstruction in that normalization
# ---------------------------------------------------------------------------------------------------------------
EXPECT_REG = {  # (O+hat, O-hat) = (E + wB, lam^2 (E - wB)) with lam = -(g/2) eta^2: (first exponent, coefficient)
    "generic": ((1, -2 * g_ * (f_**2 + 1) / (f_**2 - 1)), (1, -2 * g_ * (f_**2 - 1))),
    "pm1": ((0, -R(1, 3)), (2, -(24 * g_**2 + 1) / 3)),
    "pm1m": ((0, R(1, 3)), (2, (24 * g_**2 + 1) / 3)),
}


def c_normalization():
    ok = True
    rows = []
    for kind in ("generic", "pm1", "pm1m"):
        ob, K = obs(kind)
        g = K.gens[-1]
        lam = Ts({2 if MUT != "norm-scale" else 1: -g / 2}, INF, K)  # lam = -(g/2) eta^2 (the control: eta^1)
        kp = [ob["L2"][i] + ob["w"] * ob["L1"][i] for i in range(3)]
        mh = [(ob["L2"][i] - ob["w"] * ob["L1"][i]) * lam for i in range(3)]
        reg = all((not c.d) or min(c.d) >= 0 for c in kp + mh)
        fv = {"generic": sp.Symbol("f"), "pm1": 1, "pm1m": -1}[kind]
        m0 = [sp.simplify(c.d.get(0, K(0)).as_expr()) for c in mh]
        m0_ok = sp.simplify(m0[0] - 1) == 0 and sp.simplify(m0[1] - fv) == 0 and m0[2] == 0
        Oph = ob["E"] + ob["w"] * ob["B"]
        Omh = (ob["E"] - ob["w"] * ob["B"]) * lam * lam
        vals = []
        for s_, (n0, c0) in zip((Oph, Omh), EXPECT_REG[kind]):
            first = min(s_.d) if s_.d else None
            vals.append(first == n0 and sp.simplify(s_.d[n0].as_expr() - c0) == 0 and s_.prec > n0 + 1)
        ok &= reg and m0_ok and all(vals)
        zero_at_0 = [not (s_.d.get(0) is not None and s_.d[0] != 0) for s_ in (Oph, Omh)]
        rows.append(f"{kind}: k' = L2 + wL1 and m^ = -(g/2) eta^2 (L2 - wL1) are regular at eta = 0 (all components have exponents >= 0): {reg}; "
                    f"m^(0) = (1, {fv}, 0): {m0_ok}; k^ ^ dk^ = {expr_of(Oph.d[min(Oph.d)])} eta^{min(Oph.d)} + ..., m^ ^ dm^ = "
                    f"{expr_of(Omh.d[min(Omh.d)])} eta^{min(Omh.d)} + ... as declared: {all(vals)}; vanish at eta = 0: {zero_at_0}")
    for r_ in rows:
        print("   ", r_)
    check("normalization", ok, "the null covectors with smooth nonvanishing limits at eta = 0 and their Frobenius coefficients "
          "(the dρ-normalized k' and m^ = -(g/2) eta^2 m'): " + " | ".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# coord_num: O+- from numerical derivatives of the explicit covectors at 40 digits, no E or B
# ---------------------------------------------------------------------------------------------------------------
def explicit_u_poly(co):
    """u(x, rho) = sum co_k (x/rho)^k with exact rational co_k; (u, u_x, u_rho, u_xx, u_xrho, u_rhorho) lambdified to mpmath."""
    ex = sum(c * (cc.x / cc.rho) ** k for k, c in enumerate(co))
    ders = [ex, sp.diff(ex, cc.x), sp.diff(ex, cc.rho), sp.diff(ex, cc.x, 2), sp.diff(ex, cc.x, cc.rho), sp.diff(ex, cc.rho, 2)]
    return sp.lambdify((cc.x, cc.rho), ders, "mpmath")


COORD_PTS = [("generic", {"f": R(2), "g": R(1)}), ("generic", {"f": R(-3), "g": R(1, 2)}), ("generic", {"f": R(1, 2), "g": R(1, 3)}),
             ("pm1", {"g": R(1, 2)}), ("pm1m", {"g": R(-1, 3)}), ("even", {})]


def c_coord_num():
    ok, worst, rows = True, mp.mpf(0), []
    for kind, vals in COORD_PTS:
        a, K, _ = jets(kind, NMAX[kind])
        ob, _ = obs(kind)
        symvals = {sp.Symbol(k): v for k, v in vals.items()}
        co = [at_point(c, K, symvals) for c in a]
        fu = explicit_u_poly(co)
        if kind == "generic":
            plus_sgn = 1 if vals["f"] / vals["g"] > 0 else -1
        elif kind == "pm1":
            plus_sgn = 1 if vals["g"] > 0 else -1
        elif kind == "pm1m":
            plus_sgn = -1 if vals["g"] > 0 else 1
        else:
            plus_sgn = 1
        for e in (mp.mpf(1) / 100, mp.mpf(1) / 200):
            rv = mp.mpf(1) / 2
            xv = e * rv
            bad = MUT == "coord-u"
            Opn, Omn = cc.coord_O(fu, xv, rv, plus_sgn, bad), cc.coord_O(fu, xv, rv, -plus_sgn, bad)
            Sp = ts_value(ob["Op"], K, symvals, e) / rv**3
            Sm = ts_value(ob["Om"], K, symvals, e) / rv**3
            rp, rm = abs(Opn - Sp) / abs(Sp), abs(Omn - Sm) / abs(Sm)
            worst = max(worst, rp, rm)
            ok &= rp <= mp.mpf("1e-8") and rm <= mp.mpf("1e-8")
            rows.append(f"{kind} {vals}, eta = {mp.nstr(e, 3)}, rho = 1/2: O+ = {mp.nstr(Opn, 10)} (series {mp.nstr(Sp, 10)}), "
                        f"O- = {mp.nstr(Omn, 10)} (series {mp.nstr(Sm, 10)}), relative differences {mp.nstr(rp, 2)}, {mp.nstr(rm, 2)}")
    for r_ in rows:
        print("   ", r_)
    check("coord_num", ok,
          f"k = u_rho (L2 +- w L1) built numerically from u(x, rho) = F(x/rho) (the exact Taylor polynomial, exact derivatives), k ^ dk from mpmath "
          f"numerical derivatives of the components at 40 digits (cc.coord_O, no E or B), times rho^3 = 1/8, against the series at "
          f"{len(rows)} points: agree to 1e-8 relative (worst {mp.nstr(worst, 3)}): {ok}")


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("hats_n", c_hats_n), ("planted_bessel", c_planted_bessel), ("planted_series", c_planted_series), ("taylor", c_taylor),
          ("taylor_num", c_taylor_num), ("obstruction", c_obstruction), ("normalization", c_normalization),
          ("truncation", c_truncation), ("symmetry", c_symmetry), ("zero_set", c_zero_set), ("coord_num", c_coord_num)]


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"  ({time.time() - t1:.0f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    failed = [] if "skip-baseline" in OPTS else main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        names = OPTS["controls"].split(",") if "controls" in OPTS else list(MUTATIONS)
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        for name in names:
            want, what = MUTATIONS[name]
            args = [sys.executable, __file__, f"--mutate={name}"]
            p = subprocess.run(args, capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            extra = [f for f in fails if f not in want and f not in failed]
            controls_ok &= fired and not extra
            print(f"[{'FIRED' if fired and not extra else 'SILENT' if not fired else 'EXTRA'}] --mutate={name} ({what}): exit "
                  f"{p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        print(f"controls: {'all fired on target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
