#!/usr/bin/env python3
"""Independent rederivation of the closure obstruction of conical_closure.md (#172), issue #347.

Metric ds^2 = -dt^2 + (dx + u dt)^2 + d rho^2 + rho^2 d phi^2, u(x, rho) static. Where det R_3 = 0 the Ricci tensor is
R(xi, xi) = k(xi) m(xi) / 2 for two covectors k, m (null lines of R, fixed up to k -> lam k, m -> m / lam and a swap), and
closure of two_scalars.md needs k ^ dk = 0 and m ^ dm = 0 (bessel_closure.md section 1). With O+ and O- the coefficients of
dt ^ dx ^ d rho in k ^ dk and m ^ dm, normalized by k_rho = m_rho = u_rho, this script rederives, for u = F(x/rho) on the
series of conical_limit.md (#159),  rho^3 O+ = -64 F^3 eta^-4 + ..., rho^3 O- = 64 F eta^-4 + ..., so
rho^6 O+ O- = -4096 F^4 eta^-8 + O(eta^-10 ln eta), with no C at that order.

Method, own code throughout (nothing is imported from the repository, and conical_closure.py was not read):
  * Ricci tensor from the metric, by Christoffel symbols (sympy), as polynomials in the jets of u.
  * Null pair by a different route than a Schur complement: the null cone of R is two planes through the kernel; its
    trace on the plane t = 0 is the pair of lines l = (0, 1, s) with R_xx + 2 R_x,rho s + R_rho,rho s^2 = 0 (two roots of a
    quadratic). For l in ker k, R l = (k m(l) + m k(l))/4 is proportional to k, so k = R l, normalized to k_rho = u_rho.
  * Frobenius coefficient O = k . curl k = eps^abc k_a d_b k_c in the coordinates (t, x, rho) of a static covector.
  * For u = F(x/rho) everything is homogeneous (R_ab ~ rho^-2, k_a ~ rho^-1), so it is evaluated at rho = 1, x = eta, with
    d_x f = f', d_rho f = -f - eta f'. The series are truncated Laurent series in nu = 1/eta with polynomials in T = ln eta
    as coefficients in Q(F, C, B): class Ser, own product, inverse, square root and derivative.
  * `direct` re-computes the same quantities by sympy differentiation in (x, rho) of an explicit function, at 100 digits.

Shared with #172 (README of the raw folder): the metric and coframe, the normalization of k, m (#162), the series of #159
(typed from conical_limit.md and its output), sympy. Typed comparison targets (not inputs): R_3 of det_classify.md, the
printed frame entries and the theta-form of N, the table of #162, the table of #172.

Checks:
  ricci          own Ricci tensor: no phi components, only second derivatives, frame block = det_classify.md R_3
  conical        chain-rule jets of F(x/rho), rho^2 R_3 = the printed entries, 8 det R_3 = A0 + nu^2 A1 + nu^4 A2
  planted_pairs  the pencil route on R = (k m + m k)/4 of planted pairs: closed pairs give 0, non-integrable ones the known values
  planted_bessel the Bessel family u = c x + g(rho) through the same functions: O+ + O- = 2 g'(g'^2 + 4c^2), the table of #162
  homog          the rho = 1 evaluation of O equals full coordinate differentiation at exact points
  series_resid   det R_3 of the typed series vanishes to the order known
  series_pair    discriminant a perfect square, R = (k m + m k)/4 on all six entries, labels
  obstruction    rho^3 O+-, their product, the order, no C at the leading order
  compare172     the series of rho^3 O+- through nu^8 against the printed table of #172
  truncation     K = 4, 6, 8 agree; the free a_{4,1} = B run
  direct         sympy differentiation of an explicit function at 100 digits against the series, and the a_{4,1} sensitivity
  b41_effect     (only under --mutate=b41-plus and b41-kill) the effect of the a_{4,1} mutation as predicted in the README
Usage: conical_closure_ind.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--logdir=DIR]. Exit 1 if a check
fails or a control does not fire on exactly its declared checks."""
import os
import subprocess
import sys
import time
from functools import lru_cache

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

# name: (checks that must fail, what the mutation does); the declared sets are the effects computed in the development runs
MUTATIONS = {
    "ric-typed-y": (['ricci'], "the typed Y of det_classify.md with the sign of u_x u_rho flipped"),
    "ric-gamma": (['ricci', 'conical', 'planted_bessel', 'series_resid', 'series_pair', 'obstruction', 'compare172', 'truncation', 'direct'], "own Ricci tensor with the sign of the last quadratic Christoffel term flipped"),
    "jets-urr": (['conical', 'homog', 'series_resid', 'series_pair', 'obstruction', 'compare172', 'truncation', 'direct'], "u_rho,rho = (2 eta F' - eta^2 F'')/rho^2 in the chain rule"),
    "typed-a1": (['conical'], "the typed A1 of conical_limit.md with 5p^6 in place of 4p^6"),
    "plant-pass": (['planted_pairs'], "the planted closed pair closed-2 with a non-integrable m"),
    "plant-fail": (['planted_pairs'], "the planted non-integrable pair nonint-1 replaced by a closed pair"),
    "bes-sum": (['planted_bessel'], "expects O+ + O- = 2 g'(g'^2 + 2c^2)"),
    "bes-ode": (['planted_bessel'], "the ODE of the Bessel family with -eps in place of eps"),
    "frob-rho": (['homog', 'obstruction', 'compare172', 'truncation', 'direct'], "d_rho f = -f - f' (the factor eta dropped) in the rho = 1 evaluation of O"),
    "pair-vieta": (['series_pair', 'obstruction', 'compare172', 'truncation', 'direct'], "the small root taken as the product of the dominant root and R_xx/R_rho,rho"),
    "ser-a2": (['series_resid', 'series_pair', 'obstruction', 'compare172', 'truncation', 'direct'], "a_2,0 = -F_inf in place of -2 F_inf"),
    "b41-plus": (['series_resid', 'series_pair', 'obstruction', 'compare172'], "a_4,1 = F(F^2 + 8) in place of F(F^2 + 7): the coefficient changes as predicted"),
    "b41-kill": (['series_resid', 'series_pair', 'obstruction', 'compare172'], "a_4,1 = 5F^3 + 7F: the coefficient of rho^3 O+ at nu^4 vanishes, the order of the product rises"),
    "obs-sign": (['obstruction'], "expects +64F^3 and -64F as the leading coefficients"),
    "cmp-sign": (['compare172'], "the typed nu^6 coefficient of rho^3 O- of #172 with the opposite sign"),
    "trunc-coef": (['truncation'], "expects 16(B - 5F^3 - 6F) for the free a_4,1 run"),
    "dir-norm": (['direct'], "the direct path normalized by 2 u_rho in place of u_rho"),
}

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")

# ================================================================ own Ricci tensor
t, x, rho, phi = sp.symbols("t x rho phi", real=True)
COORD = [t, x, rho, phi]
JU, JUX, JUR, JUXX, JUXR, JURR = sp.symbols("u ux ur uxx uxr urr", real=True)
JETS = (JU, JUX, JUR, JUXX, JUXR, JURR)


@lru_cache(None)
def ricci_generic():
    """4 x 4 coordinate Ricci tensor R_bd = d_a G^a_bd - d_d G^a_ba + G^a_ae G^e_bd - G^a_de G^e_ba of the metric, with
    the derivatives of u(x, rho) replaced by the jet symbols JETS."""
    u = sp.Function("u")(x, rho)
    g = sp.Matrix([[-1 + u**2, u, 0, 0], [u, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, rho**2]])
    gi = g.inv().applyfunc(sp.simplify)
    n = 4
    Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, c], COORD[b]) + sp.diff(g[d, b], COORD[c]) - sp.diff(g[b, c], COORD[d]))
                             for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]
    sgn = 1 if MUT == "ric-gamma" else -1  # the mutation flips the sign of the last quadratic term

    def ric(b, d):
        e = sum(sp.diff(Gam[a][b][d], COORD[a]) for a in range(n)) - sum(sp.diff(Gam[a][b][a], COORD[d]) for a in range(n))
        e += sum(Gam[a][a][c] * Gam[c][b][d] for a in range(n) for c in range(n))
        e += sgn * sum(Gam[a][d][c] * Gam[c][b][a] for a in range(n) for c in range(n))
        return sp.simplify(e)
    R = sp.Matrix(n, n, lambda i, j: ric(i, j))
    second = {sp.Derivative(u, (x, 2)): JUXX, sp.Derivative(u, (rho, 2)): JURR, sp.Derivative(u, x, rho): JUXR,
              sp.Derivative(u, rho, x): JUXR}
    first = {sp.Derivative(u, x): JUX, sp.Derivative(u, rho): JUR}
    return R.applyfunc(lambda e: sp.simplify(e.subs(second).subs(first).subs(u, JU)))


def block3():
    """The (t, x, rho) block of the coordinate Ricci tensor, entries in the jets and rho."""
    return ricci_generic()[:3, :3]


# ================================================================ jets of u = F(x/rho) and the Frobenius coefficient
def jets_rho1(G, F1, F2, eta):
    """(u, u_x, u_rho, u_xx, u_x,rho, u_rho,rho) at rho = 1, x = eta, for u = F(x/rho): the chain rule."""
    urr_sign = -1 if MUT == "jets-urr" else 1
    return [G, F1, -eta * F1, F2, -(F1 + eta * F2), 2 * eta * F1 + urr_sign * eta * eta * F2]


def frob_rho1(kt, kx, kr, dk, eta):
    """O = k_t (d_x k_rho - d_rho k_x) + k_x d_rho k_t - k_rho d_x k_t for k_a = rho^-1 kappa_a(eta), at rho = 1:
    d_x f = f', d_rho f = -f - eta f'."""
    dx = dk
    if MUT == "frob-rho":
        def dr(f):  # mutation: the factor eta dropped
            return -f - dk(f)
    else:
        def dr(f):
            return -f - eta * dk(f)
    return kt * (dx(kr) - dr(kx)) + kx * dr(kt) - kr * dx(kt)


def frob_xy(k):
    """The same O for a static covector (k_t, k_x, k_rho)(x, rho), by differentiating in x and rho."""
    kt, kx, kr = k
    return kt * (sp.diff(kr, x) - sp.diff(kx, rho)) + kx * sp.diff(kt, rho) - kr * sp.diff(kt, x)


def pencil_sym(Rm, N):
    """The two normalized covectors of a rank-2 block Rm (3 x 3, entries in x, rho) with kappa_rho = N, by the quadratic
    R_xx + 2 R_x,rho s + R_rho,rho s^2 = 0 on the lines l = (0, 1, s), kappa = R l."""
    rxx, rxr, rrr = Rm[1, 1], Rm[1, 2], Rm[2, 2]
    sq = sp.sqrt(rxr**2 - rxx * rrr)
    out = []
    for sg in (1, -1):
        s = (-rxr + sg * sq) / rrr
        k = sp.Matrix([Rm[0, 1] + s * Rm[0, 2], Rm[1, 1] + s * Rm[1, 2], Rm[1, 2] + s * Rm[2, 2]])
        out.append(k * N / k[2])
    return out


# ================================================================ truncated series in nu = 1/eta, T = ln eta
KF, FV, CV, BV = field("F,C,B", QQ)  # coefficients: rational functions of F_inf, C = a_{4,0} and B = a_{4,1}
SF, SC, SB, ST = sp.symbols("F C B T")
INF = 10**6


def kf(c):
    c = sp.Rational(c)
    return KF(QQ(int(c.p), int(c.q)))


def kfe(e):
    """A sympy expression, or a string, in F, C, B as an element of Q(F, C, B)."""
    if isinstance(e, str):
        e = sp.sympify(e, locals={"F": SF, "C": SC, "B": SB})
    return KF.from_expr(sp.cancel(e))


def _psqrt_poly(p):
    cont, facs = p.factor_list()
    q = sp.Rational(int(cont.numerator), int(cont.denominator))
    a, b = sp.sqrt(q.p), sp.sqrt(q.q)
    if not (a.is_Integer and b.is_Integer):
        raise ValueError("not the square of a rational")
    out = p.ring.ground_new(QQ(int(a), int(b)))
    for f, m in facs:
        if m % 2:
            raise ValueError("not a perfect square")
        out = out * f ** (m // 2)
    return out


def psqrt(e):
    """Square root, positive branch, of an element of Q(F, C, B) that is a square; ValueError otherwise."""
    return KF.new(_psqrt_poly(e.numer), _psqrt_poly(e.denom))


class Ser:
    """sum c[(n, j)] nu^n T^j, known for the powers n < prec; c in Q(F, C, B). Products, inverses and square roots track
    prec from the valuations, so a coefficient is only used where it is known."""
    __slots__ = ("c", "prec")

    def __init__(self, c, prec=INF):
        self.prec = min(prec, INF)
        self.c = {k: v for k, v in c.items() if v and k[0] < self.prec}

    @staticmethod
    def of(a):
        if isinstance(a, Ser):
            return a
        if isinstance(a, (int, sp.Rational)):
            a = kf(a)
        return Ser({(0, 0): a}, INF)

    @property
    def val(self):
        return min((n for n, j in self.c), default=self.prec)

    def __neg__(self):
        return Ser({k: -v for k, v in self.c.items()}, self.prec)

    def __add__(self, o):
        o = Ser.of(o)
        c = dict(self.c)
        for k, v in o.c.items():
            c[k] = c[k] + v if k in c else v
        return Ser(c, min(self.prec, o.prec))

    __radd__ = __add__

    def __sub__(self, o):
        return self + (-Ser.of(o))

    def __rsub__(self, o):
        return Ser.of(o) - self

    def __mul__(self, o):
        o = Ser.of(o)
        prec = min(self.val + o.prec, o.val + self.prec)
        c = {}
        for (n1, j1), v1 in self.c.items():
            for (n2, j2), v2 in o.c.items():
                n = n1 + n2
                if n < prec:
                    k = (n, j1 + j2)
                    c[k] = c[k] + v1 * v2 if k in c else v1 * v2
        return Ser(c, prec)

    __rmul__ = __mul__

    def __pow__(self, m):
        out = Ser.of(1)
        for _ in range(m):
            out = out * self
        return out

    def _rows(self, v, m):
        rows = [dict() for _ in range(m)]
        for (n, j), cf in self.c.items():
            if 0 <= n - v < m:
                rows[n - v][j] = cf
        return rows

    @staticmethod
    def _tmul(p, q):
        out = {}
        for j1, a in p.items():
            for j2, b in q.items():
                out[j1 + j2] = out[j1 + j2] + a * b if (j1 + j2) in out else a * b
        return out

    def inv(self):
        v = self.val
        assert v < self.prec, "inverse of a series with no known term"
        r = self.prec - v
        rows = self._rows(v, r)
        assert set(rows[0]) == {0}, "leading coefficient depends on T"
        c0 = rows[0][0]
        b = [dict() for _ in range(r)]
        b[0] = {0: 1 / c0}
        for m in range(1, r):
            acc = {}
            for i in range(1, m + 1):
                for j, cf in self._tmul(rows[i], b[m - i]).items():
                    acc[j] = acc[j] + cf if j in acc else cf
            b[m] = {j: -cf / c0 for j, cf in acc.items() if cf}
        return Ser({(-v + m, j): cf for m in range(r) for j, cf in b[m].items()}, -v + r)

    def __truediv__(self, o):
        o = Ser.of(o)
        if len(o.c) == 1 and o.prec >= INF:  # an exact monomial
            ((n, j), cf), = o.c.items()
            assert j == 0
            return Ser({(k[0] - n, k[1]): v / cf for k, v in self.c.items()}, self.prec - n)
        return self * o.inv()

    def __rtruediv__(self, o):
        return Ser.of(o) / self

    def sqrt(self):
        v = self.val
        assert v < self.prec and v % 2 == 0, "sqrt needs an even leading power"
        r = self.prec - v
        rows = self._rows(v, r)
        assert set(rows[0]) == {0}, "leading coefficient depends on T"
        s0 = psqrt(rows[0][0])
        s = [dict() for _ in range(r)]
        s[0] = {0: s0}
        for m in range(1, r):
            acc = dict(rows[m])
            for i in range(1, m):
                for j, cf in self._tmul(s[i], s[m - i]).items():
                    acc[j] = acc[j] - cf if j in acc else -cf
            s[m] = {j: cf / (2 * s0) for j, cf in acc.items() if cf}
        return Ser({(v // 2 + m, j): cf for m in range(r) for j, cf in s[m].items()}, v // 2 + r)

    def deta(self):
        """d/d eta of nu^n T^j = -n nu^(n+1) T^j + j nu^(n+1) T^(j-1) (nu = 1/eta, T = ln eta)."""
        c = {}
        for (n, j), cf in self.c.items():
            if n:
                k = (n + 1, j)
                c[k] = c[k] - n * cf if k in c else -n * cf
            if j:
                k = (n + 1, j - 1)
                c[k] = c[k] + j * cf if k in c else j * cf
        return Ser(c, self.prec + 1)

    def coeff(self, n):
        """The coefficient of nu^n as a sympy polynomial in T (n must be known)."""
        assert n < self.prec, f"nu^{n} is not known (prec {self.prec})"
        return sum((cf.as_expr() * ST**j for (m, j), cf in self.c.items() if m == n), sp.Integer(0))

    def tdeg(self, n):
        return max((j for (m, j) in self.c if m == n), default=-1)

    def known_zero(self):
        """True if every coefficient below prec is zero."""
        return not self.c

    def __repr__(self):
        return f"Ser(val={self.val}, prec={self.prec})"


ETA = Ser({(-1, 0): kf(1)}, INF)  # eta = nu^-1

# ---------------------------------------------------------------- the series of #159, typed (conical_limit.md section 3
# and the printed output conical_limit_output.txt); C = a_{4,0}, F = F_inf
SERIES159 = {
    (2, 0): "-2*F",
    (4, 0): "C",
    (4, 1): "F*(F**2 + 7)",
    (6, 0): "-(107*F**6 - 134*F**4 + 48*F**3*C + 587*F**2 - 384*F*C + 144*C**2)/(216*F)",
    (6, 1): "-2*(F**2 + 7)*(F**3 - 8*F + 6*C)/9",
    (6, 2): "-2*F*(F**2 + 7)**2/3",
    (8, 0): "-(1647*F**9 - 5893*F**7 - 8424*F**6*C - 17651*F**5 + 21072*F**4*C - 4320*F**3*C**2 + 78089*F**3 "
            "- 104424*F**2*C + 41184*F*C**2 - 6912*C**3)/(13824*F**2)",
    (8, 1): "(F**2 + 7)*(351*F**6 - 878*F**4 + 360*F**3*C + 4351*F**2 - 3432*F*C + 864*C**2)/(576*F)",
    (8, 2): "(F**2 + 7)**2*(15*F**3 - 143*F + 72*C)/48",
    (8, 3): "F*(F**2 + 7)**3/2",
}


def series_input(K, b41=None):
    """F = F_inf + sum a_{n,j} nu^n T^j through nu^K as a Ser known below nu^(K+1). The mutations of a_{4,1} and a_{2,0}
    act here; b41 (an expression in F, C, B or a string) replaces a_{4,1} for the free-coefficient run."""
    c = {(0, 0): FV}
    for (n, j), s in SERIES159.items():
        if n <= K:
            c[(n, j)] = kfe(s)
    if MUT == "b41-plus":
        c[(4, 1)] = kfe("F*(F**2 + 8)")
    if MUT == "b41-kill":
        c[(4, 1)] = kfe("5*F**3 + 7*F")
    if MUT == "ser-a2":
        c[(2, 0)] = kfe("-F")
    if b41 is not None:
        c[(4, 1)] = kfe(b41)
    return Ser(c, K + 1)


@lru_cache(None)
def block_polys():
    """The six distinct coordinate entries of the (t, x, rho) block at rho = 1 as polynomials in the jets."""
    Rb = block3()
    keys = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    return {k: sp.Poly(sp.expand(Rb[k].subs(rho, 1)), *JETS, domain=QQ) for k in keys}


def eval_block(G):
    """The six entries R_ab at rho = 1, x = eta, as Ser, for u = F(eta) = G."""
    F1 = G.deta()
    F2 = F1.deta()
    jets = dict(zip(JETS, jets_rho1(G, F1, F2, ETA)))
    pw = {}

    def power(s, k):
        if (s, k) not in pw:
            pw[(s, k)] = jets[s] ** k
        return pw[(s, k)]
    out = {}
    for key, P in block_polys().items():
        acc = Ser.of(0)
        for mon, co in P.terms():
            term = Ser.of(kf(co))
            for s, k in zip(JETS, mon):
                if k:
                    term = term * power(s, k)
            acc = acc + term
        out[key] = acc
    return out, jets[JUR]


def det_ser(e):
    a, b, c, d, f, g = e[(0, 0)], e[(0, 1)], e[(0, 2)], e[(1, 1)], e[(1, 2)], e[(2, 2)]
    return a * (d * g - f * f) - b * (b * g - f * c) + c * (b * f - d * c)


def pair_ser(e, ur):
    """The two normalized covectors on Ser entries: roots of R_xx + 2 R_x,rho s + R_rho,rho s^2 = 0, the dominant root
    first from s = (-R_x,rho - sqrt(Delta))/R_rho,rho and the other from the product of the roots s1 s2 = R_xx/R_rho,rho.
    Returns (kappa_plus, kappa_minus, Delta, sqrtDelta); kappa_plus has the large x-component (k_x/k_rho ~ eta)."""
    rtx, rtr, rxx, rxr, rrr = e[(0, 1)], e[(0, 2)], e[(1, 1)], e[(1, 2)], e[(2, 2)]
    Delta = rxr * rxr - rxx * rrr
    sq = Delta.sqrt()
    s_big = (-rxr - sq) / rrr
    s_small = (rxx / rrr) / s_big
    if MUT == "pair-vieta":
        s_small = (rxx / rrr) * s_big  # mutation: the product of the roots taken as a quotient

    def kap(s):
        kr = rxr + s * rrr
        f = ur / kr
        return ((rtx + s * rtr) * f, (rxx + s * rxr) * f, ur)
    return kap(s_big), kap(s_small), Delta, sq


def obstruction_ser(K, b41=None):
    """Everything computed on the series through nu^K: entries, pair, O+, O-, product, determinant."""
    G = series_input(K, b41)
    e, ur = eval_block(G)
    kp, km, Delta, sq = pair_ser(e, ur)
    Op = frob_rho1(*kp, lambda f: f.deta(), ETA)
    Om = frob_rho1(*km, lambda f: f.deta(), ETA)
    return dict(G=G, e=e, ur=ur, kp=kp, km=km, Delta=Delta, sq=sq, Op=Op, Om=Om, prod=Op * Om, D=det_ser(e))


# ================================================================ checks
RESULTS = []
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


def num(e, dps=40):
    return sp.N(e, dps)


# ---------------------------------------------------------------- 1. own Ricci tensor
@check
def ricci():
    R4 = ricci_generic()
    a = all(R4[i, 3] == 0 for i in range(4)) and all(R4[3, i] == 0 for i in range(4))
    b = not R4.atoms(sp.Derivative) and not R4.atoms(sp.core.function.AppliedUndef)
    c = R4.is_symmetric()
    # frame block R(e_a, e_b), e_0 = d_t - u d_x, e_1 = d_x, e_2 = d_rho, against det_classify.md Setup (typed; static b = u)
    Lam = sp.Matrix([[1, 0, 0], [-JU, 1, 0], [0, 0, 1]])
    Rf = (Lam.T * block3() * Lam).applyfunc(sp.simplify)
    P = -(JU * JUXX + JUX**2)
    Q = -(JURR + JUR / rho) / 2
    Z = JUXR / 2
    Y = JU * JUXR / 2 + (-1 if MUT == "ric-typed-y" else 1) * JUX * JUR
    h = JUR**2 / 2
    typed = sp.Matrix([[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]])
    d = (Rf - typed).applyfunc(sp.simplify)
    f = d.is_zero_matrix
    return a and b and c and f, (f"R(phi, .) = 0: {a}; only second derivatives of u, no undefined function left: {b}; symmetric: {c}; "
                                 f"frame block = [[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]] of det_classify.md: {f}")


# ---------------------------------------------------------------- 2. the conical reduction
A0 = "p**2*(p**2 - q)*(p**2 + q)"
A1 = "G**2*p**2*q**2 + 4*G*p**4*q - 2*G*q**3 + 4*p**6 - 3*p**2*q**2"
A2 = "2*(G*(q - p) + p**2)*(G**2*q**2 + 2*G*p**3 + 2*G*p**2*q + 2*p**4 - q**2)"


@check
def conical():
    eta = sp.Symbol("eta", positive=True)
    # (a) the chain-rule jets against sympy differentiation of F(x/rho) at exact points
    ok_a = True
    for Fe in (eta**3 - 2 * eta + sp.Rational(1, 3), 1 / (1 + eta**2) + eta / 5):
        u = Fe.subs(eta, x / rho)
        jets_d = [u, u.diff(x), u.diff(rho), u.diff(x, 2), u.diff(x, rho), u.diff(rho, 2)]
        F1, F2 = Fe.diff(eta), Fe.diff(eta, 2)
        jets_c = jets_rho1(Fe, F1, F2, eta)
        for xv, rv in ((sp.Rational(1, 3), sp.Rational(5, 7)), (sp.Rational(7, 2), sp.Rational(3, 11))):
            scale = [1, 1 / rv, 1 / rv, 1 / rv**2, 1 / rv**2, 1 / rv**2]
            for jd, jc, sc in zip(jets_d, jets_c, scale):
                a = jd.subs({x: xv, rho: rv})
                b = (jc * sc).subs(eta, xv / rv)
                ok_a &= abs(sp.N(a - b, 30)) < sp.Float("1e-25")
    # (b) rho^2 R_3 at rho = 1: the printed entries, symbolic F, F', F'', eta
    G, F1s, F2s, es = sp.symbols("G F1 F2 es", positive=True)
    Lam = sp.Matrix([[1, 0, 0], [-JU, 1, 0], [0, 0, 1]])
    Rf = Lam.T * block3() * Lam
    jets = dict(zip(JETS, jets_rho1(G, F1s, F2s, es)))
    Rf1 = Rf.subs(rho, 1).subs(jets, simultaneous=True).applyfunc(sp.simplify)
    w = F1s + es * F2s
    P = -(F1s**2 + G * F2s)
    Q = -es * w / 2
    Z = -w / 2
    Y = -(es * F1s**2 + G * w / 2)
    h = es**2 * F1s**2 / 2
    typed = sp.Matrix([[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]])
    ok_b = (Rf1 - typed).applyfunc(sp.simplify).is_zero_matrix
    # (c) 8 det R_3 in (G, p, q, nu) = A0 + nu^2 A1 + nu^4 A2 (conical_limit.md section 1)
    p, q, nu = sp.symbols("p q nu")
    sub = {F1s: nu * p, F2s: nu**2 * (q - p), es: 1 / nu}
    N8 = sp.expand(sp.simplify(8 * Rf1.det().subs(sub, simultaneous=True)))
    a1 = A1.replace("4*p**6", "5*p**6") if MUT == "typed-a1" else A1
    loc = {"G": G, "p": p, "q": q}
    Nt = sp.expand(sp.sympify(A0, locals=loc) + nu**2 * sp.sympify(a1, locals=loc) + nu**4 * sp.sympify(A2, locals=loc))
    ok_c = sp.expand(N8 - Nt) == 0
    return ok_a and ok_b and ok_c, (f"jets of F(x/rho) by the chain rule = sympy differentiation at 4 exact points, 2 functions: {ok_a}; "
                                    f"rho^2 R_3 = the printed P, Q, Z, Y, h of conical_closure.md section 1: {ok_b}; "
                                    f"8 det R_3 = A0 + nu^2 A1 + nu^4 A2 of conical_limit.md: {ok_c}")


# ---------------------------------------------------------------- 3. planted pairs
def planted_cases():
    chi1 = 2 * x + rho**3 / 3
    chi2 = x * rho
    M = sp.Matrix
    m2 = sp.exp(chi2) * (M([1, -x, x]) if MUT == "plant-pass" else M([1, -x, 1]))
    nonint = M([-1, 1, rho]) if MUT == "plant-fail" else M([-1, 1, x])
    nonint_m = M([-1, 1, -rho]) if MUT == "plant-fail" else M([-1, 1, -x])
    return {  # name: (k, m, kind)
        "closed-1": (sp.exp(-chi1) * M([1, 1, 1]), sp.exp(chi1) * M([1, -1, rho]), "closed"),  # e^-chi d(t+x+rho), e^chi d(t-x+rho^2/2)
        "closed-2": (sp.exp(-chi2) * M([1, rho, x]), m2, "closed"),                            # e^-chi d(t+x rho), e^chi d(t+rho-x^2/2)
        "nonint-1": (nonint, nonint_m, "nonint"),                                              # d(x-t) +- x d rho
        "nonint-2": (sp.exp(x) * M([-1, 1, x * rho]), rho * M([-1, 1, -x * rho]), "nonint"),
    }


@check
def planted_pairs():
    """Closed pairs must give (0, 0); non-integrable ones must give the values of direct differentiation, which are nonzero,
    and for nonint-1 (k, m) = (d(x - t) + x d rho, d(x - t) - x d rho) the value by hand: k ^ dk = -dt ^ dx ^ d rho and
    m ^ dm = +dt ^ dx ^ d rho, so with k_rho = x, m_rho = -x normalized to N the pair is (-(N/x)^2, +(N/x)^2)."""
    N = 1 + x**2 + rho
    pts = ((sp.Rational(1, 3), sp.Rational(5, 7)), (sp.Rational(-2, 5), sp.Rational(3, 2)))
    ok_all, msgs = True, []
    for name, (k, m, kind) in planted_cases().items():
        R = (k * m.T + m * k.T) / 4
        kap = pencil_sym(R, N)
        for xv, rv in pts:
            sub = {x: xv, rho: rv}
            got = sorted(float(num(frob_xy(list(c)).subs(sub), 30)) for c in kap)
            exp = sorted(float(num(((N / c0[2])**2 * frob_xy(list(c0))).subs(sub), 30)) for c0 in (k, m))
            same = all(abs(a - b) < 1e-9 * (1 + abs(b)) for a, b in zip(got, exp))  # 30 digits, double comparison
            if kind == "closed":
                kind_ok = all(abs(a) < 1e-12 for a in got)
            else:
                kind_ok = all(abs(a) > 1e-3 for a in got)
                if name == "nonint-1":
                    hand = float(num((N / x)**2, 30).subs(sub))
                    kind_ok &= abs(got[0] + hand) < 1e-9 * hand and abs(got[1] - hand) < 1e-9 * hand
            # R = (kappa mu + mu kappa) / 4 times 2 R_rho,rho / N^2 at the point
            fac = (2 * R[2, 2] / N**2).subs(sub)
            rec = (fac * (kap[0] * kap[1].T + kap[1] * kap[0].T) / 4 - R).subs(sub)
            rec_ok = all(abs(sp.N(e, 30)) < 1e-20 for e in rec)
            ok_all &= same and kind_ok and rec_ok
            msgs.append(f"{name} ({kind}) at ({xv}, {rv}): (O+, O-) = ({got[0]:.6g}, {got[1]:.6g}), by direct derivatives of k, m "
                        f"({exp[0]:.6g}, {exp[1]:.6g}): {same}; {'zero' if kind == 'closed' else 'nonzero' + (', hand value' if name == 'nonint-1' else '')}: "
                        f"{kind_ok}; R rebuilt: {rec_ok}")
    return ok_all, "; ".join(msgs)


# ---------------------------------------------------------------- 4. planted Bessel family u = c x + g(rho)
c_s = sp.Symbol("c", real=True)
G_s = sp.Symbol("G", real=True)  # g'
# bessel_closure.md section 6 table, (c, g', rho): (O_k, O_m) at eps = +1 and eps = -1 (typed comparison targets)
R_ = sp.Rational
BESSEL_TABLE = [
    ((2, 1, R_(5, 7)), (R_(677, 15), R_(-167, 15)), (R_(-223, 15), R_(733, 15))),
    ((6, 17, R_(5, 7)), (R_(1595569, 95), R_(-196979, 95)), (R_(-245531, 95), R_(1644121, 95))),
    ((3, R_(7, 2), R_(2, 3)), (R_(38507, 88), R_(-8785, 88)), (R_(-12313, 88), R_(42035, 88))),
    ((-6, 7, R_(3, 11)), (-763, 3465), (3857, -1155)),
    ((-2, 1, R_(4, 39)), (0, 34), (60, -26)),
]


@lru_cache(None)
def bessel_pair(eps):
    """Through the same functions: the block of u = c x + g(rho) with g'' from the ODE g'' + g'/rho = eps (g'^2 + 2c^2),
    its pencil pair normalized by kappa_rho = g', and O+-, as expressions in G = g', c, rho. Also det and Delta."""
    g = sp.Function("g")(rho)
    g1, g2, g3 = g.diff(rho), g.diff(rho, 2), g.diff(rho, 3)
    u = c_s * x + g
    jets = {JU: u, JUX: c_s, JUR: g1, JUXX: 0, JUXR: 0, JURR: g2}
    e_ode = -eps if MUT == "bes-ode" else eps

    def ode(e):
        g2e = e_ode * (g1**2 + 2 * c_s**2) - g1 / rho
        g3e = sp.diff(g2e, rho).subs(g2, g2e)
        return e.subs(g3, g3e).subs(g2, g2e)
    Rb = block3().subs(jets, simultaneous=True).applyfunc(lambda e: sp.simplify(ode(e)))
    det = sp.simplify(Rb.det())
    Delta = sp.factor(sp.simplify(Rb[1, 2]**2 - Rb[1, 1] * Rb[2, 2]))
    W = sp.sqrt(g1**2 + 2 * c_s**2)
    out = []
    for sg in (1, -1):
        s = (-Rb[1, 2] + sg * g1 * W / 2) / Rb[2, 2]  # sqrt(Delta) = g' W / 2, see Delta
        k = sp.Matrix([Rb[0, 1] + s * Rb[0, 2], Rb[1, 1] + s * Rb[1, 2], Rb[1, 2] + s * Rb[2, 2]])
        kap = (k * g1 / k[2]).applyfunc(sp.simplify)
        O = sp.simplify(ode(frob_xy(list(kap))))
        out.append(O.subs(g1, G_s))
    return det, Delta.subs(g1, G_s), out


@check
def planted_bessel():
    ok_all, msgs = True, []
    for eps in (1, -1):
        det, Delta, (O1, O2) = bessel_pair(eps)
        Wv = sp.sqrt(G_s**2 + 2 * c_s**2)
        ok_det = det == 0
        ok_D = sp.simplify(Delta - G_s**2 * (G_s**2 + 2 * c_s**2) / 4) == 0
        coef = 2 if MUT == "bes-sum" else 4
        ok_sum = sp.simplify(O1 + O2 - 2 * G_s * (G_s**2 + coef * c_s**2)) == 0
        Ok = G_s * (G_s**2 + 4 * c_s**2 + 5 * c_s * eps * Wv - 2 * c_s * G_s / (rho * Wv))
        Om = G_s * (G_s**2 + 4 * c_s**2 - 5 * c_s * eps * Wv + 2 * c_s * G_s / (rho * Wv))
        ok_cf = ((sp.simplify(O1 - Ok) == 0 and sp.simplify(O2 - Om) == 0)
                 or (sp.simplify(O1 - Om) == 0 and sp.simplify(O2 - Ok) == 0))
        ok_pts, bad = True, []
        for (cv, gv, rv), tab_p, tab_m in BESSEL_TABLE:
            want = sorted(tab_p if eps == 1 else tab_m)
            got = sorted(sp.nsimplify(sp.simplify(O.subs({c_s: cv, G_s: gv, rho: rv}))) for O in (O1, O2))
            if got != want:
                ok_pts = False
                bad.append(((cv, gv, rv), got, want))
        ok_all &= ok_det and ok_D and ok_sum and ok_cf and ok_pts
        msgs.append(f"eps = {eps:+d}: det R_3 = 0 on the ODE: {ok_det}; Delta = g'^2 (g'^2 + 2c^2)/4: {ok_D}; "
                    f"O+ + O- = 2 g'(g'^2 + {coef}c^2): {ok_sum}; {{O+, O-}} = {{O_k, O_m}} of #162 in closed form: {ok_cf}; "
                    f"5 exact jets against the table of #162: {ok_pts}{'' if ok_pts else ' ' + str(bad)}")
    return ok_all, "; ".join(msgs)


# ---------------------------------------------------------------- 5. homogeneity: rho = 1 against full differentiation
@check
def homog():
    eta = sp.Symbol("eta", positive=True)
    ok_all, msgs = True, []
    for Fe, pts in ((eta**3 - 2 * eta + sp.Rational(1, 3), ((sp.Rational(7, 3), sp.Rational(5, 11)), (sp.Rational(9, 5), sp.Rational(3, 5)))),
                    (1 / (1 + eta**2) + eta / 5, ((sp.Rational(1, 3), sp.Rational(5, 7)), (sp.Rational(7, 2), sp.Rational(3, 11))))):
        u = Fe.subs(eta, x / rho)
        jets = dict(zip(JETS, [u, u.diff(x), u.diff(rho), u.diff(x, 2), u.diff(x, rho), u.diff(rho, 2)]))
        kxy = pencil_sym(block3().subs(jets, simultaneous=True), jets[JUR])
        F1, F2 = Fe.diff(eta), Fe.diff(eta, 2)
        j1 = dict(zip(JETS, jets_rho1(Fe, F1, F2, eta)))
        k1 = pencil_sym(block3().subs(rho, 1).subs(j1, simultaneous=True), j1[JUR])
        for xv, rv in pts:
            ev = xv / rv
            for sg in (0, 1):
                a = (rv**3 * frob_xy(list(kxy[sg]))).subs({x: xv, rho: rv})
                b = frob_rho1(*k1[sg], lambda f: sp.diff(f, eta), eta).subs(eta, ev)
                a, b = sp.N(a, 40), sp.N(b, 40)
                good = abs(a - b) < 1e-30 * (1 + abs(b))
                ok_all &= good
                msgs.append(f"({xv}, {rv}) root {sg}: rho^3 O = {float(sp.re(a)):.8g}, rho = 1 formula {float(sp.re(b)):.8g}: {good}")
    return ok_all, "; ".join(msgs)


# ---------------------------------------------------------------- 6. the series: residual of det R_3
def n_typed(G):
    """N = A0 + nu^2 A1 + nu^4 A2 of conical_limit.md section 1 on a Ser G (p = theta G, q = theta p), a second route to det R_3."""
    Fp = G.deta()
    p = ETA * Fp
    q = ETA * p.deta()
    nu2 = Ser({(2, 0): kf(1)}, INF)
    g, pp, qq = G, p, q
    a0 = pp**2 * (pp**2 - qq) * (pp**2 + qq)
    a1 = g**2 * pp**2 * qq**2 + 4 * g * pp**4 * qq - 2 * g * qq**3 + 4 * pp**6 - 3 * pp**2 * qq**2
    a2 = 2 * (g * (qq - pp) + pp**2) * (g**2 * qq**2 + 2 * g * pp**3 + 2 * g * pp**2 * qq + 2 * pp**4 - qq**2)
    return a0 + nu2 * a1 + nu2 * nu2 * a2


@check
def series_resid():
    r = obstruction_ser(8)
    D = r["D"]
    N = n_typed(r["G"])
    ok1 = D.known_zero() and D.prec >= 15
    ok2 = N.known_zero() and N.prec >= 15
    # the check can fail: a coefficient of the series moved by hand must show at the order where it enters
    sens = []
    ok3 = True
    for key, order in (((2, 0), 8), ((4, 1), 10), ((4, 0), 12), ((6, 0), 12), ((8, 3), 14)):  # a_4,0 = C is free; a_6,0 ties to it
        G = series_input(8)
        G = Ser({**G.c, key: G.c[key] + kf(1)}, G.prec)
        e, _ = eval_block(G)
        D2 = det_ser(e)
        got = D2.val
        sens.append(f"a_{{{key[0]},{key[1]}}} + 1 gives det R_3 = O(nu^{got})")
        ok3 &= got == order
    return ok1 and ok2 and ok3, (f"det R_3 of the typed series through nu^8 (own Ricci tensor) has no nonzero coefficient below nu^{D.prec}: "
                                 f"{ok1}; N of conical_limit.md on the same series: {ok2}; sensitivity: " + "; ".join(sens) + f": {ok3}")


# ---------------------------------------------------------------- 7. the pair on the series
@check
def series_pair():
    r = obstruction_ser(8)
    e, kp, km, Delta, sq = r["e"], r["kp"], r["km"], r["Delta"], r["sq"]
    ok_D = Delta.val == 6 and Delta.coeff(6) == 16 * SF**4 and sq.val == 3 and sq.coeff(3) == 4 * SF**2
    lead = [(kp[1] / kp[2]).val, (km[1] / km[2]).val]
    ok_lab = lead == [-1, 1]
    names = {(0, 0): "tt", (0, 1): "tx", (0, 2): "t rho", (1, 1): "xx", (1, 2): "x rho", (2, 2): "rho rho"}
    ok_rec, precs = True, []
    for (a, b), nm in names.items():
        rec = (kp[a] * km[b] + km[a] * kp[b]) * R_(1, 4)
        diff = e[(a, b)] - rec
        good = diff.known_zero()
        precs.append(f"{nm} {diff.prec}")
        ok_rec &= good and diff.prec >= 9
    return ok_D and ok_lab and ok_rec, (
        f"Delta = R_x,rho^2 - R_xx R_rho,rho = 16F^4 nu^6 + ... with sqrt = 4F^2 nu^3 + ... (a square, so the null lines are real and "
        f"distinct and the kernel is transversal to t = 0 for every real F != 0): {ok_D}; k_x/k_rho ~ nu^{lead[0]} for k+ and "
        f"nu^{lead[1]} for k-: {ok_lab}; R_ab - (k+_a k-_b + k-_a k+_b)/4 has no known nonzero coefficient, entries and known orders "
        f"({', '.join(precs)}): {ok_rec}")


# ---------------------------------------------------------------- 8. the obstruction
@check
def obstruction():
    r = obstruction_ser(8)
    Op, Om, P = r["Op"], r["Om"], r["prod"]
    sp_, sm_ = (-1, -1) if MUT == "obs-sign" else (1, 1)
    c_p, c_m = Op.coeff(4), Om.coeff(4)
    ok_lead = sp.expand(c_p - sp_ * (-64) * SF**3) == 0 and sp.expand(c_m - sm_ * 64 * SF) == 0 and Op.val == 4 and Om.val == 4
    ok_prod = P.val == 8 and sp.expand(P.coeff(8) + 4096 * SF**4) == 0
    ok_noC = not P.coeff(8).has(SC) and not c_p.has(SC) and not c_m.has(SC) and not P.coeff(8).has(ST)
    c9, c10, c11 = P.coeff(9), P.coeff(10), P.coeff(11)
    ok_order = c9 == 0 and c11 == 0 and P.tdeg(10) == 1 and c10.has(SC) and P.prec >= 12
    sm, df = sp.factor(c_p + c_m), sp.factor(c_p - c_m)
    zs = sp.Poly(sp.numer(sp.together(sm)), SF).real_roots()
    zd = sp.Poly(sp.numer(sp.together(df)), SF).real_roots()
    ok_zero = sorted(zs) == [-1, 0, 1] and zd == [0]
    return ok_lead and ok_prod and ok_noC and ok_order and ok_zero, (
        f"rho^3 O+ = ({sp.factor(c_p)}) nu^4 + ..., rho^3 O- = ({sp.factor(c_m)}) nu^4 + ..., no C in either: {ok_lead and ok_noC}; "
        f"rho^6 O+ O- = ({sp.factor(P.coeff(8))}) nu^8 + (nu^9: {c9}) + ..., first order 8, known through nu^{P.prec - 1}, no C and no ln eta at nu^8: "
        f"{ok_prod}; nu^10 coefficient {sp.factor(c10)}: T-degree {P.tdeg(10)} with C first at nu^10, nu^11 coefficient {c11}: {ok_order}; "
        f"O+ + O- = {sm} with real zeros {zs}, O+ - O- = {df} with real zeros {zd}: {ok_zero}")


# ---------------------------------------------------------------- 9. the table of #172
T172 = {
    4: ("-64*F**3", "64*F"),
    6: ("8*F**2*(28*C - 11*F**3 - 85*F) + 224*F**3*(F**2 + 7)*T", "-24*(4*C + 3*F**3 - 3*F) - 96*F*(F**2 + 7)*T"),
    8: ("-8*F*(56*C**2 - 30*C*F**3 - 298*C*F + 29*F**6 + 76*F**4 + 283*F**2) - 16*F**2*(F**2 + 7)*(56*C - 15*F**3 - 149*F)*T"
        " - 448*F**3*(F**2 + 7)**2*T**2",
        "4*(32*C**2 + 12*C*F**3 - 92*C*F + 17*F**6 + 106*F**4 - 51*F**2)/F + 16*(F**2 + 7)*(16*C + 3*F**3 - 23*F)*T"
        " + 128*F*(F**2 + 7)**2*T**2"),
}


@check
def compare172():
    r = obstruction_ser(8)
    loc = {"F": SF, "C": SC, "T": ST}
    ok_all, msgs = True, []
    for n, (tp, tm) in T172.items():
        tp, tm = sp.sympify(tp, locals=loc), sp.sympify(tm, locals=loc)
        if MUT == "cmp-sign" and n == 6:
            tm = -tm
        good_p = sp.simplify(r["Op"].coeff(n) - tp) == 0
        good_m = sp.simplify(r["Om"].coeff(n) - tm) == 0
        ok_all &= good_p and good_m
        msgs.append(f"nu^{n}: O+ {good_p}, O- {good_m}")
    return ok_all, ("rho^3 O+ and rho^3 O- of this script against the table of conical_closure.md section 3 (typed), known through nu^8 "
                    "for O+: " + "; ".join(msgs))


# ---------------------------------------------------------------- 10. truncation and the free coefficient
@check
def truncation():
    ref = obstruction_ser(8)
    ok_all, msgs = True, []
    for K in (4, 6):
        r = obstruction_ser(K)
        good = True
        for name in ("Op", "Om"):
            lim = min(r[name].prec, ref[name].prec)
            for n in range(4, lim):
                good &= sp.expand(r[name].coeff(n) - ref[name].coeff(n)) == 0
        msgs.append(f"K = {K}: O+ known through nu^{r['Op'].prec - 1}, O- through nu^{r['Om'].prec - 1}, product through "
                    f"nu^{r['prod'].prec - 1}, equal to K = 8 wherever both are known: {good}")
        ok_all &= good and r["Op"].prec >= 5 and r["Om"].prec >= 5
    # a_{4,1} free: O- = 64F nu^4 (no B, no C), O+ = 16 (B - 5F^3 - 7F) nu^4 (no C)
    rb = obstruction_ser(4, b41="B")
    six = 6 if MUT == "trunc-coef" else 7
    want_p = 16 * (SB - 5 * SF**3 - six * SF)
    ok_b = sp.expand(rb["Op"].coeff(4) - want_p) == 0 and sp.expand(rb["Om"].coeff(4) - 64 * SF) == 0
    ok_b &= rb["prod"].prec >= 9 and sp.expand(rb["prod"].coeff(8) - 64 * SF * want_p) == 0
    msgs.append(f"a_4,1 = B free, K = 4: rho^3 O- = ({sp.factor(rb['Om'].coeff(4))}) nu^4, rho^3 O+ = ({sp.factor(rb['Op'].coeff(4))}) nu^4, "
                f"product ({sp.factor(rb['prod'].coeff(8))}) nu^8: {ok_b}")
    return ok_all and ok_b, "; ".join(msgs)


# ---------------------------------------------------------------- 11. direct: sympy differentiation of an explicit function
ETA_S = sp.Symbol("eta", positive=True)


def explicit_F(K, Fv, Cv, Bv=None, b41=None):
    """The series input through nu^K as an explicit function of eta, with F = Fv, C = Cv (and B = Bv), T = ln eta."""
    G = series_input(K, b41)
    sub = {SF: Fv, SC: Cv}
    if Bv is not None:
        sub[SB] = Bv
    return sum((cf.as_expr().subs(sub) * sp.log(ETA_S) ** j * ETA_S ** (-n) for (n, j), cf in G.c.items()), sp.Integer(0))


def direct_functions(Fe):
    """Callables (x, rho) -> (O+, O-, det R_3) at mp precision, from full coordinate differentiation of u = Fe(x/rho)."""
    u = Fe.subs(ETA_S, x / rho)
    jets = dict(zip(JETS, [u, u.diff(x), u.diff(rho), u.diff(x, 2), u.diff(x, rho), u.diff(rho, 2)]))
    Rb = block3().subs(jets, simultaneous=True)
    N = (2 if MUT == "dir-norm" else 1) * jets[JUR]
    kap = pencil_sym(Rb, N)  # sg = +1 is the small root (k-), sg = -1 the dominant one (k+)
    f_plus = sp.lambdify((x, rho), frob_xy(list(kap[1])), "mpmath")
    f_minus = sp.lambdify((x, rho), frob_xy(list(kap[0])), "mpmath")
    f_det = sp.lambdify((x, rho), Rb.det(), "mpmath")
    return f_plus, f_minus, f_det


def ser_value(S, Fv, Cv, nu, Bv=None):
    """Sum of the known terms of a Ser at F = Fv, C = Cv, nu, T = ln(1/nu)."""
    sub = {SF: Fv, SC: Cv}
    if Bv is not None:
        sub[SB] = Bv
    T = -mp.log(nu)
    tot = mp.mpf(0)
    for (n, j), cf in S.c.items():
        tot += mp.mpf(sp.Rational(cf.as_expr().subs(sub)).p) / mp.mpf(sp.Rational(cf.as_expr().subs(sub)).q) * nu**n * T**j
    return tot


@check
def direct():
    mp.mp.dps = 100
    Fv, Cv = R_(3, 2), R_(-5, 7)
    nu1, nu2 = mp.mpf(10) ** -2, mp.mpf(10) ** -5
    msgs, ok_all = [], True
    # (a) the series known terms against the exact function at two values of nu: the remainder must fall like nu^prec
    for K in (6,):
        r = obstruction_ser(K)
        fp, fm, _ = direct_functions(explicit_F(K, Fv, Cv))
        for name, S, f in (("O+", r["Op"], fp), ("O-", r["Om"], fm)):
            rem = []
            for nu in (nu1, nu2):
                rem.append(abs(f(1 / nu, mp.mpf(1)) - ser_value(S, Fv, Cv, nu)))
            ratio = rem[1] / rem[0]
            bound = mp.mpf(10) ** (-3 * (S.prec - 1)) / 10
            good = ratio < bound
            ok_all &= good
            msgs.append(f"K = {K} {name}: known through nu^{S.prec - 1}, remainder {mp.nstr(rem[0], 3)} at nu = 1e-2 and {mp.nstr(rem[1], 3)} at 1e-5, "
                        f"ratio {mp.nstr(ratio, 3)} < {mp.nstr(bound, 3)}: {good}")
    # (b) leading coefficients with a_4,1 = B free (K = 4 function), at nu = 1e-12
    Fm, Cm = mp.mpf(3) / 2, mp.mpf(-5) / 7
    nu = mp.mpf(10) ** -12
    for Bn, tag in ((Fm * (Fm**2 + 7), "B = F(F^2 + 7)"), (Fm * (Fm**2 + 8), "B = F(F^2 + 8)"), (5 * Fm**3 + 7 * Fm, "B = 5F^3 + 7F")):
        Fe = explicit_F(4, Fv, Cv, b41=sp.nsimplify(Bn))
        fp, fm, fd = direct_functions(Fe)
        xv = 1 / nu
        cp, cm = fp(xv, mp.mpf(1)) / nu**4, fm(xv, mp.mpf(1)) / nu**4
        cd = fd(xv, mp.mpf(1)) / nu**10
        wp = 16 * (Bn - 5 * Fm**3 - 7 * Fm)
        wd = 64 * Fm**3 * (Bn - Fm * (Fm**2 + 7))
        good = abs(cp - wp) < 1e-9 * (1 + abs(wp)) and abs(cm - 64 * Fm) < 1e-9 * 64 * Fm and abs(cd - wd) < 1e-9 * (1 + abs(wd))
        order = ""
        if Bn == 5 * Fm**3 + 7 * Fm:  # the order of O+ rises: O+/nu^4 falls like nu^2 (times powers of ln)
            hi, lo = mp.mpf(10) ** -3, mp.mpf(10) ** -6
            r_hi, r_lo = abs(fp(1 / hi, mp.mpf(1)) / hi**4), abs(fp(1 / lo, mp.mpf(1)) / lo**4)
            order_ok = r_lo / r_hi < 1e-3
            good &= order_ok
            order = f"; |O+/nu^4| falls from {mp.nstr(r_hi, 3)} at nu = 1e-3 to {mp.nstr(r_lo, 3)} at 1e-6 (ratio < 1e-3): {order_ok}"
        ok_all &= good
        msgs.append(f"{tag}: rho^3 O+/nu^4 = {mp.nstr(cp, 10)} (16(B - 5F^3 - 7F) = {mp.nstr(wp, 10)}), rho^3 O-/nu^4 = {mp.nstr(cm, 10)} "
                    f"(64F = {mp.nstr(64 * Fm, 10)}), det R_3/nu^10 = {mp.nstr(cd, 10)} (64F^3 (B - F(F^2 + 7)) = {mp.nstr(wd, 10)}){order}: {good}")
    return ok_all, "; ".join(msgs)


# ---------------------------------------------------------------- 12. the declared effect of the a_{4,1} mutations
if MUT in ("b41-plus", "b41-kill"):
    @check
    def b41_effect():
        """The effects predicted in the README before the mutated run: from #172's printed leading coefficients through the
        free-B run and from the direct path (check `direct`), and from the resonance coefficient of conical_limit.md section 3."""
        r = obstruction_ser(8)
        Op, P, D = r["Op"], r["prod"], r["D"]
        if MUT == "b41-plus":
            wp = 16 * SF * (1 - 4 * SF**2)
            wprod = 1024 * SF**2 * (1 - 4 * SF**2)
            wD = 64 * SF**4
            ok = (sp.expand(Op.coeff(4) - wp) == 0 and P.val == 8 and sp.expand(P.coeff(8) - wprod) == 0
                  and D.val == 10 and sp.expand(D.coeff(10) - wD) == 0)
        else:
            wD = 256 * SF**6
            ok = (Op.coeff(4) == 0 and P.val >= 10 and P.coeff(8) == 0 and D.val == 10 and sp.expand(D.coeff(10) - wD) == 0)
        return ok, (f"rho^3 O+ nu^4 coefficient {sp.factor(Op.coeff(4))}; product first order nu^{P.val} with coefficient "
                    f"{sp.factor(P.coeff(P.val))}; det R_3 first order nu^{D.val}, coefficient {sp.factor(D.coeff(D.val))} "
                    f"(predicted det R_3 coefficient {sp.factor(wD)})")


# ================================================================ runner
def run_checks(only):
    failed = []
    t_all = time.time()
    for fn in CHECKS:
        name = fn.__name__
        if only is not None and name not in only:
            continue
        t0 = time.time()
        try:
            ok, text = fn()
        except Exception as ex:  # a crash is a failure of the check
            ok, text = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}\n  ({time.time() - t0:.0f} s)", flush=True)
        RESULTS.append((name, ok))
        if not ok:
            failed.append(name)
    return failed, time.time() - t_all


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    only = ONLY.split(",") if ONLY else None
    failed, secs = run_checks(only)
    n = len([1 for fn in CHECKS if only is None or fn.__name__ in only])
    print(f"\nchecks: {n - len(failed)} passed, {len(failed)} failed {failed}. {secs:.0f} s")
    print("FAILED: " + ",".join(failed))
    if MUT is not None:
        declared = MUTATIONS[MUT][0]
        fired = sorted(failed)
        print(f"control {MUT}: declared {declared}, failed {fired}")
        return 1 if failed else 0
    rc = 1 if failed else 0
    if "no-controls" not in OPTS and only is None:
        print("\n== Controls: each mutation must make exactly its declared checks fail ==")
        bad = 0
        logdir = OPTS.get("logdir")
        for name, (want, what) in MUTATIONS.items():
            t0 = time.time()
            p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}"], capture_output=True, text=True)
            if logdir:
                with open(os.path.join(logdir, f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
            got = []
            for line in p.stdout.splitlines():
                if line.startswith("FAILED: "):
                    got = [a for a in line[8:].split(",") if a]
            state = "FIRED" if want is not None and sorted(got) == sorted(want) else "SILENT" if not got else "EXTRA"
            if state != "FIRED":
                bad += 1
            print(f"[{state}] --mutate={name} ({what}): exit {p.returncode}, failed {got}, declared {want} ({time.time() - t0:.0f} s)", flush=True)
        print(f"controls: {len(MUTATIONS) - bad} of {len(MUTATIONS)} fired as declared")
        rc = rc or (1 if bad else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
