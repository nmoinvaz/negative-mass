"""Stage B of issue #379 (order8_reduce_ibp.py of #316 at k = 9): the integrand of G9 after the chain (closed forms of Y_0 .. Y_3, L_0 .. L_3), as a Laurent polynomial in u over the ring of
generators and parameters, and the finite-part integrations by parts that remove u and 1/u.

An expression is a dict {generator exponents: coefficient} with the exponents in the order GN = lt, u, ui, th, C, D3, K2, K3, N2, D4, N3, NL, MX (u * ui = 1 is
kept normalized: at most one of the two exponents is nonzero) and the coefficient an element of the parameter ring PR of order8_reduce_fp.py
(q = ln 2, pi_, z3, z5, z7, Jn2, Jn3, Jnl, Jmx, w0 .. w8)."""
import os
import sys
import time
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9_chain as ch8  # noqa: E402
import omega7_g9_fp as fpm  # noqa: E402

PR, PG = fpm.PR, fpm.PG
GN = fpm.GN
NG = len(GN)
IDX = {g: i for i, g in enumerate(GN)}
ZERO_E = (0,) * NG


def mono(**kw):
    e = [0] * NG
    for k, v in kw.items():
        e[IDX[k]] = v
    return tuple(e)


def unorm(e):
    """u * ui = 1"""
    iu, iui = IDX["u"], IDX["ui"]
    if e[iu] and e[iui]:
        d = min(e[iu], e[iui])
        e = list(e)
        e[iu] -= d
        e[iui] -= d
        e = tuple(e)
    return e


class X:
    """a polynomial in the generators with coefficients in PR"""

    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = d or {}

    @staticmethod
    def const(c):
        return X({ZERO_E: c if hasattr(c, "ring") else PR(c)}) if c != 0 else X()

    @staticmethod
    def gen(name, power=1, c=1):
        return X({mono(**{name: power}): PR(c)})

    def copy(self):
        return X(dict(self.d))

    def add(self, o, s=1):
        d = dict(self.d)
        for k, v in o.d.items():
            nv = d.get(k, PR.zero) + (v if s == 1 else v * s)
            if nv == 0:
                d.pop(k, None)
            else:
                d[k] = nv
        return X(d)

    def __add__(self, o):
        return self.add(o)

    def __sub__(self, o):
        return self.add(o, -1)

    def __neg__(self):
        return X({k: -v for k, v in self.d.items()})

    def scale(self, c):
        return X({k: v * c for k, v in self.d.items() if (v * c) != 0})

    def __mul__(self, o):
        if not isinstance(o, X):
            return self.scale(o)
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                k = unorm(tuple(a + b for a, b in zip(k1, k2)))
                nv = d.get(k, PR.zero) + v1 * v2
                if nv == 0:
                    d.pop(k, None)
                else:
                    d[k] = nv
        return X(d)

    def __pow__(self, n):
        r = X.const(1)
        for _ in range(n):
            r = r * self
        return r

    def __bool__(self):
        return bool(self.d)

    def __len__(self):
        return len(self.d)

    def as_sympy(self):
        out = 0
        syms = [sp.Symbol(g) for g in GN]
        for k, v in self.d.items():
            out += v.as_expr() * sp.Mul(*[s**e for s, e in zip(syms, k)])
        return out

    def subs_param(self, name, value):
        """replace the parameter `name` (a PR generator index) by the PR element `value`"""
        i = fpm.PNAMES.index(name)
        out = X()
        cache = {}
        for k, v in self.d.items():
            nv = v.compose(PG[i], value) if v.degree(PG[i]) > 0 else v
            out = out.add(X({k: nv}))
        return out


def from_sympy(expr, symmap=None):
    """a sympy expression, polynomial in the generators (names lt, u, ui, th, C, D3, K2, K3, N2, D4, N3, NL, MX) and the parameters"""
    syms = [sp.Symbol(g) for g in GN]
    pn = [sp.Symbol(n) for n in fpm.PNAMES]
    expr = sp.expand(expr)
    if expr == 0:
        return X()
    P = sp.Poly(expr, *syms, *pn)
    out = {}
    for ex, cf in P.terms():
        ge = unorm(tuple(ex[:NG]))
        pe = ex[NG:]
        m = PR.one
        for g, e in zip(PG, pe):
            if e:
                m = m * g**e
        c = m * PR(sp.Rational(cf.p, cf.q))
        nv = out.get(ge, PR.zero) + c
        if nv == 0:
            out.pop(ge, None)
        else:
            out[ge] = nv
    return X(out)


# --- derivative -------------------------------------------------------------------------------------------------------------
_DER = {}


def _der_table():
    if _DER:
        return _DER
    one = lambda **kw: mono(**kw)  # noqa: E731
    T = {
        "lt": {one(u=1): -1},
        "u": {ZERO_E: 1, one(u=2): 1},
        "ui": {ZERO_E: -1, one(ui=2): -1},
        "th": {ZERO_E: 1},
        "C": {one(lt=1): 2},
        "D3": {one(C=1): 2},
        "K2": {one(lt=2): 1},
        "K3": {one(lt=3): 1},
        "N2": {one(K2=1): 1},
        "D4": {one(D3=1): 2},
        "N3": {one(K3=1): 1},
        "NL": {one(lt=1, K2=1): 1},
        "MX": {one(C=2): 2, one(lt=4): -1},
    }
    _DER.update({GN.index(k): v for k, v in T.items()})
    return _DER


_DM = {}


def dmono(ge):
    """d/dtheta of the monomial: {exponents: integer}"""
    if ge in _DM:
        return _DM[ge]
    tab = _der_table()
    out = {}
    for i, e in enumerate(ge):
        if e == 0:
            continue
        base = list(ge)
        base[i] -= 1
        for k, c in tab[i].items():
            k2 = unorm(tuple(a + b for a, b in zip(base, k)))
            out[k2] = out.get(k2, 0) + e * c
    out = {k: v for k, v in out.items() if v != 0}
    _DM[ge] = out
    return out


def deriv(x):
    d = {}
    for ge, c in x.d.items():
        for k, v in dmono(ge).items():
            nv = d.get(k, PR.zero) + c * v
            if nv == 0:
                d.pop(k, None)
            else:
                d[k] = nv
    return X(d)


# --- Laurent division by (1 + u^2) --------------------------------------------------------------------------------------------
def div_1pu2(x):
    """exact division of a Laurent polynomial in u by 1 + u^2 (ring elements as coefficients); raises ValueError when not exact"""
    iu, iui = IDX["u"], IDX["ui"]
    groups = {}
    for ge, c in x.d.items():
        rest = list(ge)
        e = rest[iu] - rest[iui]
        rest[iu] = rest[iui] = 0
        groups.setdefault(tuple(rest), {})[e] = c
    out = X()
    for rest, poly in groups.items():
        lo, hi = min(poly), max(poly)
        poly = dict(poly)
        q = {}
        for e in range(hi, lo + 1 - 1, -1):
            c = poly.get(e, PR.zero)
            if c == 0:
                continue
            q[e - 2] = c
            poly[e] = PR.zero
            poly[e - 2] = poly.get(e - 2, PR.zero) - c
        if any(v != 0 for v in poly.values()):
            raise ValueError("not divisible by 1 + u^2")
        for e, c in q.items():
            if c == 0:
                continue
            ge = list(rest)
            if e >= 0:
                ge[iu] = e
            else:
                ge[iui] = -e
            out = out.add(X({tuple(ge): c}))
    return out


# --- the closed forms of Y_0 .. Y_3, L_0 .. L_3 (#26, #208, #220: at Omega_0 = -4 ln 2 and the roots of Omega_1, Omega_2) -------------------------------------
MUTATE = None
S_ = sp.Symbol("S_")
_L, _U, _TH, _C, _D3, _K2, _Q = (sp.Symbol(n) for n in ("lt", "u", "th", "C", "D3", "K2", "q"))
_W = sp.symbols("w0:9")


def closed_forms_sympy():
    """Y_0 .. Y_3, L_0 .. L_3 in lt, u, th, C, D3, K2, q, w0 .. w2 and S_ = sin^2 th (L_3 is polynomial in S_)"""
    import order8 as o8
    ell = _L - _Q
    Lc2 = _K2 - _Q * _C + _Q**2 * _TH
    w = _W
    Y = [sp.Integer(1), 2 * ell, 4 * w[0] * ell - 6 * ell**2,
         4 * w[1] * ell - 4 * ell**3 + 32 * ell**2 - 16 * w[0] * ell + 32 * _U * _C - (15 if MUTATE == "cf_Y3" else 16) * _D3]
    L = [sp.Integer(-1), -2 * w[0] + 4 * ell, -2 * w[1] - 4 * w[0] * ell + 16 * ell**2 + 16 * _U * _C]
    R = 1 / (1 - S_)
    l = -2 * ell
    h3 = o8.hk(3, list(w) + [0], l, R, Y, L)
    sc = _U * (1 - S_)
    B = -32 * (ell + _Q) * _C + 16 * S_ * _C + (31 if MUTATE == "cf_L3" else 32) * Lc2 + 16 * sc * ell * (ell + 2 * _Q) - 4 * w[1] * _TH - 2 * w[1] * sc
    L.append(sp.expand(-2 * h3 + 2 * _U * B))
    return Y, L


OMEGA_CLOSED = None


# Omega_6 of #282 (omega6.md, "The closed form of Omega6"), copied from order8_reduce.py (#316, where it is the target of X1); an input here
Q_, PI_, Z3_, Z5_, Z7_ = sp.symbols("q pi_ z3 z5 z7")
OM6_282 = (sp.Rational(155248, 315) * PI_**6 * Q_ + sp.Rational(7656704, 2835) * PI_**6 - sp.Rational(704, 135) * PI_**4 * Q_**3 - sp.Rational(19456, 45) * PI_**4 * Q_**2
           - sp.Rational(157696, 45) * PI_**4 * Q_ + sp.Rational(328672, 45) * PI_**4 * Z3_ - sp.Rational(74752, 5) * PI_**4 - sp.Rational(256, 45) * PI_**2 * Q_**5
           - 1280 * PI_**2 * Z3_ * Q_**2 + sp.Rational(1024, 3) * PI_**2 * Z3_ * Q_ + 30720 * PI_**2 * Z3_ - 2176 * PI_**2 * Z5_ - sp.Rational(1024, 315) * Q_**7
           + sp.Rational(2560, 3) * Z3_ * Q_**4 + 4096 * Z3_ * Q_**3 + 24576 * Z3_ * Q_**2 - 83456 * Z5_ * Q_**2 - 12800 * Z3_**2 * Q_ + 147456 * Z3_ * Q_ - 296960 * Z5_ * Q_
           + 36864 * Z3_**2 + 565248 * Z3_ - 307200 * Z5_ + 974336 * Z7_)


def sympy_to_pr(expr):
    """a polynomial in q, pi_, z3, z5, z7 (Rational coefficients) as an element of PR"""
    P = sp.Poly(sp.expand(expr), *[sp.Symbol(n) for n in fpm.PNAMES])
    out = PR.zero
    for ex, cf in P.terms():
        m = PR.one
        for g, e in zip(PG, ex):
            if e:
                m = m * g**e
        out = out + m * PR(sp.Rational(cf.p, cf.q))
    return out


def omega_closed():
    """Omega_0 .. Omega_6 as PR elements (q, pi_, z3, z5, z7)"""
    global OMEGA_CLOSED
    if OMEGA_CLOSED is None:
        q, pi, z3, z5 = PG[0], PG[1], PG[2], PG[3]
        r = fpm.rq
        om = [-4 * q,
              r(2, 3) * pi**2 + 8 * q**2,
              80 * z3 - r(8, 3) * pi**2 * q - r(32, 3) * q**3,
              r(22, 45) * pi**4 + r(16, 3) * pi**2 * q**2 + r(32, 3) * q**4 - 320 * z3 * q - 384 * z3,
              -10432 * z5 - 160 * pi**2 * z3 + 640 * q**2 * z3 - r(64, 9) * pi**2 * q**3 - r(88, 45) * pi**4 * q - r(128, 15) * q**5 - r(2432, 45) * pi**4
              + 1536 * q * z3 + 3072 * z3,
              r(256, 45) * q**6 + r(64, 9) * pi**2 * q**4 - r(2560, 3) * z3 * q**3 + r(176, 45) * pi**4 * q**2 - 3072 * z3 * q**2 + 640 * pi**2 * z3 * q
              + r(9728, 45) * pi**4 * q - 12288 * z3 * q + 41728 * z5 * q - r(38812, 315) * pi**6 + 3200 * z3**2 - r(256, 3) * pi**2 * z3 + 74240 * z5
              + r(39424, 45) * pi**4 - 36864 * z3]
        om6 = OM6_282 + (sp.Rational(1, 1000) if MUTATE == "rd_Om6" else 0)
        om.append(sympy_to_pr(om6))
        OMEGA_CLOSED = om
    return OMEGA_CLOSED


def subs_omegas(x, upto=7):
    """replace w0 .. w_{upto-1} by their closed forms and w8 by 0 (w7 stays); w8 must not occur (it cancels in E1)"""
    om = omega_closed()
    for i in range(upto):
        x = x.subs_param(f"w{i}", om[i])
    assert all(v.degree(PG[fpm.PNAMES.index("w8")]) == 0 for v in x.d.values()), "w8 occurs: it must cancel in E1"
    x = x.subs_param("w8", PR.zero)
    if MUTATE == "rd_w7":
        x = x.subs_param("w7", 2 * PG[fpm.PNAMES.index("w7")])
    return x


def assemble(chain, verbose=True, nroots=7):
    """sum_m (alpha_m L_m + beta_m Y_m) over m = 0 .. 3 with the closed forms, as an X over the generators with w0 .. w8 symbolic; L_3's S_ handled as
    S_ = u^2/(1+u^2): returns the Laurent X after the exact division, together with the sizes"""
    t0 = time.time()
    Ys, Ls = closed_forms_sympy()
    Yx = [from_sympy(e) for e in Ys]
    Lpoly = [sp.Poly(sp.expand(e), S_) for e in Ls]
    Lx = [[from_sympy(c) for c in reversed(p.all_coeffs())] for p in Lpoly]       # Lx[m][k] = coefficient of S_^k
    K = max(len(c) for c in Lx) - 1
    terms = {k: X() for k in range(K + 1)}
    for m in range(4):
        a = from_sympy(chain.alpha[m])
        b = from_sympy(chain.beta[m])
        terms[0] = terms[0] + b * Yx[m]
        for k, ck in enumerate(Lx[m]):
            terms[k] = terms[k] + a * ck
        if verbose:
            print(f"    level {m}: alpha {len(a)} terms, beta {len(b)} terms ({time.time() - t0:.0f} s)", flush=True)
    for k in range(K + 1):
        terms[k] = subs_omegas(terms[k], upto=nroots)
    if verbose:
        print(f"    Omega_0 .. Omega_{nroots - 1} at their closed forms ({time.time() - t0:.0f} s)", flush=True)
    # N = sum_k T_k u^{2k} (1+u^2)^{K-k}
    u = X.gen("u")
    one_pu2 = X.const(1) + u * u
    N = X()
    for k in range(K + 1):
        N = N + terms[k] * (u ** (2 * k)) * (one_pu2 ** (K - k))
    if verbose:
        print(f"    S-degree {K}; numerator {len(N)} terms ({time.time() - t0:.0f} s)", flush=True)
    for _ in range(K):
        N = div_1pu2(N)
    if verbose:
        print(f"    after the exact division by (1 + u^2)^{K}: {len(N)} terms ({time.time() - t0:.0f} s)", flush=True)
    return N


# --- the integrations by parts that remove u and 1/u ------------------------------------------------------------------------
class Red:
    """I <- I - dF with const += B[F], B[F] = FP F(pi/2) - FP F(0); the log keeps (name, F)"""

    def __init__(self, I):
        self.I = I
        self.steps = []

    def apply(self, name, F):
        self.I = self.I - deriv(F)
        self.steps.append((name, F))

    def ordered(self, pred, key):
        """the monomials of I with pred(ge), ordered by key (descending)"""
        return sorted((ge for ge in self.I.d if pred(ge)), key=key, reverse=True)

    def remove_u(self):
        iu, iui, ilt = IDX["u"], IDX["ui"], IDX["lt"]
        n = 0
        # u^e, e >= 2, from the top; within an e, the highest power of lt first
        while True:
            c = self.ordered(lambda ge: ge[iu] >= 2, lambda ge: (ge[iu], ge[ilt]))
            if not c:
                break
            ge = c[0]
            e, a = ge[iu], ge[ilt]
            coef = self.I.d[ge]
            Fm = list(ge)
            Fm[iu] = e - 1
            self.apply(f"u{e}_lt{a}", X({tuple(Fm): coef * fpm.rq(1, e - 1)}))
            n += 1
        # u^1: F = -lt^{a+1} M_r/(a+1)
        while True:
            c = self.ordered(lambda ge: ge[iu] == 1, lambda ge: ge[ilt])
            if not c:
                break
            ge = c[0]
            a = ge[ilt]
            coef = self.I.d[ge]
            Fm = list(ge)
            Fm[iu] = 0
            Fm[ilt] = a + 1
            self.apply(f"u1_lt{a}", X({tuple(Fm): -coef * fpm.rq(1, a + 1)}))
            n += 1
        # ui^n, n >= 2: F = -ui^{n-1} lt^a M_r/(n-1)
        while True:
            c = self.ordered(lambda ge: ge[iui] >= 2, lambda ge: (ge[iui], ge[ilt]))
            if not c:
                break
            ge = c[0]
            e = ge[iui]
            coef = self.I.d[ge]
            Fm = list(ge)
            Fm[iui] = e - 1
            self.apply(f"ui{e}_lt{ge[ilt]}", X({tuple(Fm): -coef * fpm.rq(1, e - 1)}))
            n += 1
        return n

    def bnd(self, F, kit):
        """B[F] = FP_{pi/2} F - FP_0 F as a PR element"""
        tot = PR.zero
        for ge, c in F.d.items():
            a, _ = kit.fp(ge, "pi2")
            b, _ = kit.fp(ge, "zero")
            tot = tot + c * (a - b)
        return tot
