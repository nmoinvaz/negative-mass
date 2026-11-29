"""Truncated series of the generators at the two ends of (0, pi/2) and the finite part B[F] = FP F(pi/2) - FP F(0) (issue #379; order8_reduce_fp.py of #316 with NL, MX).

At pi/2 the variable is x = pi/2 - theta and L = ln x: a series is a dict {(n, k): coefficient} for x^n L^k. At 0 it is t = theta (k = 0).
The coefficients are elements of a sparse polynomial ring over Q in the parameters q = ln 2, pi_, z3, z5, z7, Jn2, Jn3 (the values of
the values Jn2, Jn3, Jnl, Jmx that the generators N2, N3, NL, MX carry at pi/2) and Omega_0 .. Omega_8.

The generators and their derivatives (d/dtheta) are those of order8_reduce_chain.py:
 lt' = -u, u' = 1 + u^2, ui' = -(1 + ui^2), th' = 1, C' = 2 lt, D3' = 2 C, K2' = lt^2, K3' = lt^3, N2' = K2, D4' = 2 D3, N3' = K3, NL' = lt K2, MX' = 2 C^2 - lt^4.
"""
import math
from fractions import Fraction

import sympy as sp
from sympy import QQ

PNAMES = ["q", "pi_", "z3", "z5", "z7", "Jn2", "Jn3", "Jnl", "Jmx", "w0", "w1", "w2", "w3", "w4", "w5", "w6", "w7", "w8"]
PR, *PG = sp.ring(",".join(PNAMES), QQ)
PQ_, PPI, PZ3, PZ5, PZ7, PJN2, PJN3, PJNL, PJMX = PG[:9]
PW = PG[9:]
ONE = PR.one

# generator order used everywhere: lt, u, ui, th, C, D3, K2, K3, N2, D4, N3, NL, MX
GN = ["lt", "u", "ui", "th", "C", "D3", "K2", "K3", "N2", "D4", "N3", "NL", "MX"]


def _rat_series(f, var, order):
    """Taylor coefficients {power: Fraction} of f(var) about 0 up to var^order (f regular at 0)"""
    s = sp.series(f, var, 0, order + 1).removeO()
    return {e[0]: Fraction(int(c.p), int(c.q)) for e, c in sp.Poly(sp.expand(s), var).terms() if c != 0}


def rq(a, b=1):
    return PR(sp.Rational(a, b))


class Ser:
    """x^n L^k series with coefficients in PR; the truncation order is kept by the caller"""

    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = d or {}

    def add(self, o, s=1):
        d = dict(self.d)
        for k, v in o.d.items():
            nv = d.get(k, PR.zero) + s * v
            if nv == 0:
                d.pop(k, None)
            else:
                d[k] = nv
        return Ser(d)

    def scale(self, c):
        return Ser({k: v * c for k, v in self.d.items() if v * c != 0})

    def mul(self, o, T):
        d = {}
        for (n1, k1), v1 in self.d.items():
            for (n2, k2), v2 in o.d.items():
                n = n1 + n2
                if n > T:
                    continue
                key = (n, k1 + k2)
                nv = d.get(key, PR.zero) + v1 * v2
                if nv == 0:
                    d.pop(key, None)
                else:
                    d[key] = nv
        return Ser(d)

    def pow(self, e, T, cache):
        if e == 0:
            return Ser({(0, 0): PR.one})
        key = (id(self), e)
        if key not in cache:
            cache[key] = self if e == 1 else self.pow(e - 1, T, cache).mul(self, T)
        return cache[key]

    def integ0(self):
        """int_0^x of the series (all powers n >= 0): s^n ln^k s -> recursion I(n, k) = x^{n+1} L^k/(n+1) - k/(n+1) I(n, k-1)"""
        d = {}

        def I(n, k):
            if k == 0:
                return {(n + 1, 0): Fraction(1, n + 1)}
            out = {(n + 1, k): Fraction(1, n + 1)}
            for key, v in I(n, k - 1).items():
                out[key] = out.get(key, 0) - Fraction(k, n + 1) * v
            return out
        for (n, k), v in self.d.items():
            assert n >= 0, "integral of a pole"
            for key, w in I(n, k).items():
                d[key] = d.get(key, PR.zero) + v * rq(w.numerator, w.denominator)
        return Ser({k: v for k, v in d.items() if v != 0})


def _fr(c):
    return PR(sp.Rational(c.numerator, c.denominator))


class Kit:
    """the series of every generator at pi/2 ('pi2') and at 0 ('zero') to order ORD"""

    def __init__(self, ORD=12):
        self.ORD = ORD
        self.cache_pi2, self.cache_zero = {}, {}
        x = sp.Symbol("x")
        ell1 = _rat_series(sp.log(sp.sin(x) / x), x, ORD)             # even powers
        cot = _rat_series(sp.cot(x) - 1 / x, x, ORD)                   # regular part of cot x
        tan = _rat_series(sp.tan(x), x, ORD)
        lcos = _rat_series(sp.log(sp.cos(x)), x, ORD)
        T = ORD

        def S(coefs, shift=0):
            return Ser({(n + shift, 0): _fr(c) for n, c in coefs.items() if c != 0})
        self.T = T
        # --- at pi/2: x = pi/2 - theta
        L_ = Ser({(0, 1): PR.one})
        lt = L_.add(Ser({(0, 0): PQ_})).add(S(ell1))
        u = S(cot).add(Ser({(-1, 0): PR.one}))
        ui = S(tan)
        th = Ser({(0, 0): PPI * rq(1, 2)}).add(Ser({(1, 0): -PR.one}))
        C = lt.integ0().scale(-2)
        D3 = Ser({(0, 0): PZ3 * rq(7, 4)}).add(C.integ0().scale(-2))
        K2 = Ser({(0, 0): PPI**3 * rq(1, 24)}).add(lt.mul(lt, T).integ0(), -1)
        lt3 = lt.mul(lt, T).mul(lt, T)
        K3 = Ser({(0, 0): -PPI * PZ3 * rq(3, 4)}).add(lt3.integ0(), -1)
        N2 = Ser({(0, 0): PJN2}).add(K2.integ0(), -1)
        D4 = Ser({(0, 0): PPI * PZ3 * rq(3, 4)}).add(D3.integ0().scale(2), -1)
        N3 = Ser({(0, 0): PJN3}).add(K3.integ0(), -1)
        NL = Ser({(0, 0): PJNL}).add(lt.mul(K2, T).integ0(), -1)
        MX = Ser({(0, 0): PJMX}).add(C.mul(C, T).scale(2).add(lt3.mul(lt, T), -1).integ0(), -1)
        self.pi2 = dict(zip(GN, [lt, u, ui, th, C, D3, K2, K3, N2, D4, N3, NL, MX]))
        # --- at 0: t = theta
        lt0 = Ser({(0, 0): PQ_}).add(S(lcos))
        u0 = S(tan)
        ui0 = S(cot).add(Ser({(-1, 0): PR.one}))
        th0 = Ser({(1, 0): PR.one})
        C0 = lt0.integ0().scale(2)
        D30 = C0.integ0().scale(2)
        K20 = lt0.mul(lt0, T).integ0()
        K30 = lt0.mul(lt0, T).mul(lt0, T).integ0()
        N20 = K20.integ0()
        D40 = D30.integ0().scale(2)
        N30 = K30.integ0()
        NL0 = lt0.mul(K20, T).integ0()
        MX0 = C0.mul(C0, T).scale(2).add(lt0.mul(lt0, T).mul(lt0, T).mul(lt0, T), -1).integ0()
        self.zero = dict(zip(GN, [lt0, u0, ui0, th0, C0, D30, K20, K30, N20, D40, N30, NL0, MX0]))

    def mono(self, ge, which):
        """series of the monomial prod gen^e (ge: exponent tuple in GN order) at 'pi2' or 'zero'"""
        cache = self.cache_pi2 if which == "pi2" else self.cache_zero
        if ge in cache:
            return cache[ge]
        src = self.pi2 if which == "pi2" else self.zero
        # drop the highest-index nonzero exponent: recursion with memo
        idx = max((i for i, e in enumerate(ge) if e), default=None)
        if idx is None:
            r = Ser({(0, 0): PR.one})
        else:
            g2 = list(ge)
            g2[idx] -= 1
            r = self.mono(tuple(g2), which).mul(src[GN[idx]], self.T - 0)
        cache[ge] = r
        return r

    def fp(self, ge, which):
        """the constant term (x^0 L^0, or t^0) of the monomial, and the divergent/log part {(n, k): c} with n < 0 or (n = 0, k > 0)"""
        s = self.mono(ge, which)
        const = s.d.get((0, 0), PR.zero)
        div = {k: v for k, v in s.d.items() if (k[0] < 0 or (k[0] == 0 and k[1] > 0))}
        return const, div
