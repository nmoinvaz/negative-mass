#!/usr/bin/env python3
"""Explicit constants of Theorem E of conical_params.md (#418).

Theorem E (injectivity of (G0, zeta0) -> (F_inf, c)) is proved there with constants k, k', k'' that are only
asserted finite.  This script encloses them by interval arithmetic and checks the proof's contraction with them.

Decisions are made in fixed-point interval arithmetic on Python integers (outward rounding, 100 bits) and in exact
Fractions.  mpmath and sympy appear only in checks (independent samples, quadrature, symbolic identities), never in
a decision, except the rigorous logarithm bounds of mpmath.iv.

It imports neither conical_params nor conical_attraction.  Built from the statements of conical_params.md (sections
1, 2, 5, 6) and conical_attraction.md (sections 2, 3: the cubic P, Lemma 2, Theorem A) only.

    python -I conical_params_constants.py [--only=a,b] [--mutate=NAME[,NAME]]
    python -I conical_params_constants.py --controls          (every mutation as a subprocess, nominal run first)
"""
import argparse
import functools
import hashlib
import heapq
import math
import os
import random
import subprocess
import sys
import time
from fractions import Fraction as Fr

MUT = set()

# --- declared bars (written in the raw README before the run of record) ---------------------------------------
FACTOR = Fr(105, 100)     # certified upper bound <= FACTOR * rigorous point lower bound, same code path
FACTOR_MP = Fr(110, 100)  # certified upper bound <= FACTOR_MP * independent mpmath sample maximum
FACTOR_AFF = Fr(115, 100)  # declared affine k_zeta(g) <= FACTOR_AFF * rigorous lower bound at each tabulated g
MAXCELLS = 600000
TARGET = Fr(1, 2)         # contraction: eps <= TARGET < 1

# --- declared constants (round numbers >= the certified enclosures; the checks prove them) --------------------
KZ_A = Fr(16)             # k_zeta(g_hi) <= KZ_A + KZ_B * g_hi for every g_hi >= 0
KZ_B = Fr(101, 100)
KG = Fr(237, 50)          # k_g = 4.74; set after the k_g development run (U 4.7339, L 4.5181)

# --- the box (Theorem A, Lemma 2) ------------------------------------------------------------------------------
ZMAX = Fr(1, 2)           # |zeta| <= 1/2, so y = 4 + zeta in [7/2, 9/2] (Theorem A (a), bound 0.451)
UMAX = Fr(1, 500)         # u = sigma + b <= 1/500 (Theorem A: u <= u_bar <= 1.0046e-3)
EB = Fr(77, 25)           # Lemma 2: |e| <= u (51/25 + (181/50)/y) <= (538/175) u < (77/25) u for y >= 7/2
PB = 100


def decl_A():
    return KZ_A / 2 if "halve-kz" in MUT else KZ_A


def decl_kz(g):
    v = KZ_A + KZ_B * Fr(g)
    return v / 2 if "halve-kz" in MUT else v


def decl_kg():
    return KG / 2 if "halve-kg" in MUT else KG


# ---------------------------------------------------------------------------------------------------------------
# fixed-point interval arithmetic (outward rounding)
# ---------------------------------------------------------------------------------------------------------------
class IV:
    """[lo, hi] with integer endpoints scaled by 2^PB; every operation rounds outward."""
    __slots__ = ("lo", "hi")
    ONE = 1 << PB

    def __init__(s, lo, hi):
        s.lo = lo
        s.hi = hi

    @staticmethod
    def of(x):
        if isinstance(x, IV):
            return x
        q = Fr(x)
        n, d = q.numerator << PB, q.denominator
        return IV(n // d, -((-n) // d))

    @staticmethod
    def pt(i):
        return IV(i, i)

    def __add__(s, o):
        o = IV.of(o)
        return IV(s.lo + o.lo, s.hi + o.hi)

    __radd__ = __add__

    def __neg__(s):
        return IV(-s.hi, -s.lo)

    def __sub__(s, o):
        o = IV.of(o)
        return IV(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return IV.of(o) - s

    def __mul__(s, o):
        if type(o) is int:
            return IV(s.lo * o, s.hi * o) if o >= 0 else IV(s.hi * o, s.lo * o)
        o = IV.of(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        lo, hi = min(p), max(p)
        if "iv-nearest" in MUT:
            h = 1 << (PB - 1)
            return IV((lo + h) >> PB, (hi + h) >> PB)
        return IV(lo >> PB, -((-hi) >> PB))

    __rmul__ = __mul__

    def recip(s):
        if not (s.lo > 0 or s.hi < 0):
            raise ZeroDivisionError("interval contains 0")
        n = IV.ONE * IV.ONE
        return IV(n // s.hi, -((-n) // s.lo))

    def __truediv__(s, o):
        return s * IV.of(o).recip()

    def __rtruediv__(s, o):
        return IV.of(o) * s.recip()

    def sq(s):
        if s.lo >= 0:
            a, b = s.lo, s.hi
        elif s.hi <= 0:
            a, b = -s.hi, -s.lo
        else:
            a, b = 0, max(-s.lo, s.hi)
        return IV((a * a) >> PB, -((-(b * b)) >> PB))

    def abs(s):
        if s.lo >= 0:
            return s
        if s.hi <= 0:
            return -s
        return IV(0, max(-s.lo, s.hi))

    def absmin(s):
        return 0 if s.lo <= 0 <= s.hi else min(abs(s.lo), abs(s.hi))

    def mid(s):
        return (s.lo + s.hi) // 2

    def contains0(s):
        return s.lo <= 0 <= s.hi

    def inside(s, o):
        return o.lo <= s.lo and s.hi <= o.hi

    def fr(s):
        return Fr(s.lo, IV.ONE), Fr(s.hi, IV.ONE)

    def __repr__(s):
        return "[%.12g, %.12g]" % (s.lo / IV.ONE, s.hi / IV.ONE)


def mk(lo, hi):
    return IV(IV.of(lo).lo, IV.of(hi).hi)


# ---------------------------------------------------------------------------------------------------------------
# models.  Phi(e; sigma, b, omega) = 0 defines e on the huge root.  Cell variables: theta = sigma/u, u = sigma + b,
# omega = 2/y; eps = e/u.  A model gives Phi/u (phi), Phi_e (phi_eps), Phi_omega/u (phi_om_u) and Phi_b (phi_b).
# ---------------------------------------------------------------------------------------------------------------
class Real:
    """Phi = (1-e)^2 (kappa (1-e) - M) - 4 sigma b Q, Q = omega^2 + 2c(1-e) - c^2: 4a^2 P(-x), a^2 = sigma b."""
    name = "real"

    @staticmethod
    def S(th, u, om):
        # S/u, S = M - kappa = 2 sigma + 2 sigma^2 - 6 b sigma + (b - sigma) omega
        k = 6 if "phi-sign" in MUT else -6
        return 2 * th + 2 * (th * th) * u + k * (th * (1 - th)) * u + (1 - 2 * th) * om

    @staticmethod
    def phi(eps, th, u, om):
        cP = 1 + 2 * (th * u)
        kt = 1 - (1 - 2 * th) * u
        om1 = 1 - eps * u
        Q = om.sq() + 2 * cP * om1 - cP.sq()
        return om1.sq() * (-(kt * eps) - Real.S(th, u, om)) - 4 * (th * (1 - th)) * u * Q

    @staticmethod
    def phi_eps(eps, th, u, om):
        cP = 1 + 2 * (th * u)
        kt = 1 - (1 - 2 * th) * u
        om1 = 1 - eps * u
        return -(kt * om1.sq()) + 2 * u * om1 * (kt * eps + Real.S(th, u, om)) + 8 * (th * (1 - th)) * cP * u * u

    @staticmethod
    def phi_om_u(eps, th, u, om):
        om1 = 1 - eps * u
        return -(om1.sq() * (1 - 2 * th)) - 8 * (th * (1 - th)) * u * om

    @staticmethod
    def phi_b(eps, th, u, om):
        cP = 1 + 2 * (th * u)
        om1 = 1 - eps * u
        Q = om.sq() + 2 * cP * om1 - cP.sq()
        return om1.sq() * (eps * u + 6 * (th * u) - om) - 4 * (th * u) * Q


class Plant1:
    """Phi = -(e - e0), e0 = -2 sigma - (b - sigma) omega: linear, root in closed form.  Then
    D = -sigma (4y + g - 1), e_b = -omega: sup |f_zeta|/(|zeta| + sigma) = 15 + g_hi, sup (y^2/2)|e_b| = 9/2."""
    name = "plant1"

    @staticmethod
    def e0(th, om):
        return -2 * th - (1 - 2 * th) * om

    @classmethod
    def phi(cls, eps, th, u, om):
        return -(eps - cls.e0(th, om))

    @staticmethod
    def phi_eps(eps, th, u, om):
        return IV.of(-1) + 0 * eps

    @staticmethod
    def phi_om_u(eps, th, u, om):
        return IV.of(-(1 - 2 * th)) + 0 * eps

    @staticmethod
    def phi_b(eps, th, u, om):
        return -om + 0 * eps


class Plant2(Plant1):
    """Phi = -(e - e0)(1 + e): the same root in the start box, nonlinear in e, so Newton must iterate."""
    name = "plant2"

    @classmethod
    def phi(cls, eps, th, u, om):
        return -((eps - cls.e0(th, om)) * (1 + eps * u))

    @classmethod
    def phi_eps(cls, eps, th, u, om):
        return -(1 + eps * u) - (eps - cls.e0(th, om)) * u

    @staticmethod
    def phi_om_u(eps, th, u, om):
        return -((1 - 2 * th) * (1 + eps * u))

    @staticmethod
    def phi_b(eps, th, u, om):
        return -(om * (1 + eps * u))


class Neg1:
    """Phi = -(eps - 16/5)^3: one root at 16/5, outside the start box [-77/25, 77/25].  The interval derivative
    stays away from 0 on the box and Newton shrinks the box for four steps without emptying it, so only the
    inclusion test N(X) in X at the first step refuses an enclosure."""
    name = "neg1"

    @staticmethod
    def phi(eps, th, u, om):
        x = eps - Fr(16, 5)
        return -(x.sq() * x)

    @staticmethod
    def phi_eps(eps, th, u, om):
        return -3 * (eps - Fr(16, 5)).sq()


class Neg2:
    """Double root eps = e0 inside the box: Phi_eps vanishes there, so no unique root may be claimed."""
    name = "neg2"

    @staticmethod
    def phi(eps, th, u, om):
        return -((eps - Plant1.e0(th, om)).sq())

    @staticmethod
    def phi_eps(eps, th, u, om):
        return -2 * (eps - Plant1.e0(th, om))


def newton(model, th, u, om, iters=4):
    """Interval Newton on eps in [-EB, EB], parametric over the cell (th, u, om).  Returns X containing the root
    eps*(th, u, om) for every point of the cell and proving that it exists and is unique there (Phi_eps has no
    zero on X and N(X) lies in X at the first step), or None."""
    X = mk(-EB, EB)
    for k in range(iters):
        m = IV.pt(X.mid())
        D = model.phi_eps(m if "newton-midderiv" in MUT else X, th, u, om)
        if D.contains0():
            if "newton-nozero" not in MUT:
                return None
            D = IV.of(-1)
        N = m - model.phi(m, th, u, om) / D
        if k == 0 and "newton-nocheck" not in MUT and not N.inside(X):
            return None
        lo = max(N.lo, X.lo)
        hi = min(N.hi, X.hi)
        if lo > hi:
            return None
        X = IV(lo, hi)
    return X


def cell_eval(model, z, th, u):
    """On the cell (zeta in z, theta in th, u in u): y, d = D/u with D = y e - e_omega - 2 sigma y (so f_zeta =
    -zeta + D), eb = e_b (so f_g = sigma (y^2/2) e_b), and the root cell X of eps.  None if Newton fails."""
    y = 4 + z
    om = 2 * y.recip()
    X = newton(model, th, u, om)
    if X is None:
        return None
    Phe = model.phi_eps(X, th, u, om)
    ew_u = -(model.phi_om_u(X, th, u, om) / Phe)
    eb = -(model.phi_b(X, th, u, om) / Phe)
    if "deriv-sign" in MUT:
        d = y * (X - 2 * th) + ew_u
    else:
        d = y * (X - 2 * th) - ew_u
    return y, d, eb, X


# ---------------------------------------------------------------------------------------------------------------
# objectives and branch and bound.  A cell is (z, th, u).
# ---------------------------------------------------------------------------------------------------------------
def bisect(c, k):
    lo, hi = c[k].lo, c[k].hi
    m = (lo + hi) // 2
    a, b = list(c), list(c)
    a[k] = IV(lo, m)
    b[k] = IV(m, hi)
    return tuple(a), tuple(b)


INF = float("inf")


class ObjRatio:
    """sup of |f_zeta| / (|zeta| + sigma) - B (s - 1), s = 1/theta = 1 + g, over |zeta| <= ZMAX, u <= UMAX and
    theta in [1/(1+ghi), 1] (ghi given, B = 0) or theta in [0, 1] (ghi None, B > 0: all g at once).
    Per cell: |f_zeta| <= |zeta| + |D|, |D| <= c sigma with c = |d|/theta, so the ratio is at most
    max(1, (A + c sigma_hi)/(A + sigma_hi)) with A = min |zeta| over the cell (c at A = 0)."""

    def __init__(self, model, ghi=None, B=0):
        self.model = model
        self.ghi = ghi
        self.B = Fr(B)
        thmin = Fr(0) if ghi is None else 1 / (1 + Fr(ghi))
        self.box = (mk(-ZMAX, ZMAX), mk(thmin, 1), mk(0, UMAX))

    def U(self, c):
        z, th, u = c
        r = cell_eval(self.model, z, th, u)
        if r is None:
            return INF
        y, d, eb, X = r
        ad = d.abs()
        one = IV.ONE
        if th.lo <= 0:
            # theta -> 0: c - B g <= 0 as soon as |d| <= B (1 - theta_hi), so the ratio minus B g is at most 1
            if self.B > 0 and ad.hi <= (self.B * (1 - IV.pt(th.hi))).lo:
                return one
            return INF
        cc = IV.pt((ad / th).hi)
        A = z.absmin()
        if A == 0:
            ub = max(one, cc.hi)
        else:
            shi = IV.pt((u * th).hi)
            Ai = IV.pt(A)
            ub = max(one, ((Ai + cc * shi) / (Ai + shi)).hi)
        if self.B > 0:
            ub -= (self.B * (IV.of(1) / IV.pt(th.hi) - 1)).lo
        return ub

    def points(self, c):
        z, th, u = c
        zc = 0 if z.lo <= 0 <= z.hi else (z.lo if z.lo > 0 else z.hi)
        tl = th.lo if th.lo > 0 else th.mid()
        us = max(u.lo, u.hi >> 10)
        yield (z.mid(), th.mid(), u.mid())
        yield (zc, tl, u.hi)
        yield (zc, th.hi, u.hi)
        yield (zc, tl, us)
        yield (zc, th.hi, us)

    def L(self, c):
        best = None
        for pz, pth, pu in self.points(c):
            if pth <= 0 or pu <= 0:
                continue
            z, th, u = IV.pt(pz), IV.pt(pth), IV.pt(pu)
            r = cell_eval(self.model, z, th, u)
            if r is None:
                continue
            y, d, eb, X = r
            fz = (-z + d * u).abs()
            val = (fz / (z.abs() + th * u)).lo
            if self.B > 0:
                val -= (self.B * (th.recip() - 1)).hi
            best = val if best is None else max(best, val)
        return best

    def weights(self, c):
        z, th, u = c
        one = IV.ONE
        return [(z.hi - z.lo) / one * 4, (th.hi - th.lo) / max(th.hi, one // 1000) * (4 if self.B > 0 else 1),
                (u.hi - u.lo) / one * 25]


class ObjKg:
    """sup of (y^2/2)|e_b| = |f_g|/sigma over |zeta| <= ZMAX, theta in [0, 1], u <= UMAX."""

    def __init__(self, model):
        self.model = model
        self.ghi = None
        self.box = (mk(-ZMAX, ZMAX), mk(0, 1), mk(0, UMAX))

    def U(self, c):
        z, th, u = c
        r = cell_eval(self.model, z, th, u)
        if r is None:
            return INF
        y, d, eb, X = r
        return (y.sq() * eb.abs() * Fr(1, 2)).hi

    def points(self, c):
        z, th, u = c
        yield (z.mid(), th.mid(), u.mid())
        yield (z.hi, th.lo, u.hi)
        yield (z.hi, th.hi, u.lo)
        yield (z.hi, th.mid(), u.hi)
        yield (z.hi, th.lo, u.lo)

    def L(self, c):
        best = None
        for pz, pth, pu in self.points(c):
            z, th, u = IV.pt(pz), IV.pt(pth), IV.pt(pu)
            r = cell_eval(self.model, z, th, u)
            if r is None:
                continue
            y, d, eb, X = r
            val = (y.sq() * eb.abs() * Fr(1, 2)).lo
            best = val if best is None else max(best, val)
        return best

    def weights(self, c):
        z, th, u = c
        one = IV.ONE
        return [(z.hi - z.lo) / one * 4, (th.hi - th.lo) / one * 2, (u.hi - u.lo) / one * 25]


def bnb(obj, factor=None, maxcells=None):
    """Best-first branch and bound.  U = certified upper bound of the sup over the box (the largest cell bound
    over all leaves), L = rigorous lower bound (an enclosure's lower end at a point), same code path."""
    factor = FACTOR if factor is None else factor
    maxcells = MAXCELLS if maxcells is None else maxcells
    one = IV.ONE
    box = obj.box
    cells = 1
    best = obj.L(box)
    heap = [(-obj.U(box), 0, box)]
    n = 0

    def done(top):
        return best is not None and best > 0 and top != INF and top * factor.denominator <= best * factor.numerator

    while heap and cells <= maxcells and not done(-heap[0][0]):
        _, _, c = heapq.heappop(heap)
        w = obj.weights(c)
        k = max(range(3), key=lambda i: w[i])
        kids = []
        for ch in bisect(c, k):
            uu = obj.U(ch)
            cells += 1
            if uu == INF or best is None or uu > best:
                ll = obj.L(ch)
                if ll is not None and (best is None or ll > best):
                    best = ll
            n += 1
            kids.append((uu, n, ch))
        if "bnb-drop" in MUT:
            kids = [min(kids, key=lambda t: t[0])]
        for uu, nn, ch in kids:
            heapq.heappush(heap, (-uu, nn, ch))
    top = -heap[0][0]
    return dict(U=Fr(top, one) if top != INF else None, L=Fr(best, one) if best is not None else None,
                cells=cells, ok=done(top))


# ---------------------------------------------------------------------------------------------------------------
# independent samples (mpmath): the huge root of the cubic P itself, f from its definition (1)
# ---------------------------------------------------------------------------------------------------------------
def mp_mod():
    import mpmath
    mpmath.mp.dps = 80
    return mpmath


def mp_params(mpm, zeta, sigma, g):
    y = 4 + zeta
    om = 2 / y
    b = g * sigma
    a = mpm.sqrt(sigma * b)
    kap = 1 - b + sigma
    mu = 1 + 3 * sigma - b + 2 * sigma ** 2 - 6 * b * sigma
    c = 1 + 2 * sigma
    M = mu + (b - sigma) * om
    return om, a, kap, c, M


def mp_e(mpm, zeta, sigma, g):
    """e = 1 + 2 a w for the huge root w of P(w) = -2 a kappa w^3 - M w^2 + 4 a c w + c^2 - omega^2, by Newton in w
    from w0 = (e0 - 1)/(2a), e0 = (M - kappa)/kappa the leading-order root."""
    om, a, kap, c, M = mp_params(mpm, zeta, sigma, g)
    w = ((M - kap) / kap - 1) / (2 * a)
    for _ in range(200):
        Pw = -2 * a * kap * w ** 3 - M * w ** 2 + 4 * a * c * w + c ** 2 - om ** 2
        dP = -6 * a * kap * w ** 2 - 2 * M * w + 4 * a * c
        step = Pw / dP
        w -= step
        if abs(step) < mpm.mpf(10) ** (-74) * abs(w):
            break
    return 1 + 2 * a * w


def mp_f(mpm, zeta, sigma, g):
    e = mp_e(mpm, zeta, sigma, g)
    y = 4 + zeta
    return -zeta ** 2 / 2 + y ** 2 * e / 2 - sigma * y ** 2


def mp_roots_e(mpm, zeta, sigma, g):
    """e = 1 + 2 a w for all three roots of P (polyroots), to identify the huge one without a start value."""
    om, a, kap, c, M = mp_params(mpm, zeta, sigma, g)
    r = mpm.polyroots([-2 * a * kap, -M, 4 * a * c, c ** 2 - om ** 2], maxsteps=2000, extraprec=600)
    return [1 + 2 * a * w for w in r]


def to_mp(mpm, q):
    q = Fr(q)
    return mpm.mpf(q.numerator) / q.denominator


def point(z, th, u):
    """(zeta, sigma, g) of the cell variables, exact Fractions."""
    th, u = Fr(th), Fr(u)
    return Fr(z), th * u, (1 - th) / th


def rand_point(rng):
    """(zeta, theta, u) as Fractions; interior and edge points on a wide range of scales."""
    zeta = Fr(rng.randint(-500000, 500000), 1000000)
    kind = rng.random()
    if kind < 0.4:
        th = Fr(rng.randint(1, 999999), 1000000)
    elif kind < 0.7:
        th = Fr(rng.randint(1, 9), 10 ** rng.randint(1, 6))
    else:
        th = 1 - Fr(rng.randint(1, 9), 10 ** rng.randint(1, 5))
    if rng.random() < 0.3:
        u = UMAX
    else:
        u = Fr(rng.randint(1, 999), 1000) * UMAX / (10 ** rng.randint(0, 6))
    return zeta, th, u


def pt_iv(q):
    return IV.of(Fr(q))


# ---------------------------------------------------------------------------------------------------------------
# the system (1) in floating point (numerical evidence only; own code)
# ---------------------------------------------------------------------------------------------------------------
def f_float(zeta, sigma, g):
    y = 4.0 + zeta
    om = 2.0 / y
    b = g * sigma
    cP = 1 + 2 * sigma
    kap = 1 - b + sigma
    S = 2 * sigma + 2 * sigma * sigma - 6 * b * sigma + (b - sigma) * om
    e = -S / kap
    for _ in range(40):
        om1 = 1 - e
        Q = om * om + 2 * cP * om1 - cP * cP
        Phi = om1 * om1 * (-kap * e - S) - 4 * sigma * b * Q
        Phe = -kap * om1 * om1 + 2 * om1 * (kap * e + S) + 8 * sigma * b * cP
        de = Phi / Phe
        e -= de
        if abs(de) < 1e-16 * max(abs(e), 1e-300):
            break
    return -zeta * zeta / 2 + y * y * e / 2 - sigma * y * y


def integrate(eta0, G0, zeta0, tau_end, h):
    """RK4 for (ln G)' = sigma y, zeta' = -2 zeta + f(zeta, sigma, G^2), sigma = eta^-2.  Rows (t, lnG, zeta)."""
    t, lg, ze = math.log(eta0), math.log(G0), zeta0
    out = [(t, lg, ze)]

    def rhs(t, lg, ze):
        sg = math.exp(-2 * t)
        return sg * (4 + ze), -2 * ze + f_float(ze, sg, math.exp(2 * lg))

    for _ in range(int(round(tau_end / h))):
        k1 = rhs(t, lg, ze)
        k2 = rhs(t + h / 2, lg + h / 2 * k1[0], ze + h / 2 * k1[1])
        k3 = rhs(t + h / 2, lg + h / 2 * k2[0], ze + h / 2 * k2[1])
        k4 = rhs(t + h, lg + h * k3[0], ze + h * k3[1])
        lg += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        ze += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        t += h
        out.append((t, lg, ze))
    return out


# ---------------------------------------------------------------------------------------------------------------
# the contraction of Theorem E
# ---------------------------------------------------------------------------------------------------------------
def exp_upper(x):
    """Rational upper bound of e^x for 0 <= x <= 1 (e^x <= 1 + x + x^2)."""
    x = Fr(x)
    assert 0 <= x <= 1
    return 1 + x + x * x


@functools.lru_cache(maxsize=None)
def ln_bounds(n):
    """Rigorous (lo, hi) Fractions for ln n via mpmath.iv."""
    import mpmath
    from mpmath.libmp import to_rational
    old = mpmath.iv.dps
    mpmath.iv.dps = 60
    r = mpmath.iv.log(mpmath.iv.mpf(n))
    mpmath.iv.dps = old
    lo, hi = Fr(*to_rational(r._mpi_[0])), Fr(*to_rational(r._mpi_[1]))
    assert lo <= hi and hi - lo < Fr(1, 10 ** 40) and abs(Fr(math.log(n)) - lo) < Fr(1, 10 ** 12)
    return lo, hi


def class_constants(f, eta0, kz=None, kg=None):
    """Constants of Theorem E for two solutions of Theorem A's class at eta0 with G_inf = f > 0.  Along both, G
    increases to f (Theorem A step 3), so g <= g_hi = f^2, u <= u_bar = e^{9 sigma0/2} sigma0 (1 + f^2), and
    |z| <= 1.14 eta0^2 (|zeta0| + 50 u_bar tau) <= k1 (1 + t), k1 = 1.14 eta0^2 max((1/4)/(1 + ln eta0), 50 u_bar)."""
    f = Fr(f)
    s0 = Fr(1, eta0 * eta0)
    ghi = f * f
    ubar = exp_upper(Fr(9, 2) * s0) * s0 * (1 + ghi)
    t0lo, t0hi = ln_bounds(eta0)
    k1 = Fr(114, 100) * eta0 * eta0 * max(Fr(1, 4) / (1 + t0lo), 50 * ubar)
    if "halve-k1" in MUT:
        k1 /= 2
    kz = decl_kz(ghi) if kz is None else kz
    kg = decl_kg() if kg is None else kg
    return dict(f=f, eta0=eta0, s0=s0, ghi=ghi, ubar=ubar, k1=k1, kz=kz, kg=kg, kp=kz * (1 + k1), kpp=2 * ghi * kg,
                box_ok=(s0 * (1 + ghi) <= Fr(1, 1000) and ubar <= UMAX))


def eps_of(kp, kpp, eta, t_hi=None):
    """eps(t) = k' sigma (2t + 3)/4 + k'' sigma^2/16 at sigma = eta^-2 (exact), t = ln eta <= t_hi."""
    if t_hi is None:
        t_hi = ln_bounds(eta)[1]
    s = Fr(1, eta * eta)
    k3 = 1 if "eps-t1" in MUT else 3
    k2 = 0 if "eps-drop2" in MUT else 1
    return kp * s * (2 * t_hi + k3) / 4 + k2 * kpp * s * s / 16


def first_eta(kp, kpp, eta0, target=None):
    """Least integer eta >= eta0 with eps(eta) <= target (eps decreases in t)."""
    target = TARGET if target is None else target
    if eps_of(kp, kpp, eta0) <= target:
        return eta0
    lo, hi = eta0, 2 * eta0
    while eps_of(kp, kpp, hi) > target:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if eps_of(kp, kpp, mid) > target:
            lo = mid
        else:
            hi = mid
    return hi


# (F_inf, C, eta_R) from the table of conical_params.md section 6 (first integer where Theorem D's certificate holds)
CASES = [
    (Fr(1, 1000), 0, 32),
    (Fr(1, 2), -100, 56),
    (Fr(1), 0, 45),
    (Fr(3), 0, 101),
    (Fr(12), 0, 381),
    (Fr(128), 0, 4048),
    (Fr(1, 10), -100000, 4173),
    (Fr(1, 1000), -100000000, 1319640),
]
# declared eta_1 (least integer with certified eps <= 1/2) per case, +-2 % window; set from the development runs
ETA1_DECL = [79, 137, 114, 323, 3596, 474767, 9526, 2936833]
GHI_TABLE = [Fr(1, 1000), Fr(1), Fr(100), Fr(16384)]


def dec(q, nd=6):
    if q is None:
        return "None"
    return ("%." + str(nd) + "g") % float(q)


# ---------------------------------------------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------------------------------------------
class Report:
    def __init__(self):
        self.results = []
        self.rows = []

    def say(self, s):
        print(s, flush=True)

    def check(self, name, ok, detail=""):
        self.results.append((name, bool(ok)))
        self.say("%s %s %s" % ("PASS" if ok else "FAIL", name, detail))

    def failed(self):
        return [n for n, ok in self.results if not ok]


def check_iv_fuzz(rep):
    rnd = random.Random(418)
    ulp = Fr(1, IV.ONE)

    def rawiv():
        sc = rnd.choice([1 << (PB + 6), 1 << PB, 1 << (PB - 8), 1 << 20])
        a, b = rnd.randint(-sc, sc), rnd.randint(-sc, sc)
        return IV(min(a, b), max(a, b))

    def pick(A):
        t = rnd.random()
        if t < 0.3:
            return Fr(A.lo, IV.ONE)
        if t < 0.6:
            return Fr(A.hi, IV.ONE)
        return Fr(A.lo, IV.ONE) + Fr(A.hi - A.lo, IV.ONE) * Fr(rnd.randint(0, 10 ** 6), 10 ** 6)

    bad = {k: 0 for k in ("add", "sub", "mul", "mulneg", "sq", "recip", "mulint", "of", "tight")}
    N = 4000
    for _ in range(N):
        A, B = rawiv(), rawiv()
        p, q = pick(A), pick(B)
        k = rnd.randint(-9, 9)
        res = [("add", A + B, p + q), ("sub", A - B, p - q), ("mul", A * B, p * q), ("mulneg", (-A) * B, -p * q),
               ("sq", A.sq(), p * p), ("mulint", A * k, p * k)]
        if B.lo > 0 or B.hi < 0:
            res.append(("recip", B.recip(), 1 / q))
        x = Fr(rnd.randint(-10 ** 9, 10 ** 9), rnd.randint(1, 10 ** 9)) / 10 ** rnd.randint(0, 6)
        res.append(("of", IV.of(x), x))
        for op, got, exact in res:
            lo, hi = got.fr()
            if not (lo <= exact <= hi):
                bad[op] += 1
        corners = [Fr(a, IV.ONE) * Fr(b, IV.ONE) for a in (A.lo, A.hi) for b in (B.lo, B.hi)]
        lo, hi = (A * B).fr()
        if hi - lo > max(corners) - min(corners) + 4 * ulp:
            bad["tight"] += 1
    rep.check("iv_fuzz", sum(bad.values()) == 0, "%d random intervals (raw 100-bit endpoints), points at the "
              "endpoints and inside; containment failures per op %s" % (N, bad))


def check_symbolic(rep):
    import sympy as sp
    e, sg, b, om, a, w = sp.symbols("e sigma b omega a w")
    kap = 1 - b + sg
    mu = 1 + 3 * sg - b + 2 * sg ** 2 - 6 * b * sg
    c = 1 + 2 * sg
    M = mu + (b - sg) * om
    P = -2 * a * kap * w ** 3 - M * w ** 2 + 4 * a * c * w + c ** 2 - om ** 2
    x = (1 - e) / (2 * a)
    Phi = sp.expand(sp.expand(4 * a ** 2 * P.subs(w, -x)).subs(a ** 2, sg * b))
    assert not Phi.has(a)
    Phi_e, Phi_om, Phi_b = sp.diff(Phi, e), sp.diff(Phi, om), sp.diff(Phi, b)

    def R(q):
        q = Fr(q)
        return sp.Rational(q.numerator, q.denominator)

    def F(r):
        return Fr(int(r.p), int(r.q))

    rnd = random.Random(4181)
    bad = []
    worst = Fr(0)
    for i in range(24):
        eps = Fr(rnd.randint(-3000, 3000), 1000)
        th = Fr(rnd.randint(1, 999), 1000) if i % 3 else Fr(rnd.randint(1, 9), 10 ** rnd.randint(2, 5))
        u = Fr(rnd.randint(1, 500), 1000) / 500 * (1 if i % 2 else Fr(1, 10 ** rnd.randint(0, 4)))
        omv = 2 / (4 + Fr(rnd.randint(-500, 500), 1000))
        sub = {e: R(eps * u), sg: R(th * u), b: R((1 - th) * u), om: R(omv)}
        ev = {"phi": F((Phi / R(u)).subs(sub)), "pe": F(Phi_e.subs(sub)), "po": F((Phi_om / R(u)).subs(sub)),
              "pb": F(Phi_b.subs(sub))}
        E, T, U, O = pt_iv(eps), pt_iv(th), pt_iv(u), pt_iv(omv)
        got = {"phi": Real.phi(E, T, U, O), "pe": Real.phi_eps(E, T, U, O), "po": Real.phi_om_u(E, T, U, O),
               "pb": Real.phi_b(E, T, U, O)}
        for k in ev:
            lo, hi = got[k].fr()
            if not (lo <= ev[k] <= hi):
                bad.append((i, k))
            worst = max(worst, hi - lo)
    rep.check("symbolic", not bad, "24 exact points: sympy 4a^2 P(-x) and its three partials inside the code's "
              "enclosures; bad %s; widest enclosure %s" % (bad[:4], dec(worst)))


def check_planted(rep):
    for model in (Plant1, Plant2):
        for g in GHI_TABLE:
            r = bnb(ObjRatio(model, ghi=g))
            truth = 15 + g
            rep.check("planted_ratio_%s_g%s" % (model.name, dec(g)),
                      r["ok"] and r["L"] <= truth <= r["U"],
                      "truth %s in [%s, %s], U/L %s, cells %d" % (dec(truth), dec(r["L"], 9), dec(r["U"], 9),
                                                                  dec(r["U"] / r["L"], 5) if r["L"] else "-", r["cells"]))
        r = bnb(ObjRatio(model, ghi=None, B=KZ_B))
        rep.check("planted_affine_%s" % model.name, r["ok"] and r["L"] <= 15 <= r["U"],
                  "truth 15 in [%s, %s], cells %d" % (dec(r["L"], 9), dec(r["U"], 9), r["cells"]))
        r = bnb(ObjKg(model))
        rep.check("planted_kg_%s" % model.name, r["ok"] and r["L"] <= Fr(9, 2) <= r["U"],
                  "truth 4.5 in [%s, %s], cells %d" % (dec(r["L"], 9), dec(r["U"], 9), r["cells"]))


def check_planted_newton(rep):
    miss, wid = 0, Fr(0)
    for th, u, om in ((Fr(1, 2), Fr(1, 1000), Fr(1, 2)), (Fr(1, 100), Fr(1, 500), Fr(2, 7)),
                      (Fr(99, 100), Fr(1, 3000), Fr(4, 9))):
        for model in (Plant1, Plant2):
            X = newton(model, pt_iv(th), pt_iv(u), pt_iv(om))
            want = -2 * th - (1 - 2 * th) * om
            if X is None or not (X.fr()[0] <= want <= X.fr()[1]):
                miss += 1
            else:
                wid = max(wid, X.fr()[1] - X.fr()[0])
    rep.check("planted_root", miss == 0 and wid < Fr(1, 10 ** 20), "six planted roots inside, widest %s" % dec(wid))
    got1 = [newton(Neg1, pt_iv(Fr(1, 2)), pt_iv(Fr(1, 1000)), pt_iv(Fr(1, 2))),
            newton(Neg1, mk(Fr(1, 4), Fr(3, 4)), mk(Fr(1, 2000), Fr(1, 1000)), mk(Fr(2, 5), Fr(3, 5)))]
    rep.check("planted_noroot", all(x is None for x in got1),
              "root at 16/5 outside [-77/25, 77/25]: Newton returned %s" % got1)
    got2 = [newton(Neg2, pt_iv(Fr(1, 2)), pt_iv(Fr(1, 1000)), pt_iv(Fr(1, 2))),
            newton(Neg2, pt_iv(Fr(1, 10)), pt_iv(Fr(1, 500)), pt_iv(Fr(2, 7)))]
    rep.check("planted_double", all(x is None for x in got2), "double root: Newton returned %s" % got2)


def check_mp_root(rep):
    mpm = mp_mod()
    rng = random.Random(4182)
    bad, nid = [], 0
    worst = Fr(0)
    for _ in range(150):
        z, th, u = rand_point(rng)
        zeta, sigma, g = point(z, th, u)
        r = cell_eval(Real, pt_iv(z), pt_iv(th), pt_iv(u))
        if r is None:
            bad.append(("newton", dec(z), dec(th), dec(u)))
            continue
        X = r[3]
        try:
            es = mp_roots_e(mpm, to_mp(mpm, zeta), to_mp(mpm, sigma), to_mp(mpm, g))
        except Exception:
            nid += 1
            continue
        lim = to_mp(mpm, EB * u)
        small = [x for x in es if abs(mpm.im(x)) < mpm.mpf(10) ** (-40) and abs(mpm.re(x)) <= lim]
        if len(small) != 1:
            nid += 1
            continue
        ev = mpm.re(small[0]) / to_mp(mpm, u)
        lo, hi = X.fr()
        tol = Fr(1, 10 ** 22)
        if not (lo - tol <= Fr(mpm.nstr(ev, 40)) <= hi + tol):
            bad.append((dec(z), dec(th), dec(u)))
        worst = max(worst, hi - lo)
    rep.check("mp_root", not bad and nid == 0,
              "150 points: the unique root of P with |e| <= 77u/25 (polyroots, no start value) is in the Newton "
              "enclosure; bad %d %s, not unique %d, widest enclosure %s" % (len(bad), bad[:2], nid, dec(worst)))


def check_mp_deriv(rep):
    mpm = mp_mod()
    rng = random.Random(4183)
    h = mpm.mpf(10) ** (-25)
    bad = []
    worst = Fr(0)
    tol = Fr(1, 10 ** 20)
    for _ in range(120):
        z, th, u = rand_point(rng)
        zeta, sigma, g = point(z, th, u)
        r = cell_eval(Real, pt_iv(z), pt_iv(th), pt_iv(u))
        y, d, eb, X = r
        zz, ss, gg = to_mp(mpm, zeta), to_mp(mpm, sigma), to_mp(mpm, g)
        fz = Fr(mpm.nstr(mpm.diff(lambda t: mp_f(mpm, t, ss, gg), zz, h=h), 40))
        fg = Fr(mpm.nstr(mpm.diff(lambda t: mp_f(mpm, zz, ss, t), gg, h=h * max(gg, 1)), 40))
        alo, ahi = (-pt_iv(z) + d * pt_iv(u)).fr()                       # f_zeta = -zeta + D
        blo, bhi = (pt_iv(sigma) * y.sq() * Fr(1, 2) * eb).fr()          # f_g = sigma (y^2/2) e_b
        if not (alo - tol * max(1, abs(fz)) <= fz <= ahi + tol * max(1, abs(fz))):
            bad.append(("fz", dec(z), dec(th), dec(u), dec(fz), dec(alo), dec(ahi)))
        if not (blo - tol * max(1, abs(fg)) <= fg <= bhi + tol * max(1, abs(fg))):
            bad.append(("fg", dec(z), dec(th), dec(u), dec(fg), dec(blo), dec(bhi)))
        worst = max(worst, ahi - alo, bhi - blo)
    rep.check("mp_deriv", not bad, "120 points: f_zeta = -zeta + D and f_g = sigma (y^2/2) e_b inside "
              "mpmath.diff of f built from the cubic (h 1e-25); bad %d %s; widest enclosure %s"
              % (len(bad), bad[:2], dec(worst)))


def mp_ratio(mpm, z, th, u, h):
    zeta, sigma, g = point(z, th, u)
    zz, ss, gg = to_mp(mpm, zeta), to_mp(mpm, sigma), to_mp(mpm, g)
    fz = mpm.diff(lambda t: mp_f(mpm, t, ss, gg), zz, h=h)
    return abs(fz) / (abs(zz) + ss)


def sample_kzeta(mpm, ghi, n=100):
    """Independent maximum over sample points of |f_zeta|/(|zeta| + sigma) at theta in [1/(1+ghi), 1]: corners and
    random points; f_zeta by mpmath.diff of f built from the cubic."""
    rng = random.Random(4184)
    h = mpm.mpf(10) ** (-25)
    thmin = 1 / (1 + Fr(ghi))
    best = mpm.mpf(0)
    for zc in (Fr(0), Fr(1, 1000), Fr(-1, 1000)):
        for tc in (thmin, (thmin + 1) / 2, 1 - Fr(1, 10 ** 9)):
            for uc in (UMAX, Fr(1, 100000), Fr(1, 10 ** 9)):
                best = max(best, mp_ratio(mpm, zc, tc, uc, h))
    for _ in range(n):
        z, th, u = rand_point(rng)
        best = max(best, mp_ratio(mpm, z, thmin + th * (1 - thmin), u, h))
    return Fr(mpm.nstr(best, 30))


def check_kzeta_aff(rep):
    r = bnb(ObjRatio(Real, ghi=None, B=KZ_B))
    A = decl_A()
    ok = r["ok"] and r["U"] <= A and A <= FACTOR_AFF * r["L"]
    rep.check("kzeta_affine", ok, "sup over g of [ratio - B g] in [%s, %s] with B = %s, declared A = %s, cells %d"
              % (dec(r["L"], 9), dec(r["U"], 9), KZ_B, dec(A), r["cells"]))
    rep.rows.append(("k_zeta(g_hi) - B g_hi, all g_hi", "A = %s (B = %s)" % (dec(A), KZ_B),
                     "[%s, %s]" % (dec(r["L"], 8), dec(r["U"], 8)), "-", r["cells"],
                     "sup_g [ratio - B g] <= A; cells with theta = 0 via |d| <= B (1 - theta_hi)"))


def check_kzeta(rep):
    mpm = mp_mod()
    for g in GHI_TABLE:
        r = bnb(ObjRatio(Real, ghi=g))
        S = sample_kzeta(mpm, g)
        decl = decl_kz(g)
        # decl is certified by the affine run; here it must not contradict the per-g enclosure and the sample
        ok = (r["ok"] and r["L"] <= r["U"] and r["L"] <= decl and S <= decl and S <= r["U"]
              and r["U"] <= FACTOR_MP * S and decl <= FACTOR_AFF * r["L"])
        rep.check("kzeta_g%s" % dec(g), ok, "g_hi %s: enclosure [%s, %s], sampled max (mpmath) %s, declared %s, "
                  "cells %d" % (dec(g), dec(r["L"], 9), dec(r["U"], 9), dec(S, 9), dec(decl, 9), r["cells"]))
        rep.rows.append(("k_zeta(g_hi = %s)" % dec(g), dec(decl, 8), "[%s, %s]" % (dec(r["L"], 8), dec(r["U"], 8)),
                         dec(S, 8), r["cells"], "sup |f_zeta|/(|zeta| + sigma) over |zeta| <= 1/2, u <= 1/500, g <= g_hi"))


def sample_kg(mpm, n=100):
    rng = random.Random(4185)
    h = mpm.mpf(10) ** (-25)
    best = mpm.mpf(0)

    def val(z, th, u):
        zeta, sigma, g = point(z, th, u)
        zz, ss, gg = to_mp(mpm, zeta), to_mp(mpm, sigma), to_mp(mpm, g)
        fg = mpm.diff(lambda t: mp_f(mpm, zz, ss, t), gg, h=h * max(gg, mpm.mpf(1)))
        return abs(fg) / ss

    for zc in (Fr(1, 2), Fr(2, 5), Fr(0), Fr(-1, 2)):
        for tc in (Fr(1, 10 ** 6), Fr(1, 1000), Fr(1, 2), 1 - Fr(1, 10 ** 9)):
            for uc in (UMAX, Fr(1, 10 ** 4)):
                best = max(best, val(zc, tc, uc))
    for _ in range(n):
        z, th, u = rand_point(rng)
        best = max(best, val(z, th, u))
    return Fr(mpm.nstr(best, 30))


def check_kg(rep):
    mpm = mp_mod()
    r = bnb(ObjKg(Real))
    S = sample_kg(mpm)
    decl = decl_kg()
    ok = (r["ok"] and r["L"] <= r["U"] and r["U"] <= decl and decl <= FACTOR * r["L"] and S <= r["U"]
          and r["U"] <= FACTOR_MP * S)
    rep.check("kg", ok, "k_g enclosure [%s, %s], sampled max (mpmath) %s, declared %s, cells %d"
              % (dec(r["L"], 9), dec(r["U"], 9), dec(S, 9), dec(decl, 9), r["cells"]))
    rep.rows.append(("k_g", dec(decl, 8), "[%s, %s]" % (dec(r["L"], 8), dec(r["U"], 8)), dec(S, 8), r["cells"],
                     "sup (y^2/2)|e_b| = |f_g|/sigma over |zeta| <= 1/2, u <= 1/500, all g"))


def check_class(rep):
    """Numerical evidence: integrations of (1) in Theorem A's class against |z| <= k1 (1 + t) and inequality (8)."""
    starts = [(45, [0.3, 0.6, 0.99]), (381, [3.0, 8.0, 11.99])]
    worst_z, worst_8, nchk, worst_fz = 0.0, 0.0, 0, 0.0
    bad, bad_fz = [], []
    for eta0, Gs in starts:
        runs = []
        for G0 in Gs:
            for z0 in (-0.25, 0.0, 0.25):
                runs.append(integrate(eta0, G0, z0, 12.0, 1 / 100))
        f = max(math.exp(r[-1][1] + 9 / 4 * math.exp(-2 * r[-1][0])) for r in runs)
        cc = class_constants(Fr(f), eta0)
        k1, kp, kpp = float(cc["k1"]), float(cc["kp"]), float(cc["kpp"])
        for r in runs:
            for t, lg, ze in r:
                ratio = abs(ze * math.exp(2 * t)) / (k1 * (1 + t))
                worst_z = max(worst_z, ratio)
                if ratio > 1:
                    bad.append(("z", eta0, round(t, 2)))
            kzf = float(cc["kz"])
            for t, lg, ze in r[::5]:
                sg = math.exp(-2 * t)
                gg = math.exp(2 * lg)
                hh = 1e-6 * max(abs(ze), sg)
                fz = (f_float(ze + hh, sg, gg) - f_float(ze - hh, sg, gg)) / (2 * hh)
                rr = abs(fz) / (kzf * (abs(ze) + sg))
                worst_fz = max(worst_fz, rr)
                if rr > 1:
                    bad_fz.append((eta0, round(t, 2)))
        for i in range(len(runs)):
            for j in range(i):
                for (t, lg1, z1), (_, lg2, z2) in zip(runs[i][::10], runs[j][::10]):
                    sg = math.exp(-2 * t)
                    xi = (z1 - z2) / sg
                    lam = lg1 - lg2
                    dxi = (f_float(z1, sg, math.exp(2 * lg1)) - f_float(z2, sg, math.exp(2 * lg2))) / sg
                    rhs = kp * sg * (1 + t) * abs(xi) + kpp * abs(lam)
                    if rhs > 1e-9:
                        worst_8 = max(worst_8, abs(dxi) / rhs)
                        nchk += 1
                        if abs(dxi) > rhs:
                            bad.append(("8", eta0, round(t, 2)))
    rep.check("class_numeric", not bad, "36 integrations (eta0 45 and 381): max |z|/(k1 (1+t)) = %.4g; (8) at %d "
              "points: max |xi'|/(k' sigma (1+t)|xi| + k''|lam|) = %.4g; bad %s" % (worst_z, nchk, worst_8, bad[:3]))
    rep.check("class_fz", not bad_fz, "same integrations: max |f_zeta|/(k_zeta (|zeta| + sigma)) = %.4g along the "
              "trajectories (central difference of f, relative step 1e-6); bad %s" % (worst_fz, bad_fz[:3]))


def check_contraction(rep):
    mpm = mp_mod()
    worst = Fr(0)
    for eta, kp, kpp in ((50, Fr(100), Fr(3)), (1000, Fr(7, 2), Fr(10 ** 6)), (123456, Fr(10 ** 5), Fr(1, 10)),
                         (7, Fr(1, 3), Fr(10 ** 4))):
        t = mpm.log(eta)
        s = lambda x: mpm.e ** (-2 * x)
        q1 = mpm.quad(lambda x: s(x) * (1 + x), [t, t + 10, mpm.inf])
        q2 = mpm.quad(lambda x: s(x) ** 2 / 4, [t, t + 10, mpm.inf])
        qv = to_mp(mpm, kp) * q1 + to_mp(mpm, kpp) * q2
        cv = eps_of(kp, kpp, eta, t_hi=ln_bounds(eta)[1])
        worst = max(worst, abs(Fr(mpm.nstr(qv, 30)) - cv) / cv)
    rep.check("eps_quad", worst < Fr(1, 10 ** 12), "eps(t) = k' sigma (2t+3)/4 + k'' sigma^2/16 against mpmath.quad of "
              "k' int sigma(1+s) ds + k'' int sigma^2/4 ds at four t: worst relative difference %s" % dec(worst))
    allok, pinned = True, True
    for i, (f, C, eta0) in enumerate(CASES):
        cc = class_constants(f, eta0)
        e0 = eps_of(cc["kp"], cc["kpp"], eta0)
        e1 = first_eta(cc["kp"], cc["kpp"], eta0)
        ee = eps_of(cc["kp"], cc["kpp"], e1)
        below = eps_of(cc["kp"], cc["kpp"], e1 - 1) if e1 > eta0 else None
        grid = sorted(set([e1 + k for k in (0, 1, 10, 100, 1000)] + [e1 * m for m in (2, 10, 1000)]))
        mono = all(eps_of(cc["kp"], cc["kpp"], a) >= eps_of(cc["kp"], cc["kpp"], b) for a, b in zip(grid, grid[1:]))
        ok = cc["box_ok"] and ee <= TARGET and (below is None or below > TARGET) and mono
        allok = allok and ok
        dd = ETA1_DECL[i]
        pinned = pinned and dd > 0 and Fr(98, 100) * dd <= e1 <= Fr(102, 100) * dd
        rep.say("  F_inf %-7s C %-10s eta0 %-8d g_hi %-8s k_zeta %-9s k_g %s k1 %-10s k' %-10s k'' %-9s eps(eta0) %-9s "
                "eta1 %-8d (declared %d) eps(eta1) %s" % (dec(f), C, eta0, dec(cc["ghi"], 4), dec(cc["kz"], 5),
                                                          dec(cc["kg"], 4), dec(cc["k1"], 5), dec(cc["kp"], 5),
                                                          dec(cc["kpp"], 5), dec(e0, 4), e1, dd, dec(ee, 4)))
        rep.rows.append(("case F_inf=%s C=%s eta0=%d" % (dec(f), C, eta0), "k'=%s k''=%s" % (dec(cc["kp"], 5), dec(cc["kpp"], 5)),
                         "eps(eta0)=%s, eta1=%d" % (dec(e0, 4), e1), "-", "-",
                         "eps(t) <= 1/2 on t >= ln %d (eps(eta1) = %s); from the declared k_zeta, k_g, k1" % (e1, dec(ee, 4))))
    rep.check("contraction", allok, "8 cases of the eta_R table: sigma0 (1 + F^2) <= 1/1000 and u_bar <= 1/500, "
              "eps(eta1) <= 1/2 < eps(eta1 - 1) for the least integer eta1 >= eta0, eps decreasing on a grid beyond")
    rep.check("contraction_pin", pinned, "eta1 within 2 % of the declared value in all 8 cases (pins the table of record)")


# ---------------------------------------------------------------------------------------------------------------
# controls
# ---------------------------------------------------------------------------------------------------------------
# mutation -> (groups to run, prefixes of the checks that must FAIL)
DECLARED = {
    "iv-nearest": (["iv_fuzz"], ["iv_fuzz"]),
    "phi-sign": (["symbolic", "mp_root"], ["symbolic", "mp_root"]),
    "deriv-sign": (["mp_deriv"], ["mp_deriv"]),
    "newton-nocheck": (["planted_newton"], ["planted_noroot"]),
    "newton-midderiv": (["planted_newton"], ["planted_root"]),
    "newton-nozero": (["planted_newton"], ["planted_double"]),
    "bnb-drop": (["planted"], ["planted_ratio", "planted_affine"]),
    "halve-kz": (["kzeta_aff", "kzeta", "contraction", "class_numeric"],
                 ["kzeta_affine", "kzeta_g", "contraction_pin", "class_fz"]),
    "halve-kg": (["kg", "class_numeric"], ["kg", "class_numeric"]),
    "halve-k1": (["contraction", "class_numeric"], ["contraction_pin", "class_numeric"]),
    "eps-t1": (["contraction"], ["eps_quad", "contraction_pin"]),
    "eps-drop2": (["contraction"], ["eps_quad"]),
}
ALL_MUTS = ["iv-nearest", "phi-sign", "deriv-sign", "newton-nocheck", "newton-midderiv", "newton-nozero", "bnb-drop", "halve-kz",
            "halve-kg", "halve-k1", "eps-t1", "eps-drop2"]
CHECKS = ["iv_fuzz", "symbolic", "planted", "planted_newton", "mp_root", "mp_deriv", "kzeta_aff", "kzeta", "kg", "class_numeric",
          "contraction"]


def run_controls():
    base = [sys.executable, "-I", os.path.abspath(__file__)]
    union = sorted(set(g for gs, _ in DECLARED.values() for g in gs))
    r = subprocess.run(base + ["--only=" + ",".join(union)], capture_output=True, text=True)
    nfail = [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL ")]
    print("nominal run of groups %s: exit %d, %s" % (",".join(union), r.returncode, nfail or "all PASS"), flush=True)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        return 1
    bad = []
    for m, (groups, prefixes) in DECLARED.items():
        r = subprocess.run(base + ["--mutate=" + m, "--only=" + ",".join(groups)], capture_output=True, text=True)
        failed = [ln.split()[1] for ln in r.stdout.splitlines() if ln.startswith("FAIL ")]
        fired = r.returncode == 1 and all(any(f.startswith(p) for f in failed) for p in prefixes)
        print("%s %-16s groups %-26s must fail %-34s failed %s" % ("FIRED " if fired else "MISSED", m, ",".join(groups),
                                                                  ",".join(prefixes), ",".join(failed) or "-"), flush=True)
        if not fired:
            bad.append(m)
    print("controls: %d mutations, %d missed: %s" % (len(DECLARED), len(bad), bad))
    return 1 if bad else 0


def print_table(rows):
    print("\nTABLE  constant | declared bound | enclosure [rigorous point lower bound, certified upper bound] | "
          "sampled maximum (mpmath) | cells | what the code proves")
    for r in rows:
        print("  " + " | ".join(str(x) for x in r))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--only", default=None, help="comma list of checks to run: %s" % ",".join(CHECKS))
    ap.add_argument("--controls", action="store_true")
    args = ap.parse_args()
    if args.controls:
        sys.exit(run_controls())
    if args.mutate:
        for m in args.mutate.split(","):
            if m not in ALL_MUTS:
                sys.exit("unknown mutation %s" % m)
            MUT.add(m)
    rep = Report()
    rep.say("conical_params_constants.py sha256 %s" % hashlib.sha256(open(__file__, "rb").read()).hexdigest()[:16])
    rep.say("mutations: %s" % (sorted(MUT) or "none"))
    rep.say("bars: FACTOR %s, FACTOR_MP %s, FACTOR_AFF %s, TARGET %s; declared A %s, B %s, k_g %s; box |zeta| <= %s, "
            "u <= %s, |eps| <= %s" % (FACTOR, FACTOR_MP, FACTOR_AFF, TARGET, KZ_A, KZ_B, KG, ZMAX, UMAX, EB))
    only = set(args.only.split(",")) if args.only else None
    for name, fn in (("iv_fuzz", check_iv_fuzz), ("symbolic", check_symbolic), ("planted", check_planted),
                     ("planted_newton", check_planted_newton),
                     ("mp_root", check_mp_root), ("mp_deriv", check_mp_deriv), ("kzeta_aff", check_kzeta_aff),
                     ("kzeta", check_kzeta),
                     ("kg", check_kg), ("class_numeric", check_class), ("contraction", check_contraction)):
        if only is None or name in only:
            t0 = time.time()
            fn(rep)
            rep.say("  [%s: %.1f s]" % (name, time.time() - t0))
    if rep.rows:
        print_table(rep.rows)
    fails = rep.failed()
    rep.say("checks: %d run, %d failed: %s" % (len(rep.results), len(fails), fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
