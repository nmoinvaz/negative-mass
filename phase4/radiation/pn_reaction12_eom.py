"""Typed 3.5PN general-frame equations of motion, energy and CM relations as numeric functions.

Everything is converted from the arXiv TeX by pn_reaction12_tex.py. This module only assembles the
sympy expressions into mpmath callables, adds the 1<->2 relabelling, and applies named mutations
that each break one coefficient (used by the --mutate= option of every check).
"""
import functools

import mpmath as mp
import sympy as sp

import pn_reaction12_tex as T

S = sp.Symbol
G, m1, m2, r, nv1, nv2, v1sq, v2sq, v1v2, c, rp0 = (S(x) for x in
                                                      "G m1 m2 r nv1 nv2 v1sq v2sq v1v2 c rp0".split())
GEN_ARGS = (G, m1, m2, r, nv1, nv2, v1sq, v2sq, v1v2, c, rp0)
# CM symbols
m, nu, Delta, rd, v2, rpp0 = (S(x) for x in "m nu Delta rd v2 rpp0".split())
CM_ARGS = (G, m, r, nu, rd, v2, c, rp0, rpp0)

MUTATIONS = ("acc1pn", "acc25", "acc35", "acc35_tiny", "acc35b", "cmq", "cmA35", "drop_repair", "energy1pn",
             "cmB25", "cmB35", "cmB1pn", "cmA2", "cmP2", "energy2pn", "acc35_10pct", "acc25v", "energy_v")


def _lam(args, expr):
    return sp.lambdify(args, expr, modules="mpmath", cse=True)


def swap_args(A):
    """Coefficient of body 2: relabel 1<->2 (n21 = -n12 handled by the caller's sign)."""
    return T.swap_labels(A)


@functools.lru_cache(maxsize=None)
def typed(mutation=None, version="v2"):
    """Dict of sympy expressions: A1, B1 (a_1 = A1 n12 + B1 v12), E, and the CM P, Q, A, B."""
    A1, B1, repaired = T.acc_final(version + "_acc3PN")
    E = sp.expand(T.energy_expr(version + "_en3PN").subs({S("rp1"): rp0, S("rp2"): rp0}))
    P, Q, Acm, Bcm = T.cm_final("v2")
    if mutation == "acc1pn":
        A1 = A1 + G**2 * m1 * m2 / (c**2 * r**3)
    elif mutation == "acc25":
        A1 = A1 + G**3 * m1 * m2**2 * (nv1 - nv2) / (15 * c**5 * r**4)
    elif mutation == "acc35":
        # doubles the 3992/105 coefficient; a 1/105 change (acc35_tiny) is below P1's resolution
        A1 = A1 + sp.Rational(3992, 105) * G**4 * m1**3 * m2 * nv1 / (c**7 * r**5)
    elif mutation == "acc35_tiny":
        A1 = A1 + G**4 * m1**3 * m2 * nv1 / (105 * c**7 * r**5)
    elif mutation == "acc35b":
        # a v-dependent 3.5PN coefficient of v12 (G^3 m1^2 m2 / r^4, v1sq) scaled by 1.5
        B1 = B1 + sp.Rational(1, 2) * (-sp.Rational(132, 35)) * G**3 * m1**2 * m2 * v1sq / (c**7 * r**4)
    elif mutation == "cmq":
        Q = Q + G * m * v2 / (5 * c**5)
    elif mutation == "cmA35":
        Acm = Acm + G * m * rd * nu * v2**2 / (35 * c**7 * r)
    elif mutation == "drop_repair":
        B1 = B1 - sp.Rational(6224, 105) * G**4 * m1**2 * m2**2 / (c**7 * r**5) \
            + sp.Rational(6224, 105) * G**4 * m1**2 * m2**2 / (c**7 * r**6)
    elif mutation == "acc35_10pct":
        # sensitivity probe: +10 % of the 3992/105 coefficient
        A1 = A1 + sp.Rational(3992, 1050) * G**4 * m1**3 * m2 * nv1 / (c**7 * r**5)
    elif mutation == "cmB25":
        Bcm = Bcm + G * m * nu * v2 / (10 * c**5 * r)
    elif mutation == "cmB35":
        Bcm = Bcm + G**3 * m**3 * nu / (c**7 * r**3)
    elif mutation == "cmB1pn":
        # the 1PN coefficient of r-dot in B enters the circular reaction at 3.5PN through r-dot ~ c^-5
        Bcm = Bcm + rd / c**2
    elif mutation == "cmA2":
        Acm = Acm + G**2 * m**2 * nu / (c**4 * r**2)
    elif mutation == "cmP2":
        P = P + G**2 * m**2 * nu / (c**4 * r**2)
    elif mutation == "acc25v":
        # a v12-directed 2.5PN term; unlike acc25 it does work on a circular orbit
        B1 = B1 + G**3 * m1**2 * m2 / (10 * c**5 * r**4)
    elif mutation == "energy_v":
        # a velocity-dependent 1PN energy term; the power on a circular orbit is d E/d v . a_reac
        E = E + G * m1 * m2 * v1sq / (4 * c**2 * r)
    elif mutation == "energy2pn":
        E = E + G**3 * m1 * m2 * (m1 + m2) ** 2 / (c**4 * r**3)
    elif mutation == "energy1pn":
        E = E + G**2 * m1 * m2 * (m1 + m2) / (2 * c**2 * r**2)
    elif mutation is not None:
        raise SystemExit(f"unknown mutation {mutation}")
    return dict(A1=A1, B1=B1, E=E, P=P, Q=Q, Acm=Acm, Bcm=Bcm, repaired=repaired)


class Numeric:
    """mpmath callables for one (possibly mutated) set of typed expressions."""

    def __init__(self, mutation=None):
        t = typed(mutation)
        self.t = t
        self.A1 = _lam(GEN_ARGS, t["A1"])
        self.B1 = _lam(GEN_ARGS, t["B1"])
        # body 2 is body 1 with 1<->2, n21 = -n12, v21 = -v12
        self.A2 = _lam(GEN_ARGS, -T.swap_labels(t["A1"]))
        self.B2 = _lam(GEN_ARGS, -T.swap_labels(t["B1"]))
        self.E = _lam(GEN_ARGS, t["E"])
        self.dE = [_lam(GEN_ARGS, sp.diff(t["E"], q)) for q in (r, nv1, nv2, v1sq, v2sq, v1v2)]
        self.P = _lam(CM_ARGS, t["P"])
        self.Q = _lam(CM_ARGS, t["Q"])
        self.Acm = _lam(CM_ARGS, t["Acm"])
        self.Bcm = _lam(CM_ARGS, t["Bcm"])
        self.dP = [_lam(CM_ARGS, sp.diff(t["P"], q)) for q in (r, rd, v2)]
        self.dQ = [_lam(CM_ARGS, sp.diff(t["Q"], q)) for q in (r, rd, v2)]


# ---------------------------------------------------------------------------------------------
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(*vs):
    return [sum(x) for x in zip(*vs)]


def scal(s, a):
    return [s * x for x in a]


def cm_state(N, G_, ma, mb, x, v, c_=1, rp0_=1):
    """General-frame velocities of bodies 1, 2 from the CM relations, and the CM acceleration.

    x, v: relative position and velocity (lists of 3 mp numbers). Returns (v1, v2, a_cm).
    """
    M = ma + mb
    nu_ = ma * mb / M**2
    D = (ma - mb) / M
    X1, X2 = ma / M, mb / M
    r_ = mp.sqrt(dot(x, x))
    n = scal(1 / r_, x)
    rd_ = dot(n, v)
    v2_ = dot(v, v)
    args = (G_, M, r_, nu_, rd_, v2_, c_, rp0_, rp0_)
    Ac, Bc = N.Acm(*args), N.Bcm(*args)
    a = add(scal(-G_ * M / r_**2 * (1 + Ac), n), scal(-G_ * M / r_**2 * Bc, v))
    rdd = (v2_ + dot(x, a)) / r_ - rd_**2 / r_
    v2dot = 2 * dot(v, a)
    P_, Q_ = N.P(*args), N.Q(*args)
    Pd = sum(f(*args) * d for f, d in zip(N.dP, (rd_, rdd, v2dot)))
    Qd = sum(f(*args) * d for f, d in zip(N.dQ, (rd_, rdd, v2dot)))
    common = add(scal(nu_ * D * Pd, x), scal(nu_ * D * Qd, v), scal(nu_ * D * Q_, a))
    v1 = add(scal(X2 + nu_ * D * P_, v), common)
    v2v = add(scal(-X1 + nu_ * D * P_, v), common)
    return v1, v2v, a


def general_acc(N, G_, ma, mb, x, v1, v2v, c_=1, rp0_=1):
    """Typed (203) accelerations of bodies 1 and 2 from the relative position and velocities."""
    r_ = mp.sqrt(dot(x, x))
    n = scal(1 / r_, x)
    v12 = add(v1, scal(-1, v2v))
    args = (G_, ma, mb, r_, dot(n, v1), dot(n, v2v), dot(v1, v1), dot(v2v, v2v), dot(v1, v2v), c_, rp0_)
    a1 = add(scal(N.A1(*args), n), scal(N.B1(*args), v12))
    a2 = add(scal(N.A2(*args), n), scal(N.B2(*args), v12))
    return a1, a2, args


def energy_rate(N, G_, ma, mb, x, v1, v2v, a1, a2, args):
    """dE/dt of the typed energy along the given accelerations (chain rule on its six scalars)."""
    r_ = args[3]
    n = scal(1 / r_, x)
    v12 = add(v1, scal(-1, v2v))
    nv12 = dot(n, v12)
    dr = nv12
    dnv1 = dot(n, a1) + (dot(v12, v1) - nv12 * dot(n, v1)) / r_
    dnv2 = dot(n, a2) + (dot(v12, v2v) - nv12 * dot(n, v2v)) / r_
    dv1sq = 2 * dot(v1, a1)
    dv2sq = 2 * dot(v2v, a2)
    dv1v2 = dot(a1, v2v) + dot(v1, a2)
    return sum(f(*args) * d for f, d in zip(N.dE, (dr, dnv1, dnv2, dv1sq, dv2sq, dv1v2)))
