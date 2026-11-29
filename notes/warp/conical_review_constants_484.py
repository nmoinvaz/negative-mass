#!/usr/bin/env python3
"""Independent second implementation of the interval constants of #168 and #180 (#484).

Constants: Lemma 1 / M4 (shape), Lemma 2 / M5 (ehat), Theorem A's chain / M6, Regime B / M13, small branch / M14, huge branch / M15
(conical_attraction.md) and Lemma 4's E_bound (conical_params.md). Own branch and bound over mpmath.iv (50 digits, outward rounding);
imports nothing of conical_attraction.py, conical_params.py or ind168.py. Every claim gets a certified bound U (largest leaf upper
end) and a rigorous point value L (interval evaluation at a cell midpoint): L <= sup <= U. Verdict PROVED if U <= stated,
REFUTED if L > stated. Hand values are those of conical_review_constants.md section 5.1 (written before this file existed).

Usage (from notes/warp, python -I):
    python -I conical_review_constants_484.py                  all checks
    python -I conical_review_constants_484.py --only=a,b       a subset
    python -I conical_review_constants_484.py --mutate=NAME    one mutation (the declared checks must fail)
    python -I conical_review_constants_484.py --controls       nominal, then every mutation
"""
import argparse
import heapq
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
from mpmath import iv

mp.mp.dps = 50
iv.dps = 50

MUT = ""


def mut(name):
    return MUT == name


SLACK = mp.mpf(10) ** -40


def ivf(x):
    x = Fr(x)
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def lo_of(x):
    return mp.mpf(ivf(x).a)


def hi_of(x):
    return mp.mpf(ivf(x).b)


# ---------------------------------------------------------------------------------------------------------------------
# branch and bound for sup f over a box, with a target
def bnb(fn, box, target=None, tol=Fr(1, 10**6), maxcells=40000):
    """box: {name: (lo, hi)} exact rationals. fn: dict of intervals -> interval. Returns dict(U, L, verdict, cells, witness).
    Every cell keeps an interval enclosure of fn over it; U is the largest enclosure upper end over all leaves. L is the lower end
    of fn evaluated at a cell midpoint, so L <= sup fn <= U. With a target: PROVED if U <= target (rounded down), REFUTED if
    L > target (rounded up), UNDECIDED at maxcells. A cell is split along the variable whose halves give the smallest larger upper end."""
    if mut("bnb-nosplit"):
        maxcells = 1
    names = list(box)
    lo0 = {k: lo_of(v[0]) for k, v in box.items()}
    hi0 = {k: hi_of(v[1]) for k, v in box.items()}
    width0 = {k: (hi0[k] - lo0[k]) or mp.mpf(1) for k in names}
    tgt_lo = tgt_hi = None
    if target is not None:
        # SLACK: a claim that is an exact equality at a corner (kappa <= 1.002, M >= 0.798, 0.016) cannot be proved by outward
        # rounding; it is accepted when U <= stated + 1e-40 (the rounding of 50 digits is below 1e-45), and chk_hand compares the
        # exact rational value at the corner.
        tgt_lo, tgt_hi = lo_of(target) + SLACK, hi_of(target)
    tolm = mp.mpf(tol.numerator) / tol.denominator

    def ev(lo, hi):
        return mp.mpf(fn({k: iv.mpf([lo[k], hi[k]]) for k in names}).b)

    def at(m):
        return mp.mpf(fn({k: iv.mpf([m[k], m[k]]) for k in names}).a)

    def point(lo, hi, climb=False):
        """Lower end of fn at the midpoint; with climb, a greedy coordinate ascent over the cell's faces (rigorous: every value is
        the lower end of an interval evaluation at a point of the box)."""
        m = {k: (lo[k] + hi[k]) / 2 for k in names}
        best = at(m)
        if climb:
            for k in names:
                for e in (lo[k], hi[k]):
                    m2 = dict(m)
                    m2[k] = e
                    v = at(m2)
                    if v > best:
                        best, m = v, m2
        return best, m

    cnt = 0
    L, wit = point(lo0, hi0)
    heap = [(-ev(lo0, hi0), -cnt, lo0, hi0)]
    cells = 1
    while True:
        top = -heap[0][0]
        if target is not None:
            if L > tgt_hi:
                return dict(U=top, L=L, verdict="REFUTED", cells=cells, witness=wit)
            if top <= tgt_lo:
                return dict(U=top, L=L, verdict="PROVED", cells=cells, witness=wit)
        elif top - L <= tolm:
            return dict(U=top, L=L, verdict=None, cells=cells, witness=wit)
        if cells >= maxcells:
            return dict(U=top, L=L, verdict="UNDECIDED" if target is not None else None, cells=cells, witness=wit)
        _, _, lo, hi = heapq.heappop(heap)
        lp, m = point(lo, hi, climb=True)
        if lp > L:
            L, wit = lp, m
        # which variable to split: the one whose freezing at its midpoint lowers the enclosure most (it carries the overestimate);
        # a heuristic only, every cell keeps a rigorous enclosure
        cell_ub = top
        pick, pick_score = None, None
        for k in names:
            if hi[k] == lo[k]:
                continue
            fr = dict(hi)
            fr[k] = lo2k = (lo[k] + hi[k]) / 2
            frl = dict(lo)
            frl[k] = lo2k
            score = cell_ub - ev(frl, fr)
            key = (score, (hi[k] - lo[k]) / width0[k])
            if pick is None or key > pick_score:
                pick, pick_score = k, key
        if pick is None:
            return dict(U=top, L=L, verdict=None, cells=cells, witness=wit)
        k = pick
        mid = (lo[k] + hi[k]) / 2
        lo_r, hi_l = dict(lo), dict(hi)
        lo_r[k] = mid
        hi_l[k] = mid
        ub_l, ub_r = ev(lo, hi_l), ev(lo_r, hi)
        cells += 2
        kids = [(ub_l, lo, hi_l), (ub_r, lo_r, hi)]
        if mut("bnb-drop"):
            kids = [min(kids, key=lambda t: t[0])]       # drops the child with the larger upper end
        for ub, lo2, hi2 in kids:
            cnt += 1
            lp, m = point(lo2, hi2)
            if lp > L:
                L, wit = lp, m
            heapq.heappush(heap, (-ub, -cnt, lo2, hi2))     # ties: the most recent cell first (depth first along a flat ridge)


# ---------------------------------------------------------------------------------------------------------------------
# the explicit functions, written from the definitions in conical_attraction.md section 1 and Lemma 3
def kap(s, b):
    return 1 - b + s


def mu_(s, b):
    return 1 + 3 * s - b + 2 * s**2 - 6 * b * s


def cP(s):
    return 1 + 2 * s


def M_(s, b, w):
    return mu_(s, b) + (b - s) * w


def P_(x, s, b, a, w):
    x = ivf(x)
    c = cP(s)
    return -2 * a * kap(s, b) * x**3 - M_(s, b, w) * x**2 + 4 * a * c * x + c**2 - w**2


def coef_y2(f, u):
    c = 1 + 2 * u * f
    k = 1 + u * (2 * f - 1)
    return (2 * f + 2 * u * f**2 + 6 * u * f * (1 - f) + 16 * u * f * (1 - f) * (c + c**2)) / k


def coef_y1(f, u):
    return 2 * abs(1 - 2 * f) / (1 + u * (2 * f - 1))


def coef_y0(f, u):
    k = 1 + u * (2 * f - 1)
    num = 64 * u * f * (1 - f)
    if mut("m5-coef0"):
        num = 16 * u * f * (1 - f)
    return num / k


def E3(th, u, w, e):
    c1 = (1 - 2 * th)
    kk = 1 - u * c1
    t1 = 4 * th * (1 - th) * ((u * (e + 2 * th)) ** 2 - w**2) / (1 - e * u) ** 2
    t2 = c1**2 * w
    if mut("E3-sign"):
        return (t1 + t2) / kk
    return (t1 - t2) / kk


def R2f(s, b, y):
    m = mu_(s, b)
    if mut("m13-R2-nomu"):
        m = 1
    return abs((b - s) + y * m / 2) / kap(s, b)


def R1sq(s, b, a, y):
    return (a * y) ** 2 * (2 * cP(s) / kap(s, b))


def R0cu(s, b, a, y):
    return a**2 * abs(y) * abs(4 - cP(s) ** 2 * y**2) / (2 * kap(s, b))


def Lf(y, s, u):
    al, be = Fr(51, 25), Fr(181, 50)
    t = s * y
    if mut("m15-L-nosigma"):
        t = 0
    return (4 - y) / 2 - t - (u / 2) * (ivf(al) * y + ivf(be))


def Uf(y, u):
    al, be = Fr(51, 25), Fr(181, 50)
    return (4 - y) / 2 + (u / 2) * (ivf(al) * y + ivf(be))


# ---------------------------------------------------------------------------------------------------------------------
# claims: (id, group, description, kind, fn, box, stated, hand, exact)
U500, A1000 = Fr(1, 500), Fr(1, 1000)
CUBE = dict(s=(0, U500), b=(0, U500), a=(0, A1000), w=(-100, 100))
CUBE_E = dict(s=(0, U500), b=(0, U500), a=(0, A1000), w=(Fr(-1, 2), Fr(1, 2)))
SIMPLEX = dict(f=(0, 1), u=(0, U500))
RB = dict(s=(0, U500), b=(0, U500), a=(0, A1000), y=(Fr(-1, 50), Fr(1, 50)))
H_C = (1 + 2 * U500)

# hand values (section 5.1 of conical_review_constants.md); exact where noted
mu_corner = lambda s, b: 1 + 3 * s - b + 2 * s**2 - 6 * b * s
HAND = {
    "m4_kappa_hi": Fr(501, 500), "m4_kappa_lo": Fr(499, 500), "m4_mu": Fr(499, 500), "m4_c_hi": Fr(1, 1) + 2 * U500,
    "m4_M": Fr(399, 500), "m4_A": Fr(99, 500), "m4_B": Fr(-299, 500),
    "m4_P2": None, "m4_Pm2": None, "m4_Pp2": Fr(-3192, 1000),
    "m4_D": 1 + 4 * U500 + 4 * U500**2 + 16 * A1000 * (1 + U500) + 8 * A1000 * (1 + 2 * U500),
    "m4_E0": Fr(3, 4), "m4_Ep": Fr(1, 2), "m4_Em": Fr(1, 2) - Fr(7, 4) * A1000,
    "m5_c2": Fr(2), "m5_c1": Fr(1000, 499), "m5_c0": None,
    "m13_R2": None, "m13_R1": None, "m13_R0": None,
    "m14": Fr(16, 1000), "m15_a": None, "m15_b": None, "m15_c": None,
    "eb_neg": Fr(2000, 3493),
}
# the exact hand sups of P(+-2) (note section 5.1): at s = 0, b = 1/500, w = -2(b - s) (and a = 1/1000 for P(-2)):
# P(2) <= -3 + 4b + 4b^2, P(-2) <= -3 + 4b + 4b^2 + a (16 kappa - 8 c)
HAND["m4_P2"] = -3 + 4 * U500 + 4 * U500**2
HAND["m4_Pm2"] = -3 + 4 * U500 + 4 * U500**2 + A1000 * (16 * (1 - U500) - 8)
mu_hi = mu_corner(U500, 0)
HAND["m13_R2"] = (U500 + Fr(1, 100) * mu_hi) / (1 + U500)
HAND["m13_R0"] = (A1000**2 * Fr(1, 50) * (4 - Fr(1, 2500)) / (2 * (1 - U500)))      # R0^3 (cube), kappa = 0.998 at (0, 1/500)
HAND["m13_R1"] = (A1000 * Fr(1, 50)) ** 2 * (2 * (1 + 2 * U500) / 1)                  # R1^2 (square), c/kappa at (1/500, 1/500)
_u = mp.mpf(1) / 500
_t = (1 - mp.sqrt(1 - _u**2)) / _u
HAND["m5_c0"] = Fr(mp.nstr(16 * _u * (1 - _t**2) / (1 - _u * _t), 40))        # max of 64 u f (1 - f)/(1 + u (2 f - 1)), t = 1 - 2 f
HAND["m15_a"] = Fr(3, 2) - U500 - U500 / 2 * (Fr(51, 25) + Fr(181, 50))             # L(1) at sigma = u = 1/500
LB = Fr(15, 4)
HAND["m15_b"] = LB * ((4 - LB) / 2 - U500 * LB - U500 / 2 * (Fr(51, 25) * LB + Fr(181, 50)))
HAND["m15_c"] = (4 - Fr(17, 4)) / 2 + U500 / 2 * (Fr(51, 25) * Fr(17, 4) + Fr(181, 50))
STATED = {
    "m4_kappa_hi": Fr(1002, 1000), "m4_kappa_lo": Fr(998, 1000), "m4_mu": Fr(99, 100), "m4_c_hi": Fr(101, 100),
    "m4_M": Fr(798, 1000), "m4_A": Fr(1859, 10000), "m4_B": Fr(-594, 1000), "m4_P2": Fr(-21, 10), "m4_Pm2": Fr(-21, 10),
    "m4_Pp2": Fr(0), "m4_D": Fr(10321, 10000), "m4_E0": Fr(496, 1000), "m4_Ep": Fr(496, 1000), "m4_Em": Fr(496, 1000),
    "m5_c2": Fr(20362, 10000), "m5_c1": Fr(20041, 10000), "m5_c0": Fr(3206, 100000),
    "m13_R2": Fr(1208, 100000), "m13_R1": Fr(3, 100000) ** 2, "m13_R0": Fr(35, 10000) ** 3,
    "m14": Fr(16, 1000), "m15_a": Fr(14923, 10000), "m15_b": Fr(1062, 10000), "m15_c": Fr(-1042, 10000),
    "eb_neg": Fr(6140, 10000),
}

CLAIMS = []


def claim(cid, group, desc, kind, fn, box):
    CLAIMS.append(dict(id=cid, group=group, desc=desc, kind=kind, fn=fn, box=box))


claim("m4_kappa_hi", "m4", "sup kappa <= 1.002", "max", lambda v: kap(v["s"], v["b"]), CUBE)
claim("m4_kappa_lo", "m4", "inf kappa >= 0.998", "min", lambda v: kap(v["s"], v["b"]), CUBE)
claim("m4_mu", "m4", "inf mu >= 0.99", "min", lambda v: mu_(v["s"], v["b"]), CUBE)
claim("m4_c_hi", "m4", "sup c <= 1.01", "max", lambda v: cP(v["s"]), CUBE)
claim("m4_M", "m4", "inf M >= 0.798", "min", lambda v: M_(v["s"], v["b"], v["w"]), CUBE)
claim("m4_A", "m4", "inf (4M - 3kappa) >= 0.1859", "min", lambda v: 4 * M_(v["s"], v["b"], v["w"]) - 3 * kap(v["s"], v["b"]), CUBE)
claim("m4_B", "m4", "sup 32a^2 P(-1/(4a)) <= -0.594", "max",
      lambda v: kap(v["s"], v["b"]) - 2 * M_(v["s"], v["b"], v["w"]) + 32 * v["a"] ** 2 * (cP(v["s"]) ** 2 - cP(v["s"]) - v["w"] ** 2), CUBE)
claim("m4_P2", "m4", "sup P(2) <= -2.1", "max", lambda v: P_(2, v["s"], v["b"], v["a"], v["w"]), CUBE)
claim("m4_Pm2", "m4", "sup P(-2) <= -2.1", "max", lambda v: P_(-2, v["s"], v["b"], v["a"], v["w"]), CUBE)
claim("m4_Pp2", "m4", "sup P'(2) < 0", "max",
      lambda v: -24 * v["a"] * kap(v["s"], v["b"]) - 4 * M_(v["s"], v["b"], v["w"]) + 4 * v["a"] * cP(v["s"]), CUBE)
claim("m4_D", "m4", "sup c^2 + 16 a kappa + 8 a c <= 1.0321", "max",
      lambda v: cP(v["s"]) ** 2 + 16 * v["a"] * kap(v["s"], v["b"]) + 8 * v["a"] * cP(v["s"]), CUBE)
claim("m4_E0", "m4", "inf P(0) >= 0.496 (|w| <= 1/2)", "min", lambda v: P_(0, v["s"], v["b"], v["a"], v["w"]), CUBE_E)
claim("m4_Ep", "m4", "inf P(1/2) >= 0.496", "min", lambda v: P_(Fr(1, 2), v["s"], v["b"], v["a"], v["w"]), CUBE_E)
claim("m4_Em", "m4", "inf P(-1/2) >= 0.496", "min", lambda v: P_(Fr(-1, 2), v["s"], v["b"], v["a"], v["w"]), CUBE_E)
claim("m5_c2", "m5", "sup y^2 coefficient / u <= 2.0362", "max", lambda v: coef_y2(v["f"], v["u"]), SIMPLEX)
claim("m5_c1", "m5", "sup y coefficient / u <= 2.0041", "max", lambda v: coef_y1(v["f"], v["u"]), SIMPLEX)
claim("m5_c0", "m5", "sup constant / u <= 0.03206", "max", lambda v: coef_y0(v["f"], v["u"]), SIMPLEX)
claim("m13_R2", "m13", "sup R2 <= 0.01208", "max", lambda v: R2f(v["s"], v["b"], v["y"]), RB)
claim("m13_R1", "m13", "sup R1^2 <= (3e-5)^2", "max", lambda v: R1sq(v["s"], v["b"], v["a"], v["y"]), RB)
claim("m13_R0", "m13", "sup R0^3 <= 0.0035^3", "max", lambda v: R0cu(v["s"], v["b"], v["a"], v["y"]), RB)
claim("m14", "m14", "sup (2 sigma + 4a)/|w| <= 0.016 on |w| >= 1/2", "max",
      lambda v: (2 * v["s"] + 4 * v["a"]) / v["w"], dict(s=(0, U500), a=(0, A1000), w=(Fr(1, 2), Fr(21, 20))))
claim("m15_a", "m15", "inf L(y) >= 1.4923 on [1/50, 1]", "min", lambda v: Lf(v["y"], v["s"], v["u"]),
      dict(y=(Fr(1, 50), Fr(1)), s=(0, U500), u=(0, U500)))
claim("m15_b", "m15", "inf y L(y) >= 0.1062 on [1, 15/4]", "min", lambda v: v["y"] * Lf(v["y"], v["s"], v["u"]),
      dict(y=(Fr(1), Fr(15, 4)), s=(0, U500), u=(0, U500)))
claim("m15_c", "m15", "sup U(y) <= -0.1042 on [17/4, 9/2] (U' < 0 on all y)", "max", lambda v: Uf(v["y"], v["u"]),
      dict(y=(Fr(17, 4), Fr(9, 2)), u=(0, U500)))
claim("eb_neg", "eb", "sup(-E/u^2) <= 0.6140 (K_E = 1)", "max", lambda v: -E3(v["th"], v["u"], v["w"], v["e"]),
      dict(th=(0, 1), u=(0, U500), w=(Fr(4, 9), Fr(4, 7)), e=(Fr(-77, 25), Fr(77, 25))))
claim("eb_pos", "eb", "sup(E/u^2) <= 0.6140", "max", lambda v: E3(v["th"], v["u"], v["w"], v["e"]),
      dict(th=(0, 1), u=(0, U500), w=(Fr(4, 9), Fr(4, 7)), e=(Fr(-77, 25), Fr(77, 25))))
STATED["eb_pos"] = Fr(6140, 10000)
HAND["eb_pos"] = None

TIGHT_GROUPS = {"tight-m4": "m4", "tight-m5": "m5", "tight-m13": "m13", "tight-m14": "m14", "tight-m15": "m15", "tight-eb": "eb"}


def stated_for(c):
    """The bound the claim is run against: the stated one, or (under tight-<group>) the hand value moved 1e-3 relative past
    the true sup / inf, so that the claim is false."""
    s = STATED[c["id"]]
    for m, grp in TIGHT_GROUPS.items():
        if mut(m) and c["group"] == grp and HAND.get(c["id"]) is not None:
            h = HAND[c["id"]]
            d = abs(h) / 1000 if h != 0 else Fr(1, 1000)
            return h - d if c["kind"] == "max" else h + d
    return s


def run_claim(c, tol=Fr(1, 10**6), maxcells=40000):
    s = stated_for(c)
    if c["kind"] == "max":
        r = bnb(c["fn"], c["box"], target=s, maxcells=maxcells)
        return dict(r, stated=s)
    r = bnb(lambda v: -c["fn"](v), c["box"], target=-s, maxcells=maxcells)
    # inf f >= s  <=>  sup -f <= -s ; report the inf enclosure [-U, -L]
    return dict(r, stated=s, U=-r["L"], L=-r["U"], verdict=r["verdict"])


def tight(c, rel=Fr(1, 10**6), maxcells=40000):
    """Tight enclosure of sup (or inf) with no target: returns (lo, hi, cells) with lo <= value <= hi. The stopping tolerance is
    relative to the hand value (the stated one without a hand value)."""
    scale = abs(HAND.get(c["id"]) if HAND.get(c["id"]) is not None else STATED[c["id"]])
    tol = rel * max(scale, Fr(1, 10**12))
    if c["kind"] == "max":
        r = bnb(c["fn"], c["box"], tol=tol, maxcells=maxcells)
        return r["L"], r["U"], r["cells"]
    r = bnb(lambda v: -c["fn"](v), c["box"], tol=tol, maxcells=maxcells)
    return -r["U"], -r["L"], r["cells"]


# ---------------------------------------------------------------------------------------------------------------------
# checks
def chk_group(group):
    def f():
        extra = []
        bad = []
        parts = []
        for c in [c for c in CLAIMS if c["group"] == group]:
            r = run_claim(c)
            parts.append(f"{c['id']}:{r['verdict']}")
            if r["verdict"] != "PROVED":
                bad.append(f"{c['id']} {r['verdict']} (stated {float(r['stated']):.6g}, bound [{float(r['L']):.6g}, {float(r['U']):.6g}])")
        if group == "m15":
            # U'(y) = -1/2 + alpha u/2 and L'(y) = -1/2 - sigma - alpha u/2 are negative for every y (exact), so the sup of U over
            # [17/4, inf) is its value at 17/4 and the inf of L over [1/50, 1] its value at 1.
            lim = Fr(-1, 2) + Fr(51, 25) * U500 / 2
            if mut("tight-m15"):
                lim = lim + Fr(1, 2)
            parts.append(f"U'<={float(lim):.5f}")
            if not lim < 0:
                bad.append("U' not negative")
        return not bad, ("; ".join(parts) if not bad else "NOT PROVED: " + "; ".join(bad))
    return f


def chk_m6():
    """Theorem A's chain, exact closed forms with iv exp: c_e, c_f, u_bar, B, H, e^H, and Step 1's -0.464/a0."""
    al, be = Fr(51, 25), Fr(181, 50)
    ce = al * Fr(9, 2) ** 2 + be * Fr(9, 2)
    cf = ce / 2 + Fr(9, 2) ** 2
    ub = iv.exp(ivf(Fr(9, 2000))) / 1000
    B = ivf(Fr(1, 4)) + 200 * ub
    H = B / ivf(Fr(7, 2))
    eH = iv.exp(H)
    s1 = (1 / ivf(Fr(225, 16)) - 1) / 2
    stated = dict(ce=Fr(58), cf=Fr(50), ub=Fr(10046, 10**7), B=Fr(451, 1000), H=Fr(129, 1000), eH=Fr(114, 100), s1=Fr(-464, 1000))
    if mut("tight-m6"):
        stated = dict(ce=Fr(576, 10) - Fr(1, 1000), cf=Fr(4905, 100) - Fr(1, 1000), ub=Fr(10045, 10**7), B=Fr(45090, 10**5) - Fr(1, 10**5),
                      H=Fr(12883, 10**5) - Fr(1, 10**5), eH=Fr(11375, 10**4) - Fr(1, 10**4), s1=Fr(-4645, 10**4))
    vals = dict(ce=ivf(ce), cf=ivf(cf), ub=ub, B=B, H=H, eH=eH, s1=s1)
    bad = []
    out = []
    for k in vals:
        v = vals[k]
        s = ivf(stated[k])
        ok = v.b <= s.a                                      # every claim is "value <= stated" (s1: (1/y0^2 - 1)/2 <= -0.464)
        out.append(f"{k}={float(mp.mpf(v.a)):.7g}")
        if not ok:
            bad.append(f"{k} {float(mp.mpf(v.a)):.7g} > stated {float(stated[k]):.7g}")
    return not bad, ("; ".join(out) if not bad else "NOT PROVED: " + "; ".join(bad))


def chk_e_rational():
    """|e| <= u (51/25 + (181/50)/y) <= (538/175) u < (77/25) u for y >= 7/2 (exact), and 4/7, 4/9 for omega = 2/y."""
    v = Fr(51, 25) + Fr(181, 50) / Fr(7, 2)
    ok = v == Fr(538, 175) and v < Fr(77, 25) and Fr(2) / Fr(7, 2) == Fr(4, 7) and Fr(2) / Fr(9, 2) == Fr(4, 9)
    if mut("tight-eb"):
        ok = ok and v < Fr(3074, 1000)
    return ok, f"51/25 + 181/175 = {v} = {float(v):.6f} < 77/25 = 3.08"


def chk_hand():
    """Hand values (note section 5.1) against the tight enclosures: L <= hand <= U (a hand sup that an enclosure excludes would be
    wrong, or the code) and U - hand, hand - L <= 1e-5 relative (all hand values are exact extrema)."""
    bad = []
    n = 0
    worst = Fr(0)
    for c in CLAIMS:
        h = HAND.get(c["id"])
        if h is None:
            continue
        n += 1
        lo, hi, cells = tight(c, rel=Fr(1, 10**7), maxcells=40000)
        hm = mp.mpf(h.numerator) / h.denominator
        gap = max(hi - hm, hm - lo)
        if not (lo <= hm + mp.mpf(10) ** -30 * abs(hm) and hm <= hi + mp.mpf(10) ** -30 * abs(hm)) or gap > mp.mpf(10) ** -5 * abs(hm):
            bad.append(f"{c['id']}: hand {float(hm):.8g} vs [{float(lo):.8g}, {float(hi):.8g}]")
        worst = max(worst, Fr(str(float(gap))))
    return not bad, (f"{n} hand values inside their enclosures, widest gap {float(worst):.2e}" if not bad else "; ".join(bad))


def chk_plant():
    """The same bnb on functions with a known sup (planted): sup 4 th (1 - th) = 1 (interior, dependency); the K_E-shaped function
    (1 - 2 th)^2 w/(1 - u (1 - 2 th)) with sup 2000/3493; 4 x/(1 + x^2) y/(1 + y^2) on [0, 3]^2 with sup 1 (interior);
    -(x - 1/3)^2 with sup 0;
    then verdicts at sup + 3 gap (PROVED) and sup - 3 gap (REFUTED), gap 1e-5 (1e-2 for the 2-variable interior maximum). Bar: L >= sup - gap and sup <= U <= sup + gap."""
    plants = [
        ("4th(1-th)", lambda v: 4 * v["t"] * (1 - v["t"]), dict(t=(0, 1)), Fr(1)),
        ("KE-shape", lambda v: (1 - 2 * v["t"]) ** 2 * v["w"] / (1 - v["u"] * (1 - 2 * v["t"])),
         dict(t=(0, 1), u=(0, U500), w=(Fr(4, 9), Fr(4, 7))), Fr(2000, 3493)),
        ("4x/(1+x2) y/(1+y2)", lambda v: 4 * (v["x"] / (1 + v["x"] ** 2)) * (v["y"] / (1 + v["y"] ** 2)), dict(x=(0, 3), y=(0, 3)), Fr(1)),
        ("-(x-1/3)^2", lambda v: -((v["x"] - ivf(Fr(1, 3))) ** 2), dict(x=(0, 1)), Fr(0)),
    ]
    bad = []
    out = []
    for name, fn, box, sup in plants:
        hard = len(box) == 2                                  # an interior maximum with a repeated variable converges linearly in h
        gap = Fr(1, 100) if hard else Fr(1, 10**5)
        r = bnb(fn, box, tol=gap / 4, maxcells=40000 if hard else 60000)
        sm = mp.mpf(sup.numerator) / sup.denominator
        g = mp.mpf(gap.numerator) / gap.denominator
        good = r["L"] >= sm - g and sm - mp.mpf(10) ** -12 <= r["U"] <= sm + g
        v1 = bnb(fn, box, target=sup + 3 * gap, maxcells=200000)["verdict"]
        v2 = bnb(fn, box, target=sup - 3 * gap, maxcells=200000)["verdict"]
        good = good and v1 == "PROVED" and v2 == "REFUTED"
        out.append(f"{name}: [{float(r['L']):.7f}, {float(r['U']):.7f}] {v1}/{v2}")
        if not good:
            bad.append(out[-1])
    return not bad, ("; ".join(out) if not bad else "FAILED: " + "; ".join(bad))


# numerical evidence: the roots of P at random points (mp.polyroots, 50 digits), the objects the intervals bound
def root_huge(s, b, w, g_is_a=None):
    a = mp.sqrt(s * b)
    c = 1 + 2 * s
    kk = 1 - b + s
    M = mu_(s, b) + (b - s) * w
    rts = mp.polyroots([-2 * a * kk, -M, 4 * a * c, c**2 - w**2], maxsteps=500, extraprec=300)
    real = sorted([r.real for r in rts if abs(r.imag) < mp.mpf(10) ** -30 * max(1, abs(r))])
    return a, real


def chk_lemma1_roots():
    """Lemma 1's conclusions at 1500 random points in the lemma's own set (u <= 1/500, a^2 = sigma b, |w| <= 100): exactly one real
    root <= -1/(4a); every other real root in (-2, 2), only if |w| <= 1.05; two roots in (-2, -1/2), (1/2, 2) if |w| <= 1/2."""
    rng = np.random.default_rng(4841)
    bad = []
    mp.mp.dps = 50
    for i in range(1500):
        u = mp.mpf(10 ** rng.uniform(-6, np.log10(1 / 500)))
        f = mp.mpf(rng.uniform(0.001, 0.999))
        s, b = u * f, u * (1 - f)
        w = mp.mpf(rng.uniform(-100, 100)) if i % 3 else mp.mpf(rng.uniform(-1.2, 1.2))
        a, real = root_huge(s, b, w)
        huge = [r for r in real if r <= -1 / (4 * a)]
        other = [r for r in real if r > -1 / (4 * a)]
        ok = len(huge) == 1 and all(-2 < r < 2 for r in other)
        if abs(w) > 1.05:
            ok = ok and len(other) == 0
        if abs(w) <= 0.5:
            ok = ok and len(other) == 2 and (-2 < other[0] < -0.5) and (0.5 < other[1] < 2)
        if mut("lemma1-bound") and abs(w) <= 0.5:
            ok = ok and len(other) == 3
        if not ok:
            bad.append(f"u={float(u):.3g} f={float(f):.3g} w={float(w):.3g}: {[float(r) for r in real]}")
    return not bad, ("1500 points: root counts and locations as in Lemma 1" if not bad else f"{len(bad)} violations, first: {bad[0]}")


def chk_ehat_roots():
    """At 1200 random points (y in [1/50, 40], u <= 1/500): |ehat| <= u (alpha y^2 + beta y) (Lemma 2), the y' bounds of M15 in the
    three ranges, and at y in [7/2, 9/2]: E from the root against the closed form (E3) (to 1e-25 u^2), |e| <= (77/25) u, and
    |E| <= (2000/3493) u^2 with its sampled maximum. Numerical evidence, from mp.polyroots only."""
    rng = np.random.default_rng(4842)
    al, be = mp.mpf(51) / 25, mp.mpf(181) / 50
    if mut("lemma2-alpha1"):
        al = mp.mpf(1)
    worst2 = worst_e = worstE = mp.mpf(0)
    badn = []
    mp.mp.dps = 50
    ns = nE = 0
    for i in range(1200):
        u = mp.mpf(10 ** rng.uniform(-6, np.log10(1 / 500)))
        f = mp.mpf(rng.uniform(0.001, 0.999))
        s, b = u * f, u * (1 - f)
        if i % 2:
            y = mp.mpf(rng.uniform(3.5, 4.5))
        else:
            y = mp.mpf(10 ** rng.uniform(np.log10(0.02), np.log10(40)))
        w = 2 / y
        a, real = root_huge(s, b, w)
        x = -min(real)
        eh = y**2 * (1 + 2 * a * (-x))
        e = eh / y**2
        # Lemma 2
        bound = u * (al * y**2 + be * y)
        r2 = abs(eh) / bound
        worst2 = max(worst2, r2)
        if r2 > 1:
            badn.append(f"Lemma 2 violated at y={float(y):.3g}: {float(r2):.4f}")
        # M15 ranges, with sigma, u <= 1/500
        yp = y * (4 - y) / 2 - s * y**2 + eh / 2
        if y <= 1 and not yp >= mp.mpf("1.4923") * y - 0 * 1 and True:
            pass
        if mp.mpf("0.02") <= y <= 1 and yp < mp.mpf(14923) / 10000 * y - mp.mpf(10) ** -30:
            badn.append(f"M15a at y={float(y):.3g}")
        if 1 <= y <= 3.75 and yp < mp.mpf(1062) / 10000:
            badn.append(f"M15b at y={float(y):.3g}")
        if y >= 4.25 and yp > -mp.mpf(1042) / 10000 * y:
            badn.append(f"M15c at y={float(y):.3g}")
        ns += 1
        if mp.mpf(3.5) <= y <= mp.mpf(4.5):
            E = e + 2 * s + (b - s) * w
            th = f
            ee = e / u
            E3v = E3(iv.mpf(th), iv.mpf(u), iv.mpf(w), iv.mpf(ee))
            diff = abs(mp.mpf(E3v.a) - E / u**2)
            worst_e = max(worst_e, abs(e) / u)
            worstE = max(worstE, abs(E) / u**2)
            nE += 1
            if diff > mp.mpf(10) ** -25 or abs(e) / u > mp.mpf(77) / 25 or abs(E) / u**2 > mp.mpf(2000) / 3493:
                badn.append(f"E at y={float(y):.3g}: diff {float(diff):.2e}, |E|/u^2 {float(abs(E) / u**2):.4f}")
    return not badn, (f"{ns} points: max |ehat|/bound {float(worst2):.4f}; {nE} with y in [7/2, 9/2]: E equals (E3) to 1e-25, max |e|/u {float(worst_e):.4f}, "
                      f"max |E|/u^2 {float(worstE):.4f} (<= 2000/3493 = 0.5726)") if not badn else f"{len(badn)} violations, first: {badn[0]}"


CHECKS = [("plant", chk_plant), ("m4", chk_group("m4")), ("m5", chk_group("m5")), ("m6", chk_m6), ("m13", chk_group("m13")),
          ("m14", chk_group("m14")), ("m15", chk_group("m15")), ("eb", chk_group("eb")), ("eb_rational", chk_e_rational),
          ("hand", chk_hand), ("lemma1_roots", chk_lemma1_roots), ("ehat_roots", chk_ehat_roots)]

DECLARED = {
    "tight-m4": ["m4"], "tight-m5": ["m5"], "tight-m6": ["m6"], "tight-m13": ["m13"], "tight-m14": ["m14"], "tight-m15": ["m15"],
    "tight-eb": ["eb", "eb_rational"],
    "bnb-nosplit": ["plant", "m4", "m5", "m13", "eb", "hand"],
    "bnb-drop": ["plant", "hand"],
    "E3-sign": ["hand", "ehat_roots"],
    "m5-coef0": ["hand"], "m13-R2-nomu": ["hand"], "m15-L-nosigma": ["hand"],
    "lemma1-bound": ["lemma1_roots"], "lemma2-alpha1": ["ehat_roots"],
}


def run(only=None, verbose=True):
    res = {}
    run.details = {}
    for name, fn in CHECKS:
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            ok, detail = fn()
        except Exception as ex:
            ok, detail = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        res[name] = ok
        run.details[name] = detail
        if verbose:
            print(f"{'PASS' if ok else 'FAIL'} {name} ({time.time() - t0:.1f} s): {detail}", flush=True)
    return res


def table():
    print("\nclaim | stated | hand | mine: certified bound (sup: U, inf: lower end) and point value | relation | cells | verdict")
    for c in CLAIMS:
        s = STATED[c["id"]]
        h = HAND.get(c["id"])
        lo, hi, cells = tight(c, rel=Fr(1, 10**7), maxcells=40000)
        r = run_claim(c)
        bound, point = (hi, lo) if c["kind"] == "max" else (lo, hi)
        sm = mp.mpf(s.numerator) / s.denominator
        diff = (sm - bound) if c["kind"] == "max" else (bound - sm)      # > 0: mine is stronger
        rel = "equal" if abs(diff) <= mp.mpf(10) ** -6 * max(abs(sm), mp.mpf(10) ** -12) else ("stronger by %.3g" % float(diff) if diff > 0 else "WEAKER by %.3g" % float(-diff))
        print(f"{c['id']:12s} {c['desc']:55s} stated {float(s):.8g} hand {('%.8g' % float(h)) if h is not None else '-':>12s} "
              f"mine {float(bound):.8g} (point {float(point):.8g}) {rel} cells {cells} {r['verdict']}")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--mutate", default="")
    ap.add_argument("--controls", action="store_true")
    ap.add_argument("--table", action="store_true")
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    if a.controls:
        print("nominal:")
        MUT = ""
        res = run(only, verbose=False)
        bad = [k for k, v in res.items() if not v]
        print("  failing:", bad or "none")
        allok = not bad
        for m, want in DECLARED.items():
            MUT = m
            res = run(only, verbose=False)
            fired = sorted(k for k, v in res.items() if not v)
            ok = set(want) <= set(fired)
            txt = " ".join(run.details[k] for k in fired)
            print(f"mutation {m}: fires {fired}  declared {sorted(want)}  {'OK' if ok else 'NOT FIRED'}"
                  f"  [REFUTED {txt.count('REFUTED')}, UNDECIDED {txt.count('UNDECIDED')}]", flush=True)
            allok = allok and ok
        MUT = ""
        return 0 if allok else 1
    MUT = a.mutate
    print(f"conical_review_constants_484.py (#484), mutation: {MUT or 'none'}")
    res = run(only)
    if a.table and not MUT:
        table()
    nfail = sum(1 for v in res.values() if not v)
    print(f"\n{len(res) - nfail} of {len(res)} checks pass")
    if MUT:
        print("failing under the mutation:", sorted(k for k, v in res.items() if not v))
        return 0
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
