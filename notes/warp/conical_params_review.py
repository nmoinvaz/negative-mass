#!/usr/bin/env python3
"""Second implementation of Theorem D's certificate and Proposition 6's bounds (#416).

Reviews #180 (notes/warp/conical_params.md). Imports neither conical_params nor conical_attraction.
Built from the statements of conical_params.md (Theorem D's five conditions, Proposition 6) and
conical_attraction.md (Theorem A (a)-(e), Lemma 2, the cubic's coefficients) only.

Decisions are exact rationals (fractions.Fraction); mpmath and sympy appear only in checks of
the enclosures, the integrals and the algebra, never in a decision.

    python conical_params_review.py --logdir=DIR [--grid=full|control] [--ref=eta_table.csv]
    python conical_params_review.py --mutate=NAME ...      (a break that a check must catch)
    python conical_params_review.py --controls ...         (run every mutation as a subprocess)
"""
import argparse
import csv
import hashlib
import os
import random
import subprocess
import sys
import time
from fractions import Fraction as Fr

# --------------------------------------------------------------------------------------------
# mutations (breaks planted on purpose; each must make a declared check fail)
# --------------------------------------------------------------------------------------------
MUT = set()
RSCALE = [Fr(1)] * 5  # per-bound factors on R_i .. R_v (R-half-*, R-drop-*)

# --------------------------------------------------------------------------------------------
# exact enclosures
# --------------------------------------------------------------------------------------------
SB = 200
ONE = 1 << SB


def atanh_enclosure(p, q):
    """(lo, hi), integers scaled by 2^SB, enclosing atanh(p/q) for integers 0 <= p < q."""
    if p == 0:
        return 0, 0
    lo = hi = 0
    pw_p, pw_q = p, q
    j = 0
    while True:
        k = 2 * j + 1
        num = ONE * pw_p
        den = pw_q * k
        lo += num // den
        hi += -((-num) // den)
        t_num = ONE * pw_p * p * p
        t_den = pw_q * (q * q - p * p) * (2 * j + 3)
        if t_num <= t_den:
            hi += -((-t_num) // t_den)
            break
        pw_p *= p * p
        pw_q *= q * q
        j += 1
    return lo, hi


class LnSeq:
    """ln n for n = 1, 2, 3, ... by ln n = ln(n-1) + 2 atanh(1/(2n-1)); enclosures as scaled ints."""

    def __init__(self):
        self.n = 1
        self.lo = 0
        self.hi = 0

    def advance(self):
        self.n += 1
        a_lo, a_hi = atanh_enclosure(1, 2 * self.n - 1)
        self.lo += 2 * a_lo
        self.hi += 2 * a_hi

    def bounds(self):
        return Fr(self.lo, ONE), Fr(self.hi, ONE)


_LN2 = None


def ln_direct(n):
    """Enclosure of ln n by ln n = k ln 2 + 2 atanh((n - 2^k)/(n + 2^k)), 2^k <= n < 2^(k+1)."""
    global _LN2
    if _LN2 is None:
        a_lo, a_hi = atanh_enclosure(1, 3)
        _LN2 = (2 * a_lo, 2 * a_hi)
    k = n.bit_length() - 1
    a_lo, a_hi = atanh_enclosure(n - (1 << k), n + (1 << k))
    lo = k * _LN2[0] + 2 * a_lo
    hi = k * _LN2[1] + 2 * a_hi
    return Fr(lo, ONE), Fr(hi, ONE)


def exp_upper(x):
    """Rational u >= e^x for a rational 0 <= x <= 1/2 (partial sum plus a geometric tail)."""
    s = Fr(0)
    term = Fr(1)
    k = 0
    eps = Fr(1, 1 << 130)
    while True:
        s += term
        term = term * x / (k + 1)
        k += 1
        if term < eps and k > 2:
            break
    # term = x^k / k!; the rest of the series is term (1 + x/(k+1) + ...) <= term/(1 - x/(k+1))
    return s + term / (1 - x / (k + 1))


# --------------------------------------------------------------------------------------------
# the elementary integrals and Proposition 6's bounds
# --------------------------------------------------------------------------------------------
# J2[k] = int_0^inf tau^k e^{-2 tau}, J4[k] = int_0^inf tau^k e^{-4 tau}
J2 = [Fr(1, 2), Fr(1, 4), Fr(1, 4)]
J4 = [Fr(1, 4), Fr(1, 16), Fr(1, 32)]
C114 = Fr(114, 100)  # Theorem A (c)'s 1.14
KE = Fr(1)  # Lemma 4's K_E
BOX = Fr(1, 1000)


def R_bounds(n, Gb, a, ehi, scaled=True):
    """[R_i, ..., R_v] of Proposition 6 at eta_0 = n, G_b, a = max |zeta_0|; ehi >= e^{9 sigma_0/4}."""
    sg = Fr(1, n * n)
    ubar = ehi * ehi * sg * (1 + Gb * Gb)  # e^{9 sigma_0/2} sigma_0 (1 + G_b^2)
    bb = 50 * ubar
    ghi = (Gb * ehi) ** 2
    Ri = 4 * Fr(9, 2) * ghi * sg * J2[0]
    Rii = C114 * (15 + ghi) * (a * J2[0] + bb * J2[1])
    Riii = C114 ** 2 / 2 * n * n * (a * a * J2[0] + 2 * a * bb * J2[1] + bb * bb * J2[2])
    Riv = 2 * C114 ** 2 * (a * a * J4[0] + 2 * a * bb * J4[1] + bb * bb * J4[2])
    Rv = Fr(81, 8) * KE * sg * (1 + ghi) ** 2 * J2[0]
    sc = RSCALE if scaled else [Fr(1)] * 5
    return [x * s for x, s in zip((Ri, Rii, Riii, Riv, Rv), sc)]


def cstar(f, C):
    return f * f + (14 if "cstar-14" in MUT else 15) - 4 * C / f


def evaluate(f, n, t_lo, t_hi, plant=None):
    """Theorem D's conditions at (f, n). Returns (ok123, L4, L5) with conditions 4 and 5 read as
    L4 > c* and L5 < c*, L4 = n^2/4 + 4 (g_lo + 7) t_lo - R, L5 = -n^2/4 + 4 (g_hi + 7) t_hi + R."""
    sg = Fr(1, n * n)
    Ga = f * (1 - Fr(5, 2) * sg)
    Gb = f * (1 - Fr(3, 2) * sg)
    if "Gb-low" in MUT:
        Gb = f * (1 - 2 * sg)
    if "Ga-high" in MUT:
        Ga = f * (1 - 2 * sg)
    box = Fr(1, 500) if "box-500" in MUT else BOX
    ok1 = sg * (1 + Gb * Gb) <= box
    if not ok1:
        return False, None, None
    ehi = exp_upper(Fr(9, 4) * sg)
    elo = 1 + Fr(7, 4) * sg
    ok2 = Ga * ehi < f
    ok3 = Gb * elo > f
    if not (ok2 and ok3):
        return False, None, None
    glo = (Ga * elo) ** 2
    ghi = (Gb * ehi) ** 2
    if plant is not None and plant.get("T") is not None:
        t_lo = t_hi = plant["T"]
    if "no-log" in MUT:
        t_lo = t_hi = Fr(0)
    if plant is not None and plant.get("R") is not None:
        R = plant["R"]
    else:
        R = sum(R_bounds(n, Gb, Fr(1, 4), ehi))
    s4 = -1 if "R-sign" in MUT else 1
    L4 = Fr(n * n, 4) + 4 * (glo + 7) * t_lo - s4 * R
    L5 = -Fr(n * n, 4) + 4 * (ghi + 7) * t_hi + s4 * R
    if plant is not None and plant.get("extra") is not None and not plant["extra"](n):
        return False, None, None
    return True, L4, L5


def certificate_direct(f, C, n, plant=None):
    """The five conditions at one (f, C, n), written literally; ln by ln_direct. Returns the list of
    the five booleans."""
    sg = Fr(1, n * n)
    Ga = f * (1 - Fr(5, 2) * sg)
    Gb = f * (1 - Fr(3, 2) * sg)
    if "Gb-low" in MUT:
        Gb = f * (1 - 2 * sg)
    if "Ga-high" in MUT:
        Ga = f * (1 - 2 * sg)
    ehi = exp_upper(Fr(9, 4) * sg)
    elo = 1 + Fr(7, 4) * sg
    t_lo, t_hi = ln_direct(n)
    if plant is not None and plant.get("T") is not None:
        t_lo = t_hi = plant["T"]
    if "no-log" in MUT:
        t_lo = t_hi = Fr(0)
    glo = (Ga * elo) ** 2
    ghi = (Gb * ehi) ** 2
    if plant is not None and plant.get("R") is not None:
        R = plant["R"]
    else:
        R = sum(R_bounds(n, Gb, Fr(1, 4), ehi))
    cs = cstar(f, C)
    box = Fr(1, 500) if "box-500" in MUT else BOX
    s4 = -1 if "R-sign" in MUT else 1
    out = [
        sg * (1 + Gb * Gb) <= box,
        Ga * ehi < f,
        Gb * elo > f,
        (Fr(n * n, 4) + 4 * (glo + 7) * t_lo - s4 * R >= cs) if "ge4" in MUT else (Fr(n * n, 4) + 4 * (glo + 7) * t_lo - s4 * R > cs),
        (-Fr(n * n, 4) + 4 * (ghi + 7) * t_hi + s4 * R <= cs) if "ge5" in MUT else (-Fr(n * n, 4) + 4 * (ghi + 7) * t_hi + s4 * R < cs),
    ]
    if plant is not None and plant.get("extra") is not None:
        out.append(bool(plant["extra"](n)))
    return out


def scan_f(f, Cs, nmax, plant=None):
    """First integer n >= 2 at which all five conditions hold, for each C in Cs (linear scan, no
    monotonicity assumed). Returns {C: n or None}."""
    pend = {C: cstar(f, C) for C in Cs}
    res = {}
    seq = LnSeq()
    n = 1
    while pend and n < nmax:
        n += 1
        seq.advance()
        if plant is not None and plant.get("T") is not None:
            t_lo = t_hi = Fr(0)
        else:
            t_lo, t_hi = seq.bounds()
        ok, L4, L5 = evaluate(f, n, t_lo, t_hi, plant)
        if not ok:
            continue
        for C in list(pend):
            cs = pend[C]
            if (L4 >= cs if "ge4" in MUT else L4 > cs) and (L5 <= cs if "ge5" in MUT else L5 < cs):
                res[C] = n
                del pend[C]
    for C in pend:
        res[C] = None
    return res


# --------------------------------------------------------------------------------------------
# grid
# --------------------------------------------------------------------------------------------
def read_grid(path):
    pairs = []
    with open(path) as fh:
        rd = csv.reader(fh)
        next(rd)
        for row in rd:
            pairs.append((row[0], row[1]))
    Fs = []
    for s, _ in pairs:
        if s not in Fs:
            Fs.append(s)
    Cs = []
    for _, c in pairs:
        if c not in Cs:
            Cs.append(c)
    return pairs, Fs, Cs


CONTROL_F = ["0.01", "0.1", "0.5", "1.0", "4.0", "16.0", "128.0"]


def table(Fs, Cs, nmax, log=None):
    """{(Fstr, Cstr): n}."""
    out = {}
    for fs in Fs:
        t0 = time.time()
        res = scan_f(Fr(fs), [Fr(c) for c in Cs], nmax)
        for c in Cs:
            out[(fs, c)] = res[Fr(c)]
        if log:
            log("  F_inf %-6s done in %6.1f s, max eta_R %s" % (fs, time.time() - t0,
                max([v for v in res.values() if v] or [0])))
    return out


# --------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------
class Report:
    def __init__(self, logdir=None):
        self.results = []
        self.logdir = logdir

    def say(self, s):
        print(s, flush=True)

    def check(self, name, ok, detail=""):
        self.results.append((name, bool(ok)))
        self.say("%s %s %s" % ("PASS" if ok else "FAIL", name, detail))

    def failed(self):
        return [n for n, ok in self.results if not ok]


def check_ln_enclosure(rep):
    import mpmath as mp
    mp.mp.dps = 80
    rnd = random.Random(416)
    ns = [2, 3, 7, 10, 32, 33, 45, 64, 127, 1000, 4048, 65535, 65536, 1319640, 1319641, 2000000]
    ns += [rnd.randrange(2, 2_000_000) for _ in range(150)]
    seq = LnSeq()
    inc = {}
    top = max(ns)
    want = set(ns)
    while seq.n < top:
        seq.advance()
        if seq.n in want:
            inc[seq.n] = seq.bounds()
    worst = Fr(0)
    ok = True
    for n in ns:
        d_lo, d_hi = ln_direct(n)
        if "ln-bias" in MUT:
            d_lo += Fr(1, 10**9)
        i_lo, i_hi = inc[n]
        ref = mp.log(n)
        man, ex = ref.man, ref.exp
        r = Fr(int(man) * 2**ex) if ex >= 0 else Fr(int(man), 2**(-ex))
        tol = Fr(1, 10**70)
        contains = d_lo <= r + tol and d_hi >= r - tol and i_lo <= r + tol and i_hi >= r - tol
        agree = max(d_lo, i_lo) <= min(d_hi, i_hi)
        width = max(d_hi - d_lo, i_hi - i_lo)
        worst = max(worst, width)
        ok = ok and contains and agree and width < Fr(1, 2**150)
    rep.check("ln_enclosure", ok, "%d n, two routes + mpmath; max width %.2e (bar 2^-150 = %.2e)" % (
        len(ns), float(worst), 2.0**-150))


def check_exp_enclosure(rep):
    import mpmath as mp
    mp.mp.dps = 80
    rnd = random.Random(417)
    xs = [Fr(9, 4 * n * n) for n in (32, 45, 100, 4048, 10**6)] + [Fr(rnd.randrange(1, 10**9), 10**12) for _ in range(150)]
    ok = True
    worst = 0.0
    for x in xs:
        u = exp_upper(x)
        if "exp-low" in MUT:
            u = 1 + x
        ref = mp.exp(mp.mpf(x.numerator) / x.denominator)
        uv = mp.mpf(u.numerator) / u.denominator
        rel = float((uv - ref) / ref)
        worst = max(worst, rel)
        ok = ok and uv >= ref and rel < 2.0**-120
    rep.check("exp_enclosure", ok, "%d x; u >= e^x and relative excess <= %.2e (bar 2^-120)" % (len(xs), worst))


def check_integrals(rep):
    import sympy as sp
    t = sp.symbols("tau", positive=True)
    got2 = [sp.integrate(t**k * sp.exp(-2 * t), (t, 0, sp.oo)) for k in range(3)]
    got4 = [sp.integrate(t**k * sp.exp(-4 * t), (t, 0, sp.oo)) for k in range(3)]
    ok = all(sp.Rational(J2[k].numerator, J2[k].denominator) == got2[k] for k in range(3)) and \
        all(sp.Rational(J4[k].numerator, J4[k].denominator) == got4[k] for k in range(3))
    rep.check("integrals", ok, "int tau^k e^-2tau = %s, int tau^k e^-4tau = %s (sympy)" % (got2, got4))


def check_hand_quad(rep):
    """Each bound R_x against mpmath quadrature of the integrand bound written out from Theorem A."""
    import mpmath as mp
    mp.mp.dps = 40
    pts = [(45, Fr(1), Fr(1, 4)), (100, Fr(1, 2), Fr(1, 4)), (4048, Fr(128), Fr(1, 4)),
           (1000, Fr(3), Fr(1, 10)), (300, Fr(1, 1000), Fr(1, 4)), (70, Fr(12), Fr(1, 8))]
    worst = [0.0] * 5
    ok = True
    for n, f, a in pts:
        sg0 = Fr(1, n * n)
        Gb = f * (1 - Fr(3, 2) * sg0)
        ehi = exp_upper(Fr(9, 4) * sg0)
        R = R_bounds(n, Gb, a, ehi)
        s0 = mp.mpf(1) / n**2
        ghi = mp.mpf(((Gb * ehi) ** 2).numerator) / ((Gb * ehi) ** 2).denominator
        Gbm = mp.mpf(Gb.numerator) / Gb.denominator
        ub = mp.exp(9 * s0 / 2) * s0 * (1 + Gbm**2)
        bb = 50 * ub
        am = mp.mpf(a.numerator) / a.denominator
        c = mp.mpf("1.14")
        sg = lambda tau: s0 * mp.exp(-2 * tau)
        zb = lambda tau: c * (am + bb * tau) * mp.exp(-2 * tau)  # Theorem A (c)
        q = [
            mp.quad(lambda tau: 4 * mp.mpf(9) / 2 * sg(tau) * ghi, [0, 5, mp.inf]),
            mp.quad(lambda tau: zb(tau) * (15 + ghi), [0, 5, mp.inf]),
            mp.quad(lambda tau: zb(tau) ** 2 / (2 * sg(tau)), [0, 5, mp.inf]),
            mp.quad(lambda tau: 2 * zb(tau) ** 2, [0, 5, mp.inf]),
            mp.quad(lambda tau: mp.mpf(81) / 8 * sg(tau) * (1 + ghi) ** 2, [0, 5, mp.inf]),
        ]
        for i in range(5):
            r = mp.mpf(R[i].numerator) / R[i].denominator
            rel = float(abs(r - q[i]) / abs(q[i]))
            worst[i] = max(worst[i], rel)
            ok = ok and rel < 1e-25
    rep.check("hand_quad", ok, "R_i..R_v vs quadrature of the integrand bounds at %d data; worst rel diff %s (bar 1e-25)" % (
        len(pts), ", ".join("%.1e" % w for w in worst)))


def check_algebra(rep):
    import sympy as sp
    s, b, w_, e, x, a = sp.symbols("sigma b omega e x a", positive=True)
    kap = 1 - b + s
    mu = 1 + 3 * s - b + 2 * s**2 - 6 * b * s
    cc = 1 + 2 * s
    M = mu + (b - s) * w_
    Q = w_**2 + 2 * cc * (1 - e) - cc**2
    ok = True
    names = []

    def P(w, aa):
        return -2 * aa * kap * w**3 - M * w**2 + 4 * aa * cc * w + cc**2 - w_**2

    # (a): 4 a^2 P(-x) at x = (1-e)/(2a)
    aa = sp.symbols("aa", positive=True)
    lhs = 4 * aa**2 * P(-(1 - e) / (2 * aa), aa)
    rhs = (1 - e)**2 * (kap * (1 - e) - M) - 4 * aa**2 * Q
    t1 = sp.simplify(sp.expand(lhs - rhs)) == 0
    names.append(("L3a", t1))
    t2 = sp.simplify(sp.expand((kap - M) + (2 * s + 2 * s**2 - 6 * b * s) + (b - s) * w_)) == 0
    names.append(("L3b", t2))
    t3 = sp.simplify(sp.expand((1 - e)**2 - Q - ((e + 2 * s)**2 - w_**2))) == 0
    names.append(("L3c", t3))
    # (d): on the root, kappa E = 4 a^2 (1 - Q/(1-e)^2) - (b-s)^2 w, E = e + 2 s + (b-s) w, using
    # (a): (1-e)^2 (kappa (1-e) - M) = 4 a^2 Q with 4 a^2 = 4 s b
    E = e + 2 * s + (b - s) * w_
    root_eq = (1 - e)**2 * (kap * (1 - e) - M) - 4 * s * b * Q  # = 0 on the root
    # off the root: kappa E - [4 s b (1 - Q/(1-e)^2) - (b-s)^2 w] = -root_eq/(1-e)^2 identically
    # (omega terms and non-omega terms cancel separately; worked by hand in the note)
    d = kap * E - (4 * s * b * (1 - Q / (1 - e)**2) - (b - s)**2 * w_)
    t4 = sp.simplify(sp.together(d + root_eq / (1 - e)**2 * (-1 if "E-sign" in MUT else 1))) == 0
    names.append(("L3d", t4))
    # Lemma 2's identity from P(-x) = 0 divided by x^2
    xx = sp.symbols("xx", positive=True)
    l2 = sp.expand((2 * aa * kap * xx**3 - M * xx**2 - 4 * aa * cc * xx + cc**2 - w_**2) / xx**2)
    id2 = sp.simplify(l2 - (-(kap * (1 - 2 * aa * xx) - (kap - M) + 4 * aa * cc / xx + (w_**2 - cc**2) / xx**2))) == 0
    names.append(("L2id", id2))
    # Lemma 5: with y = 4 + zeta, omega = 2/y, e = ehat/y^2, E = e + 2s + (b-s) omega, b = g s
    z, g, Es = sp.symbols("zeta g E", real=True)
    y = 4 + z
    eh = sp.symbols("ehat", real=True)
    e_ = eh / y**2
    om = 2 / y
    Edef = e_ + 2 * s + (g * s - s) * om
    f_def = -z**2 / 2 + eh / 2 - s * y**2
    f_form = -z**2 / 2 - s * y * (2 * y + g - 1) + y**2 * Edef / 2
    t5 = sp.simplify(f_def - f_form) == 0
    names.append(("L5f", t5))
    rho_form = -4 * (g + 7) - z * (15 + g) - z * (z / s) / 2 - 2 * z**2 + y**2 * Edef / (2 * s)
    zprime = f_def / s
    t6 = sp.simplify(zprime - rho_form) == 0
    names.append(("L5z", t6))
    ok = all(t for _, t in names)
    rep.check("algebra", ok, " ".join("%s=%s" % (k, v) for k, v in names))


def check_E_hand(rep):
    """|E|/u^2 <= K_E by the one-line estimate on (3), and 20000 exact random points of (3)."""
    om_lo, om_hi = Fr(4, 9), Fr(4, 7)
    eps_max, u_max = Fr(77, 25), Fr(1, 500)
    # |u(eps + 2 theta)| <= u_max (eps_max + 2) so the square is below omega_min^2
    sq_ok = (u_max * (eps_max + 2)) ** 2 <= om_lo ** 2
    Xb = om_hi ** 2 / (1 - eps_max * u_max) ** 2  # bound on |(...)^2 - omega^2| / (1 - eps u)^2
    Yb = om_hi  # bound on omega
    # 4 theta (1 - theta) X + (1 - 2 theta)^2 Y is a convex combination of X and Y
    bound = max(Xb, Yb) / (1 - u_max)
    if "E-bound-low" in MUT:
        bound_claim = Fr(1, 2)
    else:
        bound_claim = KE
    rnd = random.Random(418)
    worst = Fr(0)
    for _ in range(20000):
        th = Fr(rnd.randrange(0, 1001), 1000)
        u = Fr(rnd.randrange(1, 501), 250000)
        om = om_lo + (om_hi - om_lo) * Fr(rnd.randrange(0, 1001), 1000)
        ep = eps_max * Fr(rnd.randrange(-1000, 1001), 1000)
        num = 4 * th * (1 - th) * ((u * (ep + 2 * th)) ** 2 - om ** 2) / (1 - ep * u) ** 2 - (1 - 2 * th) ** 2 * om
        val = abs(num / (1 - u * (1 - 2 * th)))
        worst = max(worst, val)
    ok = sq_ok and bound <= bound_claim and worst <= bound
    rep.check("E_hand", ok, "hand bound %.4f, 20000 exact points max %.4f, true sup 4/7/(1) = %.4f, claim K_E = %s" % (
        float(bound), float(worst), 4 / 7, bound_claim))


PLANTS = [
    # (name, f, C, plant dict, expected first integer computed by hand, hand reasoning)
    ("A1", Fr(1), Fr(-1000), dict(R=Fr(0), T=Fr(0)), 127, "c* = 4016; n^2/4 > 4016 -> n^2 > 16064; 126^2 = 15876, 127^2 = 16129"),
    ("A2", Fr(1), Fr(2000), dict(R=Fr(0), T=Fr(0)), 179, "c* = -7984; -n^2/4 < -7984 -> n^2 > 31936; 178^2 = 31684, 179^2 = 32041"),
    ("B1", Fr(1), Fr(-1000), dict(R=Fr(1000), T=Fr(0)), 142, "n^2/4 - 1000 > 4016 -> n^2 > 20064; 141^2 = 19881, 142^2 = 20164"),
    ("B2", Fr(1), Fr(2000), dict(R=Fr(1000), T=Fr(0)), 190, "-n^2/4 + 1000 < -7984 -> n^2 > 35936; 189^2 = 35721, 190^2 = 36100"),
    ("C1", Fr(1), Fr(-1000), dict(R=Fr(0), T=Fr(10)), 122, "4(g_lo + 7)10 = 320.0 (g_lo = 0.9999); n^2 > 4(4016 - 320.0) = 14784; 121^2 = 14641, 122^2 = 14884"),
    ("C2", Fr(1), Fr(2000), dict(R=Fr(0), T=Fr(10)), 183, "4(g_hi + 7)10 = 320.0 (g_hi = 1.0001); n^2 > 4(7984 + 320.0) = 33216; 182^2 = 33124, 183^2 = 33489"),
    ("E1", Fr(1), Fr(-3953, 4), dict(R=Fr(0), T=Fr(0)), 127, "c* = 16 + 3953 = 3969 -> exact: C = -988.25 gives c* = 3969; n^2 > 15876 -> 127 (126^2 = 15876 is not > 15876)"),
    ("E2", Fr(1), Fr(15873, 8), dict(R=Fr(0), T=Fr(0)), 178, "c* = 16 - 7936.5 = -7920.5; -n^2/4 < c* -> n^2 > 31682; 177^2 = 31329, 178^2 = 31684"),
    ("E3", Fr(1), Fr(7937, 4), dict(R=Fr(0), T=Fr(0)), 179, "c* = 16 - 7937 = -7921; -n^2/4 < -7921 -> n^2 > 31684; 178^2 = 31684 is not > 31684, 179^2 = 32041"),
    ("F1", Fr(128), Fr(0), dict(R=Fr(0), T=Fr(0)), 4048, "box binds: sigma(1 + G_b^2) <= 1/1000 -> n^2 >= 1000 (1 + G_b^2) = 16.385e6; 4047^2 = 16378209, 4048^2 = 16386304"),
    ("D1", Fr(1), Fr(-1000), dict(R=Fr(0), T=Fr(0), extra=lambda n: n != 128), 127, "as A1, with n = 128 forbidden: the first integer is still 127"),
    ("D2", Fr(1), Fr(-1000), dict(R=Fr(0), T=Fr(0), extra=lambda n: n != 127), 128, "as A1, with n = 127 forbidden: the first integer is 128"),
]


def check_planted(rep):
    ok = True
    lines = []
    for name, f, C, pl, want, why in PLANTS:
        got = scan_f(f, [C], 5000, plant=pl)[C]
        dire = None
        # the literal five conditions at the found n and at n - 1
        d_at = certificate_direct(f, C, got, plant=pl) if got else None
        d_before = certificate_direct(f, C, got - 1, plant=pl) if got else None
        good = got == want and d_at is not None and all(d_at) and not all(d_before)
        if "plant-off1" in MUT:
            good = got is not None and got + 1 == want and d_at is not None
        ok = ok and good
        lines.append("%s %s (hand %s)" % (name, got, want))
    rep.check("planted", ok, "; ".join(lines))


TERM_DATA = [  # (eta_0, G_0, zeta_0)
    (45, Fr(1), Fr(1, 4)), (45, Fr(1), Fr(-1, 4)), (100, Fr(3), Fr(1, 5)), (300, Fr(5), Fr(-1, 4)),
    (1000, Fr(30), Fr(1, 4)), (60, Fr(1, 10), Fr(1, 4)), (50, Fr(1, 2), Fr(-1, 10)), (4048, Fr(128), Fr(1, 4)),
]


def _mpf(x):
    import mpmath as mp
    return mp.mpf(x.numerator) / x.denominator


def integrate_datum(n, G0, z0, h, tau_end, g_inf=None):
    """RK4 on system (1) of conical_attraction.md with the huge root from the cubic's coefficients.
    State: ln G, zeta and, as extra components, the integrals of the five terms of rho (and rho)."""
    import mpmath as mp
    s0 = mp.mpf(1) / n**2
    zeta_sign = mp.mpf(1)

    def terms(tau, lnG, zeta):
        sg = s0 * mp.exp(-2 * tau)
        G = mp.exp(lnG)
        g = G * G
        y = 4 + zeta
        om = 2 / y
        a2 = sg * g * sg  # a^2 = sigma b
        b = g * sg
        kap = 1 - b + sg
        mu = 1 + 3 * sg - b + 2 * sg**2 - 6 * b * sg
        c = 1 + 2 * sg
        M = mu + (b - sg) * om
        s = 1 + 2 * sg + (b - sg) * om  # 1 - e, e = first-order value
        for _ in range(12):
            Phi = kap * s**3 - M * s**2 - 4 * a2 * (om**2 - c**2 + 2 * c * s)
            dPhi = 3 * kap * s**2 - 2 * M * s - 8 * a2 * c
            ds = Phi / dPhi
            s -= ds
            if abs(ds) < mp.mpf(10) ** (-(mp.mp.dps - 6)):
                break
        e = 1 - s
        eh = y * y * e
        f = -zeta**2 / 2 + eh / 2 - sg * y * y
        if "int-zeta" in MUT:
            f += zeta / 10
        u = sg * (1 + g)
        # E from the fixed-point identity (d), which has no cancellation; E_direct from its definition
        E = (4 * a2 * ((e + 2 * sg) ** 2 - om**2) / s**2 - (b - sg) ** 2 * om) / kap
        if "E-int-sign" in MUT:
            E = (4 * a2 * ((e + 2 * sg) ** 2 - om**2) / s**2 + (b - sg) ** 2 * om) / kap
        E_dir = e + 2 * sg + (b - sg) * om
        return dict(sg=sg, G=G, g=g, y=y, om=om, e=e, eh=eh, f=f, E=E, E_dir=E_dir, u=u)

    def rhs(tau, v):
        lnG, zeta = v[0], v[1]
        t = terms(tau, lnG, zeta)
        sg, g, y, E = t["sg"], t["g"], t["y"], t["E"]
        out = [sg * y, -2 * zeta + t["f"]]
        z = zeta / sg
        out += [abs(zeta) * (15 + g), zeta * zeta / (2 * sg), 2 * zeta * zeta, abs(y * y * E / (2 * sg))]
        if g_inf is not None:
            rho = -4 * (g - g_inf) - zeta * (15 + g) - zeta * z / 2 - 2 * zeta**2 + y * y * E / (2 * sg)
            out += [4 * abs(g - g_inf), rho]
        return out

    v = [mp.log(_mpf(G0)), _mpf(z0)] + [mp.mpf(0)] * (4 + (2 if g_inf is not None else 0))
    steps = int(round(tau_end / h))
    hh = mp.mpf(h)
    ubar = mp.exp(9 * s0 / 2) * s0 * (1 + _mpf(G0) ** 2)
    track = dict(c=0.0, ehat=0.0, E=0.0, Edir=0.0, ymin=10.0, ymax=0.0)
    tau = mp.mpf(0)
    for i in range(steps):
        k1 = rhs(tau, v)
        k2 = rhs(tau + hh / 2, [x + hh / 2 * k for x, k in zip(v, k1)])
        k3 = rhs(tau + hh / 2, [x + hh / 2 * k for x, k in zip(v, k2)])
        k4 = rhs(tau + hh, [x + hh * k for x, k in zip(v, k3)])
        v = [x + hh / 6 * (a + 2 * b + 2 * c + d) for x, a, b, c, d in zip(v, k1, k2, k3, k4)]
        tau += hh
        if g_inf is None and (i % 10 == 9):
            t = terms(tau, v[0], v[1])
            zc = abs(v[1]) / (mp.mpf("1.14") * (abs(_mpf(z0)) + 50 * ubar * tau) * mp.exp(-2 * tau))
            track["c"] = max(track["c"], float(zc))
            track["ehat"] = max(track["ehat"], float(abs(t["eh"]) / (58 * t["u"])))
            track["E"] = max(track["E"], float(abs(t["E"]) / t["u"] ** 2))
            track["Edir"] = max(track["Edir"], float(abs(t["E_dir"] - t["E"]) / t["u"] ** 2)) if tau < 6 else track["Edir"]
            track["ymin"] = min(track["ymin"], float(t["y"]))
            track["ymax"] = max(track["ymax"], float(t["y"]))
    return v, track, s0


def run_datum(n, G0, z0, h, tau_end):
    """Two integrations at step h: the first for g_inf, the second with the integrals of rho. Returns
    (terms T_i..T_v, I, relative difference of the two routes to c, tracked Theorem A ratios)."""
    import mpmath as mp
    v1, track, s0 = integrate_datum(n, G0, z0, h, tau_end)
    G_end = mp.exp(v1[0])
    g_inf = G_end**2 * mp.exp(2 * (mp.mpf(9) / 4) * s0 * mp.exp(-2 * tau_end))  # tail <= (9/4) sigma_end
    v2, _, _ = integrate_datum(n, G0, z0, h, tau_end, g_inf=g_inf)
    T = [v2[6], v2[2], v2[3], v2[4], v2[5]]  # int 4|g - g_inf|, |zeta|(15+g), zeta^2/(2 sigma), 2 zeta^2, |y^2 E/(2 sigma)|
    I = v2[7]
    sg_end = s0 * mp.exp(-2 * tau_end)
    phi1 = -4 * (g_inf + 7)
    c_a = v2[1] / sg_end - phi1 * (mp.log(n) + tau_end)  # from z = zeta/sigma at the end of the march
    c_b = n * n * _mpf(z0) + 4 * (g_inf + 7) * mp.log(n) + I  # Proposition 6's expression
    return T, I, float(abs(c_a - c_b) / (1 + abs(c_a))), track


def check_terms(rep):
    """Numerical evidence: integrate (1) with the cubic's huge root, compute each of the five term
    integrals of rho along the true solution and compare with R_i .. R_v; c by two routes (the march
    to z at the end, and Proposition 6's expression), whose difference is RK4's and must fall by the
    fourth-order factor when the step is halved."""
    import mpmath as mp
    mp.mp.dps = 50
    h, tau_end = 0.01, 16.0
    worst = [0.0] * 5
    worst_I = 0.0
    worst_c = 0.0
    worst_c2 = 0.0
    min_ratio = 1e9
    tr = dict(c=0.0, ehat=0.0, E=0.0, Edir=0.0, ymin=10.0, ymax=0.0)
    for (n, G0, z0) in TERM_DATA:
        T, I, dc, track = run_datum(n, G0, z0, h, tau_end)
        _, _, dc2, _ = run_datum(n, G0, z0, 2 * h, tau_end)
        worst_c = max(worst_c, dc)
        worst_c2 = max(worst_c2, dc2)
        if dc2 > 1e-10:
            min_ratio = min(min_ratio, dc2 / max(dc, 1e-30))
        a = abs(z0)
        ehi = exp_upper(Fr(9, 4) / (n * n))
        R = [_mpf(x) for x in R_bounds(n, G0, a, ehi)]
        ratios = [float(T[i] / R[i]) if R[i] != 0 else (0.0 if T[i] == 0 else 99.0) for i in range(5)]
        for i in range(5):
            worst[i] = max(worst[i], ratios[i])
        worst_I = max(worst_I, float(abs(I) / sum(R)))
        for k in ("c", "ehat", "E", "Edir"):
            tr[k] = max(tr[k], track[k])
        tr["ymin"] = min(tr["ymin"], track["ymin"])
        tr["ymax"] = max(tr["ymax"], track["ymax"])
        rep.say("  datum eta0=%d G0=%s zeta0=%s: T/R = %s |I|/R = %.3f, c routes differ %.1e (h) %.1e (2h)" % (
            n, G0, z0, " ".join("%.3f" % x for x in ratios), float(abs(I) / sum(R)), dc, dc2))
    ok = all(w <= 1.0 for w in worst) and worst_I <= 1.0 and worst_c <= 1e-6 and min_ratio >= 8 \
        and tr["c"] <= 1.0 and tr["ehat"] <= 1.0 and tr["E"] <= 1.0 and tr["Edir"] <= 1e-20 \
        and 3.5 <= tr["ymin"] and tr["ymax"] <= 4.5
    rep.check("terms", ok, "max T_x/R_x = %s; max |I|/R = %.3f; Theorem A (c) max ratio %.3f, |ehat|/(58u) %.3f, |E|/u^2 %.4f (bar 1), "
              "y in [%.4f, %.4f]; (d) vs definition %.1e (bar 1e-20); c routes differ %.1e at h (bar 1e-6), %.1e at 2h, min ratio %.1f (bar 8)" % (
        ", ".join("%.3f" % w for w in worst), worst_I, tr["c"], tr["ehat"], tr["E"], tr["ymin"], tr["ymax"],
        tr["Edir"], worst_c, worst_c2, min_ratio))


def L45_at(f, n, scaled):
    """L4 and L5 at (f, n) with the direct ln, R scaled by the active mutation or nominal."""
    sg = Fr(1, n * n)
    Ga, Gb = f * (1 - Fr(5, 2) * sg), f * (1 - Fr(3, 2) * sg)
    ehi, elo = exp_upper(Fr(9, 4) * sg), 1 + Fr(7, 4) * sg
    t_lo, t_hi = ln_direct(n)
    glo, ghi = (Ga * elo) ** 2, (Gb * ehi) ** 2
    Rx = R_bounds(n, Gb, Fr(1, 4), ehi, scaled=scaled)
    R = sum(Rx)
    return Fr(n * n, 4) + 4 * (glo + 7) * t_lo - R, -Fr(n * n, 4) + 4 * (ghi + 7) * t_hi + R, Rx


def check_probe(rep):
    """Sensitivity of eta_R to each bound at planted pairs. For each R_x, side 4 or 5 and f, C is put
    inside the window in which halving or dropping R_x lets the condition pass one integer earlier:
    c* = L4_nom(n0) + d on side 4, c* = L5_nom(n0) - d on side 5, d = min(R_x/4, step/4), nominal L4
    and L5 (the active mutation does not enter the window). The nominal first integer is n0 + 1 (the
    condition fails at n0 and holds at n0 + 1, both monotone there); a break of R_x moves it to <= n0."""
    ok = True
    rows = []
    n0 = 700
    for f in (Fr(1), Fr(16)):
        L4a, L5a, _ = L45_at(f, n0, False)
        L4b, L5b, _ = L45_at(f, n0 + 1, False)
        for i, nm in enumerate(["i", "ii", "iii", "iv", "v"]):
            Rx = L45_at(f, n0, False)[2][i]
            for side in (4, 5):
                if side == 4:
                    d = min(Rx / 4, (L4b - L4a) / 4)
                    cs = L4a + d
                else:
                    d = min(Rx / 4, (L5a - L5b) / 4)
                    cs = L5a - d
                C = f * (f * f + 15 - cs) / 4  # c* = f^2 + 15 - 4C/f
                got = scan_f(f, [C], n0 + 10)[C]
                good = got == n0 + 1
                ok = ok and good
                rows.append("R_%s/side%d/f%s: %s" % (nm, side, f, got))
    rep.check("probe", ok, "planted windows, nominal first integer n0 + 1 = %d at all 20 probes; %s" % (n0 + 1, "; ".join(rows[:4]) + " ..."))


def build_table(rep, Fs, Cs, nmax, outpath):
    t0 = time.time()
    rep.say("computing the table for %d F_inf x %d C ..." % (len(Fs), len(Cs)))
    tab = table(Fs, Cs, nmax, log=rep.say)
    rep.say("table done in %.1f s" % (time.time() - t0))
    if outpath:
        with open(outpath, "w") as fh:
            fh.write("F_inf,C,eta_R\n")
            for fs in Fs:
                for c in Cs:
                    fh.write("%s,%s,%s\n" % (fs, c, tab[(fs, c)]))
    return tab


def check_scan_equiv(rep, tab, sample_above=40):
    """The scan's answer against the literal conditions: they hold at eta_R, fail at eta_R - 1, and hold
    on a sample of integers above (an observation of monotonicity, not a proof)."""
    rnd = random.Random(419)
    bad = []
    nchk = 0
    for (fs, cs), n in tab.items():
        if n is None:
            bad.append((fs, cs, "unresolved"))
            continue
        f, C = Fr(fs), Fr(cs)
        at = certificate_direct(f, C, n)
        if "scan-off1" in MUT:
            n += 1  # a deliberately wrong reported value
            at = certificate_direct(f, C, n)
        before = certificate_direct(f, C, n - 1)
        if not all(at) or all(before):
            bad.append((fs, cs, n))
        above = [n + 1, n + 2, n + 7, (3 * n + 1) // 2, 2 * n] + [n + rnd.randrange(3, max(4, n)) for _ in range(sample_above)]
        for m in above:
            nchk += 1
            if not all(certificate_direct(f, C, m)):
                bad.append((fs, cs, "fails above at %d" % m))
                break
    rep.check("scan_equiv", not bad, "%d pairs; literal conditions hold at eta_R, fail at eta_R - 1, hold at %d integers above; bad: %s" % (
        len(tab), nchk, bad[:5]))


def check_eta_equal(rep, tab, refpath):
    ref = {}
    recheck = {}
    with open(refpath) as fh:
        rd = csv.DictReader(fh)
        for row in rd:
            ref[(row["F_inf"], row["C"])] = int(row["eta_R"])
            recheck[(row["F_inf"], row["C"])] = row.get("recheck_1.5_2")
    diff = []
    for k, v in tab.items():
        if ref.get(k) != v:
            diff.append((k, v, ref.get(k)))
    rep.check("eta_equal", not diff, "%d of %d pairs equal to the reference eta_R; first differences: %s" % (
        len(tab) - len(diff), len(tab), diff[:6]))
    # information only: the reference's recheck column, whose meaning is not used here
    same = sum(1 for k in tab if recheck.get(k) not in (None, "") and str(tab[k]) == recheck[k])
    rep.say("info: reference column recheck_1.5_2 equals my eta_R at %d of %d pairs; equals the reference eta_R at %d" % (
        same, len(tab), sum(1 for k in tab if recheck.get(k) == str(ref[k]))))
    ext = [(k, tab[k], ref[k]) for k in tab if ref.get(k) is not None and tab[k] is not None and tab[k] != ref[k]]
    if tab and not diff:
        rep.say("info: table range eta_R %d .. %d" % (min(tab.values()), max(tab.values())))
    return diff


# --------------------------------------------------------------------------------------------
# mutations and the control driver
# --------------------------------------------------------------------------------------------
R_MUTS = {}
for _i, _nm in enumerate(["i", "ii", "iii", "iv", "v"]):
    R_MUTS["R-half-" + _nm] = (_i, Fr(1, 2))
    R_MUTS["R-drop-" + _nm] = (_i, Fr(0))

ALL_MUTS = sorted(list(R_MUTS) + ["R-sign", "cstar-14", "no-log", "box-500", "Gb-low", "int-typo", "ln-bias",
                                    "exp-low", "E-sign", "E-bound-low", "plant-off1", "scan-off1", "int-zeta", "E-int-sign", "Ga-high", "ge4", "ge5"])

# declared after the development runs (see the raw README): mutation -> checks that must fail; the
# mutated tables against the reference (eta_equal) are run separately on the full grid
DECLARED = {
    "R-half-i": ["probe", "terms"], "R-half-ii": ["probe", "terms"], "R-half-iii": ["probe", "terms"],
    "R-half-iv": ["probe", "terms"], "R-half-v": ["probe"],
    "R-drop-i": ["probe", "terms"], "R-drop-ii": ["probe", "terms"], "R-drop-iii": ["probe", "terms"],
    "R-drop-iv": ["probe", "terms"], "R-drop-v": ["probe", "terms"],
    "R-sign": ["planted", "probe"], "cstar-14": ["planted"], "no-log": ["planted"], "box-500": ["planted"],
    "Gb-low": ["planted"], "Ga-high": ["planted"], "ge4": ["planted"], "ge5": ["planted"],
    "plant-off1": ["planted"], "int-typo": ["integrals", "hand_quad"], "int-zeta": ["terms"],
    "E-int-sign": ["terms"], "E-sign": ["algebra"], "E-bound-low": ["E_hand"], "ln-bias": ["ln_enclosure"],
    "exp-low": ["exp_enclosure"], "scan-off1": ["scan_equiv"],
}
CONTROL_CHECKS = {"scan-off1": "scan_equiv"}


def run_controls(args):
    """Run every mutation as a subprocess on its declared checks; a control passes when each declared
    check reports FAIL."""
    bad = []
    union = sorted(set(c for w in DECLARED.values() for c in w))
    cmd = [sys.executable, "-I", os.path.abspath(__file__), "--only=" + ",".join(union),
           "--gridfile=" + args.gridfile, "--grid=tiny"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    print("nominal run of the declared checks: exit %d; %s" % (r.returncode, [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL ")] or "all PASS"),
          flush=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        return 1
    for m, want in DECLARED.items():
        only = ",".join(sorted(set(want)))
        cmd = [sys.executable, "-I", os.path.abspath(__file__), "--mutate=" + m, "--only=" + only,
               "--gridfile=" + args.gridfile, "--grid=tiny"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        failed = [ln.split()[1] for ln in r.stdout.splitlines() if ln.startswith("FAIL ")]
        fired = all(w in failed for w in want) and r.returncode == 1
        print("%s %-12s declared %-22s failed %s" % ("FIRED" if fired else "MISSED", m, ",".join(want), ",".join(failed) or "-"),
              flush=True)
        if not fired:
            bad.append(m)
    print("controls: %d mutations, %d missed: %s" % (len(DECLARED), len(bad), bad))
    return 1 if bad else 0


def apply_mutation(name):
    MUT.add(name)
    if name in R_MUTS:
        i, s = R_MUTS[name]
        RSCALE[i] = s
    if name == "int-typo":
        J2[2] = Fr(1, 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logdir", default=None)
    ap.add_argument("--grid", default="full", choices=["full", "control", "tiny"])
    ap.add_argument("--gridfile", default=None)
    ap.add_argument("--ref", default=None)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--nmax", type=int, default=2_000_000)
    ap.add_argument("--only", default=None, help="comma list of checks to run")
    ap.add_argument("--controls", action="store_true")
    ap.add_argument("--table-only", action="store_true")
    ap.add_argument("--compare", default=None, help="compare this table csv (F_inf,C,eta_R) with --ref and stop")
    args = ap.parse_args()
    if args.controls:
        sys.exit(run_controls(args))
    if args.mutate:
        for m in args.mutate.split(","):
            if m not in ALL_MUTS:
                sys.exit("unknown mutation %s" % m)
            apply_mutation(m)
    rep = Report(args.logdir)
    if args.compare:
        mine = {}
        with open(args.compare) as fh:
            for row in csv.DictReader(fh):
                mine[(row["F_inf"], row["C"])] = None if row["eta_R"] == "None" else int(row["eta_R"])
        check_eta_equal(rep, mine, args.ref)
        fails = rep.failed()
        rep.say("checks: %d run, %d failed: %s" % (len(rep.results), len(fails), fails))
        sys.exit(1 if fails else 0)
    here = os.path.dirname(os.path.abspath(__file__))
    rep.say("conical_params_review.py sha256 %s" % hashlib.sha256(open(__file__, "rb").read()).hexdigest()[:16])
    rep.say("mutations: %s" % (sorted(MUT) or "none"))
    gridfile = args.gridfile
    pairs, Fs, Cs = read_grid(gridfile)
    if args.grid == "control":
        Fs = [f for f in Fs if f in CONTROL_F]
    elif args.grid == "tiny":
        Fs = ["1.0", "128.0"]
        Cs = ["-1000", "0", "1000"]
    only = set(args.only.split(",")) if args.only else None
    want = lambda n: only is None or n in only
    if want("ln_enclosure"):
        check_ln_enclosure(rep)
    if want("exp_enclosure"):
        check_exp_enclosure(rep)
    if want("integrals"):
        check_integrals(rep)
    if want("hand_quad"):
        check_hand_quad(rep)
    if want("algebra"):
        check_algebra(rep)
    if want("E_hand"):
        check_E_hand(rep)
    if want("planted"):
        check_planted(rep)
    if want("probe"):
        check_probe(rep)
    if want("terms"):
        check_terms(rep)
    tab = None
    if want("scan_equiv") or want("eta_equal") or args.table_only:
        outpath = os.path.join(args.logdir, "eta_review%s.csv" % ("_" + args.mutate if args.mutate else "")) if args.logdir else None
        tab = build_table(rep, Fs, Cs, args.nmax, outpath)
    if tab is not None and want("scan_equiv") and not args.table_only:
        check_scan_equiv(rep, tab)
    if tab is not None and want("eta_equal") and args.ref:
        check_eta_equal(rep, tab, args.ref)
    fails = rep.failed()
    rep.say("checks: %d run, %d failed: %s" % (len(rep.results), len(fails), fails))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
