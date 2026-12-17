#!/usr/bin/env python3
"""Does the null pair stay real below the series radius on #427's members? (issue #584)

On the eight conical members of #427 (the even solution and F(0) = 1 with F'(0) = g in 1/10, 1/4, 1/2, 3/4, 1, 2, 4) the pair of null covectors of
#172 is real where h > 0, S11 < 0 and w^2 = -S11/h > 0. With rho = 1, h = eta^2 F'^2 / 2, S11 = Sigma / (4h), w^2 = -Sigma / (4 h^2),
Sigma = F'^2 eta^2 (2 F F'' - F'^2 eta^2 + 2 F'^2) - (F F' + F F'' eta + 2 F'^2 eta)^2 (#374). Here the sign of each is computed on a
grid of 400 points in (0, cap] on each side, cap = 0.95 min(R, R(O+), R(O-)) of #427, by two routes that share only the exact coefficients:

    series  the truncated Laurent polynomial of the quantity (all computed coefficients)
    Pade    the diagonal Pade approximants [n/n], n = 24 .. 34, of its regular part, 120 digits

  taylor      N = 0 exactly through the order the coefficients reach (#375's nser), the imported series is the one of #375 and #427
  printed     the leading coefficients of O+- equal #349's printed closed forms (the imported pipeline is the one of #427)
  identity    h, S11, w^2 of #349's `core` (the pair of #172) equal the closed forms in F, F', F'' above, coefficient by coefficient (exact)
  routes      the signs of F' (h), S11 and w^2 by the series and by Pade agree on every grid point, to the bar declared in the README
  real_pair   h > 0, S11 < 0 and w^2 > 0 on the whole grid by both routes, and on the first cell by the majorant of the series; S11 and w^2
              may touch 0 (a near-zero point) only within 3 cells of the zero of phi2 of #422, never below 0
  sigma422    #422's Theorem 1 on the same grid from the jets (F, F', F'') of each route: Sigma <= 0, and Sigma = 0 only on Z1 or Z2
  joint       O+ and O- do not vanish together on the grid (#427's joint minimum, recomputed)
  ode         N = 0 integrated from eta = +-0.01 to +-cap (#375's OdeSolver): Sigma <= 0 and the zero of phi2 without the series or Pade
  planted     a known zero of w^2, of S11 and of F' planted into member series and into a polynomial shift through `core`, detected
              and located by both routes; a near miss is not flagged
Imported unchanged: from eta1_radius427.py (#427) get_series, obstruction_fraction, qlist, Pade, horner, radius_estimate, majorant_cross,
printed_expect, root_of, MEMBERS, PADE_DPS; through it from conical_closure_eta0.py (#349) Ts, core, INF and from conical_series_radius.py
(#375) get_series, nser, n_terms. New: the Sigma closed forms, the grid, the sign detector, the #422 tests, the planted cases.
Usage: null_pair584.py [--no-controls] [--mutate=NAME] [--only=a,b] [--members=even,1] [--cache=DIR] [--derived=DIR] [--procs=4]
       [--logdir=DIR] [--controls=n1,n2] [--controls-only]. Exit 1 if a check fails or a control does not fire on its target only."""
import math
import os
import pickle
import subprocess
import sys
import time
from fractions import Fraction
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
sys.argv = _argv[:1]  # the imported scripts read sys.argv
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402
import eta1_radius427 as e4  # noqa: E402  (#427: its imports of #349 and #375 are the unchanged ones)
sys.argv = _argv

e0, sr, cc = e4.e0, e4.sr, e4.cc
mp.mp.dps = 60
RAW = os.path.expanduser("~/out584/raw/I584-negative-mass-sprite4")
CACHE = OPTS.get("cache", os.path.join(RAW, "cache"))
DERIVED = OPTS.get("derived", os.path.join(RAW, "derived"))
sr.CACHE = CACHE
e4.SERIES_DIR = CACHE
if MUT == "lead-coef":
    e4.MUT = MUT  # the printed check of #427 expects -g^2/2 for O+'s eta^2 coefficient
MEMBERS = e4.MEMBERS
GRID = 400
CAPF = 0.95
NS = tuple(range(24, 35))
INF = e0.INF

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "taylor-coef": (["taylor"], "a_10 of the series checked by taylor is raised by 1/1000"),
    "lead-coef": (["printed"], "the printed check expects O+'s eta^2 coefficient as -g^2/2 in place of -g^2/3"),
    "sigma-coef": (["identity", "planted"], "the closed form of Sigma in the identity check has (F F' + F F'' eta + 5/2 F'^2 eta)^2"),
    "pade-scale": (["routes", "real_pair", "sigma422", "joint", "ode", "planted"], "the Pade approximants are built from c_k 2^k (the function at 2 eta)"),
    "expect-flip": (["real_pair"], "the expected sign of S11 is positive in place of negative"),
    "samp-sig": (["sigma422"], "the pointwise Sigma has #374's wrong monomial (F'^2 eta in place of 2 F'^2 eta in the second square)"),
    "joint-min": (["joint"], "the joint size is min(|q+|, |q-|) in place of max"),
    "sign-lead": (["planted"], "the sign of a quantity on the grid is read from its leading term only"),
    "ode-coef": (["ode"], "one coefficient of the integrated ODE scaled by 1 + 1e-4 (#375's ode-coef)"),
}
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def members():
    sel = OPTS.get("members")
    return sel.split(",") if sel else MEMBERS


def mpq(c):
    return mp.mpf(c.numerator) / c.denominator


# ---------------------------------------------------------------------------------------------------------------
# the pointwise Sigma of #374 / #422 as seven monomials of (eta, F, F', F'')
# ---------------------------------------------------------------------------------------------------------------
_eta, _F, _F1, _F2 = sp.symbols("eta F F1 F2")


def _monomials(expr):
    P = sp.Poly(sp.expand(expr), _eta, _F, _F1, _F2)
    return [(int(c), m) for m, c in P.terms()]


SIGMA_EXPR = _F1**2 * _eta**2 * (2 * _F * _F2 - _F1**2 * _eta**2 + 2 * _F1**2) - (_F * _F1 + _F * _F2 * _eta + 2 * _F1**2 * _eta) ** 2
SIGMA_BAD_EXPR = _F1**2 * _eta**2 * (2 * _F * _F2 - _F1**2 * _eta**2 + 2 * _F1**2) - (_F * _F1 + _F * _F2 * _eta + _F1**2 * _eta) ** 2
SIG_TERMS = _monomials(SIGMA_BAD_EXPR if MUT == "samp-sig" else SIGMA_EXPR)
assert len(_monomials(SIGMA_EXPR)) == 7


def sigma_scaled(eta, F, F1, F2):
    """(Sigma, scale): Sigma and the sum of the absolute values of its monomials at one point (mp numbers)."""
    tot = mp.mpf(0)
    sc = mp.mpf(0)
    for c, (a, b, d, e) in SIG_TERMS:
        v = c * eta**a * F**b * F1**d * F2**e
        tot += v
        sc += abs(v)
    return tot, sc


# ---------------------------------------------------------------------------------------------------------------
# series of the member: the cached pair series of #349's core, the radii, the cap
# ---------------------------------------------------------------------------------------------------------------
def dump(s):
    return (dict(s.d), s.prec)


def load(t):
    return e0.Ts(dict(t[0]), t[1], Fraction)


def job_core(name):
    """Everything that does not depend on a mutation: the exact series of F, the pair (h, S11, w^2) and O+- of core, the radii, the cap."""
    path = os.path.join(DERIVED, f"core_{name.replace('/', '_')}.pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    t0 = time.time()
    even = name == "even"
    coef = e4.get_series(name)
    ob = e4.obstruction_fraction(coef, e4.root_of(name))
    res = {"name": name, "coef": coef, "pair": {k: dump(ob[k]) for k in ("h", "S11", "w2", "Op", "Om")}}
    step = 2 if even else 1
    z = coef[::2] if even else coef
    res["RF60"] = e4.radius_estimate(z[:61], even)
    res["RF80"] = e4.radius_estimate(z, even, ns=tuple(range(26, 37)))
    res["RO"] = {nm: e4.radius_estimate(e4.qlist(ob[nm], step)[2], even) for nm in ("Op", "Om")}
    res["cap"] = CAPF * min(res["RF60"]["lo"], res["RO"]["Op"]["lo"], res["RO"]["Om"]["lo"])
    res["t"] = time.time() - t0
    os.makedirs(DERIVED, exist_ok=True)
    pickle.dump(res, open(path + ".tmp", "wb"))
    os.replace(path + ".tmp", path)
    return res


def series_F(coef):
    F = e0.Ts({k: c for k, c in enumerate(coef)}, len(coef), Fraction)
    F1 = F.D()
    return F, F1, F1.D()


def sigma_series(F, F1, F2, caprel=1000):
    """Sigma, h, S11, w^2 as Ts, from the jets (F, F', F'') by the closed forms (exact, no pair, no EB)."""
    e0.CAPREL = caprel
    eta1 = e0.Ts({1: Fraction(1)}, INF, Fraction)
    cu = Fraction(5, 2) if MUT == "sigma-coef" else Fraction(2)
    a = F1 * F1
    a2 = a.shift(2)  # eta^2 F'^2
    u = F * F1 + eta1 * F * F2 + eta1 * a * cu
    sg = a2 * (F * F2 * 2 - a2 + a * 2) - u * u
    h = a2 * Fraction(1, 2)
    S11 = sg * h.inv() * Fraction(1, 4)
    w2 = -(S11 * h.inv())
    return {"Sig": sg, "h": h, "S11": S11, "w2": w2}


def job_identity(name):
    """core's h, S11, w2 against the closed forms: (ok, exponent range compared, worst exponent mismatch) per quantity."""
    r = job_core(name)
    F, F1, F2 = series_F(r["coef"])
    cf = sigma_series(F, F1, F2)
    out = {}
    for k in ("h", "S11", "w2"):
        a = load(r["pair"][k])
        b = cf[k]
        lo = min(min(a.d), min(b.d))
        top = min(a.prec, b.prec)
        bad = [n for n in range(lo, top) if a.d.get(n, Fraction(0)) != b.d.get(n, Fraction(0))]
        out[k] = {"lo": lo, "top": top, "bad": bad[:5], "ok": not bad and top - lo > 60, "lead": min(a.d)}
    return name, out


# ---------------------------------------------------------------------------------------------------------------
# the grid: a quantity X = c0 eta^n0 q(x), x = eta^step, q = 1 + q_1 x + ..., by the polynomial and by Pade [n/n]
# ---------------------------------------------------------------------------------------------------------------
class Quant:
    """X = c0 eta^n0 q(x) with q the list of exact coefficients; evaluates q by the polynomial ("poly") or by the Pade [n/n]."""

    def __init__(self, ts, even, ns=NS, nqc=None):
        self.even = even
        self.n0, self.c0, self.q = nqc if nqc is not None else e4.qlist(ts, 2 if even else 1)
        self.qf = [mpq(x) for x in self.q]
        M = len(self.qf) - 1
        self.ns = [n for n in ns if 2 * n <= M]
        qq = [c * 2**k for k, c in enumerate(self.q)] if MUT == "pade-scale" else self.q
        self.pades = {n: e4.Pade(qq, n) for n in self.ns}

    def x_of(self, eta):
        return eta * eta if self.even else eta

    def qv(self, route, eta):
        x = self.x_of(eta)
        return e4.horner(self.qf, x) if route == "poly" else self.pades[route](x)

    def val(self, route, eta):
        return mpq(self.c0) * eta**self.n0 * self.qv(route, eta)


def lead_sign(c0, n0, side):
    return (1 if c0 > 0 else -1) * (side if n0 % 2 else 1)


def sign_of(c0, n0, side, qv):
    """sign of c0 eta^n0 q at eta = side t (0 for q = 0). The mutation sign-lead reads the leading term only."""
    if MUT == "sign-lead":
        qv = 1.0
    return lead_sign(c0, n0, side) * (1 if qv > 0 else -1 if qv < 0 else 0)


def median(v):
    v = sorted(v)
    return v[len(v) // 2]


def grid_eval(Q, cap):
    """{side: {"t": [t_j], "poly": [q_j], "pade": {n: [q_j]}}}, floats, j = 1..GRID."""
    out = {}
    for side in ((1,) if Q.even else (-1, 1)):
        ts = [mp.mpf(cap) * j / GRID for j in range(1, GRID + 1)]
        out[side] = {"t": [float(t) for t in ts], "poly": [float(Q.qv("poly", side * t)) for t in ts],
                     "pade": {n: [float(Q.qv(n, side * t)) for t in ts] for n in Q.ns}}
    return out


def pade_median(d):
    ns = sorted(d)
    return [median([d[n][j] for n in ns]) for j in range(len(d[ns[0]]))]


def pade_split(d):
    """per grid point, the number of Pade orders whose q has a sign different from the median's"""
    med = pade_median(d)
    return [sum(1 for n in d if (d[n][j] > 0) != (med[j] > 0)) for j in range(len(med))]


def sign_changes(sg, ref):
    """cells j (1-based grid index) where the sign sequence ref, sg[0], sg[1], ... changes, or is zero"""
    out, prev = [], ref
    for j, v in enumerate(sg):
        if v == 0 or v != prev:
            out.append(j + 1)
        prev = v if v != 0 else prev
    return out


def locate(Q, route, side, t_lo, t_hi, test):
    """bisection of the first t in (t_lo, t_hi] with test(q) true for the route's q at eta = side t (test is monotone on the cell)"""
    lo, hi = mp.mpf(t_lo), mp.mpf(t_hi)
    for _ in range(60):
        mid = (lo + hi) / 2
        if test(Q.qv(route, side * mid)):
            hi = mid
        else:
            lo = mid
    return float(hi)


def detect(Q, ev, side, cap, routes=("poly", "pade")):
    """Sign changes of X on the grid of one side by each route and their places by bisection of the route's own q.
    {route: [(t_lo, t_hi, place)]}: the cell and the place of each change."""
    out = {}
    ref = lead_sign(Q.c0, Q.n0, side)
    for rt in routes:
        q = ev[side]["poly"] if rt == "poly" else pade_median(ev[side]["pade"])
        sg = [sign_of(Q.c0, Q.n0, side, v) for v in q]
        ch = sign_changes(sg, ref)
        res = []
        for j in ch:
            t_lo = 0.0 if j == 1 else ev[side]["t"][j - 2]
            t_hi = ev[side]["t"][j - 1]
            s_before = ref if j == 1 else sg[j - 2]
            ntest = Q.ns[len(Q.ns) // 2]
            r = "poly" if rt == "poly" else ntest
            place = locate(Q, r, side, t_lo, t_hi, lambda v, sb=s_before: sign_of(Q.c0, Q.n0, side, float(v)) != sb)
            res.append((t_lo, t_hi, place))
        out[rt] = res
    return out


# ---------------------------------------------------------------------------------------------------------------
# Sigma from the jets of a route
# ---------------------------------------------------------------------------------------------------------------
def jets_at(QF, QF1, QF2, route, eta):
    return QF.val(route, eta), QF1.val(route, eta), QF2.val(route, eta)


def sigma_row(eta, F, F1, F2):
    """(Sigma / scale, phi2, d1 / |F|, qq / |F|, F, Sigma, scale) at one point."""
    S, sc = sigma_scaled(eta, F, F1, F2)
    p = eta * F1
    qq = eta**2 * F2 + p
    phi2 = p / F + 2 / ((eta**2 + 1) * (eta**2 + 2))
    d1 = p + 2 * F / (eta**2 + 2)
    return [float(S / sc), float(phi2), float(d1 / abs(F)), float(qq / abs(F)), float(F), float(S), float(sc)]


def zero_cells(vals, ref):
    return [j for j in range(len(vals)) if (vals[j] > 0) != (ref if j == 0 else vals[j - 1] > 0)]


def refine_tangent(QS, QW, QF, QF1, QF2, side, ev_phi, cap):
    """Around the sign change of phi2 (route by route): its place, and on a fine grid of 801 points over the three cells on each side the
    maximum of Sigma / scale and the minimum of q for S11 and w^2, by the polynomial and by Pade 24, 29, 34. None if there is no change."""
    out = {}
    for rt, phi in ev_phi.items():
        zc = zero_cells(phi, True)  # phi2 -> 1 at eta = 0
        if not zc:
            continue
        j = zc[0]  # 0-based index of the first grid point with phi2 < 0
        t_hi = cap * (j + 1) / GRID
        t_lo = cap * j / GRID
        rr = "poly" if rt == "poly" else QF.ns[len(QF.ns) // 2]
        lo, hi = mp.mpf(t_lo), mp.mpf(t_hi)
        for _ in range(60):
            mid = (lo + hi) / 2
            F, F1, _ = jets_at(QF, QF1, QF2, rr, side * mid)
            if side * mid * F1 / F + 2 / ((mid**2 + 1) * (mid**2 + 2)) < 0:
                hi = mid
            else:
                lo = mid
        place = float(hi)
        routes = ["poly"] if rt == "poly" else [n for n in (24, 29, 34) if n in QF.ns]
        best = {}
        for r in routes:
            sm, qs, qw = [], [], []
            for k in range(801):
                t = mp.mpf(cap) * (j + 1 + (k - 400) * 3 / 400) / GRID
                eta = side * t
                F, F1, F2 = jets_at(QF, QF1, QF2, r, eta)
                sm.append(float(sigma_row(eta, F, F1, F2)[0]))
                qs.append(float(QS.qv(r, eta)))
                qw.append(float(QW.qv(r, eta)))
            best[r] = {"sig_max": max(sm), "qS11_min": min(qs), "qw2_min": min(qw),
                       "argmax_t": float(cap) * (j + 1 + (sm.index(max(sm)) - 400) * 3 / 400) / GRID}
        # Sigma / scale at the zero of phi2 times (1 +- eps): a zero of order 2 gives a factor 100 per decade
        rO = "poly" if rt == "poly" else QF.ns[len(QF.ns) // 2]
        zz = mp.mpf(place)
        ords = {}
        for sgn in (1, -1):
            vals = []
            for ex in (2, 3, 4):
                eta = side * zz * (1 + sgn * mp.mpf(10) ** (-ex))
                vals.append(sigma_row(eta, *jets_at(QF, QF1, QF2, rO, eta))[0])
            ords[sgn] = vals
        eta_z = side * zz
        out[rt] = {"place": place, "fine": best, "order": ords, "at_zero": sigma_row(eta_z, *jets_at(QF, QF1, QF2, rO, eta_z))[0],
                   "q_at_zero": (float(QS.qv(rO, eta_z)), float(QW.qv(rO, eta_z)))}
    return out


def job_grid(name):
    """Per quantity the grid values by both routes, both sides; the sign changes; Sigma and phi2 from the jets by both routes."""
    r = job_core(name)
    even = name == "even"
    cap = r["cap"]
    F, F1, F2 = series_F(r["coef"])
    ts = {"F": F, "F1": F1, "F2": F2}
    for k in ("h", "S11", "w2", "Op", "Om"):
        ts[k] = load(r["pair"][k])
    Q = {k: Quant(s, even) for k, s in ts.items()}
    out = {"name": name, "cap": cap, "ev": {}, "chg": {}, "meta": {}, "R": {}, "maj": {}, "sig": {}, "ref": {}}
    for k, q in Q.items():
        out["ev"][k] = grid_eval(q, cap)
        out["meta"][k] = (q.n0, q.c0, len(q.q))
    for k in ("F1", "h", "S11", "w2"):
        out["chg"][k] = {side: detect(Q[k], out["ev"][k], side, cap) for side in out["ev"][k]}
        out["R"][k] = e4.radius_estimate(Q[k].q, even)
        mj = e4.majorant_cross(Q[k].q, 1, mp.mpf(cap) ** 2 if even else mp.mpf(cap))
        out["maj"][k] = None if mj is None else (math.sqrt(float(mj)) if even else float(mj))
    for side in out["ev"]["F"]:
        rows = {}
        for route in ["poly"] + list(Q["F"].ns):
            lst = []
            for t in out["ev"]["F"][side]["t"]:
                eta = side * mp.mpf(t)
                lst.append(sigma_row(eta, *jets_at(Q["F"], Q["F1"], Q["F2"], route, eta)))
            rows[route] = lst
        out["sig"][side] = rows
        phi = {"poly": [x[1] for x in rows["poly"]],
               "pade": [median([rows[n][j][1] for n in Q["F"].ns]) for j in range(GRID)]}
        out["ref"][side] = refine_tangent(Q["S11"], Q["w2"], Q["F"], Q["F1"], Q["F2"], side, phi, cap)
    return out


GRIDS = {}


def run_grids():
    names = members()
    procs = min(int(OPTS.get("procs", 4)), len(names))
    with Pool(procs) as p:
        for r in p.imap(job_grid, names):
            GRIDS[r["name"]] = r


# ---------------------------------------------------------------------------------------------------------------
# the bars, declared in the README of the raw folder before the run of record
# ---------------------------------------------------------------------------------------------------------------
BAR = {
    "near_frac": 0.5,       # routes: for t <= 0.5 cap the series and Pade values agree to ROUTE_NEAR (1 + |q|)
    "route_near": 1e-9,
    "route_tol_abs": 1e-3,  # routes: everywhere |q_series - q_Pade| <= 1e-3 + 0.05 |q_Pade|
    "route_tol_rel": 0.05,
    "nearzero": 1e-4,       # a grid point where either route has |q| below this is a near-zero point
    "neg_tol": 1e-9,        # a near-zero point may not have q below -neg_tol on either route
    "tangent_cells": 3,     # near-zero points of S11 and w2 lie within this many cells of the zero of phi2
    "sig_tol": 1e-9,        # Sigma / scale <= sig_tol (Theorem 1 of #422) everywhere on the grid and the fine grid
    "order_lo": 1.8,        # log10 of Sigma(eps = 1e-2) / Sigma(1e-3), and of 1e-3 / 1e-4: 2 for a zero of order 2
    "order_hi": 2.2,
    "z1": 0.1,              # (|d1| + |q|) / |F| of Z1 stays above this on the grid
    "f_min": 0.1,           # F stays above this (F = 0 is the exception of #422's Proposition)
    "sigma_pair_near": 1e-8,   # |Sigma(jets) - 4 h S11| / scale for t <= 0.5 cap
    "sigma_pair_all": 1e-6,    # and, by the Pade medians, on the whole grid
    "joint": 0.2,           # min over the grid of max(|O+/lead|, |O-/lead|)
    "joint_agree": 1e-3,    # series against Pade of that for t <= 0.8 cap
    "place": 1e-8,          # planted: relative place of a detected sign change
    "ode_F": 1e-6,          # ode: |F - F_Pade| / (1 + |F|)
    "ode_sig": 1e-6,        # ode: |Sigma/scale - Pade's|
    "ode_zero": 1e-6,       # ode: relative place of the zero of phi2
}


def expected_sign(k, c0, n0, side):
    if k in ("F1", "h"):
        return lead_sign(c0, n0, side) if k == "F1" else 1
    return (1 if MUT == "expect-flip" else -1) if k == "S11" else 1


def cells_of(ev_side):
    return range(len(ev_side["t"]))


# ---- taylor, printed, identity ---------------------------------------------------------------------------------
def job_taylor(name):
    r = job_core(name)
    cf = list(r["coef"])
    if MUT == "taylor-coef":
        cf[10] = cf[10] + Fraction(1, 1000)
    M = 120 if name == "even" else len(cf) - 2
    ser = sr.nser(cf, M, sr.n_terms())
    return name, M, len(cf), all(v == 0 for v in ser)


def c_taylor():
    ok = True
    names = members()
    with Pool(min(int(OPTS.get("procs", 4)), len(names))) as p:
        res = p.map(job_taylor, names)
    for nm, M, n, z in res:
        ok &= z
        print(f"    {nm}: N = 0 through eta^{M} with {n} coefficients: {z}")
    check("taylor", ok, "the series of #375 regenerated from the cache solve N = 0 exactly through the order they reach (sr.nser): " + str(ok))


def c_printed():
    ok = True
    for nm in members():
        r = job_core(nm)
        for (o, n), want in e4.printed_expect(nm).items():
            got = r["pair"][o][0].get(n, None)
            good = got == want
            ok &= good
            if not good or nm in ("1", "even"):
                print(f"    {nm} {o} eta^{n}: {got} (printed {want}): {good}")
    check("printed", ok, "O+- of core on the cached series have #349's printed leading coefficients exactly, all members (the imported pipeline "
          "is the one of #427): " + str(ok))


def c_identity():
    ok = True
    names = members()
    with Pool(min(int(OPTS.get("procs", 4)), len(names))) as p:
        res = p.map(job_identity, names)
    for nm, d in res:
        row = []
        for k, v in d.items():
            ok &= v["ok"]
            row.append(f"{k} eta^{v['lo']}..eta^{v['top'] - 1}: {'equal' if v['ok'] else 'DIFFER at ' + str(v['bad'])}")
        print(f"    {nm}: core vs closed form, " + "; ".join(row))
    check("identity", ok, "h, S11 and w^2 of #349's core (the pair of #172) equal the closed forms of F, F', F'' (h = eta^2 F'^2/2, S11 = Sigma/(4h), "
          "w^2 = -S11/h) coefficient by coefficient as exact rationals, over 60 or more orders: " + str(ok))


# ---- routes ------------------------------------------------------------------------------------------------------
def c_routes():
    ok = True
    for nm in members():
        g = GRIDS[nm]
        cap = g["cap"]
        worst = {}
        for k in ("F1", "h", "S11", "w2"):
            n0, c0, _ = g["meta"][k]
            for side, d in g["ev"][k].items():
                med = pade_median(d["pade"])
                split = pade_split(d["pade"])
                sp_ = [sign_of(c0, n0, side, v) for v in d["poly"]]
                sm_ = [sign_of(c0, n0, side, v) for v in med]
                sgn_bad = sum(1 for a, b in zip(sp_, sm_) if a != b)
                split_bad = sum(1 for x in split if x)
                val_bad = 0
                worst_rel = 0.0
                for j, t in enumerate(d["t"]):
                    dq = abs(d["poly"][j] - med[j])
                    tol = BAR["route_tol_abs"] + BAR["route_tol_rel"] * abs(med[j])
                    if t <= BAR["near_frac"] * cap:
                        tol = min(tol, BAR["route_near"] * (1 + abs(med[j])))
                    val_bad += dq > tol
                    worst_rel = max(worst_rel, dq / (BAR["route_tol_abs"] + BAR["route_tol_rel"] * abs(med[j])))
                good = sgn_bad == 0 and split_bad == 0 and val_bad == 0
                ok &= good
                worst[(k, side)] = (sgn_bad, split_bad, val_bad, worst_rel, good)
        bad = {k: v for k, v in worst.items() if not v[4]}
        print(f"    {nm}: {len(worst)} (quantity, side) pairs, sign disagreements {sum(v[0] for v in worst.values())}, Pade order splits "
              f"{sum(v[1] for v in worst.values())}, value bar exceeded {sum(v[2] for v in worst.values())} points; worst |dq| / bar "
              f"{max(v[3] for v in worst.values()):.2g}" + (f"; failing {bad}" if bad else ""))
    check("routes", ok, "the signs of F' (h), S11 and w^2 by the series polynomial and by the Pade median agree at every one of the 400 grid points "
          "per side, no Pade order [n/n], n = 24..34, has the other sign, and the values agree to 1e-9 (1 + |q|) for t <= cap/2 and to "
          "1e-3 + 0.05 |q| on the whole grid: " + str(ok))


# ---- real_pair ----------------------------------------------------------------------------------------------------
REPORT = {}


def c_real_pair():
    ok = True
    for nm in members():
        g = GRIDS[nm]
        cap = g["cap"]
        rep = {}
        for side in g["ev"]["F1"]:
            phi = [median([g["sig"][side][n][j][1] for n in g["sig"][side] if n != "poly"]) for j in range(GRID)]
            zc = zero_cells(phi, True)
            for k in ("F1", "S11", "w2"):
                n0, c0, _ = g["meta"][k]
                d = g["ev"][k][side]
                med = pade_median(d["pade"])
                want = expected_sign(k, c0, n0, side)
                near = []
                bad = 0
                for j in range(GRID):
                    sp_, sm_ = sign_of(c0, n0, side, d["poly"][j]), sign_of(c0, n0, side, med[j])
                    if min(abs(d["poly"][j]), abs(med[j])) < BAR["nearzero"]:
                        near.append(j)
                        # the sign convention of the expected sign applies to the q of the quantity: q >= -neg_tol
                        qexp = want * lead_sign(c0, n0, side)
                        if min(qexp * d["poly"][j], qexp * med[j]) < -BAR["neg_tol"]:
                            bad += 1
                    elif sp_ != want or sm_ != want:
                        bad += 1
                near_ok = True
                if near:
                    near_ok = k in ("S11", "w2") and bool(zc) and all(min(abs(j - z) for z in zc) <= BAR["tangent_cells"] for j in near)
                first = g["maj"][k] is None or g["maj"][k] > cap / GRID
                good = bad == 0 and near_ok and first
                ok &= good
                qmin = min(min(d["poly"]), min(med)) if lead_sign(c0, n0, side) * want > 0 else -max(max(d["poly"]), max(med))
                rep[(side, k)] = {"bad": bad, "near": len(near), "near_ok": near_ok, "first": first, "qmin_signed": qmin, "zc": zc}
        REPORT[nm] = rep
        txt = []
        for (side, k), v in rep.items():
            txt.append(f"{k}{side:+d}: bad {v['bad']}, near-zero {v['near']}{'' if v['near_ok'] else ' (NOT at phi2 zero)'}, min q {v['qmin_signed']:.3g}")
        print(f"    {nm}: " + "; ".join(txt))
    check("real_pair", ok, "on both routes and both sides, F' keeps the sign of its leading term (h > 0), S11 < 0 and w^2 > 0 at every grid point; a point "
          "where either route has |q| < 1e-4 is allowed only for S11 and w^2, within 3 cells of the zero of phi2 (#422's Z2), with q >= -1e-9; "
          "the majorant of each q keeps it away from 0 on the first cell: " + str(ok))


# ---- sigma422 -----------------------------------------------------------------------------------------------------
def c_sigma422():
    ok = True
    for nm in members():
        g = GRIDS[nm]
        cap = g["cap"]
        for side in g["sig"]:
            rows = g["sig"][side]
            ns = [n for n in rows if n != "poly"]
            med = lambda i: [median([rows[n][j][i] for n in ns]) for j in range(GRID)]  # noqa: E731
            sg_p, sg_m = [r[0] for r in rows["poly"]], med(0)
            ph_p, ph_m = [r[1] for r in rows["poly"]], med(1)
            d1_m, qq_m, F_m = med(2), med(3), med(4)
            # Theorem 1
            s1 = max(max(sg_p), max(sg_m)) <= BAR["sig_tol"]
            # Z1: d1 and q vanish together; F != 0
            z1 = min(abs(d1_m[j]) + abs(qq_m[j]) for j in range(GRID)) >= BAR["z1"]
            fpos = min(F_m) >= BAR["f_min"]
            # Z2: the zero of phi2
            zp, zm = zero_cells(ph_p, True), zero_cells(ph_m, True)
            s2 = zp == zm and len(zp) <= 1
            ref = g["ref"][side]
            s3 = True
            line = ""
            if zm:
                rp, rm = ref.get("poly"), ref.get("pade")
                s3 = rp is not None and rm is not None and abs(rp["place"] - rm["place"]) <= 1e-9 * rp["place"]
                if s3:
                    for rt in (rp, rm):
                        for r_, f in rt["fine"].items():
                            s3 &= abs(f["sig_max"]) <= BAR["sig_tol"] and f["qS11_min"] >= -BAR["neg_tol"] and f["qw2_min"] >= -BAR["neg_tol"]
                        s3 &= abs(rt["at_zero"]) <= BAR["sig_tol"] and min(rt["q_at_zero"]) >= -BAR["neg_tol"] and max(abs(x) for x in rt["q_at_zero"]) <= 1e-6
                        for sgn, vals in rt["order"].items():
                            lg = [math.log10(vals[0] / vals[1]), math.log10(vals[1] / vals[2])] if min(abs(v) for v in vals) > 0 and all(v < 0 for v in vals) else [0, 0]
                            s3 &= all(BAR["order_lo"] <= x <= BAR["order_hi"] for x in lg)
                line = (f"; zero of phi2 at |eta| = {rm['place']:.10g} (series {rp['place']:.10g}), fine-grid max Sigma/scale "
                        f"{max(f['sig_max'] for f in rm['fine'].values()):.2e}, Sigma/scale at the zero {rm['at_zero']:.1e} (series {rp['at_zero']:.1e}), q(S11), q(w^2) there {rm['q_at_zero'][0]:.1e}, {rm['q_at_zero'][1]:.1e}, "
                        f"order {[round(math.log10(rm['order'][1][0] / rm['order'][1][1]), 2), round(math.log10(rm['order'][1][1] / rm['order'][1][2]), 2)]}"
                        if s3 else "; refinement FAILED")
            # the jets' Sigma against 4 h S11 of the pair: series route for t <= cap/2, Pade median on the whole grid
            nh, ch, _ = g["meta"]["h"]
            nS, cS, _ = g["meta"]["S11"]
            hm = pade_median(g["ev"]["h"][side]["pade"])
            Sm = pade_median(g["ev"]["S11"][side]["pade"])
            dmax_near, dmax_all = 0.0, 0.0
            sig_m, sc_m = med(5), med(6)
            for j, t in enumerate(g["ev"]["F"][side]["t"]):
                eta = side * t
                pre = 4 * float(ch) * eta**nh * float(cS) * eta**nS
                if t <= BAR["near_frac"] * cap:
                    X = pre * g["ev"]["h"][side]["poly"][j] * g["ev"]["S11"][side]["poly"][j]
                    dmax_near = max(dmax_near, abs(rows["poly"][j][5] - X) / rows["poly"][j][6])
                X = pre * hm[j] * Sm[j]
                dmax_all = max(dmax_all, abs(sig_m[j] - X) / sc_m[j])
            s4 = dmax_near <= BAR["sigma_pair_near"] and dmax_all <= BAR["sigma_pair_all"]
            good = s1 and z1 and fpos and s2 and s3 and s4
            ok &= good
            print(f"    {nm} side {side:+d}: max Sigma/scale {max(sg_m):.3e} (series {max(sg_p):.3e}): {s1}; min (|d1| + |q|)/|F| {min(abs(d1_m[j]) + abs(qq_m[j]) for j in range(GRID)):.3f}: {z1}; "
                  f"min F {min(F_m):.3f}: {fpos}; phi2 zero cells series {zp} Pade {zm}: {s2}; |Sigma - 4hS11|/scale {dmax_near:.1e} (t <= cap/2), "
                  f"{dmax_all:.1e} (all): {s4}{line}")
    check("sigma422", ok, "#422's Theorem 1 on the series' own jets, both routes: Sigma/scale <= 1e-9 at every grid point; Sigma = 0 only on Z1 (d1 = q = 0: excluded, "
          "(|d1| + |q|)/|F| >= 0.1) or Z2 (phi2 = 0): where phi2 changes sign (at most once, same cell by both routes) the fine-grid maximum of "
          "Sigma/scale is within 1e-9 of 0, S11 and w^2 do not go below -1e-9 and Sigma is of order 2 (a factor 100 per decade, 1.8..2.2 in log10); "
          "Sigma of the jets equals 4 h S11 of the pair: " + str(ok))


# ---- joint --------------------------------------------------------------------------------------------------------
def c_joint():
    ok = True
    for nm in members():
        g = GRIDS[nm]
        cap = g["cap"]
        out = []
        for side in g["ev"]["Op"]:
            dp, dm = g["ev"]["Op"][side], g["ev"]["Om"][side]
            mp_, mm_ = pade_median(dp["pade"]), pade_median(dm["pade"])
            f = min if MUT == "joint-min" else max
            jp = [f(abs(dp["poly"][j]), abs(dm["poly"][j])) for j in range(GRID)]
            jd = [f(abs(mp_[j]), abs(mm_[j])) for j in range(GRID)]
            safe = [j for j in range(GRID) if dp["t"][j] <= 0.8 * cap]
            m_pade = min(jd)
            m_poly = min(jp[j] for j in safe)
            agree = max(abs(jp[j] - jd[j]) / (1 + jd[j]) for j in safe)
            good = m_pade >= BAR["joint"] and m_poly >= BAR["joint"] and agree <= BAR["joint_agree"]
            ok &= good
            jt = dp["t"][jd.index(m_pade)]
            REPORT.setdefault(nm, {})[("joint", side)] = (m_pade, jt)
            out.append(f"side {side:+d}: min over the grid {m_pade:.4f} at |eta| = {jt:.4f} (Pade), {m_poly:.4f} (series, t <= 0.8 cap), "
                       f"agreement {agree:.1e}: {good}")
        print(f"    {nm}: " + "; ".join(out))
    check("joint", ok, "O+ and O- do not vanish together: min over the grid of max(|O+/lead|, |O-/lead|) is >= 0.2 by Pade on the whole grid and by the "
          "series for t <= 0.8 cap, the two agreeing to 1e-3 (1 + |q|) there (#427's joint minimum): " + str(ok))


# ---- ode ---------------------------------------------------------------------------------------------------------
def job_ode(name):
    """N = 0 integrated from eta = +-0.01 (the series' state there) to +-cap by #375's DOP853 route (F'' = the real root of the cubic nearest the
    series' F''), every 5th grid point from 0.012 on: Sigma, phi2 from the integrated (F, F', F''), the zero of phi2 on the dense output."""
    from scipy.integrate import solve_ivp
    r = job_core(name)
    even = name == "even"
    cap = r["cap"]
    if MUT == "ode-coef":
        sr.MUT = "ode-coef"
    sol = sr.OdeSolver(sr.n_terms(), r["coef"])
    out = {}
    for side in ((1,) if even else (-1, 1)):
        idx = [j for j in range(5, GRID + 1, 5) if cap * j / GRID >= 0.012]
        xs = [side * cap * j / GRID for j in idx]
        x0 = side * 0.01
        y0 = [sol.ser(x0), sol.ser(x0, 1)]
        sv = solve_ivp(lambda t, y: [y[1], sol.root(t, y[0], y[1])], (x0, xs[-1]), y0, method="DOP853", rtol=1e-13, atol=1e-16, t_eval=xs,
                       dense_output=True)
        assert sv.success and sv.y.shape[1] == len(xs), sv.message
        rows = []
        for i, x in enumerate(xs):
            F, F1 = sv.y[0, i], sv.y[1, i]
            F2 = sol.root(x, F, F1)
            rows.append((idx[i] - 1, sigma_row(mp.mpf(x), mp.mpf(F), mp.mpf(F1), mp.mpf(F2)), F, F1, F2))

        def phi2(x):
            F, F1 = sv.sol(x)
            return x * F1 / F + 2 / ((x * x + 1) * (x * x + 2))
        zero = None
        for a, b in zip(xs[:-1], xs[1:]):
            if phi2(a) > 0 > phi2(b):
                lo, hi = a, b
                for _ in range(80):
                    mid = (lo + hi) / 2
                    if phi2(mid) > 0:
                        lo = mid
                    else:
                        hi = mid
                zero = abs(hi)
                break
        out[side] = {"rows": rows, "zero": zero, "gap": sol.worst_gap, "nroots": sorted(sol.nroots)}
    return name, out


def c_ode():
    ok = True
    names = members()
    with Pool(min(int(OPTS.get("procs", 4)), len(names))) as p:
        res = p.map(job_ode, names)
    for nm, out in res:
        g = GRIDS[nm]
        n0, c0, _ = g["meta"]["F1"]
        for side, d in out.items():
            rows = d["rows"]
            sig = [r[1][0] for r in rows]
            s1 = max(sig) <= BAR["sig_tol"]
            f1 = all(sign_of(c0, n0, side, 1.0) * (1 if r[3] > 0 else -1) > 0 for r in rows)
            dF, dS = 0.0, 0.0
            srows = g["sig"][side]
            ns = [n for n in srows if n != "poly"]
            for j, row, F, F1, F2 in rows:
                Fm = median([srows[n][j][4] for n in ns])
                Sm = median([srows[n][j][0] for n in ns])
                dF = max(dF, abs(F - Fm) / (1 + abs(Fm)))
                dS = max(dS, abs(row[0] - Sm))
            agree = dF <= BAR["ode_F"] and dS <= BAR["ode_sig"]
            zs = g["ref"][side].get("pade", {}).get("place")
            zok = d["zero"] is None if zs is None else (d["zero"] is not None and abs(d["zero"] - zs) <= BAR["ode_zero"] * zs)
            good = s1 and f1 and agree and zok
            ok &= good
            tend = g["ev"]["F"][side]["t"][rows[-1][0]]
            print(f"    {nm} side {side:+d}: {len(rows)} points to |eta| = {tend:.4f}, max Sigma/scale {max(sig):.3e}: {s1}; F' keeps its sign: {f1}; "
                  f"max |F - F_Pade|/(1 + |F|) {dF:.1e}, max |Sigma/scale - Pade's| {dS:.1e}: {agree}; zero of phi2 {d['zero']} against the series' {zs}: {zok}; "
                  f"closest other root of the cubic (relative) {d['gap']:.2g}")
    check("ode", ok, "N = 0 integrated from eta = +-0.01 to +-cap (DOP853, #375's route; the series enters only as the state at 0.01 and in the choice of the cubic's root): "
          "Sigma/scale <= 1e-9 at every 5th grid point, F' keeps its sign, F and Sigma/scale equal the Pade medians (1e-6, 1e-6), and the zero of phi2 equals "
          "the series' to 1e-6 (none where the series has none): " + str(ok))


# ---- planted -----------------------------------------------------------------------------------------------------
def planted_variants(q, xstar):
    """q times a known factor: (label, q', expected [places in x])."""
    s2 = Fraction(1, 10**4)
    lin = [Fraction(1)] + [Fraction(0)] * (len(q) - 1)

    def mul(poly):
        out = [Fraction(0)] * len(q)
        for i, a in enumerate(poly):
            for j, b in enumerate(q):
                if i + j < len(q):
                    out[i + j] += a * b
        return out
    one = [Fraction(1), -1 / xstar]  # 1 - x/x*
    sq = [Fraction(1), -2 / xstar, 1 / xstar**2]  # (1 - x/x*)^2
    return [("zero at x*", mul(one), [xstar]),
            ("double zero lifted by 1e-4 (no zero)", mul([sq[0] + s2, sq[1], sq[2]]), []),
            ("double zero split by 1e-4 (window)", mul([sq[0] - s2, sq[1], sq[2]]), [xstar * (1 - Fraction(1, 100)), xstar * (1 + Fraction(1, 100))])]


def job_plantA(name):
    """A known zero planted in the member's own series of F', S11 and w^2 (q times a polynomial factor), detected by both routes."""
    r = job_core(name)
    even = name == "even"
    cap = r["cap"]
    F, F1, F2 = series_F(r["coef"])
    ts = {"F1": F1, "S11": load(r["pair"]["S11"]), "w2": load(r["pair"]["w2"])}
    # the planted zero at |eta| = 0.6 cap, on the positive side (the only side for the even solution)
    est = Fraction(int(0.6 * cap * 10**6), 10**6)
    xstar = est * est if even else est
    out = []
    for k, s in ts.items():
        n0, c0, q = e4.qlist(s, 2 if even else 1)
        for label, qv, want in planted_variants(q, xstar):
            if k != "w2" and not label.startswith("zero"):
                continue
            Q = Quant(None, even, nqc=(n0, c0, qv))
            ev = grid_eval(Q, cap)
            det = detect(Q, ev, 1, cap)
            want_eta = [math.sqrt(float(w)) if even else float(w) for w in want]
            res = {}
            for rt in ("poly", "pade"):
                got = [p[2] for p in det[rt]]
                good = len(got) == len(want_eta) and all(abs(a - b) <= BAR["place"] * b for a, b in zip(got, want_eta))
                res[rt] = (got, good)
            other = {}
            if not even:
                det2 = detect(Q, ev, -1, cap)
                other = {rt: len(det2[rt]) for rt in det2}
            out.append((name, k, label, want_eta, res, other))
    return out


def planted_poly_exact(F, cap):
    """F as sympy expression in e: exact real roots of Sigma in (-cap, cap) (30 digits) and the roots of F'."""
    e = sp.Symbol("e")
    F1, F2 = sp.diff(F, e), sp.diff(F, e, 2)
    S = sp.expand(F1**2 * e**2 * (2 * F * F2 - F1**2 * e**2 + 2 * F1**2) - (F * F1 + F * F2 * e + 2 * F1**2 * e) ** 2)
    roots = [complex(r_) for r_ in sp.Poly(S, e).nroots(n=30, maxsteps=500)]
    real = sorted(r_.real for r_ in roots if abs(r_.imag) < 1e-12 and 1e-9 < abs(r_.real) < cap)
    f1r = [abs(complex(r_)) for r_ in sp.Poly(F1, e).nroots(n=20)] if sp.degree(F1, e) > 0 else []
    return real, f1r


def job_plantB(label):
    """A polynomial shift through core (exact F): S11 and w^2 change sign where Sigma does; roots of the exact polynomial."""
    e = sp.Symbol("e")
    R = sp.Rational
    es = R(2, 5)
    if label == "window":
        F, even, cap = sp.expand(R(1) - 2 * (e - es) + (e - es) ** 2 / 2 + R(1, 1000) * (e - es) ** 14), False, 0.9
    else:  # even in eta, Sigma < 0 everywhere
        F, even, cap = sp.expand(1 + e**2 / 2 + R(1, 1000) * e**14), True, 0.9
    co = sp.Poly(F, e).all_coeffs()[::-1]
    a = [Fraction(int(c.p), int(c.q)) for c in co]
    e0.CAPREL = 70
    ob = e0.core(a, Fraction, rsgn=-1, exactF=True)
    ts = {"S11": ob["S11"], "w2": ob["w2"]}  # F' is a polynomial here: its Pade matrices are singular, planted A tests F'
    ns = tuple(range(12, 29))
    real, f1r = planted_poly_exact(F, cap)
    res = {"label": label, "even": even, "roots": real, "f1roots": f1r, "cap": cap, "det": {}}
    cf = sigma_series(e0.Ts({k: c for k, c in enumerate(a)}, INF, Fraction), e0.Ts({k: Fraction(k + 1) * c for k, c in enumerate(a[1:])}, INF, Fraction),
                      e0.Ts({k: Fraction((k + 2) * (k + 1)) * c for k, c in enumerate(a[2:])}, INF, Fraction), caprel=70)
    for k in ("S11", "w2"):
        x, y = ob[k], cf[k]
        top = min(x.prec, y.prec, 70)
        lo = min(min(x.d), min(y.d))
        res.setdefault("ident", {})[k] = all(x.d.get(n, 0) == y.d.get(n, 0) for n in range(lo, top)) and top - lo > 40
    for k, s in ts.items():
        Q = Quant(s, even, ns=ns)
        ev = grid_eval(Q, cap)
        res["det"][k] = {side: detect(Q, ev, side, cap) for side in ((1,) if even else (-1, 1))}
        res["ns"] = Q.ns
    return res


def c_planted():
    ok = True
    names = members()
    with Pool(min(int(OPTS.get("procs", 4)), len(names))) as p:
        resA = p.map(job_plantA, names)
    for out in resA:
        nm = out[0][0]
        row = []
        for (_, k, label, want, res, other) in out:
            good = res["poly"][1] and res["pade"][1] and all(v == 0 for v in other.values())
            ok &= good
            row.append(f"{k} [{label}]: expected {[round(w, 6) for w in want]}, series {[round(x, 6) for x in res['poly'][0]]}, "
                       f"Pade {[round(x, 6) for x in res['pade'][0]]}, other side {other or '-'}: {good}")
        print(f"    {nm}:")
        for r in row:
            print("       ", r)
    with Pool(2) as p:
        resB = p.map(job_plantB, ["window", "no_window"])
    for res in resB:
        want_pos = [r_ for r_ in res["roots"]]
        print(f"    polynomial shift through core, {res['label']}: exact real roots of Sigma in (-{res['cap']}, {res['cap']}): "
              f"{[round(r_, 10) for r_ in want_pos]}; core vs closed form (S11, w2): {res['ident']}; F' roots at |eta| {[round(x, 3) for x in res['f1roots']]}; Pade orders {res['ns'][0]}..{res['ns'][-1]}")
        ok &= all(res["ident"].values())
        for k, dd in res["det"].items():
            for rt in ("poly", "pade"):
                got = sorted([(-1) * p_[2] for p_ in dd.get(-1, {}).get(rt, [])] + [p_[2] for p_ in dd[1][rt]])
                if True:
                    good = len(got) == len(want_pos) and all(abs(a - b) <= BAR["place"] * max(abs(b), 1e-3) for a, b in zip(got, want_pos))
                ok &= good
                print(f"        {k}, {rt}: sign changes at {[round(x, 10) for x in got]}: {good}")
    check("planted", ok, "a known sign change is detected by both routes and placed to 1e-8: a zero planted at 0.6 cap in the F', S11 and w^2 series of each member "
          "(q times 1 - x/x*), a window of w^2 < 0 split by 1e-4 (two zeros at x*(1 +- 1/100)), the same without the split (no zero, not flagged), and "
          "the two zeros of Sigma of a polynomial shift through core (exact roots), none for an even shift with Sigma < 0: " + str(ok))


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("taylor", c_taylor, False), ("printed", c_printed, False), ("identity", c_identity, False), ("routes", c_routes, True),
          ("real_pair", c_real_pair, True), ("sigma422", c_sigma422, True), ("joint", c_joint, True), ("ode", c_ode, True), ("planted", c_planted, False)]
CONTROL_MEMBERS = {"taylor-coef": "1,even", "lead-coef": "1,even", "sigma-coef": "1,even", "pade-scale": "1,even", "expect-flip": "1,even",
                   "samp-sig": "1,even", "joint-min": "1,even", "sign-lead": "1,even", "ode-coef": "1,even"}


def report_answer():
    print("\n  The answer: the null pair on (-cap, cap), cap = 0.95 min(R, R(O+), R(O-)) of #427 (|eta|; series and Pade agree on every sign):")
    print("    member | cap | h > 0 (min F'/lead) | eta > 0: min q(S11), min q(w^2), max Sigma/scale | eta < 0: min q(S11), min q(w^2), max Sigma/scale "
          "| eta < 0: zero of phi2 (S11 = w^2 = 0, Sigma of order 2) | min over the grid of max(|O+/lead|, |O-/lead|)")
    for nm in members():
        g = GRIDS[nm]
        rep = REPORT.get(nm, {})
        cols = {}
        for side in g["ev"]["F1"]:
            qm = {}
            for k in ("F1", "S11", "w2"):
                d = g["ev"][k][side]
                qm[k] = min(min(d["poly"]), min(pade_median(d["pade"])))
            sg = max(max(r[0] for r in g["sig"][side]["poly"]), max(median([g["sig"][side][n][j][0] for n in g["sig"][side] if n != "poly"]) for j in range(GRID)))
            ref = g["ref"][side].get("pade")
            cols[side] = (qm, sg, None if not ref else ref["place"])
        qp = cols[1]
        txt = f"{nm} | {g['cap']:.4f} | yes ({min(cols[s][0]['F1'] for s in cols):.3f}) | {qp[0]['S11']:.3g}, {qp[0]['w2']:.3g}, {qp[1]:.3g} | "
        if -1 in cols:
            qn = cols[-1]
            txt += f"{qn[0]['S11']:.3g}, {qn[0]['w2']:.3g}, {qn[1]:.3g} | " + ("none below the cap" if qn[2] is None else f"-{qn[2]:.6f}")
        else:
            txt += "(even in eta) | -"
        jm = min(v[0] for kk, v in rep.items() if isinstance(kk, tuple) and kk[0] == "joint")
        print("    " + txt + f" | {jm:.3f}")
    print("\n  Radius of the series of each quantity itself (#375's estimators on the q_k), against the cap (information; the series route is "
          "only claimed below these):")
    for nm in members():
        g = GRIDS[nm]
        rr = {k: float(g["R"][k]["R"]) for k in ("F1", "S11", "w2")}
        print(f"    {nm}: cap {g['cap']:.4f}; R(F') {rr['F1']:.4f}, R(S11) {rr['S11']:.4f}, R(w^2) {rr['w2']:.4f}; cap / min = {g['cap'] / min(rr.values()):.3f}; "
              f"majorant bound (q != 0 below) F' {g['maj']['F1']}, S11 {g['maj']['S11']}, w^2 {g['maj']['w2']}")


def main():
    t0 = time.time()
    names = [] if "controls-only" in OPTS else [n for n, _, _ in CHECKS if wanted(n)]
    if any(g for n, _, g in CHECKS if n in names):
        run_grids()
    for n, fn, _ in CHECKS:
        if n in names:
            tt = time.time()
            fn()
            print(f"  ({time.time() - tt:.0f} s)", flush=True)
    if all(n in names for n in ("real_pair", "sigma422", "joint")):
        report_answer()
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS)} run, failed: {failed or 'none'} ({time.time() - t0:.0f} s)")
    if MUT:
        print(f"mutation {MUT}: failing set {failed}, declared {MUTATIONS[MUT][0]}")
        sys.exit(1 if failed else 0)
    controls_ok = True
    if "no-controls" not in OPTS and not failed:
        print("\n== Controls: each mutation must make its target checks fail ==", flush=True)
        names_c = OPTS["controls"].split(",") if "controls" in OPTS else list(MUTATIONS)
        for name in names_c:
            want, what = MUTATIONS[name]
            args = [sys.executable, __file__, f"--mutate={name}", f"--only={','.join(want)}", "--procs=" + OPTS.get("procs", "4"),
                    "--members=" + OPTS.get("members", CONTROL_MEMBERS.get(name, "1,even"))]
            for opt in ("cache", "derived"):
                if opt in OPTS:
                    args.append(f"--{opt}={OPTS[opt]}")
            p = subprocess.run(args, capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            controls_ok &= fired
            print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} ({what}): exit {p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        print(f"controls: {'all fired' if controls_ok else 'SOME DID NOT FIRE'}")
    sys.exit(0 if not failed and controls_ok else 1)


if __name__ == "__main__":
    main()
