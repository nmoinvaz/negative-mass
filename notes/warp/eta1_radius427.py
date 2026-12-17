#!/usr/bin/env python3
"""Where the leading terms of O+- dominate (eta_1 of #349) against the series radius R of #375 (issue #427).

O+ = k ^ dk and O- = m ^ dm of the shifts u = F(x/rho) through F(0) = 1 (F'(0) = g) and the even solution are Laurent series in eta
(conical_closure_eta0.md, #349). Their leading terms are the ones #349 prints. Here the series of F come from #375's exact engine to
eta^80 (eta^160 for the even solution), O+- from #349's `core` run with Fraction coefficients, and for each member

    q(x) = O(eta) / (leading term), x = eta (x = eta^2 for the even solution), q = 1 + q_1 x + q_2 x^2 + ...
    eta_1(mu) = the smallest |eta| at which |q - 1| = mu    (the leading term dominates the rest by the margin mu below it)

is located on both sides of eta = 0, for O+ and for O-, by the truncated polynomial and by diagonal Pade approximants, and compared with
R of #375 and with the radius of the O+- series themselves (#375's estimators run on the q_k).

  reuse            R of every member from the first 61 coefficients, #375's estimators unchanged, equals #375's printed R_eta
  taylor           N = 0 through the order the 80 (160) coefficients reach, exactly (#375's nser)
  printed          the leading coefficients of O+- equal #349's printed closed forms in g (and the even numbers), exactly
  planted          the same dominance and radius code on (a) q = (1 - x/rho)^(-1/2), (b) a pair of singularities, (c) S and P of a
                   polynomial shift through core, against closed forms (exact Laurent series, closed-form crossing, poles)
  eta1             polynomial against Pade, truncations M and M - 10, the Pade spread over n; the binding crossing must agree
  coord_near       O+- at eta = +-eta_1/2 from numerical derivatives of explicit covectors (#349's coord_O) against the series
  mirror           the F(0) = -1 series is minus the F(0) = 1 series at -g
Usage: eta1_radius427.py [--no-controls] [--mutate=NAME] [--only=a,b] [--members=even,1] [--cache=DIR] [--procs=4] [--build-cache]
       [--logdir=DIR] [--controls=n1,n2]. With no flag: the checks, then every control in its own process. Exit 1 if a check fails
or a control does not fire on its target only."""
import math
import os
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
from sympy import QQ  # noqa: E402
from sympy.polys.fields import field  # noqa: E402
import conical_closure_eta0 as e0  # noqa: E402
import conical_series_radius as sr  # noqa: E402
sys.argv = _argv

cc = e0.cc
mp.mp.dps = 60
PADE_DPS = 120
MEMBERS = ["even", "1/10", "1/4", "1/2", "3/4", "1", "2", "4"]
KSER = 80  # eta^80 for the family, eta^160 (z^80) for the even solution
MUS = (Fraction(1, 10), Fraction(1, 2), Fraction(9, 10))
MU0 = Fraction(1, 2)  # the declared margin of the answer
GRID = 400
CAPF = 0.95  # a crossing is claimed only below CAPF times the radius estimate
PADE_NS = tuple(range(24, 35))
SERIES_DIR = OPTS.get("cache", os.path.expanduser("~/out427/raw/I427-negative-mass-sprite2/cache"))
sr.CACHE = SERIES_DIR

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "lead-coef": (["printed"], "the printed check expects O+'s eta^2 coefficient as -g^2/2 in place of -g^2/3"),
    "core-dr": (["planted"], "the planted polynomial shift runs through core with d/d rho of a function of eta as +eta f'"),
    "dom-lead": (["planted"], "the rest is taken as the whole q (the leading term included) in place of q - 1"),
    "dom-side": (["planted"], "the positive side of eta is scanned at -t"),
    "pade-scale": (["reuse", "planted"], "#375's Pade estimator is fed c_k 2^k (radius halved)"),
    "poly-drop": (["eta1"], "the truncated polynomial of eta1 loses its 30th coefficient"),
    "taylor-coef": (["taylor"], "a_10 of the series checked by taylor is raised by 1/1000"),
    "coord-u": (["coord_near"], "the coordinate components k_t = alpha - beta u of #349's coord_O"),
    "mirror-sign": (["mirror"], "expects O+-(F(0) = -1, g) = +O+-(F(0) = 1, -g)"),
}

RESULTS = []
if MUT == "pade-scale":
    sr.MUT = "pade-scale"


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def members():
    sel = OPTS.get("members")
    return sel.split(",") if sel else MEMBERS


def fsqrt(q):
    rn, rd = math.isqrt(q.numerator), math.isqrt(q.denominator)
    assert rn * rn == q.numerator and rd * rd == q.denominator, ("not a rational square", q)
    return Fraction(rn, rd)


# ---------------------------------------------------------------------------------------------------------------
# O+- from the exact series of F: #349's core with Fraction coefficients
# ---------------------------------------------------------------------------------------------------------------
def obstruction_fraction(coef, root=None, **kw):
    """O+ = 2h(E + wB) and O- = 2h(E - wB) as Ts with Fraction coefficients. w = sqrt(w2) with the sign of `root`, the square root
    of w2's leading coefficient (f/g on the family, 5/2 on the even solution); None takes the positive root."""
    e0.CAPREL = kw.pop("caprel", 1000)
    ob = e0.core(list(coef), Fraction, **kw)
    v, a0 = ob["w2"].lead()
    r = fsqrt(a0) if root is None else Fraction(root)
    w = ob["w2"].sqrt(r)
    h, E, B = ob["h"], ob["E"], ob["B"]
    ob.update(w=w, Op=(E + w * B) * h * 2, Om=(E - w * B) * h * 2)
    return ob


def root_of(name):
    return Fraction(5, 2) if name == "even" else Fraction(1) / Fraction(name)


def qlist(s, step):
    """(n0, c0, [q_k]) of the Ts s = c0 eta^n0 (1 + q_1 y + ...), y = eta^step, known below s.prec."""
    n0 = min(s.d)
    c0 = s.d[n0]
    assert all((n - n0) % step == 0 for n in s.d), "exponents off the step"
    return n0, c0, [s.d.get(n0 + step * k, Fraction(0)) / c0 for k in range((s.prec - n0 + step - 1) // step)]


def get_series(name, K=KSER):
    c, _, nl = sr.get_series(name, K, sr.n_terms())
    assert not nl
    return c


# ---------------------------------------------------------------------------------------------------------------
# dominance: where |q - 1| reaches mu, by the polynomial and by diagonal Pade approximants
# ---------------------------------------------------------------------------------------------------------------
def mpq(c):
    return mp.mpf(c.numerator) / c.denominator


def horner(qf, x):
    r = mp.mpf(0)
    for c in reversed(qf):
        r = r * x + c
    return r


def rest_of(v):
    """the rest of q below the leading term, q - 1 (the mutation takes the whole q)"""
    return v if MUT == "dom-lead" else v - 1


class Pade:
    """The diagonal Pade approximant [n/n] of 1 + q_1 x + ... from q_0 .. q_2n, mpmath at PADE_DPS digits."""

    def __init__(self, q, n):
        with mp.workdps(PADE_DPS):
            c = [mpq(x) for x in q[:2 * n + 1]]
            A = mp.matrix(n, n)
            b = mp.matrix(n, 1)
            for i in range(n):
                m = n + 1 + i
                for j in range(1, n + 1):
                    A[i, j - 1] = c[m - j]
                b[i] = -c[m]
            sol = mp.lu_solve(A, b)
            self.den = [mp.mpf(1)] + [sol[i] for i in range(n)]
            self.num = [sum(self.den[j] * c[k - j] for j in range(k + 1)) for k in range(n + 1)]

    def __call__(self, x):
        return horner(self.num, x) / horner(self.den, x)


def scan(fun, tmax, mu, n=GRID):
    """The smallest t in (0, tmax] with fun(t) >= mu (fun = |q - 1| on one side), None if none; bisected to 1e-14 relative."""
    prev = mp.mpf(0)
    for j in range(1, n + 1):
        t = tmax * j / n
        if fun(t) >= mu:
            lo, hi = prev, t
            for _ in range(60):
                mid = (lo + hi) / 2
                if fun(mid) >= mu:
                    hi = mid
                else:
                    lo = mid
            return hi
        prev = t
    return None


def grid_values(fun, tmax, n=GRID):
    """fun at 0 and at t = tmax j / n, j = 1..n."""
    return [fun(mp.mpf(0))] + [fun(tmax * j / n) for j in range(1, n + 1)]


def bisect(fun, lo, hi, test):
    for _ in range(60):
        mid = (lo + hi) / 2
        if test(fun(mid)):
            hi = mid
        else:
            lo = mid
    return hi


def first_cross(fun, vals, tmax, mu, n=GRID):
    """The smallest t in (0, tmax] with |fun(t) - 1| >= mu (fun = q on one side, vals its grid values), None if none; bisected."""
    for j in range(1, n + 1):
        if abs(rest_of(vals[j])) >= mu:
            return bisect(fun, tmax * (j - 1) / n, tmax * j / n, lambda v: abs(rest_of(v)) >= mu)
    return None


def first_zero(fun, vals, tmax, n=GRID):
    """The first sign change of the real function fun on (0, tmax] from its grid values, None if none."""
    for j in range(1, n + 1):
        if vals[j] == 0 or (vals[j] < 0) != (vals[0] < 0):
            return bisect(fun, tmax * (j - 1) / n, tmax * j / n, lambda v: (v < 0) != (vals[0] < 0))
    return None


def dominance(q, tmax, sides, mus=MUS, drop=None, pade_ns=None):
    """For each side s in sides and margin mu: the crossing of |q(s t) - 1| = mu by the polynomial (all of q, and q cut 10 lower),
    by Pade [n/n] for n in PADE_NS, and the tail gauge; plus the first zero of q. t in the variable of q (eta, or eta^2)."""
    qf = [mpq(x) for x in q]
    if drop is not None:
        qf[drop] = mp.mpf(0)
    M = len(qf) - 1
    qf10 = qf[:M - 9]
    ns = [n for n in (PADE_NS if pade_ns is None else pade_ns) if 2 * n <= M]
    pades = {n: Pade(q, n) for n in ns}
    out = {}
    for s in sides:
        sg = mp.mpf(-1 if MUT == "dom-side" else s)
        funs = {"poly": lambda t: horner(qf, sg * t), "poly10": lambda t: horner(qf10, sg * t)}
        for n in ns:
            funs[n] = lambda t, pn=pades[n]: pn(sg * t)
        vals = {k: grid_values(f, tmax) for k, f in funs.items()}
        for mu in mus:
            m = mpq(mu)
            r = {k: first_cross(funs[k], vals[k], tmax, m) for k in ("poly", "poly10")}
            r["gauge"] = abs(qf[M] * (sg * r["poly"]) ** M) / m if r["poly"] is not None else None
            r["pade"] = [first_cross(funs[n], vals[n], tmax, m) for n in ns]
            out[(s, mu)] = r
        out[(s, "zero")] = {"poly": first_zero(funs["poly"], vals["poly"], tmax),
                            "pade": [first_zero(funs[n], vals[n], tmax) for n in ns]}
        nmid = ns[len(ns) // 2]
        out[(s, "grid")] = {"poly": [float(v) for v in vals["poly"]], "pade": [float(v) for v in vals[nmid]]}
    return out


def majorant_cross(q, mu, tmax):
    """The smallest t in (0, tmax] with sum_{k >= 1} |q_k| t^k = mu (the rest is below mu |lead| on the whole disc |x| <= t), bisected."""
    a = [abs(mpq(x)) for x in q]
    a[0] = mp.mpf(0)
    f = lambda t: horner(a, t)  # noqa: E731
    if f(tmax) < mpq(mu):
        return None
    return bisect(f, mp.mpf(0), mp.mpf(tmax), lambda v: v >= mpq(mu))


def pade_stats(vals):
    """(median, half-range, count) of the Pade crossings that exist; (None, None, 0) if fewer than 7 of them."""
    v = sorted(float(x) for x in vals if x is not None)
    if len(v) < 7 or len(v) < len(vals) - 2:
        return None, None, len(v)
    med = v[len(v) // 2]
    return med, (v[-1] - v[0]) / 2, len(v)


def radius_estimate(q, even, ns=None):
    """#375's estimators on the list q: (R in eta, lo, hi, verdict, settled L1, settled L2, the L2 and L1 estimates)."""
    l1 = sr.ds_estimates(q)
    l2 = sr.pade_estimate(q) if ns is None else sr.pade_estimate(q, ns=ns)
    vd, s1, s2 = sr.verdict(l1, l2)
    best = l1 if vd == "L1" else l2
    cv = lambda r: sr.to_eta(r, even)  # noqa: E731
    return {"R": cv(best["R"]), "lo": cv(best["lo"]), "hi": cv(best["hi"]), "verdict": vd, "l1": cv(l1["R"]), "l2": cv(l2["R"]),
            "l2half": l2["half"], "angle": l2["angle"]}


# ---------------------------------------------------------------------------------------------------------------
# per-member job (runs in a worker process)
# ---------------------------------------------------------------------------------------------------------------
def member_job(args):
    name, parts, mut = args
    t0 = time.time()
    res = {"name": name}
    even = name == "even"
    coef = get_series(name)
    res["coef_len"] = len(coef)
    res["t_series"] = time.time() - t0
    if "reuse" in parts or "eta1" in parts:
        z = (coef[::2] if even else coef)
        res["RF60"] = radius_estimate(z[:61], even)
        res["RF80"] = radius_estimate(z, even, ns=tuple(range(26, 37)))
    if "taylor" in parts:
        cf = list(coef)
        if mut == "taylor-coef":
            cf[10] = cf[10] + Fraction(1, 1000)
        M = 120 if even else len(cf) - 2
        ser = sr.nser(cf, M, sr.n_terms())
        res["taylor_M"] = M
        res["taylor_zero"] = all(v == 0 for v in ser)
        res["taylor_first"] = next((i for i, v in enumerate(ser) if v != 0), None)
    if parts & {"printed", "eta1", "coord_near"}:
        ob = obstruction_fraction(coef, root_of(name))
        step = 2 if even else 1
        res["O"] = {}
        for nm in ("Op", "Om"):
            n0, c0, q = qlist(ob[nm], step)
            res["O"][nm] = {"n0": n0, "c0": c0, "q": q, "prec": ob[nm].prec,
                            "d": {n: c for n, c in ob[nm].d.items()}}
        res["t_O"] = time.time() - t0
    if "eta1" in parts:
        res["RO"], res["dom"], res["maj"] = {}, {}, {}
        for nm in ("Op", "Om"):
            res["RO"][nm] = radius_estimate(res["O"][nm]["q"], even)
        tmax = CAPF * min(res["RO"]["Op"]["lo"], res["RO"]["Om"]["lo"], res["RF60"]["lo"])
        tmax_x = tmax * tmax if even else tmax
        res["tmax"] = tmax
        drop = 30 if mut == "poly-drop" else None
        for nm in ("Op", "Om"):
            q = res["O"][nm]["q"]
            res["dom"][nm] = dominance(q, mp.mpf(tmax_x), (1,) if even else (1, -1), drop=drop)
            res["maj"][nm] = {mu: majorant_cross(q, mu, mp.mpf(tmax_x)) for mu in MUS}
        res["t_eta1"] = time.time() - t0
    if "coord_near" in parts:
        res["coord"] = coord_job(name, coef, res, mut)
    res["t"] = time.time() - t0
    return res


def coord_job(name, coef, res, mut):
    """O+- at eta = +-eta_1/2 (eta_1: the O+- crossing of mu = 1/2 of the polynomial, or 0.1 if it is not in the run) from #349's
    coord_O on the explicit Taylor polynomial, against the series sum of the same O+-."""
    even = name == "even"
    pts = []
    base = res.get("dom")
    for nm in ("Op", "Om"):
        q = res["O"][nm]["q"]
        if base:
            cands = [r["poly"] for k, r in base[nm].items() if isinstance(k, tuple) and k[1] == MU0 and r["poly"] is not None]
            t = min(cands) if cands else mp.mpf("0.1") ** 2
        else:
            t = mp.mpf("0.1")
        pts.append(t)
    eta1 = math.sqrt(min(pts)) if even else min(pts)
    co = [sp.Rational(c.numerator, c.denominator) for c in coef[:81]]
    fu = e0.explicit_u_poly(co)
    out = []
    plus_sgn = 1
    for sgn in ((1,) if even else (1, -1)):
        eta = sgn * mp.mpf(eta1) / 2
        rv = mp.mpf(1) / 2
        bad = mut == "coord-u"
        On = {"Op": cc.coord_O(fu, eta * rv, rv, plus_sgn, bad), "Om": cc.coord_O(fu, eta * rv, rv, -plus_sgn, bad)}
        for nm in ("Op", "Om"):
            d = res["O"][nm]["d"]
            val = sum(mpq(c) * eta ** n for n, c in d.items()) / rv**3
            out.append((nm, float(eta), float(On[nm]), float(val), float(abs(On[nm] - val) / abs(val))))
    # at the binding crossing itself: |q - 1| from the coordinate route must be mu = 1/2
    cands = [(r["poly"], nm, k[0]) for nm in ("Op", "Om") for k, r in base[nm].items()
             if isinstance(k, tuple) and k[1] == MU0 and r["poly"] is not None]
    t, nm, sd = min(cands, key=lambda c: c[0])
    eta = mp.sqrt(t) if even else sd * t
    rv = mp.mpf(1) / 2
    Oc = cc.coord_O(fu, eta * rv, rv, plus_sgn if nm == "Op" else -plus_sgn, mut == "coord-u") * rv**3
    qc = Oc / (mpq(res["O"][nm]["c0"]) * eta ** res["O"][nm]["n0"])
    out.append((nm + " at eta_1", float(eta), float(abs(qc - 1)), 0.5, float(abs(abs(qc - 1) - mp.mpf(1) / 2))))
    return out


def build_series(name):
    t = time.time()
    get_series(name)
    return name, time.time() - t


# ---------------------------------------------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------------------------------------------
JOBS = {}


def run_jobs(parts):
    names = members()
    todo = [(n, frozenset(parts), MUT) for n in names]
    procs = min(int(OPTS.get("procs", 4)), len(todo))
    with Pool(procs) as p:
        for r in p.imap(member_job, todo):
            JOBS[r["name"]] = r


def printed_expect(name):
    """{(O, exponent in the step of the series): exact value} from #349: the first two coefficients of O+ and O- on F(0) = 1,
    the first three on the even solution."""
    if name == "even":
        return {("Op", 6): Fraction(-288, 3125), ("Op", 8): Fraction(172672, 1328125), ("Om", 2): Fraction(-3712, 125),
                ("Om", 4): Fraction(3641344, 53125)}
    g = Fraction(name)
    c2 = -g**2 / (2 if MUT == "lead-coef" else 3)
    return {("Op", 2): c2, ("Op", 3): g * (12 * g**2 - 1) / 54, ("Om", 0): -4 * (24 * g**2 + 1) / 3,
            ("Om", 1): 2 * (702 * g**4 - 150 * g**2 - 7) / (27 * g)}


def c_reuse():
    printed = {}
    for ln in open(os.path.join(HERE, "conical_series_radius_output.txt")):
        if "R_eta =" in ln and "(series in" in ln:
            nm = ln.split("(series in")[0].strip()
            tail = ln.split("R_eta = ")[1].split(":")[0]
            nums = [float(x) for x in tail.replace("[", " ").replace("]", " ").replace(",", " ").replace(";", " ").split()[:3]]
            printed[nm] = nums
    ok, rows = True, []
    for nm in members():
        R = JOBS[nm]["RF60"]
        want = printed[nm]
        got = [R["R"], R["lo"], R["hi"]]
        rel = max(abs(a - b) / b for a, b in zip(got, want))
        good = rel <= 1e-4
        ok &= good
        rows.append(f"{nm}: R_eta {got[0]:.5g} [{got[1]:.5g}, {got[2]:.5g}] verdict {R['verdict']}, #375 prints {want[0]:.5g} "
                    f"[{want[1]:.5g}, {want[2]:.5g}], worst relative difference {rel:.1e}: {good}")
    for r in rows:
        print("   ", r)
    check("reuse", ok, "#375's estimators (unchanged) on the first 61 coefficients of the exact series regenerated here equal the R_eta "
          "of conical_series_radius_output.txt to 1e-4 relative (the printed digits): " + str(ok))


def c_taylor():
    ok, rows = True, []
    for nm in members():
        r = JOBS[nm]
        good = r["taylor_zero"]
        ok &= good
        rows.append(f"{nm}: N = 0 through eta^{r['taylor_M']} with {r['coef_len']} coefficients: {good}"
                    + ("" if good else f" (first nonzero at eta^{r['taylor_first']})"))
    for r in rows:
        print("   ", r)
    check("taylor", ok, "#375's series regenerated to eta^80 (even: eta^160) solve N = 0 exactly through the order they reach (sr.nser): " + str(ok))


def c_printed():
    ok, rows = True, []
    for nm in members():
        r = JOBS[nm]
        for (o, n), want in printed_expect(nm).items():
            got = r["O"][o]["d"].get(n, None)
            good = got == want
            ok &= good
            rows.append(f"{nm} {o} eta^{n}: {got} (printed {want}): {good}")
    for r in rows:
        print("   ", r)
    check("printed", ok, "O+- from core with Fraction coefficients on the 80-term series have #349's printed coefficients exactly "
          "(O+: eta^2, eta^3 = -g^2/3, g(12 g^2 - 1)/54; O-: eta^0, eta^1 = -4(24 g^2 + 1)/3, 2(702 g^4 - 150 g^2 - 7)/(27 g); even: "
          f"-288/3125 eta^6, 172672/1328125 eta^8, -3712/125 eta^2, 3641344/53125 eta^4): {ok}")


# ---- planted -------------------------------------------------------------------------------------------------
def planted_cases():
    """(label, coefficient list q, closed form q(x) as an mp function, true radius, side set) with known dominance points: closed
    form scanned directly (no series, no Pade)."""
    K = 76
    rho = Fraction(3, 5)
    c1 = sr.poch_series(Fraction(1, 2), 1 / rho, K)
    f1 = lambda x: (1 - x / mpq(rho)) ** (-mp.mpf(1) / 2)  # noqa: E731
    R2 = Fraction(1)
    c2 = sr.pair_series(Fraction(3, 2), R2, 5, 12, K)
    th = mp.atan2(12, 5)
    f2 = lambda x: mp.re((1 - x * mp.expj(th) / mpq(R2)) ** (-mp.mpf(3) / 2))  # noqa: E731
    return [("(1 - x/rho)^(-1/2), rho = 3/5", c1, f1, float(rho)), ("Re (1 - x e^{i th}/R)^(-3/2), R = 1, th = atan(12/5)", c2, f2, float(R2))]


def poly_coeffs(P):
    """Ascending coefficients (mpf) of a sympy field element's numerator or denominator polynomial in one variable."""
    d = {m[0]: Fraction(int(c.numerator), int(c.denominator)) for m, c in P.terms()}
    return [mpq(d.get(k, Fraction(0))) for k in range(max(d) + 1)]


def known_crossing(fun, tmax, side, mu):
    sg = mp.mpf(side)
    return scan(lambda t: abs(fun(sg * t) - 1), tmax, mpq(mu))


def c_planted():
    ok, rows = True, []
    sides = (1, -1)
    mus = (Fraction(1, 10), Fraction(1, 2))
    # (a), (b): closed-form q
    for label, q, fun, Rtrue in planted_cases():
        rad = radius_estimate(q, False)
        rad_ok = abs(rad["R"] - Rtrue) / Rtrue <= sr.TOL["planted_err"]
        ok &= rad_ok
        rows.append(f"{label}: radius by #375's code {rad['R']:.5g} (verdict {rad['verdict']}), true {Rtrue}: {rad_ok}")
        tmax = CAPF * Rtrue
        dom = dominance(q, mp.mpf(tmax), sides, mus=mus)
        for s in sides:
            for mu in mus:
                kc = known_crossing(fun, mp.mpf(tmax), s, mu)
                r = dom[(s, mu)]
                med, half, cnt = pade_stats(r["pade"])
                if kc is None:
                    good = r["poly"] is None and med is None
                    rows.append(f"    side {s:+d} mu {mu}: closed form has no crossing below {CAPF} R; poly {r['poly']}, Pade {med}: {good}")
                else:
                    gp = r["poly"] is not None and abs(r["poly"] - kc) / kc <= 1e-9
                    gd = med is not None and abs(med - float(kc)) / float(kc) <= 1e-6
                    good = gp and gd
                    rows.append(f"    side {s:+d} mu {mu}: closed form {mp.nstr(kc, 12)}, polynomial {mp.nstr(r['poly'], 12) if r['poly'] else None}, "
                                f"Pade median {med if med is None else format(med, '.12g')} ({cnt} n): {good}")
                ok &= good
    # (c) S and P of a polynomial shift through core
    S_ex, P_ex = e0.exact_SP(e0.PLANT_A)
    UP = 56
    a = [e0.rat(c, Fraction) for c in e0.PLANT_A]
    e0.CAPREL = 70
    ob = e0.core(a, Fraction, rsgn=+1 if MUT == "core-dr" else -1, exactF=True)
    h, E, B, w2 = ob["h"], ob["E"], ob["B"], ob["w2"]
    ts = {"S": h * E * 4, "P": (h * h * (E * E - w2 * B * B)) * 4}
    ex = {"S": S_ex, "P": P_ex}
    for nm in ("S", "P"):
        lau = e0.laurent_rational(ex[nm], cc.x, UP)
        s_ = ts[nm]
        n0 = min(lau)
        top = min(s_.prec, UP + 1)
        want = lambda n: Fraction(int(lau.get(n, sp.Integer(0)).p), int(lau.get(n, sp.Integer(0)).q))  # noqa: E731
        same = min(s_.d) == n0 and all(s_.d.get(n, Fraction(0)) == want(n) for n in range(n0, top))
        ok &= same
        rows.append(f"S/P {nm}: Ts series (exact F, degree 8) leading exponent {min(s_.d)} (exact: {n0}), coefficients through eta^{top - 1} equal the "
                    f"exact Laurent series: {same}")
        # the polynomial's own radius and dominance, from the closed form
        Kx, _ = field(cc.x, QQ)
        fq = Kx.from_expr(ex[nm])
        roots = []
        for fac, _ in sp.factor_list(fq.denom.as_expr())[1]:
            if sp.degree(fac, cc.x) > 0:
                roots += [abs(complex(r_)) for r_ in sp.Poly(fac, cc.x).nroots(n=30, maxsteps=500)]
        Rtrue = min(r_ for r_ in roots if r_ > 1e-9)
        c0 = lau[n0]
        cn = poly_coeffs(fq.numer)
        cd = poly_coeffs(fq.denom)
        c0f = mpq(Fraction(int(c0.p), int(c0.q)))
        fun_ex = lambda x, cn=cn, cd=cd, c0f=c0f, n0=n0: horner(cn, x) / horner(cd, x) * x ** (-n0) / c0f  # noqa: E731
        q = [s_.d.get(n0 + k, Fraction(0)) / s_.d[n0] for k in range(top - n0)]
        # the series is known to eta^{top-1}: the dominance by polynomial and Pade needs 2 n <= len(q) - 1
        rad = radius_estimate(q, False, ns=tuple(range(12, 21)))
        rad_ok = abs(rad["R"] - Rtrue) / Rtrue <= sr.TOL["planted_err"] and (rad["verdict"] != "COLLAPSED" or nm == "P")
        ok &= rad_ok
        rows.append(f"S/P {nm}: nearest pole of the exact rational function {Rtrue:.5g}, radius by #375's code {rad['R']:.5g} "
                    f"({rad['verdict']}): {rad_ok}")
        tmax = CAPF * Rtrue
        dom = dominance(q, mp.mpf(tmax), sides, mus=mus, pade_ns=tuple(range(12, 21)))
        for s in sides:
            for mu in mus:
                kc = known_crossing(lambda x: fun_ex(x), mp.mpf(tmax), s, mu)
                r = dom[(s, mu)]
                med, half, cnt = pade_stats(r["pade"])
                if kc is None:
                    good = r["poly"] is None and med is None
                    rows.append(f"    {nm} side {s:+d} mu {mu}: closed form has no crossing below {CAPF} R; poly {r['poly']}, Pade {med}: {good}")
                else:
                    gp = r["poly"] is not None and abs(r["poly"] - kc) / kc <= 1e-6
                    gd = med is not None and abs(med - float(kc)) / float(kc) <= 1e-6
                    good = gp and gd
                    rows.append(f"    {nm} side {s:+d} mu {mu}: closed form {mp.nstr(kc, 12)}, polynomial {mp.nstr(r['poly'], 12) if r['poly'] else None}, "
                                f"Pade median {med if med is None else format(med, '.12g')} ({cnt} n): {good}")
                ok &= good
    for r in rows:
        print("   ", r)
    check("planted", ok, "the dominance and radius code on (a) q = (1 - x/rho)^(-1/2), (b) a singular pair, (c) S = 4hE and P of the polynomial "
          "shift of #349's planted_series through core (exact Laurent coefficients, nearest pole, closed-form crossings at mu = 1/10, 1/2): " + str(ok))


# ---- eta1 -----------------------------------------------------------------------------------------------------
def summarize(name):
    """The numbers of one member: dict with eta_1 per O, side and margin (the Pade median, the polynomial), the binding crossing."""
    r = JOBS[name]
    even = name == "even"
    conv = (lambda t: math.sqrt(t)) if even else (lambda t: t)
    tab = {}
    for nm in ("Op", "Om"):
        dom = r["dom"][nm]
        for (s, mu), d in ((k, v) for k, v in dom.items() if isinstance(k, tuple) and k[1] not in ("zero", "grid")):
            med, half, cnt = pade_stats(d["pade"])
            tab[(nm, s, mu)] = {"poly": None if d["poly"] is None else conv(float(d["poly"])),
                                "poly10": None if d["poly10"] is None else conv(float(d["poly10"])),
                                "pade": None if med is None else conv(med), "half": None if half is None else conv(med + half) - conv(med),
                                "gauge": None if d["gauge"] is None else float(d["gauge"]), "n": cnt}
        for s in ((1,) if even else (1, -1)):
            z = dom[(s, "zero")]
            med, half, cnt = pade_stats(z["pade"])
            tab[(nm, s, "zero")] = {"poly": None if z["poly"] is None else conv(float(z["poly"])), "pade": None if med is None else conv(med), "n": cnt}
    return tab


def binding(tab, mu=MU0, which=("Op", "Om")):
    best = None
    for (nm, s, m), v in tab.items():
        if m == mu and nm in which:
            t = v["pade"] if v["pade"] is not None else v["poly"]
            if t is not None and (best is None or t < best[0]):
                best = (t, nm, s, v)
    return best


JOINT_SAFE = int(GRID * 0.8 / CAPF)  # grid index of 0.8 R_ref, where the polynomial's tail is small


def joint(name):
    """min over both sides and the grid in (0, tmax] of max(|q_+|, |q_-|) (q = O / its leading term): (value, |eta| of the minimum,
    side) for the polynomial and for the Pade [n/n] at the middle n, on the grid points up to 0.8 R_ref ('safe', both) and up to the
    cap (Pade only). Closure needs O+ = O- = 0 at one eta, i.e. both q vanish."""
    r = JOBS[name]
    even = name == "even"
    out = {}
    for key, kind, top in (("poly", "poly", JOINT_SAFE), ("pade", "pade", JOINT_SAFE), ("pade_full", "pade", GRID)):
        best = None
        for s in ((1,) if even else (1, -1)):
            gp, gm = r["dom"]["Op"][(s, "grid")][kind], r["dom"]["Om"][(s, "grid")][kind]
            tmax = r["tmax"] ** 2 if even else r["tmax"]
            for j in range(1, top + 1):
                v = max(abs(gp[j]), abs(gm[j]))
                if best is None or v < best[0]:
                    t = tmax * j / GRID
                    best = (v, math.sqrt(t) if even else t, s)
        out[key] = best
    return out


def c_eta1():
    ok, rows = True, []
    for nm in members():
        tab = summarize(nm)
        JOBS[nm]["tab"] = tab
        b = binding(tab)
        if b is None:
            good = False
            rows.append(f"{nm}: no crossing of mu = 1/2 in the disc: not located")
        else:
            t, o, s, v = b
            gp = v["poly"] is not None and v["gauge"] is not None and v["gauge"] <= 1e-4
            agree = gp and abs(v["poly"] - v["pade"]) <= 1e-3 * t and v["poly10"] is not None and abs(v["poly10"] - v["poly"]) <= 1e-6 * t
            tight = v["half"] is not None and v["half"] <= 1e-3 * t
            good = agree and tight
            rows.append(f"{nm}: binding crossing at mu = 1/2: {o} side {s:+d}, eta_1 = {t:.6g} (polynomial {v['poly']}, M - 10 {v['poly10']}, "
                        f"tail gauge {v['gauge']}, Pade half-range {v['half']}): {good}")
        # the majorant crossing (the rest below mu on the whole disc) cannot exceed the real-axis crossing
        conv = (lambda t: math.sqrt(float(t))) if nm == "even" else (lambda t: float(t))
        for o in ("Op", "Om"):
            for mu in MUS:
                mj = JOBS[nm]["maj"][o][mu]
                real = [v["poly"] for (o2, s2, m2), v in tab.items() if o2 == o and m2 == mu and v["poly"] is not None]
                rm = min(real) if real else None
                cons = (mj is None) or (rm is None) or (conv(mj) <= rm * (1 + 1e-9))
                cons &= not (mj is None and rm is not None)
                if not cons:
                    good = False
                    rows.append(f"    {o} mu {mu}: majorant crossing {mj} above the real-axis crossing {rm}")
        # the joint size of the pair: closure needs q_+ = q_- = 0 at the same eta
        jt = joint(nm)
        JOBS[nm]["joint"] = jt
        if jt["poly"] is None or abs(jt["poly"][0] - jt["pade"][0]) > 1e-3 * max(jt["pade"][0], 1e-12):
            good = False
            rows.append(f"    joint minimum of max(|q+|, |q-|): polynomial {jt['poly']}, Pade {jt['pade']} disagree")
        # every other crossing: Pade spread
        for (o, s, mu), v in sorted(tab.items(), key=lambda kv: str(kv[0])):
            if mu == "zero" or v["pade"] is None:
                continue
            tight = v["half"] is not None and v["half"] <= 1e-2 * v["pade"]
            if not tight:
                good = False
                rows.append(f"    {o} side {s:+d} mu {mu}: Pade half-range {v['half']} not within 1e-2 of {v['pade']}")
        ok &= good
    for r in rows:
        print("   ", r)
    check("eta1", ok, "for every member the binding crossing (the smallest of O+-, both sides) of mu = 1/2 is located below 0.95 of the "
          "smaller radius estimate, the polynomial (tail gauge <= 1e-4) agrees with the Pade median to 1e-3 and with the polynomial cut 10 "
          "lower to 1e-6, and the Pade half-range over n = 24..34 is <= 1e-3 of it (<= 1e-2 for every other crossing found): " + str(ok))


def cross_of(tab, o, s, mu):
    v = tab.get((o, s, mu))
    if v is None:
        return None
    return v["pade"] if v["pade"] is not None else v["poly"]


def report_eta1():
    fm = lambda v: "none" if v is None else f"{v:.4f}"  # noqa: E731
    print("\n  The answer: eta_1 at mu = 1/2 (the smallest |eta| at which |O - lead| = |lead|/2, over O+, O- and both signs of eta) against R:")
    print("    member | R of #375 [lo, hi] | R, 80 terms | R(O+), R(O-) | eta_1 | by | eta_1 / R | eta_1 / R_lo | eta_1 / R, 80 terms | "
          "eta_1 / min R(O) | eta_1, whole disc | cap 0.95 min(R)")
    for nm in members():
        r = JOBS[nm]
        tab = r["tab"]
        rf, rf8 = r["RF60"], r["RF80"]
        b = binding(tab)
        mj = [r["maj"][o][MU0] for o in ("Op", "Om") if r["maj"][o][MU0] is not None]
        majv = (math.sqrt(float(min(mj))) if nm == "even" else float(min(mj))) if mj else None
        rom = min(r["RO"]["Op"]["R"], r["RO"]["Om"]["R"])
        print(f"    {nm} | {rf['R']:.4f} [{rf['lo']:.4f}, {rf['hi']:.4f}] | {rf8['R']:.4f} | {r['RO']['Op']['R']:.4f}, {r['RO']['Om']['R']:.4f} | "
              f"{b[0]:.4f} | {b[1]} {b[2]:+d} | {b[0] / rf['R']:.3f} | {b[0] / rf['lo']:.3f} | {b[0] / rf8['R']:.3f} | {b[0] / rom:.3f} | "
              f"{fm(majv)} | {r['tmax']:.4f}")
    print("\n  eta_1(mu) by O and sign of eta (none: |O - lead| < mu |lead| on the whole interval below the cap), and the first real zero of O:")
    for nm in members():
        tab = JOBS[nm]["tab"]
        sides = (1,) if nm == "even" else (-1, 1)
        for o in ("Op", "Om"):
            cols = []
            for mu in MUS:
                cols.append(f"mu {mu}: " + " / ".join(fm(cross_of(tab, o, s, mu)) for s in sides))
            zs = " / ".join(fm(cross_of(tab, o, s, "zero")) for s in sides)
            print(f"    {nm} {o} ({'eta > 0' if nm == 'even' else 'eta < 0 / eta > 0'}): " + "; ".join(cols) + f"; zero: {zs}")
    print("\n  Both O+ and O- small at one eta (closure needs both zero): min over the interval below the cap of max(|O+/lead|, |O-/lead|):")
    for nm in members():
        jt = JOBS[nm]["joint"]
        print(f"    {nm}: up to 0.8 R_ref: polynomial {jt['poly'][0]:.4f} at |eta| = {jt['poly'][1]:.4f}, Pade {jt['pade'][0]:.4f} at {jt['pade'][1]:.4f}; "
              f"up to the cap: Pade {jt['pade_full'][0]:.4f} at {jt['pade_full'][1]:.4f}")


# ---- coord_near ------------------------------------------------------------------------------------------------
def c_coord_near():
    ok, rows, worst = True, [], 0.0
    for nm in members():
        for o, eta, a, b, rel in JOBS[nm]["coord"]:
            good = rel <= 1e-8
            ok &= good
            worst = max(worst, rel)
            if "at eta_1" in o:
                rows.append(f"{nm} binding crossing {o} (eta_1 = {eta:+.8g}): |O/lead - 1| = {a:.10g} from the coordinate route (declared 1/2), "
                            f"difference {rel:.1e}: {good}")
            else:
                rows.append(f"{nm} eta = {eta:+.5g}, rho = 1/2: {o} = {a:.10g} (series {b:.10g}), relative difference {rel:.1e}: {good}")
    for r in rows:
        print("   ", r)
    check("coord_near", ok, "k = u_rho (L2 +- w L1) from numerical derivatives (cc.coord_O, no E and no B) of the explicit Taylor polynomial "
          f"(81 coefficients) at eta = +-eta_1/2, times rho^3 = 1/8, against the O+- series: agree to 1e-8; and at the binding crossing eta_1 itself |O/lead - 1| = 1/2 to 1e-8 (worst {worst:.1e}): {ok}")


# ---- mirror -----------------------------------------------------------------------------------------------------
def c_mirror():
    K = 30
    terms = sr.n_terms()
    ok, rows = True, []
    for g in (Fraction(1, 2), Fraction(2)):
        res = {}
        for f0, gg in ((Fraction(-1), g), (Fraction(1), -g)):
            c0, sch = sr.member_schedule(("fam", f0, gg), K)
            coef, _, nl = sr.solve_series(c0, sch, terms)
            assert not nl
            ob = obstruction_fraction(coef, f0 / gg, caprel=200)
            res[(f0, gg)] = ob
        a, b = res[(Fraction(-1), g)], res[(Fraction(1), -g)]
        sgn = 1 if MUT == "mirror-sign" else -1
        for nm in ("Op", "Om"):
            top = min(a[nm].prec, b[nm].prec)
            good = top > 10 and all(a[nm].d.get(n, 0) == sgn * b[nm].d.get(n, 0) for n in range(min(a[nm].d), top))
            ok &= good
            rows.append(f"g = {g}: {nm}(F(0) = -1, g) = {'+' if sgn > 0 else '-'}{nm}(F(0) = 1, -g) through eta^{top - 1}: {good}")
    for r in rows:
        print("   ", r)
    check("mirror", ok, "O+- of F(0) = -1 at g equal minus O+- of F(0) = 1 at -g, coefficient by coefficient (K = 30), so the F(0) = -1 "
          "members and the F'(0) < 0 members share the eta_1 of the F(0) = 1, g > 0 members up to eta -> -eta: " + str(ok))


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("reuse", c_reuse, {"reuse"}), ("taylor", c_taylor, {"taylor"}), ("printed", c_printed, {"printed"}),
          ("planted", c_planted, set()), ("eta1", c_eta1, {"eta1"}), ("coord_near", c_coord_near, {"eta1", "coord_near"}),
          ("mirror", c_mirror, set())]


def main():
    t0 = time.time()
    if "build-cache" in OPTS:
        os.makedirs(SERIES_DIR, exist_ok=True)
        with Pool(min(int(OPTS.get("procs", 4)), len(members()))) as p:
            for n, t in p.imap_unordered(build_series, members()):
                print(f"series {n}: {t:.0f} s", flush=True)
        return
    names = [n for n, _, _ in CHECKS if wanted(n)]
    parts = set().union(*[p for n, _, p in CHECKS if n in names])
    if parts:
        run_jobs(parts)
    for n, fn, _ in CHECKS:
        if n in names:
            tt = time.time()
            fn()
            print(f"  ({time.time() - tt:.0f} s)", flush=True)
            if n == "eta1":
                report_eta1()
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS)} run, failed: {failed or 'none'} ({time.time() - t0:.0f} s)")
    if MUT:
        print(f"mutation {MUT}: failing set {failed}, declared {MUTATIONS[MUT][0]}")
        sys.exit(1 if failed else 0)
    controls_ok = True
    if "no-controls" not in OPTS and not failed:
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        names_c = OPTS["controls"].split(",") if "controls" in OPTS else list(MUTATIONS)
        for name in names_c:
            want, what = MUTATIONS[name]
            args = [sys.executable, __file__, f"--mutate={name}", f"--only={','.join(want)}", "--procs=" + OPTS.get("procs", "4")]
            if "members" in OPTS:
                args.append("--members=" + OPTS["members"])
            else:
                args.append("--members=" + CONTROL_MEMBERS.get(name, "1,even"))
            p = subprocess.run(args, capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            extra = [f for f in fails if f not in want]
            controls_ok &= fired and not extra
            print(f"[{'FIRED' if fired and not extra else 'SILENT' if not fired else 'EXTRA'}] --mutate={name} ({what}): exit "
                  f"{p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        print(f"controls: {'all fired on target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)


CONTROL_MEMBERS = {"lead-coef": "1,even", "pade-scale": "1,even", "poly-drop": "1,even", "taylor-coef": "1,even", "coord-u": "1,even",
                   "core-dr": "1", "dom-lead": "1", "dom-side": "1", "mirror-sign": "1"}

if __name__ == "__main__":
    main()
