#!/usr/bin/env python3
"""Independent numerical check of #172's actual-solution step (jets_num, coord_num, mirror), issue #372.

Setting (conical_closure.md, #172): u = F(x/rho), N(eta, F, F', F'') = 8 rho^6 det R_3 = 0 is a second-order ODE for F; the
closure obstruction rho^3 O+- is the dt ^ dx ^ d rho coefficient of k ^ dk and m ^ dm for the null pair (k, m) of the Ricci
block, and #347's series gives rho^3 O+ = -64 F^3 eta^-4 + ..., rho^3 O- = 64 F eta^-4 + .... #172 integrated N = 0 inward from
#159's series at eta = 1000 and compared O+- from the integrated jets with the series at eta = 200, 100. This script repeats
that step with other code.

Own code here: (1) N as a polynomial in (eta, G, F', F''), from the det R_3 of #347's Ricci block (not from #159's typed N, not
from #172's); (2) an integrator, Gragg-Bulirsch-Stoer (modified midpoint, Richardson extrapolation in h^2, error-controlled
step halving) in mpmath at 40 digits, not mpmath.odefun; (3) F''' by implicit differentiation of N = 0, with the partial
derivatives of N from sympy and, as a second route, a five-point finite difference of F'' along the integrated flow; (4) the
evaluation of O+- from the jets (G, F', F'', F''') by forward-mode (dual-number) differentiation in eta of the Ricci entries,
fed to #347's own pair (pair_ser) and Frobenius (frob_rho1) functions; (5) the planted cases, the mirror, the comparison with
the printed numbers of #172, the eta_R report.

Shared (README of the raw folder): #159's series (formal_series of conical_limit.py, whose K <= 8 part equals #347's typed
table, check start_series), #347's block_polys / pair_ser / frob_rho1 / jets_rho1 / obstruction_ser / ser_value, the metric,
sympy and mpmath. Not read and not imported: #172's conical_closure.py (jets_num, coord_num, mirror).

Checks, in order (the planted ones first, nothing of (F_inf, C) is read before them):
  ode_n          N from det R_3 = A0 + nu^2 A1 + nu^4 A2 symbolically; its sympy partials against central differences
  planted_rk     the integrator on y'' = (y - t^2)(cos^2 t - sin t) + 2, y = exp(sin t) + t^2, t = ln 1000 -> ln 100
  planted_manuf  the integrator, q-root, and F''' on N - c(eta) = 0 with the exact solution G_p (c from N at G_p)
  start_series   #159's table = #347's typed table (n <= 8); the series start has residual N of the predicted order
  pair_planted   O+- from exact series jets (F''' by differentiating the series) against the series values; remainder falls
  actual         the four (F_inf, C): N = 0 integrated from eta = 1000 (K = 8 and K = 13 start), O+- at eta = 200, 100 against
                 the K = 8 series, 1e-8 relative
  start_trunc    the K = 8 start against the K = 13 start
  f3_fd          F''' by implicit differentiation against a five-point difference of F'' along the flow
  mirror         the same at -eta (u = F(-x/rho) at -x), unordered pair, the four pairs
  compare172     my numbers against the printed table of #172, digit by digit
  eta_r          report only: eta_R of #180 for each pair, on the grid or not
Usage: conical_actual_ind.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--logdir=DIR] [--sercache=FILE]
Exit 1 if a check fails or a control does not fire on exactly its declared checks."""
import hashlib
import os
import re
import subprocess
import sys
import time
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

# name: (checks that must fail, what the mutation does); the declared sets are the effects computed in the development runs
MUTATIONS = {}

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")

_argv, sys.argv = sys.argv, [sys.argv[0]]  # the imported scripts parse sys.argv at import
import conical_closure_ind as ci  # noqa: E402  (#347)
import conical_limit as cl  # noqa: E402  (#159)
sys.argv = _argv
ci.MUT = None
ci.ONLY = None
TYPED8 = dict(ci.SERIES159)  # #347's typed table, before any extension
# #347's own mutations of pair_ser and frob_rho1, applied to the numerical evaluator only (CI_NUM) or also to the series
# pipeline that gives the reference values (CI_SER): a shared fault cancels in every comparison with the series
CI_NUM = {"ci-frob": "frob-rho", "ci-vieta": "pair-vieta", "ci-frob-shared": "frob-rho"}
CI_SER = {"ci-frob-shared": "frob-rho"}

DPS = 40
mp.mp.dps = DPS
PAIRS = [(sp.Integer(1), sp.Integer(0)), (sp.Integer(-1), sp.Integer(2)), (sp.Rational(1, 3), sp.Integer(-1)),
         (sp.Integer(2), sp.Rational(1, 2))]
ETAS = (200, 100)
ETA0 = 1000
ACC = mp.mpf(10) ** -8  # acceptance of the task


def pname(pr):
    return f"({pr[0]}, {pr[1]})"


# ================================================================ dual numbers (forward-mode differentiation in eta)
class Dual:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    @staticmethod
    def c(o):
        return o if isinstance(o, Dual) else Dual(o, 0)

    def __add__(s, o):
        o = Dual.c(o)
        return Dual(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __sub__(s, o):
        o = Dual.c(o)
        return Dual(s.a - o.a, s.b - o.b)

    def __rsub__(s, o):
        return Dual.c(o) - s

    def __mul__(s, o):
        o = Dual.c(o)
        return Dual(s.a * o.a, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def __neg__(s):
        return Dual(-s.a, -s.b)

    def __truediv__(s, o):
        o = Dual.c(o)
        return Dual(s.a / o.a, (s.b * o.a - s.a * o.b) / (o.a * o.a))

    def __rtruediv__(s, o):
        return Dual.c(o) / s

    def sqrt(s):
        r = mp.sqrt(s.a)
        return Dual(r, s.b / (2 * r))


# ================================================================ N from det R_3, as a polynomial and its partials
EG, GG, F1G, F2G = sp.symbols("eta G F1 F2")


@lru_cache(None)
def n_expr():
    """8 det R_3 at rho = 1 for u = F(x/rho): the (t, x, rho) block of #347's own Ricci tensor with the jets of F(x/rho)."""
    sub = dict(zip(ci.JETS, ci.jets_rho1(GG, F1G, F2G, EG)))
    ent = {k: sp.expand(P.as_expr().subs(sub, simultaneous=True)) for k, P in ci.block_polys().items()}
    a, b, c, d, f, g = ent[(0, 0)], ent[(0, 1)], ent[(0, 2)], ent[(1, 1)], ent[(1, 2)], ent[(2, 2)]
    return sp.expand(8 * (a * (d * g - f * f) - b * (b * g - f * c) + c * (b * f - d * c)))


def terms_of(poly):
    return [(mon, int(c.p), int(c.q)) for mon, c in sp.Poly(poly, EG, GG, F1G, F2G).terms()]


@lru_cache(None)
def n_terms():
    e = n_expr()
    return {"N": terms_of(e), "eta": terms_of(e.diff(EG)), "G": terms_of(e.diff(GG)), "F1": terms_of(e.diff(F1G)),
            "F2": terms_of(e.diff(F2G))}


def ev(terms, args):
    """Sum of p/q * prod args[i]^mon[i] for mpf or Dual args."""
    pw = {}
    acc = None
    for mon, p, q in terms:
        t = None
        for i, k in enumerate(mon):
            if k:
                if (i, k) not in pw:
                    v = args[i]
                    r = v
                    for _ in range(k - 1):
                        r = r * v
                    pw[(i, k)] = r
                t = pw[(i, k)] if t is None else t * pw[(i, k)]
        c = mp.mpf(p) / q
        t = c if t is None else t * c
        acc = t if acc is None else acc + t
    return acc if acc is not None else mp.mpf(0)


@lru_cache(None)
def q_terms():
    """The coefficients of q^k, k = 0..3, of N(eta = 1/nu, G, F1 = p nu, F2 = (q - p) nu^2) as terms in (G, p, nu)."""
    p, q, nu = sp.symbols("p q nu")
    th = sp.expand(n_expr().subs({F1G: nu * p, F2G: nu**2 * (q - p), EG: 1 / nu}))
    P = sp.Poly(th, GG, p, q, nu)  # raises if a negative power of nu survives
    out = {k: [] for k in range(4)}
    for (eg, ep, eq, en), c in P.terms():
        out[eq].append(((eg, ep, en), int(c.p), int(c.q)))
    return out


@lru_cache(None)
def q_prep(dps):
    """q_terms() with the rational coefficients as mpf at the working precision, and the highest powers needed."""
    with mp.workdps(dps):
        qt = q_terms()
        co = [[(eg, ep, en, mp.mpf(p) / q) for (eg, ep, en), p, q in qt[k]] for k in range(4)]
    mx = [max(t[i] for k in range(4) for t in co[k]) for i in range(3)]
    return co, mx


def q_coefficients(G, p, nu):
    """The coefficients of q^0..q^3 of N(G, p, q; nu) at the point."""
    co, mx = q_prep(mp.mp.dps)
    pw = []
    for v, m in zip((G, p, nu), mx):
        row = [mp.mpf(1)]
        for _ in range(m):
            row.append(row[-1] * v)
        pw.append(row)
    return [sum((c * pw[0][eg] * pw[1][ep] * pw[2][en] for eg, ep, en, c in co[k]), mp.mpf(0)) for k in range(4)]


class Prob:
    """N(eta, G, F', F'') = shift(eta); shift is None for the real problem."""

    def __init__(self, shift=None, dshift=None):
        self.shift, self.dshift = shift, dshift

    def q_root(self, G, p, nu):
        """The root in q of N = shift near the leading branch q = -p^2/(2 G nu^2), by Newton."""
        c = q_coefficients(G, p, nu)
        if self.shift is not None:
            c[0] -= self.shift(1 / nu)
        q0 = -p * p / (2 * G * nu * nu)
        x = q0
        tol = mp.mpf(10) ** (-mp.mp.dps + 6)
        for _ in range(100):
            f = ((c[3] * x + c[2]) * x + c[1]) * x + c[0]
            df = (3 * c[3] * x + 2 * c[2]) * x + c[1]
            dx = f / df
            x -= dx
            if abs(dx) <= tol * abs(x):
                if abs(x - q0) > abs(q0) / 2:
                    raise RuntimeError("left the leading branch")
                return x
        raise RuntimeError("Newton did not converge")

    def rhs(self, t, y):
        return [y[1], self.q_root(y[0], y[1], mp.exp(-t))]

    def partials(self, eta, G, F1, F2):
        T = n_terms()
        a = [eta, G, F1, F2]
        return tuple(ev(T[k], a) for k in ("eta", "G", "F1", "F2"))

    def f3(self, eta, G, F1, F2):
        """F''' from d/d eta N(eta, F, F', F'') = 0: F''' = -(N_eta + F' N_F + F'' N_F')/N_F''."""
        if MUT == "f3-zero":
            return mp.mpf(0)
        Ne, NG, N1, N2 = self.partials(eta, G, F1, F2)
        if self.dshift is not None:
            Ne -= self.dshift(eta) * (-1 if MUT == "man-sign" else 1)
        sg = -1 if MUT == "f3-sign" else 1
        return -(Ne + sg * F1 * NG + F2 * N1) / N2

    def state_jets(self, t, y):
        """(eta, G, F', F'', F''') from the state (G, p) at t = ln eta."""
        eta = mp.exp(t)
        nu = 1 / eta
        G, p = y
        q = self.q_root(G, p, nu)
        F1, F2 = p * nu, (q - p) * nu * nu
        return eta, G, F1, F2, self.f3(eta, G, F1, F2)


REAL = Prob()


# ================================================================ the integrator: Gragg-Bulirsch-Stoer
class IntLog:
    def __init__(self):
        self.steps = 0
        self.evals = 0
        self.rejected = 0
        self.maxerr = mp.mpf(0)


def gbs_step(f, t, y, H, kmax, log):
    """One step of size H (any sign) by the modified midpoint rule with n_j = 2j substeps, j = 1..kmax, extrapolated in h^2.
    Returns the extrapolated y and the error estimate (the last two entries of the last row, per component, relative)."""
    nvar = len(y)
    f0 = f(t, y)
    log.evals += 1
    rows = []
    for j in range(1, kmax + 1):
        n = 2 * j
        h = H / n
        z0 = list(y)
        z1 = [y[i] + h * f0[i] for i in range(nvar)]
        for m in range(1, n):
            fz = f(t + m * h, z1)
            log.evals += 1
            z2 = [z0[i] + 2 * h * fz[i] for i in range(nvar)]
            z0, z1 = z1, z2
        fn = f(t + H, z1)
        log.evals += 1
        row = [[(z0[i] + z1[i] + h * fn[i]) / 2 for i in range(nvar)]]
        for c in range(1, j):
            r = mp.mpf(n) ** 2 / mp.mpf(2 * (j - c)) ** 2 - 1
            prev = rows[j - 2][c - 1]
            row.append([row[c - 1][i] + (row[c - 1][i] - prev[i]) / r for i in range(nvar)])
        rows.append(row)
    best, prev = rows[-1][-1], rows[-1][-2]
    err = max(abs(best[i] - prev[i]) / abs(best[i]) if best[i] != 0 else abs(best[i] - prev[i]) for i in range(nvar))
    return best, err


def integrate(f, t0, y0, t1, tol=None, kmax=None, H0=None, log=None):
    """y(t1) from y(t0) for y' = f(t, y); adaptive halving of the step until the extrapolation error estimate is below tol."""
    crude = MUT == "int-crude"
    tol = tol if tol is not None else mp.mpf(10) ** -(DPS - 5)
    kmax = kmax if kmax is not None else (3 if crude else 10)
    H0 = H0 if H0 is not None else mp.mpf("0.25")
    log = log if log is not None else IntLog()
    t, y = mp.mpf(t0), list(y0)
    t1 = mp.mpf(t1)
    sgn = 1 if t1 > t else -1
    H = H0 * sgn
    while sgn * (t1 - t) > 0:
        Hs = H if sgn * (t1 - t - H) > 0 else t1 - t
        while True:
            ynew, err = gbs_step(f, t, y, Hs, kmax, log)
            if err <= tol or crude:
                break
            Hs /= 2
            log.rejected += 1
            if abs(Hs) < mp.mpf(10) ** -12:
                raise RuntimeError("step size underflow")
        log.steps += 1
        log.maxerr = max(log.maxerr, err)
        t, y = t + Hs, ynew
        if abs(Hs) < abs(H):
            H = Hs if abs(Hs) > abs(H0) / 64 else H0 * sgn
        if sgn * (t1 - t) <= 0 or abs(t - t1) < mp.mpf(10) ** -(DPS - 3):
            t = t1
            break
    return y, log


# ================================================================ #159's series: start states and series values
@lru_cache(None)
def series_table():
    """{(n, j): sympy expression in F, C} through nu^12, from #159's formal_series with F_inf and a_4,0 free."""
    path = OPTS.get("sercache")
    key = hashlib.sha256(open(os.path.join(HERE, "conical_limit.py"), "rb").read()).hexdigest()[:16]
    if path and os.path.exists(path):
        lines = open(path).read().splitlines()
        if lines and lines[0] == f"# conical_limit.py sha256 {key}":
            loc = {"F": ci.SF, "C": ci.SC}
            return {(int(a), int(b)): sp.sympify(e, locals=loc) for a, b, e in (ln.split(" ", 2) for ln in lines[1:])}
    g, log = cl.formal_series(cl.N_theta(), cl.Fi, 2, -2 * cl.Fi, 13, cl.jlog)
    if not all(r["status"] == "solved" for r in log):
        raise RuntimeError("formal_series did not solve every stage")
    out = {}
    for (n, j), v in sorted(g.d.items()):
        sub = {s: (ci.SF if s.name == "Fi" else ci.SC) for s in sp.sympify(v).free_symbols | {cl.Fi}
               if s.name in ("Fi", "a4_0")}
        out[(n, j)] = sp.factor(sp.sympify(v).subs(sub))
    if path:
        with open(path, "w") as fh:
            fh.write(f"# conical_limit.py sha256 {key}\n")
            for (n, j), e in out.items():
                fh.write(f"{n} {j} {e}\n")
    return out


def coeffs(Fv, Cv, K):
    """The exact rational coefficients {(n, j): a_{n,j}} through nu^K for F_inf = Fv, a_4,0 = Cv; a_{0,0} = Fv."""
    out = {(0, 0): sp.Rational(Fv)}
    if MUT == "trunc-k2" and K == 8:
        K = 2  # the K = 8 start keeps only a_{2,0}
    for (n, j), e in series_table().items():
        if n <= K:
            out[(n, j)] = sp.Rational(e.subs({ci.SF: Fv, ci.SC: Cv}))
    if MUT == "start-coef":
        out[(4, 1)] = sp.Rational(Fv) * (sp.Rational(Fv) ** 2 + 8)
    return out


def start_jets(co, eta):
    """(G, p, q) of the series at eta, p = theta G, q = theta^2 G, theta = eta d/d eta (exact differentiation of nu^n T^j)."""
    nu = 1 / mp.mpf(eta)
    T = mp.log(eta)
    G = p = q = mp.mpf(0)
    for (n, j), c in co.items():
        c = mp.mpf(c.p) / c.q
        a = nu**n * T**j
        b = nu**n * T ** (j - 1) if j else mp.mpf(0)
        d = nu**n * T ** (j - 2) if j > 1 else mp.mpf(0)
        G += c * a
        p += c * (-n * a + j * b)
        q += c * (n * n * a - 2 * n * j * b + j * (j - 1) * d)
    return G, p, q


@lru_cache(None)
def o_series(K):
    """(Op, Om) of #347's series pipeline with the series input through nu^K (K = 8 typed, K = 13 from #159's solver)."""
    for (n, j), e in series_table().items():
        if n > 8:
            ci.SERIES159[(n, j)] = str(e)
    ci.MUT = CI_SER.get(MUT)
    try:
        r = ci.obstruction_ser(K)
    finally:
        ci.MUT = None
    return r["Op"], r["Om"]


def ser_o(K, pr, eta):
    Op, Om = o_series(K)
    nu = 1 / mp.mpf(eta)
    return ci.ser_value(Op, pr[0], pr[1], nu), ci.ser_value(Om, pr[0], pr[1], nu)


# ================================================================ O+- from the jets by forward-mode differentiation in eta
@lru_cache(None)
def block_terms():
    return {k: [(mon, int(c.p), int(c.q)) for mon, c in P.terms()] for k, P in ci.block_polys().items()}


def o_numeric(G, F1, F2, F3, eta):
    """(rho^3 O+, rho^3 O-) at rho = 1, x = eta for u = F(x/rho) with the jets (G, F', F'', F''') at eta (eta may be < 0).
    The Ricci entries and their eta-derivative come from dual numbers; the pair is #347's pair_ser, the Frobenius coefficient
    #347's frob_rho1."""
    Gd, F1d, F2d, ed = Dual(G, F1), Dual(F1, F2), Dual(F2, F3), Dual(eta, mp.mpf(1))
    jets = ci.jets_rho1(Gd, F1d, F2d, ed)
    jets = [Dual.c(j) for j in jets]
    e = {k: ev(terms, jets) for k, terms in block_terms().items()}
    e = {k: Dual.c(v) for k, v in e.items()}
    ci.MUT = CI_NUM.get(MUT)
    try:
        kp, km, _, _ = ci.pair_ser(e, jets[2])
        return ci.frob_rho1(*kp, lambda f: f.b, eta).a, ci.frob_rho1(*km, lambda f: f.b, eta).a
    finally:
        ci.MUT = None


# ================================================================ checks
RESULTS = []
CHECKS = []
LINES = []


def check(fn):
    CHECKS.append(fn)
    return fn


def reld(a, b):
    return abs(a - b) / abs(b)


def fmt(x, n=10):
    return mp.nstr(x, n)


# ---------------------------------------------------------------- shared helpers of the checks
def ev_abs(terms, args):
    """Sum of |coefficient| prod |args|^k, the scale of cancellation in N."""
    return ev([(mon, abs(p), q) for mon, p, q in terms], [abs(a) for a in args])


def series_fn(co):
    """Exact jets (G, F', F'', F''') in eta of F = sum c nu^n T^j, T = ln eta, as a function of eta (sympy, then mpmath)."""
    eta = sp.Symbol("eta", positive=True)
    expr = sum(c * eta ** (-n) * sp.log(eta) ** j for (n, j), c in co.items())
    f = sp.lambdify(eta, [expr, expr.diff(eta), expr.diff(eta, 2), expr.diff(eta, 3)], "mpmath")
    return lambda e: tuple(f(mp.mpf(e)))


@lru_cache(None)
def flow(ip, K):
    """N = 0 integrated from eta = 1000 down to 200 and 100: {eta: (eta, G, F', F'', F''')}, [IntLog per leg], state."""
    pr = PAIRS[ip]
    co = coeffs(pr[0], pr[1], K)
    G, p, q = start_jets(co, ETA0)
    y, t = [G, p], mp.log(ETA0)
    out, logs, states = {}, [], {}
    for eta in ETAS:
        y, lg = integrate(REAL.rhs, t, y, mp.log(eta))
        t = mp.log(eta)
        out[eta] = REAL.state_jets(t, y)
        states[eta] = (t, list(y))
        logs.append(lg)
    return out, logs, states


@lru_cache(None)
def ref_o(K, ip, eta):
    return ser_o(K, PAIRS[ip], eta)


@lru_cache(None)
def series_jets_o(ip, eta):
    """O+- from the exact jets of the K = 13 series at eta (no ODE): the quantity #172's coord_num block computes."""
    pr = PAIRS[ip]
    with mp.workdps(60):
        G, F1, F2, F3 = series_fn(coeffs(pr[0], pr[1], 13))(eta)
        return o_numeric(G, F1, F2, F3, mp.mpf(eta))


def match_pair(a, b):
    """Pair a = (a+, a-) against b by minimal total relative difference over the two orderings; returns (swapped, diffs)."""
    d_id = (reld(a[0], b[0]), reld(a[1], b[1]))
    d_sw = (reld(a[0], b[1]), reld(a[1], b[0]))
    return (True, d_sw) if max(d_sw) < max(d_id) else (False, d_id)


# ================================================================ the checks
@check
def ode_n():
    """N from det R_3 equals #347's typed A0 + nu^2 A1 + nu^4 A2 exactly, and its partials match central differences."""
    p, q, nu, G = sp.symbols("p q nu G")
    sym = {"G": G, "p": p, "q": q, "nu": nu}
    A0, A1, A2 = (sp.sympify(s, locals=sym) for s in (ci.A0, ci.A1, ci.A2))
    if MUT == "ode-a1":
        A1 = A1 + p**6
    th = sp.expand(n_expr().subs({F1G: nu * p, F2G: nu**2 * (q - p), EG: 1 / nu}))
    diff = sp.expand(th - (A0 + nu**2 * A1 + nu**4 * A2))
    lines = [f"N(det R_3) - (A0 + nu^2 A1 + nu^4 A2) = {diff}", f"N has {len(n_terms()['N'])} monomials in (eta, G, F', F'')"]
    ok = diff == 0
    # partials against central differences at a point off every symmetry (40 digits, relative step 1e-12)
    pt = [mp.mpf("123.456"), mp.mpf("0.7"), mp.mpf("0.0031"), mp.mpf("-0.00007")]
    T = n_terms()
    worst = mp.mpf(0)
    for i, key in enumerate(("eta", "G", "F1", "F2")):
        h = abs(pt[i]) * mp.mpf(10) ** -12
        up, dn = list(pt), list(pt)
        up[i] += h
        dn[i] -= h
        fd = (ev(T["N"], up) - ev(T["N"], dn)) / (2 * h)
        an = ev(T[key], pt)
        worst = max(worst, reld(fd, an))
    lines.append(f"partial derivatives of N against central differences: worst relative difference {fmt(worst, 3)}")
    ok = ok and worst < mp.mpf(10) ** -18
    return ok, "N = A0 + nu^2 A1 + nu^4 A2 symbolically, partials to 1e-18", lines


@check
def planted_rk():
    """The integrator on y'' = (y - t^2)(cos^2 t - sin t) + 2, y = exp(sin t) + t^2, t = ln 1000 -> ln 100."""
    def f(t, y):
        return [y[1], (y[0] - t * t) * (mp.cos(t) ** 2 - mp.sin(t)) + 2]

    def exact(t):
        s = mp.sin(t)
        return [mp.exp(s) + t * t, mp.cos(t) * mp.exp(s) + 2 * t]
    t0, t1 = mp.log(ETA0), mp.log(100)
    y, lg = integrate(f, t0, exact(t0), t1)
    ex = exact(t1)
    errs = [reld(y[i], ex[i]) for i in range(2)]
    if MUT == "rk-expect":
        errs = [reld(y[i], ex[i] * (1 + mp.mpf(10) ** -30)) for i in range(2)]
    lines = [f"steps {lg.steps}, rejected {lg.rejected}, evaluations {lg.evals}, estimated error {fmt(lg.maxerr, 3)}",
             f"relative error of (y, y') at t = ln 100: {fmt(errs[0], 3)}, {fmt(errs[1], 3)}"]
    return max(errs) < PLANT_RK_TOL, f"relative error {fmt(max(errs), 3)} (tolerance {fmt(PLANT_RK_TOL, 1)})", lines


PLANT_RK_TOL = mp.mpf(10) ** -33
PLANT_MAN_TOL = mp.mpf(10) ** -28


def manufactured():
    """G_p and the shift c(eta) = N(eta, G_p, G_p', G_p'') with its derivative by forward-mode differentiation of N."""
    Fp = sp.Rational(1, 2)
    eta = sp.Symbol("eta", positive=True)
    nu = 1 / eta
    L = sp.log(eta)
    Gs = Fp + (-2 * Fp) * nu**2 + (sp.Rational(7, 10) + sp.Rational(13, 10) * L) * nu**4 + (
        -sp.Rational(2, 5) + sp.Rational(9, 10) * L) * nu**6
    f = sp.lambdify(eta, [Gs, Gs.diff(eta), Gs.diff(eta, 2), Gs.diff(eta, 3)], "mpmath")
    jets = lambda e: tuple(f(mp.mpf(e)))  # noqa: E731

    def cfun(e):
        g, g1, g2, _ = jets(e)
        return ev(n_terms()["N"], [mp.mpf(e), g, g1, g2])

    def dcfun(e):
        g, g1, g2, g3 = jets(e)
        return ev(n_terms()["N"], [Dual(mp.mpf(e), mp.mpf(1)), Dual(g, g1), Dual(g1, g2), Dual(g2, g3)]).b
    return jets, Prob(cfun, dcfun)


@check
def planted_manuf():
    """N(eta, G, F', F'') = c(eta) has the exact solution G_p; the integrator, the q root and F''' recover it."""
    jets, prob = manufactured()
    e0 = mp.mpf(ETA0)
    g, g1, g2, _ = jets(e0)
    y, t = [g, e0 * g1], mp.log(e0)
    lines, worst = [], mp.mpf(0)
    for eta in ETAS:
        y, lg = integrate(prob.rhs, t, y, mp.log(eta))
        t = mp.log(eta)
        e, G, F1, F2, F3 = prob.state_jets(t, y)
        g, g1, g2, g3 = jets(eta)
        errs = [reld(G, g), reld(F1, g1), reld(F2, g2), reld(F3, g3)]
        worst = max(worst, max(errs))
        lines.append(f"eta = {eta}: relative errors of G, F', F'', F''' = {', '.join(fmt(x, 3) for x in errs)}; "
                     f"F''' = {fmt(F3, 10)} (exact {fmt(g3, 10)}); steps {lg.steps}")
    return worst < PLANT_MAN_TOL, f"worst relative error {fmt(worst, 3)} (tolerance {fmt(PLANT_MAN_TOL, 1)})", lines


START_RES = {}
START_RES_TOL = {8: mp.mpf(10) ** -16, 13: mp.mpf(10) ** -24}


@check
def start_series():
    """#159's formal series equals #347's typed table for n <= 8; the K series solves N = 0 to the predicted order."""
    tab = series_table()
    bad = []
    for (n, j), s in TYPED8.items():
        if sp.simplify(tab[(n, j)] - sp.sympify(s, locals={"F": ci.SF, "C": ci.SC})) != 0:
            bad.append((n, j))
    lines = [f"entries of the typed table (n <= 8) that differ from the formal series: {bad}; table has {len(tab)} entries, "
             f"largest n {max(n for n, _ in tab)}"]
    ok = not bad
    # residual of N on the series jets at dps 80, relative to the monomial scale, at eta = 1000 and 2000
    with mp.workdps(80):
        for pr in PAIRS[:1] + PAIRS[3:]:
            for K in (8, 13):
                co = coeffs(pr[0], pr[1], K)
                r = []
                for eta in (1000, 2000):
                    G, p, q = start_jets(co, eta)
                    nu = 1 / mp.mpf(eta)
                    a = [mp.mpf(eta), G, p * nu, (q - p) * nu * nu]
                    r.append(abs(ev(n_terms()["N"], a)) / ev_abs(n_terms()["N"], a))
                START_RES[(str(pr), K)] = r
                slope = mp.log(r[1] / r[0]) / mp.log(2)
                Kl = 8 if K == 8 else 12  # highest power of nu in the series
                lim = START_RES_TOL[K]
                good = r[0] < lim and slope < -(Kl - 2)
                ok = ok and good
                lines.append(f"(F_inf, C) = {pname(pr)}, K = {K}: relative N residual {fmt(r[0], 3)} at 1000 (limit {fmt(lim, 1)}), "
                             f"{fmt(r[1], 3)} at 2000, exponent {fmt(slope, 4)} (limit {-(Kl - 2)}) {'ok' if good else 'FAIL'}")
    return ok, "series = typed table; N residual at 1000 below the limit and falling faster than nu^(K_last - 2)", lines


PAIR_TOL = {100: mp.mpf(10) ** -9, 200: mp.mpf(10) ** -9, 1000: mp.mpf(10) ** -15, 10000: mp.mpf(10) ** -22}


@check
def pair_planted():
    """The O+- evaluator on the exact jets of the K = 13 series (F''' by exact differentiation, no ODE, no integrator)
    against #347's K = 13 series values: the difference is the series truncation and falls with eta."""
    lines, ok, worst = [], True, {}
    with mp.workdps(60):
        for ip, pr in enumerate(PAIRS):
            fn = series_fn(coeffs(pr[0], pr[1], 13))
            for eta in sorted(PAIR_TOL):
                G, F1, F2, F3 = fn(eta)
                Op, Om = o_numeric(G, F1, F2, F3, mp.mpf(eta))
                rp, rm = ser_o(13, pr, eta)
                d = (reld(Op, rp), reld(Om, rm))
                worst[eta] = max(worst.get(eta, 0), max(d))
                lines.append(f"(F_inf, C) = {pname(pr)}, eta = {eta}: O+ = {fmt(Op, 10)}, O- = {fmt(Om, 10)}, "
                             f"relative differences {fmt(d[0], 3)}, {fmt(d[1], 3)}")
    for eta in sorted(PAIR_TOL):
        good = worst[eta] < PAIR_TOL[eta]
        ok = ok and good
        lines.append(f"eta = {eta}: worst {fmt(worst[eta], 3)} (tolerance {fmt(PAIR_TOL[eta], 1)}) {'ok' if good else 'FAIL'}")
    return ok, "O+- from exact jets agree with the K = 13 series, differences fall with eta", lines


def actual_rows(K_start, K_ref):
    rows = []
    for ip, pr in enumerate(PAIRS):
        out, _, _ = flow(ip, K_start)
        for eta in ETAS:
            e, G, F1, F2, F3 = out[eta]
            Op, Om = o_numeric(G, F1, F2, F3, e)
            rp, rm = ref_o(K_ref, ip, eta)
            rows.append((ip, eta, Op, Om, rp, rm, reld(Op, rp), reld(Om, rm)))
    return rows


def actual_report(K_start, K_ref):
    lines, worst = [], mp.mpf(0)
    for ip, eta, Op, Om, rp, rm, dp, dm in actual_rows(K_start, K_ref):
        worst = max(worst, dp, dm)
        lines.append(f"(F_inf, C) = {pname(PAIRS[ip])}, eta = {eta}: O+ = {fmt(Op, 10)} (series {fmt(rp, 10)}), "
                     f"O- = {fmt(Om, 10)} (series {fmt(rm, 10)}), relative differences {fmt(dp, 3)}, {fmt(dm, 3)}")
    return worst, lines


@check
def integrator_log():
    """The error estimate of every leg of the real integrations stays below 1e-30."""
    lines, worst = [], mp.mpf(0)
    for ip, pr in enumerate(PAIRS):
        for K in (8, 13):
            _, logs, _ = flow(ip, K)
            for eta, lg in zip(ETAS, logs):
                worst = max(worst, lg.maxerr)
                lines.append(f"(F_inf, C) = {pname(pr)}, K = {K}, leg to eta = {eta}: steps {lg.steps}, rejected {lg.rejected}, "
                             f"evaluations {lg.evals}, estimated error {fmt(lg.maxerr, 3)}")
    return worst < mp.mpf(10) ** -30, f"worst estimated error {fmt(worst, 3)}", lines


@check
def actual():
    """Task acceptance, reference series at K = 13 (the order #172 used): N = 0 from the K = 8 start at eta = 1000,
    O+- at eta = 200, 100 against #347's series, relative difference below 1e-8."""
    worst, lines = actual_report(8, 13)
    return worst < ACC, f"K = 8 start, K = 13 reference series: worst relative difference {fmt(worst, 3)} (acceptance 1e-8)", lines


@check
def actual_k8():
    """Task acceptance as written for the K = 8 series: the same integrated jets against #347's K = 8 O series."""
    worst, lines = actual_report(8, 8)
    return worst < ACC, f"K = 8 start, K = 8 reference series: worst relative difference {fmt(worst, 3)} (acceptance 1e-8)", lines


@check
def start_trunc():
    """The K = 8 start against the K = 13 start: O+- at eta = 200, 100 agree to 1e-8 relative."""
    lines, worst = [], mp.mpf(0)
    for ip, pr in enumerate(PAIRS):
        o8, o13 = flow(ip, 8)[0], flow(ip, 13)[0]
        for eta in ETAS:
            a = o_numeric(*o8[eta][1:], o8[eta][0])
            b = o_numeric(*o13[eta][1:], o13[eta][0])
            d = (reld(a[0], b[0]), reld(a[1], b[1]))
            g = reld(o8[eta][4], o13[eta][4])
            worst = max(worst, *d)
            lines.append(f"(F_inf, C) = {pname(pr)}, eta = {eta}: O+- relative differences {fmt(d[0], 3)}, {fmt(d[1], 3)}; "
                         f"F''' relative difference {fmt(g, 3)}")
    return worst < ACC, f"worst relative difference of O+- between the two starts {fmt(worst, 3)}", lines


F3_FD_TOL = mp.mpf(10) ** -15


@check
def f3_fd():
    """F''' by implicit differentiation against a five-point difference of F'' along the flow (h = 1e-5 eta)."""
    lines, worst = [], mp.mpf(0)
    for ip, pr in enumerate(PAIRS):
        out, _, states = flow(ip, 8)
        for eta in ETAS:
            t0, y0 = states[eta]
            d = mp.mpf(eta) * mp.mpf(10) ** -5
            f2 = {}
            for k in (-2, -1, 1, 2):
                y, _ = integrate(REAL.rhs, t0, y0, mp.log(mp.mpf(eta) + k * d))
                f2[k] = REAL.state_jets(mp.log(mp.mpf(eta) + k * d), y)[3]
            fd = (-f2[2] + 8 * f2[1] - 8 * f2[-1] + f2[-2]) / (12 * d)
            F3 = out[eta][4]
            r = reld(F3, fd)
            worst = max(worst, r)
            lines.append(f"(F_inf, C) = {pname(pr)}, eta = {eta}: F''' = {fmt(F3, 12)}, five-point {fmt(fd, 12)}, "
                         f"relative difference {fmt(r, 3)}")
    return worst < F3_FD_TOL, f"worst relative difference {fmt(worst, 3)} (tolerance {fmt(F3_FD_TOL, 1)})", lines


MIRROR_TOL = mp.mpf(10) ** -25


@check
def mirror():
    """u = F(-x/rho) at -x: jets (G, -F', F'', -F''') at -eta. F''' recovered by the implicit step at -eta, the unordered
    pair equals the pair at +eta (isometry (t, x) -> (-t, -x)), and it agrees with the series."""
    lines, ok, worst_pair, worst_f3, worst_ser = [], True, mp.mpf(0), mp.mpf(0), mp.mpf(0)
    for ip, pr in enumerate(PAIRS):
        out, _, _ = flow(ip, 8)
        for eta in ETAS:
            e, G, F1, F2, F3 = out[eta]
            sF3 = F3 if MUT == "mirror-sign" else -F3
            mj = (G, -F1, F2, sF3)
            F3m = REAL.f3(-e, G, -F1, F2)
            r3 = reld(F3m, -F3)
            Pp = o_numeric(G, F1, F2, F3, e)
            Pm = o_numeric(*mj, -e)
            swapped, d = match_pair(Pm, Pp)
            rs = ref_o(13, ip, eta)
            ds = match_pair(Pm, rs)[1]
            worst_pair, worst_f3, worst_ser = max(worst_pair, *d), max(worst_f3, r3), max(worst_ser, *ds)
            lines.append(f"(F_inf, C) = {pname(pr)}, |eta| = {eta}: {{O+, O-}} at +eta [{fmt(Pp[0], 8)}, {fmt(Pp[1], 8)}], at -eta "
                         f"[{fmt(Pm[0], 8)}, {fmt(Pm[1], 8)}]{' (labels swapped)' if swapped else ''}, relative differences "
                         f"{fmt(d[0], 3)}, {fmt(d[1], 3)}; F''' from the implicit step at -eta: relative difference {fmt(r3, 3)}; "
                         f"series (K = 13) {fmt(ds[0], 3)}, {fmt(ds[1], 3)}")
    ok = worst_pair < MIRROR_TOL and worst_f3 < MIRROR_TOL and worst_ser < ACC
    return ok, (f"pair at -eta vs +eta {fmt(worst_pair, 3)}, F''' at -eta {fmt(worst_f3, 3)} (tolerance {fmt(MIRROR_TOL, 1)}), "
                f"vs series {fmt(worst_ser, 3)}"), lines


# ---------------------------------------------------------------- the comparison with #172's printed table
ROW = re.compile(r"\(F_inf, C\) = \((.+?), (.+?)\), (?:\|eta\||eta) = (\d+)(, rho = 1/2)?: O\+ = (\S+) \(series (\S+)\), "
                 r"O- = (\S+) \(series (\S+)\), relative differences (\S+), (\S+)")
MROW = re.compile(r"\(F_inf, C\) = \((.+?), (.+?)\), \|eta\| = (\d+): \{O\+, O-\} at \+eta \['(\S+)', '(\S+)'\]")


def parse172(path):
    jets, coord, mir = [], [], []
    for ln in open(path).read().splitlines():
        m = ROW.search(ln)
        if m:
            F, C, eta, rho, *v = m.groups()
            (coord if rho else jets).append((sp.Rational(F), sp.Rational(C), int(eta), *v))
            continue
        m = MROW.search(ln)
        if m:
            F, C, eta, a, b = m.groups()
            mir.append((sp.Rational(F), sp.Rational(C), int(eta), a, b))
    return jets, coord, mir


def digits_equal(mine, theirs, nd):
    """Is mine, rounded to nd significant digits, equal to the printed string."""
    return mp.mpf(mp.nstr(mine, nd)) == mp.mpf(theirs)


@check
def compare172():
    """My numbers against #172's printed table (jets_num, coord_num, mirror) digit by digit.
    jets_num: the integrated jets (K = 13 start). coord_num and mirror print O of the K = 13 series jets (exact derivatives)."""
    path = os.path.join(HERE, "conical_closure_output.txt")
    jets, coord, mir = parse172(path)
    lines, nbad, ncmp = [f"parsed {len(jets)} jets_num rows, {len(coord)} coord_num rows, {len(mir)} mirror rows from "
                         f"conical_closure_output.txt"], 0, 0
    idx = {(pr[0], pr[1]): ip for ip, pr in enumerate(PAIRS)}
    fudge = (1 + mp.mpf(10) ** -9) if MUT == "cmp-digit" else 1

    def mine(ip, eta, route):
        """route 'flow': the integrated jets (K = 13 start); route 'series': exact jets of the K = 13 series."""
        if route == "series":
            return [x * fudge for x in series_jets_o(ip, eta)]
        out, _, _ = flow(ip, 13)
        e, G, F1, F2, F3 = out[eta]
        return [x * fudge for x in o_numeric(G, F1, F2, F3, e)]

    def cmp(label, x, s, nd):
        nonlocal nbad, ncmp
        ncmp += 1
        same = digits_equal(x, s, nd)
        if not same:
            nbad += 1
            lines.append(f"  DIFFERS {label}: mine {mp.nstr(x, nd + 3)}, printed {s}")
        return same

    rel_note = []
    for block, scale, route in ((jets, 1, "flow"), (coord, 8, "series")):
        for F, C, eta, op, sp_, om, sm, rp, rm in block:
            ip = idx[(F, C)]
            Op, Om = (x * scale for x in mine(ip, eta, route))
            rp_, rm_ = ref_o(13, ip, eta)
            cmp(f"({F}, {C}) eta {eta} O+", Op, op, 10)
            cmp(f"({F}, {C}) eta {eta} O-", Om, om, 10)
            cmp(f"({F}, {C}) eta {eta} series O+", rp_ * scale, sp_, 10)
            cmp(f"({F}, {C}) eta {eta} series O-", rm_ * scale, sm, 10)
            mp_, mm_ = reld(Op, rp_ * scale), reld(Om, rm_ * scale)
            rel_note.append((scale, F, C, eta, mp_, mm_, rp, rm))
    for F, C, eta, a, b in mir:
        ip = idx[(F, C)]
        Op, Om = (x * 8 for x in mine(ip, eta, "series"))
        sw, _ = match_pair((Op, Om), (mp.mpf(a), mp.mpf(b)))
        cmp(f"mirror ({F}, {C}) |eta| {eta} first", Om if sw else Op, a, 8)
        cmp(f"mirror ({F}, {C}) |eta| {eta} second", Op if sw else Om, b, 8)
    lines.append(f"{ncmp} printed numbers compared, {nbad} differ")
    lines.append("relative-difference columns (information, not a check: they measure each side's integrator and rounding error):")
    ndp = ndm = 0
    for scale, F, C, eta, mp_, mm_, rp, rm in rel_note:
        sp_ok, sm_ok = f"{float(mp_):.1e}" == rp, f"{float(mm_):.1e}" == rm
        ndp += not sp_ok
        ndm += not sm_ok
        lines.append(f"  {'jets_num (integrated jets)' if scale == 1 else 'coord_num (series jets)'} ({F}, {C}) eta = {eta}: "
                     f"mine {float(mp_):.1e}, {float(mm_):.1e}; printed {rp}, {rm}"
                     f"{'' if sp_ok else '  <- O+ differs'}{'' if sm_ok else '  <- O- differs'}")
    lines.append(f"printed two digits of the relative difference: O+ column differs in {ndp} of {len(rel_note)} rows, "
                 f"O- column in {ndm} of {len(rel_note)} rows")
    return nbad == 0, f"{ncmp - nbad} of {ncmp} printed numbers equal to the printed digits", lines


@check
def eta_r():
    """eta_R of #180's certificate for each pair on #180's grid: the start eta = 1000 lies above it."""
    path = os.path.join(OPTS.get("raw", os.path.join(HERE, "..", "..", "..", "negative-mass-raw")), "I180-rpi5", "logs", "eta_table.csv")
    rows = {}
    for ln in open(path).read().splitlines()[1:]:
        F, C, e, *_ = ln.split(",")
        rows[(sp.nsimplify(F, rational=True), sp.nsimplify(C, rational=True))] = mp.mpf(e)
    lines, ok = [f"{len(rows)} rows of I180-rpi5/logs/eta_table.csv"], True
    for pr in PAIRS:
        if pr in rows:
            er = rows[pr] + (10**4 if MUT == "etar-off" else 0)
            ok = ok and ETA0 > er
            lines.append(f"(F_inf, C) = {pname(pr)}: on #180's grid, eta_R = {er}; start eta = {ETA0}")
        else:
            lines.append(f"(F_inf, C) = {pname(pr)}: not on #180's grid; start eta = {ETA0}")
    return ok, "every pair on #180's grid has eta_R below the start eta = 1000", lines


def write_trace(path):
    """O+- of the integrated jets (K = 8 start) at 21 values of eta from 1000 to 100, with the relative differences from the
    K = 8 and K = 13 O series, for the graph."""
    rows = ["F_inf,C,eta,Op,Om,rel_k8_Op,rel_k8_Om,rel_k13_Op,rel_k13_Om"]
    etas = [mp.mpf(ETA0) * mp.mpf(10) ** (-mp.mpf(k) / 20) for k in range(21)]
    for pr in PAIRS:
        G, p, q = start_jets(coeffs(pr[0], pr[1], 8), ETA0)
        y, t = [G, p], mp.log(ETA0)
        for eta in etas:
            if eta < ETA0:
                y, _ = integrate(REAL.rhs, t, y, mp.log(eta))
                t = mp.log(eta)
            e, G1, F1, F2, F3 = REAL.state_jets(t, y)
            Op, Om = o_numeric(G1, F1, F2, F3, e)
            r8, r13 = ser_o(8, pr, eta), ser_o(13, pr, eta)
            rel = [reld(Op, r8[0]), reld(Om, r8[1]), reld(Op, r13[0]), reld(Om, r13[1])]
            rows.append(f"{pr[0]},{pr[1]},{mp.nstr(eta, 8)},{mp.nstr(Op, 12)},{mp.nstr(Om, 12)}," + ",".join(mp.nstr(x, 6) for x in rel))
    with open(path, "w") as fh:
        fh.write("\n".join(rows) + "\n")


# ================================================================ runner
KNOWN_FAIL = {"actual_k8"}  # the task's acceptance read with the K = 8 O series: truncation of that series, see the README

MUTATIONS.update({
    "ode-a1": ({"ode_n"}, "adds p^6 to #347's typed A1 before comparing it with N from det R_3"),
    "rk-expect": ({"planted_rk"}, "expects the closed-form y with a 1e-30 relative offset"),
    "int-loose": ({"planted_rk", "planted_manuf", "integrator_log", "compare172"}, "integrator with kmax = 4 and tolerance 1e-10"),
    "int-crude": ({"planted_rk", "planted_manuf", "integrator_log", "actual", "mirror", "compare172"}, "integrator with kmax = 3 and no error control"),
    "man-sign": ({"planted_manuf"}, "subtracts the shift's derivative with the wrong sign in F''' (manufactured problem only)"),
    "f3-sign": ({"planted_manuf", "actual", "f3_fd", "mirror", "compare172"}, "flips the sign of the F' N_F term in F'''"),
    "f3-zero": ({"planted_manuf", "actual", "start_trunc", "f3_fd", "mirror", "compare172"}, "takes F''' = 0"),
    "ci-frob": ({"pair_planted", "actual", "mirror", "compare172"}, "#347's frob-rho mutation (a wrong rho-derivative) in frob_rho1, numerical evaluator only"),
    "ci-vieta": ({"pair_planted", "actual", "mirror", "compare172"}, "#347's pair-vieta mutation (a wrong Vieta relation for the small pencil root) in pair_ser, numerical evaluator only"),
    "ci-frob-shared": ({"mirror", "compare172"}, "frob-rho in the numerical evaluator and in the series pipeline (a shared fault)"),
    "start-coef": ({"start_series", "pair_planted", "actual", "mirror", "compare172"}, "takes a_{4,1} = F (F^2 + 8) in the start series"),
    "trunc-k2": ({"start_series", "actual", "start_trunc", "mirror"}, "cuts the K = 8 start to its n = 2 term"),
    "mirror-sign": ({"mirror"}, "does not flip the sign of F''' in the mirrored jets"),
    "cmp-digit": ({"compare172"}, "scales my numbers by 1 + 1e-9 before the digit comparison"),
    "etar-off": ({"eta_r"}, "adds 10^4 to eta_R"),
})
DECLARED = {}  # filled from the development runs: name -> set of checks that must fail (see README of the raw folder)


def apply_mutation():
    """Integrator settings for the integrator controls."""
    global INT_KMAX, INT_TOL
    INT_KMAX = INT_TOL = None
    if MUT == "int-loose":
        INT_KMAX, INT_TOL = 4, mp.mpf(10) ** -10


INT_KMAX = INT_TOL = None
_integrate = integrate


def integrate(f, t0, y0, t1, tol=None, kmax=None, H0=None, log=None):  # noqa: F811
    return _integrate(f, t0, y0, t1, tol=tol if tol is not None else INT_TOL, kmax=kmax if kmax is not None else INT_KMAX,
                      H0=H0, log=log)


def run_checks():
    todo = [c for c in CHECKS if ONLY is None or c.__name__ in ONLY.split(",")]
    failed = []
    for c in todo:
        t0 = time.time()
        try:
            ok, msg, lines = c()
        except Exception as ex:  # a crash is a failure, not a skip
            ok, msg, lines = False, f"exception {type(ex).__name__}: {ex}", []
        print(f"[{'PASS' if ok else 'FAIL'}] {c.__name__}: {msg}")
        print(f"  ({time.time() - t0:.0f} s)  {c.__doc__.strip().splitlines()[0] if c.__doc__ else ''}")
        for ln in lines:
            print("    " + ln)
        sys.stdout.flush()
        if not ok:
            failed.append(c.__name__)
    return failed


def main():
    apply_mutation()
    t0 = time.time()
    try:
        commit = subprocess.run(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], capture_output=True, text=True,
                                cwd=HERE).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", os.path.abspath(__file__)], capture_output=True,
                                    text=True, cwd=HERE).stdout.strip())
    except OSError:
        commit, dirty = "?", True
    print(f"conical_actual_ind.py: commit {commit}{' (uncommitted changes)' if dirty else ''}, mpmath {mp.__version__}, "
          f"sympy {sp.__version__}, dps {DPS}, mutation {MUT}, sercache {OPTS.get('sercache')}")
    failed = run_checks()
    if "trace" in OPTS and MUT is None:
        write_trace(OPTS["trace"])
        print(f"trace written to {OPTS['trace']}")
    print(f"\nchecks: {len(CHECKS) if ONLY is None else len(ONLY.split(','))} run, failed {failed}. {time.time() - t0:.0f} s")
    unexpected = [f for f in failed if f not in KNOWN_FAIL] if MUT is None else failed
    if MUT is not None:
        print("FAILED: " + ",".join(failed))
        sys.exit(1 if failed else 0)
    known = [f for f in failed if f in KNOWN_FAIL]
    if known:
        print(f"known failing (declared in the README before the run): {known}")
    code = 1 if failed else 0
    if "--no-controls" in sys.argv or "no-controls" in OPTS or ONLY is not None:
        sys.exit(code)
    print("\n== Controls: each mutation must make its declared checks fail (beyond the known failing) and no others ==")
    allgood = True
    logdir = OPTS.get("logdir")
    for name in MUTATIONS:
        want = DECLARED.get(name, MUTATIONS[name][0])
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", "--no-controls"] + (
            [f"--sercache={OPTS['sercache']}"] if "sercache" in OPTS else []) + (
            [f"--raw={OPTS['raw']}"] if "raw" in OPTS else [])
        env = dict(os.environ, OMP_NUM_THREADS="1")
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if logdir:
            with open(os.path.join(logdir, f"mutate_{name}.log"), "w") as fh:
                fh.write(r.stdout + r.stderr)
        got = set()
        for ln in r.stdout.splitlines():
            if ln.startswith("FAILED: "):
                got = {x for x in ln[8:].split(",") if x}
        got -= KNOWN_FAIL
        verdict = "FIRED" if got == want else ("SILENT" if not want <= got else "EXTRA")
        allgood &= verdict == "FIRED"
        print(f"[{verdict}] --mutate={name} ({MUTATIONS[name][1]}): exit {r.returncode}, failed {sorted(got)}"
              + ("" if verdict == "FIRED" else f", declared {sorted(want)}"))
        sys.stdout.flush()
    print("controls: all fired on target only" if allgood else "controls: NOT all fired on target only")
    sys.exit(1 if (code and unexpected) or not allgood else (1 if known else 0))


if __name__ == "__main__":
    main()
