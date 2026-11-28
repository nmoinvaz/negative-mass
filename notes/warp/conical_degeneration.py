#!/usr/bin/env python3
"""Where the analytic conical members degenerate (issue #374).

Shift u = F(x/rho), eta = x/rho, on N = 8 det(rho^2 R3) = 0 (conical_closure.py, det_classify.md section 6). #349 showed that the
sum S = O+ + O- = 4 h E of the Frobenius coefficients of the null pair is a nonzero real-analytic function near eta = 0 on every
member through eta = 0, so closure fails on the interval (0, eta_a) up to the first eta_a where the member degenerates:

    F' = 0          (h = eta^2 F'^2/2 = 0: the covectors k, m = u_rho (L2 +- w L1) lose their normalization)
    S11 = 0         (L1 = (S01/S11, 1, 0) has a pole), written Sigma = 4 h S11 = 0
    w^2 <= 0        (w^2 = -S11/h = -Sigma/(4 h^2): the pair is not real where Sigma >= 0)
    dN/dF'' = 0     (a fold: F'' has a square-root branch point; the real member ends)
    F -> 0          (F ~ (eta* - eta)^alpha, F' -> infinity: F is not analytic; the real member ends)

This script finds eta_a on #167's 100 forward-map members and on a grid of (f, g) = (F(0), F'(0)), on both sides of eta = 0, and S
along the way. Routes: (A) the desingularized flow of N = 0 in a scipy integrator, with the degeneration conditions as events;
(B) the crate of conical_global (double-double Taylor steps), scanning the same conditions along its states and bisecting. S = 4 h E
is conical_closure's `pair` and `EB`, evaluated at 40 digits on the states of the crate.

Checks (a failed check is a result; --mutate=NAME runs one control): see CHECKS below and the README of the raw folder.
Usage: conical_degeneration.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--controls=n1,n2 [--skip-baseline]] [--logdir=DIR]
Exit 1 if a check fails or a control does not fire on its target only."""
import os
import subprocess
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = _argv[:1]  # conical_closure, conical_limit and det_classify read sys.argv when imported
import conical_closure as cc  # noqa: E402
sys.argv = _argv

eta, F0, F1, F2, F3 = cc.eta, cc.F0, cc.F1, cc.F2, cc.F3
R = sp.Rational
mp.mp.dps = 40

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "geom-sig": (["geom"], "Sigma compared against 4 h S11 with the coefficient 2 in the square's F1^2 eta term replaced by 1"),
    "geom-n": (["geom"], "N compared against det_classify.conical_N(c33=3)"),
    "ev-f1": (["planted_f1"], "the F' = 0 event is F' - 1e-3"),
    "ev-sig": (["planted_sig"], "the Sigma = 0 event uses (F F' + F F'' eta + F'^2 eta) in the square in place of 2 F'^2 eta"),
    "ev-fold": (["planted_fold"], "the fold event is N2 - 0.05 sign(N2 at the start)"),
    "loc-q": (["planted_f0"], "the F -> 0 locator extrapolates F in place of F/F'"),
    "ev-kappa": (["planted_kappa"], "the kappa event is F^2 - eta^2 - 1.01"),
    "s-f3": (["planted_S"], "the third derivative of F in S = 4 h E has the opposite sign"),
    "an-run": (["planted_analyzer"], "the flat-run length is infinite"),
}

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


# ---------------------------------------------------------------------------------------------------------------
# The geometry of a conical shift as functions of the jets (eta, F, F', F'', F''') at rho = 1
# ---------------------------------------------------------------------------------------------------------------
H3 = cc.hats().subs(cc.rho, 1)
PAIR = cc.pair(H3)
NCON = sp.expand(8 * H3.det())  # N of det_classify.conical_N, in the own-Ricci hats
H_SYM = PAIR["h"]
SIGMA = sp.expand(sp.cancel(4 * H_SYM * PAIR["S11"]))  # = 4 h S11, a polynomial in the jets
E_SYM, B_SYM = cc.EB(PAIR["L2"], PAIR["L1"], PAIR["w2"], F0, cc.Deta, lambda f: -eta * cc.Deta(f))
_Z = [sp.Integer(0)] * 3
E1_SYM = cc.EB(PAIR["L2"], _Z, PAIR["w2"], F0, cc.Deta, lambda f: -eta * cc.Deta(f))[0]  # the L2 ^ dL2 term of E
KAPPA = F0**2 - eta**2 - 1

ARGS4 = (eta, F0, F1, F2)
_np_h = sp.lambdify(ARGS4, H_SYM, "numpy", cse=True)
_np_sigma = sp.lambdify(ARGS4, SIGMA, "numpy", cse=True)
_mp_E = sp.lambdify((eta, F0, F1, F2, F3), [E_SYM, E1_SYM, H_SYM, SIGMA], "mpmath", cse=True)


class Eq:
    """An equation N(eta, F, F', F'') = 0 (a polynomial) with its numeric partial derivatives. F''' by implicit differentiation."""

    def __init__(self, N, name):
        self.name = name
        self.N = sp.expand(N)
        d = [self.N, sp.diff(self.N, eta), sp.diff(self.N, F0), sp.diff(self.N, F1), sp.diff(self.N, F2)]
        self.f = sp.lambdify(ARGS4, d, "numpy", cse=True)
        n3 = -(d[1] + F1 * d[2] + F2 * d[3]) / d[4]
        self.n3_mp = sp.lambdify(ARGS4, n3, "mpmath", cse=True)
        self.n2_mp = sp.lambdify(ARGS4, d[4], "mpmath", cse=True)
        self.n_mp = sp.lambdify(ARGS4, d[0], "mpmath", cse=True)
        self.dd = d


# ---------------------------------------------------------------------------------------------------------------
# S = O+ + O- = 4 h E at a state (40 digits), with the scale of its two terms
# ---------------------------------------------------------------------------------------------------------------
def S_at(eq, e, a, b, c, mut=None):
    """(S, scale, h, Sigma) at the state (eta, F, F', F'') of eq (mp numbers): S = 4 h E, scale = 4 |h| (|E1| + |E - E1|)."""
    e, a, b, c = mp.mpf(e), mp.mpf(a), mp.mpf(b), mp.mpf(c)
    f3 = eq.n3_mp(e, a, b, c)
    if mut == "s-f3":
        f3 = -f3
    E, E1, h, sg = _mp_E(e, a, b, c, f3)
    return 4 * h * E, 4 * abs(h) * (abs(E1) + abs(E - E1)), h, sg


# ---------------------------------------------------------------------------------------------------------------
# Route A: the desingularized flow. N = 0 defines a curve in (eta, F, F', F''); with N2 = dN/dF'' the flow
#   d eta/ds = N2, dF/ds = F' N2, dF'/ds = F'' N2, dF''/ds = -(N_eta + F' N_F + F'' N_F')
# keeps N constant, is regular where N2 = 0 (a fold: eta turns back), and is the member's ODE reparametrized where N2 != 0.
# ---------------------------------------------------------------------------------------------------------------
BIG = 1e12


SIGMA_BAD = sp.expand(F1**2 * eta**2 * (2 * F0 * F2 - F1**2 * eta**2 + 2 * F1**2) - (F0 * F1 + F0 * F2 * eta + F1**2 * eta) ** 2)
_np_sigma_bad = sp.lambdify(ARGS4, SIGMA_BAD, "numpy", cse=True)


def flow(eq, y0, direction=1.0, eta_max=200.0, rtol=1e-13, atol=1e-16, big=BIG, smax=1e7, max_step=0.01, mut=None):
    """Integrate from y0 = (eta, F, F', F'') in the direction of increasing eta (direction = 1) or decreasing (-1) until the first
    of: F' = 0, Sigma = 0 (S11 = 0), N2 = 0 (fold), max(|F'|, |F''|) > big, |eta| = eta_max. Non-terminal: F = 0, kappa = 0.
    Returns a dict with the event list, the end state and the dense solution."""
    n2_0 = eq.f(*y0)[4]
    sg = direction * np.sign(n2_0)

    def rhs(s, y):
        N, Ne, Na, Nb, Nc = eq.f(*y)
        v = np.array([Nc, y[2] * Nc, y[3] * Nc, -(Ne + y[2] * Na + y[3] * Nb)]) * sg
        nrm = np.sqrt(sum((v[i] / max(1.0, abs(y[i]))) ** 2 for i in range(4)))
        return v / nrm

    def term(fn):
        fn.terminal = True
        fn.direction = 0
        return fn

    def ev_f1(s, y):
        return y[2] - (1e-3 if mut == "ev-f1" else 0.0)

    def ev_sig(s, y):
        return float((_np_sigma_bad if mut == "ev-sig" else _np_sigma)(*y))

    def ev_n2(s, y):
        return sg * (eq.f(*y)[4] - (0.05 * np.sign(n2_0) if mut == "ev-fold" else 0.0))

    def ev_blow(s, y):
        return np.log10(big) - np.log10(max(abs(y[2]), abs(y[3]), 1.0))

    def ev_eta(s, y):
        return eta_max - direction * y[0]

    def ev_f0(s, y):
        return y[1]

    def ev_kappa(s, y):
        return y[1] ** 2 - y[0] ** 2 - (1.01 if mut == "ev-kappa" else 1.0)

    ev_f1.terminal = False
    ev_f1.direction = 0
    ev_sig.terminal = False
    ev_sig.direction = 0
    ev_f0.terminal = False
    ev_f0.direction = 0
    ev_kappa.terminal = False
    ev_kappa.direction = 0
    terms = [("fold", term(ev_n2)), ("blowup", term(ev_blow)), ("eta_max", term(ev_eta))]
    nonterm = [("F'=0", ev_f1), ("S11=0", ev_sig), ("F=0", ev_f0), ("kappa=0", ev_kappa)]
    fns = [t[1] for t in terms] + [t[1] for t in nonterm]
    sol = solve_ivp(rhs, (0.0, smax), np.array(y0, float), method="DOP853", rtol=rtol, atol=atol, events=fns, dense_output=True,
                    max_step=max_step)
    out = dict(status=sol.status, message=sol.message, sol=sol, events=[], nfev=sol.nfev, y_end=sol.y[:, -1], s_end=sol.t[-1],
               end=None, direction=direction, sg=sg)
    names = [t[0] for t in terms] + [t[0] for t in nonterm]
    for i, nm in enumerate(names):
        for s_e, y_e in zip(sol.t_events[i], sol.y_events[i]):
            out["events"].append((nm, float(y_e[0]), float(s_e), np.array(y_e)))
    out["events"].sort(key=lambda t: t[2])
    for nm, _, _, _ in out["events"]:
        if nm in [t[0] for t in terms]:
            out["end"] = nm
            break
    return out


def locate_end(res, eq, nwin=14, mut=None):
    """Locate the singular eta* of a flow that ended in 'blowup': F -> 0 (F/F' is linear in eta with its zero at eta*, for any
    power F ~ c (eta* - eta)^alpha), or a pole of F''' (1/F''' linear in eta, the kappa = 0 end), or F' ~ delta^-1 type. Returns
    (kind, eta*, spread of the fit over two windows)."""
    sol = res["sol"]
    s1 = res["s_end"]
    ss = np.linspace(max(sol.t[0], s1 - 8.0), s1, 800)
    Y = sol.sol(ss)
    et, f, g, c = Y[0], Y[1], Y[2], Y[3]
    last = (et[-1], f[-1], g[-1], c[-1])
    kap = abs(last[1] ** 2 - last[0] ** 2 - 1) / (last[1] ** 2 + last[0] ** 2 + 1)
    kind = "F->0" if abs(last[1]) < 1e-2 * max(1.0, abs(Y[1]).max()) and abs(last[2]) > 1e3 else ("a3->0" if kap < 1e-3 else "other")
    if kind == "F->0":
        q = f if mut == "loc-q" else f / g
        sel = np.where(abs(g) > 1e3)[0]
    else:
        f3 = np.array([float(eq.n3_mp(*(mp.mpf(float(z)) for z in (et[i], f[i], g[i], c[i])))) for i in range(len(et))])
        q = 1.0 / f3
        sel = np.where(abs(c) > 1e3)[0]
    sel = sel[-2 * nwin:]
    if len(sel) < 6:
        return kind, float("nan"), float("nan")
    est = []
    for part in (sel[-nwin:], sel[-2 * nwin:-nwin] if len(sel) >= 2 * nwin else sel[: len(sel) // 2]):
        p = np.polyfit(et[part], q[part], 1)
        est.append(-p[1] / p[0])
    return kind, est[0], abs(est[0] - est[1])


# ---------------------------------------------------------------------------------------------------------------
# Planted equations with exact degenerations
# ---------------------------------------------------------------------------------------------------------------
x_ = sp.Symbol("x", positive=True)
rho_ = cc.rho


def exact_S_poly(Fe):
    """S(eta) of the shift u = Fe(x/rho) (Fe a sympy expression in eta) by own derivatives in (x, rho): printed_block, pair, EB of
    conical_closure with sympy's d/dx and d/drho, at rho = 1, x = eta. A route that does not use the jets, the flow or N."""
    u = Fe.subs(eta, x_ / rho_)
    dx = lambda e: sp.diff(e, x_)
    dr = lambda e: sp.diff(e, rho_)
    R3 = cc.printed_block(u, dx, dr, rho_)
    pr = cc.pair(R3)
    E, _ = cc.EB(pr["L2"], pr["L1"], pr["w2"], u, dx, dr)
    S = (4 * pr["h"] * E).subs(rho_, 1).subs(x_, eta)
    return sp.cancel(sp.together(S))


def first_positive_roots(expr, lo=0, hi=50, dps=40):
    """Real roots of a rational function's numerator in (lo, hi), sorted (sympy, exact isolation, then mpmath)."""
    num = sp.numer(sp.together(expr))
    P = sp.Poly(sp.expand(num), eta)
    rts = [r for r in sp.Poly(P, eta).real_roots()]
    vals = sorted(sp.N(r, dps) for r in rts if lo < sp.N(r, 30) < hi)
    return vals


# the planted shifts: name -> (Eq, F(eta) as a sympy expression or None, start state (F, F', F''), description)
def _poly_case(f0, g0, a2, a3, name):
    Fp = f0 + g0 * eta + a2 * eta**2 + a3 * eta**3
    return Eq(F2 - (2 * a2 + 6 * a3 * eta), name), Fp, [0.0, float(f0), float(g0), float(2 * a2)]


def planted_cases():
    out = {}
    # cubic polynomial shifts F = f0 + g0 eta + a2 eta^2 + a3 eta^3 with N = F'' - F''(eta): a regular ODE (N2 = 1)
    out["P1a"] = _poly_case(R(3, 2), R(-1, 2), R(1), R(1, 2), "P1a: Sigma = 0 first")
    out["P1b"] = _poly_case(R(1, 2), R(1, 2), R(-1), R(1, 2), "P1b: F' = 0 first")
    out["P1c"] = _poly_case(R(1, 2), R(3), R(-3, 2), R(0), "P1c: a zero of S before F' = 0")
    # P4: N = (F'' - G)(kappa F''^2 + 100), kappa = F^2 - eta^2 - 1: the member F'' = G crosses kappa = 0 (a3 = 0) with N2 = 9 kappa + 100
    G = R(-3)
    Fk = R(1, 2) + 3 * eta + G / 2 * eta**2
    out["P4"] = (Eq((F2 - G) * ((F0**2 - eta**2 - 1) * F2**2 + 100), "P4: crosses kappa = 0"), Fk, [0.0, 0.5, 3.0, float(G)])
    return out


def exact_events(Fe, hi=50):
    """Positive real roots of F' and of Sigma along the exact shift Fe(eta): [(kind, root as mpf), ...] sorted."""
    d1, d2 = sp.diff(Fe, eta), sp.diff(Fe, eta, 2)
    sig = sp.expand(SIGMA.subs({F0: Fe, F1: d1, F2: d2}))
    ev = []
    for kind, ex in (("F'=0", d1), ("S11=0", sig)):
        for r in sp.Poly(ex, eta).real_roots():
            rv = sp.N(r, 40)
            if rv > 0:
                ev.append((kind, mp.mpf(str(rv))))
    return sorted(ev, key=lambda t: t[1])


def flow_state_at_eta(res, e):
    """State (eta, F, F', F'') of a flow at eta = e by bisection of the dense solution on the monotone part before the end."""
    sol = res["sol"]
    lo, hi = sol.t[0], res["s_end"]
    d = res["direction"]
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if d * (sol.sol(mid)[0] - e) < 0:
            lo = mid
        else:
            hi = mid
    return sol.sol(0.5 * (lo + hi))


# ---------------------------------------------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------------------------------------------
def c_geom():
    """The own-Ricci hats give N of det_classify, Sigma = 4 h S11 is a polynomial, F''' is a derivative of F'' along N = 0."""
    sys.argv = _argv[:1]
    import det_classify as dc  # noqa: E402
    sys.argv = _argv
    Ndc = dc.conical_N()
    syms = {s.name: s for s in Ndc.free_symbols}
    sub = {syms[k]: v for k, v in (("F0", F0), ("F1", F1), ("F2", F2), ("eta", eta)) if k in syms}
    if MUT == "geom-n":
        Ndc = dc.conical_N(c33=3)
        syms = {s.name: s for s in Ndc.free_symbols}
        sub = {syms[k]: v for k, v in (("F0", F0), ("F1", F1), ("F2", F2), ("eta", eta)) if k in syms}
    d1 = sp.expand(Ndc.xreplace(sub) - NCON)
    ok_n = d1 == 0
    sig = SIGMA_BAD if MUT == "geom-sig" else SIGMA
    ok_sig = sp.simplify(sig - 4 * H_SYM * PAIR["S11"]) == 0 and sp.Poly(sig, eta, F0, F1, F2).total_degree() > 0
    check("geom", ok_n and ok_sig, f"N from the hats equals det_classify.conical_N: {ok_n}; Sigma = 4 h S11 is a polynomial of degree "
          f"{sp.Poly(SIGMA, eta, F0, F1, F2).total_degree()}: {ok_sig}")


# ---------------------------------------------------------------------------------------------------------------
# The analysis of S along a member: sign changes, and whether S vanishes on an interval
# ---------------------------------------------------------------------------------------------------------------
FLAT_TOL = 1e-9  # |S|/scale below this counts as zero
FLAT_RUN = 3  # this many consecutive grid points at zero: S vanishes on an interval


def analyze_S(etas, sn, flat_run=None):
    """Grid analysis of sn = S/scale: the cells (i, i+1) with a sign change, the longest run of points with |sn| <= FLAT_TOL, whether
    that run reaches FLAT_RUN (S vanishes on an interval), and the smallest |sn| at the points outside the sign-change cells."""
    flat_run = FLAT_RUN if flat_run is None else flat_run
    sn = np.asarray(sn, float)
    cells = [i for i in range(len(sn) - 1) if sn[i] * sn[i + 1] < 0]
    tiny = np.abs(sn) <= FLAT_TOL
    run = best = 0
    for t in tiny:
        run = run + 1 if t else 0
        best = max(best, run)
    near = set()
    for i in cells:
        near.update((i, i + 1))
    rest = [abs(sn[i]) for i in range(len(sn)) if i not in near]
    return dict(cells=cells, run=best, flat=best >= flat_run, minabs=min(rest) if rest else float("nan"))


def refine_zero(fn, a, b, n=100):
    """A zero of fn between a and b (fn(a) fn(b) < 0) by bisection."""
    fa = fn(a)
    for _ in range(n):
        m = 0.5 * (a + b)
        fm = fn(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        if abs(b - a) <= 1e-16 * max(1.0, abs(a)):
            break
    return 0.5 * (a + b)


# ---------------------------------------------------------------------------------------------------------------
# Planted checks. Each recovers a degeneration whose place is known exactly, through the same flow and locator.
# ---------------------------------------------------------------------------------------------------------------
TOL_PLANT = 1e-10


def _end(res):
    """The terminal event of a flow: (kind, eta)."""
    for nm, e, s_e, y in res["events"]:
        if nm in ("fold", "blowup", "eta_max"):
            return nm, e
    return None, None


def _ev(res, kind):
    return [e for nm, e, s_e, y in res["events"] if nm == kind]


def _match(found, exact, tol=TOL_PLANT):
    """Same count, and every found value within tol of the exact value in order; returns (ok, worst error)."""
    if len(found) != len(exact):
        return False, float("inf")
    err = max([abs(mp.mpf(a) - b) for a, b in zip(found, exact)] + [mp.mpf(0)])
    return err <= tol, float(err)


def c_planted_f1():
    """Every zero of F' on (0, 3) is found at its exact place on three planted shifts, and the member runs on to eta_max (P1b, P1c, P4)."""
    cases = planted_cases()
    ok = True
    for key in ("P1b", "P1c", "P4"):
        eq, Fe, y0 = cases[key]
        ex = [r for k, r in exact_events(Fe) if k == "F'=0" and r < 3]
        res = flow(eq, y0, eta_max=3.0, mut=MUT if MUT == "ev-f1" else None)
        got = _ev(res, "F'=0")
        m, err = _match(got, ex)
        ok &= m and _end(res)[0] == "eta_max"
        print(f"    {key}: F' = 0 at {[round(g, 12) for g in got]}, exact {[mp.nstr(r, 14) for r in ex]}, worst error {err:.2e}; ends {_end(res)[0]}")
    check("planted_f1", ok, f"every zero of F' recovered to {TOL_PLANT:g} on three planted shifts, the member continuing through them: {ok}")


def c_planted_sig():
    """Every zero of Sigma (S11 = 0; w^2 <= 0 in between) on (0, 3) of P1a (a window of Sigma >= 0 first, then F' = 0) is found at its exact place."""
    eq, Fe, y0 = planted_cases()["P1a"]
    ex = [r for k, r in exact_events(Fe) if k == "S11=0" and r < 3]
    res = flow(eq, y0, eta_max=3.0, mut=MUT if MUT == "ev-sig" else None)
    got = _ev(res, "S11=0")
    m, err = _match(got, ex)
    print(f"    P1a: S11 = 0 at {[round(g, 12) for g in got]}, exact {[mp.nstr(r, 14) for r in ex]}, worst error {err:.2e}; F' = 0 at {[round(g, 8) for g in _ev(res, chr(70) + chr(39) + '=0')]}")
    check("planted_sig", m, f"both Sigma zeros of the window recovered to {TOL_PLANT:g}: {m}")


def c_planted_fold():
    """A fold (dN/dF'' = 0) at eta* = 7/5 of N = F''^2 - c^2 (eta* - eta): the flow turns the curve around and stops there."""
    c, es = R(3, 2), R(7, 5)
    eq = Eq(F2**2 - c**2 * (es - eta), "P2: fold")
    res = flow(eq, [0.0, 0.8, 1.1, float(c * sp.sqrt(es))], eta_max=3.0, mut=MUT if MUT == "ev-fold" else None)
    nm, e = _end(res)
    err = abs(e - float(es)) if e is not None else float("inf")
    ok = nm == "fold" and err <= TOL_PLANT
    print(f"    P2: end {nm} at {e:.15g}, exact {float(es)}, error {err:.2e}")
    check("planted_fold", ok, f"fold located to {TOL_PLANT:g}: {ok}")


def c_planted_f0():
    """F -> 0 with F ~ c (eta* - eta)^alpha, alpha = 7/20, eta* = 13/10 (the leading balance of #167 at small F), located from the blow-up."""
    al, es, f0 = R(7, 20), R(13, 10), 0.9
    g0 = -float(al) * f0 / float(es)
    eq = Eq(al * F0 * F2 - (al - 1) * F1**2, "P3: F -> 0")
    res = flow(eq, [0.0, f0, g0, (float(al) - 1) / float(al) * g0**2 / f0], eta_max=3.0)
    nm, _ = _end(res)
    kind, est, spread = locate_end(res, eq, mut=MUT if MUT == "loc-q" else None)
    err = abs(est - float(es))
    ok = nm == "blowup" and kind == "F->0" and err <= 1e-9
    print(f"    P3: end {nm}, kind {kind}, eta* = {est:.15g} (exact {float(es)}), error {err:.2e}, window spread {spread:.1e}")
    check("planted_f0", ok, f"F -> 0 end classified and located to 1e-9: {ok}")


def c_planted_kappa():
    """The member of N = (F'' - G)(kappa F''^2 + 100) crosses kappa = F^2 - eta^2 - 1 = 0 (a3 = 0) with N2 = 9 kappa + 100 != 0 (P4): every
    crossing on (0, 3) is recorded where it is, and none is an end (the member runs to eta_max)."""
    eq, Fe, y0 = planted_cases()["P4"]
    ex = sorted(mp.mpf(str(sp.N(r, 40))) for r in sp.Poly(sp.expand(Fe**2 - eta**2 - 1), eta).real_roots() if 0 < r < 3)
    res = flow(eq, y0, eta_max=3.0, mut=MUT if MUT == "ev-kappa" else None)
    got = _ev(res, "kappa=0")
    m, err = _match(got, ex)
    ok = m and _end(res)[0] == "eta_max"
    print(f"    P4: kappa = 0 at {got}, exact {[mp.nstr(r, 16) for r in ex]}, worst error {err:.2e}; ends {_end(res)[0]}")
    check("planted_kappa", ok, f"a3 = 0 crossed and recorded to {TOL_PLANT:g}, not an end: {ok}")


def scan_S(eq, statefun, grid, mut=None, zero_tol=1e-6):
    """S along a member on a grid of eta: S/scale at the grid points, the sign-change cells, and each cell refined by bisection on the
    sign of S and classified: a zero if |S|/scale <= zero_tol at the point found, a pole (or other discontinuity) otherwise.
    statefun(eta) -> the state (eta, F, F', F'') of the member there."""
    vals = [S_at(eq, *statefun(e), mut=mut) for e in grid]
    sn = np.array([float(v[0] / v[1]) for v in vals])
    an = analyze_S(grid, sn)
    zeros, poles = [], []
    for i in an["cells"]:
        z = refine_zero(lambda t: float(S_at(eq, *statefun(t), mut=mut)[0]), grid[i], grid[i + 1])
        Sz, scz = S_at(eq, *statefun(z), mut=mut)[:2]
        (zeros if abs(Sz / scz) <= zero_tol else poles).append(z)
    an.update(zeros=zeros, poles=poles, sn=sn)
    return an


def c_planted_S():
    """S = 4 h E along the flow of a planted shift on (0, 3), through its poles (F' = 0, Sigma = 0) and its window of w^2 < 0, against S
    from own derivatives of u(x, rho) (printed_block, pair, EB with sympy d/dx, d/drho): at 8 points, and the zeros found by scan_S
    against the roots of the exact numerator, the poles against the denominator."""
    cases = planted_cases()
    ok, worst = True, 0.0
    mut = MUT if MUT == "s-f3" else None
    for key in ("P1a", "P1b", "P1c"):
        eq, Fe, y0 = cases[key]
        Sx = exact_S_poly(Fe)
        Sf = sp.lambdify(eta, Sx, "mpmath")
        res = flow(eq, y0, eta_max=3.0)
        sf = lambda e: flow_state_at_eta(res, e)  # noqa: E731
        num, den = sp.fraction(sp.cancel(Sx))
        rz = sorted(float(r) for r in sp.Poly(num, eta).real_roots() if 0.001 < r < 2.999)
        rp = sorted(float(r) for r in sp.Poly(den, eta).real_roots() if 0.001 < r < 2.999)
        pts = [0.01, 0.04, 0.09, 0.14, 0.27, 0.5, 1.5, 2.5]
        rel = []
        for e in pts:
            st = sf(e)
            S, sc, h, sg = S_at(eq, *st, mut=mut)
            rel.append(abs(S - Sf(mp.mpf(float(st[0])))) / sc)
        worst = max(worst, float(max(rel)))
        an = scan_S(eq, sf, np.geomspace(1e-3, 2.999, 500), mut=mut)
        zok = len(an["zeros"]) == len(rz) and all(abs(a - b) <= 1e-9 for a, b in zip(an["zeros"], rz))
        pok = len(an["poles"]) <= len(rp) and all(min(abs(a - b) for b in rp) <= 1e-9 for a in an["poles"])
        ok &= max(rel) <= 1e-9 and zok and pok and not an["flat"]
        print(f"    {key}: |S - exact|/scale at 8 points <= {float(max(rel)):.2e}; zeros exact {[round(r, 9) for r in rz]}, scan_S {[round(float(r), 9) for r in an['zeros']]}; "
              f"poles found {[round(float(r), 9) for r in an['poles']]} of the exact denominator's {[round(r, 9) for r in rp]}")
    check("planted_S", ok, f"S against exact derivatives to 1e-9 of its scale (worst {worst:.1e}), its zeros at the exact numerator roots to 1e-9 and its poles at "
          f"denominator roots, through the poles and the window of w^2 < 0: {ok}")


def c_planted_analyzer():
    """analyze_S on constructed arrays: three simple zeros are counted, an interval of zeros is flagged, noise at 1e-13 is flagged."""
    e = np.linspace(0.01, 1.0, 200)
    a = analyze_S(e, np.sin(7 * e), flat_run=10**9 if MUT == "an-run" else None)  # zeros at k pi/7 in the range: 0.449, 0.898
    z = np.where(np.abs(e - 0.5) < 0.1, 0.0, 0.3 * (e - 0.4) * (e - 0.6))
    b = analyze_S(e, z, flat_run=10**9 if MUT == "an-run" else None)
    nz = 1e-13 * np.sin(1000 * e)
    c = analyze_S(e, nz + np.where(e < 0.5, 0.5, 0.0), flat_run=10**9 if MUT == "an-run" else None)  # noise on [0.5, 1]
    ok = len(a["cells"]) == 2 and not a["flat"] and b["flat"] and c["flat"]
    print(f"    sin(7 eta): {len(a['cells'])} sign changes, flat {a['flat']}, min |sn| away from them {a['minabs']:.2e}; interval of zeros: flat {b['flat']} (run {b['run']}); noise on [0.5, 1]: flat {c['flat']} (run {c['run']})")
    check("planted_analyzer", ok, f"two simple zeros counted and not flat; the interval and the noise flagged flat: {ok}")


CHECKS = [("geom", c_geom), ("planted_f1", c_planted_f1), ("planted_sig", c_planted_sig), ("planted_fold", c_planted_fold),
          ("planted_f0", c_planted_f0), ("planted_kappa", c_planted_kappa), ("planted_S", c_planted_S), ("planted_analyzer", c_planted_analyzer)]


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"  ({time.time() - t1:.0f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    failed = main()
    sys.exit(0 if not failed else 1)
