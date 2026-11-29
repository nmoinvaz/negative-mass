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
import json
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
    "f1l-coef": (["f1_locus"], "a3 with the coefficient 3 in place of 2 in the comparison"),
    "an-run": (["planted_analyzer"], "the flat-run length is infinite"),
    "real-f1": (["members_C"], "route A's F' = 0 event is |F'| - 0.05 (symmetric in the sign of g)"),
    "crate-f1": (["members_C"], "route C's F' = 0 event is |F'| - 0.05"),
    "real-end": (["members_C"], "route A's end eta* is shifted by 1e-6"),
    "real-state": (["members_C"], "route A's F' is scaled by 1 + 1e-5 in the state comparison"),
    "real-stab": (["members_A", "members_C"], "route A without the N = 0 stabilization (stab = 0): its N drifts and its states leave the crate's"),
    "sym-mirror": (["members_A"], "the minus side of (f, g) is compared with the plus side of (f, g) in place of (f, -g)"),
    "scan-zero": (["S_scan"], "S is set to 0 for |eta| > 1 before the scan"),
    "scan-pole": (["S_scan"], "S changes sign at |eta| = 1 (a pole at no F'=0 or S11=0 event)"),
    "near0-term": (["near0"], "S2 with the sign of its second term flipped"),
    "coord-u": (["coord_s"], "the coordinate components k_t = alpha - beta u"),
}
REAL_MUTS = ("real-f1", "crate-f1", "real-end", "real-state", "real-stab", "sym-mirror", "scan-zero", "scan-pole", "near0-term", "coord-u")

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
        self.n3_np = sp.lambdify(ARGS4, n3, "numpy", cse=True)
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
    S = 4 * h * E
    if mut == "scan-zero" and abs(e) > 1:  # S forced to zero for |eta| > 1
        S = mp.mpf(0)
    if mut == "scan-pole" and abs(e) > 1:  # S changes sign at |eta| = 1, a discontinuity that is no pole of the member
        S = -S
    return S, 4 * abs(h) * (abs(E1) + abs(E - E1)), h, sg


# ---------------------------------------------------------------------------------------------------------------
# Route A: the desingularized flow. N = 0 defines a curve in (eta, F, F', F''); with N2 = dN/dF'' the flow
#   d eta/ds = N2, dF/ds = F' N2, dF'/ds = F'' N2, dF''/ds = -(N_eta + F' N_F + F'' N_F')
# keeps N constant, is regular where N2 = 0 (a fold: eta turns back), and is the member's ODE reparametrized where N2 != 0.
# ---------------------------------------------------------------------------------------------------------------
BIG = 1e12


SIGMA_BAD = sp.expand(F1**2 * eta**2 * (2 * F0 * F2 - F1**2 * eta**2 + 2 * F1**2) - (F0 * F1 + F0 * F2 * eta + F1**2 * eta) ** 2)
_np_sigma_bad = sp.lambdify(ARGS4, SIGMA_BAD, "numpy", cse=True)


def flow(eq, y0, direction=1.0, eta_max=200.0, rtol=1e-13, atol=1e-16, big=BIG, smax=1e7, max_step=0.01, mut=None, budget=300.0, stab=20.0):
    """Integrate from y0 = (eta, F, F', F'') in the direction of increasing eta (direction = 1) or decreasing (-1) until the first
    of: F' = 0, Sigma = 0 (S11 = 0), N2 = 0 (fold), max(|F'|, |F''|) > big, |eta| = eta_max. Non-terminal: F = 0, kappa = 0.
    Returns a dict with the event list, the end state and the dense solution."""
    n2_0 = eq.f(*y0)[4]
    sg = direction * np.sign(n2_0)

    def rhs(s, y):
        N, Ne, Na, Nb, Nc = eq.f(*y)
        v = np.array([Nc, y[2] * Nc, y[3] * Nc, -(Ne + y[2] * Na + y[3] * Nb)]) * sg
        nrm = np.sqrt(sum((v[i] / max(1.0, abs(y[i]))) ** 2 for i in range(4)))
        if not (np.isfinite(nrm) and nrm > 0):
            raise FloatingPointError("non-finite or vanishing flow")
        out_ = v / nrm
        if stab:  # N = 0 attracting: minus stab * N grad N / |grad N|^2 (zero on the member, keeps a transverse error from growing)
            gr = np.array([Ne, Na, Nb, Nc])
            out_ = out_ - stab * N * gr / float(gr @ gr)
        return out_

    def term(fn):
        fn.terminal = True
        fn.direction = 0
        return fn

    def ev_f1(s, y):
        return (abs(y[2]) - 0.05 if mut == "real-f1" else y[2] - (1e-3 if mut == "ev-f1" else 0.0))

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
    def ev_kend(s, y):  # F^2 - eta^2 - 1 relatively below 1e-7 with |F''| above 100: the walk's a3 -> 0 end (F'' ~ ln creeps)
        rel = abs(y[1] ** 2 - y[0] ** 2 - 1.0) / (y[1] ** 2 + y[0] ** 2 + 1.0)
        return max(np.log10(max(rel, 1e-300)) + 7.0, 2.0 - np.log10(max(abs(y[3]), 1.0)))

    deadline = time.time() + budget

    def ev_budget(s, y):
        return 1.0 if time.time() < deadline else -1.0

    terms = [("fold", term(ev_n2)), ("blowup", term(ev_blow)), ("eta_max", term(ev_eta)), ("kappa_end", term(ev_kend)), ("budget", term(ev_budget))]
    nonterm = [("F'=0", ev_f1), ("S11=0", ev_sig), ("F=0", ev_f0), ("kappa=0", ev_kappa)]
    fns = [t[1] for t in terms] + [t[1] for t in nonterm]
    try:
        sol = solve_ivp(rhs, (0.0, smax), np.array(y0, float), method="DOP853", rtol=rtol, atol=atol, events=fns, dense_output=True,
                        max_step=max_step)
    except FloatingPointError as ex:
        return dict(status=-2, message=str(ex), sol=None, events=[], nfev=0, y_end=None, s_end=None, end=None, direction=direction, sg=sg)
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
    """Classify and locate the singular eta* of a flow that ended in 'blowup' or 'kappa_end'. For any power law X ~ c (eta* - eta)^a,
    X/X' is linear in eta with its zero at eta*. F -> 0: X = F, when delta |F'|/F at the zero of F/F' equals the exponent 2/(eta*^2 + 4) of the small-F balance
    to 10% (an end with F' -> infinity and F finite gives 0 there). Otherwise X = F'' (F''/F''' from N), and the end is a3 -> 0 if F^2 - eta^2 - 1 is relatively below
    1e-3 there, else 'other'. kappa_end: kappa(eta) is smooth through F'' ~ ln, its zero by a linear fit. Returns (kind, eta*, spread
    of the fit over two windows)."""
    sol = res["sol"]
    s1 = res["s_end"]
    ss = np.linspace(max(sol.t[0], s1 - 8.0), s1, 800)
    Y = sol.sol(ss)
    et, f, g, c = Y[0], Y[1], Y[2], Y[3]

    def zero2(q, sel):
        sel = sel[-2 * nwin:]
        if len(sel) < 6:
            return float("nan"), float("nan")
        est = []
        for part in (sel[-nwin:], sel[-2 * nwin:-nwin] if len(sel) >= 2 * nwin else sel[: len(sel) // 2]):
            p_ = np.polyfit(et[part], q[part], 1)
            est.append(-p_[1] / p_[0])
        return est[0], abs(est[0] - est[1])

    if res["end"] == "kappa_end":
        kap_ = f**2 - et**2 - 1.0
        return ("a3->0",) + zero2(kap_, np.arange(len(et)))
    last = et[-1]
    selF = np.where(abs(g) > 1e3)[0]
    zF, spF = zero2(f if mut == "loc-q" else f / g, selF)
    if zF == zF:
        # F ~ c delta^alpha gives alpha = delta |F'|/F at distance delta = |zF - last|; the leading balance at small F fixes
        # alpha = 2/(eta*^2 + 4) (#167 section 3). An end with F' -> infinity and F finite has delta |F'|/F -> 0 instead.
        alpha = abs(zF - last) * abs(g[-1]) / abs(f[-1])
        if abs(alpha - 2.0 / (zF**2 + 4.0)) <= 0.1 * 2.0 / (zF**2 + 4.0):
            return "F->0", zF, spF
    f3 = eq.n3_np(et, f, g, c)
    selC = np.where(abs(c) > 1e3)[0]
    zC, spC = zero2(c / f3, selC)
    kap = abs(f[-1] ** 2 - et[-1] ** 2 - 1) / (f[-1] ** 2 + et[-1] ** 2 + 1)
    return ("a3->0" if kap < 1e-3 else "other"), zC, spC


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


def c_f1_locus():
    """On F' = 0 the cubic N loses every term but the first: N = a3 F''^3, a3 = 2 F eta^2 (F^2 - eta^2 - 1), N_F'' = 3 a3 F''^2, and
    Sigma = -(F F'' eta)^2 (so w^2 > 0 on both sides of a zero of F'). A member with F' = 0 and F'' != 0 therefore has F = 0 or F^2 = eta^2 + 1 there."""
    a3 = 2 * F0 * eta**2 * (F0**2 - eta**2 - 1)
    if MUT == "f1l-coef":
        a3 = a3 * 3 / 2
    ok1 = sp.expand(NCON.subs(F1, 0) - a3 * F2**3) == 0
    ok2 = sp.expand(sp.diff(NCON, F2).subs(F1, 0) - 3 * a3 * F2**2) == 0
    ok3 = sp.expand(SIGMA.subs(F1, 0) + (F0 * F2 * eta) ** 2) == 0
    fac = all(sp.Poly(sp.expand(NCON), F2).coeff_monomial(F2**k).subs(F1, 0) == 0 for k in (0, 1, 2))
    check("f1_locus", ok1 and ok2 and ok3 and fac, f"N(F' = 0) = a3 F''^3: {ok1}; N_F''(F' = 0) = 3 a3 F''^2: {ok2}; Sigma(F' = 0) = -(F F'' eta)^2: {ok3}; the F''^2, F'', 1 coefficients vanish at F' = 0: {fac}")


# ---------------------------------------------------------------------------------------------------------------
# Planted checks. Each recovers a degeneration whose place is known exactly, through the same flow and locator.
# ---------------------------------------------------------------------------------------------------------------
TOL_PLANT = 1e-10


def _end(res):
    """The terminal event of a flow: (kind, eta)."""
    for nm, e, s_e, y in res["events"]:
        if nm in ("fold", "blowup", "eta_max", "kappa_end", "budget"):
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


def scan_S(eq, statefun, grid, mut=None, zero_tol=1e-6, states=None):
    """S along a member on a grid of eta: S/scale at the grid points, the sign-change cells, and each cell refined by bisection on the
    sign of S and classified: a zero if |S|/scale <= zero_tol at the point found, a pole (or other discontinuity) otherwise.
    statefun(eta) -> the state (eta, F, F', F'') of the member there."""
    vals = [S_at(eq, *(states[i] if states is not None else statefun(e)), mut=mut) for i, e in enumerate(grid)]
    sn = np.array([float(v[0] / v[1]) for v in vals])
    Sg = np.array([float(v[0]) for v in vals])
    an = analyze_S(grid, sn)
    zeros, poles = [], []
    for i in an["cells"]:
        z = refine_zero(lambda t: float(S_at(eq, *statefun(t), mut=mut)[0]), grid[i], grid[i + 1])
        Sz, scz = S_at(eq, *statefun(z), mut=mut)[:2]
        (zeros if abs(Sz / scz) <= zero_tol else poles).append(z)
    an.update(zeros=zeros, poles=poles, sn=sn, S=Sg)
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



# ---------------------------------------------------------------------------------------------------------------
# The members, and route C (the crate through `walkstate`)
# ---------------------------------------------------------------------------------------------------------------
M100 = [(f, g) for f in (0.1, 0.25, 0.5, 0.75, 1.5, 2.0, 3.0, 5.0, -0.5, -2.0) for g in (0.01, 0.1, 1.0, 10.0, 100.0, -0.01, -0.1, -1.0, -10.0, -100.0)]
MG = [(f, g) for f in (0.2, 0.4, 0.6, 0.8, 0.9, 1.1, 1.25, 1.75, 2.5, 4.0, 8.0) for g in (0.03, 0.3, 3.0, 30.0, -0.03, -0.3, -3.0, -30.0)]
MEMBERS = M100 + MG
# the control subset: member-sides on which a mutated run of the member checks is made (listed before any member run)
CTL_SIDES = [(2.0, 1.0, 1), (2.0, -1.0, -1), (2.0, -1.0, 1), (3.0, 0.1, 1), (3.0, -0.1, -1), (3.0, -0.1, 1), (0.6, 3.0, 1), (0.6, -3.0, -1),
             (0.6, -3.0, 1), (3.0, 100.0, 1), (3.0, -100.0, -1), (3.0, -100.0, 1)]
COORD_MEMBERS = [(2.0, 1.0), (0.5, -0.1), (3.0, 10.0), (-2.0, 0.1), (1.5, -1.0), (5.0, 0.01),
                 (0.4, 0.3), (0.9, 3.0), (1.1, -3.0), (4.0, 30.0), (8.0, 0.03), (0.2, -30.0)]
BIN = os.path.join(HERE, "conical_global", "target", "release", "conical_global")
ETA_MAX = 200.0
CONICAL = None


def conical_eq():
    global CONICAL
    if CONICAL is None:
        CONICAL = Eq(NCON, "conical N")
    return CONICAL


_mp_sigma = sp.lambdify(ARGS4, SIGMA, "mpmath", cse=True)
_mp_sigma_bad = sp.lambdify(ARGS4, SIGMA_BAD, "mpmath", cse=True)
_NP = sp.Poly(NCON, eta, F0, F1, F2)
_NEXP = np.array([m for m, c in _NP.terms()], float)
_NCOF = np.array([abs(float(c)) for m, c in _NP.terms()])


def n_rel(eq_f, y):
    """|N| / sum of the absolute values of N's terms at the state y = (eta, F, F', F'')."""
    N = eq_f(*y)[0]
    sc = float(np.sum(_NCOF * np.prod(np.abs(np.array(y, float)) ** _NEXP, axis=1)))
    return abs(N) / sc if sc > 0 else 0.0


def dd_str(x):
    hi = float(x)
    return f"{hi!r}:{float(mp.mpf(x) - mp.mpf(hi))!r}"


def crate_walk(x0, st, x1, f0):
    """One `walkstate` call: from (x0, st = (F, F', F'') as mp numbers) to x1. Returns the parsed JSON, with 'st' as mp numbers."""
    args = [BIN, "walkstate", repr(float(x0)), dd_str(st[0]), dd_str(st[1]), dd_str(st[2]), repr(float(x1)), repr(float(f0)), "--rstop=1e-8"]
    p = subprocess.run(args, capture_output=True, text=True, timeout=900)
    if p.returncode != 0 or not p.stdout.strip():
        raise RuntimeError(f"crate failed {args}: {p.stderr[-500:]}")
    j = json.loads(p.stdout.strip().splitlines()[-1])
    j["st"] = tuple(mp.mpf(a) + mp.mpf(b) for a, b in j["state"])
    return j


def start_state_mp(f, g):
    f, g = mp.mpf(f), mp.mpf(g)
    return (f, g, -g * g / f)


def c_values(x, st):
    """(F', Sigma, N2) at a state, mp."""
    eq = conical_eq()
    return st[1], _mp_sigma(mp.mpf(x), *st), eq.n2_mp(mp.mpf(x), *st)


class Chain:
    """The crate's states on the geometric grid |eta| = 1e-6 * 1.02^j (and the end), chained from the last state."""

    def __init__(self, f, g, sgn, ratio=1.02, x_first=1e-6, mut=None):
        self.f, self.g, self.sgn, self.mut = f, g, sgn, mut
        self.xs, self.sts = [0.0], [start_state_mp(f, g)]
        self.end = None
        j = 0
        while True:
            xn = sgn * min(x_first * ratio**j, ETA_MAX)
            out = crate_walk(self.xs[-1], self.sts[-1], xn, f)
            if out["outcome"] != "End":
                self.end = dict(kind=out["outcome"], x=out["x"], bar=(out["sing"] or {}).get("bar"), xstar=(out["sing"] or {}).get("xstar"),
                                ckind=(out["sing"] or {}).get("kind"))
                if out["x"] != self.xs[-1]:
                    self.xs.append(out["x"])
                    self.sts.append(out["st"])
                break
            self.xs.append(xn)
            self.sts.append(out["st"])
            if abs(xn) >= ETA_MAX:
                self.end = dict(kind="End", x=xn, bar=None, xstar=None, ckind=None)
                break
            j += 1

    def state_at(self, x):
        """State at x (inside the chain's range) from the nearest lower grid state."""
        a = np.abs(self.xs)
        i = int(np.searchsorted(a, abs(x), side="right")) - 1
        i = max(0, min(i, len(self.xs) - 1))
        if self.xs[i] == x:
            return self.sts[i]
        return crate_walk(self.xs[i], self.sts[i], x, self.f)["st"]

    def _val(self, which, x, st):
        """The event function at a state: F' (|F'| - 0.05 under the control crate-f1) or Sigma."""
        if which == "f1":
            return abs(st[1]) - 0.05 if self.mut == "crate-f1" else st[1]
        return _mp_sigma(mp.mpf(x), *st)

    def events(self):
        """All sign changes of F' (against its sign at 0) and of Sigma (negative at 0) on the grid, each bisected to 1e-13 relative."""
        res = []
        for which in ("f1", "sig"):
            sg0 = -1 if which == "sig" else (1 if self.g > 0 else -1)  # the value at 0 is g (F') and -f^2 g^2 (Sigma)
            v = [self._val(which, x, st) * sg0 for x, st in zip(self.xs[1:], self.sts[1:])]
            for i in range(len(v) - 1):
                if v[i] * v[i + 1] < 0:
                    a, b = self.xs[i + 1], self.xs[i + 2]
                    fa = v[i]
                    for _ in range(60):
                        m = 0.5 * (a + b)
                        fm = self._val(which, m, self.state_at(m)) * sg0
                        if fa * fm <= 0:
                            b = m
                        else:
                            a, fa = m, fm
                        if abs(b - a) <= 1e-13 * max(1.0, abs(a)):
                            break
                    res.append(("F'=0" if which == "f1" else "S11=0", 0.5 * (a + b)))
        return sorted(res, key=lambda t: abs(t[1]))


# ---------------------------------------------------------------------------------------------------------------
# One member-side: route A, route C, S along C's states
# ---------------------------------------------------------------------------------------------------------------
def side_A(f, g, sgn, mut=None):
    eq = conical_eq()
    kw = dict(stab=0.0) if mut == "real-stab" else {}
    res = flow(eq, [0.0, f, g, float(-g * g / f)], direction=float(sgn), eta_max=ETA_MAX, mut="real-f1" if mut == "real-f1" else None, **kw)
    ev = [(nm, e) for nm, e, _, _ in res["events"] if nm in ("F'=0", "S11=0")]
    kap = [e for nm, e, _, _ in res["events"] if nm == "kappa=0"]
    end, eend = _end(res)
    rec = dict(status=int(res["status"]), nfev=int(res["nfev"]), events=ev, kappa=kap, end=end, eta_end=eend, end_kind=None)
    if res["sol"] is None:
        rec.update(end="nonfinite", eta_end=float("nan"), drift=0.0, spread=0.0)
        rec["_res"] = None
        return rec
    if end in ("blowup", "kappa_end"):
        kind, est, spread = locate_end(res, eq)
        rec.update(end_kind=kind, eta_end=est, spread=spread)
    elif end == "eta_max":
        rec["eta_end"] = sgn * ETA_MAX
    top = abs(rec["eta_end"]) if rec["eta_end"] == rec["eta_end"] and end is not None else ETA_MAX
    drift = 0.0
    for e in np.geomspace(1e-6, 0.9 * top, 50):
        y = flow_state_at_eta(res, sgn * e)
        if abs(y[3]) <= 1e6:
            drift = max(drift, n_rel(eq.f, y))
    rec["drift"] = drift
    rec["_res"] = res
    return rec


def side_C(f, g, sgn, mut=None):
    ch = Chain(f, g, sgn, mut="crate-f1" if mut == "crate-f1" else None)
    ev = ch.events()
    e = ch.end
    if e["kind"] == "NonFinite":
        st = ch.sts[-1]
        r3 = abs(st[0] ** 2 - e["x"] ** 2 - 1) / (st[0] ** 2 + e["x"] ** 2 + 1)
        e["ckind"] = "kappa" if r3 <= 1e-6 else "other"
    return ch, dict(events=ev, end=e)


def end_class_C(e):
    """The comparison class of a crate end: End, fold, F->0, a3->0 (also NonFinite at kappa), other."""
    if e["kind"] == "End":
        return "End"
    if e["kind"] == "StepLimit":
        return "StepLimit"
    ck = e.get("ckind")
    return {"fold": "fold", "F->0": "F->0", "a3->0": "a3->0", "kappa": "a3->0", "F->inf": "other", "other": "other"}.get(ck, "other")


def eta_F_C(e):
    return e["xstar"] if e["kind"] == "Singular" and e["xstar"] is not None else e["x"]


def side_S(ch, rec_C, mut=None):
    """scan_S on the crate's states: the grid, the closing points, the zeros and poles, counted before eta_a and eta_F."""
    eq = conical_eq()
    e = ch.end
    xs, sts = list(ch.xs[1:]), list(ch.sts[1:])
    etaF = eta_F_C(e)
    if e["kind"] != "End":
        for d in (1e-2, 1e-3, 1e-4):
            xc = etaF * (1 - d)
            if abs(xc) > abs(xs[-1]):
                continue
            xs.append(xc)
            sts.append(ch.state_at(xc))
        order = np.argsort(np.abs(xs))
        xs = [xs[i] for i in order]
        sts = [sts[i] for i in order]
    grid = np.array(xs, float)
    an = scan_S(eq, lambda t: (t, *ch.state_at(t)), grid, mut=mut, states=[(x, *st) for x, st in zip(xs, sts)])
    events = [t[1] for t in rec_C["events"]]
    pole_ok = all(min([abs(p - q) / max(1.0, abs(p)) for q in events + [etaF]] + [1.0]) <= 1e-6 for p in an["poles"])
    etaa = min([abs(q) for q in events] + [abs(etaF)])
    out = dict(flat=bool(an["flat"]), run=int(an["run"]), minabs=float(an["minabs"]), nzero=len(an["zeros"]), npole=len(an["poles"]),
               zeros=[float(z) for z in an["zeros"]], poles=[float(p) for p in an["poles"]], pole_ok=bool(pole_ok),
               nzero_a=sum(abs(z) < etaa for z in an["zeros"]), npole_a=sum(abs(p) < etaa for p in an["poles"]),
               eta_a=float(etaa), eta_F=float(etaF), npts=len(grid),
               grid=[float(x) for x in grid], S=[float(v) for v in an["S"]], sn=[float(v) for v in an["sn"]])
    return out


def process_side(f, g, sgn, mut=None):
    """All three parts of one member-side, as a JSON-able record."""
    t0 = time.time()
    A = side_A(f, g, sgn, mut)
    res = A.pop("_res")
    ch, C = side_C(f, g, sgn, mut)
    if res is None:
        S = side_S(ch, C, mut)
        return dict(f=f, g=g, sgn=sgn, A=A, C=dict(events=C["events"], end=dict(C["end"]), nstate=len(ch.xs), state_worst=[float("inf")] * 3), S=S, sec=time.time() - t0)
    # states of A against C at 20 grid points up to 0.9 eta_F (iv)
    etaF = eta_F_C(ch.end)
    idx = [i for i in range(1, len(ch.xs)) if abs(ch.xs[i]) <= 0.9 * abs(etaF)]
    pick = [idx[int(round(k))] for k in np.linspace(0, len(idx) - 1, 20)] if idx else []
    worst = [0.0, 0.0, 0.0]
    for i in pick:
        ya = flow_state_at_eta(res, ch.xs[i])
        if mut == "real-state":
            ya = ya * np.array([1, 1 + 1e-5, 1, 1])
        for k in range(3):
            c = float(ch.sts[i][k])
            worst[k] = max(worst[k], abs(ya[k + 1] - c) / max(abs(c), 1e-300))
    S = side_S(ch, C, mut)
    C_out = dict(events=C["events"], end={k: v for k, v in C["end"].items()}, nstate=len(ch.xs), state_worst=worst)
    return dict(f=f, g=g, sgn=sgn, A=A, C=C_out, S=S, sec=time.time() - t0)


def _jd(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


def side_key(f, g, sgn):
    return f"{f!r}|{g!r}|{sgn}"


def run_sides(which, out, mut=None):
    """Append one JSON line per member-side to `out` (resumable)."""
    done = set()
    if os.path.exists(out):
        with open(out) as fh:
            for ln in fh:
                r = json.loads(ln)
                done.add(side_key(r["f"], r["g"], r["sgn"]))
    todo = [(f, g, sg) for (f, g) in MEMBERS for sg in ((1, -1) if which == "all" else (1,) if which == "plus" else (-1,))]
    for f, g, sg in todo:
        if side_key(f, g, sg) in done:
            continue
        r = process_side(f, g, sg, mut)
        with open(out, "a") as fh:
            fh.write(json.dumps(r, default=_jd) + "\n")
        print(f"side f={f} g={g} sgn={sg}: A end {r['A']['end']} {r['A']['eta_end']:.10g}, C end {r['C']['end']['kind']} {eta_F_C(r['C']['end']):.10g}, "
              f"{len(r['A']['events'])} events, S zeros {r['S']['nzero']} poles {r['S']['npole']}, {r['sec']:.1f} s", flush=True)


def load_records(paths):
    recs = {}
    for pth in paths:
        with open(pth) as fh:
            for ln in fh:
                r = json.loads(ln)
                recs[side_key(r["f"], r["g"], r["sgn"])] = r
    return recs



# ---------------------------------------------------------------------------------------------------------------
# The checks on the members
# ---------------------------------------------------------------------------------------------------------------
def tolx(x, t=1e-8):
    return t * max(1.0, abs(x))


def c_members_A(recs):
    bad = []
    for k, r in recs.items():
        A = r["A"]
        if A["status"] < 0 or A["end"] in (None, "nonfinite", "budget"):
            bad.append((k, f"no terminal event, status {A['status']}"))
        if A["drift"] > 1e-9:
            bad.append((k, f"N drift {A['drift']:.1e}"))
    npair = 0

    def same(a, b):
        if a["end"] != b["end"] or a["end_kind"] != b["end_kind"] or len(a["events"]) != len(b["events"]):
            return "end kind or event count differs"
        if a["end"] != "eta_max" and abs(abs(a["eta_end"]) - abs(b["eta_end"])) > 1e-9 * max(1.0, abs(a["eta_end"])):
            return f"eta_end {a['eta_end']!r} against {b['eta_end']!r}"
        for (k1, e1), (k2, e2) in zip(a["events"], b["events"]):
            if k1 != k2 or abs(abs(e1) - abs(e2)) > 1e-9 * max(1.0, abs(e1)):
                return f"event {k1} {e1!r} against {k2} {e2!r}"
        return None

    for k, r in recs.items():
        f, g, sg = r["f"], r["g"], r["sgn"]
        if sg == -1:
            part = recs.get(side_key(f, g if MUT == "sym-mirror" else -g, 1))
            if part is not None:
                npair += 1
                m = same(r["A"], part["A"])
                if m:
                    bad.append((k, "mirror: " + m))
        if sg == 1 and f < 0:
            part = recs.get(side_key(-f, -g, 1))
            if part is not None:
                npair += 1
                m = same(r["A"], part["A"])
                if m:
                    bad.append((k, "F -> -F: " + m))
    ends = {}
    for r in recs.values():
        key = r["A"]["end"] + (":" + r["A"]["end_kind"] if r["A"]["end_kind"] else "")
        ends[key] = ends.get(key, 0) + 1
    for b in bad[:12]:
        print("    bad:", b)
    check("members_A", not bad, f"route A on {len(recs)} member-sides: every flow ends at a terminal event, N drift <= 1e-9 (worst {max(r['A']['drift'] for r in recs.values()):.1e}), "
          f"{npair} symmetry pairs equal to 1e-9; ends {ends}; {len(bad)} failures: {not bad}")


def c_members_C(recs):
    bad, n_kappa, worst_ev, worst_end, n_end_tight, n_end = [], 0, 0.0, 0.0, 0, 0
    wst = [0.0, 0.0, 0.0]
    for k, r in recs.items():
        A, C = r["A"], r["C"]
        ce = C["end"]
        etaF = eta_F_C(ce)
        cc_ = end_class_C(ce)
        if cc_ == "StepLimit":
            bad.append((k, "crate StepLimit"))
            continue
        # (i) events up to the end
        lim = abs(etaF) * (1 - 1e-9)
        ea = sorted([(kd, e) for kd, e in A["events"] if abs(e) < lim], key=lambda t: abs(t[1]))
        ec = sorted([(kd, e) for kd, e in C["events"] if abs(e) < lim], key=lambda t: abs(t[1]))
        if [t[0] for t in ea] != [t[0] for t in ec]:
            bad.append((k, f"events A {ea} against C {ec}"))
        else:
            for (k1, e1), (k2, e2) in zip(ea, ec):
                d = abs(e1 - e2) / max(1.0, abs(e1))
                worst_ev = max(worst_ev, d)
                if d > 1e-8:
                    bad.append((k, f"event {k1} A {e1!r} C {e2!r}"))
        # (ii), (iii) the end
        bar = ce.get("bar") or 0.0
        if cc_ == "End":
            if A["end"] != "eta_max":
                bad.append((k, f"C End, A {A['end']}"))
        elif cc_ == "a3->0":
            n_kappa += 1
            tol = 1e-6 + 3 * bar
            near = [e for e in A["kappa"] if abs(e - etaF) <= tol]
            if A["end"] in ("blowup", "kappa_end") and A["end_kind"] == "a3->0":
                near.append(A["eta_end"] + (1e-6 if MUT == "real-end" else 0))
                near = [e for e in near if abs(e - etaF) <= tol]
            if not near:
                bad.append((k, f"C a3->0 at {etaF!r}, A kappa events {A['kappa']}, A end {A['end']} {A['end_kind']} {A['eta_end']!r}"))
        else:
            want = {"fold": ("fold", None), "F->0": ("blowup", "F->0"), "other": ("blowup", "other")}[cc_]
            if (A["end"], A["end_kind"]) != want:
                bad.append((k, f"C {cc_} at {etaF!r}, A {A['end']} {A['end_kind']} {A['eta_end']!r}"))
            else:
                ea_ = A["eta_end"] + (1e-6 if MUT == "real-end" else 0)
                d = abs(ea_ - etaF)
                n_end += 1
                n_end_tight += d <= 1e-8 and bar <= 3e-9
                worst_end = max(worst_end, d)
                if d > 1e-8 + 3 * bar:
                    bad.append((k, f"end {cc_}: A {ea_!r} C {etaF!r} bar {bar:.1e}"))
        for i in range(3):
            wst[i] = max(wst[i], C["state_worst"][i])
        if C["state_worst"][0] > 1e-7 or C["state_worst"][1] > 1e-7 or C["state_worst"][2] > 1e-6:
            bad.append((k, f"states {C['state_worst']}"))
    for b in bad[:15]:
        print("    bad:", b)
    check("members_C", not bad, f"route C against route A on {len(recs)} member-sides: events within 1e-8 (worst {worst_ev:.1e}); {n_end} fold/F->0/other ends within 1e-8 + 3 bar "
          f"(worst {worst_end:.1e}, {n_end_tight} with bar <= 3e-9 and 1e-8); {n_kappa} a3->0 ends (continuation beyond not compared); states at 20 points up to 0.9 eta_F within "
          f"({wst[0]:.1e}, {wst[1]:.1e}, {wst[2]:.1e}); {len(bad)} failures: {not bad}")


def c_S_scan(recs):
    bad, nz, npl, nza, npa, minabs = [], 0, 0, 0, 0, 1.0
    for k, r in recs.items():
        S = r["S"]
        pole_ok = S["pole_ok"]
        if S["flat"]:
            bad.append((k, f"S flat: run {S['run']}"))
        if not pole_ok:
            bad.append((k, f"poles {S['poles']} not at events {[t[1] for t in r['C']['events']]} or {S['eta_F']}"))
        nz += S["nzero"]
        npl += S["npole"]
        nza += S["nzero_a"]
        npa += S["npole_a"]
        minabs = min(minabs, S["minabs"])
    for b in bad[:12]:
        print("    bad:", b)
    check("S_scan", not bad, f"S on the crate's states of {len(recs)} member-sides on (0, eta_F): no flat run (|S|/scale <= 1e-9 at 3 consecutive points) on any; zeros {nz} (before eta_a: {nza}), poles {npl} "
          f"(before eta_a: {npa}), every pole at an F'=0 or S11=0 event or at eta_F; smallest |S|/scale away from a sign change {minabs:.2e}; {len(bad)} failures: {not bad}")


def c_near0(recs=None):
    eq = conical_eq()
    worst, bad = 0.0, []
    members = MEMBERS if recs is None or MUT not in REAL_MUTS else sorted({(r["f"], r["g"]) for r in recs.values()})
    for f, g in members:
        e = 1e-5 / (1 + abs(g))
        st = crate_walk(0.0, start_state_mp(f, g), e, f)["st"]
        S = S_at(eq, e, *st)[0]
        fm, gm = mp.mpf(f), mp.mpf(g)
        t2 = -4 * gm**2 * (3 * fm**2 + 5) / fm
        S2 = -8 * gm * (fm**2 - 1) / e + (-t2 if MUT == "near0-term" else t2)
        d = abs(S - S2) / abs(S)
        worst = max(worst, float(d))
        if d > 1e-6:
            bad.append((f, g, float(d)))
    for b in bad[:10]:
        print("    bad:", b)
    check("near0", not bad, f"S at eta = 1e-5/(1 + |g|) on the plus side of {len(members)} members against #349's two-term series -8 g (f^2 - 1)/eta - 4 g^2 (3 f^2 + 5)/f: worst "
          f"relative difference {worst:.2e} (<= 1e-6): {not bad}")


def explicit_cubic(f0, f1, f2, f3, x0):
    """u(x, rho) = cubic Taylor polynomial of F about eta = x0 evaluated at x/rho, with exact derivatives, as a callable for coord_O."""
    X, Rr = cc.x, cc.rho
    d = X / Rr - x0
    u = f0 + f1 * d + f2 * d**2 / 2 + f3 * d**3 / 6
    ders = [u, sp.diff(u, X), sp.diff(u, Rr), sp.diff(u, X, 2), sp.diff(u, X, Rr), sp.diff(u, Rr, 2)]
    return sp.lambdify((X, Rr), ders, "mpmath")


def c_coord_s(recs=None):
    eq = conical_eq()
    worst, bad, rows = 0.0, [], []
    for f, g in COORD_MEMBERS:
        ch = Chain(f, g, 1)
        ev = [abs(t[1]) for t in ch.events()]
        top = min(min(ev + [abs(eta_F_C(ch.end))]), 50.0)
        for t in (0.1, 0.4, 0.8):
            x = t * top
            st = ch.state_at(x)
            S, sc, h, sg = S_at(eq, x, *st)
            f3 = eq.n3_mp(mp.mpf(x), *st)
            fu = explicit_cubic(st[0], st[1], st[2], f3, mp.mpf(x))
            bad_u = MUT == "coord-u"
            Sc = cc.coord_O(fu, mp.mpf(x), mp.mpf(1), 1, bad_u) + cc.coord_O(fu, mp.mpf(x), mp.mpf(1), -1, bad_u)
            d = abs(Sc - S) / sc
            worst = max(worst, float(d))
            rows.append(f"({f}, {g}) eta = {x:.4g}: S = {mp.nstr(S, 10)}, coord {mp.nstr(Sc, 10)}, difference/scale {mp.nstr(d, 2)}")
            if d > 1e-8:
                bad.append(rows[-1])
    for r_ in rows[:6]:
        print("   ", r_)
    check("coord_s", not bad, f"S from numerical derivatives of u(x, rho) (40 digits, no E, no B) against S from E at 36 points of 12 members: worst difference {worst:.2e} of the scale (<= 1e-8): {not bad}")


def summary(recs):
    """Tables of the runs (not checks)."""
    print("\n== Summary of the member-sides ==")
    rows = {}
    for r in recs.values():
        ce = r["C"]["end"]
        cl = end_class_C(ce)
        evs = [t for t in r["C"]["events"]]
        etaF = abs(eta_F_C(ce))
        first = min([abs(t[1]) for t in evs] + [etaF])
        kind1 = "end" if first == etaF else min(evs, key=lambda t: abs(t[1]))[0]
        key = (r["sgn"], cl, kind1)
        rows.setdefault(key, []).append((first, etaF))
    print("side  end of the member (C)  first degeneration  count  eta_a range  eta_F range")
    for key in sorted(rows):
        v = rows[key]
        print(f"{key[0]:+d}   {key[1]:8s} {key[2]:8s}  {len(v):4d}  [{min(x[0] for x in v):.3g}, {max(x[0] for x in v):.3g}]  [{min(x[1] for x in v):.3g}, {max(x[1] for x in v):.3g}]")
    print("\n== Per member-side: f, g, side, the crate's end (kind, eta, bar), route A's end (kind, eta), |A - C|, zeros of S, smallest |S|/scale ==")
    for r in sorted(recs.values(), key=lambda r: (r["sgn"] < 0, r["f"], r["g"])):
        ce, A = r["C"]["end"], r["A"]
        ef = eta_F_C(ce)
        da = abs(A["eta_end"] - ef) if A["eta_end"] == A["eta_end"] else float("nan")
        zs = ", ".join(f"{z:.6g}" for z in r["S"]["zeros"][:3])
        print(f"f={r['f']:<6g} g={r['g']:<7g} side {r['sgn']:+d}  C {end_class_C(ce):6s} {ef:<14.10g} bar {ce.get('bar') or 0:.1e}  A {(A['end'] + (':' + A['end_kind'] if A['end_kind'] else '')):17s} "
              f"{A['eta_end']:<14.10g} diff {da:.1e}  zeros {r['S']['nzero']} [{zs}]  min|S|/scale {r['S']['minabs']:.2e}")
    n_beyond = sum(1 for r in recs.values() if r["S"]["eta_a"] < r["S"]["eta_F"] * (1 - 1e-9))
    print(f"member-sides on which eta_a < eta_F (F' = 0 or S11 = 0 before the member ends): {n_beyond} of {len(recs)}")
    print(f"zeros of S before eta_a: {sum(r['S']['nzero_a'] for r in recs.values())}, on (0, eta_F): {sum(r['S']['nzero'] for r in recs.values())}; "
          f"poles before eta_a: {sum(r['S']['npole_a'] for r in recs.values())}, on (0, eta_F): {sum(r['S']['npole'] for r in recs.values())}")


MEMBER_CHECKS = [("members_A", c_members_A), ("members_C", c_members_C), ("S_scan", c_S_scan)]
CHECKS = [("geom", c_geom), ("f1_locus", c_f1_locus), ("planted_f1", c_planted_f1), ("planted_sig", c_planted_sig), ("planted_fold", c_planted_fold),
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
    recs = None
    if "records" in OPTS:
        recs = load_records(OPTS["records"].split(","))
    elif MUT in REAL_MUTS and any(t in ("members_A", "members_C", "S_scan") for t in MUTATIONS[MUT][0]):
        t1 = time.time()
        recs = {}
        for f, g, sg in CTL_SIDES:
            recs[side_key(f, g, sg)] = process_side(f, g, sg, MUT)
        print(f"  (control subset of {len(recs)} member-sides: {time.time() - t1:.0f} s)", flush=True)
    if recs is not None:
        for name, fn in MEMBER_CHECKS:
            if wanted(name):
                t1 = time.time()
                fn(recs)
                print(f"  ({time.time() - t1:.0f} s)", flush=True)
        if MUT is None:
            summary(recs)
    if recs is not None or "members" in OPTS or MUT in REAL_MUTS:
        for name, fn in (("near0", c_near0), ("coord_s", c_coord_s)):
            if wanted(name) and (MUT is None or MUT in MUTATIONS and name in MUTATIONS[MUT][0] or MUT not in REAL_MUTS):
                t1 = time.time()
                fn(recs)
                print(f"  ({time.time() - t1:.0f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    if "run-sides" in OPTS:
        run_sides(OPTS["run-sides"], OPTS["out"], MUT)
        sys.exit(0)
    failed = [] if "skip-baseline" in OPTS else main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        names = OPTS["controls"].split(",") if "controls" in OPTS else list(MUTATIONS)
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        for name in names:
            want, what = MUTATIONS[name]
            args = [sys.executable, __file__, f"--mutate={name}"]
            p = subprocess.run(args, capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            extra = [f for f in fails if f not in want and f not in failed]
            controls_ok &= fired and not extra
            print(f"[{'FIRED' if fired and not extra else 'SILENT' if not fired else 'EXTRA'}] --mutate={name} ({what}): exit "
                  f"{p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        print(f"controls: {'all fired on target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
