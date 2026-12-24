#!/usr/bin/env python3
"""The asymmetric static Ellis member as characteristic data in #39's double-null code, evolved and tuned; its e-fold on the throat locus (#254).
Uses dn.py, checks.py, threshold.py, throat_locus.py (#225) and ellis_efold.py (#151) unchanged (imported, never modified).

    python3 static_member.py <command> ...    (commands: see main(); criteria are CRIT and MUTATIONS below, as declared in the opening section of
                                               static_member.md and in negative-mass-raw I254-negative-mass-sprite2/README.md)

Conventions (8 pi G = 1, ghost field phi, metric -2 e^{-f} dx+ dx- + r^2 dOmega_n^2, t = (x+ + x-)/sqrt2, lt = (x+ - x-)/sqrt2, D = n + 2):
    static member  ds^2 = -N^2 dt^2 + dl^2 + r^2 dOmega_n^2, N' = K/r^n, r r'' = -(n-1)(r'^2 - 1) - r r' N'/N, phi' = q/(N r^n), q^2 = n(n-1) r_th^{2(n-1)} N_th^2.
    dn's gauge     e^{-f} = N_dn^2 with N_dn = nth N_rel (N_rel = 1 at the throat), dlt = dl/N_dn, the throat at lt = 0 at the corner of the rays, f = -2 ln nth there.
                   r, f, phi depend on lt = (x+ - x-)/sqrt2 only; on the ray x- = 0 (the '+' ray, s = x+) lt = s/sqrt2, on x+ = 0 (the '-' ray, s = x-) lt = -s/sqrt2.
    proper time    on the locus (the minimum of r on each slice t = const) d tau = e^{-f/2} sqrt(1 - v^2) dt (throat_locus.locus_series); for the member tau = nth t.
    e-fold         1/lambda in tau against T(gamma_1) r_th (T = tau_throat / r_throat, ellis_efold.py), r_th the member's throat radius.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import checks           # noqa: E402
import dn              # noqa: E402
import threshold       # noqa: E402
import throat_locus as tl   # noqa: E402

SQ2 = math.sqrt(2.0)
W_EXACT = checks.W_EXACT
SMUT = None            # this file's mutation (dn.MUT and tl.LMUT hold the others)


def smut(name):
    return SMUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria and cases (the opening section of static_member.md, in code)
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    pulse=dict(xc=3.0, w=0.5),                    # a Gaussian ghost pulse (kind 'phi') on the '+' ray, #40's family O
    H={2: (0.02, 0.01, 0.005), 3: (0.01 / SQ2, 0.005 / SQ2, 0.0025 / SQ2)},    # h, coarse to fine; #225's h at D = 4 and 5
    cases={                                       # name: (n, kind, g or s_th, r_th (None: b = 1), nth); kind "g": GGS09a's gamma_1 (D = 4), "s": s_th = r_th N'/N at the throat
        "D4g05": (2, "g", 0.5, None, 1.0),        # D = 4, gamma_1 = 0.5: r_th = 0.886697 (ggs_closed, b = 1)
        "D4g048": (2, "g", 0.048, 1.0028, 1.0),   # D = 4, #225's stall member: gamma_1 = 0.048, r_th = 1.0028
        "D5a": (3, "s", 0.15, 1.1, 1.0),          # D = 5, s_th = 0.15, r_th = 1.1
        "PS4": (2, "g", 0.0, None, 1.0),          # planted symmetric: 1/lambda = 1/W (r_th = 1), #195's W
        "PS5": (3, "s", 0.0, 1.1, 1.0),           # planted symmetric at D = 5: 1/lambda = r_th/W
        "PG4": (2, "g", 0.5, None, 1.3),          # planted gauge: D4g05 with the lapse at the throat nth = 1.3 (tau = 1.3 t)
        "PV4": (2, "g", 0.5, None, 1.0),          # D4g05 with the data from the solver route (the D = 5 builder planted at D = 4)
    },
    route={"PV4": "solver"},
    jobs={"D4g05": (0.02, 0.01, 0.005), "D4g048": (0.02, 0.01, 0.005), "D5a": (0.01 / SQ2, 0.005 / SQ2, 0.0025 / SQ2),
          "PS4": (0.01, 0.005), "PS5": (0.005 / SQ2, 0.0025 / SQ2), "PG4": (0.02, 0.01), "PV4": (0.02, 0.01)},
    # builder control (BC): D = 4, the solver route against the closed form, on the rays at nodes (a = r, f, phi) and on r_lambda, f_lambda
    bar_builder=1e-9,
    # planted member constraint (the data satisfy r_ss + f_s r_s + (r/n) sum eps phi_s^2 = 0 up to the RK4 error) is not a bar of its own; the closed form's Einstein residual:
    bar_einstein=1e-10,
    # static at second order (ST): departure from the member at fixed t, sup over the nodes of the slice, three h, observed order band
    order_band=(1.75, 2.25),
    st_floor=1e-12,                               # departures below this are roundoff, not tested
    st_t_D4=[m / SQ2 for m in range(3, 10)],      # t = m/sqrt2: s = 50 m at h = 0.02 (an integer at every h of the list)
    st_t_D5=[2.0, 3.0, 4.0, 5.0, 6.0],            # t = 0.005 s: s = 200 t at h = 0.01/sqrt2
    st_max_dep=1e-2,                              # the slices used at the coarsest h have departure <= this (before the mode dominates)
    # tuning
    bracket=0.01,                                 # first bracket (-b, +b) of A, then widened by 4 if it does not straddle
    bisect_tol=1e-10,
    tcap=36.0, tcap_min=14.0, tcap_pad=6.0,       # the triangle covers t <= min(tcap, max(tcap_min, longest event time so far + tcap_pad)); a run without an event is repeated with tcap
    # the reader (E): the pair (lo, hi) of the bisection, d(r_min) on the slices both have, ln|d| against tau over a window fixed in tau and in |d|
    tau_win=(8.0, None),                          # tau >= 8 ...
    dr_win=(1e-9, 1e-3),                          # ... and 1e-9 <= |d r_min| <= 1e-3 (linear, after the pulse's ringdown, before the nonlinear regime)
    min_pts=100,
    pair_width=(1e-10, 1e-8),                     # the pairs used: bracket widths hi - lo in this range (a pair per bisection step)
    ls_window=(1e-9, 1e-5),                       # the lifetime series (secondary reader): |A - A*| in this range
    # acceptance
    bar_efold=0.01,                               # D = 4: |1/lambda / (T r_th) - 1| <= 1 %
    bar_h5=0.005,                                 # D = 5: 1/lambda at the two finest h agree within 0.5 %
    bar_mut=0.02,                                 # a time-unit mutation must move 1/lambda off T r_th by more than this (twice the acceptance bar)
    bar_dh=0.005,                                 # D = 4 resolution check, as D = 5
)


# --------------------------------------------------------------------------------------------------------------------
# the member: fields as functions of the signed conformal length lt, two routes
# --------------------------------------------------------------------------------------------------------------------
class SolverMember:
    """Any n. The static equations in dn's variables, integrated in lambda = |lt| on each side with the state (r, p = dr/dl, u = ln N_rel, phi):
        d/dlambda = nth e^u d/dl,  r_l = p,  p_l = [-(n-1)(p^2 - 1) - r p N'/N]/r,  u_l = N'/N = sigma K e^{-u}/r^n,  phi_l = q e^{-u}/r^n.
    sigma = +1 on the '+' side (K = s_th r_th^{n-1}, N increasing for s_th > 0), -1 on the '-' side. fields(lt) returns (r, r_lt, f, f_lt, phi, phi_lt), derivatives
    with respect to the signed lt."""

    def __init__(self, n, rth, sth, nth=1.0, lmax=40.0):
        from scipy.integrate import solve_ivp
        self.n, self.rth, self.sth, self.nth = n, rth, sth, nth
        self.K = (-1.0 if smut("asym_sign") else 1.0) * sth * rth ** (n - 1)
        self.q = math.sqrt(n * (n - 1.0)) * rth ** (n - 1) * (1.1 if smut("charge") else 1.0)
        self.sol = {}
        for sg in (1, -1):
            Ks = sg * self.K

            def rhs(lam, y, Ks=Ks):
                r, p, u, ph = y
                e = self.nth * math.exp(u)
                return [e * p, e * (-(n - 1.0) * (p * p - 1.0) - r * p * Ks * math.exp(-u) / r ** n) / r, self.nth * Ks / r ** n, self.nth * self.q / r ** n]
            self.sol[sg] = solve_ivp(rhs, [0.0, float(lmax)], [rth, 0.0, 0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True).sol

    def fields(self, lt):
        lt = np.asarray(lt, float)
        n = self.n
        out = np.zeros((6,) + lt.shape)
        for sg in (1, -1):
            m = (lt >= 0) if sg == 1 else (lt < 0)
            if not m.any():
                continue
            lam = np.abs(lt[m])
            r, p, u, ph = self.sol[sg](lam)
            Ks = sg * self.K
            e = self.nth * np.exp(u)
            rl = e * p                                              # dr/dlambda
            fl = -2.0 * self.nth * Ks / r ** n                      # df/dlambda, f = -2 (ln nth + u)
            phl = self.nth * self.q / r ** n                        # dphi/dlambda
            out[0][m], out[2][m] = r, -2.0 * (math.log(self.nth) + u)
            out[1][m], out[3][m] = sg * rl, sg * fl                 # d/dlt = sg d/dlambda
            out[4][m] = sg * ph                                     # phi(lt < 0) = -phi(lambda)
            out[5][m] = phl                                         # dphi/dlt = phi_lambda on both sides (the ghost's phi' > 0)
        return out


class ClosedMember:
    """D = 4, GGS09a's family in b = 1, gamma_0 = 0: ds^2 = -e^{2 g atan x} dt^2 + e^{-2 g atan x}[dx^2 + (1 + x^2) dOmega^2], throat at x = g.
    In dn's gauge N_dn = nth e^{g (atan x - atan g)}, dlt = dl/N_dn gives dx/dlt = nth e^{2 g atan x - g atan g}, x(0) = g; r = e^{-g atan x} sqrt(1 + x^2),
    f = -2 ln nth - 2 g (atan x - atan g), phi = q e^{g atan g} (atan x - atan g), q = sqrt(2) r_th (n = 2: q^2 = n (n-1) r_th^2)."""

    def __init__(self, g, nth=1.0, lmax=40.0, b=1.0):
        from scipy.integrate import solve_ivp
        self.n, self.g, self.nth, self.b = 2, g, nth, b            # b: the scale (r, lt -> b r, b lt; a symmetry of the equations)
        self.rth0 = math.sqrt(1 + g * g) * math.exp(-g * math.atan(g))
        self.rth = b * self.rth0
        self.sth = g / math.sqrt(1 + g * g)
        self.q = math.sqrt(2.0) * self.rth0
        lmax = lmax / b
        self.sol = {}
        for sg in (1, -1):
            def rhs(lam, y, sg=sg):
                return [sg * self.nth * math.exp(2 * g * math.atan(y[0]) - g * math.atan(g))]
            self.sol[sg] = solve_ivp(rhs, [0.0, float(lmax)], [g], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True).sol

    def fields(self, lt):
        b = self.b
        out = self._fields(np.asarray(lt, float) / b)
        out[0] *= b
        out[3] /= b
        out[5] /= b
        return out

    def _fields(self, lt):
        g = self.g
        out = np.zeros((6,) + lt.shape)
        for sg in (1, -1):
            m = (lt >= 0) if sg == 1 else (lt < 0)
            if not m.any():
                continue
            x = self.sol[sg](np.abs(lt[m]))[0]
            a = np.arctan(x)
            xlt = self.nth * np.exp(2 * g * a - g * math.atan(g))      # dx/dlt > 0 on both sides
            q2 = 1.0 + x * x
            out[0][m] = np.exp(-g * a) * np.sqrt(q2)
            out[1][m] = np.exp(-g * a) * (x - g) / np.sqrt(q2) * xlt
            out[2][m] = -2.0 * math.log(self.nth) - 2.0 * g * (a - math.atan(g))
            out[3][m] = -2.0 * g / q2 * xlt
            out[4][m] = self.q * math.exp(g * math.atan(g)) * (a - math.atan(g))
            out[5][m] = self.q * math.exp(g * math.atan(g)) / q2 * xlt
        return out


def make_member(case, route=None):
    """case: (n, kind, g, ...) of CRIT['cases'] -> member object. kind 'g': D = 4 from gamma_1 (closed form unless route == 'solver', which uses ggs_closed's r_th, s_th);
    kind 's': the solver at (s_th, r_th)."""
    n, kind, g, rth, nth = case
    if kind == "g":
        r0, s0, _, _ = tl.ggs_closed(g)
        b = 1.0 if rth is None else rth / r0
        if route == "solver":
            return SolverMember(n, b * r0, s0, nth)
        return ClosedMember(g, nth, b=b)
    return SolverMember(n, rth, g, nth)


# --------------------------------------------------------------------------------------------------------------------
# characteristic data: rays of the member plus a one-sided ghost pulse on the '+' ray
# --------------------------------------------------------------------------------------------------------------------
def member_rays(member, N, h, A=0.0, pulse=None):
    """dn.Data of the member on the two rays through the corner (the throat at lt = 0), eps = (-1,). A != 0 adds the ghost pulse dn._pulse(s, A, xc, w) on the '+' ray;
    the radius on that ray then solves r_ss + f_s r_s - (r/n) phi_s^2 = 0 (the constraint, ghost eps = -1) by RK4 with the member's f_s and phi_s plus the pulse's, and
    is added to the member's exact r as the difference RK4(A) - RK4(0), so that A = 0 is the exact member and the data are continuous in A."""
    n = member.n
    pulse = CRIT["pulse"] if pulse is None else pulse
    s = np.arange(N + 1) * h
    rays = []
    for sg, ray in ((1, "+"), (-1, "-")):
        F = member.fields(sg * (s + (0.5 * h if (smut("data_shift") and ray == "+") else 0.0)) / SQ2)
        U = np.zeros((3, N + 1))
        U[0], U[1], U[2] = F[0], F[2], F[4]
        if ray == "+" and A != 0.0:
            def src(sv, with_pulse):
                lt = sv / SQ2
                Fm = member.fields(lt)
                phs = Fm[5] / SQ2
                if with_pulse:
                    phs = phs + dn._pulse(sv, A, pulse["xc"], pulse["w"])[1]
                return Fm[3] / SQ2, (-1.0 if smut("cons_sign") else 1.0) * phs * phs / n
            def integrate(with_pulse):
                fs0, S0 = src(s[:-1], with_pulse)
                fsh, Sh = src(s[:-1] + 0.5 * h, with_pulse)
                fs1, S1 = src(s[1:], with_pulse)
                r = np.empty(N + 1)
                v = np.empty(N + 1)
                r[0], v[0] = member.rth, 0.0
                for i in range(N):
                    y0, y1 = r[i], v[i]

                    def d(a, b, fs, S):
                        return b, -fs * b + S * a
                    k1 = d(y0, y1, fs0[i], S0[i])
                    k2 = d(y0 + 0.5 * h * k1[0], y1 + 0.5 * h * k1[1], fsh[i], Sh[i])
                    k3 = d(y0 + 0.5 * h * k2[0], y1 + 0.5 * h * k2[1], fsh[i], Sh[i])
                    k4 = d(y0 + h * k3[0], y1 + h * k3[1], fs1[i], S1[i])
                    r[i + 1] = y0 + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
                    v[i + 1] = y1 + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
                return r
            U[0] = F[0] + (integrate(True) - integrate(False))
            U[2] = F[4] + dn._pulse(s, A, pulse["xc"], pulse["w"])[0]
        rays.append(U)
    return dn.Data(n, [-1.0], N, h, rays[0], rays[1], name="member")


# --------------------------------------------------------------------------------------------------------------------
# evolution on the locus, tuning, and the reader
# --------------------------------------------------------------------------------------------------------------------
def run_member(case, h, A, tcap=None, route=None, A_pulse=None, member=None, stop=True, prof_s=()):
    """One evolution of the member (+ a pulse of amplitude A on the '+' ray) with #225's sweep (dn.row_step unchanged) on the triangle t <= tcap.
    Returns (L, record): the locus series with tau, and #225's record (fate on the locus, level crossings)."""
    n = case[0]
    tcap = CRIT["tcap"] if tcap is None else tcap
    m = member or make_member(case, route)
    smax = int(tcap * SQ2 / h)
    d = member_rays(m, smax, h, A=A)
    L = tl.sweep(d, smax=smax, stop=stop, col_levels=tl.LEVELS["col"], exp_levels=tl.LEVELS["exp"], prof_s=prof_s, need_loc=True)
    tl.locus_series(L)
    return L, tl.record(L), m


def tune(case, h, outdir=None, log=None, tol=None, b0=None, route=None):
    """Bisection of A for the longest-lived evolution: fate on the locus (-1 collapse at r_min = 0.5, +1 expansion at r_min = 2) with threshold.bisect (read-only), from
    (-b, +b), widened by 4 until it straddles. Every run's locus series is kept in `runs` (and written to outdir if given). Returns (lo, hi, history, runs)."""
    tol = CRIT["bisect_tol"] if tol is None else tol
    b = CRIT["bracket"] if b0 is None else b0
    m = make_member(case, route)
    runs = {}
    hist = []
    seen = [0.0]

    def run(A):
        t0 = time.time()
        tc = min(CRIT["tcap"], max(CRIT["tcap_min"], seen[0] + CRIT["tcap_pad"]))
        L, rec, _ = run_member(case, h, A, tcap=tc, member=m)
        if rec["fate_loc"] == 0 and tc < CRIT["tcap"]:
            L, rec, _ = run_member(case, h, A, member=m)
        ev = rec["loc"].get("c:0.5" if rec["fate_loc"] == -1 else "e:2.0")
        seen[0] = max(seen[0], ev[0] if ev else CRIT["tcap"])
        rec = dict(A=A, fate=rec["fate_loc"], T=rec["loc"].get("c:0.5", rec["loc"].get("e:2.0", [None, None]))[1], secs=round(time.time() - t0, 2))
        runs[A] = L
        hist.append(rec)
        if log:
            log(rec)
        if outdir:
            np.savez_compressed(os.path.join(outdir, f"run_{len(hist):03d}.npz"), A=A, fate=rec["fate"], t=L["t"], r=L["r"], l=L["l"], f=L["f"], tau=L["tau"], s=L["s"], v=L["v"])
        return rec
    while True:
        try:
            lo, hi, stopped = threshold.bisect(run, -b, b, tol)
            break
        except RuntimeError as e:
            if log:
                log(dict(widen=b, why=str(e)))
            b *= 4.0
            if b > 1.0:
                raise
    return lo, hi, hist, runs


def read_window(tau, dr, win=None, drw=None):
    """The mask of the reader's window: tau >= tau_a and dr_lo <= |dr| <= dr_hi (CRIT), on the slices both runs of the pair have."""
    win = CRIT["tau_win"] if win is None else win
    drw = CRIT["dr_win"] if drw is None else drw
    a = np.abs(dr)
    m = (tau >= win[0]) & (a >= drw[0]) & (a <= drw[1])
    # the window ends at the first slice above the upper bound (the pair leaves the linear regime for good)
    over = np.where((tau >= win[0]) & (a > drw[1]))[0]
    if over.size:
        m &= np.arange(len(tau)) < over[0]
    return m


def pair_series(La, Lb):
    """tau, d = r_min(b) - r_min(a) on the slices both runs have (same slice index s, so the same t); tau from a."""
    common = np.intersect1d(La["s"], Lb["s"])
    ia, ib = np.searchsorted(La["s"], common), np.searchsorted(Lb["s"], common)
    tau = La["tau"][ia]
    if smut("tau_t"):
        tau = La["t"][ia]
    if smut("tau_sqrt2"):
        tau = tau * SQ2
    return common, tau, Lb["r"][ib] - La["r"][ia]


def efold_of_pair(La, Lb, win=None, drw=None):
    """1/lambda from the pair: the OLS slope of ln|d| against tau over the reader's window. Returns (1/lambda, lambda, SE of lambda, n points, tau window)."""
    s, tau, dr = pair_series(La, Lb)
    m = read_window(tau, dr, win, drw)
    if m.sum() < CRIT["min_pts"]:
        return float("nan"), float("nan"), float("nan"), int(m.sum()), (float("nan"), float("nan"))
    x, y = tau[m], np.log(np.abs(dr[m]))
    A = np.vstack([x, np.ones_like(x)]).T
    coef, res, _, _ = np.linalg.lstsq(A, y, rcond=None)
    rms = math.sqrt(res[0] / (len(x) - 2)) if len(res) else 0.0
    se = rms / math.sqrt(np.sum((x - x.mean()) ** 2))
    return 1.0 / coef[0], float(coef[0]), float(se), int(m.sum()), (float(x[0]), float(x[-1]))


MUTATIONS = {   # name: {mode: checks that must fire (and nothing else)}; computed in the development runs (negative-mass-raw I254-negative-mass-sprite2/dev/), before the runs of record
    "asym_sign": {"checks": ["BC", "SG"]},                                         # K -> -K in the solver route
    "charge": {"checks": ["EC", "BC", "CN_D5a", "ST_D5a"]},                        # the ghost's charge x 1.1 (solver route and the symbolic closed form)
    "data_shift": {"checks": ["CN_D4g05", "CN_D5a", "ST_D4g05", "ST_D4g048", "ST_D5a"]},     # the '+' ray sampled half a step off: an O(h) data error
    "cons_sign": {"checks": ["CN_D4g05", "CN_D5a"]},                               # the pulse's constraint with the normal-field sign
    "tau_t": {"checks": ["PR"], "analyze": ["PG"]},                                # coordinate t instead of tau (silent on nth = 1 data)
    "tau_sqrt2": {"checks": ["PR"], "analyze": ["A4_D4g05", "A4_D4g048", "PG", "PM_PS4", "PM_PS5"]},
    "rth_double": {"analyze": ["A4_D4g05", "A4_D4g048", "PG", "PM_PS4", "PM_PS5"]},      # 2 r_th in the comparison (the planted symmetric members use it too)
    "T_sym": {"analyze": ["A4_D4g05", "PG"]},                                      # T(0) in place of T(gamma_1): at gamma_1 = 0.048 T differs by 0.15 %, below the 1 % bar, so A4_D4g048 stays silent
}


def T_member(case):
    """(T(gamma_1), r_th, label) of a case. D = 4: T = ellis_efold.T_of at gamma_1 (method A, tl.efold_ggs); at gamma_1 = 0: 1/W (#195). D = 5: only the symmetric 1/W is known (T = 1/W_EXACT[3] at s_th = 0, else None)."""
    n, kind, g, rth, nth = case
    if kind == "g":
        r0 = tl.ggs_closed(g)[0]
        r_th = r0 if rth is None else rth
        T = 1.0 / W_EXACT[2] if g == 0.0 else tl.efold_ggs(g)
        if smut("T_sym"):
            T = 1.0 / W_EXACT[2]
        return T, r_th
    return (1.0 / W_EXACT[n] if g == 0.0 else None), rth


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
RESULTS = []


def check(cid, text, ok, detail=""):
    ok = bool(ok)
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'} {cid}: {text}" + (f"  [{detail}]" if detail else ""), flush=True)
    return ok


def fmt(xs, f="{:.2e}"):
    return ", ".join(f.format(x) for x in xs)


def order_of(errs):
    return [math.log2(errs[i] / errs[i + 1]) if errs[i + 1] > 0 and errs[i] > 0 else float("nan") for i in range(len(errs) - 1)]


def chk_EC():
    """The closed form (GGS09a, D = 4) in dn's variables satisfies the static equations with symbolic gamma_1: theta-theta, ll, scalar and tt, n = 2, phi = Q atan x, Q^2 = 2 (1 + g^2)."""
    import sympy as sp
    x = sp.symbols("x", real=True)
    g = sp.symbols("g", positive=True)
    a = sp.atan(x)
    N = sp.exp(g * a)
    r = sp.exp(-g * a) * sp.sqrt(1 + x ** 2)
    def Dl(F):
        return sp.exp(g * a) * sp.diff(F, x)
    Q = sp.sqrt(2 * (1 + g ** 2)) * (sp.Rational(11, 10) if smut("charge") else 1)
    phl = Dl(Q * a)
    rl = Dl(r)
    rll = Dl(rl)
    Nl = Dl(N)
    Nll = Dl(Nl)
    eqs = [r * rll + (rl ** 2 - 1) + r * rl * Nl / N, Nll / N + 2 * rll / r - phl ** 2, Dl(N * r ** 2 * phl), Dl(r ** 2 * Nl)]
    res = [sp.simplify(e) for e in eqs]
    check("EC", "closed form: theta-theta, ll, scalar and tt equations vanish identically (sympy, symbolic gamma_1, checked symbolically)", all(e == 0 for e in res), str(res))
    # the derivatives the code returns against centred differences of its values (r, f, phi), both members
    worst = 0.0
    for mem in (ClosedMember(0.5), ClosedMember(0.048, b=1.00396), ClosedMember(0.5, nth=1.3)):
        lt = np.linspace(-6, 6, 241)
        h = 1e-5
        Fp, Fm, F = mem.fields(lt + h), mem.fields(lt - h), mem.fields(lt)
        for k in (0, 2, 4):
            worst = max(worst, float(np.abs((Fp[k] - Fm[k]) / (2 * h) - F[k + 1]).max()))
    check("EC2", "ClosedMember: returned derivatives r_lt, f_lt, phi_lt equal centred differences of its r, f, phi (3 members, 241 nodes)", worst < 1e-7, f"max {worst:.2e}")


def chk_BC():
    worst = []
    for name in ("D4g05", "D4g048", "PG4", "PS4"):
        case = CRIT["cases"][name]
        a = make_member(case).fields(np.linspace(-30, 30, 2001))
        b = make_member(case, "solver").fields(np.linspace(-30, 30, 2001))
        worst.append(float(np.abs(a - b).max()))
    check("BC", "D = 4 solver route against the closed form (gamma_1 = 0.5, 0.048 at r_th 1.0028, nth = 1.3, 0): max |difference| of r, r_lt, f, f_lt, phi, phi_lt over lt in [-30, 30]",
          max(worst) <= CRIT["bar_builder"], f"{fmt(worst)} bar {CRIT['bar_builder']:.0e}")


def cn_resid(member, h, A, X=12.0):
    N = int(round(X / h))
    d = member_rays(member, N, h, A=A)
    out = []
    for r, f, ph in (d.Sp, d.Sm):
        rss = (r[2:] - 2 * r[1:-1] + r[:-2]) / h ** 2
        fs = (f[2:] - f[:-2]) / (2 * h)
        rs = (r[2:] - r[:-2]) / (2 * h)
        ps = (ph[2:] - ph[:-2]) / (2 * h)
        out.append(float(np.abs(rss + fs * rs - (r[1:-1] / member.n) * ps ** 2).max()))
    return max(out)


def chk_CN():
    for name in ("D4g05", "D5a"):
        case = CRIT["cases"][name]
        m = make_member(case)
        hs = CRIT["H"][case[0]]
        errs = [cn_resid(m, h, 0.3) for h in hs]
        o = order_of(errs)
        check(f"CN_{name}", "data (member + ghost pulse A = 0.3 on the '+' ray) satisfy the constraint r_ss + f_s r_s - (r/n) phi_s^2 = 0 with the centred differences of dn.constraints: residual falls by 4 per halving of h",
              all(CRIT["order_band"][0] <= x <= CRIT["order_band"][1] for x in o), f"residuals {fmt(errs)}, orders {fmt(o, '{:.2f}')}")


def static_departure(case, h, ts, route=None):
    """sup over the nodes of each slice t of max(|dr|, |df|, |dphi|) between the evolved A = 0 member and the exact member, for the slices t in ts (s = t sqrt2/h integers)."""
    m = make_member(case, route)
    ss = [int(round(t * SQ2 / h)) for t in ts]
    assert all(abs(s * h / SQ2 - t) < 1e-9 for s, t in zip(ss, ts)), (h, ts)
    smax = max(ss)
    d = member_rays(m, smax, h, A=0.0)
    L = tl.sweep(d, smax=smax, stop=False, need_loc=False, prof_s=tuple(ss))
    out = []
    for s in ss:
        pk = L["prof"][s]
        i = np.arange(s + 1)
        lt = (i - (s - i)) * h / SQ2
        F = m.fields(lt)
        ok = np.isfinite(pk["r"]) & ~pk["dead"]
        e = max(np.abs(pk["r"][ok] - F[0][ok]).max(), np.abs(pk["f"][ok] - F[2][ok]).max(), np.abs(pk["phi"][0][ok] - F[4][ok]).max())
        out.append(float(e))
    return out


def chk_ST():
    for name in ("D4g05", "D4g048", "D5a"):
        case = CRIT["cases"][name]
        n = case[0]
        ts = CRIT["st_t_D4"] if n == 2 else CRIT["st_t_D5"]
        hs = CRIT["H"][n]
        E = np.array([static_departure(case, h, ts) for h in hs])        # [h, t]
        used, orders = [], []
        for k, t in enumerate(ts):
            if E[0, k] <= CRIT["st_max_dep"] and E[-1, k] >= CRIT["st_floor"]:
                used.append(k)
                orders.append(order_of(E[:, k]))
        ok = bool(used) and all(CRIT["order_band"][0] <= x <= CRIT["order_band"][1] for o in orders for x in o)
        check(f"ST_{name}", f"static at second order: departure from the member at fixed t falls by 4 per halving of h = {', '.join(f'{h:.5g}' for h in hs)} (slices t = {', '.join(f'{ts[k]:.3f}' for k in used)})",
              ok, "E(h) at t = %s: %s; orders %s" % (f"{ts[used[0]]:.3f}" if used else "-", fmt(E[:, used[0]]) if used else "-", "; ".join(fmt(o, "{:.2f}") for o in orders)))


def chk_SG():
    """The sign of the asymmetry: for s_th > 0 the lapse N grows toward +lt on both sides of the throat (f_lt < 0 at lt = 0+ and 0-) in the solver at D = 5 and in the closed form at D = 4."""
    out = []
    for case in (CRIT["cases"]["D5a"], CRIT["cases"]["D4g05"]):
        F = make_member(case).fields(np.array([1e-3, -1e-3]))
        out.append(float(F[3][0]) < 0 and float(F[3][1]) < 0)
    check("SG", "sign of the asymmetry: s_th > 0 gives f_lt < 0 on both sides of the throat (D = 5 solver, D = 4 closed form)", all(out))


def chk_PR():
    """The reader on a planted pair: d r_min = w [exp(tau/tau_e) + 5 exp(-tau) cos 3 tau] saturating above 0.2, lapse e^{-f/2} = 0.86 (tau = 0.86 t), known tau_e = 0.7."""
    tau_e = 0.7
    t = np.arange(0, 3000) * 0.01
    tau = 0.86 * t
    w = 1e-9
    dr = w * (np.exp(tau / tau_e) + 5 * np.exp(-tau) * np.cos(3 * tau))
    dr = 0.2 * np.tanh(dr / 0.2)
    La = dict(s=np.arange(len(t)), t=t, tau=tau, r=np.ones_like(t))
    Lb = dict(s=np.arange(len(t)), t=t, tau=tau, r=1.0 + dr)
    e, lam, se, npt, win = efold_of_pair(La, Lb)
    check("PR", "reader on a planted pair (known e-fold 0.7 in tau, transient and saturation, tau = 0.86 t): recovered within 1e-4", abs(e / tau_e - 1) <= 1e-4, f"{e:.6f}, window tau {win[0]:.2f}-{win[1]:.2f}, {npt} points")


def chk_TE():
    T5 = tl.efold_ggs(0.5)
    check("TE", "T(gamma_1 = 1/2) from ellis_efold.py (method A) = 0.75835715 (#151) within 1e-7", abs(T5 - 0.75835715) <= 1e-7, f"{T5:.8f}")
    check("TE0", "T(0) = 1/W (#195) = 0.846045 within 1e-6", abs(1.0 / W_EXACT[2] - 0.846045) <= 1e-6, f"{1.0 / W_EXACT[2]:.6f}")


def run_checks(quick=False):
    t0 = time.time()
    chk_EC()
    chk_BC()
    chk_CN()
    chk_ST()
    chk_SG()
    chk_PR()
    chk_TE()
    nbad = sum(1 for _, ok in RESULTS if not ok)
    print(f"{len(RESULTS)} checks, {len(RESULTS) - nbad} pass, {nbad} fail ({time.time() - t0:.0f} s)")
    return 1 if nbad else 0


# --------------------------------------------------------------------------------------------------------------------
# jobs (the runs of record) and the analysis of stored runs
# --------------------------------------------------------------------------------------------------------------------
def job_dir(root, name, h):
    return os.path.join(root, "runs", f"{name}_h{h:.6g}")


def job(name, h, root):
    case = CRIT["cases"][name]
    d = job_dir(root, name, h)
    os.makedirs(d, exist_ok=True)
    lf = open(os.path.join(d, "log.jsonl"), "a")

    def log(rec):
        lf.write(json.dumps(rec) + "\n")
        lf.flush()
        print(json.dumps(rec), flush=True)
    t0 = time.time()
    lo, hi, hist, runs = tune(case, h, outdir=d, log=log, route=CRIT["route"].get(name))
    json.dump(dict(name=name, h=h, case=list(case), lo=lo, hi=hi, hist=hist, secs=round(time.time() - t0, 1)), open(os.path.join(d, "tune.json"), "w"))
    print(f"{name} h = {h:.6g}: A* in [{lo:.12e}, {hi:.12e}], {len(hist)} runs, {time.time() - t0:.0f} s", flush=True)


def load_job(d):
    tj = json.load(open(os.path.join(d, "tune.json")))
    runs = []
    for f in sorted(x for x in os.listdir(d) if x.startswith("run_") and x.endswith(".npz")):
        z = np.load(os.path.join(d, f))
        runs.append(dict(A=float(z["A"]), fate=int(z["fate"]), t=z["t"], r=z["r"], l=z["l"], f=z["f"], tau=z["tau"], s=z["s"], v=z["v"]))
    tj["runs"] = runs
    return tj


def brackets(runs):
    """After each run: (lo, hi, run of lo, run of hi) with lo the largest collapse amplitude and hi the smallest expansion amplitude so far (when both exist)."""
    lo = hi = None
    out = []
    for R in runs:
        if R["fate"] == -1 and (lo is None or R["A"] > lo["A"]):
            lo = R
        elif R["fate"] == 1 and (hi is None or R["A"] < hi["A"]):
            hi = R
        if lo is not None and hi is not None and lo["A"] < hi["A"]:
            out.append((lo["A"], hi["A"], lo, hi))
    return out


def job_result(tj, case):
    """The reader on every pair of the job's bisection with width in CRIT['pair_width']: per pair 1/lambda; then the mean and spread over pairs."""
    lo_w, hi_w = CRIT["pair_width"]
    rows = []
    for lo, hi, Ra, Rb in brackets(tj["runs"]):
        w = hi - lo
        if not (lo_w * (1 - 1e-3) <= w <= hi_w * (1 + 1e-3)):
            continue
        e, lam, se, npt, win = efold_of_pair(Ra, Rb)
        s_, tau, dr = pair_series(Ra, Rb)
        m = read_window(tau, dr)
        ia = np.searchsorted(Ra["s"], s_[m])
        rows.append(dict(width=w, efold=e, lam=lam, se=se, n=npt, win=win, rth=float(np.median(Ra["r"][ia])) if m.any() else float("nan"),
                         lmax=float(np.max(np.abs(Ra["l"][ia]))) if m.any() else float("nan"), vmax=float(np.max(np.abs(Ra["v"][ia]))) if m.any() else float("nan"),
                         fmax=float(np.max(np.abs(Ra["f"][ia] - Ra["f"][ia][0]))) if m.any() else float("nan")))
    ok = [r for r in rows if np.isfinite(r["efold"])]
    out = dict(rows=rows, n=len(ok))
    if ok:
        ef = np.array([r["efold"] for r in ok])
        out.update(mean=float(ef.mean()), spread=float((ef.max() - ef.min()) / ef.mean()), rth_meas=float(np.mean([r["rth"] for r in ok])))
    # secondary: the lifetime series (#225's reader), from the same runs
    lo, hi = tj["lo"], tj["hi"]
    pstar = 0.5 * (lo + hi)
    pts = [dict(A=R["A"], side=R["fate"], fate=R["fate"], T=h_["T"]) for R, h_ in zip(tj["runs"], tj["hist"]) if h_.get("T") is not None]
    sl, se, rms, npt = threshold.fit_joint(pts, pstar, CRIT["ls_window"])
    out["ls"] = (sl, se, npt)
    out["astar"] = pstar
    return out


def analyze(root):
    """Acceptance and controls on the stored runs. Returns the exit code (1 if a check fails)."""
    jobs = {}
    for name, hs in CRIT["jobs"].items():
        for h in hs:
            d = job_dir(root, name, h)
            if os.path.exists(os.path.join(d, "tune.json")):
                jobs[(name, h)] = job_result(load_job(d), CRIT["cases"][name])
    print("per job: case, h, pairs used, mean 1/lambda (tau), spread over pairs, window, r_th measured on the locus, max |l|, max |v| in the window, lifetime-series slope (secondary)")
    for (name, h), R in jobs.items():
        w = R["rows"][0]["win"] if R["rows"] else (float("nan"),) * 2
        print(f"  {name:7s} h = {h:.6g}: A* = {R['astar']:+.6e}, {R['n']} pairs, 1/lambda = {R.get('mean', float('nan')):.6f}, spread {100 * R.get('spread', float('nan')):.3f} %, tau {w[0]:.2f}..{w[1]:.2f}, r_th(locus) {R.get('rth_meas', float('nan')):.6f}, "
              f"max|l| {max([r['lmax'] for r in R['rows']] or [float('nan')]):.1e}, max|v| {max([r['vmax'] for r in R['rows']] or [float('nan')]):.1e}, series slope {R['ls'][0]:.5f} +- {R['ls'][1]:.5f} ({R['ls'][2]} pts)")
    rth_mut = 2.0 if smut("rth_double") else 1.0
    table = []
    for name in ("D4g05", "D4g048", "PG4", "PS4"):
        case = CRIT["cases"][name]
        T, r_th = T_member(case)
        hs = [h for h in CRIT["jobs"][name] if (name, h) in jobs]
        for h in hs:
            R = jobs[(name, h)]
            tgt = T * r_th * rth_mut
            table.append((name, h, R["mean"] / tgt - 1 if R["n"] else float("nan"), T, r_th))
    print("D = 4 (and planted) 1/lambda against T(gamma_1) r_th (design r_th):")
    for name, h, dev, T, r_th in table:
        print(f"  {name:7s} h = {h:.6g}: 1/lambda / (T r_th) - 1 = {100 * dev:+.3f} %  (T = {T:.6f}, r_th = {r_th:.6f}, T r_th = {T * r_th:.6f})")
    for name in ("D4g05", "D4g048"):
        devs = [d for nm, h, d, _, _ in table if nm == name]
        check(f"A4_{name}", f"D = 4 {name}: 1/lambda within 1 % of T(gamma_1) r_th at every h run", len(devs) >= 2 and all(abs(x) <= CRIT["bar_efold"] for x in devs), fmt([100 * x for x in devs], "{:+.3f} %"))
        hs = [h for h in CRIT["jobs"][name] if (name, h) in jobs and jobs[(name, h)]["n"]]
        if len(hs) >= 2:
            a, b = jobs[(name, hs[-2])]["mean"], jobs[(name, hs[-1])]["mean"]
            check(f"H4_{name}", f"D = 4 {name}: 1/lambda at the two finest h agree within 0.5 %", abs(a / b - 1) <= CRIT["bar_dh"], f"{100 * (a / b - 1):+.3f} %")
    # D = 5
    hs5 = [h for h in CRIT["jobs"]["D5a"] if ("D5a", h) in jobs and jobs[("D5a", h)]["n"]]
    if len(hs5) >= 2:
        v = [jobs[("D5a", h)]["mean"] for h in hs5]
        print("D = 5, s_th = 0.15, r_th = 1.1: 1/lambda at h = " + ", ".join(f"{h:.5g}: {x:.6f}" for h, x in zip(hs5, v)))
        check("A5", "D = 5: 1/lambda at the two finest h agree within 0.5 %", abs(v[-1] / v[-2] - 1) <= CRIT["bar_h5"], f"{100 * (v[-1] / v[-2] - 1):+.3f} % (h = {hs5[-2]:.5g}, {hs5[-1]:.5g})")
        if len(hs5) >= 3:
            print(f"    coarsest against finest: {100 * (v[0] / v[-1] - 1):+.3f} %; 2 finest: {100 * (v[-1] / v[-2] - 1):+.3f} %")
    # spread over the pairs (|A - A*|)
    bad = [(k, R["spread"]) for k, R in jobs.items() if R["n"] and R["spread"] > CRIT["bar_dh"]]
    check("SP", "spread of 1/lambda over the pairs of each job (|A - A*| from 1e-10 to 1e-8) is within 0.5 %", bool(jobs) and not bad and all(R["n"] >= 3 for R in jobs.values()),
          f"max {100 * max([R['spread'] for R in jobs.values() if R['n']] or [float('nan')]):.3f} %, fewest pairs {min([R['n'] for R in jobs.values()] or [0])}")
    # planted symmetric members through the whole chain
    for name, n in (("PS4", 2), ("PS5", 3)):
        case = CRIT["cases"][name]
        r_th = case[3] if case[3] is not None else 1.0
        tgt = r_th / W_EXACT[n] * rth_mut
        hs = [h for h in CRIT["jobs"][name] if (name, h) in jobs and jobs[(name, h)]["n"]]
        devs = [jobs[(name, h)]["mean"] / tgt - 1 for h in hs]
        check(f"PM_{name}", f"planted symmetric member at D = {n + 2} (r_th = {r_th}): 1/lambda within 1 % of r_th/W (#195's W = {W_EXACT[n]:.6f})", len(devs) >= 2 and all(abs(x) <= 0.01 for x in devs), fmt([100 * x for x in devs], "{:+.3f} %"))
    # the solver route planted at D = 4 through the whole chain
    hv = [h for h in CRIT["jobs"]["PV4"] if ("PV4", h) in jobs and ("D4g05", h) in jobs and jobs[("PV4", h)]["n"] and jobs[("D4g05", h)]["n"]]
    dv = [jobs[("PV4", h)]["mean"] / jobs[("D4g05", h)]["mean"] - 1 for h in hv]
    check("PV", "solver-route data at D = 4 (gamma_1 = 0.5) through tune and reader: 1/lambda equals the closed-form route's within 1e-4 at both h", len(dv) >= 2 and all(abs(x) <= 1e-4 for x in dv), fmt([100 * x for x in dv], "{:+.5f} %"))
    # planted gauge: tau = 1.3 t
    devs = [d for nm, h, d, _, _ in table if nm == "PG4"]
    check("PG", "planted gauge (nth = 1.3, tau = 1.3 t) at D = 4, gamma_1 = 0.5: 1/lambda in tau within 1 % of T r_th", len(devs) >= 2 and all(abs(x) <= 0.01 for x in devs), fmt([100 * x for x in devs], "{:+.3f} %"))
    # the asymmetry correction at D = 5 (reported, not a criterion)
    hs_common = [h for h in CRIT["jobs"]["D5a"] if h in CRIT["jobs"]["PS5"] and ("D5a", h) in jobs and ("PS5", h) in jobs and jobs[("D5a", h)]["n"] and jobs[("PS5", h)]["n"]]
    g4 = 0.15 / math.sqrt(1 - 0.15 ** 2)
    for h in hs_common:
        a_, b_ = jobs[("D5a", h)]["mean"], jobs[("PS5", h)]["mean"]
        print(f"  D = 5, h = {h:.5g}: T5(s_th = 0.15) = 1/lambda / r_th = {a_ / 1.1:.5f}; symmetric member (same r_th = 1.1) {b_ / 1.1:.5f} (#195: {1 / W_EXACT[3]:.5f}); ratio T(0.15)/T(0) = {a_ / b_:.5f}; "
              f"D = 4 at the same s_th (gamma_1 = {g4:.5f}): {tl.efold_ggs(g4) * W_EXACT[2]:.5f}")
    # time-unit mutations must move 1/lambda
    mutated = {}
    for mname in ("tau_t", "tau_sqrt2", "rth_double"):
        out = []
        for name in ("PG4", "D4g05"):
            hs = [h for h in CRIT["jobs"][name] if (name, h) in jobs and jobs[(name, h)]["n"]]
            if not hs:
                continue
            h = hs[-1]
            T, r_th = T_member(CRIT["cases"][name])
            tj = load_job(job_dir(root, name, h))
            global SMUT
            old = SMUT
            SMUT = mname if mname != "rth_double" else old
            R = job_result(tj, CRIT["cases"][name])
            SMUT = old
            m_ = 2.0 if mname == "rth_double" else 1.0
            out.append((name, R["mean"] / (T * r_th * m_) - 1))
        mutated[mname] = out
        print(f"  mutation {mname}: " + ", ".join(f"{nm} {100 * d:+.2f} %" for nm, d in out))
    need = {"tau_t": ["PG4"], "tau_sqrt2": ["PG4", "D4g05"], "rth_double": ["PG4", "D4g05"]}
    for mname, names in need.items():
        got = dict(mutated.get(mname, []))
        check(f"TU_{mname}", f"time-unit mutation {mname} moves 1/lambda off T r_th by more than 2 % on {', '.join(names)}", all(nm in got and abs(got[nm]) > CRIT["bar_mut"] for nm in names), ", ".join(f"{nm} {100 * got.get(nm, float('nan')):+.1f} %" for nm in names))
    got = dict(mutated.get("tau_t", []))
    print(f"  (tau_t on D4g05, nth = 1: {100 * got.get('D4g05', float('nan')):+.3f} %; the lapse at the throat is 1, so tau = t there and the mutation is silent by construction)")
    nbad = sum(1 for _, ok in RESULTS if not ok)
    print(f"{len(RESULTS)} checks, {len(RESULTS) - nbad} pass, {nbad} fail")
    return 1 if nbad else 0


def main():
    global SMUT
    args = sys.argv[1:]
    mut_ = [a.split("=", 1)[1] for a in args if a.startswith("--mutate=")]
    SMUT = mut_[0] if mut_ else None
    assert SMUT is None or SMUT in MUTATIONS, SMUT
    args = [a for a in args if not a.startswith("--")]
    cmd = args[0] if args else "checks"
    if cmd == "checks":
        return run_checks()
    if cmd == "job":               # job NAME K ROOT: the K-th h of CRIT["jobs"][NAME]
        job(args[1], CRIT["jobs"][args[1]][int(args[2])], args[3])
        return 0
    if cmd == "analyze":
        return analyze(args[1])
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
