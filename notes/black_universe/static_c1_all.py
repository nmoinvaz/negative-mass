#!/usr/bin/env python3
"""kappa r_S c1 = -c/pi at all 20 black universes of #212 (#310): T1 and T2 of #301 at 20 members, T4 (slice code) at five.

Members: the Ellis profile R = sqrt(1 + rho^2), phi = sqrt2 arctan rho, A = 1 + c R^2 + K (rho + R^2 arctan rho), K = -2c/pi, c = -10 ... -0.01 (#212 README Sec. 4).
The perturbation is #269's exact static mass mode r = sqrt(L) R, F = A + 1/L - 1, as in static_c1_members.py (imported, read-only: the members, the exact mode, Theta_gen, the
cut extensions, the mpmath references and the mutations rs_one, c1_noshift, kappa_off, law_norm, law_mass, th_*, dm_noT, jump_off, xform_*, mode_*, ctl_true).

New here: the horizon scan of the Ellis class widened to |rho| <= 30 (c = -0.01 has rho_h = -7.00); a Kruskal chart whose anchor Pi(rho_c) = 1 may lie anywhere in the static
region and whose lnE table reaches Pi = 1e12 at every kappa (the chart of hs.KChart anchors at rho_c = 1, which is inside the horizon for c = -3 and -10, and its table ends at a
rho_hi that does not grow as kappa falls); the per-member checks; the closed-form check kappa r_S c1 = -c/pi in mpmath; the chart control against mpmath.

    static_c1_all.py check [--only=T1,T1x,T2,T5,C0,T3,T4,T7,X,C1] [--members=-10,-3,..] [--mutate=NAME]   exit 1 when a check fails
    static_c1_all.py derive [--mutate=s_ode|a_flip]                                                    S0 (sympy) and T0 (the 20 members: A' > 0, one simple horizon)
    static_c1_all.py table [--members=..]                                                              the numbers of the note
    static_c1_all.py mutations DIR PREFIX                                                              fired sets of the stored logs DIR/PREFIX<name>.log against the declared ones

Python: ~/Source/negative-mass-venv314/bin/python (one thread).
"""
import math
import os
import re
import sys
import time

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import static_c1_members as scm  # noqa: E402
sys.argv = _ARGV
hs, fs = scm.hs, scm.fs
lin = hs.lin

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
MEMBERS_ARG = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--members=")), None)
KNOWN_D = ("s_ode", "a_flip")
KNOWN_OWN = ("cpi_off", "chart_short")
KNOWN_SCM = tuple(n for n in scm.KNOWN_N if n not in ("rho_ellis", "gauge_noRp"))     # Schwarzschild-only and T6-only mutations do not act here
KNOWN = KNOWN_D + KNOWN_SCM + KNOWN_OWN
assert MUT is None or MUT in KNOWN, MUT
if MUT in KNOWN_SCM:
    scm.MUT = MUT                           # the mutations of static_c1_members.py act through its globals

ALL20 = ("-10", "-3", "-2", "-1.5", "-1.1", "-1.01", "-1.001", "-1.0001", "-1", "-0.9999", "-0.999", "-0.99", "-0.95", "-0.9", "-0.7", "-0.5", "-0.3", "-0.2", "-0.1", "-0.01")
FIVE = ("-10", "-3", "-0.5", "-0.1", "-0.01")
C1_ANCHOR = ("-1.5", 3.0)                   # C1: T4 at c = -1.5 (#301) with the anchor rho_c = 3 instead of 1
TOL12 = 1e-12
TOL_CHART = 1e-9
PI_REF = (1e-4, 1e-2, 0.25, 1.0, 4.0, 25.0, 1e3, 1e6, 1e8, 1e10, 1e12)
LN_PI_MAX = math.log(1e12)


# ----------------------------------------------------------------------------------------------------------------------
# members: the Ellis class with a horizon scan that reaches rho_h = -7.00 (c = -0.01)
# ----------------------------------------------------------------------------------------------------------------------
class Ellis2(scm.Ellis):
    def _root(self):
        xs = np.linspace(-30.0, 30.0, 6001)
        vs = [self.A(x) for x in xs]
        for k in range(len(xs) - 1):
            if vs[k] < 0.0 <= vs[k + 1]:
                return brentq(self.A, xs[k], xs[k + 1], xtol=1e-15, rtol=1e-15)
        raise ValueError("no horizon")


def mem(tag):
    if tag not in scm._MEM:
        scm._MEM[tag] = Ellis2(float(tag))
    return scm._MEM[tag]


# ----------------------------------------------------------------------------------------------------------------------
# the chart: anchor rho_c in the static region, table to Pi = 1e12 at every kappa
# ----------------------------------------------------------------------------------------------------------------------
class KChartRc(hs.KChart):
    """hs.KChart with the anchor Pi(rho_c) = 1 at rho_c and p_max given directly (hs.KChart: rho_c = 1, p_max = 2 ln(pi_max)/sqrt2 + 8)."""

    def __init__(self, c, rho_c, pi_max, pi_min=2.0):
        self.c = float(c)
        p_max = 2.0 * math.log(max(pi_max, 2.0)) / hs.SQ2 + 8.0
        self.ch = lin.Chart(c, rho_c=rho_c, sig_star=16.0, p_max=p_max, q_int=max(pi_min, 1.0) * 2.0, mut={})
        self.par = np.concatenate([self.ch.par, np.array([1.0, 1.0, 0.0, 0.0])])
        self.tab = self.ch.tab
        self.mem = self.ch.mem
        self.kappa = self.mem.kappa
        self.b = hs.SQ2 * self.kappa
        self.rho_c = rho_c
        self.rho_hi = float(self.par[lin.P_RLO] + self.par[lin.P_DR] * (self.par[lin.P_NT] - 1))


def anchor_of(m):
    """Pi = 1 one unit of rho outside the horizon at every member: e^{-F} at S is O(1) (anchor rho = 1: e^{-F}(S) = 10.9 at c = -0.3 and far larger at c = -0.01)."""
    return m.rh + 1.0


def pi_eff(m, rho_c):
    """pi_max for which rho_hi = rho_c + 1.25 ln(pi_eff) + 10.1 reaches rho_h + ln(1e12)/(2 kappa) + 12 (A -> 1: Pi ~ e^{2 kappa rho})."""
    need = (m.rh - rho_c + LN_PI_MAX / (2.0 * m.kappa) + 12.0 - 10.1) / 1.25
    return math.exp(max(LN_PI_MAX, need))


def build_bg(m, rho_c=None):
    rho_c = anchor_of(m) if rho_c is None else rho_c
    pm = 1e12 if MUT == "chart_short" else pi_eff(m, rho_c)         # chart_short: the table of hs.KChart's own pi_max = 1e12
    kc = KChartRc(m.c, rho_c, pm)
    bg = fs.Bg.__new__(fs.Bg)
    bg.kc, bg.par, bg.tab, bg.kappa = kc, kc.par.copy(), kc.tab, kc.kappa
    bg.rho_c = rho_c
    return bg


def set_chart(m, rho_c=None):
    """the chart of the member for scm.bg_of / scm.slice_of."""
    bg = build_bg(m, rho_c)
    scm._BGS[m.tag] = bg
    scm._SLS.pop(m.tag, None)
    return bg


# ----------------------------------------------------------------------------------------------------------------------
# bookkeeping: per-member ids, the checks of static_c1_members.py run one member at a time
# ----------------------------------------------------------------------------------------------------------------------
RESULTS = []
_CUR = {"tag": None}


def check(cid, text, ok, detail=""):
    if re.search(r"(?<![a-z])(nan|-?inf)(?![a-z])", str(detail).lower()):   # max() and <= hide a NaN
        ok = False
    full = f"{cid}[{_CUR['tag']}]" if _CUR["tag"] is not None else cid
    RESULTS.append((full, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {full}: {detail}", flush=True)


scm.check = check


def sci(x):
    return f"{x:.2e}"


def run_scm(fn, tag):
    """one check of static_c1_members.py at the one member `tag`."""
    scm.TAGS = (tag,)
    _CUR["tag"] = tag
    try:
        fn()
    finally:
        _CUR["tag"] = None


def mpm(tag):
    """mpmath closures of the member at 40 digits: A, A', horizon, kappa, R_h, R'_h."""
    import mpmath as mp
    mp.mp.dps = 40
    m = mem(tag)
    c = mp.mpf(m.c)
    K = -2 * c / mp.pi
    A = lambda r: 1 + c * (r * r + 1) + K * (r + (r * r + 1) * mp.atan(r))
    Ap = lambda r: 2 * c * r + 2 * K * (1 + r * mp.atan(r))
    rh = mp.findroot(A, (mp.mpf(m.rh) - mp.mpf("0.01"), mp.mpf(m.rh) + mp.mpf("0.01")), solver="illinois", tol=mp.mpf(10) ** -35)
    return mp, c, K, A, Ap, rh


# ----------------------------------------------------------------------------------------------------------------------
# T1x: kappa r_S c1 = -c/pi from the closed forms alone, 40 digits (no double-precision constant, no finite difference)
# ----------------------------------------------------------------------------------------------------------------------
def check_T1x(tag):
    mp, c, K, A, Ap, rh = mpm(tag)
    kap = Ap(rh) / 2
    Rh = mp.sqrt(1 + rh ** 2)
    Rph = rh / Rh
    c1 = Rh / 2 + (0 if MUT == "c1_noshift" else Rph / (2 * kap))
    kap_u = kap * (mp.mpf("1.01") if MUT == "kappa_off" else 1)
    r_u = mp.mpf(1) if MUT == "rs_one" else Rh
    lhs = kap_u * r_u * c1
    rhs = -c / (mp.mpf("3.14159") if MUT == "cpi_off" else mp.pi)
    Kh = (Rh ** 2 * Ap(rh)) / 2 + rh                                         # K at the horizon, A = 0: kappa R_h^2 + rho_h
    e = abs(float((lhs - rhs) / rhs))
    e_K = abs(float((Kh - K) / K))
    check("T1x", "kappa r_S c1 = -c/pi, closed forms at 40 digits; K at the horizon = -2c/pi", e <= TOL12 and e_K <= TOL12,
          f"rho_h {float(rh):.9f}, kappa {float(kap):.9f}, r_S {float(Rh):.9f}, kappa r_S c1 {float(lhs):.12f}, -c/pi {float(rhs):.12f}, relative {e:.1e}; K(horizon) vs -2c/pi {e_K:.1e}")


# ----------------------------------------------------------------------------------------------------------------------
# T2: dM = kappa_xi dA/(8 pi) along the exact family of one member (the recipe of check_T2 of static_c1_members.py, one member)
# ----------------------------------------------------------------------------------------------------------------------
def check_T2(tag):
    m = mem(tag)
    mp_, A, Ap, rhL, M_MS, K = scm.mp_family(m.c)
    mp_.mp.dps = 120
    e = mp_.mpf(10) ** -15
    area = lambda L: 4 * mp_.pi * L * (1 + rhL(L) ** 2)
    kap = lambda L: (1 if MUT == "law_norm" else mp_.sqrt(L)) * Ap(rhL(L)) / 2          # xi = sqrt(L) d_t is unit at infinity (F_L -> 1/L)
    w, rows, dm_route = 0.0, [], 0.0
    for Ls in ("0.5", "0.9", "1", "1.5", "2", "4"):
        L = mp_.mpf(Ls)
        Mc = lambda L_: (K * L_ ** (2 if MUT == "law_mass" else mp_.mpf(1.5)) / 3)
        dM = (M_MS(L + e) - M_MS(L - e)) / (2 * e)
        dMc = (Mc(L + e) - Mc(L - e)) / (2 * e)
        dA = (area(L + e) - area(L - e)) / (2 * e)
        ratio = kap(L) * dA / (8 * mp_.pi) / dM
        w = max(w, abs(float(ratio - 1)))
        dm_route = max(dm_route, abs(float(dM / dMc - 1)))
        rows.append(f"{Ls}: {float(ratio):.13f}")
    check("T2", "dM = kappa_xi dA/(8 pi) at L = 0.5 ... 4 (kappa_xi = sqrt(L) A'(rho_h(L))/2, A = 4 pi L R(rho_h)^2, M = Misner-Sharp limit at rho = 1e20, 120 digits); M_MS vs K L^(3/2)/3",
          w <= TOL12 and dm_route <= TOL12, f"max |ratio - 1| {w:.1e}, M_MS vs closed form {dm_route:.1e}; ratios " + ", ".join(rows))


# ----------------------------------------------------------------------------------------------------------------------
# T5: r_S := 1 fails the identity at every c != -1 by 1 - 1/r_S (and holds at c = -1)
# ----------------------------------------------------------------------------------------------------------------------
def check_T5(tag):
    m = mem(tag)
    c1x, dMx = scm.exact_ref(m)
    r_used = m.rS if MUT == "ctl_true" else 1.0
    miss = abs(scm.kap_c(m) * r_used * c1x - dMx) / dMx
    pred = 1.0 - 1.0 / m.rS
    if m.c == -1.0:
        good = miss <= TOL12
    else:
        good = miss > TOL12 and abs(miss - pred) <= 1e-9 * max(pred, 1e-3) + 1e-13
    check("T5", "r_S := 1 in kappa r_S c1 = dM fails at c != -1 (miss > 1e-12 and = 1 - 1/r_S), holds at c = -1", good,
          f"r_S {m.rS:.10f}; kappa c1 vs dM {miss:.3e}; predicted 1 - 1/r_S {pred:.3e} ({'fails' if miss > TOL12 else 'holds'})")


# ----------------------------------------------------------------------------------------------------------------------
# C0: the chart against mpmath: rho(Pi) from ln Pi(rho) = ln(delta/delta_c) + int_{rho_c}^{rho} (2 kappa/A - 1/(r - rho_h)) dr, Pi = 1 at rho_c
# ----------------------------------------------------------------------------------------------------------------------
def rho_ref(tag, rho_c, Pis, start):
    mp, c, K, A, Ap, rh = mpm(tag)
    mp.mp.dps = 40
    kap = Ap(rh) / 2
    rc = mp.mpf(rho_c)
    g = lambda r: 2 * kap / A(r) - 1 / (r - rh)
    pts = lambda a, b: [a + (b - a) * k / max(1, int(abs(b - a) / 4) + 1) for k in range(max(1, int(abs(b - a) / 4) + 1) + 1)]
    lnPi = lambda r: mp.log((r - rh) / (rc - rh)) + mp.quad(g, pts(rc, r))
    out = []
    for Pi, r0 in zip(Pis, start):
        t = mp.log(mp.mpf(Pi))
        r = mp.mpf(r0)
        for _ in range(60):
            dr = (lnPi(r) - t) * A(r) / (2 * kap)
            r = r - dr
            if abs(dr) <= mp.mpf(10) ** -25 * abs(r - rh):
                break
        out.append((r, rh))
    return out


def check_C0(tag, bg=None, label="C0"):
    m = mem(tag)
    bg = bg or scm.bg_of(m)
    rc = getattr(bg, "rho_c", 1.0)
    got = [float(hs.jetsK(1.0, -Pi, bg.par, bg.tab, 0.0)[0]) for Pi in PI_REF]
    ref = rho_ref(tag, rc, PI_REF, got)
    errs = [abs(g_ - float(r)) / abs(float(r) - float(rh)) for g_, (r, rh) in zip(got, ref)]
    w = max(errs)
    kc = bg.kc
    check(label, "chart rho(Pi) against the mpmath quadrature of d ln Pi/d rho = 2 kappa/A at Pi = 1e-4 ... 1e12, relative in rho - rho_h (bar 1e-9); table reaches Pi = 1e12", w <= TOL_CHART,
          f"rho_c {rc:g}, rho_hi {getattr(kc, 'rho_hi', float('nan')):.1f}, rho(1e12) {got[-1]:.4f} (ref {float(ref[-1][0]):.4f}); max {w:.1e} at Pi = {PI_REF[int(np.argmax(errs))]:g}")


# ----------------------------------------------------------------------------------------------------------------------
# T7: the exact mode as ray data through the Kruskal solver (the step ladder per member is set in the development run)
# ----------------------------------------------------------------------------------------------------------------------
HL_DEFAULT = tuple(scm.HL)
HL_OF = {}


def check_T7(tag):
    scm.HL = HL_OF.get(tag, HL_DEFAULT)
    scm.solver_chart = lambda m: scm.bg_of(m).kc            # the solver marches in the chart of the slice code (same anchor and table)
    run_scm(scm.check_T7, tag)


# ----------------------------------------------------------------------------------------------------------------------
# derive: S0 (sympy) and T0 (numerical), the facts about the family that #301 assumes at every member
# ----------------------------------------------------------------------------------------------------------------------
def derive_S0():
    """A = 1 + c f(rho) with f = R^2 - (2/pi)(rho + R^2 arctan rho) solves R^2 A'' = 2 (A - 1) for every c (the equation S3 of #301 uses): linear in c, residual 0."""
    import sympy as sp
    c, r = sp.symbols("c rho", real=True)
    K = -2 * c / sp.pi
    A = 1 + c * (r ** 2 + 1) + K * (r + (r ** 2 + 1) * sp.atan(r))
    res = sp.simplify((1 + r ** 2) * sp.diff(A, r, 2) - (-1 if MUT == "s_ode" else 1) * 2 * (A - 1))
    check("S0", "R^2 A'' = 2 (A - 1) for the closed form A of #212, c symbolic", res == 0, f"residual {res}")


def check_T0(tag):
    """A' > 0 on [-30, 30] (so A has one simple zero, the horizon) and A(-30) < 0 < A(30); the horizon of the member is that zero."""
    m = mem(tag)
    if MUT == "a_flip":
        m = Ellis2(float(tag))
        m.K = -m.K
    xs = np.linspace(-30.0, 30.0, 6001)
    ap = np.array([m.Ap(x) for x in xs])
    ends = (m.A(-30.0), m.A(30.0))
    e_h = abs(mem(tag).A(mem(tag).rh))
    good = bool(ap.min() > 0.0 and ends[0] < 0.0 < ends[1] and e_h <= 1e-14)
    check("T0", "A' > 0 on rho in [-30, 30] (one simple horizon), A(-30) < 0 < A(30), A(rho_h) = 0", good,
          f"min A' {ap.min():.3e} at rho {xs[int(np.argmin(ap))]:.1f}, A(-30) {ends[0]:.3f}, A(30) {ends[1]:.6f}, A(rho_h) {e_h:.1e}")


def run_derive():
    t0 = time.time()
    derive_S0()
    for tag in ALL20:
        _CUR["tag"] = tag
        check_T0(tag)
        _CUR["tag"] = None
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass" + (f"; fired: {', '.join(bad)}" if bad else "") + f"  [{time.time() - t0:.0f} s]  mutation: {MUT}")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------
# the runs
# ----------------------------------------------------------------------------------------------------------------------
def todo(key):
    return ONLY is None or key in ONLY


def run_checks():
    t0 = time.time()
    t20 = MEMBERS_ARG or list(ALL20)
    five = MEMBERS_ARG or list(FIVE)
    print(f"bars: T1 (6 quantities of static_c1_members.py T1) and T1x, T2, T5 at 1e-12 (the issue's); C0 1e-9; T3 1e-8; T4: Theta_gen + r_S c1, c1 from Theta_gen, c1(S), dm slice 1e-9, kappa r_S c1 and the cut extensions 1e-6 (T4 of #301, unchanged)", flush=True)
    for key in ("T1", "T1x", "T2", "T5"):
        if todo(key):
            for tag in t20:
                t1 = time.time()
                mem(tag)
                if key == "T1":
                    run_scm(scm.check_T1, tag)
                elif key == "T1x":
                    _CUR["tag"] = tag
                    check_T1x(tag)
                    _CUR["tag"] = None
                elif key == "T2":
                    _CUR["tag"] = tag
                    check_T2(tag)
                    _CUR["tag"] = None
                else:
                    _CUR["tag"] = tag
                    check_T5(tag)
                    _CUR["tag"] = None
                print(f"        ({key}[{tag}] {time.time() - t1:.0f} s)", flush=True)
    for tag in five:
        m = mem(tag)
        if not any(todo(k) for k in ("C0", "T3", "T4", "T7")):
            break
        t1 = time.time()
        set_chart(m)
        print(f"        (chart[{tag}] {time.time() - t1:.1f} s, rho_c {anchor_of(m):g}, rho_hi {scm.bg_of(m).kc.rho_hi:.1f})", flush=True)
        if todo("C0"):
            _CUR["tag"] = tag
            check_C0(tag)
            _CUR["tag"] = None
        for key, fn in (("T3", scm.check_T3), ("T4", scm.check_T4), ("T7", check_T7)):
            if key == "T7":
                if todo("T7"):
                    t1 = time.time()
                    check_T7(tag)
                    print(f"        (T7[{tag}] {time.time() - t1:.0f} s, h {', '.join(f'{h:g}' for h in HL_OF.get(tag, HL_DEFAULT))})", flush=True)
                continue
            if key == "T3" and m.rh >= 3.0:
                print(f"        (T3[{tag}] not run: its closed-form tail probe at rho = 3 lies inside the horizon, rho_h = {m.rh:.4f})", flush=True)
                continue
            if todo(key):
                t1 = time.time()
                run_scm(fn, tag)
                print(f"        ({key}[{tag}] {time.time() - t1:.0f} s)", flush=True)
    if todo("X"):
        for tag in [t for t in ALL20 if t not in FIVE]:
            m = mem(tag)
            t1 = time.time()
            set_chart(m)
            _CUR["tag"] = tag
            check_C0(tag)
            _CUR["tag"] = None
            run_scm(scm.check_T3, tag)
            run_scm(scm.check_T4, tag)
            print(f"        (X[{tag}] {time.time() - t1:.0f} s)", flush=True)
    if todo("C1"):
        tag, rc = C1_ANCHOR
        m = mem(tag)
        t1 = time.time()
        bg = set_chart(m, rc)
        _CUR["tag"] = f"{tag}@rho_c={rc:g}"
        check_C0(tag, bg, label="C0")
        scm.TAGS = (tag,)
        scm.check_T4()
        _CUR["tag"] = None
        print(f"        (C1[{tag}] {time.time() - t1:.0f} s)", flush=True)
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass" + (f"; fired: {', '.join(bad)}" if bad else "") + f"  [{time.time() - t0:.0f} s]  mutation: {MUT}")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------
# declared fired sets and the comparison with stored logs
# ----------------------------------------------------------------------------------------------------------------------
def fired_ids(path):
    out = set()
    for line in open(path):
        if line.startswith("[FAIL] "):
            out.add(line[7:].split(":")[0])
    return out


def ids(check_name, tags):
    return {f"{check_name}[{t}]" for t in tags}


G_NE1 = [t for t in ALL20 if t != "-1"]
G_T4 = list(ALL20) + [f"{C1_ANCHOR[0]}@rho_c={C1_ANCHOR[1]:g}"]                 # T4 runs at the 20 members and at C1
G_T3 = [t for t in ALL20 if t != "-10"]                                          # T3 is not run at c = -10 (rho_h > 3)
G_RS = [t for t in G_T4 if t not in ("-1.001", "-1.0001", "-1", "-0.9999", "-0.999")]   # r_S - 1 < 1e-6 there: T4's identity bar (1e-6, #301) does not see r_S := 1
T4_TYPE = ids("T4", G_T4) | ids("T7", FIVE)
# computed in the development run d3 (raw I310-rpi5/dev/d3_*.log, script at 3384b61 + the uncommitted file of that run) before the runs of record; every check is in scope
DECLARED = {
    "s_ode": {"S0"},
    "a_flip": ids("T0", ALL20),
    "rs_one": ids("T1", G_NE1) | ids("T1x", G_NE1) | ids("T4", G_RS) | ids("T7", FIVE),
    "ctl_true": ids("T5", G_NE1),
    "c1_noshift": ids("T1", G_NE1) | ids("T1x", G_NE1),
    "kappa_off": ids("T1", ALL20) | ids("T1x", ALL20) | ids("T5", ALL20) | T4_TYPE,
    "cpi_off": ids("T1x", ALL20),
    "law_norm": ids("T2", ALL20),
    "law_mass": ids("T2", ALL20),
    "th_noF": set(T4_TYPE),
    "th_nophi": set(T4_TYPE),
    "dm_noT": set(T4_TYPE),
    "jump_off": set(T4_TYPE),
    "mode_khat": set(T4_TYPE),
    "mode_dF0": set(T4_TYPE),
    "th_asign": T4_TYPE | ids("T3", G_T3),
    "xform_p": T4_TYPE | ids("T3", G_T3),
    "xform_q": T4_TYPE | ids("T3", G_T3),
    "chart_short": ids("C0", ("-10", "-0.01")) | ids("T4", ("-10", "-0.01")) | ids("T3", ("-0.01",)),
}


def report_mutations(raw, prefix):
    bad = 0
    for name in KNOWN:
        path = os.path.join(raw, f"{prefix}{'derive_' if name in KNOWN_D else ''}{name}.log")
        if not os.path.exists(path):
            print(f"{name}: no log {path}")
            bad += 1
            continue
        got = fired_ids(path)
        want = DECLARED.get(name)
        if want is None:
            print(f"{name}: no declared set")
            bad += 1
            continue
        ok = got == want
        bad += 0 if ok else 1
        print(f"{name}: fired {len(got)}; declared {len(want)}; {'equal' if ok else 'DIFFERENT: extra ' + str(sorted(got - want)) + ' missing ' + str(sorted(want - got))}")
    path = os.path.join(raw, f"{prefix}base.log")
    if os.path.exists(path):
        got = fired_ids(path)
        print(f"base: fired {len(got)}; declared 0; {'equal' if not got else 'DIFFERENT: ' + str(sorted(got))}")
        bad += 1 if got else 0
    else:
        print(f"base: no log {path}")
        bad += 1
    print(f"{len(KNOWN) + 1 - bad} of {len(KNOWN) + 1} fired sets equal the declared ones (the unmutated run included)")
    return 1 if bad else 0


def report_table():
    mt = MEMBERS_ARG or list(ALL20)
    print("== the members: mpmath constants, kappa r_S c1 against -c/pi, the miss of r_S = 1 ==")
    print(f"{'c':>8} {'rho_h':>12} {'kappa':>12} {'r_S':>12} {'Rp(rho_h)':>11} {'c1 per dL':>13} {'kappa r_S c1':>13} {'-c/pi':>13} {'rel diff':>9} {'1-1/r_S':>9}")
    for tag in mt:
        mp, c, K, A, Ap, rh = mpm(tag)
        kap = Ap(rh) / 2
        Rh = mp.sqrt(1 + rh ** 2)
        c1 = Rh / 2 + (rh / Rh) / (2 * kap)
        lhs = kap * Rh * c1
        print(f"{tag:>8} {float(rh):12.9f} {float(kap):12.9f} {float(Rh):12.9f} {float(rh / Rh):11.7f} {float(c1):13.10f} {float(lhs):13.10f} {float(-c / mp.pi):13.10f} {abs(float((lhs + c / mp.pi) / lhs)):9.1e} {float(1 - 1 / Rh):9.2e}")
    five = MEMBERS_ARG or list(FIVE)
    for tag in five:
        m = mem(tag)
        bg = set_chart(m)
        sl = scm.slice_of(m)
        md = scm.mode_of(m)
        c1x, dMx = scm.exact_ref(m)
        print(f"== exact mode at c = {tag} (rho_c {anchor_of(m):g}): Theta_gen + r_S c1 (per unit dL), dm of the slice code against the exact d m at fixed Pi ==")
        print(f"{'s':>9} {'rho':>10} {'Theta_gen+r_S c1':>17} {'Theta (no dF)':>15} {'dm slice':>15} {'dm exact':>15}")
        for s in scm.S_MODE:
            dr, dr_P, dphi, dF = md.fields(s * s, bg.par, bg.tab)
            drs = 2 * s * dr_P
            mu, a, cc, Q, b = sl.theta_coef(s)
            rho, q = md.rho_q(s * s, bg.par, bg.tab)
            print(f"{s:9.3g} {rho:10.4f} {scm.theta_gen(sl, s, dr, drs, dphi, dF) + m.rS * c1x:17.3e} {a * dr + mu * drs + cc * dphi:15.6e} {scm.dm_s(bg, s, dr, drs, dF):15.10f} {md.dm_exact(rho, q):15.10f}")
        cuts = []
        for sc in scm.S_CUT_MODE:
            dr, dr_P, dphi, dF = md.fields(sc * sc, bg.par, bg.tab)
            cuts.append((sc, scm.read_mass(m, sc, dr, 2 * sc * dr_P, dphi, dF)["dM"]))
        print("   cut extensions, dM at rho = 1e8 (kappa r_S c1 = %.12f, -c/pi = %.12f): " % (m.kappa * m.rS * c1x, -m.c / math.pi) + ", ".join(f"{sc:g}: {v:.12f}" for sc, v in cuts))
    print("== the evolved exact mode (amplitude 2e-3) through the Kruskal solver, Richardson of the last two steps ==")
    for tag in five:
        m = mem(tag)
        set_chart(m)
        scm.HL = HL_OF.get(tag, HL_DEFAULT)
        scm.solver_chart = lambda m_: scm.bg_of(m_).kc
        hl = scm.HL
        rs_ = {h: scm.mode_run(m, h, 2e-3) for h in hl}
        h1, h2 = hl[-2], hl[-1]
        c1x, dMx = scm.exact_ref(m)
        print(f"{m.tag:>10}: h {', '.join(f'{h:g}' for h in hl)}; c1 fit {scm.rich(rs_[h1]['c1fit'], rs_[h2]['c1fit']):.9e} (exact {2e-3 * c1x:.9e}); dr(S) {scm.rich(rs_[h1]['c1S'], rs_[h2]['c1S']):.9e}; c2 {scm.rich(rs_[h1]['c2fit'], rs_[h2]['c2fit']):.2e}; dM cuts "
              + ", ".join(f"{scm.rich(rs_[h1]['cut'][sc]['dM'], rs_[h2]['cut'][sc]['dM']):.9e}" for sc in scm.S_CUTS + scm.S_CUTL) + f" (exact {2e-3 * dMx:.9e}); error/scale " + ", ".join(sci(rs_[h]["err"] / rs_[h]["scale"]) for h in hl))
    return 0


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "check")
    if cmd == "check":
        sys.exit(run_checks())
    if cmd == "derive":
        sys.exit(run_derive())
    if cmd == "table":
        sys.exit(report_table())
    if cmd == "mutations":
        sys.exit(report_mutations(sys.argv[sys.argv.index("mutations") + 1], sys.argv[sys.argv.index("mutations") + 2]))
    sys.exit(f"unknown command {cmd}")
