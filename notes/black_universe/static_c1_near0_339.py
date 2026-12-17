#!/usr/bin/env python3
"""kappa r_S c1 = -c/pi near c = 0 and the double-precision floor of T1 (#339).

Imports static_c1_all.py (#310) unchanged and, through it, static_c1_members.py (#301). Taken from them: the class Ellis (members in
double precision: A, A', kappa, r_S, R'_h), check_T1 (run as it is), exact_ref (c1 and dM from d_L of r_S(L) and of the Misner-Sharp mass,
120 digits), kap_c, rs_c, c1_closed and the mutations rs_one, c1_noshift, kappa_off. One change, in memory and not in a file:
the horizon scan of the members (Ellis scans |rho| <= 6, Ellis2 of #310 |rho| <= 30; here |rho| <= 15/sqrt|c|, rho_h = -22.3 at
c = -1e-3, -70.7 at -1e-4, -223.6 at -1e-5). exact_ref and mp_family are used as they are.
numba is not installed on this machine: a stub `numba` with an identity njit lets the imports run; nothing here calls a jitted function.

T1x: kappa r_S c1 = -c/pi from the closed forms in mpmath at 50 and 80 digits, root polished by Newton (no double constant).
X1:  that closed c1 and -c/pi against exact_ref (the derivative of r_S(L) and the limit of the mass, 120 digits): code that shares nothing
     with the closed form but the definition of A.
T1:  the double constants (scm.check_T1 as imported, and its three numbers recomputed here), measured at 13 values of c from -1e-2 to -1e-5.
T1m: the T1 identity error against the roundoff envelope 100 u amp(c), amp = (R_h/2 + |R'_h|/(2 kappa))/c1 computed in mpmath, u = 2^-53.
F1:  the slope of log10 T1 error against log10(1/|c|) equals the slope of amp within 0.5.
R310: the imported check_T1 with #310's class Ellis2 at c = -0.01 reads 6.0e-13 (factor 2).
P0:  the fit on planted data with known exponents 1, 1.5, 2 (scatter 0.3 ... 3) returns them within 0.2.

    static_c1_near0_339.py check [--mutate=NAME]       exit 1 when a check fails
    static_c1_near0_339.py mutations DIR PREFIX        fired sets of the stored logs DIR/PREFIX<name>.log against the declared ones

NAME is one of sign_off cpi_off root_loose kappa_1e9 fit_flip rs_one c1_noshift kappa_off.
Python: ~/venv/bin/python (numpy, scipy, mpmath), one process.
"""
import copy
import math
import os
import re
import sys
import time
import types

import numpy as np
from scipy.optimize import brentq

try:
    import numba  # noqa: F401
except ImportError:                                  # stub: the jitted functions stay plain Python
    _nb = types.ModuleType("numba")

    def _njit(*a, **k):
        return a[0] if len(a) == 1 and callable(a[0]) and not k else (lambda f: f)

    _nb.njit = _nb.jit = _njit
    sys.modules["numba"] = _nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                              # the imported modules parse --mutate themselves
import static_c1_all as sca  # noqa: E402
sys.argv = _ARGV
scm = sca.scm

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
KNOWN_OWN = ("sign_off", "cpi_off", "root_loose", "kappa_1e9", "fit_flip")
KNOWN_SCM = ("rs_one", "c1_noshift", "kappa_off")      # act through static_c1_members.py's globals
KNOWN = KNOWN_OWN + KNOWN_SCM
assert MUT is None or MUT in KNOWN, MUT
if MUT in KNOWN_SCM:
    scm.MUT = MUT

BAR = 1e-12                                          # the issue's bar for T1x and T1
U = 2.0 ** -53
ULPS = 8                                             # T1 is also measured with rho_h moved by -8 ... 8 ulp
ENV_K = 100.0                                        # T1m: error <= ENV_K u amp
SLOPE_TOL = 0.5                                      # F1
PLANT_TOL = 0.2                                      # P0
GRID = ["-0.01", "-0.00562341", "-0.00316228", "-0.00177828", "-0.001", "-0.000562341", "-0.000316228", "-0.000177828", "-0.0001",
        "-5.62341e-05", "-3.16228e-05", "-1.77828e-05", "-1e-05"]
ISSUE = ("-0.001", "-0.0001")                        # the two members of the issue
NAMED = ("-0.01", "-0.001", "-0.0001", "-1e-05")     # T1 as imported is run here


# ----------------------------------------------------------------------------------------------------------------------
# members and the wide bracket (in memory)
# ----------------------------------------------------------------------------------------------------------------------
class EllisSmall(scm.Ellis):
    def _root(self):
        X = 15.0 / math.sqrt(-self.c)
        xs = np.linspace(-X, X, 12001)
        vs = [self.A(x) for x in xs]
        for k in range(len(xs) - 1):
            if vs[k] < 0.0 <= vs[k + 1]:
                return brentq(self.A, xs[k], xs[k + 1], xtol=1e-15, rtol=1e-15)
        raise ValueError("no horizon")


def mem(tag):
    if tag not in scm._MEM:
        scm._MEM[tag] = EllisSmall(float(tag))
    return scm._MEM[tag]



RESULTS = []
CAP = []                                             # the imported check_T1 reports here
_CUR = {"tag": None}


def check(cid, text, ok, detail=""):
    if re.search(r"(?<![a-z])(nan|-?inf)(?![a-z])", str(detail).lower()):
        ok = False
    full = f"{cid}[{_CUR['tag']}]" if _CUR["tag"] is not None else cid
    RESULTS.append((full, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {full}: {detail}", flush=True)


def _capture(cid, text, ok, detail=""):
    CAP.append((cid, bool(ok), detail))


scm.check = _capture


def at(tag, fn, *a):
    _CUR["tag"] = tag
    try:
        return fn(tag, *a)
    finally:
        _CUR["tag"] = None


# ----------------------------------------------------------------------------------------------------------------------
# closed forms in mpmath
# ----------------------------------------------------------------------------------------------------------------------
def closed(tag, dps):
    """the member in mpmath at dps digits: root polished by Newton; returns the numbers of the identity."""
    import mpmath as mp
    mp.mp.dps = dps
    c = mp.mpf(float(tag))
    K = -2 * c / mp.pi
    A = lambda r: 1 + c * (r * r + 1) + K * (r + (r * r + 1) * mp.atan(r))
    Ap = lambda r: 2 * c * r + 2 * K * (1 + r * mp.atan(r))
    B = 15 / mp.sqrt(-c)
    rh = mp.findroot(A, (-B, mp.mpf(0)), solver="illinois", tol=mp.mpf(10) ** -30, maxsteps=600)
    for _ in range(8):
        rh = rh - A(rh) / Ap(rh)
    if MUT == "root_loose":
        rh = rh * (1 + mp.mpf("1e-8"))
    res = abs(A(rh))
    kap = Ap(rh) / 2
    Rh = mp.sqrt(1 + rh ** 2)
    Rph = rh / Rh
    c1 = Rh / 2 + (0 if MUT == "c1_noshift" else Rph / (2 * kap))
    kap_u = kap * (mp.mpf("1.01") if MUT == "kappa_off" else 1)
    r_u = mp.mpf(1) if MUT == "rs_one" else Rh
    lhs = kap_u * r_u * c1
    pi_ = mp.mpf("3.14159") if MUT == "cpi_off" else mp.pi
    rhs = (c if MUT == "sign_off" else -c) / pi_
    Kh = Rh ** 2 * Ap(rh) / 2 + rh
    amp = (Rh / 2 + abs(Rph) / (2 * kap)) / abs(c1)
    return dict(mp=mp, c=c, K=K, A=A, Ap=Ap, rh=rh, res=res, kap=kap, Rh=Rh, Rph=Rph, c1=c1, lhs=lhs, rhs=rhs, e=abs(lhs - rhs) / abs(rhs),
                eK=abs((Kh - K) / K), amp=amp, mcpi=-c / mp.pi)


def check_T1x(tag):
    a = closed(tag, 50)
    b = closed(tag, 80)
    e50, e80, eK = float(a["e"]), float(b["e"]), float(a["eK"])
    ok = e50 <= BAR and e80 <= BAR and eK <= BAR and float(a["res"]) <= 1e-40
    mp = a["mp"]
    check("T1x", "kappa r_S c1 = -c/pi, closed forms at 50 and 80 digits; K at the horizon = -2c/pi; |A(rho_h)| <= 1e-40", ok,
          f"rho_h {mp.nstr(a['rh'], 12)}, kappa {mp.nstr(a['kap'], 12)}, r_S {mp.nstr(a['Rh'], 12)}, kappa r_S c1 {mp.nstr(a['lhs'], 15)}, -c/pi {mp.nstr(a['rhs'], 15)}; "
          f"relative {e50:.1e} (50 digits), {e80:.1e} (80 digits); K(horizon) {eK:.1e}; |A(rho_h)| {float(a['res']):.1e}")
    return a


def check_X1(tag, a):
    m = mem(tag)
    c1x, dMx = scm.exact_ref(m)
    mp = a["mp"]
    e_c1 = abs(float(a["c1"]) - c1x) / c1x
    mcpi = float(a["mcpi"])
    e_dM = abs(dMx - mcpi) / mcpi
    check("X1", "closed c1 against d_L r_S(L) (exact_ref, 120 digits) and -c/pi against d_L of the Misner-Sharp mass at rho = 1e20, both to 1e-12", e_c1 <= BAR and e_dM <= BAR,
          f"c1 closed {float(a['c1']):.15g} vs derivative {c1x:.15g}: {e_c1:.1e}; dM {dMx:.15g} vs -c/pi {mcpi:.15g}: {e_dM:.1e}")


def check_T0n(tag):
    m = mem(tag)
    X = 15.0 / math.sqrt(-m.c)
    xs = np.linspace(-X, X, 12001)
    ap = np.array([m.Ap(x) for x in xs])
    good = bool(ap.min() > 0.0 and m.A(-X) < 0.0 < m.A(X) and abs(m.A(m.rh)) <= 1e-14)
    check("T0n", "A' > 0 on [-15/sqrt|c|, 15/sqrt|c|] (one simple horizon), A(-X) < 0 < A(X), |A(rho_h)| <= 1e-14", good,
          f"min A' {ap.min():.3e} at rho {xs[int(np.argmin(ap))]:.1f}, A(-X) {m.A(-X):.3f}, A(X) {m.A(X):.6g}, A(rho_h) {abs(m.A(m.rh)):.1e}")


# ----------------------------------------------------------------------------------------------------------------------
# T1: the double constants
# ----------------------------------------------------------------------------------------------------------------------
DATA = {}


def measure_T1(tag, a):
    """T1's numbers (as scm.check_T1 forms them) and the split of the identity error into the root's rounding and the evaluation."""
    m = mem(tag)
    mp = a["mp"]
    mp.mp.dps = 50
    c1x, dMx = scm.exact_ref(m)
    kap_d = scm.kap_c(m) * (1.0 + 1e-9 if MUT == "kappa_1e9" else 1.0)
    ident = abs(kap_d * scm.rs_c(m) * scm.c1_closed(m) - dMx) / dMx
    kap, rS = a["kap"], a["Rh"]
    e_rho = abs(m.rh - float(a["rh"]))
    e_k = abs(m.kappa - float(kap)) / float(kap)
    e_r = abs(m.rS - float(rS)) / float(rS)
    e_c = max(e_rho, e_k, e_r)
    e_cl = abs(scm.c1_closed(m) - c1x) / c1x
    mcpi = float(a["mcpi"])
    e_K = abs(dMx - mcpi) / mcpi
    worst = max(e_c, e_cl, e_K, ident)
    # root only: mpmath formulas at the double root of the member
    r = mp.mpf(m.rh)
    k2 = a["Ap"](r) / 2
    R2 = mp.sqrt(1 + r * r)
    id_root = float(abs(k2 * R2 * (R2 / 2 + (r / R2) / (2 * k2)) - a["mcpi"]) / a["mcpi"])
    # evaluation only: the double formulas at the exact root rounded to double
    rd = float(a["rh"])
    kd = 0.5 * m.Ap(rd)
    Rd = math.sqrt(1.0 + rd * rd)
    id_eval = abs(kd * Rd * (Rd / 2.0 + (rd / Rd) / (2.0 * kd)) - mcpi) / mcpi
    amp = float(a["amp"])
    ul = []
    for k in range(-ULPS, ULPS + 1):                  # the root moved by k ulp: the last bit of rho_h is a lottery
        m2 = copy.copy(m)
        m2.rh = m.rh + k * math.ulp(m.rh)
        m2.rS = math.sqrt(1.0 + m2.rh ** 2)
        m2.kappa = 0.5 * m2.Ap(m2.rh)
        m2.Rph = m2.rh / m2.rS
        ul.append(abs(scm.kap_c(m2) * (1.0 + 1e-9 if MUT == "kappa_1e9" else 1.0) * scm.rs_c(m2) * scm.c1_closed(m2) - dMx) / dMx)
    DATA[tag] = dict(ulp_max=max(ul), ulp_med=float(np.median(ul)), ulp_min=min(ul), c=float(tag), rho_h=float(a["rh"]), ident=ident, e_rho=e_rho, e_k=e_k, e_r=e_r, e_c=e_c, e_cl=e_cl, e_K=e_K, worst=worst, id_root=id_root, id_eval=id_eval,
                     amp=amp, c1=float(a["c1"]), kap=float(kap), rS=float(rS))
    return DATA[tag]


def check_T1m(tag):
    d = DATA[tag]
    env = ENV_K * U * d["amp"]
    check("T1m", "T1's identity error |kappa r_S c1 - dM|/dM of the double constants, at rho_h and moved by -8 ... 8 ulp, <= 100 u amp(c), amp = (R_h/2 + |R'_h|/(2 kappa))/c1 from mpmath",
          d["ident"] <= env and d["ulp_max"] <= env,
          f"error {d['ident']:.2e}, over +-8 ulp {d['ulp_min']:.1e} ... {d['ulp_max']:.1e} (median {d['ulp_med']:.1e}), envelope {env:.2e}, amp {d['amp']:.3e}, max/(u amp) {d['ulp_max'] / (U * d['amp']):.2f}; T1 bar 1e-12: {'holds' if d['worst'] <= BAR else 'FAILS'} (worst of its three numbers {d['worst']:.1e})")


def check_T1rep(tag):
    scm.TAGS = (tag,)
    del CAP[:]
    scm.check_T1()
    cid, ok, detail = CAP[-1]
    d = DATA[tag]
    key = f"{d['ident']:.1e}"
    check("T1rep", "the identity error recomputed here equals the one printed by scm.check_T1 (to its two digits)", f"kappa r_S c1 vs dM {key}" in detail,
          f"mine {key}; imported check_T1 {'passes' if ok else 'FAILS'} its bar 1e-12 (it reads: ...{detail[detail.rfind('kappa r_S c1 vs dM'):]})")


def check_R310(tag):
    """the T1 of #310 at c = -0.01: Ellis2 (its scan) through the imported check_T1 reads 6.0e-13 there."""
    keep = scm._MEM.pop(tag, None)
    scm._MEM[tag] = sca.Ellis2(float(tag))
    scm.TAGS = (tag,)
    del CAP[:]
    scm.check_T1()
    cid, ok, detail = CAP[-1]
    scm._MEM[tag] = keep
    v = float(re.search(r"kappa r_S c1 vs dM ([0-9.e+-]+)", detail).group(1))
    check("R310", "the imported check_T1 with #310's member class Ellis2 at c = -0.01 reads 6.0e-13 (within a factor 2)", 3e-13 <= v <= 1.2e-12,
          f"reads {v:.1e} (#310: 6.0e-13); with this file's scan the root differs in its last bit and the same check reads {DATA[tag]['ident']:.1e}")


def fit_power(cs, ys):
    """y = a |c|^-p: least squares of log10 y on log10(1/|c|) over the points with y > 0 (needs 10); a is the envelope max y |c|^p."""
    cs, ys = np.asarray(cs, float), np.asarray(ys, float)
    k = ys > 0
    if k.sum() < 10:
        return float("nan"), float("nan")
    x = np.log10(1.0 / abs(cs[k]))
    if MUT == "fit_flip":
        x = -x
    p, b = np.polyfit(x, np.log10(ys[k]), 1)
    return float(p), float(np.max(ys[k] * abs(cs[k]) ** p))


def check_P0():
    cs = np.array([float(t) for t in GRID])
    rng = np.random.default_rng(339)
    out, ok = [], True
    for p in (1.0, 1.5, 2.0):
        ys = 1e-17 * abs(cs) ** -p * 10 ** rng.uniform(math.log10(0.3), math.log10(3.0), len(cs))
        pf, a = fit_power(cs, ys)
        ok = ok and abs(pf - p) <= PLANT_TOL
        out.append(f"planted p = {p}: fitted {pf:.3f}")
    check("P0", "the fit of log10 error on log10(1/|c|) returns the planted exponent 1, 1.5, 2 within 0.2 (scatter 0.3 ... 3, 13 points)", ok, "; ".join(out))


def check_F1():
    cs = [float(t) for t in GRID]
    pi_, ai = fit_power(cs, [DATA[t]["ulp_max"] for t in GRID])
    pa, _ = fit_power(cs, [DATA[t]["amp"] for t in GRID])
    ok = abs(pi_ - pa) <= SLOPE_TOL
    check("F1", "slope of the T1 identity error (largest over +-8 ulp of rho_h) against 1/|c| equals the slope of amp(c) within 0.5", ok, f"error ~ |c|^-{pi_:.2f} (envelope {ai:.2e}); amp ~ |c|^-{pa:.2f}")


# ----------------------------------------------------------------------------------------------------------------------
# the run
# ----------------------------------------------------------------------------------------------------------------------
def report():
    cs = [float(t) for t in GRID]
    print("\n== T1 against 1/|c| (double constants vs mpmath; T1 bar 1e-12) ==")
    print(f"{'c':>12} {'rho_h':>10} {'T1 ident':>9} {'ulp min':>9} {'ulp med':>9} {'ulp max':>9} {'worst':>9} {'|d rho_h|':>9} {'d kappa':>9} {'d r_S':>9} {'d c1':>9} {'dM trunc':>9} {'root only':>9} {'eval only':>9} {'amp':>9} {'max/(u amp)':>11} {'max |c|':>9} {'max |c|^1.5':>11} {'T1 bar':>6}")
    for t in GRID:
        d = DATA[t]
        c = abs(d["c"])
        print(f"{d['c']:12.4g} {d['rho_h']:10.3f} {d['ident']:9.2e} {d['ulp_min']:9.2e} {d['ulp_med']:9.2e} {d['ulp_max']:9.2e} {d['worst']:9.2e} {d['e_rho']:9.2e} {d['e_k']:9.2e} {d['e_r']:9.2e} {d['e_cl']:9.2e} {d['e_K']:9.2e} {d['id_root']:9.2e} {d['id_eval']:9.2e} "
              f"{d['amp']:9.2e} {d['ulp_max'] / (U * d['amp']):11.2f} {d['ulp_max'] * c:9.2e} {d['ulp_max'] * c ** 1.5:11.2e} {'holds' if d['worst'] <= BAR else 'FAILS':>6}")
    print("\n== fits y = a |c|^-p over the 13 values (a is the envelope max y |c|^p) ==")
    for name, key in (("T1 identity error (at rho_h)", "ident"), ("T1 identity, max over +-8 ulp", "ulp_max"), ("T1 identity, median over +-8 ulp", "ulp_med"), ("worst of T1's numbers", "worst"), ("root only (rounding of rho_h)", "id_root"), ("evaluation only", "id_eval"),
                      ("amp (condition of c1)", "amp"), ("d c1", "e_cl")):
        p, a = fit_power(cs, [DATA[t][key] for t in GRID])
        print(f"{name:>32}: p = {p:5.2f}, a = {a:.3e}   (floor at c = -1e-3: {a * 1e3 ** p:.2e}, -1e-4: {a * 1e4 ** p:.2e}, -1e-5: {a * 1e5 ** p:.2e})")
    p1, a1 = fit_power(cs, [DATA[t]["ulp_max"] for t in GRID])
    pw, aw = fit_power(cs, [DATA[t]["worst"] for t in GRID])
    reach = lambda a, p: f"reaches 1e-12 at |c| = {(a / 1e-12) ** (1 / p):.2e}" if p > 0.05 else "does not rise with 1/|c|"
    print(f"\nfloor of T1 (identity, max over +-8 ulp of rho_h, envelope): {a1:.3e} |c|^-{p1:.2f}; {reach(a1, p1)}")
    print(f"floor of T1 (worst of its numbers, envelope): {aw:.3e} |c|^-{pw:.2f}; {reach(aw, pw)}")
    for q in (1.0, 1.5):
        v = [DATA[t]["ulp_max"] * abs(float(t)) ** q for t in GRID]
        print(f"max over +-8 ulp times |c|^{q}: {min(v):.2e} ... {max(v):.2e} over the 13 values (spread {max(v) / min(v):.1f})")


def run_check():
    t0 = time.time()
    print(f"bars: T1x, X1 {BAR:g}; T1m error <= {ENV_K:g} u amp (u = 2^-53); F1 slope within {SLOPE_TOL}; P0 within {PLANT_TOL}; T1 bar {BAR:g} is reported, not asserted", flush=True)
    check_P0()
    for tag in GRID:
        t1 = time.time()
        mem(tag)
        at(tag, check_T0n)
        a = at(tag, check_T1x)
        at(tag, check_X1, a)
        measure_T1(tag, a)
        at(tag, check_T1m)
        if tag in NAMED:
            at(tag, check_T1rep)
        if tag == "-0.01":
            at(tag, check_R310)
        print(f"        ({tag} {time.time() - t1:.1f} s)", flush=True)
    check_F1()
    report()
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass" + (f"; fired: {', '.join(bad)}" if bad else "") + f"  [{time.time() - t0:.0f} s]  mutation: {MUT}")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------
# declared fired sets (written in the raw README before the runs of record)
# ----------------------------------------------------------------------------------------------------------------------
def ids(name, tags):
    return {f"{name}[{t}]" for t in tags}


T1X = ids("T1x", GRID)
DECLARED = {
    "sign_off": set(T1X),
    "cpi_off": set(T1X),
    "root_loose": set(T1X),
    "kappa_off": T1X | ids("T1m", GRID) | ids("R310", ["-0.01"]),
    "rs_one": T1X | ids("T1m", GRID) | {"F1"} | ids("R310", ["-0.01"]),
    "c1_noshift": T1X | ids("X1", GRID) | ids("T1m", GRID) | ids("R310", ["-0.01"]),
    "kappa_1e9": ids("T1m", GRID) | ids("T1rep", NAMED) | {"F1"} | ids("R310", ["-0.01"]),
    "fit_flip": {"P0"},
}


def fired_ids(path):
    out = set()
    for line in open(path):
        if line.startswith("[FAIL] "):
            out.add(line[7:].split(":")[0])
    return out


def report_mutations(raw, prefix):
    bad = 0
    for name in KNOWN:
        path = os.path.join(raw, f"{prefix}{name}.log")
        if not os.path.exists(path):
            print(f"{name}: no log {path}")
            bad += 1
            continue
        got, want = fired_ids(path), DECLARED[name]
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


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "check")
    if cmd == "check":
        sys.exit(run_check())
    if cmd == "mutations":
        i = sys.argv.index("mutations")
        sys.exit(report_mutations(sys.argv[i + 1], sys.argv[i + 2]))
    sys.exit(f"unknown command {cmd}")
