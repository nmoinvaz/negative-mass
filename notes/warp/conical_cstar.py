#!/usr/bin/env python3
"""#205: where the conical flow stops following N4's solutions.

  python conical_cstar.py step1   [--out=FILE] [--raw=DIR] [--mutate=NAME]
  python conical_cstar.py predict [--out=FILE]
  python conical_cstar.py controls [--out=FILE] [--raw=DIR] [--mutate=NAME] [--checks=K1,K1c,K2,K3,K4,K5,K7]
  python conical_cstar.py record  [--out=FILE] [--csv=FILE] [--raw=DIR] [--mutate=NAME] [--floors=1e-5,1e-6,1e-7]

step1 asks whether #183's c* depends on the floor eta = 1e-6. It walks `offgrid walk --to FLOOR --rstop R` (the crate's
floor is a constant, so the walk subcommand carries the floor) and labels each walk

  S       the locator fires with |F/F'| <= 10 R: an F->0 end at eta* >= FLOOR (eta* = x - alpha F/F', alpha = 2/(x^2+4))
  FLOOR   the walk reaches FLOOR
  INNER   the locator fires with |F/F'| > 10 R: a near-singular crossing with F finite; the walk is repeated with R/100
          down to RMIN
  OTHER   any other stop

The controls run first and the script exits 1 when one fails. Each can be broken on purpose with --mutate=NAME:
  eq-coeff, locator-side   the crate's own mutations, passed to every offgrid call
  eta-scale                the eta* estimate is multiplied by 1.001
  swap                     the bisection takes FLOOR for S
  split-coeff, n6-scale    (predict, controls, record) the prediction's splitting term is scaled by 1.5, or N6 by 1.21

Decision rule (fixed before the run), with C*(f) the transition at floor f and R = C*(1e-10)/C*(1e-6):
  (a) c* is a property of the flow: R - 1 <= 1e-3 at both F_inf
  (b) C* moves with the floor: C* strictly increases as f falls, R - 1 >= 0.1 at both F_inf, and eta* falls monotonically
      with C in the table
  (c) neither
"""
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "conical_global", "target", "release", "offgrid")
CRATE_MUT = ("eq-coeff", "locator-side", "series-coeff", "recip-dd", "start-bar", "n-drift")
RMIN = 1e-18

OPTS = {}
for a in sys.argv[2:]:
    k, _, v = a.lstrip("-").partition("=")
    OPTS[k] = v
MUT = OPTS.get("mutate")
RAW = os.path.expanduser(OPTS.get("raw", "~/Source/negative-mass-raw/I205-rpi5"))
OUT = OPTS.get("out")
LOG = None
NCALLS = 0
T0 = time.time()
LINES = []


def end_text(v):
    if v["label"] == "S":
        return f"S {v['eta']:.6e}"
    if v["label"] == "INNER":
        return f"INNER x {v['x']:.4e} F/p {v['F'] / v['p']:.3f}"
    return v["label"]


def say(s=""):
    print(s, flush=True)
    LINES.append(s)


def crate(cmd, extra):
    global NCALLS
    args = [BIN, cmd, "--prec", "dd", "--mode", "conserve"] + [str(e) for e in extra]
    if MUT in CRATE_MUT:
        args.append(f"--mutate={MUT}")
    env = dict(os.environ, OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    r = subprocess.run(args, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise RuntimeError(f"offgrid {' '.join(args[1:])[:300]}: exit {r.returncode}: {r.stderr[-300:]}")
    out = [json.loads(ln) for ln in r.stdout.splitlines() if ln.startswith("{")]
    NCALLS += 1
    if LOG:
        LOG.write(json.dumps({"args": args[1:], "out": out}) + "\n")
        LOG.flush()
    return out


def alpha(x):
    return 2.0 / (x * x + 4.0)


def rstop_for(floor):
    return min(1e-12, max(1e-4 * floor, RMIN))


def classify(fi, C, floor, rs=None):
    rs = rstop_for(floor) if rs is None else rs
    while True:
        j = crate("walk", ["--fi", repr(fi), "--c", repr(C), "--to", repr(floor), "--rstop", repr(rs), "--rabs", "1"])[0]
        if "stop" not in j:
            return dict(label="NOSTART", eta=None, rs=rs)
        stop, x, F, F1 = j["stop"], j["x"], j["F"][0], j["F1"][0]
        if stop == "End":
            return dict(label="FLOOR", eta=None, x=x, F=F, p=x * F1, rs=rs)
        if stop == "Singular":
            if abs(F / F1) <= min(10 * rs, 1e-3 * x):
                return dict(label="S", eta=(x - alpha(x) * F / F1) * (1.001 if MUT == "eta-scale" else 1.0), x=x, F=F, p=x * F1, rs=rs)
            if rs / 100 >= RMIN * 0.999:
                rs /= 100
                continue
            return dict(label="INNER", eta=None, x=x, F=F, p=x * F1, rs=rs)
        return dict(label="OTHER:" + stop, eta=None, x=x, F=F, p=x * F1, rs=rs)


def is_s(v):
    if v["label"] not in ("S", "FLOOR"):
        raise RuntimeError(f"label {v['label']} at x = {v.get('x')}")
    return (v["label"] != "S") if MUT == "swap" else (v["label"] == "S")


def is_stop(fi, C, floor):
    j = crate("walk", ["--fi", repr(fi), "--c", repr(C), "--to", repr(floor), "--rstop", repr(rstop_for(floor)), "--rabs", "1"])[0]
    if "stop" not in j or j["stop"] not in ("End", "Singular"):
        raise RuntimeError(f"C = {C!r} at floor {floor:g}: {j.get('stop', 'NOSTART')}")
    return (j["stop"] == "End") if MUT == "swap" else (j["stop"] == "Singular")


def bisect_floor(fi, floor, c_lo, rel=1e-12):
    lo, hi = c_lo, c_lo * 1.1
    if not is_stop(fi, lo, floor):
        raise RuntimeError(f"start C={lo} at floor {floor:g} does not stop above the floor")
    n = 0
    while is_stop(fi, hi, floor):
        lo, hi = hi, hi * 1.15
        n += 1
        if n > 80:
            raise RuntimeError("no S->FLOOR change found")
    while hi - lo > rel * (1 + max(abs(lo), abs(hi))):
        mid = 0.5 * (lo + hi)
        if is_stop(fi, mid, floor):
            lo = mid
        else:
            hi = mid
    return lo, hi, classify(fi, lo, floor), classify(fi, hi, floor)


def h_root(K):
    h = lambda e: K + 7 / 8 * math.asinh(e) + e * math.sqrt(e * e + 1) / 8
    lo, hi = 0.0, 50.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if h(m) < 0 else (lo, m)
    return 0.5 * (lo + hi)


def k_of_c(c):
    return (c - 7 * math.log(2) - 19 / 4) / 8


C183 = {0.01: (0.4922912683132, 9.1e-13, (0.0, 1.0)), 0.1: (6.15078139003, 6.8e-12, (5.62341, 7.49894))}
FLOORS = (1e-6, 1e-8, 1e-10, 1e-12, 1e-14)
START = {0.01: 0.40, 0.1: 5.0}
GRID = {
    0.01: [0.30, 0.40, 0.45, 0.48, 0.49, 0.4922912683132381, 0.50, 0.52, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20],
    0.1: [3, 4, 5, 6, 6.15078139003, 6.5, 7, 8, 9, 9.3, 10, 11, 12, 13, 14],
}
SMALLK = {0.01: [-0.50, -0.30, -0.25, -0.20, -0.17, -0.15, -0.10, 0.0, 0.3], 0.005: [-0.50, -0.30, -0.25, -0.20, -0.17, -0.15, -0.10, 0.0, 0.3]}


def controls():
    ok = True

    def chk(name, passed, msg):
        nonlocal ok
        ok &= passed
        say(f"[{'PASS' if passed else 'FAIL'}] {name}: {msg}")

    say("controls")
    res, parts = {}, []
    for fi, (c183, w183, (a, b)) in C183.items():
        r = crate("bisect", ["--fi", repr(fi), "--c", f"{a!r},{b!r}"])[0]
        res[fi] = r["lo"]
        parts.append(f"F_inf={fi:g}: crate bisect {r['lo']:.13g} ({r['iters']} iterations, width {r['hi'] - r['lo']:.1e}) vs #183 {c183:.13g} (width {w183:.1e}), "
                     f"difference {r['lo'] - c183:+.1e}")
    chk("K1 reproduction", all(abs(res[fi] - C183[fi][0]) <= C183[fi][1] for fi in C183), "; ".join(parts))
    parts, good = [], True
    for fi, (c183, w183, _) in C183.items():
        try:
            lo, hi, vlo, vhi = bisect_floor(fi, 1e-6, START[fi])
        except RuntimeError as e:
            good = False
            parts.append(f"F_inf={fi:g}: {e}")
            continue
        d = lo - c183
        good &= abs(d) <= w183 + 1e-12 * (1 + c183) and vlo["label"] == "S" and vhi["label"] == "FLOOR"
        parts.append(f"F_inf={fi:g}: walk bisection at floor 1e-6, R 1e-12: C* = {lo:.13g}, difference {d:+.1e}, ends {vlo['label']}|{vhi['label']}")
    say(f"[NOTE] K1b (rule written before the run: walk-route C* within #183's bracket width plus 1e-12(1+C)): {'met' if good else 'NOT MET'}: " + "; ".join(parts))
    parts, good = [], True
    for fi, (c183, w183, _) in C183.items():
        try:
            cs_ = []
            for rs in (1e-11, 1e-12, 1e-13, 1e-14, 1e-15):
                lo = START[fi]
                hi = lo * 1.1
                while is_s(classify(fi, hi, 1e-6, rs=rs)):
                    lo, hi = hi, hi * 1.15
                while hi - lo > 1e-13 * (1 + hi):
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if is_s(classify(fi, mid, 1e-6, rs=rs)) else (lo, mid)
                cs_.append(lo)
        except RuntimeError as e:
            good = False
            parts.append(f"F_inf={fi:g}: {e}")
            continue
        spread = max(cs_) - min(cs_)
        d = cs_[1] - c183
        good &= abs(d) <= spread
        parts.append(f"F_inf={fi:g}: C* at R = 1e-11 ... 1e-15: {', '.join(f'{x:.11f}' for x in cs_)}; spread {spread:.1e}; R = 1e-12 minus #183 {d:+.1e}")
    chk("K1c walk route to its own resolution", good, "walk-route C* at floor 1e-6 within its spread over R of #183's C*: " + "; ".join(parts))
    K = -0.5
    c = 8 * K + 7 * math.log(2) + 19 / 4
    e0, rows, rel = h_root(K), [], []
    for fi in (0.02, 0.01, 0.005):
        v = classify(fi, c * fi, 1e-6)
        rel.append(abs(v["eta"] - e0) / e0 if v["label"] == "S" else float("nan"))
        rows.append(f"{fi:g}: {v['eta']:.8f} ({rel[-1]:.2e})" if v["label"] == "S" else f"{fi:g}: {v['label']}")
    ratios = [rel[0] / rel[1], rel[1] / rel[2]]
    chk("K2 planted closed form", rel[2] <= 1e-4 and all(3 <= q <= 5 for q in ratios),
        f"K = {K}, root of h = {e0:.8f}; eta* (relative difference) at F_inf {', '.join(rows)}; ratios per halving {ratios[0]:.2f}, {ratios[1]:.2f}")
    fi, C = 0.01, 0.30
    vs = [classify(fi, C, f) for f in FLOORS[:4]]
    spread = max(abs(v["eta"] - vs[0]["eta"]) / vs[0]["eta"] for v in vs if v["eta"] is not None) if all(v["label"] == "S" for v in vs) else float("nan")
    chk("K3 floor invariance", all(v["label"] == "S" for v in vs) and spread <= 1e-7,
        f"F_inf = {fi}, C = {C}: labels {[v['label'] for v in vs]}, eta* {[f'{v['eta']:.10g}' if v['eta'] else None for v in vs]}, spread {spread:.1e}")
    return ok


def step1():
    if not controls():
        say("A control failed: stopping before the tables.")
        return 1
    say()
    say("C*(floor): the transition between a Singular stop above the floor and an End at the floor, relative width 1e-12")
    say(f"  {'F_inf':>6} {'floor':>7} {'R':>7} {'C*':>16} {'c*':>10} {'stop end':>34} {'FLOOR end p0':>13} {'dc*/dln(1/floor)':>17}")
    cs = {}
    for fi in (0.01, 0.1):
        prev = None
        for f in FLOORS:
            lo, hi, vlo, vhi = bisect_floor(fi, f, START[fi] if prev is None else prev)
            slope = "" if prev is None else f"{(lo / fi - cs[(fi, last)] / fi) / math.log(last / f):17.4f}"
            say(f"  {fi:6g} {f:7.0e} {rstop_for(f):7.0e} {lo:16.10f} {lo / fi:10.4f} {end_text(vlo):>34} {vhi['p']:13.5e} {slope}")
            cs[(fi, f)] = lo
            prev, last = lo, f
    say()
    say("eta*(c) at the walk's own F->0 end (floor 1e-14; rows below the transition at 1e-6 are above it in eta*)")
    say(f"  {'F_inf':>6} {'C':>16} {'c':>9} {'label':>6} {'R':>7} {'eta*':>13} {'ln eta*':>9} {'dln eta*/dC':>12}")
    mono = True
    for fi, cl in ((0.01, GRID[0.01]), (0.1, GRID[0.1])):
        prev = None
        for C in cl:
            v = classify(fi, C, 1e-14, rs=1e-12)
            if v["label"] == "S":
                le = math.log(v["eta"])
                sl = "" if prev is None else f"{(le - prev[1]) / (C - prev[0]):12.3f}"
                mono &= prev is None or le < prev[1]
                prev = (C, le)
                say(f"  {fi:6g} {C:16.12g} {C / fi:9.3f} {v['label']:>6} {v['rs']:7.0e} {v['eta']:13.6e} {le:9.4f} {sl}")
            else:
                say(f"  {fi:6g} {C:16.12g} {C / fi:9.3f} {v['label']:>6} {v['rs']:7.0e} {end_text(v)}")
    say()
    say("small K (c = 8K + 7 ln 2 + 19/4), eta* against the root of h; F_inf -> 0 limit of the flow is the root only while the two agree")
    say(f"  {'K':>6} {'c':>8} {'root of h':>10} " + " ".join(f"eta* at F_inf={f:<6g}" for f in (0.01, 0.005)))
    for K in SMALLK[0.01]:
        c = 8 * K + 7 * math.log(2) + 19 / 4
        cells = []
        for fi in (0.01, 0.005):
            v = classify(fi, c * fi, 1e-14, rs=1e-12)
            cells.append(f"{v['eta']:.8f}" if v["label"] == "S" else v["label"])
        r = f"{h_root(K):10.6f}" if K < 0 else f"{'none':>10}"
        say(f"  {K:6.2f} {c:8.4f} {r} " + " ".join(f"{x:>20}" for x in cells))
    say()
    inc = {fi: all(cs[(fi, a)] < cs[(fi, b)] for a, b in zip(FLOORS, FLOORS[1:])) for fi in (0.01, 0.1)}
    R = {fi: cs[(fi, 1e-10)] / cs[(fi, 1e-6)] for fi in (0.01, 0.1)}
    a_ = all(R[fi] - 1 <= 1e-3 for fi in R)
    b_ = all(inc.values()) and all(R[fi] - 1 >= 0.1 for fi in R) and mono
    say(f"R = C*(1e-10)/C*(1e-6): {R[0.01]:.4f} (F_inf 0.01), {R[0.1]:.4f} (F_inf 0.1); C* increasing with falling floor: {inc}; eta* monotone in the table: {mono}")
    say(f"DECISION: {'(a) c* is a property of the flow' if a_ else '(b) C* moves with the floor' if b_ else '(c) neither'}")
    say(f"{NCALLS} offgrid calls, {time.time() - T0:.0f} s")
    return 0


# ---------------------------------------------------------------------------------------------------------------------
# prediction: the F_inf -> 0 law of eta*(c) and its first-order correction
# ---------------------------------------------------------------------------------------------------------------------
try:
    import mpmath
    mpmath.mp.dps = 25
except ImportError:
    pass
LAM = 1.5 if MUT == "split-coeff" else 1.0
NU = 1.21 if MUT == "n6-scale" else 1.0
FI_LIST = (0.05, 0.02, 0.01, 0.005, 0.0025, 0.00125)
FLOORS_R = tuple(float(x) for x in OPTS.get("floors", "1e-5,1e-6,1e-7").split(","))
PLANT_F = 0.5
KS_T4 = (-0.50, -0.30, -0.25, -0.20, -0.17, -0.15, -0.10, 0.0, 0.3)
TOL_C = 0.02
TOL_ROW_REL = 0.10
TOL_SLOPE = 0.05
TOL_MAP = 1e-3
C_OF_K = lambda K: 8 * K + 7 * math.log(2) + 19 / 4


def mpm():
    import mpmath as mp
    return mp


def gf(e):
    return (e * e + 1) * (e * e + 2)


def gpf(e):
    return 4 * e**3 + 6 * e


def hf(K, e):
    mp = mpm()
    return K + mp.mpf(7) / 8 * mp.asinh(e) + e * mp.sqrt(e * e + 1) / 8


def hpf(e):
    mp = mpm()
    s = mp.sqrt(e * e + 1)
    return mp.mpf(7) / (8 * s) + (s + e * e / s) / 8


def kf(e, lam=1.0):
    mp = mpm()
    s = mp.sqrt(e * e + 1)
    return e * gf(e) / (4 * lam * s) - mp.mpf(7) / 8 * mp.asinh(e) - e * s / 8


def kpf(e, lam=1.0):
    mp = mpm()
    s = mp.sqrt(e * e + 1)
    return ((gf(e) + e * gpf(e)) / s - e * e * gf(e) / s**3) / (4 * lam) - mp.mpf(7) / (8 * s) - (s + e * e / s) / 8


def eta_tan(lam=1.0):
    mp = mpm()
    return mp.sqrt((-3 + mp.sqrt(9 + 8 * mp.mpf(lam))) / 4)


def bisect_mp(f, a, b, n=130, log=False):
    mp = mpm()
    a, b = mp.mpf(a), mp.mpf(b)
    fa = f(a)
    for _ in range(n):
        m = mp.sqrt(a * b) if log else (a + b) / 2
        fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return mp.sqrt(a * b) if log else (a + b) / 2


def eta_b_of(K, lam=1.0):
    return bisect_mp(lambda e: kf(e, lam) - K, eta_tan(lam), 60)


def eta_a_of(eb, lam=1.0):
    mp = mpm()
    return bisect_mp(lambda e: mp.log(e / eb) - (gf(e) - gf(eb)) / (2 * lam), mp.mpf("1e-300"), eta_tan(lam), n=400, log=True)


def root_h(K):
    return bisect_mp(lambda e: hf(K, e), "1e-300", 60, n=400, log=True)


def law(K, lam=1.0):
    """F_inf -> 0 limit of the F->0 end for the closed-form constant K: (eta*, branch, eta_b, eta_a, K')."""
    mp = mpm()
    K = mp.mpf(K)
    kmin = kf(eta_tan(lam), lam)
    if K < kmin:
        return dict(eta=root_h(K), branch="closed", eb=None, ea=None, Kp=K)
    eb = eta_b_of(K, lam)
    ea = eta_a_of(eb, lam)
    Kp = kf(ea, lam)
    return dict(eta=root_h(Kp), branch="log", eb=eb, ea=ea, Kp=Kp)


def eta_pred(c, lam=1.0):
    mp = mpm()
    return law((mp.mpf(c) - 7 * mp.log(2) - mp.mpf(19) / 4) / 8, lam)["eta"]


def c_pred(f, lam=LAM):
    mp = mpm()
    lf = mp.log(mp.mpf(f))
    return bisect_mp(lambda c: lf - mp.log(eta_pred(c, lam)), -10, 160, n=90)


def u_inner(Phi, e):
    mp = mpm()
    return mp.sqrt(max(4 * Phi**2 - (e * e + 2) ** 2, 0) / max(2 * Phi - gf(e), mp.mpf("1e-40"))) / e


def amp_A(c, nu=NU):
    """relative first-order correction A with eta*(c; F_inf) = eta_pred(c) (1 + A F_inf): the outer log-branch term w = -sqrt(mu/s).

    The zeroth-order log branch has P = eta F' = 1, Phi = g(eta_b)/2 + ln(eta/eta_b). Its first-order change is dP/deta = -eps u(eta),
    u = (1/eta) sqrt((4 Phi^2 - (eta^2+2)^2) / (2 Phi - g)), with eps = p_b = 2 F_b / g(eta_b), F_b = F_inf exp(-int_{eta_b}^inf d eta / (2 chi)).
    The return point moves to Delta eta = -(2 dPhi - g dP) / (2/eta - g') and K' = k(eta_return) moves by k' Delta eta."""
    mp = mpm()
    K = (mp.mpf(c) - 7 * mp.log(2) - mp.mpf(19) / 4) / 8
    lw = law(K)
    if lw["branch"] != "log":
        return mp.mpf(0)
    eb, ea = lw["eb"], lw["ea"]
    Phi0 = lambda e: gf(eb) / 2 + mp.log(e / eb)
    u = lambda e: u_inner(Phi0(e), e)
    mid = (ea + eb) / 2
    Iq = mp.quad(u, [ea, mid, eb])
    df = -mp.quad(lambda e: u(e) * mp.log(e / ea), [ea, mid, eb])
    deta = -(2 * df - gf(ea) * Iq) / (2 / ea - gpf(ea))
    dKp = kpf(ea) * deta
    es = lw["eta"]
    dln = -1 / (es * hpf(es))
    chi = lambda e: mp.sqrt(e * e + 1) * hf(K, e)
    phib = mp.exp(-mp.quad(lambda e: 1 / (2 * chi(e)), [eb, 2 * eb, 10, mp.inf]))
    eps_over_F = 2 * phib / gf(eb)
    return dln * dKp * eps_over_F * mp.sqrt(mp.mpf(nu))


def slope_c(f):
    """a1: c* = c_pred(f) + a1 F_inf + O(F_inf^2)."""
    mp = mpm()
    c0 = c_pred(f)
    d = mp.mpf("1e-3")
    dln = (mp.log(eta_pred(c0 + d, LAM)) - mp.log(eta_pred(c0 - d, LAM))) / (2 * d)
    return c0, -amp_A(c0) / dln, dln


def algebra_checks():
    """K7: the symbolic steps of the inner analysis against det_classify.conical_N, and the two routes to k_min."""
    import sympy as sp
    sys.path.insert(0, HERE)
    import det_classify as dc
    F0, F1, F2, eta = dc.F0_, dc.F1_, dc.F2_, dc.ETA
    w, p, t, ws, ss = sp.symbols("w p t ws ss")
    N = sp.expand(dc.conical_N())
    Nt = sp.Poly(sp.expand(N.subs({F0: t * F0, F1: t * F1, F2: t * F2}, simultaneous=True)), t)
    N4, N6 = Nt.coeff_monomial(t**4), Nt.coeff_monomial(t**6)
    rows = {}
    rows["N has only parts of degree 4 and 6"] = set(m[0] for m in Nt.monoms()) == {4, 6}
    rD = -F1 / eta
    g = (eta**2 + 1) * (eta**2 + 2)
    Q0 = g * F1**2 - 2 * F0 * F1 / eta
    s = -Q0 / (2 * F0 * (eta**2 + 1))
    rows["N4(r_D + w) = -2 F eta^2 (eta^2+1) w^2 (w - s)"] = sp.simplify(N4.subs(F2, rD + w) - (-2 * F0 * eta**2 * (eta**2 + 1) * w**2 * (w - s))) == 0
    mu = -N6.subs(F2, rD) / (2 * F0 * eta**2 * (eta**2 + 1))
    hand = F1**4 * (2 * F0 - F1 * eta**3 - 2 * F1 * eta) * (2 * F0 + F1 * eta**3 + 2 * F1 * eta) / (2 * F0 * eta**2 * (eta**2 + 1))
    rows["mu = -N6(r_D)/(2 F eta^2 (eta^2+1)) has the printed form"] = sp.simplify(mu - hand) == 0
    Nw = sp.expand(N.subs({F0: t * F0, F1: t * F1, F2: rD * t + t**2 * w}, simultaneous=True))
    lead = sp.Poly(Nw, t).coeff_monomial(t**6)
    want = 2 * F0 * eta**2 * (eta**2 + 1) * s * w**2 + N6.subs(F2, rD)
    rows["weight 6 of N at F'' = r_D + t^2 w, F -> tF: 2 F eta^2 (eta^2+1) s w^2 + N6(r_D), and weights below 6 vanish"] = (
        sp.simplify(lead - want) == 0 and all(sp.Poly(Nw, t).coeff_monomial(t**j) == 0 for j in range(0, 6)))
    logb = sp.simplify(Q0.subs(F1, p / eta) - p * (g * p - 2 * F0) / eta**2)
    rows["s = 0 on the log branch F' = p/eta iff F = g p / 2"] = logb == 0
    Kc = sp.Symbol("K")
    chi = sp.sqrt(eta**2 + 1) * (Kc + sp.Rational(7, 8) * sp.asinh(eta) + eta * sp.sqrt(eta**2 + 1) / 8)
    Ff = sp.Function("Ff")(eta)
    Fp = Ff / (2 * chi)
    Fpp = sp.diff(Fp, eta).subs(sp.Derivative(Ff, eta), Fp)
    qfac = (g * Fp**2 + 2 * Ff * ((eta**2 + 1) * Fpp + eta * Fp)) / Ff**2
    pts = [(sp.Rational(3, 10), sp.Rational(-1, 5)), (sp.Rational(17, 10), sp.Rational(2, 5)), (sp.Rational(1, 20), sp.Rational(-1, 100)),
           (sp.Rational(31, 10), 2), (sp.Rational(9, 10), sp.Rational(-17, 100))]
    rows["F'/F = 1/(2 chi), chi = sqrt(eta^2+1) h, kills the second factor of N4 (5 points, 30 digits)"] = all(
        abs(sp.N(qfac.subs({eta: e_, Kc: k_}), 30)) < 1e-25 for e_, k_ in pts)
    mp = mpm()
    e0 = mp.mpf(4) / 5
    K0 = kf(e0, LAM)
    F1q = 1 / (2 * mp.sqrt(e0 * e0 + 1) * hf(K0, e0))
    sq = -(gf(e0) * F1q**2 - 2 * F1q / e0) / (2 * (e0 * e0 + 1))
    rows["the prediction's coincidence K = k(eta) makes s = 0 on the Q-branch (F = 1, F' = 1/(2 chi))"] = abs(sq) < mp.mpf("1e-20")
    e1_, Ph = sp.Rational(7, 10), sp.Rational(5, 2)
    mus = sp.simplify((mu / s).subs({F0: Ph, F1: 1 / e1_, eta: e1_}))
    uc = mp.sqrt(mp.mpf(NU)) * u_inner(mp.mpf(5) / 2, mp.mpf(7) / 10)
    rows["the amplitude integrand: u^2 = eta^2 mu/s at P = 1 (sympy mu, s from N)"] = abs(uc**2 - mp.mpf(sp.N(e1_**2 * mus, 30))) < mp.mpf("1e-20")
    e1 = mp.findroot(lambda e: kpf(e), 0.53)
    e2 = eta_tan()
    rows["eta_tan: the root of k' and of F' = 0 agree to 1e-20"] = abs(e1 - e2) < mp.mpf("1e-20")
    rows["k' equals the numerical derivative of k at three points"] = all(abs(kpf(mp.mpf(x)) - mp.diff(kf, mp.mpf(x))) < mp.mpf("1e-15") for x in ("0.2", "0.7", "1.9"))
    return rows, e2, kf(e2), 8 * kf(e2) + 7 * mp.log(2) + mp.mpf(19) / 4


def predict():
    mp = mpm()
    ok = True
    rows, et, kmin, ct = algebra_checks()
    say("K7 symbolic and numerical checks of the inner analysis (lambda = 1, no mutation applied)")
    for name, v in rows.items():
        say(f"  [{'PASS' if v else 'FAIL'}] {name}")
        ok &= bool(v)
    say(f"eta_tan = {mp.nstr(et, 17)}, k_min = {mp.nstr(kmin, 17)}, c_t = 8 k_min + 7 ln 2 + 19/4 = {mp.nstr(ct, 17)}")
    say()
    say(f"prediction (lambda = {LAM:g}, nu = {NU:g}): c*(F_inf; f) = c_pred(f) + a1(f) F_inf + O(F_inf^2), eta*(c = c_pred) = f")
    say(f"  {'f':>7} {'c_pred':>12} {'K':>10} {'eta_b':>9} {'eta_a':>12} {'a1':>10} {'dln eta/dc':>11} {'row tolerance at F_inf = 0.05':>30}")
    for f in sorted(set(FLOORS_R) | {1e-4, 1e-8}, reverse=True):
        c0, a1, dln = slope_c(f)
        K = (c0 - 7 * mp.log(2) - mp.mpf(19) / 4) / 8
        lw = law(K, LAM)
        say(f"  {f:7.0e} {mp.nstr(c0, 11):>12} {mp.nstr(K, 7):>10} {mp.nstr(lw['eb'], 6):>9} {mp.nstr(lw['ea'], 6):>12} {mp.nstr(a1, 7):>10} {mp.nstr(dln, 6):>11} "
            f"{mp.nstr(TOL_C + TOL_ROW_REL * a1 * 0.05, 4):>30}")
    K0 = -(mp.mpf(7) / 8 * mp.asinh(mp.mpf(PLANT_F)) + PLANT_F * mp.sqrt(PLANT_F**2 + 1) / 8)
    say(f"planted closed form: f = {PLANT_F}, K = {mp.nstr(K0, 12)} (below k_min), c = {mp.nstr(8 * K0 + 7 * mp.log(2) + mp.mpf(19) / 4, 12)}, "
        f"c_pred from the code {mp.nstr(c_pred(PLANT_F), 12)}")
    say("map eta*(K), the F_inf -> 0 limit of the F->0 end (closed: root of h(K); log: second coincidence)")
    say(f"  {'K':>6} {'c':>8} {'branch':>6} {'eta_b':>9} {'eta_a':>9} {'K prime':>10} {'eta*':>12} {'root of h(K)':>13}")
    for K in KS_T4 + (1.0, 3.0):
        lw = law(K, LAM)
        rh = f"{mp.nstr(root_h(K), 7):>13}" if K < 0 else f"{'none':>13}"
        say(f"  {K:6.2f} {C_OF_K(K):8.4f} {lw['branch']:>6} " + (f"{mp.nstr(lw['eb'], 5):>9} {mp.nstr(lw['ea'], 5):>9} " if lw["eb"] is not None else f"{'':>9} {'':>9} ")
            + f"{mp.nstr(lw['Kp'], 6):>10} {mp.nstr(lw['eta'], 8):>12} {rh}")
    say(f"{time.time() - T0:.0f} s")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------------
# the bisection on eta*(c) = f
# ---------------------------------------------------------------------------------------------------------------------
STEPS = None


def observe(fi, c, f):
    v = classify(fi, c * fi, 1e-3 * f, rs=min(1e-12, 1e-5 * f))
    if STEPS:
        STEPS.write(f"F_inf {fi:g} f {f:g} c {c!r} {end_text(v)}\n")
        STEPS.flush()
    return v


def above(v, f):
    lab = v["label"]
    if lab == "S":
        r = v["eta"] > f
    elif lab == "FLOOR":
        r = False
    elif lab == "INNER" and v["x"] <= f:
        r = False
    else:
        raise RuntimeError(f"label {lab} at x = {v.get('x')} (f = {f:g}): neither an F->0 end nor a regular flow below f")
    return (not r) if MUT == "swap" else r


def bisect_c(obs, f, lo, hi, rel=1e-8):
    vlo, vhi = obs(lo), obs(hi)
    if not above(vlo, f) or above(vhi, f):
        raise RuntimeError(f"bracket [{lo:.6g}, {hi:.6g}] at f = {f:g} does not straddle c*: above {above(vlo, f)}, {above(vhi, f)}")
    while hi - lo > rel * (1 + abs(hi)):
        mid = 0.5 * (lo + hi)
        v = obs(mid)
        if above(v, f):
            lo, vlo = mid, v
        else:
            hi, vhi = mid, v
    return lo, hi, vlo, vhi


def quad_extrap(F, y):
    import numpy as np
    b, a, y0 = np.polyfit(F, y, 2)
    return float(y0), float(a), float(b)


def check_K4(chk):
    fi, f = 0.0025, 1e-6
    c0 = float(c_pred(f))
    cs = [c0 - 2 + 0.5 * i for i in range(0, 25)]
    vs = [observe(fi, c, f) for c in cs]
    etas = [v["eta"] for v in vs if v["label"] == "S"]
    first_non_s = next((i for i, v in enumerate(vs) if v["label"] != "S"), len(vs))
    mono = all(a > b for a, b in zip(etas, etas[1:])) and all(v["label"] != "S" for v in vs[first_non_s:])
    span = f"eta* {etas[0]:.3e} ... {etas[-1]:.3e}" if etas else "no S end, labels " + str(sorted(set(v["label"] for v in vs)))
    chk("K4 monotone scan", mono and len(etas) >= 8 and etas[0] > f > etas[-1],
        f"F_inf = {fi}, c from {cs[0]:.1f} to {cs[-1]:.1f} in steps of 0.5: {len(etas)} S ends, {span}, strictly falling, "
        f"labels after the first non-S: {sorted(set(v['label'] for v in vs[first_non_s:]))}")


def check_K5(chk):
    c0, f = 47.3, 1e-6

    def planted(fi, c, f_):
        x = f_ * math.exp(-(c - c0) / 3.6)
        if c > c0 + 12:
            return dict(label="INNER", x=0.3 * f_, eta=None)
        if x < 1e-3 * f_:
            return dict(label="FLOOR", eta=None)
        return dict(label="S", eta=x)

    try:
        lo, hi, _, _ = bisect_c(lambda c: planted(0.01, c, f), f, c0 - 5, c0 + 30, rel=1e-8)
        good = lo <= c0 <= hi and hi - lo <= 1e-8 * (1 + hi)
        chk("K5 planted driver", good, f"synthetic eta*(c) = f exp(-(c - {c0})/3.6) with INNER x = 0.3 f above c0 + 12: bisect_c brackets c0 = {c0}: [{lo:.9f}, {hi:.9f}]")
    except RuntimeError as e:
        chk("K5 planted driver", False, str(e))


def check_K7(chk):
    rows, et, kmin, ct = algebra_checks()
    chk("K7 inner-analysis algebra", all(rows.values()), "; ".join(f"{'ok' if v else 'FAILED'}: {k}" for k, v in rows.items()))


def controls_all(which):
    ok = True

    def chk(name, passed, msg):
        nonlocal ok
        ok &= bool(passed)
        say(f"[{'PASS' if passed else 'FAIL'}] {name}: {msg}")

    if set(which) & {"K1", "K1c", "K2", "K3"}:
        ok &= controls()
    for name, fn in (("K4", check_K4), ("K5", check_K5), ("K7", check_K7)):
        if name in which:
            try:
                fn(chk)
            except RuntimeError as e:
                chk(name, False, str(e))
    return ok


def record():
    mp = mpm()
    allok = True
    csv = ["kind,F_inf,f,C_star,c_star,eta_end,prediction,a1,diff,tolerance,pass"]
    pending = []

    def run_floor(f, planted):
        nonlocal allok
        if planted:
            K0 = -(7 / 8 * math.asinh(f) + f * math.sqrt(f * f + 1) / 8)
            cp, a1 = C_OF_K(K0), 0.0
        else:
            c0, a1, _ = slope_c(f)
            cp, a1 = float(c0), float(a1)
        label = "planted closed form" if planted else "record"
        say()
        say(f"{label}: f = {f:g}, c_pred = {cp:.9f}" + ("" if planted else f", a1 = {a1:.6f} (prediction c_pred + a1 F_inf)"))
        say(f"  {'F_inf':>8} {'C*':>16} {'c*':>14} {'eta* at lo':>13} {'prediction':>13} {'difference':>11} {'tolerance':>10}  rows")
        Fs, cs, rowok = [], [], True
        for fi in FI_LIST:
            lo, hi, vlo, vhi = bisect_c(lambda c: observe(fi, c, f), f, cp - 2, cp + 14)
            cst = 0.5 * (lo + hi)
            pred = cp + a1 * fi
            tol = TOL_C + TOL_ROW_REL * abs(a1 * fi)
            d = cst - pred
            good = abs(d) <= tol
            rowok &= good
            Fs.append(fi)
            cs.append(cst)
            say(f"  {fi:8g} {cst * fi:16.10f} {cst:14.9f} {vlo['eta']:13.6e} {pred:13.6f} {d:+11.5f} {tol:10.5f}  {'ok' if good else 'FAIL'}")
            csv.append(f"{'planted' if planted else 'record'},{fi:g},{f:g},{cst * fi:.12f},{cst:.10f},{vlo['eta']:.8e},{pred:.8f},{a1:.8f},{d:+.8f},{tol:.8f},{good}")
        c0f, a_f, b_f = quad_extrap(Fs[-3:], cs[-3:])
        p1 = abs(c0f - cp) <= TOL_C
        say(f"  quadratic through the three smallest F_inf: c0 = {c0f:.6f}, a = {a_f:.4f}, b = {b_f:.2f}")
        say(f"  [{'PASS' if p1 else 'FAIL'}] {'P0' if planted else 'P1'} limit: |c0 - c_pred| = {abs(c0f - cp):.5f} <= {TOL_C}")
        allok &= p1
        if not planted:
            p2 = abs(a_f - a1) <= TOL_SLOPE * abs(a1)
            say(f"  [{'PASS' if p2 else 'FAIL'}] P2 slope: |a - a1| / a1 = {abs(a_f - a1) / abs(a1):.4f} <= {TOL_SLOPE}")
            allok &= p2
        say(f"  [{'PASS' if rowok else 'FAIL'}] {'P0' if planted else 'P3'} rows: every difference within its tolerance")
        allok &= rowok
        return Fs, cs

    run_floor(PLANT_F, True)
    for f in FLOORS_R:
        run_floor(f, False)
    say()
    say("T4 the map eta*(K) at F_inf -> 0 (conjecture): quadratic extrapolation through F_inf = 0.005, 0.0025, 0.00125, relative tolerance "
        f"{TOL_MAP:g}")
    say(f"  {'K':>6} {'c':>8} {'branch':>6} {'eta* at 0.005':>14} {'at 0.0025':>12} {'at 0.00125':>12} {'extrapolated':>13} {'theory':>12} {'rel diff':>9}")
    t4ok = True
    for K in KS_T4:
        c = C_OF_K(K)
        vals = []
        for fi in (0.005, 0.0025, 0.00125):
            v = classify(fi, c * fi, 1e-14, rs=1e-12)
            if v["label"] != "S":
                raise RuntimeError(f"T4 K = {K}, F_inf = {fi}: {end_text(v)}")
            vals.append(v["eta"])
        e0, _, _ = quad_extrap([0.005, 0.0025, 0.00125], vals)
        lw = law(K, LAM)
        th = float(lw["eta"])
        rel = abs(e0 - th) / th
        t4ok &= rel <= TOL_MAP
        say(f"  {K:6.2f} {c:8.4f} {lw['branch']:>6} {vals[0]:14.8f} {vals[1]:12.8f} {vals[2]:12.8f} {e0:13.8f} {th:12.8f} {rel:9.2e}  {'ok' if rel <= TOL_MAP else 'FAIL'}")
        csv.append(f"map,{K},{c:.8f},,,{e0:.10e},{th:.10e},,{rel:.3e},{TOL_MAP},{rel <= TOL_MAP}")
    say(f"  [{'PASS' if t4ok else 'FAIL'}] T4 every extrapolated eta* within {TOL_MAP:g} of the theory")
    allok &= t4ok
    return allok, csv


if __name__ == "__main__":
    SUBS = ("step1", "predict", "controls", "record")
    if len(sys.argv) < 2 or sys.argv[1] not in SUBS:
        sys.exit(__doc__)
    sub = sys.argv[1]
    if MUT and MUT not in CRATE_MUT + ("eta-scale", "swap", "split-coeff", "n6-scale"):
        sys.exit(f"unknown mutation {MUT}")
    os.makedirs(RAW, exist_ok=True)
    suffix = f"_mut_{MUT}" if MUT else ""
    if sub != "predict":
        LOG = open(os.path.join(RAW, f"{sub}_walks{suffix}.jsonl"), "w")
    csv_rows = None
    try:
        if sub == "step1":
            rc = step1()
        elif sub == "predict":
            rc = predict()
        elif sub == "controls":
            rc = 0 if controls_all(OPTS.get("checks", "K1,K1c,K2,K3,K4,K5,K7").split(",")) else 1
        else:
            STEPS = open(os.path.join(RAW, f"record_steps{suffix}.log"), "w")
            ok, csv_rows = record()
            rc = 0 if ok else 1
    except RuntimeError as e:
        say(f"ERROR: {e}")
        rc = 1
    say(f"exit {rc}; {NCALLS} offgrid calls, {time.time() - T0:.0f} s")
    if OUT:
        with open(OUT, "w") as fh:
            fh.write("\n".join(LINES) + "\n")
    if OPTS.get("csv") and csv_rows:
        with open(OPTS["csv"], "w") as fh:
            fh.write("\n".join(csv_rows) + "\n")
    sys.exit(rc)
