#!/usr/bin/env python3
"""#217's lifetime law at c = -1 along class R (c2 = 0) and along a family with c2 tuned (#250).

    evolve_classr.py check   [--only=K1,K2,..] [--mutate=NAME]    reproduction, c2 functional, planted series and classifier (K-series); exit 1 when one fails
    evolve_classr.py c2      --out=DIR                             c2 of classes R and L from the linear solver (slice functional), h = 0.01, 0.005, 0.0025
    evolve_classr.py scanR   --h=H --out=DIR [--extras]            family R: member + A x pulse on the + ray, A on the grid, diagonal Y to t = 30
    evolve_classr.py tuned   --h=H --out=DIR                       family T: member + A x pulse on the - ray, bisection of the fate, series, own response
    evolve_classr.py analyze --raw=DIR [--mutate=NAME]             the pass rules G0 to G6 on the stored runs; exit 1 when one is not met

Imports evolve.py, evolve_potential.py, linear.py and horizon_sector.py unchanged. The design is the opening section of evolve_classr.md.
The mutation names of evolve.py (vterm_sign, time_unit, pstar_off) and of horizon_sector.py (fn_aT, fn_dirU, fn_b) act through those modules.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import evolve as ev  # noqa: E402
import evolve_potential as ep  # noqa: E402
import horizon_sector as hs  # noqa: E402
import linear as lin  # noqa: E402

SQ2 = math.sqrt(2.0)
C = -1.0
RHO_C = 1.0
KAPPA = 2.0 / math.pi
MUT = None
MUTATIONS = {      # name: the checks that must fire in `check`, declared in evolve_classr.md before their runs
    "vterm_sign": ["K1"],
    "fn_aT": ["K2", "K3"], "fn_dirU": ["K2", "K3"], "fn_b": ["K3"],
    "pstar_off": ["K4"], "time_unit": ["K4", "K5"],
    "cls_fate_flip": ["K6"], "cls_blind": ["K7"],
}
CR = dict(
    Y0=2e-5, tmin_T=7.0, Y_L=2e-3, tmin_R=8.0, t_ref=12.0, tend=30.0, X=24.0, bracket=1e-4, bisect_tol=1e-14,
    qs=list(np.arange(0.75, 2.75 + 1e-9, 0.125)),
    rel_windows=[(5e-3, 1e-1), (1e-2, 1e-1), (5e-3, 5e-2), (1e-2, 5e-2), (5e-3, 2.5e-2)],
    grid=[-1e-3, -3e-4, -1e-4, -3e-5, -1e-5, 0.0, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3],
    extras=[-3e-3, 2e-3, 3e-3, 1e-2],
    H=(0.02, 0.01, 0.005, 0.0025), H_R=(0.01, 0.005, 0.0025), H_GATED=(0.005, 0.0025),
    c2_h=(0.01, 0.005, 0.0025), c2_p=(1.0, 2.0, 4.0), amp=1e-3,
    bar_c2R=1e-4, ratio_lo=3.5, ratio_hi=4.5, order_lo=1.75, order_hi=2.25, own_bar=0.05, slope_bar=0.05,
)
results = []
ONLY = None


def mut(name):
    return MUT == name


def check(cid, text, ok, detail=""):
    results.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def want(cid):
    return ONLY is None or cid in ONLY


# ----------------------------------------------------------------------------------------------------------------------
# readouts shared by the evolution and the planted cases
# ----------------------------------------------------------------------------------------------------------------------
def depart(t, Y, tmin, level):
    """First row with t >= tmin and |Y| >= level: dict(T, sign) or None."""
    t, Y = np.asarray(t, float), np.asarray(Y, float)
    m = np.isfinite(t) & np.isfinite(Y) & (t >= tmin) & (np.abs(Y) >= level)
    if not m.any():
        return None
    k = int(np.argmax(m))
    return dict(T=float(t[k]), sign=1 if Y[k] > 0 else -1)


def classify(rows):
    """rows: dicts with A, fate (0 = no departure to the cap), T, over the ordered grid. A divergent lifetime: a grid point without departure, or opposite fates of neighbours.
    Returns dict(divergent, reasons)."""
    rows = sorted(rows, key=lambda r: r["A"])
    fates = [(-r["fate"] if (mut("cls_fate_flip") and r["A"] < 0) else r["fate"]) for r in rows]
    reasons = []
    for r, f in zip(rows, fates):
        if f == 0:
            reasons.append(f"no departure at A = {r['A']:+.1e}")
    if not mut("cls_blind"):
        for k in range(len(rows) - 1):
            if fates[k] * fates[k + 1] == -1:
                reasons.append(f"fates {fates[k]:+d}, {fates[k + 1]:+d} between A = {rows[k]['A']:+.1e} and {rows[k + 1]['A']:+.1e}")
    return dict(divergent=bool(reasons), reasons=reasons)


# ----------------------------------------------------------------------------------------------------------------------
# c2 from the linear solver, with the slice functional of #248 (the body of horizon_sector.c2_from_slice with a = dr)
# ----------------------------------------------------------------------------------------------------------------------
def c2_run(name, h, P=6.0, amp=None):
    amp = CR["amp"] if amp is None else amp
    spec = dict(R=(amp, 3.0, 0.5)) if name == "R" else dict(L=(amp, 3.0, 0.5))
    b = lin.ep.Member(C).kappa * SQ2
    su = lin.mksetup(C, h, P, spec)
    U = lin.march_full(su.UL, su.UR, su.chart.par, su.chart.tab, su.hp, su.hs)
    ih = su.jh
    bb = b * (1.01 if hs.MUT == "fn_b" else 1.0)
    sl = {pj: hs.slice_V_derivative(U[0], int(round(pj / h)), ih, h) / (bb * math.exp(bb * pj)) / amp for pj in CR["c2_p"]}
    p = h * np.arange(su.Np + 1)
    c1, c2f, res = hs.horizon_fit(U[0, :, ih], np.exp(b * p))
    del U
    return dict(cls=name, h=h, slices={str(k): v for k, v in sl.items()}, fit_c2=c2f / amp, fit_res=res)


def cmd_c2(out):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "a") as f:
        for name in ("R", "L"):
            for h in CR["c2_h"]:
                t0 = time.time()
                r = c2_run(name, h)
                r["secs"] = round(time.time() - t0, 1)
                f.write(json.dumps(r) + "\n")
                f.flush()
                print(json.dumps(r), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# family R: member + A x pulse on the + ray; diagonal Y to t = 30
# ----------------------------------------------------------------------------------------------------------------------
def scanR_runner(h, X=None):
    X = X or CR["X"]
    mem = ep.Member(C)
    N = int(round(X / h))
    par, st = ev.params(mem), ev.Static(mem, RHO_C, N, h)

    def run(A):
        d = ev.member_rays(mem, RHO_C, N, h, pulse=dict(A=A, ray="+", **ev.CRIT["pulse"]) if A != 0.0 else None)
        r = ev.evolve_dep(d, par, st, Y0=1e9, stop=False, record=True, tend=CR["tend"])
        t, Y = r["rec"]["t"], r["rec"]["Y"]
        dp = depart(t, Y, CR["tmin_R"], CR["Y_L"])
        k12 = int(np.nanargmin(np.abs(t - CR["t_ref"])))
        fin = np.isfinite(Y) & np.isfinite(t)
        samples = {}
        for tt in range(2, 31, 2):
            k = int(np.nanargmin(np.abs(t - tt)))
            samples[str(tt)] = float(Y[k]) if np.isfinite(Y[k]) else None
        return dict(A=A, h=h, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"], Y12=float(Y[k12]),
                    t_last=float(t[fin][-1]) if fin.any() else None, Ys=samples, rows=r["rows"])
    return run


def cmd_scanR(h, out, extras):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    run = scanR_runner(h)
    grid = list(CR["grid"]) + (list(CR["extras"]) if extras else [])
    with open(out, "a") as f:
        for A in grid:
            t0 = time.time()
            r = run(A)
            r["secs"] = round(time.time() - t0, 1)
            r["extra"] = A in CR["extras"]
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"h={h} A={A:+.1e} fate={r['fate']:+d} T_L={r['T']} Y12={r['Y12']:+.3e} t_last={r['t_last']} {r['secs']} s", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# family T: member + A x pulse on the - ray; bisection of the fate, relative series, own response
# ----------------------------------------------------------------------------------------------------------------------
def tuned_runner(h, X=None, record=False, tend=None):
    X = X or CR["X"]
    mem = ep.Member(C)
    N = int(round(X / h))
    par, st = ev.params(mem), ev.Static(mem, RHO_C, N, h)

    def run(A):
        d = ev.member_rays(mem, RHO_C, N, h, pulse=dict(A=A, ray="-", **ev.CRIT["pulse"]))
        if record:
            r = ev.evolve_dep(d, par, st, Y0=1e9, stop=False, record=True, tend=tend)
            return r["rec"]["t"], r["rec"]["Y"]
        r = ev.evolve_dep(d, par, st, Y0=CR["Y0"], tmin=CR["tmin_T"])
        dp = r["dep"]
        return dict(A=A, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"])
    return run


def series_rel(run, ps, qs, sink=None):
    out = []
    for q in qs:
        for s in (-1, 1):
            r = run(ps + s * abs(ps) * 10.0 ** (-q))
            r.update(phase="series", side=s, e=float(q))
            if sink:
                sink(dict(r))
            out.append(r)
    return out


def fit_rel(rows, ps, orient=1):
    wins = [(a * abs(ps), b * abs(ps)) for a, b in CR["rel_windows"]]
    return ev.fit_set(rows, ps, orient, windows=wins)


def offset_fit(pts, ps):
    """Diagnostic: T = c_side + s ln(1/|A - ps - delta|), least squares over c_-, c_+, s, delta."""
    from scipy.optimize import least_squares
    use = [p for p in pts if p.get("T") is not None and p["T"] >= CR["tmin_T"] + 1.0 and 3e-3 * abs(ps) * (1 - 1e-6) <= abs(p["A"] - ps) <= 3e-1 * abs(ps) * (1 + 1e-6)]
    if len(use) < 8:
        return None
    A = np.array([p["A"] - ps for p in use])
    T = np.array([p["T"] for p in use])
    sd = np.array([p["side"] for p in use])
    sc = abs(ps)

    def res(x):
        cm, cp_, s, dl = x
        return np.where(sd < 0, cm, cp_) + s * np.log(1.0 / np.abs(A - dl * sc) * sc) - T
    sol = least_squares(res, [8.0, 8.0, 1.5, 0.0], x_scale=[1, 1, 1, 1e-3])
    dof = max(1, len(T) - 4)
    cov = np.linalg.inv(sol.jac.T @ sol.jac) * float(sol.fun @ sol.fun) / dof
    return dict(slope=float(sol.x[2]), se=float(math.sqrt(cov[2, 2])), delta=float(sol.x[3] * sc), n=len(T), rms=float(math.sqrt(float(sol.fun @ sol.fun) / len(T))))


def cmd_tuned(h, out):
    os.makedirs(out, exist_ok=True)
    sink = ev.Sink(os.path.join(out, "points.jsonl"))
    t0 = time.time()
    run = tuned_runner(h)
    summ = dict(c=C, h=h, X=CR["X"], rho_c=RHO_C, Y0=CR["Y0"], tmin=CR["tmin_T"], mutation=MUT, family="T")
    try:
        lo, hi, fl, k = ev.bisect(run, -CR["bracket"], CR["bracket"], CR["bisect_tol"], sink)
        ps = ev.pstar_of(lo, hi)
        summ.update(lo=lo, hi=hi, fate_lo=fl, bisect_runs=k, bisect_secs=round(time.time() - t0, 1))
        json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
        tt, YY = tuned_runner(h, record=True, tend=9.5)(0.5 * (lo + hi))
        m = np.isfinite(tt) & (tt >= 7.0) & (tt <= 9.0)
        summ["own_max_over_Y0"] = float(np.max(np.abs(YY[m])) / CR["Y0"])
        summ["own_series"] = {str(x): float(YY[int(np.nanargmin(np.abs(tt - x)))] / CR["Y0"]) for x in (1, 2, 3, 4, 5, 6, 7, 8, 9)}
        series_rel(run, 0.5 * (lo + hi), CR["qs"], sink)
        summ["status"] = "done"
    except Exception as e:
        import traceback
        traceback.print_exc()
        summ["status"] = "failed: " + repr(e)
    summ["secs"] = round(time.time() - t0, 1)
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)
    return summ["status"] == "done"


def cmd_tuned_part(h, out, part, nparts):
    """The series of family T split over processes (after the bisection has written summary.json): points qs[part::nparts]; part 0 also reads the own response."""
    s = json.load(open(os.path.join(out, "summary.json")))
    ps = ev.pstar_of(s["lo"], s["hi"])
    sink = ev.Sink(os.path.join(out, "points.jsonl"))
    run = tuned_runner(h)
    if part == 0:
        tt, YY = tuned_runner(h, record=True, tend=9.5)(0.5 * (s["lo"] + s["hi"]))
        m = np.isfinite(tt) & (tt >= 7.0) & (tt <= 9.0)
        own = dict(own_max_over_Y0=float(np.max(np.abs(YY[m])) / CR["Y0"]),
                   own_series={str(x): float(YY[int(np.nanargmin(np.abs(tt - x)))] / CR["Y0"]) for x in (1, 2, 3, 4, 5, 6, 7, 8, 9)})
        json.dump(own, open(os.path.join(out, "own.json"), "w"), indent=1)
    series_rel(run, 0.5 * (s["lo"] + s["hi"]), CR["qs"][part::nparts], sink)


def cmd_tuned_finish(out):
    s = json.load(open(os.path.join(out, "summary.json")))
    s.update(json.load(open(os.path.join(out, "own.json"))))
    s["status"] = "done"
    s["note"] = "series run on parts (tuned_part); the bisection and the summary are from the first process"
    json.dump(s, open(os.path.join(out, "summary.json"), "w"), indent=1)


# ----------------------------------------------------------------------------------------------------------------------
# planted cases
# ----------------------------------------------------------------------------------------------------------------------
def planted_T(slope, pstar, c_side, f_side, sigma, q, seed):
    """run(A) of a synthetic family T: fate = -side (orient 1), T = c_side + slope ln(|A*| / max(|A - A*|, f_side |A*|)) + noise, rounded to the row quantum q."""
    import struct

    def run(A):
        d = A - pstar
        side = -1 if d < 0 else 1
        key = struct.unpack("<Q", struct.pack("<d", A))[0]
        g = float(np.random.default_rng([key, seed]).normal()) * sigma
        T = c_side[side] + slope * math.log(abs(pstar) / max(abs(d), f_side[side] * abs(pstar), 1e-300)) + g
        return dict(A=A, fate=-side, T=round(T / q) * q)
    return run


def check_K4_K5():
    h = 0.005
    q = SQ2 * h
    n = 40
    cov = cp = ok_slope = rej = 0
    errs = []
    for sd in range(1, n + 1):
        rg = np.random.default_rng(1000 + sd)
        pstar = -3.65e-6 * float(rg.uniform(0.6, 1.4))
        f_side = {-1: float(rg.uniform(1.5e-3, 3e-3)), 1: float(rg.uniform(1.5e-3, 3e-3))}
        c_side = {-1: 9.0 + float(rg.uniform(-0.5, 0.5)), 1: 10.4 + float(rg.uniform(-0.5, 0.5))}
        orc = planted_T(1.0 / KAPPA, pstar, c_side, f_side, 0.01, q, sd)
        lo, hi, fl, k = ev.bisect(orc, -CR["bracket"], CR["bracket"], CR["bisect_tol"])
        ps = ev.pstar_of(lo, hi)
        rows = series_rel(orc, 0.5 * (lo + hi), CR["qs"])
        allf, prim, env = fit_rel(rows, ps)
        cp += abs(ps - pstar) <= 2 * CR["bisect_tol"]
        cov += bool(env[0] <= 1.0 / KAPPA <= env[1])
        ok_slope += abs(prim["slope"] * KAPPA - 1.0) <= 0.025
        errs.append(prim["slope"] * KAPPA - 1.0)
        orx = planted_T(1.0 / (SQ2 * KAPPA), pstar, c_side, f_side, 0.01, q, sd)
        lo, hi, fl, k = ev.bisect(orx, -CR["bracket"], CR["bracket"], CR["bisect_tol"])
        rows = series_rel(orx, 0.5 * (lo + hi), CR["qs"])
        allf, prim, env = fit_rel(rows, ev.pstar_of(lo, hi))
        rej += not (env[0] <= 1.0 / KAPPA <= env[1] and abs(prim["slope"] * KAPPA - 1.0) <= 0.05)
    check("K4", "planted family T (slope 1/kappa, floor, noise 0.01, row quantum sqrt2 h) through ev.bisect, series_rel, ev.fit_set with this note's windows: A* to 1e-12, primary slope within 2.5 % in >= 36 of 40, 1/kappa inside the fit spread in >= 36",
          cp == n and ok_slope >= 36 and cov >= 36, f"A* recovered {cp}/{n}, slope within 2.5 % {ok_slope}/{n}, inside spread {cov}/{n}, mean error {np.mean(errs):+.1e}, max {np.max(np.abs(errs)):.1e}")
    check("K5", "the same with the time unit scaled (slope 1/(sqrt2 kappa)) is rejected by the 5 % comparison and the spread", rej == n, f"rejected {rej}/{n}")


def synth_R(h, a0, a1, K, tail, tmax=30.0, tmin=None, level=None):
    """run(A) of a synthetic family R on the diagonal rows t_j = (2j+1) h / sqrt2: Y(t) = Y12(A) e^{kappa (t - 12)} + tail A e^{-0.05 (t - 8)} for t >= 8;
    Y12(A) = (h/0.005)^2 (a0 + a1 A) + K A^2."""
    tmin = CR["tmin_R"] if tmin is None else tmin
    level = CR["Y_L"] if level is None else level
    t = (2.0 * np.arange(int(tmax * SQ2 / (2 * h))) + 1.0) * h / SQ2

    def run(A):
        Y12 = (h / 0.005) ** 2 * (a0 + a1 * A) + K * A * A
        Y = Y12 * np.exp(KAPPA * (t - 12.0)) + tail * A * np.exp(-0.05 * (t - 8.0)) * (t >= 8.0)
        dp = depart(t, Y, tmin, level)
        return dict(A=A, h=h, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"], Y12=float(Y12))
    return run


def check_K6_K7():
    n = 40
    none_ok = 0
    div_ok = 0
    grow_ok = 0
    for sd in range(1, n + 1):
        rg = np.random.default_rng(2000 + sd)
        K = float(rg.uniform(3e4, 9e4))
        a0 = float(rg.uniform(2e-4, 8e-4))
        a1 = float(rg.uniform(-0.9, 0.9)) * 2.0 * math.sqrt(K * a0)
        for h in CR["H_GATED"]:
            rows = [synth_R(h, a0, a1, K, 0.15)(A) for A in CR["grid"]]
            none_ok += (not classify(rows)["divergent"]) / len(CR["H_GATED"])
        # a root inside the grid: s0 < 0 (a0 < 0), root at +sqrt(-a0 / K) (h = 0.005), a1 = 0 puts roots at +- that value
        a0n = -K * float(rg.uniform(4e-5, 9e-5)) ** 2
        for h in CR["H_GATED"]:
            rows = [synth_R(h, a0n, 0.0, K, 0.15)(A) for A in CR["grid"]]
            div_ok += classify(rows)["divergent"] / len(CR["H_GATED"])
        # the bisection finds the root and T grows (no cap on the time)
        Ar = math.sqrt(-a0n / K)
        long = synth_R(0.005, a0n, 0.0, K, 0.0, tmax=400.0)
        lo, hi, fl, k = ev.bisect(long, 0.0, 3e-4, 1e-14)
        Tn = long(0.5 * (lo + hi) + 1e-3 * Ar)["T"]
        Tf = long(0.5 * (lo + hi) + 1e-9 * Ar)["T"]
        grow_ok += (abs(0.5 * (lo + hi) - Ar) <= 1e-9 * Ar) and Tn is not None and Tf is not None and Tf - Tn >= 3.0
    check("K6", "planted family R without a root (Y12 = (h/0.005)^2 (a0 + a1 A) + K A^2, a0, K > 0, a1^2 < 4 K a0, tail 0.15 A) through the classifier on the gated grid and h = 0.005, 0.0025: none in 40 of 40 seeds",
          round(none_ok) == n, f"none in {none_ok:.0f}/{n}")
    check("K7", "planted family R with a root (a0 < 0): the classifier says divergent in 40 of 40, and ev.bisect finds the root (1e-9 relative) with T growing by >= 3 between |A - A_r| = 1e-3 and 1e-9 of A_r",
          round(div_ok) == n and grow_ok == n, f"divergent {div_ok:.0f}/{n}, root and growing T {grow_ok}/{n}")


# ----------------------------------------------------------------------------------------------------------------------
# reproduction checks
# ----------------------------------------------------------------------------------------------------------------------
def stored_217_pstar(h):
    """A*_h of c = -1 from evolve_output.txt (the analyze lines `c = -1.00, h = H: A*_h = X`, six digits)."""
    key = f"c = -1.00, h = {h}: A*_h = "
    for line in open(os.path.join(HERE, "evolve_output.txt")).read().splitlines():
        if key in line:
            return float(line.split(key)[1].split(" ")[0].rstrip(","))
    raise RuntimeError("A*_h of c = -1 not found in evolve_output.txt")


def check_K1():
    import tempfile
    ok, det = True, []
    for h in (0.02,):
        out = tempfile.mkdtemp(prefix="k1_")
        ev.MUT = MUT if MUT in ev.MUTATIONS else None
        good = ev.job(C, h, out)
        s = json.load(open(os.path.join(out, "summary.json")))
        ps = 0.5 * (s["lo"] + s["hi"])
        ref = stored_217_pstar(h)
        dev = abs(ps - ref) / abs(ref)
        ok = ok and good and dev <= 1e-5
        det.append(f"h = {h}: A* = {ps:.6e} against the stored {ref:.5e}, relative {dev:.1e}")
    check("K1", "evolve.py job c = -1 unchanged reproduces #217's stored A*_h (evolve_output.txt, six digits) to 1e-5 relative (not bit for bit across machines)", ok, "; ".join(det))


def stored_248_L():
    txt = open(os.path.join(HERE, "horizon_sector_output.txt")).read()
    for line in txt.splitlines():
        if line.startswith("L ") and "e-0" in line:
            v = [float(x) for x in line.split()[1:6]]
            return dict(c1=v[0], fit=v[1], slices=v[2:5])
    raise RuntimeError("class L row not found in horizon_sector_output.txt")


def check_K2():
    ref = stored_248_L()
    runs = [hs.run_class(C, "L", h) for h in (0.0025, 0.00125)]
    devs = []
    for k, v0 in enumerate(hs.SLICES):
        r = hs.richardson2(runs[0]["slice"][v0], runs[1]["slice"][v0])
        devs.append(abs(r - ref["slices"][k]) / abs(ref["slices"][k]))
    rf = hs.richardson2(runs[0]["c2"], runs[1]["c2"])
    devs.append(abs(rf - ref["fit"]) / abs(ref["fit"]))
    check("K2", "horizon_sector.run_class(-1, L) with c2_from_slice at V = 0, 0.5, 1 (h = 0.0025, 0.00125, Richardson) and the horizon fit equal the stored table of #248 (class L, -9.610862e-04) to 1e-6",
          max(devs) < 1e-6, "relative deviations " + ", ".join(f"{d:.1e}" for d in devs))


def check_K3():
    rs = {h: c2_run("L", h) for h in (0.005, 0.0025)}
    rich = {k: hs.richardson2(rs[0.005]["slices"][k], rs[0.0025]["slices"][k]) for k in rs[0.005]["slices"]}
    rf = hs.richardson2(rs[0.005]["fit_c2"], rs[0.0025]["fit_c2"])
    vals = list(rich.values())
    d_sl = max(abs(v - vals[0]) for v in vals) / abs(vals[0])
    d_fit = max(abs(v - rf) for v in vals) / abs(rf)
    check("K3", "family T's c2 (linear solver, data amplitude 1e-3, h = 0.005, 0.0025 Richardson): the slice functional at p = 1, 2, 4 agree and equal the horizon fit to 1e-6",
          d_sl < 1e-6 and d_fit < 1e-6, f"c2/A = {vals[0]:.8e}; slices differ by {d_sl:.1e}, from the fit by {d_fit:.1e}")


QUICK = dict(K1=check_K1, K2=check_K2, K3=check_K3, K4=check_K4_K5, K6=check_K6_K7)


# ----------------------------------------------------------------------------------------------------------------------
# analysis of the stored runs
# ----------------------------------------------------------------------------------------------------------------------
def load_jsonl(path):
    return [json.loads(x) for x in open(path)] if os.path.exists(path) else []


def analyze(raw):
    # ---------------- c2 (G0)
    c2 = load_jsonl(os.path.join(raw, "runs", "c2.jsonl"))
    byk = {(r["cls"], r["h"]): r for r in c2}
    print("\n== c2 per unit amplitude from the linear solver (slice functional, p = 1, 2, 4); data of the kernel's pulse, centre 3, width 0.5 ==")
    print(f"{'class':5s} {'h':>7s} {'p=1':>13s} {'p=2':>13s} {'p=4':>13s} {'fit':>13s}")
    for (cl, h), r in sorted(byk.items()):
        s = r["slices"]
        print(f"{cl:5s} {h:7.4f} {s['1.0']:13.4e} {s['2.0']:13.4e} {s['4.0']:13.4e} {r['fit_c2']:13.4e}")
    if all(("L", h) in byk for h in (0.005, 0.0025)):
        cL = hs.richardson2(byk[("L", 0.005)]["slices"]["2.0"], byk[("L", 0.0025)]["slices"]["2.0"])
        print(f"c2 of class L per unit A (Richardson 0.005, 0.0025, p = 2): {cL:.8e}")
    else:
        cL = float("nan")
    seeds = {h: max(abs(v) for v in byk[("R", h)]["slices"].values()) for h in CR["c2_h"] if ("R", h) in byk}
    okR = bool(seeds) and all(seeds[h] <= CR["bar_c2R"] * abs(cL) for h in seeds)
    ratios = [seeds[a] / seeds[b] for a, b in ((0.01, 0.005), (0.005, 0.0025)) if a in seeds and b in seeds]
    okR = okR and len(ratios) == 2 and all(CR["ratio_lo"] <= x <= CR["ratio_hi"] for x in ratios)
    check("G0", "class R: c2 = 0 to the truncation seed (max over p = 1, 2, 4 per unit A <= 1e-4 of class L's), falling by 4 per halving", okR,
          "seed " + ", ".join(f"{h}: {seeds[h]:.2e}" for h in sorted(seeds)) + "; ratios " + ", ".join(f"{x:.3f}" for x in ratios))

    # ---------------- family R (G1, G2)
    print("\n== family R: member + A x pulse on the + ray, c = -1; Y on the diagonal; departure |Y| >= 2e-3 from t >= 8; no departure to t = 30 counts as divergent ==")
    scan = {h: load_jsonl(os.path.join(raw, "runs", f"scanR_h{h}.jsonl")) for h in CR["H_R"]}
    for h in CR["H_R"]:
        rows = scan[h]
        if not rows:
            continue
        print(f"\nh = {h}")
        print(f"{'A':>9s} {'fate':>5s} {'T_L':>7s} {'Y(12)':>11s} {'Y(12)/Y(12;A=0)':>16s} {'t_last':>7s}  Y at t = 10, 14, 20, 30")
        y0 = next((r["Y12"] for r in rows if r["A"] == 0.0), float("nan"))
        for r in sorted(rows, key=lambda r: r["A"]):
            ys = r["Ys"]
            f = lambda k: ("%.2e" % ys[k]) if ys.get(k) is not None else "excised"
            print(f"{r['A']:+9.1e} {r['fate']:+5d} {('%.2f' % r['T']) if r['T'] else 'none':>7s} {r['Y12']:+11.3e} {r['Y12'] / y0:16.3f} {r['t_last']:7.2f}  {f('10')} {f('14')} {f('20')} {f('30')}"
                  + ("  (extra, not gated)" if r.get("extra") else ""))
    g1 = True
    notes = []
    for h in CR["H_GATED"]:
        gated = [r for r in scan[h] if not r.get("extra")]
        if len(gated) != len(CR["grid"]):
            g1 = False
            notes.append(f"h = {h}: {len(gated)} of {len(CR['grid'])} grid points")
            continue
        cl = classify(gated)
        g1 = g1 and not cl["divergent"]
        notes.append(f"h = {h}: " + ("none (Tmax %.2f)" % max(r["T"] for r in gated) if not cl["divergent"] else "DIVERGENT: " + "; ".join(cl["reasons"])))
        ex = [r for r in scan[h] if r.get("extra")]
        if ex:
            ce = classify(gated + ex)
            print(f"  with the extras at h = {h}: " + ("none" if not ce["divergent"] else "divergent: " + "; ".join(ce["reasons"])) + " (reported, not gated)")
    check("G1", "family R: no divergent lifetime to t = 30 on the gated grid at h = 0.005 and 0.0025", g1, "; ".join(notes))
    ok2, notes = True, []
    for A in (0.0, 1e-5, -1e-5):
        for a, b in ((0.01, 0.005), (0.005, 0.0025)):
            ra = next((r for r in scan[a] if r["A"] == A), None)
            rb = next((r for r in scan[b] if r["A"] == A), None)
            if ra is None or rb is None:
                ok2 = False
                notes.append(f"A = {A:+.0e}, {a} -> {b}: missing")
                continue
            if mut("seed_pair"):
                rb = next((r for r in scan[0.0025] if r["A"] == A), rb)
            rho = ra["Y12"] / rb["Y12"]
            ok2 = ok2 and CR["ratio_lo"] <= rho <= CR["ratio_hi"]
            notes.append(f"A = {A:+.0e}, {a}->{b}: {rho:.3f}")
    check("G2", "family R: the seed Y(12; A, h)/Y(12; A, h/2) in [3.5, 4.5] at A = 0, +-1e-5, for 0.01 -> 0.005 and 0.005 -> 0.0025", ok2, "; ".join(notes))
    print("\namplitude at which Y(12; A, h) reaches 2 x Y(12; 0, h) (reported):")
    for h in CR["H_R"]:
        rows = scan[h]
        if not rows:
            continue
        y0 = next(r["Y12"] for r in rows if r["A"] == 0.0)
        for sg in (-1, 1):
            hit = [abs(r["A"]) for r in sorted(rows, key=lambda r: abs(r["A"])) if r["A"] * sg > 0 and not r.get("extra") and abs(r["Y12"]) >= 2 * abs(y0)]
            print(f"  h = {h}, sign {sg:+d}: " + (f"{hit[0]:.0e}" if hit else "not reached on the grid"))

    print("\nthe even and odd parts of Y(12; A, h) about A = 0 (reported): E(A) = (Y(A) + Y(-A))/2 - Y(0), O(A) = (Y(A) - Y(-A))/2; the crossover A_x = sqrt(Y(12; 0, h)/K) with K = E/A^2 at A = 1e-4")
    for h in CR["H_R"]:
        rows = {r["A"]: r for r in scan[h]}
        if 0.0 not in rows:
            continue
        y0 = rows[0.0]["Y12"]
        parts = []
        for A in (1e-4, 3e-4, 1e-3):
            if A in rows and -A in rows:
                e = (rows[A]["Y12"] + rows[-A]["Y12"]) / 2 - y0
                o = (rows[A]["Y12"] - rows[-A]["Y12"]) / 2
                parts.append(f"A = {A:.0e}: E/A^2 = {e / A ** 2:.3e}, O/A = {o / A:+.3f}")
                if A == 1e-4:
                    K = e / A ** 2
        print(f"  h = {h}: Y(12; 0) = {y0:.3e}; " + "; ".join(parts) + f"; A_x = {math.sqrt(y0 / K):.2e}")

    # ---------------- family T (G4, G5, G6)
    print("\n== family T: member + A x pulse on the - ray; Y0 = 2e-5, t >= 7, windows in |A - A*|/|A*| ==")
    stars, fitres, jobs = {}, {}, {}
    for h in CR["H"]:
        d = os.path.join(raw, "runs", f"tuned_h{h}")
        sp = os.path.join(d, "summary.json")
        if not os.path.exists(sp):
            continue
        s = json.load(open(sp))
        if s.get("status") != "done":
            print(f"h = {h}: {s.get('status')}")
            continue
        pts = [p for p in load_jsonl(os.path.join(d, "points.jsonl")) if p.get("phase") == "series"]
        ps = ev.pstar_of(s["lo"], s["hi"])
        allf, prim, env = fit_rel(pts, ps)
        stars[h], fitres[h], jobs[h] = ps, (prim, env, allf), (s, pts)
    cL_abs = cL
    print(f"{'h':>7s} {'A*_h':>13s} {'c2(A*_h)':>12s} {'slope +- SE':>20s} {'rel to 1/kappa':>15s} {'fit spread':>20s} {'n':>3s} {'own/Y0':>7s} {'min T in window':>16s}")
    for h in sorted(stars, reverse=True):
        prim, env, allf = fitres[h]
        s, pts = jobs[h]
        win = [p["T"] for p in pts if p.get("T") is not None and 5e-3 * abs(stars[h]) * (1 - 1e-6) <= abs(p["A"] - stars[h]) <= 1e-1 * abs(stars[h]) * (1 + 1e-6)]
        print(f"{h:7.4f} {stars[h]:13.5e} {cL_abs * stars[h]:12.3e} {prim['slope']:9.5f} +- {prim['se']:.5f} {prim['slope'] * KAPPA - 1:+15.2e} [{env[0]:.4f}, {env[1]:.4f}] {prim['n']:3d} {s['own_max_over_Y0']:7.3f} {min(win) if win else float('nan'):16.2f}")
    if cL == cL:
        print("c2 of the members of the primary window (c2 = c2_L A, linear solver; c2 - c2(A*_h) = c2_L (A - A*_h)):")
        for h in sorted(stars, reverse=True):
            lo_, hi_ = 5e-3 * abs(stars[h]), 1e-1 * abs(stars[h])
            print(f"  h = {h}: c2(A*_h) = {cL * stars[h]:+.3e}; |c2 - c2(A*_h)| in [{abs(cL) * lo_:.2e}, {abs(cL) * hi_:.2e}]; the slope against ln(1/|c2 - c2(A*_h)|) is the slope against ln(1/|A - A*_h|)")
    print("primary window, each side alone (reported): slope +- SE, n")
    for h in sorted(stars, reverse=True):
        a_ = fitres[h][2]
        sm = next(f for f in a_ if f["window"] == a_[0]["window"] and f["sides"] == (-1,))
        sp_ = next(f for f in a_ if f["window"] == a_[0]["window"] and f["sides"] == (1,))
        print(f"  h = {h}: A < A*_h {sm['slope']:.4f} +- {sm['se']:.4f} (n = {sm['n']}); A > A*_h {sp_['slope']:.4f} +- {sp_['se']:.4f} (n = {sp_['n']})")
    print(f"1/kappa = {1.0 / KAPPA:.5f}; #217's mode family at c = -1: 1.57170 +- 0.00218 (h = 0.005), 1.57042 +- 0.00045 (0.0025)")
    hs4 = [h for h in CR["H"] if h in stars]
    ords = [math.log2(stars[a] / stars[b]) for a, b in zip(hs4[:-1], hs4[1:])]
    rich = (4.0 * stars[hs4[-1]] - stars[hs4[-2]]) / 3.0 if len(hs4) >= 2 else float("nan")
    check("G4", "family T: A*_h at second order over h = 0.02, 0.01, 0.005, 0.0025 (orders in [1.75, 2.25])",
          len(hs4) == 4 and all(CR["order_lo"] <= o <= CR["order_hi"] for o in ords), "A*_h " + ", ".join(f"{stars[h]:.5e}" for h in hs4) + "; orders " + ", ".join(f"{o:.3f}" for o in ords) + f"; Richardson {rich:+.1e}")
    ok5, notes = True, []
    sl = {}
    for h in CR["H_GATED"]:
        if h not in fitres:
            ok5 = False
            notes.append(f"h = {h}: missing")
            continue
        prim, env, _ = fitres[h]
        sl[h] = prim
        a = abs(prim["slope"] - 1.0 / KAPPA) <= 2 * prim["se"]
        b = env[0] <= 1.0 / KAPPA <= env[1]
        c_ = abs(prim["slope"] * KAPPA - 1.0) <= CR["slope_bar"]
        ok5 = ok5 and a and b and c_
        notes.append(f"h = {h}: {prim['slope']:.5f} +- {prim['se']:.5f} (within 2 SE {a}, inside spread {b}, within 5 % {c_})")
    if len(sl) == 2:
        s1, s2 = sl[0.005], sl[0.0025]
        cons = abs(s1["slope"] - s2["slope"]) <= 2 * math.hypot(s1["se"], s2["se"])
        ok5 = ok5 and cons
        notes.append(f"two slopes differ by {s1['slope'] - s2['slope']:+.5f} (bar {2 * math.hypot(s1['se'], s2['se']):.5f}): {cons}")
    check("G5", "family T: the primary slope equals 1/kappa within 2 OLS SE, inside the fit spread and within 5 %, at h = 0.005 and 0.0025, and the two slopes are consistent", ok5, "; ".join(notes))
    print("\ndiagnostic D (added after the runs, reported and not gated): T = c_side + s ln(1/|A - A*_h - delta|), one s and one delta (the offset of the zero of the mode amplitude from the fate flip), points with rel in [3e-3, 3e-1], T >= 8")
    for h in sorted(stars, reverse=True):
        fd = offset_fit(jobs[h][1], stars[h])
        if fd is not None:
            print(f"  h = {h}: slope {fd['slope']:.5f} +- {fd['se']:.5f} (relative to 1/kappa {fd['slope'] * KAPPA - 1:+.1e}), delta/|A*_h| = {fd['delta'] / abs(stars[h]):+.2e}, n = {fd['n']}, rms {fd['rms']:.3f}")
    ok6, notes = True, []
    for h in CR["H_GATED"]:
        if h not in jobs:
            ok6 = False
            continue
        s, pts = jobs[h]
        win = [p["T"] for p in pts if p.get("T") is not None and 5e-3 * abs(stars[h]) * (1 - 1e-6) <= abs(p["A"] - stars[h]) <= 1e-1 * abs(stars[h]) * (1 + 1e-6)]
        good = s["own_max_over_Y0"] <= CR["own_bar"] and win and min(win) >= CR["tmin_T"] + 1.0
        ok6 = ok6 and good
        notes.append(f"h = {h}: own response {s['own_max_over_Y0']:.3f} Y0 on [7, 9], earliest primary T {min(win) if win else float('nan'):.2f}")
    others = [f"h = {h}: own {jobs[h][0]['own_max_over_Y0']:.3f}" for h in (0.02, 0.01) if h in jobs]
    check("G6", "family T: the pulse's own response is <= 0.05 Y0 on [7, 9] at A*_h and no primary-window point has T < 8, at h = 0.005 and 0.0025", ok6, "; ".join(notes) + "; reported: " + ", ".join(others))


def main():
    global MUT, ONLY
    args = sys.argv[1:]
    kw = {a.split("=", 1)[0][2:]: a.split("=", 1)[1] for a in args if a.startswith("--") and "=" in a}
    cmd = args[0]
    MUT = kw.get("mutate")
    if MUT is not None and MUT not in MUTATIONS and MUT != "seed_pair":
        sys.exit(f"unknown mutation {MUT}; known: {', '.join(MUTATIONS)}, seed_pair")
    ev.MUT = MUT if MUT in ev.MUTATIONS else None
    ONLY = kw["only"].split(",") if "only" in kw else None
    if cmd == "check":
        for cid, fn in QUICK.items():
            if want(cid) or (cid == "K4" and want("K5")) or (cid == "K6" and want("K7")):
                t0 = time.time()
                try:
                    fn()
                except Exception as e:
                    check(cid, "raised", False, repr(e)[:300])
                print(f"    ({cid}: {time.time() - t0:.1f} s)", flush=True)
        bad = [cid for cid, ok in results if not ok]
        print(f"\n{len(results)} checks, {sum(1 for _, ok in results if ok)} pass, {len(bad)} fail: {bad}; mutation {MUT}")
        if MUT is not None and MUT in MUTATIONS:
            fired, decl = sorted(set(bad)), sorted(MUTATIONS[MUT])
            print(f"mutation {MUT}: fired {fired}, declared {decl}: {'equal' if fired == decl else 'DIFFERENT'}")
        sys.exit(1 if bad else 0)
    if cmd == "c2":
        cmd_c2(kw["out"])
        return
    if cmd == "scanR":
        cmd_scanR(float(kw["h"]), kw["out"], "extras" in kw or "--extras" in args)
        return
    if cmd == "tuned":
        sys.exit(0 if cmd_tuned(float(kw["h"]), kw["out"]) else 1)
    if cmd == "tuned_part":
        i, n = kw["part"].split("/")
        cmd_tuned_part(float(kw["h"]), kw["out"], int(i), int(n))
        return
    if cmd == "tuned_finish":
        cmd_tuned_finish(kw["out"])
        return
    if cmd == "analyze":
        analyze(kw["raw"])
        bad = [cid for cid, ok in results if not ok]
        print(f"\n{len(results)} criteria, {sum(1 for _, ok in results if ok)} met, {len(bad)} not met: {bad}; mutation {MUT}")
        sys.exit(1 if bad else 0)
    sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
