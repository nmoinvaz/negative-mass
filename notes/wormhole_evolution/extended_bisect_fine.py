#!/usr/bin/env python3
"""The roundoff floor of p*_h at the finest h of D = 5 and 6, in binary128 against float64 (#329).

#227's extended_bisect.py is imported and not changed; every command of it passes through (`bisect`, `f64`, `stall`, `series`, ...). Here:

    python3 extended_bisect_fine.py point --D=6 --h=0.00125 --variant=F --A=6.93955e-05 [--tmax0=19]   one binary128 fate run (cost)

Criteria, planted cases and mutations: negative-mass-raw I329-rpi5/README.md, written before the runs of record.
Status words as in AGENTS.md: every result is *numerical evidence*.
"""
import argparse
import json
import math
import os
import resource
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import extended_bisect as eb    # noqa: E402

LD = np.longdouble


def cells_swept(Nc, Jcap, best):
    """Cells of the anti-diagonal sweep that stops once row `best` is complete (s = best + Nc + 1)."""
    s = np.arange(1, best + Nc + 2)
    lo, hi = np.maximum(1, s - Jcap), np.minimum(Nc, s - 1)
    return int(np.sum(np.maximum(0, hi - lo + 1)))


def cmd_point(a):
    """One fate run, as Runner.__call__ does it, with the data and sweep times and the peak memory."""
    n = a.D - 2
    h = a.h
    p = LD(a.A)
    tmax = a.tmax0
    t_all = time.time()
    while True:
        Jc = min(a.jmax, int(1.12 * (tmax + 1.5) / (eb.SQ2 * h)) + 40)    # the row cap of Runner.__call__
        Nc = Jc + 40
        t0 = time.time()
        d = eb.rays_ld(n, Nc, h, p, dense=(a.variant == "F"))
        t_data = time.time() - t0
        t0 = time.time()
        o = eb.sweep(d, Jc, LD, noise=a.noise * 2.0 ** -52, seed=a.seed)
        t_sweep = time.time() - t0
        rec = dict(D=a.D, h=h, variant=a.variant, A=str(p), Jcap=Jc, Nc=Nc, tmax=tmax, fate=o["fate"], T=o["T"], j=o["j"], i=o["i"],
                   secs_data=round(t_data, 1), secs_sweep=round(t_sweep, 1), secs_total=round(time.time() - t_all, 1),
                   maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, noise=a.noise)
        if o["fate"]:
            rec["cells"] = cells_swept(Nc, Jc, o["rows"])
            rec["us_per_cell"] = round(1e6 * t_sweep / rec["cells"], 2)
        print(json.dumps(rec), flush=True)
        if o["fate"] != 0:
            return 0
        tmax *= 1.4                                   # no event within the row cap: the cap grows as Runner does
        if tmax > a.tmax_stop:
            return 1


class Cached:
    """A fate function that replays the points already in points_bisect.jsonl (a restart repeats no run); every new point is appended."""

    def __init__(self, run, path):
        self.run, self.path = run, path
        self.known = {}
        for r in eb.read_jsonl(path):
            if r.get("phase") == "bisect":
                self.known[r["A"]] = r
        self.sink = eb.LDSink(path)
        self.replayed = 0

    def __call__(self, p):
        r = self.known.get(str(LD(p)))
        if r is not None:
            self.replayed += 1
            return dict(r, A=LD(r["A"]))
        r = self.run(p)
        self.sink(dict(phase="bisect", **r))
        return r


def cmd_fbisect(a):
    """#227's bisect with the row cap and the first time cap of the fine h (Runner defaults 5000 rows and t = 8 hold only h >= 0.0035); resumable."""
    n = a.D - 2
    os.makedirs(a.out, exist_ok=True)
    run = eb.Runner(n, a.h, a.variant, noise=a.noise, tmax0=a.tmax0, jmax=a.jmax, seed=a.seed)
    cached = Cached(run, os.path.join(a.out, "points_bisect.jsonl"))
    lo, hi = LD(a.lo), LD(a.hi)
    t0 = time.time()
    lo, hi, stopped = eb.threshold.bisect(cached, lo, hi, LD(a.tol))
    summ = dict(D=a.D, h=a.h, variant=a.variant, noise=a.noise, lo=str(lo), hi=str(hi), tol=a.tol, stopped=stopped, runs=run.count, replayed=cached.replayed,
                secs=round(time.time() - t0, 1), off=run.off, tmax=run.tmax, jmax=a.jmax, maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                mutation=eb.MUT)
    json.dump(summ, open(os.path.join(a.out, "bisect.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)
    return 0


def cmd_fstall(a):
    """#227's stall (float64 minus binary128 on the pair p_c -/+ delta, projected on Q) and, from the same binary128 runs, the planted noise
    test: the same binary128 data evolved with relative uniform noise a 2^-52 on every node, its difference from the clean run projected the
    same way (key `nrows`). The file stall_F_k<k>.json is #227's, so `extended_bisect.py analyze` reads it unchanged."""
    n = a.D - 2
    os.makedirs(a.out, exist_ok=True)
    smax = int(math.floor(a.tmax * eb.SQ2 / a.h))
    snap = max(1, int(round(a.snap * eb.SQ2 / a.h)))
    pc = LD(a.pc)
    amp = a.noise * (10.0 if eb.mut("noise_x10") else 1.0) * (0.0 if eb.mut("noise_off") else 1.0)
    for k in range(a.k0, a.k1):
        dl = LD(a.delta) * (LD(1) + LD("0.0731") * k)
        t0 = time.time()
        runs = eb.stall_runs(n, a.h, pc, dl, smax, snap, a.variant)
        rows = eb.stall_profile(n, a.h, runs, a.L0)
        rec = dict(k=k, pc=str(pc), delta=str(dl), p=[runs[-1]["p"], runs[1]["p"]], variant=a.variant, D=a.D, h=a.h, L0=a.L0, smax=smax, snap=snap,
                   noise=amp, mutation=eb.MUT)
        t1 = time.time()
        nruns = {}
        for side in (-1, 1):
            d = eb.rays_ld(n, smax, a.h, LD(runs[side]["p"]), dense=(a.variant == "F"))
            o = eb.sweep(d, smax, LD, noise=amp * 2.0 ** -52, seed=a.seed + 1000 * k + (side + 1) // 2, snap_every=snap, find_events=False, smax=smax)
            nruns[side] = dict(p=runs[side]["p"], r64=o["snaps"], r128=runs[side]["r128"])
        rec.update(rows=rows, nrows=eb.stall_profile(n, a.h, nruns, a.L0), secs=round(time.time() - t0, 1), secs_noise=round(time.time() - t1, 1))
        json.dump(rec, open(os.path.join(a.out, f"stall_{a.variant}_k{k}.json"), "w"))
        print(json.dumps(dict(k=k, secs=rec["secs"], secs_noise=rec["secs_noise"], p=rec["p"], maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)), flush=True)
    return 0


def cmd_f64point(a):
    """One float64 fate run (threshold.point, numba), with its time and the peak memory."""
    n = a.D - 2
    t0 = time.time()
    r = eb.threshold.point(n, "S", a.h, a.X or eb.CRIT["X"]["S"][n], float(a.A))
    r.update(D=a.D, h=a.h, secs_total=round(time.time() - t0, 1), maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(json.dumps(r), flush=True)
    return 0



# --------------------------------------------------------------------------------------------------------------------
# fine-h controls: the checks of #227 that carry a length scale, re-posed at the finest h; planted stall projection; analysis
# --------------------------------------------------------------------------------------------------------------------
HF = {5: (0.0017677669529663686, 0.0070710678118654745), 6: (0.00125, 0.005)}       # (finest h, #227's coarsest h) per D
RAW40 = os.path.expanduser("~/Source/negative-mass-raw/I40-dh610/runs")
S40 = {5: "D5_S_h0.00176777", 6: "D6_S_h0.00125"}
PSTAR226 = os.path.expanduser("~/Source/negative-mass-raw/I226-rpi5/pstar_table.json")
RAW227 = os.path.expanduser("~/Source/negative-mass-raw/I227-rpi5")
QUOTED227 = {5: 0.82, 6: 0.77}          # #227's predicted/measured rms at the coarsest h (its README and note)
FB = dict(k4_es=(3, 4, 5, 6), plant_floors=(3e-12, 3e-11), plant_seeds=8, a_bar=0.25, noise_bar=3.0, ps_bar=0.05, h1_bar=0.005, xm_bar=3.0,
          xm_D6=1.3e-11)


def _ps226(D):
    return json.load(open(PSTAR226))[str(D)]["pstar"][2]


def _s40(D):
    return json.load(open(os.path.join(RAW40, S40[D], "summary.json")))


def fk1(D):
    """FK1: the float64 anti-diagonal sweep = the numba row kernel (fate, event cell, T) at the finest h (K1's amplitudes)."""
    n, h, X, ps = D - 2, HF[D][0], _s40(D)["X"], _ps226(D)
    cnt = bad = 0
    for p in (ps * 1.5, ps * 0.5, ps * (1 + 1e-6), ps * (1 - 1e-6), ps + 1e-9, ps - 1e-9):
        ref = eb.threshold.point(n, "S", h, X, p)
        Jc = int(ref["j"] * 1.1) + 30
        pulses, sym, eps = eb.threshold.family("S", p)
        d = eb.dn.ellis_rays(n, Jc + 40, h, pulses=pulses, symmetric=sym, eps=eps)
        o = eb.sweep(d, Jc, np.float64, hmut=1.01 if eb.mut("quad_h") else 1.0)
        cnt += 1
        bad += 0 if (ref["fate"] == o["fate"] and ref["j"] == o["j"] and ref["i"] == o["i"] and ref["T"] == o["T"]) else 1
    eb.check(f"FK1-D{D}", f"float64 sweep = numba row kernel (fate, event cell, T) at D = {D}, h = {h:.6g}", cnt > 0 and bad == 0, f"{cnt - bad} of {cnt} equal")


def fk3(D):
    """FK3: the binary128 variant-F data against the float64 data at the finest h (K3's bars, first 3000 nodes)."""
    n, h, ps = D - 2, HF[D][0], _ps226(D)
    A = ps * (1 + 1e-8) if eb.mut("amp_scale") else ps
    Nc = 3000
    pulses, sym, eps = eb.threshold.family("S", ps)
    d64 = eb.dn.ellis_rays(n, Nc, h, pulses=pulses, symmetric=sym, eps=eps)
    dF = eb.rays_ld(n, Nc, h, LD(A), dense=True)
    df = (float(np.max(np.abs(dF.Sp[0] - d64.Sp[0]))), float(np.max(np.abs(dF.Sp[2] - d64.Sp[2]))))
    sym_err = float(max(np.max(np.abs(dF.Sp[0] - dF.Sm[0])), np.max(np.abs(dF.Sp[2] + dF.Sm[2]))))
    eb.check(f"FK3-D{D}", "binary128 variant-F data against float64 data: r within 1e-13, phi within 1e-14, '+' and '-' rays mirror exactly",
             df[0] <= 1e-13 and df[1] <= 1e-14 and sym_err == 0.0, f"r {df[0]:.1e} phi {df[1]:.1e} (bars 1e-13, 1e-14); mirror {sym_err:.0e}")


def fk4(D):
    """FK4: the binary128 sweep on the float64 data = the float64 events at e = 3..6 (K4 at e = 3, 5, 7, 8; e <= 6 because the floor of
    1e-11 moves T by W^-1 floor / 10^-e, below one row spacing only for e <= 6)."""
    n, h, X, ps = D - 2, HF[D][0], _s40(D)["X"], _ps226(D)
    cnt = bad = 0
    for e in FB["k4_es"]:
        for sd in (-1, 1):
            p = ps + sd * 10.0 ** (-e)
            ref = eb.threshold.point(n, "S", h, X, p)
            Jc = int(ref["j"] * 1.1) + 30
            pulses, sym, eps = eb.threshold.family("S", p)
            d = eb.dn.ellis_rays(n, Jc + 40, h, pulses=pulses, symmetric=sym, eps=eps)
            o = eb.sweep(d, Jc, LD, hmut=1.01 if eb.mut("quad_h") else 1.0)
            cnt += 1
            bad += 0 if (ref["fate"] == o["fate"] and ref["j"] == o["j"] and ref["i"] == o["i"]) else 1
    eb.check(f"FK4-D{D}", f"binary128 sweep on the float64 data = the float64 events at e = {', '.join(map(str, FB['k4_es']))} (D = {D}, finest h)", cnt > 0 and bad == 0,
             f"{cnt - bad} of {cnt} equal")


def fx(D):
    """FX: the float64 event does not depend on X: #40's own bracket ends (the latest events) at X(#40), the run's X and X + 4 give the same (fate, j, i, T)."""
    n, h, s = D - 2, HF[D][0], _s40(D)
    X40 = 8.0 if eb.mut("x_small") else s["X"]
    Xs = (X40, {5: 20.0, 6: 16.0}[D], {5: 24.0, 6: 20.0}[D])
    bad, late = 0, 0
    for p in (s["lo"], s["hi"]):
        rs = [eb.threshold.point(n, "S", h, X, p) for X in Xs]
        late = max(late, max((r["i"] or 0) for r in rs))
        bad += 0 if all((r["fate"], r["j"], r["i"], r["T"]) == (rs[0]["fate"], rs[0]["j"], rs[0]["i"], rs[0]["T"]) for r in rs) else 1
    eb.check(f"FX-D{D}", f"float64 fate and event cell at #40's bracket ends do not change with X = {Xs}", bad == 0, f"{2 - bad} of 2 ends equal; latest event column {late}")


def fpl(D):
    """FPL1, FPL3: #227's planted cases PL1 and PL3 with the row spacing of the event time of the finest h (q = sqrt2 h); PL3's floors 3e-12 and 3e-11
    (windows [e_f - 1, e_f + 2] with e_f = -log10 floor, the rule of #227's 3e-14 -> [12.5, 15.5])."""
    q = eb.SQ2 * HF[D][0]
    p0, slope = LD(eb.PLANT["p0"]), 1.0 / eb.W[2]
    es = [3.0 + 0.5 * k for k in range(35)]
    run = eb.planted_run(p0, slope, q=q)
    lo, hi, stopped = eb.threshold.bisect(run, LD("4.7527e-05"), LD("4.7528e-05"), LD("1e-24"))
    ps = eb.pstar_of(lo, hi)
    rows = eb.ld_series(run, ps, es, (-1, 1))
    nw, first, viol = eb.series_checks(rows, ps, es, "FPL1")
    s, se, rms, nn = eb.fit_window(rows, ps, 1e-20, 1e-12)
    eb.check(f"FPL1-D{D}", f"planted threshold recovered to 1e-24, every point on its side, T monotone, slope within 3e-3 (q = {q:.4g})",
             float(abs(ps - p0)) <= 1e-24 and nw == 0 and viol == 0 and abs(s / slope - 1) <= 3e-3 and stopped is None,
             f"|p* - p0| = {float(abs(ps - p0)):.1e}, wrong side {nw}, T decreases {viol}, slope {s:.5f} against {slope:.5f}")
    for fl0 in FB["plant_floors"]:
        fl = 0.0 if eb.mut("floor_off") else fl0
        ef = -math.log10(fl0)
        firsts = []
        for sd in range(FB["plant_seeds"]):
            run = eb.planted_run(p0, slope, floor=fl, seed=sd, q=q)
            rws = eb.ld_series(run, p0, es, (-1, 1))
            nw, first, viol = eb.series_checks(rws, p0, es, "FPL3")
            firsts.append(first)
        ok = all(f is not None and ef - 1 <= f <= ef + 2 for f in firsts)
        eb.check(f"FPL3-D{D}-{fl0:.0e}", f"a planted floor of {fl0:.0e} puts the first wrong-side point at e in [{ef - 1:.1f}, {ef + 2:.1f}]", ok, f"first wrong e over {FB['plant_seeds']} draws: {firsts}")


def cmd_fcontrols(a):
    only = set(a.only.split(",")) if a.only else None
    fns = dict(FK1=fk1, FK3=fk3, FK4=fk4, FX=fx, FPL=fpl)
    for D in a.Ds:
        for name, f in fns.items():
            if only is None or name in only:
                f(D)
    nfail = sum(1 for _, ok in eb.RESULTS if ok is False)
    print(f"{len(eb.RESULTS)} checks, {nfail} fail", flush=True)
    return 1 if nfail else 0


def _window(D):
    ta, tb = eb.ST["wt"][0] / eb.W[D - 2], eb.ST["wt"][1] / eb.W[D - 2]
    return ta, tb


def eps_draws(path, D, key="rows"):
    """The per-(pair, side) offsets eps (units of p) of the stall files in `path`, averaged over the declared window (analyze_stall's own window)."""
    ta, tb = _window(D)
    out = []
    for f in sorted(os.listdir(path)):
        if f.startswith("stall_F_k") and f.endswith(".json"):
            rec = json.load(open(os.path.join(path, f)))
            rows = rec.get(key)
            if not rows:
                continue
            t = np.array([r["t"] for r in rows])
            sel = (t >= ta) & (t <= tb)
            for tag in ("m", "p"):
                out.append(float(np.mean(np.array([r[tag]["eps"] for r in rows])[sel])))
    return np.array(out)


def rms(x):
    x = np.asarray(x, dtype=float)
    return float(np.sqrt(np.mean(x ** 2)))


def exponent(x_fine, x_coarse, hf, hc, swap=False):
    """a in x ~ h^-a from the rms at the finest and the coarsest h (swap: the mutation rms_swap exchanges them)."""
    if swap:
        x_fine, x_coarse = x_coarse, x_fine
    return math.log(x_fine / x_coarse) / math.log(hc / hf)


def boot_a(dev_f, dev_c, hf, hc, nb=2000, seed=0):
    """Spread of the exponent over resamples (with replacement) of the K float64 offsets at each h."""
    rng = np.random.default_rng(seed)
    f, c = np.asarray(dev_f, float), np.asarray(dev_c, float)
    aa = [exponent(rms(rng.choice(f, len(f))), rms(rng.choice(c, len(c))), hf, hc) for _ in range(nb)]
    return float(np.std(aa, ddof=1))


def accounts(delta, floor_rms):
    """The one-machine floor accounts for a cross-machine offset delta iff |delta| <= 3 rms."""
    d = abs(delta) * (10.0 if eb.mut("xm_scale") else 1.0)
    return d <= FB["xm_bar"] * floor_rms, d / floor_rms


def quiet(f, *args):
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = f(*args)
    return r, buf.getvalue()


def cmd_fanalyze(a):
    """The acceptance of #329 on the stored runs: #227's analyze_stall (S0-S3) on the fine runs, the coarse numbers reproduced from #227's raw,
    the exponent of the offset in h, the planted-noise model at both h, and the cross-machine comparison. No criterion is read from the data."""
    raw, craw = a.raw, os.path.join(a.raw, "coarse")
    summ = {}
    f64f, f64c, pst = {}, {}, {}
    for D in (5, 6):
        bj = json.load(open(os.path.join(raw, "runs", f"D{D}F", "bisect.json")))
        pst[D] = eb.pstar_of(bj["lo"], bj["hi"])
        f64f[D] = eb.f64_offsets(raw, f"f64_D{D}", pst[D])
        recs = [json.load(open(os.path.join(raw, "runs", f"f64_D{D}", f))) for f in sorted(os.listdir(os.path.join(raw, "runs", f"f64_D{D}"))) if f.startswith("f64_bisect_k")]
        wid = max((r["hi"] - r["lo"] for r in recs), default=float("nan"))
        eb.check(f"KF-D{D}", f"float64 bisections from K >= 8 different brackets (X = {recs[0]['X'] if recs else None}), each stopped with hi - lo <= 1e-16",
                 len(f64f[D]) >= 8 and len(recs) >= 8 and wid <= 1e-16 and all(r["stopped"] is None for r in recs), f"K = {len(f64f[D])} of {len(recs)} files, widest bracket {wid:.2e}")
        bc = json.load(open(os.path.join(RAW227, "runs", f"D{D}F", "bisect.json")))
        f64c[D] = eb.f64_offsets(RAW227, f"f64_D{D}", eb.pstar_of(bc["lo"], bc["hi"])) * (1.1 if eb.mut("coarse_off") else 1.0)
    print("== fine h: #227's analyze_stall (S0-S3) on this folder", flush=True)
    stf = eb.analyze_stall(raw, f64f)
    nres = len(eb.RESULTS)
    stc, _ = quiet(eb.analyze_stall, RAW227, f64c)          # the coarse reproduction (its checks are #227's, not counted here)
    del eb.RESULTS[nres:]
    print("== the checks of #329", flush=True)
    for D in (5, 6):
        hf, hc = HF[D]
        mf, mc = rms(f64f[D]), rms(f64c[D])
        pf, pc = stf[D]["eps_rms"], stc[D]["eps_rms"]
        r_c = pc / mc
        eb.check(f"H1-D{D}", f"#227's coarse ratio predicted/measured rms ({QUOTED227[D]}) reproduced from its raw files within {FB['h1_bar']}",
                 abs(r_c - QUOTED227[D]) <= FB["h1_bar"] and 1 / 3 <= r_c <= 3, f"predicted {pc:.3e}, measured {mc:.3e}, ratio {r_c:.3f}")
        a_m, a_p = exponent(mf, mc, hf, hc, swap=eb.mut("rms_swap")), exponent(pf, pc, hf, hc)
        ua = boot_a(f64f[D], f64c[D], hf, hc)
        eb.check(f"H2-D{D}", f"the exponent of the seed-predicted offset in h agrees with the measured one within {FB['a_bar']}",
                 abs(a_m - a_p) <= FB["a_bar"], f"measured a = {a_m:.3f} (bootstrap sd {ua:.3f}, K = {len(f64f[D])}, {len(f64c[D])}), predicted a = {a_p:.3f}; rms fine {mf:.3e} (mean {f64f[D].mean():+.2e}, sd {f64f[D].std(ddof=1):.1e}), coarse {mc:.3e}")
        nf = eps_draws(os.path.join(raw, "runs", "stall", f"D{D}"), D, "nrows")
        nc = eps_draws(os.path.join(craw, "runs", "stall", f"D{D}"), D, "nrows")
        if eb.mut("nrows_x10"):
            nf, nc = 10 * nf, 10 * nc
        for tag, ne, me, lab in (("N1", nf, mf, "finest"), ("N2", nc, mc, "coarsest")):
            ok_n = len(ne) >= 8 and 1 / FB["noise_bar"] <= rms(ne) / me <= FB["noise_bar"] if len(ne) else None
            eb.check(f"{tag}-D{D}", f"a planted noise of 2^-52 on every node reproduces the measured offset rms within a factor {FB['noise_bar']:g} at the {lab} h",
                     ok_n, f"noise run rms {rms(ne) if len(ne) else float('nan'):.3e} (mean {ne.mean() if len(ne) else float('nan'):+.2e}, {len(ne)} draws) against measured {me:.3e}: ratio {rms(ne) / me if len(ne) else float('nan'):.2f}")
        a_n = exponent(rms(nf), rms(nc), hf, hc) if len(nf) and len(nc) else float("nan")
        eb.check(f"H3-D{D}", f"the exponent of the planted-noise offset agrees with the measured one within {FB['a_bar']}", abs(a_n - a_m) <= FB["a_bar"] if a_n == a_n else None,
                 f"noise a = {a_n:.3f}, measured a = {a_m:.3f}")
        summ[D] = dict(h_fine=hf, h_coarse=hc, rms_meas_fine=mf, rms_meas_coarse=mc, rms_seed_fine=pf, rms_seed_coarse=pc,
                       rms_noise_fine=rms(nf) if len(nf) else None, rms_noise_coarse=rms(nc) if len(nc) else None,
                       mean_meas_fine=float(f64f[D].mean()), mean_meas_coarse=float(f64c[D].mean()), sd_meas_fine=float(f64f[D].std(ddof=1)),
                       a_meas=a_m, a_meas_sd=ua, a_seed=a_p, a_noise=a_n, K=[len(f64f[D]), len(f64c[D])])
    ok, ratio = accounts(FB["xm_D6"], summ[6]["rms_meas_fine"])
    eb.check("X1", f"the one-machine floor (rms of float64 minus binary128 p*) at D = 6, h = 0.00125 accounts for #451/#493's cross-machine offset 1.3e-11 (family G, B = 0.04): offset <= {FB['xm_bar']:g} rms",
             ok, f"offset/rms = {ratio:.2f} (rms {summ[6]['rms_meas_fine']:.3e}; seed-predicted {summ[6]['rms_seed_fine']:.3e}, noise {summ[6]['rms_noise_fine']:.3e})")
    json.dump(summ, open(os.path.join(raw, "fine_summary.json" if not eb.MUT else f"fine_summary_{eb.MUT}.json"), "w"), indent=1)
    nfail = sum(1 for _, ok in eb.RESULTS if ok is False)
    print(f"{len(eb.RESULTS)} checks, {sum(1 for _, ok in eb.RESULTS if ok)} pass, {nfail} fail, {sum(1 for _, ok in eb.RESULTS if ok is None)} skipped", flush=True)
    return 1 if nfail else 0


def cmd_fps(a):
    """PS1 planted truth for the stall projection: the 'float64' run is replaced by the binary128 run at p + shift, so d = Q shift in the linear
    regime and the projection must return eps = shift; same code path, window and draws as fstall/analyze_stall."""
    n = a.D - 2
    smax = int(math.floor(a.tmax * eb.SQ2 / a.h))
    snap = max(1, int(round(a.snap * eb.SQ2 / a.h)))
    runs = eb.stall_runs(n, a.h, LD(a.pc), LD(a.delta), smax, snap, a.variant)
    shift = LD(a.shift) * (2 if eb.mut("ps_shift2") else 1)
    pl = {}
    for side in (-1, 1):
        d = eb.rays_ld(n, smax, a.h, LD(runs[side]["p"]) + shift, dense=(a.variant == "F"))
        o = eb.sweep(d, smax, LD, snap_every=snap, find_events=False, smax=smax)
        pl[side] = dict(p=runs[side]["p"], r64=o["snaps"], r128=runs[side]["r128"])
    rows = eb.stall_profile(n, a.h, pl, a.L0)
    ta, tb = _window(a.D)
    t = np.array([r["t"] for r in rows])
    sel = (t >= ta) & (t <= tb)
    eps = [float(np.mean(np.array([r[tag]["eps"] for r in rows])[sel])) for tag in ("m", "p")]
    ratio = [e / float(a.shift) for e in eps]
    eb.check(f"PS1-D{a.D}", f"planted stall projection: a planted p-shift of {a.shift:.1e} returns eps = shift within {FB['ps_bar']}",
             all(abs(x - 1) <= FB["ps_bar"] for x in ratio), f"eps/shift = {ratio[0]:.4f} ('-' side), {ratio[1]:.4f} ('+' side); {int(sel.sum())} diagonals in the window")
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        json.dump(dict(D=a.D, h=a.h, shift=a.shift, eps=eps, ratio=ratio, mutation=eb.MUT), open(os.path.join(a.out, f"ps1_D{a.D}.json"), "w"))
    return 0 if all(abs(x - 1) <= FB["ps_bar"] for x in ratio) else 1


def main():
    if len(sys.argv) > 1 and sys.argv[1] in ("fcontrols", "fanalyze", "fps"):
        ap = argparse.ArgumentParser()
        ap.add_argument("cmd")
        ap.add_argument("--Ds", type=int, nargs="+", default=[5, 6])
        ap.add_argument("--only")
        ap.add_argument("--raw")
        ap.add_argument("--D", type=int)
        ap.add_argument("--h", type=float)
        ap.add_argument("--variant", default="F")
        ap.add_argument("--pc")
        ap.add_argument("--delta", default="1e-10")
        ap.add_argument("--tmax", type=float, default=8.5)
        ap.add_argument("--snap", type=float, default=0.25)
        ap.add_argument("--L0", type=float, default=4.0)
        ap.add_argument("--shift", type=float, default=5e-12)
        ap.add_argument("--out")
        ap.add_argument("--mutate")
        a = ap.parse_args()
        eb.MUT = a.mutate
        sys.exit(dict(fcontrols=cmd_fcontrols, fanalyze=cmd_fanalyze, fps=cmd_fps)[a.cmd](a))
    if len(sys.argv) > 1 and sys.argv[1] == "f64point":
        ap = argparse.ArgumentParser()
        ap.add_argument("cmd")
        ap.add_argument("--D", type=int, required=True)
        ap.add_argument("--h", type=float, required=True)
        ap.add_argument("--A", required=True)
        ap.add_argument("--X", type=float, default=None)
        sys.exit(cmd_f64point(ap.parse_args()))
    if len(sys.argv) > 1 and sys.argv[1] == "fstall":
        ap = argparse.ArgumentParser()
        ap.add_argument("cmd")
        ap.add_argument("--D", type=int, required=True)
        ap.add_argument("--h", type=float, required=True)
        ap.add_argument("--variant", default="F")
        ap.add_argument("--pc", required=True)
        ap.add_argument("--delta", default="1e-10")
        ap.add_argument("--tmax", type=float, default=8.5)
        ap.add_argument("--snap", type=float, default=0.25)
        ap.add_argument("--L0", type=float, default=4.0)
        ap.add_argument("--k0", type=int, default=0)
        ap.add_argument("--k1", type=int, default=8)
        ap.add_argument("--noise", type=float, default=1.0)
        ap.add_argument("--seed", type=int, default=0)
        ap.add_argument("--out", required=True)
        ap.add_argument("--mutate")
        a = ap.parse_args()
        eb.MUT = a.mutate
        sys.exit(cmd_fstall(a))
    if len(sys.argv) > 1 and sys.argv[1] == "fbisect":
        ap = argparse.ArgumentParser()
        ap.add_argument("cmd")
        ap.add_argument("--D", type=int, required=True)
        ap.add_argument("--h", type=float, required=True)
        ap.add_argument("--variant", default="F")
        ap.add_argument("--lo", required=True)
        ap.add_argument("--hi", required=True)
        ap.add_argument("--tol", type=float, default=1e-16)
        ap.add_argument("--out", required=True)
        ap.add_argument("--tmax0", type=float, default=8.0)
        ap.add_argument("--jmax", type=int, default=40000)
        ap.add_argument("--noise", type=float, default=0.0)
        ap.add_argument("--seed", type=int, default=0)
        ap.add_argument("--mutate")
        a = ap.parse_args()
        eb.MUT = a.mutate
        sys.exit(cmd_fbisect(a))
    if len(sys.argv) > 1 and sys.argv[1] == "point":
        ap = argparse.ArgumentParser()
        ap.add_argument("cmd")
        ap.add_argument("--D", type=int, required=True)
        ap.add_argument("--h", type=float, required=True)
        ap.add_argument("--variant", default="F")
        ap.add_argument("--A", required=True)
        ap.add_argument("--tmax0", type=float, default=8.0)
        ap.add_argument("--tmax-stop", dest="tmax_stop", type=float, default=60.0)
        ap.add_argument("--jmax", type=int, default=40000)
        ap.add_argument("--noise", type=float, default=0.0)
        ap.add_argument("--seed", type=int, default=0)
        sys.exit(cmd_point(ap.parse_args()))
    eb.main()


if __name__ == "__main__":
    main()
