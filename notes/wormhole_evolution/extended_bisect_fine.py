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


def main():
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
