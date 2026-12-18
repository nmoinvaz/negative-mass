#!/usr/bin/env python3
"""Bisection driver for admix.py: p* by bisection on collapse, then a ladder of tuned runs on both sides.

    python3 admix_bisect.py --n=2 --B=0.04 --dx=1e-4 --Lg=0.0125 --out=PATH.jsonl [--tol=1e-10] [--lo=0.1] [--hi=0.4]
        [--ladder=1] [--jmax=16] [--rundir=DIR] [--mutate=NAME] [--epsG=-1] [--proportional=1] [--disp_tmin=7] [--tag=...]

One jsonl line per evolution, written when it ends; the first line is the configuration. A rerun with the same
configuration replays the lines already in PATH (cache by p), so a restart repeats nothing. collapse = status 1 or 2.
Exit 0 when the bracket closes and every ladder run lands on its expected side; exit 1 otherwise; exit 2 on a step cap.
--proportional=1 gives the ghost the normal Gaussian's centre and width (the planted hyperbola and circle).
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import admix  # noqa: E402


def parse(argv):
    return dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))


def make_cfg(o):
    cfg = dict(n=int(o.get("n", 2)), dx=float(o.get("dx", 4e-4)), Lg=float(o.get("Lg", 0.05)),
               rmax=float(o.get("rmax", 30.0)), disp_tmin=float(o.get("disp_tmin", 7.0)),
               t_end=float(o.get("t_end", 15.0)), epsG=float(o.get("epsG", -1.0)), mutate=o.get("mutate", "none"),
               dt_floor_rel=float(o.get("dt_floor_rel", 1e-7)), res_stride=int(o.get("res_stride", 0)))
    if o.get("proportional", "0") != "0":
        cfg["rg"], cfg["dg"] = 3.0, 1.0
    if "rg" in o:
        cfg["rg"] = float(o["rg"])
    if "dg" in o:
        cfg["dg"] = float(o["dg"])
    return cfg


class Evaluator:
    def __init__(self, B, cfg, path, rundir=None):
        self.B, self.cfg, self.path, self.rundir = B, cfg, path, rundir
        self.cache = {}
        self.n_new = 0
        self.wall_new = 0.0
        head = dict(kind="cfg", B=B, cfg=cfg, code=os.path.basename(admix.__file__))
        if path and os.path.exists(path):
            with open(path) as f:
                lines = [json.loads(x) for x in f if x.strip()]
            if lines and lines[0].get("kind") == "cfg" and lines[0]["B"] == B and lines[0]["cfg"] == cfg:
                for rec in lines[1:]:
                    if rec.get("kind") == "eval":
                        self.cache[rec["p"]] = rec
            elif lines:
                raise SystemExit(f"{path} holds another configuration; use a new --out")
        elif path:
            self.write(head)

    def write(self, rec):
        if self.path:
            with open(self.path, "a") as f:
                f.write(json.dumps(rec) + "\n")

    def __call__(self, p, stage):
        if p in self.cache:
            return self.cache[p]
        t0 = time.time()
        res = admix.run(p, self.B, **self.cfg)
        wall = time.time() - t0
        thr = self.cfg.get("thr", admix.DEFAULT["thr"])
        rec = dict(kind="eval", stage=stage, p=p, B=self.B, status=res["status"], t=res["t"], peak=res["peak"],
                   nsteps=res["nsteps"], wall=wall, rho_max=float(res["stats"][0]), t_rho=float(res["stats"][1]),
                   ptn2_max=float(res["stats"][2]), ptg2_max=float(res["stats"][3]), resmax=res["resmax"],
                   ext=[[float(e[0]), float(e[1]), float(e[2])] for e in res["ext"]],
                   hz=[admix.horizon_diag(res, k) for k in range(len(thr))])
        if self.rundir and stage == "ladder":
            os.makedirs(self.rundir, exist_ok=True)
            arrays = dict(p=p, B=self.B, dx=self.cfg["dx"], r=res["r"], central=res["central"], ext=res["ext"],
                          stats=res["stats"], snap_t=res["snap_t"], snap_ok=res["snap_ok"])
            for k in range(len(thr)):
                if res["snap_ok"][k] and res["status"] in (1, 2):
                    arrays[f"snap{k}"] = res["snap"][k]
            np.savez_compressed(os.path.join(self.rundir, f"run_B{self.B:g}_dx{self.cfg['dx']:g}_p{p:.17g}.npz"),
                                **arrays)
        self.cache[p] = rec
        self.n_new += 1
        self.wall_new += wall
        self.write(rec)
        if res["status"] == 3:
            raise SystemExit(2)
        return rec


def collapsed(rec):
    return rec["status"] in (1, 2)


def bisect(ev, lo, hi, tol, log=print):
    r_lo, r_hi = ev(lo, "bisect"), ev(hi, "bisect")
    if collapsed(r_lo):
        raise SystemExit(f"bracket low end {lo} collapses")
    if not collapsed(r_hi):
        raise SystemExit(f"bracket high end {hi} does not collapse")
    while (hi - lo) / hi > tol:
        mid = 0.5 * (lo + hi)
        if not lo < mid < hi:
            break
        rec = ev(mid, "bisect")
        if collapsed(rec):
            hi = mid
        else:
            lo = mid
        log(f"  p {mid!r} status {rec['status']} width {(hi - lo) / hi:.2e} wall {rec['wall']:.1f}")
    return lo, hi


def ladder_deltas(jmax=16, top=10 ** -1.6, step=0.4):
    return [top * 10 ** (-step * j) for j in range(jmax + 1)]


def main():
    o = parse(sys.argv[1:])
    cfg = make_cfg(o)
    B = float(o.get("B", 0.0))
    path = o.get("out")
    tol = float(o.get("tol", 1e-10))
    lo, hi = float(o.get("lo", 0.1)), float(o.get("hi", 0.4))
    ev = Evaluator(B, cfg, path, o.get("rundir"))
    t0 = time.time()
    print(f"n {cfg['n']} B {B} dx {cfg['dx']} Lg {cfg['Lg']} mutate {cfg['mutate']} out {path}", flush=True)
    lo, hi = bisect(ev, lo, hi, tol, log=lambda s: print(s, flush=True))
    ps = 0.5 * (lo + hi)
    bad = 0
    if o.get("ladder", "0") != "0":
        for d in ladder_deltas(int(o.get("jmax", 16))):
            for sgn in (-1, 1):
                p = ps * (1.0 + sgn * d)
                rec = ev(p, "ladder")
                ok = collapsed(rec) == (sgn > 0)
                bad += 0 if ok else 1
                print(f"  ladder delta {sgn * d:+.3e} status {rec['status']} {'ok' if ok else 'MISCLASSIFIED'} "
                      f"wall {rec['wall']:.1f}", flush=True)
    wall = time.time() - t0
    out = dict(kind="result", pstar=ps, lo=lo, hi=hi, tol=tol, evals_new=ev.n_new, wall_new=ev.wall_new,
               wall_session=wall, misclassified=bad, B=B)
    ev.write(out)
    print(json.dumps(out), flush=True)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
