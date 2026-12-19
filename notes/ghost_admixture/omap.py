#!/usr/bin/env python3
"""Outcome map driver and classifier for normal plus ghost data (#46, design in outcome_map.md).

    python3 omap.py job  --B=0.04 --dx=4e-4 --ps=0.1,0.2,0.3 --out=PATH.jsonl [--tol=1e-5] [--tolf=1e-3] [--cap=120] [--cfl=0.3]
    python3 omap.py one  --B=0.04 --p=0.2 --dx=4e-4 [--cfl=0.3] [--out=PATH.jsonl]
    python3 omap.py cls  PATH.jsonl [PATH2.jsonl ...]       (classes of the stored runs, from the rules below)
    python3 omap.py grid                                      (the grid of record: GRID_B, GRID_P)
    --proportional (job, one): the ghost profile is the normal one (centre 3, width 1), the planted boost family K1.
    --mutate=NAME: an admix.py mutation (job, one); classifier mutations are in check_omap.py.

A `job` evolves every p of --ps at one B and one dx (stage "grid"), then bisects every pair of neighbouring evolved
points whose classes differ (stage "refine") until its relative width is <= tol (--tolf for an F|H or F|U pair) or --cap refine evolutions were spent.
One jsonl line per evolution, written when it ends; the first line is the configuration. A rerun with the same
configuration replays the lines already stored. Lg = 125 dx. Exit 0 when the job finishes, 1 when a pair is left
wider than tol at the cap, 2 on a bad argument.

Class rules (fixed in outcome_map.md before any run of record), applied to one stored run by `classify`:
  F  F3 status 3; F4 a non-finite number in the final state; F1 status 2 with no readable snapshot at max m = 0.99;
     F2 status 1 with none (the constraint march jumped past 0.99 inside one cell); F5 status 0 with a snapshot at 0.99,
     peak max m >= 0.99, last max m >= 0.3, or an end by t_end with peak > 0 (not dispersed)
  D  status 0, none of the F5 conditions
  H  readable snapshot at 0.99 and T_++ > 0 at R_h at every readable threshold of 0.9, 0.99, 0.999
  W  the same with T_++ < 0 at every one
  U  readable snapshot at 0.99 and the signs at the readable thresholds differ, or a sign is 0
A snapshot is readable when the cell R_h is not the 1e6 filler the constraint march writes beyond the first cell with
m >= 0.999999 (a < A_MAX there), since T_++ on a filler cell is noise.
T_++ = sum eps (Pt + X)^2 / a^2 and T_-- = sum eps (Pt - X)^2 / a^2 at the grid point where max m first reaches the
threshold (the same point and weights as admix.horizon_diag, which is not changed).
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import admix  # noqa: E402
import admix_bisect as ab  # noqa: E402

THR = (0.5, 0.9, 0.99, 0.999)
SIGN_THR = (1, 2, 3)         # indices of the thresholds 0.9, 0.99, 0.999: the ones whose T_++ sign is read
NEED = 2                     # index of 0.99: a run needs its snapshot to be H, W or U
PEAK_MAX = 0.99              # a run with status 0 and peak max m at or above this is F
MEND_MAX = 0.3               # a run with status 0 and last sampled max m at or above this is F
A_MAX = 1e4                  # the march stores a = 1e6 beyond the first cell with m >= 0.999999; real cells have a <= 1e3
LG_PER_DX = 125.0
GRID_B = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0)
GRID_P = (0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 2.5)
TOL = 1e-5                   # relative width of a bisected class boundary
TOL_F = 1e-3                 # the same for an F|H or F|U pair (an edge of the band where the code cannot read T_++)
CAP = 120                    # refine evolutions per job
MAX_STEPS = 3_000_000
CLS_MUTATIONS = ("cls_sign", "cls_status2", "cls_filler")


def parse(argv):
    return dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))


def make_cfg(dx, cfl=0.3, **kw):
    cfg = dict(n=2, dx=dx, Lg=LG_PER_DX * dx, rmax=30.0, disp_tmin=7.0, t_end=15.0, epsG=-1.0, mutate="none",
               dt_floor_rel=1e-7, res_stride=0, cfl=cfl, max_steps=MAX_STEPS)
    cfg.update(kw)
    return cfg


def diag(res, k):
    """admix.horizon_diag plus T_-- and the relative size of T_++, or None."""
    h = admix.horizon_diag(res, k)
    if h is None:
        return None
    s = res["snap"][k]
    ih = h["ih"]
    a2 = s[6][ih] ** 2
    eG = res["cfg"]["epsG"]
    h["aR"] = float(s[6][ih])
    h["tmm_n"] = float((s[2][ih] - s[1][ih]) ** 2 / a2)
    h["tmm_g"] = float((s[5][ih] - s[4][ih]) ** 2 / a2)
    h["tmm"] = h["tmm_n"] + eG * h["tmm_g"]
    den = h["tpp_n"] + abs(h["tpp_g"])
    h["tpp_rel"] = h["tpp"] / den if den > 0 else 0.0
    return h


def record(res, p, B, wall, stage):
    cen = res["central"]
    finite = bool(np.isfinite(res["chi"]).all() and np.isfinite(res["X"]).all() and np.isfinite(res["Pt"]).all()
                  and np.isfinite(res["stats"]).all() and math.isfinite(res["t"]) and math.isfinite(res["peak"]))
    return dict(kind="eval", stage=stage, p=p, B=B, status=res["status"], t=res["t"], peak=res["peak"],
                nsteps=res["nsteps"], wall=wall, finite=finite, m_end=float(cen[-1, 5]) if len(cen) else float("nan"),
                m_samp_max=float(cen[:, 5].max()) if len(cen) else float("nan"),
                rho_max=float(res["stats"][0]), ptn2_max=float(res["stats"][2]), ptg2_max=float(res["stats"][3]),
                hz=[diag(res, k) for k in range(len(THR))])


def sgn(x, flip=False):
    s = (x > 0) - (x < 0)
    return -s if flip else s


def readable(h, mutate="none"):
    return h is not None and (mutate == "cls_filler" or h["aR"] < A_MAX)


def classify(rec, t_end=15.0, mutate="none"):
    """One stored run to dict(cls, sub, why, signs). The rules are in the module docstring."""
    flip = mutate == "cls_sign"
    st, hz = rec["status"], rec["hz"]

    def out(cls, sub, why, signs=()):
        return dict(cls=cls, sub=sub, why=why, signs=list(signs))

    if st == 3:
        return out("F", "F3", "status 3 (step cap)")
    if not rec["finite"]:
        return out("F", "F4", "non-finite value in the final state")
    if st == 0:
        if hz[NEED] is not None or rec["peak"] >= PEAK_MAX:
            return out("F", "F5", "status 0 but max m reached 0.99")
        if not rec["m_end"] < MEND_MAX:
            return out("F", "F5", "status 0 with last max m >= 0.3")
        if rec["t"] >= t_end - 1e-9 and rec["peak"] > 0.0:
            return out("F", "F5", "ended by t_end with peak max m > 0 (not dispersed)")
        return out("D", "", "dispersed")
    if not readable(hz[NEED], mutate):
        if mutate == "cls_status2" and st == 2:
            return out("H", "", "mutated: status 2 below 0.99 counted as collapse")
        why = "no snapshot at 0.99" if hz[NEED] is None else "R_h at 0.99 is the filler cell"
        return out("F", "F1" if st == 2 else "F2", f"status {st}: {why} (peak {rec['peak']:.4g})")
    ks = [k for k in SIGN_THR if readable(hz[k], mutate)]
    signs = [sgn(hz[k]["tpp"], flip) for k in ks]
    cls = "H" if all(x > 0 for x in signs) else "W" if all(x < 0 for x in signs) else "U"
    return out(cls, "", f"T_++ signs {signs} at thresholds {[THR[k] for k in ks]}", signs)


class Evaluator(ab.Evaluator):
    """admix_bisect.Evaluator with omap's record. A status 3 run is stored and classified F, not fatal."""

    def __call__(self, p, stage):
        if p in self.cache:
            return self.cache[p]
        t0 = time.time()
        res = admix.run(p, self.B, **self.cfg)
        rec = record(res, p, self.B, time.time() - t0, stage)
        self.cache[p] = rec
        self.n_new += 1
        self.wall_new += rec["wall"]
        self.write(rec)
        return rec


def cls_of(ev, p):
    return classify(ev.cache[p], ev.cfg["t_end"])["cls"]


def pair_tol(c1, c2, tol, tol_f):
    """tol for every pair with a D or W member (and for H|U, U|W); max(tol, tol_f) for F|H and F|U."""
    s = {c1, c2}
    return max(tol, tol_f) if "F" in s and not s & {"D", "W"} else tol


def refine(ev, tol, cap, log=print, tol_f=TOL_F):
    """Bisect every adjacent pair of evolved points whose classes differ, until each such pair is <= its tolerance
    (pair_tol) wide relative to the upper point, or cap refine evolutions were spent. Returns the pairs left too wide."""
    spent = sum(1 for r in ev.cache.values() if r["stage"] == "refine")
    while True:
        ps = sorted(ev.cache)
        cl = {p: cls_of(ev, p) for p in ps}
        wide = [(a, b) for a, b in zip(ps, ps[1:])
                if cl[a] != cl[b] and (b - a) / b > pair_tol(cl[a], cl[b], tol, tol_f)]
        if not wide or spent >= cap:
            return wide
        for a, b in wide:
            if spent >= cap:
                break
            mid = 0.5 * (a + b)
            if not a < mid < b:
                continue
            rec = ev(mid, "refine")
            spent += 1
            c = classify(rec, ev.cfg["t_end"])
            log(f"  refine p {mid!r} [{cl[a]}|{cl[b]}] -> {c['cls']} status {rec['status']} wall {rec['wall']:.1f}")


def boundaries(ev):
    """Adjacent pairs of evolved points with different classes: (p_lo, p_hi, class_lo, class_hi, relative width)."""
    ps = sorted(ev.cache)
    cl = {p: cls_of(ev, p) for p in ps}
    return [(a, b, cl[a], cl[b], (b - a) / b) for a, b in zip(ps, ps[1:]) if cl[a] != cl[b]]


def initial_energies(p, B, dx, Lg=None, rmax=30.0, n=2, rg=2.0, dg=0.7):
    """W_N, W_G of the data at t = 0 with the constraint's a (trapezoid, as horizon_diag), and their flat-space ratio."""
    Lg = LG_PER_DX * dx if Lg is None else Lg
    r = admix.make_grid(dx, Lg, rmax)
    chi, X, Pt = admix.initial_data(r, p, B, rg=rg, dg=dg)
    N = r.shape[0]
    a, alpha, mu = np.ones(N), np.ones(N), np.zeros(N)
    admix.solve_constraints(r, chi, X, Pt, float(n), a, alpha, mu, admix.make_pw(r, n), np.array([1.0, -1.0]),
                            np.array([1.0, -1.0]), 0)

    def integ(f):
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(r)))

    wn, wg = 2.0 * r ** n * X[0] ** 2 / a ** 2, 2.0 * r ** n * X[1] ** 2 / a ** 2
    WN, WG = integ(wn), integ(wg)
    flat = integ(2.0 * r ** n * X[1] ** 2) / integ(2.0 * r ** n * X[0] ** 2)
    return dict(WN=WN, WG=WG, ratio=WG / WN if WN > 0 else float("inf"), ratio_flat=flat, mmax0=float(mu.max()))


def cfg_from(o, dx, cfl):
    extra = {"mutate": o["mutate"]} if "mutate" in o else {}
    if "proportional" in o:
        extra.update(rg=3.0, dg=1.0)
    return make_cfg(dx, cfl, **extra)


def run_job(o):
    B, dx = float(o["B"]), float(o["dx"])
    cfl = float(o.get("cfl", 0.3))
    cfg = cfg_from(o, dx, cfl)
    ps = [float(x) for x in o["ps"].split(",")] if o.get("ps") else []
    ev = Evaluator(B, cfg, o.get("out"))
    tol, cap, tol_f = float(o.get("tol", TOL)), int(o.get("cap", CAP)), float(o.get("tolf", TOL_F))
    t0 = time.time()
    print(f"B {B} dx {dx} Lg {cfg['Lg']} cfl {cfl} points {len(ps)} tol {tol} tolf {tol_f} cap {cap} out {o.get('out')}", flush=True)
    for p in ps:
        rec = ev(p, "grid")
        c = classify(rec, cfg["t_end"])
        print(f"  grid p {p!r} status {rec['status']} t {rec['t']:.4f} peak {rec['peak']:.4f} class {c['cls']} "
              f"wall {rec['wall']:.1f} ({c['why']})", flush=True)
    wide = [] if o.get("norefine") else refine(ev, tol, cap, log=lambda s: print(s, flush=True), tol_f=tol_f)
    out = dict(kind="result", B=B, dx=dx, cfl=cfl, tol=tol, tol_f=tol_f, cap=cap, evals_new=ev.n_new, wall_new=ev.wall_new,
               wall_session=time.time() - t0, wide=[list(w) for w in wide],
               boundaries=[list(b) for b in boundaries(ev)])
    ev.write(out)
    print(json.dumps(out), flush=True)
    sys.exit(1 if wide else 0)


def run_one(o):
    B, p, dx = float(o["B"]), float(o["p"]), float(o["dx"])
    cfg = cfg_from(o, dx, float(o.get("cfl", 0.3)))
    ev = Evaluator(B, cfg, o.get("out"))
    rec = ev(p, "one")
    print(json.dumps(dict(rec=rec, cls=classify(rec, cfg["t_end"]))), flush=True)


def run_cls(paths):
    for path in paths:
        with open(path) as f:
            lines = [json.loads(x) for x in f if x.strip()]
        t_end = lines[0]["cfg"].get("t_end", 15.0)
        for rec in lines[1:]:
            if rec.get("kind") == "eval":
                c = classify(rec, t_end)
                print(f"{os.path.basename(path)} B {rec['B']} p {rec['p']!r} {c['cls']} {c['why']}")


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("job", "one", "cls", "grid"):
        print(__doc__)
        sys.exit(2)
    if sys.argv[1] == "grid":
        print("B", ",".join(f"{b:g}" for b in GRID_B))
        print("p", ",".join(f"{p:g}" for p in GRID_P))
        return
    if sys.argv[1] == "cls":
        run_cls(sys.argv[2:])
        return
    o = parse(sys.argv[2:])
    (run_job if sys.argv[1] == "job" else run_one)(o)


if __name__ == "__main__":
    main()
