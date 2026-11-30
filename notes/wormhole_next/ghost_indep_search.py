#!/usr/bin/env python3
"""Zero search, stability study (K7) and l-term mutation (K8) of issue #365.  Every evaluation is appended to a jsonl.

    ghost_indep_search.py real --D 4 --ell 1 --lo -3.0 --hi 0.1 --step 0.05
    ghost_indep_search.py find --D 4 --ell 1 --rect -3.0 0.1 -0.91 0.91
    ghost_indep_search.py k7   --D 4 --ell 1 --zero -1.5 0.0 [--lscale 1.001]

Output goes to <raw>/I365-mac/zeros/<tag>.jsonl (events) and the evaluations to <tag>_evals.jsonl; stdout is the log.
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ghost_indep as gi  # noqa: E402
from ghost_indep_check import STATES, MU0  # noqa: E402

RAW = os.path.expanduser("~/Source/negative-mass-raw/I365-mac")
FLOOR = 1e-10   # f64 floor of the signed sigma (README A5)


def emit(path, **kw):
    kw["t"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(path, "a") as fh:
        fh.write(json.dumps(kw) + "\n")


def base_kw(a):
    return dict(xm=a.xm, u0=a.u0, K=a.K, x0=a.x0)


def make(a, mutate=None, kf=None, rtol=None, **over):
    kw = base_kw(a)
    kw.update({k: v for k, v in over.items() if k in ("xm", "u0", "K", "x0")})
    bg = gi.Background(STATES[a.D], Kh=max(80, kw["K"] + 2))   # the horizon start reads K + 2 series coefficients
    r = rtol if rtol is not None else a.rtol
    G = gi.Ghost(bg, a.ell, kf=kf if kf is not None else a.kf, mutate=mutate, rtol=r, atol=r / 10.0)
    return bg, G, kw


def refine(G, kw, z0, evlog=None, tag=""):
    """Refine a zero near z0 (a real zero by Brent on the signed sigma, a complex one by Muller)."""
    if abs(z0.imag) < 1e-9:
        f = lambda mu: G.signed_sigma(mu, **kw)
        h = 2e-3
        for _ in range(8):
            lo, hi = z0.real - h, z0.real + h
            flo, fhi = f(lo), f(hi)
            if flo * fhi < 0:
                z = brentq(f, lo, hi, xtol=1e-14, rtol=1e-14)
                return complex(z), 0, None
            h *= 2
        return None, 0, None
    ev = gi.Evaluator(G, log=evlog, tag=tag, **kw)
    near = [m for k, m in G.poles_in(z0.real - 1.5, z0.real + 1.5, z0.imag - 1.5, z0.imag + 1.5)]
    ref = ev.ld(z0)
    f0 = np.prod([z0 - q for q in near]) if near else 1.0

    def Hf(z):
        return ev.H(z, ref) * (np.prod([z - q for q in near]) if near else 1.0) / f0
    h = 2e-3
    z, res, it = gi.muller(Hf, z0 - h, z0 + 0.3j * h, z0 + h * (0.7 + 0.5j), tol=1e-13)
    return z, it, ev.maxtail


def cmd_real(a):
    tag = a.tag or "D%g_l%d_kf%d_real" % (a.D, a.ell, a.kf)
    ev_path = os.path.join(a.raw, "zeros", tag + ".jsonl")
    bg, G, kw = make(a)
    grid = np.arange(a.hi, a.lo - 1e-12, -a.step)
    vals = []
    print("real scan D %g l %d kf %d: %d points, %s" % (a.D, a.ell, a.kf, len(grid), kw), flush=True)
    for mu in grid:
        t = time.time()
        v = G.signed_sigma(mu, **kw)
        vals.append(v)
        emit(ev_path, ev="scan", mu=float(mu), sigma=float(v), D=a.D, ell=a.ell, kf=a.kf, **kw)
        print("  %.4f  % .4e  (%.1f s)" % (mu, v, time.time() - t), flush=True)
    f = lambda mu: G.signed_sigma(mu, **kw)
    pl = [(k, m) for k, m in G.poles(40) if abs(m.imag) < 1e-9 and a.lo - 0.1 <= m.real <= a.hi + 0.1]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0:
            z = brentq(f, grid[i + 1], grid[i], xtol=1e-14, rtol=1e-14)
            s = abs(f(z))
            nb = max(abs(vals[i]), abs(vals[i + 1]))
            # README A5: both neighbors below the f64 floor 1e-10 of sigma -> noise; else pole if a computed pole is
            # within 1e-6; else a zero candidate (counted only by the winding and Muller of section 4a)
            kind = "noise" if nb < FLOOR else ("pole" if any(abs(m.real - z) < 1e-6 for k, m in pl) else "candidate")
            emit(ev_path, ev="root", mu=float(z), sigma=float(s), neighbors=float(nb), kind=kind, D=a.D, ell=a.ell,
                 kf=a.kf, **kw)
            print("ROOT %.12f |sigma| %.2e neighbors %.2e %s" % (z, s, nb, kind), flush=True)
    print("computed real poles in range:", sorted("%.6f" % m.real for k, m in pl), flush=True)
    resolved = [float(g) for g, v in zip(grid, vals) if abs(v) >= FLOOR]
    print("sigma >= %.0e on the grid from %.3f down to %.3f" % (FLOOR, max(resolved), min(resolved)) if resolved else "none",
          flush=True)


def cmd_find(a):
    tag = a.tag or "D%g_l%d_kf%d_find_%g_%g" % (a.D, a.ell, a.kf, a.rect[0], a.rect[1])
    ev_path = os.path.join(a.raw, "zeros", tag + ".jsonl")
    bg, G, kw = make(a)
    ev = gi.Evaluator(G, log=os.path.join(a.raw, "zeros", tag + "_evals.jsonl"), tag=tag, **kw)
    re0, re1, im0, im1 = a.rect
    P = G.poles_in(re0, re1, im0, im1, kmax=60)
    print("find D %g l %d kf %d rect %s: %d poles inside" % (a.D, a.ell, a.kf, a.rect, len(P)), flush=True)
    emit(ev_path, ev="poles", poles=[[k, m.real, m.imag] for k, m in P])
    zs, bad = gi.find_zeros(ev, re0, re1, im0, im1, poles=[m for k, m in P], min_size=a.min_size,
                            log=lambda d: emit(ev_path, ev="cell", **d))
    for z, res, it, inside in zs:
        emit(ev_path, ev="zero", re=z.real, im=z.imag, res=float(res), it=it, inside=bool(inside))
    emit(ev_path, ev="done", n_zero=len(zs), bad=[list(map(str, b)) for b in bad], neval=ev.neval, maxtail=ev.maxtail)
    print("zeros:", [(round(z.real, 10), round(z.imag, 10)) for z, *_ in zs], "unresolved", bad, "evals", ev.neval,
          "max tail %.1e" % ev.maxtail, flush=True)


def cmd_k7(a):
    tag = a.tag or "D%g_l%d_kf%d_k7_%g_%g" % (a.D, a.ell, a.kf, a.zero[0], a.zero[1])
    ev_path = os.path.join(a.raw, "zeros", tag + ".jsonl")
    z0 = complex(*a.zero)
    variations = [("base", {}), ("xm0.4", dict(xm=0.4)), ("xm0.6", dict(xm=0.6)), ("u0=0.3,K80", dict(u0=0.3, K=80)),
                  ("K60", dict(K=60)), ("x0=1e-7", dict(x0=1e-7)), ("rtol1e-11", dict(rtol=1e-11)),
                  ("rtol1e-13", dict(rtol=1e-13)), ("kf51", dict(kf=51)), ("kf57", dict(kf=57))]
    if a.lscale != 1.0:
        variations = [("base", {})]
    if a.D >= 5:   # README A6: base u0 0.2 / K 60; variations in place of u0 0.3 and kf 51, 57
        variations = [("base", {}), ("xm0.4", dict(xm=0.4)), ("xm0.6", dict(xm=0.6)), ("u0=0.1,K40", dict(u0=0.1, K=40)),
                      ("K80", dict(K=80)), ("x0=1e-7", dict(x0=1e-7)), ("rtol1e-11", dict(rtol=1e-11)),
                      ("rtol1e-13", dict(rtol=1e-13)), ("kf39", dict(kf=39)), ("kf43", dict(kf=43))]
    res = []
    done = {}
    if a.resume and os.path.exists(ev_path):   # variations already run under this tag are reused, not recomputed
        for line in open(ev_path):
            r = json.loads(line)
            if r.get("ev") == "k7" and r.get("z") is not None:
                done[r["name"]] = (complex(*r["z"]), bool(r.get("used")))
    for name, over in variations:
        if name in done:
            zz, used = done[name]
            if used:
                res.append((name, zz))
            print("  %-12s %.12f %+.12fi  reused, %s" % (name, zz.real, zz.imag, "used" if used else "NOT USED"), flush=True)
            continue
        t = time.time()
        mut = {"lscale": a.lscale} if a.lscale != 1.0 else None
        bg, G, kw = make(a, mutate=mut, **over)
        z, it, tail = refine(G, kw, z0, evlog=os.path.join(a.raw, "zeros", tag + "_evals.jsonl"), tag=name)
        ok = z is not None and (tail is None or tail <= 1e-12)
        emit(ev_path, ev="k7", name=name, z=None if z is None else [z.real, z.imag], tail=tail, used=bool(ok),
             lscale=a.lscale, D=a.D, ell=a.ell, kf=over.get("kf", a.kf), **{k: v for k, v in kw.items()})
        print("  %-12s %s  tail %s  %s  (%.0f s)" % (name, "none" if z is None else "%.12f %+.12fi" % (z.real, z.imag),
                                                       "-" if tail is None else "%.1e" % tail, "used" if ok else "NOT USED",
                                                       time.time() - t), flush=True)
        if ok:
            res.append((name, z))
    zs = np.array([z for n, z in res])
    spread = float(np.max(np.abs(zs - zs[0]))) if len(zs) else float("nan")
    emit(ev_path, ev="k7_spread", spread=spread, n=len(res), lscale=a.lscale)
    print("K7 spread over %d variations: %.3e  (bar 1e-7: %s)" % (len(res), spread, "resolved" if spread <= 1e-7 else "unresolved"),
          flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["real", "find", "k7"])
    ap.add_argument("--D", type=float, required=True)
    ap.add_argument("--ell", type=int, required=True)
    ap.add_argument("--kf", type=int, default=63)
    ap.add_argument("--xm", type=float, default=0.5)
    ap.add_argument("--u0", type=float, default=0.1)
    ap.add_argument("--K", type=int, default=40)
    ap.add_argument("--x0", type=float, default=1e-6)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--lo", type=float, default=-3.0)
    ap.add_argument("--hi", type=float, default=0.1)
    ap.add_argument("--step", type=float, default=0.05)
    ap.add_argument("--rect", type=float, nargs=4)
    ap.add_argument("--zero", type=float, nargs=2)
    ap.add_argument("--lscale", type=float, default=1.0)
    ap.add_argument("--min-size", dest="min_size", type=float, default=0.04)
    ap.add_argument("--tag")
    ap.add_argument("--resume", action="store_true", help="k7: reuse the variations already in the tag's jsonl")
    ap.add_argument("--raw", default=RAW)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.raw, "zeros"), exist_ok=True)
    {"real": cmd_real, "find": cmd_find, "k7": cmd_k7}[a.cmd](a)


if __name__ == "__main__":
    main()
