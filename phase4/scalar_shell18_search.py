"""Search for static phantom-scalar members with V >= 0 that maximize J = |M| / E_- at a given compression.

usage: python3 scalar_shell18_search.py TARGET_PSI_MIN SEED [--maxiter=N] [--out=FILE.json]

V(r) is piecewise linear on fixed nodes and non-increasing (V >= 0, V = 0 beyond the last node), so K >= 0
by construction (g' = -V' (r^2 N)^2 >= 0).  A member is valid when 1 - 2m/r > 0, N > 0 out to the cutoff.
The cost is -J + 30 (psi_min - target)^2.  This is a search, not a supremum.  The best vector is
re-evaluated at high resolution and written to the JSON file (one record per run).
"""
import json
import warnings
import sys
import time

import numpy as np
from scipy.optimize import differential_evolution

import scalar_shell18_lib as L

RN = np.concatenate([[1e-3], np.geomspace(0.05, 2.0, 10), [2.6]])
NPAR = len(RN) - 1


def profile(th):
    inc = np.exp(th)
    v = np.cumsum(inc[::-1])[::-1]
    return np.concatenate([v, [0.0]])


def member(th, hi=False):
    nv = profile(th)
    Vf, dVf = L.pl_profile(RN, nv)
    kw = dict(nseg=3000, n_ext=2000, rtol=1e-12) if hi else dict(nseg=150, n_ext=250, rtol=1e-9)
    rmax = RN[-1] * (1e5 if hi else 1e3)
    out = L.solve_segments(-1, Vf, dVf, RN[1:], RN[0], rmax, **kw)
    if out is None:
        return None
    return L.diagnostics(out[0], out[1], Vf)


def jval(d):
    return abs(d["Madm"]) / d["Em"]


def run(target, seed, maxiter, pop=10):
    def cost(th):
        d = member(th)
        if d is None:
            return 10.0
        return -jval(d) + 30 * (d["psi"].min() - target) ** 2

    t0 = time.time()
    res = differential_evolution(cost, [(-9, 2)] * NPAR, popsize=pop, maxiter=maxiter, seed=seed, tol=1e-7,
                                 polish=False)
    d = member(res.x, hi=True)
    rec = dict(target=target, seed=seed, maxiter=maxiter, nfev=int(res.nfev), seconds=round(time.time() - t0),
               theta=res.x.tolist(), nodes_r=RN.tolist(), nodes_V=profile(res.x).tolist())
    if d is None:
        rec["valid"] = False
    else:
        rec.update(valid=True, J=jval(d), psi_min=float(d["psi"].min()), M_adm=d["Madm"], M_komar=d["Mk"],
                   E_minus=d["Em"], E_plus=d["Ep"], resid=d["resid"], K_min=float(d["K"].min()),
                   N_center=float(1 / d["N"][0] ** 0 * d["N"][0]))
    return rec


warnings.simplefilter("ignore")
np.seterr(all="ignore")

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    target, seed = float(args[0]), int(args[1])
    rec = run(target, seed, int(opts.get("maxiter", 40)))
    print(json.dumps(rec))
    if "out" in opts:
        with open(opts["out"], "a") as f:
            f.write(json.dumps(rec) + "\n")
