"""Search for static phantom-scalar members with V >= 0 and a free (not monotone) profile, maximizing
J = |M| / E_- at a given compression.

usage: python3 scalar_shell18_search_free.py TARGET_PSI_MIN SEED --seedfrom=search_X.jsonl [--maxiter=N] [--out=FILE]

Same nodes, solver, validity test and cost as scalar_shell18_search.py.  V at nodes 0..10 is exp(theta), any shape
(V >= 0, V = 0 at the last node); K >= 0 is not automatic, so a member with K < 0 is invalid.  A random free profile is
almost always invalid, so the initial population is the monotone record's profile with log-normal noise (sigma 0.3);
its first member is the record itself.  The record is written once at the end, with nodes_V.
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import differential_evolution

import scalar_shell18_search as S

S.profile = lambda th: np.concatenate([np.exp(th), [0.0]])      # S.member looks profile up in its own module
NFREE = len(S.RN) - 1


def run(target, seed, maxiter, seedrec, pop=10):
    def cost(th):
        d = S.member(th)
        if d is None:
            return 10.0
        return -S.jval(d) + 30 * (d["psi"].min() - target) ** 2

    rng = np.random.default_rng(seed)
    th0 = np.log(np.maximum(np.array(seedrec["nodes_V"])[:NFREE], np.exp(-9)))
    lo, hi = -9.0, 4.0
    init = np.clip(th0 + rng.normal(0, 0.3, (pop * NFREE, NFREE)), lo, hi)
    init[0] = np.clip(th0, lo, hi)
    t0 = time.time()
    res = differential_evolution(cost, [(lo, hi)] * NFREE, popsize=pop, maxiter=maxiter, seed=seed, tol=1e-7,
                                 polish=False, init=init)
    d = S.member(res.x, hi=True)
    rec = dict(kind="free", target=target, seed=seed, maxiter=maxiter, nfev=int(res.nfev),
               seconds=round(time.time() - t0), seeded_from_J=seedrec.get("J"), theta=res.x.tolist(),
               nodes_r=S.RN.tolist(), nodes_V=S.profile(res.x).tolist())
    if d is None:
        rec["valid"] = False
    else:
        rec.update(valid=True, J=S.jval(d), psi_min=float(d["psi"].min()), M_adm=d["Madm"], M_komar=d["Mk"],
                   E_minus=d["Em"], E_plus=d["Ep"], resid=d["resid"], K_min=float(d["K"].min()),
                   N_center=float(d["N"][0]))
    return rec


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    target, seed = float(args[0]), int(args[1])
    seedrec = [json.loads(line) for line in open(opts["seedfrom"]) if line.strip()][-1]
    rec = run(target, seed, int(opts.get("maxiter", 40)), seedrec)
    print(json.dumps(rec))
    if "out" in opts:
        with open(opts["out"], "a") as f:
            f.write(json.dumps(rec) + "\n")
