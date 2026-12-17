"""B5 control (#18): canonical sign (eps = +1) with V >= 0 has no regular AF static member; phantom (eps = -1) does.

Why: with V >= 0 and eps = +1, mu = K + V >= 0, so the positive energy theorem gives M >= 0, while the Komar
identity M = -2 int N V dV_g <= 0 holds for every static solution, so M = 0 and the solution is flat.
This script is the numerical control: 200 random V >= 0 profiles of compact support (half non-increasing, half
arbitrary) are solved with both signs.  valid = solver reaches r = 1e3 R_support without horizon or N -> 0, K >= 0
and 1 - 2m/r > 0 on the grid, and the lapse is flat at the end (|change in ln N over the last decade| <= 0.01).
Pass: 0 valid for eps = +1, at least 1 valid for eps = -1.   usage: python3 scalar_shell18_b5.py [--mutate=eps]
"""
import sys
import warnings
from collections import Counter

import numpy as np

import scalar_shell18_lib as L

warnings.simplefilter("ignore")
np.seterr(all="ignore")
MUT = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NPROF, NNODE = 200, 7


def profile(rng, k):
    rn = np.concatenate([[1e-3], np.sort(np.exp(rng.uniform(np.log(0.05), np.log(2.0), NNODE - 1))), [2.6]])
    amp = 10 ** rng.uniform(-2.5, 0.3)
    v = amp * rng.uniform(0, 1, NNODE)
    if k % 2 == 0:
        v = np.sort(v)[::-1]
    return rn, np.concatenate([v, [0.0]])


def classify(eps, rn, nv):
    Vf, dVf = L.pl_profile(rn, nv)
    eps_solver = -eps if MUT == "eps" else eps
    out = L.solve_segments(eps_solver, Vf, dVf, rn[1:], rn[0], rn[-1] * 1e3, nseg=150, n_ext=250, rtol=1e-9)
    if out is None:
        return "solver stopped (horizon, N -> 0 or overflow)", None
    r, y = out
    d = L.diagnostics(r, y, Vf, eps=eps_solver)
    if d is None:
        return "K < 0 or 1 - 2m/r <= 0", None
    lnN = np.log(d["N"])
    i = np.searchsorted(r, r[-1] / 10)
    if abs(lnN[-1] - lnN[i]) > 0.01:
        return "lapse not flat at the end", d
    return "valid", d


if __name__ == "__main__":
    rng = np.random.default_rng(18)
    profs = [profile(rng, k) for k in range(NPROF)]
    res = {}
    for eps in (+1, -1):
        cnt, valid, why_all = Counter(), [], []
        for rn, nv in profs:
            why, d = classify(eps, rn, nv)
            cnt[why] += 1
            why_all.append(why)
            if why == "valid":
                valid.append(d)
        res[eps] = (cnt, valid, why_all)
        print(f"eps = {eps:+d} ({'canonical' if eps == 1 else 'phantom'}):")
        for k, v in cnt.most_common():
            print(f"   {v:4d}  {k}")
        for d in valid[:5]:
            print(f"   valid member: M_adm {d['Madm']:+.4e}, M_komar {d['Mk']:+.4e}, E- {d['Em']:.4e}, "
                  f"psi_min {d['psi'].min():.3f}")
    pair = Counter(res[+1][2][i] for i in range(NPROF) if res[-1][2][i] == "valid")
    print("canonical outcome on the profiles where the phantom member is valid:", dict(pair))
    nvc, nvp = len(res[+1][1]), len(res[-1][1])
    ok1, ok2 = nvc == 0, nvp >= 1
    print(("PASS " if ok1 else "FAIL ") + f"canonical: {nvc} valid of {NPROF} (required 0)")
    print(("PASS " if ok2 else "FAIL ") + f"phantom: {nvp} valid of {NPROF} (required >= 1)")
    print("mutation:", MUT)
    sys.exit(0 if ok1 and ok2 else 1)
