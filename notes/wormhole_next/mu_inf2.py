#!/usr/bin/env python3
"""mu_inf, second attempt (notes/wormhole_next/mu_inf2.md, #33).

    python3 mu_inf2.py --stage=noise [--mutate=bump_point]

This file holds the stages in the order they were written. The design and pass criteria are in mu_inf2.md.

Stage noise: how smooth the real data are. It fits low-degree polynomials to subsets of the records and prints the
residual at each point. It never extrapolates and never prints a fitted limit. The noise model of the
planted test is two constants, NOISE_LO and NOISE_HI. Each must bound the largest residual of its records and be at
most twice it; the stage exits 1 if not. Mutations: bump_point (one record moved by 1e-4), noise_lo_x10.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mu_inf import load  # noqa: E402  (the selection rule of mu_inf.py: mode 1, unplanted, D >= 16, ratio < 1e-4)

RECORDS = [os.path.join(HERE, f) for f in ("ghost_mu.jsonl", "ghost_mu2.jsonl")]
NOISE_LO = 1e-7  # sigma of the records at D <= D_SPLIT
NOISE_HI = 8e-6  # sigma of the records at D >= D_SPLIT
D_SPLIT = 62.0


def data():
    D, y = load(RECORDS, 16.0, 1e-4)
    return D, y


def smooth_residuals(D, y, sel, deg):
    """residuals of a degree-deg polynomial in t = 1/(D - 2), fitted to the records `sel`, at all those records"""
    t = 1.0 / (D - 2.0)
    tt = t[sel]
    x = (tt - tt.mean()) / (tt.max() - tt.min())
    c = np.polyfit(x, y[sel], deg)
    return y[sel] - np.polyval(c, x)


def stage_noise(mutate):
    D, y = data()
    noise_lo, noise_hi = NOISE_LO, NOISE_HI
    if mutate == "bump_point":
        y = y.copy()
        y[list(D).index(60.002)] += 1e-4
    elif mutate == "noise_lo_x10":
        noise_lo *= 10
    print(f"data: {len(D)} records, D = {[float(d) for d in D]}")
    lo = D <= 60.1
    hi = D >= 67.0
    r5 = smooth_residuals(D, y, lo, 5)
    print("D <= 60 about its own degree-5 polynomial in 1/n (8 points, 2 degrees of freedom):")
    for d, r in zip(D[lo], r5):
        print(f"    D = {d:8.4f}  residual {r:+.2e}")
    s45 = D >= 45.0
    r4 = smooth_residuals(D, y, s45, 4)
    print("D >= 45 about the degree-4 polynomial fitted to them (8 points, 3 degrees of freedom):")
    for d, r in zip(D[s45], r4):
        print(f"    D = {d:8.4f}  residual {r:+.2e}")
    for deg in (3, 5, 6):
        r = smooth_residuals(D, y, D >= 45.0, deg) if deg < 6 else smooth_residuals(D, y, np.ones(len(D), bool), deg)
        top = r[-3:]
        print(f"the three highest D about a degree-{deg} polynomial fitted to {'D >= 45' if deg < 6 else 'all'}: "
              f"{', '.join(f'{v:+.1e}' for v in top)}")
    lo_max = float(np.abs(r5).max())
    hi_max = float(np.abs(r4[D[s45] >= 67.0]).max())
    print(f"model NOISE_LO {noise_lo:.1e} must lie in [{lo_max:.2e}, {2 * lo_max:.2e}], NOISE_HI {noise_hi:.1e} "
          f"in [{hi_max:.2e}, {2 * hi_max:.2e}] (it bounds the largest residual and is at most twice it)")
    ok = (lo_max <= noise_lo <= 2 * lo_max) and (hi_max <= noise_hi <= 2 * hi_max)
    print(f"{'PASS' if ok else 'FAIL'}  the data give the noise model's two constants")
    return 0 if ok else 1


def main():
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    stage = opts.get("stage", "")
    mutate = opts.get("mutate", "")
    if stage == "noise":
        sys.exit(stage_noise(mutate))
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    main()
