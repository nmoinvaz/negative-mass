#!/usr/bin/env python3
"""mu_inf, second attempt (notes/wormhole_next/mu_inf2.md, #33).

    python3 mu_inf2.py --stage=noise [--mutate=bump_point]
    python3 mu_inf2.py --stage=diagnose

This file holds the stages in the order they were written. The design and pass criteria are in mu_inf2.md.

Stage noise: how smooth the real data are. It fits low-degree polynomials to subsets of the records and prints the
residual at each point. It never extrapolates and never prints a fitted limit. The noise model of the
planted test is two constants, NOISE_LO and NOISE_HI. Each must bound the largest residual of its records and be at
most twice it; the stage exits 1 if not. Mutations: bump_point (one record moved by 1e-4), noise_lo_x10.
"""
import os
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 50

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


def sigma_of(D):
    """the noise model: NOISE_LO below D_SPLIT, NOISE_HI above"""
    return np.where(np.asarray(D) < D_SPLIT, NOISE_LO, NOISE_HI)


def wls(A, y, sig):
    """weighted least squares for y = A c with weights 1/sig, in 50-digit arithmetic: the coefficients"""
    Am = mp.matrix(A.tolist())
    W = mp.diag([mp.mpf(1) / mp.mpf(float(s)) ** 2 for s in sig])
    c = mp.lu_solve(Am.T * W * Am, Am.T * W * mp.matrix([float(v) for v in y]))
    return np.array([float(v) for v in c])


# the plant families: basis functions of t = 1/n, n = D - 2. The last one of T2, T4 and T5 is the one outside the
# polynomial class (index NONCLASS); the others are t .. t^4.
POLE_T = 0.12  # pole at t = -0.12, n = -8.3
FAMILY = {
    "T1": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 5],
    "T2": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 2 * np.log(1 / t)],
    "T4": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 3 / (1 + t / POLE_T)],
    "T5": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 2.5],
}
LIMITS = (-0.98, -1.00, -1.02)
FORCED = 1e-3  # the non-class term, when forced, is +-FORCED at the lowest D


def plant(fam, L0, D, y, sig, forced=0.0):
    """the model L0 + sum c_j phi_j(t) fitted (weights 1/sig) to the real y with L0 held; with `forced` != 0 the
    non-class term is held at forced * phi(t) / phi(t_max) and the other four are fitted. Returns the model on D."""
    t = 1.0 / (D - 2.0)
    phis = FAMILY[fam]
    cols = np.stack([f(t) for f in phis], 1)
    if forced == 0.0:
        c = wls(cols, y - L0, sig)
        return L0 + cols @ c
    nc = cols[:, 4] * forced / cols[np.argmax(t), 4]
    c = wls(cols[:, :4], y - L0 - nc, sig)
    return L0 + cols[:, :4] @ c + nc


def plants(D, y):
    """name -> (family, L0, forced, clean model values). T1 once per limit, T2/T4/T5 refitted and forced +-"""
    sig = sigma_of(D)
    out = {}
    for fam in ("T1", "T2", "T4", "T5"):
        for L0 in LIMITS:
            out[f"{fam}r@{L0:+.2f}"] = (fam, L0, 0.0, plant(fam, L0, D, y, sig))
            if fam != "T1":
                for sg in (1, -1):
                    out[f"{fam}f{'+' if sg > 0 else '-'}@{L0:+.2f}"] = (fam, L0, sg * FORCED, plant(fam, L0, D, y, sig, sg * FORCED))
    return out


def stage_diagnose():
    import mu_inf as old

    D, y = data()
    n = D - 2.0
    sig = sigma_of(D)
    print(f"data: {len(D)} records, D = {[float(d) for d in D]}")
    print("\nthe old estimator's nine fits (terms to 1/n^k, from the record `start`) on its own planted T1 models "
          "(unweighted 5-term fits to the real data, L held, no noise):")
    for L0 in (-1.00, -0.98, -1.02):
        _, c, res = old.fit(n, y, 5, L=L0)
        syn = L0 + sum(c[j - 1] * n ** -j for j in range(1, 6))
        mid, half, Ls = old.estimate(D, syn)
        print(f"  L0 {L0:+.2f}: midpoint {mid:+.5f} half-range {half:.5f}; max residual of the plant to the data {res:.1e}")
        print("      " + "  ".join(f"k{k}/D{d:.0f}:{L:+.4f}" for k, d, L, _ in Ls))
        _, c5, _ = old.fit(n, syn, 5)
        _, c6, _ = old.fit(n, syn, 6)
        print(f"      free 5-term fit {old.fit(n, syn, 5)[0]:+.6f}, free 6-term fit {old.fit(n, syn, 6)[0]:+.6f}")
    print("\nhow far apart the three T1 models are (weighted by the noise model, so in sigma units), and how large the "
          "misfit is when one is fitted with the limit of another held (5 terms):")
    t = 1.0 / n
    cols = np.stack([t ** j for j in range(1, 6)], 1)
    models = {L0: plant("T1", L0, D, y, sig) for L0 in LIMITS}
    for La in LIMITS:
        for Lb in LIMITS:
            if La == Lb:
                continue
            c = wls(cols, models[La] - Lb, sig)
            r = models[La] - Lb - cols @ c
            print(f"  model {La:+.2f} fitted with limit {Lb:+.2f}: max |residual| {np.abs(r).max():.2e}, "
                  f"max |residual|/sigma {np.abs(r / sig).max():.1f}, chi^2 {float(((r / sig) ** 2).sum()):.3g}")
    print("\nthe plants (residual of each to the real data):")
    for name, (fam, L0, forced, m) in plants(D, y).items():
        r = m - y
        print(f"  {name:12s} max |resid| {np.abs(r).max():.2e}  max |resid|/sigma {np.abs(r / sig).max():8.1f}")
    return 0


def main():
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    stage = opts.get("stage", "")
    mutate = opts.get("mutate", "")
    if stage == "noise":
        sys.exit(stage_noise(mutate))
    if stage == "diagnose":
        sys.exit(stage_diagnose())
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    main()
