#!/usr/bin/env python3
"""How well R4's fade fit can tell the slope 0.27308 from 0 at the scatter of the real W_psi/w data (post hoc measurement).

    python3 admix_r4_power.py ANALYZE.json FILE.jsonl [--N=2000] [--mutate=slope_sign]

The fade fit of admix_analyze.py (periodic fit, err = max(standard error, spread over windows)) is run N times on planted
q = exp(s ln(delta) + c + noise) at the delta values the real file used, with the noise a normal in ln q with the
residual rms the real fit had. For truth s = 0.27308 it prints how often |s_fit - 0.27308| <= err (the R4 test without
its resolution and threshold parts), and for truth s = 0 how often that same test passes. No rule is changed by it.
The planted check at zero noise must give the planted slope to 1e-9; if not, the script exits 1. `--mutate=slope_sign`
fits with the sign of the planted slope flipped, and that check must fire.
"""
import json
import math
import sys

import numpy as np

import admix_analyze as an

S_REF = 0.27308


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    n_runs = int(o.get("N", 2000))
    mut = o.get("mutate", "none")
    summ = json.load(open(args[0]))[0]
    cfg, evals, res = an.load(args[1])
    dx = cfg["cfg"]["dx"]
    _, sup = an.ladder_points(evals, res["pstar"], dx)
    du = np.array([d for d, e in sup])
    hz = [an.hz_at(e, 0.99) for d, e in sup]
    Rh = np.array([h["Rh"] if h else np.nan for h in hz])
    ok = np.array([h is not None for h in hz]) & (Rh >= an.KAPPA_RH * dx) & (du <= an.DELTA_TOP)
    d = np.sort(du[ok])[::-1]
    period = summ["Delta"] / an.REF[2]["gamma"]
    rms = summ["fade_psi"]["rms"]
    print(f"{args[1]}: {len(d)} resolved points, delta {d.max():.2e} to {d.min():.2e}, real fit rms {rms:.3f} (ln units), "
          f"real slope {summ['fade_psi']['slope']:.4f} err {summ['fade_psi']['err']:.4f}")
    # zero-noise planted check
    s0 = 0.3 * (-1.0 if mut == "slope_sign" else 1.0)
    got = an.fit_power(d, np.exp(s0 * np.log(d) + 1.0), period)["slope"]
    if abs(got - 0.3) > 1e-9:
        print(f"FAILED planted noise-free check: fitted {got:.12f}, planted 0.3")
        sys.exit(1)
    print("ok planted noise-free check: slope recovered to 1e-9")
    rng = np.random.default_rng(45)
    for s_true in (S_REF, 0.0):
        hits, slopes, errs = 0, [], []
        for _ in range(n_runs):
            q = np.exp(s_true * np.log(d) - 3.0 + rng.normal(0.0, rms, len(d)))
            r = an.fit_power(d, q, period)
            slopes.append(r["slope"])
            errs.append(r["err"])
            hits += abs(r["slope"] - S_REF) <= r["err"]
        print(f"truth s = {s_true:.5f}: |s_fit - {S_REF}| <= err in {hits} of {n_runs} runs; fitted slope mean "
              f"{np.mean(slopes):.4f} sd {np.std(slopes):.4f}; err median {np.median(errs):.4f}")


if __name__ == "__main__":
    main()
