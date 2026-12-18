"""Exact finite-D data for the charged symmetric wormhole's merge (merge_limit.md, sections 5 and 6): the pair of real
growth rates What = W_th a in the even sector on the real side of the merge, and the merge point eps2* read from them.

Near the merge the mismatch is a(W - m)^2 + b(eps2 - eps2*), so d(eps2) = (W_2 - W_1)^2 is analytic with a simple zero
at eps2* (charged_merge.py reads it from the complex side too). Here eps2* is the zero of d extrapolated from real
pairs only, at points eps2 = eps2*_guess (1 - delta) with delta falling in two stages (the second stage is centred on
the first stage's zero): the cubic through the nearest four points and the quartic through all five. Their difference is
the error of the reading, a spread over fit choices, not an enclosure.

Modes:
    python3 merge_roots.py merge OUT.csv D e_task_guess      eps2* at D; e_task = eps2 (D - 2)^2; CSV rows D, stage,
                                                              eps2, What_1, What_2, seconds
    python3 merge_roots.py pairs OUT.csv D e1 e2 ...         the real pairs at e = eps2 (D - 3)^2 = e1, e2, ... (the
                                                              scaled problem's variable); rows D, e, eps2, What_1,
                                                              What_2, seconds
    python3 merge_roots.py planted [--mutate=notsquared]     the extraction on synthetic pairs with a known eps2*

The scan for roots is on a grid of 80 points in [0.6, 1.4] sqrt(D - 3) (merge) or 120 points in [0.1, 1.6] sqrt(D - 3)
(pairs); a root is a sign change of the determinant that moves the even throat solution (charged_scan.py's rule), then
brentq to 1e-12 in What. A scan that does not find exactly two even roots stops with a message.

--scale2=F (merge mode) multiplies the stage-2 offsets by F (default 1, results unchanged): a repeat reading at other
points, with its own evaluation noise, to see how far a reading moves when the points move.

--mutate=notsquared (planted mode) extrapolates W_2 - W_1 instead of its square, a wrong analytic structure (square-root
at the merge), so the recovered eps2* must miss the planted one and the run exits 1.
"""
import csv
import sys
import time

import numpy as np
from scipy.optimize import brentq

DELTAS1 = (0.10, 0.06, 0.03, 0.015)
DELTAS2 = (0.032, 0.016, 0.008, 0.004, 0.002)
SCALE2 = 1.0


def real_pair(D, eps2, lo_f=0.6, hi_f=1.4, npts=80):
    import modes_general as mg
    n1 = D - 3
    w = mg.Wormhole(D, 0.0, eps2)
    grid = np.linspace(lo_f * np.sqrt(n1), hi_f * np.sqrt(n1), npts + 1)
    vals = [w.det(w.W2_of(h)) for h in grid]
    roots = []
    for (a, (fa, sa)), (b, (fb, sb)) in zip(zip(grid, vals), zip(grid[1:], vals[1:])):
        if np.sign(fa) != np.sign(fb):
            moved = [r0 for r0 in (0, 3) if sa["k"][(1, r0)] != sb["k"][(1, r0)]]
            if 0 in moved:
                roots.append(brentq(lambda h: w.det(w.W2_of(h))[0], a, b, xtol=1e-12))
    if len(roots) != 2:
        raise SystemExit(f"D = {D}, eps2 = {eps2}: {len(roots)} even roots in the scan, need 2: {roots}")
    return roots


def extrapolate(pts, squared=True):
    """zero of d(eps2) beyond the last point: cubic through the nearest four, quartic through all five (pts sorted by
    eps2); returns (cubic, quartic)"""
    es = np.array([p[0] for p in pts])
    d = np.array([(p[2] - p[1]) ** (2 if squared else 1) for p in pts])
    if not np.all(np.isfinite(d)):
        return [float("nan"), float("nan")]
    out = []
    for k, sl in ((3, slice(-4, None)), (4, slice(None))):
        x0 = es[-1]
        c = np.polyfit(es[sl] - x0, d[sl], k)
        rts = [r.real for r in np.roots(c) if abs(r.imag) < 1e-9 * abs(r) + 1e-30 and r.real > 0]
        out.append(x0 + (min(rts) if rts else float("nan")))
    return out


def merge_point(pair_fn, e_guess_eps2, writer=None, log=print, squared=True):
    stages = []
    pts1 = []
    for dl in DELTAS1:
        e2 = e_guess_eps2 * (1 - dl)
        t = time.time()
        a, b = pair_fn(e2)
        pts1.append((e2, a, b))
        if writer:
            writer(1, e2, a, b, time.time() - t)
        log(f"  stage 1 eps2 {e2:.10g}: What {a:.10f} {b:.10f} ({time.time() - t:.0f} s)")
    pts1.sort()
    es = np.array([p[0] for p in pts1])
    d = np.array([(p[2] - p[1]) ** (2 if squared else 1) for p in pts1])
    cq = np.polyfit(es - es[-1], d, 3)
    rts = [r.real for r in np.roots(cq) if abs(r.imag) < 1e-9 * abs(r) + 1e-30 and r.real > 0]
    first = es[-1] + (min(rts) if rts else float("nan"))
    if not np.isfinite(first):
        return float("nan"), float("nan"), first
    log(f"  stage 1 zero of d: eps2* = {first:.10g}")
    pts2 = []
    for dl in DELTAS2:
        e2 = first * (1 - dl * SCALE2)
        t = time.time()
        a, b = pair_fn(e2)
        pts2.append((e2, a, b))
        if writer:
            writer(2, e2, a, b, time.time() - t)
        log(f"  stage 2 eps2 {e2:.10g}: What {a:.10f} {b:.10f} ({time.time() - t:.0f} s)")
    pts2.sort()
    cub, qrt = extrapolate(pts2, squared)
    return cub, qrt, first


def planted_pair_fn(eps_star, noise=1e-11, seed=3):
    """synthetic real pairs with a known zero of d: d = (W_2 - W_1)^2 = A t + B t^2 + C t^3 + E t^4 + F t^5, t = eps2* -
    eps2 (scaled by eps2*, the sizes of the D = 20 pairs), midpoint linear in t"""
    rng = np.random.default_rng(seed)

    def fn(e2):
        t = (eps_star - e2) / eps_star
        d = 16.0 * t + 40.0 * t**2 - 300.0 * t**3 + 900.0 * t**4 - 2500.0 * t**5
        m = 4.0 + 7.0 * t - 20.0 * t**2
        h = np.sqrt(d) / 2 if d >= 0 else float("nan")
        return m - h + noise * rng.standard_normal(), m + h + noise * rng.standard_normal()

    return fn


def run_planted(mut):
    squared = mut != "notsquared"
    bad = []
    for eps_star in (0.0029156, 0.00098, 0.0137717):
        fn = planted_pair_fn(eps_star)
        cub, qrt, first = merge_point(fn, eps_star * 1.012, log=lambda s: None, squared=squared)
        spread = abs(cub - qrt)
        tol = max(2 * spread, 1e-9 * eps_star)
        ok = bool(abs(qrt - eps_star) <= tol and abs(cub - eps_star) <= tol)   # false for nan
        print(f"planted eps2* = {eps_star}: stage 1 {first:.10g}, cubic {cub:.10g}, quartic {qrt:.10g}; "
              f"recovered to {qrt / eps_star - 1:+.1e} relative, spread {spread / eps_star:.1e}  {'ok' if ok else 'FAIL'}")
        if not ok:
            bad.append(str(eps_star))
    print("PASS" if not bad else "FAIL: " + ", ".join(bad))
    sys.exit(1 if bad else 0)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = [a for a in sys.argv[1:] if a.startswith("--")]
    mut = next((f[9:] for f in flags if f.startswith("--mutate=")), None)
    sc = next((f[9:] for f in flags if f.startswith("--scale2=")), None)
    if sc is not None:
        global SCALE2
        SCALE2 = float(sc)
    if mut not in (None, "notsquared") or [f for f in flags if not f.startswith(("--mutate=", "--scale2="))]:
        sys.exit("usage: merge_roots.py merge|pairs|planted ... [--mutate=notsquared] [--scale2=F]")
    if args[0] == "planted":
        run_planted(mut)
    out, D = args[1], int(args[2])
    with open(out, "a", newline="") as fh:
        wr = csv.writer(fh)
        if args[0] == "merge":
            e_guess = float(args[3]) / (D - 2) ** 2
            t0 = time.time()
            cub, qrt, first = merge_point(
                lambda e2: tuple(real_pair(D, e2)), e_guess,
                writer=lambda st, e2, a, b, sec: (wr.writerow([D, st, f"{e2:.12g}", f"{a:.10f}", f"{b:.10f}", f"{sec:.0f}"]),
                                                 fh.flush()),
                log=lambda s: print(s, flush=True))
            print(f"D = {D}: eps2* = {qrt:.10g} (quartic), {cub:.10g} (cubic), spread {abs(cub - qrt):.2e}; "
                  f"eps2* (D - 2)^2 = {qrt * (D - 2) ** 2:.8f}, spread {abs(cub - qrt) * (D - 2) ** 2:.2e}; "
                  f"{time.time() - t0:.0f} s", flush=True)
        elif args[0] == "pairs":
            for ev in args[3:]:
                e = float(ev)
                e2 = e / (D - 3) ** 2
                t = time.time()
                a, b = real_pair(D, e2, 0.1, 1.6, 120)
                wr.writerow([D, ev, f"{e2:.12g}", f"{a:.10f}", f"{b:.10f}", f"{time.time() - t:.0f}"])
                fh.flush()
                print(f"D = {D}, e = {e}: What {a:.10f} {b:.10f}, What^2 {a * a:.8f} {b * b:.8f} ({time.time() - t:.0f} s)",
                      flush=True)
        else:
            sys.exit("usage: merge_roots.py merge|pairs|planted ...")


if __name__ == "__main__":
    main()
