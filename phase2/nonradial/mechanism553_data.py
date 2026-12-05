"""Data behind #553's registered predictions: the scalar threshold 1 - omega along the compact phantom family against
the Im s of the growing l = 3 zeros (#518's tracks, #551's route-3 roots), and a cubic through #551's four c03 values.

Run from the repository root with the raw repository cloned beside it:
    .venv/bin/python phase2/nonradial/mechanism553_data.py > phase2/nonradial/mechanism553_output.txt
--mutate=quadratic fits a quadratic instead of the cubic; the planted check must then fail (exit 1).
"""
import argparse
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def thresholds(raw):
    """1 - omega by alpha_0, from #512's star checks (alpha_0 <= 1.09) and the snapshots (1.10 to 1.30)."""
    out = {}
    with open(os.path.join(HERE, "compact_polar_dilute512_output.txt")) as f:
        for line in f:
            m = re.search(r"S3g? (1\.\d+) against solve_star\(w = ([0-9.]+)\)", line)
            if m:
                out[round(float(m.group(1)), 6)] = 1.0 - float(m.group(2))
    snap = os.path.join(raw, "I6-mac", "stars", "snap")
    for name in sorted(os.listdir(snap)):
        m = re.match(r"star_a(\d\.\d{4})\.npz$", name)
        if m:
            out[round(float(m.group(1)), 6)] = 1.0 - float(np.load(os.path.join(snap, name))["p"][0])
    return out


def track(raw, name):
    with open(os.path.join(raw, "I518-rpi5", "runs", f"{name}.json")) as f:
        stars = json.load(f)["stars"]
    return [(float(s["alpha"]), float(s["s"][0]), float(s["s"][1]), s["class"]) for s in stars]


def roots551(raw):
    out = []
    for a in ("1.1750", "1.1781", "1.1812", "1.1875"):
        with open(os.path.join(raw, "I551-rpi5", "runs", f"star_{a}_r3.json")) as f:
            r = json.load(f)["root"]
        out.append((float(a), float(r["s"][0]), float(r["s"][1]), r["status"]))
    return out


def fit_min(a, y, deg):
    """Minimum of a degree-deg polynomial through (a, y) inside the data range: (alpha at min, value)."""
    x0 = a[np.argmin(y)]
    c = np.polyfit(a - x0, y, deg)
    r = np.roots(np.polyder(c))
    r = r[np.isreal(r)].real
    r = r[(r > (a - x0).min()) & (r < (a - x0).max())]
    vals = [np.polyval(c, t) for t in r]
    k = int(np.argmin(vals))
    return x0 + r[k], vals[k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=os.path.join(os.path.dirname(ROOT), "negative-mass-raw"))
    ap.add_argument("--mutate", default="")
    args = ap.parse_args()
    deg = 2 if args.mutate == "quadratic" else 3

    # Planted cubic with a known minimum, sampled at the four alpha_0 of #551.
    a = np.array([1.1750, 1.1781, 1.1812, 1.1875])
    true_x, true_m = 1.18089, 3.0e-14
    plant = true_m + 5.9e-6 * (a - true_x) ** 2 - 7.0e-5 * (a - true_x) ** 3
    px, pm = fit_min(a, plant, deg)
    ok = abs(px - true_x) < 1e-7 and abs(pm - true_m) < 1e-15
    print(f"PLANT cubic min: alpha {px:.6f} (true {true_x}), value {pm:.3e} (true {true_m:.1e}) -> {'PASS' if ok else 'FAIL'}")

    th = thresholds(args.raw)
    print("\n1 - omega by alpha_0")
    for k in sorted(th):
        print(f"  {k:.6f}  {th[k]:.5f}")

    for name in ("track_up_down", "track_c03_down", "track_c03_up"):
        print(f"\n#518 {name}: alpha_0, Re s, Im s, 1 - omega (where stored), class")
        for al, re_, im, cls in track(args.raw, name):
            t = th.get(round(al, 6))
            ts = f"{t:.5f}" if t is not None else "   -   "
            print(f"  {al:.4f}  {re_:+.4e}  {im:.6f}  {ts}  {cls}")

    r = roots551(args.raw)
    print("\n#551 route-3 roots of c03: alpha_0, Re s, Im s, status")
    for al, re_, im, st in r:
        print(f"  {al:.4f}  {re_:+.4e}  {im:.6f}  {st}")
    ra = np.array([x[0] for x in r])
    ry = np.array([x[1] for x in r])
    mx, mv = fit_min(ra, ry, deg)
    print(f"\nc03 Re s, degree-{deg} polynomial through #551's four roots: minimum {mv:+.3e} at alpha_0 {mx:.5f}")

    up = track(args.raw, "track_up_down")
    ua = np.array([u[0] for u in up][-3:])
    ui = np.array([u[2] for u in up][-3:])
    ci = np.polyfit(ua, ui, 2)
    ks = sorted(k for k in th if 1.04 <= k <= 1.10)
    grid = np.linspace(1.04, 1.10, 6001)
    gap = np.polyval(ci, grid) - np.interp(grid, ks, [th[k] for k in ks])
    cross = grid[np.where(np.diff(np.sign(gap)) != 0)[0]]
    print(f"upper zero Im s, quadratic through alpha_0 {ua.tolist()}, meets 1 - omega at alpha_0 {cross.round(4).tolist()}"
          " (extrapolation, not a result)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
