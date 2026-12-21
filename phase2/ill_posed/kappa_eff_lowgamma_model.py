"""
Prediction and check for gamma below the grid (#110).  Exact identity (love.py): kappa_eff - kappa_c = s^2/(q_int - g), and for small s
q_int - g = Q0 + Q2 s^2.  Q0 is the static value of love_output.txt (s = 0, own code path), Q2 comes from the grid row at gamma = 1e-4.
Then d(gamma) = kappa_eff - kappa_c = s^2/(Q0 + Q2 s^2), and kappa_eff = 0 at s0^2 = g Q0/(1 - g Q2), g = -kappa_c.
Units: |M| = 1, s = gamma |M| (column s_absM of the csv).

  kappa_eff_lowgamma_model.py predict --ls=2,3 [--grid=DIRS]     prints the predictions (run before the measurement)
  kappa_eff_lowgamma_model.py compare --low=DIR [--ls=2,3]        measured rows against the predictions, exit 1 on a miss
  kappa_eff_lowgamma_model.py selftest                              planted Q0, Q2 and two mutations
"""
import csv
import glob
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOVE = os.path.join(HERE, "..", "nonradial", "love_output.txt")
RAW = os.path.expanduser("~/Source/negative-mass-raw/I110-rpi5")
COLS = "gamma,s_absM,q_int,q_ext,kappa_eff,kappa_ext,kappa_c,svratio".split(",")
MUT = None
TOL = {2: 0.05, 3: 0.05}     # fixed before the measurement


def read_rows(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return {c: a[:, j] for j, c in enumerate(COLS)}


def grid_csv(l, dirs):
    for d in dirs:
        hit = glob.glob(os.path.join(os.path.expanduser(d), f"kappa_eff_l{l}_w0.7603.csv"))
        if hit:
            return hit[0]
    raise SystemExit(f"no grid csv for l = {l} in {dirs}")


def love_q0_rel(l):
    """(q_int - g)/g of the static solve at the omega = 0.7603 star, r_m = 24.11, phi_cut 1e-09, from love_output.txt."""
    block = False
    for line in open(LOVE):
        if line.startswith("l="):
            block = line.startswith(f"l={l}:")
        elif block and "eps=-1 w=0.7603" in line and "phi_cut 1e-09" in line:
            return float(re.search(r"\(q_int-g\)/g=([+-][0-9.e+-]+)", line).group(1))
    return None


def model(q0rel, row0, mut=None):
    """Q0, Q2, g from the static relative value and the gamma = grid[0] row (d, s)."""
    g = -float(row0["kappa_c"][0])
    s = float(row0["s_absM"][0])
    d = float(row0["kappa_eff"][0]) - float(row0["kappa_c"][0])
    q0 = q0rel * g
    if mut == "dropq0":
        q0 = 0.0
    if mut == "signq0":
        q0 = -q0
    q2 = (s * s / d - q0) / (s * s)
    return g, q0, q2


def predict_d(s, q0, q2):
    return s * s / (q0 + q2 * s * s)


def predict_cross0(g, q0, q2):
    den = 1.0 - g * q2
    return math.sqrt(g * q0 / den) if den > 0 and q0 > 0 else None


def selftest():
    ok = True
    g, q0t, q2t = 2e-3, 4e-9, 250.0
    s = np.array([1.458e-6, 2.2e-6, 3.3e-6])
    d = s * s / (q0t + q2t * s * s)
    row0 = dict(kappa_c=np.array([-g]), s_absM=s[:1], kappa_eff=np.array([-g + d[0]]))
    for mut in (None, "dropq0", "signq0"):
        gg, q0, q2 = model(q0t / g, row0, mut)
        pred = predict_d(s[1:], q0, q2)
        err = float(np.max(np.abs(pred / d[1:] - 1)))
        s0 = predict_cross0(gg, q0, q2)
        s0t = math.sqrt(g * q0t / (1 - g * q2t))
        e0 = abs(s0 / s0t - 1) if s0 is not None else float("inf")
        good = err < 1e-9 and e0 < 1e-9
        print(f"  planted Q0 = {q0t:.1e}, Q2 = {q2t:g}: mutation {mut}: d error {err:.2e}, s0 error {e0:.2e} -> {'ok' if good else 'MISS'}")
        ok &= good if mut is None else not good
    print("selftest", "PASS" if ok else "FAIL")
    return ok


def main(argv):
    mode = argv[0] if argv else ""
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    ls = [int(v) for v in opt.get("ls", "2,3").split(",")]
    dirs = opt.get("grid", f"{RAW}/repro,{RAW}/runs").split(",")
    if mode == "selftest":
        sys.exit(0 if selftest() else 1)
    if mode not in ("predict", "compare"):
        print(__doc__)
        sys.exit(2)
    ok = True
    for l in ls:
        q0rel = love_q0_rel(l)
        grid = read_rows(grid_csv(l, dirs))
        row0 = {k: v[:1] for k, v in grid.items()}
        if q0rel is None:
            print(f"l={l}: no static value in love_output.txt")
            continue
        g, q0, q2 = model(q0rel, row0, MUT)
        s0 = predict_cross0(g, q0, q2)
        print(f"l={l}: g={g:.6e} Q0/g={q0rel:+.4e} Q2={q2:.5e}; predicted kappa_eff = 0 at gamma = "
              + (f"{s0 / (grid['s_absM'][0] / grid['gamma'][0]):.3e}" if s0 else "none"))
        for k in (1, 2, 3):
            s = float(grid["s_absM"][k])
            dm = float(grid["kappa_eff"][k] - grid["kappa_c"][k])
            print(f"   grid row {k} gamma={grid['gamma'][k]:.3e}: model d {predict_d(s, q0, q2):.5e} measured {dm:.5e} "
                  f"({predict_d(s, q0, q2) / dm - 1:+.2e})")
        if mode == "compare":
            low = read_rows(grid_csv(l, [opt["low"]]))
            for k in range(len(low["gamma"])):
                s = float(low["s_absM"][k])
                dm = float(low["kappa_eff"][k] - low["kappa_c"][k])
                if abs(low["gamma"][k] / grid["gamma"][0] - 1) < 1e-9:
                    same = abs(low["kappa_eff"][k] / grid["kappa_eff"][0] - 1) < 1e-9
                    print(f"   control gamma={low['gamma'][k]:.3e}: kappa_eff {low['kappa_eff'][k]:+.9e} grid row 0 {grid['kappa_eff'][0]:+.9e} "
                          f"-> {'ok' if same else 'MISS'}")
                    ok &= same
                dp = predict_d(s, q0, q2)
                kp = -g + dp
                good = abs(dp / dm - 1) <= TOL[l] and (kp > 0) == (low["kappa_eff"][k] > 0)
                print(f"   low gamma={low['gamma'][k]:.3e}: d model {dp:.5e} measured {dm:.5e} ({dp / dm - 1:+.2e}); kappa_eff "
                      f"model {kp:+.4e} measured {low['kappa_eff'][k]:+.4e} -> {'ok' if good else 'MISS'}")
                ok &= good
            both = sorted(set(zip(map(float, low["gamma"]), map(float, low["kappa_eff"])))
                          | set(zip(map(float, grid["gamma"]), map(float, grid["kappa_eff"]))))
            flips = [(a[0], b[0]) for a, b in zip(both, both[1:]) if (a[1] > 0) != (b[1] > 0)]
            print(f"   measured sign change of kappa_eff between gamma in "
                  + (", ".join(f"[{a:.3e}, {b:.3e}]" for a, b in flips) if flips else "none (kappa_eff < 0 or > 0 on every row)")
                  + f"; model zero {s0 / (grid['s_absM'][0] / grid['gamma'][0]):.3e}" if s0 else "")
            if flips and s0:
                z = s0 / (grid["s_absM"][0] / grid["gamma"][0])
                inside = any(a < z < b for a, b in flips)
                print(f"   model zero inside the measured bracket (check added after the runs, not in C1-C3): {'ok' if inside else 'MISS'}")
                ok &= inside
    if mode == "compare":
        print("compare", "PASS" if ok else "FAIL")
        sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if any(a.startswith("--mutate=") for a in sys.argv):
        MUT = next(a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate="))
    main(sys.argv[1:])
