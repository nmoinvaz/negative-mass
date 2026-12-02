#!/usr/bin/env python3
"""The least horizon radius r_min left by a phantom pulse of energy E = -1.2 against its width w3 (#513, #515, #519), and a least-squares
line r_min = a w3 + b (coordinator's reading).

    python3 bh_phantom_width_scaling.py --raw=$RAW

Per width: r_min at the finest h and the smallest cut run (the class S floor, or H). w3 = 0.4 has no run at E = -1.2 (#513 scanned C);
there r_min is interpolated linearly in C between the bracketing runs, with E = -14.69 C^2 (`bh_phantom_endstate.py energy`: -0.1469 at
C = 0.1, equal to #508's). Mutation `drop_offset`: fit through the origin (b = 0); the fit's largest relative residual then grows.
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                       # noqa: E402
import bh_phantom_endstate as be         # noqa: E402
sys.argv = argv

K04 = -14.69                             # E / C^2 at w3 = 0.4


def runs_of(folder):
    out = []
    for fn in glob.glob(os.path.join(folder, "runs", "*.json")):
        r = json.load(open(fn))
        rd = be.readings(r["levels"])
        if not rd.get("boundary"):
            continue
        out.append(dict(w=r.get("w3", 0.4), C=r["C"], e=int(r["eps3"]), h=r["h"], rcut=r["rcut"], rmin=rd["rmin_seq"][-1], jump=r.get("ray_jump")))
    return out


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    R = o["raw"]
    rows = []
    r513 = [r for r in runs_of(os.path.join(R, "I513-win")) if r["e"] == -1 and r["rcut"] == 0.02 and r["h"] == 0.0003125]
    Ct = math.sqrt(-1.2 / K04)
    lo = max((r for r in r513 if r["C"] <= Ct), key=lambda r: r["C"])
    hi = min((r for r in r513 if r["C"] >= Ct), key=lambda r: r["C"])
    rm = lo["rmin"] + (Ct - lo["C"]) / (hi["C"] - lo["C"]) * (hi["rmin"] - lo["rmin"])
    rows.append((0.4, rm, f"interpolated in C between C = {lo['C']:g} ({lo['rmin']:.5f}) and {hi['C']:g} ({hi['rmin']:.5f}) at C = {Ct:.4f}, h 0.0003125, rcut 0.02", 0.0003125))
    for folder in ("I515-win", "I519-win", "I523-win"):
        if not os.path.isdir(os.path.join(R, folder, "runs")):
            continue
        rs = runs_of(os.path.join(R, folder))
        for w in sorted({r["w"] for r in rs}, reverse=True):
            ws = [r for r in rs if r["w"] == w]
            z = {(r["h"], r["rcut"]): r["jump"] for r in ws if r["C"] == 0}
            ph = []
            for r in ws:
                if r["e"] != -1 or r["C"] == 0 or (r["h"], 0.02) not in z:
                    continue
                E = r["jump"] - z[(r["h"], 0.02)]
                if abs(E / -1.2 - 1) <= 0.1:
                    ph.append((r, E))
            if not ph:
                continue
            hmin = min(r["h"] for r, _ in ph)
            r, E = min(((r, E) for r, E in ph if r["h"] == hmin), key=lambda t: t[0]["rcut"])
            prev = [t for t in rows if t[0] == w]
            if prev and prev[0][3] <= hmin:                      # one row per width: the finest h across folders
                continue
            rows = [t for t in rows if t[0] != w]
            rows.append((w, r["rmin"], f"{folder}: C {r['C']:g}, E {E:+.4f}, h {hmin:g}, smallest cut {r['rcut']:g}", hmin))
    rows = [t[:3] for t in sorted(rows, key=lambda t: -t[0])]
    print("w3       r_min      r_min/w3   source")
    for w, rm, src in rows:
        print(f"{w:<8g} {rm:.5f}    {rm / w:.4f}     {src}")
    W = np.array([t[0] for t in rows])
    Y = np.array([t[1] for t in rows])
    if o.get("mutate") == "drop_offset":
        a, b = float(np.dot(W, Y) / np.dot(W, W)), 0.0
    else:
        a, b = np.polyfit(W, Y, 1)
    res = (Y - (a * W + b)) / Y
    print(f"fit r_min = a w3 + b: a = {a:.4f}, b = {b:.5f}; relative residuals {', '.join(f'{v:+.3f}' for v in res)}; largest {np.abs(res).max():.3f}"
          + (" (mutation drop_offset)" if o.get("mutate") else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
