#!/usr/bin/env python3
"""POST HOC for #284 (gates nothing): what the failed checks of the runs of record are made of. Reads the stored runs; imports settled_mass_restart.py unchanged.

  1. PLANT-SHIFT: the bisected A* of the grid arm for a dense set of planted shifts c of the base pair (raw runs/h<h>/scat/c<c>, plus c = 0, +/-3e-12 of the record). If the
     restart recovers the shift, A*(c) + c is a constant (the offset of the base mean's unstable amplitude at that base's rounding realization); its scatter is the noise.
  2. G1: gamma_1 and r_th move together along the stall, so a reference whose state is shifted along the stall (its offset eps Q_r, R20c's fitted eps) differs in gamma_1 by
     d gamma_1 / d r_th times its r_th difference; the observed gamma_1 differences at the G1 slices against that prediction.

    python3 settled_mass_restart_post.py --raw=<negative-mass-raw>/I284-mac [--hs=0.01,0.005]
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_restart as rs      # noqa: E402


def shifts(raw, h):
    pts = []
    for d in sorted(glob.glob(f"{raw}/runs/h{h:g}/scat/c*/tune_grid/tune.json")):
        c = float(os.path.basename(os.path.dirname(os.path.dirname(d)))[1:])
        pts.append((c, json.load(open(d))["A_star"]))
    for tag, c in (("c0", 0.0), ("cp", rs.CRIT["c_shift"]), ("cm", -rs.CRIT["c_shift"])):
        pts.append((c, json.load(open(f"{raw}/runs/h{h:g}/{tag}/tune_grid/tune.json"))["A_star"]))
    return sorted(pts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--hs", default="0.01,0.005")
    a = ap.parse_args()
    hs = tuple(float(x) for x in a.hs.split(","))
    print("== PLANT-SHIFT, post hoc: A*(c) + c over the planted shifts c of the base pair (grid arm); a constant would be a clean recovery")
    for h in hs:
        pts = shifts(a.raw, h)
        c = np.array([p[0] for p in pts])
        A = np.array([p[1] for p in pts])
        nu = A + c
        slope, icpt = np.polyfit(c, A, 1)
        print(f"\nh = {h:g}: {len(pts)} bases; least-squares A* = {icpt:+.3e} {slope:+.5f} c; mean of A* + c = {nu.mean():+.3e}, sample sd {nu.std(ddof=1):.3e}")
        print("   c           A*             A* + c         (A* + c) - mean")
        for ci, Ai in zip(c, A):
            print(f"  {ci:+.1e}   {Ai:+.6e}   {Ai + ci:+.3e}   {Ai + ci - nu.mean():+.2e}")
        tiny = np.abs(c) <= 1e-12
        print(f"   over |c| <= 1e-12 ({tiny.sum()} bases): sd of A* + c = {nu[tiny].std(ddof=1):.2e}; the declared bar of PLANT-SHIFT is {rs.CRIT['bar_shift'] * rs.CRIT['c_shift']:.1e} (1 % of {rs.CRIT['c_shift']:g})")
    print("\n== G1, post hoc: gamma_1 differences from #267's e12 rows against d gamma_1 / d r_th times the r_th differences, at the G1 slices")
    for h in hs:
        D = rs.load_run(a.raw, h)
        s1 = D["meta"]["s1"]
        for arm in rs.ARMS:
            rows = D[("mem", arm)]["rows"]
            r_ = np.array([rw["r_th"] for rw in rows if np.isfinite(rw["g1_m"]) and 22.0 <= rw["t"] <= 27.0])
            g_ = np.array([rw["g1_m"] for rw in rows if np.isfinite(rw["g1_m"]) and 22.0 <= rw["t"] <= 27.0])
            slope = float(np.polyfit(r_, g_, 1)[0])
            out = []
            for rw in rows:
                q = D["ref"]["rows"].get(rw["s"] + s1)
                if q is None or rw["t"] > rs.CRIT["g1_t"] or len(rw.get("rr_m", [])) != 5 or len(q.get("rr_m", [])) != 5:
                    continue
                dr = rw["r_th"] - q["r_th"]
                dg = rw["g1_m"] - q["g1_m"]
                out.append((rw["t"], dr, dg, slope * dr))
            print(f"h = {h:g}, {arm}: d gamma_1/d r_th along the stall = {slope:.4f}")
            for t, dr, dg, pr in out:
                print(f"   t = {t:6.2f}: r_th - r_th(e12) = {dr:+.2e}, gamma_1 - gamma_1(e12) = {dg:+.2e}, predicted {pr:+.2e}")


if __name__ == "__main__":
    main()
