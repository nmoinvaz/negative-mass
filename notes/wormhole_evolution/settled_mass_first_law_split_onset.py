#!/usr/bin/env python3
"""Post hoc readings of the onset shift between h (#478), after the level model failed (ONSET in `settled_mass_first_law_split.py`). Stored runs only; every number is numerical evidence and none was declared before the records.

For each member at both h = 0.01 and 0.005 (and at 0.02 where the development set has it):
  - S = x+_0(0.01) - x+_0(0.005), the shift of the first stored column;
  - S_LV and the field difference Delta of r_- on the horizon between the h at the later start (the level model's terms, from `lv` of the split script, unchanged);
  - dx_ref(F) = x_ref(h = 0.01) - x_ref(h = 0.005) at F_ref = 1.01 and 10: is the horizon displaced in x+ between the h, or only its first column?
  - the start levels of r_- (L_C, L_F) and the distance of the first column from the marginal point x_m (r_- = 0 on the horizon, a cubic through the first six stored columns of the finer h, extrapolated);
  - x+_0 at three h: S02 = x+_0(0.02) - x+_0(0.01) against S (S02 = 2 S if x+_0 = x_tip + K h; S02 = 4 S ... no: for a second-order term S02 = 3 S).

    python3 settled_mass_first_law_split_onset.py --states=FILE --dev-states=FILE [--split-members=FILE]
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_first_law as fl                    # noqa: E402
import settled_mass_first_law_split as sp               # noqa: E402


def marginal_point(x, y, n=6):
    """x_m where r_- = 0 on the horizon: a cubic through the first n stored columns, extrapolated back (the root nearest the first column)."""
    c = np.polyfit(x[:n] - x[0], y[:n], 3)
    r = np.roots(c)
    r = r[np.isreal(r)].real
    r = r[r < 0.0]
    return float(x[0] + r[np.argmax(r)]) if len(r) else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--states", required=True)
    ap.add_argument("--dev-states", required=True)
    ap.add_argument("--split-members", default=None, help="split_members.json of the record run (x_ref per label)")
    a = ap.parse_args()
    rec = fl.load_members((0.01, 0.005), json.load(open(a.states)), False)
    dev = fl.load_members((0.02,), json.load(open(a.dev_states)), True)
    by = {}
    for m in rec + dev:
        by.setdefault((m["set"], m["label"]), {})[m["h"]] = m
    xref = {}
    if a.split_members:
        for r in json.load(open(a.split_members)):
            xref[(r["set"], str(r["label"]), r["h"])] = r["ref"]
    print("member        S(0.01-0.005)  S_LV     Delta      S_LV/S   dx_ref(1.01)  dx_ref(10)   L(0.01)    L(0.005)   x0-x_m (0.01)  x0-x_m (0.005)   S/(x0-x_m)   x0(0.02)-x0(0.01)  ratio to S")
    rows = []
    for k in sorted(by, key=lambda k: (k[0], str(k[1]))):
        v = by[k]
        if 0.01 not in v or 0.005 not in v or (k[0] == "267" and k[1] < 7):
            continue
        C, Fi = v[0.01]["s"], v[0.005]["s"]
        r = sp.lv(C["xp"], C["rm"], Fi["xp"], Fi["rm"])
        xm_C, xm_F = marginal_point(C["xp"], C["rm"]), marginal_point(Fi["xp"], Fi["rm"])
        d1 = d10 = float("nan")
        if xref:
            qa, qb = xref[(k[0], str(k[1]), 0.01)], xref[(k[0], str(k[1]), 0.005)]
            d1, d10 = qa["1.01"]["x_ref"] - qb["1.01"]["x_ref"], qa["10.0"]["x_ref"] - qb["10.0"]["x_ref"]
        s02 = float("nan")
        if 0.02 in v:
            s02 = float(v[0.02]["s"]["xp"][0] - C["xp"][0])
        off_C, off_F = float(C["xp"][0]) - xm_C, float(Fi["xp"][0]) - xm_F
        rows.append(dict(key=k, S=r["S"], S_LV=r["S_LV"], D=r["D"], d1=d1, d10=d10, L_C=r["L_C"], L_F=r["L_F"], off_C=off_C, off_F=off_F, s02=s02))
        print(f"{k[0]:3s} {str(k[1]):5s}   {r['S']:+.4f}      {r['S_LV']:+.4f}  {r['D']:+.2e}  {r['S_LV'] / r['S'] if r['S'] else float('nan'):6.2f}   {d1:+.4f}       {d10:+.4f}      {r['L_C']:+.5f}  {r['L_F']:+.5f}   {off_C:.3f}         {off_F:.3f}            "
              f"{r['S'] / off_F if off_F else float('nan'):+.3f}      {s02:+.4f}            {s02 / r['S'] if r['S'] and math.isfinite(s02) else float('nan'):6.2f}")
    big = [r for r in rows if abs(r["S"]) >= 0.02]
    print(f"\nmembers with |S| >= 0.02: {len(big)} of {len(rows)}; |S_LV| <= 0.2 |S| in {sum(1 for r in big if abs(r['S_LV']) <= 0.2 * abs(r['S']))} of them; |S_LV - S| <= 0.2 |S| in {sum(1 for r in big if abs(r['S_LV'] - r['S']) <= 0.2 * abs(r['S']))}")
    print(f"max |Delta| over the {len(rows)} pairs {max(abs(r['D']) for r in rows):.2e}; median |Delta| {float(np.median([abs(r['D']) for r in rows])):.2e}; needed for S = 0.03 at slope 0.037: {0.03 * 0.037:.1e}")
    print(f"start level of r_- on the horizon: L_C {np.mean([r['L_C'] for r in rows]):+.5f} +- {np.std([r['L_C'] for r in rows]):.5f}, L_F {np.mean([r['L_F'] for r in rows]):+.5f} +- {np.std([r['L_F'] for r in rows]):.5f}; first column is {np.mean([r['off_F'] for r in rows]):.2f} past the marginal point")
    fin = [r for r in rows if math.isfinite(r["d1"])]
    print(f"translation of the horizon: max |S_LV - dx_ref(F = 1.01)| {max(abs(r['S_LV'] - r['d1']) for r in fin):.1e}, max |S_LV - dx_ref(F = 10)| {max(abs(r['S_LV'] - r['d10']) for r in fin):.1e} over {len(fin)} pairs (S_LV from r_-, dx_ref from F)")
    disp = [r for r in rows if abs(r["S_LV"]) >= 0.01]
    lev = [r for r in rows if abs(r["S"] - r["S_LV"]) >= 0.02]
    print(f"curve displaced in x+ between the h (|S_LV| >= 0.01): {len(disp)} pairs: " + ", ".join(f"{r['key'][0]} {r['key'][1]} ({r['S_LV']:+.4f})" for r in disp))
    print(f"first column moved along the curve (|S - S_LV| >= 0.02): {len(lev)} of {len(rows)} pairs; of the {len(big)} with |S| >= 0.02, S_LV carries at least 50 % in {sum(1 for r in big if abs(r['S_LV']) >= 0.5 * abs(r['S']) and r['S_LV'] * r['S'] > 0)}")
    lc, lf = np.array([r["L_C"] for r in rows]), np.array([r["L_F"] for r in rows])
    print(f"start level of r_-: |L_C - L_F| median {float(np.median(abs(lc - lf))):.1e}, max {float(max(abs(lc - lf))):.1e}; at slope 0.037 per unit x+, 1e-3 is {1e-3 / 0.037:.3f} in x+")
    ok = [r for r in rows if math.isfinite(r["s02"]) and abs(r["S"]) >= 0.02]
    print(f"three h: members with |S| >= 0.02 and the h = 0.02 run: {len(ok)}" + "".join(f"\n   {r['key']}: S02 {r['s02']:+.4f}, S {r['S']:+.4f}" for r in ok))
    print("\nDelta of r_- between h = 0.02 / 0.01 over 0.01 / 0.005 at the same x+ (post hoc; second order in h gives 4), members with all three h, at 0.15 and 0.5 past the three starts:")
    rr = []
    from scipy.interpolate import CubicSpline
    for k, v in sorted(by.items(), key=lambda kv: (kv[0][0], str(kv[0][1]))):
        if len(v) != 3:
            continue
        xs = max(v[h]["s"]["xp"][0] for h in v)
        spl = {h: CubicSpline(v[h]["s"]["xp"], v[h]["s"]["rm"]) for h in v}
        for off in (0.15, 0.5):
            da, db = float(spl[0.02](xs + off) - spl[0.01](xs + off)), float(spl[0.01](xs + off) - spl[0.005](xs + off))
            rr.append((k, off, da, db, da / db if db else float("nan")))
    near = [r for r in rr if 3.5 <= r[4] <= 4.5]
    print(f"  {len(rr)} readings of {len(set(r[0] for r in rr))} members; ratio in 3.5 .. 4.5 in {len(near)}: members " + ", ".join(sorted({f'{r[0][0]} {r[0][1]}' for r in near})) + f"; ratios {min(r[4] for r in near):.2f} .. {max(r[4] for r in near):.2f}")
    print(f"  median |Delta(0.01 - 0.005)| over the {len(rr)} readings {float(np.median([abs(r[3]) for r in rr])):.1e}; over the {len(near)} that scale as h^2 {float(np.median([abs(r[3]) for r in near])):.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
