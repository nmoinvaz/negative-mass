#!/usr/bin/env python3
"""#516 part 2 (coordinator's reading of raw I516b-win): the deepest last escaping ray of both codes, dumped over x+ in [4.5, 9] at
h = 0.00015625 and 0.000078125 for phantom C = 0.2 and 0.3 (w3 = 0.4).

    python3 bh_endstate_rays516.py --raw=$RAW/I516b-win [--mutate=same_ray]

Checks D1 (the dump's least r is inside the window and equals the run's r_min) and D2 (each r_min equals the stored value of the same
code, h and C in I514-win / I516-win), declared in the raw README. Reported: where the codes part along x+ at the same h and where each
code parts from itself between h, the least r and its x+, and for code 2 the mismatch between its carried r_+ field and the x+ derivative
of its own r (code 1 carries no r_+; its dumped r_+ is that derivative). Mutation `same_ray`: code 2's ray replaced by code 1's, so the
codes cannot part and the reported crossing moves to the window's end.
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
argv, sys.argv = sys.argv, sys.argv[:1]
import bh_phantom_endstate as be          # noqa: E402
import bh_endstate_second as bs           # noqa: E402
sys.argv = argv

HS = {"hC": 0.00015625, "hD": 0.000078125}


def load(R, mutate=None):
    out = {}
    for code, sub, pat in (("1", "runs", "{t}_C{C}_e-1_rc0.02.json"), ("2", "runs2", "sc_{t}_C{C}_e-1.json")):
        for t, h in HS.items():
            for C in ("0.2", "0.3"):
                rec = json.load(open(os.path.join(R, sub, pat.format(t=t, C=C))))
                lev = rec["levels"] if code == "1" else bs.as_first(rec["levels"])
                d = rec["dump"]
                out[(code, h, C)] = dict(x=d["xp0"] + np.arange(len(d["r"])) * d["dxp"], r=np.array(d["r"]), rp=np.array(d["rp"]),
                                         f=np.array(d["f"]), rmin=be.readings(lev)["rmin_seq"][-1])
    if mutate == "same_ray":
        for h in HS.values():
            for C in ("0.2", "0.3"):
                out[("2", h, C)] = dict(out[("1", h, C)])
    return out


def part_at(a, b, lo=4.5, hi=9.0, tol=0.01):
    g = np.linspace(lo, hi, 9001)
    ra, rb = np.interp(g, a["x"], a["r"]), np.interp(g, b["x"], b["r"])
    rel = np.abs(rb - ra) / ra
    i = int(np.argmax(rel > tol))
    return (g[i] if rel[i] > tol else hi), rel, g


def main():
    o = dict(x.lstrip("-").split("=", 1) if "=" in x else (x.lstrip("-"), True) for x in sys.argv[1:])
    R = o["raw"]
    D = load(R, o.get("mutate"))
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    bad1 = []
    for k, d in sorted(D.items()):
        i = int(np.argmin(d["r"]))
        if not (0 < i < len(d["r"]) - 1) or abs(d["r"][i] - d["rmin"]) > 1e-6:
            bad1.append(f"{k}: index {i}, least r {d['r'][i]:.6f}, r_min {d['rmin']:.6f}")
    check("D1", "each dump's least r inside the window and equal to the run's r_min within 1e-6", not bad1, "; ".join(bad1) or "all 8")
    ref = {}
    for fn in glob.glob(os.path.join(os.path.dirname(R), "I514-win", "runs", "*.json")) + glob.glob(os.path.join(os.path.dirname(R), "I514-win", "runs2", "*.json")) \
            + glob.glob(os.path.join(os.path.dirname(R), "I516-win", "runs2", "*.json")):
        rec = json.load(open(fn))
        code = "2" if os.path.basename(os.path.dirname(fn)) == "runs2" else "1"
        lev = rec["levels"] if code == "1" else bs.as_first(rec["levels"])
        ref[(code, rec["h"], f"{rec['C']:g}")] = be.readings(lev)["rmin_seq"][-1]
    bad2 = [f"{k}: {d['rmin']:.9f} vs {ref.get(k)}" for k, d in sorted(D.items()) if k not in ref or abs(d["rmin"] - ref[k]) > 1e-6]
    check("D2", "each r_min equals the stored value of the same code, h and C (I514-win, I516-win) within 1e-6", not bad2, "; ".join(bad2) or "all 8")
    print("reported:")
    for C in ("0.2", "0.3"):
        for h in HS.values():
            for code in ("1", "2"):
                d = D[(code, h, C)]
                i = int(np.argmin(d["r"]))
                print(f"  C {C} h {h:.3g} code {code}: least r {d['r'][i]:.5f} at x+ {d['x'][i]:.4f}; e^-f there {np.exp(-d['f'][i]):.3g}")
            x12, rel, g = part_at(D[("1", h, C)], D[("2", h, C)])
            print(f"  C {C} h {h:.3g}: the codes part (> 1 %) at x+ {x12:.4f}; |r2 - r1|/r1 at 5.0, 5.5, 6.0: "
                  + ", ".join(f"{rel[np.searchsorted(g, v)]:.1e}" for v in (5.0, 5.5, 6.0)))
        for code in ("1", "2"):
            xh, rel, g = part_at(D[(code, HS["hC"], C)], D[(code, HS["hD"], C)])
            print(f"  C {C} code {code}: its two h part (> 1 %) at x+ {xh:.4f}; at 5.5, 6.0: " + ", ".join(f"{rel[np.searchsorted(g, v)]:.1e}" for v in (5.5, 6.0)))
        for h in HS.values():
            d = D[("2", h, C)]
            i = int(np.argmin(d["r"]))
            mis = np.abs(d["rp"] - np.gradient(d["r"], d["x"][1] - d["x"][0], edge_order=2))
            pre = mis[(d["x"] >= 4.5) & (d["x"] <= 5.5)].max()
            print(f"  C {C} h {h:.3g} code 2: |r_+ field - dr/dx+| max on [4.5, 5.5] {pre:.1e}, at the least r {mis[i]:.1e}")
    print(f"rays516: {'PASS' if ok else 'FAIL'}" + (f" (mutation {o['mutate']})" if o.get("mutate") else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
