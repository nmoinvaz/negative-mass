"""
#518 C3 diagnosis. P4a and P4b fail C3 (rms of the stage-1 phase fit of the compass, bar 0.2 deg) at their 1.25 attempts and pass it at 1.275 and 1.2875,
with C1 (compass against secant root, 3.6e-15) and C2 passing everywhere. A fit-quality ratio of the stage-0 error to the stage-1 ring radius does not
separate the attempts (report's "stage-1 diagnosis"). Hypothesis: the residual is the integrator noise of D at rtol 1e-10, which matters where |D| is small:
the planted D is the unplanted D times (s - p), so |D| falls with the ring radius, and p(1.25) lies where the unplanted D is small.

Re-evaluates the 16 points of a recorded stage-1 pair of rings (centre: the stored stage-0 estimate; same angles and radii as compact_polar_follow518.locate)
at rtol 1e-10 (the record's) and at rtol 1e-12, refits with the same order-1 model, and prints both rms and the rms phase difference between the two
evaluations. Checks (pre-registered in the README): X1 the rtol 1e-10 refit reproduces the recorded rms within 1 %; X2 for the failing attempt the rtol 1e-12
refit has rms <= 0.1 deg and the rms phase difference is >= 0.2 deg (the noise is the residual); X3 for the passing attempt the rtol 1e-12 rms is <= 2 x
the record's. --mutate=rtol_same evaluates the second set at rtol 1e-10 (X2 must fire).
Usage: python compact_polar_follow518_c3diag.py --run=runs/p4a.json --out=F.json [--mutate=rtol_same]
"""
import argparse
import json
import math
import sys
import time

import numpy as np

import compact_polar_follow518 as M


def phase_set(P, fac, z0, r, ang0, k=8):
    pts = M.K.ring(z0, r, k, ang0) + M.K.ring(z0, r / 10, k, ang0)
    t0 = time.time()
    ds = np.array([P.D(s) * fac(s) for s in pts])
    return np.array(pts), ds, time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    tr = json.load(open(a.run))
    plant = M.F.PLANTS[tr["plant"]]
    cases = {"failing": next(x for x in tr["attempts"] if x["alpha"] == 1.25 and x.get("compass", {}).get("stages")),
             "passing": next(x for x in tr["attempts"] if x["alpha"] == 1.2875 and x.get("compass", {}).get("stages"))}
    res, ok = {}, True
    for name, x in cases.items():
        al, st = x["alpha"], x["compass"]["stages"]
        M.F.ensure_star(al)
        s, _ = M.CP.make_star(M.F.spec_of(al, None), 1e-10)
        p = plant(al)
        fac = lambda z: z - p
        z0, r, rec_rms = complex(*st[0]["z"]), st[1]["r"], st[1]["rms"]
        out = {}
        for tag, rtol in (("rtol1e-10", 1e-10), ("rtol1e-12", 1e-10 if a.mutate == "rtol_same" else 1e-12)):
            P = M.CP.problem(s, 3, rtol=rtol, phi_cut=M.CP.PHICUT)
            pts, ds, sec = phase_set(P, fac, z0, r, 0.1 + 0.37)
            f = M.K.fit(pts, ds, z0, 1, scale=r / 10)
            out[tag] = dict(rms=f["rms"], z=[f["z"].real, f["z"].imag], ds=[[d.real, d.imag] for d in ds], sec=sec, absD_min=float(np.min(np.abs(ds))), absD_max=float(np.max(np.abs(ds))))
            print(f"{name} alpha {al} {tag}: rms {math.degrees(f['rms']):.4f} deg  |D| {np.min(np.abs(ds)):.2e} .. {np.max(np.abs(ds)):.2e}  ({sec:.0f} s)", flush=True)
        a10 = np.angle(np.array([complex(*d) for d in out["rtol1e-10"]["ds"]]))
        a12 = np.angle(np.array([complex(*d) for d in out["rtol1e-12"]["ds"]]))
        dif = float(np.sqrt(np.mean(M.K.wrap(a10 - a12) ** 2)))
        out.update(record_rms=rec_rms, diff_rms=dif)
        print(f"{name} alpha {al}: record rms {math.degrees(rec_rms):.4f} deg, rms phase difference between the two tolerances {math.degrees(dif):.4f} deg")
        x1 = abs(out["rtol1e-10"]["rms"] / rec_rms - 1) <= 0.01
        if name == "failing":
            x2 = math.degrees(out["rtol1e-12"]["rms"]) <= 0.1 and math.degrees(dif) >= 0.2
            c = (("X1", x1), ("X2", x2))
        else:
            x3 = out["rtol1e-12"]["rms"] <= 2 * rec_rms
            c = (("X1", x1), ("X3", x3))
        for cid, v in c:
            print(f"{'PASS' if v else 'FAIL'}  {cid} ({name})")
            ok &= v
        res[name] = out
    json.dump(dict(run=a.run, mutate=a.mutate, cases=res, ok=bool(ok)), open(a.out, "w"), indent=1)
    print("all checks pass" if ok else "a check failed")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
