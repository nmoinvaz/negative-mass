"""
#518 C3 diagnosis. P4a and P4b fail C3 (rms of the stage-1 phase fit of the compass, bar 0.2 deg) at their first 1.25 attempt and pass it at 1.275 and 1.2875,
with C1 (compass against secant root, 3.6e-15) and C2 passing everywhere. The ratio of the stage-0 error to the stage-1 ring radius does not separate the
attempts (report's "stage-1 diagnosis"). Two hypotheses for the residual of the order-1 model:
  noise      the integrator noise of D at rtol 1e-10 (the compass's tolerance), which matters where |D| is small;
  curvature  the second Taylor coefficient of arg h, h = D / (s - p) the unplanted determinant, which an order-1 model leaves out.

Re-evaluates the 16 points of a recorded stage-1 pair of rings (centre: the stored stage-0 estimate; angles and radii as compact_polar_follow518.locate) of
the unplanted D at rtol 1e-10 (the record's) and at rtol 1e-12, and refits the planted D = h (s - p) with the record's order-1 model. Then, at rtol 1e-12,
fits arg h about the planted p (known) with a polynomial of order 1, 2, 3 in (s - p). Checks (bars pre-registered in the README):
  X1 the rtol 1e-10 refit reproduces the recorded rms within 1 %;
  X2 failing attempt: the rtol 1e-12 rms <= 0.1 deg and the rms phase difference between the two tolerances >= 0.2 deg (noise explains the residual);
  X3 passing attempt: the rtol 1e-12 rms <= 2 x the record's;
  X4 failing attempt: rms(order 2) <= rms(order 1) / 3 on the rtol 1e-12 data (curvature explains the residual).
--from=F.json redoes the analysis on the stored evaluations (no D calls); --mutate=rtol_same makes the second set the first (X2 must fire) and
--mutate=order_same fits order 1 where order 2 is meant (X4 must fire).
Usage: python compact_polar_follow518_c3diag.py --run=runs/p4a.json --out=F.json [--from=G.json] [--mutate=rtol_same|order_same]
"""
import argparse
import json
import math
import sys
import time

import numpy as np

import compact_polar_follow518 as M


def phase_poly(pts, p, h, m, scale):
    """least-squares fit of arg h on pts by phi0 + Im(sum_{k=1..m} a_k g^k), g = (s - p) / scale; returns the dof-corrected rms residual in rad"""
    g = (np.asarray(pts) - p) / scale
    ph = np.angle(h)
    y = M.K.wrap(ph - float(np.angle(np.mean(np.exp(1j * ph)))))
    cols = [np.ones(len(g))] + [f(g ** k) for k in range(1, m + 1) for f in (np.imag, np.real)]
    A = np.array(cols).T
    x, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(np.sqrt(np.sum((y - A @ x) ** 2) / max(len(y) - A.shape[1], 1)))


def evaluate(P, z0, r):
    pts = M.K.ring(z0, r, 8, 0.1 + 0.37) + M.K.ring(z0, r / 10, 8, 0.1 + 0.37)
    t0 = time.time()
    h = np.array([P.D(s) for s in pts])
    return np.array(pts), h, time.time() - t0


def cx(v):
    return np.array([complex(*q) for q in v])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--from", dest="src")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    tr = json.load(open(a.run))
    plant = M.F.PLANTS[tr["plant"]]
    stored = json.load(open(a.src)) if a.src else None
    cases = {"failing": next(x for x in tr["attempts"] if x["alpha"] == 1.25 and x.get("compass", {}).get("stages")),
             "passing": next(x for x in tr["attempts"] if x["alpha"] == 1.2875 and x.get("compass", {}).get("stages"))}
    res, ok = {}, True
    for name, x in cases.items():
        al, st = x["alpha"], x["compass"]["stages"]
        p = plant(al)
        z0, r, rec_rms = complex(*st[0]["z"]), st[1]["r"], st[1]["rms"]
        out = {}
        for tag, rtol in (("rtol1e-10", 1e-10), ("rtol1e-12", 1e-12)):
            if stored:
                out[tag] = {k: stored["cases"][name][tag][k] for k in ("pts", "h", "sec")}
            else:
                M.F.ensure_star(al)
                s, _ = M.CP.make_star(M.F.spec_of(al, None), 1e-10)
                M.T.FOLLOW = M.F.follow_of(al)
                pts, h, sec = evaluate(M.CP.problem(s, 3, rtol=rtol, phi_cut=M.CP.PHICUT), z0, r)
                out[tag] = dict(pts=[[q.real, q.imag] for q in pts], h=[[q.real, q.imag] for q in h], sec=sec)
        src12 = "rtol1e-10" if a.mutate == "rtol_same" else "rtol1e-12"
        for tag, src in (("rtol1e-10", "rtol1e-10"), ("rtol1e-12", src12)):
            pts, h = cx(out[src]["pts"]), cx(out[src]["h"])
            f = M.K.fit(pts, h * (pts - p), z0, 1, scale=r / 10)
            out[tag].update(rms=f["rms"], z_err=float(abs(f["z"] - p)), absh_min=float(np.min(np.abs(h))), absh_max=float(np.max(np.abs(h))))
            print(f"{name} alpha {al} {tag}: order-1 rms {math.degrees(f['rms']):.4f} deg  |h| {np.min(np.abs(h)):.2e} .. {np.max(np.abs(h)):.2e}  ({out[src]['sec']:.0f} s)", flush=True)
        h10, h12, pts12 = cx(out["rtol1e-10"]["h"]), cx(out[src12]["h"]), cx(out[src12]["pts"])
        dif = float(np.sqrt(np.mean(M.K.wrap(np.angle(h10) - np.angle(h12)) ** 2)))
        poly = {m: phase_poly(pts12, p, h12, 1 if (m == 2 and a.mutate == "order_same") else m, r) for m in (1, 2, 3)}
        out.update(record_rms=rec_rms, diff_rms=dif, poly_rms={str(k): v for k, v in poly.items()})
        print(f"{name} alpha {al}: record rms {math.degrees(rec_rms):.4f} deg; phase difference between the two tolerances {math.degrees(dif):.4f} deg; "
              f"arg h about p, order 1/2/3 rms {math.degrees(poly[1]):.4f}/{math.degrees(poly[2]):.4f}/{math.degrees(poly[3]):.4f} deg")
        c = [("X1", abs(out["rtol1e-10"]["rms"] / rec_rms - 1) <= 0.01)]
        if name == "failing":
            c += [("X2", math.degrees(out["rtol1e-12"]["rms"]) <= 0.1 and math.degrees(dif) >= 0.2), ("X4", poly[2] <= poly[1] / 3)]
        else:
            c += [("X3", out["rtol1e-12"]["rms"] <= 2 * rec_rms)]
        for cid, v in c:
            print(f"{'PASS' if v else 'FAIL'}  {cid} ({name})")
            ok &= v
        res[name] = out
    json.dump(dict(run=a.run, mutate=a.mutate, src=a.src, cases=res, ok=bool(ok)), open(a.out, "w"), indent=1)
    print("all checks pass" if ok else "a check failed")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
