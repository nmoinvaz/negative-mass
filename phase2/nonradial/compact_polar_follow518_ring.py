"""
#518: winding of #6's polar D around a small ring about a given point, at two integrator tolerances. Reads the question left by the dip run at alpha_0 = 1.1812 where the
compass found a zero (Re s +2.2e-12, winding +1 at rtol 1e-10) and the secant at rtol 1e-12 found none: does the zero exist at rtol 1e-12?
Control: the same ring about the secant root of the accepted-by-secant iterate at 1.1875 (a needle zero found at rtol 1e-12) must give +1 at both tolerances.
--mutate=shift moves the centre by 1e-6 in Re s (the control must then fail: winding 0).
Usage: python compact_polar_follow518_ring.py --alpha=A --re=X --im=Y [--radius=1e-8] [--k=16] [--rtols=1e-10,1e-12] [--expect=1] [--mutate=shift] [--out=F.json]
Exit 1 if --expect is given and a winding differs from it, else 0.
"""
import argparse
import json
import sys
import time

import numpy as np

import compact_polar_follow518 as M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, required=True)
    ap.add_argument("--re", type=float, required=True)
    ap.add_argument("--im", type=float, required=True)
    ap.add_argument("--radius", type=float, default=1e-8)
    ap.add_argument("--k", type=int, default=16)
    ap.add_argument("--rtols", default="1e-10,1e-12")
    ap.add_argument("--expect", type=int)
    ap.add_argument("--mutate")
    ap.add_argument("--out")
    a = ap.parse_args()
    z = complex(a.re + (1e-6 if a.mutate == "shift" else 0.0), a.im)
    M.F.ensure_star(a.alpha)
    spec = M.F.spec_of(a.alpha, None)
    star, _ = M.CP.make_star(spec, 1e-10)
    M.T.FOLLOW = M.F.follow_of(a.alpha)
    pts = M.K.ring(z, a.radius, a.k, 0.1 + 0.37)
    rows, ok = [], True
    for tol in (float(x) for x in a.rtols.split(",")):
        P = M.CP.problem(star, 3, rtol=tol, phi_cut=M.CP.PHICUT)
        t0 = time.time()
        d = np.array([P.D(s) for s in pts])
        w = M.K.winding(d)
        step = float(np.max(np.abs(M.K.wrap(np.diff(np.append(np.angle(d), np.angle(d[0])))))))
        rows.append(dict(rtol=tol, winding=w, max_step=step, dmin=float(np.min(np.abs(d))), dmax=float(np.max(np.abs(d))), seconds=time.time() - t0,
                         d=[[q.real, q.imag] for q in d]))
        good = a.expect is None or (abs(w - a.expect) <= 1e-9 and step < np.pi)
        ok &= good
        print(f"alpha_0 = {a.alpha:.4f} ring r {a.radius:g} about {z.real:+.10e} {z.imag:+.12e}i, {a.k} points, rtol {tol:g}: winding {w:+.6f}, max phase step {step:.3f} rad, "
              f"|D| {rows[-1]['dmin']:.2e} .. {rows[-1]['dmax']:.2e}  ({rows[-1]['seconds']:.0f} s)" + ("" if a.expect is None else f"  expect {a.expect}: {'PASS' if good else 'FAIL'}"), flush=True)
    if a.out:
        json.dump(dict(alpha=a.alpha, centre=[z.real, z.imag], radius=a.radius, k=a.k, mutate=a.mutate, expect=a.expect, rows=rows, ok=bool(ok)), open(a.out, "w"), indent=1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
