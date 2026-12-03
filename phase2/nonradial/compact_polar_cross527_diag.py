#!/usr/bin/env python3
"""Why the first-moment estimate of compact_polar_cross527.py is off on the real boxes: cached contour values only, no D evaluation.

    momentdiag --polish=runs/polish527.json --box=locR: --box=locR:B --box=locR:BA --box=locR:A --box=locR:BB [--mutate=z0_off] [--out=JSON]

With z0 the polished root of #527's star:
  D3  planted: on the points of a box the moment of (s - z0) is z0 (z0 inside the box) or 0 (outside), to BAR_M.
  D1  a box that holds z0: the winding of D / (s - z0) is 0 (0.05) and its |moment| is at most BAR_M, so z0 is the only zero.
  D2  descriptive: |moment(D) - z0| per box, and per edge the step count, the largest phase step, the largest log-modulus step and the share of the moment.
BAR_M is 1e-3 of the box's longer side, as in `moment`.  Mutation z0_off tells the checks a z0 moved by 1e-3 in Re s (the planted function keeps the true one): D3 and D1 must fire on a box that holds z0.
Exit status is 1 when D1 or D3 fails.
"""
import argparse
import json
import os
import pickle
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar_cross527 as X  # noqa: E402

say = X.say
EDGES = ("right", "top", "left", "bottom")


def edge_of(zm, x0, x1, y0, y1):
    """the edge nearest to a step midpoint"""
    d = (abs(zm.real - x1), abs(zm.imag - y1), abs(zm.real - x0), abs(zm.imag - y0))
    return int(np.argmin(d))


def per_edge(z, d, x0, x1, y0, y1):
    """per edge: steps, largest |phase| and |log modulus| step, longest step, and the moment's share of the steps on that edge"""
    zz, dd = z, d
    if abs(zz[-1] - zz[0]) > 1e-12:
        zz, dd = np.append(zz, zz[0]), np.append(dd, dd[0])
    dl = np.log(dd[1:] / dd[:-1])
    zm = 0.5 * (zz[1:] + zz[:-1])
    share = zm * dl / (2j * np.pi)
    ed = np.array([edge_of(c, x0, x1, y0, y1) for c in zm])
    rows = []
    for k, nm in enumerate(EDGES):
        m = ed == k
        rows.append(dict(edge=nm, steps=int(m.sum()), phase=float(np.abs(dl.imag[m]).max()) if m.any() else 0.0, logmod=float(np.abs(dl.real[m]).max()) if m.any() else 0.0,
                         length=float(np.abs(zz[1:] - zz[:-1])[m].max()) if m.any() else 0.0, share=complex(share[m].sum())))
    return rows


def cmd_momentdiag(a):
    tr = json.load(open(a.polish))
    st = tr["stars"][0]
    if not st.get("ok"):
        say("FAIL  the polish has no converged root: nothing to diagnose")
        return 1
    z0 = complex(*st["s"])
    zs = z0 + (1e-3 if a.mutate == "z0_off" else 0.0)       # the root the checks are told about
    out, res = [], {}
    for spec in a.box:
        name, cdir, al, x0, x1, y0, y1 = X.box_spec(spec)
        cf = X.find_cache(cdir, al, x0, x1, y0, y1)
        if cf is None:
            out.append((f"D? {spec}", True, "no cache file"))
            continue
        z, d = X.contour_values(pickle.load(open(cf, "rb")), x0, x1, y0, y1)
        bar = 1e-3 * max(x1 - x0, y1 - y0)
        inside = x0 < z0.real < x1 and y0 < z0.imag < y1
        wz, mz, _ = X.moment(z, z - z0)
        exp = zs if inside else 0j
        out.append((f"D3 {spec}", abs(mz - exp) <= bar, f"planted: |moment(s - z0) - {'z0' if inside else '0'}| {abs(mz - exp):.2e} (bar {bar:.1e}), z0 {'inside' if inside else 'outside'}, winding {wz:+.3f}"))
        w1, m1, _ = X.moment(z, d)
        row = dict(box=[x0, x1, y0, y1], inside=bool(inside), moment=[m1.real, m1.imag], offset=abs(m1 - zs), points=len(z), edges=[])
        if inside:
            w2, m2, ph = X.moment(z, d, pf=lambda s: 1.0 / (s - zs))
            out.append((f"D1 {spec}", abs(w2) <= 0.05 and abs(m2) <= bar, f"D / (s - z0): winding {w2:+.4f}, |moment| {abs(m2):.2e} (bar {bar:.1e}), largest phase step {ph:.3f}"))
            row.update(rest_winding=w2, rest_moment=[m2.real, m2.imag])
        say(f"D2  {spec}: moment of D {m1.real:+.6e} {m1.imag:+.8f}i, winding {w1:+.3f}, |moment - z0| {abs(m1 - zs):.2e}, {len(z)} points")
        for r in per_edge(z, d, x0, x1, y0, y1):
            say(f"      {r['edge']:>6}: {r['steps']:3d} steps, longest {r['length']:.2e}, phase step <= {r['phase']:.3f}, log modulus step <= {r['logmod']:.3f}, share {r['share'].real:+.3e} {r['share'].imag:+.3e}i")
            row["edges"].append(dict(r, share=[r["share"].real, r["share"].imag]))
        res[spec] = row
    for n_, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"z0 = {zs.real:+.12e} {zs.imag:+.14e}i" + (f" (mutation {a.mutate}: the polished root plus 1e-3)" if a.mutate else ""))
    say(f"{len(out) - bad} of {len(out)} diagnostic checks pass")
    if a.out:
        json.dump(dict(z0=[zs.real, zs.imag], boxes=res, checks=[(n_, bool(ok), m) for n_, ok, m in out]), open(a.out, "w"), indent=1)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["momentdiag"])
    ap.add_argument("--polish", required=True)
    ap.add_argument("--box", action="append", required=True)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    sys.exit(cmd_momentdiag(a))


if __name__ == "__main__":
    main()
