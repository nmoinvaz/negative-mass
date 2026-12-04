#!/usr/bin/env python
"""#539: descriptive table from the json of `compact_polar_moment539.py real` (runs/real539_none.json of the raw folder).

Not a check: nothing here has a bar, and it was written after the real boxes were read.  It prints, per box, the observed bias obs = M - z0 (count 1) or M
(count 0), P-N's prediction Delta_N, the remainder rho = obs - Delta_N (minus the error of the corrected moment), and the same per unit area, then the
additivity of obs over the bisection of locR and the density of S2 against its neighbours.
usage: compact_polar_moment539_describe.py runs/real539_none.json
"""
import json
import os
import sys

import numpy as np


def cx(p):
    return complex(p[0], p[1])


def main(path):
    boxes = json.load(open(path))["boxes"]
    by = {b["spec"]: b for b in boxes}
    print(f"{'box':22s} {'cnt':>3s} {'area':>9s} {'|obs|':>9s} {'|dN|':>9s} {'ang(dN/obs)':>11s} {'|rho|':>9s} {'|rho|/|obs|':>11s} {'|obs|/A':>8s} {'arg obs':>8s} {'|rho|/A':>8s}")
    for b in boxes:
        x0, x1, y0, y1 = b["box"]
        area = (x1 - x0) * (y1 - y0)
        obs, dn = cx(b["obs_c"]), cx(b["dN"])
        rho = obs - dn
        print(f"{b['name']:22s} {int(round(b['wind'])):+3d} {area:9.3e} {abs(obs):9.3e} {abs(dn):9.3e} {np.degrees(np.angle(dn / obs)):11.1f} {abs(rho):9.3e} "
              f"{abs(rho) / abs(obs):11.2f} {abs(obs) / area:8.1f} {np.degrees(np.angle(obs)):8.1f} {abs(rho) / area:8.1f}")
    print()
    print("per unit area, complex (re im, arg in degrees); the same-star boxes are the six at 1.01265")
    dens = {}
    for b in boxes:
        x0, x1, y0, y1 = b["box"]
        area = (x1 - x0) * (y1 - y0)
        obs, dn = cx(b["obs_c"]), cx(b["dN"])
        dens[b["spec"]] = ((obs - dn) / area, obs / area, dn / area)
        r, o, n = dens[b["spec"]]
        print(f"{b['name']:22s} rho/A {r.real:+8.2f}{r.imag:+8.2f}i (arg {np.degrees(np.angle(r)):7.1f})   obs/A {o.real:+8.2f}{o.imag:+8.2f}i   dN/A {n.real:+8.2f}{n.imag:+8.2f}i")
    same = [dens[k][0] for k in ("locR:", "locR:A", "locR:B", "locR:BA", "locR:BB", "S2") if k in dens]
    if len(same) >= 2:
        m = np.mean(same)
        print(f"rho/A over the same-star boxes: mean {m.real:+.2f}{m.imag:+.2f}i, largest |rho/A - mean| {max(abs(v - m) for v in same):.2f} ({max(abs(v - m) for v in same) / abs(m):.2f} of |mean|)")
        sn = [dens[k][2] for k in ("locR:", "locR:A", "locR:B", "locR:BA", "locR:BB", "S2") if k in dens]
        mn = np.mean(sn)
        print(f"dN/A over the same boxes: mean {mn.real:+.2f}{mn.imag:+.2f}i, largest |dN/A - mean| {max(abs(v - mn) for v in sn):.2f} ({max(abs(v - mn) for v in sn) / abs(mn):.2f} of |mean|)")
    print()
    # R_s = R_c + T(s) e^(-i theta) is recorded per node; ln R_s is non-holomorphic through T.  rho = c Delta(ln R_s) with one complex c per star would
    # make the remainder the power-law term c ln(R_s / r_m) that the README listed among the residuals P-N does not cover.
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import compact_polar_moment539 as M5
    print("descriptive, written after the boxes were read: rho = c Delta(ln R_s), c = rho / Delta(ln R_s) per box (nodes and recorded R_s of the box)")
    cs = {}
    for b in boxes:
        z, _, Rs, _ = M5.load_rec(b["name"], *b["box"])
        dT = M5.delta_nodes(z, np.log(Rs))
        rho = cx(b["obs_c"]) - cx(b["dN"])
        cs[b["spec"]] = rho / dT
        c = cs[b["spec"]]
        print(f"{b['name']:22s} Delta(ln R_s) {dT.real:+.4e}{dT.imag:+.4e}i   c = {c.real:+.3f}{c.imag:+.3f}i (|c| {abs(c):.3f}, arg {np.degrees(np.angle(c)):6.1f})")
    cm = [cs[k] for k in ("locR:", "locR:A", "locR:B", "locR:BA", "locR:BB", "S2") if k in cs]
    if len(cm) >= 2:
        m = np.mean(cm)
        print(f"c over the six boxes at 1.01265: mean {m.real:+.3f}{m.imag:+.3f}i, largest |c - mean| {max(abs(v - m) for v in cm):.3f} ({max(abs(v - m) for v in cm) / abs(m):.2f} of |mean|)")
    print()
    if all(k in by for k in ("locR:", "locR:A", "locR:B")):
        s = cx(by["locR:A"]["obs_c"]) + cx(by["locR:B"]["obs_c"])
        t = cx(by["locR:"]["obs_c"])
        print(f"additivity of obs: A + B = {s.real:+.4e}{s.imag:+.4e}i, locR = {t.real:+.4e}{t.imag:+.4e}i, |difference| {abs(s - t):.2e} ({abs(s - t) / abs(t):.1e} of |locR|)")
        s = cx(by["locR:A"]["dN"]) + cx(by["locR:B"]["dN"])
        t = cx(by["locR:"]["dN"])
        print(f"additivity of Delta_N: A + B = {s.real:+.4e}{s.imag:+.4e}i, locR = {t.real:+.4e}{t.imag:+.4e}i, |difference| {abs(s - t):.2e}")
    if all(k in by for k in ("locR:B", "locR:BA", "locR:BB")):
        s = cx(by["locR:BA"]["obs_c"]) + cx(by["locR:BB"]["obs_c"])
        t = cx(by["locR:B"]["obs_c"])
        print(f"additivity of obs: BA + BB = {s.real:+.4e}{s.imag:+.4e}i, B = {t.real:+.4e}{t.imag:+.4e}i, |difference| {abs(s - t):.2e} ({abs(s - t) / abs(t):.1e} of |B|)")
    if "S2" in by:
        b = by["S2"]
        x0, x1, y0, y1 = b["box"]
        area = (x1 - x0) * (y1 - y0)
        print(f"S2 (own nodes, inside locR, holds z0): obs/A = {cx(b['obs_c']) / area:.2f}; locR obs/A = " + (f"{cx(by['locR:']['obs_c']) / 1.0e-5:.2f}" if "locR:" in by else "-"))


if __name__ == "__main__":
    main(sys.argv[1])
