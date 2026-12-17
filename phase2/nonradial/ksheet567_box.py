#!/usr/bin/env python
"""#567: argument-principle counts of D in a box of the k plane about a star's root, at both ends of a bracket (README of I567-rpi5, Amendment 5).

D of #520's ray is analytic in k, so the winding number of D on the boundary of a box is the number of zeros of D inside it.  The ring code is #565's
`box_winding` (compact_polar_follow518_compass, imported unchanged: samples refined until neighboring phases differ by at most pi/3); only the box is new.

  box --track=F --alpha=A [--H=1e-3] [--mutate=M] --out=F    count at the root of the star A of the track F (a square of half-width H about the root in k)
  selftest [--mutate=M]                                       planted truth: the same ring on a synthetic D of known zero (no PDE)

Mutations: box_shift (the box moved 2 H along Re k: the zero lies outside the ring), box_coarse (1 node per side, no refinement: the turning phase aliases; 2 nodes per side did not fire, dev/amend5/)."""
import argparse
import cmath
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ksheet567 as K            # noqa: E402
from compact_polar_follow518_compass import box_winding     # noqa: E402

H_BOX = 5e-4                      # 20 gamma of the c03 doublet (2.6e-5); the phase of D turns less over a smaller ring
STEP_BAR = math.pi / 3 + 1e-9     # the refinement's bound (#565's R4 step bound)


def say(m):
    print(m, flush=True)


def ring(D, kc, H, mutate=None):
    if mutate == "box_shift":
        kc = kc + 2 * H
    n0, md = (1, 100.0) if mutate == "box_coarse" else (8, math.pi / 3)
    cnt, smp, mx, passes = box_winding(D, kc.real - H, kc.real + H, kc.imag - H, kc.imag + H, n0=n0, max_dphi=md)
    ad = [abs(d) for _, d in smp]
    return dict(count=cnt, n=len(smp), max_step=mx, passes=passes, dmin=float(min(ad)), dmax=float(max(ad)), H=H, center=[kc.real, kc.imag],
                samples=[[k.real, k.imag, d.real, d.imag] for k, d in smp])


def integer(c, tol=1e-6):
    return abs(c - round(c)) <= tol


def cmd_box(a):
    d, st = K.load_stars(a.track)
    rec = next(r for r in st if abs(r["alpha"] - a.alpha) < 1e-9)
    kc = complex(*rec["k"])
    be = K.RealBackend(3)
    info = be.star(a.alpha)
    W = K.KD(be, a.alpha, info["w"], None, kref=kc)
    t = time.time()
    res = ring(W.D, kc, a.H, a.mutate)
    res.update(alpha=a.alpha, k_root=[kc.real, kc.imag], a=kc.real, b=kc.imag, re_s=rec["re_s"], ratio=rec["ratio"], seconds=time.time() - t, mutate=a.mutate)
    ok = integer(res["count"]) and res["max_step"] <= STEP_BAR
    say(f"alpha_0 = {a.alpha:.5f}  root k = {kc.real:+.4e} {kc.imag:+.6f}i  box half-width {a.H:g}  count {res['count']:+.6f}  nodes {res['n']}  max step {res['max_step']:.3f}  "
        f"passes {res['passes']}  |D| on the ring {res['dmin']:.2e} .. {res['dmax']:.2e}  {'RESOLVED' if ok else 'NOT RESOLVED'}  ({res['seconds']:.0f} s)")
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    return 0 if ok else 1


def cmd_selftest(a):
    """analytic planted functions (the argument principle needs them; the tracker's planted doublet is not analytic): a simple zero with s1's turning phase, two zeros, a zero beside
    a pole (D has none known; a count of 0 on the real star is read as this case or as no zero), and a ring that excludes the zero"""
    mut = a.mutate
    out = []
    k0 = 3e-7 + 0.2308j
    H = H_BOX
    kap = 1.1e4

    def Dz(k):
        return 0.267 * (k - k0) * cmath.exp(1j * kap * (k - k0))

    def Dtwo(k):
        return 0.267 * (k - k0) * (k - k0 - 2e-4 * (1 + 1j)) * cmath.exp(1j * kap * (k - k0))

    def Dpole(k):
        return 0.03j * (k - k0) / (k - k0 + 2.6e-5j) * cmath.exp(1j * kap * (k - k0))

    def add(cid, D, kc, want, bar):
        r = ring(D, kc, H, mut)
        ok = integer(r["count"]) and round(r["count"]) == want and (mut == "box_coarse" or r["max_step"] <= STEP_BAR)
        out.append(dict(id=cid, verdict="PASS" if ok else "FAIL", value=r["count"], want=want, nodes=r["n"], bar=bar))

    add("N1a", Dz, k0, 1, "a simple zero with the turning phase of s1, ring centered on it: 1")
    add("N1b", Dz, k0 + 0.4 * H * (1 + 1j), 1, "the same, ring off-center by 0.57 H: 1")
    add("N1c", Dz, k0 - 3e-7, 1, "the same, ring centered 3e-7 to the left (a zero 6e-7 from the b axis): 1")
    add("N2", Dtwo, k0 + 1e-4 * (1 + 1j), 2, "two zeros 2.8e-4 apart inside: 2")
    add("N0", Dz, k0 + 4 * H, 0, "ring 4 H away from the zero: 0")
    add("NP", Dpole, k0, 0, "a zero beside a pole 2.6e-5 away, both inside: 0")
    for o in out:
        say(f"{o['id']:4s} {o['verdict']}  count {o['value']:+.6f} (want {o['want']}, {o['nodes']} nodes)  ({o['bar']})")
    fails = [o["id"] for o in out if o["verdict"] == "FAIL"]
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    if mut:
        want = EXPECT[mut]
        fired = [f for f in want if f in fails]
        say(f"mutation {mut}: failed {fails or 'none'}; expected to fire {want}: {'FIRED' if fired else 'NOT FIRED'}")
        return 0 if fired else 2
    say("selftest: " + ("PASS" if not fails else f"FAIL {fails}"))
    return 0 if not fails else 1


EXPECT = dict(box_shift=["N1a", "N1b", "N1c", "N2"], box_coarse=["N2"])


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("box")
    b.add_argument("--track", required=True)
    b.add_argument("--alpha", type=float, required=True)
    b.add_argument("--H", type=float, default=H_BOX)
    b.add_argument("--mutate", default=None)
    b.add_argument("--out", default=None)
    s = sub.add_parser("selftest")
    s.add_argument("--mutate", default=None)
    s.add_argument("--out", default=None)
    a = p.parse_args()
    return {"box": cmd_box, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
