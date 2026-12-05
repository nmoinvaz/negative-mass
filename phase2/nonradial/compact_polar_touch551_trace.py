#!/usr/bin/env python3
"""
Diagnostic for #551 (not a registered check): the secant of #366 (`Z.secant`, second point at s0 (1 + 1e-6)) traced iterate by iterate from the
verified compass root of a star, and the same iteration with the second point at s0 + delta.  Prints every iterate and |D|.

  python3 compact_polar_touch551_trace.py --alpha=1.1812 --re=6.3192466911e-13 --im=0.47855085896878 [--deltas=4.8e-7,1e-10] [--nmax=40]

Status: numerical evidence.
"""
import argparse
import sys
import time

import compact_polar_touch551_cls as C

say = C.say


def trace(D, z0, z1, nmax, tol=1e-14):
    f0, f1 = D(z0), D(z1)
    say(f"    it  0  z {z0.real:+.6e} {z0.imag:+.13e}i  |D| {abs(f0):.3e}")
    say(f"    it  1  z {z1.real:+.6e} {z1.imag:+.13e}i  |D| {abs(f1):.3e}")
    for i in range(nmax):
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0, z1 = z1, f1, z2
        f1 = D(z1)
        say(f"    it {i + 2:2d}  z {z1.real:+.6e} {z1.imag:+.13e}i  |D| {abs(f1):.3e}  step {abs(z1 - z0):.2e}")
        if abs(z1 - z0) < tol:
            break
    return z1, abs(f1), abs(z1 - z0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, required=True)
    ap.add_argument("--re", type=float, required=True)
    ap.add_argument("--im", type=float, required=True)
    ap.add_argument("--deltas", default="4.8e-7,1e-10", help="second-point displacements (the first, 1e-6 |s0|, is #366's)")
    ap.add_argument("--nmax", type=int, default=40)
    a = ap.parse_args()
    al = round(a.alpha, 4)
    P, _ = C.problem_of(al, 1e-12)
    s0 = complex(a.re, a.im)
    for d in (float(x) for x in a.deltas.split(",")):
        t0 = time.time()
        say(f"alpha_0 = {al:.4f}: secant from {s0.real:+.10e} {s0.imag:+.13e}i, second point displaced by {d:.1e} along s0")
        z, r, last = trace(P.D, s0, s0 + d * s0 / abs(s0), a.nmax)
        say(f"  end: z = {z.real:+.12e} {z.imag:+.14e}i  |D| {r:.2e}  last step {last:.1e}  ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
