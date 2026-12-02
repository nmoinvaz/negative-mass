#!/usr/bin/env python3
"""The coordinator's cross-machine recheck of #512's s1 track (criteria RC1 to RC3 in negative-mass-raw I512-mac-review/README.md).

    CP_SNAP=<copy of I512-rpi5/stars512>/snap R512=<that copy's parent> python3 compact_polar_dilute512_recheck.py --track=<I512-rpi5>/runs/down_s1.json [--mutate=ref_shift]
    ... --track=<I517-rpi5>/runs/down_s1.json --stars=1.0175,1.03 --offset=1e-5     (#517's review, stars of I517-rpi5)

At alpha_0 = 1.0575 and 1.08, the secant of #502/#505 (`attempt`, no variants) starts at the runner's s1 plus (+2e-6 + 1e-3 i) and plus
(-2e-6 - 1e-3 i); each root must equal the runner's within 1e-8 (RC1, RC2) and have Re s > 1e-4 (RC3). It shares the determinant, the
stars and the secant with the code under test: a reproduction on another machine from new starts, not an independent check.
Mutation `ref_shift`: the runner's s1 plus 1e-6 as the reference (RC1 and RC2 fail).
"""
import argparse
import json
import sys

import compact_polar_onset505 as O

STARS = (1.0575, 1.08)
OFFSETS = {"RC1": complex(2e-6, 1e-3), "RC2": complex(-2e-6, -1e-3)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--track", required=True)
    ap.add_argument("--limit", type=float, default=3600.0)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--stars", default=None, help="comma-separated alpha_0 (default 1.0575,1.08)")
    ap.add_argument("--offset", type=float, default=None, help="start offset d: starts s1 + (d + d i) and s1 - (d + d i) (default #512's)")
    ap.add_argument("--diag", default=None, help="ALPHA: diagnostic after RC1/RC2 failed, starts at distances 1e-6 to 3e-4 in four directions")
    a = ap.parse_args()
    tr = json.load(open(a.track))
    ref = {s["alpha"]: complex(*s["s"]) for s in tr["stars"]}
    if a.diag:
        al = float(a.diag)
        for dist in (1e-6, 1e-5, 1e-4, 3e-4):
            for ang in (1, 1j, -1, -1j):
                rec, _ = O.attempt(2, al, ref[al] + dist * ang, None, None, a.limit, True)
                z = complex(*rec["s"])
                print(f"diag alpha_0 {al} start s1 + {dist:.0e} x {ang}: root {z.real:+.6e} {z.imag:+.9f}i, |D| {rec['absD']:.1e}, status {rec['status']}, "
                      f"{rec['nD']} evaluations, |root - s1| {abs(z - ref[al]):.1e}", flush=True)
        return 0
    ok = True
    stars = tuple(float(v) for v in a.stars.split(",")) if a.stars else STARS
    offsets = {"RC1": complex(a.offset, a.offset), "RC2": complex(-a.offset, -a.offset)} if a.offset else OFFSETS
    for al in stars:
        s1 = ref[al] + (1e-6 if a.mutate == "ref_shift" else 0.0)
        for cid, off in offsets.items():
            rec, _ = O.attempt(2, al, s1 + off, None, None, a.limit, True)
            z = complex(*rec["s"])
            d = abs(z - s1)
            good = rec["status"] == "converged" and d <= 1e-8
            grow = z.real > 1e-4
            ok &= good and grow
            print(f"{cid} {'PASS' if good else 'FAIL'}: alpha_0 {al}: start s1{off:+.1e}, root {z.real:+.6e} {z.imag:+.9f}i, |D| {rec['absD']:.1e}, "
                  f"status {rec['status']}, {rec['nD']} evaluations; |root - runner's s1| {d:.1e} (bar 1e-8)")
            print(f"RC3 {'PASS' if grow else 'FAIL'}: alpha_0 {al} ({cid} start): Re s {z.real:+.4e} > 1e-4")
    print(f"recheck: {'PASS' if ok else 'FAIL'}" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
