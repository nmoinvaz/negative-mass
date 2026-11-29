#!/usr/bin/env python3
"""Is each candidate horizon pole on the line Im lambda = omega a pole of the (q, y) determinant? (issue #350)

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_poleprobe.py STATE.npz --ell=2 [--deltas=1e-2,1e-3] [--aLL=-2.5] [--threads=2]

The count multiplies every candidate pole (CLD's `horizon_poles`) out of the determinant. A candidate where the determinant is regular
would add a spurious zero. For each candidate p on the line with Re in (aLL, 0.08), ln|det| at p +- delta (delta real, on the line):
pole: ln|det(p + delta)| + ln|det(p - delta)| = 2 ln|r| - 2 ln delta, so S = d(sum / 2) / d ln delta = -1;
regular: the odd terms cancel and S = 0 up to O(delta^2). Controls: the pole -0.2277 (validated by the narrow U0 counts, S = -1) and the
midpoint between two poles (S = 0). A probe that fails to see the pole -0.2277 is broken. Exit 0 if the controls come out right.
Declared reading: S in (-1.15, -0.85) a pole; S in (-0.15, 0.15) regular; anything else is reported as unresolved.
"""
import math
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402

G.boot()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    from modecount_common import setup, horizon_poles
    st = setup(args[0], threads=int(opts.get("threads", 2)), log=lambda m: None)
    ell = int(opts.get("ell", 2))
    aLL = float(opts.get("aLL", -2.5))
    d1, d2 = (float(v) for v in opts.get("deltas", "1e-2,1e-3").split(","))
    gd = G.make_gd(st, int(opts.get("threads", 2)))
    det = G.Det(st, gd, ell, None, 0)
    w = st.omega
    P = sorted(p.real for _, p in horizon_poles(st) if abs(p.imag - w) < 1e-9 and aLL < p.real < 0.08)
    mid = [0.5 * (a + b) for a, b in zip(P, P[1:])][:1]
    print(f"D {st.D:g} M {st.M} ell {ell} omega {w:.9f}: candidate poles on Im = omega in ({aLL}, 0.08): " + ", ".join(f"{p:+.10f}" for p in P), flush=True)

    def lnd(re):
        return det(re, w)[0]

    def S(re):
        s1 = lnd(re + d1) + lnd(re - d1)
        s2 = lnd(re + d2) + lnd(re - d2)
        return (s2 - s1) / 2 / math.log(d2 / d1)

    ok = True
    for tag, pts in (("pole", P), ("regular point (midpoint of two poles)", mid)):
        for re in pts:
            s = S(re)
            if -1.15 < s < -0.85:
                reading = "a pole"
            elif -0.15 < s < 0.15:
                reading = "regular"
            else:
                reading = "UNRESOLVED"
            print(f"  {tag} {re:+.10f} + i omega: S = {s:+.4f}: {reading}", flush=True)
            if re == P[-1] and tag == "pole":
                ok &= reading == "a pole"
            if tag != "pole":
                ok &= reading == "regular"
    print(f"controls (pole {P[-1]:+.4f}, midpoint): {'ok' if ok else 'FAIL'}", flush=True)
    print(f"exit {0 if ok else 1}", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
