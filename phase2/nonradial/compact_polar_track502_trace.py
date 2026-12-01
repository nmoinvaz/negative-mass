"""
Diagnostic of #502: the secant of compact_polar_track502.py's `track` at one star with every evaluation printed (s, |D|, seconds, step).

Same code path as `track`: new_problem, then Z.secant from the previous star's root; only a wrapper around P.D prints.  Not a check, no
mutation.  Usage: python compact_polar_track502_trace.py --zero=s1|s2 --spec=a1.25 --prev=RE,IM [--l=2] [--nmax=40] [--method=newton|scan]
The start (--prev) is the accepted root of the star above, taken from runs/track_<zero>.json.
"""
import sys
import time

import compact_polar_track502 as T

opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
spec, l, nmax = opts["spec"], int(opts.get("l", 2)), int(opts.get("nmax", 40))
re, im = (float(x) for x in opts["prev"].split(","))
s0 = complex(re, im)


class Traced:
    def __init__(self, P):
        self.P, self.n, self.t0, self.prev = P, 0, time.time(), None

    def D(self, s):
        self.n += 1
        t = time.time()
        print(f"eval {self.n:2d} start  s = {s.real:+.10e} {s.imag:+.12e}i  |s| {abs(s):.3e}  (t = {t - self.t0:.0f} s)", flush=True)
        d = self.P.D(s)
        step = abs(s - self.prev) if self.prev is not None else float("nan")
        print(f"eval {self.n:2d} done   |D| {abs(d):.3e}  step from previous s {step:.3e}  ({time.time() - t:.1f} s)", flush=True)
        self.prev = s
        return d


def newton(f, z, nmax, h=1e-4, bar_d=1e-8, bar_step=1e-10, tmin=1 / 256):
    """damped Newton, finite-difference derivative with a real offset h, step halved until |D| decreases"""
    d = f(z)
    for it in range(nmax):
        dp = (f(z + h) - d) / h
        dz = -d / dp
        t = 1.0
        while True:
            zn = z + t * dz
            dn = f(zn)
            if abs(dn) < abs(d) or t <= tmin:
                break
            t /= 2
        print(f"newton {it:2d}: t {t:.4g}  s = {zn.real:+.10e} {zn.imag:+.12e}i  |D| {abs(dn):.3e}  step {abs(zn - z):.3e}", flush=True)
        z, d, last = zn, dn, abs(zn - z)
        if abs(d) <= bar_d and last <= bar_step:
            return z, abs(d)
    return z, abs(d)


def scan(f, z):
    """D(z + delta) / (D'(z) delta) along the real and imaginary directions, D' from the smallest offset"""
    d0 = f(z)
    for name, u in (("Re", 1.0), ("Im", 1j)):
        dp = (f(z + 1e-6 * u) - d0) / 1e-6
        print(f"scan {name}: |D| {abs(d0):.3e}  |D'| {abs(dp):.3e}  zero at distance |D/D'| {abs(d0 / dp):.3e}", flush=True)
        for dl in (1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, -1e-3, -1e-2):
            dn = f(z + dl * u)
            print(f"scan {name}: delta {dl:+.0e}  |D| {abs(dn):.3e}  D/(D0 + D' delta) = {dn / (d0 + dp * dl):.4f}", flush=True)


P, st, v = T.new_problem(spec, l)
print(f"trace {opts.get('zero')} at {spec}, l = {l}, start {s0!r}, r_m {P.rm:.2f}", flush=True)
try:
    if opts.get("method") == "scan":
        scan(Traced(P).D, s0)
        raise SystemExit(0)
    z, r = newton(Traced(P).D, s0, nmax) if opts.get("method") == "newton" else T.Z.secant(Traced(P), s0, nmax=nmax)
    print(f"end: s = {z.real:+.10e} {z.imag:+.12e}i  |D| {r:.3e}", flush=True)
except (ArithmeticError, ValueError, RuntimeError) as e:
    print(f"secant raised {type(e).__name__}: {e}", flush=True)
