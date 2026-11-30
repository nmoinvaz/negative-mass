#!/usr/bin/env python
"""#366: the zero of the polar determinant D(s) of the compact phantom star (alpha_0 = 1.30, l = 2) near s = 1e-4 + 0.019i
and 7e-7 + 0.215i (coordinator; the first found where box n1_l2's left edge Re s = 1e-4 passed within 7e-7 of it, the second from box
n3b_l2's count of 2).

    CP_SNAP=<I6-mac/stars/snap> python compact_polar_zero366.py [--mutate=shift_ell]

D(s) is #6's polar_solver.PolarProblem on the T10 star (compact_polar.make_star, problem; rtol 1e-10, phi_cut 1e-9). The zero is found by
the secant method from 1e-4 + 0.019068i, then again under #6's convergence variants (compact_polar.VARIANTS) and with the Zerilli Riccati
start moved 2, 4 and 8 times farther out (winding2's --zfac). The winding
count of the box Re s in [5e-5, 1.5e-4], Im s in [0.018, 0.020] is winding2.py's (command in the note). Mutation shift_ell (l = 3 in place
of 2): the zero is not there. Numerical evidence; the solver is #6's, so this is not an independent check.
"""
import sys
import time

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar as CP                                # noqa: E402
sys.argv = sys_argv

STARTS = (1e-4 + 0.019068j, 1e-6 + 0.215469j)          # s1 (found from box n1) and s2 (from box n3b, #366 lane 4)


def secant(P, s0, tol=1e-14, nmax=40):
    z0, z1 = s0, s0 * (1 + 1e-6)
    f0, f1 = P.D(z0), P.D(z1)
    for _ in range(nmax):
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0, z1 = z1, f1, z2
        f1 = P.D(z1)
        if abs(z1 - z0) < tol:
            break
    return z1, abs(f1)


def main():
    mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
    l = 3 if mut == "shift_ell" else 2
    st = CP.make_star("a1.30", 1e-10)[0]
    for S0 in STARTS:
        print(f"compact_polar_zero366.py: alpha_0 = 1.30, l = {l}, start {S0}, mutation {mut}", flush=True)
        one(st, l, S0)


def one(st, l, S0):
    for name, v in CP.VARIANTS.items():
        v = dict(v)
        rf = v.pop("rfac", 1.0)
        v.setdefault("rtol", CP.RTOL)
        v.setdefault("phi_cut", CP.PHICUT)
        t = time.time()
        P = CP.problem(CP.make_star("a1.30", 1e-10, rf)[0], l, **v)
        z, r = secant(P, S0)
        print(f"  variant {name:14s}: zero s = {z.real:+.10e} {z.imag:+.12e}i, |D| {r:.1e}, r_m {P.rm:.2f}  ({time.time() - t:.0f} s)", flush=True)
    for zfac in (2.0, 4.0, 8.0):
        P = CP.problem(st, l, rtol=CP.RTOL, phi_cut=CP.PHICUT)
        zq = P.zerilli_q
        P.zerilli_q = (lambda zq_, zf: (lambda s, r_start=None: zq_(s, r_start=P.rm + zf * (40.0 + 20.0 * l) / abs(s) + 50.0)))(zq, zfac)
        z, r = secant(P, S0)
        rs = P.rm + zfac * (40.0 + 20.0 * l) / abs(z) + 50.0
        print(f"  Zerilli start x{zfac:g} (r = {rs:.0f}, 2 Re s r = {2 * z.real * rs:.2f}): zero s = {z.real:+.10e} {z.imag:+.12e}i, |D| {r:.1e}", flush=True)


if __name__ == "__main__":
    main()
