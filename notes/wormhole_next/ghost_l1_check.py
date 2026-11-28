#!/usr/bin/env python3
"""Checks of ghost_l1.py that do not depend on the determinant's conditioning (issue #36). Each can fail, and each has a
mutation (`--mutate=NAME`, one at a time) that must make it fail:

    python3 ghost_l1_check.py BG.npz [--mutate=noL|signT|noterm]

  F  flat space, c = a = 1: psi = r^l is static, so lambda = -l, q = x^l, y = l x^l solves the (q, y) system exactly
     (n = 2, 3, 8; l = 0..3). Limit 1e-14. noL drops the l term; it must fail for l >= 1.
  B  CLD's exact boost psi = phi_Ch (lambda = 0, l = 0): with p, m from the background's centre series and q from
     T q = c (p - m) / x - (p + m), the system's right-hand side must equal the finite-difference derivative of (q, y).
     Limit 1e-8 (the finite difference). signT flips the sign of T; it must fail.
  S  the Frobenius starts at both ends: (S_0 - nu) Y_0 = 0 (centre) and S_0 Y_0 = 0 with a zero q row (horizon), limit
     1e-9, for l = 0, 1, 2; and the start with K against K + 6 terms (K = 48 by default), limit 1e-12 relative. noterm uses the centre
     exponent nu = l + 1 for l >= 1; it must fail.
"""
import sys

import numpy as np

import ghost_l1 as G

LIM_F, LIM_B, LIM_S, LIM_K = 1e-14, 1e-8, 1e-9, 1e-12


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    mut = opts.get("mutate")
    KB = int(opts.get("K", 48))
    bg = G.Bg(args[0])
    bad = 0

    # F
    worst = 0.0
    for n in (2, 3, 8):
        for l in range(4):
            L = l * (l + n - 1) if mut != "noL" else 0.0
            x = 0.37
            T = np.array([[-float(l)]], complex)
            q = np.array([[x ** l]], complex)
            y = np.array([[l * x ** l]], complex)
            c, a2 = np.array([1.0]), np.array([1.0])
            dq, dy = G.rhs(x, c, a2, T, n, L, q, y)
            ey = l * l * x ** (l - 1) if l > 0 else 0.0
            worst = max(worst, abs(dq[0, 0] - l * x ** (l - 1)), abs(dy[0, 0] - ey))
    ok = worst < LIM_F
    bad += not ok
    print(f"F flat static solution, n = 2, 3, 8, l = 0..3: max residual {worst:.2e} (limit {LIM_F:.0e}) {'PASS' if ok else 'FAIL'}")

    # B
    M, n, om = bg.M, bg.n, bg.omega
    C0 = np.load(args[0])["C0"]
    sig = bg.sig[0]
    T = om * bg.Dm * (-1.0 if mut == "signT" else 1.0)
    k = np.arange(C0.shape[0])

    def fields(x):
        return np.einsum("k,kfm->fm", (x / sig) ** k, C0)

    def qy(x):
        p, m, a, c = fields(x)
        return np.linalg.solve(T, c * (p - m) / x - (p + m)), p + m

    worst = 0.0
    R = bg.radius(0)
    for x in (0.15 * R, 0.3 * R, 0.5 * R):  # inside the centre series' radius of convergence
        h = 1e-6
        qp, yp = qy(x + h)
        qm, ym = qy(x - h)
        q0, y0 = qy(x)
        p, m, a, c = fields(x)
        dq, dy = G.rhs(x, c, a * a, T.astype(complex), n, 0.0, q0[:, None].astype(complex), y0[:, None].astype(complex))
        worst = max(worst, np.abs((qp - qm) / (2 * h) - dq[:, 0]).max(), np.abs((yp - ym) / (2 * h) - dy[:, 0]).max())
    ok = worst < LIM_B
    bad += not ok
    print(f"B exact boost (lambda = 0) at D = {bg.D:g}: max |finite difference - rhs| {worst:.2e} (limit {LIM_B:.0e}) "
          f"{'PASS' if ok else 'FAIL'}")

    # S
    for l in (0, 1, 2):
        sv = G.Solver(bg, l, K=KB + 6)
        for e in (0, 1):
            if mut == "noterm" and e == 0 and l >= 1:
                sv.l = l + 1
            Y, res = sv.start(e, -0.4)
            ok = res < LIM_S
            bad += not ok
            print(f"S l = {l} {'centre ' if e == 0 else 'horizon'} Frobenius start: residual of the leading order "
                  f"{res:.2e} (limit {LIM_S:.0e}) {'PASS' if ok else 'FAIL'}")
        sv.l = l
        for e in (0, 1):
            Y30, _ = sv.start(e, 0.3 + 1.0j, K=KB)
            Y24, _ = sv.start(e, 0.3 + 1.0j, K=KB + 6)
            r = np.abs(Y30 - Y24).max() / np.abs(Y30).max()
            ok = r < LIM_K
            bad += not ok
            print(f"S l = {l} {'centre ' if e == 0 else 'horizon'} start, K = {KB} against {KB + 6} terms at 0.3 + 1.0i: "
                  f"{r:.2e} (limit {LIM_K:.0e}) {'PASS' if ok else 'FAIL'}")
    print(f"{'all checks pass' if not bad else f'{bad} check(s) FAIL'}" + (f" (mutation {mut})" if mut else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    sys.exit(main())
