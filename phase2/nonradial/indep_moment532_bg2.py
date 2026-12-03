"""
#532 B0: the mini-star background of a stored OwnBG file (indep_moment532_minibs.py), checked on its own before any
collocation matrix is built from it.

Checks (exit 1 if one fails):
  B0a  the static-star ODE residual of the Hermite spline (indep_polar501_bg.ode_residual) is <= 1e-10 per component
  B0b  the tail: (u + k - c1/r - c2/r^2) r^3, the next series term of d ln(phi)/dr = -k + c1/r + c2/r^2 + c3/r^3, lies in
       [1.4, 1.9] at r = 30, 50, 70, 90 and changes by < 0.1 between r = 70 and 90 (c1, c2 = tail_coef, true2, M = Mext)
  B0c  against the second star (--other, the same own_star solved to another R): |A, B, u, F2 differences| <= 1e-8 on [0.01, 90]
  B0d  against the stored R = 60 star: the boundary layer of the R = 60 solution, u_60 - u at r = 55 over r = 59, is
       exp(-8 k) within 20 %
Mutations: bgq, bgw (omega -> 1.01 omega in the ODE residual) (B0a fails), tailk (k -> 1.001 k in B0b), tailm (M -> -M in B0b), swap60 (B0c compares against the
stored R = 60 star: fails), layerk (B0d with k -> 1.5 k).
Usage: python indep_moment532_bg2.py --bg minibs_R130.npz --other minibs_R150.npz [--mutate ...]
"""
import argparse, sys
import numpy as np
import indep_polar501 as ip
import indep_polar501_bg as bgm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bg', required=True)
    ap.add_argument('--other', required=True)
    ap.add_argument('--mutate', default=None, choices=('bgq', 'bgw', 'tailk', 'tailm', 'swap60', 'layerk'))
    a = ap.parse_args()
    bg = bgm.OwnBG.load(a.bg)
    oth = ip.load_bg('mini') if a.mutate == 'swap60' else bgm.OwnBG.load(a.other)
    s60 = ip.load_bg('mini')
    k = float(np.sqrt(1.0 - bg.par['w'] ** 2))
    M = bg.par['Mext']
    bad = []
    print(f"star: omega = {bg.par['w']}, k = {k:.12f}, M = {M:.16f}, nodes {len(bg.x)}, last node {bg.x[-1]}")

    w0 = bg.par['w']
    if a.mutate == 'bgw':
        bg.par['w'] = 1.01 * w0
    res = bgm.ode_residual(bg, mutate='bgq' if a.mutate == 'bgq' else None)
    bg.par['w'] = w0
    print("B0a ode_residual per component (psi, u, m, nu): " + " ".join(f"{x:.2e}" for x in res))
    if np.max(res) > 1e-10:
        bad.append('B0a')

    kk = k * 1.001 if a.mutate == 'tailk' else k
    c1, c2 = bgm.tail_coef(M, k, 0, 'true2', 'msign' if a.mutate == 'tailm' else None)
    t = {}
    for r in (30.0, 50.0, 70.0, 90.0):
        u = float(bg.spl(np.array([r]))[0][1])
        t[r] = (u + kk - c1 / r - c2 / r ** 2) * r ** 3
        print(f"B0b r = {r:.0f}: u = {u:.12f}, (u + k - c1/r - c2/r^2) r^3 = {t[r]:+.5f}")
    if not all(1.4 <= v <= 1.9 for v in t.values()) or abs(t[90.0] - t[70.0]) >= 0.1:
        bad.append('B0b')

    r = np.linspace(0.01, 90.0, 40001)
    A1, A2 = bg.arrays(r), oth.arrays(r)
    d = [float(np.max(np.abs(np.asarray(x) - np.asarray(y)))) for x, y in zip(A1, A2)]
    print("B0c max |difference| of (A, B, u, F2) on [0.01, 90]: " + " ".join(f"{x:.2e}" for x in d))
    if max(d) > 1e-8:
        bad.append('B0c')

    kl = k * 1.5 if a.mutate == 'layerk' else k
    du = {x: float(s60.spl(np.array([x]))[0][1] - bg.spl(np.array([x]))[0][1]) for x in (50.0, 55.0, 58.0, 59.0, 60.0)}
    print("B0d u_60 - u at r = " + ", ".join(f"{x:.0f}: {v:.3e}" for x, v in du.items()))
    ratio, want = du[55.0] / du[59.0], float(np.exp(-8 * kl))
    print(f"B0d ratio du(55)/du(59) = {ratio:.5f}, exp(-8 k) = {want:.5f}")
    if abs(ratio / want - 1) > 0.2:
        bad.append('B0d')
    print('FAIL: ' + ' '.join(bad) if bad else 'ok')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
