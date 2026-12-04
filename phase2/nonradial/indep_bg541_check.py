"""
#541: acceptance checks for the backgrounds written by indep_bg541.py.

  --b13 A.npz B.npz      B13: max |Delta| of (A, B, u, F2) on np.linspace(0.01, 90, 40001) <= 1e-13 between two
                         backgrounds (two outer radii, here also two panelings); B13r: F2 relative on [0.01, 60] <= 1e-12.
  --e FILE.npz           checks on one background (the star statement is the file's par):
      E1  stored y and yp satisfy the ODEs of indep_polar501_bg.rhs_psi (binary128), relative with floor 1e-3, <= 1e-12
      E2  Hermite error bound h^4/384 |y''''| (y'''' from the third divided difference of the stored yp) <= 1e-14 in
          psi, u, m, nu and, through B = 1/(1 - 2m/r), in B for r >= 0.01
      E3  independent IVP (scipy DOP853, rtol 1e-13, started from the stored state at r0) against the stored y on
          r0 <= r <= 6, max abs <= 1e-10
      E4  m(R) - m(r0) = int 0.5 Q r^2 rho dr by composite 4-point Gauss-Legendre on the stored intervals, <= 1e-13
      E5  M against #6's own star (mini_bs.star_from_shoot + background.solve_star, R = 120), <= 1e-10  (--e5)
Mutations (--mutate=NAME):
  b13:  shiftA shiftB shiftu shiftF2 (1e-12 added to that output of the second background)  shiftpsi (1e-12 added to the
        stored psi of the second background)
  e:    q (E1: Q -> -Q in rhs_psi)  thin (E2: every 8th node kept)  w (E3: omega x (1 + 1e-9))
        rho (E4: the potential term dropped from rho)  w5 (E5: #6's star built at w = 0.853088)
  --info prints the numbers and exits 0 (a comparison that is not an acceptance check, e.g. against the old backgrounds)
"""
import argparse, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

import indep_polar501_bg as bgm

LD = np.longdouble


def load(path, mutate=None, shift_psi=False):
    bg = bgm.OwnBG.load(path)
    if shift_psi:
        y = bg.y.copy()
        y[0] += 1e-12
        bg.spl = CubicHermiteSpline(bg.x, y.T, bg.yp.T)
    return bg


def b13(pa, pb, mutate):
    A = load(pa)
    B = load(pb, shift_psi=(mutate == 'shiftpsi'))
    r = np.linspace(0.01, 90.0, 40001)
    a = np.array(A.arrays(r))
    b = np.array(B.arrays(r))
    k = {'shiftA': 0, 'shiftB': 1, 'shiftu': 2, 'shiftF2': 3}.get(mutate)
    if k is not None:
        b[k] += 1e-12
    d = np.abs(a - b)
    names = ('A', 'B', 'u', 'F2')
    for i, nm in enumerate(names):
        j = int(np.argmax(d[i]))
        print(f"  {nm}: max |Delta| = {d[i, j]:.3e} at r = {r[j]:.4f}")
    r2 = r[r <= 60.0]
    rel = float(np.max(np.abs(a[3, :r2.size] / b[3, :r2.size] - 1.0)))
    m13 = float(d.max())
    ok13 = m13 <= 1e-13
    ok13r = rel <= 1e-12
    print(f"B13: max |Delta| over (A, B, u, F2) = {m13:.3e} (bar 1e-13)  {'ok' if ok13 else 'FAIL'}")
    print(f"B13r: max relative |F2_a / F2_b - 1| on [0.01, 60] = {rel:.3e} (bar 1e-12)  {'ok' if ok13r else 'FAIL'}")
    print(f"M: {A.par['Mext']!r} vs {B.par['Mext']!r}, Delta = {A.par['Mext'] - B.par['Mext']:.3e}; "
          f"R {A.par['R']} vs {B.par['R']}")
    return ok13 and ok13r


def e_checks(path, mutate, e5):
    bg = bgm.OwnBG.load(path)
    par = bg.par
    x, y, yp = bg.x, bg.y, bg.yp
    if mutate == 'thin':
        keep = np.arange(0, x.size, 8)
        keep[-1] = x.size - 1
        x, y, yp = x[keep], y[:, keep], yp[:, keep]
    V, dV2 = bgm.make_V(par['LAM'], par['MU'])
    w, Q = LD(par['w']), LD(par['Q'])
    if mutate == 'q':
        Q = -Q
    ok = True
    # E1
    f = bgm.rhs_psi(x.astype(LD), y.astype(LD), w, Q, V, dV2).astype(float)
    sc = np.maximum(np.abs(yp), 1e-3)
    e1 = np.max(np.abs(f - yp) / sc, axis=1)
    o = e1.max() <= 1e-12
    ok &= o
    print(f"E1: max relative |rhs_psi(y) - yp| per component (psi, u, m, nu) = {[f'{v:.2e}' for v in e1]}  "
          f"max {e1.max():.3e} (bar 1e-12)  {'ok' if o else 'FAIL'}")
    # E2: third divided difference of yp on four consecutive nodes
    n = x.size
    i0 = np.clip(np.arange(n - 1) - 1, 0, n - 4)
    idx = i0[:, None] + np.arange(4)[None, :]
    X = x[idx]
    E = np.zeros((4, n - 1))
    for c in range(4):
        Fv = yp[c][idx]
        t = Fv.copy()
        for lev in range(1, 4):
            t = (t[:, 1:] - t[:, :-1]) / (X[:, lev:] - X[:, :-lev])
        E[c] = np.abs(6.0 * t[:, 0]) * np.diff(x)**4 / 384.0
    xm = 0.5 * (x[1:] + x[:-1])
    Bf = 1.0 / (1.0 - 2.0 * y[2, :-1] / x[:-1])
    EB = 2 * Bf**2 * E[2] / x[:-1]
    sel = xm >= 0.01
    e2 = [float(E[c].max()) for c in range(4)] + [float(EB[sel].max())]
    o = max(e2) <= 1e-14
    ok &= o
    print(f"E2: Hermite error bound per component (psi, u, m, nu) and B = {[f'{v:.2e}' for v in e2]}  "
          f"max {max(e2):.3e} (bar 1e-14)  {'ok' if o else 'FAIL'}")
    # E3
    wI = float(par['w']) * (1 + 1e-9 if mutate == 'w' else 1.0)
    sol = solve_ivp(lambda r, Y: bgm.rhs_psi(r, Y.reshape(4, 1), wI, par['Q'], V, dV2).ravel(), [x[0], 6.0], y[:, 0],
                    method='DOP853', rtol=1e-13, atol=1e-16, dense_output=True)
    tt = x[(x >= x[0]) & (x <= 6.0)][::50]
    yi = sol.sol(tt)
    ytab = y[:, (x >= x[0]) & (x <= 6.0)][:, ::50]
    e3 = np.max(np.abs(yi - ytab), axis=1)
    o = e3.max() <= 1e-10
    ok &= o
    print(f"E3: IVP vs stored on r <= 6: max abs per component = {[f'{v:.2e}' for v in e3]}  max {e3.max():.3e} "
          f"(bar 1e-10)  {'ok' if o else 'FAIL'}")
    # E4
    gx, gw = np.polynomial.legendre.leggauss(4)
    a_, b_ = x[:-1], x[1:]
    h = b_ - a_
    rr = (0.5 * (a_ + b_))[:, None] + 0.5 * h[:, None] * gx[None, :]
    A, B, u, F2 = bg.arrays(rr.ravel())
    A, B, u, F2 = (v.reshape(rr.shape) for v in (A, B, u, F2))
    kin = 0.5 * (par['w']**2 * F2 / A + u * u * F2 / B)
    rho = kin + (0.0 if mutate == 'rho' else 1.0) * V(F2)
    integ = 0.5 * par['Q'] * rr**2 * rho
    I = float(np.sum(0.5 * h[:, None] * gw[None, :] * integ))
    dm = float(y[2, -1] - y[2, 0])
    e4 = abs(I - dm)
    o = e4 <= 1e-13
    ok &= o
    print(f"E4: m(R) - m(r0) = {dm!r}, quadrature {I!r}, |diff| = {e4:.3e} (bar 1e-13)  {'ok' if o else 'FAIL'}")
    # E5
    if e5:
        import mini_bs as mb, background as Bk
        w6 = 0.853088 if mutate == 'w5' else 0.853087
        st = mb.star_from_shoot(0.08, R=120.0)
        for _ in range(3):
            st = Bk.solve_star(w6, +1, guess=st, R=st.R)
        e5v = abs(st.M - par['Mext'])
        o = e5v <= 1e-10
        ok &= o
        print(f"E5: M = {par['Mext']!r}, #6's star M = {st.M!r} (BVP rms residual {st.max_res:.1e}), |diff| = {e5v:.3e} "
              f"(bar 1e-10)  {'ok' if o else 'FAIL'}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b13', nargs=2, metavar=('A', 'B'))
    ap.add_argument('--e', metavar='FILE')
    ap.add_argument('--e5', action='store_true')
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--info', action='store_true')
    a = ap.parse_args()
    ok = True
    if a.b13:
        ok &= b13(a.b13[0], a.b13[1], a.mutate)
    if a.e:
        ok &= e_checks(a.e, a.mutate, a.e5)
    if a.info:
        print('info (not an acceptance check)')
        return 0
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
