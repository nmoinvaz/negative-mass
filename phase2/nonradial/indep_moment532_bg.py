"""
#532: the background arrays of the mini star beyond its last stored node R = x[-1], raw (the CubicHermiteSpline's
extrapolation, as #501, #528 and #531 used it) and with ExtBG's analytic Yukawa exterior.

Checks (exit 1 if one fails):
  X1a  ExtBG equals the raw background bit for bit at every r <= R
  X1b  ExtBG's u equals -k - 1/r to 1e-12 for r > R (k = sqrt(1 - w^2))
  X1c  the raw background's u at r = 70 differs from -k - 1/r by more than 0.1 (the extrapolation is not the exterior)
  X1d  ExtBG's m equals m(R) beyond R, and m(R) equals the star's mass Problem.M within 1e-3 (relative)
Mutations: extk (k -> 1.01 k: X1b fails), extlog (drops -1/r: X1b fails), extm (m = 0 beyond R: X1d fails).
Usage: python indep_moment532_bg.py [--mutate extk|extlog|extm]
"""
import argparse, sys
import numpy as np
import indep_polar501 as ip
import indep_moment532 as im


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--mutate', default=None, choices=im.EXT_MUTATIONS)
    a = ap.parse_args()
    raw = ip.load_bg(a.case)
    ext = im.ExtBG(raw, a.mutate)
    R = ext.R
    k = float(np.sqrt(1.0 - raw.par['w'] ** 2))
    print(f"case={a.case} mutate={a.mutate} R = {R:.6f} w = {raw.par['w']:.9f} k = {k:.9f}")
    print("   r        u raw      u ext     -k-1/r     m raw      m ext     psi raw    psi ext")
    for r in (20.0, 40.0, 59.99, 60.0, 61.0, 62.0, 65.0, 70.0, 80.0, 90.0):
        rr = np.array([r])
        psi_r, u_r, m_r, nu_r = raw.spl(rr).T
        psi_e, u_e, m_e, nu_e = ext.bg.spl(np.minimum(rr, R)).T
        Ae, Be, ue, F2e = ext.arrays(rr)
        # recover m and psi from the returned arrays: B = 1/(1 - 2m/r), F2 = exp(2 psi)
        me = 0.5 * rr * (1.0 - 1.0 / Be)
        psie = 0.5 * np.log(F2e)
        print(f"{r:7.2f} {u_r[0]:10.4f} {ue[0]:10.4f} {-k - 1.0 / r:10.4f} {m_r[0]:10.6f} {me[0]:10.6f} "
              f"{psi_r[0]:10.4f} {psie[0]:10.4f}")
    fail = []
    rin = np.linspace(1.0, R, 400)
    Ar, Br, ur, Fr = raw.arrays(rin)
    Ae, Be, ue, Fe = ext.arrays(rin)
    d = max(float(np.max(np.abs(x - y))) for x, y in ((Ar, Ae), (Br, Be), (ur, ue), (Fr, Fe)))
    print(f"X1a max |ExtBG - raw| over 400 points in [1, R] = {d:.1e}")
    if d != 0.0:
        fail.append(f'X1a {d:.1e} != 0')
    rout = np.linspace(R + 0.5, 90.0, 60)
    _, _, uo, _ = ext.arrays(rout)
    e = float(np.max(np.abs(uo - (-k - 1.0 / rout))))
    print(f"X1b max |ExtBG u + k + 1/r| over 60 points in (R, 90] = {e:.1e}")
    if e > 1e-12:
        fail.append(f'X1b {e:.1e} > 1e-12')
    _, _, ur70, _ = raw.arrays(np.array([70.0]))
    g = float(abs(ur70[0] + k + 1.0 / 70.0))
    print(f"X1c raw u(70) = {ur70[0]:.4f}, -k - 1/70 = {-k - 1.0 / 70.0:.4f}, difference {g:.3f}")
    if g <= 0.1:
        fail.append(f'X1c {g:.3f} <= 0.1')
    _, Bo, _, _ = ext.arrays(rout)
    mo = 0.5 * rout * (1.0 - 1.0 / Bo)
    mR = float(raw.spl(np.array([R]))[0, 2])
    Pm = ip.Problem(ext, ell=2, N=41, L=20.0, rfar=2000.0).M
    spread = float(np.max(np.abs(mo - mR)))
    rel = abs(mR - Pm) / abs(Pm)
    print(f"X1d m beyond R: spread about m(R) = {spread:.1e}; m(R) = {mR:.6f}, Problem.M = {Pm:.6f}, relative difference {rel:.1e}")
    if spread > 1e-12 or rel > 1e-3:
        fail.append(f'X1d spread {spread:.1e}, relative {rel:.1e}')
    print(('FAIL: ' + '; '.join(fail)) if fail else 'ok')
    sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
