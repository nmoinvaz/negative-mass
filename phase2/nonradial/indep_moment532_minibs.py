"""
#532: the mini boson star (omega = 0.853087, Lam = mu = 0, Q = 8 pi) solved to a larger outer radius.

indep_polar501.load_bg('mini') solves to R = 60 with the Yukawa outer condition u(R) = -k - 1/R.  That condition is off by
O(1e-2) in u (the true tail is u = -k + c1/r + ..., c1 = -0.45), and the error decays inward as exp(-2 k (R - r)), so the
stored profile is wrong by 1e-3 to 1e-2 over the last few units below R.  Solving to R = 130 puts that layer beyond every
L in use (the layer is below 1e-18 at r = 90).

Usage: python indep_moment532_minibs.py R out.npz [tol]     (the same own_star as load_bg; R and optionally the BVP tol change)
"""
import sys
import numpy as np
import indep_polar501_bg as bgm

R = float(sys.argv[1])
out = sys.argv[2]
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-10
bg = bgm.own_star(0.853087, 8 * np.pi, 0.0, 0.0, R=R, tol=tol, verbose=True)
bg.save(out)
print(f"R = {R} tol = {tol:g}: M = {bg.par['Mext']!r}, nodes {bg.x.size}, max rms residual {bg.rms:.3e}, saved {out}")
