"""Noise of modes_complex.py's mismatch f(What) near a root, and what it does to root_c's stopping rule.

f is evaluated at N points a distance STEP apart around What0. Over so short a window f is a straight line, so the
scatter about the least-squares line is the noise of f at the double-precision path (default) or the sympy/mpmath path
(--slow). root_c stops when |f|^2 < 1e-24, i.e. |f| < 1e-12: a noise of that size makes the stop a matter of luck.

    python3 mc_noise.py D gamma1 eps2 What0 [N=9] [STEP=1e-10] [--slow]
"""
import sys

import numpy as np

import modes_complex as mc

args = [a for a in sys.argv[1:] if not a.startswith("--")]
D, g1, e2, W0 = int(args[0]), float(args[1]), float(args[2]), float(args[3])
N = int(args[4]) if len(args) > 4 else 9
STEP = float(args[5]) if len(args) > 5 else 1e-10
w = mc.ComplexWormhole(D, g1, e2, fast="--slow" not in sys.argv)
W = W0 * np.exp(w.nu_th) / w.a
margins = tuple(w.margin(W, s, 60.0, 30.0) for s in (-1, 1))
scale = w.a * np.exp(-w.nu_th)
h = W0 + STEP * (np.arange(N) - (N - 1) / 2)
f = np.array([w.det_c(complex(x / scale) ** 2, margins, rtol=1e-11, rmax_factor=60.0, X=30.0) for x in h])
for x, v in zip(h, f):
    print(f"What = {x:.12f}  f = {v.real:+.4e} {v.imag:+.4e}j")
fit = []
for part, name in ((f.real, "Re f"), (f.imag, "Im f")):
    c = np.polyfit(h - W0, part, 1)
    res = part - np.polyval(c, h - W0)
    fit.append((c, res))
    print(f"{name}: slope {c[0]:+.4e}, value at What0 {c[1]:+.4e}, scatter about the line (rms) {np.sqrt(np.mean(res**2)):.2e}")
root = W0 - fit[0][0][1] / fit[0][0][0]
print(f"root of the line in Re f: What = {root:.12f}; stopping rule |f| < 1e-12; "
      f"rms scatter of |f| {np.sqrt(np.mean(fit[0][1]**2 + fit[1][1]**2)):.2e}")
