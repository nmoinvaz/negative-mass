"""Scan arg D(s) of #6's polar determinant for the Mini BS I star (eps = +1, w = 0.853087, Lambda = mu = 0) along Re s = RE, Im s from LO
to HI at N points; a near-pi phase step between neighbours marks a zero close to the line. Used for #528's planted l = 3 reference.

    python scan_mini_axis.py L LO HI N RE
"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import background as B
from polar_solver import PolarProblem
import mini_bs as mb
st = mb.star_from_shoot(0.08)
for _ in range(3): st = B.solve_star(0.853087, +1, guess=st, R=st.R)
l = int(sys.argv[1]); lo, hi, n = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); re = float(sys.argv[5])
P = PolarProblem(st, l, rtol=1e-8, LAM=0., MU=0.)
t = time.time(); prev = None
for y in np.linspace(lo, hi, n):
    d = P.D(complex(re, y))
    ph = np.angle(d)
    jump = '' if prev is None else f"{(ph - prev + np.pi) % (2*np.pi) - np.pi:+.3f}"
    print(f"{y:.5f} |D| {abs(d):.3e} arg {ph:+.3f} dphase {jump}  ({time.time()-t:.0f}s)", flush=True)
    prev = ph
