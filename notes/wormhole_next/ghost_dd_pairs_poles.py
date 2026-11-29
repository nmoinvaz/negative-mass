#!/usr/bin/env python3
"""Issue #486: omega, Delta and the candidate horizon poles with Re in (-2.6, 0.4) and |Im| < 1.5 omega + 0.1 of a state, read off the setup
(no determinant). Run with CLD's interpreter from CLD's hp/: ghost_dd_pairs_poles.py STATE [--M=N]"""
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ghost_dd as G
G.boot()
args, opts, _ = G.parse(sys.argv[1:])
from modecount_common import setup, horizon_poles
st = setup(args[0], M=int(opts["M"]) if "M" in opts else None, threads=1, log=print)
ps = sorted({(round(p.real, 6), round(p.imag, 6)) for _, p in horizon_poles(st) if -2.6 < p.real < 0.4 and abs(p.imag) < 1.5 * st.omega + 0.1})
print(f"D {st.D} M {st.M} Delta {st.Delta:.12f} omega {st.omega:.12f}; box Im from {st.omega / 2:.9f} to {1.5 * st.omega:.9f}")
print("poles (Re, Im):", ps)
print("on the line Im = omega:", [p for p in ps if abs(p[1] - st.omega) < 1e-5])
