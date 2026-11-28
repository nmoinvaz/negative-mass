#!/usr/bin/env python3
"""Refine CLD's D = infinity inner background zero at M harmonics to double-precision level, keeping x in full precision.

CLD's hierarchical solver (solver/inner_stokes/hier.py, read only, imported) solves S_M = 0, ..., S_3 = 0 for
(B3, C3, ..., B_M, C_M) at fixed (A, w/w_inf) with the Schur correction of the ulp leakage. Its own report prints x to
9 digits; at M = 5 a relative change of 1e-12 in B3 moves the demixed r_1 by 70, so mu_inf_stokes needs the full x.

    python3 mu_inf_stokes_bg.py M OUT.json
"""
import json
import os
import sys
import time

sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mu_inf_stokes as MS                                # noqa: E402  (puts CLD's inner_stokes on sys.path)
import hier as H                                          # noqa: E402

M, out = int(sys.argv[1]), sys.argv[2]
head = MS.cld_state()
x0 = np.array(MS.BG[M], float)
t0 = time.time()
h = H.Hier(M, 0.2, top=3, verbose=1)
h.predict, h.tol, h.fasttrial, h.floorstop, h.floor_max, h.schur = False, 0.0, False, True, float("inf"), True
h.approach, h.polish = {}, {}
print(f"CLD at {head}; M {M}; start x {x0.tolist()}", flush=True)
r0 = h.res(x0)
print("start residuals", r0.tolist(), flush=True)
x, r = h.solve_from(3, x0)
rr = h.res_raw(x)
print(f"done in {time.time() - t0:.0f} s; |r_corrected| {np.abs(r).max():.3e}; raw {np.abs(rr).max():.3e}", flush=True)
json.dump({"M": M, "cld": head, "x0": x0.tolist(), "x": [float(v) for v in x], "r": [float(v) for v in r],
           "r_raw": [float(v) for v in rr], "seconds": time.time() - t0}, open(out, "w"), indent=1)
print("wrote", out, flush=True)
