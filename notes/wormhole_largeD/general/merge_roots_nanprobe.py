"""Diagnostic (not a check) for merge_limit.md section 9: which grid points of merge_roots.py's pairs scan raise numpy
RuntimeWarnings (the D = 60 pairs log has four 'invalid value encountered in dot' lines from scipy's integrator), and is
the determinant finite there.

    python3 merge_roots_nanprobe.py D e        the 121-point scan of `merge_roots.py pairs` at e = eps2 (D - 3)^2

Prints the grid index, Ŵ, whether the determinant is non-finite, and the first warning text, for every point with a
warning or a non-finite determinant. Exit 0.
"""
import sys
import warnings

import numpy as np

import modes_general as mg

D, e = int(sys.argv[1]), float(sys.argv[2])
n1 = D - 3
w = mg.Wormhole(D, 0.0, e / n1**2)
grid = np.linspace(0.1 * np.sqrt(n1), 1.6 * np.sqrt(n1), 121)
bad = []
for i, h in enumerate(grid):
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        f, _ = w.det(w.W2_of(h))
    nonfinite = not np.isfinite(float(f))
    if ws or nonfinite:
        bad.append((i, round(float(h), 4), nonfinite, str(ws[0].message)[:40] if ws else ""))
print(f"D = {D}, e = {e}: grid points with a warning or a non-finite determinant: {bad}")
