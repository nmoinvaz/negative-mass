#!/usr/bin/env python
"""compact_polar_branch520_winding_proj.py with five-decimal star labels, so that --star=a1.01265 loads the snapshot star_a1.01265.npz.
Without the patch compact_polar.snap_path files 1.01265 under "1.0127", which has no snapshot.  Same arguments and env as the wrapper it runs."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar as CP                           # noqa: E402


def snap_path(snapdir, alpha0):
    lab = f"{alpha0:.4f}" if abs(alpha0 * 1e4 - round(alpha0 * 1e4)) < 1e-6 else f"{alpha0:.5f}"
    return os.path.join(snapdir, f"star_a{lab}.npz")


CP.snap_path = snap_path
if __name__ == "__main__":
    path = os.path.join(HERE, "compact_polar_branch520_winding_proj.py")
    sys.argv = [path] + sys.argv[1:]
    runpy.run_path(path, run_name="__main__")
