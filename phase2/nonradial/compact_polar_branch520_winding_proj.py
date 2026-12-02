#!/usr/bin/env python
"""#520 (README part 4): compact_polar_branch520_winding.py with the projected ray D (compact_polar_branch520_ray2.RayBoxProblem2).  Same arguments and env."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import polar_solver                                  # noqa: E402
from compact_polar_branch520_ray2 import RayBoxProblem2, THETA0, NSC   # noqa: E402

theta = float(os.environ.get("RAY_THETA", THETA0))
nsc = float(os.environ.get("RAY_NSC", NSC))
mut = os.environ.get("RAY_MUT", "")
assert mut in ("", "short", "wrongpair"), mut
if mut == "short":
    nsc = 0.5
elif mut == "wrongpair":
    nsc = 4.0
polar_solver.PolarProblem = lambda st, l, **kw: RayBoxProblem2(st, l, theta=theta, nsc=nsc, wrongpair=(mut == "wrongpair"), **kw)
for a in sys.argv[1:]:
    if a.startswith("--cachedir="):
        os.makedirs(a.split("=", 1)[1], exist_ok=True)
path = os.path.join(HERE, "winding2.py")
sys.argv = [path] + sys.argv[1:]
runpy.run_path(path, run_name="__main__")
