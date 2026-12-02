#!/usr/bin/env python
"""#520: winding2.py unchanged, with the ray D (compact_polar_branch520_ray.RayBoxProblem) in place of polar_solver.PolarProblem.
    python compact_polar_branch520_winding.py 2 x0 x1 y1 --y0=Y0 --star=SPEC [--plant=RE,IM] [--cachedir=DIR] [--mutate=...]
Env: RAY_THETA (default 0.6), RAY_NSC (default 40), RAY_MUT = short (nsc 0.5) | wrongpair (nsc 4 and the two growing scalar eigenvalues): the mutations of the box check B2."""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import polar_solver                                  # noqa: E402
from compact_polar_branch520_ray import RayBoxProblem, THETA0, NSC   # noqa: E402

theta = float(os.environ.get("RAY_THETA", THETA0))
nsc = float(os.environ.get("RAY_NSC", NSC))
mut = os.environ.get("RAY_MUT", "")
assert mut in ("", "short", "wrongpair"), mut
if mut == "short":
    nsc = 0.5
elif mut == "wrongpair":
    nsc = 4.0
polar_solver.PolarProblem = lambda st, l, **kw: RayBoxProblem(st, l, theta=theta, nsc=nsc, wrongpair=(mut == "wrongpair"), **kw)
for a in sys.argv[1:]:
    if a.startswith("--cachedir="):
        os.makedirs(a.split("=", 1)[1], exist_ok=True)
path = os.path.join(HERE, "winding2.py")
sys.argv = [path] + sys.argv[1:]
runpy.run_path(path, run_name="__main__")
