"""
Run kappa_eff_run.py's solve at chosen gamma values (below the 31-row grid).  Same code path, only the gamma list differs.

Run: kappa_eff_lowgamma.py l --gammas=1e-5,3e-5,1e-4 [--outdir=DIR] [--rtol=1e-10] [--w=0.7603]
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kappa_eff_run as K  # noqa: E402

args = sys.argv[1:]
opt = dict(a[2:].split("=", 1) for a in args if a.startswith("--") and "=" in a)
pos = [a for a in args if not a.startswith("--")]
gammas = [float(v) for v in opt["gammas"].split(",")]
K.GAMMAS = np.array(gammas)
fwd = [pos[0], "--idx=" + ",".join(str(i) for i in range(len(gammas)))] + [f"--{k}={v}" for k, v in opt.items() if k != "gammas"]
K.main(fwd)
