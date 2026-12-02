"""
#501: checks that a background satisfies the static-star ODEs written in indep_polar501_bg.py (own equations).

Run:  python indep_polar501_bgcheck.py --case mini|t10 [--mutate=bgq|bglam]
The residual is |spl' - rhs(spl)| / max|spl'| per component (psi, u, m, nu) at the midpoints of the stored nodes
(r > 1e-2).  BAR = 1e-5 on the largest component; exit status 1 when it is exceeded.
  bgq    Q -> -Q in the right-hand side      bglam  Lam -> 0 in the right-hand side
"""
import sys, os
import numpy as np
import indep_polar501 as ip
import indep_polar501_bg as bgm

BAR = 1e-5
mut = None
case = 'mini'
for a in sys.argv[1:]:
    if a.startswith('--mutate='):
        mut = a.split('=', 1)[1]
    elif a.startswith('--case='):
        case = a.split('=', 1)[1]
bg = ip.load_bg(case)
res = bgm.ode_residual(bg, mut)
print(f"case={case} mutate={mut} nodes={bg.x.size} par={ {k: bg.par[k] for k in ('w', 'Q', 'LAM', 'MU', 'Mext', 'R')} }")
print("residual (psi, u, m, nu):", " ".join(f"{v:.3e}" for v in res))
ok = bool(res.max() <= BAR)
print("background ODE residual:", "PASS" if ok else "FAIL", f"(bar {BAR:g})")
sys.exit(0 if ok else 1)
