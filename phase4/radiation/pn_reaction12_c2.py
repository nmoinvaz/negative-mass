"""Numeric x -> 0 limit of (-dE/dt / F_1PN - 1)/x^2 for the typed general-frame data (reported, not a check).

  python pn_reaction12_c2.py        compare with the symbolic value of pn_reaction12_circ.py (x^2 coefficient)
"""
import mpmath as mp
import numpy as np

import pn_reaction12 as P
import pn_reaction12_eom as E

mp.mp.dps = 60
N = E.Numeric(None)
SYMBOLIC = {"0.25": "-35.504960", "0.1": "-34.805883"}   # pn_reaction12_circ.py, "balance" column
for nu_ in (mp.mpf(1) / 4, mp.mpf("0.1")):
    xs, ys = [], []
    for gam in ("0.0005", "0.001", "0.002", "0.004"):
        ma, mb, x, v = P.circular_state(N, gam, nu_)
        v1, v2v, a = E.cm_state(N, 1, ma, mb, x, v)
        a1, a2, args = E.general_acc(N, 1, ma, mb, x, v1, v2v)
        dEdt = E.energy_rate(N, 1, ma, mb, x, v1, v2v, a1, a2, args)
        xx = (mp.sqrt(E.dot(v, v)) / x[0]) ** (mp.mpf(2) / 3)
        F1 = mp.mpf(32) / 5 * nu_**2 * xx**5 * (1 - (mp.mpf(1247) / 336 + 35 * nu_ / 12) * xx)
        xs.append(float(xx))
        ys.append(float((-dEdt / F1 - 1) / xx**2))
    c = np.polyfit(xs, ys, 3)[-1]
    print(f"nu {float(nu_):.3f}: (-dE/dt/F_1PN - 1)/x^2 at m/r 5e-4..4e-3 = {[round(q, 4) for q in ys]}; "
          f"cubic extrapolation to x = 0: {c:.4f}; symbolic {SYMBOLIC[str(float(nu_))]}")
