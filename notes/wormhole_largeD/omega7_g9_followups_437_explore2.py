"""Issue #437, second exploratory look (after the stage-1 records, before the stage-2 checks of the README): does the floor of RD6 depend on
the grid order N, and is it the quadrature error of the grid's own end integrals?

For N in 32, 40, 48, 56 (w 1/2, 140 dps): (a) RD6 digits and diff/u_V at V = 16, 18, 20 (Omega_7 = 0); (b) at V = 24, where the tail beyond theta_V is
below 1e-120, the grid's end integrals Jmx, Jn2, Jn3 against the declared closed forms (#438) as absolute differences. No bar. Read-only on the modules of #379.
Run from this directory: python omega7_g9_followups_437_explore2.py [--chain-cache=PICKLE]"""
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import omega7_g9_red as red  # noqa: E402

for a in sys.argv[1:]:
    if a.startswith("--chain-cache="):
        red.CACHE = a.split("=", 1)[1]
D.MUTATE = None
red.D = D
mast.D = D
t0 = time.time()
bc = red.BC()
mp.mp.dps = 140
c0, c3 = mast.constants_zero(140)
closed = {"Jmx": -49 * mp.pi**5 / 1440, "Jn2": mp.pi**4 / 240 - c0,
          "Jn3": -c3 - mp.pi**2 * mp.zeta(3) / 16 + 105 * mp.zeta(5) / 128}
print(f"chain and closed forms ready ({time.time() - t0:.0f} s)", flush=True)
for N in (32, 40, 48, 56):
    for V in (16, 18, 20, 24):
        t1 = time.time()
        B = nm.PanelK(N, mp.mpf(1) / 2, V)
        nd = nm.Nodes8(B)
        uV = mp.sqrt(mp.expm1((mp.mpf(B.P) * B.w) ** 2))
        pv = nd.params()
        pv["w7"] = mp.mpf(0)
        nd.pvals = pv
        q1 = nd.integral(nd.valuesX(bc.I))
        q2 = nd.integral(nd.valuesX(bc.If)) + nd.pr_value(bc.Bsum)
        row = f"N {N} V {V}: RD6 digits {float(nm.digits(q1, q2)):.2f}, diff/u_V {mp.nstr((q1 - q2) / uV, 4)}"
        if V == 24:
            row += "; grid end integral minus closed form: " + ", ".join(f"{k} {mp.nstr(getattr(nd, k) - closed[k], 4)}" for k in closed)
        print(f"{row} ({time.time() - t1:.0f} s)", flush=True)
print(f"done ({time.time() - t0:.0f} s)")
