"""Issue #437, exploratory look (before the README's checks): the Laurent integrand of #379 at the last nodes of the RD6 grid.

For V = 14, 16, 18, 20 (N 40, w 1/2, 140 dps, Omega_7 = 0): the quadrature of I against sum B + quadrature of I_final, the node values of I
and I/u, I/u^2 at four nodes near the cutoff, and I split by its net power of u at the last node. Read-only on the modules of #379.
Run from this directory: python omega7_g9_followups_437_explore.py [--chain-cache=PICKLE]"""
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_fp as fpm  # noqa: E402
import omega7_g9_ibp as ibp  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import omega7_g9_red as red  # noqa: E402

for a in sys.argv[1:]:
    if a.startswith("--chain-cache="):
        red.CACHE = a.split("=", 1)[1]
red.D = D
mast.D = D
t0 = time.time()
bc = red.BC()
iu, iui = fpm.GN.index("u"), fpm.GN.index("ui")
us = [ge[iu] - ge[iui] for ge in bc.I.d]
print(f"I: {len(bc.I.d)} monomials, net power of u from {min(us)} to {max(us)}; I_final: {len(bc.If.d)} monomials ({time.time() - t0:.0f} s)", flush=True)
for V in (14, 16, 18, 20):
    with mp.workdps(140):
        B = nm.PanelK(40, mp.mpf(1) / 2, V)
        nd = nm.Nodes8(B)
        pv = nd.params()
        pv["w7"] = mp.mpf(0)
        nd.pvals = pv
        vI, vF = nd.valuesX(bc.I), nd.valuesX(bc.If)
        u = nd.flat(nd.u)
        sI = nd.integral(vI)
        sF = nd.integral(vF) + nd.pr_value(bc.Bsum)
        print(f"V {V}: quad I {mp.nstr(sI, 30)}  sum B + quad I_final {mp.nstr(sF, 30)}  digits {mp.nstr(nm.digits(sI, sF), 5)}  diff {mp.nstr(sI - sF, 5)}  "
              f"u_max {mp.nstr(u[-1], 5)}  diff/u {mp.nstr((sI - sF) / u[-1], 5)}", flush=True)
        for k in (-1, -20, -40, -41):
            print(f"   node {k}: u {mp.nstr(u[k], 5)}  I {mp.nstr(vI[k], 8)}  I/u {mp.nstr(vI[k] / u[k], 5)}  I/u^2 {mp.nstr(vI[k] / u[k] ** 2, 5)}  I_final {mp.nstr(vF[k], 8)}", flush=True)
        if V == 18:
            for e in (2, 1, 0, -1, -2):
                sub = ibp.X({ge: c for ge, c in bc.I.d.items() if ge[iu] - ge[iui] == e})
                v = nd.valuesX(sub)
                terms = sorted((abs(nd.valuesX(ibp.X({ge: c}))[-1]) for ge, c in sub.d.items()), reverse=True)
                print(f"   V 18, monomials of net power u^{e} ({len(sub.d)}): their sum at the last node {mp.nstr(v[-1], 8)} (u^{e} included); "
                      f"largest |term| {mp.nstr(terms[0], 5)}, smallest nonzero {mp.nstr(terms[-1], 5)}", flush=True)
print(f"done ({time.time() - t0:.0f} s)")
