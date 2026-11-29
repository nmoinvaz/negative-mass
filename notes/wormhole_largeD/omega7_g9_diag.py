"""Post hoc diagnostic of RD6's 28.5 digits on the nominal grid (issue #379). Not a declared check. Compares the constants Jn2, Jn3, Jmx
that RD6 takes from the grid's own quadrature of the derivatives with their closed forms, and repeats RD6 with the closed forms.
Run from notes/wormhole_largeD: python omega7_g9_diag.py [N,w0/w1,V,dps ...]  (RD6 on each grid given, default the nominal one)"""
import sys
import time

import mpmath as mp

import omega7_g9 as D
import omega7_g9_mast as mast
import omega7_g9_num as nm
import omega7_g9_red as red

red.D = sys.modules["omega7_g9"]
mast.D = sys.modules["omega7_g9"]


def exact_constants(dps):
    c0, c3 = mast.constants_zero(dps)
    with mp.workdps(dps + 10):
        return {"Jn2": mp.pi**4 / 240 - c0,
                "Jn3": -c3 - mp.pi**2 * mp.zeta(3) / 16 + 105 * mp.zeta(5) / 128,
                "Jmx": -49 * mp.pi**5 / 1440}


def parse(a):
    n, w, v, p = a.split(",")
    return int(n), tuple(int(x) for x in w.split("/")), int(v), int(p)


def main():
    todo = [parse(a) for a in sys.argv[1:]] or [nm.EGRID]
    grids = {"CGRID": D.CGRID, "EGRID": nm.EGRID, "MGRID": nm.MGRID if hasattr(nm, "MGRID") else mast.MGRID}
    for lab, (N, w, V, dps) in grids.items():
        ex = exact_constants(dps)
        with mp.workdps(dps):
            nd = nm.Nodes8(nm.PanelK(N, mp.mpf(w[0]) / w[1], V))
            got = {"Jn2": nd.Jn2, "Jn3": nd.Jn3, "Jmx": nd.Jmx}
            print(f"{lab} (N {N}, w {w[0]}/{w[1]}, V {V}, {dps} digits): " + ", ".join(f"{k} {float(mast.dg(got[k], ex[k])):.1f} digits" for k in got), flush=True)
    t0 = time.time()
    bc = red.BC()
    for N, w, V, dps in todo:
        rd6(bc, N, w, V, dps)
    print(f"({time.time() - t0:.0f} s)")


def rd6(bc, N, w, V, dps):
    ex = exact_constants(dps)
    t1 = time.time()
    with mp.workdps(dps):
        nd = nm.Nodes8(nm.PanelK(N, mp.mpf(w[0]) / w[1], V))
        for lab, o7 in (("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            res = {}
            for tag in ("grid constants", "closed-form constants"):
                pv = nd.params()
                pv = dict(pv)
                pv["w7"] = o7
                if tag != "grid constants":
                    for k in ex:
                        pv[k] = ex[k]
                nd.pvals = pv
                v1 = nd.integral(nd.valuesX(bc.I))
                v2 = nd.integral(nd.valuesX(bc.If)) + nd.pr_value(bc.Bsum)
                res[tag] = float(nm.digits(v1, v2))
            print(f"RD6 on (N {N}, w {w[0]}/{w[1]}, V {V}, {dps} digits) at Omega_7 = {lab}: " + "; ".join(f"{k}: {v:.1f} digits" for k, v in res.items())
                  + f" ({time.time() - t1:.0f} s)", flush=True)


main()
