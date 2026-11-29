#!/usr/bin/env python3
"""Tables of #284 from the stored runs: the tuned member's r_th(t), dr_th/dtau, gamma_1 beyond #267's floor, at both h and both arms, the tuning's floor and the
extrapolation's residual. Reads the same files as `settled_mass_restart.py analyze` (imports it unchanged) and gates nothing.

    python3 settled_mass_restart_tables.py --raw=<negative-mass-raw>/I284-mac [--hs=0.01,0.005]
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_restart as rs      # noqa: E402

td = rs.td
SQ2 = rs.SQ2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--hs", default="0.01,0.005")
    a = ap.parse_args()
    hs = tuple(float(x) for x in a.hs.split(","))
    OM = rs.CRIT["odd_max"]
    sp0 = rs.CRIT["ext"]["speed"]
    D = {h: rs.load_run(a.raw, h) for h in hs}
    print("== the tuning: A* in units of the base parameter, the bracket, the lifetimes at the rounding floor, the end of the readable stall (|odd| <= 3e-4)")
    print("h      arm      A*            hi - lo    runs  collapse T (last 10)   expansion T (last 10)   t_end   |odd| at 30    36    40")
    for h in hs:
        for arm in rs.ARMS:
            tj = D[h][("tune", arm, "c0")]
            pts = D[h][("pts", arm)][-10:]
            Tc = [p["T"] for p in pts if p["fate"] == -1 and p["T"]]
            Te = [p["T"] for p in pts if p["fate"] == 1 and p["T"]]
            z = D[h][("loc", arm)]
            tend = rs.valid_end(z["t"], z["odd"], z["r"], OM, 20.0)
            od = [abs(float(np.interp(x, z["t"], z["odd"]))) for x in (30.0, 36.0, 40.0)]
            print(f"{h:<6g} {arm:<8s} {tj['A_star']:+.4e}  {tj['width']:.1e}  {tj['runs']:3d}   {min(Tc):.1f} .. {max(Tc):.1f}          {min(Te):.1f} .. {max(Te):.1f}            {tend:.2f}   " + "  ".join(f"{v:.1e}" for v in od))
    print("\n== r_th(t), dr_th/dtau (#255's local slope), gamma_1 of the pair's mean; '-' where |odd| > 3e-4 (r_th, gamma_1) or > 1e-5 (the speed); the extrapolation r_th(20) + 1.26e-3 (tau - tau_20) and the residual")
    ts = (18.5, 20.0, 22.0, 24.0, 26.0, 28.0, 30.0, 32.0, 34.0, 36.0, 38.0, 40.0)
    for h in hs:
        ref = D[h]["ref"]
        for arm in rs.ARMS:
            z = D[h][("loc", arm)]
            t, tau, r, odd = z["t"], z["tau"], z["r"], z["odd"]
            r20, tau20 = float(np.interp(20.0, t, r)), float(np.interp(20.0, t, tau))
            rd = td.rdot_local(tau, r)
            ok = np.isfinite(rd)
            rows = D[h][("mem", arm)]["rows"]
            print(f"\nh = {h:g}, {arm} arm (corner t_c = {(D[h]['meta']['i1'] + D[h]['meta']['j1']) * h / SQ2:.3f})")
            print("t      r_th        #267 e12     dr_th/dtau   gamma_1      extrapolation   r_th - extrap.   |odd|")
            for x in ts:
                k = int(np.argmin(np.abs(t - x)))
                good = abs(odd[k]) <= OM
                rv = f"{r[k]:.7f}" if good else "-"
                sv = f"{np.interp(x, t[ok], rd[ok]):+.4e}" if (abs(odd[k]) <= 1e-5 and ok.sum() > 2) else "-"        # the speed is read where |odd| <= 1e-5 (the mean's contamination is of the size of |odd|, its slope 1.15 |odd|)
                g1 = [rw["g1_m"] for rw in rows if abs(rw["t"] - x) < 0.02 and np.isfinite(rw["g1_m"])]
                gv = f"{g1[0]:.6f}" if (g1 and good) else "-"
                kr = int(np.argmin(np.abs(ref["t"] - x)))
                rr = f"{ref['r'][kr]:.7f}" if (abs(ref["t"][kr] - x) < 0.01 and abs(ref["odd"][kr]) <= OM) else "-"
                ex = r20 + sp0 * (tau[k] - tau20) if x >= 20.0 else float("nan")
                print(f"{x:5.1f}  {rv:<10s}  {rr:<10s}  {sv:<11s}  {gv:<10s}  {ex:.7f}      {r[k] - ex:+.3e}      {abs(odd[k]):.1e}" if x >= 20.0 and good else f"{x:5.1f}  {rv:<10s}  {rr:<10s}  {sv:<11s}  {gv:<10s}")
    if len(hs) == 2:
        print("\n== h = %g against %g: r_th and its speed (grid arm; the resolve arm in brackets)" % hs)
        print("t      d r_th (grid)   d r_th (resolve)   d dr_th/dtau (grid)")
        for x in (20.0, 24.0, 28.0, 30.0, 32.0, 34.0, 36.0):
            v = {}
            for arm in rs.ARMS:
                z = [D[h][("loc", arm)] for h in hs]
                v[arm] = [float(np.interp(x, zz["t"], zz["r"])) for zz in z]
            zz = [D[h][("loc", "grid")] for h in hs]
            sp = []
            for z in zz:
                rd = td.rdot_local(z["tau"], z["r"])
                ok = np.isfinite(rd)
                sp.append(float(np.interp(x, z["t"][ok], rd[ok])))
            print(f"{x:5.1f}  {v['grid'][0] - v['grid'][1]:+.2e}       {v['resolve'][0] - v['resolve'][1]:+.2e}          {sp[0] - sp[1]:+.2e}")
        print("\n== the data construction's systematic: resolve minus grid, r_th(t), at each h")
        for h in hs:
            zr, zg = D[h][("loc", "resolve")], D[h][("loc", "grid")]
            print(f"h = {h:g}: " + ", ".join(f"t = {x:g}: {np.interp(x, zr['t'], zr['r']) - np.interp(x, zg['t'], zg['r']):+.2e}" for x in (19.0, 20.0, 25.0, 30.0, 35.0)))


if __name__ == "__main__":
    main()
