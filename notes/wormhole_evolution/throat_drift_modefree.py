#!/usr/bin/env python3
"""#431: the D = 5 small-B throat speed with the pair means' share of the unstable mode removed, declared (coordinator).

    python3 throat_drift_modefree.py [--raw=<negative-mass-raw>] [--mutate=no_mode]

Stored runs only. Each pair mean r(t) (#255's throat_drift.pair_series) is fitted on t in [8, 14] by r = a + b tau + c tau^2 + alpha odd
(#393's post hoc form) and alpha odd is removed; the subtracted speed V(B, hk) is #392's sub_speed on the mode-removed r_B and r_0 (B = 0
at the same h). Declared in I431-mac's README before the run:
  PL   a planted pair mean with known alpha and drift through the same fit: alpha and b recovered to 1e-3 relative.
  ORD  the observed order of V over hk = 1, 2, 3 in (1.5, 2.5) at B = 0.01 and 0.014.
  EXP  the exponent between adjacent B with error below 0.05: [0.01, 0.014] from the Richardson values of hk 1, 2 and hk 2, 3;
       [0.014, 0.03] and [0.03, 0.04] at hk 2 with the hk 1 exponent as the error (two h only).
Mutation no_mode (alpha = 0): #392's reading. Exit 1 when a check fails.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import threshold                                          # noqa: E402
import throat_drift as td                                 # noqa: E402
import throat_drift_b0_sub as sb                          # noqa: E402
sys.argv = sys_argv
H5 = tuple(threshold.CRIT["H"][3])
H = H5 + (H5[2] / 2.0,) if len(H5) == 3 else H5


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def pair(path_of):
    pr = td.load_pair(path_of)
    return None if pr is None else td.pair_series(*pr)


def fit_mode(S, mut):
    w = (S["t"] >= 8.0) & (S["t"] <= 14.0)
    X = np.vstack([np.ones(w.sum()), S["tau"][w], S["tau"][w] ** 2, S["odd"][w]]).T
    co = np.linalg.lstsq(X, S["r"][w], rcond=None)[0]
    al = 0.0 if mut == "no_mode" else float(co[3])
    return dict(S, r=S["r"] - al * S["odd"]), al, float(co[1])


def rich(vc, vf):
    return vf + (vf - vc) / 3.0


def order(v):
    q = (v[0] - v[1]) / (v[1] - v[2])
    return math.log2(q) if q > 0 else float("nan")


def main():
    o = opts(sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"throat_drift_modefree.py: raw {raw}, mutation {mut}")
    bad = []

    def series(B, hk):
        if B == 0.0:
            d = os.path.join(raw, "I393-win" if hk == 3 else "I392-win", "runs", f"D5_B0_hk{hk}", "stall")
            return pair(lambda sd: os.path.join(d, td.stall_name(5, 0.0, H[hk], 1e-12, sd)))
        if B == 0.04:
            d = os.path.join(raw, "I255-dh610", "runs", "stall")
            return pair(lambda sd: os.path.join(d, td.stall_name(5, 0.04, H[hk], 1e-10, sd)))
        d = os.path.join(raw, "I393-win" if hk == 3 else "I273-win", "runs", f"D5_B{B:g}_hk{hk}", "stall")
        return pair(lambda sd: os.path.join(d, td.stall_name(5, B, H[hk], 1e-12, sd)))

    # PL
    S1 = series(0.01, 1)
    tau = S1["tau"]
    odd = 1e-9 * np.exp(1.73 * (tau - np.interp(8.0, S1["t"], tau)))
    P = dict(S1, r=1.0 + 2e-5 * tau + 3e-7 * tau ** 2 + 0.5 * odd, odd=odd)
    _, al_p, b_p = fit_mode(P, None)
    ok = abs(al_p / 0.5 - 1) <= 1e-3 and abs(b_p / 2e-5 - 1) <= 1e-3
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted alpha 0.5, drift 2e-5: recovered alpha {al_p:.8f}, b {b_p:.8e}")
    bad += [] if ok else ["PL"]
    HK = {0.01: (1, 2, 3), 0.014: (1, 2, 3), 0.03: (1, 2), 0.04: (1, 2)}
    M0 = {hk: fit_mode(series(0.0, hk), mut) for hk in (1, 2, 3)}
    print("\n  B       hk  h            alpha_B     alpha_0     V (mode removed, B = 0 subtracted)")
    V = {}
    for B, hks in HK.items():
        for hk in hks:
            SB, aB, _ = fit_mode(series(B, hk), mut)
            V[(B, hk)] = sb.sub_speed(SB, M0[hk][0])[0]
            print(f"  {B:<7g} {hk}   {H[hk]:<12.6g} {aB:+.4f}     {M0[hk][1]:+.4f}     {V[(B, hk)]:.6e}")
    for B in (0.01, 0.014):
        v = [V[(B, hk)] for hk in (1, 2, 3)]
        od = order(v)
        ok = math.isfinite(od) and 1.5 < od < 2.5
        print(f"[{'pass' if ok else 'FAIL'}] ORD B = {B:g}: observed order over hk 1, 2, 3: {od:.3f} (V {v[0]:.6e}, {v[1]:.6e}, {v[2]:.6e}); Richardson hk 1,2 {rich(v[0], v[1]):.6e}, hk 2,3 {rich(v[1], v[2]):.6e}")
        bad += [] if ok else [f"ORD B{B:g}"]
    e12 = td.expo(rich(V[(0.014, 1)], V[(0.014, 2)]), rich(V[(0.01, 1)], V[(0.01, 2)]), 0.014, 0.01)
    e23 = td.expo(rich(V[(0.014, 2)], V[(0.014, 3)]), rich(V[(0.01, 2)], V[(0.01, 3)]), 0.014, 0.01)
    rows = [("[0.01, 0.014]", e23, abs(e12 - e23), "Richardson hk 2,3; error against hk 1,2")]
    for Ba, Bb in ((0.014, 0.03), (0.03, 0.04)):
        ea = {hk: td.expo(V[(Bb, hk)], V[(Ba, hk)], Bb, Ba) for hk in (1, 2)}
        rows.append((f"[{Ba:g}, {Bb:g}]", ea[2], abs(ea[1] - ea[2]), "hk 2; error against hk 1"))
    for name, e, err, how in rows:
        ok = math.isfinite(err) and err < 0.05
        print(f"[{'pass' if ok else 'FAIL'}] EXP {name}: exponent {e:.3f}, error {err:.3f} (bar 0.05; {how})")
        bad += [] if ok else [f"EXP {name}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
