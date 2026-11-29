#!/usr/bin/env python3
"""#392: #273's small-B throat speeds with the static throat's own drift (B = 0, same h) subtracted.

    python3 throat_drift_b0_sub.py [--raw273=I273-win] [--raw392=I392-win] [--mutate=NAME]

Stored runs only. The pair means r_B(t) of #273 (B = 0.01, 0.014, 0.03 at h = 0.00354, 0.00177) and r_0(t) of #392 (B = 0, same h), all
p*_h -/+ 1e-12 through #255's throat_drift.pair_series. dr(t) = r_B(t) - r_0(t) on B's slices (r_0 interpolated in t); the subtracted
speed is (dr(14) - dr(8)) / (tau_B(14) - tau_B(8)). Declared in I392-win's README before the runs:
  PL   a planted drift 1e-5 t added to a copy of the B = 0 series is recovered to 1e-9 by the subtraction from the original;
  SUB  the subtracted speed at the two h within 2 % at each B;
  EXP  the exponent of the subtracted speed between B = 0.01 and 0.014 at the finer h, with error (half the difference between the h)
       below 0.1; reported against 2 (linear) and 3.
Mutation no_sub (r_0 = 1: the subtraction removed): SUB fails at B = 0.01 (#273's unsubtracted speeds differ by 9 % between the h).
Exit 1 when a check fails.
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
sys.argv = sys_argv
H = threshold.CRIT["H"][3]


def series(stall_dir, B, hk):
    pr = td.load_pair(lambda sd: os.path.join(stall_dir, td.stall_name(5, B, H[hk], 1e-12, sd)))
    return None if pr is None else td.pair_series(*pr)


def sub_speed(SB, S0, t0=8.0, t1=14.0, no_sub=False):
    r0 = (lambda x: 1.0) if no_sub else (lambda x: float(np.interp(x, S0["t"], S0["r"])))
    dr = lambda x: float(np.interp(x, SB["t"], SB["r"])) - r0(x)          # noqa: E731
    ta = lambda x: float(np.interp(x, SB["t"], SB["tau"]))                # noqa: E731
    return (dr(t1) - dr(t0)) / (ta(t1) - ta(t0)), dr(t0)


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = os.path.expanduser("~/Source/negative-mass-raw")
    r273, r392, mut = o.get("raw273", os.path.join(raw, "I273-win")), o.get("raw392", os.path.join(raw, "I392-win")), o.get("mutate")
    print(f"throat_drift_b0_sub.py: I273 {os.path.basename(r273)}, I392 {os.path.basename(r392)}, numpy {np.__version__}, mutation {mut}")
    bad = []
    S0 = {hk: series(os.path.join(r392, "runs", f"D5_B0_hk{hk}", "stall"), 0.0, hk) for hk in (1, 2)}
    P = dict(S0[1]); P["r"] = S0[1]["r"] + 1e-5 * S0[1]["t"]
    v_pl, _ = sub_speed(P, S0[1])
    ta = lambda x: float(np.interp(x, P["t"], P["tau"]))                  # noqa: E731
    want = 1e-5 * 6.0 / (ta(14.0) - ta(8.0))
    ok = abs(v_pl - want) <= 1e-9
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted drift 1e-5 t recovered by the subtraction: {v_pl:.6e} against {want:.6e}")
    bad += [] if ok else ["PL"]
    for hk in (1, 2):
        v0, d0 = sub_speed(S0[hk], S0[hk], no_sub=True)
        print(f"  B = 0, h = {H[hk]:.6g}: its own mean speed over t = 8 to 14 {v0:.4e}, r - 1 at t = 8 {d0:.4e}")
    print("\n  B      h          unsubtracted speed   subtracted speed   dr at t = 8")
    V = {}
    for B in (0.01, 0.014, 0.03):
        for hk in (1, 2):
            SB = series(os.path.join(r273, "runs", f"D5_B{B:g}_hk{hk}", "stall"), B, hk)
            u, _ = sub_speed(SB, S0[hk], no_sub=True)
            V[(B, hk)] = sub_speed(SB, S0[hk], no_sub=(mut == "no_sub"))
            print(f"  {B:<6g} {H[hk]:<10.6g} {u:<20.4e} {V[(B, hk)][0]:<18.4e} {V[(B, hk)][1]:.4e}")
    for B in (0.01, 0.014, 0.03):
        rel = V[(B, 1)][0] / V[(B, 2)][0] - 1
        ok = abs(rel) <= 0.02
        print(f"[{'pass' if ok else 'FAIL'}] SUB B = {B:g}: the subtracted speed at h = {H[1]:.6g} against {H[2]:.6g}: {rel:+.2%} (bar 2 %)")
        bad += [] if ok else [f"SUB B{B:g}"]
    e = {hk: td.expo(V[(0.014, hk)][0], V[(0.01, hk)][0], 0.014, 0.01) for hk in (1, 2)}
    err = abs(e[1] - e[2]) / 2
    ok = math.isfinite(e[2]) and err < 0.1
    print(f"[{'pass' if ok else 'FAIL'}] EXP: the exponent of the subtracted speed between B = 0.01 and 0.014: {e[2]:.3f} at h = {H[2]:.6g} ({e[1]:.3f} at {H[1]:.6g}), "
          f"error {err:.3f} (bar 0.1); against 2 (linear) and 3")
    bad += [] if ok else ["EXP"]
    for hk in (1, 2):
        print(f"  h = {H[hk]:.6g}: exponents of the subtracted speed [0.01, 0.014] {td.expo(V[(0.014, hk)][0], V[(0.01, hk)][0], 0.014, 0.01):.3f}, "
              f"[0.014, 0.03] {td.expo(V[(0.03, hk)][0], V[(0.014, hk)][0], 0.03, 0.014):.3f}, [0.01, 0.03] {td.expo(V[(0.03, hk)][0], V[(0.01, hk)][0], 0.03, 0.01):.3f}")
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
