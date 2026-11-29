#!/usr/bin/env python3
"""#393: the D = 5 small-B throat speed with the static throat's drift subtracted, at three h (hk = 1, 2, 3).

    python3 throat_drift_h3_analyze.py [--raw273=I273-win] [--raw392=I392-win] [--raw393=I393-win] [--mutate=NAME]

Stored runs only. The pair means r_B(t) at p*_h -/+ 1e-12 through #255's throat_drift.pair_series: B = 0.01, 0.014 from #273 (hk = 1,
2) and #393 (hk = 3), B = 0 from #392 (hk = 1, 2) and #393 (hk = 3). The subtracted speed V(B, hk) is #392's sub_speed (dr = r_B - r_0
on B's slices, (dr(14) - dr(8)) / (tau(14) - tau(8))), imported unchanged. Declared in I393-win's README before the runs:
  RUNS  every bisection hi - lo <= 1e-12 with no stop; both pairs stored (read from the bisection summaries and the stall files).
  ORD   the observed order of V over the three h, log2((V1 - V2) / (V2 - V3)), at B = 0.01 and 0.014 (reported).
  REXP  the exponent between B = 0.01 and 0.014 of the Richardson values, from the hk = 1, 2 pair and from the hk = 2, 3 pair; its error
        is the difference of the two, bar 0.1.
Richardson here takes the scheme's second order, V_R = V_f + (V_f - V_c) / 3 (the README names no order; dn is second order); the same
with the observed order is printed post hoc. PL: a planted V(h) = V0 + c h^2 through the same Richardson and order code gives V0 and
order 2. Mutation no_sub (r_0 = 1: the subtraction removed) moves REXP; mutation p_one (first order in Richardson) moves REXP.
Exit 1 when RUNS, PL or REXP fails.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import threshold                                          # noqa: E402
import throat_drift as td                                 # noqa: E402
import throat_drift_b0_sub as sb                          # noqa: E402  (#392's sub_speed, unchanged)
sys.argv = sys_argv
H5 = tuple(threshold.CRIT["H"][3])
H = H5 + (H5[2] / 2.0,) if len(H5) == 3 else H5            # hk = 0 .. 3 (throat_drift_h3.py's h)


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def series(root, B, hk):
    d = os.path.join(root, "runs", f"D5_B{B:g}_hk{hk}", "stall")
    pr = td.load_pair(lambda sd: os.path.join(d, td.stall_name(5, B, H[hk], 1e-12, sd)))
    return None if pr is None else td.pair_series(*pr)


def summary(root, B, hk):
    return json.load(open(os.path.join(root, "runs", f"D5_B{B:g}_hk{hk}", "bisect", f"D5_B{B:g}_h{H[hk]:g}", "summary.json")))


def order(v):
    q = (v[0] - v[1]) / (v[1] - v[2])
    return math.log2(q) if q > 0 else float("nan")


def rich(vc, vf, p):
    return vf + (vf - vc) / (2.0 ** p - 1.0)


def main():
    o = opts(sys.argv[1:])
    raw = os.path.expanduser("~/Source/negative-mass-raw")
    R = {k: o.get(f"raw{k}", os.path.join(raw, f"I{k}-win")) for k in ("273", "392", "393")}
    mut = o.get("mutate")
    print(f"throat_drift_h3_analyze.py: h = {', '.join(f'{x:.6g}' for x in H[1:])}, numpy {np.__version__}, mutation {mut}")
    bad = []
    # PL: planted V(h) = V0 + c h^2 at the three h
    V0, c = 3.0e-5, 2.0
    vp = [V0 + c * H[k] ** 2 for k in (1, 2, 3)]
    ok = abs(order(vp) - 2.0) < 1e-9 and abs(rich(vp[1], vp[2], 2.0) - V0) < 1e-15 and abs(rich(vp[0], vp[1], 2.0) - V0) < 1e-15
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted V0 + c h^2: order {order(vp):.6f}, Richardson {rich(vp[1], vp[2], 2.0):.6e} (V0 {V0:g})")
    bad += [] if ok else ["PL"]
    # RUNS
    src = {(B, hk): (R["392"] if B == 0 else R["273"]) if hk < 3 else R["393"] for B in (0.0, 0.01, 0.014) for hk in (1, 2, 3)}
    for B in (0.0, 0.01, 0.014):
        s = summary(src[(B, 3)], B, 3)
        S = series(src[(B, 3)], B, 3)
        hl = s.get("hi_lo", s.get("width", abs(s.get("hi", 0) - s.get("lo", 0))))
        ok = S is not None and hl <= 1e-12 and not s.get("stopped")
        print(f"[{'pass' if ok else 'FAIL'}] RUNS B = {B:g}, hk = 3: hi - lo {hl:.2e}, stopped {s.get('stopped')}, pair stored {S is not None}, p* {s['pstar']:.9e}")
        bad += [] if ok else [f"RUNS B{B:g}"]
    S0 = {hk: series(src[(0.0, hk)], 0.0, hk) for hk in (1, 2, 3)}
    V = {}
    print("\n  B       h            subtracted speed   dr at t = 8      unsubtracted")
    for B in (0.01, 0.014):
        for hk in (1, 2, 3):
            SB = series(src[(B, hk)], B, hk)
            V[(B, hk)] = sb.sub_speed(SB, S0[hk], no_sub=(mut == "no_sub"))
            u = sb.sub_speed(SB, S0[hk], no_sub=True)[0]
            print(f"  {B:<7g} {H[hk]:<12.6g} {V[(B, hk)][0]:<18.6e} {V[(B, hk)][1]:<16.4e} {u:.6e}")
    p_r = 1.0 if mut == "p_one" else 2.0
    ords, RV = {}, {}
    for B in (0.01, 0.014):
        v = [V[(B, hk)][0] for hk in (1, 2, 3)]
        ords[B] = order(v)
        RV[(B, "12")] = rich(v[0], v[1], p_r)
        RV[(B, "23")] = rich(v[1], v[2], p_r)
        print(f"  ORD (reported) B = {B:g}: V at hk 1, 2, 3 = {v[0]:.6e}, {v[1]:.6e}, {v[2]:.6e}; differences {v[0] - v[1]:+.3e}, {v[1] - v[2]:+.3e}; "
              f"observed order {ords[B]:.3f}; Richardson (order {p_r:g}) hk 1,2 {RV[(B, '12')]:.6e}, hk 2,3 {RV[(B, '23')]:.6e}")
    e12 = td.expo(RV[(0.014, "12")], RV[(0.01, "12")], 0.014, 0.01)
    e23 = td.expo(RV[(0.014, "23")], RV[(0.01, "23")], 0.014, 0.01)
    err = abs(e12 - e23)
    ok = math.isfinite(err) and err < 0.1
    print(f"[{'pass' if ok else 'FAIL'}] REXP: the exponent of the Richardson speed between B = 0.01 and 0.014: {e23:.3f} (hk 2, 3), {e12:.3f} (hk 1, 2), "
          f"error {err:.3f} (bar 0.1); against 2 (linear) and 3")
    bad += [] if ok else ["REXP"]
    for hk in (1, 2, 3):
        print(f"  exponent at hk = {hk} (h = {H[hk]:.6g}) alone: {td.expo(V[(0.014, hk)][0], V[(0.01, hk)][0], 0.014, 0.01):.3f}")
    # post hoc: Richardson at each B's observed order
    ph = []
    for B in (0.01, 0.014):
        p = ords[B] if math.isfinite(ords[B]) and 0.5 < ords[B] < 6 else float("nan")
        ph.append(rich(V[(B, 2)][0], V[(B, 3)][0], p) if math.isfinite(p) else float("nan"))
    print(f"  post hoc (gates nothing): Richardson hk 2, 3 at each B's observed order: {ph[0]:.6e}, {ph[1]:.6e}; exponent {td.expo(ph[1], ph[0], 0.014, 0.01):.3f}")
    # post hoc, after REXP failed: the pair mean's share of the unstable mode. Fit r = a + b tau + c tau^2 + alpha odd on t in [8, 14];
    # alpha != 0 is p*_h's roundoff offset from the tuned member in units of delta; remove alpha odd from r_B and r_0 and read V again.
    print("\n  post hoc (gates nothing): the mode in the pair means, r = a + b tau + c tau^2 + alpha odd on t = 8 .. 14")
    al, VM = {}, {}
    for B in (0.0, 0.01, 0.014):
        for hk in (1, 2, 3):
            S = series(src[(B, hk)], B, hk)
            w = (S["t"] >= 8.0) & (S["t"] <= 14.0)
            X = np.vstack([np.ones(w.sum()), S["tau"][w], S["tau"][w] ** 2, S["odd"][w]]).T
            co = np.linalg.lstsq(X, S["r"][w], rcond=None)[0]
            rms3 = float(np.sqrt(np.mean((X[:, :3] @ np.linalg.lstsq(X[:, :3], S["r"][w], rcond=None)[0] - S["r"][w]) ** 2)))
            rms4 = float(np.sqrt(np.mean((X @ co - S["r"][w]) ** 2)))
            al[(B, hk)] = float(co[3])
            print(f"  B {B:<6g} hk {hk}: alpha {co[3]:+.4f}; fit rms without / with the odd term {rms3:.2e} / {rms4:.2e}")
            VM[(B, hk)] = dict(S, r=S["r"] - co[3] * S["odd"])
    vm = {}
    for B in (0.01, 0.014):
        for hk in (1, 2, 3):
            vm[(B, hk)] = sb.sub_speed(VM[(B, hk)], VM[(0.0, hk)])[0]
        v = [vm[(B, hk)] for hk in (1, 2, 3)]
        print(f"  mode removed, B = {B:g}: V at hk 1, 2, 3 = {v[0]:.6e}, {v[1]:.6e}, {v[2]:.6e}; observed order {order(v):.3f}; "
              f"Richardson (order 2) hk 1,2 {rich(v[0], v[1], 2.0):.6e}, hk 2,3 {rich(v[1], v[2], 2.0):.6e}")
    m12 = td.expo(rich(vm[(0.014, 1)], vm[(0.014, 2)], 2.0), rich(vm[(0.01, 1)], vm[(0.01, 2)], 2.0), 0.014, 0.01)
    m23 = td.expo(rich(vm[(0.014, 2)], vm[(0.014, 3)], 2.0), rich(vm[(0.01, 2)], vm[(0.01, 3)], 2.0), 0.014, 0.01)
    print(f"  mode removed: exponent of the Richardson speed between B = 0.01 and 0.014: {m23:.3f} (hk 2, 3), {m12:.3f} (hk 1, 2), difference {abs(m12 - m23):.3f}; "
          f"at each h alone " + ", ".join(f"{td.expo(vm[(0.014, hk)], vm[(0.01, hk)], 0.014, 0.01):.3f}" for hk in (1, 2, 3)))
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
