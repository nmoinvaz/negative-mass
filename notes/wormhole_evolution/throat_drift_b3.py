#!/usr/bin/env python3
"""Why the D = 5 throat speed scales as |B|^3 (#273): rdot_inf at B = 0.01, 0.014, 0.03 (and 0.04) with #255's fit, window to t = 16.

    python3 throat_drift_b3.py [--raw273=I273-win] [--raw255=I255-dh610] [--mutate=NAME]

Stored runs only. The pairs p*_h -/+ 1e-12 of I273-win (throat_drift.py bisect_stall, D = 5; B = 0.01, 0.014, 0.03 at hk = 1, 2,
B = 0.04 at hk = 0) and #255's pairs p*_h -/+ 1e-10 at B = 0.04 (hk = 0, 1, 2; I255-dh610/runs/stall). rdot_inf is #255's
throat_drift.fit_rdot (rdot(tau) = a + c exp(-kappa (tau - tau_0)), |odd| <= 3e-4) with the window's upper end at t = 16 in place of
#255's 12; everything else of #255's code is imported unchanged. Declared in I273-win's README before the runs:
  PL    a planted rdot = inf + c exp(-kappa tau) through the same fit at the window (6.5, 16) is recovered (|inf error| <= 1e-6,
        relative kappa error <= 5e-3).
  BAND  the exponent of rdot_inf between B = 0.01 and 0.04, at h = 0.00354 and at h = 0.00177 separately: "|B|^3" in [2.7, 3.5],
        "second order" in [1.7, 2.3], "neither" otherwise. Reported with its fit error (se of rdot_inf, propagated).
  B04   rdot_inf at B = 0.04 at three h (#255's two finest and the third), its observed order; and at h = 0.00707, delta = 1e-12
        against #255's 1e-10.
Mutation inf_scale: rdot_inf(0.03) x 2 (declared on 0.01; moved to 0.03 because 0.01's fit is degenerate), which moves the [0.03, 0.04]
exponent by -log 2 / log(4/3) = -2.41.
Exit 1 when PL fails. The BAND verdict and B04 are reported, not gated.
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

WIN = (6.5, 16.0)
H = threshold.CRIT["H"][3]                                # D = 5: (0.00707, 0.00354, 0.00177)


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def series(raw_stall, B, hk, delta):
    pr = td.load_pair(lambda sd: os.path.join(raw_stall, td.stall_name(5, B, H[hk], delta, sd)))
    if pr is None:
        return None
    La, Lb = pr
    return td.pair_series(La, Lb)


def fit(S):
    f = td.fit_rdot(S["t"], S["tau"], S["r"], S["odd"], win=WIN)
    f["degenerate"] = not (np.isfinite(f["inf"]) and f["kappa"] > 0.05 and f["se_inf"] < abs(f["inf"]))     # the form does not fit
    return f


def mean_speed(S, t0=8.0, t1=14.0):
    """Post hoc, model-free: (r(t1) - r(t0)) / (tau(t1) - tau(t0)) on the pair's mean, and r - 1 at t0."""
    r = lambda x: float(np.interp(x, S["t"], S["r"]))          # noqa: E731
    ta = lambda x: float(np.interp(x, S["t"], S["tau"]))       # noqa: E731
    return (r(t1) - r(t0)) / (ta(t1) - ta(t0)), r(t0) - 1.0


def planted():
    inf, c, kap = 2.0e-4, -1.0e-4, 0.5
    t = np.linspace(4.0, 18.0, 4001)
    tau = 0.93 * t
    rng = np.random.default_rng(3)
    r = 1.0 + inf * tau + (c / kap) * (1.0 - np.exp(-kap * (tau - tau[0]))) + 1e-12 * rng.standard_normal(t.size)
    f = td.fit_rdot(t, tau, r, np.zeros_like(t), win=WIN)
    ok = abs(f["inf"] - inf) <= 1e-6 and abs(f["kappa"] / kap - 1) <= 5e-3
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted rdot_inf {inf:g}, kappa {kap:g} at window {WIN}: recovered {f['inf']:.6e}, kappa {f['kappa']:.5f} (n {f['n']})")
    return ok


def main():
    o = opts(sys.argv[1:])
    raw = os.path.expanduser("~/Source/negative-mass-raw")
    r273, r255 = o.get("raw273", os.path.join(raw, "I273-win")), o.get("raw255", os.path.join(raw, "I255-dh610"))
    mut = o.get("mutate")
    print(f"throat_drift_b3.py: I273 {os.path.basename(r273)}, I255 {os.path.basename(r255)}, window {WIN}, numpy {np.__version__}, mutation {mut}")
    okp = planted()
    F, V = {}, {}
    for B in (0.01, 0.014, 0.03):
        for hk in (1, 2):
            S = series(os.path.join(r273, "runs", f"D5_B{B:g}_hk{hk}", "stall"), B, hk, 1e-12)
            F[(B, hk, 1e-12)] = fit(S) if S is not None else None
            V[(B, hk)] = mean_speed(S) if S is not None else None
    S = series(os.path.join(r273, "runs", "D5_B0.04_hk0", "stall"), 0.04, 0, 1e-12)
    F[(0.04, 0, 1e-12)] = fit(S) if S is not None else None
    for hk in (0, 1, 2):
        S = series(os.path.join(r255, "runs", "stall"), 0.04, hk, 1e-10)
        F[(0.04, hk, 1e-10)] = fit(S) if S is not None else None
        V[(0.04, hk)] = mean_speed(S) if S is not None else None
    if mut == "inf_scale":
        for hk in (1, 2):
            F[(0.03, hk, 1e-12)] = dict(F[(0.03, hk, 1e-12)], inf=2.0 * F[(0.03, hk, 1e-12)]["inf"])
    print("\n  B      h          delta   rdot_inf       se          kappa    n     window t")
    for k in sorted(F, key=lambda x: (x[0], x[1], x[2])):
        f = F[k]
        if f is None:
            print(f"  {k[0]:<6g} {H[k[1]]:<10.6g} {k[2]:<7g} (missing)")
            continue
        print(f"  {k[0]:<6g} {H[k[1]]:<10.6g} {k[2]:<7g} {f['inf']:<+14.6e} {f['se_inf']:<11.2e} {f['kappa']:<8.4f} {f['n']:<5d} {f['t0']:.2f} to {f['t1']:.2f}"
              + ("   the fit is degenerate (kappa <= 0.05 or se >= |rdot_inf|)" if f["degenerate"] else ""))
    print("\n  exponents of rdot_inf (fit error propagated from se); B = 0.04 is #255's pair at delta = 1e-10 at the same h")
    for hk in (1, 2):
        row = []
        for (Ba, Bb) in ((0.01, 0.014), (0.014, 0.03), (0.03, 0.04), (0.01, 0.04)):
            fa = F[(Ba, hk, 1e-12)]
            fb = F[(Bb, hk, 1e-12)] if Bb != 0.04 else F[(0.04, hk, 1e-10)]
            if fa is None or fb is None or fa["degenerate"] or fb["degenerate"]:
                row.append((Ba, Bb, float("nan"), float("nan")))
                continue
            a = td.expo(fb["inf"], fa["inf"], Bb, Ba)
            se = math.sqrt((fa["se_inf"] / fa["inf"]) ** 2 + (fb["se_inf"] / fb["inf"]) ** 2) / math.log(Bb / Ba)
            row.append((Ba, Bb, a, se))
        a, se = row[-1][2], row[-1][3]
        verdict = "|B|^3" if 2.7 <= a <= 3.5 else ("second order" if 1.7 <= a <= 2.3 else ("not evaluable: a fit is degenerate" if not math.isfinite(a) else "neither"))
        print(f"  h = {H[hk]:.6g}: " + ", ".join(f"[{x:g}, {y:g}] {e:.3f} +- {s_:.3f}" for x, y, e, s_ in row) + f"\n    BAND (reported): the exponent between B = 0.01 and 0.04 is {a:.3f} +- {se:.3f}: {verdict}")
    print("\n  post hoc, model-free (not declared): the mean speed (r(14) - r(8)) / (tau(14) - tau(8)) and r - 1 at t = 8, per B and h, and its exponents")
    for hk in (1, 2):
        vs = [(B, V[(B, hk)]) for B in (0.01, 0.014, 0.03, 0.04) if V.get((B, hk))]
        print(f"  h = {H[hk]:.6g}: " + ", ".join(f"B {B:g} speed {v[0]:.4e} (r-1 at 8: {v[1]:.4e})" for B, v in vs))
        print("    exponents: " + ", ".join(f"[{vs[i][0]:g}, {vs[i + 1][0]:g}] {td.expo(vs[i + 1][1][0], vs[i][1][0], vs[i + 1][0], vs[i][0]):.3f}" for i in range(len(vs) - 1))
              + f", [0.01, 0.04] {td.expo(vs[-1][1][0], vs[0][1][0], vs[-1][0], vs[0][0]):.3f}")
    for B in (0.01, 0.014, 0.03, 0.04):
        if V.get((B, 1)) and V.get((B, 2)):
            print(f"  B {B:g}: the speed at h = {H[1]:.6g} against {H[2]:.6g}: {V[(B, 1)][0] / V[(B, 2)][0] - 1:+.2%}; r - 1 at t = 8: {V[(B, 1)][1] / V[(B, 2)][1] - 1:+.2%}")
    v = [F[(0.04, hk, 1e-10)]["inf"] for hk in (0, 1, 2)]
    od = math.log2((v[0] - v[1]) / (v[1] - v[2])) if (v[0] - v[1]) / (v[1] - v[2]) > 0 else float("nan")
    rich = v[2] + (v[2] - v[1]) / (2 ** od - 1) if math.isfinite(od) and od > 0.5 else float("nan")
    d12 = F[(0.04, 0, 1e-12)]["inf"] - F[(0.04, 0, 1e-10)]["inf"]
    print(f"\n  B04 (reported): rdot_inf(0.04) at h = {H[0]:.6g}, {H[1]:.6g}, {H[2]:.6g} (delta 1e-10): {v[0]:+.6e}, {v[1]:+.6e}, {v[2]:+.6e}; observed order {od:.3f}; "
          f"Richardson {rich:+.6e}\n    at h = {H[0]:.6g}, delta 1e-12 against 1e-10: {F[(0.04, 0, 1e-12)]['inf']:+.6e} against {v[0]:+.6e}, difference {d12:+.2e}")
    print(f"\n1 gated check (PL), {'0' if okp else '1'} failed; mutation {mut}")
    sys.exit(0 if okp else 1)


if __name__ == "__main__":
    main()
