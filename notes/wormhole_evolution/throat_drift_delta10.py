#!/usr/bin/env python3
"""#432: the D = 5 small-B pairs at delta = 1e-10 (hk = 2), to test #393's roundoff-offset reading of the pair means (coordinator).

    python3 throat_drift_delta10.py [--raw=<negative-mass-raw>] [--mutate=same_delta]

Stored runs only: I432-win (delta = 1e-10, B = 0, 0.01, 0.014 at hk = 2) against I273-win and I392-win (delta = 1e-12, same h).
Declared in I432-win's README before the runs:
  RUNS  hi - lo <= 1e-12, no stop, both pairs stored; p*_h equal to #273's (B = 0.01, 0.014) and #392's (B = 0) stored hk = 2 value.
  ALPHA |alpha| < 0.01 at B = 0.01 with #393's fit r = a + b tau + c tau^2 + alpha odd on t = 8 .. 14 (and reported at B = 0, 0.014).
  VM    the mode-removed subtracted speed at B = 0.01 within 1e-8 of #393's (4.29226e-5).
Post hoc (gates nothing): the same fit with an odd^2 term, because at delta = 1e-10 |odd| reaches 1.3e-2 inside the window.
Mutation same_delta (the delta = 1e-12 pairs read in place of the 1e-10 ones): ALPHA fails. Exit 1 when a check fails.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import throat_drift as td                                 # noqa: E402
import throat_drift_b0_sub as sb                          # noqa: E402
import throat_drift_modefree as mf                        # noqa: E402
sys.argv = sys_argv
H = mf.H
V393 = 4.29226e-5


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def fit(S, odd2=False):
    w = (S["t"] >= 8.0) & (S["t"] <= 14.0)
    cols = [np.ones(w.sum()), S["tau"][w], S["tau"][w] ** 2, S["odd"][w]] + ([S["odd"][w] ** 2] if odd2 else [])
    co = np.linalg.lstsq(np.vstack(cols).T, S["r"][w], rcond=None)[0]
    r = S["r"] - co[3] * S["odd"] - (co[4] * S["odd"] ** 2 if odd2 else 0.0)
    return dict(S, r=r), float(co[3]), (float(co[4]) if odd2 else None)


def main():
    o = opts(sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"throat_drift_delta10.py: raw {raw}, mutation {mut}")
    bad = []

    def ser(root, B, d):
        dd = os.path.join(raw, root, "runs", f"D5_B{B:g}_hk2", "stall")
        return mf.pair(lambda sd: os.path.join(dd, td.stall_name(5, B, H[2], d, sd)))

    ref = {0.0: "I392-win", 0.01: "I273-win", 0.014: "I273-win"}
    S10, S12 = {}, {}
    for B in (0.0, 0.01, 0.014):
        s = json.load(open(os.path.join(raw, "I432-win", "runs", f"D5_B{B:g}_hk2", "bisect", f"D5_B{B:g}_h{H[2]:g}", "summary.json")))
        s0 = json.load(open(os.path.join(raw, ref[B], "runs", f"D5_B{B:g}_hk2", "bisect", f"D5_B{B:g}_h{H[2]:g}", "summary.json")))
        S10[B] = ser("I432-win", B, 1e-10) if mut != "same_delta" else ser(ref[B], B, 1e-12)
        S12[B] = ser(ref[B], B, 1e-12)
        hl = abs(s["hi"] - s["lo"])
        ok = hl <= 1e-12 and not s.get("stopped") and S10[B] is not None and s["pstar"] == s0["pstar"]
        print(f"[{'pass' if ok else 'FAIL'}] RUNS B = {B:g}: hi - lo {hl:.2e}, stopped {s.get('stopped')}, p* {s['pstar']:.15e} equal to {ref[B]}'s: {s['pstar'] == s0['pstar']}")
        bad += [] if ok else [f"RUNS B{B:g}"]
    F10 = {B: fit(S10[B]) for B in S10}
    F12 = {B: fit(S12[B]) for B in S12}
    for B in (0.0, 0.01, 0.014):
        end = S10[B]["t"][np.argmax(np.abs(S10[B]["odd"]) > 3e-4)]
        line = f"B = {B:g}: alpha at delta 1e-10 {F10[B][1]:+.5f} (1e-12: {F12[B][1]:+.4f}); |odd| at t = 14 {np.interp(14.0, S10[B]['t'], np.abs(S10[B]['odd'])):.2e}; |odd| > 3e-4 from t = {end:.2f}"
        if B == 0.01:
            ok = abs(F10[B][1]) < 0.01
            print(f"[{'pass' if ok else 'FAIL'}] ALPHA {line}")
            bad += [] if ok else ["ALPHA"]
        else:
            print(f"  (reported) ALPHA {line}")
    v = sb.sub_speed(F10[0.01][0], F10[0.0][0])[0]
    ok = abs(v - V393) <= 1e-8
    print(f"[{'pass' if ok else 'FAIL'}] VM: the mode-removed V at B = 0.01, delta 1e-10: {v:.6e} against #393's {V393:.6e} (difference {v - V393:+.2e}, bar 1e-8)")
    bad += [] if ok else ["VM"]
    print("\n  post hoc (gates nothing): the same fit with an odd^2 term (the mode's second order), window t = 8 .. 14")
    G10 = {B: fit(S10[B], odd2=True) for B in S10}
    for B in (0.0, 0.01, 0.014):
        print(f"  B = {B:g}: alpha {G10[B][1]:+.5f}, beta(odd^2) {G10[B][2]:+.3f}; alpha / alpha(1e-12) = {G10[B][1] / F12[B][1]:+.4f}")
    for B in (0.01, 0.014):
        v2 = sb.sub_speed(G10[B][0], G10[0.0][0])[0]
        v12 = sb.sub_speed(F12[B][0], F12[0.0][0])[0]
        print(f"  B = {B:g}: V with alpha odd + beta odd^2 removed, delta 1e-10: {v2:.6e}; delta 1e-12 (alpha odd): {v12:.6e}; difference {v2 - v12:+.2e}")
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
