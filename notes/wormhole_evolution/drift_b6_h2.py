#!/usr/bin/env python3
"""#444, #445: G at D = 6 at h = 0.00125, B = 0.15 (p*_h to 1e-12, pair at 1e-10) and B = 0.2 (pairs at 3e-9 at two h) (coordinator's reading).

    python3 drift_b6_h2.py [--raw=<negative-mass-raw>] [--mutate=rdot_off]

Stored runs only: I444-win (surface-laptop-4) against I326-dh610 (#326). The readers are #326's, imported unchanged: throat_drift.load_pair,
pair_series, g_d6.rdot_at (window 0.5) at t = 8, 10, 12. Declared in I444-win's README before the runs:
  #445  BIS hi - lo <= 1e-12, no stop; JOB fates (-1, +1), both events inside the triangle; RD rdot(8, 10, 12) within 1e-4 of the h = 0.0025
        pair's (#326's pair at p* -/+ 1e-10); NO max |odd| <= 3e-4 over t <= 12.
  #444  BIS hi - lo <= 5e-10, no stop; RD the pairs' rdot at the two h within 1e-4; NO max |odd| <= 3e-4 over t <= 12 at both h; the
        center-offset effect reported if run.
Mutation rdot_off (+2e-4 on the h = 0.00125 rdot) fails RD at both B. Exit 1 when a check fails.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import g_d6                                               # noqa: E402
import throat_drift as td                                 # noqa: E402
sys.argv = sys_argv
SQ2 = math.sqrt(2.0)
TS = (8.0, 10.0, 12.0)


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def main():
    o = opts(sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    W, R326 = os.path.join(raw, "I444-win", "runs"), os.path.join(raw, "I326-dh610", "runs", "stall_drift")
    print(f"drift_b6_h2.py: raw {raw}, mutation {mut}")
    bad = []

    def pair(d, B, h, delta):
        pr = td.load_pair(lambda sd: os.path.join(d, td.stall_name(6, B, h, delta, sd)))
        return pr, td.pair_series(*pr)

    def job(pr, tag):
        La, Lb = pr
        X = La["meta"]["smax"] * La["h"] / SQ2
        f = (La["meta"]["rec"]["fate40"], Lb["meta"]["rec"]["fate40"])
        T = (La["meta"]["rec"]["T40"], Lb["meta"]["rec"]["T40"])
        ok = f == (-1, 1) and all(t is not None and t < X for t in T)
        print(f"[{'pass' if ok else 'FAIL'}] JOB {tag}: fates {f}, T = {T[0]:.2f}, {T[1]:.2f}, X = {X:.1f}, p_mid {La['meta']['pstar']:.15e}")
        return ok

    def rd(S, shift=0.0):
        return [g_d6.rdot_at(S, t, 0.5) + shift for t in TS]

    def odd(S, tag):
        m = float(np.max(np.abs(S["odd"][S["t"] <= 12.0])))
        w = (S["t"] >= 6.5) & (S["t"] <= 12.0)
        ok = m <= 3e-4
        print(f"[{'pass' if ok else 'FAIL'}] NO {tag}: max |odd| over t <= 12 {m:.2e} (bar 3e-4); over #326's window 6.5 .. 12 {float(np.max(np.abs(S['odd'][w]))):.2e}")
        return ok

    def cmp(a, b, tag, what):
        d = [x - y for x, y in zip(a, b)]
        ok = all(np.isfinite(x) and abs(x) <= 1e-4 for x in d)
        print(f"[{'pass' if ok else 'FAIL'}] RD {tag}: {what}: " + "; ".join(f"t = {t:g}: {x:.6f} vs {y:.6f} ({z:+.2e})" for t, x, y, z in zip(TS, a, b, d)) + " (bar 1e-4)")
        return ok

    sh = 2e-4 if mut == "rdot_off" else 0.0
    # #445
    s = json.load(open(os.path.join(W, "bisect_B0.15_hk2", "D6_B0.15_h0.00125", "summary.json")))
    w = s["hi"] - s["lo"]
    ok = w <= 1e-12 and not s.get("stopped") and not s.get("error")
    print(f"[{'pass' if ok else 'FAIL'}] BIS #445 B = 0.15: hi - lo {w:.3e} (bar 1e-12), stopped {s.get('stopped')}, {s['runs']} runs, p* {s['pstar']:.15e}")
    bad += [] if ok else ["BIS445"]
    pr, S = pair(os.path.join(W, "pair_B0.15_hk2"), 0.15, 0.00125, 1e-10)
    bad += [] if job(pr, "#445 B = 0.15 h 0.00125 d 1e-10") else ["JOB445"]
    _, S25 = pair(R326, 0.15, 0.0025, 1e-10)
    _, S125o = pair(R326, 0.15, 0.00125, 1e-8)
    r_new, r_25, r_o = rd(S, sh), rd(S25), rd(S125o)
    bad += [] if cmp(r_new, r_25, "#445 B = 0.15", "h 0.00125 (d 1e-10, this run) against h 0.0025 (d 1e-10, #326)") else ["RD445"]
    print(f"  (reported) against #326's h 0.00125 pair at d 1e-8: " + ", ".join(f"{x - y:+.2e}" for x, y in zip(rd(S), r_o)))
    bad += [] if odd(S, "#445 B = 0.15 h 0.00125") else ["NO445"]
    # #444
    s = json.load(open(os.path.join(W, "bisect_B0.2_hk2", "D6_B0.2_h0.00125", "summary.json")))
    w = s["hi"] - s["lo"]
    ok = w <= 5e-10 and not s.get("stopped") and not s.get("error")
    print(f"[{'pass' if ok else 'FAIL'}] BIS #444 B = 0.2: hi - lo {w:.3e} (bar 5e-10), stopped {s.get('stopped')}, {s['runs']} runs, p* {s['pstar']:.15e}")
    bad += [] if ok else ["BIS444"]
    p2, S2 = pair(os.path.join(W, "pair_B0.2_hk2"), 0.2, 0.00125, 3e-9)
    p1, S1 = pair(os.path.join(W, "pair_B0.2_hk1"), 0.2, 0.0025, 3e-9)
    job(p2, "#444 B = 0.2 h 0.00125 d 3e-9 (reported)")
    job(p1, "#444 B = 0.2 h 0.0025 d 3e-9 (reported)")
    bad += [] if cmp(rd(S2, sh), rd(S1), "#444 B = 0.2", "h 0.00125 against h 0.0025 (both d 3e-9, this run)") else ["RD444"]
    _, S1o = pair(R326, 0.2, 0.0025, 1e-10)
    print(f"  (reported) h 0.0025 d 3e-9 against #326's h 0.0025 d 1e-10: " + ", ".join(f"{x - y:+.2e}" for x, y in zip(rd(S1), rd(S1o))))
    for SS, hh in ((S2, 0.00125), (S1, 0.0025)):
        bad += [] if odd(SS, f"#444 B = 0.2 h {hh:g}") else [f"NO444 h{hh:g}"]
    print("  (reported) the center-offset pair (p*_h + w/2) was not run: not a step of the lane kit")
    # reported (gates nothing): the exponent of rdot between B = 0.15 and 0.2 at each h, and its resolution part (drift_b6.md's table)
    ra, rb = {0.00125: rd(S), 0.0025: r_25}, {0.00125: rd(S2), 0.0025: rd(S1)}
    ex = {h: [math.log(rb[h][i] / ra[h][i]) / math.log(0.2 / 0.15) for i in range(3)] for h in ra}
    for h in (0.0025, 0.00125):
        print(f"  (reported) exponent of rdot between B = 0.15 and 0.2 at h = {h:g}, t = 8, 10, 12: " + ", ".join(f"{x:.4f}" for x in ex[h]))
    print("  (reported) resolution part (h = 0.00125 minus 0.0025): " + ", ".join(f"{a - b:+.4f}" for a, b in zip(ex[0.00125], ex[0.0025])))
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
