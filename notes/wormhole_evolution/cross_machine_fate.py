#!/usr/bin/env python3
"""#493: does a stored bisection's fate at an amplitude depend on the machine or on the triangle (coordinator's diagnostic).

    python3 cross_machine_fate.py --B=0.04 --hk=2 --bis=DIR [--last=2] [--A=a1,a2 --tcap=X1,X2] [--mutate=fate_flip]

Reruns, with #255's `throat_drift.fate_run` unchanged, the last N amplitudes of a stored bisection (DIR/points.jsonl, written by
`throat_drift.job_bisect`) at the triangle each had: smax = int(X sqrt2 / h), X = bis_tcap + ln(1/(hi - lo))/W, with hi - lo the bracket
before that run, replayed from the stored fates (threshold.bisect's order: lo, hi, then midpoints). Prints the stored and the rerun fate and T;
T equal to the last bit means this machine reproduces the stored run. Then runs each --A at each --tcap (fate runs, stop at #40's event);
two values of --tcap show whether T moves with the triangle.
CHK: every replayed amplitude after the two ends is the midpoint of the replayed bracket (the replay is the bisection's). Mutation fate_flip
(the third stored fate reversed in the replay) makes CHK fail. Exit 1 when CHK fails.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import g_d6                                               # noqa: E402
import threshold as th                                    # noqa: E402
import throat_drift as td                                 # noqa: E402
import throat_locus as tl                                 # noqa: E402
sys.argv = sys_argv


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    B, hk, mut = float(o["B"]), int(o["hk"]), o.get("mutate")
    g_d6.merged()
    n = 4
    h = th.CRIT["H"][n][hk]
    W = td.W_EXACT[n]
    d = os.path.join(os.path.expanduser(o["bis"]), f"D6_B{B:g}_h{h:g}")
    pts = [json.loads(x) for x in open(os.path.join(d, "points.jsonl")) if '"bisect"' in x]
    print(f"cross_machine_fate.py: D = 6, B = {B:g}, h = {h:g}, W = {W:.6f}, {len(pts)} stored points in {d}, mutation {mut}", flush=True)
    lo, hi = pts[0]["A"], pts[1]["A"]
    caps, ok = [], True
    for i, p in enumerate(pts):
        if i >= 2 and p["A"] != 0.5 * (lo + hi):
            ok = False
        caps.append(td.CRIT["bis_tcap"] + math.log(1.0 / max(hi - lo, 1e-15)) / W)
        if i >= 2:
            if (-p["fate"] if (mut == "fate_flip" and i == 2) else p["fate"]) == 1:
                hi = p["A"]
            elif (-p["fate"] if (mut == "fate_flip" and i == 2) else p["fate"]) == -1:
                lo = p["A"]
    print(f"[{'pass' if ok else 'FAIL'}] CHK: the replayed midpoints equal the stored amplitudes; final bracket {lo!r}, {hi!r}", flush=True)
    for i in range(len(pts) - int(o.get("last", 2)), len(pts)):
        p, X = pts[i], caps[i]
        t0 = time.time()
        r = td.fate_run(n, B, h, p["A"], tl.tcap_smax(h, X))
        same = r["fate"] == p["fate"] and r["T"] == p["T"]
        print(f"  stored point {i}: A = {p['A']!r}, X = {X:.4f} (smax {tl.tcap_smax(h, X)}): stored fate {p['fate']} T {p['T']!r}; "
              f"here fate {r['fate']} T {r['T']!r}; identical {same} ({time.time() - t0:.0f} s)", flush=True)
    for a in [x for x in o.get("A", "").split(",") if x]:
        for X in [float(x) for x in o.get("tcap", "28").split(",")]:
            t0 = time.time()
            r = td.fate_run(n, B, h, float(a), tl.tcap_smax(h, X))
            print(f"  A = {float(a)!r} (p*_h {'+' if float(a) > 0.5 * (lo + hi) else '-'} {abs(float(a) - 0.5 * (lo + hi)):.3e}), X = {X:g} (smax {tl.tcap_smax(h, X)}): "
                  f"fate {r['fate']} T {r['T']!r} ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
