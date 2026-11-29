#!/usr/bin/env python3
"""The analysis of #297: the order in h of family G's member at #283's small-gamma_1 route points W1 and C1 (D = 4, delta = 1e-8).

    python3 settled_mass_route_order.py --raw=I297-win --raw283=I283-mac [--mutate=NAME]               #297: W1, C1
    python3 settled_mass_route_order.py --set=380 --raw=I380-win --raw283=I283-mac [--mutate=NAME]    #380: W2, W3, C2, C3

Declared in negative-mass-raw I297-win/README.md before the runs. Readings as #283 makes them, unchanged: settled_mass_b.member_at
(r_th, gamma_1 of the pair's mean at eps = 1e-3), settled_mass_member.speed_at (rdot_th there) and settled_mass_g.summary_g (the plateau).
Checks (each can fail): RUNS (every bisection hi - lo <= 1e-14 with no stop, every chain at its limit); CTRL (the laptop's h = 0.01
and 0.005 members against #283's stored ones: gamma_1 within 2e-6, r_th within 1e-6, rdot_th within 1e-7); PLANT (q = q0 + c h^2 + d h^3
through the order and Richardson code gives order 2 in the limit and recovers q0 to 1e-12 with the exact third term removed); ORDER (the
issue's test: the observed order of gamma_1 at W1 from h = 0.01, 0.005, 0.0025 in [1.5, 2.5], or the order found reported).
Reported: the order of every quantity from both triples, the Richardson values (finest two h, observed order of the finest triple), and
#283's P3 recomputed with them. Mutations: ctrl_pt (each point's control against #283's other point: CTRL fails), h_swap (the two finest h swapped:
ORDER fails), runs_tol (bar 1e-15: RUNS fails).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass_b as b                                # noqa: E402
import settled_mass_g as g                                # noqa: E402
import settled_mass_member as smm                         # noqa: E402
sys.argv = sys_argv

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
SET = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--set=")), "297")
POINTS = {"W1": (0.07905, 3.0, 1.0), "C1": (0.0393, 4.0, 0.5)} if SET == "297" else \
    {"W2": (0.1543, 3.0, 1.0), "W3": (0.1909, 3.0, 1.0), "C2": (0.07726, 4.0, 0.5), "C3": (0.09576, 4.0, 0.5)}     # #380
HS = (0.02, 0.01, 0.005, 0.0025)
M0, P3 = 0.223086, (0.2300, 0.2724, 0.7835)                 # #283's CRITR: M_0 and P3's (a, b, c)
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def tag(p):
    B, xc, w = p
    return f"R_B{B:g}_xc{xc:g}_w{w:g}"


def read(root, p, h):
    d = os.path.join(root, "runs", tag(p), f"h{h:g}")
    e = dict(h=h, m=json.load(open(os.path.join(d, "member", "member.json"))), loc=dict(np.load(os.path.join(d, "member", "locus.npz"))))
    mem = b.member_at(e, 1e-3, "m")
    rd = smm.speed_at(e["loc"], mem["t_dep"])
    s = dict(np.load(os.path.join(d, "chain", "series.npz")))
    ps = json.load(open(os.path.join(d, "pstar", "summary.json")))
    st = json.load(open(os.path.join(d, "chain", "summary.json")))["status"]
    return dict(g1=mem["g1"], r_th=mem["r_th"], rdot=rd, M=g.summary_g(s, h)["plat1"], hilo=ps["hi"] - ps["lo"], stopped=ps["stopped"], status=st)


def order(q1, q2, q3):
    """Observed order from three values at h, h/2, h/4."""
    if q2 == q3:
        return float("nan")
    r = (q1 - q2) / (q2 - q3)
    return math.log2(r) if r > 0 else float("nan")


def richardson(q2, q3, p):
    return q3 + (q3 - q2) / (2.0 ** p - 1.0)


def main():
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
    raw, raw283 = o["raw"], o["raw283"]
    t0 = time.time()
    print(f"settled_mass_route_order.py: raw {raw}, raw283 {raw283}, numpy {np.__version__}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    b.set_family("G", 0.1)
    V = {(k, h): read(raw, p, h) for k, p in POINTS.items() for h in HS}
    tol = 1e-15 if MUT == "runs_tol" else 1e-14
    bad = [k for k, v in V.items() if not (v["hilo"] <= tol and v["stopped"] is None and v["status"] == "limit")]
    check("RUNS", not bad, f"{len(V)} groups; off {bad}")

    worst = dict(g1=0.0, r_th=0.0, rdot=0.0)
    for k, p in POINTS.items():
        for h in (0.01, 0.005):
            other = list(POINTS)[(list(POINTS).index(k) + 1) % len(POINTS)]
            ref = read(raw283, POINTS[other] if MUT == "ctrl_pt" else p, h)
            for q in worst:
                worst[q] = max(worst[q], abs(V[(k, h)][q] - ref[q]))
    check("CTRL", worst["g1"] <= 2e-6 and worst["r_th"] <= 1e-6 and worst["rdot"] <= 1e-7,
          f"laptop minus #283 at h = 0.01, 0.005: gamma_1 {worst['g1']:.1e} (bar 2e-6), r_th {worst['r_th']:.1e} (1e-6), rdot_th {worst['rdot']:.1e} (1e-7)")

    q0, c, d = 0.05, 3.0, 4.0
    pq = [q0 + c * h ** 2 + d * h ** 3 for h in HS]
    pq3 = [q0 + c * h ** 2 for h in HS]
    p_fine = order(*pq[1:])
    check("PLANT", abs(order(*pq3[1:]) - 2.0) <= 1e-9 and abs(richardson(pq3[2], pq3[3], 2.0) - q0) <= 1e-12 and abs(p_fine - 2.0) < 0.1,
          f"pure h^2: order {order(*pq3[1:]):.12f}, Richardson {richardson(pq3[2], pq3[3], 2.0):.15f} (q0 {q0}); with an h^3 term: order {p_fine:.4f}")

    hs = list(HS)
    if MUT == "h_swap":
        hs[2], hs[3] = hs[3], hs[2]
    print("\nObserved order in h (from h = 0.02, 0.01, 0.005 and from 0.01, 0.005, 0.0025) and Richardson values (finest two h)")
    print("  point  quantity  h = 0.02        0.01            0.005           0.0025          order (coarse)  order (fine)  Richardson")
    R = {}
    p_w1, p_plat = None, {}
    for k in POINTS:
        R[k] = {}
        for q in ("g1", "r_th", "rdot", "M"):
            v = [V[(k, h)][q] for h in hs]
            pc, pf = order(*v[:3]), order(*v[1:])
            pr = pf if (math.isfinite(pf) and 1.0 <= pf <= 4.0) else 2.0
            R[k][q] = richardson(v[2], v[3], pr)
            if k == "W1" and q == "g1":
                p_w1 = pf
            if q == "M":
                p_plat[k] = pf
            print(f"  {k:<6} {q:<9} " + "  ".join(f"{x:<14.9g}" for x in v) + f"  {pc:<14.3f}  {pf:<12.3f}  {R[k][q]:.9g}" + ("" if pr == pf else "  (order 2 used)"))
    if SET == "297":
        check("ORDER", p_w1 is not None and 1.5 <= p_w1 <= 2.5, f"the observed order of gamma_1 at W1 from h = 0.01, 0.005, 0.0025 is {p_w1:.3f} (band [1.5, 2.5])")
    else:
        check("PLAT", all(math.isfinite(v) and 1.5 <= v <= 2.5 for v in p_plat.values()),
              "the plateau's observed order from h = 0.01, 0.005, 0.0025 at each point: " + ", ".join(f"{k} {v:.3f}" for k, v in p_plat.items()) + " (band [1.5, 2.5])")

    print("\n#283's P3 (M = r_th (M_0 + a g + b g^2 + c rdot), (a, b, c) = (0.2300, 0.2724, 0.7835), fitted at h = 0.005), M - P3:")
    for k in POINTS:
        for lab, src in (("h = 0.005", V[(k, 0.005)]), ("Richardson", R[k])):
            pred = src["r_th"] * (M0 + P3[0] * src["g1"] + P3[1] * src["g1"] ** 2 + P3[2] * src["rdot"])
            print(f"  {k} {lab:<10}: M {src['M']:.7f}, predicted {pred:.7f}, M - P3 {src['M'] - pred:+.2e}")
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s; mutation {MUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
