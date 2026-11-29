#!/usr/bin/env python3
"""The analysis of #320: G's settled mass on the route (x_c, w) = (5.0, 1.0), with (M - P4)/rdot_th declared first (D = 4, delta = 1e-8).

    python3 settled_mass_route_speed.py --raw=I320-win [--mutate=NAME]

Declared in negative-mass-raw I320-win/README.md before the runs. Readings as #283 makes them (settled_mass_route_order.read: #266's
member_at at eps = 1e-3, #267's speed_at, the plateau); P4 is #295's frozen fit. Checks (each can fail): RUNS (hi - lo <= 1e-14, no stop,
every chain at its limit); RANGE (the issue's test: at h = 0.005 every member's (M - P4)/rdot_th in [-0.085, -0.040]; a failure is a
result). Reported: M - P4, FITQ (the static fit's rms at departure, interpolated from the member's rows; bar 1e-4) and the member at two
h. Mutations: range_up (the range moved up by 0.05: RANGE fails if the values lie in the declared range), runs_tol (bar 1e-15: RUNS fails).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass_route_order as ro                     # noqa: E402
sys.argv = sys_argv

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ROUTE = {"Z1": (0.05128, 5.0, 1.0), "Z2": (0.09842, 5.0, 1.0), "Z3": (0.1202, 5.0, 1.0)}
M0, P4 = 0.223086, (0.2296318924, 0.2834170383, 0.7657657062)       # #295's frozen fit (raw I295-mac stage 1)
LO, HI = (-0.035, 0.010) if MUT == "range_up" else (-0.085, -0.040)
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def fitq(root, p, h):
    d = os.path.join(root, "runs", ro.tag(p), f"h{h:g}")
    e = dict(h=h, m=json.load(open(os.path.join(d, "member", "member.json"))), loc=dict(np.load(os.path.join(d, "member", "locus.npz"))))
    td = ro.b.member_at(e, 1e-3, "m")["t_dep"]
    rows = e["m"]["rows"]
    return float(np.interp(td, [r["t"] for r in rows], [r["rms_m"] for r in rows]))


def main():
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
    raw = o["raw"]
    t0 = time.time()
    print(f"settled_mass_route_speed.py: raw {raw}, numpy {np.__version__}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    ro.b.set_family("G", 0.1)
    V = {(k, h): ro.read(raw, p, h) for k, p in ROUTE.items() for h in (0.005, 0.01)}
    tol = 1e-15 if MUT == "runs_tol" else 1e-14
    bad = [k for k, v in V.items() if not (v["hilo"] <= tol and v["stopped"] is None and v["status"] == "limit")]
    check("RUNS", not bad, f"{len(V)} groups, hi - lo {max(v['hilo'] for v in V.values()):.2e}; off {bad}")
    print("\n  member  h      gamma_1    r_th       rdot_th      M (plateau)  M - P4      (M - P4)/rdot_th   FITQ")
    ratios = {}
    for k, p in ROUTE.items():
        for h in (0.005, 0.01):
            v = V[(k, h)]
            pred = v["r_th"] * (M0 + P4[0] * v["g1"] + P4[1] * v["g1"] ** 2 + P4[2] * v["rdot"])
            res = v["M"] - pred
            ratio = res / v["rdot"]
            if h == 0.005:
                ratios[k] = ratio
            print(f"  {k:<6}  {h:<6g} {v['g1']:.6f}   {v['r_th']:.6f}   {v['rdot']:+.4e}  {v['M']:.7f}    {res:+.2e}    {ratio:+.4f}            {fitq(raw, p, h):.1e}")
    check("RANGE", all(LO <= r <= HI for r in ratios.values()),
          f"(M - P4)/rdot_th at h = 0.005: " + ", ".join(f"{k} {r:+.4f}" for k, r in ratios.items()) + f" (declared [{LO}, {HI}])")
    print("\n  the member at two h (h = 0.01 minus 0.005): " + "; ".join(
        f"{k}: gamma_1 {V[(k, 0.01)]['g1'] - V[(k, 0.005)]['g1']:+.1e}, r_th {V[(k, 0.01)]['r_th'] - V[(k, 0.005)]['r_th']:+.1e}, rdot_th {V[(k, 0.01)]['rdot'] - V[(k, 0.005)]['rdot']:+.1e}" for k in ROUTE))
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s; mutation {MUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
