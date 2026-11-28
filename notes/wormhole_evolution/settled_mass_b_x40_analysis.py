#!/usr/bin/env python3
"""The analysis of #286 part 1: B = 0.15 and 0.155 through the chain (X = 40, dxp = 18) against #266's relation, and the B = 0.1 control.

    python3 settled_mass_b_x40_analysis.py --raw=I286-win --raw266=I266-mac [--mutate=NAME]

Declared in negative-mass-raw I286-win/README.md ("Part 1") before the part-1 runs. #266's readers, unchanged: settled_mass_b.member_at
(r_th and gamma_1 of the pair's mean where its odd part reaches eps = 1e-3) and settled_mass_g.summary_g (the plateau, the mean of M_AH
over the last 1.0 of x+). #266's relation M / r_th - M_0 = a gamma_1 + b gamma_1^2 is refitted at each h through #267's fit_relation on
#266's stored four B (0.025, 0.05, 0.1, 0.125), M_0 its B = 0 plateau at that h, and predicts B = 0.15 and 0.155 (error = predicted - M,
#267's scan_errors).

Checks (each can fail): RUNS (every bisection hi - lo <= 1e-14 and no stop, every chain status limit); CTRL (the laptop's B = 0.1, h = 0.01
against #266's stored run: plateau within 2e-5, r_th within 1e-5, gamma_1 within 1e-6); PLANT (planted M = r_th (M_0 + a g + b g^2) at the
new members' (gamma_1, r_th) gives error 0, and b x 1.1 gives more than 6e-5 at B = 0.15); REL (the issue's test: every new member's error
within 6e-5 at both h; a failure is a result). Mutations: ctrl_h (the control compared with #266's h = 0.005 run: CTRL fails), b11 (the
relation's b x 1.1: REL fails), runs_tol (bisection bar 1e-15: RUNS fails).
"""
import json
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
NEW = (0.15, 0.155)
HS = (0.01, 0.005)
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def group(root, B, h):
    d = os.path.join(root, "runs", f"G_B{B:g}", f"h{h:g}")
    e = dict(h=h, m=json.load(open(os.path.join(d, "member", "member.json"))), loc=dict(np.load(os.path.join(d, "member", "locus.npz"))))
    mem = b.member_at(e, 1e-3, "m")
    s = dict(np.load(os.path.join(d, "chain", "series.npz")))
    summ = json.load(open(os.path.join(d, "chain", "summary.json")))
    ps = json.load(open(os.path.join(d, "pstar", "summary.json")))
    return dict(plat=g.summary_g(s, h)["plat1"], r_th=mem["r_th"], g1=mem["g1"], t_dep=mem["t_dep"], status=summ["status"], hilo=ps["hi"] - ps["lo"], stopped=ps["stopped"])


def main():
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if "=" in a)
    raw, raw266 = o["raw"], o["raw266"]
    t0 = time.time()
    print(f"settled_mass_b_x40_analysis.py: raw {raw}, raw266 {raw266}, numpy {np.__version__}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    b.set_family("G", 0.1)
    runs = {(B, h): group(raw, B, h) for B in NEW for h in HS}
    runs[(0.1, 0.01)] = group(raw, 0.1, 0.01)
    tol = 1e-15 if MUT == "runs_tol" else 1e-14
    bad = [k for k, v in runs.items() if not (v["hilo"] <= tol and v["stopped"] is None and v["status"] == "limit")]
    check("RUNS", not bad, f"{len(runs)} groups: hi - lo {', '.join(f'{v['hilo']:.2e}' for v in runs.values())}; chain status {sorted({v['status'] for v in runs.values()})}; off {bad}")

    c = runs[(0.1, 0.01)]
    ref = group(raw266, 0.1, 0.005 if MUT == "ctrl_h" else 0.01)
    dp, dr, dg = c["plat"] - ref["plat"], c["r_th"] - ref["r_th"], c["g1"] - ref["g1"]
    check("CTRL", abs(dp) <= 2e-5 and abs(dr) <= 1e-5 and abs(dg) <= 1e-6, f"B = 0.1, h = 0.01, laptop minus #266: plateau {dp:+.2e} (bar 2e-5), r_th {dr:+.2e} (1e-5), gamma_1 {dg:+.2e} (1e-6)")

    print("\n#266's relation at each h, refitted on its stored four B, predicting the new members (error = predicted - M; bar 6e-5)")
    print("  h       M_0        a         b         B      gamma_1    r_th       M (plateau)  predicted    error")
    worst, plant_ok = 0.0, True
    for h in HS:
        R = {B_: dict(plat=None) for B_ in (0.0,) + smm.REL_B}
        for B_ in (0.0,) + smm.REL_B:
            q = group(raw266, B_, h) if B_ != 0.0 else None
            if B_ == 0.0:
                s0 = dict(np.load(os.path.join(raw266, "runs", "G_B0", f"h{h:g}", "chain", "series.npz")))
                R[0.0] = dict(plat=g.summary_g(s0, h)["plat1"])
            else:
                R[B_] = dict(plat=q["plat"], mem=dict(g1=q["g1"], r_th=q["r_th"]))
        c0, ab = smm.fit_relation(R)
        if MUT == "b11":
            ab = np.array([ab[0], ab[1] * 1.1])
        for B in NEW:
            v = runs[(B, h)]
            err = smm.scan_errors([(v["plat"], v["g1"], v["r_th"])], c0, ab)[0]
            worst = max(worst, abs(err))
            pM = v["r_th"] * (c0 + ab[0] * v["g1"] + ab[1] * v["g1"] ** 2)
            planted = smm.scan_errors([(pM, v["g1"], v["r_th"])], c0, ab)[0]
            p11 = smm.scan_errors([(pM, v["g1"], v["r_th"])], c0, np.array([ab[0], ab[1] * 1.1]))[0]
            plant_ok &= abs(planted) <= 1e-15 and (B != 0.15 or abs(p11) > 6e-5)
            print(f"  {h:<7g} {c0:.6f}  {ab[0]:+.5f}  {ab[1]:+.5f}  {B:<6g} {v['g1']:.6f}  {v['r_th']:.6f}  {v['plat']:.7f}    {pM:.7f}    {err:+.2e}")
    check("PLANT", plant_ok, "planted members on the relation give error 0, and b x 1.1 moves B = 0.15 beyond 6e-5")
    check("REL", worst <= 6e-5, f"the largest |error| over B = 0.15, 0.155 at h = 0.01, 0.005 is {worst:.2e} (bar 6e-5)")
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s; mutation {MUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
