#!/usr/bin/env python3
"""#41's settled mass of family S at D = 4 followed past #41's limit (#247 part 1): K = 28 zoom levels and dxp = 18, then #41's code.

    python3 settled_mass_s_long.py job     --h=0.005 --delta=1e-8 --out=DIR --pstar=I41-rpi5/runs     #41's job_cmd with K = 28, dxp = 18
    python3 settled_mass_s_long.py planted [--hs=0.02,0.01,0.005,0.0025] [--out=FILE]                 #41's schw_planted at K = 28, each h
    python3 settled_mass_s_long.py analyze --raw=ROOT --raw41=I41-rpi5 [--mutate=NAME]
    python3 settled_mass_s_long.py analyze_a1 --raw=ROOT --raw41=I41-rpi5 [--mutate=NAME]       amendment A1 (K = 34, runs_K34, separate checks)
    job and planted take --K=34 for A1 (K = 28 otherwise).

#41 (settled_mass.py, CRIT K = 20, dxp = 12) stopped at e^-f = F1 2^20 = 1.57e6. Here settled_mass.CRIT gets K = 28 (e^-f to 4.0e8, as
#246 at D = 5, 6) and dxp = 18 (#286's X40 wrapper's value); nothing else changes. `analyze` (declared in the raw README before the
runs): PL (the plateau mean over x+ - x+_f in [5, 15] at K = 28 against #41's K = 20 plateau over [5, end], within 1e-5 at
each of #41's four h: the issue's first line), LIM (every chain at its limit), PT (the planted Schwarzschild's max |M - 0.3| at the finest h within #41's bar 1e-4, its chain at the limit;
the errors at all three h printed). Mutation pl_shift (K = 28 plateau + 2e-5: PL fails).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass as sm                                 # noqa: E402
sys.argv = sys_argv
K_LONG, DXP_LONG = 28, 18.0


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def patch(K=None):
    sm.CRIT["K"], sm.CRIT["dxp"] = (K or K_LONG), DXP_LONG


def plateau(s, lo=5.0, hi=15.0):
    v = s["xp"] - s["xp"][0]
    m = (v >= lo) & (v <= hi)
    return float(s["M"][m].mean()), float(s["M"][m].max() - s["M"][m].min()), float(v[-1])


def planted(hs):
    F1, K_LONG = sm.CRIT["F1"], sm.CRIT["K"]
    out = []
    for h in hs:
        t0 = time.time()
        o, e = sm.schw_planted(h, F1, K_LONG, sm.nc_of(h))
        s = o["ser"]
        err = {k: float(np.max(np.abs(np.asarray(v, float)))) for k, v in e.items()}
        out.append(dict(h=h, status=o["status"], errors=err, F_end=float(s["F"][-1]), cols=int(len(s["r"])), secs=round(time.time() - t0, 1)))
        print(json.dumps(out[-1]), flush=True)
    return out


def analyze(o):
    raw, raw41, mut = o["raw"], o["raw41"], o.get("mutate")
    bad = []
    print(f"settled_mass_s_long.py analyze: raw {raw}, #41 {raw41}, numpy {np.__version__}, mutation {mut}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print("  h       status  e^-f end   x+ - x+_f end   plateau [5, 15] K = 28   spread     #41 K = 20 plateau [5, end]   difference")
    for h in (0.02, 0.01, 0.005, 0.0025):
        d = os.path.join(raw, "runs", f"h{h:g}")
        s = dict(np.load(os.path.join(d, "series.npz")))
        st = json.load(open(os.path.join(d, "summary.json")))
        s41 = dict(np.load(os.path.join(raw41, "runs", f"h{h:g}_d1e-08", "series.npz")))
        p, spr, vend = plateau(s)
        p41, _, v41 = plateau(s41, 5.0, 1e9)
        if mut == "pl_shift":
            p += 2e-5
        ok = abs(p - p41) <= 1e-5 and st["status"] == "limit" and vend >= 15.0
        print(f"  {h:<7g} {st['status']:<7} {float(s['F'][-1]):<10.3e} {vend:<15.2f} {p:<24.9f} {spr:<10.2e} {p41:.9f} (to {v41:.2f})          {p - p41:+.2e}")
        if not ok:
            bad.append(f"PL h{h:g}")
    pt = json.load(open(os.path.join(raw, "planted.json")))
    fin = pt[-1]
    okp = fin["status"] == "limit" and fin["errors"]["e_M"] <= 1e-4
    print(f"[{'pass' if okp else 'FAIL'}] PT: planted Schwarzschild at K = 28: " + "; ".join(f"h {x['h']:g} {x['status']}, errors {x['errors']}, F_end {x['F_end']:.3e}" for x in pt))
    if not okp:
        bad.append("PT")
    print(f"[{'pass' if not any(b.startswith('PL') for b in bad) else 'FAIL'}] PL and LIM: the K = 28 plateau over [5, 15] within 1e-5 of #41's at each h, each chain at its limit past x+ - x+_f = 15")
    print(f"\nfailed {bad}; mutation {mut}")
    return 1 if bad else 0


def analyze_a1(o):
    """Amendment A1 (I247-win README, declared before the K = 34 runs). Separate checks, each with its own line:
    LIM34  each K = 34 chain at its limit with x+ - x+_f >= 15;
    PREF   the K = 34 series equals the K = 28 series of the same h on K = 28's columns to 1e-12 (the deeper chain only appends);
    PLc    post hoc for K = 28, now declared for K = 34: the mean of M over x+ - x+_f in [5, 9.45] (#41's window) within 1e-5 of #41's;
    FLAT   max |M(v) - M(8)| over v = x+ - x+_f in [8, 15] <= 1e-5 at h = 0.005 and 0.0025, printed at all four (the window's start
           and the two h were chosen after the K = 28 readings: M settles by v = 8, and at h = 0.02 the horizon reading scatters by +-5e-5);
    PT34   the planted Schwarzschild at K = 34: limit, max |M - 0.3| <= 1e-4 at h = 0.0025.
    Mutation pl_shift: M + 2e-5 for v > 10 (FLAT fails; LIM34, PREF and PLc do not)."""
    raw, raw41, mut = o["raw"], o["raw41"], o.get("mutate")
    bad = []
    print(f"settled_mass_s_long.py analyze_a1: raw {raw}, #41 {raw41}, numpy {np.__version__}, mutation {mut}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print("  h       status  e^-f end   v end   PREF max diff  PLc K34 - #41   FLAT max |M(v) - M(8)|, v in [8, 15]   M(8)")
    res = {}
    for h in (0.02, 0.01, 0.005, 0.0025):
        s34 = dict(np.load(os.path.join(raw, "runs_K34", f"h{h:g}", "series.npz")))
        st = json.load(open(os.path.join(raw, "runs_K34", f"h{h:g}", "summary.json")))
        s28 = dict(np.load(os.path.join(raw, "runs", f"h{h:g}", "series.npz")))
        s41 = dict(np.load(os.path.join(raw41, "runs", f"h{h:g}_d1e-08", "series.npz")))
        v = s34["xp"] - s34["xp"][0]
        M = s34["M"].copy()
        if mut == "pl_shift":
            M[v > 10.0] += 2e-5
        n28 = len(s28["M"])
        pref = float(np.max(np.abs(s34["M"][:n28] - s28["M"]))) if len(s34["M"]) >= n28 else float("inf")
        v41 = s41["xp"] - s41["xp"][0]
        a, b_ = 5.0, float(v41[-1])
        plc = float(M[(v >= a) & (v <= b_)].mean() - s41["M"][v41 >= a].mean())
        M8 = float(np.interp(8.0, v, M))
        w = (v >= 8.0) & (v <= 15.0)
        flat = float(np.max(np.abs(M[w] - M8)))
        ok_lim = st["status"] == "limit" and v[-1] >= 15.0
        res[h] = (ok_lim, pref <= 1e-12, abs(plc) <= 1e-5, flat <= 1e-5 if h <= 0.005 else True)      # FLAT gated at h = 0.005, 0.0025
        print(f"  {h:<7g} {st['status']:<7} {float(s34['F'][-1]):<10.3e} {v[-1]:<7.2f} {pref:<14.1e} {plc:+.2e}        {flat:.2e}{'':<28} {M8:.9f}")
    for i, name in enumerate(("LIM34", "PREF", "PLc", "FLAT")):
        ok = all(r[i] for r in res.values())
        print(f"[{'pass' if ok else 'FAIL'}] {name}: " + ", ".join(f"h {h:g} {'ok' if r[i] else 'no'}" for h, r in res.items()))
        if not ok:
            bad.append(name)
    pt = json.load(open(os.path.join(raw, "planted_K34.json")))
    fin = pt[-1]
    okp = fin["status"] == "limit" and fin["errors"]["e_M"] <= 1e-4
    print(f"[{'pass' if okp else 'FAIL'}] PT34: planted Schwarzschild at K = 34: " + "; ".join(f"h {x['h']:g} {x['status']}, e_M {x['errors']['e_M']:.2e}, F_end {x['F_end']:.3e}" for x in pt))
    if not okp:
        bad.append("PT34")
    print(f"\nfailed {bad}; mutation {mut}")
    return 1 if bad else 0


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    patch(int(o["K"]) if "K" in o else None)
    if cmd == "analyze_a1":
        sys.exit(analyze_a1(o))
    if cmd == "job":
        sm.job_cmd(float(o["h"]), float(o.get("delta", 1e-8)), o["out"], o["pstar"])
    elif cmd == "planted":
        res = planted([float(x) for x in o.get("hs", "0.02,0.01,0.005,0.0025").split(",")])
        if "out" in o:
            json.dump(res, open(o["out"], "w"), indent=1, default=str)
    elif cmd == "analyze":
        sys.exit(analyze(o))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
