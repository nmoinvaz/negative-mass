#!/usr/bin/env python3
"""#41's settled mass of family S at D = 4 followed past #41's limit (#247 part 1): K = 28 zoom levels and dxp = 18, then #41's code.

    python3 settled_mass_s_long.py job     --h=0.005 --delta=1e-8 --out=DIR --pstar=I41-rpi5/runs     #41's job_cmd with K = 28, dxp = 18
    python3 settled_mass_s_long.py planted [--hs=0.02,0.01,0.005,0.0025] [--out=FILE]                 #41's schw_planted at K = 28, each h
    python3 settled_mass_s_long.py analyze --raw=ROOT --raw41=I41-rpi5 [--mutate=NAME]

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


def patch():
    sm.CRIT["K"], sm.CRIT["dxp"] = K_LONG, DXP_LONG


def plateau(s, lo=5.0, hi=15.0):
    v = s["xp"] - s["xp"][0]
    m = (v >= lo) & (v <= hi)
    return float(s["M"][m].mean()), float(s["M"][m].max() - s["M"][m].min()), float(v[-1])


def planted(hs):
    F1 = sm.CRIT["F1"]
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


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    patch()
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
