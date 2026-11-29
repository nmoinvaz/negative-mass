#!/usr/bin/env python3
"""#381's prompt-branch runs on wider squares, X = 60 and 100 at h = 0.02 (#386; #381's recommended task 2).

    python3 settled_mass_prompt_wide.py runs    --raw=ROOT                 the 12 member runs (B 0.175, 0.2; sides m, p; X 30, 60, 100) and the planted
                                                                           Schwarzschild at X = 100, each into ROOT/runs/<tag>, skipping finished ones
    python3 settled_mass_prompt_wide.py analyze --raw=ROOT [--mutate=NAME]

Every run is settled_mass_prompt_late.run_cmd / planted_cmd unchanged (#381's data, reader and classifier, at h = 0.02 and side X).
Checks (declared in the raw README before the runs): RUN (every run finished with no dead cell in the member runs), OV (on the common
square, x+ and x- <= 29, the crossings of X = 60 and 100 equal X = 30's of the same B and side to 1e-12: the square is causal), PL
(the planted Schwarzschild at X = 100 is LT), and, reported: the class per run, where the r_+ = 0 curve ends and how, r_- at its end,
and the number of trapped stretches. Mutation ov_shift (X = 60's r_- on the common square + 1e-9: OV fails).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import settled_mass_prompt_late as spl                    # noqa: E402
sys.argv = sys_argv
H = 0.02
CASES = [(B, s, X) for B in (0.175, 0.2) for s in ("m", "p") for X in (30.0, 60.0, 100.0)]


def tag(B, s, X):
    return f"G_B{B:g}_{s}_X{X:g}_h{H:g}"


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def runs(root):
    for B, s, X in CASES:
        d = os.path.join(root, "runs", tag(B, s, X))
        if os.path.exists(os.path.join(d, "run.json")):
            continue
        os.makedirs(d, exist_ok=True)
        spl.run_cmd(B, H, s, d, X)
    d = os.path.join(root, "runs", f"planted_schw_X100_h{H:g}")
    if not os.path.exists(os.path.join(d, "run.json")):
        os.makedirs(d, exist_ok=True)
        spl.planted_cmd("schw", H, d, 100.0)


def analyze(root, mut=None):
    print(f"settled_mass_prompt_wide.py analyze {root}: numpy {np.__version__}, mutation {mut}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    bad = []
    print("  B      side  X    class  stretches (x+)                curve end (x+, how)     r_- at the end   dead   secs")
    R = {}
    for B, s, X in CASES:
        cr, thr, info = spl.load_run(os.path.join(root, "runs", tag(B, s, X)))
        R[(B, s, X)] = cr
        st = spl.stretches(cr["xp"], cr["rm"])
        nd = info.get("n_dead", info.get("dead", {}).get("n_dead") if isinstance(info.get("dead"), dict) else None)
        end = f"{cr['xp'][-1]:.2f}" if len(cr["xp"]) else "none"
        print(f"  {B:<6g} {s:<5} {X:<4g} {info.get('cls', '?'):<6} {str([(round(a, 2), round(b, 2)) for a, b in st]):<29} {end:<23} {cr['rm'][-1] if len(cr['rm']) else float('nan'):+.4f}          {nd}   {info.get('secs')}")
        if nd not in (0, None):
            bad.append(f"RUN dead {tag(B, s, X)}")
    for B in (0.175, 0.2):
        for s in ("m", "p"):
            a = R[(B, s, 30.0)]
            ka = (a["xp"] <= 29.0) & (a["xm"] <= 29.0)
            for X in (60.0, 100.0):
                c = R[(B, s, X)]
                kc = (c["xp"] <= 29.0) & (c["xm"] <= 29.0)
                rm = c["rm"][kc] + (1e-9 if (mut == "ov_shift" and X == 60.0) else 0.0)
                same = ka.sum() == kc.sum() and np.array_equal(a["xp"][ka], c["xp"][kc])
                diff = float(np.max(np.abs(a["rm"][ka] - rm))) if same and ka.any() else float("inf")
                ok = same and diff <= 1e-12
                print(f"[{'pass' if ok else 'FAIL'}] OV B {B:g} {s} X {X:g}: {int(kc.sum())} crossings on the common square, same positions {same}, max |r_- difference| {diff:.1e}")
                if not ok:
                    bad.append(f"OV B{B:g}{s}X{X:g}")
    crp, thp, ip = spl.load_run(os.path.join(root, "runs", f"planted_schw_X100_h{H:g}"))
    okp = ip.get("cls") == "LT"
    print(f"[{'pass' if okp else 'FAIL'}] PL: the planted Schwarzschild at X = 100 is {ip.get('cls')} (want LT); its crossings end at x+ = {crp['xp'][-1]:.2f}")
    if not okp:
        bad.append("PL")
    print(f"\nfailed {bad}; mutation {mut}")
    return 1 if bad else 0


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    if cmd == "runs":
        runs(o["raw"])
    elif cmd == "analyze":
        sys.exit(analyze(o["raw"], o.get("mutate")))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
