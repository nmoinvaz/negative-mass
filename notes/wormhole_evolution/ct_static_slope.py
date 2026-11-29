#!/usr/bin/env python3
"""#454: the static run's departure time per halving of h at D = 4 and 6 against ln 4 / W_exact (coordinator's reading of I454-win).

    python3 ct_static_slope.py [--raw=<negative-mass-raw>] [--mutate=w_swap]

Stored runs only (I454-win/runs/D<D>/ct_<kind>_m<m>.npz, written by ct_convergence.py job --D --X). The event time is #231's interpolated
first trapped cell at tol 1e-2 (ct_convergence.load_sweep and interp_event, unchanged). Declared in I454-win's README before the runs:
  RUNS   every static run has an interpolated event.
  SLOPE  t_dep(m = 6) - t_dep(m = 5) within 1e-3 relative of ln 4 / W_exact at D = 4 and 6; the coarser pairs reported.
Normal and ghost events are reported with #231's limit4 over m = 1..4. PL: a planted t(m) = t0 + m ln4/W through slopes(). Mutation w_swap
(D = 4's W read at D = 6 and the reverse) fails SLOPE. Exit 1 when a check fails.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import ct_convergence as ct                               # noqa: E402
import checks                                             # noqa: E402
sys.argv = sys_argv


def ev(path):
    sw = ct.load_sweep(path)
    ie = ct.interp_event(sw[0] if isinstance(sw, tuple) else sw, ct.CRIT["tol_ref"])
    return ie["t"] if ie else float("nan")


def slopes(t):
    ms = sorted(t)
    return {(a, b): t[b] - t[a] for a, b in zip(ms, ms[1:])}


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    W = {D: checks.W_EXACT[D - 2] for D in (4, 6)}
    if mut == "w_swap":
        W = {4: W[6], 6: W[4]}
    print(f"ct_static_slope.py: raw {raw}, W_exact {W}, mutation {mut}")
    bad = []
    pl = {m: 3.0 + m * math.log(4) / 1.5 for m in range(7)}
    ok = all(abs(v - math.log(4) / 1.5) < 1e-12 for v in slopes(pl).values())
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted t0 + m ln4/1.5 gives the slope ln4/1.5 at every pair")
    bad += [] if ok else ["PL"]
    for D in (4, 6):
        d = os.path.join(raw, "I454-win", "runs", f"D{D}")
        t = {m: ev(os.path.join(d, f"ct_static_m{m}.npz")) for m in range(7) if os.path.exists(os.path.join(d, f"ct_static_m{m}.npz"))}
        ok = len(t) == 7 and all(math.isfinite(v) for v in t.values())
        print(f"[{'pass' if ok else 'FAIL'}] RUNS D = {D}: static t_dep at m = 0..6: " + ", ".join(f"{t[m]:.6f}" for m in sorted(t)))
        bad += [] if ok else [f"RUNS D{D}"]
        target = math.log(4) / W[D]
        sl = slopes(t)
        for (a, b), v in sl.items():
            print(f"  D = {D} m {a} -> {b}: slope {v:.6f}, relative to ln4/W = {target:.6f}: {v / target - 1:+.2e}")
        fin = sl.get((5, 6), float("nan"))
        ok = math.isfinite(fin) and abs(fin / target - 1) <= 1e-3
        print(f"[{'pass' if ok else 'FAIL'}] SLOPE D = {D}: m 5 -> 6 slope {fin:.6f} against ln4/W_exact {target:.6f} (relative {fin / target - 1:+.2e}, bar 1e-3)")
        bad += [] if ok else [f"SLOPE D{D}"]
        for kind in ("normal", "ghost"):
            tk = {m: ev(os.path.join(d, f"ct_{kind}_m{m}.npz")) for m in range(5) if os.path.exists(os.path.join(d, f"ct_{kind}_m{m}.npz"))}
            if all(m in tk for m in (1, 2, 3, 4)):
                lim = ct.limit4([ct.H0 / 2 ** m for m in (1, 2, 3, 4)], [tk[m] for m in (1, 2, 3, 4)])
                print(f"  (reported) D = {D} {kind}: event at m = 0..4 " + ", ".join(f"{tk[m]:.6f}" for m in sorted(tk)) + f"; limit4 {lim:.6f}")
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
