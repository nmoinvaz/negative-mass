#!/usr/bin/env python3
"""#490 part 2: #454's finest static runs under two more roundoff realizations (coordinator's reading of I490-win and I454-win).

    python3 ct_static_noise.py [--raw=<negative-mass-raw>] [--mutate=shrink]

t_dep is #231's interpolated event at tol 1e-2 (ct_convergence.load_sweep, interp_event, unchanged). Realization 0 is #454's run
(I454-win/runs/D<D>), 1 and 2 are I490-win/runs/D<D>/seed<S> (relative 2^-52 noise, #253's add_noise). Declared in I490-win's README:
  ROUNDOFF  the spread (max - min) of t_dep(m = 6) over the three realizations against the departure of #454's m 5 -> 6 step from
            ln 4 / W_exact (0.1367 at D = 4, 0.0034 at D = 6): roundoff if the spread exceeds it, otherwise not of this kind.
  Reported: the m 5 -> 6 slope per realization, the D = 6 m = 5 spread.
Mutation shrink (the realizations' differences divided by 100) flips the D = 4 verdict. Exit 0 (a reading, no gate).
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


def ev(p):
    sw = ct.load_sweep(p)
    return ct.interp_event(sw[0] if isinstance(sw, tuple) else sw, ct.CRIT["tol_ref"])["t"]


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"ct_static_noise.py: raw {raw}, mutation {mut}")
    for D in (4, 6):
        tgt = math.log(4) / checks.W_EXACT[D - 2]
        t5 = ev(os.path.join(raw, "I454-win", "runs", f"D{D}", "ct_static_m5.npz"))
        t6 = [ev(os.path.join(raw, "I454-win", "runs", f"D{D}", "ct_static_m6.npz"))] + \
             [ev(os.path.join(raw, "I490-win", "runs", f"D{D}", f"seed{s}", "ct_static_m6.npz")) for s in (1, 2)]
        if mut == "shrink":
            t6 = [t6[0]] + [t6[0] + (x - t6[0]) / 100 for x in t6[1:]]
        dep = (t6[0] - t5) - tgt
        spread = max(t6) - min(t6)
        verdict = "roundoff" if spread > abs(dep) else "not roundoff of this kind"
        print(f"D = {D}: t_dep(m = 6) over realizations 0, 1, 2: " + ", ".join(f"{x:.6f}" for x in t6) + f"; spread {spread:.6f}; #454's departure {dep:+.6f}; ROUNDOFF: {verdict}")
        print(f"  m 5 -> 6 slope per realization (m = 5 from #454): " + ", ".join(f"{x - t5:.6f} ({(x - t5) / tgt - 1:+.2e})" for x in t6) + f"; ln 4/W {tgt:.6f}")
        if D == 6:
            t5s = [t5] + [ev(os.path.join(raw, "I490-win", "runs", "D6", f"seed{s}", "ct_static_m5.npz")) for s in (1, 2)]
            print(f"  (reported) D = 6 t_dep(m = 5) over realizations: " + ", ".join(f"{x:.6f}" for x in t5s) + f"; spread {max(t5s) - min(t5s):.6f}")
            sl = [a - b for a, b in zip(t6, t5s)]
            print(f"  (reported) D = 6 m 5 -> 6 slope with both runs of the same realization: " + ", ".join(f"{x:.6f} ({x / tgt - 1:+.2e})" for x in sl))


if __name__ == "__main__":
    main()
