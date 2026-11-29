#!/usr/bin/env python3
"""Issue #485: the Taylor segment plan of CLD's `setup` (hpkernel `Solver.plan(zh, zl, 1e-32, 0.05)`) and what it does to the determinant.

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_m48_plan.py STATE.npz --ell=1 [--threads=2] COMMAND...

COMMANDS
  --sens=EPS,EPS,..   the plan of the state with its low parts perturbed by a relative EPS x N(0, 1) x |z| (three seeds per EPS): steps per block and the largest move of a
                      segment point against the unperturbed plan (EPS = 0 repeats the plan: determinism)
  --swap=OTHER.npz    the plan of OTHER (a state with the same M and nodes) set on this state; with --pts=RE,IM;... --kt=KT the determinants at the points with this
                      state's own plan, with OTHER's plan on this state, and on OTHER with its own plan
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402


def steps(segs):
    return [len(x) - 1 for x in segs]


def moves(a, b):
    return max((float(np.abs(np.array(x) - np.array(y)).max()) if len(x) == len(y) else float("inf")) for x, y in zip(a, b))


def main():
    G.boot()
    args, opts, multi = G.parse(sys.argv[1:])
    from modecount_common import setup
    threads = int(opts.get("threads", 2))
    ell = int(opts.get("ell", 1))
    log = lambda m: print(m, flush=True)
    print("-- env: " + G.envline(args[0]), flush=True)
    st = setup(args[0], threads=threads, log=lambda m: None)
    print(f"D {st.D} M {st.M} Delta {st.Delta:.15f} kt {st.meta.get('kt')}", flush=True)
    own = [list(x) for x in st.s.get_segs()]
    log(f"own plan steps {steps(own)}")
    if "sens" in opts:
        base = [list(x) for x in st.s.plan(st.zh, st.zl, 1e-32, 0.05)]
        log(f"re-plan of the unperturbed state: steps {steps(base)}, moves {moves(own, base):.1e}")
        for eps in (float(v) for v in opts["sens"].split(",")):
            for seed in (1, 2, 3):
                rng = np.random.default_rng(seed)
                zl = np.asarray(st.zl) + eps * rng.standard_normal(len(st.zl)) * np.abs(np.asarray(st.zh))
                pl = [list(x) for x in st.s.plan(st.zh, np.ascontiguousarray(zl), 1e-32, 0.05)]
                log(f"eps {eps:.0e} seed {seed}: steps {steps(pl)}, largest move of a segment point {moves(own, pl):.1e}, blocks with a different count "
                    f"{sum(1 for a, b in zip(own, pl) if len(a) != len(b))}")
    if "swap" in opts:
        pts = [tuple(float(x) for x in p.split(",")) for p in opts["pts"].split(";")]
        kt = int(opts["kt"]) if "kt" in opts else None
        st2 = setup(opts["swap"], threads=threads, log=lambda m: None)
        plan2 = [list(x) for x in st2.s.get_segs()]
        log(f"other state {os.path.basename(opts['swap'])}: Delta {st2.Delta:.15f}, steps {steps(plan2)}; this state's {steps(own)}; largest move {moves(own, plan2):.1e}")
        d_own = G.Det(st, G.make_gd(st, threads, kt=kt), ell)
        d_oth = G.Det(st2, G.make_gd(st2, threads, kt=kt), ell)
        st.s.set_segs(plan2)
        d_swap = G.Det(st, G.make_gd(st, threads, kt=kt), ell)
        for p in pts:
            a, b, c = d_own(*p), d_swap(*p), d_oth(*p)
            log(f"point {p}: ln|det| this state own plan {a[0]:.12f} ({a[1]:+.9f}); this state with the other's plan {b[0]:.12f} ({b[1]:+.9f}); "
                f"the other state own plan {c[0]:.12f} ({c[1]:+.9f}); |own - swap| {abs(a[0] - b[0]):.2e}, |swap - other| {abs(b[0] - c[0]):.2e}, "
                f"phase |swap - other| {abs((b[1] - c[1] + math.pi) % (2 * math.pi) - math.pi):.2e}")
    print("exit 0", flush=True)


if __name__ == "__main__":
    main()
