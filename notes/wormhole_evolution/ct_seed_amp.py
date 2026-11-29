#!/usr/bin/env python3
"""#453: the A dependence of the D = 5 normal pulse's truncation seed (coordinator's reading of I453-win with #231's I231-dh610).

    python3 ct_seed_amp.py [--raw=<negative-mass-raw>] [--mutate=NAME]

Stored runs only. Uses #231's `ct_convergence` functions unchanged (load_sweep, interp_event at tol 1e-2, limit4, seed_rows, seed_W).
Declared in I453-win's README before the runs:
  RUNS  every job rc 0 with an event at tol 1e-2 at each m (read here as: every stored run has an interpolated event).
  LIN   t_inf(A) = limit4 over m = 1 ... 4 is linear in ln A over A = 0.025, 0.05, 0.1, 0.2: residual of the least-squares line below 1e-3.
  SEED  #231's additive-seed model predicts the shift t_inf - t_ev(h) within 30 % at every h with a static run, at each A.
Mutation lnA_sq (t_inf against (ln A)^2): LIN fails. Exit 1 when a check fails.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import ct_convergence as ct                               # noqa: E402
sys.argv = sys_argv


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def main():
    o = opts(sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    tr = ct.CRIT["tol_ref"]
    print(f"ct_seed_amp.py: raw {raw}, tol {tr:g}, mutation {mut}")
    bad = []
    src = {0.025: os.path.join(raw, "I453-win", "runs", "A0.025"), 0.05: os.path.join(raw, "I231-dh610", "runs"),
           0.1: os.path.join(raw, "I453-win", "runs", "A0.1"), 0.2: os.path.join(raw, "I453-win", "runs", "A0.2")}
    ms = (0, 1, 2, 3, 4)
    T, Tinf = {}, {}
    for A, d in src.items():
        T[A] = {}
        for m in ms:
            p = os.path.join(d, f"ct_normal_m{m}.npz")
            ie = ct.interp_event(ct.load_sweep(p)[0] if isinstance(ct.load_sweep(p), tuple) else ct.load_sweep(p), tr) if os.path.exists(p) else None
            T[A][m] = ie["t"] if ie else float("nan")
        ok = all(math.isfinite(T[A][m]) for m in ms)
        hs = [ct.H0 / 2 ** m for m in (1, 2, 3, 4)]
        Tinf[A] = ct.limit4(hs, [T[A][m] for m in (1, 2, 3, 4)])
        print(f"[{'pass' if ok else 'FAIL'}] RUNS A = {A:g}: interpolated event at m = 0..4: {', '.join(f'{T[A][m]:.6f}' for m in ms)}; t_inf (limit4, m = 1..4) {Tinf[A]:.6f}")
        bad += [] if ok else [f"RUNS A{A:g}"]
    As = sorted(Tinf)
    x = np.array([math.log(A) for A in As]) if mut != "lnA_sq" else np.array([math.log(A) ** 2 for A in As])
    y = np.array([Tinf[A] for A in As])
    c = np.polyfit(x, y, 1)
    res = float(np.max(np.abs(np.polyval(c, x) - y)))
    ok = res < 1e-3
    print(f"[{'pass' if ok else 'FAIL'}] LIN: t_inf against ln A: slope {c[0]:+.6f} (so q/W = {-c[0]:.6f}, q = {-c[0] * ct.W_D5:.4f} with W = {ct.W_D5}), intercept {c[1]:.6f}; max residual {res:.2e} (bar 1e-3)")
    bad += [] if ok else ["LIN"]
    st = os.path.join(raw, "I231-dh610", "runs")
    t_dep = {}
    for m in ms:
        p = os.path.join(st, f"ct_static_m{m}.npz")
        if os.path.exists(p):
            sw = ct.load_sweep(p)
            ie = ct.interp_event(sw[0] if isinstance(sw, tuple) else sw, tr)
            if ie:
                t_dep[m] = ie["t"]
    print(f"  static run (A = 0, #231): t_dep at m = {sorted(t_dep)}: {', '.join(f'{t_dep[m]:.5f}' for m in sorted(t_dep))}")
    for A in As:
        rows = ct.seed_rows(T[A], t_dep, Tinf[A], ct.seed_W())
        worst = max(er for _, _, _, er in rows)
        ok = worst <= 0.30
        print(f"[{'pass' if ok else 'FAIL'}] SEED A = {A:g}: " + "; ".join(f"m {m}: observed {so:.5f}, predicted {sp:.5f}, rel {er:.3f}" for m, so, sp, er in rows) + f" (worst {worst:.3f}, bar 0.30)")
        bad += [] if ok else [f"SEED A{A:g}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
