#!/usr/bin/env python3
"""#399: the order in h of G's settled mass at #387's restart members t_dep = 26 and 38 (coordinator's reading).

    python3 settled_mass_restart_order.py [--raw=<negative-mass-raw>] [--mutate=NAME]

Stored runs only: the plateau `plat1` (#41's settled mass, as #387 and #401 read it) of #387's member chained from #284's restart, grid
rays, at h = 0.01 and 0.005 (I387-mac/runs/h<h>/grid/t<k>/member.json) and at h = 0.02 and 0.0025 (I399-win/chain/h<h>/grid/t<k>).
Declared in I399-win's README before the runs:
  RUNS   each member's departure read within 0.05 of its target.
  ORDER  log2((M_2h - M_h)/(M_h - M_h/2)) from the finest three h (0.01, 0.005, 0.0025) in (1.5, 2.5) at t_dep = 26 and 38, or the
         differences shown to be roundoff scatter (below #253's 6.6e-6 at h = 0.005); the coarsest three reported.
PL: a planted M(h) = M0 + c h^2 + noise-free through order(). Mutations: swap_h (h 0.005 and 0.0025 exchanged) moves ORDER. Exit 1 on a fail.
"""
import json
import math
import os
import sys

HS = (0.02, 0.01, 0.005, 0.0025)
SCATTER = 6.6e-6


def order(m):
    a, b = m[0] - m[1], m[1] - m[2]
    return math.log2(a / b) if a * b > 0 else float("nan")


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"settled_mass_restart_order.py: raw {raw}, mutation {mut}")
    bad = []
    pl = [0.239 + 3.0 * h * h for h in (0.01, 0.005, 0.0025)]
    ok = abs(order(pl) - 2.0) < 1e-9
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted M0 + 3 h^2 at h = 0.01, 0.005, 0.0025 gives order {order(pl):.6f} (2)")
    bad += [] if ok else ["PL"]
    for k in (26, 38):
        M, E, T = {}, {}, {}
        for h in HS:
            src = "I399-win/chain" if h in (0.02, 0.0025) else "I387-mac/runs"
            d = json.load(open(os.path.join(raw, src, f"h{h:g}", "grid", f"t{k}", "member.json")))
            M[h], E[h], T[h] = d["plat1"], d["M_end"], d["t_dep"]
        if mut == "swap_h":
            M[0.005], M[0.0025] = M[0.0025], M[0.005]
        ok = all(abs(T[h] - k) <= 0.05 for h in HS)
        print(f"[{'pass' if ok else 'FAIL'}] RUNS t_dep = {k}: " + ", ".join(f"h {h:g}: t_dep {T[h]:.4f}" for h in HS))
        bad += [] if ok else [f"RUNS t{k}"]
        print(f"  plat1: " + ", ".join(f"h {h:g}: {M[h]:.10f}" for h in HS) + "; differences " + ", ".join(f"{M[HS[i]] - M[HS[i + 1]]:+.3e}" for i in range(3)))
        print(f"  M_end (reported): " + ", ".join(f"h {h:g}: {E[h]:.10f}" for h in HS))
        fine = order([M[0.01], M[0.005], M[0.0025]])
        coarse = order([M[0.02], M[0.01], M[0.005]])
        d_fine = (M[0.01] - M[0.005], M[0.005] - M[0.0025])
        scatter = all(abs(x) < SCATTER for x in d_fine)
        ok = (math.isfinite(fine) and 1.5 < fine < 2.5) or scatter
        rich = M[0.0025] + (M[0.0025] - M[0.005]) / 3.0
        print(f"[{'pass' if ok else 'FAIL'}] ORDER t_dep = {k}: finest three {fine:.3f} (bar (1.5, 2.5)); coarsest three {coarse:.3f}; "
              f"finest differences {d_fine[0]:+.2e}, {d_fine[1]:+.2e} (roundoff scatter if both below {SCATTER:g}: {scatter}); Richardson (order 2) {rich:.10f}")
        bad += [] if ok else [f"ORDER t{k}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
