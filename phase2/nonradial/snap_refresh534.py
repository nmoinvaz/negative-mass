#!/usr/bin/env python3
"""#534: re-solve the α₀ = 1.10 and 1.30 snapshots at tighter solve_bvp tolerances and compare ω, M with #529's own static-star solver.

    python3 snap_refresh534.py [--mutate=ref]

Criteria (declared 2026-12-03, before any run):
- R1: at tol 1e-10 (compact_polar.make_star, which re-solves from the stored tol-1e-8 snapshot), M is within 1e-9 of #529's own value at
  both stars (#529: 1.10 M -0.9503982480637, ω 0.4312526775443; 1.30 M -6.501539941048, ω 0.4328271210967), and ω within 1e-9.
- R2, a tolerance ladder at tol 1e-8, 1e-9, 1e-10, 1e-11: declared prediction, if the stored solve's tolerance sets #529's M gap,
  |M(tol) - M_529| is at least 1e-8 at tol 1e-8 and at most 1e-9 at tol 1e-10 and 1e-11, at both stars. Reported as met or missed.
- Mutation `ref`: compares R1 against #529's M plus 1e-8 and must fail.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar as CP           # noqa: E402
sys.argv = argv

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
REF = {"1.1000": (0.4312526775443, -0.9503982480637), "1.3000": (0.4328271210967, -6.501539941048)}
ok, pred = True, True
for a0, (w529, M529) in REF.items():
    Mref = M529 + (1e-8 if MUT == "ref" else 0.0)
    for tol in (1e-8, 1e-9, 1e-10, 1e-11):
        st, ac = CP.make_star("a" + a0, tol)
        dM, dw = st.M - Mref, st.w - w529
        print(f"alpha {a0} tol {tol:g}: nodes {st.nmesh}, w {st.w:.13f} (minus #529 {dw:+.2e}), M {st.M:.13f} (minus #529 {dM:+.2e})", flush=True)
        if tol == 1e-10:
            good = abs(dM) <= 1e-9 and abs(dw) <= 1e-9
            ok &= good
            print(f"R1 {'PASS' if good else 'FAIL'}: alpha {a0} at tol 1e-10: |dM| {abs(dM):.2e}, |dw| {abs(dw):.2e} (bar 1e-9)")
        if tol == 1e-8:
            pred &= abs(dM) >= 1e-8
        if tol in (1e-10, 1e-11):
            pred &= abs(dM) <= 1e-9
print(f"R2 (prediction) {'MET' if pred else 'MISSED'}: |M(tol) - M_529| >= 1e-8 at tol 1e-8 and <= 1e-9 at tol 1e-10, 1e-11, both stars")
print(f"snap_refresh534: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
sys.exit(0 if ok else 1)
