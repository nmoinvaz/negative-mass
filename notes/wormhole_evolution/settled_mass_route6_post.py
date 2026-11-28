#!/usr/bin/env python3
"""Post hoc description for #342 (gates nothing; written after the record): where the new route Z sits in the design of each frozen predictor, and how close it is to the stored route Y.

usage: python3 settled_mass_route6_post.py [RAWDIR]      (RAWDIR defaults to ~/Source/negative-mass-raw/I342-mac; stored runs only)
Leverage L = a^T (A^T A)^-1 a with a = (gamma_1, gamma_1^2, rdot_th) of the member in the design A of the predictor's own fit members: V3's fourteen at eps = 1e-2 (B = 0's offsets subtracted),
the 24, the 23 (REF reading at eps = 1e-3) and the fifteen. For a member that is in a fit's set the value is its hat-matrix diagonal."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
raw = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Source/negative-mass-raw/I342-mac")
sys.argv = ["x"]
import settled_mass_route6 as s6          # noqa: E402

bl, E, r = s6.bl, s6.E, s6.r
fz = json.load(open(s6.FROZEN))
rt = fz["route"]
names = s6.NEWNAMES
for nm, B in zip(names, rt["B"]):
    for h in s6.H2:
        E._E[(nm, h)] = r.load_point(os.path.join(raw, "runs"), (B, rt["xc"], rt["w"]), h)
bl.seed_x()
ynames = s6.stored_Y()
held = E.THREE + bl.XN + ynames + names
P1 = {n: E.read(n, s6.EPS_A) for n in held}
P2 = {n: E.read(n, s6.EPS_B) for n in held}
_, _, dr, dv = s6.v3_offsets()
Pv = bl.apply_offsets(P2, dr, dv)


def lev_in(fit_names, P, probe):
    A = E.design(bl.arr(P, fit_names, "g1"), bl.arr(P, fit_names, "rdot"), "P3")
    G = np.linalg.inv(A.T @ A)
    a = E.design(bl.arr(P, probe, "g1"), bl.arr(P, probe, "rdot"), "P3")
    return np.einsum("ij,jk,ik->i", a, G, a)


Ptr1 = {n: E.read(n, s6.EPS_A) for n in fz["triples"]["ALL24"]["fit"]}
Pv_tr = bl.apply_offsets({n: E.read(n, s6.EPS_B) for n in fz["v3"]["train"]}, dr, dv)
designs = {"V3 (14, eps 1e-2)": (fz["v3"]["train"], {**Pv_tr, **Pv}), "ALL24 (24, eps 1e-3)": (fz["triples"]["ALL24"]["fit"], {**Ptr1, **P1}),
           "ALL23 (23, eps 1e-3)": (fz["triples"]["ALL23"]["fit"], {**Ptr1, **P1}), "P15 (15, eps 1e-3)": (fz["triples"]["P15"]["fit"], {**Ptr1, **P1})}
print("leverage of each held-out member in the design of each predictor's own fit set (members that are in the set are in-sample: the hat-matrix diagonal)")
print("member  " + "  ".join(f"{k:>22s}" for k in designs))
rows = {k: lev_in(fit, P, held) for k, (fit, P) in designs.items()}
for i, n in enumerate(held):
    print(f"{n:6s}  " + "  ".join(f"{rows[k][i]:22.3f}" for k in designs))
print("\nZ against Y at the same target (V3's coordinates: gamma_1, rdot_th' at eps = 1e-2; REF's rdot_th at eps = 1e-3; r_th at eps = 1e-3)")
print("pair    d gamma_1/gamma_1   d rdot_th' (1e-2)   d rdot_th (1e-3)   d r_th (1e-3)")
for z, y in zip(names, ynames):
    print(f"{z}-{y}  {P2[z]['g1'] / P2[y]['g1'] - 1:+.4f}            {Pv[z]['rdot'] - Pv[y]['rdot']:+.3e}         {P1[z]['rdot'] - P1[y]['rdot']:+.3e}        {P1[z]['rth'] - P1[y]['rth']:+.4f}")
