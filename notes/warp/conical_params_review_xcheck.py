#!/usr/bin/env python3
"""Post hoc cross-check for #416: the reference `certificate` of conical_params.py at my eta_R (written afterwards).

conical_params_review.py (the second implementation) imports nothing from conical_params.py and conical_attraction.py.
This script does, and only after my table existed and had been compared with eta_table.csv. It is not independent evidence;
it localizes the 27 pairs where my eta_R is one lower than the reference's.

  X1 the reference certificate holds at my eta_R, for every pair
  X2 the reference certificate fails at my eta_R - 1, for every pair
  X3 the pairs where my eta_R is below the reference search's start n0 = max(3, isqrt(int(1000 (1 + f^2))) + 1) are
     exactly the pairs where my eta_R differs from the reference's (n0 is not a lower bound of the first integer, since
     the box condition uses G_b = f (1 - 3 sigma_0/2) < f)

Usage: conical_params_review_xcheck.py --mine=eta_review.csv --ref=eta_table.csv [--mutate=off1|n0-ceil]
Exit 1 if a check fails. Mutations: off1 evaluates X1 and X2 one integer lower (X1 must fail, at every pair; X2 then
reads two below and still passes); n0-ceil drops the +1 of n0 (X3 must fail)."""
import csv
import importlib.util
import math
import os
import sys
from fractions import Fraction as Fr

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
HERE = os.path.dirname(os.path.abspath(__file__))

_argv, sys.argv = sys.argv, [sys.argv[0]]
_spec = importlib.util.spec_from_file_location("conical_params", os.path.join(HERE, "conical_params.py"))
cp = importlib.util.module_from_spec(_spec)
sys.modules["conical_params"] = cp
_spec.loader.exec_module(cp)
sys.argv = _argv


def rows(path, col):
    with open(path) as fh:
        return {(r["F_inf"], r["C"]): int(r[col]) for r in csv.DictReader(fh)}


def main():
    mine = rows(OPTS["mine"], "eta_R")
    ref = rows(OPTS["ref"], "eta_R")
    assert set(mine) == set(ref), "grids differ"
    shift = 1 if MUT == "off1" else 0
    x1_bad, x2_bad = [], []
    for k, n in sorted(mine.items(), key=lambda t: (float(t[0][0]), float(t[0][1]))):
        f, C = Fr(k[0]), Fr(k[1])
        if not cp.certificate(f, C, n - shift)["ok"]:
            x1_bad.append((k, n))
        if cp.certificate(f, C, n - 1 - shift)["ok"]:
            x2_bad.append((k, n))
    diff = {k for k in mine if mine[k] != ref[k]}
    plus = 0 if MUT == "n0-ceil" else 1
    below = {k for k, n in mine.items() if n < max(3, math.isqrt(int(1000 * (1 + Fr(k[0]) ** 2))) + plus)}
    ok1, ok2, ok3 = not x1_bad, not x2_bad, below == diff
    print(f"[{'PASS' if ok1 else 'FAIL'}] X1 reference certificate holds at my eta_R: {len(mine) - len(x1_bad)} of {len(mine)} pairs; "
          f"failures {x1_bad[:4]}")
    print(f"[{'PASS' if ok2 else 'FAIL'}] X2 reference certificate fails at my eta_R - 1: {len(mine) - len(x2_bad)} of {len(mine)} pairs; "
          f"failures {x2_bad[:4]}")
    detail = sorted((k, mine[k], ref[k]) for k in diff)
    print(f"[{'PASS' if ok3 else 'FAIL'}] X3 pairs with my eta_R below the reference search start n0 = {len(below)}; pairs where my eta_R differs "
          f"from the reference's = {len(diff)}; equal sets: {below == diff}")
    byf = {}
    for (F, C), m, r in detail:
        byf.setdefault(F, []).append((C, m, r))
    for F, v in byf.items():
        print(f"  F_inf {F}: {len(v)} pairs, C from {min(int(c) for c, _, _ in v)} to {max(int(c) for c, _, _ in v)}, "
              f"mine {sorted({m for _, m, _ in v})}, reference {sorted({r for _, _, r in v})}, "
              f"n0 = {max(3, math.isqrt(int(1000 * (1 + Fr(F) ** 2))) + plus)}, "
              f"sqrt(1000(1 + f^2)) = {float(math.sqrt(1000 * (1 + float(F) ** 2))):.4f}")
    for name, t in (("mine", mine), ("reference", ref)):
        mx = max(t, key=t.get)
        print(f"info {name}: eta_R <= 200 for {sum(v <= 200 for v in t.values())}, <= 1000 for {sum(v <= 1000 for v in t.values())} of "
              f"{len(t)}; max {t[mx]} at F_inf {mx[0]}, C {mx[1]}")
    for name, t in (("mine", mine), ("reference", ref)):
        t0 = {Fr(k[0]): v for k, v in t.items() if Fr(k[1]) == 0}
        fl = sorted(t0)
        eq = [f for f in fl if t0[f] == math.isqrt(math.ceil(1000 * (1 + f * f)) - 1) + 1]   # smallest n with n^2 >= 1000 (1 + f^2)
        print(f"info {name}: eta_R at C = 0 equals ceil(sqrt(1000 (1 + F^2))) for {len(eq)} of {len(fl)} F_inf; unequal at "
              f"{[float(f) for f in fl if f not in eq]}")
    bad = [n for n, ok in (("X1", ok1), ("X2", ok2), ("X3", ok3)) if not ok]
    print(f"checks: {3 - len(bad)} passed, {len(bad)} failed {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
