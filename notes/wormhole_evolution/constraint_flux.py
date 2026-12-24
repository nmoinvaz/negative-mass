#!/usr/bin/env python3
"""The null constraint of #39's double-null code read through the Misner-Sharp mass and its flux (#257). Design: constraint_flux.md.

    python3 constraint_flux.py symbolic [--mutate=sym_flux]     the identity between the flux residual and the constraint
"""
import argparse
import sys


def symbolic(mutate=None):
    """d_a M + (r^n/n) e^f r_b sum eps phi_a^2 = r^(n-1) e^f (r_b C_aa + r_a E) for any r, f, phi, with (a, b) = (+, -) and (-, +)."""
    import sympy as sp
    xp, xm, n, eps = sp.symbols("xp xm n eps")
    r, f, ph = [sp.Function(s)(xp, xm) for s in ("r", "f", "ph")]
    M = r ** (n - 1) * (1 + 2 * sp.exp(f) * r.diff(xp) * r.diff(xm)) / 2
    E = r.diff(xp, xm) + (n - 1) * (r.diff(xp) * r.diff(xm) + sp.exp(-f) / 2) / r
    sg = -1 if mutate == "sym_flux" else 1
    ok = True
    for a, b, name in ((xp, xm, "+"), (xm, xp, "-")):
        C = r.diff(a, 2) + f.diff(a) * r.diff(a) + (r / n) * eps * ph.diff(a) ** 2
        lhs = M.diff(a) + sg * (r ** n / n) * sp.exp(f) * r.diff(b) * eps * ph.diff(a) ** 2
        rhs = r ** (n - 1) * sp.exp(f) * (r.diff(b) * C + r.diff(a) * E)
        rest = sp.simplify(sp.expand(sp.powsimp(sp.expand(lhs - rhs), deep=True)))
        print(f"{'ok  ' if rest == 0 else 'FAIL'} K4{name}  lhs - rhs = {'0' if rest == 0 else 'nonzero'}")
        ok = ok and rest == 0
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["symbolic"])
    ap.add_argument("--mutate", choices=["sym_flux"])
    args = ap.parse_args()
    sys.exit(0 if symbolic(args.mutate) else 1)


if __name__ == "__main__":
    main()
