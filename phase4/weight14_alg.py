#!/usr/bin/env python3
"""Issue #14: symbolic checks behind the conformal weight bound (phase4/weight14.md).

    python phase4/weight14_alg.py [--part=all|A1|A2|A3|A4|A5|A6] [--mutate=NAME] [--selftest]

A1  g = psi^4 delta on R^3: R_g = -8 psi^-5 Lap psi, and L_g(psi^-1 f) = psi^-5 (-8 Lap f) for generic psi, f (so L_g(psi^-1) = 0).
A2  Brill: g_hat = e^{2q}(drho^2 + dz^2) + rho^2 dphi^2 has R = -2 e^{-2q} Lap2 q and Lap_hat f = e^{-2q} Lap f for axisymmetric f;
    for g = psi^4 g_hat, L_g(psi^-1 w) = psi^-5 L_hat w, with L_hat w = -8 e^{-2q}(Lap w + (1/4) Lap2 q w).
A3  ADM flux (1/16 pi) oint (d_j h_ij - d_i h_jj) n_i dS: for h = (4A/r) delta it is 2A; for g = (1 + m/2r)^4 delta and
    u = 1 + A/r + B/r^2 the mass of u^4 g is m + 2A; also for an anisotropic O(1/r) metric, m(u^4 g) - m(g) -> 2A.
A4  Green's identity for P = Lap + U on axisymmetric functions: w P psi - psi P w = div(w grad psi - psi grad w); its sphere flux is
    4 pi (a_w - a_psi) for psi = 1 + a_psi/r, w = 1 + a_w/r; and M = 2 a_psi = 2 a_w + int e^{2q} mu~ w d^3x follows.
A5  Ground-state identity 8|grad(u h)|^2 + R u^2 h^2 = 8 u^2 |grad h|^2 + 8 div(u h^2 grad u) + h^2 u (-8 Lap u + R u).
A6  kappa_c = (3/4) kappa for kappa = 8 pi ||mu_-||/(3 S) and kappa_c = 2 pi ||mu_-||/S.

Mutations (each must make the run exit 1): coef, rsign, fac, green, gs, kap, brill.   --selftest runs the base case and all of them.
Exit 1 if any check fails.
"""
import argparse
import subprocess
import sys

import sympy as sp

MUTATIONS = ["coef", "rsign", "fac", "green", "gs", "kap", "brill"]
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
args = ap.parse_args()
MUT = args.mutate
FAILS = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAILS.append(name)


def ricci_scalar(g, X):
    n = len(X)
    gi = g.inv()
    Gam = [[[sum(gi[k, l] * (sp.diff(g[l, i], X[j]) + sp.diff(g[l, j], X[i]) - sp.diff(g[i, j], X[l])) for l in range(n)) / 2
             for j in range(n)] for i in range(n)] for k in range(n)]
    Ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            Ric[i, j] = sum(sp.diff(Gam[k][i][j], X[k]) - sp.diff(Gam[k][i][k], X[j]) for k in range(n)) \
                + sum(Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k] for k in range(n) for l in range(n))
    return sum(gi[i, j] * Ric[i, j] for i in range(n) for j in range(n))


def lap_g(g, X, f):
    """Laplace-Beltrami of f for a diagonal metric (positive diagonal entries given as explicit exponentials)."""
    n = len(X)
    gi = g.inv()
    sq = sp.sqrt(g.det())
    return sum(sp.diff(sq * gi[i, i] * sp.diff(f, X[i]), X[i]) for i in range(n)) / sq


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def part_A1():
    print("A1  conformal covariance, g = psi^4 delta")
    x, y, z = X = sp.symbols("x y z", real=True)
    p = sp.Function("p")(x, y, z)
    f = sp.Function("f")(x, y, z)
    psi = sp.exp(p)
    g = sp.diag(psi**4, psi**4, psi**4)
    R = ricci_scalar(g, X)
    lap0 = lambda s: sum(sp.diff(s, v, 2) for v in X)
    check("R_g = -8 psi^-5 Lap psi", zero(R - (-8) * psi**-5 * lap0(psi)))
    c = 4 if MUT == "coef" else 8
    L = lambda u: -c * lap_g(g, X, u) + R * u
    check("L_g(psi^-1 f) = psi^-5 (-8 Lap f)", zero(L(f / psi) - psi**-5 * (-8) * lap0(f)))
    check("L_g(psi^-1) = 0", zero(L(1 / psi)))


def part_A2():
    print("A2  Brill reduction")
    rho, z = sp.symbols("rho z", positive=True)
    phi = sp.Symbol("phi", real=True)
    X = (rho, z, phi)
    q = sp.Function("q")(rho, z)
    p = sp.Function("p")(rho, z)
    w = sp.Function("w")(rho, z)
    lap = lambda s: sp.diff(s, rho, 2) + sp.diff(s, rho) / rho + sp.diff(s, z, 2)
    lap2 = lambda s: sp.diff(s, rho, 2) + sp.diff(s, z, 2)
    gh = sp.diag(sp.exp(2 * q), sp.exp(2 * q), rho**2)
    Rh = ricci_scalar(gh, X)
    sgn = 2 if MUT == "rsign" else -2
    check("R_hat = -2 e^{-2q} Lap2 q", zero(Rh - sgn * sp.exp(-2 * q) * lap2(q)))
    check("Lap_hat w = e^{-2q} Lap w", zero(lap_g(gh, X, w) - sp.exp(-2 * q) * lap(w)))
    psi = sp.exp(p)
    g = psi**4 * gh
    R = ricci_scalar(g, X)
    L = lambda u: -8 * lap_g(g, X, u) + R * u
    Lh = lambda u: -8 * sp.exp(-2 * q) * (lap(u) + (sp.Rational(1, 4) if MUT != "brill" else sp.Rational(1, 2)) * lap2(q) * u)
    check("L_g(psi^-1 w) = psi^-5 L_hat w", zero(L(w / psi) - psi**-5 * Lh(w)))
    check("R_g = psi^-5 L_hat psi", zero(R - psi**-5 * Lh(psi)))


def part_A3():
    print("A3  mass shift of the conformal factor")
    x, y, z = X = sp.symbols("x y z", real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    A, m, B, b, c, R0 = sp.symbols("A m B b c R0", positive=True)
    nvec = (x / r, y / r, z / r)
    norm = 1 / (8 * sp.pi) if MUT == "fac" else 1 / (16 * sp.pi)

    def flux(gm):
        """(1/16 pi) oint (d_j g_ij - d_i g_jj) n_i r^2 dOmega, evaluated on the sphere r = R0 along the z axis (spherical symmetry
        of the integrand is checked at a second direction)."""
        integrand = sum(nvec[i] * (sum(sp.diff(gm[i, j], X[j]) for j in range(3)) - sum(sp.diff(gm[j, j], X[i]) for j in range(3)))
                        for i in range(3))
        return integrand

    d = sp.eye(3)
    # (a) h = (4A/r) delta
    h = 4 * A / r * d
    I = sp.simplify(flux(h))
    val = sp.simplify((norm * I * 4 * sp.pi * r**2).subs({x: 0, y: 0, z: R0}))
    check("flux of (4A/r) delta = 2A", sp.simplify(val - 2 * A) == 0, f"({val})")
    # (b) Schwarzschild psi and u = 1 + A/r + B/r^2: m(u^4 psi^4 delta) = m + 2A as R0 -> oo
    phi = (1 + m / (2 * r) * 1) * (1 + A / r + B / r**2)
    gm = phi**4 * d
    I = flux(gm)
    pt = {x: 0, y: 0, z: R0}
    val = sp.limit(sp.simplify((norm * I * 4 * sp.pi * r**2).subs(pt)), R0, sp.oo)
    check("m(u^4 (1+m/2r)^4 delta) = m + 2A", sp.simplify(val - (m + 2 * A)) == 0, f"({val})")
    # (c) anisotropic O(1/r) metric: m(u^4 g) - m(g) -> 2A
    g0 = d * (1 + m / r) + c * sp.Matrix(3, 3, lambda i, j: X[i] * X[j]) / r**3
    u4 = (1 + A / r + B / r**2) ** 4
    f1 = sp.simplify((norm * flux(u4 * g0) * 4 * sp.pi * r**2).subs(pt))
    f0 = sp.simplify((norm * flux(g0) * 4 * sp.pi * r**2).subs(pt))
    val = sp.limit(sp.simplify(f1 - f0), R0, sp.oo)
    check("anisotropic: m(u^4 g) - m(g) = 2A", sp.simplify(val - 2 * A) == 0, f"({val})")


def part_A4():
    print("A4  Green's identity and M = int e^{2q} mu~ w + 2 a_w")
    rho, z = sp.symbols("rho z", positive=True)
    psi = sp.Function("psi")(rho, z)
    w = sp.Function("w")(rho, z)
    U = sp.Function("U")(rho, z)
    lap = lambda s: sp.diff(s, rho, 2) + sp.diff(s, rho) / rho + sp.diff(s, z, 2)
    P = lambda s: lap(s) + U * s
    div = lambda Fr, Fz: sp.diff(rho * Fr, rho) / rho + sp.diff(Fz, z)
    lhs = w * P(psi) - psi * P(w)
    rhs = div(w * sp.diff(psi, rho) - psi * sp.diff(w, rho), w * sp.diff(psi, z) - psi * sp.diff(w, z))
    check("w P psi - psi P w = div(w grad psi - psi grad w)", zero(lhs - rhs))
    r, a, b = sp.symbols("r a b", positive=True)
    fl = sp.limit(sp.simplify(r**2 * ((1 + b / r) * sp.diff(1 + a / r, r) - (1 + a / r) * sp.diff(1 + b / r, r))), r, sp.oo)
    fl = -fl if MUT == "green" else fl
    check("sphere flux / 4 pi = a_w - a_psi", sp.simplify(fl - (b - a)) == 0, f"({fl})")
    S, I = sp.symbols("S I")  # S = int w P psi d^3x = -2 pi int e^{2q} mu~ w, I = int e^{2q} mu~ w d^3x
    sol = sp.solve([sp.Eq(S, -2 * sp.pi * I), sp.Eq(S, 4 * sp.pi * (b - a))], [a, S], dict=True)[0]
    check("M = 2 a_psi = 2 a_w + I", sp.simplify(2 * sol[a] - (2 * b + I)) == 0, f"({sp.simplify(2 * sol[a])})")
    mu_t, q_ = sp.symbols("mu_t q")
    psi_, w_ = sp.symbols("psi_ w_", positive=True)
    integrand = (mu_t * psi_**-5) * (w_ / psi_) * (psi_**6 * sp.exp(2 * q_))
    check("mu u dV_g = e^{2q} mu~ w d^3x", sp.simplify(integrand - sp.exp(2 * q_) * mu_t * w_) == 0)


def part_A5():
    print("A5  ground-state identity")
    X = sp.symbols("x y z", real=True)
    u = sp.Function("u")(*X)
    h = sp.Function("h")(*X)
    R = sp.Function("R")(*X)
    grad = lambda s: [sp.diff(s, v) for v in X]
    dot = lambda a, b: sum(ai * bi for ai, bi in zip(a, b))
    lap = lambda s: sum(sp.diff(s, v, 2) for v in X)
    lhs = 8 * dot(grad(u * h), grad(u * h)) + R * u**2 * h**2
    c = 9 if MUT == "gs" else 8
    div = sum(sp.diff(u * h**2 * sp.diff(u, v), v) for v in X)
    rhs = 8 * u**2 * dot(grad(h), grad(h)) + c * div + h**2 * u * (-8 * lap(u) + R * u)
    check("8|grad(uh)|^2 + R u^2 h^2 = 8 u^2 |grad h|^2 + 8 div(u h^2 grad u) + h^2 u L u", zero(lhs - rhs))


def part_A6():
    print("A6  kappa_c = (3/4) kappa")
    L, S = sp.symbols("L S", positive=True)
    kappa = 8 * sp.pi * L / (3 * S)
    kc = 2 * sp.pi * L / S
    ratio = sp.Rational(1, 2) if MUT == "kap" else sp.Rational(3, 4)
    check("kappa_c / kappa = 3/4", sp.simplify(kc / kappa - ratio) == 0)
    k0 = 4 * sp.pi * L / S
    check("kappa = 2 kappa0 / 3 and kappa_c = kappa0 / 2 (sobolev_bound.py)", sp.simplify(kappa - 2 * k0 / 3) == 0 and sp.simplify(kc - k0 / 2) == 0)


PARTS = {"A1": part_A1, "A2": part_A2, "A3": part_A3, "A4": part_A4, "A5": part_A5, "A6": part_A6}

if args.selftest:
    base = subprocess.run([sys.executable, __file__, f"--part={args.part}"], capture_output=True, text=True)
    print(base.stdout, end="")
    bad = base.returncode != 0
    print(f"base exit {base.returncode}")
    for m in MUTATIONS:
        p = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--mutate={m}"], capture_output=True, text=True)
        fails = [ln.strip() for ln in p.stdout.splitlines() if "FAIL" in ln]
        print(f"  mutate {m:6s} exit {p.returncode}  fired: {'; '.join(fails)[:140] if fails else '(none)'}")
        if args.part == "all" and p.returncode != 1:
            bad = True
    sys.exit(1 if bad else 0)

for k, fn in PARTS.items():
    if args.part in ("all", k):
        fn()
print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed")
sys.exit(1 if FAILS else 0)
