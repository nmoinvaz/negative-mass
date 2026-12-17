#!/usr/bin/env python3
"""Issue #14 Stage 2: harmonic spinors on Berger spheres and the conformal blow-up (phase4/weight14.md section 9).

    python phase4/weight14_berger.py [--part=all|B0|B1|B2|B3|B4|B5|B6|B7] [--mutate=NAME] [--selftest]

Metric g = sum a_k^2 theta_k on SU(2), theta_k dual to left-invariant e_k with [e_j, e_k] = 2 eps_jkl e_l, so a = (1,1,1) is the
unit round S^3. Orthonormal frame f_k = e_k / a_k. Dirac operator D = sum c(f_k) nabla_{f_k}, c(f_k) = -i sigma_k.
On the Peter-Weyl sector V_j (e_k acts as -2i L_k, L_k the spin-j matrices), D = -W_j with
W_j(a) = sum_k (2/a_k) sigma_k (x) L_k + nu, nu = (a1^2 + a2^2 + a3^2) / (2 a1 a2 a3); each eigenvalue has multiplicity 2j + 1.

B0  planted: a = (1,1,1), j = 1/2 .. 6: the spectrum is +-(k + 3/2) with multiplicity (k+1)(k+2) (exact charpoly for j <= 3).
B1  nu and R from a Koszul spin connection that uses no representation matrices.
B2  the j = 1/2 block against Fang-Levitin-Vassiliev (6.8)-(6.11), identically in a.
B3  Lichnerowicz D^2 >= R/4 where R > 0 on a = (1,1,T).
B4  kernel of W_j(1,1,T): the walls T^2 = 8c^2 + sqrt(64c^4 + (4m+2)^2), the first at T = 4, and the nullity there.
B5  conformal covariance D^(phi^-2 psi) = phi^-4 D psi (n = 3), from the Koszul connection of the frame phi^-2 f_k.
B6  L^2 integrability of the blown-up spinor on the AF end and at the pole.
B7  radial planted potential: Q > 0 on C_c^infty with a ground state in H^1 and no regular u -> 1.

Mutations (each must make the run exit 1): nu, sign, koszul, wall, mult, conf, decay, crit.   --selftest runs the base case and all.
Exit 1 if any check fails.
"""
import argparse
import itertools
import subprocess
import sys

import numpy as np
import sympy as sp

MUTATIONS = ["nu", "sign", "koszul", "wall", "mult", "conf", "decay", "crit"]
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
args = ap.parse_args()
MUT = args.mutate
FAILS = []
TOL = 1e-9


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAILS.append(name)


def eps(j, k, l):
    return sp.LeviCivita(j, k, l)


# ---------------------------------------------------------------- representation side (exact and numeric)
PAULI = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]


def spin_matrices(j):
    """Exact spin-j matrices L1, L2, L3 in the basis m = j, j-1, ..., -j."""
    n = int(2 * j + 1)
    ms = [j - i for i in range(n)]
    Lz = sp.diag(*ms)
    Lp = sp.zeros(n, n)
    for i in range(1, n):
        m = ms[i]
        Lp[i - 1, i] = sp.sqrt(j * (j + 1) - m * (m + 1))
    Lm = Lp.T
    return [(Lp + Lm) / 2, (Lp - Lm) / (2 * sp.I), Lz], ms


def nu_of(a):
    v = (a[0] ** 2 + a[1] ** 2 + a[2] ** 2) / (2 * a[0] * a[1] * a[2])
    return v * (sp.Rational(11, 10) if MUT == "nu" else 1)


def W_exact(j, a):
    L, _ = spin_matrices(j)
    n = L[0].shape[0]
    W = sp.zeros(2 * n, 2 * n)
    for k in range(3):
        coef = 2 / a[k]
        if MUT == "sign" and k == 0:
            coef = -coef
        W += coef * sp.kronecker_product(PAULI[k], L[k])
    return W + nu_of(a) * sp.eye(2 * n)


PAULI_NP = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], dtype=complex)]


def spin_np(j):
    n = int(round(2 * j + 1))
    ms = float(j) - np.arange(n)
    Lp = np.zeros((n, n), dtype=complex)
    for i in range(1, n):
        Lp[i - 1, i] = np.sqrt(float(j) * (float(j) + 1) - ms[i] * (ms[i] + 1))
    Lm = Lp.T.copy()
    return [(Lp + Lm) / 2, (Lp - Lm) / 2j, np.diag(ms).astype(complex)]


def W_numeric(j, a):
    a = [float(x) for x in a]
    L = spin_np(j)
    n = L[0].shape[0]
    nu = (a[0] ** 2 + a[1] ** 2 + a[2] ** 2) / (2 * a[0] * a[1] * a[2]) * (1.1 if MUT == "nu" else 1)
    W = nu * np.eye(2 * n, dtype=complex)
    for k in range(3):
        coef = 2 / a[k] * (-1 if (MUT == "sign" and k == 0) else 1)
        W += coef * np.kron(PAULI_NP[k], L[k])
    return W


def mult(j):
    return int(2 * j) if MUT == "mult" else int(2 * j + 1)


def halves(jmax):
    return [sp.Rational(i, 2) for i in range(0, int(2 * jmax) + 1)]


# ---------------------------------------------------------------- Koszul side (no representation matrices)
def structure(a):
    """C[j][k][l]: [f_j, f_k] = sum_l C f_l for the orthonormal frame f = e/a."""
    return [[[2 * eps(j, k, l) * a[l] / (a[j] * a[k]) for l in range(3)] for k in range(3)] for j in range(3)]


def koszul(C):
    """Gamma[j][k][l] = <nabla_{f_j} f_k, f_l> = (C_jk^l - C_kl^j + C_lj^k) / 2 (third term dropped by the 'koszul' mutation)."""
    third = 0 if MUT == "koszul" else 1
    return [[[(C[j][k][l] - C[k][l][j] + third * C[l][j][k]) / 2 for l in range(3)] for k in range(3)] for j in range(3)]


def zero_order(G):
    """(i/4) sum Gamma_jkl sigma_j sigma_k sigma_l, the zeroth-order part of D."""
    Z = sp.zeros(2, 2)
    for j, k, l in itertools.product(range(3), repeat=3):
        if G[j][k][l] != 0:
            Z += sp.I / 4 * G[j][k][l] * PAULI[j] * PAULI[k] * PAULI[l]
    return Z.applyfunc(sp.simplify)


def scalar_curvature(G, C):
    """R = sum_{j != k} <R(f_j, f_k) f_k, f_j>, R(X,Y)Z = nabla_X nabla_Y Z - nabla_Y nabla_X Z - nabla_[X,Y] Z, constant coefficients."""
    def nab(j, v):  # nabla_{f_j} of the constant-coefficient field sum v_l f_l
        return [sum(v[k] * G[j][k][l] for k in range(3)) for l in range(3)]

    def unit(k):
        return [1 if i == k else 0 for i in range(3)]

    R = 0
    for j, k in itertools.permutations(range(3), 2):
        t1 = nab(j, nab(k, unit(k)))
        t2 = nab(k, nab(j, unit(k)))
        br = [C[j][k][l] for l in range(3)]
        t3 = [sum(br[m] * nab(m, unit(k))[l] for m in range(3)) for l in range(3)]
        R += t1[j] - t2[j] - t3[j]
    return sp.simplify(R)


a1, a2, a3, T = sp.symbols("a1 a2 a3 T", positive=True)


def part_B0():
    print("B0 planted: unit round S^3 spectrum from W_j(1,1,1)")
    a = (sp.Integer(1),) * 3
    lam = sp.symbols("lam")
    ok_poly = True
    for j in halves(3):
        W = W_exact(j, a)
        p = sp.factor((W - lam * sp.eye(W.shape[0])).det(method="berkowitz"))
        n = int(2 * j + 1)
        # expected: nu + 2j on J = j + 1/2 (dimension 2j + 2), nu - 2j - 2 on J = j - 1/2 (dimension 2j)
        nu0 = sp.Rational(3, 2)
        expect = (nu0 + 2 * j - lam) ** int(2 * j + 2) * (nu0 - 2 * j - 2 - lam) ** int(2 * j)
        ok_poly &= sp.expand(p - expect) == 0
    check("exact characteristic polynomials, j = 1/2 .. 3", ok_poly)
    counts = {}
    stray = 0
    for j in halves(6):
        ev = np.linalg.eigvalsh(W_numeric(j, (1, 1, 1)))
        for e in ev:
            k = abs(e) - 1.5
            if abs(k - round(k)) > TOL or round(k) < 0:
                stray += 1
                continue
            key = (int(round(k)), 1 if e > 0 else -1)
            counts[key] = counts.get(key, 0) + mult(j)
    check("every eigenvalue is +-(k + 3/2), k >= 0 integer", stray == 0, f"(stray {stray})")
    bad = [(k, s, counts.get((k, s), 0)) for k in range(11) for s in (1, -1) if counts.get((k, s), 0) != (k + 1) * (k + 2)]
    check("multiplicity (k+1)(k+2) of +-(k+3/2) for k <= 10", not bad, f"(mismatch {bad[:3]})")


def part_B1():
    print("B1 nu and R from the Koszul spin connection")
    a = (a1, a2, a3)
    C = structure(a)
    G = koszul(C)
    Z = zero_order(G)
    nu = (a1**2 + a2**2 + a3**2) / (2 * a1 * a2 * a3)
    nu_ref = nu * (sp.Rational(11, 10) if MUT == "nu" else 1)
    check("zeroth-order term of D is -nu I, identically in a", sp.simplify(Z + nu_ref * sp.eye(2)) == sp.zeros(2, 2),
          f"(Z[0,0] = {sp.simplify(Z[0, 0])})")
    R = scalar_curvature(G, C)
    Rref = 2 * (2 * (a1**2 * a2**2 + a2**2 * a3**2 + a3**2 * a1**2) - (a1**4 + a2**4 + a3**4)) / (a1 * a2 * a3) ** 2
    check("R = 2(2 sum a_i^2 a_j^2 - sum a_i^4) / (a1 a2 a3)^2", sp.simplify(R - Rref) == 0, f"(R = {sp.factor(R)})")
    check("R(1,1,1) = 6", sp.simplify(R.subs({a1: 1, a2: 1, a3: 1})) == 6)
    check("R(1,1,T) = 8 - 2 T^2", sp.simplify(R.subs({a1: 1, a2: 1, a3: T}) - (8 - 2 * T**2)) == 0)


def part_B2():
    print("B2 j = 1/2 block against Fang-Levitin-Vassiliev (6.8)-(6.11)")
    a = (a1, a2, a3)
    lam = sp.symbols("lam")
    W = W_exact(sp.Rational(1, 2), a)
    p = (W - lam * sp.eye(4)).det(method="berkowitz")
    nu = nu_of(a)
    roots = [nu - 1 / a1 - 1 / a2 - 1 / a3, nu - 1 / a1 + 1 / a2 + 1 / a3, nu + 1 / a1 - 1 / a2 + 1 / a3, nu + 1 / a1 + 1 / a2 - 1 / a3]
    expect = sp.prod([(lam - r) for r in roots])
    check("charpoly of the 4 x 4 block = prod (lam - FLV root), identically in a", sp.simplify(sp.expand(p - expect)) == 0)
    # added after the criteria of 9.3 were written: the j = 1/2 zero as a closed form in a
    z = sp.simplify(nu - 1 / a1 - 1 / a2 - 1 / a3 - ((a3 - a1 - a2) ** 2 - 4 * a1 * a2) / (2 * a1 * a2 * a3))
    t4 = sp.simplify((nu - 1 / a1 - 1 / a2 - 1 / a3).subs({a1: 1, a2: 1, a3: 4}))
    sols = sp.solve(sp.Eq((nu - 1 / a1 - 1 / a2 - 1 / a3).subs({a1: 1, a2: 1, a3: T}), 0), T)
    check("nu - sum 1/a_k = ((a3-a1-a2)^2 - 4 a1 a2) / (2 a1 a2 a3), zero at (1,1,4), and T = 4 the only positive zero for (1,1,T)",
          z == 0 and t4 == 0 and sols == [4], f"(identity residual {z}, value at (1,1,4) {t4}, roots {sols})")


def part_B3():
    print("B3 Lichnerowicz D^2 >= R/4 on a = (1,1,T), T in (0.2, 1.99)")
    worst = 1e9
    for t in np.linspace(0.2, 1.99, 60):
        R = 8 - 2 * t * t
        for j in halves(6):
            ev = np.linalg.eigvalsh(W_numeric(j, (1, 1, t)))
            worst = min(worst, float(np.min(ev**2)) - R / 4)
    check("min over (T, j, eigenvalue) of lambda^2 - R/4 >= -1e-12", worst >= -1e-12, f"(min {worst:.4g})")


def wall_T(j, m):
    c2 = (j - m) * (j + m + 1)
    off = (4 * m + 1) if MUT == "wall" else (4 * m + 2)
    return sp.sqrt(8 * c2 + sp.sqrt(64 * c2**2 + off**2))


def part_B4():
    print("B4 kernel of W_j(1,1,T)")
    Ts = sp.symbols("Ts", positive=True)
    walls = []
    bad_a = []
    inv_bad = 0
    for j in halves(6):
        n = int(2 * j + 1)
        W = W_exact(j, (1, 1, Ts))
        ms = [j - i for i in range(n)]
        for m in [-j + i for i in range(n - 1)]:  # m = -j .. j-1
            iu = 2 * 0 * n + ms.index(m)  # (up, m): sigma index 0 is up, kron(PAULI, L) puts sigma on the outside
            idn = n + ms.index(m + 1)  # (down, m + 1)
            cols = [iu, idn]
            for col in cols:  # the pair is invariant: no other rows are hit
                for row in range(2 * n):
                    if row not in cols and sp.simplify(W[row, col]) != 0:
                        inv_bad += 1
            blk = W.extract(cols, cols)
            num = sp.numer(sp.together(blk.det()))
            P = sp.Poly(sp.expand(num), Ts)
            pos = sorted(complex(r).real for r in P.nroots(n=30) if abs(complex(r).imag) < 1e-12 and complex(r).real > 1e-9)
            ref = float(wall_T(j, m))
            walls.append((ref, j, m))
            if len(pos) != 1 or abs(pos[0] - ref) > 1e-9:
                bad_a.append((j, m, pos, ref))
    check("the (up, m), (down, m+1) pair is W-invariant", inv_bad == 0)
    check("(a) block determinant vanishes only at T^2 = 8c^2 + sqrt(64c^4 + (4m+2)^2), one positive root, j <= 6", not bad_a, f"(bad {bad_a[:2]})")
    walls.sort()
    first = walls[0]
    print('     six smallest walls (T, j, m): ' + '; '.join(f'{w[0]:.6f}, {w[1]}, {w[2]}' for w in walls[:6]) + f' ({len(walls)} walls, j <= 6)')
    ties = [w for w in walls if abs(w[0] - 4) < 1e-9]
    check("(b) smallest wall is T = 4, reached only at (j, m) = (1/2, -1/2)",
          abs(first[0] - 4) < 1e-9 and len(ties) == 1 and ties[0][1:] == (sp.Rational(1, 2), -sp.Rational(1, 2)), f"(first {first}, ties {len(ties)})")
    c2s = [(w[1] - w[2]) * (w[1] + w[2] + 1) for w in walls]
    check("(b) c^2 = (j-m)(j+m+1) >= 1 and T^2 >= 16 c^2 >= 16 at every (j, m), j <= 6",
          all(c >= 1 for c in c2s) and all(w[0] ** 2 >= 16 * float(c) - 1e-9 for w, c in zip(walls, c2s)) and all(w[0] ** 2 >= 16 - 1e-9 for w in walls))
    worst = 0.0
    for T0, j0, m0 in walls:
        ev = np.linalg.eigvalsh(W_numeric(j0, (1, 1, T0)))
        worst = max(worst, float(np.min(np.abs(ev))))
    check("(c) full matrix has an eigenvalue below 1e-9 at every wall", worst < 1e-9, f"(largest smallest-|lambda| over {len(walls)} walls {worst:.3g})")
    nul = {}
    for t in (3.99, 4.0, 4.01):
        tot = 0
        for j in halves(6):
            ev = np.linalg.eigvalsh(W_numeric(j, (1, 1, t)))
            tot += mult(j) * int(np.sum(np.abs(ev) < 1e-9))
        nul[t] = tot
    check("(d) nullity (with multiplicity 2j+1) is 2 at T = 4 and 0 at 3.99 and 4.01", nul[4.0] == 2 and nul[3.99] == 0 and nul[4.01] == 0, f"({nul})")
    low = 1e9
    for t in np.linspace(0.2, 3.99, 80):
        for j in halves(6):
            ev = np.linalg.eigvalsh(W_numeric(j, (1, 1, t)))
            low = min(low, float(np.min(np.abs(ev))))
    check("(e) min |lambda| > 1e-3 on 80 values of T in (0.2, 3.99), j <= 6", low > 1e-3, f"(min {low:.4g})")
    W4 = np.array(W_exact(sp.Rational(1, 2), (1, 1, 4)).tolist(), dtype=complex)
    w, v = np.linalg.eigh(W4)
    k = int(np.argmin(np.abs(w)))
    print(f"     j = 1/2, T = 4: eigenvalues {np.round(w, 12)}; kernel vector in the basis (up,+1/2), (up,-1/2), (down,+1/2), (down,-1/2): {np.round(v[:, k], 6)}")


def part_B5():
    print("B5 conformal covariance of D in n = 3: D^(phi^-2 psi) = phi^-4 D psi")
    a = (sp.Integer(1), sp.Integer(1), T)
    C = structure(a)
    G = koszul(C)
    phi = sp.symbols("phi", positive=True)
    p = sp.symbols("p0:3")  # f_k(phi)
    psi = sp.symbols("psi0:2")
    dpsi = [[sp.Symbol(f"d{k}_{b}") for b in range(2)] for k in range(3)]  # f_k(psi_b)
    w_conf = 1 if MUT == "conf" else 2
    # base operator on psi
    Z = zero_order(G)
    Dpsi = sp.zeros(2, 1)
    for k in range(3):
        Dpsi += -sp.I * PAULI[k] * sp.Matrix([dpsi[k][0], dpsi[k][1]])
    Dpsi += Z * sp.Matrix(psi)
    # conformal frame fhat_k = phi^-2 f_k: [fhat_j, fhat_k] = sum_l Chat f_hat_l
    fphi_m2 = [-2 * phi**-3 * p[k] for k in range(3)]  # f_k(phi^-2)
    Chat = [[[phi**-2 * C[j][k][l] + fphi_m2[j] * (1 if k == l else 0) - fphi_m2[k] * (1 if j == l else 0) for l in range(3)] for k in range(3)] for j in range(3)]
    Gh = koszul(Chat)
    Zh = sp.zeros(2, 2)
    for j, k, l in itertools.product(range(3), repeat=3):
        Zh += sp.I / 4 * Gh[j][k][l] * PAULI[j] * PAULI[k] * PAULI[l]
    psih = [phi**-w_conf * psi[b] for b in range(2)]
    dpsih = [[phi**-2 * (phi**-w_conf * dpsi[k][b] - w_conf * phi ** (-w_conf - 1) * p[k] * psi[b]) for b in range(2)] for k in range(3)]  # fhat_k(psih_b)
    Dh = sp.zeros(2, 1)
    for k in range(3):
        Dh += -sp.I * PAULI[k] * sp.Matrix([dpsih[k][0], dpsih[k][1]])
    Dh += Zh * sp.Matrix(psih)
    diff = (Dh - phi**-4 * Dpsi).applyfunc(sp.simplify)
    check("D^(phi^-2 psi) - phi^-4 D psi = 0 (Berger structure constants, phi arbitrary)", diff == sp.zeros(2, 1), f"(residual {diff.T})" if diff != sp.zeros(2, 1) else "")


def part_B6():
    print("B6 L^2 integrability of the blown-up harmonic spinor")
    r, rho = sp.symbols("r rho", positive=True)
    p_end = sp.Rational(1, 2) if MUT == "decay" else 2
    end = sp.integrate(r ** (2 - 2 * p_end), (r, 1, sp.oo))
    pole = sp.integrate(rho**-2 * rho**2, (rho, 0, 1))
    check("end: |psi_hat| ~ r^-2 gives int_1^oo r^-4 r^2 dr finite", end.is_finite, f"(= {end})")
    check("pole: G^2 |psi|^2 dV with G = 1/rho gives int_0^1 rho^-2 rho^2 d rho = 1", pole == 1 and end.is_finite, f"(= {pole})")
    check("inversion r = 1/rho maps the end integral to the pole integral", sp.simplify(sp.integrate(r**-2, (r, 1, sp.oo)) - pole) == 0)


def part_B7():
    print("B7 radial planted potential: Q > 0 on C_c^infty, ground state in H^1, no regular u -> 1")
    r = sp.symbols("r", positive=True)
    c = 20 if MUT == "crit" else 24
    w = (1 + r**2) ** sp.Rational(-1, 2)
    Rc = -c * (1 + r**2) ** -2
    lap = lambda f: sp.diff(r**2 * sp.diff(f, r), r) / r**2
    L = lambda f: -8 * lap(f) + Rc * f
    check("(a) L w = 0", sp.simplify(L(w)) == 0, f"(L w = {sp.simplify(L(w))})")
    I32 = sp.integrate(sp.Abs(Rc) ** sp.Rational(3, 2) * r**2, (r, 0, sp.oo))
    check("(b) R_c in L^{3/2}(R^3)", I32.is_finite, f"(int |R|^(3/2) r^2 dr = {sp.simplify(I32)})")
    h = sp.Function("h")(r)
    res = 8 * sp.diff(w * h, r) ** 2 + Rc * w**2 * h**2 - 8 * w**2 * sp.diff(h, r) ** 2 - 8 * sp.diff(r**2 * w * h**2 * sp.diff(w, r), r) / r**2 - h**2 * w * L(w)
    check("(c) ground-state identity 8|grad(wh)|^2 + R (wh)^2 = 8 w^2 |grad h|^2 + 8 div(w h^2 grad w) + h^2 w L w", sp.simplify(res) == 0)
    Qw = sp.integrate(8 * sp.diff(w, r) ** 2 * r**2 + Rc * w**2 * r**2, (r, 0, sp.oo))
    gw = sp.integrate(sp.diff(w, r) ** 2 * r**2, (r, 0, sp.oo))
    check("(d) w in H^1 (int |w'|^2 r^2 dr finite) and Q(w) = 0", gw.is_finite and sp.simplify(Qw) == 0, f"(Q(w) = {sp.simplify(Qw)}, int|w'|^2 = {gw})")
    y2 = w * (r - 1 / r)
    wr = sp.simplify(w * sp.diff(y2, r) - sp.diff(w, r) * y2)
    ok_e = (sp.simplify(L(y2)) == 0 and sp.limit(y2, r, sp.oo) == 1 and sp.limit(y2, r, 0, "+") == -sp.oo and sp.simplify(wr - r**-2) == 0
            and sp.limit(w, r, sp.oo) == 0)
    check("(e) y2 = w (r - 1/r): L y2 = 0, y2 -> 1 at oo, y2 -> -oo at 0, Wronskian 1/r^2, and w -> 0 at oo", ok_e,
          f"(L y2 = {sp.simplify(L(y2))})")


PARTS = {"B0": part_B0, "B1": part_B1, "B2": part_B2, "B3": part_B3, "B4": part_B4, "B5": part_B5, "B6": part_B6, "B7": part_B7}

if args.selftest:
    base = subprocess.run([sys.executable, __file__, f"--part={args.part}"], capture_output=True, text=True)
    print(base.stdout, end="")
    bad = base.returncode != 0
    print(f"base exit {base.returncode}")
    for m in MUTATIONS:
        p = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--mutate={m}"], capture_output=True, text=True)
        fails = [ln.strip() for ln in p.stdout.splitlines() if "FAIL" in ln]
        print(f"  mutate {m:7s} exit {p.returncode}  fired: {'; '.join(fails)[:150] if fails else '(none)'}")
        if args.part == "all" and p.returncode != 1:
            bad = True
    print("selftest: base passes and every mutation fires" if not bad else "selftest: FAILED")
    sys.exit(1 if bad else 0)

for k, fn in PARTS.items():
    if args.part in ("all", k):
        fn()
print("FAILED: " + ", ".join(FAILS) if FAILS else "all checks passed")
sys.exit(1 if FAILS else 0)
