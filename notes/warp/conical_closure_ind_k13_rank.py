#!/usr/bin/env python3
"""resid13's rank test at 21 points and symbolically, issue #483.

#433 (conical_closure_ind_k13.py) shows for the typed series of #159 that det R_3 has no nonzero coefficient below nu^20, and that
the response of det R_3 to a_{n,j} + 1 first shows at nu^(n+6). Its responses p_{n,j}(T), j = 0..J_n, J_n = n/2 - 1, are the rows of
a matrix M_n (columns T^0..T^5); independent rows say that det R_3 = 0 fixes a_{n,*} order by order. #433 ran that at one point,
(F, C) = (3/2, -5/7), for n = 10 and 12. This module runs it at 20 random rational points (seed 483) plus that point, and
symbolically (determinant over Q(F, C)). It imports conical_closure_ind_k13 unchanged and writes no file of the repository.

Routes. A: #433's own perturbed_det on the symbolic series (Q(F, C)). B: the same function on the series with (F, C) replaced by the
point before the arithmetic. C: lambda_0(n, F), the coefficient of nu^(n+6) in the linearization of det R_3 about u = F - 2F nu^2
for the mode nu^n, by sympy differentiation of an explicit function of (x, rho) (shares with A and B only the Ricci block of #347 and
a_{2,0} = -2F of #159); since nu^n T^j = (-d/dn)^j nu^n, p_{n,j}(T) = sum_i C(j,i) (-1)^i lambda_0^(i)(n) T^(j-i).

Checks, in order:
  planted_rank    rank_at and sym_det on planted matrices of known rank (L D U with polynomial unit triangular L, U)
  matrices_A      route A, n = 2..12: first order nu^(n+6) (except a_{4,0}), entries in F and T only, T-degree <= j
  known_ranks     route B at the points: rank 1 of 1, 1 of 2, 3 of 3, 4 of 4 at n = 2, 4, 6, 8
  rank20          route B at the points: rank 5 of 5 (n = 10) and 6 of 6 (n = 12)
  routes_AB       route A at each point equals route B entry by entry, n = 2..12
  sym_det         det M_n over Q(F, C): not zero for n != 4, triangular product; n = 4 rank 1 over Q(F, C)
  route_C         lambda_0 closed form, p_{n,j} of the formula equal route A, det M_n = lambda_0^(J_n + 1), lambda_0(4) = 0
  rank_dup_fires  #433's resid13 passes, and fails alone under its --mutate=rank-dup
  deps            the imported scripts are unmodified against HEAD
Usage: conical_closure_ind_k13_rank.py [--no-controls] [--mutate=NAME] [--only=a,b] [--logdir=DIR]
Exit 1 if a check fails or a control does not fire on exactly its declared checks."""
import os
import random
import re
import subprocess
import sys
import time
from contextlib import contextmanager
from fractions import Fraction
from functools import lru_cache
from math import comb

import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")

_argv, sys.argv = sys.argv, [sys.argv[0]]  # the imported scripts parse sys.argv at import
import conical_closure_ind_k13 as k13  # noqa: E402  (#433)
sys.argv = _argv
ci = k13.ci
from conical_closure_ind import Ser, kf, SF, SC, ST  # noqa: E402

SEED, PSEED = 483, 4830
NS = (2, 4, 6, 8, 10, 12)
NCOL = 6  # T^0..T^5
CI_MUTS = ("ser-a2", "jets-urr")  # #347's own mutations, applied to the series pipeline only


@contextmanager
def ci_ctx():
    prev = ci.MUT  # re-entrant: G_sym() opens a context inside rows_A's
    ci.MUT = MUT if MUT in CI_MUTS else None
    try:
        yield
    finally:
        ci.MUT = prev


# ---------------------------------------------------------------- the points
def draw_points(seed, count=20):
    """The declared scheme: F = s p / q, C = r / w (exact), F != 0."""
    rng = random.Random(seed)
    pts = []
    for _ in range(count):
        s = rng.choice([-1, 1])
        p, q = rng.randint(1, 20), rng.randint(1, 12)
        r, w = rng.randint(-20, 20), rng.randint(1, 12)
        pts.append((sp.Rational(s * p, q), sp.Rational(r, w)))
    return pts


POINT_433 = (sp.Rational(3, 2), sp.Rational(-5, 7))
POINTS = [POINT_433] + draw_points(SEED)  # index 0 is #433's point (regression), 1..20 are the random points
SHIFT = sp.Rational(1, 1000) if MUT == "pt-shift" else 0  # mutation: routes_AB compares against route B at F + SHIFT


# ---------------------------------------------------------------- the functions under test
def rank_at(rows, pt):
    """Exact rank over Q of the matrix `rows` (entries in Q(F, C)) at the point."""
    Fr, Cr = pt
    mat = [[sp.Rational(sp.sympify(e).subs({SF: Fr, SC: Cr})) for e in r] for r in rows]
    return sp.Matrix(mat).rank()


def rank_rat(rows):
    """Exact rank of a matrix of rationals."""
    return sp.Matrix([[sp.Rational(e) for e in r] for r in rows]).rank()


def sym_det(rows, cols):
    """Factored determinant over Q(F, C) of the square matrix of the first `cols` columns."""
    M = sp.Matrix([list(r[:cols]) for r in rows])
    if MUT == "det-bug":
        M[0, 0] = 0  # mutation: an entry dropped
    K = sp.QQ.frac_field(SF, SC)
    return sp.factor(K.to_sympy(DomainMatrix.from_Matrix(M).convert_to(K).det()))


# ---------------------------------------------------------------- planted matrices of known rank
def lud(diag, ncol):
    """L D U with L, U unit triangular with polynomial entries in F, C; rank at a point = number of nonzero diagonal entries."""
    m = len(diag)
    L = sp.Matrix(m, m, lambda i, j: 1 if i == j else (SF * (i - j) + SC * (j + 1) if i > j else 0))
    U = sp.Matrix(m, m, lambda i, j: 1 if i == j else (SF + SC * (j - i) - i if j > i else 0))
    core = (L * sp.diag(*diag) * U).applyfunc(sp.expand)
    return [list(core.row(i)) + [0] * (ncol - m) for i in range(m)]


def nz_at(diag, pt):
    return sum(1 for d in diag if sp.sympify(d).subs({SF: pt[0], SC: pt[1]}) != 0)


# ---------------------------------------------------------------- route A and route B
def row_coeffs(p):
    p = sp.expand(p)
    if p == 0:
        return [sp.Integer(0)] * NCOL
    P = sp.Poly(p, ST)
    assert P.degree() < NCOL, "T-degree beyond the six columns"
    return [sp.cancel(P.coeff_monomial(ST**i)) for i in range(NCOL)]


@lru_cache(None)
def G_sym():
    with ci_ctx():
        return ci.series_input(13)


@lru_cache(None)
def G_at(pt):
    G = G_sym()
    return Ser({key: kf(sp.cancel(v.as_expr().subs({SF: pt[0], SC: pt[1]}))) for key, v in G.c.items()}, G.prec)


@lru_cache(None)
def rows_A(n):
    """Rows j = 0..J_n of M_n from the symbolic series: coefficients of T^0..T^5 of the nu^(n+6) coefficient of det R_3
    after a_{n,j} + 1, and the first order of that determinant."""
    rows, vals = [], []
    with ci_ctx():
        for j in range(n // 2):
            D2 = k13.perturbed_det(G_sym(), (n, j))
            vals.append(D2.val)
            rows.append(row_coeffs(D2.coeff(n + 6)))
    return rows, vals


@lru_cache(None)
def rows_B(n, pt):
    """The same rows with (F, C) = pt substituted in the input series before the arithmetic."""
    rows, vals = [], []
    with ci_ctx():
        for j in range(n // 2):
            D2 = k13.perturbed_det(G_at(pt), (n, j))
            vals.append(D2.val)
            rows.append(row_coeffs(D2.coeff(n + 6)))
    return rows, vals


def consumer_rows_B(n, pt):
    """Route B rows as the rank statements read them; the mutations act here and not in routes_AB."""
    rows = [list(r) for r in rows_B(n, pt)[0]]
    if MUT in ("dup-row", "dup-row-pt") and n == 12:
        rows[1] = list(rows[0])
    if MUT == "n4-fill" and n == 4:
        rows[0] = [sp.Integer(0), sp.Integer(1)] + [sp.Integer(0)] * (NCOL - 2)  # independent of row (4,1) = (x, 0, ...)
    if MUT == "n2-zero" and n == 2:
        rows[0] = [sp.Integer(0)] * NCOL
    return rows


def consumer_rows_A(n):
    rows = [list(r) for r in rows_A(n)[0]]
    if MUT in ("dup-row", "dup-row-sym") and n == 12:
        rows[1] = list(rows[0])
    return rows


CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


# ---------------------------------------------------------------- 1. planted matrices
@check
def planted_rank():
    pts = draw_points(PSEED)
    onset = [(sp.Rational(3), sp.Rational(3)), (sp.Rational(-1, 2), sp.Rational(-1, 2)), (sp.Rational(1), sp.Rational(-1))]
    out, ok = [], True
    # P1: det = 2 (F - C) (2F + C - 1)
    d1 = [1, 1, 1, 2, SF - SC, 2 * SF + SC - 1]
    P1 = lud(d1, 6)
    want = 2 * (SF - SC) * (2 * SF + SC + (1 if MUT == "plant-wrong" else -1))
    g1 = sp.expand(sym_det(P1, 6) - want) == 0
    r_on = [rank_at(P1, p) for p in onset]
    r_pt = [rank_at(P1, p) == nz_at(d1, p) for p in pts]
    ok1 = g1 and r_on == [5, 5, 5] and all(r_pt)
    out.append(f"P1 6x6 det = 2(F-C)(2F+C-1): {g1}; rank at its zero set {r_on}; rank = #nonzero diagonal at {sum(r_pt)} of {len(pts)} points")
    # P2: rank 5 identically
    d2 = [1, 1, 1, SF**2 + 1, SC**2 + 1, 0]
    P2 = lud(d2, 6)
    z2 = sym_det(P2, 6) == 0
    r2 = [rank_at(P2, p) for p in pts]
    ok2 = z2 and set(r2) == {5}
    out.append(f"P2 6x6 with a zero last diagonal entry: det identically 0: {z2}; rank {sorted(set(r2))} at {len(pts)} points")
    # P3: 5 x 6, zero last column, minor F (C - 2F) (F + C + 1); P3d: a dependent row
    d3 = [1, 1, SF, SC - 2 * SF, SF + SC + 1]
    P3 = lud(d3, 6)
    m3 = sp.expand(sym_det(P3, 5) - SF * (SC - 2 * SF) * (SF + SC + 1)) == 0
    r3 = [rank_at(P3, p) == nz_at(d3, p) for p in pts]
    col3 = all(r[5] == 0 for r in P3)
    ok3 = m3 and all(r3) and col3
    out.append(f"P3 5x6 minor F(C-2F)(F+C+1): {m3}; zero last column {col3}; rank = #nonzero diagonal at {sum(r3)} of {len(pts)}")
    d3d = [1, 1, SF, 0, SF + SC + 1]
    P3d = lud(d3d, 6)
    m3d = sym_det(P3d, 5) == 0
    r3d = [rank_at(P3d, p) == nz_at(d3d, p) for p in pts]
    ok3d = m3d and all(r3d) and nz_at(d3d, pts[0]) == 4
    out.append(f"P3d the same with a zero diagonal entry: minor 0: {m3d}; rank = #nonzero diagonal at {sum(r3d)} of {len(pts)} (4 at generic points)")
    ok = ok1 and ok2 and ok3 and ok3d
    return ok, "planted matrices of known rank through rank_at and sym_det: " + "; ".join(out)


# ---------------------------------------------------------------- 2. route A, structure
@check
def matrices_A():
    msgs, ok = [], True
    for n in NS:
        rows, vals = rows_A(n)
        off = 1 if MUT == "ma-order" else 0  # mutation: the expected first order is n + 7
        first_ok = all(v == n + 6 + off for j, v in enumerate(vals) if (n, j) != (4, 0))
        if n == 4:
            first_ok &= vals[0] > 10 and all(e == 0 for e in rows[0])
        syms = set()
        for r in rows:
            for e in r:
                syms |= set(sp.sympify(e).free_symbols)
        noC = SC not in syms and ST not in syms
        tri = all(rows[j][i] == 0 for j in range(len(rows)) for i in range(j + 1, NCOL))
        if n == 4:  # lambda_0(4, F) = 0: a_{4,0} = C is free; row (4,1) = (nonzero, 0), the diagonal vanishes
            diag_nz = rows[1][0] != 0 and rows[1][1] == 0
        else:
            diag_nz = all(rows[j][j] != 0 for j in range(len(rows)))
        good = first_ok and noC and tri and diag_nz
        ok &= good
        msgs.append(f"n = {n}: first orders {vals} ({'n + 6' if n != 4 else 'n + 6 except a_{4,0}'}), C absent {noC}, lower triangular (T-degree <= j) {tri}, "
                    f"diagonal {'zero, sub-diagonal nonzero' if n == 4 else 'nonzero'} {diag_nz}: {good}")
    return ok, "route A, symbolic: " + "; ".join(msgs)


# ---------------------------------------------------------------- 3. ranks at the points (route B)
EXPECT = {4: 1, 6: 3, 8: 4, 10: 5, 12: 6}  # n = 2 below: rank 1 unless det M_2 = 8(2F - 1)^3 vanishes (finite_n2)


def ranks_B(ns):
    res = {}
    for n in ns:
        res[n] = [rank_rat(consumer_rows_B(n, pt)) for pt in POINTS]
    return res


def expect_rank(n, pt):
    if n == 2:  # a_{2,0} + 1 is a finite step; the response is the cubic D(-2F + 1) - D(-2F), not the derivative
        return 0 if finite_n2()[0].subs(SF, pt[0]) == 0 else 1
    return EXPECT[n]


@check
def known_ranks():
    res = ranks_B((2, 4, 6, 8))
    ok = all(r == expect_rank(n, pt) for n, rs in res.items() for r, pt in zip(rs, POINTS))
    low = [str(pt[0]) for pt, r in zip(POINTS, res[2]) if r == 0]
    return ok, ("route B (the pipeline run at the point, exact), rank of M_n at the 21 points (index 0 is #433's point): " +
                "; ".join(f"n = {n}: ranks {sorted(set(rs))} of {n // 2 if n != 4 else 2} rows, expected "
                          f"{'1, and 0 where det M_2 = 0' if n == 2 else EXPECT[n]}" for n, rs in res.items()) +
                f"; n = 2 has rank 0 at F in {low}")


@check
def rank20():
    res = ranks_B((10, 12))
    ok = all(r == EXPECT[n] for n, rs in res.items() for r in rs)
    pts = "; ".join(f"({p[0]}, {p[1]})" for p in POINTS[1:])
    return ok, ("route B, rank of M_n at 20 random points (seed 483) and #433's point: " +
                "; ".join(f"n = {n}: ranks {sorted(set(rs))} at {len(rs)} points (predicted {EXPECT[n]}, rows {n // 2})" for n, rs in res.items()) +
                f"; points (F, C): (3/2, -5/7) [433]; {pts}")


@check
def routes_AB():
    bad, cnt = [], 0
    for n in NS:
        rowsA = rows_A(n)[0]
        for ip, pt in enumerate(POINTS):
            Arows = [[sp.Rational(sp.sympify(e).subs({SF: pt[0], SC: pt[1]})) for e in r] for r in rowsA]
            Brows = rows_B(n, (pt[0] + SHIFT, pt[1]))[0]
            cnt += 1
            if Arows != [[sp.Rational(e) for e in r] for r in Brows]:
                bad.append((n, ip))
    return not bad, (f"route A evaluated at the point equals route B (series specialized before the arithmetic, so a number in the place of C) entry by "
                     f"entry, n = 2..12, {cnt} matrices at 21 points: differing {bad}")


# ---------------------------------------------------------------- 4. the symbolic determinant
@check
def sym_det_check():
    msgs, ok = [], True
    dets = {}
    for n in NS:
        rows = consumer_rows_A(n)
        J = n // 2
        d = sym_det(rows, J)
        dets[n] = d
        num = sp.fraction(sp.cancel(d))[0]
        if n == 4:
            rk = sp.Matrix(rows).rank(simplify=True)
            good = d == 0 and rk == 1
            msgs.append(f"n = 4: det = {d}, rank over Q(F, C) = {rk} (predicted 0 and 1): {good}")
        else:
            diag = sp.cancel(sp.prod([rows[j][j] for j in range(J)]))
            good = num != 0 and sp.cancel(d - diag) == 0
            rr = sp.Poly(num, SF)
            real = [r for r in sp.real_roots(rr)] if rr.degree() > 0 else []
            msgs.append(f"n = {n}: det M_n = {d}; not identically zero {num != 0}, equals the product of the diagonal {sp.cancel(d - diag) == 0}; "
                        f"real roots in F of the numerator: {sorted(set(real))}: {good}")
        ok &= good
    return ok, "determinant of the J_n x J_n matrix (columns T^0..T^{J_n - 1}) over Q(F, C), route A: " + "; ".join(msgs)


sym_det_check.__name__ = "sym_det"


# ---------------------------------------------------------------- 5. route C
def low_coeff(expr, v):
    """Coefficient and exponent of the lowest power of v in a rational function of v."""
    num, den = sp.fraction(sp.cancel(expr))
    Pn, Pd = sp.Poly(num, v), sp.Poly(den, v)
    on, od = min(m[0] for m in Pn.monoms()), min(m[0] for m in Pd.monoms())
    return sp.cancel(Pn.coeff_monomial(v**on) / Pd.coeff_monomial(v**od)), on - od


@lru_cache(None)
def finite_n2():
    """n = 2: u = F + a nu^2, nu = rho / x, no linearization; D(a) = the nu^8 coefficient of det R_3 at rho = 1, x = 1/nu.
    Returns the response of a_{2,0}: -2F -> -2F + 1, i.e. D(-2F + 1) - D(-2F), and D."""
    a, Fs = sp.symbols("a F")
    X, R = sp.symbols("X R", positive=True)
    v = sp.symbols("nu", positive=True)
    u = Fs + a * (R / X) ** 2
    jets = dict(zip(ci.JETS, [u, u.diff(X), u.diff(R), u.diff(X, 2), u.diff(X, R), u.diff(R, 2)]))
    Rb = ci.block3().subs(ci.rho, R).subs(jets, simultaneous=True).subs({R: 1, X: 1 / v}).applyfunc(sp.cancel)
    D, order = low_coeff(Rb.det(), v)
    assert order == 8
    D = sp.factor(D)
    return sp.factor(D.subs(a, -2 * Fs + 1) - D.subs(a, -2 * Fs)).subs(Fs, SF), D, a, Fs


@lru_cache(None)
def lambda0():
    """lambda_0(n, F): u = F - 2F nu^2 + eps nu^n, nu = rho / x; the linearization of det R_3 at rho = 1, x = eta is
    tr(adj(R0) R1) = lambda_0 eta^(-n-6) + ...; by explicit differentiation in (x, rho)."""
    n, Fs, eps = sp.symbols("n F epsilon")
    X, R = sp.symbols("X R", positive=True)
    nu = R / X
    u = Fs - 2 * Fs * nu**2 + eps * nu**n
    j = [u, u.diff(X), u.diff(R), u.diff(X, 2), u.diff(X, R), u.diff(R, 2)]
    if MUT == "c-jets":
        j[5] = -j[5]  # mutation: the sign of u_rho,rho
    jets = dict(zip(ci.JETS, j))
    Rb = ci.block3().subs(ci.rho, R).subs(jets, simultaneous=True)
    eta, v = sp.symbols("eta nu", positive=True)
    R0 = Rb.subs(eps, 0).subs({R: 1, X: eta}).applyfunc(sp.cancel)
    R1 = Rb.diff(eps).subs(eps, 0).subs({R: 1, X: eta}).applyfunc(lambda e: sp.cancel(sp.powsimp(sp.expand(e * eta**n), force=True)))
    lam = sp.cancel((R0.adjugate() * R1).trace())
    num, den = sp.fraction(sp.cancel(lam.subs(eta, 1 / v)))
    lead, order = low_coeff(num / den, v)
    return sp.factor(lead), order, n, Fs


def predicted_rows(n):
    lam, _, ns, Fs = lambda0()
    out = []
    for j in range(n // 2):
        row = [sp.Integer(0)] * NCOL
        for i in range(j + 1):
            row[j - i] += comb(j, i) * (-1) ** i * sp.diff(lam, ns, i).subs(ns, n)
        out.append([sp.cancel(e.subs(Fs, SF)) for e in row])
    return out


@check
def route_C():
    lam, order, ns, Fs = lambda0()
    ok = order == 6
    bad = []
    for n in NS:
        if n == 2:  # not linear: see finite_n2
            continue
        A = rows_A(n)[0]
        P = predicted_rows(n)
        for j, (ra, rp) in enumerate(zip(A, P)):
            for i, (ea, ep) in enumerate(zip(ra, rp)):
                if sp.cancel(ea - ep) != 0:
                    bad.append((n, j, i))
    ok &= not bad
    fin, D, a, Fs2 = finite_n2()
    if MUT == "n2-lin":  # mutation: the n = 2 row expected to equal the derivative lambda_0(2, F)
        fin = sp.cancel(lam.subs(ns, 2).subs(Fs, SF))
    n2_ok = sp.cancel(rows_A(2)[0][0][0] - fin) == 0 and all(e == 0 for e in rows_A(2)[0][0][1:])
    ok &= n2_ok
    l2 = sp.cancel(lam.subs(ns, 2))
    l4 = sp.cancel(lam.subs(ns, 4))
    ok &= l4 == 0
    dets = []
    for n in NS:
        if n in (2, 4):
            continue
        d = sym_det(predicted_rows(n), n // 2)
        dets.append(sp.cancel(d - lam.subs(ns, n) ** (n // 2)) == 0)
    ok &= all(dets)
    fac = sp.factor(lam)
    roots = {n: sorted(set(sp.real_roots(sp.Poly(sp.numer(sp.cancel(lam.subs(ns, n))), Fs)))) for n in (10, 12)}
    return ok, (f"lambda_0(n, F) by explicit differentiation in (x, rho), order nu^{order} found (predicted 6): lambda_0 = {fac}; "
                f"formula rows differ from route A at {bad} (n = 4..12, all j, all six columns); "
                f"n = 2: the exact cubic D(a) = {D} gives D(-2F + 1) - D(-2F) = {sp.factor(fin)}, route A's entry equal to it: {n2_ok}, "
                f"while the derivative lambda_0(2, F) = {l2}; lambda_0(4, F) = {l4} (predicted 0); "
                f"det of the formula's M_n equals lambda_0^(n/2) for n = 6, 8, 10, 12: {all(dets)}; real roots in F of lambda_0(10, F), lambda_0(12, F): {roots}; "
                f"lambda_0(n, F) at odd n = 9, 11, 13 nonzero as polynomials: {[sp.cancel(lam.subs(ns, m)) != 0 for m in (9, 11, 13)]}")


# ---------------------------------------------------------------- 6. #433's rank-dup, still firing
def run_k13(args):
    p = subprocess.run([sys.executable, os.path.join(HERE, "conical_closure_ind_k13.py")] + args, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    got = [a for ln in p.stdout.splitlines() if ln.startswith("FAILED: ") for a in ln[8:].split(",") if a]
    return p.returncode, got


@check
def rank_dup_fires():
    rc0, got0 = run_k13(["--only=resid13"])
    rc1, got1 = run_k13(["--only=resid13", "--mutate=rank-dup"])
    ok0 = rc0 == 0 and got0 == []
    ok1 = (rc1 == 0 and got1 == []) if MUT == "dup-expect" else (rc1 == 1 and got1 == ["resid13"])
    return ok0 and ok1, (f"#433's conical_closure_ind_k13.py --only=resid13: exit {rc0}, failed {got0}: {ok0}; with --mutate=rank-dup: exit {rc1}, "
                         f"failed {got1} (must be exactly ['resid13']): {ok1}")


# ---------------------------------------------------------------- 7. the unmodified scripts
@check
def deps():
    ref = "HEAD"
    if MUT == "deps-ref":
        add = subprocess.run(["git", "log", "--diff-filter=A", "--format=%H", "--", "conical_closure_ind_k13.py"], cwd=HERE, capture_output=True,
                             text=True).stdout.split()[-1]
        ref = add + "~1"
    clean = {f: subprocess.run(["git", "diff", "--quiet", ref, "--", f], cwd=HERE).returncode == 0
             for f in ("conical_closure_ind_k13.py", "conical_closure_ind.py", "conical_actual_ind.py", "conical_limit.py")}
    return all(clean.values()), f"no diff against {ref}: {clean}"


# ================================================================ mutations (declared sets from the development runs)
MUTATIONS = {
    "plant-wrong": (['planted_rank'], "planted_rank expects the P1 determinant 2(F-C)(2F+C+1)"),
    "det-bug": (['planted_rank', 'sym_det', 'route_C'], "sym_det with the entry (0,0) set to 0"),
    "dup-row": (['rank20', 'sym_det'], "the n = 12 rows 1 and 0 made equal in route A's and route B's rank/determinant readers"),
    "dup-row-pt": (['rank20'], "the n = 12 row 1 made equal to row 0 in route B's rank reader only"),
    "dup-row-sym": (['sym_det'], "the n = 12 row 1 made equal to row 0 in route A's determinant reader only"),
    "ma-order": (['matrices_A'], "matrices_A expects the first order n + 7"),
    "n2-zero": (['known_ranks'], "the n = 2 row zeroed in route B's rank reader"),
    "n2-lin": (['route_C'], "route_C expects the n = 2 entry to be the derivative lambda_0(2, F)"),
    "n4-fill": (['known_ranks'], "the n = 4 row of a_{4,0} replaced by (0, 1, 0, ...) in route B's rank reader"),
    "pt-shift": (['routes_AB'], "routes_AB compares route A at the point with route B at F + 1/1000"),
    "c-jets": (['route_C'], "route C with the sign of u_rho,rho flipped"),
    "ser-a2": (['matrices_A', 'known_ranks', 'sym_det', 'route_C'], "#347's own: a_{2,0} = -F in the series input"),
    "jets-urr": (['matrices_A', 'known_ranks', 'sym_det', 'route_C'], "#347's own: u_rho,rho = (2 eta F' - eta^2 F'')/rho^2 in the chain rule"),
    "dup-expect": (['rank_dup_fires'], "rank_dup_fires expects #433's --mutate=rank-dup to pass"),
    "deps-ref": (['deps'], "deps compares against the commit before conical_closure_ind_k13.py was added"),
}


def run_checks(only):
    failed = []
    t_all = time.time()
    for fn in CHECKS:
        name = fn.__name__
        if only is not None and name not in only:
            continue
        if name == "deps" and MUT not in (None, "deps-ref") and only is None:
            continue
        if name == "rank_dup_fires" and MUT not in (None, "dup-expect") and only is None:
            continue
        t0 = time.time()
        try:
            res = fn()
            ok, text = res[0], res[1]
        except Exception as ex:  # a crash is a failure of the check
            ok, text = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}\n  ({time.time() - t0:.0f} s)", flush=True)
        if not ok:
            failed.append(name)
    return failed, time.time() - t_all


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    only = ONLY.split(",") if ONLY else None
    print(f"conical_closure_ind_k13_rank.py: sympy {sp.__version__}, mutation {MUT}, points {len(POINTS)}", flush=True)
    failed, secs = run_checks(only)
    n = len([1 for fn in CHECKS if only is None or fn.__name__ in only])
    print(f"\nchecks: {n - len(failed)} passed, {len(failed)} failed {failed}. {secs:.0f} s")
    print("FAILED: " + ",".join(failed))
    if MUT is not None:
        print(f"control {MUT}: declared {MUTATIONS[MUT][0]}, failed {sorted(failed)}")
        return 1 if failed else 0
    rc = 1 if failed else 0
    if "no-controls" not in OPTS and only is None:
        print("\n== Controls: each mutation must make exactly its declared checks fail ==")
        bad = 0
        logdir = OPTS.get("logdir")
        for name, (want, what) in MUTATIONS.items():
            t0 = time.time()
            p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}"], capture_output=True, text=True,
                               env=dict(os.environ, OMP_NUM_THREADS="1"))
            if logdir:
                with open(os.path.join(logdir, f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(logdir, f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            got = []
            for line in p.stdout.splitlines():
                if line.startswith("FAILED: "):
                    got = [a for a in line[8:].split(",") if a]
            state = "UNDECLARED" if want is None else "FIRED" if sorted(got) == sorted(want) else "SILENT" if not got else "EXTRA"
            if state != "FIRED":
                bad += 1
            print(f"[{state}] --mutate={name} ({what}): exit {p.returncode}, failed {got}, declared {want} ({time.time() - t0:.0f} s)", flush=True)
        print(f"controls: {len(MUTATIONS) - bad} of {len(MUTATIONS)} fired as declared")
        rc = rc or (1 if bad else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
