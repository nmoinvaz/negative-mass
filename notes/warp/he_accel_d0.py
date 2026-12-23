#!/usr/bin/env python3
"""Hawking-Ellis type on D = 0 of the accelerating Alcubierre bubble (issue #156).

The block of he_accel.py (#73), shifted by -R_00, is the symmetric matrix Rs = [[0, j1, jr], [j1, -q, h], [jr, h, p]],
M' = eta Rs, eta = diag(-1, 1, 1). On D = 0 a real root lam repeats, and the type is decided by the rank of
Sigma(lam) = Rs - lam eta (he_type.md's classification lemma). This script applies that rank test symbolically, writes
the Type I and Type III conditions in closed form in (v, al, u, f, f', f'', r, c), reduces them to #72's T1-T3 and #102's
E1 = E2 = 0, T != 0 at al = 0, u = v, and decides the question at Le's and Rodal's walls.

    python3 notes/warp/he_accel_d0.py                 every check (each symbolic section in its own process), then every control
    python3 notes/warp/he_accel_d0.py --no-controls   the checks only
    python3 notes/warp/he_accel_d0.py --mutate=NAME   one control (its target checks must fail, exit 1)
    python3 notes/warp/he_accel_d0.py --only=SECTION  one section (prints its peak memory)

Exit status 1 if a check fails or a control does not fire. The design is the opening section of he_accel_d0.md.

Imported unchanged: he_accel.py (`ha`): `closed_pieces`, `closed_block`, `D_shift`, `RouteN`, `tanh_f`, symbols;
he_type.py (`ht`): `he_type_exact`, `planted_cases`, `tanh_jets`, `wall_radii`, `mixed_block`, `cubic`, `disc`, `reduce_s`;
phantom_source.py (`ps`): `ricci_at_point`. The entries of #73 are not re-derived here.
"""
import itertools
import os
import random
import resource
import subprocess
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import he_accel as ha  # noqa: E402
import he_type as ht  # noqa: E402
import phantom_source as ps  # noqa: E402

np.seterr(all="ignore")  # float64 evaluations outside the wall give nan, which the callers test for
QR = sp.Rational
SECTIONS = ["planted", "elimination", "closed_form", "const_limit", "equator", "type3", "exact_points", "end_to_end",
            "tanh", "journey"]
# name: (checks that must fail, sections to run, what it does)
MUTATIONS = {
    "no-rank": (["planted", "exact_points"], ["planted", "exact_points"], "every D = 0 block is labelled Type II"),
    "rank-loose": (["planted", "exact_points"], ["planted", "exact_points"],
                   "a 2x2 minor with |m| < 1/10 counts as zero in the rank test"),
    "disc-sign": (["planted", "exact_points"], ["planted", "exact_points"], "D -> -D in classify_shifted"),
    "drho-sign": (["const_limit", "exact_points", "end_to_end"], ["const_limit", "exact_points", "end_to_end"],
                  "h = B + T_rho/2 (the sign of the T_rho term flipped)"),
    "dtx-sign": (["const_limit", "exact_points", "end_to_end"], ["const_limit", "exact_points", "end_to_end"],
                 "p = q/2 - T_x - A (the sign of the T_x term flipped)"),
    "K2-scale": (["elimination", "const_limit", "exact_points"], ["elimination", "const_limit", "exact_points"],
                 "|j|^2 -> 2|j|^2 in K2"),
    "drop-T3": (["const_limit", "exact_points"], ["const_limit", "exact_points"],
                "the condition lam^2 != |j|^2 is dropped from the Type I description"),
    "drop-K1": (["exact_points"], ["exact_points"], "K1 is dropped from the Type I description"),
    "typeIII-drop": (["type3"], ["type3"], "the exclusion K1 = K2 = 0 is dropped from the Type III description"),
    "tanh-off": (["tanh_witness"], ["tanh"], "the witness's alpha is moved by 1e-3"),
    "kalpha-typo": (["closed_form"], ["closed_form"], "K_alpha is claimed with +c^2 (a - r b)^2 in place of -c^2 (a - r b)^2"),
    "equator-typo": (["equator"], ["equator"], "p^2 + p q + j1^2 is claimed to be v^2 Q_eq/(2 r^2), not /(4 r^2)"),
    "lemma-sign": (["tanh_lemma"], ["tanh"], "f' is claimed with a + sign in the closed form"),
    "sweep-q": (["tanh_sweep"], ["tanh"], "q is halved in the interval certificate of the speed sweep"),
    "journey-off": (["journey"], ["journey"], "the journey's alpha(t) is shifted by +5"),
}
MUT = None
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# Symbols and the bubble's five symbols (j1, jr, q, h, p)
# ---------------------------------------------------------------------------------------------------------------
V_, AL, U, F0, F1, F2, r_, C_, S_ = ha.V_, ha.AL, ha.U, ha.F0, ha.F1, ha.F2, ha.r_, ha.C_, ha.S_
LAM, J1, JR, Q_, H_, P_ = sp.symbols("lam j1 jr q h p", real=True)
ETA = sp.diag(-1, 1, 1)
red = ht.reduce_s
_PC = {}


def pieces():
    """#73's closed pieces, with the T_x and T_rho terms of p and h signed by the mutation in force."""
    if MUT not in _PC:
        P = dict(ha.closed_pieces())
        if MUT == "drho-sign":
            P["Tr"] = -P["Tr"]
        if MUT == "dtx-sign":
            P["Tx"] = -P["Tx"]
        _PC[MUT] = P
    return _PC[MUT]


def five_exprs():
    P = pieces()
    return P["j1"], P["jr"], P["q"], P["B"] - P["Tr"] / 2, P["q"] / 2 + P["Tx"] - P["A"]


def five_at(vals):
    return tuple(sp.sympify(e.subs(vals)) for e in five_exprs())


def block4_at(vals):
    return ha.closed_block(pieces()).subs(vals).applyfunc(sp.cancel)


def poly_stats(e, gens):
    num = sp.numer(sp.together(e))
    pl = sp.Poly(sp.expand(num), *gens)
    return len(pl.terms()), pl.total_degree()


# ---------------------------------------------------------------------------------------------------------------
# The exact classifier of a shifted 5-tuple (the same code path for planted blocks and for the bubble)
# ---------------------------------------------------------------------------------------------------------------
def sigma_of(T5, lam):
    j1, jr, q, h, p = T5
    return sp.Matrix([[lam, j1, jr], [j1, -q - lam, h], [jr, h, p - lam]])


def rank_minors(S):
    """Rank 0, 1 or 2 (2 means 2 or 3) of a 3x3 symmetric matrix by its 2x2 minors, exact."""
    tol = QR(1, 10) if MUT == "rank-loose" else 0
    if all(abs(x) <= tol for x in S) and (MUT == "rank-loose" or all(x == 0 for x in S)):
        return 0
    for rows, cols in [((0, 1), (0, 1)), ((0, 1), (0, 2)), ((0, 1), (1, 2)), ((0, 2), (0, 2)), ((0, 2), (1, 2)),
                       ((1, 2), (1, 2))]:
        if abs(S.extract(list(rows), list(cols)).det()) > tol:
            return 2
    return 1


def cubic5(T5):
    j1, jr, q, h, p = T5
    return q - p, j1**2 + jr**2 - p * q - h**2, 2 * j1 * jr * h - p * j1**2 + q * jr**2


def classify_shifted(T5):
    """(type, D, multiplicity, rank, lam) of the block with the five symbols T5 (exact rationals)."""
    c2, c1, c0 = cubic5(T5)
    D = ha.D_shift(*T5)
    if MUT == "disc-sign":
        D = -D
    if D > 0:
        return "I", D, 1, 3, None
    if D < 0:
        return "IV", D, 1, 3, None
    x = sp.Symbol("x")
    pl = sp.Poly(x**3 + c2 * x**2 + c1 * x + c0, x, domain="QQ")
    g = sp.gcd(pl, pl.diff(x))
    mult = 3 if g.degree() == 2 else 2
    lam = -c2 / 3 if mult == 3 else -g.all_coeffs()[1] / g.all_coeffs()[0]
    rk = rank_minors(sigma_of(T5, lam))
    if MUT == "no-rank":
        return "II", D, mult, rk, lam
    if mult == 2:
        return {0: "I", 1: "I", 2: "II"}[rk], D, mult, rk, lam
    return {0: "I", 1: "II", 2: "III"}[rk], D, mult, rk, lam


def exact_type_4x4(T5):
    R4 = sp.zeros(4, 4)
    j1, jr, q, h, p = T5
    R4[:3, :3] = sp.Matrix([[0, j1, jr], [j1, -q, h], [jr, h, p]])
    return ht.he_type_exact(R4)


def closed_labels(T5):
    """Type I on D = 0, and Type III, from the closed conditions K1, K2, lam^2 != |j|^2 and E1, E2."""
    j1, jr, q, h, p = T5
    J2 = j1**2 + jr**2
    c2, c1, c0 = cubic5(T5)
    E1 = c2**2 - 3 * c1
    E2 = 2 * c2**3 - 9 * c2 * c1 + 27 * c0
    if J2 == 0:
        return dict(I0=ha.D_shift(*T5) == 0, III=False, K1=0, K2=0)
    K1 = (p + q) * j1 * jr + h * (j1**2 - jr**2)
    epJ = -q * jr**2 - 2 * h * j1 * jr + p * j1**2
    ejJ = -q * j1**2 + 2 * h * j1 * jr + p * jr**2
    sc = 2 if MUT == "K2-scale" else 1
    K2 = epJ * (ejJ - epJ) - sc * J2**3
    lam = epJ / J2
    isI = (K2 == 0) and (MUT == "drop-K1" or K1 == 0) and (MUT == "drop-T3" or lam**2 != J2)
    isIII = E1 == 0 and E2 == 0 and (MUT == "typeIII-drop" or not (K1 == 0 and K2 == 0))
    return dict(I0=bool(isI), III=bool(isIII), K1=K1, K2=K2)


def numeric_I_IV(T5):
    """Type I or IV from float64 eigenvalues of M', for blocks with D != 0 well away from 0 (independent of D's sign)."""
    j1, jr, q, h, p = [float(x) for x in T5]
    ev = np.linalg.eigvals(np.array([[0, -j1, -jr], [j1, -q, h], [jr, h, p]]))
    return "IV" if np.abs(ev.imag).max() > 1e-9 * max(1.0, np.abs(ev).max()) else "I"


def compare_point(T5, label, bad, tally):
    """Exact type against the closed labels, against he_type_exact on the 4x4 block, and, off D = 0, against the float
    eigenvalues (real or a complex pair)."""
    ty, D, mult, rk, lam = classify_shifted(T5)
    sc = max(abs(float(x)) for x in T5) or 1.0
    if D != 0 and abs(float(D)) > 1e-9 * sc**6 and ty != numeric_I_IV(T5):
        bad.append((label, T5, ty, "float eigenvalues say " + numeric_I_IV(T5)))
    lab = closed_labels(T5)
    ty4, _ = exact_type_4x4(T5)
    tally[(ty, D == 0)] = tally.get((ty, D == 0), 0) + 1
    ok = (lab["I0"] == (ty == "I" and D == 0)) and (lab["III"] == (ty == "III")) and (ty == ty4)
    if not ok:
        bad.append((label, T5, ty, ty4, D == 0, lab["I0"], lab["III"]))
    return ty, D, mult, rk


# ---------------------------------------------------------------------------------------------------------------
# Realizing a shifted 5-tuple as a point of the bubble (the inverse of five_at)
# ---------------------------------------------------------------------------------------------------------------
def realize(T5, vv=QR(1), cs=(QR(3, 5), QR(4, 5)), f=QR(1, 3)):
    """Exact bubble values (v, al, u, f, a, b, r, c, s) and a scale kappa != 0 with five_at(vals) = kappa T5. Needs q != 0.
    q = v^2 s^2 a^2 fixes |v a s| = |q| after kappa = q; (1/r, b) come from (j1, jr); (al, v u) from (p, h). The (al, w)
    system is written here from the closed form of he_accel.md, not taken from `pieces`."""
    j1, jr, q, h, p = T5
    if q == 0:
        return None
    kap = q
    J1, JR, Q, H, Pp = kap * j1, kap * jr, kap * q, kap * h, kap * p
    m = abs(q)
    c0, s = cs
    for sc, sv, sa in itertools.product((1, -1), repeat=3):
        c = sc * c0
        v = sv * vv
        a = sa * m / (v * s)
        Mx = sp.Matrix([[v * a * (1 + c**2) / 2, v * s**2 / 2], [v * c * s * a / 2, -v * c * s / 2]])
        X, b = Mx.LUsolve(sp.Matrix([J1, JR]))
        if X <= 0:
            continue
        r = 1 / X
        P = pieces()
        sub0 = {V_: v, F0: f, F1: a, F2: b, r_: r, C_: c, S_: s}
        A = sp.sympify(ha.closed_pieces()["A"].subs(sub0))
        B = sp.sympify(ha.closed_pieces()["B"].subs(sub0))
        Tx = Pp - Q / 2 + A
        Tr = 2 * (B - H)
        Ms = sp.Matrix([[-c * a, s**2 * a / r + c**2 * b], [-s * a, c * s * (b - a / r)]])
        al, w = Ms.LUsolve(sp.Matrix([Tx, Tr]))
        vals = {V_: v, AL: al, U: w / v, F0: f, F1: a, F2: b, r_: r, C_: c, S_: s}
        return vals, kap
    return None


def planted_blocks():
    """(name, T5, planted type) of he_type's nine planted tensors, shifted to Rs_00 = 0."""
    out = []
    for name, T4, want in ht.planted_cases()[:9]:
        R3 = T4[:3, :3]
        Rs = R3 + R3[0, 0] * ETA
        assert Rs[0, 0] == 0
        out.append((name, (Rs[0, 1], Rs[0, 2], -Rs[1, 1], Rs[1, 2], Rs[2, 2]), want))
    return out


# ---------------------------------------------------------------------------------------------------------------
# 1. planted
# ---------------------------------------------------------------------------------------------------------------
def sec_planted():
    print("\n== 1. Planted truth: the nine tensors of he_type.py, shifted to the five symbols ==")
    bad, rows, tally = [], [], {}
    for name, T5, want in planted_blocks():
        for tag, sc in (("", 1), (" x 1/50", QR(1, 50)), (" x -1/50", -QR(1, 50))):
            T = tuple(sc * x for x in T5)
            ty, D, mult, rk = compare_point(T, name + tag, bad, tally)
            if ty != want or (want in ("II", "III") and D != 0):
                bad.append((name + tag, T, ty, want))
            if tag == "":
                rows.append((name, want, ty, D == 0, mult, rk))
    for name, want, ty, d0, mult, rk in rows:
        print(f"  {name:55s} planted {want:3s} got {ty:3s} D = 0: {d0} mult {mult} rank {rk}")
    # deformed copies leave D = 0
    nd = 0
    for name, T5, want in planted_blocks():
        j1, jr, q, h, p = T5
        T = (j1, jr, q - QR(1, 11), h, p + QR(1, 7))
        D = ha.D_shift(*T)
        nd += D != 0
        if D == 0:
            bad.append(("deformed copy still D = 0", name))
    check("planted", not bad, f"{len(rows)} planted tensors x 3 scales get their type from classify_shifted, with the rank test; "
          f"closed labels and he_type_exact agree; {nd}/{len(rows)} deformed copies are off D = 0. bad: {bad[:3]}")


# ---------------------------------------------------------------------------------------------------------------
# 2. the rank test applied symbolically
# ---------------------------------------------------------------------------------------------------------------
def sec_elimination():
    print("\n== 2. The rank test applied symbolically to Sigma(lam) = Rs - lam eta, five free symbols ==")
    l, j1, jr, q, h, p = LAM, J1, JR, Q_, H_, P_
    S = sp.Matrix([[l, j1, jr], [j1, -q - l, h], [jr, h, p - l]])
    idx = [((0, 1), (0, 1)), ((0, 1), (0, 2)), ((0, 1), (1, 2)), ((0, 2), (0, 2)), ((0, 2), (1, 2)), ((1, 2), (1, 2))]
    m = {k: S.extract(list(k[0]), list(k[1])).det() for k in idx}
    g1, g2, g3 = l**2 + q * l + j1**2, l**2 - p * l + jr**2, l * h - j1 * jr
    ex = lambda e: sp.expand(e) == 0  # noqa: E731
    ids = [
        ex(m[idx[0]] + g1), ex(m[idx[3]] + g2), ex(m[idx[1]] - g3),
        ex(l * m[idx[2]] - (j1 * g3 + jr * g1)),
        ex(l * m[idx[4]] - (-j1 * g2 - jr * g3)),
        ex(l**2 * m[idx[5]] - (g1 * g2 - jr**2 * g1 - j1**2 * g2 - g3**2 - 2 * j1 * jr * g3)),
    ]
    check("elimination", all(ids), f"minors vs (g1, g2, g3): the three minors through Sigma_00 are -g1, -g2, g3, and "
          f"lam m_(01,12), lam m_(02,12), lam^2 m_(12,12) are the cofactor combinations printed in the note: {ids}")
    # lam = 0 forces j = 0
    check("elimination", ex(g1.subs(l, 0) - j1**2) and ex(g2.subs(l, 0) - jr**2),
          "at lam = 0, g1 = j1^2 and g2 = jr^2, so rank <= 1 at lam = 0 forces j = 0")
    # the block form: lam (Sp - lam) - j j^T = [[-g1, g3], [g3, -g2]], and the rotation identity
    Sp = sp.Matrix([[-q, h], [h, p]])
    jv = sp.Matrix([j1, jr])
    X = l * (Sp - l * sp.eye(2)) - jv * jv.T
    chk1 = X - sp.Matrix([[-g1, g3], [g3, -g2]])
    J2 = j1**2 + jr**2
    epJ = -q * jr**2 - 2 * h * j1 * jr + p * j1**2
    ejJ = -q * j1**2 + 2 * h * j1 * jr + p * jr**2
    K1 = (p + q) * j1 * jr + h * (j1**2 - jr**2)
    Rm = sp.Matrix([[j1, -jr], [jr, j1]])
    # Rm^T X Rm = [[J2 (l (ej - l) - J2), l K1], [l K1, l J2 (ep - l)]] with ej = ejJ / J2, ep = epJ / J2
    target = sp.Matrix([[l * ejJ - l**2 * J2 - J2**2, l * K1], [l * K1, l * (epJ - l * J2)]])
    # entry (0,0): J2 (l (ejJ/J2 - l) - J2) = l ejJ - l^2 J2 - J2^2 ; entry (1,1): l J2 (epJ/J2 - l) = l (epJ - l J2)
    rot = (Rm.T * X * Rm - target).applyfunc(sp.expand)
    ok_rot = chk1.applyfunc(sp.expand) == sp.zeros(2, 2) and rot == sp.zeros(2, 2)
    check("elimination", ok_rot, "lam (Sp - lam) - j j^T = [[-g1, g3], [g3, -g2]], and in the basis (j, j_perp) it is "
          "[[l ej_J - l^2 J2 - J2^2, l K1], [l K1, l (ep_J - l J2)]]: rank 1 at lam != 0, J != 0 iff K1 = 0, lam = e_perp, "
          "e_perp (e_j - e_perp) = |j|^2")
    # spectrum on the rank-1 family
    sub = {p: l + jr**2 / l, h: j1 * jr / l, q: -l - j1**2 / l}
    x = sp.Symbol("x")
    M = ETA * sp.Matrix([[0, j1, jr], [j1, -q, h], [jr, h, p]])
    ch = sp.cancel((x * sp.eye(3) - M).det().subs(sub) - (x - l)**2 * (x - J2 / l))
    check("elimination", ch == 0, "on the rank-1 family (q, h, p from lam, j) det(x - M') = (x - lam)^2 (x - |j|^2/lam): "
          "roots lam (double) and mu = |j|^2/lam; the point is Type I iff lam^2 != |j|^2")
    # K1 and K2 on the family vanish modulo g1
    r1 = sp.rem(sp.numer(sp.together(K1.subs(sub))), g1, l)
    r2 = sp.rem(sp.numer(sp.together((epJ * (ejJ - epJ) - (2 if MUT == "K2-scale" else 1) * J2**3).subs(sub))), g1, l)
    check("elimination", sp.expand(r1) == 0 and sp.expand(r2) == 0,
          "K1 and K2 vanish on the family p = lam + jr^2/lam, h = j1 jr/lam once g1 = 0 (remainder mod g1 is 0)")
    # Groebner second route: the six minors with lam != 0 and J != 0, lam and the multipliers eliminated
    z, y = sp.symbols("z y")
    t0 = time.time()
    G = sp.groebner(list(m.values()) + [1 - z * l, 1 - y * J2], z, y, l, j1, jr, h, p, q, order="lex")
    elim = [e for e in G.exprs if not e.has(z, y, l)]
    K2g = epJ * (ejJ - epJ) - (2 if MUT == "K2-scale" else 1) * J2**3
    nec = G.contains(K1) and G.contains(K2g)
    G2 = sp.groebner([K1, epJ * (ejJ - epJ) - J2**3, 1 - y * J2], y, j1, jr, h, p, q, order="grevlex")
    suf = all(G2.contains(e) for e in elim)
    check("elimination", nec and suf, f"Groebner basis of the six minors + (1 - z lam, 1 - y |j|^2): {len(G.exprs)} elements, "
          f"{len(elim)} free of (z, y, lam), K1 and K2 are in it (rank 1 => K1 = K2 = 0), and each of the {len(elim)} elements "
          f"is in (K1, K2, 1 - y |j|^2) (K1 = K2 = 0 => rank 1 at some lam): {nec}, {suf}; {time.time() - t0:.1f} s")


# ---------------------------------------------------------------------------------------------------------------
# 3. the closed form in (v, al, u, f, a, b, r, c)
# ---------------------------------------------------------------------------------------------------------------
def sec_closed_form():
    print("\n== 3. K1, K2 and E1, E2 in the bubble's variables ==")
    j1, jr, q, h, p = five_exprs()
    a, b, v, f, r, c, s, al, u = F1, F2, V_, F0, r_, C_, S_, AL, U
    J2 = j1**2 + jr**2
    K1 = (p + q) * j1 * jr + h * (j1**2 - jr**2)
    epJ = -q * jr**2 - 2 * h * j1 * jr + p * j1**2
    ejJ = -q * j1**2 + 2 * h * j1 * jr + p * jr**2
    K2 = epJ * (ejJ - epJ) - J2**3
    gens = (v, al, u, f, a, b, r, c, s)
    t0 = time.time()
    K1r, K2r = red(sp.together(sp.expand(K1))), red(sp.together(sp.expand(K2)))
    n1, d1 = poly_stats(K1r, gens)
    n2, d2 = poly_stats(K2r, gens)
    pl1 = sp.Poly(sp.expand(sp.numer(sp.together(K1r))), *gens)
    pl2 = sp.Poly(sp.expand(sp.numer(sp.together(K2r))), *gens)
    degs = lambda pl: [max(m_[i] for m_ in pl.monoms()) for i in (0, 1, 2)]  # noqa: E731
    print(f"  K1: {n1} terms, total degree {d1}, degrees in (v, alpha, u) = {degs(pl1)};  K2: {n2} terms, total degree {d2}, "
          f"degrees in (v, alpha, u) = {degs(pl2)}  ({time.time() - t0:.1f} s)")
    # lam from g1, and Delta = q^2 - 4 j1^2
    Delta = red(sp.together(sp.expand(q**2 - 4 * j1**2)))
    fac = sp.factor((q - 2 * j1) * (q + 2 * j1))
    ok_D = sp.simplify(red(sp.together(sp.expand(fac - (q**2 - 4 * j1**2))))) == 0
    qm = red(sp.together(sp.expand(q - 2 * j1)))
    qp = red(sp.together(sp.expand(q + 2 * j1)))
    exp_qm = v * (v * s**2 * a**2 - (a * (1 + c**2) + r * b * s**2) / r)
    exp_qp = v * (v * s**2 * a**2 + (a * (1 + c**2) + r * b * s**2) / r)
    ok_qm = sp.simplify(red(sp.together(sp.expand(qm - exp_qm)))) == 0 and sp.simplify(red(sp.together(sp.expand(qp - exp_qp)))) == 0
    # (al, w) as functions of lam: closed form, and the round trip through p, h
    lam = LAM
    P = ha.closed_pieces()
    pl_ = lam + jr**2 / lam
    hl_ = j1 * jr / lam
    Tx_ = pl_ - q / 2 + P["A"]
    Tr_ = 2 * (P["B"] - hl_)
    Ms = sp.Matrix([[-c * a, s**2 * a / r + c**2 * b], [-s * a, c * s * (b - a / r)]])
    detM = sp.simplify(red(sp.together(Ms.det())))
    sol = Ms.LUsolve(sp.Matrix([Tx_, Tr_]))
    al_l, w_l = [red(sp.together(sp.expand(e))) for e in sol]
    ok_det = sp.simplify(detM - a**2 * s / r) == 0 or sp.simplify(red(sp.together(detM - a**2 * s / r))) == 0
    pb = red(sp.together(sp.expand(P["q"] / 2 + P["Tx"] - P["A"]).subs({al: al_l, u: w_l / v})))
    hb = red(sp.together(sp.expand(P["B"] - P["Tr"] / 2).subs({al: al_l, u: w_l / v})))
    ok_rt = sp.simplify(red(sp.together(sp.expand(pb - pl_)))) == 0 and sp.simplify(red(sp.together(sp.expand(hb - hl_)))) == 0
    check("closed_form", ok_D and ok_qm and ok_det and ok_rt,
          f"q^2 - 4 j1^2 = (q - 2 j1)(q + 2 j1) with q -/+ 2 j1 = v [v s^2 a^2 -/+ (a (1 + c^2) + r b s^2)/r]: {ok_qm}; det of the "
          f"(T_x, T_rho) <- (alpha, v u) system = a^2 s / r: {ok_det}; (alpha(lam), w(lam)) puts p = lam + jr^2/lam, "
          f"h = j1 jr/lam back through the bubble's p and h: {ok_rt}")
    print(f"  alpha(lam) = {sp.factor(al_l)}")
    print(f"  v u (lam)  = {sp.factor(w_l)}")
    # E1, E2 sizes
    c2, c1, c0 = cubic5((j1, jr, q, h, p))
    E1 = c2**2 - 3 * c1
    E2 = 2 * c2**3 - 9 * c2 * c1 + 27 * c0
    E1r = red(sp.together(sp.expand(E1)))
    n3, d3 = poly_stats(E1r, gens)
    E2r = red(sp.together(sp.expand(E2)))
    n4, d4 = poly_stats(E2r, gens)
    pe1 = sp.Poly(sp.expand(sp.numer(sp.together(E1r))), *gens)
    pe2 = sp.Poly(sp.expand(sp.numer(sp.together(E2r))), *gens)
    print(f"  E1: {n3} terms, degree {d3}, degrees in (v, alpha, u) = {degs(pe1)};  E2 (= 2c2^3 - 9c2c1 + 27c0, which equals "
          f"27c0 - c2^3 mod E1): {n4} terms, degree {d4}, degrees in (v, alpha, u) = {degs(pe2)}")
    ok_E = degs(pe1)[1] <= 2 and degs(pe2)[1] <= 3 and degs(pl1)[1] <= 1
    # K1 = K_alpha alpha + K_w (v u) + K_0, in closed form
    Fv = 1 - f
    Ka = a * s * v**2 * ((a + r * b)**2 + (1 if MUT == "kalpha-typo" else -1) * c**2 * (a - r * b)**2) / (8 * r**2)
    Kw = -c * s * v**2 * (r * b - a) * (r * b + a) * ((3 + c**2) * a + s**2 * r * b) / (8 * r**3)
    K0 = -c * s * v**4 * (a + r * b) * (f * (a - r * b) * (c**2 * (a - r * b) + 3 * a + r * b) - 4 * r * a**3) / (8 * r**3)
    dK = red(sp.together(sp.expand(K1 - (Ka * al + Kw * v * u + K0))))
    ok_K1 = sp.simplify(dK) == 0
    print("  K1 = K_alpha alpha + K_w (v u) + K_0, with")
    print("    K_alpha = a s v^2 [(a + r b)^2 - c^2 (a - r b)^2] / (8 r^2)")
    print("    K_w     = -c s v^2 (r b - a)(r b + a)[(3 + c^2) a + s^2 r b] / (8 r^3)")
    print("    K_0     = -c s v^4 (a + r b){f (a - r b)[c^2 (a - r b) + 3 a + r b] - 4 r a^3} / (8 r^3)")
    print(f"    (a = f', b = f'', s^2 = 1 - c^2): identity with the K1 built from the five symbols: {ok_K1}")
    check("closed_form", ok_K1, "K1 = K_alpha alpha + K_w (v u) + K_0 with the factored coefficients printed above, exactly")
    check("closed_form", ok_E, "K1 is linear in alpha and u (degree <= 1 in each), E1 and E2 have alpha-degree <= 2 and <= 3")
    # weights under (v, u, al) -> (l v, l u, l^2 al)
    lm = sp.Symbol("lm", positive=True)
    wgt = sp.simplify(red(sp.together(sp.expand(K1r.subs({v: lm * v, u: lm * u, al: lm**2 * al}) / lm**4 - K1r)))) == 0
    print(f"  K1(lm v, lm u, lm^2 al) = lm^4 K1 (homogeneous): {wgt}")
    check("closed_form", wgt, "K1 has weight 4 under (v, u, alpha) -> (lm v, lm u, lm^2 alpha)")


# ---------------------------------------------------------------------------------------------------------------
# 4. the reduction at al = 0, u = v
# ---------------------------------------------------------------------------------------------------------------
def only_r(e):
    e = sp.cancel(e)
    return e.free_symbols <= {r_}


def sec_const_limit():
    print("\n== 4. At alpha = 0, u = v: #72's T1-T3 ==")
    a, b, v, f, r, c, s, al, u = F1, F2, V_, F0, r_, C_, S_, AL, U
    F = 1 - f
    const = {al: 0, u: v}
    j1, jr, q, h, p = [e.subs(const) for e in five_exprs()]
    J2 = j1**2 + jr**2
    K1 = (p + q) * j1 * jr + h * (j1**2 - jr**2)
    epJ = -q * jr**2 - 2 * h * j1 * jr + p * j1**2
    ejJ = -q * j1**2 + 2 * h * j1 * jr + p * jr**2
    sc = 2 if MUT == "K2-scale" else 1
    K2 = epJ * (ejJ - epJ) - sc * J2**3
    K1r = red(sp.together(sp.expand(K1)))
    T1 = a + r * b  # r (b + a/r)
    W = (c**2 * f * a**2 - 2 * c**2 * f * a * b * r + c**2 * f * b**2 * r**2 - c**2 * a**2 + 2 * c**2 * a * b * r
         - c**2 * b**2 * r**2 + 3 * f * a**2 - 2 * f * a * b * r - f * b**2 * r**2 - 4 * a**3 * r - 3 * a**2
         + 2 * a * b * r + b**2 * r**2)
    nrm1 = sp.cancel(red(sp.together(sp.expand(K1r / (-c * s * v**4 * T1 * W)))))
    ok1 = only_r(nrm1)
    print(f"  (1) K1 = -c s v^4 (r f'' + f') W r^k at alpha = 0, u = v, with r^k = {nrm1}, W = {sp.factor(W)}: {ok1}")
    # K2 on T1, and lam^2 - |j|^2 on T1
    P2 = v**2 * (r * a + F) * (r * a + c**2 * F) + c**2
    onT1 = {b: -a / r}
    K2T = red(sp.together(sp.expand(K2.subs(onT1))))
    nrm2 = sp.cancel(red(sp.together(sp.expand(K2T / (-c**4 * a**6 * v**6 * P2)))))
    ok2 = only_r(nrm2)
    print(f"  (2) K2 on T1 = -c^4 a^6 v^6 P2 r^k, r^k = {nrm2}, P2 = v^2 (r a + F)(r a + c^2 F) + c^2: {ok2}")
    L2 = epJ**2 - J2**3
    L2T = red(sp.together(sp.expand(L2.subs(onT1))))
    Y = (v * (r * a + c**2 * F))**2 - c**2
    nrm3 = sp.cancel(red(sp.together(sp.expand(L2T / (c**4 * a**6 * v**6 * Y)))))
    ok3 = only_r(nrm3)
    idY = sp.expand(Y - (v**2 * (r * a + c**2 * F) * (2 * r * a + (1 + c**2) * F) - P2)) == 0
    print(f"  (3) lam^2 - |j|^2 (times |j|^4) on T1 = c^4 a^6 v^6 Y r^k, r^k = {nrm3}, Y = (v (r a + c^2 F))^2 - c^2: {ok3}; "
          f"Y = v^2 (r a + c^2 F)(2 r a + (1 + c^2) F) - P2: {idY}")
    # (4) the necessity certificate of #72/#102, re-verified on this block: K~ T = sum cofactors * minors, any lam
    blk = ha.closed_block(ha.closed_pieces())
    R3 = blk[:3, :3].subs(const).applyfunc(lambda e: red(sp.together(e)))
    lam = LAM
    Sg = R3 - lam * ETA

    def mm(rw, cl):
        return Sg.extract(list(rw), list(cl)).det()
    Kt = QR(1, 2) * v**2 * a * (1 / r) * c * s * (1 + v**2 * F**2)
    rhs = (-c * s * mm((0, 1), (0, 1)) + (c**2 - s**2) * mm((0, 1), (0, 2)) + v * F * c**2 * mm((0, 1), (1, 2))
           + c * s * mm((0, 2), (0, 2)) + v * F * c * s * mm((0, 2), (1, 2)))
    cert = sp.simplify(red(sp.together(sp.expand(Kt * (b + a / r) - rhs)))) == 0
    print(f"  (4) K~ T = -cs m(01,01) + (c^2 - s^2) m(01,02) + vF c^2 m(01,12) + cs m(02,02) + vF cs m(02,12) for every lam, "
          f"K~ = v^2 a c s (1 + v^2 F^2)/(2 r): {cert}")
    # (5) a = 0
    a0 = [sp.simplify(e.subs(a, 0)) for e in (q, j1)]
    ok5 = a0[0] == 0 and sp.simplify(a0[1] - v * b * s**2 / 2) == 0
    print(f"  (5) a = 0: q = {a0[0]}, j1 = {a0[1]}: g1 = lam^2 + j1^2 has no real root unless b = 0: {ok5}")
    ok_sym = ok1 and ok2 and ok3 and idY and cert and ok5
    # (6) exact points of #72's family (T1, T2, T3 and k = 1) and fails of one condition, classified through the same path
    bad, tally = [], {}
    pyth = [(QR(3, 5), QR(4, 5)), (QR(-5, 13), QR(12, 13)), (QR(8, 17), QR(15, 17)), (QR(-7, 25), QR(24, 25))]
    n = 0
    for (cc, ss), vv, k, sg, rr in itertools.product(pyth, (QR(1), QR(3, 2), QR(-2)), (QR(2), QR(3, 2), QR(1)), (1, -1), (QR(1, 2), QR(3))):
        Fv = cc * (k + 1 / k) / (vv * ss**2)
        x_ = (-(1 + cc**2) * Fv + sg * (cc / vv) * (k - 1 / k)) / 2
        a_ = x_ / rr
        if a_ == 0:
            continue
        vals = {V_: vv, AL: 0, U: vv, F0: 1 - Fv, F1: a_, F2: -a_ / rr, r_: rr, C_: cc, S_: ss}
        T5 = five_at(vals)
        ty, D, mult, rk, _ = classify_shifted(T5)
        lab = closed_labels(T5)
        want = ("I", 2, 1) if k != 1 else ("II", 3, 1)
        n += 1
        tally[(ty, mult, rk)] = tally.get((ty, mult, rk), 0) + 1
        if (ty, mult, rk) != want or D != 0 or lab["I0"] != (k != 1):
            bad.append((cc, vv, k, sg, rr, ty, mult, rk))
    print(f"  (6) {n} exact points of #72's family at alpha = 0, u = v, by (type, multiplicity, rank): {tally}; bad {bad[:2]}")
    check("const_limit", ok_sym and not bad,
          f"at alpha = 0, u = v: K1 = -c s v^4 (r f'' + f') W, K2 on T1 = -c^4 a^6 v^6 P2, lam^2 - |j|^2 on T1 ~ Y with Y = "
          f"v^2 (r a + c^2 F) T3 - P2, and #72's cofactor certificate re-verified: so {{K1 = K2 = 0, lam^2 != |j|^2}} = "
          f"T1-T3 for c s v a != 0 ({ok1}, {ok2}, {ok3}, {idY}, {cert}, {ok5}); {n} exact T1-T3 / k = 1 points classify as planted")


# ---------------------------------------------------------------------------------------------------------------
# 5. the equator and the circle j = 0
# ---------------------------------------------------------------------------------------------------------------
def sec_equator():
    print("\n== 5. The equator c = 0 and the set j = 0 ==")
    a, b, v, f, r, c, s, al, u = F1, F2, V_, F0, r_, C_, S_, AL, U
    F = 1 - f
    j1, jr, q, h, p = [e.subs({c: 0, s: 1}) for e in five_exprs()]
    # at constant speed, c = 0: h = 0, K1 = 0 identically, and p^2 + p q + j1^2 = v^2 Q_eq / (4 r^2)
    cs_ = {al: 0, u: v}
    h0 = sp.simplify(h.subs(cs_))
    Qeq = 4 * v**2 * a**2 * F * (F + r * a) + (a + r * b)**2
    e1 = sp.simplify((p**2 + p * q + j1**2).subs(cs_) - v**2 * Qeq / ((2 if MUT == "equator-typo" else 4) * r**2))
    # general alpha, u at the equator: h = alpha a / 2 (he_accel.md), jr = 0
    h1 = sp.simplify(h - al * a / 2)
    # the set j = 0: D = (pq + h^2)^2 ((p + q)^2 + 4 h^2) >= 0 for j = 0 and the block is symmetric block diagonal
    Dj0 = sp.expand(ha.D_shift(0, 0, Q_, H_, P_) - (P_ * Q_ + H_**2)**2 * ((P_ + Q_)**2 + 4 * H_**2))
    jset = sp.simplify(sp.together(j1.subs({b: -a / r}))) == 0
    # at c = 0 (jr = 0) and h = 0: K1 = 0 and K2 numerator = -j1^4 (p^2 + p q + j1^2); K1 = h j1^2 for any h
    J2_ = J1**2
    epJ_ = P_ * J1**2
    ejJ_ = -Q_ * J1**2
    k2eq = sp.expand(epJ_ * (ejJ_ - epJ_) - J2_**3 + J1**4 * (P_**2 + P_ * Q_ + J1**2)) == 0
    k1eq = sp.expand(((P_ + Q_) * J1 * 0 + H_ * (J1**2 - 0)) - H_ * J1**2) == 0
    ok = h0 == 0 and e1 == 0 and h1 == 0 and Dj0 == 0 and jset and k2eq and k1eq
    check("equator", ok, f"c = 0: h = alpha a / 2 ({h1 == 0}); at alpha = 0, u = v h = 0 and p^2 + p q + j1^2 = v^2 Q_eq/(4 r^2) "
          f"({e1 == 0}), so K1 = 0 and K2 = 0 is Q_eq = 0, Type I as #71 found (review_he.md gap 2); "
          f"K1 = h j1^2 and K2 = -j1^4 (p^2 + p q + j1^2) at c = 0 ({k1eq and k2eq}), so with j1 != 0 the equator needs alpha = 0 and "
          f"p^2 + p q + j1^2 = 0, and p depends on u; j = 0 on the equator at (r f')' = 0 ({jset}); D(j = 0) = (pq + h^2)^2((p + q)^2 + 4h^2) >= 0 "
          f"({Dj0 == 0}) and M' is block diagonal and symmetric, so every point of j = 0 is Type I")


# ---------------------------------------------------------------------------------------------------------------
# 6. Type III
# ---------------------------------------------------------------------------------------------------------------
def sec_type3():
    print("\n== 6. The Type III conditions ==")
    l, mu, x = LAM, sp.Symbol("mu"), sp.Symbol("x")
    c2, c1, c0 = [sp.expand(e) for e in sp.Poly(sp.expand((x - l)**2 * (x - mu)), x).all_coeffs()[1:]]
    E1 = c2**2 - 3 * c1
    E2 = 2 * c2**3 - 9 * c2 * c1 + 27 * c0
    E2alt = 27 * c0 - c2**3
    ok_E2 = sp.expand(E1 - (l - mu)**2) == 0 and sp.expand(E2alt - (l - mu)**2 * (8 * l + mu)) == 0
    ok_E2s = sp.expand(E2 - (E2alt + 3 * c2 * E1)) == 0
    print(f"  double root l, third mu: E1 = (l - mu)^2, E2 = 27c0 - c2^3 = (l - mu)^2 (8 l + mu) ({ok_E2}); the shift-invariant "
          f"2c2^3 - 9c2c1 + 27c0 = E2 + 3 c2 E1 ({ok_E2s}), equal to E2 on E1 = 0")
    # on the rank-1 family: E1 = (l - |j|^2/l)^2
    j1, jr, q, h, p = J1, JR, Q_, H_, P_
    sub = {p: l + jr**2 / l, h: j1 * jr / l, q: -l - j1**2 / l}
    cc = cubic5((j1, jr, q, h, p))
    E1b = sp.cancel((cc[0]**2 - 3 * cc[1]).subs(sub) - (l - (j1**2 + jr**2) / l)**2)
    print(f"  on the rank-1 family, E1 = (lam - |j|^2/lam)^2 = 0 iff lam^2 = |j|^2: {E1b == 0}")
    # Type III set at constant speed: E1 = E2 = 0 and T != 0, through the identities on T = 0
    a, b, v, f, r, c, s, al, u = F1, F2, V_, F0, r_, C_, S_, AL, U
    F = 1 - f
    const = {al: 0, u: v}
    blk = ha.closed_block(ha.closed_pieces())
    R3 = blk[:3, :3].subs(const).applyfunc(lambda e: red(sp.together(e)))
    M = ht.mixed_block([[R3[i, j] for j in range(3)] for i in range(3)])
    d2, d1, d0 = ht.cubic(M)
    uu = 1 / r
    Th = v**2 * a * (2 * a + (1 + c**2) * F * uu)
    ls = -QR(1, 2) * v**2 * a * s**2 * (a + 2 * F * uu)
    Pu = v**2 * (a + F * uu) * (a + c**2 * F * uu) + c**2 * uu**2
    Kk = v**2 * a**2 * Pu
    e1 = sp.simplify(red(sp.together(sp.expand(((d2**2 - 3 * d1) - (Th**2 - 3 * Kk)).subs(b, -a / r)))))
    e2 = sp.simplify(red(sp.together(sp.expand(((27 * d0 - d2**3) - (Th**3 + 9 * ls * (Th**2 - 3 * Kk))).subs(b, -a / r)))))
    print(f"  at alpha = 0, u = v, on T = 0: E1 = Th^2 - 3K ({e1 == 0}) and E2 = Th^3 + 9 lam* (Th^2 - 3K) ({e2 == 0}); "
          f"so E1 = E2 = 0, T = 0 forces Th = 0 and K = 0, i.e. P2 = 0 (a, v != 0), i.e. K2 = 0, and K1 = T W = 0")
    # the equivalence at constant speed: E1 = E2 = 0 and not (K1 = K2 = 0)  <=>  E1 = E2 = 0 and T != 0 (#102)
    # exact points: Type III points of the bubble with alpha != 0, u != v, from the planted Type III tensor (realize),
    # and points of the null-eigenvector family; the closed Type III description against the exact type
    bad, tally = [], {}
    pts = []
    name, T5, want = [t for t in planted_blocks() if t[2] == "III"][0]
    for vv, cs_, f_ in itertools.product((QR(1), QR(2, 3)), ((QR(3, 5), QR(4, 5)), (QR(5, 13), QR(12, 13))), (QR(1, 3), QR(2, 7))):
        for scl in (1, QR(1, 3), -QR(2, 5)):
            T = tuple(scl * z for z in T5)
            R = realize(T, vv, cs_, f_)
            if R is None:
                continue
            vals, kap = R
            T5b = five_at(vals)
            pts.append((T5b, vals, kap, tuple(kap * z for z in T)))
    for T5b, vals, kap, Tk in pts:
        if T5b != Tk:
            bad.append(("round trip", vals))
            continue
        ty, D, mult, rk = compare_point(T5b, "type3 point", bad, tally)
        if ty != "III":
            bad.append(("not III", ty, vals))
    nonconst = sum(1 for _, vals, _, _ in pts if vals[AL] != 0 and vals[U] != vals[V_])
    t1 = [T for lab, T in families() if lab == "triple1"]
    n_t1 = 0
    for T in t1:
        ty, D, mult, rk, _ = classify_shifted(T)
        lab = closed_labels(T)
        n_t1 += 1
        if not (ty == "II" and mult == 3 and rk == 1 and D == 0 and not lab["III"]):
            bad.append(("triple root rank 1 is Type II, not III", T, ty, mult, rk, lab["III"]))
    check("type3", ok_E2 and ok_E2s and E1b == 0 and e1 == 0 and e2 == 0 and not bad and len(pts) >= 8,
          f"E1, E2 of a double root; on the rank-1 family E1 = 0 iff lam^2 = |j|^2; at alpha = 0, u = v the identities of #102 hold "
          f"on this block, so Type III = (E1 = E2 = 0, not K1 = K2 = 0) = (E1 = E2 = 0, T != 0); {len(pts)} exact Type III points of the "
          f"bubble (planted Jordan block realized, {nonconst} with alpha != 0 and u != v) are Type III with rank 2, triple root, and "
          f"the closed description agrees; {n_t1} triple-root rank-1 points (E1 = E2 = 0, K1 = K2 = 0) are Type II and not in the "
          f"Type III description: bad {bad[:2]}")


# ---------------------------------------------------------------------------------------------------------------
# 7. exact points of the bubble
# ---------------------------------------------------------------------------------------------------------------
def families(seed=156):
    rnd = random.Random(seed)
    Q = lambda lo, hi: QR(rnd.randint(lo, hi), rnd.randint(2, 9))  # noqa: E731
    pts = []
    # rank-1 family: Sp = lam I + j j^T / lam, Type I unless lam^2 = |j|^2
    for _ in range(14):
        lam, j1, jr = Q(-9, 9) or QR(1, 3), Q(-9, 9), Q(-9, 9)
        if lam == 0 or (j1, jr) == (0, 0):
            continue
        pts.append(("rank1", (j1, jr, -lam - j1**2 / lam, j1 * jr / lam, lam + jr**2 / lam)))
    # triple root, rank 1: |j|^2 = lam^2 (Pythagorean j)
    for lam, (j1, jr) in itertools.product((QR(5, 3), -QR(13, 4)), ((QR(3, 5), QR(4, 5)), (QR(5, 13), QR(12, 13)), (QR(-8, 17), QR(15, 17)))):
        pts.append(("triple1", (lam * j1, lam * jr, -lam - lam**2 * j1**2 / lam, lam**2 * j1 * jr / lam, lam + lam**2 * jr**2 / lam)))
    # one condition broken: K1 (h moved) with q, p fixed: D != 0 in general; and rank-1 with p moved
    for t in range(6):
        lam, j1, jr = Q(1, 9), Q(1, 9), Q(1, 9)
        if lam == 0 or j1 == 0 or jr == 0:
            continue
        T = (j1, jr, -lam - j1**2 / lam, j1 * jr / lam, lam + jr**2 / lam)
        pts.append(("h-moved", (T[0], T[1], T[2], T[3] + QR(1, 5), T[4])))
        pts.append(("p-moved", (T[0], T[1], T[2], T[3], T[4] + QR(1, 7))))
    # one of K1, K2 broken, the other holding: Sp = Rm N Rm^T / |j|^2 with N = [[e_j, k], [k, e_perp]] in the basis (j, j_perp)
    for (j1, jr), lam in itertools.product(((QR(2, 3), QR(-1, 2)), (QR(3, 5), QR(4, 5)), (QR(-1, 4), QR(5, 7))), (QR(2, 3), -QR(5, 4))):
        J2 = j1**2 + jr**2
        Rm = sp.Matrix([[j1, -jr], [jr, j1]])
        for tag, ej, k in (("K1-broken", lam + J2 / lam, QR(1, 3)), ("K2-broken", lam + J2 / lam + QR(1, 5), 0), ("K1K2-broken", lam + QR(1, 2), QR(1, 4))):
            Sp = Rm * sp.Matrix([[ej, k], [k, lam]]) * Rm.T / J2
            pts.append((tag, (j1, jr, -Sp[0, 0], Sp[0, 1], Sp[1, 1])))
    # null-eigenvector family: D = 0 exactly (Jordan lemma), Type II, III or I
    for e1, e2 in ((QR(3, 5), QR(4, 5)), (QR(-5, 13), QR(12, 13)), (QR(8, 17), QR(15, 17))):
        for _ in range(4):
            lam, j1, h = Q(-9, 9), Q(-9, 9), Q(-9, 9)
            jr = (-lam - j1 * e1) / e2
            q = (j1 + h * e2) / e1 - lam
            p = lam - (jr + h * e1) / e2
            pts.append(("null", (j1, jr, q, h, p)))
    # generic D != 0, both signs
    for _ in range(8):
        pts.append(("generic", tuple(Q(-9, 9) for _ in range(5))))
    return pts


def sec_exact_points():
    print("\n== 7. Exact points of the bubble: closed block, exact type, closed labels ==")
    bad, tally, nreal, nonconst = [], {}, 0, 0
    pl = [(n, T) for n, T, _ in planted_blocks()]
    allp = [(f"planted {n}", T) for n, T in pl] + families()
    cfgs = [(QR(1), (QR(3, 5), QR(4, 5)), QR(1, 3)), (QR(2), (QR(5, 13), QR(12, 13)), QR(2, 7))]
    for label, T5 in allp:
        # the planted or constructed block itself (same classifier), and its realization in the bubble
        compare_point(T5, label, bad, tally)
        for vv, cs_, f_ in cfgs:
            R = realize(T5, vv, cs_, f_)
            if R is None:
                continue
            vals, kap = R
            T5b = five_at(vals)
            if T5b != tuple(kap * z for z in T5):
                bad.append(("round trip", label, vals))
                continue
            nreal += 1
            nonconst += vals[AL] != 0 and vals[U] != vals[V_]
            # the type of the bubble's block through the 4x4 closed block and he_type_exact, against the planted type
            R4 = block4_at(vals)
            ty4, D4 = ht.he_type_exact(R4)
            ty, D, mult, rk, _ = classify_shifted(T5b)
            tyP, DP, _, _, _ = classify_shifted(T5)
            lab = closed_labels(T5b)
            if not (ty4 == ty == tyP and (D == 0) == (DP == 0) and lab["I0"] == (ty == "I" and D == 0) and lab["III"] == (ty == "III")):
                bad.append((label, vals, ty4, ty, tyP))
    print(f"  {len(allp)} blocks, {nreal} realized points in the bubble ({nonconst} with alpha != 0 and u != v); (type, D = 0) tally of the "
          f"blocks: {dict(sorted(tally.items()))}")
    check("exact_points", not bad and nreal >= 60 and nonconst >= 30,
          f"every realized point reproduces its block exactly (five_at(vals) = kappa T5), and the 4x4 closed block under he_type_exact, "
          f"classify_shifted and the closed labels (K1, K2, lam^2 != |j|^2; E1, E2) give the planted type; bad {bad[:2]}")


# ---------------------------------------------------------------------------------------------------------------
# 8. end to end: the full Ricci tensor of explicit functions at a Type I point and a near miss
# ---------------------------------------------------------------------------------------------------------------
def sec_end_to_end():
    print("\n== 8. End to end: route E (sympy's own Ricci tensor of explicit v_s, x_s, f) ==")
    tt, xx = ps.TX
    rho = sp.Symbol("rho", positive=True)
    bad = []
    done = 0
    cases = []
    lam, j1, jr = QR(5, 3), QR(2, 7), QR(-3, 5)
    typeI = (j1, jr, -lam - j1**2 / lam, j1 * jr / lam, lam + jr**2 / lam)
    cases.append(("Type I, D = 0, rank 1", typeI, "I", True))
    cases.append(("near miss: p + 1/7", (typeI[0], typeI[1], typeI[2], typeI[3], typeI[4] + QR(1, 7)), None, False))
    lamt, (e1, e2) = QR(13, 4), (QR(5, 13), QR(12, 13))
    typeIII = [t for t in planted_blocks() if t[2] == "III"][0][1]
    cases.append(("Type III (planted Jordan block)", typeIII, "III", True))
    for label, T5, want, d0 in cases:
        R = realize(T5, QR(1), (QR(3, 5), QR(4, 5)), QR(1, 3))
        if R is None:
            bad.append((label, "not realizable"))
            continue
        vals, kap = R
        v, al, u, f0, a, b, r, c, s = [vals[k] for k in (V_, AL, U, F0, F1, F2, r_, C_, S_)]
        prof = f0 + a * (rho - r) + b * (rho - r)**2 / 2
        vs = v + al * tt
        xs = u * tt
        bex = -vs * prof.subs(rho, sp.sqrt((xx - xs)**2 + ps.y**2 + ps.z**2))
        Ric = ps.ricci_at_point(bex, (0, r * c, r * s, 0), False)
        mine = block4_at(vals)
        same = (Ric - mine).applyfunc(sp.simplify) == sp.zeros(4, 4)
        tyR, DR = ht.he_type_exact(Ric)
        T5b = five_at(vals)
        ty, D, mult, rk, _ = classify_shifted(T5b)
        if not (same and tyR == ty and (DR == 0) == (D == 0) and (want is None or ty == want)):
            bad.append((label, same, tyR, ty, DR == 0, D == 0))
        done += 1
        print(f"  {label}: v = {v}, alpha = {al}, u = {u}, r = {r}, c = {c}: route E's 4x4 block equals the closed block: {same}; "
              f"he_type_exact on route E: {tyR} (D = 0: {DR == 0}); classify_shifted: {ty} (mult {mult}, rank {rk})")
    check("end_to_end", not bad and done == len(cases),
          f"{done} points: the Ricci tensor of the explicit metric (quadratic profile with the point's f, f', f''; v_s = v + alpha t, "
          f"x_s = u t) equals the closed block exactly and has the planted type; bad {bad}")


# ---------------------------------------------------------------------------------------------------------------
# 9. the tanh wall at Le's and Rodal's parameters
# ---------------------------------------------------------------------------------------------------------------
class IVLib:
    """tanh from exp on mpmath intervals, for ht.tanh_jets."""
    @staticmethod
    def tanh(x):
        e = mp.iv.exp(2 * x)
        return (e - 1) / (e + 1)


def static_mp(r, c, v, sig, Rb):
    f, a, b = ht.tanh_jets(r, sig, Rb, lib=mp)
    s = mp.sqrt(1 - c**2)
    j1 = v * (a * (1 + c**2) + r * b * s**2) / (2 * r)
    jr = v * c * s * (a - r * b) / (2 * r)
    q = v**2 * s**2 * a**2
    return f, a, b, s, j1, jr, q


def witness_mp(r, c, v, sig, Rb, sign, dps=50):
    """The motion (alpha, u) of the Type I point at (r, c) with speed v, root lam = (-q + sign sqrt(Delta))/2, at dps digits."""
    mp.mp.dps = dps
    r, c, v = mp.mpf(r), mp.mpf(c), mp.mpf(v)
    f, a, b, s, j1, jr, q = static_mp(r, c, v, sig, Rb)
    Delta = q**2 - 4 * j1**2
    if Delta < 0:
        return None
    lam = (-q + sign * mp.sqrt(Delta)) / 2
    J2 = j1**2 + jr**2
    p = lam + jr**2 / lam
    h = j1 * jr / lam
    A = v**2 / (2 * r) * (2 * f * (a * s**2 + r * b * c**2) + r * a**2 * (1 + c**2))
    B = s * c * v**2 / (2 * r) * (2 * a**2 * r + f * b * r - f * a)
    Tx, Tr = p - q / 2 + A, 2 * (B - h)
    Ms = mp.matrix([[-c * a, s**2 * a / r + c**2 * b], [-s * a, c * s * (b - a / r)]])
    al, w = mp.lu_solve(Ms, mp.matrix([Tx, Tr]))
    if MUT == "tanh-off":
        al += mp.mpf("1e-3")
        Tx = -c * a * al + w * (s**2 * a / r + c**2 * b)
        Tr = -s * a * al + w * c * s * (b - a / r)
        p = q / 2 + Tx - A
        h = B - Tr / 2
    u = w / v
    S = mp.matrix([[lam, j1, jr], [j1, -q - lam, h], [jr, h, p - lam]])
    sv = mp.svd_r(S, compute_uv=False)
    mu = (p - q) - 2 * lam
    c2, c1, c0 = q - p, j1**2 + jr**2 - p * q - h**2, 2 * j1 * jr * h - p * j1**2 + q * jr**2
    D = 18 * c2 * c1 * c0 - 4 * c2**3 * c0 + c2**2 * c1**2 - 4 * c1**3 - 27 * c0**2
    return dict(r=r, c=c, v=v, f=f, al=al, u=u, lam=lam, mu=mu, J2=J2, sv=sorted([float(x) for x in sv], reverse=True),
                D=D, scale=max(abs(lam), abs(mu), q), p=p, h=h, q=q, j1=j1, jr=jr)


def pick_curve_point(sig, Rb, r1, r2, vv):
    """A wall point near the curve j1 = 0 (a (1 + c^2) + r b s^2 = 0), where Delta = q^2 > 0 at every speed, moved off it until
    |j1|/q = 0.3, so both roots are nonzero and Delta/q^2 = 0.64. Returns exact rationals (r, c) with denominators 10^9, or None."""
    from scipy.optimize import brentq
    vf = float(vv)
    cgrid = np.linspace(-0.9999, 0.9999, 4001)
    for r in np.linspace(r1, r2, 41)[1:-1]:
        f, a, b = ht.tanh_jets(r, sig, Rb)
        if not 0.1 <= f <= 0.9:
            continue
        g = lambda c: a * (1 + c * c) + r * b * (1 - c * c)  # noqa: E731  j1 = v g / (2 r)
        gv = g(cgrid)
        for i in np.where(gv[:-1] * gv[1:] < 0)[0]:
            cs_ = brentq(g, cgrid[i], cgrid[i + 1], xtol=1e-14)
            slope = abs((g(cs_ + 1e-7) - g(cs_ - 1e-7)) / 2e-7)
            est = 0.3 * 2 * r * vf * (1 - cs_**2) * a**2 / slope
            for sgn in (1, -1):
                c1 = cs_ + sgn * min(est, 0.2)
                if abs(c1) >= 0.999:
                    continue
                rho = vf * g(c1) / (2 * r) / (vf**2 * (1 - c1**2) * a**2)
                if abs(rho) < 0.45:
                    return QR(int(round(r * 10**9)), 10**9), QR(int(round(c1 * 10**9)), 10**9)
    return None


def certify_static(sig, Rb, r1, r2, vv):
    """A wall point near the curve j1 = 0 at speed vv, with interval enclosures (mpmath iv, 30 digits) of f in [0.1, 0.9], a < 0,
    Delta > 0 and lam_pm^2 != |j|^2."""
    iv = mp.iv
    iv.dps = 30
    pt = pick_curve_point(sig, Rb, r1, r2, vv)
    if pt is None:
        return None
    rq, cq = pt
    ri, ci = iv.mpf(int(rq.p)) / int(rq.q), iv.mpf(int(cq.p)) / int(cq.q)
    vi = iv.mpf(int(vv.p)) / int(vv.q)
    fi, ai, bi = ht.tanh_jets(ri, sig, Rb, lib=IVLib)
    si2 = 1 - ci**2
    j1i = vi * (ai * (1 + ci**2) + ri * bi * si2) / (2 * ri)
    jr2i = vi**2 * ci**2 * si2 * (ai - ri * bi)**2 / (4 * ri**2)
    qi = vi**2 * si2 * ai**2
    if MUT == "sweep-q":
        qi = qi / 2
    Di = qi**2 - 4 * j1i**2
    cert = {"f in [0.1, 0.9]": bool(fi.a >= 0.1 and fi.b <= 0.9), "a < 0": bool(ai.b < 0), "Delta > 0": bool(Di.a > 0)}
    if Di.a > 0:
        sqi = iv.sqrt(Di)
        J2i = j1i**2 + jr2i
        for sgn in (1, -1):
            d = ((-qi + sgn * sqi) / 2)**2 - J2i
            cert[f"lam_{'+' if sgn > 0 else '-'}^2 != |j|^2"] = bool(d.a > 0 or d.b < 0)
    return rq, cq, cert


def sec_tanh():
    print("\n== 9. The tanh wall: Le (sigma = 8, R_b = 1) and Rodal (sigma = 4, R_b = 5) ==")
    walls = {"Le": (8, 1, ht.wall_radii(8, 1)), "Rodal": (4, 5, (5 - 3 / 4, 5 + 3 / 4))}
    paper_v = {"Le": QR(1, 2), "Rodal": QR(1)}
    # lemma: f' < 0 for r > 0, symbolic identity and an enclosure check at the wall
    sg, Rb_, rr = sp.symbols("sigma R_b r", positive=True)
    fp = sg * (sp.tanh(sg * (rr - Rb_))**2 - sp.tanh(sg * (rr + Rb_))**2) / (2 * sp.tanh(sg * Rb_))
    fexpr = (sp.tanh(sg * (rr + Rb_)) - sp.tanh(sg * (rr - Rb_))) / (2 * sp.tanh(sg * Rb_))
    id_fp = sp.simplify(sp.diff(fexpr, rr) - fp) == 0
    xs, ys = sp.symbols("xs ys", positive=True)
    # tanh(x + y) - tanh(x - y) = sinh(2y)/(cosh(x+y) cosh(x-y)) and tanh(x+y) + tanh(x-y) = sinh(2x)/(cosh(x+y) cosh(x-y)):
    id_a = sp.simplify(((sp.tanh(xs + ys) - sp.tanh(xs - ys)) * sp.cosh(xs + ys) * sp.cosh(xs - ys) - sp.sinh(2 * ys)).rewrite(sp.exp))
    id_b = sp.simplify(((sp.tanh(xs + ys) + sp.tanh(xs - ys)) * sp.cosh(xs + ys) * sp.cosh(xs - ys) - sp.sinh(2 * xs)).rewrite(sp.exp))
    fpx = sg * (sp.tanh(xs - ys)**2 - sp.tanh(xs + ys)**2) / (2 * sp.tanh(ys))
    clx = (1 if MUT == "lemma-sign" else -1) * sg * sp.sinh(2 * xs) * sp.sinh(2 * ys) / (2 * sp.tanh(ys) * sp.cosh(xs + ys)**2 * sp.cosh(xs - ys)**2)
    id_c = sp.simplify((fpx - clx).rewrite(sp.exp))
    lemma_ok = id_fp and id_a == 0 and id_b == 0 and id_c == 0
    print(f"  Lemma (hand): f'(r) = -sigma sinh(2 sigma r) sinh(2 sigma R_b) / [tanh(sigma R_b) cosh^2... ] < 0 for r > 0: "
          f"f' = sigma (tanh^2 sigma(r - R_b) - tanh^2 sigma(r + R_b)) / (2 tanh sigma R_b); with x = sigma r, y = sigma R_b: "
          f"tanh(x + y) - tanh(x - y) = sinh 2y / (cosh(x + y) cosh(x - y)) ({id_a == 0}), tanh(x + y) + tanh(x - y) = sinh 2x / "
          f"(cosh(x + y) cosh(x - y)) ({id_b == 0}), so f' = -sigma sinh 2x sinh 2y / (2 tanh y cosh^2(x + y) cosh^2(x - y)) < 0 "
          f"(closed form {id_c == 0}, derivative identity {id_fp})")
    check("tanh_lemma", lemma_ok, "f' < 0 for every r > 0, sigma, R_b > 0 (proved by hand from the two sum identities, "
          "checked symbolically), so a != 0 on the wall off the centre, and the (T_x, T_rho) system has determinant a^2 s / r != 0 "
          "wherever s != 0")
    # static feasibility over each wall: v_min(r, c) = |a (1 + c^2) + r b s^2| / (r a^2 s^2)
    N = 600
    summary = {}
    for name, (sig, Rb, (r1, r2)) in walls.items():
        rg = r1 + (np.arange(N) + 0.5) * (r2 - r1) / N
        cg = -1 + (np.arange(N) + 0.5) * 2 / N
        R, C = np.meshgrid(rg, cg, indexing="ij")
        f, a, b = ht.tanh_jets(R, sig, Rb)
        S2 = 1 - C**2
        vmin = np.abs(a * (1 + C**2) + R * b * S2) / (R * a**2 * S2)
        w = R**2
        fr = {}
        for vv in (0.1, 0.25, 0.5, 1.0, 2.0, 4.0):
            fr[vv] = 100 * float((w * (vmin <= vv)).sum() / w.sum())
        k = np.unravel_index(np.argmin(vmin), vmin.shape)
        summary[name] = (float(vmin.min()), float(R[k]), float(C[k]), fr)
        print(f"  {name}: wall r in [{r1:.4f}, {r2:.4f}], grid {N}x{N} in (r, cos theta), volume weight r^2. min over the grid of v_min = "
              f"{vmin.min():.3e} at r = {R[k]:.4f}, c = {C[k]:.4f}. Percent of the wall's volume with a Type I motion at |v| >= v:")
        print("    " + "  ".join(f"v = {vv}: {fr[vv]:.2f}%" for vv in fr))
    # the curve j1 = 0: a (1 + c^2) + r b s^2 = 0 gives Delta = q^2 > 0 at every speed
    # witnesses: certified by intervals at an exact point, then 50-digit solves
    iv = mp.iv
    iv.dps = 30
    wit = {"Le": (QR(1, 1), QR(3, 5)), "Rodal": (QR(5, 1), QR(3, 5))}
    ok_w = True
    rows = []
    for name, (sig, Rb, (r1, r2)) in walls.items():
        vv = paper_v[name]
        # pick the grid point of maximal q^2 - 4 j1^2 relative margin at the paper speed
        rg = r1 + (np.arange(N) + 0.5) * (r2 - r1) / N
        cg = -1 + (np.arange(N) + 0.5) * 2 / N
        R, C = np.meshgrid(rg, cg, indexing="ij")
        f, a, b = ht.tanh_jets(R, sig, Rb)
        S2 = 1 - C**2
        j1_ = float(vv) * (a * (1 + C**2) + R * b * S2) / (2 * R)
        q_ = float(vv)**2 * S2 * a**2
        jr_ = float(vv) * C * np.sqrt(S2) * (a - R * b) / (2 * R)
        J2_ = j1_**2 + jr_**2
        Dl = q_**2 - 4 * j1_**2
        ok_pts = (Dl > 0)
        lam_p = (-q_ + np.sqrt(np.maximum(Dl, 0))) / 2
        lam_m = (-q_ - np.sqrt(np.maximum(Dl, 0))) / 2
        gap = np.minimum(np.abs(lam_p**2 - J2_), np.abs(lam_m**2 - J2_)) / (J2_ + 1e-300)
        margin = np.where(ok_pts & (gap > 0.05) & (f >= 0.1) & (f <= 0.9), Dl / (q_**2 + 1e-300), -1)
        k = np.unravel_index(np.argmax(margin), margin.shape)
        if margin[k] <= 0:
            print(f"  {name}: no wall grid point with Delta > 0 at the paper speed v = {vv}")
            rows.append((name, None))
            ok_w = False
            continue
        # snap to exact rationals: r to 1/1000, c to a Pythagorean-free rational 1/100 (c is any rational; s = sqrt(1 - c^2) is an interval)
        rq, cq = QR(int(round(float(R[k]) * 1000)), 1000), QR(int(round(float(C[k]) * 100)), 100)
        # certified enclosure (mpmath iv) of Delta, of lam^2 - |j|^2 for both roots, of f in [0.1, 0.9], and of a < 0
        ri = iv.mpf(int(rq.p)) / int(rq.q)
        ci = iv.mpf(int(cq.p)) / int(cq.q)
        vi = iv.mpf(int(vv.p)) / int(vv.q)
        fi, ai, bi = ht.tanh_jets(ri, sig, Rb, lib=IVLib)
        si2 = 1 - ci**2
        j1i = vi * (ai * (1 + ci**2) + ri * bi * si2) / (2 * ri)
        # |jr|^2 = v^2 c^2 s^2 (a - r b)^2 / (4 r^2)
        jr2i = vi**2 * ci**2 * si2 * (ai - ri * bi)**2 / (4 * ri**2)
        qi = vi**2 * si2 * ai**2
        Di = qi**2 - 4 * j1i**2
        sq = iv.sqrt(Di) if Di.a > 0 else None
        cert = {"f in [0.1, 0.9]": bool(fi.a >= 0.1 and fi.b <= 0.9), "a < 0": bool(ai.b < 0), "Delta > 0": bool(Di.a > 0)}
        if sq is not None:
            J2i = j1i**2 + jr2i
            for sgn in (1, -1):
                lami = (-qi + sgn * sq) / 2
                d = lami**2 - J2i
                cert[f"lam_{'+' if sgn > 0 else '-'}^2 != |j|^2"] = bool(d.a > 0 or d.b < 0)
        ok_cert = all(cert.values())
        print(f"  {name}: exact point r = {rq}, c = {cq}, v = {vv}; interval enclosures (mpmath iv, 30 digits): {cert}")
        ok_w &= ok_cert
        # 50-digit witnesses for both roots
        for sgn in (1, -1):
            wdat = witness_mp(mp.mpf(rq.p) / int(rq.q), mp.mpf(cq.p) / int(cq.q), mp.mpf(vv.p) / int(vv.q), sig, Rb, sgn)
            if wdat is None:
                ok_w = False
                continue
            sv_ = wdat["sv"]
            rank1 = sv_[1] < 1e-40 * sv_[0] and sv_[2] < 1e-40 * sv_[0]
            dsm = abs(wdat["D"]) < mp.mpf(10)**-35 * wdat["scale"]**6
            distinct = abs(wdat["mu"] - wdat["lam"]) > mp.mpf(10)**-5 * wdat["scale"]
            ok_row = rank1 and dsm and distinct
            ok_w &= ok_row
            rows.append((name, sgn, float(wdat["al"]), float(wdat["u"]), float(wdat["lam"]), float(wdat["mu"]), sv_, float(abs(wdat["D"])),
                         ok_row))
            # end to end: the full Einstein/Ricci tensor of the explicit tanh metric at the witness (route N' of he_accel.py)
            if sgn == 1 and MUT is None:
                mp.mp.dps = 50
                tvar, xv, yv, zv = ha.T_, ha.XX, ha.YY, ha.ZZ
                vexp = mp.mpf(vv.p) / int(vv.q)
                bexp = -(sp.Float(str(wdat["v"]), 50) + sp.Float(str(wdat["al"]), 50) * tvar) * ha.tanh_f(
                    sp.sqrt((xv - sp.Float(str(wdat["u"]), 50) * tvar)**2 + yv**2 + zv**2), sig, Rb)
                rn = ha.RouteN(bexp)
                rr_, cc_ = wdat["r"], wdat["c"]
                ss_ = mp.sqrt(1 - cc_**2)
                _, Rm = rn.mixed_mp(mp.mpf(0), rr_ * cc_, rr_ * ss_, mp.mpf(0))
                Rmat = mp.matrix(Rm[0].tolist())
                lam_act = wdat["lam"] - (wdat["p"] - wdat["q"] / 2)  # M' = M + R_00 I, R_00 = p - q/2
                sv4 = sorted([float(x) for x in mp.svd_r(Rmat - lam_act * mp.eye(4), compute_uv=False)], reverse=True)
                ok4 = sv4[2] < 1e-30 * sv4[0] and sv4[3] < 1e-30 * sv4[0] and sv4[1] > 1e-6 * sv4[0]
                print(f"    route N' (explicit tanh metric, mixed Ricci, 50 digits): singular values of R^a_b - lam I: "
                      f"{[f'{x:.2e}' for x in sv4]}: nullity 2 (a double eigenvalue with a 2-dim eigenspace, Type I): {ok4}")
                ok_w &= ok4
    print("  rows: wall, root sign, alpha, u, lam, mu, singular values of Sigma(lam) (3x3, 50 digits), |D|, ok")
    for rw in rows:
        if rw[1] is None:
            continue
        print(f"    {rw[0]:6s} {rw[1]:+d} alpha = {rw[2]:+.8f} u = {rw[3]:+.8f} lam = {rw[4]:+.6f} mu = {rw[5]:+.6f} "
              f"sv = {[f'{x:.1e}' for x in rw[6]]} |D| = {rw[7]:.1e} {rw[8]}")
    mp.mp.dps = 15
    check("tanh_witness", ok_w, "at Le's and Rodal's walls at the paper speeds (v = 1/2 and v = 1): an exact point with Delta > 0, a < 0, "
          "f in [0.1, 0.9] and lam^2 != |j|^2 for both roots (interval enclosures), and for both roots the 50-digit Sigma(lam) has rank 1 "
          "(singular values 1e-40 below the largest), D = 0 to 35 digits, and mu != lam")

    # speed sweep: the same certificate at other speeds, and the (alpha, u) the wall's points fill at the paper speeds
    sweep_ok, sweep_rows = True, []
    for name, (sig, Rb, (r1, r2)) in walls.items():
        for vv in (QR(1, 100), QR(1, 10), QR(1, 2), QR(1), QR(2), QR(10), QR(100)):
            res = certify_static(sig, Rb, r1, r2, vv)
            if res is None:
                sweep_rows.append((name, vv, None))
                sweep_ok = False
                continue
            rq, cq, cert = res
            ok_c = all(cert.values())
            sweep_ok &= ok_c
            w1 = witness_mp(mp.mpf(rq.p) / int(rq.q), mp.mpf(cq.p) / int(cq.q), mp.mpf(vv.p) / int(vv.q), sig, Rb, -1, dps=30)
            if w1 is None:
                sweep_rows.append((name, vv, None))
                sweep_ok = False
                continue
            sweep_rows.append((name, vv, (rq, cq, ok_c, float(w1["al"]), float(w1["u"]), float(w1["sv"][1] / w1["sv"][0]))))
    print("  speed sweep: exact wall point with certified Delta > 0, a < 0, f in [0.1, 0.9], lam_pm^2 != |j|^2 (iv, 30 digits), and the "
          "motion of the lam_- root (alpha, u) with its rank-1 ratio sigma_2/sigma_1 of Sigma(lam)")
    for name, vv, d in sweep_rows:
        if d is None:
            print(f"    {name:6s} v = {str(vv):6s} no certified point")
        else:
            print(f"    {name:6s} v = {str(vv):6s} r = {str(d[0]):9s} c = {str(d[1]):7s} certified {d[2]}  alpha = {d[3]:+.6g}  u = {d[4]:+.6g}  "
                  f"sigma_2/sigma_1 = {d[5]:.1e}")
    check("tanh_sweep", sweep_ok, "a certified Type I motion exists at v = 1/100, 1/10, 1/2, 1, 2, 10, 100 on both walls")
    # the (alpha, u) the wall fills at the paper speed (both roots), float64
    for name, (sig, Rb, (r1, r2)) in walls.items():
        vv = float(paper_v[name])
        n2 = 800
        rg = r1 + (np.arange(n2) + 0.5) * (r2 - r1) / n2
        cg = -1 + (np.arange(n2) + 0.5) * 2 / n2
        R, C = np.meshgrid(rg, cg, indexing="ij")
        f, a, b = ht.tanh_jets(R, sig, Rb)
        S2 = 1 - C**2
        sg_ = np.sqrt(S2)
        j1_ = vv * (a * (1 + C**2) + R * b * S2) / (2 * R)
        jr_ = vv * C * sg_ * (a - R * b) / (2 * R)
        q_ = vv**2 * S2 * a**2
        Dl = q_**2 - 4 * j1_**2
        ok_ = Dl > 0
        A_ = vv**2 / (2 * R) * (2 * f * (a * S2 + R * b * C**2) + R * a**2 * (1 + C**2))
        B_ = sg_ * C * vv**2 / (2 * R) * (2 * a**2 * R + f * b * R - f * a)
        out = []
        for sgn in (1, -1):
            lam_ = (-q_ + sgn * np.sqrt(np.where(ok_, Dl, 0))) / 2
            lam_ = np.where(np.abs(lam_) > 1e-12, lam_, np.nan)
            p_ = lam_ + jr_**2 / lam_
            h_ = j1_ * jr_ / lam_
            Tx, Tr = p_ - q_ / 2 + A_, 2 * (B_ - h_)
            det = -C * a * (C * sg_ * (b - a / R)) + sg_ * a * (S2 * a / R + C**2 * b)
            al_ = (Tx * (C * sg_ * (b - a / R)) - Tr * (S2 * a / R + C**2 * b)) / det
            w_ = (-C * a * Tr + sg_ * a * Tx) / det
            m = ok_ & (f >= 0.1) & (f <= 0.9) & np.isfinite(al_)
            out.append((sgn, int(m.sum()), float(al_[m].min()), float(al_[m].max()), float((w_ / vv)[m].min()), float((w_ / vv)[m].max())))
        tot = ((f >= 0.1) & (f <= 0.9)).sum()
        print(f"  {name}, v = {vv}: cells with f in [0.1, 0.9] and Delta > 0: {out[0][1]} of {int(tot)} ({100 * out[0][1] / tot:.2f}%); "
              f"alpha in [{out[0][2]:.4g}, {out[0][3]:.4g}], u in [{out[0][4]:.4g}, {out[0][5]:.4g}] for lam_+; "
              f"alpha in [{out[1][2]:.4g}, {out[1][3]:.4g}], u in [{out[1][4]:.4g}, {out[1][5]:.4g}] for lam_- (numerical evidence, {n2}x{n2} grid)")
    return summary


def motion_np(r, c, v, sig, Rb, sgn):
    """(alpha, u) of the Type I point at (r, c) with speed v and root sign sgn, float64 (nan where Delta < 0 or lam = 0)."""
    f, a, b = ht.tanh_jets(r, sig, Rb)
    S2 = 1 - c**2
    sg_ = np.sqrt(S2)
    j1 = v * (a * (1 + c**2) + r * b * S2) / (2 * r)
    jr = v * c * sg_ * (a - r * b) / (2 * r)
    q = v**2 * S2 * a**2
    Dl = q**2 - 4 * j1**2
    with np.errstate(invalid="ignore", divide="ignore"):
        lam = (-q + sgn * np.sqrt(Dl)) / 2
        p = lam + jr**2 / lam
        h = j1 * jr / lam
        A = v**2 / (2 * r) * (2 * f * (a * S2 + r * b * c**2) + r * a**2 * (1 + c**2))
        B = sg_ * c * v**2 / (2 * r) * (2 * a**2 * r + f * b * r - f * a)
        Tx, Tr = p - q / 2 + A, 2 * (B - h)
        det = -c * a * (c * sg_ * (b - a / r)) + sg_ * a * (S2 * a / r + c**2 * b)
        al = (Tx * (c * sg_ * (b - a / r)) - Tr * (S2 * a / r + c**2 * b)) / det
        w = (-c * a * Tr + sg_ * a * Tx) / det
    return al, w / v, f


def sec_journey():
    """Alcubierre's journey v_s = sech^2(2 t), x_s = tanh(2 t)/2 (u = v) on Le's wall: at which times t does D = 0 have a Type I point off the equator?
    At fixed v the points with u = v form a curve in the wall (root of u(r, c) = v for each r). A time has a point iff alpha(t) is a value of
    alpha on that curve. t = 0 is the constant-speed case v = 1, alpha = 0, where #132 proves there is none."""
    from scipy.optimize import brentq, fsolve
    print("\n== 10. Alcubierre's journey (P1: v = sech^2 2t, u = v) on Le's wall ==")
    sig, Rb = 8, 1
    r1, r2 = ht.wall_radii(sig, Rb)
    cg = np.linspace(-0.9995, 0.9995, 6001)
    vs_ex, xs_ex = ha.PROFILES["P1"]
    ok_all, found, rows = True, 0, []
    for t0 in (-0.3, -0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2, 0.3):
        v_t, al_t, u_t, _ = ha.motion("P1", t0)
        al_t += 5 if MUT == "journey-off" else 0
        curve = []
        for r in np.linspace(r1, r2, 401):
            al, u, f = motion_np(r, cg, v_t, sig, Rb, 1)
            if not 0.1 <= f <= 0.9:
                continue
            g = u - u_t
            fin = np.isfinite(g)
            for i in np.where(fin[:-1] & fin[1:] & (g[:-1] * g[1:] < 0) & (np.abs(g[:-1]) < 5) & (np.abs(g[1:]) < 5))[0]:
                cs_ = brentq(lambda c: motion_np(r, c, v_t, sig, Rb, 1)[1] - u_t, cg[i], cg[i + 1], xtol=1e-14)
                curve.append((r, cs_, float(motion_np(r, cs_, v_t, sig, Rb, 1)[0])))
        curve = np.array([c_ for c_ in curve if abs(c_[1]) > 1e-3])
        if len(curve) == 0:
            rows.append((t0, v_t, al_t, None, None))
            print(f"  t = {t0:+.2f}: v = {v_t:.4f}, alpha = {al_t:+.4f}: no off-equator point with u = v in the wall")
            continue
        k = int(np.argmin(np.abs(curve[:, 2] - al_t)))
        best = abs(curve[k, 2] - al_t)
        x0 = curve[k, :2]
        fun = lambda x: [(motion_np(x[0], x[1], v_t, sig, Rb, 1)[0] - al_t) / (1 + abs(al_t)),  # noqa: E731
                         (motion_np(x[0], x[1], v_t, sig, Rb, 1)[1] - u_t) / abs(u_t)]
        x, info, ier, msg = fsolve(fun, x0, full_output=True, xtol=1e-14)
        sol = ier == 1 and r1 <= x[0] <= r2 and abs(x[1]) > 1e-3 and np.abs(fun(x)).max() < 1e-9
        head = (f"  t = {t0:+.2f}: v = {v_t:.4f}, alpha = {al_t:+.4f}; u = v curve: {len(curve)} points, alpha in "
                f"[{curve[:, 2].min():+.4f}, {curve[:, 2].max():+.4f}], closest alpha {best:.2e} away: ")
        if not sol:
            rows.append((t0, v_t, al_t, None, best))
            print(head + "no solution")
            continue
        found += 1
        mp.mp.dps = 50
        vm, alm, um, xsm = ha.motion_mp("P1", t0)
        g = lambda rr_, cc_: [witness_mp(rr_, cc_, vm, sig, Rb, 1)[k_] - tgt for k_, tgt in (("al", alm), ("u", um))]  # noqa: E731
        so = mp.findroot(g, (mp.mpf(float(x[0])), mp.mpf(float(x[1]))), tol=1e-40, maxsteps=40)
        w_ = witness_mp(so[0], so[1], vm, sig, Rb, 1)
        rk1 = w_["sv"][1] < 1e-40 * w_["sv"][0] and w_["sv"][2] < 1e-40 * w_["sv"][0]
        bexp = -vs_ex * ha.tanh_f(sp.sqrt((ha.XX - xs_ex)**2 + ha.YY**2 + ha.ZZ**2), sig, Rb)
        rn = ha.RouteN(bexp)
        ss_ = mp.sqrt(1 - w_["c"]**2)
        _, Rm = rn.mixed_mp(mp.mpf(t0), xsm + w_["r"] * w_["c"], w_["r"] * ss_, mp.mpf(0))
        lam_act = w_["lam"] - (w_["p"] - w_["q"] / 2)
        sv4 = sorted([float(x_) for x_ in mp.svd_r(mp.matrix(Rm[0].tolist()) - lam_act * mp.eye(4), compute_uv=False)], reverse=True)
        ok4 = sv4[2] < 1e-30 * sv4[0] and sv4[3] < 1e-30 * sv4[0] and sv4[1] > 1e-6 * sv4[0]
        dist = abs(w_["mu"] - w_["lam"]) > mp.mpf(10)**-5 * w_["scale"]
        ok_all &= bool(rk1 and ok4 and dist)
        rows.append((t0, v_t, al_t, (float(w_["r"]), float(w_["c"])), best))
        print(head + f"solution r = {float(w_['r']):.8f}, cos theta = {float(w_['c']):.8f} (f = {float(w_['f']):.4f}); 3x3 rank 1: {bool(rk1)}; "
              f"route N' on the journey's own v_s(t), x_s(t): singular values of R^a_b - lam I {[f'{x_:.1e}' for x_ in sv4]}, nullity 2: {ok4}; "
              f"lam = {float(w_['lam']):+.5f}, mu = {float(w_['mu']):+.5f}")
        mp.mp.dps = 15
    t_zero = [rw for rw in rows if rw[0] == 0.0][0]
    ok_zero = t_zero[3] is None
    print(f"  t = 0 is the constant speed v = 1 (alpha = 0, u = v): no off-equator solution, as #132 proves for every v: {ok_zero}")
    check("journey", ok_all and found >= 2 and ok_zero,
          f"along P1 on Le's wall, {found} of 9 times have an off-equator Type I point of D = 0 (50 digits: rank 1; route N' on the journey's own "
          f"v_s(t), x_s(t): nullity 2); t = 0 (constant speed) has none, as #132 proves (numerical evidence; the other times were searched on the "
          f"u = v curve of the wall with 401 radii and 6001 angles)")


SECTION_FUNCS = {"planted": sec_planted, "elimination": sec_elimination, "closed_form": sec_closed_form,
                 "const_limit": sec_const_limit, "equator": sec_equator, "type3": sec_type3, "exact_points": sec_exact_points,
                 "end_to_end": sec_end_to_end, "tanh": sec_tanh, "journey": sec_journey}


def peak_kb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def run_sections(names):
    for nm in names:
        t0 = time.time()
        SECTION_FUNCS[nm]()
        print(f"  [section {nm}: {time.time() - t0:.1f} s]", flush=True)


def main():
    global MUT
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    MUT = opts.get("mutate")
    if MUT is not None and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT!r}. Known: {', '.join(MUTATIONS)}")
    if MUT in ("no-rank", "disc-sign"):
        ht.MUT = MUT
    t0 = time.time()
    print(f"he_accel_d0.py, issue #156. sympy {sp.__version__}, numpy {np.__version__}, mpmath {mp.__version__}, python "
          f"{sys.version.split()[0]}. mutation: {MUT or 'none'}" + (f" ({MUTATIONS[MUT][2]})" if MUT else ""))
    if "only" in opts:
        run_sections([opts["only"]])
        print(f"PEAK_KB {peak_kb()} section {opts['only']}")
        return [n for n, ok in RESULTS if not ok]
    if MUT:
        run_sections(MUTATIONS[MUT][1])
        failed = [n for n, ok in RESULTS if not ok]
        print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
        print(f"control {MUT}: target checks {MUTATIONS[MUT][0]}, fired {[n for n in MUTATIONS[MUT][0] if n in failed]}")
        return failed
    failed, peaks = [], {}
    for nm in SECTIONS:
        pr = subprocess.run([sys.executable, __file__, f"--only={nm}"], capture_output=True, text=True)
        out = pr.stdout
        for ln in out.splitlines():
            if ln.startswith("he_accel_d0.py, issue") or ln.startswith("PEAK_KB"):
                if ln.startswith("PEAK_KB"):
                    peaks[nm] = int(ln.split()[1])
                continue
            print(ln)
            if ln.startswith("[FAIL]"):
                failed.append(ln.split(":")[0][7:])
            if ln.startswith("[PASS]"):
                RESULTS.append((ln.split(":")[0][7:], True))
        if pr.returncode not in (0, 1) or pr.stderr.strip():
            print(f"  section {nm}: exit {pr.returncode}\n{pr.stderr[-3000:]}")
            failed.append(f"{nm}:crash")
    print("\npeak resident memory of each section (each section, with its sympy eliminations, is its own process):")
    for nm in SECTIONS:
        print(f"  {nm:14s} {peaks.get(nm, 0) / 1024:8.1f} MB")
    npass = len([1 for n, ok in RESULTS if ok])
    print(f"\nchecks: {npass} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    return failed


if __name__ == "__main__":
    failed = main()
    controls_ok = True
    argv = " ".join(sys.argv)
    if "--mutate" not in argv and "--no-controls" not in argv and "--only" not in argv:
        print("\n== Controls: each mutation must make its target checks fail (3 at a time) ==", flush=True)
        names = list(MUTATIONS)
        procs = {}
        t1 = {}
        done = {}
        while names or procs:
            while names and len(procs) < 3:
                nm = names.pop(0)
                t1[nm] = time.time()
                procs[nm] = subprocess.Popen([sys.executable, __file__, f"--mutate={nm}"], stdout=subprocess.PIPE,
                                             stderr=subprocess.PIPE, text=True)
            for nm in list(procs):
                if procs[nm].poll() is not None:
                    out, err = procs[nm].communicate()
                    done[nm] = (procs[nm].returncode, out, err, time.time() - t1[nm])
                    del procs[nm]
            time.sleep(1)
        for name, (want, secs, what) in MUTATIONS.items():
            rc, out, err, dt = done[name]
            fails = [ln.split(":")[0][7:] for ln in out.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and rc == 1
            controls_ok &= fired
            print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} ({what}): exit {rc}, failed {sorted(set(fails))}, "
                  f"{dt:.0f} s", flush=True)
            if rc not in (0, 1):
                print(err[-2000:])
        print(f"controls: {'all fired' if controls_ok else 'SOME DID NOT FIRE'}")
    sys.exit(0 if not failed and controls_ok else 1)
