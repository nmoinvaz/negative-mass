#!/usr/bin/env python3
"""Pointwise closure at the real lambda != 0 jets of #176 (issue #469).

#176 (three_scalars_lambda.py) finds, at one wall angle, finitely many jets u = (u0, u1, u2, u3), u_k = r^k w^(k), at which the
sub-test L_K M = 0 of closure holds for M = R - lam g of rank 3. This script asks whether such a jet can also pass the rest of
the four stages of three_scalars.py: algebraic, closure (L_K M = 0 and a flat 3D quotient), potential (K(lam) = 0), residual.

    jets        at each of 14 rational angles with c = cos(theta) != 0, the real solutions of #176's 12 equations, exactly: the
                equations are solved for lam, u2, u1, ly, u3 (each linear), which leaves two unknowns (u0, k0 = K^0 / K^1);
                a lex Groebner basis over Q gives a univariate polynomial in k0, its real roots are isolated exactly.
                Assumed from #176 (computed modulo primes there): K^rho = 0 and d_xi lam = 0 at every solution. A numerical
                multistart on the full 9-unknown system is the independent cross-check.
    stages      algebraic: form3 of three_scalars.py, at the jets rounded to 55 digits. closure: lie_numeric of
                three_scalars.py (L_K M = 0), then the 3D Ricci tensor of the slice block of M, through ricci_pt of
                three_scalars.py (the Ricci routine of closure3). potential: K(lam). residual: needs the fields, which exist only
                if closure holds.
    u4          the Ricci tensor of the block needs w'''' (u4) and is affine in it, Ric = A + B u4. Flat for some u4 iff A + B u4 = 0
                has a solution: the least-squares residual of the components is zero (an exact resultant of an affine system).

    python3 notes/warp/closure_jets469.py                    all checks (exit 1 if one fails)
    python3 notes/warp/closure_jets469.py --mutate=NAME      one control (its target check must fail, exit 1)
    python3 notes/warp/closure_jets469.py --controls         every control, three processes at a time (exit 1 if one does not fire)
    --raw=DIR   the raw folder (default ~/out469/raw/I469-negative-mass-sprite3)

Reused unchanged from three_scalars.py: `form3`, `lie_numeric`, `ricci_pt`, `wall_frame`, `D_jets` and the symbols. From
three_scalars_lambda.py: the equations `eq_list` and the symbols. Everything else is new here.
"""
import json
import os
import random
import subprocess
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import three_scalars as t3  # noqa: E402
import three_scalars_lambda as L  # noqa: E402

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "jet-shift": (["jets_exact"], "adds 1/1000 to u3 of every jet before the residual check"),
    "pole-bad": (["count12"], "multiplies the cofactor at the pole k0 u0 = 1 by (k0 - 1), which has a real zero"),
    "gb-drop": (["count12"], "drops the Btr and Cr equations (the two that carry the second factor) from the Groebner input"),
    "lie-dk": (["lie_independent"], "drops the d K terms of L_K M in lie_numeric (three_scalars.py's own control)"),
    "alg-eta": (["algebraic"], "gives the algebraic stage a Euclidean g in place of the Lorentz one"),
    "lam2-drop": (["lam_derivs"], "sets the second derivatives of lam from the implicit function to 0"),
    "fd-gamma": (["ricci_planted"], "flips the sign of the Gamma Gamma terms in the finite-difference Ricci"),
    "ric-flat-sub": (["wall_ricci"], "replaces the (xi, rho) block of the slice metric by the identity and lam by -1"),
    "u4-nonlin": (["ric_affine"], "evaluates the third u4 point at a shifted u3"),
    "klam-shift": (["potential"], "gives K a rho component of 1/100 in K(lam)"),
    "ms-drop": (["multistart"], "removes the jet of smallest |k0| from the exact list before the cross-check"),
}
# controls are run on this angle only and stop after the section that holds their targets
CONTROL_ANGLES = ["a"]

RESULTS = []
MUT = None
RAW = os.path.expanduser("~/out469/raw/I469-negative-mass-sprite3")
T0 = time.time()

UU = L.UU
LAM, LX, LY, K0, K1, K2 = L.LAM, L.LX, L.LY, L.K0, L.K1, L.K2
u0, u1, u2, u3 = UU
R_ = sp.Rational
ANGLES = {k: v for k, v in L.ANGLES.items() if k in "abfhijkmnoqrvwg"}  # 14 generic angles and the mirror g of a
GENERIC = "abfhijkmnoqrvw"
ETA3 = sp.diag(-1, 1, 1)


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def rat(x, digits=55):
    """x rounded to a decimal rational with `digits` significant digits."""
    return sp.Rational(mp.nstr(mp.mpf(x), digits, min_fixed=-10**9, max_fixed=10**9))


# ---------------------------------------------------------------------------------------------------------------
# 1. The real jets at one angle, exactly
# ---------------------------------------------------------------------------------------------------------------
_EQS = {}


def reduced(c, S):
    """The 12 equations of #176 at the angle (c, S) with K1 = 1, K2 = 0, lx = 0, solved for lam, u2, u1, ly, u3. Returns the
    substitution expressions and the polynomials in (u0, k0), with the factors k0 + u0, k0^2 + 1, k0 u0 - 1 removed."""
    eqs = {n: sp.expand(e.subs({K1: 1, K2: 0, LX: 0, L.CC: c, L.SS: S})) for n, e in L.eq_list()}
    lamsol = sp.solve(eqs["A1"], LAM)[0]
    a0 = sp.numer(sp.together(eqs["A0"].subs(LAM, lamsol)))
    u2sol = sp.solve(eqs["A2"], u2)[0]
    a0s = sp.factor(sp.numer(sp.together(a0.subs(u2, u2sol))))
    cof = sp.cancel(a0s / u1)
    assert sp.degree(cof, u1) == 1
    u1sol = sp.solve(cof, u1)[0]
    # the pole k0 u0 = 1: the cofactor of u1 there must have no real zero (it is a constant times (k0^2 + 1)^2 / k0), so a solution
    # with k0 u0 = 1 does not exist and removing that factor loses nothing
    at_pole = sp.numer(sp.together(cof.subs(u0, 1 / K0))) * ((K0 - 1) if MUT == "pole-bad" else 1)
    pole_ok = all(g == sp.expand(K0**2 + 1) or not g.free_symbols for g, _ in sp.factor_list(sp.expand(at_pole))[1])
    rest = {n: e.subs(LAM, lamsol).subs(u2, u2sol) for n, e in eqs.items() if n not in ("A0", "A1", "A2", "Bpp")}
    lysol = sp.solve(rest["Bxr"], LY)[0]
    u3sol = sp.solve(sp.numer(sp.together(rest["Brr"])), u3)[0]
    drop = {sp.expand(K0 + u0), sp.expand(K0**2 + 1), sp.expand(K0 * u0 - 1)}
    polys = []
    for n, e in rest.items():
        if n in ("Bxr", "Brr") or (MUT == "gb-drop" and n in ("Btr", "Cr")):
            continue
        num = sp.numer(sp.together(e.subs(LY, lysol).subs(u3, u3sol).subs(u1, u1sol)))
        keep = [g for g, _ in sp.factor_list(sp.expand(num))[1] if g.free_symbols and sp.expand(g) not in drop]
        polys.append(sp.expand(sp.Mul(*keep)))
    return {"pole_ok": pole_ok, "lam": lamsol, "u2": u2sol, "u1": u1sol, "ly": lysol, "u3": u3sol, "polys": polys, "eqs": eqs}


def exact_jets(c, S, dps=110):
    """Returns (deg, jets): deg is the number of complex solutions of the reduced system in the chart K1 = 1 (the degree of the
    squarefree univariate polynomial in k0 without its spurious factors), -1 if the ideal is not zero dimensional in shape
    position; jets a list of dicts with the real solutions at dps digits."""
    mp.mp.dps = dps
    red = reduced(c, S)
    G = sp.groebner(red["polys"], u0, K0, order="lex", domain=sp.QQ)
    uni = G.exprs[-1]
    if sp.degree(uni, u0) > 0 or not all(sp.degree(g, u0) <= 1 for g in G.exprs):
        return -1, [], red["pole_ok"]
    lin = next(g for g in G.exprs if sp.degree(g, u0) == 1 and g.has(K0))
    la, lb = sp.Poly(lin, u0).all_coeffs()
    deg, kus = 0, []
    for fac, _ in sp.factor_list(uni)[1]:
        if sp.degree(fac, K0) <= 0 or sp.expand(fac) == sp.expand(K0**2 + 1):
            continue
        p = sp.Poly(fac, K0)
        if sp.rem(sp.Poly(la, K0), p).is_zero:
            return -1, [], red["pole_ok"]
        # u0 = -lb / la on the roots of fac; the pole k0 u0 = 1 is spurious
        num = sp.numer(sp.together(-K0 * lb / la - 1))
        if sp.rem(sp.Poly(num, K0), p).is_zero:
            continue
        deg += sp.degree(fac, K0)
        for rt in sp.real_roots(p):
            kv = mp.mpf(sp.N(rt, dps))
            u0v = -mp.mpf(sp.N(lb.subs(K0, rt), dps)) / mp.mpf(sp.N(la.subs(K0, rt), dps))
            kus.append((kv, u0v))
    out = []
    f_u1 = sp.lambdify((u0, K0), red["u1"], "mpmath")
    f_u2 = sp.lambdify((u0, u1, K0), red["u2"], "mpmath")
    f_lam = sp.lambdify((u0, u1, u2, K0), red["lam"], "mpmath")
    f_u3 = sp.lambdify((u0, u1, K0), red["u3"], "mpmath")
    f_ly = sp.lambdify((u0, u1, u3, K0), red["ly"], "mpmath")
    for kv, u0v in kus:
        U1 = f_u1(u0v, kv)
        U2 = f_u2(u0v, U1, kv)
        U3 = f_u3(u0v, U1, kv)
        out.append({"u0": u0v, "k0": kv, "u1": U1, "u2": U2, "u3": U3, "lam": f_lam(u0v, U1, U2, kv), "ly": f_ly(u0v, U1, U3, kv)})
    return deg, out, red["pole_ok"]


FULL = [*UU, LAM, LX, LY, K0, K2]  # K1 = 1


def full_residual(c, S, d):
    """Max abs of the 12 equations of #176 at the jet d (dict), K1 = 1, K2 = 0, lx = 0."""
    if "_F" not in _EQS:
        eqs = [e.subs(K1, 1) for _, e in L.eq_list()]
        _EQS["_F"] = sp.lambdify([FULL, L.CC, L.SS], eqs, "mpmath")
    x = [d["u0"], d["u1"], d["u2"], d["u3"], d["lam"], mp.mpf(0), d["ly"], d["k0"], mp.mpf(0)]
    return max(abs(v) for v in _EQS["_F"](x, mp.mpf(sp.N(c, 120)), mp.mpf(sp.N(S, 120))))


def classify(c, S, d):
    """Saturations of #176: u1 != 0, lam != 0, rank N = 2. Inertia of M = N (+) (-lam). Returns a dict."""
    fR3 = _fR3()
    Nn = mp.matrix(fR3(mp.mpf(1), mp.mpf(sp.N(c, 120)), mp.mpf(sp.N(S, 120)), d["u0"], d["u1"], d["u2"])) - d["lam"] * mp.diag([-1, 1, 1])
    sv = sorted(abs(x) for x in mp.eigsy(Nn, eigvals_only=True))
    ev = [x for x in mp.eigsy(Nn, eigvals_only=True) if abs(x) > mp.mpf(10) ** -40] + [-d["lam"]]
    return {"rank2": sv[0] < mp.mpf(10) ** -40 and sv[1] > mp.mpf(10) ** -6,
            "inertia": (sum(1 for x in ev if x > 0), sum(1 for x in ev if x < 0)),
            "ok_u1": abs(d["u1"]) > mp.mpf(10) ** -6, "ok_lam": abs(d["lam"]) > mp.mpf(10) ** -6}


def _fR3():
    if "fR3" not in _EQS:
        R3 = t3.wall_frame(None)[:3, :3]
        _EQS["fR3"] = sp.lambdify((t3.RW, t3.CC, t3.SS, t3.WJ[0], t3.WJ[1], t3.WJ[2]), R3, "mpmath")
    return _EQS["fR3"]


# ---------------------------------------------------------------------------------------------------------------
# 2. The 3D slice block of M and its Ricci tensor, two routes
# ---------------------------------------------------------------------------------------------------------------
RW, CC, SS, WJ = t3.RW, t3.CC, t3.SS, t3.WJ
LAM_, L1 = LAM, [sp.Symbol("l1x"), sp.Symbol("l1y")]
L2 = [[sp.Symbol("l2xx"), sp.Symbol("l2xy")], [sp.Symbol("l2xy"), sp.Symbol("l2yy")]]


def Dexp(E, a):
    """d_xi (a = 0), d_rho (a = 1) on expressions of r, c, S and the jets, with lam held fixed."""
    dr, dth = t3.D_jets(E, 1), t3.D_jets(E, 2)
    return CC * dr - SS / RW * dth if a == 0 else SS * dr + CC / RW * dth


def Dtot(E, a):
    """The total derivative: lam, its first derivatives l1x, l1y are functions of position, with second derivatives l2**."""
    out = Dexp(E, a) + L1[a] * sp.diff(E, LAM_)
    for b in range(2):
        out += L2[a][b] * sp.diff(E, L1[b])
    return sp.expand(out)


def slice_block(j, flat=False):
    """The 3 x 3 block of M (coordinates t, xi, rho, phi) without row and column j, as an expression, and the list of
    derivative directions of its coordinates (None for t and phi)."""
    R3 = t3.wall_frame(None)[:3, :3]
    N = R3 - LAM_ * ETA3
    w = WJ[0]
    Ep = sp.Matrix([[1, 0, 0], [w, 1, 0], [0, 0, 1]])
    M = sp.zeros(4, 4)
    M[:3, :3] = (Ep.T * N * Ep).applyfunc(sp.expand)
    M[3, 3] = -LAM_ * (RW * SS) ** 2
    if flat:
        M = sp.diag(-1, 1, 1, 1) * 1
        M[3, 3] = (RW * SS) ** 2
    idx = [i for i in range(4) if i != j]
    dirs = {0: None, 1: 0, 2: 1, 3: None}
    return M.extract(idx, idx), [dirs[i] for i in idx], M


def lam_symbolic():
    """F = det(N), its lam derivative, the implicit first derivatives of lam, and Dtot Dtot F (linear in the second ones)."""
    if "lam" in _EQS:
        return _EQS["lam"]
    R3 = t3.wall_frame(None)[:3, :3]
    F = sp.expand((R3 - LAM_ * ETA3).det(method="berkowitz"))
    Fl = sp.diff(F, LAM_)
    l1 = [-Dexp(F, a) / Fl for a in range(2)]
    X = {(a, b): Dtot(Dtot(F, a), b) for a in range(2) for b in range(a, 2)}
    _EQS["lam"] = (F, Fl, l1, X)
    return _EQS["lam"]


def lam_jets_implicit(pt):
    """lam, l1 (2), l2 (2 x 2) at the point pt (dict symbol -> mpf/rational) from F = 0: l1a = -F_a / F_lam, and l2 from
    Dtot Dtot F = 0. Returns mp values (at the current precision). The second derivatives solve linear equations."""
    if "lamf" not in _EQS:
        F, Fl, l1, X = lam_symbolic()
        args = [RW, CC, SS, *WJ[:5], LAM_, L1[0], L1[1]]
        e1 = sp.lambdify(args[:-2], l1, "mpmath")
        eX = {}
        for (a, b), e in X.items():
            sy = L2[a][b]
            eX[(a, b)] = (sp.lambdify(args, e.subs(sy, 0), "mpmath"), sp.lambdify(args, sp.diff(e, sy), "mpmath"))
        _EQS["lamf"] = (e1, eX)
    e1, eX = _EQS["lamf"]
    base = [mp.mpf(str(sp.N(pt[x], mp.mp.dps))) if not isinstance(pt[x], mp.mpf) else pt[x] for x in (RW, CC, SS, *WJ[:5], LAM_)]
    l1v = e1(*base)
    full = base + [l1v[0], l1v[1]]
    l2v = {k: -f0(*full) / f1(*full) for k, (f0, f1) in eX.items()}
    l2 = [[l2v[(0, 0)], l2v[(0, 1)]], [l2v[(0, 1)], l2v[(1, 1)]]]
    if MUT == "lam2-drop":
        l2 = [[mp.mpf(0)] * 2, [mp.mpf(0)] * 2]
    return [l1v[0], l1v[1]], l2


def point_dict(c, S, d, u4, digits=None):
    """Substitution of the jet d at r = 1, angle (c, S), with W4 = u4. Values as mpf (digits None) or rounded rationals."""
    f = (lambda x: mp.mpf(x)) if digits is None else (lambda x: rat(x, digits))
    pt = {RW: sp.Integer(1), CC: c, SS: S}
    for k in range(4):
        pt[WJ[k]] = f(d["u%d" % k])
    pt[WJ[4]] = f(u4)
    pt[LAM_] = f(d["lam"])
    return pt


def ricci_symbolic(c, S, d, u4, j=0, flat=False, digits=55):
    """The 3D Ricci tensor of the slice block through ricci_pt of three_scalars.py, in exact rationals at the jets rounded
    to `digits` digits. Returns the matrix of rationals."""
    hb, dirs, _ = slice_block(j, flat)
    pt = point_dict(c, S, d, u4)
    l1v, l2v = lam_jets_implicit(pt)
    ptr = point_dict(c, S, d, u4, digits)
    ptr[L1[0]], ptr[L1[1]] = rat(l1v[0], digits), rat(l1v[1], digits)
    ptr[L2[0][0]], ptr[L2[0][1]], ptr[L2[1][1]] = rat(l2v[0][0], digits), rat(l2v[0][1], digits), rat(l2v[1][1], digits)
    ptr = {k: v for k, v in ptr.items()}

    def Dfun(E, a):
        dd = dirs[a]
        return sp.Integer(0) if dd is None else Dtot(E, dd)
    hb = hb.applyfunc(sp.expand)
    return t3.ricci_pt(hb, Dfun, ptr), l1v, l2v


# -- the finite-difference route: M(xi, rho) at 120 digits from the Taylor polynomial of w and the root lam near lam0 ---------
def fd_state(fR3, xi, rho, Wt, r0, lam_ref, flat=False):
    """M (4 x 4, coordinates t, xi, rho, phi) and lam at the point (xi, rho). Wt = Taylor coefficients of w at r0."""
    r = mp.sqrt(xi**2 + rho**2)
    c, S = xi / r, rho / r
    d = r - r0
    w0, w1, w2 = [sum(Wt[k + m] * d**m / mp.factorial(m) for m in range(len(Wt) - k)) for k in range(3)]
    R3n = mp.matrix(fR3(r, c, S, w0, w1, w2))
    lam_ = mp.findroot(lambda x: mp.det(R3n - x * mp.diag([-1, 1, 1])), lam_ref, tol=mp.mpf(10) ** -(mp.mp.dps - 20), maxsteps=80)
    N = R3n - lam_ * mp.diag([-1, 1, 1])
    E = mp.matrix([[1, 0, 0], [w0, 1, 0], [0, 0, 1]])
    M = mp.zeros(4, 4)
    M[:3, :3] = E.T * N * E
    M[3, 3] = -lam_ * rho**2
    if flat:
        M = mp.diag([-1, 1, 1, rho**2])
    return M, lam_


def ricci_numeric(g, dg, ddg, sgn=1):
    """Ricci tensor R_bc = d_a Gam^a_bc - d_c Gam^a_ab + Gam^a_ad Gam^d_bc - Gam^a_cd Gam^d_ab of an n x n metric from g, its
    first derivatives dg[a][b][c] and second derivatives ddg[a][e][b][c] (mpf lists). sgn = -1 is the control."""
    n = g.rows
    gi = g ** -1
    Gam = [[[sum(gi[k, d_] * (dg[b][d_][c] + dg[c][d_][b] - dg[d_][b][c]) for d_ in range(n)) / 2 for c in range(n)]
             for b in range(n)] for k in range(n)]
    dgi = []
    for a in range(n):
        Da = mp.matrix(n, n)
        for b in range(n):
            for c in range(n):
                Da[b, c] = dg[a][b][c]
        dgi.append(-gi * Da * gi)
    dGam = [[[[sum(dgi[a][k, d_] * (dg[b][d_][c] + dg[c][d_][b] - dg[d_][b][c])
                    + gi[k, d_] * (ddg[a][b][d_][c] + ddg[a][c][d_][b] - ddg[a][d_][b][c]) for d_ in range(n)) / 2
                for c in range(n)] for b in range(n)] for k in range(n)] for a in range(n)]
    R = mp.zeros(n, n)
    for b in range(n):
        for c in range(n):
            R[b, c] = sum(dGam[a][a][b][c] - dGam[c][a][a][b] for a in range(n)) \
                + sgn * sum(Gam[a][a][d_] * Gam[d_][b][c] - Gam[a][c][d_] * Gam[d_][a][b] for a in range(n) for d_ in range(n))
    return R


def ricci_fd(c, S, d, u4, j=0, flat=False, h=None):
    """Ricci of the slice block by central differences of M(xi, rho) at 120 digits (shares only wall_frame with the symbolic
    route). Also returns lam and its first and second derivatives by the same differences."""
    mp.mp.dps = 150
    h = h or mp.mpf(10) ** -30
    fR3 = _fR3()
    Wt = [d["u0"], d["u1"], d["u2"], d["u3"], u4]
    r0 = mp.mpf(1)
    xi0, rho0 = mp.mpf(sp.N(c, 150)), mp.mpf(sp.N(S, 150))
    idx = [i for i in range(4) if i != j]
    cache = {}

    def blk(da, db):
        key = (da, db)
        if key not in cache:
            M, lam_ = fd_state(fR3, xi0 + da * h, rho0 + db * h, Wt, r0, d["lam"], flat)
            cache[key] = (mp.matrix([[M[i, k] for k in idx] for i in idx]), lam_)
        return cache[key]
    dirs = {0: None, 1: 0, 2: 1, 3: None}
    D = [dirs[i] for i in idx]
    n = 3
    g, lam0 = blk(0, 0)
    first = {0: (blk(1, 0), blk(-1, 0)), 1: (blk(0, 1), blk(0, -1))}
    dgm = {a: (first[a][0][0] - first[a][1][0]) / (2 * h) for a in (0, 1)}
    dlam = [(first[a][0][1] - first[a][1][1]) / (2 * h) for a in (0, 1)]
    d2 = {}
    d2[(0, 0)] = (first[0][0][0] - 2 * g + first[0][1][0]) / h**2
    d2[(1, 1)] = (first[1][0][0] - 2 * g + first[1][1][0]) / h**2
    d2[(0, 1)] = (blk(1, 1)[0] - blk(1, -1)[0] - blk(-1, 1)[0] + blk(-1, -1)[0]) / (4 * h**2)
    d2[(1, 0)] = d2[(0, 1)]
    d2lam = {(0, 0): (first[0][0][1] - 2 * lam0 + first[0][1][1]) / h**2, (1, 1): (first[1][0][1] - 2 * lam0 + first[1][1][1]) / h**2,
             (0, 1): (blk(1, 1)[1] - blk(1, -1)[1] - blk(-1, 1)[1] + blk(-1, -1)[1]) / (4 * h**2)}
    z = mp.zeros(n, n)
    dg = [[[(dgm[D[a]][b, cc] if D[a] is not None else mp.mpf(0)) for cc in range(n)] for b in range(n)] for a in range(n)]
    ddg = []
    for a in range(n):
        row = []
        for e in range(n):
            m_ = d2[(D[a], D[e])] if (D[a] is not None and D[e] is not None) else z
            row.append([[m_[b, cc] for cc in range(n)] for b in range(n)])
        ddg.append(row)
    Ric = ricci_numeric(g, dg, ddg, -1 if MUT == "fd-gamma" else 1)
    return Ric, dlam, d2lam


# ---------------------------------------------------------------------------------------------------------------
# Planted truth for the Ricci routes: the metric dxi^2 + drho^2 + P dphi^2 has Ricci with f = sqrt(P):
# R_ab = -f_ab / f (a, b in xi, rho) and R_phiphi = -f (f_xixi + f_rhorho)
# ---------------------------------------------------------------------------------------------------------------
def planted_ricci(P, X):
    """Exact Ricci of dxi^2 + drho^2 + P(xi, rho) dphi^2 at the point X = (xi, rho), as sympy rationals (P a sympy expression)."""
    xi, rho = sp.symbols("xi rho")
    f = sp.sqrt(P)
    sub = {xi: X[0], rho: X[1]}
    fv = f.subs(sub)
    out = sp.zeros(3, 3)
    out[0, 0] = -sp.diff(f, xi, 2).subs(sub) / fv
    out[0, 1] = out[1, 0] = -sp.diff(f, xi, rho).subs(sub) / fv
    out[1, 1] = -sp.diff(f, rho, 2).subs(sub) / fv
    out[2, 2] = -fv * (sp.diff(f, xi, 2) + sp.diff(f, rho, 2)).subs(sub)
    return out.applyfunc(sp.simplify)


def check_ricci_planted():
    """Both routes on planted blocks: the flat cylinder block (xi, rho, rho^2 dphi^2) and a curved one with P = rho^2 (1 + xi/3 + rho^2/5)
    at the angle (3/5, 4/5), r = 1, and the same through the symbolic route's own bookkeeping of lam jets (P = -lam rho^2 with lam
    a quadratic polynomial of xi, rho)."""
    xi, rho = sp.symbols("xi rho")
    c, S = R_(3, 5), R_(4, 5)
    cases = [("flat", rho**2), ("curved", rho**2 * (1 + xi / 3 + rho**2 / 5)), ("lam-quad", rho**2 * (1 + xi / 7 + 2 * rho / 9 + xi * rho / 4))]
    worst_f, worst_s, nz = 0, 0, 0
    for name, P in cases:
        truth = planted_ricci(P, (c, S))
        # symbolic route: the block diag(1, 1, P) in the same Dtot / ricci_pt path, with lam jets from P = -lam rho^2
        lam_poly = sp.expand(-P / rho**2)
        lam_val = lam_poly.subs({xi: c, rho: S})
        l1 = [sp.diff(lam_poly, v).subs({xi: c, rho: S}) for v in (xi, rho)]
        l2 = [[sp.diff(lam_poly, a, b).subs({xi: c, rho: S}) for b in (xi, rho)] for a in (xi, rho)]
        h = sp.diag(1, 1, -LAM_ * (RW * SS) ** 2)
        pt = {RW: sp.Integer(1), CC: c, SS: S, LAM_: lam_val, L1[0]: l1[0], L1[1]: l1[1], L2[0][0]: l2[0][0], L2[0][1]: l2[0][1],
              L2[1][1]: l2[1][1]}
        for k in range(8):
            pt[WJ[k]] = sp.Integer(0)

        def Dfun(E, a, dd=(0, 1, None)):
            return sp.Integer(0) if dd[a] is None else Dtot(E, dd[a])
        Rs = t3.ricci_pt(h, Dfun, pt)
        worst_s = max(worst_s, max(abs(float(sp.N(x, 40))) for x in (Rs - truth)))
        nz += int(any(abs(float(sp.N(x, 40))) > 1e-3 for x in truth))
        # finite-difference route: the same block through ricci_numeric
        mp.mp.dps = 120
        hh = mp.mpf(10) ** -25
        Pf = sp.lambdify((xi, rho), P, "mpmath")
        def gm(da, db):
            x_, y_ = mp.mpf(sp.N(c, 120)) + da * hh, mp.mpf(sp.N(S, 120)) + db * hh
            return mp.diag([1, 1, Pf(x_, y_)])
        g0 = gm(0, 0)
        dmat = {0: (gm(1, 0) - gm(-1, 0)) / (2 * hh), 1: (gm(0, 1) - gm(0, -1)) / (2 * hh)}
        dg = [[[dmat[a][b, cc] for cc in range(3)] for b in range(3)] for a in (0, 1)] + [[[mp.mpf(0)] * 3 for _ in range(3)]]
        d2 = {(0, 0): (gm(1, 0) - 2 * g0 + gm(-1, 0)) / hh**2, (1, 1): (gm(0, 1) - 2 * g0 + gm(0, -1)) / hh**2,
              (0, 1): (gm(1, 1) - gm(1, -1) - gm(-1, 1) + gm(-1, -1)) / (4 * hh**2)}
        d2[(1, 0)] = d2[(0, 1)]
        zz = mp.zeros(3, 3)
        ddg = []
        for a in range(3):
            row = []
            for e in range(3):
                m_ = d2[(a, e)] if (a < 2 and e < 2) else zz
                row.append([[m_[b, cc] for cc in range(3)] for b in range(3)])
            ddg.append(row)
        Rf = ricci_numeric(g0, dg, ddg, -1 if MUT == "fd-gamma" else 1)
        worst_f = max(worst_f, max(abs(float(Rf[i, k] - mp.mpf(str(sp.N(truth[i, k], 40))))) for i in range(3) for k in range(3)))
    ok = worst_s < 1e-45 and worst_f < 1e-40 and nz >= 2
    check("ricci_planted", ok, f"3 planted blocks dxi^2 + drho^2 + P dphi^2 (flat, curved, P = -lam rho^2 with a quadratic lam), exact Ricci from "
          f"the closed form: symbolic route (Dtot, ricci_pt) error {worst_s:.1e}, finite-difference route error {worst_f:.1e}; "
          f"{nz} of 3 have a nonzero Ricci tensor")
    return ok


# ---------------------------------------------------------------------------------------------------------------
# The checks
# ---------------------------------------------------------------------------------------------------------------
def solve_angle(tag):
    c, S = ANGLES[tag]
    t = time.time()
    deg, jets, pole_ok = exact_jets(c, S)
    for d in jets:
        if MUT == "jet-shift":
            d["u3"] += mp.mpf(1) / 1000
        d["res"] = full_residual(c, S, d)
        d.update(classify(c, S, d))
    return {"tag": tag, "c": c, "S": S, "deg": deg, "jets": jets, "pole_ok": pole_ok, "time": time.time() - t}


def run_jets(tags):
    sols = {}
    for tg in tags:
        sols[tg] = solve_angle(tg)
        s = sols[tg]
        print(f"  angle {tg} = ({s['c']}, {s['S']}): degree {s['deg']}, real jets {len(s['jets'])} ({s['time']:.0f} s)", flush=True)
    return sols


def admissible(d):
    return d["ok_u1"] and d["ok_lam"] and d["rank2"]


def check_jets(sols):
    bad = [(tg, mp.nstr(d["res"], 3)) for tg, s in sols.items() for d in s["jets"] if d["res"] > mp.mpf(10) ** -80]
    adm = {tg: [d for d in s["jets"] if admissible(d)] for tg, s in sols.items()}
    n_all = sum(len(s["jets"]) for s in sols.values())
    check("jets_exact", not bad and n_all > 0,
          f"{len(sols)} angles: the real solutions of the 12 equations of #176 from the exact elimination (lex Groebner basis over Q in "
          f"(u0, k0), real roots isolated exactly) satisfy all 12 equations to below 1e-80 (at 110 digits): {n_all} real jets, "
          f"{sum(len(a) for a in adm.values())} with u1 != 0, lam != 0, rank N = 2; failures {bad}")
    degs = {tg: s["deg"] for tg, s in sols.items()}
    poles = {tg: s["pole_ok"] for tg, s in sols.items()}
    check("count12", all(v == 12 for v in degs.values()) and all(poles.values()),
          f"the genuine univariate factor has degree 12 at every angle (the complex solution count of #176, now over Q, real or not, "
          f"in the chart K1 = 1 with k2 = lx = 0 assumed): {sorted(set(degs.values()))}; at k0 u0 = 1 the cofactor of u1 in the A0 relation "
          f"has no real zero at any angle ({sum(poles.values())} of {len(poles)}), so removing that factor loses no real solution")
    return adm


def check_lie(sols, adm):
    mx, mn_fail, n = 0, 1e9, 0
    fR3 = _fR3()
    for tg, ds in adm.items():
        c, S = sols[tg]["c"], sols[tg]["S"]
        for d in ds:
            Wv = [d["u%d" % k] for k in range(4)]
            rel, klam, scl, res = t3.lie_numeric(fR3, sp.Integer(1), c, S, Wv, d["lam"])
            Wv2 = [Wv[0], Wv[1], Wv[2], Wv[3] + mp.mpf(1) / 1000]
            rel2, _, _, _ = t3.lie_numeric(fR3, sp.Integer(1), c, S, Wv2, d["lam"])
            d["lie"], d["lie2"], d["klam_fd"], d["klam_scale"] = rel, rel2, klam, scl
            mx = max(mx, float(rel))
            mn_fail = min(mn_fail, float(rel2))
            n += 1
    check("lie_independent", n > 0 and mx < 1e-60 and mn_fail > 1e-6,
          f"{n} jets: L_K M = 0 by lie_numeric (finite differences of M as a field at 120 digits, three_scalars.py, shares no code with the system): "
          f"largest relative size {mx:.1e}; at u3 + 1/1000 the smallest is {mn_fail:.1e}")


def check_algebraic(sols, adm):
    """form3 at the jets rounded to 55 digits."""
    R4 = t3.wall_frame(None)
    gm = sp.diag(1, 1, 1, 1) if MUT == "alg-eta" else t3.eta
    n, ok_all, rows = 0, True, []
    for tg, ds in adm.items():
        c, S = sols[tg]["c"], sols[tg]["S"]
        for d in ds:
            sub = {t3.RW: sp.Integer(1), t3.CC: c, t3.SS: S, t3.WJ[0]: rat(d["u0"]), t3.WJ[1]: rat(d["u1"]), t3.WJ[2]: rat(d["u2"])}
            res = t3.form3(R4.subs(sub), gm)
            hit = [x for x in res if abs(mp.mpf(sp.N(x["lam"], 60)) - d["lam"]) < mp.mpf(10) ** -40]
            pat = "A" if d["lam"] < 0 else "B"
            ok = len(hit) == 1 and hit[0]["rank"] == 3 and pat in hit[0]["pats"] and hit[0]["sig"] == ((2, 1) if pat == "A" else (1, 2))
            d["pattern"], d["sig"] = pat, (hit[0]["sig"] if hit else None)
            ok_all &= ok
            n += 1
            rows.append((tg, pat, hit[0]["sig"] if hit else None))
    check("algebraic", n > 0 and ok_all,
          f"form3 at the {n} jets rounded to 55 digits: lam is a real root of det(R - lam g) (to 1e-40), M has rank 3 and the inertia of the "
          f"pattern Lemma A fixes by the sign of lam (A = (2,1) for lam < 0, B = (1,2) for lam > 0); patterns {sorted(set((r[1], r[2]) for r in rows))}")


def check_lam_derivs(sols, adm):
    """The implicit derivatives of lam against finite differences of the root at two steps h and h/1000 (the error of a central
    difference falls as h^2, so a 10^6 drop shows the difference is truncation, not a disagreement), against the system's
    (lx, ly), and F_lam != 0 (a simple root, so the implicit function theorem applies)."""
    worst1, worst2, worst1s, worst2s, worst_sys, n, minFl = 0, 0, 0, 0, 0, 0, None
    F, Fl, _, _ = lam_symbolic()
    fFl = sp.lambdify([RW, CC, SS, *WJ[:3], LAM_], Fl, "mpmath")
    for tg, ds in adm.items():
        c, S = sols[tg]["c"], sols[tg]["S"]
        for d in ds[:2]:
            mp.mp.dps = 150
            pt = point_dict(c, S, d, mp.mpf(0))
            l1v, l2v = lam_jets_implicit(pt)
            for hh, which in ((mp.mpf(10) ** -30, 0), (mp.mpf(10) ** -33, 1)):
                Ric, dlam, d2lam = ricci_fd(c, S, d, mp.mpf(0), h=hh)
                e1 = max(abs(l1v[0] - dlam[0]), abs(l1v[1] - dlam[1]))
                e2 = max(abs(l2v[0][0] - d2lam[(0, 0)]), abs(l2v[1][1] - d2lam[(1, 1)]), abs(l2v[0][1] - d2lam[(0, 1)]))
                if which == 0:
                    worst1, worst2 = max(worst1, e1), max(worst2, e2)
                else:
                    worst1s, worst2s = max(worst1s, e1), max(worst2s, e2)
            worst_sys = max(worst_sys, abs(l1v[0]), abs(l1v[1] - d["ly"]))
            fl = abs(fFl(mp.mpf(1), mp.mpf(sp.N(c, 150)), mp.mpf(sp.N(S, 150)), d["u0"], d["u1"], d["u2"], d["lam"]))
            minFl = fl if minFl is None else min(minFl, fl)
            n += 1
    ok = n > 0 and worst1s < 1e-50 and worst2s < 1e-40 and worst1 < 1e-40 and worst1s < worst1 / 1e3 and worst_sys < 1e-50 and minFl > 1e-12
    check("lam_derivs", ok,
          f"{n} jets: the implicit-function derivatives of lam against finite differences of the root at 150 digits: first derivatives "
          f"{float(worst1):.1e} at h = 1e-30 and {float(worst1s):.1e} at h = 1e-33, second derivatives {float(worst2):.1e} and {float(worst2s):.1e} "
          f"(the h^2 fall: the difference is truncation); the first derivative equals the system's (lx, ly) = (0, ly) to {float(worst_sys):.1e}; "
          f"smallest |dF/dlam| (simple root) {float(minFl):.2e}")


def check_potential(sols, adm):
    worst, n, wfd = 0, 0, 0
    for tg, ds in adm.items():
        for d in ds:
            c, S = sols[tg]["c"], sols[tg]["S"]
            l1v, _ = lam_jets_implicit(point_dict(c, S, d, mp.mpf(0)))  # the implicit gradient of the root, not the system's unknowns
            Kxi = 1 - d["u0"] * d["k0"]  # K = k0 e0 + e1 in the frame, so K^xi = 1 - w k0; K^rho = k2 = 0
            k2 = mp.mpf(1) / 100 if MUT == "klam-shift" else mp.mpf(0)
            kl = Kxi * l1v[0] + k2 * l1v[1]
            worst = max(worst, abs(kl))
            wfd = max(wfd, abs(d["klam_fd"]) / d["klam_scale"])
            n += 1
    check("potential", n > 0 and worst < 1e-60 and wfd < 1e-40,
          f"{n} jets: K(lam) = K^xi d_xi lam + K^rho d_rho lam = 0 with the implicit-function gradient of lam (K^rho = 0, d_xi lam = 0) to {float(worst):.1e}; the finite-difference K(lam) of lie_numeric "
          f"relative to |lam|/r is below {float(wfd):.1e}. The potential stage holds at every jet")


U4_VALUES = [0, 1, 2]
COMPS = [(0, 0), (0, 1), (1, 1), (2, 2)]  # the other components vanish identically (phi independent, block diagonal)
SYM_ANGLES = {"a": (U4_VALUES, None), "b": ([0, 1], 2), "f": ([0, 1], 2)}  # exact route: u4 values, number of jets (None = all)


def jet_at(d, u4):
    """The jet; with the control u4-nonlin the u4 = 2 point has a shifted u3, so Ric is no longer affine in u4."""
    if MUT == "u4-nonlin" and u4 == 2:
        dd = dict(d)
        dd["u3"] = d["u3"] + mp.mpf(1) / 1000
        return dd
    return d


def vec(R):
    return [mp.mpf(str(sp.N(R[i, k], 80))) if isinstance(R, sp.MatrixBase) else R[i, k] for (i, k) in COMPS]


def affine_decomp(vs):
    """A, B of Ric = A + B u4 from the values at u4 = 0, 1, and the second difference when u4 = 2 is given."""
    A = vs[0]
    B = [x1 - x0 for x0, x1 in zip(vs[0], vs[1])]
    second = max(abs(x2 - 2 * x1 + x0) for x0, x1, x2 in zip(*vs[:3])) if len(vs) > 2 else None
    return A, B, second


def min_over_u4(A, B):
    """u4 minimizing |A + B u4|_2 and the minimum (zero iff some u4 makes all components vanish)."""
    bb = sum(b * b for b in B)
    if bb == 0:
        return mp.mpf(0), mp.sqrt(sum(a * a for a in A))
    u = -sum(a * b for a, b in zip(A, B)) / bb
    return u, mp.sqrt(sum((a + b * u) ** 2 for a, b in zip(A, B)))


def run_ricci(sols, adm, quick=False):
    rows = []
    for tg, ds in adm.items():
        c, S = sols[tg]["c"], sols[tg]["S"]
        sym_u4, nsym = SYM_ANGLES.get(tg, ([], 0))
        if quick:
            sym_u4, nsym = U4_VALUES, 1
        for k, d in enumerate(ds[:1] if quick else ds):
            t = time.time()
            flat = MUT == "ric-flat-sub"
            slices = [0] + ([1] if abs(1 - d["u0"] * d["k0"]) > 1e-3 else [])
            row = {"tag": tg, "jet": d, "slices": {}}
            for j in slices:
                fd = [vec(ricci_fd(c, S, jet_at(d, u4), mp.mpf(u4), j, flat)[0]) for u4 in U4_VALUES]
                A, B, second = affine_decomp(fd)
                u4s, res = min_over_u4(A, B)
                ent = {"A": A, "B": B, "fd_affine_err": second, "u4_star": u4s, "res": res,
                       "norm_A": mp.sqrt(sum(a * a for a in A)), "norm_B": mp.sqrt(sum(b * b for b in B)),
                       "zero_cross": [(-a / b) if abs(b) > mp.mpf(10) ** -20 else None for a, b in zip(A, B)],
                       "sym_diff": None, "sym_affine_err": None}
                if j == 0 and (nsym is None or k < nsym) and sym_u4:
                    sy = [vec(ricci_symbolic(c, S, jet_at(d, u4), u4, j, flat)[0]) for u4 in sym_u4]
                    As, Bs, secs = affine_decomp(sy)
                    ent["sym_diff"] = max(abs(x - y) for x, y in zip(As + Bs, A + B))
                    ent["sym_affine_err"] = secs
                row["slices"][j] = ent
            row["time"] = time.time() - t
            rows.append(row)
            print(f"  ricci {tg} jet k0 = {mp.nstr(d['k0'], 8)}: slices {sorted(row['slices'])}, exact route "
                  f"{'yes' if row['slices'][0]['sym_diff'] is not None else 'no'} ({row['time']:.0f} s)", flush=True)
    return rows


def report_ricci(rows):
    n = len(rows)
    ents = [s for r in rows for s in r["slices"].values()]
    affd = max(float(s["fd_affine_err"]) for s in ents)
    syms = [s for s in ents if s["sym_diff"] is not None]
    affs = max([float(s["sym_affine_err"]) for s in syms if s["sym_affine_err"] is not None] or [0.0])
    rd = max([float(s["sym_diff"]) for s in syms] or [0.0])
    scale = max(float(max(s["norm_A"], s["norm_B"])) for s in ents)
    check("ric_affine", n > 0 and affd < 1e-40 and affs < 1e-45 and any(s["sym_affine_err"] is not None for s in syms),
          f"{n} jets, {len(ents)} slice blocks: Ric(u4) at u4 = 0, 1, 2 is affine; the second difference is at most {affd:.1e} by finite "
          f"differences (all blocks) and {affs:.1e} by the exact route ({len(syms)} blocks)")
    minres = min(float(s["res"]) for s in ents)
    minrel = min(float(s["res"] / s["norm_A"]) for s in ents)
    check("wall_ricci", n > 0 and rd < 1e-40 and minres > 1e-12 and len(syms) > 0,
          f"{n} jets, {len(ents)} slice blocks: the exact route (ricci_pt, jets rounded to 55 digits, {len(syms)} blocks) and the finite-difference "
          f"route agree on A and B to {rd:.1e}; the least-squares residual min over u4 of |Ric|_2, in units r = 1, is at least {minres:.2e} "
          f"over all blocks ({minrel:.2e} relative to |A|); zero would mean a u4 makes the block flat. Largest |A|, |B| {scale:.2e}")
    return minres


# ---------------------------------------------------------------------------------------------------------------
# The numerical multistart on the full 9-unknown system (independent cross-check of the exact list)
# ---------------------------------------------------------------------------------------------------------------
def multistart(c, S, nstart, seed):
    from scipy.optimize import least_squares
    eqs = [e.subs({K1: 1, L.CC: c, L.SS: S}) for _, e in L.eq_list()]
    f = sp.lambdify([FULL], eqs, "numpy")
    R3 = t3.wall_frame(None)[:3, :3]
    fR3n = sp.lambdify((t3.RW, t3.CC, t3.SS, t3.WJ[0], t3.WJ[1], t3.WJ[2]), R3, "numpy")
    Jf = sp.lambdify([FULL], sp.Matrix(eqs).jacobian(FULL), "numpy")
    rng = np.random.default_rng(seed)
    found = []
    for _ in range(nstart):
        sg = rng.choice([-1.0, 1.0], 9)
        x0 = sg * 10 ** rng.uniform([-1, -1, -1, -1, -2, -2, -2, -1, -2], [1.5, 2, 2.5, 3.5, 2, 2.5, 2.5, 0.5, 0])  # log-uniform scales
        try:
            r = least_squares(lambda x: np.array(f(x), float), x0, jac=lambda x: np.array(Jf(x), float), xtol=1e-15, ftol=1e-15,
                              gtol=1e-15, max_nfev=200)
        except Exception:
            continue
        if r.cost > 1e-20:
            continue
        x = r.x
        if abs(x[1]) < 1e-3 or abs(x[4]) < 1e-3:
            continue
        Nn = np.array(fR3n(1.0, float(c), float(S), x[0], x[1], x[2]), float) - x[4] * np.diag([-1.0, 1, 1])
        if sorted(abs(np.linalg.eigvalsh(Nn)))[1] < 1e-4:
            continue
        if not any(np.allclose(x, y, rtol=1e-5, atol=1e-6) for y in found):
            found.append(x)
    return found


def check_multistart(sols, adm, tags, nstart):
    summary, extra = [], []
    for tg in tags:
        c, S = sols[tg]["c"], sols[tg]["S"]
        ex = [d for d in adm[tg]]
        if MUT == "ms-drop" and ex:  # drops a jet the multistart reaches (the one with the smallest |k0|)
            ex = [d for d in ex if d is not min(ex, key=lambda q: abs(q["k0"]))]
        fnd = multistart(c, S, nstart, seed=469 + ord(tg))
        exact_vecs = [np.array([float(d["u0"]), float(d["u1"]), float(d["u2"]), float(d["u3"]), float(d["lam"]), 0.0, float(d["ly"]),
                                float(d["k0"]), 0.0]) for d in ex]
        hit = [any(np.allclose(x, y, rtol=1e-5, atol=1e-6) for y in exact_vecs) for x in fnd]
        miss = [k for k, hh in enumerate(exact_vecs) if not any(np.allclose(fnd_, exact_vecs[k], rtol=1e-5, atol=1e-6) for fnd_ in fnd)]
        extra += [x for x, hh in zip(fnd, hit) if not hh]
        summary.append((tg, len(fnd), sum(hit), len(exact_vecs), len(miss)))
    reached = sum(x[2] for x in summary)
    total = sum(x[3] for x in summary)
    check("multistart", not extra and reached >= 1 and 2 * reached >= total,
          f"{nstart} random starts per angle on the full system (9 unknowns, 12 equations, K1 = 1, no k2 = lx = 0 assumed), solutions with "
          f"u1, lam != 0: (angle, found, matching the exact list, exact list size, exact jets not reached) {summary}; found but not in the exact "
          f"list: {len(extra)}; exact jets reached {reached} of {total}")
    return summary


# ---------------------------------------------------------------------------------------------------------------
def save_raw(sols, rows, minres):
    os.makedirs(RAW, exist_ok=True)
    with open(os.path.join(RAW, "jets.jsonl"), "w") as fh:
        for tg, s in sols.items():
            for d in s["jets"]:
                rec = {"angle": tg, "c": str(s["c"]), "S": str(s["S"])}
                rec.update({k: mp.nstr(v, 60) for k, v in d.items() if isinstance(v, mp.mpf)})
                rec.update({k: (v if isinstance(v, (bool, tuple, int)) else str(v)) for k, v in d.items() if not isinstance(v, mp.mpf)})
                fh.write(json.dumps(rec, default=str) + "\n")
    with open(os.path.join(RAW, "ricci.jsonl"), "w") as fh:
        for r in rows:
            for j, s in r["slices"].items():
                rec = {"angle": r["tag"], "k0": mp.nstr(r["jet"]["k0"], 30), "slice_j": j,
                       "A": [mp.nstr(x, 40) for x in s["A"]], "B": [mp.nstr(x, 40) for x in s["B"]], "u4_star": mp.nstr(s["u4_star"], 20),
                       "res": mp.nstr(s["res"], 20), "zero_cross": [None if z is None else mp.nstr(z, 15) for z in s["zero_cross"]]}
                fh.write(json.dumps(rec) + "\n")


def table(rows):
    print("\n  Ric = A + B u4 on the slice t = const (j = 0); components (xi xi, xi rho, rho rho, phi phi). u4 values that zero each component:")
    print("  angle    k0        lam        u4* (least squares)   min |Ric|_2   |A|        |B|        u4 where each component vanishes")
    for r in rows:
        s = r["slices"][0]
        d = r["jet"]
        zc = ", ".join("-" if z is None else mp.nstr(z, 5) for z in s["zero_cross"])
        print(f"  {r['tag']:<6} {mp.nstr(d['k0'], 6):>9} {mp.nstr(d['lam'], 6):>10} {mp.nstr(s['u4_star'], 8):>14} "
              f"{mp.nstr(s['res'], 4):>14} {mp.nstr(s['norm_A'], 4):>10} {mp.nstr(s['norm_B'], 4):>10}   {zc}")


def fin():
    nf = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(nf)} passed, {len(nf)} failed {nf}. {time.time() - T0:.0f} s", flush=True)
    return nf


def run_controls(argv):
    """Runs every control as its own process, three at a time (nice 10 is inherited), and reads its exit code and failed checks."""
    print("== Controls: each mutation must make its target checks fail ==", flush=True)
    names = list(MUTATIONS)
    procs, results = {}, {}
    pending = list(names)
    t = {}
    while pending or procs:
        while pending and len(procs) < 3:
            nm = pending.pop(0)
            procs[nm] = subprocess.Popen([sys.executable, os.path.abspath(__file__), f"--mutate={nm}"] + [a for a in argv if a.startswith("--raw")],
                                         stdout=subprocess.PIPE, text=True)
            t[nm] = time.time()
        for nm, pr in list(procs.items()):
            if pr.poll() is not None:
                out = pr.stdout.read()
                failed = [ln.split("]")[1].split(":")[0].strip() for ln in out.splitlines() if ln.startswith("[FAIL]")]
                results[nm] = (pr.returncode, failed, time.time() - t[nm])
                del procs[nm]
        time.sleep(1)
    bad = []
    for nm in names:
        rc, failed, dt = results[nm]
        targets, what = MUTATIONS[nm]
        fired = rc == 1 and all(tg in failed for tg in targets)
        print(f"[{'FIRED' if fired else 'NOT FIRED'}] --mutate={nm} ({what}): exit {rc}, failed {failed} ({dt:.0f} s)", flush=True)
        if not fired:
            bad.append(nm)
    print("controls: all fired" if not bad else f"controls not fired: {bad}")
    return bad


def main():
    global MUT, RAW
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    MUT = opts.get("mutate")
    if MUT is not None and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT!r}. Known: {', '.join(MUTATIONS)}")
    L.MUT = MUT if MUT in ("lie-sign",) else None
    if MUT == "lie-dk":
        t3.MUT = "lie-dk"
    RAW = os.path.expanduser(opts.get("raw", RAW))
    print(f"closure_jets469.py, issue #469. sympy {sp.__version__}, mpmath {mp.__version__}, python {sys.version.split()[0]}. "
          f"mutation: {MUT or 'none'}" + (f" ({MUTATIONS[MUT][1]})" if MUT else ""), flush=True)
    if "controls" in opts:
        return 1 if run_controls(sys.argv[1:]) else 0
    quick = MUT is not None
    tags = CONTROL_ANGLES if quick else list(GENERIC) + ["g"]
    target = MUTATIONS[MUT][0][0] if quick else None

    print("\n== 1. The real jets of #176, exactly ==")
    sols = run_jets(tags)
    adm = check_jets(sols)
    ms_tags = tags if quick else ["a", "b", "f", "h"]
    ms_n = 300 if quick else 800
    if quick and target in ("jets_exact", "count12"):
        return 1 if fin() else 0
    if quick and target == "multistart":
        check_multistart(sols, adm, ms_tags, ms_n)
        return 1 if fin() else 0
    print("\n== 2. Planted truth for the Ricci routes ==")
    check_ricci_planted()
    if quick and target == "ricci_planted":
        return 1 if fin() else 0
    print("\n== 3. The stages at the jets ==")
    check_lie(sols, adm)
    if quick and target == "lie_independent":
        return 1 if fin() else 0
    check_algebraic(sols, adm)
    if quick and target == "algebraic":
        return 1 if fin() else 0
    check_lam_derivs(sols, adm)
    if quick and target == "lam_derivs":
        return 1 if fin() else 0
    check_potential(sols, adm)
    if quick and target == "potential":
        return 1 if fin() else 0
    print("\n== 4. Closure: the flatness of the 3D quotient block with u4 free ==")
    rows = run_ricci(sols, adm, quick)
    minres = report_ricci(rows)
    if quick and target in ("ric_affine", "wall_ricci"):
        return 1 if fin() else 0
    table(rows)
    print("\n== 5. Numerical multistart on the full system ==")
    check_multistart(sols, adm, ms_tags, ms_n)
    nf = fin()
    save_raw(sols, rows, minres)
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
