#!/usr/bin/env python3
"""Three mixed-sign scalars on the wall at lambda != 0: the closure sub-test L_K M = 0 (issue #176).

At a root lambda != 0 of det(R - lambda g) with rank M = 3 for M = R - lambda g, M = N (+) (-lambda rho^2 dphi^2) with N of
rank 2 on the orbit space (t, xi, rho), and the kernel K of M lies in it. Closure needs L_K M = 0 and flatness of the
quotient (three_scalars.md, Lemma C). This script decides the first condition for an arbitrary wall profile w(r).

    form        M K = 0 gives M_cb d_a K^c = -K^c d_a M_cb, so (L_K M)_ab = -K^c (d_a M_bc + d_b M_ac - d_c M_ab). No d K and
                no d lambda from the implicit function theorem: d_a lambda is an unknown, tied to the rest by
                K^b K^c d_a M_bc = 0 (the contraction of d_a (M K) = 0 with K).
    system      at one point (r = 1, angle c = cos theta, S = sin theta) the unknowns are the jets u_k = r^k w^(k), k <= 3, lambda,
                (d_xi lambda, d_rho lambda) and K in P^2, the equations N K = 0, K^b K^c d_a M_bc = 0 and L_K M = 0. Weights
                (r = 1, w^(k) = -k, lambda = -2) make r = 1 lose nothing. The saturations are u1 != 0, lambda != 0 and
                rank N = 2 (a principal 2 x 2 minor of N is nonzero in the chart K_i = 1 of K).
    decision    over F_p the system has finitely many solutions u at a fixed angle (Singular `std`), and the finite sets of two
                angles with different c^2 are disjoint. A jet u with u1 != 0 that satisfies L_K M = 0 on an interval of theta
                would lie in two of them. With z = c^2 a ring variable the system has dimension 1, so only finitely many angles
                have an infinite fiber. By the weights, a profile's jets u(r) would stay in one finite set, so w' = 0.

    python3 three_scalars_lambda.py                 verify: checks, planted cases, stored Singular logs (no Singular), controls
    python3 three_scalars_lambda.py --compute[=NAMES]  run Singular on the cases (not the zvar ones by default), logs to RAW
    --no-controls   the checks alone
    python3 three_scalars_lambda.py --mutate=NAME   one control (its target checks must fail, exit 1)
    --raw=DIR   the raw folder (default ~/Source/negative-mass-raw/I176-rpi5)

Imported read-only from three_scalars.py: `wall_frame`, `D_jets`, `lie_numeric`, `lie_K`, `kernel`, `planted_geometry`, `warp`,
`simp_r`, `Dnew` and the symbols RW, CC, SS, WJ, L, Lo. The L_K M function, the system, the Singular driver and the checks are new.
"""
import hashlib
import os
import random
import re
import subprocess
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import three_scalars as t3  # noqa: E402

MUT = None
RESULTS = []
RAW = os.path.expanduser("~/Source/negative-mass-raw/I176-rpi5")
T0 = time.time()


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# L_K M from M and K alone. D[a] is d_a on expressions, None for a direction of symmetry. Valid where M K = 0 as a field.
# ---------------------------------------------------------------------------------------------------------------
def lie_christoffel(M, K, D):
    n = M.shape[0]
    sg = 1 if MUT == "lie-sign" else -1

    def d(a, e):
        return sp.Integer(0) if D[a] is None else D[a](e)
    return sp.Matrix(n, n, lambda a, b: -sum(K[c] * (d(a, M[b, c]) + d(b, M[a, c]) + sg * d(c, M[a, b])) for c in range(n)))


def planted_blocks():
    """P2 (cosh warp, lam = -3, L_K M = 0 by construction) and D2 (warp off shell) as the checks of three_scalars.py build
    them: M = R - lam g in the sheared coordinates (T, R, Th, L), K from the adjugate. Returns, per kind, (M, K, D)."""
    out = {}
    for kind in ("P2", "D2"):
        kk = "D2" if (kind == "P2" and MUT == "p2-offshell") else kind
        onshell = MUT == "d2-onshell" and kind == "D2"
        a, s, lam0, kap = t3.warp(kk, onshell)
        g, Ric, _ = t3.planted_geometry(a, 0, False)
        al = a.subs(t3.Lo, t3.L)
        lam_expr = t3.simp_r(sp.Integer(lam0) if kk != "D2" else -3 * t3.Dnew(t3.Dnew(al, 3), 3) / al)
        M = (Ric - lam_expr * g).applyfunc(t3.simp_r)
        K, _ = t3.kernel(M, t3.simp_r)
        out[kind] = (M, K, [lambda e, k=k: t3.Dnew(e, k) for k in range(4)])
    return out


def planted_checks():
    blk = planted_blocks()
    res = {}
    for kind, (M, K, D) in blk.items():
        LKc = lie_christoffel(M, K, D).applyfunc(t3.simp_r)
        LKd = t3.lie_K(M, K, t3.Dnew, t3.simp_r)
        res[kind] = (all(t3.simp_r(x) == 0 for x in M * K), all(x == 0 for x in LKc), all(x == 0 for x in LKd),
                     all(t3.simp_r(x - y) == 0 for x, y in zip(LKc, LKd)))
    rootP, zeroP, dzeroP, eqP = res["P2"]
    rootD, zeroD, dzeroD, eqD = res["D2"]
    check("planted_pass", rootP and zeroP and dzeroP,
          f"P2 (cosh warp, lam = -3): M K = 0 {rootP}, L_K M = 0 by the Christoffel form {zeroP} and by the Lie derivative {dzeroP}")
    check("planted_reject", rootD and not zeroD and not dzeroD,
          f"D2 (warp off shell): M K = 0 {rootD}, L_K M = 0 by the Christoffel form {zeroD} and by the Lie derivative {dzeroD}")
    check("formula_direct", eqP and eqD, f"the Christoffel form equals K^a d_a M + M d K + M d K on P2 {eqP} and on D2 {eqD}")


# ---------------------------------------------------------------------------------------------------------------
# The wall system. Coordinates (t, xi, rho, phi), frame e_0 = d_t - w d_xi, e_1 = d_xi, e_2 = d_rho, e_3 = d_phi / rho.
# ---------------------------------------------------------------------------------------------------------------
RW, CC, SS, WJ = t3.RW, t3.CC, t3.SS, t3.WJ
LAM, LX, LY, K0, K1, K2 = sp.symbols("lam lx ly k0 k1 k2")
UU = sp.symbols("u0:4")
WE = sp.Symbol("wE")  # w inside the coordinate frame; a symbol of its own so that a control can freeze it
_WALL = {}


def wall_system():
    """Equations at a general r (before r = 1), in r, c, S, W0..W3, lam, lx = d_xi lam, ly = d_rho lam, K = (k0, k1, k2) in
    the frame. Returns a dict with 'A' (N K = 0), 'B' (L_K M, ten components a <= b), 'C' (K^b K^c d_a M_bc, a = xi, rho) and
    the matrices N and M."""
    if "sys" in _WALL and _WALL["mut"] == MUT:
        return _WALL["sys"]
    R3 = t3.wall_frame(None)[:3, :3]
    eta3 = sp.diag(-1, 1, 1)
    wf = WE if MUT == "wall-dE" else WJ[0]  # the control freezes w in the coordinate frame, so that d w is dropped
    Ep = sp.Matrix([[1, 0, 0], [wf, 1, 0], [0, 0, 1]])
    N = R3 - LAM * eta3
    M = sp.zeros(4, 4)
    M[:3, :3] = (Ep.T * N * Ep).applyfunc(sp.expand)
    M[3, 3] = -LAM * (RW * SS) ** 2

    def Dc(F, a):
        dr, dth = t3.D_jets(F, 1), t3.D_jets(F, 2)
        if a == 1:
            return CC * dr - SS / RW * dth + LX * sp.diff(F, LAM)
        return SS * dr + CC / RW * dth + LY * sp.diff(F, LAM)
    D = [None, lambda e: Dc(e, 1), lambda e: Dc(e, 2), None]
    Kc = [K0, K1 - wf * K0, K2, 0]
    LK = lie_christoffel(M, Kc, D)
    Kf = sp.Matrix([K0, K1, K2])
    dM = [sp.zeros(4, 4)] + [M.applyfunc(D[a]) for a in (1, 2)] + [sp.zeros(4, 4)]
    A = list(N * Kf)
    B = [LK[a, b] for a in range(4) for b in range(a, 4)]
    C = [sum(Kc[b] * Kc[c] * dM[a][b, c] for b in range(4) for c in range(4)) for a in (1, 2)]
    unfreeze = {WE: WJ[0]}
    out = {"A": [e.subs(unfreeze) for e in A], "B": [e.subs(unfreeze) for e in B], "C": [e.subs(unfreeze) for e in C],
           "N": N, "M": M.subs(unfreeze)}
    _WALL.update({"sys": out, "mut": MUT})
    return out


def at_unit_r(e):
    """r = 1 and the jets named u_k."""
    return sp.expand(sp.sympify(e).subs({RW: 1}).subs({WJ[k]: UU[k] for k in range(4)}))


_EQ = {}


def eq_list(sysd=None):
    """The named equations at r = 1: [(name, expr)], zero ones dropped. B components follow (a, b), a <= b, over (t, xi, rho, phi)."""
    if sysd is None and _EQ.get("mut", 0) == MUT and "eqs" in _EQ:
        return _EQ["eqs"]
    sysd = sysd or wall_system()
    idx = [(a, b) for a in range(4) for b in range(a, 4)]
    nm = {0: "t", 1: "x", 2: "r", 3: "p"}
    out = [(f"A{i}", at_unit_r(e)) for i, e in enumerate(sysd["A"])]
    out += [(f"B{nm[a]}{nm[b]}", at_unit_r(e)) for (a, b), e in zip(idx, sysd["B"])]
    out += [(f"C{nm[a]}", at_unit_r(e)) for a, e in zip((1, 2), sysd["C"])]
    res = [(n, e) for n, e in out if e != 0]
    _EQ.update({"mut": MUT, "eqs": res})
    return res


def wall_weights():
    """Homogeneity: with W_k = u_k r^-k, lam = mu r^-2, d lam = nu r^-3 every equation at r equals r^m times itself at r = 1."""
    sysd = wall_system()
    wl = 1 if MUT == "weights-bad" else 2
    rng = random.Random(176)
    allok, ms = True, []
    eqs = [(f"A{i}", e) for i, e in enumerate(sysd["A"])] + [(f"B{i}", e) for i, e in enumerate(sysd["B"])] + \
        [(f"C{i}", e) for i, e in enumerate(sysd["C"])]
    for name, e in eqs:
        if e == 0:
            continue
        found = set()
        for _ in range(3):
            vals = {x: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for x in [*UU, LAM, LX, LY, K0, K1, K2]}
            cs = rng.choice([(3, 4), (5, 12), (8, 15)])
            cv, sv = sp.Rational(cs[0], 5 if cs[1] == 4 else (13 if cs[1] == 12 else 17)), sp.Rational(cs[1], 5 if cs[1] == 4 else (13 if cs[1] == 12 else 17))
            base = e.subs({RW: 1}).subs({WJ[k]: vals[UU[k]] for k in range(4)}).subs({LAM: vals[LAM], LX: vals[LX], LY: vals[LY],
                                                                               K0: vals[K0], K1: vals[K1], K2: vals[K2]})
            base = base.subs({CC: cv, SS: sv})
            for rv in (2, 3):
                rr = sp.Integer(rv)
                sc = e.subs({RW: rr}).subs({WJ[k]: vals[UU[k]] * rr ** (-k) for k in range(4)})
                sc = sc.subs({LAM: vals[LAM] * rr ** (-wl), LX: vals[LX] * rr ** (-wl - 1), LY: vals[LY] * rr ** (-wl - 1),
                              K0: vals[K0], K1: vals[K1], K2: vals[K2]}).subs({CC: cv, SS: sv})
                if base == 0:
                    found.add(("zero", sc == 0))
                else:
                    q = sp.nsimplify(sc / base)
                    m = sp.log(q, rr)
                    found.add(("m", int(m) if m.is_integer else None))
        ok = len(found) == 1 and next(iter(found))[0] == "m" and next(iter(found))[1] is not None
        ms.append((name, next(iter(found))[1] if ok else None))
        allok &= ok
    return allok, ms


# ---------------------------------------------------------------------------------------------------------------
# The same equations against lie_numeric of three_scalars.py, which differences M as a field at 120 digits
# ---------------------------------------------------------------------------------------------------------------
def _lam_roots(R3, pt, W):
    """Real roots lam != 0 of det(R3 - lam eta3) at the exact point, as floats at 60 digits."""
    P = sp.Poly(sp.expand((R3 - t3.lam * sp.diag(-1, 1, 1)).det(method="berkowitz")).subs(pt), t3.lam)
    return [sp.re(r) for r in P.nroots(n=60, maxsteps=400) if abs(sp.im(r)) < 1e-40 and abs(r) > 1e-12]


def wall_vs_fd(samples):
    """At each sample (r0, c, S, [W0..W3]) and each root lam != 0: L_K M and K(lam) from the equations of the system (K from N,
    d lam from the K K d M = 0 equations) against lie_numeric. Returns rows (rel_mine, rel_fd, K(lam) mine, fd, scale)."""
    sysd = wall_system()
    R3 = t3.wall_frame(None)[:3, :3]
    mp.mp.dps = 60
    args = [RW, CC, SS, *WJ[:4], LAM, LX, LY, K0, K1, K2]
    fB = sp.lambdify(args, sysd["B"], "mpmath")
    fC = sp.lambdify(args, sysd["C"], "mpmath")
    fM = sp.lambdify(args, sysd["M"], "mpmath")
    fR3 = sp.lambdify((RW, CC, SS, WJ[0], WJ[1], WJ[2]), R3, "mpmath")
    fN = sp.lambdify([RW, CC, SS, *WJ[:4], LAM], sysd["N"], "mpmath")
    idx = [(a, b) for a in range(4) for b in range(a, 4)]
    rows = []
    for (r0, cc, ss, Wv) in samples:
        pt = {RW: r0, CC: cc, SS: ss}
        pt.update({WJ[k]: Wv[k] for k in range(4)})
        for lr in _lam_roots(R3, pt, Wv):
            num = [mp.mpf(sp.N(x, 60)) for x in (r0, cc, ss, *Wv)]
            Nn = fN(*num, mp.mpf(lr))
            ev, V = mp.eigsy(mp.matrix(Nn))
            kk = min(range(3), key=lambda i: abs(ev[i]))
            K = V[:, kk] / mp.norm(V[:, kk])
            base = num + [mp.mpf(lr)]
            c0 = fC(*base, 0, 0, *K)
            cx = fC(*base, 1, 0, *K)
            cy = fC(*base, 0, 1, *K)
            lx = -c0[0] / (cx[0] - c0[0])
            ly = -c0[1] / (cy[1] - c0[1])
            full = base + [lx, ly, *K]
            Bv = fB(*full)
            LK = mp.zeros(4, 4)
            for (a, b), v in zip(idx, Bv):
                LK[a, b] = LK[b, a] = v
            Mn = mp.matrix(fM(*full))
            r_, c_, s_ = num[0], num[1], num[2]
            Jm = mp.matrix([[1, 0, 0, 0], [0, c_, -r_ * s_, 0], [0, s_, r_ * c_, 0], [0, 0, 0, 1]])
            LKp, Mp = Jm.T * LK * Jm, Jm.T * Mn * Jm
            Kx = K[1] - num[3] * K[0]
            Kcart = mp.matrix([K[0], Kx, K[2], 0])
            Kp = mp.inverse(Jm) * Kcart
            mx = lambda A: max(abs(A[i, j]) for i in range(A.rows) for j in range(A.cols))
            rel_mine = mx(LKp) * r_ / (max(abs(x) for x in Kp) * mx(Mp))
            klam_mine = Kx * lx + K[2] * ly
            rel_fd, klam_fd, scl, _res = t3.lie_numeric(fR3, r0, cc, ss, list(Wv), lr)
            rows.append((rel_mine, rel_fd, klam_mine, klam_fd, scl))
    return rows


def wall_vs_fd_samples():
    rng = random.Random(176)
    out = []
    for _ in range(8):
        cs = rng.choice([(3, 4, 5), (5, 12, 13), (8, 15, 17), (20, 21, 29)])
        sgn = rng.choice([1, -1])
        out.append((sp.Rational(rng.randint(2, 9), rng.randint(2, 4)), sp.Rational(sgn * cs[0], cs[2]), sp.Rational(cs[1], cs[2]),
                    [sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(4)]))
    rr = RW
    for vv, (r0, cc, ss) in ((sp.Rational(7, 4), (1, sp.Rational(3, 5), sp.Rational(4, 5))),
                             (sp.Rational(1, 2), (sp.Rational(3, 2), sp.Rational(5, 13), sp.Rational(12, 13))),
                             (sp.Integer(3), (1, sp.Rational(-4, 5), sp.Rational(3, 5)))):
        wexp = vv * (1 - (1 - rr**2 / 4)**3)
        out.append((sp.Rational(r0), cc, ss, [sp.diff(wexp, rr, k).subs(rr, r0) for k in range(4)]))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Solutions of the system at one angle. At theta_0 = (3/5, 4/5), K_1 = 1, the system has finitely many solutions; two are real
# with u1 != 0 and lam != 0 (found from random starts in RAW/dev/, here only the seeds). They are refined at 80 digits and
# handed to lie_numeric, which knows nothing of the polynomial system: L_K M = 0 there to 1e-60, and a nearby jet fails.
# ---------------------------------------------------------------------------------------------------------------
ANGLE_A = (sp.Rational(3, 5), sp.Rational(4, 5))
FREE = [*UU, LAM, LX, LY, K0, K2]  # K1 = 1
SEEDS = [[1.37091045, 2.00957444, -4.01896729, 17.68956084, -0.05626449, 0.0, 3.22414232, -0.0311538, 0.0],
         [0.78940104, 0.67217975, -1.17883494, 3.80419472, 0.046716, 0.0, 0.20031813, -0.30120868, 0.0]]


def system_at(c, S, chart=1, sat=True):
    """The equations at the angle (c, S) in the chart K_chart = 1 as sympy expressions, with the mutation of the system."""
    eqs = [e.subs({CC: c, SS: S}) for _, e in eq_list()]
    if MUT == "sys-drop":  # drops the term of the (t, t) equation that holds the third jet
        idx = [i for i, (n, _) in enumerate(eq_list()) if n == "Btt"][0]
        e = sp.expand(eqs[idx])
        eqs[idx] = sp.expand(e - sum(t_ for t_ in sp.Add.make_args(e) if t_.has(UU[3])))
    return [sp.expand(e) for e in eqs]


def pointwise_solutions():
    c, S = ANGLE_A
    eqs = [e.subs(K1, 1) for e in system_at(c, S)]
    mp.mp.dps = 80
    F = sp.lambdify([FREE], eqs, "mpmath")
    Jm = sp.lambdify([FREE], sp.Matrix(eqs).jacobian(FREE), "mpmath")
    R3 = t3.wall_frame(None)[:3, :3]
    fR3 = sp.lambdify((RW, CC, SS, WJ[0], WJ[1], WJ[2]), R3, "mpmath")
    rows = []
    for sd in SEEDS:
        x = mp.matrix([mp.mpf(v) for v in sd])
        for _ in range(40):
            f, J = mp.matrix(F(list(x))), mp.matrix(Jm(list(x)))
            dx = mp.lu_solve(J.T * J + mp.mpf(10) ** -40 * mp.eye(len(FREE)), -J.T * f)  # damped, so a mutated system runs on
            x += dx
            if mp.norm(dx) < mp.mpf(10) ** -70:
                break
        resid = mp.norm(mp.matrix(F(list(x))))
        d = dict(zip(FREE, x))
        Wv = [d[UU[k]] for k in range(4)]
        rel, klam, scl, _ = t3.lie_numeric(fR3, sp.Integer(1), c, S, Wv, d[LAM])
        Wv2 = [Wv[0], Wv[1], Wv[2], Wv[3] + mp.mpf(1) / 1000]
        rel2, _, _, _ = t3.lie_numeric(fR3, sp.Integer(1), c, S, Wv2, d[LAM])
        Nn = mp.matrix(fR3(sp.Integer(1), c, S, *Wv[:3])) - d[LAM] * mp.diag([-1, 1, 1])
        ev = [x for x in mp.eigsy(Nn, eigvals_only=True) if abs(x) > mp.mpf(10) ** -30] + [-d[LAM]]
        d["inertia"] = (sum(1 for x in ev if x > 0), sum(1 for x in ev if x < 0))
        rows.append((resid, rel, rel2, d))
    return rows


# ---------------------------------------------------------------------------------------------------------------
# Singular cases. Every case is a text generated here, stored in RAW/singular/<name>.sing with its hash checked, and its output
# is read from RAW/logs/<name>.log. Verify mode never runs Singular. All Singular runs are one process at nice 10.
# ---------------------------------------------------------------------------------------------------------------
PRIMES = [32003, 65521, 1000003, 2147483629]
ZPRIMES = [32003, 65521]
R_ = sp.Rational
ANGLES = {"a": (R_(3, 5), R_(4, 5)), "b": (R_(4, 5), R_(3, 5)), "f": (R_(5, 13), R_(12, 13)), "h": (R_(8, 17), R_(15, 17)),
          "i": (R_(12, 13), R_(5, 13)), "j": (R_(7, 25), R_(24, 25)), "k": (R_(20, 29), R_(21, 29)), "m": (R_(9, 41), R_(40, 41)),
          "n": (R_(28, 53), R_(45, 53)), "o": (R_(11, 61), R_(60, 61)), "q": (R_(33, 65), R_(56, 65)), "r": (R_(16, 65), R_(63, 65)),
          "v": (R_(36, 85), R_(77, 85)), "w": (R_(13, 85), R_(84, 85)), "g": (R_(-3, 5), R_(4, 5)), "e": (R_(0), R_(1))}
GENERIC = "abfhijkmnoqrvw"  # c != 0, pairwise different c^2; g is the mirror of a (same c^2), e the equator
VARS1 = ["u0", "u1", "u2", "u3", "lam", "lx", "ly", "k0", "k1", "k2", "s", "t", "l"]
SV = {"u0": UU[0], "u1": UU[1], "u2": UU[2], "u3": UU[3], "lam": LAM, "lx": LX, "ly": LY, "k0": K0, "k1": K1, "k2": K2,
      "s": sp.Symbol("s"), "t": sp.Symbol("t"), "l": sp.Symbol("l")}


def sing_poly(e, vs):
    """A polynomial with rational coefficients cleared to integers, in Singular syntax."""
    P = sp.Poly(sp.sympify(e), *vs)
    den = sp.ilcm(*[sp.fraction(sp.Rational(c))[1] for c in P.coeffs()]) if not P.is_zero else 1
    P = sp.Poly(sp.expand(P.as_expr() * den), *vs)
    terms = []
    for mon, co in P.terms():
        m = "*".join(f"{v}^{k}" if k > 1 else f"{v}" for v, k in zip((str(x) for x in vs), mon) if k > 0)
        terms.append(f"({co})" + ("*" + m if m else ""))
    return "+".join(terms) if terms else "0"


def one_angle_gens(c, S, chart):
    """The ideal of one angle in the chart K_chart = 1 with the three saturations, as (list of sympy expressions, variables)."""
    eqs = system_at(c, S)
    Nn = wall_system()["N"].subs({RW: 1}).subs({WJ[k]: UU[k] for k in range(4)}).subs({CC: c, SS: S})
    idx = [i for i in range(3) if i != chart]
    minor = sp.expand(Nn.extract(idx, idx).det())
    kk = [K0, K1, K2][chart]
    gens = eqs + [kk - 1, SV["s"] * UU[1] - 1, SV["t"] * minor - 1, SV["l"] * LAM - 1]
    if MUT == "sat-off":
        gens = eqs + [kk - 1, SV["t"] * minor - 1, SV["l"] * LAM - 1]
    return gens, [SV[v] for v in VARS1]


def ring_text(p, vs, gens, extra=""):
    return (f"ring R={p},({','.join(str(v) for v in vs)}),dp;\noption(redSB);\nshort=0;\nideal I=\n"
            + ",\n".join(sing_poly(e, vs) for e in gens) + ";\n" + extra)


def text_one(p, tag, chart):
    c, S = ANGLES[tag]
    gens, vs = one_angle_gens(c, S, chart)
    ex = ('I=std(I);\n"RES dim",dim(I),"vdim",vdim(I),"size",size(I);\n'
          'if(size(I)==1 && I[1]==1){"UNIT";}else{"MEM k2",(reduce(k2,I)==0),"lx",(reduce(lx,I)==0);}\nquit;\n')
    return ring_text(p, vs, gens, ex)


def text_pairs(p, tags=None):
    """Per angle and chart 0, 1: std, then the elimination ideal in u; chart 0 = chart 1 as sets; then every pair (chart 1)."""
    tags = tags or GENERIC + "ge"
    out = ""
    for tag in tags:
        c, S = ANGLES[tag]
        for chart in (0, 1):
            gens, vs = one_angle_gens(c, S, chart)
            out += ring_text(p, vs, gens).replace("ring R=", f"ring R{tag}{chart}=").replace("ideal I=", f"ideal I{tag}{chart}=")
            out += (f"I{tag}{chart}=std(I{tag}{chart});\n\"RES {tag} chart {chart} dim\",dim(I{tag}{chart}),\"vdim\",vdim(I{tag}{chart});\n"
                    f"ideal J{tag}{chart}=eliminate(I{tag}{chart}, lam*lx*ly*k0*k1*k2*s*t*l);\n"
                    f"ring U{tag}{chart}={p},(u0,u1,u2,u3),dp; ideal J{tag}{chart}=std(imap(R{tag}{chart},J{tag}{chart})); export J{tag}{chart};\n")
    out += f"ring U={p},(u0,u1,u2,u3),dp;\n"
    for tag in tags:
        for chart in (0, 1):
            out += f"ideal q{tag}{chart}=fetch(U{tag}{chart},J{tag}{chart});\n"
        out += (f'if(size(reduce(q{tag}0,std(q{tag}1)))==0 && size(reduce(q{tag}1,std(q{tag}0)))==0){{"CHART01 {tag} EQUAL";}}'
                f'else{{"CHART01 {tag} DIFFER";}}\n')
    pairs = [(a, b) for i, a in enumerate(tags) for b in tags[i:]]
    for a, b in pairs:
        out += (f"ideal S{a}{b}=std(q{a}1+q{b}1);\nif(size(S{a}{b})==1 && S{a}{b}[1]==1){{\"PAIR {a} {b} EMPTY\";}}"
                f"else{{\"PAIR {a} {b} NONEMPTY vdim\",vdim(S{a}{b});}}\n")
    return out + "quit;\n"


def z_equations(chart):
    """The system over F_p(z), z = c^2, with k2 = S c kap, lx = c X, ly = S Y: every equation is a polynomial in z after the
    common factor of c and S is divided out. Returns (gens, variables, parity of each equation)."""
    kap, X, Y, z = sp.symbols("kap X Y z")
    gens, par = [], []
    for name, e in eq_list():
        e2 = sp.expand(e.subs({K2: SS * CC * kap, LX: CC * X, LY: SS * Y}))
        P = sp.Poly(e2, CC, SS)
        pc, ps_ = {m[0] % 2 for m in P.monoms()}, {m[1] % 2 for m in P.monoms()}
        assert len(pc) == 1 and len(ps_) == 1, (name, pc, ps_)
        a, b = pc.pop(), ps_.pop()
        gens.append(sp.expand(sum(co * z ** ((mc - a) // 2) * (1 - z) ** ((ms - b) // 2) for (mc, ms), co in P.terms())))
        par.append((name, a, b))
    Nn = wall_system()["N"].subs({RW: 1}).subs({WJ[k]: UU[k] for k in range(4)})
    idx = [i for i in range(3) if i != chart]
    mn = sp.Poly(sp.expand(Nn.extract(idx, idx).det()), CC, SS)
    assert all(m[0] % 2 == 0 and m[1] % 2 == 0 for m in mn.monoms())
    minor = sp.expand(sum(co * z ** (mc // 2) * (1 - z) ** (ms // 2) for (mc, ms), co in mn.terms()))
    kk = [K0, K1, kap][chart]
    s_, t_, l_ = SV["s"], SV["t"], SV["l"]
    gens += [kk - 1, s_ * UU[1] - 1, t_ * minor - 1, l_ * LAM - 1]
    vs = [*UU, LAM, X, Y, K0, K1, kap, s_, t_, l_]
    return gens, vs, par


def text_zvar(p, chart):
    """The z-system with z a ring variable: the dimension of V(I) in the (variables, z) space. A component of dimension 1 is a curve
    over the z-line, or lies in one fiber; there are finitely many of the second kind."""
    gens, vs, _ = z_equations(chart)
    z = sp.Symbol("z")
    allv = vs + [z]
    body = ",\n".join(sing_poly(e, allv) for e in gens)
    return (f"ring R={p},({','.join(str(v) for v in allv)}),dp;\noption(redSB);\nshort=0;\nideal I=\n{body};\n"
            'I=std(I);\n"RES dim",dim(I),"vdim",vdim(I),"size",size(I);\nif(size(I)==1 && I[1]==1){"UNIT";}\nquit;\n')


def text_zspec(p, tag, chart):
    """The z-system at z = c^2 of the angle `tag`: the same solution set as the one-angle ideal, which ties the parity reduction
    (k2 = S c kap, lx = c X, ly = S Y, common factors divided out) to the system of the angle."""
    gens, vs, _ = z_equations(chart)
    z = sp.Symbol("z")
    c = ANGLES[tag][0]
    gens = [sp.expand(g.subs(z, c ** 2)) for g in gens]
    ex = ('I=std(I);\n"RES dim",dim(I),"vdim",vdim(I),"size",size(I);\nif(size(I)==1 && I[1]==1){"UNIT";}\nquit;\n')
    return ring_text(p, vs, gens, ex)


NOSAT = {"u1": -3, "rank": -2, "lam": -1}  # the saturation dropped, as an index from the end of the generators


def text_nosat(p, tag, which):
    """The one-angle ideal (chart 1) without one saturation: it must be positive dimensional."""
    c, S = ANGLES[tag]
    gens, vs = one_angle_gens(c, S, 1)
    del gens[NOSAT[which]]
    return ring_text(p, vs, gens, 'I=std(I);\n"RES dim",dim(I),"vdim",vdim(I),"size",size(I);\nquit;\n')


def case_names():
    names = []
    for p in PRIMES:
        for tag in ANGLES:
            for chart in (0, 1, 2):
                names.append(f"one_{p}_{tag}_c{chart}")
        names.append(f"pairs_{p}")
    for p in ZPRIMES:
        for chart in (0, 1, 2):
            names.append(f"zvar_{p}_c{chart}")
        names += [f"zspec_{p}_{t}_c{ch}" for t in "abf" for ch in (1, 2)]
    names += [f"nosat_32003_a_{w}" for w in NOSAT]
    return names


def case_text(name):
    kind, *rest = name.split("_")
    if kind == "one":
        return text_one(int(rest[0]), rest[1], int(rest[2][1]))
    if kind == "pairs":
        return text_pairs(int(rest[0]))
    if kind == "zvar":
        return text_zvar(int(rest[0]), int(rest[1][1]))
    if kind == "zspec":
        return text_zspec(int(rest[0]), rest[1], int(rest[2][1]))
    if kind == "nosat":
        return text_nosat(int(rest[0]), rest[1], rest[2])
    raise KeyError(name)


# ---------------------------------------------------------------------------------------------------------------
# Reading the stored runs
# ---------------------------------------------------------------------------------------------------------------
def sha(txt):
    return hashlib.sha256(txt.encode()).hexdigest()


def read_case(name):
    """The log of a case: None if it is missing; else (rc, text of the log, the input matches case_text(name))."""
    log, rcf, inp = (os.path.join(RAW, d, f) for d, f in (("logs", name + ".log"), ("logs", name + ".rc"), ("singular", name + ".sing")))
    if not (os.path.exists(log) and os.path.exists(rcf) and os.path.exists(inp)):
        return None
    return int(open(rcf).read().strip()), open(log).read(), sha(open(inp).read()) == sha(case_text(name))


def res_line(txt, key="RES"):
    m = re.search(rf"^{key} (?:[a-z0-9]+ chart \d )?dim (-?\d+) ?vdim (-?\d+)", txt, re.M)
    return (int(m.group(1)), int(m.group(2))) if m else None


def one_angle_records():
    """{(p, tag, chart): dict(dim, vdim, unit, k2, lx)} from the logs; missing logs are absent."""
    out = {}
    for p in PRIMES:
        for tag in ANGLES:
            for ch in (0, 1, 2):
                rec = read_case(f"one_{p}_{tag}_c{ch}")
                if rec is None or rec[0] != 0:
                    continue
                txt = rec[1]
                rl = res_line(txt)
                mem = re.search(r"^MEM k2 (\d) lx (\d)", txt, re.M)
                out[(p, tag, ch)] = {"dim": rl[0], "vdim": rl[1], "unit": "UNIT" in txt, "k2": mem and mem.group(1) == "1",
                                     "lx": mem and mem.group(2) == "1", "hash": rec[2]}
    return out


def pair_records():
    out = {}
    for p in PRIMES:
        rec = read_case(f"pairs_{p}")
        if rec is None or rec[0] != 0:
            continue
        txt = rec[1]
        out[p] = {"pairs": {(m.group(1), m.group(2)): m.group(3) == "EMPTY"
                            for m in re.finditer(r"^PAIR (\w) (\w) (EMPTY|NONEMPTY)", txt, re.M)},
                  "chart01": {m.group(1): m.group(2) == "EQUAL" for m in re.finditer(r"^CHART01 (\w) (EQUAL|DIFFER)", txt, re.M)},
                  "dims": {(m.group(1), int(m.group(2))): (int(m.group(3)), int(m.group(4)))
                           for m in re.finditer(r"^RES (\w) chart (\d) dim (-?\d+) vdim (-?\d+)", txt, re.M)},
                  "hash": rec[2]}
    return out


def check_zspec(one):
    ok, n = True, 0
    for p in ZPRIMES:
        for t in "abf":
            for ch in (1, 2):
                rec = read_case(f"zspec_{p}_{t}_c{ch}")
                ref = one.get((p, "e" if MUT == "zspec-read" else t, ch))
                if rec is None or rec[0] != 0 or not rec[2] or ref is None:
                    ok = False
                    continue
                rl = res_line(rec[1])
                same = (ref["unit"] and "UNIT" in rec[1]) or (not ref["unit"] and rl == (ref["dim"], ref["vdim"]))
                ok &= bool(same)
                n += 1
    check("z_spec", ok, f"the z-system at z = c^2 of the angles a, b, f has the same dimension and degree as the one-angle ideal in chart "
          f"K1 = 1 (dim 0, 12 solutions) and chart K2 = 1 (unit) at {n} (prime, angle, chart) cases")


def check_nosat():
    ok, rows = True, []
    for w in NOSAT:
        rec = read_case(f"nosat_32003_a_{w}")
        if rec is None or rec[0] != 0 or not rec[2]:
            ok = False
            rows.append((w, "missing"))
            continue
        txt = rec[1] if MUT != "nosat-read" else (read_case("one_32003_a_c1") or (0, "", 0))[1]
        rl = res_line(txt)
        ok &= bool(rl) and rl[0] >= 1
        rows.append((w, rl and rl[0]))
    check("saturations_needed", ok, f"without the saturation by u1, by a principal minor of N, or by lam, the one-angle ideal (3/5, 4/5), "
          f"chart K1 = 1, p = 32003, has dimension {rows} (it is 0 with all three), so each of them removes a component")


def check_sing_inputs(one, pairs):
    bad = [k for k, v in one.items() if not v["hash"]] + [p for p, v in pairs.items() if not v["hash"]]
    miss = [f"one_{p}_{t}_c{c}" for p in PRIMES for t in ANGLES for c in (0, 1, 2) if (p, t, c) not in one] \
        + [f"pairs_{p}" for p in PRIMES if p not in pairs]
    check("sing_inputs", not bad and not miss, f"{len(one)} one-angle and {len(pairs)} pair logs read, each with rc 0 and an input "
          f"equal to the one this script generates; stale inputs {bad}, missing {miss}")


def check_one_angle(one):
    swap = lambda p, t, c: (p, "e", c) if (MUT == "one-equator" and t == "a") else (p, t, c)
    rows = {(p, t): one.get(swap(p, t, 1)) for p in PRIMES for t in GENERIC + "g"}
    ok = all(r and r["dim"] == 0 and r["vdim"] == 12 for r in rows.values())
    eq = [one.get((p, "e", 1)) for p in PRIMES]
    check("one_angle", ok, f"chart K1 = 1: dim 0 and 12 solutions at each of the {len(rows)} (prime, angle) pairs with c != 0 "
          f"({len(PRIMES)} primes x {len(GENERIC) + 1} angles, the mirror g of a included); at the equator c = 0 the ideal is positive dimensional: dim {[r and r['dim'] for r in eq]}")
    ok2 = all(one.get((p, t, 2)) and one[(p, t, 2)]["unit"] for p in PRIMES for t in GENERIC + "g")
    if MUT == "chart-read":
        ok2 = all(one.get((p, t, 1)) and one[(p, t, 1)]["unit"] for p in PRIMES for t in GENERIC + "g")
    ok3 = all(one.get((p, t, 0)) and one[(p, t, 0)]["dim"] == 0 and one[(p, t, 0)]["vdim"] == 12 for p in PRIMES for t in GENERIC + "g")
    check("chart_cover", ok2 and ok3, f"chart K2 = 1 is the unit ideal at every angle with c != 0 (K^rho = 0 for every solution): "
          f"{ok2}; chart K0 = 1 has the same 12 solutions as K1 = 1: {ok3}")
    mem = [one.get((p, t, 1)) for p in PRIMES for t in GENERIC + "g"]
    if MUT == "mem-read":
        mem = [one.get((p, t, 2)) for p in PRIMES for t in GENERIC + "g"]
    ok4 = all(r and r["k2"] and r["lx"] for r in mem)
    check("k2_lx", ok4, f"k2 and lx lie in the ideal at {sum(1 for r in mem if r and r['k2'] and r['lx'])} of {len(mem)} (prime, angle) "
          "pairs: every solution has K^rho = 0 and d_xi lam = 0")


def check_pairs(pairs):
    tags = GENERIC + "e"
    ok, nempty, bad, nplant = len(pairs) == len(PRIMES), 0, [], 0
    for p, rec in pairs.items():
        tab = rec["pairs"]
        for i, a in enumerate(tags):
            for b in tags[i + 1:]:
                key = (a, a) if MUT == "pairs-self" else ((a, b) if (a, b) in tab else (b, a))
                if tab.get(key, False):
                    nempty += 1
                else:
                    bad.append((p, a, b))
        planted = [tab.get((a, a)) is False for a in tags + "g"] + [tab.get(("a", "g")) is False]
        nplant += sum(planted)
        ok &= all(planted) and all(rec["chart01"].values())
    npairs = len(tags) * (len(tags) - 1) // 2 * len(pairs)
    ok &= not bad
    check("pairs_disjoint", ok, f"the jet sets of the {len(GENERIC)} angles {', '.join(GENERIC)} (c != 0) and e (c = 0), which have pairwise "
          f"different c^2, are pairwise disjoint: {nempty} of {npairs} (angle pair, prime) intersections are empty. Planted: the mirror pair (a, g) "
          f"(c -> -c, same c^2) and the {len(tags) + 1} self pairs are not empty, {nplant} of {len(pairs) * (len(tags) + 2)} at the primes read; chart 0 = chart 1 "
          f"as sets at every angle. Failures {bad[:3]}")


def zvar_records():
    out = {}
    for p in ZPRIMES:
        for ch in (0, 1, 2):
            rec = read_case(f"zvar_{p}_c{ch}")
            if rec is not None:
                out[(p, ch)] = {"rc": rec[0], "hash": rec[2], "text": rec[1]}
    return out


def check_zvar(zr):
    """With z = c^2 a ring variable, V(I) has dimension 1 in charts 0 and 1 and is empty in chart 2. A 1-dimensional component is a
    curve over the z-line or lies in one fiber z = z0, and there are finitely many of the second kind, so the fiber over every
    other z is finite."""
    ok, rows = True, []
    for p in ZPRIMES:
        for ch in (0, 1, 2):
            r = zr.get((p, ch))
            if r is None or r["rc"] != 0 or not r["hash"]:
                ok = False
                rows.append((p, ch, "missing"))
                continue
            txt = r["text"] if not (MUT == "zvar-swap" and ch == 2) else zr[(p, 1)]["text"]
            if ch == 2:
                good = "UNIT" in txt
            else:
                rl = res_line(txt)
                good = bool(rl) and rl[0] == 1
            ok &= good
            rows.append((p, ch, "unit" if "UNIT" in txt else (res_line(txt) or "?")[0]))
    check("zvar_generic", ok, f"z = c^2 a ring variable, dimension of V(I) in the (u, aux, z)-space: {rows} (chart 2: unit ideal)")


# ---------------------------------------------------------------------------------------------------------------
# Checks on the python side, the controls and the modes
# ---------------------------------------------------------------------------------------------------------------
MUTATIONS = {
    "lie-sign": (["formula_direct", "wall_vs_fd"], "py", "the last term of the L_K M form gets the opposite sign"),
    "p2-offshell": (["planted_pass"], "py", "the block that must pass is built from D2's warp factor"),
    "d2-onshell": (["planted_reject"], "py", "D2's warp factor is put on shell"),
    "wall-dE": (["wall_vs_fd", "pointwise_solutions"], "py", "w is frozen in the coordinate frame, so d w is dropped from d M"),
    "weights-bad": (["wall_weights"], "py", "lam is given weight -1 instead of -2 in the homogeneity test"),
    "sys-drop": (["pointwise_solutions", "sing_inputs"], "both", "the terms with u3 are dropped from the (t, t) equation"),
    "sat-off": (["sing_inputs"], "sing", "the generated one-angle input has no saturation by u1"),
    "one-equator": (["one_angle"], "sing", "the record of angle a is read from the equator's"),
    "chart-read": (["chart_cover"], "sing", "chart 2 is read from the record of chart 1"),
    "mem-read": (["k2_lx"], "sing", "the membership of k2 and lx is read from chart 2's (unit) record"),
    "pairs-self": (["pairs_disjoint"], "sing", "every pair is read as the pair (a, a) of one angle with itself"),
    "zvar-swap": (["zvar_generic"], "sing", "chart 2 of the z-system is read from chart 1's record"),
    "zspec-read": (["z_spec"], "sing", "the one-angle reference of the z-system check is the equator's record"),
    "nosat-read": (["saturations_needed"], "sing", "the no-saturation records are read from the record with all three"),
}


def check_wall_vs_fd():
    rows = wall_vs_fd(wall_vs_fd_samples())
    mp.mp.dps = 60
    d1 = max(abs(r[0] - r[1]) / abs(r[1]) for r in rows)
    d2 = max(abs(r[2] - r[3]) / r[4] for r in rows)
    lo = min(abs(r[1]) for r in rows)
    check("wall_vs_fd", len(rows) >= 15 and d1 < mp.mpf(10) ** -40 and d2 < mp.mpf(10) ** -40 and lo > mp.mpf(10) ** -3,
          f"{len(rows)} roots lam != 0 at 11 exact points: L_K M from the system against lie_numeric (finite differences of M as a field "
          f"at 120 digits): relative difference {mp.nstr(d1, 3)}, K(lam) difference {mp.nstr(d2, 3)} (relative to |lam|/r); the "
          f"smallest relative size of L_K M is {mp.nstr(lo, 3)}, so the comparison is not of zeros")


def check_weights():
    ok, ms = wall_weights()
    check("wall_weights", ok, "with W_k = u_k r^-k, lam = mu r^-2, d lam = nu r^-3 every equation at r equals r^m times itself at "
          f"r = 1 (exact, 3 random points, r = 2 and 3), m = {dict(ms)}")


def check_pointwise():
    rows = pointwise_solutions()
    ok = len(rows) == 2
    for resid, rel, rel2, d in rows:
        ok &= resid < mp.mpf(10) ** -60 and rel < mp.mpf(10) ** -40 and rel2 > mp.mpf(10) ** -6 and abs(d[UU[1]]) > 0.1 and abs(d[LAM]) > 1e-3
    info = "; ".join(f"u = ({', '.join(mp.nstr(d[UU[k]], 6) for k in range(4))}), lam = {mp.nstr(d[LAM], 6)}, "
                      f"inertia of M {d['inertia']}, residual {mp.nstr(resid, 2)}, L_K M {mp.nstr(rel, 2)}, at u3 + 1/1000 {mp.nstr(rel2, 2)}"
                      for resid, rel, rel2, d in rows)
    check("pointwise_solutions", ok, f"angle (3/5, 4/5), chart K1 = 1: two real solutions of the system with u1 != 0, lam != 0, refined "
          f"at 80 digits, have L_K M = 0 by lie_numeric (which shares no code with the system): {info}")


def run_py_checks():
    print("\n== 1. Planted blocks through the L_K M form ==", flush=True)
    planted_checks()
    print(f"  ({time.time() - T0:.0f} s)", flush=True)
    print("\n== 2. The wall system: homogeneity, and the form against finite differences ==", flush=True)
    check_weights()
    check_wall_vs_fd()
    print(f"  ({time.time() - T0:.0f} s)", flush=True)
    print("\n== 3. Solutions of the system at one angle against lie_numeric ==", flush=True)
    check_pointwise()
    print(f"  ({time.time() - T0:.0f} s)", flush=True)


def run_sing_checks():
    print("\n== 4. Stored Singular runs (modulo primes: numerical evidence) ==", flush=True)
    one, pairs, zr = one_angle_records(), pair_records(), zvar_records()
    check_sing_inputs(one, pairs)
    check_one_angle(one)
    check_pairs(pairs)
    check_zvar(zr)
    check_zspec(one)
    check_nosat()
    print(f"  ({time.time() - T0:.0f} s)", flush=True)


def main():
    global T0
    T0 = time.time()
    random.seed(176)
    print(f"three_scalars_lambda.py, issue #176. sympy {sp.__version__}, mpmath {mp.__version__}, python {sys.version.split()[0]}, "
          f"mutation: {MUT or 'none'}" + (f" ({MUTATIONS[MUT][2]})" if MUT else "") + f". raw: {RAW}")
    sec = MUTATIONS[MUT][1] if MUT else "both"
    if sec in ("py", "both"):
        run_py_checks()
    if sec in ("sing", "both"):
        run_sing_checks()
    return fin()


def fin():
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - T0:.0f} s")
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


def run_controls():
    print("\n== Controls: each mutation must make its target checks fail ==", flush=True)
    ok_all = True
    for name, (want, _sec, what) in MUTATIONS.items():
        p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--raw={RAW}"], capture_output=True, text=True)
        fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
        fired = all(w in fails for w in want) and p.returncode == 1
        ok_all &= fired
        print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} ({what}): exit {p.returncode}, failed {fails}", flush=True)
        if p.returncode not in (0, 1):
            print(p.stderr[-2000:])
    print(f"controls: {'all fired' if ok_all else 'SOME DID NOT FIRE'}")
    return ok_all


def compute(names):
    """Write the input of each case to RAW/singular and run Singular on it with RAW/run_sing.sh (never overwrites a log)."""
    os.makedirs(os.path.join(RAW, "singular"), exist_ok=True)
    for nm in names:
        inp = os.path.join(RAW, "singular", nm + ".sing")
        if os.path.exists(os.path.join(RAW, "logs", nm + ".rc")):
            print(f"{nm}: exists, skipped")
            continue
        open(inp, "w").write(case_text(nm))
        t = time.time()
        subprocess.run([os.path.join(RAW, "run_sing.sh"), nm, os.path.join("singular", nm + ".sing"), "3600"], check=False)
        rc = open(os.path.join(RAW, "logs", nm + ".rc")).read().strip()
        print(f"{nm}: rc {rc} in {time.time() - t:.0f} s", flush=True)


def parse_opts(argv):
    o = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v if v else True
    return o


if __name__ == "__main__":
    opts = parse_opts(sys.argv[1:])
    MUT = opts.get("mutate")
    if MUT is not None and MUT not in MUTATIONS:
        sys.exit(f"unknown mutation {MUT!r}. Known: {', '.join(MUTATIONS)}")
    RAW = os.path.expanduser(opts.get("raw", RAW))
    if "zprimes" in opts:  # development only: the primes of the z-system cases
        ZPRIMES = [int(x) for x in opts["zprimes"].split(",")]
    if "compute" in opts:
        want = opts["compute"] if isinstance(opts["compute"], str) else None
        names = want.split(",") if want else [n for n in case_names() if not n.startswith("zvar")]
        compute(names)
    else:
        failed = main()
        controls_ok = True
        if MUT is None and "no-controls" not in opts:
            controls_ok = run_controls()
        if MUT is None:
            sys.exit(0 if (not failed and controls_ok) else 1)
        sys.exit(1 if failed else 0)
