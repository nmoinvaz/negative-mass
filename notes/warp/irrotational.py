#!/usr/bin/env python3
"""Issue #91: E_- for a zero-vorticity flat-slice warp drive, X = grad(v x g(r)).

The t = 0 slice of ds^2 = -dt^2 + (dx^i - X^i dt)^2 is flat with lapse 1, shift beta = -X and K_ij = -(d_i X_j + d_j X_i)/2
(the sign of #58). Here X = grad phi, phi = v x g(r), so curl X = 0 and J = 0. g = 1 - s + s c / r^3 with s a C-infinity
smoothstep on [R1, R2] around R = 1 and c = R^3 (design: notes/warp/irrotational.md).

    python notes/warp/irrotational.py [--part=all|sym|sym3|sym4|adm|energy|kappa|identity|mutations] [--mutate=NAME]
                                      [--quick] [--controls] [--idcase=SIG:A:N[:full]]

natario.py (#66) is loaded read-only for its quadrature, ADM, minimal-split and spinor-solver code, and through it
alcubierre_bounds.py (#58). Exits 1 when any check fails.
"""
import argparse
import concurrent.futures
import contextlib
import importlib.util
import io
import math
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--quick", action="store_true")
ap.add_argument("--controls", action="store_true")
ap.add_argument("--idcase", default="")
ap.add_argument("--jobs", type=int, default=1)
args = ap.parse_args()
MUT = args.mutate
QUICK = args.quick
FAILED = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        FAILED.append(name)


def load_nat():
    """natario.py (#66), unmodified and not run (--part=none), for its quadrature, ADM and solver code."""
    path = os.path.join(HERE, "natario.py")
    spec = importlib.util.spec_from_file_location("natario", path)
    mod = importlib.util.module_from_spec(spec)
    saved, sys.argv = sys.argv, [path, "--part=none"]
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            spec.loader.exec_module(mod)
    except SystemExit:
        pass
    finally:
        sys.argv = saved
    return mod


NAT = load_nat()
AB = NAT.AB
if MUT in ("port", "norm", "musign", "split_old"):
    NAT.MUT = MUT  # mutations that live in natario.py's code

# check names, shared by the checks and by the mutation table
C_CURL = "curl X = 0"
C_TRK = "tr K = -v x (g'' + 4 g'/r)"
C_MU3 = "3+1 mu = closed form"
C_J3 = "3+1 J = 0"
C_MU4 = "4D mu = closed form"
C_J4 = "4D J = 0"
C_NUM = "numeric closed-form mu, K_f and mu from K = symbolic Cartesian and finite-difference K"
C_PROF = "g, g', g'', g''' against 40-digit differentiation"
C_JOIN = "join: g = 1 inside, c/r^3 outside, jets 0-3 continuous at R1 and R2, K = 0 inside"
C_WIDTH = "width map: k_S, Delta, R1, R2 against the table, tanh Delta_w = pi/sigma"
C_ADM = "E = 0 and P(r) = 0 at every radius"
C_SCHW = "control: Schwarzschild E = m psi(R)^3"
C_BY = "control: Bowen-York P returned"
C_QUADT = "tail quadrature = (3/2) v^2 c^2 R2^-5"
C_REPRO = "control: this quadrature reproduces natario_output.txt"
C_OMEGA = "control: Natario E_Eul = -(1/32 pi) int |curl X|^2"
C_SPL0 = "at J = 0 the minimal split is (-mu)_+"
C_FDJN = "control: finite-difference J of Natario's K = his closed-form J"
C_FDJ0 = "finite-difference J of the drive's K vanishes"
C_ENUL = "int mu dV = 0 (quadrature)"
C_ANG = "closed-form angular integral = 2D quadrature"
C_CONV = "E_- converged (relative change < 1e-4 on doubling the nodes)"
C_EXP = "local exponent d ln E_- / d ln v = 2"
C_EXPNAT = "control: the same code on Natario's fields gives exponent 1"
C_KAP = "kappa_K: radial formula = 3D quadrature of ||tr K||_L3"
C_L3 = "control: L3 routine on a Gaussian tr K"
C_PORT = "control: ported solver reproduces #58's"
C_NATID = "control: the identity on Natario's drive"
C_ITER = "eps != eps0: iterations >= 3 and |eps - eps0| > 1e-3 |K|"
C_RES = "D~ eps residual at the solver tolerance"
C_WIT = "Witten identity G + int T = 0"
C_FIRST = "first order: psi = (1/2) X_j gamma^j gamma^0 eps0"
C_GEUL = "grid int mu dV = 0"
C_GEM = "grid E_- = quadrature E_-"

SIGS = (4.0, 8.0, 16.0, 32.0)
VS = (0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0)
TABLE_WIDTH = {4.0: (1.382, 0.309, 1.691), 8.0: (0.691, 0.655, 1.345), 16.0: (0.345, 0.827, 1.173),
               32.0: (0.173, 0.914, 1.086)}
K_S_DESIGN = 0.568352


# ------------------------------------------------------------------------------------------------ profile
_SL = []


def _S_lambdas():
    if not _SL:
        t = sp.symbols("t")
        w = 1 / t - 1 / (1 - t)
        S = 1 / (1 + sp.exp(w))
        _SL.extend(sp.lambdify(t, sp.diff(S, t, k), "numpy") for k in range(4))
    return _SL


def S_jets(t):
    """S, S', S'', S''' of the smoothstep S(t) = 1 / (1 + exp(1/t - 1/(1-t))), 0 for t <= 0 and 1 for t >= 1."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    out = np.zeros((4,) + t.shape)
    inside = (t > 0) & (t < 1)
    if MUT == "join":  # the cubic 3t^2 - 2t^3, only C^1
        tt = t[inside]
        out[0][inside] = 3 * tt**2 - 2 * tt**3
        out[1][inside] = 6 * tt - 6 * tt**2
        out[2][inside] = 6 - 12 * tt
        out[3][inside] = -12.0
        out[0][t >= 1] = 1.0
        return out
    ti = np.where(inside, t, 0.5)
    w = 1 / ti - 1 / (1 - ti)
    live = inside & (np.abs(w) < 150)  # beyond, S and its derivatives are below 1e-60 of their scale
    fn = _S_lambdas()
    for k in range(4):
        out[k][live] = fn[k](t[live])
    out[0][(inside & (w <= -150)) | (t >= 1)] = 1.0
    return out


def smooth_width_factor():
    """k_S = sqrt(12 var S'), the Delta_w of the unit step in the sense of #90 (natario_profile.md)."""
    x, wq = np.polynomial.legendre.leggauss(400)
    t, wt = (x + 1) / 2, wq / 2
    d = S_jets(t)[1]
    m = np.sum(wt * t * d)
    return math.sqrt(12 * np.sum(wt * (t - m) ** 2 * d))


K_S = smooth_width_factor()


def comb(k, j):
    return math.comb(k, j)


class Drive:
    """g(r) = 1 - s + s c / r^3, s = S((r - R1) / Delta), optionally times the cutoff 1 - S((r - ra) / (rb - ra))."""

    def __init__(self, sig, R=1.0, c=1.0, cut=None):
        self.sig, self.R, self.c, self.cut = sig, R, c, cut
        self.D = math.pi / (sig * (1.0 if MUT == "width" else K_S))
        self.R1, self.R2 = R - self.D / 2, R + self.D / 2

    def jets(self, r):
        """(g, g', g'', g''') at r, shape (4,) + r.shape."""
        r = np.asarray(r, dtype=float)
        sj = S_jets((r - self.R1) / self.D).reshape((4,) + r.shape)
        s = [sj[k] / self.D**k for k in range(4)]
        rs = np.where(r > 0, r, 1.0)
        c = self.c
        q = [c * rs**-3 - 1, -3 * c * rs**-4, 12 * c * rs**-5, -60 * c * rs**-6]
        g = [1 + s[0] * q[0], s[1] * q[0] + s[0] * q[1], s[2] * q[0] + 2 * s[1] * q[1] + s[0] * q[2],
             s[3] * q[0] + 3 * s[2] * q[1] + 3 * s[1] * q[2] + s[0] * q[3]]
        if self.cut:
            ra, rb = self.cut
            cj = S_jets((r - ra) / (rb - ra)).reshape((4,) + r.shape)
            chi = [1 - cj[0]] + [-cj[k] / (rb - ra) ** k for k in (1, 2, 3)]
            g = [sum(comb(k, j) * g[j] * chi[k - j] for j in range(k + 1)) for k in range(4)]
        if MUT == "prof3":
            g[3] = -g[3]
        return np.stack(g)

    def support(self):
        return self.cut[1] if self.cut else None


def nodes_drive(drv, npan=40, nper=16, ntail=64):
    """Radial nodes and weights of the support of mu: the wall, then the tail in s = R2/r or the cut region."""
    x, w = np.polynomial.legendre.leggauss(nper)
    rs, ws = [], []

    def panels(a, b, n):
        for lo, hi in zip(np.linspace(a, b, n + 1)[:-1], np.linspace(a, b, n + 1)[1:]):
            rs.append((hi - lo) / 2 * x + (hi + lo) / 2)
            ws.append((hi - lo) / 2 * w)
    panels(drv.R1, drv.R2, npan)
    if drv.cut:
        panels(drv.R2, drv.cut[1], max(npan // 2, 1))
    else:
        xs, wq = np.polynomial.legendre.leggauss(ntail)
        s, wt = (xs + 1) / 2, wq / 2
        rs.append(drv.R2 / s)
        ws.append(wt * drv.R2 / s**2)
    return np.concatenate(rs), np.concatenate(ws)


def tail_nodes(drv, ntail=64):
    xs, wq = np.polynomial.legendre.leggauss(ntail)
    s, wt = (xs + 1) / 2, wq / 2
    return drv.R2 / s, wt * drv.R2 / s**2


# ------------------------------------------------------------------------------------------------ sym
SYM = {}


def stack(o, shape):
    if isinstance(o, (list, tuple)):
        return np.stack([stack(c, shape) for c in o])
    return np.broadcast_to(np.asarray(o, dtype=float), shape)


def get_sym():
    """X = grad(v xs g(r)), K and the closed form of mu with symbols G[k] for g^(k)(r_s), built once."""
    if SYM:
        return SYM
    t, x, y, z = sp.symbols("t x y z", real=True)
    v, r = sp.symbols("v r", positive=True)
    G = sp.symbols("G0:7", real=True)
    xs = x - v * t
    dr = {t: -v * xs / r, x: xs / r, y: y / r, z: z / r}

    def d(e, c):
        out = sp.diff(e, c) + sp.diff(e, r) * dr[c]
        for k in range(6):
            out += sp.diff(e, G[k]) * G[k + 1] * dr[c]
        return out

    def is_zero(e):
        e = sp.together(sp.expand(e.subs(t, 0)))
        num = sp.expand(sp.numer(e))
        rem = sp.Poly(num, z).rem(sp.Poly(z**2 - (r**2 - x**2 - y**2), z))
        return sp.expand(rem.as_expr()) == 0

    cy = 2 if MUT == "curl" else 1
    X = [v * (G[0] + xs**2 * G[1] / r), cy * v * xs * y * G[1] / r, v * xs * z * G[1] / r]
    X3 = (x, y, z)
    mu_c = v**2 / (8 * sp.pi) * G[1] * (2 * xs**2 / r**2 * (r * G[2] + 3 * G[1]) - G[1])
    beta = [-c for c in X]
    K = [[(d(beta[j], X3[i]) + d(beta[i], X3[j])) / 2 for j in range(3)] for i in range(3)]
    args_ = (x, y, z, r, G[0], G[1], G[2], G[3], v)
    t0 = {t: 0}
    SYM.update(t=t, x=x, y=y, z=z, v=v, r=r, G=G, xs=xs, d=d, is_zero=is_zero, X=X, X3=X3, mu_c=mu_c, K=K,
               K_f=sp.lambdify(args_, [[K[i][j].subs(t0) for j in range(3)] for i in range(3)], "numpy", cse=True),
               mu_f=sp.lambdify(args_, mu_c.subs(t0), "numpy", cse=True))
    return SYM


def mu_num(G, r, u, v):
    """The closed form of item 2 at radius r and u = cos(theta)."""
    c3 = 2.0 if MUT == "mucoef" else 3.0
    return v**2 / (8 * np.pi) * G[1] * (2 * u**2 * (r * G[2] + c3 * G[1]) - G[1])


def kfun_drive(drv, v):
    S = get_sym()

    def Kfun(P):
        r = np.sqrt(np.sum(P**2, axis=0))
        G = drv.jets(r)
        return stack(S["K_f"](P[0], P[1], P[2], r, G[0], G[1], G[2], G[3], v), r.shape)
    return Kfun


def mu_from_K(K):
    trK = K[0, 0] + K[1, 1] + K[2, 2]
    return (trK**2 - np.sum(K**2, axis=(0, 1))) / (16 * np.pi)


def X_numeric(drv, v, P):
    r = np.sqrt(np.sum(P**2, axis=0))
    G = drv.jets(r)
    n = P / r
    X = v * G[1] * P[0] * n
    X[0] = X[0] + v * G[0]
    return X


def part_sym3():
    print("== sym3: the drive, J = 0 and mu by the 3+1 constraints, the profile and the join")
    S = get_sym()
    t, x, y, z, v, r, G, xs = (S[k] for k in ("t", "x", "y", "z", "v", "r", "G", "xs"))
    d, is_zero, X, X3, mu_c = S["d"], S["is_zero"], S["X"], S["X3"], S["mu_c"]
    check(C_CURL, all(is_zero(d(X[j], X3[i]) - d(X[i], X3[j])) for i in range(3) for j in range(i + 1, 3)))

    bscale = 2 if MUT == "beta2" else 1
    beta = [-bscale * c for c in X]
    K = [[(d(beta[j], X3[i]) + d(beta[i], X3[j])) / 2 for j in range(3)] for i in range(3)]
    trK = sum(K[i][i] for i in range(3))
    check(C_TRK, is_zero(trK + v * xs * (G[2] + 4 * G[1] / r)))
    sm = -1 if MUT == "musign" else 1
    mu3 = sm * (trK**2 - sum(K[i][j] ** 2 for i in range(3) for j in range(3))) / (16 * sp.pi)
    sJ = -1 if MUT == "Jsign" else 1
    J3 = [sJ * (sum(d(K[j][i], X3[j]) for j in range(3)) - d(trK, X3[i])) / (8 * sp.pi) for i in range(3)]
    check(C_MU3, is_zero(mu3 - mu_c))
    check(C_J3, all(is_zero(J3[i]) for i in range(3)))

    rng = np.random.default_rng(91)
    P = rng.uniform(-3.0, 3.0, size=(3, 800))
    rr = np.sqrt(np.sum(P**2, axis=0))
    keep = (rr > 0.2) & (rr < 3.2)
    P, rr = P[:, keep], rr[keep]
    worst = {"mu": 0.0, "muK": 0.0, "K": 0.0}
    for sig, vv in ((4.0, 0.7), (8.0, 1.3), (32.0, 0.4)):
        drv = Drive(sig)
        Gj = drv.jets(rr)
        mu_s = S["mu_f"](P[0], P[1], P[2], rr, Gj[0], Gj[1], Gj[2], Gj[3], vv)
        mu_n = mu_num(Gj, rr, P[0] / rr, vv)
        Kfun = kfun_drive(drv, vv)
        Kn = Kfun(P)
        mu_k = mu_from_K(Kn)
        scale = np.max(np.abs(mu_s))
        worst["mu"] = max(worst["mu"], np.max(np.abs(mu_n - mu_s)) / scale)
        worst["muK"] = max(worst["muK"], np.max(np.abs(mu_k - mu_s)) / scale)
        h = 1e-3 * min(drv.D, 1.0)
        Kfd = np.zeros_like(Kn)
        for j in range(3):
            e = np.zeros_like(P)
            e[j] = h
            dX = (-X_numeric(drv, vv, P + 2 * e) + 8 * X_numeric(drv, vv, P + e) - 8 * X_numeric(drv, vv, P - e)
                  + X_numeric(drv, vv, P - 2 * e)) / (12 * h)
            for i in range(3):
                Kfd[i, j] -= dX[i] / 2
                Kfd[j, i] -= dX[i] / 2
        worst["K"] = max(worst["K"], np.max(np.abs(Kfd - Kn)) / np.max(np.abs(Kn)))
    print(f"  {rr.size} points, three widths: closed-form mu vs symbolic {worst['mu']:.1e}, mu from K vs symbolic "
          f"{worst['muK']:.1e}, K vs finite-difference grad X {worst['K']:.1e}")
    check(C_NUM, max(worst["mu"], worst["muK"]) < 1e-12 and worst["K"] < 1e-8)

    # profile against 40-digit differentiation
    mp.mp.dps = 40
    ok, worst = True, 0.0
    for sig in (4.0, 8.0, 32.0):
        drv = Drive(sig)
        D, R1 = mp.mpf(drv.D), mp.mpf(drv.R1)

        def Smp(tt):
            if tt <= 0:
                return mp.mpf(0)
            if tt >= 1:
                return mp.mpf(1)
            return 1 / (1 + mp.exp(1 / tt - 1 / (1 - tt)))

        def gmp(rr_):
            s = Smp((rr_ - R1) / D)
            return 1 - s + s / rr_**3
        for r0 in (drv.R1 + 0.1 * drv.D, drv.R1 + 0.35 * drv.D, drv.R + 0.01, drv.R2 - 0.2 * drv.D, drv.R2 + 0.3):
            ref = [float(mp.diff(gmp, mp.mpf(float(r0)), k)) if k else float(gmp(mp.mpf(float(r0)))) for k in range(4)]
            got = drv.jets(np.array(r0))
            for k in range(4):
                scale = max(abs(ref[k]), 1e-30) if k == 0 else max(abs(ref[k]), 1e-6 * abs(ref[1]) + 1e-30)
                rel = abs(got[k] - ref[k]) / scale
                worst = max(worst, rel)
                ok = ok and rel < 1e-9
    print(f"  g, g', g'', g''' against mpmath (40 digits) at 15 points, three widths: worst relative difference "
          f"{worst:.1e}")
    check(C_PROF, ok)

    # the join
    ok = True
    for sig in SIGS:
        drv = Drive(sig)
        eps = 1e-9 * drv.D
        tail = lambda rt_: np.stack([rt_**-3, -3 * rt_**-4, 12 * rt_**-5, -60 * rt_**-6])  # noqa: E731
        for side in (-eps, eps):
            ok = ok and np.max(np.abs(drv.jets(np.array(drv.R1 + side)) - np.array([1.0, 0, 0, 0]))) < 1e-12
            rt_ = np.array(drv.R2 + side)
            ok = ok and np.max(np.abs(drv.jets(rt_) - tail(rt_)) / np.abs(tail(rt_))) < 1e-12
        inside = drv.jets(np.array([0.2 * drv.R1, 0.9 * drv.R1]))
        ok = ok and np.max(np.abs(inside[1:])) == 0 and np.max(np.abs(inside[0] - 1)) == 0
        rt = np.array([drv.R2 + 1e-9, drv.R2 + 0.5, 3.0, 10.0])
        Gt = drv.jets(rt)
        want = np.stack([rt**-3, -3 * rt**-4, 12 * rt**-5, -60 * rt**-6])
        ok = ok and np.max(np.abs(Gt - want) / np.abs(want)) < 1e-12
        Kin = kfun_drive(drv, 1.0)(np.array([[0.3 * drv.R1, 0.0, 0.0], [0.1, 0.5 * drv.R1, 0.0], [0.0, 0.1, 0.9 * drv.R1]]).T)
        ok = ok and np.max(np.abs(Kin)) == 0
        trKt = np.trace(kfun_drive(drv, 1.0)(np.array([[2.0, 1.0, 0.5], [3.0, -1.0, 2.0]]).T), axis1=0, axis2=1)
        ok = ok and np.max(np.abs(trKt)) < 1e-14
    check(C_JOIN, ok)

    # the width map
    mpk = mp.quad(lambda tt: (tt - mp.mpf(1) / 2) ** 2 * (lambda E: E / (1 + E) ** 2 * (1 / tt**2 + 1 / (1 - tt) ** 2))(
        mp.exp(1 / tt - 1 / (1 - tt))), [0, 0.5, 1])
    kS_mp = float(mp.sqrt(12 * mpk))
    okw = abs(K_S - kS_mp) < 1e-9 and abs(K_S - K_S_DESIGN) < 1e-6
    rows = []
    for sig in SIGS:
        drv = Drive(sig)
        want = TABLE_WIDTH[sig]
        okw = okw and abs(drv.D - want[0]) < 5e-4 and abs(drv.R1 - want[1]) < 5e-4 and abs(drv.R2 - want[2]) < 5e-4
        rows.append(f"sigma R = {sig:g}: Delta {drv.D:.4f} R1 {drv.R1:.4f} R2 {drv.R2:.4f}")
    rr_, wr_ = AB.radial_nodes(8.0, npan=80, nper=24)
    fprime = np.abs(AB.tanh_profile(8.0)(rr_)[1])
    m1 = np.sum(wr_ * rr_ * fprime) / np.sum(wr_ * fprime)
    dw_tanh = math.sqrt(12 * np.sum(wr_ * (rr_ - m1) ** 2 * fprime) / np.sum(wr_ * fprime))
    okw = okw and abs(dw_tanh - math.pi / 8.0) < 1e-5
    print(f"  k_S = {K_S:.9f} (mpmath {kS_mp:.9f}); " + "; ".join(rows) + f"; tanh wall Delta_w at sigma R = 8: "
          f"{dw_tanh:.7f} vs pi/8 = {math.pi / 8:.7f}")
    check(C_WIDTH, okw)


def part_sym4():
    print("== sym4: mu and J from G_ab of the 4-metric")
    S = get_sym()
    t, x, y, z, v, r, G = (S[k] for k in ("t", "x", "y", "z", "v", "r", "G"))
    d, is_zero, X, mu_c = S["d"], S["is_zero"], S["X"], S["mu_c"]
    X4 = (t, x, y, z)
    X2 = sum(c**2 for c in X)
    g = sp.zeros(4, 4)
    gi = sp.zeros(4, 4)
    g[0, 0], gi[0, 0] = -1 + X2, -1
    for i in range(3):
        g[0, i + 1] = g[i + 1, 0] = -X[i]
        gi[0, i + 1] = gi[i + 1, 0] = -X[i]
        g[i + 1, i + 1] = 1
        for j in range(3):
            gi[i + 1, j + 1] = (1 if i == j else 0) - X[i] * X[j]
    assert (g * gi).applyfunc(sp.expand) == sp.eye(4)
    dg = [[[d(g[a, b], X4[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    Gam = [[[sp.expand(sum(gi[a, e] * (dg[e][b][c] + dg[e][c][b] - dg[b][c][e]) for e in range(4)) / 2)
             for c in range(4)] for b in range(4)] for a in range(4)]
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for c in range(b, 4):
            e = sum(d(Gam[a][b][c], X4[a]) - d(Gam[a][b][a], X4[c]) for a in range(4))
            e += sum(Gam[a][a][q] * Gam[q][b][c] - Gam[a][c][q] * Gam[q][b][a] for a in range(4) for q in range(4))
            Ric[b, c] = Ric[c, b] = sp.expand(e)
    Rs = sp.expand(sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4)))
    Gt = (Ric - g * Rs / 2).applyfunc(sp.expand)
    sn = -1 if MUT == "nusign" else 1
    nu = [1, sn * X[0], sn * X[1], sn * X[2]]
    mu4 = sum(Gt[a, b] * nu[a] * nu[b] for a in range(4) for b in range(4)) / (8 * sp.pi)
    J4 = [-sum(nu[a] * Gt[a, i + 1] for a in range(4)) / (8 * sp.pi) for i in range(3)]
    check(C_MU4, is_zero(mu4 - mu_c))
    check(C_J4, all(is_zero(J4[i]) for i in range(3)))


# ------------------------------------------------------------------------------------------------ adm
def part_adm():
    print("== adm: E and P as surface integrals")
    S = get_sym()
    ok, worst_E, worst_P, rows = True, 0.0, 0.0, []
    flat = lambda X: np.broadcast_to(np.eye(3)[:, :, None, None], (3, 3) + X.shape[1:])  # noqa: E731
    for sig in (4.0, 32.0):
        drv = Drive(sig)
        Kd = kfun_drive(drv, 1.0)

        def Kuse(X, Kd=Kd):
            K = Kd(X)
            if MUT == "adm_notr":  # K' with K'_ij - delta_ij tr K' = K_ij, so P loses its tr K term
                trK = K[0, 0] + K[1, 1] + K[2, 2]
                return K - np.eye(3)[:, :, None, None] * trK / 2
            return K
        radii = (0.5, 0.9, 1.0, 1.1, 2.0, 8.0)
        kmax = max(float(np.max(np.abs(Kd(R * AB.sphere_quad()[0])))) for R in radii)
        for R in radii:
            E, P = AB.adm_E(flat, R), AB.adm_P(Kuse, R)
            scale = (float(np.max(np.abs(Kd(R * AB.sphere_quad()[0])))) or kmax) * R**2
            rel = float(np.max(np.abs(P))) / scale
            rows.append(f"sigma R = {sig:g}, R = {R}: E = {E:.2e}, |P|/(max|K| R^2) = {rel:.2e}")
            if not (np.isfinite(E) and np.isfinite(rel)):
                ok = False
            worst_E = max(worst_E, abs(E))
            worst_P = max(worst_P, rel)
    print("  " + "\n  ".join(rows))
    check(C_ADM, ok and worst_E < 1e-12 and worst_P < 1e-9, f"worst |E| {worst_E:.1e}, worst |P| relative {worst_P:.1e}")
    m = 0.7

    def schw(X):
        r = np.sqrt(np.sum(X**2, axis=0))
        return np.eye(3)[:, :, None, None] * (1 + m / (2 * r) * (1.1 if MUT == "adm_m" else 1.0)) ** 4
    E = AB.adm_E(schw, 5.0)
    want = m * (1 + m / 10) ** 3
    print(f"  control, Schwarzschild m = {m}, R = 5: E = {E:.8f}, exact m psi(R)^3 = {want:.8f}")
    check(C_SCHW, abs(E - want) < 1e-6)
    Pv = np.array([0.3, -0.2, 0.5])
    P = AB.adm_P(NAT.by_K(Pv, 1.1 if MUT == "adm_p" else 1.0), 3.0)
    print(f"  control, Bowen-York P = {Pv}: surface integral {np.array2string(P, precision=10)}")
    check(C_BY, np.max(np.abs(P - Pv)) < 1e-10)


# ------------------------------------------------------------------------------------------------ energy
def fd_J(Kfun, P, h):
    """J_i = (d_j K_ij - d_i tr K) / 8 pi by fourth-order central differences of Kfun; also max |d K|."""
    h = np.asarray(h, dtype=float)
    dK = []
    for j in range(3):
        e = np.zeros_like(P)
        e[j] = h
        dK.append((-Kfun(P + 2 * e) + 8 * Kfun(P + e) - 8 * Kfun(P - e) + Kfun(P - 2 * e)) / (12 * h))
    cdiv, ctr = (0 if MUT == "fdj" else 1), (0 if MUT == "fdjtr" else 1)
    J = np.stack([(cdiv * sum(dK[j][i, j] for j in range(3)) - ctr * sum(dK[i][k, k] for k in range(3))) / (8 * np.pi)
                  for i in range(3)])
    return J, max(float(np.max(np.abs(a))) for a in dK)


def energy_quad(fields_ru, r, wr, nu=96):
    """E_eul, E_- and friends by radial nodes x Gauss-Legendre in u (weights 2 pi w_r r^2 w_u), as in natario.py."""
    u, wu = np.polynomial.legendre.leggauss(nu)
    if MUT == "quad":
        wu = wu * (1 + 0.01 * u**2)
    Rr, U = np.meshgrid(r, u, indexing="ij")
    W = 2 * np.pi * np.outer(wr * r**2, wu)
    mu, Jn = fields_ru(Rr, U)
    if MUT == "musign":
        mu = -mu
    m, _ = NAT.minus_density(mu, Jn)
    return {"E_eul": float(np.sum(mu * W)), "E_minus": float(np.sum(m * W)), "absmu": float(np.sum(np.abs(mu) * W)),
            "int_absJ": float(np.sum(Jn * W)), "mu": mu, "Jn": Jn, "m": m, "W": W}


def drive_fields_ru(drv, v, info=None):
    """mu from K and |J| by finite differences of K, at azimuth 0 (no closed form of mu or J in this path)."""
    Kfun = kfun_drive(drv, v)

    def fields(Rr, U):
        P = np.stack([Rr * U, Rr * np.sqrt(1 - U**2), np.zeros_like(Rr)])
        K = Kfun(P)
        mu = mu_from_K(K)
        h = 1e-3 * drv.D * np.maximum(1.0, Rr / 2)
        J, dKmax = fd_J(Kfun, P, h)
        if info is not None:
            info["dKmax"] = dKmax
        return mu, np.sqrt(np.sum(J**2, axis=0))
    return fields


def E_minus_ang(drv, v, r, wr):
    """Item 7: the closed-form angular integral of (-mu)_+ for J = 0, then the radial quadrature."""
    G = drv.jets(r)
    al, be = G[1] * (r * G[2] + 3 * G[1]), G[1] ** 2
    pos = al > 0
    u0 = np.where(pos, np.minimum(1.0, np.sqrt(be / (2 * np.where(pos, al, 1.0)))), 1.0)
    inner = np.where(pos, 2 * (be * u0 - 2 * al * u0**3 / 3), 2 * be - 4 * al / 3)
    return float(v**2 / 4 * np.sum(wr * r**2 * inner))


def nat_fields_ru(sig, v):
    f = NAT.tanh_profile(sig)

    def fields(Rr, U):
        mu, Jx, Jp = NAT.fields_nat(f, v, Rr, U)
        Jn = np.hypot(Jx, Jp)
        if MUT == "natJ0":
            Jn = np.zeros_like(Jn)
        return mu, Jn
    return fields


def parse_nat_table():
    pat = re.compile(r"^\s+(\d+\.\d) \|\s+(\d\.\d{3}) \|\s+([-\d.e+]+) \|\s+([-\d.e+]+) \|\s+([-\d.e+]+) \|")
    rows, on = {}, False
    with open(os.path.join(HERE, "natario_output.txt")) as fh:
        for line in fh:
            if "E_Eulerian" in line and "sigma R" in line:
                on = True
                continue
            if on:
                m = pat.match(line)
                if not m:
                    break
                rows[(float(m[1]), float(m[2]))] = (float(m[3]), float(m[4]))
    return rows


def nat_omega_fun():
    """|curl X|^2 for Natario's X, from his symbolic X (read only)."""
    S = NAT.get_sym()
    d, X, X3 = S["d"], S["X"], S["X3"]
    w = [d(X[2], X3[1]) - d(X[1], X3[2]), d(X[0], X3[2]) - d(X[2], X3[0]), d(X[1], X3[0]) - d(X[0], X3[1])]
    args_ = (S["x"], S["y"], S["z"], S["r"], S["N"][1], S["N"][2], S["N"][3], S["v"])
    return sp.lambdify(args_, [c.subs(S["t"], 0) for c in w], "numpy", cse=True)


def part_energy():
    print("== energy: controls, then E_- and E_Eulerian of the drive beside Natario's")
    S = get_sym()
    # planted truth 1: the tail
    drv = Drive(8.0)
    r, wr = tail_nodes(drv)
    vv = 0.7
    o = energy_quad(drive_fields_ru(drv, vv), r, wr)
    want = 1.5 * vv**2 * drv.c**2 * drv.R2**-5
    print(f"  control, tail of sigma R = 8, v = {vv}: quadrature {o['E_minus']:.12e}, (3/2) v^2 c^2 R2^-5 = {want:.12e}")
    check(C_QUADT, abs(o["E_minus"] - want) < 1e-8 * want)

    # planted truth 2: Natario's table through this quadrature, and E_Eul = -(1/32 pi) int |curl X|^2
    ref = parse_nat_table()
    worst = 0.0
    for (sig, v), (eul, em) in sorted(ref.items()):
        rn, wn = AB.radial_nodes(sig, npan=80, nper=24)
        o = energy_quad(nat_fields_ru(sig, v), rn, wn, 96)
        worst = max(worst, abs(o["E_eul"] - eul) / abs(eul), abs(o["E_minus"] - em) / abs(em))
    print(f"  control, Natario's fields through this quadrature, {len(ref)} rows of natario_output.txt: max relative "
          f"difference {worst:.1e}")
    check(C_REPRO, len(ref) == 35 and worst < 1e-5)
    om = nat_omega_fun()
    worst = 0.0
    for sig, v in ((4.0, 0.5), (16.0, 1.0)):
        rn, wn = AB.radial_nodes(sig, npan=80, nper=24)
        un, wu = np.polynomial.legendre.leggauss(96)
        Rr, U = np.meshgrid(rn, un, indexing="ij")
        W = 2 * np.pi * np.outer(wn * rn**2, wu)
        F = NAT.tanh_profile(sig)(Rr)
        P = np.stack([Rr * U, Rr * np.sqrt(1 - U**2), np.zeros_like(Rr)])
        w3 = stack(om(P[0], P[1], P[2], Rr, F[1] / 2, F[2] / 2, F[3] / 2, v), Rr.shape)
        c = 1 / (16 * np.pi) if MUT == "omega" else 1 / (32 * np.pi)
        pred = -c * float(np.sum(np.sum(w3**2, axis=0) * W))
        eul = energy_quad(nat_fields_ru(sig, v), rn, wn, 96)["E_eul"]
        print(f"  control, Natario sigma R = {sig:g}, v = {v}: E_Eul {eul:.8e}, -(1/32 pi) int |curl X|^2 = {pred:.8e}")
        worst = max(worst, abs(eul - pred) / abs(eul))
    check(C_OMEGA, worst < 1e-6, f"worst {worst:.1e}")

    # planted J != 0: finite-difference J of Natario's K against his closed form
    sym_n = NAT.get_sym()
    worst = 0.0
    rng = np.random.default_rng(91)
    for sig, v in ((4.0, 0.7), (16.0, 1.3)):
        f = NAT.tanh_profile(sig)

        def Kn(P, f=f, v=v):
            r_ = np.sqrt(np.sum(P**2, axis=0))
            F = f(r_)
            return NAT.ev(sym_n["K_f"], P, r_, F[1] / 2, F[2] / 2, F[3] / 2, v)
        Rr = 1 + rng.uniform(-3, 3, size=(1, 60)) / sig
        U = rng.uniform(-0.95, 0.95, size=(1, 60))
        P = np.stack([Rr * U, Rr * np.sqrt(1 - U**2), np.zeros_like(Rr)])
        Jfd, _ = fd_J(Kn, P, 1e-3 / sig)
        mu_c, Jx, Jp = NAT.fields_nat(f, v, Rr, U)
        ref_ = np.stack([Jx, Jp, np.zeros_like(Jx)])
        worst = max(worst, np.max(np.abs(Jfd - ref_)) / np.max(np.abs(ref_)))
    check(C_FDJN, worst < 1e-6, f"worst {worst:.1e} of max |J| (the closed-form J is not zero)")

    sigs = (4.0, 16.0) if QUICK else SIGS
    vs = (0.001, 0.01, 0.1, 1.0) if QUICK else VS
    nodes = dict(npan=4, nper=4, ntail=8) if MUT == "coarse" else dict(npan=40, nper=16, ntail=64)
    nu0 = 8 if MUT == "coarse" else 96
    print("  sigma R |   v   | E_Eulerian   | E_-          | E_-/v^2      | E_- Natario  | E_- / Natario | "
          "E_Eul Natario | E_- angular  | rel diff ang | rel change doubled")
    rows, chs, angs, enul, fdj0 = {}, [], [], [], []
    for sig in sigs:
        drv = Drive(sig)
        rb, wb = nodes_drive(drv, **nodes)
        rd, wd = nodes_drive(drv, npan=2 * nodes["npan"], nper=2 * nodes["nper"], ntail=2 * nodes["ntail"])
        ra_, wa_ = nodes_drive(drv, npan=80, nper=32, ntail=128)
        for v in vs:
            info = {}
            b = energy_quad(drive_fields_ru(drv, v, info), rb, wb, nu0)
            d_ = energy_quad(drive_fields_ru(drv, v), rd, wd, 192)
            ang = E_minus_ang(drv, v, ra_, wa_)
            ch = abs(b["E_minus"] - d_["E_minus"]) / d_["E_minus"]
            chs.append(ch)
            angs.append(abs(b["E_minus"] - ang) / ang)
            enul.append(abs(b["E_eul"]) / b["absmu"])
            fdj0.append(float(np.max(b["Jn"])) / info["dKmax"])
            rows[(sig, v)] = b["E_minus"]
            nat = ref.get((sig, v))
            nm, ne = (nat[1], nat[0]) if nat else (float("nan"), float("nan"))
            print(f"  {sig:7.1f} | {v:5.3f} | {b['E_eul']:12.4e} | {b['E_minus']:12.5e} | {b['E_minus'] / v**2:12.6e} | "
                  f"{nm:12.5e} | {b['E_minus'] / nm:13.4e} | {ne:13.5e} | {ang:12.5e} | {angs[-1]:12.1e} | {ch:.1e}",
                  flush=True)
    check(C_CONV, max(chs) < 1e-4, f"worst {max(chs):.1e}")
    check(C_ANG, max(angs) < 1e-4, f"worst {max(angs):.1e}")
    check(C_ENUL, max(enul) < 1e-7, f"worst |int mu dV| / int |mu| dV = {max(enul):.1e}")
    check(C_FDJ0, max(fdj0) < 1e-6, f"worst max|J_fd| / max|dK| = {max(fdj0):.1e}")
    ps = {sig: [math.log(rows[(sig, b)] / rows[(sig, a)]) / math.log(b / a) for a, b in zip(vs[:-1], vs[1:])]
          for sig in sigs}
    print("  local exponent p = d ln E_- / d ln v between successive v")
    print("  sigma R | " + " | ".join(f"{a:g}-{b:g}" for a, b in zip(vs[:-1], vs[1:])))
    for sig in sigs:
        print(f"  {sig:7.1f} | " + " | ".join(f"{p:.5f}" for p in ps[sig]))
    pw = max(abs(p - 2) for sig in sigs for p in ps[sig])
    check(C_EXP, pw < 0.005, f"worst |p - 2| = {pw:.1e}")
    sig = 4.0
    pn = []
    for a, b in ((0.001, 0.01), (0.01, 0.1)):
        rn, wn = AB.radial_nodes(sig, npan=80, nper=24)
        ea = energy_quad(nat_fields_ru(sig, a), rn, wn, 96)["E_minus"]
        eb = energy_quad(nat_fields_ru(sig, b), rn, wn, 96)["E_minus"]
        pn.append(math.log(eb / ea) / math.log(b / a))
    print(f"  control, Natario sigma R = 4: p between 0.001-0.01 and 0.01-0.1: {pn[0]:.5f}, {pn[1]:.5f}")
    check(C_EXPNAT, abs(pn[0] - 1) < 0.02 and abs(pn[1] - 1) < 0.02)

    # the split at J = 0
    drv = Drive(8.0)
    rb, wb = nodes_drive(drv)
    u, _ = np.polynomial.legendre.leggauss(96)
    Rr, U = np.meshgrid(rb, u, indexing="ij")
    P = np.stack([Rr * U, Rr * np.sqrt(1 - U**2), np.zeros_like(Rr)])
    mu = mu_from_K(kfun_drive(drv, 1.0)(P))
    m0, _ = NAT.minus_density(mu, np.zeros_like(mu))
    worst = float(np.max(np.abs(m0 - np.maximum(0.0, -mu))))
    o = energy_quad(drive_fields_ru(drv, 1.0), rb, wb)
    dE = abs(o["E_minus"] - float(np.sum(np.maximum(0.0, -o["mu"]) * o["W"]))) / o["E_minus"]
    bound = 0.5 * float(np.sum(o["Jn"] * o["W"])) / o["E_minus"]  # m(mu, |J|) is 1/2-Lipschitz in |J|
    print(f"  at J = 0, minimal split vs (-mu)_+: max node difference {worst:.1e}; E_- with the finite-difference J "
          f"vs (-mu)_+: relative {dE:.2e}, bound (1/2) int |J_fd| dV / E_- = {bound:.2e}")
    check(C_SPL0, worst < 1e-14 and dE <= bound)

    print("  E_- of a tail-cut datum g_id = g (1 - S((r - ra)/(rb - ra))), rb = 1.8 ra, by the closed-form angular "
          "integral, relative to the uncut drive")
    print("  sigma R | " + " | ".join(f"ra = {a:g}" for a in (2.0, 3.0, 4.0, 6.0, 12.0)))
    for sig in SIGS:
        drv = Drive(sig)
        r0, w0 = nodes_drive(drv, npan=80, nper=32, ntail=128)
        e0 = E_minus_ang(drv, 1.0, r0, w0)
        out = []
        for a in (2.0, 3.0, 4.0, 6.0, 12.0):
            dc = Drive(sig, cut=(a, 1.8 * a))
            rc, wc = nodes_drive(dc, npan=80, nper=32)
            out.append(f"{E_minus_ang(dc, 1.0, rc, wc) / e0 - 1:+.2e}")
        print(f"  {sig:7.1f} | " + " | ".join(out))


# ------------------------------------------------------------------------------------------------ kappa
def lp_cube(fun_ru, r, wr, nu=96):
    """sum |f|^3 dV over the ball (|f|^2 under --mutate=kap)."""
    p = 2 if MUT == "kap" else 3
    x, w = np.polynomial.legendre.leggauss(nu)  # two half intervals, since |tr K|^3 has a kink at u = 0
    u, wu = np.concatenate([(x - 1) / 2, (x + 1) / 2]), np.concatenate([w / 2, w / 2])
    Rr, U = np.meshgrid(r, u, indexing="ij")
    W = 2 * np.pi * np.outer(wr * r**2, wu)
    return float(np.sum(np.abs(fun_ru(Rr, U)) ** p * W))


def kappa_rad(drv, v, r, wr):
    G = drv.jets(r)
    L3 = (v**3 * np.pi * np.sum(wr * r**2 * np.abs(r * G[2] + 4 * G[1]) ** 3)) ** (1 / 3)  # int |u|^3 dOmega = pi
    return L3 / (2 * math.sqrt(AB.S_SOB))


def part_kappa():
    print("== kappa: kappa_K = ||tr K||_L3 / (2 sqrt S) and the speeds where it is 1 and sqrt 3")
    a = 1.7
    r = np.linspace(0, 8, 81)
    x, w = np.polynomial.legendre.leggauss(16)
    rs = np.concatenate([(hi - lo) / 2 * x + (hi + lo) / 2 for lo, hi in zip(r[:-1], r[1:])])
    wrs = np.concatenate([(hi - lo) / 2 * w for lo, hi in zip(r[:-1], r[1:])])
    got = lp_cube(lambda Rr, U: a * np.exp(-Rr**2), rs, wrs)
    want = a**3 * math.pi**1.5 / 3**1.5
    print(f"  control, tr K = a exp(-r^2), a = {a}: quadrature {got:.12e}, a^3 pi^(3/2) / 3^(3/2) = {want:.12e}")
    check(C_L3, abs(got - want) < 1e-10 * want)
    ok, worst = True, 0.0
    print("  sigma R | kappa_K / v | v at kappa_K = 1 | v at kappa_K = sqrt 3 | kappa_K at v = " + ", ".join(
        f"{v:g}" for v in VS))
    for sig in SIGS:
        drv = Drive(sig)
        rb, wb = nodes_drive(drv, npan=80, nper=24, ntail=128)
        k1 = kappa_rad(drv, 1.0, rb, wb)
        Kfun = kfun_drive(drv, 1.0)

        def trk(Rr, U, Kfun=Kfun):
            P = np.stack([Rr * U, Rr * np.sqrt(1 - U**2), np.zeros_like(Rr)])
            K = Kfun(P)
            return K[0, 0] + K[1, 1] + K[2, 2]
        k3 = (lp_cube(trk, rb, wb) ** (1 / 3)) / (2 * math.sqrt(AB.S_SOB))
        worst = max(worst, abs(k3 - k1) / k1)
        print(f"  {sig:7.1f} | {k1:11.5f} | {1 / k1:16.5f} | {math.sqrt(3) / k1:21.5f} | "
              + ", ".join(f"{k1 * v:.4f}" for v in VS))
    check(C_KAP, worst < 1e-8, f"worst relative difference {worst:.1e}")
    print("  the same for the tail-cut data g_id (rb = 1.8 ra), kappa_K / v and the speed where it is 1")
    for sig, ra in ((4.0, 3.0), (8.0, 3.0), (16.0, 2.0), (32.0, 2.0)):
        dc = Drive(sig, cut=(ra, 1.8 * ra))
        rc, wc = nodes_drive(dc, npan=80, nper=24)
        k1 = kappa_rad(dc, 1.0, rc, wc)
        print(f"  sigma R = {sig:g}, ra = {ra:g}: kappa_K / v = {k1:.5f}, v at kappa_K = 1: {1 / k1:.5f}")


# ------------------------------------------------------------------------------------------------ identity
def id_fields(drv, v):
    """K and mu from the closed-form K_f on the grid, J = 0 (checked symbolically for every g)."""
    S = get_sym()

    def fields(X):
        r = np.sqrt(np.sum(X**2, axis=0))
        rs = np.where(r == 0, 1.0, r)
        G = drv.jets(rs)
        K = stack(S["K_f"](X[0], X[1], X[2], rs, G[0], G[1], G[2], G[3], v), r.shape)
        if MUT == "kx2":
            K = 2 * K
        mu = mu_from_K(K)
        if MUT == "mugrid":
            mu = mu * (1 + 0.1 * r)
        if MUT == "notrk":
            K = K - np.eye(3)[:, :, None, None, None] * (K[0, 0] + K[1, 1] + K[2, 2]) / 3
        return K, mu, np.zeros((3,) + r.shape)
    return fields


def kappa_cut(drv):
    rc, wc = nodes_drive(drv, npan=80, nper=24)
    return kappa_rad(drv, 1.0, rc, wc)


def e0_name(i):
    return ("e1", "e+", "e-")[i]


def run_case(sig, a, L, Ns, full=False, diag=False):
    """Witten identity on the tail-cut datum for sigma R = sig at v = a v1 (kappa_K = a), grids Ns, eps0 = e1 (+ e+- if full)."""
    ra, rb = L / 2, 0.9 * L
    drv = Drive(sig, cut=(ra, rb))
    k1 = kappa_cut(drv)
    v = a / k1
    rq, wq = nodes_drive(drv, npan=80, nper=24)
    q = energy_quad(drive_fields_ru(drv, v), rq, wq, 96)
    eps0s = [NAT.E1, NAT.EXPLUS, NAT.EXMINUS] if full else [NAT.E1]
    tol = 1e-4 if MUT == "loose" else 1e-11
    res = []
    for N in Ns:
        t0 = time.time()
        outs = NAT.solve_spinor(id_fields(drv, v), L, N, eps0s, shift=0.5, tol=tol)
        dV = (2 * L / N) ** 3
        for i, o in enumerate(outs):
            rel = abs(o["G"] + o["intT"]) / o["G"]
            absmu = o["E_minus"] * 2 * dV / dV  # placeholder, replaced below
            res.append(dict(sig=sig, a=a, v=v, L=L, N=N, name=e0_name(i), o=o, rel=rel, q=q, k1=k1,
                            t=time.time() - t0, diag=diag))
        print(f"  sigma R = {sig:g}, kappa_K = {a}, v = {v:.5f}, L = {L:g}, ra = {ra:g}, rb = {rb:g}, N = {N}: "
              f"{time.time() - t0:.0f} s", flush=True)
        for r_ in res[-len(outs):]:
            o = r_["o"]
            e_abs = q["absmu"]
            print(f"    {r_['name']:3s} iters {o['it']:3d} | D~eps/|B(eps0)| {o['res']:.1e} | |eps-eps0|/|K| "
                  f"{o['dEps'] / o['Krms']:.2e} | G {o['G']:.6e} | int T {o['intT']:.6e} | |G+int T|/G {r_['rel']:.2e} | "
                  f"/(G+int|mu|) {abs(o['G'] + o['intT']) / (o['G'] + e_abs):.2e} | E_eul grid/int|mu| "
                  f"{o['E_eul'] / e_abs:+.1e} | E_- grid {o['E_minus']:.6e} vs quad {q['E_minus']:.6e}", flush=True)
    return res


def judge_cases(res_all):
    worst = {"res": 0.0, "wit": 0.0, "eul": 0.0, "em": 0.0}
    ok_iter = True
    by_case = {}
    for r_ in res_all:
        if r_["diag"]:
            continue
        by_case.setdefault((r_["sig"], r_["a"], r_["name"]), []).append(r_)
        o = r_["o"]
        ok_iter = ok_iter and o["it"] >= 3 and o["dEps"] > 1e-3 * o["Krms"]
    for key, lst in by_case.items():
        fin = max(lst, key=lambda x: x["N"])
        o = fin["o"]
        worst["res"] = max(worst["res"], o["res"])
        worst["wit"] = max(worst["wit"], fin["rel"])
        if key[2] == "e1":
            worst["eul"] = max(worst["eul"], abs(o["E_eul"]) / fin["q"]["absmu"])
            worst["em"] = max(worst["em"], abs(o["E_minus"] - fin["q"]["E_minus"]) / fin["q"]["E_minus"])
    return worst, ok_iter


def part_port():
    sig, v, L, N = 2.0, 0.5, 8.0, 64
    f = AB.tanh_profile(sig)
    ref = AB.solve_spinor(f, v, L, N, NAT.E1)
    got = NAT.solve_spinor(NAT.alc_fields(f, v), L, N, [NAT.E1])[0]
    rel = {k: abs(got[k] - ref[k]) / abs(ref[k]) for k in ("G", "intT", "intTm", "intTp", "E_minus", "E_eul")}
    print(f"  control, Alcubierre (sigma R = {sig:g}, v = {v}, L = {L:g}, N = {N}): #58's G = {ref['G']:.6e}, ported "
          f"{got['G']:.6e}, iterations {ref['it']} and {got['it']}, max relative difference {max(rel.values()):.1e}")
    check(C_PORT, max(rel.values()) < 1e-9 and ref["it"] == got["it"])
    sig, v, L = 4.0, 0.5, 5.0
    N = 128
    f = NAT.tanh_profile(sig)
    outs = NAT.solve_spinor(NAT.nat_fields(f, v), L, N, [NAT.E1, NAT.EXPLUS, NAT.EXMINUS], shift=0.5)
    wit = 0.0
    for name, o in zip(("e1", "e+", "e-"), outs):
        terms = o["G"] + np.linalg.norm(o["xi"]) * o["absJ"]
        wit = max(wit, abs(o["G"] + o["intT"]) / terms)
        print(f"    Natario sigma R = {sig:g}, v = {v}, L = {L:g}, N = {N}, {name}: iters {o['it']}, G {o['G']:.6e}, "
              f"int T {o['intT']:.6e}, |G + int T| / (G + |xi0| int|J|) {abs(o['G'] + o['intT']) / terms:.1e}")
    check(C_NATID, wit < 1e-8, f"worst {wit:.1e}")


IDCASES = [
    # sigma R, a = kappa_K / 1, L, grids, all three eps0 at the finest grid
    (4.0, (0.25, 0.5, 0.9), 4.0, (64, 96, 128), True, False),
    (8.0, (0.5,), 3.0, (128, 160), False, False),
    (4.0, (0.5,), 6.0, (96,), False, True),  # same h = 0.125 as (L = 4, N = 64), shown but not judged
]


def part_first():
    sig, L, N = 4.0, 4.0, 96 if QUICK else 128
    drv = Drive(sig, cut=(L / 2, 0.9 * L))
    g0, g = NAT.gammas()
    rng = np.random.default_rng(91)
    ok_unit = True
    for _ in range(20):
        Xv = rng.normal(size=3)
        s_ = sum(Xv[j] * (g[j] @ g0 @ np.array(NAT.E1, dtype=complex)) for j in range(3))
        ok_unit = ok_unit and abs(np.linalg.norm(s_) - np.linalg.norm(Xv)) < 1e-12
    print(f"  |X_j gamma^j gamma^0 eps0| = |X| |eps0| for random X: {ok_unit}")
    xg = -L + 2 * L / N * (np.arange(N) + 0.5)
    Xg = np.stack(np.meshgrid(xg, xg, xg, indexing="ij"))
    misses = []
    for v in (0.01, 0.005):
        outs = NAT.solve_spinor(id_fields(drv, v), L, N, [NAT.E1], shift=0.5)
        Xn = X_numeric(drv, v, Xg)
        rms_x = math.sqrt(np.mean(np.sum(Xn**2, axis=0)))
        ratio = outs[0]["dEps"] / (rms_x / 4)  # per-component rms of psi vs (1/2)|X|/2 for |eps0| = 1 in 4 components
        misses.append(abs(ratio - 1))
        print(f"  first order, sigma R = {sig:g}, v = {v}, N = {N}: rms psi per component / (rms|X| / 4) = {ratio:.7f}")
    check(C_FIRST, ok_unit and misses[0] < 0.1 and misses[1] < 0.6 * misses[0],
          f"miss {misses[0]:.4f} at v = 0.01 and {misses[1]:.4f} at v = 0.005")


def part_identity():
    print("== identity: the Witten solve on the tail-cut datum (design section 3)")
    part_port()
    part_first()
    res_all = []
    if args.idcase:
        sig_s, a_s, N_s, *rest = args.idcase.split(":")
        full = bool(rest and rest[0] == "full")
        L = {4.0: 4.0, 8.0: 3.0}[float(sig_s)]
        res_all += run_case(float(sig_s), float(a_s), L, (int(N_s),), full)
    else:
        cases = [(4.0, (0.5,), 4.0, (128,), False, False)] if QUICK else IDCASES
        for sig, aa, L, Ns, full, diag in cases:
            for a in aa:
                last_full = full and a == max(aa)
                res_all += run_case(sig, a, L, Ns, last_full, diag)
    worst, ok_iter = judge_cases(res_all)
    check(C_ITER, ok_iter)
    check(C_RES, worst["res"] < 1e-8, f"worst {worst['res']:.1e}")
    check(C_WIT, worst["wit"] < 1e-3, f"worst |G + int T| / G {worst['wit']:.1e} at the finest grid of each case")
    check(C_GEUL, worst["eul"] < 1e-5, f"worst |grid E_eul| / int|mu| dV {worst['eul']:.1e}")
    check(C_GEM, worst["em"] < 1e-3, f"worst {worst['em']:.1e}")


# ------------------------------------------------------------------------------------------------ mutations
MUT_EXPECT = {
    "curl": [("sym3", [C_CURL, C_J3]), ("sym4", [C_J4]), ("energy", [C_FDJ0, C_ENUL, C_EXP, C_ANG])],
    "beta2": [("sym3", [C_MU3, C_TRK])],
    "Jsign": [("sym3", [])],
    "nusign": [("sym4", [C_MU4])],
    "prof3": [("sym3", [C_PROF])],
    "join": [("sym3", [C_PROF, C_JOIN, C_WIDTH])],
    "width": [("sym3", [C_WIDTH])],
    "mucoef": [("sym3", [C_NUM])],
    "adm_notr": [("adm", [C_ADM])],
    "adm_m": [("adm", [C_SCHW])],
    "adm_p": [("adm", [C_BY])],
    "quad": [("energy", [C_QUADT, C_REPRO, C_ANG, C_ENUL])],
    "coarse": [("energy", [C_CONV])],
    "musign": [("sym3", [C_MU3]), ("energy", [C_QUADT, C_REPRO]), ("identity", [C_WIT])],
    "natJ0": [("energy", [C_EXPNAT, C_REPRO])],
    "fdj": [("energy", [C_FDJN, C_FDJ0])],
    "fdjtr": [("energy", [C_FDJ0])],
    "omega": [("energy", [C_OMEGA])],
    "split_old": [("energy", [C_SPL0])],
    "kap": [("kappa", [C_KAP, C_L3])],
    "port": [("identity", [C_PORT, C_WIT])],
    "norm": [("identity", [C_PORT, C_WIT, C_NATID])],
    "notrk": [("identity", [C_ITER])],
    "loose": [("identity", [C_RES])],
    "kx2": [("identity", [C_FIRST])],
    "mugrid": [("identity", [C_GEM, C_GEUL])],
}
MUT_SILENT = {
    "Jsign": [("sym3", [C_J3])],
    "musign": [("energy", [C_ENUL, C_EXP, C_CONV, C_ANG, C_SPL0])],
    "fdjtr": [("energy", [C_FDJN])],
    "port": [("identity", [C_NATID])],
    "kx2": [("identity", [C_WIT])],
}
FLAGS = {"identity": ["--quick"], "energy": ["--quick"]}
CHECK_NAMES = {val for key, val in list(globals().items()) if key.startswith("C_")}


def run_sub(part, mut):
    cmd = [sys.executable, "-B", os.path.abspath(__file__), f"--part={part}"] + FLAGS.get(part, []) + (
        [f"--mutate={mut}"] if mut else [])
    env = dict(os.environ, OMP_NUM_THREADS="1")
    p = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True, env=env)
    out = p.stdout.splitlines()
    return p.returncode, [ln for ln in out if ln.startswith("  [FAIL] ")], [ln for ln in out if ln.startswith("  [PASS] ")]


def part_mutations():
    print("== mutations: each must make its named checks fail, the silent checks must pass, unmutated quick runs pass")
    covered = {n for lst in MUT_EXPECT.values() for _, names in lst for n in names}
    check("every check is named by a mutation", CHECK_NAMES <= covered,
          f"{len(CHECK_NAMES)} checks, unnamed {sorted(CHECK_NAMES - covered)}")
    jobs = [("", part, [], []) for part in ("sym3", "sym4", "adm", "energy", "kappa", "identity")]
    silent = {(m, p): names for m, lst in MUT_SILENT.items() for p, names in lst}
    for m, lst in MUT_EXPECT.items():
        for part, names in lst:
            jobs.append((m, part, names, silent.get((m, part), [])))
    for m, lst in MUT_SILENT.items():
        for part, names in lst:
            if not any(j[0] == m and j[1] == part for j in jobs):
                jobs.append((m, part, [], names))
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = []
        for j in jobs:
            futs.append(ex.submit(run_sub, j[1], j[0]))
        for (m, part, names, sil), fut in zip(jobs, futs):
            code, fails, passes = fut.result()
            if not m:
                check(f"unmutated {part} passes", code == 0 and not fails, f"exit {code}, {len(fails)} failed")
                continue
            missing = [n for n in names if not any(ln.startswith(f"  [FAIL] {n}") for ln in fails)]
            loud = [n for n in sil if any(ln.startswith(f"  [FAIL] {n}") for ln in fails)]
            unseen = [n for n in sil if not any(ln.startswith(f"  [PASS] {n}") for ln in passes)]
            ok = not missing and not loud and not unseen and (code == 1 if names else True)
            check(f"--mutate={m} ({part}) fails {len(names)} named, keeps {len(sil)} silent", ok,
                  f"exit {code}, {len(fails)} failed" + (f", NOT failed: {missing}" if missing else "")
                  + (f", FAILED but must be silent: {loud}" if loud else "")
                  + (f", silent check not run: {unseen}" if unseen else ""))


PARTS = {"sym3": part_sym3, "sym4": part_sym4, "adm": part_adm, "energy": part_energy, "kappa": part_kappa,
         "identity": part_identity, "mutations": part_mutations}
if MUT and MUT not in MUT_EXPECT:
    sys.exit(f"unknown mutation {MUT}")
sel = "mutations" if args.controls else args.part
if sel == "sym":
    todo = ["sym3", "sym4"]
elif sel == "all":
    todo = ["sym3", "sym4", "adm", "energy", "kappa", "identity"]
else:
    todo = [sel] if sel in PARTS else []
for name in todo:
    PARTS[name]()
print("FAILED: " + ", ".join(FAILED) if FAILED else "all checks passed")
sys.exit(1 if FAILED else 0)
