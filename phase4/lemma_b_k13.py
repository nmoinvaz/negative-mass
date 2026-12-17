#!/usr/bin/env python3
"""Issue #13: Lemma B for data that are not time-symmetric (K != 0). Algebra, refined Kato, optimisation, chain test.

    python phase4/lemma_b_k13.py [--part=all|alg|kato|opt|chain|split] [--mutate=NAME] [--selftest]

Conventions (notes/warp/mass_bounds.md): gamma^0 = i diag(1,1,-1,-1), gamma^j = [[0,sigma_j],[sigma_j,0]], <a,b> = a^H b,
nabla~_i = nabla_i + A_i with A_i = (1/2) K_ij gamma^j gamma^0, xi^j = <eps, gamma^0 gamma^j eps>, u = |eps|.

Parts:
  alg    Clifford relations; A_i Hermitian; sum_i |A_i eps|^2 = (1/4) |K|_F^2 |eps|^2; Re<eps, A_i eps> = -(1/2) K_ij xi^j;
         |eps|^4 - |xi|^2 = (|a|^2 - |b|^2)^2 + 4 (Re a^H b)^2 (so |xi| <= |eps|^2).        [sympy, exact]
  kato   D~ eps = 0 puts nabla~ eps in ker Gamma, Gamma T = gamma^i T_i, Gamma Gamma^H = 3. The sharp constant is
         |T|^2 >= (3/2) sum_i (Re<eps/|eps|, T_i>)^2, hence |nabla~ eps|^2 >= (3/2) |nabla u - q|^2 with
         q_i = (1/2) K_ij xi^j / u, |q| <= (1/2) |K|_op u, and the Young form (3/2)(1-s)(|nabla u|^2 - k^2 u^2 / s).
  opt    min_s A/(1-s) + B/s = (sqrt A + sqrt B)^2; the choice 1 + t = 1/kappa and the constants.   [sympy + numeric]
  chain  The integration chain (Young, Holder, Sobolev, the t split) against the exact minimum of the radial functional
         F(u) = a_s [int |grad u|^2 - (1/s) int k^2 u^2] - int w u^2 on flat R^3, a_s = 3(1-s)/(8 pi), u -> 1;
         planted minimum -4 pi a_s C first, then the bound -[int w + (3 (1-s)/(8 pi s)) int k^2] / (1 - kappa(s)).
  split  The pointwise minimal split w = max(0, |J| - mu) against a brute-force minimisation, and
         mu u^2 - J.xi >= -w u^2.

Mutations (each must make the run exit 1): kfac, gsign, xisign, causal, ker, plainkato, qbig, young, tcoef, dropden,
nok2, kappa_sum, fem_a, w_bad.   --selftest runs the base case and every mutation, one process each.
Exits 1 when any check fails.
"""
import argparse
import subprocess
import sys

import numpy as np
import sympy as sp
from scipy.linalg import cho_solve_banded, cholesky_banded, null_space
from scipy.optimize import minimize, minimize_scalar

MUTATIONS = ["kfac", "gsign", "xisign", "causal", "ker", "plainkato", "qbig", "young", "tcoef", "dropden", "nok2",
             "kappa_sum", "fem_a", "w_bad"]
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
args = ap.parse_args()
MUT = args.mutate
FAILED = []
S0 = 3 * (np.pi / 2) ** (4 / 3)


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILED.append(name)


# ------------------------------------------------------------------------------------------ gamma matrices
def gam_sym():
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    Z, I2 = sp.zeros(2), sp.eye(2)
    g0 = sp.I * sp.Matrix(sp.BlockMatrix([[I2, Z], [Z, -I2]]))
    g = [sp.Matrix(sp.BlockMatrix([[Z, s], [s, Z]])) for s in (s1, s2, s3)]
    if MUT == "gsign":
        g[2] = sp.I * g[2]
    return g0, g


def gam_np():
    g0, g = gam_sym()
    return np.array(g0.tolist(), dtype=complex), [np.array(m.tolist(), dtype=complex) for m in g]


def Re(x):
    return sp.expand((x + sp.conjugate(x)) / 2)


def Im(x):
    return sp.expand((x - sp.conjugate(x)) / (2 * sp.I))


# ------------------------------------------------------------------------------------------------ alg
def part_alg():
    print("== alg: Clifford relations and the identities for A_i = (1/2) K_ij gamma^j gamma^0")
    g0, g = gam_sym()
    I4 = sp.eye(4)
    cl = all(sp.simplify(g[i] * g[j] + g[j] * g[i] - 2 * (1 if i == j else 0) * I4) == sp.zeros(4)
             for i in range(3) for j in range(3))
    check("{gamma^i, gamma^j} = 2 delta^ij", cl)
    check("{gamma^0, gamma^j} = 0, (gamma^0)^2 = -1",
          all(g0 * g[j] + g[j] * g0 == sp.zeros(4) for j in range(3)) and g0 * g0 == -I4)
    check("gamma^j Hermitian, gamma^0 anti-Hermitian", all(g[j].H == g[j] for j in range(3)) and g0.H == -g0)
    c = sp.symbols("c1:4", real=True)
    cg = sum((c[j] * g[j] for j in range(3)), sp.zeros(4))
    check("(c.gamma)^2 = |c|^2", sp.expand(cg * cg - sum(x * x for x in c) * I4) == sp.zeros(4))
    Gam = sp.Matrix.hstack(*g)
    check("Gamma Gamma^H = 3 (Gamma = (gamma^1, gamma^2, gamma^3))", sp.expand(Gam * Gam.H) == 3 * I4)

    xr = sp.symbols("e1:5", real=True)
    xi_ = sp.symbols("f1:5", real=True)
    e = sp.Matrix([xr[a] + sp.I * xi_[a] for a in range(4)])
    kk = sp.symbols("k11 k12 k13 k22 k23 k33", real=True)
    K = sp.Matrix([[kk[0], kk[1], kk[2]], [kk[1], kk[3], kk[4]], [kk[2], kk[4], kk[5]]])
    fac = 1 if MUT == "kfac" else sp.Rational(1, 2)
    A = [sum((fac * K[i, j] * g[j] * g0 for j in range(3)), sp.zeros(4)) for i in range(3)]
    n2 = Re((e.H * e)[0])
    check("A_i Hermitian (symbolic K)", all(sp.expand(A[i].H - A[i]) == sp.zeros(4) for i in range(3)))
    lhs = sum(Re(((A[i] * e).H * (A[i] * e))[0]) for i in range(3))
    frob = sum(K[i, j] ** 2 for i in range(3) for j in range(3))
    d = sp.expand(lhs - frob * n2 / 4)
    check("sum_i |A_i eps|^2 = (1/4) |K|_F^2 |eps|^2", d == 0, "residual 0" if d == 0 else f"{d}")
    sgn = 1 if MUT == "xisign" else -1
    xi = [Re(sp.expand((e.H * g0 * g[j] * e)[0])) for j in range(3)]
    imx = [Im(sp.expand((e.H * g0 * g[j] * e)[0])) for j in range(3)]
    check("xi^j = <eps, gamma^0 gamma^j eps> is real", all(x == 0 for x in imx))
    dd = [sp.expand(Re(sp.expand((e.H * A[i] * e)[0])) - sgn * sp.Rational(1, 2) * sum(K[i, j] * xi[j] for j in range(3)))
          for i in range(3)]
    check("Re<eps, A_i eps> = -(1/2) K_ij xi^j", all(x == 0 for x in dd))
    a = sp.Matrix([e[0], e[1]])
    b = sp.Matrix([e[2], e[3]])
    ab = (a.H * b)[0]
    sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    xi_s = [sp.expand(-2 * Im(sp.expand((a.H * s * b)[0]))) for s in sig]
    check("xi^j = -2 Im(a^H sigma_j b)", all(sp.expand(xi[j] - xi_s[j]) == 0 for j in range(3)))
    third = Im(ab) if MUT == "causal" else Re(ab)
    dc = sp.expand(n2 ** 2 - sum(x * x for x in xi) - (Re((a.H * a)[0]) - Re((b.H * b)[0])) ** 2 - 4 * third ** 2)
    check("|eps|^4 - |xi|^2 = (|a|^2 - |b|^2)^2 + 4 (Re a^H b)^2 >= 0", dc == 0, "residual 0" if dc == 0 else "nonzero")


# ----------------------------------------------------------------------------------------------- kato
def build_gamma(g):
    if MUT == "ker":
        return np.hstack([g[0], g[1], np.zeros((4, 4), complex)])
    return np.hstack(g)


def part_kato():
    print("== kato: the refined Kato inequality for nabla~ eps in ker Gamma, with the K shift")
    rng = np.random.default_rng(13)
    g0, g = gam_np()
    Gam = build_gamma(g)
    Nk = null_space(Gam)
    check("ker Gamma has complex dimension 8 (of 12)", Nk.shape[1] == 8, f"{Nk.shape[1]}")

    def rand_c(n):
        return rng.normal(size=n) + 1j * rng.normal(size=n)

    def Xc(c, eh):
        return np.concatenate([c[i] * eh for i in range(3)])

    dev, ratios, rmax = 0.0, [], 0.0
    for _ in range(400):
        eh = rand_c(4)
        eh /= np.linalg.norm(eh)
        c = rng.normal(size=3)
        X = Xc(c, eh)
        PX = Nk @ (Nk.conj().T @ X)
        dev = max(dev, abs(np.linalg.norm(PX) ** 2 - 2 / 3 * np.linalg.norm(X) ** 2))
        T = PX
        cp = np.array([np.real(np.vdot(eh, T[4 * i:4 * i + 4])) for i in range(3)])
        ratios.append(np.sum(cp ** 2) / np.linalg.norm(T) ** 2)
    check("|P_ker X_c|^2 = (2/3) |X_c|^2 (400 random eps, c)", dev < 1e-13, f"max dev {dev:.1e}")
    check("sharp: T = P_ker X_c gives sum (Re<eps^,T_i>)^2 / |T|^2 = 2/3", abs(max(ratios) - 2 / 3) < 1e-12,
          f"max {max(ratios):.15f} min {min(ratios):.15f}")
    # random T in ker Gamma: |T|^2 >= (3/2) sum_i (Re<eps^, T_i>)^2
    worst = 0.0
    for _ in range(4000):
        eh = rand_c(4)
        eh /= np.linalg.norm(eh)
        T = Nk @ rand_c(Nk.shape[1]) if MUT != "plainkato" else Xc(rng.normal(size=3), eh)
        cp = np.array([np.real(np.vdot(eh, T[4 * i:4 * i + 4])) for i in range(3)])
        worst = max(worst, np.sum(cp ** 2) / np.linalg.norm(T) ** 2)
    check("random T in ker Gamma: sum (Re<eps^,T_i>)^2 / |T|^2 <= 2/3", worst <= 2 / 3 + 1e-12, f"max {worst:.12f}")

    # the K shift: T = nabla~ eps, nabla_i eps = T_i - A_i eps
    maxq, maxviol, maxviol_s = 0.0, -np.inf, -np.inf
    kq = 0.25 if MUT == "qbig" else 0.5
    for _ in range(4000):
        e = rand_c(4)
        u = np.linalg.norm(e)
        Km = rng.normal(size=(3, 3))
        Km = Km + Km.T
        Kop = np.max(np.abs(np.linalg.eigvalsh(Km)))
        A = [0.5 * sum(Km[i, j] * g[j] @ g0 for j in range(3)) for i in range(3)]
        T = Nk @ rand_c(Nk.shape[1])
        if rng.uniform() < 0.5:  # near-saturating T = P_ker X_c
            X = Xc(rng.normal(size=3), e / u)
            T = Nk @ (Nk.conj().T @ X)
            if MUT == "plainkato":
                T = X
        Ti = [T[4 * i:4 * i + 4] for i in range(3)]
        dnab = [Ti[i] - A[i] @ e for i in range(3)]
        du = np.array([np.real(np.vdot(e, dnab[i])) / u for i in range(3)])
        xi = np.array([np.real(np.vdot(e, g0 @ g[j] @ e)) for j in range(3)])
        q = 0.5 * Km @ xi / u
        maxq = max(maxq, np.linalg.norm(q) / (kq * Kop * u))
        Tn2 = np.linalg.norm(T) ** 2
        maxviol = max(maxviol, 1.5 * np.sum((du - q) ** 2) - Tn2)
        s = rng.uniform(0.05, 0.95)
        k = 0.5 * Kop
        maxviol_s = max(maxviol_s, 1.5 * (1 - s) * (np.sum(du ** 2) - k * k * u * u / s) - Tn2)
    check("|q| <= (1/2) |K|_op u (4000 random)", maxq <= 1 + 1e-12, f"max ratio {maxq:.6f}")
    check("|nabla~ eps|^2 >= (3/2) |nabla u - q|^2 (4000 random)", maxviol <= 1e-12, f"max (rhs - lhs) {maxviol:.2e}")
    check("|nabla~ eps|^2 >= (3/2)(1-s)(|nabla u|^2 - k^2 u^2 / s), k = |K|_op / 2", maxviol_s <= 1e-12,
          f"max (rhs - lhs) {maxviol_s:.2e}")
    # saturation of |q|: eps = (1,0,i,0) has |xi| = |eps|^2 along z; K = e_z e_z^T
    e = np.array([1, 0, 1j, 0], dtype=complex)
    xi = np.array([np.real(np.vdot(e, g0 @ g[j] @ e)) for j in range(3)])
    Km = np.diag([0.0, 0.0, 1.0])
    q = 0.5 * Km @ xi / np.linalg.norm(e)
    ratio = np.linalg.norm(q) / (kq * 1.0 * np.linalg.norm(e))
    check("|q| = (1/2) |K|_op u is attained (eps = (1,0,i,0), K = e_z e_z)", abs(ratio - 1) < 1e-12,
          f"|q| / ({kq}|K|_op u) = {ratio:.12f}")


# ------------------------------------------------------------------------------------------------ opt
def part_opt():
    print("== opt: the choices of s and t")
    A, B, s = sp.symbols("A B s", positive=True)
    f = A / (1 - s) + B / s
    sstar = sp.sqrt(B) / (sp.sqrt(A) + sp.sqrt(B))
    if MUT == "young":
        sstar = sp.sqrt(A) / (sp.sqrt(A) + sp.sqrt(B))
    d1 = sp.simplify(sp.diff(f, s).subs(s, sstar))
    check("f'(s*) = 0 at s* = sqrt B / (sqrt A + sqrt B)", d1 == 0, f"f'(s*) = {d1}")
    fv = sp.simplify(f.subs(s, sstar) - (sp.sqrt(A) + sp.sqrt(B)) ** 2)
    check("f(s*) = (sqrt A + sqrt B)^2", fv == 0, f"residual {fv}")
    ratio = sp.simplify(((1 - sstar) / sstar) - sp.sqrt(A / B))
    check("(1 - s*)/s* = sqrt(A/B)", ratio == 0, f"residual {ratio}")
    check("f'' > 0 on (0,1)", sp.simplify(sp.diff(f, s, 2) * s ** 3 * (1 - s) ** 3 - 2 * (B * (1 - s) ** 3 + A * s ** 3)) == 0)
    rng = np.random.default_rng(13)
    worst = 0.0
    for _ in range(300):
        a_, b_ = 10 ** rng.uniform(-6, 0, 2)
        r = minimize_scalar(lambda x: a_ / (1 - x) + b_ / x, bounds=(1e-9, 1 - 1e-9), method="bounded",
                            options={"xatol": 1e-13})
        worst = max(worst, abs(r.fun - (np.sqrt(a_) + np.sqrt(b_)) ** 2) / r.fun)
    check("numeric minimum over s = (sqrt A + sqrt B)^2 (300 random A, B)", worst < 1e-7, f"max rel dev {worst:.1e}")
    # t: coefficient of ||v||_6^2 vanishes when 1 + t = 1/kappa(s)
    S, k3, W, s_ = sp.symbols("S k3 W s_", positive=True)
    kap = (k3 ** 2 / s_ + 8 * sp.pi * W / (3 * (1 - s_))) / S
    onet = 1 / kap
    if MUT == "tcoef":
        onet = 1 / kap ** 2
    c6 = 3 * (1 - s_) / (8 * sp.pi) * (S - onet * k3 ** 2 / s_) - onet * W
    check("coefficient of ||v||_6^2 vanishes at 1 + t = 1/kappa(s)", sp.simplify(c6) == 0, f"{sp.simplify(c6)}")
    tt = onet - 1
    check("1 + 1/t = 1/(1 - kappa)", sp.simplify(1 + 1 / tt - 1 / (1 - kap)) == 0)
    # Young's inequality |a - b|^2 >= (1-s)|a|^2 - ((1-s)/s)|b|^2 and (1+v)^2 <= (1+1/t) + (1+t) v^2
    a_, b_, s2, t2, v_ = sp.symbols("a_ b_ s2 t2 v_", real=True)
    d1 = sp.expand((a_ - b_) ** 2 - (1 - s2) * a_ ** 2 + (1 - s2) / s2 * b_ ** 2)
    check("|a-b|^2 - (1-s)|a|^2 + ((1-s)/s)|b|^2 = (s a - b)^2 / s", sp.simplify(d1 - (s2 * a_ - b_) ** 2 / s2) == 0)
    d2 = sp.expand((1 + 1 / t2) + (1 + t2) * v_ ** 2 - (1 + v_) ** 2)
    check("(1+1/t) + (1+t) v^2 - (1+v)^2 = (t v - 1)^2 / t", sp.simplify(d2 - (t2 * v_ - 1) ** 2 / t2) == 0)


# ----------------------------------------------------------------------------------------------- chain
GL4 = np.polynomial.legendre.leggauss(4)


def make_mesh(Rmax=400.0, N=2400, beta=7.0):
    xi = np.linspace(0, 1, N + 1)
    return Rmax * np.expm1(beta * xi) / np.expm1(beta)


def gauss_pts(r):
    a, b = r[:-1], r[1:]
    h = b - a
    xg = 0.5 * (GL4[0] + 1)
    wg = 0.5 * GL4[1]
    rg = a[:, None] + h[:, None] * xg[None, :]
    return rg, h[:, None] * wg[None, :], xg


def vol_int(f, r):
    rg, wgt, _ = gauss_pts(r)
    return 4 * np.pi * np.sum(f(rg) * rg ** 2 * wgt)


def assemble(r, f):
    """tridiagonal (lower banded, 'ab' form with 2 rows) matrix of int f u^2 r^2 dr for linear elements"""
    rg, wgt, xg = gauss_pts(r)
    n = len(r)
    fr2 = f(rg) * rg ** 2 * wgt
    pa, pb = 1 - xg, xg
    d = np.zeros(n)
    o = np.zeros(n - 1)
    d[:-1] += np.sum(fr2 * pa * pa, axis=1)
    d[1:] += np.sum(fr2 * pb * pb, axis=1)
    o += np.sum(fr2 * pa * pb, axis=1)
    return d, o


def fem_min(r, a_s, wfun, k2fun, s):
    """min over nodal u of a_s int|grad u|^2 - (a_s/s) int k^2 u^2 - int w u^2 with u -> 1 (exterior u = 1 + C/r)."""
    n = len(r)
    h = np.diff(r)
    g = (r[1:] ** 3 - r[:-1] ** 3) / (3 * h)
    gd = np.zeros(n)
    go = -g / h
    gd[:-1] += g / h
    gd[1:] += g / h
    gd[-1] += r[-1]
    dw, ow = assemble(r, wfun)
    dk, ok = assemble(r, k2fun)
    hd = 4 * np.pi * (a_s * gd - dw - (a_s / s) * dk)
    ho = 4 * np.pi * (a_s * go - ow - (a_s / s) * ok)
    ab = np.zeros((2, n))
    ab[0] = hd
    ab[1, :-1] = ho
    rhs = np.zeros(n)
    rhs[-1] = 4 * np.pi * a_s * r[-1]
    cb = cholesky_banded(ab, lower=True)
    x = cho_solve_banded((cb, True), rhs)
    return 4 * np.pi * a_s * r[-1] - rhs @ x, x


def norms(r, wfun, k2fun):
    W = vol_int(lambda x: wfun(x) ** 1.5, r) ** (2 / 3)
    k3 = vol_int(lambda x: k2fun(x) ** 1.5, r) ** (1 / 3)
    iw = vol_int(wfun, r)
    ik2 = vol_int(k2fun, r)
    return W, k3, iw, ik2


def bound(S, W, k3, iw, ik2, s, mut=MUT):
    A_ = 8 * np.pi * W / (3 * S)
    B_ = k3 ** 2 / S
    kap = A_ / (1 - s) + B_ / s
    if mut == "kappa_sum":
        kap = A_ + B_
    k2term = 0.0 if mut == "nok2" else 3 * (1 - s) / (8 * np.pi * s) * ik2
    num = iw + k2term
    den = 1.0 if mut == "dropden" else (1 - kap)
    return kap, num / den


def part_chain():
    print("== chain: Young, Hoelder, Sobolev and the t split against the exact minimum on flat R^3 (S = S0)")
    r = make_mesh()
    # planted minimum: u = 1 + C (1 + r^2)^(-1/2); w = 3 a_s C (1+r^2)^(-5/2) / u - (a_s/s) k^2
    for s_, C, ck in ((0.5, 0.05, 0.0), (0.7, 0.2, 0.02), (0.3, 0.1, 0.01)):
        a_s = 3 * (1 - s_) / (8 * np.pi)
        if MUT == "fem_a":
            a_s_use = 3 / (8 * np.pi)
        else:
            a_s_use = a_s

        def k2(x, ck=ck):
            return ck * (1 + x * x) ** -3.0

        def wf(x, s_=s_, C=C, a_s=a_s, k2=k2):
            u = 1 + C * (1 + x * x) ** -0.5
            return 3 * a_s * C * (1 + x * x) ** -2.5 / u - (a_s / s_) * k2(x)

        Fm, x = fem_min(r, a_s_use, wf, k2, s_)
        Ft = -4 * np.pi * a_s * C
        check(f"planted minimum -4 pi a_s C (s = {s_}, C = {C}, k^2 amplitude {ck})", abs(Fm - Ft) < 2e-5 * abs(Ft),
              f"FEM {Fm:.8e} exact {Ft:.8e} rel {abs(Fm - Ft) / abs(Ft):.1e}")
    # the bound: -F_min <= [int w + (3(1-s)/(8 pi s)) int k^2] / (1 - kappa(s))
    print("  shape (w, k^2)     | kappa_K | s      | kappa(s) | -F_min      | bound       | -F_min / bound")
    worst = 0.0
    rng = np.random.default_rng(13)
    shapes = {"gauss/gauss": (lambda x: np.exp(-x * x), lambda x: np.exp(-x * x)),
              "shell/gauss": (lambda x: np.exp(-((x - 1.5) / 0.3) ** 2), lambda x: np.exp(-x * x / 4)),
              "narrow/wide": (lambda x: np.exp(-(x / 0.3) ** 2), lambda x: np.exp(-x * x / 25)),
              "wide/narrow": (lambda x: np.exp(-x * x / 25), lambda x: np.exp(-(x / 0.3) ** 2))}
    for name, (w0, k0) in shapes.items():
        W0, k30, iw0, ik20 = norms(r, w0, k0)
        for kap_target in (0.1, 0.5, 0.9, 0.99):
            for mix in (0.0, 0.3, 0.8):
                # kappa_K = (sqrt(A) + sqrt(B))^2 with A ~ cw W0, B ~ ck k30^2: split kappa_K by mix = sqrt(B/kappa)
                sB = mix
                sA = 1 - sB
                cw = (sA * np.sqrt(kap_target) * np.sqrt(S0 * 3 / (8 * np.pi)) / np.sqrt(W0)) ** 2 if sA > 0 else 0.0
                ck = (sB * np.sqrt(kap_target * S0)) ** 2 / k30 ** 2
                wfun = (lambda x, w0=w0, cw=cw: cw * w0(x))
                k2fun = (lambda x, k0=k0, ck=ck: ck * k0(x))
                S = S0
                W, k3, iw, ik2 = norms(r, wfun, k2fun)
                A_ = 8 * np.pi * W / (3 * S)
                B_ = k3 ** 2 / S
                kapK = (np.sqrt(A_) + np.sqrt(B_)) ** 2
                if B_ > 0 and A_ > 0:
                    sst = np.sqrt(B_) / (np.sqrt(A_) + np.sqrt(B_))
                    if MUT == "young":
                        sst = np.sqrt(A_) / (np.sqrt(A_) + np.sqrt(B_))
                elif A_ > 0:
                    sst = 1e-9
                else:
                    sst = 1 - 1e-9
                for s in (sst, float(np.clip(sst * rng.uniform(0.7, 1.3), 0.02, 0.98))):
                    kap, bnd = bound(S, W, k3, iw, ik2, s)
                    kap_true = A_ / (1 - s) + B_ / s
                    if kap_true >= 1:
                        continue
                    try:
                        Fm, _ = fem_min(r, 3 * (1 - s) / (8 * np.pi), wfun, k2fun, s)
                    except np.linalg.LinAlgError:
                        check(f"{name} kappa_K {kapK:.3f} s {s:.3f}: functional positive definite", False)
                        continue
                    ratio = -Fm / bnd
                    worst = max(worst, ratio)
                    print(f"  {name:18s} | {kapK:7.4f} | {s:6.4f} | {kap_true:8.4f} | {-Fm:11.4e} | {bnd:11.4e} | {ratio:.5f}")
    check("-F_min <= bound at every tested (shape, kappa_K, s)", worst <= 1 + 1e-6, f"max ratio {worst:.6f}")


# ---------------------------------------------------------------------------------------------- split
def part_split():
    print("== split: minimal weight w = max(0, |J| - mu)")
    rng = np.random.default_rng(13)
    worst = 0.0
    for _ in range(300):
        mu = rng.uniform(-2, 2)
        J = rng.normal(size=3) * rng.uniform(0.1, 3)
        Jn = np.linalg.norm(J)

        def obj(jm):
            return max(np.linalg.norm(jm), np.linalg.norm(J + jm) - mu) + np.linalg.norm(jm)

        best = min(minimize(obj, rng.normal(size=3), method="Nelder-Mead",
                            options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 4000}).fun for _ in range(4))
        w = max(0.0, Jn - mu / 2) if MUT == "w_bad" else max(0.0, Jn - mu)
        worst = max(worst, abs(best - w))
    check("min over splits of mu_- + |J_-| = max(0, |J| - mu) (300 random (mu, J))", worst < 1e-6, f"max dev {worst:.1e}")
    g0, g = gam_np()
    mn = np.inf
    for _ in range(20000):
        e = rng.normal(size=4) + 1j * rng.normal(size=4)
        u2 = np.vdot(e, e).real
        xi = np.array([np.real(np.vdot(e, g0 @ g[j] @ e)) for j in range(3)])
        mu = rng.uniform(-2, 2)
        J = rng.normal(size=3)
        w = max(0.0, np.linalg.norm(J) - mu)
        mn = min(mn, (mu * u2 - J @ xi + w * u2) / u2)
    check("mu |eps|^2 - J.xi >= -w |eps|^2 (20000 random)", mn >= -1e-12, f"min (T + w u^2)/u^2 = {mn:.3e}")


PARTS = {"alg": part_alg, "kato": part_kato, "opt": part_opt, "chain": part_chain, "split": part_split}


def selftest():
    bad = []
    base = subprocess.run([sys.executable, __file__, f"--part={args.part}"], capture_output=True, text=True)
    print(f"  base            exit {base.returncode}")
    if base.returncode != 0:
        bad.append("base")
    for m in MUTATIONS:
        p = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--mutate={m}"], capture_output=True, text=True)
        fails = [ln.split("] ", 1)[1].split(":")[0] for ln in p.stdout.splitlines() if ln.startswith("  [FAIL]")]
        print(f"  mutate {m:10s} exit {p.returncode}  fired: {'; '.join(fails)[:150] if fails else '(none)'}")
        if p.returncode != 1:
            bad.append(m)
    print("selftest: " + ("FAILED: " + ", ".join(bad) if bad else "base passes, every mutation exits 1"))
    return 1 if bad else 0


if args.selftest:
    sys.exit(selftest())
for name, fn in PARTS.items():
    if args.part in ("all", name):
        fn()
print("FAILED: " + ", ".join(FAILED) if FAILED else "all checks passed")
sys.exit(1 if FAILED else 0)
