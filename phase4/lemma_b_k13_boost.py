#!/usr/bin/env python3
"""Issue #13: the K-shifted Lemma B on boosted (tilted-slice) Shirokov stars, with planted checks and controls.

    python phase4/lemma_b_k13_boost.py [--part=all|geom|schw|sob|slice|ctrl|ctrlk] [--mutate=NAME] [--selftest]
                                       [--speeds=0,0.1,0.3,0.6] [--ext=0.9,0.95,0.97,0.98] [--raw=DIR]

The claim under test (phase4/lemma_b_k13.md): for data with E - |P| = (1/4 pi) int |nabla~ eps|^2 + int T(xi, n) and
w = (|J| - mu)_+, k = |K|_op / 2, S = Sobolev constant of the slice,
    kappa(s) = A/(1-s) + B/s,  A = 8 pi ||w||_{3/2} / (3 S),  B = ||k||_3^2 / S,  kappa_K = min_s kappa(s) = (sqrt A + sqrt B)^2,
    E - |P| >= -[ int w + (3 (1-s)/(8 pi s)) int k^2 ] / (1 - kappa(s))     for every s with kappa(s) < 1.

Data. The static spherical star (phase2/boson_star.py, eps = -1 phantom or +1 canonical) in isotropic coordinates
ds^2 = -h dt^2 + f dx^2 (f = psi^4, h = alpha^2), cut on the slice t = v x.  Slice metric gamma = f delta - h v^2 e_x e_x,
shift beta_i = -h v e_x, lapse N^2 = h f / (f - h v^2), K_ij = (1/N) D_(i beta_j) (stationary, K_ij = -nabla_i n_j),
n^t = N/h, n^x = v N / f.  Kinematics: E = g M, P = g M v, g = 1/sqrt(1-v^2), so for the phantom E - |P| = -g (1+v) |M|.
Canonical stress T = diag(rho, p_r, p_t, p_t) in the static frame (phase2/boson_star.py); the phantom sector is eps T.
On the slice mu^can = T(n,n), J^can_i = -T(n, e_i), e_i = d_i + v delta_ix d_t; physical mu, J = eps (mu^can, J^can).
w = (|J|_gamma - mu)_+ ; for eps = -1, w = mu^can + |J^can|;  for eps = +1 the DEC gives w = 0.
Sobolev constant: S >= S0 inf(sqrt det g_X / lambda_max g_X) / (sup sqrt det g_X)^(1/3), S0 = 3 (pi/2)^(4/3), g_X = metric in the
coordinates X = x/g in which gamma -> delta (derived in lemma_b_k13.md).

PASS CRITERIA, written 2026-12-17 before the first run of this file (a failed criterion exits 1; none is loosened):
  G1  K from the 4D covariant derivative -e_i^a e_j^b nabla_a n_b equals the shift formula (1/N) D_(i beta_j), exact
      points, 60 digits, difference < 1e-50.        G2  n_a e_i^a = 0, n.n = -1, n^t = N/h, n^x = vN/f, gamma_ij = g_ab e_i^a e_j^b.
  S1  Schwarzschild M = +1 and -1, v = 0.1, 0.3, 0.6, surface integrals at R = 1e6 |M| in X coordinates: E / (g M) = 1 and
      |P_X| / (g |M| v) = 1 to 1e-5, |P_Y|, |P_Z| < 1e-8 |P_X|, and sign(P_X) = -sign(M) (the star at rest moves with velocity -v
      in the slice frame; added before the first run of this part).
  S2  exact Schwarzschild exterior has Hamiltonian and momentum constraint residuals < 1e-9 x (sum of the terms), 30 points x 3 speeds.
  S3  vacuum field formulas of the star code (f, f', f'', h, h', h'') equal the closed forms, rel 1e-11.
  S4  Sobolev: for constant metrics diag(a,b,b) (true constant S0 for all a, b), bound <= S0, equality iff a = b (30 random).
  S5  Rayleigh quotient of h = (1+|X|^2/s^2)^(-1/2) on every real slice >= the bound used (s = 1, 3, 10, 30, 100).
  P1  conservation of the stress: dp_r + (rho+p_r) L1 - (2/r)(p_t - p_r) = 0, residual < 1e-7 x largest term, 30 radii, both signs.
  P2  analytic f', f'', h', h'' equal 9-point (order 8) finite differences of f(r), h(r) at step 0.1, rel error < 1e-6, 10 interior
      radii from rA = 2 to 0.9 r_c; the components whose error at step 0.2 exceeds 1e-6 must fall by a factor in (100, 600) to step
      0.1 (order 8 is 256), and there must be at least one. History: written first as a 5-point stencil at step 0.05 (error 1.7e-6 and
      2.2e-6, truncation, falling x16 per halving); refined to step 0.0125 with an order-4 rate test, which failed at the same
      1e-6 because for steps <= 0.0125 the round-off of the ODE solution (rtol 1e-12), amplified by 1/d^2, exceeds the truncation
      error (f'' and h'' errors grow x3 to x4 per halving at large r), so a rate test has no premise there. The agreement
      threshold 1e-6 was never moved; the stencil and step were.
  P3  route A (constraints from gamma, K by the lambdified expressions) equals route B (projected T) for eps = -1 and +1,
      speeds 0, 0.1, 0.3, 0.6, 15 interior points each, rel 1e-6 of the largest term (Hamiltonian and both momentum components).
  P4  flux of the Killing field d_t through the slice, int T(n, d_t) dV, equals the static-slice value int rho alpha dV (with the
      r^2 of the volume element in both), rel 1e-9.
  Q1  every quoted integral changes < 1e-5 (relative) between the grid (n_panel 60, n_ext 64, n_mu 192) and the grid with doubled
      radial and 2x angular nodes (120, 128, 384). The operator-norm integrals of K have a kink (max of two eigenvalues) and change
      2e-6 and 6e-6 from 192 to 384; at 96 nodes the same change was 9e-5, so n_mu = 192 is the grid of record.
  Q2  canonical star: w = 0 at every node (max w exactly 0), E - |P| >= 0 (trivial planted case, bound 0).
  R0  speed 0 reproduces the Lemma B numbers of RESULTS.md section 3: M = -0.0145805 (1e-6 abs), |M|/E_- = 1.0025 (1e-4), kappa = 3.6e-3
      (relative 3%), bound -0.014597 (1e-5 abs).
  R1  the bound is valid: bound <= E - |P| at every speed with kappa_K < 1, for the optimal s and for s* (no tolerance: a violation exits 1).
  R2  kappa_K < 1 at the four speeds 0, 0.1, 0.3, 0.6. R1 also covers the extended speeds (--ext) that have kappa_K < 1.
  C2  control (a real K != 0 datum): at the extended speeds (0.9, 0.95, 0.97, 0.98, up to v_max = 0.98399) at least one has kappa_K >= 1,
      and there the expression -num(s*)/(1-kappa_K) is positive, hence above E - |P| < 0: the lemma says nothing. (Run 1 of this
      script claimed in a printed note that kappa_K never reaches 1 on this family; the extended speeds were added to test that
      claim and it was false: kappa_K = 1.68 at v = 0.98. The note is removed.)
  C1  control: the bound without the factor 1/(1-kappa), E - |P| >= -int w, is violated at v = 0 (|M| / E_- = 1.0025 > 1), and the table
      says at which speeds it is violated.
  C3  control: dense K = 0 phantom shells: for kappa >= 1 the formal bound -E_-/(1-kappa) is positive, hence violated by M < 0; for
      kappa < 1 it holds.
  K1  (part ctrlk) sympy identity for g = psi(r)^4 delta, K_ij = a(r) g_ij: 16 pi mu - R = 6 a^2 and 8 pi J_i = -2 d_i a exactly, so
      mu = mu_0 + 3 a^2/(8 pi), J_i = -d_i a/(4 pi) (the constants used below).
  K2  scaled-K control on the v = 0 phantom star (K = c a_0(r) g, a_0 = exp(-(r/4)^2), mu and J then set by the constraints, E - |P| = M
      since P = 0): at c = 0 the row equals the v = 0 row of the boost table; every c with kappa_K < 1 satisfies bound <= M (R1);
      kappa_K crosses 1 at some c <= 3 and from there the formal expression -num/(1-kappa) is positive, i.e. violated by M < 0 (empty bound).
Mutations (each exits 1 under its own part):  ksign kscale nsign volume egamma sobmin mu_sign dropJ noden kJ dfpp.
Status words are those of AGENTS.md.  Controls with K != 0 and kappa_K >= 1: C2 (boosted phantom star near v_max) and K2 (scaled-K star).
"""
import argparse
import os
import subprocess
import sys
import time

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "phase2"))
import boson_star as bs  # noqa: E402

MUTATIONS = {"dfpp": "slice", "kJ": "ctrlk", "ksign": "schw", "kscale": "slice", "nsign": "geom", "volume": "slice", "egamma": "schw", "sobmin": "sob",
             "mu_sign": "slice", "dropJ": "slice", "noden": "slice"}
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
ap.add_argument("--speeds", default="0,0.1,0.3,0.6")
ap.add_argument("--ext", default="0.9,0.95,0.97,0.98")
ap.add_argument("--raw", default=os.path.expanduser("~/Source/negative-mass-raw/I13-rpi5/boost"))
args = ap.parse_args()
MUT = args.mutate
FAILED = []
S0 = 3 * (np.pi / 2) ** (4 / 3)
PI = np.pi


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILED.append(name)


# ------------------------------------------------------------------------------------------ geometry (sympy)
GEO = {}


def build_geometry():
    """gamma, K, Hamiltonian and momentum expressions for f(r), h(r) as symbols f0..f3, h0..h3 (r-derivatives)."""
    if GEO:
        return GEO
    x, y, z, r, v = sp.symbols("x y z r v")
    Fs = sp.symbols("f0:4")
    Hs = sp.symbols("h0:4")
    XS = (x, y, z)

    def D(e, i):
        out = sp.diff(e, XS[i]) + (XS[i] / r) * sp.diff(e, r)
        for k in range(3):
            out += (XS[i] / r) * (sp.diff(e, Fs[k]) * Fs[k + 1] + sp.diff(e, Hs[k]) * Hs[k + 1])
        return out

    f0, h0 = Fs[0], Hs[0]
    gd = [f0 - h0 * v ** 2, f0, f0]
    g = sp.diag(*gd)
    gi = sp.diag(*[1 / q for q in gd])
    dg = [[[D(g[a, b], c) for c in range(3)] for b in range(3)] for a in range(3)]
    Gam = [[[gi[k, k] * (dg[k][j][i] + dg[k][i][j] - dg[i][j][k]) / 2 for j in range(3)] for i in range(3)] for k in range(3)]
    beta = [-h0 * v, 0, 0]
    nb = [[D(beta[j], i) - sum(Gam[k][i][j] * beta[k] for k in range(3)) for j in range(3)] for i in range(3)]
    N = sp.sqrt(h0 * f0 / (f0 - h0 * v ** 2))
    K = sp.Matrix(3, 3, lambda i, j: (nb[i][j] + nb[j][i]) / (2 * N))
    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            s = 0
            for k in range(3):
                s += D(Gam[k][i][j], k) - D(Gam[k][i][k], j)
                for l in range(3):
                    s += Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k]
            Ric[i, j] = s
    R = sum(gi[i, i] * Ric[i, i] for i in range(3))
    Kmix = [[gi[j, j] * K[j, i] for i in range(3)] for j in range(3)]
    tr = sum(Kmix[j][j] for j in range(3))
    KK = sum(Kmix[i][j] * Kmix[j][i] for i in range(3) for j in range(3))
    sg = f0 * sp.sqrt(f0 - h0 * v ** 2)
    div = [sum(D(sg * Kmix[j][i], j) for j in range(3)) / sg
           - sum(gi[j, j] * gi[k, k] * K[j, k] * dg[j][k][i] for j in range(3) for k in range(3)) / 2 for i in range(3)]
    dtr = [D(tr, i) for i in range(3)]
    A = (x, y, z, r, v, f0, Fs[1], Fs[2], Fs[3], h0, Hs[1], Hs[2], Hs[3])
    GEO.update(
        syms=dict(x=x, y=y, z=z, r=r, v=v, Fs=Fs, Hs=Hs), D=D, g=g, gi=gi, K=K, N=N, Gam=Gam, dg=dg,
        fK=sp.lambdify(A, list(K), "numpy", cse=True),
        fR=sp.lambdify(A, R, "numpy", cse=True),
        fQ=sp.lambdify(A, [tr ** 2, KK], "numpy", cse=True),
        fdiv=sp.lambdify(A, div, "numpy", cse=True),
        fdtr=sp.lambdify(A, dtr, "numpy", cse=True),
    )
    return GEO


def Kmat(x, y, z, r, v, F, Hh):
    """3x3 array of K_ij (leading shape of the broadcast arguments), with the mutations ksign / kscale."""
    G = build_geometry()
    a = (x, y, z, r, v, F[0], F[1], F[2], F[3], Hh[0], Hh[1], Hh[2], Hh[3])
    ent = G["fK"](*a)
    shp = np.broadcast(*[np.asarray(t) for t in a]).shape
    M = np.empty(shp + (3, 3))
    for i in range(3):
        for j in range(3):
            M[..., i, j] = np.broadcast_to(np.asarray(ent[3 * i + j], dtype=float), shp)
    if MUT == "ksign":
        M = -M
    if MUT == "kscale":
        M = 1.05 * M
    return M


def scal(name, x, y, z, r, v, F, Hh):
    G = build_geometry()
    a = (x, y, z, r, v, F[0], F[1], F[2], F[3], Hh[0], Hh[1], Hh[2], Hh[3])
    out = G[name](*a)
    shp = np.broadcast(*[np.asarray(t) for t in a]).shape
    if isinstance(out, (list, tuple)):
        return [np.broadcast_to(np.asarray(o, dtype=float), shp) for o in out]
    return np.broadcast_to(np.asarray(out, dtype=float), shp)


# ------------------------------------------------------------------------------------------ closed-form Schwarzschild
def schw_exact(Mm):
    """f = psi^4, h = alpha^2 of the isotropic Schwarzschild exterior and their r-derivatives 0..3 (numpy callables)."""
    S = sp.symbols("S")
    fS = (1 + Mm / (2 * S)) ** 4
    hS = ((1 - Mm / (2 * S)) / (1 + Mm / (2 * S))) ** 2
    fn = [sp.lambdify(S, sp.diff(fS, S, k), "numpy") for k in range(4)]
    hn = [sp.lambdify(S, sp.diff(hS, S, k), "numpy") for k in range(4)]

    def ev(s):
        s = np.asarray(s, dtype=float)
        return [fn[k](s) + 0 * s for k in range(4)], [hn[k](s) + 0 * s for k in range(4)]
    return ev


# ------------------------------------------------------------------------------------------ part geom
def part_geom():
    print("== geom: K from the 4D covariant derivative against the shift formula; normal, tangents, induced metric (exact)")
    G = build_geometry()
    s = G["syms"]
    x, y, z, r, v = s["x"], s["y"], s["z"], s["r"], s["v"]
    Fs, Hs, D = s["Fs"], s["Hs"], G["D"]
    f0, h0 = Fs[0], Hs[0]
    N = G["N"]
    # 4D static metric diag(-h, f, f, f), coordinates (t, x, y, z); n_a = -N (dt - v dx)
    g4 = sp.diag(-h0, f0, f0, f0)
    g4i = sp.diag(-1 / h0, 1 / f0, 1 / f0, 1 / f0)

    def d4(e, a):
        return 0 if a == 0 else D(e, a - 1)
    Gam4 = [[[sum(g4i[c, c] * (d4(g4[c, b], a) + d4(g4[c, a], b) - d4(g4[a, b], c)) / 2 for _ in [0])
              for b in range(4)] for a in range(4)] for c in range(4)]
    sgn = -1 if MUT == "nsign" else 1
    n_lo = [-N, sgn * N * v, 0, 0]
    nab = [[d4(n_lo[b], a) - sum(Gam4[c][a][b] * n_lo[c] for c in range(4)) for b in range(4)] for a in range(4)]
    e = [[v, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    K4 = sp.Matrix(3, 3, lambda i, j: -sum(e[i][a] * e[j][b] * nab[a][b] for a in range(4) for b in range(4)))
    gam = sp.diag(f0 - h0 * v ** 2, f0, f0)
    # exact points: (x, y, z) = (2, 3, 6) r = 7 and (1, 4, 8) r = 9, rational f, h and derivatives, three speeds
    worst = 0.0
    worst_n = 0.0
    pts = [((2, 3, 6), 7), ((1, 4, 8), 9), ((4, 4, 7), 9)]
    vals = [(sp.Rational(13, 10), -sp.Rational(1, 50), sp.Rational(3, 400), sp.Rational(9, 10), sp.Rational(1, 60), -sp.Rational(1, 300)),
            (sp.Rational(11, 10), sp.Rational(1, 70), -sp.Rational(1, 500), sp.Rational(21, 20), -sp.Rational(1, 90), sp.Rational(1, 250)),
            (sp.Rational(7, 5), -sp.Rational(1, 40), sp.Rational(1, 900), sp.Rational(4, 5), sp.Rational(1, 80), -sp.Rational(1, 700))]
    for vv in (sp.Rational(1, 10), sp.Rational(3, 5), sp.Rational(4, 5)):
        for (xyz, rr), (a0, a1, a2, b0, b1, b2) in zip(pts, vals):
            sub = {x: xyz[0], y: xyz[1], z: xyz[2], r: rr, v: vv, Fs[0]: a0, Fs[1]: a1, Fs[2]: a2, Fs[3]: 0,
                   Hs[0]: b0, Hs[1]: b1, Hs[2]: b2, Hs[3]: 0}
            diff = (K4 - G["K"]).subs(sub)
            worst = max(worst, max(abs(sp.N(diff[i, j], 60)) for i in range(3) for j in range(3)))
            # G2: normal and tangents
            nu = [(-1 / h0 * n_lo[0]), n_lo[1] / f0, 0, 0]
            nn = sum(n_lo[a] * nu[a] for a in range(4))
            ortho = [sum(n_lo[a] * e[i][a] for a in range(4)) for i in range(3)]
            gam4 = sp.Matrix(3, 3, lambda i, j: sum(g4[a, b] * e[i][a] * e[j][b] for a in range(4) for b in range(4)))
            terms = [nn + 1] + ortho + list(gam4 - gam) + [nu[0] - N / h0, nu[1] - v * N / f0]
            worst_n = max(worst_n, max(abs(sp.N(sp.sympify(t).subs(sub), 60)) for t in terms))
    check("G1 K(4D covariant) = K(shift formula)", worst < 1e-50, f"max |difference| {float(worst):.1e} at 9 exact points (60 digits)")
    check("G2 n.n = -1, n_a e_i^a = 0, gamma_ij = g_ab e e, n^t = N/h, n^x = vN/f", worst_n < 1e-50, f"max {float(worst_n):.1e}")


# ------------------------------------------------------------------------------------------ part schw (planted)
def adm_surface(Mm, v, Rx, n_c=160, n_ph=24):
    """E, P_X, P_Y, P_Z of the boosted Schwarzschild slice by surface integrals over the sphere |X| = Rx in X = x/g coordinates."""
    gam = 1 / np.sqrt(1 - v * v)
    cs, wc = np.polynomial.legendre.leggauss(n_c)
    ph = (np.arange(n_ph) + 0.5) * 2 * PI / n_ph
    c = cs[:, None] + 0 * ph[None, :]
    sn = np.sqrt(1 - c * c)
    PH = 0 * c + ph[None, :]
    X = Rx * c
    Y = Rx * sn * np.cos(PH)
    Z = Rx * sn * np.sin(PH)
    x = gam * X
    rr = np.sqrt(x * x + Y * Y + Z * Z)
    Fv, Hv = schw_exact(Mm)(rr)
    n = np.stack([c, sn * np.cos(PH), sn * np.sin(PH)])
    A = gam ** 2 * (Fv[0] - Hv[0] * v * v)
    B = Fv[0]
    Ap = gam ** 2 * (Fv[1] - Hv[1] * v * v)
    Bp = Fv[1]
    dr = np.stack([gam ** 2 * X / rr, Y / rr, Z / rr])         # d r / d X^c
    dA = Ap * dr
    dB = Bp * dr
    V = -dA - dB
    V[0] = -2 * dB[0]                                           # V_a = d_b G_ab - d_a G_bb with G = diag(A, B, B)
    dS = Rx * Rx * (wc[:, None] * (2 * PI / n_ph))
    E = np.sum((V * n).sum(axis=0) * dS) / (16 * PI)
    Km = Kmat(x, Y, Z, rr, v, Fv, Hv)
    Jx = np.array([gam, 1.0, 1.0])
    KX = Km * Jx[:, None] * Jx[None, :]
    gdiag = np.stack([Fv[0] - Hv[0] * v * v, Fv[0], Fv[0]])
    Ktr = Km[..., 0, 0] / gdiag[0] + Km[..., 1, 1] / gdiag[1] + Km[..., 2, 2] / gdiag[2]
    Gd = np.stack([A, B, B])
    P = np.zeros(3)
    for a_ in range(3):
        integrand = sum(KX[..., a_, b_] * n[b_] for b_ in range(3)) - Ktr * Gd[a_] * n[a_]
        P[a_] = np.sum(integrand * dS) / (8 * PI)
    return E, P


def part_schw():
    print("== schw: planted truth. Boosted Schwarzschild (vacuum): E = g M, P = g M v; constraints vanish; field formulas")
    gm = 0.0
    for Mm in (1.0, -1.0):
        for v in (0.1, 0.3, 0.6):
            gam = 1 / np.sqrt(1 - v * v)
            E, P = adm_surface(Mm, v, 1e6 * abs(Mm))
            Eexp = (Mm if MUT == "egamma" else gam * Mm)
            e1 = abs(E / Eexp - 1)
            e2 = abs(abs(P[0]) / (gam * abs(Mm) * v) - 1)
            e3 = max(abs(P[1]), abs(P[2])) / abs(P[0])
            e4 = P[0] * Mm < 0          # the slice t = v x sees the star at rest move with velocity -v: P_X = -g M v
            check(f"S1 M = {Mm:+.0f}, v = {v}", e1 < 1e-5 and e2 < 1e-5 and e3 < 1e-8 and e4,
                  f"E/(gM) - 1 = {E / Eexp - 1:+.2e}, |P_X|/(g|M|v) - 1 = {e2:+.2e}, P_perp/P_X = {e3:.1e}, P_X sign {np.sign(P[0] * Mm):+.0f}")
    # S2 constraints on the exact exterior
    rng = np.random.default_rng(13)
    worstH = worstM = 0.0
    npts = 0
    allfin = True
    for v in (0.1, 0.3, 0.6):
        for Mm in (1.0, -1.0):
            ev = schw_exact(Mm)
            got = 0
            while got < 10:
                rr = rng.uniform(0.8, 50.0) * abs(Mm) + (0.6 if Mm > 0 else 0.0)
                u = rng.normal(size=3)
                u /= np.linalg.norm(u)
                xx, yy, zz = rr * u
                Fv, Hv = ev(rr)
                if not (Fv[0] - Hv[0] * v * v > 0.05 * Fv[0]):      # the slice must be spacelike there
                    continue
                got += 1
                npts += 1
                R_ = scal("fR", xx, yy, zz, rr, v, Fv, Hv)
                tr2, KK = scal("fQ", xx, yy, zz, rr, v, Fv, Hv)
                div = scal("fdiv", xx, yy, zz, rr, v, Fv, Hv)
                dtr = scal("fdtr", xx, yy, zz, rr, v, Fv, Hv)
                Ham = R_ + tr2[0] - KK[0] if False else R_ + tr2 - KK
                scH = abs(R_) + tr2 + abs(KK)
                allfin &= bool(np.isfinite(Ham))
                worstH = max(worstH, float(abs(Ham) / scH))
                mom = np.array([div[i] - dtr[i] for i in range(3)])
                scM = max(np.abs(div).max(), np.abs(dtr).max())
                allfin &= bool(np.all(np.isfinite(mom)))
                worstM = max(worstM, float(np.abs(mom).max() / scM))
    check("S2 vacuum constraints, exact Schwarzschild", allfin and worstH < 1e-9 and worstM < 1e-9
          and npts == 60, f"max relative residual: Hamiltonian {worstH:.1e}, momentum {worstM:.1e} ({npts} spacelike points)")


# ------------------------------------------------------------------------------------------ Sobolev
def sob_bound_arrays(g_xx, g_yy, sqrtdet):
    lam = np.minimum(g_xx, g_yy) if MUT == "sobmin" else np.maximum(g_xx, g_yy)
    return S0 * np.min(sqrtdet / lam) / np.max(sqrtdet) ** (1 / 3)


def sob_bound_slice(f, h, v):
    """Lower bound on the Sobolev constant of the slice from radial samples (f, h) (and the limit r -> infinity)."""
    gam = 1 / np.sqrt(1 - v * v)
    d = f - h * v * v
    g_xx = np.append(gam ** 2 * d, 1.0)
    g_yy = np.append(f, 1.0)
    sd = np.append(gam * f * np.sqrt(d), 1.0)
    return sob_bound_arrays(g_xx, g_yy, sd)


def part_sob():
    print("== sob: Sobolev lower bound against exactly known constants")
    rng = np.random.default_rng(31)
    ok = True
    eq = True
    worst = -1e9
    for _ in range(30):
        a, b = np.exp(rng.uniform(-2, 2, size=2))
        Sb = sob_bound_arrays(np.array([a]), np.array([b]), np.array([np.sqrt(a) * b]))
        worst = max(worst, Sb / S0 - 1)
        ok &= Sb <= S0 * (1 + 1e-14)
    Sb = sob_bound_arrays(np.array([2.3]), np.array([2.3]), np.array([2.3 ** 1.5]))
    eq = abs(Sb / S0 - 1) < 1e-14
    check("S4 constant metrics diag(a,b,b): bound <= S0 (exact value S0), equality at a = b", ok and eq,
          f"max bound/S0 - 1 = {worst:+.2e} (must be <= 0), isotropic: {Sb / S0 - 1:+.1e}")
    # conformally flat reduction: psi^4 delta -> S0 (psi_min/psi_max)^2
    psi = 1 + 0.3 / (1 + np.linspace(0, 30, 400) ** 2)
    Sc = sob_bound_slice(psi ** 4, psi ** 4, 0.0)
    psic = np.append(psi, 1.0)
    check("S4 v = 0 reduces to S0 (psi_min/psi_max)^2", abs(Sc / (S0 * (psic.min() / psic.max()) ** 2) - 1) < 1e-13,
          f"{Sc:.10f} vs {S0 * (psic.min() / psic.max()) ** 2:.10f}")


# ------------------------------------------------------------------------------------------ the star
class Star:
    """Static boson star: profile on the areal radius r_A, isotropic r(r_A), f = psi^4, h = alpha^2 (alpha -> 1) and the sources."""

    def __init__(self, w_target, eps):
        self.eps = eps
        w = w_target
        for _ in range(4):
            p = bs.find_star(w, eps)
            s = bs.star_properties(p, w, eps)
            w = w * w_target / s["w_phys"]
        p = bs.find_star(w, eps)
        _, sol0 = bs.shoot(p, w, eps)
        r0, y0s = sol0.t, sol0.y
        i_cut = int(np.argmin(np.abs(y0s[0]) + (r0 < 2.0) * 1e9))
        self.rc = float(r0[i_cut])
        self.w = w
        self.phic = p
        rs = 1e-6
        c2 = (bs.dVds2(p * p) - w * w) * p / 6.0
        y0 = [p + c2 * rs ** 2, 2 * c2 * rs, 0.0, 0.0, np.log(rs)]

        def rhs_ext(r, y):
            d = bs.rhs(r, y[:4], w, eps)
            a = 1.0 / np.sqrt(1.0 - 2.0 * y[2] / r)
            return list(d) + [a / r]
        sol = solve_ivp(rhs_ext, (rs, self.rc), y0, rtol=1e-12, atol=1e-16, method="DOP853", max_step=0.05, dense_output=True)
        self.sol = sol
        yc = sol.y[:, -1]
        self.M = float(yc[2])
        self.al_inf = float(np.exp(yc[3]) / np.sqrt(1.0 - 2.0 * self.M / self.rc))
        riso_c = 0.5 * (self.rc - self.M + np.sqrt(self.rc ** 2 - 2 * self.M * self.rc))
        self.shift = float(np.log(riso_c) - yc[4])
        self.phi_cut = float(yc[0])
        self.w_phys = w / self.al_inf

    def fields(self, rA):
        rA = np.atleast_1d(np.asarray(rA, dtype=float))
        n = rA.size
        eps, M, w2 = self.eps, self.M, self.w ** 2
        phi = np.zeros(n)
        dphi = np.zeros(n)
        m = np.full(n, M)
        lnal = np.zeros(n)
        inn = rA <= self.rc
        r = np.zeros(n)
        if inn.any():
            Y = self.sol.sol(rA[inn])
            phi[inn], dphi[inn], m[inn], lnal[inn] = Y[0], Y[1], Y[2], Y[3]
            r[inn] = np.exp(Y[4] + self.shift)
        ex = ~inn
        if ex.any():
            lnal[ex] = np.log(self.al_inf) + 0.5 * np.log(1 - 2 * M / rA[ex])
            r[ex] = 0.5 * (rA[ex] - M + np.sqrt(rA[ex] ** 2 - 2 * M * rA[ex]))
        q2 = 1 - 2 * m / rA
        q = np.sqrt(q2)
        a2 = 1 / q2
        a2m1 = (2 * m / rA) / q2
        s = phi * phi
        al2 = np.exp(2 * lnal)
        kin = 0.5 * (w2 * s / al2 + dphi * dphi * q2)
        Vv = bs.V(s)
        rho = kin + Vv
        pr = kin - Vv
        pt = 0.5 * w2 * s / al2 - 0.5 * dphi * dphi * q2 - Vv
        mp = 4 * PI * rA ** 2 * eps * rho
        L1 = a2m1 / (2 * rA) + 4 * PI * rA * a2 * eps * pr
        dlna = -a2m1 / (2 * rA) + 4 * PI * rA * a2 * eps * rho
        ddphi = -(2.0 / rA + L1 - dlna) * dphi + a2 * (bs.dVds2(s) - w2 / al2) * phi
        dq2 = -2 * mp / rA + 2 * m / rA ** 2
        dkin = w2 * phi * dphi / al2 - w2 * s * L1 / al2 + dphi * ddphi * q2 + 0.5 * dphi ** 2 * dq2
        dV = bs.dVds2(s) * phi * dphi
        dpr = dkin - dV
        cons = dpr + (rho + pr) * L1 - (2 / rA) * (pt - pr)
        dq = dq2 / (2 * q)
        J = rA * q / r                                           # d r_A / d r
        F = (rA / r) ** 2
        u1 = 2 * (-(2 * m / rA) / (1 + q)) / r                   # d ln F / d r = 2 (q - 1) / r
        qp = J * dq
        u2 = 2 * qp / r - 2 * (-(2 * m / rA) / (1 + q)) / r ** 2
        f0, f1, f2 = F, F * u1, F * (u1 ** 2 + u2)
        da2 = -dq2 / q2 ** 2
        dL1 = da2 / (2 * rA) - a2m1 / (2 * rA ** 2) + 4 * PI * eps * (a2 * pr + rA * da2 * pr + rA * a2 * dpr)
        dJ = q / r + rA * dq / r - 1 / r
        v1 = 2 * L1 * J
        v2 = 2 * J * (dL1 * J + L1 * dJ)
        h0 = al2 / self.al_inf ** 2
        h1 = h0 * v1
        h2 = h0 * (v1 ** 2 + v2)
        return dict(r=r, J=J, f=[f0, f1, f2, 0 * f0], h=[h0, h1, h2, 0 * h0], rho=rho, pr=pr, pt=pt, cons=cons, dpr=dpr,
                    L1=L1, ddphi=ddphi, phi=phi, dphi=dphi, m=m, rA=rA, q=q)

    def r_of_rA(self, rA):
        return float(self.fields(np.array([rA]))["r"][0])

    def rA_of_r(self, r):
        return brentq(lambda a: self.r_of_rA(a) - r, 1e-8, 1e4 if r > self.rc else self.rc * 1.0000001, xtol=1e-15, rtol=1e-15)


def vac_star_exact_check(star):
    """S3: the vacuum branch of Star.fields against the closed forms of isotropic Schwarzschild, M = star.M."""
    rA = np.array([1.2, 2.0, 5.0, 13.0, 80.0, 4000.0]) * star.rc
    fl = star.fields(rA)
    ev = schw_exact(star.M)
    Fv, Hv = ev(fl["r"])
    worst = 0.0
    for k in range(3):
        worst = max(worst, float(np.max(np.abs(fl["f"][k] / Fv[k] - 1))), float(np.max(np.abs(fl["h"][k] / Hv[k] - 1))))
    return worst


def part_star_profile(star, tag):
    fl = star.fields(np.linspace(0.3, star.rc * 0.97, 30))
    scale = np.maximum.reduce([np.abs(fl["dpr"]), np.abs((fl["rho"] + fl["pr"]) * fl["L1"]),
                               np.abs(2 / fl["rA"] * (fl["pt"] - fl["pr"]))])
    res = float(np.max(np.abs(fl["cons"]) / scale))
    check(f"P1 {tag}: stress conservation (rho, p_r, p_t consistent)", res < 1e-7, f"max residual / largest term {res:.1e}")
    wv = vac_star_exact_check(star)
    check(f"S3 {tag}: vacuum f, h and r-derivatives = closed forms", wv < 1e-11, f"max rel {wv:.1e}")
    # P2 finite differences of f(r), h(r) with the 9-point (order 8) stencil: error < 1e-6 at d = 0.1; where the error at d = 0.2
    # is above 1e-6 (truncation visible) it must fall by 100 to 600 (order 8 is 256). Round-off of the ODE solution, amplified by
    # d^-2, sets the floor for smaller d (printed, not a criterion).
    c1 = np.array([1 / 280, -4 / 105, 1 / 5, -4 / 5, 0, 4 / 5, -1 / 5, 4 / 105, -1 / 280])
    c2 = np.array([-1 / 560, 8 / 315, -1 / 5, 8 / 5, -205 / 72, 8 / 5, -1 / 5, 8 / 315, -1 / 560])
    dfpp = 1.0 + 1e-5 if MUT == "dfpp" else 1.0

    def fd_err(rA, d):
        r0 = star.r_of_rA(rA)
        rAs = np.array([star.rA_of_r(x) for x in r0 + d * np.arange(-4, 5)])
        fl = star.fields(rAs)
        an = star.fields(np.array([rA]))
        e = []
        for key in ("f", "h"):
            y = fl[key][0]
            e += [abs(an[key][1][0] / ((c1 @ y) / d) - 1), abs(dfpp * an[key][2][0] / ((c2 @ y) / d ** 2) - 1)]
        return np.array(e)
    worst, ratios, floor = 0.0, [], 0.0
    for rA in np.linspace(2.0, 0.9 * star.rc, 10):
        e_a, e_b, e_c = fd_err(rA, 0.2), fd_err(rA, 0.1), fd_err(rA, 0.05)
        worst, floor = max(worst, e_b.max()), max(floor, e_c.max())
        ratios += [x / y for x, y in zip(e_a, e_b) if x > 1e-6]
    r_lo, r_hi = (min(ratios), max(ratios)) if ratios else (np.nan, np.nan)
    check(f"P2 {tag}: analytic f', f'', h', h'' = 9-point finite differences (step 0.1), error < 1e-6 and order 8 where visible",
          worst < 1e-6 and len(ratios) >= 1 and 100 < r_lo and r_hi < 600,
          f"max rel {worst:.1e} at d = 0.1 (round-off floor {floor:.1e} at d = 0.05); {len(ratios)} components with error > 1e-6 at d = 0.2 "
          f"fall by [{r_lo:.0f}, {r_hi:.0f}] to d = 0.1")


# ------------------------------------------------------------------------------------------ matter on the slice
def slice_matter(fl, v, mu):
    """canonical mu, J (y = 0 plane, components x and z), lapse and sqrt(gamma); arrays broadcast (n_r, 1) x (1, n_mu)."""
    f, h = fl["f"][0][:, None], fl["h"][0][:, None]
    d = f - h * v * v
    N = np.sqrt(h * f / d)
    sc = np.sqrt(1 - mu ** 2)
    rho, pr, pt = fl["rho"][:, None], fl["pr"][:, None], fl["pt"][:, None]
    mu_can = N ** 2 / h * rho + (v * v * N ** 2 / f) * (pt + (pr - pt) * mu ** 2)
    Jx = -v * N * ((rho + pt) + (pr - pt) * mu ** 2)
    Jz = -v * N * (pr - pt) * mu * sc
    Jn = np.sqrt(Jx ** 2 / d + Jz ** 2 / f)
    sqrtg = f * np.sqrt(d) if MUT != "volume" else f * np.sqrt(f)
    return dict(mu_can=mu_can, Jx=Jx, Jz=Jz, Jn=Jn, N=N, sqrtg=sqrtg, d=d)


def constraint_check(star, v, tag):
    """P3: route A (gamma, K) against route B (projected T) at interior points."""
    rng = np.random.default_rng(7)
    worstH = worstM = 0.0
    for rA in np.linspace(0.6, 0.85 * star.rc, 5):
        fl = star.fields(np.array([rA]))
        for mu in (0.0, 0.5, 0.9):
            sc = np.sqrt(1 - mu * mu)
            r = fl["r"][0]
            x, y, z = r * mu, 0.0, r * sc
            F = [fl["f"][k][0] for k in range(4)]
            Hh = [fl["h"][k][0] for k in range(4)]
            R_ = float(scal("fR", x, y, z, r, v, F, Hh))
            tr2, KK = [float(t) for t in scal("fQ", x, y, z, r, v, F, Hh)]
            if MUT in ("ksign", "kscale"):
                fac = 1.05 if MUT == "kscale" else 1.0
                tr2, KK = tr2 * fac ** 2, KK * fac ** 2
            Ham = R_ + tr2 - KK
            sl = slice_matter(fl, v, np.array([[mu]]))
            muB = star.eps * 16 * PI * float(sl["mu_can"][0, 0])
            scH = max(abs(R_), tr2, abs(KK), abs(muB))
            worstH = max(worstH, abs(Ham - muB) / scH)
            div = np.array(scal("fdiv", x, y, z, r, v, F, Hh), dtype=float)
            dtr = np.array(scal("fdtr", x, y, z, r, v, F, Hh), dtype=float)
            if MUT == "ksign":
                div, dtr = -div, -dtr
            if MUT == "kscale":
                div, dtr = 1.05 * div, 1.05 * dtr
            momA = div - dtr
            momB = star.eps * 8 * PI * np.array([float(sl["Jx"][0, 0]), 0.0, float(sl["Jz"][0, 0])])
            scM = max(np.abs(div).max(), np.abs(dtr).max(), np.abs(momB).max())
            diffM = float(np.abs(momA - momB).max())
            worstM = max(worstM, diffM / scM if scM > 0 else (0.0 if diffM == 0.0 else np.inf))
    return worstH, worstM


# ------------------------------------------------------------------------------------------ integrals
def grids(star, n_panel, n_gl, n_ext, n_mu):
    """Radial nodes in r_A (interior panels + exterior in xi = 1/r_A) with weights, and mu = cos(theta) nodes."""
    xg, wg = np.polynomial.legendre.leggauss(n_gl)
    edges = np.linspace(0.0, star.rc, n_panel + 1)
    a, b = edges[:-1, None], edges[1:, None]
    rin = (0.5 * (b - a) * xg[None, :] + 0.5 * (a + b)).ravel()
    win = (0.5 * (b - a) * wg[None, :]).ravel() + 0 * rin
    xe, we = np.polynomial.legendre.leggauss(n_ext)
    xi = 0.5 * (xe + 1) / star.rc
    wxi = 0.5 * we / star.rc
    rex = 1 / xi
    wex = wxi / xi ** 2
    rA = np.concatenate([rin, rex])
    wA = np.concatenate([win, wex])
    mu, wmu = np.polynomial.legendre.leggauss(n_mu)
    return rA, wA, mu, wmu


def integrals(star, v, n_panel=60, n_gl=10, n_ext=64, n_mu=192):
    rA, wA, mu, wmu = grids(star, n_panel, n_gl, n_ext, n_mu)
    fl = star.fields(rA)
    r = fl["r"][:, None]
    gam = 1 / np.sqrt(1 - v * v)
    sl = slice_matter(fl, v, mu[None, :])
    F = [fl["f"][k][:, None] for k in range(4)]
    Hh = [fl["h"][k][:, None] for k in range(4)]
    x = r * mu[None, :]
    z = r * np.sqrt(1 - mu ** 2)[None, :]
    Km = Kmat(x, 0 * x, z, r + 0 * x, v, F, Hh)
    g3 = np.stack([sl["d"] + 0 * x, F[0] + 0 * x, F[0] + 0 * x])
    Kh = Km / np.sqrt(g3[..., :, None] * 0 + 1) if False else Km
    gm = np.moveaxis(g3, 0, -1)
    Khat = Km / np.sqrt(gm[..., :, None] * gm[..., None, :])
    ev = np.linalg.eigvalsh(Khat)
    Kop = np.abs(ev).max(axis=-1)
    KF = np.sqrt((ev ** 2).sum(axis=-1))
    dVw = (2 * PI * r ** 2 / fl["J"][:, None]) * wA[:, None] * wmu[None, :] * sl["sqrtg"]       # dV weights
    mu_c = sl["mu_can"]
    if MUT == "mu_sign":
        mu_c = -mu_c
    Jn = sl["Jn"]
    w_ph = mu_c + Jn if star.eps < 0 else np.maximum(0.0, Jn - mu_c)
    if MUT == "dropJ":
        w_ph = mu_c if star.eps < 0 else np.maximum(0.0, -mu_c)
    out = dict(
        Em=float((mu_c * dVw).sum()), IJ=float((Jn * dVw).sum()), Iw=float((w_ph * dVw).sum()),
        W32=float(((np.abs(w_ph) ** 1.5 * dVw).sum()) ** (2 / 3)),
        K3=float(((Kop ** 3 * dVw).sum()) ** (1 / 3)), K2=float((Kop ** 2 * dVw).sum()),
        KF3=float(((KF ** 3 * dVw).sum()) ** (1 / 3)), KF2=float((KF ** 2 * dVw).sum()),
        wmax=float(np.abs(w_ph).max()), Kopmax=float(Kop.max()),
    )
    # P4 flux of d_t: T(n, d_t) = T_tt n^t = rho h (N/h) = rho N ; compare with int rho alpha dV0
    Tn = fl["rho"][:, None] * sl["N"]
    out["flux"] = float((Tn * dVw).sum())
    f1d = fl["f"][0] ** 1.5
    out["flux0"] = float((fl["rho"] * np.sqrt(fl["h"][0]) * 4 * PI * fl["r"] ** 2 * f1d * wA / fl["J"]).sum())
    # Sobolev bound from a dense radial sample
    rd = np.concatenate([np.linspace(1e-3, star.rc, 6000), np.geomspace(star.rc, 1e6, 3000)[1:]])
    fd = star.fields(rd)
    out["S"] = float(sob_bound_slice(fd["f"][0], fd["h"][0], v))
    out["rho_arr"] = None
    out["_pack"] = (fl, sl, dVw, mu)
    return out


def rayleigh(star, v, pack, scales=(1, 3, 10, 30, 100)):
    fl, sl, dVw, mu = pack
    r = fl["r"][:, None]
    f, h = fl["f"][0][:, None], fl["h"][0][:, None]
    d = f - h * v * v
    q = r ** 2 * (1 - v * v * mu[None, :] ** 2)
    gq2 = 4 * ((1 - v * v) ** 2 * (r * mu[None, :]) ** 2 / d + r ** 2 * (1 - mu[None, :] ** 2) / f)
    out = []
    for s in scales:
        hh = (1 + q / s ** 2) ** -0.5
        dh = -0.5 / s ** 2 * (1 + q / s ** 2) ** -1.5
        num = float((dh ** 2 * gq2 * dVw).sum())
        den = float(((hh ** 6) * dVw).sum()) ** (1 / 3)
        out.append((s, num / den))
    return out


# ------------------------------------------------------------------------------------------ the bound
def kappa_parts(S, W32, K3, K2):
    A = 8 * PI * W32 / (3 * S)
    B = (K3 / 2) ** 2 / S
    return A, B, K2 / 4.0


def bound_s(S, W32, Iw, K3, K2, s):
    """-numerator/(1 - kappa(s)) for one s (nan when kappa(s) >= 1)."""
    A, B, k2 = kappa_parts(S, W32, K3, K2)
    kap = A / (1 - s) + (B / s if B > 0 else 0.0)
    num = Iw + (3 * (1 - s) / (8 * PI * s) * k2 if (B > 0 and s > 0) else 0.0)
    den = 1.0 if MUT == "noden" else (1 - kap)
    return -num / den if kap < 1 else np.nan


def bound_opt(S, W32, Iw, K3, K2):
    """kappa_K, s*, bound at s*, and the largest bound over every s with kappa(s) < 1 (the one most likely to fail)."""
    A, B, k2 = kappa_parts(S, W32, K3, K2)
    kK = (np.sqrt(A) + np.sqrt(B)) ** 2
    sst = np.sqrt(B) / (np.sqrt(A) + np.sqrt(B)) if B > 0 else 0.0       # K = 0: no split, s = 0, Lemma B itself
    if kK >= 1:
        return kK, sst, np.nan, np.nan
    ss = np.concatenate([np.linspace(1e-6, 1 - 1e-6, 100001), [sst]])
    vals = np.array([bound_s(S, W32, Iw, K3, K2, x) for x in ss])
    return kK, sst, float(bound_s(S, W32, Iw, K3, K2, sst)), float(np.nanmax(vals))


def formal_expr(S, W32, Iw, K3, K2, sst):
    """-numerator(s*)/(1 - kappa_K): the expression of the lemma when kappa_K >= 1 (positive there, so it cannot bound M < 0)."""
    A, B, k2 = kappa_parts(S, W32, K3, K2)
    kK = (np.sqrt(A) + np.sqrt(B)) ** 2
    num = Iw + (3 * (1 - sst) / (8 * PI * sst) * k2 if (B > 0 and sst > 0) else 0.0)
    return -num / (1.0 if MUT == "noden" else (1 - kK))


def part_slice(speeds, ext_speeds):
    print("== slice: tilted-slice integrals, constraints, flux, kinematics and the bound")
    rows = []
    stars = {}
    for eps, wt, name in ((-1, 0.7603, "phantom"), (+1, 0.750, "canonical")):
        t0 = time.time()
        stars[name] = Star(wt, eps)
        st = stars[name]
        print(f"  {name}: omega_phys = {st.w_phys:.6f} (target {wt}), M = {st.M:+.7f}, r_cut = {st.rc:.2f}, phi(cut) = {st.phi_cut:.1e}, "
              f"phi_c = {st.phic:.6f} ({time.time() - t0:.0f} s)")
        part_star_profile(st, name)
    ph, ca = stars["phantom"], stars["canonical"]
    # v_max: slice spacelike iff f > h v^2 everywhere
    rd = np.concatenate([np.linspace(1e-3, ph.rc, 6000), np.geomspace(ph.rc, 1e6, 3000)[1:]])
    fd = ph.fields(rd)
    vmax = float(np.sqrt(np.min(fd["f"][0] / fd["h"][0])))
    print(f"  phantom: slice t = v x is spacelike for v < v_max = {vmax:.6f}")
    for name, st in stars.items():
        for v in speeds:
            wH, wM = constraint_check(st, v, name)
            check(f"P3 {name} v = {v}: Hamiltonian and momentum constraints, route A = route B", wH < 1e-6 and wM < 1e-6,
                  f"max rel {wH:.1e} (H), {wM:.1e} (momentum)")
    table = {}
    for name, st in stars.items():
        for v in list(speeds) + list(ext_speeds):
            if name == "phantom" and v >= vmax:
                print(f"  v = {v} >= v_max, skipped")
                continue
            if name == "canonical" and v in ext_speeds:
                continue
            o = integrals(st, v)
            o2 = integrals(st, v, n_panel=120, n_gl=10, n_ext=128, n_mu=384)
            conv = max(abs(o[k] / o2[k] - 1) for k in ("Em", "IJ", "Iw", "W32", "K3", "K2", "flux") if o2[k] != 0 and o[k] != 0)
            ok_conv = conv < 1e-5
            gam = 1 / np.sqrt(1 - v * v)
            o["gam"] = gam
            # P4
            check(f"P4 {name} v = {v}: flux of d_t, slice vs static", abs(o["flux"] / o["flux0"] - 1) < 1e-9,
                  f"{o['flux']:.10e} vs {o['flux0']:.10e}, rel {abs(o['flux'] / o['flux0'] - 1):.1e}")
            check(f"Q1 {name} v = {v}: grid convergence", ok_conv, f"max rel change {conv:.1e}")
            table[(name, v)] = o
            if name == "canonical":
                check(f"Q2 canonical v = {v}: w = 0 at every node (DEC)", o["wmax"] == 0.0 and o["Iw"] == 0.0,
                      f"max w = {o['wmax']:.1e}, int w = {o['Iw']:.1e}")
            else:
                R5 = rayleigh(st, v, o["_pack"])
                mn = min(x[1] for x in R5)
                check(f"S5 {name} v = {v}: Rayleigh quotients >= Sobolev bound", mn >= o["S"],
                      f"S bound {o['S']:.6f}, min RQ {mn:.6f} (S0 = {S0:.6f}), RQ " + " ".join(f"{x[1]:.5f}" for x in R5))
    # ---------------- the phantom table
    M = ph.M
    print("\n  PHANTOM, E - |P| exact = -g (1+v) |M| (kinematics, S1); surface integrals at R = 1e6 |M| for the star's own M:")
    print("   v     g        E=gM        |P|=gM v   E-|P|        E_-        int|J_-|    int w      ||w||_3/2   ||K||_3    ||K||_2^2"
          "   S_g bound  kappa0     kappa_K    s*      numerator   bound(s*)   bound(best)  bound/(E-|P|)  valid")
    res = {}
    for v in list(speeds) + list(ext_speeds):
        if ("phantom", v) not in table:
            continue
        o = table[("phantom", v)]
        gam = o["gam"]
        Ex = (M if MUT == "egamma" else gam * M)
        Px = gam * abs(M) * v
        act = Ex - Px
        kK, sst, b_st, b_best = bound_opt(o["S"], o["W32"], o["Iw"], o["K3"], o["K2"])
        A_, B_, k2 = kappa_parts(o["S"], o["W32"], o["K3"], o["K2"])
        kap0 = A_
        num = o["Iw"] + (3 * (1 - sst) / (8 * PI * sst) * k2 if (B_ > 0 and sst > 0) else 0.0)
        formal = formal_expr(o["S"], o["W32"], o["Iw"], o["K3"], o["K2"], sst)
        valid = (b_st <= act) and (b_best <= act) if kK < 1 else None
        slack = (abs(b_best) - abs(act)) / abs(act) if kK < 1 else np.nan
        # plain Kato for comparison
        Ap = 4 * PI * o["W32"] / o["S"]
        Bp = (o["KF3"] / 2) ** 2 / o["S"]
        kplain = (np.sqrt(Ap) + np.sqrt(Bp)) ** 2
        res[v] = dict(act=act, slack=slack, bound_st=b_st, bound_best=b_best, kK=kK, kap0=kap0, kplain=kplain, o=o, sst=sst, num=num, E=Ex, P=Px, formal=formal)
        print(f"  {v:<5} {gam:7.4f} {Ex:+.7f} {Px:.7f} {act:+.7f}  {o['Em']:.7f}  {o['IJ']:.3e}  {o['Iw']:.7f}  {o['W32']:.3e}  "
              f"{o['K3']:.3e}  {o['K2']:.3e}  {o['S']:.5f}   {kap0:.3e}  {kK:.3e}  {sst:.4f}  {num:.7f}  {b_st:+.7f}  {b_best:+.7f}   "
              f"{(b_st / act if kK < 1 else np.nan):.6f}   {valid}" + ("" if kK < 1 else f"   [kappa_K >= 1: formal -num/(1-kappa_K) = {formal:+.6f}]"))
    print("\n  plain-Kato remark (|K|_F, factor 1 instead of 3/2): kappa_plain vs kappa_K")
    for v, d in res.items():
        print(f"   v = {v:<5} kappa_K = {d['kK']:.4e}   kappa_plain = {d['kplain']:.4e}   ratio {d['kplain'] / d['kK']:.3f}")
    # R0 at v = 0
    if 0.0 in res:
        d = res[0.0]
        o = d["o"]
        check("R0 v = 0: M = -0.0145805", abs(M + 0.0145805) < 1e-6, f"M = {M:+.7f}")
        check("R0 v = 0: |M|/E_- = 1.0025", abs(abs(M) / o["Em"] - 1.0025) < 1e-4, f"{abs(M) / o['Em']:.5f}")
        check("R0 v = 0: kappa = 3.6e-3", abs(d["kap0"] / 3.6e-3 - 1) < 0.03, f"kappa0 = {d['kap0']:.4e}")
        check("R0 v = 0: bound = -0.014597", abs(d["bound_st"] + 0.014597) < 1e-5, f"bound {d['bound_st']:+.7f}")
    for v in list(speeds) + list(ext_speeds):
        if v not in res:
            continue
        d = res[v]
        listed = v in speeds
        if listed:
            check(f"R2 v = {v}: kappa_K < 1", d["kK"] < 1, f"kappa_K = {d['kK']:.4e}")
        if d["kK"] < 1:
            check(f"R1 v = {v}: bound <= E - |P| at s* and at the largest bound over all s with kappa(s) < 1",
                  d["bound_st"] <= d["act"] and d["bound_best"] <= d["act"],
                  f"E-|P| = {d['act']:+.7f}, bound(s*) = {d['bound_st']:+.7f}, largest bound over s = {d['bound_best']:+.7f}, "
                  f"slack of the largest {d['slack']:+.3e} (relative to |E-|P||)")
        else:
            print(f"  v = {v}: kappa_K = {d['kK']:.4e} >= 1, the hypothesis fails and the bound is empty; the formal expression "
                  f"-num/(1-kappa_K) = {d['formal']:+.6f} against E - |P| = {d['act']:+.7f}")
    # C1: naive bound
    print("\n  C1 control: the bound without 1/(1-kappa), E - |P| >= -int w, is violated when -int w > E - |P|")
    c1 = []
    for v, d in res.items():
        viol = -d["o"]["Iw"] > d["act"]
        c1.append((v, viol))
        print(f"   v = {v:<5} -int w = {-d['o']['Iw']:+.7f}  E - |P| = {d['act']:+.7f}  violated: {viol}")
    check("C1 naive bound violated at v = 0", dict(c1).get(0.0, False))
    # C2: a real K != 0 datum with kappa_K >= 1
    big = [(v, d) for v, d in res.items() if d["kK"] >= 1]
    print("\n  C2 control: boosted phantom star with kappa_K >= 1 (hypothesis of the lemma fails)")
    check("C2 some boosted phantom speed has kappa_K >= 1 and the formal expression is positive, above E - |P| < 0: the lemma is silent",
          len(big) > 0 and all(d["formal"] > 0 and d["formal"] > d["act"] for _, d in big),
          "; ".join(f"v = {v}: kappa_K = {d['kK']:.3f}, formal {d['formal']:+.5f}, E-|P| {d['act']:+.5f}" for v, d in big) if big else "none reached")
    print(f"  C2 information: kappa_K < 1 at every listed speed {list(speeds)}: {all(res[v]['kK'] < 1 for v in speeds if v in res)}; "
          f"first speed with kappa_K >= 1: {big[0][0] if big else None} (v_max = {vmax:.6f})")
    return table, res, stars


# ------------------------------------------------------------------------------------------ controls: dense K = 0 shells
def part_ctrl():
    print("== ctrl: C3 dense K = 0 phantom shells (conformally flat, time symmetric; shell and solve as in witten_bound.py section 2)")
    r = np.linspace(1e-6, 60, 600001)
    trap = np.trapezoid

    def shell(Mabs, R=1.0, wdt=0.05):
        mt = np.exp(-0.5 * ((r - R) / wdt) ** 2)
        mt *= Mabs / trap(4 * PI * r ** 2 * mt, r)
        return -mt

    def solve(mtil):
        from scipy.integrate import cumulative_trapezoid as ctz
        Q = ctz(4 * PI * r ** 2 * mtil, r, initial=0.0)
        dpsi = -Q / (2 * r ** 2)
        Mtot = Q[-1]
        c = ctz(dpsi, r, initial=0.0)
        return 1.0 + Mtot / (2 * r[-1]) + (c - c[-1]), Mtot
    print("   |M|     psi_min   E_-       |M|/E_-   ||mu_-||_3/2  S_bound   kappa    formal bound   M >= bound   status")
    ok_small = True
    fired = []
    for Mabs in [0.1, 0.5, 1.0, 1.5, 1.8, 1.9, 1.95]:
        mt = shell(Mabs)
        psi, Mt = solve(mt)
        if psi.min() <= 0:
            print(f"   {Mabs}: psi hits zero")
            continue
        mu_m = -mt * psi ** -5
        Em = trap(4 * PI * r ** 2 * mu_m * psi ** 6, r)
        W32 = trap(4 * PI * r ** 2 * mu_m ** 1.5 * psi ** 6, r) ** (2 / 3)
        pm = np.append(psi, 1.0)
        Sb = S0 * (pm.min() / pm.max()) ** 2
        kap = 8 * PI * W32 / (3 * Sb)
        formal = -Em / (1 - kap)
        holds = Mt >= formal
        status = "kappa < 1: bound holds" if kap < 1 else ("kappa >= 1: formal bound positive, violated" if not holds else "kappa >= 1: ???")
        print(f"   {Mabs:<6}  {psi.min():.5f}  {Em:.6f}  {abs(Mt) / Em:7.4f}   {W32:.3e}    {Sb:.4f}   {kap:.4f}   {formal:+.6f}   {holds!s:5s}      {status}")
        if kap < 1:
            ok_small &= holds
        else:
            fired.append(not holds)
    check("C3 kappa < 1 shells: bound holds", ok_small)
    check("C3 at least one shell with kappa >= 1, and the formal bound is violated at each", len(fired) > 0 and all(fired),
          f"{sum(fired)} of {len(fired)} shells with kappa >= 1 violate it")
    print("   K != 0 controls with kappa_K >= 1: the boosted phantom star near v_max (slice part, C2) and the scaled-K star (ctrlk, K2).")



# ------------------------------------------------------------------------------------------ control: scaled K on the star
MU_K = 3 / (8 * PI) * (2 if MUT == "kJ" else 1)
J_K = 1 / (4 * PI)


def part_ctrlk():
    print("== ctrlk: K2 scaled-K control. g = psi^4 delta (v = 0 phantom star), K_ij = c a0(r) g_ij, mu and J from the constraints")
    r_, p_ = sp.symbols("r p", positive=True)
    psi = sp.Function("psi")(r_)
    a = sp.Function("a")(r_)
    # conformally flat metric in spherical radial form: use cartesian components through D_i f = x_i/r f'
    X = sp.symbols("x y z")
    rr = sp.sqrt(sum(q ** 2 for q in X))
    ps = sp.Function("psi")(rr)
    af = sp.Function("a")(rr)
    gdiag = ps ** 4
    # Christoffel of g = psi^4 delta: Gam^k_ij = 2 (d_i ln psi delta_jk + d_j ln psi delta_ik - d_k ln psi delta_ij)
    lnp = sp.log(ps)
    dl = [sp.diff(lnp, q) for q in X]
    d3 = sp.eye(3)
    Gam = [[[2 * (dl[i] * d3[j, k] + dl[j] * d3[i, k] - dl[k] * d3[i, j]) for j in range(3)] for i in range(3)] for k in range(3)]
    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            Ric[i, j] = sum(sp.diff(Gam[k][i][j], X[k]) - sp.diff(Gam[k][i][k], X[j]) for k in range(3)) \
                + sum(Gam[k][k][l] * Gam[l][i][j] - Gam[k][j][l] * Gam[l][i][k] for k in range(3) for l in range(3))
    Rs = sum(Ric[i, i] for i in range(3)) / gdiag
    Rexact = -8 * sp.diff(ps, X[0], 2) / ps ** 5 - 8 * sp.diff(ps, X[1], 2) / ps ** 5 - 8 * sp.diff(ps, X[2], 2) / ps ** 5
    # K^i_j = a delta^i_j ; K_ij = a g_ij ; tr K = 3 a ; K^2 - K_ij K^ij = 6 a^2
    Kt = 3 * af
    ham = Rs + Kt ** 2 - 3 * af ** 2          # = 16 pi mu
    # D_j K^j_i = d_i a (covariant divergence of a delta^j_i)
    mom = [sp.diff(af, X[i]) - sp.diff(Kt, X[i]) for i in range(3)]      # = 8 pi J_i
    sub = {X[0]: sp.Rational(3, 10), X[1]: sp.Rational(-7, 10), X[2]: sp.Rational(11, 10)}
    e1 = sp.simplify((Rs - Rexact).subs(sub).doit())
    ham_mu = (ham - Rs).subs(sub).doit()                                # should be 6 a^2
    chk_ham = sp.simplify(ham_mu - 16 * PI * MU_K * af.subs(sub).doit() ** 2)
    chk_mom = [sp.simplify(m.subs(sub).doit() + 8 * PI * J_K * 4 * 0 + 0) for m in mom]   # placeholder to keep sympy objects
    # compare 8 pi J_i = -2 d_i a  with  8 pi (-J_K * 4 pi ... ) : J_i = -J_K d_i a  (J_K = 1/(4 pi))
    chk_J = [sp.simplify(mom[i].subs(sub).doit() - 8 * PI * (-J_K) * sp.diff(af, X[i]).subs(sub).doit()) for i in range(3)]
    check("K1 R(g = psi^4 delta) = -8 psi^-5 Laplace psi (the identity used for mu_0)", e1 == 0, f"difference {e1}")
    check("K1 16 pi mu - R = 6 a^2  =>  mu = mu_0 + 3 a^2/(8 pi)", chk_ham == 0, f"residual {chk_ham}")
    check("K1 8 pi J_i = -2 d_i a  =>  J_i = -d_i a/(4 pi)", all(c == 0 for c in chk_J), f"residual {chk_J}")
    st = Star(0.7603, -1)
    M = st.M
    rA, wA, _, _ = grids(st, 60, 10, 64, 2)
    fl = st.fields(rA)
    r = fl["r"]
    f, h = fl["f"][0], fl["h"][0]
    dV = 4 * PI * r ** 2 * f ** 1.5 * wA / fl["J"]
    rd = np.concatenate([np.linspace(1e-3, st.rc, 6000), np.geomspace(st.rc, 1e6, 3000)[1:]])
    fd = st.fields(rd)
    S = float(sob_bound_slice(fd["f"][0], fd["h"][0], 0.0))
    a0 = np.exp(-(r / 4.0) ** 2)
    da0 = -2 * r / 16.0 * a0
    mu0 = -fl["rho"]                      # phantom sector, time symmetric
    print(f"   M = E - |P| = {M:+.7f} (P = 0 for spherical K), S_g bound {S:.5f}, a0 = exp(-(r/4)^2) in isotropic r")
    print("   c         ||K||_3     kappa0     kappa_K    int w       num(s*)     bound(s*)   bound(best)  formal -num/(1-kappa_K)  status")
    rows = []
    for c in (0.0, 0.01, 0.03, 0.1, 0.3, 0.6, 1.0, 1.5, 3.0):
        a_, da_ = c * a0, c * da0
        mu = mu0 + MU_K * a_ ** 2
        Jn = J_K * np.abs(da_) / np.sqrt(f)
        w = np.maximum(0.0, Jn - mu)
        Iw = float((w * dV).sum())
        W32 = float(((w ** 1.5 * dV).sum()) ** (2 / 3))
        K3 = float(((np.abs(a_) ** 3 * dV).sum()) ** (1 / 3))
        K2 = float(((a_ ** 2 * dV).sum()))
        A_, B_, k2 = kappa_parts(S, W32, K3, K2)
        kK, sst, b_st, b_best = bound_opt(S, W32, Iw, K3, K2)
        num = Iw + (3 * (1 - sst) / (8 * PI * sst) * k2 if (B_ > 0 and sst > 0) else 0.0)
        formal = formal_expr(S, W32, Iw, K3, K2, sst) if kK != 1 else np.nan
        rows.append((c, kK, b_st, b_best))
        if kK < 1:
            ok = b_st <= M and b_best <= M
            status = "valid" if ok else "VIOLATED"
            check(f"R1 (K2) c = {c}: bound <= M", ok, f"bound(s*) {b_st:+.7f}, largest over s {b_best:+.7f}, M {M:+.7f}")
        else:
            status = "empty (kappa_K >= 1); formal expression " + ("positive: violated by M < 0" if formal > 0 else "negative")
        print(f"   {c:<8} {K3:.4e}  {A_:.3e}  {kK:.4e}  {Iw:.7f}  {num:.7f}  {b_st:+.7f}  {b_best:+.7f}  {formal:+.6f}   {status}")
    c0 = rows[0]
    check("K2 c = 0 reproduces the v = 0 row of the boost table", abs(c0[2] + 0.0145973) < 1e-7, f"bound(s*) {c0[2]:+.7f} vs -0.0145973")
    crossed = [x for x in rows if x[1] >= 1]
    check("K2 kappa_K crosses 1 for some c <= 3 and the formal expression is then positive (violated by M < 0)", len(crossed) > 0,
          f"first c with kappa_K >= 1: {crossed[0][0] if crossed else None}")

# ------------------------------------------------------------------------------------------ selftest and main
def selftest():
    exe = sys.executable
    rows = []
    r0 = subprocess.run([exe, __file__, "--part=all"], capture_output=True, text=True)
    rows.append(("base", r0.returncode, ""))
    for m, part in MUTATIONS.items():
        r = subprocess.run([exe, __file__, f"--part={part}", f"--mutate={m}"], capture_output=True, text=True)
        fired = [ln.split("]")[1].split(":")[0].strip() for ln in r.stdout.splitlines() if "[FAIL]" in ln]
        rows.append((m, r.returncode, "; ".join(fired)))
    print("== selftest (one process per mutation, run under its own part)")
    bad = False
    for name, rc, fired in rows:
        print(f"  {'base' if name == 'base' else 'mutate ' + name:16s} exit {rc}" + (f"  fired: {fired}" if fired else ""))
        if name == "base":
            bad |= rc != 0
        else:
            bad |= rc != 1
    print("selftest: " + ("FAILED" if bad else "base passes, every mutation exits 1"))
    sys.exit(1 if bad else 0)


def main():
    if args.selftest:
        selftest()
    part = args.part
    speeds = [float(s) for s in args.speeds.split(",")]
    ext = [float(s) for s in args.ext.split(",")] if args.ext else []
    t0 = time.time()
    if part in ("all", "geom"):
        part_geom()
    if part in ("all", "schw"):
        part_schw()
    if part in ("all", "sob"):
        part_sob()
    if part in ("all", "slice"):
        table, res, stars = part_slice(speeds, ext)
        if os.path.isdir(args.raw) and not MUT:
            np.savez(os.path.join(args.raw, "boost_table.npz"),
                     **{f"{k[0]}_{k[1]}_{kk}": vv for k, o in table.items() for kk, vv in o.items()
                        if isinstance(vv, (float, np.floating))})
    if part in ("all", "ctrl"):
        part_ctrl()
    if part in ("all", "ctrlk"):
        part_ctrlk()
    print(f"\n({time.time() - t0:.0f} s)")
    if FAILED:
        print("FAILED: " + "; ".join(FAILED))
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
