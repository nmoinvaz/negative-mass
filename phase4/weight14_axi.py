#!/usr/bin/env python3
"""Issue #14: axisymmetric (Brill-type) time-symmetric data, conformal weight bound (criteria: phase4/weight14.md section 6).

    python phase4/weight14_axi.py --part=d1|mms|pt|control|real|all [--mutate=NAME] [--cache=DIR] [--selftest]

Data g = psi^4 ghat, ghat = e^{2q}(drho^2 + dz^2) + rho^2 dphi^2, q = lam (rho/s)^2 exp(-r^2/s^2), mu_tilde = mu psi^5 given.
    P f = Lap f + U f,  U = (1/4) Lap2 q;   P psi = -2 pi e^{2q} mu_tilde;  P w = 0;  u = w / psi;   M = 2 a_psi = int mu u dV_g + 2 a_w.
Solver: Galerkin, clamped B-splines (degree 5) in r times even Legendre modes l <= LMAX in x = cos(theta), exterior Robin f_l' = -(l+1) f_l / R.
Bilinear form (common factor 2 pi dropped):  B(g, f) = sum_l c_l [ int (r^2 g_l' f_l' + l(l+1) g_l f_l) dr + (l+1) R g_l(R) f_l(R) ]
                                              - int int U g f r^2 dr dx,   c_l = 2/(2l+1);   P f = S  <=>  B(g, f) = -int int g S r^2 dr dx.
Mutations (each must make the run exit 1): nocouple robin legendre ucoef green u4 flux.   Exit 1 if any check fails.
"""
import argparse
import os
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.interpolate import BSpline, CubicSpline
from scipy.optimize import brentq
from scipy.special import eval_legendre

MUTATIONS = ["nocouple", "robin", "legendre", "ucoef", "green", "u4", "flux"]
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
ap.add_argument("--cache", default="")
args = ap.parse_args()
MUT = args.mutate
FAILS = []
S0 = 3 * (np.pi / 2) ** (4 / 3)
DEG = 5
NQ = 12
NX = 48
LMAX = 20


def check(name, ok, detail=""):
    print(f"    {'ok  ' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAILS.append(name)


# ------------------------------------------------------------------------------------------------ profile
def q1(rho, z, s):
    return (rho / s) ** 2 * np.exp(-(rho**2 + z**2) / s**2)


def lap2_q1(rho, z, s):
    """q_rho_rho + q_zz of q1 = (rho/s)^2 exp(-(rho^2+z^2)/s^2), derived by hand and compared with finite differences in D1."""
    e = np.exp(-(rho**2 + z**2) / s**2)
    a = rho**2 / s**2
    # q_rho_rho = e (2/s^2 - 10 rho^2/s^4 + 4 rho^4/s^6) ; q_zz = (rho^2/s^2) e (4 z^2/s^4 - 2/s^2)
    return e * (2 / s**2 - 10 * rho**2 / s**4 + 4 * rho**4 / s**6) + a * e * (4 * z**2 / s**4 - 2 / s**2)


UCOEF = 0.5 if MUT == "ucoef" else 0.25


def U1(rho, z, s):
    return UCOEF * lap2_q1(rho, z, s)


# ------------------------------------------------------------------------------------------------ Galerkin solver
def make_knots(R, hfun):
    r, br = 0.0, [0.0]
    while r < R:
        r = min(r + hfun(r), R)
        br.append(r)
    if br[-1] - br[-2] < 0.3 * hfun(br[-2]):
        br.pop(-2)
    return np.array(br)


class Axi:
    def __init__(self, breaks, lmax=LMAX, nq=NQ, nx=NX, extra_breaks=()):
        self.R = float(breaks[-1])
        br = np.unique(np.concatenate([breaks, np.asarray(extra_breaks, float)]))
        self.br = br
        k = DEG
        self.t = np.concatenate([[br[0]] * k, br, [br[-1]] * k])
        self.N = len(self.t) - k - 1
        self.ls = list(range(0, lmax + 1, 2))
        self.nl = len(self.ls)
        gr, gw = leggauss(nq)
        a, b = br[:-1], br[1:]
        self.rq = (0.5 * (b - a)[:, None] * gr[None, :] + 0.5 * (a + b)[:, None]).ravel()
        self.wq = (0.5 * (b - a)[:, None] * gw[None, :]).ravel()
        self.x, self.wx = leggauss(nx)
        self.P = np.array([eval_legendre(l, self.x) for l in self.ls])        # (nl, nx)
        spl_ = BSpline(self.t, np.eye(self.N), k)
        self.Bq = sp.csr_matrix(spl_(self.rq))
        self.dBq = sp.csr_matrix(spl_.derivative()(self.rq))
        self.BR = spl_(np.array([self.R]))[0]
        self.rho = self.rq[:, None] * np.sqrt(1 - self.x[None, :] ** 2)
        self.z = self.rq[:, None] * self.x[None, :]

    # ---- operator
    def assemble(self, Uvals, with_mass=False):
        """Uvals (nq_total, nx): U on the quadrature grid. Returns K (and mass matrix N)."""
        N, nl = self.N, self.nl
        w2 = self.wq * self.rq**2
        Bq, dBq = self.Bq, self.dBq
        stiff = (dBq.T @ sp.diags(w2) @ dBq)
        ang = (Bq.T @ sp.diags(self.wq) @ Bq)
        mass = (Bq.T @ sp.diags(w2) @ Bq)
        bR = sp.csr_matrix(np.outer(self.BR, self.BR))
        blocks = [[None] * nl for _ in range(nl)]
        for i, l in enumerate(self.ls):
            cl = 1.0 if MUT == "legendre" else 2.0 / (2 * l + 1)
            rob = (l if MUT == "robin" else l + 1) * self.R
            blocks[i][i] = cl * (stiff + l * (l + 1) * ang + rob * bR)
        for i in range(nl):
            for j in range(i, nl):
                if MUT == "nocouple" and i != j:
                    continue
                Ull = (Uvals * (self.wx[None, :] * self.P[i][None, :] * self.P[j][None, :])).sum(axis=1)
                Kuu = Bq.T @ sp.diags(w2 * Ull) @ Bq
                blocks[i][j] = Kuu * -1.0 if blocks[i][j] is None else blocks[i][j] - Kuu
                if i != j:
                    blocks[j][i] = -Kuu
        K = sp.bmat(blocks, format="csc")
        if not with_mass:
            return K
        Mb = sp.block_diag([(2.0 / (2 * l + 1)) * mass for l in self.ls], format="csc")
        return K, Mb

    def rhs(self, Svals):
        """Right-hand side of B(g, f) = +int int g S' r^2 dr dx for S' given on the grid (so pass S' = -S for P f = S)."""
        w2 = self.wq * self.rq**2
        out = []
        for i in range(self.nl):
            proj = (Svals * (self.wx[None, :] * self.P[i][None, :])).sum(axis=1)
            out.append(self.Bq.T @ (w2 * proj))
        return np.concatenate(out)

    def modes(self, c):
        return c.reshape(self.nl, self.N)

    def field_q(self, c):
        """f(r_q, x_m) on the quadrature grid from coefficients c."""
        m = self.modes(c)
        fl = np.array([self.Bq @ m[i] for i in range(self.nl)])     # (nl, nq_total)
        return np.einsum("lq,lx->qx", fl, self.P)

    def mode_funcs(self, c):
        m = self.modes(c)
        return [BSpline(self.t, m[i], DEG) for i in range(self.nl)]

    def eval_at(self, c, r, x):
        """f at arbitrary points (r, x arrays of equal shape)."""
        out = np.zeros_like(r, dtype=float)
        for fl, l in zip(self.mode_funcs(c), self.ls):
            out = out + fl(r) * eval_legendre(l, x)
        return out

    def monopole(self, c):
        """a_f = R f_0(R)."""
        return self.R * float(self.modes(c)[0] @ self.BR)

    def integ(self, F):
        """int F d^3x = 2 pi int int F r^2 dr dx on the quadrature grid."""
        return 2 * np.pi * float(np.einsum("qx,q,x->", F, self.wq * self.rq**2, self.wx))


def solve_pair(ax, lam, s, mt_fun, kind="both"):
    """psi = 1 + p and w = 1 + v for q = lam q1, mu_tilde = mt_fun(r). Returns dict."""
    U = lam * U1(ax.rho, ax.z, s)
    K = ax.assemble(U)
    lu = spl.splu(K)
    out = {"U": U, "K": K, "lu": lu}
    e2q = np.exp(2 * lam * q1(ax.rho, ax.z, s))
    mt = mt_fun(ax.rq)[:, None] * np.ones_like(ax.rho)
    cp = lu.solve(ax.rhs(U + 2 * np.pi * e2q * mt))
    cv = lu.solve(ax.rhs(U))
    out.update(cp=cp, cv=cv, e2q=e2q, mt=mt)
    out["psi"] = 1 + ax.field_q(cp)
    out["w"] = 1 + ax.field_q(cv)
    out["M"] = 2 * ax.monopole(cp)
    out["aw"] = ax.monopole(cv)
    return out


def bound_terms(ax, res, lam, s):
    """Quantities of the conformal bound on the computed data."""
    psi, w, e2q, mt = res["psi"], res["w"], res["e2q"], res["mt"]
    u = w / psi
    mu = mt * psi**-5
    dV = psi**6 * e2q                                        # times d^3x
    Iu_direct = ax.integ(mu * u * dV)
    Iu_simpl = ax.integ(e2q * mt * w)
    pw = 4 if MUT == "u4" else 1
    Iu = ax.integ(mu * u**pw * dV)
    mum = np.clip(-mu, 0, None)
    Im = ax.integ(mum * u * dV)
    Em = ax.integ(mum * dV)
    L32 = ax.integ(mum**1.5 * dV) ** (2 / 3)
    e = e2q
    Sg = S0 * (psi.min() / psi.max()) ** 2 * min(1.0, e.min()) / max(1.0, e.max()) ** (1 / 3)
    k0 = 4 * np.pi * L32 / Sg
    return dict(Iu=Iu, Iu_direct=Iu_direct, Iu_simpl=Iu_simpl, Im=Im, Em=Em, L32=L32, Sg=Sg, kappa=2 * k0 / 3, kappa_c=k0 / 2,
                psimin=psi.min(), psimax=psi.max(), wmin=w.min(), umax=u.max(), umin=u.min())


# ------------------------------------------------------------------------------------------------ ADM flux
def g_cart(ax, c_psi, lam, s, pts, ext=None):
    """Cartesian g_ij = psi^4 (delta_ij + (e^{2q} - 1)(rhohat rhohat + zhat zhat)) at points pts (n,3). ext: multipole coefficients override psi."""
    X, Y, Z = pts[:, 0], pts[:, 1], pts[:, 2]
    rho = np.hypot(X, Y)
    r = np.sqrt(rho**2 + Z**2)
    x = Z / r
    if ext is None:
        psi = 1 + ax.eval_at(c_psi, r, x)
    else:
        psi = 1 + sum(c * eval_legendre(l, x) / r ** (l + 1) for l, c in zip(ax.ls, ext))
    e2q = np.exp(2 * lam * q1(rho, Z, s))
    rh = np.stack([X / rho, Y / rho, np.zeros_like(X)], axis=1)
    zh = np.stack([np.zeros_like(X), np.zeros_like(X), np.ones_like(X)], axis=1)
    h = (e2q - 1)[:, None, None] * (rh[:, :, None] * rh[:, None, :] + zh[:, :, None] * zh[:, None, :])
    return psi[:, None, None] ** 4 * (np.eye(3)[None] + h)


def adm_flux(ax, c_psi, lam, s, r, ext=None, nth=40):
    """(1/16 pi) oint (d_j g_ij - d_i g_jj) n_i dS at radius r, derivatives by 4th-order central differences (step 1e-3 r)."""
    xs, wx = leggauss(nth)
    X = r * np.sqrt(1 - xs**2)
    pts = np.stack([X, np.zeros_like(X), r * xs], axis=1)
    n = pts / r
    h = 1e-3 * r
    d = np.zeros((len(xs), 3, 3, 3))                                         # d[p, k, i, j] = d_k g_ij
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        f = lambda sh: g_cart(ax, c_psi, lam, s, pts + sh * e[None, :], ext)
        d[:, k] = (-f(2) + 8 * f(1) - 8 * f(-1) + f(-2)) / (12 * h) if False else (-f(2.0) + 8 * f(1.0) - 8 * f(-1.0) + f(-2.0)) / 12.0 / h
    integrand = np.einsum("pi,pjij->p", n, d) - np.einsum("pi,pijj->p", n, d)
    if MUT == "flux":
        integrand = -integrand
    return float((2 * np.pi * r**2 * (integrand * wx).sum()) / (16 * np.pi))


# ------------------------------------------------------------------------------------------------ data sets
def shell_mt(parts):
    from scipy.integrate import quad
    comps = []
    for m, c, w in parts:
        norm = quad(lambda s_: 4 * np.pi * s_ * s_ * np.exp(-0.5 * ((s_ - c) / w) ** 2), 0, 60, points=[c], limit=400)[0]
        comps.append((m / norm, c, w))
    return lambda r: sum(a * np.exp(-0.5 * ((r - c) / w) ** 2) for a, c, w in comps)


def star_mt(cache):
    """mu_tilde(r_iso) of the phantom star (witten_bound.py data; areal -> isotropic gauge as in sobolev_bound.py)."""
    from scipy.integrate import cumulative_trapezoid as ctz
    f = os.path.join(cache, "star_w0.7603_eps-1.npz")
    if cache and os.path.exists(f):
        z = np.load(f)
        rA, a, rho, M = z["rA"], z["a"], z["rho"], float(z["M"])
    else:
        spec = os.path.join(os.path.dirname(os.path.abspath(__file__)), "witten_bound.py")
        ns = {"__file__": spec}
        exec(open(spec).read().split('print("(1)')[0], ns)
        rA, a, rho, M = ns["star_profile"](0.7603, -1)
    rc = rA[-1]
    riso_c = 0.5 * (rc - M + np.sqrt(rc * rc - 2 * M * rc))
    I = -ctz(((a - 1.0) / rA)[::-1], rA[::-1], initial=0.0)[::-1]
    riso = np.exp(np.log(riso_c) - (np.log(rc) - np.log(rA)) - I)
    psi = np.sqrt(rA / riso)
    mt = -rho * psi**5
    cs = CubicSpline(riso, mt)
    return (lambda r: np.where(r <= riso_c, cs(np.minimum(r, riso_c)), 0.0)), riso_c, M


def psi0_sph(mt, R):
    """Spherical psi_0 for the source mt: 1D ODE, psi = c + psi_p with Q' = 4 pi r^2 mt, psi_p' = -Q/(2 r^2). Returns (psi0 callable, M0)."""
    r0 = 1e-7
    s1 = solve_ivp(lambda r, y: [4 * np.pi * r * r * float(mt(r)), -y[0] / (2 * r * r)], (r0, R), [0.0, 0.0], method="DOP853",
                   rtol=1e-13, atol=1e-18, dense_output=True)
    M0, ppR = s1.y[0, -1], s1.y[1, -1]
    c = 1.0 + M0 / (2 * R) - ppR
    return (lambda r: c + s1.sol(np.maximum(r, r0))[1]), M0


def mesh(s, R, hfine=None, rfine=(0.0, 0.0), scale=1.0):
    """Production mesh: h = 0.05 s out to 4.5 s (where q and U live), h = hfine on rfine (shell matter), then h grows to 0.05 r."""
    h0 = 0.05 * s * scale
    hfine = None if hfine is None else hfine * scale

    def h(r):
        if hfine is not None and rfine[0] <= r < rfine[1]:
            return hfine
        if hfine is not None and r < rfine[0]:
            return min(h0, hfine + 0.3 * (rfine[0] - r))
        if hfine is not None and r < rfine[1] + 0.5:
            return min(h0, hfine + 0.3 * (r - rfine[1]))
        if r < 4.5 * s:
            return h0
        return max(h0, min(h0 + 0.1 * (r - 4.5 * s), 0.01 * r))
    return make_knots(R, h)


def mesh_shell(R, scale=1.0, rfine=(0.4, 1.5)):
    return mesh(1.0, R, 0.0125, rfine, scale)


# ------------------------------------------------------------------------------------------------ parts
def part_d1():
    print("D1  U1 against fourth-order finite differences of q1")
    rng = np.random.default_rng(1)
    s = 1.3
    rho, z = rng.uniform(0.1, 2.5, 20), rng.uniform(-2.5, 2.5, 20)
    h = 1e-3
    f = lambda a, b: q1(a, b, s)
    d2 = lambda g, x0, y0, ex, ey: (-g(x0 + 2 * h * ex, y0 + 2 * h * ey) + 16 * g(x0 + h * ex, y0 + h * ey) - 30 * g(x0, y0)
                                    + 16 * g(x0 - h * ex, y0 - h * ey) - g(x0 - 2 * h * ex, y0 - 2 * h * ey)) / (12 * h * h)
    fd = d2(f, rho, z, 1, 0) + d2(f, rho, z, 0, 1)
    err = np.max(np.abs(U1(rho, z, s) - 0.25 * fd) / np.maximum(np.abs(0.25 * fd), 1e-3))
    check("D1 U1 vs finite differences", err <= 1e-7, f"(max rel err {err:.2e})")


def part_mms():
    print("MMS manufactured solution: solver must return h_m with U present (lam = 0.5, s = 1)")
    import sympy as sy
    r_, x_ = sy.symbols("r x", positive=True)
    sig = sy.Rational(6, 5)
    alph = {0: 1, 2: sy.Rational(3, 10), 4: sy.Rational(1, 5), 6: sy.Rational(1, 10)}
    hm = sum(a * r_**l * sy.exp(-r_**2 / sig**2) * sy.legendre(l, x_) for l, a in alph.items())
    lap = sy.diff(r_**2 * sy.diff(hm, r_), r_) / r_**2 + sy.diff((1 - x_**2) * sy.diff(hm, x_), x_) / r_**2
    hm_f, lap_f = sy.lambdify((r_, x_), hm, "numpy"), sy.lambdify((r_, x_), lap, "numpy")
    lam, s, R = 0.5, 1.0, 10.0
    prev = None
    for scale in [2.0, 1.0]:
        fine = scale
        ax = Axi(mesh(s, R, scale=scale))
        U = lam * U1(ax.rho, ax.z, s)
        Pm = lap_f(ax.rq[:, None], ax.x[None, :]) + U * hm_f(ax.rq[:, None], ax.x[None, :])
        K = ax.assemble(U)
        c = spl.spsolve(K, ax.rhs(-Pm))
        rt, xt = np.meshgrid(np.linspace(0.02, 6.0, 120), np.linspace(-0.97, 0.97, 25), indexing="ij")
        err = np.max(np.abs(ax.eval_at(c, rt, xt) - hm_f(rt, xt)))
        print(f"    mesh scale {fine}: N = {ax.N} per mode, {ax.nl} modes, max |h - h_m| = {err:.3e}")
        if prev is not None:
            check("M1 error falls under refinement", err < 0.5 * prev, f"({prev:.2e} -> {err:.2e})")
        prev = err
    check("M1 max |h - h_m| <= 1e-9 at production resolution", prev <= 1e-9, f"(= {prev:.2e})")


def mpoly_dMdlam(mt, s, ax):
    """dM/dlam at lam = 0: int int U1 psi0 r^2 dr dx + 4 pi int int q1 mt r^2 dr dx (the lambda-derivative of the l = 0 identity)."""
    psi0, M0 = psi0_sph(mt, ax.R)
    U1v = 0.25 * lap2_q1(ax.rho, ax.z, s)                              # the declared 1/4, not the mutated coefficient
    ps = psi0(ax.rq)[:, None] * np.ones_like(ax.rho)
    t1 = np.einsum("qx,q,x->", U1v * ps, ax.wq * ax.rq**2, ax.wx)
    t2 = 4 * np.pi * np.einsum("qx,q,x->", q1(ax.rho, ax.z, s) * mt(ax.rq)[:, None], ax.wq * ax.rq**2, ax.wx)
    return float(t1 + t2), M0


def part_pt():
    print("PT  first-order mass shift, solver central difference vs 1D quadrature (phantom shell |M| = 1, R = 1, width 0.05, s = 1)")
    mt = shell_mt([(-1.0, 1.0, 0.05)])
    s, R = 1.0, 10.0
    ax = Axi(mesh_shell(R))
    ref, M0 = mpoly_dMdlam(mt, s, ax)
    print(f"    dM/dlam (quadrature) = {ref:+.10e}, M0 = {M0:+.10f}")
    for lam, tol in [(0.01, 2e-3), (0.005, 5e-4)]:
        Mp = solve_pair(ax, lam, s, mt)["M"]
        Mm = solve_pair(ax, -lam, s, mt)["M"]
        cd = (Mp - Mm) / (2 * lam)
        check(f"P1 lam = {lam}: |central difference - dM/dlam| / |dM/dlam|", abs(cd - ref) / abs(ref) <= tol,
              f"(cd {cd:+.8e}, rel {abs(cd - ref) / abs(ref):.2e}, tol {tol:.0e})")


def eig0(ax, lam, s, k=3):
    U = lam * U1(ax.rho, ax.z, s)
    K, Mb = ax.assemble(U, with_mass=True)
    ev = spl.eigsh(K, k=k, M=Mb, sigma=-60.0, which="LM", return_eigenvectors=False)
    return float(np.min(ev))


def lambda_c(ax, s, sign):
    lam, prev = 0.25, 0.0
    e_prev = eig0(ax, 0.0, s)
    while lam < 400:
        e = eig0(ax, sign * lam, s)
        if e < 0:
            break
        prev, e_prev = lam, e
        lam *= 2
    else:
        return None
    f = lambda L: eig0(ax, sign * L, s)
    try:
        return brentq(f, prev, lam, xtol=1e-9, rtol=1e-12)
    except ValueError:
        return None


def part_control():
    print("CONTROL pure Brill datum g = ghat (psi = 1, M = 0, mu = -e^{-2q} Lap2 q / 8 pi), scan across the threshold lam_c (s = 1)")
    s, R = 1.0, 10.0
    ax = Axi(mesh(s, R))
    e00 = eig0(ax, 0.0, s)
    print(f"    N = {ax.N} x {ax.nl} modes; e0(0) = {e00:.6f}")
    e00_exact = (np.pi / (2 * R)) ** 2
    check("C0 e0(0) > 0 and equals (pi/2R)^2, the flat l = 0 Robin ball, to 1e-8", e00 > 0 and abs(e00 - e00_exact) <= 1e-8 * e00_exact,
          f"(= {e00:.10f}, exact {e00_exact:.10f})")
    if not (e00 > 0 and abs(e00 - e00_exact) <= 1e-8 * e00_exact):
        print("    scan skipped: the lowest eigenvalue at lam = 0 is not the flat Robin value")
        return
    lcs_ = {}
    for sign in (+1, -1):
        lc = lambda_c(ax, s, sign)
        print(f"    sign {sign:+d}: lam_c = {lc}")
        check(f"C1 sign {sign:+d}: lam_c found (<= 400)", lc is not None)
        if lc is None:
            continue
        check(f"C1 sign {sign:+d}: |e0(lam_c)| <= 1e-8 e0(0)", abs(eig0(ax, sign * lc, s)) <= 1e-8 * e00, f"(= {eig0(ax, sign * lc, s):.2e}, e0(0) = {e00:.4e})")
        lcs_[sign] = lc
        print("      lam/lam_c    e0          a_w          w_min      2 a_w   int mu u dV (= -2 a_w)   M = 0 >= int mu u dV ?")
        rows = []
        for f in [0.25, 0.5, 0.9, 0.99, 0.999, 1.001, 1.01, 1.1]:
            lam = sign * f * lc
            U = lam * U1(ax.rho, ax.z, s)
            lu = spl.splu(ax.assemble(U))
            cv = lu.solve(ax.rhs(U))
            w = 1 + ax.field_q(cv)
            aw = ax.monopole(cv)
            e2q = np.exp(2 * lam * q1(ax.rho, ax.z, s))
            mu = -np.exp(-2 * lam * q1(ax.rho, ax.z, s)) * lam * lap2_q1(ax.rho, ax.z, s) / (8 * np.pi)
            Iu = ax.integ(mu * (w) * e2q)               # psi = 1: u = w, dV = e^{2q} d^3x
            e0 = eig0(ax, lam, s)
            rows.append((f, e0, aw, w.min(), Iu))
            print(f"      {f:7.3f}  {e0:+10.3e}  {aw:+11.4e}  {w.min():+9.4f}  {2 * aw:+10.3e}  {Iu:+13.6e}   {0.0 >= Iu - 1e-12}")
        below = [r for r in rows if r[0] < 1]
        above = [r for r in rows if r[0] > 1]
        check(f"C2 sign {sign:+d}: below lam_c: w > 0, a_w > 0 and a_w increasing", all(r[3] > 0 and r[2] > 0 for r in below) and
              all(below[i][2] < below[i + 1][2] for i in range(len(below) - 1)))
        check(f"C2 sign {sign:+d}: above lam_c: w has a node and a_w < 0", all(r[3] < 0 and r[2] < 0 for r in above))
        check(f"C3 sign {sign:+d}: below lam_c: M = 0 >= int mu u dV; above: violated", all(0.0 >= r[4] - 1e-12 for r in below) and
              all(0.0 < r[4] for r in above), "(the formula M = int mu u dV + 2 a_w with 2 a_w < 0 breaks the bound)")
        check(f"C3 sign {sign:+d}: below lam_c: int mu u dV = -2 a_w", all(abs(r[4] + 2 * r[2]) <= 1e-9 * max(1, abs(r[2])) for r in below),
              f"(max dev {max(abs(r[4] + 2 * r[2]) for r in below):.1e})")
        # thresholds of the sufficient conditions along this family
        def kap(L):
            lam_ = sign * L
            e2q = np.exp(2 * lam_ * q1(ax.rho, ax.z, s))
            mum = np.clip(np.exp(-2 * lam_ * q1(ax.rho, ax.z, s)) * lam_ * lap2_q1(ax.rho, ax.z, s) / (8 * np.pi), 0, None)
            L32 = ax.integ(mum**1.5 * e2q) ** (2 / 3)
            Sg = S0 * min(1.0, e2q.min()) / max(1.0, e2q.max()) ** (1 / 3)
            k0 = 4 * np.pi * L32 / Sg
            return 2 * k0 / 3, k0 / 2
        lB = brentq(lambda L: kap(L)[0] - 1, 1e-6, 400, xtol=1e-12) if kap(400)[0] > 1 else None
        lS = brentq(lambda L: kap(L)[1] - 1, 1e-6, 400, xtol=1e-12) if kap(400)[1] > 1 else None
        print(f"      thresholds (sign {sign:+d}): lam_B (kappa = 1) = {lB},  lam_s (kappa_c = 1) = {lS},  lam_c (Q = 0) = {lc}")
        check(f"C4 sign {sign:+d}: lam_B <= lam_s <= lam_c", lB is not None and lS is not None and lB <= lS <= lc)
    ax2 = Axi(mesh(s, R, scale=0.7), lmax=26, nq=14, nx=64)
    for sign in (+1, -1):
        if sign in lcs_:
            l2 = lambda_c(ax2, s, sign)
            check(f"C5 sign {sign:+d}: lam_c changes <= 1e-6 relative under refinement", l2 is not None and abs(l2 - lcs_[sign]) <= 1e-6 * lcs_[sign],
                  f"({lcs_[sign]:.9f} vs {l2:.9f})")


def lam_psi(ax, s, mt, lamc):
    """first lam > 0 where min psi = 0 (None if none below lamc): scan lam_k = 0.01 * 1.25^k, then root bracketing."""
    def pmin(L):
        return solve_pair(ax, L, s, mt)["psi"].min()
    lo, k = 0.0, 0
    while True:
        L = 0.01 * 1.25**k
        if L >= lamc:
            return None
        if pmin(L) <= 0:
            break
        lo, k = L, k + 1
    return brentq(pmin, max(lo, 1e-9), L, xtol=1e-9 * L, rtol=1e-6)


def real_case(name, ax, mt, s, lam, M0, radii):
    res = solve_pair(ax, lam, s, mt)
    bt = bound_terms(ax, res, lam, s)
    M, aw = res["M"], res["aw"]
    Iu = bt["Iu"]
    aw_used = 0.0 if MUT == "green" else 2 * aw
    lemB = -bt["Em"] / (1 - bt["kappa"]) if bt["kappa"] < 1 else float("nan")
    rows.append(dict(name=name, lam=lam, M=M, Iu=Iu, Im=-bt["Im"], lemB=lemB, kappa=bt["kappa"], psimin=bt["psimin"], wmin=bt["wmin"], gap=2 * aw))
    print(f"  {name:36s} lam={lam:.5f} M={M:+.8f}  int mu u dV={Iu:+.8f}  2a_w={2 * aw:+.3e}  -int mu_- u dV={-bt['Im']:+.8f}  "
          f"LemmaB={lemB:+.8f}  psi_min={bt['psimin']:.4f} w_min={bt['wmin']:.4f} kappa={bt['kappa']:.3e} kappa_c={bt['kappa_c']:.3e}")
    check("R1 M = int mu u dV + 2 a_w", abs(M - (Iu + aw_used)) <= 1e-9 * max(abs(M), 1.0), f"(= {abs(M - (Iu + aw_used)):.1e})")
    check("R1' int mu u dV_g direct = e^{2q} mu_tilde w d^3x", abs(bt["Iu_direct"] - bt["Iu_simpl"]) <= 1e-11 * max(1.0, abs(M)),
          f"(= {abs(bt['Iu_direct'] - bt['Iu_simpl']):.1e})")
    check("R3 bound M >= int mu u dV and 2 a_w >= 0", M >= Iu - 1e-12 and aw >= -1e-12, f"(M - int = {M - Iu:+.3e})")
    check("R3' int mu u dV >= -int mu_- u dV", Iu >= -bt["Im"] - 1e-12, f"(= {Iu + bt['Im']:+.3e})")
    check("R3'' Lemma B where kappa < 1", bt["kappa"] >= 1 or M >= lemB - 1e-12, f"(kappa {bt['kappa']:.3e}, M - bound = {M - lemB:+.3e})")
    check("R4 w > 0, psi > 0, u > 0", bt["wmin"] > 0 and bt["psimin"] > 0 and bt["umin"] > 0)
    R = ax.R
    cext = [R ** (l + 1) * float(m @ ax.BR) for l, m in zip(ax.ls, ax.modes(res["cp"]))]
    r1, r2 = radii
    f1, f2 = adm_flux(ax, res["cp"], lam, s, r1), adm_flux(ax, res["cp"], lam, s, r2)
    m1, m2 = adm_flux(ax, res["cp"], lam, s, r1, ext=cext), adm_flux(ax, res["cp"], lam, s, r2, ext=cext)
    sc = max(abs(M), 1e-3)
    check("R2 literal ADM flux at r1, r2 = same flux of multipole form", abs(f1 - m1) <= 1e-8 * sc and abs(f2 - m2) <= 1e-8 * sc,
          f"(r {r1:g},{r2:g}: {f1:+.8f} / {f2:+.8f} vs {m1:+.8f} / {m2:+.8f}, diff {abs(f1 - m1):.1e} / {abs(f2 - m2):.1e})")
    if abs(M) < r1 / 4:
        big = adm_flux(ax, res["cp"], lam, s, 1e5 * r2, ext=cext)
        d1, d2 = m1 - M, big - M
        check("R2 flux -> 2 a_psi as r -> infinity", abs(d2) <= 1e-4 * abs(d1) + 1e-9 * sc, f"(r1: {d1:+.3e}; 1e5 r2: {d2:+.3e}; M = {M:+.9f})")
    return res, bt


def part_real(cache):
    print("REAL data: lam = 0.25, 0.5, 0.9 of min(lam_c^+, lam_psi) (s = 1 shells, s = 3 star)")
    global rows
    rows = []
    R_s = 10.0
    t0 = time.time()
    lc = lambda_c(Axi(mesh(1.0, R_s)), 1.0, +1)
    lc3 = lambda_c(Axi(mesh(3.0, 30.0)), 3.0, +1)
    if lc is None or lc3 is None:
        check("R6 lam_c^+ found for s = 1 and s = 3", False, f"(s = 1: {lc}, s = 3: {lc3})")
        return
    print(f"  lam_c^+(s = 1) = {lc:.8f}, lam_c^+(s = 3) = {lc3:.8f}  ({time.time() - t0:.0f} s)")
    check("R6 lam_c^+ scale covariant (s = 3 vs s = 1)", abs(lc3 - lc) <= 1e-6 * lc, f"(= {abs(lc3 - lc) / lc:.1e})")
    cases = []
    for Mabs in [0.1, 0.5, 1.0, 1.5]:
        cases.append((f"shell |M|={Mabs}", shell_mt([(-Mabs, 1.0, 0.05)]), (0.4, 1.5)))
    cases.append(("pair -0.5 @1, +0.5 @2", shell_mt([(-0.5, 1.0, 0.05), (0.5, 2.0, 0.05)]), (0.4, 2.5)))
    cases.append(("pair -1.0 @1, +0.5 @2", shell_mt([(-1.0, 1.0, 0.05), (0.5, 2.0, 0.05)]), (0.4, 2.5)))
    for name, mt, rfine in cases:
        ax = Axi(mesh_shell(R_s, rfine=rfine))
        psi0, M0 = psi0_sph(mt, ax.R)
        res0 = solve_pair(ax, 0.0, 1.0, mt)
        check(f"R0 {name}: Galerkin at lam = 0 equals the 1D ODE value", abs(res0["M"] - M0) <= 1e-8 * max(abs(M0), 1e-3),
              f"(M {res0['M']:+.10f} vs {M0:+.10f})")
        lp = lam_psi(ax, 1.0, mt, lc)
        lmax = lc if lp is None else min(lc, lp)
        print(f"  {name}: lam_psi = {lp}, lam_max = {lmax:.6f}")
        for f in [0.25, 0.5, 0.9]:
            real_case(name, ax, mt, 1.0, f * lmax, M0, (7.0, 9.0))
        if name == "shell |M|=1.0":
            ax2 = Axi(mesh_shell(R_s, 1 / 1.5, rfine), lmax=LMAX + 4, nq=NQ + 2, nx=NX + 16)
            ra, rb = solve_pair(ax, 0.5 * lmax, 1.0, mt), solve_pair(ax2, 0.5 * lmax, 1.0, mt)
            check("R5 M(0.5 lam_max, |M| = 1) changes <= 1e-9 under 1.5x refinement in every direction", abs(ra["M"] - rb["M"]) <= 1e-9 * abs(ra["M"]),
                  f"({ra['M']:+.12f} vs {rb['M']:+.12f})")
    s = 3.0
    mt_star, riso_c, Mstar = star_mt(cache)
    Rs = 80.0
    axs = Axi(mesh(s, Rs), extra_breaks=[riso_c])
    psi0, M0 = psi0_sph(mt_star, axs.R)
    res0 = solve_pair(axs, 0.0, s, mt_star)
    check("R0 star: Galerkin at lam = 0 equals the 1D ODE value", abs(res0["M"] - M0) <= 1e-8 * abs(M0), f"(M {res0['M']:+.10f} vs {M0:+.10f})")
    lp = lam_psi(axs, s, mt_star, lc)
    lmax = lc if lp is None else min(lc, lp)
    print(f"  phantom star: lam_psi = {lp}, lam_max = {lmax:.6f}")
    for f in [0.25, 0.5, 0.9]:
        real_case("phantom star w=0.7603", axs, mt_star, s, f * lmax, M0, (30.0, 45.0))
    print("  table: name, lam, M, int mu u dV, -int mu_- u dV, Lemma B (kappa<1), 2a_w, psi_min")
    for r in rows:
        print(f"    {r['name']:26s} {r['lam']:9.5f} {r['M']:+13.8f} {r['Iu']:+13.8f} {r['Im']:+13.8f} {r['lemB']:+13.8f} {r['gap']:+10.3e} {r['psimin']:8.4f}")


PARTS = {"d1": part_d1, "mms": part_mms, "pt": part_pt, "control": part_control}

if args.selftest:
    import tempfile
    cache = args.cache or tempfile.mkdtemp()
    pairs = {"nocouple": ["mms", "control", "real"], "robin": ["pt", "control", "real"], "legendre": ["mms", "control"],
             "ucoef": ["d1", "pt", "control"], "green": ["real"], "u4": ["real"], "flux": ["real"]}
    base = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--cache={cache}"], capture_output=True, text=True)
    print(base.stdout, end="")
    print(base.stderr[-2000:] if base.returncode else "", end="")
    print(f"base exit {base.returncode}", flush=True)
    bad = base.returncode != 0
    for m in MUTATIONS:
        for part in pairs[m]:
            if args.part not in ("all", part):
                continue
            p = subprocess.run([sys.executable, __file__, f"--part={part}", f"--mutate={m}", f"--cache={cache}"], capture_output=True, text=True)
            crash = "Traceback" in p.stderr
            fired = sorted({" ".join(ln.split()[1:3]) for ln in p.stdout.splitlines() if ln.strip().startswith("FAIL")})
            print(f"  mutate {m:9s} part {part:8s} exit {p.returncode}  {'CRASH ' if crash else ''}fired: {', '.join(fired) if fired else '(none)'}", flush=True)
            if p.returncode != 1 or crash or not fired:
                bad = True
    print("selftest: " + ("FAILED" if bad else "base passes and every mutation fires"))
    sys.exit(1 if bad else 0)

t0 = time.time()
for k, fn in PARTS.items():
    if args.part in ("all", k):
        fn()
if args.part in ("all", "real"):
    part_real(args.cache)
print(f"({time.time() - t0:.0f} s)")
print("FAILED: " + ", ".join(sorted(set(FAILS))) if FAILS else "all checks passed")
sys.exit(1 if FAILS else 0)
