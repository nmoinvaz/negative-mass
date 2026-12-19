#!/usr/bin/env python3
"""Issue #90: minimise Natario's E_-/v over the shift profile at v -> 0.  Design: natario_profile.md.

    python notes/warp/natario_profile.py [--part=controls|table|all] [--mutate=NAME] [--controls]
        [--widths=1.8,1.2,...] [--nmax=128] [--q=8] [--nu=96] [--out=FILE.jsonl]

L(g) = E_-/v at v -> 0 = (1/16) int r A(a, b) dr, with g = n', a = 8 g + 2 r g', b = 4 g + 6 r g' + r^2 g''
and A(a, b) = int_{-1}^{1} sqrt(a^2 u^2 + b^2 (1 - u^2)) du.  L is a convex functional of g.  g is a continuous
piecewise quadratic on a nested mesh; slope jumps at the knots are charged at their exact cost
(pi/32) r^3 |jump|.  The convex program is an LP with tangent cuts of A.  notes/warp/natario.py is used read-only.
Exits 1 when any check fails.
"""
import argparse
import contextlib
import importlib.util
import io
import json
import math
import os
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sps
from scipy.optimize import brentq, linprog

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--controls", action="store_true")
ap.add_argument("--widths", default="1.8,1.2,0.8,0.4,0.2,0.1,0.05")
ap.add_argument("--nmax", type=int, default=128)
ap.add_argument("--q", type=int, default=8)
ap.add_argument("--nu", type=int, default=96)
ap.add_argument("--p", type=int, default=6)
ap.add_argument("--rho", type=float, default=1 / 16)
ap.add_argument("--out", default="")
args = ap.parse_args()
MUT = args.mutate
FAILED = []
NU = args.nu
JW = 1.01 if MUT == "lweight" else 1.0
JF = 1.01 if MUT == "jweight" else 1.0
TOL_GAP = 1e-6
SCALE = 1000.0


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        FAILED.append(name)


def load_natario():
    """natario.py, unmodified and not run (--part=none)."""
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


NAT = load_natario()


# ------------------------------------------------------------------------------------------------ the norm A
def gl_u(nu):
    return np.polynomial.legendre.leggauss(nu)


def A_gl(a, b, nu=None):
    """A by Gauss-Legendre in u; accurate when |a|/|b| is within 0.5 .. 2, poor when the ratio is below 0.1."""
    u, w = gl_u(nu or NU)
    a = np.asarray(a, float)[..., None]
    b = np.asarray(b, float)[..., None]
    return np.sum(w * np.sqrt(a**2 * u**2 + b**2 * (1 - u**2)), axis=-1)


def grad_gl(a, b, nu=None):
    u, w = gl_u(nu or NU)
    a = np.asarray(a, float)[..., None]
    b = np.asarray(b, float)[..., None]
    s = np.sqrt(a**2 * u**2 + b**2 * (1 - u**2))
    s = np.where(s == 0, 1.0, s)
    return np.sum(w * a * u**2 / s, axis=-1), np.sum(w * b * (1 - u**2) / s, axis=-1)


def _closed(a, b):
    """A, dA/da, dA/db for a, b > 0 and a/b outside [0.5, 2]."""
    asinh_branch = a > b
    c2 = np.abs(a * a - b * b)
    c = np.sqrt(c2)
    th = np.where(asinh_branch, np.log((c + a) / b), np.arccos(np.minimum(a / b, 1.0)))
    if MUT == "closed_form":
        th = np.where(asinh_branch, th, np.log((c + b) / a))
    sgn = np.where(asinh_branch, 1.0, -1.0)
    A = a + b * b * th / c
    Aa = sgn * (a * a / c2 - a * b * b * th / (c2 * c))
    Ab = sgn * b * (th * (2 * a * a - b * b) / (c2 * c) - a / c2)
    return A, Aa, Ab


def A_full(a, b, want_grad=False):
    """A(a, b) and its gradient (da, db) in closed form; Gauss-Legendre at nu = NU where 0.5 < |a|/|b| < 2."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    sa, sb = np.sign(a), np.sign(b)
    aa, bb = np.abs(a), np.abs(b)
    ratio = np.where(bb > 0, aa / np.where(bb > 0, bb, 1.0), np.inf)
    near = (ratio > 0.5) & (ratio < 2.0)
    far = ~near & (aa > 0) & (bb > 0)
    A = np.where(bb == 0, aa, np.where(aa == 0, 0.5 * np.pi * bb, 0.0))
    Aa = np.where(bb == 0, 1.0, 0.0)
    Ab = np.where(aa == 0, 0.5 * np.pi, 0.0)
    if near.any():
        An = A_gl(aa[near], bb[near])
        ga, gb = grad_gl(aa[near], bb[near])
        A = np.where(near, _scatter(near, An), A)
        Aa = np.where(near, _scatter(near, ga), Aa)
        Ab = np.where(near, _scatter(near, gb), Ab)
    if far.any():
        Af, ga, gb = _closed(aa[far], bb[far])
        A = np.where(far, _scatter(far, Af), A)
        Aa = np.where(far, _scatter(far, ga), Aa)
        Ab = np.where(far, _scatter(far, gb), Ab)
    return (A, sa * Aa, sb * Ab) if want_grad else A


def _scatter(mask, vals):
    out = np.zeros(mask.shape)
    out[mask] = vals
    return out


def A_nu(a, b):
    return A_full(a, b)


def grad_A(a, b):
    _, ga, gb = A_full(a, b, want_grad=True)
    return ga, gb


def ab_of(g, g1, g2, r):
    a = 8 * g + 2 * r * g1
    b = 4 * g + 6 * r * g1 + (0 if MUT == "bterm" else 1) * r**2 * g2
    return a, b


# ------------------------------------------------------------------------------------------------ the space
def geo_mesh(R1, R2, N, p, N0=8):
    """Geometric knots plus end grading.  The grading starts from the end cells of the N0 geometric mesh and adds one
    level per doubling of N, so the mesh for 2N contains the mesh for N (N a power of two times N0)."""
    ratio = R2 / R1
    x = list(R1 * ratio ** (np.arange(N + 1) / N))
    x0 = R1 * ratio ** (np.arange(N0 + 1) / N0)
    h1, h2 = x0[1] - x0[0], x0[-1] - x0[-2]
    for j in range(1, p + max(0, int(round(math.log2(N / N0)))) + 1):
        x += [R1 + h1 / 2**j, R2 - h2 / 2**j]
    x = np.array(sorted(set(x)))
    if MUT == "nonnested" and N % 16 == 0:
        x[1:-1] += 0.2 * (x[2:] - x[1:-1])
    return x


def uni_mesh(R1, R2, K):
    return np.linspace(R1, R2, K + 1)


class Space:
    """g continuous piecewise quadratic on the knots x: nodal values g_i and cell midpoint values m_i."""

    def __init__(self, x, q):
        self.x, self.q = np.asarray(x, float), q
        K = self.K = len(x) - 1
        h = self.h = np.diff(x)
        ends_free = MUT in ("endvalues", "endpin")
        node = np.arange(K + 1)
        self.gvar = np.full(K + 1, -1)
        free = node[(node > 0) & (node < K)] if not ends_free else node
        self.gvar[free] = np.arange(len(free))
        self.ng = len(free)
        self.n = self.ng + K
        self.mvar = self.ng + np.arange(K)
        gx, gw = np.polynomial.legendre.leggauss(q)
        xi = np.broadcast_to((gx + 1) / 2, (K, q))
        self.r = (x[:-1, None] + h[:, None] * xi).ravel()
        self.w = (h[:, None] / 2 * gw[None, :]).ravel()
        cell = np.repeat(np.arange(K), q)
        self.cell = cell
        hh = h[:, None]
        base = [(1 - xi) * (1 - 2 * xi), 4 * xi * (1 - xi), xi * (2 * xi - 1)]
        d1 = [(-3 + 4 * xi) / hh, 4 * (1 - 2 * xi) / hh, (4 * xi - 1) / hh]
        d2 = [4 / hh**2 * np.ones_like(xi), -8 / hh**2 * np.ones_like(xi), 4 / hh**2 * np.ones_like(xi)]
        self.G0, self.G1, self.G2 = (self._mat(c) for c in (base, d1, d2))
        self.N = K * q
        rr = sps.diags(self.r)
        self.Ga = (8 * self.G0 + 2 * rr @ self.G1).tocsr()
        self.Gb = (4 * self.G0 + 6 * rr @ self.G1 + (0 if MUT == "bterm" else 1) * sps.diags(self.r**2) @ self.G2).tocsr()
        right = [np.full(K, v) / h for v in (-3.0, 4.0, -1.0)]
        left = [np.full(K, v) / h for v in (1.0, -4.0, 3.0)]
        self.SR = self._cellmat(right)
        self.SL = self._cellmat(left)
        dn = sps.csr_matrix((np.ones(K), (np.arange(K) + 1, np.arange(K))), shape=(K + 1, K))
        self.Jm = (sps.csr_matrix((np.ones(K), (np.arange(K), np.arange(K))), shape=(K + 1, K)) @ self.SR
                   - dn @ self.SL).tocsr()
        self.Bm = self._cellmat([np.full(K, -0.5), np.full(K, 2.0), np.full(K, -0.5)])
        wint = [h / 6, 4 * h / 6, h / 6]
        self.Wc = self._cellmat(wint)
        self.wint = np.asarray(self.Wc.sum(axis=0)).ravel()
        self.G2c = self._cellmat([4 / h, -8 / h, 4 / h])

    def _mat(self, coefs):
        K, q = self.K, self.q
        rows = np.arange(K * q)
        cell = rows // q
        data, ri, ci = [], [], []
        for idx, c in enumerate(coefs):
            col = self.gvar[cell + (idx == 2)] if idx != 1 else self.mvar[cell]
            ok = col >= 0
            data.append(np.asarray(c).ravel()[ok])
            ri.append(rows[ok])
            ci.append(col[ok])
        return sps.csr_matrix((np.concatenate(data), (np.concatenate(ri), np.concatenate(ci))), shape=(K * q, self.n))

    def _cellmat(self, coefs):
        K = self.K
        rows = np.arange(K)
        data, ri, ci = [], [], []
        for idx, c in enumerate(coefs):
            col = self.gvar[rows + (idx == 2)] if idx != 1 else self.mvar[rows]
            ok = col >= 0
            data.append(np.asarray(c)[ok])
            ri.append(rows[ok])
            ci.append(col[ok])
        return sps.csr_matrix((np.concatenate(data), (np.concatenate(ri), np.concatenate(ci))), shape=(K, self.n))

    def nodal(self, z):
        g = np.zeros(self.K + 1)
        ok = self.gvar >= 0
        g[ok] = z[self.gvar[ok]]
        return g, z[self.mvar]

    def cell_int_to(self, k):
        """Row of the integral of g from R1 to the knot k."""
        return np.asarray(self.Wc[:k].sum(axis=0)).ravel()


class LPFail(RuntimeError):
    pass


def _solve(sp, mode="L", drop=0.5, mono=True, pin=None, target=None, tol=TOL_GAP, maxit=60, M0=6, verbose=False,
          tmax=None, scale=SCALE):
    """LP + tangent cuts.  mode 'L': the functional; 'tv': min int |g''| (planted).  target = (z*) for
    min int r A(a - a*, b - b*) (planted).  Returns the bracket [LB, UB] of the discrete minimum."""
    K, n, N = sp.K, sp.n, sp.N
    use_mono = mono and MUT != "nomono"
    nt = K + 1
    ne = K if mode == "tv" else N
    nvar = n + nt + ne
    if mode == "tv":
        cost_t = np.ones(nt)
        c = np.concatenate([np.zeros(n), cost_t, np.ones(K)])
    else:
        cost_t = (np.pi / 32) * sp.x**3 * JW
        c = np.concatenate([np.zeros(n), cost_t, np.ones(N)])
    wt = sp.w * sp.r / 16 * JW
    if MUT == "nojump":
        cost_t = cost_t * 0
        c[n:n + nt] = 0.0
    if target is None:
        a0, b0, j0 = np.zeros(N), np.zeros(N), np.zeros(nt)
    else:
        a0, b0, j0 = target["a0"], target["b0"], target["j0"]
    Ij = sps.identity(nt, format="csr")
    Zt = sps.csr_matrix((nt, ne))
    blocks = [sps.hstack([sp.Jm, -Ij, Zt]), sps.hstack([-sp.Jm, -Ij, Zt])]
    rhs = [j0, -j0]
    if mode == "tv":
        Ie = sps.identity(K, format="csr")
        blocks += [sps.hstack([sp.G2c, sps.csr_matrix((K, nt)), -Ie]), sps.hstack([-sp.G2c, sps.csr_matrix((K, nt)), -Ie])]
        rhs += [np.zeros(K), np.zeros(K)]
    if use_mono:
        blocks.append(sps.hstack([sp.Bm, sps.csr_matrix((K, nt + ne))]))
        rhs.append(np.zeros(K))
    A_fix = sps.vstack(blocks).tocsr()
    b_fix = np.concatenate(rhs)
    eq = [np.concatenate([sp.wint, np.zeros(nt + ne)])]
    P = scale if target is None and mode == "L" else 1.0
    beq = [-(drop * P * (1.1 if MUT == "wrongdrop" else 1.0)) if target is None else target["int"]]
    if pin is not None:
        k, val = pin
        eq.append(np.concatenate([sp.cell_int_to(k), np.zeros(nt + ne)]))
        beq.append(val)
    bounds = [(None, None)] * n + [(0, None)] * nt + [(0, None) if mode == "tv" else (None, None)] * ne
    if use_mono:
        for i in np.nonzero(sp.gvar >= 0)[0]:
            if 0 < i < K:
                bounds[sp.gvar[i]] = (None, 0)
    if MUT == "endpin":
        bounds[sp.gvar[0]] = bounds[sp.gvar[K]] = (-0.02, -0.02)
    A_eq, b_eq = sps.csr_matrix(np.array(eq)), np.array(beq)

    def run(A_ub, b_ub):
        for method, pre in (("highs", True), ("highs-ipm", True), ("highs-ds", False)):
            opts = {"presolve": pre}
            if MUT:
                opts["time_limit"] = 60.0
            res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method=method, options=opts)
            if res.status == 0:
                return res
        if MUT:
            raise LPFail(res.message)
        raise RuntimeError(f"LP failed: {res.message}")

    t0 = time.time()
    tmax = tmax if tmax is not None else (30.0 if MUT else None)
    if mode == "tv":
        res = run(A_fix, b_fix)
        return dict(z=res.x[:n], LB=res.fun, UB=res.fun, gap=0.0, it=0, rows=A_fix.shape[0], t=time.time() - t0)
    psi = np.linspace(0, np.pi / 2, M0)
    g1, g2 = grad_A(np.cos(psi), np.sin(psi))
    bs = -1.0 if MUT == "cutsign" else 1.0
    I_all, C1, C2 = [], [], []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for k in range(M0):
                I_all.append(np.arange(N))
                C1.append(np.full(N, s1 * g1[k]))
                C2.append(np.full(N, bs * s2 * g2[k]))
    I_all, C1, C2 = np.concatenate(I_all), np.concatenate(C1), np.concatenate(C2)
    for it in range(maxit):
        Acut = sps.diags(C1 * wt[I_all]) @ sp.Ga[I_all] + sps.diags(C2 * wt[I_all]) @ sp.Gb[I_all]
        rhs_cut = (C1 * a0[I_all] + C2 * b0[I_all]) * wt[I_all]
        T = sps.csr_matrix((-np.ones(len(I_all)), (np.arange(len(I_all)), I_all)), shape=(len(I_all), N))
        A_cut = sps.hstack([Acut, sps.csr_matrix((len(I_all), nt)), T])
        res = run(sps.vstack([A_fix, A_cut]).tocsr(), np.concatenate([b_fix, rhs_cut]))
        z, e = res.x[:n] / P, res.x[n + nt:] / wt / P
        a, b = sp.Ga @ z - a0, sp.Gb @ z - b0
        Aex = A_nu(a, b)
        UB = float(np.sum(sp.w * sp.r / 16 * JW * Aex) + np.sum(cost_t * np.abs(sp.Jm @ z - j0)))
        LB = res.fun / P
        gap = (UB - LB) / (UB if target is None else 1.0)
        if verbose:
            print(f"    it {it} rows {len(I_all)} LB {LB:.10g} UB {UB:.10g} gap {gap:.2e}", flush=True)
        if gap < tol or (tmax is not None and time.time() - t0 > tmax):
            break
        viol = Aex - e
        sel = np.nonzero(viol > 1e-4 * tol * np.maximum(Aex, 1e-300))[0]
        sel = sel[(np.abs(a[sel]) + np.abs(b[sel])) > 0]
        if not len(sel):
            break
        gg1, gg2 = grad_A(a[sel], b[sel])
        I_all = np.concatenate([I_all, sel])
        C1 = np.concatenate([C1, gg1])
        C2 = np.concatenate([C2, bs * gg2])
    return dict(z=z, LB=LB, UB=UB, gap=gap, it=it, rows=len(I_all), t=time.time() - t0)


def solve(*a, **k):
    try:
        return _solve(*a, **k)
    except LPFail as e:
        nan = float("nan")
        return dict(z=np.zeros(a[0].n), LB=nan, UB=nan, gap=nan, it=-1, rows=0, t=0.0, failed=str(e))


# ------------------------------------------------------------------------------------------------ the ramped C^2 profile
class Ramped:
    """The C^2 profile n = f/2 made from a solution.  Each interior slope jump of g' is replaced by a linear ramp of
    g' on [x_k - e, x_k + e], e = rho * (smaller adjacent cell); this keeps g exact outside the ramps.  At R1, g'
    rises linearly from 0 over [R1, R1 + 2 e]; at R2 it falls linearly to 0 over [R2 - w, R2], w = 2 rho (last cell).
    The two end ramps leave g(R2) off by a small amount; a hat added to g' inside the cell with the lowest midpoint
    value restores g(R2) = 0.  The whole profile is scaled so that n(R1) = 1/2."""

    def __init__(self, sp, z, rho):
        x, K, h = sp.x, sp.K, sp.h
        g, m = sp.nodal(z)
        dR = (-3 * g[:-1] + 4 * m - g[1:]) / h
        dL = (g[:-1] - 4 * m + 3 * g[1:]) / h
        c2 = (4 * g[:-1] - 8 * m + 4 * g[1:]) / h**2
        eps = np.empty(K + 1)
        eps[1:-1] = rho * np.minimum(h[:-1], h[1:])
        e0 = eps[0] = rho * h[0]
        d2 = dR[0] + c2[0] * 2 * e0
        lo, hi, dlo, dhi = [], [], [], []

        def seg(a, b, da, db):
            lo.append(a); hi.append(b); dlo.append(da); dhi.append(db)

        seg(x[0], x[0] + 2 * e0, 0.0, d2)
        cell_seg = {}
        for i in range(K - 1):
            a = x[i] + (2 * e0 if i == 0 else eps[i])
            b = x[i + 1] - eps[i + 1]
            seg(a, b, dR[i] + c2[i] * (a - x[i]), dL[i] - c2[i] * (x[i + 1] - b))
            cell_seg[i] = len(lo) - 1
        for k in range(1, K):
            e = eps[k]
            if MUT == "ramp_avg":
                seg(x[k] - e, x[k] + e, (dL[k - 1] + dR[k]) / 2, (dL[k - 1] + dR[k]) / 2)
            else:
                seg(x[k] - e, x[k] + e, dL[k - 1] - c2[k - 1] * e, dR[k] + c2[k] * e)
        w = 2 * rho * h[K - 1]
        eps[K] = w
        a = x[K - 1] + eps[K - 1]
        b = x[K] - w
        d_a = dL[K - 1] - c2[K - 1] * w
        seg(a, b, dR[K - 1] + c2[K - 1] * (a - x[K - 1]), d_a)
        seg(b, x[K], d_a, 0.0)
        g_end = float(sum((da + db) / 2 * (hh - ll) for ll, hh, da, db in zip(lo, hi, dlo, dhi)))
        if MUT != "ramp_area":
            j = 1 + int(np.argmin(m[1:K - 1]))
            q = cell_seg[j]
            amp = -2 * g_end / (hi[q] - lo[q])
            mid = (lo[q] + hi[q]) / 2
            dmid = (dlo[q] + dhi[q]) / 2 + amp
            seg(mid, hi[q], dmid, dhi[q])
            hi[q], dhi[q] = mid, dmid
        order = np.argsort(lo)
        self.lo, self.hi, self.dlo, self.dhi = (np.array(v)[order] for v in (lo, hi, dlo, dhi))
        H = self.hi - self.lo
        self.c = (self.dhi - self.dlo) / H
        gl = np.concatenate([[0.0], np.cumsum((self.dlo + self.dhi) / 2 * H)])
        self.glo = gl[:-1]
        self.gR2 = float(gl[-1])
        ig = self.glo * H + self.dlo * H**2 / 2 + self.c * H**3 / 6
        nlo = np.empty(len(H))
        acc = 0.0
        for j in range(len(H) - 1, -1, -1):
            acc -= ig[j]
            nlo[j] = acc
        self.nlo = nlo
        s = 0.5 / nlo[0]
        self.scale = s
        for name in ("dlo", "dhi", "c", "glo", "nlo"):
            setattr(self, name, getattr(self, name) * s)
        self.R1, self.R2 = x[0], x[K]
        self.ramp_w = w
        self.gap_max = float(np.max(np.abs(self.lo[1:] - self.hi[:-1])))

    def parts(self, r):
        r = np.asarray(r, float)
        j = np.clip(np.searchsorted(self.lo, r, side="right") - 1, 0, len(self.lo) - 1)
        t = r - self.lo[j]
        inside = (r >= self.R1) & (r <= self.R2)
        n = self.nlo[j] + self.glo[j] * t + self.dlo[j] * t**2 / 2 + self.c[j] * t**3 / 6
        g = self.glo[j] + self.dlo[j] * t + self.c[j] * t**2 / 2
        g1 = self.dlo[j] + self.c[j] * t
        g2 = self.c[j] + 0 * t
        n = np.where(inside, n, np.where(r < self.R1, 0.5, 0.0))
        z = lambda v: np.where(inside, v, 0.0)
        return n, z(g), z(g1), z(g2)

    def __call__(self, r):
        n, g, g1, g2 = self.parts(r)
        return 2 * n, 2 * g, 2 * g1, 2 * g2

    def nodes(self, q):
        gx, gw = np.polynomial.legendre.leggauss(q)
        H = self.hi - self.lo
        r = (self.lo[:, None] + H[:, None] * (gx + 1) / 2).ravel()
        w = (H[:, None] / 2 * gw).ravel()
        return r, w

    def L(self, q=64):
        r, w = self.nodes(q)
        n, g, g1, g2 = self.parts(r)
        a, b = ab_of(g, g1, g2, r)
        return float(np.sum(w * r / 16 * JW * A_nu(a, b)))

    def moments(self, q=16):
        r, w = self.nodes(q)
        n, g, g1, g2 = self.parts(r)
        m0 = np.sum(w * -g)
        mean = np.sum(w * r * -g) / m0
        var = np.sum(w * (r - mean) ** 2 * -g) / m0
        return m0, mean, var, float(-g.min()), float(r[np.argmin(g)])


# ------------------------------------------------------------------------------------------------ evaluator (natario.py's path)
def fields_w(f, v, r, u):
    mu, Jx, Jp = NAT.fields_nat(f, v, r, u)
    return mu, JF * Jx, JF * Jp


def energies(f, v, nodes=None, sig=8.0, nu=96):
    """E_Eul, E_-, int|J| through natario.py's volume_integrals; nodes = (r, w) replaces #58's radial nodes."""
    if nodes is None:
        return NAT.volume_integrals(fields_w, f, v, sig, 80, 24, nu)
    saved = NAT.AB.radial_nodes
    NAT.AB.radial_nodes = lambda *a, **k: nodes
    try:
        return NAT.volume_integrals(fields_w, f, v, sig, nu=nu)
    finally:
        NAT.AB.radial_nodes = saved


def L_tanh(sig):
    f = NAT.tanh_profile(sig)
    r, w = NAT.AB.radial_nodes(sig, npan=80, nper=24)
    F0, F1, F2, F3 = f(r)
    a, b = ab_of(F1 / 2, F2 / 2, F3 / 2, r)
    return float(np.sum(w * r / 16 * JW * A_nu(a, b)))


def tanh_moments(sig):
    f = NAT.tanh_profile(sig)
    r, w = NAT.AB.radial_nodes(sig, npan=80, nper=24)
    g = f(r)[1] / 2
    m0 = np.sum(w * -g)
    mean = np.sum(w * r * -g) / m0
    var = np.sum(w * (r - mean) ** 2 * -g) / m0
    return m0, mean, var, float(-g.min())


# ------------------------------------------------------------------------------------------------ checks
C_ANCHOR = "tanh sigma R = 8: E_-/v at v = 0.001 and 0.01 = natario_output.txt to 1e-5"
C_SAND = "E_-/v - L between |E_Eul|/(2v) and |E_Eul|/v (tanh sigma R = 8)"
C_REDUCE = "L (A form) = natario.py's (1/2) int|J|/v, tanh sigma R = 8, to 1e-5"
C_CLOSED = "A and its partials = 25-digit quadrature to 1e-10"
C_TV = "planted TV: minimum 8 (even K to 1e-8, odd K within 1.5/K^2)"
C_PIN = "planted pinned TV: monotone minimum 32 to 1e-8"
C_TARGET = "planted target: min int r A(a - a*, b - b*) = 0 at g*"
C_BRACKET = "LP bracket: (UB - LB)/UB < 1e-6"
C_NEST = "nested meshes: coarse knots are fine knots, and L(2N) <= L(N)"
C_RAMP = "ramped C^2 profile: L within 1e-3 of the LP value"
C_C2 = "ramped profile: n(R1) = 1/2, n'(R2) = 0, n continuous, n' <= 0"
C_ENDS = "optimum: g = 0 at both ends"
C_THIN = "thin wall: L Delta^2 / ((pi/4) R^3) within 1% of 1 at Delta = 0.02 and closer to 1 than at 0.1"

MUT_EXPECT = {
    "jweight": [C_ANCHOR, C_REDUCE, C_SAND],
    "lweight": [C_REDUCE, C_SAND],
    "bterm": [C_REDUCE, C_THIN],
    "nomono": [C_PIN],
    "endvalues": [C_TV],
    "endpin": [C_ENDS, C_TARGET],
    "wrongdrop": [C_TV],
    "nojump": [C_TV, C_THIN],
    "cutsign": [C_BRACKET],
    "loose_gap": [C_BRACKET],
    "nonnested": [C_NEST],
    "ramp_area": [C_C2],
    "ramp_avg": [C_RAMP],
    "closed_form": [C_CLOSED],
}
if MUT and MUT not in MUT_EXPECT:
    sys.exit(f"unknown mutation {MUT}")

NATARIO_OUT = {0.001: 5.13859, 0.01: 5.15338}


def nested(xc, xf):
    return bool(np.max(np.min(np.abs(xc[:, None] - xf[None, :]), axis=1)) < 1e-13)


def part_controls():
    print("== controls: tanh anchor, reduction, norm, planted problems, bracket, nesting, ramp")
    f8 = NAT.tanh_profile(8.0)
    for v, ref in NATARIO_OUT.items():
        e = energies(f8, v)
        check(f"{C_ANCHOR} (v = {v})", abs(e["E_minus"] / v / ref - 1) < 1e-5,
              f"E_-/v = {e['E_minus']/v:.6f}, file {ref}, relative {abs(e['E_minus']/v/ref-1):.2e}")
    e = energies(f8, 0.001)
    Lt = L_tanh(8.0)
    d = e["E_minus"] / 0.001 - Lt
    ed = -e["E_eul"] / 0.001
    check(C_SAND, ed / 2 * (1 - 1e-6) <= d <= ed * (1 + 1e-6), f"E_-/v - L = {d:.4e}, |E_Eul|/v = {ed:.4e}")
    ref = e["int_absJ"] / 0.001 / 2
    check(C_REDUCE, abs(Lt / ref - 1) < 1e-5, f"L = {Lt:.8f}, (1/2) int|J|/v = {ref:.8f}, relative {abs(Lt/ref-1):.2e}")
    import mpmath as mp
    mp.mp.dps = 25
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(60):
        a, b = 10 ** rng.uniform(-3, 3) * rng.choice([-1, 1]), 10 ** rng.uniform(-3, 3) * rng.choice([-1, 1])
        sq = lambda u: mp.sqrt(a * a * u * u + b * b * (1 - u * u))
        ref = [mp.quad(sq, [-1, 0, 1]), mp.quad(lambda u: a * u * u / sq(u), [-1, 0, 1]), mp.quad(lambda u: b * (1 - u * u) / sq(u), [-1, 0, 1])]
        got = A_full(np.array(a), np.array(b), want_grad=True)
        worst = max(worst, *(abs(float(r) - float(gv)) / abs(float(r)) for r, gv in zip(ref, got)))
    check(C_CLOSED, worst < 1e-10, f"60 random (a, b), ratios 1e-6..1e6, A and both partials against mpmath: max relative {worst:.2e}")
    for K in (16, 32, 64, 15, 31):
        sp = Space(uni_mesh(0.0, 1.0, K), 4)
        s = solve(sp, mode="tv", mono=True)
        ex = s["LB"] / 8 - 1
        ok = abs(ex) < 1e-8 if K % 2 == 0 else (-1e-8 < ex < 1.5 / K**2)
        check(f"{C_TV} K = {K}", ok, f"value {s['LB']:.10f}, excess {ex:.2e}")
    for K in (16, 32, 64):
        sp = Space(uni_mesh(0.0, 1.0, K), 4)
        s = solve(sp, mode="tv", mono=True, pin=(K // 2, 0.0))
        check(f"{C_PIN} K = {K}", abs(s["LB"] / 32 - 1) < 1e-8, f"value {s['LB']:.10f}")
    for Delta in (1.0, 0.1):
        sp = Space(geo_mesh(1 - Delta / 2, 1 + Delta / 2, 12, 3), args.q)
        xs = sp.x
        R1, R2 = xs[0], xs[-1]
        gs = lambda t: -np.sin(np.pi * (t - R1) / (R2 - R1)) ** 2
        zs = np.zeros(sp.n)
        okn = sp.gvar >= 0
        zs[sp.gvar[okn]] = gs(xs[okn])
        zs[sp.mvar] = gs((xs[:-1] + xs[1:]) / 2)
        tgt = dict(a0=sp.Ga @ zs, b0=sp.Gb @ zs, j0=sp.Jm @ zs, int=float(sp.wint @ zs))
        Lstar = float(np.sum(sp.w * sp.r / 16 * A_nu(tgt["a0"], tgt["b0"])) + np.sum((np.pi / 32) * xs**3 * np.abs(tgt["j0"])))
        s = solve(sp, target=tgt, mono=True, tol=1e-9, maxit=80)
        dz = np.max(np.abs(s["z"] - zs)) / np.max(np.abs(zs))
        check(f"{C_TARGET} (Delta = {Delta})", s["UB"] < 1e-6 * Lstar and dz < 1e-4,
              f"objective {s['UB']:.2e} (L(g*) = {Lstar:.4f}), max |g - g*| / max |g*| = {dz:.2e}")
    thin = {}
    for Delta in (0.1, 0.02):
        sp = Space(geo_mesh(1 - Delta / 2, 1 + Delta / 2, 16, args.p), args.q)
        sol = solve(sp)
        thin[Delta] = sol["UB"] * Delta**2 / (math.pi / 4)
        if Delta == 0.1:
            Lr = Ramped(sp, sol["z"], args.rho).L()
            check(f"{C_RAMP} (Delta = 0.1)", abs(Lr / sol["UB"] - 1) < 1e-3, f"ramped L {Lr:.6f}, LP {sol['UB']:.6f}, relative {abs(Lr/sol['UB']-1):.2e}")
    check(C_THIN, abs(thin[0.02] - 1) < 0.01 and abs(thin[0.02] - 1) < abs(thin[0.1] - 1),
          f"ratio {thin[0.1]:.5f} at 0.1, {thin[0.02]:.5f} at 0.02")
    Delta = 0.4
    vals = []
    for N in (8, 16):
        sp = Space(geo_mesh(1 - Delta / 2, 1 + Delta / 2, N, args.p), args.q)
        if N == 8:
            xs8 = sp.x
        s = solve(sp, tol=0.05 if MUT == "loose_gap" and N == 16 else TOL_GAP)
        vals.append(s["UB"])
        check(f"{C_BRACKET} (Delta = {Delta}, N = {N})", s["gap"] < TOL_GAP, f"gap {s['gap']:.1e}, {s['it']} cuts rounds, L = {s['UB']:.8f}")
        if N == 16:
            gs_, ms_ = sp.nodal(s["z"])
            check(C_ENDS, gs_[0] == 0 and gs_[-1] == 0, f"g(R1) = {gs_[0]:.1e}, g(R2) = {gs_[-1]:.1e}")
    check(C_NEST, nested(xs8, sp.x) and vals[1] <= vals[0] * (1 + 1e-6), f"L(8) = {vals[0]:.8f}, L(16) = {vals[1]:.8f}")
    prof = Ramped(sp, s["z"], args.rho)
    Lr = prof.L()
    check(C_RAMP, abs(Lr / s["UB"] - 1) < 1e-3, f"ramped L {Lr:.6f}, LP {s['UB']:.6f}, relative {abs(Lr/s['UB']-1):.2e} at rho = {args.rho}")
    rr = np.linspace(prof.R1, prof.R2, 20001)
    n_, g_, _, _ = prof.parts(rr)
    ok = (abs(prof.parts(np.array([prof.R1]))[0][0] - 0.5) < 1e-12 and abs(g_[-1]) < 1e-9 * np.max(np.abs(g_))
          and g_.max() <= 1e-9 * np.max(np.abs(g_)) and np.max(np.abs(np.diff(n_))) < 0.1)
    check(C_C2, ok, f"n(R1) = {n_[0]:.12f}, g(R2) = {g_[-1]:.2e}, max g = {g_.max():.2e}, scale {prof.scale:.8f}")


def part_table():
    print("== table: minimal L against wall width")
    widths = [float(s) for s in args.widths.split(",")]
    Ns = [16 * 2**i for i in range(int(math.log2(args.nmax / 16)) + 1)]
    rows = []
    for Delta in widths:
        R1, R2 = 1 - Delta / 2, 1 + Delta / 2
        t0 = time.time()
        res = []
        for N in Ns:
            sp = Space(geo_mesh(R1, R2, N, args.p), args.q)
            s = solve(sp)
            res.append((N, sp, s))
            print(f"  Delta {Delta} N {N} cells {sp.K} L {s['UB']:.8f} LB {s['LB']:.8f} gap {s['gap']:.1e} cuts {s['it']} {s['t']:.1f}s", flush=True)
            check(f"{C_BRACKET} (Delta = {Delta}, N = {N})", s["gap"] < TOL_GAP)
        Ls = [s["UB"] for _, _, s in res]
        check(f"{C_NEST} (Delta = {Delta})", all(Ls[i + 1] <= Ls[i] * (1 + 1e-6) for i in range(len(Ls) - 1)), f"{Ls}")
        Nq = 32 if 32 in Ns else Ns[-1]
        spq = Space(geo_mesh(R1, R2, Nq, args.p), 2 * args.q)
        sq = solve(spq)
        base = [s for N, _, s in res if N == Nq][0]["UB"]
        globals()["NU"] = 2 * args.nu
        spn = Space(geo_mesh(R1, R2, Nq, args.p), args.q)
        sn = solve(spn)
        globals()["NU"] = args.nu
        N, sp, s = res[-1]
        prof = Ramped(sp, s["z"], args.rho)
        m0, mean, var, gmax, rpk = prof.moments()
        Dw = math.sqrt(12 * var)
        Ds = 0.5 / gmax
        nodes = prof.nodes(32)
        eng = {v: energies(prof, v, nodes=nodes) for v in (0.001, 0.01)}
        Lr = prof.L(64)
        dtil = {v: eng[v]["E_minus"] / v - eng[v]["int_absJ"] / v / 2 for v in eng}
        ed = {v: -eng[v]["E_eul"] / v for v in eng}
        sig_w = brentq(lambda sg: math.sqrt(12 * tanh_moments(sg)[2]) - Dw, 0.3, 4000.0)
        sig_s = brentq(lambda sg: 0.5 / tanh_moments(sg)[3] - Ds, 0.3, 4000.0)
        Lt_w, Lt_s = L_tanh(sig_w), L_tanh(sig_s)
        row = dict(Delta=Delta, R1=R1, R2=R2, Ns=Ns, L=Ls, gap=[s_["gap"] for _, _, s_ in res],
                   quad_q=sq["UB"] / base - 1, quad_nu=sn["UB"] / base - 1, Nq=Nq,
                   Dw=Dw, Ds=Ds, gmax=gmax, rpeak=rpk, sigma_w=sig_w, sigma_s=sig_s, L_tanh_w=Lt_w, L_tanh_s=Lt_s,
                   L_ramped=Lr, rho=args.rho, E_over_v={str(v): eng[v]["E_minus"] / v for v in eng},
                   E_eul_over_v={str(v): ed[v] for v in eng}, sandwich={str(v): dtil[v] for v in eng},
                   thin=Lt_w, time=time.time() - t0)
        gn, mn = sp.nodal(s["z"])
        row["g_nodes"] = [[float(a), float(b)] for a, b in zip(sp.x, gn)][:: max(1, len(gn) // 60)]
        row["kink_R1"] = float((sp.Jm @ s["z"])[0])
        row["kink_R2"] = float((sp.Jm @ s["z"])[-1])
        rows.append(row)
        print(f"  Delta {Delta}: L(N={N}) {Ls[-1]:.6f}  ratio to thin-wall (pi/4)/Delta^2: {Ls[-1]*Delta**2/(math.pi/4):.5f}  "
              f"width Dw {Dw:.4f} Ds {Ds:.4f}  tanh L at Dw {Lt_w:.5f} ratio {Ls[-1]/Lt_w:.4f}  at Ds {Lt_s:.5f} ratio {Ls[-1]/Lt_s:.4f}", flush=True)
        for v in eng:
            lo, hi = ed[v] / 2, ed[v]
            check(f"{C_SAND} (optimum, Delta = {Delta}, v = {v})", lo * (1 - 1e-6) <= dtil[v] <= hi * (1 + 1e-6),
                  f"E_-/v {eng[v]['E_minus']/v:.6f}, L {Lr:.6f}, diff {dtil[v]:.3e}, |E_Eul|/v {hi:.3e}")
        check(f"{C_RAMP} (Delta = {Delta})", abs(Lr / s["UB"] - 1) < 1e-3, f"relative {abs(Lr/s['UB']-1):.2e}")
        if args.out:
            with open(args.out, "a") as fh:
                fh.write(json.dumps(row) + "\n")
    return rows


def run_mutations():
    print("== --controls: every mutation must make its named checks fail")
    allc = {v for k, v in globals().items() if k.startswith("C_")}
    cov = {n for names in MUT_EXPECT.values() for n in names}
    print(f"  checks without a mutation: {sorted(allc - cov)}")
    p = subprocess.run([sys.executable, os.path.abspath(__file__), "--part=controls"], capture_output=True, text=True)
    check("unmutated controls pass", p.returncode == 0, f"exit {p.returncode}")
    for m, names in MUT_EXPECT.items():
        try:
            p = subprocess.run([sys.executable, os.path.abspath(__file__), "--part=controls", f"--mutate={m}"],
                               capture_output=True, text=True, timeout=900)
        except subprocess.TimeoutExpired:
            check(f"--mutate={m} finishes within 900 s", False)
            continue
        fails = [ln for ln in p.stdout.splitlines() if ln.startswith("  [FAIL] ")]
        missing = [n for n in names if not any(ln.startswith(f"  [FAIL] {n}") for ln in fails)]
        check(f"--mutate={m} fails {len(names)} named check(s)", p.returncode == 1 and not missing,
              f"exit {p.returncode}, {len(fails)} failed" + (f", NOT failed: {missing}" if missing else ""))



def aitken(a, b, c):
    d1, d2 = c - b, b - a
    den = d1 - d2
    return c - d1 * d1 / den if den != 0 else float("nan")


def part_summary():
    rows = [json.loads(ln) for ln in open(args.out)]
    rows.sort(key=lambda r: -r["Delta"])
    print(f"== summary of {args.out}: {len(rows)} widths (R = 1, n(R1) = 1/2, the profile scaled to the exact n(R1))")
    print("\nTable 1: minimal L = lim E_-/v against wall width Delta = R2 - R1 (upper bound on the infimum over C^2)")
    print("  width Delta | min L (N_max) | width Dw | tanh L at Dw | ratio | width Ds | tanh L at Ds | ratio")
    for r in rows:
        L = r["L"][-1]
        print(f"  {r['Delta']:<11g} | {L:<13.7g} | {r['Dw']:<8.4f} | {r['L_tanh_w']:<12.6g} | {L / r['L_tanh_w']:<5.4f} |"
              f" {r['Ds']:<8.4f} | {r['L_tanh_s']:<12.6g} | {L / r['L_tanh_s']:.4f}")
    print("\nTable 2: convergence (bar 1e-3 relative); N = cells scale, L(N) = LP upper bound, gap = (UB - LB)/UB")
    print("  Delta | L at N = " + ", ".join(str(n) for n in rows[0]["Ns"]) + " | L(Nmax)/L(Nmax/2)-1 | spline | Aitken L_inf (rel to L(Nmax))"
          " | q 8->16 | nu 96->192 | quad | max gap")
    for r in rows:
        Ls = r["L"]
        sp_d = Ls[-1] / Ls[-2] - 1
        ait = aitken(*Ls[-3:]) if len(Ls) >= 3 else float("nan")
        ok_sp = abs(sp_d) < 1e-3
        ok_q = abs(r["quad_q"]) < 1e-3 and abs(r["quad_nu"]) < 1e-3
        print(f"  {r['Delta']:<5g} | " + ", ".join(f"{x:.6g}" for x in Ls) + f" | {sp_d:+.2e} | {'met' if ok_sp else 'NOT met'} |"
              f" {ait / Ls[-1] - 1:+.2e} | {r['quad_q']:+.1e} | {r['quad_nu']:+.1e} | {'met' if ok_q else 'NOT met'} | {max(r['gap']):.1e}")
    print("\nTable 3: thin-wall scaling, L Delta^2 / ((pi/4) R^3) with R = 1 (-> 1 as Delta -> 0) and the local exponent")
    print("  Delta | L Delta^2/(pi/4) | (that - 1)/Delta | Dw/Delta | min L / tanh L at Dw | tanh L Dw^2/(pi^3/(24 sqrt3)) | (1/2 - t at max)/Delta | d ln L / d ln Delta to the next width")
    for i, r in enumerate(rows):
        L = r["L"][-1]
        tw = r["L_tanh_w"] * r["Dw"] ** 2 / (math.pi ** 3 / (24 * math.sqrt(3)))
        sl = ""
        if i + 1 < len(rows):
            n = rows[i + 1]
            sl = f"{math.log(n['L'][-1] / L) / math.log(n['Delta'] / r['Delta']):+.3f}"
        q = L * r["Delta"] ** 2 / (math.pi / 4)
        print(f"  {r['Delta']:<5g} | {q:.5f} | {(q - 1) / r['Delta']:.4f} | {r['Dw'] / r['Delta']:.5f} | {L / r['L_tanh_w']:.4f} |"
              f" {tw:.4f} | {(0.5 - (r['rpeak'] - r['R1']) / r['Delta']) / r['Delta']:.4f} | {sl}")
    print(f"  thin-wall limits for a tent g: Dw/Delta = {1 / math.sqrt(2):.5f}, min L / tanh L at Dw = 3 sqrt3 / pi^2 = {3 * math.sqrt(3) / math.pi ** 2:.5f}")
    print("\nTable 4: E_-/v of the ramped C^2 profile (rho = 1/16) and the sandwich E_-/v - L in [|E_Eul|/(2v), |E_Eul|/v]")
    print("  Delta | L (LP) | L (ramped) | ramp rel | E_-/v at 0.001 | E_-/v at 0.01 | |E_Eul|/v at 0.01 | E_-/v - L at 0.01")
    for r in rows:
        print(f"  {r['Delta']:<5g} | {r['L'][-1]:.7g} | {r['L_ramped']:.7g} | {r['L_ramped'] / r['L'][-1] - 1:+.1e} |"
              f" {r['E_over_v']['0.001']:.7g} | {r['E_over_v']['0.01']:.7g} | {r['E_eul_over_v']['0.01']:.4e} | {r['sandwich']['0.01']:.4e}")
    print("\nTable 5: shape of the minimiser, -g/max|g| = -n'/max|n'| against t = (r - R1)/Delta (linear interpolation of stored nodes)")
    ts = [0.0, 0.002, 0.01, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.97, 0.99, 1.0]
    print("  Delta | max|n'| | t at max | kink g' at R1 | kink at R2 | end-jump share | t = " + " ".join(f"{t:g}" for t in ts))
    for r in rows:
        xs = np.array([p[0] for p in r["g_nodes"]])
        gs = np.array([p[1] for p in r["g_nodes"]])
        tt = (xs - r["R1"]) / r["Delta"]
        sh = np.interp(ts, tt, -gs / r["gmax"])
        L = r["L"][-1]
        jend = math.pi / 32 * (r["R1"] ** 3 * abs(r["kink_R1"]) + r["R2"] ** 3 * abs(r["kink_R2"]))
        print(f"  {r['Delta']:<5g} | {r['gmax']:.4g} | {(r['rpeak'] - r['R1']) / r['Delta']:.4f} | {r['kink_R1']:.4g} | {r['kink_R2']:.4g} |"
              f" {jend / L:.3f} | " + " ".join(f"{v:.3f}" for v in sh))


if __name__ == "__main__":
    if MUT and MUT not in MUT_EXPECT:
        sys.exit(f"unknown mutation {MUT}")
    if args.controls:
        run_mutations()
    else:
        if args.part in ("controls", "all"):
            part_controls()
        if args.part in ("table", "all"):
            part_table()
        if args.part == "summary":
            part_summary()
    print("FAILED: " + "; ".join(FAILED) if FAILED else "all checks passed")
    sys.exit(1 if FAILED else 0)
