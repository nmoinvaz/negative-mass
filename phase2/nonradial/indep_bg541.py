"""
#541: the mini boson star background good to 1e-13.

The static star  psi = ln phi, u = psi', m, nu  (indep_star529_gen.py's ODEs, w fixed, nu(inf) = 0) is solved on [r0, R]
by multi-domain Chebyshev-Lobatto collocation, Newton with a double-precision sparse LU and a binary128 residual
(numpy longdouble is IEEE binary128 on aarch64), so the answer is the exact solution of the discrete system and the
only error left is truncation, which is spectral in the panel order p.

  * panels: P equal panels on [r0, R], p + 1 Chebyshev-Lobatto nodes each; ODE rows at every node but the first of a
    panel, continuity rows at the panel interfaces.
  * left rows: (psi, u, m, nu)(r0) = the fourth-order central series of (psi_c, nu_c) (two extra unknowns), r0 = 1e-3.
    The series error is O(r0^6); an error of the left state in u decays inward-to-outward as (r0/r)^2.
  * right rows: u(R) = -k + c1/R + c2/R^2 with the Schwarzschild tail of indep_polar501_bg.tail_coef ('true2', M = m(R)),
    nu(R) = ln(1 - 2 m(R) / R).
  * output: dense (spacing dx) node values from the barycentric collocation polynomial and exact ODE derivatives, written as
    an OwnBG file (keys x, y, yp, par) that loads unchanged through indep_polar501_bg.OwnBG.load, and so through --bgfile.

Modes:
  --mode build   solve the star and write --out
  --mode mms     planted truth: the same solver on  Y' = f(r, Y) + s(r)  with Y* analytic and s = Y*' - f(Y*), Dirichlet
                 rows from Y*; error against Y* at the nodes and at the dense nodes
  --mode rhs     the generated ODEs agree with indep_polar501_bg.rhs_psi (written independently) at random points
Mutations (--mutate=NAME), each breaks one ingredient so a check can be seen to fire:
  mms:  nosrc (source dropped)  hscale (one panel's derivative scaled by 1 + 1e-6)  bcl (left m row shifted by 1e-12)
        qrel (Q scaled by 1 + 1e-12 in the equations, not in the source)  double (residual in double)
        coarse is not a flag: run with --hp 0.5 (the 2m/r^2 term amplifies the truncation error of the first panel)
  rhs:  q (Q -> -Q in the generated side)  w (omega -> 1.0001 omega in the generated side)
"""
import argparse, json, re, sys, time, types
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

import indep_star529_gen as G
import indep_polar501_bg as bgm

LD = np.longdouble


def ld_module():
    """indep_star529_gen with its exact rationals n/m evaluated in binary128 (as written, 1/24 is a rounded double, a
    5.6e-17 relative error in m').  The file itself is not changed; the check --mode rhs compares the result with
    indep_polar501_bg.rhs_psi."""
    src = open(G.__file__).read()
    src = re.sub(r'(?<![\w.])(\d+)/(\d+)(?![\w.])', r'(_ONE*\1/\2)', src)
    ns = {'_ONE': LD(1), '__name__': 'indep_star529_gen_ld'}
    exec(compile(src, G.__file__ + ' (binary128 rationals)', 'exec'), ns)
    return types.SimpleNamespace(**ns)


GQ = ld_module()
W_PHYS = 0.853087
Q_STAR = 8 * np.pi
R0 = 1e-3


def cheb_lobatto(p):
    """Ascending Chebyshev-Lobatto nodes on [-1, 1], differentiation matrix, barycentric weights, all binary128."""
    pi = np.arccos(LD(-1))
    i = np.arange(p + 1)
    s = -np.cos(pi * i / p)
    s[0], s[-1] = LD(-1), LD(1)
    wb = (-1.0) ** i * np.where((i == 0) | (i == p), 0.5, 1.0)
    wb = wb.astype(LD)
    D = np.zeros((p + 1, p + 1), dtype=LD)
    for a in range(p + 1):
        for b in range(p + 1):
            if a != b:
                D[a, b] = (wb[b] / wb[a]) / (s[a] - s[b])
        D[a, a] = -np.sum(D[a, :][np.arange(p + 1) != a])
    return s, D, wb


def bc_arr(x, n):
    return np.broadcast_to(x, (n,))


class Core:
    """Collocation on the panels `edges` (binary128), unknowns Y at all panel nodes plus npar parameters."""

    def __init__(self, edges, p, prob, mutate=None):
        self.P = len(edges) - 1
        self.p = p
        self.n1 = p + 1
        self.prob = prob
        self.mutate = mutate
        self.edges = np.asarray(edges, dtype=LD)
        self.h = self.edges[1:] - self.edges[:-1]
        self.s, self.D, self.wb = cheb_lobatto(p)
        self.Dd = self.D.astype(float)
        self.x = (self.edges[:-1, None] + self.h[:, None] * (self.s[None, :] + 1) / 2)       # (P, p+1) binary128
        self.xd = self.x.astype(float)
        self.N = self.P * self.n1
        self.npar = prob.npar
        self.size = 4 * self.N + self.npar
        self.hfac = (2 / self.h).astype(LD)
        if mutate == 'hscale':
            self.hfac[self.P // 3] *= LD(1) + LD(1e-6)
        self.src = prob.source(self.x.ravel()).reshape(4, self.P, self.n1).transpose(1, 2, 0) if prob.has_src else None
        if mutate == 'nosrc':
            self.src = None

    def unpack(self, Z):
        return Z[:4 * self.N].reshape(self.P, self.n1, 4), Z[4 * self.N:]

    def f(self, x, Y, dbl=False):
        """f(r, Y) + s(r) at the nodes: Y (P, n1, 4), returns (P, n1, 4)."""
        out = self.prob.f(x.ravel(), Y.reshape(-1, 4).T, dbl=dbl)
        out = np.array(out).reshape(4, self.P, self.n1).transpose(1, 2, 0)
        if self.src is not None and not dbl:
            out = out + self.src
        elif self.src is not None:
            out = out + self.src.astype(float)
        return out

    def residual(self, Z, dbl=False):
        Y, par = self.unpack(Z)
        if dbl:
            Y = Y.astype(float)
            par = par.astype(float)
            D = self.Dd
            hf = self.hfac.astype(float)
            x = self.xd
        else:
            D = self.D
            hf = self.hfac
            x = self.x
        dY = hf[:, None, None] * np.einsum('ik,jka->jia', D, Y)
        F = dY - self.f(x, Y, dbl)
        F[:, 0, :] = 0
        F[1:, 0, :] = Y[1:, 0, :] - Y[:-1, -1, :]
        Fl, _, _ = self.prob.bcl(Y[0, 0], par, dbl)
        Fr, _, _ = self.prob.bcr(Y[-1, -1], par, dbl)
        F[0, 0, :] = Fl
        out = np.concatenate([F.reshape(-1), Fr])
        return out.astype(LD)

    def jacobian(self, Z):
        P, p, n1, N = self.P, self.p, self.n1, self.N
        Y, par = self.unpack(Z)
        Yd = Y.astype(float)
        pard = par.astype(float)
        Jf = self.prob.J(self.xd.ravel(), Yd.reshape(-1, 4).T)               # (4, 4, N)
        Jf = Jf.reshape(4, 4, P, n1)
        hf = self.hfac.astype(float)
        R, C, V = [], [], []
        jj, ii, kk, aa = np.meshgrid(np.arange(P), np.arange(1, n1), np.arange(n1), np.arange(4), indexing='ij')
        R.append((4 * (jj * n1 + ii) + aa).ravel())
        C.append((4 * (jj * n1 + kk) + aa).ravel())
        V.append((hf[jj] * self.Dd[ii, kk]).ravel())
        jj, ii, aa, bb = np.meshgrid(np.arange(P), np.arange(1, n1), np.arange(4), np.arange(4), indexing='ij')
        R.append((4 * (jj * n1 + ii) + aa).ravel())
        C.append((4 * (jj * n1 + ii) + bb).ravel())
        V.append((-Jf[aa, bb, jj, ii]).ravel())
        if P > 1:
            jj, aa = np.meshgrid(np.arange(1, P), np.arange(4), indexing='ij')
            R.append((4 * (jj * n1) + aa).ravel()); C.append((4 * (jj * n1) + aa).ravel()); V.append(np.ones(jj.size))
            R.append((4 * (jj * n1) + aa).ravel()); C.append((4 * ((jj - 1) * n1 + p) + aa).ravel()); V.append(-np.ones(jj.size))
        _, dYl, dPl = self.prob.bcl(Yd[0, 0], pard, True)
        a, b = np.meshgrid(np.arange(4), np.arange(4), indexing='ij')
        R.append(a.ravel()); C.append(b.ravel()); V.append(dYl.ravel())
        if self.npar:
            a, q = np.meshgrid(np.arange(4), np.arange(self.npar), indexing='ij')
            R.append(a.ravel()); C.append((4 * N + q).ravel()); V.append(dPl.ravel())
        _, dYr, dPr = self.prob.bcr(Yd[-1, -1], pard, True)
        a, b = np.meshgrid(np.arange(2), np.arange(4), indexing='ij')
        R.append((4 * N + a).ravel()); C.append((4 * (N - 1) + b).ravel()); V.append(dYr.ravel())
        if self.npar:
            a, q = np.meshgrid(np.arange(2), np.arange(self.npar), indexing='ij')
            R.append((4 * N + a).ravel()); C.append((4 * N + q).ravel()); V.append(dPr.ravel())
        return sps.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(self.size, self.size))

    def newton(self, Z, maxit=14, tol=1e-27, log=print, dbl=False):
        """Mixed Newton: binary128 residual, double LU.  Returns (Z, history)."""
        hist = []
        lu = None
        for it in range(maxit):
            F = self.residual(Z, dbl)
            nF = float(np.max(np.abs(F)))
            if lu is None or hist and hist[-1][1] > 1e-9:
                lu = spla.splu(self.jacobian(Z))
            dZ = lu.solve(F.astype(float))
            Z = Z - dZ.astype(LD)
            nd = float(np.max(np.abs(dZ)))
            hist.append((it, nF, nd))
            log(f"  newton {it}: |F| = {nF:.3e}  |dZ| = {nd:.3e}")
            if nd < tol or (dbl and nd < 1e-14):
                break
        return Z, hist

    def dense(self, Z, dx, shift=0.0):
        """Binary128 values at the dense points  a_j + h_j (m + shift)/ns_j,  m = 0..ns_j - 1 (and R when shift = 0).
        dx = (fine, far, rsw): spacing `fine` on panels starting below rsw, `far` beyond.  Points are first rounded to
        double (the stored abscissae), then evaluated at those exact values."""
        Y, _ = self.unpack(Z)
        xs, Ys = [], []
        dxf, dxl, rsw = dx
        for j in range(self.P):
            ns = int(np.ceil(float(self.h[j]) / (dxf if float(self.edges[j]) < rsw else dxl)))
            m = np.arange(ns) + LD(shift)
            xl = self.edges[j] + self.h[j] * m / ns
            xs.append(xl.astype(float))
        xd = np.concatenate(xs)
        if shift == 0:
            xd = np.append(xd, float(self.edges[-1]))
        j0 = 0
        for j in range(self.P):
            nj = len(xs[j])
            xl = xd[j0:j0 + nj].astype(LD)
            Ys.append(self._interp(j, xl, Y[j]))
            j0 += nj
        if shift == 0:
            Ys.append(Y[-1, -1][None, :])
        return xd, np.concatenate(Ys).T

    def _interp(self, j, x, Yj):
        s = 2 * (x - self.edges[j]) / self.h[j] - 1
        diff = s[:, None] - self.s[None, :]
        hit = np.abs(diff) < LD(1e-28)
        diff = np.where(hit, LD(1), diff)
        t = self.wb[None, :] / diff
        out = (t @ Yj) / np.sum(t, axis=1)[:, None]
        if hit.any():
            r, c = np.nonzero(hit)
            out[r] = Yj[c]
        return out


class Star:
    """The physical problem: generated ODEs, central series on the left, Schwarzschild tail on the right."""
    npar = 2
    has_src = False

    def __init__(self, R, w=W_PHYS, Q=Q_STAR, r0=R0, lam=0.0, mu=0.0, tail='true2'):
        self.R, self.r0 = LD(R), LD(r0)
        self.w, self.Q, self.lam, self.mu = LD(w), LD(Q), LD(lam), LD(mu)
        self.k = np.sqrt(1 - self.w * self.w)
        self.tail = tail

    def f(self, x, Y, dbl=False):
        if dbl:
            a = (x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Q), float(self.lam), float(self.mu))
        else:
            a = (x, Y[0], Y[1], Y[2], Y[3], self.w, self.Q, self.lam, self.mu)
        return [bc_arr(v, x.shape[0]) for v in (G if dbl else GQ).rhs(*a)]

    def J(self, x, Y):
        out = G.jac(x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Q), float(self.lam), float(self.mu))
        n = x.shape[0]
        return np.array([bc_arr(v, n) for v in out[:16]]).reshape(4, 4, n)

    def ser(self, pc, nc, dbl):
        r0 = float(self.r0) if dbl else self.r0
        w, Q, lam, mu = ((float(self.w), float(self.Q), float(self.lam), float(self.mu)) if dbl
                         else (self.w, self.Q, self.lam, self.mu))
        a2, m3, n2, a4, m5, n4 = (G if dbl else GQ).series(pc, nc, w, Q, lam, mu)
        return np.array([pc + a2 * r0**2 + a4 * r0**4, 2 * a2 * r0 + 4 * a4 * r0**3, m3 * r0**3 + m5 * r0**5,
                         nc + n2 * r0**2 + n4 * r0**4])

    def bcl(self, Y0, par, dbl):
        pc, nc = par
        F = Y0 - self.ser(pc, nc, dbl)
        if not dbl:
            return F, None, None
        h = 1e-30
        dP = np.zeros((4, 2))
        dP[:, 0] = -self.ser(pc + 1j * h, nc, True).imag / h
        dP[:, 1] = -self.ser(pc, nc + 1j * h, True).imag / h
        return F, np.eye(4), dP

    def bcr(self, YN, par, dbl):
        R = float(self.R) if dbl else self.R
        k = float(self.k) if dbl else self.k
        M = YN[2]
        c1, c2 = bgm.tail_coef(M, k, 0, self.tail)
        F = np.array([YN[1] + k - c1 / R - c2 / R**2, YN[3] - np.log(1 - 2 * M / R)])
        if not dbl:
            return F, None, None
        h = 1e-30
        c1h, c2h = bgm.tail_coef(M + 1j * h, k, 0, self.tail)
        dM = -(c1h.imag / h) / R - (c2h.imag / h) / R**2
        dY = np.zeros((2, 4))
        dY[0, 1] = 1.0; dY[0, 2] = dM
        dY[1, 3] = 1.0; dY[1, 2] = (2 / R) / (1 - 2 * M / R)
        return F, dY, np.zeros((2, 2))


class MMS(Star):
    """Planted truth: Y* analytic and regular at 0 (psi, nu even; u odd; m ~ r^3), s = Y*' - f(Y*)."""
    has_src = True

    def __init__(self, R, mutate=None, **kw):
        super().__init__(R, **kw)
        self.mut = mutate
        if mutate == 'qrel':
            self.Qeq = self.Q * (LD(1) + LD(1e-12))
        else:
            self.Qeq = self.Q

    def ystar(self, r):
        r = r.astype(LD)
        k = self.k
        s2 = 1 + r * r
        s = np.sqrt(s2)
        psi = -2 - k * s
        dpsi = -k * r / s
        u = r * (-k / s + LD(0.1) / s2**2)
        du = (-k / s + LD(0.1) / s2**2) + r * (k * r / s**3 - LD(0.4) * r / s2**3)
        m = LD(0.4) * r**3 / s**3
        dm = LD(1.2) * r**2 / s**5
        q = 2 * m / r
        dq = 2 * (dm / r - m / r**2)
        nu = np.log(1 - q) + LD(0.3) / s2
        dnu = -dq / (1 - q) - LD(0.6) * r / s2**2
        return np.array([psi, u, m, nu]), np.array([dpsi, du, dm, dnu])

    def f(self, x, Y, dbl=False):
        if dbl:
            a = (x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Qeq), 0.0, 0.0)
        else:
            a = (x, Y[0], Y[1], Y[2], Y[3], self.w, self.Qeq, self.lam, self.mu)
        return [bc_arr(v, x.shape[0]) for v in (G if dbl else GQ).rhs(*a)]

    def J(self, x, Y):
        out = G.jac(x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Qeq), 0.0, 0.0)
        n = x.shape[0]
        return np.array([bc_arr(v, n) for v in out[:16]]).reshape(4, 4, n)

    def source(self, x):
        Ys, dYs = self.ystar(x)
        a = (x, Ys[0], Ys[1], Ys[2], Ys[3], self.w, self.Q, self.lam, self.mu)
        fY = np.array([bc_arr(v, x.shape[0]) for v in GQ.rhs(*a)])
        return dYs - fY

    def bcl(self, Y0, par, dbl):
        pc, nc = par
        ys, _ = self.ystar(np.array([self.r0]))
        ys = ys[:, 0]
        if dbl:
            ys = ys.astype(float)
        m_sh = 1e-12 if self.mut == 'bcl' else 0
        F = np.array([Y0[0] - pc, Y0[1] - ys[1], Y0[2] - ys[2] - m_sh, Y0[3] - nc])
        if not dbl:
            return F, None, None
        dP = np.zeros((4, 2))
        dP[0, 0] = -1.0; dP[3, 1] = -1.0
        return F, np.eye(4), dP

    def bcr(self, YN, par, dbl):
        ys, _ = self.ystar(np.array([self.R]))
        ys = ys[:, 0]
        if dbl:
            ys = ys.astype(float)
        F = np.array([YN[1] - ys[1], YN[3] - ys[3]])
        if not dbl:
            return F, None, None
        dY = np.zeros((2, 4))
        dY[0, 1] = 1.0; dY[1, 3] = 1.0
        return F, dY, np.zeros((2, 2))


def edges_for(R, hp, r0=R0):
    P = int(np.ceil((R - r0) / hp))
    return LD(r0) + (LD(R) - LD(r0)) * np.arange(P + 1).astype(LD) / P


def guess_from(path, core, star, R):
    """Initial Z from an OwnBG file; beyond its end the tail psi' = u(R), m, nu continued as constants."""
    bg = bgm.OwnBG.load(path)
    xs = core.xd.ravel()
    Rb = float(bg.x[-1])
    Yg = bg.spl(np.minimum(xs, Rb)).T.copy()
    out = xs > Rb
    if out.any():
        d = xs[out] - Rb
        Yg[0, out] += Yg[1, out] * d
    Z = np.concatenate([Yg.T.reshape(-1).astype(LD), np.array([Yg[0, 0], Yg[3, 0]], dtype=LD)])
    return Z


def mode_build(a):
    star = Star(a.R)
    core = Core(edges_for(a.R, a.hp), a.p, star)
    print(f"build: R = {a.R} p = {a.p} panel width {float(core.h[0]):.6f} P = {core.P} unknowns {core.size}", flush=True)
    t0 = time.time()
    Z = guess_from(a.guess, core, star, a.R)
    Z, hist = core.newton(Z)
    print(f"  solved in {time.time() - t0:.1f} s", flush=True)
    write_bg(core, star, Z, hist, a.out, (a.dx, a.dxfar, a.rsw))
    return 0


def write_bg(core, star, Z, hist, out, dx):
    Y, par = core.unpack(Z)
    M = Y[-1, -1, 2]
    xd, Yd = core.dense(Z, dx)
    fY = np.array(star.f(xd.astype(LD), Yd))
    xm, Ym = core.dense(Z, dx, shift=0.5)
    # Hermite error against the collocation polynomial at the midpoints (diagnostic stored in the file; E2 recomputes)
    from scipy.interpolate import CubicHermiteSpline
    spl = CubicHermiteSpline(xd, Yd.astype(float).T, fY.astype(float).T)
    err = np.max(np.abs(spl(xm.astype(float)).T - Ym.astype(float)), axis=1)
    pdict = dict(w=float(star.w), Q=float(star.Q), LAM=float(star.lam), MU=float(star.mu), Mext=float(M), R=float(star.R))
    meta = dict(script='indep_bg541.py', p=core.p, P=core.P, hp=float(core.h[0]), dx=list(dx), r0=float(star.r0),
                tail=star.tail, M_binary128=str(M), pc=str(par[0]), nc=str(par[1]), newton=[list(map(float, h)) for h in hist],
                hermite_midpoint_err=[float(e) for e in err], nodes=int(xd.size))
    np.savez(out, x=xd, y=Yd.astype(float), yp=fY.astype(float), par=json.dumps(pdict), meta=json.dumps(meta))
    print(f"wrote {out}: nodes {xd.size}, M = {M}, Hermite midpoint error (psi, u, m, nu) = {err}", flush=True)


def mode_mms(a):
    core_mut = a.mutate if a.mutate in ('nosrc', 'hscale', 'bcl', 'qrel', 'double') else None
    star = MMS(a.R, mutate=core_mut)
    core = Core(edges_for(a.R, a.hp), a.p, star, mutate=core_mut)
    print(f"mms: R = {a.R} p = {a.p} P = {core.P} unknowns {core.size} mutate = {a.mutate}", flush=True)
    Ys, _ = star.ystar(core.x.ravel())
    Yn = Ys.T.reshape(core.P, core.n1, 4)
    pert = LD(1e-3) * np.sin(core.x[..., None] * np.arange(1, 5)[None, None, :] * 0.7)
    Z = np.concatenate([(Yn + pert).reshape(-1), Ys[0, :1] + LD(1e-3), Ys[3, :1] + LD(1e-3)])
    Z, hist = core.newton(Z, dbl=(a.mutate == 'double'))
    Y, par = core.unpack(Z)
    err = np.max(np.abs(Y - Yn), axis=(0, 1))
    xd, Yd = core.dense(Z, (a.dx, a.dxfar, a.rsw))
    Yst, dYst = star.ystar(xd.astype(LD))
    fY = np.array(star.f(xd.astype(LD), Yd)) + star.source(xd.astype(LD))
    from scipy.interpolate import CubicHermiteSpline
    spl = CubicHermiteSpline(xd, Yd.astype(float).T, fY.astype(float).T)
    xm = 0.5 * (xd[1:] + xd[:-1])
    Ym, _ = star.ystar(xm.astype(LD))
    errs = np.max(np.abs(spl(xm).T - Ym.astype(float)), axis=1)
    errd = np.max(np.abs(Yd - Yst), axis=1)
    e_nodes, e_dense, e_mid = float(err.max()), float(np.max(errd)), float(errs.max())
    print("MMS nodes: max |Y - Y*| per component (psi, u, m, nu) =", [f"{float(e):.2e}" for e in err])
    print("MMS dense: max |Y - Y*| per component =", [f"{float(e):.2e}" for e in errd])
    print("MMS Hermite midpoints: max |spl - Y*| per component =", [f"{float(e):.2e}" for e in errs])
    bar_n, bar_d = 1e-14, 1e-14
    ok = e_nodes <= bar_n and max(e_dense, e_mid) <= bar_d
    print(f"MMS nodes {e_nodes:.3e} (bar {bar_n:.0e}), dense {e_dense:.3e} / Hermite mid {e_mid:.3e} (bar {bar_d:.0e}), "
          f"newton last |dZ| {hist[-1][2]:.2e}")
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


def mode_rhs(a):
    """The generated ODEs against indep_polar501_bg.rhs_psi, both in binary128 (bar 1e-24 relative, floor 1e-3).
    The double-precision difference is printed for information: rhs_psi's (B - 1)/r loses digits at small r."""
    rng = np.random.default_rng(7)
    n = 2000
    r = np.exp(rng.uniform(np.log(1e-2), np.log(100.0), n))
    psi = rng.uniform(-8, -1, n)
    u = rng.uniform(-1, 0.1, n)
    m = rng.uniform(0, 0.6, n) * np.minimum(1, r**3 / 8)
    nu = rng.uniform(-1.5, 0.1, n)
    w, Q = W_PHYS, Q_STAR
    wm = 1.0001 if a.mutate == 'w' else 1.0
    Qm = -1.0 if a.mutate == 'q' else 1.0
    V, dV2 = bgm.make_V(0.0, 0.0)
    out = {}
    for tag, cast in (('double', lambda v: np.asarray(v, dtype=float)), ('binary128', lambda v: np.asarray(v, dtype=LD))):
        args = [cast(v) for v in (r, psi, u, m, nu)]
        fg = np.array([bc_arr(v, n) for v in (G if tag == 'double' else GQ).rhs(*args, cast(w * wm), cast(Q * Qm), cast(0.0), cast(0.0))])
        fr = bgm.rhs_psi(args[0], np.vstack(args[1:]), cast(w), cast(Q), V, dV2)
        scale = np.maximum(np.abs(fr), 1e-3)
        out[tag] = np.max(np.abs(fg - fr) / scale, axis=1).astype(float)
        print(f"rhs {tag}: max relative |generated - rhs_psi| per component (psi, u, m, nu) =",
              [f"{e:.2e}" for e in out[tag]])
    bar = 1e-24
    ok = out['binary128'].max() <= bar
    print(f"rhs: binary128 {out['binary128'].max():.3e} (bar {bar:.0e}); double {out['double'].max():.3e} (information)")
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--mode', required=True, choices=('build', 'mms', 'rhs'))
    ap.add_argument('--R', type=float, default=120.0)
    ap.add_argument('--p', type=int, default=16)
    ap.add_argument('--hp', type=float, default=0.25, help='panel width')
    ap.add_argument('--dx', type=float, default=5e-4, help='dense node spacing for r < --rsw')
    ap.add_argument('--dxfar', type=float, default=2e-3, help='dense node spacing for r >= --rsw')
    ap.add_argument('--rsw', type=float, default=10.0)
    ap.add_argument('--guess', default=None, help='OwnBG npz as the starting profile (build)')
    ap.add_argument('--out', default=None)
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    if a.mode == 'build':
        return mode_build(a)
    if a.mode == 'mms':
        return mode_mms(a)
    return mode_rhs(a)


if __name__ == '__main__':
    sys.exit(main())
