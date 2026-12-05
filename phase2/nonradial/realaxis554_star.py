"""
#554: real-frequency scattering of l-pole gravitational waves off the compact phantom star.

s = i sigma with sigma real and |omega -+ sigma| < 1, so the scalar pair (a, b) decays and the gravitational wave is a
standing wave outside the star.  The perturbation system y' = T y of #501 (indep_polar501_coef.py, shared unchanged)
is integrated by shooting, not collocation, and no determinant is formed:

  * interior: the three regular solutions (even z, y_i = r^n_i z_i) from the leading Frobenius matrix at r00, outward;
  * exterior: two scalar columns (decaying Robin start) and two gravitational-wave columns (Zerilli Z_c = Re Z_out,
    Z_s = -Im Z_out, written here), from r_far inward with a Gram-Schmidt step per panel (scalars first, so the wave
    columns stay clean); the 2x2 wave block of the accumulated R gives the coefficients at r_far;
  * the 7x7 match at r_m has rank 6; its null vector gives (A_in, A_out) and S = A_out / A_in.
  * panel propagators: Gauss-Legendre collocation (implicit Runge-Kutta, order 2 m) of the linear system, one batched
    solve per sigma.
With w1 = H1 / i the system is real for real sigma; the real null vector gives A_in = (c_c - i c_s) / 2,
A_out = (c_c + i c_s) / 2, so |S| = 1 holds by construction of the real structure and is checked as a property of the
numbers (realaxis554_check.py), not of the algebra: the check is that the wave columns really solve the system.
Time dependence e^{+i sigma t}; Z_out ~ exp(-i sigma r*), r* = r + 2 M ln(r - 2 M).  Delay = -d arg S / d sigma.
Mutations (mut=): qsign moncrief omega ell kappa swap noreal bgshift outgoing.
"""
import numpy as np
import indep_polar501_bg as bgm
import indep_polar501_coef as cf

MUTS = ('qsign', 'moncrief', 'omega', 'ell', 'kappa', 'swap', 'noreal', 'bgshift', 'outgoing')


def gauss_tables(m):
    x, w = np.polynomial.legendre.leggauss(m)
    x = (x + 1) / 2
    w = w / 2
    A = np.zeros((m, m))
    for k in range(m):
        others = np.delete(x, k)
        p = np.polynomial.polynomial.polyfromroots(others)
        p = p / np.polynomial.polynomial.polyval(x[k], p)
        ip = np.polynomial.polynomial.polyint(p)
        A[:, k] = np.polynomial.polynomial.polyval(x, ip)
    return x, w, A


def propagators(Tn, h, gx, gw, GA):
    """Tn (P, m, d, d) at the Gauss nodes of each panel, h (P,) signed widths: forward propagators (P, d, d).
    Stage values Y_j = y_a + h sum_k A_jk T_k Y_k;  y_b = y_a + h sum_j b_j T_j Y_j."""
    P, m, d, _ = Tn.shape
    ii = np.arange(d)
    # (j, a, k, c) block = delta - h A_jk T_k[a, c]  (the stage derivative is T at stage k)
    big = np.zeros((P, m, d, m, d))
    for j in range(m):
        big[:, j, ii, j, ii] += 1.0
    big -= h[:, None, None, None, None] * np.einsum('jk,pkac->pjakc', GA, Tn)
    rhs = np.zeros((P, m, d, d))
    for j in range(m):
        rhs[:, j, ii, ii] = 1.0
    W = np.linalg.solve(big.reshape(P, m * d, m * d), rhs.reshape(P, m * d, d)).reshape(P, m, d, d)
    TW = np.einsum('pjab,pjbc->pjac', Tn, W)
    return np.eye(d)[None] + h[:, None, None] * np.einsum('j,pjac->pac', gw, TW)


class Star:
    def __init__(self, path, ell=3, m=8, mut=None, r00=2e-3, hint=0.25, hext=0.5, rfar=110.0, rm=None, rref=None):
        assert mut in (None,) + MUTS
        self.mut = mut
        self.bg = bgm.SnapBG(path)
        P = self.bg.par
        self.w, self.Q, self.LAM, self.MU, self.M, self.R = P['w'], P['Q'], P['LAM'], P['MU'], P['Mext'], P['R']
        self.ell = ell
        self.LL = (ell + 1) * (ell + 2.0) if mut == 'ell' else ell * (ell + 1.0)
        self.nexp = np.array([ell, ell + 1, ell, ell, ell - 1, ell, ell - 1], dtype=float)
        self.k0 = np.sqrt(1.0 - self.w**2)
        self.m = m
        self.gx, self.gw, self.GA = gauss_tables(m)
        self.r00, self.hint, self.hext, self.rfar = r00, hint, hext, rfar
        # edge of the star: first r where the log-derivative of the background scalar passes -0.4
        rr = np.linspace(1.0, self.R, 4000)
        u = self.bg.arrays(rr)[2]
        self.r_edge = float(rr[np.argmax(u < -0.4)])
        self.rm = self.r_edge + 3.0 if rm is None else rm
        self.rref = 0.5 * self.r_edge if rref is None else rref
        # residue references: the main radius first, then three more (README, E3 profile cross-check)
        self.rrefs = [self.rref] + [f * self.r_edge for f in (0.25, 0.75, 1.0)]
        self.uR = float(self.bg.arrays(np.array([self.R]))[2][0])
        c1, c2 = bgm.tail_coef(self.M, self.k0, 0, 'true2')
        self._tail0 = lambda r: -self.k0 + c1 / r + c2 / r**2
        self._edges_int = self._mesh_int()
        self._edges_ext = self._mesh_ext()
        self._bgcache = {}
        self.Qp = -self.Q if mut == 'qsign' else self.Q
        self.wp = 1.01 * self.w if mut == 'omega' else self.w
        self.Fct = np.ones((7, 7), dtype=complex)
        self.Fct[1, :] = -1j
        self.Fct[:, 1] = 1j
        self.Fct[1, 1] = 1.0

    # ---- background (analytic Schwarzschild beyond the snapshot; F2 = 0 there)
    def bgx(self, r):
        r = np.asarray(r, float)
        inn = r <= self.R
        A = np.empty_like(r); B = np.empty_like(r); u = np.empty_like(r); F2 = np.zeros_like(r)
        if inn.any():
            a, b, uu, f2 = self.bg.arrays(r[inn])
            A[inn], B[inn], u[inn], F2[inn] = a, b, uu, f2
        if (~inn).any():
            ro = r[~inn]
            A[~inn] = 1.0 - 2.0 * self.M / ro
            B[~inn] = 1.0 / A[~inn]
            u[~inn] = self.uR + self._tail0(ro) - self._tail0(self.R)
        if self.mut == 'bgshift':
            u = u + 1e-3 * (r > self.rm)
        return A, B, u, F2

    def _mesh_int(self):
        e = [self.r00]
        while 0.5 * e[-1] < self.hint:
            e.append(e[-1] * 1.5)
        n = int(np.ceil((self.rm - e[-1]) / self.hint))
        return np.concatenate([e[:-1], np.linspace(e[-1], self.rm, n + 1)])

    def _mesh_ext(self):
        n = int(np.ceil((self.rfar - self.rm) / self.hext))
        return np.linspace(self.rm, self.rfar, n + 1)

    # ---- system matrices on panels
    def _T(self, sigma, edges):
        h = np.diff(edges)
        r = edges[:-1, None] + h[:, None] * self.gx[None, :]
        A, B, u, F2 = self.bgx(r.ravel())
        T, c = cf.coef(r.ravel(), A, B, u, F2, 1j * sigma, self.wp, self.Qp, self.LL, self.LAM, self.MU)
        if self.mut != 'noreal':
            T = T * self.Fct[None]
        im = self.last_im = np.abs(T.imag).max() / max(np.abs(T.real).max(), 1e-300)
        if im > 1e-12:
            raise RuntimeError(f'reality structure broken: max|Im T| / max|Re T| = {im:.2e}')
        T = T.real
        return T.reshape(len(h), self.m, 7, 7), h

    def _prop(self, sigma, edges):
        Tn, h = self._T(sigma, edges)
        return propagators(Tn, h, self.gx, self.gw, self.GA)

    def _cvec(self, r, sigma):
        A, B, u, F2 = self.bgx(np.atleast_1d(r))
        T, c = cf.coef(np.atleast_1d(r), A, B, u, F2, 1j * sigma, self.wp, self.Qp, self.LL, self.LAM, self.MU)
        c = c * self.Fct[1, 0] ** 0
        cc = c.copy()
        cc[..., 1] = c[..., 1] * 1j          # c . y = c_1 (i w1) + ...
        return cc

    # ---- regular solutions at the origin
    def regular_start(self, sigma):
        r = self.r00
        A, B, u, F2 = self.bgx(np.array([r]))
        T, c = cf.coef(np.array([r]), A, B, u, F2, 1j * sigma, self.wp, self.Qp, self.LL, self.LAM, self.MU)
        T = (T * self.Fct[None])[0]
        c = c[0].copy(); c[1] *= 1j
        n = self.nexp
        pw = r ** (n[None, :] - n[:, None])
        Mz = r * (T * pw) - np.diag(n)
        cz = (c * r ** n)
        cz = cz / np.abs(cz).max()
        stack = np.vstack([Mz.real, cz.real[None, :]])
        U, sv, Vt = np.linalg.svd(stack)
        z0 = Vt[-3:].T                      # (7, 3): the three smallest singular directions
        self.reg_sv = sv
        y0 = (r ** n)[:, None] * z0
        return y0

    # ---- Zerilli exterior
    def zerilli_out(self, sigma, r_target):
        """(Z_c, Z_s) and their r-derivatives at r_target for Z_out = Z_c - i Z_s ~ exp(-i sigma r*)(1 + ...)."""
        M, lam = self.M, (self.ell - 1) * (self.ell + 2) / 2.0
        s = (-1j if self.mut == 'outgoing' else 1j) * sigma
        rZ = max(1500.0, 90.0 / sigma)
        g, gu = self._series(s, M, lam, rZ)
        f = 1 - 2 * M / rZ
        rs = rZ + 2 * M * np.log(rZ - 2 * M)
        ph = np.exp(-s * rs)
        Z = ph * g
        Zp = ph * (-(gu) / rZ**2 - s / f * g)
        # integrate (Z, Z') inward on panels of width <= 2 with the same Gauss scheme (real 2x2, two solutions)
        n = int(np.ceil((rZ - r_target) / 2.0))
        edges = np.linspace(r_target, rZ, n + 1)
        h = np.diff(edges)
        r = edges[:-1, None] + h[:, None] * self.gx[None, :]
        Vv = self._V(r, M, lam)
        f = 1 - 2 * M / r
        # f (f Z')' = (s^2 + V) Z  ->  Z'' = [(s^2 + V) / f - f' Z'] / f , s^2 = -sigma^2
        T = np.zeros(r.shape + (2, 2))
        T[..., 0, 1] = 1.0
        T[..., 1, 0] = (-sigma**2 + Vv) / f**2
        T[..., 1, 1] = -(2 * M / r**2) / f
        Phi = propagators(T, h, self.gx, self.gw, self.GA)
        Y = np.array([[Z.real, Z.imag], [Zp.real, Zp.imag]])      # columns: real and imaginary parts
        for k in range(len(h) - 1, -1, -1):
            Y = np.linalg.solve(Phi[k], Y)
        Zc, Zs = Y[0, 0], -Y[0, 1]
        Zcp, Zsp = Y[1, 0], -Y[1, 1]
        return (Zc, Zcp), (Zs, Zsp)

    @staticmethod
    def _V(r, M, lam):
        f = 1 - 2 * M / r
        return f * (2 * lam**2 * (lam + 1) * r**3 + 6 * lam**2 * M * r**2 + 18 * lam * M**2 * r + 18 * M**3) / (
            r**3 * (lam * r + 3 * M) ** 2)

    @staticmethod
    def _series(s, M, lam, r, nmax=200):
        """g(u), g_u(u) at u = 1/r:  D f u^2 g_uu + 2 D (s + u - 3 M u^2) g_u - 2 N g = 0,  D = (lam + 3 M u)^2,
        N = lam^2 (lam + 1) + 3 lam^2 M u + 9 lam M^2 u^2 + 9 M^3 u^3 (from f g'' + (f' - 2 s) g' - (V / f) g = 0)."""
        P = np.polynomial.polynomial
        D = P.polypow([lam, 3 * M], 2)
        c2 = np.concatenate([[0, 0], P.polymul(D, [1.0, -2 * M])])
        c1 = 2 * P.polymul(D, [s, 1.0, -3 * M])
        Pn = 2 * np.array([lam**2 * (lam + 1), 3 * lam**2 * M, 9 * lam * M**2, 9 * M**3])
        a = [1.0 + 0j]
        u = 1.0 / r
        last = 1.0
        for n in range(nmax):
            acc = 0j
            for m_, cm in enumerate(c2):
                k = n - m_ + 2
                if 2 <= k <= n:
                    acc += cm * k * (k - 1) * a[k]
            for m_, cm in enumerate(c1):
                k = n - m_ + 1
                if 1 <= k <= n:
                    acc += cm * k * a[k]
            for m_, cm in enumerate(Pn):
                k = n - m_
                if 0 <= k <= n:
                    acc -= cm * a[k]
            a.append(-acc / (c1[0] * (n + 1)))
            term = abs(a[-1]) * u ** (n + 1)
            if term < 1e-18 or (n > 10 and term > last):
                if term > last:
                    a.pop()
                break
            last = term
        a = np.array(a)
        k = np.arange(len(a))
        return np.sum(a * u**k), np.sum(k[1:] * a[1:] * u ** (k[1:] - 1))

    def gw_vector(self, sigma, r, Z, Zp):
        """y = (H0, w1 = H1 / i, K, 0, 0, 0, 0) of a vacuum wave Z, Z' at r; H0 from the constraint."""
        M, lam = self.M, (self.ell - 1) * (self.ell + 2) / 2.0
        c3 = 2 if self.mut == 'moncrief' else 3
        f = 1 - 2 * M / r
        al = (lam * (lam + 1) * r**2 + c3 * lam * M * r + 6 * M**2) / (r**2 * (lam * r + 3 * M))
        be = (lam * r**2 - 3 * lam * M * r - 3 * M**2) / ((r - 2 * M) * (lam * r + 3 * M))
        K = al * Z + f * Zp
        w1 = sigma * (be * Z + r * Zp)
        c = self._cvec(r, sigma)[0]
        c = c.real if self.mut != 'noreal' else c
        H0 = -(c[1] * w1 + c[2] * K) / c[0]
        return np.array([H0, w1, K, 0.0, 0.0, 0.0, 0.0])

    # ---- scattering
    def scatter(self, sigma, rm=None, rfar=None, full=False):
        if rm is not None or rfar is not None:
            self.rm = self.rm if rm is None else rm
            self.rfar = self.rfar if rfar is None else rfar
            self._edges_int, self._edges_ext = self._mesh_int(), self._mesh_ext()
        ell, w = self.ell, self.w
        # interior: three regular solutions, orthonormalised per panel (growth e^(1.8 r) collapses the columns otherwise)
        Y, _ = np.linalg.qr(self.regular_start(sigma))
        Pint = self._prop(sigma, self._edges_int)
        r_edges = self._edges_int
        k_of = {}
        for i, rr_ in enumerate(self.rrefs):
            k_of.setdefault(min(int(np.searchsorted(r_edges, rr_)), len(Pint)), []).append(i)
        saved = [None] * len(self.rrefs)
        for k in range(len(Pint)):
            for i in k_of.get(k, ()):
                saved[i] = [Y.copy(), np.eye(3), r_edges[k]]
            Y, Rk = np.linalg.qr(Pint[k] @ Y)
            for s_ in saved:
                if s_ is not None:
                    s_[1] = Rk @ s_[1]
        Yint = Y
        for i in k_of.get(len(Pint), ()):
            saved[i] = [Y.copy(), np.eye(3), r_edges[-1]]
        # exterior columns at rfar
        rf = self.rfar
        (Zc, Zcp), (Zs, Zsp) = self.zerilli_out(sigma, rf)
        gc = self.gw_vector(sigma, rf, Zc, Zcp)
        gs = self.gw_vector(sigma, rf, Zs, Zsp)
        kp = np.sqrt(1 - (w - sigma) ** 2)
        kq = np.sqrt(1 - (w + sigma) ** 2)
        if self.mut == 'kappa':
            kp, kq = -kp, -kq
        A, B, u, F2 = self.bgx(np.array([rf]))
        u = u[0]
        c1p, c2p = bgm.tail_coef(self.M, kp, ell, 'true2')
        c1q, c2q = bgm.tail_coef(self.M, kq, ell, 'true2')
        rho_p = -kp + c1p / rf + c2p / rf**2
        rho_q = -kq + c1q / rf + c2q / rf**2
        sa = np.zeros(7); sa[3] = 1.0; sa[4] = rho_p - u
        sb = np.zeros(7); sb[5] = 1.0; sb[6] = rho_q - u
        gnorm = np.linalg.norm(np.stack([gc, gs], axis=1), axis=0)
        sc = np.array([np.linalg.norm(sb), np.linalg.norm(sa), gnorm[0], gnorm[1]])
        Yx = np.stack([sb, sa, gc, gs], axis=1) / sc
        Pext = self._prop(sigma, self._edges_ext)
        Rgg = np.eye(2)
        for k in range(len(Pext) - 1, -1, -1):
            Yx = np.linalg.solve(Pext[k], Yx)
            Q, R = np.linalg.qr(Yx)
            Yx = Q
            Rgg = R[2:, 2:] @ Rgg
        # match at rm
        Mx = np.hstack([Yint, Yx])
        rs = np.abs(Mx).max(axis=1)
        U, sv, Vt = np.linalg.svd(Mx / rs[:, None])
        nvec = Vt[-1]
        c_int = nvec[:3]
        c_q = nvec[3:]
        c_wave = np.linalg.solve(Rgg, c_q[2:]) / sc[2:]          # coefficients of (gc, gs) normalised unit vectors
        # c_wave multiplies the unnormalised wave columns: Zc, Zs coefficients
        cc, cs_ = c_wave
        if self.mut == 'swap':
            cs_ = -cs_
        Win = cc - 1j * cs_
        Wout = cc + 1j * cs_
        S = Wout / Win
        yrefs = [Qr @ np.linalg.solve(Rp, c_int) for Qr, Rp, _ in saved]
        yref = yrefs[0]
        out = dict(S=S, Win=Win, a_ref=yref[3] / (0.5 * Win), b_ref=yref[5] / (0.5 * Win),
                   a_refs=[y[3] / (0.5 * Win) for y in yrefs], gap=sv[-2] / sv[0], null=sv[-1] / sv[0], r_ref=saved[0][2])
        if full:
            out.update(sv=sv, c_int=c_int, c_wave=c_wave, yref=yref, Yint=Yint, Yx=Yx)
        return out
