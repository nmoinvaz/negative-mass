"""
#501: independent frequency-domain solver for the l polar perturbations of a static boson star.

Method (shares nothing with polar_solver.py; see indep_polar501.md for the record):
  * equations: indep_polar501_derive.py -> indep_polar501_reduce.py -> indep_polar501_coef.py
    (own Palatini linearization, x = cos(theta) coordinates, scalar pair p = f a, q = f b);
  * unknowns y = (H0, H1, K, a, a1, b, b1) with y_i = r^{n_i} z_i, n = (l, l+1, l, l, l-1, l, l-1), z_i even in r;
  * global Chebyshev collocation of y' = T y on the positive half of Gauss-Lobatto nodes of [-L, L], N odd, so
    r = 0 is never a node and the regular solutions are the even ones (the constraint mode ~ r^-2 is excluded);
  * three outer conditions at r = L: Robin conditions for a and b (decaying Yukawa branch) and the outgoing Zerilli
    condition on (K, H1/s) with Z'/Z from an inward Riccati integration started from the asymptotic series at r_far;
  * the eigenvalue s: bordered Newton on M(s) z = 0.
Usage:  python indep_polar501.py --case mini|t10 --N 161 --L 40 --rfar 2000 [--s0 S] [--drop 3,5,1] [--equil] [--mutate=NAME]
Mutations (each breaks one ingredient, for the planted checks):
  qsign   Q -> -Q in the perturbation equations only        moncrief  3 lam M r -> 2 lam M r in the exterior map
  kappa   decaying -> growing Yukawa branch                  omega     omega -> 1.01 omega in the perturbation equations
  lead    Riccati start from the leading outgoing term only  ell      equations of l+1 with the l scalings and conditions
  eqcol   (with --equil) the column scaling is not undone in the Newton step
  eqrow   (with --equil) the right-hand side is not row-scaled
--equil  solve the bordered Newton system after positive row and column scalings (max |entry| = 1, rows first), and
         start from the smallest right singular vector of the scaled M. Same zeros, better conditioned. Off by default;
         the default path is unchanged.
"""
import argparse, sys, time, json
import numpy as np
import scipy.linalg as sla
from scipy.integrate import solve_ivp
import indep_polar501_coef as cf
import indep_polar501_bg as bgm

MUTATIONS = ('qsign', 'moncrief', 'kappa', 'omega', 'lead', 'ell', 'eqcol', 'eqrow')
TAILS = bgm.TAILS
TAIL_MUT = bgm.TAIL_MUT


def tail_rho(r, M, k, ell, spec, mut=None):
    """delta phi'/delta phi at r: -k + c1/r + c2/r^2 with the coefficients of indep_polar501_bg.tail_coef ('yukawa' is the
    earlier -k - 1/r)."""
    if spec == 'yukawa':
        return -k - 1.0 / r
    c1, c2 = bgm.tail_coef(M, k, ell, spec, mut)
    return -k + c1 / r + c2 / r**2


def equilibration(A):
    """(rs, cs) with B = diag(rs) A diag(cs): rows scaled to max |entry| = 1, then columns. Positive and real, so the
    phase of det A and the zeros of det A(s) are unchanged."""
    r = np.abs(A).max(axis=1); r[r == 0] = 1.0
    c = np.abs(A / r[:, None]).max(axis=0); c[c == 0] = 1.0
    return 1.0 / r, 1.0 / c


def cheb_half(N):
    """Gauss-Lobatto nodes x_j = cos(j pi / N), N odd; returns x (positive half, j = 0 .. (N-1)/2) and the
    differentiation matrix acting on even functions sampled at those nodes."""
    assert N % 2 == 1
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1); c[0] = 2; c[-1] = 2
    c = c * (-1.0) ** j
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    nh = (N + 1) // 2
    De = D[:nh, :nh] + D[:nh, N - np.arange(nh)]       # f(-x_k) = f(x_k)
    return x[:nh], De


def zerilli_series(s, M, lam, r, nmax=400):
    """g(u), u = 1/r, with Z = exp(-s r*) g and  D f u^2 g_uu + 2 D (u - 3 M u^2 + s) g_u - P g = 0,
    D = (lam + 3 M u)^2, P = 2 lam^2 (lam+1) + 6 lam^2 M u + 18 lam M^2 u^2 + 18 M^3 u^3.
    Returns (g, g_u) at u = 1/r from the optimally truncated series."""
    Dp = np.polynomial.polynomial.polypow([lam, 3 * M], 2)
    P = np.array([2 * lam**2 * (lam + 1), 6 * lam**2 * M, 18 * lam * M**2, 18 * M**3])
    f = np.array([1.0, -2 * M])
    Df = np.convolve(Dp, f)                                    # D f
    c2 = np.convolve(Df, [0, 0, 1.0])                          # D f u^2           (multiplies g_uu)
    c1 = 2 * (np.convolve(Dp, [s, 1.0, -3 * M]))               # 2 D (s + u - 3 M u^2)   (multiplies g_u)
    a = [1.0 + 0j]
    u = 1.0 / r
    terms = [1.0 + 0j]
    for n in range(0, nmax):
        # coefficient of u^n in the equation, solved for a_{n+1}
        acc = 0j
        for m in range(len(c2)):
            k = n - m + 2                                      # g_uu term  sum k(k-1) a_k u^{k-2}
            if 0 <= k <= n and k >= 2:
                acc += c2[m] * k * (k - 1) * a[k]
        for m in range(len(c1)):
            k = n - m + 1
            if 1 <= k <= n:
                acc += c1[m] * k * a[k]
        for m in range(len(P)):
            k = n - m
            if 0 <= k <= n:
                acc -= P[m] * a[k]
        lead = c1[0] * (n + 1)                                 # coefficient of a_{n+1}
        anew = -acc / lead
        a.append(anew)
        term = anew * u**(n + 1)
        if abs(term) < 1e-17 * abs(a[0]):
            break
        if n > 8 and abs(term) > abs(terms[-1]) * 1.0:
            a.pop()
            break
        terms.append(term)
    a = np.array(a)
    n = np.arange(len(a))
    g = np.sum(a * u**n)
    gu = np.sum(n[1:] * a[1:] * u**(n[1:] - 1))
    return g, gu, len(a)


def zerilli_logderiv(s, M, ell, r_m, r_far, lead=False):
    """Z'/Z (d/dr) of the outgoing Zerilli solution at r_m from the series at r_far and inward Riccati."""
    lam = (ell - 1) * (ell + 2) / 2.0
    fS = lambda r: 1 - 2 * M / r
    V = lambda r: fS(r) * (2 * lam**2 * (lam + 1) * r**3 + 6 * lam**2 * M * r**2 + 18 * lam * M**2 * r + 18 * M**3) / (
        r**3 * (lam * r + 3 * M)**2)
    if lead:
        w0 = -s / fS(r_far)
        nterm = 1
    else:
        g, gu, nterm = zerilli_series(s, M, lam, r_far)
        w0 = -s / fS(r_far) - gu / r_far**2 / g               # Z'/Z = -s/f + g'/g,  g' = -u^2 g_u
    def rhs(r, w):
        return -(2 * M / r**2) / fS(r) * w + (s * s + V(r)) / fS(r)**2 - w * w
    sol = solve_ivp(rhs, [r_far, r_m], [complex(w0)], method='DOP853', rtol=1e-13, atol=1e-18)
    return sol.y[0, -1], nterm


class Problem:
    def __init__(self, bg, ell=2, N=161, L=40.0, rfar=2000.0, mutate=None, drop=(3, 5, 1), tail='yukawa', tmut=None):
        self.bg, self.ell, self.N, self.L, self.rfar = bg, ell, N, L, rfar
        assert tail in TAILS and tmut in (None,) + TAIL_MUT
        self.tail, self.tmut = tail, tmut
        self.mut = mutate
        self.drop = drop
        x, self.D = cheb_half(N)
        self.nh = len(x)
        self.r = L * x
        self.D = self.D / L
        par = bg.par
        self.w, self.Q, self.LAM, self.MU, self.M = par['w'], par['Q'], par['LAM'], par['MU'], par['Mext']
        self.A, self.B, self.u, self.F2 = bg.arrays(self.r)
        self.LL = ell * (ell + 1.0)
        self.nexp = np.array([ell, ell + 1, ell, ell, ell - 1, ell, ell - 1], dtype=float)
        if mutate == 'ell':
            self.LL = (ell + 1) * (ell + 2.0)
        self.Qp = -self.Q if mutate == 'qsign' else self.Q
        self.wp = 1.01 * self.w if mutate == 'omega' else self.w
        # background at the boundary node (r = L is node 0)
        self.uL = self.u[0]
        rr = self.r
        self.pw = rr[:, None, None] ** (self.nexp[None, None, :] - self.nexp[None, :, None])   # r^{n_m - n_i}

    def assemble(self, s):
        nh, r = self.nh, self.r
        T, c = cf.coef(r, self.A, self.B, self.u, self.F2, s, self.wp, self.Qp, self.LL, self.LAM, self.MU)
        T = T * self.pw
        M = np.zeros((7 * nh, 7 * nh), dtype=complex)
        idx = np.arange(nh)
        for i in range(7):
            M[i * nh:(i + 1) * nh, i * nh:(i + 1) * nh] += self.D + np.diag(self.nexp[i] / r)
            for m in range(7):
                M[i * nh + idx, m * nh + idx] -= T[:, i, m]
        self.c_last = c
        # boundary rows at r = L (node 0)
        L, ell = self.L, self.ell
        kp = np.sqrt(1 - (self.wp + 1j * s)**2 + 0j); kq = np.sqrt(1 - (self.wp - 1j * s)**2 + 0j)
        if kp.real < 0: kp = -kp
        if kq.real < 0: kq = -kq
        if self.mut == 'kappa':
            kp, kq = -kp, -kq
        if self.tail == 'yukawa':
            rho_p = -kp - 1.0 / L; rho_q = -kq - 1.0 / L
        else:
            rho_p = tail_rho(L, self.M, kp, ell, self.tail, self.tmut)
            rho_q = tail_rho(L, self.M, kq, ell, self.tail, self.tmut)
        n = self.nexp
        # a1 + u a - rho a = 0   (y = L^n z)
        def put(row_comp, coefs):
            row = row_comp * nh                                 # node 0 of component row_comp
            M[row, :] = 0
            for comp, val in coefs.items():
                M[row, comp * nh + 0] = val
        d0, d1, d2 = self.drop
        put(d0, {4: L**n[4], 3: (self.uL - rho_p) * L**n[3]})
        put(d1, {6: L**n[6], 5: (self.uL - rho_q) * L**n[5]})
        # outgoing Zerilli:  K (beta + L R) - (H1/s)(alpha + f R) = 0
        lam = (ell - 1) * (ell + 2) / 2.0
        Mx = self.M
        R, nt = zerilli_logderiv(s, Mx, ell, L, self.rfar, lead=(self.mut == 'lead'))
        self.last_nterm = nt
        c3 = 2 if self.mut == 'moncrief' else 3
        alpha = (lam * (lam + 1) * L**2 + c3 * lam * Mx * L + 6 * Mx**2) / (L**2 * (lam * L + 3 * Mx))
        beta = (lam * L**2 - 3 * lam * Mx * L - 3 * Mx**2) / ((L - 2 * Mx) * (lam * L + 3 * Mx))
        fS = 1 - 2 * Mx / L
        put(d2, {2: (beta + L * R) * L**n[2], 1: -(alpha + fS * R) / s * L**n[1]})
        return M

    def solve(self, s0, tol=1e-9, maxit=30, verbose=True, equil=False):
        s = complex(s0)
        nh = self.nh
        rng = np.random.default_rng(1)
        cvec = rng.normal(size=7 * nh) + 1j * rng.normal(size=7 * nh)
        M = self.assemble(s)
        # initial vector: smallest right singular vector
        if equil:
            rs, cs = equilibration(M)
            _, sv, Vh = sla.svd((rs[:, None] * M) * cs[None, :])
            z = cs * Vh[-1].conj()                              # M (cs y) = 0 for the null vector y of the scaled M
        else:
            _, sv, Vh = sla.svd(M)
            z = Vh[-1].conj()
        z = z / (cvec.conj() @ z)
        hist = []
        for it in range(maxit):
            h = 1e-6 * max(abs(s), 1e-3)
            Mp = (self.assemble(s + h) - self.assemble(s - h)) / (2 * h)
            M = self.assemble(s)
            big = np.zeros((7 * nh + 1, 7 * nh + 1), dtype=complex)
            big[:7 * nh, :7 * nh] = M
            big[:7 * nh, 7 * nh] = Mp @ z
            big[7 * nh, :7 * nh] = cvec.conj()
            rhs = np.zeros(7 * nh + 1, dtype=complex)
            rhs[:7 * nh] = -(M @ z)
            rhs[7 * nh] = 1 - cvec.conj() @ z
            if equil:
                rs, cs = equilibration(big)
                rr = rhs if self.mut == 'eqrow' else rs * rhs
                dz = sla.solve((rs[:, None] * big) * cs[None, :], rr)
                if self.mut != 'eqcol':
                    dz = cs * dz
            else:
                dz = sla.solve(big, rhs)
            z = z + dz[:7 * nh]; s = s + dz[7 * nh]
            hist.append(s)
            if verbose:
                print(f"  it {it}: s = {s.real:.12e} {s.imag:+.12e}i  |ds| = {abs(dz[7 * nh]):.2e}", flush=True)
            if abs(dz[7 * nh]) < tol:
                break
        self.z = z
        return s, z, hist

    def constraint_residual(self, s, z):
        """max over nodes of |c . y| / (|c| |y|), y_i = r^n_i z_i (the constraint C = 0 is not imposed)."""
        nh = self.nh
        Z = z.reshape(7, nh)
        y = (self.r[None, :] ** self.nexp[:, None]) * Z
        T, c = cf.coef(self.r, self.A, self.B, self.u, self.F2, s, self.wp, self.Qp, self.LL, self.LAM, self.MU)
        num = np.abs(np.einsum('ji,ij->j', c, y))
        den = np.linalg.norm(c, axis=1) * np.linalg.norm(y, axis=0)
        return float(np.max(num / den))


def load_bg(case, **kw):
    if case == 'mini':
        import os
        path = os.environ.get('I501_MINIBS', 'indep_polar501_minibs.npz')
        if os.path.exists(path):
            return bgm.OwnBG.load(path)
        bg = bgm.own_star(0.853087, 8 * np.pi, 0.0, 0.0, R=kw.get('R', 60.0))
        bg.save(path)
        return bg
    if case == 't10':
        import os
        snap = os.environ.get('I501_SNAP', '~/Source/negative-mass-raw/I6-mac/stars/snap/star_a1.3000.npz')
        return bgm.SnapBG(os.path.expanduser(snap))
    raise ValueError(case)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--N', type=int, default=161)
    ap.add_argument('--L', type=float, default=40.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--ell', type=int, default=2)
    ap.add_argument('--s0', type=complex, default=None, help='default: -5.36e-5+0.11952j (mini), 9.92681e-5+0.0190681j (t10)')
    ap.add_argument('--mutate', default=None, choices=MUTATIONS)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--tail', default='yukawa', choices=TAILS, help='outer condition of the scalar pair')
    ap.add_argument('--tmut', default=None, choices=TAIL_MUT, help='mutation of the tail form')
    ap.add_argument('--equil', action='store_true', help='bordered Newton system after row and column scaling')
    a = ap.parse_args()
    bg = load_bg(a.case)
    drop = tuple(int(v) for v in a.drop.split(','))
    P = Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=a.mutate, drop=drop, tail=a.tail, tmut=a.tmut)
    s0 = a.s0 if a.s0 is not None else {'mini': -5.36e-5 + 0.11952j, 't10': 9.92681e-5 + 0.0190681j}[a.case]
    t0 = time.time()
    s, z, hist = P.solve(s0, equil=a.equil)
    print(f"RESULT case={a.case} N={a.N} L={a.L} rfar={a.rfar} mutate={a.mutate}{' equil=True' if a.equil else ''}"
          f"{'' if a.tail == 'yukawa' and a.tmut is None else f' tail={a.tail} tmut={a.tmut}'}: "
          f"s = {s.real:.12e} {s.imag:+.12e}i "
          f"constraint residual {P.constraint_residual(s, z):.2e}  [{time.time() - t0:.1f}s]")


if __name__ == '__main__':
    main()
