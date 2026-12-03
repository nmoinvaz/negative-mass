"""Static sextic boson star by global collocation (own solver).

Unknowns: Y_i = (psi, u, m, nu) on a graded mesh r_i = r(s_i), s_i uniform, plus omega.  The system is the one
derived in indep_star529_eqs.py (generated module indep_star529_gen.py).  The trapezoid rule in s has an error
expansion in even powers of ds, so halving ds and extrapolating (Richardson) gives orders 4 and 6.  Newton uses
the analytic block Jacobian and a sparse LU.

Closures: mode 'alpha' fixes nu(r0) = 2 ln alpha_c and leaves omega free; mode 'omega' fixes omega and leaves
nu(r0) free.  Left boundary data: bc 'series1' is u0 = r0 c/3, m0 = Q rho_c r0^3/6 from the state at r0 (the
leading central series); 'series2' ties the state at r0 to the fourth-order central series with unknown
(psi_c, nu_c).  Right boundary: u = -k - 1/R (tail 'yukawa'), nu = ln(1 - 2m/R), k = sqrt(1 - omega^2).  The tails
'true1' and 'true2' use the Schwarzschild expansion u = -k + c1/R (+ c2/R^2) with M = m(R) (see tail_u).
"""
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from scipy.special import erf

import indep_star529_gen as G

LAM0, MU0 = 10240.0, 10240.0**2 / 4.8
Q_PHANTOM = -8 * np.pi
TAILS = ('yukawa', 'true1', 'true2')
TAIL_MUT = ('msign', 'nok')


def tail_u(spec, R, M, w, mut=None):
    """Value of u = psi' at the outer node for the scalar of frequency w and l = 0 on Schwarzschild of mass M.

    u = -k + c1/R + c2/R^2 + ..., k = sqrt(1 - w^2), c1 = -(2 M k^2 - M + k)/k, c2 = -(8 M^2 k^4 - 4 M^2 k^2 - M^2 +
    M k)/(2 k^3).  'yukawa' is u = -k - 1/R.  Mutations: msign takes M -> -M, nok drops the 1/k of the M term in c1.
    Safe for complex M, w (the Jacobian rows use the complex step).
    """
    k = np.sqrt(1 - w * w)
    if spec == 'yukawa':
        return -k - 1.0 / R
    Ms = -M if mut == 'msign' else M
    c1 = -(1.0 + Ms * (2 * k * k - 1) / (1.0 if mut == 'nok' else k))
    u = -k + c1 / R
    if spec == 'true2':
        c2 = -(8 * Ms**2 * k**4 - 4 * Ms**2 * k**2 - Ms**2 + Ms * k) / (2 * k**3)
        u = u + c2 / R**2
    return u


def params(eps=-1, mutate=None, lam=LAM0, mu=MU0, scale=1.0):
    """Model constants.

    Mutations: bgq flips Q, bglam sets lam = 0, qeps and lameps perturb by 1e-6 relative, scale_q uses the wrong
    power of the scale factor.  Scaling phi -> c phi maps (Q, lam, mu) to (Q / c^2, lam / c^2, mu / c^4).
    """
    Q = 8 * np.pi * eps
    if mutate == 'bgq':
        Q = -Q
    if mutate == 'bglam':
        lam = 0.0
    if mutate == 'qeps':
        Q *= 1 + 1e-6
    if mutate == 'lameps':
        lam *= 1 + 1e-6
    Q /= scale**1 if mutate == 'scale_q' else scale**2
    return dict(Q=Q, lam=lam / scale**2, mu=mu / scale**4)


class Mesh:
    """r(s) from dr/ds = w(r), 1/w = 1/(q r) + 1/hb + (1/hw) exp(-((r - rw)/sig)^2/2); uniform s with N cells."""

    def __init__(self, N, r0=1e-3, R=72.0, rw=40.0, sig=6.0, q=1.0, hb=1.0, hw=0.2):
        self.N, self.r0, self.R, self.rw, self.sig, self.q, self.hb, self.hw = N, r0, R, rw, sig, q, hb, hw
        s0 = self.s_of(np.array([r0]))[0]
        sR = self.s_of(np.array([R]))[0]
        self.S = sR - s0
        self.ds = self.S / N
        s = s0 + self.ds * np.arange(N + 1)
        # vectorized bisection on the monotone map s(r), then Newton polish
        lo = np.full(N + 1, r0)
        hi = np.full(N + 1, R)
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            below = self.s_of(mid) < s
            lo = np.where(below, mid, lo)
            hi = np.where(below, hi, mid)
        x = 0.5 * (lo + hi)
        for _ in range(3):
            x = x - (self.s_of(x) - s) / self.winv(x)
        x[0], x[-1] = r0, R
        self.r = x
        self.wgt = 1.0 / self.winv(x)

    def winv(self, r):
        return 1 / (self.q * r) + 1 / self.hb + np.exp(-0.5 * ((r - self.rw) / self.sig) ** 2) / self.hw

    def s_of(self, r):
        c = self.sig * np.sqrt(np.pi / 2) / self.hw
        e = erf((r - self.rw) / (self.sig * np.sqrt(2)))
        return np.log(r / self.r0) / self.q + (r - self.r0) / self.hb + c * e


def left_series1(ps0, nu0, w, p):
    """Leading central series at r0 from the state there: returns (u0, m0) targets and derivatives."""
    z = np.exp(2 * ps0)
    A = np.exp(nu0)
    V = z / 2 - p['lam'] * z**2 / 4 + p['mu'] * z**3 / 6
    dV2 = 1 - p['lam'] * z + p['mu'] * z**2
    c = dV2 - w**2 / A
    rho = 0.5 * w**2 * z / A + V
    return c, rho


class Problem:
    def __init__(self, mesh, par, mode='alpha', target=1.1, bc='series1', fix_nu_at=None, tail='yukawa', tmut=None):
        self.m, self.p, self.mode, self.target, self.bc = mesh, par, mode, target, bc
        assert tail in TAILS and tmut in (None,) + TAIL_MUT
        self.tail, self.tmut = tail, tmut
        self.n = mesh.N + 1
        self.nY = 4 * self.n
        self.iw = self.nY
        self.nex = 3 if bc == 'series2' else 1
        self.size = self.nY + self.nex
        self.ipc = self.nY + 1
        self.inc = self.nY + 2

    def split(self, Z):
        return Z[:self.nY].reshape(self.n, 4).T, Z[self.iw]

    def ode(self, Y, w):
        m, p = self.m, self.p
        a = (m.r, Y[0], Y[1], Y[2], Y[3], w, p['Q'], p['lam'], p['mu'])
        f = np.array([np.broadcast_to(x, (self.n,)) for x in G.rhs(*a)])
        J = np.array([np.broadcast_to(x, (self.n,)) for x in G.jac(*a)])
        return f, J[:16].reshape(4, 4, self.n), J[16:]

    def residual_jac(self, Z, jac=True):
        m, p, n = self.m, self.p, self.n
        Y, w = self.split(Z)
        f, Jy, Jw = self.ode(Y, w)
        h = 0.5 * m.ds
        gf = f * m.wgt                       # (4, n)
        F = np.empty(self.size)
        Fb = Y[:, 1:] - Y[:, :-1] - h * (gf[:, 1:] + gf[:, :-1])
        F[:4 * (n - 1)] = Fb.T.reshape(-1)   # equation (i, k) at 4 i + k
        base = 4 * (n - 1)
        r0, R = m.r0, m.R
        ps0, u0, m0, nu0 = Y[:, 0]
        psN, uN, mN, nuN = Y[:, -1]
        rows = []
        k = np.sqrt(1 - w**2)
        # left rows
        if self.bc == 'series1':
            c, rho = left_series1(ps0, nu0, w, p)
            F[base] = u0 - r0 * c / 3
            F[base + 1] = m0 - 0.5 * p['Q'] * rho * r0**3 / 3
            nxt = base + 2
        else:
            pc, nc = Z[self.ipc], Z[self.inc]
            a2, m3, n2, a4, m5, n4 = G.series(pc, nc, w, p['Q'], p['lam'], p['mu'])
            F[base] = ps0 - (pc + a2 * r0**2 + a4 * r0**4)
            F[base + 1] = u0 - (2 * a2 * r0 + 4 * a4 * r0**3)
            F[base + 2] = m0 - (m3 * r0**3 + m5 * r0**5)
            F[base + 3] = nu0 - (nc + n2 * r0**2 + n4 * r0**4)
            nxt = base + 4
        if self.mode == 'alpha':
            F[nxt] = nu0 - 2 * np.log(self.target)
        else:
            F[nxt] = w - self.target
        nxt += 1
        if self.tail == 'yukawa':
            F[nxt] = uN + k + 1 / R
        else:
            F[nxt] = uN - tail_u(self.tail, R, mN, w, self.tmut)
        F[nxt + 1] = nuN - np.log(1 - 2 * mN / R)
        assert nxt + 2 == self.size
        if not jac:
            return F
        # sparse Jacobian
        I, Jc, V = [], [], []
        def add(i, j, v):
            I.append(np.broadcast_to(i, np.shape(v)).ravel()); Jc.append(np.broadcast_to(j, np.shape(v)).ravel())
            V.append(np.asarray(v).ravel())
        ii = np.arange(n - 1)
        for a in range(4):
            for b in range(4):
                # dF_i/dY_i = -delta - h w_i J_i ; dF_i/dY_{i+1} = delta - h w_{i+1} J_{i+1}
                d0 = -(a == b) - h * m.wgt[:-1] * Jy[a, b, :-1]
                d1 = (a == b) - h * m.wgt[1:] * Jy[a, b, 1:]
                add(4 * ii + a, 4 * ii + b, d0)
                add(4 * ii + a, 4 * (ii + 1) + b, d1)
            add(4 * ii + a, self.iw, -h * (m.wgt[:-1] * Jw[a, :-1] + m.wgt[1:] * Jw[a, 1:]))
        # boundary rows by finite derivative of the closed-form pieces (analytic, small)
        z0 = np.exp(2 * ps0); A0 = np.exp(nu0)
        if self.bc == 'series1':
            dV2 = 1 - p['lam'] * z0 + p['mu'] * z0**2
            c = dV2 - w**2 / A0
            dc_dps = (-2 * p['lam'] * z0 + 4 * p['mu'] * z0**2)
            dc_dnu = w**2 / A0
            dc_dw = -2 * w / A0
            Vz = z0 / 2 - p['lam'] * z0**2 / 4 + p['mu'] * z0**3 / 6
            rho = 0.5 * w**2 * z0 / A0 + Vz
            dV_dz = 0.5 - p['lam'] * z0 / 2 + p['mu'] * z0**2 / 2
            drho_dps = 2 * z0 * (0.5 * w**2 / A0 + dV_dz)
            drho_dnu = -0.5 * w**2 * z0 / A0
            drho_dw = w * z0 / A0
            add(base, 0 * 4 + 1, 1.0)
            add(base, 0, -r0 * dc_dps / 3)
            add(base, 3, -r0 * dc_dnu / 3)
            add(base, self.iw, -r0 * dc_dw / 3)
            kq = 0.5 * p['Q'] * r0**3 / 3
            add(base + 1, 2, 1.0)
            add(base + 1, 0, -kq * drho_dps)
            add(base + 1, 3, -kq * drho_dnu)
            add(base + 1, self.iw, -kq * drho_dw)
            nxt = base + 2
        else:
            # derivatives of the series with respect to (pc, nc, w) by complex-step-free central differences
            def ser(pc_, nc_, w_):
                s_ = np.array(G.series(pc_, nc_, w_, p['Q'], p['lam'], p['mu']))
                a2, m3, n2, a4, m5, n4 = s_
                return np.array([pc_ + a2 * r0**2 + a4 * r0**4, 2 * a2 * r0 + 4 * a4 * r0**3,
                                 m3 * r0**3 + m5 * r0**5, nc_ + n2 * r0**2 + n4 * r0**4])
            d = np.zeros((4, 3))
            for j, (e1, e2, e3) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
                hh = 1e-6
                d[:, j] = (ser(pc + hh * e1, nc + hh * e2, w + hh * e3) - ser(pc - hh * e1, nc - hh * e2, w - hh * e3)) / (2 * hh)
            for a in range(4):
                add(base + a, a, 1.0)
                add(base + a, self.ipc, -d[a, 0])
                add(base + a, self.inc, -d[a, 1])
                add(base + a, self.iw, -d[a, 2])
            nxt = base + 4
        if self.mode == 'alpha':
            add(nxt, 3, 1.0)
        else:
            add(nxt, self.iw, 1.0)
        nxt += 1
        add(nxt, 4 * (n - 1) + 1, 1.0)
        if self.tail == 'yukawa':
            add(nxt, self.iw, -w / k)
        else:
            # complex step: exact to rounding, the tail is analytic in (M, w)
            hc = 1e-30
            dU_dw = tail_u(self.tail, R, mN, w + 1j * hc, self.tmut).imag / hc
            dU_dM = tail_u(self.tail, R, mN + 1j * hc, w, self.tmut).imag / hc
            add(nxt, self.iw, -dU_dw)
            add(nxt, 4 * (n - 1) + 2, -dU_dM)
        add(nxt + 1, 4 * (n - 1) + 3, 1.0)
        add(nxt + 1, 4 * (n - 1) + 2, 2 / R / (1 - 2 * mN / R))
        Jm = sps.csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(Jc))), shape=(self.size, self.size))
        return F, Jm


def newton(prob, Z, tol=1e-12, maxit=40, log=None, damp=True):
    F, J = prob.residual_jac(Z)
    nF = np.max(np.abs(F))
    for it in range(maxit):
        dZ = spl.spsolve(J, -F)
        lam_ = 1.0
        while True:
            Zn = Z + lam_ * dZ
            with np.errstate(all='ignore'):
                Fn = prob.residual_jac(Zn, jac=False)
            nn = np.max(np.abs(Fn))
            if np.isfinite(nn) and (nn < nF or not damp or nn < tol):
                break
            lam_ *= 0.5
            if lam_ < 1e-4:
                break
        Z = Zn
        F, J = prob.residual_jac(Z)
        nF = np.max(np.abs(F))
        if log:
            log(f'  newton {it}: |F| {nF:.3e} step {np.max(np.abs(lam_ * dZ)):.3e} lam {lam_:g}')
        if nF < tol or np.max(np.abs(lam_ * dZ)) < 1e-14 * (1 + np.max(np.abs(Z))):
            return Z, True, nF
    return Z, nF < tol * 100, nF


def observables(prob, Z):
    Y, w = prob.split(Z)
    r = prob.m.r
    p = prob.p
    ps, u, m_, nu = Y
    A = np.exp(nu)
    B = 1 / (1 - 2 * m_ / r)
    z = np.exp(2 * ps)
    V = z / 2 - p['lam'] * z**2 / 4 + p['mu'] * z**3 / 6
    kin_t, kin_r = 0.5 * w**2 * z / A, 0.5 * u**2 * z / B
    rho = kin_t + kin_r + V
    pr = kin_t + kin_r - V
    pt = kin_t - kin_r - V
    eps = np.sign(p['Q']) if p['Q'] != 0 else 1.0
    dens_N = z * np.sqrt(B / A) * r**2
    dens_K = (rho + pr + 2 * pt) * np.sqrt(A * B) * r**2
    def trap(f):
        # trapezoid in the uniform variable s keeps the even error expansion that Richardson relies on;
        # the integrands go as r^2 near the center, so [0, r0] adds f(r0) r0 / 3
        g = f * prob.m.wgt
        return np.sum(0.5 * (g[1:] + g[:-1])) * prob.m.ds + f[0] * r[0] / 3
    # amplitude at r = 0 from the leading series psi = psi(r0) - c r0^2 / 6
    c0, _ = left_series1(ps[0], nu[0], w, p)
    phi_c = np.exp(ps[0] - c0 * r[0]**2 / 6)
    return dict(omega=w, M=m_[-1], alpha_c=np.exp(0.5 * nu[0]), phi_c=phi_c, phi_r0=np.exp(ps[0]), nu0=nu[0], Q=p['Q'],
                N=4 * np.pi * w * trap(dens_N), M_komar=p['Q'] / 2 * trap(dens_K))


def initial_guess(mesh, w0, phic, nu0=0.0):
    k = np.sqrt(1 - w0**2)
    r = mesh.r
    ps = np.log(phic / np.cosh(k * r))
    u = -k * np.tanh(k * r)
    Y = np.vstack([ps, u, 0 * r, 0 * r + nu0])
    return Y


def solve_planted(eps, w0, phic_guess=0.03, N=2000, R=40.0, rw=5.0, sig=3.0, hw=0.5, bc='series1', mutate=None, log=print,
                  tail='yukawa', tmut=None):
    mesh = Mesh(N, R=R, rw=rw, sig=sig, hw=hw)
    prob = Problem(mesh, params(eps, mutate), mode='omega', target=w0, bc=bc, tail=tail, tmut=tmut)
    Y = initial_guess(mesh, w0, phic_guess)
    Z = np.concatenate([Y.T.reshape(-1), [w0]])
    if bc == 'series2':
        Z = np.concatenate([Z, [Y[0, 0], Y[3, 0]]])
    Z, ok, nF = newton(prob, Z, log=log)
    return prob, Z, ok, nF


def mesh_guess(r, psi, margin=32.0, rmin=40.0):
    """Wall position where phi first falls below half its maximum; outer radius a fixed margin beyond it."""
    phi = np.exp(psi - psi.max())
    rw = r[np.argmax(phi < 0.5)]
    return dict(rw=rw, R=max(rmin, rw + margin), sig=float(np.clip(0.15 * rw, 3.0, 8.0)))


def interp_guess(mesh_old, Z_old, mesh_new, prob_old):
    from scipy.interpolate import CubicSpline
    Y, w = prob_old.split(Z_old)
    cs = [CubicSpline(mesh_old.r, Y[k]) for k in range(4)]
    rn = mesh_new.r
    Yn = np.array([c(np.minimum(rn, mesh_old.R)) for c in cs])
    # beyond the old outer radius extend the tail: psi' = u(R), m const, nu const
    out = rn > mesh_old.R
    if out.any():
        d = rn[out] - mesh_old.R
        Yn[0, out] = Y[0, -1] + Y[1, -1] * d
        Yn[1, out] = Y[1, -1]
        Yn[2, out] = Y[2, -1]
        Yn[3, out] = Y[3, -1]
    return Yn, w


def solve_alpha(alpha, prev, N=1500, hw=0.25, bc='series1', mutate=None, eps=-1, R=None, log=lambda s: None, mode='alpha',
                mesh_kw=None, tail='yukawa', tmut=None):
    """One continuation step in alpha_c from a previous solution (prob, Z)."""
    prob_o, Z_o = prev
    Yo, wo = prob_o.split(Z_o)
    g = mesh_guess(prob_o.m.r, Yo[0])
    if R is not None:
        g['R'] = R
    kw = dict(R=g['R'], rw=g['rw'], sig=g['sig'], hw=hw)
    if mesh_kw:
        kw.update(mesh_kw)
    mesh = Mesh(N, **kw)
    prob = Problem(mesh, params(eps, mutate), mode=mode, target=alpha, bc=bc, tail=tail, tmut=tmut)
    Yn, w0 = interp_guess(prob_o.m, Z_o, mesh, prob_o)
    Z = np.concatenate([Yn.T.reshape(-1), [w0]])
    if bc == 'series2':
        Z = np.concatenate([Z, [Yn[0, 0], Yn[3, 0]]])
    Z, ok, nF = newton(prob, Z, log=log)
    return prob, Z, ok, nF


def richardson(v, b=4.0):
    """Tableau of the extrapolations of a sequence on N, 2N, ...: rows are orders 2 (raw), 4, 6, ...

    The error is even in the step, so each level removes a factor b = 4 per halving; b = 2 is the mutation.
    """
    rows = [list(v)]
    for k in range(1, len(v)):
        f = b**k
        prev = rows[-1]
        rows.append([(f * prev[i + 1] - prev[i]) / (f - 1) for i in range(len(prev) - 1)])
    return rows


def levels(alpha, base, Ns=(1000, 2000, 4000, 8000), bc='series1', R=None, hw=0.25, mutate=None, eps=-1,
           mode='alpha', log=lambda s: None, mesh_kw=None, tail='yukawa', tmut=None):
    """Solve at fixed mesh shape for each N in Ns, each seeded from the previous level.

    Returns (list of (prob, Z, ok, nF), mesh keywords used).
    """
    prob_o, Z_o = base
    Yo, _ = prob_o.split(Z_o)
    g = mesh_guess(prob_o.m.r, Yo[0])
    if R is not None:
        g['R'] = R
    kw = dict(R=g['R'], rw=g['rw'], sig=g['sig'], hw=hw)
    if mesh_kw:
        kw.update(mesh_kw)
    out, prev = [], base
    for N in Ns:
        prob, Z, ok, nF = solve_alpha(alpha, prev, N=N, hw=hw, bc=bc, mutate=mutate, eps=eps, mode=mode, log=log,
                                      mesh_kw=kw, tail=tail, tmut=tmut)
        out.append((prob, Z, ok, nF))
        if not ok:
            break
        prev = (prob, Z)
    return out, kw
