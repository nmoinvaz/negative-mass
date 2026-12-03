"""
#532: binary128 evaluation of indep_polar501.Problem's collocation system and a mixed-precision bordered Newton.

numpy's longdouble is IEEE binary128 on aarch64 (113 bits, eps 1.9e-34).  There is no LAPACK for it, so the system is
never factored in binary128.  The residual F(s, z) = (M(s) z, c^H z - 1) is evaluated in binary128 with the structure
of M (diagonal couplings plus one differentiation matrix), and each Newton step solves the bordered Jacobian in double
with the LU of its double rounding (iterative refinement, converging when cond * eps_double < 1).  The Jacobian column
M'(s) z comes from a binary128 central difference, since a double one is noisier than the slope u^H M' z that fixes the
step.

What is binary128 and what is not.  Everything in M(s) except the Zerilli log-derivative R(s): Chebyshev nodes and
differentiation matrix, the background profile (the stored cubic Hermite spline evaluated at the binary128 nodes, plus
ExtBG's analytic exterior), the coupling coefficients (indep_polar501_coef.coef), the scalar boundary rows.  R(s) is the
double-precision Riccati value of indep_polar501.zerilli_logderiv (rtol 1e-13) at a double center s_c, continued to
first order in s - s_c; --rscale scales it, to measure the zero's sensitivity to R.

Usage:
  python indep_moment532_quad.py --case mini --ell 3 --N 631 --L 70 --bgext yukawa --check            # quad vs double M
  python indep_moment532_quad.py --case mini --ell 3 --N 631 --L 70 --bgext yukawa --newton 0.1335j [--ref RE,IM --bar 1e-6]
Mutations of the quad assembly only (they break the equality with the double matrix): qpw, qd, qhalf.
The solver mutations of indep_polar501 (qsign, ell, kappa, moncrief, omega) apply to both.
"""
import argparse, sys, time
import numpy as np
import scipy.linalg as sla
import indep_polar501 as ip
import indep_polar501_coef as cf
import indep_moment532 as im

LD, CLD = np.longdouble, np.clongdouble
PI = 4 * np.arctan(LD(1))
QMUT = ('qpw', 'qd', 'qhalf')


def cheb_half_q(N):
    """Same construction as indep_polar501.cheb_half, in binary128 with exact Gauss-Lobatto nodes."""
    assert N % 2 == 1
    jj = np.arange(N + 1)
    x = np.cos(PI * jj.astype(LD) / LD(N))
    c = np.ones(N + 1, dtype=LD); c[0] = 2; c[-1] = 2
    c = c * (-1.0) ** jj
    dX = x[:, None] - x[None, :]
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1, dtype=LD))
    D = D - np.diag(D.sum(axis=1))
    nh = (N + 1) // 2
    De = D[:nh, :nh] + D[:nh, N - np.arange(nh)]
    return x[:nh], De


def hermite_q(spl, r):
    """Piecewise cubic of a scipy PPoly (CubicHermiteSpline) at binary128 points r, last piece continued beyond the end."""
    xs = spl.x
    i = np.clip(np.searchsorted(xs, r.astype(float), side='right') - 1, 0, len(xs) - 2)
    dx = r - xs[i].astype(LD)
    c = spl.c[:, i, :].astype(LD)                      # (4, n, ncomp)
    out = c[0]
    for k in range(1, 4):
        out = out * dx[:, None] + c[k]
    return out


class QuadProblem:
    def __init__(self, P, mutate=None, rscale=0.0):
        assert P.tail == 'yukawa' and P.tmut is None
        self.P, self.qmut, self.rscale = P, mutate, rscale
        N, L = P.N, P.L
        x, D = cheb_half_q(N)
        self.nh = nh = len(x)
        self.L = LD(L)
        self.r = self.L * x
        self.D = (D / self.L).astype(CLD)
        if mutate == 'qd':
            self.D = -self.D
        self.w, self.Q, self.LAM, self.MU = LD(P.wp), LD(P.Qp), LD(P.LAM), LD(P.MU)
        self.LL = LD(P.LL)
        self.Mx = LD(P.M)
        self.nexp = P.nexp.copy()
        self.drop = P.drop
        bg = P.bg
        ext = isinstance(bg, im.ExtBG)
        raw = bg.bg if ext else bg
        rr = self.r
        if ext:
            R = LD(raw.x[-1])
            Y = hermite_q(raw.spl, np.minimum(rr, R))
            psi, u, m, nu = (Y[:, k].copy() for k in range(4))
            out = rr > R
            if out.any():
                k = np.sqrt(1 - self.w**2) * (LD(1.01) if bg.mut == 'extk' else LD(1))
                lg = LD(0) if bg.mut == 'extlog' else LD(1)
                ro = rr[out]
                u[out] = -k - lg / ro
                psi[out] = psi[out] - k * (ro - R) - lg * np.log(ro / R)
                if bg.mut == 'extm':
                    m[out] = 0
                nu[out] = np.log(1 - 2 * m[out] / ro)
        else:
            Y = hermite_q(raw.spl, rr)
            psi, u, m, nu = (Y[:, k].copy() for k in range(4))
        self.A, self.B, self.u, self.F2 = np.exp(nu), 1 / (1 - 2 * m / rr), u, np.exp(2 * psi)
        ex = (self.nexp[None, :] - self.nexp[:, None]).astype(int)          # n_m - n_i, entry [i, m]
        if mutate == 'qpw':
            ex = np.zeros_like(ex)
        self.pw = rr[:, None, None] ** ex[None, :, :]
        self.nr = (self.nexp.astype(LD)[None, :] / rr[:, None])             # n_i / r  (nh, 7)
        if mutate == 'qhalf':
            self.nr = 0.5 * self.nr
        self.set_R_center(complex(0, 0.1332))

    # ---- Zerilli log-derivative: double value at a center, first order in s - s_c
    def R_double(self, sd):
        P = self.P
        return ip.zerilli_logderiv(sd, P.M, P.ell, P.L, P.rfar, lead=(P.mut == 'lead'))[0]

    def set_R_center(self, sc, h=1e-5):
        self.sc = complex(sc)
        self.R0 = self.R_double(self.sc)
        self.R1 = (self.R_double(self.sc + h) - self.R_double(self.sc - h)) / (2 * h)

    def Rq(self, s):
        ds = s - CLD(self.sc.real + 1j * self.sc.imag)
        return (CLD(self.R0.real + 1j * self.R0.imag) + CLD(self.R1.real + 1j * self.R1.imag) * ds) * (1 + LD(self.rscale))

    # ---- the matrix
    def coefT(self, s):
        T, c = cf.coef(self.r, self.A, self.B, self.u, self.F2, s, self.w, self.Q, self.LL, self.LAM, self.MU)
        return T * self.pw

    def boundary(self, s):
        """Entries of the three boundary rows at node 0: dict row-block -> {component: value}, y = r^n z scaling included."""
        L, n, P = self.L, self.nexp.astype(LD), self.P
        w = self.w
        kp = np.sqrt(1 - (w + 1j * s)**2 + 0j); kq = np.sqrt(1 - (w - 1j * s)**2 + 0j)
        if kp.real < 0: kp = -kp
        if kq.real < 0: kq = -kq
        if P.mut == 'kappa':
            kp, kq = -kp, -kq
        rho_p = -kp - 1 / L; rho_q = -kq - 1 / L
        Ln = lambda i: L ** n[i]
        lam = LD((P.ell - 1) * (P.ell + 2) / 2.0)
        Mx = self.Mx
        R = self.Rq(s)
        c3 = LD(2) if P.mut == 'moncrief' else LD(3)
        alpha = (lam * (lam + 1) * L**2 + c3 * lam * Mx * L + 6 * Mx**2) / (L**2 * (lam * L + 3 * Mx))
        beta = (lam * L**2 - 3 * lam * Mx * L - 3 * Mx**2) / ((L - 2 * Mx) * (lam * L + 3 * Mx))
        fS = 1 - 2 * Mx / L
        uL = self.u[0]
        d0, d1, d2 = self.drop
        return {d0: {4: Ln(4), 3: (uL - rho_p) * Ln(3)},
                d1: {6: Ln(6), 5: (uL - rho_q) * Ln(5)},
                d2: {2: (beta + L * R) * Ln(2), 1: -(alpha + fS * R) / s * Ln(1)}}

    def apply(self, s, Z):
        """M(s) Z for Z of shape (nh, 7) (component i, node j -> Z[j, i]); result of the same shape."""
        T = self.coefT(s)
        W = self.D @ Z + self.nr * Z - np.einsum('jim,jm->ji', T, Z)
        for d, row in self.boundary(s).items():
            W[0, d] = sum(val * Z[0, comp] for comp, val in row.items())
        return W

    def dense_d(self, s):
        """Dense double matrix from the binary128 pieces (rounded entry by entry)."""
        nh = self.nh
        T = self.coefT(s).astype(complex)
        Dd = self.D.astype(complex)
        M = np.zeros((7 * nh, 7 * nh), dtype=complex)
        idx = np.arange(nh)
        nr = self.nr.astype(float)
        for i in range(7):
            M[i * nh:(i + 1) * nh, i * nh:(i + 1) * nh] += Dd + np.diag(nr[:, i])
            for m in range(7):
                M[i * nh + idx, m * nh + idx] -= T[:, i, m]
        for d, row in self.boundary(s).items():
            M[d * nh, :] = 0
            for comp, val in row.items():
                M[d * nh, comp * nh] = complex(val)
        return M

    def dense_q(self, s):
        nh = self.nh
        T = self.coefT(s)
        M = np.zeros((7 * nh, 7 * nh), dtype=CLD)
        idx = np.arange(nh)
        for i in range(7):
            M[i * nh:(i + 1) * nh, i * nh:(i + 1) * nh] += self.D + np.diag(self.nr[:, i])
            for m in range(7):
                M[i * nh + idx, m * nh + idx] -= T[:, i, m]
        for d, row in self.boundary(s).items():
            M[d * nh, :] = 0
            for comp, val in row.items():
                M[d * nh, comp * nh] = val
        return M

    # ---- mixed-precision bordered Newton
    def to_q(self, v):
        return v.astype(CLD)

    def newton(self, s0, z0=None, cseed=1, maxit=60, tol_s=1e-30, h=1e-12, refac=1, verbose=True, equil=True, recenter=True):
        nh = self.nh; n = 7 * nh
        rng = np.random.default_rng(cseed)
        cvec = rng.normal(size=n) + 1j * rng.normal(size=n)
        cq = cvec.astype(CLD)
        sd = complex(s0)
        s = CLD(sd.real + 1j * sd.imag)
        if recenter:
            self.set_R_center(sd)
        if z0 is None:
            Md = self.dense_d(s)
            rs, cs = ip.equilibration(Md)
            _, sv, Vh = sla.svd((rs[:, None] * Md) * cs[None, :])
            z = cs * Vh[-1].conj()
        else:
            z = z0
        z = z / (cvec.conj() @ z)
        zq = self.to_q(z)
        hist, lu = [], None
        prev = None
        for it in range(maxit):
            Z = zq.reshape(7, nh).T.copy()
            FM = self.apply(s, Z).T.reshape(n)
            Fc = cq.conj() @ zq - 1
            fn = max(float(np.max(np.abs(FM))), float(abs(Fc)))
            hq = LD(h)
            col = ((self.apply(s + hq, Z) - self.apply(s - hq, Z)) / (2 * hq)).T.reshape(n)
            if lu is None or it % refac == 0:
                Md = self.dense_d(s)
                B = np.zeros((n + 1, n + 1), dtype=complex)
                B[:n, :n] = Md; B[:n, n] = col.astype(complex); B[n, :n] = cvec.conj()
                if equil:
                    rs, cs = ip.equilibration(B)
                    lu = sla.lu_factor((rs[:, None] * B) * cs[None, :])
                else:
                    rs = cs = np.ones(n + 1); lu = sla.lu_factor(B)
            f = fn if fn > 0 else 1.0
            rhs = np.concatenate([FM, [Fc]])
            rhs_d = (-(rhs / LD(f))).astype(complex)
            dz = cs * sla.lu_solve(lu, rs * rhs_d)
            dzq = dz.astype(CLD) * LD(f)
            zq = zq + dzq[:n]; s = s + dzq[n]
            ds = abs(dzq[n])
            hist.append((it, s, float(fn), float(ds)))
            if verbose:
                print(f"  it {it}: s = {float(s.real):.18e} {float(s.imag):+.18e}i |F| = {fn:.2e} |ds| = {float(ds):.2e}", flush=True)
            if float(ds) < tol_s or fn < 1e-34:
                break
        self.z = zq
        return s, zq, hist

    def residual(self, s, zq):
        nh = self.nh
        Z = zq.reshape(7, nh).T.copy()
        FM = self.apply(s, Z)
        return float(np.max(np.abs(FM))) / float(np.max(np.abs(zq)))


def fmt(s):
    return f"{np.format_float_positional(s.real, precision=24, unique=False, trim='k')} {np.format_float_positional(s.imag, precision=24, unique=False, trim='k', sign=True)}i"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=631)
    ap.add_argument('--L', type=float, default=70.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--bgext', default='yukawa', choices=('none', 'yukawa'))
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--check', action='store_true')
    ap.add_argument('--s', default='0.1332j', help='point for --check')
    ap.add_argument('--newton', default=None)
    ap.add_argument('--ref', default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--rscale', type=float, default=0.0)
    ap.add_argument('--cseed', type=int, default=1)
    ap.add_argument('--maxit', type=int, default=60)
    ap.add_argument('--refac', type=int, default=1)
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    t0 = time.time()
    bg = ip.load_bg(a.case)
    if a.bgext == 'yukawa':
        bg = im.ExtBG(bg, a.mutate if a.mutate in im.EXT_MUTATIONS else None)
    smut = a.mutate if a.mutate in ip.MUTATIONS else None
    qmut = a.mutate if a.mutate in QMUT else None
    if a.mutate and not (smut or qmut or a.mutate in im.EXT_MUTATIONS):
        sys.exit(f'unknown mutation {a.mutate}')
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=smut, drop=tuple(int(v) for v in a.drop.split(',')))
    Qp = QuadProblem(P, mutate=qmut, rscale=a.rscale)
    label = f"case={a.case} ell={a.ell} N={a.N} L={a.L} bgext={a.bgext} mutate={a.mutate}"
    fail = []
    if a.check:
        sc = complex(a.s.replace(' ', ''))
        Qp.set_R_center(sc)
        s = CLD(sc.real + 1j * sc.imag)
        Md = P.assemble(sc)
        Mq = Qp.dense_d(s)
        e1 = np.max(np.abs(Md - Mq)) / np.max(np.abs(Md))
        rng = np.random.default_rng(5)
        z = rng.normal(size=7 * Qp.nh) + 1j * rng.normal(size=7 * Qp.nh)
        zq = z.astype(CLD) * LD(1)
        Z = zq.reshape(7, Qp.nh).T.copy()
        w1 = Qp.apply(s, Z).T.reshape(-1)
        Mfull = Qp.dense_q(s)
        w2 = Mfull @ zq
        e2 = float(np.max(np.abs(w1 - w2)) / np.max(np.abs(w2)))
        e3 = float(np.max(np.abs(w1.astype(complex) - Md @ z)) / np.max(np.abs(Md @ z)))
        # precision probe: central differences of the binary128 apply at two steps agree to ~1e-17 only if the arithmetic
        # is binary128 (a double evaluation would differ by ~1e-16 / h)
        d = [(Qp.apply(s + LD(hh), Z) - Qp.apply(s - LD(hh), Z)) / (2 * LD(hh)) for hh in (1e-12, 1e-9)]
        e4 = float(np.max(np.abs(d[0] - d[1])) / np.max(np.abs(d[0])))
        print(f"QCHECK {a.tag} {label}: |M_double - round(M_quad)|max/|M|max = {e1:.2e}; structured apply vs dense quad "
              f"(relative) = {e2:.2e}; apply vs double M z = {e3:.2e}; FD(1e-12) vs FD(1e-9) = {e4:.2e}  [{time.time() - t0:.0f}s]",
              flush=True)
        if e1 > 1e-12: fail.append(f'matrix mismatch {e1:.2e} > 1e-12')
        if e2 > 1e-30: fail.append(f'apply vs dense quad {e2:.2e} > 1e-30')
        if e4 > 1e-15: fail.append(f'binary128 probe {e4:.2e} > 1e-15')
        print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
        sys.exit(1 if fail else 0)
    if a.newton:
        ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
        for st in [complex(v.replace(' ', '')) for v in a.newton.split(';') if v.strip()]:
            t1 = time.time()
            s, zq, hist = Qp.newton(st, cseed=a.cseed, maxit=a.maxit, refac=a.refac, verbose=True)
            conv = hist[-1][3] < 1e-25
            res = Qp.residual(s, zq)
            line = (f"QNEWTON {a.tag} {label} cseed={a.cseed} rscale={a.rscale:g} start={st.real:.6e}{st.imag:+.6e}i "
                    f"converged={'yes' if conv else 'no'} its={len(hist)} s = {fmt(s)} |ds|={hist[-1][3]:.1e} residual={res:.2e}")
            if ref is not None:
                dr = complex(s) - ref
                line += f" dist_ref={abs(dr):.2e} (dRe {dr.real:+.2e}, dIm {dr.imag:+.2e})"
                if not (conv and abs(dr) <= a.bar):
                    fail.append(f'start {st}: converged={conv} dist_ref={abs(dr):.2e}')
            elif not conv:
                fail.append(f'start {st}: not converged')
            print(line + f" [{time.time() - t1:.0f}s]", flush=True)
        print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
        sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
