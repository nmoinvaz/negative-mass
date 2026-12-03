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
            R = LD(bg.R)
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

    # ---- interface used by mixed_newton
    @property
    def n(self):
        return 7 * self.nh

    def apply_flat(self, s, zq):
        Z = zq.reshape(7, self.nh).T.copy()
        return self.apply(s, Z).T.reshape(-1)

    def recenter(self, sd, tol=1e-9):
        # the Riccati value is a double; it is re-expanded about the iterate until the iterate is within tol of the
        # expansion point, after which R(s) is a fixed linear model and the zero of the model is what Newton converges to
        if abs(sd - self.sc) > tol:
            self.set_R_center(sd)

    def residual(self, s, zq):
        return float(np.max(np.abs(self.apply_flat(s, zq)))) / float(np.max(np.abs(zq)))


class SynthQ:
    """M(s) = A - s I in binary128 with A = W X diag(lam) X^-1 W^H, X = I + a N (N the upper shift), W unitary: a planted
    zero lam[0] whose eigenvalue condition number is about a^(n-1) (right vector W e_1, left vector W X^-H e_1)."""

    def __init__(self, n, a, lam):
        N = np.diag(np.ones(n - 1, dtype=LD), 1)
        X = np.eye(n, dtype=LD) + LD(a) * N
        Xi, P = np.eye(n, dtype=LD), np.eye(n, dtype=LD)
        for _ in range(n):
            P = -LD(a) * (N @ P)
            Xi = Xi + P
        # a random unitary W (double QR, polished to binary128 by Newton-Schulz) hides the structure that entrywise
        # rounding of X diag(lam) X^-1 would otherwise preserve exactly
        rng = np.random.default_rng(7)
        W = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0].astype(CLD)
        for _ in range(4):
            W = W @ (1.5 * np.eye(n, dtype=LD) - 0.5 * (W.conj().T @ W))
        self.unitarity = float(np.max(np.abs(W.conj().T @ W - np.eye(n, dtype=LD))))
        self.A = (W @ ((X * np.array(lam, dtype=CLD)[None, :]) @ Xi) @ W.conj().T).astype(CLD)
        self.n = n
        self.lam = [complex(v) for v in lam]

    def apply_flat(self, s, zq):
        return self.A @ zq - s * zq

    def dense_d(self, s):
        return (self.A - s * np.eye(self.n, dtype=LD)).astype(complex)

    def recenter(self, sd, tol=1e-9):
        pass


class DoubleView:
    """The same problem evaluated in double: mixed_newton on this is a plain double-precision bordered Newton."""

    def __init__(self, prob):
        self.prob, self.n = prob, prob.n

    def apply_flat(self, s, zq):
        return (self.prob.dense_d(s) @ zq.astype(complex)).astype(CLD)

    def dense_d(self, s):
        return self.prob.dense_d(s)

    def recenter(self, sd, tol=1e-9):
        self.prob.recenter(sd, tol)


def mixed_newton(prob, s0, cseed=1, maxit=60, h=1e-12, equil=True, mutate=None, verbose=True, tol_s=1e-18, refac=1,
                 maxstep=None, nref=0):
    """Bordered Newton on F(s, z) = (M(s) z, c^H z - 1): residual and the column M'(s) z in binary128, the bordered
    Jacobian factored in double (from the double rounding of M(s)), the step scaled by the residual size before it is
    rounded to double.  mutate='dres' rounds s and z to double after every step (the double floor).  maxstep caps |ds| of
    a step (the whole step is scaled), a trust region for starts outside the Newton basin; None leaves the step alone.
    nref passes of iterative refinement of the step (binary128 residual of the bordered system, the double LU as
    preconditioner) for a bordered Jacobian whose condition number exceeds 1/eps_double; 0 is a single solve."""
    n = prob.n
    rng = np.random.default_rng(cseed)
    cvec = rng.normal(size=n) + 1j * rng.normal(size=n)
    cq = cvec.astype(CLD)
    sd = complex(s0)
    s = CLD(sd.real + 1j * sd.imag)
    prob.recenter(sd)
    Md = prob.dense_d(s)
    rs, cs = ip.equilibration(Md) if equil else (np.ones(n), np.ones(n))
    _, sv, Vh = sla.svd((rs[:, None] * Md) * cs[None, :])
    z = cs * Vh[-1].conj()
    z = z / (cvec.conj() @ z)
    zq = z.astype(CLD)
    hist, lu, flat = [], None, 0
    for it in range(maxit):
        prob.recenter(complex(s))
        FM = prob.apply_flat(s, zq)
        Fc = cq.conj() @ zq - 1
        fn = max(float(np.max(np.abs(FM))), float(abs(Fc)))
        hq = LD(h)
        col = (prob.apply_flat(s + hq, zq) - prob.apply_flat(s - hq, zq)) / (2 * hq)
        if not np.isfinite(fn):
            break
        if lu is None or it % refac == 0:
            Md = prob.dense_d(s)
            B = np.zeros((n + 1, n + 1), dtype=complex)
            B[:n, :n] = Md
            B[:n, n] = col.astype(complex)
            B[n, :n] = cvec.conj()
            if equil:
                rs, cs = ip.equilibration(B)
            else:
                rs = cs = np.ones(n + 1)
            lu = sla.lu_factor((rs[:, None] * B) * cs[None, :])
        f = fn if fn > 0 else 1.0
        rhs = np.concatenate([FM, [Fc]])
        dz = cs * sla.lu_solve(lu, rs * (-(rhs / LD(f))).astype(complex))
        dzq = dz.astype(CLD) * LD(f)
        for _ in range(nref):
            rq = np.empty(n + 1, dtype=CLD)
            rq[:n] = -FM - prob.apply_flat(s, dzq[:n]) - col * dzq[n]
            rq[n] = -Fc - cq.conj() @ dzq[:n]
            fr = float(np.max(np.abs(rq)))
            if fr == 0.0:
                break
            dzq = dzq + (cs * sla.lu_solve(lu, rs * (rq / LD(fr)).astype(complex))).astype(CLD) * LD(fr)
        if maxstep is not None and float(abs(dzq[n])) > maxstep:
            dzq = dzq * LD(maxstep / float(abs(dzq[n])))
        zq = zq + dzq[:n]
        s = s + dzq[n]
        if mutate == 'dres':
            zq = zq.astype(complex).astype(CLD)
            s = CLD(complex(s))
        ds = float(abs(dzq[n]))
        hist.append((it, s, fn, ds))
        if verbose:
            print(f"  it {it}: s = {float(s.real):.18e} {float(s.imag):+.18e}i |F| = {fn:.2e} |ds| = {ds:.2e}", flush=True)
        # stop at tol_s, or when |ds| has stopped falling (the binary128 floor, about eps * condition) below 1e-10
        best = min(h_[3] for h_ in hist[:-1]) if len(hist) > 1 else np.inf
        flat = flat + 1 if (ds < 1e-10 and ds >= 0.5 * best) else 0
        if ds < tol_s or fn < 1e-34 or flat >= 3:
            break
    return s, zq, hist


def fmt(s):
    return f"{np.format_float_positional(s.real, precision=24, unique=False, trim='k')} {np.format_float_positional(s.imag, precision=24, unique=False, trim='k', sign=True)}i"


def newton_line(a, label, prob, st, ref, fail, tagline=''):
    t1 = time.time()
    s, zq, hist = mixed_newton(prob, st, cseed=a.cseed, maxit=a.maxit, refac=a.refac, mutate=a.mutate if a.mutate == 'dres' else None,
                               verbose=True, maxstep=a.maxstep, nref=a.nref)
    conv = hist[-1][3] < 1e-15
    res = float(np.max(np.abs(prob.apply_flat(s, zq)))) / float(np.max(np.abs(zq))) if not isinstance(prob, DoubleView) else float('nan')
    line = (f"QNEWTON {a.tag} {label} cseed={a.cseed} start={st.real:.6e}{st.imag:+.6e}i converged={'yes' if conv else 'no'} "
            f"its={len(hist)} s = {fmt(s)} |ds|={hist[-1][3]:.1e} residual={res:.2e}")
    if ref is not None:
        dr = complex(s) - ref
        line += f" dist_ref={abs(dr):.2e} (dRe {dr.real:+.2e}, dIm {dr.imag:+.2e})"
    print(line + f" [{time.time() - t1:.0f}s]", flush=True)
    return s, conv, hist, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=631)
    ap.add_argument('--L', type=float, default=70.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--nref', type=int, default=0, help='refinement passes of the Newton step')
    ap.add_argument('--bgfile', default=None, help='OwnBG npz (indep_moment532_minibs.py) instead of load_bg(case)')
    ap.add_argument('--rcut', type=float, default=None, help='start of the analytic exterior (default: last node)')
    ap.add_argument('--bgext', default='yukawa', choices=('none', 'yukawa'))
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--check', action='store_true')
    ap.add_argument('--s', default='0.1332j', help='point for --check')
    ap.add_argument('--newton', default=None, help='starts separated by ;')
    ap.add_argument('--double', action='store_true', help='plain double bordered Newton on the same system')
    ap.add_argument('--synthq', default=None, help='n,a: planted synthetic X diag(lam) X^-1 instead of the star')
    ap.add_argument('--zero', default='0.00025,0.13335', help='planted zero of --synthq')
    ap.add_argument('--ref', default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--rbar', type=float, default=1e-20, help='bar on the binary128 residual of a --synthq solve')
    ap.add_argument('--rscale', type=float, default=0.0)
    ap.add_argument('--cseed', type=int, default=1)
    ap.add_argument('--maxit', type=int, default=60)
    ap.add_argument('--refac', type=int, default=1)
    ap.add_argument('--maxstep', type=float, default=None, help='cap on |ds| of a Newton step (trust region)')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    t0 = time.time()
    fail = []
    if a.synthq:
        n, aa = a.synthq.split(',')
        n, aa = int(n), float(aa)
        z0 = complex(*(float(v) for v in a.zero.split(',')))
        rng = np.random.default_rng(3)
        bulk = [complex(rng.uniform(-1, 1), rng.uniform(0.2, 1.0)) for _ in range(n - 1)]
        prob = SynthQ(n, aa, [z0] + bulk)
        label = f"synthq n={n} a={aa:g} planted={a.zero} mutate={a.mutate} {'double' if a.double else 'binary128'}"
        ref = z0
        view = DoubleView(prob) if a.double else prob
        st = z0 + 1e-3 * (1 + 0.5j)
        s, conv, hist, res = newton_line(a, label, view, st, ref, fail)
        dist = float(abs(s - CLD(ref.real + 1j * ref.imag)))
        print(f"  planted distance (long double) = {dist:.3e}", flush=True)
        if not (conv and dist <= a.bar):
            fail.append(f'converged={conv} dist={dist:.2e} > bar {a.bar:g}')
        if not a.double and not res <= a.rbar:
            fail.append(f'residual {res:.2e} > {a.rbar:g}')
        print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
        sys.exit(1 if fail else 0)
    bg = im.load_bgfile(a.bgfile) if a.bgfile else ip.load_bg(a.case)
    if a.bgext == 'yukawa':
        bg = im.ExtBG(bg, a.mutate if a.mutate in im.EXT_MUTATIONS else None, a.rcut)
    smut = a.mutate if a.mutate in ip.MUTATIONS else None
    qmut = a.mutate if a.mutate in QMUT else None
    if a.mutate and not (smut or qmut or a.mutate in im.EXT_MUTATIONS or a.mutate == 'dres'):
        sys.exit(f'unknown mutation {a.mutate}')
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=smut, drop=tuple(int(v) for v in a.drop.split(',')))
    Qp = QuadProblem(P, mutate=qmut, rscale=a.rscale)
    label = (f"case={a.case} ell={a.ell} N={a.N} L={a.L} bgext={a.bgext} mutate={a.mutate} "
             f"{'double' if a.double else 'binary128'} rscale={a.rscale:g}")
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
        view = DoubleView(Qp) if a.double else Qp
        for st in [complex(v.replace(' ', '')) for v in a.newton.split(';') if v.strip()]:
            s, conv, hist, res = newton_line(a, label, view, st, ref, fail)
            dr = abs(complex(s) - ref) if ref is not None else 0.0
            if not conv or (ref is not None and dr > a.bar):
                fail.append(f'start {st}: converged={conv}' + (f' dist_ref={dr:.2e}' if ref is not None else ''))
        print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
        sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
