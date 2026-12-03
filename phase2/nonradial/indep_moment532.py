"""
#532: zero locator by the contour moments of tr(M(s)^-1 M'(s)) for the collocation matrix of indep_polar501.Problem.

For a circle |s - c| = rho that encloses zeros z_k of det M(s) and no pole, the moments
    mu_p = (1 / 2 pi i) closed integral (s - c)^p tr(M^-1 M') ds = sum_k (z_k - c)^p      (p = 0, 1, 2)
so mu_0 counts the zeros and, for one zero, c + mu_1 / mu_0 is its position.  The integral is the trapezoid rule on K
equispaced points of the circle (spectrally accurate for an analytic integrand; an enclosed zero at distance d from the
center and an outside zero at distance D contribute errors of order (d / rho)^K and (rho / D)^K).  tr(M^-1 M') is
computed from an LU solve of M against M', with M' by a central difference of Problem.assemble.  Own code; only
Problem.assemble is shared with #501.

Usage:
  python indep_moment532.py --synth --n 400 --center RE,IM --rho 1e-3 --zero RE,IM [--zero ...] [--ref RE,IM --bar 1e-6]
  python indep_moment532.py --case mini --ell 3 --N 631 --L 70 --center RE,IM --rho 1e-3 --K 16 --ref RE,IM --bar 1e-6
Verdict (exit 1 when it fails): mu_0 within 0.02 of --count (default 1) and within 0.02 of an integer in the imaginary
part, and, with --ref, |z - ref| <= --bar.
Mutations: those of indep_polar501.MUTATIONS (qsign, ell, ...) and the moment mutations
  orient   clockwise circle (the count changes sign)
  ds       ds taken as rho d(theta), the factor i e^{i theta} dropped
  dsign    dM/ds with the wrong sign
  nocenter z reported as mu_1 / mu_0 without adding c back
  kcoarse  K = 3 points
"""
import argparse, sys, time
import numpy as np

MOMENT_MUTATIONS = ('orient', 'ds', 'dsign', 'nocenter', 'kcoarse')
EXT_MUTATIONS = ('extk', 'extlog', 'extm')


def load_bgfile(path):
    import indep_polar501_bg as bgm
    return bgm.OwnBG.load(path)


class ExtBG:
    """A stored background (OwnBG, SnapBG) with the analytic Yukawa exterior beyond its last node R = x[-1]; inside R it
    returns the stored spline.  Beyond R the spline's last cubic piece would be extrapolated by CubicHermiteSpline.
    Exterior: m = m(R), nu = ln(1 - 2 m / r), u = -k - 1 / r, psi = psi(R) - k (r - R) - ln(r / R), k = sqrt(1 - w^2), the
    form of the star's own outer boundary condition u(R) = -k - 1 / R (Star529BG's ext = 'yukawa').
    Mutations: extk (k -> 1.01 k), extlog (drops the -1/r), extm (m = 0)."""

    def __init__(self, bg, mutate=None, rcut=None):
        self.bg, self.par, self.mut = bg, bg.par, mutate
        self.x = bg.x
        self.R = float(bg.x[-1]) if rcut is None else float(rcut)     # rcut < last node: a sensitivity probe
        self.k = float(np.sqrt(1.0 - bg.par['w'] ** 2)) * (1.01 if mutate == 'extk' else 1.0)

    def arrays(self, r):
        r = np.asarray(r, dtype=float)
        psi, u, m, nu = self.bg.spl(np.minimum(r, self.R)).T
        out = r > self.R
        if out.any():
            rr = r[out]
            lg = 0.0 if self.mut == 'extlog' else 1.0
            u[out] = -self.k - lg / rr
            psi[out] = psi[out] - self.k * (rr - self.R) - lg * np.log(rr / self.R)
            m[out] = 0.0 if self.mut == 'extm' else m[out]
            nu[out] = np.log(1.0 - 2.0 * m[out] / rr)
        return np.exp(nu), 1.0 / (1.0 - 2.0 * m / r), u, np.exp(2.0 * psi)


class Synth:
    """M(s) = A - s I with A = Q diag(lam) Q^H (Q unitary): det M = prod (lam_k - s), M' = -I, zeros known."""

    def __init__(self, n, zeros, center, rho, seed=11):
        rng = np.random.default_rng(seed)
        bulk = []
        while len(bulk) < n - len(zeros):
            v = 10 ** rng.uniform(-1, 1) * np.exp(2j * np.pi * rng.uniform())
            if abs(v - center) > 20 * rho:
                bulk.append(v)
        self.lam = np.concatenate([np.array(zeros, dtype=complex), np.array(bulk)])
        Q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
        self.A = (Q * self.lam) @ Q.conj().T
        self.n = n

    def assemble(self, s):
        return self.A - s * np.eye(self.n)


def logder_trace(P, s, hrel, rho):
    """tr(M^-1 M') at s, M' by a central difference with step hrel * rho."""
    h = hrel * rho
    M = P.assemble(s)
    Mp = (P.assemble(s + h) - P.assemble(s - h)) / (2 * h)
    return np.trace(np.linalg.solve(M, Mp))


def moments(P, c, rho, K, hrel=1e-3, pmax=2, mutate=None, deriv=None):
    """(mu_0 .. mu_pmax, t) with t the K values of tr(M^-1 M') on the circle."""
    if mutate == 'kcoarse':
        K = 3
    theta = 2 * np.pi * np.arange(K) / K
    if mutate == 'orient':
        theta = -theta
    e = np.exp(1j * theta)
    t = np.empty(K, dtype=complex)
    for j in range(K):
        t[j] = (deriv or logder_trace)(P, c + rho * e[j], hrel, rho)
    if mutate == 'dsign':
        t = -t
    # ds = i rho e^{i theta} d theta, d theta = 2 pi / K (a clockwise circle has d theta < 0)
    dth = 2 * np.pi / K * (-1 if mutate == 'orient' else 1)
    ds = (1j * rho * e * dth) if mutate != 'ds' else (rho * dth * np.ones(K))
    mu = [np.sum((rho * e) ** p * t * ds) / (2j * np.pi) for p in range(pmax + 1)]
    return mu, t


def newton_mode(a, P, label, t0):
    """Bordered Newton from each start; the line format of indep_polar501_ell3.py.  Exit 1 unless every start converges
    (last step < 1e-9 within 30 iterations) and, with --ref, lies within --bar of the reference."""
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    bad = []
    for s0 in [complex(v.replace(' ', '')) for v in a.newton.split(';') if v.strip()]:
        t1 = time.time()
        s, z, hist = P.solve(s0, tol=1e-9, maxit=30, verbose=False, equil=a.equil)
        steps = [abs(hist[0] - s0)] + [abs(hist[i] - hist[i - 1]) for i in range(1, len(hist))]
        conv = steps[-1] < 1e-9
        line = (f"NEWTON {a.tag} {label} equil={'yes' if a.equil else 'no'} mutate={a.mutate} start={s0.real:.6e}{s0.imag:+.6e}i "
                f"converged={'yes' if conv else 'no'} its={len(hist)} s = {s.real:.12e} {s.imag:+.12e}i |ds|={steps[-1]:.1e}")
        if ref is not None:
            line += f" dist_ref={abs(s - ref):.2e} (dRe {(s - ref).real:+.2e}, dIm {(s - ref).imag:+.2e})"
            if not (conv and abs(s - ref) <= a.bar):
                bad.append(f'start {s0}: converged={conv} dist_ref={abs(s - ref):.2e}')
        elif not conv:
            bad.append(f'start {s0}: not converged')
        print(line + f" [{time.time() - t1:.0f}s]", flush=True)
        print("  steps |ds|: " + " ".join(f"{x:.1e}" for x in steps), flush=True)
    print(('FAIL: ' + '; '.join(bad)) if bad else 'ok', flush=True)
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--synth', action='store_true')
    ap.add_argument('--n', type=int, default=400)
    ap.add_argument('--zero', action='append', default=[], help='synthetic zero RE,IM (repeat)')
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=631)
    ap.add_argument('--L', type=float, default=70.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--center', default='0,0')
    ap.add_argument('--rho', type=float, default=1e-3)
    ap.add_argument('--K', type=int, default=16)
    ap.add_argument('--hrel', type=float, default=1e-3)
    ap.add_argument('--count', type=int, default=1)
    ap.add_argument('--ref', default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--bgfile', default=None, help='OwnBG npz (indep_moment532_minibs.py) instead of load_bg(case)')
    ap.add_argument('--rcut', type=float, default=None, help='start of the analytic exterior (default: last node)')
    ap.add_argument('--bgext', default='none', choices=('none', 'yukawa'),
                    help="background beyond its last node: 'none' = the spline's extrapolation (#501, #528, #531), "
                         "'yukawa' = ExtBG's analytic exterior")
    ap.add_argument('--newton', default=None, help='starts separated by ;  -> bordered Newton instead of the moments')
    ap.add_argument('--equil', action='store_true')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    c = complex(*(float(v) for v in a.center.split(',')))
    t0 = time.time()
    if a.synth:
        zs = [complex(*(float(v) for v in z.split(','))) for z in a.zero]
        P = Synth(a.n, zs, c, a.rho)
        label = f"synth n={a.n} zeros={';'.join(a.zero)}"
        smut = None
    else:
        import indep_polar501 as ip
        bg = load_bgfile(a.bgfile) if a.bgfile else ip.load_bg(a.case)
        if a.bgext == 'yukawa':
            bg = ExtBG(bg, a.mutate if a.mutate in EXT_MUTATIONS else None, a.rcut)
        smut = a.mutate if a.mutate in ip.MUTATIONS else None
        P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=smut,
                       drop=tuple(int(v) for v in a.drop.split(',')))
        label = f"case={a.case} ell={a.ell} N={a.N} L={a.L} bgext={a.bgext}"
    mmut = a.mutate if a.mutate in MOMENT_MUTATIONS else None
    if a.mutate and a.mutate not in MOMENT_MUTATIONS + EXT_MUTATIONS and smut is None:
        sys.exit(f"unknown mutation {a.mutate}")
    if a.newton:
        newton_mode(a, P, label, t0)
        return
    mu, t = moments(P, c, a.rho, a.K, hrel=a.hrel, mutate=mmut)
    m0, m1, m2 = mu
    z = (m1 / m0) + (0 if mmut == 'nocenter' else c)
    # moment: the weights (s - c)^p are centered, so mu_p are sums of (z_k - c)^p
    line = (f"MOMENT {a.tag} {label} center={c.real:.9e}{c.imag:+.9e}i rho={a.rho:g} K={a.K} hrel={a.hrel:g} "
            f"mutate={a.mutate}: mu0 = {m0.real:+.6f}{m0.imag:+.2e}i mu1 = {m1.real:+.6e}{m1.imag:+.6e}i "
            f"z = {z.real:.12e} {z.imag:+.12e}i")
    fail = []
    if abs(m0 - a.count) > 0.02:
        fail.append(f'mu0 {m0.real:+.4f}{m0.imag:+.1e}i is not {a.count} within 0.02')
    if a.ref:
        ref = complex(*(float(v) for v in a.ref.split(',')))
        line += f" dist_ref={abs(z - ref):.2e} (dRe {(z - ref).real:+.2e}, dIm {(z - ref).imag:+.2e})"
        if abs(z - ref) > a.bar:
            fail.append(f'|z - ref| = {abs(z - ref):.2e} > bar {a.bar:g}')
    print(line + f" [{time.time() - t0:.0f}s]", flush=True)
    print("  |t_j| max %.3e min %.3e" % (np.abs(t).max(), np.abs(t).min()), flush=True)
    print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
    sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
