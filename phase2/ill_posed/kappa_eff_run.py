"""
kappa_eff(l, gamma) of the phantom star, the computation of phase2/nonradial/kappa_eff.py with the output folder chosen on
the command line (so the stored l = 2, 4, 5, 6 files are not overwritten) and the analytic pieces built from exact rationals.

Same star (omega 0.7603, eps = -1), same PolarProblem (rtol 1e-10), same 31 log-spaced gamma in [1e-4, 150], same map
    kappa = ((s^2 + V_Z - g_x) - g q) / (q - g),   Psi^ = (d_x - g) Z,   g = d_x ln psi0,   kappa_c = -g,
and the same printed line and CSV columns as kappa_eff.py. Differences from kappa_eff.py:
  * g, g_x, V_Z, kappa_c are evaluated at R from the exact coefficients of chi (Fractions, mpmath 60 digits), not from a sympy
    cancel/simplify of the rational functions (sympy takes about 3 min at l = 40 for the V_Z = g^2 + g_x check alone);
  * V_Z - g^2 - g_x = 0 is a check that stops the run (exit 3) when it exceeds 1e-40 |V_Z|;
  * --mutate=NAME breaks one piece of the interface, --idx=i,j,.. runs a subset of the 31 gamma.

    python kappa_eff_run.py l [--w=0.7603] [--outdir=DIR] [--idx=0,8,16] [--mutate=NAME] [--rtol=1e-10]

NAME: qsign (q_int -> -q_int before the map), nog (g and g_x dropped from the map, Psi^ = Z_x), qext (the exterior's own q
in place of q_int), wrongnull (the wrong singular vector of the scalar match), vz (Regge-Wheeler potential for V_Z).
Writes DIR/kappa_eff_l{l}_w{w}.csv (default DIR = the current directory); the text goes to stdout, the time per gamma to stderr.
"""
import sys, os, time
from fractions import Fraction
from math import factorial
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'nonradial'))
import background as B
from polar_solver import PolarProblem

mp.mp.dps = 60
MUTS = ('qsign', 'nog', 'qext', 'wrongnull', 'vz')
GAMMAS = np.logspace(-4, np.log10(150), 31)
HEADER = 'gamma,s_absM,q_int,q_ext,kappa_eff,kappa_ext,kappa_c,svratio'


def chi_coeffs(l):
    """Coefficients of chi(r) (DG eq. 55, M = -1): c_n r^n, n = 1..l+2, as exact Fractions."""
    out = {}
    for n in range(1, l + 3):
        num = (n - 2) * ((n - 4) * l * (l + 1) + n - 1) * factorial(l + n - 2)
        den = 2**n * factorial(n - 1)**2 * factorial(l - n + 2)
        out[n] = Fraction(num, den)
    return out


def background_functions(l, R, mut=None):
    """(g, g_x, V_Z, V_Z - g^2 - g_x) at r = R, |M| = 1, as mpf. psi0 = chi/(c r - 6), g = f psi0_r/psi0, g_x = f g_r."""
    R = mp.mpf(R)
    cf = {n: mp.mpf(c.numerator) / c.denominator for n, c in chi_coeffs(l).items()}
    chi = sum(c * R**n for n, c in cf.items())
    d1 = sum(c * n * R**(n - 1) for n, c in cf.items())
    d2 = sum(c * n * (n - 1) * R**(n - 2) for n, c in cf.items())
    c = (l + 2) * (l - 1)
    f = 1 + 2 / R
    fp = -2 / R**2
    a = d1 / chi - c / (c * R - 6)
    ap = d2 / chi - (d1 / chi)**2 + c**2 / (c * R - 6)**2
    g = f * a
    gx = f * (fp * a + f * ap)
    lam = mp.mpf(c) / 2
    M = -1
    V = 2 * f * (lam**2 * R**2 * ((lam + 1) * R + 3 * M) + 9 * M**2 * (lam * R + M)) / (R**3 * (lam * R + 3 * M)**2)
    if mut == 'vz':
        V = f * ((c + 2) / R**2 - 6 * M / R**3)
    return g, gx, V, V - g * g - gx


class MutProblem(PolarProblem):
    def interior_zerilli(self, s):
        Y, _ = self.regular_plane(s)
        S, _ = self.scalar_plane(s)
        Ps = np.eye(4) - S @ np.linalg.pinv(S)
        _, sv, vt = np.linalg.svd(Ps @ Y[2:, :])
        c = vt[0]
        met = Y[:2, :] @ c
        return np.linalg.solve(self.moncrief(self.rm), met), sv


def kap(q, s, G, Gx, V):
    return ((s * s + V - Gx) - G * q) / (q - G)


def main(argv):
    pos = [a for a in argv if not a.startswith('--')]
    opt = dict(a[2:].split('=', 1) for a in argv if a.startswith('--') and '=' in a)
    l = int(pos[0])
    w = float(opt.get('w', 0.7603))
    mut = opt.get('mutate')
    rtol = float(opt.get('rtol', 1e-10))
    outdir = opt.get('outdir', '.')
    idx = [int(i) for i in opt['idx'].split(',')] if 'idx' in opt else list(range(len(GAMMAS)))
    if mut is not None and mut not in MUTS:
        raise SystemExit(f"unknown mutation {mut}, use one of {MUTS}")

    st = B.solve_star(w, -1)
    P = (MutProblem if mut == 'wrongnull' else PolarProblem)(st, l, rtol=rtol)
    Mabs = abs(P.Mext)
    R = P.rm / Mabs
    g, gx, V, res = background_functions(l, R, mut)
    G, Gx, Vf = float(g), float(gx), float(V)
    kc = -G
    print(f"check V_Z - g^2 - g_x = 0: {mp.nstr(res, 3)}")
    if abs(res) > mp.mpf(10)**-40 * abs(V):
        print("FAIL: V_Z is not g^2 + g_x at R"); sys.exit(3)
    print(f"phantom w={w} l={l}: |M|={Mabs:.6f} r_m={P.rm:.3f} R=r_m/|M|={R:.2f}  kappa_c(R)={kc:.6e}  -(l+1)/R={-(l+1)/R:.6e}")
    rows = []
    for i in idx:
        t0 = time.time()
        gam = GAMMAS[i]
        zz, sv = P.interior_zerilli(gam)
        fm = 1 - 2 * P.Mext / P.rm
        q_int = fm * zz[1] / zz[0] * Mabs
        q_ext = P.zerilli_q(gam) * Mabs
        sM = gam * Mabs
        if mut == 'qsign':
            q_int = -q_int
        qm = q_ext if mut == 'qext' else q_int
        Gm, Gxm = (0.0, 0.0) if mut == 'nog' else (G, Gx)
        ki, ke = kap(qm, sM, Gm, Gxm, Vf), kap(q_ext, sM, Gm, Gxm, Vf)
        rows.append((gam, sM, q_int, q_ext, ki, ke, kc, sv[-1] / sv[0]))
        print(f"  gamma={gam:9.3e} (s|M|={sM:.3e})  q_int={q_int:+.6e} q_ext={q_ext:+.6e}  kappa_eff={ki:+.6e}  "
              f"kappa_ext={ke:+.6e}  kappa_c={kc:+.4e}  (scalar-match sv ratio {sv[-1]/sv[0]:.1e})", flush=True)
        print(f"  l={l} i={i} gamma={gam:.3e}: {time.time() - t0:.1f} s", file=sys.stderr, flush=True)
    os.makedirs(outdir, exist_ok=True)
    np.savetxt(os.path.join(outdir, f'kappa_eff_l{l}_w{w}.csv'), np.array(rows), delimiter=',', header=HEADER, comments='')


if __name__ == '__main__':
    main(sys.argv[1:])
