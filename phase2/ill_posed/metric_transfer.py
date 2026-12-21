"""
Metric perturbation of the exact modes against Psihat (#108, statement F of RESULTS.md).  Design: metric_transfer.md.

The chain Psihat -> Psi_Z -> (K, H0, H1, H2) of the e^{-omega x}-modes of dg_proof Theorem 1 is done exactly over Q(r)
(sympy).  Every profile is e^{-omega x} times a rational function of r; the constant 2^k is dropped on both sides of every ratio.
The linearised Einstein residual is computed by own code (explicit coordinates, own Christoffel/Ricci expansion), which shares
nothing with dg_proof's Zerilli machinery.

  PL1  independent delta-R of g0 + eps h: zero on h = L_xi g0 (arbitrary T, R, S, M symbolic); non-zero on a non-gauge h.
  PL2  static l = 2 tidal solution found from the residual equations, M = -1 and +1, through (9) and (3); static Zerilli eq.
  PL3  fit and verdict on planted sequences 2(1+l)^1.7 and exp(0.9 l)/2.
  C1   Psi_Z = -A Psihat / omega^2 equals r/(c r - 6) (the pole of Psi_DG at r_s), exact, every row.
  C2   chain output equals the closed forms K = -L/12, H0 = H2 = (k/24)(L r + 6) r/(r+2), Ht1 = -H2, also as identities in c.
  C3   the nine radial equations of PL1's routine vanish on the chain, s = +omega and -omega, l = 2..12, then c symbolic.
  C4   (9) on (K, H2) returns Psi_Z; A* Psi_Z returns Psihat.
  C5   the corrected zeta forms (nv1) of zerilli_gauge_rs.md R.7 equal (3).
  C6   no metric profile has a pole on [0, oo); the pole of Psi_Z at r_s is the only one.
  C7   norms: exact ||K||, quadrature against two rules, Psihat's norm against modes.norm_psihat.
  C8   the verdict rule on the planted sequences.
  C9   the lower ratio from the time-dependent profiles equals its closed form.
Mutations (--mutate=NAME runs rows l = 2, 3 only; --suite runs the clean run (--quick) and every mutation, each in its own process):
  vsign omega zmK zmH2 zmH1 h1sign inv9 nv1h1 nv1h2 pole jac fitlog vrule nodiv gauge tidal
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import modes as MD
from chk import Checker

EXPECT = {
    'vsign': ['C1', 'C3', 'C4'], 'omega': ['C1'], 'zmK': ['C2', 'C3'], 'zmH2': ['C2', 'C3'], 'zmH1': ['C2', 'C3'],
    'h1sign': ['C2', 'C3'], 'inv9': ['C4'], 'nv1h1': ['C5'], 'nv1h2': ['C5'], 'pole': ['C3', 'C6'], 'jac': ['C7'],
    'fitlog': ['PL3'], 'vrule': ['C8'], 'nodiv': ['C9'], 'gauge': ['PL1'], 'tidal': ['PL2'],
}

ap = argparse.ArgumentParser()
ap.add_argument('--mutate', default='')
ap.add_argument('--suite', action='store_true')
ap.add_argument('--quick', action='store_true', help='rows l = 2..12 only (no extension rows, no real-data fit)')
ap.add_argument('--jsonl', default='')
args = ap.parse_args()
MUTS = set(args.mutate.split(',')) - {''}
bad = MUTS - set(EXPECT)
if bad:
    sys.exit('unknown mutation ' + ','.join(sorted(bad)))

mp.mp.dps = 50
LS = list(range(2, 13))
LX = [] if args.quick else [16, 20, 24, 32, 40]
ALL = [2, 3] if MUTS else LS + LX
TAUS = {'1': 1, '3': 3, 'inf': None}

# ---------------------------------------------------------------------------------------------- independent delta-R
t, r, th, ph, eps, u = sp.symbols('t r theta phi epsilon u')
Msym, Ls, ssym = sp.symbols('M L s')
X = [t, r, th, ph]
PF = sp.Function('P')(th)
SN = 2 * u / (1 + u**2)
CS = (1 - u**2) / (1 + u**2)
COT = CS / SN


def background(M):
    f = 1 - 2 * M / r
    return sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th)**2)


def dricci(g0, h):
    """Coefficient of eps in the Ricci tensor of g0 + eps h (Christoffels and Ricci expanded to first order)."""
    g0i = g0.inv()
    gi = g0i - eps * g0i * h * g0i
    g = g0 + eps * h
    G = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                s = 0
                for d in range(4):
                    s += gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                G[a][b][c] = G[a][c][b] = s / 2
    G0 = [[[sp.simplify(G[a][b][c].subs(eps, 0)) for c in range(4)] for b in range(4)] for a in range(4)]
    G1 = [[[sp.diff(G[a][b][c], eps).subs(eps, 0) for c in range(4)] for b in range(4)] for a in range(4)]
    R1 = sp.zeros(4, 4)
    for b in range(4):
        for d in range(b, 4):
            s = 0
            for a in range(4):
                s += sp.diff(G1[a][b][d], X[a]) - sp.diff(G1[a][a][b], X[d])
                for e in range(4):
                    s += (G0[a][a][e] * G1[e][b][d] + G1[a][a][e] * G0[e][b][d]
                          - G0[a][d][e] * G1[e][a][b] - G1[a][d][e] * G0[e][a][b])
            R1[b, d] = R1[d, b] = s
    return R1


def lie(g0, xi, wrong=False):
    """L_xi g0 for contravariant xi; wrong flips the sign of the g0 d(xi) terms (mutation gauge)."""
    sg = -1 if wrong else 1
    h = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            s = 0
            for k in range(4):
                s += xi[k] * sp.diff(g0[m, n], X[k]) + sg * (g0[k, n] * sp.diff(xi[k], X[m]) + g0[m, k] * sp.diff(xi[k], X[n]))
            h[m, n] = s
    return h


def legendre_reduce(e):
    """Replace d^n P/dtheta^n (n >= 2) by P' and P through P'' = -cot P' - L P."""
    p2 = -sp.cos(th) / sp.sin(th) * sp.diff(PF, th) - Ls * PF
    for _ in range(12):
        ders = [d for d in e.atoms(sp.Derivative) if d.expr == PF and d.derivative_count >= 2]
        if not ders:
            return e
        n = max(d.derivative_count for d in ders)
        e = e.subs(sp.Derivative(PF, (th, n)), sp.diff(p2, th, n - 2) if n > 2 else p2)
    raise RuntimeError('legendre_reduce did not terminate')


def zero_numer(x):
    """Expanded numerator of x over a common denominator: zero iff x = 0 (cheaper than cancel for zero tests)."""
    return sp.expand(sp.numer(sp.together(x)))


def reduce_components(R1, E=None, jets=None, full=True):
    """Each component as a*P + b*P' with a, b rational in u = tan(theta/2) (exact in theta); phph divided by sin^2.
    full=False returns the expanded numerators instead of cancelled forms (zero tests only)."""
    p0, p1 = sp.symbols('p0 p1')
    comp = {'tt': R1[0, 0], 'tr': R1[0, 1], 'rr': R1[1, 1], 'tth': R1[0, 2], 'rth': R1[1, 2], 'thth': R1[2, 2],
            'phph': R1[3, 3] / sp.sin(th)**2}
    out = {}
    for k, v in comp.items():
        e = sp.expand(v / E if E is not None else v)
        e = legendre_reduce(e)
        e = e.subs(sp.Derivative(PF, th), p1).subs(PF, p0)
        e = e.subs({sp.sin(2 * th): 2 * SN * CS, sp.cos(2 * th): CS**2 - SN**2})
        e = e.subs({sp.tan(th): SN / CS, sp.cot(th): CS / SN}).subs({sp.sin(th): SN, sp.cos(th): CS})
        e = sp.expand(e)
        if jets:
            e = e.subs(jets)
        simp = sp.cancel if full else zero_numer
        out[k] = (simp(e.coeff(p0, 1)), simp(e.coeff(p1, 1)))
    return out


def derive_rw_equations():
    """The nine radial equations of delta R_ab = 0 for the e^{st} even RW-gauge ansatz, M symbolic."""
    M = Msym
    g0 = background(M)
    f = 1 - 2 * M / r
    Kf, H0f, H1f, H2f = [sp.Function(n)(r) for n in ('K', 'H0', 'H1', 'H2')]
    E = sp.exp(ssym * t)
    h = sp.zeros(4, 4)
    h[0, 0] = f * H0f * PF * E
    h[0, 1] = h[1, 0] = H1f * PF * E
    h[1, 1] = H2f * PF * E / f
    h[2, 2] = r**2 * Kf * PF * E
    h[3, 3] = r**2 * sp.sin(th)**2 * Kf * PF * E
    R1 = dricci(g0, h)
    sub = {}
    for F, nm in ((Kf, 'K'), (H0f, 'H0'), (H1f, 'H1'), (H2f, 'H2')):
        sub[sp.Derivative(F, (r, 2))] = sp.Symbol(nm + '_2')
        sub[sp.Derivative(F, r)] = sp.Symbol(nm + '_1')
        sub[F] = sp.Symbol(nm + '_0')
    comps = reduce_components(R1, E, sub)
    EQ = {}
    for k, (a, b) in comps.items():
        if k in ('tt', 'tr', 'rr'):
            assert b == 0 and sp.cancel(sp.diff(a, u)) == 0, k
            EQ[k + '_P'] = a
        elif k in ('tth', 'rth'):
            assert a == 0 and sp.cancel(sp.diff(b, u)) == 0, k
            EQ[k + '_dP'] = b
        else:
            c = sp.cancel(b / COT)
            assert sp.cancel(sp.diff(a, u)) == 0 and sp.cancel(sp.diff(c, u)) == 0, k
            EQ[k + '_P'] = a
            EQ[k + '_cotdP'] = c
    return EQ


def residuals(EQ, M, L, s, jets):
    """jets: name -> (X, X', X'') as functions of r (e^{-omega x} stripped); the equations are linear and homogeneous."""
    sub = {Msym: M, Ls: L, ssym: s}
    for nm, (a, b, c) in jets.items():
        sub[sp.Symbol(nm + '_0')] = a
        sub[sp.Symbol(nm + '_1')] = b
        sub[sp.Symbol(nm + '_2')] = c
    return {k: sp.cancel(e.subs(sub, simultaneous=True)) for k, e in EQ.items()}


# ---------------------------------------------------------------------------------------------- the chain
def Q(fr):
    return sp.Rational(fr.numerator, fr.denominator)


def poly(cs):
    return sum(Q(a) * r**i for i, a in enumerate(cs))


def Dop(w, M):
    f = 1 - 2 * M / r
    return lambda R: sp.cancel(sp.diff(R, r) - w / f * R)


def zm_maps(Rz, w, lam, M):
    """DG06 (3): K = F_D psi + f psi_r, H1/s = h psi + r psi_r, H2 = d_r[f (h psi + r psi_r)] - K (profiles of e^{-wx})."""
    f = 1 - 2 * M / r
    D = Dop(w, M)
    c6 = 7 if 'pole' in MUTS else 6
    FD = (lam * (lam + 1) * r**2 + 3 * lam * M * r + c6 * M**2) / (r**2 * (lam * r + 3 * M))
    h = (lam * r**2 - 3 * lam * r * M - 3 * M**2) / ((r - 2 * M) * (lam * r + 3 * M))
    DR = D(Rz)
    RK = sp.cancel((0 if 'zmK' in MUTS else FD * Rz) + f * DR)
    RH1o = sp.cancel((0 if 'zmH1' in MUTS else h * Rz) + r * DR)
    hh = h * Rz + r * DR
    RH2 = sp.cancel(D(sp.cancel(f * hh)) - (0 if 'zmH2' in MUTS else RK))
    return RK, RH1o, RH2


def inv9(RK, RH2, w, lam, M):
    D = Dop(w, M)
    t1 = r * (r - 2 * M) / ((lam + 1) * (lam * r + 3 * M)) * (RH2 - r * D(RK))
    t2 = 0 if 'inv9' in MUTS else r * RK / (lam + 1)
    return sp.cancel(t1 + t2)


def nv1_maps(Rz, w, lam, M):
    """The corrected zeta forms, zerilli_gauge_rs.md R.7 (not the printed ones); H1 returned divided by s."""
    mu = -2 * M
    D = Dop(w, M)
    Z = sp.cancel((2 * lam * r - 3 * mu) * Rz)
    z1 = D(Z)
    z2 = D(z1)
    d = 2 * lam * r - 3 * mu
    K = ((mu + r) * r * z1 + (lam * r - mu) * Z) / (r**2 * d)
    H1o = (2 * r * (r + mu) * z1 + mu * Z) / (2 * (r + mu) * d)
    if 'nv1h1' in MUTS:
        H1o = H1o * 2 / r
    sg = 1 if 'nv1h2' in MUTS else -1
    H2 = (r + mu) * z2 / d - (4 * lam * r**2 + 6 * lam * mu * r - 3 * mu**2) * z1 / (2 * r * d**2) \
        + sg * (3 * mu**2 - 6 * lam * mu * r + 4 * lam**2 * r**2) * Z / (2 * r**2 * d**2)
    return sp.cancel(K), sp.cancel(H1o), sp.cancel(H2)


def chain(l):
    c = MD.cc(l)
    k = MD.kk(l)
    L = c + 2
    lam = sp.Rational(c, 2)
    M = sp.Integer(-1)
    w = Q(MD.omega(l)) + (1 if 'omega' in MUTS else 0)
    f = 1 + 2 / r
    chi = poly(MD.chi_coeffs(l))
    Pi = poly(MD.pi_coeffs(l))
    Rh = sp.cancel(r**4 * Pi / chi)
    g = sp.cancel(f * (sp.diff(chi, r) / chi - sp.Rational(c) / (c * r - 6)))
    sg = -1 if 'vsign' in MUTS else 1
    AP = sp.cancel(f * sp.diff(Rh, r) - w * Rh + sg * g * Rh)
    RZ = sp.cancel(-AP / w**2)
    RK, RH1o, RH2 = zm_maps(RZ, w, lam, M)
    RH1t = (-1 if 'h1sign' in MUTS else 1) * w * RH1o
    return dict(l=l, c=c, k=k, L=L, lam=lam, M=M, w=w, f=f, g=g, sg=sg, Rh=Rh, RZ=RZ, RK=RK, RH1o=RH1o,
                RH1t=sp.cancel(RH1t), RH2=RH2)


def astar(R, ch):
    return sp.cancel(-ch['f'] * sp.diff(R, r) + ch['w'] * R + ch['sg'] * ch['g'] * R)


def closed_forms(c, w=None):
    c = sp.sympify(c)
    L = c + 2
    k = c * (c + 2) / 6
    RK = -L / 12
    RH2 = k / 24 * (L * r + 6) * r / (r + 2)
    RH1o = -(L * r + 6) * r / (12 * (r + 2))
    return RK, RH2, RH1o


def jets_of(w, R, M=sp.Integer(-1)):
    D = Dop(w, M)
    R1 = D(R)
    return (R, R1, D(R1))


def count_roots_nonneg(R):
    num, den = sp.fraction(sp.cancel(R))
    p = sp.Poly(den, r)
    return 0 if p.degree() == 0 else p.count_roots(0, sp.oo)


# ---------------------------------------------------------------------------------------------- numerics
def lam_mp(expr):
    return sp.lambdify(r, expr, 'mpmath')


def breakpoints(w):
    rsc = 2 / mp.sqrt(w)
    return [0] + [rsc * s for s in (0.5, 1, 2, 4, 8, 16, 32, 64)] + [mp.inf]


def integ(F, w, vol=None, method='tanh-sinh', pts=None):
    pts = pts or breakpoints(w)

    def g(rr):
        jac = 1 if 'jac' in MUTS else rr / (rr + 2)
        return F(rr)**2 * mp.exp(-2 * w * MD.x_of(rr)) * jac * (vol(rr) if vol else 1)
    return mp.quad(g, pts, method=method)


def vol2(rr):
    return rr**2 * mp.sqrt(1 + 2 / rr)


def mpw(w):
    return mp.mpf(w.p) / w.q


def row_numbers(ch, with_extra=True):
    """Norm ratios of the profiles of one mode against ||Psihat||_{L2(dx)} (2^k dropped on both sides)."""
    l = ch['l']
    w = mpw(ch['w'])
    f = ch['f']
    nP = MD.norm_psihat(l)
    out = {'l': l, 'w': w}
    prof = {'K': ch['RK'], 'H2': ch['RH2'], 'H1': ch['RH1t']}
    fn = {k: lam_mp(v) for k, v in prof.items()}
    n1 = {k: mp.sqrt(integ(F, w)) for k, F in fn.items()}
    out['nK'], out['nH2'], out['nH1'] = n1['K'] / nP, n1['H2'] / nP, n1['H1'] / nP
    out['norm_raw'] = n1
    if with_extra:
        n2 = {k: mp.sqrt(integ(F, w, vol2)) for k, F in fn.items()}
        out['nK_v'], out['nH2_v'] = n2['K'] / nP, n2['H2'] / nP
        fx = {k: lam_mp(sp.cancel(f * sp.diff(v, r) - ch['w'] * v)) for k, v in prof.items() if k != 'H1'}
        gx = {k: integ(fx[k], w) for k in fx}
        den = nP**2 + mp.quad(lambda rr: MD.psihat_unnorm(l, rr)**2 * MD.w_of(l, rr)**2 * rr / (rr + 2), breakpoints(w))
        a = n1['K']**2 + 2 * n1['H2']**2 + gx['K'] + 2 * gx['H2']
        out['rho5'] = mp.sqrt(a / den)
    nK, nH2, nH1 = out['nK'], out['nH2'], out['nH1']
    s0 = nK**2 + 2 * nH2**2
    out['rho1'] = mp.sqrt(s0)
    out['rho2'] = mp.sqrt(s0 + w**2 * nH1**2 / (1 + ch['L']))
    out['rho3'] = mp.sqrt(s0 + w**2 * nH1**2)
    if with_extra:
        out['rho4'] = mp.sqrt(nK_v2(out))
    for key, tau in TAUS.items():
        tt = mp.mpf(1) if tau is None else mp.tanh(tau)
        out['rhoL' + key] = mp.sqrt(s0 + tt**2 * nH1**2)
    return out


def nK_v2(out):
    return out['nK_v']**2 + 2 * out['nH2_v']**2


def rho_lower_direct(out, tau):
    """N(t0)/||Psihat(t0)|| from the time-dependent profiles: K, H0, H2 ~ cosh(w t), H1 ~ sinh(w t), Psihat ~ cosh(w t)."""
    w = out['w']
    t0 = mp.mpf(tau) / w
    N = mp.sqrt(mp.cosh(w * t0)**2 * (out['nK']**2 + 2 * out['nH2']**2) + mp.sinh(w * t0)**2 * out['nH1']**2)
    den = mp.mpf(1) if 'nodiv' in MUTS else mp.cosh(w * t0)
    return N / den


# ---------------------------------------------------------------------------------------------- fits
def fit(ls, rho, kind):
    ls = np.array(ls, float)
    y = np.log(np.array([float(v) for v in rho]))
    xx = np.log(ls) if 'fitlog' in MUTS else np.log(1 + ls)
    if kind == 'F5':
        p = (y[-1] - y[0]) / (xx[-1] - xx[0])
        return p, y[0] - p * xx[0], 0.0
    if kind == 'F7':
        A = np.stack([np.ones_like(xx), xx, 1 / (1 + ls)], 1)
        co = np.linalg.lstsq(A, y, rcond=None)[0]
        return co[1], co[0], co[2]
    A = np.stack([np.ones_like(xx), xx], 1)
    wt = np.sqrt(ls) if kind == 'F6' else np.ones_like(ls)
    co = np.linalg.lstsq(A * wt[:, None], y * wt, rcond=None)[0]
    return co[1], co[0], 0.0


FITS = {'F1': (2, 12), 'F2': (4, 12), 'F3': (6, 12), 'F4': (8, 12), 'F5': (2, 12), 'F6': (2, 12), 'F7': (2, 12)}


def all_fits(rows):
    """rows: dict l -> rho.  Returns {id: (p, lnC, a)} on l <= 12 only."""
    out = {}
    for k, (lo, hi) in FITS.items():
        ls = [l for l in LS if lo <= l <= hi]
        if k == 'F5':
            ls = [lo, hi]
        out[k] = fit(ls, [rows[l] for l in ls], k)
    return out


def predict(co, l):
    p, lc, a = co
    xx = math.log(l) if 'fitlog' in MUTS else math.log(1 + l)
    return lc + p * xx + a / (1 + l)


def verdict(rows, lx, allrows):
    """rows: dict l -> rho over LS + lx (floats or mp).  polynomial | exponential | undetermined, with the numbers."""
    fits = all_fits(rows)
    worst = 0.0
    for k in ('F1', 'F2', 'F3', 'F4', 'F7'):
        for l in lx:
            worst = max(worst, abs(predict(fits[k], l) - math.log(float(rows[l]))))
    poly_ok = worst <= math.log(1.5)
    ratio = float(rows[40]) / float(rows[12])
    xs = [l for l in allrows if l >= 12]
    y = np.log([float(rows[l]) for l in xs])

    def rss(x):
        A = np.stack([np.ones_like(x), x], 1)
        co = np.linalg.lstsq(A, y, rcond=None)[0]
        return float(np.sum((A @ co - y)**2))
    rss_lin, rss_log = rss(np.array(xs, float)), rss(np.log(1 + np.array(xs, float)))
    if poly_ok:
        v = 'polynomial'
    elif ratio >= 1e3 and ((rss_lin > rss_log) if 'vrule' in MUTS else (rss_lin < rss_log)):
        v = 'exponential'
    else:
        v = 'undetermined'
    return v, fits, worst, ratio, rss_lin, rss_log


# ---------------------------------------------------------------------------------------------- suite
def run_suite():
    me = os.path.abspath(__file__)
    todo = [''] + list(EXPECT)
    bad = 0
    for m in todo:
        t0 = time.time()
        cmd = [sys.executable, '-u', me, '--quick'] + (['--mutate=' + m] if m else [])
        p = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS='1'))
        fails = [mm.group(1) for mm in re.finditer(r'^FAIL  (\S+)', p.stdout, re.M)]
        if not m:
            ok = p.returncode == 0 and not fails
            print(f"{'PASS' if ok else 'FAIL'}  suite clean run: exit {p.returncode}, failed checks {fails}  [{time.time() - t0:.0f}s]", flush=True)
        else:
            missing = [e for e in EXPECT[m] if not any(f == e or f.startswith(e) for f in fails)]
            ok = p.returncode == 1 and not missing
            print(f"{'PASS' if ok else 'FAIL'}  suite --mutate={m}: exit {p.returncode}, fires {sorted(set(fails))[:6]}, "
                  f"required {EXPECT[m]}, missing {missing}  [{time.time() - t0:.0f}s]", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-800:])
        bad += not ok
    print(f"\nsuite: {len(todo) - bad}/{len(todo)} as required" + ('' if not bad else f", {bad} NOT"))
    sys.exit(1 if bad else 0)


# ---------------------------------------------------------------------------------------------- main
def main():
    ck = Checker()
    t00 = time.time()
    print(f"metric_transfer.py  mutate={sorted(MUTS) or '-'}  quick={args.quick}  rows {ALL}\n", flush=True)

    # ---- PL1 and the nine equations
    tag = lambda: f"[{time.time() - t00:.0f}s]"
    g0 = background(Msym)
    Eg = sp.exp(ssym * t)
    fun = {n: sp.Function(n)(r) for n in 'TRSF'}
    jsub = {}
    for n, F in fun.items():
        for k in range(4, 0, -1):
            jsub[sp.Derivative(F, (r, k))] = sp.Symbol(f'{n}_{k}')
        jsub[F] = sp.Symbol(f'{n}_0')
    xi = [Eg * fun['T'] * PF, Eg * fun['R'] * PF, Eg * fun['S'] * sp.diff(PF, th), 0]
    hg = lie(g0, xi, wrong='gauge' in MUTS)
    cg = reduce_components(dricci(g0, hg), Eg, jsub, full=False)
    ok = all(a == 0 and b == 0 for a, b in cg.values())
    ck('PL1 delta R of h = L_xi g0 vanishes: 7 components, xi = e^{st}(T P, R P, S P\', 0), T, R, S, s, M symbolic, exact in theta', ok, tag())
    hn = hg.copy()
    hn[0, 0] += (1 - 2 * Msym / r) * fun['F'] * PF * Eg
    cn = reduce_components(dricci(g0, hn), Eg, jsub, full=False)
    ck('PL1m delta R of a non-gauge h is not zero (F arbitrary)', any(a != 0 or b != 0 for a, b in cn.values()), tag())
    try:
        EQ = derive_rw_equations()
        ck('PL1e nine radial equations extracted; structure P, P\', cot P\' exact in theta', len(EQ) == 9, tag())
    except AssertionError as e:
        ck('PL1e nine radial equations extracted', False, f'structure assertion {e}')
        EQ = None
    if EQ is None:
        ck.done()

    # ---- PL2 tidal
    def Vz(lam, M):
        f = 1 - 2 * M / r
        return 2 * f * (lam**2 * (lam + 1) * r**3 + 3 * lam**2 * M * r**2 + 9 * lam * M**2 * r + 9 * M**3) / (r**3 * (lam * r + 3 * M)**2)
    okall = True
    detail = []
    for Mv in (sp.Integer(-1), sp.Integer(1)):
        lam = sp.Integer(2)
        a0, a1, a2, b0, b1, b2 = A6 = sp.symbols('a0 a1 a2 b0 b1 b2')
        H = a0 + a1 * r + a2 * r**2
        K = b0 + b1 * r + b2 * r**2
        jets = {'H0': (H, sp.diff(H, r), sp.diff(H, r, 2)), 'H2': (H, sp.diff(H, r), sp.diff(H, r, 2)),
                'K': (K, sp.diff(K, r), sp.diff(K, r, 2)), 'H1': (0, 0, 0)}
        res = residuals(EQ, Mv, 6, 0, jets)
        eqs = []
        for v in res.values():
            eqs += sp.Poly(sp.expand(sp.numer(sp.together(v))), r).all_coeffs()
        sol = sp.solve(eqs, list(A6), dict=True)
        good = len(sol) == 1 and len(set(A6) - set(sol[0])) == 1
        if good:
            s1 = sp.solve(eqs + [a2 - 1], list(A6), dict=True)
            good = len(s1) == 1
        if good:
            Hr, Kr = H.subs(s1[0]), K.subs(s1[0])
            kc = (r**2 - Mv**2) if 'tidal' in MUTS else (r**2 - 2 * Mv**2)
            good = sp.cancel(Hr - r * (r - 2 * Mv)) == 0 and sp.cancel(Kr - kc) == 0
        okall &= good
        detail.append(f"M={Mv}: {'one family, a = 1 gives H = r(r-2M), K = r^2-2M^2' if good else 'not as expected'}")
        if not good:
            continue
        psi = inv9(Kr, Hr, 0, lam, Mv)
        z = sp.cancel(sp.diff(psi, r) * (1 - 2 * Mv / r))
        zeq = sp.cancel((1 - 2 * Mv / r) * sp.diff(z, r) - Vz(lam, Mv) * psi)
        RK2, RH1o2, RH2b = zm_maps(psi, 0, lam, Mv)
        rt = sp.cancel(RK2 - Kr) == 0 and sp.cancel(RH2b - Hr) == 0 and RH1o2 is not None
        detail.append(f"psi = {sp.factor(psi)}; static Zerilli residual {zeq}; (3) o (9) = id {rt}")
        okall &= (zeq == 0) and rt
    ck('PL2 static l = 2 tidal solutions (M = -1, +1) from the residual equations; (9) then (3) returns them; psi solves the static Zerilli equation',
       okall, '; '.join(detail))
    lam = sp.Integer(2)
    Hb = r * (r + 2)
    jb = {'H0': (Hb + 1, sp.diff(Hb, r), sp.diff(Hb, r, 2)), 'H2': (Hb, sp.diff(Hb, r), sp.diff(Hb, r, 2)),
          'K': (r**2 - 2, 2 * r, 2), 'H1': (0, 0, 0)}
    rb = residuals(EQ, sp.Integer(-1), 6, 0, jb)
    ck('PL2n a tidal pair with H0 != H2 fails the residual', any(v != 0 for v in rb.values()))
    d = mp.mpf(0)
    for xq in (sp.Rational(7, 10), sp.Rational(29, 10), sp.Integer(11)):
        mine = mp.mpf(str(sp.N(Vz(sp.Integer(2), sp.Integer(-1)).subs(r, xq), 45)))
        lib = MD.Vzer(2, mp.mpf(xq.p) / xq.q)
        d = max(d, abs(mine / lib - 1))
    ck('PL2v typed Zerilli potential equals modes.Vzer, l = 2, M = -1', d < 1e-30, f'worst rel {mp.nstr(d, 2)}')

    # ---- PL3 fit on planted sequences
    pl_rows = {l: 2 * (1 + l)**1.7 for l in LS + [16, 20, 24, 32, 40]}
    ex_rows = {l: 0.5 * math.exp(0.9 * l) for l in LS + [16, 20, 24, 32, 40]}
    LXP = [16, 20, 24, 32, 40]
    fp = all_fits(pl_rows)
    perr = max(abs(fp[k][0] - 1.7) for k in fp)
    ck('PL3a planted 2(1+l)^1.7: p = 1.7 in F1-F7 to 1e-9', perr < 1e-9, f'worst |p - 1.7| {perr:.1e}')
    vp, _, wp, _, _, _ = verdict(pl_rows, LXP, LS + LXP)
    ve, _, we, rt_, rl, rg = verdict(ex_rows, LXP, LS + LXP)
    ck('C8 verdict on planted sequences: power law -> polynomial, exponential -> exponential', vp == 'polynomial' and ve == 'exponential',
       f'power law {vp} (worst extrapolation {wp:.1e}); exp {ve} (extrapolation {we:.1f}, ratio {rt_:.1e}, rss lin {rl:.1e} / log {rg:.1e})')

    # ---- rows
    rows, allout = {}, {}
    mp.mp.dps = 50
    c2sym_done = False
    for l in ALL:
        t0 = time.time()
        try:
            ch = chain(l)
        except Exception as e:
            ck(f'C1 l = {l}: chain', False, f'exception {type(e).__name__}: {e}')
            continue
        c, w, lam, M = ch['c'], ch['w'], ch['lam'], ch['M']
        ck(f'C1 l = {l}: Psi_Z = -A Psihat/omega^2 equals r/(c r - 6) exactly', sp.cancel(ch['RZ'] - r / (c * r - 6)) == 0)
        cK, cH2, cH1 = closed_forms(c)
        ck(f'C2 l = {l}: K, H0 = H2, H1 profile equal the closed forms; Ht1 = -H2', sp.cancel(ch['RK'] - cK) == 0 and sp.cancel(ch['RH2'] - cH2) == 0
           and sp.cancel(ch['RH1o'] - cH1) == 0 and sp.cancel(ch['RH1t'] + ch['RH2']) == 0)
        Zk = inv9(ch['RK'], ch['RH2'], w, lam, M)
        ck(f'C4 l = {l}: (9) on (K, H2) returns Psi_Z; A* Psi_Z returns Psihat', sp.cancel(Zk - ch['RZ']) == 0 and sp.cancel(astar(Zk, ch) - ch['Rh']) == 0)
        nK, nH1, nH2 = nv1_maps(ch['RZ'], w, lam, M)
        ck(f'C5 l = {l}: corrected zeta forms (nv1) equal (3)', sp.cancel(nK - ch['RK']) == 0 and sp.cancel(nH1 - ch['RH1o']) == 0 and sp.cancel(nH2 - ch['RH2']) == 0)
        poles = {k: count_roots_nonneg(ch[k]) for k in ('RK', 'RH1t', 'RH2', 'Rh')}
        pz = count_roots_nonneg(ch['RZ'])
        ck(f'C6 l = {l}: K, H0 = H2, Ht1 and Psihat have no pole on [0, oo); Psi_Z has exactly one, at r_s', all(v == 0 for v in poles.values()) and pz == 1,
           f'poles {poles}, Psi_Z {pz}')
        pole_row = any(v != 0 for v in poles.values())
        if l in LS:
            res_ok = True
            fl = []
            for sig in (1, -1):
                jets = {'K': jets_of(w, ch['RK']), 'H0': jets_of(w, ch['RH2']), 'H2': jets_of(w, ch['RH2']), 'H1': jets_of(w, sp.cancel(sig * ch['RH1t']))}
                res = residuals(EQ, M, ch['L'], sig * w, jets)
                nz = [k for k, v in res.items() if v != 0]
                res_ok &= not nz
                fl += nz
            ck(f'C3 l = {l}: nine independent equations vanish exactly, s = +omega and -omega', res_ok, f'non-zero {sorted(set(fl))}' if fl else '')
        if pole_row:
            print(f'  l = {l:2d}  row skipped: a metric profile or Psihat has a pole on [0, oo), its norm is not finite')
            continue
        try:
            o = row_numbers(ch, with_extra=True)
        except Exception as e:
            ck(f'C7 l = {l}: norms', False, f'exception {type(e).__name__}: {e}')
            continue
        # C7
        wm = mpw(w)
        exK = mp.mpf(ch['L'])**2 / 144 / (2 * wm)
        got = o['norm_raw']['K']**2
        c7a = abs(got / exK - 1) < mp.mpf(10)**-20
        pts2 = [0] + [2 / mp.sqrt(wm) * s for s in (0.25, 0.75, 1.5, 3, 6, 12, 24, 48, 96)] + [mp.inf]
        Fh = lam_mp(ch['RH2'])
        h_a, h_b = integ(Fh, wm), integ(Fh, wm, method='gauss-legendre', pts=pts2)
        c7b = abs(h_a / h_b - 1) < mp.mpf(10)**-20
        Fp = lam_mp(ch['Rh'])
        nPm = mp.sqrt(integ(Fp, wm))
        c7c = abs(nPm / MD.norm_psihat(l) - 1) < mp.mpf(10)**-20
        ck(f'C7 l = {l}: ||K|| exact; ||H2|| by two rules; ||Psihat|| by own rational form, rel 1e-20', c7a and c7b and c7c,
           f'K {mp.nstr(abs(got / exK - 1), 2)}, H2 {mp.nstr(abs(h_a / h_b - 1), 2)}, Psihat {mp.nstr(abs(nPm / MD.norm_psihat(l) - 1), 2)}')
        c9 = True
        for key in ('1', '3'):
            tau = TAUS[key]
            dd = rho_lower_direct(o, tau)
            c9 &= abs(dd / o['rhoL' + key] - 1) < mp.mpf(10)**-30
        c9 &= abs(rho_lower_direct(o, 0) / o['rho1'] - 1) < mp.mpf(10)**-30 and o['rhoL1'] < o['rhoL3'] < o['rhoLinf']
        ck(f'C9 l = {l}: rho_L from the time-dependent profiles equals its closed form; rho_L(0) = rho_U; monotone in tau', c9)
        rows[l] = o
        allout[l] = {k: (mp.nstr(v, 25) if isinstance(v, mp.mpf) else v) for k, v in o.items() if k != 'norm_raw'}
        print(f'  l = {l:2d}  row done in {time.time() - t0:.1f}s  {tag()}', flush=True)

    # ---- symbolic c
    cs = sp.Symbol('c', positive=True)
    ws = cs * (cs + 2) / 12
    lams = cs / 2
    Ms = sp.Integer(-1)
    Rz = r / (cs * r - 6)
    sK, sH1o, sH2 = zm_maps(Rz, ws, lams, Ms)
    cK, cH2, cH1 = closed_forms(cs)
    ck('C2s c symbolic: chain from Psi_Z = r/(c r - 6) equals the closed forms', sp.cancel(sK - cK) == 0 and sp.cancel(sH2 - cH2) == 0 and sp.cancel(sH1o - cH1) == 0)
    res_ok = True
    fl = []
    for sig in (1, -1):
        jets = {'K': jets_of(ws, sK), 'H0': jets_of(ws, sH2), 'H2': jets_of(ws, sH2), 'H1': jets_of(ws, sp.cancel(sig * ws * sH1o))}
        res = residuals(EQ, Ms, cs + 2, sig * ws, jets)
        fl += [k for k, v in res.items() if v != 0]
    ck('C3s c symbolic: nine independent equations vanish exactly for both time signs (all l)', not fl, f'non-zero {sorted(set(fl))}' if fl else '')

    # ---- tables
    print('\nratios to ||Psihat||_{L2(dx)}, 2^k dropped, equal Sobolev index (the factor (1+L)^{s/2} cancels)')
    print('  rho_U1 state, mu = dx | rho_U2 with velocity at s-1 | rho_U3 velocity at s | rho_U4 mu = r^2 sqrt(f) dx | rho_U5 mu = dx + d_x')
    print('  rho_L(tau) = N(t0)/||Psihat(t0)||, tau = omega t0')
    print(f"{'l':>3} {'omega':>12} {'|K|/|P|':>11} {'|H2|/|P|':>11} {'|Ht1|/|P|':>11} {'rho_U1':>11} {'rho_U2':>11} {'rho_U3':>11} {'rho_U4':>11} {'rho_U5':>11} {'rhoL(1)':>11} {'rhoL(3)':>11} {'rhoL(inf)':>11}")
    for l in ALL:
        if l not in rows:
            continue
        o = rows[l]
        vals = [o['nK'], o['nH2'], o['nH1'], o['rho1'], o['rho2'], o['rho3'], o['rho4'], o['rho5'], o['rhoL1'], o['rhoL3'], o['rhoLinf']]
        print(f"{l:3d} {mp.nstr(o['w'], 8):>12} " + ' '.join(f'{mp.nstr(v, 7):>11}' for v in vals))
    if args.jsonl:
        with open(args.jsonl, 'w') as fh:
            for l in ALL:
                if l in allout:
                    fh.write(json.dumps({k: (str(v) if not isinstance(v, (int, float, str)) else v) for k, v in allout[l].items()}) + '\n')

    # ---- fits
    if args.quick or MUTS or not all(l in rows for l in ALL):
        print('\nfits skipped (quick, mutated or a row missing)')
    else:
        series = [('rho_U1 (state, dx)', 'rho1'), ('rho_U2 (velocity at s-1)', 'rho2'), ('rho_U3 (velocity at s)', 'rho3'), ('rho_U4 (proper volume)', 'rho4'),
                  ('rho_U5 (with d_x)', 'rho5'), ('rho_L(tau=1)', 'rhoL1'), ('rho_L(tau=3)', 'rhoL3'), ('rho_L(tau=inf)', 'rhoLinf'),
                  ('|K|/|P|', 'nK'), ('|H2|/|P|', 'nH2'), ('|Ht1|/|P|', 'nH1')]
        print('\nfits of ln rho = ln C + p ln(1+l) on l = 2..12 (F1-F7, design 7); the range is a spread over fit choices, not an enclosure')
        print(f"{'series':26} " + ' '.join(f'{k:>8}' for k in FITS) + f" {'p min':>8} {'p max':>8}  extrapolation worst |ln(pred/actual)|  verdict")
        summary, cs = {}, []
        for name, key in series:
            rr_ = {l: rows[l][key] for l in ALL}
            v, fits, worst, ratio, rl, rg = verdict(rr_, LX, ALL)
            ps = [fits[k][0] for k in FITS]
            summary[key] = (v, min(ps), max(ps), worst)
            cs.append((name, [math.exp(fits[k][1]) for k in FITS]))
            print(f"{name:26} " + ' '.join(f'{p:8.4f}' for p in ps) + f" {min(ps):8.4f} {max(ps):8.4f}  {worst:8.3f} (limit {math.log(1.5):.3f})  {v}; rho(40)/rho(12) = {ratio:.4g}")
        print('\nC of the same fits (F7 also has the term a/(1+l)); the model is rho = C (1+l)^p')
        print(f"{'series':26} " + ' '.join(f'{k:>8}' for k in FITS))
        for name, cc in cs:
            print(f"{name:26} " + ' '.join(f'{c:8.4g}' for c in cc))
        print('\nlocal exponent d ln rho / d ln(1+l) between consecutive rows, every series')
        print(f"  {'':12} " + ' '.join(f'{key:>8}' for _, key in series))
        for a, b in zip(ALL[:-1], ALL[1:]):
            es = [float(mp.log(rows[b][key] / rows[a][key]) / mp.log(mpf_ratio(b, a))) for _, key in series]
            print(f'  l = {a:2d} -> {b:2d} ' + ' '.join(f'{e:+8.4f}' for e in es))
        print(f"\nverdict, primary series rho_U1: {summary['rho1'][0]}; p in [{summary['rho1'][1]:.4f}, {summary['rho1'][2]:.4f}] over F1-F7")
    print(f'\ntotal {time.time() - t00:.0f}s')
    ck.done()


def mpf_ratio(b, a):
    return mp.mpf(1 + b) / (1 + a)


if __name__ == '__main__':
    if args.suite:
        run_suite()
    else:
        main()
