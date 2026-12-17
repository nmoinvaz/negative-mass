"""
#577: why #576's SH and RR checks fail, the scalar tail tau_E with the metric source, and the re-read of E(<R_E) at the two
modes whose reading radius lies beyond the matching radius (110l2n3, 130l4n4).

Sourced continuation.  Outside the star each scalar sideband (alpha = (F + i G)/2 at the lab frequency w - sigma, beta =
(F - i G)/2 at w + sigma) obeys the scalar rows of #557 (energy557_linearize.py through the pickle of energy557_current.py,
rows I = F, G), combined as R_F + i R_G (alpha) and R_F - i R_G (beta):
    c2 psi'' + c1 psi' + c0 psi + S = 0,
c0, c1, c2 the scalar block at P0 = P1 = 0 (free Klein-Gordon; alpha and beta decouple), S the metric block (H0, H1, H2, K
and their r-derivatives) at the true background scalar P0 = f, P1 = f'.  #576's free continuation is S = 0.  The metric is the
standing wave's vacuum Zerilli solution cc Z_c + cs Z_s ((cc, cs) from realaxis554_star.scatter, as energy557_real), integrated
inward from the snapshot radius R_s by this code, mapped to (H0, w1, K) by Star.gw_vector's formulas, and differentiated with
the metric block of #554's T.  The background scalar is zero beyond R_s (#557's background, hypothesis H0 of energy569.md), so
S = 0 there.  The decaying continuation matched to the data psi(r_c) is
    psi = psi_p + C phi_d,   psi_p: S-driven, integrated inward from R_s with psi_p = psi_p' = 0,
    phi_d: the decaying solution of the homogeneous equation (energy576_tail.Decay, Riccati inward), phi_d(r_c) = 1,
and C = psi(r_c) - psi_p(r_c).  Beyond R_s, psi = C phi_d exactly; psi_p's own phi_d content is absorbed by C.

Inward exterior solution (diagnosis, not under test).  #554's full 7 x 7 system y' = T y, integrated inward from r_far = 110
with #554's four exterior columns (two decaying scalar columns, two Zerilli columns) and a QR step per panel, as
realaxis554_star.scatter does, but keeping every panel; its four coefficients are fitted to the recorded data at the eight
nodes of the first exterior panel (r_m to r_m + 0.5), where the outward carry has not yet grown.  It has no outward-growing
solution, so it is the standing wave without the carry's roundoff growth.  It shares with the sourced continuation the
background (Star.bgx), Zerilli's columns (Star.zerilli_out, gw_vector) and (cc, cs); it shares nothing in the scalar rows
(#554's indep_polar501_coef against #557's pickle) or the integrators.

Checks and bars, declared here before any star run of this script (the planted cases run first, in the same process):
  PM  planted, known answer: flat space, l = 0, psi'' + (2/r) psi' - kappa^2 psi = G0 e^{-k0 r}/r, whose decaying solutions
      are psi = (A e^{-kappa r} + G0 e^{-k0 r}/(k0^2 - kappa^2))/r.  Through the same solver class (source callable, inward
      psi_p, Decay, matching at r_c, tail quadrature), with r_c = 30, R = 40, source cut at 120: psi'/psi at r_c and the tail
      int_R^inf r^2 [(sigma^2 + 1 - w^2) psi^2 + psi'^2] dr (in closed form, exponential integrals) agree, relative 1e-8,
      for an alpha-like case (om = 0.2, k0 = 0.9 < kappa) and a beta-like case (om = 0.65, k0 = 0.9 > kappa); forced share
      3 % at r_c.  (The first run took the reference tail from mpmath.quad on [R, R + 20, R + 60, inf]; that quadrature
      depends on the split by 7e-5 and failed PM; the reference is now the closed form, the bar is unchanged.)
  MZ  the Zerilli metric (H0, w1, K) at r_c equals the recorded metric there, max relative 1e-6 (energy557_real's RM bar).
  PI  at r_c, psi'/psi of the sourced continuation equals the inward exterior solution's, per sideband, relative 1e-4.
  SH  (#576's bar, unchanged) the recorded sideband's psi'/psi at r_c (node nearest r_edge + 12) equals the sourced
      continuation's, relative 1e-3.
  DX  the scalar parts (kin + grad) of energy557_lib.split on the continuation's fields equal eps (rho(alpha) + rho(beta)) of
      energy576_tail.rho_coef at every Gauss node in [R_E, R_s], relative 1e-4 (validates the EJ evaluation used for the
      cross part).
  RC  the stored record's (rpi5) cumulative E at the edge nearest each re-read matching radius equals the rerun's, relative
      1e-8 (#576's RR bar), at the two re-read modes.
  RD  re-read of E(<R_E) at 110l2n3 and 130l4n4: the recorded scalar fields between the edge nearest r_c and the edge nearest
      R_E are replaced by the sourced continuation of both sidebands (metric fields kept), for r_c = r_edge + 9, 12, 15, and
      by the inward exterior solution (all fields) for r_c = r_edge + 12; the four values of ratio - 1 span at most 1e-5.
Reported, no bar: #576's free SH and the inward solution's own SH (data against the inward solution); tau_E with the free
continuation of this code against #576's stored values; tau_E's spread for r_c = r_edge + 15; the cross part of the tail; the
F2 part of the scalar block dropped at r_c; the free operator against energy576_tail.kg_decay's at r_c.
tau_E here: tau_src = E_scalar(>R_E) / E(<R_E) with the sourced continuation (#576's definition, scalar block only), and
tau_sx = tau_src + E_cross(>R_E) / E(<R_E) (also the metric-scalar cross terms of e_H, which vanish with the scalar).  The
metric block beyond R_E is the open channel and is not part of tau_E.  The bound quoted is the larger of |tau_src|, |tau_sx|.
Exit 0 when PM, MZ, PI, SH, DX, RC and RD hold, 1 otherwise.
Mutations (each must exit 1):
  nosource  S = 0 in the continuation (#576's free continuation): PM, PI and SH fail.
  zsign     cs -> -cs in the metric: MZ fails.
  noderiv   the |psi'|^2 term dropped from rho (energy576_tail.rho_coef): DX fails.
  keepcarry the re-read at r_edge + 15 keeps the recorded scalar fields beyond r_c: RD fails.
  rcend     RC compares the cumulative E at the edge nearest R_E instead of r_c (#576's RR): RC fails.
Added after the first star run (nothing above was changed):
  rcfar     re-read matching radii r_edge + 12, 15, 20.  Declared as the mutation of RD and RC, it did not fire (exit 0): the
            re-read and the cumulative E are unchanged to 1e-10 at r_edge + 20, because the growing solution's energy
            accumulates within a few units of R_E.  Kept as a report; keepcarry and rcend replace it.
  BR, MI    report only, at r_c: the share of the scalar columns in the metric rows of #554's T (the back-reaction that the
            vacuum Zerilli metric leaves out; the first run failed MZ at 130l2n4) and the inward solution's metric against
            the recorded one.
Usage:  python energy577_sourced.py [--mutate=NAME] [--plant] [--modes=ID,ID] [--work=DIR] [--out=FILE] [--json=FILE]
Inputs as energy576_tail.py (negative-mass-raw I557-rpi5, I556-rpi5, I560-rpi5 snapshots), and #576's stored table
I576-mac/tail_none.json for the comparison.
"""
import json
import os
import pickle
import sys
import tempfile
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy557_lib as EL
import energy576_tail as T6

RAW = os.path.expanduser('~/Source/negative-mass-raw')
TAIL576 = os.path.join(RAW, 'I576-mac', 'tail_none.json')
MUTS = (None, 'nosource', 'zsign', 'noderiv', 'rcfar', 'keepcarry', 'rcend')
BAR_PM, BAR_MZ, BAR_PI, BAR_SH, BAR_DX, BAR_RC, BAR_RD = 1e-8, 1e-6, 1e-4, 1e-3, 1e-4, 1e-8, 1e-5
D_MATCH, D_SPREAD = T6.D_MATCH, T6.D_SPREAD
RC_SET = {None: (9.0, 12.0, 15.0), 'rcfar': (12.0, 15.0, 20.0)}
REREAD = ('110l2n3', '130l4n4')
EPS = T6.EPS
PANEL = T6.PANEL
FAR = T6.FAR


# ---- the solver (shared by the plant and the star)
class Sourced:
    """Decaying solution of c2 psi'' + c1 psi' + c0 psi + S = 0 on [r_lo, inf), S = 0 beyond r_top.
    coef(r) -> (c0, c1, c2) for an array r; src(r) -> S for an array r (None: no source); dens(r, psi2, dpsi2) -> rho."""

    def __init__(self, coef, src, dens, r_lo, r_top, r_far, r_ref, scale=1.0, dec=None):
        self.coef, self.src, self.densf, self.r_top, self.scale = coef, src, dens, r_top, scale
        memo = {}

        def pq(r):
            r = float(r)
            if r not in memo:
                memo.clear()
                c0, c1, c2 = coef(np.atleast_1d(r))
                memo[r] = (float((c1/c2)[0]), float((c0/c2)[0]))
            return memo[r]

        def dd(r, v):
            return dens(r, np.ones_like(r), v*v)
        self.dec = dec if dec is not None else T6.Decay(lambda r: pq(r)[0], lambda r: pq(r)[1], dd, r_lo, r_far, r_ref)
        if src is None:
            self.ps = None
        else:
            def rhs(r, y):
                rr = np.atleast_1d(r)
                c0, c1, c2 = coef(rr)
                S = src(rr)/scale
                return [y[1], float((-(c1*y[1] + c0*y[0] + S)/c2)[0])]
            self.ps = solve_ivp(rhs, (r_top, r_lo), [0.0, 0.0], method='DOP853', rtol=1e-12, atol=1e-20, dense_output=True)
            if not self.ps.success:
                raise RuntimeError('particular solution failed: %s' % self.ps.message)
        self.C = None

    def part(self, r):
        """psi_p, psi_p' at r (zero beyond r_top)"""
        r = np.atleast_1d(np.asarray(r, float))
        if self.ps is None:
            return np.zeros_like(r), np.zeros_like(r)
        inside = r < self.r_top
        p, dp = np.zeros_like(r), np.zeros_like(r)
        if inside.any():
            y = self.ps.sol(r[inside])
            p[inside], dp[inside] = y[0]*self.scale, y[1]*self.scale
        return p, dp

    def match(self, rc, psi_c):
        """C so that psi(rc) = psi_c; phi_d is renormalized to 1 at rc"""
        self.rc = rc
        self.Lc = float(self.dec.sol.sol(rc)[1])
        p, _ = self.part(rc)
        self.C = psi_c - float(p[0])
        return self

    def field(self, r):
        r = np.atleast_1d(np.asarray(r, float))
        y = self.dec.sol.sol(r)
        ph = np.exp(y[1] - self.Lc)
        p, dp = self.part(r)
        return p + self.C*ph, dp + self.C*y[0]*ph

    def v(self, r):
        f, df = self.field(r)
        return df/f

    def tail(self, R):
        """int_R^inf rho[psi] dr: Gauss panels to r_top, C^2 times the decaying solution's integral beyond"""
        top = max(self.r_top, R)
        tot = 0.0
        if top > R:
            edges = np.linspace(R, top, max(int(np.ceil((top - R)/PANEL)), 1) + 1)
            xs, ws = EL.gauss(edges)
            f, df = self.field(xs.ravel())
            tot += float(np.sum(ws.ravel()*self.densf(xs.ravel(), f*f, df*df)))
        # beyond top: psi = C phi_d (no source), phi_d(rc) = 1
        L_ref = self.dec.L_ref
        self.dec.L_ref = self.Lc
        tot += self.C**2*self.dec.integral(top)
        self.dec.L_ref = L_ref
        return tot


# ---- planted case
def plant_tail(kap, k0, B, m2, R):
    """int_R^inf r^2 [m2 psi^2 + psi'^2] dr for psi = (e^{-kap r} + B e^{-k0 r})/r in closed form (exponential integrals):
    r psi = e1 + B e2, r psi' = -(kap e1 + k0 B e2) - (e1 + B e2)/r"""
    import mpmath as mp
    kap, k0, B, m2, R = (mp.mpf(x) for x in (kap, k0, B, m2, R))
    I0 = lambda a: mp.e**(-a*R)/a
    I1 = lambda a: mp.e1(a*R)
    I2 = lambda a: mp.e**(-a*R)/R - a*mp.e1(a*R)
    pairs = ((2*kap, 1, kap*kap, kap), (kap + k0, 2*B, 2*kap*k0*B, (kap + k0)*B), (2*k0, B*B, k0*k0*B*B, k0*B*B))
    tot = 0
    for a, c_sq, c_d0, c_d1 in pairs:
        tot += m2*c_sq*I0(a) + c_d0*I0(a) + 2*c_d1*I1(a) + c_sq*I2(a)
    return tot


def plant(mut):
    import mpmath as mp
    mp.mp.dps = 30
    rows = []
    rc, R, rtop = 30.0, 40.0, 120.0
    wp = 0.43
    for name, om, k0 in (('alpha-like', 0.2, 0.9), ('beta-like', 0.65, 0.9)):
        kap = np.sqrt(1 - om**2)
        sg = wp - om
        G0 = 0.03*(k0**2 - kap**2)*np.exp((k0 - kap)*rc)
        Bf = G0/(k0**2 - kap**2)
        coef = lambda r: (-kap**2 + 0*r, 2/r, 1 + 0*r)
        src = None if mut == 'nosource' else (lambda r: -G0*np.exp(-k0*r)/r*(r < rtop))
        dens = lambda r, p2, dp2: r*r*((sg**2 + 1 - wp**2)*p2 + dp2)
        so = Sourced(coef, src, dens, rc - 1.0, rtop, rtop + FAR/kap, rc, scale=abs(Bf)*np.exp(-k0*rc)/rc)
        psi = lambda r: (mp.e**(-kap*r) + Bf*mp.e**(-k0*r))/r
        dpsi = lambda r: (-kap*mp.e**(-kap*r) - k0*Bf*mp.e**(-k0*r))/r - psi(r)/r
        so.match(rc, float(psi(rc)))
        v_true = float(dpsi(rc)/psi(rc))
        v_code = float(so.v(rc)[0])
        t_true = float(plant_tail(kap, k0, Bf, sg**2 + 1 - wp**2, R))
        t_code = so.tail(R)
        rows.append(dict(case=name, om=om, k0=k0, kappa=float(kap), v_true=v_true, v_code=v_code, rel_v=abs(v_code/v_true - 1),
                         t_true=t_true, t_code=t_code, rel_t=abs(t_code/t_true - 1)))
    return rows


# ---- #557's scalar rows as sideband operators
class SideRows:
    def __init__(self, path):
        d = pickle.load(open(path, 'rb'))
        self.keys = [k for k in d['c'] if k[0] in (4, 5)]
        self.syms = d['syms']
        self.fun = sp.lambdify(list(self.syms.values()), [d['c'][k] for k in self.keys], 'numpy', cse=True)

    def coefs(self, val, n):
        arrs = [np.broadcast_to(np.asarray(val[k], float).ravel(), (n,)) if np.asarray(val[k]).size == 1
                else np.asarray(val[k], float).ravel() for k in self.syms]
        return {k: np.broadcast_to(v, (n,)) for k, v in zip(self.keys, self.fun(*arrs))}

    @staticmethod
    def wrow(I, side):
        return 1.0 if I == 4 else (1j if side == 'alpha' else -1j)

    def operator(self, c, s, side):
        """(c0, c1, c2) of the sideband in its own row (scalar block)"""
        n = next(iter(c.values())).shape[0]
        out = np.zeros((3, n), complex)
        for (I, J, m, k), v in c.items():
            if J < 4:
                continue
            wv = 1.0 if J == 4 else (-1j if side == 'alpha' else 1j)
            out[k] += self.wrow(I, side)*wv*s**m*v
        return out

    def cross(self, c, s, side):
        """coefficients of the other sideband in this row (zero at P0 = P1 = 0)"""
        other = 'beta' if side == 'alpha' else 'alpha'
        n = next(iter(c.values())).shape[0]
        out = np.zeros((3, n), complex)
        for (I, J, m, k), v in c.items():
            if J < 4:
                continue
            wv = 1.0 if J == 4 else (-1j if other == 'alpha' else 1j)
            out[k] += self.wrow(I, side)*wv*s**m*v
        return out

    def source(self, c, s, side, U0, U1):
        """S = sum over the metric fields J < 4: U0, U1 (n, 4) the metric u^ and u^_r"""
        n = U0.shape[0]
        out = np.zeros(n, complex)
        for (I, J, m, k), v in c.items():
            if J >= 4:
                continue
            assert k <= 1
            out += self.wrow(I, side)*s**m*v*(U0, U1)[k][:, J]
        return out


# ---- the standing wave's metric from Zerilli
class Metric:
    def __init__(self, st, sigma, cc, cs, r_lo, r_top):
        self.st, self.sigma = st, sigma
        (Zc, Zcp), (Zs, Zsp) = st.zerilli_out(sigma, r_top)
        M, lam = st.M, (st.ell - 1)*(st.ell + 2)/2.0
        V = st._V

        def rhs(r, y):
            f = 1 - 2*M/r
            a = (-sigma**2 + V(r, M, lam))/f**2
            b = -(2*M/r**2)/f
            return [y[1], a*y[0] + b*y[1], y[3], a*y[2] + b*y[3]]
        sc = max(abs(Zc), abs(Zcp), abs(Zs), abs(Zsp))
        self.sol = solve_ivp(rhs, (r_top, r_lo), [Zc/sc, Zcp/sc, Zs/sc, Zsp/sc], method='DOP853', rtol=1e-12, atol=1e-16,
                             dense_output=True)
        if not self.sol.success:
            raise RuntimeError('Zerilli integration failed')
        self.cc, self.cs, self.sc = cc, cs, sc

    def y(self, r):
        """(n, 3): H0, w1, K"""
        st, sigma = self.st, self.sigma
        r = np.atleast_1d(np.asarray(r, float))
        q = self.sol.sol(r)*self.sc
        Z, Zp = self.cc*q[0] + self.cs*q[2], self.cc*q[1] + self.cs*q[3]
        M, lam = st.M, (st.ell - 1)*(st.ell + 2)/2.0
        f = 1 - 2*M/r
        al = (lam*(lam + 1)*r**2 + 3*lam*M*r + 6*M**2)/(r**2*(lam*r + 3*M))
        be = (lam*r**2 - 3*lam*M*r - 3*M**2)/((r - 2*M)*(lam*r + 3*M))
        K = al*Z + f*Zp
        w1 = sigma*(be*Z + r*Zp)
        c = st._cvec(r, sigma).real
        H0 = -(c[:, 1]*w1 + c[:, 2]*K)/c[:, 0]
        return np.stack([H0, w1, K], 1)

    def jets(self, r):
        """u^ = (H0, H1, H2, K) and u^_r, each (n, 4) complex; y' from the metric block of #554's T"""
        import energy557_real as R5
        r = np.atleast_1d(np.asarray(r, float))
        ym = self.y(r)
        T = R5.Tat(self.st, self.sigma, r)
        yp = np.einsum('nab,nb->na', T[:, :3, :3], ym)
        U0 = np.stack([ym[:, 0], 1j*ym[:, 1], ym[:, 0], ym[:, 2]], 1)
        U1 = np.stack([yp[:, 0], 1j*yp[:, 1], yp[:, 0], yp[:, 2]], 1)
        return U0, U1


# ---- #554's exterior integrated inward, every panel kept
def inward(st, sigma, edges):
    import energy557_real as R5
    import indep_polar501_bg as bgm
    Tn, h = st._T(sigma, edges)
    W, P = R5.props_stage(Tn, h, st.gx, st.gw, st.GA)
    rf = edges[-1]
    (Zc, Zcp), (Zs, Zsp) = st.zerilli_out(sigma, rf)
    gc, gs = st.gw_vector(sigma, rf, Zc, Zcp), st.gw_vector(sigma, rf, Zs, Zsp)
    w = st.w
    kp, kq = np.sqrt(1 - (w - sigma)**2), np.sqrt(1 - (w + sigma)**2)
    u = st.bgx(np.array([rf]))[2][0]
    c1p, c2p = bgm.tail_coef(st.M, kp, st.ell, 'true2')
    c1q, c2q = bgm.tail_coef(st.M, kq, st.ell, 'true2')
    sa = np.zeros(7); sa[3] = 1.0; sa[4] = -kp + c1p/rf + c2p/rf**2 - u
    sb = np.zeros(7); sb[5] = 1.0; sb[6] = -kq + c1q/rf + c2q/rf**2 - u
    X = np.stack([sb, sa, gc, gs], 1)
    X = X/np.linalg.norm(X, axis=0)
    Qs, Rs = [None]*len(P) + [X], [None]*len(P)
    for k in range(len(P) - 1, -1, -1):
        Qs[k], Rs[k] = np.linalg.qr(np.linalg.solve(P[k], Qs[k + 1]))
    return W, Qs, Rs


def data_y(X, f, u):
    """#554's y = (H0, w1, K, a, a1, b, b1) from the recorded x^ (energy557_real's map inverted)"""
    import energy557_real as R5
    al, al_r = ((X[:, 4] + 1j*X[:, 5])/2).real, ((X[:, 16] + 1j*X[:, 17])/2).real
    be, be_r = ((X[:, 4] - 1j*X[:, 5])/2).real, ((X[:, 16] - 1j*X[:, 17])/2).real
    a, b = al/(R5.CSC*f), be/(R5.CSC*f)
    return np.stack([X[:, 0].real, (X[:, 1]/1j).real, X[:, 3].real, a, al_r/(R5.CSC*f) - u*a, b, be_r/(R5.CSC*f) - u*b], 1)


def scalar_x(Xd, al, dal, be, dbe, sigma):
    """x^ with the scalar entries (F, G) rebuilt from the sidebands; metric entries kept"""
    Xn = Xd.copy()
    F, G = al + be, -1j*(al - be)
    Fr, Gr = dal + dbe, -1j*(dal - dbe)
    Xn[:, 4], Xn[:, 5] = F, G
    Xn[:, 10], Xn[:, 11] = 1j*sigma*F, 1j*sigma*G
    Xn[:, 16], Xn[:, 17] = Fr, Gr
    return Xn


def star_mode(mid, work, mut, rows, t576):
    import ellscale556_lib as E5
    import realaxis554_star as rs
    import energy557_real as R5
    st_rec = json.load(open(os.path.join(T6.STORED, mid + '.json')))
    zst = np.load(os.path.join(T6.STORED, mid + '.npz'))
    o, cap, ry, z = T6.capture_measure(mid, work)
    md = E5.MODE[mid]
    st = rs.Star(E5.SNAP[md['star']], ell=md['ell'])
    sigma, w, LL, M, re_ = o['sigma'], st.wp, st.LL, st.M, st.r_edge
    s = 1j*sigma
    X = cap['X']
    Rs_ = st.R                    # snapshot radius: the background scalar is zero beyond
    Rcut = st_rec['E']['R']
    edges = z['edges']
    assert np.array_equal(zst['edges'], edges)
    wn = (np.diff(edges)[:, None]*st.gw[None, :]).ravel()
    out = dict(id=mid, sigma=sigma, r_edge=re_, R_s=Rs_, R_cut=Rcut, E=st_rec['E']['E'], E_rerun=o['E']['E'],
               ratio=st_rec['ratio'], ratio_rerun=o['ratio'])
    # metric
    sol = st.scatter(sigma, full=True)
    cc, cs = -sol['c_wave']
    if mut == 'zsign':
        cs = -cs
    rcs = sorted(set(RC_SET[mut if mut == 'rcfar' else None] + (D_MATCH, D_SPREAD)))
    r_lo = re_ + min(rcs) - 1.0
    met = Metric(st, sigma, cc, cs, r_lo, Rs_)
    ej = EL.EJ(R5.EJ_PKL[None])

    def bgval(r):
        bg = R5.bgvals(st, r)[0]
        return dict(r=r, w=st.wp, eps=st.Q/(8*np.pi), LAM=st.LAM, MU=st.MU, LL=st.LL, **bg)

    def coef_side(side):
        def coef(r):
            v = bgval(r)
            v['P0'], v['P1'] = 0*r, 0*r
            op = rows.operator(rows.coefs(v, len(r)), s, side)
            assert np.max(np.abs(op.imag)) <= 1e-12*np.max(np.abs(op))
            return op.real
        return coef

    def src_side(side):
        def src(r):
            inside = r < Rs_
            S = np.zeros(len(r))
            if inside.any():
                ri = r[inside]
                U0, U1 = met.jets(ri)
                Sc = rows.source(rows.coefs(bgval(ri), len(ri)), s, side, U0, U1)
                assert np.max(np.abs(Sc.imag)) <= 1e-10*max(np.max(np.abs(Sc)), 1e-300)
                S[inside] = Sc.real
            return S
        return src

    def dens(r, p2, dp2):
        bg = R5.bgvals(st, r)[0]
        c0, c1 = T6.rho_coef(r, bg['a'], bg['b'], sigma, w, LL, mut)
        return c0*p2 + c1*dp2

    # recorded fields
    _, f, fp = R5.bgvals(st, ry)
    yd = data_y(X, f, fp/f)
    side_data = dict(alpha=(yd[:, 3]*R5.CSC*f, ((X[:, 16] + 1j*X[:, 17])/2).real),
                     beta=(yd[:, 5]*R5.CSC*f, ((X[:, 16] - 1j*X[:, 17])/2).real))
    oms = dict(alpha=w - sigma, beta=w + sigma)
    kc = int(np.argmin(np.abs(ry - (re_ + D_MATCH))))
    rc = float(ry[kc])
    # MZ
    ymz = met.y(np.array([rc]))[0]
    out['MZ'] = float(np.max(np.abs(ymz - yd[kc, :3]))/np.max(np.abs(yd[kc, :3])))
    # inward exterior solution on measure's exterior mesh, continued to r_far
    nint = len(st._edges_int) - 1
    i0 = 8*nint
    n_ext = int(np.ceil((o['rend'] - st.rm)/st.hext))
    eex = np.linspace(st.rm, o['rend'], n_ext + 1)
    more = np.linspace(o['rend'], st.rfar, int(np.ceil((st.rfar - o['rend'])/st.hext)) + 1)
    W, Qs, Rq = inward(st, sigma, np.concatenate([eex, more[1:]]))
    G = (W[0] @ Qs[0]).reshape(-1, 4)
    d0 = np.linalg.lstsq(G, yd[i0:i0 + 8].reshape(-1), rcond=None)[0]
    out['fit_res'] = float(np.linalg.norm(G @ d0 - yd[i0:i0 + 8].reshape(-1))/np.linalg.norm(yd[i0:i0 + 8]))
    ds = [d0]
    for p in range(n_ext):
        ds.append(np.linalg.solve(Rq[p], ds[-1]))
    yin = np.concatenate([np.stack([W[p][j] @ (Qs[p] @ ds[p]) for j in range(8)]) for p in range(n_ext)])
    rin = ry[i0:i0 + 8*n_ext]
    assert np.max(np.abs(rin - (eex[:-1, None] + np.diff(eex)[:, None]*st.gx[None, :]).ravel())) < 1e-9
    _, fi, fpi = R5.bgvals(st, rin)
    side_in = dict(alpha=(R5.CSC*fi*yin[:, 3], R5.CSC*fi*(yin[:, 4] + fpi/fi*yin[:, 3])),
                   beta=(R5.CSC*fi*yin[:, 5], R5.CSC*fi*(yin[:, 6] + fpi/fi*yin[:, 5])))
    ki = kc - i0
    Tc = R5.Tat(st, sigma, ry[kc:kc + 1])[0]
    out['BR'] = float(np.max(np.abs(Tc[:3, 3:] @ yd[kc, 3:])/np.abs(Tc[:3, :3] @ yd[kc, :3])))
    out['MI'] = float(np.max(np.abs(yin[ki, :3] - yd[kc, :3]))/np.max(np.abs(yd[kc, :3])))
    # continuations
    conts, info = {}, {}
    for side in ('alpha', 'beta'):
        kinf = np.sqrt(1 - oms[side]**2)
        coef = coef_side(side)
        src = None if mut == 'nosource' else src_side(side)
        psi_c = float(side_data[side][0][kc])
        Sc = src_side(side)(np.array([rc]))[0]
        c0c = coef(np.array([rc]))[0][0]
        r_far = max(Rcut, rc, Rs_) + FAR/kinf
        so = Sourced(coef, src, dens, r_lo, Rs_, r_far, rc, scale=max(abs(Sc/c0c), 1e-300))
        fr = Sourced(coef, None, dens, r_lo, Rs_, r_far, rc, dec=so.dec)
        so.match(rc, psi_c)
        fr.match(rc, psi_c)
        conts[side] = so
        vd = float(side_data[side][1][kc]/psi_c)
        vs, vf = float(so.v(rc)[0]), float(fr.v(rc)[0])
        vi = float(side_in[side][1][ki]/side_in[side][0][ki])
        # the dropped F2 part of the scalar block and the other-sideband coupling at r_c, relative to the row
        cfull = rows.coefs(bgval(np.array([rc])), 1)
        opf = rows.operator(cfull, s, side)[:, 0]
        op0 = rows.operator(rows.coefs(dict(bgval(np.array([rc])), P0=np.zeros(1), P1=np.zeros(1)), 1), s, side)[:, 0]
        xo = rows.cross(cfull, s, side)[:, 0]
        oth = side_data['beta' if side == 'alpha' else 'alpha'][0][kc]
        dpsi = side_data[side][1][kc]
        scale_row = abs(op0[0]*psi_c) + abs(op0[1]*dpsi) + abs(op0[2]*(-(op0[1]*dpsi + op0[0]*psi_c + Sc)/op0[2]))
        f2 = (abs((opf[0] - op0[0])*psi_c) + abs((opf[1] - op0[1])*dpsi) + abs(xo[0]*oth))/scale_row
        Pk = 2/rc + (2*M/rc**2)/(1 - 2*M/rc)
        Qk = (oms[side]**2/(1 - 2*M/rc) - LL/rc**2 - 1)/(1 - 2*M/rc)
        c0, c1, c2 = coef(np.array([rc]))
        info[side] = dict(v_data=vd, v_src=vs, v_free=vf, v_in=vi, SH=abs(vd - vs)/abs(vs), SH_free=abs(vd - vf)/abs(vf),
                          SH_in=abs(vd - vi)/abs(vi), PI=abs(vs - vi)/abs(vi), PI_free=abs(vf - vi)/abs(vi),
                          src_share=float(abs(Sc)/scale_row), F2_share=float(f2),
                          op_vs_kg=float(max(abs(c1[0]/c2[0] - Pk)/abs(Pk), abs(c0[0]/c2[0] - Qk)/abs(Qk))),
                          tail_src=(EPS/2)*so.tail(Rcut), tail_free=(EPS/2)*fr.tail(Rcut))
    out['sides'] = info
    out['SH'] = max(d['SH'] for d in info.values())
    out['PI'] = max(d['PI'] for d in info.values())
    E0 = st_rec['E']['E']
    out['tau_src'] = sum(d['tail_src'] for d in info.values())/E0
    out['tau_free'] = sum(d['tail_free'] for d in info.values())/E0
    t6 = t576.get(mid)
    out['tau_576'] = t6['nom']['tau'] if t6 else None
    # cross part and DX on [R_E, R_s]
    edg = np.linspace(Rcut, Rs_, max(int(np.ceil((Rs_ - Rcut)/PANEL)), 1) + 1)
    xs, ws = EL.gauss(edg)
    rr_, ww = xs.ravel(), ws.ravel()
    fa, dfa = conts['alpha'].field(rr_)
    fb, dfb = conts['beta'].field(rr_)
    U0, U1 = met.jets(rr_)
    Xt = np.zeros((len(rr_), 18), complex)
    Xt[:, 0:4], Xt[:, 6:10], Xt[:, 12:16] = U0, s*U0, U1
    Xt = scalar_x(Xt, fa, dfa, fb, dfb, sigma)
    Em = ej.mats(**bgval(rr_))[0]
    parts = EL.split(Xt, Em, EL.part_masks(6, (4, 5)))
    sc_el = parts['kin'] + parts['grad']
    sc_fm = EPS*(dens(rr_, fa**2, dfa**2) + dens(rr_, fb**2, dfb**2))
    out['DX'] = float(np.max(np.abs(sc_fm - sc_el)/np.abs(sc_el)))
    E_cross = 0.5*float(np.sum(ww*parts['cross']))
    out['tau_cross'] = E_cross/E0
    out['tau_sx'] = out['tau_src'] + out['tau_cross']
    # spread: r_c at r_edge + 15
    ks = int(np.argmin(np.abs(ry - (re_ + D_SPREAD))))
    tsp = 0.0
    for side in ('alpha', 'beta'):
        so = conts[side]
        so.match(float(ry[ks]), float(side_data[side][0][ks]))
        tsp += (EPS/2)*so.tail(Rcut)
    out['SP'] = abs(tsp/E0 - out['tau_src'])/abs(out['tau_src'])
    out['ratio_corr'] = out['ratio']/(1 + out['tau_src'])
    out['ratio_corr_sx'] = out['ratio']/(1 + out['tau_sx'])
    # re-read of E(<R_E)
    if Rcut > rc + 1.0:
        ems = ej.mats(**bgval(ry))[0]
        kb = int(np.argmin(np.abs(edges - Rcut)))
        reads = []
        for dm in RC_SET[mut if mut == 'rcfar' else None]:
            k1 = int(np.argmin(np.abs(ry - (re_ + dm))))
            r1 = float(ry[k1])
            ka = int(np.argmin(np.abs(edges - r1)))
            sel = np.arange(8*ka, 8*kb)
            new = {}
            for side in ('alpha', 'beta'):
                so = conts[side].match(r1, float(side_data[side][0][k1]))
                new[side] = so.field(ry[sel])
            Xn = scalar_x(X[sel], new['alpha'][0], new['alpha'][1], new['beta'][0], new['beta'][1], sigma)
            eH = EL.form(Xn, ems[sel])
            eH0 = EL.form(X[sel], ems[sel])
            if mut == 'keepcarry' and dm == D_SPREAD:
                eH = eH0
            En = z['E'][ka] + 0.5*float(np.sum(wn[sel]*eH))
            Ens = zst['E'][ka] + 0.5*float(np.sum(wn[sel]*eH))
            same = z['E'][ka] + 0.5*float(np.sum(wn[sel]*eH0))
            reads.append(dict(how='sourced', d=dm, r_c=r1, edge=float(edges[ka]), E_new=En, E_new_stored=Ens,
                              ratio_m1=o['ratio']*o['E']['E']/En - 1, ratio_m1_stored=st_rec['ratio']*E0/Ens - 1,
                              RC=abs(zst['E'][kb if mut == 'rcend' else ka]/z['E'][kb if mut == 'rcend' else ka] - 1),
                              sum_check=abs(same/o['E']['E'] - 1)))
        # inward exterior solution, all fields, r_c = r_edge + 12
        k1 = kc
        ka = int(np.argmin(np.abs(edges - rc)))
        sel = np.arange(8*ka, 8*kb)
        Xi = R5.uvec(st, sigma, ry[sel], yin[sel - i0])
        eHi = EL.form(Xi, ems[sel])
        En = z['E'][ka] + 0.5*float(np.sum(wn[sel]*eHi))
        Ens = zst['E'][ka] + 0.5*float(np.sum(wn[sel]*eHi))
        reads.append(dict(how='inward', d=D_MATCH, r_c=rc, edge=float(edges[ka]), E_new=En, E_new_stored=Ens,
                          ratio_m1=o['ratio']*o['E']['E']/En - 1, ratio_m1_stored=st_rec['ratio']*E0/Ens - 1,
                          RC=abs(zst['E'][ka]/z['E'][ka] - 1), sum_check=None))
        out['reread'] = reads
        vals = [q['ratio_m1'] for q in reads]
        out['RD'] = float(max(vals) - min(vals))
        out['RC'] = max(q['RC'] for q in reads)
        conts['alpha'].match(rc, float(side_data['alpha'][0][kc]))
        conts['beta'].match(rc, float(side_data['beta'][0][kc]))
    return out


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    work = os.path.expanduser(arg['work']) if arg.get('work') else tempfile.mkdtemp(prefix='energy577_')
    os.makedirs(work, exist_ok=True)
    t0 = time.time()
    lines = []
    p = lambda s_: (print(s_, flush=True), lines.append(s_))
    ok = True
    pr = plant(mut)
    p('PM planted: flat space, l = 0, psi = (e^{-kappa r} + B e^{-k0 r})/r, r_c = 30, tail from R = 40, source cut at 120')
    for q in pr:
        p('  %-10s om %.2f kappa %.4f k0 %.2f | v: code %+.12f closed %+.12f rel %.1e | tail: code %.10e closed %.10e rel %.1e' % (
            q['case'], q['om'], q['kappa'], q['k0'], q['v_code'], q['v_true'], q['rel_v'], q['t_code'], q['t_true'], q['rel_t']))
    pm = all(q['rel_v'] <= BAR_PM and q['rel_t'] <= BAR_PM for q in pr)
    p('PM sourced continuation reproduces the closed form to %.0e: %s' % (BAR_PM, 'PASS' if pm else 'FAIL'))
    ok &= pm
    if 'plant' in arg:
        p('RESULT %s mutation=%s (plant only)  %.0fs' % ('PASS' if ok else 'FAIL', mut, time.time() - t0))
        return 0 if ok else 1
    import ellscale556_lib as E5
    import energy557_real as R5
    rows = SideRows(R5.EJ_PKL[None])
    t576 = {m['id']: m for m in json.load(open(TAIL576))['modes']}
    ids = arg['modes'].split(',') if arg.get('modes') else [m[0] for m in sorted(E5.MODES, key=lambda m: (m[1] != '1.30', m[2], m[3]))]
    res = [star_mode(mid, work, mut, rows, t576) for mid in ids]
    p('')
    p('Per sideband at r_c = r_edge + %g: psi\'/psi of the data against the sourced (src), free (#576) and inward (in)' % D_MATCH)
    p('solutions; share of the metric source and of the dropped F2 terms in the row; free operator against #576\'s KG')
    p('%-8s %-5s | %10s %8s %8s %8s %8s | %8s %8s | %8s %8s %8s' % ('id', 'side', '-v data', 'SH src', 'SH free', 'SH in',
                                                                  'PI', 'src', 'F2', 'op-KG', 'PI free', ''))
    for o in res:
        for side, d in o['sides'].items():
            p('%-8s %-5s | %10.7f %8.1e %8.1e %8.1e %8.1e | %8.1e %8.1e | %8.1e %8.1e' % (
                o['id'], side, -d['v_data'], d['SH'], d['SH_free'], d['SH_in'], d['PI'], d['src_share'], d['F2_share'],
                d['op_vs_kg'], d['PI_free']))
    p('')
    p('tau_E = E_tail(>R_E) / E(<R_E): #576 (stored), free (this code), src (sourced, scalar block), sx (src + cross part)')
    p('%-8s | %10s %10s %9s | %10s %9s | %10s %10s %9s | %8s | %8s %8s %8s %8s | %10s %10s' % (
        'id', 'tau 576', 'tau free', 'free/576', 'tau src', 'src/576-1', 'tau cross', 'tau sx', 'sx/576-1', 'spread',
        'MZ', 'BR', 'MI', 'DX', 'ratio-1', 'corr sx-1'))
    for o in res:
        t6 = o['tau_576']
        p('%-8s | %10.3e %10.3e %+9.1e | %10.3e %+9.2e | %+10.2e %10.3e %+9.2e | %8.1e | %8.1e %8.1e %8.1e %8.1e | %+10.3e %+10.3e' % (
            o['id'], t6, o['tau_free'], o['tau_free']/t6 - 1, o['tau_src'], o['tau_src']/t6 - 1, o['tau_cross'], o['tau_sx'],
            o['tau_sx']/t6 - 1, o['SP'], o['MZ'], o['BR'], o['MI'], o['DX'], o['ratio'] - 1, o['ratio_corr_sx'] - 1))
    p('')
    for o in res:
        if 'reread' not in o:
            continue
        p('Re-read %s: R_E edge %.2f; stored E %+.8e (ratio - 1 %+.4e), rerun E %+.8e (ratio - 1 %+.4e)' % (
            o['id'], o['R_cut'], o['E'], o['ratio'] - 1, o['E_rerun'], o['ratio_rerun'] - 1))
        for q in o['reread']:
            p('  %-8s r_c = r_edge + %4.1f (edge %.2f): E %+.8e, ratio - 1 %+.5e | from the stored record: E %+.8e, ratio - 1 %+.5e | RC %.1e%s' % (
                q['how'], q['d'], q['edge'], q['E_new'], q['ratio_m1'], q['E_new_stored'], q['ratio_m1_stored'], q['RC'],
                '' if q['sum_check'] is None else '  (data summed back %.0e)' % q['sum_check']))
        p('  spread of ratio - 1 over the four re-reads %.2e; change from the stored ratio - 1: %+.4e' % (
            o['RD'], np.mean([q['ratio_m1'] for q in o['reread']]) - (o['ratio'] - 1)))
    sxmax = max(max(abs(o['tau_src']), abs(o['tau_sx'])) for o in res)
    p('')
    p('largest |tau| (src or sx) %.3e (%s); largest |ratio - 1| %.4e, with the tail (sx) %.4e; fit residual at r_m <= %.0e' % (
        sxmax, max(res, key=lambda o: max(abs(o['tau_src']), abs(o['tau_sx'])))['id'], max(abs(o['ratio'] - 1) for o in res),
        max(abs(o['ratio_corr_sx'] - 1) for o in res), max(o['fit_res'] for o in res)))
    rr = [o for o in res if 'reread' in o]
    checks = (('MZ Zerilli metric = recorded metric at r_c', BAR_MZ, res, 'MZ'),
              ('PI sourced psi\'/psi = inward solution at r_c', BAR_PI, res, 'PI'),
              ('SH recorded psi\'/psi = sourced continuation at r_c', BAR_SH, res, 'SH'),
              ('DX EJ scalar parts = eps (rho a + rho b) on [R_E, R_s]', BAR_DX, res, 'DX'),
              ('RC stored cumulative E = rerun at the re-read edges', BAR_RC, rr, 'RC'),
              ('RD re-read ratio - 1 spread', BAR_RD, rr, 'RD'))
    for name, bar, lst, key in checks:
        if not lst:
            continue
        vals = [o[key] for o in lst]
        bad = [o['id'] for o, x in zip(lst, vals) if not x <= bar]
        good = not bad
        p('%-52s bar %.0e  max %.1e  %s%s' % (name, bar, max(vals), 'PASS' if good else 'FAIL',
                                             '' if good else '  (%d of %d: %s)' % (len(bad), len(lst), ', '.join(bad))))
        ok &= good
    p('RESULT %s mutation=%s  %.0fs' % ('PASS' if ok else 'FAIL', mut, time.time() - t0))
    if arg.get('out'):
        open(arg['out'], 'w').write('\n'.join(lines) + '\n')
    if arg.get('json'):
        json.dump(dict(mutate=mut, plant=pr, modes=res, ok=bool(ok)), open(arg['json'], 'w'), indent=1, default=float)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
