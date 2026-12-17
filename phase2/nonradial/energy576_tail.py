"""
#576 (gap G2 of #570's review of #569): tau_E, the energy of the scalar (closed-channel) tail of the real-frequency standing
wave beyond #557's reading radius R_E, relative to |E_res(<R_E)|, at #557's 21 modes.  Theorem B(d) of energy569.md: #557's
estimate 4 L_out / (2 |E_res(<R_E)|) equals Re s_* (1 + tau_E) / Q, so the tail-corrected ratio is ratio / (1 + tau_E).

Method.  The standing wave is #557's, rerun with energy557_real.measure unchanged; its fields x^ = (u^, s u^, u^_r) at every
Gauss node are taken from the one call of energy557_lib.split inside measure (recorded, not changed).  Outside the star the
scalar pair splits into two sidebands with no cross term in the energy: alpha = (F + i G)/2 = c f a at the lab frequency
w - sigma and beta = (F - i G)/2 = c f b at w + sigma (energy557_real's map F = c f (a + b), G = c f (a - b)/i).  Each is
continued beyond a matching radius r_c by the decaying solution of the free radial Klein-Gordon equation (mass 1) on
Schwarzschild of the snapshot's exterior mass M,
    (r^2 A phi')' / r^2 + (om^2 / A - l(l+1) / r^2 - 1) phi = 0,   A = 1 - 2 M / r,
written as the Riccati equation of v = phi'/phi and integrated inward from far out (stable for the decaying branch; own code,
it shares nothing with #554's exterior columns).  Its time-averaged energy density, from the vacuum scalar block of C3 in
energy569_identity.py (a = sqrt(A), b = 1/a, eps = -1), is e_H = eps (rho(alpha) + rho(beta)) with
    rho(psi) = (b r^2/a) sigma^2 |psi|^2 + (a r^2/b) |psi'|^2 + (b/a)(l(l+1) a^2 + (a^2 - w^2) r^2) |psi|^2,
and E_cl(>R) = (eps/2) sum over the sidebands of |psi(r_c)|^2 int_R^inf rho[phi] dr with phi(r_c) = 1.
tau_E = E_cl(>R_E) / E_res(<R_E) (both negative), R_E the edge at which #557 read E (its json field E.R).

Planted truth first (TP): the same Riccati, normalization and tail code on #557's toy (energy557_plant.py), whose closed channel
phi'' = (V1 - sigma^2) phi beyond x = a is known in closed form (energy569_toy.E_cl).  Toy: r_c = a + 1, R = a + 3.

Checks and bars (declared here before any star tail was computed; the toy runs first):
  TP  toy: tau from this code equals energy569_toy's closed-form tau at g0 = 0.1, 0.05, 0.025, 0.0125, relative 1e-8.
  RR  the rerun of energy557_real.measure reproduces the stored record's E(<R_E) and ratio, relative 1e-8.
  DF  the sideband density eps (rho(alpha) + rho(beta)) equals the scalar parts (kin + grad) of energy557_lib.split at every
      Gauss node in [r_edge + 12, r_edge + 15] (true background, a = sqrt(A), b = sqrt(B)), relative 1e-4.
  SH  at the matching node (nearest r_edge + 12) the log-derivative psi'/psi of each sideband of the standing wave equals the
      Klein-Gordon v, relative 1e-3.
  SP  tau_E with r_c at the node nearest r_edge + 15 instead: the spread |tau_E(15) - tau_E(12)| / tau_E(12) is reported as
      the error bar of tau_E (a spread over one fit choice, not a bound); no bar.
  IN  where R_E > r_c (110l2n3, 130l4n4) the stored scalar energy between the edges nearest r_c and R_E against the
      Klein-Gordon continuation over the same span: reported, no bar.
Added after the first run, report only (the first run failed RR at 110l2n3 and 130l4n4 and SH at 10 modes; nothing above
was changed):
  IN per sideband: the stored energy of alpha and of beta between r_c and R_E, from the recorded x^, against the
      continuation of each.
  CP  at r_c: the share of the metric source in the scalar rows of #554's system, |T[i, :3] y[:3]| / sum_j>=3 |T[i, j] y[j]|
      for the rows of a' (alpha) and b' (beta), with y rebuilt from x^ (a = alpha / (c f), a' = alpha_r / (c f) - u a); and
      the background there: A / (1 - 2 M / r) - 1 and LAM F2 (the self-interaction).  The free continuation omits that source.
Exit 0 when TP, RR, DF and SH hold at every mode, 1 otherwise.  The acceptance of #576 (tau_E at all 21 modes; whether the
0.8 % agreement survives if some tau_E > 1 %) is read from the table, not from the exit code.
Mutations (each must exit 1):
  kappa    the toy's decay rate times 1.05 in the Riccati equation: TP fails.
  flat     M = 0 in the Klein-Gordon equation (no Coulomb factor of the negative mass): SH fails.
  swap     the sidebands' frequencies exchanged (alpha continued at w + sigma, beta at w - sigma): SH fails.
  noderiv  the |psi'|^2 term dropped from rho: DF fails.
Usage:  python energy576_tail.py [--mutate=NAME] [--toy] [--modes=ID,ID] [--dev=ID] [--work=DIR] [--out=FILE] [--json=FILE]
  --toy     the toy plant only;  --dev=ID  prints psi'/psi of the standing wave against the Klein-Gordon v over the exterior of
  one mode (no tail; the development look, disclosed in the raw README);  --work  where measure writes its json/npz (default a
  temporary directory).  Inputs: negative-mass-raw I557-rpi5 (stored records, E and J pickle) and I556-rpi5 (R1 records), and
  the I560-rpi5 snapshots through ellscale556_lib (sha256 checked).
"""
import json
import os
import sys
import tempfile
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import energy557_lib as EL

RAW557 = os.path.expanduser(os.environ.get('I557_RAW', '~/Source/negative-mass-raw/I557-rpi5'))
STORED = os.path.join(RAW557, 'real', 'none')
MUTS = (None, 'kappa', 'flat', 'swap', 'noderiv')
BAR_TP, BAR_RR, BAR_DF, BAR_SH = 1e-8, 1e-8, 1e-4, 1e-3
D_MATCH, D_SPREAD = 12.0, 15.0      # r_c - r_edge: nominal and the spread choice
DF_WIN = (12.0, 15.0)               # DF nodes, r - r_edge
FAR = 60.0                          # r_far - R = FAR / kappa_inf: the density is down by e^{-120} or more at r_far
PANEL = 0.25                        # Gauss panel width of the tail integral (8 nodes)
EPS = -1.0                          # Q / (8 pi) of the phantom star (energy557_real: eps = st.Q / (8 pi), Q = -8 pi)


class Decay:
    """The decaying solution of phi'' + P(r) phi' + Q(r) phi = 0 for r >= r_lo, through v = phi'/phi:
    v' = -v^2 - P v - Q, integrated inward from r_far, where v starts at the decaying root of v^2 + P v + Q = 0.  The error of
    that start is the other (outward-growing) solution, which dies inward.  phi is normalized to 1 at r_ref.
    dens(r, v) gives rho / phi^2."""

    def __init__(self, P, Q, dens, r_lo, r_far, r_ref):
        p, q = P(r_far), Q(r_far)
        v0 = (-p - np.sqrt(p*p - 4*q))/2
        rhs = lambda r, y: [-y[0]*y[0] - P(r)*y[0] - Q(r), y[0]]
        self.sol = solve_ivp(rhs, (r_far, r_lo), [v0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
        if not self.sol.success:
            raise RuntimeError('Riccati integration failed: %s' % self.sol.message)
        self.r_far, self.dens = r_far, dens
        self.L_ref = float(self.sol.sol(r_ref)[1])

    def v(self, r):
        return self.sol.sol(r)[0]

    def phi2(self, r):
        return np.exp(2*(self.sol.sol(r)[1] - self.L_ref))

    def integral(self, R1, R2=None):
        """int_R1^R2 rho[phi] dr (R2 = None: to infinity, the part beyond r_far by its local exponential)"""
        top = self.r_far if R2 is None else R2
        edges = np.linspace(R1, top, max(int(np.ceil((top - R1)/PANEL)), 1) + 1)
        xs, ws = EL.gauss(edges)
        r = xs.ravel()
        f = self.dens(r, self.v(r))*self.phi2(r)
        tot = float(np.sum(ws.ravel()*f))
        if R2 is None:
            vf = float(self.v(self.r_far))
            tot += float(self.dens(np.array([self.r_far]), np.array([vf]))[0]*self.phi2(self.r_far))/(2*abs(vf))
        return tot


# ---- planted toy
def toy(mut):
    import energy557_plant as PL
    import energy569_toy as TOY
    pk = os.path.join(tempfile.gettempdir(), 'energy569_toy_current.pkl')
    PL.derive(None, pk)
    ejm = EL.EJ(pk)
    sg, a = +1, PL.A_CAV
    rc, R = a + 1.0, a + 3.0
    rows = []
    for g0 in TOY.G0S:
        ws = PL.root(sg, g0, PL.uncoupled(sg))
        sig = ws.real
        am0, _ = TOY.family(sg, g0, sig + 0j)
        E3 = TOY.energies(ejm, sg, g0, sig + 0j, am0, (R,))[R][0]
        c3, _, _ = TOY.ext_amp(sg, g0, sig + 0j, am0, R)
        tau_cf = abs(TOY.E_cl(sg, sig + 0j, c3))/abs(E3)
        k2 = (PL.V1 - sig**2)*(1.05**2 if mut == 'kappa' else 1.0)
        kinf = np.sqrt(PL.V1 - sig**2)
        dec = Decay(lambda r: 0.0*r, lambda r: -k2 + 0.0*r, lambda r, v: (sig**2 + PL.V1) + v*v,
                    r_lo=a, r_far=R + FAR/kinf, r_ref=rc)
        xv = PL.field_vector(sg, g0, sig + 0j, am0, np.array([rc]), 'all')[0]
        phi, dphi = xv[0], xv[4]
        sh = abs(dphi/phi - dec.v(rc))/abs(dec.v(rc))
        tail = (-sg/4)*abs(phi)**2*dec.integral(R)
        tau = tail/E3
        rows.append(dict(g0=g0, sigma=sig, E3=E3, tau=tau, tau_cf=tau_cf, rel=abs(tau/tau_cf - 1), sh=float(sh)))
    return rows


# ---- star
def capture_measure(mid, work):
    """energy557_real.measure(mid) unchanged; returns its record, the x^ of its split call and the node radii"""
    import energy557_real as R5
    cap = {}
    orig = EL.split

    def rec(x, E, masks):
        cap.setdefault('X', x)
        cap.setdefault('E', E)
        cap.setdefault('masks', masks)
        return orig(x, E, masks)

    EL.split = rec
    try:
        o = R5.measure(mid, outprefix=os.path.join(work, mid))
    finally:
        EL.split = orig
    z = np.load(os.path.join(work, mid + '.npz'))
    return o, cap, z['rn'].ravel(), z


def rho_coef(r, a, b, sigma, w, LL, mut):
    """(c0, c1): rho = c0 |psi|^2 + c1 |psi'|^2"""
    c0 = (b*r*r/a)*sigma**2 + (b/a)*(LL*a*a + (a*a - w*w)*r*r)
    c1 = (a*r*r/b)*(0.0 if mut == 'noderiv' else 1.0)
    return c0, c1


def kg_decay(M, om, LL, sigma, w, r_lo, r_far, r_ref, mut):
    Mk = 0.0 if mut == 'flat' else M
    A = lambda r: 1 - 2*Mk/r
    P = lambda r: 2/r + (2*Mk/r**2)/A(r)
    Q = lambda r: (om**2/A(r) - LL/r**2 - 1)/A(r)

    def dens(r, v):
        a = np.sqrt(A(r))
        c0, c1 = rho_coef(r, a, 1/a, sigma, w, LL, mut)
        return c0 + c1*v*v
    return Decay(P, Q, dens, r_lo, r_far, r_ref)


def star_mode(mid, work, mut):
    import ellscale556_lib as E5
    import realaxis554_star as rs
    import energy557_real as R5
    st_rec = json.load(open(os.path.join(STORED, mid + '.json')))
    o, cap, ry, z = capture_measure(mid, work)
    md = E5.MODE[mid]
    st = rs.Star(E5.SNAP[md['star']], ell=md['ell'])
    sigma, w, LL, M, re_ = o['sigma'], st.wp, st.LL, st.M, st.r_edge
    rr = dict(E=abs(o['E']['E']/st_rec['E']['E'] - 1), ratio=abs(o['ratio']/st_rec['ratio'] - 1))
    X = cap['X']
    al, al_r = (X[:, 4] + 1j*X[:, 5])/2, (X[:, 16] + 1j*X[:, 17])/2
    be, be_r = (X[:, 4] - 1j*X[:, 5])/2, (X[:, 16] - 1j*X[:, 17])/2
    # DF on the true background
    sel = (ry >= re_ + DF_WIN[0]) & (ry <= re_ + DF_WIN[1])
    parts = EL.split(X[sel], cap['E'][sel], {k: cap['masks'][k] for k in ('kin', 'grad')})
    e_el = parts['kin'] + parts['grad']
    bg = R5.bgvals(st, ry[sel])[0]
    c0, c1 = rho_coef(ry[sel], bg['a'], bg['b'], sigma, w, LL, mut)
    e_fm = EPS*(c0*(abs(al[sel])**2 + abs(be[sel])**2) + c1*(abs(al_r[sel])**2 + abs(be_r[sel])**2))
    df = float(np.max(np.abs(e_fm - e_el)/np.abs(e_el)))
    # sidebands: (name, field, derivative, lab frequency)
    oms = (w - sigma, w + sigma) if mut != 'swap' else (w + sigma, w - sigma)
    sides = (('alpha', al, al_r, oms[0]), ('beta', be, be_r, oms[1]))
    Rcut = st_rec['E']['R']
    edges = z['edges']
    wn = (np.diff(edges)[:, None]*st.gw[None, :]).ravel()      # Gauss weights of the recorded nodes (measure's panels)
    bga = R5.bgvals(st, ry)[0]
    c0a, c1a = rho_coef(ry, bga['a'], bga['b'], sigma, w, LL, None)
    out = dict(id=mid, star=md['star'], ell=md['ell'], sigma=sigma, r_edge=re_, R_E=st_rec['R_E'], R_cut=Rcut,
               kappa557=st_rec['kappa_tail'], E=st_rec['E']['E'], ratio=st_rec['ratio'], RR=rr, DF=df, M=M, w=w)
    # CP: metric source in the scalar rows at r_c, and the background there
    k = int(np.argmin(np.abs(ry - (re_ + D_MATCH))))
    r1 = np.array([ry[k]])
    _, f1, fp1 = R5.bgvals(st, r1)
    f1, u1 = float(f1[0]), float(fp1[0]/f1[0])
    ya = al[k]/(R5.CSC*f1)
    yb = be[k]/(R5.CSC*f1)
    y = np.array([X[k, 0], X[k, 1]/1j, X[k, 3], ya, al_r[k]/(R5.CSC*f1) - u1*ya, yb, be_r[k]/(R5.CSC*f1) - u1*yb])
    Tm = R5.Tat(st, sigma, r1)[0]
    cp = [float(abs(Tm[i, :3] @ y[:3])/sum(abs(Tm[i, j]*y[j]) for j in range(3, 7))) for i in (4, 6)]
    A1, B1, _, F21 = st.bgx(r1)
    out['CP'] = dict(alpha=cp[0], beta=cp[1], A_rel=float(A1[0]/(1 - 2*M/r1[0]) - 1), LAM_F2=float(st.LAM*F21[0]))
    for tag, dm in (('nom', D_MATCH), ('spr', D_SPREAD)):
        k = int(np.argmin(np.abs(ry - (re_ + dm))))
        rc = float(ry[k])
        tails, shs, info = [], [], []
        for name, psi, dpsi, om in sides:
            kinf = np.sqrt(1 - om**2)
            r_lo = min(rc, Rcut, re_ + D_MATCH) - 1.0
            dec = kg_decay(M, om, LL, sigma, w, r_lo, max(Rcut, rc) + FAR/kinf, rc, mut)
            vk = float(dec.v(rc))
            vd = complex(dpsi[k]/psi[k])
            shs.append(abs(vd - vk)/abs(vk))
            amp2 = abs(psi[k])**2
            t = (EPS/2)*amp2*dec.integral(Rcut)
            tails.append(t)
            d = dict(side=name, om=om, kappa_inf=float(kinf), v_rc=vk, v_data=vd.real, v_data_im=vd.imag,
                     v_Rcut=float(dec.v(Rcut)), tail=t)
            if tag == 'nom' and Rcut > rc + 1.0:
                ka, kb = int(np.argmin(np.abs(edges - rc))), int(np.argmin(np.abs(edges - Rcut)))
                s = (ry >= edges[ka]) & (ry <= edges[kb])
                d['IN_stored'] = float(np.sum(wn[s]*(EPS/2)*(c0a[s]*abs(psi[s])**2 + c1a[s]*abs(dpsi[s])**2)))
                d['IN_kg'] = (EPS/2)*amp2*dec.integral(float(edges[ka]), float(edges[kb]))
            info.append(d)
        tau = sum(tails)/st_rec['E']['E']
        out[tag] = dict(r_c=rc, SH=max(shs), tau=tau, sides=info)
        if tag == 'nom' and Rcut > rc + 1.0:
            ka, kb = int(np.argmin(np.abs(edges - rc))), int(np.argmin(np.abs(edges - Rcut)))
            Sc = z['E_kin'] + z['E_grad']
            out['IN'] = dict(r1=float(edges[ka]), r2=float(edges[kb]), stored=float(Sc[kb] - Sc[ka]),
                             kg=float(sum(d['IN_kg'] for d in info)))
    out['SP'] = abs(out['spr']['tau'] - out['nom']['tau'])/abs(out['nom']['tau'])
    out['ratio_corr'] = out['ratio']/(1 + out['nom']['tau'])
    return out


def dev(mid, work):
    """the development look: psi'/psi of each sideband against the Klein-Gordon v over the exterior (no tail)"""
    import ellscale556_lib as E5
    import realaxis554_star as rs
    o, cap, ry, z = capture_measure(mid, work)
    md = E5.MODE[mid]
    st = rs.Star(E5.SNAP[md['star']], ell=md['ell'])
    sigma, w, LL, M, re_ = o['sigma'], st.wp, st.LL, st.M, st.r_edge
    X = cap['X']
    sides = (('alpha', (X[:, 4] + 1j*X[:, 5])/2, (X[:, 16] + 1j*X[:, 17])/2, w - sigma),
             ('beta', (X[:, 4] - 1j*X[:, 5])/2, (X[:, 16] - 1j*X[:, 17])/2, w + sigma))
    print('%s sigma %.6f w %.6f M %.4f r_edge %.3f rend %.3f' % (mid, sigma, w, M, re_, o['rend']))
    for name, psi, dpsi, om in sides:
        kinf = np.sqrt(1 - om**2)
        dec = kg_decay(M, om, LL, sigma, w, re_ + 3.0, o['rend'] + FAR/kinf, o['rend'], None)
        print('  %s om %.6f kappa_inf %.4f' % (name, om, kinf))
        for dd in np.arange(3.0, o['rend'] - re_ + 1e-9, 1.5):
            k = int(np.argmin(np.abs(ry - (re_ + dd))))
            vk = float(dec.v(ry[k]))
            vd = dpsi[k]/psi[k]
            print('    r - r_edge %6.2f  v_data %+.8f %+.1ei  v_KG %+.8f  rel %.2e' % (ry[k] - re_, vd.real, vd.imag, vk,
                                                                                    abs(vd - vk)/abs(vk)))


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    work = os.path.expanduser(arg['work']) if arg.get('work') else tempfile.mkdtemp(prefix='energy576_')
    os.makedirs(work, exist_ok=True)
    t0 = time.time()
    if arg.get('dev'):
        dev(arg['dev'], work)
        return 0
    lines = []
    p = lambda s: (print(s, flush=True), lines.append(s))
    ok = True
    trows = toy(mut)
    p('TP planted toy (energy557_plant, a = 4, V1 = 2, sg = +1): r_c = a + 1, R = a + 3; tau against energy569_toy closed form')
    p('  %-7s %-14s %-12s %-12s %-9s %-9s' % ('g0', 'sigma0', 'tau (here)', 'tau (closed)', 'rel', 'SH'))
    for r in trows:
        p('  %-7.4f %-14.10f %.6e %.6e %.1e  %.1e' % (r['g0'], r['sigma'], r['tau'], r['tau_cf'], r['rel'], r['sh']))
    tp = all(r['rel'] <= BAR_TP for r in trows)
    p('TP tau equals the closed form to %.0e at all four g0: %s' % (BAR_TP, 'PASS' if tp else 'FAIL'))
    ok &= tp
    if 'toy' in arg:
        p('RESULT %s mutation=%s (toy only)  %.0fs' % ('PASS' if ok else 'FAIL', mut, time.time() - t0))
        return 0 if ok else 1
    import ellscale556_lib as E5
    ids = arg['modes'].split(',') if arg.get('modes') else [m[0] for m in sorted(E5.MODES, key=lambda m: (m[1] != '1.30', m[2], m[3]))]
    res = []
    for mid in ids:
        o = star_mode(mid, work, mut)
        res.append(o)
    p('')
    p('Star: tau_E = E_cl(>R_E) / E_res(<R_E), matching at r_c = r_edge + %g (spread: r_edge + %g); v = psi\'/psi of the' % (D_MATCH, D_SPREAD))
    p('slower sideband at R_E (Klein-Gordon) against #557\'s kappa; corrected = ratio / (1 + tau_E)')
    p('%-8s %8s %6s | %7s %7s | %10s %8s | %8s %8s %8s | %10s %10s' % (
        'id', 'sigma0', 'RE-re', 'kap557', '-v(RE)', 'tau_E', 'spread', 'RR', 'DF', 'SH', 'ratio-1', 'corr-1'))
    for o in res:
        sl = max(o['nom']['sides'], key=lambda d: d['v_Rcut'])
        p('%-8s %8.5f %6.2f | %7.4f %7.4f | %10.3e %8.1e | %8.1e %8.1e %8.1e | %+10.3e %+10.3e' % (
            o['id'], o['sigma'], o['R_E'] - o['r_edge'], o['kappa557'], -sl['v_Rcut'], o['nom']['tau'], o['SP'],
            max(o['RR'].values()), o['DF'], o['nom']['SH'], o['ratio'] - 1, o['ratio_corr'] - 1))
    for o in res:
        if 'IN' in o:
            q = o['IN']
            p('IN %s: scalar energy between the edges %.2f and %.2f: stored %+.6e, Klein-Gordon %+.6e (rel %+.2e); E(<R_E) %+.6e' % (
                o['id'], q['r1'], q['r2'], q['stored'], q['kg'], q['stored']/q['kg'] - 1, o['E']))
            for d in o['nom']['sides']:
                p('   %-5s stored %+.4e  Klein-Gordon %+.4e  stored - KG %+.4e = %+.2e of E(<R_E)' % (
                    d['side'], d['IN_stored'], d['IN_kg'], d['IN_stored'] - d['IN_kg'], (d['IN_stored'] - d['IN_kg'])/o['E']))
    p('')
    p('Per sideband at r_c: SH, CP (metric-source share of the row), tail E_cl(>R_E); background at r_c')
    p('%-8s | %8s %8s %8s %11s | %8s %8s %8s %11s | %10s %9s' % ('id', 'SH a', 'CP a', '-v a', 'tail a', 'SH b', 'CP b', '-v b',
                                                               'tail b', 'A/Schw-1', 'LAM F2'))
    for o in res:
        sa, sb = o['nom']['sides']
        sh = lambda d: abs(d['v_data'] - d['v_rc'])/abs(d['v_rc'])
        p('%-8s | %8.1e %8.1e %8.4f %+11.3e | %8.1e %8.1e %8.4f %+11.3e | %+10.1e %9.1e' % (
            o['id'], sh(sa), o['CP']['alpha'], -sa['v_rc'], sa['tail'], sh(sb), o['CP']['beta'], -sb['v_rc'], sb['tail'],
            o['CP']['A_rel'], o['CP']['LAM_F2']))
    rr = all(max(o['RR'].values()) <= BAR_RR for o in res)
    df = all(o['DF'] <= BAR_DF for o in res)
    sh = all(o['nom']['SH'] <= BAR_SH for o in res)
    dev0 = max(abs(o['ratio'] - 1) for o in res)
    dev1 = max(abs(o['ratio_corr'] - 1) for o in res)
    tmax = max(o['nom']['tau'] for o in res)
    p('')
    p('largest tau_E %.3e (%s); largest |ratio - 1| %.4e, with the tail %.4e; tau_E > 1 %% at %d modes' % (
        tmax, max(res, key=lambda o: o['nom']['tau'])['id'], dev0, dev1, sum(o['nom']['tau'] > 0.01 for o in res)))
    for name, v, bar, vals in (('RR rerun of measure reproduces E and ratio', rr, BAR_RR, [max(o['RR'].values()) for o in res]),
                               ('DF sideband density = kin + grad', df, BAR_DF, [o['DF'] for o in res]),
                               ('SH sideband log-derivative = Klein-Gordon at r_c', sh, BAR_SH, [o['nom']['SH'] for o in res])):
        bad = [o['id'] for o, x in zip(res, vals) if x > bar]
        p('%-50s bar %.0e  max %.1e  %s%s' % (name, bar, max(vals), 'PASS' if v else 'FAIL',
                                             '' if v else '  (%d of %d: %s)' % (len(bad), len(res), ', '.join(bad))))
        ok &= v
    p('RESULT %s mutation=%s  %.0fs' % ('PASS' if ok else 'FAIL', mut, time.time() - t0))
    if arg.get('out'):
        open(arg['out'], 'w').write('\n'.join(lines) + '\n')
    if arg.get('json'):
        json.dump(dict(mutate=mut, toy=trows, modes=res, ok=bool(ok)), open(arg['json'], 'w'), indent=1, default=float)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
