"""
#557, the measurement: the canonical energy E of the real-axis eigenfunction of #554 at sigma_0 and the radiative flux of its
outgoing wave, for the 21 modes of #554/#556 (README of negative-mass-raw I557-rpi5).

For a mode (id, star, l, sigma_0 and eta from #556's R1 record) the interior solution of realaxis554_star.Star is integrated
again with the QR chain and the collocation stage values recorded (what scatter() discards), the null vector of the match at
r_m is carried back to every Gauss node, then outward through the exterior panels to r_end (scalar sidebands decay, the wave is
neutral).  The fields y = (H0, w1, K, a, a1, b, b1) of #554 map to u^ = (H0, H1, H2, K, F, G) of energy557_current.py:
  H1 = i w1, H2 = H0, F = c f (a + b), G = c f (a - b) / i,  c = 1/2,  f the background scalar,  u = Re(u^ e^{st}), s = i sigma.
Checks that must be able to fail (mutations in brackets):
  R0  the six perturbation equations of energy557_linearize.py on the mapped fields at every node:  max |res| / sum |terms| <= 1e-6
      (swapab, c2, noH0p, noi);  the rows share nothing with #554's coefficient code, so this also compares the two derivations.
  R1  j_H = 0 at every node (standing wave), relative to the sum of absolute terms, <= 1e-10 (noi).
  R2  L_out read at r_edge + 18 and r_edge + 25 agrees to 1e-6 (noH0p).
  RM  the carried solution at r_end equals the wave decomposition (cc, cs) of #554 on the metric components, <= 1e-6 (csign).
  split  the four parts sum to E to 1e-12.
E(<R) = 1/2 int e_H dr is read at R_E = r_edge + max(12, ln(1e3) / (2 kappa)), kappa = sqrt(1 - (w + sigma)^2) the slowest scalar
sideband (Ecut3 reads it at r_edge + 3).  Beyond r_edge the background scalar and its sidebands decay and E(<R) settles; inside
the tail it is not defined (e -> e + dA/dr moves it by A(R), which is of the order of the wave amplitude squared once the tail is gone).
The outgoing wave is A_out (g_c - i g_s) of #554's Zerilli columns, L_out = 1/2 j_H of it alone.  On the real axis
|W_in| = |W_out| and at the resonance center S = -S_bg, so the emitted amplitude is 2 A_out and L_e = 4 L_out (energy557_plant.py).
Predicted rate Re s = -L_e / (2 E)  (noBW: L_out alone).

  python energy557_real.py --id=130l3n1 [--mutate=swapab|c2|noH0p|noi|csign|drop_H0F|Ecut3|noBW] [--out=PREFIX] [--profile=1] [--blind=1]
                           [--e1=BAR] [--settled=BAR]
Exit 0 when the per-mode checks hold, 1 otherwise, 2 on a crash.  --blind prints the checks only.
--e1=BAR adds E1 to the exit status (E < 0 and |ratio - 1| <= BAR), --settled=BAR adds E_spread_rel <= BAR; each prints one more line.  Without them
(the module defaults E1_BAR = SETTLED_BAR = None) the output and the exit status are those of #557.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ellscale556_lib as E5
import energy557_lib as EL

RAW = os.path.expanduser(os.environ.get('I557_RAW', '~/Source/negative-mass-raw/I557-rpi5'))
R556 = os.path.expanduser('~/Source/negative-mass-raw/I556-rpi5/runs')
EJ_PKL = {None: RAW + '/derive/current_none.pkl', 'drop_H0F': RAW + '/derive/current_drop_H0F.pkl'}
CSC = 0.5
BAR_J = 1e-10     # R1: max |j_H| over all nodes, relative to the sum of absolute terms (standing wave: zero by the phase pattern)
BAR_R = 1e-6      # R2: L_out read at two radii
BAR_R0 = 1e-6     # R0: the six perturbation equations on the mapped fields, max over interior nodes of |res|/sum|terms|
EMIT = 4.0
DSTEP = 3e-4      # relative step of the fourth-order central differences for T' and f''
BAR_RM = 1e-6     # RM: carried solution against the wave decomposition at the far radius, metric components
DE_MIN = 12.0     # R_E - r_edge is at least this and at least ln(1e3) / (2 kappa), kappa the slowest scalar sideband
D_L1, D_L2 = 18.0, 25.0   # L_out is read at r_edge + these (background scalar below 1e-15 of its edge value)
PROFILE_D = (0.0, 3.0, 6.0, 9.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0)
MUTS = (None, 'swapab', 'c2', 'noH0p', 'csign', 'noi', 'drop_H0F', 'Ecut3', 'noBW')
E1_BAR = None         # set by --e1 or by the caller (mut568_energy.py)
SETTLED_BAR = None    # set by --settled or by the caller
SETTLED_NOTE = None   # report-only second bar for E_spread_rel, set by the caller
LAST_CHECKS = {}      # E0, and E1 / SETTLED when a bar is set: True when the check holds, of the last main()


def props_stage(Tn, h, gx, gw, GA):
    """as realaxis554_star.propagators, with the stage matrices W (Y_j = W_j y_a) returned as well"""
    P, m, d, _ = Tn.shape
    ii = np.arange(d)
    big = np.zeros((P, m, d, m, d))
    for j in range(m):
        big[:, j, ii, j, ii] += 1.0
    big -= h[:, None, None, None, None]*np.einsum('jk,pkac->pjakc', GA, Tn)
    rhs = np.zeros((P, m, d, d))
    for j in range(m):
        rhs[:, j, ii, ii] = 1.0
    W = np.linalg.solve(big.reshape(P, m*d, m*d), rhs.reshape(P, m*d, d)).reshape(P, m, d, d)
    TW = np.einsum('pjab,pjbc->pjac', Tn, W)
    return W, np.eye(d)[None] + h[:, None, None]*np.einsum('j,pjac->pac', gw, TW)


def bgvals(st, r):
    A, B, u, F2 = st.bgx(r)
    f = np.sqrt(F2)
    return dict(a=np.sqrt(A), b=np.sqrt(B), P0=f, P1=u*f), f, u*f


def Tat(st, sigma, r):
    """T of y' = T y for the real-axis variables at the radii r (N, 7, 7), real for real sigma"""
    import indep_polar501_coef as cf
    r = np.atleast_1d(np.asarray(r, float))
    A, B, u, F2 = st.bgx(r)
    T, c = cf.coef(r, A, B, u, F2, 1j*sigma, st.wp, st.Qp, st.LL, st.LAM, st.MU)
    return (T*st.Fct[None]).real


def jets(st, sigma, r, y, mut=None):
    """(u^, u^_r, u^_rr), each (N, 6) complex, of the fields (H0, H1, H2, K, F, G) from y (N, 7) = (H0, w1, K, a, a1, b, b1) at r.
    y' = T y, y'' = T' y + T y' (T' and f'' by fourth-order central differences, step DSTEP r)."""
    r = np.atleast_1d(np.asarray(r, float))
    y = np.atleast_2d(y)
    T = Tat(st, sigma, r)
    d = DSTEP*r
    Tp = (-Tat(st, sigma, r + 2*d) + 8*Tat(st, sigma, r + d) - 8*Tat(st, sigma, r - d) + Tat(st, sigma, r - 2*d))/(12*d)[:, None, None]
    yp = np.einsum('nab,nb->na', T, y)
    ypp = np.einsum('nab,nb->na', Tp, y) + np.einsum('nab,nb->na', T, yp)
    _, f, fp = bgvals(st, r)
    fpp = (-bgvals(st, r + 2*d)[2] + 8*bgvals(st, r + d)[2] - 8*bgvals(st, r - d)[2] + bgvals(st, r - 2*d)[2])/(12*d)
    c = CSC*(2.0 if mut == 'c2' else 1.0)
    ia, ia1, ib, ib1 = (3, 4, 5, 6) if mut != 'swapab' else (5, 6, 3, 4)
    a, a1, b, b1 = y[:, ia], y[:, ia1], y[:, ib], y[:, ib1]
    a1p, b1p = yp[:, ia1], yp[:, ib1]
    ap, bp = yp[:, ia], yp[:, ib]
    F0, G0 = c*f*(a + b), c*f*(a - b)/1j
    F1, G1 = c*(fp*(a + b) + f*(ap + bp)), c*(fp*(a - b) + f*(ap - bp))/1j
    F2, G2 = c*(fpp*(a + b) + 2*fp*(ap + bp) + f*(a1p + b1p)), c*(fpp*(a - b) + 2*fp*(ap - bp) + f*(a1p - b1p))/1j
    out = []
    for k, (Fk, Gk) in enumerate(((F0, G0), (F1, G1), (F2, G2))):
        Hk, wk, Kk = (y, yp, ypp)[k][:, 0], (y, yp, ypp)[k][:, 1], (y, yp, ypp)[k][:, 2]
        if mut == 'noH0p' and k == 1:
            Hk = 0*Hk
        out.append(np.stack([Hk, (1.0 if mut == 'noi' else 1j)*wk, Hk, Kk, Fk, Gk], 1))
    return out


def uvec(st, sigma, r, y, mut=None):
    """x^ = (u^, s u^, u^_r), (N, 18)"""
    U = jets(st, sigma, r, y, mut)
    return np.concatenate([U[0], 1j*sigma*U[0], U[1]], 1)


def tail_scale(st, sigma):
    """decay rate of the slowest scalar sideband (frequencies w -+ sigma) of the star's exterior"""
    return min(np.sqrt(1 - (st.w - sigma)**2), np.sqrt(1 - (st.w + sigma)**2))


def measure(mid, mut=None, ej=None, outprefix=None):
    import realaxis554_star as rs
    md = E5.MODE[mid]
    star, ell = md['star'], md['ell']
    E5.setenv(star)
    d = json.load(open(os.path.join(R556, 'R1_%s.json' % mid)))
    lad = [m for m in d['ladder'] if m['guess'] == E5.LADDER[1] and 'error' not in m][0]
    sigma, eta_known = lad['sig0'], lad['eta']
    t0 = time.time()
    st = rs.Star(E5.SNAP[star], ell=ell)
    assert abs(st.r_edge - E5.R_EDGE[star]) < 1e-12
    re_ = st.r_edge
    kap = tail_scale(st, sigma)
    dE = max(DE_MIN, np.log(1e3)/(2*kap)) if mut != 'Ecut3' else 3.0     # R_E - r_edge: the slowest sideband's energy density down by 1e-3
    R_E = re_ + dE
    rend = min(max(R_E + 6.0, re_ + D_L2 + 1.0), st.rfar)
    assert rend > st.rm
    # interior: the recorded chain of #554's scatter, null vector carried back to every panel
    edges = st._edges_int
    Tn, h = st._T(sigma, edges)
    W, Pint = props_stage(Tn, h, st.gx, st.gw, st.GA)
    Y, _ = np.linalg.qr(st.regular_start(sigma))
    starts, Rs = [], []
    for k in range(len(Pint)):
        starts.append(Y)
        Y, Rk = np.linalg.qr(Pint[k] @ Y)
        Rs.append(Rk)
    sol = st.scatter(sigma, full=True)
    c_int, (cc, cs_) = sol['c_int'], -sol['c_wave']          # Y_int c_int = -Y_x c_q: the solution is minus the scattering sum
    if mut == 'csign':
        cs_ = -cs_
    same = float(np.max(np.abs(np.abs(Y) - np.abs(sol['Yint']))))
    cks = [None]*(len(Pint) + 1)
    cks[-1] = c_int
    for k in range(len(Pint) - 1, -1, -1):
        cks[k] = np.linalg.solve(Rs[k], cks[k + 1])
    ynode = [np.stack([W[k] @ (starts[k] @ cks[k]) for k in range(len(Pint))])]
    rnode = [edges[:-1, None] + np.diff(edges)[:, None]*st.gx[None, :]]
    wnode = [np.diff(edges)[:, None]*st.gw[None, :]]
    # exterior: the same solution carried outward (scalar sidebands decay, the wave is neutral)
    y0 = Y @ c_int
    n_ext = int(np.ceil((rend - st.rm)/st.hext))
    eex = np.linspace(st.rm, rend, n_ext + 1)
    Tx, hx = st._T(sigma, eex)
    Wx, Px = props_stage(Tx, hx, st.gx, st.gw, st.GA)
    yx, ys = y0.copy(), []
    for k in range(n_ext):
        ys.append(Wx[k] @ yx)
        yx = Px[k] @ yx
    yend = yx
    ynode.append(np.stack(ys))
    rnode.append(eex[:-1, None] + np.diff(eex)[:, None]*st.gx[None, :])
    wnode.append(np.diff(eex)[:, None]*st.gw[None, :])
    edges_all = np.concatenate([edges, eex[1:]])
    yn, rn, wn = [np.concatenate(z, 0) for z in (ynode, rnode, wnode)]
    P, m = yn.shape[:2]
    ry = rn.ravel()
    bg = bgvals(st, ry)[0]
    ejm = EL.EJ(ej or EJ_PKL['drop_H0F' if mut == 'drop_H0F' else None])
    ev = dict(w=st.wp, eps=st.Q/(8*np.pi), LAM=st.LAM, MU=st.MU, LL=st.LL, r=ry, **bg)
    rows = EL.Rows(EJ_PKL[None])
    U = jets(st, sigma, ry, yn.reshape(-1, 7), mut)
    res, rscale = rows.residual(1j*sigma, U, **ev)
    rel = np.abs(res)/np.maximum(rscale, 1e-300)
    sel = ry > 0.05
    r0 = float(np.max(rel[sel]))
    r0row = [float(np.max(rel[sel, i])) for i in range(6)]
    X = np.concatenate([U[0], 1j*sigma*U[0], U[1]], 1)
    Em, Jm = ejm.mats(**ev)
    eH = EL.form(X, Em).reshape(P, m)
    jn = EL.form(X, Jm).reshape(P, m)
    jscale = EL.form(X, np.abs(Jm)).reshape(P, m)
    masks = EL.part_masks(6, (4, 5))
    parts = {k: v.reshape(P, m) for k, v in EL.split(X, Em, masks).items()}
    cum = lambda v: np.concatenate([[0.0], np.cumsum((wn*v).sum(1))])/2
    cumE, cumAbs = cum(eH), cum(np.abs(eH))
    cumP = {k: cum(v) for k, v in parts.items()}
    split_resid = float(np.max(np.abs(sum(cumP.values()) - cumE))/max(np.max(np.abs(cumE)), 1e-300))
    jmax = float(np.max(np.abs(jn)/np.maximum(jscale, 1e-300)))
    # outgoing wave: the zero-scalar Zerilli vectors, exact where the background scalar is gone
    Aout, Ain = (cc + 1j*cs_)/2, (cc - 1j*cs_)/2
    A_L = [re_ + D_L1, re_ + D_L2]
    F2L = [float(st.bgx(np.array([x]))[3][0]) for x in A_L]
    F2e = float(st.bgx(np.array([re_]))[3][0])
    fl = []
    for rr in A_L:
        (Zc, Zcp), (Zs, Zsp) = st.zerilli_out(sigma, rr)
        gc, gs = st.gw_vector(sigma, rr, Zc, Zcp), st.gw_vector(sigma, rr, Zs, Zsp)
        bgx = bgvals(st, np.array([rr]))[0]
        evx = dict(w=st.wp, eps=st.Q/(8*np.pi), LAM=st.LAM, MU=st.MU, LL=st.LL, r=np.array([rr]), **bgx)
        Jx = ejm.mats(**evx)[1]
        rj = {}
        for name, yv in (('out', Aout*(gc - 1j*gs)), ('in', Ain*(gc + 1j*gs)), ('all', cc*gc + cs_*gs)):
            Xv = uvec(st, sigma, np.array([rr]), yv[None], mut)
            rj[name] = float(EL.form(Xv, Jx)[0])/2
        fl.append(rj)
    Lout = fl[0]['out']
    # the carried solution against the wave decomposition at the far radius (metric components)
    (Zc, Zcp), (Zs, Zsp) = st.zerilli_out(sigma, rend)
    gw = cc*st.gw_vector(sigma, rend, Zc, Zcp) + cs_*st.gw_vector(sigma, rend, Zs, Zsp)
    RM = float(np.max(np.abs(yend[:3] - gw[:3]))/np.max(np.abs(gw[:3])))
    out = dict(id=mid, star=star, ell=ell, sigma=sigma, eta_known=eta_known, Re_s_known=-eta_known, r_edge=re_, rm=st.rm, rend=rend,
               R_E=R_E, kappa_tail=float(kap), mutate=mut, Yint_diff=same, R0=r0, R0_rows=r0row, jmax_rel=jmax, split_resid=split_resid,
               F2_over_edge_at_L=[x/F2e for x in F2L], flux=fl, L_out=Lout, RM=RM,
               R2=abs(fl[1]['out']/Lout - 1),
               Win=repr(complex(sol['Win'])), S_abs=float(abs(sol['S'])), sec=time.time() - t0)
    def at(R):
        k = int(np.argmin(np.abs(edges_all - R)))
        return dict(R=float(edges_all[k]), E=float(cumE[k]), Eabs=float(cumAbs[k]), **{kk: float(vv[k]) for kk, vv in cumP.items()})
    out['profile'] = [dict(d=dd, **at(re_ + dd)) for dd in PROFILE_D if re_ + dd <= rend]
    eE = at(R_E)
    out['E'] = eE
    out['E_spread'] = [at(R_E + dd)['E'] for dd in (-3.0, 0.0, 3.0, 6.0) if R_E + dd <= rend]
    out['E_spread_rel'] = float(np.ptp(out['E_spread'])/abs(eE['E']))
    out['Re_s_pred'] = float(-(1.0 if mut == 'noBW' else EMIT)*Lout/(2*eE['E']))
    out['Re_s_pred_literal'] = float(-Lout/(2*eE['E']))
    out['ratio'] = out['Re_s_pred']/out['Re_s_known']
    out['ratio_literal'] = out['Re_s_pred_literal']/out['Re_s_known']
    out['ok_checks'] = bool(r0 <= BAR_R0 and jmax <= BAR_J and out['R2'] <= BAR_R and RM <= BAR_RM and split_resid <= 1e-12)
    if outprefix:
        json.dump(out, open(outprefix + '.json', 'w'), indent=1)
        np.savez(outprefix + '.npz', edges=edges_all, E=cumE, Eabs=cumAbs, rn=rn, **{'E_' + k: v for k, v in cumP.items()})
    return out


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in MUTS:
        raise SystemExit('unknown mutation %s' % mut)
    e1_bar = float(arg['e1']) if arg.get('e1') else E1_BAR
    settled_bar = float(arg['settled']) if arg.get('settled') else SETTLED_BAR
    if arg.get('blind') and (e1_bar is not None or settled_bar is not None):
        raise SystemExit('--blind prints the per-mode checks only; E1 and the settled bar read E')
    try:
        o = measure(arg['id'], mut, arg.get('ej'), arg.get('out'))
    except Exception:
        import traceback
        traceback.print_exc()
        return 2
    e = o['E']
    if arg.get('blind'):
        print('%s l=%d sigma0 %.10f | R_E %.2f rend %.2f kappa %.3f | R0 %.1e jH %.1e RM %.1e R2 %.1e split %.1e | checks %s  %.0fs' % (
            o['id'], o['ell'], o['sigma'], o['R_E'], o['rend'], o['kappa_tail'], o['R0'], o['jmax_rel'], o['RM'], o['R2'], o['split_resid'],
            'ok' if o['ok_checks'] else 'FAIL', o['sec']), flush=True)
        return 0 if o['ok_checks'] else 1
    print('%s l=%d sigma0 %.10f Re s %.4e | R_E %.2f E %+.5e [kin %+.3e grad %+.3e metric %+.3e cross %+.3e] spread %.1e | '
          'R0 %.1e jH %.1e RM %.1e R2 %.1e | L_out %+.4e pred %.4e ratio %.3f (literal %.3f)  %.0fs' % (
              o['id'], o['ell'], o['sigma'], o['Re_s_known'], o['R_E'], e['E'], e['kin'], e['grad'], e['metric'], e['cross'],
              o['E_spread_rel'], o['R0'], o['jmax_rel'], o['RM'], o['R2'], o['L_out'], o['Re_s_pred'], o['ratio'],
              o['ratio_literal'], o['sec']), flush=True)
    if arg.get('profile'):
        for q in o['profile']:
            print('  d %5.1f R %7.2f E %+.4e Eabs %.3e kin %+.2e grad %+.2e metric %+.2e cross %+.2e' % (
                q['d'], q['R'], q['E'], q['Eabs'], q['kin'], q['grad'], q['metric'], q['cross']))
    rc = 0 if o['ok_checks'] else 1
    LAST_CHECKS.clear()
    LAST_CHECKS['E0'] = bool(o['ok_checks'])
    if e1_bar is not None:
        good = bool(e['E'] < 0 and abs(o['ratio'] - 1) <= e1_bar)
        print('E1 golden rule: E %+.4e ratio %.4f |ratio - 1| %.3e bar %.3g  %s' % (
            e['E'], o['ratio'], abs(o['ratio'] - 1), e1_bar, 'ok' if good else 'FAILS'), flush=True)
        rc = rc or (0 if good else 1)
        LAST_CHECKS['E1'] = good
    if settled_bar is not None:
        good = bool(o['E_spread_rel'] <= settled_bar)
        note = '' if SETTLED_NOTE is None else '  (against %.3g: %s)' % (SETTLED_NOTE, 'ok' if o['E_spread_rel'] <= SETTLED_NOTE else 'FAILS')
        print('SETTLED E spread %.3e bar %.3g  %s%s' % (o['E_spread_rel'], settled_bar, 'ok' if good else 'FAILS', note), flush=True)
        rc = rc or (0 if good else 1)
        LAST_CHECKS['SETTLED'] = good
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
