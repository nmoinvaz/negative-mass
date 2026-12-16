"""
#557, identity gate: 2 Re s E(<R) + F(R) = 0 at known complex zeros of #6's polar solver (README of negative-mass-raw I557-rpi5).

For each zero (id, star, l, s): s is polished on #6's D (analytic, rtol 1e-12), the regular 3-plane is integrated outward in panels
with the QR chain recorded (what #6's _integrate_plane discards), the plane is matched to #6's decaying plane at r_m, the mode is
carried back to every Gauss node of every panel, and E(<R) = 1/2 int e_H, F(R) = 1/2 (j_H(R) - j_H(r_0)) are formed with the
matrices of energy557_current.py.  The residual |2 eta E + F| / max(|2 eta E|, |F|) is reported at five radii.

  python energy557_gate.py --zero=130l2n1 [--mutate=drop_H0F|swapFG|noH0p] [--ej=PKL] --out=FILE
Exit 0 when every residual is within the bar, 1 when not (a mutated run must exit 1), 2 on a crash.
"""
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ell2cand560_lib as L0
import energy557_lib as EL

RAW = os.path.expanduser(os.environ.get('I557_RAW', '~/Source/negative-mass-raw/I557-rpi5'))
EJ_PKL = {None: RAW + '/derive/current_none.pkl', 'drop_H0F': RAW + '/derive/current_drop_H0F.pkl'}

# id: (star, l, Re s, Im s, origin).  Stored values of #502 (s1), #548 (c01) and #550 (c03)
ZEROS = {
    '130l2n1': ('1.30', 2, 9.926839e-05, 0.01906807, 'l = 2 s1 (#502, #512)'),
    '130l3n1': ('1.30', 3, 4.180437873229e-05, 0.03969344326172001, 'l = 3 c01 (#548)'),
    '130l3n3': ('1.30', 3, 3.0538728229786955e-08, 0.3877696002731, 'l = 3 c03 (#548, #550), Re s below 1e-7'),
}
FRACS = (0.2, 0.4, 0.6, 0.8, 1.0)   # radii of the check, fractions of r_m
BAR = 1e-4                         # relative residual at every radius
HMAX = 0.25


def mesh(r0, rm):
    e = [r0]
    while 3*e[-1] < HMAX:
        e.append(3*e[-1])
    n = int(np.ceil((rm - e[-1])/HMAX))
    return np.concatenate([e[:-1], np.linspace(e[-1], rm, n + 1)])


def start_plane(P, s):
    l, r0 = P.l, P.r0
    Y = np.zeros((6, 3))
    Y[0, 0] = r0**(l + 1)/l; Y[1, 0] = r0**l
    Y[2, 1] = r0**l; Y[3, 1] = l*r0**(l - 1)
    Y[4, 2] = r0**l; Y[5, 2] = l*r0**(l - 1)
    Y /= np.linalg.norm(Y, axis=0)
    return Y.astype(complex)


def record(P, s, edges, rtol):
    """integrate the regular plane panel by panel, orthonormalizing at each panel end.  Returns the panels:
    Qs (start basis), nodes (n, 6, 3) of the unit-basis solution at the Gauss nodes, R (end QR factor), and the final basis."""
    k = 3
    xs, ws = EL.gauss(edges)
    Q, _ = np.linalg.qr(start_plane(P, s))
    panels = []
    for i in range(len(edges) - 1):
        sol = solve_ivp(lambda r, yv: (P.J(r, s) @ yv.reshape(6, k)).ravel(), (edges[i], edges[i + 1]), Q.ravel(),
                        method='DOP853', rtol=rtol, atol=1e-14, dense_output=True)
        assert sol.success, sol.message
        nodes = sol.sol(xs[i]).T.reshape(len(xs[i]), 6, k)
        Qn, R = np.linalg.qr(sol.y[:, -1].reshape(6, k))
        panels.append(dict(Qs=Q, nodes=nodes, R=R))
        Q = Qn
    return panels, Q, xs, ws


def match(P, s, Qint):
    Qz, _ = P.decaying_plane(s)
    Mx = np.hstack([Qint, Qz])
    U, sv, Vh = np.linalg.svd(Mx)
    v = Vh[-1].conj()
    return v[:3], v[3:], sv


def chain(panels, c_end):
    cs = [None]*(len(panels) + 1)
    cs[-1] = c_end
    for i in range(len(panels) - 1, -1, -1):
        cs[i] = np.linalg.solve(panels[i]['R'], cs[i + 1])
    return cs


def fields(P, s, r, y, mut=None):
    """x^ = (u^, s u^, u^_r) at one r from #6's y = (H1/s, K, F, F', G/s, G'/s): u = (H0, H1, H2, K, F, G)"""
    Jm, h = _Jh(P, r, s)
    dy = Jm @ y
    d = 1e-4
    hp = [_Jh(P, r + k*d, s)[1] for k in (-2, -1, 1, 2)]
    dh = (hp[0] - 8*hp[1] + 8*hp[2] - hp[3])/(12*d)
    H0 = h @ y
    dH0 = dh @ y + h @ dy
    if mut == 'noH0p':
        dH0 = 0*dH0
    F, G = y[2], s*y[4]
    dF, dG = y[3], s*y[5]
    if mut == 'swapFG':
        F, G, dF, dG = G, F, dG, dF
    uu = np.array([H0, s*y[0], H0, y[1], F, G])
    ur = np.array([dH0, s*dy[0], dH0, dy[1], dF, dG])
    return np.concatenate([uu, s*uu, ur])


def _Jh(P, r, s):
    from polar_matrix_generated import J_and_h
    al, a, phi, u = P.st.bg(np.atleast_1d(r))
    return J_and_h(r, al[0], a[0], phi[0], u[0], P.w, P.eps, s, P.LL, P.Lam, P.Mu)


def bgvals(P, r):
    al, a, phi, u = P.st.bg(np.asarray(r, float))
    return dict(a=al, b=a, P0=phi, P1=u*phi)


def run(zid, mut=None, ej=None, rtol=1e-12, polish=True, out=None, bar=BAR):
    star, l, re, im, origin = ZEROS[zid]
    L0.setenv(star)
    import compact_polar as CP
    st, ac = CP.make_star('a' + star + '0')
    P = CP.problem(st, l, rtol=rtol)
    s = complex(re, im)
    t0 = time.time()
    info = dict(zero=zid, origin=origin, s_stored=[s.real, s.imag], l=l, star=star, rm=float(P.rm), mutate=mut, rtol=rtol, bar=bar)
    if polish:
        s0, s1 = s, s*(1 + 1e-7)
        d0, d1 = P.D(s0), P.D(s1)
        for it in range(10):
            s2 = s1 - d1*(s1 - s0)/(d1 - d0)
            s0, d0, s1 = s1, d1, s2
            d1 = P.D(s1)
            print('  polish %d: s = %.14e %+.14ej  |D| %.2e  |ds| %.1e  %.0fs' % (it, s1.real, s1.imag, abs(d1), abs(s1 - s0), time.time() - t0), flush=True)
            if abs(s1 - s0) < 1e-13*abs(s1):
                break
        s = s1
        info.update(s_polished=[s.real, s.imag], polish_steps=it + 1, D_final=abs(d1))
    ejm = EL.EJ(ej or EJ_PKL[mut if mut == 'drop_H0F' else None])
    edges = mesh(P.r0, P.rm)
    panels, Qint, xs, ws = record(P, s, edges, rtol)
    c_int, c_ext, sv = match(P, s, Qint)
    info.update(sv=sv.tolist(), sv_ratio=float(sv[-1]/sv[0]), n_panels=len(panels), sec_record=time.time() - t0)
    cs = chain(panels, c_int)
    # nodes
    NP, NG = xs.shape
    X = np.zeros((NP, NG, 18), complex)
    for i, pn in enumerate(panels):
        for j in range(NG):
            y = pn['nodes'][j] @ cs[i]
            X[i, j] = fields(P, s, xs[i, j], y, mut)
    # panel boundaries
    Xb = np.zeros((NP + 1, 18), complex)
    for i, pn in enumerate(panels):
        Xb[i] = fields(P, s, edges[i], pn['Qs'] @ cs[i], mut)
    Xb[NP] = fields(P, s, edges[-1], Qint @ cs[NP], mut)
    ev = dict(w=P.w, eps=P.eps, LAM=P.Lam, MU=P.Mu, LL=P.LL, r=xs.ravel())
    ev.update(bgvals(P, xs.ravel()))
    E, Jm = ejm.mats(**ev)
    eH = EL.form(X.reshape(-1, 18), E).reshape(NP, NG)
    masks = EL.part_masks(6, (4, 5))
    parts = {k: v.reshape(NP, NG) for k, v in EL.split(X.reshape(-1, 18), E, masks).items()}
    other = float(np.max(np.abs(eH - sum(parts.values()))))
    evb = dict(w=P.w, eps=P.eps, LAM=P.Lam, MU=P.Mu, LL=P.LL, r=edges)
    evb.update(bgvals(P, edges))
    _, Jb = ejm.mats(**evb)
    jH = EL.form(Xb, Jb)
    cumE = np.concatenate([[0.0], np.cumsum(np.sum(ws*eH, axis=1))])/2
    cumP = {k: np.concatenate([[0.0], np.cumsum(np.sum(ws*v, axis=1))])/2 for k, v in parts.items()}
    cumA = np.concatenate([[0.0], np.cumsum(np.sum(ws*np.abs(eH), axis=1))])/2
    F = (jH - jH[0])/2
    eta = s.real
    rows = []
    for f in FRACS:
        k = int(np.argmin(np.abs(edges - f*P.rm)))
        lhs, rhs = 2*eta*cumE[k], F[k]
        scale = max(abs(lhs), abs(rhs))
        res = abs(lhs + rhs)
        rows.append(dict(R=float(edges[k]), E=float(cumE[k]), F=float(F[k]), twoetaE=float(lhs), residual=float(res), rel=float(res/scale),
                         EabsInt=float(cumA[k]), **{'E_' + kk: float(vv[k]) for kk, vv in cumP.items()}, j0=float(jH[0]), jR=float(jH[k])))
        print('  R %8.3f  E %+.6e  F %+.6e  2 eta E %+.6e  rel residual %.2e  parts kin %+.3e grad %+.3e metric %+.3e cross %+.3e' % (
            edges[k], cumE[k], F[k], lhs, res/scale, cumP['kin'][k], cumP['grad'][k], cumP['metric'][k], cumP['cross'][k]), flush=True)
    ok = all(r['rel'] <= bar for r in rows)
    prof = dict(R=edges.tolist(), E=cumE.tolist(), F=F.tolist(), **{'E_' + k: v.tolist() for k, v in cumP.items()})
    info.update(rows=rows, ok=bool(ok), max_rel=max(r['rel'] for r in rows), split_resid=other, profile=prof, sec=time.time() - t0)
    if out:
        json.dump(info, open(out, 'w'), indent=1)
    print('GATE %s mutation=%s: max rel residual %.2e (bar %.0e) -> %s' % (zid, mut, info['max_rel'], bar, 'PASS' if ok else 'FAIL'), flush=True)
    return info


def main(argv):
    a = L0.args(argv)
    mut = a.get('mutate') or None
    if mut not in (None, 'drop_H0F', 'swapFG', 'noH0p'):
        raise SystemExit('unknown mutation %s' % mut)
    try:
        info = run(a['zero'], mut, a.get('ej'), float(a.get('rtol', 1e-12)), a.get('polish', '1') != '0', a.get('out'), float(a.get('bar', BAR)))
    except Exception:
        import traceback
        traceback.print_exc()
        return 2
    return 0 if info['ok'] else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
