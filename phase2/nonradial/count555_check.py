"""#555 checks of the wall-closed star code (bars and mutations declared in the raw README, I555-rpi5).

  s0     the open S of count555_wall.wall_pass equals realaxis554_star.Star.scatter, bar 1e-9           (--mutate=s0: S conjugated)
  zr     the Zerilli chain of count555_wall at the wall radii equals Star.zerilli_out, relative 1e-12  (--mutate=zr: sigma x (1 + 1e-9))
  wall   at each polished closed frequency of a run, the open null direction (cc, cs) from Star.scatter (S = exp(2 i phi),
         phi = arg(cc + i cs)) is parallel to the wall vector of an independent Star.zerilli_out: |sin angle| <= 1e-6, and
         >= 1e-3 at sigma + 3e-4 (control)                                                                  (--mutate=wallswap: D <-> N)
  var    the polished trapped frequencies of a run move by <= 3e-8 under rm28, rfar150, gauss10, mesh_half  (--mutate=coarse: hint 4, hext 8)
  lval   #554's reality (1e-12), vacuum (1e-9) and Wronskian (1e-9) checks at l = 2, 4, 5 and both alphas
                                                                                   (--mutate=moncrief|ell|noreal|bgshift|outgoing|...)
  ladder the sign ladder on a planted pole (est.model, eta = -1e-5 and +1e-5) whose far points leave the domain (LinAlgError beyond
         sigma0 + 4e-3, as the star's SVD does past 1 - omega): signs -1 and +1, exactly the 2 entries with 30 eta > 4e-3 invalid, none raising
                                                                                                    (--mutate=ladderstrict: no handling)
  pole   the l = 2 pole s1 of #366/#501 from est.analyze on the star S: eta within 1 % of -Re s, delay sign -1   (--mutate=swap|kappa|...)

Run: count555_check.py --check=s0,zr,wall,var,lval,pole,ladder --star=1.30|1.10 [--ell=3] [--run=RUN.json] [--mutate=M] [--out=FILE.json]
Exit 0 when every bar holds, 1 when one fails (a mutation must give 1).
"""
import json
import os
import sys
import time

import numpy as np

import count555_core as core
import count555_wall as cw
import realaxis554_est as est
import realaxis554_star as rs
from realaxis554_check import VARIANTS, check_reality, check_vacuum, check_wronskian

RAW = os.path.expanduser('~/Source/negative-mass-raw')
SNAP = {'1.30': RAW + '/I6-mac/stars/snap/star_a1.3000.npz', '1.10': RAW + '/I6-mac/stars/snap/star_a1.1000.npz'}
BAR = dict(s0=1e-9, zr=1e-12, wall=1e-6, wall_ctrl=1e-3, var=3e-8, reality=1e-12, vacuum=1e-9, wronskian=1e-9, pole_rel=1e-2)
VAR_SET = ('rm28', 'rfar150', 'gauss10', 'mesh_half')
FRAC = (0.24, 0.48, 0.72)                      # sigma / (1 - omega) of the S0, ZR and lval points
KNOWN_S1 = {'1.30': (9.926839e-5, 0.01906807), '1.10': (1.441502e-4, 0.05283095)}     # (Re s, Im s), #366/#501 and #501
MUTS = ('s0', 'zr', 'wallswap', 'coarse', 'ladderstrict') + rs.MUTS


def mk(star, ell, mut=None, **kw):
    return rs.Star(SNAP[star], ell=ell, mut=mut if mut in rs.MUTS else None, **kw)


def check_s0(star, ell, mut):
    st = mk(star, ell, mut)
    sigs = [f * (1 - st.w) for f in FRAC]
    d = []
    for s in sigs:
        S = cw.wall_pass(st, s)['S']
        if mut == 's0':
            S = np.conj(S)
        d.append(float(abs(S - st.scatter(s)['S'])))
    return dict(value=d, bar=BAR['s0'], sigmas=sigs, ok=bool(max(d) <= BAR['s0']))


def check_zr(star, ell, mut):
    st = mk(star, ell, mut)
    radii = [R for R, _ in cw.WALLS]
    d = []
    for f in FRAC:
        s = f * (1 - st.w)
        ch = cw.zerilli_chain(st, s * (1 + 1e-9) if mut == 'zr' else s, radii)
        for R in radii:
            (a, ap), (b, bp) = st.zerilli_out(s, R)
            (c, cp), (e, ep) = ch[float(R)]
            ref = np.array([a, ap, b, bp])
            d.append(float(np.max(np.abs(np.array([c, cp, e, ep]) - ref)) / np.max(np.abs(ref))))
    return dict(value=d, bar=BAR['zr'], ok=bool(max(d) <= BAR['zr']))


def sin_angle(st, sigma, R, kind, swap=False):
    """|sin| of the angle between the open null direction (cos phi, sin phi) and the wall vector at radius R."""
    S = st.scatter(sigma)['S']
    phi = 0.5 * np.angle(S)
    (Zc, Zcp), (Zs, Zsp) = st.zerilli_out(sigma, R)
    if swap:
        kind = 'N' if kind == 'D' else 'D'
    a, b = (Zs, -Zc) if kind == 'D' else (Zsp, -Zcp)
    n = np.hypot(a, b)
    return float(abs(np.cos(phi) * b / n - np.sin(phi) * a / n))


def kept_members(run):
    for m in run['modes']:
        if m['kept']:
            for w in m['walls']:
                yield m, int(w), m['members'][str(w)]['sigma']


def check_wall(star, ell, mut, run):
    st = mk(star, ell, mut)
    rows, bad = [], []
    for m, w, sig in kept_members(run):
        R, kind = cw.WALLS[w]
        g0 = sin_angle(st, sig, R, kind, swap=(mut == 'wallswap'))
        g1 = sin_angle(st, sig + 3e-4, R, kind, swap=(mut == 'wallswap'))
        rows.append(dict(sigma=sig, wall=w, g0=g0, g_off=g1))
    g0 = max(r['g0'] for r in rows) if rows else float('nan')
    gc = min(r['g_off'] for r in rows) if rows else float('nan')
    return dict(value=g0, control_min=gc, bar=BAR['wall'], bar_ctrl=BAR['wall_ctrl'], n=len(rows), rows=rows,
                ok=bool(rows and g0 <= BAR['wall'] and gc >= BAR['wall_ctrl']))


def check_var(star, ell, mut, run):
    kws = {'coarse': dict(hint=4.0, hext=8.0)} if mut == 'coarse' else {v: VARIANTS[v] for v in VAR_SET}
    out, worst = {}, 0.0
    for name, kw in kws.items():
        st = mk(star, ell, None, **kw)
        dev = []
        for m, w, sig in kept_members(run):
            f = lambda s, w=w: float(cw.wall_pass(st, float(s), walls=cw.WALLS)['mu'][w]) ** 2
            x, _, _ = core.polish(f, sig, 1e-6, 5)
            dev.append(abs(x - sig))
        out[name] = float(max(dev)) if dev else float('nan')
        worst = max(worst, out[name])
    return dict(value=out, worst=worst, bar=BAR['var'], ok=bool(worst <= BAR['var']))


def check_lval(star, mut):
    res, ok = {}, True
    for ell in (2, 4, 5):
        st = mk(star, ell, mut)
        sigs = [f * (1 - st.w) for f in FRAC]
        row = {}
        try:
            im, err = check_reality(st, sigs[0])
            row['reality'] = dict(value=im, error=err, ok=err is None and im < BAR['reality'])
            vv = [check_vacuum(st, s) for s in sigs]
            row['vacuum'] = dict(value=vv, ok=bool(max(vv) < BAR['vacuum']))
            w = [check_wronskian(st, s) for s in sigs]
            row['wronskian'] = dict(value=w, ok=bool(np.max(np.abs(w)) < BAR['wronskian']))
        except Exception as e:
            row['error'] = repr(e)
            row['ok'] = False
        res[str(ell)] = row
        ok &= all(v['ok'] for v in row.values() if isinstance(v, dict) and 'ok' in v) and 'error' not in row
    return dict(value=res, ok=bool(ok))


def check_pole(star, mut):
    st = mk(star, 2, mut)
    re_s, im_s = KNOWN_S1[star]
    Sfun = lambda sig: np.array([st.scatter(float(s))['S'] for s in np.atleast_1d(sig)])
    r = est.analyze(Sfun, [], im_s, re_s)
    eta_known = -re_s
    rel = abs(r['eta'] - eta_known) / re_s
    sign = r['delay']['sign']
    return dict(value=dict(sig0=r['sig0'], eta=r['eta'], eta_known=eta_known, rel=float(rel), spread=r['spread'], delay_sign=sign,
                           sigma_known=im_s), bar=BAR['pole_rel'], ok=bool(rel <= BAR['pole_rel'] and sign == -1))


def check_ladder(mut):
    sig0, lim = 0.5, 4e-3

    def mk_S(eta):
        def Sfun(sig):
            sig = np.atleast_1d(sig)
            if np.any(sig > sig0 + lim):
                raise np.linalg.LinAlgError('SVD did not converge')
            return est.model(sig, sig0, eta, np.array([0.0]), sig0, 1.0)
        return Sfun

    out, ok = {}, True
    for eta, want in ((-1e-5, -1), (1e-5, 1)):
        try:
            sign, rows = core.sign_ladder(mk_S(eta), sig0, strict=(mut == 'ladderstrict'))
        except Exception as e:
            out['%+.0e' % eta] = dict(error=repr(e), ok=False)
            ok = False
            continue
        n_bad = sum(1 for r in rows if 'error' in r)
        g = dict(sign=sign, want=want, n_invalid_by_domain=n_bad, n_valid=sum(1 for r in rows if r['valid']), ok=bool(sign == want and n_bad == 2))
        out['%+.0e' % eta] = g
        ok &= g['ok']
    return dict(value=out, ok=bool(ok))


def main():
    a = dict(mutate=None, ell='3', run=None, out=None)
    for x in sys.argv[1:]:
        k, v = x[2:].split('=', 1)
        a[k] = v
    mut = a['mutate']
    assert mut is None or mut in MUTS, mut
    run = json.load(open(a['run'])) if a['run'] else None
    star, ell, rows, ok = a['star'], int(a['ell']), {}, True
    for name in a['check'].split(','):
        t0 = time.time()
        try:
            if name == 's0':
                r = check_s0(star, ell, mut)
            elif name == 'zr':
                r = check_zr(star, ell, mut)
            elif name == 'wall':
                r = check_wall(star, ell, mut, run)
            elif name == 'var':
                r = check_var(star, ell, mut, run)
            elif name == 'lval':
                r = check_lval(star, mut)
            elif name == 'pole':
                r = check_pole(star, mut)
            elif name == 'ladder':
                r = check_ladder(mut)
            else:
                raise ValueError(name)
        except Exception as e:                  # a broken system can fail anywhere: that is a fired check
            r = dict(value=None, error=repr(e), ok=False)
        r['sec'] = time.time() - t0
        rows[name] = r
        ok &= bool(r['ok'])
        v = r.get('value')
        vs = ('%.2e' % v) if isinstance(v, float) else (str(r.get('error')) if v is None else
                                                        (np.array2string(np.array(v), formatter={'float_kind': lambda x: '%.1e' % x}) if isinstance(v, list) else str(v)[:300]))
        print('CHECK %s %-6s %s %s' % (star, name, 'ok  ' if r['ok'] else 'FAIL', vs), flush=True)
    if a['out']:
        json.dump(dict(star=star, ell=ell, mutation=mut, bars=BAR, rows=rows, passed=bool(ok)), open(a['out'], 'w'), indent=1,
                  default=lambda x: [x.real, x.imag] if isinstance(x, complex) else float(x))
    print('CHECK', 'PASS' if ok else 'FAIL', 'mutation=%s' % mut, flush=True)
    if mut:
        print('MUTATION', mut, 'FIRED' if not ok else 'MISSED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
