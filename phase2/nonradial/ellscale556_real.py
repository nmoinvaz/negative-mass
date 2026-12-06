"""
#554's real-axis code on the trapped modes of l = 2 to 5 (README of negative-mass-raw I556-rpi5).

  --mode=plant --ells=4,5 [--mutate=conj|rate2|noise]     RP: PL1 planted at the sigma_T of the l = 4, 5 modes
  --mode=cand --id=130l4n1 [--mutate=ell|qsign|c_shift|reg_missing]    ladder (R1, or RC for a known mode) and, for l = 4, 5, RV
Writes --out=FILE (json). Exit 0 when the check passes, 1 when it fails (a mutated run must exit 1), 2 on a crash, 3 when the
prediction is not registered.
"""
import hashlib
import json
import os
import sys
import time
import traceback

import numpy as np

import ellscale556_lib as E

WIDTHS_BAR = (1e-5, 1e-8, 1e-11, 1e-13)
WIDTHS_REP = (1e-4, 1e-15)
ETA_REF = 0.02          # a mutated run counts as unchanged inside this of the reference


def analyze_star(st, sig, eta_g):
    import realaxis554_est as est
    cache = {}

    def get(s):
        k = float(s)
        if k not in cache:
            cache[k] = st.scatter(k)
        return cache[k]

    t0 = time.time()
    r = est.analyze(lambda sg: np.array([get(s)['S'] for s in sg]), [], sig, eta_g)
    return dict(eta=r['eta'], spread=r['spread'], sig0=r['sig0'], sig0_spread=r['sig0_spread'], tau_sign=r['delay']['sign'],
                tau_valid=r['delay']['valid'], tau_pole=r['delay']['pole'], n_evals=len(cache), sec=time.time() - t0)


def member_ok(m):
    return bool(m['eta'] < 0 and abs(m['eta']) > 3 * m['spread'] and m['tau_sign'] == -1 and m['tau_valid'])


def pbar(eta):
    return 20.0 * abs(eta) + 2e-8


def plant(a):
    import realaxis554_est as est
    import realaxis554_pl as pl1
    mut = a.get('mutate')
    if mut not in (None, 'conj', 'rate2', 'noise'):
        raise SystemExit(f'unknown mutation {mut}')
    ells = tuple(int(x) for x in a.get('ells', '4,5').split(','))
    rows, nbad = [], 0
    for md in E.modes_of(ells):
        for w in WIDTHS_BAR + WIDTHS_REP:
            barred = w in WIDTHS_BAR
            for eps in (-1, 1):
                for var in ('clean', 'noise', 'bgphase', 'neighbor'):
                    m = 2e8
                    pl = pl1.PL1(eps, var, mut, m=m, K=m * md['sigma'] ** 2, T=2 * m * w, seed=11 + eps + len(var))
                    for g in E.LADDER:
                        try:
                            r = est.analyze(pl.S, (), pl.Om + E.SIGOFF, g)
                            err = r['eta'] / pl.eta - 1
                            ok = bool(abs(err) <= E.EPS_BAR and np.sign(r['eta']) == eps and r['delay']['sign'] == eps and r['delay']['valid']
                                      and abs(r['eta']) > 3 * r['spread'])
                            row = dict(eta=r['eta'], rel_err=float(err), spread=r['spread'], tau_sign=r['delay']['sign'], tau_valid=r['delay']['valid'])
                        except Exception as e:                  # a failed fit is a failed case
                            ok, row = False, dict(error=repr(e))
                        nbad += barred and not ok
                        rows.append(dict(id=md['id'], w=w, barred=barred, eps=eps, variant=var, guess=g, eta_plant=pl.eta, ok=ok, **row))
        for w in WIDTHS_BAR + WIDTHS_REP:
            rs = [r for r in rows if r['id'] == md['id'] and r['w'] == w]
            print('RP %s w %.0e %s: %d of %d ok, max |err| %.2e' % (md['id'], w, 'barred' if w in WIDTHS_BAR else 'reported', sum(r['ok'] for r in rs),
                                                                 len(rs), max([abs(r.get('rel_err', float('inf'))) for r in rs])), flush=True)
    print('RP: %d barred cases fail of %d (mutation %s)' % (nbad, sum(r['barred'] for r in rows), mut), flush=True)
    return dict(mode='plant', mutate=mut, ells=ells, rows=rows, nbad=int(nbad), ok=nbad == 0), nbad == 0


def pred_gate(a):
    """REG: the l = 4, 5 analyses start only with the prediction registered"""
    path = os.path.join(E.RAW, 'runs', 'PRED.json') if a.get('mutate') != 'reg_missing' else '/nonexistent/PRED.json'
    try:
        sha = hashlib.sha256(open(path, 'rb').read()).hexdigest()
        want = open(os.path.join(E.RAW, 'runs', 'PRED.sha')).read().split()[0]
    except FileNotFoundError as e:
        print('REG: %s missing; the l = 4, 5 analyses do not start' % e.filename, flush=True)
        sys.exit(3)
    if sha != want:
        print('REG: sha256 of PRED.json %s differs from PRED.sha %s' % (sha, want), flush=True)
        sys.exit(3)
    return sha


def cand(a):
    import realaxis554_star as rs
    from realaxis554_check import VARIANTS
    mid, mut = a['id'], a.get('mutate')
    if mut not in (None, 'ell', 'qsign', 'c_shift', 'reg_missing'):
        raise SystemExit(f'unknown mutation {mut}')
    md = E.MODE[mid]
    sha = pred_gate(a) if md['ell'] in E.PRED_ELLS else None
    star, ell, sig, known = md['star'], md['ell'], md['sigma'], md['known']
    snap = E.SNAP[star]
    t0 = time.time()
    out = dict(mode='cand', id=mid, mutate=mut, star=star, ell=ell, sigma_start=sig, known=known, pred_sha=sha, ladder=[], variants=[])
    smut = mut if mut in ('ell', 'qsign') else None
    st = rs.Star(snap, ell=ell, mut=smut)
    out.update(omega=st.w, one_minus_omega=1 - st.w, r_edge=st.r_edge)
    reasons = []
    if abs(st.r_edge - E.R_EDGE[star]) > 1e-12:
        reasons.append('r_edge %.15g differs from the declared %.15g' % (st.r_edge, E.R_EDGE[star]))
    guesses = E.LADDER if not mut else (E.LADDER[1],)
    for g in guesses:
        try:
            m = analyze_star(st, sig, g)
        except Exception as e:                      # a failed fit is data (a mutation can break the pole)
            m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
        m['guess'] = g
        out['ladder'].append(m)
        print('R1 %s guess %.0e eta %.6e spread %.1e sig0 %.12f tau %+d valid %s' % (
            mid, g, m['eta'], m['spread'], m['sig0'], m['tau_sign'], m['tau_valid']), flush=True)
    good = [m for m in out['ladder'] if 'error' not in m]
    if len(good) != len(out['ladder']):
        reasons.append('a fit failed')
    for m in good:
        if not member_ok(m):
            reasons.append('guess %.0e: sign, spread or delay' % m['guess'])
        elif abs(m['sig0'] - sig) > pbar(m['eta']):
            reasons.append('guess %.0e: sigma0 outside the P bar' % m['guess'])
    if good:
        e0 = good[0]['eta']
        if any(abs(m['eta'] / e0 - 1) > E.ETA_AGREE for m in good):
            reasons.append('ladder members disagree by more than %g' % E.ETA_AGREE)
    if known is not None:                           # RC: the known zero
        ref = known * (1.1 if mut == 'c_shift' else 1.0)
        for m in good:
            bar = max((ETA_REF if mut else 0.02) * ref, 3 * m['spread'])
            if abs(-m['eta'] - ref) > bar:
                reasons.append('guess %.0e: |eta| %.4e differs from the known Re s %.4e by more than %.2e' % (m['guess'], abs(m['eta']), ref, bar))
        out['rc'] = dict(ref=ref, diffs=[float(abs(-m['eta'] - ref)) for m in good])
    elif mut in ('ell', 'qsign') and os.path.exists(os.path.join(E.RAW, 'runs', f'R1_{mid}.json')):
        # no known value: the mutated rate must leave the record by more than ETA_REF, or a member must fail
        rec = E.load_json(os.path.join(E.RAW, 'runs', f'R1_{mid}.json'))['ladder'][1]['eta']
        for m in good:
            if abs(abs(m['eta']) / abs(rec) - 1) > ETA_REF:
                reasons.append('guess %.0e: |eta| %.4e leaves the record %.4e by more than %g' % (m['guess'], abs(m['eta']), abs(rec), ETA_REF))
        out['rec'] = dict(ref=float(abs(rec)))
    out['r1'] = dict(ok=not reasons, reasons=reasons)
    ok = not reasons
    if mut == 'c_shift' and known is None:
        raise SystemExit('c_shift needs a known mode')
    if not mut and ok and ell in E.PRED_ELLS:
        eta_g = abs(out['ladder'][1]['eta'])
        for name, kw in VARIANTS.items():
            try:
                stv = rs.Star(snap, ell=ell, **kw)
                m = analyze_star(stv, sig, eta_g)
            except Exception as e:
                m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
            m['variant'] = name
            out['variants'].append(m)
            print('RV %s %-9s eta %.6e sig0 %.12f tau %+d' % (mid, name, m['eta'], m['sig0'], m['tau_sign']), flush=True)
        eta = np.array([m['eta'] for m in out['variants']] + [out['ladder'][1]['eta']])
        sg = np.array([m['sig0'] for m in out['variants']] + [out['ladder'][1]['sig0']])
        rv_ok = all('error' not in m and member_ok(m) for m in out['variants'])
        rng = float(eta.max() - eta.min())
        out['rv'] = dict(ok=bool(rv_ok), eta_min=float(eta.min()), eta_max=float(eta.max()), eta_range=rng, sig0_range=float(sg.max() - sg.min()),
                         resolved=bool(rv_ok and abs(out['ladder'][1]['eta']) > 3 * rng))
        ok = ok and rv_ok
        print('RV %s: eta range %.3e (|eta| %.3e), sigma0 range %.3e, resolved %s, %s' % (
            mid, rng, abs(out['ladder'][1]['eta']), out['rv']['sig0_range'], out['rv']['resolved'], 'ok' if rv_ok else 'FAIL'), flush=True)
    out['sec'] = time.time() - t0
    print('R1 %s %s %s (mutation %s) %.0fs' % (mid, 'PASS' if ok else 'FAIL', '; '.join(reasons), mut, out['sec']), flush=True)
    return out, ok


def main():
    a = E.args()
    if a.get('mode') == 'cand':
        E.setenv(E.MODE[a['id']]['star'])
    elif a.get('mode') == 'plant':
        pass
    sys.path.insert(0, '.')
    try:
        out, ok = {'plant': plant, 'cand': cand}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ellscale556_real %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
