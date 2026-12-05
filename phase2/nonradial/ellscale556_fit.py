"""
The l-scaling fits of the trapped-mode rates (README of negative-mass-raw I556-rpi5). Reads the drivers' json, imports no solver.

  --mode=planted [--mutate=exp|sign|cshift|noise]    FP: the fit code on planted data with known laws
  --mode=register --out=runs/PRED.json               S fit on l = 2, 3 and the l = 4, 5 predictions; writes PRED.json and PRED.sha
  --mode=law --out=FILE                              fits on l = 2 to 5, scoring of the predictions (PR), predicted precision (PV1)
Exit 0 when the check passes, 1 when it fails (a mutated run must exit 1). `register` and `law` exit 0 when they ran; their
verdicts are results, not checks.
"""
import hashlib
import json
import math
import os
import sys

import numpy as np

import ellscale556_lib as E

FORMS = ('F1', 'F2', 'FR', 'FS')


def rate_of_record(mid):
    """(rate, source). The R1 value (median |eta| of the 1e-9 ladder member) where R1 passes. An l = 2, 3 mode whose R1 fails
    falls back to its known Re s (README A1); an l = 4, 5 mode whose R1 fails has no rate and is not scored."""
    path = os.path.join(E.RAW, 'runs', f'R1_{mid}.json')
    if not os.path.exists(path):
        raise SystemExit(f'{mid}: no R1 file')
    d = E.load_json(path)
    m = [x for x in d['ladder'] if x['guess'] == E.LADDER[1]][0]
    if E.MODE[mid]['ell'] in E.PRED_ELLS:
        below, bound = E.below_floor(d)
        if below:
            return None, 'below floor (|eta| bound %.3e, class undetermined)' % bound
    if m['eta'] < 0 and d['r1']['ok']:
        return abs(m['eta']), 'R1'
    why = '; '.join(d['r1']['reasons'])[:100]
    k = E.MODE[mid]['known']
    return (k, 'known (R1 fails: %s)' % why) if k is not None else (None, 'R1 fails: %s' % why)


def rates_of(ids):
    rate, src = {}, {}
    for i in ids:
        r, s = rate_of_record(i)
        src[i] = s
        if r is not None:
            rate[i] = r
    return rate, src


def series_pts(names, rate, ells=None):
    out = {}
    for k, ids in names.items():
        out[k] = [(E.MODE[i]['ell'], E.MODE[i]['sigma'], rate[i], i) for i in ids if i in rate and (ells is None or E.MODE[i]['ell'] in ells)]
    return out


def pooled_star(star, pts, name, R, mut=None):
    allp = [p for k, v in pts.items() if k.startswith(star + '-') for p in v]
    return E.pooled([p[:3] for p in allp], R, name, mut) if allp else None


# ---------------- FP
def planted(a):
    mut = a.get('mutate')
    if mut not in (None, 'exp', 'sign', 'cshift', 'noise'):
        raise SystemExit(f'unknown mutation {mut}')
    rng = np.random.default_rng(556)
    names = E.series_of(list(E.MODE.values()))
    fm = mut if mut in ('exp', 'sign') else None
    noise = 1.5 if mut == 'noise' else E.PLANT_NOISE
    checks = []

    def chk(name, ok, msg):
        checks.append((name, bool(ok), msg))
        print('FP %-28s %s  %s' % (name, 'ok' if ok else 'FAIL', msg), flush=True)

    # planted F1: per-series constants spanning 8 decades; the fit may carry the mutation, the data never does
    c_true, data = {}, {}
    nser = len(names)
    for k, (sname, ids) in enumerate(names.items()):
        star = sname.split('-')[0]
        R = E.R_EDGE[star]
        m0 = E.MODE[ids[0]]
        target = 10.0 ** (-4 - 8.0 * k / (nser - 1))
        c = math.log(target) - E.f1(m0['ell'], m0['sigma'], R)
        c_true[sname] = c
        pts = []
        for i in ids:
            md = E.MODE[i]
            lr = c + E.f1(md['ell'], md['sigma'], R) + noise * rng.standard_normal()
            if mut == 'cshift' and md['ell'] in E.PRED_ELLS:
                lr += math.log(4.0)
            pts.append((md['ell'], md['sigma'], math.exp(lr), i))
        data[sname] = pts
    for sname, pts in data.items():
        R = E.R_EDGE[sname.split('-')[0]]
        f = E.fit_series([p[:3] for p in pts], R, fm)
        e = f['F1']
        crec = abs(math.exp(e['c'] - c_true[sname]) - 1)
        chk('F1 series ' + sname, e['max_resid'] <= E.B_SERIES and crec <= E.B_PLANT_C,
            'max resid %.3f (bar %.3f), constant recovered to %.3f (bar %.2f)' % (e['max_resid'], E.B_SERIES, crec, E.B_PLANT_C))
        p23 = [p[:3] for p in pts if p[0] in (2, 3)]
        for p in pts:
            if p[0] in E.PRED_ELLS:
                pr = E.predict(p23, p[0], p[1], R, fm)['F1']
                d = abs(math.log(p[2]) - pr)
                chk('F1 extrapolation ' + p[3], d <= E.B_PLANT_PRED, '|ln(true/pred)| %.3f (bar %.3f)' % (d, E.B_PLANT_PRED))
    for star in ('1.30', '1.10'):
        pl = pooled_star(star, data, 'F1', E.R_EDGE[star], fm)
        if sum(k.startswith(star + '-') for k in data) > 1:      # constants differ only where there is more than one series
            chk('F1 pooled fails ' + star, pl['max_resid'] > E.B_POOL, 'pooled max resid %.3f (must exceed %.3f)' % (pl['max_resid'], E.B_POOL))
    # planted FS: ln rate = a + b l with b per series
    for k, (sname, ids) in enumerate(names.items()):
        b_true = -1.3 - 0.4 * k
        pts = [(E.MODE[i]['ell'], E.MODE[i]['sigma'], math.exp(-9.0 - 1.5 * k + b_true * (E.MODE[i]['ell'] - 2) + noise * rng.standard_normal())) for i in ids]
        f = E.fit_series(pts, E.R_EDGE[sname.split('-')[0]], fm)
        chk('FS slope ' + sname, abs(f['FS']['b'] - b_true) <= 0.1, 'b %.3f planted %.3f (bar 0.1)' % (f['FS']['b'], b_true))
    # planted size: R' = 2.5 r_edge
    nfail = 0
    for sname, ids in names.items():
        star = sname.split('-')[0]
        R = E.R_EDGE[star]
        Rp = 2.5 * R
        c = -3.0
        pts = [(E.MODE[i]['ell'], E.MODE[i]['sigma'], math.exp(c + E.f1(E.MODE[i]['ell'], E.MODE[i]['sigma'], Rp) + noise * rng.standard_normal())) for i in ids]
        f = E.fit_series(pts, R, fm)
        nfail += f['F1']['max_resid'] > E.B_SERIES
        rerr = abs(f['FR']['R_eff'] / Rp - 1)
        chk('FR recovers R_eff ' + sname, rerr <= E.B_REFF, 'R_eff %.3f planted %.3f, error %.3f (bar %.2f)' % (f['FR']['R_eff'], Rp, rerr, E.B_REFF))
    chk('F1 fails on R = 2.5 r_edge', nfail == len(names), '%d of %d series fail the series bar' % (nfail, len(names)))
    ok = all(c[1] for c in checks)
    print('FP: %d of %d checks pass (mutation %s)' % (sum(c[1] for c in checks), len(checks), mut), flush=True)
    return dict(mode='planted', mutate=mut, checks=[dict(name=n, ok=o, msg=m) for n, o, m in checks], ok=ok), ok


# ---------------- register and law
def fits_of(pts, ells, nmin=2):
    out = {}
    for k, v in pts.items():
        R = E.R_EDGE[k.split('-')[0]]
        vv = [p for p in v if p[0] in ells]
        if len(vv) >= nmin:
            out[k] = dict(ids=[p[3] for p in vv], ells=[p[0] for p in vv], **E.fit_series([p[:3] for p in vv], R))
    return out


def register(a):
    names = E.series_of(list(E.MODE.values()))
    rate, src = rates_of([i for i in E.MODE if E.MODE[i]['ell'] in (2, 3)])
    for i, md in E.MODE.items():
        if md['ell'] in E.PRED_ELLS and os.path.exists(os.path.join(E.RAW, 'runs', f'R1_{i}.json')):
            print('REG: R1_%s.json exists before the prediction is registered' % i)
            sys.exit(3)
    pts = series_pts(names, rate, ells=(2, 3))
    res = dict(rates23=rate, sources23=src, series=names, S={}, pred={})
    for star in ('1.30', '1.10'):
        allp = [(m['ell'], m['sigma'], rate[m['id']]) for m in E.modes_of((2, 3), star) if m['id'] in rate]
        res['S'][star] = {n: E.pooled(allp, E.R_EDGE[star], n) for n in ('F1', 'F2')}
        res['S'][star]['pass_F1'] = bool(res['S'][star]['F1']['max_resid'] <= E.B_POOL)
        res['S'][star]['pass_F2'] = bool(res['S'][star]['F2']['max_resid'] <= E.B_POOL)
    res['series_fit23'] = fits_of(pts, (2, 3))
    fb = {i for i, v in src.items() if v.startswith('known')}
    res['fallback'] = sorted(fb)
    res['series_fit23_nofallback'] = fits_of(series_pts(names, {i: r for i, r in rate.items() if i not in fb}, ells=(2, 3)), (2, 3))
    for sname, ids in names.items():
        R = E.R_EDGE[sname.split('-')[0]]
        p23 = [(E.MODE[i]['ell'], E.MODE[i]['sigma'], rate[i]) for i in ids if E.MODE[i]['ell'] in (2, 3) and i in rate]
        for i in ids:
            md = E.MODE[i]
            if md['ell'] in E.PRED_ELLS and len(p23) >= 2:
                pr = E.predict(p23, md['ell'], md['sigma'], R)
                res['pred'][i] = dict(series=sname, sigma_T=md['sigma'], ln_rate={f: float(v) for f, v in pr.items()},
                                      rate={f: float(math.exp(v)) for f, v in pr.items()},
                                      unresolved=bool(min(math.exp(v) for v in pr.values()) < E.FLOOR))
    for i, md in E.MODE.items():
        if md['ell'] in E.PRED_ELLS and i not in res['pred']:
            res['pred'][i] = dict(series=None, sigma_T=md['sigma'], ln_rate=None, rate=None, unresolved=None)
    txt = json.dumps(res, indent=1, sort_keys=True)
    path = a['out']
    open(path, 'w').write(txt)
    sha = hashlib.sha256(txt.encode()).hexdigest()
    open(os.path.join(os.path.dirname(path), 'PRED.sha'), 'w').write(sha + '  PRED.json\n')
    for star in ('1.30', '1.10'):
        s = res['S'][star]
        print('S %s: pooled F1 max resid %.3f (bar %.3f) %s; pooled F2 %.3f %s' % (
            star, s['F1']['max_resid'], E.B_POOL, 'PASS' if s['pass_F1'] else 'FAIL', s['F2']['max_resid'], 'PASS' if s['pass_F2'] else 'FAIL'), flush=True)
    for i, p in res['pred'].items():
        if p['rate']:
            print('PRED %s sigma_T %.9f  ' % (i, p['sigma_T']) + '  '.join('%s %.3e' % (f, p['rate'][f]) for f in FORMS) + ('  UNRESOLVED' if p['unresolved'] else ''), flush=True)
        else:
            print('PRED %s sigma_T %.9f  no series, no prediction' % (i, p['sigma_T']), flush=True)
    print('PRED.json sha256 %s' % sha, flush=True)
    return res, True


def law(a):
    names = E.series_of(list(E.MODE.values()))
    rate, src = rates_of(list(E.MODE))
    pred = E.load_json(os.path.join(E.RAW, 'runs', 'PRED.json'))
    sha = hashlib.sha256(open(os.path.join(E.RAW, 'runs', 'PRED.json'), 'rb').read()).hexdigest()
    want = open(os.path.join(E.RAW, 'runs', 'PRED.sha')).read().split()[0]
    if sha != want:
        print('LAW: PRED.json does not match PRED.sha')
        sys.exit(3)
    pts = series_pts(names, rate)
    fb = {i for i, v in src.items() if v.startswith('known')}
    res = dict(rate=rate, sources=src, fallback=sorted(fb), series=names, pred_sha=sha, fits=fits_of(pts, (2, 3, 4, 5), nmin=3), pooled={}, scoring={f: {} for f in FORMS}, hold={})
    for star in ('1.30', '1.10'):
        res['pooled'][star] = {}
        for ells in ((2, 3), (2, 3, 4, 5)):
            allp = [(m['ell'], m['sigma'], rate[m['id']]) for m in E.modes_of(ells, star) if m['id'] in rate]
            r = {n: E.pooled(allp, E.R_EDGE[star], n) for n in ('F1', 'F2')}
            res['pooled'][star]['l' + ''.join(map(str, ells))] = dict(r, n=len(allp), pass_F1=bool(r['F1']['max_resid'] <= E.B_POOL), pass_F2=bool(r['F2']['max_resid'] <= E.B_POOL))
    res['fits_nofallback'] = fits_of(series_pts(names, {i: r for i, r in rate.items() if i not in fb}), (2, 3, 4, 5), nmin=3)
    for k, f in res['fits'].items():
        f['series_pass'] = {n: bool(f[n]['max_resid'] <= E.B_SERIES) for n in ('F1', 'F2', 'FR')}
        # discrimination: the series bar on the same points with the exponent l + 1 (a rate proportional to g, not g^2)
        vv = [(E.MODE[i]['ell'], E.MODE[i]['sigma'], rate[i]) for i in f['ids']]
        f['F1_exp_l1_max_resid'] = E.fit_series(vv, E.R_EDGE[k.split('-')[0]], 'exp')['F1']['max_resid']
    for i, p in pred['pred'].items():
        if not p['ln_rate'] or i not in rate:
            continue
        for form in FORMS:
            d = math.log(rate[i]) - p['ln_rate'][form]
            res['scoring'][form][i] = dict(ln_ratio=float(d), ratio=float(math.exp(d)), within3=bool(abs(d) <= E.B_PRED), within10=bool(abs(d) <= math.log(10)))
    floor = [i for i, v in src.items() if v.startswith('below floor')]
    res['below_floor'] = {i: dict(src=src[i], pred_ln_rate=pred['pred'].get(i, {}).get('ln_rate')) for i in floor}
    npred = sum(1 for i, p in pred['pred'].items() if p['ln_rate'] and i not in floor)     # a below-floor mode is neither held nor missed
    for form in FORMS:
        s = res['scoring'][form]
        res['hold'][form] = dict(holds=bool(len(s) == npred and all(v['within3'] for v in s.values())), n=len(s), n_registered=npred, n3=sum(v['within3'] for v in s.values()), n10=sum(v['within10'] for v in s.values()))
        print('PR %s: %d of %d scored (%d registered) within a factor 3, %d within 10, holds %s' % (form, res['hold'][form]['n3'], len(s), npred, res['hold'][form]['n10'], res['hold'][form]['holds']), flush=True)
    for k, f in res['fits'].items():
        print('LAW %s %s: FS b %.3f +- %.3f  F1 max %.2f  F2 max %.2f  FR max %.2f R_eff %.3g (r_edge %.3g)' % (
            k, f['ids'], f['FS']['b'], f['FS']['se'], f['F1']['max_resid'], f['F2']['max_resid'], f['FR']['max_resid'], f['FR']['R_eff'], E.R_EDGE[k.split('-')[0]]), flush=True)
    for k, f in res['fits_nofallback'].items():
        print('LAW-nofallback %s %s: FS b %.3f  F1 max %.2f  FR max %.2f R_eff %.3g' % (k, f['ids'], f['FS']['b'], f['F1']['max_resid'], f['FR']['max_resid'], f['FR']['R_eff']), flush=True)
    print('LAW fallback modes (known Re s used): %s' % (sorted(fb),), flush=True)
    print('LAW below floor (neither confirmed nor missed): %s' % (sorted(floor),), flush=True)
    for star, v in res['pooled'].items():
        for k, r in v.items():
            print('POOL %s %s (%d modes): F1 max %.2f %s, F2 max %.2f %s' % (star, k, r['n'], r['F1']['max_resid'], 'PASS' if r['pass_F1'] else 'FAIL',
                                                                             r['F2']['max_resid'], 'PASS' if r['pass_F2'] else 'FAIL'), flush=True)
    return res, True


def floor(a):
    """FL: the below-floor class on synthetic R1 files. --mutate=floor_off sets the floor to 1e-30, so the mode under it is no
    longer below floor and the check must fail."""
    import shutil
    import tempfile
    mut = a.get('mutate')
    if mut not in (None, 'floor_off'):
        raise SystemExit(f'unknown mutation {mut}')
    if mut == 'floor_off':
        E.ETA_FLOOR = 1e-30
    tmp = tempfile.mkdtemp(prefix='fl556_')
    E.RAW = tmp
    os.makedirs(os.path.join(tmp, 'runs'))

    def put(mid, eta, ok=True, mid_err=False):
        lad = [dict(guess=g, eta=-eta, spread=eta * 1e-3, sig0=0.1, tau_sign=-1, tau_valid=True) for g in E.LADDER]
        if mid_err:
            lad[1] = dict(guess=E.LADDER[1], error='x', eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
        E.dump(os.path.join(tmp, 'runs', f'R1_{mid}.json'), dict(ladder=lad, r1=dict(ok=ok, reasons=[] if ok else ['planted'])))

    rows = []
    for mid, eta, kw, want_below in (('130l4n1', 5e-12, {}, True), ('130l4n2', 2e-11, {}, False), ('130l4n3', 9.99e-12, {}, True),
                                     ('130l4n4', 1.0001e-11, {}, False), ('130l5n1', 3e-14, dict(ok=False), True),
                                     ('130l5n2', 1e-9, dict(mid_err=True, ok=False), False)):
        put(mid, eta, **kw)
        r, src = rate_of_record(mid)
        below = src.startswith('below floor')
        rows.append(dict(id=mid, eta=eta, below=below, want=want_below, rate=r, ok=bool(below == want_below and (r is None) == (below or not kw.get('ok', True) or kw.get('mid_err', False)))))
        print('FL %s eta %.4e: %s (%s), want below %s %s' % (mid, eta, 'below floor' if below else 'resolved' if r is not None else 'no rate', src[:60], want_below, 'ok' if rows[-1]['ok'] else 'FAIL'), flush=True)
    shutil.rmtree(tmp)
    nbad = sum(not r['ok'] for r in rows)
    return dict(mode='floor', mutate=mut, rows=rows, nbad=nbad, ok=nbad == 0), nbad == 0


def main():
    a = E.args()
    out, ok = {'planted': planted, 'register': register, 'law': law, 'floor': floor}[a['mode']](a)
    if 'out' in a and a['mode'] != 'register':
        E.dump(a['out'], out)
    print('ellscale556_fit %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
