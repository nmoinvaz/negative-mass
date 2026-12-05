"""
#554's real-axis code at l = 2 on the four candidates (README of negative-mass-raw I560-rpi5).

  --mode=plant [--mutate=conj|rate2|noise]          RP: PL1 planted at each sigma_T and width, three width guesses
  --mode=cand --cand=L2a [--mutate=ell|qsign]       R1 (ladder) and RV (ten variants); a mutated run also compares with R1 of record
  --mode=ctrl [--mutate=c_shift]                    RC: the three known l = 2 zeros
Writes --out=FILE (json). Exit 0 when the check passes, 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L

SIGOFF = 3e-8        # plant: guess offset from the planted pole
EPS_BAR = 0.01       # plant: relative error of eta
ETA_AGREE = 0.01     # ladder members agree to this
ETA_REF = 0.02       # a mutated run counts as unchanged inside this of R1 of record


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


def plant(a):
    import realaxis554_est as est
    import realaxis554_pl as pl1
    mut = a.get('mutate')
    if mut and mut not in ('conj', 'rate2', 'noise'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, nbad = [], 0
    for cid, (star, spec, sig, w) in L.CANDS.items():
        for eps in (-1, 1):
            for var in ('clean', 'noise', 'bgphase', 'neighbor'):
                m = 2e8
                pl = pl1.PL1(eps, var, mut, m=m, K=m * sig ** 2, T=2 * m * w, seed=11 + eps + len(var))
                for g in L.LADDER:
                    r = est.analyze(pl.S, (), pl.Om + SIGOFF, g)
                    err = r['eta'] / pl.eta - 1
                    ok = bool(abs(err) <= EPS_BAR and np.sign(r['eta']) == eps and r['delay']['sign'] == eps and r['delay']['valid']
                              and abs(r['eta']) > 3 * r['spread'])
                    nbad += not ok
                    rows.append(dict(cand=cid, eps=eps, variant=var, guess=g, eta_plant=pl.eta, eta=r['eta'], rel_err=float(err),
                                     spread=r['spread'], tau_sign=r['delay']['sign'], tau_valid=r['delay']['valid'], ok=ok))
                    print('RP %s eps=%+d %-8s guess %.0e eta %.6e plant %.6e err %+.2e tau %+d %s' % (
                        cid, eps, var, g, r['eta'], pl.eta, err, r['delay']['sign'], 'ok' if ok else 'FAIL'), flush=True)
    print('RP: %d of %d cases fail (mutation %s)' % (nbad, len(rows), mut), flush=True)
    return dict(mode='plant', mutate=mut, rows=rows, n=len(rows), nbad=nbad, ok=nbad == 0), nbad == 0


def cand(a):
    import realaxis554_star as rs
    from realaxis554_check import VARIANTS
    cid, mut = a['cand'], a.get('mutate')
    star, spec, sig, w = L.CANDS[cid]
    snap = L.SNAP[star]
    t0 = time.time()
    out = dict(mode='cand', cand=cid, mutate=mut, star=star, sigma_T=sig, ladder=[], variants=[])
    st = rs.Star(snap, ell=2, mut=mut)
    out.update(omega=st.w, one_minus_omega=1 - st.w)
    guesses = L.LADDER if not mut else (L.LADDER[1],)
    for g in guesses:
        try:
            m = analyze_star(st, sig, g)
        except Exception as e:                      # a failed fit is data (a mutation can break the pole)
            m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
        m['guess'] = g
        out['ladder'].append(m)
        print('R1 %s guess %.0e eta %.6e spread %.1e sig0 %.12f tau %+d valid %s' % (
            cid, g, m['eta'], m['spread'], m['sig0'], m['tau_sign'], m['tau_valid']), flush=True)
    good = [m for m in out['ladder'] if 'error' not in m]
    reasons = []
    if len(good) != len(out['ladder']):
        reasons.append('a fit failed')
    for m in good:
        if not member_ok(m):
            reasons.append('guess %.0e: sign, spread or delay' % m['guess'])
        elif abs(m['sig0'] - sig) > L.pbar(m['eta']):
            reasons.append('guess %.0e: sigma0 outside the P bar' % m['guess'])
    if good:
        e0 = good[0]['eta']
        if any(abs(m['eta'] / e0 - 1) > ETA_AGREE for m in good):
            reasons.append('ladder members disagree by more than %g' % ETA_AGREE)
    if mut:
        try:
            ref = L.load_r1(cid)
            for m in good:
                if abs(m['eta'] / ref['eta'] - 1) > ETA_REF:
                    reasons.append('eta moved by more than %g of R1 of record' % ETA_REF)
        except FileNotFoundError:
            reasons.append('no R1 of record to compare with')
    out['r1'] = dict(ok=not reasons, reasons=reasons)
    ok = not reasons
    if not mut and ok:
        # RV: the ten variants, width guess = the ladder's middle member
        eta_g = abs(out['ladder'][1]['eta'])
        for name, kw in VARIANTS.items():
            try:
                stv = rs.Star(snap, ell=2, **kw)
                m = analyze_star(stv, sig, eta_g)
            except Exception as e:
                m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
            m['variant'] = name
            out['variants'].append(m)
            print('RV %s %-9s eta %.6e sig0 %.12f tau %+d' % (cid, name, m['eta'], m['sig0'], m['tau_sign']), flush=True)
        eta = np.array([m['eta'] for m in out['variants']] + [out['ladder'][1]['eta']])
        sg = np.array([m['sig0'] for m in out['variants']] + [out['ladder'][1]['sig0']])
        rv_ok = all('error' not in m and member_ok(m) for m in out['variants'])
        out['rv'] = dict(ok=bool(rv_ok), eta_min=float(eta.min()), eta_max=float(eta.max()), eta_range=float(eta.max() - eta.min()),
                         sig0_range=float(sg.max() - sg.min()))
        ok = ok and rv_ok
        print('RV %s: eta range %.3e (|eta| %.3e), sigma0 range %.3e, %s' % (
            cid, out['rv']['eta_range'], abs(out['ladder'][1]['eta']), out['rv']['sig0_range'], 'ok' if rv_ok else 'FAIL'), flush=True)
    out['sec'] = time.time() - t0
    print('R1 %s %s %s (mutation %s) %.0fs' % (cid, 'PASS' if ok else 'FAIL', '; '.join(reasons), mut, out['sec']), flush=True)
    return out, ok


def ctrl(a):
    import realaxis554_star as rs
    mut = a.get('mutate')
    if mut not in (None, 'c_shift'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, ok = [], True
    for star, name, sg, re_k in L.KNOWN:
        st = rs.Star(L.SNAP[star], ell=2)
        ref = re_k * (1.1 if mut == 'c_shift' else 1.0)
        m = analyze_star(st, sg, ref)
        d = abs(-m['eta'] - ref)
        bar = max(0.02 * ref, 3 * m['spread'])
        good = bool(d <= bar and m['eta'] < 0 and m['tau_sign'] == -1)
        ok &= good
        rows.append(dict(star=star, name=name, sigma_known=sg, re_known=ref, eta=m['eta'], spread=m['spread'], sig0=m['sig0'], diff=float(d),
                         bar=float(bar), tau_sign=m['tau_sign'], ok=good))
        print('RC %s %s eta %.6e Re s known %.6e diff %.2e bar %.2e tau %+d %s' % (
            star, name, m['eta'], ref, d, bar, m['tau_sign'], 'ok' if good else 'FAIL'), flush=True)
    return dict(mode='ctrl', mutate=mut, rows=rows, ok=bool(ok)), ok


def main():
    a = L.args()
    if a.get('mode') == 'cand':
        L.setenv(L.CANDS[a['cand']][0])
    elif a.get('mode') == 'ctrl':
        L.setenv('1.30')
        L.setenv('1.10')
    sys.path.insert(0, '.')
    try:
        out, ok = {'plant': plant, 'cand': cand, 'ctrl': ctrl}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('ell2cand560_real %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
