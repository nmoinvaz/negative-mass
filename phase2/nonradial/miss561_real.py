"""
Task 3 of #561 (README of negative-mass-raw I561-rpi5): #554's real-axis code on #529's own star and on #541's collocation star
(as #550 built it), for the four l = 2 candidates of #560. #554's Star, estimator, VARIANTS and #560's helpers are imported unchanged.

  --mode=ident [--mutate=wrongstar] [--colfile=PATH]   ID: omega and M of each new star against the snapshot (and col 1.10 against own 1.10);
                                                       --colfile replaces the col 1.10 file (a mutated build)
  --mode=cand --star=snap|own|col --cand=L2a [--mutate=eta_shift]
                                                       R1 ladder and RV variants on that star; eta_shift: S -> S with the pole width moved by +1e-9
  --mode=ctrl --star=snap|own|col [--mutate=c_shift]   RC: the known l = 2 zeros of that star's alpha_0
Writes --out=FILE (json). Exit 0 when the check passes, 1 when it fails (a mutated run must exit 1 where the README says so),
2 on a crash.
"""
import os
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L
import ell2cand560_real as R
import miss561_lib as M


def analyze_cached(st, cache, sig, eta_g, shift=None):
    """#560's analyze_star on a shared S cache; shift = (sigma0, eta, delta) multiplies S by the factor that moves the pole of
    the model S ~ (s - (s0 - i eta)) / (s - (s0 + i eta)) from eta to eta + delta and keeps |S| = 1"""
    import realaxis554_est as est

    def get(s):
        k = float(s)
        if k not in cache:
            cache[k] = st.scatter(k)['S']
        return cache[k]

    def Sf(sg):
        S = np.array([get(s) for s in sg])
        if shift is not None:
            s0, e, d = shift
            sg = np.asarray(sg, dtype=float)
            e2 = e + d
            S = S * ((sg - (s0 - 1j * e2)) * (sg - (s0 + 1j * e))) / ((sg - (s0 + 1j * e2)) * (sg - (s0 - 1j * e)))
        return S

    t0 = time.time()
    r = est.analyze(Sf, [], sig, eta_g)
    return dict(eta=r['eta'], spread=r['spread'], sig0=r['sig0'], sig0_spread=r['sig0_spread'], tau_sign=r['delay']['sign'],
                tau_valid=r['delay']['valid'], tau_pole=r['delay']['pole'], n_evals=len(cache), sec=time.time() - t0)


def ident(a):
    mut = a.get('mutate')
    if mut not in (None, 'wrongstar'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, ok = [], True
    for alpha in ('1.30', '1.10'):
        w0, m0, r0 = M.ident(M.star_path('snap', alpha))
        for tag in M.NEW:
            p = a['colfile'] if (tag == 'col' and alpha == '1.10' and a.get('colfile')) else M.star_path(tag, alpha)
            if not os.path.exists(p):
                print('ID %s %s: file %s missing FAIL' % (tag, alpha, p), flush=True)
                ok = False
                continue
            ref = M.ident(M.star_path('snap', '1.30' if (mut == 'wrongstar' and alpha == '1.10') else alpha)) if mut else (w0, m0, r0)
            w, m, r = M.ident(p)
            dw, dm = abs(w - ref[0]), abs(m - ref[1])
            good = bool(dw <= M.B_DW and dm <= M.B_DM)
            row = dict(star=tag, alpha=alpha, omega=w, M=m, R=r, d_omega=dw, d_M=dm, ok=good)
            if tag == 'col' and alpha == '1.10':
                wo, mo, _ = M.ident(M.star_path('own', alpha))
                row.update(d_omega_own=abs(w - wo), d_M_own=abs(m - mo))
                good &= bool(row['d_omega_own'] <= M.B_DW_REF and row['d_M_own'] <= M.B_DM_REF)
                row['ok'] = good
            ok &= good
            rows.append(row)
            print('ID %s %s omega %.13f M %.12f R %.4f |d omega| %.2e |d M| %.2e %s %s' % (
                tag, alpha, w, m, r, dw, dm, ('own: %.2e %.2e' % (row['d_omega_own'], row['d_M_own'])) if 'd_omega_own' in row else '',
                'ok' if good else 'FAIL'), flush=True)
    return dict(mode='ident', mutate=mut, rows=rows, ok=bool(ok)), ok


def cand(a):
    import realaxis554_star as rs
    from realaxis554_check import VARIANTS
    cid, mut, tag = a['cand'], a.get('mutate'), a['star']
    if mut not in (None, 'eta_shift'):
        raise SystemExit(f'unknown mutation {mut}')
    alpha, spec, sig, w = L.CANDS[cid]
    path = M.star_path(tag, alpha)
    ref = L.load_r1(cid)
    t0 = time.time()
    out = dict(mode='cand', cand=cid, star=tag, alpha=alpha, mutate=mut, sigma_T=sig, path=path, ladder=[], variants=[],
               snap_eta=ref['eta'], snap_sig0=ref['sig0'])
    st = rs.Star(path, ell=2)
    out.update(omega=st.w, one_minus_omega=1 - st.w)
    cache = {}
    reasons = []
    ms = []
    for g in L.LADDER:
        try:
            m = analyze_cached(st, cache, sig, g)
        except Exception as e:
            m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
        m['guess'] = g
        ms.append(m)
        print('R1 %s %s guess %.0e eta %.6e spread %.1e sig0 %.12f tau %+d valid %s' % (
            cid, tag, g, m['eta'], m['spread'], m['sig0'], m['tau_sign'], m['tau_valid']), flush=True)
    good = [m for m in ms if 'error' not in m]
    if mut == 'eta_shift':
        base = good[1]
        out['ladder'] = ms
        m = analyze_cached(st, cache, sig, abs(base['eta']), shift=(base['sig0'], base['eta'], M.DELTA))
        m['guess'] = abs(base['eta'])
        m['expected'] = base['eta'] + M.DELTA
        m['rel_err'] = float(m['eta'] / m['expected'] - 1)
        out['shifted'] = m
        flips = bool(m['eta'] > 0 and m['tau_sign'] == 1)
        recovers = bool(abs(m['rel_err']) <= M.ETA_SHIFT_BAR)
        out.update(flips=flips, recovers=recovers)
        ok = R.member_ok(m) and abs(m['sig0'] - sig) <= L.pbar(m['eta'])
        out['member_ok'] = bool(ok)
        out['sec'] = time.time() - t0
        print('R1 %s %s eta_shift: eta %.6e -> %.6e (expected %.6e, rel %.2e) tau %+d: flips %s, recovers %s, verdict %s (%.0fs)' % (
            cid, tag, base['eta'], m['eta'], m['expected'], m['rel_err'], m['tau_sign'], flips, recovers, 'PASS' if ok else 'FAIL', out['sec']),
            flush=True)
        return out, bool(ok)
    out['ladder'] = ms
    if len(good) != len(ms):
        reasons.append('a fit failed')
    for m in good:
        if not R.member_ok(m):
            reasons.append('guess %.0e: sign, spread or delay' % m['guess'])
        elif abs(m['sig0'] - sig) > L.pbar(m['eta']):
            reasons.append('guess %.0e: sigma0 outside the P bar' % m['guess'])
    if good and any(abs(m['eta'] / good[0]['eta'] - 1) > R.ETA_AGREE for m in good):
        reasons.append('ladder members disagree by more than %g' % R.ETA_AGREE)
    out['r1'] = dict(ok=not reasons, reasons=reasons)
    ok = not reasons
    if ok:
        eta_g = abs(ms[1]['eta'])
        for name, kw in VARIANTS.items():
            try:
                stv = rs.Star(path, ell=2, **kw)
                m = analyze_cached(stv, {}, sig, eta_g)
            except Exception as e:
                m = dict(error=repr(e), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
            m['variant'] = name
            out['variants'].append(m)
            print('RV %s %s %-9s eta %.6e sig0 %.12f tau %+d' % (cid, tag, name, m['eta'], m['sig0'], m['tau_sign']), flush=True)
        eta = np.array([m['eta'] for m in out['variants']] + [ms[1]['eta']])
        sg = np.array([m['sig0'] for m in out['variants']] + [ms[1]['sig0']])
        rv_ok = all('error' not in m and R.member_ok(m) for m in out['variants'])
        out['rv'] = dict(ok=bool(rv_ok), eta_min=float(eta.min()), eta_max=float(eta.max()), eta_range=float(eta.max() - eta.min()),
                         sig0_range=float(sg.max() - sg.min()))
        ok = rv_ok
        print('RV %s %s: eta range %.3e (|eta| %.3e), sigma0 range %.3e, %s' % (
            cid, tag, out['rv']['eta_range'], abs(ms[1]['eta']), out['rv']['sig0_range'], 'ok' if rv_ok else 'FAIL'), flush=True)
    out['vs_snap'] = dict(d_eta=float(ms[1]['eta'] - ref['eta']), rel_eta=float(ms[1]['eta'] / ref['eta'] - 1), d_sig0=float(ms[1]['sig0'] - ref['sig0']))
    out['sec'] = time.time() - t0
    print('R1 %s %s %s %s (vs snapshot: d eta %.3e rel %.2e, d sigma0 %.3e) %.0fs' % (
        cid, tag, 'PASS' if ok else 'FAIL', '; '.join(reasons), out['vs_snap']['d_eta'], out['vs_snap']['rel_eta'], out['vs_snap']['d_sig0'],
        out['sec']), flush=True)
    return out, ok


def ctrl(a):
    import realaxis554_star as rs
    tag, mut = a['star'], a.get('mutate')
    if mut not in (None, 'c_shift'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, ok = [], True
    for alpha_l, name, sg, re_k in L.KNOWN:
        if a.get('alpha') and a['alpha'] != alpha_l:
            continue
        path = M.star_path(tag, alpha_l)
        st = rs.Star(path, ell=2)
        ref = re_k * (1.1 if mut == 'c_shift' else 1.0)
        m = analyze_cached(st, {}, sg, ref)
        d = abs(-m['eta'] - ref)
        bar = max(0.02 * ref, 3 * m['spread'])
        good = bool(d <= bar and m['eta'] < 0 and m['tau_sign'] == -1)
        ok &= good
        rows.append(dict(star=tag, alpha=alpha_l, name=name, sigma_known=sg, re_known=ref, eta=m['eta'], spread=m['spread'], sig0=m['sig0'],
                         diff=float(d), bar=float(bar), tau_sign=m['tau_sign'], ok=good))
        print('RC %s %s %s eta %.6e Re s known %.6e diff %.2e bar %.2e tau %+d %s' % (
            tag, alpha_l, name, m['eta'], ref, d, bar, m['tau_sign'], 'ok' if good else 'FAIL'), flush=True)
    return dict(mode='ctrl', mutate=mut, rows=rows, ok=bool(ok)), ok


def main():
    a = L.args()
    sys.path.insert(0, '.')
    try:
        out, ok = {'ident': ident, 'cand': cand, 'ctrl': ctrl}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('miss561_real %s: %s (star %s, mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('star'), a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
