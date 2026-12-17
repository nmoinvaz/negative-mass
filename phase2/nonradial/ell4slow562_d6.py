"""
#6's determinant at the two slowest l = 4 modes of alpha_0 = 1.30, rtol 1e-12, #551's route 3 (README of negative-mass-raw I562-rpi5).

  --mode=cand --id=130l4n3 [--mutate=ell|p3_registered]    #556's D1 (starts S1 to S6, fallback steps), DV and DF, behind the DP3 gate
  --mode=cand --id=... --starts=diag --ds=DS_<id>.json     D2: the same with eight starts at 0.5 fitted widths around DS's fitted zero
  --mode=struct --id=130l4n3 [--mutate=shuffle --ds=FILE]  DS: |D| along four axes from #554's pole, repeats, floor, needle fit (#561's)
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1), 2 on a crash.
`cand` is #556's `cand` unchanged; only its gate is replaced, because #556's gate reads #556's DP2.
"""
import json
import os
import random
import sys
import time
import traceback

import numpy as np

import ellscale556_lib as E
import ellscale556_d6 as D556
import ell2cand560_d6 as D6
import miss561_d6 as M561

RAW = os.path.expanduser(os.environ.get('I562_RAW', '~/Source/negative-mass-raw/I562-rpi5'))
GATE_MUTS = ('p3_registered', 'step1e-7', 'noise')
FIT_RMS = M561.FIT_RMS


def gate_dp3():
    """DP3 passes and its three mutations fail, all of record, before a D1 run; I562_UNGATED=1 waives it and says so in every output"""
    if os.environ.get('I562_UNGATED') == '1':
        return True, 'gate WAIVED (I562_UNGATED=1): DP3 not met, results are numerical evidence without a passing plant'
    try:
        d = json.load(open(os.path.join(RAW, 'runs', 'DP3.json')))
        ms = {m: json.load(open(os.path.join(RAW, 'runs', f'DP3_{m}.json'))) for m in GATE_MUTS}
    except FileNotFoundError as e:
        return False, f'missing {e.filename}'
    fires = {m: not ms[m]['ok'] for m in GATE_MUTS}
    ok = bool(d['ok'] and d['nbarred'] > 0 and all(fires.values()))
    return ok, 'DP3 ok %s (%d barred runs), mutations fire %s' % (d['ok'], d['nbarred'], fires)


def diag_starts(a):
    """D2: eight starts 0.5 fitted widths around the zero of DS's needle fit, in place of #556's S1 to S6"""
    ds = json.load(open(a['ds']))
    if not ds['fit']['ok']:
        raise SystemExit('DS fit not ok: no D2')
    zc, f = complex(*ds['zc']), ds['fit']
    p, w = zc + complex(*f['p_off']), f['w']
    dirs = M561.DIRS + (('+Re+Im', (1 + 1j) / 2 ** .5), ('-Re+Im', (-1 + 1j) / 2 ** .5), ('-Re-Im', (-1 - 1j) / 2 ** .5), ('+Re-Im', (1 - 1j) / 2 ** .5))
    return lambda mid: [(nm, p + 0.5 * w * u) for nm, u in dirs]


def struct(a):
    mid, mut = a['id'], a.get('mutate')
    if mut not in (None, 'shuffle'):
        raise SystemExit(f'unknown mutation {mut}')
    md, r1 = E.MODE[mid], D556.load_r1(mid)
    zc = complex(abs(r1['eta']), r1['sig0'])
    t0 = time.time()
    if mut == 'shuffle':                # refit the stored profile of DS with its D values permuted over the points
        ds = json.load(open(a['ds']))
        prof, rep, floor = ds['profile'], ds['repeats'], ds['floor']
    else:
        spec = 'a%s00' % md['star']
        CP, T, C = D6.load6(md['star'])
        P, st, v = T.new_problem(spec, md['ell'])
        prof = []
        for nm, u in M561.DIRS:
            for d in M561.OFFS:
                z = zc + d * u
                Dv = complex(P.D(z))
                prof.append(dict(dir=nm, d=d, z=E.cx(z), D=E.cx(Dv)))
                print('DS %s %s %.0e |D| %.4e arg %+.4f (%.0fs)' % (mid, nm, d, abs(Dv), np.angle(Dv), time.time() - t0), flush=True)
        rep = [E.cx(complex(P.D(zc))) for _ in range(M561.REPEATS)]
        print('DS repeats at the pole: %s' % rep, flush=True)
        import indep_ell3_549_noise as N
        pts = [zc + 1j * D556.H * (k + 0.5) for k in range(-(D556.FLOOR_PTS // 2), D556.FLOOR_PTS // 2 + 1)]
        f = N.fit(pts, [P.D(q) for q in pts])
        floor = dict(floor=f['floor'], sigma_re=f['sigma_re'], sigma_im=f['sigma_im'], slope=E.cx(f['b']), abs_slope=float(abs(f['b'])),
                     a=E.cx(f['a']), position=float(abs(f['a']) / abs(f['b'])) if abs(f['b']) else float('nan'), n=f['n'], maxres=f['maxres'])
        print('DS floor %.3e |slope| %.3e |a| %.3e position %.2e' % (f['floor'], abs(f['b']), abs(f['a']), floor['position']), flush=True)
    zs = np.array([complex(*p['z']) for p in prof])
    Ds = np.array([complex(*p['D']) for p in prof])
    if mut == 'shuffle':
        Ds = np.array(random.Random(1).sample(list(Ds), len(Ds)))
    fit = M561.needle_fit(zs, Ds, zc, floor['floor'])
    ok = bool(fit['ok'])
    if np.isfinite(fit['w']):
        import compact_polar_touch551_cls as C551   # the planted plateau and noise of DP3, for the comparison below
        fit['K_over_P3K'] = float(fit['K_abs'] / C551.P3_K)
        fit['noise_rel'] = float(floor['floor'] / fit['K_abs'])
        fit['P3_noise'] = float(C551.P3_NOISE)
    print('DS fit %s: w %.3e p-zc %.3e%+.3ei |K| %.3e rms %.3f (bar %.2f) noise/K %.2e (DP3 plant %.1e) %s' % (
        mid, fit['w'], fit['p_off'][0], fit['p_off'][1], fit['K_abs'], fit['rms'], FIT_RMS, fit.get('noise_rel', float('nan')),
        fit.get('P3_noise', float('nan')), 'ok' if ok else 'FAIL'), flush=True)
    out = dict(mode='struct', id=mid, mutate=mut, zc=E.cx(zc), profile=prof, repeats=rep, floor=floor, fit=fit, ok=ok, sec=time.time() - t0)
    return out, ok


def main():
    a = E.args()
    try:
        if a['mode'] == 'cand':
            D556.gate_dp = gate_dp3
            if a.get('starts') == 'diag':
                D556.starts = diag_starts(a)
            out, ok = D556.cand(a)
            out['gate'] = gate_dp3()[1]
        elif a['mode'] == 'struct':
            out, ok = struct(a)
        else:
            raise SystemExit(f"unknown mode {a['mode']}")
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    print('modules from #501 or #554 imported: %s' % sorted(m for m in sys.modules if m.startswith(('indep_polar501', 'realaxis554'))), flush=True)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ell4slow562_d6 %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
