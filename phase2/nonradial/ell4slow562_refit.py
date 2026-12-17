"""
DS refit with wider width starts (Amendment 2 of negative-mass-raw I562-rpi5). #561's `needle_fit` starts its widths at
S exp({-2.3, 0, 2.3, 4.6}) = 1e-12 to 1e-9; the needles here lie at 5e-8. The fit below is #561's, with the start grid
extended and every start reported. Reads a stored DS profile; no D evaluation.

  --mode=plant --id=<id> [--mutate=narrow]   planted needles on DS's points, same code path; `narrow` uses #561's grid (must fail at w 5e-8)
  --mode=refit --id=<id> [--mutate=shuffle]  the stored profile
Exit 0 when the check passes, 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import json
import math
import os
import random
import sys
import traceback

import numpy as np

import ellscale556_lib as E
import miss561_d6 as M561

RAW = os.path.expanduser(os.environ.get('I562_RAW', '~/Source/negative-mass-raw/I562-rpi5'))
FIT_RMS = M561.FIT_RMS
S = 1e-11
LWS_561 = (-2.3, 0.0, 2.3, 4.6)
LWS_WIDE = LWS_561 + (6.9, 8.5, 9.2)
PLANTS = (dict(name='A', w=5e-8, K=1.7e-2), dict(name='B', w=4e-10, K=5.1e-3))   # A from DS's plateau and slope, B is #551's
P_OFF = 6e-10j                                                                  # D1's root lies 6.4e-10 above DS's centre at 130l4n3
BAR_REL = 0.1                                                                   # w and |K| recovered to 10 %
BAR_P = 0.05                                                                    # centre recovered to 0.05 w


def needle_fit(zs, Ds, z0, floor, lws):
    from scipy.optimize import least_squares
    kplat = float(np.median(np.abs(Ds[np.abs(zs - z0) >= 1e-7])))
    big = int(np.argmin(np.abs(zs - (z0 + 1e-6))))
    k0 = Ds[big] if abs(Ds[big]) > 0 else kplat

    def model(x, z):
        p = z0 + S * complex(x[0], x[1])
        u = (z - p) / (S * math.exp(x[2]))
        return complex(x[3], x[4]) * kplat * u / np.sqrt(1 + np.abs(u) ** 2)

    def res(x):
        r = (model(x, zs) - Ds) / (np.abs(Ds) + floor)
        return np.concatenate([r.real, r.imag])

    best, starts = None, []
    for lw in lws:
        x0 = [0.0, 0.0, lw, (k0 / kplat).real, (k0 / kplat).imag]
        try:
            s = least_squares(res, x0, method='lm', max_nfev=4000)
        except (ArithmeticError, ValueError):
            starts.append(dict(lw=lw, w_start=S * math.exp(lw), w_end=float('nan'), cost=float('inf')))
            continue
        starts.append(dict(lw=lw, w_start=S * math.exp(lw), w_end=float(S * math.exp(s.x[2])), cost=float(s.cost)))
        if best is None or s.cost < best.cost:
            best = s
    if best is None:
        return dict(ok=False, w=float('nan'), p_off=[float('nan')] * 2, K_abs=float('nan'), rms=float('inf'), starts=starts)
    x = best.x
    rms = float(np.sqrt(np.mean(res(x) ** 2) * 2))
    Kc = complex(x[3], x[4]) * kplat
    return dict(ok=bool(rms <= FIT_RMS and np.isfinite(rms)), w=float(S * math.exp(x[2])), p_off=[float(S * x[0]), float(S * x[1])], K_abs=float(abs(Kc)),
                K_plateau=kplat, rms=rms, n=int(len(zs)), floor=float(floor), starts=starts)


def stored(a):
    ds = json.load(open(a['ds'] if 'ds' in a else os.path.join(RAW, 'runs', 'DS_%s.json' % a['id'])))
    zs = np.array([complex(*p['z']) for p in ds['profile']])
    Ds = np.array([complex(*p['D']) for p in ds['profile']])
    return ds, zs, Ds, complex(*ds['zc']), ds['floor']['floor']


def show(tag, f):
    print('%s: w %.3e p_off %.3e%+.3ei |K| %.3e rms %.3f (bar %.2f) %s' % (tag, f['w'], f['p_off'][0], f['p_off'][1], f['K_abs'], f['rms'], FIT_RMS,
                                                                      'ok' if f['ok'] else 'FAIL'), flush=True)
    print('  starts (w_start -> w_end, cost): %s' % '; '.join('%.0e -> %.2e, %.3g' % (s['w_start'], s['w_end'], s['cost']) for s in f['starts']), flush=True)


def plant(a):
    mut = a.get('mutate')
    if mut not in (None, 'narrow'):
        raise SystemExit(f'unknown mutation {mut}')
    ds, zs, _, zc, floor = stored(a)
    rows, ok = [], True
    for pl in PLANTS:
        rng = np.random.default_rng(5621)
        u = (zs - (zc + P_OFF)) / pl['w']
        Dm = pl['K'] * u / np.sqrt(1 + np.abs(u) ** 2)
        Dn = Dm + floor / math.sqrt(2) * (rng.standard_normal(len(zs)) + 1j * rng.standard_normal(len(zs)))
        f = needle_fit(zs, Dn, zc, floor, LWS_561 if mut == 'narrow' else LWS_WIDE)
        good = bool(f['ok'] and abs(f['w'] / pl['w'] - 1) <= BAR_REL and abs(f['K_abs'] / pl['K'] - 1) <= BAR_REL
                    and abs(complex(*f['p_off']) - P_OFF) <= BAR_P * pl['w'])
        ok &= good
        show('RP %s %s plant %s (w %.1e K %.1e) -> %s' % (a['id'], mut, pl['name'], pl['w'], pl['K'], 'recovered' if good else 'NOT recovered'), f)
        rows.append(dict(plant=pl, fit=f, recovered=good))
    return dict(mode='plant', id=a['id'], mutate=mut, rows=rows, ok=bool(ok)), ok


def refit(a):
    mut = a.get('mutate')
    if mut not in (None, 'shuffle'):
        raise SystemExit(f'unknown mutation {mut}')
    ds, zs, Ds, zc, floor = stored(a)
    if mut == 'shuffle':
        Ds = np.array(random.Random(1).sample(list(Ds), len(Ds)))
    f = needle_fit(zs, Ds, zc, floor, LWS_WIDE)
    show('RF %s %s' % (a['id'], mut), f)
    return dict(mode='refit', id=a['id'], mutate=mut, fit=f, ok=bool(f['ok'])), f['ok']


def main():
    a = E.args()
    try:
        out, ok = {'plant': plant, 'refit': refit}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ell4slow562_refit %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
