"""
Refit of the stored DS profile of miss561_d6 (README of negative-mass-raw I561-rpi5, amendment A2). No D evaluation.

  --ds=FILE [--mutate=shuffle] [--out=FILE]

The model, residual and bar are DS's (needle_fit of miss561_d6, retyped here); only the start grid differs. The control re-runs DS's
own four starts and must reproduce its stored rms. Exit 0 when the control reproduces DS and the best rms <= 0.3, 1 when not (a
shuffled profile must exit 1), 2 on a crash.
"""
import json
import math
import random
import sys
import time
import traceback

import numpy as np
from scipy.optimize import least_squares

import ell2cand560_lib as L

S = 1e-11
FIT_RMS = 0.3
P_OFFS = (-3e-9, -1e-9, -3e-10, 0.0, 3e-10, 1e-9, 3e-9)
W_STARTS = (1e-11, 1e-10, 3e-10, 1e-9)
DS_LW = (-2.3, 0.0, 2.3, 4.6)       # DS's own starts, ln(w / S), with p = z50
NEAR = 0.05                         # a start counts as reaching the best minimum within this fraction of its rms
CTRL_TOL = 1e-6                     # relative: the same code on the same data must give the same rms


def model(x, z, z0, kplat):
    p = z0 + S * complex(x[0], x[1])
    w = S * math.exp(x[2])
    u = (z - p) / w
    return complex(x[3], x[4]) * kplat * u / np.sqrt(1 + np.abs(u) ** 2)


def fit_from(x0, zs, Ds, z0, floor, kplat, fix_py=None):
    def full(x):
        return x if fix_py is None else np.concatenate([x[:1], [fix_py], x[1:]])

    def res(x):
        r = (model(full(x), zs, z0, kplat) - Ds) / (np.abs(Ds) + floor)
        return np.concatenate([r.real, r.imag])

    x0 = list(x0) if fix_py is None else list(x0[:1]) + list(x0[2:])
    try:
        s = least_squares(res, x0, method='lm', max_nfev=4000)
    except (ArithmeticError, ValueError):
        return None
    return dict(x=[float(v) for v in full(s.x)], rms=float(np.sqrt(np.mean(res(s.x) ** 2) * 2)))


def run(a):
    mut = a.get('mutate')
    if mut not in (None, 'shuffle'):
        raise SystemExit(f'unknown mutation {mut}')
    t0 = time.time()
    ds = json.load(open(a['ds']))
    z0 = complex(*ds['z50'])
    zs = np.array([complex(*p['z']) for p in ds['profile']])
    Ds = np.array([complex(*p['D']) for p in ds['profile']])
    if mut == 'shuffle':
        Ds = np.array(random.Random(1).sample(list(Ds), len(Ds)))
    floor = ds['floor']['floor']
    kplat = float(np.median(np.abs(Ds[np.abs(zs - z0) >= 1e-7])))
    big = int(np.argmin(np.abs(zs - (z0 + 1e-6))))
    k0 = Ds[big] / kplat if abs(Ds[big]) > 0 else complex(1.0, 0.0)

    ctrl = [fit_from([0.0, 0.0, lw, k0.real, k0.imag], zs, Ds, z0, floor, kplat) for lw in DS_LW]
    ctrl = min((c for c in ctrl if c), key=lambda c: c['rms'])
    stored = ds['fit']['rms']
    ctrl_ok = bool(mut is not None or abs(ctrl['rms'] - stored) <= CTRL_TOL * stored)
    print('A2 control: DS starts give rms %.6f, stored %.6f (%s)' % (ctrl['rms'], stored, 'ok' if ctrl_ok else 'MISMATCH'), flush=True)

    fits = []
    for px in P_OFFS:
        for py in P_OFFS:
            for w in W_STARTS:
                f = fit_from([px / S, py / S, math.log(w / S), k0.real, k0.imag], zs, Ds, z0, floor, kplat)
                if f is not None and np.isfinite(f['rms']):
                    fits.append(f)
    fits.sort(key=lambda f: f['rms'])
    best = fits[0]
    near = sum(f['rms'] <= best['rms'] * (1 + NEAR) for f in fits)
    xb = best['x']
    w = S * math.exp(xb[2])
    pb = complex(xb[0], xb[1]) * S
    kc = complex(xb[3], xb[4]) * kplat
    top, seen = [], []
    for f in fits:                      # distinct minima: different (p, w) by more than 10 %
        key = (f['x'][0], f['x'][1], f['x'][2])
        if all(abs(key[0] - s[0]) > 10 or abs(key[1] - s[1]) > 10 or abs(key[2] - s[2]) > 0.3 for s in seen):
            seen.append(key)
            top.append(f)
        if len(top) == 6:
            break
    for f in top:
        print('A2 minimum: rms %.4f w %.3e p-z50 %.3e%+.3ei' % (f['rms'], S * math.exp(f['x'][2]), f['x'][0] * S, f['x'][1] * S), flush=True)
    ok = bool(ctrl_ok and best['rms'] <= FIT_RMS)
    print('A2 best: rms %.4f (bar %.2f) w %.3e p-z50 %.3e%+.3ei |p-z50|/w %.2f |Kc| %.4e (plateau %.4e); %d of %d starts within %d %% of it; %s' % (
        best['rms'], FIT_RMS, w, pb.real, pb.imag, abs(pb) / w, abs(kc), kplat, near, len(fits), int(100 * NEAR),
        'FIT-OK' if best['rms'] <= FIT_RMS else 'FIT-FAIL'), flush=True)
    out = dict(mode='refit', mutate=mut, control=dict(rms=ctrl['rms'], stored=stored, ok=ctrl_ok), best=dict(rms=best['rms'], w=float(w), p_off=L.cx(pb),
               K=L.cx(kc), plateau=kplat, dist_over_w=float(abs(pb) / w)), near=int(near), n=len(fits),
               minima=[dict(rms=f['rms'], w=float(S * math.exp(f['x'][2])), p_off=[f['x'][0] * S, f['x'][1] * S]) for f in top],
               ok=ok, sec=time.time() - t0)
    return out, ok


PSCAN = (2e-10, 3e-10, 4e-10, 5e-10, 6e-10, 7e-10, 8e-10, 9e-10, 1e-9, 1.5e-9, 2e-9)


def pscan(a):
    """Diagnostic with no bar: best rms with the Im offset of p held fixed (Re offset, w, Kc free), over PSCAN, from DS's profile.
    The A2 minima sit on their start-grid values in Im, so this shows how well the profile pins that offset."""
    ds = json.load(open(a['ds']))
    z0 = complex(*ds['z50'])
    zs = np.array([complex(*p['z']) for p in ds['profile']])
    Ds = np.array([complex(*p['D']) for p in ds['profile']])
    floor = ds['floor']['floor']
    kplat = float(np.median(np.abs(Ds[np.abs(zs - z0) >= 1e-7])))
    big = int(np.argmin(np.abs(zs - (z0 + 1e-6))))
    k0 = Ds[big] / kplat
    rows = []
    for py in PSCAN:
        best = None
        for px in P_OFFS:
            for w in W_STARTS:
                f = fit_from([px / S, py / S, math.log(w / S), k0.real, k0.imag], zs, Ds, z0, floor, kplat, fix_py=py / S)
                if f is not None and np.isfinite(f['rms']) and (best is None or f['rms'] < best['rms']):
                    best = f
        rows.append(dict(py=py, rms=best['rms'], px=best['x'][0] * S, w=S * math.exp(best['x'][2])))
        print('A2 pscan: p_Im %.2e rms %.4f p_Re %.3e w %.3e' % (py, best['rms'], rows[-1]['px'], rows[-1]['w']), flush=True)
    return dict(mode='pscan', rows=rows)


def main():
    a = L.args()
    if a.get('pscan'):
        out = pscan(a)
        if 'out' in a:
            L.dump(a['out'], out)
        return
    try:
        out, ok = run(a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('miss561_refit: %s (mutation %s)' % ('PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
