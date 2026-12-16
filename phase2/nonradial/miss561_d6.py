"""
#6's determinant at l = 2, alpha_0 = 1.30, on L2b with #551's route 3 from #501's two roots (README of negative-mass-raw
I561-rpi5, task 1).

  --mode=struct [--mutate=shuffle]                DS: |D| profile through #501's (50,451) root, the floor there, a needle fit
  --mode=plant --ds=FILE [--mutate=step1e-10]     DP: a planted needle of width 2.2e-11 with DS's plateau and floor
  --mode=cand [--mutate=ell]                      D1: route 3 from #501's roots, second point 1e-11, 1e-12, 1e-13 away
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import json
import math
import os
import random
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L
import ell2cand560_d6 as D6
import miss561_lib as M

CID = 'L2b'
SPEC = 'a1.3000'
OFFS = (1e-14, 3e-14, 1e-13, 3e-13, 1e-12, 3e-12, 1e-11, 3e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 1e-7, 1e-6, 1e-5)
DIRS = (('+Re', 1.0), ('-Re', -1.0), ('+Im', 1j), ('-Im', -1j))
REPEATS = 3
FIT_RMS = 0.3                       # DS: rms of (D_model - D)/(|D| + floor) over the profile
PLANT_W = 2.2e-11
PLANT_REL = (0.1, 1.0, 2.0, 5.0)    # start offsets in needle widths
STEPS = (1e-11, 1e-12, 1e-13)
SEEDS = 3
BAR_ERR = max(1e-12, 1e-4 * PLANT_W)
BAR_LAST = 1e-10
RE_ROOT, BAR_RE = 2.2433e-11, 4.5e-13   # #501's Re s and its B_ETA


def roots():
    """#501's roots at (50,451) and (60,541) from #560's I1_L2b.json"""
    d = json.load(open(os.path.join(L.RAW, 'runs', 'I1_L2b.json')))
    return complex(*d['root']['s']), complex(*d['n_rule']['e60']['s'])


def struct(a):
    mut = a.get('mutate')
    if mut not in (None, 'shuffle'):
        raise SystemExit(f'unknown mutation {mut}')
    t0 = time.time()
    if mut == 'shuffle':                # refit the stored profile of DS with its D values permuted over the points
        ds = json.load(open(a['ds']))
        z50, z60, prof, rep, floor = complex(*ds['z50']), complex(*ds['z60']), ds['profile'], ds['repeats'], ds['floor']
    else:
        CP, T, C = D6.load6('1.30')
        P, st, v = T.new_problem(SPEC, 2)
        z50, z60 = roots()
        prof = []
        for nm, u in DIRS:
            for d in OFFS:
                z = z50 + d * u
                Dv = complex(P.D(z))
                prof.append(dict(dir=nm, d=d, z=L.cx(z), D=L.cx(Dv)))
                print('DS %s %.0e |D| %.4e arg %+.4f (%.0fs)' % (nm, d, abs(Dv), np.angle(Dv), time.time() - t0), flush=True)
        rep = [L.cx(complex(P.D(z50))) for _ in range(REPEATS)]
        print('DS repeats at the root: %s' % rep, flush=True)
        import indep_ell3_549_noise as N
        pts = [z50 + 1j * D6.H * (k + 0.5) for k in range(-(D6.FLOOR_PTS // 2), D6.FLOOR_PTS // 2 + 1)]
        f = N.fit(pts, [P.D(q) for q in pts])
        floor = dict(floor=f['floor'], sigma_re=f['sigma_re'], sigma_im=f['sigma_im'], slope=L.cx(f['b']), abs_slope=float(abs(f['b'])),
                     a=L.cx(f['a']), position=float(abs(f['a']) / abs(f['b'])) if abs(f['b']) else float('nan'), n=f['n'],
                     maxres=f['maxres'])
        print('DS floor %.3e |slope| %.3e |a| %.3e position %.2e' % (f['floor'], abs(f['b']), abs(f['a']), floor['position']), flush=True)
    zs = np.array([complex(*p['z']) for p in prof])
    Ds = np.array([complex(*p['D']) for p in prof])
    if mut == 'shuffle':
        Ds = np.array(random.Random(1).sample(list(Ds), len(Ds)))
    fit = needle_fit(zs, Ds, z50, floor['floor'])
    ok = bool(fit['ok'])
    print('DS fit: w %.3e p-z50 %.3e%+.3ei |K| %.3e rms %.3f (bar %.2f) %s' % (
        fit['w'], fit['p_off'][0], fit['p_off'][1], fit['K_abs'], fit['rms'], FIT_RMS, 'ok' if ok else 'FAIL'), flush=True)
    out = dict(mode='struct', mutate=mut, z50=L.cx(z50), z60=L.cx(z60), profile=prof, repeats=rep, floor=floor, fit=fit, ok=ok,
               sec=time.time() - t0)
    return out, ok


def needle_fit(zs, Ds, z0, floor):
    """D = Kc u / sqrt(1 + |u|^2), u = (z - p) / w; p complex, w > 0, Kc complex; fitted to (D_model - D) / (|D| + floor)"""
    from scipy.optimize import least_squares
    S = 1e-11
    kplat = float(np.median(np.abs(Ds[np.abs(zs - z0) >= 1e-7])))
    big = int(np.argmin(np.abs(zs - (z0 + 1e-6))))
    k0 = Ds[big] if abs(Ds[big]) > 0 else kplat

    def model(x, z):
        p = z0 + S * complex(x[0], x[1])
        w = S * math.exp(x[2])
        Kc = complex(x[3], x[4]) * kplat
        u = (z - p) / w
        return Kc * u / np.sqrt(1 + np.abs(u) ** 2)

    def res(x):
        r = (model(x, zs) - Ds) / (np.abs(Ds) + floor)
        return np.concatenate([r.real, r.imag])

    best = None
    for lw in (-2.3, 0.0, 2.3, 4.6):
        x0 = [0.0, 0.0, lw, (k0 / kplat).real, (k0 / kplat).imag]
        try:
            s = least_squares(res, x0, method='lm', max_nfev=4000)
        except (ArithmeticError, ValueError):
            continue
        if best is None or s.cost < best.cost:
            best = s
    if best is None:
        return dict(ok=False, w=float('nan'), p_off=[float('nan')] * 2, K_abs=float('nan'), rms=float('inf'))
    x = best.x
    rms = float(np.sqrt(np.mean(res(x) ** 2) * 2))
    Kc = complex(x[3], x[4]) * kplat
    return dict(ok=bool(rms <= FIT_RMS and np.isfinite(rms)), w=float(S * math.exp(x[2])), p_off=[float(S * x[0]), float(S * x[1])],
                K=L.cx(Kc), K_abs=float(abs(Kc)), K_plateau=kplat, rms=rms, n=int(len(zs)), floor=float(floor))


def plant(a):
    mut = a.get('mutate')
    if mut not in (None, 'step1e-10'):
        raise SystemExit(f'unknown mutation {mut}')
    CP, T, C = D6.load6('1.30')
    ds = json.load(open(a['ds']))
    K = ds['fit']['K_abs'] if ds['fit']['ok'] else ds['fit']['K_plateau']
    floor = ds['floor']['floor']
    noise = floor / K
    z50 = complex(*ds['z50'])
    widths = [PLANT_W]
    wfit = ds['fit']['w']
    if ds['fit']['ok'] and not 0.5 <= wfit / PLANT_W <= 2.0:
        widths.append(float(wfit))
    steps = (1e-10,) if mut == 'step1e-10' else STEPS
    rows, nbad = [], 0
    for w in widths:
        bar = max(1e-12, 1e-4 * w)
        for step in steps:
            for rel in PLANT_REL:
                for nm, u in DIRS:
                    for seed in range(SEEDS):
                        W = C.Needle(z50, w, K, noise, 5610 + seed)
                        try:
                            z, _ = C.needle_secant(W, z50 + rel * w * u, nmax=40, step=step)
                            err = abs(z - z50)
                            last = abs(W.log[-1] - W.log[-2])
                        except (ArithmeticError, ValueError, RuntimeError):
                            err, last = float('inf'), float('inf')
                        barred = bool(w == PLANT_W)           # the second width, if any, is reported
                        ok = bool(err <= bar and last <= BAR_LAST)
                        nbad += barred and not ok
                        rows.append(dict(w=w, step=step, rel=rel, dir=nm, seed=seed, err=float(err), last=float(last), bar=bar, barred=barred,
                                         ok=ok, evals=len(W.log)))
    for w in widths:
        for step in steps:
            rs = [r for r in rows if r['w'] == w and r['step'] == step]
            errs = [r['err'] for r in rs if np.isfinite(r['err'])]
            print('DP w %.1e step %.0e: %s; max err %.2e (bar %.1e)%s' % (
                w, step, ', '.join('%gw: %d/%d' % (rel, sum(r['ok'] for r in rs if r['rel'] == rel), sum(r['rel'] == rel for r in rs))
                                   for rel in PLANT_REL), max(errs) if errs else float('inf'), max(1e-12, 1e-4 * w),
                '' if w == PLANT_W else ' (reported)'), flush=True)
    nb = sum(r['barred'] for r in rows)
    print('DP: %d of %d barred runs fail (K %.3e, floor %.3e, noise %.2e, mutation %s)' % (nbad, nb, K, floor, noise, mut), flush=True)
    return dict(mode='plant', mutate=mut, K=K, floor=floor, noise=noise, widths=widths, rows=rows, nbad=int(nbad), ok=nbad == 0), nbad == 0


def cand(a):
    mut = a.get('mutate')
    if mut not in (None, 'ell'):
        raise SystemExit(f'unknown mutation {mut}')
    ell = 3 if mut == 'ell' else 2
    CP, T, C = D6.load6('1.30')
    P, st, v = T.new_problem(SPEC, ell)
    z50, z60 = roots()
    r1 = L.load_r1(CID)
    out = dict(mode='cand', cand=CID, mutate=mut, ell=ell, rtol=CP.RTOL, z50=L.cx(z50), z60=L.cx(z60), box=L.box(CID), ends=[],
               eta554=r1['eta'], sig0_554=r1['sig0'])
    try:
        out['dp_ok'] = bool(json.load(open(os.path.join(M.RAW, 'runs', 'DP.json')))['ok'])
    except FileNotFoundError:
        out['dp_ok'] = None
    t0 = time.time()
    for name, s0 in (('E50', z50), ('E60', z60)):
        for step in STEPS:
            t1 = time.time()
            W = T.Logged(P)
            try:
                z, r = C.needle_secant(W, s0, step=step)
                last = abs(W.log[-1][0] - W.log[-2][0])
            except (ArithmeticError, ValueError, RuntimeError):
                z, r, last = complex('nan+nanj'), float('inf'), float('inf')
            ok_num = bool(np.isfinite(z.real))
            e = dict(start=name, step=step, s0=L.cx(s0), s=L.cx(z), absD=float(r), last=float(last), nD=len(W.log), sec=time.time() - t1,
                     in_box=bool(ok_num and L.in_box(CID, z)), re_ok=bool(ok_num and abs(z.real - RE_ROOT) <= BAR_RE))
            out['ends'].append(e)
            print('D1 %s step %.0e s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s re_ok %s (%.0fs)' % (
                name, step, s0.real, s0.imag, z.real, z.imag, r, last, len(W.log), e['in_box'], e['re_ok'], e['sec']), flush=True)
    out['counts'] = D6.counts(CID, out['ends'])
    rec = [e for e in out['ends'] if e['last'] <= BAR_LAST and e['in_box'] and e['re_ok']]
    out['root'] = rec[0] if rec else None
    reasons = []
    cls = 'NOT FOUND'
    if rec:
        z = complex(*rec[0]['s'])
        import indep_ell3_549_noise as N
        pts = [z + 1j * D6.H * (k + 0.5) for k in range(-(D6.FLOOR_PTS // 2), D6.FLOOR_PTS // 2 + 1)]
        f = N.fit(pts, [P.D(q) for q in pts])
        x = np.asarray(pts) - np.mean(pts)
        sb = f['floor'] / np.sqrt(np.sum(np.abs(x) ** 2))
        out['floor'] = dict(floor=f['floor'], sigma_re=f['sigma_re'], sigma_im=f['sigma_im'], slope=L.cx(f['b']), abs_slope=float(abs(f['b'])),
                            sigma_slope=float(sb), valid=bool(sb < abs(f['b'])), position=float(abs(f['a']) / abs(f['b'])) if abs(f['b']) else float('nan'),
                            n=f['n'], maxres=f['maxres'])
        print('DF floor %.3e |slope| %.3e position %.2e valid %s' % (f['floor'], abs(f['b']), out['floor']['position'], out['floor']['valid']), flush=True)
        if not rec[0]['absD'] <= f['floor']:
            reasons.append('|D| %.2e above the fitted floor %.2e at the root' % (rec[0]['absD'], f['floor']))
        res = [complex(*e['s']).real for e in rec]
        out['re_range'] = float(max(res) - min(res))
        out['sign_resolved'] = bool(out['re_range'] < z.real / 10 and z.real > 0)
        cls = 'FOUND' if not reasons else 'FOUND-UNRESOLVED'
    out['class'] = cls
    out['reasons'] = reasons
    out['sec'] = time.time() - t0
    print('D1 %s: %s %s counts %s (mutation %s) %.0fs' % (CID, cls, '; '.join(reasons), out['counts'], mut, out['sec']), flush=True)
    return out, cls == 'FOUND'


def main():
    a = L.args()
    try:
        out, ok = {'struct': struct, 'plant': plant, 'cand': cand}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('miss561_d6 %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
