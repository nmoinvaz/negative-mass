"""
#6's determinant on the l = 3 control and the l = 4 modes, rtol 1e-12, #551's route 3 (README of negative-mass-raw I556-rpi5).

  --mode=plant2 [--mutate=p3_registered]              DP2: planted needles at the four l = 4 sigma_T of 1.30, second secant point 1e-11, 1e-12
  --mode=ctrl [--mutate=c_shift|ell]                  DC3: the known l = 3 zeros 130l3n1 and 130l3n2
  --mode=cand --id=130l4n2 [--mutate=ell|p3_registered]   D1 (starts S1 to S6), DV (8 variants), DF (floor at the root)
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import json
import os
import sys
import time
import traceback

import numpy as np

import ellscale556_lib as E
import ell2cand560_d6 as D6

WIDTHS = (5e-8, 4e-10, 1e-11)           # needle widths of the plants
OFF_BAR = (1e-12, 1e-11, 1e-10)         # start offsets with a bar
OFF_REP = (1e-9, 1e-8)                  # reported only
STEPS = (1e-11, 1e-12)
SEEDS = 3
BAR_LAST = 1e-10
FLOOR_PTS = 21
H = 1e-14
OFFS = (-1e-8, -1e-9, 1e-9, 1e-8)
DC_BAR = 1e-6


def pbar(re):
    return 20.0 * abs(re) + 2e-8


def r1_path(mid):
    return os.path.join(E.RAW, 'runs', f'R1_{mid}.json')


def load_r1(mid):
    d = E.load_json(r1_path(mid))
    m = [x for x in d['ladder'] if x['guess'] == E.LADDER[1]][0]
    return dict(eta=m['eta'], sig0=m['sig0'], ok=d['r1']['ok'], resolved=d.get('rv', {}).get('resolved'), rv=d.get('rv', {}))


def starts(mid):
    md, r = E.MODE[mid], load_r1(mid)
    w = abs(r['eta'])
    out = [('S1', complex(w, md['sigma'])), ('S2', complex(w, r['sig0']))]
    out += [(f'S{3 + k}', complex(w, r['sig0'] + d)) for k, d in enumerate(OFFS)]
    return out


def box(mid):
    w = abs(load_r1(mid)['eta'])
    return pbar(w), 10.0 * w


def in_box(mid, z):
    h, rmax = box(mid)
    return bool(abs(z.imag - E.MODE[mid]['sigma']) <= h and 0 < z.real <= rmax)


def plant2(a):
    """DP2: route 3 with the second point 1e-11 and 1e-12 away, barred where the start is within one needle width of the zero"""
    CP, T, C = D6.load6('1.30')
    mut = a.get('mutate')
    if mut not in (None, 'p3_registered'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, nbad = [], 0
    for md in E.modes_of((4,), '1.30'):
        for step in STEPS:
            for w in WIDTHS:
                bar = max(1e-12, 1e-4 * w)
                pw = complex(w, md['sigma'])
                for d in OFF_BAR + OFF_REP:
                    for u, nm in ((1.0, '+Re'), (-1j, '-Im')):
                        for seed in range(SEEDS):
                            W = C.Needle(pw, w, C.P3_K, C.P3_NOISE, 5600 + seed)
                            try:
                                if mut == 'p3_registered':
                                    z, _ = C.SECANT_REG(W, pw + d * u, nmax=40)
                                else:
                                    z, _ = C.needle_secant(W, pw + d * u, nmax=40, step=step)
                                err = abs(z - pw)
                                last = abs(W.log[-1] - W.log[-2])
                            except (ArithmeticError, ValueError, RuntimeError):
                                err, last = float('inf'), float('inf')
                            barred = bool(d <= w * (1 + 1e-9) and d in OFF_BAR)
                            ok = bool(err <= bar and last <= BAR_LAST)
                            nbad += barred and not ok
                            rows.append(dict(id=md['id'], w=w, step=step, d=d, dir=nm, seed=seed, err=float(err), last=float(last), bar=bar, barred=barred, ok=ok))
    for md in E.modes_of((4,), '1.30'):
        for step in STEPS:
            for w in WIDTHS:
                rs = [r for r in rows if r['id'] == md['id'] and r['w'] == w and r['step'] == step]
                print('DP2 %s step %.0e w %.0e: barred %d/%d ok (of %d runs); reported offsets %s; max err on barred %.2e (bar %.1e)' % (
                    md['id'], step, w, sum(r['ok'] for r in rs if r['barred']), sum(r['barred'] for r in rs), len(rs),
                    ', '.join('%.0e: %d/%d' % (d, sum(r['ok'] for r in rs if r['d'] == d), sum(r['d'] == d for r in rs)) for d in OFF_REP),
                    max([r['err'] for r in rs if r['barred']] or [float('nan')]), rs[0]['bar']), flush=True)
    print('DP2: %d barred runs fail of %d (mutation %s)' % (nbad, sum(r['barred'] for r in rows), mut), flush=True)
    return dict(mode='plant2', mutate=mut, rows=rows, nbad=int(nbad), nbarred=int(sum(r['barred'] for r in rows)), ok=nbad == 0), nbad == 0


def gate_dp():
    """DP2 passes and p3_registered fires, both of record, before a D1 run"""
    try:
        d = E.load_json(os.path.join(E.RAW, 'runs', 'DP2.json'))
        m = E.load_json(os.path.join(E.RAW, 'runs', 'DP2_p3_registered.json'))
    except FileNotFoundError as e:
        return False, f'missing {e.filename}'
    ok = d['ok'] and d['nbarred'] > 0 and not m['ok']
    return ok, 'DP2 ok %s (%d barred runs), p3_registered fires %s' % (d['ok'], d['nbarred'], not m['ok'])


def counts(mid, ends):
    c = dict(run=len(ends), converged=0, in_box_bars=0, in_box_nobars=0, outside=0, not_converged=0)
    for e in ends:
        if not (e['last'] <= BAR_LAST and np.isfinite(e['s'][0])):
            c['not_converged'] += 1
            continue
        c['converged'] += 1
        if e['in_box']:
            c['in_box_bars' if e['absD'] <= 1e-8 else 'in_box_nobars'] += 1
        else:
            c['outside'] += 1
    return c


def cand(a):
    mid, mut = a['id'], a.get('mutate')
    if mut not in (None, 'ell', 'p3_registered'):
        raise SystemExit(f'unknown mutation {mut}')
    md = E.MODE[mid]
    star, sig = md['star'], md['sigma']
    spec = 'a%s00' % star
    gate_ok, gate_msg = gate_dp()
    print('DP gate:', gate_msg, flush=True)
    if not gate_ok:
        sys.exit(3)
    CP, T, C = D6.load6(star)
    C.use_route3(mut != 'p3_registered')
    ell = md['ell'] - 1 if mut == 'ell' else md['ell']
    r1 = load_r1(mid)
    w554 = abs(r1['eta'])
    t0 = time.time()
    P, st, v = T.new_problem(spec, ell)
    out = dict(mode='cand', id=mid, mutate=mut, star=star, spec=spec, ell=ell, rtol=CP.RTOL, sigma_T=sig, eta554=r1['eta'], sig0_554=r1['sig0'],
               box=box(mid), ends=[])
    for name, s0 in starts(mid):
        t1 = time.time()
        z, r, last, n = T.find_root(P, s0)
        ok_num = bool(np.isfinite(z.real))
        e = dict(start=name, s0=E.cx(s0), s=E.cx(z), absD=float(r), last=float(last), nD=int(n), sec=time.time() - t1, in_box=bool(ok_num and in_box(mid, z)))
        out['ends'].append(e)
        print('D1 %s %s s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s (%.0fs)' % (
            mid, name, s0.real, s0.imag, z.real, z.imag, r, last, n, e['in_box'], e['sec']), flush=True)
    if not mut and not any(e['last'] <= BAR_LAST and e['in_box'] and e['absD'] <= T.BAR_D for e in out['ends']):
        for step in STEPS:
            for name, s0 in starts(mid):
                t1 = time.time()
                W = T.Logged(P)
                try:
                    z, r = C.needle_secant(W, s0, step=step)
                    last = abs(W.log[-1][0] - W.log[-2][0])
                except (ArithmeticError, ValueError, RuntimeError):
                    z, r, last = complex('nan+nanj'), float('inf'), float('inf')
                ok_num = bool(np.isfinite(z.real))
                e = dict(start=name, step=step, s0=E.cx(s0), s=E.cx(z), absD=float(r), last=float(last), nD=len(W.log), sec=time.time() - t1,
                         in_box=bool(ok_num and in_box(mid, z)))
                out['ends'].append(e)
                print('D1 %s %s step %.0e s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s (%.0fs)' % (
                    mid, name, step, s0.real, s0.imag, z.real, z.imag, r, last, len(W.log), e['in_box'], e['sec']), flush=True)
    out['counts'] = counts(mid, out['ends'])
    rec = [e for e in out['ends'] if e['last'] <= BAR_LAST and e['in_box']]
    rec = [e for e in rec if e['absD'] <= T.BAR_D] or rec
    out['root'] = rec[0] if rec else None
    reasons = []
    cls = 'NOT FOUND'
    if rec:
        z = complex(*rec[0]['s'])
        out['pbar'] = pbar(z.real)
        distinct = [e for e in rec if abs(complex(*e['s']) - z) > 1e-9]
        out['distinct_in_box'] = len(distinct)
        if rec[0]['absD'] > T.BAR_D:
            reasons.append('|D| %.2e above %.0e at the root' % (rec[0]['absD'], T.BAR_D))
        if abs(z.imag - sig) > out['pbar']:
            reasons.append('Im s outside the P bar')
        if mut:
            cls = 'FOUND-CANDIDATE' if not reasons else 'NOT FOUND'
        else:
            vs = T.run_variants(spec, ell, z, None)
            out['variants'] = vs
            zs = [complex(*x['s']) for x in vs]
            bad = [x['name'] for x in vs if not (x['absD'] <= T.BAR_D and x['last'] <= T.BAR_STEP and np.isfinite(x['s'][0]))]
            spread = max(abs(q - z) for q in zs)
            res = [q.real for q in zs] + [z.real]
            out['dv'] = dict(spread=float(spread), re_range=float(max(res) - min(res)), bad_variants=bad, bar=T.BAR_SPREAD)
            if bad:
                reasons.append('variants miss the root bars: ' + ', '.join(bad))
            if spread > T.BAR_SPREAD:
                reasons.append('variant spread %.2e above %.0e' % (spread, T.BAR_SPREAD))
            sp554 = float(r1['rv'].get('eta_range', 0.0))
            beta = max(0.02 * w554, out['dv']['re_range'], sp554)
            out['b_eta'] = beta
            out['re_diff'] = float(abs(z.real - w554))
            if abs(z.real - w554) > beta:
                reasons.append('Re s %.4e differs from |eta_554| %.4e by more than B_ETA %.2e' % (z.real, w554, beta))
            out['sign_resolved'] = bool(out['dv']['re_range'] < z.real / 10 and z.real > 0)
            import indep_ell3_549_noise as N
            pts = [z + 1j * H * (k + 0.5) for k in range(-(FLOOR_PTS // 2), FLOOR_PTS // 2 + 1)]
            D = [P.D(q) for q in pts]
            f = N.fit(pts, D)
            x = np.asarray(pts) - np.mean(pts)
            sb = f['floor'] / np.sqrt(np.sum(np.abs(x) ** 2))
            out['floor'] = dict(floor=f['floor'], sigma_re=f['sigma_re'], sigma_im=f['sigma_im'], slope=E.cx(f['b']), abs_slope=float(abs(f['b'])),
                                sigma_slope=float(sb), valid=bool(sb < abs(f['b'])), position=float(f['floor'] / abs(f['b'])) if abs(f['b']) else float('nan'),
                                n=f['n'], maxres=f['maxres'])
            print('DF %s floor %.3e |slope| %.3e position %.2e valid %s (Re s %.3e)' % (
                mid, f['floor'], abs(f['b']), out['floor']['position'], out['floor']['valid'], z.real), flush=True)
            cls = 'FOUND' if not reasons else 'FOUND-UNRESOLVED'
    out['class'] = cls
    out['reasons'] = reasons
    out['sec'] = time.time() - t0
    print('D1 %s: %s %s counts %s (mutation %s) %.0fs' % (mid, cls, '; '.join(reasons), out['counts'], mut, out['sec']), flush=True)
    return out, cls == ('FOUND-CANDIDATE' if mut else 'FOUND')


def ctrl(a):
    mut = a.get('mutate')
    if mut not in (None, 'c_shift', 'ell'):
        raise SystemExit(f'unknown mutation {mut}')
    CP, T, C = D6.load6('1.30')
    C.use_route3(True)
    rows, ok = [], True
    for mid in ('130l3n1', '130l3n2'):
        md = E.MODE[mid]
        ref = complex(md['known'], md['sigma'])
        refm = ref + (1e-5 if mut == 'c_shift' else 0)
        P, st, v = T.new_problem('a1.3000', 2 if mut == 'ell' else 3)
        z, r, last, n = T.find_root(P, ref + 1e-7)
        d = abs(z - refm)
        good = bool(d <= DC_BAR and last <= T.BAR_STEP)
        ok &= good
        rows.append(dict(id=mid, ref=E.cx(refm), s=E.cx(z), diff=float(d), bar=DC_BAR, absD=float(r), last=float(last), nD=int(n), ok=good))
        print('DC3 %s s %.10e %.12f ref %.10e %.12f diff %.2e bar %.0e |D| %.2e last %.1e %s' % (
            mid, z.real, z.imag, refm.real, refm.imag, d, DC_BAR, r, last, 'ok' if good else 'FAIL'), flush=True)
    return dict(mode='ctrl', mutate=mut, rows=rows, ok=bool(ok)), ok


def main():
    a = E.args()
    try:
        out, ok = {'plant2': plant2, 'cand': cand, 'ctrl': ctrl}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ellscale556_d6 %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
