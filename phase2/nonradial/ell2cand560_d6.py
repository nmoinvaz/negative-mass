"""
#6's determinant at l = 2 on the four candidates, rtol 1e-12, #551's route 3 (README of negative-mass-raw I560-rpi5).

  --mode=plant [--mutate=p3_registered]             DP: planted needles at each sigma_T
  --mode=plant2 [--mutate=p3_registered]            DP2: the same with the second secant point 1e-11 and 1e-12 away
  --mode=cand --cand=L2a [--mutate=ell|p3_registered]   D1 (starts S1 to S6), DV (8 variants), DF (floor at the root)
  --mode=ctrl [--mutate=c_shift]                    DC: the known zeros
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1), 2 on a crash.
"""
import os
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L

WIDTHS = (5e-8, 4e-10, 1e-11)           # needle widths of the plants
OFF_BAR = (1e-12, 1e-11, 1e-10)         # start offsets with a bar
OFF_REP = (1e-9, 1e-8)                  # reported only
SEEDS = 3
BAR_LAST = 1e-10
FLOOR_PTS = 21
H = 1e-14


def load6(star_for_env):
    """import #6's modules with the star copies in place; argv is trimmed because compact_polar parses it at import"""
    L.setenv(star_for_env)
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    argv, sys.argv = sys.argv, sys.argv[:1]
    try:
        import compact_polar as CP
        import compact_polar_track502 as T
        import compact_polar_touch551_cls as C
    finally:
        sys.argv = argv
    CP.RTOL = 1e-12
    return CP, T, C


def plant(a, steps=(None,), barred_at=lambda w, d: d in OFF_BAR, tag='DP'):
    CP, T, C = load6('1.30')
    mut = a.get('mutate')
    if mut not in (None, 'p3_registered'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, nbad = [], 0
    for cid, (star, spec, sig, wp) in L.CANDS.items():
        p = complex(wp, sig)
        for step in steps:
            for w in WIDTHS:
                bar = max(1e-12, 1e-4 * w)
                for d in OFF_BAR + OFF_REP:
                    for u, nm in ((1.0, '+Re'), (-1j, '-Im')):
                        for seed in range(SEEDS):
                            W = C.Needle(p, w, C.P3_K, C.P3_NOISE, 5600 + seed)
                            try:
                                if mut == 'p3_registered':
                                    z, _ = C.SECANT_REG(W, p + d * u, nmax=40)
                                else:
                                    z, _ = C.needle_secant(W, p + d * u, nmax=40, step=step)
                                err = abs(z - p)
                                last = abs(W.log[-1] - W.log[-2])
                            except (ArithmeticError, ValueError, RuntimeError):
                                err, last = float('inf'), float('inf')
                            barred = bool(barred_at(w, d))
                            ok = bool(err <= bar and last <= BAR_LAST)
                            nbad += barred and not ok
                            rows.append(dict(cand=cid, w=w, step=step, d=d, dir=nm, seed=seed, err=float(err), last=float(last), bar=bar,
                                             barred=barred, ok=ok))
    for cid in L.CANDS:
        for step in steps:
            for w in WIDTHS:
                rs = [r for r in rows if r['cand'] == cid and r['w'] == w and r['step'] == step]
                print('%s %s step %s w %.0e: barred %d/%d ok (of %d runs); reported offsets %s; max err on barred %.2e (bar %.1e)' % (
                    tag, cid, step, w, sum(r['ok'] for r in rs if r['barred']), sum(r['barred'] for r in rs), len(rs),
                    ', '.join('%.0e: %d/%d' % (d, sum(r['ok'] for r in rs if r['d'] == d), sum(r['d'] == d for r in rs)) for d in OFF_REP),
                    max([r['err'] for r in rs if r['barred']] or [float('nan')]), rs[0]['bar']), flush=True)
    print('%s: %d barred runs fail of %d (mutation %s)' % (tag, nbad, sum(r['barred'] for r in rows), mut), flush=True)
    return dict(mode=tag, mutate=mut, rows=rows, nbad=int(nbad), ok=nbad == 0), nbad == 0


def plant2(a):
    """DP2: route 3 with the second point 1e-11 and 1e-12 away, barred where the start is within one needle width of the zero"""
    return plant(a, steps=(1e-11, 1e-12), barred_at=lambda w, d: d <= w * (1 + 1e-9), tag='DP2')


def counts(cid, ends):
    h, rmax = L.box(cid)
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
    cid, mut = a['cand'], a.get('mutate')
    if mut not in (None, 'ell', 'p3_registered'):
        raise SystemExit(f'unknown mutation {mut}')
    star, spec, sig, wp = L.CANDS[cid]
    gate_ok, gate_msg = L.gate_dp()
    print('DP gate:', gate_msg, flush=True)
    if not gate_ok:
        sys.exit(3)
    CP, T, C = load6(star)
    C.use_route3(mut != 'p3_registered')
    ell = 3 if mut == 'ell' else 2
    r1 = L.load_r1(cid)
    w554 = abs(r1['eta'])
    t0 = time.time()
    P, st, v = T.new_problem(spec, ell)
    out = dict(mode='cand', cand=cid, mutate=mut, star=star, spec=spec, ell=ell, rtol=CP.RTOL, sigma_T=sig, eta554=r1['eta'], sig0_554=r1['sig0'],
               box=L.box(cid), ends=[])
    for name, s0 in L.starts(cid):
        t1 = time.time()
        z, r, last, n = T.find_root(P, s0)
        ok_num = bool(np.isfinite(z.real))
        e = dict(start=name, s0=L.cx(s0), s=L.cx(z), absD=float(r), last=float(last), nD=int(n), sec=time.time() - t1,
                 in_box=bool(ok_num and L.in_box(cid, z)))
        out['ends'].append(e)
        print('D1 %s %s s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s (%.0fs)' % (
            cid, name, s0.real, s0.imag, z.real, z.imag, r, last, n, e['in_box'], e['sec']), flush=True)
    if not mut and not any(e['last'] <= BAR_LAST and e['in_box'] and e['absD'] <= T.BAR_D for e in out['ends']):
        # no end met the root bars in B: the same six starts with the second secant point 1e-11 and 1e-12 away (README amendment 3)
        for step in (1e-11, 1e-12):
            for name, s0 in L.starts(cid):
                t1 = time.time()
                W = T.Logged(P)
                try:
                    z, r = C.needle_secant(W, s0, step=step)
                    last = abs(W.log[-1][0] - W.log[-2][0])
                except (ArithmeticError, ValueError, RuntimeError):
                    z, r, last = complex('nan+nanj'), float('inf'), float('inf')
                ok_num = bool(np.isfinite(z.real))
                e = dict(start=name, step=step, s0=L.cx(s0), s=L.cx(z), absD=float(r), last=float(last), nD=len(W.log), sec=time.time() - t1,
                         in_box=bool(ok_num and L.in_box(cid, z)))
                out['ends'].append(e)
                print('D1 %s %s step %.0e s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s (%.0fs)' % (
                    cid, name, step, s0.real, s0.imag, z.real, z.imag, r, last, len(W.log), e['in_box'], e['sec']), flush=True)
    out['counts'] = counts(cid, out['ends'])
    # root of record (README amendment 4): the first end in start order that converged in B with the bars, else without |D|'s
    rec = [e for e in out['ends'] if e['last'] <= BAR_LAST and e['in_box']]
    rec = [e for e in rec if e['absD'] <= T.BAR_D] or rec
    out['root'] = rec[0] if rec else None
    reasons = []
    cls = 'NOT FOUND'
    if rec:
        z = complex(*rec[0]['s'])
        out['pbar'] = L.pbar(z.real)
        pbar_ok = abs(z.imag - sig) <= out['pbar']
        distinct = [e for e in rec if abs(complex(*e['s']) - z) > 1e-9]
        out['distinct_in_box'] = len(distinct)
        if rec[0]['absD'] > T.BAR_D:
            reasons.append('|D| %.2e above %.0e at the root' % (rec[0]['absD'], T.BAR_D))
        if not pbar_ok:
            reasons.append('Im s outside the P bar')
        if mut:
            cls = 'FOUND-CANDIDATE' if not reasons else 'NOT FOUND'
        else:
            # DV: the 8 variants from the root of record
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
            # eta match to B_ETA
            sp554 = 0.0
            try:
                sp554 = float(__import__('json').load(open(L.r1_path(cid)))['rv']['eta_range'])
            except (KeyError, FileNotFoundError):
                reasons.append('no #554 variant range of record')
            beta = max(0.02 * w554, out['dv']['re_range'], sp554)
            out['b_eta'] = beta
            out['re_diff'] = float(abs(z.real - w554))
            if abs(z.real - w554) > beta:
                reasons.append('Re s %.4e differs from |eta_554| %.4e by more than B_ETA %.2e' % (z.real, w554, beta))
            out['sign_resolved'] = bool(out['dv']['re_range'] < z.real / 10 and z.real > 0)
            # DF: the floor at the root
            import indep_ell3_549_noise as N
            pts = [z + 1j * H * (k + 0.5) for k in range(-(FLOOR_PTS // 2), FLOOR_PTS // 2 + 1)]
            D = [P.D(q) for q in pts]
            f = N.fit(pts, D)
            x = np.asarray(pts) - np.mean(pts)
            sb = f['floor'] / np.sqrt(np.sum(np.abs(x) ** 2))
            out['floor'] = dict(floor=f['floor'], sigma_re=f['sigma_re'], sigma_im=f['sigma_im'], slope=L.cx(f['b']), abs_slope=float(abs(f['b'])),
                                sigma_slope=float(sb), valid=bool(sb < abs(f['b'])), position=float(f['floor'] / abs(f['b'])) if abs(f['b']) else float('nan'),
                                n=f['n'], maxres=f['maxres'])
            print('DF %s floor %.3e |slope| %.3e position %.2e valid %s (Re s %.3e)' % (
                cid, f['floor'], abs(f['b']), out['floor']['position'], out['floor']['valid'], z.real), flush=True)
            cls = 'FOUND' if not reasons else 'FOUND-UNRESOLVED'
    out['class'] = cls
    out['reasons'] = reasons
    out['sec'] = time.time() - t0
    print('D1 %s: %s %s counts %s (mutation %s) %.0fs' % (cid, cls, '; '.join(reasons), out['counts'], mut, out['sec']), flush=True)
    return out, cls == ('FOUND-CANDIDATE' if mut else 'FOUND')    # a mutated run must end with the check failing (exit 1)


def ctrl(a):
    mut = a.get('mutate')
    if mut not in (None, 'c_shift'):
        raise SystemExit(f'unknown mutation {mut}')
    CP, T, C = load6('1.30')
    L.setenv('1.10')
    C.use_route3(True)
    rows, ok = [], True
    for star, name, sg, re_k in L.KNOWN:
        spec = 'a%s00' % star
        ref = T.REF[name] if star == '1.30' else complex(re_k, sg)
        bar = 1e-10 if star == '1.30' else 1e-7
        P, st, v = T.new_problem(spec, 2)
        z, r, last, n = T.find_root(P, ref + 1e-7)
        refm = ref + (1e-6 if mut == 'c_shift' else 0)
        d = abs(z - refm)
        good = bool(d <= bar and last <= T.BAR_STEP)
        ok &= good
        rows.append(dict(star=star, name=name, ref=L.cx(refm), s=L.cx(z), diff=float(d), bar=bar, absD=float(r), last=float(last), nD=int(n), ok=good))
        print('DC %s %s s %.10e %.12f ref %.10e %.12f diff %.2e bar %.0e |D| %.2e last %.1e %s' % (
            star, name, z.real, z.imag, refm.real, refm.imag, d, bar, r, last, 'ok' if good else 'FAIL'), flush=True)
    return dict(mode='ctrl', mutate=mut, rows=rows, ok=bool(ok)), ok


def main():
    a = L.args()
    try:
        out, ok = {'plant': plant, 'plant2': plant2, 'cand': cand, 'ctrl': ctrl}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('ell2cand560_d6 %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
