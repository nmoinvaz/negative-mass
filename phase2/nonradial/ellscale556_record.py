"""
Checks and tables of the l-scaling task, from the runs of negative-mass-raw I556-rpi5 (README there).

Reads runs/*.json and runs/*.rc, runs nothing. Prints one CHECK line per registered check, the scoring SC, the precision
verdicts PV1 to PV3 and the acceptance rows. Exit status 1 if any registered check fails. With --mutate=sigma_shift or
count_plus the scoring is mutated and exit status 1 is the pass (the mutated SC must fail).

Usage: [I556_RAW=DIR] python ellscale556_record.py [--mutate=sigma_shift|count_plus]
"""
import hashlib
import json
import math
import os
import sys

import ellscale556_lib as E

fails = []
KNOWN = [m['id'] for m in E.MODE.values() if m['known'] is not None]
L4_130 = [m['id'] for m in E.modes_of((4,), '1.30')]
REGC = {('1.30', 4): 4, ('1.30', 5): 3, ('1.10', 4): 1, ('1.10', 5): 1}      # #555's registered counts


def load(name):
    p = os.path.join(E.RAW, 'runs', name + '.json')
    return json.load(open(p)) if os.path.exists(p) else None


def rc(name):
    p = os.path.join(E.RAW, 'runs', name + '.rc')
    return int(open(p).read()) if os.path.exists(p) else None


def check(cid, ok, detail=''):
    print('CHECK %-14s %s %s' % (cid, 'PASS' if ok else 'FAIL', detail))
    if not ok:
        fails.append(cid)
    return ok


def fires(base, muts, want=1):
    got = {m: rc(f'{base}_{m}') for m in muts}
    return all(v == want for v in got.values()), ', '.join(f'{m} rc {v}' for m, v in got.items())


def r1_ok(mid):
    d = load(f'R1_{mid}')
    return bool(d and d['r1']['ok'])


def rv_ok(mid):
    d = load(f'R1_{mid}')
    return bool(d and d.get('rv', {}).get('ok'))


def eta(mid):
    d = load(f'R1_{mid}')
    return abs([m for m in d['ladder'] if m['guess'] == E.LADDER[1]][0]['eta']) if d else None


def sigma0(mid):
    d = load(f'R1_{mid}')
    return [m for m in d['ladder'] if m['guess'] == E.LADDER[1]][0]['sig0'] if d else None


def confirmed(mid, mut=None):
    """R1 and RV pass at the mode's sigma_T (README, Scoring); the P bar is re-evaluated at the (mutated) sigma_T"""
    if not (r1_ok(mid) and rv_ok(mid)):
        return False
    st = E.MODE[mid]['sigma'] + (1e-3 if mut == 'sigma_shift' else 0.0)
    return abs(sigma0(mid) - st) <= 20 * eta(mid) + 2e-8


def below(mid):
    d = load(f'R1_{mid}')
    return E.below_floor(d) if d else (False, None)


def pred_sha_ok():
    try:
        sha = hashlib.sha256(open(os.path.join(E.RAW, 'runs', 'PRED.json'), 'rb').read()).hexdigest()
        return sha == open(os.path.join(E.RAW, 'runs', 'PRED.sha')).read().split()[0], sha
    except FileNotFoundError:
        return False, None


def main():
    a = E.args()
    mut = a.get('mutate')
    if mut not in (None, 'sigma_shift', 'count_plus'):
        raise SystemExit(f'unknown mutation {mut}')
    print('record of %s (mutation %s)' % (E.RAW, mut))

    if mut is None:
        # planted checks
        i0, i1 = rc('I'), rc('I_plant')
        check('I', i0 == 0 and i1 == 1, 'I rc %s, --plant polar_solver rc %s' % (i0, i1))
        ok, t = fires('FP', ('exp', 'sign', 'cshift', 'noise'))
        check('FP', rc('FP') == 0 and ok, 'rc %s; mutations: %s' % (rc('FP'), t))
        ok, t = fires('DFP', ('nolin', 'double'))
        check('DFP', rc('DFP') == 0 and ok, 'rc %s; mutations: %s' % (rc('DFP'), t))
        d4, d5 = load('RP_4'), load('RP_5')
        nb = sum(sum(r['barred'] for r in d['rows']) for d in (d4, d5) if d)
        check('RP', bool(d4 and d4['ok'] and d5 and d5['ok']), 'as declared (every ladder member right): l = 4: %s fail, l = 5: %s fail of %d barred cases; '
              'all at w = 1e-13, variant neighbor, guess 1e-6 (README A3)' % (d4 and d4['nbad'], d5 and d5['nbad'], nb))
        ok, t = fires('RPL', ('conj', 'rate2', 'noise', 'dropagree'))
        rl = load('RPL')
        check('RP-L', bool(rl and rl['ok'] and rc('RPL') == 0) and ok, '%s accepted-and-wrong ladders, %s rejected at w >= 1e-11 of %s ladders; mutations: %s' % (
            rl and len(rl['wrong']), rl and len(rl['rejected']), rl and rl['n'], t))
        ok, t = fires('FL', ('floor_off',))
        check('FL', rc('FL') == 0 and ok, 'rc %s; mutations: %s' % (rc('FL'), t))
        dp = load('DP2')
        ok, t = fires('DP2', ('p3_registered',))
        check('DP2', bool(dp and dp['ok'] and dp['nbarred'] > 0) and ok, '%s barred runs fail of %s; mutation: %s' % (dp and dp['nbad'], dp and dp['nbarred'], t))
        dc = load('DC3b')
        ok, t = fires('DC3b', ('c_shift', 'ell'))
        check('DC3', bool(dc and dc['ok']) and ok, '%s; mutations: %s; first run DC3 (sigma_T reference) rc %s, see A2' % (
            dc and ', '.join('%s diff %.2e' % (r['id'], r['diff']) for r in dc['rows']), t, rc('DC3')))
        # RC on the known modes
        bad = [m for m in KNOWN if not r1_ok(m)]
        ok1, t1 = fires('R1_130l3n2', ('c_shift', 'ell', 'qsign'))
        ok2, t2 = fires('R1_130l2n2', ('c_shift', 'ell', 'qsign'))
        check('RC', not bad and ok1 and ok2, 'known modes failing R1: %s; mutations: %s; %s' % (bad or 'none', t1, t2))
        for m in KNOWN:
            d = load(f'R1_{m}')
            if d:
                print('  RC %-8s %s |eta| %.5e known %.5e reasons %s' % (m, 'ok' if d['r1']['ok'] else 'FAIL', eta(m), E.MODE[m]['known'], '; '.join(d['r1']['reasons'])[:120]))
        # REG
        g, sha = pred_sha_ok()
        pre = rc('REG_pre')
        mm = rc('REG_missing')
        check('REG', g and pre == 3 and mm == 3, 'PRED.sha matches %s; REG_pre rc %s; reg_missing rc %s' % (sha and sha[:12], pre, mm))
        # R1 and RV at l = 4, 5
        for m in E.modes_of(E.PRED_ELLS):
            d = load(f'R1_{m["id"]}')
            if d:
                rv = d.get('rv', {})
                print('  R1 %-8s %s |eta| %.5e sigma0-sigma_T %+.2e RV %s range %.2e resolved %s %s' % (
                    m['id'], 'ok' if d['r1']['ok'] else 'FAIL', eta(m['id']), sigma0(m['id']) - m['sigma'], 'ok' if rv.get('ok') else 'FAIL' if rv else '-',
                    rv.get('eta_range', float('nan')), rv.get('resolved'), '; '.join(d['r1']['reasons'])[:100]))
        mods = [m['id'] for m in E.modes_of(E.PRED_ELLS)]
        present = [m for m in mods if load(f'R1_{m}')]
        check('R1', len(present) == len(mods) and all(r1_ok(m) for m in mods), '%d of %d modes run; failing: %s' % (len(present), len(mods), [m for m in present if not r1_ok(m)] or 'none'))
        check('RV', len(present) == len(mods) and all(rv_ok(m) for m in present if r1_ok(m)), 'failing: %s' % ([m for m in present if r1_ok(m) and not rv_ok(m)] or 'none'))
        mutids = [m for m in mods if rc(f'R1_{m}_ell') is not None or rc(f'R1_{m}_qsign') is not None]
        ok = bool(mutids) and all(rc(f'R1_{m}_{k}') == 1 for m in mutids for k in ('ell', 'qsign'))
        check('R1-mut', ok, ', '.join('%s ell rc %s qsign rc %s' % (m, rc(f'R1_{m}_ell'), rc(f'R1_{m}_qsign')) for m in mutids))

    # SC: #555's registered counts. A mode below the S-code floor is 'class undetermined' (neither confirmed nor missed).
    for (star, ell), cnt in REGC.items():
        ids = [m['id'] for m in E.modes_of((ell,), star)]
        want = cnt + (1 if mut == 'count_plus' else 0)
        conf = [i for i in ids if confirmed(i, mut)]
        flo = [i for i in ids if below(i)[0]]
        missed = [i for i in ids if i not in conf and i not in flo]
        check('SC-%s-l%d' % (star, ell), len(ids) == want and not missed, 'registered %d, listed %d, confirmed %d (%s), below floor %d, missed %d (%s)' % (
            want, len(ids), len(conf), ', '.join(conf) or 'none', len(flo), len(missed), ', '.join(missed) or 'none'))
        for i in flo:
            print('  BF %-8s class undetermined: sigma0 %.9f (sigma_T %.9f), |eta| bound %.3e < %.0e' % (i, sigma0(i), E.MODE[i]['sigma'], below(i)[1], E.ETA_FLOOR))
    if mut:
        print('record (mutated): %d SC checks fail' % len(fails))
        sys.exit(1 if fails else 0)
    ok1, t1 = fires('SC', ('sigma_shift', 'count_plus'))
    check('SC-mut', ok1, t1)

    # D roots
    order = sorted([m for m in L4_130 if load(f'R1_{m}')], key=lambda m: -eta(m))
    d1ids = [m for m in order[:2]]
    for m in d1ids:
        d = load(f'D1_{m}')
        if not d:
            check('D1-%s' % m, False, 'not run')
            continue
        z = d.get('root')
        check('D1-%s' % m, d['class'] == 'FOUND', '%s; Re s %s, |eta_554| %.4e; %s' % (d['class'], z and '%.5e' % z['s'][0], eta(m), '; '.join(d['reasons'])[:160]))
        okm, tm = fires('D1_%s' % m, ('ell', 'p3_registered'))
        check('D1-mut-%s' % m, okm, tm)
        if 'floor' in d:
            print('  DF %s floor %.3e position %.2e sign_resolved %s variants range %.2e' % (m, d['floor']['floor'], d['floor']['position'], d.get('sign_resolved'), d['dv']['re_range']))

    # PV
    pj = load('PRED')
    print('PV  mode     PV1(predicted unresolved)  PV2(S code resolved)  PV3(D resolved)')
    need = False
    for m in L4_130:
        p = (pj or {}).get('pred', {}).get(m, {})
        d = load(f'R1_{m}')
        pv2 = bool(d and d.get('rv', {}).get('resolved'))
        d1 = load(f'D1_{m}')
        pv3 = (d1['class'] == 'FOUND' and bool(d1.get('sign_resolved'))) if d1 else None
        need |= (not pv2) or (pv3 is False)
        print('PV  %-8s %-26s %-21s %s' % (m, p.get('unresolved'), pv2, pv3))
    for m in [m['id'] for m in E.modes_of((5,))]:
        p = (pj or {}).get('pred', {}).get(m, {})
        d = load(f'R1_{m}')
        print('PV  %-8s %-26s %-21s %s' % (m, p.get('unresolved'), bool(d and d.get('rv', {}).get('resolved')), 'n/a'))
    print('PV  verdict: l = 4 needs binary128 from the start: %s' % need)

    # LAW
    law = load('LAW')
    if law:
        for f in ('F1', 'F2', 'FR', 'FS'):
            h = law['hold'][f]
            print('PR  %s: %d of %d scored (%d registered) within a factor 3, %d within 10, holds %s' % (f, h['n3'], h['n'], h['n_registered'], h['n10'], h['holds']))
    print('record: %d checks fail: %s' % (len(fails), fails or 'none'))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
