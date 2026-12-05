"""
Checks and tables of the l = 2 candidate search, from the runs of negative-mass-raw I560-rpi5 (README there).

Reads runs/*.json and runs/*.rc, runs nothing. Prints one CHECK line per registered check, the per-candidate acceptance
table, the cross-solver table X and the job table. Exit status 1 if any registered check fails; with --mutate=x_shift,
exit status 1 is the pass (the mutated X must fail).

Usage: [I560_RAW=DIR] python ell2cand560_record.py [--mutate=x_shift]
"""
import json
import os
import sys

import ell2cand560_lib as L

CANDS = list(L.CANDS)
fails = []


def load(name):
    p = os.path.join(L.RAW, 'runs', name + '.json')
    return json.load(open(p)) if os.path.exists(p) else None


def rc(name):
    p = os.path.join(L.RAW, 'runs', name + '.rc')
    return int(open(p).read()) if os.path.exists(p) else None


def check(cid, ok, detail=''):
    print('CHECK %-18s %s %s' % (cid, 'PASS' if ok else 'FAIL', detail))
    if not ok:
        fails.append(cid)
    return ok


def mut_fires(base, muts, need='all'):
    """each mutation job exits 1 (its check fails); returns (ok, text)"""
    got = {m: rc(f'{base}_{m}') for m in muts}
    ok = all(v == 1 for v in got.values()) if need == 'all' else any(v == 1 for v in got.values())
    return ok, ', '.join(f'{m} rc {v}' for m, v in got.items())


def main():
    a = L.args()
    mutx = a.get('mutate') == 'x_shift'
    print('record of %s' % L.RAW)

    # planted
    d = load('RP')
    ok, t = mut_fires('RP', ('conj', 'rate2', 'noise'))
    check('RP', bool(d and d['ok']) and ok, '%s fail of %s cases; mutations: %s' % (d and d['nbad'], d and d['n'], t))
    dp, dpm = load('DP'), load('DP_p3_registered')
    if dp:
        bad = [r for r in dp['rows'] if r['barred'] and not r['ok']]
        print('  DP: %d of %d barred runs fail; failing widths %s, offsets %s' % (
            len(bad), sum(r['barred'] for r in dp['rows']), sorted({r['w'] for r in bad}), sorted({r['d'] for r in bad})))
    check('DP', bool(dp and dp['ok']), 'declared bar, all 216 runs (expected to fail at w = 1e-11, README amendments)')
    g, msg = L.gate_dp()
    check('DP-gate', g, msg)
    if dpm and dp:
        mb = [r for r in dpm['rows'] if r['barred'] and not r['ok'] and r['w'] <= 4e-10]
        check('DP-mutation', len(mb) > 0, 'p3_registered fails %d barred runs at w <= 4e-10 (the unmutated route fails %d there)' % (
            len(mb), len([r for r in dp['rows'] if r['barred'] and not r['ok'] and r['w'] <= 4e-10])))
    d2 = load('DP2')
    ok, t = mut_fires('DP2', ('p3_registered',))
    check('DP2', bool(d2 and d2['ok']) and ok, '%s barred runs fail of %s; mutation: %s' % (
        d2 and d2['nbad'], d2 and sum(r['barred'] for r in d2['rows']), t))
    ok, t = mut_fires('DFP', ('nolin', 'double'))
    check('DFP', rc('DFP') == 0 and ok, 'rc %s; mutations: %s' % (rc('DFP'), t))
    d = load('IP')
    ok, t = mut_fires('IP', ('offp',))
    check('IP', bool(d and d['ok']) and ok, '%s fail of %s runs; mutation: %s' % (d and d['nbad'], d and d['n'], t))

    # measurements
    r1 = {c: load(f'R1_{c}') for c in CANDS}
    check('R1', all(r1[c] and r1[c]['r1']['ok'] for c in CANDS), ', '.join('%s %s' % (c, 'ok' if r1[c] and r1[c]['r1']['ok'] else 'FAIL') for c in CANDS))
    for m, need in (('ell', 'all'), ('qsign', 'any')):
        got = {c: rc(f'R1_{c}_{m}') for c in CANDS}
        fire = [v == 1 for v in got.values()]
        check('R1-mut-' + m, all(fire) if need == 'all' else any(fire), 'rc ' + str(got) + (' (reported, >= 1 of 4)' if need == 'any' else ''))
    check('RV', all(r1[c] and r1[c].get('rv', {}).get('ok') for c in CANDS), ', '.join(
        '%s eta range %.2e' % (c, r1[c]['rv']['eta_range']) for c in CANDS if r1[c] and 'rv' in r1[c]))
    d = load('RC')
    ok, t = mut_fires('RC', ('c_shift',))
    check('RC', bool(d and d['ok']) and ok, 'mutation: ' + t)
    d6 = {c: load(f'D1_{c}') for c in CANDS}
    for m, need in (('ell', 'all'), ('p3_registered', 'any')):
        got = {c: rc(f'D1_{c}_{m}') for c in CANDS}
        fire = [v == 1 for v in got.values()]
        check('D1-mut-' + m, all(fire) if need == 'all' else any(fire), 'rc ' + str(got) + (' (reported)' if need == 'any' else ''))
    d = load('DC')
    ok, t = mut_fires('DC', ('c_shift',))
    check('DC', bool(d and d['ok']) and ok, 'mutation: ' + t)
    d = load('IC')
    ok, t = mut_fires('IC', ('c_shift',))
    check('IC', bool(d and d['ok']) and ok, 'B_STAB2 %s; mutation: %s' % (d and '%.3e' % d['b_stab2'], t))
    i5 = {c: load(f'I1_{c}') for c in CANDS}
    got = {c: rc(f'I1_{c}_ell') for c in CANDS}
    check('I1-mut-ell', all(v == 1 for v in got.values()), 'rc ' + str(got))
    check('I', rc('I') == 0 and rc('I_plant') == 1, 'imports rc %s, planted import rc %s' % (rc('I'), rc('I_plant')))

    # acceptance table
    print('\nACCEPTANCE (Re s and Im s per solver; error bars are spreads over the variants each solver ran)')
    hdr = '%-4s %-24s %-34s %-34s %s' % ('id', '#554 |eta| (spread; RV range)', '#6 class, Re s, Im s', '#501 class, Re s, Im s', 'Z S')
    print(hdr)
    roots, zs, ss = {}, {}, {}
    for c in CANDS:
        star, spec, sig, wp = L.CANDS[c]
        rr, dd, ii = r1[c], d6[c], i5[c]
        m = [x for x in rr['ladder'] if x['guess'] == L.LADDER[1]][0] if rr else None
        s554 = '%.4e (%.1e; %.1e) tau %+d' % (abs(m['eta']), m['spread'], rr['rv']['eta_range'] if 'rv' in rr else float('nan'), m['tau_sign']) if m else 'missing'
        def cell(x):
            if not x:
                return 'missing'
            z = x.get('root')
            return '%s %.4e %.10f' % (x['class'], z['s'][0], z['s'][1]) if z else x['class']
        zok = bool(dd and ii and dd['class'] == 'FOUND' and ii['class'] == 'FOUND')
        sok = bool(zok and dd.get('sign_resolved') and ii.get('sign_resolved'))
        zs[c], ss[c] = zok, sok
        print('%-4s %-24s %-34s %-34s %s %s' % (c, s554, cell(dd), cell(ii), 'Z' if zok else '-', 'S' if sok else '-'))
        roots[c] = dict(m554=m, d6=dd, ip=ii)
    print('\nPer candidate: sigma_T, P bar, Im s - sigma_T, B_ETA, floor')
    for c in CANDS:
        sig = L.CANDS[c][2]
        for nm, x in (('#6', d6[c]), ('#501', i5[c])):
            if x and x.get('root'):
                z = x['root']['s']
                print('%-4s %-5s Im s - sigma_T %+.3e  P bar %.3e  |Re s - |eta554|| %.3e  B_ETA %s  reasons: %s' % (
                    c, nm, z[1] - sig, x.get('pbar', float('nan')), x.get('re_diff', float('nan')), '%.2e' % x['b_eta'] if 'b_eta' in x else '-',
                    '; '.join(x.get('reasons', [])) or 'none'))
            elif x:
                print('%-4s %-5s no root in B; counts %s' % (c, nm, x['counts']))
        f = d6[c] and d6[c].get('floor')
        if f:
            print('%-4s #6 D floor %.3e, |slope| %.3e, position scale %.2e (valid %s); |D| at the root %.2e' % (
                c, f['floor'], f['abs_slope'], f['position'], f['valid'], d6[c]['root']['absD']))
        for nm, x in (('#6', d6[c]), ('#501', i5[c])):
            if x:
                print('%-4s %-5s box counts %s' % (c, nm, x['counts']))

    # X
    print('\nX cross-solver (pairs with a root; |dRe| against the larger B_ETA, |dIm| against the P bar of the first)')
    xfail = []
    for c in CANDS:
        sol = {}
        mm = roots[c]['m554']
        if mm:
            sol['#554'] = (abs(mm['eta']), mm['sig0'], max(0.02 * abs(mm['eta']), 3 * mm['spread']))
        for nm, x in (('#6', d6[c]), ('#501', i5[c])):
            if x and x.get('root') and x['class'] in ('FOUND', 'FOUND-UNRESOLVED'):
                re_, im_ = x['root']['s']
                if mutx and nm == '#501':
                    re_ *= 1.1
                sol[nm] = (re_, im_, x.get('b_eta', 0.0))
        names = list(sol)
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                (r1_, i1_, b1), (r2_, i2_, b2) = sol[names[i]], sol[names[j]]
                dre, dim = abs(r1_ - r2_), abs(i1_ - i2_)
                good = dre <= max(b1, b2) and dim <= L.pbar(r1_)
                if not good:
                    xfail.append((c, names[i], names[j]))
                print('%-4s %-5s vs %-5s dRe %.3e (B_ETA %.2e) dIm %.3e (P bar %.2e) %s' % (
                    c, names[i], names[j], dre, max(b1, b2), dim, L.pbar(r1_), 'ok' if good else 'FAIL'))
    check('X' + ('-mutated' if mutx else ''), not xfail, 'pairs outside bars: %s' % xfail)

    # jobs
    print('\nJOBS (exit status; 0 pass, 1 check failed or reported, 2 crash, 3 gate, 99 skipped, 124 timeout)')
    names = sorted(f[:-3] for f in os.listdir(os.path.join(L.RAW, 'runs')) if f.endswith('.rc'))
    for n in names:
        v = rc(n)
        print('%-26s rc %-3s%s' % (n, v, '  PROBLEM' if v in (2, 3, 99, 124) else ''))
    print('\nZ: %s' % zs)
    print('S: %s' % ss)
    print('FAILED CHECKS: %s' % (', '.join(fails) or 'none'))
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
