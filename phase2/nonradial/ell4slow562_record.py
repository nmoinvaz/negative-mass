"""
Reads the runs of negative-mass-raw I562-rpi5 and prints every number the closing comment and the note quote.
  python3 ell4slow562_record.py > ell4slow562_output.txt
Exit 0 when every criterion of the raw README holds, 1 when one fails or a run is missing, 2 on a crash.
"""
import json
import os
import sys

RAW = os.path.expanduser(os.environ.get('I562_RAW', '~/Source/negative-mass-raw/I562-rpi5'))
MODES = ('130l4n3', '130l4n4')
REL = (0.5, 1.0, 2.0, 5.0)
RE_DIRS, IM_DIRS = ('+Re', '-Re'), ('+Im', '-Im')
JOBS = ('DP3', 'DP3_p3_registered', 'DP3_step1e-7', 'DP3_noise', 'D1_130l4n3', 'D1_130l4n4', 'DS_130l4n3', 'DS_130l4n4',
        'D1_130l4n3_p3_registered', 'D1_130l4n4_p3_registered', 'D1_130l4n3_ell', 'D1_130l4n4_ell',
        'DS_130l4n3_shuffle', 'DS_130l4n4_shuffle', 'D2_130l4n3', 'D2_130l4n4')


def load(name):
    p = os.path.join(RAW, 'runs', name + '.json')
    return json.load(open(p)) if os.path.exists(p) else None


def rc(name):
    p = os.path.join(RAW, 'runs', name + '.rc')
    return int(open(p).read()) if os.path.exists(p) else None


def frac(rows):
    return '%d/%d' % (sum(r['ok'] for r in rows), len(rows))


def dp3_map(d):
    rows = d['rows']
    print('DP3 success map (all modes, both Re s, 3 seeds): per cell Re / Im / diagonal starts, a of b runs succeed')
    for w in sorted({r['w'] for r in rows}, reverse=True):
        for step in sorted({r['step'] for r in rows}, reverse=True):
            cells = []
            for rel in REL:
                rs = [r for r in rows if r['w'] == w and r['step'] == step and r['rel'] == rel]
                re = [r for r in rs if r['dir'] in RE_DIRS]
                im = [r for r in rs if r['dir'] in IM_DIRS]
                dg = [r for r in rs if r['dir'] not in RE_DIRS + IM_DIRS]
                cells.append('%gw: %s / %s / %s' % (rel, frac(re), frac(im), frac(dg)))
            print('  w %.0e step %.0e%s | %s' % (w, step, ' (step > w)' if step > w * (1 + 1e-9) else '', ' | '.join(cells)))


def dp3(d, tag):
    rows = d['rows']
    bar = [r for r in rows if r['barred']]
    print('%s: %d runs, %d barred; PB1 %d/%d fail; PB2 %d/%d fail; exit %s' % (tag, len(rows), len(bar), d['pb1_bad'], d['pb1_n'], d['pb2_bad'],
                                                                         d['pb2_n'], rc(tag)))
    for step in sorted({r['step'] for r in rows}, reverse=True):
        b = [r for r in bar if r['step'] == step]
        print('  barred runs failing at step %.0e: %d of %d' % (step, sum(not r['ok'] for r in b), len(b)))
    return d['pb1_bad'] == 0 and d['pb2_bad'] == 0


def d1(mid, name, mut=None):
    d = load(name)
    if d is None:
        print('%s: not run (exit %s)' % (name, rc(name)))
        return None
    print('%s: class %s, mutation %s, exit %s, %.0f s, %s' % (name, d['class'], mut, rc(name), d['sec'], d.get('gate', '')))
    for e in d['ends']:
        s = complex(*e['s'])
        print('  %s%s s0 %.4e %.12f -> s %.10e %.14f |D| %.2e last %.1e nD %d in_box %s' % (
            e['start'], ' step %.0e' % e['step'] if 'step' in e else '', e['s0'][0], e['s0'][1], s.real, s.imag, e['absD'], e['last'], e['nD'], e['in_box']))
    print('  counts %s' % d['counts'])
    if d.get('root'):
        s = complex(*d['root']['s'])
        print('  root %s: Re s %.6e Im s %.14f |D| %.2e last %.1e; |Im s - sigma_T| %.3e (P bar %.3e); distinct in box %s' % (
            d['root']['start'], s.real, s.imag, d['root']['absD'], d['root']['last'], abs(s.imag - d['sigma_T']), d.get('pbar', float('nan')),
            d.get('distinct_in_box')))
    if 'dv' in d:
        print('  DV spread %.2e (bar %.0e) Re s range %.2e bad %s; B_ETA %.2e |Re s - |eta_554|| %.2e; sign resolved %s' % (
            d['dv']['spread'], d['dv']['bar'], d['dv']['re_range'], d['dv']['bad_variants'], d['b_eta'], d['re_diff'], d['sign_resolved']))
        f = d['floor']
        print('  DF floor %.3e |slope| %.3e position %.2e valid %s' % (f['floor'], f['abs_slope'], f['position'], f['valid']))
    if d['reasons']:
        print('  reasons: %s' % '; '.join(d['reasons']))
    return d


def ds(mid, name):
    d = load(name)
    if d is None:
        print('%s: not run (exit %s)' % (name, rc(name)))
        return None
    f, fl = d['fit'], d['floor']
    print('%s: fit %s, exit %s, mutation %s' % (name, 'ok' if f['ok'] else 'FAIL', rc(name), d['mutate']))
    print('  w %.3e p-zc %.3e%+.3ei |K| %.3e rms %.3f (bar 0.3) K/P3_K %.3g noise/K %.2e (plant 3e-5)' % (
        f['w'], f['p_off'][0], f['p_off'][1], f['K_abs'], f['rms'], f.get('K_over_P3K', float('nan')), f.get('noise_rel', float('nan'))))
    if d['mutate'] is None:
        print('  floor %.3e |slope| %.3e |a| %.3e position %.2e' % (fl['floor'], fl['abs_slope'], abs(complex(*fl['a'])), fl['position']))
        rep = [complex(*z) for z in d['repeats']]
        print('  repeats at the pole: %s' % ', '.join('%.4e' % abs(z) for z in rep))
        for dr in ('+Re', '-Re', '+Im', '-Im'):
            print('  |D| %s: %s' % (dr, ' '.join('%.0e:%.1e' % (p['d'], abs(complex(*p['D']))) for p in d['profile'] if p['dir'] == dr)))
    return d


def main():
    ok = True
    print('# I562 record (negative-mass-raw I562-rpi5)')
    print('\n## Runs and exit codes')
    for j in JOBS:
        print('%-26s exit %s' % (j, rc(j)))
    print('\n## DP3: planted needles')
    p = load('DP3')
    if p is None:
        sys.exit(1)
    dp3_map(p)
    pass3 = dp3(p, 'DP3')
    print('DP3 Re s > 0 among recovered runs at Re s 1e-12: %d of %d' % (
        sum(r['re_pos'] for r in p['rows'] if r['ok'] and r['re'] == 1e-12), sum(r['ok'] for r in p['rows'] if r['re'] == 1e-12)))
    print('DP3 runs with an iterate at Re s < 0: %d of %d; barred %d' % (sum(r['min_re'] < 0 for r in p['rows']), len(p['rows']),
                                                                    sum(r['min_re'] < 0 and r['barred'] for r in p['rows'])))
    fires = {}
    for m in ('p3_registered', 'step1e-7', 'noise'):
        d = load('DP3_' + m)
        fires[m] = d is not None and not d['ok']
        if d:
            dp3(d, 'DP3_' + m)
    print('DP3 mutations fire: %s' % fires)
    print('DP3 gate met (DP3 passes and all three mutations fail): %s' % (pass3 and all(fires.values())))
    ok &= pass3 and all(fires.values())

    print('\n## D1: #6 D with route 3 (gate: %s)' % ('met' if pass3 and all(fires.values()) else 'NOT met, waived'))
    cls = {}
    for mid in MODES:
        d = d1(mid, 'D1_' + mid)
        cls[mid] = d['class'] if d else None
    a1 = all(cls[m] == 'FOUND' for m in MODES)
    print('A1 both roots FOUND: %s %s' % (a1, cls))
    ok &= a1
    print('\n## D1 mutations')
    reg = {}
    for mid in MODES:
        d = d1(mid, 'D1_%s_p3_registered' % mid, 'p3_registered')
        reg[mid] = rc('D1_%s_p3_registered' % mid)
    a2 = any(v == 1 for v in reg.values())
    print('A2 p3_registered exits 1 on at least one mode: %s %s' % (a2, reg))
    ok &= a2
    ell = {}
    for mid in MODES:
        d1(mid, 'D1_%s_ell' % mid, 'ell')
        ell[mid] = rc('D1_%s_ell' % mid)
    print('ell control exits 1 at both modes: %s %s' % (all(v == 1 for v in ell.values()), ell))
    ok &= all(v == 1 for v in ell.values())

    print('\n## DS: |D| profile and needle fit')
    dsfit = {}
    for mid in MODES:
        d = ds(mid, 'DS_' + mid)
        dsfit[mid] = bool(d and d['fit']['ok'])
    for mid in MODES:
        ds(mid, 'DS_%s_shuffle' % mid)
        print('  shuffle exit %s (vacuous if the unshuffled fit fails: %s)' % (rc('DS_%s_shuffle' % mid), not dsfit[mid]))
    sh = [rc('DS_%s_shuffle' % m) for m in MODES]
    print('DS fits ok: %s; shuffle fires: %s' % (dsfit, sh))

    print('\n## DS width from the plateau: w ~ K_plateau / |slope|')
    for mid in MODES:
        d = load('DS_' + mid)
        if d is None:
            continue
        fl = d['floor']
        pl = sorted(abs(complex(*q['D'])) for q in d['profile'] if q['d'] >= 1e-6)
        plateau = pl[len(pl) // 2]
        print('%s: plateau (median |D| at offsets >= 1e-6) %.3e, |slope| %.3e -> plateau/|slope| %.3e (an estimate, not a fit)' % (
            mid, plateau, fl['abs_slope'], plateau / fl['abs_slope']))

    print('\n## Refit (README Amendment 2): planted A (w 5e-8), B (w 4e-10), then the real profiles')
    rp = {}
    for mid in MODES:
        for tag, name in (('wide grid', 'RP_' + mid), ('narrow grid, mutation', 'RP_%s_narrow' % mid)):
            d = load(name)
            if d is None:
                print('%s: not run (exit %s)' % (name, rc(name)))
                continue
            for r in d['rows']:
                f = r['fit']
                print('%s (%s): plant %s w %.1e K %.1e -> %s, fit w %.3e |K| %.3e K_plateau %.3e rms %.3f' % (
                    name, tag, r['plant']['name'], r['plant']['w'], r['plant']['K'], 'recovered' if f['ok'] else 'NOT recovered',
                    f['w'], f['K_abs'], f.get('K_plateau', float('nan')), f['rms']))
            if name.endswith('narrow'):
                continue
            rp[mid] = all(r['fit']['ok'] for r in d['rows'])
    print('RP planted fits recovered at both widths: %s' % rp)
    for mid in MODES:
        for name in ('RF_' + mid, 'RF_%s_shuffle' % mid):
            d = load(name)
            if d is None:
                print('%s: not run (exit %s)' % (name, rc(name)))
                continue
            f = d['fit']
            print('%s: fit %s, exit %s, w %.3e |K| %.3e rms %.3f; vacuous %s' % (
                name, 'ok' if f['ok'] else 'FAIL', rc(name), f['w'], f['K_abs'], f['rms'], 'True (the fit fails unmutated)' if name.endswith('shuffle') and not rp.get(mid) else 'False'))
    print('A refit that fails its planted check is not a measurement of w: report the RF rows as unmeasured.')

    print('\n## D2')
    for mid in MODES:
        if load('D2_' + mid) is None and rc('D2_' + mid) is None:
            print('D2_%s: not run' % mid)
        else:
            d1(mid, 'D2_' + mid)
    print('\nall criteria met: %s' % ok)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    try:
        main()
    except SystemExit:
        raise
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(2)
