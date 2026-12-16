"""
#557, acceptance of the real-axis measurement (README of negative-mass-raw I557-rpi5): reads DIR/<id>.json written by
energy557_real.py and applies the checks declared in the README.

  A1  at least 11 of the 12 known l = 2, 3 modes have a settled E (spread <= 10 %), E < 0 and the predicted rate
      L_e / (2 |E|), L_e = 4 L_out, within a factor 3 of the known Re s (1/3 <= ratio <= 3).
  O   at alpha_0 = 1.30, l = 3 the four predicted rates are in the order of the four known rates.
  S   the sign report: the parts of E (kin, grad, metric, cross) with their signs at every mode.
  L   the same count with the literal L_out in place of L_e (reported, not an acceptance).
  P   l = 4, 5: the same ratio, reported (modes with |eta| below 1e-11 are marked below floor).
Exit 0 when A1 and O hold on complete input, 1 when not, 2 on a crash.
  python energy557_summary.py --dir=DIR [--out=PREFIX]
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ellscale556_lib as E5

NEED, SPREAD, FACTOR = 11, 0.10, 3.0
O_IDS = ('130l3n1', '130l3n2', '130l3n3', '130l3n4')


def sgn(x):
    return '-' if x < 0 else '+'


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    rec = {}
    for mid in E5.MODE:
        f = os.path.join(arg['dir'], mid + '.json')
        if os.path.exists(f):
            rec[mid] = json.load(open(f))
    known = [m for m in E5.MODE.values() if m['ell'] in (2, 3)]
    missing = [m['id'] for m in known if m['id'] not in rec]
    rows = []
    for mid, o in rec.items():
        e = o['E']
        settled = o['E_spread_rel'] <= SPREAD
        ok_r = e['E'] < 0 and 1/FACTOR <= o['ratio'] <= FACTOR
        ok_l = e['E'] < 0 and 1/FACTOR <= o['ratio_literal'] <= FACTOR
        rows.append(dict(id=mid, ell=o['ell'], star=o['star'], sigma=o['sigma'], Re_s=o['Re_s_known'], below_floor=abs(o['eta_known']) < E5.ETA_FLOOR,
                         E=e['E'], signs=''.join(sgn(e[k]) for k in ('kin', 'grad', 'metric', 'cross')), kin=e['kin'], grad=e['grad'],
                         metric=e['metric'], cross=e['cross'], L_out=o['L_out'], pred=o['Re_s_pred'], ratio=o['ratio'], literal=o['ratio_literal'],
                         spread=o['E_spread_rel'], settled=bool(settled), checks=o['ok_checks'], hit=bool(settled and ok_r and o['ok_checks']),
                         hit_literal=bool(settled and ok_l and o['ok_checks']), R_E=o['R_E']))
    rows.sort(key=lambda r: (r['star'] != '1.30', r['ell'], r['sigma']))
    print('%-8s %3s %9s %10s | %11s %-4s %7s | %10s %10s %7s %7s %6s | %s' % (
        'id', 'l', 'sigma0', 'Re s', 'E(R_E)', 'kghm', 'spread', 'L_out', 'pred', 'ratio', 'literal', 'checks', 'hit'))
    for r in rows:
        print('%-8s %3d %9.5f %10.3e | %+11.4e %-4s %7.1e | %10.3e %10.3e %7.3f %7.3f %6s | %s%s' % (
            r['id'], r['ell'], r['sigma'], r['Re_s'], r['E'], r['signs'], r['spread'], r['L_out'], r['pred'], r['ratio'], r['literal'],
            'ok' if r['checks'] else 'FAIL', 'HIT' if r['hit'] else 'miss', ' (below floor)' if r['below_floor'] else ''))
    by = {r['id']: r for r in rows}
    kn = [by[m['id']] for m in known if m['id'] in by]
    n_hit, n_lit = sum(r['hit'] for r in kn), sum(r['hit_literal'] for r in kn)
    a1 = not missing and n_hit >= NEED
    print('\nA1  known l = 2, 3 modes with predicted/known rate in [1/3, 3], E < 0, E settled: %d of %d (need %d)  -> %s' % (
        n_hit, len(kn), NEED, 'PASS' if a1 else 'FAIL'))
    print('L   same count with the literal L_out (no factor 4): %d of %d' % (n_lit, len(kn)))
    o_ok = all(i in by for i in O_IDS)
    if o_ok:
        kr = [by[i]['Re_s'] for i in O_IDS]
        pr = [by[i]['pred'] for i in O_IDS]
        order = list(np.argsort(pr)[::-1]) == list(np.argsort(kr)[::-1])
        print('O   alpha_0 = 1.30, l = 3: known %s  predicted %s  -> %s' % (
            ' > '.join('%s %.2e' % (i[-2:], k) for i, k in zip(O_IDS, kr)), ' , '.join('%.2e' % x for x in pr), 'PASS' if order else 'FAIL'))
    else:
        order = False
        print('O   input incomplete -> FAIL')
    done = [r for r in rows if r['ell'] in (4, 5)]
    if done:
        print('P   l = 4, 5: %d modes, ratio in [1/3, 3] at %d (below floor: %d)' % (
            len(done), sum(1 for r in done if r['settled'] and r['E'] < 0 and 1/FACTOR <= r['ratio'] <= FACTOR), sum(r['below_floor'] for r in done)))
    neg = {k: sum(1 for r in rows if r[k] < 0) for k in ('E', 'kin', 'grad', 'metric', 'cross')}
    print('S   negative at R_E, of %d modes: %s' % (len(rows), ', '.join('%s %d' % kv for kv in neg.items())))
    if missing:
        print('missing records for known modes:', ', '.join(missing))
    if 'out' in arg:
        json.dump(dict(rows=rows, A1=bool(a1), n_hit=n_hit, n_known=len(kn), n_literal=n_lit, O=bool(order), missing=missing, negative=neg),
                  open(arg['out'] + '.json', 'w'), indent=1)
    return 0 if (a1 and order) else 1


if __name__ == '__main__':
    try:
        sys.exit(main(sys.argv[1:]))
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(2)
