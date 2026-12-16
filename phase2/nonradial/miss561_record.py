"""
Prints every check of README I561-rpi5 from the stored runs (exit status files runs/NAME.rc and the json beside them).

A control is a run whose outcome the README declared: exit 0 for a check that must pass, exit 1 for a mutation that must fire.
A control that did something else is printed MISSED and makes this script exit 1. A result (R1 per star, D1, I1) is printed
with its numbers and verdict; it does not change the exit status, since a negative result is a result.

  python3 miss561_record.py [--raw=DIR]
"""
import json
import os
import sys

import miss561_lib as M

RAW = M.RAW
CANDS = ('L2a', 'L2b', 'L2c', 'L2d')
STARS = ('own', 'col')

CONTROLS = (
    # task 3: stars
    ('B1', 'ident', 0, 'stars identified: omega and M within the bars of #529 and #550'),
    ('B1', 'ident_wrongstar', 1, 'mutation: the wrong star file'),
    ('B1', 'ident_alpha', 1, 'mutation: the star built at the wrong alpha'),
    ('B2', 'herm_col110', 0, 'col 1.10: first-order Hermite check'),
    ('B2', 'herm_col110_dx', 1, 'mutation dx'),
    ('B2', 'conv_col110', 0, 'col 1.10: convergence in the grid'),
    ('B2', 'conv_col110_coarse', 1, 'mutation coarse'),
    ('B2', 'conv_col110_tail', 1, 'mutation tail (amendment A1)'),
    # task 3: real-axis code on the known zeros of each star
    ('RC', 'RC_own', 0, 'own star: the three known l = 2 zeros'),
    ('RC', 'RC_col', 0, 'col star: the three known l = 2 zeros'),
    ('RC', 'RC_own_cshift', 1, 'mutation c_shift'),
    ('RC', 'RC_col_cshift', 1, 'mutation c_shift'),
    # task 3: the eta shift flips L2b and does not flip L2a
    ('ES', 'ES_snap_L2b', 1, 'eta + 1e-9 flips L2b on the snapshot'),
    ('ES', 'ES_own_L2b', 1, 'eta + 1e-9 flips L2b on own'),
    ('ES', 'ES_col_L2b', 1, 'eta + 1e-9 flips L2b on col'),
    ('ES', 'ES_snap_L2a', 0, 'eta + 1e-9 does not flip L2a (eta -2.2e-8)'),
    # task 1
    ('DS', 'DS', 0, '#6 |D| profile at L2b fitted by the needle model'),
    ('DS', 'DS_shuffle', 1, 'mutation shuffle'),
    ('DP', 'DP', 0, 'planted needle recovered from up to 5 w'),
    ('DP', 'DP_step1e-10', 1, 'the registered second point 1e-10 fails the planted case'),
    ('D1', 'D1_ell', 1, 'mutation ell (D at l = 3 must not end FOUND)'),
    # task 2
    ('PD', 'PD', 0, 'planted pole at Im s 0.563 recovered on the three grids'),
    ('PD', 'PD_grid', 1, 'mutation grid (N = 101)'),
    ('PD', 'PD_kappa', 1, 'mutation kappa'),
    ('PD', 'PD_offp', 1, 'mutation offp'),
    ('I1', 'I1_ell', 1, 'mutation ell (l = 3 must not end FOUND)'),
)


def rc(name):
    try:
        return int(open(os.path.join(RAW, 'runs', name + '.rc')).read())
    except (FileNotFoundError, ValueError):
        return None


def js(name):
    try:
        return json.load(open(os.path.join(RAW, 'runs', name + '.json')))
    except (FileNotFoundError, ValueError):
        return None


def scal(d, skip=()):
    return ' '.join('%s=%s' % (k, ('%.6g' % v) if isinstance(v, float) else v)
                    for k, v in d.items() if k not in skip and isinstance(v, (int, float, str, bool, type(None))))


def main():
    bad = 0
    print('CONTROLS (declared outcome, exit status found)')
    for cid, name, want, what in CONTROLS:
        got = rc(name)
        if got is None:
            verdict = 'NOT RUN'
        elif got == want:
            verdict = 'ok'
        else:
            verdict = 'MISSED'
            bad += 1
        print('CHECK %-3s %-20s want %d got %s  %-7s %s' % (cid, name, want, got, verdict, what))
    print()
    print('RESULTS task 3: #554 real-axis code per star (eta < 0 and delay < 0 growing); snapshot eta from #560')
    print('%-4s %-4s %13s %13s %10s %10s %10s %4s  %s' % ('cand', 'star', 'eta', 'snap eta', 'd eta', 'eta range', 'd sigma0', 'tau', 'verdict'))
    for c in CANDS:
        for s in STARS:
            d = js('R1_%s_%s' % (s, c))
            if d is None:
                print('%-4s %-4s not run' % (c, s))
                continue
            ms = d['ladder'][1] if d.get('ladder') else {}
            rv = d.get('rv') or {}
            vs = d.get('vs_snap') or {}
            ok = bool(d.get('r1', {}).get('ok') and rv.get('ok')) and rc('R1_%s_%s' % (s, c)) == 0
            print('%-4s %-4s %13.6e %13.6e %10.2e %10.2e %10.2e %4s  %s%s' % (
                c, s, ms.get('eta', float('nan')), d['snap_eta'], vs.get('d_eta', float('nan')), rv.get('eta_range', float('nan')),
                vs.get('d_sigma0', vs.get('d_sig0', float('nan'))), ms.get('tau_sign'), 'GROWING' if ok else 'NOT',
                '' if ok else ' ' + '; '.join(d.get('r1', {}).get('reasons', []))))
    print()
    for name in ('DS', 'DP', 'DP_step1e-10', 'D1', 'PD', 'PD_grid', 'PD_kappa', 'PD_offp', 'I1'):
        d = js(name)
        if d is None:
            print('RESULT %-14s not run' % name)
            continue
        print('RESULT %-14s rc %s  %s' % (name, rc(name), scal(d)))
        if name in ('D1', 'I1') and d.get('counts'):
            print('       counts %s' % d['counts'])
        if d.get('reasons'):
            print('       reasons: %s' % '; '.join(d['reasons']))
    print()
    print('%d control(s) did not behave as declared' % bad)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    for x in sys.argv[1:]:
        if x.startswith('--raw='):
            RAW = os.path.expanduser(x[6:])
    main()
