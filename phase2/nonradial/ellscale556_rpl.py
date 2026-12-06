"""
RP-L: the ladder verdict of R1 applied to the rows of a planted run (README of negative-mass-raw I556-rpi5, amendment A3).

  python ellscale556_rpl.py --src=RP_4 [--src=RP_5 ...] [--mutate=dropagree] [--out=FILE]

A (mode, width, sign, variant) group has the three ladder guesses. The ladder is accepted when every member has a valid delay,
|eta| > 3 spread and sign(eta) = tau_sign, and the three eta agree within ETA_AGREE (R1's rule; the P bar needs a position the
planted rows do not store and is covered by RC). An accepted ladder is right when its middle eta is within EPS_BAR of the plant
with the planted sign. Bars, on the barred widths only: (a) no accepted ladder is wrong; (b) no ladder is rejected at widths
1e-5, 1e-8, 1e-11. Reported without a bar: rejections at 1e-13. --mutate=dropagree accepts on the first member alone, which must
fail (a). Exit 0 when both bars hold, 1 otherwise (a mutated run must exit 1).
"""
import os
import sys

import numpy as np

import ellscale556_lib as E

W_BQ = (1e-5, 1e-8, 1e-11)         # bar (b)


def member_ok_p(r):
    return bool('error' not in r and r['tau_valid'] and abs(r['eta']) > 3 * r['spread'] and np.sign(r['eta']) == r['tau_sign'])


def ladder_rows(rows, mut=None):
    groups = {}
    for r in rows:
        groups.setdefault((r['id'], r['w'], r['eps'], r['variant']), []).append(r)
    out = []
    for (mid, w, eps, var), g in groups.items():
        g = sorted(g, key=lambda r: -r['guess'])
        if len(g) != len(E.LADDER) or any('error' in r for r in g):
            acc = False
        elif mut == 'dropagree':                    # the first member alone, no agreement rule
            acc = member_ok_p(g[0])
        else:
            acc = all(member_ok_p(r) for r in g) and all(abs(r['eta'] / g[0]['eta'] - 1) <= E.ETA_AGREE for r in g)
        mid_row = g[0] if mut == 'dropagree' else g[1] if len(g) > 1 else g[0]
        right = bool(acc and 'error' not in mid_row and abs(mid_row['eta'] / mid_row['eta_plant'] - 1) <= E.EPS_BAR
                     and np.sign(mid_row['eta']) == eps and mid_row['tau_sign'] == eps)
        out.append(dict(id=mid, w=w, eps=eps, variant=var, accepted=bool(acc), right=right, barred=bool(g[0]['barred'])))
    return out


def main():
    a = E.args()
    srcs = [s for s in sys.argv[1:] if s.startswith('--src=')]
    mut = a.get('mutate')
    if mut not in (None, 'dropagree'):
        raise SystemExit(f'unknown mutation {mut}')
    rows = []
    for s in srcs:
        d = E.load_json(os.path.join(E.RAW, 'runs', s.split('=', 1)[1] + '.json'))
        rows += d['rows']
    L = ladder_rows(rows, mut)
    wrong = [r for r in L if r['barred'] and r['accepted'] and not r['right']]
    rej = [r for r in L if r['barred'] and r['w'] in W_BQ and not r['accepted']]
    print('RP-L: %d ladders, %d barred; accepted and wrong %d; rejected at w >= 1e-11 %d' % (len(L), sum(r['barred'] for r in L), len(wrong), len(rej)))
    for w in sorted({r['w'] for r in L}, reverse=True):
        s = [r for r in L if r['w'] == w]
        print('  w %.0e %s: accepted and right %d, accepted and wrong %d, rejected %d of %d' % (
            w, 'barred' if s[0]['barred'] else 'reported', sum(r['accepted'] and r['right'] for r in s), sum(r['accepted'] and not r['right'] for r in s),
            sum(not r['accepted'] for r in s), len(s)))
    ok = not wrong and not rej
    out = dict(mode='rpl', mutate=mut, srcs=srcs, n=len(L), wrong=wrong, rejected=rej, ok=ok, ladders=L)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ellscale556_rpl: %s (mutation %s)' % ('PASS' if ok else 'FAIL', mut), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
