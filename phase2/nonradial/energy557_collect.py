"""
#557, the numbers of the closing comment from the files of a run of record (README of negative-mass-raw I557-rpi5):
the toy, the gate, the real-axis checks at 21 modes, the mutations and the estimator mutations.
  python energy557_collect.py --raw=DIR [--out=FILE]
"""
import glob
import json
import os
import sys

import numpy as np


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    raw = os.path.expanduser(arg.get('raw', '~/Source/negative-mass-raw/I557-rpi5'))
    out = []
    p = out.append
    p('toy (energy557_plant.py):')
    for m in ('none', 'drop_cross', 'inL', 'noBW'):
        o = json.load(open('%s/toy/toy_%s.json' % (raw, m)))
        cs = o['cases']
        ph = [c for c in cs if c['sg'] == 1]
        p('  %-10s P1 max id %.1e  eta %.1e | P2 err(g0 = 0.1, 0.05, 0.025) %s %% | literal %s | E_phi<0 %s' % (
            m, max(c['id_max'] for c in cs), max(c['eta_max'] for c in cs), ', '.join('%.2f' % (100*c['gr_err']) for c in ph),
            ', '.join('%.4f' % c['lit_ratio'] for c in ph), all(c['E_phi'] < 0 for c in ph)))
    p('gate (energy557_gate.py), max over five radii of abs(2 Re s E + F) / max(abs(2 Re s E), abs(F)), bar 1e-4:')
    for f in sorted(glob.glob(raw + '/gate/gate_*.json')):
        o = json.load(open(f))
        s0, s1 = o['s_stored'], o.get('s_polished', o['s_stored'])
        p('  %-22s max_rel %.2e  %s  s_stored %.9e %+.9ej  s_polished %.9e %+.9ej  |D| %.1e  split %.1e' % (
            os.path.basename(f)[5:-5], o['max_rel'], 'PASS' if o['ok'] else 'FAIL', s0[0], s0[1], s1[0], s1[1], o.get('D_final', float('nan')), o['split_resid']))
    p('real-axis checks over the 21 nominal modes (bars R0 1e-6, jH 1e-10, RM 1e-6, R2 1e-6, split 1e-12):')
    rec = [json.load(open(f)) for f in sorted(glob.glob(raw + '/real/none/*.json'))]
    for k in ('R0', 'jmax_rel', 'RM', 'R2', 'split_resid'):
        v = [(o[k], o['id']) for o in rec]
        p('  %-12s max %.2e at %s' % (k, max(v)[0], max(v)[1]))
    p('  ok_checks %d of %d' % (sum(o['ok_checks'] for o in rec), len(rec)))
    p('field-map mutations at 130l3n1 (must fail):')
    for m in ('swapab', 'c2', 'noH0p', 'noi', 'csign'):
        o = json.load(open('%s/real/%s/130l3n1.json' % (raw, m)))
        p('  %-8s R0 %.1e jH %.1e RM %.1e R2 %.1e  ok_checks %s' % (m, o['R0'], o['jmax_rel'], o['RM'], o['R2'], o['ok_checks']))
    p('estimator mutations at the 12 known modes (A1 count, summary_*.json):')
    for m in ('none', 'Ecut3', 'noBW', 'drop_H0F'):
        s = json.load(open('%s/real/summary_%s.json' % (raw, m)))
        r = [x['ratio'] for x in s['rows'] if x['ell'] in (2, 3)]
        p('  %-9s A1 %2d of %d  O %s  ratio (known modes) min %.3f max %.3f' % (m, s['n_hit'], s['n_known'], s['O'], min(r), max(r)))
    s = json.load(open(raw + '/real/summary_none.json'))
    p('unsettled known mode(s): ' + ', '.join('%s (spread %.2e, ratio %.4f)' % (x['id'], x['spread'], x['ratio']) for x in s['rows'] if x['ell'] in (2, 3) and not x['settled']))
    rows = [x for x in s['rows']]
    p('ratio over the 21 modes: min %.4f max %.4f; l = 4, 5 (9 modes): min %.4f max %.4f' % (
        min(x['ratio'] for x in rows), max(x['ratio'] for x in rows), min(x['ratio'] for x in rows if x['ell'] > 3), max(x['ratio'] for x in rows if x['ell'] > 3)))
    txt = '\n'.join(out)
    print(txt)
    if 'out' in arg:
        open(arg['out'], 'w').write(txt + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
