"""
#557, tables quoted by the note and the closing comment (README of negative-mass-raw I557-rpi5): reads DIR/<id>.json of
energy557_real.py (nominal run) and prints
  T1  the parts of E as fractions of E at R_E (a fraction above 0 has the sign of E, negative),
  T2  the flux constant L_out / (|W|^2 sigma^2 (l+2)!/(l-2)!) at all modes against 1/(512 pi) = (1/8) (1/(64 pi)),
  T3  the rate at the four l = 3 modes of alpha_0 = 1.30 as 2 f Q, f = L_out/|W|^2 (kinematic), Q = |W|^2/|E| (squared radiative
      amplitude of the outgoing Zerilli wave per unit energy; independent of the normalization of the mode).
  python energy557_table.py --dir=DIR [--out=FILE]
"""
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ellscale556_lib as E5

C512 = 1.0/(512*math.pi)
L3 = ('130l3n1', '130l3n2', '130l3n3', '130l3n4')


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    rec = {m: json.load(open(os.path.join(arg['dir'], m + '.json'))) for m in E5.MODE if os.path.exists(os.path.join(arg['dir'], m + '.json'))}
    rows = sorted(rec.values(), key=lambda o: (o['star'] != '1.30', o['ell'], o['sigma']))
    out = []
    p = out.append
    p('T1  parts of E as fractions of E(<R_E) (E < 0; a positive fraction carries the negative sign)')
    p('%-8s %3s %9s | %11s | %8s %8s %8s %8s | negative parts' % ('id', 'l', 'sigma0', 'E', 'kin', 'grad', 'metric', 'cross'))
    for o in rows:
        e = o['E']
        fr = {k: e[k]/e['E'] for k in ('kin', 'grad', 'metric', 'cross')}
        neg = ','.join(k for k in fr if e[k] < 0)
        p('%-8s %3d %9.5f | %+11.4e | %+8.3f %+8.3f %+8.3f %+8.3f | %s' % (o['id'], o['ell'], o['sigma'], e['E'], fr['kin'], fr['grad'], fr['metric'], fr['cross'], neg))
    p('')
    p('T2  flux constant c = L_out / (|W_in|^2 sigma^2 (l+2)!/(l-2)!), |W_in| = 2 |A_out|; 1/(512 pi) = %.8e' % C512)
    cs = []
    for o in rows:
        W = abs(complex(o['Win'].replace(' ', '')))
        cs.append(o['L_out']/(W**2*o['sigma']**2*math.factorial(o['ell'] + 2)/math.factorial(o['ell'] - 2)))
    cs = np.array(cs)
    p('    %d modes, c in [%.8e, %.8e], c 512 pi - 1 in [%+.1e, %+.1e]' % (len(cs), cs.min(), cs.max(), (cs*512*math.pi - 1).min(), (cs*512*math.pi - 1).max()))
    p('')
    p('T3  l = 3, alpha_0 = 1.30: Re s = 2 f Q  (E < 0, L_e = 4 L_out)')
    p('%-8s %9s | %11s %11s | %11s %11s | %11s  %s' % ('id', 'sigma0', 'f=L/|W|^2', 'f/f(n1)', 'Q=|W|^2/|E|', 'Q/Q(n1)', 'pred Re s', 'pred/pred(n1)'))
    base = None
    for i in L3:
        if i not in rec:
            continue
        o = rec[i]
        W2 = abs(complex(o['Win'].replace(' ', '')))**2
        f, Q = o['L_out']/W2, W2/abs(o['E']['E'])
        base = base or (f, Q, o['Re_s_pred'])
        p('%-8s %9.5f | %11.4e %11.4e | %11.4e %11.4e | %11.4e  %.4e' % (i, o['sigma'], f, f/base[0], Q, Q/base[1], o['Re_s_pred'], o['Re_s_pred']/base[2]))
    txt = '\n'.join(out)
    print(txt)
    if 'out' in arg:
        open(arg['out'], 'w').write(txt + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
