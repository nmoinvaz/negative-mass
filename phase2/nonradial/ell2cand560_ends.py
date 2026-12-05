"""
Ends of the searches that found no root in B (README of negative-mass-raw I560-rpi5). Reads runs/D1_*.json and runs/I1_*.json,
runs nothing. An unconverged end is not a find; the table says where each start went and how far from converged it stopped.

Usage: [I560_RAW=DIR] python ell2cand560_ends.py
"""
import json
import os

import ell2cand560_lib as L


def load(name):
    p = os.path.join(L.RAW, 'runs', name + '.json')
    return json.load(open(p)) if os.path.exists(p) else None


def main():
    for solver, pre in (('#6', 'D1'), ('#501', 'I1')):
        for c in L.CANDS:
            d = load(f'{pre}_{c}')
            if not d or d['class'] != 'NOT FOUND':
                continue
            sig = L.CANDS[c][2]
            eta = abs(d['eta554'])
            h, rmax = L.box(c)
            print('%s %s: NOT FOUND, counts %s; |eta554| %.4e, box |Im s - sigma_T| <= %.2e, 0 < Re s <= %.2e' % (
                solver, c, d['counts'], eta, h, rmax))
            near = []
            for e in d['ends']:
                re_, im_ = e['s']
                geo = abs(im_ - sig) <= h and 0 < re_ <= rmax
                last = e['last']
                if geo:
                    near.append(re_)
                print('  %-3s %-9s Re s %+.4e  Im s - sigma_T %+.3e  last step %.1e  geometrically in B %s' % (
                    e['start'], ('step %.0e' % e['step']) if 'step' in e else '', re_, im_ - sig, last, geo))
            if near:
                print('  %d of %d ends lie in B, none converged; Re s of those ends: min %.2e max %.2e mean %.2e (|eta554| %.2e)' % (
                    len(near), len(d['ends']), min(near), max(near), sum(near) / len(near), eta))
            else:
                print('  no end lies in B')


if __name__ == '__main__':
    main()
