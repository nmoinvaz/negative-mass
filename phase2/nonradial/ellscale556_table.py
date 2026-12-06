"""
Per-series table of the rate of record against l, the ratio rate(l+1)/rate(l) of each step and the issue's expected ratio (sigma R)^2
at the sigma of the higher mode (README, Laws and series). Reads runs/LAW.json; prints a table, checks nothing.

Usage: [I556_RAW=DIR] python ellscale556_table.py
"""
import json
import os

import ellscale556_lib as E

law = json.load(open(os.path.join(E.RAW, 'runs', 'LAW.json')))
rate = law['rate']
print('series    mode      l  sigma_T     Re s          step ratio   (sigma R)^2')
for nm, ids in law['series'].items():
    R = E.R_EDGE[nm.split('-')[0]]
    for k, m in enumerate(ids):
        md = E.MODE[m]
        step = '%.3e' % (rate[m] / rate[ids[k - 1]]) if k else '-'
        exp = '%.3e' % ((md['sigma'] * R) ** 2) if k else '-'
        print('%-8s  %-8s  %d  %.7f  %.4e  %-11s  %s' % (nm, m, md['ell'], md['sigma'], rate[m], step, exp))

print()
print('fits of ln Re s against l over each whole series (max abs ln residual; bar ln 3 = %.2f; README, Laws and series)' % E.B_SERIES)
print('series    n  F1 max   F2 max   FR max   R_eff   FS max   FS slope   pass F1/F2/FR')
for nm, f in law['fits'].items():
    print('%-8s  %d  %-7.2f  %-7.2f  %-7.2f  %-6.2f  %-7.2f  %+-9.2f  %s' % (
        nm, len(f['ids']), f['F1']['max_resid'], f['F2']['max_resid'], f['FR']['max_resid'], f['FR']['R_eff'], f['FS']['max_resid'], f['FS']['b'],
        '/'.join('yes' if f['series_pass'].get(k) else 'no' for k in ('F1', 'F2', 'FR'))))
print()
print('pooled fits with one constant per star (max abs ln residual; bar ln 10 = %.2f)' % E.B_POOL)
print('star  members        F1 max   F2 max')
for star, d in law['pooled'].items():
    for k, lab in (('l23', 'l = 2, 3'), ('l2345', 'l = 2 to 5')):
        print('%-5s %-13s  %-7.2f  %.2f' % (star, lab, d[k]['F1']['max_resid'], d[k]['F2']['max_resid']))
