"""The registered prediction of #558 (README, section "Registered prediction"): from the neighbors only, before any new-star run.

For each new star the range [lo, hi] of Re s = rho g(alpha)^2, rho = median of eta/g^2 over the neighbors of the family (Re s = -eta),
g(alpha) the signed g (reference 0) of #554's T run interpolated (a) linearly through the two nearest neighbors, (b) by the polynomial
through all neighbors.  Writes runs/PRED.json and runs/PRED.sha.   gzero558_pred.py [--out=DIR]   (exit 0)
"""
import json
import os
import sys

import gzero558_lib as G
import numpy as np
import realaxis554_summary as S


def main():
    a = G.args()
    out = a.get('out', G.RUNS)
    os.makedirs(out, exist_ok=True)
    S.RUNS = os.path.join(G.RAW, 'hist554')
    fam_rows = {}
    for fam in ('c03', 'up'):
        c, _ = S.classify(fam, '')
        if not c['members']:
            raise SystemExit(f'family {fam}: {c["outcome"]}')
        fam_rows[fam] = c
    pred = dict(note='registered before any new-star run; Re s = -eta = rho g^2, rho = median(eta/g^2) over the neighbors', stars={}, families={})
    for fam, c in fam_rows.items():
        al = np.array([float(r['alpha']) for r in c['members']])
        g = np.array([r['g'] for r in c['members']])
        rho = float(np.median([r['eta'] / r['g'] ** 2 for r in c['members']]))
        pred['families'][fam] = dict(alphas=al.tolist(), g=g.tolist(), eta=[r['eta'] for r in c['members']], rho=rho, outcome=c['outcome'], g_zero=c['g_zero'])
    for key, aa in G.STARS.items():
        fam = G.FAM[key]
        f = pred['families'][fam]
        al, g, rho = np.array(f['alphas']), np.array(f['g']), f['rho']
        o = np.argsort(al)
        below, above = [k for k in o if al[k] <= aa], [k for k in o if al[k] > aa]
        i, j = (below[-1], above[0]) if below and above else tuple(np.argsort(np.abs(al - aa))[:2])    # the bracketing pair as in #554's g_zero
        g_lin = float(g[i] + (g[j] - g[i]) * (aa - al[i]) / (al[j] - al[i]))
        c = np.polynomial.polynomial.polyfit(al - al[0], g, len(al) - 1)
        g_poly = float(np.polynomial.polynomial.polyval(aa - al[0], c))
        vals = [-rho * g_lin ** 2, -rho * g_poly ** 2]
        pred['stars'][key] = dict(alpha=aa, family=fam, g_lin=g_lin, g_poly=g_poly, rho=rho, re_s_lin=vals[0], re_s_poly=vals[1], lo=min(vals), hi=max(vals),
                                  includes_zero=bool(g_lin * g_poly <= 0), neighbors_g=dict(zip([f'{x:.4f}' for x in al], g.tolist())),
                                  min_abs_g_neighbors=float(np.min(np.abs(g))), im_s=G.im_interp(key))
    path = os.path.join(out, 'PRED.json')
    json.dump(pred, open(path, 'w'), indent=1)
    open(os.path.join(out, 'PRED.sha'), 'w').write(f'{G.sha256(path)}  PRED.json\n')
    for k, v in pred['stars'].items():
        print(f'{k} alpha {v["alpha"]}: g_lin {v["g_lin"]:+.4e} g_poly {v["g_poly"]:+.4e}  Re s in [{v["lo"]:.3e}, {v["hi"]:.3e}]'
              f'{"  (range includes 0)" if v["includes_zero"] else ""}  Im s {v["im_s"]:.9f}')
    for fam, f in pred['families'].items():
        print(f'family {fam}: rho {f["rho"]:+.4e}, g {np.round(f["g"], 6).tolist()}, g zero {f["g_zero"]}')
    print('PRED written', path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
