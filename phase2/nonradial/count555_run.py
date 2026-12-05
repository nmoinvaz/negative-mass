"""#555 on one star: scan the wall-closed mismatch of every wall, then count and sign the trapped modes.

Run: count555_run.py --snap=PATH --ell=L --label=NAME --out=DIR [--mutate=M] [--scan=FILE] [--variant=V]
                     [--lo=0.004] [--margin=0.005] [--step=1e-4]
Writes DIR/NAME_scan.npz (resumable, every 500 points; sigma, mu, fw, open S), DIR/NAME.json (modes, signs, rule, timings).
--mutate is a Star mutation (kappa, swap, ell, ...) or a count555_core mutation (onewall, tol50, need2, tau).  A core mutation
analyses the stored scan given by --scan (no rescan).  Exit 0 when an analysis was written, 2 on an error.
"""
import json
import os
import sys
import time
import traceback

import numpy as np

import count555_core as core
import count555_wall as cw
import realaxis554_star as rs
from realaxis554_check import VARIANTS

CORE_MUTS = ('onewall', 'tol50', 'need2', 'tau')


def scan_star(st, sg, path, log):
    """mu, fw (n, nw) and S (n,) on the grid, resumable."""
    n, nw = len(sg), len(cw.WALLS)
    mu, fw, S = np.full((n, nw), np.nan), np.full((n, nw), np.nan), np.full(n, np.nan + 0j)
    k0 = 0
    if os.path.exists(path):
        d = np.load(path)
        if len(d['sg']) == n and np.allclose(d['sg'], sg, rtol=0, atol=1e-15):
            mu, fw, S, k0 = d['mu'], d['fw'], d['S'], int(d['done'])
            log('resume at %d of %d' % (k0, n))
    t0 = time.time()
    for k in range(k0, n):
        r = cw.wall_pass(st, float(sg[k]))
        mu[k], fw[k], S[k] = r['mu'], r['fw'], r['S']
        if (k + 1) % 500 == 0 or k + 1 == n:
            np.savez(path, sg=sg, mu=mu, fw=fw, S=S, done=k + 1)
            log('scan %d of %d  %.0f s' % (k + 1, n, time.time() - t0))
    return mu, fw, S


def main():
    a = dict(mutate=None, variant=None, scan=None, lo='0.004', margin='0.005', step='1e-4')
    for x in sys.argv[1:]:
        k, v = x[2:].split('=', 1)
        a[k] = v
    t0 = time.time()
    out = dict(label=a['label'], snap=a['snap'], ell=int(a['ell']), mutation=a['mutate'], variant=a['variant'])

    def log(*x):
        print('[%s %6.0fs] ' % (a['label'], time.time() - t0) + ' '.join(str(y) for y in x), flush=True)

    rc = 0
    try:
        star_mut = a['mutate'] if a['mutate'] and a['mutate'] not in CORE_MUTS else None
        core_mut = a['mutate'] if a['mutate'] in CORE_MUTS else None
        kw = VARIANTS[a['variant']] if a['variant'] else {}
        st = rs.Star(a['snap'], ell=int(a['ell']), mut=star_mut, **kw)
        out.update(omega=st.w, one_minus_omega=1 - st.w, r_edge=st.r_edge, rm=st.rm, rfar=st.rfar, Mext=st.M)
        sg = np.arange(float(a['lo']), 1 - st.w - float(a['margin']), float(a['step']))
        path = os.path.join(a['out'], a['label'] + '_scan.npz')
        if core_mut and a['scan']:
            d = np.load(a['scan'])
            sg, mu, fw = d['sg'], d['mu'], d['fw']
            assert int(d['done']) == len(sg), 'stored scan is not complete'
            log('analysing the stored scan', a['scan'])
        else:
            mu, fw, _ = scan_star(st, sg, path, log)
        cache = {}

        def passfn(s):
            k = float(s)
            if k not in cache:
                cache[k] = cw.wall_pass(st, k)
            return cache[k]

        Sfun = lambda sig: np.array([st.scatter(float(s))['S'] for s in sig])
        res = core.analyze_scan(sg, mu, fw, passfn, Sfun, mut=core_mut, log=log)
        out.update(res)
        out['one_minus_omega'] = 1 - st.w
        log('count %d  negative %d  positive %d  undecided %d  shifted-wall control %s' % (
            res['count'], res['n_neg'], res['n_pos'], res['n_undecided'], res['shifted_control']))
    except Exception as e:
        out['error'] = repr(e)
        out['trace'] = traceback.format_exc()
        rc = 2
        log('FAILED', out['error'])
    out['sec'] = time.time() - t0
    json.dump(out, open(os.path.join(a['out'], a['label'] + '.json'), 'w'), indent=1, default=float)
    sys.exit(rc)


if __name__ == '__main__':
    main()
