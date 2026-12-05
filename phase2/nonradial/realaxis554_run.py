"""One resonance of a #554 star: pole fit, delay sign and residues from real-frequency scattering (S code in realaxis554_star.py).

Run: realaxis554_run.py --snap=PATH --sig=SIGMA_GUESS --eta=ETA_GUESS --label=NAME --out=FILE [--mutate=M] [--variant=V]
sig and eta are the stored zero (Im s, -Re s); they only start the fit. The result is a JSON with the fit (`res`) or the error.
Exit 0 when an analysis was produced, 2 when the fit failed (a failure is recorded, not hidden).
"""
import json
import sys
import time
import traceback

import numpy as np

import realaxis554_est as est
import realaxis554_star as rs
from realaxis554_check import VARIANTS


def main():
    a = dict(mutate=None, variant=None)
    for x in sys.argv[1:]:
        k, v = x[2:].split('=', 1)
        a[k] = v
    kw = VARIANTS[a['variant']] if a['variant'] else {}
    t0 = time.time()
    out = dict(label=a['label'], snap=a['snap'], sig_guess=float(a['sig']), eta_guess=float(a['eta']), mutation=a['mutate'], variant=a['variant'])
    try:
        st = rs.Star(a['snap'], mut=a['mutate'], **kw)
        out.update(omega=st.w, one_minus_omega=1 - st.w, r_edge=st.r_edge, rm=st.rm, rfar=st.rfar, rrefs=st.rrefs, m=st.m, Mext=st.M)
        cache = {}

        def get(s):
            k = float(s)
            if k not in cache:
                cache[k] = st.scatter(k)
            return cache[k]

        ev = lambda sig: np.array([get(s)['S'] for s in sig])
        Fs = [(lambda j: (lambda sig: np.array([get(s)['a_refs'][j] for s in sig])))(j) for j in range(4)]
        Fs.append(lambda sig: np.array([get(s)['b_ref'] for s in sig]))
        r = est.analyze(ev, Fs, float(a['sig']), float(a['eta']))
        r['R'] = [[z.real, z.imag] for z in r['R']]
        out['res'] = r
        out['below_threshold'] = bool(r['sig0'] < 1 - st.w)
        out['n_evals'] = len(cache)
        rc = 0
    except Exception as e:                      # a failed fit is data (a mutation can break the pole): record it
        out['error'] = repr(e)
        out['trace'] = traceback.format_exc()
        rc = 2
    out['sec'] = time.time() - t0
    json.dump(out, open(a['out'], 'w'), indent=1, default=float)
    if rc == 0:
        r = out['res']
        print('%s eta %.6e spread %.1e sig0 %.12f tau %+d valid %s below_thr %s (%.0fs, %d S)' % (
            a['label'], r['eta'], r['spread'], r['sig0'], r['delay']['sign'], r['delay']['valid'], out['below_threshold'], out['sec'],
            out['n_evals']), flush=True)
    else:
        print('%s FAILED %s' % (a['label'], out['error']), flush=True)
    sys.exit(rc)


if __name__ == '__main__':
    main()
