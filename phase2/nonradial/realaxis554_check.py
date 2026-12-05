"""Numerical checks of the #554 star S code (declared in the raw README, I554-rpi5).

  reality   max|Im T| / max|Re T| < 1e-12 of the scaled system
  vacuum    the Zerilli-to-y map propagated by T from r = 110 to 60 agrees with the Zerilli solution on (H0, w1, K), < 1e-9
  wronskian f (Zc Zs' - Zs Zc') = sigma, within 1e-9 (relative)
  converge  S changes by < 1e-8 under r_m (20, 28, 44), r_far (80, 150), Gauss order (6, 10), mesh halving, r00 (1e-3, 5e-3)
Run: realaxis554_check.py [--mutate=moncrief|ell|noreal|outgoing|bgshift] [--out=file.json]. Exit 1 when a bar fails.
"""
import json
import os
import sys
import time

import numpy as np

import realaxis554_star as rs

RAW = os.path.expanduser('~/Source/negative-mass-raw')
STARS = {'1.3000': RAW + '/I6-mac/stars/snap/star_a1.3000.npz', '1.1812': RAW + '/I551-rpi5/stars551/snap/star_a1.1812.npz'}
SIGS = {'1.3000': (0.15, 0.30, 0.45), '1.1812': (0.15, 0.30, 0.42)}
VARIANTS = {'rm20': dict(rm=20.0), 'rm28': dict(rm=28.0), 'rm44': dict(rm=44.0), 'rfar80': dict(rfar=80.0), 'rfar150': dict(rfar=150.0),
            'gauss6': dict(m=6), 'gauss10': dict(m=10), 'mesh_half': dict(hint=0.125, hext=0.25),
            'r00_1e-3': dict(r00=1e-3), 'r00_5e-3': dict(r00=5e-3)}
BAR = dict(reality=1e-12, vacuum=1e-9, wronskian=1e-9, converge=1e-8)


def check_reality(st, sig):
    try:
        for edges in (st._edges_int, st._edges_ext):
            st._T(sig, edges)
    except RuntimeError as e:
        return float(st.last_im), str(e)
    return float(st.last_im), None


def check_vacuum(st, sig, r_hi=110.0, r_lo=60.0):
    (Zc_hi, Zcp_hi), _ = st.zerilli_out(sig, r_hi)
    (Zc_lo, Zcp_lo), _ = st.zerilli_out(sig, r_lo)
    y_hi = st.gw_vector(sig, r_hi, Zc_hi, Zcp_hi)
    y_lo = st.gw_vector(sig, r_lo, Zc_lo, Zcp_lo)
    edges = np.linspace(r_lo, r_hi, int((r_hi - r_lo) / 0.5) + 1)
    P = st._prop(sig, edges)
    y = y_hi.copy()
    for k in range(len(P) - 1, -1, -1):
        y = np.linalg.solve(P[k], y)
    return float(np.linalg.norm((y - y_lo)[:3]) / np.linalg.norm(y_lo[:3]))


def check_wronskian(st, sig):
    out = []
    for r in (40.0, 60.0, 110.0):
        (a, ap), (b, bp) = st.zerilli_out(sig, r)
        out.append(float((1 - 2 * st.M / r) * (a * bp - b * ap) / sig - 1))
    return out


def run(mut):
    res, ok = {}, True
    for tag, path in STARS.items():
        t0 = time.time()
        st = rs.Star(path, mut=mut)
        sigs = SIGS[tag]
        row = {}
        im, err = check_reality(st, sigs[0])
        row['reality'] = dict(value=im, error=err, ok=err is None and im < BAR['reality'])
        try:
            vv = [check_vacuum(st, s) for s in sigs]
            row['vacuum'] = dict(value=vv, ok=bool(max(vv) < BAR['vacuum']))
        except Exception as e:                      # a broken system can fail anywhere: that is a fired check
            row['vacuum'] = dict(value=None, error=repr(e), ok=False)
        try:
            w = [check_wronskian(st, s) for s in sigs]
            row['wronskian'] = dict(value=w, ok=bool(np.max(np.abs(w)) < BAR['wronskian']))
        except Exception as e:
            row['wronskian'] = dict(value=None, error=repr(e), ok=False)
        try:
            base = np.array([st.scatter(s)['S'] for s in sigs])
            row['base_S'] = [complex(x) for x in base]
            conv = {}
            for name, kw in VARIANTS.items():
                v = rs.Star(path, mut=mut, **kw)
                S = np.array([v.scatter(s)['S'] for s in sigs])
                conv[name] = float(np.max(np.abs(S - base)))
            row['converge'] = dict(value=conv, ok=bool(max(conv.values()) < BAR['converge']))
        except Exception as e:                      # a broken system can fail anywhere: that is a fired check
            row['converge'] = dict(value=None, error=repr(e), ok=False)
        row['sec'] = time.time() - t0
        for k in ('reality', 'vacuum', 'wronskian', 'converge'):
            ok &= row[k]['ok']
            v = row[k]['value']
            vs = ('%.2e' % v) if isinstance(v, float) else (str({a: '%.1e' % b for a, b in v.items()}) if isinstance(v, dict) else
                                                           ('err' if v is None else np.array2string(np.array(v), precision=2)))
            print('CHECK %s %-9s %s bar %.0e  %s' % (tag, k, 'ok  ' if row[k]['ok'] else 'FAIL', BAR[k], vs), flush=True)
        res[tag] = row
    return res, ok


def main():
    mut, out = None, None
    for a in sys.argv[1:]:
        if a.startswith('--mutate='):
            mut = a.split('=', 1)[1]
            assert mut in rs.MUTS, mut
        elif a.startswith('--out='):
            out = a.split('=', 1)[1]
    res, ok = run(mut)
    if out:
        json.dump(dict(mutation=mut, bars=BAR, stars=res, passed=bool(ok)), open(out, 'w'), indent=1, default=lambda x: [x.real, x.imag])
    print('CHECK', 'PASS' if ok else 'FAIL', 'mutation=%s' % mut, flush=True)
    if mut:
        print('MUTATION', mut, 'FIRED' if not ok else 'MISSED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
