"""#555 diagnostics of the runs of record (supplementary, declared in README amendment 7; no bar, nothing here changes a result of record).

  miss     for a known zero the rule of record did not return: per wall, the closed frequencies within +-W of its Im s (grid minima of the stored
           scan, each polished by the rule's three-point parabola of mu^2), their offset from Im s and the offset over eta = Re s.
  sens     |sin| of the wall check (count555_check.sin_angle) at sigma + d for d in 0, +-1e-12, +-1e-11, +-1e-10, per wall: the width of the
           closed/open structure at a mode, to read a wall-check value that misses its bar (README amendment 7).
  repol    one member polished again from its stored frequency with finer steps and more rounds (h0 = 1e-8, 10 rounds), with mu and |sin| at the
           result: whether a member whose mu is just inside the bar is a converged zero or a shallow minimum.
  control  the shifted-wall control run through the whole rule (cluster, polish, mu bar, agreement within tol) instead of the clustering alone.

Run: count555_diag.py --repol --snap=1.30 --ell=5 --wall=2 --sigma=0.08624870269485765 --out=FILE.json
     count555_diag.py --sens --snap=1.30 --ell=2 --sigma=0.4618904512282275 --out=FILE.json
     count555_diag.py --run=a1.30_l2 --snap=1.30 --ell=2 --zero=0.01906807:9.926839e-5 [--zero=...] [--width=1e-3] --out=FILE.json
     count555_diag.py --control --runs=a1.30_l2,a1.30_l3,... --out=FILE.json
"""
import json
import os
import sys

import numpy as np

import count555_core as core
import count555_wall as cw
import realaxis554_star as rs

RAW = os.path.expanduser('~/Source/negative-mass-raw')
RUNS = RAW + '/I555-rpi5/runs'
SNAP = {'1.30': RAW + '/I6-mac/stars/snap/star_a1.3000.npz', '1.10': RAW + '/I6-mac/stars/snap/star_a1.1000.npz'}


def load(label):
    d = np.load('%s/%s_scan.npz' % (RUNS, label))
    return d['sg'], d['mu'], d['fw'], json.load(open('%s/%s.json' % (RUNS, label)))


def make_pass(st):
    cache = {}

    def mu_at(s, w):
        k = float(s)
        if k not in cache:
            cache[k] = np.asarray(cw.wall_pass(st, k)['mu'], dtype=float)
        return cache[k][w]
    return mu_at


def miss(label, star, ell, zeros, width):
    sg, mu, fw, run = load(label)
    st = rs.Star(SNAP[star], ell=ell)
    mu_at = make_pass(st)
    h = float(sg[1] - sg[0])
    out = []
    for im_s, re_s in zeros:
        rows = []
        for w in range(mu.shape[1]):
            x, v, _ = core.grid_minima(sg, mu[:, w])
            for xi, vi in zip(x, v):
                if abs(xi - im_s) <= width:
                    xp, shift, used = core.polish(lambda s, w=w: mu_at(s, w) ** 2, xi, h, core.RULE['polish_rounds'])
                    m = float(mu_at(xp, w))
                    rows.append(dict(wall=w, grid=float(xi), vertex=float(vi), polished=float(xp), mu=m, deep=bool(m <= core.RULE['polish_mu']),
                                     offset=float(xp - im_s), offset_over_eta=float((xp - im_s) / re_s)))
        out.append(dict(im_s=im_s, re_s=re_s, width=width, rows=rows))
        print('known zero Im s %.9f  eta = Re s = %.3e  (tol %.0e, polish bar mu <= %.0e)' % (im_s, re_s, core.RULE['tol'], core.RULE['polish_mu']))
        for r in rows:
            print('   wall %d  grid %.6f (vertex %.1e)  polished %.9f  mu %.1e %s  offset %+.2e = %+.2f eta' % (
                r['wall'], r['grid'], r['vertex'], r['polished'], r['mu'], 'deep' if r['deep'] else 'shallow', r['offset'], r['offset_over_eta']))
    return out


def sens(star, ell, sigma):
    import count555_check as ck
    st = rs.Star(SNAP[star], ell=ell)
    out = []
    print('|sin| of the wall check at sigma + d (sigma = %.13f), walls 0..4' % sigma)
    for d in (0.0, 1e-12, -1e-12, 1e-11, -1e-11, 1e-10, -1e-10):
        row = [ck.sin_angle(st, sigma + d, R, k) for R, k in cw.WALLS]
        out.append(dict(d=d, sin=row))
        print('  d %+.0e  %s' % (d, '  '.join('%.2e' % x for x in row)), flush=True)
    return out


def repol(star, ell, wall, sigma):
    import count555_check as ck
    st = rs.Star(SNAP[star], ell=ell)
    mu_at = make_pass(st)
    R, kind = cw.WALLS[wall]
    out = dict(wall=wall, start=sigma, mu_start=float(mu_at(sigma, wall)))
    x, shift, used = core.polish(lambda s: mu_at(s, wall) ** 2, sigma, 1e-8, 10)
    out.update(polished=float(x), last_shift=float(shift), rounds=used, mu=float(mu_at(x, wall)), sin=ck.sin_angle(st, float(x), R, kind))
    # mu along the valley: a closed zero falls to ~1e-12 within the polish; a shallow minimum stays put
    # the var check's own polish (h0 = 1e-6, 5 rounds) from the stored frequency: its shift is what that check reads as a variant deviation
    xv, _, _ = core.polish(lambda s: mu_at(s, wall) ** 2, sigma, 1e-6, 5)
    out['var_polish_shift'] = float(abs(xv - sigma))
    print('var-check polish (h0 1e-6, 5 rounds) from the stored frequency moves it by %.3e' % out['var_polish_shift'])
    out['profile'] = [dict(d=d, mu=float(mu_at(x + d, wall))) for d in (-1e-6, -1e-7, -1e-8, 0.0, 1e-8, 1e-7, 1e-6)]
    print('wall %d  start %.12f mu %.2e -> %.12f mu %.2e (shift %.1e, %d rounds)  |sin| %.2e' % (
        wall, sigma, out['mu_start'], x, out['mu'], shift, used, out['sin']))
    for r in out['profile']:
        print('   d %+.0e  mu %.3e' % (r['d'], r['mu']))
    return out


def control(label):
    sg, mu, fw, run = load(label)
    star = label.split('_')[0][1:]
    ell = int(label.split('_l')[1])
    st = rs.Star(SNAP[star], ell=ell)
    mu_at = make_pass(st)
    rule = core.RULE
    h = float(sg[1] - sg[0])
    cand = []
    for w in range(mu.shape[1]):
        x, v, _ = core.grid_minima(sg, mu[:, w])
        cand.append(x[v <= rule['vmax']])
    res = []
    for sh in core.SHIFTS:
        raw = core.cluster([p + sh[w] for w, p in enumerate(cand)], rule['tol'], rule['need'])
        kept = []
        for c, mem in raw:
            pol = {}
            for w, xs in mem.items():
                x0 = xs - sh[w]
                xp, _, _ = core.polish(lambda s, w=w: mu_at(s, w) ** 2, x0, h, rule['polish_rounds'])
                pol[w] = (xp + sh[w], float(mu_at(xp, w)))
            good = {w: p for w, p in pol.items() if p[1] <= rule['polish_mu']}
            if good:
                med = float(np.median([p[0] for p in good.values()]))
                good = {w: p for w, p in good.items() if abs(p[0] - med) <= rule['tol']}
            if len(good) >= rule['need']:
                kept.append(c)
        res.append(dict(shift=list(sh), raw=len(raw), full_rule=len(kept), raw_centers=[float(c) for c, _ in raw]))
    print('%-9s raw clusters %s  full rule %s' % (label, [r['raw'] for r in res], [r['full_rule'] for r in res]), flush=True)
    return res


def main():
    a = dict(zero=[], width='1e-3', runs='', out=None)
    ctl = sn = rp = False
    for x in sys.argv[1:]:
        if x == '--control':
            ctl = True
            continue
        if x == '--sens':
            sn = True
            continue
        if x == '--repol':
            rp = True
            continue
        k, v = x[2:].split('=', 1)
        if k == 'zero':
            a['zero'].append(v)
        else:
            a[k] = v
    if rp:
        out = repol(a['snap'], int(a['ell']), int(a['wall']), float(a['sigma']))
    elif sn:
        out = sens(a['snap'], int(a['ell']), float(a['sigma']))
    elif ctl:
        out = {lab: control(lab) for lab in a['runs'].split(',')}
    else:
        zs = [tuple(float(t) for t in z.split(':')) for z in a['zero']]
        out = miss(a['run'], a['snap'], int(a['ell']), zs, float(a['width']))
    if a['out']:
        json.dump(out, open(a['out'], 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
