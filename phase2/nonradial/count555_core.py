"""#555: count of trapped modes below the threshold from a problem closed by reflecting walls, and their energy signs.

The method is independent of the operator.  A pass function gives, at a real frequency sigma, the mismatch mu_w(sigma) of the
problem closed at wall w (the smallest singular value, or an equivalent, of the matched columns; it vanishes at a closed
eigenfrequency).  A trapped mode is a closed eigenfrequency that stays put when the wall moves; a cavity mode moves.

Steps (all declared in the raw README, I555-rpi5):
  1. grid minima of every mu_w, each placed by the vertex of a parabola through mu^2 at three grid points;
     a minimum is a candidate closed eigenfrequency when its vertex value is at most RULE['vmax'];
  2. a cluster is a frequency with a candidate within RULE['tol'] at no fewer than RULE['need'] walls;
  3. each member is polished by three-point vertices of mu^2 at steps h0, h0/10, ...  (a real one-dimensional minimizer on a
     smooth function; no determinant, no complex root finder) and kept when mu at the polished point is at most RULE['polish_mu'];
  4. the cluster stays when at least `need` polished members lie within `tol` of their median;
  5. the energy sign of a cluster is the sign of the open time delay (realaxis554_est.delay_sign) over a ladder of width guesses.
Mutations (`mut`): onewall (one wall only), tol50 (tolerance x 50), need2 (two walls suffice), tau (ladder sign reversed).
"""
import numpy as np

import realaxis554_est as est

RULE = dict(vmax=1e-2, tol=1e-4, need=4, polish_rounds=7, polish_mu=1e-6)
LADDER = tuple(float(10.0 ** k) for k in np.arange(-10.0, -2.99, 0.5))
SHIFTS = ((0.0, 1.1e-3, -0.7e-3, 1.9e-3, -1.3e-3), (0.0, -1.1e-3, 0.9e-3, 2.3e-3, 1.7e-3), (0.0, 0.5e-3, 1.3e-3, -1.7e-3, 2.9e-3))


def grid_minima(sg, mu):
    """Strict interior grid minima of mu on the uniform grid sg: (position, vertex value, index) by a parabola through mu^2."""
    h = sg[1] - sg[0]
    i = np.where((mu[1:-1] < mu[:-2]) & (mu[1:-1] <= mu[2:]))[0] + 1
    f0, fm, fp = mu[i] ** 2, mu[i - 1] ** 2, mu[i + 1] ** 2
    den = fp - 2 * f0 + fm
    x = sg[i] - 0.5 * h * (fp - fm) / den
    v = np.sqrt(np.clip(f0 - 0.125 * (fp - fm) ** 2 / den, 0.0, None))
    return x, v, i


def cluster(pos, tol, need):
    """pos: one array of candidate frequencies per wall.  Returns [(center, {wall: position})] by ascending frequency."""
    seeds = np.sort(np.concatenate([p for p in pos if len(p)])) if any(len(p) for p in pos) else np.array([])
    out = []
    for s in seeds:
        mem = {}
        for w, p in enumerate(pos):
            if len(p):
                j = int(np.argmin(np.abs(p - s)))
                if abs(p[j] - s) <= tol:
                    mem[w] = float(p[j])
        if len(mem) >= need:
            c = float(np.median(list(mem.values())))
            if not any(abs(c - u[0]) < tol for u in out):
                out.append((c, mem))
    return out


def polish(f, x0, h0, rounds):
    """Vertex of f = mu^2 by repeated three-point parabolas with steps h0, h0/10, ...  Returns (x, last shift, rounds used)."""
    x, h, shift, used = float(x0), float(h0), float('nan'), 0
    for _ in range(rounds):
        fm, f0, fp = f(x - h), f(x), f(x + h)
        den = fp - 2 * f0 + fm
        if not den > 0:
            break
        dx = float(np.clip(-0.5 * h * (fp - fm) / den, -h, h))
        x += dx
        shift, used = dx, used + 1
        h *= 0.1
    return x, shift, used


def sign_ladder(Sfun, sig0, etas=LADDER, flip=False, strict=False):
    """Energy sign of the open resonance at sig0: the delay sign of the valid ladder entries when at least two are valid and agree.

    An entry whose far points (sig0 +- 30 eta) leave the open region (sigma >= 1 - omega, where the scattering matrix is undefined and
    the SVD fails) is invalid.  strict re-raises instead."""
    rows = []
    for e in etas:
        try:
            d = est.delay_sign(Sfun, sig0, e)
        except np.linalg.LinAlgError as ex:
            if strict:
                raise
            rows.append(dict(eta_trial=float(e), pole=float('nan'), sign=0, valid=False, error=repr(ex)))
            continue
        rows.append(dict(eta_trial=float(e), pole=d['pole'], sign=-d['sign'] if flip else d['sign'], valid=d['valid']))
    sg = [r['sign'] for r in rows if r['valid']]
    sign = int(sg[0]) if len(sg) >= 2 and len(set(sg)) == 1 else 0
    return sign, rows


def analyze_scan(sg, mu, fw, passfn, Sfun, rule=None, mut=None, ladder=LADDER, log=print):
    """From a stored scan (sg uniform, mu and fw of shape (n, nw)) to the trapped modes.

    passfn(sigma) -> dict(mu=(nw,)) is used for the polishing.  Sfun(array) -> open S, for the sign ladder (None skips it).
    Returns a dict with the clusters, the shifted-wall control and the counts."""
    rule = dict(RULE if rule is None else rule)
    nw = mu.shape[1]
    walls = list(range(nw))
    if mut == 'onewall':
        walls, rule['need'] = [0], 1
    if mut == 'tol50':
        rule['tol'] *= 50
    if mut == 'need2':
        rule['need'] = 2
    h = float(sg[1] - sg[0])
    cand = {}
    for w in walls:
        x, v, i = grid_minima(sg, mu[:, w])
        k = v <= rule['vmax']
        cand[w] = (x[k], v[k], fw[i[k], w] if fw is not None else np.full(k.sum(), np.nan))
    pos = [cand[w][0] for w in walls]
    raw = cluster(pos, rule['tol'], rule['need'])
    nmin = {w: int(len(grid_minima(sg, mu[:, w])[0])) for w in walls}
    # control: the same rule on the candidates with each wall's frequencies displaced by a fixed non-commensurate amount
    ctrl = []
    for sh in SHIFTS:
        ctrl.append(len(cluster([p + sh[w] for w, p in zip(walls, pos)], rule['tol'], rule['need'])))
    cache = {}

    def mu_at(sig, w):
        k = float(sig)
        if k not in cache:
            cache[k] = np.asarray(passfn(k)['mu'], dtype=float)
        return cache[k][w]

    modes = []
    for c, mem in raw:
        pol = {}
        for w, x in mem.items():
            xp, shift, used = polish(lambda s, w=w: mu_at(s, w) ** 2, x, h, rule['polish_rounds'])
            pol[w] = dict(raw=x, sigma=xp, last_shift=shift, rounds=used, mu=float(mu_at(xp, w)))
        good = {w: p for w, p in pol.items() if p['mu'] <= rule['polish_mu']}
        if good:
            med = float(np.median([p['sigma'] for p in good.values()]))
            good = {w: p for w, p in good.items() if abs(p['sigma'] - med) <= rule['tol']}
        keep = len(good) >= rule['need']
        m = dict(center=c, members=pol, n_members=len(good), kept=bool(keep))
        if good:
            ss = np.array([p['sigma'] for p in good.values()])
            m.update(sigma_T=float(np.median(ss)), spread=float(ss.max() - ss.min()), walls=sorted(good))
            fws = [float(fw[int(np.argmin(np.abs(sg - mem[w]))), w]) for w in good] if fw is not None else []
            m['fw_max'] = float(max(fws)) if fws and not np.all(np.isnan(fws)) else float('nan')
        if keep and Sfun is not None:
            sign, rows = sign_ladder(Sfun, m['sigma_T'], ladder, flip=(mut == 'tau'))
            m.update(sign=sign, ladder=rows)
        modes.append(m)
        log('  cluster %.9f sigma_T %s members %s polished %s kept %s sign %s' % (c, m.get('sigma_T'), sorted(mem), m.get('n_members'), keep, m.get('sign')))
    kept = [m for m in modes if m['kept']]
    return dict(rule=rule, mutation=mut, grid=dict(lo=float(sg[0]), hi=float(sg[-1]), step=h, n=len(sg)), n_grid_minima=nmin,
                n_candidates={w: int(len(cand[w][0])) for w in walls}, n_raw_clusters=len(raw), modes=modes, count=len(kept),
                n_neg=sum(1 for m in kept if m.get('sign') == -1), n_pos=sum(1 for m in kept if m.get('sign') == 1),
                n_undecided=sum(1 for m in kept if m.get('sign') == 0), shifted_control=ctrl)
