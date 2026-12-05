"""#555 planted operator: N point oscillators of energy sign eps_j on a massless string with a Dirichlet end at x = 0.

H = (phi_t^2 + phi_x^2)/2 + sum_j [eps_j (m q_j'^2 + K_j q_j^2)/2 + lam_j q_j phi(d_j)].  With exp(i sigma t) each oscillator is a jump
phi'(d+) - phi'(d-) = kappa_j phi(d_j), kappa_j = -lam_j^2 / (eps_j D_j), D_j = m (Omega_j^2 - sigma^2).  The open S is B/A of the
exterior wave A exp(i sigma x) + B exp(-i sigma x) (A incoming, as in realaxis554_pl.PL2, whose N = 1 case this reproduces).
Closed problem: a wall at R_w (Dirichlet phi = 0 or Neumann phi' = 0), mismatch mu = |phi| or |phi'/sigma| over the norm of
(phi, phi'/sigma) at R_w.  Oscillator j is a trapped mode with the exact count N and energy sign eps_j; its open pole is at
Omega_j + i eta_j, eta_j ~ eps_j lam_j^2 sin^2(Omega_j d_j) / (2 m Omega_j^2) (leading order; no root finder is used).
Two oscillators are tuned onto cavity modes of two walls (one of energy sign -1: a Krein collision, the closed pair leaves the real
axis at that wall; one of sign +1 at another wall), so that the count must survive a wall where a trapped mode is missing.

Run: count555_planted.py [--mutate=drop|epsflip|onewall|tol50|need2|tau|conj|scale] [--out=FILE.json]
     count555_planted.py --set=large [--out=FILE.json]
Exit 0 when every bar holds, 1 when one fails (a mutation must give 1).
--set=large (limit demonstration, README amendment 7): nine oscillators, eta 1e-5 .. 3e-5 (three) and 1e-4 .. 2e-4 (six), the rule unchanged.
Exit 0 when the three small-eta oscillators are found with the right sign and frequency and at least one large-eta oscillator is missed.
"""
import json
import sys
import time

import numpy as np

import count555_core as core
import realaxis554_pl as pl

# wall positions are the tortoise coordinates r - 13 ln(r + 13) of the star's walls (M = -6.5), so no two walls are commensurate
WALLS = tuple((R - 13.0 * np.log(R + 13.0), k) for R, k in ((400.0, 'D'), (530.0, 'N'), (700.0, 'D'), (950.0, 'N'), (1300.0, 'D')))
MUTS = ('drop', 'epsflip', 'onewall', 'tol50', 'need2', 'tau', 'conj', 'scale')
BAR = dict(unimodular=1e-12, pl2=1e-12, p_rel=20.0, p_abs=2e-8)


def cavity(n_guess, R, kind):
    """The free-string closed frequency nearest n_guess: D sin(sigma R) = 0, N cos(sigma R) = 0."""
    if kind == 'D':
        return np.pi * np.round(n_guess * R / np.pi) / R
    return np.pi * (np.round(n_guess * R / np.pi - 0.5) + 0.5) / R


class Planted:
    def __init__(self, osc, mut=None, m=1.0, walls=WALLS):
        self.osc = [dict(o) for o in osc]
        self.m, self.walls, self.mut = m, walls, mut
        if mut == 'drop':
            self.osc.pop(1)
        if mut == 'epsflip':
            self.osc[0]['eps'] *= -1
        self.osc.sort(key=lambda o: o['d'])
        self.x0 = self.osc[-1]['d']

    def kappa(self, o, s):
        return -o['lam'] ** 2 / (o['eps'] * self.m * (o['Om'] ** 2 - s * s))

    def state(self, s):
        ph, dp, x = 0.0, 1.0, 0.0
        for o in self.osc:
            c, sn = np.cos(s * (o['d'] - x)), np.sin(s * (o['d'] - x))
            ph, dp = c * ph + sn / s * dp, -s * sn * ph + c * dp
            dp += self.kappa(o, s) * ph
            x = o['d']
        return ph, dp, x

    def S(self, sig):
        out = []
        for s in np.atleast_1d(np.asarray(sig, dtype=float)):
            ph, dp, x = self.state(s)
            out.append(np.exp(2j * s * x) * (ph + 1j * dp / s) / (ph - 1j * dp / s))
        out = np.array(out)
        if self.mut == 'conj':
            out = np.conj(out)
        if self.mut == 'scale':
            out = out * (1 + 1e-6)
        return out

    def wall_pass(self, s, walls=None):
        """Closed problem as (N+1) x (N+1): unknowns (a, q_1 .. q_N), rows the oscillator equations (scaled by 1 / (2 m Omega_j))
        and the wall condition (D: phi(R) sigma, N: phi'(R)).  mu = its smallest singular value (zero at a closed eigenfrequency)."""
        walls = self.walls if walls is None else walls
        n = len(self.osc)
        base = np.zeros((n + 1, n + 1))
        for j, o in enumerate(self.osc):
            f = 2 * self.m * o['Om']
            base[j, 0] = o['lam'] * np.sin(s * o['d']) / s / f
            base[j, 1 + j] = o['eps'] * self.m * (o['Om'] ** 2 - s * s) / f
            for i in range(j):
                base[j, 1 + i] = o['lam'] * self.osc[i]['lam'] * np.sin(s * (o['d'] - self.osc[i]['d'])) / s / f
        mu = np.empty(len(walls))
        for k, (R, kind) in enumerate(walls):
            M = base.copy()
            fn = np.sin if kind == 'D' else np.cos
            M[n, 0] = fn(s * R)
            for i, o in enumerate(self.osc):
                M[n, 1 + i] = o['lam'] * fn(s * (R - o['d']))
            mu[k] = np.linalg.svd(M, compute_uv=False)[-1]
        return dict(mu=mu, fw=np.full(len(walls), np.nan))

    def eta_lo(self, o):
        return o['eps'] * o['lam'] ** 2 * np.sin(o['Om'] * o['d']) ** 2 / (2 * self.m * o['Om'] ** 2)


def make_osc():
    """Six oscillators; (Omega, eps, eta target).  Energy signs -1 +1 -1 +1 -1 -1: four negative."""
    spec = [(0.0400, -1, 3e-5), (0.1300, +1, 2e-6), (cavity(0.26, WALLS[2][0], 'D'), -1, 1e-7), (0.3900, +1, 5e-7),
            (cavity(0.47, WALLS[3][0], 'N'), -1, 1e-8), (0.5200, -1, 1e-9)]
    osc = []
    for Om, eps, eta in spec:
        d = np.pi / (2 * Om)
        lam = np.sqrt(2 * Om ** 2 * eta / np.sin(Om * d) ** 2)
        osc.append(dict(Om=float(Om), eps=eps, d=float(d), lam=float(lam)))
    return osc


LARGE = [(0.050, -1, 1e-5), (0.120, -1, 2e-5), (0.200, +1, 3e-5), (0.080, -1, 1e-4), (0.160, -1, 1.4e-4), (0.250, -1, 2e-4),
         (0.330, -1, 1e-4), (0.410, -1, 1.4e-4), (0.490, -1, 2e-4)]


def run_large():
    t0 = time.time()
    osc = []
    for Om, eps, eta in LARGE:
        d = np.pi / (2 * Om)
        osc.append(dict(Om=float(Om), eps=eps, d=float(d), lam=float(np.sqrt(2 * Om ** 2 * eta / np.sin(Om * d) ** 2))))
    mdl = Planted(osc)
    sg = np.arange(0.004, 0.62, 1e-4)
    scan = [mdl.wall_pass(s) for s in sg]
    mu = np.array([r['mu'] for r in scan])
    res = core.analyze_scan(sg, mu, np.full(mu.shape, np.nan), mdl.wall_pass, mdl.S, log=lambda *a: None)
    kept = [m for m in res['modes'] if m['kept']]
    rows, used = [], set()
    for (Om, eps, eta) in LARGE:
        bar = BAR['p_rel'] * eta + BAR['p_abs']
        best = min(((abs(m['sigma_T'] - Om), j) for j, m in enumerate(kept) if j not in used), default=(None, None))
        got = best[0] is not None and best[0] <= bar
        if got:
            used.add(best[1])
        rows.append(dict(Om=Om, eps=eps, eta=eta, bar=bar, found=bool(got), dsigma=best[0], sign=kept[best[1]].get('sign') if got else None,
                         n_members=kept[best[1]]['n_members'] if got else None))
        print('  Omega %.4f eps %+d eta %.1e bar %.1e found %s dsigma %s sign %s members %s' % (
            Om, eps, eta, bar, got, None if best[0] is None else '%.2e' % best[0], rows[-1]['sign'], rows[-1]['n_members']), flush=True)
    small = [r for r in rows if r['eta'] <= 3e-5]
    large = [r for r in rows if r['eta'] >= 1e-4]
    ok_small = all(r['found'] and r['sign'] == r['eps'] for r in small)
    n_miss = sum(1 for r in large if not r['found'])
    ok = ok_small and n_miss >= 1
    print('PLANTED-LARGE small-eta found %d of %d (signs right: %s), large-eta missed %d of %d, count %d, control %s, sec %.0f' % (
        sum(r['found'] for r in small), len(small), ok_small, n_miss, len(large), res['count'], res['shifted_control'], time.time() - t0))
    return dict(set='large', rows=rows, small_ok=bool(ok_small), large_missed=n_miss, analysis=res, passed=bool(ok)), ok


def run(mut):
    t0 = time.time()
    osc = make_osc()
    truth = make_osc()
    mdl = Planted(osc, mut)
    rows, ok = {}, True
    # PL-A: the N = 1 model equals realaxis554_pl.PL2 (independent code, same physics)
    sg1 = np.linspace(0.05, 0.9, 400)
    worst = 0.0
    for eps in (1, -1):
        for x in (0.8, 0.97):
            p2 = pl.PL2(eps, x)
            one = Planted([dict(Om=p2.Om, eps=eps, d=p2.d, lam=p2.lam)], mut if mut in ('conj', 'scale') else None)
            worst = max(worst, float(np.max(np.abs(one.S(sg1) - p2.S(sg1)))))
    rows['pl2'] = dict(value=worst, bar=BAR['pl2'], ok=bool(worst <= BAR['pl2']))
    # PL-B: unimodular
    um = float(np.max(np.abs(np.abs(mdl.S(sg1)) - 1)))
    rows['unimodular'] = dict(value=um, bar=BAR['unimodular'], ok=bool(um <= BAR['unimodular']))
    # PL-C: count, energy signs, frequencies
    sg = np.arange(0.004, 0.62, 1e-4)
    scan = [mdl.wall_pass(s) for s in sg]
    mu = np.array([r['mu'] for r in scan])
    fw = np.array([r['fw'] for r in scan])
    res = core.analyze_scan(sg, mu, fw, mdl.wall_pass, mdl.S, mut=mut, log=lambda *a: None)
    kept = [m for m in res['modes'] if m['kept']]
    exp = sorted(truth, key=lambda o: o['Om'])
    match, used = [], set()
    for o in exp:
        eta = abs(mdl.eta_lo(o))
        bar = BAR['p_rel'] * eta + BAR['p_abs']
        best = min(((abs(m['sigma_T'] - o['Om']), j) for j, m in enumerate(kept) if j not in used), default=(None, None))
        got = best[0] is not None and best[0] <= bar
        if got:
            used.add(best[1])
        match.append(dict(Om=o['Om'], eps=o['eps'], eta_lo=float(eta), bar=float(bar), found=bool(got), dsigma=best[0],
                          sign=kept[best[1]].get('sign') if got else None, n_members=kept[best[1]]['n_members'] if got else None))
    n_neg_true = sum(1 for o in truth if o['eps'] < 0)
    c_ok = res['count'] == len(truth) and all(r['found'] for r in match)
    s_ok = res['n_neg'] == n_neg_true and all(r['sign'] == r['eps'] for r in match if r['found'])
    rows['count'] = dict(value=res['count'], expected=len(truth), ok=bool(c_ok))
    rows['signs'] = dict(value=res['n_neg'], expected=n_neg_true, undecided=res['n_undecided'], ok=bool(s_ok and res['n_undecided'] == 0))
    rows['control'] = dict(value=res['shifted_control'], bar=0, ok=bool(max(res['shifted_control']) == 0))
    nm = [r['n_members'] for r in match if r['found']]
    rows['krein'] = dict(value=nm, ok=bool(nm and min(nm) >= 4 and min(nm) == 4 if mut is None else True))
    for k, v in rows.items():
        ok &= v['ok']
        print('PLANTED %-10s %s %s' % (k, 'ok  ' if v['ok'] else 'FAIL', {a: b for a, b in v.items() if a != 'ok'}), flush=True)
    for r in match:
        print('  Omega %.6f eps %+d eta_lo %.2e bar %.2e found %s dsigma %s sign %s members %s' % (
            r['Om'], r['eps'], r['eta_lo'], r['bar'], r['found'], None if r['dsigma'] is None else '%.2e' % r['dsigma'], r['sign'],
            r['n_members']), flush=True)
    print('PLANTED clusters kept %d raw %d  polished-away %d  sec %.0f' % (res['count'], res['n_raw_clusters'],
                                                                           res['n_raw_clusters'] - res['count'], time.time() - t0))
    return dict(mutation=mut, bars=BAR, rows=rows, match=match, analysis=res, passed=bool(ok)), ok


def main():
    mut, out, large = None, None, False
    for a in sys.argv[1:]:
        if a == '--set=large':
            large = True
        elif a.startswith('--mutate='):
            mut = a.split('=', 1)[1]
            assert mut in MUTS, mut
        elif a.startswith('--out='):
            out = a.split('=', 1)[1]
    res, ok = run_large() if large else run(mut)
    if out:
        json.dump(res, open(out, 'w'), indent=1, default=float)
    print('PLANTED', 'PASS' if ok else 'FAIL', 'mutation=%s' % mut, flush=True)
    if mut:
        print('MUTATION', mut, 'FIRED' if not ok else 'MISSED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
