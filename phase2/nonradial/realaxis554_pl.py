"""Planted models for #554: a mass-spring on a string end (PL1) and an oscillator on a string with a wall (PL2).

PL1: eps (m q'' + K q) = T phi_x(0), S = (i sigma T - eps D) / (i sigma T + eps D), D = K - m sigma^2. Exact rate eps T / (2 m).
PL2: wall at 0, oscillator at d, coupling lambda, eps (m q'' + K q) = -lambda phi(d). Exact pole by Newton; g ~ lambda sin(Omega d).
Run: realaxis554_pl.py [--mutate=conj|rate2|noise|branch|window|window3] [--out=file.json]. Exit 1 when a bar fails.
"""
import json
import sys
import time

import numpy as np

import realaxis554_est as est

MUTS = ('conj', 'rate2', 'noise', 'branch', 'window', 'window3')
WIN = {'window': 3e-2, 'window3': 3.0}   # window3 added after `window` missed its bar


# ---------- PL1 ----------
class PL1:
    def __init__(self, eps, variant, mut=None, m=2e8, K=5e7, T=1.0, seed=1):
        self.eps, self.variant, self.mut = eps, variant, mut
        self.m, self.K, self.T = m, K, T
        self.Om = np.sqrt(K / m)
        self.eta = eps * T / (2 * m)
        self.rng = np.random.default_rng(seed)
        self.Tm = T * (0.5 if mut == 'rate2' else 1.0)
        self.neigh = (self.Om + 2e-3) + 1j * (-eps * 5e-5)
        self.nsig = 0.2 if mut == 'noise' else 2e-10

    def S(self, sig):
        sig = np.asarray(sig, dtype=float)
        D = self.m * (self.Om - sig) * (self.Om + sig)
        s = (1j * sig * self.Tm - self.eps * D) / (1j * sig * self.Tm + self.eps * D)
        u = sig - self.Om
        if self.variant == 'bgphase':
            s = s * np.exp(1j * (0.7 + 3 * u - 40 * u ** 2))
        if self.variant == 'neighbor':
            p = self.neigh
            s = s * (sig - np.conj(p)) / (sig - p)
        if self.variant == 'noise' or self.mut == 'noise':
            s = s + self.nsig * (self.rng.standard_normal(s.shape) + 1j * self.rng.standard_normal(s.shape)) / np.sqrt(2)
        if self.mut == 'conj':
            s = np.conj(s)
        return s

    def pole(self):
        e, m, K, T = self.eps, self.m, self.K, self.T
        disc = np.sqrt(complex(-T * T + 4 * e * e * m * K))
        r = [(1j * T + sg * disc) / (2 * e * m) for sg in (1, -1)]
        return [x for x in r if x.real > 0][0]


def run_pl1(mut):
    rows = []
    for eps in (1, -1):
        for var in ('clean', 'noise', 'bgphase', 'neighbor'):
            pl = PL1(eps, var, mut, seed=11 + eps + len(var))
            t0 = time.time()
            r = est.analyze(pl.S, (), pl.Om + 3e-7, 1e-8, window_mut=WIN.get(mut, 0.0))
            ex = pl.pole()
            err = r['eta'] / pl.eta - 1
            gate = abs(r['eta']) > 3 * r['spread']
            ok = abs(err) <= 0.01 and np.sign(r['eta']) == eps and r['delay']['sign'] == eps and r['delay']['valid'] and gate
            rows.append(dict(eps=eps, variant=var, eta_exact=pl.eta, eta_pole_exact=ex.imag, eta=r['eta'], spread=r['spread'], rel_err=float(err),
                             sig0=r['sig0'], sig0_exact=float(ex.real), tau_sign=r['delay']['sign'], tau_valid=r['delay']['valid'],
                             tau_pole=r['delay']['pole'], gate=bool(gate), ok=bool(ok), sec=time.time() - t0))
            print('PL1 eps=%+d %-8s eta %.6e exact %.6e err %+.2e spread %.1e tau %+d valid %s  %s  (%.0fs)' % (
                eps, var, r['eta'], pl.eta, err, r['spread'], r['delay']['sign'], r['delay']['valid'], 'ok' if ok else 'FAIL',
                time.time() - t0), flush=True)
    return rows


# ---------- PL2 ----------
class PL2:
    def __init__(self, eps, x, mut=None, m=1.0, d=2 * np.pi, lam=np.sqrt(5e-7)):
        self.eps, self.m, self.d, self.lam, self.mut = eps, m, d, lam, mut
        self.Om = x * np.pi / d
        self.x = x

    def D(self, s):
        return self.m * (self.Om - s) * (self.Om + s)

    def Delta(self, s):
        return self.eps * self.D(s) * s * np.exp(1j * s * self.d) - self.lam ** 2 * np.sin(s * self.d)

    def dDelta(self, s):
        d, m = self.d, self.m
        dD = -2 * m * s
        e = np.exp(1j * s * d)
        return self.eps * (dD * s * e + self.D(s) * e + 1j * s * d * self.D(s) * e) - self.lam ** 2 * d * np.cos(s * d)

    def S(self, sig):
        s = np.asarray(sig, dtype=float)
        D, d = self.D(s), self.d
        num = self.eps * D * s * np.exp(-1j * s * d) - self.lam ** 2 * np.sin(s * d)
        S = -num / self.Delta(s) * np.exp(2j * s * d)
        return np.conj(S) if self.mut == 'conj' else S

    def q(self, sig):
        s = np.asarray(sig, dtype=float)
        return -2j * self.lam * s * np.exp(1j * s * self.d) * np.sin(s * self.d) / self.Delta(s)

    def qdot(self, sig):
        return 1j * np.asarray(sig, dtype=float) * self.q(sig)

    def eta_lo(self):
        return self.eps * self.lam ** 2 * np.sin(self.Om * self.d) ** 2 / (2 * self.m * self.Om ** 2)

    def pole(self):
        s = self.Om - self.lam ** 2 * np.sin(self.Om * self.d) * np.exp(-1j * self.Om * self.d) / (2 * self.eps * self.m * self.Om ** 2)
        for _ in range(60):
            ds = self.Delta(s) / self.dDelta(s)
            s = s - ds
            if abs(ds) < 1e-16 * abs(s):
                break
        return complex(s)

    def residue(self):
        p = self.pole()
        num = -2j * self.lam * p * np.exp(1j * p * self.d) * np.sin(p * self.d)
        return num / self.dDelta(p)

    def g_lo(self):
        return self.lam * np.sin(self.Om * self.d) / (self.m * self.Om)


def run_pl2(eps, xs, mut, label):
    members, exact = [], []
    for x in xs:
        pl = PL2(eps, x, mut)
        p = pl.pole()
        t0 = time.time()
        r = est.analyze(pl.S, (pl.q, pl.qdot), pl.Om, abs(pl.eta_lo()), window_mut=WIN.get(mut, 0.0))
        r['ref'] = 0
        members.append(r)
        exact.append(dict(x=x, pole=[p.real, p.imag], eta_lo=pl.eta_lo(), g_lo=pl.g_lo(), R=[pl.residue().real, pl.residue().imag]))
        print('PL2 %s eps=%+d x=%.2f pole %.9f%+.4ei est sig0 %.9f eta %.4e (spread %.1e) tau %+d  %.0fs' % (
            label, eps, x, p.real, p.imag, r['sig0'], r['eta'], r['spread'], r['delay']['sign'], time.time() - t0), flush=True)
    out = {}
    for ref in (0, 1):
        for m in members:
            m['ref'] = ref
        outcome, rows, k = est.classify_family(members, unwrap=(mut != 'branch'))
        g = np.array([rr['g'] for rr in rows])
        gl = np.array([e['g_lo'] for e in exact])
        ratio = g / gl
        const = bool(np.all(np.abs(ratio / np.mean(ratio) - 1) <= 0.02)) if np.all(np.sign(ratio) == np.sign(ratio[0])) else False
        eta_ok = all(abs(m['eta'] / (e['pole'][1]) - 1) <= 0.01 for m, e in zip(members, exact) if abs(e['pole'][1]) > 1e-10)
        out[ref] = dict(outcome=outcome, k=k, rows=rows, ratio=[float(x) for x in ratio], const=const, eta_ok=bool(eta_ok))
        print('PL2 %s eps=%+d ref=%d outcome %s k=%d g ratio %s const %s eta_ok %s' % (
            label, eps, ref, outcome, k, np.array2string(ratio, precision=4), const, eta_ok), flush=True)
    for m in members:
        m.pop('R', None)
    return dict(label=label, eps=eps, xs=list(xs), exact=exact, ref=out,
                members=[dict(sig0=m['sig0'], eta=m['eta'], spread=m['spread'], tau=m['delay'], phi0=m['phi0']) for m in members])


def main():
    mut = None
    out = None
    for a in sys.argv[1:]:
        if a.startswith('--mutate='):
            mut = a.split('=', 1)[1]
            assert mut in MUTS, mut
        elif a.startswith('--out='):
            out = a.split('=', 1)[1]
    res = dict(mutation=mut, pl1=run_pl1(mut), pl2=[])
    ok = all(r['ok'] for r in res['pl1'])
    touch_x, ctrl_x = (0.97, 0.99, 1.01, 1.03), (0.80, 0.84, 0.88, 0.92)
    for eps in (1, -1):
        for label, xs, want in (('touch', touch_x, 'O1 TOUCH'), ('control', ctrl_x, 'O2 NO SIGN CHANGE')):
            r = run_pl2(eps, xs, mut, label)
            r['want'] = want
            r['ok'] = bool(r['ref'][0]['outcome'] == want and r['ref'][1]['outcome'] == want and r['ref'][0]['const'] and r['ref'][0]['eta_ok'])
            ok &= r['ok']
            res['pl2'].append(r)
            print('PL2 %s eps=%+d want %s: %s' % (label, eps, want, 'ok' if r['ok'] else 'FAIL'), flush=True)
    res['pass'] = bool(ok)
    if out:
        json.dump(res, open(out, 'w'), indent=1, default=float)
    print('PL', 'PASS' if ok else 'FAIL', 'mutation=%s' % mut, flush=True)
    if mut:
        print('MUTATION', mut, 'FIRED' if not ok else 'MISSED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
