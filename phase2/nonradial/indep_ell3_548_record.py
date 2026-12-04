"""
#548: checks and tables, from the logs of negative-mass-raw I547-rpi5 (read only) and I548-rpi5.

Implements the checks declared in the README of I548-rpi5 before any run of record: GRID, K/SZ/NK and N (step 1, the 58 starts
that #547's cap left out), Z, Z60, ZK and SIGN (step 2, c03 and c04 at three L), X, XK, XP and XS (step 3, #6's solver). Reads
logs only; runs nothing. Exit status 1 if any registered check fails, or, with --mutate, if the mutated check does not fail.

Step 1 and 2 numbers come from #501's solver through indep_ell3_544.py; step 3's from indep_ell3_548_ref6.py (#6's solver).
Imports #547's record script unchanged (it imports #544's).
Step 3's route B (README, declared after route A failed X): XB, XBK, XBP, XBW and XBS from the logs of indep_ell3_548_needle.py
(ref6/logs/n/ and needle/out/), #6's `needle` polish with the window raised to 0.55.

Usage:
  python indep_ell3_548_record.py --raw ~/Source/negative-mass-raw --stage A|C|X|all
         [--mutate grid_drop|k_shift|n_L40|n_noell|z_shift|sign_neg|x_ell|xp_shift|xb_ell|xb_ell3|xbk_ell|xbp_shift|xbw_on]
"""
import argparse, itertools, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
import indep_ell3_547_record as R7  # noqa: E402
from indep_ell3_547_record import CLUSTER, KBAR, MOVE, key, read  # noqa: E402
from indep_ell3_544_record import S6  # noqa: E402
from indep_ell3_548_jobs import CAND as PLANT_AT  # noqa: E402     # the planted zeros of route B: the candidates' start strings

CANDS = ('c03', 'c04')
FIRST_ROW = 103
XBAR = 1e-8          # X and XK: the ladder cell ends this close
XPBAR = 1e-10        # XP: the planted zero
XBPBAR = 1e-9        # XBP: #512's BAR_PLANT
XBDBAR, XBSTEP = 1e-8, 1e-10     # #512's T.BAR_D and T.BAR_STEP, the root bars of a variant
TIGHT = 1e-10        # a secant converged: last step below this (the ref6 line says converged=yes)
REF6 = re.compile(r'^REF6 (?P<tag>\S*) ell=(?P<ell>\d) rtol=(?P<rtol>\S+) rm=(?P<rm>\S+) start=\S+ converged=(?P<conv>yes|no) .*?'
                  r's = (?P<re>[-+0-9.e]+) (?P<im>[-+0-9.e]+)i')
RESULT = re.compile(r'^RESULT .*? spread of Re s over the ladder (?P<spread>\S+): (?P<verdict>.+)$')
NEEDLE = re.compile(r'^NEEDLE548 (?P<tag>\S+) wim=(?P<wim>\S+) ell=(?P<ell>\d) start=\S+ status=(?P<status>\S+) converged=(?P<conv>yes|no) '
                    r's = (?P<re>[-+0-9.e]+) (?P<im>[-+0-9.e]+)i')
VERDICTS = {'c03': 'growing', 'c04': 'sign not resolved'}      # the README's predictions, printed next to the result


def read6(path):
    """{'cells': [(s, conv, rtol, rm)], 'verdict': str or None, 'spread': float, 'rc': int} of a ref6 log, or None if missing."""
    if not os.path.exists(path):
        return None
    cs, v, sp, rc = [], None, None, None
    for line in open(path):
        if line.startswith('exit '):
            rc = int(line.split()[1])
        m = REF6.match(line)
        if m:
            cs.append((complex(float(m['re']), float(m['im'])), m['conv'] == 'yes', float(m['rtol']), m['rm']))
        m = RESULT.match(line)
        if m:
            v, sp = m['verdict'].strip(), float(m['spread'])
    return dict(cells=cs, verdict=v, spread=sp, rc=rc)


def readn(log, js):
    """{'s', 'conv', 'status', 'wim', 'ell', 'variants': [s], 'rc'} of a needle log (its NEEDLE548 line and, for a converged root, the
    8 variants of its json), or None if the log or its result line is missing."""
    if not os.path.exists(log):
        return None
    out, rc = None, None
    for line in open(log):
        if line.startswith('exit '):
            rc = int(line.split()[1])
        m = NEEDLE.match(line)
        if m:
            out = dict(s=complex(float(m['re']), float(m['im'])), conv=m['conv'] == 'yes', status=m['status'], wim=float(m['wim']), ell=int(m['ell']))
    if out is None:
        return None
    out['rc'] = rc
    out['variants'], out['vmiss'] = [], 0
    if os.path.exists(js):
        vs = json.load(open(js))['rec'].get('variants', [])
        out['variants'] = [complex(*v['s']) for v in vs]
        out['vmiss'] = sum(1 for v in vs if 'absD' in v and not (v['absD'] <= XBDBAR and v['last'] <= XBSTEP))
    return out


class Rec(R7.Rec):
    def __init__(self, raw):
        super().__init__(raw)
        self.raw547 = self.raw
        self.raw = os.path.join(self.R, 'I548-rpi5')
        self.bs = self.known['bstab']
        self.mut = None
        self.cand = {c['id']: complex(c['re'], c['im']) for c in json.load(open(os.path.join(self.raw547, 'data', 'clusters.json')))
                     if c['id'] in CANDS}
        self.old = [dict(id=c['id'], s=complex(c['re'], c['im'])) for c in json.load(open(os.path.join(self.raw547, 'data', 'clusters.json')))]

    def log(self, sub, tag):
        """A #501 log of this task, else of #547 (its confirmation logs of old clusters)."""
        return read(os.path.join(self.raw, 'logs', sub, tag + '.log')) or read(os.path.join(self.raw547, 'logs', sub, tag + '.log'))

    def log547(self, sub, tag):
        return read(os.path.join(self.raw547, 'logs', sub, tag + '.log'))

    def log6(self, sub, tag):
        return read6(os.path.join(self.raw, 'ref6', 'logs', sub, tag + '.log'))

    def logn(self, tag):
        return readn(os.path.join(self.raw, 'ref6', 'logs', 'n', tag + '.log'), os.path.join(self.raw, 'needle', 'out', tag + '.json'))

    # ---- step 1
    def found_all(self):
        f47, _, _, rc47 = self.collect_in(self.raw547, 'a', G.starts(), 'g_row')
        f48, _, _, rc48 = self.collect_in(self.raw, 'a', G.starts(), 'g_row')
        found = dict(f47)
        found.update(f48)
        return found, f47, f48, rc48

    def collect_in(self, root, sub, expected, prefix):
        keep = self.raw
        self.raw = root
        try:
            return self.collect(sub, expected, prefix)
        finally:
            self.raw = keep

    def name_clusters(self, cl):
        """Old clusters (within CLUSTER of #547's mean) keep #547's id and its confirmation logs; the others are n01.. by (Im, Re)."""
        new = []
        for c in cl:
            near = [o for o in self.old if abs(o['s'] - c['s']) <= CLUSTER]
            if near:
                c['id'], c['old'] = near[0]['id'], True
            else:
                c['old'] = False
                new.append(c)
        for i, c in enumerate(sorted(new, key=lambda c: (round(c['s'].imag, 6), c['s'].real))):
            c['id'] = f'n{i + 1:02d}'
        return sorted(cl, key=lambda c: (round(c['s'].imag, 6), c['s'].real))

    def stage_a(self, mutate=None):
        found, f47, f48, rcs = self.found_all()
        exp = G.starts()
        miss = sorted({key(s) for s in exp} - set(found))
        extra = sorted(set(found) - {key(s) for s in exp})
        if mutate == 'grid_drop':
            miss = miss + [key(found.pop(sorted(found)[0])['s0'])]
        new_exp = [s for s in exp if s.imag > G.IM_ROWS[FIRST_ROW - 1] + 1e-9]
        self.say(f'\n## grid: {len(exp)} declared starts, {len(f47)} from I547-rpi5, {len(f48)} from I548-rpi5 '
                 f'({len(new_exp)} declared for this task), (L, N) = (50, 451), snapshot, true1, double raw')
        conv48 = [c for k, c in f48.items() if c['conv']]
        self.say(f'this task: found {len(f48)}, converged {len(conv48)}, not converged {len(f48) - len(conv48)}; job exits: '
                 + (', '.join(f'{k} {v}' for k, v in sorted(rcs.items()) if v != 0) or 'all 0'))
        self.check('GRID', not miss and not extra, f'every declared start has one line ({len(miss)} missing, {len(extra)} not declared)')
        nc = [c for c in f48.values() if not c['conv']]
        if nc:
            self.say('not converged (this task): ' + ', '.join(f"{c['s0'].real:.3e}{c['s0'].imag:+.3e}i" for c in sorted(nc, key=lambda c: (c['s0'].imag, c['s0'].real))))
        self.stage_k(found, mutate if mutate == 'k_shift' else None)
        cl = self.name_clusters(self.clusters(found))
        newc = [c for c in cl if not c['old']]
        self.say(f'\n## {len(cl)} distinct converged zeros (single linkage, radius {CLUSTER:g}); {len(newc)} not within {CLUSTER:g} of a #547 cluster')
        if mutate is None:
            os.makedirs(os.path.join(self.raw, 'data'), exist_ok=True)
            json.dump([dict(id=c['id'], re=c['s'].real, im=c['s'].imag, n=c['n']) for c in newc],
                      open(os.path.join(self.raw, 'data', 'clusters548.json'), 'w'), indent=1)
        joined = [(c['id'], sum(1 for k in c['starts'] if k in f48)) for c in cl if c['old']]
        self.say('starts of this task that joined #547 clusters: ' + (', '.join(f'{i} +{n}' for i, n in joined if n) or 'none'))
        v = self.stage_n(cl, mutate=mutate)
        self.say(f"counted as zeros by the N rule: {sum(x['zero'] for x in v.values())} of {len(v)} distinct zeros")
        known_ok = all(any(x['known'] == z and x['zero'] for x in v.values()) for z in ('lo', 'up'))
        self.check('NK', known_ok, 'each known zero comes out of the N rule as a zero (the positive control of N)')
        for x in v.values():
            if x['known'] is None and not x['old']:
                r = x['r']
                self.say(f"new {x['id']}: Re s = {x['s'].real:+.6e}, Im s = {x['s'].imag:.9f}, from {x['n']} starts, "
                         + ('a zero' if x['zero'] else 'not counted (' + ('confirmation runs missing' if r['stable'] is None or r['moves'] is None
                                                                      else 'unstable' if not r['stable'] else 'does not move under ell') + ')'))
        miss_conf = [x['id'] for x in v.values() if not x['old'] and (x['r']['stable'] is None or x['r']['moves'] is None)]
        self.check('N', not miss_conf, f"every new distinct end point has its two confirmation runs ({len(newc)} new; missing for {miss_conf or 'none'})")
        return cl

    def stage_n(self, cl, dir_='b', pre='', mutate=None, only_known=False):
        v = super().stage_n(cl, dir_, pre, mutate)
        for c in cl:
            v[c['id']]['old'] = c['old']
        return v

    # ---- step 2
    def cell(self, name):
        r = self.log('c', name)
        if not r or not r['cells']:
            return None
        x = r['cells'][0]
        return x['s'] if x['conv'] and abs(x['s'] - x['s0']) <= 5e-3 else None

    def stage_c(self, mutate=None):
        self.say('\n## step 2: c03 and c04 on L = 40, 50, 60 (#501, snapshot unless the name says own)')
        self.say('| cand | s(40, 361) | s(50, 451) | s(60, 631) | s(60, 541) #547 | |s40 - s50| | |s60 - s50| | S(60) | S(60) no own | Re s(60, 631) | 10 S(60) | verdict |')
        self.say('|---|---|---|---|---|---|---|---|---|---|---|---|')
        out = {}
        for cid in CANDS:
            s40, s50, s60 = (self.cell(f'L{L}_N{N}_true1_{cid}') for L, N in ((40, 361), (50, 451), (60, 631)))
            y40, y60 = self.cell(f'L40_N361_yukawa_{cid}'), self.cell(f'L60_N631_yukawa_{cid}')
            own = self.cell(f'L60_N631_true1_own_{cid}')
            r541 = self.log547('b', f'c60_{cid}')
            s541 = r541['cells'][0]['s'] if r541 and r541['cells'] and r541['cells'][0]['conv'] else None
            if mutate == 'z_shift' and s60 is not None:
                s60 = s60 + 1e-6
            rep = [s541, s60, y60, own]
            if mutate == 'sign_neg':
                rep = [None if s is None else complex(-s.real, s.imag) for s in rep]
                s60 = None if s60 is None else complex(-s60.real, s60.imag)
            dist = lambda xs: max((abs(a - b) for a, b in itertools.combinations(xs, 2)), default=0.0)   # noqa: E731
            ok_z = None not in (s40, s50, s60)
            d40 = abs(s40 - s50) if ok_z else None
            d60 = abs(s60 - s50) if ok_z else None
            ok_s = None not in rep
            S = dist(rep) if ok_s else None
            S0 = dist([rep[0], rep[1], rep[2]]) if None not in rep[:3] else None
            res = ok_s and s60.real > 10 * S and all(s.real > 0 for s in rep)
            neg = ok_s and s60.real < -10 * S and all(s.real < 0 for s in rep)
            sign = ('resolved, Re s > 0' if res else 'resolved, Re s < 0' if neg else 'not resolved' if ok_s else 'a cell is missing or not converged')
            out[cid] = dict(s40=s40, s50=s50, s60=s60, s541=s541, y40=y40, y60=y60, own=own, d40=d40, d60=d60, S=S, S0=S0, sign=sign, res=res, okz=ok_z, oks=ok_s)
            f = lambda v, fmt='.2e': 'n/a' if v is None else format(v, fmt)   # noqa: E731
            g = lambda s: 'n/a' if s is None else f'{s.real:+.9e} {s.imag:+.10f}i'   # noqa: E731
            self.say(f"| {cid} | {g(s40)} | {g(s50)} | {g(s60)} | {g(s541)} | {f(d40)} | {f(d60)} | {f(S)} | {f(S0)} | "
                     f"{'n/a' if s60 is None else format(s60.real, '+.4e')} | {'n/a' if S is None else format(10 * S, '.2e')} | {sign} |")
        self.say(f"B_STAB = {self.bs:.3e}")
        for cid in CANDS:
            o = out[cid]
            self.check(f'Z_{cid}', bool(o['okz']) and max(o['d40'], o['d60']) <= self.bs,
                       f"max(|s40 - s50|, |s60 - s50|) = {'n/a' if not o['okz'] else format(max(o['d40'], o['d60']), '.2e')} against B_STAB")
            self.check(f'Z60_{cid}', bool(o['okz']) and o['d60'] <= self.bs, f"|s60 - s50| = {'n/a' if not o['okz'] else format(o['d60'], '.2e')} against B_STAB")
            self.check(f'SIGN_{cid}', bool(o['res']), o['sign'] + ('' if o['S'] is None else f", Re s {o['s60'].real:+.3e} against 10 S(60) {10 * o['S']:.2e}"))
        self.say('\nZK (information): the known zeros under the same Z, #544 cells (snapshot, true1)')
        for z in ('lo', 'up'):
            k = self.known[z]
            self.say(f"known {z}: |s40 - s50| {abs(k['c40'] - k['c50']):.2e}, |s60(541) - s50| {abs(k['c60'] - k['c50']):.2e}, B_STAB {self.bs:.3e}")
        self.say('information: other cells, distance to the candidate\'s s(60, 631): '
                 + '; '.join(f"{cid} yukawa(40) {'n/a' if out[cid]['y40'] is None or out[cid]['s40'] is None else format(abs(out[cid]['y40'] - out[cid]['s40']), '.2e')}, "
                             f"yukawa(60) {'n/a' if out[cid]['y60'] is None or out[cid]['s60'] is None else format(abs(out[cid]['y60'] - out[cid]['s60']), '.2e')}, "
                             f"own(60) {'n/a' if out[cid]['own'] is None or out[cid]['s60'] is None else format(abs(out[cid]['own'] - out[cid]['s60']), '.2e')}" for cid in CANDS))
        # S(60) is a complex distance; its two components and the range of Re s over every cell, to read SIGN against
        for cid in CANDS:
            o = out[cid]
            r4 = [o[k] for k in ('s541', 's60', 'y60', 'own')]
            allc = [o[k] for k in ('s40', 's50', 's60', 's541', 'y40', 'y60', 'own')]
            if None in r4 or None in allc:
                self.say(f'information: {cid} components of S(60): a cell is missing')
                continue
            self.say(f"information: {cid} spread over the four L = 60 cells: Re s {max(s.real for s in r4) - min(s.real for s in r4):.2e}, "
                     f"Im s {max(s.imag for s in r4) - min(s.imag for s in r4):.2e}; Re s over the {len(allc)} cells of step 2 "
                     f"from {min(s.real for s in allc):+.3e} to {max(s.real for s in allc):+.3e}")
        return out

    # ---- step 3
    def primary(self, r):
        """The ladder cell (rtol 1e-10, rm default): the 4th line, or the only line of a single-cell run."""
        if not r or not r['cells']:
            return None
        return r['cells'][3] if len(r['cells']) >= 6 else r['cells'][-1]

    def stage_x(self, c2, mutate=None):
        self.say("\n## step 3: #6's solver (indep_ell3_548_ref6.py, `polish_zero.py`'s secant on the a1.30 star), ladder rtol {1e-8, 1e-10} x rm {default, 60, 70}")
        ref = {z: S6[z] for z in S6}
        for z, nm in (('lo', 'kn_lo'), ('up', 'kn_up')):
            r = self.log6('k', nm)
            mr = self.log6('m', f'x_ell_{z}') if mutate == 'x_ell' else None
            p = self.primary(mr if mutate == 'x_ell' else r)
            d = None if p is None else abs(p[0] - ref[z])
            ok = p is not None and p[1] and d <= XBAR
            self.check(f'XK_{z}', ok, f"#6's solver from #544's (60, 541) value ends {'n/a' if d is None else format(d, '.2e')} from #6's {z} zero (bar {XBAR:g})"
                       + (f", cells {len(r['cells'])}, spread of Re s {r['spread']:.1e}, {r['verdict']}" if r and r['spread'] is not None else ''))
        for cid in CANDS:
            r = self.log6('c', cid)
            mr = self.log6('m', f'x_ell_{cid}') if mutate == 'x_ell' else None
            use = mr if mutate == 'x_ell' else r
            p = self.primary(use)
            o = c2.get(cid, {})
            s60 = o.get('s60')
            d = None if p is None or s60 is None else abs(p[0] - s60)
            ok = p is not None and p[1] and d is not None and d <= XBAR
            self.check(f'X_{cid}', ok, f"#6's solver converges {'n/a' if d is None else format(d, '.2e')} from #501's s(60, 631) (bar {XBAR:g})"
                       + ('' if not r else f"; ladder {len(r['cells'])} cells, converged {sum(1 for x in r['cells'] if x[1])}"))
            if r and r['cells']:
                ss = [x[0] for x in r['cells']]
                self.say(f"  {cid} ladder ends: " + ', '.join(f"({x[2]:g}, {x[3]}) {x[0].real:+.6e} {x[0].imag:+.10f}i{'' if x[1] else ' (not conv)'}" for x in r['cells']))
                allc = all(x[1] for x in r['cells'])
                self.say(f"  {cid} spread of Re s {r['spread']:.1e}, spread of Im s {max(s.imag for s in ss) - min(s.imag for s in ss):.1e}; "
                         f"the RESULT line says {r['verdict']}" + ('' if allc else ' (not read: cells that did not converge carry no verdict)'))
            v6 = r['verdict'] if r and r['cells'] and all(x[1] for x in r['cells']) else None
            v5 = o.get('sign')
            g6 = {'growing': 1, 'damped': -1}.get(v6, 0)
            g5 = 1 if v5 == 'resolved, Re s > 0' else -1 if v5 == 'resolved, Re s < 0' else 0
            opp = g5 * g6 == -1
            self.say(f"XS {cid}: #6 {v6}; #501 {v5}; " + ('DISAGREEMENT of sign' if opp else 'no disagreement of sign'))
        # planted
        src = 'plant_shift' if mutate == 'xp_shift' else None
        for name, p0, v in (('grow', complex(2.4e-9, 0.5126), 'growing'), ('damp', complex(-2.4e-9, 0.5126), 'damped'),
                            ('nores', complex(1e-16, 0.5126), 'sign not resolved')):
            r = self.log6('p', src or f'plant_{name}')
            c = r['cells'][-1] if r and r['cells'] else None
            ok = c is not None and c[1] and abs(c[0] - p0) <= XPBAR and r['verdict'] == v
            self.check(f'XP_{name}', ok, f"planted zero {p0}: ends {'n/a' if c is None else format(abs(c[0] - p0), '.2e')} away, verdict {None if not r else r['verdict']} (want {v})")

    def stage_b(self, c2, mutate=None):
        if not os.path.isdir(os.path.join(self.raw, 'ref6', 'logs', 'n')):
            self.say('\n## step 3, route B: not run')
            return
        self.say("\n## step 3, route B: #6's needle polish (indep_ell3_548_needle.py, WIN_IM 0.55), from #501's s(60, 631) of each candidate")
        f = lambda v: 'n/a' if v is None else format(v, '.2e')   # noqa: E731
        g = lambda s: 'n/a' if s is None else f'{s.real:+.9e} {s.imag:+.10f}i'   # noqa: E731
        n = self.logn('x_ell_c04' if mutate == 'xbk_ell' else 'kn_up')
        d = None if n is None else abs(n['s'] - S6['up'])
        self.check('XBK_up', n is not None and n['conv'] and d <= XBAR,
                   f"the needle run from #544's (60, 541) cell of the upper zero ends {f(d)} from #6's value (bar {XBAR:g}), converged {None if n is None else n['conv']}")
        for cid in CANDS:
            n = self.logn('plant_c04_shift' if mutate == 'xbp_shift' and cid == 'c04' else f'plant_{cid}')
            d = None if n is None else abs(n['s'] - complex(PLANT_AT[cid]))
            self.check(f'XBP_{cid}', n is not None and n['conv'] and d <= XBPBAR, f"planted cone at {cid}: ends {f(d)} from the planted zero (bar {XBPBAR:g})")
        n = self.logn('plant_c04' if mutate == 'xbw_on' else 'plant_c04_wim05')
        self.check('XBW', n is not None and not n['conv'] and n['status'] == 'window',
                   f"planted cone at c04 with WIN_IM 0.5: status {None if n is None else n['status']}, converged {None if n is None else n['conv']} (want window, not converged)")
        for cid in CANDS:
            n = self.logn('x_ell_c04' if (mutate == 'xb_ell' and cid == 'c04') or (mutate == 'xb_ell3' and cid == 'c03') else cid)
            s60 = c2.get(cid, {}).get('s60')
            d = None if n is None or s60 is None else abs(n['s'] - s60)
            self.check(f'XB_{cid}', n is not None and n['conv'] and d is not None and d <= XBAR,
                       f"the needle run ends {f(d)} from #501's s(60, 631) (bar {XBAR:g}); status {None if n is None else n['status']}, converged "
                       f"{None if n is None else n['conv']}, end {g(None if n is None else n['s'])}")
            if n is None:
                continue
            vals = [n['s']] + n['variants']
            sp = max(v.real for v in vals) - min(v.real for v in vals)
            v6 = ('not read: not converged' if not n['conv'] else 'no variants' if not n['variants']
                  else ('growing' if n['s'].real > 0 else 'damped') if abs(n['s'].real) > 10 * max(sp, 1e-15) else 'sign not resolved')
            v5 = c2.get(cid, {}).get('sign')
            g6 = {'growing': 1, 'damped': -1}.get(v6, 0)
            g5 = 1 if v5 == 'resolved, Re s > 0' else -1 if v5 == 'resolved, Re s < 0' else 0
            self.say(f"XBS {cid}: root Re s {n['s'].real:+.4e}, {len(n['variants'])} variants ({n['vmiss']} of them miss #512's root bars |D| {XBDBAR:g}, "
                     f"last step {XBSTEP:g}), spread of Re s {sp:.1e}: #6's needle {v6}; #501 {v5}; "
                     + ('DISAGREEMENT of sign' if g5 * g6 == -1 else 'no disagreement of sign'))

    def stage_x_mut_info(self):
        self.say('\ninformation: the `ell` runs (l = 4 in the place of l = 3), one ladder cell each')
        for nm in ('lo', 'up') + CANDS:
            r = self.log6('m', f'x_ell_{nm}')
            if r and r['cells']:
                s, conv = r['cells'][-1][:2]
                self.say(f"  x_ell_{nm}: {'converged' if conv else 'not converged'} at {s.real:+.6e} {s.imag:+.10f}i")


def compute(rec):
    secs = {}
    for sub, root in (('dev', os.path.join(rec.raw, 'dev')), ('logs', os.path.join(rec.raw, 'logs')), ('ref6', os.path.join(rec.raw, 'ref6', 'logs'))):
        ts = []
        for dp, _, fs in os.walk(root):
            for f in sorted(fs):
                if f.endswith('.log'):
                    ts += [int(m) for m in re.findall(r'\[(\d+)s\]\s*$', open(os.path.join(dp, f)).read(), re.M)]
        secs[sub] = ts
    rec.say('\n## information, compute (the per-start or per-secant times printed in the logs)')
    for sub, ts in secs.items():
        rec.say(f'{sub}: {len(ts)} lines, {sum(ts)} s ({sum(ts) / 3600:.2f} h), longest {max(ts, default=0)} s')
    rec.say(f"total {sum(sum(t) for t in secs.values())} s of the 21600 s cap")
    for nm, ex in (('steps 1 and 2', os.path.join(rec.raw, 'logs', 'exits.txt')), ('step 3', os.path.join(rec.raw, 'ref6', 'logs', 'exits.txt'))):
        if os.path.exists(ex):
            lines = [l.strip() for l in open(ex) if l.strip()]
            rows = [l.split() for l in lines if re.fullmatch(r'\S+ exit \d+', l)]
            bad = [r[0] for r in rows if r[-1] != '0']
            rec.say(f"{nm}: jobs {len(rows)}, exit 0: {len(rows) - len(bad)}, nonzero: {', '.join(bad) or 'none'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    ap.add_argument('--stage', default='all', choices=('A', 'C', 'X', 'all'))
    ap.add_argument('--mutate', default=None, choices=('grid_drop', 'k_shift', 'n_L40', 'n_noell', 'z_shift', 'sign_neg', 'x_ell', 'xp_shift', 'xb_ell', 'xb_ell3', 'xbk_ell', 'xbp_shift', 'xbw_on'))
    a = ap.parse_args()
    r = Rec(a.raw)
    r.mut = a.mutate
    c2 = {}
    if a.stage in ('A', 'all'):
        r.stage_a(a.mutate)
    if a.stage in ('C', 'X', 'all'):
        c2 = r.stage_c(a.mutate)
    if a.stage in ('X', 'all'):
        r.stage_x(c2, a.mutate)
        r.stage_b(c2, a.mutate)
        r.stage_x_mut_info()
    if a.stage == 'all':
        compute(r)
    print('SUMMARY ' + ('all checks pass' if not r.fails else 'FAILED: ' + ', '.join(r.fails)))
    sys.exit(1 if r.fails else 0)


if __name__ == '__main__':
    main()
