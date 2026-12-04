"""
#547: checks and tables of the search for the l = 3 zeros of the alpha_0 = 1.30 star from starts that are not #6's, from
the logs of negative-mass-raw I547-rpi5.

Implements the checks declared in that README (P, K, SZ, N and the grid bookkeeping) and prints every number quoted in
the note and in the posts. Reads only logs; runs nothing. Exit status 1 if any registered check fails, or, with
--mutate, if the mutated check does not fail as it must.

A start is a Newton run of indep_ell3_544.py at (L, N) = (50, 451), snapshot star, true1 tail, double, raw. Converged
means |ds| < 1e-9 within 30 steps. Converged end points within CLUSTER of each other form one distinct zero. A distinct
zero counts only if it is stable (moves less than B_STAB from L = 50 to (60, 541)) and moves under the `ell` mutation.

Usage:
  python indep_ell3_547_record.py --raw ~/Source/negative-mass-raw --stage P|A|all
         [--mutate k_shift|k_ell|k_qsign|p_shift|p_ell|n_L40|n_noell|grid_drop] [--clusters FILE]
"""
import argparse, itertools, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
from indep_ell3_544_record import FLOAT, S6, Rec as Rec544, result_of  # noqa: E402  (unchanged #544 code)

CLUSTER = 1e-7        # converged end points closer than this are one zero
KBAR = 1e-8           # a start finds a known zero when it ends this close to #544's cell value
MOVE = 1e-4           # a mutated run moves a zero when it ends farther than this, or does not converge
FAR = 1e-3            # K counts only starts farther than this from #6's zero
REGION = (0.0, 0.01, 0.01, 1.0)      # Re min, Re max, Im min, Im max
LINE = re.compile(r'^CELL .*? ell=(?P<ell>\d) L=(?P<L>[\d.]+) N=(?P<N>\d+) .*? mutate=(?P<mut>\S+) equil=\w+ '
                  r'start=(?P<s0>' + FLOAT + r'[-+]' + FLOAT + r')i converged=(?P<conv>yes|no) its=(?P<its>\d+) '
                  r's = (?P<re>' + FLOAT + r') (?P<im>[-+]' + FLOAT + r')i \|ds\|=(?P<ds>\S+) .*\[(?P<t>\d+)s\]')


def key(s0):
    return f"{s0.real:.6e}{s0.imag:+.6e}"


def read(path):
    """{'cells': [dict], 'rc': exit code or None} of a driver log, or None when the log is missing."""
    if not os.path.exists(path):
        return None
    cs, rc = [], None
    for line in open(path):
        if line.startswith('exit '):
            rc = int(line.split()[1])
        m = LINE.match(line)
        if m:
            cs.append(dict(s0=complex(m['s0'] + 'j'), conv=m['conv'] == 'yes', its=int(m['its']), t=int(m['t']),
                           s=complex(float(m['re']), float(m['im'])), ell=int(m['ell']), L=float(m['L']),
                           N=int(m['N']), mut=m['mut']))
    return dict(cells=cs, rc=rc)


class Rec:
    def __init__(self, raw):
        self.R = os.path.expanduser(raw)
        self.raw = os.path.join(self.R, 'I547-rpi5')
        self.r544 = Rec544(raw)
        self.fails = []
        self.known = self.known_zeros()

    def say(self, s=''):
        print(s, flush=True)

    def check(self, cid, ok, text):
        self.say(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {text}")
        if not ok:
            self.fails.append(cid)

    def log(self, sub, tag):
        return read(os.path.join(self.raw, 'logs', sub, tag + '.log'))

    # ---- the references, all from #544's logs
    def known_zeros(self):
        """Per known zero: #544's (50, 451), (60, 541) and (40, 361) cells (snapshot, true1) and B_STAB."""
        out = {}
        for z in ('lo', 'up'):
            cell = {}
            for L, N in ((50, 451), (60, 541), (40, 361)):
                c = self.r544.log('c', f'snap_t_L{L}_N{N}')
                cell[L] = c[z]['s']
            out[z] = dict(s6=S6[z], c50=cell[50], c60=cell[60], c40=cell[40])
        S = []
        for z in ('lo', 'up'):
            t = self.r544.ladder(z)
            for L in (50, 60):
                S.append(self.r544.spread([v[0] for (LL, k, bg, tl), v in t.items() if LL == L and v[0] is not None]))
        out['S544'] = S
        out['bstab'] = 10 * max(S)
        return out

    # ---- grid bookkeeping and clusters
    def collect(self, sub, expected, prefix=''):
        """All start lines of the logs of one stage, against the declared starts: (found, missing, extra, exits)."""
        d = os.path.join(self.raw, 'logs', sub)
        found, rcs = {}, {}
        for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
            if not (f.startswith(prefix) and f.endswith('.log')):
                continue
            r = read(os.path.join(d, f))
            rcs[f[:-4]] = r['rc']
            for c in r['cells']:
                found[key(c['s0'])] = c
        exp = {key(s) for s in expected}
        return found, sorted(exp - set(found)), sorted(set(found) - exp), rcs

    def clusters(self, found):
        """Single-linkage clusters of the converged end points: list of dicts sorted by (Im, Re)."""
        pts = [(k, c) for k, c in found.items() if c['conv']]
        parent = list(range(len(pts)))

        def f(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for i, j in itertools.combinations(range(len(pts)), 2):
            if abs(pts[i][1]['s'] - pts[j][1]['s']) <= CLUSTER:
                parent[f(i)] = f(j)
        groups = {}
        for i in range(len(pts)):
            groups.setdefault(f(i), []).append(pts[i])
        out = []
        for g in groups.values():
            ss = [c['s'] for _, c in g]
            mean = sum(ss) / len(ss)
            out.append(dict(s=mean, n=len(g), spread=max((abs(a - b) for a, b in itertools.combinations(ss, 2)), default=0.0),
                            starts=sorted(k for k, _ in g), s0=[c['s0'] for _, c in g]))
        out.sort(key=lambda c: (round(c['s'].imag, 6), c['s'].real))
        for i, c in enumerate(out):
            c['id'] = f'c{i + 1:02d}'
        return out

    def label(self, s):
        for z in ('lo', 'up'):
            if abs(s - self.known[z]['c50']) <= KBAR:
                return z
        return None

    def in_region(self, s):
        return REGION[0] <= s.real <= REGION[1] and REGION[2] <= s.imag <= REGION[3]

    # ---- checks
    def k_check(self, cells, ref_shift=0.0):
        """Per known zero: starts farther than FAR from s6 that converge within KBAR of #544's (50, 451) cell value."""
        hits = {}
        for z in ('lo', 'up'):
            ref = self.known[z]['c50'] + ref_shift
            hits[z] = [c for c in cells if abs(c['s0'] - self.known[z]['s6']) > FAR and c['conv'] and abs(c['s'] - ref) <= KBAR]
        return hits

    def stage_k(self, found, mutate=None):
        self.say('\n## K: starts farther than 1e-3 from #6\'s zeros that end within 1e-8 of #544\'s (50, 451) cell value')
        cells = list(found.values())
        src = 'grid of record'
        if mutate in ('k_ell', 'k_qsign'):
            r = self.log('k', mutate)
            cells = r['cells'] if r else []
            src = f'solver-mutated logs k/{mutate}'
        hits = self.k_check(cells, ref_shift=1e-6 if mutate == 'k_shift' else 0.0)
        self.say(f'source: {src}')
        self.say('| zero | #544 cell (50, 451) | starts used | hits | nearest hit start | its of the hits |')
        self.say('|---|---|---|---|---|---|')
        for z in ('lo', 'up'):
            kn = self.known[z]
            h = hits[z]
            near = min(h, key=lambda c: abs(c['s0'] - kn['s6'])) if h else None
            self.say(f"| {z} | {kn['c50'].real:.12e} {kn['c50'].imag:+.12e}i | {len(cells)} | {len(h)} | "
                     + (f"{abs(near['s0'] - kn['s6']):.4f} away | {sorted(c['its'] for c in h)}" if near else 'none | |'))
        self.check('K', all(hits[z] for z in hits), 'each known zero is found from a start farther than 1e-3 away')
        self.check('SZ', all(len(hits[z]) >= 2 for z in hits), 'each known zero is found from at least two starts (the sizing)')

    def conf(self, c, dir_, pre):
        """The two confirmation runs of a cluster: (60, 541) from its mean, and `ell` at (50, 451); the N verdict."""
        a = self.log(dir_, f'{pre}c60_{c["id"]}')
        b = self.log(dir_, f'{pre}cell_{c["id"]}')
        r = dict(stable=None, moves=None, d60=None, dell=None, s60=None, sell=None)
        if a and a['cells']:
            x = a['cells'][0]
            r['s60'] = x['s']
            r['d60'] = abs(x['s'] - c['s']) if x['conv'] else None
            r['stable'] = x['conv'] and abs(x['s'] - c['s']) <= self.known['bstab']
        if b and b['cells']:
            x = b['cells'][0]
            r['sell'] = x['s']
            r['dell'] = abs(x['s'] - c['s']) if x['conv'] else None
            r['moves'] = (not x['conv']) or abs(x['s'] - c['s']) > MOVE
        return r

    def mutate_conf(self, c, r, mutate):
        """Mutations of the N inputs for a known zero: the L = 40 zero in place of the (60, 541) one, or no `ell` move."""
        z = self.label(c['s'])
        if z and mutate == 'n_L40':
            d = abs(self.known[z]['c40'] - c['s'])
            r = dict(r, d60=d, stable=d <= self.known['bstab'])
        if z and mutate == 'n_noell':
            r = dict(r, dell=0.0, moves=False)
        return r

    def stage_n(self, cl, dir_='b', pre='', mutate=None, only_known=False):
        self.say(f"\n## N: each distinct zero, stable from L = 50 to (60, 541) within B_STAB = {self.known['bstab']:.3e} "
                 f"(10 x max S(L) of #544 at L = 50, 60: {max(self.known['S544']):.3e}) and moving under `ell` by more than {MOVE:g}")
        self.say('| id | n starts | s (50, 451) | Re s | Im s | in region | #544 zero | spread | |s60 - s| | |s_ell - s| | stable | moves | counts as a zero |')
        self.say('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
        verdict = {}
        for c in cl:
            r = self.mutate_conf(c, self.conf(c, dir_, pre), mutate)
            z = self.label(c['s'])
            ok = bool(r['stable']) and bool(r['moves'])
            verdict[c['id']] = dict(c, r=r, known=z, zero=ok)
            f = lambda v: 'n/a' if v is None else f'{v:.2e}'
            self.say(f"| {c['id']} | {c['n']} | {c['s'].real:.12e} {c['s'].imag:+.12e}i | {c['s'].real:+.4e} | {c['s'].imag:.9f} | "
                     f"{'yes' if self.in_region(c['s']) else 'no'} | {z or '-'} | {c['spread']:.1e} | {f(r['d60'])} | {f(r['dell'])} | "
                     f"{r['stable']} | {r['moves']} | {'yes' if ok else 'no'} |")
        return verdict

    def stage_p(self, mutate=None):
        """Planted truth: the same pipeline on the l = 2 star zero, which is known and not given as a start."""
        self.say('\n## P: planted l = 2 zero through the same pipeline (grid rows of the planted window)')
        ref = result_of(f'{self.R}/I501-rpi5/logs/t10/G_L50_N451.log') + (1e-6 if mutate == 'p_shift' else 0.0)
        src = 'p_l2_ell' if mutate == 'p_ell' else 'p_l2_win'
        found, miss, extra, _ = self.collect('p', G.planted(), 'p_l2_win')
        r = self.log('p', src)
        cells = r['cells'] if r else []
        if mutate == 'p_ell':
            found = {key(c['s0']): c for c in cells}
        hits = [c for c in found.values() if c['conv'] and abs(c['s'] - ref) <= KBAR and abs(c['s0'] - ref) > FAR]
        self.say(f"reference (#501, l = 2, snapshot, (50, 451)): {ref.real:.12e} {ref.imag:+.12e}i; starts {len(found)} of "
                 f"{len(G.planted())}; hits {len(hits)}")
        cl = self.clusters(found)
        for c in cl:
            c['id'] = 'p' + c['id']
        if mutate is None:
            json.dump([dict(id=c['id'], re=c['s'].real, im=c['s'].imag, n=c['n']) for c in cl],
                      open(os.path.join(self.raw, 'data', 'clusters_p.json'), 'w'), indent=1)
        v = self.stage_n(cl, dir_='p', pre='', mutate=None)
        hit_cl = [c for c in cl if abs(c['s'] - ref) <= KBAR]
        ok_n = bool(hit_cl) and all(v[c['id']]['zero'] for c in hit_cl)
        self.check('P', len(hits) >= 2 and not miss and ok_n,
                   f'the planted l = 2 zero is found from >= 2 starts ({len(hits)}), all starts present ({len(miss)} missing), '
                   f'and classified as a zero by the N rule ({ok_n})')

    def stage_a(self, mutate=None):
        found, miss, extra, rcs = self.collect('a', G.starts(), 'g_row')
        if mutate == 'grid_drop':
            miss = miss + [found.pop(sorted(found)[0])['s0']]
        self.say(f'\n## grid: {len(G.starts())} declared starts, (L, N) = (50, 451), snapshot, true1, double raw')
        conv = [c for c in found.values() if c['conv']]
        self.say(f'found {len(found)}, missing {len(miss)}, not declared {len(extra)}; converged {len(conv)}, not converged '
                 f'{len(found) - len(conv)}; job exits: ' + ', '.join(f'{k} {v}' for k, v in sorted(rcs.items()) if v != 0) + ('none nonzero' if all(v == 0 for v in rcs.values()) else ''))
        self.check('GRID', not miss and not extra, f'every declared start has one line ({len(miss)} missing, {len(extra)} not declared)')
        nc = [c for c in found.values() if not c['conv']]
        if nc:
            self.say('not converged starts: ' + ', '.join(f"{c['s0'].real:.3e}{c['s0'].imag:+.3e}i" for c in sorted(nc, key=lambda c: (c['s0'].imag, c['s0'].real))))
        self.stage_k(found, mutate)
        cl = self.clusters(found)
        self.say(f'\n## {len(cl)} distinct converged zeros (single linkage, radius {CLUSTER:g})')
        if mutate is None:
            json.dump([dict(id=c['id'], re=c['s'].real, im=c['s'].imag, n=c['n']) for c in cl],
                      open(os.path.join(self.raw, 'data', 'clusters.json'), 'w'), indent=1)
        v = self.stage_n(cl, mutate=mutate)
        self.say(f"counted as zeros by the N rule: {sum(x['zero'] for x in v.values())} of {len(v)} distinct zeros")
        known_ok = all(any(x['known'] == z and x['zero'] for x in v.values()) for z in ('lo', 'up'))
        self.check('NK', known_ok, 'each known zero comes out of the N rule as a zero (the positive control of N)')
        new = [x for x in v.values() if x['known'] is None]
        self.say(f"\nother distinct zeros: {len(new)}; of them counted as zeros by the N rule: {sum(x['zero'] for x in new)}; "
                 f"in the region: {sum(1 for x in new if self.in_region(x['s']))}")
        for x in new:
            self.say(f"other {x['id']}: Re s = {x['s'].real:+.6e}, Im s = {x['s'].imag:.9f}, from {x['n']} starts, "
                     f"{'a zero' if x['zero'] else 'not counted (' + ('unstable' if not x['r']['stable'] else 'does not move under ell') + ')'}")
        return cl


def compute(rec):
    secs = {}
    for sub in ('dev', 'p', 'a', 'k', 'b'):
        d = os.path.join(rec.raw, 'dev' if sub == 'dev' else os.path.join('logs', sub))
        if not os.path.isdir(d):
            continue
        ts = []
        for f in sorted(os.listdir(d)):
            ts += [int(m) for m in re.findall(r'^CELL.*\[(\d+)s\]\s*$', open(os.path.join(d, f)).read(), re.M)]
        secs[sub] = ts
    rec.say('\n## information, compute (per-start times printed in the logs)')
    for sub, ts in secs.items():
        rec.say(f'{sub}: {len(ts)} starts, {sum(ts)} s ({sum(ts) / 3600:.2f} h), longest {max(ts, default=0)} s')
    ex = os.path.join(rec.raw, 'logs', 'exits.txt')
    if os.path.exists(ex):
        lines = [l.strip() for l in open(ex) if l.strip()]
        rows = [l.split() for l in lines if re.fullmatch(r'\S+ exit \d+', l)]
        bad = [r[0] for r in rows if r[-1] != '0']
        ran = {r[0] for r in rows}
        skipped = sorted({l.split()[0] for l in lines if 'not started' in l} - ran)
        rec.say(f"jobs {len(rows)}, exit 0: {len(rows) - len(bad)}, nonzero: {', '.join(bad) or 'none'}; "
                f"not started because of the compute cap: {len(skipped)}"
                + (f" ({skipped[0]} to {skipped[-1]})" if skipped else ''))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    ap.add_argument('--stage', default='all', choices=('P', 'A', 'all'))
    ap.add_argument('--mutate', default=None, choices=('k_shift', 'k_ell', 'k_qsign', 'p_shift', 'p_ell', 'n_L40', 'n_noell', 'grid_drop'))
    a = ap.parse_args()
    r = Rec(a.raw)
    if a.stage in ('P', 'all'):
        r.stage_p(a.mutate)
    if a.stage in ('A', 'all'):
        r.stage_a(a.mutate)
        compute(r)
    print('SUMMARY ' + ('all checks pass' if not r.fails else 'FAILED: ' + ', '.join(r.fails)))
    sys.exit(1 if r.fails else 0)


if __name__ == '__main__':
    main()
