"""
#544: checks and tables of the l = 3 zeros at alpha_0 = 1.30 from the logs of negative-mass-raw I544-rpi5.

Implements the checks declared in that README (C1, C2, C3, C1m, M3, Z, SIGN, Q, Qm) and prints every number quoted in
the note and in the posts. Reads only logs; runs nothing. Exit status 1 if any registered check fails, or, with
--mutate, if the mutated check fails as it must.

Usage:
  python indep_ell3_544_record.py --raw ~/Source/negative-mass-raw --stage A|C|all [--mutate z_shift|sign_neg|m3_zero]
         [--csv FILE]
"""
import argparse, glob, itertools, os, re, sys
import numpy as np

S6 = {'lo': complex(4.180442908036e-05, 3.96934436269914e-02), 'up': complex(1.360884921062253e-06, 0.2587111372965832)}
LS = (10, 9)
LADDER = (30, 40, 50, 60, 70)
KN = (9, 12)
BGS = ('snap', 'own')
TLS = ('y', 't')
FLOAT = r'[-+]?\d+\.\d+(?:e[-+]?\d+)?'
CELL_RE = re.compile(
    r'(?:CELL|QNEWTON|NEWTON)\b.*?\bL=(?P<L>[\d.]+).*?start=(?P<s0>' + FLOAT + r')(?P<s0i>[-+]' + FLOAT + r')i.*?'
    r'converged=(?P<conv>yes|no).*?\bs = (?P<re>' + FLOAT + r') (?P<im>[-+]' + FLOAT + r')i')
RESULT_RE = re.compile(r'RESULT .*? s = (?P<re>' + FLOAT + r') (?P<im>[-+]' + FLOAT + r')i')


def read_cells(path):
    """One dict per start of a driver or binary128 log: zero ('lo'/'up'), s, converged, near, and the exit code."""
    out, rc = {}, None
    if not os.path.exists(path):
        return None
    for line in open(path):
        if line.startswith('exit '):
            rc = int(line.split()[1])
        if not line.startswith(('CELL', 'QNEWTON', 'NEWTON')):
            continue
        m = CELL_RE.search(line)
        if not m:
            continue
        s0 = complex(float(m['s0']), float(m['s0i']))
        z = 'lo' if s0.imag < 0.1 else 'up'
        near = re.search(r'near=(yes|no)', line)
        dist = re.search(r'dist_start=(' + FLOAT + ')', line)
        nr = (near.group(1) == 'yes') if near else (abs(complex(float(m['re']), float(m['im'])) - s0) <= 5e-3)
        out[z] = dict(s=complex(float(m['re']), float(m['im'])), conv=m['conv'] == 'yes', near=nr, s0=s0)
    for v in out.values():
        v['rc'] = rc
    return out


def result_of(path):
    for line in open(path):
        m = RESULT_RE.search(line)
        if m:
            return complex(float(m['re']), float(m['im']))
    raise SystemExit(f'no RESULT line in {path}')


class Rec:
    def __init__(self, raw):
        self.raw = os.path.join(os.path.expanduser(raw), 'I544-rpi5')
        self.R = os.path.expanduser(raw)
        self.fails = []
        self.lines = []

    def say(self, s=''):
        print(s, flush=True)

    def check(self, cid, ok, text):
        self.say(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {text}")
        if not ok:
            self.fails.append(cid)

    def log(self, sub, tag):
        return read_cells(os.path.join(self.raw, 'logs', sub, tag + '.log'))

    # ---- stage A: the l = 2 controls
    def stage_a(self, mutate=None):
        R = self.R
        self.say('## C1: l = 2, snapshot, yukawa, against #501\'s logs at the same cell (bar 1e-8)')
        self.say('| cell | s here | s #501 | dist | converged |')
        self.say('|---|---|---|---|---|')
        ok = True
        for L, N in ((50, 451), (50, 601), (60, 541), (60, 721), (70, 631), (70, 841)):
            c = self.log('a', f'c1_L{L}_N{N}')
            ref = result_of(f'{R}/I501-rpi5/logs/t10/G_L{L}_N{N}.log')
            if c is None or 'lo' not in c:
                ok = False
                self.say(f'| ({L}, {N}) | missing | | | |')
                continue
            s = c['lo']['s']
            d = abs(s - ref)
            ok &= c['lo']['conv'] and d <= 1e-8
            self.say(f"| ({L}, {N}) | {s.real:.12e} {s.imag:+.12e}i | {ref.real:.12e} {ref.imag:+.12e}i | {d:.2e} | {c['lo']['conv']} |")
        self.check('C1', ok, 'every control cell within 1e-8 of #501\'s zero')
        for cid, sub, refdir, name in (('C2', 'c2', 'I533-rpi5/logs/stage2', 'z130_L{L}_N{N}.log'),
                                       ('C3', 'c3', 'I535-rpi5/logs/stage2', 'z130_L{L}_N{N}_tt.log')):
            ok = True
            for L, N in ((50, 451), (60, 541)):
                c = self.log('a', f'{sub}_L{L}_N{N}')
                ref = result_of(f'{R}/{refdir}/' + name.format(L=L, N=N))
                if c is None or 'lo' not in c:
                    ok = False
                    self.say(f'{cid} ({L}, {N}) missing')
                    continue
                d = abs(c['lo']['s'] - ref)
                ok &= c['lo']['conv'] and d <= 1e-8
                self.say(f"{cid} ({L}, {N}): {c['lo']['s'].real:.12e} {c['lo']['s'].imag:+.12e}i vs {ref.real:.12e} "
                         f"{ref.imag:+.12e}i dist {d:.2e}")
            self.check(cid, ok, 'within 1e-8 of the earlier zero at both cells')
        ref = result_of(f'{R}/I501-rpi5/logs/t10/G_L60_N541.log')
        for m in ('qsign', 'ell'):
            c = self.log('a', f'cm_{m}_L60_N541')
            if c is None or 'lo' not in c:
                self.check(f'C1m_{m}', False, 'missing log')
                continue
            d = abs(c['lo']['s'] - ref)
            fired = (not c['lo']['conv']) or d > 1e-8
            self.check(f'C1m_{m}', fired, f"the C1 test on the mutated run fails as required: converged={c['lo']['conv']} dist {d:.2e}")
        self.say('## information, l = 2, snapshot, yukawa (no #501 value at the cell)')
        for L, N in ((30, 271), (30, 361), (40, 361), (40, 481)):
            c = self.log('a', f'i_L{L}_N{N}')
            if c and 'lo' in c:
                s = c['lo']['s']
                self.say(f"info ({L}, {N}): {s.real:.12e} {s.imag:+.12e}i conv {c['lo']['conv']} dist from #501 (60, 541) "
                         f"{abs(s - ref):.2e}")

    # ---- the ladder
    def cell(self, zero, bg, tl, L, N):
        """(s, path) of a ladder cell, or (None, None); path in raw, equil, quad."""
        tag = f'{bg}_{tl}_L{L}_N{N}'
        c = self.log('c', tag)
        if c and zero in c and c[zero]['conv'] and c[zero]['near']:
            return c[zero]['s'], 'raw'
        e = self.log('d', f'eq_{tag}')
        if e and zero in e and e[zero]['conv'] and e[zero]['near']:
            return e[zero]['s'], 'equil'
        if bg == 'snap' and tl == 'y':
            q = self.log('d', f'q_{tag}')
            if q and zero in q and q[zero]['conv'] and q[zero]['near']:
                return q[zero]['s'], 'quad'
        return None, None

    def ladder(self, zero):
        t = {}
        for L in LADDER:
            for k in KN:
                N = k * L + 1
                for bg in BGS:
                    for tl in TLS:
                        t[(L, k, bg, tl)] = self.cell(zero, bg, tl, L, N)
        return t

    def l30(self):
        """Information: every attempt at the L = 30 cells (raw, --equil, binary128), per start, with its end point."""
        self.say('\n## information, L = 30: every attempt, per start (a converged end point that is not near the start is another zero)')
        self.say('| N | background | tail | path | start | converged | near | end point |')
        self.say('|---|---|---|---|---|---|---|---|')
        for k in KN:
            N = k * 30 + 1
            for bg in BGS:
                for tl in TLS:
                    tag = f'{bg}_{tl}_L30_N{N}'
                    for path, sub, name in (('raw', 'c', tag), ('equil', 'd', 'eq_' + tag), ('quad', 'd', 'q_' + tag)):
                        c = self.log(sub, name)
                        for z in ('lo', 'up'):
                            if c and z in c:
                                v = c[z]
                                end = f"{v['s'].real:.9e} {v['s'].imag:+.9e}i" if v.get('s') is not None else 'none'
                                self.say(f"| {N} | {bg} | {'true1' if tl == 't' else 'yukawa'} | {path} | {z} | {v['conv']} | {v['near']} | {end} |")

        a, b = self.log('c', 'snap_y_L30_N361'), self.log('c', 'snap_t_L30_N361')
        if a and b and 'up' in a and 'up' in b:
            self.say(f"tail difference of the L = 30, N = 361, snapshot raw end point of the upper start (yukawa against true1): "
                     f"{abs(a['up']['s'] - b['up']['s']):.2e}")

    def spread(self, ss):
        return max((abs(a - b) for a, b in itertools.combinations(ss, 2)), default=0.0)

    def stage_c(self, mutate=None):
        info = {}
        if mutate is None:
            self.l30()
        for zero in ('lo', 'up'):
            s6 = S6[zero]
            t = self.ladder(zero)
            self.say(f'\n## {zero} zero: ladder against s6 = {s6.real:.12e} {s6.imag:+.12e}i')
            self.say('| L | N | background | tail | s | path | dist to s6 |')
            self.say('|---|---|---|---|---|---|---|')
            for (L, k, bg, tl), (s, p) in t.items():
                N = k * L + 1
                if s is None:
                    self.say(f"| {L} | {N} | {bg} | {'true1' if tl == 't' else 'yukawa'} | not converged | | |")
                else:
                    self.say(f"| {L} | {N} | {bg} | {'true1' if tl == 't' else 'yukawa'} | {s.real:.12e} {s.imag:+.12e}i | {p} | {abs(s - s6):.2e} |")
            full = {L: all(t[(L, k, bg, tl)][0] is not None for k in KN for bg in BGS for tl in TLS) for L in LADDER}
            self.say('\nreplicate set complete (8 of 8) by L: ' + ', '.join(f'{L}: {full[L]}' for L in LADDER))
            self.say('| L | converged cells | S(L) | S4 (true tail) | base cell s | dist to s6 | move from L - 10 |')
            self.say('|---|---|---|---|---|---|---|')
            for L in LADDER:
                ss = [v[0] for (LL, k, bg, tl), v in t.items() if LL == L and v[0] is not None]
                s4 = [v[0] for (LL, k, bg, tl), v in t.items() if LL == L and tl == 't' and v[0] is not None]
                b = t[(L, 9, 'snap', 't')][0]
                bp = t[(L - 10, 9, 'snap', 't')][0] if L - 10 in LADDER else None
                self.say(f"| {L} | {len(ss)} of 8 | {self.spread(ss):.2e} | {self.spread(s4):.2e} | "
                         + (f'{b.real:.12e} {b.imag:+.12e}i | {abs(b - s6):.2e}' if b is not None else 'n/a | n/a')
                         + ' | ' + (f'{abs(b - bp):.2e}' if (b is not None and bp is not None) else 'n/a') + ' |')
            ls = [L for L in LADDER if L - 10 in LADDER and full[L] and full[L - 10]]
            if not ls:
                self.check(f'Z_{zero}', False, 'no L* (no L with its replicate set and the set 10 below complete)')
                self.check(f'SIGN_{zero}', False, 'no L*')
                info[zero] = None
                continue
            Ls = max(ls)
            S = self.spread([v[0] for (LL, k, bg, tl), v in t.items() if LL == Ls])
            T = max(abs(t[(Ls, k, bg, tl)][0] - t[(Ls - 10, k, bg, tl)][0]) for k in KN for bg in BGS for tl in TLS)
            sstar = t[(Ls, 9, 'snap', 't')][0]
            if mutate == 'm3_zero':
                mz = self.log('b', 'm3_ell_L60_N541')
                sstar = mz[zero]['s'] if mz and zero in mz else sstar
            if mutate == 'sign_neg':
                sstar = complex(-sstar.real, sstar.imag)
            s6m = s6 + (10 * (S + T) + 1e-6 if mutate == 'z_shift' else 0.0)
            nraw = sum(1 for (LL, k, bg, tl), v in t.items() if bg == 'snap' and tl == 'y' and v[0] is not None and v[1] != 'quad')
            dist = abs(sstar - s6m)
            self.say(f"\nL* = {Ls}, s* = {sstar.real:.12e} {sstar.imag:+.12e}i, S = {S:.3e}, T = {T:.3e}, "
                     f"|s* - s6| = {dist:.3e}, snapshot / yukawa double cells {nraw}")
            self.check(f'Z_{zero}', nraw >= 2 and dist <= S + T,
                       f"(a) snapshot/yukawa double cells {nraw} >= 2; (b) |s* - s6| {dist:.3e} <= S + T = {S + T:.3e}")
            self.check(f'SIGN_{zero}', sstar.real > 10 * S,
                       f"Re s* = {sstar.real:.4e} {'>' if sstar.real > 10 * S else '<='} 10 S = {10 * S:.3e}"
                       + ('' if sstar.real > 10 * S else ' (not resolved)'))
            # information: where the replicate spread S(L*) comes from, and where #6's zero sits among the cells
            at = {k: v[0] for k, v in t.items() if k[0] == Ls}
            sN = max(abs(at[(Ls, 9, bg, tl)] - at[(Ls, 12, bg, tl)]) for bg in BGS for tl in TLS)
            sT = max(abs(at[(Ls, k, bg, 'y')] - at[(Ls, k, bg, 't')]) for k in KN for bg in BGS)
            sB = max(abs(at[(Ls, k, 'snap', tl)] - at[(Ls, k, 'own', tl)]) for k in KN for tl in TLS)
            self.say(f"spread at L* by factor: N {sN:.2e}, tail {sT:.2e}, background (snapshot vs own star) {sB:.2e}")
            allc = [v[0] for v in t.values() if v[0] is not None]
            hi = [v[0] for (LL, k, bg, tl), v in t.items() if LL >= 50 and v[0] is not None]
            self.say(f"Re s over all {len(allc)} converged cells: min {min(c.real for c in allc):.4e}, all > 0: "
                     f"{all(c.real > 0 for c in allc)}; over the {len(hi)} cells at L >= 50: {min(c.real for c in hi):.6e} to "
                     f"{max(c.real for c in hi):.6e}; Im s {min(c.imag for c in hi):.9f} to {max(c.imag for c in hi):.9f}")
            for bg in BGS:
                c = at[(Ls, 9, bg, 't')]
                self.say(f"base cell {bg}: Re s - Re s6 = {c.real - s6.real:+.2e}, Im s - Im s6 = {c.imag - s6.imag:+.2e}")
            info[zero] = dict(Ls=Ls, S=S, T=T, s=sstar, base=t[(60, 9, 'snap', 't')][0])
        return info

    # ---- stage B: the l = 3 mutations against the ladder's base cell at (60, 541)
    def m3(self, info):
        self.say('\n## M3: l = 3 mutations at (60, 541), snapshot, true1')
        ok = True
        for m in ('qsign', 'ell'):
            c = self.log('b', f'm3_{m}_L60_N541')
            for zero in ('lo', 'up'):
                base = (info.get(zero) or {}).get('base')
                S = (info.get(zero) or {}).get('S', 0.0)
                if c is None or zero not in c or base is None:
                    self.say(f'M3 {m} {zero}: missing (log or unmutated base cell)')
                    ok = False
                    continue
                r = c[zero]
                d = abs(r['s'] - base)
                bar = max(1e-4, 10 * S)
                fired = (not r['conv']) or (not r['near']) or d > bar
                ok &= fired
                self.say(f"M3 {m} {zero}: s = {r['s'].real:.6e} {r['s'].imag:+.6e}i conv {r['conv']} near {r['near']} "
                         f"dist from the unmutated zero {d:.2e} bar {bar:.2e} -> {'fires' if fired else 'does not fire'}")
        self.check('M3', ok, 'both mutations move both zeros beyond max(1e-4, 10 S)')

    # ---- stage D: binary128 against double
    def stage_q(self):
        self.say('\n## Q: binary128 against double at (50, 451), snapshot, yukawa')
        q = self.log('d', 'q_L50_N451')
        ok = q is not None
        for zero in ('lo', 'up'):
            d_ = self.log('c', 'snap_y_L50_N451')
            if not (q and zero in q and d_ and zero in d_):
                self.say(f'Q {zero}: missing')
                ok = False
                continue
            d = abs(q[zero]['s'] - d_[zero]['s'])
            ok &= q[zero]['conv'] and d <= 1e-9
            self.say(f"Q {zero}: dist {d:.2e} (quad converged {q[zero]['conv']})")
        self.check('Q', ok, 'binary128 within 1e-9 of double at both zeros')
        qm = self.log('d', 'qm_qsign_L50_N451')
        ok = qm is not None
        for zero in ('lo', 'up'):
            d_ = self.log('c', 'snap_y_L50_N451')
            if qm and zero in qm and d_ and zero in d_:
                d = abs(qm[zero]['s'] - d_[zero]['s'])
                ok &= (not qm[zero]['conv']) or d > 1e-9
                self.say(f"Qm {zero}: dist {d:.2e} converged {qm[zero]['conv']}")
            else:
                ok = False
        self.check('Qm', ok, 'the mutated binary128 run fires')


def compute(rec):
    """Information: job exits and the sum of the per-start times printed in the logs (a failed start prints none)."""
    ex = os.path.join(rec.raw, 'logs', 'exits.txt')
    if not os.path.exists(ex):
        return
    rows = [l.split() for l in open(ex) if l.strip()]
    bad = [r[0] for r in rows if r[-1] != '0']
    rec.say(f"\n## information, compute\njobs {len(rows)}, exit 0: {len(rows) - len(bad)}, nonzero: {', '.join(bad) or 'none'}")
    for sub in ('dev', 'a', 'b', 'c', 'd'):
        d = os.path.join(rec.raw, 'dev' if sub == 'dev' else os.path.join('logs', sub))
        secs = []
        for f in sorted(os.listdir(d)):
            secs += [int(m) for m in re.findall(r'^(?:CELL|QNEWTON).*\[(\d+)s\]\s*$', open(os.path.join(d, f)).read(), re.M)]
        rec.say(f"{sub}: {len(secs)} starts, {sum(secs)} s, longest {max(secs, default=0)} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    ap.add_argument('--stage', default='all', choices=('A', 'C', 'all'))
    ap.add_argument('--mutate', default=None, choices=('z_shift', 'sign_neg', 'm3_zero'))
    a = ap.parse_args()
    r = Rec(a.raw)
    if a.stage in ('A', 'all'):
        r.stage_a()
    if a.stage in ('C', 'all'):
        info = r.stage_c(a.mutate)
        r.m3(info)
        r.stage_q()
        compute(r)
    print('SUMMARY ' + ('all checks pass' if not r.fails else 'FAILED: ' + ', '.join(r.fails)))
    sys.exit(1 if r.fails else 0)


if __name__ == '__main__':
    main()
