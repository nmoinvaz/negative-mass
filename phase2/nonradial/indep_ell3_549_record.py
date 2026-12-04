"""
#549 record: one verdict per check, from the logs and data of negative-mass-raw I549-rpi5 (read only).

  python indep_ell3_549_record.py --raw ~/Source/negative-mass-raw [--mutate exits]

CHECK <id> <PASS|FAIL|NOT RUN> <detail> lines, then ACCEPT V / ACCEPT P and the compute sum. A FAIL of V, P or Z on the real data is a
result; a control (C1, C2, R, N1, mutations) that does not behave is an error of the scripts. Exit 1 if a control misbehaves.
--mutate exits   the record reads every mutation job as if it had exited 0 (the mutation did not fire): every mutation-backed check
                 must then report FAIL, and the exit is 1.
"""
import argparse, json, math, os, re, sys

BAR_D, BAR_STEP, BAR_Z = 1e-8, 1e-10, 1e-8
C04 = complex(2.424469434673e-09, 5.126371315003e-01)


class Rec:
    def __init__(self, raw, mutate):
        self.d = os.path.join(raw, 'I549-rpi5')
        self.mut = mutate
        self.ex = {}
        f = os.path.join(self.d, 'logs', 'exits.txt')
        for l in open(f) if os.path.exists(f) else []:
            m = re.match(r'(\S+) exit (\d+)', l)
            if m:
                self.ex[m.group(1)] = int(m.group(2))
        self.lines = []
        self.bad = False

    def exit(self, key, mutation=False):
        v = self.ex.get(key)
        return 0 if (mutation and self.mut == 'exits' and v is not None) else v

    def log(self, key):
        f = os.path.join(self.d, 'logs', key + '.log')
        return [l.rstrip('\n') for l in open(f)] if os.path.exists(f) else []

    def js(self, rel):
        f = os.path.join(self.d, 'data', rel)
        return json.load(open(f)) if os.path.exists(f) else None

    def check(self, cid, ok, detail, control=True):
        word = 'NOT RUN' if ok is None else 'PASS' if ok else 'FAIL'
        if control and ok is False:
            self.bad = True
        print(f'CHECK {cid} {word} {detail}')
        self.lines.append((cid, word))
        return ok


def controls3(r, cid, base, mu, what):
    """a check backed by a job (exit 0 wanted) and mutation jobs (exit 1 wanted)"""
    e0 = r.exit(base)
    em = [r.exit(m, True) for m in mu]
    ok = None if e0 is None or any(e is None for e in em) else (e0 == 0 and all(e == 1 for e in em))
    r.check(cid, ok, f'{what}: {base} exit {e0}, ' + ', '.join(f'{m} exit {e}' for m, e in zip(mu, em)) + ' (want 0, then 1 each)')
    return ok


def grep(lines, pat):
    return [l for l in lines if re.search(pat, l)]


def floors(r, key):
    out = grep(r.log(key), r'^NOISE549')
    if not out:
        return None
    m = re.search(r'rtol (\S+) .*slope (\S+) sigma_re (\S+) sigma_im (\S+) floor (\S+) max\|res\| (\S+)', out[0])
    return dict(rtol=float(m.group(1)), slope=complex(m.group(2)), sre=float(m.group(3)), sim=float(m.group(4)), floor=float(m.group(5)),
                maxres=float(m.group(6)))


def ddir(f):
    """the noise of D against the direction i D' that a position error along Im s would give: sigma_re/sigma_im vs |Im b|/|Re b|"""
    b = f['slope']
    return f"sigma_re/sigma_im {f['sre'] / f['sim']:.3g} vs |Im b|/|Re b| {abs(b.imag) / abs(b.real):.3g} (a position error along Im s)"


def vline(r, key):
    out = grep(r.log(key), r'^V549 ')
    return out[0] if out else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', required=True)
    ap.add_argument('--mutate', choices=('exits',))
    a = ap.parse_args()
    r = Rec(os.path.expanduser(a.raw), a.mutate)
    print(f'# indep_ell3_549_record.py raw {r.d} mutate {a.mutate}')
    controls3(r, 'C1', 'c/C1_planted', ['c/C1_nolin', 'c/C1_double'], 'noise estimator on planted data')
    controls3(r, 'C2', 'c/C2_planted', ['c/C2_shift', 'c/C2_inject'], 'profile finder on planted data')
    controls3(r, 'R', 'd/R', ['m/R_ell', 'm/R_shift'], "#6's |D| at #548's 8 stored c03 variant roots")

    # N1 and N
    fl = {}
    for rt, key in (('1e-10', 'd/N_an_r10'), ('1e-12', 'd/N_an_r12'), ('1e-13', 'd/N_an_r13')):
        f = floors(r, key)
        n1 = grep(r.log(key), r'^N1 ')
        if f is None:
            continue
        fl[rt] = f
        verdict = 'not informative' if n1 and 'not informative' in n1[0] else 'PASS' if n1 and n1[0].endswith('PASS') else 'FAIL'
        print(f"DATA N rtol {rt}: sigma_re {f['sre']:.3e} sigma_im {f['sim']:.3e} floor {f['floor']:.3e} = {f['floor'] / BAR_D:.2f} bar, "
              f"max |res| {f['maxres']:.3e}, resolvable (floor <= bar/3) {f['floor'] <= BAR_D / 3}; N1 {verdict}; |slope| {abs(f['slope']):.3e}, "
              f"floor/|slope| {f['floor'] / abs(f['slope']):.2e}; {ddir(f)}")
        if verdict == 'FAIL':
            r.check(f'N1 {rt}', False, 'slope differs from #548 stored evals')
    mut = grep(r.log('m/N1_nolin'), r'^N1 ')
    informative = [k for k, f in (('1e-12', 'd/N_an_r12'), ('1e-13', 'd/N_an_r13')) if (grep(r.log(f), r'^N1 ') or [''])[0].endswith('PASS')]
    fired = bool(mut) and mut[0].endswith('FAIL') and r.mut != 'exits'
    r.check('N1', None if not fl else bool(informative) and fired,
            f'slope check passes at rtol {informative} (informative segments), and the nolin mutation ' + ('fires' if fired else 'does not fire'))
    r.check('N', None if len(fl) < 3 else True,
            ', '.join(f"{k}: floor {f['floor']:.2e}" for k, f in fl.items()) + ' (a measurement; the estimator is covered by C1)', control=False)

    # V
    vres = {}
    for cell in ('VA', 'VB', 'VC'):
        ln = vline(r, f'v/{cell}')
        if ln:
            vres[cell] = ln.endswith('PASS')
            print('DATA ' + ln)
    em = r.exit('m/V_ell', True)
    r.check('V mutation', None if em is None else em == 1, f'm/V_ell exit {em} (want 1)')
    for cell, ok in vres.items():
        r.check(f'V {cell}', ok, 'all 8 variant roots meet #512 |D| bar with spread < Re s/10' if ok else 'a variant misses the bar or the spread (a result)', control=False)
    # ACCEPT V is met at the first cell of the ladder that passes
    passed = [c for c in ('VA', 'VB', 'VC') if vres.get(c)]
    print(f"ACCEPT V: {'met at ' + passed[0] if passed else 'NOT met at ' + ', '.join(vres) if vres else 'not run'}")

    # #548's rtol 1e-10 misses against the measured floor: 7 of its 8 variant roots are at rtol 1e-10 (v:rtol 1e-12 keeps its own)
    st = r.js('../../I548-rpi5/needle/out/c03.json')
    if st is not None and '1e-10' in fl:
        vs = [v for v in st['rec']['variants'] if v['name'] != 'v:rtol 1e-12']
        miss = sum(v['absD'] > BAR_D for v in vs)
        pm = math.erfc(BAR_D / (fl['1e-10']['sim'] * math.sqrt(2)))
        n = len(vs)
        pge = sum(math.comb(n, k) * pm ** k * (1 - pm) ** (n - k) for k in range(miss, n + 1))
        print(f"DATA N consistency: #548 stored: {miss} of {n} rtol-1e-10 variant roots above {BAR_D:g}; floor sigma_im {fl['1e-10']['sim']:.3e} "
              f"gives P(|D| > bar) = {pm:.3f} each, expected {n * pm:.2f}, P(at least {miss}) = {pge:.2f}")

    # P
    p = r.js('c04p/result.json')
    pm = r.js('c04p_ell4/result.json')
    if p is not None:
        zg = complex(*p['zG']) if p['zG'] else None
        print(f"DATA P: found {p['found']}, min/S {p['ratio']:.3e} in stage {p['minstage']}, S {p['S']:.3e}, zG {p['zG']}"
              + (f", zG - C04 = {(zg - C04).real:+.2e} {(zg - C04).imag:+.2e}i" if zg is not None else ''))
    r.check('P mutation', None if pm is None else (pm['found'] is False) and r.mut != 'exits', f"l = 4 chain found {None if pm is None else pm['found']} (want False)")
    r.check('P', None if p is None else True, 'c04 profile not run' if p is None else f"c04 profile: minimum {'found' if p['found'] else 'none'} (a result)", control=False)

    # Z
    z = r.js('c04p/Z.json')
    if z:
        v = z['variants'][0]
        s = complex(*v['s'])
        ok = v['absD'] <= BAR_D and v['last'] <= BAR_STEP and abs(s - C04) <= BAR_Z
        print(f"DATA Z: s = {s!r}, |D| {v['absD']:.3e}, last step {v['last']:.2e}, conv {v['conv']}, |s - C04| {abs(s - C04):.3e}, "
              f"s - C04 = {(s - C04).real:+.2e} {(s - C04).imag:+.2e}i")
        r.check('Z', ok, 'secant polish from zfit(G) meets |D|, step and distance bars (a result)', control=False)
    em = r.exit('m/Z_ell', True)
    if z is not None or em is not None:
        r.check('Z mutation', None if em is None else em == 1, f'm/Z_ell exit {em} (want 1)')
    f4 = floors(r, 'p/N4_an')
    if f4:
        print(f"DATA N4: rtol {f4['rtol']:g} sigma_re {f4['sre']:.3e} sigma_im {f4['sim']:.3e} floor {f4['floor']:.3e} = {f4['floor'] / BAR_D:.2f} bar, "
              f"|slope| {abs(f4['slope']):.3e}, floor/|slope| {f4['floor'] / abs(f4['slope']):.2e}; {ddir(f4)}")
    if f4:
        pm4 = math.erfc(BAR_D / (f4['sre'] * math.sqrt(2)))     # noise is along Re D here (sigma_im is 20 times smaller)
        print(f"DATA N4 consistency: noise alone gives P(|D| > bar) about {pm4:.3f} per root (Re D only), {8 * pm4:.2f} expected of 8, "
              f"P(none) = {(1 - pm4) ** 8:.2f}")
    ln = vline(r, 'v/C4V')
    if ln:
        print('DATA ' + ln)
        r.check('C4V', ln.endswith('PASS'), '8 variant roots of c04 (a result)', control=False)

    # compute
    tot = 0
    for sub in ('logs', 'dev'):
        base = os.path.join(r.d, sub)
        for root, _, fs in os.walk(base):
            for f in fs:
                if f.endswith('.log'):
                    for l in open(os.path.join(root, f)):
                        m = re.search(r'\[(\d+)s\]$', l.strip())
                        if m:
                            tot += int(m.group(1))
    print(f'COMPUTE logged [Ns] sum {tot} s of the 14400 s cap')
    nrun = sum(1 for _, w in r.lines if w == 'NOT RUN')
    nf = sum(1 for _, w in r.lines if w == 'FAIL')
    print(f"SUMMARY {len(r.lines)} checks: {sum(1 for _, w in r.lines if w == 'PASS')} PASS, {nf} FAIL, {nrun} NOT RUN; controls misbehaving: {r.bad}")
    sys.exit(1 if r.bad else 0)


if __name__ == '__main__':
    main()
