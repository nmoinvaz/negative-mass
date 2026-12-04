"""
#550 record: evaluates the checks of the raw README (I550-rpi5) from the logs and JSON of the runs of record.

  python indep_ell3_550_record.py [--raw DIR] [--mutate NAME]

Reads logs/<group>/<tag>.log (the last line is `exit N`), data/v/*.json and #548's and #549's stored cells and roots. Prints one line per
check (`PASS`/`FAIL`), one per mutation row (`fires`/`MISSED`), the tables of the cells and roots, the predictions and the compute.
Exit status 1 when a check fails or a mutation row is MISSED. With --mutate=NAME one evaluator mutation is applied to the values read and
the run must exit 1 (the check named below fires):
  sign3 (S3)   Re s of every new80 value of c03 negated        spread3 (S3)  +2e-8 on the same values
  sign4 (S4)   Re s of every new80 value of c04 negated        r1shift (R1, R1')  reference + 1e-12
  a4id (A4)    new80 in place of the qeps and alpha cells      vrshift (VR)  offset roots + 1e-11
"""
import argparse, glob, json, os, re, sys

BAR_D = 1e-8
BARS = dict(B1_du=7e-8, B1_dM=1e-7, B1_dw=4e-10, B2_dw=1e-10, B2_dM=1e-9, R1=1e-13, VR=1e-12, FL=BAR_D / 3, A4=10.0)
RAW0 = os.path.expanduser('~/Source/negative-mass-raw')
CELL = re.compile(r'^CELL .*converged=(yes|no).* s = (\S+) ([+-]\S+)i \|ds\|=(\S+)')
DIFF = re.compile(r'max \|du\| / max\|u\| ([0-9.e+-]+),.*omega ([+-][0-9.e+-]+), M ([+-][0-9.e+-]+)$', re.M)
NOISE = re.compile(r'^NOISE549 (\S+) rtol (\S+) variant (.+?): n \d+ .*? floor (\S+) max')


class Rec:
    def __init__(self, raw, mut):
        self.raw, self.mut = raw, mut
        self.D = os.path.join(raw, 'I550-rpi5')
        self.checks, self.rows, self.out = [], [], []

    def p(self, s=''):
        self.out.append(s)
        print(s)

    def log(self, g, t):
        f = os.path.join(self.D, 'logs', g, t + '.log')
        if not os.path.exists(f):
            return None, None
        ls = open(f).read().splitlines()
        ex = int(ls[-1].split()[1]) if ls and ls[-1].startswith('exit ') else None
        return '\n'.join(ls), ex

    def check(self, cid, ok, txt):
        self.checks.append((cid, bool(ok)))
        self.p(f"{'PASS' if ok else 'FAIL'} {cid}: {txt}")

    def row(self, cid, fires, txt):
        self.rows.append((cid, bool(fires)))
        self.p(f"  mutation {cid}: {'fires' if fires else 'MISSED'}: {txt}")


def cell(text):
    m = None
    for ln in (text or '').splitlines():
        m = CELL.match(ln) or m
    if not m:
        return None
    return dict(conv=m.group(1) == 'yes', s=complex(float(m.group(2)), float(m.group(3))), ds=float(m.group(4)))


def root(path, name='v:base'):
    for v in json.load(open(path))['variants']:
        if v['name'] == name:
            return complex(*v['s'])
    raise KeyError((path, name))


def vcheck(path):
    d = json.load(open(path))
    vs = d['variants']
    b = next(v for v in vs if v['name'] == 'v:base')
    zb = complex(*b['s'])
    sp = max(abs(complex(*v['s']) - zb) for v in vs)
    nD = sum(v['absD'] <= BAR_D for v in vs)
    ok = len(vs) == 8 and nD == 8 and sp < zb.real / 10
    return ok, f"{nD}/{len(vs)} |D| <= {BAR_D:g} (max {max(v['absD'] for v in vs):.2e}), steps <= 1e-10 {sum(v['last'] <= 1e-10 for v in vs)}/{len(vs)}, " \
        f"spread {sp:.2e} (bar Re s_base/10 = {zb.real / 10:.2e}), min Re s {min(complex(*v['s']).real for v in vs):+.4e}, all conv {all(v['conv'] for v in vs)}", \
        {v['name']: complex(*v['s']) for v in vs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default=RAW0)
    ap.add_argument('--mutate', default=None, choices=('sign3', 'spread3', 'sign4', 'r1shift', 'a4id', 'vrshift'))
    a = ap.parse_args()
    R = Rec(a.raw, a.mutate)
    mut = a.mutate
    P = R.p
    P(f"#550 record, raw folder {R.D}, evaluator mutation {mut}")

    # ---- build checks and their mutations
    P('\n== build of the new star, W (wrapper)')
    for cid, clean, muts in (('P1', 'P1', ['nosrc', 'hscale', 'bcl', 'double', 'qrel', 'lam']), ('P2', 'P2', ['q', 'w', 'lam', 'mu']),
                             ('C1/C2', 'C12', ['tail', 'coarse']), ('E2', 'E2', ['dx']), ('B0', 'B0', ['bgq', 'bglam']), ('W1/W2', 'W', ['wal', 'wu', 'wm']),
                             ('Q1', 'Q1', ['nolin', 'double'])):
        g = dict(P1='p', P2='p', C12='p', E2='p', B0='p', W='v', Q1='q')[clean]
        t, ex = R.log(g, clean)
        key = [ln for ln in (t or '').splitlines() if re.match(r'(P1|P2|C1|C2|E2|W1|W2|RESULT|PLANT|background)', ln)]
        R.check(cid, ex == 0, f"exit {ex}" + (': ' + ' | '.join(k[:150] for k in key) if key else ''))
        for m in muts:
            tag = {'E2': 'E2_dx', 'B0': f'B0_{m}', 'W': f'W_{m}', 'Q1': f'Q1_{m}', 'C12': f'C12_{m}'}.get(clean, f'{clean}_{m}')
            tm, em = R.log(g, tag)
            fired = em == 1
            if clean == 'C12':
                c2 = [ln for ln in (tm or '').splitlines() if ln.startswith('C2 R x1.25')]
                fired = fired and (bool(c2) and 'FAIL' in c2[0] if m == 'tail' else 'FAIL' in (tm or ''))
            if clean == 'W':
                fired = fired and all(any(ln.startswith(w) and 'FAIL' in ln for ln in (tm or '').splitlines()) for w in ('W1', 'W2'))
            R.row(f'{cid}/{m}', fired, f"exit {em}")

    # ---- B1, B2
    P('\n== B1, B2: new80 against snap and #529 (new - snap)')
    sg = {}
    for L in (60, 50):
        t, ex = R.log('d', f'B1_L{L}')
        m = DIFF.search(t or '')
        du, dw, dM = (float(m.group(1)), float(m.group(2)), float(m.group(3))) if m else (float('nan'),) * 3
        sg[L] = dM
        ok = m and du <= BARS['B1_du'] and abs(dM) <= BARS['B1_dM'] and abs(dw) <= BARS['B1_dw']
        R.check(f'B1 L={L}', ok, f"du {du:.2e} (bar {BARS['B1_du']:g}), dM {dM:+.2e} ({BARS['B1_dM']:g}), domega {dw:+.2e} ({BARS['B1_dw']:g})")
        to, _ = R.log('d', f'B1own_L{L}')
        mo = DIFF.search(to or '')
        P(f"  no bar: own130 - new80 at L = {L}: " + (f"du {float(mo.group(1)):.2e} domega {float(mo.group(2)):+.2e} dM {float(mo.group(3)):+.2e}" if mo else 'missing'))
        for mm in ('alpha', 'qeps'):
            tm, _ = R.log('d', f'B1_{mm}_L{L}')
            q = DIFF.search(tm or '')
            if q:
                v = (float(q.group(1)), float(q.group(2)), float(q.group(3)))
                R.row(f'B1 L={L}/{mm}', v[0] > BARS['B1_du'] or abs(v[2]) > BARS['B1_dM'] or abs(v[1]) > BARS['B1_dw'], f"du {v[0]:.2e} domega {v[1]:+.2e} dM {v[2]:+.2e}")
            else:
                R.row(f'B1 L={L}/{mm}', False, 'log missing')
    ref = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'indep_star529_output.txt')).read()
    mo = re.search(r'^own\s+omega (\S+) M (\S+)$', ref[ref.index('star_a1.3000.npz'):], re.M)
    w529, M529 = float(mo.group(1)), float(mo.group(2))
    bt, _ = R.log('b', 'build80')
    mb = re.search(r'BUILD550 omega (\S+) M (\S+)', bt or '')
    wn, Mn = (float(mb.group(1)), float(mb.group(2))) if mb else (float('nan'),) * 2
    R.check('B2', mb and abs(wn - w529) <= BARS['B2_dw'] and abs(Mn - M529) <= BARS['B2_dM'],
            f"omega {wn!r} M {Mn!r} against #529's own star {w529!r} {M529!r}: domega {wn - w529:+.2e} (bar {BARS['B2_dw']:g}), dM {Mn - M529:+.2e} ({BARS['B2_dM']:g})")
    for mm in ('nu0', 'alpha', 'qeps'):
        tm, _ = R.log('b', f'build_{mm}')
        q = re.search(r'BUILD550 omega (\S+) M (\S+)', tm or '')
        if q:
            dw_, dM_ = float(q.group(1)) - w529, float(q.group(2)) - M529
            R.row(f'B2/{mm}', abs(dw_) > BARS['B2_dw'] or abs(dM_) > BARS['B2_dM'], f"domega {dw_:+.2e} dM {dM_:+.2e}")
        else:
            R.row(f'B2/{mm}', False, 'log missing')

    # ---- #501's cells
    P('\n== #501 cells (s, converged); tail true1')
    BGS = ('snap', 'own130', 'new80')
    C = {}
    for bg in BGS:
        for c in ('c03', 'c04'):
            for L in (50, 60):
                C[bg, c, L] = cell(R.log('c', f'{bg}_{c}_L{L}')[0])
    for k in ('qeps', 'alpha'):
        C[k, 'c03', 50] = cell(R.log('c', f'{k}_c03_L50')[0])
    for k, v in C.items():
        P(f"  {k[0]:7s} {k[1]} L={k[2]}: " + (f"Re s {v['s'].real:+.12e} Im s {v['s'].imag:.12f} converged {v['conv']} |ds| {v['ds']:.1e}" if v else 'missing'))
    allc = all(C[k] and C[k]['conv'] for k in C if k[0] in BGS)
    R.check('cells', allc, f"{sum(1 for k in C if k[0] in BGS and C[k] and C[k]['conv'])} of 12 converged")
    if mut == 'a4id':
        C['qeps', 'c03', 50] = C['alpha', 'c03', 50] = C['new80', 'c03', 50]
    d_new = abs(C['new80', 'c03', 50]['s'] - C['snap', 'c03', 50]['s'])
    dq, da = (abs(C[k, 'c03', 50]['s'] - C['snap', 'c03', 50]['s']) for k in ('qeps', 'alpha'))
    if mut in ('sign3', 'spread3', 'sign4'):
        cc = 'c03' if mut != 'sign4' else 'c04'
        for L in (50, 60):
            v = C['new80', cc, L]
            v['s'] = complex(-v['s'].real if mut != 'spread3' else v['s'].real + 2e-8, v['s'].imag)

    # R1
    ok, txt = True, []
    for c in ('c03', 'c04'):
        r = cell(open(os.path.join(a.raw, 'I548-rpi5', 'logs', 'c', f'L50_N451_true1_{c}.log')).read())
        ref_s = r['s'] + (1e-12 if mut == 'r1shift' else 0)
        d = abs(C['snap', c, 50]['s'] - ref_s)
        ok &= d <= BARS['R1']
        txt.append(f"{c} {d:.2e}")
    R.check('R1', ok, f"#501 on snap (50, 451) against #548's stored cells: distances {', '.join(txt)} (bar {BARS['R1']:g})")

    # S3, S4
    P('\n== S3, S4')
    ok3, t3 = True, []
    for L in (50, 60):
        re_ = [C[bg, 'c03', L]['s'].real for bg in BGS]
        sp = max(re_) - min(re_)
        good = min(re_) > 0 and sp < C['snap', 'c03', L]['s'].real / 3
        ok3 &= good
        t3.append(f"L={L}: Re s {' '.join(f'{x:+.4e}' for x in re_)}, spread {sp:.2e} (bar Re s/3 = {C['snap', 'c03', L]['s'].real / 3:.2e})")
    D6 = lambda f, nm='v:base': root(os.path.join(R.D, 'data', 'v', f), nm)
    s6, sn = D6('R1.json'), D6('VN.json')
    if mut in ('sign3', 'spread3'):
        sn = complex(-sn.real if mut == 'sign3' else sn.real + 2e-8, sn.imag)
    good6 = min(s6.real, sn.real) > 0 and abs(sn.real - s6.real) < s6.real / 3
    ok3 &= good6
    t3.append(f"#6 v:base: Re s S6 {s6.real:+.4e} new80 {sn.real:+.4e}, difference {sn.real - s6.real:+.2e} (bar Re s/3 = {s6.real / 3:.2e})")
    R.check('S3', ok3, 'c03: ' + '; '.join(t3))
    c4s6, c4n = D6('R1c.json'), D6('C4VN.json')
    if mut == 'sign4':
        c4n = complex(-c4n.real, c4n.imag)
    sg4 = {(bg, L): C[bg, 'c04', L]['s'].real for bg in BGS for L in (50, 60)}
    sgn = {x > 0 for x in sg4.values()} | {c4s6.real > 0, c4n.real > 0}
    P(f"  c04 Re s: #501 {', '.join(f'{k[0]} L={k[1]} {v:+.4e}' for k, v in sg4.items())}; #6 S6 {c4s6.real:+.4e} new80 {c4n.real:+.4e}")
    R.check('S4', len(sgn) == 1, f"c04 Re s has the sign {'+' if True in sgn and len(sgn) == 1 else '-' if len(sgn) == 1 else 'both'} on all 8 values"
            + ('' if len(sgn) == 1 else ' (NOT RESOLVED)'))
    S60 = max(abs(C[x, 'c04', 60]['s'] - C[y, 'c04', 60]['s']) for x in BGS for y in BGS)
    rr = [C[bg, 'c04', 60]['s'].real for bg in BGS]
    P(f"  no bar: #548's SIGN in its declared form, 10 S(60) = {10 * S60:.2e} against Re s {C['snap', 'c04', 60]['s'].real:.3e}: "
      f"{'holds' if C['snap', 'c04', 60]['s'].real > 10 * S60 else 'FAILS'}; in Re s alone, 10 x spread of Re s over backgrounds {10 * (max(rr) - min(rr)):.2e}: "
      f"{'holds' if min(rr) > 10 * (max(rr) - min(rr)) else 'FAILS'}")
    for c in ('c03', 'c04'):
        for L in (50, 60):
            P(f"  no bar: new80 - snap {c} L={L}: Re s {C['new80', c, L]['s'].real - C['snap', c, L]['s'].real:+.2e} Im s {C['new80', c, L]['s'].imag - C['snap', c, L]['s'].imag:+.2e}")

    # A4
    R.check('A4', min(dq, da) >= BARS['A4'] * d_new, f"shifts from snap: new80 {d_new:.2e}, qeps {dq:.2e} ({dq / d_new:.0f} x), alpha {da:.2e} ({da / d_new:.0f} x), bar {BARS['A4']:g} x")
    P("  no bar: wrong-star cells - snap, c03 L=50: " + ', '.join(
        f"{k} Re s {C[k, 'c03', 50]['s'].real - C['snap', 'c03', 50]['s'].real:+.2e}" for k in ('qeps', 'alpha')))

    # ---- #6
    P('\n== #6 roots (rtol 1e-12, tol 1e-14)')
    VB = os.path.join(a.raw, 'I549-rpi5', 'data', 'c03', 'VB.json')
    C4V = os.path.join(a.raw, 'I549-rpi5', 'data', 'c04p', 'C4V.json')
    sh = 1e-12 if mut == 'r1shift' else 0
    d1, d1c = abs(s6 - (root(VB) + sh)), abs(c4s6 - (root(C4V) + sh))
    R.check("R1'", d1 <= BARS['R1'] and d1c <= BARS['R1'], f"#6 on S6, v:base: c03 {d1:.2e}, c04 {d1c:.2e} from #549's stored roots (bar {BARS['R1']:g})")
    dn1, dn1c = abs(D6('VN.json') - root(VB)), abs(D6('C4VN.json') - root(C4V))
    R.row("R1'/--bg new", dn1 > BARS['R1'] and dn1c > BARS['R1'], f"the new80 roots differ from the references by {dn1:.2e} (c03), {dn1c:.2e} (c04)")
    shift6 = D6('VN.json') - s6
    shift6c = D6('C4VN.json') - c4s6
    P(f"  new80 - S6, v:base: c03 Re s {shift6.real:+.2e} Im s {shift6.imag:+.2e}; c04 Re s {shift6c.real:+.2e} Im s {shift6c.imag:+.2e}")
    for cid, f, m_f in (('VN', 'VN.json', 'Vmut.json'), ('C4VN', 'C4VN.json', 'C4Vmut.json')):
        ok, txt, _ = vcheck(os.path.join(R.D, 'data', 'v', f))
        R.check(cid, ok, txt)
        mp = os.path.join(R.D, 'data', 'v', m_f)
        if os.path.exists(mp):
            v = json.load(open(mp))['variants'][0]
            R.row(cid, v['absD'] > BAR_D or not v['conv'], f"l = 4 root |D| {v['absD']:.2e}, conv {v['conv']}")
        else:
            R.row(cid, False, 'json missing')
    ref_n = vcheck(os.path.join(R.D, 'data', 'v', 'VN.json'))[2]
    ref_s = vcheck(VB)[2]
    for off in ('A', 'B'):
        for bg, rf in (('snap', ref_s), ('new', ref_n)):
            ok, txt, roots = vcheck(os.path.join(R.D, 'data', 'v', f'VR_{off}_{bg}.json'))
            dmax = max(abs(roots[k] + (1e-11 if mut == 'vrshift' else 0) - rf[k]) for k in rf)
            R.check(f'VR {off} {bg}', ok and dmax <= BARS['VR'], f"{txt}; start independence max |s_v - s_v(C03 start)| {dmax:.2e} (bar {BARS['VR']:g})")

    # ---- floors
    P('\n== FL: |D| floors (noise.py), rtol 1e-12')
    fl = {}
    for f in sorted(glob.glob(os.path.join(R.D, 'logs', 'fl', 'FLn_*.log'))):
        if '_add_' in f:
            continue
        for ln in open(f).read().splitlines():
            m = NOISE.match(ln)
            if m:
                fl[os.path.basename(f)[:-4]] = (m.group(1), float(m.group(2)), m.group(3), float(m.group(4)))
    okfl = True
    for k, (j, rt, vn, fv) in sorted(fl.items()):
        if 'mut' in k:
            R.row('FL', fv > BARS['FL'], f"v:base at rtol {rt:g} on new80: floor {fv:.2e} (bar {BARS['FL']:.2e})")
        else:
            okfl &= fv <= BARS['FL']
            P(f"  {j:18s} {vn:16s} floor {fv:.2e} ({fv / BARS['FL']:.2f} x bar) {'ok' if fv <= BARS['FL'] else 'ABOVE'}")
    for f in sorted(glob.glob(os.path.join(R.D, 'logs', 'fl', 'FLn_add_*.log'))):
        for ln in open(f).read().splitlines():
            m = NOISE.match(ln)
            if m:
                P(f"  added control (README, last section; not a registered row, not counted): v:base on {'S6' if 'snap' in m.group(1) else 'new80'} at rtol {float(m.group(2)):g}: floor "
                  f"{float(m.group(4)):.2e} ({float(m.group(4)) / BARS['FL']:.2f} x bar) {'above the bar' if float(m.group(4)) > BARS['FL'] else 'below the bar'}")
    n_exp = 7 + 8
    R.check('FL', okfl and sum('mut' not in k for k in fl) == n_exp, f"{sum('mut' not in k for k in fl)} of {n_exp} floors read, all <= {BARS['FL']:.2e}: {okfl}")

    # ---- sensitivity ratio and predictions (no acceptance)
    P('\n== diagnostics, no bar')
    mW, _ = R.log('v', 'W')
    mm = re.search(r'M = (\S+), w =', mW or '')
    M6 = float(mm.group(1)) if mm else float('nan')
    r501 = (C['new80', 'c03', 50]['s'].imag - C['snap', 'c03', 50]['s'].imag) / sg[50] if sg.get(50) else float('nan')
    r6 = shift6.imag / (Mn - M6)
    P(f"  d(Im s)/d(M_ext): #501 {r501:.3e} ({C['new80', 'c03', 50]['s'].imag - C['snap', 'c03', 50]['s'].imag:+.2e} / {sg[50]:+.2e}), #6 {r6:.3e} "
      f"({shift6.imag:+.2e} / {Mn - M6:+.2e}); agree within 30 %: {abs(r501 - r6) <= 0.3 * abs(r501)}")
    P('\n== predictions of the README (hit/missed; the bands are stated here, none is an acceptance)')

    def pred(txt, hit):
        P(f"  {'hit   ' if hit else 'missed'} {txt}")
    m_b1 = DIFF.search(R.log('d', 'B1_L60')[0] or '')
    m_ow = DIFF.search(R.log('d', 'B1own_L60')[0] or '')
    if m_b1:
        du, dw, dM = (float(x) for x in m_b1.groups())
        pred(f"B1 L=60: du {du:.3e} (3.5e-8 within 10 %), dM {dM:+.3e} (4.95e-8 within 5 %), domega {dw:+.3e} (2.0e-10 within 10 %)",
             abs(du - 3.5e-8) <= 3.5e-9 and abs(abs(dM) - 4.95e-8) <= 0.05 * 4.95e-8 and abs(abs(dw) - 2.0e-10) <= 2e-11)
    if m_ow:
        pred(f"new80 within 3e-10 of own130 in du: {float(m_ow.group(1)):.2e}", float(m_ow.group(1)) <= 3e-10)
    for c in ('c03', 'c04'):
        dz = C['new80', c, 50]['s'] - C['snap', c, 50]['s']
        pred(f"#501 {c} new80 - snap (50, 451): Re s {dz.real:+.2e} (|.| <= 1e-13), Im s {dz.imag:+.2e} (3e-10 to 1.2e-9)",
             abs(dz.real) <= 1e-13 and 3e-10 <= dz.imag <= 1.2e-9)
        per = [max(C[bg, c, L]['s'].real for bg in BGS) - min(C[bg, c, L]['s'].real for bg in BGS) for L in (50, 60)]
        res = [C[bg, c, L]['s'].real for bg in BGS for L in (50, 60)]
        lim = 3e-12 if c == 'c03' else 1e-13
        pred(f"#501 {c} spread of Re s over the backgrounds at a fixed grid {per[0]:.2e} (L = 50), {per[1]:.2e} (L = 60) (<= {lim:.0e}; over the grids as "
             f"well {max(res) - min(res):.2e}, no bar)", max(per) <= lim)
    pred(f"#6 c03 new80 - S6: Im s {shift6.imag:+.2e} (1e-12 to 1e-11), Re s {shift6.real:+.2e} (|.| <= 1e-13)",
         1e-12 <= shift6.imag <= 1e-11 and abs(shift6.real) <= 1e-13)
    pred(f"d(Im s)/d(M_ext) {r501:.2e} and {r6:.2e} (each within 30 % of 1.2e-2, and of each other)",
         all(abs(x - 1.2e-2) <= 0.3 * 1.2e-2 for x in (r501, r6)) and abs(r501 - r6) <= 0.3 * abs(r501))
    fb = [v for k, v in fl.items() if k == 'FLn_new_0']
    pred("VN 8 of 8 within the |D| bar", vcheck(os.path.join(R.D, 'data', 'v', 'VN.json'))[0])
    pred(f"new80 v:base floor {fb[0][3]:.2e} (1.9e-9 within 30 %)" if fb else 'new80 v:base floor: not read', bool(fb) and abs(fb[0][3] - 1.9e-9) <= 0.3 * 1.9e-9)
    pred(f"#548's SIGN for c04 in its declared form fails again: 10 S(60) = {10 * S60:.2e} against Re s {C['snap', 'c04', 60]['s'].real:.3e}",
         C['snap', 'c04', 60]['s'].real <= 10 * S60)

    tot = 0
    for f in glob.glob(os.path.join(R.D, 'logs', '*', '*.log')) + glob.glob(os.path.join(R.D, 'dev', '*.log')):
        for ln in open(f).read().splitlines():
            m = re.search(r'\[(\d+)s\]$', ln)
            if m:
                tot += int(m.group(1))
    P(f"  compute summed from the logs ([Ns], dev/ included, 7200 s of it the bounded unlogged estimate): {tot} s of 21600 s")
    nf = [c for c, ok in R.checks if not ok]
    nm = [c for c, ok in R.rows if not ok]
    P(f"\nSUMMARY {len(R.checks) - len(nf)} of {len(R.checks)} checks PASS, {len(R.rows) - len(nm)} of {len(R.rows)} mutation rows fire; FAIL: {nf}; MISSED: {nm}")
    if mut:
        tgt = dict(sign3=('S3',), spread3=('S3',), sign4=('S4',), r1shift=('R1', "R1'"), a4id=('A4',), vrshift=('VR',))[mut]
        fires = any(c == t or c.startswith(t + ' ') for c in nf for t in tgt)
        P(f"MUTATION {mut}: {'FIRES' if fires else 'MISSED'} (failed checks {nf}, expected one of {tgt})")
        sys.exit(1 if fires else 2)
    sys.exit(1 if (nf or nm) else 0)


if __name__ == '__main__':
    main()
