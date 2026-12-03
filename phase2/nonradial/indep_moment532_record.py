"""
#532: evaluate the declared checks of the raw README against the logs of record and print the table that the closing
comment and the note quote.  Exit 1 when any check is not met (a "not met" is a result, not an error).

Usage: python indep_moment532_record.py [--raw ~/Source/negative-mass-raw/I532-rpi5] [--stage 1|2|all]
Stage 2 bars: raw README, 'Declared checks, bars and mutations, stage 2'.
Checks, bars and mutations are those declared in the raw README; none is changed here.
"""
import argparse, glob, os, re, sys

REF = {'3a': complex(-1.062289865e-07, 0.133217383804), '3b': complex(-8.968263267e-08, 0.138146034155)}
NUM = r'([-+]?[0-9.]+(?:e[-+]?[0-9]+)?)'


def read(raw, name):
    p = os.path.join(raw, 'logs', 'real', name + '.log')
    return open(p).read() if os.path.exists(p) else None


def rc(text):
    m = re.findall(r'^exit (\d+)', text, re.M)
    return int(m[-1]) if m else None


def newton(text):
    """the NEWTON / QNEWTON lines: list of dicts"""
    out = []
    for m in re.finditer(r'^(?:Q)?NEWTON .*?converged=(yes|no) its=(\d+) s = ' + NUM + ' ' + NUM + r'i \|ds\|=(\S+)', text, re.M):
        out.append(dict(conv=m.group(1) == 'yes', its=int(m.group(2)), s=complex(float(m.group(3)), float(m.group(4))),
                        ds=float(m.group(5))))
    return out


def moment(text):
    m = re.search(r'^MOMENT .*?mu0 = ' + NUM + NUM + r'i mu1 = .*? z = ' + NUM + ' ' + NUM + 'i', text, re.M)
    if not m:
        return None
    return dict(mu0=complex(float(m.group(1)), float(m.group(2))), z=complex(float(m.group(3)), float(m.group(4))))


def stage1(raw, rows):
    # S1
    t = read(raw, 'S1_none')
    if t is None:
        rows.append(('S1', 'NOT RUN', ''))
    else:
        m = moment(t)
        ok = m and abs(m['mu0'] - 1) <= 0.02 and rc(t) == 0
        d = re.search(r'dist_ref=(\S+)', t)
        rows.append(('S1', 'met' if ok else 'NOT MET', f"mu0 {m['mu0']:.6f}, dist {d.group(1) if d else '?'} (bar 1e-9)"))
        for mu in ('orient', 'ds', 'dsign', 'nocenter', 'kcoarse'):
            tm = read(raw, f'S1_mut_{mu}')
            if tm is None:
                rows.append((f'S1 --mutate={mu}', 'NOT RUN', ''))
                continue
            rows.append((f'S1 --mutate={mu}', 'fires' if rc(tm) == 1 else 'DOES NOT FIRE', f'exit {rc(tm)}'))
    # X1
    t = read(raw, 'X1')
    rows.append(('X1', 'NOT RUN' if t is None else ('met' if rc(t) == 0 else 'NOT MET'), '' if t is None else
                 ' '.join(re.findall(r'^X1[a-d] .*', t, re.M))[:200]))
    for mu in ('extk', 'extlog', 'extm'):
        tm = read(raw, f'X1_mut_{mu}')
        rows.append((f'X1 --mutate={mu}', 'NOT RUN' if tm is None else ('fires' if rc(tm) == 1 else 'DOES NOT FIRE'),
                     '' if tm is None else f'exit {rc(tm)}'))
    # C0a, C0b
    for ext in ('none', 'yukawa'):
        for mode in ('raw', 'eq'):
            t = read(raw, f'C0_{ext}_{mode}_3a_L70_N631')
            tag = f'C0{"a" if ext == "none" else "b"} {ext} {mode}'
            if t is None or not newton(t):
                rows.append((tag, 'NOT RUN', ''))
                continue
            n = newton(t)[0]
            off = abs(n['s'] - REF['3a'])
            det = f"converged={n['conv']}, its {n['its']}, last step {n['ds']:.1e}, offset {off:.2e}, s = {n['s'].real:.6e}{n['s'].imag:+.9f}i"
            if ext == 'none':
                rows.append((tag, 'met' if not n['conv'] else 'NOT MET', det))
            else:
                rows.append((tag, 'met' if (n['conv'] and off <= 1e-6) else 'NOT MET', det))
    # C0m
    ref = read(raw, 'C0_ref_yukawa_raw_3a_L60_N541')
    if ref and newton(ref):
        sref = newton(ref)[0]['s']
        rows.append(('C0 reference (60, 541)', f"converged={newton(ref)[0]['conv']}", f"offset {abs(sref - REF['3a']):.2e}"))
        for mu in ('ell', 'qsign'):
            t = read(raw, f'C0_mut_{mu}_yukawa_raw_3a_L60_N541')
            if t and newton(t):
                d = abs(newton(t)[0]['s'] - sref)
                rows.append((f'C0m --mutate={mu}', 'fires' if d > 1e-6 else 'DOES NOT FIRE', f'moves the zero by {d:.2e} (bar 1e-6)'))
            else:
                rows.append((f'C0m --mutate={mu}', 'NOT RUN', ''))
    else:
        rows.append(('C0m', 'NOT RUN', ''))


def newton_of(raw, tag):
    t = read(raw, tag)
    n = newton(t) if t else []
    return (t, n[0]) if n else (t, None)


def stage2(raw, rows):
    ok_exit = lambda t, want: t is not None and rc(t) == want
    # B0, Q1, S2: exit codes (a mutation must exit 1)
    plain = [('B0', 0), ('Q1_L50_N451', 0), ('Q1_L62_N559', 0), ('Q1_L70_N631', 0), ('S2_cs1', 0), ('S2_cs2', 0), ('S2_cs3', 0)]
    for tag, want in plain:
        t = read(raw, tag)
        det = ' '.join(re.findall(r'^(?:B0[a-d]|QCHECK).*', t, re.M))[:230] if t else ''
        if t and tag.startswith('S2'):
            det = ' '.join(re.findall(r'planted distance.*', t))
        rows.append((tag, 'NOT RUN' if t is None else ('met' if ok_exit(t, want) else 'NOT MET'), det))
    muts = ([f'B0_mut_{m}' for m in ('bgq', 'bgw', 'tailk', 'tailm', 'swap60', 'layerk')]
            + [f'Q1_mut_{m}_L70_N631' for m in ('qpw', 'qd', 'qhalf')] + ['S2_double', 'S2_mut_dres'])
    for tag in muts:
        t = read(raw, tag)
        det = ''
        if t:
            det = ' '.join(re.findall(r'^FAIL.*', t, re.M))[:160]
        rows.append((tag, 'NOT RUN' if t is None else ('fires' if ok_exit(t, 1) else 'DOES NOT FIRE'), det))
    # P0 and its mutations
    t0, p0 = newton_of(raw, 'P0_3a_L60_N541')
    if p0 is None:
        rows.append(('P0 (60, 541) s_3a', 'NOT RUN', ''))
    else:
        rows.append(('P0 (60, 541) s_3a', 'converged' if p0['conv'] else 'NOT CONVERGED',
                     f"its {p0['its']}, s = {p0['s'].real:.6e}{p0['s'].imag:+.12f}i, offset from #6 {abs(p0['s'] - REF['3a']):.2e} (reading)"))
        for m in ('qsign', 'ell'):
            tm, pm = newton_of(raw, f'P0_mut_{m}_3a_L60_N541')
            if pm is None:
                rows.append((f'P0 --mutate={m}', 'NOT RUN', ''))
                continue
            d = abs(pm['s'] - p0['s'])
            rows.append((f'P0 --mutate={m}', 'fires' if d > 1e-6 else 'DOES NOT FIRE', f"moves the zero by {d:.2e} (bar 1e-6), converged={pm['conv']}"))
    # P1, P1t, P2
    zero = {}
    cells = {}
    for z in ('3a', '3b'):
        for L in (70, 80, 90):
            N = 9 * L + 1
            t, n = newton_of(raw, f'P1_{z}_L{L}_N{N}')
            cells[(z, L)] = n
            if n is None:
                rows.append((f'P1 {z} ({L}, {N})', 'NOT RUN', ''))
                continue
            off = abs(n['s'] - REF[z])
            rows.append((f'P1 {z} ({L}, {N})', 'met' if (n['conv'] and off <= 1e-6) else 'NOT MET',
                         f"converged={n['conv']}, its {n['its']}, last step {n['ds']:.1e}, offset {off:.2e}, s = {n['s'].real:.6e}{n['s'].imag:+.12f}i"))
    done = [c for c in cells.values() if c is not None]
    if len(done) == 6:
        met = sum(1 for (z, L), n in cells.items() if n['conv'] and abs(n['s'] - REF[z]) <= 1e-6)
        shrink = {}
        for z in ('3a', '3b'):
            offs = [abs(cells[(z, L)]['s'] - REF[z]) if cells[(z, L)]['conv'] else None for L in (70, 80, 90)]
            shrink[z] = all(o is not None for o in offs) and offs[0] > offs[1] > offs[2]
        rows.append(('P1 planted gate (all six cells)', 'met' if met == 6 else 'NOT MET', f'{met} of 6 cells within 1e-6 and converged'))
        rows.append(('P1s offsets shrink with L', 'met' if all(shrink.values()) else 'NOT MET', f'3a {shrink["3a"]}, 3b {shrink["3b"]}'))
    # P2 replicates and S(L)
    rep = {70: [], 80: []}
    for L in (70, 80):
        if cells[('3a', L)] is not None and cells[('3a', L)]['conv']:
            rep[L].append(('P1', cells[('3a', L)]['s']))
    for tag, L in (('P2_R150_3a_L70_N631', 70), ('P2_R150_3a_L80_N721', 80), ('P2_N_3a_L70_N691', 70), ('P2_N_3a_L80_N661', 80), ('P2_N_3a_L80_N801', 80)):
        t, n = newton_of(raw, tag)
        if n is None:
            rows.append((tag, 'NOT RUN', ''))
            continue
        rows.append((tag, 'converged' if n['conv'] else 'NOT CONVERGED',
                     f"its {n['its']}, s = {n['s'].real:.6e}{n['s'].imag:+.12f}i, offset {abs(n['s'] - REF['3a']):.2e}"))
        if n['conv']:
            rep[L].append((tag, n['s']))
    S = {}
    for L in (70, 80):
        pts = [s for _, s in rep[L]]
        S[L] = max((abs(a - b) for a in pts for b in pts), default=float('nan'))
        rows.append((f'P2 spread S({L}) of {len(pts)} s_3a zeros', 'reading', f'{S[L]:.2e}'))
    S[90] = S[80]  # no replicates at L = 90: the L = 80 spread
    # P1t
    for (z, L), n in cells.items():
        if n is None:
            continue
        off = abs(n['s'] - REF[z])
        if z == '3a':
            offt = 5.91e-06 * 8 ** (-(L - 60) / 10)
            bar = S[L] + offt
            what = f'S + off_t = {S[L]:.2e} + {offt:.2e}'
        else:
            bar = 2 * 1.46e-3 * 0.374 ** ((L - 50) / 10)
            what = f'2 x 1.46e-3 x 0.374^((L-50)/10)'
        rows.append((f'P1t {z} L = {L}', 'met' if (n['conv'] and off <= bar) else 'NOT MET', f"offset {off:.2e} against {bar:.2e} ({what})"))
    # P1c continuation, if any
    for f in sorted(glob.glob(os.path.join(raw, 'logs', 'real', 'P1c_*.log'))):
        tag = os.path.basename(f)[:-4]
        t, n = newton_of(raw, tag)
        rows.append((tag, 'reading', 'no result' if n is None else
                     f"converged={n['conv']}, its {n['its']}, offset {abs(n['s'] - REF[tag.split('_')[1]]):.2e}"))
    # D1
    for mode in ('raw', 'eq'):
        t, n = newton_of(raw, f'D1_{mode}_3a_L70_N631')
        rows.append((f'D1 {mode} (70, 631)', 'NOT RUN' if n is None else ('met' if not n['conv'] else 'NOT MET'),
                     '' if n is None else f"converged={n['conv']}, its {n['its']}, last step {n['ds']:.1e}, offset {abs(n['s'] - REF['3a']):.2e}"))
    # M1
    cases = [('M1_ctrl_3a_L60_N541', 'control')] + [(f'M1_{z}_L{L}_N{9 * L + 1}', f'{z} L = {L}') for L in (70, 80, 90) for z in ('3a', '3b')]
    for tag, lab in cases:
        t = read(raw, tag)
        m = moment(t) if t else None
        d = re.search(r'dist_ref=(\S+)', t) if t else None
        if m is None:
            rows.append((f'M1 {lab}', 'NOT RUN' if t is None else 'NOT MET', 'no MOMENT line' if t else ''))
            continue
        dist = float(d.group(1)) if d else float('inf')
        rows.append((f'M1 {lab}', 'met' if (abs(m['mu0'] - 1) <= 0.02 and dist <= 1e-6) else 'NOT MET',
                     f"mu0 = {m['mu0'].real:+.4f}{m['mu0'].imag:+.4f}i, dist {dist:.2e}"))
    # R1, R2 readings
    for tag in ('R1_L60_N541', 'R1_L70_N631', 'R1_L80_N721', 'R2_L60_N541'):
        t = read(raw, tag)
        if t is None:
            rows.append((tag, 'NOT RUN', ''))
            continue
        rows.append((tag, 'reading', ' | '.join(l[:150] for l in re.findall(r'^(?:sigma_min|\|Rs|scan).*', t, re.M))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default=os.path.expanduser('~/Source/negative-mass-raw/I532-rpi5'))
    ap.add_argument('--stage', default='all')
    a = ap.parse_args()
    rows = []
    if a.stage in ('1', 'all'):
        stage1(a.raw, rows)
    if a.stage in ('2', 'all'):
        stage2(a.raw, rows)
    w = max(len(r[0]) for r in rows)
    for r in rows:
        print(f'{r[0]:<{w}}  {r[1]:<14} {r[2]}')
    bad = [r for r in rows if r[1] in ('NOT MET', 'DOES NOT FIRE', 'NOT RUN', 'NOT CONVERGED')]
    print(f'{len(rows)} lines, {len(bad)} not met / not run')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
