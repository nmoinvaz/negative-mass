"""
#532: evaluate the declared checks of the raw README against the logs of record and print the table that the closing
comment and the note quote.  Exit 1 when any check is not met (a "not met" is a result, not an error).

Usage: python indep_moment532_record.py [--raw ~/Source/negative-mass-raw/I532-rpi5] [--stage 1|2|all]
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default=os.path.expanduser('~/Source/negative-mass-raw/I532-rpi5'))
    ap.add_argument('--stage', default='all')
    a = ap.parse_args()
    rows = []
    if a.stage in ('1', 'all'):
        stage1(a.raw, rows)
    w = max(len(r[0]) for r in rows)
    for r in rows:
        print(f'{r[0]:<{w}}  {r[1]:<14} {r[2]}')
    bad = [r for r in rows if r[1] in ('NOT MET', 'DOES NOT FIRE', 'NOT RUN')]
    print(f'{len(rows)} lines, {len(bad)} not met / not run')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
