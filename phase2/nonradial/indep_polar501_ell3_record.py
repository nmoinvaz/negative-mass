"""
#531: the checks of record, evaluated from the logs of negative-mass-raw/I531-rpi5/logs/real against the bars declared in
that folder's README.md (B1, B2, E1 with its mutations, P1, P2, and the gate for part 3).

Usage: python indep_polar501_ell3_record.py [--raw ~/Source/negative-mass-raw] > indep_polar501_ell3_output.txt
Prints one line per check, then the gate. Exit status 1 if any check does not meet its declared bar (so a failed P1 gives 1).
A mutation line is `fires` when the mutated run misses its bar, as declared; a mutation expected to fire that does not is a
failure, and one declared `reported` is only printed.
"""
import argparse, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument('--raw', default=os.path.expanduser('~/Source/negative-mass-raw'))
a = ap.parse_args()
real = os.path.join(a.raw, 'I531-rpi5', 'logs', 'real')
old = os.path.join(a.raw, 'I528-rpi5', 'logs', 'real')
REF = {'3a': complex(-1.062289865e-07, 0.133217383804), '3b': complex(-8.968263267e-08, 0.138146034155)}
D1 = complex(-1.097318673297e-07, 0.1332645117651)
fails = []


def lines(tag):
    p = os.path.join(real, tag + '.log')
    return open(p).read().splitlines() if os.path.exists(p) else None


def exitcode(ls):
    for ln in reversed(ls):
        m = re.match(r'exit (\d+)', ln)
        if m: return int(m.group(1))
    return None


def newton(tag):
    ls = lines(tag)
    if ls is None: return None
    for ln in ls:
        if ln.startswith('NEWTON'):
            m = re.search(r'converged=(\w+) its=(\d+) s = (\S+) (\S+)i \|ds\|=(\S+)', ln)
            return dict(conv=m.group(1) == 'yes', its=int(m.group(2)), s=complex(float(m.group(3)), float(m.group(4))),
                        ds=float(m.group(5)), rc=exitcode(ls))
    return dict(conv=False, its=0, s=None, ds=None, rc=exitcode(ls))


def check(name, ok, text):
    print(f"{'PASS' if ok else 'FAIL'} {name}: {text}")
    if not ok: fails.append(name)


# B1
for tag in ('B1_mini_L40_N161', 'B1_t10_L50_N451'):
    ls = lines(tag)
    ok = ls is not None and exitcode(ls) == 0 and any(l.startswith('BITCHECK') and 'identical: s True, history True, z True, RESULT line True' in l for l in ls)
    check(tag, ok, 'default path identical to main 2452c44 (s, history, z, RESULT line)' if ok else 'not identical or missing')
ls = lines('B1_mut_equil')
ok = ls is not None and exitcode(ls) == 1
check('B1_mut_equil', ok, 'mutation fires (identical is False, exit 1)' if ok else 'mutation did not fire or missing')

# B2
def norm(path):
    out = []
    for ln in open(path):
        if ln.startswith(('COUNT', 'LUCHECK')):
            ln = re.sub(r'\[\d+s\]', '[TIME]', ln.strip())
            ln = re.sub(r'^COUNT \S+ ', 'COUNT TAG ', ln)
            ln = re.sub(r'^LUCHECK \S+:', 'LUCHECK TAG:', ln)
            out.append(ln)
    return out
for tag in ('C1_130_L50_N451', 'C1_130_L60_N541'):
    mine, theirs = os.path.join(real, tag), os.path.join(old, tag)
    mylog = os.path.join(real, 'B2_' + tag + '.log')
    if not os.path.exists(mylog) or not os.path.exists(mine + '.csv'):
        check('B2_' + tag, False, 'missing'); continue
    same_log = norm(mylog) == norm(theirs + '.log') and len(norm(mylog)) == 2
    same_csv = open(mine + '.csv', 'rb').read() == open(theirs + '.csv', 'rb').read()
    check('B2_' + tag, same_log and same_csv, f'COUNT and LUCHECK lines identical {same_log}; csv byte for byte {same_csv}')
mine = os.path.join(real, 'B2_mut_omega.csv')
if os.path.exists(mine):
    same = open(mine, 'rb').read() == open(os.path.join(old, 'C1_130_L50_N451.csv'), 'rb').read()
    check('B2_mut_omega', not same, 'mutation fires (csv differs from the stored one)' if not same else 'csv identical: the comparison cannot fail')
else:
    check('B2_mut_omega', False, 'missing')

# E1
for z in ('3a', '3b'):
    r, e = newton(f'E1_{z}_raw_L50_N441'), newton(f'E1_{z}_equil_L50_N441')
    if r is None or e is None or r['s'] is None or e['s'] is None:
        check(f'E1_{z}', False, 'missing'); continue
    d = abs(r['s'] - e['s'])
    check(f'E1_{z}', r['conv'] and e['conv'] and d <= 1e-8,
          f"raw converged {r['conv']} ({r['its']} its), equil converged {e['conv']} ({e['its']} its), |s_equil - s_raw| = {d:.2e} (bar 1e-8)")
EXPECT = {'ell': 'fires', 'qsign': 'fires', 'omega': 'fires', 'kappa': 'fires', 'moncrief': 'reported', 'lead': 'reported', 'eqcol': 'fires', 'eqrow': 'fires'}
for m, exp in EXPECT.items():
    ls = lines(f'E1_mut_{m}')
    if ls is None:
        check(f'E1_mut_{m}', False, 'missing'); continue
    n = newton(f'E1_mut_{m}')
    if n['s'] is None:
        dist, hit = None, False
    else:
        dist = abs(n['s'] - D1); hit = n['conv'] and dist <= 1e-8
    text = (f"converged {n['conv']}, dist to ref " + (f'{dist:.2e}' if dist is not None else 'none') + f", exit {n['rc']}; " + ('does not fire' if hit else 'fires'))
    if exp == 'reported':
        print(f'REPORT E1_mut_{m}: {text}')
    else:
        check(f'E1_mut_{m}', not hit, text)

# P1, P2
gate = True
for z in ('3a', '3b'):
    offs = []
    for L in (70, 80, 90):
        N = 9 * L + 1
        p1, p2 = newton(f'P1_{z}_L{L}_N{N}'), newton(f'P2_{z}_L{L}_N{N}')
        if p1 is None or p1['s'] is None:
            check(f'P1_{z}_L{L}', False, 'missing'); gate = False; offs.append(None); continue
        d = abs(p1['s'] - REF[z]); offs.append(d)
        ok = p1['conv'] and d <= 1e-6
        gate = gate and ok
        check(f'P1_{z}_L{L}', ok, f"equil converged {p1['conv']} ({p1['its']} its, last step {p1['ds']:.1e}), s = {p1['s'].real:.9e} {p1['s'].imag:+.9e}i, offset from #6 {d:.2e} (bar 1e-6)")
        if p2 is None or p2['s'] is None:
            check(f'P2_{z}_L{L}', False, 'missing')
        else:
            d2 = abs(p2['s'] - REF[z])
            check(f'P2_{z}_L{L}', not p2['conv'], f"raw converged {p2['conv']} ({p2['its']} its, last step {p2['ds']:.1e}), offset from #6 {d2:.2e}")
    ok = all(o is not None for o in offs) and offs[0] > offs[1] > offs[2]
    gate = gate and ok
    check(f'P1_{z}_shrink', ok, 'offsets at L = 70, 80, 90: ' + ', '.join('none' if o is None else f'{o:.2e}' for o in offs) + ' (must fall strictly)')
print(f"GATE for part 3 (P1 passes for both zeros at all three L): {'MET' if gate else 'NOT MET'}")
if not gate: fails.append('gate')
print('ok' if not fails else 'FAIL: ' + ', '.join(fails))
sys.exit(1 if fails else 0)
