"""
#547: planted logs for indep_ell3_547_record.py. Writes synthetic driver logs with a known answer into a scratch raw
tree (the real I544-rpi5 and I501-rpi5 folders are linked in as the references), runs the record script on them and
compares what it prints with the expectations written here before the first run of record. Exit 1 if an expectation
does not hold. A planted expectation that holds for the wrong reason would not show: each mutation of the record script is
also run on the planted logs and must exit 1.

Planted world, by the Im of the start (bands independent of where the real zeros sit, except that lo and up are the known
zeros):
  Im < 0.1            -> the lower known zero (#544's cell value)       0.2 <= Im < 0.3  -> the upper known zero
  0.40 <= Im < 0.50   -> Z1, a stable zero that moves under `ell`
  0.50 <= Im < 0.60   -> Z1b, 5e-6 from Z1 (distinct), with 5e-8 jitter on alternate starts (merged); a zero
  0.60 <= Im < 0.70   -> Z2, moves 1e-3 from L = 50 to 60 (unstable): not a zero
  0.70 <= Im < 0.80   -> Z3, stable but unmoved by `ell`: not a zero
  all other starts    -> not converged
Expectations E1..E10 are listed in `EXPECT` below.

Usage: python indep_ell3_547_record_planted.py [--raw ~/Source/negative-mass-raw] [--work DIR]
"""
import argparse, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
import indep_ell3_547_record as R  # noqa: E402

PY = sys.executable
Z1 = complex(2.0e-3, 0.45)
Z1B = Z1 + 5e-6 + 0j
Z2 = complex(1.0e-3, 0.65)
Z3 = complex(3.0e-3, 0.75)


def line(tag, ell, L, N, mut, s0, s, conv=True, its=4):
    return (f"CELL {tag} ell={ell} L={L:g} N={N} bg=star_a1.3000.npz tail=true1 tmut=None mutate={mut} equil=no "
            f"start={s0.real:.6e}{s0.imag:+.6e}i converged={'yes' if conv else 'no'} its={its if conv else 30} "
            f"s = {s.real:.12e} {s.imag:+.12e}i |ds|={'1.0e-12' if conv else '3.0e-02'} dist_start={abs(s - s0):.2e} "
            f"near={'yes' if abs(s - s0) <= 5e-3 else 'no'} [31s]")


def write(path, lines, rc=0):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'w').write('# planted\n' + '\n'.join(lines) + f'\nexit {rc}\n')


def outcome(s0, rec):
    """The planted end point of a start of the grid, or None for not converged."""
    im = s0.imag
    if im < 0.1:
        return rec.known['lo']['c50']
    if 0.2 <= im < 0.3:
        return rec.known['up']['c50']
    if 0.40 <= im < 0.50:
        return Z1
    if 0.50 <= im < 0.60:
        return Z1B + (5e-8 if (int(round(s0.imag * 1e4)) + int(round(s0.real * 1e4))) % 2 else 0.0)
    if 0.60 <= im < 0.70:
        return Z2
    if 0.70 <= im < 0.80:
        return Z3
    return None


def run(work, raw, extra=()):
    p = subprocess.run([PY, os.path.join(HERE, 'indep_ell3_547_record.py'), '--raw', work, *extra], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def build(work, raw):
    for d in ('I544-rpi5', 'I501-rpi5'):
        os.symlink(os.path.join(os.path.expanduser(raw), d), os.path.join(work, d))
    base = os.path.join(work, 'I547-rpi5')
    os.makedirs(os.path.join(base, 'data'), exist_ok=True)
    rec = R.Rec(work)
    # grid logs, one job per row
    for i, im in enumerate(G.IM_ROWS):
        ls = []
        for s0 in G.row(i):
            o = outcome(s0, rec)
            ls.append(line('a', 3, 50, 451, None, s0, o if o is not None else s0 + 0.01j, conv=o is not None))
        write(os.path.join(base, 'logs', 'a', f'g_row{i:02d}.log'), ls)
    # K mutation logs: the mutated solver ends somewhere else
    ks = [line('k', 3, 50, 451, 'ell', s0, s0 + 0.02 + 0.01j) for s0 in G.kstarts()]
    for m in ('ell', 'qsign'):
        write(os.path.join(base, 'logs', 'k', f'k_{m}.log'), ks)
    # confirmation logs by the cluster ids the record script assigns
    found, miss, extra, _ = rec.collect('a', G.starts())
    cl = rec.clusters(found)
    for c in cl:
        s = c['s']
        im = s.imag
        s60 = s + (1e-3 if 0.60 <= im < 0.70 else 1e-10)
        sell = s if 0.70 <= im < 0.80 else s + 3e-3
        write(os.path.join(base, 'logs', 'b', f"c60_{c['id']}.log"), [line('c60', 3, 60, 541, None, s, s60)])
        write(os.path.join(base, 'logs', 'b', f"cell_{c['id']}.log"), [line('cell', 3, 50, 451, 'ell', s, sell)])
    # planted l = 2 window
    ref = R.result_of(f'{work}/I501-rpi5/logs/t10/G_L50_N451.log')
    pl = [line('p', 2, 50, 451, None, s0, ref) for s0 in G.planted()]
    write(os.path.join(base, 'logs', 'p', 'p_l2_win.log'), pl)
    write(os.path.join(base, 'logs', 'p', 'p_l2_ell.log'), [line('p', 2, 50, 451, 'ell', s0, s0, conv=False) for s0 in G.planted()])
    pfound = {R.key(s0): dict(s0=s0, s=ref, conv=True) for s0 in G.planted()}
    for c in rec.clusters(pfound):
        write(os.path.join(base, 'logs', 'p', f"c60_p{c['id']}.log"), [line('c60', 2, 60, 541, None, c['s'], c['s'] + 1e-10)])
        write(os.path.join(base, 'logs', 'p', f"cell_p{c['id']}.log"), [line('cell', 2, 50, 451, 'ell', c['s'], c['s'], conv=False)])
    return cl


EXPECT = [
    # (id, what, predicate on the unmutated output)
    ('E1', 'GRID passes: every declared start has one line', lambda o: 'CHECK GRID PASS' in o),
    ('E2', 'K and SZ pass on the planted grid', lambda o: 'CHECK K PASS' in o and 'CHECK SZ PASS' in o),
    ('E3', 'six distinct zeros (lo, up, Z1, Z1b, Z2, Z3): Z1b is not merged into Z1 (5e-6) and its 5e-8 jitter is merged',
     lambda o: '## 6 distinct converged zeros' in o),
    ('E4', 'four of the six distinct zeros counted (lo, up, Z1, Z1b); Z2 and Z3 not', lambda o: 'counted as zeros by the N rule: 4 of 6 distinct zeros' in o),
    ('E5', 'Z2 is reported as unstable and Z3 as not moving', lambda o: 'unstable)' in o and 'does not move under ell)' in o),
    ('E6', 'NK passes: the known zeros come out of the N rule as zeros', lambda o: 'CHECK NK PASS' in o),
    ('E7', 'P passes on the planted l = 2 window', lambda o: 'CHECK P PASS' in o),
    ('E8', 'other distinct zeros: 4, of them counted as zeros: 2', lambda o: 'other distinct zeros: 4; of them counted as zeros by the N rule: 2' in o),
]

MUT = [('k_shift', 'K'), ('k_ell', 'K'), ('k_qsign', 'K'), ('p_shift', 'P'), ('p_ell', 'P'), ('n_L40', 'NK'), ('n_noell', 'NK'), ('grid_drop', 'GRID')]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    ap.add_argument('--work', default=None)
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix='i547_planted_')
    os.makedirs(work, exist_ok=True)
    build(work, a.raw)
    rc, out = run(work, a.raw)
    bad = 0
    print(f'record on planted logs: exit {rc} (want 0)')
    bad += rc != 0
    for eid, what, fn in EXPECT:
        ok = fn(out)
        print(f"{eid} {'ok' if ok else 'FAIL'}: {what}")
        bad += not ok
    for m, want in MUT:
        rc, o = run(work, a.raw, ('--mutate', m))
        ok = rc == 1 and f'CHECK {want} FAIL' in o
        print(f"mutation {m}: exit {rc} (want 1), CHECK {want} FAIL present {f'CHECK {want} FAIL' in o}: {'ok' if ok else 'FAIL'}")
        bad += not ok
    print(f'planted work folder {work}')
    print('PLANTED ' + ('all expectations hold' if not bad else f'{bad} FAILED'))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
