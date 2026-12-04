"""
#548: planted logs for indep_ell3_548_record.py. Writes synthetic driver logs with a known answer into a scratch raw tree
(the real I544-rpi5 and I501-rpi5 folders are linked in as the references), runs the record script on them and compares
what it prints with the expectations written here before the first run of record. Exit 1 if an expectation does not hold.
Each mutation of the record script is also run on the planted logs and must fail the check it targets (a planted
expectation that holds for the wrong reason would not show).

Planted world (by the Im of the start, the real known zeros at their #544 cell values):
  old rows 0..102 (I547-rpi5): Im < 0.1 lo; 0.2..0.3 up; 0.40..0.50 C3 = 3.0e-8 + 0.45 i; 0.50..0.60 C4 = 2.0e-9 + 0.55 i;
                               0.60..0.70 Z2 (moves 1e-3 from L 50 to 60); 0.70..0.80 Z3 (not moved by ell); else not converged
  new rows 103..131 (I548-rpi5): 0.78..0.85 Z4 = 4e-3 + 0.82 i (new, counts); 0.85..0.90 Z5 = 5e-3 + 0.88 i (new, unstable);
                               0.90..0.93 C4 + 3e-8 on alternate starts (joins C4); else not converged
  step 2: C3 cells s50 = C3, s60 = C3 + 1e-12, s40 = C3 + 3e-7 (Z fails, Z60 passes), replicates within 1.5e-10;
          C4 cells s40 = C4 + 1e-9 (Z passes), replicates spread 5e-10 (Re 2e-9 < 10 S: not resolved)
  step 3: known zeros at #6's values + 1e-10 jitter; C3 ladder spread 1e-10, verdict growing; C4 ladder spread 3e-9, not resolved;
          `ell` runs do not converge; planted secants as the README writes them.
  route B: needle runs (ref6/logs/n/*.log with needle/out/*.json): kn_up ends 2e-10 from #6's upper zero; planted cones at the
          candidates' start values recovered to 1e-12 (wim 0.55), at c04 with wim 0.5 status `window` (not converged), the shifted
          plant 1e-6 off; c03 ends 2e-10 and c04 3e-10 from the planted world's s(60, 631), each with 8 variants (c03 spread 1e-10:
          growing; c04 spread 3e-9: not resolved); x_ell_c04 not converged.
Expectations are listed in EXPECT; the mutations in MUT.

Usage: python indep_ell3_548_record_planted.py [--raw ~/Source/negative-mass-raw] [--work DIR]
"""
import argparse, json, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_ell3_547_grid as G  # noqa: E402
import indep_ell3_547_record as R7  # noqa: E402
from indep_ell3_547_record_planted import line, write  # noqa: E402  (unchanged #547 code)
from indep_ell3_544_record import S6  # noqa: E402
from indep_ell3_548_jobs import CAND  # noqa: E402

PY = sys.executable
C3, C4 = complex(3.0e-8, 0.45), complex(2.0e-9, 0.55)
Z2, Z3, Z4, Z5 = complex(1.0e-3, 0.65), complex(3.0e-3, 0.75), complex(4.0e-3, 0.82), complex(5.0e-3, 0.88)
FIRST_NEW = 103


def endpoint(s0, known, new):
    im = s0.imag
    alt = (int(round(s0.imag * 1e4)) + int(round(s0.real * 1e4))) % 2
    if im < 0.1:
        return known['lo']['c50']
    if 0.2 <= im < 0.3:
        return known['up']['c50']
    if 0.40 <= im < 0.50:
        return C3
    if 0.50 <= im < 0.60:
        return C4
    if 0.60 <= im < 0.70:
        return Z2
    if 0.70 <= im < 0.78:
        return Z3
    if new and 0.78 <= im < 0.85:
        return Z4
    if new and 0.85 <= im < 0.90:
        return Z5
    if new and 0.90 <= im < 0.93:
        return C4 + (3e-8 if alt else 0.0)
    return None


def ref6(tag, ell, ends, start, verdict=None, conv=True):
    """Six ladder lines and a RESULT line; `ends` are the six cell ends."""
    ls = []
    for (rt, rm), s in zip([(r, m) for r in (1e-8, 1e-10) for m in ('51.686', '60.000', '70.000')], ends):
        ls.append(f"REF6 {tag} ell={ell} rtol={rt:g} rm={rm} start={start.real:.6e}{start.imag:+.6e}i converged={'yes' if conv else 'no'} "
                  f"its=5 evals=30 s = {s.real:.12e} {s.imag:+.12e}i |D|=7.8e-03 last=1.0e-13 dist_start=1.0e-09 [60s]")
    re = [s.real for s in ends]
    if verdict:
        ls.append(f"RESULT {tag} ell={ell} start={start.real:.6e}{start.imag:+.6e}i cells={len(ends)} s = {ends[-1].real:+.6e} "
                  f"{ends[-1].imag:+.12f}i spread of Re s over the ladder {max(re) - min(re):.1e}: {verdict}")
    return ls


def nline(tag, s, start, status='converged', wim=0.55, ell=3):
    conv = status == 'converged'
    return (f"NEEDLE548 {tag} wim={wim:g} ell={ell} start={start.real:.6e}{start.imag:+.6e}i status={status} converged={'yes' if conv else 'no'} "
            f"s = {s.real:.12e} {s.imag:.12e}i |D|=0.0e+00 last=0.0e+00 dist_start={abs(s - start):.2e} class=None spread=None checks=NP-scan=P [1s]")


def nwrite(d, tag, lines, js=None):
    write(os.path.join(d, 'ref6', 'logs', 'n', tag + '.log'), lines, rc=0 if 'converged=yes' in lines[-1] else 1)
    if js is not None:
        p = os.path.join(d, 'needle', 'out', tag + '.json')
        os.makedirs(os.path.dirname(p), exist_ok=True)
        json.dump(js, open(p, 'w'))


def build_b(b8):
    """route B logs of the planted world; the planted cones sit at the candidates' real start values (jobs.CAND)."""
    for cid, c in CAND.items():
        nwrite(b8, f'plant_{cid}', [nline(f'plant_{cid}', c + 1e-12, c)], dict(rec=dict(s=[c.real, c.imag])))
    c = CAND['c04']
    nwrite(b8, 'plant_c04_wim05', [nline('plant_c04_wim05', c, c, status='window', wim=0.5)], dict(rec=dict(s=[c.real, c.imag])))
    nwrite(b8, 'plant_c04_shift', [nline('plant_c04_shift', c + 1e-6, c)], dict(rec=dict(s=[c.real, c.imag])))
    up = S6['up']
    nwrite(b8, 'kn_up', [nline('kn_up', up + 2e-10, up)], dict(rec=dict(s=[up.real, up.imag], variants=[dict(s=[up.real, up.imag])] * 8)))
    for cid, base, jit in (('c03', C3, [0, 3e-11, -2e-11, 5e-11, 1e-11, -4e-11, 2e-11, 1e-10]),
                           ('c04', C4, [0, 3e-9, -1e-9, 1e-9, 2e-9, 0.5e-9, -2e-9, 1e-9])):
        end = base + (2e-10 if cid == 'c03' else 3e-10)
        vs = [dict(s=[(end + j).real, (end + j).imag]) for j in jit]
        nwrite(b8, cid, [nline(cid, end, CAND[cid])], dict(rec=dict(s=[end.real, end.imag], variants=vs)))
    nwrite(b8, 'x_ell_c04', [nline('x_ell_c04', C4 + 0.03j, CAND['c04'], status='secant', ell=4).replace('converged=yes', 'converged=no')],
           dict(rec=dict(s=[C4.real, C4.imag + 0.03])))


def build(work, raw):
    for d in ('I544-rpi5', 'I501-rpi5'):
        os.symlink(os.path.join(os.path.expanduser(raw), d), os.path.join(work, d))
    b7, b8 = os.path.join(work, 'I547-rpi5'), os.path.join(work, 'I548-rpi5')
    known = R7.Rec(work).known
    lo, up = known['lo']['c50'], known['up']['c50']
    old = [('c01', lo), ('c02', up), ('c03', C3), ('c04', C4), ('c05', Z2), ('c06', Z3)]
    os.makedirs(os.path.join(b7, 'data'), exist_ok=True)
    json.dump([dict(id=i, re=s.real, im=s.imag, n=5) for i, s in old], open(os.path.join(b7, 'data', 'clusters.json'), 'w'))
    for i, im in enumerate(G.IM_ROWS):
        new = i >= FIRST_NEW
        ls = []
        for s0 in G.row(i):
            o = endpoint(s0, known, new)
            ls.append(line('a', 3, 50, 451, None, s0, o if o is not None else s0 + 0.01j, conv=o is not None))
        write(os.path.join(b8 if new else b7, 'logs', 'a', f'g_row{i:02d}.log'), ls)
    ks = [line('k', 3, 50, 451, 'ell', s0, s0 + 0.02 + 0.01j) for s0 in G.kstarts()]
    for m in ('ell', 'qsign'):
        write(os.path.join(b7, 'logs', 'k', f'k_{m}.log'), ks)
    # confirmations of #547's clusters (its folder) and of this task's new ones (n01 = Z4, n02 = Z5)
    for cid, s in old:
        s60 = s + (1e-3 if cid == 'c05' else 5e-11 if cid in ('c03', 'c04') else 1e-10)
        sell = s if cid == 'c06' else s + 3e-3
        write(os.path.join(b7, 'logs', 'b', f'c60_{cid}.log'), [line('c60', 3, 60, 541, None, s, s60 + (1e-10 if cid == 'c03' else 0))])
        write(os.path.join(b7, 'logs', 'b', f'cell_{cid}.log'), [line('cell', 3, 50, 451, 'ell', s, sell)])
    for cid, s, d in (('n01', Z4, 1e-10), ('n02', Z5, 2e-3)):
        write(os.path.join(b8, 'logs', 'b', f'c60_{cid}.log'), [line('c60', 3, 60, 541, None, s, s + d)])
        write(os.path.join(b8, 'logs', 'b', f'cell_{cid}.log'), [line('cell', 3, 50, 451, 'ell', s, s + 3e-3)])
    # step 2
    spec = {'c03': (C3, 3e-7, 1.5e-10), 'c04': (C4, 1e-9, 5e-10)}
    for cid, (c, d40, rep) in spec.items():
        cells = {'L40_N361_true1': c + d40 * 1j, 'L50_N451_true1': c, 'L60_N631_true1': c + 1e-12,
                 'L40_N361_yukawa': c + d40 * 1j + 5e-11, 'L60_N631_yukawa': c + rep, 'L60_N631_true1_own': c - rep * 0.5}
        for name, s in cells.items():
            L = int(name.split('_')[0][1:])
            N = int(name.split('_')[1][1:])
            write(os.path.join(b8, 'logs', 'c', f'{name}_{cid}.log'), [line('c', 3, L, N, None, c, s)])
    # step 3
    d3 = os.path.join(b8, 'ref6', 'logs')
    jit = [0, 3e-11, -2e-11, 5e-11, 1e-11, -4e-11]
    for z, nm in (('lo', 'kn_lo'), ('up', 'kn_up')):
        write(os.path.join(d3, 'k', nm + '.log'), ref6(nm, 3, [S6[z] + j for j in jit], S6[z], 'sign not resolved'))
    write(os.path.join(d3, 'c', 'c03.log'), ref6('c03', 3, [C3 + j for j in jit], C3, 'growing'))
    j4 = [0, 3e-9, -1e-9, 1e-9, 2e-9, 0.5e-9]
    write(os.path.join(d3, 'c', 'c04.log'), ref6('c04', 3, [C4 + j for j in j4], C4, 'sign not resolved'))
    for nm, s in (('lo', S6['lo']), ('up', S6['up']), ('c03', C3), ('c04', C4)):
        write(os.path.join(d3, 'm', f'x_ell_{nm}.log'), ref6(f'x_ell_{nm}', 4, [s + 0.02], s, None, conv=False)[:1])
    for name, p, v in (('grow', complex(2.4e-9, 0.5126), 'growing'), ('damp', complex(-2.4e-9, 0.5126), 'damped'),
                       ('nores', complex(1e-16, 0.5126), 'sign not resolved')):
        write(os.path.join(d3, 'p', f'plant_{name}.log'), ref6(f'plant_{name}', 3, [p], p, v))
    p = complex(2.4e-9, 0.5126)
    write(os.path.join(d3, 'p', 'plant_shift.log'), ref6('plant_shift', 3, [p + 1e-6], p, 'growing'))
    build_b(b8)
    return old


def run(work, raw, extra=()):
    p = subprocess.run([PY, os.path.join(HERE, 'indep_ell3_548_record.py'), '--raw', work, '--stage', 'all', *extra], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


EXPECT = [
    ('E1', 'GRID passes: all 264 declared starts have a line', lambda o: 'CHECK GRID PASS' in o),
    ('E2', 'K, SZ and NK pass on the merged grid', lambda o: all(f'CHECK {c} PASS' in o for c in ('K', 'SZ', 'NK'))),
    ('E3', 'eight distinct zeros: lo, up, C3, C4, Z2, Z3 and the new Z4, Z5; two of them new',
     lambda o: '## 8 distinct converged zeros' in o and '2 not within 1e-07 of a #547 cluster' in o),
    ('E4', 'the new starts at Im 0.90 to 0.93 joined c04', lambda o: 'joined #547 clusters: c04 +' in o),
    ('E5', 'N passes: both new end points have their confirmation runs', lambda o: 'CHECK N PASS' in o),
    ('E6', 'Z4 counted, Z5 not (unstable): 5 of 8 counted (lo, up, C3, C4, Z4)',
     lambda o: 'counted as zeros by the N rule: 5 of 8' in o and 'new n02' in o and 'not counted (unstable)' in o),
    ('E7', 'Z fails for c03 (L = 40 moves 3e-7) and passes for c04', lambda o: 'CHECK Z_c03 FAIL' in o and 'CHECK Z_c04 PASS' in o),
    ('E8', 'Z60 passes for both', lambda o: 'CHECK Z60_c03 PASS' in o and 'CHECK Z60_c04 PASS' in o),
    ('E9', 'SIGN resolved for c03, not resolved for c04', lambda o: 'CHECK SIGN_c03 PASS' in o and 'CHECK SIGN_c04 FAIL' in o and 'not resolved' in o),
    ('E10', 'XK passes for both known zeros', lambda o: 'CHECK XK_lo PASS' in o and 'CHECK XK_up PASS' in o),
    ('E11', 'X passes for both candidates', lambda o: 'CHECK X_c03 PASS' in o and 'CHECK X_c04 PASS' in o),
    ('E12', 'XP passes for the three planted secants', lambda o: all(f'CHECK XP_{n} PASS' in o for n in ('grow', 'damp', 'nores'))),
    ('E13', 'XS: no disagreement of sign', lambda o: 'DISAGREEMENT' not in o and o.count('no disagreement of sign') == 4),
    ('E14', 'XBK, XBP and XBW pass', lambda o: all(f'CHECK {c} PASS' in o for c in ('XBK_up', 'XBP_c03', 'XBP_c04', 'XBW'))),
    ('E15', 'XB passes for both candidates', lambda o: 'CHECK XB_c03 PASS' in o and 'CHECK XB_c04 PASS' in o),
    ('E16', 'XBS: c03 growing, c04 not resolved from the 9 values of the needle runs',
     lambda o: "XBS c03: root Re s +3.0200e-08" in o and "#6's needle growing" in o and "#6's needle sign not resolved" in o),
]

# (mutation, check that must fail, extra text that must appear)
MUT = [('grid_drop', 'GRID', None), ('k_shift', 'K', None), ('n_L40', 'NK', None), ('n_noell', 'NK', None),
       ('z_shift', 'Z60_c03', None), ('sign_neg', 'SIGN_c03', 'DISAGREEMENT'), ('x_ell', 'XK_lo', None), ('xp_shift', 'XP_grow', None),
       ('xb_ell', 'XB_c04', None), ('xb_ell3', 'XB_c03', None), ('xbk_ell', 'XBK_up', None), ('xbp_shift', 'XBP_c04', None), ('xbw_on', 'XBW', None)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--raw', default='~/Source/negative-mass-raw')
    ap.add_argument('--work', default=None)
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix='i548_planted_')
    os.makedirs(work, exist_ok=True)
    build(work, a.raw)
    rc, out = run(work, a.raw)
    bad = 0
    print(f'record on planted logs: exit {rc} (want 1: SIGN_c04 fails by design)')
    bad += rc != 1
    for eid, what, fn in EXPECT:
        ok = fn(out)
        print(f"{eid} {'ok' if ok else 'FAIL'}: {what}")
        bad += not ok
    for m, want, extra in MUT:
        rc, o = run(work, a.raw, ('--mutate', m))
        ok = rc == 1 and f'CHECK {want} FAIL' in o and (extra is None or extra in o)
        print(f"mutation {m}: exit {rc} (want 1), CHECK {want} FAIL present {f'CHECK {want} FAIL' in o}"
              + ('' if extra is None else f', {extra} present {extra in o}') + f": {'ok' if ok else 'FAIL'}")
        bad += not ok
    print(f'planted work folder {work}')
    print('PLANTED ' + ('all expectations hold' if not bad else f'{bad} FAILED'))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
