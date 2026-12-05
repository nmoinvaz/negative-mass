"""#555: the count, the signs and the comparison with the known growing zeros, from the run files of count555_run.py.

Run: count555_compare.py RUNDIR [--out=summary.json] [--md-predict=FILE.md]     (RUNDIR holds a<alpha>_l<L>.json and mutation runs mut_*.json)
Prints the tables quoted in the closing comment and in count555.md; exit 0 always (the verdicts are in the output, not the exit code).
Rules (declared in the raw README): P matches each known zero one-to-one, nearest first, to a sign -1 trapped mode with
|sigma_T - Im s| <= 20 Re s + 2e-8; C compares the number of sign -1 modes with the number of known zeros; a mutation fires when the
count or the number of sign -1 modes differs from the baseline, a baseline mode has no counterpart within 1e-4, or the shifted-wall control
is nonzero.
"""
import glob
import json
import os
import sys

# (alpha, l) -> [(name, Re s, Im s, source)]
KNOWN = {
    ('1.30', 2): [('s1', 9.926839e-5, 0.01906807, '#366 #501 #502'), ('s2', 6.8925e-7, 0.2154688, '#366')],
    ('1.30', 3): [('c01', 4.180438895e-5, 0.03969344326172, '#544'), ('c02', 1.360890525e-6, 0.2587111369168, '#544'),
                  ('c03', 3.0539e-8, 0.3877696002731, '#549 #550'), ('c04', 2.4245e-9, 0.5126371315003, '#550')],
    ('1.10', 2): [('s1', 1.441502e-4, 0.05283095, '#501')],
    ('1.10', 3): [('upper', 2.712884e-7, 0.4323718535, '#552')],
}
P_REL, P_ABS, TOL = 20.0, 2e-8, 1e-4
CONV = 1e-9           # reported, not a bar: a member with mu <= CONV is a converged closed eigenfrequency
NEAR = 1e-3           # a polished member with POLISH_MU < mu <= NEAR is reported as a near miss


def load(path):
    return json.load(open(path))


def kept(run):
    return sorted([m for m in run.get('modes', []) if m['kept']], key=lambda m: m['sigma_T'])


def match(run, known):
    modes = [m for m in kept(run) if m.get('sign') == -1]
    used, rows = set(), []
    for name, re_s, im_s, src in known:
        bar = P_REL * re_s + P_ABS
        best = min(((abs(m['sigma_T'] - im_s), j) for j, m in enumerate(modes) if j not in used), default=(None, None))
        ok = best[0] is not None and best[0] <= bar
        if ok:
            used.add(best[1])
        rows.append(dict(zero=name, re_s=re_s, im_s=im_s, source=src, bar=bar, matched=bool(ok), sigma_T=modes[best[1]]['sigma_T'] if ok else None,
                         dsigma=best[0], ratio=(best[0] / re_s if ok else None), nearest_neg=(modes[best[1]]['sigma_T'] if best[1] is not None else None)))
    free = [m['sigma_T'] for j, m in enumerate(modes) if j not in used]
    return rows, free


def fires(base, mut):
    kb, km = kept(base), kept(mut)
    why = []
    if mut.get('error'):
        return True, ['error: ' + mut['error']]
    if len(kb) != len(km):
        why.append('count %d -> %d' % (len(kb), len(km)))
    nb = sum(1 for m in kb if m.get('sign') == -1)
    nm = sum(1 for m in km if m.get('sign') == -1)
    if nb != nm:
        why.append('negative %d -> %d' % (nb, nm))
    lost = [m['sigma_T'] for m in kb if not any(abs(m['sigma_T'] - u['sigma_T']) <= TOL for u in km)]
    if lost:
        why.append('%d baseline modes without counterpart' % len(lost))
    if any(mut.get('shifted_control', [0])):
        why.append('shifted-wall control %s' % mut['shifted_control'])
    return bool(why), why


def main():
    d = sys.argv[1]
    out = md = None
    for a in sys.argv[2:]:
        if a.startswith('--out='):
            out = a.split('=', 1)[1]
        if a.startswith('--md-predict='):
            md = a.split('=', 1)[1]
    summ = {}
    for alpha in ('1.30', '1.10'):
        for ell in (2, 3, 4, 5):
            p = os.path.join(d, 'a%s_l%d.json' % (alpha, ell))
            if not os.path.exists(p):
                continue
            run = load(p)
            if run.get('error'):
                print('a%s l=%d ERROR %s' % (alpha, ell, run['error']))
                continue
            ms = kept(run)
            known = KNOWN.get((alpha, ell), [])
            rows, free = match(run, known)
            nneg = sum(1 for m in ms if m.get('sign') == -1)
            s = dict(alpha=alpha, ell=ell, one_minus_omega=run['one_minus_omega'], count=len(ms), n_neg=nneg,
                     n_pos=sum(1 for m in ms if m.get('sign') == 1), n_undecided=sum(1 for m in ms if m.get('sign') == 0),
                     n_known=len(known), C=(nneg == len(known)) if known else None, P=all(r['matched'] for r in rows) if known else None,
                     control=run['shifted_control'], free_negative=free, matches=rows,
                     modes=[dict(sigma_T=m['sigma_T'], sign=m.get('sign'), n_members=m['n_members'], walls=m['walls'], spread=m['spread'],
                                 fw_max=m.get('fw_max'), n_conv=sum(1 for w in m['walls'] if m['members'][str(w)]['mu'] <= CONV)) for m in ms],
                     sec=run.get('sec'))
            summ['a%s_l%d' % (alpha, ell)] = s
            print('\n== alpha_0 = %s, l = %d   (1 - omega = %.6f)   trapped %d: negative %d, positive %d, undecided %d; known zeros %d; control %s' % (
                alpha, ell, run['one_minus_omega'], s['count'], s['n_neg'], s['n_pos'], s['n_undecided'], s['n_known'], s['control']))
            print('   %-12s %-5s %-8s %-10s %-10s %-10s' % ('sigma_T', 'sign', 'members', 'mu<=1e-9', 'spread', 'fw_max'))
            for m in s['modes']:
                print('   %-12.9f %-5s %-8d %-10d %-10.2e %-10.2e' % (m['sigma_T'], m['sign'], m['n_members'], m['n_conv'], m['spread'], m['fw_max']))
            bar = run['rule']['polish_mu']
            print('   polished members: mu^2 at the vertex beside the bar mu^2 <= %.0e (mu <= %.0e)' % (bar ** 2, bar))
            s['members'], s['near_misses'] = [], []
            for m in run['modes']:
                for w, p_ in sorted(m['members'].items(), key=lambda kv: int(kv[0])):
                    row = dict(cluster=m['center'], kept_cluster=m['kept'], wall=int(w), sigma=p_['sigma'], mu=p_['mu'], mu2=p_['mu'] ** 2,
                               bar_mu2=bar ** 2, passed=bool(p_['mu'] <= bar), rounds=p_['rounds'])
                    s['members'].append(row)
                    if row['mu'] > bar and row['mu'] <= NEAR:
                        s['near_misses'].append(row)
                    print('     cluster %.7f wall %s sigma %.10f mu^2 %.2e  bar %.0e  %s' % (
                        m['center'], w, p_['sigma'], row['mu2'], row['bar_mu2'], 'ok' if row['passed'] else 'DROPPED' + (' (near miss)' if row['mu'] <= NEAR else '')))
            if s['near_misses']:
                print('   near misses (bar < mu <= %.0e): %d' % (NEAR, len(s['near_misses'])))
            for r in rows:
                print('   known %-6s Re s %.4e  Im s %.9f  sigma_T %s  dsigma %s  bar %.2e  %s' % (
                    r['zero'], r['re_s'], r['im_s'], '%.9f' % r['sigma_T'] if r['matched'] else '-',
                    '%.2e' % r['dsigma'] if r['dsigma'] is not None else '-', r['bar'], 'P ok' if r['matched'] else 'P FAIL'))
            if known:
                print('   C: negative modes %d, known zeros %d -> %s;   candidates without a known zero: %s' % (
                    nneg, len(known), 'equal' if s['C'] else 'DIFFER', ['%.9f' % f for f in free] or 'none'))
    muts = {}
    for p in sorted(glob.glob(os.path.join(d, 'mut_*.json'))):
        m = load(p)
        base = load(os.path.join(d, 'a1.30_l3.json'))
        f, why = fires(base, m)
        name = os.path.basename(p)[len('mut_'):-len('.json')]      # a Star mutation is not written to the analysis json, the file name carries it
        muts[os.path.basename(p)[:-5]] = dict(mutation=name, fired=f, why=why, count=m.get('count'), n_neg=m.get('n_neg'))
        print('\nMUTATION %-10s %s  count %s negative %s  %s' % (name, 'FIRED' if f else 'MISSED', m.get('count'), m.get('n_neg'),
                                                                 '; '.join(why)))
    if out:
        json.dump(dict(runs=summ, mutations=muts), open(out, 'w'), indent=1, default=float)
    if md:
        with open(md, 'w') as fh:
            fh.write('| alpha_0 | l | 1 - omega | trapped modes | sigma_T of each (members, of which mu <= 1e-9; spread over members) |\n|---|---|---|---|---|\n')
            for key, s in sorted(summ.items()):
                if s['ell'] in (4, 5):
                    fh.write('| %s | %d | %.6f | %d (negative %d, positive %d, undecided %d) | %s |\n' % (
                        s['alpha'], s['ell'], s['one_minus_omega'], s['count'], s['n_neg'], s['n_pos'], s['n_undecided'],
                        '; '.join('%.7f (%d, %d, %.0e)' % (m['sigma_T'], m['n_members'], m['n_conv'], m['spread']) for m in s['modes'])))


if __name__ == '__main__':
    main()
