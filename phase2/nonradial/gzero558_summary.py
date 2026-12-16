"""#558's tables, written from the files of the raw folder only (README of negative-mass-raw I558-rpi5).

  checks            every queue job of record: exit code, meaning (pass / FAIL for an unmutated check, fired / MISSED for a mutation), last log line
                    -> runs/CHECKS.md
  stars             the D class of each new star and its failed rules, root, boxes and brackets  -> runs/STARS.md
  s                 the S side: ladder members, variants, #554 outcomes per family, g, delay sign   -> runs/S.md
  energy            E, L_out, predicted and measured Re s, golden-rule ratio                          -> runs/ENERGY.md
  all               the four in this order, then runs/SUMMARY.json
Run from this directory with R558 set (the launcher sets it): `R558=... python gzero558_summary.py checks`.  Nothing here changes a bar.
"""
import glob
import json
import os
import re
import sys

import gzero558_lib as G

RAW = G.RAW
MUT_WORDS = ('rate2', 'conj', 'noise', 'synth_mirror', 'synth_jitter', 'synth_nospread', 'synth_noisyroot', 'synth_offsetroot', 'p3_registered', 'p3_shift',
             'drop_cross', 'inL', 'noBW', 'star_off', 'kappa', 'ell', 'qsign', 'reg_missing', 'swapab', 'c2', 'noH0p', 'noi', 'csign', 'drop_H0F', 'Ecut3',
             'root_last', 'root_far', 'variant_shift', 'cls_flip', 'sign_flip', 'count_split', 'ring_shift', 'ring_conj', 'box_shift', 'box_conj', 'box_coarse',
             'r2_nocenter', 'd_shift', 'dropagree', 'same', 'g_scale', 'pred_shift', 'ray_import')


def is_mutation(name):
    tail = name.split('_', 1)[1] if '_' in name else ''
    return any(tail == w or tail.endswith('_' + w) or name.endswith('_' + w) for w in MUT_WORDS) and not name.startswith(('C_U1_none', 'D_'))


def rc_of(name):
    f = os.path.join(RAW, 'done', name + '.rc')
    return int(open(f).read().strip()) if os.path.exists(f) else None


def last_line(name):
    f = os.path.join(RAW, 'logs', name + '.log')
    if not os.path.exists(f):
        return ''
    ls = [x.rstrip() for x in open(f, errors='replace') if x.strip()]
    ls = [x for x in ls if not x.endswith(' exit ' + str(rc_of(name)))] or ls
    return (ls[-1] if ls else '')[:150]


def jobs():
    names = []
    for lst in ('A.txt', 'B2.txt', 'B3.txt'):                        # B3 reruns the D side of B2 from D_U1 on (README A6)
        p = os.path.join(RAW, 'lists', lst)
        if os.path.exists(p):
            names += [x.split('|', 1)[0] for x in open(p) if x.strip() and x.split('|', 1)[0] not in names]
    return names


def meaning(name, rc):
    if rc is None:
        return 'not run'
    if rc == 4:
        return 'blocked (a dependency did not exit 0)'
    if rc in (2, 11, 137, 143) and not name.startswith('K_'):
        return 'CRASH (no verdict)'
    if name in ('P4_none_r2', 'P4_p3_shift_r2'):
        return 'superseded: ran the ray D (README A6; see %s)' % name.replace('_r2', '_r3')
    if name in ('P2_rate2', 'P2_conj', 'P2_noise') and rc_of('P2_none') != 0:
        return 'exit %d, not counted (P2_none failed; see P2L_%s)' % (rc, name.split('_', 1)[1])      # README A4
    if is_mutation(name):
        return 'fired' if rc != 0 else 'MISSED'
    return 'pass' if rc == 0 else 'FAIL'


def cmd_checks():
    rows = []
    for n in jobs():
        rc = rc_of(n)
        rows.append((n, rc, meaning(n, rc), last_line(n)))
    out = ['| job | exit | meaning | last log line |', '|---|---|---|---|']
    out += [f'| {n} | {"-" if rc is None else rc} | {m} | {ll.replace("|", "/")} |' for n, rc, m, ll in rows]
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, 'CHECKS.md'), 'w').write(txt)
    print(txt)
    bad = [r for r in rows if r[2] in ('FAIL', 'MISSED', 'CRASH (no verdict)')]
    print(f'{len(bad)} jobs FAIL, MISSED or CRASH:', ', '.join(r[0] for r in bad))
    return rows


def cx(z):
    return complex(z[0], z[1])


def cmd_stars():
    import gzero558_cls  # noqa: F401  (sets the five-decimal patches before #551's decide is used)
    import compact_polar_touch551_cls as C
    rows, out = [], ['| star | alpha_0 | class | failed rules | Re s | Im s | last step | box counts R/L (rtol 1e-10; 1e-12) | variants spread of Re s |', '|---|---|---|---|---|---|---|---|---|']
    for key in ('U1', 'U0', 'U2', 'G0'):
        r = G.d_record(key)
        if r is None:
            out.append(f'| {key} | {G.STARS[key]} | not run | | | | | | |')
            continue
        cls, ck = C.decide(r, None)
        failed = [c[0] for c in ck if not c[1]]
        z = cx(r['root']['s'])
        bx = r.get('box', {})
        cnt = '; '.join(','.join(str(bx.get(t, {}).get(s, {}).get('count', '-')) for s in 'RL') for t in ('1e-10', '1e-12'))
        vs = [cx(v['s']).real for v in r.get('variants', []) if isinstance(v, dict) and 's' in v]
        sp = f'{0.5 * (max(vs) - min(vs)):.1e}' if vs else '-'
        out.append(f'| {key} | {G.STARS[key]} | {cls} | {", ".join(failed) or "-"} | {z.real:+.4e} | {z.imag:.12f} | {r["root"]["last"]:.1e} | {cnt} | {sp} |')
        rows.append(dict(key=key, cls=cls, failed=failed, s=[z.real, z.imag], last=r['root']['last']))
    for fam in ('up', 'c03'):
        f = os.path.join(G.RUNS, f'verdict_{fam}.json')
        if os.path.exists(f):
            v = json.load(open(f))
            out.append(f'\nfamily {fam}: ' + ('; '.join(f"BRACKET ({b['lo']}, {b['hi']}) counts {json.dumps(b['counts'])}" for b in v['brackets']) or 'no bracket') + f"; classes {v['counts']}")
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, 'STARS.md'), 'w').write(txt)
    print(txt)
    return rows


def setup_s():
    """#554's summary pointed at this task's results: RUNS, the member lists with the new stars, the stored Re s and Im s of each star
    (the D root of the same task for the new stars, NaN where D has none; the comparison carries no bar)"""
    import realaxis554_summary as S
    S.RUNS = G.RUNS554
    new = {k: G.tag(a) for k, a in G.STARS.items()}
    for key, t in new.items():
        r = G.d_root(key)
        S.STORED_T[t] = r[0] if r else float('nan')
        S.STORED_SIG[t] = r[1] if r else G.im_interp(key)
    c03 = sorted(set(S.ALPHAS['c03']) | {new['G0']}, key=float)
    up = sorted(set(S.ALPHAS['up']) | {new['U0'], new['U1'], new['U2']}, key=float, reverse=True)
    S.ALPHAS['c03'], S.ALPHAS['up'] = tuple(c03), tuple(up)
    return S


def fam_table(S, fam):
    """#554 `cmd_t` for one family, with a family that lacks a member reported as O4 (its `classify` returns no g_zero then)"""
    names = sorted({re.sub(r'^T_a[0-9.]+_%s' % fam, '', os.path.basename(f)[4:-5]) for f in glob.glob('%s/res_T_a*_%s*.json' % (S.RUNS, fam))})
    res = {}
    for suf in names:
        c, _ = S.classify(fam, suf)
        res[suf or 'default'] = c
    base = res.get('default')
    out = [f'## family {fam}: members {", ".join(S.ALPHAS[fam])}', '']
    if base and base['members']:
        out += ['| star | eta est | spread | fit range | rel diff to stored Re s | sigma0 | sigma0 - stored Im s | 1-omega | delay sign | delay pole part | phi0 | g | Im/|R| | eta/g^2 |',
                '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for r in base['members']:
            out.append('| %s | %.4e | %.1e | [%.3e, %.3e] | %+.1e | %.9f | %+.1e | %.4f | %+d (%s) | %.3e | %+.3f | %+.4e | %.1e | %.3e |' % (
                r['alpha'], r['eta'], r['spread'], r['eta_lo'], r['eta_hi'], r['rel_stored'], r['sig0'], r['dsig'], r['one_minus_omega'], r['tau_sign'],
                'valid' if r['tau_valid'] else 'INVALID', r['tau_pole'], r['phi0'], r['g'], r['im_over'], r['eta_over_g2']))
        out.append('')
        out.append('references 0..4 outcomes: %s; sign agree %s; max phi jump %.3f; eta/g^2 half-range / median %.3f' % (
            [v['outcome'] for v in base['refs'].values()], base['sign_agree'], base['phi_jump_max'], base['ratio_spread']))
        for z in base['g_zero']:
            out.append('g = 0 between %.4f and %.4f: linear on the pair %.5f, polynomial through all %d stars %s (interpolations, not stars; no bar)' % (
                z['between'][0], z['between'][1], z['linear'], len(base['members']), '%.5f' % z['poly'] if z['poly'] else 'none in the pair'))
    else:
        out.append('default: ' + (base['outcome'] if base else 'no files'))
    out += ['', '| variant | outcome | g signs (ref 0) | eta per star |', '|---|---|---|---|']
    for suf, c in res.items():
        g = c['refs'].get(0, {}).get('g', [])
        out.append('| %s | %s | %s | %s |' % (suf, c['outcome'], ''.join('+' if x > 0 else '-' for x in g), ' '.join('%.3e' % m['eta'] for m in c['members'])))
    return res, '\n'.join(out) + '\n'


def cmd_s():
    S = setup_s()
    res, txt = {}, ''
    for fam in ('c03', 'up'):
        r, t = fam_table(S, fam)
        res[fam] = r
        txt += t + '\n'
    open(os.path.join(G.RUNS, 'S.md'), 'w').write(txt)
    json.dump(res, open(os.path.join(G.RUNS, 'S_summary.json'), 'w'), indent=1, default=float)
    print(txt)
    return res


K3_RFAR = '28.0'
K3_CONTRAST = 100.0


def cmd_k3(mutate=None, out=None):
    """K3 (README A5): the contrast of the `kappa` mutation against the unmutated code at r_far = 28, from the stored K2 rows.  Bar: on every
    row the mutated max |S(28) - S(110)| is at least K3_CONTRAST times the unmutated one.  `same` mutation: the unmutated rows in both roles."""
    a = json.load(open(os.path.join(G.RUNS, 'K2_none.json')))
    b = json.load(open(os.path.join(G.RUNS, 'K2_none.json' if mutate == 'same' else 'K2_kappa.json')))
    ub = {r['key']: r['dev'][K3_RFAR] for r in a['rows']}
    mt = {r['key']: r['dev'][K3_RFAR] for r in b['rows']}
    ok = True
    for k in ub:
        c = mt[k] / ub[k]
        good = c >= K3_CONTRAST
        ok &= good
        print(f'K3 {k}: r_far 28 mutated {mt[k]:.3e} unmutated {ub[k]:.3e} contrast {c:.3g}  {"ok" if good else "BELOW the bar " + str(K3_CONTRAST)}')
    print(f'{"PASS" if ok else "FAIL"}  K3 kappa contrast >= {K3_CONTRAST:g} at r_far 28 on {sum(mt[k] / ub[k] >= K3_CONTRAST for k in ub)} of {len(ub)} rows (mutation {mutate})')
    if out:
        json.dump(dict(mutate=mutate, contrast={k: mt[k] / ub[k] for k in ub}, ok=ok), open(out, 'w'), indent=1)
    return 0 if ok else 1


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    if cmd == 'checks':
        cmd_checks()
    elif cmd == 'stars':
        cmd_stars()
    elif cmd == 's':
        cmd_s()
    elif cmd == 'k3':
        o = dict(x[2:].split('=', 1) for x in sys.argv[2:] if x.startswith('--') and '=' in x)
        sys.exit(cmd_k3(o.get('mutate'), o.get('out')))
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
