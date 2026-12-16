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
    name = re.sub(r'_r\d+$', '', name)                                # a rerun keeps its mutation word (README A6)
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
    for lst in ('A.txt', 'B.txt', 'B2.txt', 'B3.txt'):                # B is the first worker-B list, stopped; B3 reruns the D side of B2 (README A6)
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
    if name in ('P4_none', 'P4_p3_shift'):
        return 'superseded: crashed before any root (README A2; see %s)' % (name + '_r3')
    if name == 'S0_build':
        return 'superseded: signed M defect (README A1; see S0_build_r2)'
    if name in ('P2_rate2', 'P2_conj', 'P2_noise') and rc_of('P2_none') != 0:
        return 'exit %d, not counted (P2_none failed; see P2L_%s)' % (rc, name.split('_', 1)[1])      # README A4
    m = re.fullmatch(r'E_U1_(\w+)', name)
    if m and rc == 0:                                                  # exit 0 is E0 only; E1 reads the ratio (cmd_energy)
        e = load(os.path.join(G.RUNS, f'E_U1__m_{m.group(1)}.json'))
        if e is not None and (e['E']['E'] >= 0 or abs(e['ratio'] - 1) > G.GOLDEN_BAR):
            return 'fired (E1; E0 passes)'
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


KEYS = ('U1', 'U0', 'U2', 'G0')


def load(path):
    return json.load(open(path)) if os.path.exists(path) else None


def r1_of(key):
    """(R1 record of the S ladder, its middle member, resolved flag)"""
    r = load(os.path.join(G.RUNS, f'R1_{key}.json'))
    if not r or not r.get('ladder'):
        return None, None, False
    return r, r['ladder'][1], bool(r.get('rv', {}).get('resolved')) and bool(r.get('r1', {}).get('ok'))


def d_class(key):
    import gzero558_cls  # noqa: F401
    import compact_polar_touch551_cls as C
    r = G.d_record(key)
    if r is None:
        return None, None, None
    cls, ck = C.decide(r, None)
    return cls, r, ck


def g_of(key, S=None):
    """signed g of the star's mode from #554's classify of its family (None without a T run)"""
    S = S or setup_s()
    try:
        c, _ = S.classify(G.FAM[key], '')
    except Exception:
        return None
    m = {x['alpha']: x for x in c.get('members', [])}.get(G.tag(G.STARS[key]))
    return None if m is None else m['g']


def cmd_energy():
    """E1 and E0 per star: E, L_out, the golden-rule Re s against the measured -eta of the S pole.  Bar (README E1): E < 0 and
    |pred / measured - 1| <= GOLDEN_BAR where C-S is resolved; at G0 the ratio is reported without a bar"""
    out = ['| star | alpha_0 | C-S resolved | Re s (S, -eta) | E | L_out | L_out / g^2 | Re s pred = -L_out/(2E) | pred / S | E0 checks | E1 |', '|---|---|---|---|---|---|---|---|---|---|---|']
    res, ok_all = {}, True
    for key in KEYS:
        r1, mid, resolved = r1_of(key)
        e = load(os.path.join(G.RUNS, f'E_{key}.json'))
        if e is None:
            out.append(f'| {key} | {G.STARS[key]} | {"yes" if resolved else "no"} | | | | | | | not run | |')
            continue
        E = e['E']['E']
        neg = E < 0
        good = abs(e['ratio'] - 1) <= G.GOLDEN_BAR
        barred = resolved and key != 'G0'
        verdict = ('pass' if (neg and good) else 'FAIL') if barred else ('E < 0 ' + ('yes' if neg else 'NO') + '; ratio reported, no bar')
        if barred:
            ok_all &= bool(neg and good)
        res[key] = dict(E=E, L_out=e['L_out'], re_s_known=e['Re_s_known'], re_s_pred=e['Re_s_pred'], ratio=e['ratio'], ok_checks=e['ok_checks'],
                        resolved=resolved, E1=verdict)
        g = g_of(key)
        lg = f'{e["L_out"] / g ** 2:.3e}' if g else 'no T run'
        res[key]['g'], res[key]['L_out_over_g2'] = g, (e['L_out'] / g ** 2 if g else None)
        out.append(f'| {key} | {G.STARS[key]} | {"yes" if resolved else "no"} | {e["Re_s_known"]:+.4e} | {E:+.5e} | {e["L_out"]:+.4e} | {lg} | {e["Re_s_pred"]:.4e} | '
                   f'{e["ratio"]:.4f} | {"ok" if e["ok_checks"] else "FAIL"} | {verdict} |')
    # a mutation fires when E0 (ok_checks false) or E1 (E >= 0, or the ratio off by more than the bar) fails
    out += ['', '| U1 mutation | E0 ok_checks | E | pred / S | E1 | fired by |', '|---|---|---|---|---|---|']
    res['mutations_U1'] = {}
    for m in ('swapab', 'c2', 'noH0p', 'noi', 'csign', 'drop_H0F', 'Ecut3', 'noBW'):
        e = load(os.path.join(G.RUNS, f'E_U1__m_{m}.json'))
        if e is None:
            out.append(f'| {m} | not run | | | | |')
            continue
        e0 = bool(e['ok_checks'])
        e1 = bool(e['E']['E'] < 0 and abs(e['ratio'] - 1) <= G.GOLDEN_BAR)
        by = [n for n, good in (('E0', e0), ('E1', e1)) if not good] or ['none (MISSED)']
        res['mutations_U1'][m] = dict(e0=e0, e1=e1, ratio=e['ratio'], E=e['E']['E'], fired_by=by)
        out.append(f'| {m} | {"ok" if e0 else "FAIL"} | {e["E"]["E"]:+.5e} | {e["ratio"]:.4f} | {"pass" if e1 else "FAIL"} | {", ".join(by)} |')
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, 'ENERGY.md'), 'w').write(txt)
    json.dump(res, open(os.path.join(G.RUNS, 'ENERGY.json'), 'w'), indent=1, default=float)
    print(txt)
    return res, ok_all


def cmd_claims(mutate=None):
    """C-X, PR, H1, H2, H3 per star from the stored records.  Mutations (each moves one input and its check must fail):
    d_shift (D's Re s x 1.1: C-X), pred_shift (observed Re s x 10: PR), g_scale (g x 10 at G0 and U0: H2).  Exit 1 when the check of the
    mutation fails; unmutated, exit 1 when C-X or PR fails (H1 to H3 are the claims; their outcome is the result)"""
    pred = load(os.path.join(G.RUNS, 'PRED.json'))
    S = setup_s()
    fam_g = {}
    for fam in ('c03', 'up'):
        try:
            c, _ = S.classify(fam, '')
        except Exception as ex:                                              # a family without its runs
            c = dict(members=[], error=repr(ex))
        fam_g[fam] = {m['alpha']: m for m in c.get('members', [])}
    rows, cx_ok, pr_ok, h2_ok = [], True, True, True
    h1_refuted, h3_ok = [], True
    for key in KEYS:
        cls, rec, ck = d_class(key)
        r1, mid, resolved = r1_of(key)
        zD = G.cx(rec['root']['s']) if rec else None
        if zD is not None and mutate == 'd_shift':
            zD = complex(zD.real * 1.1, zD.imag)
        row = dict(key=key, alpha=G.STARS[key], D_class=cls, S_resolved=resolved)
        # C-X
        if cls in ('growing', 'decaying') and mid:
            eta, sp, sig = mid['eta'], mid['spread'], mid['sig0']
            bar_im, bar_re = G.PBAR_ROOT(eta), max(0.02 * abs(zD.real), 3 * sp)
            dim, dre = abs(sig - zD.imag), abs(-eta - zD.real)
            ok = bool(dim <= bar_im and dre <= bar_re)
            cx_ok &= ok
            row['CX'] = dict(ok=ok, d_im=dim, bar_im=bar_im, d_re=dre, bar_re=bar_re)
        else:
            row['CX'] = 'not applicable (D has no class)' if mid else 'not run'
        # observed Re s, PR
        obs = zD.real if cls in ('growing', 'decaying') else (-mid['eta'] if resolved else None)
        if obs is not None and mutate == 'pred_shift':
            obs *= 10.0
        pk = pred['stars'][key] if pred else None
        if obs is None or pk is None:
            row['PR'] = 'unresolved (no class, S not resolved)' if pk else 'no prediction file'
        else:
            lo, hi = pk['lo'] / G.PR_FACTOR, pk['hi'] * G.PR_FACTOR
            ok = bool(obs <= hi and (pk['includes_zero'] or obs >= lo))
            pr_ok &= ok
            row['PR'] = dict(ok=ok, obs=obs, lo=lo, hi=hi, includes_zero=pk['includes_zero'], source='D' if cls in ('growing', 'decaying') else 'S')
        # H1, H3
        if cls == 'decaying' or (resolved and mid['eta'] > 0):
            h1_refuted.append(key)
        if resolved and not (mid['tau_sign'] == -1 and mid['tau_valid']):
            h3_ok = False
        # H2
        if key in ('G0', 'U0'):
            fam = G.FAM[key]
            mem = fam_g[fam].get(G.tag(G.STARS[key]))
            nb = [fam_g[fam][f'{b:.4f}']['g'] for b in G.NEIGH[fam] if f'{b:.4f}' in fam_g[fam]]
            if mem is None or not nb:
                row['H2'] = 'no T run'
            else:
                g = mem['g'] * (10.0 if mutate == 'g_scale' else 1.0)
                ok = bool(abs(g) <= G.H2_FRAC * min(abs(x) for x in nb))
                h2_ok &= ok
                row['H2'] = dict(ok=ok, g=g, min_abs_g_neighbors=min(abs(x) for x in nb))
        rows.append(row)
    res = dict(mutate=mutate, CX=cx_ok, PR=pr_ok, H1_refuted_by=h1_refuted, H2=h2_ok, H3=h3_ok, rows=rows)
    txt = json.dumps(res, indent=1, default=float)
    if not mutate:
        open(os.path.join(G.RUNS, 'CLAIMS.json'), 'w').write(txt)
    print(txt)
    target = dict(d_shift=cx_ok, pred_shift=pr_ok, g_scale=h2_ok)
    if mutate:
        print(f'mutation {mutate}: the check {"FIRED" if not target[mutate] else "did not fire"}')
        return 0 if target[mutate] else 1
    return 0 if (cx_ok and pr_ok) else 1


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
    elif cmd == 'energy':
        res, ok = cmd_energy()
        sys.exit(0 if ok else 1)
    elif cmd == 'claims':
        o = dict(x[2:].split('=', 1) for x in sys.argv[2:] if x.startswith('--') and '=' in x)
        sys.exit(cmd_claims(o.get('mutate')))
    elif cmd == 'k3':
        o = dict(x[2:].split('=', 1) for x in sys.argv[2:] if x.startswith('--') and '=' in x)
        sys.exit(cmd_k3(o.get('mutate'), o.get('out')))
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
