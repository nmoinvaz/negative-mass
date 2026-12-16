"""#559's tables, from the files of the raw folder only (README of negative-mass-raw I559-rpi5, Part B).  Nothing here changes a bar.

  checks               every job of record: exit code against the declared one -> runs/CHECKS.md
  stars [--fam=F]      per star: D class and failed rules, S class (T run, ladder), final class, CX, 1 - omega beside Im s -> runs/STARS_<fam>.md
  claims [--mutate=d_shift]    CX at every star where both codes are determined; the mutation moves Re s of D by 1.1 and must fail the check
  p4                   the scoring of P4 on the c03 stars -> runs/P4.json
  energy               E0 and E1 per E star and the eight E mutations -> runs/ENERGY.md
  g [--fam=F]          g and eta / g^2 of #554's classify_family, reference 0 (reported, no bar) -> runs/G_<fam>.md
  k3 [--mutate=same] [--base=K2e]   #558's K3 on runs/K2_none.json and runs/K2_kappa.json (--base=K2e: on K2e_none.json and K2e_kappa.json)
  ladder_keys --fam=F  the ladder stars and the E stars of a family, as JSON
  all                  the tables in this order
"""
import glob
import json
import os
import re
import sys

import chain559_lib
import gzero558_lib as G
import numpy as np

R = chain559_lib.R559
VARIANTS = ('rm20', 'rm28', 'rm44', 'rfar80', 'rfar150', 'gauss6', 'gauss10', 'mesh_half', 'r00_1e-3', 'r00_5e-3')
ANCHOR = {'c03': 'c03_1.1500', 'c04': 'c04_1.3000'}
RV_MUTATE = False
E_MUT = ('swapab', 'c2', 'noH0p', 'noi', 'csign', 'drop_H0F', 'Ecut3', 'noBW')


def load(p):
    return json.load(open(p)) if os.path.exists(p) else None


def keys_of(fam):
    ks = [k for k in chain559_lib.KEYS if chain559_lib.KEYS[k]['fam'] == fam]
    return sorted(ks, key=lambda k: -G.STARS[k])


def t_file(key, variant=None):
    lab = f'T_a{G.tag(G.STARS[key])}_{G.FAM[key]}' + (f'__v_{variant}' if variant else '')
    return os.path.join(G.RUNS554, f'res_{lab}.json')


def member_class(m):
    """S class of one fit (a T run's `res`, or a ladder member): the delay sign must carry the sign of eta"""
    if 'error' in m or not m.get('valid', m.get('tau_valid')) or not abs(m['eta']) > 3 * m['spread']:
        return 'undetermined'
    tau = m['tau'] if 'tau' in m else m['tau_sign']
    if m['eta'] < 0 and tau == -1:
        return 'growing'
    if m['eta'] > 0 and tau == 1:
        return 'decaying'
    return 'undetermined'


def t_member(d):
    if d is None:
        return None
    if 'res' not in d:
        return dict(error=d.get('error', 'no result'), eta=float('nan'), spread=float('nan'), sig0=float('nan'), tau_sign=0, tau_valid=False)
    r = d['res']
    return dict(eta=r['eta'], spread=r['spread'], sig0=r['sig0'], tau_sign=r['delay']['sign'], tau_valid=bool(r['delay']['valid']), below=d['below_threshold'],
                omega1=d['one_minus_omega'])


def rv_of(key, r):
    """#556's ladder verdict `rv`.  cand writes it only with its in-process variants; without them it is rebuilt from the ten T jobs of the star (same rule)."""
    if r.get('rv') is not None:
        return r['rv']
    tv = [t_member(load(t_file(key, v))) for v in VARIANTS]
    if any(m is None for m in tv):
        return None
    mid = r['ladder'][1]
    mem = [dict(m) for m in tv]
    if RV_MUTATE:
        mem[0]['eta'] += 3 * abs(mid['eta'])
    cls = {member_class(m) for m in mem}
    ok = len(cls | {member_class(mid)}) == 1 and cls <= {'growing', 'decaying'}
    eta = [m['eta'] for m in mem] + [mid['eta']]
    rng = max(eta) - min(eta)
    return dict(ok=bool(ok), eta_range=float(rng), resolved=bool(ok and abs(mid['eta']) > 3 * rng), classes=sorted(cls), source='T variants')


def ladder_of(key):
    """(S class from the ladder or None, resolved, middle member, notes)"""
    r = load(os.path.join(G.RUNS, f'R1_{key}.json'))
    if r is None or r.get('mutate') or len(r.get('ladder', [])) < 2:
        return None, False, None, 'no ladder'
    mid = r['ladder'][1]
    c = member_class(mid)
    ok1 = bool(r.get('r1', {}).get('ok'))
    rv = rv_of(key, r)
    if rv is None:
        return 'undetermined', False, mid, 'ladder %s, no variants' % ('ok' if ok1 else 'failed')
    vc = set(rv['classes']) if rv.get('classes') else {member_class(v) for v in r['variants']}
    resolved = bool(ok1 and rv.get('resolved'))
    robust = vc == {c}
    cls = c if (resolved and robust) else 'undetermined'
    return cls, resolved, mid, f'ladder {"ok" if ok1 else "FAILED"}, resolved {resolved}, variants {sorted(vc)}'


def verdict_rows(fam):
    v = load(os.path.join(G.RUNS, f'verdict_{fam}.json'))
    return ({round(r['alpha'], 4): r for r in v['rows']}, v) if v else ({}, None)


def info(key, vrows=None, dshift=1.0):
    fam, al = G.FAM[key], G.STARS[key]
    z = G.cx(chain559_lib.KEYS[key]['s'])
    vr = (vrows if vrows is not None else verdict_rows(fam)[0]).get(round(al, 4))
    dcls = vr['cls'] if vr else 'not run'
    failed = [c['id'] for c in vr['checks'] if not c['ok']] if vr else []
    tm = t_member(load(t_file(key)))
    tcls = member_class(tm) if tm else 'not run'
    lcls, resolved, lmid, lnote = ladder_of(key)
    tvar = {v: member_class(t_member(load(t_file(key, v)))) for v in VARIANTS if load(t_file(key, v)) is not None}
    if lcls in ('growing', 'decaying') and tvar and set(tvar.values()) != {lcls}:       # a T variant that disagrees with the ladder leaves the class open
        lnote += '; T variants %s' % sorted(set(tvar.values()))
        lcls = 'undetermined'
    scls = lcls if lcls is not None else tcls
    use = lmid if lmid is not None else tm
    if dcls in ('growing', 'decaying') and scls in ('growing', 'decaying'):
        fin = dcls if dcls == scls else 'DISAGREE'
    elif dcls in ('growing', 'decaying'):
        fin = dcls + ' (D only)'
    elif scls in ('growing', 'decaying'):
        fin = scls + ' (S only)'
    else:
        fin = 'undetermined'
    cx = None
    if dcls in ('growing', 'decaying') and use is not None and 'error' not in use and use['tau_valid']:
        re_d = z.real * dshift
        bar_im, bar_re = G.PBAR_ROOT(use['eta']), max(0.02 * abs(re_d), 3 * use['spread'])
        d_im, d_re = abs(use['sig0'] - z.imag), abs(-use['eta'] - re_d)
        cx = dict(ok=bool(d_im <= bar_im and d_re <= bar_re), d_im=d_im, bar_im=bar_im, d_re=d_re, bar_re=bar_re, source='ladder' if lmid else 'T')
    omega1 = tm['omega1'] if tm and 'omega1' in tm else None
    return dict(key=key, fam=fam, alpha=al, re_s=z.real, im_s=z.imag, omega1=omega1, D=dcls, D_failed=failed, S_T=tcls, S_ladder=lcls, ladder_note=lnote, S=scls,
                final=fin, T_variants=tvar, CX=cx, eta=(use or {}).get('eta'), spread=(use or {}).get('spread'), sig0=(use or {}).get('sig0'), tau=(use or {}).get('tau_sign'),
                resolved=resolved)


def cmd_stars(fam):
    vrows, v = verdict_rows(fam)
    rows = [info(k, vrows) for k in keys_of(fam)]
    out = [f'family {fam}: {len(rows)} accepted stars', '',
           '| alpha_0 | Re s (D) | Im s | 1 - omega | Im s / (1 - omega) | D | D failed | S (T) | S (ladder) | class | -eta (S) | spread | CX |',
           '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        cx = '-' if r['CX'] is None else ('ok' if r['CX']['ok'] else f'FAIL (dIm {r["CX"]["d_im"]:.1e}/{r["CX"]["bar_im"]:.1e}, dRe {r["CX"]["d_re"]:.1e}/{r["CX"]["bar_re"]:.1e})')
        w1 = '-' if r['omega1'] is None else f'{r["omega1"]:.6f}'
        ratio = '-' if r['omega1'] is None else f'{r["im_s"] / r["omega1"]:.4f}'
        eta = '-' if r['eta'] is None or r['eta'] != r['eta'] else f'{-r["eta"]:+.4e}'
        sp = '-' if r['spread'] is None or r['spread'] != r['spread'] else f'{r["spread"]:.1e}'
        out.append(f'| {r["alpha"]:.4f} | {r["re_s"]:+.4e} | {r["im_s"]:.6f} | {w1} | {ratio} | {r["D"]} | {",".join(r["D_failed"]) or "-"} | {r["S_T"]} | '
                   f'{r["S_ladder"] or "-"} | {r["final"]} | {eta} | {sp} | {cx} |')
    if v:
        for b in v['brackets']:
            out.append(f'\nBRACKET D ({b["lo"]:.4f}, {b["hi"]:.4f}) counts {json.dumps(b["counts"])}; undetermined between {b["between_undetermined"]}')
        if not v['brackets']:
            out.append('\nno D bracket')
    det = [r for r in rows if r['S'] in ('growing', 'decaying')]
    for u, w in zip(sorted(det, key=lambda r: r['alpha']), sorted(det, key=lambda r: r['alpha'])[1:]):
        if u['S'] != w['S']:
            out.append(f'\nBRACKET S ({u["alpha"]:.4f}, {w["alpha"]:.4f}) class {u["S"]} -> {w["S"]}')
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, f'STARS_{fam}{"__m_rv_shift" if RV_MUTATE else ""}.md'), 'w').write(txt)
    print(txt)
    return rows


def cmd_claims(mutate=None):
    dshift = 1.1 if mutate == 'd_shift' else 1.0
    rows, bad = [], []
    for fam in ('c03', 'c04'):
        vrows = verdict_rows(fam)[0]
        for k in keys_of(fam):
            r = info(k, vrows, dshift)
            if r['CX'] is not None:
                rows.append(r)
                if not r['CX']['ok']:
                    bad.append(k)
    res = dict(mutate=mutate, n=len(rows), failed=bad, rows=[dict(key=r['key'], CX=r['CX']) for r in rows])
    print(json.dumps(res, indent=1, default=float))
    if not mutate:
        json.dump(res, open(os.path.join(G.RUNS, 'CLAIMS.json'), 'w'), indent=1, default=float)
    print(f'CX {"FAIL" if bad else "PASS"}: {len(rows) - len(bad)} of {len(rows)} stars agree' + (f' (mutation {mutate}: {"fired" if bad else "MISSED"})' if mutate else ''))
    return 1 if bad else 0


def box_pair_ok(counts, a, b):
    """one zero in the box on each side at both tolerances: (R, L) = (1, 0) at one star and (0, 1) at the other"""
    def side(al):
        c = counts[al]
        s = {(t, x['R'], x['L']) for t, x in c.items()}
        ok = all((x['R'], x['L']) in ((1, 0), (0, 1)) for x in c.values()) and len({(x['R'], x['L']) for x in c.values()}) == 1
        return ok, (list(c.values())[0]['R'], list(c.values())[0]['L']) if ok else None
    (oa, ca), (ob, cb) = side(a), side(b)
    return bool(oa and ob and ca != cb)


def cmd_p4():
    fam = 'c03'
    vrows, v = verdict_rows(fam)
    rows = [info(k, vrows) for k in keys_of(fam)]
    falsifiers, notes = [], []
    if v:
        for b in v['brackets']:
            a, bb = str(b['lo']), str(b['hi'])
            lo = next((r for r in rows if abs(r['alpha'] - b['lo']) < 1e-9), None)
            hi = next((r for r in rows if abs(r['alpha'] - b['hi']) < 1e-9), None)
            below = all(r is not None and r['omega1'] is not None and r['im_s'] < r['omega1'] for r in (lo, hi))
            try:
                good = box_pair_ok(b['counts'], a, bb)
            except (KeyError, TypeError):
                good = False
            (falsifiers if (good and below) else notes).append(f'bracket ({b["lo"]:.4f}, {b["hi"]:.4f}): counts {"opposite one-zero" if good else "not one zero each side"}, below 1 - omega {below}')
    for r in rows:
        if r['D'] == 'decaying' and r['S'] == 'decaying' and r['omega1'] is not None and r['im_s'] < r['omega1']:
            falsifiers.append(f'star {r["alpha"]:.4f} classed decaying by D and S')
        elif 'decaying' in (r['D'], r['S']):
            notes.append(f'star {r["alpha"]:.4f} decaying by one code only (D {r["D"]}, S {r["S"]})')
        elif r['re_s'] <= 0:
            notes.append(f'star {r["alpha"]:.4f}: Re s of the chain root {r["re_s"]:+.3e} is not positive, D {r["D"]}, S {r["S"]}')
    nund = [r['alpha'] for r in rows if r['final'] == 'undetermined']
    last = rows[-1] if rows else None
    if falsifiers:
        status = 'FALSIFIED'
    elif rows and not notes:
        status = 'SUPPORTED (numerical evidence, not proved)'
    else:
        status = 'NOT SUPPORTED, NOT FALSIFIED'
    res = dict(status=status, stars=len(rows), falsifiers=falsifiers, notes=notes, undetermined=nund,
               last=None if not last else dict(alpha=last['alpha'], re_s=last['re_s'], im_s=last['im_s'], omega1=last['omega1'], D=last['D'], S=last['S'],
                                               ratio=(last['im_s'] / last['omega1']) if last['omega1'] else None),
               counted_classes={k: sum(r['final'] == k for r in rows) for k in sorted({r['final'] for r in rows})})
    print(json.dumps(res, indent=1, default=float))
    json.dump(res, open(os.path.join(G.RUNS, 'P4.json'), 'w'), indent=1, default=float)
    return 0


def cmd_energy():
    out = ['| star | alpha_0 | C-S resolved | Re s (S, -eta) | E | L_out | Re s pred = -L_out/(2E) | pred / S | E0 | E1 |', '|---|---|---|---|---|---|---|---|---|---|']
    res, first = {}, None
    for f in sorted(glob.glob(os.path.join(G.RUNS, 'E_*.json'))):
        b = os.path.basename(f)[2:-5]
        if '__m_' in b:
            continue
        e = load(f)
        if not (e and 'E' in e):
            continue
        first = first or b
        r1 = load(os.path.join(G.RUNS, f'R1_{b}.json'))
        rv = rv_of(b, r1) if r1 else None
        resolved = bool(rv and rv.get('resolved') and r1.get('r1', {}).get('ok'))
        E = e['E']['E']
        good = abs(e['ratio'] - 1) <= G.GOLDEN_BAR
        e1 = ('pass' if (E < 0 and good) else 'FAIL') if resolved else ('E < 0 ' + ('yes' if E < 0 else 'NO') + '; ratio reported (C-S not resolved)')
        res[b] = dict(E=E, L_out=e['L_out'], re_s_known=e['Re_s_known'], re_s_pred=e['Re_s_pred'], ratio=e['ratio'], ok_checks=e['ok_checks'], resolved=resolved, E1=e1)
        out.append(f'| {b} | {G.STARS.get(b, float("nan")):.4f} | {"yes" if resolved else "no"} | {e["Re_s_known"]:+.4e} | {E:+.5e} | {e["L_out"]:+.4e} | {e["Re_s_pred"]:.4e} | '
                   f'{e["ratio"]:.4f} | {"ok" if e["ok_checks"] else "FAIL"} | {e1} |')
    if first:
        out += ['', f'| {first} mutation | E0 ok_checks | E | pred / S | E1 | fired by |', '|---|---|---|---|---|---|']
        res['mutations'] = {}
        for m in E_MUT:
            e = load(os.path.join(G.RUNS, f'E_{first}__m_{m}.json'))
            if e is None:
                out.append(f'| {m} | not run | | | | |')
                continue
            e0 = bool(e['ok_checks'])
            e1 = bool(e['E']['E'] < 0 and abs(e['ratio'] - 1) <= G.GOLDEN_BAR)
            by = [n for n, g in (('E0', e0), ('E1', e1)) if not g] or ['none (MISSED)']
            res['mutations'][m] = dict(e0=e0, e1=e1, ratio=e['ratio'], E=e['E']['E'], fired_by=by)
            out.append(f'| {m} | {"ok" if e0 else "FAIL"} | {e["E"]["E"]:+.5e} | {e["ratio"]:.4f} | {"pass" if e1 else "FAIL"} | {", ".join(by)} |')
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, 'ENERGY.md'), 'w').write(txt)
    json.dump(res, open(os.path.join(G.RUNS, 'ENERGY.json'), 'w'), indent=1, default=float)
    print(txt)
    return 0


def cmd_g(fam):
    import realaxis554_est as est
    import realaxis554_summary as S
    ms, names = [], []
    for k in sorted(keys_of(fam), key=lambda k: G.STARS[k]):
        d = load(t_file(k))
        if d and 'res' in d:
            ms.append(S.member(d))
            names.append(k)
    out = [f'family {fam}: {len(ms)} T runs; #554 classify_family, reference 0 (reported, no bar)', '']
    try:
        for m in ms:
            m['ref'] = 0
        outcome, rows, _ = est.classify_family(ms)
        out += [f'outcome {outcome}', '', '| key | eta | g | eta / g^2 | Im/|R| |', '|---|---|---|---|---|']
        for k, m, r in zip(names, ms, rows):
            out.append(f'| {k} | {m["eta"]:+.4e} | {r["g"]:+.4e} | {m["eta"] / r["g"] ** 2:.3e} | {r["im_over"]:.1e} |')
    except Exception as ex:
        out.append(f'classify_family failed: {ex!r}')
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, f'G_{fam}.md'), 'w').write(txt)
    print(txt)
    return 0


def declared_expected():
    exp = {}
    for f in sorted(glob.glob(os.path.join(R, 'lists', 'expected*.json'))):
        if 'superseded' in f:
            continue
        exp.update(json.load(open(f)))
    return exp


def cmd_checks():
    exp = declared_expected()
    sup = load(os.path.join(R, 'lists', 'expected_superseded.json')) or {}
    rows = []
    for n, want in sorted(exp.items()):
        p = os.path.join(R, 'done', f'{n}.rc')
        rc = int(open(p).read()) if os.path.exists(p) else None
        if rc is None:
            m = 'not run'
        elif rc == 4:
            m = 'blocked'
        elif rc == 5:
            m = 'budget-skipped (A6)' + ('; released as %s_rel (A8)' % n if f'{n}_rel' in exp else '')
        elif want is None:
            m = f'exit {rc}; no declared code (reported from its own table: README A4, P2 and the E table)'
        elif want == 0:
            m = 'pass' if rc == 0 else ('FAIL' if rc == 1 else 'CRASH')
        else:
            m = 'fired' if rc == 1 else ('MISSED' if rc == 0 else 'CRASH')
        ll = ''
        lp = os.path.join(R, 'logs', f'{n}.log')
        if os.path.exists(lp):
            ls = [x.rstrip() for x in open(lp, errors='replace') if x.strip() and not x.rstrip().endswith(f' exit {rc}')]
            ll = (ls[-1] if ls else '')[:140]
        rows.append((n, rc, want, m, ll))
    for n in sorted(sup):
        p = os.path.join(R, 'done', f'{n}.rc')
        rows.append((n, int(open(p).read()) if os.path.exists(p) else None, sup[n], 'superseded (README A1)', ''))
    out = ['| job | exit | declared | meaning | last log line |', '|---|---|---|---|---|']
    out += [f'| {n} | {"-" if rc is None else rc} | {"-" if w is None else w} | {m} | {ll.replace("|", "/")} |' for n, rc, w, m, ll in rows]
    txt = '\n'.join(out) + '\n'
    open(os.path.join(G.RUNS, 'CHECKS.md'), 'w').write(txt)
    print(txt)
    bad = [r[0] for r in rows if r[3] in ('FAIL', 'MISSED', 'CRASH', 'blocked')]
    print(f'{len(bad)} jobs FAIL, MISSED, CRASH or blocked:', ', '.join(bad))
    return 0


def ladder_keys(fam):
    """the ladder stars and the E stars of a family (README Part B, tiers S2 and E)"""
    ks = sorted(keys_of(fam), key=lambda k: G.STARS[k])               # ascending alpha
    lad = {ANCHOR[fam]} & set(ks)
    if fam == 'c03':
        e = ks[:3]
    else:
        e = [ks[0], ks[-1]]
    lad |= set(e)
    rows = [info(k) for k in ks]
    det = [r for r in rows if r['D'] in ('growing', 'decaying')]
    for u, w in zip(det, det[1:]):
        if u['D'] != w['D']:
            lad |= {u['key'], w['key']}
    det = [r for r in rows if r['S_T'] in ('growing', 'decaying')]
    for u, w in zip(det, det[1:]):
        if u['S_T'] != w['S_T']:
            lad |= {u['key'], w['key']}
    return sorted(lad, key=lambda k: G.STARS[k]), e


def cmd_k3(mutate=None, out=None, base='K2'):
    import gzero558_summary as GS
    if base == 'K2':
        return GS.cmd_k3(mutate, out)
    a = json.load(open(os.path.join(G.RUNS, f'{base}_none.json')))               # K3 on the rows of another K2 run (K2c04, K2e)
    b = json.load(open(os.path.join(G.RUNS, f'{base}_none.json' if mutate == 'same' else f'{base}_kappa.json')))
    ub = {r['key']: r['dev'][GS.K3_RFAR] for r in a['rows']}
    mt = {r['key']: r['dev'][GS.K3_RFAR] for r in b['rows']}
    ok = True
    for k in ub:
        c = mt[k] / ub[k]
        ok &= c >= GS.K3_CONTRAST
        print(f'K3 ({base}) {k}: nominal r_far 28 mutated {mt[k]:.3e} unmutated {ub[k]:.3e} contrast {c:.3g}  {"ok" if c >= GS.K3_CONTRAST else "BELOW the bar " + str(GS.K3_CONTRAST)}')
    print(f'{"PASS" if ok else "FAIL"}  K3 ({base}) kappa contrast >= {GS.K3_CONTRAST:g} on {sum(mt[k] / ub[k] >= GS.K3_CONTRAST for k in ub)} of {len(ub)} rows (mutation {mutate})')
    if out:
        json.dump(dict(mutate=mutate, contrast={k: mt[k] / ub[k] for k in ub}, ok=ok), open(out, 'w'), indent=1)
    return 0 if ok else 1


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ''
    o = dict(x[2:].split('=', 1) for x in sys.argv[2:] if x.startswith('--') and '=' in x)
    if cmd == 'checks':
        return cmd_checks()
    if cmd == 'stars':
        global RV_MUTATE
        if o.get('mutate') not in (None, 'rv_shift'):
            raise SystemExit('mutate: rv_shift')
        RV_MUTATE = o.get('mutate') == 'rv_shift'
        for f in ([o['fam']] if 'fam' in o else ['c03', 'c04']):
            cmd_stars(f)
        return 0
    if cmd == 'claims':
        return cmd_claims(o.get('mutate'))
    if cmd == 'p4':
        return cmd_p4()
    if cmd == 'energy':
        return cmd_energy()
    if cmd == 'g':
        for f in ([o['fam']] if 'fam' in o else ['c03', 'c04']):
            cmd_g(f)
        return 0
    if cmd == 'k3':
        return cmd_k3(o.get('mutate'), o.get('out'), o.get('base', 'K2'))
    if cmd == 'ladder_keys':
        lad, e = ladder_keys(o['fam'])
        print(json.dumps(dict(ladder=lad, energy=e)))
        return 0
    if cmd == 'all':
        for f in ('checks', 'stars', 'claims', 'p4', 'energy', 'g'):
            sys.argv = [sys.argv[0], f]
            main()
        return 0
    raise SystemExit(__doc__)


if __name__ == '__main__':
    sys.exit(main())
