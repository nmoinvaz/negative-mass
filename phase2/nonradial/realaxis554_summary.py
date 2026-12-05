"""Bars and outcomes of #554 from the per-resonance runs of realaxis554_run.py (raw folder runs/res_*.json).

  W [--mutate=M]      the four resonances at alpha_0 = 1.30 against the stored zeros; exit 1 when a bar fails; with --mutate=M the c04 run of M
  T FAMILY            FAMILY = c03 or up: classification O1..O4 for the default run and for every numerical variant found; exit 0
Run from this directory: realaxis554_summary.py W | W --mutate=qsign | T c03 | T up   [--runs=DIR] [--out=FILE]
Spread = half the range over the fit choices of E1.3 (not a confidence interval, not an enclosure); `variant spread` = half the range of eta over the
numerical variants of realaxis554_check.py, a separate and larger error estimate.
"""
import glob
import json
import os
import re
import sys

import numpy as np

import realaxis554_est as est

RUNS = os.path.expanduser('~/Source/negative-mass-raw/I554-rpi5/runs')
STORED = {'c01': (4.180437873229e-05, 0.03969344326172001), 'c02': (1.360887385538182e-06, 0.2587111369168),
          'c03': (3.0538728229786955e-08, 0.3877696002731), 'c04': (2.4244694346732e-09, 0.5126371315002534)}
ALPHAS = {'c03': ('1.1750', '1.1781', '1.1812', '1.1875'), 'up': ('1.0875', '1.0750', '1.0688')}
PHI_JUMP = 1.5


def load(name):
    f = '%s/res_%s.json' % (RUNS, name)
    return json.load(open(f)) if os.path.exists(f) else None


def w_row(label, d):
    st = STORED[label]
    row = dict(label=label, stored_re_s=st[0], stored_im_s=st[1])
    if d is None or 'res' not in d:
        row.update(ok=False, why='no result: ' + (d.get('error', 'missing') if d else 'missing'))
        return row
    r = d['res']
    err = abs(-r['eta'] - st[0])
    tol = max(0.02 * st[0], 3 * r['spread'])
    row.update(neg_eta=-r['eta'], spread=r['spread'], err=err, tol=tol, rel=(-r['eta']) / st[0] - 1, sig0=r['sig0'], dsig=r['sig0'] - st[1],
               tau_sign=r['delay']['sign'], tau_valid=r['delay']['valid'], tau_pole=r['delay']['pole'], thr=d['one_minus_omega'],
               below=d['below_threshold'])
    row['ok'] = bool(r['eta'] < 0 and r['delay']['sign'] < 0 and r['delay']['valid'] and err <= tol and d['below_threshold'])
    return row


def cmd_w(mut, out):
    rows = []
    labels = ['c04'] if mut else list(STORED)
    for lab in labels:
        name = 'W_a1.3000_%s' % lab + ('__m_%s' % mut if mut else '')
        rows.append(w_row(lab, load(name)))
    print('| zero | stored Re s | -eta est | spread | rel diff | bar | sigma0 - Im s | delay sign | below 1-omega | |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for r in rows:
        if 'neg_eta' not in r:
            print('| %s | %.4e | %s | | | | | | | FAIL |' % (r['label'], r['stored_re_s'], r['why']))
            continue
        print('| %s | %.6e | %.6e | %.1e | %+.2e | %.1e | %+.1e | %+d | %s (%.4f) | %s |' % (
            r['label'], r['stored_re_s'], r['neg_eta'], r['spread'], r['rel'], r['tol'], r['dsig'], r['tau_sign'], r['below'], r['thr'],
            'ok' if r['ok'] else 'FAIL'))
    ok = all(r['ok'] for r in rows)
    if out:
        json.dump(dict(mutation=mut, rows=rows, ok=bool(ok)), open(out, 'w'), indent=1, default=float)
    print('W', 'PASS' if ok else 'FAIL', 'mutation=%s' % mut)
    if mut:
        print('MUTATION', mut, 'FIRED' if not ok else 'MISSED')
    return 0 if ok else 1


def member(d):
    r = dict(d['res'])
    r['R'] = [complex(*z) for z in r['R']]
    return r


def classify(fam, suffix):
    members, miss = [], []
    for a in ALPHAS[fam]:
        d = load('T_a%s_%s%s' % (a, fam, suffix))
        if d is None or 'res' not in d:
            miss.append(a)
        else:
            members.append((a, d, member(d)))
    if miss:
        return dict(outcome='O4 UNDECIDED (missing %s)' % ','.join(miss), refs={}, members=[]), None
    ms = [m for _, _, m in members]
    ph = np.unwrap([m['phi0'] for m in ms])
    ambiguous = bool(np.any(np.abs(np.diff(ph)) > PHI_JUMP))
    refs, g_ref0 = {}, None
    for ref in range(5):
        for m in ms:
            m['ref'] = ref
        o, rows, k = est.classify_family(ms)
        refs[ref] = dict(outcome=o, k=k, g=[r['g'] for r in rows], im_over=[r['im_over'] for r in rows])
    outs = {v['outcome'] for v in refs.values()}
    # relative sign of g along the family must agree for all references
    sg = [np.sign(np.array(v['g'])) * np.sign(v['g'][0]) for v in refs.values()]
    sign_agree = all(np.array_equal(sg[0], s) for s in sg)
    outcome = refs[0]['outcome']
    if len(outs) > 1 or not sign_agree:
        outcome = 'O4 UNDECIDED (references disagree)'
    if ambiguous:
        outcome = 'O4 UNDECIDED (phi ambiguous)'
    g = np.array(refs[0]['g'])
    eta = np.array([m['eta'] for m in ms])
    ratio = eta / g ** 2
    rows = []
    for (a, d, m), gg, ir in zip(members, g, refs[0]['im_over']):
        rows.append(dict(alpha=a, eta=m['eta'], spread=m['spread'], eta_lo=m['eta_lo'], eta_hi=m['eta_hi'], sig0=m['sig0'], one_minus_omega=d['one_minus_omega'],
                         below=d['below_threshold'], tau_sign=m['delay']['sign'], tau_valid=m['delay']['valid'], tau_pole=m['delay']['pole'],
                         phi0=m['phi0'], g=float(gg), im_over=float(ir), eta_over_g2=float(m['eta'] / gg ** 2)))
    return dict(outcome=outcome, refs=refs, members=rows, phi_jump_max=float(np.max(np.abs(np.diff(ph)))) if len(ph) > 1 else 0.0, ambiguous=ambiguous,
                sign_agree=bool(sign_agree), ratio_spread=float(0.5 * (ratio.max() - ratio.min()) / abs(np.median(ratio)))), ms


def cmd_t(fam, out):
    names = sorted({re.sub(r'^T_a[0-9.]+_%s' % fam, '', os.path.basename(f)[4:-5]) for f in glob.glob('%s/res_T_a*_%s*.json' % (RUNS, fam))})
    res = {}
    for suf in names:
        c, _ = classify(fam, suf)
        res[suf or 'default'] = c
    base = res.get('default')
    if base and base['members']:
        print('| star | eta est | spread | fit range | sigma0 | 1-omega | delay sign | delay pole part | phi0 | g | Im/|R| | eta/g^2 |')
        print('|---|---|---|---|---|---|---|---|---|---|---|---|')
        for r in base['members']:
            print('| %s | %.4e | %.1e | [%.3e, %.3e] | %.9f | %.4f | %+d (%s) | %.3e | %+.3f | %+.4e | %.1e | %.3e |' % (
                r['alpha'], r['eta'], r['spread'], r['eta_lo'], r['eta_hi'], r['sig0'], r['one_minus_omega'], r['tau_sign'], 'valid' if r['tau_valid'] else 'INVALID',
                r['tau_pole'], r['phi0'], r['g'], r['im_over'], r['eta_over_g2']))
        print('references 0..4 outcomes:', [v['outcome'] for v in base['refs'].values()], 'sign agree', base['sign_agree'],
              'max phi jump %.3f' % base['phi_jump_max'], 'eta/g^2 half-range / median %.3f' % base['ratio_spread'])
    print('\n| variant | outcome | g signs (ref 0) | eta per star |')
    print('|---|---|---|---|')
    for suf, c in res.items():
        g = c['refs'].get(0, {}).get('g', [])
        print('| %s | %s | %s | %s |' % (suf, c['outcome'], ''.join('+' if x > 0 else '-' for x in g), ' '.join('%.3e' % m['eta'] for m in c['members'])))
    # numerical spread of eta per star over the variants
    num = {}
    if base and base['members']:
        for i, r in enumerate(base['members']):
            es = [c['members'][i]['eta'] for c in res.values() if c['members']]
            num[r['alpha']] = dict(n=len(es), eta=r['eta'], variant_spread=float(0.5 * (max(es) - min(es))))
        print('\nvariant spread of eta per star:', {k: '%.2e (n %d)' % (v['variant_spread'], v['n']) for k, v in num.items()})
    if out:
        json.dump(dict(family=fam, results=res, variant_spread=num), open(out, 'w'), indent=1, default=float)
    outs = {k: v['outcome'] for k, v in res.items()}
    print('T %s default %s; variants %s' % (fam, outs.get('default'), sorted(set(outs.values()))))
    return 0 if base and base['members'] else 1


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opt = dict(a[2:].split('=', 1) for a in sys.argv[1:] if a.startswith('--') and '=' in a)
    global RUNS
    RUNS = opt.get('runs', RUNS)
    if args[0] == 'W':
        sys.exit(cmd_w(opt.get('mutate'), opt.get('out')))
    sys.exit(cmd_t(args[1], opt.get('out')))


if __name__ == '__main__':
    main()
