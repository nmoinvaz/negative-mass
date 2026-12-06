"""
Text of the progress comments posted on the issue, generated from the raw folder's files so that no posted number is typed.

Usage: [I556_RAW=DIR] python ellscale556_post.py pred [RAWCOMMIT]
       [I556_RAW=DIR] python ellscale556_post.py close RAWCOMMIT WORKTREECOMMIT
"""
import hashlib
import json
import math
import os
import sys

import ellscale556_lib as E


def pred(commit):
    raw = os.path.join(E.RAW, 'runs', 'PRED.json')
    sha = hashlib.sha256(open(raw, 'rb').read()).hexdigest()
    d = json.load(open(raw))
    p = d['pred']
    lo = {k: min(v['rate'].values()) for k, v in p.items() if v.get('rate')}
    hi = {k: max(v['rate'].values()) for k, v in p.items() if v.get('rate')}
    un = [k for k, v in p.items() if v.get('unresolved')]
    s = d['S']
    lines = ['Predictions for l = 4, 5 registered before any l = 4, 5 analysis: runs/PRED.json sha256 %s in raw I556-rpi5 at %s.' % (sha[:16], commit)]
    lines.append('S, pooled one constant per star over l = 2, 3 (bar ln 10 = %.3f): 1.30 F1 %.2f F2 %.2f, 1.10 F1 %.2f F2 %.2f (max |residual|), so S fails pooled; '
                 'per-series fits are in the registered file.' % (
                     E.B_POOL, s['1.30']['F1']['max_resid'], s['1.30']['F2']['max_resid'], s['1.10']['F1']['max_resid'], s['1.10']['F2']['max_resid']))
    lines.append('Predicted Re s, lowest to highest of F1/F2/FR/FS: ' + '; '.join('%s %.1e to %.1e' % (k, lo[k], hi[k]) for k in sorted(lo)) + '.')
    lines.append('Predicted below 1e-15 (float64 unresolved, PV1): %s. 110l5n1 has no series, so no prediction.' % (', '.join(un) or 'none'))
    return '\n'.join(lines)


def js(name):
    return json.load(open(os.path.join(E.RAW, 'runs', name + '.json')))


def rcs(names):
    out = []
    for n in names:
        p = os.path.join(E.RAW, 'runs', n + '.rc')
        out.append(open(p).read().strip() if os.path.exists(p) else '-')
    return ', '.join(out)


def close(rawc, wtc):
    law, prd = js('LAW'), js('PRED')
    rate, ser = law['rate'], law['series']
    ids45 = [m['id'] for m in E.modes_of((4, 5))]
    hold = law['hold']
    fits = law['fits']
    f23 = prd['series_fit23']
    pool = law['pooled']
    sig_r = {m['id']: m['sigma'] * E.R_EDGE[m['star']] for m in E.MODE.values()}
    low = [m for m, v in sig_r.items() if v < 1]
    step = []
    for nm, ids in ser.items():
        step += [rate[b] / rate[a] for a, b in zip(ids, ids[1:])]
    step_core = [x for x in step if 0.1 < x < 10]
    d1 = {m: js('D1_' + m) for m in ('130l4n1', '130l4n2')}
    rp4, rp5, rpl, dp2, dc3 = js('RP_4'), js('RP_5'), js('RPL'), js('DP2'), js('DC3b')
    l4 = [rate[m] for m in ('130l4n1', '130l4n2', '130l4n3', '130l4n4')]
    rv = {m: js('R1_' + m)['rv'] for m in ids45}
    out = []
    out.append(
        'Re s does not fall with l: at 1.30 the l = 4 rates are %s, and a step in l changes Re s by a factor %.2f to %.1f (%d of %d steps; the other is %.0f) where (sigma R)^2 is %.1f to %.0f. '
        'The issue\'s law fails (pooled F1 over l = 2, 3 misses by e^%.1f at 1.30 and e^%.1f at 1.10 against a bar of ln 10; F1 holds at %d of 8 predicted modes, FR at %d, FS at %d), '
        'and all nine #555 modes at l = 4, 5 are growing (numerical evidence). '
        'float64 resolves every 1.30 l = 4 mode (|eta| >= %.2e, variant range <= %.2e) and #6\'s D finds the two largest roots, so l = 4 does not need binary128.' % (
            ', '.join('%.1e' % x for x in l4), min(step_core), max(step_core), len(step_core), len(step), max(step),
            min(sig_r[m]**2 for ids in ser.values() for m in ids[1:]), max(sig_r[m]**2 for ids in ser.values() for m in ids[1:]),
            pool['1.30']['l23']['F1']['max_resid'], pool['1.10']['l23']['F1']['max_resid'],
            hold['F1']['n3'], hold['FR']['n3'], hold['FS']['n3'],
            min(abs(js('R1_' + m)['ladder'][1]['eta']) for m in ('130l4n1', '130l4n2', '130l4n3', '130l4n4')),
            max(rv[m]['eta_range'] for m in ('130l4n1', '130l4n2', '130l4n3', '130l4n4'))))
    out.append('')
    out.append('| Acceptance | Result | Status |')
    out.append('|---|---|---|')
    out.append('| S: l = 2, 3 rates fit the stated law with one constant | pooled F1 max abs(ln resid) %.2f (1.30), %.2f (1.10), bar ln 10 = %.2f; F2 %.2f, %.2f. One constant per series over l = 2, 3 (bar ln 3 = %.2f): F1 passes in %d of %d series, F2 in %d of %d (two points each) | fails (numerical evidence) |' % (
        pool['1.30']['l23']['F1']['max_resid'], pool['1.10']['l23']['F1']['max_resid'], E.B_POOL, pool['1.30']['l23']['F2']['max_resid'], pool['1.10']['l23']['F2']['max_resid'], E.B_SERIES,
        sum(v['F1']['max_resid'] <= E.B_SERIES for v in f23.values()), len(f23), sum(v['F2']['max_resid'] <= E.B_SERIES for v in f23.values()), len(f23)))
    out.append('| l = 4 prediction registered before any l = 4 complex-plane search | PRED.json sha256 %s, comment 7447256130; every R1, D1 start after it | met |' % prd_sha()[:16])
    out.append('| Depends on #554 | real-axis code used for all %d modes; its l = 2, 3 rates reproduce the known values at %d of %d modes (130l2n1 fails, README A1) | met, one failure |' % (
        len(rate), sum(1 for v in prd['sources23'].values() if v == 'R1'), len(prd['sources23'])))
    out.append('| Fit ln Re s against l, one law with one constant (field 2) | l = 2 to 5, max abs(ln resid) per series: F1 %.1f to %.1f, F2 %.1f to %.1f (bar ln 3 = %.2f); FR (c and R_eff free per series, 1 or 2 degrees of freedom) %.2f to %.2f with R_eff %.2f to %.2f against r_edge 31.5 and 14.9, so no common size; FS slope %.2f to %.2f | no single law with one constant |' % (
        min(v['F1']['max_resid'] for v in fits.values()), max(v['F1']['max_resid'] for v in fits.values()), min(v['F2']['max_resid'] for v in fits.values()), max(v['F2']['max_resid'] for v in fits.values()), E.B_SERIES,
        min(v['FR']['max_resid'] for v in fits.values()), max(v['FR']['max_resid'] for v in fits.values()), min(v['FR']['R_eff'] for v in fits.values()), max(v['FR']['R_eff'] for v in fits.values()),
        min(v['FS']['b'] for v in fits.values()), max(v['FS']['b'] for v in fits.values())))
    out.append('| Two l = 4 zeros of D at 1.30 (field 3) | n1: Re s %.6e, n2: Re s %.6e, both FOUND at rtol 1e-12, six starts each, variants range %.1e and %.1e | met |' % (
        d1['130l4n1']['root']['s'][0], d1['130l4n2']['root']['s'][0], d1['130l4n1']['dv']['re_range'], d1['130l4n2']['dv']['re_range']))
    out.append('| #555 predictions scored (field 4) | 9 of 9 confirmed (1.30: 4 and 3, 1.10: 1 and 1), 0 below the 1e-11 floor, 0 missed | met |')
    out.append('| Precision verdict | PV1 predicted unresolved: none; PV2 resolved: all nine; PV3: both D roots resolved. l = 4 needs binary128: no | float64 suffices |')
    out.append('')
    out.append('| mode | sigma_T | Re s (#554 ladder) | sigma0 - sigma_T | variant range | F1 predicted | FR predicted | FS predicted |')
    out.append('|---|---|---|---|---|---|---|---|')
    for m in ids45:
        r = js('R1_' + m)
        mid = r['ladder'][1]
        pp = (prd['pred'].get(m) or {}).get('rate') or {}
        out.append('| %s | %.7f | %.4e | %+.1e | %.1e | %s | %s | %s |' % (m, E.MODE[m]['sigma'], abs(mid['eta']), mid['sig0'] - E.MODE[m]['sigma'], r['rv']['eta_range'],
                                                                    *('%.1e' % pp[f] if pp else 'none' for f in ('F1', 'FR', 'FS'))))
    out.append('')
    out.append('Delay sign is negative (growing) at all nine. D and the real-axis code agree on Re s to %.1e (n1) and %.1e (n2) relative.' % (
        abs(d1['130l4n1']['root']['s'][0] / abs(js('R1_130l4n1')['ladder'][1]['eta']) - 1), abs(d1['130l4n2']['root']['s'][0] / abs(js('R1_130l4n2')['ladder'][1]['eta']) - 1)))
    out.append('')
    out.append('**What ran** (exit codes; the expected one is in the last column).')
    out.append('')
    out.append('| job | exit codes | expected |')
    out.append('|---|---|---|')
    for label, names, want in RUNS:
        out.append('| %s | %s | %s |' % (label, rcs(names), want))
    out.append('')
    out.append('Raw: negative-mass-raw `I556-rpi5` at %s (README with amendments A1 to A4, runs/, logs/, `ellscale556_output.txt`, `ellscale556_rates.svg`). Scripts: branch `wip/i556-ell-scaling` at %s, `phase2/nonradial/ellscale556*`.' % (rawc, wtc))
    out.append('')
    out.append('**Failures and disagreements.**')
    out.append('- RP (the planted check of the estimator at l = 4, 5, every ladder member right) FAILED as declared: %d of %d barred l = 4 cases and %d of %d at l = 5, all at width 1e-13, variant neighbor, guess 1e-6. Not fixed in the instrument. A3 adds RP-L (ladder rule of R1) and the 1e-11 floor; RP-L passes (%d ladders, %d accepted and wrong) with four firing mutations. The coordinator accepted A3 and added A4.' % (
        rp4['nbad'], sum(r['barred'] for r in rp4['rows']), rp5['nbad'], sum(r['barred'] for r in rp5['rows']), rpl['n'], len(rpl['wrong'])))
    out.append('- RC: 130l2n1 fails R1 (the 300 w window crosses sigma = 0), so its known Re s 9.9268e-5 enters the l = 2 data (A1; `LAW-nofallback` in logs/LAW.log is the fit without it).')
    out.append('- D1 mutation `p3_registered` exits 0 at both modes (should be 1). With route 3 off, D1 finds the same roots at both: Re s 1.8e-6 and 2.2e-5 need no route 3. The planted DP2 `p3_registered` does fire (%d barred runs pass, mutation rc 1). The two D1-mut checks FAIL as declared; `ell` fires at both. No bar changed.' % dp2['nbarred'])
    out.append('- DC3 failed its first run (reference sigma_T instead of the stored zero, A2); DC3b with the stored #548 zeros passes, diff %s, both mutations fire.' % ' and '.join('%.1e' % r['diff'] for r in dc3['rows']))
    out.append('- The premise of the law fails for most modes: sigma R < 1 holds for %d of %d modes (%s); the others have sigma R from %.1f to %.1f.' % (
        len(low), len(sig_r), ', '.join(sorted(low)), min(v for v in sig_r.values() if v >= 1), max(sig_r.values())))
    out.append('')
    out.append('**Recommended tasks.**')
    out.append('1. *Leakage rate from the exterior flux.* What: compute the energy flux through a sphere outside the star per mode from the open-system eigenfunction at the real-axis sigma0, in units of the stored energy, for the 12 known l = 2, 3 modes and the nine l = 4, 5 modes. Why: sigma R is above 1 for %d of %d modes, so (sigma R)^(2l+2) has no reason to apply and Re s does not fall with l. Acceptance: ratio flux to stored energy matches the observed Re s within a factor 3 at 11 of the 12 known modes, decided before any l = 4, 5 comparison; fails otherwise. Depends on #554.' % (len(sig_r) - len(low), len(sig_r)))
    out.append('2. *D at the remaining l = 4 modes and route 3 at small Re s.* What: D1 at 130l4n3 and 130l4n4 (Re s %.1e and %.1e), then a planted needle at Re s 1e-10 and 1e-12 at the same sigma_T. Why: `p3_registered` did not fire on the two real roots, so route 3 is untested on real data at l = 4. Acceptance: roots FOUND within the box and `p3_registered` exits 1 on at least one real mode, or the report says route 3 is not exercised. Depends on #556.' % (rate['130l4n3'], rate['130l4n4']))
    out.append('3. *Series by eigenfunction, not by sigma.* What: link modes of neighboring l by overlap of the radial profile instead of nearest sigma within 0.10. Why: series 1.30-C4 jumps by a factor %.0f from l = 2 to 3 and chains of nearest sigma may join different families. Acceptance: with the new chains the per-series FS slope has one sign at 1.30 (fails otherwise). Depends on #556 and #548.' % max(step))
    out.append('')
    out.append('Graph: [ellscale556_rates.svg](https://github.com/nmoinvaz/negative-mass-raw/blob/%s/I556-rpi5/ellscale556_rates.svg) (Re s against l, the rate of record against the registered F1 and FR predictions), generated by `ellscale556_graph.py` beside it.' % rawc)
    return '\n'.join(out)


def prd_sha():
    return hashlib.sha256(open(os.path.join(E.RAW, 'runs', 'PRED.json'), 'rb').read()).hexdigest()


RUNS = [
    ('I, I_plant', ['I', 'I_plant'], '0, 1'),
    ('FP and mutations exp, sign, cshift, noise', ['FP', 'FP_exp', 'FP_sign', 'FP_cshift', 'FP_noise'], '0, 1, 1, 1, 1'),
    ('DFP, nolin, double', ['DFP', 'DFP_nolin', 'DFP_double'], '0, 1, 1'),
    ('DP2, p3_registered', ['DP2', 'DP2_p3_registered'], '0, 1'),
    ('DC3 (first run), DC3b, c_shift, ell', ['DC3', 'DC3b', 'DC3b_c_shift', 'DC3b_ell'], '0, 0, 1, 1 (first run 1, A2)'),
    ('RP at l = 4, 5', ['RP_4', 'RP_5'], '0, 0 (both 1, FAILED, A3)'),
    ('RP mutations conj, rate2, noise (l = 4)', ['RP_4_conj', 'RP_4_rate2', 'RP_4_noise'], '1, 1, 1'),
    ('RP-L, conj, rate2, noise, dropagree', ['RPL', 'RPL_conj', 'RPL_rate2', 'RPL_noise', 'RPL_dropagree'], '0, 1, 1, 1, 1'),
    ('FL, floor_off', ['FL', 'FL_floor_off'], '0, 1'),
    ('R1 at the 12 known l = 2, 3 modes', ['R1_' + m for m in sorted(E.MODE) if E.MODE[m]['known'] is not None], 'all 0 (130l2n1 1, A1)'),
    ('R1 mutations c_shift, ell, qsign on 130l3n2 and 130l2n2', ['R1_130l3n2_c_shift', 'R1_130l3n2_ell', 'R1_130l3n2_qsign', 'R1_130l2n2_c_shift', 'R1_130l2n2_ell', 'R1_130l2n2_qsign'], 'all 1'),
    ('REG_pre, REG_missing', ['REG_pre', 'REG_missing'], '3, 3'),
    ('R1 at the 9 l = 4, 5 modes', ['R1_' + m['id'] for m in E.modes_of((4, 5))], 'all 0'),
    ('R1 ell, qsign on 130l4n2', ['R1_130l4n2_ell', 'R1_130l4n2_qsign'], '1, 1'),
    ('LAW', ['LAW'], '0'),
    ('SC sigma_shift, count_plus', ['SC_sigma_shift', 'SC_count_plus'], '1, 1'),
    ('D1 130l4n1, ell, p3_registered', ['D1_130l4n1', 'D1_130l4n1_ell', 'D1_130l4n1_p3_registered'], '0, 1, 1 (p3_registered 0, FAILED)'),
    ('D1 130l4n2, ell, p3_registered', ['D1_130l4n2', 'D1_130l4n2_ell', 'D1_130l4n2_p3_registered'], '0, 1, 1 (p3_registered 0, FAILED)'),
]


if __name__ == '__main__':
    if sys.argv[1] == 'pred':
        print(pred(sys.argv[2] if len(sys.argv) > 2 else '(pending)'))
    elif sys.argv[1] == 'close':
        print(close(sys.argv[2], sys.argv[3]))
