"""
#501's Newton solver at l = 2 on the four candidates (README of negative-mass-raw I560-rpi5).

  --mode=plant [--mutate=offp]                      IP: analytic matrix with a planted zero at each sigma_T
  --mode=cand --cand=L2a [--mutate=ell]             I1: starts S1 to S6 at (L, N) = (50, 451), the N rule at (60, 541)
  --mode=ctrl [--mutate=c_shift]                    IC: the three known l = 2 zeros, sets B_STAB2
Writes --out=FILE (json). Exit 0 when the check passes (candidate: FOUND), 1 when it fails (a mutated run must exit 1),
2 on a crash, 3 when a gate of the README is not met.
"""
import json
import os
import sys
import time
import traceback

import numpy as np

import ell2cand560_lib as L

CELLS = ((50.0, 451), (60.0, 541))
TOL = 1e-13               # Newton stops below this step
BAR_LAST = 1e-12          # converged: last |ds| within 30 iterations
MAXIT = 30
MOVE = 1e-4               # the `ell` mutation must move a zero farther than this (or lose it)
IC_AGREE = 1e-8           # the two IC starts agree to this
IC_KNOWN = 1e-7           # IC root within this of the stored value (eight digits)
IP_BAR = 1e-12
IP_D = (1e-10, 1e-8)
IP_SEEDS = (0, 1)
NH = 40                   # 7 NH = 280 unknowns


def import_ip():
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import indep_polar501 as ip
    return ip


_BG = {}


def make(star, Lc, N, mut=None):
    L.setenv(star)
    ip = import_ip()
    if star not in _BG:
        _BG[star] = ip.load_bg('t10')
    return ip.Problem(_BG[star], ell=2, N=N, L=Lc, rfar=2000.0, mutate=mut, drop=(3, 5, 1))


def run_start(P, s0):
    t0 = time.time()
    try:
        s, z, hist = P.solve(s0, tol=TOL, maxit=MAXIT, verbose=False)
        steps = [abs(hist[0] - s0)] + [abs(hist[i] - hist[i - 1]) for i in range(1, len(hist))]
        last = float(steps[-1])
        ok = bool(np.isfinite(s) and last <= BAR_LAST)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        s, last, hist, ok = complex('nan+nanj'), float('inf'), [], False
    return dict(s0=L.cx(s0), s=L.cx(s), last=last, its=len(hist), ok=ok, sec=time.time() - t0)


def plant(a):
    ip = import_ip()
    mut = a.get('mutate')
    if mut not in (None, 'offp'):
        raise SystemExit(f'unknown mutation {mut}')

    class Planted(ip.Problem):
        """M(s) = Q diag(1, ..., 1, g(s)) Q^H, g with a simple zero at p; solve() sees only nh, mut and assemble"""

        def __init__(self, p, seed):
            self.nh, self.mut, self.p = NH, None, p
            rng = np.random.default_rng(seed)
            n = 7 * NH
            self.Q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
            self.noise = np.random.default_rng(1000 + seed)

        def assemble(self, s):
            x = s - self.p
            g = 1e-3 * (x + 30 * x * x) + 1e-16 * (self.noise.normal() + 1j * self.noise.normal())
            d = np.ones(7 * NH, dtype=complex)
            d[-1] = g
            return (self.Q * d[None, :]) @ self.Q.conj().T

    rows, nbad = [], 0
    for cid, (star, spec, sig, wp) in L.CANDS.items():
        p = complex(wp, sig)
        pdecl = p + (1e-9 if mut == 'offp' else 0)
        for seed in IP_SEEDS:
            P = Planted(p, seed)
            for d in IP_D:
                for u, nm in ((1.0, '+Re'), (-1j, '-Im')):
                    s0 = p + d * u
                    s, z, hist = P.solve(s0, tol=TOL, maxit=MAXIT, verbose=False)
                    last = abs(hist[-1] - hist[-2]) if len(hist) > 1 else abs(hist[0] - s0)
                    err = abs(s - pdecl)
                    ok = bool(err <= IP_BAR and last <= BAR_LAST)
                    nbad += not ok
                    rows.append(dict(cand=cid, seed=seed, d=d, dir=nm, err=float(err), last=float(last), its=len(hist), ok=ok))
                    print('IP %s seed %d d %.0e %s err %.2e last %.1e its %d %s' % (cid, seed, d, nm, err, last, len(hist), 'ok' if ok else 'FAIL'),
                          flush=True)
    print('IP: %d of %d runs fail (mutation %s)' % (nbad, len(rows), mut), flush=True)
    return dict(mode='plant', mutate=mut, rows=rows, n=len(rows), nbad=nbad, ok=nbad == 0), nbad == 0


def gate_ic():
    try:
        d = json.load(open(os.path.join(L.RAW, 'runs', 'IC.json')))
    except FileNotFoundError as e:
        return None, f'missing {e.filename}'
    if not d.get('ok') or d.get('mutate'):
        return None, 'IC of record did not pass'
    return d['b_stab2'], 'B_STAB2 %.3e from IC' % d['b_stab2']


def cand(a):
    cid, mut = a['cand'], a.get('mutate')
    if mut not in (None, 'ell'):
        raise SystemExit(f'unknown mutation {mut}')
    star, spec, sig, wp = L.CANDS[cid]
    b_stab2, msg = gate_ic()
    print('IC gate:', msg, flush=True)
    if b_stab2 is None:
        sys.exit(3)
    r1 = L.load_r1(cid)
    w554 = abs(r1['eta'])
    t0 = time.time()
    out = dict(mode='cand', cand=cid, mutate=mut, star=star, sigma_T=sig, eta554=r1['eta'], box=L.box(cid), b_stab2=b_stab2, ends=[])
    P = make(star, *CELLS[0], mut)
    for name, s0 in L.starts(cid):
        e = run_start(P, s0)
        z = complex(*e['s'])
        e['start'] = name
        e['in_box'] = bool(e['ok'] and L.in_box(cid, z))
        out['ends'].append(e)
        print('I1 %s %s s0 %.4e %.12f -> s %.10e %.14f last %.1e its %d in_box %s (%.0fs)' % (
            cid, name, s0.real, s0.imag, z.real, z.imag, e['last'], e['its'], e['in_box'], e['sec']), flush=True)
    c = dict(starts=len(out['ends']), converged=0, in_box_bars=0, in_box_nobars=0, outside=0, not_converged=0)
    for e in out['ends']:
        if not e['ok']:
            c['not_converged'] += 1
            continue
        c['converged'] += 1
        c['in_box_bars' if e['in_box'] else 'outside'] += 1
    out['counts'] = c
    rec = [e for e in out['ends'] if e['in_box']]
    out['root'] = rec[0] if rec else None
    reasons, cls = [], 'NOT FOUND'
    if rec:
        z = complex(*rec[0]['s'])
        out['pbar'] = L.pbar(z.real)
        distinct = [e for e in rec if abs(complex(*e['s']) - z) > 1e-9]
        out['distinct_in_box'] = len(distinct)
        pbar_ok = abs(z.imag - sig) <= out['pbar']
        if not pbar_ok:
            reasons.append('Im s outside the P bar')
        if mut:
            cls = 'FOUND-CANDIDATE' if pbar_ok and z.real > 0 else 'NOT FOUND'
        else:
            e60 = run_start(make(star, *CELLS[1]), z)
            s60 = complex(*e60['s'])
            em = run_start(make(star, CELLS[0][0], CELLS[0][1], 'ell'), z)
            sm = complex(*em['s'])
            stab = abs(s60 - z) if e60['ok'] else float('inf')
            moved = (not em['ok']) or abs(sm - z) > MOVE
            vs = [complex(*e['s']) for e in rec] + ([s60] if e60['ok'] else [])
            res = [q.real for q in vs]
            sp554 = 0.0
            try:
                sp554 = float(json.load(open(L.r1_path(cid)))['rv']['eta_range'])
            except (KeyError, FileNotFoundError):
                reasons.append('no #554 variant range of record')
            out['n_rule'] = dict(e60=e60, stab=float(stab), b_stab2=b_stab2, ell=em, ell_moved=float(abs(sm - z)) if em['ok'] else None,
                                 moved=bool(moved))
            out['spread'] = float(max(abs(q - z) for q in vs))
            out['re_range'] = float(max(res) - min(res))
            beta = max(0.02 * w554, out['re_range'], sp554)
            out['b_eta'] = beta
            out['re_diff'] = float(abs(z.real - w554))
            out['sign_resolved'] = bool(out['re_range'] < z.real / 10 and z.real > 0)
            print('I1 %s N rule: (60,541) from the root ok %s |s60 - s50| %.2e (B_STAB2 %.2e); ell mutation moves %s (%s)' % (
                cid, e60['ok'], stab, b_stab2, 'yes' if moved else 'NO', '%.2e' % abs(sm - z) if em['ok'] else 'not converged'), flush=True)
            if not e60['ok'] or stab > b_stab2:
                reasons.append('N rule: root at (60, 541) %s' % ('not converged' if not e60['ok'] else 'moved %.2e > B_STAB2 %.2e' % (stab, b_stab2)))
            if not moved:
                reasons.append('N rule: the ell mutation does not move the root')
            if abs(z.real - w554) > beta:
                reasons.append('Re s %.4e differs from |eta_554| %.4e by more than B_ETA %.2e' % (z.real, w554, beta))
            if z.real <= 0:
                reasons.append('Re s not positive')
            cls = 'FOUND' if not reasons else 'FOUND-UNRESOLVED'
    out['class'], out['reasons'], out['sec'] = cls, reasons, time.time() - t0
    print('I1 %s: %s %s counts %s (mutation %s) %.0fs' % (cid, cls, '; '.join(reasons), c, mut, out['sec']), flush=True)
    return out, cls == ('FOUND-CANDIDATE' if mut else 'FOUND')


def ctrl(a):
    mut = a.get('mutate')
    if mut not in (None, 'c_shift'):
        raise SystemExit(f'unknown mutation {mut}')
    rows, ok, stabs = [], True, []
    for star, name, sg, re_k in L.KNOWN:
        ref = complex(re_k, sg) + (1e-6 if mut == 'c_shift' else 0)
        P50 = make(star, *CELLS[0])
        ends = [run_start(P50, ref + 1e-7), run_start(P50, ref - 1e-7j)]
        sA, sB = (complex(*e['s']) for e in ends)
        e60 = run_start(make(star, *CELLS[1]), sA)
        s60 = complex(*e60['s'])
        stab = abs(s60 - sA) if e60['ok'] else float('inf')
        stabs.append(stab)
        agree, dk = abs(sA - sB), max(abs(sA - ref), abs(sB - ref))
        good = bool(all(e['ok'] for e in ends) and e60['ok'] and agree <= IC_AGREE and dk <= IC_KNOWN)
        ok &= good
        rows.append(dict(star=star, name=name, ref=L.cx(ref), ends=ends, e60=e60, agree=float(agree), d_known=float(dk), stab=float(stab), ok=good))
        print('IC %s %s s %.10e %.12f agree %.1e |s - known| %.1e |s60 - s50| %.2e (%.0fs) %s' % (
            star, name, sA.real, sA.imag, agree, dk, stab, sum(e['sec'] for e in ends) + e60['sec'], 'ok' if good else 'FAIL'), flush=True)
    b_stab2 = 10 * max(stabs)
    print('IC: B_STAB2 = 10 x %.3e = %.3e' % (max(stabs), b_stab2), flush=True)
    return dict(mode='ctrl', mutate=mut, rows=rows, max_stab=float(max(stabs)), b_stab2=float(b_stab2), ok=bool(ok)), ok


def main():
    a = L.args()
    try:
        out, ok = {'plant': plant, 'cand': cand, 'ctrl': ctrl}[a['mode']](a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        L.dump(a['out'], out)
    print('ell2cand560_ip %s: %s (mutation %s)' % (a['mode'], 'PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
