"""
#551's route 3 on needles planted at the two slowest l = 4 sigma_T of alpha_0 = 1.30, Re s 1e-10 and 1e-12, starts 0.5, 1, 2 and 5
widths away in eight directions (README of negative-mass-raw I562-rpi5, DP3).

  --mode=plant [--mutate=p3_registered|step1e-7|noise] [--smoke] --out=FILE
Exit 0 when every barred run recovers the plant, 1 when one does not (a mutated run must exit 1), 2 on a crash.
Needle, needle_secant, P3_K, P3_NOISE and the registered secant are #551's, imported unchanged through #560's loader.
"""
import cmath
import math
import sys
import time
import traceback

import ellscale556_lib as E
import ell2cand560_d6 as D6
import ellscale556_d6 as D556

REL = (0.5, 1.0, 2.0, 5.0)                                  # start offsets in needle widths
DIRS = tuple((nm, cmath.exp(1j * math.pi * k / 4)) for k, nm in enumerate(
    ('+Re', '+Re+Im', '+Im', '-Re+Im', '-Re', '-Re-Im', '-Im', '+Re-Im')))
RES = (1e-10, 1e-12)                                        # Re s of the planted zero
WIDTHS = D556.WIDTHS                                        # (5e-8, 4e-10, 1e-11), the widths of #556's DP2
STEPS = (1e-10, 1e-11, 1e-12)                               # route 3's registered second point, then #556's two fallbacks
MODES = ('130l4n3', '130l4n4')
SEEDS = 3
BAR_LAST = 1e-10
NOISE_MUT = 1e3                                             # `noise`: noise x 1e3
STEP_MUT = 1e-7                                             # `step1e-7`: the actual second point, the bar cells stay those of STEPS


def bar_of(w):
    return max(1e-12, 1e-4 * w)


def barred_cell(rel, nm, step, w):
    """PB1: 0.5 w in all eight directions; PB2: +-Re from 0.5, 1, 2 and 5 w; both with the second point within one width"""
    return bool(step <= w * (1 + 1e-9) and (rel == 0.5 or nm in ('+Re', '-Re')))


def run_one(C, p, w, step, start, seed, mut):
    noise = C.P3_NOISE * (NOISE_MUT if mut == 'noise' else 1.0)
    W = C.Needle(p, w, C.P3_K, noise, 5620 + seed)
    try:
        if mut == 'p3_registered':
            z, _ = C.SECANT_REG(W, start, nmax=40)
        else:
            z, _ = C.needle_secant(W, start, nmax=40, step=STEP_MUT if mut == 'step1e-7' else step)
        err = abs(z - p)
        last = abs(W.log[-1] - W.log[-2])
    except (ArithmeticError, ValueError, RuntimeError):
        z, err, last = complex('nan+nanj'), float('inf'), float('inf')
    return z, err, last, len(W.log), min(z.real for z in W.log)


def plant(a):
    mut = a.get('mutate')
    if mut not in (None, 'p3_registered', 'step1e-7', 'noise'):
        raise SystemExit(f'unknown mutation {mut}')
    smoke = 'smoke' in a
    CP, T, C = D6.load6('1.30')
    t0 = time.time()
    rows = []
    for mid in MODES[:1] if smoke else MODES:
        sig = E.MODE[mid]['sigma']
        for re in RES[:1] if smoke else RES:
            p = complex(re, sig)
            for w in WIDTHS[:1] if smoke else WIDTHS:
                for step in STEPS[:1] if smoke else STEPS:
                    for rel in REL[:1] if smoke else REL:
                        for nm, u in DIRS:
                            for seed in range(SEEDS):
                                z, err, last, n, minre = run_one(C, p, w, step, p + rel * w * u, seed, mut)
                                ok = bool(err <= bar_of(w) and last <= BAR_LAST)
                                rows.append(dict(id=mid, re=re, w=w, step=step, rel=rel, dir=nm, seed=seed, err=float(err), last=float(last),
                                                 bar=bar_of(w), barred=barred_cell(rel, nm, step, w), ok=ok, evals=n, min_re=float(minre),
                                                 re_pos=bool(z.real > 0), re_err=float(abs(z.real - re))))
    bar = [r for r in rows if r['barred']]
    pb1 = [r for r in bar if r['rel'] == 0.5]
    pb2 = [r for r in bar if r['dir'] in ('+Re', '-Re')]
    nb1, nb2 = sum(not r['ok'] for r in pb1), sum(not r['ok'] for r in pb2)
    for mid in sorted({r['id'] for r in rows}):
        for re in RES:
            for w in WIDTHS:
                for step in STEPS:
                    rs = [r for r in rows if r['id'] == mid and r['re'] == re and r['w'] == w and r['step'] == step]
                    if not rs:
                        continue
                    cells = ' | '.join('%gw %s' % (rel, ' '.join(
                        '%d' % sum(r['ok'] for r in rs if r['rel'] == rel and r['dir'] == nm) for nm, _ in DIRS)) for rel in REL)
                    print('DP3 %s Re s %.0e w %.0e step %.0e%s: %s' % (mid, re, w, step, ' (step > w, no bar)' if step > w * (1 + 1e-9) else '', cells), flush=True)
    print('DP3 columns per cell: successes of %d seeds in the order %s' % (SEEDS, ' '.join(nm for nm, _ in DIRS)), flush=True)
    print('DP3 PB1 (0.5 w, 8 directions, step <= w): %d of %d barred runs fail' % (nb1, len(pb1)), flush=True)
    print('DP3 PB2 (+-Re, 0.5 to 5 w, step <= w): %d of %d barred runs fail' % (nb2, len(pb2)), flush=True)
    for re in RES:
        rs = [r for r in rows if r['re'] == re and r['ok']]
        print('DP3 Re s %.0e: of %d recovered runs, %d have Re s > 0 and %d have |Re error| <= Re s / 2 (reported)' % (
            re, len(rs), sum(r['re_pos'] for r in rs), sum(r['re_err'] <= re / 2 for r in rs)), flush=True)
    ex = [r for r in rows if r['min_re'] < 0]
    print('DP3 runs with an iterate at Re s < 0 (reported): %d of %d; of the barred runs %d' % (len(ex), len(rows), sum(r['barred'] for r in ex)), flush=True)
    print('DP3 (mutation %s, smoke %s): %.1f s' % (mut, smoke, time.time() - t0), flush=True)
    nbad = sum(not r['ok'] for r in bar)
    return dict(mode='plant', mutate=mut, smoke=smoke, rows=rows, nbarred=len(bar), nbad=int(nbad), pb1_bad=int(nb1), pb1_n=len(pb1),
                pb2_bad=int(nb2), pb2_n=len(pb2), ok=bool(nbad == 0 and len(bar) > 0)), nbad == 0 and len(bar) > 0


def main():
    a = E.args()
    try:
        out, ok = plant(a)
    except SystemExit:
        raise
    except Exception:
        print(traceback.format_exc(), flush=True)
        sys.exit(2)
    if 'out' in a:
        E.dump(a['out'], out)
    print('ell4slow562_plant: %s (mutation %s)' % ('PASS' if ok else 'FAIL', a.get('mutate')), flush=True)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
