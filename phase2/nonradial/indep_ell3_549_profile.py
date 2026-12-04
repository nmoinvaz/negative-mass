"""
#549 work item 2: the |D| profile of #6's determinant along Re s and Im s through c04, in four stages, and the finder that decides
"a minimum at least 100 times below its surroundings" or "none", with its planted controls.

Stages (21 points per line, k = -10..10, the centre shared by the two lines; every stage on both lines):
  W  centre c04            h = 4e-8   (#548's scan grid was 4e-7)
  N  centre c04            h = 2e-10
  F  centre pick(N)        h = 1e-11  pick(X) = zfit(X), the zero of the complex-linear fit D = a + b (s - c) to all points of stage X, when it
                                      lies within K h sqrt(2) of the stage's centre, else the stage's smallest-|D| point
  G  centre pick(F)        h = 1e-12
S (the surroundings) = median |D| over the stage-W points other than the centre.  Found <=> min |D| over stages N, F, G <= RATIO * S
(RATIO = 0.01, the issue's 100 times).  The window of a stage is ordered so a minimum at k = +-10 of N is flagged `edge`.

  python indep_ell3_549_profile.py pts --dir D --stage W|N|F|G      write D/pts_<stage>.txt (F, G read D/N.jsonl, D/F.jsonl)
  python indep_ell3_549_profile.py analyze --dir D                    read D/{W,N,F,G}.jsonl, print PROFILE549 lines, RESULT
  python indep_ell3_549_profile.py planted [--mutate shift|inject]    planted needle and planted no-root (exit 1 if one fails)
"""
import argparse, json, os, sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
C04 = complex(2.424469434673e-09, 5.126371315003e-01)     # #548's start (#501's cluster mean), the one place this value lives is lib
STAGES = {'W': 4e-8, 'N': 2e-10, 'F': 1e-11, 'G': 1e-12}
K = 10
RATIO = 0.01
# planted-truth criteria, written in the raw README before any run of record
PL_A = 3e-3                                   # the plateau of #548's scan at c04 (2.4e-3 to 3.2e-3)
PL_Z = C04 + complex(2.0e-10, -4.0e-10)       # planted zero, off both axes
PL_Q = PL_Z + complex(0.8e-8, 0.6e-8)         # planted pole, |z - q| = 1e-8
PL_NOISE = (3e-10, 3e-8)                      # (sigma_re, sigma_im), 3 times the floor measured at c03 with rtol 1e-10
PL_POS = 1e-11                                # planted zero recovered by zfit(G) to this
PL_SEEDS = 5


def line_pts(c, h):
    pts = [c]
    for k in range(1, K + 1):
        pts += [c + k * h, c - k * h, c + 1j * k * h, c - 1j * k * h]
    return pts


def zfit(sc, ss, DD):
    sc, ss, DD = complex(sc), np.asarray(ss, complex), np.asarray(DD, complex)
    A = np.stack([np.ones(len(ss), complex), ss - sc], 1)
    (a, b), *_ = np.linalg.lstsq(A, DD, rcond=None)
    return sc - a / b, b


def pick(sc, s, D, h):
    """next centre: the linear fit's zero when it lies inside the window it was fitted on (K h sqrt 2 from the centre), else the stage's
    smallest-|D| point; no extrapolation beyond the sampled window"""
    z = zfit(sc, s, D)[0]
    return z if abs(z - sc) <= K * h * np.sqrt(2) else s[int(np.argmin(np.abs(D)))]


def load(dirn, st):
    f = os.path.join(dirn, f'{st}.jsonl')
    if not os.path.exists(f):
        return None
    rs = [json.loads(l) for l in open(f)]
    return np.array([complex(*r['s']) for r in rs]), np.array([complex(*r['D']) for r in rs])


def centres(dirn):
    c = {'W': C04, 'N': C04}
    for st, prev, cp in (('F', 'N', 'N'), ('G', 'F', 'F')):
        d = load(dirn, prev)
        if d is not None and len(d[0]) >= 4 * K + 1:
            c[st] = pick(c[cp], *d, STAGES[cp])
    return c


def analyze(data, c, verbose=True, label=''):
    """data: {stage: (s, D)}; returns dict(found, ratio, S, zG, minstage, edge)"""
    sW, DW = data['W']
    S = float(np.median(np.abs(DW)[np.abs(sW - c['W']) > 0]))
    best = None
    for st in 'WNFG':
        if st not in data:
            continue
        s, D = data[st]
        i = int(np.argmin(np.abs(D)))
        t = s - c[st]
        h = STAGES[st]
        line = 're' if abs(t[i].imag) < 0.5 * h and abs(t[i].real) > 0 else 'im' if abs(t[i].real) < 0.5 * h and abs(t[i].imag) > 0 else 'centre'
        edge = bool(abs(t[i]) >= K * h * (1 - 1e-9))
        if verbose:
            print(f"PROFILE549 {label}stage {st} h {h:g} n {len(s)}: min |D| {abs(D[i]):.3e} at offset {t[i].real:+.2e}{t[i].imag:+.2e}i ({line}, edge {edge}), "
                  f"min/S {abs(D[i]) / S:.2e}, median |D| {np.median(np.abs(D)):.3e}")
        if st != 'W' and (best is None or abs(D[i]) < best[0]):
            best = (float(abs(D[i])), st, edge)
    out = dict(S=S, ratio=best[0] / S if best else None, minstage=best[1] if best else None, edge=best[2] if best else None)
    out['found'] = bool(best is not None and best[0] <= RATIO * S)
    out['zG'] = zfit(c['G'], *data['G'])[0] if 'G' in data and 'G' in c else None
    return out


def synthetic(Dfun, seed):
    rng = np.random.default_rng(seed)
    data, c = {}, {'W': C04, 'N': C04}
    for st in 'WNFG':
        if st == 'F':
            c['F'] = pick(c['N'], *data['N'], STAGES['N'])
        if st == 'G':
            c['G'] = pick(c['F'], *data['F'], STAGES['F'])
        s = np.array(line_pts(c[st], STAGES[st]))
        D = Dfun(s) + rng.normal(size=len(s)) * PL_NOISE[0] + 1j * rng.normal(size=len(s)) * PL_NOISE[1]
        data[st] = (s, D)
    return data, c


def needle(z, q, A=PL_A):
    return lambda s: A * (s - z) / (s - q)


def run_planted(mut):
    ok = True
    z = PL_Z + (1e-6 if mut == 'shift' else 0.0)      # shift: the planted zero is outside every window
    res = []
    for sd in range(PL_SEEDS):
        data, c = synthetic(needle(z, z + (PL_Q - PL_Z)), sd)
        res.append(analyze(data, c, verbose=False))
    nf = sum(r['found'] for r in res)
    err = [abs(r['zG'] - PL_Z) for r in res]
    c1 = nf == PL_SEEDS and max(err) <= PL_POS
    print(f"PLANT549 needle (zero at c04 {PL_Z - C04:+.1e}, |z - q| 1e-8, A {PL_A:g}, noise {PL_NOISE}), {PL_SEEDS} seeds: found {nf}/{PL_SEEDS}, "
          f"max |zfit(G) - planted| {max(err):.2e} (bar {PL_POS:g}), max min/S {max(r['ratio'] for r in res):.2e}: {'PASS' if c1 else 'FAIL'}")
    # no root: the same needle 1e-6 away (outside every window, |z - c04| > the W window), and a plateau; with `inject`, a zero in the N window
    zz = (C04 + 3e-10j) if mut == 'inject' else PL_Z + 1e-6
    res2 = []
    for sd in range(PL_SEEDS):
        data, c = synthetic(needle(zz, zz + (PL_Q - PL_Z)), 100 + sd)
        res2.append(analyze(data, c, verbose=False))
    nf2 = sum(r['found'] for r in res2)
    data, c = synthetic(lambda s: PL_A * np.exp(0.7j) * np.ones_like(s), 200)
    r3 = analyze(data, c, verbose=False)
    c2 = nf2 == 0 and not r3['found']
    print(f"PLANT549 no root (zero at {zz - C04:+.1e}), {PL_SEEDS} seeds, and a plateau: found {nf2}/{PL_SEEDS} and {int(r3['found'])}, "
          f"min min/S {min(r['ratio'] for r in res2):.2e} (bar > {RATIO:g}): {'PASS' if c2 else 'FAIL'}")
    return c1 and c2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=('pts', 'analyze', 'planted'))
    ap.add_argument('--dir')
    ap.add_argument('--stage', choices=tuple('WNFG'))
    ap.add_argument('--mutate', choices=('shift', 'inject'))
    a = ap.parse_args()
    if a.cmd == 'planted':
        ok = run_planted(a.mutate)
        print(f"RESULT profile finder planted controls: {'PASS' if ok else 'FAIL'} (mutation {a.mutate})")
        sys.exit(0 if ok else 1)
    c = centres(a.dir)
    if a.cmd == 'pts':
        if a.stage not in c:
            sys.exit(f'stage {a.stage} needs the previous stage in {a.dir}')
        with open(os.path.join(a.dir, f'pts_{a.stage}.txt'), 'w') as f:
            cs = complex(c[a.stage])
            f.write(f'# stage {a.stage} centre {cs!r} h {STAGES[a.stage]:g}\n')
            for s in line_pts(cs, STAGES[a.stage]):
                f.write(f'{float(s.real)!r} {float(s.imag)!r}\n')
        json.dump({k: [v.real, v.imag] for k, v in c.items()}, open(os.path.join(a.dir, 'centres.json'), 'w'))
        print(f"stage {a.stage}: centre {c[a.stage]!r}, {4 * K + 1} points")
        return
    data = {st: d for st in 'WNFG' if (d := load(a.dir, st)) is not None}
    r = analyze(data, c)
    print(f"PROFILE549 S (median |D| of stage W, centre excluded) {r['S']:.3e}; smallest |D| over N, F, G {r['ratio'] * r['S']:.3e} in stage {r['minstage']} "
          f"= {r['ratio']:.2e} S (bar {RATIO:g}); zfit(G) = {r['zG']!r}" if r['ratio'] is not None else 'PROFILE549 no stage beyond W')
    json.dump(dict(found=r['found'], ratio=r['ratio'], S=r['S'], minstage=r['minstage'], zG=[r['zG'].real, r['zG'].imag] if r['zG'] is not None else None),
              open(os.path.join(a.dir, 'result.json'), 'w'))
    print(f"RESULT profile c04: {'minimum found' if r['found'] else 'none'}")


if __name__ == '__main__':
    main()
