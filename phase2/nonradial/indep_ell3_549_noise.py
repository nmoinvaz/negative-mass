"""
#549 work item 1: the noise floor of #6's |D| on a segment of s, and the planted control of the estimator.

Estimator. On a segment s_k = c + k h (k = -K..K, h = 1e-14 along Im s, short enough that D is a holomorphic line a + b (s - c)
to far below the floor), fit complex a, b to D_k by least squares (4 real unknowns, 2n real data) and take
    sigma_re, sigma_im = sqrt(SSR_component / (n - 2)),   floor = sqrt(sigma_re^2 + sigma_im^2)  (rms of |residual| over dof)
The floor is what a single evaluation of |D| at a root scatters by; #512's |D| bar is 1e-8.
`--mutate nolin` drops the slope term of the fit (a constant): the planted zero-noise control must then fail.
`--mutate double` hands the estimator twice the planted noise and compares with the nominal one: the noisy control must then fail.

Modes:
  --jsonl F [--rtol R] [--variant V]   estimate on the records of F (default v:base, ell 3) at that rtol
  --planted                             the planted controls (exit 1 if one fails)
  --pts F [--centre RE,IM]              write the segment of record to F: centre + 1j H (k + 1/2), k = -10..10 (21 points, half a step
                                        off the dev points of the design runs, which are therefore not reused); default centre C03
  --n1                                  with --jsonl: also the slope check N1 against #548's stored c03 evals (only meaningful at c03)
"""
import argparse, json, os, sys

import numpy as np

H = 1e-14
BAR_D = 1e-8          # #512's |D| bar (compact_polar_track502.BAR_D)
# planted-truth criteria, written in the raw README before any run of record
PL_SLOPE = -1.57e5    # #548's D' at c03, complex, real here
PL_SIG = (1e-10, 1e-8)  # planted (sigma_re, sigma_im)
PL_N = 21
PL_FACTOR = (0.6, 1.5)  # recovered / planted sigma, per component and floor
PL_ZERO = 1e-12       # zero noise: floor below this and slope within 1e-6 relative
PL_SEEDS = 20         # the factor check is on the median over these seeds


def fit(s, D, lin=True):
    s = np.asarray(s, complex)
    D = np.asarray(D, complex)
    n = len(s)
    x = s - s.mean()
    cols = [np.ones(n, complex)] + ([x] if lin else [])
    A = np.stack(cols, 1)
    # real-linear least squares for complex coefficients: complex lstsq is exact for a holomorphic model
    coef, *_ = np.linalg.lstsq(A, D, rcond=None)
    res = D - A @ coef
    dof = n - len(cols)
    sre, sim = np.sqrt(np.sum(res.real ** 2) / dof), np.sqrt(np.sum(res.imag ** 2) / dof)
    return dict(n=n, a=coef[0], b=coef[1] if lin else 0j, sigma_re=float(sre), sigma_im=float(sim),
                floor=float(np.hypot(sre, sim)), maxres=float(np.abs(res).max()), res=res)


STORED = os.path.join(os.path.expanduser('~/Source/negative-mass-raw'), 'I548-rpi5', 'needle', 'out', 'c03.json')
BREF_R = 2e-8         # the stored evals within this of the root give the reference slope
BREF_REL = 0.05       # slope check: |b - b_ref| <= 4 sigma_b + BREF_REL |b_ref| (the stored fit sits 6e-7 from a pole, 3 % curvature at BREF_R)


def bref():
    d = json.load(open(STORED))
    z = complex(*d['rec']['s'])
    ev = [e for e in d['evals'] if abs(complex(e[0], e[1]) - z) <= BREF_R]
    return fit([complex(e[0], e[1]) for e in ev], [complex(e[2], e[3]) for e in ev])['b'], len(ev)


def planted(mut=None, seed=0, sig=PL_SIG, n=PL_N, b=PL_SLOPE):
    rng = np.random.default_rng(seed)
    k = np.arange(n) - n // 2
    s = 3.05e-8 + 1j * (0.3877696008367554 + k * H)
    z = 3.05e-8 + 0.3877696008367554j + 0.3e-14j
    noise = rng.normal(size=n) * sig[0] + 1j * rng.normal(size=n) * sig[1]
    return s, b * (s - z) + noise


def run_planted(mut):
    ok = True
    lin = mut != 'nolin'
    # zero noise: a plain line, the estimator must report no noise and the slope back
    s, D = planted(sig=(0.0, 0.0))
    r = fit(s, D, lin)
    c1 = r['floor'] < PL_ZERO and abs(r['b'] - PL_SLOPE) < 1e-6 * abs(PL_SLOPE)
    print(f"PLANT zero noise: floor {r['floor']:.2e} (bar < {PL_ZERO:g}), slope {r['b'].real:+.6e} (planted {PL_SLOPE:+.6e}): {'PASS' if c1 else 'FAIL'}")
    # known noise: median over seeds of recovered / planted; the mutation hands the estimator twice the planted noise
    f = 2.0 if mut == 'double' else 1.0
    rat = []
    for sd in range(PL_SEEDS):
        s, D = planted(seed=sd, sig=(PL_SIG[0] * f, PL_SIG[1] * f))
        r = fit(s, D, lin)
        rat.append((r['sigma_re'] / PL_SIG[0], r['sigma_im'] / PL_SIG[1], r['floor'] / np.hypot(*PL_SIG)))
    rat = np.array(rat)
    med = np.median(rat, 0)
    c2 = all(PL_FACTOR[0] <= m <= PL_FACTOR[1] for m in med)
    print(f"PLANT noise sigma (re {PL_SIG[0]:g}, im {PL_SIG[1]:g}), {PL_SEEDS} seeds, n {PL_N}: median recovered/planted re {med[0]:.3f} im {med[1]:.3f} floor {med[2]:.3f}"
          f" (bar {PL_FACTOR[0]} to {PL_FACTOR[1]}): {'PASS' if c2 else 'FAIL'}")
    return c1 and c2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--jsonl')
    ap.add_argument('--rtol', type=float, default=1e-10)
    ap.add_argument('--variant', default='v:base')
    ap.add_argument('--planted', action='store_true')
    ap.add_argument('--pts')
    ap.add_argument('--centre')
    ap.add_argument('--centre-vcell', help='a vcell.py JSON: centre at the v:base root')
    ap.add_argument('--n1', action='store_true')
    ap.add_argument('--mutate', choices=('nolin', 'double'))
    a = ap.parse_args()
    if a.pts:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import indep_ell3_549_lib as L
        with open(a.pts, 'w') as f:
            c = complex(*json.load(open(a.centre_vcell))['variants'][0]['s']) if a.centre_vcell else complex(*map(float, a.centre.split(','))) if a.centre else L.C03
            f.write(f'# segment of record: {c!r} + 1j {H:g} (k + 0.5), k = -10..10\n')
            for k in range(-10, 11):
                s = c + 1j * H * (k + 0.5)
                f.write(f'{s.real!r} {s.imag!r}\n')
        return
    if a.planted:
        ok = run_planted(a.mutate)
        print(f"RESULT noise estimator planted controls: {'PASS' if ok else 'FAIL'} (mutation {a.mutate})")
        sys.exit(0 if ok else 1)
    rs = [json.loads(l) for l in open(a.jsonl)]
    rs = [r for r in rs if r['rtol'] == a.rtol and r['variant'] == a.variant and r['ell'] == 3]
    rs.sort(key=lambda r: r['s'][1])
    s = [complex(*r['s']) for r in rs]
    D = [complex(*r['D']) for r in rs]
    r = fit(s, D, a.mutate != 'nolin')
    if a.n1:
        b0, nb = bref()
        sb = fit(s, D)['sigma_im'] / np.sqrt(np.sum(np.abs(np.asarray(s, complex) - np.mean(s)) ** 2))   # from the unmutated fit
        if 4 * sb + BREF_REL * abs(b0) > abs(b0) / 2:
            print(f"N1 slope {r['b']:+.4e}: not informative here (4 sigma_b {4 * sb:.2e} exceeds half of |b_ref| {abs(b0):.2e})")
        else:
            ok = abs(r['b'] - b0) <= 4 * sb + BREF_REL * abs(b0)
            print(f"N1 slope {r['b']:+.4e} vs #548's stored evals ({nb} within {BREF_R:g}) {b0:+.4e}: |diff| {abs(r['b'] - b0):.2e}, "
                  f"4 sigma_b + {BREF_REL:g} |b_ref| {4 * sb + BREF_REL * abs(b0):.2e}: {'PASS' if ok else 'FAIL'}")
    print(f"NOISE549 {os.path.basename(a.jsonl)} rtol {a.rtol:g} variant {a.variant}: n {r['n']} slope {r['b']:+.4e} "
          f"sigma_re {r['sigma_re']:.3e} sigma_im {r['sigma_im']:.3e} floor {r['floor']:.3e} max|res| {r['maxres']:.3e} "
          f"(bar {BAR_D:g}: floor/bar {r['floor'] / BAR_D:.2f})")


if __name__ == '__main__':
    main()
