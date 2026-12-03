"""
#528: Newton solves of indep_polar501.Problem from several starts on one (L, N) grid cell, with convergence reported.

indep_polar501.Problem.solve returns the last iterate after maxit without saying whether it converged. Here a solve
is `converged` if the last Newton step has |ds| < 1e-9 within 30 iterations, and `near` if the zero lies within
--near of its start. One Problem (one collocation set) serves every start.

Usage:
  python indep_polar501_count_ell3.py --case mini|t10 --ell 3 --N 441 --L 50 --starts "0.1335j;0.1335j+5e-4j"
         [--ref RE,IM --bar 1e-6 [--away]] [--mutate NAME] [--near 5e-3] [--tag TAG]
Prints one line per start:  NEWTON tag ... start=S converged=yes|no its=k s = RE IM i |ds|=D dist_start=X [dist_ref=Y]
With --ref the exit status is 1 unless every start with converged=yes lies within --bar of the reference (with --away:
unless every start fails to converge or lies farther than --bar); starts that are not the first listed are not
exempt. Without --ref the exit status is 0.
"""
import argparse, sys, time
import numpy as np
import indep_polar501 as ip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=441)
    ap.add_argument('--L', type=float, default=50.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--starts', required=True, help='complex numbers separated by ;')
    ap.add_argument('--ref', default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--away', action='store_true')
    ap.add_argument('--mutate', default=None, choices=ip.MUTATIONS)
    ap.add_argument('--near', type=float, default=5e-3)
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    starts = [complex(v.replace(' ', '')) for v in a.starts.split(';') if v.strip()]
    bg = ip.load_bg(a.case)
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=a.mutate, drop=tuple(int(v) for v in a.drop.split(',')))
    bad = []
    for s0 in starts:
        t0 = time.time()
        s, z, hist = P.solve(s0, tol=1e-9, maxit=30, verbose=False)
        last = abs(hist[-1] - (hist[-2] if len(hist) > 1 else s0))
        conv = last < 1e-9
        d0 = abs(s - s0)
        line = (f"NEWTON {a.tag} case={a.case} ell={a.ell} N={a.N} L={a.L} mutate={a.mutate} start={s0.real:.6e}{s0.imag:+.6e}i "
                f"converged={'yes' if conv else 'no'} its={len(hist)} s = {s.real:.12e} {s.imag:+.12e}i |ds|={last:.1e} "
                f"dist_start={d0:.2e} near={'yes' if d0 <= a.near else 'no'}")
        if ref is not None:
            dr = s - ref
            line += f" dist_ref={abs(dr):.2e} (dRe {dr.real:+.2e}, dIm {dr.imag:+.2e})"
            hit = conv and abs(dr) <= a.bar
            if (a.away and hit) or (not a.away and not hit):
                bad.append(f"start {s0}: {'within' if hit else 'not within'} {a.bar:g} of the reference")
        print(line + f" [{time.time() - t0:.0f}s]", flush=True)
    if ref is not None:
        print(('FAIL: ' + '; '.join(bad)) if bad else 'ok', flush=True)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
