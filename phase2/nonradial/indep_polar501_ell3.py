"""
#531: Newton solves of indep_polar501.Problem from several starts on one (L, N) cell, raw or equilibrated, with
convergence and the distance to a reference reported.

A solve is `converged` if the last Newton step has |ds| < 1e-9 within 30 iterations, and `near` if the zero lies within
--near of its start. One Problem (one collocation set) serves every start. Same line format as #528's
indep_polar501_count_ell3.py, plus equil=, the step history and the verdict of --expect.

Usage:
  python indep_polar501_ell3.py --case mini|t10 --ell 3 --N 631 --L 70 --starts "0.1335j;0.1385j" [--equil]
         [--ref RE,IM --bar 1e-6] [--expect hit|away|noconv] [--mutate NAME] [--near 5e-3] [--tag TAG]
--expect hit     (default with --ref) exit 1 unless every start converges within --bar of the reference
--expect away    exit 1 unless every start either does not converge or lies farther than --bar from the reference
--expect noconv  exit 1 unless no start converges (the raw solve at L >= 70 in #528)
Without --ref and --expect the exit status is 0. Mutations: those of indep_polar501.py (including eqcol, eqrow with
--equil).
"""
import argparse, sys, time
import numpy as np
import indep_polar501 as ip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='mini')
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, default=631)
    ap.add_argument('--L', type=float, default=70.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--starts', required=True, help='complex numbers separated by ;')
    ap.add_argument('--equil', action='store_true')
    ap.add_argument('--ref', default=None)
    ap.add_argument('--bar', type=float, default=1e-6)
    ap.add_argument('--expect', default=None, choices=('hit', 'away', 'noconv'))
    ap.add_argument('--mutate', default=None, choices=ip.MUTATIONS)
    ap.add_argument('--near', type=float, default=5e-3)
    ap.add_argument('--maxit', type=int, default=30)
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    expect = a.expect or ('hit' if ref is not None else None)
    starts = [complex(v.replace(' ', '')) for v in a.starts.split(';') if v.strip()]
    bg = ip.load_bg(a.case)
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=a.mutate, drop=tuple(int(v) for v in a.drop.split(',')))
    bad = []
    for s0 in starts:
        t0 = time.time()
        s, z, hist = P.solve(s0, tol=1e-9, maxit=a.maxit, verbose=False, equil=a.equil)
        steps = [abs(hist[0] - s0)] + [abs(hist[i] - hist[i - 1]) for i in range(1, len(hist))]
        last = steps[-1]
        conv = last < 1e-9
        d0 = abs(s - s0)
        line = (f"NEWTON {a.tag} case={a.case} ell={a.ell} N={a.N} L={a.L} equil={'yes' if a.equil else 'no'} mutate={a.mutate} "
                f"start={s0.real:.6e}{s0.imag:+.6e}i converged={'yes' if conv else 'no'} its={len(hist)} "
                f"s = {s.real:.12e} {s.imag:+.12e}i |ds|={last:.1e} dist_start={d0:.2e} near={'yes' if d0 <= a.near else 'no'}")
        hit = False
        if ref is not None:
            dr = s - ref
            line += f" dist_ref={abs(dr):.2e} (dRe {dr.real:+.2e}, dIm {dr.imag:+.2e})"
            hit = conv and abs(dr) <= a.bar
        if expect == 'hit' and not hit:
            bad.append(f"start {s0}: not converged within {a.bar:g} of the reference")
        if expect == 'away' and hit:
            bad.append(f"start {s0}: converged within {a.bar:g} of the reference")
        if expect == 'noconv' and conv:
            bad.append(f"start {s0}: converged")
        print(line + f" [{time.time() - t0:.0f}s]", flush=True)
        print("  steps |ds|: " + " ".join(f"{x:.1e}" for x in steps), flush=True)
    if expect is not None:
        print(('FAIL: ' + '; '.join(bad)) if bad else 'ok', flush=True)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
