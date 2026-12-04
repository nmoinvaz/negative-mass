"""
#544: Newton solves of #501's solver (indep_polar501.Problem, unchanged) for the l = 2 control and the l = 3 zeros of
the alpha_0 = 1.30 star, one Problem per (L, N, background, tail, mutation) cell and one line per start.

The background is chosen through --bgfile (the shared snapshot by default, or a #529 own-star file of #533 with key
Y); the scalar outer condition through --tail (#535). Converged means the last |ds| < 1e-9 within 30 iterations;
near means the zero lies within --near of its start. The line format is one `CELL` line per start, parsed by
indep_ell3_544_record.py.

Usage:
  python indep_ell3_544.py --ell 3 --L 50 --N 451 --starts "4.2e-5+0.0397j;1.4e-6+0.2587j" [--bgfile F] [--tail true1]
         [--tmut msign] [--mutate qsign] [--equil] [--tag TAG]
"""
import argparse, os, sys, time
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--N', type=int, required=True)
    ap.add_argument('--L', type=float, required=True)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--starts', required=True, help='complex numbers separated by ;')
    ap.add_argument('--bgfile', default=None, help='npz of the background (default: I501_SNAP, the shared snapshot)')
    ap.add_argument('--tail', default='yukawa')
    ap.add_argument('--tmut', default=None)
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--equil', action='store_true')
    ap.add_argument('--near', type=float, default=5e-3)
    ap.add_argument('--maxit', type=int, default=30)
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    if a.bgfile:
        os.environ['I501_SNAP'] = os.path.abspath(a.bgfile)
    import indep_polar501 as ip
    bg = ip.load_bg('t10')
    bgname = os.path.basename(os.environ.get('I501_SNAP', 'default'))
    P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=a.mutate, tail=a.tail, tmut=a.tmut,
                   drop=tuple(int(v) for v in a.drop.split(',')))
    for s0 in [complex(v.replace(' ', '')) for v in a.starts.split(';') if v.strip()]:
        t0 = time.time()
        s, z, hist = P.solve(s0, tol=1e-9, maxit=a.maxit, verbose=False, equil=a.equil)
        steps = [abs(hist[0] - s0)] + [abs(hist[i] - hist[i - 1]) for i in range(1, len(hist))]
        print(f"CELL {a.tag} ell={a.ell} L={a.L:g} N={a.N} bg={bgname} tail={a.tail} tmut={a.tmut} mutate={a.mutate} "
              f"equil={'yes' if a.equil else 'no'} start={s0.real:.6e}{s0.imag:+.6e}i "
              f"converged={'yes' if steps[-1] < 1e-9 else 'no'} its={len(hist)} "
              f"s = {s.real:.12e} {s.imag:+.12e}i |ds|={steps[-1]:.1e} dist_start={abs(s - s0):.2e} "
              f"near={'yes' if abs(s - s0) <= a.near else 'no'} [{time.time() - t0:.0f}s]", flush=True)
    sys.exit(0)


if __name__ == '__main__':
    main()
