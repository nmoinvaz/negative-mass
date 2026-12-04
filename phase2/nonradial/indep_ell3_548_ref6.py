"""
#548 step 3: #6's solver on the alpha_0 = 1.30 star, started from given points. Not independent of #6 by design: it
runs polar_solver.PolarProblem and compact_polar.make_star unchanged (#6's star, the T10 background of #512's needle
polish) and repeats polish_zero.py's complex secant line for line (starts s0 and s0 + 1e-4, at most 40 steps, `--tol`
1e-12, converged when the last step is below max(tol, 1e-10)), as indep_bg541_ref6.py did for the mini star. polish_zero.py
builds its own star and cannot take this one.

One line per (start, rtol): `REF6 ...`, ending in `[<n>s]` so that the compute gate of the run scripts counts it. Then,
per start, a `RESULT` line with the verdict polish_zero.py prints (growing or damped only when |Re s| exceeds ten times
the spread of Re s over the rtols).

--rm LIST      matching radii of the ladder, comma separated ('default' = #6's phi < --phi_cut rule), as indep_bg541_ref6.py
--mutate ell   the solver runs the l + 1 problem (the zero must not be found within 1e-8 of a start)
--plant RE,IM  no star, no solver: D(s) = (s - p)(1 + 0.3 s), the same secant and verdict (XP of the README)
--plant-shift  with --plant, the zero of D is moved 1e-6 from p while p stays the expectation (the control must fail)
--trace        print every D evaluation (s, |D|)

Usage: python indep_ell3_548_ref6.py --starts "3.05e-08+0.38777j;2.4e-09+0.5126j" [--ell 3] [--rtol 1e-8,1e-10]
       [--rm default,60,70] [--tag T]
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def secant(P, g, tol=1e-12, nit=40, trace=False):
    """polish_zero.py's loop. Returns (s, D(s), last step, iterations, converged, evaluations)."""
    n = [0]

    def D(x):
        n[0] += 1
        d = P.D(x)
        if trace:
            print(f"  D({x.real:+.12e} {x.imag:+.12e}i) = {abs(d):.3e}", flush=True)
        return d
    x0, x1 = g, g + 1e-4
    f0, f1 = D(x0), D(x1)
    for it in range(nit):
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x0, f0, x1, f1 = x1, f1, x2, D(x2)
        if abs(x1 - x0) < tol:
            break
    conv = abs(x1 - x0) < max(tol, 1e-10)
    return x1, f1, abs(x1 - x0), it + 1, conv, n[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ell', type=int, default=3)
    ap.add_argument('--starts', default=None, help='complex numbers separated by ;')
    ap.add_argument('--rtol', default='1e-8,1e-10')
    ap.add_argument('--rm', default='default,60,70')
    ap.add_argument('--tol', type=float, default=1e-12)
    ap.add_argument('--plant', default=None)
    ap.add_argument('--plant-shift', action='store_true')
    ap.add_argument('--mutate', default=None, choices=('ell',))
    ap.add_argument('--trace', action='store_true')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    if a.plant:
        p = complex(*[float(v) for v in a.plant.split(',')])
        a.starts = a.starts or repr(p + complex(3e-6, 3e-6))
    if not a.starts:
        ap.error('--starts is required')
    rtols = [float(r) for r in a.rtol.split(',')]
    rms = [None if r == 'default' else float(r) for r in a.rm.split(',')]
    ell = a.ell + (1 if a.mutate == 'ell' else 0)
    if a.plant:
        class Planted:
            rm = 0.0

            def D(self, s):
                return (s - (p + (1e-6 if a.plant_shift else 0.0))) * (1 + 0.3 * s)
        build = lambda rt, rm: Planted()                    # noqa: E731
        rtols, rms = rtols[-1:], [None]
    else:
        import compact_polar as CP                          # #6's driver: the star (make_star) and PolarProblem (problem)
        t0 = time.time()
        st = CP.make_star('a1.30', 1e-10)[0]
        print(f"STAR a1.30 tol 1e-10: w = {st.w!r}, R = {st.R:.4f}, M = {st.M!r}, built in {time.time() - t0:.0f} s", flush=True)
        build = lambda rt, rm: CP.problem(st, ell, rtol=rt, phi_cut=CP.PHICUT, **({} if rm is None else dict(rm=rm)))  # noqa: E731
    allconv = True
    for s0 in [complex(v.replace(' ', '')) for v in a.starts.split(';') if v.strip()]:
        sols = []
        for rt in rtols:
            for rmv in rms:
                t1 = time.time()
                P = build(rt, rmv)
                try:
                    s, f, last, its, conv, nd = secant(P, s0, tol=a.tol, trace=a.trace)
                except (ZeroDivisionError, FloatingPointError, ValueError) as e:     # a flat secant: not converged, reported
                    print(f"REF6 {a.tag} ell={ell} rtol={rt:g} rm={P.rm:.3f} start={s0.real:.6e}{s0.imag:+.6e}i converged=no error={e!r} "
                          f"s = {s0.real:.12e} {s0.imag:+.12e}i [{time.time() - t1:.0f}s]", flush=True)
                    sols.append((s0, False))
                    allconv = False
                    continue
                sols.append((s, conv))
                allconv &= conv
                print(f"REF6 {a.tag} ell={ell} rtol={rt:g} rm={P.rm:.3f} start={s0.real:.6e}{s0.imag:+.6e}i "
                      f"converged={'yes' if conv else 'no'} its={its} evals={nd} s = {s.real:.12e} {s.imag:+.12e}i "
                      f"|D|={abs(f):.2e} last={last:.1e} dist_start={abs(s - s0):.2e} [{time.time() - t1:.0f}s]", flush=True)
        re = [s.real for s, _ in sols]
        spread = max(re) - min(re)
        s = sols[-1][0]
        verdict = ('damped' if s.real < 0 else 'growing') if abs(s.real) > 10 * max(spread, 1e-15) else 'sign not resolved'
        print(f"RESULT {a.tag} ell={ell} start={s0.real:.6e}{s0.imag:+.6e}i cells={len(sols)} s = {s.real:+.6e} {s.imag:+.12f}i "
              f"spread of Re s over the ladder {spread:.1e}: {verdict}", flush=True)
    sys.exit(0 if allconv else 1)


if __name__ == '__main__':
    main()
