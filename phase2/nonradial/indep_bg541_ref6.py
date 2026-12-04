"""
#541 part 3: #6's own solver (polar_solver.PolarProblem, the complex secant of polish_zero.py, both unchanged) for the
mini star's l = 3 zeros on a chosen background and matching radius.

  --bg FILE.npz        the part-1 background (an OwnBG file) through the duck-typed star below
  --s6 R               #6's own star (mini_bs.star_from_shoot(0.08, R) then three background.solve_star passes)
  --s6file FILE.npz    a background file written from #6's own star by --write6 (the wrapper control)
  --write6 R OUT.npz   write #6's star at R as an OwnBG file (x, y, yp of its BVP solution) and exit
  --zero 3a|3b         start 0.1335j (s_3a) or 0.1385j (s_3b); --start RE,IM overrides
  --rm LIST            matching radii, comma separated ('default' = #6's phi < --phi_cut rule)
  --rtol LIST          integrator tolerances (default 1e-8,1e-10, as polish_zero.py)
  --ref RE,IM          a reference: the distance of the last zero is printed and, with --bar, checked
  --bar X              exit 1 when a distance to --ref exceeds X, or a polish does not converge
  --mutate=NAME        wal (the lapse read as exp(nu) instead of exp(nu/2) in the wrapper)  wu (u -> -u)
                       wm (m scaled by 1 + 1e-6)

The wrapper reads the stored (psi, u, m, nu) with the cubic Hermite spline of indep_polar501_bg.OwnBG, and gives
bg(r) = (alpha, a, phi, u) = (exp(nu/2), 1/sqrt(1 - 2m/r), exp(psi), u), the formulas of background.Star.bg.
polish_zero.py builds its own star and cannot take another, so its secant loop is repeated here line for line.
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
import indep_polar501_bg as bgm


class FileStar:
    """Duck-typed background.Star over an OwnBG file: .w .eps .r0 .R .M and .bg(r)."""
    def __init__(self, path, mutate=None):
        self.bgf = bgm.OwnBG.load(path)
        self.w, self.eps = float(self.bgf.par['w']), 1
        self.r0, self.R = float(self.bgf.x[0]), float(self.bgf.x[-1])
        self.M = float(self.bgf.par['Mext'])
        self.mut = mutate

    def bg(self, r):
        psi, u, m, nu = self.bgf.spl(np.atleast_1d(r)).T
        if self.mut == 'wm':
            m = m * (1 + 1e-6)
        if self.mut == 'wu':
            u = -u
        al = np.exp(nu) if self.mut == 'wal' else np.exp(nu / 2)
        a = 1.0 / np.sqrt(1.0 - 2 * m / np.atleast_1d(r))
        return al, a, np.exp(psi), u


def star6(R):
    import mini_bs as mb
    import background as B
    st = mb.star_from_shoot(0.08, R=R)
    for _ in range(3):
        st = B.solve_star(0.853087, +1, guess=st, R=st.R)
    return st


def write6(R, out):
    st = star6(R)
    sol = st.sol
    np.savez(out, x=sol.x, y=sol.y[:4], yp=sol.yp[:4], par=__import__('json').dumps(
        dict(w=st.w, Q=8 * np.pi, LAM=0.0, MU=0.0, Mext=float(st.M), R=float(R))))
    print(f"wrote {out}: #6's star at R = {R}, {sol.x.size} mesh nodes, M = {st.M!r}, w = {st.w!r}, "
          f"max rms residual {st.max_res:.3e}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bg')
    ap.add_argument('--s6', type=float)
    ap.add_argument('--s6file')
    ap.add_argument('--write6', nargs=2, metavar=('R', 'OUT'))
    ap.add_argument('--zero', default='3a')
    ap.add_argument('--start')
    ap.add_argument('--l', type=int, default=3)
    ap.add_argument('--rm', default='default')
    ap.add_argument('--rtol', default='1e-8,1e-10')
    ap.add_argument('--tol', type=float, default=1e-12)
    ap.add_argument('--phi_cut', type=float, default=1e-9)
    ap.add_argument('--ref')
    ap.add_argument('--bar', type=float)
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    if a.write6:
        write6(float(a.write6[0]), a.write6[1])
        return 0
    from polar_solver import PolarProblem
    t0 = time.time()
    if a.bg or a.s6file:
        st = FileStar(a.bg or a.s6file, a.mutate)
        what = f"file {os.path.basename(a.bg or a.s6file)}"
    else:
        st = star6(a.s6 if a.s6 else 50.0)
        what = f"#6's star R = {st.R}"
    print(f"star: {what}, R = {st.R}, M = {st.M!r}, w = {st.w!r}, built in {time.time() - t0:.1f} s", flush=True)
    g = complex(*(float(v) for v in a.start.split(','))) if a.start else complex(0.0, {'3a': 0.1335, '3b': 0.1385}[a.zero])
    ref = complex(*(float(v) for v in a.ref.split(','))) if a.ref else None
    ok = True
    for rms in a.rm.split(','):
        rmv = None if rms == 'default' else float(rms)
        sols = []
        for rt in [float(r) for r in a.rtol.split(',')]:
            P = PolarProblem(st, a.l, rm=rmv, rtol=rt, phi_cut=a.phi_cut, LAM=0.0, MU=0.0)
            x0, x1 = g, g + 1e-4
            f0, f1 = P.D(x0), P.D(x1)
            T0 = time.time()
            for it in range(40):
                x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
                x0, f0, x1, f1 = x1, f1, x2, P.D(x2)
                if abs(x1 - x0) < a.tol:
                    break
            conv = abs(x1 - x0) < max(a.tol, 1e-10)
            sols.append(x1)
            ok &= conv
            print(f"ZERO {a.zero} rm {P.rm:.6g} (Mext {P.Mext:.12f}) rtol {rt:g}: s = {x1.real:+.15e} {x1.imag:+.15f} i  "
                  f"|D| {abs(f1):.2e}  last step {abs(x1 - x0):.1e}  {it + 1} its  {time.time() - T0:.0f} s  "
                  f"{'converged' if conv else 'NOT CONVERGED'}", flush=True)
        re = [s.real for s in sols]
        im = [s.imag for s in sols]
        s = sols[-1]
        line = (f"RESULT {a.zero} rm {P.rm:.6g}: s = {s.real:+.15e} {s.imag:+.15f} i, spread over rtol: Re s "
                f"{max(re) - min(re):.1e}, Im s {max(im) - min(im):.1e}")
        if ref is not None:
            d = abs(s - ref)
            line += f", |s - ref| = {d:.3e}"
            if a.bar is not None:
                hit = d <= a.bar
                ok &= hit
                line += f" (bar {a.bar:g}: {'ok' if hit else 'FAIL'})"
        print(line, flush=True)
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
