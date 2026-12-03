"""
#528: argument-principle count of the zeros of det M(s) in a box, for #501's independent solver.

M(s) is the 7 nh x 7 nh collocation matrix of indep_polar501.Problem.assemble(s) with its three boundary rows
(the outer Robin rows and the outgoing Zerilli row); it is analytic in s in the boxes used (Re s > -0.3 near the
cuts Re s = 0, Im s > 0.147 of the Yukawa roots, away from s = 0). The Newton matrix of Problem.solve (M bordered
by Mp z and c^H) is not used: its determinant does not vanish at a zero of M. The count is
    (1 / 2 pi) * (total change of arg det M along the boundary of the box, counterclockwise),
with arg det M from an LU factorization (sum of the arguments of the pivots plus pi per row swap). Each edge is
refined by bisection until both half steps of every interval have |d arg| <= dmax (0.6 rad) and add to the
full step within 0.1 rad; the count must be within 0.05 of an integer.
Nothing here imports polar_solver.py, compact_polar*.py or winding2*.py; the count is written for this task.

Usage:
  python indep_polar501_count.py --case mini|t10 --N 441 --L 50 --box X0,X1,Y0,Y1 [--ell 2] [--expect K]
         [--mutate=NAME] [--tag TAG] [--csv PATH]
  python indep_polar501_count.py --synth --box X0,X1,Y0,Y1 --zeros "re,im;re,im" [--n 400] [--expect K]
Mutations (counter): orient   contour clockwise (the count changes sign)
                     coarse   no refinement and no guard (8 steps per edge)
                     nosign   (with --lucheck) the permutation sign is dropped from the permuted-LU phase
--trace      count by (1 / 2 pi i) times the contour integral of tr(M^-1 dM/ds) (Gauss-Legendre, central difference
             for dM/ds); bar 0.02 from an integer; mutations tcoarse (one 4-node panel per edge) and tsign (dM/ds -> -dM/ds)
--lucheck K  recompute the phase of det M at K contour points from the LU of a randomly row- and column-permuted M,
             corrected by the permutation signs; max difference must be below 3e-2 rad (a third of the 0.1 rad guard)
(solver, passed to indep_polar501.Problem): qsign moncrief kappa omega lead ell.
Exit status 1 if --expect is given and the count differs, or the count is not an integer within 0.05, or a guard fails.
"""
import argparse, json, sys, time
import numpy as np
import scipy.linalg as sla

COUNTER_MUTATIONS = ('orient', 'coarse', 'nosign', 'eqrot', 'tcoarse', 'tsign')


def equilibrate(M):
    """M with positive real row and column scalings (max |entry| = 1): the phase of det M is unchanged"""
    r = np.abs(M).max(axis=1); r[r == 0] = 1.0
    M = M / r[:, None]
    c = np.abs(M).max(axis=0); c[c == 0] = 1.0
    return M / c[None, :]


def det_phasor(M, equil=True, rot=False):
    """(unit complex number of det M, log |det M| of the equilibrated matrix) from an LU factorization.
    The LU of the raw M carries pivot-order noise in the phase (up to 2.8 rad at N = 541 on the mini star);
    equilibration brings it below 3e-3 rad. rot (mutation eqrot) rotates row k by 0.3 k / n rad: a constant phase."""
    if equil:
        M = equilibrate(M)
    if rot:
        M = M * np.exp(0.3j * np.arange(M.shape[0]) / M.shape[0])[:, None]
    lu, piv = sla.lu_factor(M, overwrite_a=True, check_finite=False)
    d = np.diag(lu)
    nswap = int(np.count_nonzero(piv != np.arange(len(piv))))
    ang = float(np.sum(np.angle(d))) + np.pi * nswap
    return complex(np.cos(ang), np.sin(ang)), float(np.sum(np.log(np.abs(d))))


def perm_parity(p):
    """+1 or -1: sign of the permutation p (array of 0..n-1)"""
    seen = np.zeros(len(p), dtype=bool)
    ncyc = 0
    for i in range(len(p)):
        if not seen[i]:
            ncyc += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
    return 1 if (len(p) - ncyc) % 2 == 0 else -1


def lu_check(P, rows, k, f_used, seed=3):
    """at k contour points, the phase used in the count against (i) the phase from the LU of a randomly row- and
    column-permuted M (a different pivot sequence), corrected by the permutation signs, and (ii) the phase from the LU
    of the unequilibrated M; returns the max |difference| of each (rad)"""
    rng = np.random.default_rng(seed)
    pick = rng.choice(len(rows), size=min(k, len(rows)), replace=False)
    wperm = wraw = 0.0
    for i in pick:
        s = rows[i][1]
        M = P.assemble(s)
        n = M.shape[0]
        p, q = rng.permutation(n), rng.permutation(n)
        sg = 1 if P_NOSIGN[0] else perm_parity(p) * perm_parity(q)
        ph_ref = f_used(s)[0]
        ph_perm, _ = det_phasor(M[p][:, q])
        ph_raw, _ = det_phasor(M.copy(), equil=False)
        wperm = max(wperm, abs(dphi(ph_ref, sg * ph_perm)))
        wraw = max(wraw, abs(dphi(ph_ref, ph_raw)))
    return wperm, wraw


P_NOSIGN = [False]


def dphi(a, b):
    """principal value of arg(b / a) for unit phasors a, b"""
    return float(np.angle(b / a))


class Contour:
    """Rectangle X0 <= Re s <= X1, Y0 <= Im s <= Y1, counterclockwise (clockwise for the mutation `orient`)."""

    def __init__(self, f, box, dmax=0.6, n0=8, mutate=None, log=print):
        self.f, self.box, self.dmax, self.n0, self.mut, self.log = f, box, dmax, n0, mutate, log
        x0, x1, y0, y1 = box
        c = [complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1)]
        self.edges = [(c[i], c[(i + 1) % 4]) for i in range(4)]
        if mutate == 'orient':
            self.edges = [(b, a) for (a, b) in self.edges[::-1]]
        self.cache = {}
        self.nev = 0

    def val(self, s):
        key = (round(s.real, 18), round(s.imag, 18))
        if key not in self.cache:
            self.cache[key] = self.f(s)
            self.nev += 1
        return self.cache[key][0]

    def logabs(self, s):
        return self.cache[(round(s.real, 18), round(s.imag, 18))][1]

    def edge_steps(self, a, b):
        """accepted intervals [(t0, t1, d1, d2)] of one edge. An interval is accepted when both half steps have
        |d arg| <= dmax and they add to the full step within 0.1 rad (else it is bisected); `coarse` accepts the
        n0 initial intervals as they are (d2 = None)."""
        n0 = self.n0
        pt = lambda t: a + (b - a) * t
        ts = np.linspace(0.0, 1.0, n0 + 1)
        out = []
        stack = [(ts[i], ts[i + 1]) for i in range(n0)][::-1]
        while stack:
            t0, t1 = stack.pop()
            p0, p1 = self.val(pt(t0)), self.val(pt(t1))
            d = dphi(p0, p1)
            if self.mut == 'coarse':
                out.append((t0, t1, d, None))
                continue
            tm = 0.5 * (t0 + t1)
            pm = self.val(pt(tm))
            d1, d2 = dphi(p0, pm), dphi(pm, p1)
            good = abs(d1) <= self.dmax and abs(d2) <= self.dmax and abs(d1 + d2 - d) <= 0.1
            if good or (t1 - t0) < 1e-12:
                out.append((t0, t1, d1, d2))
            else:
                stack.append((tm, t1)); stack.append((t0, tm))
        return out

    def run(self):
        """(winding number, max |d arg| of a step, max guard |d1 + d2 - d|, rows (edge, s, arg unwrapped, log|det|))"""
        total, maxstep, maxguard, rows, unwrapped = 0.0, 0.0, 0.0, [], 0.0
        for k, (a, b) in enumerate(self.edges):
            pt = lambda t: a + (b - a) * t
            for (t0, t1, d1, d2) in self.edge_steps(a, b):
                rows.append((k, pt(t0), unwrapped, self.logabs(pt(t0))))
                unwrapped += d1
                maxstep = max(maxstep, abs(d1))
                if d2 is not None:
                    tm = 0.5 * (t0 + t1)
                    rows.append((k, pt(tm), unwrapped, self.logabs(pt(tm))))
                    unwrapped += d2
                    maxstep = max(maxstep, abs(d2))
                    maxguard = max(maxguard, abs(d1 + d2 - dphi(self.val(pt(t0)), self.val(pt(t1)))))
        return unwrapped / (2 * np.pi), maxstep, maxguard, rows


class SynthProblem:
    """M(s) = A - s I with A = Q diag(lam) Q^H (Q unitary): det M = prod(lam_k - s), zeros known exactly."""

    def __init__(self, n, zeros, seed=7):
        rng = np.random.default_rng(seed)
        bulk = 10 ** rng.uniform(-2, 4, n - len(zeros)) * np.exp(2j * np.pi * rng.uniform(0, 1, n - len(zeros)))
        self.lam = np.concatenate([np.array(zeros, dtype=complex), bulk])
        Q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
        self.A = (Q * self.lam) @ Q.conj().T

    def assemble(self, s):
        return self.A - s * np.eye(len(self.lam))


def trace_count(P, box, nodes=12, panel=None, hrel=1e-3, mutate=None):
    """(1 / 2 pi i) * closed integral of tr(M^-1 dM/ds) ds over the box boundary, counterclockwise: Gauss-Legendre
    panels no longer than the shorter box side, dM/ds by a central difference with step hrel * (shorter side).
    Shares only Problem.assemble with the phase count (no LU phase, no unwrapping, no step control)."""
    x0, x1, y0, y1 = box
    side = min(x1 - x0, y1 - y0)
    lp, h = (panel if panel else side), hrel * side
    if mutate == 'tcoarse':
        lp, nodes = 1e9, 4
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    c = [complex(x0, y0), complex(x1, y0), complex(x1, y1), complex(x0, y1)]
    total, nev = 0j, 0
    for i in range(4):
        a, b = c[i], c[(i + 1) % 4]
        npan = max(1, int(np.ceil(abs(b - a) / lp)))
        for k in range(npan):
            pa, pb = a + (b - a) * k / npan, a + (b - a) * (k + 1) / npan
            for xi, wi in zip(xg, wg):
                s = 0.5 * (pa + pb) + 0.5 * (pb - pa) * xi
                M = P.assemble(s)
                Mp = (P.assemble(s + h) - P.assemble(s - h)) / (2 * h)
                if mutate == 'tsign':
                    Mp = -Mp
                total += 0.5 * (pb - pa) * wi * np.trace(np.linalg.solve(M, Mp))
                nev += 1
    return total / (2j * np.pi), nev


def make_f(P, rot=False):
    def f(s):
        return det_phasor(P.assemble(s), rot=rot)
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='t10')
    ap.add_argument('--N', type=int, default=451)
    ap.add_argument('--L', type=float, default=50.0)
    ap.add_argument('--rfar', type=float, default=2000.0)
    ap.add_argument('--ell', type=int, default=2)
    ap.add_argument('--drop', default='3,5,1')
    ap.add_argument('--box', required=True, help='X0,X1,Y0,Y1 (Re s range, Im s range)')
    ap.add_argument('--dmax', type=float, default=0.6)
    ap.add_argument('--n0', type=int, default=8)
    ap.add_argument('--expect', type=int, default=None)
    ap.add_argument('--mutate', default=None, choices=COUNTER_MUTATIONS + ('qsign', 'moncrief', 'kappa', 'omega', 'lead', 'ell'))
    ap.add_argument('--tag', default='')
    ap.add_argument('--csv', default=None)
    ap.add_argument('--lucheck', type=int, default=0, help='K contour points rechecked with a permuted LU (bar 3e-2 rad)')
    ap.add_argument('--trace', action='store_true', help='count by the contour integral of tr(M^-1 M\') instead of the phase')
    ap.add_argument('--synth', action='store_true')
    ap.add_argument('--zeros', default='')
    ap.add_argument('--n', type=int, default=400)
    a = ap.parse_args()
    box = tuple(float(v) for v in a.box.split(','))
    t0 = time.time()
    if a.synth:
        zs = [complex(*(float(v) for v in z.split(','))) for z in a.zeros.split(';') if z.strip()]
        P = SynthProblem(a.n, zs)
        label = f"synth n={a.n} zeros={a.zeros}"
    else:
        import indep_polar501 as ip
        bg = ip.load_bg(a.case)
        drop = tuple(int(v) for v in a.drop.split(','))
        smut = a.mutate if a.mutate in ip.MUTATIONS else None
        P = ip.Problem(bg, ell=a.ell, N=a.N, L=a.L, rfar=a.rfar, mutate=smut, drop=drop)
        label = f"case={a.case} ell={a.ell} N={a.N} L={a.L} rfar={a.rfar}"
    if a.trace:
        z, nev = trace_count(P, box, mutate=a.mutate if a.mutate in COUNTER_MUTATIONS else None)
        nint = int(round(z.real))
        fail = []
        print(f"TRACE {a.tag} {label} box={a.box} mutate={a.mutate}: count = {z.real:+.6f} {z.imag:+.2e}i (nearest integer {nint:+d}) "
              f"evaluations {nev} [{time.time() - t0:.0f}s]")
        if abs(z.real - nint) > 0.02 or abs(z.imag) > 0.02: fail.append('not an integer within 0.02 (real part) or imaginary part above 0.02')
        if a.expect is not None and nint != a.expect: fail.append(f'expected {a.expect}')
        print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
        sys.exit(1 if fail else 0)
    f_used = make_f(P, rot=(a.mutate == 'eqrot'))
    C = Contour(f_used, box, dmax=a.dmax, n0=a.n0, mutate=a.mutate if a.mutate in COUNTER_MUTATIONS else None)
    w, maxstep, maxguard, rows = C.run()
    nint = int(round(w))
    ok = abs(w - nint) <= 0.05 and (a.mutate == 'coarse' or (maxguard <= 0.1 and maxstep <= a.dmax))
    print(f"COUNT {a.tag} {label} box={a.box} mutate={a.mutate}: winding = {w:+.6f} (nearest integer {nint:+d}) "
          f"max step {maxstep:.3f} max guard {maxguard:.3f} points {C.nev} [{time.time() - t0:.0f}s]")
    if a.csv:
        with open(a.csv, 'w') as fh:
            fh.write('edge,re_s,im_s,arg_unwrapped,logabs_det\n')
            for k, s, ph, lg in rows:
                fh.write(f"{k},{s.real:.12e},{s.imag:.12e},{ph:.6f},{lg:.6f}\n")
    fail = []
    if a.lucheck:
        P_NOSIGN[0] = (a.mutate == 'nosign')
        wp, wr = lu_check(P, rows, a.lucheck, f_used)
        print(f"LUCHECK {a.tag}: at {a.lucheck} points the used phase differs from the permuted-LU phase by at most {wp:.2e} rad "
              f"and from the unequilibrated-LU phase by at most {wr:.2e} rad")
        if wp > 3e-2: fail.append(f'lucheck permuted {wp:.2e} > 3e-2')
        if wr > 3e-2: fail.append(f'lucheck unequilibrated {wr:.2e} > 3e-2')
    if not ok: fail.append('not an integer within 0.05, or a step above dmax, or a guard above 0.1')
    if a.expect is not None and nint != a.expect: fail.append(f'expected {a.expect}')
    print(('FAIL: ' + '; '.join(fail)) if fail else 'ok', flush=True)
    sys.exit(1 if fail else 0)


if __name__ == '__main__':
    main()
