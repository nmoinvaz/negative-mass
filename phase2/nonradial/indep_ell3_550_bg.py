"""
#550: a third alpha_0 = 1.30 background, built with #541's binary128 multi-domain collocation (indep_bg541, unchanged).

The phantom star (Q = -8 pi, Lam = 10240, Mu = Lam^2 / 4.8) is solved on [r0, R], r0 = 1e-3, with the right boundary u(R) =
-k + c1/R + c2/R^2 ('true2') and the left boundary the order-4 central series. Omega is the unknown of an outer secant that
imposes the lapse closure of the stored snapshot and of #529's solver, nu(r0) = 2 ln alpha_c, so the star is the same star.
The file written is an OwnBG file (keys x, y, yp, par, meta) with an added key p = [omega], which loads through #501's
SnapBG (--bgfile) and through the phantom FileStar of indep_ell3_550_lib.

Modes (every check prints `ok` or `FAIL`, exit status 1 on FAIL):
  --mode build   solve and write --out (and print omega, M, the Hermite midpoint error of the stored nodes)
  --mode mms     planted truth with the phantom constants (Y* analytic, source s = Y*' - f(Y*), Dirichlet rows from Y*):
                 error at the nodes and of the dense Hermite spline against Y*.  Bar P1.
  --mode rhs     the generated ODEs against indep_polar501_bg.rhs_psi at the phantom constants, binary128.  Bar P2.
  --mode conv    C1: the base star against a finer star (hp / 2, and p + 8); C2: R against R2 = 1.25 R; both on r <= --rcmp = 72 (the
                 snapshot's R; the 'true2' tail truncation at R shows near 72 at 3e-10). Bars C1, C2.
  --mode herm    E2: the stored Hermite midpoint error of --out (written by build).  Bar E2.
Mutations (--mutate=NAME):
  build/conv: nu0     closure nu(0) = 2 ln alpha_c in place of nu(r0) (B2 fires; in conv it is the build that is compared)
              alpha   alpha_c (1 + 1e-6)
              qeps    Q (1 + 1e-6) in the equations
              tail    u(R) = -k - 1/R ('yukawa') (C2 fires)
              coarse  hp = 1, p = 8 for the base star (C1, C2 fire)
              dx      dense spacing x 40 (E2 fires)
  mms:        nosrc hscale bcl double (indep_bg541's), qrel (Q (1 + 1e-6) in the equations, not in the source) and lam
              (Lam, Mu = 0 in the equations, not in the source)
  rhs:        q w lam mu
"""
import argparse, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import indep_bg541 as B
import indep_polar501_bg as bgm

LD = B.LD
LAM, MU, Q = 10240.0, 10240.0**2 / 4.8, -8 * np.pi
ALPHA_C = 1.3
SNAP = os.path.expanduser('~/Source/negative-mass-raw/I6-mac/stars/snap/star_a1.3000.npz')

# bars, written in the raw README of #550 before the runs of record
BAR = dict(P1_nodes=1e-14, P1_dense=1e-13, P2=1e-24, C1=1e-12, C2=1e-9, E2=1e-12)


class PhantomMMS(B.MMS):
    """indep_bg541.MMS with the real Lam, Mu in the double-precision residual and the Jacobian (its own are 0, 0)."""

    def __init__(self, R, mutate=None, **kw):
        super().__init__(R, mutate=mutate, **kw)
        self.lam_eq, self.mu_eq = (0.0, 0.0) if mutate == 'lam' else (float(self.lam), float(self.mu))
        if mutate == 'qrel':
            self.Qeq = self.Q * (LD(1) + LD(1e-6))      # 1e-6 relative moves Im s of c03 by 2e-7

    def ystar(self, r):
        """B.MMS.ystar with psi_c = -4 (phi_c^2 = 3e-4 as the real star's 3.5e-4, so Mu phi^4 is O(1), not O(1e3))"""
        Y, dY = super().ystar(r)
        Y[0] = Y[0] - 2
        return Y, dY

    def f(self, x, Y, dbl=False):
        lam, mu = (self.lam_eq, self.mu_eq)
        a = (x, Y[0], Y[1], Y[2], Y[3], self.w, self.Qeq, LD(lam), LD(mu))
        if dbl:
            a = (x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Qeq), lam, mu)
        return [B.bc_arr(v, x.shape[0]) for v in (B.G if dbl else B.GQ).rhs(*a)]

    def J(self, x, Y):
        out = B.G.jac(x, Y[0], Y[1], Y[2], Y[3], float(self.w), float(self.Qeq), self.lam_eq, self.mu_eq)
        n = x.shape[0]
        return np.array([B.bc_arr(v, n) for v in out[:16]]).reshape(4, 4, n)


def guess(core, R):
    """Z from the stored snapshot's Hermite spline; beyond its end psi continues linearly with u(R_snap)."""
    snap = bgm.SnapBG(SNAP)
    xs = core.xd.ravel()
    Rb = float(snap.x[-1])
    Yg = snap.spl(np.minimum(xs, Rb)).T.copy()
    out = xs > Rb
    if out.any():
        Yg[0, out] += Yg[1, out] * (xs[out] - Rb)
    return np.concatenate([Yg.T.reshape(-1).astype(LD), np.array([Yg[0, 0], Yg[3, 0]], dtype=LD)]), snap


def solve_star(R, hp, p, mutate=None, log=lambda *a: None):
    """(core, star, Z, hist) with nu(r0) = 2 ln alpha_c (mutation nu0: nu(0)); omega by secant on the closure residual."""
    if mutate == 'coarse':
        hp, p = 1.0, 8
    Qs = LD(Q) * (LD(1) + LD(1e-6)) if mutate == 'qeps' else LD(Q)
    tail = 'yukawa' if mutate == 'tail' else 'true2'
    ac = LD(ALPHA_C) * (LD(1) + LD(1e-6)) if mutate == 'alpha' else LD(ALPHA_C)
    target = 2 * np.log(ac)
    star = B.Star(R, w=0.0, Q=Qs, lam=LAM, mu=MU, tail=tail)
    core = B.Core(B.edges_for(R, hp), p, star)
    Z, snap = guess(core, R)
    hist_all = []

    def at(w, Z):
        star.w = LD(w)
        star.k = np.sqrt(1 - star.w * star.w)
        Z, h = core.newton(Z, log=log)
        hist_all.append(h)
        Y, par = core.unpack(Z)
        return Z, (par[1] if mutate == 'nu0' else Y[0, 0, 3]) - target

    wa = LD(snap.par['w'])
    Za, fa = at(wa, Z)
    wb = wa + LD(1e-9)
    Zb, fb = at(wb, Za)
    for _ in range(10):
        wc = wb - fb * (wb - wa) / (fb - fa)
        Zc, fc = at(wc, Zb)
        wa, fa, wb, fb, Zb = wb, fb, wc, fc, Zc
        if abs(fb) < 1e-24:
            break
    star.w = LD(wb)
    star.k = np.sqrt(1 - star.w * star.w)
    return core, star, Zb, hist_all[-1]


def eval_at(core, Z, xs):
    """binary128 values (4, n) of the collocation polynomials at the double points xs"""
    Y, _ = core.unpack(Z)
    xl = np.asarray(xs).astype(LD)
    j = np.clip(np.searchsorted(core.edges, xl, side='right') - 1, 0, core.P - 1)
    out = np.empty((4, len(xl)), dtype=LD)
    for jj in np.unique(j):
        idx = np.nonzero(j == jj)[0]
        out[:, idx] = core._interp(int(jj), xl[idx], Y[jj]).T
    return out


def mode_build(a):
    t0 = time.time()
    core, star, Z, hist = solve_star(a.R, a.hp, a.p, a.mutate)
    Y, par = core.unpack(Z)
    M = Y[-1, -1, 2]
    print(f"build550: R = {a.R} hp = {a.hp} p = {a.p} P = {core.P} unknowns {core.size} mutate = {a.mutate}; "
          f"omega = {star.w!s} M = {M!s} psi_c = {par[0]!s} nu(0) = {par[1]!s} nu(r0) = {Y[0, 0, 3]!s}", flush=True)
    dx = (a.dx * (40 if a.mutate == 'dx' else 1), a.dxfar * (40 if a.mutate == 'dx' else 1), a.rsw)
    B.write_bg(core, star, Z, hist, a.out, dx)
    d = dict(np.load(a.out))
    d['p'] = np.array([float(star.w)])
    meta = json.loads(str(d['meta']))
    meta.update(script='indep_ell3_550_bg.py', R=a.R, closure='nu(r0) = 2 ln alpha_c' if a.mutate != 'nu0' else 'nu(0)',
                omega_binary128=str(star.w), mutate=a.mutate)
    d['meta'] = json.dumps(meta)
    np.savez(a.out, **d)
    print(f"BUILD550 omega {float(star.w)!r} M {float(M)!r} [{time.time() - t0:.0f}s]", flush=True)
    return 0


def mode_herm(a):
    meta = json.loads(str(np.load(a.out)['meta']))
    err = max(meta['hermite_midpoint_err'])
    ok = err <= BAR['E2']
    print(f"E2 Hermite midpoint error of {os.path.basename(a.out)}: {err:.3e} (bar {BAR['E2']:.0e}), nodes {meta['nodes']}")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


def mode_mms(a):
    t0 = time.time()
    core_mut = a.mutate if a.mutate in ('nosrc', 'hscale', 'bcl', 'qrel', 'double') else None
    w = LD(bgm.SnapBG(SNAP).par['w'])
    star = PhantomMMS(a.R, mutate=a.mutate if a.mutate in ('nosrc', 'hscale', 'bcl', 'qrel', 'double', 'lam') else None,
                      w=w, Q=LD(Q), lam=LAM, mu=MU)
    core = B.Core(B.edges_for(a.R, a.hp), a.p, star, mutate=core_mut)
    print(f"mms550: R = {a.R} p = {a.p} P = {core.P} unknowns {core.size} mutate = {a.mutate}", flush=True)
    Ys, _ = star.ystar(core.x.ravel())
    Yn = Ys.T.reshape(core.P, core.n1, 4)
    pert = LD(1e-3) * np.sin(core.x[..., None] * np.arange(1, 5)[None, None, :] * 0.7)
    Z = np.concatenate([(Yn + pert).reshape(-1), Ys[0, :1] + LD(1e-3), Ys[3, :1] + LD(1e-3)])
    try:
        Z, hist = core.newton(Z, dbl=(a.mutate == 'double'), log=lambda *x: None)
    except RuntimeError as e:
        print(f"P1 Newton failed ({e}): the mutated system has no solution near the planted one")
        print('FAIL')
        return 1
    Y, par = core.unpack(Z)
    e_nodes = float(np.max(np.abs(Y - Yn)))
    xd, Yd = core.dense(Z, (a.dx, a.dxfar, a.rsw))
    Yst, _ = star.ystar(xd.astype(LD))
    fY = np.array(star.f(xd.astype(LD), Yd)) + star.source(xd.astype(LD))
    from scipy.interpolate import CubicHermiteSpline
    spl = CubicHermiteSpline(xd, Yd.astype(float).T, fY.astype(float).T)
    xm = 0.5 * (xd[1:] + xd[:-1])
    Ym, _ = star.ystar(xm.astype(LD))
    e_dense = float(max(np.max(np.abs(Yd - Yst)), np.max(np.abs(spl(xm).T - Ym.astype(float)))))
    ok = e_nodes <= BAR['P1_nodes'] and e_dense <= BAR['P1_dense']
    print(f"P1 planted truth (phantom constants): nodes {e_nodes:.3e} (bar {BAR['P1_nodes']:.0e}), dense and Hermite midpoints "
          f"{e_dense:.3e} (bar {BAR['P1_dense']:.0e}), last Newton |dZ| {hist[-1][2]:.2e} [{time.time() - t0:.0f}s]")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


def mode_rhs(a):
    rng = np.random.default_rng(7)
    n = 2000
    r = np.exp(rng.uniform(np.log(1e-2), np.log(100.0), n))
    psi = rng.uniform(-8, -1, n)
    u = rng.uniform(-1, 0.1, n)
    m = rng.uniform(0, 0.6, n) * np.minimum(1, r**3 / 8)
    nu = rng.uniform(-1.5, 0.1, n)
    w = float(bgm.SnapBG(SNAP).par['w'])
    wm = 1.0001 if a.mutate == 'w' else 1.0
    Qm = -1.0 if a.mutate == 'q' else 1.0
    lam_g = 0.0 if a.mutate == 'lam' else LAM
    mu_g = 0.0 if a.mutate == 'mu' else MU
    V, dV2 = bgm.make_V(LAM, MU)
    args = [np.asarray(v, dtype=LD) for v in (r, psi, u, m, nu)]
    c = lambda v: LD(v)
    fg = np.array([B.bc_arr(v, n) for v in B.GQ.rhs(*args, c(w * wm), c(Q * Qm), c(lam_g), c(mu_g))])
    fr = bgm.rhs_psi(args[0], np.vstack(args[1:]), c(w), c(Q), V, dV2)
    # rhs_psi takes LAM and MU through V and dV2, written independently of the generated side
    scale = np.maximum(np.abs(fr), 1e-3)
    e = np.max(np.abs(fg - fr) / scale, axis=1).astype(float)
    print("P2 max relative |generated - rhs_psi| per component (psi, u, m, nu) =", [f"{v:.2e}" for v in e])
    ok = e.max() <= BAR['P2']
    print(f"P2 binary128 {e.max():.3e} (bar {BAR['P2']:.0e}), mutate = {a.mutate}")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


def mode_conv(a):
    t0 = time.time()
    xs = np.unique(np.concatenate([np.linspace(B.R0, 1.0, 400), np.linspace(1.0, a.rcmp, 4000)]))
    try:
        c0, s0, Z0, _ = solve_star(a.R, a.hp, a.p, a.mutate)
    except RuntimeError as e:
        print(f"CONV550 Newton failed for the base star ({e}); mutate {a.mutate}")
        print('FAIL')
        return 1
    Y0 = eval_at(c0, Z0, xs)
    w0 = s0.w
    M0 = c0.unpack(Z0)[0][-1, -1, 2]
    out = []
    # C1: finer panels, higher order, same R (the mutation `coarse` coarsens the base star only)
    for tag, (hp, p) in (('hp/2', (a.hp / 2, a.p)), ('p+8', (a.hp, a.p + 8))):
        c1, s1, Z1, _ = solve_star(a.R, hp, p)
        Y1 = eval_at(c1, Z1, xs)
        out.append((f'C1 {tag}', float(np.max(np.abs(Y0 - Y1))), float(abs(w0 - s1.w)),
                    float(abs(M0 - c1.unpack(Z1)[0][-1, -1, 2])), BAR['C1']))
    # C2: a larger R (the tail condition acts at R and decays inward as exp(-2 k (R - r)))
    c2, s2, Z2, _ = solve_star(1.25 * a.R, a.hp, a.p)
    Y2 = eval_at(c2, Z2, xs)
    out.append(('C2 R x1.25', float(np.max(np.abs(Y0 - Y2))), float(abs(w0 - s2.w)),
                float(abs(M0 - c2.unpack(Z2)[0][-1, -1, 2])), BAR['C2']))
    k60 = xs <= 60.0
    print(f"C2 diagnostic, no bar: max|dY| on r <= 60 (the largest L of #501's cells) {float(np.max(np.abs(Y0[:, k60] - Y2[:, k60]))):.3e}")
    ok = True
    for tag, dy, dw, dm, bar in out:
        good = max(dy, dw, dm) <= bar
        ok &= good
        print(f"{tag}: max|dY| {dy:.3e}  |d omega| {dw:.3e}  |d M| {dm:.3e}  (bar {bar:.0e}) {'pass' if good else 'FAIL'}")
    print(f"CONV550 R {a.R} hp {a.hp} p {a.p} r <= {a.rcmp} mutate {a.mutate} [{time.time() - t0:.0f}s]")
    print('ok' if ok else 'FAIL')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--mode', required=True, choices=('build', 'mms', 'rhs', 'conv', 'herm'))
    ap.add_argument('--R', type=float, default=80.0)
    ap.add_argument('--p', type=int, default=16)
    ap.add_argument('--hp', type=float, default=0.25, help='panel width')
    ap.add_argument('--dx', type=float, default=5e-4)
    ap.add_argument('--dxfar', type=float, default=2e-3)
    ap.add_argument('--rsw', type=float, default=10.0)
    ap.add_argument('--rcmp', type=float, default=72.0, help='C1, C2 compare r <= rcmp (the snapshot has R = 72.43)')
    ap.add_argument('--out', default=None)
    ap.add_argument('--mutate', default=None)
    a = ap.parse_args()
    return dict(build=mode_build, mms=mode_mms, rhs=mode_rhs, conv=mode_conv, herm=mode_herm)[a.mode](a)


if __name__ == '__main__':
    sys.exit(main())
