"""#533: #501's l = 2 polar solver on the backgrounds of #529's star solver.

Subcommands (each prints CHECK lines and exits 1 when a check fails, 2 on an error):

  build        regenerate #529's four levels of a star (the stored N = 8000 profile only seeds Newton), extrapolate the
               whole profile at the nodes of the coarsest level (Richardson in the step, as #529 does for omega and M),
               write it where indep_polar501_bg.Star529BG reads it, and run the profile checks X1 to X6.
  build-mini   the same for the planted Mini BS I (eps = +1, Lam = mu = 0, omega = 0.853087) with the check P1 against
               #501's own mini star.
  zero         #501's Problem on a profile file, bordered Newton from s0, compared with a reference zero.
  b1           #501's default path through its own command line against its logs, line by line.
  diff         the largest difference of A, B, u, F2 between two backgrounds at the collocation nodes.
  cmp          distance between two stored zeros against a bar, or against the shift found (A4), or printed (T1).

Mutations (--mutate): build and build-mini: qeps, lameps (1e-6 relative on Q and on Lam, the star is solved with the
wrong constants and the perturbation equations keep the right ones), rich_odd (extrapolation as if the error were odd
in the step), nonest (a wrong node subset for the finer levels).  zero: roll (profile rolled by one node), tail=flat
and tail=nolog (wrong exterior).

#535 adds the outer-condition forms (default path unchanged): build and build-mini take --tail (yukawa|true1|true2) for
the star's right boundary condition and --tmut (a wrong tail form); zero takes --robin for the scalar condition of the
polar solver, --ext for the analytic exterior of a profile file (used only for L > R) and --tmut.
"""
import os
import sys
import re
import json
import time
import argparse
import subprocess
import numpy as np

import indep_star529 as S
import indep_polar501 as ip
import indep_polar501_bg as bgm

RAWD = os.path.expanduser('~/Source/negative-mass-raw')
R529 = RAWD + '/I529-rpi5/data'
R501 = RAWD + '/I501-rpi5'
SNAP = RAWD + '/I6-mac/stars/snap/star_a%.4f.npz'
MINI = os.environ.get('I501_MINIBS', R501 + '/data/minibs_own_star.npz')
NS = (2000, 4000, 8000, 16000)      # the profile lives on the nodes of the first; #529's own levels were 1000 to 8000
NS529 = (1000, 2000, 4000, 8000)
W_MINI = 0.853087
MINI_MESH = dict(R=40.0, rw=10.0, sig=3.0, hw=1e9)

BAR = dict(
    X0_mesh=1e-12,      # stored node radius against the rebuilt mesh, relative
    X1_level=1e-9,      # omega, M, M_komar, N of each regenerated level against #529's stored value, absolute
    X2_nest=1e-12,      # node radius of a level at its stride against the coarsest level, relative
    X3_same=1e-9,       # profile omega and m(R) against #529's stored extrapolated values, absolute
    X4_prof=1e-10,      # max |order 8 - order 6| of the profile, per component, relative to max(1, max |Y_k|)
    X5_interp=1e-10,    # spline on the level-0 nodes against the extrapolated profile at the midpoints, same scale
    X6_ode=1e-7,        # ode_residual of the spline, largest component
    P1_prof=1e-8,       # planted: profile against #501's mini star at the nodes, same scale
    P2_zero=1e-7,       # planted: |s(new reader) - s(old reader)| of the mini mode
    A2=1e-6,            # |s(own) - s(#501)| at a real star
)
LOG501 = R501 + '/logs/t10/'
PAR_PHANTOM = dict(LAM=S.LAM0, MU=S.MU0, Q=S.Q_PHANTOM)
PAR_MINI = dict(LAM=0.0, MU=0.0, Q=8 * np.pi)


class Checks:
    def __init__(self):
        self.items = []

    def check(self, cid, ok, text):
        self.items.append((cid, bool(ok)))
        print(f'CHECK {cid} {"PASS" if ok else "FAIL"}: {text}', flush=True)

    def finish(self, mutate=None):
        bad = [c for c, ok in self.items if not ok]
        print('SUMMARY ' + ' '.join(f'{c}={"pass" if ok else "FAIL"}' for c, ok in self.items))
        if mutate:
            print(f'MUTATION {mutate}: {"FIRED on " + ",".join(bad) if bad else "NOT FIRED"}')
        else:
            print('ALL PASS' if not bad else 'FAILED: ' + ','.join(bad))
        return 1 if bad else 0


def save_new(path, **arrays):
    with open(path, 'xb') as f:
        np.savez_compressed(f, **arrays)


def scale_of(Y):
    return np.maximum(1.0, np.abs(Y).max(axis=1))


def profile_tableau(levels, Ns, mutate):
    """Per-level profiles at the nodes of the coarsest level, their Richardson tableau and the omega tableau.

    Level k has N_k = Ns[0] 2^k cells, so its nodes at stride 2^k are those of level 0; nonest picks the wrong subset."""
    r0 = levels[0][0].m.r
    Ys, ws, rerr, rs = [], [], [], []
    for prob, Z, ok, nF in levels:
        Y, w = prob.split(Z)
        st = prob.m.N // Ns[0]
        sl = slice(1 if (mutate == 'nonest' and st > 1) else 0, None, st)
        Ys.append(Y[:, sl])
        rs.append(prob.m.r[sl])
        ws.append(w)
    n = min(r.size for r in rs)
    Ys = [y[:, :n] for y in Ys]
    rerr = [float(np.max(np.abs(r[:n] - r0[:n]) / r0[:n])) for r in rs]
    b = 2.0 if mutate == 'rich_odd' else 4.0
    return Ys, ws, S.richardson(Ys, b=b), S.richardson(ws, b=b), rerr


def finish_profile(ck, levels, Ns, mutate, par, name, out_dir, extra):
    """Profile checks X2 to X6 shared by build and build-mini; writes the profile and the raw finest level."""
    Ys, ws, TY, Tw, rerr = profile_tableau(levels, Ns, mutate)
    r0 = levels[0][0].m.r
    ck.check('X2', max(rerr) <= BAR['X2_nest'], f'node radius of the finer levels at their stride against level 0: '
             f'max relative {max(rerr):.1e} (bar {BAR["X2_nest"]:g})')
    Y, w = TY[3][0], Tw[3][-1]
    r0 = r0[:Y.shape[1]]
    dY = np.abs(TY[3][0] - TY[2][-1]).max(axis=1) / scale_of(Y)
    ck.check('X4', dY.max() <= BAR['X4_prof'], 'profile |order 8 - order 6| per component (psi, u, m, nu) relative: '
             + ' '.join(f'{v:.1e}' for v in dY) + f' (bar {BAR["X4_prof"]:g}); omega {abs(Tw[3][-1] - Tw[2][-1]):.1e}')
    pf = os.path.join(out_dir, f'{name}.npz')
    save_new(pf, r=r0, Y=Y, omega=w, Y_o6=TY[2][-1], omega_o6=Tw[2][-1], Ns=np.array(Ns), mutate=str(mutate),
             levels_omega=np.array(ws), levels_M=np.array([y[2, -1] for y in Ys]), **extra)
    prob8, Z8 = levels[-1][0], levels[-1][1]
    Y8, w8 = prob8.split(Z8)
    pr = os.path.join(out_dir, f'{name}_raw{Ns[-1]}.npz')
    save_new(pr, r=prob8.m.r, Y=Y8, omega=w8, **extra)
    print(f'wrote {pf}\nwrote {pr}')
    if mutate == 'deg3':
        bgm.Star529BG.DEG = 3
    bg = bgm.SnapBG(pf, **par)
    assert isinstance(bg, bgm.Star529BG)
    # X5: the spline on the nodes of level 0 against the profile extrapolated from the finer levels at the nodes of
    # level 1; its odd nodes lie midway (in the mesh variable) between the nodes the spline uses
    Y1 = []
    for k in range(1, len(levels)):
        Yk, _ = levels[k][0].split(levels[k][1])
        Y1.append(Yk[:, ::2**(k - 1)])
    T1 = S.richardson(Y1, b=2.0 if mutate == 'rich_odd' else 4.0)
    Yr, r1 = T1[-1][0], levels[1][0].m.r
    e5 = np.abs(bg.spl(r1[1::2]).T - Yr[:, 1::2]).max(axis=1) / scale_of(Y)
    ck.check('X5', e5.max() <= BAR['X5_interp'], 'degree-9 spline on the level-0 nodes against the profile extrapolated '
             'from the finer levels at the midpoints, relative (psi, u, m, nu) ' + ' '.join(f'{v:.1e}' for v in e5)
             + f' (bar {BAR["X5_interp"]:g})')
    res = bgm.ode_residual(bg)
    ck.check('X6', res.max() <= BAR['X6_ode'], 'ODE residual of the spline at the node midpoints (psi, u, m, nu) '
             + ' '.join(f'{v:.2e}' for v in res) + f' (bar {BAR["X6_ode"]:g})')
    return Y, w, bg


def cmd_build(a):
    ck = Checks()
    alpha = a.alpha
    j = json.load(open(f'{R529}/real_{alpha:.4f}.json'))
    z = np.load(f'{R529}/real_{alpha:.4f}_N8000.npz')
    mesh = S.Mesh(8000, **j['mesh'])
    ck.check('X0', float(np.max(np.abs(z['r'] - mesh.r) / mesh.r)) <= BAR['X0_mesh'],
             f'stored N = 8000 radii against the rebuilt mesh: max relative {np.max(np.abs(z["r"] - mesh.r) / mesh.r):.1e}')
    prob = S.Problem(mesh, S.params(-1), mode='alpha', target=alpha)
    tl = dict(tail=a.tail, tmut=a.tmut)
    Z = np.concatenate([z['Y'].T.reshape(-1), [float(z['omega'])]])
    mkw = dict(j['mesh'])
    mkw['R'] = a.R if a.R else mkw['R'] + a.dR
    moved = bool(a.R or a.dR)
    mut = a.mutate if a.mutate in ('qeps', 'lameps') else None
    t0 = time.time()
    levels, kw = S.levels(alpha, (prob, Z), Ns=NS, mutate=mut, mesh_kw=mkw, **tl)
    print(f'levels {NS}: ok {[ok for _, _, ok, _ in levels]}, max |F| {[f"{nF:.1e}" for _, _, _, nF in levels]} [{time.time() - t0:.0f}s]')
    if not all(ok for _, _, ok, _ in levels):
        ck.check('X1', False, 'Newton did not converge at every level')
        return ck.finish(a.mutate)
    obs = [S.observables(p, zz) for p, zz, _, _ in levels]
    if not moved and mut is None and a.tail == 'yukawa':
        d, used = 0.0, [N for N in NS if N in NS529]
        for k in ('omega', 'M', 'M_komar', 'N'):
            d = max(d, max(abs(o[k] - j['raw'][k][NS529.index(N)]) for o, N in zip(obs, NS) if N in NS529))
        ck.check('X1', d <= BAR['X1_level'], f'omega, M, M_komar, N of the regenerated levels N = {used} against #529\'s stored '
                 f'values: max |diff| {d:.1e} (bar {BAR["X1_level"]:g})')
    name = a.name or f'star_{alpha:.4f}' + (f'_{a.mutate}' if a.mutate else '') + (f'_R{a.R:.2f}' if a.R else f'_dR{a.dR:+g}' if a.dR else '') + ('' if a.tail == 'yukawa' else f'_{a.tail}')
    par = dict(LAM=S.LAM0, MU=S.MU0, Q=S.Q_PHANTOM)
    Y, w, bg = finish_profile(ck, levels, NS, a.mutate, par, name, a.out_dir,
                              dict(alpha=alpha, mesh=json.dumps({k: float(v) for k, v in kw.items()}),
                                   star_const=json.dumps(S.params(-1, mut)), tail=a.tail, tmut=str(a.tmut)))
    if a.tail != 'yukawa':
        j0 = json.load(open(f'{R529}/real_{alpha:.4f}.json'))
        print(f'DIAG tail {a.tail} tmut {a.tmut}: omega {w:.13f} ({w - j0["omega"]:+.2e} from #529\'s), M(R) {Y[2, -1]:.12f} '
              f'({Y[2, -1] - j0["M"]:+.2e})')
    if mut is None and a.mutate != 'rich_odd' and a.tail == 'yukawa':
        dw, dM = abs(w - j['omega']), abs(Y[2, -1] - j['M'])
        ck.check('X3', max(dw, dM) <= BAR['X3_same'], f'profile omega {w:.13f}, m(R) {Y[2, -1]:.12f} against #529\'s '
                 f'stored extrapolated values: |d omega| {dw:.1e}, |d M| {dM:.1e} (bar {BAR["X3_same"]:g})')
    print(f'omega {w:.13f}  M {Y[2, -1]:.12f}  R {bg.par["R"]:.5f}  nodes {bg.x.size}')
    return ck.finish(a.mutate)


def cmd_build_mini(a):
    ck = Checks()
    old = bgm.OwnBG.load(MINI)
    kw = dict(MINI_MESH)
    kw['R'] = a.R
    mut = a.mutate if a.mutate in ('qeps', 'lameps') else None
    par = S.params(+1, mut, lam=0.0, mu=0.0)
    levels = []
    t0 = time.time()
    for N in NS:
        mesh = S.Mesh(N, **kw)
        prob = S.Problem(mesh, par, mode='omega', target=W_MINI, tail=a.tail, tmut=a.tmut)
        Y0 = old.spl(mesh.r).T
        Z = np.concatenate([Y0.T.reshape(-1), [W_MINI]])
        Z, ok, nF = S.newton(prob, Z)
        levels.append((prob, Z, ok, nF))
    print(f'levels {NS}: ok {[ok for _, _, ok, _ in levels]}, max |F| {[f"{nF:.1e}" for _, _, _, nF in levels]} [{time.time() - t0:.0f}s]')
    if not all(ok for _, _, ok, _ in levels):
        ck.check('X1', False, 'Newton did not converge at every level')
        return ck.finish(a.mutate)
    name = a.name or f'mini_R{a.R:g}' + (f'_{a.mutate}' if a.mutate else '') + ('' if a.tail == 'yukawa' else f'_{a.tail}')
    Y, w, bg = finish_profile(ck, levels, NS, a.mutate, PAR_MINI, name, a.out_dir,
                              dict(mesh=json.dumps(kw), star_const=json.dumps(par), tail=a.tail, tmut=str(a.tmut)))
    # P1: against #501's own mini star (solve_bvp tol 1e-10), at the nodes below the shorter of the two ends
    r = bg.x[bg.x <= min(old.par['R'], bg.par['R'])]
    Yo = old.spl(r).T
    Yn = Y[:, :r.size]
    e1 = np.abs(Yn - Yo).max(axis=1) / scale_of(Y)
    msg = ('mini profile against #501\'s own mini star at the nodes (psi, u, m, nu), relative ' + ' '.join(f'{v:.1e}' for v in e1)
           + f' (bar {BAR["P1_prof"]:g}); M {Y[2, -1]:.10f} vs {old.par["Mext"]:.10f}')
    if a.R == old.par['R'] and a.tail == 'yukawa':
        ck.check('P1', e1.max() <= BAR['P1_prof'], msg)
    else:
        # the outer condition at a different R, or of another form, changes the tail of psi and u by construction
        print(f'DIAG P1 not applied (R {a.R:g} vs #501\'s {old.par["R"]:g}, tail {a.tail}): ' + msg)
    return ck.finish(a.mutate)


def load_bg(path, const, mutate=None, tail=None, ext='yukawa', tmut=None):
    par = PAR_MINI if const == 'mini' else PAR_PHANTOM
    bg = bgm.SnapBG(path, **par)
    if tail:
        bg.tail = tail
    if ext != 'yukawa' or tmut:
        assert isinstance(bg, bgm.Star529BG), 'ext needs a Star529BG profile'
        bg.ext, bg.tmut = ext, tmut
    if mutate == 'roll':
        bg.spl = bgm.make_interp_spline(bg.x, np.roll(bg.y, 1, axis=1).T, k=bgm.Star529BG.DEG)
    return bg


RES = re.compile(r's = ([-+0-9.e]+) ([-+0-9.e]+)i')


def read_ref(path):
    if path.endswith('.json'):
        d = json.load(open(path))
        return complex(d['s_re'], d['s_im'])
    for line in open(path):
        if line.startswith('RESULT'):
            m = RES.search(line)
            return complex(float(m.group(1)), float(m.group(2)))
    raise ValueError(f'no RESULT line in {path}')


def cmd_zero(a):
    ck = Checks()
    bg = load_bg(a.bg, a.const, a.mutate, a.tail, a.ext, a.tmut)
    P = ip.Problem(bg, ell=2, N=a.N, L=a.L, rfar=a.rfar, tail=a.robin, tmut=a.tmut)
    form = '' if (a.robin, a.ext, a.tmut) == ('yukawa', 'yukawa', None) else f' robin={a.robin} ext={a.ext} tmut={a.tmut}'
    t0 = time.time()
    s, zz, hist = P.solve(a.s0)
    print(f'RESULT bg={os.path.basename(a.bg)} N={a.N} L={a.L} rfar={a.rfar} tail={bg.tail} mutate={a.mutate}{form}: '
          f's = {s.real:.12e} {s.imag:+.12e}i constraint residual {P.constraint_residual(s, zz):.2e}  [{time.time() - t0:.1f}s]')
    if a.json:
        with open(a.json, 'x') as f:
            json.dump(dict(s_re=s.real, s_im=s.imag, N=a.N, L=a.L, bg=os.path.basename(a.bg), tail=bg.tail,
                           mutate=a.mutate, robin=a.robin, ext=a.ext, tmut=a.tmut), f)
    if a.ref:
        sr = read_ref(a.ref)
        d = s - sr
        ck.check(a.id, abs(d) <= a.bar, f'|s - s_ref| = {abs(d):.3e} (d Re {d.real:+.3e}, d Im {d.imag:+.3e}) against '
                 f'{sr.real:.12e} {sr.imag:+.12e}i from {os.path.basename(a.ref)} (bar {a.bar:g})')
    if a.positive:
        ck.check(a.id + '+', s.real > 0, f'Re s = {s.real:.6e} > 0')
    return ck.finish(a.mutate if a.mutate or a.tail or a.tmut else None)


def cmd_b1(a):
    """The default path through #501's CLI, against the lines of a #501 log (all but the timing)."""
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    if a.snap:
        env['I501_SNAP'] = a.snap
    if a.mutate == 'snap2':
        # another solve_bvp run of the same star (#10's copy), which differs from #6's only in the last digits
        base = os.path.basename(a.snap or 'star_a1.3000.npz')
        env['I501_SNAP'] = f'{RAWD}/I10-rpi5/snap/{base}'
    cmd = [sys.executable, 'indep_polar501.py', '--case', 't10', '--N', str(a.N), '--L', str(a.L)]
    if a.s0:
        cmd += ['--s0', a.s0]
    out = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True).stdout.splitlines()
    ref = [ln for ln in open(a.ref).read().splitlines() if not ln.startswith('#') and ln.strip()]
    strip = lambda ln: re.sub(r'\s*\[[0-9.]+s\]\s*$', '', ln)
    new = [strip(ln) for ln in out]
    old = [strip(ln) for ln in ref]
    ck = Checks()
    ck.check(a.id, new == old, f'{len(new)} lines of the default path against {len(old)} of {os.path.basename(a.ref)}'
             + ('' if new == old else '; first difference: ' + next(f'{x!r} vs {y!r}' for x, y in zip(new + [''], old + ['']) if x != y)))
    for ln in new:
        print('   ' + ln)
    return ck.finish(a.mutate)


def cmd_diff(a):
    P = ip.Problem(load_bg(a.bg, a.const), ell=2, N=a.N, L=a.L)
    A1, B1, u1, F1 = P.A, P.B, P.u, P.F2
    bg2 = bgm.SnapBG(a.bg2)
    A2, B2, u2, F2 = bg2.arrays(P.r)
    sc = np.abs(u1).max()
    print(f'DIFF {os.path.basename(a.bg)} vs {os.path.basename(a.bg2)} at the {P.r.size} nodes of (L, N) = ({a.L}, {a.N}): '
          f'max |dA/A| {np.max(np.abs(A1 - A2) / A1):.2e}, max |dB/B| {np.max(np.abs(B1 - B2) / B1):.2e}, '
          f'max |du| / max|u| {np.max(np.abs(u1 - u2)) / sc:.2e}, max |dF2| / max F2 {np.max(np.abs(F1 - F2)) / np.max(F1):.2e}; '
          f'omega {P.w - bg2.par["w"]:+.2e}, M {P.M - bg2.par["Mext"]:+.2e}')
    return 0


def cmd_cmp(a):
    """Distance between two stored zeros (json from zero --json, or a #501 log) against a bar.

    le: |a - b| <= bar.  gt: |a - b| > |b - c| (the mutated zero moves further than the shift found).  diag: print only.
    box: the zero a lies in the box."""
    ck = Checks()
    if a.mode == 'box':
        za = read_ref(a.a)
        x0, x1, y0, y1 = (float(v) for v in a.box.split(','))
        ck.check(a.id, x0 <= za.real <= x1 and y0 <= za.imag <= y1,
                 f's = {za.real:.12e} {za.imag:+.12e}i in Re [{x0:g}, {x1:g}] x Im [{y0:g}, {y1:g}]')
        return ck.finish(a.mutate)
    za, zb = read_ref(a.a), read_ref(a.b)
    d = abs(za - zb)
    if a.mode == 'gt':
        zc = read_ref(a.c)
        base = abs(zb - zc)
        ck.check(a.id, d > base, f'|s(a) - s(b)| = {d:.3e} against the shift found |s(b) - s(c)| = {base:.3e} (ratio {d / base:.2f})')
    elif a.mode == 'le':
        ck.check(a.id, d <= a.bar, f'|s(a) - s(b)| = {d:.3e} (d Re {(za - zb).real:+.3e}, d Im {(za - zb).imag:+.3e}) (bar {a.bar:g})')
    else:
        print(f'DIAG {a.id}: |s(a) - s(b)| = {d:.3e} (d Re {(za - zb).real:+.3e}, d Im {(za - zb).imag:+.3e})')
        return 0
    return ck.finish(a.mutate)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('build')
    p.add_argument('--alpha', type=float, required=True)
    p.add_argument('--out-dir', required=True)
    p.add_argument('--name', default=None)
    p.add_argument('--dR', type=float, default=0.0, help='added to the outer radius of #529\'s mesh')
    p.add_argument('--R', type=float, default=0.0, help='outer radius of the mesh, in place of #529\'s')
    p.add_argument('--mutate', default=None, choices=('qeps', 'lameps', 'rich_odd', 'nonest', 'deg3'))
    p.add_argument('--tail', default='yukawa', choices=S.TAILS, help='right boundary condition of the star')
    p.add_argument('--tmut', default=None, choices=S.TAIL_MUT)
    p.set_defaults(f=cmd_build)
    p = sub.add_parser('build-mini')
    p.add_argument('--R', type=float, default=40.0)
    p.add_argument('--out-dir', required=True)
    p.add_argument('--name', default=None)
    p.add_argument('--mutate', default=None, choices=('qeps', 'lameps', 'rich_odd', 'nonest', 'deg3'))
    p.add_argument('--tail', default='yukawa', choices=S.TAILS, help='right boundary condition of the star')
    p.add_argument('--tmut', default=None, choices=S.TAIL_MUT)
    p.set_defaults(f=cmd_build_mini)
    p = sub.add_parser('zero')
    p.add_argument('--bg', required=True)
    p.add_argument('--const', default='phantom', choices=('phantom', 'mini'))
    p.add_argument('--N', type=int, required=True)
    p.add_argument('--L', type=float, required=True)
    p.add_argument('--rfar', type=float, default=2000.0)
    p.add_argument('--s0', type=complex, required=True)
    p.add_argument('--ref', default=None, help='a #501 log or a json written by --json')
    p.add_argument('--bar', type=float, default=BAR['A2'])
    p.add_argument('--id', default='A2')
    p.add_argument('--positive', action='store_true')
    p.add_argument('--json', default=None)
    p.add_argument('--mutate', default=None, choices=('roll',))
    p.add_argument('--tail', default=None, choices=('flat', 'nolog'))
    p.add_argument('--robin', default='yukawa', choices=ip.TAILS, help='outer condition of the polar scalar pair')
    p.add_argument('--ext', default='yukawa', choices=bgm.TAILS, help='analytic exterior of a profile file (L > R only)')
    p.add_argument('--tmut', default=None, choices=bgm.TAIL_MUT, help='wrong tail form (robin and ext)')
    p.set_defaults(f=cmd_zero)
    p = sub.add_parser('b1')
    p.add_argument('--N', type=int, required=True)
    p.add_argument('--L', type=float, required=True)
    p.add_argument('--s0', default=None)
    p.add_argument('--snap', default=None)
    p.add_argument('--ref', required=True)
    p.add_argument('--id', default='B1')
    p.add_argument('--mutate', default=None, choices=('snap2',))
    p.set_defaults(f=cmd_b1)
    p = sub.add_parser('diff')
    p.add_argument('--bg', required=True)
    p.add_argument('--bg2', required=True)
    p.add_argument('--const', default='phantom', choices=('phantom', 'mini'))
    p.add_argument('--N', type=int, required=True)
    p.add_argument('--L', type=float, required=True)
    p.set_defaults(f=cmd_diff)
    p = sub.add_parser('cmp')
    p.add_argument('--a', required=True)
    p.add_argument('--b', default=None)
    p.add_argument('--c', default=None)
    p.add_argument('--box', default=None, help='X0,X1,Y0,Y1 for --mode box')
    p.add_argument('--mode', default='le', choices=('le', 'gt', 'diag', 'box'))
    p.add_argument('--bar', type=float, default=BAR['A2'])
    p.add_argument('--id', required=True)
    p.add_argument('--mutate', default=None, choices=('identity',))
    p.set_defaults(f=cmd_cmp)
    a = ap.parse_args()
    sys.exit(a.f(a))


if __name__ == '__main__':
    main()
