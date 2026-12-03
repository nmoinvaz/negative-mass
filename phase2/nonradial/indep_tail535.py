"""#535: checks of the Schwarzschild tail used as the outer condition of the star and polar solvers.

The scalar of frequency Om and multipole l on Schwarzschild (f = 1 - 2 M / r) obeys
    Phi'' + (2/r + f'/f) Phi' + [Om^2/f^2 - 1/f - l (l + 1)/(r^2 f)] Phi = 0,
so u = Phi'/Phi = -k + c1/r + c2/r^2 + ..., k = sqrt(1 - Om^2), with c1 = -(2 M k^2 - M + k)/k and c2 in
indep_polar501_bg.tail_coef.  Subcommands (each prints CHECK lines; exit 1 when a check fails, 2 on an error):

  sym      C1: series of the equation by sympy against the two coded forms (indep_polar501_bg.tail_coef, used by the
           polar solver, and indep_star529.tail_u, used by the star solver), at random complex (M, k, l).
  ricc     C2: inward Riccati integration of the equation against the truncations: the error of 'yukawa', 'true1' and
           'true2' falls as r^-1, r^-2, r^-3 and is ordered.
  ode      C3: the star solver's own ODE (generated from the action), evaluated at exterior states, against the Riccati
           form of the equation.
  jac      C4: the analytic Jacobian rows of the star's right boundary condition against central differences.
  default  B2: with the default tail the star residual and Jacobian and the polar matrix are bit-identical to commit
           6df592d.
  starbc   C5: planted mini star: the profile on a short mesh with each tail against a long mesh (R = 120, tail true2).
  scan     C6, C7: the planted mini zero against the polar outer radius L (C6) and the star's outer radius R (C7,
           the analytic exterior continues the star to L = 50) for the stored zero files.
  same     B3: a rebuilt star (npz) or zero (json) against a stored one, bit for bit.

Mutations (--mutate): sym: sym_eq (the equation's Om^2/f^2 becomes Om^2/f), msign, nok (coded forms, see tail_coef);
ricc: ric_f (f = 1 + 2 M/r in the integration), msign, nok; ode: ode_om (the Riccati with Om = 1.01 w); jac: jac_dm
(the difference quotient is taken of the msign residual); default: default_true1; scan: scan_flip (s6 shifted by 1e-4 i); same: same_ulp (one ulp added to the zero's Im s or the profile's first entry).
"""
import os
import sys
import json
import subprocess
import time
import types
import argparse
import numpy as np
from scipy.integrate import solve_ivp

import indep_star529 as S
import indep_star529_gen as G
import indep_polar501 as ip
import indep_polar501_bg as bgm

RAWD = os.path.expanduser('~/Source/negative-mass-raw')
R501 = RAWD + '/I501-rpi5'
MINI = os.environ.get('I501_MINIBS', R501 + '/data/minibs_own_star.npz')
S6 = complex(-5.35350e-5, 0.11951908)      # #6's printed mini mode
BASE = '6df592d'                           # the code before #535

BAR = dict(
    C1=1e-13,           # relative difference of a coefficient, sympy against code
    C2_c1=1e-5,         # |c1 - c1 from the integrated equation|, absolute
    C2_c2=1e-3,         # |c2 - c2 from the integrated equation|, relative to max(1, |c2|)
    C2_slope=0.3,       # |fitted slope - expected| of log err against log r, r in [R0, R1], true1 and true2
    C3=1e-9,            # |u' (star ODE) - u' (Riccati)|, absolute, exterior states with phi^2 ~ 1e-35
    C4=1e-7,            # Jacobian rows against central differences, relative to the largest entry of the row
    C5=0.1,             # profile error of true1 over that of yukawa (ratio must be below)
)
WIN = (40.0, 160.0)    # window of the slope fit and of the ordering check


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


# ---------------------------------------------------------------------------------------------------------------
# the equation, by sympy
# ---------------------------------------------------------------------------------------------------------------
def sympy_coefs(n=3, mutate=None):
    """c1 .. cn of u = -k + sum c_j x^j (x = 1/r) from the Riccati form of the equation, as sympy expressions of
    (M, k, l).  Om^2 = 1 - k^2."""
    import sympy as sp
    M, l = sp.symbols('M ell')
    k = sp.Symbol('k', positive=True)
    x = sp.Symbol('x')
    c = sp.symbols(f'c1:{n + 1}')
    f = 1 - 2 * M * x
    u = -k + sum(c[i] * x**(i + 1) for i in range(n))
    om2 = 1 - k**2
    pot = l * (l + 1) * x**2 / f + (1 / f) * (1 - om2 / (f if mutate != 'sym_eq' else 1))
    expr = -x**2 * sp.diff(u, x) + u**2 + (2 * x + 2 * M * x**2 / f) * u - pot
    ser = sp.series(sp.together(expr), x, 0, n + 1).removeO()
    sol = {}
    for j in range(0, n + 1):
        cj = sp.expand(ser.coeff(x, j)).subs(sol)
        if j == 0:
            assert sp.simplify(cj) == 0, 'order x^0 does not vanish'
            continue
        sol[c[j - 1]] = sp.factor(sp.solve(cj, c[j - 1])[0])
    return M, k, l, [sol[c[j]] for j in range(n)]


def cmd_sym(a):
    import sympy as sp
    ck = Checks()
    t0 = time.time()
    M, k, l, cs = sympy_coefs(3, a.mutate)
    print(f'sympy: c1 = {cs[0]}\n       c2 = {sp.simplify(cs[1])}   [{time.time() - t0:.1f}s]')
    fn = [sp.lambdify((M, k, l), e, 'numpy') for e in cs]
    rng = np.random.default_rng(535)
    pts = [(0.633, 0.233, 0), (-6.5015, 0.9015, 2), (-0.9504, 0.9 + 0.01j, 2), (1.2, 0.4 - 0.05j, 1), (0.1, 0.7, 0),
           (-2.0, 0.3 + 0.2j, 3), (3.0, 0.5, 2)] + [(rng.normal() * 2, 0.2 + rng.random() + 0.1j * rng.normal(),
                                                       int(rng.integers(0, 4))) for _ in range(5)]
    tm = a.mutate if a.mutate in bgm.TAIL_MUT else None
    d1 = d2 = d1s = d2s = 0.0
    for (Mv, kv, lv) in pts:
        # the star solver's form is for l = 0 and a real or complex omega: k = sqrt(1 - w^2) is passed through w
        c1, c2 = bgm.tail_coef(Mv, kv, lv, 'true2', tm)
        e1, e2 = complex(fn[0](Mv, kv, lv)), complex(fn[1](Mv, kv, lv))
        d1 = max(d1, abs(c1 - e1) / abs(e1))
        d2 = max(d2, abs(c2 - e2) / abs(e2))
        if lv == 0:
            w = np.sqrt(1 - kv * kv + 0j)
            # u(R) + k = c1/R + c2/R^2: solve for (c1, c2) from R = 1 and R = 2
            u1 = S.tail_u('true2', 1.0, Mv, w, tm) + kv
            u2 = S.tail_u('true2', 2.0, Mv, w, tm) + kv
            c2s = 2 * (u1 - 2 * u2)
            c1s = u1 - c2s
            d1s = max(d1s, abs(c1s - e1) / abs(e1))
            d2s = max(d2s, abs(c2s - e2) / abs(e2))
    ck.check('C1', max(d1, d2, d1s, d2s) <= BAR['C1'],
             f'{len(pts)} points of (M, k, l): max relative |c1 - sympy| {d1:.1e}, |c2 - sympy| {d2:.1e} (polar form), '
             f'{d1s:.1e}, {d2s:.1e} (star form, l = 0 points); bar {BAR["C1"]:g}')
    f1 = sp.simplify(cs[0] + (2 * M * k**2 - M + k) / k)
    ck.check('C1b', f1 == 0, f'sympy c1 equals -(2 M k^2 - M + k)/k (the form of #535): residual {f1}')
    return ck.finish(a.mutate)


# ---------------------------------------------------------------------------------------------------------------
# the equation, numerically
# ---------------------------------------------------------------------------------------------------------------
def riccati_u(M, Om, ell, radii, r_far=None, mutate=None):
    """Exact (to the integrator) u = Phi'/Phi of the decaying solution at the radii, integrating the Riccati form
    inward from r_far with the 'true2' tail (the error decays as exp(-2 Re k (r_far - r)))."""
    k = np.sqrt(1 - Om * Om + 0j)
    if k.real < 0:
        k = -k
    if r_far is None:
        r_far = max(radii) + 60.0 / k.real
    sg = -1.0 if mutate == 'ric_f' else 1.0

    def rhs(r, y):
        f = 1 - 2 * sg * M / r
        fp = 2 * sg * M / r**2
        return -y * y - (2 / r + fp / f) * y + ell * (ell + 1) / (r * r * f) + (1 / f) * (1 - Om * Om / f)
    c1, c2 = bgm.tail_coef(M, k, ell, 'true2')
    y0 = np.array([-k + c1 / r_far + c2 / r_far**2], dtype=complex)
    rs = np.array(sorted(radii, reverse=True))
    sol = solve_ivp(rhs, [r_far, rs[-1]], y0, method='DOP853', t_eval=rs, rtol=1e-13, atol=1e-15)
    assert sol.status == 0, sol.message
    return dict(zip(rs, sol.y[0])), k


CASES = None


def cases():
    """(name, M, Om, l): the planted mini star's two perturbation branches and background, and the real stars."""
    global CASES
    if CASES is None:
        m = bgm.OwnBG.load(MINI)
        Mm, wm = m.par['Mext'], m.par['w']
        out = [('mini bg l=0', Mm, wm, 0)]
        for tag, s in (('mini', S6),):
            out += [(f'{tag} p l=2', Mm, wm + 1j * s, 2), (f'{tag} q l=2', Mm, wm - 1j * s, 2)]
        for a, (M, w, s) in {'1.10': (-0.950398248007, 0.4312526775601, 1.441502e-4 + 0.05283095j),
                             '1.30': (-6.501539941258, 0.4328271210900, 9.926839e-5 + 0.01906807j)}.items():
            out += [(f'{a} bg l=0', M, w, 0), (f'{a} p l=2', M, w + 1j * s, 2), (f'{a} q l=2', M, w - 1j * s, 2)]
        CASES = out
    return CASES


def cmd_ricc(a):
    """c1 and c2 are the limits of r (u + k) and r^2 (u + k - c1/r); each is extrapolated from three radii R, 2R, 4R
    (the 1/r and 1/r^2 terms removed) and compared with the coded value, then the truncations' error slopes and the
    order are checked."""
    ck = Checks()
    radii = [20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 130.0, 160.0]
    big = [200.0, 400.0, 800.0, 1000.0, 2000.0, 4000.0]
    tm = a.mutate if a.mutate in bgm.TAIL_MUT else None
    for name, M, Om, ell in cases():
        ex, k = riccati_u(M, Om, ell, radii + big, mutate=a.mutate)
        g1 = lambda r: r * (ex[r] + k)
        # weights (1/3, -2, 8/3) at R, 2R, 4R remove the 1/r and 1/r^2 terms of g
        c1n = g1(1000.0) / 3 - 2 * g1(2000.0) + 8 * g1(4000.0) / 3
        c1, c2 = bgm.tail_coef(M, k, ell, 'true2', tm)
        g2 = lambda r: r * r * (ex[r] + k - c1 / r)
        c2n = g2(200.0) / 3 - 2 * g2(400.0) + 8 * g2(800.0) / 3
        d1, d2 = abs(c1n - c1), abs(c2n - c2) / max(1.0, abs(c2))
        err = {}
        for spec in ('yukawa', 'true1', 'true2'):
            e1_, e2_ = bgm.tail_coef(M, k, ell, spec, tm)
            err[spec] = np.array([abs(ex[r] - (-k + e1_ / r + e2_ / r**2)) for r in radii])
        sel = [i for i, r in enumerate(radii) if WIN[0] <= r <= WIN[1]]
        lr = np.log(np.array(radii)[sel])
        slopes = {sp_: np.polyfit(lr, np.log(err[sp_][sel]), 1)[0] for sp_ in ('true1', 'true2')}
        okslope = abs(slopes['true1'] + 2) <= BAR['C2_slope'] and abs(slopes['true2'] + 3) <= BAR['C2_slope']
        ordered = all(err['true2'][i] < err['true1'][i] for i in sel)
        ck.check(f'C2[{name}]', d1 <= BAR['C2_c1'] and d2 <= BAR['C2_c2'] and okslope and ordered,
                 f'Om = {Om:.5f}, k = {k:.4f}: c1 {c1.real:+.6f} vs numerical {c1n.real:+.6f} (|d| {d1:.1e}, bar {BAR["C2_c1"]:g}); '
                 f'c2 {c2.real:+.4f} vs {c2n.real:+.4f} (rel {d2:.1e}, bar {BAR["C2_c2"]:g}); error slopes true1 '
                 f'{slopes["true1"]:+.2f}, true2 {slopes["true2"]:+.2f} (expected -2, -3 +- {BAR["C2_slope"]}); '
                 f'|err| at r = 100 yukawa {err["yukawa"][5]:.1e} true1 {err["true1"][5]:.1e} true2 {err["true2"][5]:.1e}; '
                 f'true2 < true1 on the window {ordered}')
    return ck.finish(a.mutate)


def exterior_state(r, u, M, w):
    """Argument tuple of the generated ODE at an exterior point (m = M, nu = ln f, phi^2 = 1e-35)."""
    return (r, -40.0, u, M, np.log(1 - 2 * M / r), w, 8 * np.pi, S.LAM0, S.MU0)


def cmd_ode(a):
    ck = Checks()
    rng = np.random.default_rng(5350)
    worst = 0.0
    for _ in range(8):
        r = 30 + 100 * rng.random()
        M = rng.normal() * 3
        w = 0.3 + 0.65 * rng.random()
        u = -np.sqrt(1 - w * w) * (0.5 + rng.random())
        rhs = G.rhs(*exterior_state(r, u, M, w))
        du_star = float(np.asarray(rhs[1]))
        Om = 1.01 * w if a.mutate == 'ode_om' else w
        f = 1 - 2 * M / r
        du_ric = -u * u - (2 / r + 2 * M / r**2 / f) * u + (1 / f) * (1 - Om * Om / f)
        worst = max(worst, abs(du_star - du_ric))
    ck.check('C3', worst <= BAR['C3'], f"star solver's u' (generated from the action) against the exterior Riccati form at 8 "
             f'states: max |diff| {worst:.2e} (bar {BAR["C3"]:g})')
    return ck.finish(a.mutate)


# ---------------------------------------------------------------------------------------------------------------
# star solver: Jacobian and default path
# ---------------------------------------------------------------------------------------------------------------
def mini_problem(N=300, tail='yukawa', tmut=None, R=40.0):
    mesh = S.Mesh(N, R=R, rw=10.0, sig=3.0, hw=1e9)
    prob = S.Problem(mesh, S.params(+1, None, lam=0.0, mu=0.0), mode='omega', target=0.853087, tail=tail, tmut=tmut)
    Y = S.initial_guess(mesh, 0.853087, 0.03)
    Y[2] = 0.633 * (1 - np.exp(-mesh.r / 10.0))
    Y[3] = np.log(1 - 2 * Y[2] / mesh.r.clip(1e-3))
    Z = np.concatenate([Y.T.reshape(-1), [0.853087]])
    return prob, Z


def cmd_jac(a):
    ck = Checks()
    rng = np.random.default_rng(535)
    for tail in S.TAILS:
        prob, Z = mini_problem(tail=tail)
        Z = Z * (1 + 1e-3 * rng.normal(size=Z.size))
        F, J = prob.residual_jac(Z)
        J = J.toarray()
        # the last two rows (right boundary) and the columns they touch
        rows = [prob.size - 2, prob.size - 1]
        probm = mini_problem(tail=tail, tmut='msign' if a.mutate == 'jac_dm' and tail != 'yukawa' else None)[0]
        cols = [4 * (prob.n - 1) + j for j in range(4)] + [prob.iw]
        worst = 0.0
        for c in cols:
            h = 1e-6 * max(1.0, abs(Z[c]))
            Zp, Zm = Z.copy(), Z.copy()
            Zp[c] += h
            Zm[c] -= h
            fd = (probm.residual_jac(Zp, jac=False) - probm.residual_jac(Zm, jac=False)) / (2 * h)
            for rw in rows:
                worst = max(worst, abs(J[rw, c] - fd[rw]) / max(1e-3, np.max(np.abs(J[rw]))))
        ck.check(f'C4[{tail}]', worst <= BAR['C4'], f'right-boundary rows against central differences: max relative {worst:.2e} '
                 f'(bar {BAR["C4"]:g})')
    return ck.finish(a.mutate)


def load_base(name):
    """Module `name` as of commit BASE."""
    src = subprocess.run(['git', 'show', f'{BASE}:phase2/nonradial/{name}.py'], capture_output=True, text=True,
                         check=True).stdout
    mod = types.ModuleType('base_' + name)
    mod.__file__ = name
    exec(compile(src, f'{BASE}:{name}.py', 'exec'), mod.__dict__)
    return mod


def cmd_default(a):
    ck = Checks()
    Sb = load_base('indep_star529')
    tail = 'true1' if a.mutate == 'default_true1' else 'yukawa'
    prob, Z = mini_problem(tail=tail)
    meshb = Sb.Mesh(300, R=40.0, rw=10.0, sig=3.0, hw=1e9)
    probb = Sb.Problem(meshb, Sb.params(+1, None, lam=0.0, mu=0.0), mode='omega', target=0.853087)
    F, J = prob.residual_jac(Z)
    Fb, Jb = probb.residual_jac(Z)
    same = np.array_equal(F, Fb) and (J != Jb).nnz == 0 and np.array_equal(J.indptr, Jb.indptr)
    ck.check('B2[star]', same, f'star residual ({F.size} entries) and Jacobian ({J.nnz} stored entries) against commit {BASE}: '
             f'max |dF| {np.max(np.abs(F - Fb)):.1e}, bit-identical {same}')
    Pb = load_base('indep_polar501')
    bg = bgm.OwnBG.load(MINI)
    P = ip.Problem(bg, ell=2, N=61, L=40.0, rfar=500.0, tail=tail)
    Q = Pb.Problem(bg, ell=2, N=61, L=40.0, rfar=500.0)
    s = -5.3e-5 + 0.1195j
    A1, A2 = P.assemble(s), Q.assemble(s)
    ck.check('B2[polar]', np.array_equal(A1, A2), f'polar matrix {A1.shape} at s = {s} against commit {BASE}: max |dA| '
             f'{np.max(np.abs(A1 - A2)):.1e}, bit-identical {np.array_equal(A1, A2)}')
    return ck.finish(a.mutate)


# ---------------------------------------------------------------------------------------------------------------
# planted mini star
# ---------------------------------------------------------------------------------------------------------------
def mini_u(R, tail, N=4000, tmut=None):
    """psi, u profile of the mini star on [r0, R] (single level N: the trapezoid error is far below the tail effects)."""
    prob, Z = mini_problem(N=N, tail=tail, tmut=tmut, R=R)
    mesh = prob.m
    Y0 = bgm.OwnBG.load(MINI).spl(np.minimum(mesh.r, 59.9)).T
    Z = np.concatenate([Y0.T.reshape(-1), [0.853087]])
    Z, ok, nF = S.newton(prob, Z)
    assert ok, f'Newton failed R={R} tail={tail}: {nF}'
    Y, w = prob.split(Z)
    return mesh.r, Y, w


def cmd_starbc(a):
    ck = Checks()
    t0 = time.time()
    rr, Yr, _ = mini_u(120.0, 'true2')
    from scipy.interpolate import CubicSpline
    ref = [CubicSpline(rr, Yr[i]) for i in range(4)]
    out = {}
    for tail in S.TAILS:
        r, Y, _ = mini_u(40.0, tail, tmut=a.mutate if a.mutate in S.TAIL_MUT else None)
        err = max(np.max(np.abs(Y[1] - ref[1](r))[r > 25.0]), 0.0)
        out[tail] = (err,)
        print(f'  tail {tail}: R = 40, max |u - u_ref| over r in (25, 40]: {err:.3e}')
    ratio = out['true1'][0] / out['yukawa'][0]
    ratio2 = out['true2'][0] / out['true1'][0]
    ck.check('C5', ratio <= BAR['C5'] and ratio2 < 1.0, f'planted mini star at R = 40 against R = 120 (true2): error of true1 over '
             f'that of yukawa {ratio:.2e} (bar {BAR["C5"]:g}), of true2 over true1 {ratio2:.2e} (< 1)  [{time.time() - t0:.0f}s]')
    return ck.finish(a.mutate)


def cmd_scan(a):
    """Zero files <dir>/<tag>_<var><x>.json (indep_ownbg533.py zero --json) at x = L (polar outer radius) or x = R
    (star outer radius). tags[0] is the old tail, the others the true ones. For each true tag:
    (a) mode mono: the distance to #6's s6 does not rise with x beyond --floor; mode ratio: wherever the old tail's
        distance exceeds --res, the true tail's is at most --ratio times it (below R = L the exterior continuation
        acts and the distance is not monotone in R),
    (b) the distance is within --floor at the last x (s6 is printed to six digits, which is the floor's scale),
    (c) the spread over x, relative to the last x, is smaller than the old tail's by --factor."""
    ck = Checks()
    xs = [float(v) for v in a.x.split(',')]
    tags = a.tags.split(',')
    s6 = S6 + (1e-4j if a.mutate == 'scan_flip' else 0)
    res = {}
    for tag in tags:
        res[tag] = np.array([complex(*(lambda d: (d['s_re'], d['s_im']))(json.load(open(f'{a.dir}/{tag}_{a.var}{x:g}.json'))))
                             for x in xs])
        print(f'  {tag}: |s - s6| ' + ' '.join(f'{a.var}={x:g}: {y:.2e}' for x, y in zip(xs, np.abs(res[tag] - s6))))
        print(f'  {tag}: |s - s(last)| ' + ' '.join(f'{y:.2e}' for y in np.abs(res[tag] - res[tag][-1])[:-1]))
    spread = {t: np.max(np.abs(res[t] - res[t][-1])[:-1]) for t in tags}
    d_old = np.abs(res[tags[0]] - s6)
    for t in tags[1:]:
        d = np.abs(res[t] - s6)
        if a.mode == 'mono':
            ck.check(f'{a.id}a[{t}]', all(d[i + 1] <= max(d[i], a.floor) for i in range(len(xs) - 1)),
                     f'|s_{t} - s6| does not rise with {a.var} beyond {a.floor:g}: {" ".join(f"{y:.2e}" for y in d)}')
        else:
            sel = d_old > a.res
            ck.check(f'{a.id}a[{t}]', bool(sel.any()) and all(d[sel] <= a.ratio * d_old[sel]),
                     f'|s_{t} - s6| over |s_{tags[0]} - s6| at the {int(sel.sum())} values of {a.var} where the latter exceeds '
                     f'{a.res:g}: ' + ' '.join(f'{y:.3f}' for y in d[sel] / d_old[sel]) + f' (bar {a.ratio:g})')
        ck.check(f'{a.id}b[{t}]', d[-1] <= a.floor, f'|s_{t} - s6| at {a.var} = {xs[-1]:g}: {d[-1]:.2e} (bar {a.floor:g})')
        ck.check(f'{a.id}c[{t}]', spread[t] * a.factor <= spread[tags[0]],
                 f'spread over {a.var} of {t} {spread[t]:.2e} times {a.factor:g} <= that of {tags[0]} {spread[tags[0]]:.2e}')
    return ck.finish(a.mutate)


def cmd_same(a):
    """B3: the default path reproduces a stored file bit for bit: every array of the reference npz (--b), or the
    zero (s_re, s_im) of a reference json."""
    ck = Checks()
    if a.a.endswith('.json'):
        x, y = json.load(open(a.a)), json.load(open(a.b))
        if a.mutate == 'same_ulp':
            x['s_im'] = float(np.nextafter(x['s_im'], np.inf))
        ok = x['s_re'] == y['s_re'] and x['s_im'] == y['s_im']
        ck.check(a.id, ok, f'zero {a.a} against {a.b}: identical {ok}; s = {x["s_re"]:.12e} {x["s_im"]:+.12e}i, '
                 f'|d s| {abs(complex(x["s_re"], x["s_im"]) - complex(y["s_re"], y["s_im"])):.2e}')
    else:
        x, y = np.load(a.a), np.load(a.b)
        bad = []
        for k in y.files:
            u, v = np.array(x[k]), np.array(y[k])
            if a.mutate == 'same_ulp' and k == 'Y':
                u = u.copy()
                u.flat[0] = np.nextafter(u.flat[0], np.inf)
            if not np.array_equal(u, v):
                bad.append(k)
        ck.check(a.id, not bad, f'{a.a} against {a.b}: {len(y.files)} arrays compared, differing: {bad or "none"}')
    return ck.finish(a.mutate)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name, fn, muts in (('sym', cmd_sym, ('sym_eq',) + bgm.TAIL_MUT), ('ricc', cmd_ricc, ('ric_f',) + bgm.TAIL_MUT),
                           ('ode', cmd_ode, ('ode_om',)), ('jac', cmd_jac, ('jac_dm',)),
                           ('default', cmd_default, ('default_true1',)), ('starbc', cmd_starbc, bgm.TAIL_MUT),
                           ('scan', cmd_scan, ('scan_flip',)), ('same', cmd_same, ('same_ulp',))):
        p = sub.add_parser(name)
        p.add_argument('--mutate', default=None, choices=muts)
        if name == 'scan':
            p.add_argument('--dir', required=True)
            p.add_argument('--tags', required=True, help='comma list: the old tail first, then the true ones')
            p.add_argument('--x', required=True, help='comma list of L or R')
            p.add_argument('--var', choices=('L', 'R'), required=True)
            p.add_argument('--id', required=True)
            p.add_argument('--floor', type=float, required=True)
            p.add_argument('--factor', type=float, required=True)
            p.add_argument('--mode', choices=('mono', 'ratio'), default='mono')
            p.add_argument('--ratio', type=float, default=0.15)
            p.add_argument('--res', type=float, default=1e-7)
        if name == 'same':
            p.add_argument('--a', required=True)
            p.add_argument('--b', required=True, help='the reference')
            p.add_argument('--id', default='B3')
        p.set_defaults(f=fn)
    a = ap.parse_args()
    sys.exit(a.f(a))


if __name__ == '__main__':
    main()
