"""Checks and runs for the independent static-star solver (indep_star529.py).

  --run=eqs                E1 E2 E3 E4: derivation checks (symbolic, then the generated module)
  --run=planted            P1 P2 P3 P4 P5: planted stars with a known answer (run first)
  --run=real --alpha=A     R1-R8: the star at central lapse A from a cold start, no snapshot read
  --run=compare --alpha=A  C1 C2 against the stored snapshot, then diagnostics D1 D2

--mutate=NAME breaks one input on purpose.  The exit code is 0 when every check passes and 1 when any check
fails; a mutated run is meant to exit 1 on the checks named in its README.  Bars are module constants, written
down before the real stars were solved.
"""
import argparse
import datetime
import json
import os
import sys

import numpy as np

import indep_star529 as S
import indep_star529_gen as G

RAW = os.path.expanduser('~/Source/negative-mass-raw/I529-rpi5')
SNAP = os.path.expanduser('~/Source/negative-mass-raw/I6-mac/stars/snap/star_a%.4f.npz')
NS = (1000, 2000, 4000, 8000)
NSC = (60, 120, 240, 480)     # mutation: levels too coarse for the extrapolation to converge
NSP = (30, 60, 120, 240)      # the same for the planted stars, which converge faster
# planted references: static phantom (eps = -1) and ordinary (eps = +1) stars of the sextic model, from the
# isotropic-coordinate code of phase2/mass_check (central amplitude and ADM mass at the stated omega)
REF = {+1: dict(w=0.75, phi_c=0.019720373, M=0.0146260), -1: dict(w=0.7603, phi_c=0.019664245, M=-0.0145805)}
PMESH = dict(R=40.0, rw=5.0, sig=3.0, hw=0.5)
BAR = dict(
    P1_phi=1e-5, P1_M=1e-4,          # relative, against the printed references
    P3_flat=1e-9,                    # relative, collocation against DOP853 single shooting
    P4_komar=1e-9, P5_rich=1e-9,     # Komar minus m(R) absolute; |R3 - R2| relative
    R1_rich=2e-10, R2_komar=1e-9,    # absolute |R3 - R2| of omega and M; Komar minus M relative
    R3_domain=5e-10, R4_mesh=5e-10,  # absolute shift of omega and M for R + 20 and for another mesh family
    R5_seed=1e-10,                   # absolute, converged perturbed seeds
    R6_law=1e-5, R6_ratio=(3.0, 5.0),  # relative first-law residual at delta = 0.00125; ratio over delta 2x
    R7a_res=1e-11, R7b_shift=1e-9,   # residual at the exactly scaled solution; shift after Newton from the unscaled seed
    R8_bvp=2e-9,                     # absolute, solve_bvp at tol 1e-10 against R3
    C=1e-8,                          # omega and M against the snapshot, absolute
    D1_frac=0.1, D1_floor=1e-10, D2=5e-9,
    M1=1e-8,                         # a mutation fires when omega or M shifts by more than this, or no convergence
)


class Run:
    def __init__(self, tag, log_dir):
        os.makedirs(log_dir, exist_ok=True)
        stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
        self.path = os.path.join(log_dir, f'{tag}_{stamp}.log')
        self.f = open(self.path, 'x')
        self.checks = []

    def log(self, s=''):
        print(s, flush=True)
        self.f.write(s + '\n')
        self.f.flush()

    def check(self, cid, ok, text):
        self.checks.append((cid, bool(ok), text))
        self.log(f'CHECK {cid} {"PASS" if ok else "FAIL"}: {text}')

    def finish(self, mutate):
        bad = [c for c, ok, _ in self.checks if not ok]
        self.log('')
        self.log('SUMMARY ' + ' '.join(f'{c}={"pass" if ok else "FAIL"}' for c, ok, _ in self.checks))
        if mutate:
            self.log(f'MUTATION {mutate}: {"FIRED on " + ",".join(bad) if bad else "NOT FIRED"}')
        else:
            self.log('ALL PASS' if not bad else f'FAILED: {",".join(bad)}')
        self.log(f'LOG {self.path}')
        self.f.close()
        return 1 if bad else 0


MUTATIONS = {
    'eqs': ('hand_q', 'kg_half', 'a2', 'gen'),
    'planted': ('bgq', 'bglam', 'komar_half', 'shoot_mu', 'n_coarse'),
    'real': ('qeps', 'lameps', 'bgq', 'bglam', 'fl_sign', 'scale_q', 'bvp_q', 'komar_half', 'rich_odd', 'r_short',
             'seed_big', 'n_coarse'),
    'compare': ('qeps', 'lameps', 'bgq', 'bglam'),
}
MUT = None     # set by main(); rich_odd extrapolates as if the error were odd in the step


def R3(vals):
    T = S.richardson(vals, b=2.0 if MUT == 'rich_odd' else 4.0)
    return T[3][-1], abs(T[3][-1] - T[2][-1])


# ------------------------------------------------------------------ derivation


def run_eqs(run, mutate):
    import time
    import sympy as sp
    import indep_star529_eqs as E
    t0 = time.time()
    f, e2, d = E.derive()
    run.log(f'derived the first-order system from the action in {time.time() - t0:.0f} s')
    out = E.check_E1(f, mutate)
    run.check('E1', all(x == 0 for x in out), f'derived minus hand form, four components: {out}')
    r2 = E.check_E2(f, d['ctx'], mutate)
    run.check('E2', r2 == 0, f'theta-theta residual after the system: {str(r2)[:120]}')
    out = E.check_E3(f, mutate)
    bad = [(k, v) for k, v in out if v != 0]
    run.check('E3', not bad, f'series residual at {len(out)} orders: {len(bad)} nonzero' + (f', first {bad[0]}' if bad else ''))
    # E4: the generated module equals the symbolic system, its Jacobian and the series coefficients
    rng = np.random.default_rng(529)
    y = [E.psi_s, E.u_s, E.m_s, E.nu_s]
    args = (E.r, *y, E.w, E.Q, E.lam, E.mu)
    fl = sp.lambdify(args, f, 'numpy')
    Jl = sp.lambdify(args, sp.Matrix(f).jacobian(y), 'numpy')
    sol, (pc, nc), _, _ = E.series(f)
    sl = sp.lambdify((pc, nc, E.w, E.Q, E.lam, E.mu), [sol[k] for k in sp.symbols('a2 m3 n2 a4 m5 n4')], 'numpy')
    worst = 0.0
    for _ in range(6):
        r_ = rng.uniform(0.2, 3.0)
        st = (r_, rng.uniform(-4.5, -3.5), rng.uniform(-0.05, 0.0), rng.uniform(0.0, 0.1), rng.uniform(-0.4, 0.4))
        pars = (rng.uniform(0.3, 0.9), rng.choice([-1, 1]) * 8 * np.pi, S.LAM0, S.MU0)
        a = np.array(G.rhs(*st, *pars), float)
        if mutate == 'gen':
            a[3] *= 1 + 1e-6
        b = np.array(fl(*st, *pars), float)
        ja = np.array(G.jac(*st, *pars), float)[:16].reshape(4, 4)
        jb = np.array(Jl(*st, *pars), float)
        sa = np.array(G.series(st[1], st[4], *pars), float)
        sb = np.array(sl(st[1], st[4], *pars), float)
        for x, z in ((a, b), (ja, jb), (sa, sb)):
            worst = max(worst, float(np.max(np.abs(x - z) / (np.abs(z) + 1e-300))))
    run.check('E4', worst <= 1e-11, f'generated rhs, jac, series against sympy at 6 random states: worst relative {worst:.1e} (bar 1e-11)')


# ------------------------------------------------------------------ planted


def planted_levels(eps, w, mutate, pc_guess=0.0197, mesh=PMESH):
    obs, oks = [], []
    for N in (NSP if MUT == 'n_coarse' else NS):
        prob, Z, ok, nF = S.solve_planted(eps, w, phic_guess=pc_guess, N=N, mutate=mutate, log=lambda s: None,
                                          **mesh)
        oks.append(ok)
        obs.append(S.observables(prob, Z) if ok else None)
    return obs, all(oks)


def flat_shoot(w, R, pc0):
    """phi_c of the flat-space (Q = 0) bubble by bisection on single shooting with DOP853."""
    from scipy.integrate import solve_ivp
    lam, mu = S.LAM0, S.MU0 * (1.001 if MUT == 'shoot_mu' else 1.0)

    def side(phic, r0=1e-6):
        def f(r, y):
            z = y[0] * y[0]
            return [y[1], -2 * y[1] / r + y[0] * (1 - w * w - lam * z + mu * z * z)]
        z = phic**2
        c = 1 - w * w - lam * z + mu * z * z
        y0 = [phic * (1 + c * r0**2 / 6), phic * c * r0 / 3]
        e1 = lambda r, y: y[0]
        e1.terminal = True
        e2 = lambda r, y: y[1]
        e2.terminal = True
        s = solve_ivp(f, [r0, R], y0, method='DOP853', rtol=1e-13, atol=1e-30, events=[e1, e2])
        return 1 if s.t_events[0].size > 0 else -1
    lo, hi = pc0 * (1 - 1e-4), pc0 * (1 + 1e-4)
    if not (side(lo) < 0 < side(hi)):
        return None
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if side(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def run_planted(run, mutate):
    for eps in (+1, -1):
        ref = REF[eps]
        run.log(f'--- planted eps={eps:+d} omega={ref["w"]}  (Lam = {S.LAM0:g}, mu = {S.MU0:.6g})')
        obs, ok = planted_levels(eps, ref['w'], mutate)
        tag = 'P1' if eps > 0 else 'P2'
        if not ok:
            run.check(tag, False, f'Newton did not converge at every level (N = {NS}); no star found')
            continue
        for key in ('phi_c', 'M', 'M_komar', 'N'):
            v = [o[key] for o in obs]
            run.log(f'  {key:8s} raw ' + ' '.join(f'{x:.12g}' for x in v))
        phi, dphi = R3([o['phi_c'] for o in obs])
        M, dM = R3([o['M'] for o in obs])
        Mk, _ = R3([o['M_komar'] for o in obs])
        run.log(f'  phi_c R3 {phi:.13f} (|R3-R2| {dphi:.1e})  M R3 {M:.13f} (|R3-R2| {dM:.1e})  Komar {Mk:.13f}')
        rp, rm = phi / ref['phi_c'] - 1, M / ref['M'] - 1
        run.check(tag, abs(rp) <= BAR['P1_phi'] and abs(rm) <= BAR['P1_M'],
                  f'eps={eps:+d}: phi_c rel {rp:.2e} (bar {BAR["P1_phi"]:g}), M rel {rm:.2e} (bar {BAR["P1_M"]:g})')
        km = 0.5 if mutate == 'komar_half' else 1.0
        run.check('P4', abs(km * Mk - M) <= BAR['P4_komar'],
                  f'eps={eps:+d}: Komar mass minus m(R) = {km * Mk - M:.2e} (bar {BAR["P4_komar"]:g})')
        run.check('P5', dphi / phi <= BAR['P5_rich'] and dM / abs(M) <= BAR['P5_rich'],
                  f'eps={eps:+d}: |R3-R2| relative phi_c {dphi / phi:.1e}, M {dM / abs(M):.1e} (bar {BAR["P5_rich"]:g})')
    # flat space: Q = 0 through the same code path, against a method that shares nothing with it
    w = REF[+1]['w']
    run.log(f'--- flat space (Q = 0), omega = {w}')
    out = []
    for N in NS:
        prob = None
        eps_flat = 0
        prob, Z, ok, nF = S.solve_planted(eps_flat, w, phic_guess=0.0197, N=N, R=30.0, rw=5.0, sig=3.0, hw=0.5,
                                          mutate=mutate, log=lambda s: None)
        out.append(S.observables(prob, Z)['phi_c'] if ok else np.nan)
    if not np.all(np.isfinite(out)):
        run.check('P3', False, 'flat-space collocation did not converge')
    else:
        pc, dpc = R3(out)
        ps = flat_shoot(w, 30.0, pc)
        if ps is None:
            run.check('P3', False, f'shooting bracket around collocation phi_c {pc:.12f} does not straddle')
        else:
            run.check('P3', abs(pc / ps - 1) <= BAR['P3_flat'],
                      f'phi_c collocation {pc:.13f} shooting {ps:.13f} rel {pc / ps - 1:.2e} (bar {BAR["P3_flat"]:g})')


# ------------------------------------------------------------------ real star


def cold_path(run, target, step=0.025):
    """Planted phantom star, then steps in the central lapse alpha to the target.  No snapshot is read."""
    prob, Z, ok, nF = S.solve_planted(-1, REF[-1]['w'], phic_guess=0.0197, N=2000, log=lambda s: None, **PMESH)
    o = S.observables(prob, Z)
    run.log(f'cold start: planted phantom star ok={ok} omega {o["omega"]:.9f} M {o["M"]:.9f} alpha_c {o["alpha_c"]:.6f}')
    a0 = o['alpha_c']
    path = list(np.arange(a0 + step, target - 1e-9, step)) + [target]
    prev = (prob, Z)
    for a in path:
        prob, Z, ok, nF = S.solve_alpha(a, prev, N=1500)
        oo = S.observables(prob, Z)
        run.log(f'  alpha {a:.4f} ok={ok} |F| {nF:.1e} omega {oo["omega"]:.9f} M {oo["M"]:.9f} R {prob.m.R:.1f}')
        if not ok:
            raise RuntimeError(f'continuation failed at alpha {a}')
        prev = (prob, Z)
    return prev


def level_values(lv):
    obs = [S.observables(p, z) for p, z, ok, nF in lv]
    return obs, all(ok for _, _, ok, _ in lv)


def star(alpha, base, bc='series1', mutate=None, mesh_kw=None, R=None, Ns=NS):
    lv, kw = S.levels(alpha, base, Ns=Ns, bc=bc, mutate=mutate, mesh_kw=mesh_kw, R=R)
    obs, ok = level_values(lv)
    return lv, kw, obs, ok


def r3(obs, key):
    return R3([o[key] for o in obs])


def bvp_polish(prob, Z, tol, mutate=None, x=None, y=None, p0=None, R=None, alpha=None):
    """solve_bvp on the derived equations; nodes from prob and Z unless x, y, p0 are given."""
    from scipy.integrate import solve_bvp
    par = S.params(-1, mutate)
    if x is None:
        Y, w = prob.split(Z)
        x, y, p0, R, alpha = prob.m.r, Y, w, prob.m.R, np.exp(0.5 * Y[3, 0])
    r0 = x[0]

    def rhs(xx, yy, pp):
        return np.array([np.broadcast_to(v, xx.shape) for v in
                         G.rhs(xx, yy[0], yy[1], yy[2], yy[3], pp[0], par['Q'], par['lam'], par['mu'])])

    def bc(ya, yb, pp):
        w = pp[0]
        c, rho = S.left_series1(ya[0], ya[3], w, par)
        k = np.sqrt(1 - w * w)
        return np.array([ya[1] - r0 * c / 3, ya[2] - 0.5 * par['Q'] * rho * r0**3 / 3, ya[3] - 2 * np.log(alpha),
                         yb[1] + k + 1 / R, yb[3] - np.log(1 - 2 * yb[2] / R)])
    sol = solve_bvp(rhs, bc, x, y, p=[p0], tol=tol, bc_tol=1e-13, max_nodes=800000)
    return sol


def first_law(run, alpha, base, kw, mutate):
    res = {}
    for dl in (0.0025, 0.00125):
        v = {}
        for sgn in (+1, -1, 0):
            _, _, obs, ok = star(alpha + sgn * dl, base, mesh_kw=kw)
            v[sgn] = {k: r3(obs, k)[0] for k in ('omega', 'M', 'N')} if ok else None
        if any(x is None for x in v.values()):
            run.check('R6', False, f'delta {dl}: a Newton solve did not converge')
            return
        dM = (v[1]['M'] - v[-1]['M']) / (2 * dl)
        dN = (v[1]['N'] - v[-1]['N']) / (2 * dl)
        eps = +1.0 if mutate == 'fl_sign' else -1.0     # the intended model is the phantom
        lhs, rhs = dM, eps * v[0]['omega'] * dN
        res[dl] = (lhs - rhs) / abs(lhs)
        run.log(f'  first law delta {dl}: dM/dalpha {lhs:.9f}  eps*omega*dN/dalpha {rhs:.9f}  rel {res[dl]:.2e}')
    ratio = res[0.0025] / res[0.00125] if res[0.00125] != 0 else np.inf
    lo, hi = BAR['R6_ratio']
    run.check('R6', abs(res[0.00125]) <= BAR['R6_law'] and lo <= ratio <= hi,
              f'dM = eps omega dN: rel residual {res[0.00125]:.2e} at delta 0.00125 (bar {BAR["R6_law"]:g}), '
              f'delta^2 ratio {ratio:.2f} (window {lo} to {hi})')


def scaling(run, alpha, base, kw, mutate, ca=2.0, cb=1.02):
    """phi -> c phi with (Q, lam, mu) -> (Q / c^2, lam / c^2, mu / c^4) leaves omega, M and the lapse unchanged."""
    lv, _ = S.levels(alpha, base, Ns=(2000,), mesh_kw=kw)
    prob, Z, ok, nF = lv[0]
    o = S.observables(prob, Z)
    proba = S.Problem(prob.m, S.params(-1, mutate, scale=ca), mode='alpha', target=alpha)
    Zs = Z.copy()
    Zs[0:prob.nY:4] += np.log(ca)
    F = proba.residual_jac(Zs, jac=False)
    run.check('R7a', np.max(np.abs(F)) <= BAR['R7a_res'],
              f'c = {ca}: scaled model at the scaled solution: max |F| {np.max(np.abs(F)):.2e} (bar {BAR["R7a_res"]:g})')
    probb = S.Problem(prob.m, S.params(-1, mutate, scale=cb), mode='alpha', target=alpha)
    Z2, ok2, nF2 = S.newton(probb, Z.copy(), maxit=60)
    if not ok2:
        run.check('R7b', False, f'c = {cb}: Newton on the scaled model from the unscaled seed did not converge '
                  f'(|F| {nF2:.1e})')
        return
    o2 = S.observables(probb, Z2)
    d = dict(omega=o2['omega'] - o['omega'], M=o2['M'] - o['M'], alpha_c=o2['alpha_c'] - o['alpha_c'],
             lnphi=np.log(o2['phi_c'] / o['phi_c']) - np.log(cb))
    run.check('R7b', all(abs(v) <= BAR['R7b_shift'] for v in d.values()),
              f'c = {cb}: ' + ' '.join(f'{k} {v:.1e}' for k, v in d.items()) + f' (bar {BAR["R7b_shift"]:g})')


def perturbed(run, alpha, lv):
    prob, Z, ok, nF = lv[2]                       # N = 4000
    o0 = S.observables(prob, Z)
    big = 0.6 if MUT == 'seed_big' else 0.02
    seeds = {f'psi+{big}': (0, big), f'psi-{big}': (0, -big), f'nu+{big}': (3, big)}
    conv, dev = 0, []
    for name, (comp, d) in seeds.items():
        Zp = Z.copy()
        Zp[comp:prob.nY:4] += d
        Zn, okn, nFn = S.newton(prob, Zp, maxit=80)
        if okn:
            on = S.observables(prob, Zn)
            dd = max(abs(on['omega'] - o0['omega']), abs(on['M'] - o0['M']))
            conv += 1
            dev.append(dd)
            run.log(f'  seed {name}: converged, |d omega, d M| {dd:.1e}')
        else:
            run.log(f'  seed {name}: no convergence, |F| {nFn:.1e}')
    run.check('R5', conv >= 2 and all(x <= BAR['R5_seed'] for x in dev),
              f'{conv} of 3 perturbed seeds converge, max shift {max(dev) if dev else np.nan:.1e} '
              f'(bar {BAR["R5_seed"]:g}, at least 2 converge)')


def run_real(run, alpha, mutate, outdir):
    base = cold_path(run, alpha)
    mut_solve = mutate in ('bgq', 'bglam', 'qeps', 'lameps')
    key = f'real_{alpha:.4f}'
    jpath = os.path.join(outdir, key + '.json')
    if mut_solve:
        clean = json.load(open(jpath))
        lv, kw, obs, ok = star(alpha, base, mutate=mutate, mesh_kw=clean['mesh'])
        # M1 passes when the mutated equations reproduce the clean star; a mutation fires when it fails
        if not ok:
            nF = lv[-1][3]
            run.check('M1', False, f'{mutate}: Newton did not converge from the clean seed (|F| {nF:.2e}); '
                      'the mutated equations have no solution near the star')
        else:
            dw = r3(obs, 'omega')[0] - clean['omega']
            dM = r3(obs, 'M')[0] - clean['M']
            run.log(f'  mutated omega {r3(obs, "omega")[0]:.12f} M {r3(obs, "M")[0]:.12f}')
            run.check('M1', abs(dw) <= BAR['M1'] and abs(dM) <= BAR['M1'],
                      f'{mutate}: shift of omega {dw:.2e}, of M {dM:.2e} (bar {BAR["M1"]:g} each)')
        json.dump(dict(alpha=alpha, mutate=mutate, converged=bool(ok),
                       omega=float(r3(obs, 'omega')[0]) if ok else None, M=float(r3(obs, 'M')[0]) if ok else None),
                  open(os.path.join(outdir, f'{key}_mut_{mutate}.json'), 'x'), indent=1)
        return
    # R1, R2: convergence in N and Komar mass
    lv, kw, obs, ok = star(alpha, base)
    run.log(f'mesh {kw}')
    if not ok:
        run.check('R1', False, 'Newton did not converge at every level')
        return
    vals = {k: r3(obs, k) for k in ('omega', 'M', 'M_komar', 'N', 'alpha_c', 'phi_c')}
    for k, (v, d) in vals.items():
        run.log(f'  {k:8s} raw ' + ' '.join(f'{o[k]:.12g}' for o in obs) + f'  R3 {v:.13g} |R3-R2| {d:.1e}')
    w, dw = vals['omega']
    M, dM = vals['M']
    run.check('R1', dw <= BAR['R1_rich'] and dM <= BAR['R1_rich'],
              f'|R3-R2| omega {dw:.1e}, M {dM:.1e} (bar {BAR["R1_rich"]:g})')
    km = 0.5 if mutate == 'komar_half' else 1.0
    run.check('R2', abs(km * vals['M_komar'][0] - M) <= BAR['R2_komar'] * max(1, abs(M)),
              f'Komar mass {km * vals["M_komar"][0]:.12f} minus m(R) {M:.12f} = {km * vals["M_komar"][0] - M:.2e} '
              f'(bar {BAR["R2_komar"]:g} relative)')
    # R3: outer radius; mesh_kw carries R, so the new R goes into it (an R argument would be overridden)
    dR = -30 if mutate == 'r_short' else 20
    _, _, obs2, ok2 = star(alpha, base, mesh_kw=dict(kw, R=kw['R'] + dR))
    if ok2:
        d = (r3(obs2, 'omega')[0] - w, r3(obs2, 'M')[0] - M)
        run.check('R3', max(abs(d[0]), abs(d[1])) <= BAR['R3_domain'],
                  f'R {dR:+d}: shift of omega {d[0]:.1e}, M {d[1]:.1e} (bar {BAR["R3_domain"]:g})')
    else:
        run.check('R3', False, f'R {dR:+d} did not converge')
    # R4: another mesh family
    kw2 = dict(kw, hw=0.4, hb=1.5, q=1.2, sig=kw['sig'] * 1.25)
    _, _, obs3, ok3 = star(alpha, base, mesh_kw=kw2, Ns=NSC if mutate == 'n_coarse' else NS)
    if ok3:
        d = (r3(obs3, 'omega')[0] - w, r3(obs3, 'M')[0] - M)
        run.check('R4', max(abs(d[0]), abs(d[1])) <= BAR['R4_mesh'],
                  f'other mesh family: shift of omega {d[0]:.1e}, M {d[1]:.1e} (bar {BAR["R4_mesh"]:g})')
    else:
        run.check('R4', False, 'other mesh family did not converge')
    perturbed(run, alpha, lv)
    first_law(run, alpha, base, kw, mutate)
    scaling(run, alpha, base, kw, mutate)
    # R8: solve_bvp, tolerance-limited, same equations, different discretization
    prob, Z, _, _ = lv[1]                                   # N = 2000
    sol = bvp_polish(prob, Z, 1e-10, mutate='bgq' if mutate == 'bvp_q' else None)
    run.check('R8', sol.status == 0 and abs(sol.p[0] - w) <= BAR['R8_bvp'] and abs(sol.y[2, -1] - M) <= BAR['R8_bvp'],
              f'solve_bvp tol 1e-10 ({sol.x.size} nodes, status {sol.status}): d omega {sol.p[0] - w:.1e}, '
              f'd M {sol.y[2, -1] - M:.1e} (bar {BAR["R8_bvp"]:g})')
    if mutate:
        return
    prob8, Z8, _, _ = lv[-1]
    Y8, _ = prob8.split(Z8)
    np.savez_compressed(os.path.join(outdir, f'{key}_N{NS[-1]}.npz'), r=prob8.m.r, Y=Y8, omega=w)
    out = dict(alpha=alpha, omega=w, M=M, M_komar=vals['M_komar'][0], N=vals['N'][0], alpha_c=vals['alpha_c'][0],
               phi_c=vals['phi_c'][0], d_omega=dw, d_M=dM, mesh={k: float(v) for k, v in kw.items()}, Ns=list(NS),
               raw={k: [float(o[k]) for o in obs] for k in ('omega', 'M', 'M_komar', 'N')})
    json.dump(out, open(jpath, 'x'), indent=1)


# ------------------------------------------------------------------ compare


def run_compare(run, alpha, mutate, outdir):
    key = f'real_{alpha:.4f}'
    mine = json.load(open(os.path.join(outdir, key + '.json')))
    snap = np.load(SNAP % alpha)
    wS, MS = float(snap['p'][0]), float(snap['y'][2, -1])
    run.log(f'snapshot {SNAP % alpha}: R {float(snap["R"]):.6f} x {snap["x"][0]:.4g}..{snap["x"][-1]:.6f} '
            f'nodes {snap["x"].size}')
    run.log(f'snapshot omega {wS:.12f} M {MS:.12f}')
    run.log(f'own      omega {mine["omega"]:.12f} M {mine["M"]:.12f}')
    dw, dM = wS - mine['omega'], MS - mine['M']
    run.log(f'snapshot minus own: omega {dw:.3e} (relative {dw / mine["omega"]:.3e}), '
            f'M {dM:.3e} (relative {dM / abs(mine["M"]):.3e})')
    # under a solve mutation C1 and C2 compare the snapshot with the mutated own star; the D bars below keep the
    # unmutated gap
    cw, cM, why = dw, dM, ''
    if mutate in ('bgq', 'bglam', 'qeps', 'lameps'):
        m = json.load(open(os.path.join(outdir, f'{key}_mut_{mutate}.json')))
        if m['converged']:
            cw, cM = wS - m['omega'], MS - m['M']
        else:
            cw = cM = np.nan
            why = ' (the mutated equations have no star near the clean one)'
    run.check('C1', abs(cw) <= BAR['C'], f'alpha {alpha}: omega snapshot minus own {cw:.3e} (bar {BAR["C"]:g} absolute){why}')
    run.check('C2', abs(cM) <= BAR['C'], f'alpha {alpha}: M snapshot minus own {cM:.3e} (bar {BAR["C"]:g} absolute){why}')
    # diagnostics: polish the snapshot on the derived equations with solve_bvp
    x, y, wp = snap['x'], snap['y'], float(snap['p'][0])
    Rs = float(snap['R'])
    ac = float(np.exp(0.5 * y[3, 0]))
    p8 = bvp_polish(None, None, 1e-8, x=x, y=y, p0=wp, R=Rs, alpha=ac, mutate=mutate)
    p10 = bvp_polish(None, None, 1e-10, x=x, y=y, p0=wp, R=Rs, alpha=ac, mutate=mutate)
    d8 = (p8.p[0] - wS, p8.y[2, -1] - MS)
    d10 = (p10.p[0] - mine['omega'], p10.y[2, -1] - mine['M'])
    run.log(f'solve_bvp from the snapshot nodes (alpha_c {ac:.6f}, R {Rs:.4f}): tol 1e-8 status {p8.status} '
            f'{p8.x.size} nodes: d omega {d8[0]:.2e} d M {d8[1]:.2e}')
    run.log(f'  tol 1e-10 status {p10.status} {p10.x.size} nodes: omega minus own {d10[0]:.2e} M minus own {d10[1]:.2e}')
    run.check('D1', p8.status == 0 and abs(d8[1]) <= max(BAR['D1_frac'] * abs(dM), BAR['D1_floor']) and
              abs(d8[0]) <= max(BAR['D1_frac'] * abs(dw), BAR['D1_floor']),
              f'polish at the snapshot tolerance leaves it in place: d omega {d8[0]:.1e}, d M {d8[1]:.1e} '
              f'(bar {BAR["D1_frac"]} of the gap or {BAR["D1_floor"]:g})')
    run.check('D2', p10.status == 0 and max(abs(d10[0]), abs(d10[1])) <= BAR['D2'],
              f'polish at tol 1e-10 lands on the own value: {max(abs(d10[0]), abs(d10[1])):.1e} (bar {BAR["D2"]:g})')
    # mutated own values against the snapshot
    if mutate:
        mp = os.path.join(outdir, f'{key}_mut_{mutate}.json')
        if os.path.exists(mp):
            m = json.load(open(mp))
            if m['converged']:
                run.log(f'mutated {mutate}: omega {m["omega"]:.12f} M {m["M"]:.12f}; versus the snapshot '
                        f'{m["omega"] - wS:.2e}, {m["M"] - MS:.2e}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True, choices=['eqs', 'planted', 'real', 'compare'])
    ap.add_argument('--alpha', type=float)
    ap.add_argument('--mutate', default=None)
    ap.add_argument('--log-dir', default=os.path.join(RAW, 'logs'))
    ap.add_argument('--out-dir', default=os.path.join(RAW, 'data'))
    a = ap.parse_args()
    if a.mutate not in (None, *MUTATIONS[a.run]):
        sys.exit(f'unknown mutation {a.mutate!r} for --run={a.run}; known: {", ".join(MUTATIONS[a.run])}')
    tag = a.run + (f'_{a.alpha:.4f}' if a.alpha else '') + (f'_mut_{a.mutate}' if a.mutate else '')
    global MUT
    MUT = a.mutate
    run = Run(tag, a.log_dir)
    run.log(f'indep_star529_run {" ".join(sys.argv[1:])}  numpy {np.__version__}')
    os.makedirs(a.out_dir, exist_ok=True)
    if a.run == 'eqs':
        run_eqs(run, a.mutate)
    elif a.run == 'planted':
        run_planted(run, a.mutate)
    elif a.run == 'real':
        run_real(run, a.alpha, a.mutate, a.out_dir)
    else:
        run_compare(run, a.alpha, a.mutate, a.out_dir)
    sys.exit(run.finish(a.mutate))


if __name__ == '__main__':
    main()
