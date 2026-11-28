#!/usr/bin/env python
"""#6: non-radial (polar) stability of compact phantom stars. Driver; the note is compact_polar.md, the output
compact_polar_output.txt (made by `report` from the raw folder).

Stars. Compact: the phantom family in the central lapse alpha_0 = 1.10, 1.20, 1.30 (|2m/r| max 0.11, 0.24, 0.38),
built by ../radial/phantom_follow.py on #10's steps (R = r_s + 30/k), BVP tolerance 1e-8 ("T8", #10's stars) and 1e-10 ("T10",
the background of the scans). Weak field: omega = 0.7603 by background.solve_star (the campaign star, the control).
Every D(gamma) is scipy's polar_solver.PolarProblem (rtol 1e-10, phi_cut 1e-9 unless a variant says otherwise): the crate
taylor_polar/ cannot build these stars (its bracket scan misses the thin-wall window, see the note).

Commands (RAW = negative-mass-raw/I6-mac, env RAW; data in RAW/data; every command that checks exits 1 on a failed check):
    stars    --out DIR --targets a,b,c         follow the family, snapshot the stars
    starrows                                    star tables (T8, T10, weak) against #10's printed rows
    verify   SPEC [--mutate=eps|omega]          verify_polar.check on T8, T10 and the IVP background, two radius sets
    dcmp     SPEC                               D on T8 against T10 at three gamma
    scan     SPEC l [--grid=CSV] [--plant=A]    real-gamma scan, resumable (scan_growing.py's rules)
    kappa    SPEC l                             kappa_eff - kappa_c table (kappa_eff.py's formulas)
    conv     SPEC l                             convergence variants (convergence.py's)
    planted  [--mutate=coarse]                  planted root and planted pair through the scan's own analysis
    minibs                                      mini_bs.py rerun against the published QNM
SPEC is a1.30 (alpha_0 = 1.30) or weak.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RADIAL = os.path.join(HERE, "..", "radial")
DG = os.path.join(HERE, "..", "dg_spectrum")
sys.path.insert(0, HERE)
sys.path.append(RADIAL)           # after HERE: `background` is the nonradial copy, identical in code to radial's
import background as B            # noqa: E402
import phantom_follow as PF       # noqa: E402  (its `import background as B` finds the module above)

RAW = os.environ.get("RAW", os.path.expanduser("~/Source/negative-mass-raw/I6-mac"))
DATA = os.path.join(RAW, "data")
SNAP = os.environ.get("CP_SNAP", os.path.join(RAW, "stars", "snap"))
EPS = -1
WEAK_W = 0.7603
STARS = [1.10, 1.20, 1.30]
RTOL, PHICUT = 1e-10, 1e-9

# ---- the declared criteria (RAW/README.md has the same numbers and the reasons) -------------------------------------
V_BAR = 7e-7             # verify_polar's residual of the weak-field star (RESULTS.md section 1: "<= 7e-7")
V_CTRL = 1e-5            # its y'' control must exceed this on tt, rr, ang_tr, KGR, KGI (weak-field phantom rows: >= 2.2e-5)
V_CTRL_EQ = ("tt", "rr", "ang_tr", "KGR", "KGI")
REACH = 1.25             # the scan reaches at least REACH x the point-mass rate (weak field: 1.25 to 1.46)
JUMP = 1.0               # max |d ln|D|| between neighbouring scan points (weak field: 0.45 to 0.49)
CTRL_D = 1e-6            # weak-field D through this driver against the stored scan, relative
CTRL_K = 1e-6            # weak-field kappa_eff table against the stored one, relative
CONV_SPREAD = 1e-3       # same-r_m spread of D over the variants (weak field: 2.6e-4)
ID_TOL = 1e-7            # kappa_eff - kappa_c = s^2/(q_int - g)
PLANT_TOL = 1e-6         # planted root recovered, relative
MINIBS = (0.119519, -5.35e-5)   # mini_bs_output.txt: sigma, to 1e-5 in the real part and 1e-5 absolute in the imaginary part
GRID = {2: (1e-3, 300.0, 100), 3: (1e-3, 300.0, 100)}
KGRID = np.logspace(-4, np.log10(150.0), 31)
CONV_GAMMAS = [1e-3, 0.03, 0.3, 1.0, 3.0, 10.0, 40.0, 137.0]
DCMP_GAMMAS = [1.0, 10.0, 100.0]


def say(*a):
    print(*a, flush=True)


def jdump(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(obj, open(path, "w"), indent=1)


# ---------------------------------------------------------------------------------------------------------------
# the stars
# ---------------------------------------------------------------------------------------------------------------
def snap_path(snapdir, alpha0):
    return os.path.join(snapdir, f"star_a{alpha0:.4f}.npz")


def cmd_stars(a):
    """phantom_follow.follow on the same steps as #10's run (h0 = hmax = 0.01), stopping at the last target."""
    targets = sorted(float(x) for x in a.targets.split(","))
    os.makedirs(a.out, exist_ok=True)
    ns = types.SimpleNamespace(resume=None, targets=a.targets, out=os.path.join(a.out, "follow.jsonl"), alpha_start=targets[0],
                               alpha_stop=targets[-1], hmax=0.01, h0=0.01, max_stars=10 ** 9, ckpt=10,
                               ckpt_path=os.path.join(a.out, "follow_ckpt.npz"), snap_dir=os.path.join(a.out, "snap"))
    t = time.time()
    st, ac, stop = PF.follow(ns)
    say(json.dumps(dict(cmd="stars", alpha_c=ac, w=st.w, N=st.N, M=st.M, stop=stop is not None, seconds=time.time() - t)))
    return 1 if stop else 0


def load_star(snapdir, alpha0):
    """the BVP star at alpha0 from its snapshot: one solve on the snapshot's own mesh and R, as phantom_follow does (tol 1e-8)"""
    guess, ac = PF.load_checkpoint(snap_path(snapdir, alpha0))
    return PF.solve_lapse(ac, EPS, guess, guess.R), ac


_cache = {}


def make_star(spec, tol=1e-8, rfac=1.0):
    """spec 'a1.30' or 'weak'. tol: the BVP tolerance (compact stars); rfac: outer radius factor (the R variant)."""
    key = (spec, tol, rfac)
    if key in _cache:
        return _cache[key]
    if spec == "weak":
        st = B.solve_star(WEAK_W, EPS) if rfac == 1.0 else B.solve_star(WEAK_W, EPS, guess=make_star(spec)[0], R=60.0 * rfac)
        ac = st.alpha_c
    else:
        a0 = float(spec[1:])
        st8, ac = load_star(SNAP, a0)
        st = st8
        if tol != 1e-8 or rfac != 1.0:
            st = PF.solve_lapse(ac, EPS, st8, st8.R * rfac, tol=tol)
    _cache[key] = (st, ac)
    return st, ac


def star_row(st, ac):
    rr = np.linspace(st.r0, st.R, 6000)
    return dict(alpha_c=ac, w=st.w, N=st.N, M=st.M, phic=st.phic, R=st.R, rs=PF.matching_radius(st), r_half=PF.half_radius(st),
                max2mr=float(np.max(np.abs(2 * st.sol.sol(rr)[2] / rr))), nmesh=st.nmesh, max_rms=st.max_res)


def problem(st, l, **kw):
    from polar_solver import PolarProblem
    return PolarProblem(st, l, **kw)


def gamma_pm(l, mabs):
    """the point-mass (Dotti-Gleiser) growth rate, (l-1) l (l+1) (l+2) / 12 / |M|"""
    return (l - 1) * l * (l + 1) * (l + 2) / 12.0 / mabs


# ---------------------------------------------------------------------------------------------------------------
# starrows: the stars against #10's printed rows
# ---------------------------------------------------------------------------------------------------------------
STORED_10 = {   # phase2/radial/RESULTS.md section 7 table and the modes table (printed digits: value, last digit's unit)
    1.10: dict(w=(0.431253, 1e-6), N=(2.0373, 1e-4), M=(-0.9504, 1e-4), max2mr=(0.110, 1e-3)),
    1.20: dict(w=(0.422999, 1e-6)),
    1.30: dict(w=(0.432827, 1e-6), N=(15.0674, 1e-4), M=(-6.5015, 1e-4), max2mr=(0.381, 1e-3)),
}


def cmd_starrows(a):
    rows, ok = {}, True
    for a0 in STARS:
        spec = f"a{a0:.2f}"
        out = {}
        for tag, tol in (("T8", 1e-8), ("T10", 1e-10)):
            st, ac = make_star(spec, tol)
            out[tag] = star_row(st, ac)
        diffs = {k: abs(out["T8"][k] - v) for k, (v, u) in STORED_10[a0].items()}
        good = all(diffs[k] <= 0.5 * u * 1.0000001 for k, (v, u) in STORED_10[a0].items())   # equal to the printed digits
        ok &= good
        out["control_vs_I10"] = dict(abs_diff=diffs, half_unit={k: 0.5 * u for k, (v, u) in STORED_10[a0].items()}, ok=good)
        rows[spec] = out
        say(f"{spec}: T8 w={out['T8']['w']:.9f} N={out['T8']['N']:.5f} M={out['T8']['M']:+.6f} max|2m/r|={out['T8']['max2mr']:.3f} R={out['T8']['R']:.1f} "
            f"rs={out['T8']['rs']:.1f} r_half={out['T8']['r_half']:.1f} nmesh={out['T8']['nmesh']} rms={out['T8']['max_rms']:.1e} | "
            f"T10 w={out['T10']['w']:.9f} M={out['T10']['M']:+.6f} nmesh={out['T10']['nmesh']} rms={out['T10']['max_rms']:.1e} | "
            f"vs #10's printed digits: {'PASS' if good else 'FAIL'} {({k: float(f'{v:.1e}') for k, v in diffs.items()})}")
    st, ac = make_star("weak")
    rows["weak"] = dict(T8=star_row(st, ac))
    r = rows["weak"]["T8"]
    say(f"weak: w={r['w']:.6f} N={r['N']:.6f} M={r['M']:+.6f} max|2m/r|={r['max2mr']:.2e} R={r['R']:.1f} rs={r['rs']:.1f}")
    jdump(os.path.join(DATA, "starrows.json"), rows)
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# verify: verify_polar's check
# ---------------------------------------------------------------------------------------------------------------
class IVPStar:
    """A solution of background.py's equations by DOP853 (rtol 1e-13) from the BVP star's central data, with the 7th-order dense
    output. It is not the BVP star (the thin wall's position is exponentially sensitive to the central data, and the tail leaves the
    decaying solution) but it solves the same equations, which is all verify_polar's identity needs, and its second derivative is
    not limited by a cubic interpolant on a mesh of 1e-2."""

    def __init__(self, st, r_end, r0=1e-4, rtol=1e-13):
        from scipy.integrate import solve_ivp
        self.w, self.eps, self.r0, self.R = st.w, st.eps, r0, r_end
        phic = st.phic
        P = phic ** 2
        zc = 1.0 / st.alpha_c ** 2
        c = B.dV2(P) - self.w ** 2 * zc
        rho_c = 0.5 * self.w ** 2 * P * zc + B.V(P)
        y0 = [np.log(phic), r0 * c / 3.0, 4 * np.pi / 3 * self.eps * rho_c * r0 ** 3, -np.log(zc)]
        sol = solve_ivp(lambda r, y: B.odes(r, y, self.w, self.eps).ravel(), (r0, r_end), y0, method="DOP853", rtol=rtol, atol=1e-30,
                        dense_output=True)
        assert sol.status == 0, sol.message
        self.sol = sol

    def bg(self, r):
        r = np.atleast_1d(r)
        y = self.sol.sol(r)
        return np.exp(y[3] / 2), 1.0 / np.sqrt(1.0 - 2 * y[2] / r), np.exp(y[0]), y[1]


SET_A = [0.3, 1.5, 3.0, 6.0]                       # verify_polar.py's own radii
SVALS = [0.05, 0.7, 5.0]                           # and s values


def wall_radii(row):
    rh = row["r_half"]
    return [0.5 * rh, rh - 4.0, rh, rh + 4.0, row["rs"]]


def run_check(star, radii, seed=0, ls=(2, 3)):
    """verify_polar.check as it stands: one rng stream over l = 2, 3 (the stored script's order)"""
    import verify_polar as V
    rng = np.random.default_rng(seed)
    out = []
    for l in ls:
        res = V.check(star, l, list(SVALS), list(radii), rng)
        good = np.array([x[3] for x in res if not x[2]])
        bad = np.array([x[3] for x in res if x[2]])
        out.append(dict(l=l, keys=list(V.keys), true_max=good.max(axis=0).tolist(), ctrl_min=bad.min(axis=0).tolist()))
    return out


def verdict(res):
    """bar on every true residual, control on the five equations that contain y''"""
    worst = max(max(r["true_max"]) for r in res)
    ctrl = min(r["ctrl_min"][r["keys"].index(k)] for r in res for k in V_CTRL_EQ)
    return dict(worst=worst, ctrl=ctrl, ok=bool(worst <= V_BAR and ctrl >= V_CTRL))


def fd_sweep(star, l, r, s, hs, seed=0):
    """a copy of verify_polar.check for ONE radius and s with the FD step as a parameter (a diagnostic, not a check): the
    residual of (tt) against h. At h = 1e-4 it must equal verify_polar.check on the same rng stream (the self-check)."""
    import verify_polar as V
    out = {}
    LLv = l * (l + 1)
    for h in hs:
        rng = np.random.default_rng(seed)
        al, a, phi, u = star.bg(np.array([r]))

        def Jh(rr, sv):
            alr, ar, phir, ur = star.bg(np.array([rr]))
            return V.J_and_h(rr, alr[0], ar[0], phir[0], ur[0], star.w, star.eps, sv, LLv, B.LAM, B.MU)
        J0, h0 = Jh(r, s); Jp, hp = Jh(r + h, s); Jm, hm = Jh(r - h, s)
        dJ = (Jp - Jm) / (2 * h); dh = (hp - hm) / (2 * h); ddh = (hp - 2 * h0 + hm) / h ** 2
        y = rng.standard_normal(6); y1 = J0 @ y; y2 = dJ @ y + J0 @ y1
        H0 = (h0 @ y, dh @ y + h0 @ y1, ddh @ y + 2 * dh @ y1 + h0 @ y2)
        vals = dict(H0=H0, H1=(s * y[0], s * y1[0], s * y2[0]), K=(y[1], y1[1], y2[1]), F=(y[2], y1[2], y2[2]),
                    G=(s * y[4], s * y1[4], s * y2[4]))
        args = [r, np.log(al[0] ** 2), np.log(a[0] ** 2), phi[0], u[0] * phi[0], s, star.w, star.eps, LLv, B.LAM, B.MU] + \
               [vals[n][k] for n in ("H0", "H1", "K", "F", "G") for k in range(3)]
        f, ft, nt = V.funcs["tt"]
        out[h] = float(abs(f(*args)) / np.max(np.abs(np.array(ft(*args), dtype=float))))
    return out


def cmd_verify(a):
    import verify_polar as V
    mut = a.mutate
    orig = V.J_and_h
    if mut == "eps":             # epsilon flipped inside J only
        V.J_and_h = lambda r, al, aa, ph, u, w, eps, s, LL, Lam, Mu: orig(r, al, aa, ph, u, w, -eps, s, LL, Lam, Mu)
    elif mut == "omega":         # omega scaled by 1.001 inside J only
        V.J_and_h = lambda r, al, aa, ph, u, w, eps, s, LL, Lam, Mu: orig(r, al, aa, ph, u, 1.001 * w, eps, s, LL, Lam, Mu)
    res = dict(spec=a.spec, mutate=mut)
    if a.spec == "weak":
        st, ac = make_star("weak")
        row = star_row(st, ac)
        bgs = {"T8": st}
    else:
        st8, ac = make_star(a.spec, 1e-8)
        st10, _ = make_star(a.spec, 1e-10)
        row = star_row(st10, ac)
        bgs = {"T8": st8, "T10": st10, "IVP": IVPStar(st10, row["rs"] + 3.0)}
    res["row"] = row
    for name, star in bgs.items():
        for tag, radii in (("A", SET_A), ("B", wall_radii(row))):
            if a.spec == "weak" and tag == "B":
                continue
            t = time.time()
            r = run_check(star, radii)
            v = verdict(r)
            res[f"{name}_{tag}"] = dict(radii=list(map(float, radii)), res=r, **v)
            say(f"{a.spec} {name} set {tag} (r = {', '.join(f'{x:.1f}' for x in radii)}): worst true {v['worst']:.2e} (bar {V_BAR:.0e}), "
                f"min control {v['ctrl']:.2e} (bar {V_CTRL:.0e}): {'PASS' if v['ok'] else 'FAIL'}  [{time.time() - t:.0f}s]")
            for o in r:
                say(f"     l={o['l']} true: " + " ".join(f"{k}={x:.1e}" for k, x in zip(o['keys'], o['true_max'])))
                say(f"         ctrl: " + " ".join(f"{k}={x:.1e}" for k, x in zip(o['keys'], o['ctrl_min'])))
    if a.spec != "weak" and mut is None:
        hs = [1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
        sw = {name: {f"{h:.0e}": v for h, v in fd_sweep(bgs[name], 2, row["r_half"], 0.05, hs).items()} for name in ("T10", "IVP")}
        res["fd_sweep"] = dict(r=row["r_half"], s=0.05, l=2, tt=sw)
        c1 = V.check(bgs["T10"], 2, [0.05], [row["r_half"]], np.random.default_rng(0))
        c2 = fd_sweep(bgs["T10"], 2, row["r_half"], 0.05, [1e-4])[1e-4]
        res["fd_selfcheck"] = float(abs(c1[0][3][0] / c2 - 1))
        say(f"fd sweep of (tt) at r = {row['r_half']:.1f}, s = 0.05, l = 2: {json.dumps(sw)}; self-check |copy/check - 1| = {res['fd_selfcheck']:.1e}")
    jdump(os.path.join(DATA, f"verify_{a.spec}" + (f"_mut_{mut}" if mut else "") + ".json"), res)
    key = "T8_A" if a.spec == "weak" else "T10_A"          # the criterion: set A on the background of the scans
    ok = res[key]["ok"]
    if mut:
        say(f"MUTATION {mut}: check {'FIRED (fails, as it must)' if not ok else 'NOT FIRED'}")
        return 0 if not ok else 1
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# dcmp: D on T8 against T10
# ---------------------------------------------------------------------------------------------------------------
def cmd_dcmp(a):
    out = dict(spec=a.spec, l=2, rows=[])
    P8 = problem(make_star(a.spec, 1e-8)[0], 2, rtol=RTOL, phi_cut=PHICUT)
    P10 = problem(make_star(a.spec, 1e-10)[0], 2, rtol=RTOL, phi_cut=PHICUT)
    out["rm"] = [P8.rm, P10.rm]
    for g in DCMP_GAMMAS:
        t = time.time()
        d8, d10 = P8.D(g), P10.D(g)
        out["rows"].append(dict(gamma=g, D_T8=d8, D_T10=d10, rel=abs(d8 / d10 - 1), same_sign=bool(np.sign(d8) == np.sign(d10))))
        say(f"{a.spec} l=2 gamma={g:g}: D(T8)={d8:+.9e} D(T10)={d10:+.9e} |T8/T10-1|={abs(d8 / d10 - 1):.2e}  r_m {P8.rm:.4f}/{P10.rm:.4f} [{time.time() - t:.0f}s]")
    jdump(os.path.join(DATA, f"dcmp_{a.spec}.json"), out)
    return 0


# ---------------------------------------------------------------------------------------------------------------
# the scan and its analysis
# ---------------------------------------------------------------------------------------------------------------
_W = {}


def _init(spec, l, tol, rtol, phi_cut):
    st, _ = make_star(spec, tol)
    _W["P"] = problem(st, l, rtol=rtol, phi_cut=phi_cut)


def _D(g):
    return g, _W["P"].D(g)


def analyze(grid, vals, Dfun):
    """sign changes of D on the grid, refined by brentq, with scan_growing.py's root-like test (|D| at the root < 1e-6 of the
    bracket's larger |D|); the largest step of ln|D|; the smallest |D|"""
    from scipy.optimize import brentq
    ch = []
    for i in range(len(grid) - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            x = brentq(Dfun, grid[i], grid[i + 1], xtol=1e-12, rtol=1e-10)
            ok = abs(Dfun(x)) < 1e-6 * max(abs(vals[i]), abs(vals[i + 1]))
            ch.append(dict(lo=float(grid[i]), hi=float(grid[i + 1]), root=float(x), root_like=bool(ok)))
    ln = np.log(np.abs(vals))
    return dict(nchg=len(ch), changes=ch, max_dln=float(np.max(np.abs(np.diff(ln)))), min_abs=float(np.min(np.abs(vals))),
                at_min=float(grid[int(np.argmin(np.abs(vals)))]), sign_first=int(np.sign(vals[0])), sign_last=int(np.sign(vals[-1])))


def cmd_scan(a):
    l, spec = a.l, a.spec
    gmin, gmax, npts = GRID[l]
    gmax = a.gmax if a.gmax else gmax
    if a.grid:
        grid = np.loadtxt(a.grid, delimiter=",", skiprows=1)[:, 0]
        grid = grid[grid <= gmax * (1 + 1e-9)]
    else:
        grid = np.logspace(np.log10(gmin), np.log10(gmax), npts)
    tol = 1e-8 if spec == "weak" else a.tol
    tag = f"{spec}_l{l}" + (f"_{a.tag}" if a.tag else "")
    os.makedirs(DATA, exist_ok=True)
    part = os.path.join(DATA, f"scan_{tag}.partial.csv")
    done = {}
    if os.path.exists(part):
        for line in open(part):
            i, g, d = line.split(",")
            done[int(i)] = float(d)
    todo = [int(i) for i in np.argsort(-grid) if int(i) not in done]
    say(f"{tag}: {len(done)} of {len(grid)} points already in the partial file, {len(todo)} to run; gamma in [{grid[0]:.4g}, {grid[-1]:.4g}], BVP tol {tol:g}")
    import multiprocessing as mp
    T0 = time.time()
    nproc = int(os.environ.get("NPROC", "2"))
    if todo:
        with mp.Pool(nproc, initializer=_init, initargs=(spec, l, tol, RTOL, PHICUT)) as pool, open(part, "a") as fp:
            for g, d in pool.imap_unordered(_D, [float(grid[i]) for i in todo], chunksize=1):
                i = int(np.argmin(np.abs(grid - g)))
                done[i] = d
                fp.write(f"{i},{grid[i]!r},{d!r}\n"); fp.flush()
                say(f"   gamma={g:.4g}: D={d:+.6e}  ({len(done)}/{len(grid)}, {time.time() - T0:.0f}s)")
    vals = np.array([done[i] for i in range(len(grid))])
    np.savetxt(os.path.join(DATA, f"scan_{tag}.csv"), np.c_[grid, vals], delimiter=",", header="gamma,D", comments="")
    _init(spec, l, tol, RTOL, PHICUT)
    P = _W["P"]
    fac = (lambda g: 1.0)
    if a.plant:
        pl = [float(x) for x in a.plant.split(",")]
        fac = (lambda g: float(np.prod([g - x for x in pl])))
    if a.mutate == "jump":                   # one point scaled by 1e3: the no-hidden-jump check must fire
        vals = vals.copy(); vals[len(vals) // 2] *= 1e3
    vp = vals * np.array([fac(g) for g in grid])
    an = analyze(grid, vp, lambda x: P.D(x) * fac(x))
    mabs = abs(P.Mext)
    gpm = gamma_pm(l, mabs)
    gmax_eff = float(grid[-1]) * (0.5 * gpm / grid[-1] if a.mutate == "gmax" else 1.0)     # the mutation: a scan that stops at 0.5 x PM
    an.update(spec=spec, l=l, tol=tol, rtol=RTOL, phi_cut=PHICUT, npts=len(grid), gmin=float(grid[0]), gmax=gmax_eff, M_ext=P.Mext, rm=P.rm,
              gamma_pm=gpm, reach=gmax_eff / gpm, plant=a.plant, mutate=a.mutate, seconds=time.time() - T0)
    jdump(os.path.join(DATA, f"scan_{tag}" + (f"_mut_{a.mutate}" if a.mutate else "") + ".json"), an)
    say(f"{tag}: r_m={P.rm:.3f} M={P.Mext:+.6f} gamma_PM={gpm:.4g} scan reaches {an['reach']:.3g} x PM; sign changes {an['nchg']}; "
        f"max |d ln|D|| = {an['max_dln']:.2f}; min|D| = {an['min_abs']:.3e} at gamma={an['at_min']:.4g}; signs {an['sign_first']:+d}..{an['sign_last']:+d}  ({time.time() - T0:.0f}s)")
    for c in an["changes"]:
        say(f"   sign change in [{c['lo']:.4g}, {c['hi']:.4g}] -> gamma = {c['root']:.8g}  root-like={c['root_like']}")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# kappa_eff
# ---------------------------------------------------------------------------------------------------------------
def kappa_funcs(l):
    import sympy as sp
    sys.path.insert(0, DG)
    import common as C
    rr = C.rs_
    cc = (l + 2) * (l - 1)
    f = 1 + 2 / rr
    psi0 = C.chi_poly(l) / (-6 + cc * rr)
    g = sp.cancel(f * sp.diff(psi0, rr) / psi0)
    gx = sp.cancel(f * sp.diff(g, rr))
    lam = sp.Rational(cc, 2); M = -1
    VZ = 2 * f * (lam ** 2 * rr ** 2 * ((lam + 1) * rr + 3 * M) + 9 * M ** 2 * (lam * rr + M)) / (rr ** 3 * (lam * rr + 3 * M) ** 2)
    defect = sp.simplify(VZ - g ** 2 - gx)
    gN, gxN, VN = (sp.lambdify(rr, z, "mpmath") for z in (g, gx, VZ))
    return gN, gxN, VN, C.numeric(l)["kappa_c"], defect


def cmd_kappa(a):
    l, spec = a.l, a.spec
    gN, gxN, VN, kc, defect = kappa_funcs(l)
    st, ac = make_star(spec, 1e-8 if spec == "weak" else 1e-10)
    P = problem(st, l, rtol=RTOL, phi_cut=PHICUT)
    Mabs = abs(P.Mext); R = P.rm / Mabs
    Gc, Gxc, Vc = float(gN(R)), float(gxN(R)), float(VN(R))
    say(f"{spec} l={l}: |M|={Mabs:.6f} r_m={P.rm:.3f} R={R:.3f} kappa_c(R)={kc(R):.6e} -g(R)={-Gc:.6e} -(l+1)/R={-(l + 1) / R:.6e} V_Z-g^2-g_x={defect}")
    rows = []
    for gam in KGRID:
        zz, sv = P.interior_zerilli(gam)
        fm = 1 - 2 * P.Mext / P.rm
        q_int = fm * zz[1] / zz[0] * Mabs
        q_ext = P.zerilli_q(gam) * Mabs
        sM = gam * Mabs

        def kap(q):
            return ((sM * sM + Vc - Gxc) - Gc * q) / (q - Gc)
        if a.mutate == "qext_sign":              # the exterior q on its growing branch
            q_ext = -q_ext
        ki, ke = kap(q_int), kap(q_ext)
        ident = sM * sM / (q_int - Gc)
        rows.append((gam, sM, q_int, q_ext, ki, ke, kc(R), sv[-1] / sv[0], ki - kc(R), ident, ki - ke))
        say(f"  gamma={gam:9.3e} (s|M|={sM:.3e}) q_int={q_int:+.6e} q_ext={q_ext:+.6e} kappa_eff={ki:+.6e} kappa_ext={ke:+.6e} "
            f"kappa_c={kc(R):+.4e} diff={ki - kc(R):+.4e} s^2/(q_int-g)={ident:+.4e} kappa_eff-kappa_ext={ki - ke:+.4e}")
    tag = f"{spec}_l{l}" + (f"_mut_{a.mutate}" if a.mutate else "")
    np.savetxt(os.path.join(DATA, f"kappa_{tag}.csv"), np.array(rows), delimiter=",",
               header="gamma,s_absM,q_int,q_ext,kappa_eff,kappa_ext,kappa_c,svratio,kappa_eff_minus_kappa_c,identity,kappa_eff_minus_kappa_ext", comments="")
    jdump(os.path.join(DATA, f"kappa_{tag}.json"), dict(spec=spec, l=l, Mabs=Mabs, rm=P.rm, R=R, kappa_c_R=float(kc(R)), minus_g=-Gc,
                                                        large_R=-(l + 1) / R, defect=str(defect), mutate=a.mutate))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# convergence variants
# ---------------------------------------------------------------------------------------------------------------
VARIANTS = {"base": dict(), "rtol 1e-12": dict(rtol=1e-12), "phi_cut 1e-12": dict(phi_cut=1e-12), "R x1.25": dict(rfac=1.25),
            "r0 = 3e-3": dict(r0=3e-3)}


def cmd_conv(a):
    spec, l = a.spec, a.l
    tol = 1e-8 if spec == "weak" else 1e-10
    probs = {}
    for k, v in VARIANTS.items():
        v = dict(v)
        rf = v.pop("rfac", 1.0)
        v.setdefault("rtol", RTOL); v.setdefault("phi_cut", PHICUT)
        probs[k] = problem(make_star(spec, tol, rf)[0], l, **v)
    path = os.path.join(DATA, f"conv_{spec}_l{l}.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            o = json.loads(line); done.add((o["variant"], o["gamma"]))
    say(f"{spec} l={l}: r_m " + ", ".join(f"{k}: {p.rm:.3f}" for k, p in probs.items()))
    with open(path, "a") as fp:
        for g in sorted(CONV_GAMMAS, reverse=True):
            for k, P in list(probs.items()) + [("q", probs["base"])]:
                if (k, g) in done:
                    continue
                t = time.time()
                if k == "q":
                    zz, _ = P.interior_zerilli(g)
                    fm = 1 - 2 * P.Mext / P.rm
                    val = [float(fm * zz[1] / zz[0]), float(P.zerilli_q(g))]
                else:
                    val = P.D(g)
                fp.write(json.dumps(dict(variant=k, gamma=g, value=val, wall=time.time() - t, rm=P.rm)) + "\n"); fp.flush()
                say(f"   {k:14s} gamma={g:7.4g}: {val}  [{time.time() - t:.0f}s]")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# planted root and pair through the scan's own analysis
# ---------------------------------------------------------------------------------------------------------------
def cmd_planted(a):
    """The scan's analysis (analyze) on the first 31 points of the compact scan grid of alpha_0 = 1.30 at l = 2 (D measured, then
    multiplied by the planted factor). P1: one planted root must be the only sign change and its refined root equal to the planted
    one. P2: a planted pair that straddles a level-1 midpoint must give no sign change at level 0 and exactly two at level 1, in the
    intervals that hold them (refine_gamma.py's rule)."""
    spec, l = "a1.30", 2
    gmin, gmax, npts = GRID[l]
    g0 = np.logspace(np.log10(gmin), np.log10(gmax), npts)[:31]
    P = problem(make_star(spec, 1e-10)[0], l, rtol=RTOL, phi_cut=PHICUT)
    cache = {}

    def D(g):
        k = round(float(g), 14)
        if k not in cache:
            cache[k] = P.D(float(g))
        return cache[k]
    d0 = np.array([D(g) for g in g0])
    say(f"planted: {len(g0)} points gamma in [{g0[0]:.3g}, {g0[-1]:.3g}], D<0 at all: {bool(np.all(d0 < 0))}")
    out = {}
    A = float(np.sqrt(g0[14] * g0[15]) * 1.03)
    an1 = analyze(g0, d0 * (g0 - A), lambda x: D(x) * (x - A))
    c1 = an1["changes"]
    ok1 = an1["nchg"] == 1 and c1[0]["lo"] < A < c1[0]["hi"] and abs(c1[0]["root"] - A) / A <= PLANT_TOL and c1[0]["root_like"]
    out["P1"] = dict(planted=A, found=c1, ok=bool(ok1))
    say(f"P1 planted root {A:.8g}: sign changes {an1['nchg']}, " + (f"root {c1[0]['root']:.10g} (relative {abs(c1[0]['root'] - A) / A:.1e}) root-like={c1[0]['root_like']}" if c1 else "none") + f"  {'PASS' if ok1 else 'FAIL'}")
    k = 20
    m = float(np.sqrt(g0[k] * g0[k + 1]))
    A1, A2 = m * 0.99, m * 1.01
    fac2 = lambda g: (g - A1) * (g - A2)
    an_l0 = analyze(g0, d0 * np.array([fac2(g) for g in g0]), lambda x: D(x) * fac2(x))
    levels = [an_l0]
    if a.mutate != "coarse":
        g1 = np.sort(np.concatenate([g0, np.sqrt(g0[:-1] * g0[1:])]))
        d1 = np.array([D(g) for g in g1])
        levels.append(analyze(g1, d1 * np.array([fac2(g) for g in g1]), lambda x: D(x) * fac2(x)))
    fin = levels[-1]
    inter = [(c["lo"], c["hi"]) for c in fin["changes"]]
    ok2 = an_l0["nchg"] == 0 and fin["nchg"] == 2 and inter[0][0] < A1 < inter[0][1] and inter[1][0] < A2 < inter[1][1] \
        and all(abs(c["root"] - A) / A <= PLANT_TOL for c, A in zip(fin["changes"], (A1, A2)))
    out["P2"] = dict(planted=[A1, A2], level0=an_l0["nchg"], finest=fin["nchg"], intervals=inter, ok=bool(ok2), mutate=a.mutate)
    say(f"P2 planted pair {A1:.8g}, {A2:.8g}: level 0 sees {an_l0['nchg']} sign changes, finest level ({len(levels) - 1}) sees {fin['nchg']}, intervals {inter}  {'PASS' if ok2 else 'FAIL'}"
        + (f"  [mutate={a.mutate}]" if a.mutate else ""))
    jdump(os.path.join(DATA, "planted" + (f"_mut_{a.mutate}" if a.mutate else "") + ".json"), out)
    ok = ok1 and ok2
    if a.mutate:
        say(f"MUTATION {a.mutate}: check {'FIRED (fails, as it must)' if not ok else 'NOT FIRED'}")
        return 0 if not ok else 1
    return 0 if ok else 1


def cmd_minibs(a):
    log = os.path.join(RAW, "logs", f"minibs_{int(time.time())}.log")
    t = time.time()
    p = subprocess.run(["nice", "-n", "10", sys.executable, os.path.join(HERE, "mini_bs.py")], capture_output=True, text=True, cwd=HERE)
    open(log, "w").write(p.stdout + p.stderr)
    line = [x for x in p.stdout.splitlines() if x.startswith("RESULT")]
    sig = None
    if line:
        import re
        mm = re.search(r"sigma = ([0-9.]+) ([+-][0-9.e+-]+) i", line[0])
        sig = (float(mm.group(1)), float(mm.group(2)))
    ok = bool(sig and abs(sig[0] - MINIBS[0]) <= 1e-5 and abs(sig[1] - MINIBS[1]) <= 1e-5)
    jdump(os.path.join(DATA, "minibs.json"), dict(sigma=sig, expected=MINIBS, ok=ok, rc=p.returncode, seconds=time.time() - t, log=os.path.basename(log)))
    say(f"mini_bs.py: rc {p.returncode}, sigma = {sig} against {MINIBS}: {'PASS' if ok else 'FAIL'}  [{time.time() - t:.0f}s]")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("stars"); p.add_argument("--out", required=True); p.add_argument("--targets", default="1.10,1.15,1.20,1.25,1.30")
    sp.add_parser("starrows")
    p = sp.add_parser("verify"); p.add_argument("spec"); p.add_argument("--mutate", default=None, choices=["eps", "omega"])
    p = sp.add_parser("dcmp"); p.add_argument("spec")
    p = sp.add_parser("scan"); p.add_argument("spec"); p.add_argument("l", type=int); p.add_argument("--grid", default=None)
    p.add_argument("--gmax", type=float, default=None); p.add_argument("--plant", default=None); p.add_argument("--tag", default=None)
    p.add_argument("--tol", type=float, default=1e-10); p.add_argument("--mutate", default=None, choices=["jump", "gmax"])
    p = sp.add_parser("kappa"); p.add_argument("spec"); p.add_argument("l", type=int); p.add_argument("--mutate", default=None, choices=["qext_sign"])
    p = sp.add_parser("conv"); p.add_argument("spec"); p.add_argument("l", type=int)
    p = sp.add_parser("planted"); p.add_argument("--mutate", default=None, choices=["coarse"])
    sp.add_parser("minibs")
    a = ap.parse_args()
    fn = dict(stars=cmd_stars, starrows=cmd_starrows, verify=cmd_verify, dcmp=cmd_dcmp, scan=cmd_scan, kappa=cmd_kappa, conv=cmd_conv,
              planted=cmd_planted, minibs=cmd_minibs)[a.cmd]
    sys.exit(fn(a))


if __name__ == "__main__":
    main()
