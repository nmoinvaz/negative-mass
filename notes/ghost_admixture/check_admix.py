#!/usr/bin/env python3
"""Checks for admix.py and admix_analyze.py. Each exits non-zero when its check fails, and each has --mutate=NAME that
breaks one input on purpose so that it fails (see admix.md section 6 for the matrix).

    python3 check_admix.py cld         [--mutate=lapse_coeff|ham_coeff]
    python3 check_admix.py equiv       [--mutate=ghostsign_ham|ghostdrop_slice|ghostsign_slice|ghost_speed]
    python3 check_admix.py planted     [--mutate=ghostsign_ham|ghostdrop_slice] [--dx=4e-4] [--Lg=0.05] [--Bs=0.05,0.10,0.15]
    python3 check_admix.py constraint  [--mutate=ghostsign_ham|ghostsign_slice]
    python3 check_admix.py diag        [--mutate=ghostsign_ham|tpp_sign|psi_input]
    python3 check_admix.py fits        [--mutate=period|window|gamma_plant]
    python3 check_admix.py report      [--mutate=plant_gamma|plant_Delta|plant_fade|plant_tpp|plant_control|one_dx|seam_key]
    python3 check_admix.py rates       [--N=100]   (false-alarm and detection rates of the pass rules on planted data)
    python3 check_admix.py all         (every check, no mutation)

--outdir=DIR keeps the jsonl of the bisections of `planted` (replayed when present). CLD_DIR names a checkout of
choptuik-large-d at 8524d1a (default ~/Source/choptuik-large-d); its ell_collapse.py is verified by sha256 first.
The cld check shares its machinery with the code it checks (admix.py is adapted from it): it is not independent.
"""
import hashlib
import importlib.util
import json
import math
import os
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import admix  # noqa: E402
import admix_analyze as an  # noqa: E402
import admix_bisect as ab  # noqa: E402

CLD_SHA256 = "4f4b876baf08ee47c7246b3a206e6110dde0b13950e90f62009e7208476ca83e"  # solver/matter/ell_collapse.py @ 8524d1a

# declared before the runs of record
CLD_FLOOR_REL = 1e-3     # ell_collapse.py's dt floor, 1e-3 dx cfl: the run must use the same one (admix.py defaults to 1e-7)
CLD_TOL = 1e-13          # B = 0 against ell_collapse, absolute, on chi, X, Pt (the arithmetic is the same)
PLANT_REL = 5e-8         # planted hyperbola / circle: |p*(B) - exact| / exact, five times the bisection tolerance 1e-8
PLANT_TOL = 1e-8
ORDER_BAND = (1.6, 2.4)  # momentum residual: observed order from three dx
MOM_BOUND = 5e-3         # momentum residual at the finest of three dx (set from dev, see admix.md section 6)
HC_BOUND = 1e-9          # |W_N - W_G - w| / w at the horizon: the same trapezoid as the solver, so roundoff
PSI_BOUND = 1e-9         # boost-orthogonal ghost energy, relative to w, on proportional data
GAMMA_BAR = 0.01         # a planted gamma must come back with an error bar below this and cover the truth


def parse(argv):
    return dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))


def say(ok, name, msg):
    print(f"{'PASS' if ok else 'FAIL'} {name}: {msg}", flush=True)
    return ok


def load_cld():
    d = os.environ.get("CLD_DIR", os.path.expanduser("~/Source/choptuik-large-d"))
    path = os.path.join(d, "solver", "matter", "ell_collapse.py")
    with open(path, "rb") as f:
        h = hashlib.sha256(f.read()).hexdigest()
    if h != CLD_SHA256:
        raise SystemExit(f"{path} is not ell_collapse.py at 8524d1a (sha256 {h})")
    # nothing may be written into the CLD checkout: no bytecode, and numba's cache goes to a temporary directory that
    # lives as long as this process (a fresh cache also avoids loading a stale one)
    import numba
    global _CLD_CACHE
    _CLD_CACHE = tempfile.TemporaryDirectory(prefix="admix_cld_nbcache_")
    spec = importlib.util.spec_from_file_location("ell_collapse_cld", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["ell_collapse_cld"] = mod
    old = (sys.dont_write_bytecode, numba.config.CACHE_DIR)
    sys.dont_write_bytecode, numba.config.CACHE_DIR = True, _CLD_CACHE.name
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode, numba.config.CACHE_DIR = old
    return mod


# --- cld -----------------------------------------------------------------------------------------------------------
def check_cld(o):
    mut = o.get("mutate", "none")
    ec = load_cld()
    worst = 0.0
    parts = []
    for n, dx, A in ((2, 2e-3, 0.18), (3, 2e-3, 0.15)):
        Lg, rmax, t_end, cfl = 0.05, 30.0, 3.0, 0.3
        res = admix.run(A, 0.0, n=n, dx=dx, Lg=Lg, rmax=rmax, t_end=t_end, cfl=cfl, disp_tmin=1e9,
                        dt_floor_rel=CLD_FLOOR_REL, mutate=mut)
        r = ec.make_grid(dx, Lg, rmax)
        assert np.array_equal(r, res["r"])
        chi, X, Pt = ec.initial_data(r, A, 3.0, 1.0)
        pw = np.stack([r ** (n - 1), r ** -1.0, r ** (n - 2.0), r ** -2.0, r ** float(n), r ** (n + 1.0)])
        pw[1, 0] = pw[2, 0] = pw[3, 0] = 0.0
        out = ec.evolve(r, chi, X, Pt, float(n), 0, 0.0, t_end, cfl, 0.5, 0.9999, 0.01, 1e9, 0.1, 1e9, 0.0, 1, pw, 6.0,
                        CLD_FLOOR_REL * dx * cfl, 400, 0.0)
        d = max(np.abs(res["chi"][0] - chi).max(), np.abs(res["X"][0] - X).max(), np.abs(res["Pt"][0] - Pt).max())
        d = max(d, float(np.abs(res["chi"][1]).max()), float(np.abs(res["Pt"][1]).max()))
        same = res["status"] == out[0] and res["t"] == out[1]
        parts.append(f"n={n} A={A} status {res['status']}/{out[0]} t {res['t']:.6f}/{out[1]:.6f} max diff {d:.2e}")
        worst = max(worst, d if same else 1.0)
    return say(worst <= CLD_TOL, "cld", f"{'; '.join(parts)}; bound {CLD_TOL:.0e} (shared machinery, not independent)")


# --- proportional data equal one normal field ------------------------------------------------------------------------
P0_EQUIV = 0.18536889422684907  # B = 0 bisection at dx = 1e-3, Lg = 0.05, tol 1e-8 (raw I45-rpi5/dev, planted dx1e-3 log)


def check_equiv(o):
    """Ghost profile = (B / p) x normal profile makes (chi_N, chi_G) one normal field of amplitude p' with
    p'^2 = p^2 + eps_G B^2 (hyperbola for eps_G = -1, circle for +1). The same runs must end the same way: equal status
    and step count, equal t and peak. No bisection, so the check does not depend on a sharp classification boundary."""
    mut = o.get("mutate", "none")
    base = dict(n=2, dx=1e-3, Lg=0.05, rg=3.0, dg=1.0, disp_tmin=7.0)
    ok = True
    singles = {}
    for d in (-1e-3, -1e-4, 1e-4, 1e-3):
        pp = P0_EQUIV * (1.0 + d)
        r0 = admix.run(pp, 0.0, **base)
        singles[d] = (pp, r0)
    for eG, name in ((-1.0, "hyperbola"), (+1.0, "circle")):
        for B in (0.05, 0.15):
            for d, (pp, r0) in singles.items():
                p = math.sqrt(pp ** 2 - eG * B ** 2)
                r1 = admix.run(p, B, epsG=eG, mutate=mut, **base)
                same = (r1["status"] == r0["status"] and r1["nsteps"] == r0["nsteps"]
                        and abs(r1["t"] - r0["t"]) <= 1e-9 and abs(r1["peak"] - r0["peak"]) <= 1e-9)
                ok &= say(same, f"equiv {name} B={B} d={d:+.0e}",
                          f"status {r1['status']}/{r0['status']} steps {r1['nsteps']}/{r0['nsteps']} "
                          f"t {r1['t']:.9f}/{r0['t']:.9f} peak {r1['peak']:.9f}/{r0['peak']:.9f}")
    return ok


# --- planted hyperbola and circle ------------------------------------------------------------------------------------
def pstar(B, epsG, cfg, lo, hi, path):
    ev = ab.Evaluator(B, cfg, path)
    lo, hi = ab.bisect(ev, lo, hi, PLANT_TOL, log=lambda s: None)
    return 0.5 * (lo + hi), ev


def check_planted(o):
    mut = o.get("mutate", "none")
    dx, Lg = float(o.get("dx", 4e-4)), float(o.get("Lg", 0.05))
    Bs = tuple(float(x) for x in o.get("Bs", "0.05,0.10,0.15").split(","))
    outdir = o.get("outdir", "")
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    base = dict(n=2, dx=dx, Lg=Lg, rg=3.0, dg=1.0, mutate=mut, disp_tmin=7.0)
    # a ghost-only mutation cannot act at B = 0 (the ghost field is zero), so the B = 0 bisection is shared
    base0 = dict(base, mutate=mut if mut in ("lapse_coeff", "ham_coeff") else "none")

    def path(tag, m=mut):
        return os.path.join(outdir, f"planted_{tag}_dx{dx:g}_{m}.jsonl") if outdir else None

    ok = True
    p0, _ = pstar(0.0, -1.0, dict(base0, epsG=-1.0), 0.1, 0.4, path("B0", base0["mutate"]))
    print(f"  B=0 p*0 = {p0!r}", flush=True)
    for name, eG, lo, hi, exact in (
            ("hyperbola", -1.0, 0.1, 0.5, lambda B: math.sqrt(p0 ** 2 + B ** 2)),
            ("circle", +1.0, 0.02, 0.25, lambda B: math.sqrt(p0 ** 2 - B ** 2))):
        for B in Bs:
            ps, _ = pstar(B, eG, dict(base, epsG=eG), lo, hi, path(f"{name}{B:g}"))
            ex = exact(B)
            rel = abs(ps - ex) / ex
            ok &= say(rel <= PLANT_REL, f"planted {name} B={B}", f"p* {ps:.10f} exact {ex:.10f} rel {rel:.2e} bound {PLANT_REL:.0e}")
    return ok


# --- momentum constraint residual -------------------------------------------------------------------------------------
def residual_at(dx, mut, p=0.12, B=0.06, t_end=4.0):
    res = admix.run(p, B, n=2, dx=dx, Lg=0.05, t_end=t_end, disp_tmin=1e9, mutate=mut, res_stride=1)
    return res["resmax"], res["status"], res["nsteps"]


def check_constraint(o):
    mut = o.get("mutate", "none")
    dxs = (4e-3, 2e-3, 1e-3)
    vals = []
    for dx in dxs:
        v, st, ns = residual_at(dx, mut)
        vals.append(v)
        print(f"  dx {dx:g} residual {v:.3e} status {st} steps {ns}", flush=True)
    o1 = math.log2(vals[0] / vals[1]) if vals[1] > 0 else float("nan")
    o2 = math.log2(vals[1] / vals[2]) if vals[2] > 0 else float("nan")
    ok_order = all(ORDER_BAND[0] <= x <= ORDER_BAND[1] for x in (o1, o2))
    ok_bound = vals[2] <= MOM_BOUND
    say(ok_order, "constraint order", f"observed {o1:.2f}, {o2:.2f} band {ORDER_BAND}")
    say(ok_bound, "constraint bound", f"finest residual {vals[2]:.3e} bound {MOM_BOUND:.0e}")
    return ok_order and ok_bound


# --- horizon diagnostics on planted data -----------------------------------------------------------------------------
def check_diag(o):
    mut = o.get("mutate", "none")
    p0 = 0.18503
    B = 0.10
    ps = math.sqrt(p0 ** 2 + B ** 2)
    p = ps * 1.05
    res = admix.run(p, B, n=2, dx=1e-3, Lg=0.05, rg=3.0, dg=1.0, mutate=mut if mut in admix.MUT else "none", disp_tmin=1e9)
    ok = True
    reached = 0
    for k in range(len(res["cfg"]["thr"])):
        h = admix.horizon_diag(res, k)
        if h is None:
            continue
        reached += 1
        exp = B ** 2 / (p ** 2 - B ** 2)
        rat = abs(h["ratio"] - exp) / exp
        psi = h["Wpsi"] / h["wR"]
        ok &= say(abs(h["hc"]) <= HC_BOUND, f"diag hc thr {h['thr']}", f"{h['hc']:.2e} bound {HC_BOUND:.0e}")
        ok &= say(rat <= 1e-9, f"diag ratio thr {h['thr']}", f"{h['ratio']:.6f} exact B^2/(p^2-B^2) {exp:.6f} rel {rat:.2e}")
        ok &= say(psi <= PSI_BOUND, f"diag psi thr {h['thr']}", f"W_psi/w {psi:.2e} bound {PSI_BOUND:.0e}")
        ok &= say(abs(h["tb"] - B / p) <= 1e-6, f"diag tb thr {h['thr']}", f"{h['tb']:.8f} exact {B / p:.8f}")
        ok &= say(h["tpp"] > 0, f"diag Tpp sign thr {h['thr']}", f"{h['tpp']:.3e}")
    ok &= say(reached >= 1, "diag threshold reached", f"{reached} of {len(res['cfg']['thr'])}, status {res['status']}")
    ok &= check_tpp_synthetic(mut)
    ok &= check_psi_synthetic(mut)
    return ok


def check_tpp_synthetic(mut):
    """T_++ on hand-made snapshots: a normal pulse with dphi_+ = 0.2 and a ghost pulse with dphi_+ = 0.5 at a = 2 gives
    T_++ = (0.2^2 - 0.5^2) / 4 < 0 (a throat); with the ghost pulse at 0.1 it is > 0 (a horizon). mutate=tpp_sign
    builds the snapshots with the ghost sign flipped in the config."""
    ok = True
    n, N = 2, 400
    r = np.linspace(0.0, 4.0, N)
    for gp, want in ((0.5, -1), (0.1, +1)):
        m = np.clip(r / 2.0, 0.0, 1.0)  # m reaches 1 at r = 2
        a = np.full(N, 2.0)
        snap = np.zeros((1, 9, N))
        snap[0, 1] = 0.1  # X_N
        snap[0, 2] = 0.1  # Pt_N: (Pt + X) / a = 0.1
        snap[0, 4] = gp / 2.0
        snap[0, 5] = gp / 2.0
        snap[0, 6] = a
        snap[0, 8] = m
        res = dict(snap_ok=np.array([1]), snap=snap, snap_t=np.array([1.0]), r=r, n=n,
                   cfg=dict(thr=(0.99,), epsG=(+1.0 if mut == "tpp_sign" else -1.0)))
        h = admix.horizon_diag(res, 0)
        exp = (0.2 ** 2 - gp ** 2) / 4.0 * 1.0
        ok &= say(np.sign(h["tpp"]) == want and abs(h["tpp"] - exp) <= 1e-12, f"diag Tpp synthetic ghost {gp}",
                  f"T_++ {h['tpp']:.6f} expected {exp:.6f}")
    return ok


def check_psi_synthetic(mut):
    """Boost projection on a snapshot with known content: normal field X_N = f only, ghost = tb0 (X_N, 0) + (0, g), so
    the remainder psi = (0, g) is orthogonal to the normal field by construction and tb = tb0, W_psi = int wt g^2.
    The expected values come from scipy.integrate.quad, not from the trapezoid sum of horizon_diag.
    mutate=psi_input builds the ghost with 1.1 tb0."""
    from scipy.integrate import quad
    n, N, tb0 = 2, 4001, 0.6
    r = np.linspace(0.0, 4.0, N)
    f = lambda x: math.exp(-((x - 1.0) / 0.4) ** 2)
    g = lambda x: 0.3 * math.exp(-((x - 1.2) / 0.3) ** 2)
    a = 2.0
    wt = lambda x: 2.0 * x ** n / a ** 2
    R = r[int(np.argmax(np.clip(r / 2.0, 0.0, 1.0) >= 0.99))]
    WN_x = quad(lambda x: wt(x) * f(x) ** 2, 0.0, R, epsabs=0, epsrel=1e-12, limit=200)[0]
    Wpsi_x = quad(lambda x: wt(x) * g(x) ** 2, 0.0, R, epsabs=0, epsrel=1e-12, limit=200)[0]
    snap = np.zeros((1, 9, N))
    snap[0, 1] = [f(x) for x in r]
    snap[0, 4] = tb0 * (1.1 if mut == "psi_input" else 1.0) * snap[0, 1]
    snap[0, 5] = [g(x) for x in r]
    snap[0, 6] = a
    snap[0, 8] = np.clip(r / 2.0, 0.0, 1.0)
    res = dict(snap_ok=np.array([1]), snap=snap, snap_t=np.array([1.0]), r=r, n=n, cfg=dict(thr=(0.99,), epsG=-1.0))
    h = admix.horizon_diag(res, 0)
    ok = say(abs(h["WN"] - WN_x) <= 1e-5 * WN_x, "diag psi synthetic W_N", f"{h['WN']:.8e} quad {WN_x:.8e}")
    ok &= say(abs(h["tb"] - tb0) <= 1e-5, "diag psi synthetic tb", f"{h['tb']:.8f} exact {tb0}")
    ok &= say(abs(h["Wpsi"] - Wpsi_x) <= 1e-5 * Wpsi_x, "diag psi synthetic W_psi", f"{h['Wpsi']:.8e} quad {Wpsi_x:.8e}")
    return ok


# --- estimators on planted data ---------------------------------------------------------------------------------------
def plant_ladder(expo, Delta, gam, amp, phase, noise, seed, decades=5.2, per_decade=2.5):
    """q = 0.7 delta^expo (1 + amp cos(2 pi ln delta / P + phase)) with multiplicative noise, P = Delta / gam,
    delta = 10^-1.6 down by 0.4 decades per point."""
    rng = np.random.default_rng(seed)
    x = -math.log(10.0) * (1.6 + np.arange(0, int(decades * per_decade) + 1) / per_decade)
    delta = np.exp(x)
    q = 0.7 * delta ** expo * (1.0 + amp * np.cos(2 * math.pi * x * gam / Delta + phase))
    return delta, q * np.exp(noise * rng.standard_normal(len(q)))


def check_fits(o):
    mut = o.get("mutate", "none")
    ok = True
    Delta = an.REF[2]["Delta"]
    gam = an.REF[2]["gamma"]
    gplant = gam * (1.1 if mut == "gamma_plant" else 1.0)
    s_true = 2 * abs(an.REF[2]["mu"]) * gam
    per_fit = Delta / gam * (1.3 if mut == "period" else 1.0)
    for seed in (1, 2, 3):  # gamma from rho ~ delta^(-2 gamma), 4 % wiggle, noise 5e-4
        delta, rho = plant_ladder(-2 * gplant, Delta, gam, 0.04, 0.3 * seed, 5e-4, seed)
        if mut == "window":
            k = delta >= 1e-3
            delta, rho = delta[k], rho[k]
        f = an.fit_gamma(delta, rho, per_fit)
        cover = abs(f["gamma"] - gam) <= f["err"] + 1e-12
        ok &= say(cover and f["err"] <= GAMMA_BAR, f"fits gamma seed {seed}",
                  f"fit {f['gamma']:.5f} +- {f['err']:.5f} (se {f['se']:.5f}, spread {f['spread']:.5f}) truth {gam:.5f} "
                  f"over {f['decades']:.1f} decades")
    for seed in (4, 5, 6):  # fade slope 2 |mu| gamma from q ~ delta^s
        delta, q = plant_ladder(s_true, Delta, gam, 0.04, 0.3 * seed, 5e-4, seed)
        if mut == "window":
            k = delta >= 1e-3
            delta, q = delta[k], q[k]
        f = an.fit_power(delta, q, per_fit)
        cover = abs(f["slope"] - s_true) <= f["err"] + 1e-12
        ok &= say(cover and f["err"] <= GAMMA_BAR, f"fits fade seed {seed}",
                  f"fit {f['slope']:.5f} +- {f['err']:.5f} truth {s_true:.5f} over {f['decades']:.1f} decades")
    # Delta from planted extrema: t_k = T* - c exp(-k Delta / 2), two extrema per echo
    tk = [5.0 - 0.9 * math.exp(-k * (Delta * (1.2 if mut == "period" else 1.0)) / 2.0) for k in range(8)]
    r = an.delta_cld(tk)
    ok &= say(r is not None and abs(r[0] - Delta) <= 1e-9, "fits Delta",
              f"{r[0] if r else float('nan'):.10f} truth {Delta:.10f}")
    tk2 = tk[:6] + [tk[5] + 0.5]  # a growing gap ends the sequence
    ok &= say(len(an.shrinking_prefix(tk2)) == 6, "fits prefix", f"kept {len(an.shrinking_prefix(tk2))} of 7")
    return ok


# --- the report on planted ladders -----------------------------------------------------------------------------------
REPORT_MUTS = ("plant_gamma", "plant_Delta", "plant_fade", "plant_tpp", "plant_control", "one_dx", "seam_key")
HZ_KEYS = ("thr", "t", "Rh", "ih", "WN", "WG", "wR", "hc", "tb", "Wpsi", "tpp_n", "tpp_g", "tpp", "ratio", "ratio_psi")
THRS = ((0.5, 0.6), (0.9, 0.9), (0.99, 1.0), (0.999, 1.05))  # threshold, size factor of the planted horizon radius


def synth_file(path, B, dx, gam, Delta, s_fade, tb0, bad_tpp=False, seed=0, jmax=16, noise=5e-4, rename_key=False):
    """A planted (B, dx) file in the format of admix_bisect.py: subcritical rho_max ~ delta^(-2 gamma), supercritical
    R_h ~ delta^gamma and W_psi / w ~ delta^s, each with a 4 % log-periodic wiggle of period Delta / gamma in ln delta,
    and extrema t_k = 5 - 0.9 exp(-k Delta / 2). Every key the driver writes is written, so a change of the
    driver's format shows up in check_seam."""
    rng = np.random.default_rng(seed)
    P = an.REF[2]["Delta"] / an.REF[2]["gamma"]
    ps = math.sqrt(0.18503 ** 2 + B ** 2)
    with open(path, "w") as f:
        f.write(json.dumps(dict(kind="cfg", B=B, cfg=dict(n=2, dx=dx, Lg=125.0 * dx, rmax=30.0, disp_tmin=7.0, t_end=15.0,
                                                          epsG=-1.0, mutate="none", dt_floor_rel=1e-7, res_stride=0),
                                code="planted")) + "\n")
        for j in range(jmax + 1):
            d = 10 ** (-1.6 - 0.4 * j)
            wig = 1.0 + 0.04 * math.cos(2 * math.pi * math.log(d) / P + 0.7)
            for sgn in (-1, 1):
                tk = [5.0 - 0.9 * math.exp(-k * Delta / 2.0) + 3e-7 * rng.standard_normal() for k in range(8)]
                sub = sgn < 0
                rho = 0.5 * d ** (-2 * gam) * wig * math.exp(noise * rng.standard_normal()) if sub else 1e9
                rec = dict(kind="eval", stage="ladder", p=ps * (1 + sgn * d), B=B, status=0 if sub else 2, t=7.0,
                           peak=0.5 if sub else 0.99, nsteps=1000, wall=1.0, rho_max=rho, t_rho=3.8, ptn2_max=rho,
                           ptg2_max=0.0, resmax=0.0, ext=[[t, 0.0, 0.0] for t in tk], hz=[None] * len(THRS))
                if not sub:
                    for k, (thr, fac) in enumerate(THRS):
                        rpsi = 0.3 * fac * d ** s_fade * wig * math.exp(noise * rng.standard_normal())
                        tpp = -0.01 if (bad_tpp and j == 5 and thr == 0.99) else 0.01
                        hz = dict(thr=thr, t=3.8, Rh=0.9 * fac * d ** gam * wig * math.exp(noise * rng.standard_normal()),
                                  ih=10, WN=0.5, WG=0.0, wR=0.5, hc=0.0, tb=tb0, Wpsi=rpsi * 0.5, tpp_n=0.01, tpp_g=0.0,
                                  tpp=tpp, ratio=tb0 ** 2 + rpsi, ratio_psi=rpsi)
                        if rename_key:
                            hz["ratio_psy"] = hz.pop("ratio_psi")
                        rec["hz"][k] = hz
                f.write(json.dumps(rec) + "\n")
        f.write(json.dumps(dict(kind="result", pstar=ps, lo=ps, hi=ps, tol=1e-10, evals_new=0, wall_new=0.0,
                                wall_session=0.0, misclassified=0, B=B)) + "\n")


def report_plant(mut, td, seed0=0, Bs=(0.0, 0.04, 0.08), dxs=(1e-4, 5e-5)):
    """Six planted files whose gamma, Delta, fade slope, boost ratio and T_++ signs are known; mut breaks one of them."""
    gam, Delta = an.REF[2]["gamma"], an.REF[2]["Delta"]
    s_true = 2 * abs(an.REF[2]["mu"]) * gam
    paths = []
    for iB, B in enumerate(Bs):
        for idx, dx in enumerate(dxs):
            if mut == "one_dx" and dx != dxs[-1]:
                continue
            g, D, s = gam, Delta, s_true
            if B > 0 and mut == "plant_gamma":
                g *= 1.08
            if B > 0 and mut == "plant_Delta":
                D *= 1.10
            if B > 0 and mut == "plant_fade":
                s *= 1.4
            if B == 0 and mut == "plant_control":
                g *= 1.08
            path = os.path.join(td, f"B{B:g}_dx{dx:g}.jsonl")
            synth_file(path, B, dx, g, D, s, 0.3 + B, bad_tpp=(mut == "plant_tpp" and B == Bs[-1]),
                       seed=seed0 + 10 * iB + idx)
            paths.append(path)
    return paths


def check_report(o):
    """admix_report.py on planted ladders: unmutated, all five rules must be MET; each mutation breaks one planted
    quantity and must make its rule NOT MET (one_dx: UNDETERMINED). Then the seam: the real driver's records."""
    import admix_report as rp
    mut = o.get("mutate", "none")
    ok = True
    with tempfile.TemporaryDirectory(prefix="admix_report_check_") as td:
        paths = report_plant(mut, td)
        res, _ = rp.evaluate(rp.load_runs(paths, 2), 2)
        for k in ("R1", "R2", "R3", "R4", "R5"):
            bad = [r["text"][:70] for r in res[k]["rows"] if r["met"] is not True][:2]
            ok &= say(res[k]["verdict"] == "MET", f"report {k}", f"{res[k]['verdict']} {'; '.join(bad)}")
        ok &= check_seam(td, mut)
    return ok


def check_seam(td, mut):
    """The synthetic files must carry exactly the keys the driver writes (a tiny real ladder at dx = 4e-3), and the
    report must read the real file without error."""
    import subprocess
    import admix_report as rp
    real = os.path.join(td, "real.jsonl")
    cmd = [sys.executable, os.path.join(HERE, "admix_bisect.py"), "--n=2", "--B=0.04", "--dx=4e-3", "--Lg=0.2",
           "--tol=1e-4", "--lo=0.15", "--hi=0.30", "--ladder=1", "--jmax=3", f"--out={real}"]
    rc = subprocess.run(cmd, capture_output=True, text=True).returncode
    ok = say(rc == 0, "seam driver", f"admix_bisect.py tiny ladder exit {rc}")
    syn = os.path.join(td, "syn.jsonl")
    synth_file(syn, 0.04, 4e-3, 0.37, 3.44, 0.27, 0.3, jmax=3, rename_key=(mut == "seam_key"))
    ra = [json.loads(x) for x in open(real)]
    sa = [json.loads(x) for x in open(syn)]
    for kind, sel in (("cfg", lambda r: r["kind"] == "cfg"), ("result", lambda r: r["kind"] == "result"),
                      ("eval sub", lambda r: r["kind"] == "eval" and r["status"] == 0),
                      ("eval sup", lambda r: r["kind"] == "eval" and r["status"] in (1, 2))):
        a, b = next(r for r in ra if sel(r)), next(r for r in sa if sel(r))
        ok &= say(set(a) == set(b) and (kind != "cfg" or set(a["cfg"]) == set(b["cfg"])), f"seam keys {kind}",
                  f"real-only {sorted(set(a) - set(b))} synthetic-only {sorted(set(b) - set(a))}")
    a = next(r for r in ra if r["kind"] == "eval" and r["status"] in (1, 2))["hz"][0]
    b = next(r for r in sa if r["kind"] == "eval" and r["status"] in (1, 2))["hz"][0]
    ok &= say(set(a) == set(b) == set(HZ_KEYS), "seam keys hz", f"real-only {sorted(set(a) - set(b))} synthetic-only {sorted(set(b) - set(a))}")
    try:
        rp.evaluate(rp.load_runs([real], 2), 2)
        ok &= say(True, "seam report", "admix_report reads the driver's file")
    except Exception as e:  # noqa: BLE001
        ok &= say(False, "seam report", f"{type(e).__name__}: {e}")
    return ok


def report_rates(o):
    """False-alarm and detection rates of R1-R4 on planted ladders over N noise realizations (not a pass/fail check)."""
    import admix_report as rp
    N = int(o.get("N", 100))
    gam = an.REF[2]["gamma"]
    s_true = 2 * abs(an.REF[2]["mu"]) * gam
    print(f"planted noise 5e-4 (multiplicative), wiggle 4 %, B in (0, 0.08), dx in (1e-4, 5e-5), {N} seeds each")
    print("scale on gamma(B > 0)   R1 NOT MET   R2 NOT MET   R3 NOT MET   R4 NOT MET")
    for gfac in (1.0, 1.01, 1.02, 1.05):
        cnt = dict(R1=0, R2=0, R3=0, R4=0)
        for seed in range(N):
            with tempfile.TemporaryDirectory(prefix="admix_rates_") as td:
                paths = []
                for iB, B in enumerate((0.0, 0.08)):
                    for idx, dx in enumerate((1e-4, 5e-5)):
                        path = os.path.join(td, f"B{B:g}_dx{dx:g}.jsonl")
                        synth_file(path, B, dx, gam * (gfac if B > 0 else 1.0), an.REF[2]["Delta"], s_true, 0.3 + B,
                                   seed=1000 * seed + 10 * iB + idx)
                        paths.append(path)
                res, _ = rp.evaluate(rp.load_runs(paths, 2), 2)
            for k in cnt:
                cnt[k] += res[k]["verdict"] == "NOT MET"
        print(f"{gfac:>21g}   " + "   ".join(f"{cnt[k]:>10d}" for k in cnt), flush=True)
    return True


CHECKS = dict(cld=check_cld, equiv=check_equiv, planted=check_planted, constraint=check_constraint, diag=check_diag,
              fits=check_fits, report=check_report)


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in set(CHECKS) | {"all", "rates"}:
        print(__doc__)
        sys.exit(2)
    o = parse(sys.argv[2:])
    if sys.argv[1] == "rates":
        sys.exit(0 if report_rates(o) else 1)
    names = list(CHECKS) if sys.argv[1] == "all" else [sys.argv[1]]
    if "mutate" in o and o["mutate"] not in admix.MUT and o["mutate"] not in ("period", "window", "gamma_plant", "tpp_sign", "psi_input") + REPORT_MUTS:
        raise SystemExit(f"unknown mutation {o['mutate']}")
    ok = True
    for nm in names:
        t0 = time.time()
        r = CHECKS[nm](o)
        print(f"{'ok' if r else 'FAILED'} {nm} ({time.time() - t0:.0f} s)", flush=True)
        ok &= bool(r)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
