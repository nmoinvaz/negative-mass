#!/usr/bin/env python3
"""Event-time convergence of #213's collapse control at D = 5 (#231). Uses dn.py, checks.py and expansion.py unchanged. The runs, the
definitions and the criteria are CRIT and MUTATIONS below, as declared in negative-mass-raw I231-dh610/README.md before the runs of record.

    python3 ct_convergence.py job --kind=normal --ms=0,1,2,3 --out=DIR [--A=0.05]   streamed runs of the normal pulse A (default 0.05) at h = H0 / 2^m
    python3 ct_convergence.py job --kind=ghost --ms=0,1,2,3 --out=DIR       the S ghost pulse A = -0.05
    python3 ct_convergence.py job --kind=static --ms=0,1,2,3 --out=DIR      no pulse (A = 0): the static wormhole's own truncation collapse
    (job also takes --D=4|6 and --X=: another D with its W_exact, and the square's size; #454)
    (and --noise=U --seed=S: relative noise U x 2^-52 on the data, #253's add_noise, seed S x 1000 + m; #490)
    python3 ct_convergence.py analyze --raw=DIR [--i213=DIR]                every check and table, from the stored runs (exit 1 if a check fails)
    python3 ct_convergence.py mutate --mutate=NAME [--suite=six] [--i213=DIR]   the reduced suite with one input broken; the checks in MUTATIONS must fire
    python3 ct_convergence.py dev [--suite=six] [--i213=DIR]                the reduced suite, nothing broken (six: the normal pulse at m = 0..5, so that PRE runs)

Units a = 1, 8 pi G = 1, t = (x+ + x-)/sqrt2. The evolution is dn.row_step unchanged (the row sweep of dn.evolve); only the bookkeeping differs: the sweep stops
0.03 in x- after the first row with a trapped cell and keeps, per row, the minimum g of max(r_+, r_-) over the live cells and the trapped-cell counts. Check ST
reproduces #213's stored events and ST2 dn.evolve's stored-grid events from it.
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import checks       # noqa: E402
import dn           # noqa: E402
import expansion    # noqa: E402

SQ2 = math.sqrt(2.0)
H0 = 0.01 / SQ2          # #213's coarsest h at D = 5; every h here is H0 / 2^m
N_DEG = 3                # D = 5
W_D5 = checks.W_EXACT[N_DEG]   # the linear growth rate of the unstable mode (#195)
MY_MUT = None            # this file's mutation (dn.MUT holds dn.py's, expansion.EMUT expansion.py's)
I213 = os.path.expanduser("~/Source/negative-mass-raw/I213-dh610")


def mymut(name):
    return MY_MUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (negative-mass-raw I231-dh610/README.md, before the runs of record) and mutations
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    X=12.0, A_normal=0.05, A_ghost=-0.05,            # #213's control: CT X, A_normal, A_ghost
    ms=(0, 1, 2, 3),                                 # the declared four h = H0 / 2^m: 0.00707, 0.00354, 0.00177, 0.00088
    ms_extra=(4, 5, 6),                              # reported, not part of the four-h acceptance
    tols=(1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4), # recorded for every run (the ladder); tol_ref and tol_lo are the declared two
    tol_ref=1e-2, tol_lo=1e-3,
    margin=0.03,                                     # rows kept after the first trapped row, in x-
    band=(1.75, 2.25),                               # second order: log2 of the ratio of successive differences (expansion.py's order_lo, order_hi)
    ct_dt=4.0,                                       # #213's CT: |dt| <= ct_dt sqrt2 h of the coarser h
    st_tol=1e-9, st_g=1e-12,
    fe_x=(1.0, 1.5, 2.0, 2.5, 2.7),                  # x- at which the row minimum g is compared across h (the event is at x- = 2.77)
    gap_rel=0.02,                                    # the gap t(1e-2) - t(1e-3) at the two finest of the four h
    seed_rel=0.30,                                   # the additive-seed prediction of the h shift, relative error
    PL1=dict(a=3.5, xstar=2.7731, tol=1e-2, bound=1.05),
    PL2=dict(tinf=3.9, A1=0.10, A2=0.01, a_log=0.8, tau=0.55),
    PL3=dict(W=1.8, tinf=3.92, K=4.5, T0=0.0),
)
BASE_FAIL = {"CT4a"}     # fails at baseline in every development run (the acceptance as worded, see README part 2); a mutation cannot fire it
MUTATIONS = {   # name: the checks that must fire (pass at baseline, fail under the mutation); computed on the frozen code in dev (negative-mass-raw I231-dh610/dev/, logs mut_*)
    "finder_sign": ["DG", "GAP", "GH", "IN", "SEED", "ST", "ST2", "CT4b"],      # dn.py: trapped and anti-trapped swapped
    "theta_coef": ["FE", "IN", "SEED", "ST", "CT4b"],                           # dn.py: the kernel's theta coefficient scaled
    "control_ghost": ["DG", "GAP", "IN", "SEED", "ST", "ST2", "CT4b"],          # expansion.py: the normal pulse put in the ghost field
    "interp_off": ["IN", "PL1", "CT4b"],                                        # no interpolation: the first trapped cell's time
    "interp_row": ["IN", "PL1"],                                                # interpolation between rows j and j + 1 instead of j - 1 and j
    "amp_h": ["FE", "GAP", "SEED", "ST", "CT4b"],                               # A (1 + 20 h): a first-order error in the pulse amplitude
    "ghost_h": ["GH", "ST"],                                                    # the ghost A (1 + 400 h)
    "static_pulse": ["SEED"],                                                   # the 'static' run carries the pulse
    "w_scale": ["PL3", "SEED"],                                                 # W of the seed model times 1.5
    "ratio_inv": ["FE", "PL2", "CT4b"],                                         # ratios fine over coarse
}
MUTATIONS_SIX = {"amp_h": ["PRE"], "ratio_inv": ["PRE"]}   # added on the six-level suite (--suite=six)
DN_MUT = ("finder_sign", "theta_coef")
OWN_MUT = ("interp_off", "interp_row", "amp_h", "ghost_h", "static_pulse", "w_scale", "ratio_inv")
EXP_MUT = ("control_ghost",)

results = []      # (id, ok)
verdicts = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(xs, f="{:.3e}"):
    return "[" + ", ".join(f.format(x) for x in xs) + "]"


# --------------------------------------------------------------------------------------------------------------------
# data and the streamed sweep
# --------------------------------------------------------------------------------------------------------------------
def amp(h, A, kind="normal"):
    """amp_h: a first-order dependence of the pulse amplitude on h (a planted first-order error); ghost_h: the same, steeper, for the ghost pulse only."""
    if mymut("amp_h"):
        return A * (1.0 + 20.0 * h)
    if mymut("ghost_h") and kind == "ghost":
        return A * (1.0 + 400.0 * h)
    return A


def data(kind, h, X=None):
    X = CRIT["X"] if X is None else X
    if kind == "normal":
        return expansion.normal_data(N_DEG, h, X, amp(h, CRIT["A_normal"]))
    if kind == "ghost":
        return expansion.s_data(N_DEG, h, X, amp(h, CRIT["A_ghost"], "ghost"))
    if kind == "static":
        return expansion.normal_data(N_DEG, h, X, CRIT["A_normal"] if mymut("static_pulse") else 0.0)
    raise ValueError(kind)


def sweep(d, tols, ref_tol, margin, rcut=0.05, fcut=25.0, rexp=2.0, log=None):
    """dn.evolve's numba row sweep (dn.row_step), without the stored grid, stopped `margin` (in x-) after the first row that holds a trapped cell at ref_tol.
    Per row: g = min over live cells of max(s r_+, s r_-) and its cell (trapped at tol iff g < -tol; s = -1 under the finder_sign mutation), and for each
    tol the first trapped cell and the count of trapped cells. expand_row: the first row whose diagonal cell is anti-trapped with r >= rexp (dn.evolve's expansion event)."""
    N, h, nf, eps, n = d.N, d.h, d.nf, d.eps, d.n
    par = dn.kernel_params(n, eps, 1)
    s = -1.0 if dn.mut("finder_sign") else 1.0
    g = np.full(N, np.nan)
    ig = np.full(N, -1, np.int64)
    first = {t: np.full(N, -1, np.int64) for t in tols}
    count = {t: np.zeros(N, np.int64) for t in tols}
    expand_row = -1
    old = np.ascontiguousarray(d.Sp.copy())
    new = np.empty_like(old)
    dold = np.zeros(N + 1, np.uint8)
    dnew = np.zeros(N + 1, np.uint8)
    jstop = None
    rows = N
    for j in range(N):
        new[:, 0] = d.Sm[:, j + 1]
        dnew[0] = 0
        dn.row_step(old, new, dold, dnew, h, par, eps, rcut, fcut, 1)
        c, up, um = dn.strip_cells(old, new, h)
        alive = ~(dold[:-1].astype(bool) | dold[1:].astype(bool) | dnew[:-1].astype(bool) | dnew[1:].astype(bool))
        phi = np.where(alive, np.maximum(s * up[0], s * um[0]), np.inf)
        k = int(np.argmin(phi))
        if np.isfinite(phi[k]):
            ig[j], g[j] = k, phi[k]
        for t in tols:
            tr = phi < -t
            k = int(tr.sum())
            count[t][j] = k
            if k:
                first[t][j] = int(np.argmax(tr))
        if expand_row < 0 and alive[j] and dn.cell_class(up[0, j], um[0, j], ref_tol) == 1 and c[0, j] >= rexp:
            expand_row = j
        if jstop is None and count[ref_tol][j]:
            jstop = j + max(2, int(math.ceil(margin / h)))
        if jstop is not None and j >= jstop:
            rows = j + 1
            break
        old, new = new, old
        dold, dnew = dnew, dold
        if log and (j + 1) % max(1, N // 10) == 0:
            log(f"sweep row {j + 1} of {N}")
    return dict(N=N, h=h, rows=rows, g=g[:rows], ig=ig[:rows], expand_row=expand_row, x0p=d.x0p, x0m=d.x0m,
                first={t: first[t][:rows] for t in tols}, count={t: count[t][:rows] for t in tols})


def save_sweep(path, sw, meta):
    arrs = dict(g=sw["g"], ig=sw["ig"], meta=np.array(json.dumps(meta)))
    for t in sw["first"]:
        arrs[f"first_{t:g}"] = sw["first"][t]
        arrs[f"count_{t:g}"] = sw["count"][t]
    np.savez_compressed(path, **arrs)


def load_sweep(path):
    z = np.load(path)
    meta = json.loads(str(z["meta"]))
    tols = [float(k[len("first_"):]) for k in z.files if k.startswith("first_")]
    sw = dict(N=meta["N"], h=meta["h"], rows=len(z["g"]), g=z["g"], ig=z["ig"], expand_row=meta["expand_row"], x0p=0.0, x0m=0.0,
              first={t: z[f"first_{t:g}"] for t in tols}, count={t: z[f"count_{t:g}"] for t in tols}, meta=meta)
    return sw


# --------------------------------------------------------------------------------------------------------------------
# events: the first trapped cell, and the same event interpolated between rows
# --------------------------------------------------------------------------------------------------------------------
def cell_event(sw, tol):
    """The first trapped cell in row order (smallest row, then smallest column), as dn.events_from_grid. None if there is none."""
    rows = np.where(sw["count"][tol] > 0)[0]
    if not rows.size:
        return None
    j = int(rows[0])
    i = int(sw["first"][tol][j])
    h = sw["h"]
    xp, xm = sw["x0p"] + (i + 0.5) * h, sw["x0m"] + (j + 0.5) * h
    return dict(j=j, i=i, xp=xp, xm=xm, t=(xp + xm) / SQ2)


def interp_event(sw, tol):
    """The event time with sub-row resolution. g is the row minimum of max(r_+, r_-); no row before the event row holds a trapped cell, so g[j-1] >= -tol > g[j],
    and the crossing g = -tol is placed linearly in the row index between rows j-1 and j; the x+ of the minimum is interpolated with the same weight.
    The first trapped cell fixes only the row, so its error is one row, sqrt2 h in t on the diagonal. Returns None if there is no event or no row before it."""
    ev = cell_event(sw, tol)
    if ev is None or ev["j"] < 1:
        return None
    j, h, g, ig = ev["j"], sw["h"], sw["g"], sw["ig"]
    if mymut("interp_off"):
        f = 1.0
    elif mymut("interp_row") and j + 1 < len(g):
        f = (g[j] + tol) / (g[j] - g[j + 1])
    else:
        f = (g[j - 1] + tol) / (g[j - 1] - g[j])
    xm = sw["x0m"] + (j - 1 + f + 0.5) * h
    xp = sw["x0p"] + (ig[j - 1] + f * (ig[j] - ig[j - 1]) + 0.5) * h
    return dict(j=j, f=float(f), xp=xp, xm=xm, t=(xp + xm) / SQ2, t_cell=ev["t"])


def g_at(sw, x):
    """The row minimum g interpolated linearly in x- at x (the cell-centre rows x- = (j + 1/2) h)."""
    xm = sw["x0m"] + (np.arange(len(sw["g"])) + 0.5) * sw["h"]
    return float(np.interp(x, xm, sw["g"]))


# --------------------------------------------------------------------------------------------------------------------
# estimators
# --------------------------------------------------------------------------------------------------------------------
def band():
    lo, hi = CRIT["band"]
    return 2.0 ** lo, 2.0 ** hi


def ratios(vals):
    """Ratios of successive differences, coarse over fine (second order: 4). ratio_inv: fine over coarse."""
    dd = np.diff(np.asarray(vals, float))
    out = []
    for k in range(len(dd) - 1):
        a, b = (dd[k + 1], dd[k]) if mymut("ratio_inv") else (dd[k], dd[k + 1])
        out.append(float(a / b) if b != 0 else float("inf"))
    return out


def in_band(r):
    lo, hi = band()
    return lo <= r <= hi


def fit_powers(hs, ts, powers):
    """t(h) = t_inf + sum c_p h^p, solved exactly on len(powers) + 1 levels. Returns [t_inf, c_p...]."""
    A = np.array([[1.0] + [h ** p for p in powers] for h in hs])
    return np.linalg.solve(A, np.asarray(ts, float))


def inf_estimates(hs, ts):
    """Estimates of t_inf from the finest levels: pairs (p = 2), triples (2, 4), quadruples (2, 4, 6), each on the finest levels that exist."""
    out = {}
    if len(ts) >= 2:
        out["pair p=2"] = float(fit_powers(hs[-2:], ts[-2:], (2,))[0])
    if len(ts) >= 3:
        out["triple p=2,4"] = float(fit_powers(hs[-3:], ts[-3:], (2, 4))[0])
    if len(ts) >= 4:
        out["quad p=2,4,6"] = float(fit_powers(hs[-4:], ts[-4:], (2, 4, 6))[0])
    return out


def limit4(hs, ts):
    """t_inf from the (2, 4, 6) fit on the finest four levels."""
    return float(fit_powers(hs[-4:], ts[-4:], (2, 4, 6))[0])


def seed_W():
    return 1.5 * W_D5 if mymut("w_scale") else W_D5


def seed_shift(t_dep, t_inf, W):
    """The additive-seed model: the event time is t_inf - ln(1 + e^{-W (t_dep - t_inf)}) / W, with t_dep the time at which the pulse-free (static) run
    reaches the tolerance. The trajectory leaves the static wormhole along its unstable manifold (growth rate W); a seed shifts it in time by ln(seed)/W, and the
    truncation seed of the static run (t_dep) adds to the pulse's seed (t_inf)."""
    return math.log(1.0 + math.exp(-W * (t_dep - t_inf))) / W


def seed_rows(t_ev, t_dep, t_inf, W):
    """Per h: observed shift t_inf - t_ev, predicted shift, relative error. t_ev, t_dep are dicts m -> time."""
    rows = []
    for m in sorted(set(t_ev) & set(t_dep)):
        so, sp = t_inf - t_ev[m], seed_shift(t_dep[m], t_inf, W)
        rows.append((m, so, sp, abs(sp - so) / abs(so) if so != 0 else float("inf")))
    return rows


# --------------------------------------------------------------------------------------------------------------------
# planted controls (through the same code)
# --------------------------------------------------------------------------------------------------------------------
def planted_sw(h, a, xstar, tol):
    """The sweep record of a synthetic run: g(x-) = -tol exp(a (x- - xstar)) on the diagonal, whose crossing of -tol is exactly x- = xstar."""
    N = int(round(12.0 / h))
    j = np.arange(N)
    g = -tol * np.exp(a * ((j + 0.5) * h - xstar))
    return dict(N=N, h=h, rows=N, g=g, ig=j.copy(), expand_row=-1, x0p=0.0, x0m=0.0,
                first={tol: np.where(g < -tol, j, -1)}, count={tol: (g < -tol).astype(np.int64)})


def chk_PL1():
    c = CRIT["PL1"]
    errs, bounds, ecell, fr = [], [], [], []
    for m in range(4):
        h = H0 / 2 ** m
        sw = planted_sw(h, c["a"], c["xstar"], c["tol"])
        r = interp_event(sw, c["tol"])
        ts = SQ2 * c["xstar"]
        errs.append(abs(r["t"] - ts))
        ecell.append(abs(r["t_cell"] - ts))
        bounds.append(c["bound"] * SQ2 * c["a"] * h * h / 8.0 + 1e-13)
        fr.append(r["f"])
    ok = all(e <= b for e, b in zip(errs, bounds))
    check("PL1", "planted: a synthetic row minimum g = -tol exp(a (x- - x*)) (exact crossing x*) through cell_event / interp_event at the four h: the interpolated time lies within "
          "the linear-interpolation bound sqrt2 a h^2 / 8", ok,
          f"|t_I - t*| {fmt(errs)}, bound {fmt(bounds)}, first-trapped-cell error {fmt(ecell)}, weights f {fmt(fr, '{:.3f}')}")
    return ok


def planted_series(kind, hs):
    c = CRIT["PL2"]
    u = (np.asarray(hs) / H0) ** 2
    if kind == "second":
        return c["tinf"] - c["A1"] * u + c["A2"] * u * u
    if kind == "first":
        return c["tinf"] - 0.3 * np.sqrt(u)
    if kind == "log":
        return c["tinf"] - c["tau"] * np.log1p(c["a_log"] * u)
    raise ValueError(kind)


def chk_PL2():
    c = CRIT["PL2"]
    hs4 = [H0 / 2 ** m for m in range(4)]
    hs6 = [H0 / 2 ** m for m in range(6)]
    r2 = ratios(planted_series("second", hs4))
    r1 = ratios(planted_series("first", hs4))
    rl4 = ratios(planted_series("log", hs4))
    rl6 = ratios(planted_series("log", hs6))
    dev = [abs(r - 4.0) for r in rl6]
    est = fit_powers(hs6[:3], planted_series("second", hs6[:3]), (2, 4))[0]
    ok = (all(in_band(r) for r in r2) and not any(in_band(r) for r in r1) and not in_band(rl4[0]) and all(in_band(r) for r in rl6[2:])
          and all(dev[k + 1] < dev[k] for k in range(len(dev) - 1)) and abs(est - c["tinf"]) <= 1e-9)
    check("PL2", "planted: the band test accepts t = t_inf + c2 h^2 + c4 h^4, rejects t = t_inf + c1 h; the log-model series t_inf - tau ln(1 + a h^2) (a h0^2 = "
          f"{c['a_log']}) fails the band at the coarsest ratio and passes on the finer levels with |r - 4| falling; the (2, 4) fit recovers t_inf to 1e-9", ok,
          f"ratios second {fmt(r2, '{:.3f}')}, first {fmt(r1, '{:.3f}')}, log (four h) {fmt(rl4, '{:.3f}')}, log (six h) {fmt(rl6, '{:.3f}')}, fit error {abs(est - c['tinf']):.1e}, band {fmt(band(), '{:.2f}')}")
    return ok


def chk_PL3():
    c = CRIT["PL3"]
    t_dep, t_ev = {}, {}
    for m in range(4):
        h = H0 / 2 ** m
        t_dep[m] = c["T0"] - math.log(c["K"] * h * h) / c["W"]
        t_ev[m] = c["tinf"] - seed_shift(t_dep[m], c["tinf"], c["W"])
    good = seed_rows(t_ev, t_dep, c["tinf"], seed_W() * c["W"] / W_D5)
    bad = seed_rows({m: c["tinf"] - 1.6 * (c["tinf"] - t_ev[m]) for m in t_ev}, t_dep, c["tinf"], seed_W() * c["W"] / W_D5)
    ok = all(r[3] <= 1e-9 for r in good) and all(r[3] > CRIT["seed_rel"] for r in bad)
    check("PL3", "planted: events generated by the additive-seed model through seed_rows agree to 1e-9, and a shift 1.6 times too large is rejected", ok,
          f"errors {fmt([r[3] for r in good])}, wrong-shift errors {fmt([r[3] for r in bad], '{:.3f}')}, bar {CRIT['seed_rel']}")
    return ok


# --------------------------------------------------------------------------------------------------------------------
# runs
# --------------------------------------------------------------------------------------------------------------------
def job(argv):
    a = dict(x.lstrip("-").split("=", 1) for x in argv)
    kind, out = a["kind"], a["out"]
    ms = [int(x) for x in a["ms"].split(",")]
    if "A" in a and kind in ("normal", "ghost"):                 # #453: the pulse amplitude other than #213's
        CRIT["A_normal" if kind == "normal" else "A_ghost"] = float(a["A"])
    global N_DEG, W_D5
    if "D" in a:                                                 # #454: another D (n = D - 2), its W_exact
        N_DEG = int(round(float(a["D"]))) - 2
        W_D5 = checks.W_EXACT[N_DEG]
    if "X" in a:                                                 # #454: a larger square for the later events at D = 4
        CRIT["X"] = float(a["X"])
    os.makedirs(out, exist_ok=True)
    for m in ms:
        h = H0 / 2 ** m
        path = os.path.join(out, f"ct_{kind}_m{m}.npz")
        if os.path.exists(path):
            sys.exit(f"{path} exists; not overwritten")
        t0 = time.time()
        d = data(kind, h)
        if float(a.get("noise", 0)) != 0.0:                       # #490: a second roundoff realization (#253's add_noise, U x 2^-52)
            import settled_mass_g
            settled_mass_g.add_noise(d, float(a["noise"]) * 2.0 ** -52, int(a.get("seed", 1)) * 1000 + m)
        t1 = time.time()
        sw = sweep(d, CRIT["tols"], CRIT["tol_ref"], CRIT["margin"], log=print)
        secs = time.time() - t0
        meta = dict(kind=kind, m=m, h=h, D=N_DEG + 2, noise=float(a.get("noise", 0)), seed=int(a.get("seed", 1)), N=sw["N"], rows=sw["rows"], X=CRIT["X"], expand_row=sw["expand_row"], secs=secs, secs_data=t1 - t0, commit=commit(),
                    A={"normal": CRIT["A_normal"], "ghost": CRIT["A_ghost"], "static": 0.0}[kind], tols=list(CRIT["tols"]), margin=CRIT["margin"])
        save_sweep(path, sw, meta)
        ev = cell_event(sw, CRIT["tol_ref"])
        ie = interp_event(sw, CRIT["tol_ref"])
        print(f"{kind} m = {m} h = {h:.10f}: {secs:.1f} s ({t1 - t0:.1f} s data), N = {sw['N']}, rows {sw['rows']}; tol 1e-2: first trapped cell (j, i) = "
              f"({ev['j']}, {ev['i']}) t = {ev['t']:.5f}, interpolated t = {ie['t']:.6f}" if ev and ie else f"{kind} m = {m}: no event in {sw['rows']} rows", flush=True)


def commit():
    try:
        return subprocess.check_output(["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--short", "HEAD"], text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return "unknown"


def load_runs(raw):
    S = {}
    d = os.path.join(raw, "runs")
    for f in sorted(os.listdir(d)):
        if f.startswith("ct_") and f.endswith(".npz"):
            kind, m = f[3:-4].rsplit("_m", 1)
            S[(kind, int(m))] = load_sweep(os.path.join(d, f))
    return S


def mini_suite(six=False):
    """The reduced suite for the mutation runs: normal at the four h (six: at m = 0..5), ghost and static at the two coarsest. A failure to build is recorded."""
    S, errs = {}, []
    for kind, ms in (("normal", (0, 1, 2, 3, 4, 5) if six else (0, 1, 2, 3)), ("ghost", (0, 1)), ("static", (0, 1))):
        for m in ms:
            try:
                S[(kind, m)] = sweep(data(kind, H0 / 2 ** m), CRIT["tols"], CRIT["tol_ref"], CRIT["margin"])
            except Exception as e:
                errs.append(f"{kind} m={m}: {e!r}")
    for x in errs:
        print("BUILD error: " + x)
    return S


def load_213(i213):
    out = {}
    for kind, nm in (("normal", "normal"), ("ghost", "ghost_neg")):
        for m, sub, hs in ((0, "runs", "0.00707107"), (1, "runs", "0.00353553"), (2, "runs/extra", "0.00176777")):
            p = os.path.join(i213, sub, f"ctrl_D5_{nm}_h{hs}.json")
            if os.path.exists(p):
                out[(kind, m)] = json.load(open(p))
    return out


# --------------------------------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------------------------------
def series(S, kind, ms, tol, which):
    """Event times of one kind at the levels in ms that exist: (levels, h, times); nan where a run has no event, so that every check on it fails."""
    ls = [m for m in ms if (kind, m) in S]
    ts = []
    for m in ls:
        ev = interp_event(S[(kind, m)], tol) if which == "interp" else cell_event(S[(kind, m)], tol)
        ts.append(ev["t"] if ev is not None else float("nan"))
    return ls, [H0 / 2 ** m for m in ls], ts


def table_events(S, kind, lines):
    ms = sorted(m for (k, m) in S if k == kind)
    if not ms:
        return
    lines.append(f"  {kind}: event time of the first trapped cell (cell) and interpolated (interp) by tolerance; h = H0 / 2^m, H0 = {H0:.8f}")
    for tol in (CRIT["tol_ref"], CRIT["tol_lo"]):
        for which in ("cell", "interp"):
            ls, hs, ts = series(S, kind, ms, tol, which)
            if len(ts) < 2:
                continue
            dd = np.diff(ts)
            rs = ratios(ts)
            lines.append(f"    tol {tol:g} {which:6s}: t = " + ", ".join(f"{x:.5f}" for x in ts) + " | diffs " + ", ".join(f"{x:.5f}" for x in dd)
                         + " | ratios " + (", ".join(f"{x:.3f}" for x in rs) if rs else "-"))


def analyze_suite(S, scale, i213):
    results.clear()
    verdicts.clear()
    print(f"\n=== analysis ({scale}): runs " + ", ".join(f"{k}:m{m}" for k, m in sorted(S)) + f"; band on log2(ratio) {CRIT['band']}, ratio {fmt(band(), '{:.2f}')}")
    lines = []
    for kind in ("normal", "ghost", "static"):
        table_events(S, kind, lines)
    for x in lines:
        print(x)
    t213 = load_213(i213)
    tl, tr = CRIT["tol_lo"], CRIT["tol_ref"]
    # ---- ST: stream against #213's stored events
    ok, dets, n = True, [], 0
    for key, info in sorted(t213.items()):
        if key in S:
            ev = cell_event(S[key], tr)
            n += 1
            good = ev is not None and abs(ev["t"] - info["t_event"]) <= CRIT["st_tol"] and info["fate"] == "collapse" and (S[key]["expand_row"] < 0 or S[key]["expand_row"] >= ev["j"])
            ok &= good
            dets.append(f"{key[0]} m{key[1]}: {ev['t'] if ev else float('nan'):.5f} vs {info['t_event']:.5f}")
    check("ST", "the streamed first trapped cell (tol 1e-2) is #213's stored event (time to 1e-9, fate collapse)", ok if n else None, "; ".join(dets) if n else "no #213 runs found")
    # ---- ST2: stream against dn.evolve's stored grid, both tolerances
    ok, dets, n = True, [], 0
    for kind in ("normal", "ghost"):
        for m in (0, 1):
            if (kind, m) not in S:
                continue
            d = data(kind, H0 / 2 ** m)
            for tol in (tr, tl):
                res = dn.evolve(d, kernel="numba", tol=tol, stop=False, store=True)
                ev, se = res.events.get("collapse"), cell_event(S[(kind, m)], tol)
                good = ev is not None and se is not None and tuple(ev) == (se["j"], se["i"])
                ok &= good
                n += 1
                dets.append(f"{kind} m{m} tol {tol:g}: stored {tuple(ev) if ev else None}, stream {(se['j'], se['i']) if se else None}")
            c_, up_, um_, al_ = dn.cell_fields(res)
            sg = -1.0 if dn.mut("finder_sign") else 1.0
            gst = np.where(al_, np.maximum(sg * up_[0], sg * um_[0]), np.inf).min(axis=0)
            nr = S[(kind, m)]["rows"]
            gd = float(np.max(np.abs(gst[:nr] - S[(kind, m)]["g"])))
            ok &= gd <= CRIT["st_g"]
            dets.append(f"{kind} m{m}: max |g stored - g stream| over {nr} rows {gd:.1e}")
            del res, c_, up_, um_, al_
    check("ST2", "the streamed first trapped cell is the first trapped cell of dn.evolve's stored grid (dn.events_from_grid) at tol 1e-2 and 1e-3, and the streamed row minimum g is the stored grid's "
          "to 1e-12, at m = 0, 1", ok if n else None, "; ".join(dets))
    # ---- DG: the events are on the diagonal
    ok, dets, n = True, [], 0
    for key in sorted(S):
        for tol in (tr, tl):
            ev = cell_event(S[key], tol)
            if ev is None:
                dets.append(f"{key} tol {tol:g}: no trapped cell")
                ok = False
                continue
            n += 1
            on = ev["i"] == ev["j"] and int(S[key]["ig"][ev["j"]]) == ev["j"]
            ok &= on
            if not on:
                dets.append(f"{key} tol {tol:g}: cell ({ev['j']}, {ev['i']}), min at {int(S[key]['ig'][ev['j']])}")
    check("DG", "every first trapped cell (tol 1e-2, 1e-3) and the minimum of g in its row lie on the diagonal i = j", ok and n > 0, "; ".join(dets) if dets else f"{n} events, all on the diagonal")
    # ---- IN: the interpolation stays in its bracket
    ok, worst, n = True, 0.0, 0
    for key in sorted(S):
        for tol in (tr, tl):
            ie = interp_event(S[key], tol)
            if ie is None:
                ok = False
                continue
            n += 1
            gap = ie["t_cell"] - ie["t"]
            ok &= -1e-12 <= gap <= SQ2 * S[key]["h"] * (1 + 1e-9) and 0.0 <= ie["f"] < 1.0
            worst = max(worst, abs(gap) / (SQ2 * S[key]["h"]))
    check("IN", "the interpolated time lies between the centres of the last row without and the first row with a trapped cell: 0 <= t_cell - t_I <= sqrt2 h", ok and n > 0, f"{n} events, largest (t_cell - t_I)/(sqrt2 h) {worst:.3f}")
    chk_PL1()
    chk_PL2()
    chk_PL3()
    # ---- FE: the field converges at second order at fixed x-
    ms = [m for m in CRIT["ms"] if ("normal", m) in S]
    if len(ms) == 4:
        ok, dets = True, []
        for x in CRIT["fe_x"]:
            gs = [g_at(S[("normal", m)], x) for m in ms]
            rs = ratios(gs)
            ok &= all(in_band(r) for r in rs)
            dets.append(f"x- = {x}: g = {fmt(gs, '{:.4e}')}, ratios {fmt(rs, '{:.2f}')}")
        for x in dets:
            print("    FE " + x)
        check("FE", "the row minimum g(x-) of the normal pulse at fixed x- converges at second order over the four h (both ratios in the band)", ok, f"x- in {CRIT['fe_x']}")
    else:
        check("FE", "the row minimum g at fixed x- converges at second order", None, "fewer than four normal levels")
    # ---- CT4: the acceptance, the ratio of successive differences of the interpolated event time
    for cid, tol in (("CT4a", tr), ("CT4b", tl)):
        ls, hs, ts = series(S, "normal", CRIT["ms"], tol, "interp")
        if len(ls) == 4:
            rs = ratios(ts)
            check(cid, f"the interpolated event time of the normal pulse at tol {tol:g} over the four h: both ratios of successive differences in the second-order band", all(in_band(r) for r in rs),
                  f"t = {fmt(ts, '{:.5f}')}, ratios {fmt(rs, '{:.3f}')}, orders {fmt([math.log2(r) for r in rs if r > 0], '{:.2f}')}")
        else:
            check(cid, f"the interpolated event time at tol {tol:g} over the four h", None, "fewer than four levels")
    # ---- PRE: the finer levels (extra)
    ext, pre = {}, {}
    for tol in (tr, tl):
        ext[tol] = series(S, "normal", CRIT["ms"] + CRIT["ms_extra"], tol, "interp")
        pre[tol] = series(S, "normal", CRIT["ms"] + CRIT["ms_extra"][:2], tol, "interp")
    if len(pre[tr][0]) == 6:
        ok, dets = True, []
        for tol in (tr, tl):
            ls, hs, ts = pre[tol]
            rs = ratios(ts)
            dv = [abs(r - 4.0) for r in rs]
            ok &= all(in_band(r) for r in rs[2:]) and all(dv[k + 1] < dv[k] for k in range(len(dv) - 1))
            dets.append(f"tol {tol:g}: ratios {fmt(rs, '{:.3f}')}, |r - 4| {fmt(dv, '{:.3f}')}")
        check("PRE", "over the six levels m = 0..5 the ratios of the interpolated time from m = 2 on are in the band and |r - 4| falls at every level (tol 1e-2 and 1e-3)", ok, "; ".join(dets))
    else:
        check("PRE", "the ratios over the six levels m = 0..5 approach 4", None, "levels m = 4, 5 not run")
    # ---- GAP: the time between the two tolerances is h-independent at the finer levels
    g_ = {}
    for m in CRIT["ms"]:
        if ("normal", m) in S:
            a, b = interp_event(S[("normal", m)], tr), interp_event(S[("normal", m)], tl)
            g_[m] = a["t"] - b["t"] if a and b else float("nan")
    if 2 in g_ and 3 in g_:
        check("GAP", "the gap t(1e-2) - t(1e-3) of the normal pulse at the two finest of the four h agrees within 2 %", abs(g_[2] - g_[3]) <= CRIT["gap_rel"] * abs(g_[3]),
              f"gap by level {fmt([g_[m] for m in sorted(g_)], '{:.5f}')}, relative difference {abs(g_[2] - g_[3]) / abs(g_[3]):.2e}, bar {CRIT['gap_rel']}")
    else:
        check("GAP", "the gap between the tolerances at the two finest of the four h", None, "levels 2, 3 missing")
    # ---- SEED: the additive-seed model predicts the shift
    t_ev = {m: series(S, "normal", (m,), tr, "interp")[2][0] for m in CRIT["ms"] if ("normal", m) in S}
    t_dep = {m: series(S, "static", (m,), tr, "interp")[2][0] for m in CRIT["ms"] if ("static", m) in S}
    ls3 = [m for m in (1, 2, 3) if m in t_ev]
    if len(ls3) == 3 and t_dep:
        tinf = float(fit_powers([H0 / 2 ** m for m in ls3], [t_ev[m] for m in ls3], (2, 4))[0])
        rows = seed_rows(t_ev, t_dep, tinf, seed_W())
        for m, so, sp, er in rows:
            print(f"    SEED m = {m}: t_ev {t_ev[m]:.5f}, t_dep (static run) {t_dep[m]:.5f}, shift observed {so:.5f}, predicted {sp:.5f}, relative error {er:.3f}")
        check("SEED", "the shift t_inf - t_ev(h) of the normal pulse equals ln(1 + e^{-W (t_dep(h) - t_inf)}) / W within 30 % at every h with a static run "
              "(W = W_exact(D = 5), t_inf from the (2, 4) fit on m = 1..3, t_dep the static run's time to tol 1e-2)", all(r[3] <= CRIT["seed_rel"] for r in rows),
              f"W = {seed_W():.6f}, t_inf = {tinf:.5f}, relative errors {fmt([r[3] for r in rows], '{:.3f}')}")
    else:
        check("SEED", "the additive-seed model of the h shift", None, "static or normal levels missing")
    # ---- GH: the ghost control meets CT
    ghm = sorted(m for (k, m) in S if k == "ghost")
    if len(ghm) >= 2:
        ok, dets = True, []
        for a, b in zip(ghm[:-1], ghm[1:]):
            ea, eb = cell_event(S[("ghost", a)], tr), cell_event(S[("ghost", b)], tr)
            ia, ib = interp_event(S[("ghost", a)], tr), interp_event(S[("ghost", b)], tr)
            bar = CRIT["ct_dt"] * (H0 / 2 ** a) * SQ2
            ok &= ea is not None and eb is not None and ia is not None and ib is not None and abs(ea["t"] - eb["t"]) <= bar and abs(ia["t"] - ib["t"]) <= bar
            dets.append(f"m{a}-m{b}: cell {abs(ea['t'] - eb['t']) if ea and eb else float('nan'):.5f}, interp {abs(ia['t'] - ib['t']) if ia and ib else float('nan'):.5f}, bar {bar:.5f}")
        check("GH", "the S ghost pulse (the control that met CT) meets CT at every consecutive pair of h: |dt| <= 4 sqrt2 h of the coarser, first trapped cell and interpolated", ok, "; ".join(dets))
    else:
        check("GH", "the ghost control meets CT", None, "fewer than two ghost levels")
    # ---- reports (no verdict)
    report(S, ext, t213)
    bad = [c for c, ok in results if ok is False]
    skipped = [c for c, ok in results if ok is None]
    print(f"\n{sum(1 for _, ok in results if ok)} of {len(results)} checks pass; {len(bad)} fail" + (f": {', '.join(bad)}" if bad else "") + (f"; skipped: {', '.join(skipped)}" if skipped else ""))
    return bad


def report(S, ext, t213):
    tr, tl = CRIT["tol_ref"], CRIT["tol_lo"]
    print("\n--- CT pairs (#213's bar: |dt| <= 4 sqrt2 h of the coarser h), first trapped cell and interpolated, tol 1e-2")
    for kind in ("normal", "ghost"):
        ms = sorted(m for (k, m) in S if k == kind)
        for a, b in zip(ms[:-1], ms[1:]):
            ea, eb = cell_event(S[(kind, a)], tr), cell_event(S[(kind, b)], tr)
            ia, ib = interp_event(S[(kind, a)], tr), interp_event(S[(kind, b)], tr)
            if not (ea and eb and ia and ib):
                continue
            bar = CRIT["ct_dt"] * (H0 / 2 ** a) * SQ2
            dc, di = abs(ea["t"] - eb["t"]), abs(ia["t"] - ib["t"])
            print(f"    {kind} m{a}-m{b}: h = {H0 / 2 ** a:.5f} -> {H0 / 2 ** b:.5f}: cell |dt| {dc:.5f} ({'met' if dc <= bar else 'not met'}), interp |dt| {di:.5f} ({'met' if di <= bar else 'not met'}), bar {bar:.5f}")
    print("\n--- t_inf estimates (normal pulse, interpolated time) from the finest levels; the range over estimator choices, not a rigorous bound")
    for tol in (tr, tl):
        ls, hs, ts = ext.get(tol, ([], [], []))
        if len(ts) < 3 or any(math.isnan(x) for x in ts):
            continue
        for end in range(len(ts), 2, -1):
            est = inf_estimates(hs[:end], ts[:end])
            print(f"    tol {tol:g}, finest level m = {ls[end - 1]}: " + ", ".join(f"{k} {v:.5f}" for k, v in est.items()))
    print("\n--- tolerance against resolution (normal pulse, interpolated time)")
    for m in CRIT["ms"] + CRIT["ms_extra"]:
        if ("normal", m) in S and ("normal", m + 1) in S:
            a1, a2 = interp_event(S[("normal", m)], tr), interp_event(S[("normal", m + 1)], tr)
            b1, b2 = interp_event(S[("normal", m)], tl), interp_event(S[("normal", m + 1)], tl)
            if a1 and a2 and b1 and b2:
                gap = a2["t"] - b2["t"]
                print(f"    h = {H0 / 2 ** (m + 1):.5f}: t(1e-2) {a2['t']:.5f}, t(1e-3) {b2['t']:.5f}, gap {gap:.5f}; resolution difference from h = {H0 / 2 ** m:.5f}: tol 1e-2 {abs(a2['t'] - a1['t']):.5f}, "
                      f"tol 1e-3 {abs(b2['t'] - b1['t']):.5f}; gap / resolution difference {gap / abs(a2['t'] - a1['t']):.1f}")
    print("\n--- tolerance ladder: first-trapped-cell time (normal pulse) and the interpolated time, by tolerance, at each h")
    for kind in ("normal", "ghost", "static"):
        for m in sorted(mm for (k, mm) in S if k == kind):
            sw = S[(kind, m)]
            cells, ints = [], []
            for t in CRIT["tols"]:
                ev, ie = cell_event(sw, t), interp_event(sw, t)
                cells.append(f"{ev['t']:.4f}" if ev else "none")
                ints.append(f"{ie['t']:.5f}" if ie else "none")
            print(f"    {kind} m{m} (h = {sw['h']:.5f}): tols {CRIT['tols']}; cell " + ", ".join(cells) + "; interp " + ", ".join(ints))
    print("\n--- the h-dependence of the row minimum g at the event: normal pulse, g at x- = 2.7 (t = 3.82) and its differences")
    ms = [m for m in CRIT["ms"] + CRIT["ms_extra"] if ("normal", m) in S]
    gs = [g_at(S[("normal", m)], 2.7) for m in ms]
    print(f"    g = {fmt(gs, '{:.5e}')}, ratios {fmt(ratios(gs), '{:.3f}')}")
    if len(gs) >= 3:
        ginf = float(fit_powers([H0 / 2 ** m for m in ms[-3:]], gs[-3:], (2, 4))[0])
        print(f"    g_inf = {ginf:.5e} ((2, 4) fit on the finest three); (g - g_inf)/g_inf by level m = {fmt([(g - ginf) / ginf for g in gs], '{:.4f}')}")
    print("\n--- the static run's collapse time against h (report only): the truncation seed g ~ h^2 is amplified at the growth rate W of the unstable mode, so t_dep rises by ln(4)/W per halving")
    sm = sorted(m for (k, m) in S if k == "static")
    sd = [interp_event(S[("static", m)], tr) for m in sm]
    if sm and all(sd) and len(sm) >= 2:
        tdep = [x["t"] for x in sd]
        dd = np.diff(tdep)
        print(f"    t_dep (tol 1e-2, interpolated) = {fmt(tdep, '{:.5f}')}, per halving {fmt(dd, '{:.5f}')}; ln(4)/W_exact = {math.log(4) / W_D5:.5f} (W_exact(D = 5) = {W_D5:.6f}); W from the last difference {math.log(4) / dd[-1]:.6f}")
        ls_, hs_, ts_ = ext.get(tr, ([], [], []))
        if len(ts_) >= 4 and not any(math.isnan(x) for x in ts_):
            tinf = limit4(hs_, ts_)
            fr = [(m, math.exp(-W_D5 * (t - tinf))) for m, t in zip(sm, tdep) if m in ls_]
            print(f"    seed fraction e^(-W (t_dep - t_inf)) (the truncation seed over the pulse's, t_inf = {tinf:.5f}) by level m = " + ", ".join(f"{m}: {f:.4f}" for m, f in fr)
                  + "; successive ratios " + fmt([fr[k][1] / fr[k + 1][1] for k in range(len(fr) - 1)], "{:.3f}"))
    print("\n--- the ghost pulse: t_inf estimates (interpolated time) on the finest levels")
    for tol in (tr, tl):
        ls_, hs_, ts_ = series(S, "ghost", CRIT["ms"] + CRIT["ms_extra"], tol, "interp")
        if len(ts_) >= 4 and not any(math.isnan(x) for x in ts_):
            for end in range(len(ts_), 3, -1):
                print(f"    tol {tol:g}, finest level m = {ls_[end - 1]}: " + ", ".join(f"{k} {v:.5f}" for k, v in inf_estimates(hs_[:end], ts_[:end]).items()))
    print("\n--- early-time g (the static wormhole's truncation error): g(x- = 1.0), normal pulse and static run, and g / h^2")
    for m in sorted(m for (k, m) in S if k == "static"):
        if ("normal", m) in S:
            gn, gs_ = g_at(S[("normal", m)], 1.0), g_at(S[("static", m)], 1.0)
            h = H0 / 2 ** m
            print(f"    m{m}: normal {gn:.5e}, static {gs_:.5e}, relative difference {abs(gn - gs_) / abs(gs_):.2e}, g/h^2 (static) {gs_ / h ** 2:.4f}")


def main():
    global MY_MUT
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    mut = raw = None
    six = "--suite=six" in rest
    i213 = I213
    for x in rest:
        if x.startswith("--mutate="):
            mut = x.split("=", 1)[1]
        elif x.startswith("--raw="):
            raw = x.split("=", 1)[1]
        elif x.startswith("--i213="):
            i213 = x.split("=", 1)[1]
    if mut:
        known = set(DN_MUT) | set(OWN_MUT) | set(EXP_MUT)
        if mut not in known:
            sys.exit(f"unknown mutation {mut}; known: {', '.join(sorted(known))}")
        if mut in DN_MUT:
            dn.MUT = mut
        elif mut in EXP_MUT:
            expansion.EMUT = mut
        else:
            MY_MUT = mut
    if cmd == "job":
        job([x for x in rest if not x.startswith("--mutate=")])
    elif cmd == "analyze":
        bad = analyze_suite(load_runs(raw), "record", i213)
        sys.exit(1 if bad else 0)
    elif cmd in ("mutate", "dev"):
        S = mini_suite(six)
        bad = analyze_suite(S, "mini6" if six else "mini", i213)
        if cmd == "mutate":
            want = set(MUTATIONS.get(mut, [])) | (set(MUTATIONS_SIX.get(mut, [])) if six else set())
            fired = set(bad) - BASE_FAIL
            print(f"mutation {mut}{' (six)' if six else ''}: declared target {sorted(want)}; fired {sorted(fired)}; " + ("exactly the declared set" if fired == want else
                  f"MISMATCH: missing {sorted(want - fired)}, extra {sorted(fired - want)}"))
    else:
        sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
