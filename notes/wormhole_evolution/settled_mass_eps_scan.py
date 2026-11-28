#!/usr/bin/env python3
"""Scan the departure threshold eps for the 24 settled-mass members (#323). D = 4, delta = 1e-8, h = 0.005. Stored runs only; nothing is evolved.

#295 froze a refit y = M / r_th - M_0 = a gamma_1 + b gamma_1^2 + c rdot_th over fifteen members (P4); #305 and #313 found it misses X1 to X3 and keeps Y1 to Y3 inside 6e-5; #314 found that no reading of
the speed or the member (all at eps = 1e-3) removes the miss. #296 found that the reading's second-order part (r_th - 1 = -1.41 eps^2, rdot_th = -3.24 eps^2 at the static member) moves the relation between
eps = 1e-3 and 1e-2. This driver reads all 24 members and the symmetric member B0 at eps = 1e-3, 2e-3, 5e-3, 1e-2 from the stored rows with the reference reading (#266's `member_at`, #267's `speed_at`)
and with WJ (#314's joint fit of (r_th, s_th), imported), refits the fifteen at each eps and predicts the held-out nine (N1 to N3, X1 to X3, Y1 to Y3), with and without B0's reading at the same eps
subtracted (#296's V3). Nothing of the readers is copied: `settled_mass_speed` (#314) and `settled_mass_eps` (#296) are imported.

    python3 settled_mass_eps_scan.py analyze [--part=dev] [--mutate=NAME] [--baseline=FILE]

--part=dev reads only the fifteen and B0 (the held-out nine are not loaded: a guard raises), fits eleven of the fifteen and predicts the other four (stand-ins); the mutation effects of the raw README
were computed so, before the held-out nine were read at any eps.
Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4 (n = 2). Status words as in AGENTS.md: every number here is numerical evidence.
"""
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_speed as sp           # noqa: E402  (#314's driver: WJ, the fifteen's loader; imports #305's, #295's, #283's, #266's, #267's and everything below them unchanged)
import settled_mass_eps as e2             # noqa: E402  (#296's driver: `entry` (B0), `pnum`; its `read` and `fit_pred` are not used)
s3, s4, r, b, m, g, tl = sp.s3, sp.s4, sp.r, sp.b, sp.m, sp.g, sp.tl

SQ2 = math.sqrt(2.0)
TAU = 0.97                                  # the planted locus's lapse (as #283's planted_entry)
H = 0.005
M0 = s3.M0                                  # 0.223086
P4 = s3.CRIT3["P4"]                         # #295's frozen refit
BAR = 6e-5
GRID = (1e-3, 2e-3, 5e-3, 1e-2)             # the issue's grid (gating)
GRID_FINE = tuple(1e-3 * 10.0 ** (k / 8.0) for k in range(9))      # post hoc: 1e-3 to 1e-2 in eight log steps
GRID_EXT = (2e-2, 5e-2)                     # post hoc: the departures #296 also read
READ4 = ("REF", "WJ", "REF-V3", "WJ-V3")
MUT = None
PART = "record"
REFERENCE_NAMES = ("B0.025", "B0.05", "B0.1", "B0.125", "e7", "e9", "e10", "e11", "e12", "W1", "W2", "W3", "C1", "C2", "C3")
NAMES_N, NAMES_X, NAMES_Y = ("N1", "N2", "N3"), ("X1", "X2", "X3"), ("Y1", "Y2", "Y3")
HELD = NAMES_N + NAMES_X + NAMES_Y
DEV_TEST = ("B0.05", "e9", "W2", "C2")                                # development stand-ins for the held-out nine (fit over the other eleven)
DEV_FIT = tuple(n for n in REFERENCE_NAMES if n not in DEV_TEST)
OUT296 = os.path.join(HERE, "settled_mass_eps_output.txt")
OUT314 = os.path.join(HERE, "settled_mass_speed_output.txt")

CRIT = dict(
    bar=BAR,
    # printed-number controls are compared at half a unit of the last printed digit (no bar of mine)
    bar_dep=3e-6,                    # sp's DEP bar (own ln-linear departure against `departure_time`): 1.8e-6 at eps = 1e-3
    mono_lo=1.9, mono_hi=2.4,        # t_dep(10 eps) - t_dep(eps) = ln 10 / lambda = 1.95 to 2.1 (#296); the upper bound allows the stored pair's growth rate to differ
    # planted reader (PRD): against the expected reading of an independent implementation (linear interpolation of the planted rows, #267's estimator of sp)
    bar_prd_t=2e-5, bar_prd_g=1e-5, bar_prd_r=1e-7, bar_prd_v=5e-6,
    bar_pl2=1e-6,                    # planted scan: the reader's and the fit's M - predicted against the analytic expectation, every eps and reading
    bar_pl3=1e-9,                    # planted scan with a known deformation
    move_rel=0.25,                   # X's miss "moves" if its largest value changes by more than 25 % of its value at eps = 1e-3 anywhere on the grid
    alpha=-1.41,                     # planted second-order part of the mean throat radius: r_mean = r_th + alpha (q / r_th)^2 r_th (#296: -1.41 at the static member)
    planted_seed=323,
)
results = []
BASE = set()


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'POST HOC, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        new_out = [c for c in new if c.startswith(OUTCOME)]
        new_rec = [c for c in new if c in REC_ONLY]
        new_core = [c for c in new if c not in new_out and c not in new_rec]
        want = sorted(MUTATIONS.get(MUT, []))
        ok = new_core == want
        rec_txt = ""
        if PART == "record" and MUT in MUT_REC:
            ok = ok and new_rec == sorted(MUT_REC[MUT])
            rec_txt = f"; record-only controls newly fired {new_rec}, declared {sorted(MUT_REC[MUT])}"
        elif new_rec:
            rec_txt = f"; record-only controls newly fired (not declared) {new_rec}"
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; controls and planted checks newly fired {new_core}, declared {want}{rec_txt}; outcome checks newly fired (not declared) {new_out}: {'MATCH' if ok else 'DIFFERENT'}")
        return 0 if ok else 1
    return 1 if nfail else 0


def fmt(x, f="+.2e"):
    return format(x, f)


def elab(eps):
    return f"{eps:.4g}"


# --------------------------------------------------------------------------------------------------------------------
# the stored points
# --------------------------------------------------------------------------------------------------------------------
def load(part):
    """The fifteen (and, in the record, N1 to N3, X1 to X3, Y1 to Y3) with their plateau M, and B0 (the static member). In the dev partition the held-out nine are not loaded."""
    if part == "dev":
        keep = s3.POINTS3
        s3.POINTS3 = ()          # sp.load_points reads N1 to N3 through this tuple: none in the development partition
        try:
            P = sp.load_points("dev")
        finally:
            s3.POINTS3 = keep
    else:
        P = sp.load_points("all")
    B0 = dict(name="B0", grp="B0", e=e2.entry("B0", H), M=None)
    return P, B0


def guard(p):
    if PART == "dev" and p["name"] in HELD:
        raise RuntimeError(f"development partition: {p['name']} must not be read")


# --------------------------------------------------------------------------------------------------------------------
# the readings at one eps: REF (#266's member_at on the pair's mean, #267's speed_at there) and WJ (#314's joint fit, same departure)
# --------------------------------------------------------------------------------------------------------------------
_REF, _WJ = {}, {}
_KEEP = []


def ref_read(p, eps):
    guard(p)
    key = (p["name"], eps)
    if key not in _REF:
        e_use = eps
        if mut("eps_swap") and eps == 1e-2:
            e_use = 1e-3
        if mut("dep_eps"):
            e_use = eps * 10.0
        mem = b.member_at(p["e"], e_use, "m")
        t_sp = mem["t_dep"]
        if mut("speed_t1"):
            t_sp = b.member_at(p["e"], 1e-3, "m")["t_dep"]          # the speed read at eps = 1e-3's departure, not at the eps being scanned
        _REF[key] = dict(t_dep=mem["t_dep"], g1=mem["g1"], rth=mem["r_th"], rdot=m.speed_at(p["e"]["loc"], t_sp))
    return _REF[key]


def wj_read(p, eps):
    guard(p)
    key = (p["name"], eps)
    if key not in _WJ:
        ref = ref_read(p, eps)
        g1, rt = sp.member_read(p, "WJ", ref["t_dep"])
        _WJ[key] = (g1, rt)
    return _WJ[key]


def finite(x):
    return all(np.isfinite(v) for v in x)


def reading_sets(P, B0, eps):
    """dict reading -> dict name -> (gamma_1, r_th, rdot_th) for REF, WJ, REF-V3, WJ-V3 at eps. V3 subtracts B0's r_th - 1 and rdot_th at the same eps (#296's V3) from every member."""
    ref = {p["name"]: ref_read(p, eps) for p in P}
    wj = {p["name"]: wj_read(p, eps) for p in P}
    e_b = 1e-3 if mut("b0_stale") else eps
    b_ref, b_wj = ref_read(B0, e_b), wj_read(B0, e_b)
    sgn = -1.0 if mut("v3_sign") else 1.0
    out = {"REF": {}, "WJ": {}, "REF-V3": {}, "WJ-V3": {}}
    for n, x in ref.items():
        out["REF"][n] = (x["g1"], x["rth"], x["rdot"])
        out["WJ"][n] = (wj[n][0], wj[n][1], x["rdot"])
        out["REF-V3"][n] = (x["g1"], x["rth"] - sgn * (b_ref["rth"] - 1.0), x["rdot"] - sgn * b_ref["rdot"])
        out["WJ-V3"][n] = (wj[n][0], wj[n][1] - sgn * (b_wj[1] - 1.0), x["rdot"] - sgn * b_ref["rdot"])
    return out, ref, dict(ref=b_ref, wj=b_wj)


# --------------------------------------------------------------------------------------------------------------------
# the refit and the prediction (P4: y = M / r_th - M_0 = a g + b g^2 + c rdot, plain least squares, no intercept, no weights)
# --------------------------------------------------------------------------------------------------------------------
def m0v():
    return 0.223095 if mut("m0_shift") else M0


def columns(R, names):
    return (np.array([R[n][0] for n in names], float), np.array([R[n][1] for n in names], float), np.array([R[n][2] for n in names], float))


def predict(co, g1, rth, rdot, m0=None):
    m0 = m0v() if m0 is None else m0
    c = co[2] * (0.8 if mut("coef_c") else 1.0)
    scale = np.ones_like(rth) if mut("no_rscale") else rth
    return scale * (m0 + co[0] * g1 + co[1] * g1 ** 2 + c * rdot)


def scan(R, M, fit_names, test_names, m0=None):
    """Refit over `fit_names`, predict `test_names`. Returns the coefficients, M - predicted at the test members, and in-sample and leave-one-out M - predicted of the fit members."""
    m0 = m0v() if m0 is None else m0
    if mut("drop_pt"):
        fit_names = tuple(n for n in fit_names if n != "e12")
    g1, rth, rdot = columns(R, fit_names)
    Mf = np.array([M[n] for n in fit_names], float)
    co = s3.fit(g1, rth, rdot, Mf, "P4", m0=m0)
    ins = Mf - predict(co, g1, rth, rdot, m0)
    loo = []
    for k in range(len(fit_names)):
        idx = [j for j in range(len(fit_names)) if j != k]
        ck = s3.fit(g1[idx], rth[idx], rdot[idx], Mf[idx], "P4", m0=m0)
        loo.append(Mf[k] - float(predict(ck, g1[k:k + 1], rth[k:k + 1], rdot[k:k + 1], m0)[0]))
    gt, rt, vt = columns(R, test_names)
    Mt = np.array([M[n] for n in test_names], float)
    return dict(co=co, res=Mt - predict(co, gt, rt, vt, m0), ins=ins, loo=np.array(loo), fit=fit_names, test=test_names)


def first_exit(series, bar=BAR):
    """series: list of (eps, residuals). The first eps at which some |residual| exceeds the bar; None if none does."""
    exits = [e for e, rs in series if float(np.max(np.abs(rs))) > bar]
    if not exits:
        return None
    return exits[-1] if mut("exit_last") else exits[0]


def moves(vals, rel=None):
    """vals: the largest miss at each eps of the grid, first = eps 1e-3. True if it changes by more than `rel` of its first value anywhere."""
    rel = CRIT["move_rel"] if rel is None else rel
    if mut("moves_never"):
        return False
    return bool(max(abs(v - vals[0]) for v in vals) > rel * abs(vals[0]))


# --------------------------------------------------------------------------------------------------------------------
# printed numbers of the earlier notes (parsed at run time; compared at half a unit of the last printed digit)
# --------------------------------------------------------------------------------------------------------------------
def parse296_members():
    """#296's member table at eps = 1e-3 and 1e-2: name -> dict(t=(v1, v2), g1, rth, rdot) of (value, half-unit) pairs."""
    out = {}
    names = set(REFERENCE_NAMES) | set(HELD) | {"B0"}
    for ln in open(OUT296):
        parts = ln.split("|")
        if len(parts) != 5:
            continue
        a = parts[0].split()
        if not a or a[0] not in names or len(a) != 4:
            continue
        gg, rr, vv = parts[1].split(), parts[2].split(), parts[3].split()
        out[a[0]] = dict(t=(e2.pnum(a[1]), e2.pnum(a[2])), g1=(e2.pnum(gg[0]), e2.pnum(gg[1])), rth=(e2.pnum(rr[0]), e2.pnum(rr[1])), rdot=(e2.pnum(vv[0]), e2.pnum(vv[1])))
    return out


def parse296_fifteen():
    """#296's in-sample and leave-one-out errors of the fifteen (x1e-6, integers) at eps = 1e-3 and 1e-2: {eps: dict(ins={name: v}, loo={name: v})}."""
    out, cur, lab = {}, None, None
    for ln in open(OUT296):
        mt = re.match(r"^\s+fifteen at eps = (\S+):", ln)
        if mt:
            cur = float(mt.group(1))
            out[cur] = dict(ins={}, loo={})
            continue
        mt = re.match(r"^\s+(in-sample|leave-one-out) \(x1e-6\): (.*)$", ln)
        if mt and cur is not None and cur in out and not out[cur][("ins" if mt.group(1) == "in-sample" else "loo")]:
            lab = "ins" if mt.group(1) == "in-sample" else "loo"
            for tok in mt.group(2).split(", "):
                nm, v = tok.split()
                out[cur][lab][nm] = float(v) * 1e-6
    return out


def parse296_b0():
    """#296's symmetric member against eps: {eps: (t_dep, r_th - 1, rdot_th)} of (value, half-unit) pairs."""
    out, on = {}, False
    for ln in open(OUT296):
        if "rdot_th/eps^2   t_dep" in ln:
            on = True
            continue
        if on:
            t = ln.split()
            if len(t) == 6:
                out[float(t[0])] = (e2.pnum(t[5]), e2.pnum(t[1]), e2.pnum(t[3]))
            elif t:
                break
    return out


def parse296_t2():
    """#296's T2 residuals (the fifteen's refit predicting N1 to N3) at eps = 2e-3, 5e-3, 2e-2, 5e-2 (the scan table) and at 1e-3, 1e-2 (the T2 block): {eps: [(v, half), ...]}."""
    out = {}
    cur = None
    for ln in open(OUT296):
        mt = re.match(r"^    ([0-9.]+)\s+\| ", ln)
        if mt and "T2" not in ln:
            cur = float(mt.group(1))
            continue
        mt = re.match(r"^\s+T1 residuals \(M_0 = 0.223086\): .*; T2: (.*)$", ln)
        if mt and cur is not None:
            out[cur] = [e2.pnum(x.split()[1]) for x in mt.group(1).split(", ")]
            cur = None
            continue
        mt = re.match(r"^\s+eps = (1e-2|1e-3): \(a, b, c\) = .*M - predicted: (N1 \S+, N2 \S+, N3 \S+);", ln)
        if mt and "in-sample" in ln and "N1" in ln:
            out[float(mt.group(1))] = [e2.pnum(x.split()[1].rstrip(",")) for x in mt.group(2).split(", ")]
    return out


def parse314_fit():
    """#314's refit table at eps = 1e-3: reading -> dict(co=[(v, half)]*3, ins, loo, N=[...], X=[...], Y=[...])."""
    out, on = {}, False
    for ln in open(OUT314):
        if ln.startswith("== refit over the fifteen with each reading"):
            on = True
            continue
        if on and ln.startswith("    supplementary"):
            break
        if on:
            parts = ln.split("|")
            if len(parts) == 4:
                a = parts[0].split()
                if a and a[0] in ("REF", "WJ"):
                    out[a[0]] = dict(co=[e2.pnum(x) for x in a[1:4]], ins=e2.pnum(a[4]), loo=e2.pnum(a[5]),
                                     N=[e2.pnum(x) for x in parts[1].split()], X=[e2.pnum(x) for x in parts[2].split()], Y=[e2.pnum(x) for x in parts[3].split()])
    return out


def parse314_member():
    """#314's member table at eps = 1e-3: name -> dict(g1, rth, dg_WJ, dr_WJ) of (value, half-unit) pairs (g1 and r_th of the reference reading; WJ's change of both)."""
    out, on = {}, False
    for ln in open(OUT314):
        if ln.startswith("== the member at t_dep"):
            on = True
            continue
        if on and not ln.strip():
            break
        if on:
            parts = ln.split("|")
            if len(parts) == 3:
                a, d1, d2 = parts[0].split(), parts[1].split(), parts[2].split()
                if len(a) == 3 and len(d1) == 3 and len(d2) == 2:
                    out[a[0]] = dict(g1=e2.pnum(a[1]), rth=e2.pnum(a[2]), dg=e2.pnum(d1[1]), dr=e2.pnum(d2[0]))
    return out


def within(x, pn):
    """|x - printed| <= half a unit of the printed last digit (plus 1e-12 for the float parse)."""
    return abs(x - pn[0]) <= pn[1] + 1e-12


# --------------------------------------------------------------------------------------------------------------------
# planted cases: pairs with a known second-order part and a known drift, through the readers; a known deformation through the scan
# --------------------------------------------------------------------------------------------------------------------
def planted_parts(g0, r0, v, delta, alpha, static=False):
    """Returns parts(t) -> (r_th, gamma_1, odd q, second-order part s2) of the planted pair: the mean throat radius is r_th + s2, s2 = alpha (q / r_th)^2 r_th, q = Q0 delta e^{lambda t} r_th."""
    def parts(tt):
        tt = np.asarray(tt, float)
        if static:
            rt, gt = np.full_like(tt, r0), np.full_like(tt, g0)
        else:
            rt, gt = r.planted_traj(tt, g0, r0, v)
        qr = m.Q0 * delta * np.exp(m.LAM_T * tt)
        return rt, gt, qr * rt, alpha * qr ** 2 * rt
    return parts


def planted_entry(parts, h):
    """A planted stored run: the pair's locus (tau = 0.97 t) and profile rows every 0.5 in t carrying the exact static member of the planted (r_th + s2, gamma_1)."""
    dt = h / SQ2
    t = np.arange(2.0, 34.0, dt)
    rt, gt, q, s2 = parts(t)
    s = np.arange(len(t))
    loc = dict(s_a=s, s_b=s, t_a=t, t_b=t, tau_a=TAU * t, tau_b=TAU * t, r_a=rt + s2 - q, r_b=rt + s2 + q)
    rows = []
    r_pts = np.array(tl.STALL["r_pts"], float)
    for tk in np.arange(3.0, 30.0 + 1e-9, 0.5):
        rt_k, g_k, q_k, s2_k = (float(x) for x in parts(np.array(tk)))
        rth_k = rt_k + s2_k
        s_k = g_k / math.sqrt(1 + g_k * g_k)
        Mp, Mm = tl.member_M(r.ND, rth_k, s_k, r_pts * rth_k)
        rows.append(dict(s=int(round(tk * SQ2 / h)), t=float(tk), r_th=rth_k, r_th_a=rth_k, s_m=s_k, rr_m=(r_pts * rth_k).tolist(), Mp_m=Mp.tolist(), Mm_m=Mm.tolist(),
                         rr_a=(r_pts * rth_k).tolist(), Mp_a=Mp.tolist(), Mm_a=Mm.tolist()))
    d = dict(h=h, loc=loc, m=dict(rows=rows))
    _KEEP.append(d)                 # `sp.fit_row` caches by id(row): a planted entry must outlive the run so that no id is reused
    return d


def planted_truth(parts, entry, eps):
    """The analytic truth at the departure of eps (|odd| / mean r = eps, by root finding), and the expected reading of an independent implementation: linear interpolation of the planted rows' r_th at the
    true departure (the readers' own convention between slices every 0.5 in t), #267's estimator of `sp` (S0, written there) at the true departure, the exact derivative of the mean r against tau."""
    from scipy.optimize import brentq

    def f(tt):
        rt, gt, q, s2 = parts(tt)
        return float(q / (rt + s2)) - eps
    td = brentq(f, 8.0, 17.0, xtol=1e-13)
    rt, gt, q, s2 = parts(np.array(td))
    rows = entry["m"]["rows"]
    ts = np.array([x["t"] for x in rows])
    r_exp = float(np.interp(td, ts, [x["r_th"] for x in rows]))
    t, tau, rr, odd = sp.pair_mean(entry["loc"])
    v_exp = sp.speeds_at(t, tau, rr, td)["S0"]
    d = 1e-5
    v_exact = float((parts(np.array(td + d))[0] + parts(np.array(td + d))[3] - parts(np.array(td - d))[0] - parts(np.array(td - d))[3]) / (2 * d) / TAU)
    return dict(t=td, r_exact=float(rt + s2), g=float(gt), r_exp=r_exp, v_exp=v_exp, v_exact=v_exact)


PLANTED_TRAJ = ((0.012, 0.9970, -1.0e-3), (0.048, 0.9990, 2.0e-4), (0.075, 1.0080, 2.0e-3), (0.012, 1.0010, 1.0e-3))      # (gamma_1, r_th at t = 13.5, late speed per unit t), as #283's


def check_prd():
    """PRD: planted pairs with a known second-order part (alpha = -1.41) and drift, at h = 0.01 and 0.005, through the REF reader (member_at, speed_at) and WJ at every eps of the grid. Gated: the reading against
    the expected reading of an independent implementation (t_dep, gamma_1, r_th, rdot_th); reported: against the exact analytic values (linear interpolation of the rows every 0.5 in t and the window of the speed
    are the readers' own and grow as eps^2 with the second-order part)."""
    worst = {k: [0.0, 0.0, 0.0, 0.0] for k in ("REF", "WJ")}
    exact = {eps: [0.0, 0.0, 0.0] for eps in GRID}
    for g0, r0, v in PLANTED_TRAJ:
        for h in (0.01, 0.005):
            parts = planted_parts(g0, r0, v, 1e-8, CRIT["alpha"])
            en = planted_entry(parts, h)
            p = dict(name="planted", grp="planted", e=en)
            for eps in GRID:
                tr = planted_truth(parts, en, eps)
                x = ref_read(dict(p, name=f"pl{g0}{r0}{v}{h}"), eps)
                wj = wj_read(dict(p, name=f"pl{g0}{r0}{v}{h}"), eps)
                for k, (gg, rr_) in (("REF", (x["g1"], x["rth"])), ("WJ", wj)):
                    err = (abs(x["t_dep"] - tr["t"]), abs(gg - tr["g"]), abs(rr_ - tr["r_exp"]), abs(x["rdot"] - tr["v_exp"]))
                    worst[k] = [max(a_, b_) for a_, b_ in zip(worst[k], err)]
                exact[eps] = [max(exact[eps][0], abs(x["rth"] - tr["r_exact"])), max(exact[eps][1], abs(x["rdot"] - tr["v_exact"])), max(exact[eps][2], abs(wj[1] - tr["r_exact"]))]
    for k in ("REF", "WJ"):
        w = worst[k]
        bars = (CRIT["bar_prd_t"], CRIT["bar_prd_g"], CRIT["bar_prd_r"], CRIT["bar_prd_v"])
        ok = all(x <= y for x, y in zip(w, bars)) if k == "REF" else (w[1] <= bars[1] and w[2] <= bars[2])
        check(f"PRD_{k}", f"planted pairs with a second-order part and drift (4 trajectories, h = 0.01 and 0.005) through the {k} reader at eps = {', '.join(elab(e_) for e_ in GRID)}: " +
              ("departure time, gamma_1, r_th and rdot_th equal the expected reading of an independent implementation" if k == "REF" else "gamma_1 and r_th equal the expected reading"),
              ok, f"max |reading - expected|: t_dep {w[0]:.1e} (bar {bars[0]:g}), gamma_1 {w[1]:.1e} ({bars[1]:g}), r_th {w[2]:.1e} ({bars[2]:g}), rdot_th {w[3]:.1e} ({bars[3]:g})" if k == "REF" else
              f"max error gamma_1 {w[1]:.1e} (bar {bars[1]:g}), r_th {w[2]:.1e} (bar {bars[2]:g})")
    print("    PRD against the exact analytic values (reported, gates nothing): the reading's interpolation between rows every 0.5 in t and the speed's window")
    for eps in GRID:
        print(f"      eps {elab(eps):>6s}: |r_th(REF) - exact| {exact[eps][0]:.2e}, |r_th(WJ) - exact| {exact[eps][2]:.2e}, |rdot_th(REF) - exact| {exact[eps][1]:.2e}; the second-order part is {abs(CRIT['alpha']) * eps ** 2:.2e} in r_th")


def planted_set(rng):
    """24 planted members: (name, g0, r0, v). The fifteen's and held-out nine's parameters are made up (ranges of the stored ones); X-like members have the larger speeds."""
    fit = []
    g0s = [0.003, 0.012, 0.030, 0.048, 0.060, 0.075, 0.0925, 0.012, 0.048, 0.075, 0.012, 0.048, 0.075, 0.040, 0.020]
    for k, g0 in enumerate(g0s):
        fit.append((f"p{k}", g0, float(rng.uniform(0.995, 1.015)), float(rng.uniform(-1.0e-3, 2.0e-3))))
    held = [("pN1", 0.012, 0.9985, -6.0e-4), ("pN2", 0.048, 0.9990, -1.4e-4), ("pN3", 0.075, 1.0090, 1.5e-3),
            ("pX1", 0.012, 0.9950, -1.1e-3), ("pX2", 0.048, 0.9960, -2.7e-3), ("pX3", 0.075, 1.0000, -2.4e-3),
            ("pY1", 0.0394, 0.9990, -6.2e-4), ("pY2", 0.0768, 0.9975, -1.2e-3), ("pY3", 0.0943, 1.0010, -4.0e-4)]
    return fit, held


def check_pl2():
    """PL2: 24 planted members (known drift, second-order part alpha = -1.41, and M from P4's form at the true state at eps = 1e-3) and a planted B0 through the REF and WJ readers, the refit over the fifteen
    and the prediction of the nine, at every eps of the grid, REF, WJ, REF-V3, WJ-V3. Expected: the analytic readings (independent implementation, see planted_truth), a refit by the normal equations
    (not lstsq), the planted B0's analytic offset subtracted. Gated: the scan's M - predicted against the expected, 5e-6, at all 9 members, 4 eps, 4 readings."""
    rng = np.random.default_rng(CRIT["planted_seed"])
    fit, held = planted_set(rng)
    mem_ = fit + held
    ent, par, par0 = {}, {}, {}
    for nm, g0, r0, v in mem_:
        par[nm] = planted_parts(g0, r0, v, 1e-8, CRIT["alpha"])
        par0[nm] = planted_parts(g0, r0, v, 1e-8, 0.0)
        ent[nm] = planted_entry(par[nm], H)
    pb = planted_parts(0.0, 1.0, 0.0, 1e-8, CRIT["alpha"], static=True)
    eb = planted_entry(pb, H)
    # M: the form at the true (no second-order part) state at eps = 1e-3's departure
    Mm_ = {}
    for nm, g0, r0, v in mem_:
        tr = planted_truth(par0[nm], planted_entry(par0[nm], H), 1e-3)
        Mm_[nm] = tr["r_exact"] * (M0 + P4[0] * tr["g"] + P4[1] * tr["g"] ** 2 + P4[2] * tr["v_exact"])
    P = [dict(name=nm, grp="pl", e=ent[nm]) for nm, *_ in mem_]
    B0p = dict(name="B0pl", grp="B0", e=eb)
    fit_n, held_n = tuple(x[0] for x in fit), tuple(x[0] for x in held)
    worst, mx_exp = 0.0, 0.0
    info = []
    for eps in GRID:
        R, _, _ = reading_sets(P, B0p, eps)
        # expected readings (independent)
        E = {}
        for nm, g0, r0, v in mem_:
            tr = planted_truth(par[nm], ent[nm], eps)
            E[nm] = (tr["g"], tr["r_exp"], tr["v_exp"])
        trb = planted_truth(pb, eb, eps)
        for k in READ4:
            Rk = R[k]
            Ek = dict(E)
            if k.endswith("V3"):
                Ek = {nm: (x[0], x[1] - (trb["r_exp"] - 1.0), x[2] - trb["v_exp"]) for nm, x in E.items()}
            sc = scan(Rk, Mm_, fit_n, held_n)
            A = np.stack([[Ek[nm][0], Ek[nm][0] ** 2, Ek[nm][2]] for nm in fit_n])
            y = np.array([Mm_[nm] / Ek[nm][1] - M0 for nm in fit_n])
            co = np.linalg.solve(A.T @ A, A.T @ y)
            exp_res = np.array([Mm_[nm] - Ek[nm][1] * (M0 + co[0] * Ek[nm][0] + co[1] * Ek[nm][0] ** 2 + co[2] * Ek[nm][2]) for nm in held_n])
            d = float(np.max(np.abs(sc["res"] - exp_res)))
            worst = max(worst, d)
            mx_exp = max(mx_exp, float(np.max(np.abs(exp_res))))
            info.append((eps, k, d, float(np.max(np.abs(exp_res)))))
    for eps in GRID:
        print(f"    PL2 eps {elab(eps):>6s}: " + "; ".join(f"{k} expected max |M - pred| {x[3]:.2e}, scan - expected {x[2]:.1e}" for k in READ4 for x in info if x[0] == eps and x[1] == k))
    check("PL2", "24 planted members with drift and a second-order part (alpha = -1.41) through the readers, the refit and the prediction, REF, WJ, REF-V3, WJ-V3 at eps = 1e-3, 2e-3, 5e-3, 1e-2: M - predicted of the nine "
          "equals the analytic expectation (an independent implementation: root-found departure, interpolated rows, #267's estimator, normal equations, the planted B0's offset)", worst <= CRIT["bar_pl2"],
          f"max |scan - expected| {worst:.1e} (bar {CRIT['bar_pl2']:g}); the expected misses reach {mx_exp:.1e} (bar {BAR:g})")


def check_pl3():
    """PL3: planted clean readings (no drift, no second-order part: the true state) and M from P4's form exactly; a known deformation of the held-out speeds, rdot x (1 - kappa_g(eps)), with kappa chosen so
    that the largest |M - predicted| of each group at each eps of the grid is the declared table. The scan returns the table to 1e-9; the first exits are N 1e-2, X 5e-3, Y none; N and X move with eps, Y does not."""
    rng = np.random.default_rng(CRIT["planted_seed"] + 1)
    fit, held = planted_set(rng)
    names = [x[0] for x in fit + held]
    st = {}
    for nm, g0, r0, v in fit + held:
        st[nm] = (g0, r0, v / TAU)
    Mm_ = {nm: s[1] * (M0 + P4[0] * s[0] + P4[1] * s[0] ** 2 + P4[2] * s[2]) for nm, s in st.items()}
    target = {"N": (1e-6, 2e-5, 5e-5, 9e-5), "X": (1e-5, 4e-5, 8e-5, 1.5e-4), "Y": (2e-5, 2.2e-5, 2.4e-5, 2.1e-5)}
    grp = {nm: nm[1] for nm, *_ in held}
    fit_n, held_n = tuple(x[0] for x in fit), tuple(x[0] for x in held)
    worst_tab, series = 0.0, {"N": [], "X": [], "Y": []}
    for i, eps in enumerate(GRID):
        R = {nm: (s[0], s[1], s[2]) for nm, s in st.items()}
        for G in "NXY":
            mem_g = [nm for nm in held_n if grp[nm] == G]
            unit = max(abs(st[nm][1] * P4[2] * st[nm][2]) for nm in mem_g)
            kap = target[G][i] / unit
            for nm in mem_g:
                R[nm] = (R[nm][0], R[nm][1], R[nm][2] * (1.0 - kap))
        sc = scan(R, Mm_, fit_n, held_n)
        for G in "NXY":
            idx = [k for k, nm in enumerate(held_n) if grp[nm] == G]
            mxr = float(np.max(np.abs(sc["res"][idx])))
            worst_tab = max(worst_tab, abs(mxr - target[G][i]))
            series[G].append((eps, sc["res"][idx]))
    ex = {G: first_exit(series[G]) for G in "NXY"}
    mv = {G: moves([float(np.max(np.abs(rs))) for _, rs in series[G]]) for G in "NXY"}
    ok = worst_tab <= CRIT["bar_pl3"] and ex == {"N": 1e-2, "X": 5e-3, "Y": None} and mv == {"N": True, "X": True, "Y": False}
    check("PL3", "planted clean members with a known speed deformation per group and eps (table of the largest |M - predicted|: N 1e-6, 2e-5, 5e-5, 9e-5; X 1e-5, 4e-5, 8e-5, 1.5e-4; Y 2e-5, 2.2e-5, 2.4e-5, 2.1e-5): "
          "the scan returns the table to 1e-9, the first exits are N 1e-2, X 5e-3, Y none, N and X move by more than 25 % of their first value and Y (2e-5 to 2.4e-5) does not", ok,
          f"max |table - scan| {worst_tab:.1e} (bar {CRIT['bar_pl3']:g}); first exits {ex}; moves {mv}")


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def analyze_cmd():
    t0 = time.time()
    full = PART in ("record", "dryrun")          # dryrun: the record's code path with nine of the fifteen as the "held-out" names (in-sample); a code test, its numbers mean nothing
    P, B0 = load("record" if PART == "record" else "dev")
    byname = {p["name"]: p for p in P}
    fifteen = tuple(n for n in REFERENCE_NAMES)
    fit_n, test_n = (fifteen, HELD) if full else (DEV_FIT, DEV_TEST)
    allp = [byname[n] for n in fifteen] + ([byname[n] for n in HELD] if PART == "record" else [])
    Mv = {p["name"]: p["M"] for p in P}
    print(f"== part {PART}: {len(allp)} members (" + ("the fifteen and the held-out nine" if PART == "record" else ("the fifteen; DRY RUN: nine of them stand for the held-out names, in-sample" if PART == "dryrun" else "the fifteen; the held-out nine are not loaded")) + f") and B0, h = {H}, grid {', '.join(elab(e_) for e_ in GRID)}"
          + (f"; fit {len(fit_n)}, stand-ins {test_n}" if PART == "dev" else ""))
    # ---- the readings at every eps
    RS, REFS, B0S = {}, {}, {}
    miss = []
    for eps in GRID:
        RS[eps], REFS[eps], B0S[eps] = reading_sets(allp, B0, eps)
        for p in allp:
            if not finite(REFS[eps][p["name"]].values()) or not finite(wj_read(p, eps)):
                miss.append(f"{p['name']}@{eps:g}")
    check("CFG", "M_0 = 0.223086 and the frozen P4 of #295; the fifteen are those of #295; the grid is the issue's; bar 6e-5", abs(M0 - 0.223086) < 1e-12 and len(fifteen) == 15 and GRID == (1e-3, 2e-3, 5e-3, 1e-2) and BAR == 6e-5
          and len(P4) == 3, f"M_0 {M0}, P4 {P4}")
    check("RUNS", "every member and B0 reads at every eps of the grid with finite (t_dep, gamma_1, r_th, rdot_th) under REF and WJ", not miss and finite(REFS[1e-3]["B0.025"].values()), f"missing {miss}" if miss else "")
    # ---- the departure moves by ln 10 / lambda per decade; own departure against member_at's
    tdel, dep_err = [], 0.0
    for p in allp:
        for eps in GRID:
            t, tau, rr, odd = sp.pair_mean(p["e"]["loc"])
            own = sp.dep_own(t, rr, odd, eps=eps * (10.0 if mut("dep_eps") else 1.0))
            dep_err = max(dep_err, abs(own - REFS[eps][p["name"]]["t_dep"]))
        tdel.append(REFS[1e-2][p["name"]]["t_dep"] - REFS[1e-3][p["name"]]["t_dep"])
    check("DEPX", "the departure time written in `settled_mass_speed` (ln-linear in |odd|/r = eps) equals #266's `departure_time` to 3e-6 at every member and eps of the grid", dep_err <= CRIT["bar_dep"], f"max {dep_err:.1e}")
    mono = all(all(REFS[GRID[i + 1]][p["name"]]["t_dep"] > REFS[GRID[i]][p["name"]]["t_dep"] for i in range(len(GRID) - 1)) for p in allp)
    check("MONO", "t_dep increases with eps at every member, and t_dep(1e-2) - t_dep(1e-3) is 1.9 to 2.4 (ln 10 / lambda)", mono and all(CRIT["mono_lo"] <= x <= CRIT["mono_hi"] for x in tdel), f"shift {min(tdel):.3f} to {max(tdel):.3f}")
    # ---- reading controls against the printed numbers of #296 (eps = 1e-3, 1e-2) and #314 (eps = 1e-3)
    pm = parse296_members()
    bad, ncmp = [], 0
    in296 = [p for p in allp if p["name"] in pm]               # #296 printed the fifteen and N1 to N3, not X1 to X3 or Y1 to Y3
    for p in in296:
        for j, eps in ((0, 1e-3), (1, 1e-2)):
            x = REFS[eps][p["name"]]
            for key, v in (("t", x["t_dep"]), ("g1", x["g1"]), ("rth", x["rth"]), ("rdot", x["rdot"])):
                ncmp += 1
                pn = pm[p["name"]][key][j]
                if not within(v, pn):
                    bad.append(f"{p['name']}@{eps:g} {key} {v:.7g} vs {pn[0]}")
    check("REFRD", "the reference reading (t_dep, gamma_1, r_th, rdot_th) of every member at eps = 1e-3 and 1e-2 equals #296's printed member table to half a unit of the last printed digit", not bad and ncmp == 8 * len(in296) and len(in296) == (18 if PART == "record" else 15), f"{ncmp} numbers compared ({len(in296)} members); differing {bad[:5]}")
    pb0 = parse296_b0()
    bad = []
    for eps in GRID:
        x = ref_read(B0, eps)
        for key, v, pn in (("t_dep", x["t_dep"], pb0[eps][0]), ("r_th - 1", x["rth"] - 1.0, pb0[eps][1]), ("rdot_th", x["rdot"], pb0[eps][2])):
            if not within(v, pn):
                bad.append(f"B0@{eps:g} {key} {v:.4e} vs {pn[0]}")
    check("B0CTRL", "B0's t_dep, r_th - 1 and rdot_th at eps = 1e-3, 2e-3, 5e-3, 1e-2 equal #296's printed table to half a unit of the last printed digit", not bad, f"differing {bad[:4]}")
    p15 = parse296_fifteen()
    bad, ncmp = [], 0
    for eps in (1e-3, 1e-2):
        sc15 = scan(RS[eps]["REF"], Mv, fifteen, fifteen[:1])
        for k, nm in enumerate(sc15["fit"]):
            for key, v in (("ins", sc15["ins"][k]), ("loo", sc15["loo"][k])):
                ncmp += 1
                if abs(v - p15[eps][key][nm]) > 0.5e-6 + 1e-12:
                    bad.append(f"{nm}@{eps:g} {key} {v * 1e6:+.1f} vs {p15[eps][key][nm] * 1e6:+.0f}")
    check("REF15", "the fifteen's in-sample and leave-one-out errors (M - predicted, reference reading, M_0 = 0.223086) at eps = 1e-3 and 1e-2 equal #296's printed values (x1e-6) to half a unit", not bad and ncmp == 60, f"{ncmp} numbers compared; differing {bad[:4]}")
    p314 = parse314_fit()
    pmem = parse314_member()
    bad = []
    for k in ("REF", "WJ"):
        sc15 = scan(RS[1e-3][k], Mv, fifteen, fifteen[:1])
        pr = p314[k]
        for i, (v, pn) in enumerate(zip(sc15["co"], pr["co"])):
            if not within(v, pn):
                bad.append(f"{k} coef{i} {v:.7f} vs {pn[0]}")
        for key, v in (("ins", float(np.max(np.abs(sc15["ins"])))), ("loo", float(np.max(np.abs(sc15["loo"]))))):
            if not within(v, pr[key]):
                bad.append(f"{k} {key} {v:.3e} vs {pr[key][0]}")
    check("CTRL314", "at eps = 1e-3 the refit over the fifteen with REF and WJ has #314's printed (a, b, c) and maximal in-sample and leave-one-out errors, to half a unit of the last printed digit", not bad, f"differing {bad[:4]}")
    bad = []
    for p in allp:
        if p["name"] not in pmem:
            continue
        x, w = REFS[1e-3][p["name"]], wj_read(p, 1e-3)
        pn = pmem[p["name"]]
        for key, v in (("g1", x["g1"]), ("rth", x["rth"]), ("dg", w[0] - x["g1"]), ("dr", w[1] - x["rth"])):
            if not within(v, pn[key]):
                bad.append(f"{p['name']} {key} {v:.4e} vs {pn[key][0]}")
    check("WJ314", "at eps = 1e-3 WJ's change of gamma_1 and r_th against the reference reading equals #314's printed table (and the reference's gamma_1 and r_th), to half a unit of the last printed digit", not bad, f"differing {bad[:4]}")
    sc_ref = scan(RS[1e-3]["REF"], Mv, fifteen, fifteen[:1])
    check("FRZ", "the refit over the fifteen at eps = 1e-3 (REF) returns the frozen (a, b, c) of #295 to 1e-9", float(np.max(np.abs(sc_ref["co"] - np.array(P4)))) <= 1e-9, f"max {float(np.max(np.abs(sc_ref['co'] - np.array(P4)))):.1e}")
    if PART == "record":
        bad = []
        for k in ("REF", "WJ"):
            sc = scan(RS[1e-3][k], Mv, fifteen, HELD)
            pr = p314[k]
            for G, names in (("N", NAMES_N), ("X", NAMES_X), ("Y", NAMES_Y)):
                for nm, pn in zip(names, pr[G]):
                    v = sc["res"][HELD.index(nm)]
                    if not within(v, pn):
                        bad.append(f"{k} {nm} {v:+.3e} vs {pn[0]:+.2e}")
        check("CTRL314R", "at eps = 1e-3 the reference reading and WJ reproduce #314's printed residuals at N1 to N3, X1 to X3, Y1 to Y3 (18 numbers) to half a unit of the last printed digit", not bad, f"differing {bad[:6]}")
        pt2 = parse296_t2()
        bad = []
        for eps in (1e-3, 2e-3, 5e-3, 1e-2):
            Rr = RS[eps] if eps in RS else reading_sets(allp, B0, eps)[0]          # `grid_drop` removes 5e-3 from the grid; the control reads #296's four eps
            sc = scan(Rr["REF"], Mv, fifteen, NAMES_N)
            for nm, v, pn in zip(NAMES_N, sc["res"], pt2[eps]):
                if not within(v, pn):
                    bad.append(f"{nm}@{eps:g} {v:+.3e} vs {pn[0]:+.2e}")
        check("CTRL296", "the reference reading's residuals at N1 to N3 at eps = 1e-3, 2e-3, 5e-3 and 1e-2 equal #296's printed T2 residuals (12 numbers) to half a unit of the last printed digit", not bad, f"differing {bad[:6]}")
    # ---- planted
    print("\n== planted cases")
    check_prd()
    check_pl2()
    check_pl3()

    # ---- the readings, the refits and the predictions
    print(f"\n== the members at departure, reference reading, at eps = {', '.join(elab(e_) for e_ in GRID)} (gamma_1, r_th, rdot_th; t_dep); B0 and the shifts of WJ and of the V3 subtraction")
    print("    member    " + "".join(f"| eps {elab(e_):>6s}: gamma_1   r_th       rdot_th      t_dep  " for e_ in GRID))
    for p in allp:
        print(f"    {p['name']:7s}   " + "".join(f"| {REFS[e_][p['name']]['g1']:+.6f} {REFS[e_][p['name']]['rth']:.6f} {REFS[e_][p['name']]['rdot']:+.4e} {REFS[e_][p['name']]['t_dep']:7.3f}  " for e_ in GRID))
    print("    B0 (static): " + "; ".join(f"{elab(e_)}: r_th - 1 {B0S[e_]['ref']['rth'] - 1:+.3e} (WJ {B0S[e_]['wj'][1] - 1:+.3e}), rdot_th {B0S[e_]['ref']['rdot']:+.3e}, gamma_1 {B0S[e_]['ref']['g1']:+.1e}" for e_ in GRID))
    print("    WJ - REF: " + "; ".join(f"{elab(e_)}: max |d gamma_1| {max(abs(RS[e_]['WJ'][p['name']][0] - RS[e_]['REF'][p['name']][0]) for p in allp):.1e}, max |d r_th| {max(abs(RS[e_]['WJ'][p['name']][1] - RS[e_]['REF'][p['name']][1]) for p in allp):.1e}" for e_ in GRID))
    tab = {}
    print(f"\n== refit over the {'fifteen' if full else 'eleven (development)'} at each eps and reading: (a, b, c), in-sample and leave-one-out maxima, M - predicted at the " + ("held-out nine" if full else f"stand-ins {test_n}") + f" (bar {BAR:g})")
    hdr = "N1 N2 N3 | X1 X2 X3 | Y1 Y2 Y3" if full else " ".join(test_n)
    print(f"    eps    reading   a          b          c          in-sample  LOO        | {hdr}")
    for eps in GRID:
        for k in READ4:
            sc = scan(RS[eps][k], Mv, fit_n, test_n)
            tab[(eps, k)] = sc
            res = sc["res"]
            rs_ = "  ".join(f"{x:+.2e}" for x in res[:3]) + "  |  " + "  ".join(f"{x:+.2e}" for x in res[3:6]) + "  |  " + "  ".join(f"{x:+.2e}" for x in res[6:9]) if full else "  ".join(f"{x:+.2e}" for x in res)
            print(f"    {elab(eps):6s} {k:7s}  {sc['co'][0]:+.5f}  {sc['co'][1]:+.5f}  {sc['co'][2]:+.5f}  {float(np.max(np.abs(sc['ins']))):.2e}  {float(np.max(np.abs(sc['loo']))):.2e}  | {rs_}")
    # ---- the outcome checks
    print()
    for eps in GRID:
        for k in READ4:
            sc = tab[(eps, k)]
            if full:
                for G, names in (("N", NAMES_N), ("X", NAMES_X), ("Y", NAMES_Y)):
                    rs_ = np.array([sc["res"][HELD.index(nm)] for nm in names])
                    check(f"P{G}_{k}@{elab(eps)}", f"{k} at eps = {elab(eps)}: the refit over the fifteen predicts {names[0]} to {names[-1]} within 6e-5", float(np.max(np.abs(rs_))) <= BAR, "M - pred " + ", ".join(f"{x:+.2e}" for x in rs_))
            else:
                check(f"PD_{k}@{elab(eps)}", f"{k} at eps = {elab(eps)}: the refit over the eleven predicts the four stand-ins {test_n} within 6e-5", float(np.max(np.abs(sc["res"]))) <= BAR, "M - pred " + ", ".join(f"{x:+.2e}" for x in sc["res"]))
    if full:
        print("\n== first exit and movement per reading (declared: the first eps of the grid at which a group's largest |M - predicted| exceeds 6e-5; X's miss moves if it changes by more than 25 % of its value at 1e-3)")
        summary = {}
        for k in READ4:
            row = {}
            for G, names in (("N", NAMES_N), ("X", NAMES_X), ("Y", NAMES_Y)):
                idx = [HELD.index(nm) for nm in names]
                ser = [(e_, tab[(e_, k)]["res"][idx]) for e_ in GRID]
                mx = [float(np.max(np.abs(rs_))) for _, rs_ in ser]
                row[G] = (first_exit(ser), mx, moves(mx))
            summary[k] = row
            ex = "; ".join(f"{G}: " + ("no exit" if row[G][0] is None else f"first exit at {elab(row[G][0])}") + f", largest |res| " + ", ".join(f"{x:.2e}" for x in row[G][1]) + f" ({'moves' if row[G][2] else 'does not move'})" for G in "NXY")
            print(f"    {k:7s} {ex}")
        for k in READ4:
            ex_ny = [summary[k][G][0] for G in "NY"]
            check(f"NOEXIT_{k}", f"{k}: N1 to N3 and Y1 to Y3 stay within 6e-5 at every eps of the grid", all(e_ is None for e_ in ex_ny), f"first exits: N {summary[k]['N'][0]}, Y {summary[k]['Y'][0]}")
            ok_eps = [e_ for e_ in GRID if float(np.max(np.abs(tab[(e_, k)]["res"]))) <= BAR and float(np.max(np.abs(tab[(e_, k)]["ins"]))) <= BAR]
            check(f"XCLOSE_{k}", f"{k}: at some eps of the grid X1 to X3 are within 6e-5 while N1 to N3 and Y1 to Y3 stay within it and the fifteen's in-sample error stays at most 6e-5", len(ok_eps) > 0,
                  f"eps with all nine within 6e-5 and in-sample <= 6e-5: {[elab(e_) for e_ in ok_eps]}; largest X miss " + ", ".join(f"{elab(e_)}: {summary[k]['X'][1][i]:.2e}" for i, e_ in enumerate(GRID)))
        try:
            post_hoc(P, B0, allp, byname, fifteen, Mv, RS, tab, summary)
        except Exception as ex:                       # a mutation (dep_eps reads eps x 10 beyond the stored rows) can make a post hoc reading non-finite
            if MUT is None:
                raise
            print(f"\n== post hoc block not computable under the mutation: {ex!r}")
    else:
        print("\n== post hoc blocks (finer grid, extension, second speed reading) read the held-out nine and are skipped in the development partition")
    return finish(t0)


def post_hoc(P, B0, allp, byname, fifteen, Mv, RS, tab, summary):
    """Descriptions on points that include the held-out ones; declared in the raw README; gate nothing."""
    print("\n== POST HOC (declared in the raw README, gates nothing): the X residuals against eps, with and without the second-order part subtracted; the speed needed to close the miss")
    print("    eps     | " + " | ".join(f"{k} X1 X2 X3".ljust(34) for k in READ4))
    for eps in GRID:
        print(f"    {elab(eps):7s} | " + " | ".join("  ".join(f"{tab[(eps, k)]['res'][HELD.index(nm)]:+.2e}" for nm in NAMES_X) + "  " for k in READ4))
    print("    needed shift of rdot_th at X1, X2, X3 to close the miss under REF (+(M - pred) / (r_th c)), % of |rdot_th|")
    for eps in GRID:
        sc = tab[(eps, "REF")]
        out = []
        for nm in NAMES_X:
            x = RS[eps]["REF"][nm]
            need = sc["res"][HELD.index(nm)] / (x[1] * sc["co"][2])
            out.append(f"{nm} {need:+.2e} ({need / abs(x[2]) * 100:+.1f} %)")
        print(f"    {elab(eps):7s} " + "; ".join(out))
    print("\n== POST HOC: the grid refined (eps = 1e-3 x 10^(k/8), k = 0..8) and extended (2e-2, 5e-2): the largest |M - predicted| of N, X, Y per reading, and the first exit on the fine grid")
    rs_f = {}
    for eps in tuple(GRID_FINE) + GRID_EXT:
        if eps in RS:
            rs_f[eps] = RS[eps]
        else:
            rs_f[eps], _, _ = reading_sets(allp, B0, eps)
    fine = {}
    print("    eps        | " + " | ".join(f"{k:7s} N         X         Y        " for k in READ4))
    for eps in tuple(GRID_FINE) + GRID_EXT:
        line = []
        for k in READ4:
            sc = scan(rs_f[eps][k], Mv, fifteen, HELD)
            fine[(eps, k)] = sc
            line.append("  ".join(f"{float(np.max(np.abs(np.array([sc['res'][HELD.index(nm)] for nm in names])))):.2e}" for names in (NAMES_N, NAMES_X, NAMES_Y)) + "  ")
        print(f"    {eps:<10.4g} | " + " | ".join(f"{k:7s} {ln_}" for k, ln_ in zip(READ4, line)))
    for k in READ4:
        for G, names in (("N", NAMES_N), ("X", NAMES_X), ("Y", NAMES_Y)):
            idx = [HELD.index(nm) for nm in names]
            ser = [(e_, fine[(e_, k)]["res"][idx]) for e_ in GRID_FINE]
            serx = ser + [(e_, fine[(e_, k)]["res"][idx]) for e_ in GRID_EXT]
            f1 = first_exit(ser)
            f2 = first_exit(serx)
            print(f"    {k:7s} {G}: first exit on the fine grid {'none' if f1 is None else elab(f1)}; with 2e-2, 5e-2 {'none' if f2 is None else elab(f2)}")
    print("\n== POST HOC: the reference's speed against two estimators that share nothing with `speed_at` (#314's S1 and S3) at each eps: the window bias of a linear fit grows with the second-order part")
    print("    eps    | max |S1 - REF| (fifteen / N,X,Y) | max |S3 - REF| (fifteen / N,X,Y)  | relative to |rdot_th| at X1, X2, X3: S3 - REF")
    for eps in GRID:
        d = {k: {} for k in ("S1", "S3")}
        for p in allp:
            t, tau, rr, odd = sp.pair_mean(p["e"]["loc"])
            sps = sp.speeds_at(t, tau, rr, ref_read(p, eps)["t_dep"])
            for k in d:
                d[k][p["name"]] = sps[k] - ref_read(p, eps)["rdot"]
        f15 = lambda k: max(abs(d[k][n]) for n in fifteen)           # noqa: E731
        hld = lambda k: max(abs(d[k][n]) for n in HELD)              # noqa: E731
        rel = "; ".join(f"{nm} {d['S3'][nm] / abs(ref_read(byname[nm], eps)['rdot']) * 100:+.2f} %" for nm in NAMES_X)
        print(f"    {elab(eps):6s} | {f15('S1'):.1e} / {hld('S1'):.1e}               | {f15('S3'):.1e} / {hld('S3'):.1e}                | {rel}")
    print("\n== POST HOC: the refit with the speed read by S3 (quintic, no window bias) at each eps, M - predicted at X1 to X3 and the largest at N and Y")
    for eps in GRID:
        R = {}
        for p in allp:
            t, tau, rr, odd = sp.pair_mean(p["e"]["loc"])
            x = ref_read(p, eps)
            R[p["name"]] = (x["g1"], x["rth"], sp.speeds_at(t, tau, rr, x["t_dep"])["S3"])
        sc = scan(R, Mv, fifteen, HELD)
        print(f"    {elab(eps):6s} (a, b, c) {', '.join(f'{x:+.4f}' for x in sc['co'])}; in-sample {float(np.max(np.abs(sc['ins']))):.2e}; X " + ", ".join(f"{sc['res'][HELD.index(nm)]:+.2e}" for nm in NAMES_X)
              + f"; N max {float(np.max(np.abs(sc['res'][:3]))):.2e}; Y max {float(np.max(np.abs(sc['res'][6:]))):.2e}")


OUTCOME = ("PD_", "PN_", "PX_", "PY_", "NOEXIT_", "XCLOSE_")     # outcome checks (a result, not a control): a mutation may flip them; not declared
REC_ONLY = ("CTRL314R", "CTRL296")                                # controls that read the held-out nine: not computable in the development partition
MUTATIONS = {        # mutation -> the controls and planted checks it newly fires on the dev partition (outcome checks and record-only controls apart); computed in I323-mac/dev/mut_final before the held-out nine were read
    "eps_swap": ["B0CTRL", "DEPX", "MONO", "PL2", "PRD_REF", "PRD_WJ", "REF15", "REFRD"],
    "dep_eps": ["B0CTRL", "CTRL314", "FRZ", "PL2", "PRD_REF", "PRD_WJ", "REF15", "REFRD", "WJ314"],
    "rdot_nolapse": ["B0CTRL", "CTRL314", "FRZ", "PRD_REF", "REF15", "REFRD"],
    "speed_t1": ["B0CTRL", "PL2", "PRD_REF", "REF15", "REFRD"],
    "wj_swap": ["CTRL314", "PRD_WJ", "WJ314"],
    "coef_c": ["CTRL314", "PL2", "PL3", "REF15"],
    "m0_shift": ["CTRL314", "FRZ", "PL2", "PL3", "REF15"],
    "drop_pt": ["CTRL314", "FRZ", "REF15"],
    "no_rscale": ["CTRL314", "PL2", "PL3", "REF15"],
    "v3_sign": ["PL2"],
    "b0_stale": ["PL2"],
    "exit_last": ["PL3"],
    "moves_never": ["PL3"],
    "grid_drop": ["CFG", "PL3"],
}
MUT_REC = {          # mutation -> the record-only controls it is expected to fire: declared in the raw README before the record, by reasoning (they read the held-out nine, so development cannot compute them); rdot_nolapse is not declared
    "eps_swap": ["CTRL296"], "dep_eps": ["CTRL296", "CTRL314R"], "speed_t1": ["CTRL296"], "wj_swap": ["CTRL314R"], "coef_c": ["CTRL296", "CTRL314R"], "m0_shift": ["CTRL296", "CTRL314R"],
    "drop_pt": ["CTRL296", "CTRL314R"], "no_rscale": ["CTRL296", "CTRL314R"], "v3_sign": [], "b0_stale": [], "exit_last": [], "moves_never": [], "grid_drop": [],
}


def dryrun_names():
    """The dry run: nine members of the fifteen carry the names of the held-out groups, so that every record-only block runs without the held-out nine being read."""
    global NAMES_N, NAMES_X, NAMES_Y, HELD
    NAMES_N, NAMES_X, NAMES_Y = ("B0.025", "B0.05", "B0.1"), ("B0.125", "e7", "e9"), ("e10", "e11", "e12")
    HELD = NAMES_N + NAMES_X + NAMES_Y


def main():
    global MUT, PART, GRID
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 2
    cmd = args[0]
    for a in args[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        if a.startswith("--part="):
            PART = a.split("=", 1)[1]
            if PART not in ("dev", "record", "dryrun"):
                raise SystemExit("--part=dev|record|dryrun")
            if PART == "dryrun":
                dryrun_names()
        if a.startswith("--baseline="):
            for ln in open(a.split("=", 1)[1]):
                if ln.startswith("[FAIL] "):
                    BASE.add(ln[7:].split(":", 1)[0])
    if MUT is not None and MUT not in MUTLIST:
        raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(MUTLIST)}")
    if MUT == "grid_drop":
        GRID = (1e-3, 2e-3, 1e-2)
    sp.MUT = MUT if MUT in ("wj_swap",) else None
    m.MUT = "rdot_nolapse" if MUT == "rdot_nolapse" else None
    print(f"settled_mass_eps_scan.py {cmd} {args[1:]}: numpy {np.__version__}, mutation {MUT}, part {PART}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "analyze":
        return analyze_cmd()
    print(__doc__)
    return 2


MUTLIST = ("eps_swap", "dep_eps", "rdot_nolapse", "speed_t1", "wj_swap", "coef_c", "m0_shift", "drop_pt", "no_rscale", "v3_sign", "b0_stale", "exit_last", "moves_never", "grid_drop")


if __name__ == "__main__":
    sys.exit(main())
