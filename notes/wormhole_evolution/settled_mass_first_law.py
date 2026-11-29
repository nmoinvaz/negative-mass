#!/usr/bin/env python3
"""First-law bookkeeping along the stall of family G (#401): what carries the falling slope of the settled mass, the mass at formation or the flux accreted after it?

Stored runs only; nothing is evolved. For every stored chain of #267 (e = 3 .. 12), #387 (grid arm, t_dep = 22 .. 38 and the link member) and #400 (t_dep = 36 .. 56), at h = 0.01 and 0.005
(h = 0.02 is the development set), the series of the Misner-Sharp mass on the apparent horizon M(x+) from the first trapped cell to the chain's limit is split as

    M_end = M_start + I_flux + closure,   I_flux = integral of dM/dx+ = (r^2/2) e^f r_- (phi0_+^2 - phi1_+^2) along the horizon (the first law, #41's RC4),

and M_start (= r_0 / 2, r_0 the areal radius of the first trapped cell) is set against the mass of the static member at departure, M_th = r_th / 2 (the member's mass function at its throat, p = 0),
and its asymptotic masses m_+, m_- (#225's `asym_masses`). With u = M_start / r_th and phi = I_flux / M_start, M_end / r_th = u (1 + phi) up to the closure: the slope of ln (M_end / r_th) in t_dep is the sum of the
slopes of ln u (formation) and ln (1 + phi) (flux); the slope dM_end/dr_th is the sum of dM_start/dr_th and dI_flux/dr_th.

The flux density and its integral are this file's own code (trapezoid in x+); #41's `flux_integral` and #253's `flux_integral_g` are used only as a cross-check (XFL). The departure states (r_th, gamma_1, speed)
are the stored ones of #387 and #400 (`member.json`) and, for #267, #267's own reader (`states`).

    python3 settled_mass_first_law.py states  --out=FILE [--hs=0.01,0.005]    #267's departure states (its reader), one JSON
    python3 settled_mass_first_law.py planted [--mutate=NAME]                  planted cases (Schwarzschild + a planted flux of known integral)
    python3 settled_mass_first_law.py analyze --states=FILE [--dev] [--hs=..] [--out=DIR] [--mutate=NAME]

Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4 (n = 2), t = (x+ + x-)/sqrt2. Status words as in AGENTS.md: every number is numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass as sm            # noqa: E402  (#41; only for the planted Schwarzschild chain and the cross-check)
import settled_mass_g as g           # noqa: E402  (#253; cross-check of the flux integral)
import settled_mass_member as mem    # noqa: E402  (#267; the departure reader, for its own members)
import throat_locus as tl            # noqa: E402  (#225; the static member's masses)

SQ2 = math.sqrt(2.0)
MUT = None
RAWROOT = os.path.expanduser("~/Source/negative-mass-raw")
I267, I266, I387, I400 = (f"{RAWROOT}/I{n}-mac" for n in (267, 266, 387, 400))
M0_H = {0.02: 0.223143, 0.01: 0.223095, 0.005: 0.223086}      # #267's M_0 (B = 0 plateau at that h); h = 0.02 development only


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (the raw README of I401-mac, written before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    F_cut=20.0,                 # #41's RC4: the first law from the first trapped cell to F = e^-f = 20
    bar_fl=2e-2,                # #41's RC4 (the issue's)
    bar_close=1.5e-4,           # |plat1 - M_start - I_flux| (absolute); development (h = 0.02) max 1.21e-4, second order in h
    bar_mcell=1e-4,             # |M_start - Mcell_0| / M_start, set from the development set
    bar_repl=1e-12,             # plat1 recomputed here against the stored one
    bar_xfl=1e-9,               # this file's integral against #253's `flux_integral_g` (relative)
    bar_th=1e-4,                # member_M at r_th against r_th / 2 (relative)
    bar_hx=3e-4,                # |term(0.01) - term(0.005)| of M_start and I_flux, same member: the first trapped cell moves by at most a cell of the coarser h, |dM/dx+| h = 8.5e-3 x 0.01, times 3.5
    bar_share_h=0.1,            # shares at the two h
    share_hi=2.0 / 3.0,         # a part "carries" a slope when its share is at least this
    bar_close_share=0.15,       # the closure's share of any slope (development: 0.096 .. 0.111 at h = 0.02, second order in h)
    sig_slope=3.0,              # the slope to attribute must exceed this many sigma
    pool=(30.0, 54.0), win_a=(30.0, 38.0), win_b=(46.0, 54.0),
    F_refs=(2.0,),               # the smooth reference split (post the first trapped cell), interpolated at F = e^{-f} = 2
    boot=1000, boot_seed=12345, p_lo=5.0, p_hi=95.0, carry_lo=0.6, carry_other_hi=0.4, both_lo=0.2,
    pl=dict(bar_fl=1e-6, bar_split=1e-5, bar_ref=1e-5, bar_xref=5e-4, bar_sw0=1e-4, hs=(0.02, 0.01, 0.005), bar_share=1e-6),
)
SETS_E = tuple(range(3, 13))
T387 = tuple(range(22, 40, 2))
T400 = tuple(range(36, 58, 2))


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}{' ph' if ph else ''}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    gate = [(c, o) for c, o, ph in results if not ph]
    nf = sum(1 for _, o in gate if o is False)
    nfp = sum(1 for c, o, ph in results if ph and o is False)
    print(f"\n{len(results)} checks ({len(gate)} gating, {len(results) - len(gate)} post hoc), {nf} gating fail, {nfp} post hoc fail; {time.time() - t0:.0f} s", flush=True)
    return nf


# --------------------------------------------------------------------------------------------------------------------
# the bookkeeping on one series
# --------------------------------------------------------------------------------------------------------------------
def flux_dens(s):
    """dM/dx+ on the horizon, ghost field 0 and normal field 1: (r^2/2) (1/F) r_- (phi0_+^2 - phi1_+^2); F = e^{-f}. Mutations flux_sign, flux_scale."""
    f = 0.5 * s["r"] ** 2 / s["F"] * s["rm"] * (s["phip"] ** 2 - s.get("phip1", np.zeros_like(s["phip"])) ** 2)
    if mut("flux_sign"):
        f = -f
    if mut("flux_scale"):
        f = 1.03 * f
    return f


def trap(f, x, i0, i1):
    return float(np.sum(0.5 * (f[i0:i1] + f[i0 + 1:i1 + 1]) * np.diff(x[i0:i1 + 1])))


def bookkeep(s, h):
    """M_start, r_0, the first law to F = 20 (RC4) and over the whole series, the plateau, the closure."""
    n = len(s["xp"])
    i0 = 1 if mut("start_shift") else 0
    x, M, F = s["xp"], s["M"], s["F"]
    Ms, r0 = float(M[i0]), float(s["r"][i0])
    f = flux_dens(s)
    cut = CRIT["F_cut"] * (10.0 if mut("cut_off") else 1.0)
    i20 = int(np.argmax(F >= cut)) if (F >= cut).any() else n - 1
    I20 = trap(f, x, i0, i20)
    I_all = trap(f, x, i0, n - 1)
    w = 0.5 if mut("plat_window") else 1.0
    plat = float(M[x > x[-1] - w].mean())
    dM20, dMall = float(M[i20] - Ms), float(M[-1] - Ms)
    ref = {}
    for Fr in CRIT["F_refs"]:
        ref[Fr] = ref_split(s, f, Fr, plat)
    return dict(ref=ref, Mcell0=float(s["Mcell"][i0]), n=n, i20=i20, M_start=Ms, r0=r0, xp0=float(x[0]), xm0=float(s["xm"][0]), t_f=float((x[0] + s["xm"][0]) / SQ2), F_end=float(F[-1]),
                I20=I20, I_tail=I_all - I20, I_all=I_all, dM20=dM20, dMall=dMall, plat1=plat, M_last=float(M[-1]),
                fl20=abs(dM20 - I20) / abs(dM20) if dM20 != 0 else float("inf"), flall=abs(dMall - I_all) / abs(dMall) if dMall != 0 else float("inf"),
                close=plat - Ms - I_all)


def ref_split(s, f, F_ref, plat):
    """M and the flux integral at a fixed horizon label instead of the first trapped cell: x_ref where F = e^{-f} reaches F_ref (linear in ln F between the two columns), M_ref interpolated there,
    I_late = the integral of the flux from x_ref to the end (the partial cell by the trapezoid on interpolated f). M_end = M_ref + I_late + closure; no dependence on which column the grid happened to
    flag first, so the quantization of M_start (|dM/dx+| h at the first trapped cell) is not in it."""
    x, M, F = s["xp"], s["M"], s["F"]
    j = int(np.argmax(F >= F_ref)) if (F >= F_ref).any() else len(x) - 1
    if j == 0:
        w = 0.0
        j = 1
    else:
        w = (math.log(F_ref) - math.log(F[j - 1])) / (math.log(F[j]) - math.log(F[j - 1]))
    if mut("ref_off"):
        w = 0.0                                        # no interpolation: the column below F_ref
    xr = x[j - 1] + w * (x[j] - x[j - 1])
    Mr = M[j - 1] + w * (M[j] - M[j - 1])
    fr = f[j - 1] + w * (f[j] - f[j - 1])
    I_late = 0.5 * (fr + f[j]) * (x[j] - xr) + trap(f, x, j, len(x) - 1)
    return dict(x_ref=float(xr), M_ref=float(Mr), I_late=float(I_late), close=float(plat - Mr - I_late))


def order(e1, e2):
    return math.log2(e1 / e2) if e1 > 0 and e2 > 0 else float("inf")


def s_of_g1(g1):
    return g1 / math.sqrt(1.0 + g1 * g1)


# --------------------------------------------------------------------------------------------------------------------
# stored members
# --------------------------------------------------------------------------------------------------------------------
def states_cmd(hs, out):
    """#267's departure states by its own reader (settled_mass_member.derive on the stored runs), and #266's B members (its `load266`), one JSON."""
    D = mem.derive(mem.load_all(I267))
    st = {}
    for (e, h), d in D.items():
        if "err" in d or h not in hs:
            continue
        m = d["mem"]["m3"]
        st[f"e{e}_h{h:g}"] = dict(set="267", e=e, h=h, t_dep=m["t_dep"], r_th=m["r_th"], g1=m["g1"], speed=mem.speed_at(d["loc"], m["t_dep"]), plat1=d["SS"]["plat1"])
    for h in hs:
        R = mem.load266(h)
        st[f"M0_h{h:g}"] = R[0.0]["plat"]
        for B in mem.REL_B:
            r = R[B]
            st[f"B{B:g}_h{h:g}"] = dict(set="266", B=B, h=h, t_dep=r["mem"]["t_dep"], r_th=r["mem"]["r_th"], g1=r["mem"]["g1"], speed=r["speed"], plat1=r["plat"])
    json.dump(st, open(out, "w"), indent=1)
    print(f"wrote {out}: {len(st)} entries")


def member_dir(setname, h, label, dev):
    if setname == "267":
        return f"{I267}/runs/G_B0.1/h{h:g}/e{label}"
    if setname == "387":
        return f"{I387}/dev/runs/h{h:g}/grid/t{label}" if dev else f"{I387}/runs/h{h:g}/grid/t{label}"
    return f"{I400}/dev/set_b/runs/h{h:g}/t{label}" if dev else f"{I400}/runs/h{h:g}/t{label}"


def load_members(hs, states, dev):
    """The stored members at these h: dict(set, h, label, t_dep, r_th, g1, speed, plat_stored, s). Missing ones (a development run without a chain) are skipped."""
    out = []
    for h in hs:
        for e in SETS_E:
            k = f"e{e}_h{h:g}"
            p = member_dir("267", h, e, dev) + "/chain/series.npz"
            if k in states and os.path.exists(p):
                q = states[k]
                out.append(dict(set="267", h=h, label=e, t_dep=q["t_dep"], r_th=q["r_th"], g1=q["g1"], speed=q["speed"], plat_stored=q["plat1"], s=dict(np.load(p))))
        for setname, labels in (("387", list(T387) + ["link"]), ("400", list(T400))):
            for t in labels:
                d = member_dir(setname, h, t, dev)
                if not os.path.exists(d + "/series.npz") or not os.path.exists(d + "/member.json"):
                    continue
                m = json.load(open(d + "/member.json"))
                out.append(dict(set=setname, h=h, label=t, t_dep=m["t_dep"], r_th=m["r_th"], g1=m["g1"], speed=m["speed"], plat_stored=m["plat1"], s=dict(np.load(d + "/series.npz"))))
    return out


def fill(m):
    """The bookkeeping, the member's masses and the decomposition of one member (in place)."""
    h = m["h"]
    m.update(bookkeep(m["s"], h))
    if mut("hdiff_scale") and h == 0.01:                  # the second h's M_start scaled (development: the twin)
        m["M_start"] *= 1.001
        m["I_all"] -= 0.001 * m["M_start"] / 1.001
    ss = g.summary_g(m["s"], h)                       # #253's reading of the same series
    m["plat_g"] = ss["plat1"]
    m["xfl"] = abs(m["I_all"] - g.flux_integral_g(m["s"], 0, len(m["s"]["xp"]) - 1)) / max(abs(m["I_all"]), 1e-300)
    r = m["r_th"]
    m["M_th"] = 0.5 * r                               # the static member's mass function at its throat
    m["D_form"] = m["M_start"] - m["M_th"]
    m["u"] = m["M_start"] / r
    m["phi"] = m["I_all"] / m["M_start"]
    m["ratio"] = m["plat1"] / r
    return m


_MASS_CACHE = {}
CACHE_FILE = None


def member_masses(m):
    """The static member (r_th, gamma_1)'s mass function at the throat radius and its asymptotic masses m_+, m_- (#225). Memoized on (r_th, gamma_1) in CACHE_FILE (the ODE solves are slow and
    do not depend on any mutation)."""
    if not (math.isfinite(m["r_th"]) and math.isfinite(m["g1"])):
        return dict(M_th_member=float("nan"), m_plus=float("nan"), m_minus=float("nan"))          # no departure state (a unreadable gamma_1): no static member
    k = f"{m['r_th']!r}_{m['g1']!r}" + ("_th_off" if mut("th_off") else "")
    if CACHE_FILE and not _MASS_CACHE and os.path.exists(CACHE_FILE):
        _MASS_CACHE.update(json.load(open(CACHE_FILE)))
    if k not in _MASS_CACHE:
        s_th = s_of_g1(m["g1"])
        Mp, Mm = tl.member_M(2, m["r_th"], s_th, np.array([m["r_th"] * (1.0 + 1e-9)]))
        mp, mm = tl.asym_masses(2, m["r_th"], s_th)
        if mut("th_off"):
            Mp, Mm = tl.member_M(2, m["r_th"], s_th, np.array([m["r_th"] * 1.01]))        # the mass function read one per cent outside the throat
        _MASS_CACHE[k] = dict(M_th_member=float(Mp[0]), m_plus=float(mp), m_minus=float(mm))
        if CACHE_FILE:
            json.dump(_MASS_CACHE, open(CACHE_FILE, "w"))
    return dict(_MASS_CACHE[k])


# --------------------------------------------------------------------------------------------------------------------
# slopes and shares
# --------------------------------------------------------------------------------------------------------------------
def ols(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n < 3:
        return float("nan"), float("nan"), float("nan")
    A = np.stack([x, np.ones(n)], 1)
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ c
    s2 = float(res @ res) / (n - 2)
    cov = s2 * np.linalg.inv(A.T @ A)
    return float(c[0]), math.sqrt(max(cov[0, 0], 0.0)), math.sqrt(float(res @ res) / n)


def abscissa(ms, key):
    return np.array([m[key] for m in ms])


def pick(members, h, sets_labels):
    return sorted([m for m in members if m["h"] == h and m["set"] in sets_labels and not (m["label"] == "link") and math.isfinite(m["r_th"] * m["g1"])], key=lambda m: (m["t_dep"], m["set"]))


def parts(m, var):
    """(formation mass, flux accreted after it, closure) of one member: var 'cell' = M_start and the whole-series flux (the first trapped cell, the issue's); a number F_ref = the smooth split at F = F_ref."""
    if var == "cell":
        return m["M_start"], m["I_all"], m["close"]
    q = m["ref"][var]
    return q["M_ref"], q["I_late"], q["close"]


def verdict_boot(sf, sx, s_tot, sig_tot):
    """From the bootstrap shares of the formation part (sf) and the flux part (sx): 'formation' iff the 5th percentile of its share >= carry_lo and the 95th of the other <= carry_other_hi;
    'flux' the mirror; 'both' iff both 5th percentiles >= both_lo; else 'undetermined'. 'none' when the total slope is below sig_slope sigma."""
    if mut("share_swap"):
        sf, sx = sx, sf
    if not (abs(s_tot) > CRIT["sig_slope"] * sig_tot):
        return "none"
    lf, hf = np.percentile(sf, [CRIT["p_lo"], CRIT["p_hi"]])
    lx, hx = np.percentile(sx, [CRIT["p_lo"], CRIT["p_hi"]])
    if lf >= CRIT["carry_lo"] and hx <= CRIT["carry_other_hi"]:
        return "formation"
    if lx >= CRIT["carry_lo"] and hf <= CRIT["carry_other_hi"]:
        return "flux"
    if lf >= CRIT["both_lo"] and lx >= CRIT["both_lo"]:
        return "both"
    return "undetermined"


def ratio_point(ms, var):
    """Slopes in t_dep of ln (M_end / r_th) and of its parts: ln u (formation), ln (1 + phi) (flux), the closure."""
    t = abscissa(ms, "t_dep")
    Mf = np.array([parts(m, var)[0] for m in ms])
    I = np.array([parts(m, var)[1] for m in ms])
    P = np.array([m["plat1"] for m in ms])
    r = np.array([m["r_th"] for m in ms])
    if mut("pair_off"):
        I = np.roll(I, 1)                         # the flux of the neighbouring member paired with each M_start
    y = dict(tot=np.log(P / r), form=np.log(Mf / r), flux=np.log((Mf + I) / Mf), close=np.log(P / (Mf + I)))
    sl = {k: ols(t, v) for k, v in y.items()}
    return sl


def ratio_shares(ms, var="cell"):
    sl = ratio_point(ms, var)
    st = sl["tot"][0]
    sh = {k: sl[k][0] / st for k in ("form", "flux", "close")}
    rng = np.random.default_rng(CRIT["boot_seed"])
    bs = []
    for _ in range(CRIT["boot"]):
        idx = rng.integers(0, len(ms), len(ms))
        sub = [ms[i] for i in idx]
        if len({round(m["t_dep"], 3) for m in sub}) < 3:
            continue
        q = ratio_point(sub, var)
        bs.append((q["form"][0] / q["tot"][0], q["flux"][0] / q["tot"][0]))
    bs = np.array(bs)
    ci = {k: tuple(np.percentile(bs[:, j], [CRIT["p_lo"], 50, CRIT["p_hi"]])) for j, k in enumerate(("form", "flux"))}
    return dict(slopes=sl, shares=sh, ci=ci, n=len(ms), var=var, verdict=verdict_boot(bs[:, 0], bs[:, 1], st, sl["tot"][1]))


def dm_point(ma, mb, var):
    def win(ms):
        r = abscissa(ms, "r_th")
        P = np.array([m["plat1"] for m in ms])
        Mf = np.array([parts(m, var)[0] for m in ms])
        I = np.array([parts(m, var)[1] for m in ms])
        C = np.array([parts(m, var)[2] for m in ms])
        return dict(tot=ols(r, P), form=ols(r, Mf), flux=ols(r, I), close=ols(r, C))
    wa, wb = win(ma), win(mb)
    fall = {k: wb[k][0] - wa[k][0] for k in wa}
    return wa, wb, fall


def dMdr_shares(ma, mb, var="cell"):
    """The slope dM/dr_th in two windows (a early, b late) and its parts; the fall = b - a and each part's share of it (bootstrap over the members of each window)."""
    wa, wb, fall = dm_point(ma, mb, var)
    sh = {k: fall[k] / fall["tot"] for k in ("form", "flux", "close")}
    sig = math.hypot(wa["tot"][1], wb["tot"][1])
    rng = np.random.default_rng(CRIT["boot_seed"] + 1)
    bs = []
    for _ in range(CRIT["boot"]):
        ia, ib = rng.integers(0, len(ma), len(ma)), rng.integers(0, len(mb), len(mb))
        sa, sb = [ma[i] for i in ia], [mb[i] for i in ib]
        if len({round(m["t_dep"], 3) for m in sa}) < 3 or len({round(m["t_dep"], 3) for m in sb}) < 3:
            continue
        _, _, f_ = dm_point(sa, sb, var)
        bs.append((f_["form"] / f_["tot"], f_["flux"] / f_["tot"]))
    bs = np.array(bs)
    ci = {k: tuple(np.percentile(bs[:, j], [CRIT["p_lo"], 50, CRIT["p_hi"]])) for j, k in enumerate(("form", "flux"))}
    return dict(wa=wa, wb=wb, fall=fall, shares=sh, ci=ci, var=var, verdict=verdict_boot(bs[:, 0], bs[:, 1], fall["tot"], sig))


def analyze_members(members, h, var="cell"):
    """Shares for one h from the pooled stall members (#387 grid + #400 gating and supplementary) in `pool`, and the two windows."""
    lo, hi = CRIT["pool"]
    pool = [m for m in pick(members, h, ("387", "400")) if lo <= m["t_dep"] <= hi]
    A = [m for m in pool if CRIT["win_a"][0] <= m["t_dep"] <= CRIT["win_a"][1]]
    B = [m for m in pool if CRIT["win_b"][0] <= m["t_dep"] <= CRIT["win_b"][1]]
    return dict(h=h, var=var, pool=pool, rat=ratio_shares(pool, var), dm=dMdr_shares(A, B, var) if len(A) >= 3 and len(B) >= 3 else None, nA=len(A), nB=len(B))


# --------------------------------------------------------------------------------------------------------------------
# planted: exact Schwarzschild through #41's chain + a planted flux of known integral
# --------------------------------------------------------------------------------------------------------------------
def planted_series(base, M0, target_main, tail=-1e-3, mid=-0.01, xc=(2.0, 7.0, 3.4), w=(0.7, 0.7, 0.15)):
    """The chain's exact-Schwarzschild series (r = 0.6, no field) with a planted horizon flux: phi_+ = A exp(-((x - 2)/0.7)^2) + A3 exp(-((x - 3.4)/0.15)^2) before F = 20 (the narrow second pulse sits at
    F = 2, where the F = 2 split is taken) and a fixed small pulse after it (x = 7); M(x+) solves dM/dx+ = (r^2/2) (1/F) r_- phi_+^2 with r = 2 M from M(x_0) = M0 (an ODE solved to 1e-12,
    independent of the trapezoid rule). A3 and A2 are fixed by the pulses alone changing M by mid and tail; A is chosen so that all of M before F = 20 changes by target_main.
    Returns the series and the exact (dM20, dM_all, M_end, M(x))."""
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    x, F, rm = base["xp"], base["F"], base["rm"]
    lF = CubicSpline(x, np.log(F))
    lR = CubicSpline(x, np.log(-rm))
    i20 = int(np.argmax(F >= CRIT["F_cut"]))

    def phi(xx, A, A3, A2):
        return A * np.exp(-((xx - xc[0]) / w[0]) ** 2) + A3 * np.exp(-((xx - xc[2]) / w[2]) ** 2) + A2 * np.exp(-((xx - xc[1]) / w[1]) ** 2)

    def solve(A, A3, A2):
        def rhs(xx, M):
            ph = float(phi(xx, A, A3, A2))
            return -0.5 * (2 * M[0]) ** 2 * math.exp(float(lR(xx)) - float(lF(xx))) * ph * ph
        sol = solve_ivp(rhs, (x[0], x[-1]), [M0], t_eval=x, rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
        solve.sol = sol
        return sol.y[0]
    A2 = brentq(lambda a: (solve(0.0, 0.0, a)[-1] - M0) - tail, 0.0, 5.0, xtol=1e-12) if tail != 0.0 else 0.0
    A3 = brentq(lambda a: (solve(0.0, a, 0.0)[i20] - M0) - mid, 0.0, 50.0, xtol=1e-12) if mid != 0.0 else 0.0
    A = brentq(lambda a: (solve(a, A3, 0.0)[i20] - M0) - target_main, 0.0, 50.0, xtol=1e-12)
    M = solve(A, A3, A2)
    Mfun = lambda xx: float(solve.sol.sol(xx)[0])      # noqa: E731  (the exact M(x+) of the planted problem)
    s = {k: v.copy() for k, v in base.items()}
    s["M"], s["r"] = M, 2.0 * M
    s["phip"] = phi(x, A, A3, A2)
    s["phip1"] = np.zeros_like(x)
    return s, dict(dM20=float(M[i20] - M0), dM_all=float(M[-1] - M0), M_end=float(M[-1]), A=A, A2=A2, A3=A3, Mfun=Mfun)


_BASE = {}


def schw_base(h):
    if h not in _BASE:
        out, _ = sm.schw_planted(h, sm.CRIT["F1"], sm.CRIT["K"], sm.nc_of(h))
        _BASE[h] = out["ser"]
    return _BASE[h]


def planted_member(h, t, M0, main, r_th, tail=-1e-3):
    s, tr = planted_series(schw_base(h), M0, main, tail=tail)
    return dict(set="P", h=h, label=t, t_dep=float(t), r_th=r_th, g1=0.047, speed=1.5e-3, plat_stored=None, s=s), tr


def planted_checks():
    pl = CRIT["pl"]
    # PLF0: exact Schwarzschild through the chain, no flux: the bookkeeping finds no flux and M_start = M_end = 0.3
    w0, w1, w2, w3 = [], [], [], []
    for h in pl["hs"]:
        b0 = bookkeep(dict(schw_base(h), phip1=np.zeros_like(schw_base(h)["xp"])), h)
        w0.append(max(abs(b0["I_all"]), abs(b0["plat1"] - 0.3), abs(b0["M_start"] - 0.3), abs(b0["r0"] / 2 - 0.3)))
        print(f"    PLF0 h = {h:g}: I_flux {b0['I_all']:+.2e}, M_start {b0['M_start']:.8f}, plat1 {b0['plat1']:.8f}, r_0/2 {b0['r0'] / 2:.8f}")
    check("PLF0", "exact Schwarzschild (M = 0.3, #41's chain, no field): no flux, M_start = plateau = r_0 / 2 = 0.3", max(w0) <= pl["bar_sw0"], f"max deviation {max(w0):.1e} (bar {pl['bar_sw0']:g}), h = {pl['hs']}")
    # PLF1, PLF2: a planted flux of known integral, before and after F = 20
    for h in pl["hs"]:
        s, tr = planted_series(schw_base(h), 0.5, -0.26)
        b = bookkeep(s, h)
        w1.append(max(b["flall"], abs(b["I_all"] - tr["dM_all"]) / abs(tr["dM_all"])))
        w2.append(max(abs(b["I20"] - tr["dM20"]) / abs(tr["dM20"]), abs(b["I_tail"] - (tr["dM_all"] - tr["dM20"])) / abs(tr["dM_all"] - tr["dM20"])))
        w3.append(abs(b["plat1"] - tr["M_end"]))
        print(f"    PLF h = {h:g}: planted dM {tr['dM_all']:+.9f} (to F = 20 {tr['dM20']:+.9f}); found I_all {b['I_all']:+.9f}, I20 {b['I20']:+.9f}, tail {b['I_tail']:+.3e}; first law {b['flall']:.1e} (to F = 20 {b['fl20']:.1e}); plat1 - M_end {w3[-1]:.1e}")
    check("PLF1", "planted flux (dM = -0.260 before F = 20, -1e-3 after, exact ODE): the bookkeeping's whole-series integral equals the planted change of M and the first law closes", max(w1) <= pl["bar_fl"],
          f"max relative error {max(w1):.1e} (bar {pl['bar_fl']:g}); {[f'{x:.1e}' for x in w1]} at h = {pl['hs']}")
    check("PLF2", "planted flux: the split at F = 20 (I20, I_tail) equals the planted split", max(w2) <= pl["bar_split"], f"max relative error {max(w2):.1e} (bar {pl['bar_split']:g}); {[f'{x:.1e}' for x in w2]}")
    check("PLF3", "planted flux: the plateau equals the planted M_end", max(w3) <= pl["bar_split"] * 0.26, f"max |plat1 - M_end| {max(w3):.1e}")
    # PLF4: the smooth reference split against the exact M(x_ref) of the planted problem
    w4, xr4 = [], []
    for h in pl["hs"]:
        s, tr = planted_series(schw_base(h), 0.5, -0.26)
        b = bookkeep(s, h)
        q = b["ref"][2.0]
        xr4.append(q["x_ref"])
        w4.append(max(abs(q["M_ref"] - tr["Mfun"](q["x_ref"])), abs(q["I_late"] - (tr["M_end"] - tr["Mfun"](q["x_ref"]))), abs(q["close"])))
        print(f"    PLF4 h = {h:g}: x_ref {q['x_ref']:.5f}, M_ref {q['M_ref']:.8f} (exact {tr['Mfun'](q['x_ref']):.8f}), I_late {q['I_late']:+.8f}, closure {q['close']:+.1e}")
    o4 = [order(w4[i], w4[i + 1]) for i in range(len(w4) - 1)]
    check("PLF4", "planted flux (a narrow pulse of width 0.15 at F = 2): the split at F = 2 (interpolated M_ref, I_late) equals the exact M(x_ref) and M_end - M(x_ref), second order in h", max(w4) <= pl["bar_ref"] and all(1.75 <= x <= 2.25 for x in o4),
          f"max error {max(w4):.1e} (bar {pl['bar_ref']:g}); {[f'{x:.1e}' for x in w4]} at h = {pl['hs']}; orders {[round(x, 2) for x in o4]} in (1.75, 2.25)")
    check("PLF5", "planted flux: the split column x_ref (where F = 2) is the same point at every h: its spread over h = 0.02, 0.01, 0.005, not a grid column", max(xr4) - min(xr4) <= pl["bar_xref"],
          f"spread {max(xr4) - min(xr4):.1e} (bar {pl['bar_xref']:g}); x_ref {[round(x, 5) for x in xr4]} at h = {pl['hs']}")
    # PLS: shares. Planted members whose M_start (formation) and flux are known linear functions of t_dep; the verdict must be the planted one
    h = 0.02
    cases = dict(A=("formation", 0.0), B=("flux", 0.0), C=("both", 0.0))
    ts = [30.0 + 2.0 * k for k in range(13)]
    got, fams, truth = {}, {}, {}
    for name in cases:
        ms = []
        for k, t in enumerate(ts):
            r_th = 1.02 + 0.004 * (t - 30.0)
            if name == "A":      # formation carries a falling ratio: M_start / r_th falls 5e-5 per unit t_dep (the measured ln(M/r_th) slope is -5e-5), the flux fraction stays
                M0, main = 0.5 * r_th * (1.0 - 0.00005 * (t - 30.0)), None
            elif name == "B":    # the flux fraction falls, M_start / r_th stays
                M0, main = 0.5 * r_th * 0.99, None
            else:                # both fall, equally
                M0, main = 0.5 * r_th * (1.0 - 0.000025 * (t - 30.0)), None
            frac = {"A": -0.524, "B": -0.524 * (1.0 + 0.000045 * (t - 30.0)), "C": -0.524 * (1.0 + 0.0000227 * (t - 30.0))}[name]
            m, tr = planted_member(h, t, M0, frac * M0, r_th)
            m["plat_stored"] = tr["M_end"]
            ms.append(fill(m))
            truth.setdefault(name, []).append((t, math.log(M0 / r_th), math.log((M0 + tr["dM_all"]) / M0), math.log(tr["M_end"] / r_th)))
        for m in ms:                # the planted members carry their own t_dep ranges: move them into the analysed range
            m["set"] = "400"
        got[name] = ratio_shares(ms)
        fams[name] = ms
        sh = got[name]["shares"]
        print(f"    PLS {name}: shares formation {sh['form']:+.4f}, flux {sh['flux']:+.4f}, closure {sh['close']:+.1e}; slope of ln(M/r_th) {got[name]['slopes']['tot'][0]:+.3e} +- {got[name]['slopes']['tot'][1]:.1e}; verdict {got[name]['verdict']}")
    for name, (want, _) in cases.items():
        check(f"PLS-{name}", f"planted shares: the verdict is '{want}'", got[name]["verdict"] == want, f"got '{got[name]['verdict']}', shares {got[name]['shares']['form']:+.3f} / {got[name]['shares']['flux']:+.3f}")
    err = 0.0
    for name in cases:
        T = np.array(truth[name])
        sl = [np.polyfit(T[:, 0], T[:, j], 1)[0] for j in (1, 2, 3)]          # slopes of ln u, ln (1 + phi), ln (M_end / r_th) from the planted numbers, plain polyfit
        err = max(err, abs(got[name]["shares"]["form"] - sl[0] / sl[2]), abs(got[name]["shares"]["flux"] - sl[1] / sl[2]))
        print(f"    PLS {name} truth: shares formation {sl[0] / sl[2]:+.4f}, flux {sl[1] / sl[2]:+.4f}")
    check("PLS-SH", "planted shares recovered: the pipeline's shares equal the slopes of the planted ln u, ln (1 + phi) over the slope of ln (M_end / r_th) (numpy polyfit on the planted numbers)", err <= 1e-4, f"max difference {err:.1e} (bar 1e-4)")
    # PLS-N: the grid's quantization of M_start (the first trapped cell sits where the grid puts it) moves M_start and the flux after it in opposite directions: planted jitter j M_start in M_start
    # and -j M_start in I_flux (M_end unchanged). N1: the formation carries, jitter 1e-4 (the size seen at h = 0.005 is smaller): the verdict must still be 'formation'. N2: the planted shares
    # are 0.5 / 0.5 and the jitter is 3e-4 (h = 0.02's size): the verdict may be 'both' or 'undetermined', never 'formation' or 'flux'.
    def jittered(ms, sig, seed):
        rng = np.random.default_rng(seed)
        out = []
        for m in ms:
            q = dict(m)
            j = sig * rng.standard_normal()
            q["M_start"] = m["M_start"] * (1.0 + j)
            q["I_all"] = m["I_all"] - j * m["M_start"]
            out.append(q)
        return out
    n1 = ratio_shares(jittered(fams["A"], 1e-4, 5))
    n2 = ratio_shares(jittered(fams["C"], 3e-4, 7))
    print(f"    PLS N1: shares form {n1['shares']['form']:+.3f} (5-95 % {n1['ci']['form'][0]:+.2f} .. {n1['ci']['form'][2]:+.2f}), flux {n1['shares']['flux']:+.3f}; verdict {n1['verdict']}")
    print(f"    PLS N2: shares form {n2['shares']['form']:+.3f} (5-95 % {n2['ci']['form'][0]:+.2f} .. {n2['ci']['form'][2]:+.2f}), flux {n2['shares']['flux']:+.3f} ({n2['ci']['flux'][0]:+.2f} .. {n2['ci']['flux'][2]:+.2f}); verdict {n2['verdict']}")
    check("PLS-N1", "planted formation carries the slope, anticorrelated jitter 1e-4 in M_start / I_flux: the verdict is still 'formation'", n1["verdict"] == "formation", f"got '{n1['verdict']}'")
    check("PLS-N2", "planted 0.5 / 0.5, anticorrelated jitter 3e-4: the verdict is 'both' or 'undetermined', never 'formation' or 'flux'", n2["verdict"] in ("both", "undetermined"), f"got '{n2['verdict']}'")
    # PLD: dM/dr_th windows with a planted fall carried by the flux only
    ms = []
    for k, t in enumerate([30.0 + 2.0 * k for k in range(13)]):
        r_th = 1.02 + 0.003 * (t - 30.0)
        M0 = 0.5 * 0.99 * r_th
        dI = -0.26 - 0.2 * (r_th - 1.02) - 3.0 * (r_th - 1.02) ** 2            # the flux's slope in r_th falls: -0.2 - 6 (r_th - 1.02)
        m, tr = planted_member(0.02, t, M0, dI * 1.0, r_th)
        m["plat_stored"] = tr["M_end"]
        m["set"] = "400"
        ms.append(fill(m))
    A = [m for m in ms if 30.0 <= m["t_dep"] <= 38.0]
    B = [m for m in ms if 46.0 <= m["t_dep"] <= 54.0]
    dm = dMdr_shares(A, B)
    check("PLD", "planted fall of dM/dr_th carried by the flux (M_start follows r_th linearly): the verdict is 'flux'", dm["verdict"] == "flux" and abs(dm["shares"]["flux"] - 1.0) <= 0.1,
          f"verdict {dm['verdict']}, shares form {dm['shares']['form']:+.3f}, flux {dm['shares']['flux']:+.3f}; fall {dm['fall']['tot']:+.3e}")
    return got


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored members
# --------------------------------------------------------------------------------------------------------------------
def analyze_cmd(states_file, hs, dev, outdir, twin=None):
    t0 = time.time()
    states = json.load(open(states_file))
    members = load_members(hs, states, dev)
    if twin is not None:
        members = members + [dict(m, h=twin) for m in members]
        hs = tuple(hs) + (twin,)
    print(f"{len(members)} stored members at h = {hs} ({'development' if dev else 'record'})")
    for m in members:
        fill(m)
        m.update(member_masses(m))
    nost = [m for m in members if not math.isfinite(m["r_th"] * m["g1"])]
    if nost:
        print("no departure state (gamma_1 unreadable): " + ", ".join(f"{m['set']} {m['label']} h {m['h']:g}" for m in nost) + " -- kept for the first law, left out of the decomposition")
    gate267 = lambda m: m["set"] != "267" or m["label"] >= 7         # noqa: E731  (#267's gating e = 7 .. 12; e = 3 .. 6 are read before the stall has settled)
    print("\n== The first law and the plateau, every member (bars: first law 2e-2, closure, M_start = r_0 / 2)")
    print("  set  h      label  t_dep    r_th      M_start   r_0/2-M_s   I_flux     I_tail     plat1     closure    first law (F=20 / all)   XFL")
    for m in sorted(members, key=lambda m: (m["h"], m["set"], m["t_dep"])):
        print(f"  {m['set']:4s} {m['h']:<6g} {str(m['label']):5s} {m['t_dep']:7.3f}  {m['r_th']:.6f}  {m['M_start']:.6f}  {m['r0'] / 2 - m['M_start']:+.1e}  {m['I_all']:+.6f}  {m['I_tail']:+.1e}  {m['plat1']:.6f}  {m['close']:+.2e}   {m['fl20']:.1e} / {m['flall']:.1e}   {m['xfl']:.0e}")
    for h in hs:
        mh = [m for m in members if m["h"] == h]
        if not mh:
            continue
        check(f"REPL[{h:g}]", "plateau recomputed here equals the stored one (member.json / #267's reader / #253's summary)", max(abs(m["plat1"] - m["plat_stored"]) for m in mh) <= CRIT["bar_repl"] and max(abs(m["plat_g"] - m["plat_stored"]) for m in mh) <= CRIT["bar_repl"],
              f"max {max(abs(m['plat1'] - m['plat_stored']) for m in mh):.1e}, #253's {max(abs(m['plat_g'] - m['plat_stored']) for m in mh):.1e}")
        check(f"XFL[{h:g}]", "this file's flux integral equals #253's flux_integral_g", max(m["xfl"] for m in mh) <= CRIT["bar_xfl"], f"max relative {max(m['xfl'] for m in mh):.1e}")
        check(f"FL20[{h:g}]", f"first law from the first trapped cell to F = 20 (RC4), every member (#267: e = 7 .. 12 gating)", max(m["fl20"] for m in mh if gate267(m)) <= CRIT["bar_fl"],
              f"max {max(m['fl20'] for m in mh if gate267(m)):.2e} (bar {CRIT['bar_fl']:g}); all members {max(m['fl20'] for m in mh):.2e}")
        check(f"FLALL[{h:g}]", "first law over the whole series, M_last - M_start against the integral of the flux, every member", max(m["flall"] for m in mh if gate267(m)) <= CRIT["bar_fl"],
              f"max {max(m['flall'] for m in mh if gate267(m)):.2e} (bar {CRIT['bar_fl']:g}); all members {max(m['flall'] for m in mh):.2e}")
        check(f"CLOS[{h:g}]", "the settled mass is M_start + I_flux: |plat1 - M_start - I_flux| (absolute)", max(abs(m["close"]) for m in mh if gate267(m)) <= CRIT["bar_close"],
              f"max {max(abs(m['close']) for m in mh if gate267(m)):.2e} (bar {CRIT['bar_close']:g}); all members {max(abs(m['close']) for m in mh):.2e}")
        check(f"MCELL[{h:g}]", "M_start (M = r / 2 on the horizon column) equals the cell-centered mass r (1 + 2 e^f r_+ r_-) / 2 of the first cell", max(abs(m["M_start"] - m["Mcell0"]) / m["M_start"] for m in mh) <= CRIT["bar_mcell"],
              f"max relative {max(abs(m['M_start'] - m['Mcell0']) / m['M_start'] for m in mh):.1e} (bar {CRIT['bar_mcell']:g})")
        check(f"TH[{h:g}]", "the static member's mass function at its throat radius is r_th / 2 (#225's member_M)", max(abs(m["M_th_member"] - m["M_th"]) / m["M_th"] for m in mh if math.isfinite(m["r_th"] * m["g1"])) <= CRIT["bar_th"],
              f"max relative {max(abs(m['M_th_member'] - m['M_th']) / m['M_th'] for m in mh if math.isfinite(m['r_th'] * m['g1'])):.1e} (bar {CRIT['bar_th']:g})")
    if len(hs) == 2:
        pairs = {}
        for m in members:
            pairs.setdefault((m["set"], m["label"]), {})[m["h"]] = m
        dd = [(abs(v[hs[0]]["M_start"] - v[hs[1]]["M_start"]), abs(v[hs[0]]["I_all"] - v[hs[1]]["I_all"]), k) for k, v in pairs.items() if len(v) == 2 and (k[0] != "267" or k[1] >= 7)]
        mx_s, mx_i = max(d[0] for d in dd), max(d[1] for d in dd)
        check("HX", "the two h agree on M_start and on I_flux, member by member", max(mx_s, mx_i) <= CRIT["bar_hx"], f"max |dM_start| {mx_s:.1e}, max |dI_flux| {mx_i:.1e} (bar {CRIT['bar_hx']:g}); {len(dd)} members")
    print("\n== The member's mass at departure and M_start, per t_dep (reports): M_th = r_th / 2; m_+, m_- the member's asymptotic masses (#225)")
    for h in hs:
        print(f"  h = {h:g}")
        print("   set  label t_dep   r_th      M_th=r_th/2   M_start    M_start-M_th   r_0/r_th   m_+       m_-       I_flux     plat1      u=M_s/r_th  1+phi     plat1/r_th")
        for m in sorted([m for m in members if m["h"] == h], key=lambda m: (m["set"], m["t_dep"])):
            print(f"   {m['set']:4s} {str(m['label']):5s} {m['t_dep']:6.2f} {m['r_th']:.6f}  {m['M_th']:.6f}   {m['M_start']:.6f}   {m['D_form']:+.6f}   {m['r0'] / m['r_th']:.6f}   {m['m_plus']:+.5f}  {m['m_minus']:+.5f}  {m['I_all']:+.6f}  {m['plat1']:.6f}   {m['u']:.6f}   {1 + m['phi']:.6f}  {m['ratio']:.6f}")
    print("\n== Which part carries the fall (the pooled stall members t_dep = 30 .. 54, #387's grid and #400's, per h; shares of the slope, bootstrap 5 - 95 % in brackets)")
    res = {}
    for h in hs:
        if not [m for m in members if m["h"] == h and m["set"] in ("387", "400")]:
            continue
        for var in ("cell", CRIT["F_refs"][0]):
            r = analyze_members(members, h, var)
            res[(h, var)] = r
            vn = "first trapped cell" if var == "cell" else f"F = {var:g}"
            rt = r["rat"]
            sl, sh, ci = rt["slopes"], rt["shares"], rt["ci"]
            print(f"  h = {h:g}, formation at the {vn}: {len(r['pool'])} members; ln (M_end/r_th) slope in t_dep {sl['tot'][0]:+.3e} +- {sl['tot'][1]:.1e}: formation (ln u) {sl['form'][0]:+.3e} +- {sl['form'][1]:.1e} "
                  f"(share {sh['form']:+.2f} [{ci['form'][0]:+.2f}, {ci['form'][2]:+.2f}]), flux (ln (1+phi)) {sl['flux'][0]:+.3e} +- {sl['flux'][1]:.1e} (share {sh['flux']:+.2f} [{ci['flux'][0]:+.2f}, {ci['flux'][2]:+.2f}]), "
                  f"closure share {sh['close']:+.3f}; verdict: {rt['verdict']}")
            d = r["dm"]
            if d is not None:
                print(f"        dM_end/dr_th window a (t_dep 30 .. 38, {r['nA']} members) {d['wa']['tot'][0]:.4f} +- {d['wa']['tot'][1]:.4f}, window b (46 .. 54, {r['nB']}) {d['wb']['tot'][0]:.4f} +- {d['wb']['tot'][1]:.4f}; fall {d['fall']['tot']:+.4f}: "
                      f"formation {d['wa']['form'][0]:.4f} -> {d['wb']['form'][0]:.4f} ({d['fall']['form']:+.4f}, share {d['shares']['form']:+.2f} [{d['ci']['form'][0]:+.2f}, {d['ci']['form'][2]:+.2f}]), flux {d['wa']['flux'][0]:+.4f} -> {d['wb']['flux'][0]:+.4f} "
                      f"({d['fall']['flux']:+.4f}, share {d['shares']['flux']:+.2f} [{d['ci']['flux'][0]:+.2f}, {d['ci']['flux'][2]:+.2f}]), closure share {d['shares']['close']:+.3f}; verdict: {d['verdict']}")
            else:
                print(f"        dM_end/dr_th windows: fewer than 3 members in a window (a {r['nA']}, b {r['nB']})")
            check(f"CLSH[{h:g},{var if var == 'cell' else format(var, 'g')}]", "the closure carries no slope (its share of the slope of ln (M/r_th) and of the fall of dM/dr_th)",
                  abs(sh["close"]) <= CRIT["bar_close_share"] and (d is None or abs(d["shares"]["close"]) <= CRIT["bar_close_share"]), f"{sh['close']:+.3f}, {d['shares']['close'] if d else float('nan'):+.3f} (bar {CRIT['bar_close_share']:g})")
    for h in hs:
        a_, b_ = res.get((h, "cell")), res.get((h, CRIT["F_refs"][0]))
        if a_ and b_:
            det = lambda v: v not in ("undetermined", "none")                  # noqa: E731
            ok = all((not (det(x) and det(y))) or x == y for x, y in ((a_["rat"]["verdict"], b_["rat"]["verdict"]), (a_["dm"]["verdict"] if a_["dm"] else "none", b_["dm"]["verdict"] if b_["dm"] else "none")))
            check(f"VERDDEC[{h:g}]", "the two decompositions (first trapped cell, F = 2) never give opposite determined verdicts", ok,
                  f"ln(M/r_th): {a_['rat']['verdict']} / {b_['rat']['verdict']}; dM/dr_th: {a_['dm']['verdict'] if a_['dm'] else '-'} / {b_['dm']['verdict'] if b_['dm'] else '-'}")
    if len(hs) == 2:
        for var in ("cell", CRIT["F_refs"][0]):
            a, b = res.get((hs[0], var)), res.get((hs[1], var))
            if not (a and b):
                continue
            det = lambda v: v not in ("undetermined", "none")                  # noqa: E731
            ok = all((not (det(x) and det(y))) or x == y for x, y in ((a["rat"]["verdict"], b["rat"]["verdict"]), (a["dm"]["verdict"] if a["dm"] else "none", b["dm"]["verdict"] if b["dm"] else "none")))
            dsh = max(abs(a["rat"]["shares"][k] - b["rat"]["shares"][k]) for k in ("form", "flux")) if var != "cell" else float("nan")
            if var != "cell":
                ok = ok and dsh <= CRIT["bar_share_h"]
            check(f"VERDH[{var if var == 'cell' else format(var, 'g')}]", "the two h do not give opposite determined verdicts" + ("; for the smooth split (F = 2) the shares agree within 0.1" if var != "cell" else ""), ok,
                  f"ln(M/r_th): {a['rat']['verdict']} / {b['rat']['verdict']}, dM/dr_th: {a['dm']['verdict'] if a['dm'] else '-'} / {b['dm']['verdict'] if b['dm'] else '-'}; share difference (ln ratio, formation) {dsh:.3f}")
    # other ranges, reports (post hoc)
    print("\n== Other ranges (post hoc, reports): slope of ln (M_end/r_th) in t_dep and its parts, formation at the first trapped cell / at F = 2")
    for h in hs:
        for nm, sets, lo, hi in (("#267 e = 7 .. 12", ("267",), 11.0, 22.0), ("#387 t_dep 22 .. 38", ("387",), 22.0, 38.0), ("#400 t_dep 38 .. 54", ("400",), 38.0, 54.0), ("#387 t_dep 30 .. 38", ("387",), 30.0, 38.0)):
            ms = [m for m in pick(members, h, sets) if lo <= m["t_dep"] <= hi and (m["set"] != "267" or m["label"] >= 7)]
            if len(ms) < 3:
                continue
            for var in ("cell", CRIT["F_refs"][0]):
                r = ratio_shares(ms, var)
                sl, sh, ci = r["slopes"], r["shares"], r["ci"]
                print(f"  h = {h:g}, {nm:20s} {'cell' if var == 'cell' else 'F = ' + format(var, 'g'):6s} n = {len(ms):2d}: total {sl['tot'][0]:+.3e} +- {sl['tot'][1]:.1e}; formation {sl['form'][0]:+.3e} (share {sh['form']:+.2f} [{ci['form'][0]:+.2f}, {ci['form'][2]:+.2f}]), "
                      f"flux {sl['flux'][0]:+.3e} (share {sh['flux']:+.2f} [{ci['flux'][0]:+.2f}, {ci['flux'][2]:+.2f}]), closure share {sh['close']:+.3f}; {r['verdict']}")
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        rows = [{k: v for k, v in m.items() if k != "s"} for m in members]
        json.dump(rows, open(os.path.join(outdir, "first_law_members.json"), "w"), indent=1)
    return finish(t0)


def main():
    global MUT, CACHE_FILE
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["states", "planted", "analyze"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--states", default=None)
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--cache", default=None, help="JSON file memoizing the static members' masses")
    ap.add_argument("--twin", type=float, default=None, help="development only: copy the members of hs[0] as members of this h (a stand-in for the second h; for the HX check and its mutation)")
    a = ap.parse_args()
    MUT = a.mutate
    CACHE_FILE = a.cache
    hs = tuple(float(x) for x in a.hs.split(","))
    t0 = time.time()
    if a.cmd == "states":
        states_cmd(hs, a.out)
        return 0
    if a.cmd == "planted":
        planted_checks()
        return 1 if finish(t0) else 0
    nf = 0
    print("== Planted exact Schwarzschild with a planted flux")
    planted_checks()
    print("\n== Stored members")
    nf = analyze_cmd(a.states, hs, a.dev, a.out, a.twin)
    return 1 if nf else 0


if __name__ == "__main__":
    sys.exit(main())
