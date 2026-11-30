#!/usr/bin/env python3
"""G's lifetime on the throat locus defined by the mode's departure time (#324), at D = 4, 5, 6.
Uses dn.py, threshold.py, throat_locus.py, throat_drift.py and g_d6.py of #39, #40, #225, #255 and #228 unchanged (imported, never modified).

    python3 departure_lifetime.py pilot                       the reader on #228's stored D = 6 pair, the control against #228's PH lines, the planted case
    python3 departure_lifetime.py pair --D=6 --hk=2 --delta=1e-11 --tcap=28 --out=DIR [--side=-1|1] [--B=0.04 --bis=DIR]   the pair p*_h -/+ delta of G kept as a locus series (#451: another B, p*_h from DIR)
    python3 departure_lifetime.py planted --v=0.1 --h=0.02 --out=DIR      PLX: family S in the drifting coordinates of #225, bisected, and its pair
    python3 departure_lifetime.py analyze --raw=DIR [--mutate=NAME]       every check and table from the stored pairs

Conventions as throat_locus.py (a = 1, 8 pi G = 1, t = (x+ + x-)/sqrt2, the locus is the minimum of r on each slice t = const, tau its proper time).
A pair is the two runs p*_h -/+ delta. mean r = the tuned throat's radius r_th(tau); odd = (r+ - r-)/2 is the unstable mode, u = odd/delta its response per unit delta.
By linearity the run at p*_h + d deviates from the tuned throat by d u(tau); its departure time is where d u = eps r_th (REL, the issue's definition) or d u = eps (ABS,
#228's post hoc rule). The criteria and mutations are CRIT and MUTATIONS below, as declared in negative-mass-raw I324-dh610/README.md before the runs of record."""
import contextlib
import io
import json
import math
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import checks           # noqa: E402,F401
import dn               # noqa: E402,F401
import threshold        # noqa: E402
import throat_locus as tl   # noqa: E402
import g_d6 as gd       # noqa: E402

SQ2 = math.sqrt(2.0)
LN10 = math.log(10.0)
W_EXACT = tl.W_EXACT
LMUT = None         # this file's mutation

HOME = os.path.expanduser("~/Source/negative-mass-raw")
R225 = os.path.join(HOME, "I225-dh610/runs")
R228 = os.path.join(HOME, "I228-dh610/runs")
R255 = os.path.join(HOME, "I255-dh610/runs")
RAW = os.path.join(HOME, "I324-dh610")


def lmut(name):
    return LMUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (negative-mass-raw I324-dh610/README.md, before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    eps=(0.03, 0.1, 0.3), eps_ref=0.1,          # the departure level; 0.1 is the primary
    decades=2.0, e_lo=3.0, e_step=0.5,          # windows [a, a + 2] in e = log10(1/delta), the readings on a grid of 0.5
    t_lo=4.0,                                   # the growth branch starts here (the pulse has left the throat; earlier |odd| is below roundoff)
    rho_max=0.04,                               # the linear gate: |odd|/r_th <= rho_max at the reading (the pair's own nonlinearity is 7 rho^2, measured)
    delta_A=1e-9, delta_X=1e-10,                # the stored pairs (#225/#228 and #255/#228); the new pair is delta_B
    delta_B={4: 1e-12, 5: 1e-12, 6: 1e-12}, delta_B2=2e-12,     # B2: a second new pair (reported, not gated), another roundoff realization of the same pair
    tcap={4: 28.0, 5: 26.0, 6: 30.0},           # the triangle of a new pair covers t <= tcap
    cal=dict(rho=(1e-5, 3e-3), rho_x=1e-4, spread=2e-3, c_bar=0.5),     # calibration window in |odd_A|/r, splice level, constancy of u_A/u_B, |c - 1| bar
    main_bar=0.02, eps_bar=0.02, ra_bar=0.005, idn_bar=2e-3, xp_bar=0.02,
    d4=dict(ref=0.8495, bar=0.005, e=(3.0, 11.0)),
    ctl_digits=dict(t=2, tau=2, r=3),
    plr=dict(W=W_EXACT[4], rdot=(0.09, 0.0), r0=1.2, eta=(-3e-4, 0.3), nl=7.0, bar=5e-3),
    plx=dict(vs=(0.1, 0.5), hs=(0.02, 0.01), bar=5e-3, tol=1e-13, tcap=24.0, tcap_bis=44.0),
)

MUTATIONS = {   # name: the checks whose verdict changes against the unmutated analysis of the development record (two coarsest h per D; RAW/dev/mut/mutate_dev1.log), computed before they were declared
    "tau_t": ["CTL", "D4", "IDN", "MAIN4", "MAIN5", "MAINa4", "MAINa5", "PLX", "RA6"],      # tau read as t (the observer is the grid's time, not the locus's proper time)
    "eps_abs": ["IDN", "PLR", "RA6"],                                                       # eps in units of a instead of r_th(tau)
    "rw_const": ["MAIN5", "MAINa5"],                                                        # r_th = 1 in the reference r_th/W
    "delta_label": ["CTL", "D4", "LBL", "RA6"],                                             # every pair's delta labelled 10 times too large
    "gate_off": ["PLX", "XPAIR4", "XPAIR5", "XPAIR6"],                                      # the linear gate |odd|/r_th <= 0.04 removed
    "cal_off": ["EPSn5", "EPSn6", "EPSr5", "IDN", "MAINa5", "PLR", "RA5", "XPAIR5", "XPAIR6"],      # the splice without the calibration constant c
    "w_scale": ["MAIN5", "MAINa5", "PLR", "PLX"],                                           # W of #195 scaled by 1.01
    "ra_scale": ["RA4", "RA5"],                                                             # the finer h's slopes scaled by 1.01 (RA6 already fails in the dev record)
    "pstar_off": ["PST"],                                                                   # p*_h shifted by 3e-9 in the check of the pairs' centre
}

results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(xs, f="{:.2e}"):
    return "[" + ", ".join(f.format(x) for x in xs) + "]"


# --------------------------------------------------------------------------------------------------------------------
# the pairs on disk
# --------------------------------------------------------------------------------------------------------------------
def hval(D, hk):
    return threshold.CRIT["H"][D - 2][hk]


def pair_paths(kind, D, hk, root=None):
    """(path of the side -1, path of the side +1) of the pair `kind`: 'A' (delta 1e-9, #225 and #228), 'X' (1e-10, #255 and #228), 'B' (new, root = RAW/runs/<dir>)."""
    h = hval(D, hk)
    if kind == "A":
        base = os.path.join(R228 if D == 6 else R225, "stall")
        pp = [os.path.join(base, f"stall_D{D}_h{h:g}_side{sd}.npz") for sd in (-1, 1)]
        if root and not os.path.exists(pp[0]):          # a development pair of this task
            pp = [os.path.join(root, f"pair_D{D}_h{h:g}_d1e-09_side{sd}.npz") for sd in (-1, 1)]
        return pp
    if kind == "X":
        base = os.path.join(R228, "stall_drift") if D == 6 else os.path.join(R255, "stall")
        return [os.path.join(base, f"stall_D{D}_B0.1_h{h:g}_d1e-10_side{sd}.npz") for sd in (-1, 1)]
    d = CRIT["delta_B2"] if kind == "B2" else CRIT["delta_B"][D]
    return [os.path.join(root, f"pair_D{D}_h{h:g}_d{d:g}_side{sd}.npz") for sd in (-1, 1)]


def load_side(path):
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    return {k: z[k] for k in ("s", "t", "r", "tau")}, meta


def make_pair(paths, delta):
    """The pair p*_h -/+ delta from its two files: mean and odd of r on the slices both runs have. delta_meta is half the amplitude difference in the files (LBL)."""
    A, ma = load_side(paths[0])
    B, mb = load_side(paths[1])
    com = np.intersect1d(A["s"], B["s"])
    ia, ib = np.searchsorted(A["s"], com), np.searchsorted(B["s"], com)
    lab = delta * (10.0 if lmut("delta_label") else 1.0)
    return dict(s=com, t=A["t"][ia], tau=0.5 * (A["tau"][ia] + B["tau"][ib]), r=0.5 * (A["r"][ia] + B["r"][ib]), odd=0.5 * (B["r"][ib] - A["r"][ia]),
                delta=lab, delta_meta=0.5 * (mb["A"] - ma["A"]), center=0.5 * (mb["A"] + ma["A"]), pstar=ma.get("pstar"), h=ma["h"], D=ma.get("D"))


# --------------------------------------------------------------------------------------------------------------------
# the response of the pair to delta (u), spliced from two pairs by linearity
# --------------------------------------------------------------------------------------------------------------------
def single(P):
    """A single pair as a response series: u = |odd|/delta (the sign matters only below t_lo, where roundoff decides it)."""
    od = np.abs(P["odd"])
    return dict(s=P["s"], t=P["t"], tau=P["tau"], r=P["r"], u=od / P["delta"], rho=od / P["r"], c=1.0, spread=0.0, spread_max=0.0, s_x=None)


def splice(PA, PB):
    """u(tau) from the larger-delta pair A (roundoff shifts its amplitude by n/delta_A ~ 1e-4 to 3e-4 and its odd part is linear while |odd|/r is small) up to the splice level,
    and from the smaller-delta pair B beyond it, scaled by c = u_A/u_B over the calibration window. Roundoff in the first time units seeds a constant shift n of the effective
    amplitude of each pair (u_B = u (1 + n/delta_B)), so c is constant in time; CAL checks that. Returns the series and the calibration."""
    cal = CRIT["cal"]
    sB = PB["s"]
    ia = np.minimum(np.searchsorted(PA["s"], sB), len(PA["s"]) - 1)
    inA = PA["s"][ia] == sB
    oA = np.where(inA, PA["odd"][ia], np.nan)
    rA = PA["r"][ia]
    rhoA = np.abs(oA) / rA
    uA = oA / PA["delta"]
    uB = PB["odd"] / PB["delta"]
    rhoB = np.abs(PB["odd"]) / PB["r"]
    w = inA & (rhoA >= cal["rho"][0]) & (rhoA <= cal["rho"][1]) & (rhoB <= CRIT["rho_max"]) & (uB > 0) & (PB["t"] >= CRIT["t_lo"])
    if w.sum() < 10:
        raise RuntimeError("the calibration window holds fewer than 10 slices")
    ratio = uA[w] / uB[w]
    c = float(np.median(ratio))
    p1, p99 = np.percentile(ratio, [1, 99])
    spread, spread_max = float((p99 - p1) / c), float((ratio.max() - ratio.min()) / c)
    sx = int(sB[np.where(w & (rhoA <= cal["rho_x"]))[0][-1]])
    early = sB <= sx
    cc = 1.0 if lmut("cal_off") else c
    return dict(s=sB, t=PB["t"], tau=np.where(early, PA["tau"][ia], PB["tau"]), r=np.where(early, rA, PB["r"]), u=np.where(early, np.abs(uA), cc * np.abs(uB)),
                rho=np.where(early, rhoA, rhoB), c=c, spread=spread, spread_max=spread_max, s_x=sx, n_cal=int(w.sum()), t_cal=(float(PB["t"][w][0]), float(PB["t"][w][-1])), t_x=float(PB["t"][early][-1]))


# --------------------------------------------------------------------------------------------------------------------
# the departure time: the reader
# --------------------------------------------------------------------------------------------------------------------
def depart(C, es, eps, rel=True, ph=False, rho_max=None):
    """tau_dep(e) of the run at p*_h + 10^-e: the first crossing of ln(u/r_th) (REL, d u = eps r_th) or ln u (ABS, d u = eps) with ln eps + e ln 10 on the growth branch
    (t >= t_lo up to the first slice where ln u stops rising), by linear interpolation between slices. A reading carries the pair's own |odd|/r_th at the crossing (rho) and is
    None when the crossing is absent or rho > rho_max (the linear gate). ph: #228's post hoc rule (the slices where ln u rose, t < 17.5, no gate)."""
    rho_max = CRIT["rho_max"] if rho_max is None else rho_max
    u, r, t, tau = C["u"], C["r"], C["t"], C["tau"]
    if lmut("eps_abs") and rel:
        rel = False
    idx = np.where(np.isfinite(u) & (u > 0))[0]
    if ph:
        lt = np.log(u[idx])
        idx = idx[np.concatenate([[True], np.diff(lt) > 0]) & (t[idx] < 17.5)]
    else:
        idx = idx[t[idx] >= CRIT["t_lo"]]
        bad = np.where(np.diff(np.log(u[idx])) <= 0)[0]
        if len(bad):
            idx = idx[:bad[0] + 1]
    rth = np.ones_like(r) if lmut("rth_const") else r
    q = np.log(u[idx]) - (np.log(rth[idx]) if rel else 0.0)
    tt = t[idx] if lmut("tau_t") else tau[idx]
    out = {}
    for e in es:
        target = math.log(eps) + e * LN10
        if len(q) < 2 or not (q.min() <= target <= q.max()):
            out[e] = None
            continue
        x = dict(e=float(e), t=float(np.interp(target, q, t[idx])), tau=float(np.interp(target, q, tt)), r=float(np.interp(target, q, r[idx])),
                 rho=float(np.interp(target, q, C["rho"][idx])))
        out[e] = None if (not ph and x["rho"] > rho_max and not lmut("gate_off")) else x
    return out


def egrid(e0, e1):
    return [round(e0 + k * CRIT["e_step"], 6) for k in range(int(round((e1 - e0) / CRIT["e_step"])) + 1)]


def windows(rd, W, key="tau"):
    """Slopes d tau_dep / d ln(1/delta) in the windows [a, a + 2] (a = e_lo, e_lo + 1, ...) from the readings rd (e -> reading or None): the end-point slope, the OLS slope on the
    grid, the window mean of r_th(tau_dep)/W (trapezoid in e) and its value at the middle, and the relative differences. A window with a missing reading is not evaluated."""
    out = []
    emax = max(rd)
    a = CRIT["e_lo"]
    wk = W * (1.01 if lmut("w_scale") else 1.0)
    while a + CRIT["decades"] <= emax + 1e-9:
        es = egrid(a, a + CRIT["decades"])
        pts = [rd.get(e) for e in es]
        if any(x is None for x in pts):
            out.append(dict(a=a, b=a + CRIT["decades"], ok=False, why=f"no reading at e = {[e for e, x in zip(es, pts) if x is None][0]:g}"))
        else:
            v = np.array([x[key] for x in pts])
            rt = np.array([x["r"] for x in pts]) / wk
            wt = np.ones(len(es))
            wt[0] = wt[-1] = 0.5
            sl = (v[-1] - v[0]) / (CRIT["decades"] * LN10)
            Rw = float(np.sum(wt * rt) / np.sum(wt))
            out.append(dict(a=a, b=a + CRIT["decades"], ok=True, slope=float(sl), ols=float(np.polyfit(np.array(es) * LN10, v, 1)[0]), Rw=Rw, Rmid=float(rt[len(rt) // 2]),
                            rel=float(sl / Rw - 1), rel_mid=float(sl / rt[len(rt) // 2] - 1), rho=max(x["rho"] for x in pts), tau0=float(pts[0]["tau"]), tau1=float(pts[-1]["tau"])))
        a += 1.0
    return out


def full_range(rd, e0, e1):
    """OLS slope of tau_dep over e in [e0, e1] on the grid (the window of #225's fits is [1e-11, 1e-3], e = 3 to 11); None when a reading is missing."""
    es = egrid(e0, e1)
    pts = [rd.get(e) for e in es]
    if any(x is None for x in pts):
        return None
    return float(np.polyfit(np.array(es) * LN10, [x["tau"] for x in pts], 1)[0])


# --------------------------------------------------------------------------------------------------------------------
# control: #228's post hoc departure lines, reproduced by the reader in their rule (pair A alone, ABS, mask)
# --------------------------------------------------------------------------------------------------------------------
def ph_lines(hk):
    """Run #228's posthoc_departure (imported unchanged) on the stored D = 6 pair and return its printed rows of eps = 0.1: {e: (t, tau, r)} and the window slopes {a: (slope, mid)}."""
    pa, pb = pair_paths("A", 6, hk)
    La, Lb = load_side(pa)[0], load_side(pb)[0]
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        gd.posthoc_departure(hk, La, Lb)
    rows, sl = {}, {}
    for ln in buf.getvalue().splitlines():
        m = re.match(r"\s+eps 0\.1 e\s+([\d.]+): t_dep\s+([\d.]+) tau_dep\s+([\d.]+) r_th ([\d.]+)", ln)
        if m:
            rows[float(m.group(1))] = tuple(float(x) for x in m.groups()[1:])
        if re.match(r"\s+eps 0\.1: e 3-5", ln):
            for mm in re.finditer(r"e (\d+)-(\d+): dtau_dep/dln ([\d.]+) \(r_th/W at the mid ([\d.]+)\)", ln):
                sl[float(mm.group(1))] = (float(mm.group(3)), float(mm.group(4)))
    return rows, sl


def chk_CTL(hks=(1, 2)):
    """CTL: the reader, in #228's rule, reproduces every printed number of #228's PH lines of eps = 0.1 (t_dep, tau_dep, r_th and the window slopes against r_th/W at the middle)."""
    dg = CRIT["ctl_digits"]
    ok, n, bad = True, 0, []
    W = W_EXACT[4]
    for hk in hks:
        rows, sl = ph_lines(hk)
        P = make_pair(pair_paths("A", 6, hk), CRIT["delta_A"])
        rd = depart(single(P), egrid(3.0, 11.0), 0.1, rel=False, ph=True)
        for e, (t_, ta, r_) in rows.items():
            x = rd.get(e)
            n += 3
            if x is None or (round(x["t"], dg["t"]), round(x["tau"], dg["tau"]), round(x["r"], dg["r"])) != (t_, ta, r_):
                ok = False
                bad.append((hk, e, x and (round(x["t"], 2), round(x["tau"], 2), round(x["r"], 3)), (t_, ta, r_)))
        for a, (s_, m_) in sl.items():
            x0, x1 = rd.get(a), rd.get(a + 2.0)
            n += 2
            mine = ((x1["tau"] - x0["tau"]) / (2 * LN10), 0.5 * (x0["r"] + x1["r"]) / W) if x0 and x1 else None
            if mine is None or (round(mine[0], 3), round(mine[1], 3)) != (s_, m_):
                ok = False
                bad.append((hk, a, mine, (s_, m_)))
    check("CTL", "the reader in #228's rule (pair at 1e-9 alone, absolute eps, the mask of rising ln|odd|) reproduces every number of #228's PH lines at eps = 0.1, both h", ok,
          f"{n} numbers at the printed digits" + ("" if ok else f"; differing: {bad[:4]}"))
    return ok


# --------------------------------------------------------------------------------------------------------------------
# planted pairs of known response: u(tau) = u_4 exp(int lambda), lambda = W / r_th(tau), r_th = r0 + rdot tau (PLR)
# --------------------------------------------------------------------------------------------------------------------
def synth_pair(delta, eta, W, rdot, r0, nl, dtau=0.004, tmax=32.0, rho_end=0.3):
    """The pair of a planted throat whose radius drifts at rdot and whose unstable mode grows at W/r_th: odd = delta u (1 + eta) (1 + nl rho^2) with rho = delta u (1 + eta)/r_th
    (eta: the roundoff amplitude shift, nl: the pair's own nonlinearity); the pair ends where rho reaches rho_end (a run that stops at its event). lapse 1: tau = t."""
    tau = np.arange(0.5, tmax, dtau)
    r = r0 + rdot * tau
    r4 = r0 + 4.0 * rdot
    lnu = math.log(5.0) + (W / rdot) * np.log(r / r4) if rdot else math.log(5.0) + W * (tau - 4.0) / r0
    lin = delta * np.exp(lnu) * (1.0 + eta)
    rho0 = lin / r
    odd = lin * (1.0 + nl * rho0 ** 2)
    n = int(np.argmax(rho0 > rho_end)) if (rho0 > rho_end).any() else len(tau)
    return dict(s=np.arange(n), t=tau[:n], tau=tau[:n], r=r[:n], odd=odd[:n], delta=delta, delta_meta=delta, center=0.0, pstar=0.0, h=dtau, D=6)


def synth_tau(e, eps, rel, W, rdot, r0):
    """The exact tau_dep(e) of the planted throat (closed form)."""
    t4, u4 = 4.0, 5.0
    r4 = r0 + rdot * t4
    target = math.log(eps) + e * LN10
    if rdot:
        k = W / rdot
        r = math.exp((target - math.log(u4) + k * math.log(r4)) / (k - 1.0)) if rel else r4 * math.exp((target - math.log(u4)) / k)
        return (r - r0) / rdot
    return t4 + (target - math.log(u4) + (math.log(r0) if rel else 0.0)) * r0 / W


def chk_PLR():
    """PLR: planted pairs at two delta with the roundoff shifts and the nonlinearity, through the splice and the reader: the REL window slopes equal the exact ones, and the ABS
    window slopes equal the window mean of r_th/W (the planted rate W/r_th recovered), for a drifting radius (rdot = 0.09) and a constant one."""
    c = CRIT["plr"]
    W = c["W"]
    ok, worst, worst_a, cs = True, 0.0, 0.0, []
    for rdot in c["rdot"]:
        PA = synth_pair(CRIT["delta_A"], c["eta"][0], W, rdot, c["r0"], c["nl"])
        PB = synth_pair(CRIT["delta_B"][6], c["eta"][1], W, rdot, c["r0"], c["nl"])
        C = splice(PA, PB)
        cs.append(C["c"])
        for eps in (0.03, 0.1, 0.3):
            es = egrid(3.0, 11.0)
            rd = depart(C, es, eps, rel=True)
            ra = depart(C, es, eps, rel=False)
            wr = windows(rd, W)
            wx = windows({e: (dict(rd[e], tau=synth_tau(e, eps, True, W, rdot, c["r0"])) if rd[e] else None) for e in es}, W)
            wa = windows(ra, W)
            for x, y in zip(wr, wx):
                if x["ok"]:
                    worst = max(worst, abs(x["slope"] / y["slope"] - 1))
            for x in wa:
                if x["ok"]:
                    worst_a = max(worst_a, abs(x["rel"]))
            n_ok = sum(x["ok"] for x in wr)
            ok &= n_ok >= 5
        print(f"    PLR rdot = {rdot:g}, r0 = {c['r0']:g}: splice c = u_A/u_B = {C['c']:.5f} (planted (1 + {c['eta'][0]:g})/(1 + {c['eta'][1]:g}) = {(1 + c['eta'][0]) / (1 + c['eta'][1]):.5f}), spread {C['spread']:.1e}, splice at t = {C['t_x']:.2f}")
    ok &= worst <= c["bar"] and worst_a <= c["bar"]
    check("PLR", "planted pairs (drifting radius rdot = 0.09 and constant, roundoff shifts -3e-4 and +30%, nonlinearity 7 rho^2) through the splice and the reader: REL window slopes against the exact ones, "
          "ABS window slopes against the mean of r_th/W (the planted rate recovered)", ok, f"worst REL {worst:.1e}, worst ABS {worst_a:.1e}, bar {c['bar']:g}; windows evaluated >= 5 at each eps")
    return ok


# --------------------------------------------------------------------------------------------------------------------
# the pilot: the reader on #228's stored D = 6 pairs
# --------------------------------------------------------------------------------------------------------------------
def print_windows(ws, tag):
    for x in ws:
        if x["ok"]:
            print(f"       {tag} e {x['a']:g}-{x['b']:g}: slope {x['slope']:.4f} (OLS {x['ols']:.4f}), r_th(tau_dep)/W window mean {x['Rw']:.4f} -> {x['rel']:+.4f}; at the middle {x['Rmid']:.4f} -> {x['rel_mid']:+.4f}; "
                  f"tau_dep {x['tau0']:.2f} to {x['tau1']:.2f}, max rho {x['rho']:.3f}")
        else:
            print(f"       {tag} e {x['a']:g}-{x['b']:g}: not evaluated ({x['why']})")


def pilot():
    chk_CTL()
    W = W_EXACT[4]
    for hk in (1, 2):
        h = hval(6, hk)
        PA = make_pair(pair_paths("A", 6, hk), CRIT["delta_A"])
        PX = make_pair(pair_paths("X", 6, hk), CRIT["delta_X"])
        print(f"  pilot D = 6, h = {h:g}: pair at 1e-9 (labelled {PA['delta']:g}, files {PA['delta_meta']:.6g}), pair at 1e-10 (files {PX['delta_meta']:.6g}); the pair ends at t = {PA['t'][-1]:.2f}, {PX['t'][-1]:.2f}")
        CA, CX = single(PA), single(PX)
        # constant ratio of the two pairs over the calibration window
        ia = np.searchsorted(PA["s"], PX["s"])
        ia = np.minimum(ia, len(PA["s"]) - 1)
        m = (PA["s"][ia] == PX["s"]) & (np.abs(PA["odd"][ia]) / PA["r"][ia] >= 1e-6) & (np.abs(PA["odd"][ia]) / PA["r"][ia] <= 3e-3) & (PX["t"] >= 4.0)
        ratio = (PA["odd"][ia][m] / PA["delta"]) / (PX["odd"][m] / PX["delta"])
        print(f"     u_9/u_10 over rho_9 in [1e-6, 3e-3] (t = {PX['t'][m][0]:.2f} to {PX['t'][m][-1]:.2f}): median {np.median(ratio):.5f}, spread {(ratio.max() - ratio.min()) / np.median(ratio):.1e}")
        rho_all = np.abs(PA["odd"]) / PA["r"]
        # nonlinearity: u_9 / (c u_10) - 1 against rho_9 beyond the window
        c_ = float(np.median(ratio))
        for rho_t in (0.01, 0.02, 0.04, 0.08):
            k = np.argmax(rho_all > rho_t)
            j = np.searchsorted(PX["s"], PA["s"][k])
            if j < len(PX["s"]) and PX["s"][j] == PA["s"][k]:
                nl = (PA["odd"][k] / PA["delta"]) / (c_ * PX["odd"][j] / PX["delta"]) - 1
                print(f"     rho_9 = {rho_all[k]:.4f} (t = {PA['t'][k]:.2f}): u_9/(c u_10) - 1 = {nl:+.2e} = {nl / rho_all[k] ** 2:.2f} rho^2")
        for eps in (0.1,):
            es = egrid(3.0, 11.0)
            for rel in (True, False):
                rA, rX = depart(CA, es, eps, rel=rel), depart(CX, es, eps, rel=rel)
                print(f"     eps {eps}, {'REL (eps r_th)' if rel else 'ABS (eps)'}: readable e from the 1e-9 pair: {[e for e in es if rA[e]][0]:g} to {[e for e in es if rA[e]][-1]:g}; from the 1e-10 pair: "
                      f"{[e for e in es if rX[e]][0]:g} to {[e for e in es if rX[e]][-1]:g}")
                print_windows(windows(rA, W), "1e-9 ")
                d = [abs(rA[e]["tau"] - rX[e]["tau"]) for e in es if rA[e] and rX[e]]
                print(f"       tau_dep from the 1e-9 pair against the 1e-10 pair over {len(d)} common readings: max |difference| {max(d):.4f} (expected ~ (n/delta_10) r_th/W = {np.median(ratio) - 1:+.1e} x 1)")
    chk_PLR()


# --------------------------------------------------------------------------------------------------------------------
# the runs: a pair of G at p*_h -/+ delta, and the planted pair of family S in the drifting coordinates
# --------------------------------------------------------------------------------------------------------------------
def cmd_pair(a):
    """The pair p*_h -/+ delta of G (B = 0.1) kept as a locus series (no profiles), the triangle t <= tcap, no early stop. p*_h is #40's, from the merged record of #228."""
    D, hk, delta, tcap, out = int(a["D"]), int(a["hk"]), float(a["delta"]), float(a["tcap"]), a["out"]
    n, h = D - 2, hval(D, hk)
    tl.RAW40 = gd.MERGED
    B = float(a["B"]) if "B" in a else None                     # #451: another normal amplitude B, p*_h from a stored bisection (--bis)
    if B is None:
        ps, s40 = tl.pstar_raw40(D, "G", hk)
    else:
        import throat_drift as td
        ps = td.pstar_of(D, B, hk, a["bis"])
    smax = tl.tcap_smax(h, tcap)
    os.makedirs(out, exist_ok=True)
    for sd in ((-1, 1) if "side" not in a else (int(a["side"]),)):
        A = ps + sd * delta
        t0 = time.time()
        d = tl.make_data(n, "G", h, smax, A, bare=True) if B is None else td.make_data_B(n, h, smax, A, B)
        L = tl.sweep(d, smax=smax, stop=False, col_levels=tl.LEVELS["col"], exp_levels=tl.LEVELS["exp"], log=lambda m: print(m, flush=True))
        tl.locus_series(L)
        meta = dict(D=D, family="G", B=0.1 if B is None else B, h=h, A=A, side=sd, delta=delta, pstar=ps, smax=smax, tcap=tcap, secs=time.time() - t0, rec=tl.record(L))
        tl.save_run(os.path.join(out, f"pair_D{D}_h{h:g}_d{delta:g}_side{sd}.npz" if B is None else f"pair_D{D}_B{B:g}_h{h:g}_d{delta:g}_side{sd}.npz"), L, meta)
        print(f"pair D={D} h={h:g} delta={delta:g} side={sd}: {time.time() - t0:.0f} s, slices {len(L['s'])}, last t {L['t'][-1]:.2f}, cross {L['cross']}", flush=True)
    return True


def cmd_planted(a):
    """PLX: family S in the pair-rescaled coordinates of #225 (the static throat drifts with v), p*_h by bisection of the locus's fate to tol, then the pair at delta_A. D = 4."""
    c = CRIT["plx"]
    v, h, out = float(a["v"]), float(a["h"]), a["out"]
    n, lam = 2, tl.lam_of_v(v)
    smax_b, smax = tl.tcap_smax(h, c["tcap_bis"]), tl.tcap_smax(h, c["tcap"])
    os.makedirs(out, exist_ok=True)

    def run(p):
        rec, _L = tl.run_point(n, "S", h, p, smax_b, lam=lam, need_loc=True)
        return dict(A=p, fate=rec["fate_loc"], T=None)
    t0 = time.time()
    lo, hi, stopped = threshold.bisect(run, *threshold.CRIT["bracket"]["S"], c["tol"])
    ps = 0.5 * (lo + hi)
    print(f"PLX v={v:g} h={h:g}: bisection {hi - lo:.2e} stopped={stopped} p*_h = {ps:.15e} ({time.time() - t0:.0f} s)", flush=True)
    for sd in (-1, 1):
        A = ps + sd * CRIT["delta_A"]
        d = tl.make_data(n, "S", h, smax, A, lam)
        L = tl.sweep(d, smax=smax, stop=False, col_levels=tl.LEVELS["col"], exp_levels=tl.LEVELS["exp"])
        tl.locus_series(L)
        meta = dict(D=4, family="S", h=h, A=A, side=sd, delta=CRIT["delta_A"], pstar=ps, v=v, lam=lam, smax=smax, lo=lo, hi=hi, stopped=stopped, rec=tl.record(L))
        tl.save_run(os.path.join(out, f"plx_h{h:g}_v{v:g}_side{sd}.npz"), L, meta)
        print(f"PLX v={v:g} side={sd}: slices {len(L['s'])}, last t {L['t'][-1]:.2f}, drift v on the locus at t = 10: {float(L['v'][np.argmin(abs(L['t'] - 10.0))]):.4f}", flush=True)
    return True


# --------------------------------------------------------------------------------------------------------------------
# the records: per (D, h) the pairs, the splice and the readings
# --------------------------------------------------------------------------------------------------------------------
HKS_REC = {4: (1, 2), 5: (1, 2), 6: (1, 2)}         # the two finest h of #40's three at each D
HKS_DEV = {4: (0, 1), 5: (0, 1), 6: (0, 1)}         # the two coarsest h: the development record
ES = egrid(3.0, 11.0)


def load_records(pairs, hks):
    """The record of each (D, hk): pair A (the stored 1e-9 pair, or this task's at the same delta where none is stored), the new pair B, the stored 1e-10 pair X where there is one,
    the spliced response and the readings of every eps in REL and ABS."""
    S = {}
    for D, hl in hks.items():
        for hk in hl:
            PA = make_pair(pair_paths("A", D, hk, pairs), CRIT["delta_A"])
            PB = make_pair(pair_paths("B", D, hk, pairs), CRIT["delta_B"][D])
            xp = pair_paths("X", D, hk)
            PX = make_pair(xp, CRIT["delta_X"]) if os.path.exists(xp[0]) else None
            b2 = pair_paths("B2", D, hk, pairs)
            PB2 = make_pair(b2, CRIT["delta_B2"]) if os.path.exists(b2[0]) else None
            C = splice(PA, PB)
            rd = {(eps, rel): depart(C, ES, eps, rel=rel) for eps in CRIT["eps"] for rel in (True, False)}
            S[(D, hk)] = dict(D=D, hk=hk, h=PB["h"], W=Wm(D), PA=PA, PB=PB, PX=PX, PB2=PB2, C=C, rd=rd,
                              ws={k: windows(v, Wm(D)) for k, v in rd.items()})
    return S


def report_record(R):
    D, W, C = R["D"], R["W"], R["C"]
    PA, PB, PX = R["PA"], R["PB"], R["PX"]
    print(f"  D = {D}, h = {R['h']:g}: pairs at {PA['delta']:g} (ends t = {PA['t'][-1]:.2f}), {PB['delta']:g} (ends t = {PB['t'][-1]:.2f})" + (f", {PX['delta']:g} (stored, ends t = {PX['t'][-1]:.2f})" if PX else "") + f"; r_th(tau) = {PB['r'][np.searchsorted(PB['t'], 8.0)]:.4f} at t = 8")
    for k, P in (("A", PA), ("B", PB), ("X", PX)):
        if P is not None:
            rho = np.abs(P["odd"]) / P["r"]
            print(f"     linear window of the pair at {P['delta']:g} ({k}): |odd|/r_th reaches 0.01 at t = {P['t'][np.argmax(rho > 0.01)]:.2f}, 0.04 at t = {P['t'][np.argmax(rho > 0.04)]:.2f} (tau {P['tau'][np.argmax(rho > 0.04)]:.2f}), "
                  f"1e-5 at t = {P['t'][np.argmax(rho > 1e-5)]:.2f}")
    if PX is not None:
        CX = splice(PA, PX)
        print(f"     the stored pair X at {PX['delta']:g} against A over the same window: u_A/u_X = {CX['c']:.5f} (spread {CX['spread']:.1e}), the constant roundoff shift of the two pairs")
    print(f"     splice: u_A/u_B = {C['c']:.5f} (spread {C['spread']:.1e} over {C['n_cal']} slices, t = {C['t_cal'][0]:.2f} to {C['t_cal'][1]:.2f}), spliced at t = {C['t_x']:.2f}")
    for eps in CRIT["eps"]:
        for rel in (True, False):
            ws = R["ws"][(eps, rel)]
            print(f"     eps {eps:g} {'REL (eps r_th)' if rel else 'ABS (eps)    '}: " + "; ".join(
                f"e {x['a']:g}-{x['b']:g} {x['slope']:.4f} ({x['rel']:+.4f})" if x["ok"] else f"e {x['a']:g}-{x['b']:g} n/a" for x in ws))
    for rel in (True, False):
        pw = pred_windows(R, rel)
        print(f"     eps {CRIT['eps_ref']:g} {'REL' if rel else 'ABS'} against the model " + ("r_th/(W - rdot)" if rel else "r_th/W (mean of the grid)") + ": " + ", ".join("n/a" if x is None else f"{x:+.4f}" for x in pw))
    b2_report(R)
    rd1 = R["rd"][(CRIT["eps_ref"], True)]
    es_i = [e for e in ES if abs(e - round(e)) < 1e-9 and rd1[e]]
    print("     tau_dep, t_dep, r_th(tau_dep)/W at e = " + ", ".join(f"{e:g}" for e in es_i) + " (eps 0.1, REL): " + "; ".join(f"{rd1[e]['tau']:.3f}, {rd1[e]['t']:.3f}, {rd1[e]['r'] / R['W']:.4f}" for e in es_i))
    if R["D"] in (4, 5):
        lv = series_levels(R["D"], R["hk"])
        for side, name in ((-1, "collapse r_min = 0.5"), (1, "expansion r_min = 2")):
            print(f"     #225's lifetime at the level ({name}) minus tau_dep at e = " + ", ".join(f"{e:g}" for e in es_i if e in lv[side]) + ": " + ", ".join(f"{lv[side][e] - rd1[e]['tau']:+.3f}" for e in es_i if e in lv[side]))
        sw = series_windows(R["D"], R["hk"])
        for side, name in ((-1, "collapse r_min = 0.5"), (1, "expansion r_min = 2")):
            print(f"     #225's lifetime at the level ({name}), the same windows: " + ", ".join(f"e {x['a']:g}: {x['slope']:.4f}" for x in sw[side]))
    print("     rdot at the departures (eps 0.1, REL) e = 3, 5, 7, 9, 11: " + ", ".join("n/a" if R["rd"][(CRIT["eps_ref"], True)][e] is None else
          f"{rdot_at(R['C'], R['rd'][(CRIT['eps_ref'], True)][e]['tau']):.4f}" for e in (3.0, 5.0, 7.0, 9.0, 11.0)))


def rdot_at(C, tau0, win=0.25):
    """dr_th/dtau of the tuned throat at tau0: a linear fit of the pair's mean radius over +- win in tau."""
    m = np.abs(C["tau"] - tau0) <= win
    return float(np.polyfit(C["tau"][m], C["r"][m], 1)[0])


def pred_windows(R, rel=True):
    """Reported, not gated: the windows' slope against the model r_th/(W - rdot) (REL; r_th/W for ABS), averaged over the window like the reference: what 1/lambda = r_th/W and the identity
    slope = 1/(lambda - rdot/r_th) give together."""
    out = []
    for x in R["ws"][(CRIT["eps_ref"], rel)]:
        if not x["ok"]:
            out.append(None)
            continue
        es = egrid(x["a"], x["b"])
        rd = R["rd"][(CRIT["eps_ref"], rel)]
        v = np.array([rd[e]["r"] / (R["W"] - (rdot_at(R["C"], rd[e]["tau"]) if rel else 0.0)) for e in es])
        wt = np.ones(len(es))
        wt[0] = wt[-1] = 0.5
        out.append(float(x["slope"] / (np.sum(wt * v) / np.sum(wt)) - 1))
    return out


def kappa_B(PA, PB):
    """Reported: the contamination of the new pair's mean radius by the amplitude shift of its two runs, (r_B - r_A)/odd_B over the calibration window (r_A's own contamination is 1e-4 or less)."""
    cal = CRIT["cal"]
    ia = np.minimum(np.searchsorted(PA["s"], PB["s"]), len(PA["s"]) - 1)
    ok = PA["s"][ia] == PB["s"]
    rho = np.where(ok, np.abs(PA["odd"][ia]) / PA["r"][ia], np.nan)
    m = ok & (rho >= cal["rho"][0]) & (rho <= cal["rho"][1]) & (PB["odd"] > 0)
    k = (PB["r"][m] - PA["r"][ia][m]) / PB["odd"][m]
    return float(np.median(k)), float(np.percentile(k, 99) - np.percentile(k, 1))


def series_levels(D, hk):
    """#225's stored lifetimes of the same runs at the locus levels: {side: {e: tau}} (collapse r_min = 0.5, expansion r_min = 2)."""
    import glob
    h = hval(D, hk)
    pts = []
    for f in sorted(glob.glob(os.path.join(R225, "series", f"D{D}_G_h{h:g}", "points_*.jsonl"))):
        pts += [json.loads(l) for l in open(f)]
    return {side: {round(p_["e"], 6): p_["loc"][key][1] for p_ in pts if p_["phase"] == "series" and p_["side"] == side and key in p_["loc"]} for side, key in ((-1, "c:0.5"), (1, "e:2.0"))}


def series_windows(D, hk):
    """Reported, not gated: #225's lifetimes of the same runs at the levels of the locus (tau at r_min = 0.5 on the collapse side, 2 on the expansion side; D = 4, 5) in the same windows of
    e, from its stored points (the departure and the level are different events: the offset between them is the nonlinear stage)."""
    import glob
    h = hval(D, hk)
    pts = []
    for f in sorted(glob.glob(os.path.join(R225, "series", f"D{D}_G_h{h:g}", "points_*.jsonl"))):
        pts += [json.loads(l) for l in open(f)]
    out = {}
    for side, key in ((-1, "c:0.5"), (1, "e:2.0")):
        rd = {}
        for p_ in pts:
            if p_["phase"] == "series" and p_["side"] == side and key in p_["loc"]:
                rd[round(p_["e"], 6)] = dict(tau=p_["loc"][key][1], r=1.0, rho=0.0)
        rd = {e: rd.get(e) for e in ES}
        out[side] = [x for x in windows(rd, 1.0) if x["ok"]]
    return out


def b2_report(R):
    """Reported, not gated: the same windows (eps = 0.1) from the splice of the pair A with the second new pair B2 (another roundoff realization), against those of B."""
    if R["PB2"] is None:
        return
    C2 = splice(R["PA"], R["PB2"])
    k1, sp1 = kappa_B(R["PA"], R["PB"])
    k2, sp2 = kappa_B(R["PA"], R["PB2"])
    print(f"     B2 (delta {R['PB2']['delta']:g}): c = {C2['c']:.5f} (spread {C2['spread']:.1e}); mean-radius contamination kappa = (r_B - r_A)/odd_B: B {k1:+.3f}, B2 {k2:+.3f}")
    for rel in (True, False):
        rd2 = depart(C2, ES, CRIT["eps_ref"], rel=rel)
        w2 = windows(rd2, R["W"])
        w1 = R["ws"][(CRIT["eps_ref"], rel)]
        d = [(x["a"], y["slope"] / x["slope"] - 1) for x, y in zip(w1, w2) if x["ok"] and y["ok"]]
        print(f"     B2 against B, {'REL' if rel else 'ABS'} window slopes: " + ", ".join(f"e {a:g}: {v:+.4f}" for a, v in d) + "; B2's own " + ", ".join(f"{y['rel']:+.4f}" if y["ok"] else "n/a" for y in w2))


def nl_coefficient(R):
    """Reported: the nonlinearity of the larger-delta pair A beyond the calibration window, (u_A/(c u_B) - 1)/rho_A^2, from the splice's own two pairs."""
    PA, PB, C = R["PA"], R["PB"], R["C"]
    out = []
    ia = np.minimum(np.searchsorted(PA["s"], PB["s"]), len(PA["s"]) - 1)
    ok = PA["s"][ia] == PB["s"]
    rho = np.where(ok, np.abs(PA["odd"][ia]) / PA["r"][ia], np.nan)
    for rt in (0.01, 0.02, 0.04):
        k = int(np.argmax(rho > rt)) if (rho > rt).any() else None
        if k is None or PB["odd"][k] <= 0:
            continue
        nl = (PA["odd"][ia][k] / PA["delta"]) / (C["c"] * PB["odd"][k] / PB["delta"]) - 1
        out.append((float(rho[k]), float(nl / rho[k] ** 2)))
    return out


# --------------------------------------------------------------------------------------------------------------------
# the checks (one id per D where a mutation has to be able to flip it)
# --------------------------------------------------------------------------------------------------------------------
def Wm(D):
    """W of #195 (a mutation scales it by 1.01)."""
    return W_EXACT[D - 2] * (1.01 if lmut("w_scale") else 1.0)


def by_D(S):
    return sorted({R["D"] for R in S.values()})


def finest(S, D):
    return min((R for R in S.values() if R["D"] == D), key=lambda R: R["h"])


def chk_LBL(S):
    """LBL: each pair's label delta is half the amplitude difference of its two files and its centre is p*_h; PST: for the pairs A and B p*_h is #40's, bit for bit."""
    bad, n = [], 0
    for R in S.values():
        for k in ("PA", "PB", "PX"):
            P = R[k]
            if P is None:
                continue
            n += 1
            if abs(P["delta_meta"] / P["delta"] - 1) > 1e-6 or (P["pstar"] is not None and abs(P["center"] - P["pstar"]) > 1e-15):
                bad.append((R["D"], R["h"], k, P["delta_meta"], P["delta"]))
    check("LBL", "every pair's label delta is half the amplitude difference in its files, and its centre is p*_h", not bad, f"{n} pairs" + (f"; wrong: {bad[:3]}" if bad else ""))
    tl.RAW40 = gd.MERGED
    bad = []
    for R in S.values():
        ps = tl.pstar_raw40(R["D"], "G", R["hk"])[0] + (3e-9 if lmut("pstar_off") else 0.0)
        for k in ("PA", "PB"):
            if R[k]["pstar"] != ps:
                bad.append((R["D"], R["h"], k))
    check("PST", "the pairs A and B of every record are centred on #40's p*_h, bit for bit", not bad, f"wrong: {bad[:3]}" if bad else "")


def chk_CAL(S):
    """CALn: u_A/u_B is constant over the calibration window (p1 to p99 spread; the roundoff shift is a constant amplitude shift) and the shift is a fraction of delta_B, not a mislabelled delta."""
    c = CRIT["cal"]
    for D in by_D(S):
        ok, rows = True, []
        for R in sorted((R for R in S.values() if R["D"] == D), key=lambda R: -R["h"]):
            C = R["C"]
            good = C["spread"] <= c["spread"] and abs(C["c"] - 1) <= c["c_bar"]
            ok &= good
            rows.append(f"h = {R['h']:g}: c = {C['c']:.5f}, spread {C['spread']:.1e} (max-min {C['spread_max']:.1e})")
        check(f"CAL{D}", f"D = {D}: u_A/u_B over the calibration window is constant to {c['spread']:g} (p1 to p99) and within {c['c_bar']:g} of 1 (the roundoff shift n/delta_B)", ok, "; ".join(rows))


def chk_XPAIR(S):
    """XPAIRn: the stored pair at 1e-10 alone (gated) gives the spliced readings on every common e (eps = 0.1, REL): the answer does not depend on the delta of the pair."""
    for D in by_D(S):
        ok, rows = True, []
        for R in sorted((R for R in S.values() if R["D"] == D and R["PX"] is not None), key=lambda R: -R["h"]):
            rx = depart(single(R["PX"]), ES, CRIT["eps_ref"], rel=True)
            rs = R["rd"][(CRIT["eps_ref"], True)]
            d = [abs(rx[e]["tau"] - rs[e]["tau"]) for e in ES if rx[e] and rs[e]]
            good = len(d) >= 8 and max(d) <= CRIT["xp_bar"]
            ok &= good
            rows.append(f"h = {R['h']:g}: {len(d)} readings, max |tau difference| {max(d):.4f}")
        if rows:
            check(f"XPAIR{D}", f"D = {D}: the 1e-10 pair alone gives the spliced tau_dep(e) on its common readings to {CRIT['xp_bar']:g} (>= 8 readings)", ok, "; ".join(rows))


def local_rate(C, tau0, rel=True, win=0.25):
    m = (np.abs(C["tau"] - tau0) <= win) & np.isfinite(C["u"]) & (C["u"] > 0)
    q = np.log(C["u"][m]) - (np.log(C["r"][m]) if rel else 0.0)
    return np.polyfit(C["tau"][m], q, 1)[0]


def chk_IDN(S):
    """IDN: the window slope is the mean over the window of 1/(d ln(u/r_th)/d tau) at the departures (REL; 1/(d ln u/d tau) for ABS), computed from the series' own derivative and
    not from the crossings: d tau_dep/d ln(1/delta) = 1/(lambda - rdot/r_th). The mean over the 0.5 grid (trapezoid) against the window's end-point slope."""
    worst, n = 0.0, 0
    for R in S.values():
        for rel in (True, False):
            rd = R["rd"][(CRIT["eps_ref"], rel)]
            for x in R["ws"][(CRIT["eps_ref"], rel)]:
                if not x["ok"]:
                    continue
                es = egrid(x["a"], x["b"])
                loc = np.array([1.0 / local_rate(R["C"], rd[e]["tau"], rel) for e in es])
                wt = np.ones(len(es))
                wt[0] = wt[-1] = 0.5
                worst = max(worst, abs(np.sum(wt * loc) / np.sum(wt) / x["slope"] - 1))
                n += 1
    check("IDN", "the window slope equals the mean of 1/(d ln(u/r_th)/d tau) at the departures (1/(lambda - rdot/r_th); ABS: 1/lambda), computed from the series' derivative", worst <= CRIT["idn_bar"],
          f"{n} windows, worst {worst:.1e}, bar {CRIT['idn_bar']:g}")


def chk_RA(S):
    """RAn: window slopes (eps = 0.1, REL and ABS) at the two finest h of D agree."""
    for D in by_D(S):
        hs = sorted([R for R in S.values() if R["D"] == D], key=lambda R: -R["h"])
        if len(hs) < 2:
            continue
        worst, n, w10, w11 = 0.0, 0, 0.0, 0.0
        for rel in (True, False):
            for x, y in zip(hs[-2]["ws"][(CRIT["eps_ref"], rel)], hs[-1]["ws"][(CRIT["eps_ref"], rel)]):
                if x["ok"] and y["ok"]:
                    d = abs((1.01 if lmut("ra_scale") else 1.0) * y["slope"] / x["slope"] - 1)
                    worst = max(worst, d)
                    if x["b"] <= 10.0 + 1e-9:
                        w10 = max(w10, d)
                    else:
                        w11 = max(w11, d)
                    n += 1
        check(f"RA{D}", f"D = {D}: window slopes at the two finest h agree to {CRIT['ra_bar']:g} (eps = 0.1, REL and ABS)", worst <= CRIT["ra_bar"] and n >= 10,
              f"h = {hs[-2]['h']:g}, {hs[-1]['h']:g}: {n} windows, worst {worst:.1e}; reported: windows ending at e <= 10 {w10:.1e}, the window e = 9 to 11 {w11:.1e}")


def chk_MAIN(S, rel=True):
    """MAINn (REL: the deviation eps r_th, the issue's definition) and MAINan (ABS: eps, #228's rule): at the finest h, dtau_dep/dln(1/delta) in every window of two decades equals the
    window mean of r_th(tau_dep)/W to 2 %. At least five windows are evaluated."""
    cid = "MAIN" if rel else "MAINa"
    for D in by_D(S):
        R = finest(S, D)
        ws = [x for x in R["ws"][(CRIT["eps_ref"], rel)] if x["ok"]]
        if lmut("rw_const"):                      # r_th in the reference replaced by 1
            ws = [dict(x, rel=x["slope"] * Wm(D) - 1) for x in ws]
        d = max(abs(x["rel"]) for x in ws) if ws else float("nan")
        good = len(ws) >= 5 and d <= CRIT["main_bar"]
        check(f"{cid}{D}", f"D = {D}: {'REL' if rel else 'ABS'}: dtau_dep/dln(1/delta) in each window of two decades equals r_th(tau_dep)/W (window mean) to {CRIT['main_bar']:g} (eps = 0.1, h = {R['h']:g})", good,
              f"{len(ws)} windows: " + ", ".join(f"{x['rel']:+.4f}" for x in ws))


def chk_D4(S):
    """D4: at D = 4 the OLS slope of tau_dep over e = 3 to 11 (the window of #225's fits), eps = 0.1, REL, reproduces #225's 0.8495 to 0.5 %."""
    c = CRIT["d4"]
    R = finest(S, 4)
    sl = full_range(R["rd"][(CRIT["eps_ref"], True)], *c["e"])
    sl_abs = full_range(R["rd"][(CRIT["eps_ref"], False)], *c["e"])
    ok = sl is not None and abs(sl / c["ref"] - 1) <= c["bar"]
    rW = float(np.mean([x["r"] for x in R["rd"][(CRIT["eps_ref"], True)].values() if x])) / Wm(4)
    check("D4", f"D = 4: the OLS slope of tau_dep over e = {c['e'][0]:g} to {c['e'][1]:g} reproduces #225's {c['ref']} to {c['bar']:g}", ok,
          f"h = {R['h']:g}: REL {sl:.5f} ({sl / c['ref'] - 1:+.4f}), ABS {sl_abs:.5f}; 1/W = {1 / Wm(4):.5f}, mean r_th/W {rW:.5f}" if sl is not None else "no slope")


def chk_EPS(S):
    """EPSnn: the three eps agree on the slope in units of r_th(tau_dep)/W (REL) in every window all three read, to 2 % of eps = 0.1's. EPSrn: the same on the raw slope in the same window
    of e (the literal reading of the issue); it can hold only where r_th is constant, since the departure at larger eps is later and r_th has grown."""
    for cid, key in (("EPSn", "rel"), ("EPSr", "slope")):
        for D in by_D(S):
            R = finest(S, D)
            worst, n = 0.0, 0
            for i, x0 in enumerate(R["ws"][(CRIT["eps_ref"], True)]):
                xs = [R["ws"][(eps, True)][i] for eps in CRIT["eps"]]
                if all(x["ok"] for x in xs):
                    v = [(1 + x["rel"]) if key == "rel" else x["slope"] for x in xs]
                    worst = max(worst, max(abs(a / v[1] - 1) for a in v))
                    n += 1
            check(f"{cid}{D}", f"D = {D}: eps = 0.03, 0.1, 0.3 agree on the {'slope in units of r_th(tau_dep)/W' if key == 'rel' else 'raw slope'} in each window to {CRIT['eps_bar']:g} (REL, h = {R['h']:g})",
                  n >= 5 and worst <= CRIT["eps_bar"], f"{n} windows, worst {worst:.4f}")


def chk_PLX(plx):
    """PLX: #225's planted drifting throat (family S, the static throat drifting at v in the grid; D = 4) through the same reader: its e-fold 1/W is recovered in tau in every window the
    pair at 1e-9 reads, for v = 0.1 and 0.5 at two h (the same readings in t are off by the drift)."""
    c = CRIT["plx"]
    W = Wm(4)
    hs = [h for h in c["hs"] if os.path.exists(os.path.join(plx, f"plx_h{h:g}_v{c['vs'][0]:g}_side-1.npz"))]
    ok, rows = len(hs) >= 1, []
    for h in hs:
        for v in c["vs"]:
            P = make_pair([os.path.join(plx, f"plx_h{h:g}_v{v:g}_side{sd}.npz") for sd in (-1, 1)], CRIT["delta_A"])
            rd = depart(single(P), ES, CRIT["eps_ref"], rel=True)
            ws = [x for x in windows(rd, W) if x["ok"]]
            wt = [x for x in windows(rd, W, key="t") if x["ok"]]
            dev = max(abs(x["slope"] * W - 1) for x in ws) if ws else float("nan")
            ok &= len(ws) >= 3 and dev <= c["bar"]
            rows.append(f"h = {h:g}, v = {v:g}: {len(ws)} windows, tau slope x W - 1 in [{min(x['slope'] * W - 1 for x in ws):+.4f}, {max(x['slope'] * W - 1 for x in ws):+.4f}] "
                        f"(read in t: {min(x['slope'] * W - 1 for x in wt):+.3f} to {max(x['slope'] * W - 1 for x in wt):+.3f})")
    check("PLX", f"planted drifting throat of #225 (family S, v = {c['vs']}, D = 4, h in {hs}): the e-fold 1/W is recovered in tau in every window to {c['bar']:g}", ok, "; ".join(rows))


def analyze(pairs, plx, hks, mutation=None):
    results.clear()
    tilde = lambda x: x.replace(os.path.expanduser("~"), "~")      # noqa: E731
    print(f"departure_lifetime.py analyze: pairs {tilde(pairs)}, planted {tilde(plx)}" + (f", mutation {mutation}" if mutation else ""))
    chk_CTL()
    chk_PLR()
    chk_PLX(plx)
    S = load_records(pairs, hks)
    chk_LBL(S)
    chk_CAL(S)
    for key in sorted(S):
        report_record(S[key])
        print("     nonlinearity of the larger pair beyond the window (reported): " + ", ".join(f"rho = {r:.3f}: {c:.2f} rho^2" for r, c in nl_coefficient(S[key])))
    chk_XPAIR(S)
    chk_IDN(S)
    chk_RA(S)
    chk_MAIN(S, True)
    chk_MAIN(S, False)
    chk_D4(S)
    chk_EPS(S)
    n_fail = sum(1 for _, ok in results if ok is False)
    print(f"{len(results)} checks, {sum(1 for _, ok in results if ok)} pass, {n_fail} fail" + ("" if not n_fail else ": " + ", ".join(c for c, ok in results if ok is False)))
    return S


def run_quiet(pairs, plx, hks, mutation):
    global LMUT
    LMUT = mutation
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            analyze(pairs, plx, hks, mutation)
        return dict(results), None
    except Exception as exc:                # a mutated analysis may leave no calibration window
        return dict(results), repr(exc)
    finally:
        LMUT = None


def cmd_mutate(a):
    """The verdict changes of each mutation against the unmutated analysis of the same record, compared with the sets declared from the development record (exit 1 on a difference in --dev)."""
    raw = os.path.expanduser(a.get("raw", RAW))
    dev = "dev" in a
    pairs, plx, hks = os.path.join(raw, "dev/pairs" if dev else "runs/pairs"), os.path.join(raw, "dev/plx" if dev else "runs/plx"), HKS_DEV if dev else HKS_REC
    base, err = run_quiet(pairs, plx, hks, None)
    assert err is None, err
    names = [a["only"]] if "only" in a else list(MUTATION_NAMES)
    bad = 0
    for m in names:
        cur, err = run_quiet(pairs, plx, hks, m)
        flips = sorted(c for c in base if cur.get(c) != base[c])
        decl = MUTATIONS.get(m)
        tag = "" if decl is None else (" = the dev record's declared set" if sorted(decl) == flips else f" != the dev record's declared set {sorted(decl)}")
        bad += dev and decl is not None and sorted(decl) != flips
        print(f"{m}: fires {flips}" + (f" (analysis raised {err})" if err else "") + tag, flush=True)
    return bad == 0


MUTATION_NAMES = ["tau_t", "eps_abs", "rw_const", "delta_label", "gate_off", "cal_off", "w_scale", "ra_scale", "pstar_off"]


def main():
    global LMUT
    a = {}
    for x in sys.argv[2:]:
        if x.startswith("--"):
            k, _, v = x[2:].partition("=")
            a[k] = v
    LMUT = a.get("mutate")
    cmd = sys.argv[1] if len(sys.argv) > 1 else "pilot"
    if cmd == "pilot":
        pilot()
    elif cmd == "pair":
        cmd_pair(a)
    elif cmd == "planted":
        cmd_planted(a)
    elif cmd == "mutate":
        raise SystemExit(0 if cmd_mutate(a) else 1)
    elif cmd == "analyze":
        raw = os.path.expanduser(a.get("raw", RAW))
        dev = "dev" in a
        analyze(os.path.join(raw, "dev/pairs" if dev else "runs/pairs"), os.path.join(raw, "dev/plx" if dev else "runs/plx"), HKS_DEV if dev else HKS_REC, LMUT)
        raise SystemExit(1 if any(ok is False for _, ok in results) else 0)
    else:
        raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
