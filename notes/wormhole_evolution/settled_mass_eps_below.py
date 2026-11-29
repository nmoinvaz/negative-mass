#!/usr/bin/env python3
"""Scan the departure threshold eps below 1e-3 for the 24 settled-mass members (#344). D = 4, delta = 1e-8, h = 0.005. Stored runs only; nothing is evolved.

#323 refitted the frozen form P4 (#295) over the fifteen at eps = 1e-3, 2e-3, 5e-3, 1e-2 and predicted the held-out nine (N1 to N3, X1 to X3, Y1 to Y3): X2 and X3 stay beyond 6e-5 at every eps. The coordinator's
`ind323` found that without e12 in the fit (the fourteen) X's miss falls with eps from 1e-3 to 1e-2, with e12 it is flat. Below 1e-3 the second-order part of the reading vanishes as eps^2 and e12's first-order mode
(#318) as eps: the one direction of eps not read. This driver reads the 24 members and the symmetric member B0 at eps = 3e-4 and 1e-4 with #323's four readings (REF, WJ, REF-V3, WJ-V3, imported from
`settled_mass_eps_scan`, itself importing `settled_mass_speed` (#314) and `settled_mass_eps` (#296)), refits P4 over the fifteen and over the fourteen (e12 out), and predicts the nine and e12.

    python3 settled_mass_eps_below.py analyze --part=record|dev [--mutate=NAME] [--baseline=LOG]

--part=dev reads the real members only at eps >= 1e-3 (a guard raises below): the "new" grid is the proxy (1.778e-3, 1.334e-3), eps values #323 read post hoc and no control prints; the planted cases always run
at 1e-3, 3e-4, 1e-4 (synthetic data). The mutation effects of the raw README were computed so, before any real reading below 1e-3.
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
import settled_mass_eps_scan as S             # noqa: E402  (#323's driver: the four readings, the refit and the planted pairs, imported unchanged)
sp, e2, s3, r, b, m = S.sp, S.e2, S.s3, S.r, S.b, S.m

BAR = 6e-5
NEW = (3e-4, 1e-4)                            # the issue's grid (record)
PROXY = (1.778e-3, 1.334e-3)                  # development stand-ins: eps >= 1e-3, not in #323's printed grid
CTRL = S.GRID                                 # #323's grid, printed: 1e-3, 2e-3, 5e-3, 1e-2
PLANT = (1e-3, 3e-4, 1e-4)                    # the planted cases always run here
FINE = tuple(1e-4 * 10.0 ** (k / 8.0) for k in range(9))      # post hoc: 1e-4 to 1e-3 in eight log steps
READ4 = S.READ4
F15 = tuple(S.REFERENCE_NAMES)
F14 = tuple(n for n in F15 if n != "e12")
HELD = S.HELD
NAMES_N, NAMES_X, NAMES_Y = S.NAMES_N, S.NAMES_X, S.NAMES_Y
GROUPS = (("N", NAMES_N), ("X", NAMES_X), ("Y", NAMES_Y))
REAL = set(F15) | set(HELD) | {"B0"}
OUT323 = os.path.join(HERE, "settled_mass_eps_scan_output.txt")
RAW = os.path.normpath(os.path.join(HERE, "..", "..", "..", "negative-mass-raw"))
IND323 = os.path.join(RAW, "I323-mac-review", "ind323_run2.txt")
MUT = None
PART = "record"
NEWREAD = NEW
FITS = {"15": F15, "14": F14}
results = []
BASE = set()

CRIT = dict(
    bar=BAR,
    bar_ind323=2e-6,                 # printed (3 digits) fourteen/fifteen X of ind323_run2 against this code at eps = 1e-3..1e-2: measured 9.5e-7 at most (half a printed unit is 5e-7)
    bar_dep=3e-6,                    # #323's DEPX bar
    mono_lo=1.9, mono_hi=2.4,        # t_dep shift per decade of eps, as #323's MONO (observed 1.949 to 2.065)
    dep_tmin=1.0, dep_rows=0.5, dep_loc=1.0,    # departure clear of #266's t >= 6 clip by 1, of the first and last stored row by 0.5 (speed window) and of the locus ends by 1
    b0r=(-1.41, 0.14),               # (r_th - 1)/eps^2 at B0: #296's -1.41, 10 % (the planted reader's interpolation wobble is +-8 % about its mean, #296's four printed values are within 6 %)
    b0v=(-3.24, 0.065),              # rdot_th/eps^2 at B0: #296's -3.24, 2 % (planted gain constant to 0.15 %, #296's printed values within 0.7 %)
    pl4_seed=344,
)


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'POST HOC, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


OUTCOME = ("PN_", "PX_", "PY_", "XCLOSE_", "E12_", "B0R_", "B0V_")


def elab(eps):
    return f"{eps:.4g}"


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        new_out = [c for c in new if c.startswith(OUTCOME)]
        new_core = [c for c in new if c not in new_out]
        want = sorted(MUTATIONS.get(MUT, []))
        ok = new_core == want
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; controls and planted checks newly fired {new_core}, declared {want}; outcome checks newly fired (not declared) {new_out}: {'MATCH' if ok else 'DIFFERENT'}")
        return 0 if ok else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# readings (#323's, imported); a guard keeps the development partition at eps >= 1e-3
# --------------------------------------------------------------------------------------------------------------------
def install_guard():
    orig = S.ref_read

    def ref_read(p, eps):
        if PART == "dev" and eps < 1e-3 * (1 - 1e-9) and p["name"] in REAL:
            raise RuntimeError(f"development partition: {p['name']} must not be read at eps = {eps:g} < 1e-3")
        x = orig(p, eps)
        if mut("b0_scale") and p["name"] == "B0":                    # B0's second-order part x 1.5 (a copy: the cache keeps the true reading)
            x = dict(x, rth=1.0 + 1.5 * (x["rth"] - 1.0), rdot=1.5 * x["rdot"])
        return x
    S.ref_read = ref_read


def readings(P, B0, eps):
    e_use = eps
    if mut("eps_swap") and eps == NEWREAD[-1]:
        e_use = NEWREAD[0]                       # the smaller new eps reads the larger one
    return S.reading_sets(P, B0, e_use)


def gmax(res, names):
    return float(np.max(np.abs([res[HELD.index(nm)] for nm in names])))


def fit_all(R, Mv, test=HELD):
    """(fit key, reading) -> S.scan over the fifteen / the fourteen."""
    return {(fk, k): S.scan(R[k], Mv, FITS[fk], test) for fk in FITS for k in READ4}


# --------------------------------------------------------------------------------------------------------------------
# printed numbers of #323 and of the coordinator's ind323
# --------------------------------------------------------------------------------------------------------------------
def parse323():
    """#323's refit table (record 4): (eps, reading) -> dict(co, ins, loo, res) of (value, half-unit) pairs."""
    out, on = {}, False
    for ln in open(OUT323):
        if ln.startswith("== refit over the fifteen at each eps and reading"):
            on = True
            continue
        if on:
            mt = re.match(r"^\s+([0-9.]+)\s+(REF-V3|WJ-V3|REF|WJ)\s+(.*)$", ln)
            if mt:
                parts = mt.group(3).split("|")
                head = parts[0].split()
                cols = [x for p_ in parts[1:] for x in p_.split()]
                out[(float(mt.group(1)), mt.group(2))] = dict(co=[e2.pnum(x) for x in head[:3]], ins=e2.pnum(head[3]), loo=e2.pnum(head[4]), res=[e2.pnum(x) for x in cols])
            elif out:
                break
    return out


def parse_ind323():
    """ind323_run2's printed X rows (V3) over the fifteen and the fourteen and the fifteen's largest N, Y: eps label -> dict."""
    out = {}
    for ln in open(IND323):
        mt = re.match(r"^\s+eps (\S+): fifteen X (\S+), (\S+), (\S+) \(#323 .*?\); N, Y max (\S+); fourteen X (\S+), (\S+), (\S+)", ln)
        if mt:
            g = mt.groups()
            out[float(g[0])] = dict(x15=[float(x) for x in g[1:4]], ny15=float(g[4]), x14=[float(x) for x in g[5:8]])
    return out


# --------------------------------------------------------------------------------------------------------------------
# planted: B0PL (a planted static member: the reader's gain on the second-order part) and PL4 (a known eps trend with and without a contaminated fit member)
# --------------------------------------------------------------------------------------------------------------------
def check_b0pl():
    """B0PL: a planted static member (r_th = 1, gamma_1 = 0, mean throat radius 1 + alpha (q/r)^2, alpha = -1.41) through the reference reader at 1e-3, 3e-4, 1e-4 and a dense sweep. Gated: r_th and rdot_th equal the
    expected reading of an independent implementation (linear interpolation of the rows at the root-found departure, #314's S0 estimator) to 1e-9 and 1e-4 relative. Reported: the reader's gain on the exact second-order
    part (interpolation of rows every 0.5 in t, the speed's window), the envelope the real B0's coefficients are judged against."""
    pb = S.planted_parts(0.0, 1.0, 0.0, 1e-8, S.CRIT["alpha"], static=True)
    eb = S.planted_entry(pb, S.H)
    B0p = dict(name="B0pl", grp="B0", e=eb)
    dr = dv = 0.0
    gr, gv = [], []
    for eps in tuple(PLANT) + tuple(1e-4 * 10.0 ** (k / 20.0) for k in range(41)):
        tr = S.planted_truth(pb, eb, eps)
        x = S.ref_read(B0p, eps)
        dr = max(dr, abs(x["rth"] - tr["r_exp"]))
        dv = max(dv, abs(x["rdot"] - tr["v_exp"]) / max(abs(tr["v_exp"]), 1e-30))
        gr.append((x["rth"] - 1.0) / (tr["r_exact"] - 1.0))
        gv.append(x["rdot"] / tr["v_exact"])
    check("B0PL", "a planted static member with a second-order part (alpha = -1.41) through the reference reader at eps = 1e-3, 3e-4, 1e-4 and a dense sweep (1e-4 to 1e-2, 41 values): r_th and rdot_th equal the expected "
          "reading of an independent implementation (root-found departure, interpolated rows, #314's S0; r_th to 2e-9, rdot_th to 1 % relative)", dr <= 2e-9 and dv <= 1e-2,
          f"max |r_th - expected| {dr:.1e} (bar 2e-9), max relative |rdot_th - expected| {dv:.1e} (bar 1e-2)")
    print(f"    B0PL against the exact planted second-order part (reported): gain on (r_th - 1) {min(gr):.3f} to {max(gr):.3f} (mean {np.mean(gr):.3f}), gain on rdot_th {min(gv):.4f} to {max(gv):.4f}; "
          f"the planted reading's (r_th - 1)/eps^2 at 3e-4, 1e-4: " + ", ".join(f"{(S.ref_read(B0p, e_)['rth'] - 1) / e_ ** 2:+.3f}" for e_ in NEW) + "; rdot_th/eps^2: " + ", ".join(f"{S.ref_read(B0p, e_)['rdot'] / e_ ** 2:+.3f}" for e_ in NEW))


PL4_DX = (+9.0e-5, +2.1e-4, +2.0e-4)               # planted X offsets (the form outside its data), eps-independent
PL4_KAP = -0.5                                     # planted first-order contamination of the stand-in for e12: rdot_th += KAP * eps


def check_pl4():
    """PL4: 24 planted members whose readings are the true state (eps-independent), M = P4's form exactly, except an eps-independent offset at X1 to X3 (PL4_DX) and a first-order contamination of one fit member's
    speed (rdot += PL4_KAP eps, the stand-in for e12). Expected (written first): over the fourteen (stand-in out) N, Y residuals 0 and X residuals = PL4_DX at every eps; over the fifteen the residuals equal an independent
    implementation (normal equations), the deviation from the fourteen's falls with eps by more than a factor 5 from 1e-3 to 1e-4, and X's miss 'does not move' over the fourteen and 'moves' over the fifteen (S.moves, 25 %)."""
    rng = np.random.default_rng(CRIT["pl4_seed"])
    fit, held = S.planted_set(rng)
    st = {nm: (g0, r0, v / S.TAU) for nm, g0, r0, v in fit + held}
    P4 = S.P4
    M = {nm: s[1] * (S.M0 + P4[0] * s[0] + P4[1] * s[0] ** 2 + P4[2] * s[2]) for nm, s in st.items()}
    fit_n, held_n = tuple(x[0] for x in fit), tuple(x[0] for x in held)
    for k, nm in enumerate(held_n[3:6]):
        M[nm] += PL4_DX[k]
    stand = fit_n[8]
    fit14 = tuple(n for n in fit_n if n != stand)
    worst_exp, worst14, dev15 = 0.0, 0.0, {}
    xmax = {"15": [], "14": []}
    for eps in PLANT:
        R = {nm: s for nm, s in st.items()}
        R[stand] = (st[stand][0], st[stand][1], st[stand][2] + PL4_KAP * eps)
        for fk, names in (("15", fit_n), ("14", fit14)):
            sc = S.scan(R, M, names, held_n)
            A = np.stack([[R[n][0], R[n][0] ** 2, R[n][2]] for n in names])
            y = np.array([M[n] / R[n][1] - S.M0 for n in names])
            co = np.linalg.solve(A.T @ A, A.T @ y)
            exp = np.array([M[n] - R[n][1] * (S.M0 + co[0] * R[n][0] + co[1] * R[n][0] ** 2 + co[2] * R[n][2]) for n in held_n])
            worst_exp = max(worst_exp, float(np.max(np.abs(sc["res"] - exp))))
            xmax[fk].append(float(np.max(np.abs(sc["res"][3:6]))))
            if fk == "14":
                want = np.zeros(9)
                want[3:6] = PL4_DX
                worst14 = max(worst14, float(np.max(np.abs(sc["res"] - want))))
            else:
                sc14 = S.scan(R, M, fit14, held_n)
                dev15[eps] = float(np.max(np.abs(sc["res"] - sc14["res"])))
    ratio = dev15[1e-4] / dev15[1e-3]
    mv14, mv15 = S.moves(xmax["14"]), S.moves(xmax["15"])
    ok = worst_exp <= 1e-10 and worst14 <= 1e-10 and dev15[1e-4] < dev15[3e-4] < dev15[1e-3] and ratio < 0.2 and (not mv14) and mv15
    check("PL4", "24 planted members with an eps-independent offset at X1 to X3 (9e-5, 2.1e-4, 2.0e-4) and a first-order contamination (kappa eps) of one fit member's speed: over the fourteen N, Y residuals are 0 and X equals the offset; "
          "over the fifteen the scan equals the normal equations, the deviation from the fourteen falls monotonically with eps (1e-4 / 1e-3 below 0.2), X's miss does not move over the fourteen and moves over the fifteen", ok,
          f"max |scan - expected| {worst_exp:.1e} (bar 1e-10), fourteen vs the planted offsets {worst14:.1e} (bar 1e-10); fifteen's deviation from the fourteen {dev15[1e-3]:.2e}, {dev15[3e-4]:.2e}, {dev15[1e-4]:.2e} (ratio {ratio:.3f}); "
          f"largest X {', '.join(f'{x:.2e}' for x in xmax['15'])} (fifteen, moves {mv15}), {', '.join(f'{x:.2e}' for x in xmax['14'])} (fourteen, moves {mv14})")


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def analyze_cmd():
    global FITS
    t0 = time.time()
    install_guard()
    P, B0 = S.load("record")
    if mut("rows_cut"):                          # the stored rows lose t < 13.5 (the departures' reach)
        for p in P + [B0]:
            p["e"]["m"]["rows"] = [rw for rw in p["e"]["m"]["rows"] if rw["t"] >= 13.5]
    Mv = {p["name"]: p["M"] for p in P}
    byname = {p["name"]: p for p in P}
    S.GRID = CTRL
    epsall = sorted(set(CTRL) | set(NEWREAD))
    print(f"== part {PART}: 24 members (the fifteen and the held-out nine) and B0, h = {S.H}; control grid {', '.join(elab(e_) for e_ in CTRL)}; "
          f"{'new grid' if PART == 'record' else 'PROXY grid (development, eps >= 1e-3)'} {', '.join(elab(e_) for e_ in NEWREAD)}; fit sets: fifteen ({len(F15)}), fourteen ({len(FITS['14'])}, e12 out)")
    RS, REFS, B0S = {}, {}, {}
    for eps in epsall:
        RS[eps], REFS[eps], B0S[eps] = readings(P, B0, eps)
    miss = [f"{p['name']}@{e_:g}" for e_ in epsall for p in P if not S.finite(REFS[e_][p["name"]].values()) or not S.finite(S.wj_read(p, e_))]
    check("CFG", "M_0 = 0.223086, the frozen P4 of #295, the fifteen are #295's, the fourteen are the fifteen without e12 only, the held-out nine are N1-N3, X1-X3, Y1-Y3, bar 6e-5, the issue's grid",
          abs(S.M0 - 0.223086) < 1e-12 and len(F15) == 15 and "e12" in F15 and len(FITS["14"]) == 14 and "e12" not in FITS["14"] and set(FITS["14"]) == set(F15) - {"e12"} and len(HELD) == 9
          and BAR == 6e-5 and NEW == (3e-4, 1e-4) and CTRL == (1e-3, 2e-3, 5e-3, 1e-2) and len(S.P4) == 3, f"M_0 {S.M0}, P4 {S.P4}, fifteen {len(F15)}, fourteen {len(FITS['14'])}")
    check("RUNS", "every member and B0 reads at every eps with finite (t_dep, gamma_1, r_th, rdot_th) under REF and WJ", not miss, f"missing {miss[:6]}" if miss else "")
    # ---- item 2: every departure lies inside the stored rows
    bad, mn_t, mn_lo, mn_hi, mn_loc = [], 1e9, 1e9, 1e9, 1e9
    for eps in NEWREAD:
        for p in P + [B0]:
            td = REFS[eps][p["name"]]["t_dep"] if p["name"] != "B0" else B0S[eps]["ref"]["t_dep"]
            ts = [rw["t"] for rw in p["e"]["m"]["rows"]]
            loc = p["e"]["loc"]
            tlo, thi = float(min(loc["t_a"].min(), loc["t_b"].min())), float(max(loc["t_a"].max(), loc["t_b"].max()))
            if not np.isfinite(td):
                bad.append(f"{p['name']}@{eps:g} nan")
                continue
            mn_t, mn_lo, mn_hi, mn_loc = min(mn_t, td), min(mn_lo, td - ts[0]), min(mn_hi, ts[-1] - td), min(mn_loc, td - tlo, thi - td)
            if td - 6.0 < CRIT["dep_tmin"] or td - ts[0] < CRIT["dep_rows"] or ts[-1] - td < CRIT["dep_rows"] or td - tlo < CRIT["dep_loc"] or thi - td < CRIT["dep_loc"]:
                bad.append(f"{p['name']}@{eps:g} t_dep {td:.3f} rows {ts[0]:.1f}..{ts[-1]:.1f}")
    check("DEPIN", "at every new eps every member's and B0's departure lies inside the stored rows and locus: t_dep - 6 >= 1 (clear of #266's t >= 6 clip), t_dep - first row >= 0.5 and last row - t_dep >= 0.5 (both bracketing "
          "slices and the speed window), 1 clear of the locus ends", not bad,
          f"earliest t_dep {mn_t:.3f}, smallest margins: clip {mn_t - 6.0:.3f}, first row {mn_lo:.3f}, last row {mn_hi:.3f}, locus {mn_loc:.3f}; outside {bad[:4]}")
    # ---- the departure: own implementation against #266's, and its growth
    dep_err = 0.0
    for p in P + [B0]:
        t, tau, rr, odd = sp.pair_mean(p["e"]["loc"])
        for eps in epsall:
            own = sp.dep_own(t, rr, odd, eps=eps * (10.0 if mut("dep_eps") else 1.0))
            td = REFS[eps][p["name"]]["t_dep"] if p["name"] != "B0" else B0S[eps]["ref"]["t_dep"]
            dep_err = max(dep_err, abs(own - td))
    check("DEPX", "the departure time written in `settled_mass_speed` (ln-linear in |odd|/r = eps) equals #266's `departure_time` to 3e-6 at every member, B0 and eps read", dep_err <= CRIT["bar_dep"], f"max {dep_err:.1e}")
    sh_bad, sh_all = [], []
    for p in P + [B0]:
        td = [REFS[e_][p["name"]]["t_dep"] if p["name"] != "B0" else B0S[e_]["ref"]["t_dep"] for e_ in epsall]
        for i in range(len(epsall) - 1):
            per = (td[i + 1] - td[i]) / math.log10(epsall[i + 1] / epsall[i])
            sh_all.append(per)
            if not (CRIT["mono_lo"] <= per <= CRIT["mono_hi"]):
                sh_bad.append(f"{p['name']} {epsall[i]:g}->{epsall[i + 1]:g} {per:.3f}")
    check("MONO", "t_dep rises with eps between every adjacent pair of eps read, at 1.9 to 2.4 per decade, at every member and B0", not sh_bad, f"per decade {min(sh_all):.3f} to {max(sh_all):.3f}; outside {sh_bad[:4]}")
    if miss and MUT is not None:                 # a mutation that leaves readings outside the stored rows: the residuals are not computable
        print(f"\n== readings outside the stored rows under the mutation ({len(miss)}): the refits are not computed")
        return finish(t0)
    # ---- controls against the printed numbers
    pb0 = S.parse296_b0()
    bad = []
    for eps in CTRL:
        x = S.ref_read(B0, eps)
        for key, v, pn in (("t_dep", x["t_dep"], pb0[eps][0]), ("r_th - 1", x["rth"] - 1.0, pb0[eps][1]), ("rdot_th", x["rdot"], pb0[eps][2])):
            if not S.within(v, pn):
                bad.append(f"B0@{eps:g} {key} {v:.4e} vs {pn[0]}")
    check("B0CTRL", "B0's t_dep, r_th - 1 and rdot_th at eps = 1e-3, 2e-3, 5e-3, 1e-2 equal #296's printed table to half a unit of the last printed digit", not bad, f"differing {bad[:4]}")
    p323 = parse323()
    bad, ncmp = [], 0
    ctrl_tab = {}
    for eps in CTRL:
        ctrl_tab[eps] = {}
        for k in READ4:
            sc = S.scan(RS[eps][k], Mv, F15, HELD)
            ctrl_tab[eps][k] = sc
            pr = p323[(eps, k)]
            vals = [(f"a", sc["co"][0], pr["co"][0]), ("b", sc["co"][1], pr["co"][1]), ("c", sc["co"][2], pr["co"][2]),
                    ("ins", float(np.max(np.abs(sc["ins"]))), pr["ins"]), ("loo", float(np.max(np.abs(sc["loo"]))), pr["loo"])] + [(HELD[j], sc["res"][j], pr["res"][j]) for j in range(9)]
            for nm, v, pn in vals:
                ncmp += 1
                if not S.within(v, pn):
                    bad.append(f"{k}@{eps:g} {nm} {v:.6g} vs {pn[0]}")
    check("CTRL323", "at eps = 1e-3, 2e-3, 5e-3, 1e-2 and all four readings the refit over the fifteen reproduces #323's printed row: (a, b, c), in-sample and leave-one-out maxima and the nine residuals (14 numbers x 16 rows), "
          "to half a unit of the last printed digit", not bad and ncmp == 14 * 16 and len(p323) == 16, f"{ncmp} numbers compared; differing {bad[:5]}")
    ind = parse_ind323()
    bad, worst = [], 0.0
    for eps in CTRL:
        pi = ind[eps]
        s15 = ctrl_tab[eps]["REF-V3"]
        s14 = S.scan(RS[eps]["REF-V3"], Mv, FITS["14"], HELD)
        x15 = [s15["res"][HELD.index(n)] for n in NAMES_X]
        x14 = [s14["res"][HELD.index(n)] for n in NAMES_X]
        ny15 = max(abs(s15["res"][HELD.index(n)]) for n in NAMES_N + NAMES_Y)
        d = max(max(abs(a - c) for a, c in zip(x15, pi["x15"])), max(abs(a - c) for a, c in zip(x14, pi["x14"])), abs(ny15 - pi["ny15"]))
        worst = max(worst, d)
        if d > CRIT["bar_ind323"]:
            bad.append(f"{eps:g}: {d:.2e}")
    check("CTRLIND", "at eps = 1e-3, 2e-3, 5e-3, 1e-2 the REF-V3 refit over the fifteen and over the fourteen reproduces the coordinator's independent reader (`ind323`, printed to three digits): X1 to X3 (both fits) and the fifteen's "
          "largest N, Y residual, to 2e-6", not bad, f"worst {worst:.2e} (bar 2e-6); over {bad}")
    sc_ref = S.scan(RS[1e-3]["REF"], Mv, F15, F15[:1])
    check("FRZ", "the refit over the fifteen at eps = 1e-3 (REF) returns the frozen (a, b, c) of #295 to 1e-9", float(np.max(np.abs(sc_ref["co"] - np.array(S.P4)))) <= 1e-9, f"max {float(np.max(np.abs(sc_ref['co'] - np.array(S.P4)))):.1e}")
    # ---- planted
    print("\n== planted cases")
    S.check = check
    S.GRID = PLANT
    S.check_prd()
    S.check_pl2()
    S.GRID = CTRL
    check_b0pl()
    check_pl4()
    # ---- the readings, the refits and the predictions at the new eps
    print(f"\n== the members at departure, reference reading, at eps = {', '.join(elab(e_) for e_ in NEWREAD)} and 1e-3 (gamma_1, r_th, rdot_th; t_dep)")
    eps_show = tuple(NEWREAD) + (1e-3,)
    print("    member    " + "".join(f"| eps {elab(e_):>6s}: gamma_1   r_th       rdot_th      t_dep  " for e_ in eps_show))
    for p in P:
        print(f"    {p['name']:7s}   " + "".join(f"| {REFS[e_][p['name']]['g1']:+.6f} {REFS[e_][p['name']]['rth']:.6f} {REFS[e_][p['name']]['rdot']:+.4e} {REFS[e_][p['name']]['t_dep']:7.3f}  " for e_ in eps_show))
    print("    B0 (static): " + "; ".join(f"{elab(e_)}: r_th - 1 {B0S[e_]['ref']['rth'] - 1:+.3e} (WJ {B0S[e_]['wj'][1] - 1:+.3e}), rdot_th {B0S[e_]['ref']['rdot']:+.3e}, gamma_1 {B0S[e_]['ref']['g1']:+.1e}, t_dep {B0S[e_]['ref']['t_dep']:.3f}" for e_ in eps_show))
    tab = {}
    print(f"\n== refit over the fifteen (15) and over the fourteen (14, e12 out) at each eps and reading: (a, b, c), in-sample and leave-one-out maxima of the fit set, M - predicted at N1 N2 N3 | X1 X2 X3 | Y1 Y2 Y3 | e12 (bar {BAR:g})")
    print("    eps      fit reading   a          b          c          in-sample  LOO        | N1          N2          N3          |  X1          X2          X3          |  Y1          Y2          Y3          |  e12")
    for eps in epsall:
        fa = fit_all(RS[eps], Mv)
        for fk in FITS:
            for k in READ4:
                sc = fa[(fk, k)]
                tab[(eps, fk, k)] = sc
                e12 = S.scan(RS[eps][k], Mv, FITS[fk], ("e12",))["res"][0]
                rs_ = "  ".join(f"{x:+.2e}" for x in sc["res"][:3]) + "  |  " + "  ".join(f"{x:+.2e}" for x in sc["res"][3:6]) + "  |  " + "  ".join(f"{x:+.2e}" for x in sc["res"][6:9])
                print(f"    {elab(eps):8s} {fk:3s} {k:7s}  {sc['co'][0]:+.5f}  {sc['co'][1]:+.5f}  {sc['co'][2]:+.5f}  {float(np.max(np.abs(sc['ins']))):.2e}  {float(np.max(np.abs(sc['loo']))):.2e}  | {rs_}  |  {e12:+.2e}")
    # ---- outcome checks at the new eps
    print()
    for eps in NEWREAD:
        for fk in FITS:
            for k in READ4:
                sc = tab[(eps, fk, k)]
                for G, names in GROUPS:
                    rs_ = [sc["res"][HELD.index(nm)] for nm in names]
                    check(f"P{G}_{k}_{fk}@{elab(eps)}", f"{k}, fit over the {'fifteen' if fk == '15' else 'fourteen'}, eps = {elab(eps)}: {names[0]} to {names[-1]} predicted within 6e-5", float(np.max(np.abs(rs_))) <= BAR, "M - pred " + ", ".join(f"{x:+.2e}" for x in rs_))
    for eps in NEWREAD:
        for k in READ4:
            e12 = S.scan(RS[eps][k], Mv, FITS["14"], ("e12",))["res"][0]
            check(f"E12_{k}@{elab(eps)}", f"{k}, eps = {elab(eps)}: e12 is predicted within 6e-5 by the fit over the fourteen (the fit that does not hold it)", abs(e12) <= BAR, f"M - pred {e12:+.2e}")
    for fk in FITS:
        for k in READ4:
            ok_eps = [e_ for e_ in NEWREAD if float(np.max(np.abs(tab[(e_, fk, k)]["res"]))) <= BAR and float(np.max(np.abs(tab[(e_, fk, k)]["ins"]))) <= BAR]
            check(f"XCLOSE_{k}_{fk}", f"{k}, fit over the {'fifteen' if fk == '15' else 'fourteen'}: at some new eps all nine are within 6e-5 and the fit set's in-sample error is at most 6e-5", len(ok_eps) > 0,
                  f"eps with all nine within and in-sample <= 6e-5: {[elab(e_) for e_ in ok_eps]}; largest X miss " + ", ".join(f"{elab(e_)}: {gmax(tab[(e_, fk, k)]['res'], NAMES_X):.2e}" for e_ in NEWREAD))
    # ---- item 5: B0's second-order part
    print("\n== B0's second-order part against #296's -1.41 eps^2 and -3.24 eps^2 (REF; WJ for r_th)")
    for eps in tuple(NEWREAD) + CTRL:
        x = B0S[eps]["ref"]
        print(f"    eps {elab(eps):>6s}: (r_th - 1)/eps^2 {(x['rth'] - 1.0) / eps ** 2:+.4f} (WJ {(B0S[eps]['wj'][1] - 1.0) / eps ** 2:+.4f}), rdot_th/eps^2 {x['rdot'] / eps ** 2:+.4f}, r_th - 1 {x['rth'] - 1.0:+.3e}, rdot_th {x['rdot']:+.3e}")
    for eps in NEWREAD:
        x = B0S[eps]["ref"]
        cr, cv = (x["rth"] - 1.0) / eps ** 2, x["rdot"] / eps ** 2
        check(f"B0R_{elab(eps)}", f"B0 at eps = {elab(eps)}: (r_th - 1)/eps^2 within 10 % of #296's -1.41", abs(cr - CRIT["b0r"][0]) <= CRIT["b0r"][1], f"{cr:+.4f}, r_th - 1 = {x['rth'] - 1.0:+.3e}")
        check(f"B0V_{elab(eps)}", f"B0 at eps = {elab(eps)}: rdot_th/eps^2 within 2 % of #296's -3.24", abs(cv - CRIT["b0v"][0]) <= CRIT["b0v"][1], f"{cv:+.4f}, rdot_th = {x['rdot']:+.3e}")
    # ---- X's miss against eps: does it move (reported, the 25 % rule of #323)
    print("\n== X's largest miss against eps (1e-3 first; moves = changes by more than 25 % of its 1e-3 value at some eps read): per reading and fit")
    seq = [1e-3] + list(NEWREAD)
    for fk in FITS:
        for k in READ4:
            v = [gmax(tab[(e_, fk, k)]["res"], NAMES_X) for e_ in seq]
            print(f"    {fk} {k:7s} " + ", ".join(f"{elab(e_)}: {x:.2e}" for e_, x in zip(seq, v)) + f"  -> {'moves' if S.moves(v) else 'does not move'}")
    if PART == "record" and MUT is None:          # a mutated run does not run the post hoc block (it reads eps x 10 beyond the stored rows under dep_eps)
        post_hoc(P, B0, Mv, RS, tab, REFS)
    elif PART == "record":
        print("\n== post hoc blocks are not run under a mutation")
    else:
        print("\n== post hoc blocks (finer grid below 1e-3, the 24-member refit, the speed the miss needs) read eps < 1e-3 and are skipped in the development partition")
    return finish(t0)


def post_hoc(P, B0, Mv, RS, tab, REFS):
    """Declared in the raw README; gates nothing."""
    allnames = tuple(p["name"] for p in P)
    nonx = tuple(n for n in allnames if n not in NAMES_X)
    print("\n== POST HOC (gates nothing): the speed that would close the miss at X1 to X3 under REF, fifteen (+(M - pred)/(r_th c)), % of |rdot_th|")
    for eps in (1e-3,) + tuple(NEW):
        sc = tab[(eps, "15", "REF")]
        out = []
        for nm in NAMES_X:
            x = RS[eps]["REF"][nm]
            need = sc["res"][HELD.index(nm)] / (x[1] * sc["co"][2])
            out.append(f"{nm} {need:+.2e} ({need / abs(x[2]) * 100:+.1f} %)")
        print(f"    {elab(eps):7s} " + "; ".join(out))
    print("\n== POST HOC: the fine grid 1e-4 x 10^(k/8) (k = 0..8) and 1e-3 to 1e-2 of #323: the largest |M - predicted| of N, X, Y per reading and fit set")
    fine = {}
    epsf = sorted(set(FINE) | set(NEW) | set(CTRL) | set(S.GRID_FINE) | set(S.GRID_EXT))
    print("    eps        | " + " | ".join(f"{fk} {k:6s} N         X         Y        " for fk in FITS for k in ("REF", "REF-V3")))
    for eps in epsf:
        R = RS[eps] if eps in RS else S.reading_sets(P, B0, eps)[0]
        fa = fit_all(R, Mv)
        line = []
        for fk in FITS:
            for k in ("REF", "REF-V3"):
                sc = fa[(fk, k)]
                line.append("  ".join(f"{gmax(sc['res'], names):.2e}" for _, names in GROUPS))
        for key, sc in fa.items():
            fine[(eps,) + key] = sc
        print(f"    {eps:<10.4g} | " + " | ".join(line))
    print("\n== POST HOC: the form over all 24 members (and over the 23 without e12): in-sample maximum and the member of it; the fit over the 21 (20) that are not X predicts X (#343's ALL and X21 at the new eps)")
    for eps in (1e-3,) + tuple(NEW):
        for k in READ4:
            line = []
            for lab, fitn in (("ALL24", allnames), ("ALL23", tuple(n for n in allnames if n != "e12"))):
                sc = S.scan(RS[eps][k], Mv, fitn, fitn[:1])
                j = int(np.argmax(np.abs(sc["ins"])))
                line.append(f"{lab} in-sample {float(np.max(np.abs(sc['ins']))):.2e} ({fitn[j]})")
            for lab, fitn in (("X21", nonx), ("X20", tuple(n for n in nonx if n != "e12"))):
                sc = S.scan(RS[eps][k], Mv, fitn, NAMES_X)
                line.append(f"{lab}: X " + ", ".join(f"{x:+.2e}" for x in sc["res"]))
            print(f"    {elab(eps):7s} {k:7s} " + "; ".join(line))
    print("\n== POST HOC: e12's own residual under the fit over the fourteen, REF and REF-V3, against eps (the first-order mode's contamination falls as eps)")
    for eps in epsf:
        R = RS[eps] if eps in RS else S.reading_sets(P, B0, eps)[0]
        print(f"    {eps:<10.4g} " + "; ".join(f"{k} {S.scan(R[k], Mv, F14, ('e12',))['res'][0]:+.2e}" for k in ("REF", "REF-V3")))


MUTATIONS = {        # mutation -> the controls and planted checks it newly fires; computed on the development partition (proxy grid, eps >= 1e-3) before any real reading below 1e-3 (I344-mac/dev/mut)
    "dep_eps": ["B0CTRL", "B0PL", "CTRL323", "CTRLIND", "FRZ", "MONO", "PL2", "PRD_REF", "PRD_WJ"],
    "eps_swap": ["DEPX", "MONO"],
    "speed_t1": ["B0CTRL", "B0PL", "CTRL323", "CTRLIND", "PL2", "PRD_REF"],
    "wj_swap": ["CTRL323", "PRD_WJ"],
    "coef_c": ["CTRL323", "CTRLIND", "PL2", "PL4"],
    "m0_shift": ["CTRL323", "CTRLIND", "FRZ", "PL2", "PL4"],
    "no_rscale": ["CTRL323", "CTRLIND", "PL2", "PL4"],
    "drop_pt": ["CTRL323", "CTRLIND", "FRZ"],
    "e12_keep": ["CFG", "CTRLIND"],
    "v3_sign": ["CTRL323", "CTRLIND", "PL2"],
    "b0_stale": ["CTRL323", "CTRLIND", "DEPX", "MONO", "PL2"],
    "moves_never": ["PL4"],
    "rows_cut": ["DEPIN", "RUNS"],
    "b0_scale": ["B0CTRL", "CTRL323", "CTRLIND"],
}
MUTLIST = ("dep_eps", "eps_swap", "speed_t1", "wj_swap", "coef_c", "m0_shift", "no_rscale", "drop_pt", "e12_keep", "v3_sign", "b0_stale", "moves_never", "rows_cut", "b0_scale")


def main():
    global MUT, PART, NEWREAD, FITS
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
            if PART not in ("dev", "record"):
                raise SystemExit("--part=dev|record")
        if a.startswith("--baseline="):
            for ln in open(a.split("=", 1)[1]):
                if ln.startswith("[FAIL] "):
                    BASE.add(ln[7:].split(":", 1)[0])
    if MUT is not None and MUT not in MUTLIST:
        raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(MUTLIST)}")
    NEWREAD = NEW if PART == "record" else PROXY
    if MUT == "e12_keep":
        FITS = {"15": F15, "14": F15}
    S.MUT = MUT if MUT in ("dep_eps", "speed_t1", "coef_c", "m0_shift", "no_rscale", "drop_pt", "v3_sign", "b0_stale", "moves_never") else None
    sp.MUT = MUT if MUT in ("wj_swap",) else None
    print(f"settled_mass_eps_below.py {cmd} {args[1:]}: numpy {np.__version__}, mutation {MUT}, part {PART}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "analyze":
        return analyze_cmd()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
