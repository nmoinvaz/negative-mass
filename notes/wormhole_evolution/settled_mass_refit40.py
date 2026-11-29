#!/usr/bin/env python3
"""Refit of #267's three-parameter relation on the stored members, leaving the corner out (#447). D = 4, family G, B = 0.1.

The relation (#267, post hoc; frozen as (0.2300, 0.272, 0.78) by #402) is  M = r_th (M_0 + a g1 + b g1^2 + c rdot_th)  with the member's state at departure (r_th, g1, rdot_th)
and M the settled plateau. Here (a, b, c) are fitted by least squares in M (the bar is in M), with M_0 fixed (the B = 0 plateau at that h) and with M_0 free, over the stored members:

    S267  #267's nine post hoc points: #266's B = 0.025, 0.05, 0.1, 0.125 (delta = 1e-8) and #267's delta = 1e-7, 1e-9, 1e-10, 1e-11, 1e-12, h = 0.005
    S387  #387's grid members t_dep = 22 .. 38 (nine), corner 1 (restart at t = 18), h = 0.005
    S400  #400's members t_dep = 36 .. 56 (11) from corner 2 (restart at t = 34), h = 0.01 and 0.005 (22)

The folds leave a corner out: LO2 fits S267 + S387 and predicts S400; LO1 fits S400 and predicts S387 (and, post hoc, S267). The inputs are the stored departure states and plateaus
(`states` for #267 and #266, member.json for #387, #400), read by `settled_mass_first_law.py`'s loader. Stored runs only; nothing is evolved.

    python3 settled_mass_refit40.py analyze --states=FILE_HS [--dev] [--out=DIR] [--mutate=NAME]

Status words as in AGENTS.md: every number is numerical evidence.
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
import settled_mass_first_law as fl   # noqa: E402  (the loader of the stored members; #401's file, which imports #41, #253, #267, #225 unchanged)

MUT = None
M0_H = fl.M0_H
FROZEN = (0.2300, 0.272, 0.78)


def mut(name):
    return MUT == name


CRIT = dict(
    bar_rms=1e-5, bar_held=2e-5,          # the issue's: refit rms <= 1e-5 and a held-out member within 2e-5
    sig_trend=3.0,                          # a residual trend against t_dep above 3 sigma
    bar_pl_rms=1e-5, noise=3e-6, bar_xsol=1e-6, bar_pl_miss=1e-6,
)

results = fl.results
check = fl.check


# --------------------------------------------------------------------------------------------------------------------
# the stored members: (set, h, label, t_dep, r_th, g1, speed, M)
# --------------------------------------------------------------------------------------------------------------------
def load_inputs(states_file, hs, dev):
    """Members as plain tuples; the plateau is the stored one (member.json plat1 / #267's reader / #266's plateau)."""
    st = json.load(open(states_file))
    out = []
    for h in hs:
        for k, q in st.items():
            if not isinstance(q, dict) or q.get("h") != h:
                continue
            if q["set"] == "267" and q["e"] in (7, 9, 10, 11, 12):
                out.append(dict(set="S267", h=h, label=f"e{q['e']}", t_dep=q["t_dep"], r_th=q["r_th"], g1=q["g1"], speed=q["speed"], M=q["plat1"]))
            elif q["set"] == "266":
                out.append(dict(set="S267", h=h, label=f"B{q['B']:g}", t_dep=q["t_dep"], r_th=q["r_th"], g1=q["g1"], speed=q["speed"], M=q["plat1"]))
        for setname, key, labels in (("S387", "387", list(fl.T387)), ("S400", "400", list(fl.T400))):
            for t in labels:
                d = fl.member_dir(key, h, t, dev)
                if not os.path.exists(d + "/member.json"):
                    continue
                m = json.load(open(d + "/member.json"))
                out.append(dict(set=setname, h=h, label=f"t{t}", t_dep=m["t_dep"], r_th=m["r_th"], g1=m["g1"], speed=m["speed"], M=m["plat1"]))
    M0 = {h: st[f"M0_h{h:g}"] for h in hs if f"M0_h{h:g}" in st}
    bad = [m for m in out if not all(np.isfinite([m["r_th"], m["g1"], m["speed"], m["M"]]))]
    if bad:
        print(f"    skipped (no departure state): " + ", ".join(f"{m['set']} {m['label']} h {m['h']:g}" for m in bad))
    return [m for m in out if m not in bad], M0


# --------------------------------------------------------------------------------------------------------------------
# the fit
# --------------------------------------------------------------------------------------------------------------------
def design(ms, M0, free):
    """Columns of M = r_th (M_0 + a g1 + b g1^2 + c rdot): [a, b, c] (M_0 fixed, subtracted from M) or [M_0, a, b, c] (free)."""
    r = np.array([m["r_th"] for m in ms])
    g1 = np.array([m["g1"] for m in ms])
    sp = np.array([m["speed"] for m in ms])
    if mut("no_speed"):
        sp = np.zeros_like(sp)
    cols = [r * g1, r * g1 ** 2, r * sp]
    if free:
        cols = [r] + cols
    A = np.stack(cols, 1)
    y = np.array([m["M"] for m in ms])
    if not free:
        y = y - r * np.array([(M0[m["h"]] + 5.7e-5 if mut("m0_swap") else M0[m["h"]]) for m in ms])
    return A, y


def fit(ms, M0, free):
    A, y = design(ms, M0, free)
    co, _, rk, sv = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ co
    n, p = A.shape
    s2 = float(res @ res) / max(n - p, 1)
    cov = s2 * np.linalg.pinv(A.T @ A)
    return dict(co=co, res=res, rms=math.sqrt(float(res @ res) / n), n=n, p=p, cond=float(sv[0] / sv[-1]), se=np.sqrt(np.diag(cov)), rank=int(rk))


def predict(f, ms, M0, free):
    A, y = design(ms, M0, free)
    return y - A @ f["co"]                      # M - M_pred, held out


def trend(ms, res):
    """The residuals against t_dep: slope and its standard error (the per-t_dep means, so the two h are not counted as independent)."""
    t = np.array([m["t_dep"] for m in ms])
    if mut("trend_perm"):
        res = res[np.random.RandomState(7).permutation(len(res))]       # residuals paired with the wrong members
    tk = np.round(t, 0)
    ut = np.unique(tk)
    tm = np.array([t[tk == u].mean() for u in ut])
    rm = np.array([res[tk == u].mean() for u in ut])
    s, se, _ = fl.ols(tm, rm)
    return s, se, len(ut)


def specs(inp, hs):
    """The member subsets: P40 is the issue's (S267 and S387 at the finer h, S400 at both); the others are declared variants (reported, they gate nothing)."""
    h5, h1 = min(hs), max(hs)               # h5: the finer h (0.005), h1: the coarser (0.01)
    sel = lambda name, h=None, drop=(): [m for m in inp if m["set"] == name and (h is None or m["h"] == h) and m["label"] not in drop]       # noqa: E731
    odd = ("t36", "t38", "t56")          # gamma_1 on 3 and 4 radii at 36, 38; the data's floor at 56 (#400's note)
    sp = {"P40": dict(S267=sel("S267", h5), S387=sel("S387", h5), S400=sel("S400")),
          "P40-": dict(S267=sel("S267", h5), S387=sel("S387", h5), S400=sel("S400", None, odd)),
          "ALL": dict(S267=sel("S267"), S387=sel("S387"), S400=sel("S400"))}
    if h1 != h5:
        sp["H" + format(h5, "g")] = dict(S267=sel("S267", h5), S387=sel("S387", h5), S400=sel("S400", h5))
        sp["H" + format(h1, "g")] = dict(S267=sel("S267", h1), S387=sel("S387", h1), S400=sel("S400", h1))
    return sp


def run_fits(spec, M0, log=print):
    """All fits and folds for one member subset. Returns {'fixed': ..., 'free': ...}."""
    S267, S387, S400 = spec["S267"], spec["S387"], spec["S400"]
    ALL = S267 + S387 + S400
    out = {}
    for free in (False, True):
        key = "free" if free else "fixed"
        full = fit(ALL, M0, free)
        r = dict(full=full, ALL=ALL)
        r["trend"] = trend(ALL, full["res"])
        r["trend_stall"] = trend(S387 + S400, full["res"][len(S267):])
        if S400 and (S267 + S387):
            f2 = fit(S267 + S387 + (S400 if mut("fold_leak") else []), M0, free)       # LO2: fit on S267 + S387, predict S400 (mutation fold_leak: S400 in the fit set)
            ho2 = S387 if mut("fold_swap") else S400                                       # mutation fold_swap: the wrong set is held out
            r["LO2"] = dict(fit=f2, held=predict(f2, ho2, M0, free), ms=ho2)
        if S400 and S387:
            f1 = fit(S400, M0, free)                           # LO1: fit on S400, predict S387 (and S267)
            ho1 = S400 if mut("fold_swap") else S387
            r["LO1"] = dict(fit=f1, held=predict(f1, ho1, M0, free), ms=ho1, held267=predict(f1, S267, M0, free) if S267 else np.array([0.0]), ms267=S267)
        out[key] = r
    return out


def pred_se(spec_fit_ms, held_ms, M0, free):
    """Standard error of the prediction of the held-out members from the fit's own covariance (leverage): sqrt(s2 a' (A'A)^-1 a), s2 from the fit's residuals."""
    A, y = design(spec_fit_ms, M0, free)
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ co
    s2 = float(res @ res) / max(len(y) - A.shape[1], 1)
    C = s2 * np.linalg.pinv(A.T @ A)
    Ah, _ = design(held_ms, M0, free)
    return np.sqrt(np.einsum("ij,jk,ik->i", Ah, C, Ah))


def report(name, spec, out, M0, log=print):
    log(f"  [{name}] S267 {len(spec['S267'])}, S387 {len(spec['S387'])}, S400 {len(spec['S400'])} members")
    for key in ("fixed", "free"):
        r = out[key]
        f = r["full"]
        names = ("M0", "a", "b", "c") if key == "free" else ("a", "b", "c")
        log(f"    M_0 {key}: n = {f['n']}, p = {f['p']}, coefficients " + ", ".join(f"{n_} = {v:+.5f} +- {e:.5f}" for n_, v, e in zip(names, f["co"], f["se"])) + f"; rms {f['rms']:.2e}, max |res| {np.max(np.abs(f['res'])):.2e}, cond {f['cond']:.1e}")
        s, se, nt = r["trend"]
        log(f"          residual against t_dep (all, per-t_dep means, {nt} t_dep): slope {s:+.2e} +- {se:.1e} per unit ({abs(s) / se:.1f} sigma)")
        s2, se2, nt2 = r["trend_stall"]
        log(f"          residual against t_dep (S387 + S400, {nt2} t_dep): slope {s2:+.2e} +- {se2:.1e} per unit ({abs(s2) / se2:.1f} sigma)")
        for nm, tr_ms, ho_ms in (("LO2", spec["S267"] + spec["S387"], spec["S400"]), ("LO1", spec["S400"], spec["S387"])):
            if nm not in r:
                continue
            ff, held = r[nm]["fit"], r[nm]["held"]
            fit_ms = tr_ms + (spec["S400"] if (nm == "LO2" and mut("fold_leak")) else [])
            se_p = pred_se(fit_ms, ho_ms, M0, key == "free")
            log(f"          {nm}: fit on {ff['n']} (rms {ff['rms']:.2e}, cond {ff['cond']:.1e}), coefficients " + ", ".join(f"{v:+.4f}" for v in ff["co"]) + f"; held out {len(held)}: max |M - M_pred| {np.max(np.abs(held)):.2e}, mean {np.mean(held):+.2e}; "
                f"predictive se of the held-out members {np.min(se_p):.1e} .. {np.max(se_p):.1e}")
        if "LO1" in r and len(spec["S267"]):
            log(f"          LO1 on S267 (post hoc): max |M - M_pred| {np.max(np.abs(r['LO1']['held267'])):.2e}")


def planted_inputs(inp, M0c, extra=None, noise=0.0, seed=3):
    """The stored members' states (r_th, g1, speed, h, set) with M replaced by the planted relation M = r_th (M_0 + a g1 + b g1^2 + c rdot) of #267's frozen coefficients, one M_0 for all h,
    plus extra(m) (an offset by set or t_dep) and Gaussian noise."""
    rng = np.random.RandomState(seed)
    out = []
    for m in inp:
        q = dict(m)
        q["M"] = m["r_th"] * (M0c + FROZEN[0] * m["g1"] + FROZEN[1] * m["g1"] ** 2 + FROZEN[2] * m["speed"]) + (extra(m) if extra else 0.0) + (noise * rng.randn() if noise else 0.0)
        out.append(q)
    return out


def planted_checks(inp, M0, hs):
    """Planted truth through the same code path (`specs`, `run_fits`): the relation itself, with noise, with an offset on one corner (the fold that holds that corner out must miss), with a drift in t_dep."""
    h5 = min(hs)
    M0c = M0[h5]
    M0p = {h: M0c for h in hs}                      # one M_0 for all h, so the fixed and the free fit have the same truth
    bar = CRIT["bar_held"]
    # PLR0: exact planted relation
    p = planted_inputs(inp, M0c)
    spec = specs(p, hs)["P40"]
    o = run_fits(spec, M0p)
    dco = max(max(np.max(np.abs(o["fixed"]["full"]["co"] - np.array(FROZEN))), np.max(np.abs(o["free"]["full"]["co"][1:] - np.array(FROZEN)))), abs(o["free"]["full"]["co"][0] - M0c))
    rms = max(o["fixed"]["full"]["rms"], o["free"]["full"]["rms"])
    held = max(float(np.max(np.abs(o[k][f]["held"]))) for k in ("fixed", "free") for f in ("LO2", "LO1"))
    print(f"    PLR0: coefficients off by {dco:.1e}, rms {rms:.1e}, held-out {held:.1e}; cond of the LO1 fit {o['fixed']['LO1']['fit']['cond']:.1e}")
    check("PLR0", "planted relation (0.2300, 0.272, 0.78) at the stored states, no noise: both fits recover the coefficients, the rms and every held-out member at rounding level",
          dco <= 1e-6 and rms <= 1e-10 and held <= 1e-6, f"coefficients {dco:.1e} (bar 1e-6), rms {rms:.1e} (1e-10), held-out {held:.1e} (1e-6)")
    # PLR1: planted relation with noise
    p = planted_inputs(inp, M0c, noise=CRIT["noise"])
    spec = specs(p, hs)["P40"]
    o = run_fits(spec, M0p)
    rms = max(o["fixed"]["full"]["rms"], o["free"]["full"]["rms"])
    z = float(np.max(np.abs(o["fixed"]["full"]["co"] - np.array(FROZEN)) / o["fixed"]["full"]["se"]))
    tz = max(abs(o[k][t][0]) / o[k][t][1] for k in ("fixed", "free") for t in ("trend", "trend_stall"))
    print(f"    PLR1: noise {CRIT['noise']:g}: rms {rms:.1e}, coefficients off by up to {z:.1f} standard errors, trend {tz:.1f} sigma at most")
    check("PLR1", f"planted relation + noise {CRIT['noise']:g}: rms <= {CRIT['bar_pl_rms']:g}, the fixed-M_0 coefficients within 5 standard errors, no trend above {CRIT['sig_trend']:g} sigma (all members or stall)",
          rms <= CRIT["bar_pl_rms"] and z <= 5.0 and tz <= CRIT["sig_trend"], f"rms {rms:.1e}, {z:.1f} standard errors, trend {tz:.1f} sigma")
    # PLR2, PLR4: an offset on one corner; the fold that holds it out must miss by the offset
    for cid, setname, fold in (("PLR2", "S400", "LO2"), ("PLR4", "S387", "LO1")):
        p = planted_inputs(inp, M0c, extra=lambda m, setname=setname: 7e-5 if m["set"] == setname else 0.0)
        o = run_fits(specs(p, hs)["P40"], M0p)
        miss = {k: float(np.max(np.abs(o[k][fold]["held"]))) for k in ("fixed", "free")}
        print(f"    {cid}: +7e-5 on {setname}: {fold} misses {miss['fixed']:.1e} (M_0 fixed), {miss['free']:.1e} (free)")
        check(cid, f"planted +7e-5 on {setname} only (the size the frozen relation missed by): {fold} misses by the planted 7e-5 within {CRIT['bar_pl_miss']:g} (a fold that fitted the corner would miss less), M_0 fixed and free",
              all(abs(v - 7e-5) <= CRIT["bar_pl_miss"] for v in miss.values()), f"{miss['fixed']:.2e} / {miss['free']:.2e}")
    # PLR3: a drift in t_dep on the stall members
    p = planted_inputs(inp, M0c, extra=lambda m: 2e-6 * (m["t_dep"] - 30.0) if m["set"] in ("S387", "S400") else 0.0)
    o = run_fits(specs(p, hs)["P40"], M0p)
    zs = {k: abs(o[k]["trend_stall"][0]) / o[k]["trend_stall"][1] for k in ("fixed", "free")}
    za = {k: abs(o[k]["trend"][0]) / o[k]["trend"][1] for k in ("fixed", "free")}
    print(f"    PLR3: drift 2e-6 per unit t_dep on S387 + S400: stall trend {zs['fixed']:.1f} / {zs['free']:.1f} sigma, all-member trend {za['fixed']:.1f} / {za['free']:.1f} sigma (reported)")
    check("PLR3", f"planted drift 2e-6 per unit t_dep on S387 + S400: the stall trend test is above {CRIT['sig_trend']:g} sigma, M_0 fixed and free (the all-member test may be absorbed by the fit, reported)",
          min(zs.values()) > CRIT["sig_trend"], f"stall {zs['fixed']:.1f} / {zs['free']:.1f} sigma; all {za['fixed']:.1f} / {za['free']:.1f} sigma")


def analyze_cmd(states_file, hs, dev, outdir):
    t0 = time.time()
    inp, M0 = load_inputs(states_file, hs, dev)
    log = print
    cnt = {s: sum(1 for m in inp if m["set"] == s) for s in ("S267", "S387", "S400")}
    log(f"{len(inp)} members: {cnt}; h = {hs}; M_0 {M0}")
    print("\n== Planted relation on the stored states")
    planted_checks(inp, M0, hs)
    sp = specs(inp, hs)
    P = sp["P40"]
    print("\n== Frozen relation (a, b, c) = (0.2300, 0.272, 0.78) on the same members (M - M_pred)")
    for nm in ("S267", "S387", "S400"):
        ms = P[nm]
        if not ms:
            continue
        A, y = design(ms, M0, False)
        res = y - A @ np.array(FROZEN)
        log(f"  {nm}: n = {len(ms)}, mean {res.mean():+.2e}, rms {math.sqrt(float(res @ res) / len(ms)):.2e}, min {res.min():+.2e}, max {res.max():+.2e}")
    print("\n== Refits (P40 first, then the declared variants: post hoc)")
    allout = {}
    for name, spec in sp.items():
        if not (spec["S400"] and spec["S387"] and spec["S267"]):
            continue
        allout[name] = run_fits(spec, M0)
        report(name, spec, allout[name], M0)
    out = allout["P40"]
    ALLm = out["fixed"]["ALL"]
    log("\n== Residuals per member of P40 (M - M_pred), M_0 fixed / free")
    for m, a_, b_ in zip(ALLm, out["fixed"]["full"]["res"], out["free"]["full"]["res"]):
        log(f"    {m['set']} {m['label']:6s} h {m['h']:<6g} t_dep {m['t_dep']:7.3f}  {a_:+.2e}  {b_:+.2e}")
    from scipy.linalg import lstsq as slstsq
    for key in ("fixed", "free"):
        A_, y_ = design(ALLm, M0, key == "free")
        co2 = slstsq(A_, y_, lapack_driver="gelsy")[0]                   # a second solver (QR with column pivoting) on the same design
        dco = float(np.max(np.abs(co2 - out[key]["full"]["co"])))
        check(f"XSOL[{key}]", "the least-squares solution equals scipy's gelsy solution on the same design matrix", dco <= CRIT["bar_xsol"], f"max coefficient difference {dco:.1e} (bar {CRIT['bar_xsol']:g})")
    for key in ("fixed", "free"):
        r = out[key]
        f = r["full"]
        check(f"RMS[{key}]", f"refit rms over all {f['n']} members <= {CRIT['bar_rms']:g}", f["rms"] <= CRIT["bar_rms"], f"rms {f['rms']:.2e}")
        held = float(np.max(np.abs(r["LO2"]["held"])))
        held1 = float(np.max(np.abs(r["LO1"]["held"])))
        check(f"HELD2[{key}]", f"LO2 (fit S267 + S387, predict S400): every held-out member within {CRIT['bar_held']:g}", held <= CRIT["bar_held"], f"max {held:.2e} over {len(r['LO2']['held'])}")
        check(f"HELD1[{key}]", f"LO1 (fit S400, predict S387): every held-out member within {CRIT['bar_held']:g}", held1 <= CRIT["bar_held"], f"max {held1:.2e} over {len(r['LO1']['held'])}")
        s, se, nt = r["trend"]
        check(f"TREND[{key}]", f"the refit's residual against t_dep (all members, per-t_dep means) has a slope above {CRIT['sig_trend']:g} sigma", abs(s) > CRIT["sig_trend"] * se, f"{s:+.2e} +- {se:.1e} ({abs(s) / se:.1f} sigma, {nt} t_dep)")
        s2, se2, nt2 = r["trend_stall"]
        check(f"TRENDS[{key}]", f"the same for the stall members (S387 + S400) alone", abs(s2) > CRIT["sig_trend"] * se2, f"{s2:+.2e} +- {se2:.1e} ({abs(s2) / se2:.1f} sigma, {nt2} t_dep)")
    ok_a = all(out[k]["full"]["rms"] <= CRIT["bar_rms"] and np.max(np.abs(out[k]["LO2"]["held"])) <= CRIT["bar_held"] and np.max(np.abs(out[k]["LO1"]["held"])) <= CRIT["bar_held"] for k in ("fixed", "free"))
    ok_b = [k for k in ("fixed", "free") if abs(out[k]["trend"][0]) > CRIT["sig_trend"] * out[k]["trend"][1] or abs(out[k]["trend_stall"][0]) > CRIT["sig_trend"] * out[k]["trend_stall"][1]]
    log(f"\nOutcome (the issue's either-or): the refit holds (rms and both folds, M_0 fixed and free) {'YES' if ok_a else 'no'}; a residual trend above {CRIT['sig_trend']:g} sigma (all members or the stall members) for: {ok_b if ok_b else 'neither fit'}")
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        json.dump(dict(members=ALLm, M0=M0, fixed=dict(co=out["fixed"]["full"]["co"].tolist(), rms=out["fixed"]["full"]["rms"], res=out["fixed"]["full"]["res"].tolist()),
                       free=dict(co=out["free"]["full"]["co"].tolist(), rms=out["free"]["full"]["rms"], res=out["free"]["full"]["res"].tolist())), open(os.path.join(outdir, "refit40.json"), "w"), indent=1)
    return fl.finish(t0)


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["analyze"])
    ap.add_argument("--states", default=None)
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--dev", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    MUT = a.mutate
    hs = tuple(float(x) for x in a.hs.split(","))
    return 1 if analyze_cmd(a.states, hs, a.dev, a.out) else 0


if __name__ == "__main__":
    sys.exit(main())
