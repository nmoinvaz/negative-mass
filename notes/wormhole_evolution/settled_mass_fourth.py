#!/usr/bin/env python3
"""A fourth departure quantity in the settled-mass refit's residual (#306). D = 4, delta = 1e-8, h = 0.005. Stored runs only; nothing is evolved.

#295 froze y = M / r_th - M_0 = a g + b g^2 + c rdot (P4, M_0 = 0.223086, plain least squares, no intercept, no weights, g = gamma_1, M the settled
mass, r_th and rdot the throat radius and speed at the departure, eps = 1e-3). #343 found that no (a, b, c) describes the 24 members of #295's
fifteen and N, X, Y within the bar 6e-5. This driver adds one column at a time to P4 and refits:

  g3   gamma_1^3             v2   rdot^2             gv   gamma_1 rdot
  rm1  r_th - 1              m0f  a free M_0 (a constant column)           td   t_dep - 13.5 (t_dep: the departure time)

over the 30 members read at eps = 1e-3: #343's 24, #342's Z1 to Z3 (route (4.0, 1.0)) and #320's T1 to T3 (route (5.0, 1.0); #320 calls them Z1 to Z3).
Readings: REF, WJ, REF-V3, WJ-V3 (#323's, imported unchanged) and PROJ (REF-V3 with e11 and e12 read with their first-order mode m1 projected out,
#341's code and #340's measurement of m1).

  S15, S24, S30   the fifteen; the 24; the 30 members, each fitted ALL (in-sample, minimax, leave-one-out) and with one route left out in turn
  SEL             the fourth column is chosen on the fifteen alone (REF, e12 out of the fit and the score): the smallest largest |M - predicted| over the four
                  routes B, delta, W, C left out in turn; fixed in the raw README before the record
  HO              the fifteen's fit with the chosen column predicts N, X, Y, Z, T (held out)
  each with e12 (the delta = 1e-12 member at B = 0.1) in the fit set and without it

    python3 settled_mass_fourth.py controls                          planted checks and plan checks that read no member
    python3 settled_mass_fourth.py analyze [--part=dev|record|dryrun] [--mutate=NAME] [--baseline=FILE] [--json=FILE]

`--part=dev` reads the fifteen and B0 only. `--part=dryrun` runs the record's code path with the fifteen duplicated under the names of the other fifteen
members (a code test; its numbers mean nothing). The record refuses to run until the raw README (criteria declared) is committed and pushed.
Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4. Status words as in AGENTS.md: every number here is numerical evidence.
"""
import itertools
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_eps_scan as es         # noqa: E402  (#323's driver: `load`, `reading_sets`; imports #314's and #296's drivers unchanged)
import settled_mass_refit24 as r24         # noqa: E402  (#343's driver: routes, parse323_rows, the planted design of the 24)
import settled_mass_projected as pj        # noqa: E402  (#341's driver: the projected reading)
e2, s3 = es.e2, es.s3
rte = s3.r                                  # settled_mass_route: load_point, read_point
M0 = s3.M0                                  # 0.223086
P4 = r24.P4                                 # #295's frozen refit (0.2296318924, 0.2834170383, 0.7657657062)
BAR = 6e-5
EPS = 1e-3
H = es.H
T0 = 13.5                                   # the td column is t_dep - T0
E12 = "e12"
RAW = os.path.join(s3.RAW_ROOT, "I306-mac")
READS = ("REF", "WJ", "REF-V3", "WJ-V3", "PROJ")
COLS = ("g3", "v2", "gv", "rm1", "m0f", "td")
GATE_COLS = ("g3", "v2", "gv", "rm1", "m0f")
MODELS = ("P4",) + COLS
ROUTES = dict(r24.ROUTES_FULL)
ROUTES["Z"] = ("Z1", "Z2", "Z3")
ROUTES["T"] = ("T1", "T2", "T3")
SETROUTES = {"S15": ("B", "delta", "W", "C"), "S24": ("B", "delta", "W", "C", "N", "X", "Y"), "S30": ("B", "delta", "W", "C", "N", "X", "Y", "Z", "T")}
HELDROUTES = ("N", "X", "Y", "Z", "T")
HELDNAMES = tuple(n for r in HELDROUTES for n in ROUTES[r])
FIFTEEN = r24.FIFTEEN
SPEC_Z = (("Z1", (0.06225, 4.0, 1.0)), ("Z2", (0.1196, 4.0, 1.0)), ("Z3", (0.1463, 4.0, 1.0)))
SPEC_T = (("T1", (0.05128, 5.0, 1.0)), ("T2", (0.09842, 5.0, 1.0)), ("T3", (0.1202, 5.0, 1.0)))
I342 = os.path.join(s3.RAW_ROOT, "I342-mac")
I320 = os.path.join(s3.RAW_ROOT, "I320-win")
SELECTED = "rm1"                             # the fourth column fixed by the development partition (dev.2.log) and declared in the raw README before the record
# plan sizes (fit set), declared literally: (set, kind, route) -> (with e12, without e12)
SIZES = {
    "S15": {("ALL", None): (15, 14), ("LO", "B"): (11, 10), ("LO", "delta"): (10, 10), ("LO", "W"): (12, 11), ("LO", "C"): (12, 11)},
    "S24": {("ALL", None): (24, 23), ("LO", "B"): (20, 19), ("LO", "delta"): (19, 19), ("LO", "W"): (21, 20), ("LO", "C"): (21, 20), ("LO", "N"): (21, 20),
            ("LO", "X"): (21, 20), ("LO", "Y"): (21, 20)},
    "S30": {("ALL", None): (30, 29), ("LO", "B"): (26, 25), ("LO", "delta"): (25, 25), ("LO", "W"): (27, 26), ("LO", "C"): (27, 26), ("LO", "N"): (27, 26),
            ("LO", "X"): (27, 26), ("LO", "Y"): (27, 26), ("LO", "Z"): (27, 26), ("LO", "T"): (27, 26)},
}
CRIT = dict(
    bar=BAR,
    ins15=1e-5, loo15=2e-5,                  # the issue's bar on the fifteen with the term fixed beforehand
    resid=1e-4, amp=2e-4, sigma=1e-5, nseed=20, frac=0.9,    # planted column: largest |term| in M, the noise, the seeds, the fraction of seeds that must select it
    visible=1e-5,                            # the planted column is visible: P4's in-sample maximum exceeds this
    bar_coef=1e-9, bar_res=1e-12, bar_off=1e-9, bar_exact=1e-12, bar_mmx=1e-9,
)
MUT = None
PART = "record"
results = []
BASE = set()
_KEEP = []


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'POST HOC, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


OUTCOME = ("BAR15_", "BAR14_", "HO_", "P30_", "PMM30_", "PLO30_", "PX21_")      # outcome checks (a result, not a control): a mutation may flip them; not declared
REC_ONLY = ("CTRL343", "CTRL342", "CTRL320", "CTRL323R", "CTRL341", "CTRL341P", "LEV342")       # controls that read the held-out routes (or e11, e12 projected): not computable in the development partition
MUTATIONS = {                    # mutation -> the controls and planted checks it newly fires on the development partition (computed in the dev sweep, I306-mac/mutations_dev)
    "m0_shift": ["CTRL323", "FRZ", "PL_EXACT", "PL_OFF", "PL_SEL", "PL_SEL_REAL"],
    "td_off": ["MMX", "PL_EXACT", "PL_OFF"],
    "col_gv": ["PL_EXACT", "PL_OFF", "PL_SEL_REAL"],
    "coef_drop": ["PL_EXACT", "PL_OFF", "PL_SEL", "PL_SEL_REAL"],
    "no_rscale": ["CTRL323", "PL_EXACT", "PL_OFF", "PL_SEL", "PL_SEL_REAL", "SEL"],
    "keep_e12": ["PLAN_PLANTED_HO", "PLAN_PLANTED_S15", "PLAN_PLANTED_S24", "PLAN_PLANTED_S30", "PLAN_S15", "PL_OFF"],
    "route_leak": ["PLAN_PLANTED_HO", "PLAN_PLANTED_S15", "PLAN_PLANTED_S24", "PLAN_PLANTED_S30", "PLAN_S15", "PL_OFF"],
    "sign_res": ["PL_OFF"],
    "max_skip": ["PL_OFF"],
    "loo_no_refit": ["CTRL323", "PL_OFF"],
    "wj_as_ref": ["CTRL323"],
    "v3_off": ["CTRL323"],
    "proj_off": [],
    "drop_e12_ctrl": ["CTRL323", "FRZ"],
    "sel_worst": ["PL_SEL", "PL_SEL_REAL", "SEL"],
    "sel_leak": ["PLAN_SEL", "PLAN_SEL_PLANTED"],
    "bar_loose": ["CFG"],
    "mmx_l2": ["MMX"],
    "lev_off": [],
    "z_as_t": [],
}
MUT_REC = {                      # mutation -> the record-only controls it is expected to fire (declared in the raw README before the record, by reasoning; the others are reported as observed)
    "proj_off": ["CTRL341P"],
    "lev_off": ["CTRL342", "LEV342"],
    "z_as_t": ["CTRL320", "CTRL342", "LEV342"],
    "sign_res": ["CTRL320", "CTRL323R", "CTRL341", "CTRL341P", "CTRL342", "CTRL343"],
}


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
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; controls and planted checks newly fired {new_core}, declared {want}{rec_txt}; "
              f"outcome checks newly fired (not declared) {len(new_out)}: {'MATCH' if ok else 'DIFFERENT'}")
        return 0 if ok else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# the model: P4 plus one column, plain least squares in y = M / r_th - M_0, residual M - predicted
# --------------------------------------------------------------------------------------------------------------------
def m0v():
    return 0.223095 if mut("m0_shift") else M0


def t0v():
    return T0 + 1.0 if mut("td_off") else T0


def cand(col, g1, rth, rdot, td):
    """The fourth column in y-space."""
    if col == "g3":
        return g1 ** 3
    if col == "v2":
        return rdot ** 2
    if col == "gv":
        return g1 ** 2 * rdot if mut("col_gv") else g1 * rdot
    if col == "rm1":
        return rth - 1.0
    if col == "m0f":
        return np.ones_like(g1)
    if col == "td":
        return td - t0v()
    raise ValueError(col)


def truth_col(col, g1, rth, rdot, td):
    """The same columns spelled again (the planted truth and the independent implementation use this one, never mutated)."""
    return {"g3": g1 * g1 * g1, "v2": rdot * rdot, "gv": g1 * rdot, "rm1": rth - 1.0, "m0f": 1.0 + 0.0 * g1, "td": td - 13.5}[col]


def design(R, names, col):
    a = np.array([R[n] for n in names], float)
    g1, rth, rdot, td = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
    cs = [g1, g1 ** 2, rdot]
    if col != "P4":
        cs.append(cand(col, g1, rth, rdot, td))
    return np.stack(cs, axis=1), rth


def solve(X, y):
    s = np.linalg.norm(X, axis=0)
    return np.linalg.lstsq(X / s, y, rcond=None)[0] / s


def pred_of(X, rth, co):
    c = np.array(co, float)
    if mut("coef_drop") and len(c) == 4:
        c[3] = 0.0
    scale = np.ones_like(rth) if mut("no_rscale") else rth
    return scale * (m0v() + X @ c)


def amax(x):
    x = np.abs(np.asarray(x, float))
    if mut("max_skip") and len(x) > 1:
        x = x[:-1]
    return float(np.max(x)) if len(x) else 0.0


def scan_fit(R, M, col, fit, pred=(), extra=()):
    """Fit over `fit`; in-sample and leave-one-out M - predicted over `fit` (the leave-one-out refits); M - predicted over `pred` and `extra` (members outside the fit set)."""
    X, rth = design(R, fit, col)
    Mf = np.array([M[n] for n in fit], float)
    y = Mf / rth - m0v()
    co = solve(X, y)
    ins = Mf - pred_of(X, rth, co)
    if mut("loo_no_refit"):
        loo = ins.copy()
    else:
        loo = np.empty(len(fit))
        for k in range(len(fit)):
            idx = [j for j in range(len(fit)) if j != k]
            ck = solve(X[idx], y[idx])
            loo[k] = Mf[k] - float(pred_of(X[k:k + 1], rth[k:k + 1], ck)[0])
    out = {}
    for lab, names in (("pred", pred), ("extra", extra)):
        if len(names):
            Xp, rp = design(R, names, col)
            out[lab] = np.array([M[n] for n in names], float) - pred_of(Xp, rp, co)
        else:
            out[lab] = np.zeros(0)
    sgn = -1.0 if mut("sign_res") else 1.0
    s = np.linalg.norm(X, axis=0)
    Xs = X / s
    sv = np.linalg.svd(Xs, compute_uv=False)
    kk = 2 if mut("lev_off") else Xs.shape[1]
    AtAi = np.linalg.inv(Xs[:, :kk].T @ Xs[:, :kk])
    lev = {}
    for n in tuple(pred) + tuple(extra):
        a = design(R, (n,), col)[0][0] / s
        lev[n] = float(a[:kk] @ AtAi @ a[:kk])
    return dict(co=co, ins=sgn * ins, loo=sgn * loo, res=sgn * out["pred"], ext=sgn * out["extra"], fit=tuple(fit), pred=tuple(pred), extra=tuple(extra), cond=float(sv[0] / sv[-1]), lev=lev,
                norm=s)


def summary(sc):
    return dict(ins=amax(sc["ins"]), loo=amax(sc["loo"]), res=amax(sc["res"]), ext=amax(sc["ext"]))


def indep_fit(R, M, col, fit, pred, extra=()):
    """Normal equations on max-abs scaled columns (own spelling of the columns), the hat matrix and its closed-form leave-one-out error: shares no code with scan_fit."""
    def rows(names):
        return np.array([[R[n][0], R[n][0] ** 2, R[n][2]] + ([truth_col(col, R[n][0], R[n][1], R[n][2], R[n][3])] if col != "P4" else []) for n in names], float)
    X = rows(fit)
    r_ = np.array([R[n][1] for n in fit], float)
    y = np.array([M[n] for n in fit], float) / r_ - 0.223086
    s = np.max(np.abs(X), axis=0)
    Xs = X / s
    G = Xs.T @ Xs
    cs = np.linalg.solve(G, Xs.T @ y)
    Hm = Xs @ np.linalg.solve(G, Xs.T)
    e = y - Xs @ cs
    ins = r_ * e
    loo = r_ * e / (1.0 - np.diag(Hm))

    def resid(names):
        if not len(names):
            return np.zeros(0)
        return np.array([M[n] - R[n][1] * (0.223086 + float((rows((n,))[0] / s) @ cs)) for n in names])
    return dict(co=cs / s, ins=ins, loo=loo, res=resid(pred), ext=resid(extra))


# --------------------------------------------------------------------------------------------------------------------
# the minimax: the smallest largest |M - predicted| at any coefficients (M_0 fixed), by linear programming and by exhaustive search
# --------------------------------------------------------------------------------------------------------------------
def _mm_system(R, M, col, names):
    X, rth = design(R, names, col)
    y = np.array([M[n] for n in names], float) / rth - 0.223086
    s = np.linalg.norm(X, axis=0)
    return 1e5 * rth[:, None] * (X / s), 1e5 * rth * y, s


def minimax_lp(R, M, col, names):
    from scipy.optimize import linprog
    Aw, yw, s = _mm_system(R, M, col, names)
    k = Aw.shape[1]
    A_ub = np.vstack([np.hstack([Aw, -np.ones((len(names), 1))]), np.hstack([-Aw, -np.ones((len(names), 1))])])
    b_ub = np.concatenate([yw, -yw])
    res = linprog(np.eye(k + 1)[k], A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * k + [(0, None)], method="highs")
    return res.x[:k] / s, float(res.x[k]) * 1e-5


def minimax_enum(R, M, col, names):
    """At the optimum k + 1 constraints are active: solve Aw c + sigma t = yw over every set of k + 1 members and every sign pattern; the smallest feasible t."""
    Aw, yw, s = _mm_system(R, M, col, names)
    n, k = Aw.shape
    combos = np.array(list(itertools.combinations(range(n), k + 1)))
    best_t, best_c = np.inf, None
    for sg in itertools.product((1.0, -1.0), repeat=k):
        sig = np.array((1.0,) + sg)
        Mat = np.concatenate([Aw[combos], np.broadcast_to(sig[None, :, None], (len(combos), k + 1, 1))], axis=2)
        rhs = yw[combos]
        sc_ = np.max(np.abs(Mat), axis=2)
        Mat = Mat / sc_[:, :, None]
        rhs = rhs / sc_
        det = np.linalg.det(Mat)
        good = np.flatnonzero(np.abs(det) > 1e-10)
        if not len(good):
            continue
        sol = np.linalg.solve(Mat[good], rhs[good][:, :, None])[:, :, 0]
        t = np.abs(sol[:, k])
        order = np.argsort(t)
        for chunk in range(0, len(order), 20000):
            o = order[chunk:chunk + 20000]
            if t[o[0]] >= best_t:
                break
            worst = np.max(np.abs(yw[None, :] - sol[o, :k] @ Aw.T), axis=1)
            ok = np.flatnonzero(worst <= t[o] * (1 + 1e-9) + 1e-9)
            if len(ok):
                j = o[ok[0]]
                if t[j] < best_t:
                    best_t, best_c = float(t[j]), sol[j, :k].copy()
                break
    return best_c / s, best_t * 1e-5


def minimax_of(R, M, col, names):
    if mut("mmx_l2"):                                    # the least-squares in-sample maximum in place of the minimax
        sc = scan_fit(R, M, col, tuple(names))
        return sc["co"], float(np.max(np.abs(sc["ins"])))
    return minimax_lp(R, M, col, names)


# --------------------------------------------------------------------------------------------------------------------
# routes and the plan of fits
# --------------------------------------------------------------------------------------------------------------------
def routes_of(setname, part):
    rt = {k: ROUTES[k] for k in SETROUTES[setname]}
    return rt


def make_plan(setname, routes):
    """The fits of one set: ALL and LO_r for each route, with and without e12. Each: id, kind, route, variant, fit names, predicted names."""
    allnames = tuple(n for r in routes.values() for n in r)
    plan = []
    for var in ("with", "noe12"):
        drop = () if (var == "with" or mut("keep_e12")) else (E12,)
        plan.append(dict(id=f"ALL.{var}", kind="ALL", route=None, var=var, fit=tuple(n for n in allnames if n not in drop), pred=()))
        for rn, names in routes.items():
            fit = tuple(n for n in allnames if n not in names and n not in drop)
            if mut("route_leak"):
                fit = fit + (names[0],)
            plan.append(dict(id=f"LO_{rn}.{var}", kind="LO", route=rn, var=var, fit=fit, pred=tuple(names)))
    return plan, allnames


def ho_plan(routes_s15, held):
    """The held-out test: the fifteen's fit (with e12 / without) predicts the held-out members."""
    allnames = tuple(n for r in routes_s15.values() for n in r)
    out = []
    for var in ("with", "noe12"):
        drop = () if (var == "with" or mut("keep_e12")) else (E12,)
        out.append(dict(id=f"HO.{var}", kind="HO", route=None, var=var, fit=tuple(n for n in allnames if n not in drop), pred=tuple(held)))
    return out


def check_plan(setname, plan, allnames, routes, label, held=()):
    """PLAN: every fit's fit and predicted sets are disjoint and, with the dropped e12, cover the set; the predicted set of LO_r is route r; e12 is in exactly the 'with' fits that do not leave out
    its route; the fit sizes equal the declared list; the held-out fits predict the held-out members."""
    bad = []
    sizes = SIZES[setname]
    for pl in plan:
        fit, pred = set(pl["fit"]), set(pl["pred"])
        if fit & pred:
            bad.append(f"{pl['id']}: fit and pred overlap {sorted(fit & pred)}")
        if pl["kind"] == "HO":
            if pred != set(held):
                bad.append(f"{pl['id']}: held-out set {sorted(pred)}")
            continue
        dropped = {E12} if (pl["var"] == "noe12" and E12 not in pred) else set()
        if pl["kind"] == "ALL":
            if pred:
                bad.append(f"{pl['id']}: ALL has a predicted set")
        elif pred != set(routes[pl["route"]]):
            bad.append(f"{pl['id']}: predicted set {sorted(pred)} is not route {pl['route']}")
        if fit | pred | dropped != set(allnames):
            bad.append(f"{pl['id']}: fit, pred and the dropped e12 do not cover the set (missing {sorted(set(allnames) - (fit | pred | dropped))}, extra {sorted((fit | pred | dropped) - set(allnames))})")
        want_e12 = (pl["var"] == "with") and (E12 not in pred)
        if (E12 in fit) != want_e12:
            bad.append(f"{pl['id']}: e12 {'in' if E12 in fit else 'not in'} the fit set")
        sz = sizes.get((pl["kind"], pl["route"]))
        if sz is None or len(pl["fit"]) != sz[0 if pl["var"] == "with" else 1]:
            bad.append(f"{pl['id']}: fit size {len(pl['fit'])} against declared {sz}")
    ids = {pl["id"]: pl for pl in plan}
    if "LO_delta.with" in ids and set(ids["LO_delta.with"]["fit"]) != set(ids["LO_delta.noe12"]["fit"]):
        bad.append("LO_delta with and without e12 differ")
    nexp = (len([p for p in plan if p["kind"] != "HO"]) == 2 * (1 + len(routes))) if setname else True
    check(f"PLAN{label}", f"{len(plan)} fits of {setname}: fit and predicted sets disjoint and covering, each LO predicts its route, e12 in exactly the 'with' fits that do not leave out its route, fit sizes as declared, "
          f"LO_delta the same fit with and without e12", not bad and nexp, f"{bad[:3]}" if bad else f"{len(plan)} fits")


def run_plan(plan, R, M, col, members):
    """Every fit of the plan: dict id -> scan_fit. e12's own residual rides along in every fit that leaves it out."""
    out = {}
    for pl in plan:
        extra = (E12,) if (E12 in members and E12 not in pl["fit"] and E12 not in pl["pred"]) else ()
        out[pl["id"]] = scan_fit(R, M, col, pl["fit"], pl["pred"], extra)
    return out


# --------------------------------------------------------------------------------------------------------------------
# the selection rule (development partition: the fifteen alone, REF, e12 out of the fit and of the score)
# --------------------------------------------------------------------------------------------------------------------
def sel_scores(R, M, routes, log=None, models=MODELS):
    """model -> the largest |M - predicted| over the routes B, delta, W, C left out in turn (e12 neither fitted nor scored). `log` collects (route, fit, pred) of every fit."""
    allnames = tuple(n for r in routes.values() for n in r)
    out = {}
    for model in models:
        worst = 0.0
        for rn, names in routes.items():
            fit = tuple(n for n in allnames if n not in names and n != E12)
            pred = tuple(n for n in names if n != E12)
            if mut("sel_leak"):
                fit = fit + (pred[0],)
            if log is not None:
                log.append((rn, fit, pred))
            worst = max(worst, amax(scan_fit(R, M, model, fit, pred)["res"]))
        out[model] = worst
    return out


SEL_SIZES = {"B": (10, 4), "delta": (10, 4), "W": (11, 3), "C": (11, 3)}      # (fit, predicted) of the selection's fits, declared


def check_plan_sel(R, M, routes, label):
    """PLAN_SEL: each of the selection's fits (every model, the four routes) has a fit set and a predicted set that are disjoint, neither holding e12, together the fifteen without e12, the predicted set the route
    without e12, and the sizes (10, 4), (10, 4), (11, 3), (11, 3) of B, delta, W, C."""
    log = []
    sel_scores(R, M, routes, log)
    allnames = {n for r in routes.values() for n in r} - {E12}
    bad = []
    for rn, fit, pred in log:
        if set(fit) & set(pred) or E12 in fit or E12 in pred or set(fit) | set(pred) != allnames or set(pred) != set(routes[rn]) - {E12} or (len(fit), len(pred)) != SEL_SIZES[rn]:
            bad.append(f"{rn} ({len(fit)}, {len(pred)})")
    check(f"PLAN_SEL{label}", f"the selection's {len(log)} fits (seven models, B, delta, W, C left out): fit and predicted sets disjoint, e12 in neither, together the fifteen without e12, sizes as declared", not bad and len(log) == 28,
          f"{len(log)} fits; bad {bad[:3]}")


def select(sc):
    cand_ = {c: sc[c] for c in COLS}
    return (max if mut("sel_worst") else min)(cand_, key=cand_.get)


# --------------------------------------------------------------------------------------------------------------------
# planted data: the made-up design of #343 with Z, T and t_dep added
# --------------------------------------------------------------------------------------------------------------------
PLANT = dict(r24.PLANT)
PLANT.update({"Z1": (0.011990, 0.996582, -6.491e-4), "Z2": (0.047964, 0.994527, -1.178e-3), "Z3": (0.074969, 1.000871, -2.567e-4),
              "T1": (0.011969, 0.998196, -8.765e-4), "T2": (0.047826, 0.998938, -2.031e-3), "T3": (0.074911, 1.005552, -1.555e-3)})
PLANT_TD = {"B0.025": 13.40, "B0.05": 13.45, "B0.1": 13.61, "B0.125": 13.70, "e7": 15.5, "e9": 17.5, "e10": 18.5, "e11": 19.6, "e12": 21.6,
            "W1": 13.4, "W2": 13.6, "W3": 13.8, "C1": 13.4, "C2": 13.6, "C3": 13.8, "N1": 13.4, "N2": 13.6, "N3": 13.8, "X1": 13.4, "X2": 13.6, "X3": 13.8,
            "Y1": 13.5, "Y2": 13.7, "Y3": 13.9, "Z1": 13.36, "Z2": 13.63, "Z3": 13.86, "T1": 13.36, "T2": 13.61, "T3": 13.82}
PLANT_CO = r24.PLANT_CO
PLANT_OFF = dict(r24.PLANT_OFF)
PLANT_NAMES = tuple(n for r in ROUTES.values() for n in r)


def plant_R(names=None):
    return {n: tuple(PLANT[n]) + (PLANT_TD[n],) for n in (names or PLANT_NAMES)}


def plant_amp(R, col, names, resid=None):
    """The planted coefficient d of a column: P4's in-sample maximum on the noise-free planted data (d x column, P4 form otherwise exact) equals `resid` (default 1e-4, the size of the residual to explain)."""
    resid = CRIT["resid"] if resid is None else resid
    M = planted_M(R, names, col, 1.0)
    return resid / amax(scan_fit(R, M, "P4", tuple(names))["ins"])


def plant_amp_term(R, col, names, amp):
    """The coefficient at which the largest |r_th d col| equals `amp` (the first definition, kept for the PL_SEL_TERM record)."""
    big = max(abs(R[n][1] * truth_col(col, R[n][0], R[n][1], R[n][2], R[n][3])) for n in names)
    return amp / big


def planted_M(R, names, col=None, d=0.0, offsets=None, noise=None):
    """M of the planted truth: P4's form with the planted coefficients, plus d times the column, plus offsets and noise."""
    M = {}
    for n in names:
        g1, rt, v, td = R[n]
        y = PLANT_CO[0] * g1 + PLANT_CO[1] * g1 ** 2 + PLANT_CO[2] * v + (d * truth_col(col, g1, rt, v, td) if col else 0.0)
        M[n] = rt * (0.223086 + y) + (offsets or {}).get(n, 0.0) + (0.0 if noise is None else float(noise[n]))
    return M


def plant_plans():
    plans = {}
    for sname in ("S15", "S24", "S30"):
        rt = routes_of(sname, "record")
        plans[sname] = make_plan(sname, rt) + (rt,)
    return plans


def check_planted_plan():
    for sname, (plan, allnames, rt) in plant_plans().items():
        check_plan(sname, plan, allnames, rt, f"_PLANTED_{sname}")
    plan, allnames, rt = plant_plans()["S15"]
    check_plan("S15", plan + ho_plan(rt, HELDNAMES), allnames, rt, "_PLANTED_HO", HELDNAMES)


def check_pl_exact():
    """PL_EXACT: 30 planted members whose M is P4's form with the planted coefficients plus d_k times column k (d_k such that P4 leaves an in-sample maximum 1e-4), through every fit of the S30 plan with
    the model of column k (ALL, nine LO; with and without e12): the coefficients return to 1e-9 (in y-space units of the column's 2-norm) and every in-sample, leave-one-out and predicted residual is at
    most 1e-12; and with P4 only (the column's term unmodelled) the in-sample maximum exceeds 1e-5, so the planted column is visible."""
    plan, allnames, rt = plant_plans()["S30"]
    R = plant_R()
    worst_co, worst_res, vis, ds = 0.0, 0.0, [], {}
    for col in COLS:
        d = plant_amp(R, col, allnames)
        ds[col] = d
        M = planted_M(R, allnames, col, d)
        out = run_plan(plan, R, M, col, allnames)
        truth = np.concatenate([PLANT_CO, [d]])
        for sc in out.values():
            worst_co = max(worst_co, float(np.max(np.abs(sc["co"] - truth) * sc["norm"])))
            worst_res = max(worst_res, amax(sc["ins"]), amax(sc["loo"]), amax(sc["res"]), amax(sc["ext"]))
        p4 = scan_fit(R, M, "P4", allnames)
        vis.append((col, amax(p4["ins"])))
    ok = worst_co <= CRIT["bar_coef"] and worst_res <= CRIT["bar_res"] and all(v > CRIT["visible"] for _, v in vis)
    check("PL_EXACT", f"planted columns (P4 leaves 1e-4 in-sample), all {len(plan)} fits of S30 per column: coefficients return to {CRIT['bar_coef']:g}, every residual is at most {CRIT['bar_res']:g}; "
          f"P4 alone leaves an in-sample maximum above {CRIT['visible']:g}", ok,
          f"max |coefficient - planted| x 2-norm {worst_co:.1e}; max |residual| {worst_res:.1e}; P4 in-sample on the planted column: " + ", ".join(f"{c} {v:.1e}" for c, v in vis))
    print("    planted coefficients d_k: " + ", ".join(f"{c} {ds[c]:+.4e}" for c in COLS))


def check_pl_off():
    """PL_OFF: the same 30 members with planted offsets in M (X +9.0e-5, +2.13e-4, +1.98e-4; e12 +1.5e-4) and the column planted: (i) every fit of the S30 plan, each column's model, equals an independent
    implementation (normal equations on max-abs scaled columns, hat matrix) in coefficients, in-sample, leave-one-out, predicted residuals and summary maxima to 1e-9; (ii) the fits that leave out X and e12
    (LO_X without e12) return the planted offsets as residuals to 1e-12."""
    plan, allnames, rt = plant_plans()["S30"]
    R = plant_R()
    worst, worst_sum, dex = 0.0, 0.0, 0.0
    for col in COLS:
        d = plant_amp(R, col, allnames)
        M = planted_M(R, allnames, col, d, PLANT_OFF)
        out = run_plan(plan, R, M, col, allnames)
        for pl in plan:
            extra = (E12,) if (E12 not in pl["fit"] and E12 not in pl["pred"]) else ()
            ind = indep_fit(R, M, col, pl["fit"], pl["pred"], extra)
            sc = out[pl["id"]]
            dd = max(float(np.max(np.abs(sc["co"] - ind["co"]) * sc["norm"])), float(np.max(np.abs(sc["ins"] - ind["ins"]))), float(np.max(np.abs(sc["loo"] - ind["loo"]))),
                     float(np.max(np.abs(sc["res"] - ind["res"]))) if len(ind["res"]) else 0.0, float(np.max(np.abs(sc["ext"] - ind["ext"]))) if len(ind["ext"]) else 0.0)
            worst = max(worst, dd)
            sm = summary(sc)
            exp = dict(ins=float(np.max(np.abs(ind["ins"]))), loo=float(np.max(np.abs(ind["loo"]))), res=float(np.max(np.abs(ind["res"]))) if len(ind["res"]) else 0.0,
                       ext=float(np.max(np.abs(ind["ext"]))) if len(ind["ext"]) else 0.0)
            worst_sum = max(worst_sum, max(abs(sm[k] - exp[k]) for k in sm))
        sc = out["LO_X.noe12"]
        want = np.array([PLANT_OFF.get(n, 0.0) for n in sc["pred"]])
        dex = max(dex, float(np.max(np.abs(sc["res"] - want))), amax(sc["ins"]), float(np.max(np.abs(sc["ext"] - PLANT_OFF[E12]))) if len(sc["ext"]) else 1.0)
    ok = worst <= CRIT["bar_off"] and worst_sum <= CRIT["bar_off"] and dex <= CRIT["bar_exact"]
    check("PL_OFF", f"30 planted members with offsets (X +9.0e-5, +2.13e-4, +1.98e-4; e12 +1.5e-4) and each column planted: all {len(plan)} fits of S30 per column equal an independent implementation in coefficients and "
          f"in-sample, leave-one-out and predicted residuals ({CRIT['bar_off']:g}), their summary maxima agree, and the fit that leaves out X and e12 returns the planted offsets ({CRIT['bar_exact']:g})", ok,
          f"max difference {worst:.1e}; summary maxima {worst_sum:.1e}; exact {dex:.1e}")


def check_pl_sel(R=None, label="", term=False):
    """PL_SEL: the selection rule recovers a planted column. Each of the six columns is planted on the fifteen's design (P4 leaves 1e-4 in-sample, or with `term` the largest term is 2e-4 in M, recorded post
    hoc): noise-free the rule selects that column (all six), and with white noise of standard deviation 1e-5 (20 seeds) it selects it in at least 90 % of the seeds (the five columns of GATE_COLS). td is
    reported apart (PL_SEL_TD): it differs from zero materially only on the delta members, so with delta left out its coefficient is set by noise. `R` is the made-up design (default) or the real design of
    the fifteen (label _REAL)."""
    names15 = FIFTEEN
    rt15 = {k: ROUTES[k] for k in SETROUTES["S15"]}
    R = plant_R(names15) if R is None else R
    rows = {}
    for col in COLS:
        d = plant_amp_term(R, col, names15, CRIT["amp"]) if term else plant_amp(R, col, names15)
        pick0 = select(sel_scores(R, planted_M(R, names15, col, d), rt15))
        hits = 0
        for k in range(CRIT["nseed"]):
            rng = np.random.default_rng(306000 + k)
            noise = {n: CRIT["sigma"] * rng.standard_normal() for n in names15}
            hits += select(sel_scores(R, planted_M(R, names15, col, d, noise=noise), rt15)) == col
        rows[col] = (pick0, hits)
    ok = all(rows[c][0] == c for c in COLS) and all(rows[c][1] >= CRIT["frac"] * CRIT["nseed"] for c in GATE_COLS)
    amp_txt = f"largest term {CRIT['amp']:g} in M" if term else f"P4 leaves an in-sample maximum {CRIT['resid']:g}"
    what = "real" if "REAL" in label else "made-up"
    det = lambda cs: "; ".join(f"{c}: {rows[c][0]}, {rows[c][1]}/{CRIT['nseed']}" for c in cs)       # noqa: E731
    check(f"PL_SEL{label}", f"the selection rule recovers a planted column ({amp_txt}) on the fifteen's {what} design: noise-free all six; with noise {CRIT['sigma']:g} at least {CRIT['frac']:.0%} of "
          f"{CRIT['nseed']} seeds each for {', '.join(GATE_COLS)}", ok, det(GATE_COLS) + f"; td noise-free {rows['td'][0]}", ph=term)
    check(f"PL_SEL_TD{label}", f"td with noise {CRIT['sigma']:g}: seeds selecting td (reported, gates nothing: td is large only on the delta members, so with delta left out its coefficient is set by noise)", True,
          f"{rows['td'][1]}/{CRIT['nseed']}", ph=True)


def check_mmx():
    """MMX: the minimax by linear programming against the exhaustive search over (k + 1)-member active sets, on the planted 30 with offsets (P4, g3, td; the exact data have minimax 0)."""
    R = plant_R()
    names = PLANT_NAMES
    worst, rows = 0.0, []
    for col in ("P4", "g3", "td"):
        M = planted_M(R, names, None if col == "P4" else col, 0.0 if col == "P4" else plant_amp(R, col, names))
        co, t = minimax_of(R, M, col, names)
        Mo = planted_M(R, names, None if col == "P4" else col, 0.0 if col == "P4" else plant_amp(R, col, names), PLANT_OFF)
        co2, t2 = minimax_of(R, Mo, col, names)
        co3, t3 = minimax_enum(R, Mo, col, names)
        ls = scan_fit(R, Mo, col, names)
        rows.append((col, t, t2, t3, float(np.max(np.abs(ls["ins"])))))
        worst = max(worst, abs(t2 - t3))
        if not (abs(t) <= 1e-9 and t2 <= float(np.max(np.abs(ls["ins"]))) + 1e-12 and t2 > 1e-6):
            worst = max(worst, 1.0)
    check("MMX", "planted minimax: 0 for the 30 members that follow the model exactly (1e-9); with offsets the linear program and the exhaustive search agree to 1e-9 and the minimax lies between 1e-6 and "
          "the least-squares in-sample maximum (P4, g3, td)", worst <= CRIT["bar_mmx"], "; ".join(f"{c}: exact {a:.1e}, LP {b:.6e}, search {s:.6e}, LS {l:.6e}" for c, a, b, s, l in rows))


# --------------------------------------------------------------------------------------------------------------------
# the members and their readings
# --------------------------------------------------------------------------------------------------------------------
def load_members(part):
    """The members' stored runs and B0. Record: the 24, Z, T. Development: the fifteen only. Dry run: the fifteen duplicated under the names of the other fifteen."""
    P, B0 = es.load("record" if part == "record" else "dev")
    if part == "record":
        for grp, root, specs in (("Z", os.path.join(I342, "runs"), SPEC_Z), ("T", os.path.join(I320, "runs"), SPEC_T)):
            names = [n for n, _ in specs]
            if mut("z_as_t"):
                root, specs = (os.path.join(I320, "runs"), SPEC_T) if grp == "Z" else (os.path.join(I342, "runs"), SPEC_Z)
            for nm, (_, spec) in zip(names, specs):
                e = rte.load_point(root, spec, H)
                x = rte.read_point(e)
                P.append(dict(name=nm, grp=grp, e=e, M=x["M"], mem=x["mem"], sp=x["sp"]))
    if part == "dryrun":
        alias = dict(zip(HELDNAMES, FIFTEEN))
        by = {p["name"]: p for p in P}
        P = P + [dict(by[src], name=nm) for nm, src in alias.items()]
    return P, B0


def guard_names(P):
    if PART == "dev":
        bad = [p["name"] for p in P if p["name"] in HELDNAMES]
        if bad:
            raise RuntimeError(f"development partition: {bad} must not be read")


def readings(P, B0, eps, m1map):
    """reading -> name -> (gamma_1, r_th, rdot_th, t_dep); `m1map` the projected modes of e11 and e12 (record only)."""
    R, REFS, B0S = es.reading_sets(P, B0, eps)
    if mut("wj_as_ref"):
        R["WJ"], R["WJ-V3"] = dict(R["REF"]), dict(R["REF-V3"])
    if mut("v3_off"):
        R["REF-V3"], R["WJ-V3"] = dict(R["REF"]), dict(R["WJ"])
    td = {p["name"]: REFS[p["name"]]["t_dep"] for p in P}
    out = {k: {n: tuple(R[k][n]) + (td[n],) for n in R[k]} for k in ("REF", "WJ", "REF-V3", "WJ-V3")}
    pj.PART = "record" if PART == "record" else "dev"
    RP, raw = pj.proj_sets(P, B0, eps, {} if mut("proj_off") else m1map)
    out["PROJ"] = {n: tuple(RP[n]) + (raw[n]["t_dep"],) for n in RP}
    return out


def m1_modes():
    """e11's and e12's first-order mode, the mean of the two crossing pairs (#340's measurement, #341's code)."""
    T, fit = pj.M1.mac_scan(H)
    return {n: pj.m1_of_pair(n, T, fit)[1] for n in pj.M1_NAMES}


def rms_at(p, td):
    rows = p["e"]["m"]["rows"]
    return float(np.interp(td, [r["t"] for r in rows], [r["rms_m"] for r in rows]))


def fmt(x):
    return f"{x:+.2e}"


# --------------------------------------------------------------------------------------------------------------------
# controls against the printed numbers of earlier tasks
# --------------------------------------------------------------------------------------------------------------------
def within(x, pn):
    return abs(x - pn[0]) <= pn[1] + 1e-12


RES_RE = re.compile(r"([A-Za-z0-9.]+) ([+-]\d\.\d+e[+-]\d+)")


def parse343():
    """#343's refit tables (per reading): (reading, id) -> n, (a, b, c), in-sample, leave-one-out, X residuals; ids ALL.with, ALL.noe12, X21.with, X21.noe12."""
    out, cur = {}, None
    for ln in open(os.path.join(HERE, "settled_mass_refit24_output.txt")):
        m_ = re.match(r"== reading (\S+): coefficients", ln)
        if m_:
            cur = m_.group(1)
            continue
        if ln.startswith("== "):
            cur = None
        if cur:
            t = ln.split()
            if len(t) > 8 and t[0] in ("ALL.with", "ALL.noe12", "X21.with", "X21.noe12"):
                xs = [e2.pnum(v) for nm, v in RES_RE.findall(ln.split("  ", 2)[-1].split("[")[0]) if nm.startswith("X")]
                out[(cur, t[0])] = dict(n=int(t[1]), co=[e2.pnum(x) for x in t[2:5]], ins=e2.pnum(t[6]), loo=e2.pnum(t[7]), xres=xs)
            elif len(t) in (8,) and t[0] in ("ALL.with", "ALL.noe12"):
                out[(cur, t[0])] = dict(n=int(t[1]), co=[e2.pnum(x) for x in t[2:5]], ins=e2.pnum(t[6]), loo=e2.pnum(t[7]), xres=[])
    return out


def parse343_all(R4, M, plan24, tabs):
    pass


def parse341():
    """#341's leave-delta-out misses at eps = 1e-3: (unprojected, projected) -> name -> printed number."""
    out = {}
    for ln in open(os.path.join(HERE, "settled_mass_projected_output.txt")):
        for key in ("unprojected", "projected"):
            if ln.startswith(f"    eps 0.001: {key} misses"):
                out[key] = {nm: e2.pnum(v) for nm, v in RES_RE.findall(ln.split("misses")[1])}
    return out


def parse342():
    """#342's frozen-refit table at Z1 to Z3 (record log): name -> (leverage, M, predicted, M - P4)."""
    out = {}
    for ln in open(os.path.join(I342, "analyze_record.1.log")):
        t = ln.split()
        if len(t) > 6 and t[0] in ("Z1", "Z2", "Z3") and re.fullmatch(r"\d\.\d{4}", t[1]) and re.fullmatch(r"\d\.\d{6}", t[2]) and re.fullmatch(r"[+-]\d\.\d+e[+-]\d+", t[4]):
            out[t[0]] = (e2.pnum(t[1]), e2.pnum(t[2]), e2.pnum(t[3]), e2.pnum(t[4]))
    return out


def parse320():
    """#320's table at h = 0.005: name -> (gamma_1, r_th, rdot_th, M, M - P4)."""
    out = {}
    for ln in open(os.path.join(HERE, "settled_mass_route_speed_output.txt")):
        t = ln.split()
        if len(t) >= 8 and t[0] in ("Z1", "Z2", "Z3") and t[1] == "0.005":
            out["T" + t[0][1]] = (e2.pnum(t[2]), e2.pnum(t[3]), e2.pnum(t[4]), e2.pnum(t[5]), e2.pnum(t[6]))
    return out


def git_declared():
    """The record refuses to run until the raw README (criteria declared) is committed and pushed in the raw clone."""
    readme = os.path.join(RAW, "README.md")
    if not os.path.exists(readme) or "Stage 2: criteria declared" not in open(readme).read():
        return False, "README.md missing or without 'Stage 2: criteria declared'"
    g = lambda *a: subprocess.run(["git", "-C", s3.RAW_ROOT] + list(a), capture_output=True, text=True)       # noqa: E731
    if g("status", "--porcelain", "I306-mac/README.md").stdout.strip():
        return False, "I306-mac/README.md has uncommitted changes"
    if g("log", "origin/main..HEAD", "--oneline", "--", "I306-mac/README.md").stdout.strip():
        return False, "I306-mac/README.md is committed but not pushed"
    return True, "committed and pushed"


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def controls_planted():
    print("\n== planted cases (a made-up design with the real route structure: 30 members; no member is read)")
    check_planted_plan()
    R_p = plant_R(FIFTEEN)
    check_plan_sel(R_p, planted_M(R_p, FIFTEEN), {k: ROUTES[k] for k in SETROUTES["S15"]}, "_PLANTED")
    check_pl_exact()
    check_pl_off()
    check_pl_sel()
    check_pl_sel(label="_TERM", term=True)
    check_mmx()


def analyze_cmd(controls_only=False, json_out=None):
    t0 = time.time()
    full = PART in ("record", "dryrun")
    if PART == "record" and not controls_only and MUT is None:
        ok, why = git_declared()
        if not ok:
            raise SystemExit(f"the record refuses to run: {why}")
    es.PART = "dev" if PART == "dev" else "record"
    check("CFG", "M_0 = 0.223086; the frozen P4 of #295; the bar 6e-5; the nine routes have 4, 5, 3, 3, 3, 3, 3, 3, 3 members (30), the fifteen are those of #295; six candidate columns; five readings",
          abs(M0 - 0.223086) < 1e-12 and BAR == 6e-5 and len(P4) == 3 and [len(ROUTES[k]) for k in ROUTES] == [4, 5, 3, 3, 3, 3, 3, 3, 3] and len(FIFTEEN) == 15 and EPS == 1e-3 and T0 == 13.5
          and len(COLS) == 6 and len(READS) == 5 and CRIT["ins15"] == 1e-5 and CRIT["loo15"] == 2e-5, f"M_0 {M0}, P4 {tuple(float(x) for x in P4)}")
    controls_planted()
    if controls_only:
        return finish(t0)
    P, B0 = load_members(PART)
    guard_names(P)
    byname = {p["name"]: p for p in P}
    members = tuple(n for k in (SETROUTES["S30"] if full else SETROUTES["S15"]) for n in ROUTES[k])
    Mv = {p["name"]: p["M"] for p in P}
    print(f"\n== part {PART}: {len(members)} members ({'the 30' if PART == 'record' else ('the fifteen; DRY RUN: the fifteen duplicated under the names of the other fifteen' if PART == 'dryrun' else 'the fifteen; N, X, Y, Z, T are not loaded')}) "
          f"and B0, h = {H}, eps = {EPS:g}, bar {BAR:g}")
    m1map = m1_modes() if PART == "record" else {}
    if m1map:
        print("    m1 (mean of the two crossing pairs): " + ", ".join(f"{n} {v:+.5f}" for n, v in m1map.items()))
    R5 = readings([byname[n] for n in members], B0, EPS, m1map)
    sets = ("S15", "S24", "S30") if full else ("S15",)
    plans = {}
    for sname in sets:
        rt = routes_of(sname, PART)
        plan, allnames = make_plan(sname, rt)
        plans[sname] = (plan, allnames, rt)
        check_plan(sname, plan, allnames, rt, f"_{sname}")
    held = tuple(n for n in HELDNAMES if n in members)
    hop = ho_plan(plans["S15"][2], held) if full else []
    if full:
        check_plan("S15", plans["S15"][0] + hop, plans["S15"][1], plans["S15"][2], "_HO", held)
    # ---- controls on the readings and the fifteen's fit
    fifteen_fit = tuple(n for n in FIFTEEN if not (mut("drop_e12_ctrl") and n == E12))
    sc15 = {k: scan_fit(R5[k], Mv, "P4", fifteen_fit) for k in r24.READ4}
    d_frz = float(np.max(np.abs(sc15["REF"]["co"] - P4)))
    s3co = s3.fit(*(np.array([R5["REF"][n][i] for n in FIFTEEN]) for i in (0, 1, 2)), np.array([Mv[n] for n in FIFTEEN]), "P4", m0=M0)
    check("FRZ", "the fifteen's refit at eps = 1e-3 (REF) through this code returns #295's frozen (a, b, c) and #295's own fit routine's to 1e-9", d_frz <= 1e-9 and float(np.max(np.abs(sc15["REF"]["co"] - s3co))) <= 1e-9,
          f"max {d_frz:.1e}; against s3.fit {float(np.max(np.abs(sc15['REF']['co'] - s3co))):.1e}")
    p323 = r24.parse323_rows()
    bad, nc = [], 0
    for k in r24.READ4:
        sc = sc15[k]
        pr = p323[k]
        for i, (v, pn) in enumerate(zip(sc["co"], pr["co"])):
            nc += 1
            if not within(v, pn):
                bad.append(f"{k} coef{i} {v:.7f} vs {pn[0]}")
        for key, v in (("ins", amax(sc["ins"])), ("loo", amax(sc["loo"]))):
            nc += 1
            if not within(v, pr[key]):
                bad.append(f"{k} {key} {v:.3e} vs {pr[key][0]}")
    check("CTRL323", "at eps = 1e-3 the refit over the fifteen, REF, WJ, REF-V3 and WJ-V3, through this code has #323's printed (a, b, c), in-sample maximum and leave-one-out maximum, to half a unit of the last "
          "printed digit (20 numbers)", not bad and nc == 20, f"{nc} numbers compared; differing {bad[:4]}")
    # #341: the 19 outside the delta route (the 24 minus delta) predict the delta members, REF-V3 unprojected and PROJ projected
    if PART == "record":
        p341 = parse341()
        lo_d = tuple(n for n in plans["S24"][1] if n not in ROUTES["delta"])
        for lab, rd, key, what in (("CTRL341", "REF-V3", "unprojected", "e12 unprojected"), ("CTRL341P", "PROJ", "projected", "e11 and e12 projected")):
            sc = scan_fit(R5[rd], Mv, "P4", lo_d, ROUTES["delta"])
            bad = [f"{nm} {v:+.3e} vs {p341[key][nm][0]}" for nm, v in zip(sc["pred"], sc["res"]) if not within(v, p341[key][nm])]
            check(lab, f"the 19 outside the delta route ({rd}, {what}) predict e7, e9, e10, e11, e12 as #341 printed at eps = 1e-3 (5 numbers), to half a unit of the last printed digit", not bad and len(sc["res"]) == 5,
                  f"5 numbers compared; differing {bad[:4]}")
    if full and PART == "record":
        t343 = parse343()
        bad, nc = [], 0
        for k in r24.READ4:
            for pid, fid in (("ALL.with", "ALL.with"), ("ALL.noe12", "ALL.noe12"), ("X21.with", "LO_X.with"), ("X21.noe12", "LO_X.noe12")):
                pl = {p["id"]: p for p in plans["S24"][0]}[fid]
                extra = (E12,) if (E12 not in pl["fit"] and E12 not in pl["pred"]) else ()
                sc = scan_fit(R5[k], Mv, "P4", pl["fit"], pl["pred"], extra)
                pr = t343[(k, pid)]
                nc += 5
                for i, (v, pn) in enumerate(zip(sc["co"], pr["co"])):
                    if not within(v, pn):
                        bad.append(f"{k} {pid} coef{i}")
                for key, v in (("ins", amax(sc["ins"])), ("loo", amax(sc["loo"]))):
                    if not within(v, pr[key]):
                        bad.append(f"{k} {pid} {key} {v:.3e} vs {pr[key][0]}")
                for v, pn in zip(sc["res"], pr["xres"]):
                    nc += 1
                    if not within(v, pn):
                        bad.append(f"{k} {pid} X {v:+.3e} vs {pn[0]}")
        check("CTRL343", "the 24 members' refits (ALL and X21, with and without e12; REF, WJ, REF-V3, WJ-V3) through this code have #343's printed coefficients, in-sample and leave-one-out maxima and X residuals, "
              "to half a unit of the last printed digit", not bad and nc == 4 * 4 * 5 + 4 * 2 * 3, f"{nc} numbers compared; differing {bad[:4]}")
        sc = scan_fit(R5["REF"], Mv, "P4", FIFTEEN, ROUTES["Z"] + ROUTES["T"])
        p342, p320 = parse342(), parse320()
        bad, nc = [], 0
        for nm, v in zip(sc["pred"], sc["res"]):
            if nm in p342:
                nc += 2
                if not within(v, p342[nm][3]):
                    bad.append(f"{nm} M - P4 {v:+.3e} vs {p342[nm][3][0]}")
                if not within(sc["lev"][nm], p342[nm][0]):
                    bad.append(f"{nm} leverage {sc['lev'][nm]:.4f} vs {p342[nm][0][0]}")
        check("CTRL342", "the fifteen's P4 (REF, e12 in) predicts Z1 to Z3 as #342 printed (M - P4 and the leverage; 6 numbers), to half a unit of the last printed digit", not bad and nc == 6, f"{nc} numbers compared; differing {bad[:4]}")
        bad, nc = [], 0
        for nm, v in zip(sc["pred"], sc["res"]):
            if nm in p320:
                nc += 5
                g1, rt_, rd, Mm = (R5["REF"][nm][0], R5["REF"][nm][1], R5["REF"][nm][2], Mv[nm])
                for lab, val, pn in (("g1", g1, p320[nm][0]), ("rth", rt_, p320[nm][1]), ("rdot", rd, p320[nm][2]), ("M", Mm, p320[nm][3]), ("M-P4", v, p320[nm][4])):
                    if not within(val, pn):
                        bad.append(f"{nm} {lab} {val:.6e} vs {pn[0]}")
        check("CTRL320", "T1 to T3 (REF, eps = 1e-3) have #320's printed gamma_1, r_th, rdot_th, M and M - P4 at h = 0.005 (15 numbers), to half a unit of the last printed digit", not bad and nc == 15, f"{nc} numbers compared; differing {bad[:4]}")
        bad, nc = [], 0
        for k in r24.READ4:
            sc = scan_fit(R5[k], Mv, "P4", fifteen_fit, r24.HELD_CTRL)
            for nm, v, pn in zip(r24.HELD_CTRL, sc["res"], p323[k]["res"]):
                nc += 1
                if not within(v, pn):
                    bad.append(f"{k} {nm} {v:+.3e} vs {pn[0]:+.2e}")
        check("CTRL323R", "the fifteen's refit predicts N1 to N3, X1 to X3, Y1 to Y3 as #323 printed, REF, WJ, REF-V3 and WJ-V3 (36 numbers), to half a unit of the last printed digit", not bad and nc == 36, f"{nc} numbers compared; differing {bad[:6]}")
    else:
        print("[----] CTRL341, CTRL341P, CTRL343, CTRL342, CTRL320, CTRL323R, LEV342: read members of the held-out routes (or e11, e12 projected): the record only")
    # the leverage of the held-out members is checked inside CTRL342; LEV342 repeats it with the model's own design
    if full and PART == "record":
        p342 = parse342()
        sc = scan_fit(R5["REF"], Mv, "P4", FIFTEEN, ROUTES["Z"])
        bad = [nm for nm in sc["pred"] if not within(sc["lev"][nm], p342[nm][0])]
        check("LEV342", "the leverage of Z1 to Z3 in the fifteen's P4 design equals #342's printed (0.1090, 0.5171, 0.7124)", not bad, f"differing {bad}")
    controls_real = len(results)
    check_plan_sel({n: R5["REF"][n] for n in FIFTEEN}, {n: Mv[n] for n in FIFTEEN}, plans["S15"][2], "")
    if PART in ("dev", "record"):
        R_real = {n: R5["REF"][n] for n in FIFTEEN}
        check_pl_sel(R_real, "_REAL")
    # ---- the readings
    print("\n== the members at eps = 1e-3, reference reading (gamma_1, r_th, rdot_th, t_dep, M, static fit's rms at departure)")
    for n in members:
        x = R5["REF"][n]
        print(f"    {n:7s} {x[0]:+.6f} {x[1]:.6f} {x[2]:+.4e} {x[3]:7.3f} {Mv[n]:.8f} {rms_at(byname[n], x[3]):.2e}")
    # ---- the fits: for each reading and model
    tabs = {}
    mm = {}
    for rd in READS:
        for model in MODELS:
            for sname in sets:
                plan, allnames, rt = plans[sname]
                tabs[(rd, model, sname)] = run_plan(plan + (hop if sname == "S15" else []), R5[rd], Mv, model, members)
                for var in ("with", "noe12"):
                    if sname != "S15":
                        names = tuple(tabs[(rd, model, sname)][f"ALL.{var}"]["fit"])
                        mm[(rd, model, sname, var)] = minimax_of(R5[rd], Mv, model, names)
    # selection scores (the dev partition) on the fifteen, REF
    sel_sc = sel_scores(R5["REF"], Mv, plans["S15"][2])
    chosen = select(sel_sc)
    print(f"\n== selection (REF, the fifteen; e12 neither fitted nor scored; largest |M - predicted| over B, delta, W, C left out in turn), P4 for reference")
    for model in MODELS:
        print(f"    {model:4s} {sel_sc[model]:.3e}" + ("   <- chosen" if model == chosen else ""))
    if SELECTED is None:
        print(f"    SELECTED is not yet declared in the driver; the rule gives {chosen}")
    else:
        check("SEL", f"the selection rule on the fifteen picks {SELECTED}, the column declared in the raw README", chosen == SELECTED, f"rule gives {chosen}")
    use = SELECTED if SELECTED is not None else chosen
    # ---- tables
    for rd in READS:
        print(f"\n== reading {rd}: per model, with e12 / without e12 (largest |M - predicted|; minimax: the smallest possible at any coefficients; LORO: the largest over the routes left out in turn)")
        print(f"    model var     | S15: ins     loo      sel | " + ("HO: " + " ".join(f"{r:>8s}" for r in HELDROUTES) + " | " if full else "") + "S24: ins     mmx      X21      LORO | S30: ins     mmx      loo      LORO     | d4          eff4")
        for model in MODELS:
            for var in ("with", "noe12"):
                t15 = tabs[(rd, model, "S15")]
                a15 = t15[f"ALL.{var}"]
                row = f"    {model:4s} {var:6s} | {amax(a15['ins']):.2e} {amax(a15['loo']):.2e} {sel_scores_one(R5[rd], Mv, plans['S15'][2], model):.2e} | "
                if full:
                    ho = t15[f"HO.{var}"]
                    cells = []
                    for rn in HELDROUTES:
                        idx = [j for j, n in enumerate(ho["pred"]) if n in ROUTES[rn]]
                        cells.append(f"{amax(ho['res'][idx]):8.2e}")
                    row += " ".join(cells) + " | "
                    t24 = tabs[(rd, model, "S24")]
                    lo24 = max(amax(t24[f"LO_{r}.{var}"]["res"]) for r in SETROUTES["S24"])
                    row += f"{amax(t24[f'ALL.{var}']['ins']):.2e} {mm[(rd, model, 'S24', var)][1]:.2e} {amax(t24[f'LO_X.{var}']['res']):.2e} {lo24:.2e} | "
                    t30 = tabs[(rd, model, "S30")]
                    lo30 = max(amax(t30[f"LO_{r}.{var}"]["res"]) for r in SETROUTES["S30"])
                    a30 = t30[f"ALL.{var}"]
                    d4 = a30["co"][3] if model != "P4" else float("nan")
                    eff = d4 * float(np.max(np.abs(design(R5[rd], a30["fit"], model)[0][:, 3] * design(R5[rd], a30["fit"], model)[1]))) if model != "P4" else float("nan")
                    row += f"{amax(a30['ins']):.2e} {mm[(rd, model, 'S30', var)][1]:.2e} {amax(a30['loo']):.2e} {lo30:.2e} | {d4:+.3e} {eff:+.2e}"
                print(row)
    # ---- the coefficients and the per-route residuals of REF, S30, with e12
    print("\n== REF, S30, ALL.with: coefficients and the in-sample M - predicted by member (x 1e-6), P4 and each column")
    print("    member  " + " ".join(f"{m_:>8s}" for m_ in MODELS))
    for i, n in enumerate(members):
        if "S30" in tabs.get(("REF", "P4", "S30"), {}) or True:
            pass
    if full:
        for n in members:
            cells = []
            for model in MODELS:
                a = tabs[("REF", model, "S30")]["ALL.with"]
                cells.append(f"{a['ins'][a['fit'].index(n)] * 1e6:+8.1f}")
            print(f"    {n:7s} " + " ".join(cells))
        for model in MODELS:
            a = tabs[("REF", model, "S30")]["ALL.with"]
            print(f"    {model:4s} (a, b, c{', d' if model != 'P4' else ''}) = " + ", ".join(f"{v:+.5f}" for v in a["co"]) + f"  cond {a['cond']:.1f}")
    # ---- outcome checks
    print()
    if full:
        sel_ = use
        a15 = tabs[("REF", sel_, "S15")]["ALL.with"]
        a14 = tabs[("REF", sel_, "S15")]["ALL.noe12"]
        check(f"BAR15_INS", f"the fourth column {sel_} (fixed beforehand), the fifteen with e12 (REF): in-sample maximum below 1e-5", amax(a15["ins"]) < CRIT["ins15"], f"{amax(a15['ins']):.2e} at {a15['fit'][int(np.argmax(np.abs(a15['ins'])))]}")
        check(f"BAR15_LOO", f"the fourth column {sel_}, the fifteen with e12 (REF): leave-one-out maximum below 2e-5", amax(a15["loo"]) < CRIT["loo15"], f"{amax(a15['loo']):.2e} at {a15['fit'][int(np.argmax(np.abs(a15['loo'])))]}")
        check(f"BAR14_INS", f"the fourth column {sel_}, the fourteen without e12 (REF): in-sample maximum below 1e-5", amax(a14["ins"]) < CRIT["ins15"], f"{amax(a14['ins']):.2e} at {a14['fit'][int(np.argmax(np.abs(a14['ins'])))]}")
        check(f"BAR14_LOO", f"the fourth column {sel_}, the fourteen without e12 (REF): leave-one-out maximum below 2e-5", amax(a14["loo"]) < CRIT["loo15"], f"{amax(a14['loo']):.2e} at {a14['fit'][int(np.argmax(np.abs(a14['loo'])))]}")
        ho = tabs[("REF", sel_, "S15")]["HO.with"]
        for rn in HELDROUTES:
            idx = [j for j, n in enumerate(ho["pred"]) if n in ROUTES[rn]]
            check(f"HO_{rn}", f"the fifteen's fit with {sel_} (REF, e12 in) predicts route {rn} within 6e-5", amax(ho["res"][idx]) <= BAR, "M - pred " + ", ".join(f"{ho['pred'][j]} {fmt(ho['res'][j])}" for j in idx))
        for model in MODELS:
            for var in ("with", "noe12"):
                t30 = tabs[("REF", model, "S30")]
                t24 = tabs[("REF", model, "S24")]
                check(f"P30_{model}_{var}", f"{model}, {var} e12 (REF): the refit over the {len(t30[f'ALL.{var}']['fit'])} members describes them all within 6e-5 (in-sample maximum)", amax(t30[f"ALL.{var}"]["ins"]) <= BAR,
                      f"{amax(t30[f'ALL.{var}']['ins']):.2e}")
                check(f"PMM30_{model}_{var}", f"{model}, {var} e12 (REF): the minimax over the {len(t30[f'ALL.{var}']['fit'])} members is within 6e-5", mm[("REF", model, "S30", var)][1] <= BAR, f"{mm[('REF', model, 'S30', var)][1]:.2e}")
                lo = {r: amax(t30[f"LO_{r}.{var}"]["res"]) for r in SETROUTES["S30"]}
                check(f"PLO30_{model}_{var}", f"{model}, {var} e12 (REF): each of the nine routes is predicted within 6e-5 by the fit of the other 27 (route left out)", max(lo.values()) <= BAR, "; ".join(f"{r} {v:.1e}" for r, v in lo.items()))
                check(f"PX21_{model}_{var}", f"{model}, {var} e12 (REF): X1 to X3 are predicted within 6e-5 by the fit of the other 21 (the 24's)", amax(t24[f"LO_X.{var}"]["res"]) <= BAR,
                      "M - pred " + ", ".join(fmt(v) for v in t24[f"LO_X.{var}"]["res"]))
        # the minimax cross-check
        diffs = []
        for model in MODELS:
            for sname in ("S24", "S30"):
                for var in ("with", "noe12"):
                    names = tuple(tabs[("REF", model, sname)][f"ALL.{var}"]["fit"])
                    diffs.append(abs(minimax_enum(R5["REF"], Mv, model, names)[1] - mm[("REF", model, sname, var)][1]))
        check("MMX_REAL", f"the minimax over each ALL fit set of REF ({len(diffs)} sets: seven models, S24 and S30, with and without e12) by linear programming equals the exhaustive search to 1e-9", max(diffs) <= CRIT["bar_mmx"], f"max difference {max(diffs):.1e}")
        post_hoc(R5, Mv, byname, members, tabs, use)
    if json_out and full:
        dump_json(json_out, R5, Mv, members, tabs, mm, sel_sc, use)
    return finish(t0)


def sel_scores_one(R, Mv, routes, model):
    return sel_scores(R, Mv, routes, models=(model,))[model]


def post_hoc(R5, Mv, byname, members, tabs, use):
    """The static fit's rms at the departure against |rdot_th| and the columns (#305: the rms follows |rdot_th| on X); declared in the raw README; gates nothing."""
    from scipy.stats import spearmanr
    R = R5["REF"]
    rms = np.array([rms_at(byname[n], R[n][3]) for n in members])
    print("\n== POST HOC (declared in the raw README, gates nothing): Spearman rank correlation of the static fit's rms at the departure with |quantity| over the 30 members (REF) and over X, Y, Z, T")
    a = np.array([R[n] for n in members], float)
    qs = {"|rdot|": np.abs(a[:, 2]), "g1": a[:, 0], "|g3|": np.abs(a[:, 0] ** 3), "v2": a[:, 2] ** 2, "|gv|": np.abs(a[:, 0] * a[:, 2]), "|r_th-1|": np.abs(a[:, 1] - 1), "t_dep": a[:, 3]}
    for model in ("P4", use):
        ins = tabs[("REF", model, "S30")]["ALL.with"]["ins"]
        qs[f"|{model} resid|"] = np.abs(np.array(ins))
    sub = [i for i, n in enumerate(members) if n in ROUTES["X"] + ROUTES["Y"] + ROUTES["Z"] + ROUTES["T"]]
    for k, v in qs.items():
        r_all = spearmanr(rms, v).statistic
        r_sub = spearmanr(rms[sub], v[sub]).statistic
        print(f"    rms vs {k:14s}: all 30 {r_all:+.2f}; X, Y, Z, T {r_sub:+.2f}")


def dump_json(path, R5, Mv, members, tabs, mm, sel_sc, use):
    out = dict(members=list(members), routes={k: list(v) for k, v in ROUTES.items()}, selected=use, sel_scores=sel_sc, M=Mv, R={rd: {n: list(R5[rd][n]) for n in members} for rd in READS}, fits={})
    for (rd, model, sname), t in tabs.items():
        for fid, sc in t.items():
            out["fits"][f"{rd}|{model}|{sname}|{fid}"] = dict(co=sc["co"].tolist(), fit=list(sc["fit"]), ins=sc["ins"].tolist(), loo=sc["loo"].tolist(), pred=list(sc["pred"]), res=sc["res"].tolist(), ext=sc["ext"].tolist())
    with open(path, "w") as f:
        json.dump(out, f)


MUTLIST = ("m0_shift", "td_off", "col_gv", "coef_drop", "no_rscale", "keep_e12", "route_leak", "sign_res", "max_skip", "loo_no_refit", "wj_as_ref", "v3_off", "proj_off", "drop_e12_ctrl",
           "sel_worst", "sel_leak", "bar_loose", "mmx_l2", "lev_off", "z_as_t")


def main():
    global MUT, PART, BAR
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        return 2
    cmd = args[0]
    jpath = None
    for a in args[1:]:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        if a.startswith("--part="):
            PART = a.split("=", 1)[1]
            if PART not in ("dev", "record", "dryrun"):
                raise SystemExit("--part=dev|record|dryrun")
        if a.startswith("--baseline="):
            for ln in open(a.split("=", 1)[1]):
                if ln.startswith("[FAIL] "):
                    BASE.add(ln[7:].split(":", 1)[0])
        if a.startswith("--json="):
            jpath = a.split("=", 1)[1]
    if MUT is not None and MUT not in MUTLIST:
        raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(MUTLIST)}")
    if MUT == "bar_loose":
        BAR = 6e-4
    print(f"settled_mass_fourth.py {cmd} {args[1:]}: numpy {np.__version__}, mutation {MUT}, part {PART}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "controls":
        return analyze_cmd(controls_only=True)
    if cmd == "analyze":
        return analyze_cmd(json_out=jpath)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
