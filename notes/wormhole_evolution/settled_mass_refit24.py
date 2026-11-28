#!/usr/bin/env python3
"""Refit the frozen form P4 over all 24 settled-mass members and leave one route out at a time (#343). D = 4, delta = 1e-8, h = 0.005. Stored runs only; nothing is evolved.

#295 froze y = M / r_th - M_0 = a gamma_1 + b gamma_1^2 + c rdot_th (P4, M_0 = 0.223086) over the fifteen; #305 found it misses X1 to X3 at the leverage-chosen route; #314, #317, #318 and #323 excluded the
speed estimator, the member's reading, its second-order part and the departure threshold as the cause. What remains is the form outside its data. This driver reads the 24 members at eps = 1e-3 with the
readings of #323 (REF, WJ, and each with B0's reading subtracted: V3), imported unchanged from `settled_mass_eps_scan` (which imports `settled_mass_speed` and `settled_mass_eps`), and fits P4 by plain least
squares to subsets:

  ALL    all 24 members; in-sample and leave-one-out errors
  X21    the 21 members that are not X1 to X3, predicting X1 to X3
  LO_r   the members of route r left out, predicting them; r in B, delta, W, C, N, X, Y
  each with e12 (the delta = 1e-12 member at B = 0.1) in the fit set and without it (e12's own residual is always reported)

    python3 settled_mass_refit24.py controls [--part=record]
    python3 settled_mass_refit24.py analyze [--part=dev|record|dryrun] [--mutate=NAME] [--baseline=FILE] [--postfile=FILE]

`controls` runs the checks that need no refit over members of the held-out routes (CFG, FRZ, CTRL323, CTRL323R, PPRED, PL_EXACT, PL_OFF, MMX). `--part=dev` reads the fifteen and B0 only and fits the
fifteen, an eleven-point fit predicting four stand-ins (B0.05, e9, W2, C2) and the four routes of the fifteen left out in turn; the mutation effects of the raw README were computed so, before N, X, Y were refitted.
`--part=dryrun` runs the record's code path with nine of the fifteen duplicated under the names of N, X, Y (a code test; its numbers mean nothing).
Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4. Status words as in AGENTS.md: every number here is numerical evidence.
"""
import itertools
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_eps_scan as es         # noqa: E402  (#323's driver: `load`, `reading_sets`, its printed refit table; imports #314's and #296's drivers unchanged)
e2, s3 = es.e2, es.s3
M0 = s3.M0                                  # 0.223086
P4 = np.array(s3.CRIT3["P4"], float)        # #295's frozen refit
BAR = 6e-5
EPS = 1e-3
READ4 = es.READ4                            # REF, WJ, REF-V3, WJ-V3
E12 = "e12"
ROUTES_FULL = {
    "B": ("B0.025", "B0.05", "B0.1", "B0.125"),
    "delta": ("e7", "e9", "e10", "e11", "e12"),
    "W": ("W1", "W2", "W3"),
    "C": ("C1", "C2", "C3"),
    "N": ("N1", "N2", "N3"),
    "X": ("X1", "X2", "X3"),
    "Y": ("Y1", "Y2", "Y3"),
}
FIFTEEN = tuple(n for r in ("B", "delta", "W", "C") for n in ROUTES_FULL[r])
DEV_TEST = es.DEV_TEST                      # ("B0.05", "e9", "W2", "C2"): the stand-ins for X in the development partition
RAW = os.path.join(s3.RAW_ROOT, "I343-mac")
# plan sizes (fit set), declared literally: key (kind, route, variant) -> number of members in the fit set
SIZES_FULL = {("ALL", None): (24, 23), ("X21", "X"): (21, 20), ("LO", "B"): (20, 19), ("LO", "delta"): (19, 19), ("LO", "W"): (21, 20), ("LO", "C"): (21, 20), ("LO", "N"): (21, 20),
              ("LO", "X"): (21, 20), ("LO", "Y"): (21, 20)}
SIZES_DEV = {("ALL", None): (15, 14), ("X21", "S"): (11, 10), ("LO", "B"): (11, 10), ("LO", "delta"): (10, 10), ("LO", "W"): (12, 11), ("LO", "C"): (12, 11)}
CRIT = dict(
    bar=BAR,
    bar_coef=1e-9, bar_res=1e-12,            # planted exact data: coefficients and residuals
    bar_ppred=1e-12, ppred_disp=1e-4, ppred_tol=3e-5,    # #314's PPRED (its criterion, unchanged)
    bar_off=1e-9,                            # planted offsets: scan against the independent implementation (normal equations, hat matrix)
    bar_exact=1e-12,                         # planted offsets: fits whose fit set holds no offset member return the offset itself
    bar_mmx=1e-9,                            # minimax by linear programming against the exhaustive search
)
MUT = None
PART = "record"
results = []
BASE = set()


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'POST HOC, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


OUTCOME = ("P24_", "PX21_", "PLO_")            # outcome checks (a result, not a control): a mutation may flip them; not declared
REC_ONLY = ("CTRL323R",)                         # controls that read the held-out routes' residuals: not computable in the development partition
MUTATIONS = {        # mutation -> the controls and planted checks it newly fires on the development partition (outcome checks and record-only controls apart); computed in I343-mac/dev/mut_1 before the record
    "coef_c": ["CTRL323", "PL_EXACT", "PL_OFF", "PPRED"],
    "m0_shift": ["CTRL323", "FRZ", "PL_EXACT", "PL_OFF", "PPRED"],
    "no_rscale": ["CTRL323", "PL_EXACT", "PL_OFF", "PPRED"],
    "keep_e12": ["PLAN", "PLAN_PLANTED", "PL_OFF"],
    "x_leak": ["PLAN", "PLAN_PLANTED", "PL_OFF"],
    "route_off1": ["PLAN", "PLAN_PLANTED", "PL_OFF"],
    "e12_move": ["CFG", "PLAN", "PLAN_PLANTED"],
    "sign_res": ["PL_OFF"],
    "max_skip": ["PL_OFF"],
    "wj_as_ref": ["CTRL323"],
    "v3_off": ["CTRL323"],
    "drop_e12_ctrl": ["CTRL323", "FRZ"],
    "bar_loose": ["CFG", "PPRED"],
    "mmx_l2": ["MMX", "MMX_REAL"],
    "loo_no_refit": ["CTRL323", "PL_OFF"],
}
MUT_REC = {          # mutation -> the record-only controls it is expected to fire: declared in the raw README before the record, by reasoning (CTRL323R compares the signed residuals at N, X, Y of the fifteen's plain fit)
    "coef_c": ["CTRL323R"], "m0_shift": ["CTRL323R"], "no_rscale": ["CTRL323R"], "sign_res": ["CTRL323R"], "wj_as_ref": ["CTRL323R"], "v3_off": ["CTRL323R"], "drop_e12_ctrl": ["CTRL323R"],
    "keep_e12": [], "x_leak": [], "route_off1": [], "e12_move": [], "max_skip": [], "bar_loose": [], "mmx_l2": [], "loo_no_refit": [],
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
# routes, the plan of fits
# --------------------------------------------------------------------------------------------------------------------
def routes_of(part):
    """route -> member names. Full: the seven routes. Development: B, delta, W, C (the fifteen). Mutation `e12_move` files e12 under B."""
    if part == "dev":
        rt = {k: ROUTES_FULL[k] for k in ("B", "delta", "W", "C")}
    else:
        rt = dict(ROUTES_FULL)
    if mut("e12_move"):
        rt = {k: tuple(n for n in v if n != E12) for k, v in rt.items()}
        rt["B"] = rt["B"] + (E12,)
    return rt


def make_plan(routes, xpred, xlabel):
    """The list of fits. Each: id, kind (ALL, X21 or LO), route, variant ('with' or 'noe12'), fit names, predicted names. `xpred` is X1 to X3 (record) or the stand-ins (development)."""
    allnames = tuple(n for r in routes.values() for n in r)
    plan = []
    for var in ("with", "noe12"):
        drop = () if (var == "with" or mut("keep_e12")) else (E12,)
        fit = tuple(n for n in allnames if n not in drop)
        plan.append(dict(id=f"ALL.{var}", kind="ALL", route=None, var=var, fit=fit, pred=()))
        fit = tuple(n for n in allnames if n not in xpred and n not in drop)
        if mut("x_leak"):
            fit = fit + (xpred[0],)
        plan.append(dict(id=f"X21.{var}", kind="X21", route=xlabel, var=var, fit=fit, pred=tuple(xpred)))
        for rn, names in routes.items():
            fit = tuple(n for n in allnames if n not in names and n not in drop)
            if mut("route_off1"):
                fit = fit + (names[0],)
            plan.append(dict(id=f"LO_{rn}.{var}", kind="LO", route=rn, var=var, fit=fit, pred=tuple(names)))
    return plan, allnames


def plan_for(part):
    routes = routes_of(part)
    if part == "dev":
        return make_plan(routes, DEV_TEST, "S")
    return make_plan(routes, ROUTES_FULL["X"], "X")


# --------------------------------------------------------------------------------------------------------------------
# the fit: P4, plain least squares, M_0 fixed (the frozen definition), and its prediction
# --------------------------------------------------------------------------------------------------------------------
def m0v():
    return 0.223095 if mut("m0_shift") else M0


def predict(co, g1, rth, rdot, m0=None):
    m0 = m0v() if m0 is None else m0
    c = co[2] * (0.8 if mut("coef_c") else 1.0)
    scale = np.ones_like(rth) if mut("no_rscale") else rth
    return scale * (m0 + co[0] * g1 + co[1] * g1 ** 2 + c * rdot)


def cols(R, names):
    return (np.array([R[n][0] for n in names], float), np.array([R[n][1] for n in names], float), np.array([R[n][2] for n in names], float))


def scan_fit(R, M, fit, pred, extra=()):
    """Fit over `fit`; in-sample and leave-one-out M - predicted over `fit`; M - predicted over `pred` and `extra` (members outside the fit set). R[name] = (gamma_1, r_th, rdot_th), M[name] = plateau mass."""
    g1, rth, rdot = cols(R, fit)
    Mf = np.array([M[n] for n in fit], float)
    co = s3.fit(g1, rth, rdot, Mf, "P4", m0=m0v())
    ins = Mf - predict(co, g1, rth, rdot)
    if mut("loo_no_refit"):
        loo = ins.copy()
    else:
        loo = np.empty(len(fit))
        for k in range(len(fit)):
            idx = [j for j in range(len(fit)) if j != k]
            ck = s3.fit(g1[idx], rth[idx], rdot[idx], Mf[idx], "P4", m0=m0v())
            loo[k] = Mf[k] - float(predict(ck, g1[k:k + 1], rth[k:k + 1], rdot[k:k + 1])[0])
    out = {}
    for lab, names in (("pred", pred), ("extra", extra)):
        if len(names):
            gt, rt, vt = cols(R, names)
            out[lab] = np.array([M[n] for n in names], float) - predict(co, gt, rt, vt)
        else:
            out[lab] = np.zeros(0)
    sgn = -1.0 if mut("sign_res") else 1.0
    A = s3.design(g1, rdot, "P4")
    An = A / np.linalg.norm(A, axis=0)
    sv = np.linalg.svd(An, compute_uv=False)
    AtAi = np.linalg.inv(A.T @ A)
    lev = {}
    for n in tuple(pred) + tuple(extra):
        a = s3.design(np.array([R[n][0]]), np.array([R[n][2]]), "P4")[0]
        lev[n] = float(a @ AtAi @ a)
    return dict(co=co, ins=sgn * ins, loo=sgn * loo, res=sgn * out["pred"], ext=sgn * out["extra"], fit=tuple(fit), pred=tuple(pred), extra=tuple(extra), cond=float(sv[0] / sv[-1]), lev=lev)


def amax(x):
    x = np.abs(np.asarray(x, float))
    if mut("max_skip") and len(x) > 1:
        x = x[:-1]
    return float(np.max(x)) if len(x) else 0.0


def run_plan(plan, R, M, members):
    """Every fit of the plan: dict id -> scan_fit. e12's own residual rides along in every fit that leaves it out."""
    out = {}
    for pl in plan:
        extra = (E12,) if (E12 in members and E12 not in pl["fit"] and E12 not in pl["pred"]) else ()
        out[pl["id"]] = scan_fit(R, M, pl["fit"], pl["pred"], extra)
    return out


def summary(sc):
    return dict(ins=amax(sc["ins"]), loo=amax(sc["loo"]), res=amax(sc["res"]), ext=amax(sc["ext"]))


# --------------------------------------------------------------------------------------------------------------------
# the independent implementation used by the planted checks: normal equations solved directly, the hat matrix, the closed form of the leave-one-out error
# --------------------------------------------------------------------------------------------------------------------
def indep_fit(R, M, fit, pred, extra=()):
    X = np.array([[R[n][0], R[n][0] ** 2, R[n][2]] for n in fit], float)
    r_ = np.array([R[n][1] for n in fit], float)
    y = np.array([M[n] for n in fit], float) / r_ - 0.223086
    co = np.linalg.solve(X.T @ X, X.T @ y)
    H = X @ np.linalg.solve(X.T @ X, X.T)
    e = y - X @ co
    ins = r_ * e
    loo = r_ * e / (1.0 - np.diag(H))
    res = np.array([M[n] - R[n][1] * (0.223086 + float(np.array([R[n][0], R[n][0] ** 2, R[n][2]]) @ co)) for n in pred])
    ext = np.array([M[n] - R[n][1] * (0.223086 + float(np.array([R[n][0], R[n][0] ** 2, R[n][2]]) @ co)) for n in extra])
    return dict(co=co, ins=ins, loo=loo, res=res, ext=ext)


def minimax_lp(R, M, names):
    """The coefficients minimizing the largest |M - predicted| over `names` (M_0 fixed), by linear programming: minimize t, |r_th (y - X co)| <= t."""
    from scipy.optimize import linprog
    X = np.array([[R[n][0], R[n][0] ** 2, R[n][2]] for n in names], float)
    r_ = np.array([R[n][1] for n in names], float)
    y = np.array([M[n] for n in names], float) / r_ - 0.223086
    Aw = r_[:, None] * X
    yw = r_ * y
    A_ub = np.vstack([np.hstack([Aw, -np.ones((len(names), 1))]), np.hstack([-Aw, -np.ones((len(names), 1))])])
    b_ub = np.concatenate([yw, -yw])
    res = linprog(np.array([0, 0, 0, 1.0]), A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * 3 + [(0, None)], method="highs")
    return res.x[:3], float(res.x[3])


def minimax_enum(R, M, names):
    """The same minimum by exhaustive search (shares nothing with the linear program): at the optimum four constraints are active, so solve Aw co + sigma t = yw over every set of four members and
    every sign pattern, keep the candidates that satisfy all constraints, take the smallest t."""
    X = np.array([[R[n][0], R[n][0] ** 2, R[n][2]] for n in names], float)
    r_ = np.array([R[n][1] for n in names], float)
    y = np.array([M[n] for n in names], float) / r_ - 0.223086
    Aw = r_[:, None] * X
    yw = r_ * y
    combos = np.array(list(itertools.combinations(range(len(names)), 4)))
    best_t, best_co = np.inf, None
    for sg in itertools.product((1.0, -1.0), repeat=3):
        sig = np.array((1.0,) + sg)
        Mat = np.concatenate([Aw[combos], np.broadcast_to(sig[None, :, None], (len(combos), 4, 1))], axis=2)          # (n, 4, 4)
        rhs = yw[combos]
        det = np.linalg.det(Mat)
        good = np.abs(det) > 1e-14
        sol = np.full((len(combos), 4), np.nan)
        sol[good] = np.linalg.solve(Mat[good], rhs[good][:, :, None])[:, :, 0]
        for k in np.flatnonzero(good):
            t = abs(sol[k, 3])
            if t >= best_t:
                continue
            if float(np.max(np.abs(yw - Aw @ sol[k, :3]))) <= t * (1 + 1e-9) + 1e-13:
                best_t, best_co = t, sol[k, :3].copy()
    return best_co, float(best_t)


def minimax_of(R, M, names):
    co, t = minimax_lp(R, M, names)
    if mut("mmx_l2"):                                    # the least-squares in-sample maximum in place of the minimax
        sc = scan_fit(R, M, tuple(names), ())
        return sc["co"], float(np.max(np.abs(sc["ins"])))
    return co, t


# --------------------------------------------------------------------------------------------------------------------
# planted data: a made-up design with the real route structure (24 members)
# --------------------------------------------------------------------------------------------------------------------
PLANT = {      # name: (gamma_1, r_th, rdot_th): made up within the ranges of the stored members; the X members have the larger speeds as #305's route
    "B0.025": (0.003, 0.9960, -1.0e-4), "B0.05": (0.012, 0.9990, -3.0e-4), "B0.1": (0.048, 1.0030, 6.0e-5), "B0.125": (0.075, 1.0070, 1.6e-3),
    "e7": (0.048, 1.0021, -6.0e-4), "e9": (0.048, 0.9998, 5.0e-4), "e10": (0.048, 1.0012, 8.0e-4), "e11": (0.048, 1.0040, 1.0e-3), "e12": (0.048, 0.9984, -5.0e-4),
    "W1": (0.012, 0.9995, -6.6e-4), "W2": (0.048, 1.0010, 5.0e-4), "W3": (0.075, 1.0100, -4.0e-4),
    "C1": (0.012, 0.9970, -3.0e-4), "C2": (0.048, 1.0050, 1.0e-3), "C3": (0.075, 1.0110, 3.0e-4),
    "N1": (0.012, 0.9985, -6.0e-4), "N2": (0.048, 0.9990, -1.4e-4), "N3": (0.075, 1.0090, 1.5e-3),
    "X1": (0.012, 0.9950, -1.1e-3), "X2": (0.048, 0.9960, -2.7e-3), "X3": (0.075, 1.0000, -2.4e-3),
    "Y1": (0.0394, 0.9990, -6.2e-4), "Y2": (0.0768, 0.9975, -1.2e-3), "Y3": (0.0943, 1.0010, -4.0e-4),
}
PLANT_CO = np.array([0.2296, 0.2834, 0.7658])          # the planted truth: P4's form with these coefficients (near the fifteen's refit)
PLANT_OFF = {"X1": +9.0e-5, "X2": +2.13e-4, "X3": +1.98e-4, "e12": +1.5e-4}       # planted departures from the form (the sizes of #305's miss at X, and a member off the form)


def planted_data(offsets=None, co=None, names=None):
    co = PLANT_CO if co is None else co
    R, M = {}, {}
    for n in (names or PLANT):
        g1, rt, v = PLANT[n]
        R[n] = (g1, rt, v)
        M[n] = rt * (M0 + co[0] * g1 + co[1] * g1 ** 2 + co[2] * v) + (offsets or {}).get(n, 0.0)
    return R, M


def planted_plan(part):
    """The plan on the full 24-member structure (the planted checks run the same plan in every partition), through the mutated or the unmutated route table as the code under test."""
    routes = routes_of("record")
    return make_plan(routes, ROUTES_FULL["X"], "X")


def check_pl_exact():
    """PL_EXACT: 24 planted members whose M is exactly P4's form with the planted coefficients, through every fit of the plan (ALL, X21, seven LO; with and without e12): the coefficients return to 1e-9 and
    every in-sample, leave-one-out and predicted residual is at most 1e-12."""
    plan, allnames = planted_plan(PART)
    R, M = planted_data()
    out = run_plan(plan, R, M, allnames)
    dco = max(float(np.max(np.abs(sc["co"] - PLANT_CO))) for sc in out.values())
    dres = max(max(amax(sc["ins"]), amax(sc["loo"]), amax(sc["res"]), amax(sc["ext"])) for sc in out.values())
    check("PL_EXACT", f"24 planted members following P4's form exactly: all {len(plan)} fits (ALL, X21, seven LO; with and without e12) return the planted coefficients to {CRIT['bar_coef']:g} and every in-sample, "
          f"leave-one-out and predicted residual is at most {CRIT['bar_res']:g}", dco <= CRIT["bar_coef"] and dres <= CRIT["bar_res"], f"max |coefficient - planted| {dco:.1e}; max |residual| {dres:.1e}")


def check_pl_off():
    """PL_OFF: the same 24 members with planted offsets in M (X1 to X3 +9.0e-5, +2.13e-4, +1.98e-4, and e12 +1.5e-4). (i) Every fit's coefficients, in-sample, leave-one-out and predicted residuals equal an independent
    implementation (normal equations, hat matrix) to 1e-9, and so do the summary maxima. (ii) A fit whose fit set holds no offset member (X21 and LO_X without e12) returns the offsets at X as its predicted
    residuals to 1e-12, with zero in-sample error."""
    plan, allnames = planted_plan(PART)
    R, M = planted_data(PLANT_OFF)
    out = run_plan(plan, R, M, allnames)
    worst, worst_sum = 0.0, 0.0
    for pl in plan:
        extra = (E12,) if (E12 not in pl["fit"] and E12 not in pl["pred"]) else ()
        # the independent run uses the plan's own fit and pred names, so a wrong plan is caught by PLAN and by (ii), not here
        ind = indep_fit(R, M, pl["fit"], pl["pred"], extra)
        sc = out[pl["id"]]
        d = max(float(np.max(np.abs(sc["co"] - ind["co"]))), float(np.max(np.abs(sc["ins"] - ind["ins"]))), float(np.max(np.abs(sc["loo"] - ind["loo"]))),
                float(np.max(np.abs(sc["res"] - ind["res"]))) if len(ind["res"]) else 0.0, float(np.max(np.abs(sc["ext"] - ind["ext"]))) if len(ind["ext"]) else 0.0)
        worst = max(worst, d)
        sm = summary(sc)
        exp = dict(ins=float(np.max(np.abs(ind["ins"]))), loo=float(np.max(np.abs(ind["loo"]))), res=float(np.max(np.abs(ind["res"]))) if len(ind["res"]) else 0.0,
                   ext=float(np.max(np.abs(ind["ext"]))) if len(ind["ext"]) else 0.0)
        worst_sum = max(worst_sum, max(abs(sm[k] - exp[k]) for k in sm))
    # (ii) the fits that exclude every offset member: the offsets themselves
    exact_ids = [f"X21.noe12", "LO_X.noe12"]
    dex = 0.0
    for fid in exact_ids:
        sc = out[fid]
        want = np.array([PLANT_OFF.get(n, 0.0) for n in sc["pred"]])
        dex = max(dex, float(np.max(np.abs(sc["res"] - want))), amax(sc["ins"]))
        if len(sc["ext"]):
            dex = max(dex, float(np.max(np.abs(sc["ext"] - PLANT_OFF[E12]))))
    ok = worst <= CRIT["bar_off"] and worst_sum <= CRIT["bar_off"] and dex <= CRIT["bar_exact"]
    check("PL_OFF", f"24 planted members with offsets (X +9.0e-5, +2.13e-4, +1.98e-4; e12 +1.5e-4): all {len(plan)} fits equal an independent implementation (normal equations, hat matrix) in coefficients and "
          f"in-sample, leave-one-out and predicted residuals ({CRIT['bar_off']:g}), their summary maxima agree, and the fits that leave out X and e12 return the planted offsets ({CRIT['bar_exact']:g})", ok,
          f"max difference {worst:.1e}; summary maxima {worst_sum:.1e}; exact {dex:.1e}")


def check_ppred():
    """PPRED: #314's planted data (its `check_ppred`: 15 members following P4 exactly, an X-like row, a point displaced by 1e-4) through this code's fit, prediction and leave-one-out; #314's criterion unchanged:
    coefficients return to 1e-9, the X-like row is predicted to 1e-12, with c x 0.8 it misses by more than 6e-5, and the leave-one-out error of the displaced point is within 3e-5 of 1e-4."""
    g1 = np.array([0.003, 0.012, 0.048, 0.075, 0.048, 0.048, 0.048, 0.048, 0.012, 0.048, 0.075, 0.012, 0.048, 0.075, 0.075])
    rth = np.linspace(0.99, 1.02, 15)
    rdot = np.array([-1e-4, -3e-4, 6e-5, 1.6e-3, -6e-4, 5e-4, 8e-4, 1e-3, -5e-4, -6.6e-4, 5e-4, -4e-4, -3e-4, 1e-3, 3e-4])
    co0 = P4
    M = rth * (M0 + co0[0] * g1 + co0[1] * g1 ** 2 + co0[2] * rdot)
    names = [f"q{k}" for k in range(15)]
    R = {n: (g1[k], rth[k], rdot[k]) for k, n in enumerate(names)}
    xrow = (0.048, 0.99, -2.7e-3)
    R["qx"] = xrow
    Mx = xrow[1] * (M0 + co0[0] * xrow[0] + co0[1] * xrow[0] ** 2 + co0[2] * xrow[2])
    Md = {n: float(M[k]) for k, n in enumerate(names)}
    Md["qx"] = float(Mx)
    sc = scan_fit(R, Md, tuple(names), ("qx",))
    miss = abs(float(sc["res"][0]))
    co_bad = sc["co"] * np.array([1.0, 1.0, 0.8])
    miss_bad = abs(Mx - xrow[1] * (M0 + co_bad[0] * xrow[0] + co_bad[1] * xrow[0] ** 2 + co_bad[2] * xrow[2]))      # #314's own arithmetic, no mutation involved
    Mdd = dict(Md)
    Mdd["q5"] = Mdd["q5"] + CRIT["ppred_disp"]
    sc2 = scan_fit(R, Mdd, tuple(names), ())
    loo5 = float(sc2["loo"][5])
    ok = float(np.max(np.abs(sc["co"] - co0))) <= CRIT["bar_coef"] and miss <= CRIT["bar_ppred"] and miss_bad > BAR and abs(abs(loo5) - CRIT["ppred_disp"]) <= CRIT["ppred_tol"]
    check("PPRED", "#314's planted data (15 members following P4 exactly, an X-like row, a point displaced by 1e-4) through this code: coefficients return to 1e-9, the X-like row is predicted to 1e-12, "
          "with c x 0.8 it misses by more than 6e-5, the leave-one-out error of the displaced point is within 3e-5 of 1e-4", ok,
          f"coefficients {float(np.max(np.abs(sc['co'] - co0))):.1e}; planted miss {miss:.1e}; with c x 0.8 {miss_bad:.2e}; displaced point's LOO error {abs(loo5):.2e}")


def check_mmx():
    """MMX: the minimax (the smallest possible largest |M - predicted| over the 24, at any coefficients), by linear programming, against an exhaustive search that shares nothing with it, on the planted 24 with
    offsets (known minimax 0 for the exact data; the LP and the search agree to 1e-9 and the minimax is at most the least-squares in-sample maximum)."""
    R, M = planted_data()
    names = tuple(PLANT)
    co, t = minimax_of(R, M, names)
    Ro, Mo = planted_data(PLANT_OFF)
    co2, t2 = minimax_of(Ro, Mo, names)
    co3, t3 = minimax_enum(Ro, Mo, names)
    ls = scan_fit(Ro, Mo, names, ())
    ok = abs(t) <= 1e-9 and abs(t2 - t3) <= CRIT["bar_mmx"] and t2 <= float(np.max(np.abs(ls["ins"]))) + 1e-12 and t2 > 1e-6
    check("MMX", "planted minimax: 0 for the 24 members following P4 exactly (1e-9); with offsets the linear program and the exhaustive search over four-member active sets agree to 1e-9, and the minimax "
          "lies between 1e-6 and the least-squares in-sample maximum", ok, f"exact data {t:.1e}; offsets: LP {t2:.6e}, search {t3:.6e}, least squares {float(np.max(np.abs(ls['ins']))):.6e}")


# --------------------------------------------------------------------------------------------------------------------
# the printed numbers of #323 (parsed at run time; compared at half a unit of the last printed digit)
# --------------------------------------------------------------------------------------------------------------------
def parse323_rows():
    """#323's refit table at eps = 0.001: reading -> dict(co=[pnum]*3, ins=pnum, loo=pnum, res=[pnum]*9 (N1 N2 N3 X1 X2 X3 Y1 Y2 Y3))."""
    out, on = {}, False
    for ln in open(es.os.path.join(HERE, "settled_mass_eps_scan_output.txt")):
        if ln.startswith("== refit over the fifteen at each eps and reading"):
            on = True
            continue
        if on and ln.startswith("    0.001"):
            parts = ln.split("|")
            a = parts[0].split()
            if len(parts) == 4 and a[1] in READ4:
                out[a[1]] = dict(co=[e2.pnum(x) for x in a[2:5]], ins=e2.pnum(a[5]), loo=e2.pnum(a[6]), res=[e2.pnum(x) for p in parts[1:] for x in p.split()])
        elif on and ln.startswith("    0.002"):
            break
    return out


def within(x, pn):
    return abs(x - pn[0]) <= pn[1] + 1e-12


# --------------------------------------------------------------------------------------------------------------------
# readings at eps = 1e-3
# --------------------------------------------------------------------------------------------------------------------
def load_members(part):
    """The members' stored runs (and B0). Record: the fifteen and N, X, Y. Development: the fifteen only. Dry run: the fifteen, with nine of them duplicated under the names of N, X, Y."""
    P, B0 = es.load("record" if part == "record" else "dev")
    if part == "dryrun":
        alias = dict(N1="B0.025", N2="B0.05", N3="B0.1", X1="B0.125", X2="e7", X3="e9", Y1="e10", Y2="e11", Y3="e12")
        by = {p["name"]: p for p in P}
        P = P + [dict(by[src], name=nm) for nm, src in alias.items()]
    return P, B0


def readings(P, B0, eps):
    R, REFS, B0S = es.reading_sets(P, B0, eps)
    if mut("wj_as_ref"):
        R["WJ"], R["WJ-V3"] = dict(R["REF"]), dict(R["REF-V3"])
    if mut("v3_off"):
        R["REF-V3"], R["WJ-V3"] = dict(R["REF"]), dict(R["WJ"])
    return R, REFS, B0S


def fmt(x):
    return f"{x:+.2e}"


# --------------------------------------------------------------------------------------------------------------------
# the plan check
# --------------------------------------------------------------------------------------------------------------------
def check_plan(plan, allnames, routes, sizes, xpred, label):
    """PLAN: every fit's fit and predicted sets are disjoint; with the left-out members and the dropped e12 they cover all members; the left-out set is the route (or X); e12 is in every fit set except the
    leave-out of its own route and the without-e12 fits; the fit sizes equal the declared list; the leave-out of delta is the same fit with and without e12."""
    bad = []
    for pl in plan:
        fit, pred = set(pl["fit"]), set(pl["pred"])
        if fit & pred:
            bad.append(f"{pl['id']}: fit and pred overlap {sorted(fit & pred)}")
        dropped = {E12} if (pl["var"] == "noe12" and E12 not in pred) else set()
        if pl["kind"] == "ALL":
            if pred:
                bad.append(f"{pl['id']}: ALL has a predicted set")
        else:
            want_pred = set(xpred) if pl["kind"] == "X21" else set(routes[pl["route"]])
            if pred != want_pred:
                bad.append(f"{pl['id']}: predicted set {sorted(pred)} is not {sorted(want_pred)}")
        if fit | pred | dropped != set(allnames):
            bad.append(f"{pl['id']}: fit, pred and the dropped e12 do not cover the members (missing {sorted(set(allnames) - (fit | pred | dropped))}, extra {sorted((fit | pred | dropped) - set(allnames))})")
        want_e12 = (pl["var"] == "with") and (E12 not in pred)
        if (E12 in fit) != want_e12:
            bad.append(f"{pl['id']}: e12 {'in' if E12 in fit else 'not in'} the fit set")
        key = (pl["kind"], pl["route"] if pl["kind"] != "ALL" else None)
        sz = sizes.get(key)
        if sz is None or len(pl["fit"]) != sz[0 if pl["var"] == "with" else 1]:
            bad.append(f"{pl['id']}: fit size {len(pl['fit'])} against declared {sz}")
    ids = {pl["id"]: pl for pl in plan}
    if "LO_delta.with" in ids and set(ids["LO_delta.with"]["fit"]) != set(ids["LO_delta.noe12"]["fit"]):
        bad.append("LO_delta with and without e12 differ")
    for v in ("with", "noe12"):
        if f"LO_X.{v}" in ids and (set(ids[f"X21.{v}"]["fit"]) != set(ids[f"LO_X.{v}"]["fit"]) or set(ids[f"X21.{v}"]["pred"]) != set(ids[f"LO_X.{v}"]["pred"])):
            bad.append(f"X21 and LO_X differ ({v})")
    check(f"PLAN{label}", f"{len(plan)} fits: fit and predicted sets disjoint and covering, X21 predicts the X role, each LO predicts its route, e12 in exactly the 'with' fits that do not leave out its route, "
          f"fit sizes as declared, LO_delta the same fit with and without e12, X21 the same fit as LO_X", not bad and len(plan) == 2 * (2 + len(routes)), f"{bad[:3]}" if bad else f"{len(plan)} fits")


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def git_declared():
    """The record refuses to run until the raw README (criteria declared) is committed and pushed in the raw clone."""
    readme = os.path.join(RAW, "README.md")
    if not os.path.exists(readme) or "Stage 2: criteria declared" not in open(readme).read():
        return False, "README.md missing or without 'Stage 2: criteria declared'"
    g = lambda *a: subprocess.run(["git", "-C", s3.RAW_ROOT] + list(a), capture_output=True, text=True)       # noqa: E731
    if g("status", "--porcelain", "I343-mac/README.md").stdout.strip():
        return False, "I343-mac/README.md has uncommitted changes"
    if g("log", "origin/main..HEAD", "--oneline", "--", "I343-mac/README.md").stdout.strip():
        return False, "I343-mac/README.md is committed but not pushed"
    return True, "committed and pushed"


def analyze_cmd(controls_only=False):
    t0 = time.time()
    full = PART in ("record", "dryrun")
    if PART == "record" and not controls_only and MUT is None:
        ok, why = git_declared()
        if not ok:
            raise SystemExit(f"the record refuses to run: {why}")
    es.PART = "dev" if PART == "dev" else "record"
    P, B0 = load_members(PART)
    byname = {p["name"]: p for p in P}
    plan, allnames = plan_for(PART)
    routes = routes_of(PART)
    xpred = ROUTES_FULL["X"] if full else DEV_TEST
    members = tuple(allnames)
    Mv = {p["name"]: p["M"] for p in P}
    print(f"== part {PART}: {len(members)} members ({'the fifteen and N, X, Y' if PART == 'record' else ('the fifteen; DRY RUN: nine of them are duplicated under the names of N, X, Y' if PART == 'dryrun' else 'the fifteen; N, X, Y are not loaded')}) "
          f"and B0, h = {es.H}, eps = {EPS:g}, bar {BAR:g}" + ("" if full else f"; stand-ins for X: {DEV_TEST}"))
    R4, REFS, B0S = readings([byname[n] for n in members], B0, EPS)
    # ---- configuration and plan
    check("CFG", "M_0 = 0.223086; the frozen P4 of #295; the bar 6e-5; the seven routes have 4, 5, 3, 3, 3, 3, 3 members (24) and the fifteen are those of #295; the readings are REF, WJ, REF-V3, WJ-V3 at eps = 1e-3",
          abs(M0 - 0.223086) < 1e-12 and BAR == 6e-5 and len(P4) == 3 and [len(ROUTES_FULL[k]) for k in ROUTES_FULL] == [4, 5, 3, 3, 3, 3, 3] and len(FIFTEEN) == 15 and EPS == 1e-3
          and tuple(READ4) == ("REF", "WJ", "REF-V3", "WJ-V3") and [len(routes[k]) for k in routes] == [len(ROUTES_FULL[k]) for k in routes],
          f"M_0 {M0}, P4 {tuple(float(x) for x in P4)}, route sizes {[len(routes[k]) for k in routes]}")
    check_plan(plan, allnames, routes, SIZES_FULL if full else SIZES_DEV, xpred, "")
    pplan, pnames = planted_plan(PART)
    check_plan(pplan, pnames, routes_of("record"), SIZES_FULL, ROUTES_FULL["X"], "_PLANTED")
    # ---- controls on the readings and the fifteen's fit (the fit set of #323)
    fifteen_fit = tuple(n for n in FIFTEEN if not (mut("drop_e12_ctrl") and n == E12))
    sc15 = {k: scan_fit(R4[k], Mv, fifteen_fit, HELD_CTRL if full else ()) for k in READ4}
    check("FRZ", "the fifteen's refit at eps = 1e-3 (REF) returns #295's frozen (a, b, c) to 1e-9", float(np.max(np.abs(sc15["REF"]["co"] - P4))) <= 1e-9, f"max {float(np.max(np.abs(sc15['REF']['co'] - P4))):.1e}")
    p323 = parse323_rows()
    bad, nc = [], 0
    for k in READ4:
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
    check("CTRL323", "at eps = 1e-3 the refit over the fifteen, REF, WJ, REF-V3 and WJ-V3, has #323's printed (a, b, c), in-sample maximum and leave-one-out maximum, to half a unit of the last printed digit "
          f"({4 * 5} numbers)", not bad and nc == 20, f"{nc} numbers compared; differing {bad[:4]}")
    if full:
        bad, nc = [], 0
        for k in READ4:
            sc = scan_fit(R4[k], Mv, fifteen_fit, HELD_CTRL)
            for nm, v, pn in zip(HELD_CTRL, sc["res"], p323[k]["res"]):
                nc += 1
                if not within(v, pn):
                    bad.append(f"{k} {nm} {v:+.3e} vs {pn[0]:+.2e}")
        check("CTRL323R", "at eps = 1e-3 the fifteen's refit predicts N1 to N3, X1 to X3, Y1 to Y3 as #323 printed, REF, WJ, REF-V3 and WJ-V3 (36 numbers), to half a unit of the last printed digit",
              not bad and nc == 36 and PART == "record", f"{nc} numbers compared; differing {bad[:6]}" + ("" if PART == "record" else "; the dry run's names are not N, X, Y"))
    else:
        print("[----] CTRL323R: the printed residuals at N, X, Y are read in the record only")
    # ---- planted
    print("\n== planted cases")
    check_ppred()
    check_pl_exact()
    check_pl_off()
    check_mmx()
    if controls_only:
        print("\n== controls only: no refit over members of the held-out routes was run")
        return finish(t0)
    # ---- the refits
    print(f"\n== the members at eps = 1e-3, reference reading (gamma_1, r_th, rdot_th, M)")
    for n in members:
        x = R4["REF"][n]
        print(f"    {n:7s} {x[0]:+.6f} {x[1]:.6f} {x[2]:+.4e} {Mv[n]:.8f}")
    tabs = {}
    for k in READ4:
        tabs[k] = run_plan(plan, R4[k], Mv, members)
    xk = "X" if full else "S"
    for k in READ4:
        print(f"\n== reading {k}: coefficients, in-sample and leave-one-out maxima, M - predicted (bar {BAR:g}); e12's own residual where it is out of the fit")
        print(f"    fit            n   a         b         c         cond  in-sample  LOO        predicted: residuals")
        for pl in plan:
            sc = tabs[k][pl["id"]]
            print(f"    {pl['id']:14s} {len(pl['fit']):2d}  {sc['co'][0]:+.5f} {sc['co'][1]:+.5f} {sc['co'][2]:+.5f} {sc['cond']:5.1f}  {amax(sc['ins']):.2e}  {amax(sc['loo']):.2e}  "
                  + ("; ".join(f"{n} {fmt(v)}" for n, v in zip(sc["pred"], sc["res"])) + (f"  [e12 {fmt(sc['ext'][0])}]" if len(sc["ext"]) else "") if sc["pred"] else
                     (f"[e12 {fmt(sc['ext'][0])}]" if len(sc["ext"]) else "")))
    print(f"\n== in-sample M - predicted of every member in the ALL fit (x 1e-6), by reading, with e12 / without e12 (e12 out of sample)")
    print("    member   " + " | ".join(f"{k:>16s}" for k in READ4))
    for i, n in enumerate(members):
        cells = []
        for k in READ4:
            a_ = tabs[k]["ALL.with"]
            b_ = tabs[k]["ALL.noe12"]
            vb = (b_["ins"][b_["fit"].index(n)] if n in b_["fit"] else b_["ext"][0])
            cells.append(f"{a_['ins'][a_['fit'].index(n)] * 1e6:+7.1f}/{vb * 1e6:+7.1f}")
        print(f"    {n:7s}  " + " | ".join(f"{c:>16s}" for c in cells))
    print(f"\n== leverage of the predicted members in their fits (a (A^T A)^-1 a^T, y-space), REF with e12")
    for pl in plan:
        if pl["var"] == "with" and pl["pred"]:
            sc = tabs["REF"][pl["id"]]
            print(f"    {pl['id']:14s} " + ", ".join(f"{n} {sc['lev'][n]:.2f}" for n in sc["pred"]))
    print(f"\n== ALL fit, in-sample: the largest |M - predicted| by route, and the leave-one-out maximum (with e12 / without e12; the route's members that are in the fit set)")
    print("    reading   variant | " + " | ".join(f"{rn:>8s}" for rn in routes) + " |      all |      LOO")
    for k in READ4:
        for var in ("with", "noe12"):
            sc = tabs[k][f"ALL.{var}"]
            cells = [amax([sc["ins"][sc["fit"].index(n)] for n in routes[rn] if n in sc["fit"]]) for rn in routes]
            print(f"    {k:7s}   {var:6s}  | " + " | ".join(f"{c:8.2e}" for c in cells) + f" | {amax(sc['ins']):.2e} | {amax(sc['loo']):.2e}")
    # ---- the minimax: the smallest possible largest |M - predicted| over a set, at any coefficients
    print(f"\n== minimax (the smallest largest |M - predicted| at any coefficients of P4's form; M_0 fixed) over the ALL fit set and over the X21 fit set, linear program and exhaustive search; "
          f"X's residual at the X21 set's minimax coefficients")
    mmx = {}
    for k in READ4:
        for var in ("with", "noe12"):
            names = tuple(tabs[k][f"ALL.{var}"]["fit"])
            co_m, t_m = minimax_of(R4[k], Mv, names)
            co_e, t_e = minimax_enum(R4[k], Mv, names)
            mmx[(k, var, "ALL")] = (co_m, t_m, t_e)
            print(f"    {k:7s} {var:6s} ALL n {len(names)}: minimax {t_m:.3e} (search {t_e:.3e}) at (a, b, c) = ({co_m[0]:+.5f}, {co_m[1]:+.5f}, {co_m[2]:+.5f}); least squares in-sample {amax(tabs[k][f'ALL.{var}']['ins']):.3e}")
            n21 = tuple(tabs[k][f"X21.{var}"]["fit"])
            co_m, t_m = minimax_of(R4[k], Mv, n21)
            co_e, t_e = minimax_enum(R4[k], Mv, n21)
            mmx[(k, var, "X21")] = (co_m, t_m, t_e)
            xp = tabs[k][f"X21.{var}"]["pred"]
            gx, rx, vx = cols(R4[k], xp)
            xres = np.array([Mv[n] for n in xp]) - predict(co_m, gx, rx, vx)
            print(f"    {k:7s} {var:6s} X21 n {len(n21)}: minimax {t_m:.3e} (search {t_e:.3e}) at (a, b, c) = ({co_m[0]:+.5f}, {co_m[1]:+.5f}, {co_m[2]:+.5f}); {', '.join(xp)} at those coefficients: "
                  + ", ".join(fmt(v) for v in xres) + f"; least squares over the set {amax(tabs[k][f'X21.{var}']['ins']):.3e}")
    check("MMX_REAL", f"the minimax over each ALL and each X21 fit set ({len(mmx)} sets) by linear programming equals the exhaustive search to 1e-9", all(abs(v[1] - v[2]) <= CRIT["bar_mmx"] for v in mmx.values()),
          f"max difference {max(abs(v[1] - v[2]) for v in mmx.values()):.1e}")
    # ---- outcome checks
    print()
    for k in READ4:
        for var in ("with", "noe12"):
            sc = tabs[k][f"ALL.{var}"]
            check(f"P24_{k}_{var}", f"{k}, {'with' if var == 'with' else 'without'} e12: the refit over the {len(sc['fit'])} members describes them all within 6e-5 (in-sample maximum)", amax(sc["ins"]) <= BAR,
                  f"in-sample max {amax(sc['ins']):.2e} at {sc['fit'][int(np.argmax(np.abs(sc['ins'])))]}")
            sc = tabs[k][f"X21.{var}"]
            check(f"PX21_{k}_{var}", f"{k}, {'with' if var == 'with' else 'without'} e12: the refit over the {len(sc['fit'])} members that are not {xk} predicts {', '.join(sc['pred'])} within 6e-5", amax(sc["res"]) <= BAR,
                  "M - pred " + ", ".join(fmt(v) for v in sc["res"]))
            for rn in routes:
                sc = tabs[k][f"LO_{rn}.{var}"]
                check(f"PLO_{rn}_{k}_{var}", f"{k}, {'with' if var == 'with' else 'without'} e12: the refit over the {len(sc['fit'])} members outside route {rn} predicts {', '.join(sc['pred'])} within 6e-5",
                      amax(sc["res"]) <= BAR, "M - pred " + ", ".join(fmt(v) for v in sc["res"]))
    # ---- the summary table
    print(f"\n== summary: largest |M - predicted| (bar {BAR:g}); in-sample over the fit set for ALL; over the predicted set otherwise")
    hdr = "reading   variant | " + " | ".join(f"{'ALL(ins)':>9s}" if i == 0 else (f"{'X21':>9s}" if i == 1 else f"{'LO_' + rn:>9s}") for i, rn in enumerate([None, None] + list(routes)))
    print("    " + hdr)
    for k in READ4:
        for var in ("with", "noe12"):
            cells = [amax(tabs[k][f"ALL.{var}"]["ins"]), amax(tabs[k][f"X21.{var}"]["res"])] + [amax(tabs[k][f"LO_{rn}.{var}"]["res"]) for rn in routes]
            print(f"    {k:7s}   {var:6s}  | " + " | ".join(f"{c:9.2e}" for c in cells))
    if full:
        try:
            post_hoc(P, B0, members, byname, Mv, plan, routes, tabs)
        except Exception as ex:
            if MUT is None:
                raise
            print(f"\n== post hoc block not computable under the mutation: {ex!r}")
    return finish(t0)


HELD_CTRL = ("N1", "N2", "N3", "X1", "X2", "X3", "Y1", "Y2", "Y3")


def post_hoc(P, B0, members, byname, Mv, plan, routes, tabs):
    """Descriptions on the 24; declared in the raw README; gate nothing: the ALL and X21 fits at the other thresholds of #323's grid, the change of the coefficients between the fifteen and the 24."""
    print("\n== POST HOC (declared in the raw README, gates nothing): the coefficients of the 24 against the fifteen's, REF with e12")
    f15 = scan_fit(readings([byname[n] for n in members], B0, EPS)[0]["REF"], Mv, FIFTEEN, ())
    for pid in ("ALL.with", "ALL.noe12", "X21.with", "X21.noe12"):
        sc = tabs["REF"][pid]
        print(f"    {pid:10s} (a, b, c) = ({sc['co'][0]:+.5f}, {sc['co'][1]:+.5f}, {sc['co'][2]:+.5f}); the fifteen's ({f15['co'][0]:+.5f}, {f15['co'][1]:+.5f}, {f15['co'][2]:+.5f}); change of c {100 * (sc['co'][2] / f15['co'][2] - 1):+.1f} %")
    print("\n== POST HOC: the ALL and X21 fits at the other thresholds of #323's grid (eps = 2e-3, 5e-3, 1e-2): in-sample maximum over the fit set and the largest |M - predicted| at X, per reading, with / without e12")
    print("    eps     reading   | ALL in-sample (with / without) | X21 at X (with / without)")
    for eps in es.GRID[1:]:
        R4, _, _ = readings([byname[n] for n in members], B0, eps)
        for k in READ4:
            row = []
            for var in ("with", "noe12"):
                drop = () if var == "with" else (E12,)
                fit = tuple(n for n in members if n not in drop)
                a_ = scan_fit(R4[k], Mv, fit, ())
                x_ = scan_fit(R4[k], Mv, tuple(n for n in members if n not in ROUTES_FULL["X"] and n not in drop), ROUTES_FULL["X"])
                row.append((amax(a_["ins"]), amax(x_["res"])))
            print(f"    {es.elab(eps):7s} {k:8s}  | {row[0][0]:.2e} / {row[1][0]:.2e}              | {row[0][1]:.2e} / {row[1][1]:.2e}")


MUTLIST = ("coef_c", "m0_shift", "no_rscale", "keep_e12", "x_leak", "route_off1", "e12_move", "sign_res", "max_skip", "wj_as_ref", "v3_off", "drop_e12_ctrl", "bar_loose", "mmx_l2", "loo_no_refit")


def main():
    global MUT, PART, BAR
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
        if a.startswith("--baseline="):
            for ln in open(a.split("=", 1)[1]):
                if ln.startswith("[FAIL] "):
                    BASE.add(ln[7:].split(":", 1)[0])
    if MUT is not None and MUT not in MUTLIST:
        raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(MUTLIST)}")
    if MUT == "bar_loose":
        BAR = 6e-4
    print(f"settled_mass_refit24.py {cmd} {args[1:]}: numpy {np.__version__}, mutation {MUT}, part {PART}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "controls":
        return analyze_cmd(controls_only=True)
    if cmd == "analyze":
        return analyze_cmd()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
