#!/usr/bin/env python3
"""A route at leverage 0.4 to 1.0 in V3's design, predicted blind by V3 and by #343's three frozen triples (#342). D = 4, delta = 1e-8, h = 0.005.

#317 froze V3 (B = 0's second-order part subtracted at eps = 1e-2, M_0 = 0.223086, fourteen members) and #305's X1 to X3 missed it by +3.35e-5, +7.32e-5, +7.73e-5 (bar 6e-5). #343 refitted the form P4 at eps = 1e-3
over all 24 members (with and without e12). This driver

    select    applies the choice rule (raw README stage 1) to the stored h = 0.02 tunings: leverage in V3's fourteen-member design, read at eps = 1e-2 from the stored runs; no run, no predictor, no M
    freeze    writes `frozen_342.json` (V3 as #317 froze it; #343's ALL, ALL-without-e12 refits at eps = 1e-3 from #343's code; #295's fifteen; the selected route); never overwrites
    planted   #314's PPRED data and planted members that follow each frozen predictor, through the analysis's prediction function
    tag|bracket|pstar|job|member   the chain commands of settled_mass_route.py (#283) for the route's points
    analyze   reads the new route's runs (the frozen file must be committed and pushed), predicts M with the four frozen predictors, and runs #313's inherited checks

    python3 settled_mass_route6.py select [--mutate=NAME]
    python3 settled_mass_route6.py freeze
    python3 settled_mass_route6.py planted [--mutate=NAME] [--baseline=FILE]
    python3 settled_mass_route6.py analyze --raw=DIR [--part=dev|record] [--rn=DIR] [--mutate=NAME] [--baseline=FILE]

`--part=dev` runs the analysis on the stored Y route of #313 (raw `I313-mac`, read only) as a stand-in for the new route, so no member of the new route is evolved before the freeze. Everything below it is
imported unchanged: #313's `settled_mass_route5.py` (through it #305's, #295's, #283's, #266's, #267's), #317's `settled_mass_blind.py` and #343's `settled_mass_refit24.py` (through it #323's, #314's, #296's).
Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4 (n = 2), M = r/2 on the apparent horizon. Status words as in AGENTS.md: every number is numerical evidence.
"""
import glob
import hashlib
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
import settled_mass_route5 as s5            # noqa: E402  (#313's driver: the chain commands, the inherited checks)
import settled_mass_blind as bl             # noqa: E402  (#317's driver: V3's reading, offsets, prediction, GIT state)
import settled_mass_refit24 as rf           # noqa: E402  (#343's driver: the refits over the 24 members, PPRED)
s4, s3 = s5.s4, s5.s3
r, b, m, g, th, tl, sm, dn = s3.r, s3.b, s3.m, s3.g, s3.th, s3.tl, s3.sm, s3.dn
E, es = bl.E, rf.es
POINTS_Y = s5.POINTS5                       # #313's route Y (stored): the planted tests' members and the development part's stand-in; s5.POINTS5 is replaced by the new route in `analyze`

H = bl.H                                    # 0.005
H2 = r.H2                                   # (0.01, 0.005)
H_COARSE = 0.02
EPS_A, EPS_B = 1e-3, 1e-2
BAR = 6e-5
M0 = 0.223086
REF = bl.REF                                # "B0"
RAWROOT = E.RAW_ROOT
RAW = os.path.join(RAWROOT, "I342-mac")
I317 = os.path.join(RAWROOT, "I317-mac")
FROZEN = os.path.join(RAW, "frozen_342.json")
TARGETS = s5.TARGETS                        # 0.012, 0.048, 0.075
NEWNAMES = ("Z1", "Z2", "Z3")               # the new route's members
LEV_LO, LEV_HI = 0.4, 1.0                   # the issue's band, in V3's design
S_TIE = 0.01
USED = {(3.5, 0.75): "N (#295)", (4.0, 1.5): "X (#305)", (5.0, 0.7): "Y (#313)", (3.0, 1.0): "W (#283)", (4.0, 0.5): "C (#283)"}
MUT = None
PART = "record"
results = s3.results
check = s3.check
BASE = s3.BASE


def mut(name):
    return MUT == name


def sha256_of(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# --------------------------------------------------------------------------------------------------------------------
# V3's design and the leverage of a member in it
# --------------------------------------------------------------------------------------------------------------------
def v3_offsets():
    """B = 0's offsets of #317's frozen file (V3_1e-2)."""
    fz = json.load(open(os.path.join(I317, "frozen_v3.json")))
    f = fz["fits"]["V3_1e-2"]
    return fz, f, f["b0"]["dr"], f["b0"]["dv"]


def v3_design():
    """(P2, G, train): the fourteen training members and B = 0 read at eps = 1e-2 by #296's `read` (stored runs), B = 0's frozen offsets subtracted; G = (A^T A)^-1 of the design (gamma_1, gamma_1^2, rdot_th')."""
    _, f, dr, dv = v3_offsets()
    train = bl.FIT
    P2 = {n: E.read(n, EPS_B) for n in (REF,) + train}
    Pv = bl.apply_offsets(P2, dr, dv)
    A = E.design(bl.arr(Pv, train, "g1"), bl.arr(Pv, train, "rdot"), "P3")
    return Pv, np.linalg.inv(A.T @ A), train


def lev_of(G, g1, rdot):
    a = E.design(np.array([g1], float), np.array([rdot], float), "P3")[0]
    return float(a @ G @ a)


def band_ok(L):
    """LEV6's decision: every leverage at most hi and the largest at least lo (mutations lev6_hi: hi = 0.5; lev6_lo: lo = 1.0)."""
    lo = 1.0 if mut("lev6_lo") else LEV_LO
    hi = 0.5 if mut("lev6_hi") else LEV_HI
    return len(L) > 0 and max(L) <= hi and max(L) >= lo


# --------------------------------------------------------------------------------------------------------------------
# select: the rule of the raw README (stage 1), on stored data
# --------------------------------------------------------------------------------------------------------------------
def tuned_lines(path):
    return [json.loads(ln[6:]) for ln in open(path) if ln.startswith("TUNED")]


def stored_candidates():
    """{(xc, w): (folder, [TUNED dicts])} from I295-mac and I305-mac dev/logs; a later log of the same (xc, w) replaces an earlier one (order: folder, then log number)."""
    found = []
    for folder in ("I295-mac", "I305-mac"):
        for f in glob.glob(f"{RAWROOT}/{folder}/dev/logs/tune_xc*_w*_h0.02*.log"):
            mt = re.match(r"tune_xc([0-9.]+)_w([0-9.]+)_h0\.02(?:\.(\d+))?\.log$", os.path.basename(f))
            found.append((folder, (float(mt.group(1)), float(mt.group(2))), int(mt.group(3) or 1), f))
    cands = {}
    for folder, key, num, f in sorted(found, key=lambda x: (x[0], x[2])):
        cands[key] = (folder, tuned_lines(f))
    return cands


def select_cmd():
    t0 = time.time()
    Pv, G, train = v3_design()
    A = E.design(bl.arr(Pv, train, "g1"), bl.arr(Pv, train, "rdot"), "P3")
    Ltr = np.einsum("ij,jk,ik->i", A, G, A)
    print(f"V3's design (the fourteen at eps = 1e-2, B = 0's offsets subtracted): leverage max {Ltr.max():.4f} ({train[int(np.argmax(Ltr))]}), mean {Ltr.mean():.4f}; "
          f"gamma_1 in [{A[:, 0].min():.5f}, {A[:, 0].max():.5f}], rdot_th' in [{A[:, 2].min():+.4e}, {A[:, 2].max():+.4e}]; condition number {np.linalg.cond(A):.2f}")
    cands = stored_candidates()
    rows_out = []
    for (xc, w), (folder, rows) in sorted(cands.items()):
        if (xc, w) in USED:
            print(f"candidate ({xc}, {w}) [{folder}]: not a candidate, route {USED[(xc, w)]} is already used")
            continue
        good = [d for d in rows if "g1" in d]
        if len(good) != 3 or [d["target"] for d in good] != list(TARGETS):
            print(f"candidate ({xc}, {w}) [{folder}]: rejected (a), members at {len(good)} of 3 targets: " + "; ".join(f"target {d['target']} {d.get('note', 'member')}" for d in rows))
            continue
        L, rd, g1s, why = [], [], [], None
        for k, d in enumerate(good):
            spec = (d["B"], xc, w)
            nm = f"Q{xc:g}_{w:g}_{k}"
            e = r.load_point(os.path.join(RAWROOT, folder, "dev", "runs_dev"), spec, H_COARSE)
            if "err" in e:
                why = f"no stored run for B = {d['B']:g}: {e['err'][:80]}"
                break
            E._E[(nm, H_COARSE)] = e
            try:
                p2, p1 = E.read(nm, EPS_B, H_COARSE), E.read(nm, EPS_A, H_COARSE)
            except Exception as ex:
                why = f"reading B = {d['B']:g}: {ex!r}"[:100]
                break
            if not (bl.finite(p2) and bl.finite(p1)):
                why = f"B = {d['B']:g}: not finite"
                break
            if abs(p1["g1"] - d["g1"]) > 1e-6:
                why = f"B = {d['B']:g}: stored run's gamma_1 {p1['g1']:.7f} differs from the TUNED line's {d['g1']:.7f}"
                break
            _, _, dr, dv = v3_offsets()
            rdp = p2["rdot"] - dv
            L.append(lev_of(G, p2["g1"], rdp))
            rd.append(rdp)
            g1s.append(p2["g1"])
        if why:
            print(f"candidate ({xc}, {w}) [{folder}]: rejected (a), {why}")
            continue
        ok_b1, ok_b2 = max(L) <= LEV_HI, max(L) >= LEV_LO
        S, big = sum(L), max(abs(x) for x in rd)
        print(f"candidate ({xc}, {w}) [{folder}]: B " + ", ".join(f"{d['B']:g}" for d in good) + "; gamma_1 (eps 1e-2) " + ", ".join(f"{x:.5f}" for x in g1s) + "; rdot_th' " + ", ".join(f"{x:+.2e}" for x in rd)
              + "; leverage " + ", ".join(f"{x:.3f}" for x in L) + f"; S = {S:.3f}, max L = {max(L):.3f}; largest |rdot_th'| {big:.2e}; (b) every L <= {LEV_HI}: {'ok' if ok_b1 else 'NO'}, max L >= {LEV_LO}: {'ok' if ok_b2 else 'NO'}")
        if ok_b1 and ok_b2:
            rows_out.append(dict(S=S, big=big, xc=xc, w=w, L=L, B=[d["B"] for d in good], g1=g1s, rdot=rd, folder=folder, targets=list(TARGETS)))
    sel = None
    if rows_out:
        top = max(x["S"] for x in rows_out)
        tied = sorted([x for x in rows_out if x["S"] >= top - S_TIE], key=lambda x: x["big"])
        sel = tied[0]
        print("counting candidates: " + ", ".join(f"({x['xc']}, {x['w']}) S {x['S']:.3f}" for x in sorted(rows_out, key=lambda x: -x["S"])))
        print(f"SELECTED: (x_c, w) = ({sel['xc']}, {sel['w']}), S = {sel['S']:.3f}, leverage " + ", ".join(f"{x:.3f}" for x in sel["L"]) + ", B " + ", ".join(f"{x:g}" for x in sel["B"])
              + (f" (tie within {S_TIE} with {[(x['xc'], x['w']) for x in tied[1:]]} broken by the smaller largest |rdot_th'|)" if len(tied) > 1 else ""))
    else:
        print("no candidate")
    print(f"{time.time() - t0:.0f} s")
    return sel


# --------------------------------------------------------------------------------------------------------------------
# the four predictors: V3 and #343's three triples (the code of #317's `resid` and #343's fits)
# --------------------------------------------------------------------------------------------------------------------
PRED_KEYS = ("V3", "ALL24", "ALL23", "P15")
PRED_LABEL = {"V3": "V3 (eps 1e-2, 14 members)", "ALL24": "ALL, 24 members (eps 1e-3)", "ALL23": "ALL without e12, 23 members (eps 1e-3)", "P15": "the fifteen's P4 (eps 1e-3)"}
PRED_CHECK = {"V3": "PV3", "ALL24": "PA24", "ALL23": "PN23", "P15": "P15"}


def fit_dict(key, fz):
    """The frozen predictor as #317's fit record: eps, kind, sub, co, b0, m0."""
    if key == "V3":
        f = fz["v3"]
        return dict(eps=EPS_B, kind="P3", sub=True, co=list(f["co"]), b0=dict(f["b0"]), m0=fz["m0"])
    f = fz["triples"][key]
    return dict(eps=EPS_A, kind="P3", sub=False, co=list(f["co"]), b0=None, m0=fz["m0"])


def recompute_triples():
    """#343's ALL (with and without e12) refits at eps = 1e-3, REF reading, plain least squares, M_0 fixed, from #343's own plan (`plan_for`, `scan_fit`); the fifteen's is #295's frozen constant."""
    es.PART = "record"
    P, B0 = rf.load_members("record")
    byname = {p["name"]: p for p in P}
    plan, allnames = rf.plan_for("record")
    Mv = {p["name"]: p["M"] for p in P}
    R = {n: (lambda x: (x["g1"], x["rth"], x["rdot"]))(es.ref_read(byname[n], EPS_A)) for n in allnames}
    out = {}
    for key, pid in (("ALL24", "ALL.with"), ("ALL23", "ALL.noe12")):
        pl = [q for q in plan if q["id"] == pid][0]
        sc = rf.scan_fit(R, Mv, pl["fit"], ())
        out[key] = dict(co=[float(x) for x in sc["co"]], n=len(pl["fit"]), fit=list(pl["fit"]), ins_max=rf.amax(sc["ins"]), loo_max=rf.amax(sc["loo"]), plan_id=pid)
    out["P15"] = dict(co=[float(x) for x in s3.CRIT3["P4"]], n=15, fit=list(rf.FIFTEEN), note="#295's frozen refit (raw I295-mac stage 1), M_0 = 0.223086")
    return out, R, Mv, allnames


def git_head(path):
    def gt(*a):
        return subprocess.run(["git", "-C", os.path.dirname(os.path.abspath(path)), *a], capture_output=True, text=True).stdout.strip()
    return dict(commit=gt("rev-parse", "HEAD"), branch=gt("rev-parse", "--abbrev-ref", "HEAD"), dirty=gt("status", "--porcelain", "--", os.path.basename(path)) != "")


def freeze_cmd():
    t0 = time.time()
    if os.path.exists(FROZEN):
        raise SystemExit(f"{FROZEN} exists: a frozen file is never overwritten")
    sel = select_cmd()
    if sel is None:
        raise SystemExit("no candidate: stop and report")
    fz317, f317, dr, dv = v3_offsets()
    trip, R, Mv, allnames = recompute_triples()
    me = os.path.abspath(__file__)
    out = dict(issue=342, bar=BAR, m0=M0, h=H, eps_v3=EPS_B, eps_triples=EPS_A,
               v3=dict(co=f317["co"], b0=f317["b0"], ins_max=f317["ins_max"], loo_max=f317["loo_max"], train=fz317["train"], source="I317-mac/frozen_v3.json, key V3_1e-2",
                       source_sha256=sha256_of(os.path.join(I317, "frozen_v3.json")), source_inputs_sha256=fz317["inputs_sha256"]),
               triples=trip,
               triples_inputs_sha256=hashlib.sha256(repr([(n, R[n], Mv[n]) for n in allnames]).encode()).hexdigest(),
               route=dict(xc=sel["xc"], w=sel["w"], B=sel["B"], targets=sel["targets"], names=list(NEWNAMES), leverage_h002=sel["L"], S=sel["S"], rdot_prime_h002=sel["rdot"], gamma1_h002=sel["g1"],
                          rule="README stage 1; settled_mass_route6.py select; stored h = 0.02 runs read at eps = 1e-2"),
               script=os.path.basename(me), script_sha256=sha256_of(me), script_git=git_head(me), written=time.strftime("%Y-%m-%d %H:%M:%S"))
    json.dump(out, open(FROZEN, "w"), indent=1)
    print(f"\nfroze V3 (a, b, c) = {tuple(f317['co'])}, B = 0's offsets dr {dr!r}, dv {dv!r}")
    for k in ("ALL24", "ALL23", "P15"):
        print(f"    {k:6s} n {trip[k]['n']:2d} (a, b, c) = {', '.join(repr(x) for x in trip[k]['co'])}" + (f"; in-sample max {trip[k]['ins_max']:.3e}, LOO max {trip[k]['loo_max']:.3e}" if "ins_max" in trip[k] else ""))
    print(f"route (x_c, w) = ({sel['xc']}, {sel['w']}), B = {sel['B']}, targets {sel['targets']}; script sha256 {out['script_sha256']}; wrote {FROZEN}; {time.time() - t0:.0f} s")
    return 0


# --------------------------------------------------------------------------------------------------------------------
# planted cases: members that follow a frozen predictor exactly, through the analysis's prediction function
# --------------------------------------------------------------------------------------------------------------------
def planted_members(fit, P, names, a_t=1.0, c_t=1.0, off_test=1.0, test=()):
    """Members that follow `fit`'s form exactly at the real readings P (taken as the readings less the fit's offsets, when it subtracts): M = r_th' (M_0 + a' g + b g^2 + c' rdot_th').
    The test members get a x a_t, c x c_t, and the offsets they carry in their readings x off_test (a member dependence of the second-order part)."""
    a, b_, c = fit["co"][:3]
    Q = {}
    for n in names:
        p = P[n]
        isT = n in test
        at, ct = (a * a_t, c * c_t) if isT else (a, c)
        if fit["sub"]:
            dr, dv = fit["b0"]["dr"], fit["b0"]["dv"]
            rt, vt = p["rth"] - dr, p["rdot"] - dv                 # the 'true' values the form is about
            k = off_test if isT else 1.0
            Q[n] = dict(p, rth=rt + k * dr, rdot=vt + k * dv, M=rt * (fit["m0"] + at * p["g1"] + b_ * p["g1"] ** 2 + ct * vt))
        else:
            Q[n] = dict(p, M=p["rth"] * (fit["m0"] + at * p["g1"] + b_ * p["g1"] ** 2 + ct * p["rdot"]))
    return Q


def check_planted6(fits, P1, P2, names):
    """PL6: for each of the four predictors, planted members that follow its form exactly return M - predicted <= 1e-12 through `bl.resid` (the analysis's prediction function); a x 1.05 or c x 0.8 at the
    test members fires the bar (6e-5); for V3, a second-order part 1.5 times B = 0's at the test members fires it (a member dependence); the unmutated planted data are generated here, not by the mutation."""
    own, fa, fc, fo = {}, {}, {}, None
    for key in PRED_KEYS:
        f = fits[key]
        P = P2 if f["eps"] == EPS_B else P1
        for lab, kw, tgt in (("own", {}, own), ("a", dict(a_t=1.05), fa), ("c", dict(c_t=0.8), fc)):
            Q = planted_members(f, P, names, test=names, **kw)
            res, _, _ = bl.resid(f, Q, names)
            tgt[key] = float(np.max(np.abs(res)))
        if key == "V3":
            Q = planted_members(f, P, names, test=names, off_test=1.0 if mut("no_member_dep6") else 1.5)
            res, _, _ = bl.resid(f, Q, names)
            fo = float(np.max(np.abs(res)))
    check("PL6_EXACT", "planted members that follow V3's form (B = 0's offsets in their readings) and each triple's form exactly: M - predicted <= 1e-12 through the analysis's prediction function (all four predictors)",
          max(own.values()) <= 1e-12, ", ".join(f"{k} {v:.1e}" for k, v in own.items()))
    check("PL6_A", "the same with a x 1.05 in the test members' M fires (bar 6e-5), all four predictors", min(fa.values()) > BAR, ", ".join(f"{k} {v:.1e}" for k, v in fa.items()))
    check("PL6_C", "the same with c x 0.8 in the test members' M fires (bar 6e-5), all four predictors", min(fc.values()) > BAR, ", ".join(f"{k} {v:.1e}" for k, v in fc.items()))
    check("PL6_OFF", "V3: a second-order part 1.5 times B = 0's in the test members' readings fires (bar 6e-5)", fo is not None and fo > BAR, f"{fo:.1e}")


def check_pband6():
    cases = (((0.1, 0.2, 0.39), False), ((0.1, 0.2, 0.41), True), ((0.2, 0.5, 1.0), True), ((0.2, 0.5, 1.01), False), ((0.45, 0.2, 0.1), True))
    bad = [L for L, want in cases if band_ok(L) != want]
    check("PBAND6", "the LEV6 decision (every leverage <= 1.0 and the largest >= 0.40) on planted triples: (0.1, 0.2, 0.39) false, (0.1, 0.2, 0.41) true, (0.2, 0.5, 1.0) true, (0.2, 0.5, 1.01) false, (0.45, 0.2, 0.1) true",
          not bad, f"wrong: {bad}" if bad else f"{len(cases)} planted cases")


def stored_Y(h=H):
    """The stored members of #313's route Y at h (read only), seeded into the reader under their names."""
    for nm, spec, _ in POINTS_Y:
        E._E[(nm, h)] = r.load_point(os.path.join(RAWROOT, "I313-mac", "runs"), spec, h)
    return tuple(n for n, _, _ in POINTS_Y)


def planted_cmd():
    """Planted truth before real data: #314's PPRED through #343's code, and PL6 on the recomputed predictors (the frozen file may not exist yet), the band decision, then #313's planted cases."""
    t0 = time.time()
    rf.check = check
    rf.check_ppred()
    trip, R, Mv, allnames = recompute_triples()
    fz317, f317, dr, dv = v3_offsets()
    fz = dict(m0=M0, v3=dict(co=f317["co"], b0=f317["b0"]), triples=trip)
    fits = {k: fit_dict(k, fz) for k in PRED_KEYS}
    ynames = stored_Y()
    P1 = {n: E.read(n, EPS_A) for n in ynames}
    P2 = {n: E.read(n, EPS_B) for n in ynames}
    check_planted6(fits, P1, P2, ynames)
    check_pband6()
    s3.check_planted()
    pts15, _ = s3.points15()
    s4.check_plev(pts15)
    s5.check_pband()
    return finish(t0)


# --------------------------------------------------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------------------------------------------------
NEWMUT = ("frozen_stale", "swap_triples", "git_untracked6", "rd_eps6", "sepy_self", "lev6_hi", "lev6_lo", "no_member_dep6", "bar_shift6", "cons_skew6", "no_run6", "order_skew6", "pfit_break")
KNOWN = tuple(sorted(set(s5.MUTATIONS) | set(NEWMUT) | {"m0_shift", "eps_swap", "no_speed", "no_subtract", "sub_sign", "sub_r_only", "sub_v_only", "test_swap"}))
MUTATIONS = {      # name: the checks it newly fails (those failing without a mutation, --baseline, excluded); computed on the development part (raw I342-mac dev/mut_b and mut_c, baseline dev/ana_dev3.log: FITQ fails) before being declared in README stage 2
    'asym_sign': ['FRZ', 'FRZ6', 'P15', 'P4', 'P4-ph', 'PA24', 'PMEM', 'PN23', 'PTD', 'PV3', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'SEPY', 'TGT'],
    'bar_shift6': ['CFG6'],
    'bisect_early': ['BR'],
    'coef_a': ['P15', 'P4', 'P4-ph', 'PA24', 'PL6_A', 'PL6_EXACT', 'PN23', 'PPRED4', 'PV3'],
    'coef_c': ['P15', 'P4', 'P4-ph', 'PA24', 'PL6_C', 'PL6_EXACT', 'PN23', 'PPRED', 'PPRED4', 'PV3'],
    'cons_skew6': ['CONS6'],
    'crit_dm': ['CFG'],
    'dep_eps': ['FRZ', 'FRZ6', 'LEV6', 'P15', 'P4', 'P4-ph', 'PA24', 'PDEP', 'PN23', 'PTD', 'PV3', 'RDREF'],
    'drop_point': ['FRZ'],
    'eps_h': ['FRZ', 'HST', 'LEVB', 'P4', 'PLEV', 'PTD', 'RUNS6', 'SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX'],
    'eps_swap': ['FRZ6', 'PV3'],
    'evt_side': ['EVT'],
    'fitq_scale': [],
    'flux_sign': ['RC4'],
    'frozen_stale': ['FRZ6', 'REP317'],
    'frz_a': ['FRZ'],
    'frz_m0': ['CONS6', 'FRZ', 'PPRED4'],
    'git_untracked6': ['GIT6'],
    'lev6_hi': ['LEV6', 'PBAND6'],
    'lev6_lo': ['LEV6', 'PBAND6'],
    'lev_design': ['PLEV'],
    'lev_hi': ['LEVB', 'PBAND'],
    'lev_lo': ['LEVB', 'PBAND'],
    'lev_rdot': [],
    'loo_off': ['FRZ'],
    'm0_shift': ['FRZ6', 'PPRED'],
    'mass_exponent': ['CONS6', 'P4', 'P4-ph', 'RC4', 'REP5'],
    'no_member_dep6': ['PL6_OFF'],
    'no_rscale': ['P15', 'P4', 'P4-ph', 'PA24', 'PL6_EXACT', 'PN23', 'PPRED', 'PPRED4', 'PV3'],
    'no_run': ['CONS6', 'HST', 'LEVB', 'P4', 'RH', 'RUNS', 'SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'SEPY', 'TGT'],
    'no_run6': ['RUNS6'],
    'no_settle': ['CONS6', 'P4', 'P4-ph', 'RC5', 'RC8', 'REP5'],
    'no_speed': ['FRZ6'],
    'no_subtract': ['FRZ6', 'PL6_EXACT', 'PV3'],
    'normal_drop': [],
    'order_skew6': ['ORDER6'],
    'pfit_break': ['PFIT'],
    'rd_eps6': ['RDREF'],
    'rdot_nolapse': ['FRZ', 'FRZ6', 'PA24', 'PN23', 'PTD'],
    'rep_off': ['REP5'],
    'rh_swap': ['RH'],
    'sep_k': ['PSEP3'],
    'sep_self': ['SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX'],
    'sepx_self': ['SEPX'],
    'sepy_self': ['SEPY'],
    'short_limit': ['CONS6', 'P4', 'P4-ph', 'RC5', 'RC8', 'REP5'],
    'spec_w': ['CFG'],
    'stl_flat': ['STL'],
    'sub_r_only': ['FRZ6', 'PL6_EXACT', 'PV3'],
    'sub_sign': ['FRZ6', 'PL6_EXACT', 'PV3'],
    'sub_v_only': ['FRZ6', 'PL6_EXACT'],
    'swap_triples': ['CFG6', 'FRZ6', 'REP343'],
    'test_swap': ['CONS6', 'P15', 'PA24', 'PL6_EXACT', 'PN23', 'PV3'],
    'tgt_scale': ['TGT'],
    'w_scale': ['CONS6', 'FAM0', 'HST', 'LEVB', 'P4', 'REP5', 'RH', 'RUNS', 'SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'SEPY', 'TGT'],
    'xc_offset': ['CONS6', 'FAM0', 'HST', 'LEVB', 'P4', 'REP5', 'RH', 'RUNS', 'SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'SEPY', 'TGT'],
}


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        want = sorted(set(MUTATIONS.get(MUT, [])) - BASE)          # a check that fails without a mutation cannot newly fire
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if nfail else 0


class CutWriter:
    """Passes lines through until one starts with `marker`, then drops the rest (#313's post hoc blocks are labelled for its route Y)."""

    def __init__(self, real, marker):
        self.real, self.marker, self.cut, self.buf = real, marker, False, ""

    def write(self, t):
        if self.cut:
            return len(t)
        self.buf += t
        while "\n" in self.buf:
            line, self.buf = self.buf.split("\n", 1)
            if line.startswith(self.marker):
                self.cut, self.buf = True, ""
                self.real.write("(#313's post hoc blocks, which label the route 'Y', are cut here; this driver's post hoc blocks follow)\n")
                return len(t)
            self.real.write(line + "\n")
        return len(t)

    def flush(self):
        self.real.flush()


def route_curve_ref(h, which):
    """The earlier route a separation check compares with: Y (#313) in the record, X (#305) in the development part (where Y is the stand-in): gamma_1, r_th, rdot_th ascending, B = 0 as the anchor."""
    if which == "X":
        return s5.route_curve_X(h)
    anchor = r.fam_b(h)
    g1, rth, rdot = [float(anchor["g1"][0])], [float(anchor["rth"][0])], [float(anchor["rdot"][0])]
    for nm, spec, _ in POINTS_Y:
        x = r.read_point(r.load_point(os.path.join(RAWROOT, "I313-mac", "runs"), spec, h))
        g1.append(x["mem"]["g1"]), rth.append(x["mem"]["r_th"]), rdot.append(x["sp"])
    o = np.argsort(g1)
    return dict(g1=np.array(g1)[o], rth=np.array(rth)[o], rdot=np.array(rdot)[o])


def parse317_v3():
    """#317's printed V3_1e-2 line: (a, b, c) and the in-sample and leave-one-out maxima, with their half units."""
    pat = re.compile(r"^\s+V3_1e-2\s+\(a, b, c\) = (\S+), (\S+), (\S+); in-sample (\S+), loo (\S+):")
    for ln in open(os.path.join(HERE, "settled_mass_blind_output.txt")):
        mt = pat.match(ln)
        if mt:
            return [E.pnum(mt.group(i).rstrip(",")) for i in (1, 2, 3)], E.pnum(mt.group(4)), E.pnum(mt.group(5))
    return None


def parse343_rows():
    """#343's printed REF rows of the fits ALL.with and ALL.noe12: n, (a, b, c), in-sample maximum, leave-one-out maximum, each with its half unit."""
    pat = re.compile(r"^\s+(ALL\.with|ALL\.noe12)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)\s+(\S+)")
    out, on = {}, False
    for ln in open(os.path.join(HERE, "settled_mass_refit24_output.txt")):
        if ln.startswith("== reading REF:"):
            on = True
            continue
        if ln.startswith("== reading ") and on:
            break
        mt = pat.match(ln) if on else None
        if mt:
            out[mt.group(1)] = (int(mt.group(2)), [E.pnum(mt.group(i)) for i in (3, 4, 5)], E.pnum(mt.group(6)), E.pnum(mt.group(7)))
    return out


def within(x, pn):
    return abs(x - pn[0]) <= pn[1] + 1e-12


def fmt(x):
    return f"{x:+.2e}"


def analyze_cmd(raw, rn=None):
    t0 = time.time()
    fz = json.load(open(FROZEN))
    if mut("frozen_stale"):
        fz["v3"]["co"][0] += 1e-6
    if mut("swap_triples"):
        fz["triples"]["ALL24"], fz["triples"]["ALL23"] = fz["triples"]["ALL23"], fz["triples"]["ALL24"]
    rt = fz["route"]
    points = tuple((nm, (B, rt["xc"], rt["w"]), tg) for nm, B, tg in zip(NEWNAMES, rt["B"], rt["targets"])) if PART == "record" else POINTS_Y
    names = tuple(n for n, _, _ in points)
    bar = 1e-4 if mut("bar_shift6") else BAR
    print(f"== part {PART}: the route {names} from {os.path.join(raw, 'runs')}" + ("" if PART == "record" else " (the stored Y route of #313 as a stand-in for the new route)") + f"; frozen file {FROZEN}")
    tracked, clean, pushed, log = bl.git_state(FROZEN + (".none" if mut("git_untracked6") else ""))
    if PART == "record" and MUT is None and not (tracked and clean and pushed):
        raise SystemExit(f"the record refuses to run: frozen file tracked {tracked}, unmodified {clean}, pushed {pushed}")
    check("GIT6", "the frozen file is tracked, unmodified and contained in a pushed commit of the raw repository before any output of the new route is read", tracked and clean and pushed,
          f"tracked {tracked}, unmodified {clean}, pushed {pushed}, last commit {log}")
    t_commit = int(subprocess.run(["git", "-C", RAWROOT, "log", "-1", "--format=%ct", "--", os.path.relpath(FROZEN, RAWROOT)], capture_output=True, text=True).stdout.strip() or 0)
    mts = [os.path.getmtime(f) for f in glob.glob(os.path.join(raw, "runs", "**", "*"), recursive=True) if os.path.isfile(f)]
    t_cut = t_commit + (3e8 if (mut("order_skew6") and PART == "record") else (-3e8 if mut("order_skew6") else 0))
    order_ok = bool(mts) and (min(mts) > t_cut if PART == "record" else max(mts) < t_cut)
    check("ORDER6", "every file of the route's runs was written " + ("after" if PART == "record" else "before (the stand-in's stored runs predate it)") + " the commit of the frozen file", order_ok,
          f"frozen file committed at {time.strftime('%F %T', time.localtime(t_commit))}; {len(mts)} files, earliest {time.strftime('%F %T', time.localtime(min(mts))) if mts else '-'}, latest {time.strftime('%F %T', time.localtime(max(mts))) if mts else '-'}")

    # ---- #313's checks (the chain, the member, the inherited bars), unchanged code, on the route of this part
    s5.POINTS5 = points
    s5.finish = lambda t0_: 0
    cap, orig = {}, s5.derive5

    def derive_cap(D):
        out = orig(D)
        cap.setdefault("D", D)
        return out
    s5.derive5 = derive_cap
    real = sys.stdout
    sys.stdout = CutWriter(real, "== Post hoc (gates nothing): the nine held-out members")
    try:
        s5.analyze_cmd(raw, rn)
    finally:
        sys.stdout = real
    D = cap["D"]
    okD = {k: e for k, e in D.items() if "err" not in e}

    # ---- this driver's own reading of the members (#296's `read` on the same stored runs)
    print("\n== The members at both departures (#296's `read`: #266's member_at on the pair's mean profile at eps, #267's speed_at there), h = 0.005")
    for nm, spec, _ in points:
        for h in H2:
            E._E[(nm, h)] = r.load_point(os.path.join(raw, "runs"), spec, h)
    bl.seed_x()
    stored_Y()
    ynames = tuple(n for n, _, _ in POINTS_Y)
    P1, P2, miss = {}, {}, {}
    for nm in names:
        for eps, P in ((EPS_A, P1), (EPS_B, P2)):
            try:
                if mut("no_run6") and nm == names[0] and eps == EPS_B:
                    raise RuntimeError("treated as missing")
                P[nm] = E.read(nm, eps)
                if not bl.finite(P[nm]):
                    miss[f"{nm} {eps:g}"] = "not finite"
            except Exception as ex:
                miss[f"{nm} {eps:g}"] = repr(ex)[:100]
    check("RUNS6", "every new member reads at both eps, with finite (t_dep, gamma_1, r_th, rdot_th, M)", not miss and len(P1) == len(names), f"missing {miss}" if miss else "")
    if miss or len(P1) != len(names):
        return finish(t0)
    for nm in names:
        print(f"    {nm}: eps 1e-3: gamma_1 {P1[nm]['g1']:.6f} r_th {P1[nm]['rth']:.6f} rdot_th {P1[nm]['rdot']:+.4e} t_dep {P1[nm]['t_dep']:.3f} | eps 1e-2: gamma_1 {P2[nm]['g1']:.6f} r_th {P2[nm]['rth']:.6f} rdot_th {P2[nm]['rdot']:+.4e} t_dep {P2[nm]['t_dep']:.3f} | M {P1[nm]['M']:.6f}")

    # ---- the frozen file against the stored runs and the printed numbers
    fz317 = json.load(open(os.path.join(I317, "frozen_v3.json")))
    train = bl.FIT
    Ptr1 = {n: E.read(n, EPS_A) for n in (REF,) + train}
    Ptr2 = {n: E.read(n, EPS_B) for n in (REF,) + train}
    rec_v3 = bl.make_fit(Ptr2, train, EPS_B, True, "P3", E.m0_const(H))
    rec_tr, R24, Mv24, allnames = recompute_triples()
    f317 = fz317["fits"]["V3_1e-2"]
    bad = []
    if fz["v3"]["co"] != f317["co"] or fz["v3"]["b0"] != f317["b0"]:
        bad.append("V3 differs from I317-mac/frozen_v3.json")
    if fz["v3"]["source_sha256"] != sha256_of(os.path.join(I317, "frozen_v3.json")):
        bad.append("sha256 of I317-mac/frozen_v3.json")
    if max(abs(x - y) for x, y in zip(fz["v3"]["co"], rec_v3["co"])) > 1e-9 or abs(fz["v3"]["b0"]["dr"] - rec_v3["b0"]["dr"]) > 1e-12 or abs(fz["v3"]["b0"]["dv"] - rec_v3["b0"]["dv"]) > 1e-12:
        bad.append(f"V3 recomputed {rec_v3['co']}")
    for k in ("ALL24", "ALL23"):
        if max(abs(x - y) for x, y in zip(fz["triples"][k]["co"], rec_tr[k]["co"])) > 1e-9:
            bad.append(f"{k} recomputed {rec_tr[k]['co']}")
    if list(fz["triples"]["P15"]["co"]) != [float(x) for x in s3.CRIT3["P4"]]:
        bad.append("P15 differs from #295's constants")
    h24 = hashlib.sha256(repr([(n, R24[n], Mv24[n]) for n in allnames]).encode()).hexdigest()
    if h24 != fz["triples_inputs_sha256"]:
        bad.append("inputs sha256 of the triples")
    check("FRZ6", "the frozen file's V3 equals I317-mac/frozen_v3.json bit for bit and the fit recomputed now from the stored runs (1e-9, offsets 1e-12); the ALL (24) and ALL-without-e12 (23) triples equal #343's code "
          "recomputed (1e-9); the fifteen's equals #295's constants; the sha256 of the sources and of the triples' inputs", not bad, "; ".join(bad) if bad else "all equal")
    pv = parse317_v3()
    bad = []
    if pv is None or not all(within(x, p_) for x, p_ in zip(fz["v3"]["co"], pv[0])) or not within(fz["v3"]["ins_max"], pv[1]) or not within(fz["v3"]["loo_max"], pv[2]):
        bad.append(f"V3 {fz['v3']['co']} against printed {pv}")
    check("REP317", "the frozen V3 coefficients and its in-sample and leave-one-out maxima equal #317's printed line to half a unit of the last printed digit", not bad, "; ".join(bad) if bad else f"printed {[p_[0] for p_ in pv[0]]}")
    p343 = parse343_rows()
    bad = []
    for k, pid in (("ALL24", "ALL.with"), ("ALL23", "ALL.noe12")):
        row = p343.get(pid)
        if row is None or row[0] != fz["triples"][k]["n"] or not all(within(x, p_) for x, p_ in zip(fz["triples"][k]["co"], row[1])) or not within(fz["triples"][k]["ins_max"], row[2]) or not within(fz["triples"][k]["loo_max"], row[3]):
            bad.append(f"{k} {fz['triples'][k]['co']} against printed {row}")
    check("REP343", "the frozen ALL (24) and ALL-without-e12 (23) triples, their in-sample and leave-one-out maxima, equal #343's printed REF rows to half a unit of the last printed digit", not bad, "; ".join(bad) if bad else "equal")
    bad = []
    e_chk = EPS_B if mut("rd_eps6") else EPS_A
    for n in allnames:
        x = E.read(n, e_chk)
        if (x["g1"], x["rth"], x["rdot"]) != tuple(R24[n]) or x["M"] != Mv24[n]:
            bad.append(n)
    check("RDREF", "the member reader used for the new route (#296's `read`) returns #343's REF reading (#323's `ref_read`) and plateau M bit for bit at eps = 1e-3 for all 24 stored members", not bad, f"differing {bad[:6]}" if bad else "24 equal")
    fz_ok = (fz["issue"] == 342 and fz["bar"] == 6e-5 and bar == 6e-5 and fz["m0"] == M0 == 0.223086 and fz["h"] == H and fz["eps_v3"] == EPS_B and fz["eps_triples"] == EPS_A
             and fz["v3"]["train"] == list(bl.FIT) and [fz["triples"][k]["n"] for k in ("ALL24", "ALL23", "P15")] == [24, 23, 15]
             and fz["triples"]["ALL23"]["fit"] == [n for n in fz["triples"]["ALL24"]["fit"] if n != "e12"]
             and (PART == "dev" or ([list(sp_) for _, sp_, _ in points] == [[B, rt["xc"], rt["w"]] for B in rt["B"]] and rt["names"] == list(NEWNAMES))))
    check("CFG6", "the frozen file is #342's (bar 6e-5, M_0 = 0.223086, h = 0.005, V3 at eps 1e-2 over the fourteen, the triples over 24, 23 and 15 members, ALL23 = ALL24 less e12) and the route read is its route", fz_ok, f"route {rt['xc']}, {rt['w']}, B {rt['B']}")

    # ---- the predictions
    fits = {k: fit_dict(k, fz) for k in PRED_KEYS}
    print("\n== Planted cases of this driver (the frozen file's coefficients through the analysis's prediction function; the stored Y members' readings)")
    rf.check = check
    rf.check_ppred()
    yp1, yp2 = {n: E.read(n, EPS_A) for n in ynames}, {n: E.read(n, EPS_B) for n in ynames}
    check_planted6(fits, yp1, yp2, ynames)
    check_pband6()
    Pv_tr, G, _ = v3_design()
    _, _, dr, dv = v3_offsets()
    PvNew = bl.apply_offsets(P2, dr, dv)
    PvAll = {**Pv_tr, **PvNew}
    Lt, Ltr = bl.leverage(PvAll, train, names)
    print(f"\n== The frozen predictions of {', '.join(names)} (h = 0.005, M_0 = {M0}, bar {bar:g}; M - predicted)")
    print(f"    leverage in V3's design (the fourteen at eps = 1e-2, B = 0's offsets subtracted): training max {Ltr.max():.3f} ({train[int(np.argmax(Ltr))]}), mean {Ltr.mean():.3f}; new members " + ", ".join(f"{n} {x:.3f}" for n, x in zip(names, Lt)))
    RES = {}
    for key in PRED_KEYS:
        f = fits[key]
        P = P2 if f["eps"] == EPS_B else P1
        res, pred, Pv = bl.resid(f, P, names)
        RES[key] = (res, pred, Pv)
        print(f"    {key:6s} (a, b, c) = {', '.join(f'{x:+.6f}' for x in f['co'])} at eps {f['eps']:g}{', B = 0 subtracted' if f['sub'] else ''}: " + ", ".join(f"{n} {fmt(x)}" for n, x in zip(names, res)) + f"; max {np.max(np.abs(res)):.3e}")
    print("    member  leverage  gamma_1    r_th'(1e-2) rdot_th'(1e-2) rdot_th(1e-3) rms(fit)  M          | predicted: V3        ALL24      ALL23      P15")
    for i, n in enumerate(names):
        e = okD.get((n, H))
        print(f"    {n:6s}  {Lt[i]:.3f}    {P1[n]['g1']:.6f}  {RES['V3'][2][n]['rth']:.6f}    {RES['V3'][2][n]['rdot']:+.4e}     {P1[n]['rdot']:+.4e}   {e['rms'] if e else float('nan'):.2e}  {P1[n]['M']:.6f}   | "
              + "  ".join(f"{RES[k][1][i]:.6f}" for k in PRED_KEYS))
    for key in PRED_KEYS:
        res = RES[key][0]
        check(PRED_CHECK[key], f"{PRED_LABEL[key]} frozen before the route was run predicts every new member within {bar:g} (h = 0.005)", float(np.max(np.abs(res))) <= bar,
              f"max |M - predicted| {np.max(np.abs(res)):.2e} (bar {bar:g}); " + ", ".join(f"{n} {x:+.2e} (leverage {Lt[i]:.2f}, rdot_th' {RES['V3'][2][n]['rdot']:+.1e})" for i, (n, x) in enumerate(zip(names, res))))
    check("LEV6", "at h = 0.005, in V3's design, every new member's leverage is at most 1.0 and the largest is at least 0.4 (the training maximum is 0.415)", band_ok(list(Lt)), ", ".join(f"{n} {x:.4f}" for n, x in zip(names, Lt)))
    bad = []
    for i, n in enumerate(names):
        e = okD.get((n, H))
        if e is None:
            bad.append(f"{n} missing")
            continue
        sk = 1.0 + (1e-9 if mut("cons_skew6") else 0.0)
        if max(abs(e["mem"]["g1"] - P1[n]["g1"]), abs(e["mem"]["r_th"] - P1[n]["rth"]), abs(e["sp"] - P1[n]["rdot"]), abs(e["SS"]["plat1"] * sk - P1[n]["M"])) > 1e-12:
            bad.append(f"{n}: readings")
        if abs((P1[n]["M"] - s3.predict("P4", e["mem"]["g1"], e["mem"]["r_th"], e["sp"])) - RES["P15"][0][i]) > 1e-12:
            bad.append(f"{n}: P15 against #313's M - P4")
    check("CONS6", "this driver's readings at eps = 1e-3 and plateau M equal #313's derived ones (the chain's `derive`), and the fifteen's triple gives #313's M - P4, to 1e-12 (two code paths on the same runs)", not bad, "; ".join(bad) if bad else "equal")
    ref_which = "X" if PART == "dev" else "Y"
    cv = route_curve_ref(H, ref_which)
    acc, sdet = s3.Acc(), []
    for n in names:
        a_, c_ = okD.get((n, H2[0])), okD.get((n, H))
        if a_ is None or c_ is None:
            acc.add(False)
            continue
        cvu = cv
        if mut("sepy_self"):
            gg = c_["mem"]["g1"]
            cvu = dict(g1=np.array([0.0, gg - 1e-4, gg, gg + 1e-4]), rth=np.array([c_["mem"]["r_th"]] * 4), rdot=np.array([c_["sp"]] * 4))
        s_ = s3.sep3(c_["mem"]["g1"], (c_["mem"]["r_th"], c_["sp"]), (a_["mem"]["r_th"], a_["sp"]), cvu)
        acc.add(s_["informative"])
        q = s_["q"]
        sdet.append(f"{n}: r_th - route {q['r_th']['d_lin']:+.2e}/{q['r_th']['d_pchip']:+.2e} (h diff {q['r_th']['hdiff']:.1e}), rdot_th - route {q['rdot']['d_lin']:+.2e}/{q['rdot']['d_pchip']:+.2e} (h diff {q['rdot']['hdiff']:.1e}): "
                    f"{'informative' if s_['informative'] else 'NOT informative'}")
    for ln in sdet:
        print("    SEPY " + ln)
    check("SEPY", f"the new members' r_th or rdot_th at departure differs from route {ref_which}'s at the same gamma_1 by more than 5 times its own h difference, all three points" + (" (development: the stand-in is Y, so route X is the earlier route)" if PART == "dev" else ""), acc.ok)

    if MUT is not None:
        return finish(t0)                       # the post hoc blocks hold no check: a mutated run stops here

    # ---- post hoc (declared in the raw README stage 1; gates nothing)
    held_names = E.THREE + bl.XN + ynames + (names if PART == "record" else ())
    Ph1 = {n: E.read(n, EPS_A) for n in held_names}
    Ph2 = {n: E.read(n, EPS_B) for n in held_names}
    PvH = {**Pv_tr, **bl.apply_offsets(Ph2, dr, dv)}
    LH, _ = bl.leverage(PvH, train, held_names)
    print("\n== Post hoc (gates nothing): the four predictors' residuals M - predicted at the twelve held-out members (N, X, Y, new), leverage in V3's design")
    print("    member  leverage  rdot_th'    | V3          ALL24       ALL23       P15")
    HR = {}
    for key in PRED_KEYS:
        f = fits[key]
        HR[key] = bl.resid(f, Ph2 if f["eps"] == EPS_B else Ph1, held_names)[0]
    for i, n in enumerate(held_names):
        print(f"    {n:6s}  {LH[i]:.3f}   {PvH[n]['rdot']:+.3e} | " + "  ".join(f"{HR[k][i]:+.3e}" for k in PRED_KEYS))
    print("    largest |residual| by route: " + "; ".join(f"{lab} " + ", ".join(f"{k} {max(abs(HR[k][held_names.index(n)]) for n in grp):.2e}" for k in PRED_KEYS)
                                                         for lab, grp in (("N", E.THREE), ("X", bl.XN), ("Y", ynames), ("new", names if PART == "record" else ynames))))
    print("    Spearman of |residual| with leverage over the twelve: " + ", ".join(f"{k} {spearman([abs(x) for x in HR[k]], list(LH)):+.2f}" for k in PRED_KEYS) if len(held_names) > 3 else "")

    print("\n== Post hoc (gates nothing): V3's procedure (refit over the fourteen, predict the new members) at other eps")
    print("    eps    | " + " ".join(f"{n:>10s}" for n in names) + " | max | in-sample | B = 0's dr, dv")
    for eps in (EPS_A, 2e-3, 5e-3, EPS_B, 2e-2, 5e-2):
        try:
            Pq = {n: E.read(n, eps) for n in (REF,) + train + names}
            ref_ = Pq[REF]
            Pq3 = bl.apply_offsets(Pq, **bl.offsets_of(ref_))
            R3 = E.fit_pred(Pq3, train, names, M0)
            print(f"    {eps:<6g} | " + " ".join(f"{x:+.3e}" for x in R3["res"]) + f" | {np.max(np.abs(R3['res'])):.2e} | {np.max(np.abs(R3['ins'])):.1e} | {ref_['rth'] - 1:+.2e} {ref_['rdot']:+.2e}")
        except Exception as ex:
            print(f"    {eps:<6g} | not computable: {ex!r}")

    print("\n== Post hoc (gates nothing): V3 at eps = 1e-2 refitted including the new members (descriptions on points that include the tested ones)")
    for lab, tr in (("14 + new (17 points)", train + names), ("14 + X + new (20)", train + bl.XN + names), ("14 + N + X + Y + new" + (" (26)" if PART == "record" else " (23)"), train + E.THREE + bl.XN + tuple(dict.fromkeys(ynames + names)))):
        Pq = {n: E.read(n, EPS_B) for n in (REF,) + tr}
        Pq3 = bl.apply_offsets(Pq, **bl.offsets_of(Pq[REF]))
        Rr = E.fit_pred(Pq3, tr, tr[:1], M0)
        print(f"    {lab}: (a, b, c) = {', '.join(f'{x:+.4f}' for x in Rr['co'])}; in-sample max {np.max(np.abs(Rr['ins'])):.2e}, leave-one-out max {np.max(np.abs(Rr['loo'])):.2e}; in-sample at the new members: "
              + ", ".join(f"{n} {Rr['ins'][tr.index(n)]:+.2e}" for n in names if n in tr) + "; leave-one-out at the new members: " + ", ".join(f"{n} {Rr['loo'][tr.index(n)]:+.2e}" for n in names if n in tr))

    print("\n== Post hoc (gates nothing): the frozen V3 prediction from a member's eps = 1e-3 reading (V3 refitted at 1e-3, #317's post hoc 4) and from its eps = 1e-2 reading; their difference at the new members and the fourteen")
    f13 = bl.make_fit(Ptr1, train, EPS_A, True, "P3", E.m0_const(H))
    Dn = {}
    for n in train + names:
        a_ = bl.predict(fits["V3"], {**Ptr2, **P2}, (n,))[0][0]
        b_ = bl.predict(f13, {**Ptr1, **P1}, (n,))[0][0]
        Dn[n] = float(a_ - b_)
    print("    pred(1e-2 reading) - pred(1e-3 reading): " + ", ".join(f"{n} {Dn[n]:+.1e}" for n in train + names))
    print(f"    largest |difference|: the fourteen {max(abs(Dn[n]) for n in train):.2e}, the new members {max(abs(Dn[n]) for n in names):.2e} (#317: 2.0e-5 over the fourteen, 4.4e-5 to 1.04e-4 at X)")

    print("\n== Post hoc (gates nothing): the four predictors at h = 0.01 (M_0(0.01) = 0.223095; the coefficients were fitted at h = 0.005)")
    try:
        m01 = r.CRITR["M0"][H2[0]]
        for key in PRED_KEYS:
            f = dict(fits[key], m0=m01)
            Pq = {n: E.read(n, f["eps"], H2[0]) for n in names}
            res_h = bl.resid(f, Pq, names)[0]
            print(f"    {key:6s}: " + ", ".join(f"{n} {x:+.2e}" for n, x in zip(names, res_h)) + f"; against h = 0.005: " + ", ".join(f"{n} {x:+.2e}" for n, x in zip(names, RES[key][0])))
    except Exception as ex:
        print(f"    not computable: {ex!r}")

    if rn:
        print(f"\n== Post hoc (gates nothing): a second roundoff realization of the new members at h = {H:g} (p*_h bisected from another bracket), {rn}")
        for i, (nm, spec, _) in enumerate(points):
            e2 = r.load_point(os.path.join(rn, "runs"), spec, H)
            if "err" in e2:
                print(f"    {nm}: not available ({e2['err'][:80]})")
                continue
            E._E[(nm + "_rn", H)] = e2
            q1, q2 = E.read(nm + "_rn", EPS_A), E.read(nm + "_rn", EPS_B)
            row = []
            for key in PRED_KEYS:
                f = fits[key]
                q = q2 if f["eps"] == EPS_B else q1
                res_r = bl.resid(f, {nm: q}, (nm,))[0][0]
                row.append(f"{key} {res_r:+.2e} ({res_r - RES[key][0][i]:+.1e})")
            print(f"    {nm}: M(rn) - M {q1['M'] - P1[nm]['M']:+.1e}; M - predicted (change): " + "; ".join(row))
    return finish(t0)


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    global MUT, PART
    argv = sys.argv[1:]
    cmd = argv[0] if argv else "help"
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    PART = opts.get("part", "record")
    if "mutate" in opts:
        MUT = opts["mutate"]
        if MUT not in KNOWN:
            raise SystemExit(f"unknown mutation {MUT}; known: {', '.join(KNOWN)}")
        if "baseline" in opts:
            BASE.update(ln.split("]", 1)[1].split(":", 1)[0].strip() for ln in open(opts["baseline"]) if ln.startswith("[FAIL]"))
        s5.MUT = s4.MUT = s3.MUT = r.MUT = b.MUT = m.MUT = g.MUT = sm.MUT = bl.MUT = rf.MUT = es.MUT = MUT
        if MUT in E.MUTLIST:
            E.MUT = MUT
            E.sm.MUT = E.r3.MUT = MUT
        dn.MUT = MUT if MUT in ("theta_coef", "ghost_sign", "scalar_coef") else None
        tl.LMUT = MUT if MUT in ("asym_sign",) else None
        if MUT == "crit_dm":
            sm.CRIT["dm"] = 2.0
        if MUT == "pfit_break":                  # #295's hat-matrix leave-one-out scaled by 1.01: PFIT's two leave-one-out routes must agree
            _hat = s3.loo_hat
            s3.loo_hat = lambda *a, **k: _hat(*a, **k) * 1.01
    import platform
    import numba as nb
    print(f"settled_mass_route6.py {cmd} {opts}: numba {nb.__version__}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "select":
        sys.exit(0 if select_cmd() is not None else 1)
    elif cmd == "freeze":
        sys.exit(freeze_cmd())
    elif cmd == "planted":
        sys.exit(planted_cmd())
    elif cmd == "tag":
        print(r.tag_of(s5.FAM, r.parse_route(opts["route"])))
    elif cmd == "bracket":
        lo, hi, rows = r.bracket_scan(r.parse_route(opts["route"]), float(opts["h"]))
        print(json.dumps(dict(lo=lo, hi=hi, rows=rows)))
    elif cmd == "pstar":
        r.pstar_cmd(r.parse_route(opts["route"]), float(opts["h"]), opts["out"], tuple(float(x) for x in opts["bracket"].split(",")))
    elif cmd == "job":
        r.job_cmd(r.parse_route(opts["route"]), float(opts["h"]), opts["out"], opts["pstar"])
    elif cmd == "member":
        r.member_cmd(r.parse_route(opts["route"]), float(opts["h"]), opts["out"], opts["pstar"])
    elif cmd == "analyze":
        sys.exit(analyze_cmd(opts["raw"], opts.get("rn")))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
