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
MUTATIONS = {}          # filled with the mutations' effects declared in the raw README stage 2 (computed on the development part)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        want = sorted(MUTATIONS.get(MUT, []))
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if nfail else 0


def analyze_cmd(raw, rn=None):
    raise SystemExit("analyze: written after the freeze (raw README stage 2)")


def main():
    global MUT, PART
    argv = sys.argv[1:]
    cmd = argv[0] if argv else "help"
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    PART = opts.get("part", "record")
    if "mutate" in opts:
        MUT = opts["mutate"]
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
