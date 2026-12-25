#!/usr/bin/env python3
"""A route at leverage above 1 in the seventeen-point design, predicted blind by V3X, V3 and #343's and #295's triples (#333). D = 4, delta = 1e-8, h = 0.005.

#317's V3 (B = 0's second-order part subtracted at eps = 1e-2, M_0 = 0.223086, fourteen members) missed #305's X2, X3; its refit over the fourteen and X1 to X3 (V3X, 0.2292, 0.1480, 0.5276) describes the seventeen
to 2.31e-5. This driver

    freeze    writes FROZEN.json (the five predictors, the rule text, the bars) before the rule is applied; never overwrites
    select    applies the route rule (note, design section 3) to the stored h = 0.02 tunings: leverage in the seventeen-point and fourteen-point designs; no run, no predictor, no M; writes ROUTE.json
    planted   #314's PPRED, planted members that follow each predictor, a planted route with known misses, the leverage function and band
    tag|bracket|pstar|job|member   the chain commands of settled_mass_route.py (#283) for a route point
    analyze   reads the new route's runs, predicts M with the five frozen predictors, runs #313's inherited checks

    python3 settled_mass_route7.py freeze|select|planted [--mutate=NAME] [--baseline=FILE] [--raw=ROOT] [--out=DIR]
    python3 settled_mass_route7.py analyze [--part=dev|record] [--mutate=NAME] [--baseline=FILE] [--raw=ROOT] [--out=DIR]

--raw is the negative-mass-raw checkout (default ~/raw333/r): the module-level paths of every imported module that start with their default root are reassigned to it after import. Nothing imported is edited.
`--part=dev` runs the analysis on the stored Y route of #313 as a stand-in for the new route. Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = 4, M = r/2 on the apparent horizon.
Status words as in AGENTS.md: every number is numerical evidence.
"""
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_route5 as s5            # noqa: E402  (#313's driver: the chain commands, the inherited checks)
import settled_mass_blind as bl             # noqa: E402  (#317's driver: V3's reading, offsets, prediction, the seventeen-point refit's procedure)
import settled_mass_refit24 as rf           # noqa: E402  (#343's driver: the refits over the 24 members, PPRED)
s4, s3 = s5.s4, s5.s3
r, b, m, g, th, tl, sm, dn = s3.r, s3.b, s3.m, s3.g, s3.th, s3.tl, s3.sm, s3.dn
E, es = bl.E, rf.es
POINTS_Y = s5.POINTS5

H = bl.H                                    # 0.005
H2 = r.H2                                   # (0.01, 0.005)
H_COARSE = 0.02
EPS_A, EPS_B = 1e-3, 1e-2
BAR = 6e-5
M0 = 0.223086
REF = bl.REF                                # "B0"
TARGETS = s5.TARGETS                        # 0.012, 0.048, 0.075
NEWNAMES = ("U1", "U2", "U3")
LEV_LO, LEV_HI = 1.0, 2.2
S_TIE = 0.01
USED = {(3.5, 0.75): "N (#295)", (4.0, 1.5): "X (#305)", (5.0, 0.7): "Y (#313)", (3.0, 1.0): "W (#283)", (4.0, 0.5): "C (#283)",
        (5.0, 1.0): "#320's route", (4.0, 1.0): "#342's route"}
PRED_KEYS = ("V3X", "V3", "ALL24", "ALL23", "P15")
PRED_LABEL = {"V3X": "V3X (eps 1e-2, 17 members)", "V3": "V3 (eps 1e-2, 14 members)", "ALL24": "ALL, 24 members (eps 1e-3)", "ALL23": "ALL without e12, 23 members (eps 1e-3)", "P15": "the fifteen's P4 (eps 1e-3)"}
PRED_CHECK = {"V3X": "PV3X", "V3": "PV3", "ALL24": "PA24", "ALL23": "PN23", "P15": "P15"}
MUT = None
PART = "record"
ROOT = None            # negative-mass-raw checkout (set by setup)
OUT = None             # this issue's raw folder
FROZEN = os.path.expanduser("~/out333/FROZEN.json")
ROUTEF = os.path.expanduser("~/out333/ROUTE.json")
DESIGNF = os.path.expanduser("~/out333/DESIGN.md")
results = s3.results
check = s3.check
BASE = s3.BASE


def mut(name):
    return MUT == name


def sha256_of(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def setup(raw, out):
    """Reassign every module-level path of the imported modules that starts with their default root to `raw` (the modules' own RAW_ROOT is the default)."""
    global ROOT, OUT
    old = s3.RAW_ROOT
    ROOT = os.path.abspath(os.path.expanduser(raw))
    OUT = os.path.abspath(os.path.expanduser(out))
    n = 0
    seen = set()

    def fix(o, depth=0):
        """Replace the old root in the strings held by a dict or list, in place (tuples are reported, not changed)."""
        nonlocal n
        if id(o) in seen or depth > 4:
            return
        seen.add(id(o))
        items = list(o.items()) if isinstance(o, dict) else list(enumerate(o))
        for k, v in items:
            if isinstance(v, str) and v.startswith(old) and isinstance(o, (dict, list)):
                o[k] = ROOT + v[len(old):]
                n += 1
            elif isinstance(v, (dict, list)):
                fix(v, depth + 1)
            elif isinstance(v, tuple) and any(isinstance(x, str) and x.startswith(old) for x in v):
                raise SystemExit(f"a tuple holds the default root: {v!r}")

    for mod in list(sys.modules.values()):
        f = getattr(mod, "__file__", None)
        if mod is None or not f or not os.path.abspath(f).startswith(HERE) or mod is sys.modules[__name__]:
            continue
        for k, v in list(vars(mod).items()):
            if isinstance(v, str) and v.startswith(old):
                setattr(mod, k, ROOT + v[len(old):])
                n += 1
            elif isinstance(v, (dict, list)):
                fix(v)
            elif isinstance(v, tuple) and any(isinstance(x, str) and x.startswith(old) for x in v):
                raise SystemExit(f"a tuple holds the default root: {k} = {v!r}")
    return n


def i317():
    return os.path.join(ROOT, "I317-mac")


# --------------------------------------------------------------------------------------------------------------------
# the designs and the leverage of a member in them
# --------------------------------------------------------------------------------------------------------------------
def v3_offsets():
    fz = json.load(open(os.path.join(i317(), "frozen_v3.json")))
    f = fz["fits"]["V3_1e-2"]
    return fz, f, f["b0"]["dr"], f["b0"]["dv"]


def design_of(names):
    """(Pv, G, A): the members `names` (B = 0 included in Pv) at eps = 1e-2 with B = 0's frozen offsets subtracted, G = (A^T A)^-1 of the design (gamma_1, gamma_1^2, rdot_th')."""
    _, f, dr, dv = v3_offsets()
    bl.seed_x()
    P2 = {n: E.read(n, EPS_B) for n in (REF,) + tuple(names)}
    Pv = bl.apply_offsets(P2, dr, dv)
    A = E.design(bl.arr(Pv, names, "g1"), bl.arr(Pv, names, "rdot"), "P3")
    return Pv, np.linalg.inv(A.T @ A), A


def designs():
    d14 = design_of(bl.FIT)
    d17 = design_of(bl.FIT + bl.XN)
    return d14, d17


def lev_of(G, g1, rdot):
    a = E.design(np.array([g1], float), np.array([rdot], float), "P3")[0]
    return float(a @ G @ a)


def band_ok(L):
    """LEV7's decision: the largest leverage in [lo, hi] and every one at most hi (mutations lev7_hi: hi = 0.5; lev7_lo: lo = 3.0)."""
    lo = 3.0 if mut("lev7_lo") else LEV_LO
    hi = 0.5 if mut("lev7_hi") else LEV_HI
    return len(L) > 0 and max(L) <= hi and max(L) >= lo


def verdict(x, bar=None):
    """The A1 decision for one residual: held if |x| <= bar."""
    bar = (1e-3 if mut("miss_bar7") else BAR) if bar is None else bar
    return "held" if abs(x) <= bar else "missed"


# --------------------------------------------------------------------------------------------------------------------
# the five predictors
# --------------------------------------------------------------------------------------------------------------------
def fit_dict(key, fz):
    """The frozen predictor as #317's fit record: eps, kind, sub, co, b0, m0."""
    f = fz["v3x"] if key == "V3X" else (fz["v3"] if key == "V3" else fz["triples"][key])
    if key in ("V3X", "V3"):
        return dict(eps=EPS_B, kind="P3", sub=True, co=list(f["co"]), b0=dict(f["b0"]), m0=fz["m0"])
    return dict(eps=EPS_A, kind="P3", sub=False, co=list(f["co"]), b0=None, m0=fz["m0"])


def recompute_v3x():
    """V3X: #317's procedure (make_fit with B = 0's offsets subtracted at eps = 1e-2) over the fourteen and X1 to X3, M_0 = 0.223086."""
    bl.seed_x()
    tr = bl.FIT + bl.XN
    P2 = {n: E.read(n, EPS_B) for n in (REF,) + tr}
    rec = bl.make_fit(P2, tr, EPS_B, True, "P3", E.m0_const(H))
    Pv = bl.apply_offsets(P2, rec["b0"]["dr"], rec["b0"]["dv"])
    R = E.fit_pred(Pv, tr, tr[:1], E.m0_const(H), "P3")
    rec.update(train=list(tr), loo_max=float(np.max(np.abs(R["loo"]))), ins_x=[float(R["ins"][tr.index(n)]) for n in bl.XN])
    return rec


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


def rule_text():
    t = open(DESIGNF).read()
    i = t.index("### 3. The route rule")
    j = t.index("### 4. What I knew")
    return t[i:j]


def freeze_cmd():
    """FROZEN.json: the five predictors at full precision, the bars and the sha256 of the design's rule text. Written before `select`; never overwritten."""
    t0 = time.time()
    if os.path.exists(FROZEN):
        raise SystemExit(f"{FROZEN} exists: a frozen file is never overwritten")
    fz317, f317, dr, dv = v3_offsets()
    v3x = recompute_v3x()
    trip, R, Mv, allnames = recompute_triples()
    out = dict(issue=333, bar=BAR, m0=M0, h=H, eps_v3=EPS_B, eps_triples=EPS_A,
               v3x=dict(co=v3x["co"], b0=v3x["b0"], ins_max=v3x["ins_max"], loo_max=v3x["loo_max"], ins_x=v3x["ins_x"], train=v3x["train"],
                        note="V3 refitted over the fourteen and X1-X3 at eps = 1e-2 with B = 0's offsets subtracted (#317's post hoc 3 procedure)"),
               v3=dict(co=f317["co"], b0=f317["b0"], ins_max=f317["ins_max"], loo_max=f317["loo_max"], train=fz317["train"], source="I317-mac/frozen_v3.json, key V3_1e-2",
                       source_sha256=sha256_of(os.path.join(i317(), "frozen_v3.json"))),
               triples=trip,
               triples_inputs_sha256=hashlib.sha256(repr([(n, R[n], Mv[n]) for n in allnames]).encode()).hexdigest(),
               rule=dict(text_sha256=hashlib.sha256(rule_text().encode()).hexdigest(), band=[LEV_LO, LEV_HI], used=[list(k) for k in USED], tie=S_TIE, targets=list(TARGETS),
                         design="seventeen-point (V3X's) design at eps = 1e-2, B = 0's offsets subtracted, stored h = 0.02 runs; fallback in the design section 3"),
               design_sha256=sha256_of(DESIGNF), script=os.path.basename(__file__), script_sha256_at_freeze=sha256_of(os.path.abspath(__file__)), written=time.strftime("%Y-%m-%d %H:%M:%S"))
    json.dump(out, open(FROZEN, "w"), indent=1)
    print(f"froze V3X (a, b, c) = {tuple(v3x['co'])}; in-sample max {v3x['ins_max']:.3e}, loo max {v3x['loo_max']:.3e}; B = 0's offsets dr {dr!r}, dv {dv!r}")
    print(f"      V3  (a, b, c) = {tuple(f317['co'])}")
    for k in ("ALL24", "ALL23", "P15"):
        print(f"      {k:6s} n {trip[k]['n']:2d} (a, b, c) = {', '.join(repr(x) for x in trip[k]['co'])}")
    print(f"wrote {FROZEN}; design sha256 {out['design_sha256']}; rule text sha256 {out['rule']['text_sha256']}; {time.time() - t0:.0f} s")
    return 0


# --------------------------------------------------------------------------------------------------------------------
# select: the rule of the design section 3, on stored data
# --------------------------------------------------------------------------------------------------------------------
def tuned_lines(path):
    return [json.loads(ln[6:]) for ln in open(path) if ln.startswith("TUNED")]


def stored_candidates():
    found = []
    for folder in ("I295-mac", "I305-mac"):
        for f in glob.glob(f"{ROOT}/{folder}/dev/logs/tune_xc*_w*_h0.02*.log"):
            mt = re.match(r"tune_xc([0-9.]+)_w([0-9.]+)_h0\.02(?:\.(\d+))?\.log$", os.path.basename(f))
            found.append((folder, (float(mt.group(1)), float(mt.group(2))), int(mt.group(3) or 1), f))
    cands = {}
    for folder, key, num, f in sorted(found, key=lambda x: (x[0], x[2])):
        cands[key] = (folder, tuned_lines(f))
    return cands


def select_cmd(write=True):
    t0 = time.time()
    (Pv14, G14, A14), (Pv17, G17, A17) = designs()
    if mut("sel_design14"):
        G17 = G14
    L14tr = np.einsum("ij,jk,ik->i", A14, G14, A14)
    L17tr = np.einsum("ij,jk,ik->i", A17, G17, A17)
    print(f"fourteen-point design: leverage max {L14tr.max():.4f}, mean {L14tr.mean():.4f}; seventeen-point design: max {L17tr.max():.4f} ({(bl.FIT + bl.XN)[int(np.argmax(L17tr))]}), mean {L17tr.mean():.4f}, sum {L17tr.sum():.6f}")
    _, _, dr, dv = v3_offsets()
    cands = stored_candidates()
    rows_out, all_a = [], []
    for (xc, w), (folder, rows) in sorted(cands.items()):
        if (xc, w) in USED:
            print(f"candidate ({xc}, {w}) [{folder}]: not a candidate, route {USED[(xc, w)]} is already used")
            continue
        good = [d for d in rows if "g1" in d]
        if len(good) != 3 or [d["target"] for d in good] != list(TARGETS):
            print(f"candidate ({xc}, {w}) [{folder}]: rejected (a), members at {len(good)} of 3 targets: " + "; ".join(f"target {d['target']} {d.get('note', 'member')}" for d in rows))
            continue
        L17, L14, rd, g1s, why = [], [], [], [], None
        for k, d in enumerate(good):
            spec = (d["B"], xc, w)
            nm = f"Q{xc:g}_{w:g}_{k}"
            e = r.load_point(os.path.join(ROOT, folder, "dev", "runs_dev"), spec, H_COARSE)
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
            rdp = p2["rdot"] - dv
            L17.append(lev_of(G17, p2["g1"], rdp))
            L14.append(lev_of(G14, p2["g1"], rdp))
            rd.append(rdp)
            g1s.append(p2["g1"])
        if why:
            print(f"candidate ({xc}, {w}) [{folder}]: rejected (a), {why}")
            continue
        row = dict(S=sum(L17), big=max(abs(x) for x in rd), xc=xc, w=w, L=L17, L14=L14, B=[d["B"] for d in good], g1=g1s, rdot=rd, folder=folder, targets=list(TARGETS))
        all_a.append(row)
        inband = LEV_LO <= max(L17) <= LEV_HI
        print(f"candidate ({xc}, {w}) [{folder}]: B " + ", ".join(f"{d['B']:g}" for d in good) + "; gamma_1 (eps 1e-2) " + ", ".join(f"{x:.5f}" for x in g1s) + "; rdot_th' " + ", ".join(f"{x:+.2e}" for x in rd)
              + "; leverage (17) " + ", ".join(f"{x:.3f}" for x in L17) + "; leverage (14) " + ", ".join(f"{x:.3f}" for x in L14) + f"; S = {row['S']:.3f}, max L17 = {max(L17):.3f}; (b) max L17 in [{LEV_LO}, {LEV_HI}]: {'ok' if inband else 'NO'}")
        if band_ok(L17):
            rows_out.append(row)
    how = "rule"
    if not rows_out:
        pool = [x for x in all_a if max(x["L"]) <= LEV_HI]
        if pool:
            how = "fallback"
            top = max(max(x["L"]) for x in pool)
            rows_out = [x for x in pool if max(x["L"]) >= top - 1e-12]
            print(f"no candidate has its largest seventeen-point leverage in [{LEV_LO}, {LEV_HI}]: declared fallback, the candidate with the largest of the three leverages ({top:.3f})")
    sel = None
    if rows_out:
        top = max(x["S"] for x in rows_out)
        tied = sorted([x for x in rows_out if x["S"] >= top - S_TIE], key=lambda x: x["big"])
        sel = tied[0]
        print("counting candidates: " + ", ".join(f"({x['xc']}, {x['w']}) S {x['S']:.3f}" for x in sorted(rows_out, key=lambda x: -x["S"])))
        print(f"SELECTED ({how}): (x_c, w) = ({sel['xc']}, {sel['w']}), S = {sel['S']:.3f}, leverage (17) " + ", ".join(f"{x:.3f}" for x in sel["L"]) + ", leverage (14) " + ", ".join(f"{x:.3f}" for x in sel["L14"])
              + ", B " + ", ".join(f"{x:g}" for x in sel["B"]) + (f" (tie within {S_TIE} with {[(x['xc'], x['w']) for x in tied[1:]]} broken by the smaller largest |rdot_th'|)" if len(tied) > 1 else ""))
        sel["how"] = how
        if write and MUT is None:
            if os.path.exists(ROUTEF):
                raise SystemExit(f"{ROUTEF} exists: the route file is never overwritten")
            json.dump(dict(sel, issue=333, names=list(NEWNAMES), design_sha256=sha256_of(DESIGNF), frozen_sha256=sha256_of(FROZEN), written=time.strftime("%Y-%m-%d %H:%M:%S")), open(ROUTEF, "w"), indent=1)
            print(f"wrote {ROUTEF}")
    else:
        print("no candidate: stop and report")
    print(f"{time.time() - t0:.0f} s")
    return sel


# --------------------------------------------------------------------------------------------------------------------
# planted cases
# --------------------------------------------------------------------------------------------------------------------
def planted_members(fit, P, names, a_t=1.0, c_t=1.0, off_test=1.0, test=(), shift=None):
    """Members that follow `fit`'s form exactly at the real readings: M = r_th' (M_0 + a g + b g^2 + c rdot_th') (the readings less the fit's offsets when it subtracts). The test members get a x a_t,
    c x c_t, the offsets they carry x off_test, and `shift` (a dict name -> amount) added to M."""
    a, b_, c = fit["co"][:3]
    Q = {}
    for n in names:
        p = P[n]
        isT = n in test
        at, ct = (a * a_t, c * c_t) if isT else (a, c)
        add = (shift or {}).get(n, 0.0)
        if fit["sub"]:
            dr, dv = fit["b0"]["dr"], fit["b0"]["dv"]
            rt, vt = p["rth"] - dr, p["rdot"] - dv
            k = off_test if isT else 1.0
            Q[n] = dict(p, rth=rt + k * dr, rdot=vt + k * dv, M=rt * (fit["m0"] + at * p["g1"] + b_ * p["g1"] ** 2 + ct * vt) + add)
        else:
            Q[n] = dict(p, M=p["rth"] * (fit["m0"] + at * p["g1"] + b_ * p["g1"] ** 2 + ct * p["rdot"]) + add)
    return Q


def check_planted7(fits, P1, P2, names):
    own, fa, fc, fo = {}, {}, {}, None
    for key in PRED_KEYS:
        f = fits[key]
        P = P2 if f["eps"] == EPS_B else P1
        for lab, kw, tgt in (("own", {}, own), ("a", dict(a_t=1.05), fa), ("c", dict(c_t=0.8), fc)):
            Q = planted_members(f, P, names, test=names, **kw)
            res, _, _ = bl.resid(f, Q, names)
            tgt[key] = float(np.max(np.abs(res)))
        if f["sub"]:
            Q = planted_members(f, P, names, test=names, off_test=1.0 if mut("no_member_dep7") else 1.5)
            res, _, _ = bl.resid(f, Q, names)
            fo = max(fo or 0.0, float(np.max(np.abs(res))))
    check("PL7_EXACT", "planted members that follow each of the five predictors' forms exactly (V3, V3X with B = 0's offsets in their readings): M - predicted <= 1e-12 through the analysis's prediction function",
          max(own.values()) <= 1e-12, ", ".join(f"{k} {v:.1e}" for k, v in own.items()))
    check("PL7_A", "the same with a x 1.05 in the test members' M fires (bar 6e-5), all five predictors", min(fa.values()) > BAR, ", ".join(f"{k} {v:.1e}" for k, v in fa.items()))
    check("PL7_C", "the same with c x 0.8 in the test members' M fires (bar 6e-5), all five predictors", min(fc.values()) > BAR, ", ".join(f"{k} {v:.1e}" for k, v in fc.items()))
    check("PL7_OFF", "V3, V3X: a second-order part 1.5 times B = 0's in the test members' readings fires (bar 6e-5)", fo is not None and fo > BAR, f"{fo:.1e}")
    # a planted route with known misses, through the same residual function and verdict as the real members
    f = fits["V3X"]
    shifts = dict(zip(names, (+1.2e-4, -9.0e-5, +3.0e-5)))
    Q = planted_members(f, P2, names, shift=shifts)
    res, _, _ = bl.resid(f, Q, names)
    want = ["missed", "missed", "held"]
    got = [verdict(x) for x in res]
    rec_err = max(abs(x - shifts[n]) for n, x in zip(names, res))
    ok_edge = True
    for amp, w_ in ((5.99e-5, "held"), (6.01e-5, "missed")):
        for sgn in (1, -1):
            Qe = planted_members(f, P2, names, shift={n: sgn * amp for n in names})
            re_, _, _ = bl.resid(f, Qe, names)
            ok_edge &= all(verdict(x) == w_ for x in re_) and max(abs(x - sgn * amp) for x in re_) <= 1e-12
    check("PL7_MISS", "a planted route whose members miss V3X by +1.2e-4, -9.0e-5, +3.0e-5 returns those misses to 1e-12 and is judged missed, missed, held; misses of +-5.99e-5 are held and +-6.01e-5 are missed",
          rec_err <= 1e-12 and got == want and ok_edge, f"recovered to {rec_err:.1e}; verdicts {got}; edges {'ok' if ok_edge else 'WRONG'}")


def check_pband7():
    cases = (((0.2, 0.5, 0.99), False), ((0.2, 0.5, 1.0), True), ((0.2, 0.5, 2.2), True), ((0.2, 0.5, 2.21), False), ((1.5, 0.1, 0.1), True))
    bad = [L for L, want in cases if band_ok(L) != want]
    check("PBAND7", "the LEV7 decision (the largest leverage in [1.0, 2.2]) on planted triples: (0.2, 0.5, 0.99) false, (0.2, 0.5, 1.0) true, (0.2, 0.5, 2.2) true, (0.2, 0.5, 2.21) false, (1.5, 0.1, 0.1) true",
          not bad, f"wrong: {bad}" if bad else f"{len(cases)} planted cases")


def check_plev7():
    """The leverage function in the seventeen-point design equals the hat-matrix diagonal (SVD) and sums to 3 over the training members."""
    (Pv14, G14, A14), (Pv17, G17, A17) = designs()
    if mut("plev_trace7"):
        A = A17
        G = np.linalg.inv(A14.T @ A14)
    else:
        A, G = A17, G17
    L = np.einsum("ij,jk,ik->i", A, G, A)
    U, s, Vt = np.linalg.svd(A17, full_matrices=False)
    hat = np.sum(U ** 2, axis=1)
    bad = max(abs(L - hat))
    tr = abs(L.sum() - 3.0)
    check("PLEV7", "the leverage function in the seventeen-point design equals the hat-matrix diagonal (SVD) to 1e-9 and sums to 3 (the parameters) over the seventeen training members to 1e-9",
          bad <= 1e-9 and tr <= 1e-9, f"max difference {bad:.1e}, |sum - 3| {tr:.1e}, sum {L.sum():.9f}, max {L.max():.3f}")


def stored_Y(h=H):
    for nm, spec, _ in POINTS_Y:
        E._E[(nm, h)] = r.load_point(os.path.join(ROOT, "I313-mac", "runs"), spec, h)
    return tuple(n for n, _, _ in POINTS_Y)


def planted_cmd():
    t0 = time.time()
    rf.check = check
    rf.check_ppred()
    trip, R, Mv, allnames = recompute_triples()
    v3x = recompute_v3x()
    fz317, f317, dr, dv = v3_offsets()
    fz = dict(m0=M0, v3=dict(co=f317["co"], b0=f317["b0"]), v3x=dict(co=v3x["co"], b0=v3x["b0"]), triples=trip)
    fits = {k: fit_dict(k, fz) for k in PRED_KEYS}
    ynames = stored_Y()
    P1 = {n: E.read(n, EPS_A) for n in ynames}
    P2 = {n: E.read(n, EPS_B) for n in ynames}
    check_planted7(fits, P1, P2, ynames)
    check_plev7()
    check_pband7()
    s3.check_planted()
    pts15, _ = s3.points15()
    s4.check_plev(pts15)
    s5.check_pband()
    return finish(t0)


# --------------------------------------------------------------------------------------------------------------------
# summary and mutations
# --------------------------------------------------------------------------------------------------------------------
NEWMUT = ("frozen_stale7", "swap_triples", "order_skew7", "rd_eps7", "sepy_self7", "lev7_hi", "lev7_lo", "no_member_dep7", "bar_shift7", "cons_skew7", "no_run7", "miss_bar7", "plev_trace7", "sel_design14", "v3x_is_v3", "v3_stale7")
KNOWN = tuple(sorted(set(s5.MUTATIONS) | set(NEWMUT) | {"m0_shift", "eps_swap", "no_speed", "no_subtract", "sub_sign", "sub_r_only", "sub_v_only", "test_swap"}))
MUTATIONS = {      # name: the checks it newly fails on the development part (--part=dev, baseline dev/ana_dev2.log: FRZ, FITQ, LEV7 fail); computed (dev/mut_b) before being declared here; 'sel_design14' acts on `select` only (dev/select_mut_sel_design14.log)
    'sel_design14': [],
    'asym_sign': ['FRZ7', 'P15', 'P4', 'P4-ph', 'PA24', 'PMEM', 'PN23', 'PTD', 'PV3', 'PV3X', 'SEP7S', 'SEP7Y', 'SEP7Z', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'TGT'],
    'bar_shift7': ['CFG7'],
    'coef_a': ['P15', 'P4', 'P4-ph', 'PA24', 'PL7_A', 'PL7_EXACT', 'PL7_MISS', 'PN23', 'PPRED4', 'PV3', 'PV3X'],
    'coef_c': ['P15', 'P4', 'P4-ph', 'PA24', 'PL7_C', 'PL7_EXACT', 'PL7_MISS', 'PN23', 'PPRED', 'PPRED4', 'PV3', 'PV3X'],
    'cons_skew7': ['CONS7'],
    'eps_swap': ['FRZ7', 'PV3', 'PV3X'],
    'frozen_stale7': ['FRZ7'],
    'lev7_hi': ['PBAND7'],
    'lev7_lo': ['PBAND7'],
    'm0_shift': ['FRZ7', 'PPRED'],
    'mass_exponent': ['CONS7', 'P4', 'P4-ph', 'RC4', 'REP5'],
    'miss_bar7': ['PL7_MISS'],
    'no_member_dep7': ['PL7_OFF'],
    'no_rscale': ['P15', 'P4', 'P4-ph', 'PA24', 'PL7_EXACT', 'PL7_MISS', 'PN23', 'PPRED', 'PPRED4', 'PV3', 'PV3X'],
    'no_run': ['CONS7', 'HST', 'LEVB', 'P4', 'RH', 'RUNS', 'SEP7S', 'SEP7Y', 'SEP7Z', 'SEPB', 'SEPC', 'SEPN', 'SEPW', 'SEPX', 'TGT'],
    'no_run7': ['RUNS7'],
    'no_speed': ['FRZ7'],
    'no_subtract': ['FRZ7', 'PL7_EXACT', 'PL7_MISS', 'PV3', 'PV3X'],
    'order_skew7': ['ORDER7'],
    'plev_trace7': ['PLEV7'],
    'rd_eps7': ['RDREF'],
    'sepy_self7': ['SEP7S', 'SEP7Y', 'SEP7Z'],
    'sub_sign': ['FRZ7', 'PL7_EXACT', 'PL7_MISS', 'PV3', 'PV3X'],
    'swap_triples': ['CFG7', 'FRZ7', 'REP343'],
    'test_swap': ['CONS7', 'P15', 'PA24', 'PL7_EXACT', 'PL7_MISS', 'PN23', 'PV3', 'PV3X'],
    'v3_stale7': ['FRZ7', 'REP317'],
    'v3x_is_v3': ['FRZ7', 'REP17'],
}


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}")
        if MUT in MUTATIONS:
            want = sorted(set(MUTATIONS[MUT]) - BASE)
            print(f"declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
            if new != want:
                return 2
        else:
            print("declared: none yet (effect being computed)")
        return 1 if new else 0
    return 1 if nfail else 0


class CutWriter:
    """Passes lines through until one starts with `marker`, then drops the rest (#313's post hoc blocks label the route 'Y')."""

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


def curve_of(rawdir, specs, h):
    """An earlier route's curve at h from its stored runs (B = 0 as the anchor): gamma_1, r_th, rdot_th ascending."""
    anchor = r.fam_b(h)
    g1, rth, rdot = [float(anchor["g1"][0])], [float(anchor["rth"][0])], [float(anchor["rdot"][0])]
    for spec in specs:
        x = r.read_point(r.load_point(os.path.join(ROOT, rawdir, "runs"), spec, h))
        g1.append(x["mem"]["g1"]), rth.append(x["mem"]["r_th"]), rdot.append(x["sp"])
    o = np.argsort(g1)
    return dict(g1=np.array(g1)[o], rth=np.array(rth)[o], rdot=np.array(rdot)[o])


SPECS_Y = tuple(s for _, s, _ in POINTS_Y)
SPECS_Z342 = ((0.06225, 4.0, 1.0), (0.1196, 4.0, 1.0), (0.1463, 4.0, 1.0))
SPECS_320 = ((0.05128, 5.0, 1.0), (0.09842, 5.0, 1.0), (0.1202, 5.0, 1.0))
EARLIER = (("Y", "I313-mac", SPECS_Y), ("Z342", "I342-mac", SPECS_Z342), ("S320", "I320-win", SPECS_320))


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def pnum_line(path, pat):
    for ln in open(path):
        mt = re.match(pat, ln)
        if mt:
            return mt
    return None


def within(x, pn):
    return abs(x - pn[0]) <= pn[1] + 1e-12


def fmt(x):
    return f"{x:+.2e}"


def analyze_cmd(rn=None):
    t0 = time.time()
    raw = os.path.join(ROOT, "I313-mac") if PART == "dev" else OUT
    fz = json.load(open(FROZEN))
    if mut("frozen_stale7"):
        fz["v3x"]["co"][0] += 1e-6
    if mut("swap_triples"):
        fz["triples"]["ALL24"], fz["triples"]["ALL23"] = fz["triples"]["ALL23"], fz["triples"]["ALL24"]
    if mut("v3_stale7"):
        fz["v3"]["co"][0] += 1e-6
    if mut("v3x_is_v3"):
        fz["v3x"]["co"] = list(fz["v3"]["co"])
    rt = json.load(open(ROUTEF)) if PART == "record" else None
    points = tuple((nm, (B, rt["xc"], rt["w"]), tg) for nm, B, tg in zip(NEWNAMES, rt["B"], rt["targets"])) if PART == "record" else POINTS_Y
    names = tuple(n for n, _, _ in points)
    bar = 1e-4 if mut("bar_shift7") else BAR
    print(f"== part {PART}: the route {names} from {os.path.join(raw, 'runs')}" + ("" if PART == "record" else " (the stored Y route of #313 as a stand-in for the new route)") + f"; frozen file {FROZEN} (sha256 {sha256_of(FROZEN)[:16]}...)")
    tfz = os.path.getmtime(FROZEN) + (3e8 if (mut("order_skew7") and PART == "record") else (-3e8 if mut("order_skew7") else 0))
    t_rt = os.path.getmtime(ROUTEF) if PART == "record" else 0
    mts = [os.path.getmtime(f) for f in glob.glob(os.path.join(raw, "runs", "**", "*"), recursive=True) if os.path.isfile(f)]
    order_ok = bool(mts) and (min(mts) > max(tfz, t_rt, os.path.getmtime(DESIGNF)) if PART == "record" else max(mts) < tfz)
    check("ORDER7", "every file of the route's runs was written " + ("after FROZEN.json, ROUTE.json and DESIGN.md" if PART == "record" else "before (the stand-in's stored runs predate) FROZEN.json"), order_ok,
          f"FROZEN.json {time.strftime('%F %T', time.localtime(tfz))}, ROUTE.json {time.strftime('%F %T', time.localtime(t_rt)) if t_rt else '-'}; {len(mts)} files, earliest {time.strftime('%F %T', time.localtime(min(mts))) if mts else '-'}, "
          f"latest {time.strftime('%F %T', time.localtime(max(mts))) if mts else '-'}")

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

    # ---- this driver's reading of the members (#296's `read` on the same stored runs)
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
                if mut("no_run7") and nm == names[0] and eps == EPS_B:
                    raise RuntimeError("treated as missing")
                P[nm] = E.read(nm, eps)
                if not bl.finite(P[nm]):
                    miss[f"{nm} {eps:g}"] = "not finite"
            except Exception as ex:
                miss[f"{nm} {eps:g}"] = repr(ex)[:100]
    check("RUNS7", "every new member reads at both eps, with finite (t_dep, gamma_1, r_th, rdot_th, M)", not miss and len(P1) == len(names), f"missing {miss}" if miss else "")
    if miss or len(P1) != len(names):
        return finish(t0)
    for nm in names:
        print(f"    {nm}: eps 1e-3: gamma_1 {P1[nm]['g1']:.6f} r_th {P1[nm]['rth']:.6f} rdot_th {P1[nm]['rdot']:+.4e} t_dep {P1[nm]['t_dep']:.3f} | eps 1e-2: gamma_1 {P2[nm]['g1']:.6f} r_th {P2[nm]['rth']:.6f} rdot_th {P2[nm]['rdot']:+.4e} t_dep {P2[nm]['t_dep']:.3f} | M {P1[nm]['M']:.6f}")

    # ---- the frozen file against the stored runs and the printed numbers
    fz317 = json.load(open(os.path.join(i317(), "frozen_v3.json")))
    f317 = fz317["fits"]["V3_1e-2"]
    rec_x = recompute_v3x()
    rec_tr, R24, Mv24, allnames = recompute_triples()
    bad = []
    if fz["v3"]["co"] != f317["co"] or fz["v3"]["b0"] != f317["b0"]:
        bad.append("V3 differs from I317-mac/frozen_v3.json")
    if fz["v3"]["source_sha256"] != sha256_of(os.path.join(i317(), "frozen_v3.json")):
        bad.append("sha256 of I317-mac/frozen_v3.json")
    if max(abs(x - y) for x, y in zip(fz["v3x"]["co"], rec_x["co"])) > 1e-9 or abs(fz["v3x"]["b0"]["dr"] - rec_x["b0"]["dr"]) > 1e-12 or abs(fz["v3x"]["b0"]["dv"] - rec_x["b0"]["dv"]) > 1e-12:
        bad.append(f"V3X recomputed {rec_x['co']}")
    for k in ("ALL24", "ALL23"):
        if max(abs(x - y) for x, y in zip(fz["triples"][k]["co"], rec_tr[k]["co"])) > 1e-9:
            bad.append(f"{k} recomputed {rec_tr[k]['co']}")
    if list(fz["triples"]["P15"]["co"]) != [float(x) for x in s3.CRIT3["P4"]]:
        bad.append("P15 differs from #295's constants")
    h24 = hashlib.sha256(repr([(n, R24[n], Mv24[n]) for n in allnames]).encode()).hexdigest()
    if h24 != fz["triples_inputs_sha256"]:
        bad.append("inputs sha256 of the triples")
    if hashlib.sha256(rule_text().encode()).hexdigest() != fz["rule"]["text_sha256"] or sha256_of(DESIGNF) != fz["design_sha256"]:
        bad.append("the design's rule text or the design file differs from the frozen sha256")
    check("FRZ7", "FROZEN.json: V3 equals I317-mac/frozen_v3.json bit for bit; V3X, and the fit recomputed now from the stored runs (1e-9, offsets 1e-12); ALL24, ALL23 equal #343's code recomputed (1e-9); P15 equals #295's constants; "
          "the sha256 of the triples' inputs, the design file and its rule text", not bad, "; ".join(bad) if bad else "all equal")
    mt = pnum_line(os.path.join(HERE, "settled_mass_blind_post_output.txt"), r"^\s+14 \+ X1-X3 \(17 points\): \(a, b, c\) = (\S+), (\S+), (\S+); in-sample max (\S+), leave-one-out max (\S+);")
    bad = []
    if mt is None:
        bad.append("#317's printed seventeen-point line not found")
    else:
        pr = [E.pnum(mt.group(i).rstrip(",")) for i in (1, 2, 3)]
        if not all(within(x, p_) for x, p_ in zip(fz["v3x"]["co"], pr)) or not within(fz["v3x"]["ins_max"], E.pnum(mt.group(4))) or not within(fz["v3x"]["loo_max"], E.pnum(mt.group(5))):
            bad.append(f"V3X {fz['v3x']['co']} against printed {pr}")
        for x, want in zip(fz["v3x"]["co"], (0.2292, 0.1480, 0.5276)):
            if abs(x - want) > 5e-5 + 1e-12:
                bad.append(f"{x} against the issue's {want}")
    check("REP17", "V3X's coefficients, in-sample and leave-one-out maxima equal #317's printed seventeen-point line (post hoc 3) and the issue's (0.2292, 0.1480, 0.5276) to half a unit of the last printed digit", not bad, "; ".join(bad) if bad else f"printed {[pnum for pnum in (mt.group(1), mt.group(2), mt.group(3))]}")
    mt = pnum_line(os.path.join(HERE, "settled_mass_blind_output.txt"), r"^\s+V3_1e-2\s+\(a, b, c\) = (\S+), (\S+), (\S+); in-sample (\S+), loo (\S+):")
    bad = []
    if mt is None or not all(within(x, E.pnum(mt.group(i).rstrip(","))) for x, i in zip(fz["v3"]["co"], (1, 2, 3))) or not within(fz["v3"]["ins_max"], E.pnum(mt.group(4))) or not within(fz["v3"]["loo_max"], E.pnum(mt.group(5))):
        bad.append(f"V3 {fz['v3']['co']} against printed {mt.groups() if mt else None}")
    check("REP317", "the frozen V3 coefficients and its in-sample and leave-one-out maxima equal #317's printed line to half a unit of the last printed digit", not bad, "; ".join(bad) if bad else "equal")
    pat = re.compile(r"^\s+(ALL\.with|ALL\.noe12)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+\S+\s+(\S+)\s+(\S+)")
    p343, on = {}, False
    for ln in open(os.path.join(HERE, "settled_mass_refit24_output.txt")):
        if ln.startswith("== reading REF:"):
            on = True
            continue
        if ln.startswith("== reading ") and on:
            break
        mt3 = pat.match(ln) if on else None
        if mt3:
            p343[mt3.group(1)] = (int(mt3.group(2)), [E.pnum(mt3.group(i)) for i in (3, 4, 5)], E.pnum(mt3.group(6)), E.pnum(mt3.group(7)))
    bad = []
    for k, pid in (("ALL24", "ALL.with"), ("ALL23", "ALL.noe12")):
        row = p343.get(pid)
        if row is None or row[0] != fz["triples"][k]["n"] or not all(within(x, p_) for x, p_ in zip(fz["triples"][k]["co"], row[1])) or not within(fz["triples"][k]["ins_max"], row[2]) or not within(fz["triples"][k]["loo_max"], row[3]):
            bad.append(f"{k} {fz['triples'][k]['co']} against printed {row}")
    check("REP343", "the frozen ALL24 and ALL23 triples, their in-sample and leave-one-out maxima, equal #343's printed REF rows to half a unit of the last printed digit", not bad, "; ".join(bad) if bad else "equal")
    bad = []
    e_chk = EPS_B if mut("rd_eps7") else EPS_A
    for n in allnames:
        x = E.read(n, e_chk)
        if (x["g1"], x["rth"], x["rdot"]) != tuple(R24[n]) or x["M"] != Mv24[n]:
            bad.append(n)
    check("RDREF", "the member reader used for the new route (#296's `read`) returns #343's REF reading (#323's `ref_read`) and plateau M bit for bit at eps = 1e-3 for all 24 stored members", not bad, f"differing {bad[:6]}" if bad else "24 equal")
    print(f"    (information, not a check) V3 recomputed on this machine from the stored runs against I317's frozen file: max |coefficient difference| {max(abs(x - y) for x, y in zip(f317['co'], bl.make_fit({n: E.read(n, EPS_B) for n in (REF,) + bl.FIT}, bl.FIT, EPS_B, True, 'P3', E.m0_const(H))['co'])):.1e}")
    fz_ok = (fz["issue"] == 333 and fz["bar"] == 6e-5 and bar == 6e-5 and fz["m0"] == M0 == 0.223086 and fz["h"] == H and fz["eps_v3"] == EPS_B and fz["eps_triples"] == EPS_A
             and fz["v3"]["train"] == list(bl.FIT) and fz["v3x"]["train"] == list(bl.FIT + bl.XN) and [fz["triples"][k]["n"] for k in ("ALL24", "ALL23", "P15")] == [24, 23, 15]
             and fz["triples"]["ALL23"]["fit"] == [n for n in fz["triples"]["ALL24"]["fit"] if n != "e12"]
             and (PART == "dev" or ([list(sp_) for _, sp_, _ in points] == [[B, rt["xc"], rt["w"]] for B in rt["B"]] and rt["names"] == list(NEWNAMES))))
    check("CFG7", "the frozen file is #333's (bar 6e-5, M_0 = 0.223086, h = 0.005, V3 over the fourteen, V3X over the seventeen, triples over 24, 23, 15, ALL23 = ALL24 less e12) and the route read is its route", fz_ok,
          f"route {rt['xc']}, {rt['w']}, B {rt['B']}" if rt else "dev")

    # ---- the predictions
    fits = {k: fit_dict(k, fz) for k in PRED_KEYS}
    print("\n== Planted cases of this driver (the frozen file's coefficients through the analysis's prediction function; the stored Y members' readings)")
    rf.check = check
    rf.check_ppred()
    yp1, yp2 = {n: E.read(n, EPS_A) for n in ynames}, {n: E.read(n, EPS_B) for n in ynames}
    check_planted7(fits, yp1, yp2, ynames)
    check_plev7()
    check_pband7()
    (Pv14, G14, A14), (Pv17, G17, A17) = designs()
    _, _, dr, dv = v3_offsets()
    PvNew = bl.apply_offsets(P2, dr, dv)
    L14 = np.array([lev_of(G14, PvNew[n]["g1"], PvNew[n]["rdot"]) for n in names])
    L17 = np.array([lev_of(G17, PvNew[n]["g1"], PvNew[n]["rdot"]) for n in names])
    print(f"\n== The frozen predictions of {', '.join(names)} (h = 0.005, M_0 = {M0}, bar {bar:g}; M - predicted)")
    print("    leverage, fourteen-point design (training max {:.3f}): ".format(np.einsum('ij,jk,ik->i', A14, G14, A14).max()) + ", ".join(f"{n} {x:.3f}" for n, x in zip(names, L14))
          + "; seventeen-point design (training max {:.3f}): ".format(np.einsum('ij,jk,ik->i', A17, G17, A17).max()) + ", ".join(f"{n} {x:.3f}" for n, x in zip(names, L17)))
    RES = {}
    for key in PRED_KEYS:
        f = fits[key]
        P = P2 if f["eps"] == EPS_B else P1
        res, pred, Pv = bl.resid(f, P, names)
        RES[key] = (res, pred, Pv)
        print(f"    {key:6s} (a, b, c) = {', '.join(f'{x:+.6f}' for x in f['co'])} at eps {f['eps']:g}{', B = 0 subtracted' if f['sub'] else ''}: " + ", ".join(f"{n} {fmt(x)} ({verdict(x, bar)})" for n, x in zip(names, res)) + f"; max {np.max(np.abs(res)):.3e}")
    print("    member  L14    L17    gamma_1    r_th'(1e-2) rdot_th'(1e-2) rdot_th(1e-3) rms(fit)  M          | predicted: " + " ".join(f"{k:>9s}" for k in PRED_KEYS))
    for i, n in enumerate(names):
        e = okD.get((n, H))
        print(f"    {n:6s}  {L14[i]:.3f}  {L17[i]:.3f}  {P1[n]['g1']:.6f}  {RES['V3'][2][n]['rth']:.6f}    {RES['V3'][2][n]['rdot']:+.4e}     {P1[n]['rdot']:+.4e}   {e['rms'] if e else float('nan'):.2e}  {P1[n]['M']:.6f}   | "
              + "  ".join(f"{RES[k][1][i]:.6f}" for k in PRED_KEYS))
    for key in PRED_KEYS:
        res = RES[key][0]
        check(PRED_CHECK[key], f"{PRED_LABEL[key]} frozen before the route was run predicts every new member within {bar:g} (h = 0.005)", float(np.max(np.abs(res))) <= bar,
              f"max |M - predicted| {np.max(np.abs(res)):.2e} (bar {bar:g}); " + ", ".join(f"{n} {x:+.2e} (leverage 14 {L14[i]:.2f}, 17 {L17[i]:.2f}, rdot_th' {RES['V3'][2][n]['rdot']:+.1e})" for i, (n, x) in enumerate(zip(names, res))))
    check("LEV7", "at h = 0.005, in the seventeen-point design, the largest new member's leverage is in [1.0, 2.2]", band_ok(list(L17)), ", ".join(f"{n} {x:.4f}" for n, x in zip(names, L17)))
    bad = []
    for i, n in enumerate(names):
        e = okD.get((n, H))
        if e is None:
            bad.append(f"{n} missing")
            continue
        sk = 1.0 + (1e-9 if mut("cons_skew7") else 0.0)
        if max(abs(e["mem"]["g1"] - P1[n]["g1"]), abs(e["mem"]["r_th"] - P1[n]["rth"]), abs(e["sp"] - P1[n]["rdot"]), abs(e["SS"]["plat1"] * sk - P1[n]["M"])) > 1e-12:
            bad.append(f"{n}: readings")
        if abs((P1[n]["M"] - s3.predict("P4", e["mem"]["g1"], e["mem"]["r_th"], e["sp"])) - RES["P15"][0][i]) > 1e-12:
            bad.append(f"{n}: P15 against #313's M - P4")
    check("CONS7", "this driver's readings at eps = 1e-3 and plateau M equal #313's derived ones (the chain's `derive`), and the fifteen's triple gives #313's M - P4, to 1e-12 (two code paths on the same runs)", not bad, "; ".join(bad) if bad else "equal")
    for lab, rawdir, specs in EARLIER:
        cv = s5.route_curve_X(H) if (PART == "dev" and lab == "Y") else curve_of(rawdir, specs, H)       # development: the stand-in is Y, so route X is the earlier route
        acc, sdet = s3.Acc(), []
        for n in names:
            a_, c_ = okD.get((n, H2[0])), okD.get((n, H))
            if a_ is None or c_ is None:
                acc.add(False)
                continue
            cvu = cv
            if mut("sepy_self7"):
                gg = c_["mem"]["g1"]
                cvu = dict(g1=np.array([0.0, gg - 1e-4, gg, gg + 1e-4]), rth=np.array([c_["mem"]["r_th"]] * 4), rdot=np.array([c_["sp"]] * 4))
            s_ = s3.sep3(c_["mem"]["g1"], (c_["mem"]["r_th"], c_["sp"]), (a_["mem"]["r_th"], a_["sp"]), cvu)
            acc.add(s_["informative"])
            q = s_["q"]
            sdet.append(f"{n}: r_th - route {q['r_th']['d_lin']:+.2e}/{q['r_th']['d_pchip']:+.2e} (h diff {q['r_th']['hdiff']:.1e}), rdot_th - route {q['rdot']['d_lin']:+.2e}/{q['rdot']['d_pchip']:+.2e} (h diff {q['rdot']['hdiff']:.1e}): "
                        f"{'informative' if s_['informative'] else 'NOT informative'}")
        for ln in sdet:
            print(f"    SEP7-{lab} " + ln)
        check(f"SEP7{lab[0]}", f"the new members' r_th or rdot_th at departure differs from route {lab}'s (stored, {rawdir}) at the same gamma_1 by more than 5 times its own h difference, all three points", acc.ok)

    if MUT is not None:
        return finish(t0)                       # the post hoc blocks hold no check: a mutated run stops here

    # ---- post hoc (gates nothing)
    held = {}
    held["N"] = E.THREE
    held["X"] = bl.XN
    held["Y"] = ynames
    ext = []
    for lab, rawdir, specs in EARLIER[1:]:
        nms = tuple(f"{lab}_{i + 1}" for i in range(3))
        for nm, spec in zip(nms, specs):
            try:
                E._E[(nm, H)] = r.load_point(os.path.join(ROOT, rawdir, "runs"), spec, H)
                E.read(nm, EPS_B), E.read(nm, EPS_A)
            except Exception as ex:
                print(f"    {nm}: not readable ({ex!r})"[:160])
                break
        else:
            held[lab] = nms
    if PART == "record":
        held["U"] = names
    hn = tuple(n for grp in held.values() for n in grp)
    Ph1 = {n: E.read(n, EPS_A) for n in hn}
    Ph2 = {n: E.read(n, EPS_B) for n in hn}
    PvH = {**Pv17, **bl.apply_offsets(Ph2, dr, dv)}
    LH17 = [lev_of(G17, PvH[n]["g1"], PvH[n]["rdot"]) for n in hn]
    LH14 = [lev_of(G14, PvH[n]["g1"], PvH[n]["rdot"]) for n in hn]
    print("\n== Post hoc (gates nothing): the five predictors' residuals M - predicted at every stored member outside the fits of all five (N, Y and the routes of #342, #320) and at X (in V3X's fit), and the new route")
    print("    member    L14     L17   rdot_th'    | " + " ".join(f"{k:>10s}" for k in PRED_KEYS))
    HR = {}
    for key in PRED_KEYS:
        f = fits[key]
        HR[key] = bl.resid(f, Ph2 if f["eps"] == EPS_B else Ph1, hn)[0]
    for i, n in enumerate(hn):
        print(f"    {n:9s} {LH14[i]:6.3f} {LH17[i]:6.3f} {PvH[n]['rdot']:+.3e} | " + " ".join(f"{HR[k][i]:+.3e}" for k in PRED_KEYS))
    print("    largest |residual| by route: " + "; ".join(f"{lab} " + ", ".join(f"{k} {max(abs(HR[k][hn.index(n)]) for n in grp):.2e}" for k in PRED_KEYS) for lab, grp in held.items()))
    print("    Spearman of |residual| with the seventeen-point leverage over these members: " + ", ".join(f"{k} {spearman([abs(x) for x in HR[k]], LH17):+.2f}" for k in PRED_KEYS))

    print("\n== Post hoc (gates nothing): the five predictors at h = 0.01 (M_0(0.01); coefficients fitted at h = 0.005)")
    try:
        m01 = r.CRITR["M0"][H2[0]]
        for key in PRED_KEYS:
            f = dict(fits[key], m0=m01)
            Pq = {n: E.read(n, f["eps"], H2[0]) for n in names}
            res_h = bl.resid(f, Pq, names)[0]
            print(f"    {key:6s}: " + ", ".join(f"{n} {x:+.2e}" for n, x in zip(names, res_h)) + "; against h = 0.005: " + ", ".join(f"{n} {x:+.2e}" for n, x in zip(names, RES[key][0])))
        print("    M(0.005) - M(0.01): " + ", ".join(f"{n} {E.read(n, EPS_A)['M'] - E.read(n, EPS_A, H2[0])['M']:+.2e}" for n in names))
    except Exception as ex:
        print(f"    not computable: {ex!r}")

    print("\n== Post hoc (gates nothing): V3's procedure refitted including the new members (descriptions on points that include the tested ones), eps = 1e-2")
    train = bl.FIT
    for lab, tr in (("14 + X + new (20)", train + bl.XN + names), ("14 + X + Y + new (23)", train + bl.XN + ynames + tuple(n for n in names if n not in ynames))):
        Pq = {n: E.read(n, EPS_B) for n in (REF,) + tr}
        Pq3 = bl.apply_offsets(Pq, **bl.offsets_of(Pq[REF]))
        Rr = E.fit_pred(Pq3, tr, tr[:1], M0)
        print(f"    {lab}: (a, b, c) = {', '.join(f'{x:+.4f}' for x in Rr['co'])}; in-sample max {np.max(np.abs(Rr['ins'])):.2e}, leave-one-out max {np.max(np.abs(Rr['loo'])):.2e}; in-sample at the new members: "
              + ", ".join(f"{n} {Rr['ins'][tr.index(n)]:+.2e}" for n in names if n in tr))
    print("\n== Post hoc (gates nothing): where the leverage reaches 1.0 in the two designs: at each gamma_1 the rdot_th' (B = 0's offset subtracted) outside which L > 1 (L = a^T G a, a = (gamma_1, gamma_1^2, rdot_th'))")
    for lab, G_ in (("fourteen-point", G14), ("seventeen-point", G17)):
        rows = []
        for g_ in (0.012, 0.048, 0.075, 0.10, 0.12):
            c2 = G_[2, 2]
            c1 = 2 * (G_[0, 2] * g_ + G_[1, 2] * g_ ** 2)
            c0 = float(np.array([g_, g_ ** 2]) @ G_[:2, :2] @ np.array([g_, g_ ** 2])) - 1.0
            disc = c1 ** 2 - 4 * c2 * c0
            rows.append(f"gamma_1 {g_:.3f}: " + (f"L > 1 outside [{(-c1 - disc ** 0.5) / (2 * c2):+.2e}, {(-c1 + disc ** 0.5) / (2 * c2):+.2e}]" if disc >= 0 else "L > 1 at every rdot_th'"))
        print(f"    {lab}: " + "; ".join(rows))
    if rn:
        print(f"\n== Post hoc (gates nothing): a second roundoff realization of the new members at h = {H:g} (p*_h bisected from another bracket, 0.98 to 1.02 of the record's p*_h), {rn}")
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
                res_r = bl.resid(f, {nm + "_rn": q}, (nm + "_rn",))[0][0]
                row.append(f"{key} {res_r:+.2e} ({res_r - RES[key][0][i]:+.1e})")
            print(f"    {nm}: p*_h difference {e2['p']['ps'] - okD[(nm, H)]['p']['ps']:+.1e}; M(rn) - M {q1['M'] - P1[nm]['M']:+.1e}; M - predicted (change): " + "; ".join(row))
    return finish(t0)


def main():
    global MUT, PART
    argv = sys.argv[1:]
    cmd = argv[0] if argv else "help"
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    PART = opts.get("part", "record")
    npath = setup(opts.get("raw", "~/raw333/r"), opts.get("out", "~/out333/raw/I333-negative-mass-sprite1"))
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
    import platform
    import numba as nb
    print(f"settled_mass_route7.py {cmd} {opts}: numba {nb.__version__}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, mutation {MUT}, root {ROOT} ({npath} paths reassigned), {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "freeze":
        sys.exit(freeze_cmd())
    elif cmd == "select":
        sys.exit(0 if select_cmd() is not None else 1)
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
        sys.exit(analyze_cmd(opts.get("rn")))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
