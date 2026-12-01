#!/usr/bin/env python
"""#502: follow the two growing l = 2 zeros of #6's polar determinant D(s) (s1 = 9.93e-5 + 0.0191i and s2 = 6.89e-7 + 0.2155i at
alpha_0 = 1.30, found in #366) down #6's family alpha_0 = 1.25, 1.20, 1.15, 1.10, find where Re s changes sign, and tabulate kappa_eff - kappa_c
(#6) at small gamma on the same five stars.  Imports compact_polar.py and compact_polar_zero366.py unchanged (secant and the starts are #366's).

    python compact_polar_track502.py root   [--alpha=1.30] [--l=2] [--start=1e-4+0.019068j] [--mutate=wrong_l]
    python compact_polar_track502.py track  --zero=s1|s2 [--alphas=1.30,1.25,1.20,1.15,1.10] [--variants=v8|none] [--out=F.json]
                                            [--plant=P1|P2|P3] [--mutate=NAME]
    python compact_polar_track502.py kappa  [--alphas=1.10,1.15,1.20,1.25,1.30] [--l=2] [--out=F.json] [--mutate=NAME]
    python compact_polar_track502.py boxes  --tracks=F1.json,F2.json [--out=lists/boxes.txt]      (winding2 job lines from tracked roots)
    python compact_polar_track502.py report --tracks=F1.json,F2.json [--kappa=K.json]              (class, bracket, checks)

Stars: the T10 star (BVP tolerance 1e-10) of compact_polar.make_star from I6-mac/stars/snap (env CP_SNAP).  Every number is numerical evidence;
the solver is #6's polar_solver, so none of this is independent of #366.

Method.  track: at each star (alpha descending) secant (compact_polar_zero366.secant, start s_prev and s_prev(1 + 1e-6), at most 40 steps) from the
previous star's root; the root is accepted if |D| <= BAR_D, the last step <= BAR_STEP and the jump |s - s_prev| <= BAR_JUMP, else the zero is "lost" there
and not followed further.  variants v8: the root again, started at the base root, under #6's five convergence variants (compact_polar.VARIANTS) and
with the Zerilli start moved 2, 4 and 8 times farther out (#366).  class of a star: growing if Re s > 0 under all 8, decaying if < 0 under all 8, else
undetermined; bracket: the adjacent pair of stars between which the class changes from growing to something else.
Planted (--plant): D(s) is multiplied by (s - p(alpha)), p known (PLANTS); the zero p is tracked through the same code.
Mutations (each makes one check fire, effects in RAW/README.md): wrong_l, star_shift, secant_cap, track_offset, no_jump_check, variant_noop,
sign_flip, bracket_shift, box_swap, kappa_l3, kappa_star, kappa_ident.
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar as CP                                # noqa: E402
import compact_polar_zero366 as Z                         # noqa: E402
sys.argv = sys_argv

ALPHAS = [1.30, 1.25, 1.20, 1.15, 1.10]
BAR_D = 1e-8              # |D| at an accepted root (#366's roots: <= 2.5e-9)
BAR_STEP = 1e-10          # last secant step at an accepted root (#366's s2 has |D| 2.5e-9 at the noise floor, 4e-11 in location)
BAR_JUMP = 0.05           # |s - s_prev| between adjacent stars: a quarter of |s1 - s2| = 0.196 at alpha_0 = 1.30
BAR_SPREAD = 1e-8         # max |s_variant - s_base| over the 8 variants (#366 at 1.30: <= 2.5e-10)
BAR_PLANT = 1e-9          # planted root recovered, absolute
PLANT_OFFSET = 2e-4 * (1 + 1j)   # the planted start is this far (2.8e-4, a quarter of the basin of D's zeros) from p(alpha_0 = 1.30)
BAR_ID = CP.ID_TOL        # kappa_eff - kappa_c = s^2/(q_int - g), absolute (#6's ID_TOL, 1e-7)
BAR_REPRO = CP.CTRL_K     # #6's stored kappa table reproduced, relative (#6's CTRL_K, 1e-6)
BAR_W = 1e-6              # star identity: w against follow.jsonl
KGAMMA = CP.KGRID[:14]    # gamma from 1e-4 to 4.8e-2: covers the sign change of kappa_eff - kappa_c (4.4e-3 to 7.1e-3 at 1.30)
REF = {                   # #366's printed base-variant roots at alpha_0 = 1.30 (compact_polar_zero366_output.txt)
    "s1": complex(9.9268143423e-05, 1.906807305621e-02),
    "s2": complex(6.8925299932e-07, 2.154687552305e-01),
}
START = {"s1": Z.STARTS[0], "s2": Z.STARTS[1]}
BAR_REF = 1e-12           # T1: the 1.30 root against REF
# planted zeros p(alpha): P1 crosses Re = 0 at alpha = 1.17 (between 1.15 and 1.20), P2 stays positive, P3 jumps away below 1.20
PLANTS = {
    "P1": lambda a: complex(4e-4 * (a - 1.17) / 0.13, 0.11),
    "P2": lambda a: complex(5e-4 - 1e-3 * (1.30 - a), 0.14),
    "P3": lambda a: complex(2e-4, 0.11 if a > 1.2 - 1e-9 else 0.30),
}
R502 = os.environ.get("R502", os.path.expanduser("~/Source/negative-mass-raw/I502-rpi5"))
W_RE = re.compile(r"winding = ([+-][0-9.]+)")
D_RE = re.compile(r"difference ([+-][0-9.]+)")
FOLLOW = os.path.join(CP.SNAP, "..", "follow.jsonl")


def say(*a):
    print(*a, flush=True)


class Logged:
    """P.D with an optional planted factor; records every (s, D) the secant asks for."""

    def __init__(self, P, factor=None):
        self.P, self.factor, self.log = P, factor, []

    def D(self, s):
        d = self.P.D(s)
        if self.factor is not None:
            d = d * self.factor(s)
        self.log.append((complex(s), complex(d)))
        return d


def star_spec(a, mutate):
    if mutate == "star_shift":                        # the neighbouring snapshot, one step up (down at the top)
        a = round(a + 0.05, 2) if a < 1.299 else round(a - 0.05, 2)
    return f"a{a:.2f}"


def star_identity(a, st, ac):
    """snapshot alpha_c equals the label, and w equals #6's follow.jsonl row (a target row of the follow)"""
    rows = [json.loads(x) for x in open(FOLLOW)]
    row = min(rows, key=lambda r: abs(r["alpha_c"] - a))
    return dict(ac=float(ac), dac=abs(float(ac) - a), w=float(st.w), dw=abs(float(st.w) - row["w"]), row_alpha=row["alpha_c"],
                ok=bool(abs(float(ac) - a) < 1e-9 and abs(float(st.w) - row["w"]) <= BAR_W and abs(row["alpha_c"] - a) < 1e-9))


def new_problem(spec, l, v=None, zfac=None):
    """P for a star under one of #6's variants (v: a dict of CP.VARIANTS) or with the Zerilli start x zfac (#366's lambda)"""
    v = dict(v or {})
    rf = v.pop("rfac", 1.0)
    v.setdefault("rtol", CP.RTOL)
    v.setdefault("phi_cut", CP.PHICUT)
    st = CP.make_star(spec, 1e-10, rf)[0]
    P = CP.problem(st, l, **v)
    if zfac is not None:
        zq = P.zerilli_q
        P.zerilli_q = (lambda zq_, zf: (lambda s, r_start=None: zq_(s, r_start=P.rm + zf * (40.0 + 20.0 * l) / abs(s) + 50.0)))(zq, zfac)
    return P, st, v


def find_root(P, s0, factor=None, nmax=40, steps=None):
    """#366's secant; returns (s, |D(s)|, last step, evaluations); steps, if a list, receives every step length"""
    W = Logged(P, factor)
    try:
        z, r = Z.secant(W, s0, nmax=nmax)
    except (ArithmeticError, ValueError, RuntimeError) as e:     # a failed integration or a zero division counts as a lost root
        say(f"    secant raised {type(e).__name__}: {e}")
        return complex("nan+nanj"), float("inf"), float("inf"), len(W.log)
    last = abs(W.log[-1][0] - W.log[-2][0]) if len(W.log) > 1 else float("inf")
    if steps is not None:
        steps.extend(abs(b[0] - a[0]) for a, b in zip(W.log[:-1], W.log[1:]))
    return z, float(r), float(last), len(W.log)


def accept(z, r, last, jump, mutate):
    return bool(r <= BAR_D and last <= BAR_STEP and (jump <= BAR_JUMP or mutate == "no_jump_check"))


VAR_LIST = [("v:" + k, dict(v=v)) for k, v in CP.VARIANTS.items()] + [(f"zerilli x{z:g}", dict(zfac=z)) for z in (2.0, 4.0, 8.0)]


def run_variants(spec, l, s_base, mutate):
    out = []
    for name, kw in VAR_LIST:
        if mutate == "variant_noop":
            kw = {}
        t = time.time()
        P, st, v = new_problem(spec, l, **kw)
        z, r, last, n = find_root(P, s_base)
        out.append(dict(name=name, s=[z.real, z.imag], absD=r, last=last, nD=n, r_m=float(P.rm), R=float(st.R), rtol=v["rtol"],
                        phi_cut=v["phi_cut"], r0=float(P.r0), sec=time.time() - t))
        say(f"    {name:16s}: s = {z.real:+.10e} {z.imag:+.12e}i  |D| {r:.1e}  last {last:.1e}  r_m {P.rm:.2f} R {st.R:.1f} r0 {P.r0:g}  ({time.time() - t:.0f} s)")
    return out


def classify(base, variants, mutate=None):
    res = [base[0]] + [v["s"][0] for v in variants]
    res = [-x for x in res] if mutate == "sign_flip" else res
    spread = max(abs(complex(*v["s"]) - complex(*base)) for v in variants) if variants else None
    cls = "growing" if min(res) > 0 else "decaying" if max(res) < 0 else "undetermined"
    return cls, spread


def cmd_root(a):
    l = 3 if a.mutate == "wrong_l" else a.l
    spec = f"a{a.alpha:.2f}"
    P, st, v = new_problem(spec, l)
    s0 = complex(a.start) if a.start else START["s1"]
    t = time.time()
    steps = []
    z, r, last, n = find_root(P, s0, steps=steps)
    d = {"s1": abs(z - REF["s1"]), "s2": abs(z - REF["s2"])}
    say(f"root alpha_0 = {a.alpha}, l = {l}, start {s0}: s = {z.real:+.10e} {z.imag:+.12e}i  |D| {r:.1e}  last step {last:.1e}  evals {n}  ({time.time() - t:.1f} s)")
    say("  step lengths " + " ".join(f"{x:.1e}" for x in steps))
    ref = "s2" if (a.start and complex(a.start) == START["s2"]) else "s1"
    ok = d[ref] <= BAR_REF
    say(f"  distance to #366's s1 {d['s1']:.2e}, to s2 {d['s2']:.2e}  (bar {BAR_REF:g} on {ref}): {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_track(a):
    l = a.l
    alphas = [float(x) for x in a.alphas.split(",")]
    plant = PLANTS[a.plant] if a.plant else None
    s_prev = plant(alphas[0]) + PLANT_OFFSET if plant else START[a.zero]     # the planted start is off the zero, the real start is #366's
    start = s_prev
    res = dict(zero=a.zero if not plant else a.plant, l=l, plant=a.plant, mutate=a.mutate, start=[start.real, start.imag], stars=[], lost_at=None)
    for k, al in enumerate(alphas):
        spec = star_spec(al, a.mutate)
        st, ac = CP.make_star(spec, 1e-10)
        ident = star_identity(al, st, ac)
        P = CP.problem(st, l, rtol=CP.RTOL, phi_cut=CP.PHICUT)
        factor = (lambda s, p=plant(al): s - p) if plant else None
        s0 = s_prev + (0.01j if a.mutate == "track_offset" else 0)
        t = time.time()
        z, r, last, n = find_root(P, s0, factor, nmax=2 if a.mutate == "secant_cap" else 40)
        jump = abs(z - s_prev) if k else abs(z - start)
        ok = accept(z, r, last, jump, a.mutate)
        rec = dict(alpha=al, spec=spec, ident=ident, s=[z.real, z.imag], absD=r, last=last, nD=n, jump=float(jump), r_m=float(P.rm), ok=ok,
                   prev=[s_prev.real, s_prev.imag], sec=time.time() - t)
        if plant:
            p = plant(al)
            rec.update(p=[p.real, p.imag], err=float(abs(z - p)))
        if k == 0 and not plant:
            rec["dref"] = float(abs(z - REF[a.zero]))
        say(f"alpha_0 = {al:.2f} ({spec}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {r:.1e}  last {last:.1e}  jump {jump:.2e}  evals {n}  r_m {P.rm:.2f}  "
            f"ident {'ok' if ident['ok'] else 'FAIL'} (dac {ident['dac']:.1e}, dw {ident['dw']:.1e})  {'ACCEPTED' if ok else 'LOST'}  ({time.time() - t:.0f} s)"
            + (f"  planted p = {p.real:+.6e}{p.imag:+.4f}i, error {abs(z - p):.2e}" if plant else ""))
        if ok and a.variants == "v8" and not plant:
            rec["variants"] = run_variants(spec, l, z, a.mutate)
            rec["class"], rec["spread"] = classify(rec["s"], rec["variants"], a.mutate)
            say(f"  class {rec['class']}, spread over the 8 {rec['spread']:.2e} (bar {BAR_SPREAD:g})")
        else:
            rec["class"] = ("growing" if (-z.real if a.mutate == "sign_flip" else z.real) > 0 else "decaying") if ok else "lost"
        res["stars"].append(rec)
        if not ok:
            res["lost_at"] = al
            break
        s_prev = z
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)
    res["bracket"] = bracket(res["stars"], a.mutate)
    res["changes"] = class_changes(res["stars"])
    say(f"bracket of the Re s sign change (alpha_hi growing, alpha_lo not): {res['bracket']}; all class changes {res['changes']}")
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    return 0


def bracket(stars, mutate=None):
    """the adjacent pair (alpha_hi, alpha_lo) with class growing at alpha_hi and not growing at alpha_lo; None if the class never changes"""
    for s1, s2 in zip(stars[:-1], stars[1:]):
        if s1["class"] == "growing" and s2["class"] not in ("growing", "lost"):      # a lost star has no class
            return (s1["alpha"], s2["alpha"] + (0.05 if mutate == "bracket_shift" else 0.0))
    return None


def class_changes(stars):
    """every adjacent pair of followed stars (both not lost) whose class differs, as (alpha_hi, class_hi, alpha_lo, class_lo)"""
    return [(a["alpha"], a["class"], b["alpha"], b["class"]) for a, b in zip(stars[:-1], stars[1:])
            if "lost" not in (a["class"], b["class"]) and a["class"] != b["class"]]


# ---------------------------------------------------------------------------------------------------------------
# kappa_eff - kappa_c at small gamma
# ---------------------------------------------------------------------------------------------------------------
def cmd_kappa(a):
    l = 3 if a.mutate == "kappa_l3" else a.l
    gN, gxN, VN, kc, defect = CP.kappa_funcs(l)
    res = dict(l=l, mutate=a.mutate, stars=[])
    for al in [float(x) for x in a.alphas.split(",")]:
        spec = f"a{al:.2f}" if a.mutate != "kappa_star" else f"a{(al + 0.05 if al < 1.299 else al - 0.05):.2f}"
        st, ac = CP.make_star(spec, 1e-10)
        P = CP.problem(st, l, rtol=CP.RTOL, phi_cut=CP.PHICUT)
        Mabs = abs(P.Mext)
        R = P.rm / Mabs
        Gc, Gxc, Vc = float(gN(R)), float(gxN(R)), float(VN(R))
        rows = []
        for gam in KGAMMA:
            zz, sv = P.interior_zerilli(gam)
            fm = 1 - 2 * P.Mext / P.rm
            q_int = fm * zz[1] / zz[0] * Mabs
            q_ext = P.zerilli_q(gam) * Mabs
            sM = gam * Mabs
            kap = lambda q: ((sM * sM + Vc - Gxc) - Gc * q) / (q - Gc)         # noqa: E731
            ki, ke = kap(q_int), kap(q_ext)
            rows.append(dict(gamma=float(gam), q_int=float(q_int), q_ext=float(q_ext), kappa_eff=float(ki), kappa_ext=float(ke), kappa_c=float(kc(R)),
                             diff=float(ki - kc(R)), ident=float(sM * sM / ((q_ext if a.mutate == 'kappa_ident' else q_int) - Gc)), eff_minus_ext=float(ki - ke)))
        neg = [r["gamma"] for r in rows if r["diff"] < 0]
        say(f"alpha_0 = {al:.2f} ({spec}) l = {l}: R = {R:.3f} r_m = {P.rm:.2f}  kappa_eff - kappa_c at gamma 1e-4: {rows[0]['diff']:+.3e}; negative at {len(neg)} of {len(rows)} gamma"
            + (f" (up to {max(neg):.3e})" if neg else "") + f"; min(kappa_eff - kappa_ext) {min(r['eff_minus_ext'] for r in rows):+.3e}")
        res["stars"].append(dict(alpha=al, spec=spec, R=float(R), r_m=float(P.rm), rows=rows))
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)
    return 0


# ---------------------------------------------------------------------------------------------------------------
# winding2 boxes from tracked roots
# ---------------------------------------------------------------------------------------------------------------
BOX_MIN_RE = 1e-5         # a side box (edge at Re s = 0) is run only if |Re s*| >= this: #366's n1 box, edge 7e-7 from a zero, failed on resolution


def boxes(track, sb_all=False, prefix="", nd=2):
    """job lines (name|command) of winding2 --star= boxes: CB (continuity: encloses the root and the previous root, expected 1), at the two stars
    that bracket the sign change also SB_R = [0, X] and SB_L = [-X, 0] (X = max(4|Re s*|, 1e-4), Im s* +- 1e-3; expected 1 in R iff growing, in L iff decaying)."""
    jobs = []
    tag = prefix + track["zero"]
    br = track.get("bracket")
    for st in track["stars"]:
        if not st["ok"]:
            continue
        al, spec = st["alpha"], st["spec"]
        x, y = st["s"]
        xp, yp = st["prev"]
        M = max(abs(x), abs(xp))
        m = max(2 * M, 2e-5)
        h = max(2 * abs(y - yp), 1e-3)
        x0, x1 = min(x, xp) - m, max(x, xp) + m
        y0, y1 = min(y, yp) - h, max(y, yp) + h
        px, py = x0 + 0.25 * (x1 - x0), y1 - 0.25 * (y1 - y0)
        jobs.append((f"{tag}_a{al:.{nd}f}_CB", f"$PY -u $NR/winding2.py 2 {x0:.6e} {x1:.6e} {y1:.6f} --y0={y0:.6f} --star={spec} --plant={px:.6e},{py:.6f} --cachedir=$R502/cache"))
        if (sb_all or (br and al in br)) and abs(x) >= BOX_MIN_RE:
            X = max(4 * abs(x), 1e-4)
            yl, yh = y - 1e-3, y + 1e-3
            for side, (xa, xb), (qx) in (("R", (0.0, X), 0.5 * X), ("L", (-X, 0.0), -0.5 * X)):
                jobs.append((f"{tag}_a{al:.{nd}f}_SB{side}", f"$PY -u $NR/winding2.py 2 {xa:.6e} {xb:.6e} {yh:.6f} --y0={yl:.6f} --star={spec} "
                                                         f"--plant={qx:.6e},{y + 0.5e-3:.6f} --cachedir=$R502/cache"))
    return jobs


def cmd_boxes(a):
    lines = []
    for f in a.tracks.split(","):
        for name, cmd in boxes(json.load(open(f)), a.sb_all, a.prefix, a.digits):
            lines.append(f"{name}|{cmd}")
    txt = "\n".join(lines) + "\n"
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------------------------------------------
STORED = os.path.join(CP.RAW, "data")


def live_variants(st):
    """each of #6's variants changed its own parameter against the base (liveness of the variant stage); returns the failures"""
    vs = {v["name"]: v for v in st["variants"]}
    base = vs["v:base"]
    bad = []
    if not abs(vs["v:phi_cut 1e-12"]["r_m"] - base["r_m"]) > 1.0:
        bad.append("phi_cut: r_m unchanged")
    if not abs(vs["v:R x1.25"]["R"] / base["R"] - 1.25) < 1e-6:
        bad.append("R x1.25: R unchanged")
    if not vs["v:rtol 1e-12"]["rtol"] == 1e-12:
        bad.append("rtol: unchanged")
    if not abs(vs["v:r0 = 3e-3"]["r0"] - 3e-3) < 1e-12:
        bad.append("r0: unchanged")
    return bad


def checks_track(tr):
    """T1 (alpha_0 = 1.30 reproduces #366), T2 (star identity), T3 (root quality: accepted or lost), T4 (variants), T6 (planted)"""
    out = []
    st = tr["stars"]
    if tr["plant"]:
        errs = [x["err"] for x in st if x["ok"]]
        expect = {"P1": dict(bracket=[1.20, 1.15], lost=None, n=5), "P2": dict(bracket=None, lost=None, n=5), "P3": dict(bracket=None, lost=1.15, n=4)}[tr["plant"]]
        br = list(tr["bracket"]) if tr.get("bracket") else None
        out.append((f"T6 {tr['plant']} recovered", bool(errs) and max(errs) <= BAR_PLANT and len(st) == expect["n"], f"max error {max(errs) if errs else float('nan'):.2e} (bar {BAR_PLANT:g}), {len(st)} stars"))
        out.append((f"T6 {tr['plant']} bracket", br == expect["bracket"] and tr["lost_at"] == expect["lost"], f"bracket {br} (expected {expect['bracket']}), lost at {tr['lost_at']} (expected {expect['lost']})"))
        out.append((f"T2 {tr['plant']} star identity", all(x["ident"]["ok"] for x in st), "dac max %.1e" % max(x["ident"]["dac"] for x in st)))
        return out
    out.append((f"T1 {tr['zero']} 1.30 root", st[0].get("dref", 1.0) <= BAR_REF, f"|s - s_366| = {st[0].get('dref', float('nan')):.2e} (bar {BAR_REF:g})"))
    out.append((f"T2 {tr['zero']} star identity", all(x["ident"]["ok"] for x in st), "dac max %.1e, dw max %.1e" % (max(x["ident"]["dac"] for x in st), max(x["ident"]["dw"] for x in st))))
    out.append((f"T3 {tr['zero']} followed at every star", tr["lost_at"] is None, f"lost at {tr['lost_at']}" if tr["lost_at"] else "all accepted"))
    for x in st:
        if "variants" in x:
            sp = x["spread"]
            vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in x["variants"] if not (v["absD"] <= BAR_D and v["last"] <= BAR_STEP)]
            lv = live_variants(x)
            out.append((f"T4 {tr['zero']} {x['alpha']:.2f} variants", sp <= BAR_SPREAD and not vb and not lv,
                        f"spread {sp:.2e} (bar {BAR_SPREAD:g}), {len(vb)} variant roots miss the root bars, liveness failures {lv}, class {x['class']}"))
    return out


def checks_kappa(k):
    out = []
    for st in k["stars"]:
        al = st["alpha"]
        idmax = max(abs(r["diff"] - r["ident"]) for r in st["rows"])
        out.append((f"K1 {al:.2f} identity", idmax <= BAR_ID, f"max |kappa_eff - kappa_c - s^2/(q_int - g)| {idmax:.1e} (bar {BAR_ID:g})"))
        f = os.path.join(STORED, f"kappa_a{al:.2f}_l{k['l'] if not k['mutate'] else 2}.csv")
        if os.path.exists(f):
            tab = np.genfromtxt(f, delimiter=",", names=True)
            err = 0.0
            for r, row in zip(st["rows"], tab):
                if abs(r["gamma"] - row["gamma"]) > 1e-9 * row["gamma"]:
                    err = float("inf")
                for key, col in (("q_int", "q_int"), ("q_ext", "q_ext"), ("kappa_eff", "kappa_eff"), ("kappa_ext", "kappa_ext"), ("ident", "identity")):
                    err = max(err, abs(r[key] - row[col]) / abs(row[col]))
            out.append((f"K2 {al:.2f} reproduces #6's stored table", err <= BAR_REPRO, f"max relative difference {err:.1e} over {len(st['rows'])} gamma (bar {BAR_REPRO:g}), file {os.path.basename(f)}"))
    return out


def cmd_report(a):
    allc = []
    for f in a.tracks.split(",") if a.tracks else []:
        tr = json.load(open(f))
        say(f"== {tr['zero']} (plant {tr['plant']}, mutate {tr['mutate']}), l = {tr['l']}, start {complex(*tr['start'])}")
        say(f"{'alpha_0':>8} {'Re s':>16} {'Im s':>17} {'|D|':>8} {'jump':>9} {'class':>13} {'spread':>9}  ident")
        for st in tr["stars"]:
            sp = st.get("spread")
            say(f"{st['alpha']:8.2f} {st['s'][0]:+16.9e} {st['s'][1]:+17.12f} {st['absD']:8.1e} {st['jump']:9.2e} {st['class']:>13} "
                f"{('%9.2e' % sp) if sp is not None else '        -'}  {'ok' if st['ident']['ok'] else 'FAIL'}")
        say(f"lost at {tr['lost_at']}; bracket {tr.get('bracket')}")
        allc += checks_track(tr)
    if a.kappa:
        k = json.load(open(a.kappa))
        say(f"== kappa_eff - kappa_c, l = {k['l']} (mutate {k['mutate']})")
        for st in k["stars"]:
            neg = [r["gamma"] for r in st["rows"] if r["diff"] < 0]
            say(f"  alpha_0 {st['alpha']:.2f}: gamma 1e-4 {st['rows'][0]['diff']:+.3e}, negative at {len(neg)} of {len(st['rows'])}" + (f" up to {max(neg):.3e}" if neg else ""))
        allc += checks_kappa(k)
    for name, ok, msg in allc:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in allc)
    say(f"{len(allc) - bad} of {len(allc)} checks pass")
    return 1 if bad else 0


def cmd_boxcheck(a):
    """T5: read the winding2 logs of the jobs `boxes` made for these tracks; CB expects 1, SBR 1 iff the star's class is growing, SBL 1 iff decaying;
    every box's planted difference is 1; rc 0.  --mutate=box_swap swaps the SBR and SBL expectations."""
    out = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        cls = {st["spec"]: st["class"] for st in tr["stars"]}
        for name, cmd in boxes(tr, a.sb_all, a.prefix, a.digits):
            spec = re.search(r"--star=(\S+)", cmd).group(1)
            kind = name.rsplit("_", 1)[1]
            c = cls[spec]
            exp = {"CB": 1, "SBR": 1 if c == "growing" else 0, "SBL": 1 if c == "decaying" else 0}[kind]
            if a.mutate == "box_swap" and kind in ("SBR", "SBL"):
                exp = 1 - exp
            logf, rcf = os.path.join(R502, "logs", name + ".log"), os.path.join(R502, "done", name + ".rc")
            if not (os.path.exists(logf) and os.path.exists(rcf)):
                out.append((f"T5 {name}", False, "NOT RUN"))
                continue
            txt = open(logf).read()
            w, d = W_RE.findall(txt), D_RE.findall(txt)
            rc = open(rcf).read().strip()
            if not w or not d:
                out.append((f"T5 {name}", False, f"no RESULT/PLANTED line, rc {rc}"))
                continue
            w, d = float(w[-1]), float(d[-1])
            ok = abs(w - exp) <= 0.05 and abs(d - 1) <= 0.05 and rc == "0"
            out.append((f"T5 {name}", ok, f"winding {w:+.4f} (expected {exp}, class {c}), planted difference {d:+.4f} (expected 1), rc {rc}"))
        br = tr.get("bracket")
        for st in tr["stars"]:
            if br and st["alpha"] in br and abs(st["s"][0]) < BOX_MIN_RE:
                say(f"note {tr['zero']} {st['alpha']:.2f}: |Re s| = {abs(st['s'][0]):.2e} < {BOX_MIN_RE:g}, no side boxes (an edge at Re s = 0 would pass inside the resolution of the count)")
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} box checks pass")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("root")
    r.add_argument("--alpha", type=float, default=1.30)
    r.add_argument("--l", type=int, default=2)
    r.add_argument("--start", default=None)
    r.add_argument("--mutate", default=None)
    t = sp.add_parser("track")
    t.add_argument("--zero", default="s1", choices=["s1", "s2"])
    t.add_argument("--alphas", default=",".join(f"{x:.2f}" for x in ALPHAS))
    t.add_argument("--l", type=int, default=2)
    t.add_argument("--variants", default="v8", choices=["v8", "none"])
    t.add_argument("--plant", default=None, choices=[None] + list(PLANTS))
    t.add_argument("--out", default=None)
    t.add_argument("--mutate", default=None)
    k = sp.add_parser("kappa")
    k.add_argument("--alphas", default="1.10,1.15,1.20,1.25,1.30")
    k.add_argument("--l", type=int, default=2)
    k.add_argument("--out", default=None)
    k.add_argument("--mutate", default=None)
    b = sp.add_parser("boxes")
    b.add_argument("--tracks", required=True)
    b.add_argument("--sb-all", dest="sb_all", action="store_true", help="side boxes at every star with |Re s| >= 1e-5 (dev), not only at bracket stars")
    b.add_argument("--prefix", default="", help="job-name prefix (dev runs use dev_ so they never collide with a run of record)")
    b.add_argument("--digits", type=int, default=2, help="decimals of alpha_0 in the job names (4 for the stars of the fine part)")
    b.add_argument("--out", default=None)
    c = sp.add_parser("boxcheck")
    c.add_argument("--tracks", required=True)
    c.add_argument("--sb-all", dest="sb_all", action="store_true")
    c.add_argument("--prefix", default="")
    c.add_argument("--digits", type=int, default=2)
    c.add_argument("--mutate", default=None)
    p = sp.add_parser("report")
    p.add_argument("--tracks", default=None)
    p.add_argument("--kappa", default=None)
    a = ap.parse_args()
    return {"root": cmd_root, "track": cmd_track, "kappa": cmd_kappa, "boxes": cmd_boxes, "boxcheck": cmd_boxcheck, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
