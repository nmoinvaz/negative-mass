#!/usr/bin/env python
"""#527: s1's crossing of the cut Re s = 0 near alpha_0 = 1.01265, and the strip 1e-6 <= Re s <= 1e-4 at 1.0125, 1.0122, 1.0119.

Imports #520's scripts (compact_polar_branch520_proj, which imports compact_polar_branch520) unchanged.  Two additions:
  - star names with five decimals: alpha_0 = 1.01265 is labeled "a1.01265" (the frozen code formats every label with .4f, which would build and load the 1.0126 or 1.0127 star);
  - the subcommands below.  Any other subcommand (track, report, kmin, xcheck, ...) is compact_polar_branch520's, run with env BRANCH520_HISTORY = runs/hist527.json.
Environment: scripts/env527.sh of the raw folder (R527, R520 = R517 = R527, CP_SNAP, NR).

  merge                      runs/hist527.json: #520's four accepted roots at alpha_0 = 1.0150, 1.0137, 1.0131, 1.0128, with the sha256 of the files they come from
  star [--mutate=star_label] builds the star alpha_0 = 1.01265 and checks S0 (its w against the cubic through w at 1.0131, 1.0128, 1.0125, 1.0122) and S0b (its alpha_c)
  plant --case=pos|neg       planted restart at 1.01265: a planted zero with Re p = +-3e-5, the cubic predictor missing it by 2.15e-4 (the leave-one-out miss at 1.0128)
  strips                     writes the strip box commands (lists file) with the planted zero at Re s = 5e-6
  stripcheck [--dev]         reads the strip logs: S-checks (--dev: the development box devbox_a1.0119, outside the strips)
  pc --track=FILE            the positive control box of the strip, by rule, from the root at 1.01265
  edge                       development only: D along the strip's left edge (time per evaluation, phase per step), no winding count
  bracket --track=FILE       sign of Re s of the 1.01265 root and the bracket of the crossing it leaves
"""
import argparse
import fcntl
import hashlib
import json
import os
import pickle
import re
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R527 = os.environ.get("R527") or os.path.expanduser("~/Source/negative-mass-raw/I527-rpi5")
os.environ["R527"] = R527
os.environ["R520"] = R527
os.environ["R517"] = R527
HIST_JSON = os.path.join(R527, "runs", "hist527.json")
if os.path.exists(HIST_JSON):
    os.environ.setdefault("BRANCH520_HISTORY", HIST_JSON)

import compact_polar_branch520_proj as PJ            # noqa: E402,F401
import compact_polar_branch520 as B                  # noqa: E402

R, D, O, F, T, CP, say = B.R, B.D, B.O, B.F, B.T, B.CP, B.say
PF = D.PF

A0 = 1.01265                                         # the star
ANCH = 1.0128                                        # the anchor (#520's last accepted star above it)
HIST_ALPHAS = (1.0150, 1.0137, 1.0131, 1.0128)
STRIP_ALPHAS = (1.0125, 1.0122, 1.0119)
# #520's q_ boxes' Im range at each strip star (their lowest corner is 0.0016 above the branch height 1 - w)
STRIP_Y = {1.0125: (0.312448, 0.329616), 1.0122: (0.316572, 0.332014), 1.0119: (0.320059, 0.334505)}
STRIP_X0, STRIP_X1, STRIP_PX = 1e-6, 1e-4, 5e-6
PLANT_RE, PLANT_DIM, PLANT_MISS = 3e-5, 0.006, complex(-2.1e-4, 5e-5)
W_BAR = 1e-8                                         # the winding run re-solves the snapshot at BVP tolerance 1e-10 (dev box: 9.4e-11); the next star below differs by 6.4e-3
S0_BAR = 1e-6                                        # w at 1.01265 against the cubic through the four stars below it; a label off by 5e-5 moves w by 1e-3
MUTATE = None


def tag(a):
    """label of alpha_0 in star names: four decimals where alpha_0 has four (every star of #520), five otherwise"""
    return f"{a:.4f}" if abs(a * 1e4 - round(a * 1e4)) < 1e-6 else f"{a:.5f}"


def snap_path(snapdir, alpha0):
    return os.path.join(snapdir, f"star_a{tag(alpha0)}.npz")


def spec_of(a, mutate=None):
    return f"a{tag(a)}"


def follow_of(a):
    return os.path.join(F.STARS, "follow.jsonl") if F.is_node(a) else os.path.join(F.MID, f"a{tag(a)}", "follow.jsonl")


def ensure_star(a, snap=None, mid=None):
    """#512's ensure_star (walk down in alpha_c from the nearest snapshot above a, one step) with five-decimal labels.  Mutation star_label builds the star at round(a, 4)
    and files it under the label of a"""
    snap, mid = snap or CP.SNAP, mid or F.MID
    path = snap_path(snap, a)
    if os.path.exists(path):
        return
    os.makedirs(mid, exist_ok=True)
    with open(os.path.join(mid, ".lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        try:
            if os.path.exists(path):
                return
            above = sorted(float(f[6:-4]) for f in os.listdir(snap) if f.startswith("star_a") and f.endswith(".npz") and float(f[6:-4]) > a + 1e-9)
            if not above:
                raise RuntimeError(f"no snapshot above alpha_0 = {a} in {snap}")
            a0 = above[0]
            d = os.path.join(mid, f"a{tag(a)}")
            say(f"  building the star alpha_0 = {tag(a)} in {d}, walking down from {a0:.4f}")
            if os.path.exists(os.path.join(d, "follow.jsonl")):
                os.rename(os.path.join(d, "follow.jsonl"), os.path.join(d, f"follow.jsonl.old.{int(time.time())}"))
            guess, ac = PF.load_checkpoint(snap_path(snap, a0))
            st = PF.solve_lapse(ac, CP.EPS, guess, guess.R)
            goal = round(a, 4) if MUTATE == "star_label" else a
            D.walk_down(st, ac, [goal], lambda s, c, r: D.save_star(os.path.join(d, "snap"), s, c, r, os.path.join(d, "follow.jsonl")))
            shutil.copy(snap_path(os.path.join(d, "snap"), goal), path)
        finally:
            fcntl.flock(lk, fcntl.LOCK_UN)


CP.snap_path = snap_path
F.spec_of = spec_of
F.follow_of = follow_of
F.ensure_star = ensure_star


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def lagrange(pts, x):
    val = 0.0
    for i, (xi, yi) in enumerate(pts):
        w = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (x - xj) / (xi - xj)
        val += yi * w
    return val


# ---------------------------------------------------------------------------------------------------------------
# merge: the history of the step
# ---------------------------------------------------------------------------------------------------------------
SRC = {1.0150: "real_track.json", 1.0137: "real_track.json", 1.0131: "refine_track.json", 1.0128: "refine_track.json"}


def accepted_roots():
    out = {}
    for al, f in SRC.items():
        tr = json.load(open(os.path.join(R527, "runs", "src520", f)))
        st = [s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - al) < 1e-9]
        assert len(st) >= 1, (al, f)
        out[al] = (complex(*st[-1]["s"]), f)
    return out


def cmd_merge(a):
    acc = accepted_roots()
    stars = [dict(alpha=al, s=[z.real, z.imag], ok=True, source=f, source_sha256=sha(os.path.join(R527, "runs", "src520", f))) for al, (z, f) in sorted(acc.items())]
    json.dump(dict(note="the four accepted roots of #520's s1 at alpha_0 >= 1.0128 (the history of the step to 1.01265)", stars=stars), open(HIST_JSON, "w"), indent=1)
    for s in stars:
        say(f"alpha_0 = {s['alpha']:.4f}: s = {s['s'][0]:+.10e} {s['s'][1]:+.12e}i  from {s['source']}")
    return 0


def hist_roots():
    d = json.load(open(HIST_JSON))
    return [(s["alpha"], complex(*s["s"])) for s in d["stars"]]


# ---------------------------------------------------------------------------------------------------------------
# star: S0 and S0b
# ---------------------------------------------------------------------------------------------------------------
W_ALPHAS = (1.0131, 1.0128, 1.0125, 1.0122)


def w_of(snapdir, alpha):
    st, ac = CP.load_star(snapdir, alpha)
    return float(st.w), float(ac)


def cmd_star(a):
    """S0: w of the star built at 1.01265 against the cubic through w at #520's four stars around it (1.0131, 1.0128, 1.0125, 1.0122), within S0_BAR;
    S0b: the snapshot's alpha_c equals 1.01265 within 1e-9.  With --mutate=star_label the star is built at round(1.01265, 4) in a scratch folder and filed as 1.01265"""
    global MUTATE
    MUTATE = a.mutate
    snap, mid = CP.SNAP, F.MID
    if a.mutate:
        scratch = os.path.join(R527, "dev", f"star_{a.mutate}")
        os.makedirs(os.path.join(scratch, "snap"), exist_ok=True)
        for al in W_ALPHAS + (1.0137,):
            if not os.path.exists(snap_path(os.path.join(scratch, "snap"), al)):
                shutil.copy(snap_path(snap, al), snap_path(os.path.join(scratch, "snap"), al))
        snap, mid = os.path.join(scratch, "snap"), os.path.join(scratch, "mid")
    t = time.time()
    ensure_star(A0, snap, mid)
    ws = {al: w_of(snap, al) for al in W_ALPHAS}
    w0, ac0 = w_of(snap, A0)
    cub = lagrange([(al, ws[al][0]) for al in W_ALPHAS], A0)
    say(f"w at {tag(A0)} = {w0:.10f}, cubic through {W_ALPHAS} = {cub:.10f}, difference {w0 - cub:+.3e}, alpha_c of the snapshot {ac0:.12f}  ({time.time() - t:.0f} s)")
    out = [("S0 w of the star against the cubic through w at 1.0131, 1.0128, 1.0125, 1.0122", abs(w0 - cub) <= S0_BAR, f"|w - cubic| {abs(w0 - cub):.2e} (bar {S0_BAR:g})"),
           ("S0b alpha_c of the snapshot equals the label", abs(ac0 - A0) < 1e-9, f"|alpha_c - {A0}| {abs(ac0 - A0):.2e} (bar 1e-9)")]
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} star checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# plant: the planted restart
# ---------------------------------------------------------------------------------------------------------------
def make_plant(sgn):
    """p(alpha) = L(alpha) + c prod(alpha - alpha_i) + sh: L the cubic through the four real roots, so the cubic predictor through p at the four history alphas is L + sh
    and misses p(1.01265) by PLANT_MISS (the quartic term vanishes at the history alphas).  sh puts Re p(1.01265) at sgn 3e-5 and Im p 0.006 above the real zero's height"""
    hist = hist_roots()
    L = lambda x: lagrange(hist, x)
    quart = lambda x: np.prod([x - al for al, _ in hist])
    c = PLANT_MISS / quart(A0)
    base = L(A0) + PLANT_MISS
    sh = complex(sgn * PLANT_RE - base.real, PLANT_DIM)
    return lambda x: L(x) + c * quart(x) + sh


def plant_checks(rec, sgn, mutate, noscan=False):
    z, p = complex(*rec["s"]), complex(*rec["p"])
    sc = rec.get("scan") or {}
    if noscan:                                       # no scan: only the root, its sign, the star and the box
        x0, x1, y0, y1 = rec["box"]
        sh = 10 * (x1 - x0) if mutate == "box_off" else 0.0
        return [("PN1 the planted root is recovered from the offset start", rec["status"] == "converged" and rec["bars"] and abs(z - p) <= T.BAR_PLANT,
                 f"|s - p| {abs(z - p):.2e} (bar {T.BAR_PLANT:g}), status {rec['status']}, bars {rec['bars']}, start offset {abs(complex(*rec['prev']) - p):.2e}"),
                ("PN2 the sign of Re s is right", (z.real > 0) == ((-sgn if mutate == "plant_sign" else sgn) > 0), f"Re s {z.real:+.3e}, Re p {p.real:+.3e}, expected sign {'+' if sgn > 0 else '-'}"),
                ("PN3 the star is the one labeled", bool(rec["ident"]["ok"]), f"dac {rec['ident']['dac']:.1e}, dw {rec['ident']['dw']:.1e}"),
                ("PN4 the root lies inside the box that supplied the start", x0 + sh < z.real < x1 + sh and y0 < z.imag < y1, f"Re s {z.real:+.6e} in [{x0 + sh:.6e}, {x1 + sh:.6e}], Im s {z.imag:.8f} in [{y0:.6f}, {y1:.6f}]")]
    out = [("PR1 the planted root is recovered", rec["status"] == "converged" and rec["bars"] and abs(z - p) <= T.BAR_PLANT,
            f"|s - p| {abs(z - p):.2e} (bar {T.BAR_PLANT:g}), status {rec['status']}, bars {rec['bars']}"),
           ("PR2 the sign of Re s is right", (z.real > 0) == ((-sgn if mutate == "plant_sign" else sgn) > 0), f"Re s {z.real:+.3e}, Re p {p.real:+.3e}, expected sign {'+' if sgn > 0 else '-'}"),
           ("PR3 the secant moves the scan's estimate by at most 1e-8", bool(sc) and not sc.get("edge") and abs(z - complex(*sc["estimate"])) <= R.BAR_SCAN,
            f"|root - estimate| {abs(z - complex(*sc['estimate'])):.2e} (bar {R.BAR_SCAN:g}), edge {sc.get('edge')}" if sc else "no scan"),
           ("PR4 the scan's linear fit", bool(R.fit_ratios(rec)) and all(x <= R.BAR_FIT for _, x in R.fit_ratios(rec)), f"ratios {[(n, round(x, 4)) for n, x in R.fit_ratios(rec)]} (bar {R.BAR_FIT})"),
           ("PR5 the star is the one labeled", bool(rec["ident"]["ok"]), f"dac {rec['ident']['dac']:.1e}, dw {rec['ident']['dw']:.1e}")]
    return out


def cmd_plant(a):
    sgn = 1 if a.case == "pos" else -1
    if a.recheck:                                    # the checks on a saved run, with the mutation applied to the checks only
        rec = json.load(open(a.recheck))
        out = plant_checks(rec, sgn, a.mutate, a.noscan)
        for n_, ok, d in out:
            say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
        bad = sum(not ok for _, ok, _ in out)
        say(f"{len(out) - bad} of {len(out)} planted-restart checks pass (recheck of {os.path.basename(a.recheck)})" + (f" (mutation {a.mutate})" if a.mutate else ""))
        return 1 if bad else 0
    p = make_plant(sgn)
    hist = [(al, p(al)) for al in HIST_ALPHAS]
    mut = a.mutate if a.mutate in (None, "predict_sign", "scan_stop", "fit_sign") else None
    if a.noscan:                                     # the secant alone from p + offset; start_other starts it at the real zero instead
        off = complex(*(float(x) for x in a.offset.split(",")))
        g = complex(*(float(x) for x in a.other.split(","))) if a.mutate == "start_other" else p(A0) + off
    else:
        g = B.predict4(hist, A0, mut)
    say(f"planted restart {a.case}: p({tag(A0)}) = {p(A0).real:+.6e} {p(A0).imag:+.10e}i, start {g.real:+.6e} {g.imag:+.10e}i, miss {abs(p(A0) - g):.3e}" + (" (scan off)" if a.noscan else ""))
    t = time.time()
    rec, P = R.attempt(2, A0, g, p, mut, a.limit, False, scan=not a.noscan)
    rec.update(guess=[g.real, g.imag], start_err=float(abs(complex(*rec["s"]) - g)), case=a.case)
    if a.noscan:                                     # the box of a root polished from a box is the box the start came from: here 2 offsets around p
        rec["box"] = [p(A0).real - 2 * abs(off.real), p(A0).real + 2 * abs(off.real), p(A0).imag - 2 * abs(off.imag), p(A0).imag + 2 * abs(off.imag)]
    z = complex(*rec["s"])
    say(f"s = {z.real:+.10e} {z.imag:+.13e}i  planted error {rec['err']:.2e}  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  ({time.time() - t:.0f} s)")
    out = plant_checks(rec, sgn, a.mutate, a.noscan)
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} planted-restart checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out:
        json.dump(dict(rec, checks=[(n_, bool(ok), d) for n_, ok, d in out], mutate=a.mutate), open(a.out, "w"), indent=1)
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# strips
# ---------------------------------------------------------------------------------------------------------------
WIN = "timeout 14400 $PY -u $NR/compact_polar_branch520_winding_proj.py"
WIN5 = "timeout 14400 $PY -u $NR/compact_polar_cross527_winding.py"          # five-decimal star labels: needed for a1.01265


def strip_jobs():
    """[(name, command, expected count)]: Re s in [1e-6, 1e-4], Im s in #520's q_ range at that star, the planted zero at Re 5e-6, Im y1 - 0.25 (y1 - y0).  Expected 0"""
    jobs = []
    for al in STRIP_ALPHAS:
        y0, y1 = STRIP_Y[al]
        cmd = (f"{WIN} 2 {STRIP_X0:.6e} {STRIP_X1:.6e} {y1:.6f} --y0={y0:.6f} --star=a{tag(al)} --plant={STRIP_PX:.6e},{y1 - 0.25 * (y1 - y0):.6f} "
               f"--cachedir=$R527/cache_strip")
        jobs.append((f"strip_a{tag(al)}", cmd, 0))
    return jobs


DEV_BOX = dict(alpha=1.0119, x0=1.0e-4, x1=1.1e-4, y0=0.3300, y1=0.3310)       # outside the strips (Re s >= 1e-4): the reader's development box


def dev_job():
    b = DEV_BOX
    cmd = (f"{WIN} 2 {b['x0']:.6e} {b['x1']:.6e} {b['y1']:.6f} --y0={b['y0']:.6f} --star=a{tag(b['alpha'])} "
           f"--plant={b['x0'] + 0.25 * (b['x1'] - b['x0']):.6e},{b['y1'] - 0.25 * (b['y1'] - b['y0']):.6f} --cachedir=$R527/cache_dev")
    return (f"devbox_a{tag(b['alpha'])}", cmd, 0)


# the boxes that localize the zero at 1.01265, one on each side of the cut Re s = 0 (the winding integrand's trivial phase factor is not analytic across it)
LOC_Y = (0.3185, 0.3235)
LOC_BOXES = {"locR": (1e-6, 2e-3), "locL": (-2e-3, -1e-6)}


def loc_jobs():
    jobs = []
    for nm, (x0, x1) in LOC_BOXES.items():
        y0, y1 = LOC_Y
        cmd = (f"{WIN5} 2 {x0:.6e} {x1:.6e} {y1:.6f} --y0={y0:.6f} --star=a{tag(A0)} --plant={x0 + 0.25 * (x1 - x0):.6e},{y1 - 0.25 * (y1 - y0):.6f} "
               f"--cachedir=$R527/cache_loc")
        jobs.append((f"{nm}_a{tag(A0)}", cmd))
    return jobs


def cmd_loc(a):
    txt = "".join(f"{n}|{c}\n{n}_m_misplant|{c} --mutate=misplant\n{n}_m_reverse|{c} --mutate=reverse\n" for n, c in loc_jobs())
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def log_w(name):
    """w the winding run printed in its tag"""
    path = os.path.join(R527, "logs", name + ".log")
    m = re.search(r"_w([0-9.]+)_l2_", open(path).read()) if os.path.exists(path) else None
    return float(m.group(1)) if m else None


def cmd_loccheck(a):
    """L0: the star of the box is the one labeled (w in the log's tag within W_BAR of w of the snapshot).  L1: each box passes check3 (plain rc 0, integer count, planted difference 1;
    misplant rc 1, difference 0; reverse rc 1, difference -1).  A count is quoted only if both pass.  --dev reads the development box (star 1.0119).
    Mutations: wrong_w compares with the snapshot of the next star below, need2 expects planted difference 2"""
    al = DEV_BOX["alpha"] if a.dev else A0
    names = [dev_job()[0]] if a.dev else [n for n, _ in loc_jobs()]
    w_exp = w_of(CP.SNAP, 1.0122 if a.mutate == "wrong_w" else al)[0]
    out, cnt = [], {}
    for name in names:
        w = log_w(name)
        out.append((f"L0 {name}", w is not None and abs(w - w_exp) <= W_BAR, f"|w in the log - w of the snapshot| {abs(w - w_exp) if w is not None else float('nan'):.2e} (bar {W_BAR:g})"))
        ok, msg, n = R.check3(name, 2 if a.mutate == "need2" else 1)
        cnt[name] = n
        out.append((f"L1 {name}", ok, msg))
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} localization checks pass; counts {cnt}" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# bisection of a localization box with count 1: Im, Im, Im, Re, Re, Re; letter A is the lower half, B the upper
BIS_AXES = "iiirrr"


def box_of(root, letters):
    x0, x1 = LOC_BOXES[root]
    y0, y1 = LOC_Y
    for k, c in enumerate(letters):
        lo = c == "A"
        if BIS_AXES[k] == "i":
            ym = 0.5 * (y0 + y1)
            y0, y1 = (y0, ym) if lo else (ym, y1)
        else:
            xm = 0.5 * (x0 + x1)
            x0, x1 = (x0, xm) if lo else (xm, x1)
    return x0, x1, y0, y1


def box_name(root, letters):
    return (f"{root}-{letters}" if letters else root) + f"_a{tag(A0)}"


def box_job(root, letters):
    x0, x1, y0, y1 = box_of(root, letters)
    cmd = (f"{WIN5} 2 {x0:.9e} {x1:.9e} {y1:.9f} --y0={y0:.9f} --star=a{tag(A0)} --plant={x0 + 0.25 * (x1 - x0):.9e},{y1 - 0.25 * (y1 - y0):.9f} "
           f"--cachedir=$R527/cache_loc")
    return box_name(root, letters), cmd


def cmd_bis(a):
    """job lines of the two halves of the box root/letters (plain, misplant and reverse runs of each)"""
    if len(a.letters) >= len(BIS_AXES):
        say("the bisection ends at six levels")
        return 1
    txt = ""
    for c in "AB":
        n, cmd = box_job(a.root, a.letters + c)
        txt += f"{n}|{cmd}\n{n}_m_misplant|{cmd} --mutate=misplant\n{n}_m_reverse|{cmd} --mutate=reverse\n"
        x0, x1, y0, y1 = box_of(a.root, a.letters + c)
        say(f"{n}: Re s in [{x0:.6e}, {x1:.6e}], Im s in [{y0:.6f}, {y1:.6f}]")
    if a.out:
        open(a.out, "w").write(txt)
    return 0


def cmd_biscount(a):
    """every box of the tree under root whose runs exist: L0, L1, its count and its position; and B1: the counts of two halves add up to the parent's.
    Mutation sum_off expects the sum to be the parent's plus one"""
    out, cnt = [], {}
    w_exp = w_of(CP.SNAP, A0)[0]
    todo = [""]
    while todo:
        L = todo.pop(0)
        name = box_name(a.root, L)
        if not os.path.exists(os.path.join(R527, "done", name + "_m_reverse.rc")):
            continue
        w = log_w(name)
        okw = w is not None and abs(w - w_exp) <= W_BAR
        ok, msg, n = R.check3(name, 1)
        cnt[L] = n if (ok and okw) else None
        x0, x1, y0, y1 = box_of(a.root, L)
        out.append((f"L0+L1 {name}", ok and okw, f"count {n}, Re s [{x0:.6e}, {x1:.6e}], Im s [{y0:.6f}, {y1:.6f}]" + ("" if okw else f"; L0 FAILED, w {w}")))
        if len(L) < len(BIS_AXES):
            todo += [L + "A", L + "B"]
    for L, n in sorted(cnt.items()):
        if L + "A" in cnt and L + "B" in cnt and None not in (n, cnt[L + "A"], cnt[L + "B"]):
            want = n + (1 if a.mutate == "sum_off" else 0)
            out.append((f"B1 {a.root}-{L}", cnt[L + "A"] + cnt[L + "B"] == want, f"{cnt[L + 'A']} + {cnt[L + 'B']} against the parent's {want}"))
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} bisection checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


def cmd_pc(a):
    """the positive control of the strip at the star 1.01265, by rule: if Re s of the root is in (2e-6, 9.5e-5) the box Re in [1e-6, 1e-4], Im in [Im s - 0.008, Im s + 0.008],
    plant at Re 5e-6 and Im y1 - 0.25 (y1 - y0), counts 1 (the root); otherwise there is none"""
    tr = json.load(open(a.track))
    st = [s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - A0) < 1e-9]
    if not st:
        say("no accepted star at 1.01265")
        return 1
    z = complex(*st[-1]["s"])
    if not 2e-6 < z.real < 9.5e-5:
        say(f"Re s = {z.real:+.3e} is outside (2e-6, 9.5e-5): no positive control box")
        return 0
    y0, y1 = z.imag - 0.008, z.imag + 0.008
    name = f"strip_PC_a{tag(A0)}"
    cmd = (f"{WIN5} 2 {STRIP_X0:.6e} {STRIP_X1:.6e} {y1:.6f} --y0={y0:.6f} --star=a{tag(A0)} --plant={STRIP_PX:.6e},{y1 - 0.25 * (y1 - y0):.6f} --cachedir=$R527/cache_strip")
    txt = f"{name}|{cmd}\n{name}_m_misplant|{cmd} --mutate=misplant\n{name}_m_reverse|{cmd} --mutate=reverse\n"
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def cmd_strips(a):
    txt = "".join(f"{n}|{c}\n{n}_m_misplant|{c} --mutate=misplant\n{n}_m_reverse|{c} --mutate=reverse\n" for n, c, _ in strip_jobs())
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def cmd_stripcheck(a):
    """S1: each strip box passes check3 (plain: rc 0, integer count, planted difference 1; misplant: rc 1, difference 0; reverse: rc 1, difference -1) and counts 0
    (mutation cb_off expects 1).  S2 (only if a PC box was run): it counts 1.  A strip count is quoted only if its check3 passes"""
    out, cnt = [], {}
    for name, cmd, exp in ([dev_job()] if a.dev else strip_jobs()):
        ok, msg, n = R.check3(name, 1)
        okn = ok and n == exp + (1 if a.mutate == "cb_off" else 0)
        cnt[name] = n
        out.append((f"S1 {name}", okn, msg + f"; expected count {exp + (1 if a.mutate == 'cb_off' else 0)}"))
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} strip checks pass; counts {cnt}" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# edge: development only (time and phase along an edge of a strip; no winding count is formed)
# ---------------------------------------------------------------------------------------------------------------
def cmd_edge(a):
    import polar_solver
    from compact_polar_branch520_ray2 import RayBoxProblem2, THETA0, NSC
    al = a.alpha
    y0, y1 = STRIP_Y[al]
    spec = f"a{tag(al)}"
    st = CP.make_star(spec, 1e-10)[0]
    P = RayBoxProblem2(st, 2, theta=THETA0, nsc=NSC, wrongpair=False, rtol=1e-10, phi_cut=CP.PHICUT)
    w = float(st.w)
    ks = lambda s: (np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2))
    pts = [complex(a.x, y0 + (y1 - y0) * i / (a.n - 1)) for i in range(a.n)] if a.edge == "left" else [complex(STRIP_X0 + (STRIP_X1 - STRIP_X0) * i / (a.n - 1), y1) for i in range(a.n)]
    prev, tot, rows = None, 0.0, []
    for s in pts:
        t = time.time()
        d = complex(P.D(s))
        sec = time.time() - t
        kp, km = ks(s)
        dc = d * np.exp(-1j * ((kp + km) * (P.Rs_fixed - P.rm) + (kp + km + s) * P.rm).imag)
        dph = 0.0 if prev is None else float(np.angle(dc / prev))
        tot += abs(dph)
        prev = dc
        sc = P.last["scalar"]
        say(f"s = {s.real:.3e} {s.imag:.6f}i  {sec:6.1f} s  |Dc| {abs(dc):.3e}  phase step {dph:+.3f}  Re k- {km.real:.2e}  T {sc['T']:.0f}  delta {s.imag - (1 - w):.4f}")
        rows.append((s, sec, dph))
    say(f"edge {a.edge} at alpha_0 {al}: {a.n} points, mean {np.mean([r[1] for r in rows]):.1f} s per D, sum |phase step| {tot:.2f} rad = {tot / 0.4:.0f} steps of 0.4 rad if the sampling is fine enough")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# bracket
# ---------------------------------------------------------------------------------------------------------------
def cmd_bracket(a):
    tr = json.load(open(a.track))
    st = [s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - A0) < 1e-9]
    if not st:
        say(f"no accepted star at {A0} in {a.track}")
        return 1
    z = complex(*st[-1]["s"])
    br = (1.0125, A0) if z.real > 0 else (A0, ANCH)
    say(f"Re s at {A0} = {z.real:+.6e}, Im s = {z.imag:+.10f}: {'growing (physical sheet)' if z.real > 0 else 'left the physical sheet'}; the crossing lies in alpha_0 in ({br[0]}, {br[1]})")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# moment: the zero of a count-1 box from the cached contour values, (1/2 pi i) oint s dlog D = sum of the zeros inside
# ---------------------------------------------------------------------------------------------------------------
def box_spec(spec):
    """(job name, cache dir, star alpha, x0, x1, y0, y1) of a box named dev | strip:ALPHA | ROOT:LETTERS (LETTERS may be empty)"""
    if spec == "dev":
        b = DEV_BOX
        return dev_job()[0], "cache_dev", b["alpha"], b["x0"], b["x1"], b["y0"], b["y1"]
    kind, _, rest = spec.partition(":")
    if kind == "strip":
        al = float(rest)
        y0, y1 = STRIP_Y[al]
        return f"strip_a{tag(al)}", "cache_strip", al, STRIP_X0, STRIP_X1, y0, y1
    x0, x1, y0, y1 = box_of(kind, rest)
    return box_name(kind, rest), "cache_loc", A0, x0, x1, y0, y1


def find_cache(cdir, al, x0, x1, y0, y1):
    import glob
    for f in sorted(glob.glob(os.path.join(R527, cdir, f"winding2_cache_a{tag(al)}_eps*_l2_*_y0*.pkl"))):
        m = re.search(r"_l2_([^_]+)_([^_]+)_([^_]+)_y0(.+)\.pkl$", f)
        if m and all(abs(float(u) - v) <= 1e-9 * max(1.0, abs(v)) for u, v in zip(m.groups(), (x0, x1, y1, y0))):
            return f
    return None


def contour_values(cache, x0, x1, y0, y1):
    """the cached D values on the four edges, counterclockwise from (x1, y0): the points the winding run evaluated, sorted along each edge"""
    e = 1e-11
    pts = list(cache.items())
    edge = lambda sel, key: sorted([kv for kv in pts if sel(kv[0])], key=lambda kv: key(kv[0]))
    ys = lambda k: y0 - e <= k.imag <= y1 + e
    xs = lambda k: x0 - e <= k.real <= x1 + e
    loop = (edge(lambda k: abs(k.real - x1) < e and ys(k), lambda k: k.imag) + edge(lambda k: abs(k.imag - y1) < e and xs(k), lambda k: -k.real)[1:]
            + edge(lambda k: abs(k.real - x0) < e and ys(k), lambda k: -k.imag)[1:] + edge(lambda k: abs(k.imag - y0) < e and xs(k), lambda k: k.real)[1:])
    return np.array([k for k, _ in loop]), np.array([v for _, v in loop])


def moment(z, d, stride=1, pf=None, reverse=False):
    """(winding, first moment) of d (times pf) along the closed polyline z: the step phases are those of the winding run's accepted steps or finer (<= 0.4 rad),
    so log(d_b / d_a) is the principal branch; the moment weights each step with the chord midpoint (second order in the step)"""
    if pf is not None:
        d = d * pf(z)
    z, d = z[::stride], d[::stride]
    if abs(z[-1] - z[0]) > 1e-12:
        z, d = np.append(z, z[0]), np.append(d, d[0])
    if reverse:
        z, d = z[::-1], d[::-1]
    dl = np.log(d[1:] / d[:-1])
    return float(dl.imag.sum() / (2 * np.pi)), complex((0.5 * (z[1:] + z[:-1]) * dl).sum() / (2j * np.pi)), float(np.abs(dl.imag).max())


def cmd_moment(a):
    """per box: M1 the loop's winding is the box's logged count (check3); M0 a count-0 box has |moment| <= BAR_M; M2 a count-1 box: the moment at every contour point and at every
    second one agree to BAR_M and lie inside the box; M3 planted: moment of D (s - p) equals moment of D plus p, p at (x0 + w/4, y1 - h/4), to BAR_M.  BAR_M = 1e-3 of the box's longer side.
    Mutations: reverse (clockwise loop: M1 and M2 fire), misplant (the expected p moved by ten box widths: M3 fires)"""
    out, res = [], {}
    for spec in a.box:
        name, cdir, al, x0, x1, y0, y1 = box_spec(spec)
        cf = find_cache(cdir, al, x0, x1, y0, y1)
        if cf is None:
            out.append((f"M? {spec}", False, "no cache file"))
            continue
        z, d = contour_values(pickle.load(open(cf, "rb")), x0, x1, y0, y1)
        ok1, msg1, n = R.check3(name, 1)
        bar = 1e-3 * max(x1 - x0, y1 - y0)
        rv = a.mutate == "reverse"
        w1, m1, _ = moment(z, d, 1, reverse=rv)
        w2, m2, _ = moment(z, d, 2, reverse=rv)
        p = complex(x0 + 0.25 * (x1 - x0), y1 - 0.25 * (y1 - y0))
        wp, mp, _ = moment(z, d, 1, pf=lambda s: s - p, reverse=rv)
        p_exp = p + (10 * (x1 - x0) if a.mutate == "misplant" else 0)
        out.append((f"M1 {spec}", ok1 and n is not None and abs(w1 - n) <= 0.05, f"loop winding {w1:+.4f} against the box's count {n}, {len(z)} contour points"))
        if n == 0:
            out.append((f"M0 {spec}", abs(m1) <= bar, f"|moment| {abs(m1):.2e} (bar {bar:.1e})"))
        elif n == 1:
            inside = x0 <= m1.real <= x1 and y0 <= m1.imag <= y1
            out.append((f"M2 {spec}", abs(m1 - m2) <= bar and inside, f"moment {m1.real:+.9e} {m1.imag:+.9f}i; half-sampled differs by {abs(m1 - m2):.2e} (bar {bar:.1e}); inside {inside}"))
        out.append((f"M3 {spec}", abs(mp - (m1 + p_exp)) <= bar, f"planted p {p.real:.4e} {p.imag:.6f}i: |moment(D (s - p)) - moment(D) - p| {abs(mp - (m1 + p_exp)):.2e} (bar {bar:.1e}), winding with the factor {wp:+.4f}"))
        res[spec] = dict(count=n, winding=w1, moment=[m1.real, m1.imag], moment_half=[m2.real, m2.imag], bar=bar, box=[x0, x1, y0, y1], points=len(z), cache=os.path.basename(cf))
    for n_, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} moment checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# polish: the root from a count-1 box, the secant alone (scan off) from the moment estimate, then the variants
# ---------------------------------------------------------------------------------------------------------------
def polish_checks(rec, mutate):
    z = complex(*rec["s"])
    x0, x1, y0, y1 = rec["box"]
    sh = 10 * (x1 - x0) if mutate == "box_off" else 0.0
    out = [("P1 the root converged with the bars", rec["status"] == "converged" and bool(rec["bars"]),
            f"status {rec['status']}, |D| {rec['absD']:.1e} (bar {T.BAR_D:g}), last step {rec['last']:.1e} (bar {T.BAR_STEP:g}), {rec['nD']} evaluations, start {rec['prev'][0]:+.6e} {rec['prev'][1]:+.9f}i"),
           ("P2 the root lies inside the count-1 box of the start", x0 + sh < z.real < x1 + sh and y0 < z.imag < y1,
            f"Re s {z.real:+.9e} in [{x0 + sh:.6e}, {x1 + sh:.6e}], Im s {z.imag:.10f} in [{y0:.6f}, {y1:.6f}], count {rec['count']}"),
           ("P3 the star is the one labeled", bool(rec["ident"]["ok"]), f"dac {rec['ident']['dac']:.1e}, dw {rec['ident']['dw']:.1e}")]
    if rec.get("variants"):
        vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in rec["variants"] if not (v["absD"] <= T.BAR_D and v["last"] <= T.BAR_STEP)]
        lv = T.live_variants(rec)
        out.append(("F7 the variants agree", rec["spread"] <= T.BAR_SPREAD and not vb and not lv,
                    f"spread {rec['spread']:.2e} (bar {T.BAR_SPREAD:g}), {len(vb)} variant roots miss the root bars, liveness failures {lv}, class {rec['class']}"))
    else:
        out.append(("F7 the variants agree", False, "variants not run"))
    return out


def cmd_polish(a):
    """--moment=JSON --box=SPEC: run; --recheck=JSON: evaluate the checks on a saved run (mutation box_off moves the box by ten widths)"""
    if a.recheck:
        rec = json.load(open(a.recheck))
        rec = rec["stars"][0] if "stars" in rec else rec
    else:
        mom = json.load(open(a.moment))[a.box]
        g = complex(*mom["moment"])
        t = time.time()
        rec, P = R.attempt(2, A0, g, None, None, a.limit, False, scan=False)
        rec.update(box=mom["box"], moment=mom["moment"], count=mom["count"], from_box=a.box, alpha=A0)
        z = complex(*rec["s"])
        say(f"polish from {a.box}: start {g.real:+.9e} {g.imag:+.12e}i, root {z.real:+.12e} {z.imag:+.14e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  "
            f"status {rec['status']}  moved {abs(z - g):.2e}  ({time.time() - t:.0f} s)")
        if rec["status"] == "converged" and rec["bars"]:
            CP._cache.clear()
            vs, done = F.limited(lambda: T.run_variants(rec["spec"], 2, z, None), a.limit)
            if done:
                rec["variants"] = vs
                rec["class"], rec["spread"] = T.classify(rec["s"], vs, None)
                say(f"  class {rec['class']}, spread over the variants {rec['spread']:.2e} (bar {T.BAR_SPREAD:g})")
            else:
                say("  the variants passed the limit")
    out = polish_checks(rec, a.mutate)
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} polish checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out and not a.recheck:
        json.dump(dict(zero="s1", stars=[dict(rec, ok=bool(rec["bars"]), reason="polish")], attempts=[rec], checks=[(n_, bool(ok), d) for n_, ok, d in out]), open(a.out, "w"), indent=1)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for nm, fn in (("merge", cmd_merge), ("star", cmd_star), ("plant", cmd_plant), ("strips", cmd_strips), ("stripcheck", cmd_stripcheck), ("pc", cmd_pc), ("loc", cmd_loc), ("loccheck", cmd_loccheck), ("bis", cmd_bis), ("biscount", cmd_biscount), ("edge", cmd_edge), ("bracket", cmd_bracket), ("moment", cmd_moment), ("polish", cmd_polish)):
        p = sub.add_parser(nm)
        p.set_defaults(fn=fn)
        if nm in ("star", "plant", "stripcheck", "loccheck", "biscount", "moment", "polish"):
            p.add_argument("--mutate", default=None)
        if nm == "moment":
            p.add_argument("--box", action="append", required=True)
            p.add_argument("--out", default=None)
        if nm == "polish":
            p.add_argument("--moment", default=None)
            p.add_argument("--box", default=None)
            p.add_argument("--recheck", default=None)
            p.add_argument("--limit", type=float, default=7200.0)
            p.add_argument("--out", default=None)
        if nm in ("stripcheck", "loccheck"):
            p.add_argument("--dev", action="store_true")
        if nm in ("bis", "biscount"):
            p.add_argument("--root", default="locR", choices=list(LOC_BOXES))
        if nm == "bis":
            p.add_argument("--letters", default="")
        if nm == "pc":
            p.add_argument("--track", required=True)
            p.add_argument("--out", default=None)
        if nm == "plant":
            p.add_argument("--case", required=True, choices=["pos", "neg"])
            p.add_argument("--noscan", action="store_true")
            p.add_argument("--offset", default="3.0e-5,1.0e-5")
            p.add_argument("--other", default="2.13e-4,0.3210")
            p.add_argument("--recheck", default=None)
            p.add_argument("--limit", type=float, default=7200.0)
            p.add_argument("--out", default=None)
        if nm in ("strips", "loc", "bis"):
            p.add_argument("--out", default=None)
        if nm == "edge":
            p.add_argument("--alpha", type=float, default=1.0125)
            p.add_argument("--edge", default="left", choices=["left", "top"])
            p.add_argument("--x", type=float, default=STRIP_X0)
            p.add_argument("--n", type=int, default=9)
        if nm == "bracket":
            p.add_argument("--track", required=True)
    if len(sys.argv) > 1 and sys.argv[1] in sub.choices:
        a = ap.parse_args()
        return a.fn(a)
    return B.main()                                  # #520's own subcommands


if __name__ == "__main__":
    sys.exit(main())
