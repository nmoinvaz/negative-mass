#!/usr/bin/env python
"""#512: follow #505's growing l = 2 zero s1 of the compact phantom star's polar determinant from alpha_0 = 1.10 down to the dilute star of #5
(omega = 0.7603, alpha_c = 1.0095759485), build the stars below 1.10, count the dilute star's near-axis box, and polish an l = 3 zero.
Imports compact_polar_onset505.py (and through it #502's fine and track code, compact_polar.py and compact_polar_zero366.py) unchanged: the secant,
the bars, the 8 variants, the window rule, the star limit, the planted-zero machinery, the checks.  What is new here is below alpha_0 = 1.10:

    stars below 1.10   `build` walks the family down in alpha_c from the 1.10 star (phantom_follow.solve_lapse, #10's step rule run downward) because
                       `compact_polar.py stars` only goes up from targets[0] and its start_star takes one step from alpha_c = 1.0665 to a lower start;
                       `ensure_star` (here, replacing #502's) builds a midpoint star the same way, from the nearest snapshot above it
    exact end          the last target is the dilute star's own alpha_c (not rounded to 4 digits), the label of its snapshot is star_a1.0096.npz

    python compact_polar_dilute512.py build    [--mutate=short_R|star_off|omega_shift|end_shift]                     route B stars + S2, S3, S4, R checks
    python compact_polar_dilute512.py stars    [--mutate=star_shift]                                         S1 (#505's): own stars against #6's rows
    python compact_polar_dilute512.py sim      --plant=P4|P9|P10 ...                                          expected sequence of a planted zero
    python compact_polar_dilute512.py track    --dir=down --start-json=I505/runs/down2_s1.json --start-alpha=1.10 --end=1.0095759485 --predict ...
    python compact_polar_dilute512.py report   --tracks=F1.json,F2.json
    python compact_polar_dilute512.py boxes    --tracks=F1.json [--out=lists/boxes.txt] [--sb-all]            CB/SB jobs against $R512
    python compact_polar_dilute512.py boxcheck --tracks=F1.json [--sb-all] [--mutate=box_swap]
    python compact_polar_dilute512.py guard | l3                                                              as #505's (P7, the l = 3 secant)
    python compact_polar_dilute512.py needle   --start=RE,IM | --plant=RE,IM [--cone] [--mutate=...]         the l = 3 upper zero: scan-and-fit polish, secant, 8 variants
    python compact_polar_dilute512.py dilute   [--root=DIR] [--track=F1.json] [--mutate=s1_in|n5_off]         B3, B4, B6: the dilute star's boxes (the logs of lists/real2.txt)
    python compact_polar_dilute512.py lbjobs   [--out=lists/real3b.txt]                                       the loss boxes (a wide upper box at 1.0575, 1.0550, 1.0525)
    python compact_polar_dilute512.py lossbox  [--root=DIR] [--mutate=anchor_off]                             LB1, LB2 and the reading of the counts

Env: CP_SNAP = $R512/stars512/snap (own stars; I6-mac, I502-rpi5 and I505-rpi5 are only read), R512 = the raw folder.
Mutations new here (each must fire the checks named in the raw README): short_R, star_off, omega_shift, end_shift, mid_shift, round_end.  #505's: star_shift, no_window,
timeout, secant_cap, sign_flip, bracket_shift, variant_noop, wim_const, box_swap, predict_sign.  `needle`: plant_shift, scan_off, fit_sign, box_out, variant_noop.
`dilute`: s1_in, n5_off.  `lossbox`: anchor_off.
"""
import argparse
import fcntl
import json
import math
import os
import re
import shutil
import sys
import time

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_onset505 as O                 # noqa: E402
sys.argv = sys_argv

F, T, CP, say = O.F, O.T, O.CP, O.say
PF, B = CP.PF, CP.B
EPS = CP.EPS

R512 = os.environ.get("R512", os.path.expanduser("~/Source/negative-mass-raw/I512-rpi5"))
O.R505 = R512                                      # O.cmd_boxcheck reads its logs and done files from this folder
STARS, MID, SNAP = F.STARS, F.MID, CP.SNAP
DOWNB = os.path.join(STARS, "downB")
ALPHA_DILUTE = 1.0095759485                        # alpha_c of B.solve_star(0.7603, -1, tol=1e-8) (S4 recomputes it)
W_DILUTE = CP.WEAK_W
GOALS_B = [1.09, 1.08, 1.07, 1.06, 1.05, 1.04, 1.03, 1.02, 1.01, ALPHA_DILUTE]
A_NODES = [1.09, 1.08, 1.07]                       # route A (`compact_polar.py stars`) builds 1.07 .. 1.30; S2 compares route B with it here
BAR_STAR_W, BAR_STAR_REL, BAR_STAR_AC = 1e-6, 1e-6, 1e-7
MUTATE = None                                      # set by main from --mutate (read by ensure_star and target_of)


# ---------------------------------------------------------------------------------------------------------------
# stars below 1.10: the family walked down in alpha_c
# ---------------------------------------------------------------------------------------------------------------
class WalkStop(RuntimeError):
    pass


def walk_down(st, ac, goals, on_star, hmax=0.01, h0=0.01, mutate=None):
    """alpha_c-continuation downward from the BVP star st (central lapse ac) through the descending goals, #10's rule run downward: the step is at
    most h, halved when the solve fails (stop below PF.HMIN) and grown by 1.3 after a success; R only grows, and a new star whose own wall needs a
    larger R (PF.required_R) is solved again at that R.  on_star(st, ac, row) is called at each goal."""
    h, t0 = h0, time.time()
    for goal in goals:
        while ac > goal + 1e-12:
            step = min(h, ac - goal)
            t1 = time.time()
            try:
                R_new = 40.0 if mutate == "short_R" else max(st.R, PF.required_R(st))
                st2 = PF.solve_lapse(ac - step, EPS, st, R_new)
                if mutate != "short_R" and PF.required_R(st2) > st2.R + 1e-9:
                    st2 = PF.solve_lapse(ac - step, EPS, st2, PF.required_R(st2))
            except RuntimeError as e:
                h = step / 2
                if h < PF.HMIN:
                    raise WalkStop(f"stopped at alpha_c = {ac:.6f}, step tried {step:.2e}: {e}")
                continue
            ac = goal if abs(ac - step - goal) < 1e-12 else ac - step
            st = st2
            h = min(h * 1.3, hmax)
            say(f"  alpha_c = {ac:.6f}: w = {st.w:.6f}, N = {st.N:.6f}, M = {st.M:+.6f}, R = {st.R:.0f}, step {step:.4f}, {time.time() - t1:.0f} s")
        row = PF.row_of(st, ac, 0.0, time.time() - t0)
        row.update(target=True, route="B")
        on_star(st, ac, row)
    return st, ac


def save_star(snapdir, st, ac, row, followfile):
    os.makedirs(snapdir, exist_ok=True)
    PF.save_checkpoint(CP.snap_path(snapdir, ac), st, ac)
    with open(followfile, "a") as f:
        f.write(json.dumps(row) + "\n")


def ensure_star(a):
    """replaces #502's: the snapshot of alpha_0 = a in CP.SNAP; a star that is not there is built by walking down from the nearest snapshot above a,
    into MID/a<a>/ (snapshot and the one follow row), and copied in (a lock file keeps two lanes from building it twice)"""
    path = CP.snap_path(SNAP, a)
    if os.path.exists(path):
        return
    os.makedirs(MID, exist_ok=True)
    with open(os.path.join(MID, ".lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        try:
            if os.path.exists(path):
                return
            above = sorted(float(f[6:-4]) for f in os.listdir(SNAP) if f.startswith("star_a") and f.endswith(".npz") and float(f[6:-4]) > a + 1e-9)
            if not above:
                raise RuntimeError(f"no snapshot above alpha_0 = {a:.4f} in {SNAP} to build it from")
            a0 = above[0]
            d = os.path.join(MID, f"a{a:.4f}")
            say(f"  building the star alpha_0 = {a:.4f} in {d}, walking down from {a0:.4f}")
            if os.path.exists(os.path.join(d, "follow.jsonl")):
                os.rename(os.path.join(d, "follow.jsonl"), os.path.join(d, f"follow.jsonl.old.{int(time.time())}"))
            st, ac = CP.load_star(SNAP, a0)
            goal = a + 5e-4 if MUTATE == "mid_shift" else a            # mid_shift: the star built is not the one labeled
            walk_down(st, ac, [goal], lambda s, c, r: save_star(os.path.join(d, "snap"), s, c, r, os.path.join(d, "follow.jsonl")), mutate=None)
            shutil.copy(CP.snap_path(os.path.join(d, "snap"), goal), path)
        finally:
            fcntl.flock(lk, fcntl.LOCK_UN)


def target_of(al_prev, h, dirn, end):
    """#505's rule with an exact end: the last target is `end` itself (the dilute star's alpha_c), every other target rounds to 4 digits"""
    tgt = al_prev + dirn * h
    if not F.is_node(al_prev) or h < O.STEP0 - 1e-12:
        nn = O.next_node(al_prev, dirn)
        tgt = max(tgt, nn) if dirn < 0 else min(tgt, nn)
    tgt = max(tgt, end) if dirn < 0 else min(tgt, end)
    if abs(tgt - end) < 1e-12:
        return end
    return round(tgt, 4)


F.ensure_star = ensure_star
O.target_of = target_of


# ---------------------------------------------------------------------------------------------------------------
# planted zeros for the range below 1.10 (D is multiplied by (s - p(alpha)); simulate() gives the expected sequence from p alone)
# ---------------------------------------------------------------------------------------------------------------
def p9(a):
    """down from 1.10 to the dilute star, no crossing: Re p = 1.4e-4 - 1e-3 (1.10 - a) (5e-5 at the end), Im p = 0.14 + 0.3 (1.10 - a) to 1.03, then slope 3.3
    (the move per 0.01 step jumps from 3.0e-3 to 3.3e-2 at 1.03 -> 1.02, 11 times, and the step is halved)"""
    re = 1.4e-4 - 1e-3 * (1.10 - a)
    im = 0.14 + 0.3 * (1.10 - a) if a >= 1.03 - 1e-9 else 0.14 + 0.3 * 0.07 + 3.3 * (1.03 - a)
    return complex(re, im)


def p10(a):
    """as p9 with Re p = 1.4e-4 - 4.2e-3 (1.10 - a), which crosses 0 at 1.06667 (bracket between two nodes, then bisected)"""
    return complex(1.4e-4 - 4.2e-3 * (1.10 - a), p9(a).imag)


def p9b(a):
    """P9 redesigned after devG_P9 (P9's Im p = 0.2283 at the end exceeds the window 0.88 (1 - w) = 0.2109 of the dilute star): the same Im p = 0.14 + 0.3 (1.10 - a) throughout
    (0.1671 at the end) and the jump of the move at 1.03 -> 1.02 in Re p instead: Re p = 1.4e-4 - 1e-3 (1.10 - a) to 1.03, then 7e-5 + 3.5 (1.03 - a)"""
    re = 1.4e-4 - 1e-3 * (1.10 - a) if a >= 1.03 - 1e-9 else 7e-5 + 3.5 * (1.03 - a)
    return complex(re, 0.14 + 0.3 * (1.10 - a))


O.PLANTS.update(P9=p9, P9b=p9b, P10=p10)


# ---------------------------------------------------------------------------------------------------------------
# build: route B, and the checks S2 (against route A), S3 (against the omega formulation), S4 (the dilute star), R (the wall inside the grid)
# ---------------------------------------------------------------------------------------------------------------
def rel(x, y):
    return abs(x - y) / max(abs(y), 1e-300)


def cmd_build(a):
    down = DOWNB + (f"_m_{a.mutate}" if a.mutate else "")                      # a mutated build writes its own folder, never downB
    os.makedirs(down, exist_ok=True)
    snapB = os.path.join(down, "snap")
    follow = os.path.join(down, "follow.jsonl")
    if os.path.exists(follow):
        os.rename(follow, follow + f".old.{int(time.time())}")
    st0, ac0 = CP.load_star(SNAP, a.start)
    say(f"route B from the star alpha_c = {ac0:.6f} (w = {st0.w:.6f}, N = {st0.N:.6f}) down to {GOALS_B[-1]}")
    built = {}

    def on_star(st, ac, row):
        built[round(ac, 10)] = (st, ac, row)
        save_star(snapB, st, ac, row, follow)

    try:
        walk_down(st0, ac0, GOALS_B, on_star, mutate=a.mutate if a.mutate == "short_R" else None)
    except WalkStop as e:
        say(f"STOP {e}")
    out = []

    def check(name, ok, msg):
        out.append(ok)
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")

    for g in GOALS_B:
        if round(g, 10) not in built:
            check(f"B0 star {g:.4f} built", False, "not built (the walk stopped)")
    # R: the wall of every built star lies inside its grid
    for key, (st, ac, row) in sorted(built.items(), reverse=True):
        need = PF.required_R(st)
        check(f"R {ac:.4f}", st.R >= need - 1e-9, f"R = {st.R:.1f}, required rs + {PF.MARGIN:g}/k = {need:.1f}")
    # S2: route B against route A (compact_polar.py stars) at the nodes both have
    for g in A_NODES:
        if round(g, 10) not in built:
            continue
        st, ac, row = built[round(g, 10)]
        ga = g + (0.01 if a.mutate == "star_off" else 0.0)
        sa, aca = CP.load_star(SNAP, ga)
        check(f"S2 {g:.2f} route B against route A", abs(st.w - sa.w) <= BAR_STAR_W and rel(st.N, sa.N) <= BAR_STAR_REL and rel(st.M, sa.M) <= BAR_STAR_REL,
              f"|dw| {abs(st.w - sa.w):.2e} (bar {BAR_STAR_W:g}), dN/N {rel(st.N, sa.N):.2e}, dM/M {rel(st.M, sa.M):.2e} (bar {BAR_STAR_REL:g})")
    # S3: every star against the omega formulation B.solve_star(w, tol 1e-8): a from-scratch re-solve (boson_star shooting start) where that start
    # builds (w >= 0.45), else (S3g) a re-solve started from the chain star, which tests only that the star satisfies the omega-formulation BVP
    for key, (st, ac, row) in sorted(built.items(), reverse=True):
        w = st.w + (1e-3 if a.mutate == "omega_shift" else 0.0)
        kind = "S3"
        try:
            so = B.solve_star(w, EPS, tol=1e-8)
        except RuntimeError as e:
            say(f"  from-scratch solve_star(w = {w:.6f}) failed ({str(e)[-60:]}); S3g from the chain star")
            kind = "S3g"
            so = B.solve_star(w, EPS, guess=st, R=st.R, tol=1e-8)
        check(f"{kind} {ac:.6f} against solve_star(w = {w:.6f})", abs(so.alpha_c - ac) <= BAR_STAR_AC and rel(st.N, so.N) <= BAR_STAR_REL and rel(st.M, so.M) <= BAR_STAR_REL,
              f"|d alpha_c| {abs(so.alpha_c - ac):.2e} (bar {BAR_STAR_AC:g}), dN/N {rel(st.N, so.N):.2e}, dM/M {rel(st.M, so.M):.2e} (bar {BAR_STAR_REL:g})")
    # S4: the end star is the dilute star of #5
    key = round(ALPHA_DILUTE, 10)
    if key in built:
        st, ac, row = built[key]
        w4 = W_DILUTE + (1e-5 if a.mutate == "end_shift" else 0.0)                  # end_shift: the star compared is not #5's
        sw = B.solve_star(w4, EPS, tol=1e-8)
        check("S4 end star is #5's star (omega 0.7603)", abs(st.w - w4) <= BAR_STAR_W and abs(sw.alpha_c - ALPHA_DILUTE) <= 1e-9
              and rel(st.N, sw.N) <= BAR_STAR_REL and rel(st.M, sw.M) <= BAR_STAR_REL,
              f"w = {st.w:.9f} (|dw| {abs(st.w - w4):.2e}), solve_star(0.7603).alpha_c = {sw.alpha_c:.10f} against the constant {ALPHA_DILUTE} ({abs(sw.alpha_c - ALPHA_DILUTE):.1e}), "
              f"dN/N {rel(st.N, sw.N):.2e}, dM/M {rel(st.M, sw.M):.2e}")
    bad = out.count(False)
    say(f"{len(out) - bad} of {len(out)} build checks pass")
    if a.install and not bad and not a.mutate:
        install(built)
    return 1 if bad or not out else 0


def install(built):
    """copy the route B stars below route A's range into CP.SNAP and append their rows (one write) to STARS/follow.jsonl"""
    rows, off = [], []
    for key, (st, ac, row) in sorted(built.items(), reverse=True):
        if ac >= min(A_NODES) - 1e-9:
            continue
        shutil.copy(CP.snap_path(os.path.join(DOWNB, "snap"), ac), CP.snap_path(SNAP, ac))
        if F.is_node(ac):
            rows.append(json.dumps(row) + "\n")
        else:                                                                  # the dilute star: F.follow_of(ac) is MID/a<ac>/follow.jsonl
            fo = F.follow_of(ac)
            os.makedirs(os.path.dirname(fo), exist_ok=True)
            with open(fo, "a") as f:
                f.write(json.dumps(row) + "\n")
            off.append(fo)
    with open(os.path.join(STARS, "follow.jsonl"), "a") as f:
        f.write("".join(rows))
    say(f"installed {len(rows) + len(off)} route B stars below {min(A_NODES):.2f} into {SNAP}; {len(rows)} rows into follow.jsonl, off-node rows into {off}")


# ---------------------------------------------------------------------------------------------------------------
# boxes against $R512 (the same jobs as #505's, run from this folder)
# ---------------------------------------------------------------------------------------------------------------
def box_jobs(tr, sb_all=False, prefix="on_"):
    t2 = dict(tr, stars=[s for s in tr["stars"] if not s.get("start")])
    return [(n, c.replace("$R502", "$R512")) for n, c in T.boxes(t2, sb_all, prefix, 4)]


O.box_jobs = box_jobs


# ---------------------------------------------------------------------------------------------------------------
# checks added to #505's: the declared sequences of P9 and P10, and F10 (the end of the track is #5's dilute star)
# ---------------------------------------------------------------------------------------------------------------
DECLARED = {                                 # `sim --plant=P9 (P10) --start-alpha=1.10 --end=1.0095759485 [--refine]`, written in the raw README before any run
    "P9": dict(refine=False, acc=[1.1, 1.09, 1.08, 1.07, 1.06, 1.05, 1.04, 1.03, 1.025, 1.02, 1.01, ALPHA_DILUTE], rej=[(1.03, 1.02, "ratio")], bracket=None),
    "P9b": dict(refine=False, acc=[1.1, 1.09, 1.08, 1.07, 1.06, 1.05, 1.04, 1.03, 1.025, 1.02, 1.01, ALPHA_DILUTE], rej=[(1.03, 1.02, "ratio")], bracket=None),
    "P10": dict(refine=True, acc=[1.1, 1.09, 1.08, 1.07, 1.06, 1.05, 1.04, 1.03, 1.065, 1.0675], rej=[], bracket=[1.065, 1.0675, "hi"]),
}
_checks_505 = O.checks_track


def checks_track(tr):
    out = _checks_505(tr)
    z, p = tr["zero"], tr["params"]
    d = DECLARED.get(tr["plant"])
    if d and tr["dir"] == "down" and p["A_START"] == 1.10 and abs(p["A_END"] - ALPHA_DILUTE) < 1e-12 and bool(p["REFINE"]) == d["refine"]:
        ex = O.expected_of(tr)
        ok = ex["acc"] == d["acc"] and [tuple(r) for r in ex["rej"]] == [tuple(r) for r in d["rej"]] and ex["bracket"] == d["bracket"]
        out.append((f"F1 {tr['plant']} simulator equals the declared sequence ({d['acc'][-1]} last; rejections {d['rej']}; bracket {d['bracket']})", ok,
                    f"simulated {ex['acc']} {ex['rej']} {ex['bracket']}"))
    reached_end = (tr["reached"] is not None and tr["dir"] == "down" and tr["reached"] <= p["A_END"] + 1e-9 and tr["lost_at"] is None and tr["given_up_at"] is None)
    if reached_end and abs(p["A_END"] - ALPHA_DILUTE) < 1e-3:
        last = min((s for s in tr["stars"] if s.get("ok") and not s.get("refine")), key=lambda s: s["alpha"])
        dw = abs(last["ident"]["w"] - W_DILUTE)
        out.append((f"F10 {z} the end of the track is #5's dilute star (alpha_0 = {ALPHA_DILUTE}, w = {W_DILUTE})", abs(last["alpha"] - ALPHA_DILUTE) < 1e-12 and dw <= BAR_STAR_W,
                    f"last accepted star alpha_0 = {last['alpha']!r}, w = {last['ident']['w']:.9f} (|dw| {dw:.1e}, bar {BAR_STAR_W:g})"))
    return out


O.checks_track = checks_track


# ---------------------------------------------------------------------------------------------------------------
# the l = 3 upper zero at alpha_0 = 1.30: a narrow zero on a plateau (#505: |D| 7.6e-3 flat, the secant never reaches it)
# ---------------------------------------------------------------------------------------------------------------
NEEDLE_H0, NEEDLE_M0, NEEDLE_M, NEEDLE_ROUNDS = 4e-7, 3, 2, 5      # grid spacing of round 1, half-widths of the grid (round 1, later), rounds (h / 4 each)
NEEDLE_POLE = complex(-6e-7, 8e-7)                                # planted pole q - p, |q - p| = 1e-6
NEEDLE_OFF = complex(2e-7, 2.2e-6)                                # planted zero minus planted start, read off the diagnostic's compass samples
BAR_SCAN = 1e-8                                                   # the secant moves the scan's estimate by at most this
BAR_FIT, FIT_FLOOR = 0.5, 1e-11                                   # NP-fit: |zero of the model - root| <= BAR_FIT |grid point - root| in every round whose grid point is >= FIT_FLOOR from the root
BAR_NBOX = 1e-5                                                   # planted box half-width
NEEDLE_K, NEEDLE_NU = 7.8e-3, 1e-6                                # --cone: D = i K g / sqrt(|g|^2 + nu^2), the saturating non-analytic shape read off the diagnostic


class ConeD:
    """--cone: a synthetic D without the solver, D(s) = i K g/sqrt(|g|^2 + nu^2), g = s - z; far from z |D| = K and the phase is that of g (the plateau of the
    l = 3 upper zero, D ~ i K delta/|delta|), within nu of z D is linear in g.  Not holomorphic."""

    def __init__(self, z):
        self.z = z

    def D(self, s):
        g = complex(s) - self.z
        return 1j * NEEDLE_K * g / (abs(g) ** 2 + NEEDLE_NU ** 2) ** 0.5


def cmd_needle(a):
    """scan-and-fit polish of a zero on a plateau, then #366's secant and the 8 variants (as `l3`).  Per round: D on a (2m+1)^2 grid of spacing h around c,
    the grid point of least |D|, a least-squares complex-linear model D = d0 + d1 (s - s_k) on the 3 x 3 block about it, c = s_k - d0/d1, h = h/4.
    --plant RE,IM multiplies D by (s - p)/(s - q), q = p + NEEDLE_POLE (a zero beside a pole, the needle), and starts at p - NEEDLE_OFF.
    --cone (with --plant) replaces D by ConeD(p), the saturating non-analytic shape, no solver (the same start, scan and secant).
    mutations: plant_shift (the factor's zero is moved 1e-6, the expectation is not), scan_off (the start is 1e-5 off), fit_sign (c = s_k + d0/d1; fires NP-fit),
    box_out (the counted box is moved 1e-3), variant_noop (T.run_variants)"""
    import numpy as np
    mut = a.mutate
    p = factor = None
    if a.cone:
        spec = "cone"
        F.WIN_IM = 0.5
    else:
        F.ensure_star(O.L3_ALPHA)
        spec = F.spec_of(O.L3_ALPHA, mut)
        st, _ = CP.make_star(spec, 1e-10)
        F.WIN_IM = O.wim_of(float(st.w), mut)
        P = CP.problem(st, 3, rtol=CP.RTOL, phi_cut=CP.PHICUT)
    if a.plant:
        p = complex(*[float(x) for x in a.plant.split(",")])
        pz, q = p + (1e-6 if mut == "plant_shift" else 0.0), p + NEEDLE_POLE
        if a.cone:
            P = ConeD(pz)
        else:
            factor = lambda s: (s - pz) / (s - q)                              # noqa: E731
        c = p - NEEDLE_OFF
    else:
        c = complex(*[float(x) for x in a.start.split(",")])
    if mut == "scan_off":
        c += 1e-5
    start, cache, log = c, {}, []

    def Dv(s):
        key = (s.real, s.imag)
        if key not in cache:
            d = complex(P.D(s))
            if factor is not None:
                d *= factor(s)
            cache[key] = d
            log.append([s.real, s.imag, d.real, d.imag])
        return cache[key]

    def scan():
        h, m, rounds, c_ = NEEDLE_H0, NEEDLE_M0, [], start
        for rnd in range(1, NEEDLE_ROUNDS + 1):
            for _ in range(6):                                                  # the least-|D| grid point on the grid's edge: recentre there, same h
                ij = [(i, j) for i in range(-m, m + 1) for j in range(-m, m + 1)]
                vals = [abs(Dv(c_ + h * complex(i, j))) for i, j in ij]
                i0, j0 = ij[int(np.argmin(vals))]
                if max(abs(i0), abs(j0)) < m:
                    break
                c_ = c_ + h * complex(i0, j0)
            else:
                rounds.append(dict(round=rnd, h=h, edge=True))
                return rounds, c_
            sk = c_ + h * complex(i0, j0)
            blk = [sk + h * complex(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
            dv = np.array([Dv(s) for s in blk])
            A = np.column_stack([np.ones(9, dtype=complex), np.array(blk) - sk])
            (d0, d1), *_ = np.linalg.lstsq(A, dv, rcond=None)
            zhat = sk + d0 / d1 if mut == "fit_sign" else sk - d0 / d1
            resid = float(np.max(np.abs(A @ np.array([d0, d1]) - dv)) / np.max(np.abs(dv)))
            rounds.append(dict(round=rnd, h=h, best=[sk.real, sk.imag], absD_best=float(min(vals)), zhat=[zhat.real, zhat.imag], move=float(abs(zhat - c_)), resid=resid, edge=False))
            say(f"  round {rnd}: h {h:.1e}, least |D| {min(vals):.3e} at {sk.real:+.9e} {sk.imag:+.12e}i, zero of the linear model {zhat.real:+.10e} {zhat.imag:+.13e}i (move {abs(zhat - c_):.2e}, "
                f"model residual {resid:.2e}), {len(cache)} evaluations")
            c_, h, m = zhat, h / 4.0, NEEDLE_M
        return rounds, c_

    t0 = time.time()
    (res_scan, done) = F.limited(scan, a.limit)
    if not done:
        say("the scan hit the time limit")
        return 1
    rounds, c = res_scan
    edge = bool(rounds and rounds[-1].get("edge"))
    say(f"scan: {len(rounds)} rounds, estimate {c.real:+.10e} {c.imag:+.13e}i, {len(cache)} evaluations, {time.time() - t0:.0f} s" + ("  (stopped on the grid's edge)" if edge else ""))
    r = F.secant_fine(P, c, factor, 40, a.limit)
    z = r["s"]
    rec = dict(alpha=O.L3_ALPHA, spec=spec, status=r["status"], s=[z.real, z.imag], absD=r["absD"], last=r["last"], nD=r["n"], sec=r["sec"], move=float(abs(z - c)),
               bars=bool(r["status"] == "converged" and r["absD"] <= T.BAR_D and r["last"] <= T.BAR_STEP))
    say(f"l = 3, alpha_0 = {O.L3_ALPHA}: scan estimate -> s = {z.real:+.12e} {z.imag:+.14e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  ({rec['sec']:.0f} s)")
    fr = [(q["round"], abs(complex(*q["zhat"]) - z) / abs(complex(*q["best"]) - z)) for q in rounds if not q.get("edge") and abs(complex(*q["best"]) - z) >= FIT_FLOOR]
    fmax = max([x for _, x in fr], default=float("inf"))
    out = [("NP-scan the secant moves the scan's estimate by at most the scan bar", (not edge) and rec["move"] <= BAR_SCAN, f"|s - estimate| = {rec['move']:.2e} (bar {BAR_SCAN:g})"),
           ("NP-fit every round's linear model lands nearer the root than its grid point", bool(fr) and fmax <= BAR_FIT,
            f"ratios |zhat - s|/|s_k - s| by round {[(n, round(x, 3)) for n, x in fr]} (rounds with |s_k - s| >= {FIT_FLOOR:g}; bar {BAR_FIT:g}, at least one round)"),
           ("L3-root converges to the root bars", rec["bars"], f"|D| {rec['absD']:.1e} (bar {T.BAR_D:g}), last step {rec['last']:.1e} (bar {T.BAR_STEP:g}), status {rec['status']}")]
    res = dict(l=3, alpha=O.L3_ALPHA, plant=a.plant, mutate=mut, start=[start.real, start.imag], rounds=rounds, estimate=[c.real, c.imag], rec=rec, evals=log)
    if a.plant:
        err = abs(z - p)
        out.append(("L3-plant the planted zero is recovered", err <= T.BAR_PLANT, f"|s - p| = {err:.2e} (bar {T.BAR_PLANT:g})"))
        sh = 1e-3 if mut == "box_out" else 0.0
        out.append(("L3-box the root lies in the counted box", abs(z.real - sh - p.real) < BAR_NBOX and abs(z.imag - p.imag) < BAR_NBOX, f"|s - p| components {abs(z.real - sh - p.real):.1e}, {abs(z.imag - p.imag):.1e} (box half-width {BAR_NBOX:g})"))
    else:
        x0, x1, y0, y1 = O.L3_BOX if mut != "box_out" else (0.0, 1e-3, 0.005, 0.1)
        out.append(("L3-box the root lies in the counted box", x0 < z.real < x1 and y0 < z.imag < y1, f"s = {z.real:+.6e} {z.imag:+.6f}i, box Re [{x0:g}, {x1:g}], Im [{y0:g}, {y1:g}]"))
        if rec["bars"]:
            vs, done = F.limited(lambda: T.run_variants(rec["spec"], 3, z, mut), a.limit)
            if done:
                rec["variants"] = vs
                rec["class"], rec["spread"] = T.classify(rec["s"], vs, mut)
                vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in vs if not (v["absD"] <= T.BAR_D and v["last"] <= T.BAR_STEP)]
                lv = T.live_variants(rec)
                out.append(("L3-variants the 8 variants agree, each meets the root bars, each changed its parameter", rec["spread"] <= T.BAR_SPREAD and not vb and not lv,
                            f"spread {rec['spread']:.2e} (bar {T.BAR_SPREAD:g}), {len(vb)} variant roots miss the bars, liveness failures {lv}, class {rec['class']}"))
            else:
                out.append(("L3-variants the 8 variants agree", False, "the variants hit the time limit"))
    res["checks"] = [[n, bool(ok), d] for n, ok, d in out]
    for n, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n}: {d}")
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    return 0 if all(ok for _, ok, _ in out) else 1


# ---------------------------------------------------------------------------------------------------------------
# the dilute star's boxes: B3 (each box's planted count and its misplant), B4 (consistency with the tracked s1), B6 (#5's counts)
# ---------------------------------------------------------------------------------------------------------------
W_RE, D_RE = re.compile(r"winding = ([+-][0-9.]+)"), re.compile(r"difference ([+-][0-9.]+)")
# #5's boxes (phase2/nonradial/i5_boxes_output.txt, jobs n1_l2 and n3_l2): Re range, Im range, symmetric?, planted zeros expected inside, #5's printed count
BOXES5 = {"n1_l2": dict(re=(1e-4, 0.1), im=(0.0, 0.23), sym=True, planted=2, n5=0.0),
          "n3_l2": dict(re=(-1e-3, 1e-4), im=(0.01, 0.23), sym=False, planted=1, n5=0.0)}
FORMS = {"dil5": "#5's command unchanged (solve_star(0.7603), the weak-field star of #5)", "dils": "--star=a1.0096 (this task's chain star)"}
BAR_COUNT = 0.05


def cmd_dilute(a):
    """B3: each of the four boxes has rc 0, a count within 0.05 of an integer and a planted difference equal to the number of planted zeros inside (2 in the
    symmetric box n1_l2, 1 in the upper box n3_l2); its misplant run (same cache) has rc 1, planted difference 0 and the same count.  B4: a box that holds
    the tracked s1 at the dilute star (--track) counts at least 1.  B6: the unchanged #5 commands count what #5 printed.  Mutations: s1_in (B4 expects a zero
    in every box), n5_off (B6 expects #5's count + 1)."""
    root, mut = a.root or R512, a.mutate
    s1 = None
    if a.track:
        tr = json.load(open(a.track))
        end = [x for x in tr["stars"] if x.get("ok") and abs(x["alpha"] - ALPHA_DILUTE) < 1e-12 and not x.get("refine")]
        s1 = complex(*end[0]["s"]) if end else None
        say(f"tracked s1 at the dilute star: " + (f"{s1.real:+.10e} {s1.imag:+.12f}i" if s1 is not None else "none (the track does not reach it)"))

    def read(name):
        lf, rf = os.path.join(root, "logs", name + ".log"), os.path.join(root, "done", name + ".rc")
        if not (os.path.exists(lf) and os.path.exists(rf)):
            return None
        t = open(lf).read()
        w, d = W_RE.findall(t), D_RE.findall(t)
        return dict(rc=open(rf).read().strip(), w=float(w[-1]) if w else None, d=float(d[-1]) if d else None)

    out, counts = [], {}
    for form, what in FORMS.items():
        for box, b in BOXES5.items():
            name = f"{form}_{box}"
            r, m = read(name), read(name + "_m_misplant")
            if r is None or m is None:
                out.append((f"B3 {name}", False, "NOT RUN"))
                continue
            n = None if r["w"] is None else round(r["w"])
            ok = (r["rc"] == "0" and r["w"] is not None and abs(r["w"] - n) <= BAR_COUNT and r["d"] is not None and abs(r["d"] - b["planted"]) <= BAR_COUNT)
            okm = (m["rc"] == "1" and m["d"] is not None and abs(m["d"]) <= BAR_COUNT and m["w"] is not None and r["w"] is not None and abs(m["w"] - r["w"]) <= BAR_COUNT)
            out.append((f"B3 {name} ({what}), Re {b['re']}, Im {b['im']}", ok and okm,
                        f"count {r['w']}, planted difference {r['d']} (expected {b['planted']}), rc {r['rc']}; misplant: rc {m['rc']} (expected 1), difference {m['d']} (expected 0), count {m['w']}"))
            if ok and okm:
                counts[name] = n
                if form == "dil5":
                    want = b["n5"] + (1.0 if mut == "n5_off" else 0.0)
                    out.append((f"B6 {name} reproduces #5's count {b['n5']:+.0f}", abs(n - want) <= BAR_COUNT, f"count {n:+d} here against {want:+.0f}"))
            if s1 is not None and name in counts:
                im_in = (b["im"][0] <= abs(s1.imag) < b["im"][1]) if b["sym"] else (b["im"][0] < s1.imag < b["im"][1])
                inside = b["re"][0] < s1.real < b["re"][1] and im_in
                need = 1 if (inside or mut == "s1_in") else 0
                out.append((f"B4 {name} agrees with the tracked s1 ({'inside' if inside else 'outside'} the box{', forced by s1_in' if mut == 's1_in' and not inside else ''})",
                            counts[name] >= need, f"count {counts[name]} against at least {need}"))
    for n, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} dilute checks pass; counts {counts}")
    return 1 if bad else 0


LB_STARS = ("a1.0575", "a1.0550", "a1.0525")        # anchor (the last accepted star of the track), the lost star, one further
LB_BOX = dict(re=(-5e-4, 1.5e-3), im=(0.065, 0.125), plant=(-1.0e-6, 0.100))   # upper box of winding2 (--y0); s1 extrapolates to about 1.7e-4 + 0.090i at 1.055
# localization boxes on the lost star (declared in the raw README, amendment 8, after the counts at 1.0575 and 1.0550 were read): name, star, Re range, Im range, planted zero
LN_BOXES = (("ln1_a1.0550", "a1.0550", (-3e-4, 7e-4), (0.085, 0.095), (-1.0e-6, 0.0870)),
            ("ln2_a1.0550", "a1.0550", (-1e-4, 5e-4), (0.0885, 0.0910), (-1.0e-6, 0.0890)))


def lb_boxes():
    """every loss box: (name, star, Re range, Im range, planted zero)"""
    return [(f"lb_{sp}", sp, LB_BOX["re"], LB_BOX["im"], LB_BOX["plant"]) for sp in LB_STARS] + list(LN_BOXES)


def lb_jobs(names=None):
    """the loss-box jobs: a box on a star with its misplant run (same cache); lists/real3b.txt has the three wide ones, lists/real3c.txt the localization boxes"""
    out = []
    for name, sp, (x0, x1), (y0, y1), (pr, pi) in lb_boxes():
        if names and not name.startswith(names):
            continue
        c = f"$PY -u $NR/winding2.py 2 {x0:g} {x1:g} {y1:g} --y0={y0:g} --star={sp} --plant={pr:g},{pi:g} --cachedir=$R512/cache"
        out += [(name, c), (name + "_m_misplant", c + " --mutate=misplant")]
    return out


def cmd_lossbox(a):
    """LB1: each loss box has rc 0, a count within 0.05 of an integer and planted difference 1; its misplant run (same cache) has rc 1, difference 0 and the
    same count.  LB2: the anchor box counts at least 1 (s1 is a converged root of the track at the anchor).  The counts of the lost star and the further star are
    read against the anchor's: equal, fallen or risen.  The localization boxes (ln*) are only counted, no reading rule beyond LB1.  Mutation anchor_off: LB2 expects at least 2."""
    root, mut = a.root or R512, a.mutate
    out, cnt = [], {}

    def read(name):
        lf, rf = os.path.join(root, "logs", name + ".log"), os.path.join(root, "done", name + ".rc")
        if not (os.path.exists(lf) and os.path.exists(rf)):
            return None
        t = open(lf).read()
        w, d = W_RE.findall(t), D_RE.findall(t)
        return dict(rc=open(rf).read().strip(), w=float(w[-1]) if w else None, d=float(d[-1]) if d else None)

    for name, sp, rr, ii, pl in lb_boxes():
        if name.startswith("ln") and a.wide_only:
            continue
        r, m = read(name), read(name + "_m_misplant")
        if r is None or m is None:
            out.append((f"LB1 {name}", False, "NOT RUN"))
            continue
        n = None if r["w"] is None else round(r["w"])
        ok = r["rc"] == "0" and r["w"] is not None and abs(r["w"] - n) <= BAR_COUNT and r["d"] is not None and abs(r["d"] - 1) <= BAR_COUNT
        okm = m["rc"] == "1" and m["d"] is not None and abs(m["d"]) <= BAR_COUNT and m["w"] is not None and r["w"] is not None and abs(m["w"] - r["w"]) <= BAR_COUNT
        out.append((f"LB1 {name}", ok and okm, f"Re {rr}, Im {ii}: count {r['w']}, planted difference {r['d']} (expected 1), rc {r['rc']}; misplant: rc {m['rc']} (expected 1), difference {m['d']} (expected 0), count {m['w']}"))
        if ok and okm:
            cnt[name] = n
    anchor = "lb_" + LB_STARS[0]
    if anchor in cnt:
        need = 2 if mut == "anchor_off" else 1
        out.append((f"LB2 anchor {LB_STARS[0]} holds the tracked s1", cnt[anchor] >= need, f"count {cnt[anchor]} against at least {need}"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} loss-box checks pass; counts {cnt}")
    if anchor in cnt:
        for sp in LB_STARS[1:]:
            if "lb_" + sp in cnt:
                d = cnt["lb_" + sp] - cnt[anchor]
                say(f"READING {sp}: count {cnt['lb_' + sp]} against the anchor's {cnt[anchor]}: " + ("equal (a zero count unchanged in the box)" if d == 0 else f"{'fallen' if d < 0 else 'risen'} by {abs(d)}"))
    return 1 if bad else 0


def cmd_lbjobs(a):
    txt = "".join(f"{n}|{c}\n" for n, c in lb_jobs(tuple(a.only.split(",")) if a.only else None))
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def main():
    global MUTATE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    def common(q):
        q.add_argument("--plant", default=None, choices=[None] + list(O.PLANTS))
        q.add_argument("--dir", default="down", choices=["down", "up"])
        q.add_argument("--start-alpha", dest="start_alpha", type=float, default=1.10)
        q.add_argument("--end", type=float, default=ALPHA_DILUTE)
        q.add_argument("--ref0", type=float, default=F.FIRST_REF)
        q.add_argument("--hmax", type=float, default=O.STEP0)
        q.add_argument("--refine", action="store_true")
        q.add_argument("--predict", action="store_true", help="start each secant at the linear extrapolation of the last two roots")
        q.add_argument("--tail", type=int, default=3)

    b = sp.add_parser("build")
    b.add_argument("--start", type=float, default=1.10)
    b.add_argument("--install", action="store_true")
    b.add_argument("--mutate", default=None)
    s = sp.add_parser("stars")
    s.add_argument("--mutate", default=None)
    m = sp.add_parser("sim")
    common(m)
    t = sp.add_parser("track")
    common(t)
    t.add_argument("--start-json", dest="start_json", default=None)
    t.add_argument("--l", type=int, default=2)
    t.add_argument("--variants", default="v8", choices=["v8", "none"])
    t.add_argument("--limit", type=float, default=O.LIMIT)
    t.add_argument("--out", default=None)
    t.add_argument("--mutate", default=None)
    g = sp.add_parser("guard")
    g.add_argument("--limit", type=float, default=600.0)
    g.add_argument("--out", default=None)
    g.add_argument("--mutate", default=None)
    q3 = sp.add_parser("l3")
    q3.add_argument("--start", default=None, help="RE,IM")
    q3.add_argument("--plant", default=None, help="RE,IM")
    q3.add_argument("--limit", type=float, default=O.LIMIT)
    q3.add_argument("--out", default=None)
    q3.add_argument("--mutate", default=None)
    nd = sp.add_parser("needle")
    nd.add_argument("--start", default=None, help="RE,IM")
    nd.add_argument("--plant", default=None, help="RE,IM")
    nd.add_argument("--cone", action="store_true", help="synthetic saturating D (with --plant), no solver")
    nd.add_argument("--limit", type=float, default=O.LIMIT)
    nd.add_argument("--out", default=None)
    nd.add_argument("--mutate", default=None)
    bx = sp.add_parser("boxes")
    bx.add_argument("--tracks", required=True)
    bx.add_argument("--sb-all", dest="sb_all", action="store_true")
    bx.add_argument("--prefix", default="on_")
    bx.add_argument("--out", default=None)
    c = sp.add_parser("boxcheck")
    c.add_argument("--tracks", required=True)
    c.add_argument("--sb-all", dest="sb_all", action="store_true")
    c.add_argument("--prefix", default="on_")
    c.add_argument("--mutate", default=None)
    r = sp.add_parser("report")
    r.add_argument("--tracks", required=True)
    di = sp.add_parser("dilute")
    di.add_argument("--root", default=None, help="folder with logs/ and done/ (default $R512)")
    di.add_argument("--track", default=None, help="the s1 track json (B4 needs the tracked s1 at the dilute star)")
    di.add_argument("--mutate", default=None)
    lj = sp.add_parser("lbjobs")
    lj.add_argument("--out", default=None)
    lj.add_argument("--only", default=None, help="name prefixes, comma-separated (lb_, ln)")
    lb = sp.add_parser("lossbox")
    lb.add_argument("--root", default=None, help="folder with logs/ and done/ (default $R512)")
    lb.add_argument("--mutate", default=None)
    lb.add_argument("--wide-only", dest="wide_only", action="store_true", help="skip the localization boxes (ln*)")
    a = ap.parse_args()
    MUTATE = getattr(a, "mutate", None)
    if MUTATE == "round_end" and hasattr(a, "end"):                               # the end of the track is the star of alpha_0 rounded to 4 digits, 1.0096
        a.end = round(a.end, 4)
    if a.cmd == "needle" and a.cone and not a.plant:
        ap.error("--cone needs --plant")
    if a.cmd in ("l3", "needle") and not (a.start or a.plant):
        ap.error(f"{a.cmd} needs --start or --plant")
    if a.cmd in ("build", "track", "stars", "guard", "l3", "needle") and not os.path.realpath(STARS).startswith(os.path.realpath(R512)):
        ap.error(f"CP_SNAP must point into {R512} (stars are built beside it); it is {CP.SNAP}")
    if a.cmd == "track" and not a.plant and not a.start_json:
        ap.error("a real track needs --start-json")
    return {"build": cmd_build, "stars": O.cmd_stars, "sim": O.cmd_sim, "track": O.cmd_track, "guard": O.cmd_guard, "l3": O.cmd_l3, "needle": cmd_needle, "boxes": O.cmd_boxes,
            "boxcheck": O.cmd_boxcheck, "report": O.cmd_report, "dilute": cmd_dilute, "lbjobs": cmd_lbjobs, "lossbox": cmd_lossbox}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
