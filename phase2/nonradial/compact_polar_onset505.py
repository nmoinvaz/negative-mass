#!/usr/bin/env python
"""#505: follow #502's growing l = 2 zero s1 of the compact phantom star's polar determinant from alpha_0 = 1.25 down to 1.10 and from 1.30 upward,
find where Re s changes sign (a bracket), and keep every check able to fail.  Imports compact_polar_track502_fine.py (and through it
compact_polar_track502.py, compact_polar.py, compact_polar_zero366.py) unchanged: #366's secant, the bars, the 8 variants, the window rule, the star limit.

    python compact_polar_onset505.py stars   [--mutate=star_shift]                                  S1: own stars against #6's rows and phantom_family.txt
    python compact_polar_onset505.py sim     --plant=P4|P5|P6 [--hmax=0.01] [--refine]              expected sequence of a planted zero (pure arithmetic)
    python compact_polar_onset505.py track   --dir=down|up --start-json=I502/runs/fine_s1.json --start-alpha=1.25 --end=1.10 [--out=F.json]
                                             [--plant=P4|P5|P6 --ref0=2e-3] [--hmax=0.01] [--refine] [--tail=3] [--variants=v8|none] [--predict] [--mutate=NAME]
    python compact_polar_onset505.py guard   [--mutate=wim_const] [--out=F.json]                    P7: a planted zero outside the per-star window
    python compact_polar_onset505.py l3      --start=RE,IM | --plant=RE,IM [--mutate=NAME] [--out=F.json]   l = 3 zero near the axis at 1.30: secant, bars, 8 variants
    python compact_polar_onset505.py boxes   --tracks=F1.json,F2.json [--out=lists/boxes.txt] [--sb-all]
    python compact_polar_onset505.py boxcheck --tracks=F1.json,F2.json [--mutate=box_swap]
    python compact_polar_onset505.py report  --tracks=F1.json,F2.json

Env: CP_SNAP = $R505/stars505/snap (own stars, built by `compact_polar.py stars`; I6-mac and I502-rpi5 are only read), R505 = the raw folder.
Rules and bars: raw README, "Declaration".  Mutations (each fires the checks named there): star_shift, no_window, timeout, secant_cap, sign_flip,
bracket_shift, variant_noop, wim_const, box_swap, predict_sign (with --predict).
"""
import argparse
import json
import math
import os
import re
import sys

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_track502_fine as F            # noqa: E402
sys.argv = sys_argv

T, CP, say = F.T, F.CP, F.T.say

R505 = os.environ.get("R505", os.path.expanduser("~/Source/negative-mass-raw/I505-rpi5"))
R502_RAW = os.environ.get("R502", os.path.expanduser("~/Source/negative-mass-raw/I502-rpi5"))
FAMILY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "radial", "phantom_family.txt")
STEP0, HMIN, RATIO, REF_FLOOR, LIMIT = F.STEP0, F.HMIN, F.RATIO, F.REF_FLOOR, F.LIMIT
BAR_START = 1e-11          # T1': the start root re-solved on my star against #502's accepted root
BRACKET_WIDTH = 0.0025     # a bracket is bisected until it is this narrow
WIN_FRAC = 0.88            # WIN_IM(w) = min(0.5, WIN_FRAC (1 - w)): the branch points of k are at Im s = +-(1 - w)
PLANT_P4_START = 1.30


# ---------------------------------------------------------------------------------------------------------------
# planted zeros: D(s) is multiplied by (s - p(alpha)); the expected sequence is computed from p alone (simulate)
# ---------------------------------------------------------------------------------------------------------------
def p5(a):
    """down from 1.25 (second design; the first, with Re slopes 0.5 and 8, moved the plant 0.04 per step and the secant lost it, devG_P5): Re p = 6e-4 - 0.01 (1.25 - a) to 1.20
    (1e-4), then -0.05 per unit to 1.18 (crosses 0 at 1.198), then -0.8 per unit; Im p = 0.12 + 0.02 (1.25 - a)"""
    if a >= 1.20 - 1e-9:
        re = 6e-4 - 0.01 * (1.25 - a)
    elif a >= 1.18 - 1e-9:
        re = 1e-4 - 0.05 * (1.20 - a)
    else:
        re = -9e-4 - 0.8 * (1.18 - a)
    return complex(re, 0.12 + 0.02 * (1.25 - a))


def p6(a):
    """up from 1.30: Re p = 1e-4 - 2e-4 (a - 1.30) to 1.40 (8e-5), then -0.3 per unit (crosses 0 at 1.400267); Im p = 0.11 - 0.02 (a - 1.30)"""
    re = 1e-4 - 2e-4 * (a - 1.30) if a <= 1.40 + 1e-9 else 8e-5 - 0.3 * (a - 1.40)
    return complex(re, 0.11 - 0.02 * (a - 1.30))


PLANTS = {"P4": F.p4, "P5": p5, "P6": p6}
P7_ALPHA, P7_P, P7_START = 1.50, complex(0.02, 0.49), complex(0.02, 0.47)      # design 1 (2.00, p 0.02 + 0.40i, start 0.30i) timed out: D costs > 150 s per evaluation there; design 2 (1.50, start 0.30i) did not converge in 40 evaluations


def wim_of(w, mutate):
    return 0.5 if mutate == "wim_const" else min(0.5, WIN_FRAC * (1.0 - w))


def next_node(a, dirn):
    """the multiple of 0.01 strictly below (dirn < 0) or above (dirn > 0) a"""
    x = round(a * 100, 6)
    return round((math.ceil(x) - 1 if dirn < 0 else math.floor(x) + 1) / 100.0, 4)


def target_of(al_prev, h, dirn, end):
    tgt = al_prev + dirn * h
    if not F.is_node(al_prev) or h < STEP0 - 1e-12:
        nn = next_node(al_prev, dirn)
        tgt = max(tgt, nn) if dirn < 0 else min(tgt, nn)
    tgt = max(tgt, end) if dirn < 0 else min(tgt, end)
    return round(tgt, 4)


def bracket_sorted(stars, mutate=None):
    """the pair of adjacent accepted stars (sorted by alpha_0) whose class changes between growing and not growing: (alpha_lo, alpha_hi, growing side)"""
    acc = sorted((s for s in stars if s.get("ok") and s.get("class") not in (None, "lost")), key=lambda s: s["alpha"])
    for lo, hi in zip(acc[:-1], acc[1:]):
        if (lo["class"] == "growing") != (hi["class"] == "growing"):
            shift = 0.05 if mutate == "bracket_shift" else 0.0
            return [lo["alpha"], hi["alpha"] + shift, "lo" if lo["class"] == "growing" else "hi"]
    return None


def simulate(plant, a0, end, dirn, ref0, hmax, refine=False, tail=3):
    """the accepted alphas, the rejected steps and the bracket of a planted zero that is recovered exactly at every star (the rules of `track` applied to p alone)"""
    s_prev, al_prev, h, prev_move = plant(a0), a0, hmax, None
    acc, rej, tail_left = [a0], [], None
    while (al_prev - end) * dirn < -1e-9:
        al = target_of(al_prev, h, dirn, end)
        s = plant(al)
        move, ref = abs(s - s_prev), (ref0 if prev_move is None else max(prev_move, REF_FLOOR))
        at_min = h <= HMIN + 1e-12
        if move > T.BAR_JUMP:
            reason = "jump"
        elif move / ref > RATIO and not at_min:
            reason = "ratio"
        else:
            reason = "accepted"
        if reason != "accepted":
            if at_min:
                return dict(acc=acc, rej=rej, bracket=None, lost=al, reason=reason)
            rej.append((al_prev, al, reason))
            h /= 2
            continue
        acc.append(al)
        changed = (s.real > 0) != (s_prev.real > 0)
        s_prev, al_prev, prev_move = s, al, move
        h = min(2 * h, hmax)
        if changed and tail_left is None:
            tail_left = tail
        elif tail_left is not None:
            tail_left -= 1
        if tail_left is not None and tail_left <= 0:
            break
    cl = {a: ("growing" if plant(a).real > 0 else "decaying") for a in acc}
    br = bracket_sorted([dict(alpha=a, ok=True, **{"class": c}) for a, c in cl.items()])
    if refine and br:
        lo, hi = br[0], br[1]
        while hi - lo > BRACKET_WIDTH + 1e-9:
            mid = round((lo + hi) / 2, 4)
            acc.append(mid)
            if (plant(mid).real > 0) == (plant(lo).real > 0):
                lo = mid
            else:
                hi = mid
        br = [lo, hi, br[2]]
    return dict(acc=acc, rej=rej, bracket=br, lost=None, reason=None)


# ---------------------------------------------------------------------------------------------------------------
# the track
# ---------------------------------------------------------------------------------------------------------------
def attempt(l, al, s_prev, plant, mutate, limit, first):
    """one_attempt of #502 with the per-star window guard"""
    F.ensure_star(al)
    st, _ = CP.make_star(F.spec_of(al, mutate), 1e-10)
    F.WIN_IM = wim_of(float(st.w), mutate)
    rec, P = F.one_attempt(l, al, s_prev, plant, mutate, limit, first)
    rec["wim"] = F.WIN_IM
    return rec, P


def classify_star(rec, a, l, z):
    if a.variants == "v8" and not a.plant:
        vs, done = F.limited(lambda: T.run_variants(rec["spec"], l, z, a.mutate), a.limit)
        if not done:
            return False
        rec["variants"] = vs
        rec["class"], rec["spread"] = T.classify(rec["s"], vs, a.mutate)
        say(f"  class {rec['class']}, spread over the 8 {rec['spread']:.2e} (bar {T.BAR_SPREAD:g})")
    else:
        rec["class"] = "growing" if (-z.real if a.mutate == "sign_flip" else z.real) > 0 else "decaying"
    return True


def cmd_track(a):
    l, plant, limit = a.l, PLANTS[a.plant] if a.plant else None, a.limit
    dirn = -1 if a.dir == "down" else 1
    src = json.load(open(a.start_json)) if a.start_json else None
    if plant:
        s_start, ref0 = plant(a.start_alpha) + T.PLANT_OFFSET, a.ref0
    else:
        acc = [s for s in src["stars"] if s.get("ok")]
        s0 = next(s for s in acc if abs(s["alpha"] - a.start_alpha) < 1e-9)
        nb = next(s for s in acc if abs(s["alpha"] - (a.start_alpha - dirn * STEP0)) < 1e-9)       # the accepted star on the far side
        s_start, ref0 = complex(*s0["s"]), max(abs(complex(*s0["s"]) - complex(*nb["s"])), REF_FLOOR)
    res = dict(zero=a.plant or "s1", l=l, plant=a.plant, mutate=a.mutate, dir=a.dir, stars=[], attempts=[], lost_at=None, given_up_at=None, reason=None,
               start=[s_start.real, s_start.imag], start_source=a.start_json,
               params=dict(STEP0=STEP0, HMIN=HMIN, HMAX=a.hmax, RATIO=RATIO, REF_FLOOR=REF_FLOOR, LIMIT=limit, WIN_RE=F.WIN_RE, WIN_FRAC=WIN_FRAC, ref0=ref0,
                           A_START=a.start_alpha, A_END=a.end, TAIL=a.tail, REFINE=a.refine))

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    def fail(al, rec, why):
        say(f"  GIVEN UP/LOST at alpha_0 = {al:.4f}: {why}; last s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last step {rec['last']:.1e}")

    t = __import__("time").time()
    rec, P = attempt(l, a.start_alpha, s_start, plant, a.mutate, limit, True)
    rec["jump"], rec["h"], rec["hnom"], rec["reason"], rec["start"] = float(abs(complex(*rec["s"]) - s_start)), 0.0, 0.0, "start", True
    rec["a_from"] = a.start_alpha
    if not plant:
        rec["d_source"] = float(abs(complex(*rec["s"]) - (s_start + (1e-10 if a.mutate == "start_offset" else 0.0))))   # T1'
    ok0 = rec["bars"] and rec["jump"] <= T.BAR_JUMP
    res["attempts"].append(dict(rec, ok=ok0))
    say(f"alpha_0 = {a.start_alpha:.4f} (start): s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  "
        f"ident {'ok' if rec['ident']['ok'] else 'FAIL'}  wim {rec['wim']:.4f}  ({__import__('time').time() - t:.0f} s)"
        + ("" if plant else f"  |s - s_502| = {rec['d_source']:.2e} (bar {BAR_START:g})"))
    if not ok0:
        res["lost_at" if rec["status"] != "timeout" else "given_up_at"] = a.start_alpha
        res["reason"] = rec["status"] if rec["status"] != "converged" else "start root misses the bars"
        fail(a.start_alpha, rec, res["reason"])
        res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
        return finish(a, res, save, P=None)
    rec["ok"], rec["prev"] = True, rec["s"]
    if not classify_star(rec, a, l, complex(*rec["s"])):
        rec["ok"], rec["class"] = False, "undetermined"
        res["stars"].append(rec)
        res["given_up_at"], res["reason"] = a.start_alpha, "timeout in the variants"
        fail(a.start_alpha, rec, "the variants passed the star limit")
        return finish(a, res, save, P=None)
    res["stars"].append(rec)
    save()

    s_prev, al_prev, h, prev_move, tail_left, cls_prev = complex(*rec["s"]), a.start_alpha, a.hmax, None, None, rec["class"]
    if plant:                                                                       # the root before s_prev, for --predict
        al_pp = a.start_alpha - dirn * STEP0
        s_pp = plant(al_pp)
    else:
        al_pp, s_pp = nb["alpha"], complex(*nb["s"])
    while (al_prev - a.end) * dirn < -1e-9:
        al = target_of(al_prev, h, dirn, a.end)
        ref = ref0 if prev_move is None else max(prev_move, REF_FLOOR)
        t = __import__("time").time()
        s_guess = s_prev
        if a.predict:                                                               # the secant starts at the linear extrapolation of the last two roots
            step = (s_prev - s_pp) * (abs(al - al_prev) / abs(al_prev - al_pp))
            s_guess = s_prev - step if a.mutate == "predict_sign" else s_prev + step
        rec, P = attempt(l, al, s_guess, plant, a.mutate, limit, False)
        z = complex(*rec["s"])
        rec.update(prev=[s_prev.real, s_prev.imag], move=float(abs(z - s_prev)))    # move and ratio are measured from the previous root, not from the start point
        if a.predict:
            rec.update(guess=[s_guess.real, s_guess.imag], start_err=float(abs(z - s_guess)))
        rec.update(h=float(abs(al_prev - al)), hnom=h, ref=ref, ratio=rec["move"] / ref, jump=rec["move"], a_from=al_prev)
        at_min = h <= HMIN + 1e-12
        if rec["status"] in ("timeout", "window"):
            reason = rec["status"]
        elif not rec["bars"]:
            reason = "nonconv"
        elif rec["move"] > T.BAR_JUMP:
            reason = "jump"
        elif rec["ratio"] > RATIO and a.mutate != "no_window" and not at_min:
            reason = "ratio"
        else:
            reason = "accepted"
        rec["reason"] = reason
        res["attempts"].append(dict(rec, ok=reason == "accepted"))
        say(f"alpha_0 = {al:.4f} (from {al_prev:.4f}, h {rec['h']:.4f}, nominal {h:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  "
            f"move {rec['move']:.2e} = {rec['ratio']:.1f} x ref {ref:.1e}  evals {rec['nD']}  {reason.upper()}  ident {'ok' if rec['ident']['ok'] else 'FAIL'}  wim {rec['wim']:.4f}  "
            f"({__import__('time').time() - t:.0f} s)" + (f"  planted error {rec['err']:.2e}" if plant else ""))
        save()
        if reason == "timeout":
            res["given_up_at"], res["reason"] = al, "timeout"
            fail(al, rec, f"the star passed {limit:.0f} s without a root (not converged)")
            break
        if reason != "accepted":
            if at_min:
                res["lost_at"], res["reason"] = al, reason
                fail(al, rec, f"{reason} at the smallest step {HMIN}")
                break
            h /= 2
            continue
        rec["ok"], rec["prev"] = True, [s_prev.real, s_prev.imag]
        if not classify_star(rec, a, l, z):
            rec["ok"], rec["class"] = False, "undetermined"
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = al, "timeout in the variants"
            fail(al, rec, "the variants passed the star limit")
            break
        res["stars"].append(rec)
        save()
        CP._cache.clear()
        s_pp, al_pp = s_prev, al_prev
        s_prev, al_prev, prev_move = z, al, rec["move"]
        h = min(2 * h, a.hmax)
        if (rec["class"] == "growing") != (cls_prev == "growing") and tail_left is None:
            tail_left = a.tail
            say(f"  class change {cls_prev} -> {rec['class']} at {al:.4f}: {a.tail} more stars, then the bracket is refined" if a.tail else f"  class change at {al:.4f}")
        elif tail_left is not None:
            tail_left -= 1
        cls_prev = rec["class"]
        if tail_left is not None and tail_left <= 0:
            break
    return finish(a, res, save, P=None)


def finish(a, res, save, P=None):
    res["bracket"] = bracket_sorted(res["stars"], a.mutate)
    if a.refine and res["bracket"] and not res["lost_at"] and not res["given_up_at"]:
        refine(a, res, save)
        res["bracket"] = bracket_sorted(res["stars"], a.mutate)
    acc = [s["alpha"] for s in res["stars"] if s.get("ok")]
    res["reached"] = (min(acc) if a.dir == "down" else max(acc)) if acc else None
    say(f"reached alpha_0 = {res['reached']}; lost at {res['lost_at']}; given up at {res['given_up_at']} ({res['reason']}); bracket {res['bracket']}")
    save()
    return 0


def refine(a, res, save):
    """bisect the bracket (alpha_lo, alpha_hi) until its width is <= BRACKET_WIDTH; each star from the root of the growing side, with its 8 variants"""
    plant = PLANTS[a.plant] if a.plant else None
    import time
    while True:
        br = bracket_sorted(res["stars"])
        lo, hi, side = br
        if hi - lo <= BRACKET_WIDTH + 1e-9:
            return
        mid = round((lo + hi) / 2, 4)
        grow = next(s for s in res["stars"] if s.get("ok") and abs(s["alpha"] - (lo if side == "lo" else hi)) < 1e-9)
        s_from = complex(*grow["s"])
        t = time.time()
        rec, _ = attempt(a.l, mid, s_from, plant, a.mutate, a.limit, False)
        z = complex(*rec["s"])
        rec.update(h=float(abs(grow["alpha"] - mid)), hnom=float(abs(grow["alpha"] - mid)), ref=float("nan"), ratio=float("nan"), jump=rec["move"], a_from=grow["alpha"], refine=True)
        ok = rec["bars"] and rec["move"] <= T.BAR_JUMP
        rec["reason"] = "accepted" if ok else ("timeout" if rec["status"] == "timeout" else "nonconv")
        res["attempts"].append(dict(rec, ok=ok))
        say(f"refine alpha_0 = {mid:.4f} (bracket {lo:.4f} .. {hi:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  "
            f"{rec['reason'].upper()}  ({time.time() - t:.0f} s)")
        if not ok:
            res["reason"] = "refine failed at %.4f: %s" % (mid, rec["reason"])
            res["lost_at"] = mid if rec["reason"] != "timeout" else None
            res["given_up_at"] = mid if rec["reason"] == "timeout" else None
            res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
            save()
            return
        rec["ok"], rec["prev"] = True, [s_from.real, s_from.imag]
        if not classify_star(rec, a, a.l, z):
            rec["ok"], rec["class"] = False, "undetermined"
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = mid, "timeout in the variants"
            save()
            return
        res["stars"].append(rec)
        save()
        CP._cache.clear()


# ---------------------------------------------------------------------------------------------------------------
# P7: a planted zero outside the per-star window
# ---------------------------------------------------------------------------------------------------------------
def cmd_guard(a):
    """at alpha_0 = 1.50 the branch point is at Im s = 1 - w = 0.5347 and WIN_IM = 0.4705; p = 0.02 + 0.49i is outside the window, inside the constant 0.5 and below the
    branch point; the secant from 0.02 + 0.47i must leave the window (status window), whichever way it approaches p; with --mutate=wim_const (0.5) it reaches p"""
    rec, _ = attempt(2, P7_ALPHA, P7_START, lambda al: P7_P, a.mutate, a.limit, True)
    say(f"P7 at alpha_0 = {P7_ALPHA}: status {rec['status']}, s = {rec['s'][0]:+.8e} {rec['s'][1]:+.10e}i, evals {rec['nD']}, wim {rec['wim']:.4f}, error {rec['err']:.2e}, {rec['sec']:.0f} s")
    res = dict(rec=rec, mutate=a.mutate)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    ok = rec["status"] == "window" and rec["wim"] < P7_P.imag < 0.5
    say(f"{'PASS' if ok else 'FAIL'}  F9 the planted zero outside the per-star window is not accepted (status {rec['status']}; window {rec['wim']:.4f} < Im p {P7_P.imag} < 0.5)")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------
# L3: polish of an l = 3 zero near the axis at alpha_0 = 1.30 (the box of the count is Re s in [-1e-3, 1e-3], Im s in [0.005, 0.3])
# ---------------------------------------------------------------------------------------------------------------
L3_ALPHA, L3_BOX = 1.30, (-1e-3, 1e-3, 0.005, 0.3)


def cmd_l3(a):
    """secant on the l = 3 determinant from --start with the bars of part 1, then the 8 variants; --plant RE,IM multiplies D by (s - p) and starts 2.8e-4 off p;
    mutations: plant_shift (the factor's zero is moved 1e-6, the expectation is not), variant_noop (T.run_variants), box_out (the box is the wrong half)"""
    plant = None
    if a.plant:
        p = complex(*[float(x) for x in a.plant.split(",")])
        shift = 1e-6 if a.mutate == "plant_shift" else 0.0
        plant = lambda al, q=p + shift: q                                     # noqa: E731
        s0 = p + T.PLANT_OFFSET
    else:
        s0 = complex(*[float(x) for x in a.start.split(",")])
    rec, P = attempt(3, L3_ALPHA, s0, plant, a.mutate, a.limit, True)
    z = complex(*rec["s"])
    say(f"l = 3, alpha_0 = {L3_ALPHA}: start {s0.real:+.6e} {s0.imag:+.6f}i -> s = {z.real:+.12e} {z.imag:+.14e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  ({rec['sec']:.0f} s)")
    out = [("L3-root " + ("plant " + a.plant if a.plant else "start " + a.start) + " converges to the root bars", rec["bars"], f"|D| {rec['absD']:.1e} (bar {T.BAR_D:g}), last step {rec['last']:.1e} (bar {T.BAR_STEP:g}), status {rec['status']}")]
    res = dict(l=3, alpha=L3_ALPHA, plant=a.plant, mutate=a.mutate, start=[s0.real, s0.imag], rec=rec)
    if a.plant:
        p = complex(*[float(x) for x in a.plant.split(",")])
        err = abs(z - p)
        out.append(("L3-plant the planted zero is recovered", err <= T.BAR_PLANT, f"|s - p| = {err:.2e} (bar {T.BAR_PLANT:g})"))
    else:
        x0, x1, y0, y1 = L3_BOX if a.mutate != "box_out" else (0.0, 1e-3, 0.005, 0.1)
        out.append(("L3-box the root lies in the counted box", x0 < z.real < x1 and y0 < z.imag < y1, f"s = {z.real:+.6e} {z.imag:+.6f}i, box Re [{x0:g}, {x1:g}], Im [{y0:g}, {y1:g}]"))
        if rec["bars"]:
            vs, done = F.limited(lambda: T.run_variants(rec["spec"], 3, z, a.mutate), a.limit)
            if done:
                rec["variants"] = vs
                rec["class"], rec["spread"] = T.classify(rec["s"], vs, a.mutate)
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
# S1: own stars against #6's rows and phantom_family.txt
# ---------------------------------------------------------------------------------------------------------------
def cmd_stars(a):
    mine = [json.loads(x) for x in open(os.path.join(F.STARS, "follow.jsonl"))]
    i6 = [json.loads(x) for x in open(F.I6_FOLLOW)]
    fam = [(float(r[0]), float(r[1])) for r in (l.split() for l in open(FAMILY) if not l.startswith("#")) if len(r) >= 2]
    out, n6, nf = [], 0, 0
    for m in mine:
        al = m["alpha_c"]
        node = round(al, 2)
        if abs(al - node) > 1e-9 or not m["target"] or node > 2.0 + 1e-9:
            continue
        sh = 0.05 if a.mutate == "star_shift" else 0.0
        r6 = [r for r in i6 if abs(r["alpha_c"] - (al + sh if al < 1.299 else al - sh)) < 1e-9]
        rf = [(x, w) for x, w in fam if abs(x - (al + 2 * sh if al < 1.95 else al - 2 * sh)) < 1.5e-6]
        for r in r6:
            dw = abs(m["w"] - r["w"])
            ok = dw <= T.BAR_W and abs(m["alpha_c"] - node) <= 1e-9 and abs(r["alpha_c"] - al) <= 1e-9
            out.append(ok), say(f"{'PASS' if ok else 'FAIL'}  S1 {node:.2f} against I6-mac row: |w - w_6| = {dw:.2e} (bar {T.BAR_W:g})")
            n6 += 1
        for x, w in rf:
            dw = abs(m["w"] - w)
            ok = dw <= T.BAR_W and abs(x - node) <= 1.5e-6
            out.append(ok), say(f"{'PASS' if ok else 'FAIL'}  S1 {node:.2f} against phantom_family.txt row: |w - w_fam| = {dw:.2e} (bar {T.BAR_W:g})")
            nf += 1
    bad = out.count(False)
    say(f"{len(out) - bad} of {len(out)} S1 checks pass ({n6} against I6-mac, {nf} against phantom_family.txt); own rows {len(mine)}, snapshots {len(os.listdir(CP.SNAP))}")
    return 1 if bad or not out else 0


# ---------------------------------------------------------------------------------------------------------------
# checks, boxes, report
# ---------------------------------------------------------------------------------------------------------------
def window_violations(tr):
    """F3: the window rule recomputed from the accepted stars of the main chain (the start star and the refinement stars are outside it)"""
    bad, prev_move, prev = [], None, None
    ref0 = tr["params"]["ref0"]
    for st in tr["stars"]:
        if not st.get("ok") or st.get("refine"):
            continue
        if prev is not None:
            move = abs(complex(*st["s"]) - complex(*prev["s"]))
            ref = ref0 if prev_move is None else max(prev_move, REF_FLOOR)
            if move > RATIO * ref * (1 + 1e-9) and st.get("hnom", STEP0) > HMIN + 1e-12:
                bad.append(f"{prev['alpha']:.4f} -> {st['alpha']:.4f}: move {move:.2e} = {move / ref:.1f} x ref {ref:.1e}")
            prev_move = move
        prev = st
    return bad


def expected_of(tr):
    p = tr["params"]
    return simulate(PLANTS[tr["plant"]], p["A_START"], p["A_END"], -1 if tr["dir"] == "down" else 1, p["ref0"], p["HMAX"], p["REFINE"], p["TAIL"])


P4_ALPHAS = F.P4_ALPHAS
P4_REJECT = [(1.28, 1.27, "ratio")]


def checks_track(tr):
    out = []
    st = tr["stars"]
    acc = [s for s in st if s.get("ok")]
    z = tr["zero"]
    p = tr["params"]
    if tr["plant"]:
        ex = expected_of(tr)
        main = [s for s in acc if not s.get("refine")]
        errs = [s["err"] for s in acc]
        al = [s["alpha"] for s in acc]
        rej = [(x["a_from"], x["alpha"], x["reason"]) for x in tr["attempts"] if not x["ok"]]
        out.append((f"F1 {z} recovered, sequence and rejections", al == ex["acc"] and bool(errs) and max(errs) <= T.BAR_PLANT and rej == ex["rej"],
                    f"accepted {al} (expected {ex['acc']}), max error {max(errs) if errs else float('nan'):.2e} (bar {T.BAR_PLANT:g}), rejected {rej} (expected {ex['rej']})"))
        br = tr.get("bracket")
        out.append((f"F2 {z} bracket", br == ex["bracket"], f"bracket {br} (expected {ex['bracket']})"))
        if tr["plant"] == "P4":
            lit = tr["params"]["A_START"] == 1.30 and tr["dir"] == "down" and ex["acc"] == P4_ALPHAS and ex["rej"] == P4_REJECT and ex["bracket"] == [1.275, 1.28, "hi"]
            if tr["params"]["A_END"] == 1.25 and not tr["params"]["REFINE"]:                       # the full declared run only (a shortened mutation run ends earlier)
                out.append(("F1 P4 simulator equals the declared sequence (1.30, 1.29, 1.28, 1.275, 1.27, 1.26, 1.25; one rejection 1.28 -> 1.27; bracket (1.275, 1.28) growing side hi)",
                            lit, f"simulated {ex['acc']} {ex['rej']} {ex['bracket']}"))
    bad = window_violations(tr)
    out.append((f"F3 {z} window rule holds on every accepted step", not bad, "; ".join(bad) if bad else f"{max(len([s for s in acc if not s.get('refine')]) - 1, 0)} accepted steps"))
    reached_ok = tr["reached"] is not None and (tr["reached"] <= p["A_END"] + 1e-9 if tr["dir"] == "down" else tr["reached"] >= p["A_END"] - 1e-9)
    stopped_on_bracket = bool(tr.get("bracket")) and p.get("TAIL") is not None and not tr["lost_at"] and not tr["given_up_at"]
    out.append((f"F4 {z} reaches {p['A_END']} ({tr['dir']}) or stops after its tail past the bracket", tr["lost_at"] is None and tr["given_up_at"] is None and (reached_ok or stopped_on_bracket),
                f"reached {tr['reached']}" + (f"; lost at {tr['lost_at']}: {tr['reason']}" if tr["lost_at"] else "") + (f"; stopped after the bracket {tr['bracket']}" if stopped_on_bracket and not reached_ok else "")))
    pr = [s for s in acc if "start_err" in s and not s.get("start") and not s.get("refine")]
    if pr:
        worst = max(pr, key=lambda s: s["start_err"] / s["move"])
        out.append((f"P8 {z} predictor starts nearer to the root than the previous root", all(s["start_err"] < s["move"] for s in pr),
                    f"{len(pr)} accepted stars, worst start_err/move {worst['start_err'] / worst['move']:.3f} at {worst['alpha']:.4f}, "
                    f"max start_err {max(s['start_err'] for s in pr):.2e}"))
    gu = tr["given_up_at"]
    last = tr["attempts"][-1] if tr["attempts"] else None
    out.append((f"F5 {z} no star given up at the limit", gu is None,
                "no star passed the limit" if gu is None else f"given up at {gu}: s = {last['s'][0]:+.6e} {last['s'][1]:+.9f}i, |D| {last['absD']:.1e}, last step {last['last']:.1e} (record complete)"))
    out.append((f"F6 {z} star identity at every star", all(s["ident"]["ok"] for s in st),
                "dac max %.1e, dw max %.1e" % (max(s["ident"]["dac"] for s in st), max(s["ident"]["dw"] for s in st))))
    bw = [x for x in tr["attempts"] if abs(x["wim"] - min(0.5, WIN_FRAC * (1.0 - x["ident"]["w"]))) > 1e-12]
    out.append((f"F8 {z} window guard = min(0.5, {WIN_FRAC} (1 - w)) at every attempt", not bw,
                f"{len(tr['attempts'])} attempts, " + (f"{len(bw)} differ, first at {bw[0]['alpha']:.4f}: {bw[0]['wim']:.4f}" if bw else "all equal")))
    if not tr["plant"]:
        s0 = next((s for s in st if s.get("start")), None)
        if s0 is not None and "d_source" in s0:
            out.append((f"T1' {z} start root re-solved on my star equals #502's", s0["d_source"] <= BAR_START, f"|s - s_502| = {s0['d_source']:.2e} (bar {BAR_START:g})"))
        for s in acc:
            if "variants" not in s:
                continue
            vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in s["variants"] if not (v["absD"] <= T.BAR_D and v["last"] <= T.BAR_STEP)]
            lv = T.live_variants(s)
            out.append((f"F7 {z} {s['alpha']:.4f} variants", s["spread"] <= T.BAR_SPREAD and not vb and not lv,
                        f"spread {s['spread']:.2e} (bar {T.BAR_SPREAD:g}), {len(vb)} variant roots miss the root bars, liveness failures {lv}, class {s['class']}"))
    return out


def cmd_report(a):
    allc = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        say(f"== {tr['zero']} {tr['dir']} (plant {tr['plant']}, mutate {tr['mutate']}), l = {tr['l']}, params {tr['params']}")
        say(f"{'alpha_0':>8} {'Re s':>16} {'Im s':>17} {'|D|':>8} {'move':>9} {'ratio':>6} {'evals':>5} {'reason':>9} {'class':>13} {'spread':>9}  ident")
        for x in tr["attempts"]:
            s = next((q for q in tr["stars"] if q["alpha"] == x["alpha"] and q.get("ok")), None) if x["ok"] else None
            say(f"{x['alpha']:8.4f} {x['s'][0]:+16.9e} {x['s'][1]:+17.12f} {x['absD']:8.1e} {x['move']:9.2e} {x.get('ratio', float('nan')):6.1f} {x['nD']:5d} {x['reason']:>9} "
                f"{(s['class'] if s else '-'):>13} {('%9.2e' % s['spread']) if s and s.get('spread') is not None else '        -'}  {'ok' if x['ident']['ok'] else 'FAIL'}")
        say(f"lost at {tr['lost_at']}; given up at {tr['given_up_at']} ({tr['reason']}); bracket (alpha_lo, alpha_hi, growing side) {tr.get('bracket')}")
        allc += checks_track(tr)
    for name, ok, msg in allc:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in allc)
    say(f"{len(allc) - bad} of {len(allc)} checks pass")
    return 1 if bad else 0


def box_jobs(tr, sb_all=False, prefix="on_"):
    """CB (continuity) at every accepted star after the start; SBR/SBL at the two bracket stars if |Re s| >= 1e-5 (T.boxes), run against R505"""
    t2 = dict(tr, stars=[s for s in tr["stars"] if not s.get("start")])
    return [(n, c.replace("$R502", "$R505")) for n, c in T.boxes(t2, sb_all, prefix, 4)]


def cmd_boxes(a):
    txt = "".join(f"{n}|{c}\n" for f in a.tracks.split(",") for n, c in box_jobs(json.load(open(f)), a.sb_all, a.prefix))
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def cmd_boxcheck(a):
    """B1/B2: the winding2 logs of the jobs `boxes` made; CB expects 1, SBR 1 iff the star is growing, SBL 1 iff decaying; planted difference 1; rc 0"""
    out = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        cls = {s["spec"]: s["class"] for s in tr["stars"]}
        for name, cmd in box_jobs(tr, a.sb_all, a.prefix):
            spec = re.search(r"--star=(\S+)", cmd).group(1)
            kind = name.rsplit("_", 1)[1]
            exp = {"CB": 1, "SBR": 1 if cls[spec] == "growing" else 0, "SBL": 1 if cls[spec] == "decaying" else 0}[kind]
            if a.mutate == "box_swap" and kind in ("SBR", "SBL"):
                exp = 1 - exp
            logf, rcf = os.path.join(R505, "logs", name + ".log"), os.path.join(R505, "done", name + ".rc")
            if not (os.path.exists(logf) and os.path.exists(rcf)):
                out.append((f"{'B1' if kind == 'CB' else 'B2'} {name}", False, "NOT RUN"))
                continue
            txt = open(logf).read()
            w, d = T.W_RE.findall(txt), T.D_RE.findall(txt)
            rc = open(rcf).read().strip()
            if not w or not d:
                out.append((f"{'B1' if kind == 'CB' else 'B2'} {name}", False, f"no RESULT/PLANTED line, rc {rc}"))
                continue
            w, d = float(w[-1]), float(d[-1])
            ok = abs(w - exp) <= 0.05 and abs(d - 1) <= 0.05 and rc == "0"
            out.append((f"{'B1' if kind == 'CB' else 'B2'} {name}", ok, f"winding {w:+.4f} (expected {exp}, class {cls[spec]}), planted difference {d:+.4f} (expected 1), rc {rc}"))
        br = tr.get("bracket")
        for s in tr["stars"]:
            if br and s["alpha"] in br[:2] and abs(s["s"][0]) < T.BOX_MIN_RE:
                say(f"note {tr['zero']} {s['alpha']:.4f}: |Re s| = {abs(s['s'][0]):.2e} < {T.BOX_MIN_RE:g}, no side boxes (an edge at Re s = 0 is inside the resolution of the count)")
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} box checks pass")
    return 1 if bad else 0


def cmd_sim(a):
    p = PLANTS[a.plant]
    ex = simulate(p, a.start_alpha, a.end, -1 if a.dir == "down" else 1, a.ref0, a.hmax, a.refine, a.tail)
    say(json.dumps(ex))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    def common(q):
        q.add_argument("--plant", default=None, choices=[None] + list(PLANTS))
        q.add_argument("--dir", default="down", choices=["down", "up"])
        q.add_argument("--start-alpha", dest="start_alpha", type=float, default=1.25)
        q.add_argument("--end", type=float, default=1.10)
        q.add_argument("--ref0", type=float, default=F.FIRST_REF)
        q.add_argument("--hmax", type=float, default=STEP0)
        q.add_argument("--refine", action="store_true")
        q.add_argument("--predict", action="store_true", help="start each secant at the linear extrapolation of the last two roots")
        q.add_argument("--tail", type=int, default=3, help="accepted stars after the first class change, before the bracket is refined")

    s = sp.add_parser("stars")
    s.add_argument("--mutate", default=None)
    m = sp.add_parser("sim")
    common(m)
    t = sp.add_parser("track")
    common(t)
    t.add_argument("--start-json", dest="start_json", default=None)
    t.add_argument("--l", type=int, default=2)
    t.add_argument("--variants", default="v8", choices=["v8", "none"])
    t.add_argument("--limit", type=float, default=LIMIT)
    t.add_argument("--out", default=None)
    t.add_argument("--mutate", default=None)
    g = sp.add_parser("guard")
    g.add_argument("--limit", type=float, default=600.0)
    g.add_argument("--out", default=None)
    g.add_argument("--mutate", default=None)
    q3 = sp.add_parser("l3")
    q3.add_argument("--start", default=None, help="RE,IM")
    q3.add_argument("--plant", default=None, help="RE,IM")
    q3.add_argument("--limit", type=float, default=LIMIT)
    q3.add_argument("--out", default=None)
    q3.add_argument("--mutate", default=None)
    b = sp.add_parser("boxes")
    b.add_argument("--tracks", required=True)
    b.add_argument("--sb-all", dest="sb_all", action="store_true")
    b.add_argument("--prefix", default="on_")
    b.add_argument("--out", default=None)
    c = sp.add_parser("boxcheck")
    c.add_argument("--tracks", required=True)
    c.add_argument("--sb-all", dest="sb_all", action="store_true")
    c.add_argument("--prefix", default="on_")
    c.add_argument("--mutate", default=None)
    r = sp.add_parser("report")
    r.add_argument("--tracks", required=True)
    a = ap.parse_args()
    if a.cmd == "l3" and not (a.start or a.plant):
        ap.error("l3 needs --start or --plant")
    if a.cmd in ("track", "stars", "guard", "l3") and not os.path.realpath(F.STARS).startswith(os.path.realpath(R505)):
        ap.error(f"CP_SNAP must point into {R505} (stars are built beside it); it is {CP.SNAP}")
    if a.cmd == "track" and not a.plant and not a.start_json:
        ap.error("a real track needs --start-json")
    return {"stars": cmd_stars, "sim": cmd_sim, "track": cmd_track, "guard": cmd_guard, "l3": cmd_l3, "boxes": cmd_boxes, "boxcheck": cmd_boxcheck, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
