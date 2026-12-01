#!/usr/bin/env python
"""#502 part (b): follow #366's two growing l = 2 zeros from alpha_0 = 1.30 to 1.25 in steps of at most 0.01, halving a step whose root moves too far.
Imports compact_polar_track502.py unchanged (its secant, bars, variants, classification and bracket) and adds the window rule.

    python compact_polar_track502_fine.py stars   [--mutate=star_shift]                       S1: own stars against #6's follow rows
    python compact_polar_track502_fine.py track   --zero=s1|s2 --record=runs/track_s1.json --out=F.json [--mutate=NAME] [--variants=v8|none]
    python compact_polar_track502_fine.py track   --plant=P4 --out=F.json [--mutate=NAME]       planted zero through the same code
    python compact_polar_track502_fine.py boxes   --tracks=F1.json,F2.json [--out=lists/boxes.txt] [--sb-all]
    python compact_polar_track502_fine.py report  --tracks=F1.json,F2.json [--kappa=K.json,KF.json]

Env: CP_SNAP = $R502/stars502/snap (the stars built by `compact_polar.py stars`; I6-mac is only read), R502 = the raw folder.
Window rule (the coordinator's, hc 2026-11-30): a step whose root moves more than RATIO times the previous accepted move is halved; a star is
given up after LIMIT seconds.  Declared constants: raw README, "Declaration, part 3".
Mutations (each must make one check fire): no_window, timeout, secant_cap, star_shift, sign_flip, bracket_shift, variant_noop.
"""
import argparse
import fcntl
import json
import math
import os
import shutil
import signal
import sys
import time
import types

import compact_polar_track502 as T

CP, Z, say = T.CP, T.Z, T.say

STEP0 = 0.01           # nominal step in alpha_0
HMIN = 0.0025          # smallest nominal step
RATIO = 10.0           # the coordinator's window: a move > RATIO x the previous accepted move halves the step
FIRST_REF = 2e-3       # reference move for the first step (a tenth of |s1| = 0.0191)
REF_FLOOR = 1e-5       # the reference move is at least this
LIMIT = 7200.0         # seconds per star (the secant at one star; the 8 variants at one star have their own)
WIN_RE, WIN_IM = 0.2, 0.5      # an iterate outside |Re s| <= WIN_RE, |Im s| <= WIN_IM aborts the secant (branch point at |Im s| = 0.567)
A_START, A_END = 1.30, 1.25
S1_TARGETS = [1.10, 1.15, 1.20, 1.25, 1.30]
R502 = T.R502
STARS = os.path.dirname(os.path.normpath(CP.SNAP))                  # $R502/stars502
MID = os.path.join(STARS, "mid")
I6_FOLLOW = os.path.join(CP.RAW, "stars", "follow.jsonl")
CROSS_P4 = 1.28 - 1e-4 / 0.30            # = 1.279667: Re p = 0 (p4 below)


def p4(a):
    """planted zero: Re p crosses 0 at alpha_0 = 1.279667, its move per 0.01 jumps from 2e-4 to 3e-3 at 1.28 -> 1.27"""
    return complex(5e-4 - 0.02 * (1.30 - a) if a >= 1.28 - 1e-9 else 1e-4 - 0.30 * (1.28 - a), 0.11)


PLANTS = {"P4": p4}
P4_ALPHAS = [1.30, 1.29, 1.28, 1.275, 1.27, 1.26, 1.25]
P4_REJECT = [(1.28, 1.27, "ratio")]
P4_BRACKET = [1.28, 1.275]


class StarTimeout(BaseException):          # not an Exception: a solver's `except Exception` must not swallow it
    pass


class WindowExit(Exception):
    def __init__(self, s):
        super().__init__(f"iterate {s} outside the window")
        self.s = s


class FineLogged(T.Logged):
    def D(self, s):
        if abs(s.real) > WIN_RE or abs(s.imag) > WIN_IM:
            raise WindowExit(complex(s))
        return super().D(s)


def _alarm(signum, frame):
    raise StarTimeout()


def limited(fn, limit):
    """fn() under a SIGALRM timer; returns (value, True) or (None, False) if the limit is reached"""
    old = signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, limit)
    try:
        return fn(), True
    except StarTimeout:
        return None, False
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)


def secant_fine(P, s0, factor, nmax, limit):
    """#366's secant with the window guard and the star limit; returns dict(status, s, absD, last, n, steps)"""
    W = FineLogged(P, factor)
    out = dict(status="converged", s=None, absD=float("inf"))
    t0 = time.time()
    old = signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, limit)
    try:
        z, r = Z.secant(W, s0, nmax=nmax)
        out.update(s=complex(z), absD=float(r))
    except WindowExit as e:
        out.update(status="window", s=e.s)
    except StarTimeout:
        out.update(status="timeout")
    except (ArithmeticError, ValueError, RuntimeError) as e:
        say(f"    secant raised {type(e).__name__}: {e}")
        out.update(status="error")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)
    log = W.log
    if out["s"] is None:
        out["s"] = log[-1][0] if log else complex(s0)
    if out["status"] != "converged" and log:
        out["absD"] = float(abs(log[-1][1]))
    out["n"] = len(log)
    out["last"] = float(abs(log[-1][0] - log[-2][0])) if len(log) > 1 else float("inf")
    out["steps"] = [float(abs(b[0] - a[0])) for a, b in zip(log[:-1], log[1:])]
    out["sec"] = time.time() - t0
    return out


def next_node(a):
    """the largest multiple of 0.01 strictly below a"""
    return round((math.ceil(round(a * 100, 6)) - 1) / 100.0, 4)


def is_node(a):
    return abs(a * 100 - round(a * 100)) < 1e-6


def spec_of(a, mutate):
    if mutate == "star_shift":                       # the 1.30 star (the 1.29 star at 1.30): a snapshot that is not the one labeled
        a = 1.30 if a < 1.299 else 1.29
    return f"a{a:.4f}"


def follow_of(a):
    return os.path.join(STARS, "follow.jsonl") if is_node(a) else os.path.join(MID, f"a{a:.4f}", "follow.jsonl")


def ensure_star(a):
    """the snapshot of alpha_0 = a in CP.SNAP; a midpoint is built by `compact_polar.py stars --targets 1.10,<a>` into MID/a<a> and copied in
    (a lock file keeps the two lanes from building it twice)"""
    path = CP.snap_path(CP.SNAP, a)
    if os.path.exists(path):
        return
    os.makedirs(MID, exist_ok=True)
    with open(os.path.join(MID, ".lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        try:
            if not os.path.exists(path):
                d = os.path.join(MID, f"a{a:.4f}")
                say(f"  building the star alpha_0 = {a:.4f} in {d}")
                rc = CP.cmd_stars(types.SimpleNamespace(out=d, targets=f"1.10,{a:.4f}"))
                if rc:
                    raise RuntimeError(f"star build for {a:.4f} stopped")
                shutil.copy(os.path.join(d, "snap", f"star_a{a:.4f}.npz"), path)
        finally:
            fcntl.flock(lk, fcntl.LOCK_UN)


def one_attempt(l, al, s_prev, plant, mutate, limit, first):
    """secant at the star alpha_0 = al from s_prev; returns the record of the attempt (not yet judged against the window rule)"""
    ensure_star(al)
    spec = spec_of(al, mutate)
    st, ac = CP.make_star(spec, 1e-10)
    T.FOLLOW = follow_of(al)
    ident = T.star_identity(al, st, ac)
    P = CP.problem(st, l, rtol=CP.RTOL, phi_cut=CP.PHICUT)
    factor = (lambda s, p=plant(al): s - p) if plant else None
    nmax = 2 if (mutate == "secant_cap" and not first) else 40
    r = secant_fine(P, s_prev, factor, nmax, 1.0 if mutate == "timeout" else limit)
    z = r["s"]
    rec = dict(alpha=al, spec=spec, ident=ident, status=r["status"], s=[z.real, z.imag], absD=r["absD"], last=r["last"], nD=r["n"],
               r_m=float(P.rm), prev=[s_prev.real, s_prev.imag], sec=r["sec"], move=float(abs(z - s_prev)))
    if plant:
        p = plant(al)
        rec.update(p=[p.real, p.imag], err=float(abs(z - p)))
    rec["bars"] = bool(r["status"] == "converged" and r["absD"] <= T.BAR_D and r["last"] <= T.BAR_STEP)
    return rec, P


def cmd_track(a):
    l = a.l
    plant = PLANTS[a.plant] if a.plant else None
    limit = a.limit
    res = dict(zero=a.plant or a.zero, l=l, plant=a.plant, mutate=a.mutate, stars=[], attempts=[], lost_at=None, given_up_at=None, reason=None,
               params=dict(STEP0=STEP0, HMIN=HMIN, RATIO=RATIO, FIRST_REF=FIRST_REF, REF_FLOOR=REF_FLOOR, LIMIT=limit, WIN_RE=WIN_RE, WIN_IM=WIN_IM, A_END=a.end))
    rec_track = json.load(open(a.record)) if a.record else None
    if plant:
        s_start = plant(A_START) + T.PLANT_OFFSET
    else:
        s_start = complex(*rec_track["stars"][0]["s"])
    res["start"] = [s_start.real, s_start.imag]

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    def fail(al, rec, why):
        say(f"  GIVEN UP/LOST at alpha_0 = {al:.4f}: {why}; last s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last step {rec['last']:.1e}")

    # the 1.30 star: the record's root re-solved on stars502's star (planted: solved from the offset start)
    t = time.time()
    rec, P = one_attempt(l, A_START, s_start, plant, a.mutate, limit, True)
    rec["jump"] = float(abs(complex(*rec["s"]) - s_start))
    rec["h"], rec["reason"] = 0.0, "start"
    ok0 = rec["bars"] and rec["jump"] <= T.BAR_JUMP
    res["attempts"].append(dict(rec, ok=ok0))
    say(f"alpha_0 = {A_START:.4f}: s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  "
        f"ident {'ok' if rec['ident']['ok'] else 'FAIL'}  ({time.time() - t:.0f} s)")
    if not ok0:
        res["lost_at" if rec["status"] != "timeout" else "given_up_at"] = A_START
        res["reason"] = rec["status"] if rec["status"] != "converged" else "start root misses the bars"
        fail(A_START, rec, res["reason"])
        res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
        return finish(a, res, save)
    rec["ok"] = True
    if rec_track:
        r0 = rec_track["stars"][0]
        rec["d_record"] = float(abs(complex(*rec["s"]) - complex(*r0["s"])))
        say(f"  1.30 root against the record's: {rec['d_record']:.2e} (information)")
        rec.update({"class": r0["class"], "spread": r0["spread"], "variants": r0["variants"], "variants_source": "record I502-rpi5/runs"})
    else:
        rec["class"] = "growing" if (-rec["s"][0] if a.mutate == "sign_flip" else rec["s"][0]) > 0 else "decaying"
    rec["prev"] = rec["s"]
    res["stars"].append(rec)
    save()

    s_prev, al_prev, h, prev_move = complex(*rec["s"]), A_START, STEP0, None
    while al_prev > a.end + 1e-9:
        al = round(max(al_prev - h, next_node(al_prev), a.end), 4)
        ref = FIRST_REF if prev_move is None else max(prev_move, REF_FLOOR)
        t = time.time()
        rec, P = one_attempt(l, al, s_prev, plant, a.mutate, limit, False)
        z = complex(*rec["s"])
        rec.update(h=float(al_prev - al), hnom=h, ref=ref, ratio=rec["move"] / ref, jump=rec["move"])
        at_min = h <= HMIN + 1e-12
        if rec["status"] == "timeout":
            reason = "timeout"
        elif rec["status"] == "window":
            reason = "window"
        elif not rec["bars"]:
            reason = "nonconv"
        elif rec["move"] > T.BAR_JUMP and a.mutate != "no_jump_check":
            reason = "jump"
        elif rec["ratio"] > RATIO and a.mutate != "no_window" and not at_min:
            reason = "ratio"
        else:
            reason = "accepted"
        rec["reason"] = reason
        res["attempts"].append(dict(rec, ok=reason == "accepted"))
        say(f"alpha_0 = {al:.4f} (from {al_prev:.4f}, h {al_prev - al:.4f}, nominal {h:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  "
            f"move {rec['move']:.2e} = {rec['ratio']:.1f} x ref {ref:.1e}  evals {rec['nD']}  {reason.upper()}  ident {'ok' if rec['ident']['ok'] else 'FAIL'}  ({time.time() - t:.0f} s)"
            + (f"  planted error {rec['err']:.2e}" if plant else ""))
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
        rec["ok"] = True
        if a.variants == "v8" and not plant:
            vs, done = limited(lambda: T.run_variants(rec["spec"], l, z, a.mutate), limit)
            if not done:
                rec["ok"], rec["class"] = False, "undetermined"
                res["stars"].append(rec)
                res["given_up_at"], res["reason"] = al, "timeout in the variants"
                fail(al, rec, "the variants passed the star limit")
                break
            rec["variants"] = vs
            rec["class"], rec["spread"] = T.classify(rec["s"], vs, a.mutate)
            say(f"  class {rec['class']}, spread over the 8 {rec['spread']:.2e} (bar {T.BAR_SPREAD:g})")
        else:
            rec["class"] = "growing" if (-z.real if a.mutate == "sign_flip" else z.real) > 0 else "decaying"
        res["stars"].append(rec)
        save()
        s_prev, al_prev, prev_move = z, al, rec["move"]
        h = min(2 * h, STEP0)
    return finish(a, res, save)


def finish(a, res, save):
    res["bracket"] = T.bracket(res["stars"], a.mutate)
    res["changes"] = T.class_changes(res["stars"])
    res["reached"] = min((s["alpha"] for s in res["stars"] if s.get("ok")), default=None)
    say(f"reached alpha_0 = {res['reached']}; lost at {res['lost_at']}; given up at {res['given_up_at']} ({res['reason']}); "
        f"bracket of the Re s sign change {res['bracket']}; class changes {res['changes']}")
    save()
    return 0


# ---------------------------------------------------------------------------------------------------------------
# S1: own stars against #6's follow rows
# ---------------------------------------------------------------------------------------------------------------
def cmd_stars(a):
    mine = [json.loads(x) for x in open(os.path.join(STARS, "follow.jsonl"))]
    ref = [json.loads(x) for x in open(I6_FOLLOW)]
    out = []
    for tg in S1_TARGETS:
        rm = min(mine, key=lambda r: abs(r["alpha_c"] - tg))
        tr = tg + (0.05 if tg < 1.299 else -0.05) if a.mutate == "star_shift" else tg
        rr = min(ref, key=lambda r: abs(r["alpha_c"] - tr))
        dw, da = abs(rm["w"] - rr["w"]), abs(rm["alpha_c"] - rr["alpha_c"])
        ok = dw <= T.BAR_W and da <= 1e-9 and abs(rm["alpha_c"] - tg) <= 1e-9 and bool(rm["target"])
        out.append(ok)
        say(f"{'PASS' if ok else 'FAIL'}  S1 target {tg:.2f}: |w - w_6| = {dw:.2e} (bar {T.BAR_W:g}), |alpha_c - alpha_c6| = {da:.1e} (bar 1e-9)")
    dws = [abs(m["w"] - r["w"]) for m, r in zip(mine, ref)]
    say(f"information: all {len(mine)} path rows against #6's {len(ref)}: max |dw| {max(dws):.2e} at alpha_0 {mine[int(max(range(len(dws)), key=dws.__getitem__))]['alpha_c']:.2f}; "
        f"snapshots {sorted(f for f in os.listdir(CP.SNAP))}")
    bad = out.count(False)
    say(f"{len(out) - bad} of {len(out)} S1 checks pass")
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# boxes and report
# ---------------------------------------------------------------------------------------------------------------
def fine_boxes(tr, sb_all=False):
    jobs = []
    for name, cmd in T.boxes(tr, sb_all, "fine_", 4):
        if "_a1.3000_" in name:                       # the 1.30 box of the record covers it
            continue
        jobs.append((name, "env CP_SNAP=$R502/stars502/snap " + cmd))
    return jobs


def cmd_boxes(a):
    lines = [f"{n}|{c}" for f in a.tracks.split(",") for n, c in fine_boxes(json.load(open(f)), a.sb_all)]
    txt = "\n".join(lines) + "\n"
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def window_violations(tr):
    """F3: recompute the window rule from the accepted stars of a track"""
    bad, prev_move, prev = [], None, None
    for st in tr["stars"]:
        if not st.get("ok"):
            continue
        if prev is not None:
            move = abs(complex(*st["s"]) - complex(*prev["s"]))
            ref = FIRST_REF if prev_move is None else max(prev_move, REF_FLOOR)
            hstep = prev["alpha"] - st["alpha"]
            if move > RATIO * ref * (1 + 1e-9) and st.get("hnom", STEP0) > HMIN + 1e-12:
                bad.append(f"{prev['alpha']:.4f} -> {st['alpha']:.4f}: move {move:.2e} = {move / ref:.1f} x ref {ref:.1e}")
            prev_move = move
        prev = st
    return bad


def checks_fine(tr):
    out = []
    st = tr["stars"]
    acc = [s for s in st if s.get("ok")]
    z = tr["zero"]
    if tr["plant"] == "P4":
        errs = [s["err"] for s in acc]
        rej = [(x["alpha"] + x["h"], x["alpha"], x["reason"]) for x in tr["attempts"] if not x["ok"]]
        rej = [(round(a0, 4), a1, r) for a0, a1, r in rej]
        al = [s["alpha"] for s in acc]
        out.append(("F1 P4 recovered, sequence and rejections", al == P4_ALPHAS and bool(errs) and max(errs) <= T.BAR_PLANT and rej == P4_REJECT,
                    f"accepted {al} (expected {P4_ALPHAS}), max error {max(errs) if errs else float('nan'):.2e} (bar {T.BAR_PLANT:g}), rejected {rej} (expected {P4_REJECT})"))
        br = list(tr["bracket"]) if tr.get("bracket") else None
        out.append(("F2 P4 bracket", br == P4_BRACKET and br[1] < CROSS_P4 < br[0],
                    f"bracket {br} (expected {P4_BRACKET}), planted crossing {CROSS_P4:.6f}"))
    bad = window_violations(tr)
    out.append((f"F3 {z} window rule holds on every accepted step", not bad, "; ".join(bad) if bad else f"{len(acc) - 1} accepted steps"))
    a_end = tr["params"]["A_END"]
    out.append((f"F4 {z} reaches {a_end}", tr["lost_at"] is None and tr["given_up_at"] is None and bool(acc) and min(s["alpha"] for s in acc) <= a_end + 1e-9,
                f"reached {tr['reached']}" + (f"; lost at {tr['lost_at']}: {tr['reason']}" if tr["lost_at"] else "")))
    gu = tr["given_up_at"]
    last = tr["attempts"][-1] if tr["attempts"] else None
    out.append((f"F5 {z} no star given up at the limit", gu is None,
                "no star passed the limit" if gu is None else f"given up at {gu}: s = {last['s'][0]:+.6e} {last['s'][1]:+.9f}i, |D| {last['absD']:.1e}, last step {last['last']:.1e} (record complete)"))
    out.append((f"F6 {z} star identity at every star", all(s["ident"]["ok"] for s in st),
                "dac max %.1e, dw max %.1e" % (max(s["ident"]["dac"] for s in st), max(s["ident"]["dw"] for s in st))))
    if not tr["plant"]:
        for s in acc:
            if "variants" not in s or s.get("variants_source"):
                continue
            vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in s["variants"] if not (v["absD"] <= T.BAR_D and v["last"] <= T.BAR_STEP)]
            lv = T.live_variants(s)
            out.append((f"F7 {z} {s['alpha']:.4f} variants", s["spread"] <= T.BAR_SPREAD and not vb and not lv,
                        f"spread {s['spread']:.2e} (bar {T.BAR_SPREAD:g}), {len(vb)} variant roots miss the root bars, liveness failures {lv}, class {s['class']}"))
    return out


def kappa_bracket(ks):
    """sorted (alpha, diff at gamma 1e-4); the adjacent pair (alpha_lo, alpha_hi) with a positive diff at alpha_lo and a negative one at alpha_hi"""
    pts = sorted((s["alpha"], s["rows"][0]["diff"]) for k in ks for s in k["stars"])
    for (a0, d0), (a1, d1) in zip(pts[:-1], pts[1:]):
        if d0 > 0 > d1:
            return (a0, a1), pts
    return None, pts


def cmd_report(a):
    allc = []
    trs = [json.load(open(f)) for f in a.tracks.split(",")] if a.tracks else []
    for tr in trs:
        say(f"== {tr['zero']} (plant {tr['plant']}, mutate {tr['mutate']}), l = {tr['l']}, params {tr['params']}")
        say(f"{'alpha_0':>8} {'Re s':>16} {'Im s':>17} {'|D|':>8} {'move':>9} {'ratio':>6} {'evals':>5} {'reason':>9} {'class':>13} {'spread':>9}  ident")
        for x in tr["attempts"]:
            s = next((q for q in tr["stars"] if q["alpha"] == x["alpha"] and q.get("ok")), None) if x["ok"] else None
            say(f"{x['alpha']:8.4f} {x['s'][0]:+16.9e} {x['s'][1]:+17.12f} {x['absD']:8.1e} {x['move']:9.2e} {x.get('ratio', float('nan')):6.1f} {x['nD']:5d} {x['reason']:>9} "
                f"{(s['class'] if s else '-'):>13} {('%9.2e' % s['spread']) if s and s.get('spread') is not None else '        -'}  {'ok' if x['ident']['ok'] else 'FAIL'}")
        say(f"lost at {tr['lost_at']}; given up at {tr['given_up_at']} ({tr['reason']}); bracket {tr.get('bracket')}; class changes {tr.get('changes')}")
        allc += checks_fine(tr)
    if a.kappa:
        ks = [json.load(open(f)) for f in a.kappa.split(",")]
        br, pts = kappa_bracket(ks)
        say("kappa_eff - kappa_c at gamma 1e-4: " + "  ".join(f"{al:.2f} {d:+.3e}" for al, d in pts))
        say(f"kappa_eff - kappa_c first goes negative (alpha_0 increasing) between {br}")
        for tr in trs:
            bb = tr.get("bracket")
            ov = bool(br and bb and max(br[0], bb[1]) <= min(br[1], bb[0]))
            say(f"  {tr['zero']}: Re s bracket (alpha_hi, alpha_lo) {bb}; kappa bracket {br}; the two intervals {'overlap' if ov else 'do not overlap'}")
        for k in ks:
            allc += T.checks_kappa(k)
    for name, ok, msg in allc:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in allc)
    say(f"{len(allc) - bad} of {len(allc)} checks pass")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("stars")
    s.add_argument("--mutate", default=None)
    t = sp.add_parser("track")
    t.add_argument("--zero", default="s1", choices=["s1", "s2"])
    t.add_argument("--record", default=None, help="the record track json (runs/track_s1.json): its 1.30 star is the start")
    t.add_argument("--l", type=int, default=2)
    t.add_argument("--variants", default="v8", choices=["v8", "none"])
    t.add_argument("--plant", default=None, choices=[None] + list(PLANTS))
    t.add_argument("--limit", type=float, default=LIMIT)
    t.add_argument("--end", type=float, default=A_END, help="last alpha_0 (1.25; a dev pilot stops earlier)")
    t.add_argument("--out", default=None)
    t.add_argument("--mutate", default=None)
    b = sp.add_parser("boxes")
    b.add_argument("--tracks", required=True)
    b.add_argument("--sb-all", dest="sb_all", action="store_true")
    b.add_argument("--out", default=None)
    r = sp.add_parser("report")
    r.add_argument("--tracks", default=None)
    r.add_argument("--kappa", default=None, help="comma list of kappa json files (record and fine)")
    a = ap.parse_args()
    if a.cmd == "track" and not a.plant and not a.record:
        ap.error("a real track needs --record")
    if a.cmd in ("track", "stars") and not os.path.realpath(STARS).startswith(os.path.realpath(R502)):
        ap.error(f"CP_SNAP must point into {R502} (stars are built beside it); it is {CP.SNAP}")
    return {"stars": cmd_stars, "track": cmd_track, "boxes": cmd_boxes, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
