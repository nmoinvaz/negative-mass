#!/usr/bin/env python
"""#517: restart #512's growing l = 2 zero s1 of the compact phantom star's polar determinant at alpha_0 = 1.0550, where #512's secant lost it, and follow
it to the dilute star of #5 (alpha_c = 1.0095759485).  Imports compact_polar_dilute512.py (and through it #505's, #502's and compact_polar.py) unchanged:
the secant, the bars, the 8 variants, the window rule, the star limit, the planted-zero machinery, the star builder.  New here:

    predictor   quadratic through the last three accepted roots (#512's was linear; its start errors at 1.055 were 3e-4 to 8e-4, the secant's basin is 1e-4 to 3e-4)
    polish      a scan-and-fit (#512's needle polish, for l = 2) before the secant at every star: D on a (2m+1)^2 grid of spacing h around the guess, the grid point
                of least |D|, a complex-linear least-squares model on the 3 x 3 block about it, the zero of the model as the next centre, h/4; then #366's secant
    anchor      the track starts at alpha_0 = 1.0575 (#512's last accepted star, re-solved from its stored root: T1'), the first step is 0.0025, later steps 0.005

    python compact_polar_restart517.py sim     --plant=P11 [--end=...]                                    expected sequence of the planted zero (pure arithmetic)
    python compact_polar_restart517.py track   --start-json=I512/runs/down_s1.json --end=1.0095759485 [--plant=P11 --ref0=...] [--mutate=NAME] [--out=F.json]
    python compact_polar_restart517.py restart --track=I512/runs/down_s1.json [--offsets=...] [--mutate=ref_shift]    scan-and-fit from starts outside the secant's basin
    python compact_polar_restart517.py report  --tracks=F1.json
    python compact_polar_restart517.py boxes | boxcheck --tracks=F1.json [--mutate=cb_off]                CB boxes against $R517
    python compact_polar_restart517.py step1jobs [--out=lists/step1.txt]  |  step1 [--mutate=plant_off]  step 1: the boxes around -8.7e-3 + 0.118i
    python compact_polar_restart517.py sweepjobs --track=F1.json [--out=lists/sweep.txt]  |  sweep --track=F1.json [--mutate=sum_off|pc_off|tile_off]     step 3 sweep
    python compact_polar_restart517.py dilute  --root=I512-rpi5 --track=F1.json                              #5's boxes against the tracked s1 (#512's reader)

Env: CP_SNAP = $R517/stars517/snap (own stars; #512's are copied there), R517 = the raw folder.
Mutations new here: fit_sign, scan_stop (the scan fires NP-fit, NP-scan), predict_sign (as #505's, on the quadratic predictor), start_offset (T1'), ref_shift (restart),
cb_off (boxcheck), plant_off (step1), sum_off, pc_off, tile_off (sweep).  Those of #505 and #512 stay: timeout, no_window, sign_flip, variant_noop, star_shift, wim_const.
"""
import argparse
import json
import math
import os
import re
import sys
import time

import numpy as np

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_dilute512 as D                 # noqa: E402
sys.argv = sys_argv

O, F, T, CP, say = D.O, D.F, D.T, D.CP, D.say

R517 = os.environ.get("R517", os.path.expanduser("~/Source/negative-mass-raw/I517-rpi5"))
O.R505 = R517                                       # O.cmd_boxcheck reads logs and done files from this folder
ALPHA_DILUTE = D.ALPHA_DILUTE
ANCHOR = 1.0575                                     # #512's last accepted star
H0, HMAX = 0.0025, 0.005                            # first step, later steps (a move > 10 x the last accepted move still halves it, down to HMIN)
SCAN_H0, SCAN_M0, SCAN_M, SCAN_ROUNDS = 1e-4, 2, 2, 5   # grid spacing of round 1, half-widths of the grid (round 1, later), rounds (h / 4 each)
BAR_SCAN = 1e-8                                     # the secant moves the scan's estimate by at most this
BAR_FIT, FIT_FLOOR = 0.5, 1e-11                     # NP-fit: |zero of the model - root| <= BAR_FIT |grid point - root| in every qualifying round (below)
FIT_RESID = 3.0                                     # a round qualifies if |grid point - root| >= FIT_FLOOR and >= FIT_RESID resid h: the model's own truncation error is then below the bar
                                                    # (error in z about sqrt(2) resid h, so BAR_FIT |grid point - root| >= sqrt(2) resid h needs the factor 2 sqrt(2) = 2.83; README amendment 1)
BAR_RS = 1e-8                                       # restart: root against #512's s1
W_RE, D_RE = re.compile(r"winding = ([+-][0-9.]+)"), re.compile(r"difference ([+-][0-9.]+)")
BAR_COUNT = 0.05


# ---------------------------------------------------------------------------------------------------------------
# the planted zero: D is multiplied by (s - p(alpha)); u = 1.0575 - alpha
# ---------------------------------------------------------------------------------------------------------------
def p11(a):
    """a planted restart: Re p = 1.8e-4 + 1.0e-3 u + 1e-2 u^2, Im p = 0.040 + 1.284 u + 20 u^2 + 317 u^3 (the derivatives of #512's s1 at 1.0575: 1.284, 40, 1900), so
    the quadratic predictor's start error is that of the real track (about 3e-5 at h = 0.0025, 1.2e-4 at 0.005); p stays 0.046 below s1 and ends at Im 0.182 < 0.2109"""
    u = ANCHOR - a
    return complex(1.8e-4 + 1.0e-3 * u + 1e-2 * u * u, 0.040 + 1.284 * u + 20.0 * u * u + 317.0 * u ** 3)


O.PLANTS.update(P11=p11)
DECLARED = {"P11": dict(acc=[1.0575, 1.055, 1.05, 1.045, 1.04, 1.035, 1.03, 1.025, 1.02, 1.015, 1.01, ALPHA_DILUTE], rej=[], bracket=None)}


def simulate(plant, a0, end, dirn, ref0, h0, hmax, refine=False, tail=3):
    """#505's simulate with a first step h0 (the accepted alphas, the rejected steps and the bracket of a planted zero recovered exactly at every star)"""
    s_prev, al_prev, h, prev_move = plant(a0), a0, h0, None
    acc, rej, tail_left = [a0], [], None
    while (al_prev - end) * dirn < -1e-9:
        al = D.target_of(al_prev, h, dirn, end)
        s = plant(al)
        move, ref = abs(s - s_prev), (ref0 if prev_move is None else max(prev_move, O.REF_FLOOR))
        at_min = h <= O.HMIN + 1e-12
        if move > T.BAR_JUMP:
            reason = "jump"
        elif move / ref > O.RATIO and not at_min:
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
    br = O.bracket_sorted([dict(alpha=a, ok=True, **{"class": c}) for a, c in cl.items()])
    return dict(acc=acc, rej=rej, bracket=br, lost=None, reason=None)


def expected_of(tr):
    p = tr["params"]
    return simulate(O.PLANTS[tr["plant"]], p["A_START"], p["A_END"], -1 if tr["dir"] == "down" else 1, p["ref0"], p["H0"], p["HMAX"], False, p["TAIL"])


O.expected_of = expected_of


def cmd_sim(a):
    ex = simulate(O.PLANTS[a.plant], ANCHOR, a.end, -1, a.ref0 if a.ref0 else abs(p11(ANCHOR) - p11(1.06)), H0, HMAX)
    say(json.dumps(ex))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# predictor and scan-and-fit
# ---------------------------------------------------------------------------------------------------------------
def predict(hist, al, mutate=None):
    """Lagrange polynomial through the last three (alpha, s) of hist, evaluated at al.  predict_sign reflects the change about the last root"""
    pts = hist[-3:]
    val = 0j
    for i, (xi, yi) in enumerate(pts):
        w = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (al - xj) / (xi - xj)
        val += yi * w
    return 2 * pts[-1][1] - val if mutate == "predict_sign" else val


def scan_fit(Dv, c0, mutate=None):
    """D on a (2m+1)^2 grid of spacing h around c; the least-|D| grid point (recentre on it, same h, if it is on the grid's edge, at most 6 times); a complex-linear
    least-squares model D = d0 + d1 (s - s_k) on the 3 x 3 block about it; c = s_k - d0/d1, h = h/4.  Returns (rounds, estimate, evaluations)"""
    cache, rounds = {}, []

    def ev(s):
        key = (s.real, s.imag)
        if key not in cache:
            cache[key] = complex(Dv(s))
        return cache[key]

    h, m, c = SCAN_H0, SCAN_M0, c0
    for rnd in range(1, (1 if mutate == "scan_stop" else SCAN_ROUNDS) + 1):
        for _ in range(6):
            ij = [(i, j) for i in range(-m, m + 1) for j in range(-m, m + 1)]
            vals = [abs(ev(c + h * complex(i, j))) for i, j in ij]
            i0, j0 = ij[int(np.argmin(vals))]
            if max(abs(i0), abs(j0)) < m:
                break
            c = c + h * complex(i0, j0)
        else:
            rounds.append(dict(round=rnd, h=h, edge=True))
            return rounds, c, len(cache)
        sk = c + h * complex(i0, j0)
        blk = [sk + h * complex(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
        dv = np.array([ev(s) for s in blk])
        A = np.column_stack([np.ones(9, dtype=complex), np.array(blk) - sk])
        (d0, d1), *_ = np.linalg.lstsq(A, dv, rcond=None)
        zhat = sk + d0 / d1 if mutate == "fit_sign" else sk - d0 / d1
        resid = float(np.max(np.abs(A @ np.array([d0, d1]) - dv)) / np.max(np.abs(dv)))
        rounds.append(dict(round=rnd, h=h, best=[sk.real, sk.imag], absD_best=float(min(vals)), zhat=[zhat.real, zhat.imag], move=float(abs(zhat - c)), resid=resid, edge=False))
        say(f"  scan round {rnd}: h {h:.1e}, least |D| {min(vals):.3e} at {sk.real:+.9e} {sk.imag:+.12e}i, zero of the linear model {zhat.real:+.10e} {zhat.imag:+.13e}i "
            f"(move {abs(zhat - c):.2e}, residual {resid:.2e}), {len(cache)} evaluations")
        c, h, m = zhat, h / 4.0, SCAN_M
    return rounds, c, len(cache)


def attempt(l, al, s_guess, plant, mutate, limit, first, scan=True):
    """#502's one_attempt with the scan-and-fit before the secant (and #505's per-star window guard)"""
    F.ensure_star(al)
    spec = F.spec_of(al, mutate)
    st, ac = CP.make_star(spec, 1e-10)
    F.WIN_IM = O.wim_of(float(st.w), mutate)
    T.FOLLOW = F.follow_of(al)
    ident = T.star_identity(al, st, ac)
    P = CP.problem(st, l, rtol=CP.RTOL, phi_cut=CP.PHICUT)
    pz = plant(al) if plant else None
    factor = (lambda s: s - pz) if plant else None
    lim = 1.0 if mutate == "timeout" else limit
    t0 = time.time()
    c, scan_rec, status = s_guess, None, "converged"
    if scan:
        def Dv(s):
            d = complex(P.D(s))
            return d * factor(s) if factor else d
        try:
            out, done = F.limited(lambda: scan_fit(Dv, s_guess, mutate), lim)
        except (ArithmeticError, ValueError, RuntimeError) as e:
            say(f"    scan raised {type(e).__name__}: {e}")
            out, done, status = None, True, "error"
        if not done:
            status = "timeout"
        elif out is not None:
            rounds, c, nev = out
            scan_rec = dict(rounds=rounds, estimate=[c.real, c.imag], evals=nev, sec=time.time() - t0, edge=bool(rounds and rounds[-1].get("edge")))
            say(f"  scan: {len(rounds)} rounds, estimate {c.real:+.10e} {c.imag:+.13e}i, {nev} evaluations, {time.time() - t0:.0f} s" + ("  (stopped on the grid's edge)" if scan_rec["edge"] else ""))
    if status == "converged":
        r = F.secant_fine(P, c, factor, 40, max(lim - (time.time() - t0), 1.0))
    else:
        r = dict(status=status, s=c, absD=float("inf"), last=float("inf"), n=0, sec=time.time() - t0)
    z = r["s"]
    rec = dict(alpha=al, spec=spec, ident=ident, status=r["status"], s=[z.real, z.imag], absD=r["absD"], last=r["last"], nD=r["n"], r_m=float(P.rm),
               prev=[s_guess.real, s_guess.imag], sec=time.time() - t0, move=float(abs(z - s_guess)), wim=F.WIN_IM, scan=scan_rec)
    if plant:
        rec.update(p=[pz.real, pz.imag], err=float(abs(z - pz)))
    rec["bars"] = bool(r["status"] == "converged" and r["absD"] <= T.BAR_D and r["last"] <= T.BAR_STEP)
    return rec, P


# ---------------------------------------------------------------------------------------------------------------
# the track (#505's cmd_track with the quadratic predictor, the scan, the anchor and a first step H0)
# ---------------------------------------------------------------------------------------------------------------
def cmd_track(a):
    l, plant, limit = a.l, O.PLANTS[a.plant] if a.plant else None, a.limit
    src = json.load(open(a.start_json)) if a.start_json else None
    if plant:
        s_start, ref0 = plant(ANCHOR) + T.PLANT_OFFSET, a.ref0 or abs(plant(ANCHOR) - plant(1.06))
        hist = [(x, plant(x)) for x in (1.0625, 1.06, ANCHOR)]
    else:
        acc = sorted((s for s in src["stars"] if s.get("ok") and s["alpha"] >= ANCHOR - 1e-9), key=lambda s: s["alpha"])
        near = [s for s in acc if s["alpha"] <= ANCHOR + 0.0051]
        assert abs(near[0]["alpha"] - ANCHOR) < 1e-9 and len(near) >= 3, [s["alpha"] for s in near]
        hist = [(s["alpha"], complex(*s["s"])) for s in reversed(near[:3])]
        s_start = hist[-1][1]
        ref0 = max(abs(hist[-1][1] - hist[-2][1]), O.REF_FLOOR)
    hist = [(x, y) for x, y in hist]
    res = dict(zero=a.plant or "s1", l=l, plant=a.plant, mutate=a.mutate, dir="down", stars=[], attempts=[], lost_at=None, given_up_at=None, reason=None,
               start=[s_start.real, s_start.imag], start_source=a.start_json,
               params=dict(STEP0=O.STEP0, HMIN=O.HMIN, HMAX=HMAX, H0=H0, RATIO=O.RATIO, REF_FLOOR=O.REF_FLOOR, LIMIT=limit, WIN_RE=F.WIN_RE, WIN_FRAC=O.WIN_FRAC, ref0=ref0,
                           A_START=ANCHOR, A_END=a.end, TAIL=a.tail, REFINE=False, PRED="quadratic through the last three roots",
                           SCAN=dict(H0=SCAN_H0, M0=SCAN_M0, M=SCAN_M, ROUNDS=SCAN_ROUNDS, BAR_SCAN=BAR_SCAN, BAR_FIT=BAR_FIT)))

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    def fail(al, rec, why):
        say(f"  GIVEN UP/LOST at alpha_0 = {al:.4f}: {why}; last s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last step {rec['last']:.1e}")

    t = time.time()
    rec, P = attempt(l, ANCHOR, s_start, plant, a.mutate, limit, True, scan=bool(plant))          # the real anchor is re-solved from its stored root (T1')
    rec["jump"], rec["h"], rec["hnom"], rec["reason"], rec["start"] = float(abs(complex(*rec["s"]) - s_start)), 0.0, 0.0, "start", True
    rec["a_from"] = ANCHOR
    if not plant:
        rec["d_source"] = float(abs(complex(*rec["s"]) - (s_start + (1e-10 if a.mutate == "start_offset" else 0.0))))
    ok0 = rec["bars"] and rec["jump"] <= T.BAR_JUMP
    res["attempts"].append(dict(rec, ok=ok0))
    say(f"alpha_0 = {ANCHOR:.4f} (start): s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  "
        f"ident {'ok' if rec['ident']['ok'] else 'FAIL'}  wim {rec['wim']:.4f}  ({time.time() - t:.0f} s)" + ("" if plant else f"  |s - s_512| = {rec['d_source']:.2e} (bar {O.BAR_START:g})"))
    if not ok0:
        res["lost_at" if rec["status"] != "timeout" else "given_up_at"] = ANCHOR
        res["reason"] = rec["status"] if rec["status"] != "converged" else "start root misses the bars"
        fail(ANCHOR, rec, res["reason"])
        res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
        return O.finish(a, res, save)
    rec["ok"], rec["prev"] = True, rec["s"]
    rec["class"] = "growing" if complex(*rec["s"]).real > 0 else "decaying"                      # the anchor's 8 variants are #512's (not repeated)
    res["stars"].append(rec)
    save()
    hist[-1] = (ANCHOR, complex(*rec["s"]))
    s_prev, al_prev, h, prev_move, tail_left, cls_prev = complex(*rec["s"]), ANCHOR, H0, None, None, rec["class"]
    while (al_prev - a.end) * -1 < -1e-9:
        al = D.target_of(al_prev, h, -1, a.end)
        ref = ref0 if prev_move is None else max(prev_move, O.REF_FLOOR)
        t = time.time()
        s_guess = predict(hist, al, a.mutate)
        rec, P = attempt(l, al, s_guess, plant, a.mutate, limit, False)
        z = complex(*rec["s"])
        rec.update(prev=[s_prev.real, s_prev.imag], move=float(abs(z - s_prev)), guess=[s_guess.real, s_guess.imag], start_err=float(abs(z - s_guess)))
        rec.update(h=float(abs(al_prev - al)), hnom=h, ref=ref, ratio=rec["move"] / ref, jump=rec["move"], a_from=al_prev)
        at_min = h <= O.HMIN + 1e-12
        if rec["status"] in ("timeout", "window"):
            reason = rec["status"]
        elif not rec["bars"]:
            reason = "nonconv"
        elif rec["move"] > T.BAR_JUMP:
            reason = "jump"
        elif rec["ratio"] > O.RATIO and a.mutate != "no_window" and not at_min:
            reason = "ratio"
        else:
            reason = "accepted"
        rec["reason"] = reason
        res["attempts"].append(dict(rec, ok=reason == "accepted"))
        say(f"alpha_0 = {al:.4f} (from {al_prev:.4f}, h {rec['h']:.4f}, nominal {h:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  "
            f"move {rec['move']:.2e} = {rec['ratio']:.1f} x ref {ref:.1e}  predictor error {rec['start_err']:.2e}  evals {rec['nD']}  {reason.upper()}  ident {'ok' if rec['ident']['ok'] else 'FAIL'}  "
            f"wim {rec['wim']:.4f}  ({time.time() - t:.0f} s)" + (f"  planted error {rec['err']:.2e}" if plant else ""))
        save()
        if reason == "timeout":
            res["given_up_at"], res["reason"] = al, "timeout"
            fail(al, rec, f"the star passed {limit:.0f} s without a root (not converged)")
            break
        if reason != "accepted":
            if at_min:
                res["lost_at"], res["reason"] = al, reason
                fail(al, rec, f"{reason} at the smallest step {O.HMIN}")
                break
            h /= 2
            continue
        rec["ok"], rec["prev"] = True, [s_prev.real, s_prev.imag]
        if not O.classify_star(rec, a, l, z):
            rec["ok"], rec["class"] = False, "undetermined"
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = al, "timeout in the variants"
            fail(al, rec, "the variants passed the star limit")
            break
        res["stars"].append(rec)
        save()
        CP._cache.clear()
        hist.append((al, z))
        s_prev, al_prev, prev_move = z, al, rec["move"]
        h = min(2 * h, HMAX)
        if (rec["class"] == "growing") != (cls_prev == "growing") and tail_left is None:
            tail_left = a.tail
            say(f"  class change {cls_prev} -> {rec['class']} at {al:.4f}: stop after {a.tail} more stars (no refinement run here)")
        elif tail_left is not None:
            tail_left -= 1
        cls_prev = rec["class"]
        if tail_left is not None and tail_left <= 0:
            break
    return O.finish(a, res, save)


# ---------------------------------------------------------------------------------------------------------------
# checks added to #512's: the declared sequence of P11, the scan (NP-scan, NP-fit)
# ---------------------------------------------------------------------------------------------------------------
def fit_ratios(rec):
    z = complex(*rec["s"])
    sc = rec.get("scan") or {}
    return [(q["round"], abs(complex(*q["zhat"]) - z) / abs(complex(*q["best"]) - z)) for q in sc.get("rounds", []) if fit_qualifies(q, z)]


def fit_qualifies(q, z):
    """a scan round is judged by NP-fit if its model could locate the root better than the grid point: not on the edge, grid point >= FIT_FLOOR from the root, and
    farther from it than FIT_RESID times the model's residual scale resid h"""
    if q.get("edge"):
        return False
    d = abs(complex(*q["best"]) - z)
    return d >= FIT_FLOOR and d >= FIT_RESID * q["resid"] * q["h"]


_checks_512 = D.checks_track


def checks_track(tr):
    out = _checks_512(tr)
    z, p = tr["zero"], tr["params"]
    d = DECLARED.get(tr["plant"])
    if d and abs(p["A_END"] - ALPHA_DILUTE) < 1e-12:
        ex = expected_of(tr)
        ok = ex["acc"] == d["acc"] and [tuple(r) for r in ex["rej"]] == [tuple(r) for r in d["rej"]] and ex["bracket"] == d["bracket"]
        out.append((f"F1 {tr['plant']} simulator equals the declared sequence ({d['acc'][1]} .. {d['acc'][-1]}, {len(d['acc'])} stars, rejections {d['rej']}, bracket {d['bracket']})", ok,
                    f"simulated {ex['acc']} {ex['rej']} {ex['bracket']}"))
    sc = [s for s in tr["stars"] if s.get("ok") and s.get("scan")]
    bad_s = [f"{s['alpha']:.4f}: |s - estimate| {abs(complex(*s['s']) - complex(*s['scan']['estimate'])):.2e}" + (" (grid edge)" if s["scan"]["edge"] else "")
             for s in sc if s["scan"]["edge"] or abs(complex(*s["s"]) - complex(*s["scan"]["estimate"])) > BAR_SCAN]
    out.append((f"NP-scan {z} the secant moves the scan's estimate by at most {BAR_SCAN:g} at every scanned star", bool(sc) and not bad_s,
                f"{len(sc)} scanned stars" + (f", failing: {'; '.join(bad_s)}" if bad_s else ", max |s - estimate| %.2e" % max((abs(complex(*s['s']) - complex(*s['scan']['estimate'])) for s in sc), default=float("nan")))))
    bad_f, nr = [], 0
    for s in sc:
        fr = fit_ratios(s)
        nr += len(fr)
        bad_f += [f"{s['alpha']:.4f} round {n}: {x:.2f}" for n, x in fr if x > BAR_FIT]
    out.append((f"NP-fit {z} every round's linear model lands nearer the root than its grid point (ratio <= {BAR_FIT}) at every scanned star", bool(nr) and not bad_f,
                f"{nr} qualifying rounds (grid point >= {FIT_FLOOR:g} and >= {FIT_RESID:g} resid h from the root), {sum(len((s.get('scan') or {}).get('rounds', [])) for s in sc) - nr} excluded" + (f", failing: {'; '.join(bad_f)}" if bad_f else "")))
    return out


O.checks_track = checks_track


def box_jobs(tr, sb_all=False, prefix="on_"):
    t2 = dict(tr, stars=[s for s in tr["stars"] if not s.get("start")])
    return [(n, c.replace("$R502", "$R517")) for n, c in T.boxes(t2, sb_all, prefix, 4)]


O.box_jobs = box_jobs


def cmd_boxcheck(a):
    """B1: each CB box (the star's root and the previous root) has rc 0, a count within 0.05 of 1 and planted difference 1.  Mutation cb_off: expects 2"""
    out = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        for name, cmd in box_jobs(tr, False, a.prefix):
            logf, rcf = os.path.join(R517, "logs", name + ".log"), os.path.join(R517, "done", name + ".rc")
            if not (os.path.exists(logf) and os.path.exists(rcf)):
                out.append((f"B1 {name}", False, "NOT RUN"))
                continue
            txt, rc = open(logf).read(), open(rcf).read().strip()
            w, d = W_RE.findall(txt), D_RE.findall(txt)
            if not w or not d:
                out.append((f"B1 {name}", False, f"no RESULT/PLANTED line, rc {rc}"))
                continue
            w, d = float(w[-1]), float(d[-1])
            need = 2 if a.mutate == "cb_off" else 1
            out.append((f"B1 {name}", abs(w - need) <= BAR_COUNT and abs(d - 1) <= BAR_COUNT and rc == "0", f"winding {w:+.4f} (expected {need}), planted difference {d:+.4f} (expected 1), rc {rc}"))
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} box checks pass")
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# restart: the scan-and-fit from starts outside the secant's basin, on #512's known roots
# ---------------------------------------------------------------------------------------------------------------
RS_STARS = (1.0575, 1.08)
RS_OFFSETS = {"RC1": complex(2e-6, 1e-3), "RC2": complex(-2e-6, -1e-3)}      # the coordinator's starts (I512-mac-review), 1e-3 from s1


def cmd_restart(a):
    """RS: from each start (the root + RC1/RC2's offset) at alpha_0 = 1.0575 and 1.08 the scan-and-fit and the secant return to #512's root within BAR_RS, with Re s > 1e-4;
    NP-scan and NP-fit as in `track`.  --out stores the records (the runs), --read re-reads them (the readers, with --mutate=ref_shift for the check's liveness)"""
    tr = json.load(open(a.track))
    ref = {s["alpha"]: complex(*s["s"]) for s in tr["stars"] if s.get("ok")}
    offs = RS_OFFSETS if not a.offsets else {f"o{i}": complex(*[float(x) for x in o.split(",")]) for i, o in enumerate(a.offsets.split(";"))}
    if a.read:
        recs = json.load(open(a.read))
    else:
        recs = []
        for al in RS_STARS:
            for cid, off in offs.items():
                rec, _ = attempt(2, al, ref[al] + off, None, a.mutate, a.limit, True)
                recs.append(dict(rec, cid=cid, off=[off.real, off.imag]))
                if a.out:
                    json.dump(recs, open(a.out, "w"), indent=1)
    out = []
    for rec in recs:
        al, off = rec["alpha"], complex(*rec["off"])
        s1 = ref[al] + (1e-6 if a.mutate == "ref_shift" else 0.0)
        z = complex(*rec["s"])
        d = abs(z - s1)
        sc = rec.get("scan")
        out.append((f"RS {rec['cid']} alpha_0 {al}", rec["status"] == "converged" and rec["bars"] and d <= BAR_RS and z.real > 1e-4,
                    f"start s1{off:+.1e} ({abs(off):.1e} away), root {z.real:+.9e} {z.imag:+.12f}i, |D| {rec['absD']:.1e}, status {rec['status']}, secant {rec['nD']} evaluations; |root - s1| {d:.1e} (bar {BAR_RS:g})"))
        if sc:
            e = abs(z - complex(*sc["estimate"]))
            out.append((f"NP-scan RS {rec['cid']} alpha_0 {al}", (not sc["edge"]) and e <= BAR_SCAN, f"{sc['evals']} scan evaluations, |root - estimate| {e:.2e} (bar {BAR_SCAN:g}), grid edge {sc['edge']}"))
            fr = fit_ratios(rec)
            out.append((f"NP-fit RS {rec['cid']} alpha_0 {al}", bool(fr) and all(x <= BAR_FIT for _, x in fr), f"ratios {[(n, round(x, 4)) for n, x in fr]} (bar {BAR_FIT})"))
        else:
            out.append((f"NP-scan RS {rec['cid']} alpha_0 {al}", False, "no scan record"))
    for n_, ok, d_ in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d_}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} restart checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# step 1: the box around the attractor of #512's failed secants, -8.7e-3 + 0.118i
# ---------------------------------------------------------------------------------------------------------------
STEP1 = (("PC_a1.0800", "a1.0800", (-2.85e-3, 3.15e-3), (0.0583, 0.0703), (-1.35e-3, 0.0673), 1),      # PC (first): the same size as A, around #512's s1 at 1.08 (1.523e-4 + 0.064314i)
         ("A_a1.0550", "a1.0550", (-1.2e-2, -6.0e-3), (0.112, 0.124), (-1.05e-2, 0.121), 1),
         ("A_a1.0800", "a1.0800", (-1.2e-2, -6.0e-3), (0.112, 0.124), (-1.05e-2, 0.121), 1))


def step1_jobs():
    out = []
    for name, sp, (x0, x1), (y0, y1), (pr, pi), _ in STEP1:
        c = f"$PY -u $NR/winding2.py 2 {x0:g} {x1:g} {y1:g} --y0={y0:g} --star={sp} --plant={pr:g},{pi:g} --cachedir=$R517/cache"
        out += [(f"s1_{name}", c), (f"s1_{name}_m_misplant", c + " --mutate=misplant"), (f"s1_{name}_m_reverse", c + " --mutate=reverse")]
    return out


def cmd_step1jobs(a):
    txt = "".join(f"{n}|{c}\n" for n, c in step1_jobs())
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def read_log(name):
    lf, rf = os.path.join(R517, "logs", name + ".log"), os.path.join(R517, "done", name + ".rc")
    if not (os.path.exists(lf) and os.path.exists(rf)):
        return None
    t = open(lf).read()
    w, d = W_RE.findall(t), D_RE.findall(t)
    return dict(rc=open(rf).read().strip(), w=float(w[-1]) if w else None, d=float(d[-1]) if d else None)


def check3(name, need=1):
    """one box on one cache: the plain run (rc 0, a count within 0.05 of an integer, planted difference `need`), its misplant run (rc 1, difference 0, the same count)
    and its reverse run (rc 1, difference -1, the count of opposite sign).  Returns (ok, message, count or None)"""
    r, m, v = read_log(name), read_log(name + "_m_misplant"), read_log(name + "_m_reverse")
    if r is None or m is None or v is None:
        return False, "NOT RUN", None
    n = None if r["w"] is None else round(r["w"])
    ok = r["rc"] == "0" and r["w"] is not None and abs(r["w"] - n) <= BAR_COUNT and r["d"] is not None and abs(r["d"] - need) <= BAR_COUNT
    okm = m["rc"] == "1" and m["d"] is not None and abs(m["d"]) <= BAR_COUNT and m["w"] is not None and r["w"] is not None and abs(m["w"] - r["w"]) <= BAR_COUNT
    okv = v["rc"] == "1" and v["d"] is not None and abs(v["d"] + 1) <= BAR_COUNT and v["w"] is not None and r["w"] is not None and abs(v["w"] + r["w"]) <= BAR_COUNT
    msg = (f"count {r['w']}, planted difference {r['d']} (expected {need}), rc {r['rc']}; misplant: rc {m['rc']} (expected 1), difference {m['d']} (expected 0), count {m['w']}; "
           f"reverse: rc {v['rc']} (expected 1), difference {v['d']} (expected -1), count {v['w']}")
    good = ok and okm and okv
    return good, msg, (n if good else None)


def cmd_step1(a):
    """S1: each box has rc 0, a count within 0.05 of an integer and planted difference 1; its misplant run (same cache) has rc 1, difference 0 and the same count;
    its reverse run has rc 1, difference -1 and the count of opposite sign.  S2: the positive control PC counts 1 (#512's s1 at 1.08 is inside).  Mutation plant_off: expects difference 2"""
    out, cnt = [], {}
    for name, sp, rr, ii, pl, exp in STEP1:
        need = 2 if a.mutate == "plant_off" else 1
        ok, msg, n = check3(f"s1_{name}", need)
        out.append((f"S1 {name}" + ("" if msg == "NOT RUN" else f" on {sp}, Re {rr}, Im {ii}"), ok, msg))
        if ok:
            cnt[name] = n
    if "PC_a1.0800" in cnt:
        out.append(("S2 positive control PC_a1.0800 counts #512's s1", cnt["PC_a1.0800"] == 1, f"count {cnt['PC_a1.0800']} (expected 1)"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} step-1 checks pass; counts {cnt}")
    for name in ("A_a1.0550", "A_a1.0800"):
        if name in cnt:
            say(f"READING {name}: count {cnt[name]} in Re [-1.2e-2, -6e-3], Im [0.112, 0.124] " + ("(a zero inside, or cancelling pairs)" if cnt[name] != 0 else "(no net zero; the winding does not exclude a cancelling pair)"))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# step 3: the box sweep over Re -1e-2 .. 0.1, Im 0.01 .. 0.23 at the last star the track reached (run only if s1 is lost, or if it ends inside a box of #5 that counted 0)
# ---------------------------------------------------------------------------------------------------------------
SW_RE = (-1e-2, -1e-3, 1e-4, 1e-2, 0.1)         # column edges; -1e-3 and 1e-4 are the edges of #5's n3_l2 and n1_l2
SW_IM = (0.01, 0.06, 0.12, 0.23)                # row edges
SW_PC = (3e-3, 6e-3)                            # half widths (Re, Im) of the positive-control box around the tracked root


def sweep_last(track):
    """the last accepted star of a track: (alpha, spec, s) -- the star the sweep runs on"""
    tr = json.load(open(track))
    ok = [x for x in tr["stars"] if x.get("ok")]
    x = ok[-1]
    return x["alpha"], x["spec"], complex(*x["s"])


def sweep_boxes(s1):
    """(name, Re range, Im range, planted zero): PC around the tracked root s1, the 12 tiles of the grid SW_RE x SW_IM, ALL = their union"""
    out = [("PC", (s1.real - SW_PC[0], s1.real + SW_PC[0]), (s1.imag - SW_PC[1], s1.imag + SW_PC[1]), (s1.real - 0.5 * SW_PC[0], s1.imag + 0.5 * SW_PC[1]))]
    for i in range(len(SW_RE) - 1):
        for j in range(len(SW_IM) - 1):
            x0, x1, y0, y1 = SW_RE[i], SW_RE[i + 1], SW_IM[j], SW_IM[j + 1]
            out.append((f"t{i}{j}", (x0, x1), (y0, y1), (x0 + 0.37 * (x1 - x0), y0 + 0.41 * (y1 - y0))))
    x0, x1, y0, y1 = SW_RE[0], SW_RE[-1], SW_IM[0], SW_IM[-1]
    out.append(("ALL", (x0, x1), (y0, y1), (x0 + 0.37 * (x1 - x0), y0 + 0.41 * (y1 - y0))))
    return out


def sweep_jobs(spec, s1):
    out = []
    for name, (x0, x1), (y0, y1), (pr, pi) in sweep_boxes(s1):
        c = f"$PY -u $NR/winding2.py 2 {x0:.6e} {x1:.6e} {y1:.6f} --y0={y0:.6f} --star={spec} --plant={pr:.6e},{pi:.6f} --cachedir=$R517/cache"
        out += [(f"sw_{name}", c), (f"sw_{name}_m_misplant", c + " --mutate=misplant"), (f"sw_{name}_m_reverse", c + " --mutate=reverse")]
    return out


def cmd_sweepjobs(a):
    al, spec, s1 = sweep_last(a.track)
    say(f"# last accepted star alpha_0 = {al:.10f} (spec {spec}), root {s1.real:+.10e} {s1.imag:+.12f}i")
    txt = "".join(f"{n}|{c}\n" for n, c in sweep_jobs(spec, s1))
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def cmd_sweep(a):
    """SW1: every box (PC, the 12 tiles, ALL) passes check3.  SW2: the 12 tile counts add up to the count of ALL.  SW3: PC counts at least 1 (the tracked root is inside).
    SW4: the tile that holds the tracked root counts at least 1.  Mutations: sum_off (SW2 expects the sum + 1), pc_off (SW3 expects at least 2), tile_off (SW4 expects at least 2)"""
    al, spec, s1 = sweep_last(a.track)
    say(f"sweep on alpha_0 = {al:.10f} (spec {spec}); tracked root {s1.real:+.10e} {s1.imag:+.12f}i")
    out, cnt = [], {}
    for name, rr, ii, pl in sweep_boxes(s1):
        ok, msg, n = check3(f"sw_{name}")
        out.append((f"SW1 {name}" + ("" if msg == "NOT RUN" else f", Re ({rr[0]:.4g}, {rr[1]:.4g}), Im ({ii[0]:.4g}, {ii[1]:.4g})"), ok, msg))
        if ok:
            cnt[name] = n
    tiles = [n for n, *_ in sweep_boxes(s1) if n.startswith("t")]
    if "ALL" in cnt and all(t in cnt for t in tiles):
        s = sum(cnt[t] for t in tiles)
        want = cnt["ALL"] + (1 if a.mutate == "sum_off" else 0)
        out.append(("SW2 the tile counts add up to the count of ALL", s == want, f"sum of {len(tiles)} tiles {s}, ALL {want}"))
    if "PC" in cnt:
        need = 2 if a.mutate == "pc_off" else 1
        out.append(("SW3 PC around the tracked root counts it", cnt["PC"] >= need, f"count {cnt['PC']} against at least {need}"))
    inside = [n for n, (x0, x1), (y0, y1), _ in sweep_boxes(s1) if n.startswith("t") and x0 < s1.real < x1 and y0 < s1.imag < y1]
    if inside and inside[0] in cnt:
        need = 2 if a.mutate == "tile_off" else 1
        out.append((f"SW4 tile {inside[0]} holds the tracked root", cnt[inside[0]] >= need, f"count {cnt[inside[0]]} against at least {need}"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} sweep checks pass; counts {cnt}")
    nz = {t: cnt[t] for t in tiles if cnt.get(t)}
    say(f"READING tiles with a nonzero count: {nz if nz else 'none'}; the tracked root lies in " + (f"tile {inside[0]}" if inside else "no tile (outside Re -1e-2..0.1, Im 0.01..0.23)")
        + (f"; ALL counts {cnt['ALL']}" if "ALL" in cnt else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    m = sp.add_parser("sim")
    m.add_argument("--plant", default="P11", choices=["P11"])
    m.add_argument("--end", type=float, default=ALPHA_DILUTE)
    m.add_argument("--ref0", type=float, default=None)
    t = sp.add_parser("track")
    t.add_argument("--plant", default=None, choices=[None, "P11"])
    t.add_argument("--start-json", dest="start_json", default=None)
    t.add_argument("--end", type=float, default=ALPHA_DILUTE)
    t.add_argument("--ref0", type=float, default=None)
    t.add_argument("--l", type=int, default=2)
    t.add_argument("--dir", default="down", choices=["down"])
    t.add_argument("--variants", default="v8", choices=["v8", "none"])
    t.add_argument("--limit", type=float, default=O.LIMIT)
    t.add_argument("--tail", type=int, default=3)
    t.add_argument("--refine", action="store_true")
    t.add_argument("--out", default=None)
    t.add_argument("--mutate", default=None)
    rs = sp.add_parser("restart")
    rs.add_argument("--track", required=True)
    rs.add_argument("--offsets", default=None, help="RE,IM;RE,IM (default: the coordinator's RC1, RC2)")
    rs.add_argument("--limit", type=float, default=3600.0)
    rs.add_argument("--out", default=None)
    rs.add_argument("--read", default=None, help="re-read the records of an earlier run instead of running")
    rs.add_argument("--mutate", default=None)
    r = sp.add_parser("report")
    r.add_argument("--tracks", required=True)
    b = sp.add_parser("boxes")
    b.add_argument("--tracks", required=True)
    b.add_argument("--sb-all", dest="sb_all", action="store_true")
    b.add_argument("--prefix", default="on_")
    b.add_argument("--out", default=None)
    c = sp.add_parser("boxcheck")
    c.add_argument("--tracks", required=True)
    c.add_argument("--prefix", default="on_")
    c.add_argument("--mutate", default=None)
    sj = sp.add_parser("step1jobs")
    sj.add_argument("--out", default=None)
    s1 = sp.add_parser("step1")
    s1.add_argument("--mutate", default=None)
    sw = sp.add_parser("sweepjobs")
    sw.add_argument("--track", required=True)
    sw.add_argument("--out", default=None)
    sk = sp.add_parser("sweep")
    sk.add_argument("--track", required=True)
    sk.add_argument("--mutate", default=None)
    di = sp.add_parser("dilute")
    di.add_argument("--root", default=None, help="folder with #5's box logs (I512-rpi5)")
    di.add_argument("--track", default=None)
    di.add_argument("--mutate", default=None)
    a = ap.parse_args()
    if (a.cmd == "track" or (a.cmd == "restart" and not a.read)) and not os.path.realpath(F.STARS).startswith(os.path.realpath(R517)):
        ap.error(f"CP_SNAP must point into {R517} (stars are built beside it); it is {CP.SNAP}")
    if a.cmd == "track" and not a.plant and not a.start_json:
        ap.error("a real track needs --start-json")
    if a.cmd == "dilute" and not a.root:
        ap.error("dilute needs --root (the folder with #512's dil5_*/dils_* logs)")
    return {"sim": cmd_sim, "track": cmd_track, "restart": cmd_restart, "report": O.cmd_report, "boxes": O.cmd_boxes, "boxcheck": cmd_boxcheck, "step1jobs": cmd_step1jobs,
            "step1": cmd_step1, "sweepjobs": cmd_sweepjobs, "sweep": cmd_sweep, "dilute": D.cmd_dilute}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
