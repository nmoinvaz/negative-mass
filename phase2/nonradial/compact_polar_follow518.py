#!/usr/bin/env python
"""#518: follow the growing l = 3 needle zeros of the compact star (c03, the upper zero, c04) along alpha_0 = 1.10 .. 1.51.

The determinant is #6's `polar_solver` D (through compact_polar.py), the star family is #505's (copied, sha256 checked). #502's
secant, bars, variants and #505's window rule are imported unchanged. New here: the start of each star's secant. A needle zero has
width 1e-8 and |D| saturates away from it, so no secant or scan starts from a predictor that is 1e-3 off. The start is found from
the phase of D alone (compact_polar_follow518_compass.py): ring pairs at shrinking radius, then a verification ring at 1e-8.

    python compact_polar_follow518.py track  --zero=c03|up|c04 --dir=down|up [--start-json=F] --out=F.json [--mutate=NAME]
    python compact_polar_follow518.py track  --plant=P4 --dir=down --out=F.json [--mutate=NAME]
    python compact_polar_follow518.py synth  [--mutate=NAME]                     compass on planted functions, no D evaluations
    python compact_polar_follow518.py synthbox [--mutate=NAME]                   box counts on planted functions, no D evaluations
    python compact_polar_follow518.py box    --from-track=F.json --alpha=A --side=R|L [--plant] [--mutate=NAME] --out=F.json
    python compact_polar_follow518.py report --tracks=F1.json,F2.json [--boxes=B1.json,...] [--out=FILE]

Env: CP_SNAP = $R518/stars518/snap (own stars; I505-rpi5 is only read), R518 = the raw folder.
Mutations (each must make one check fire): see raw README, "Declaration".
"""
import argparse
import cmath
import json
import math
import os
import random
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np  # noqa: E402
import compact_polar_onset505 as O  # noqa: E402
import compact_polar_follow518_compass as K  # noqa: E402
sys.argv = _argv

F, T, CP, say = O.F, O.T, O.CP, O.say
Z = F.Z
R518 = os.environ.get("R518", os.path.expanduser("~/Source/negative-mass-raw/I518-rpi5"))

RTOL_C, RTOL_R = 1e-10, 1e-12      # compass at the integrator tolerance that costs 4.4 s; records at the one that clears #549's bar
CP.RTOL = RTOL_R                   # the 8 variants (T.new_problem default) run at rtol 1e-12 as in #549's VB
HMAX, HMIN, H0 = 0.05, 0.0125, 0.0125
RATIO, REF_FLOOR = F.RATIO, F.REF_FLOOR
RING_K = 8                         # points per ring
STAGES = (1.0, 0.1, 1e-3)          # outer ring radius of stage k as a multiple of the first radius; the inner ring is a tenth of it
R_VERIFY = 1e-8                    # verification ring about the compass estimate
R1_MIN, R1_MAX, R1_FRAC = 3e-3, 6e-2, 1.0
BAR_C = 1e-9                       # C1: compass estimate against the secant root
BAR_RMS = math.radians(0.2)        # C3: residual of the stage-1 fit (stage 0 may be coarse; recorded only)
BAR_START = 1e-11                  # T1': start root against the source value
BRACKET_WIDTH = 0.0125
WIN_FRAC = O.WIN_FRAC
WIN_RING = 0.97            # compass ring points stay below WIN_RING (1 - w), short of the branch point at Im s = 1 - w
ZEROS = {                          # source values of the start root at alpha_0 = 1.30 (the file and bar of T1' are in the README)
    "c03": dict(s=complex(3.053868421787564e-08, 0.3877696008367554), src="I549-rpi5 needle c03 (indep_ell3_549_lib.C03)"),
    "up": dict(s=complex(1.360884926695e-06, 0.2587111372968), src="I548-rpi5 README, #6's secant from the upper zero"),
    "c04": dict(s=complex(2.424469434673e-09, 5.126371315003e-01), src="I549-rpi5 needle c04 (indep_ell3_549_lib.C04)"),
}


def target_of(al_prev, h, dirn, end):
    """the next multiple of the nominal step h strictly beyond al_prev, not past end"""
    x = al_prev / h
    n = round(x) + dirn if abs(x - round(x)) < 1e-6 else (math.ceil(x - 1e-9) - 1 if dirn < 0 else math.floor(x + 1e-9) + 1)
    tgt = round(n * h, 4)
    return max(tgt, end) if dirn < 0 else min(tgt, end)


def predict(hist, al, mutate):
    """Lagrange extrapolation of the last (up to three) accepted roots in alpha_0"""
    pts = hist[-3:]
    if len(pts) == 1:
        return pts[0][1]
    xs = [p[0] for p in pts]
    out = 0j
    for i, (xi, si) in enumerate(pts):
        w = 1.0
        for j, xj in enumerate(xs):
            if j != i:
                w *= (al - xj) / (xi - xj)
        out += w * si
    if mutate == "predict_sign":
        out = pts[-1][1] - (out - pts[-1][1])
    return out


# ---------------------------------------------------------------------------------------------------------------
# the compass
# ---------------------------------------------------------------------------------------------------------------
def locate(D, center, r1, mutate=None, k=RING_K, tag=""):
    """ring pairs (r, r/10) at r = r1 STAGES[i] about the running estimate, a joint order-1 phase fit each; then the verification ring
    at R_VERIFY (order-0 fit, winding). D is any callable of s. Returns the record; z is the estimate to start the secant from."""
    t0 = time.time()
    rec = dict(r1=r1, stages=[], n=0, ok=False)
    z = complex(center)
    conj = mutate == "compass_conj"
    for i, f in enumerate(STAGES):
        r = r1 * f
        radii = (r,) if mutate == "compass_one_ring" else (r, r / 10)
        pts, ds, wind = [], [], []
        for rr in radii:
            p = K.ring(z, rr, k, 0.1 + 0.37 * i)
            d = [D(x) for x in p]
            d = [x.conjugate() for x in d] if conj else d
            wind.append(K.winding(d))
            pts += p
            ds += d
        fit = K.fit(np.array(pts), np.array(ds), z, 1, scale=radii[-1])
        rec["stages"].append(dict(r=r, wind=wind, z=[fit["z"].real, fit["z"].imag], shift=float(abs(fit["z"] - z)), rms=fit["rms"], c=abs(fit["c"]),
                                  phi0=fit["phi0"], err=fit["err"]))
        z = fit["z"]
        rec["n"] += k * len(radii)
        say(f"    {tag}compass stage {i}: r {r:.1e} z = {z.real:+.10e} {z.imag:+.13e}i  shift {rec['stages'][-1]['shift']:.2e}  rms {math.degrees(fit['rms']):.4f} deg  "
            f"winding {wind}  ({time.time() - t0:.0f} s)")
    zc = z + (3e-9 if mutate in ("compass_shift", "no_early_stop") else 0.0)
    p = K.ring(zc, R_VERIFY, k, 0.1)
    d = [D(x) for x in p]
    f0 = K.fit(np.array(p), np.array(d), zc, 0, scale=R_VERIFY)
    wv = K.winding(d)
    rec.update(z_stage=[z.real, z.imag], verify=dict(wind=wv, shift=float(abs(f0["z"] - zc)), rms=f0["rms"], dmin=float(min(abs(x) for x in d)), dmax=float(max(abs(x) for x in d))))
    rec["n"] += k
    rec["z"] = f0["z"] if abs(wv - 1) < 1e-9 and abs(f0["z"] - zc) <= 10 * R_VERIFY else zc
    rec["ok"] = bool(abs(wv - 1) < 1e-9 and abs(f0["z"] - zc) <= BAR_C)
    if mutate == "compass_bias":                       # a start the verification ring accepts but the secant root contradicts (C1)
        rec["z"] = rec["z"] + 5e-9j
    rec["sec"] = time.time() - t0
    say(f"    {tag}compass verify: winding {wv:+.0f}  order-0 shift {rec['verify']['shift']:.2e}  rms {math.degrees(f0['rms']):.4f} deg  |D| {rec['verify']['dmin']:.2e}..{rec['verify']['dmax']:.2e}  "
        f"{'ok' if rec['ok'] else 'FAIL'}  ({rec['sec']:.0f} s, {rec['n']} evaluations)")
    return rec


# ---------------------------------------------------------------------------------------------------------------
# one star
# ---------------------------------------------------------------------------------------------------------------
def wim_of(w, win_frac, win_cap, mutate):
    return win_cap if mutate == "wim_const" else min(win_cap, win_frac * (1.0 - w))


def attempt(l, al, s_guess, plant, mutate, limit, first, r1, win_frac, win_cap):
    """compass at rtol 1e-10 from s_guess, then #502's secant at rtol 1e-12 from the compass estimate"""
    F.ensure_star(al)
    spec = F.spec_of(al, None)
    if mutate == "star_shift":
        al2 = round(al + 0.05, 4) if al < 1.499 else round(al - 0.05, 4)
        F.ensure_star(al2)
        spec = F.spec_of(al2, None)
    st, ac = CP.make_star(spec, 1e-10)
    T.FOLLOW = F.follow_of(al)
    ident = T.star_identity(al, st, ac)
    F.WIN_IM = wim_of(float(st.w), win_frac, win_cap, mutate)
    p = plant(al) if plant else None
    fac = (lambda s: s - p) if plant else None
    Pc = CP.problem(st, l, rtol=RTOL_C, phi_cut=CP.PHICUT)
    t0 = time.time()
    wring = WIN_RING * (1.0 - float(st.w))

    def Dw(s):
        if abs(s.real) > F.WIN_RE or abs(s.imag) > wring:
            raise F.WindowExit(complex(s))
        return Pc.D(s) * (fac(s) if fac else 1.0)
    try:
        comp = dict(ok=True, z=complex(s_guess), n=0, skipped=True, sec=0.0) if first else locate(Dw, s_guess, r1, mutate)    # the start star is solved from its source value, as in #502
    except F.WindowExit as e:
        say(f"    compass ring point {e.s} outside the window")
        comp = dict(ok=False, z=e.s, n=0, window=True, sec=time.time() - t0)
    except (ArithmeticError, ValueError, RuntimeError) as e:
        say(f"    compass raised {type(e).__name__}: {e}")
        comp = dict(ok=False, z=complex(s_guess), n=0, error=str(e), sec=time.time() - t0)
    if not comp["ok"] and mutate != "no_early_stop":
        r = dict(status="window" if comp.get("window") else "compass", s=comp["z"], absD=float("inf"), last=float("inf"), n=0, steps=[], sec=0.0)     # no secant from a start the ring checks reject
        P = Pc
    else:
        P = CP.problem(st, l, rtol=RTOL_R, phi_cut=CP.PHICUT)
        nmax = 2 if (mutate == "secant_cap" and not first) or mutate == "secant_cap0" else 40
        r = F.secant_fine(P, comp["z"], fac, nmax, 1.0 if mutate == "timeout" else limit)
    z = r["s"]
    rec = dict(alpha=al, spec=spec, ident=ident, wim=F.WIN_IM, wring=wring, status=r["status"], s=[z.real, z.imag], absD=r["absD"], last=r["last"], nD=r["n"], r_m=float(P.rm),
               sec=time.time() - t0, compass={k: v for k, v in comp.items() if k != "z"}, z_compass=[comp["z"].real, comp["z"].imag], guess=[complex(s_guess).real, complex(s_guess).imag])
    rec["d_compass"] = float(abs(z - comp["z"])) if r["status"] == "converged" else None
    if plant:
        rec.update(p=[p.real, p.imag], err=float(abs(z - p)))
    rec["bars"] = bool(r["status"] == "converged" and r["absD"] <= T.BAR_D and r["last"] <= T.BAR_STEP)
    return rec


def classify_star(rec, a, l, z):
    """the 8 variants at the star (rtol 1e-12), the class from their signs, and whether the spread resolves the sign"""
    if a.variants == "v8" and not a.plant:
        vs, done = F.limited(lambda: T.run_variants(rec["spec"], l, z, a.mutate), a.limit)
        if not done:
            return False
        if a.mutate == "variant_shift":                # one variant root 3e-8 off the base (F7 spread bar)
            vs[0]["s"][0] += 3e-8
        rec["variants"] = vs
        rec["class"], rec["spread"] = T.classify(rec["s"], vs, a.mutate)
        rec["resolved"] = bool(rec["spread"] < abs(rec["s"][0]) / 10)
        say(f"  class {rec['class']}, spread over the 8 {rec['spread']:.2e} (bar {T.BAR_SPREAD:g}; sign resolved if < Re s / 10 = {abs(rec['s'][0]) / 10:.2e}: {rec['resolved']})")
    else:
        rec["class"] = "growing" if (-z.real if a.mutate == "sign_flip" else z.real) > 0 else "decaying"
    return True


def r1_of(s_guess, s_prev, first, a):
    if first or s_prev is None:
        return a.r1_first
    return min(R1_MAX, max(R1_MIN, R1_FRAC * abs(s_guess - s_prev)))


def bracket_sorted(stars, mutate=None):
    return O.bracket_sorted(stars, mutate)


def cmd_track(a):
    l = 3
    plant = F.PLANTS[a.plant] if a.plant else None
    dirn = -1 if a.dir == "down" else 1
    zero = None if plant else ZEROS[a.zero]
    tag = a.plant or a.zero
    s_src = plant(a.start_alpha) + T.PLANT_OFFSET if plant else zero["s"]
    res = dict(zero=tag, l=l, plant=a.plant, mutate=a.mutate, dir=a.dir, stars=[], attempts=[], lost_at=None, given_up_at=None, reason=None, start=[s_src.real, s_src.imag],
               start_source=None if plant else zero["src"], start_json=a.start_json,
               params=dict(HMAX=a.hmax, HMIN=a.hmin, H0=a.h0, RATIO=RATIO, REF_FLOOR=REF_FLOOR, LIMIT=a.limit, WIN_RE=F.WIN_RE, WIN_FRAC=a.win_frac, WIN_CAP=a.win_cap, WIN_RING=WIN_RING, ref0=a.ref0,
                           A_START=a.start_alpha, A_END=a.end, REFINE=a.refine, R1_FIRST=a.r1_first, R1_MIN=R1_MIN, R1_MAX=R1_MAX, R1_FRAC=R1_FRAC, STAGES=list(STAGES),
                           R_VERIFY=R_VERIFY, RING_K=RING_K, RTOL_C=RTOL_C, RTOL_R=RTOL_R, BAR_C=BAR_C, BAR_START=BAR_START, TAIL=None))

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    def fail(al, rec, why):
        say(f"  GIVEN UP/LOST at alpha_0 = {al:.4f}: {why}; last s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last step {rec['last']:.1e}")

    hist = []
    if a.start_json:                                           # the other chain's accepted start star (same solve, not repeated)
        src = json.load(open(a.start_json))
        s0 = next(s for s in src["stars"] if s.get("ok") and s.get("start"))
        at = next(x for x in src["attempts"] if x.get("start"))
        rec = dict(s0, copied_from=a.start_json)
        res["attempts"].append(dict(at, ok=True, copied_from=a.start_json))
        res["stars"].append(rec)
        hist.append((a.start_alpha, complex(*rec["s"])))
        say(f"alpha_0 = {a.start_alpha:.4f} (start, copied from {a.start_json}): s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i")
    else:
        t = time.time()
        rec = attempt(l, a.start_alpha, s_src, plant, a.mutate, a.limit, True, a.r1_first, a.win_frac, a.win_cap)
        rec.update(jump=float(abs(complex(*rec["s"]) - s_src)), h=0.0, hnom=0.0, reason="start", start=True, a_from=a.start_alpha, prev=[s_src.real, s_src.imag])
        if not plant:
            rec["d_source"] = float(abs(complex(*rec["s"]) - (s_src + (1e-10 if a.mutate == "start_offset" else 0.0))))
        ok0 = rec["bars"] and rec["jump"] <= T.BAR_JUMP
        res["attempts"].append(dict(rec, ok=ok0))
        say(f"alpha_0 = {a.start_alpha:.4f} (start): s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  "
            f"ident {'ok' if rec['ident']['ok'] else 'FAIL'}  ({time.time() - t:.0f} s)" + ("" if plant else f"  |s - source| = {rec['d_source']:.2e} (bar {BAR_START:g})"))
        if not ok0:
            res["lost_at" if rec["status"] != "timeout" else "given_up_at"] = a.start_alpha
            res["reason"] = rec["status"] if rec["status"] != "converged" else "start root misses the bars"
            fail(a.start_alpha, rec, res["reason"])
            res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
            return finish(a, res, save)
        rec["ok"] = True
        if not classify_star(rec, a, l, complex(*rec["s"])):
            rec.update(ok=False, **{"class": "undetermined"})
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = a.start_alpha, "timeout in the variants"
            return finish(a, res, save)
        res["stars"].append(rec)
        hist.append((a.start_alpha, complex(*rec["s"])))
    save()

    al_prev, h, prev_move = a.start_alpha, a.h0, None
    s_prev = hist[-1][1]
    while (al_prev - a.end) * dirn < -1e-9:
        al = target_of(al_prev, h, dirn, a.end)
        ref = a.ref0 if prev_move is None else max(prev_move, REF_FLOOR)
        s_guess = predict(hist, al, a.mutate)
        r1 = r1_of(s_guess, s_prev, len(hist) == 1, a)
        t = time.time()
        rec = attempt(l, al, s_guess, plant, a.mutate, a.limit, False, r1, a.win_frac, a.win_cap)
        z = complex(*rec["s"])
        rec.update(prev=[s_prev.real, s_prev.imag], move=float(abs(z - s_prev)), start_err=float(abs(z - s_guess)) if len(hist) > 1 else None)
        rec.update(h=float(abs(al_prev - al)), hnom=h, ref=ref, ratio=rec["move"] / ref, jump=rec["move"], a_from=al_prev)
        at_min = h <= a.hmin + 1e-12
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
        say(f"alpha_0 = {al:.4f} (from {al_prev:.4f}, h {rec['h']:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  move {rec['move']:.2e} = "
            f"{rec['ratio']:.1f} x ref {ref:.1e}  guess error {rec['start_err'] if rec['start_err'] is not None else float('nan'):.2e}  compass {'ok' if rec['compass'].get('ok') else 'FAIL'}  evals {rec['nD']}  "
            f"{reason.upper()}  ident {'ok' if rec['ident']['ok'] else 'FAIL'}  ({time.time() - t:.0f} s)" + (f"  planted error {rec['err']:.2e}" if plant else ""))
        save()
        if reason == "timeout":
            res["given_up_at"], res["reason"] = al, "timeout"
            fail(al, rec, f"the star passed {a.limit:.0f} s without a root")
            break
        if reason != "accepted":
            if at_min:
                res["lost_at"], res["reason"] = al, reason
                fail(al, rec, f"{reason} at the smallest step {a.hmin}")
                break
            h /= 2
            continue
        rec["ok"] = True
        if not classify_star(rec, a, l, z):
            rec.update(ok=False, **{"class": "undetermined"})
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = al, "timeout in the variants"
            fail(al, rec, "the variants passed the star limit")
            break
        res["stars"].append(rec)
        save()
        CP._cache.clear()
        hist.append((al, z))
        s_prev, al_prev, prev_move = z, al, rec["move"]
        h = min(2 * h, a.hmax)
    return finish(a, res, save)


def finish(a, res, save):
    res["bracket"] = bracket_sorted(res["stars"], a.mutate)
    if a.refine and res["bracket"] and not res["given_up_at"]:           # a bracket formed before a loss is still bisected
        res["track_end"] = dict(lost_at=res["lost_at"], reason=res["reason"])
        refine(a, res, save)
        res["bracket"] = bracket_sorted(res["stars"], a.mutate)
    acc = [s["alpha"] for s in res["stars"] if s.get("ok")]
    res["reached"] = (min(acc) if a.dir == "down" else max(acc)) if acc else None
    say(f"reached alpha_0 = {res['reached']}; lost at {res['lost_at']}; given up at {res['given_up_at']} ({res['reason']}); bracket {res['bracket']}")
    save()
    return 0


def refine(a, res, save):
    """bisect the sign bracket until its width is <= BRACKET_WIDTH; each star from the root of the growing side, compass ring r1 from the bracket's root distance"""
    plant = F.PLANTS[a.plant] if a.plant else None
    while True:
        lo, hi, side = bracket_sorted(res["stars"])
        if hi - lo <= BRACKET_WIDTH + 1e-9:
            return
        mid = round((lo + hi) / 2, 4)
        near = next(s for s in res["stars"] if s.get("ok") and abs(s["alpha"] - (lo if side == "lo" else hi)) < 1e-9)
        far = next(s for s in res["stars"] if s.get("ok") and abs(s["alpha"] - (hi if side == "lo" else lo)) < 1e-9)
        s_from = (complex(*near["s"]) + complex(*far["s"])) / 2                       # the chord midpoint: the bisected star lies between the two roots
        r1 = min(R1_MAX, max(R1_MIN, R1_FRAC * abs(complex(*near["s"]) - complex(*far["s"]))))
        t = time.time()
        rec = attempt(3, mid, s_from, plant, a.mutate, a.limit, False, r1, a.win_frac, a.win_cap)
        z = complex(*rec["s"])
        rec.update(h=float(abs(near["alpha"] - mid)), hnom=float(abs(near["alpha"] - mid)), ref=float("nan"), ratio=float("nan"), move=float(abs(z - complex(*near["s"]))), a_from=near["alpha"], refine=True,
                   prev=near["s"], start_err=None)
        rec["jump"] = rec["move"]
        ok = rec["bars"] and rec["move"] <= T.BAR_JUMP
        rec["reason"] = "accepted" if ok else ("timeout" if rec["status"] == "timeout" else "nonconv")
        res["attempts"].append(dict(rec, ok=ok))
        say(f"refine alpha_0 = {mid:.4f} (bracket {lo:.4f} .. {hi:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  {rec['reason'].upper()}  ({time.time() - t:.0f} s)")
        if not ok:
            res["reason"] = f"refine failed at {mid:.4f}: {rec['reason']}"
            res["lost_at"] = mid if rec["reason"] != "timeout" else res["lost_at"]
            res["given_up_at"] = mid if rec["reason"] == "timeout" else None
            res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
            save()
            return
        rec["ok"] = True
        if not classify_star(rec, a, 3, z):
            rec.update(ok=False, **{"class": "undetermined"})
            res["stars"].append(rec)
            res["given_up_at"], res["reason"] = mid, "timeout in the variants"
            save()
            return
        res["stars"].append(rec)
        save()
        CP._cache.clear()


# ---------------------------------------------------------------------------------------------------------------
# box counts: the winding of D around a rectangle with one edge on the imaginary axis (no cut below Im s = 1 - w)
# ---------------------------------------------------------------------------------------------------------------
BOX_HALF = 1e-7                   # half height and width of a box side
BOX_STEP = math.pi / 3            # B3: largest phase step between neighbors on a counted boundary
BOX_INT = 1e-6                    # B3: distance of a count from an integer


def box_edges(side, zc, half, mutate):
    sh = 1e-6 if mutate == "box_shift" else 0.0                     # a box moved off the zero (B1 must fire)
    re0, re1 = (0.0, half) if side == "R" else (-half, 0.0)
    return re0 + sh, re1 + sh, zc.imag - half, zc.imag + half


def cmd_box(a):
    """winding of D (rtol 1e-10) around the box on side R (Re s in [0, half]) or L (Re s in [-half, 0]) about Im s of the star's root; a planted factor
    (s - p) with p inside the box adds one zero (B2). expect = zeros inside: the root of the track at alpha_0, plus the plant."""
    src = json.load(open(a.from_track))
    st = next(x for x in src["stars"] if x.get("ok") and abs(x["alpha"] - a.alpha) < 1e-9)
    zc = complex(*st["s"])
    F.ensure_star(a.alpha)
    spec = F.spec_of(a.alpha, None)
    star, ac = CP.make_star(spec, 1e-10)
    T.FOLLOW = F.follow_of(a.alpha)
    ident = T.star_identity(a.alpha, star, ac)
    P = CP.problem(star, 3, rtol=RTOL_C, phi_cut=CP.PHICUT)
    re0, re1, im0, im1 = box_edges(a.side, zc, a.half, a.mutate)
    p = complex((1 if a.side == "R" else -1) * a.half / 2, zc.imag) if a.plant else None
    conj = a.mutate == "box_conj"

    def D(s):
        d = P.D(s) * ((s - p) if p is not None else 1.0)
        return d.conjugate() if conj else d
    t0 = time.time()
    cnt, samples, mx, passes = K.box_winding(D, re0, re1, im0, im1, max_dphi=3.0 if a.mutate == "box_coarse" else BOX_STEP)
    ue = box_edges(a.side, zc, a.half, None)                       # the claim is made for the unshifted box
    inside = lambda z: ue[0] < z.real < ue[1] and ue[2] < z.imag < ue[3]
    expect = (1 if inside(zc) else 0) + (1 if p is not None else 0)
    rec = dict(alpha=a.alpha, side=a.side, plant=a.plant, mutate=a.mutate, half=a.half, edges=[re0, re1, im0, im1], root=[zc.real, zc.imag], cls={"growing": "decaying", "decaying": "growing"}.get(st.get("class"), st.get("class")) if a.mutate == "cls_flip" else st.get("class"), p=None if p is None else [p.real, p.imag],
               count=cnt, expect=expect, n=len(samples), max_step=mx, passes=passes, dmin=float(min(abs(d) for _, d in samples)), seconds=time.time() - t0, ident=ident)
    say(f"box alpha_0 = {a.alpha:.4f} side {a.side}{' planted' if p is not None else ''}: count {cnt:+.9f} (expect {expect}), {len(samples)} samples, {passes} refinements, max step {mx:.3f} rad, "
        f"min |D| {rec['dmin']:.2e}  ({rec['seconds']:.0f} s)")
    if a.out:
        json.dump(rec, open(a.out, "w"), indent=1)
    return 0


def cmd_synthbox(a):
    rng = random.Random(5180)
    rows = []
    for trial in range(a.trials):
        for name in ("holomorphic", "cone"):
            dre = rng.choice([-1, 1]) * 10 ** rng.uniform(a.exp_lo, a.exp_hi)
            zc = complex(dre, 0.39 + 0.02 * rng.uniform(-1, 1))
            c = complex(rng.uniform(-150, 150), rng.uniform(-150, 150))
            D0 = synth_functions(zc, c, rng.uniform(-math.pi, math.pi), 1e-6, 0.0, rng)[name]
            for side in ("R", "L"):
                re0, re1, im0, im1 = box_edges(side, zc, BOX_HALF, a.mutate)
                D = (lambda s: D0(s).conjugate()) if a.mutate == "box_conj" else D0
                cnt, smp, mx, _ = K.box_winding(D, re0, re1, im0, im1, max_dphi=3.0 if a.mutate == "box_coarse" else BOX_STEP)
                exp = int(re0 < dre < re1) if a.mutate != "box_shift" else int(0.0 < dre < BOX_HALF) if side == "R" else int(-BOX_HALF < dre < 0.0)
                ok = abs(cnt - exp) <= BOX_INT and mx <= BOX_STEP + 1e-9
                rows.append(dict(trial=trial, fn=name, side=side, dre=dre, count=cnt, expect=exp, n=len(smp), ok=bool(ok)))
                say(f"synthbox {trial:2d} {name:12s} side {side} Re z {dre:+.2e}: count {cnt:+.6f} expect {exp}  {len(smp)} samples  max step {mx:.2f}  {'PASS' if ok else 'FAIL'}")
    bad = sum(not r["ok"] for r in rows)
    say(f"{len(rows) - bad} of {len(rows)} planted box counts within {BOX_INT:g} of the integer expected")
    if a.out:
        json.dump(dict(mutate=a.mutate, rows=rows), open(a.out, "w"), indent=1)
    return 1 if bad else 0


def checks_boxes(recs, tracks):
    out = []
    plain = [r for r in recs if not r["plant"]]
    out.append(("B1 count equals the zeros inside (secant root, plus the plant)", all(abs(r["count"] - r["expect"]) <= BOX_INT for r in recs) and bool(recs),
                "; ".join(f"{r['alpha']:.4f}{r['side']}{'p' if r['plant'] else ''} {r['count']:+.6f} (expect {r['expect']})" for r in recs)))
    out.append(("B3 counts are integers and the boundary is resolved", all(abs(r["count"] - round(r["count"])) <= BOX_INT and r["max_step"] <= BOX_STEP + 1e-9 for r in recs) and bool(recs),
                f"max distance from an integer {max((abs(r['count'] - round(r['count'])) for r in recs), default=float('nan')):.1e}, max step {max((r['max_step'] for r in recs), default=float('nan')):.3f} rad"))
    by = {(r["alpha"], r["side"]): r for r in plain}
    pairs = [(by[(r["alpha"], r["side"])], r) for r in recs if r["plant"] and (r["alpha"], r["side"]) in by]
    out.append(("B2 a planted zero adds one to the count of its box", bool(pairs) and all(abs(q["count"] - b["count"] - 1) <= BOX_INT for b, q in pairs),
                "; ".join(f"{b['alpha']:.4f}{b['side']} {q['count']:+.6f} - {b['count']:+.6f}" for b, q in pairs) or "no planted box"))
    cl = [r for r in plain if r.get("cls") in ("growing", "decaying")]
    out.append(("B4 the box on the side of the class holds the zero, the other none", bool(cl) and all(r["count"] > 0.5 if (r["side"] == "R") == (r["cls"] == "growing") else r["count"] < 0.5 for r in cl),
                "; ".join(f"{r['alpha']:.4f} {r['cls']} side {r['side']} count {r['count']:+.3f}" for r in cl)))
    for tr in tracks:
        br = tr.get("bracket")
        if br:
            need = {(round(br[0], 4), s) for s in "RL"} | {(round(br[1], 4), s) for s in "RL"}
            have = {(round(r["alpha"], 4), r["side"]) for r in plain}
            out.append((f"B5 {tr['zero']} {tr['dir']} boxes on both sides at both bracket stars {br[0]:.4f}, {br[1]:.4f}", need <= have, f"missing {sorted(need - have)}" if need - have else "all four present"))
    return out


# ---------------------------------------------------------------------------------------------------------------
# planted compass: no D evaluations
# ---------------------------------------------------------------------------------------------------------------
def synth_functions(p, c, phi0, nu, noise, rng):
    """D = (s - p) exp(i phi0 + c (s - p)) (holomorphic) and D = i K g / sqrt(|g|^2 + nu^2) exp(i phi0 + i Im(c g)) (cone), each times (1 + noise e) with e complex normal"""
    def hol(s):
        g = s - p
        return g * cmath.exp(1j * phi0 + c * g) * (1 + noise * complex(rng.gauss(0, 1), rng.gauss(0, 1)))

    def cone(s):
        g = s - p
        return 1j * g / math.sqrt(abs(g) ** 2 + nu ** 2) * cmath.exp(1j * phi0 + 1j * (c * g).imag) * 0.07 * (1 + noise * complex(rng.gauss(0, 1), rng.gauss(0, 1)))
    return {"holomorphic": hol, "cone": cone}


SYNTH_BAR = 1e-11


def cmd_synth(a):
    rng = random.Random(518)
    rows, bad = [], 0
    for trial in range(a.trials):
        p = complex(3e-8 * rng.uniform(0.2, 3), 0.39 + 0.02 * rng.uniform(-1, 1))
        c = complex(rng.uniform(-150, 150), rng.uniform(-150, 150))
        phi0 = rng.uniform(-math.pi, math.pi)
        r1 = rng.choice([3e-3, 1e-2])
        off = rng.uniform(0.3, 1.2) * r1 * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
        truth = p + (1e-9 if a.mutate == "synth_shift" else 0.0)
        for name, D in synth_functions(p, c, phi0, 1e-6, 6e-6, rng).items():
            rec = locate(D, p + off, r1, "compass_" + a.mutate[6:] if a.mutate and a.mutate.startswith("synth_") and a.mutate != "synth_shift" else None, tag=f"synth {trial} {name} ")
            err = abs(rec["z"] - truth)
            rows.append(dict(trial=trial, fn=name, r1=r1, off=abs(off), err=float(err), ok=bool(rec["ok"] and err <= SYNTH_BAR)))
            say(f"synth {trial:2d} {name:12s} r1 {r1:.0e} offset {abs(off):.1e}: error {err:.2e}  compass ok {rec['ok']}  {'PASS' if rows[-1]['ok'] else 'FAIL'}")
    bad = sum(not r["ok"] for r in rows)
    say(f"{len(rows) - bad} of {len(rows)} planted recoveries within {SYNTH_BAR:g}; max error {max(r['err'] for r in rows):.2e}")
    if a.out:
        json.dump(dict(mutate=a.mutate, bar=SYNTH_BAR, rows=rows), open(a.out, "w"), indent=1)
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# checks and report
# ---------------------------------------------------------------------------------------------------------------
def simulate(plant, a0, end, dirn, ref0, hmax, hmin, h0, refine=False):
    """the accepted alphas, the rejected steps and the bracket of a planted zero recovered exactly at every star (the rules of `track` applied to p alone)"""
    s_prev, al_prev, h, prev_move = plant(a0), a0, h0, None
    acc, rej = [a0], []
    while (al_prev - end) * dirn < -1e-9:
        al = target_of(al_prev, h, dirn, end)
        s = plant(al)
        move, ref = abs(s - s_prev), (ref0 if prev_move is None else max(prev_move, REF_FLOOR))
        at_min = h <= hmin + 1e-12
        reason = "jump" if move > T.BAR_JUMP else "ratio" if (move / ref > RATIO and not at_min) else "accepted"
        if reason != "accepted":
            if at_min:
                return dict(acc=acc, rej=rej, bracket=None, lost=al, reason=reason)
            rej.append((al_prev, al, reason))
            h /= 2
            continue
        acc.append(al)
        s_prev, al_prev, prev_move = s, al, move
        h = min(2 * h, hmax)
    cl = {x: ("growing" if plant(x).real > 0 else "decaying") for x in acc}
    br = bracket_sorted([dict(alpha=x, ok=True, **{"class": c}) for x, c in cl.items()])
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


def window_violations(tr):
    bad, prev_move, prev = [], None, None
    ref0, hmin = tr["params"]["ref0"], tr["params"]["HMIN"]
    for st in tr["stars"]:
        if not st.get("ok") or st.get("refine"):
            continue
        if prev is not None:
            move = abs(complex(*st["s"]) - complex(*prev["s"]))
            ref = ref0 if prev_move is None else max(prev_move, REF_FLOOR)
            if move > RATIO * ref * (1 + 1e-9) and st.get("hnom", HMAX) > hmin + 1e-12:
                bad.append(f"{prev['alpha']:.4f} -> {st['alpha']:.4f}: move {move:.2e} = {move / ref:.1f} x ref {ref:.1e}")
            prev_move = move
        prev = st
    return bad


def checks_track(tr):
    out = []
    st = tr["stars"]
    acc = [s for s in st if s.get("ok")]
    z = tr["zero"]
    p = tr["params"]
    dirn = -1 if tr["dir"] == "down" else 1
    if tr["plant"]:
        ex = simulate(F.PLANTS[tr["plant"]], p["A_START"], p["A_END"], dirn, p["ref0"], p["HMAX"], p["HMIN"], p["H0"], p["REFINE"])
        errs = [s["err"] for s in acc if "err" in s]
        al = [s["alpha"] for s in acc]
        rej = [(x["a_from"], x["alpha"], x["reason"]) for x in tr["attempts"] if not x["ok"]]
        out.append((f"F1 {z} recovered, sequence and rejections", al == ex["acc"] and bool(errs) and max(errs) <= T.BAR_PLANT and rej == ex["rej"],
                    f"accepted {al} (expected {ex['acc']}), max error {max(errs) if errs else float('nan'):.2e} (bar {T.BAR_PLANT:g}), rejected {rej} (expected {ex['rej']})"))
        br = tr.get("bracket")
        out.append((f"F2 {z} bracket", br == ex["bracket"], f"bracket {br} (expected {ex['bracket']})"))
    bad = window_violations(tr)
    out.append((f"F3 {z} window rule holds on every accepted step", not bad, "; ".join(bad) if bad else f"{max(len([s for s in acc if not s.get('refine')]) - 1, 0)} accepted steps"))
    reached_ok = tr["reached"] is not None and (tr["reached"] <= p["A_END"] + 1e-9 if dirn < 0 else tr["reached"] >= p["A_END"] - 1e-9)
    out.append((f"F4 {z} reaches {p['A_END']} ({tr['dir']})", tr["lost_at"] is None and tr["given_up_at"] is None and reached_ok,
                f"reached {tr['reached']}" + (f"; lost at {tr['lost_at']}: {tr['reason']}" if tr["lost_at"] else "")))
    pr = [s for s in acc if s.get("start_err") is not None and not s.get("start") and not s.get("refine")]
    if pr:
        worst = max(pr, key=lambda s: s["start_err"] / s["move"])
        out.append((f"P8 {z} predictor starts nearer to the root than the previous root", all(s["start_err"] < s["move"] for s in pr),
                    f"{len(pr)} accepted stars, worst start_err/move {worst['start_err'] / worst['move']:.3f} at {worst['alpha']:.4f}, max start_err {max(s['start_err'] for s in pr):.2e}"))
    gu = tr["given_up_at"]
    out.append((f"F5 {z} no star given up at the limit", gu is None, "no star passed the limit" if gu is None else f"given up at {gu}"))
    out.append((f"F6 {z} star identity at every star", all(s["ident"]["ok"] for s in st), "dac max %.1e, dw max %.1e" % (max(s["ident"]["dac"] for s in st), max(s["ident"]["dw"] for s in st))))
    bw = [x for x in tr["attempts"] if abs(x["wim"] - wim_of(x["ident"]["w"], p["WIN_FRAC"], p["WIN_CAP"], None)) > 1e-12] if all("wim" in x for x in tr["attempts"]) else []
    out.append((f"F8 {z} window guard at every attempt", not bw, f"{len(tr['attempts'])} attempts, " + (f"{len(bw)} differ" if bw else "all equal")))
    if len(tr["attempts"]) > 1:                                  # a start-only run has no compass record to check
        cs = [s for s in tr["attempts"] if s.get("compass", {}).get("n")]
        ca = [s for s in cs if s["ok"]]
        nrej = sum(1 for s in tr["attempts"] if s["status"] == "compass")
        cv = [s for s in cs if s.get("d_compass") is not None]
        c1 = [s for s in cv if s["d_compass"] > p["BAR_C"]]
        out.append((f"C1 {z} compass estimate equals the secant root", not c1 and bool(cv),
                    f"{len(cv)} stars with both, max |z_compass - z_secant| {max((s['d_compass'] for s in cv), default=float('nan')):.2e} (bar {p['BAR_C']:g})"))
        c2 = [s for s in ca if not s["compass"].get("ok")]
        out.append((f"C2 {z} accepted stars passed the verification ring: winding +1 and order-0 shift <= {p['BAR_C']:g}", not c2 and bool(ca),
                    f"{len(c2)} of {len(ca)} accepted stars fail; {nrej} attempts stopped by the verification ring (rejected, step halved)"))
        c3 = [s for s in cs if s["compass"].get("stages") and s["compass"]["stages"][1]["rms"] > BAR_RMS]
        out.append((f"C3 {z} stage-1 phase fit rms <= {math.degrees(BAR_RMS):.2f} deg", not c3 and bool(cs),
                    f"{len(c3)} of {len(cs)} attempts fail; max {math.degrees(max(s['compass']['stages'][1]['rms'] for s in cs if s['compass'].get('stages'))) if cs else float('nan'):.4f} deg"))
    if not tr["plant"]:
        s0 = next((s for s in st if s.get("start")), None)
        if s0 is not None and "d_source" in s0:
            out.append((f"T1' {z} start root equals the source value", s0["d_source"] <= p["BAR_START"], f"|s - source| = {s0['d_source']:.2e} (bar {p['BAR_START']:g})"))
        for s in acc:
            if "variants" not in s:
                continue
            vb = [f"{v['name']} |D| {v['absD']:.1e} last {v['last']:.1e}" for v in s["variants"] if not (v["absD"] <= T.BAR_D and v["last"] <= T.BAR_STEP)]
            lv = T.live_variants(s)
            out.append((f"F7 {z} {s['alpha']:.4f} variants", s["spread"] <= T.BAR_SPREAD and not vb and not lv,
                        f"spread {s['spread']:.2e} (bar {T.BAR_SPREAD:g}), {len(vb)} variant roots miss the root bars, liveness failures {lv}, class {s['class']}, sign resolved {s['resolved']}"))
    return out


def cmd_report(a):
    allc, lines = [], []

    def out(*x):
        s = " ".join(str(y) for y in x)
        lines.append(s)
        say(s)
    trs = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        trs.append(tr)
        out(f"== {tr['zero']} {tr['dir']} (plant {tr['plant']}, mutate {tr['mutate']}), l = {tr['l']}")
        out(f"{'alpha_0':>8} {'Re s':>16} {'Im s':>17} {'|D|':>8} {'move':>9} {'ratio':>6} {'evals':>5} {'reason':>9} {'class':>13} {'spread':>9}")
        for x in tr["attempts"]:
            s = next((q for q in tr["stars"] if q["alpha"] == x["alpha"] and q.get("ok")), None) if x["ok"] else None
            out(f"{x['alpha']:8.4f} {x['s'][0]:+16.9e} {x['s'][1]:+17.12f} {x['absD']:8.1e} {x.get('move', 0.0):9.2e} {x.get('ratio', float('nan')):6.1f} {x['nD']:5d} {x['reason']:>9} "
                f"{(s['class'] if s else '-'):>13} {('%9.2e' % s['spread']) if s and s.get('spread') is not None else '        -'}")
        out(f"lost at {tr['lost_at']}; given up at {tr['given_up_at']} ({tr['reason']}); bracket (alpha_lo, alpha_hi, growing side) {tr.get('bracket')}")
        dg = [x for x in tr["attempts"] if len(x.get("compass", {}).get("stages") or []) > 1]
        if dg:
            out("stage-1 diagnosis (not a check): stage-0 error |z0 - root| against the stage-1 ring radius, and the stage-1 phase rms")
            for x in dg:
                st = x["compass"]["stages"]
                e0 = abs(complex(*st[0]["z"]) - complex(*x["s"]))
                out(f"  {x['alpha']:8.4f}  |z0 - root| {e0:.2e}  stage-1 r {st[1]['r']:.1e}  ratio {e0 / st[1]['r']:5.2f}  rms1 {math.degrees(st[1]['rms']):.4f} deg")
        allc += checks_track(tr)
    if a.boxes:
        recs = [json.load(open(f)) for f in a.boxes.split(",")]
        for r in sorted(recs, key=lambda r: (r["alpha"], r["side"], bool(r["plant"]))):
            out(f"box {r['alpha']:.4f} side {r['side']}{' planted' if r['plant'] else ''}: count {r['count']:+.9f} expect {r['expect']}  {r['n']} samples  max step {r['max_step']:.3f}  min |D| {r['dmin']:.2e}  ({r['seconds']:.0f} s)")
        allc += checks_boxes(recs, trs)
    for name, ok, msg in allc:
        out(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in allc)
    out(f"{len(allc) - bad} of {len(allc)} checks pass")
    if a.out:
        open(a.out, "w").write("\n".join(lines) + "\n")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    t.add_argument("--zero", choices=list(ZEROS), default="c03")
    t.add_argument("--plant", choices=list(F.PLANTS))
    t.add_argument("--dir", choices=["down", "up"], required=True)
    t.add_argument("--start-alpha", type=float, default=1.30)
    t.add_argument("--end", type=float, required=True)
    t.add_argument("--start-json")
    t.add_argument("--out")
    t.add_argument("--mutate")
    t.add_argument("--variants", choices=["v8", "none"], default="v8")
    t.add_argument("--limit", type=float, default=F.LIMIT)
    t.add_argument("--hmax", type=float, default=HMAX)
    t.add_argument("--hmin", type=float, default=HMIN)
    t.add_argument("--h0", type=float, default=H0)
    t.add_argument("--ref0", type=float, required=True)
    t.add_argument("--r1-first", type=float, required=True)
    t.add_argument("--win-frac", type=float, default=WIN_FRAC)
    t.add_argument("--win-cap", type=float, default=0.5)
    t.add_argument("--refine", action="store_true")
    s = sub.add_parser("synth")
    s.add_argument("--mutate")
    s.add_argument("--trials", type=int, default=12)
    s.add_argument("--out")
    r = sub.add_parser("report")
    r.add_argument("--tracks", required=True)
    r.add_argument("--boxes")
    r.add_argument("--out")
    b = sub.add_parser("box")
    b.add_argument("--from-track", required=True)
    b.add_argument("--alpha", type=float, required=True)
    b.add_argument("--side", choices=["R", "L"], required=True)
    b.add_argument("--half", type=float, default=BOX_HALF)
    b.add_argument("--plant", action="store_true")
    b.add_argument("--mutate")
    b.add_argument("--out")
    sb = sub.add_parser("synthbox")
    sb.add_argument("--mutate")
    sb.add_argument("--trials", type=int, default=8)
    sb.add_argument("--exp-lo", type=float, default=-9.0)          # decimal exponents of the planted zero's distance from the box edge Re s = 0
    sb.add_argument("--exp-hi", type=float, default=-6.5)
    sb.add_argument("--out")
    a = ap.parse_args()
    if a.cmd in ("track", "box") and os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(R518, "stars518", "snap")):
        ap.error(f"CP_SNAP must be {R518}/stars518/snap; it is {CP.SNAP}")
    return {"track": cmd_track, "synth": cmd_synth, "synthbox": cmd_synthbox, "box": cmd_box, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
