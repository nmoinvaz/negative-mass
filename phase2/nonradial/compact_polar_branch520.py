#!/usr/bin/env python
"""#520: continue #517's growing l = 2 zero s1 of the compact phantom star's polar determinant below alpha_0 = 1.0175, where s1 nears the branch point
s = i (1 - w) of k- = sqrt(1 + (s + i w)^2) and winding2's / polar_solver's scalar start radius 40 / Re k- blows up.  Imports compact_polar_restart517.py
(and through it #512's, #505's, #502's and compact_polar.py) unchanged.

    python compact_polar_branch520.py time  [--out=runs/time520.json]      step 1: one D at the guesses of 1.0200 .. 1.0125, pieces timed
    python compact_polar_branch520.py raytime [--out=runs/raytime520.json] step 1: the same with the ray D, also at 1.03, 1.0100, 1.0095759485
    python compact_polar_branch520.py sim     [--out=...]                  the declared sequence of the planted zero P12 (arithmetic only)
    python compact_polar_branch520.py track   [--plant=P12] [--method=ray|old] [--anchor=A] [--end=E] [--variants=none|vN|all] [--mutate=M] [--out=...]
                                                                           step 2/3: the continuation (planted P12 first, then the real zero)
    python compact_polar_branch520.py report  --track=runs/....json        the checks F1 .. F8' (and T1') of a track file
    python compact_polar_branch520.py kmin    --track=...                  K1: k- on the physical branch and Re(k e^{-i theta}) at every accepted star
    python compact_polar_branch520.py xstars  --track=...                  the stars X1 runs at (first past 1 - w, a later one, the end state)
    python compact_polar_branch520.py xcheck  --track520=... --stars=...   X1: the old theta = 0 D vanishes at the ray root (secant from the root, |D_0| ratio)
    python compact_polar_branch520.py nparith                              step 4: control NPA, arithmetic on #517's roots (quadratic vs cubic predictor)
    python compact_polar_branch520.py nprepeat                             step 4: the four NP-scan stars with the old D and the cubic predictor
    python compact_polar_branch520.py npb     --track=...                  step 4, arm B: the chain's roots at the four NP stars equal #517's
    python compact_polar_branch520.py boxes / boxcheck                     step 3: box counts on the physical sheet (winding2 with the ray D) and their checks

Env: CP_SNAP = $R520/stars520/snap (own stars; #517's are copied there), R520 = the raw folder (R517 of the imported module is set to it).
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

R520 = os.environ.get("R520", os.path.expanduser("~/Source/negative-mass-raw/I520-rpi5"))
os.environ["R517"] = R520
os.environ.setdefault("CP_SNAP", os.path.join(R520, "stars520", "snap"))

sys_argv, sys.argv = sys.argv, sys.argv[:1]
import compact_polar_restart517 as R                # noqa: E402
sys.argv = sys_argv

D, O, F, T, CP, say = R.D, R.O, R.F, R.T, R.CP, R.say
from compact_polar_branch520_ray import RayProblem, RayBoxProblem, THETA0, NSC   # noqa: E402,F401

ALPHA_DILUTE, ANCHOR = R.ALPHA_DILUTE, 1.0175


def ray_problem(st, l, theta=THETA0, nsc=NSC, **kw):
    return RayProblem(st, l, theta=theta, nsc=nsc, **kw)


TRACK517 = os.path.join(R520, "runs", "down_s1_I517.json")
LIMIT_TIME = 1800.0                                 # step 1: one D is given up after this many seconds


def accepted517():
    tr = json.load(open(TRACK517))
    return {round(s["alpha"], 4): complex(*s["s"]) for s in tr["stars"] if s.get("ok")}


def guess_of(al, last=(1.0225, 1.02, 1.0175)):
    acc = accepted517()
    return R.predict([(a, acc[a]) for a in last], al)


# ---------------------------------------------------------------------------------------------------------------
# step 1: timing of one D
# ---------------------------------------------------------------------------------------------------------------
def instrument(P):
    """record the plane integrations of P (start, end, chunks, J evaluations, seconds)"""
    calls = []
    orig = P._integrate_plane

    def wrapped(Y, ra, rb, s, nchunks=None, Jfun=None):
        nj = [0]
        jf = P.J if Jfun is None else Jfun

        def cj(r, s_):
            nj[0] += 1
            return jf(r, s_)
        t = time.perf_counter()
        out = orig(Y, ra, rb, s, nchunks=nchunks, Jfun=cj)
        n = nchunks if nchunks is not None else int(max(20, abs(rb - ra) * max(1.0, abs(s)) / 2.0))
        calls.append(dict(ra=float(ra), rb=float(rb), nchunks=int(n), nJ=int(nj[0]), sec=time.perf_counter() - t))
        return out
    P._integrate_plane = wrapped
    return calls


def time_one(al, s, kind, limit):
    F.ensure_star(al)
    spec = F.spec_of(al, None)
    st, ac = CP.make_star(spec, 1e-10)
    P = CP.problem(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
    w = float(st.w)
    kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
    calls = instrument(P)
    rec = dict(alpha=al, kind=kind, s=[s.real, s.imag], w=w, one_minus_w=1 - w, r_m=float(P.rm), R_star=float(st.R),
               kplus=[kp.real, kp.imag], kminus=[km.real, km.imag], rs_minus_rm_predicted=40.0 / min(kp.real, km.real), limit=limit)
    t = time.perf_counter()
    out, done = F.limited(lambda: complex(P.D(s)), limit)
    rec["sec_D"] = time.perf_counter() - t
    rec["done"] = bool(done)
    rec["D"] = [out.real, out.imag] if done and out is not None else None
    rec["planes"] = calls
    if done:
        t = time.perf_counter()
        P.zerilli_q(s)
        rec["sec_zerilli"] = time.perf_counter() - t
    return rec


def cmd_time(a):
    plan = [(1.02, "accepted root"), (1.0175, "accepted root"), (1.015, "guess"), (1.0125, "guess")]
    acc = accepted517()
    res = []
    for al, kind in plan:
        s = acc[al] if kind == "accepted root" else guess_of(al)
        rec = time_one(al, s, kind, LIMIT_TIME)
        res.append(rec)
        names = ["regular", "scalar"]
        say(f"alpha_0 = {al:.4f} ({kind}) s = {s.real:+.6e} {s.imag:+.8f}i  Im s / (1-w) = {s.imag / rec['one_minus_w']:.4f}  Re k- {rec['kminus'][0]:.3e}  Re k+ {rec['kplus'][0]:.3e}  "
            f"R_s - r_m = {rec['rs_minus_rm_predicted']:.1f}  r_m {rec['r_m']:.2f}")
        for nm, c in zip(names, rec["planes"]):
            say(f"    {nm:8s} {c['ra']:.2f} -> {c['rb']:.2f}  chunks {c['nchunks']}  J evals {c['nJ']}  {c['sec']:.2f} s")
        say(f"    D {'done' if rec['done'] else 'NOT DONE at the limit'}: {rec['sec_D']:.2f} s" + (f"  (zerilli_q alone {rec['sec_zerilli']:.2f} s)" if rec["done"] else ""))
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)
    return 0


def cmd_raytime(a):
    """one ray D per point: wall time, ray lengths and chunk counts (P.last), and the old D's time where it is cheap (Re k- >= 0.3)"""
    acc = accepted517()
    plan = [(1.03, "accepted root"), (1.0175, "accepted root"), (1.015, "guess"), (1.0125, "guess"), (1.01, "guess"), (R.ALPHA_DILUTE, "guess")]
    res = []
    for al, kind in plan:
        s = acc[round(al, 4)] if kind == "accepted root" else guess_of(al)
        F.ensure_star(al)
        st, ac = CP.make_star(F.spec_of(al, None), 1e-10)
        P = ray_problem(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
        w = float(st.w)
        kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
        t = time.perf_counter()
        d = complex(P.D(s))
        sec = time.perf_counter() - t
        rec = dict(alpha=al, kind=kind, s=[s.real, s.imag], w=w, one_minus_w=1 - w, im_over=s.imag / (1 - w), kminus=[km.real, km.imag], kplus=[kp.real, kp.imag],
                   sec_D_ray=sec, D_ray=[d.real, d.imag], scalar=P.last["scalar"], zerilli=P.last["zerilli"], theta=P.theta, nsc=P.nsc,
                   old_start_radius=40.0 / min(kp.real, km.real))
        if km.real >= 0.3 and kp.real >= 0.3:
            Po = CP.problem(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
            t = time.perf_counter()
            Po.D(s)
            rec["sec_D_old"] = time.perf_counter() - t
        res.append(rec)
        sc = rec["scalar"]
        say(f"alpha_0 = {al:.10g} ({kind}) s = {s.real:+.6e} {s.imag:+.8f}i  Im s / (1-w) = {rec['im_over']:.4f}  Re k- {km.real:.3e}  old start radius {rec['old_start_radius']:.1f}  "
            f"ray: scalar T {sc['T']:.1f} (rate {sc['rate']:.3f}, {sc['chunks']} chunks), zerilli T {rec['zerilli']['T']:.1f}  D_ray {sec:.2f} s" +
            (f"  (old D {rec['sec_D_old']:.2f} s)" if "sec_D_old" in rec else ""))
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)
    return 0


# ---------------------------------------------------------------------------------------------------------------
# step 2: the method switch (ray D or the old D), the window rule, the variants, the cubic predictor, the planted zero P12
# ---------------------------------------------------------------------------------------------------------------
STATE = dict(method="ray", mutate=None)             # method: "ray" (RayProblem) or "old" (polar_solver.PolarProblem); mutate: the run's --mutate
_problem_old = CP.problem


def problem(st, l, **kw):
    """CP.problem with the method switch.  theta, nsc, zscale, wrongpair (kwargs of the variants) are the ray's; the old method ignores them.
    Mutations: ray_short (nsc = 0.5: the start radius is too short), ray_wrongpair (nsc = 4 and the two growing scalar eigenvalues).  The inward integration
    converges to the dominant decaying plane, so both change D only where Re k- is small (past the branch point); at 1.0175 and 1.0150 they are no-ops."""
    theta, nsc, zscale = kw.pop("theta", THETA0), kw.pop("nsc", NSC), kw.pop("zscale", 1.0)
    wrong = bool(kw.pop("wrongpair", False))
    if STATE["method"] == "old":
        return _problem_old(st, l, **kw)
    if STATE["mutate"] == "ray_short":
        nsc = 0.5
    if STATE["mutate"] == "ray_wrongpair":
        wrong, nsc = True, 4.0
    return RayProblem(st, l, theta=theta, nsc=nsc, zscale=zscale, wrongpair=wrong, **kw)


CP.problem = problem

WIN_IM520 = 0.5                                     # window guard on |Im s| at every star (#505's min(0.5, 0.88 (1 - w)) cuts the root off at 1.0125)
_wim_old = O.wim_of


def wim_of(w, mutate):
    return _wim_old(w, None) if mutate == "wim_old" else WIN_IM520


O.wim_of = wim_of
O.HMIN = 0.000625                                   # the smallest step (R.simulate, R.cmd_track and O.window_violations read it)
O.BAR_START = 1e-8                                  # T1': the anchor re-solved with the ray D against #517's root (old D); X1's bar
BAR_X1, BAR_NPR = 1e-8, 1e-8
H0, HMAX = 0.0025, 0.0025


def p12(a):
    """planted zero near the branch point: u = 1.0175 - a; Re p = 2.0e-4 + 2.8e-3 u - 0.1 u^2, Im p = 0.2000 + 12.43 u + 520 u^2 + 14576 u^3 + 187073 u^4 (the quartic
    fit of #517's roots at 1.025 .. 1.0175 with the Im offset 0.0537 below s1); p crosses Im = 1 - w (0.3108) near 1.0113 and ends at Im 0.34"""
    u = 1.0175 - a
    return complex(2.0e-4 + 2.8e-3 * u - 0.1 * u * u, 0.2000 + 12.43 * u + 520.0 * u ** 2 + 14576.0 * u ** 3 + 187073.0 * u ** 4)


O.PLANTS.update(P12=p12)
R.DECLARED["P12"] = dict(acc=[1.0175, 1.015, 1.0125, 1.0112, 1.01, ALPHA_DILUTE], rej=[(1.0125, 1.01, "jump")], bracket=None)


def lagrange(pts, al):
    val = 0j
    for i, (xi, yi) in enumerate(pts):
        w = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (al - xj) / (xi - xj)
        val += yi * w
    return val


def predict4(hist, al, mutate=None):
    """Lagrange polynomial through the last four (alpha, s) of hist, evaluated at al.  predict_sign reflects the change about the last root"""
    pts = hist[-4:]
    val = lagrange(pts, al)
    return 2 * pts[-1][1] - val if mutate == "predict_sign" else val


# variants: #6's five, the Zerilli ray length x2/x4/x8 (zscale), the ray angle 0.3 and 0.9, the scalar ray length 60 decay lengths
VAR520 = ([("v:" + k, dict(v=v)) for k, v in CP.VARIANTS.items()] + [(f"zscale x{z:g}", dict(v=dict(zscale=z))) for z in (2.0, 4.0, 8.0)]
          + [("theta 0.3", dict(v=dict(theta=0.3))), ("theta 0.9", dict(v=dict(theta=0.9))), ("nsc 60", dict(v=dict(nsc=60.0)))])
_live502 = T.live_variants


def run_variants(spec, l, s_base, mutate):
    out = []
    for name, kw in VAR520:
        if mutate == "variant_noop":
            kw = {}
        t = time.time()
        P, st, v = T.new_problem(spec, l, **kw)
        z, r, last, n = T.find_root(P, s_base)
        sc, zl = getattr(P, "last", {}).get("scalar", {}), getattr(P, "last", {}).get("zerilli", {})
        out.append(dict(name=name, s=[z.real, z.imag], absD=r, last=last, nD=n, r_m=float(P.rm), R=float(st.R), rtol=v["rtol"], phi_cut=v["phi_cut"], r0=float(P.r0),
                        theta=getattr(P, "theta", None), nsc=getattr(P, "nsc", None), zscale=getattr(P, "zscale", None), Ts=sc.get("T"), Tz=zl.get("T"), sec=time.time() - t))
        say(f"    {name:16s}: s = {z.real:+.10e} {z.imag:+.12e}i  |D| {r:.1e}  last {last:.1e}  r_m {P.rm:.2f} R {st.R:.1f} r0 {P.r0:g}  Ts {sc.get('T', float('nan')):.1f} "
            f"Tz {zl.get('T', float('nan')):.1f}  ({time.time() - t:.0f} s)")
    return out


def live_variants(st):
    """#6's four liveness checks, and each ray variant changed its own parameter against the base: the attribute, and the ray length it sets"""
    bad = _live502(st)
    vs = {v["name"]: v for v in st["variants"]}
    base = vs["v:base"]
    if base.get("theta") is None:
        return bad + ["no ray record"]
    for nm, z in (("zscale x2", 2.0), ("zscale x4", 4.0), ("zscale x8", 8.0)):
        v = vs[nm]
        if not (abs(v["zscale"] - z) < 1e-12 and abs(v["Tz"] / base["Tz"] / z - 1) < 1e-3):
            bad.append(f"{nm}: zscale {v['zscale']}, Tz ratio {v['Tz'] / base['Tz']:.4f}")
    v = vs["theta 0.3"], vs["theta 0.9"]
    if not (abs(v[0]["theta"] - 0.3) < 1e-12 and abs(v[1]["theta"] - 0.9) < 1e-12 and abs(v[0]["Ts"] / base["Ts"] - 1) > 1e-3 and abs(v[1]["Ts"] / base["Ts"] - 1) > 1e-3):
        bad.append("theta: unchanged")
    v = vs["nsc 60"]
    if not (abs(v["nsc"] - 60.0) < 1e-12 and abs(v["Ts"] / base["Ts"] / 1.5 - 1) < 1e-3):
        bad.append(f"nsc 60: nsc {v['nsc']}, Ts ratio {v['Ts'] / base['Ts']:.4f}")
    return bad


T.run_variants, T.live_variants = run_variants, live_variants


# ---------------------------------------------------------------------------------------------------------------
# the track: #517's cmd_track with the cubic predictor, steps of 0.0025, the anchor 1.0175 (or --anchor) and the ray D (or --method=old)
# ---------------------------------------------------------------------------------------------------------------
def stars517():
    return {round(s["alpha"], 4): s for s in json.load(open(TRACK517))["stars"] if s.get("ok")}


def hist517(anchor, k=4):
    """the k accepted roots of #517 at alpha_0 >= anchor nearest to it, oldest first (the anchor last)"""
    acc = accepted517()
    near = sorted(x for x in acc if x >= anchor - 1e-9)[:k]
    assert abs(near[0] - anchor) < 1e-9 and len(near) == k, near
    return [(x, acc[x]) for x in reversed(near)]


def cmd_sim(a):
    ref0 = a.ref0 or abs(p12(ANCHOR) - p12(1.02))
    ex = R.simulate(p12, ANCHOR, a.end, -1, ref0, a.h0, a.hmax)
    say(json.dumps(ex))
    return 0


def cmd_track(a):
    l, plant, limit, anchor = a.l, O.PLANTS[a.plant] if a.plant else None, a.limit, a.anchor
    STATE["method"], STATE["mutate"] = a.method, a.mutate
    h0, hmax = a.h0, a.hmax
    if plant:
        assert abs(anchor - ANCHOR) < 1e-12, "the planted zero P12 is anchored at 1.0175"
        hist = [(x, plant(x)) for x in (1.025, 1.0225, 1.02, ANCHOR)]
        s_start, ref0 = plant(ANCHOR) + T.PLANT_OFFSET, a.ref0 or abs(plant(ANCHOR) - plant(1.02))
    else:
        hist = hist517(anchor)
        s_start = hist[-1][1]
        ref0 = max(abs(hist[-1][1] - hist[-2][1]), O.REF_FLOOR)
    res = dict(zero=a.plant or "s1", l=l, plant=a.plant, mutate=a.mutate, dir="down", stars=[], attempts=[], lost_at=None, given_up_at=None, reason=None,
               start=[s_start.real, s_start.imag], start_source=TRACK517,
               params=dict(STEP0=O.STEP0, HMIN=O.HMIN, HMAX=hmax, H0=h0, RATIO=O.RATIO, REF_FLOOR=O.REF_FLOOR, LIMIT=limit, WIN_RE=F.WIN_RE, WIN_IM=WIN_IM520, ref0=ref0,
                           A_START=anchor, A_END=a.end, TAIL=a.tail, REFINE=False, PRED="cubic through the last four roots", METHOD=a.method, THETA=THETA0, NSC=NSC,
                           SCAN=dict(H0=R.SCAN_H0, M0=R.SCAN_M0, M=R.SCAN_M, ROUNDS=R.SCAN_ROUNDS, BAR_SCAN=R.BAR_SCAN, BAR_FIT=R.BAR_FIT)))

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    def fail(al, rec, why):
        say(f"  GIVEN UP/LOST at alpha_0 = {al:.4f}: {why}; last s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last step {rec['last']:.1e}")

    t = time.time()
    rec, P = R.attempt(l, anchor, s_start, plant, a.mutate, limit, True, scan=bool(plant))          # the real anchor is re-solved from #517's stored root (T1')
    rec["jump"], rec["h"], rec["hnom"], rec["reason"], rec["start"] = float(abs(complex(*rec["s"]) - s_start)), 0.0, 0.0, "start", True
    rec["a_from"] = anchor
    if not plant:
        rec["d_source"] = float(abs(complex(*rec["s"]) - (s_start + (3e-8 if a.mutate == "start_offset" else 0.0))))
    ok0 = rec["bars"] and rec["jump"] <= T.BAR_JUMP
    res["attempts"].append(dict(rec, ok=ok0))
    say(f"alpha_0 = {anchor:.4f} (start): s = {rec['s'][0]:+.10e} {rec['s'][1]:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  "
        f"ident {'ok' if rec['ident']['ok'] else 'FAIL'}  wim {rec['wim']:.4f}  ({time.time() - t:.0f} s)" + ("" if plant else f"  |s - s_517| = {rec['d_source']:.2e} (bar {O.BAR_START:g})"))
    if not ok0:
        res["lost_at" if rec["status"] != "timeout" else "given_up_at"] = anchor
        res["reason"] = rec["status"] if rec["status"] != "converged" else "start root misses the bars"
        fail(anchor, rec, res["reason"])
        res["stars"].append(dict(rec, ok=False, **{"class": "lost"}))
        return O.finish(a, res, save)
    rec["ok"], rec["prev"] = True, rec["s"]
    rec["class"] = "growing" if complex(*rec["s"]).real > 0 else "decaying"
    res["stars"].append(rec)
    save()
    hist[-1] = (anchor, complex(*rec["s"]))
    s_prev, al_prev, h, prev_move, tail_left, cls_prev = complex(*rec["s"]), anchor, h0, None, None, rec["class"]
    while (al_prev - a.end) * -1 < -1e-9:
        al = D.target_of(al_prev, h, -1, a.end)
        ref = ref0 if prev_move is None else max(prev_move, O.REF_FLOOR)
        t = time.time()
        s_guess = predict4(hist, al, a.mutate)
        rec, P = R.attempt(l, al, s_guess, plant, a.mutate, limit, False)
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
        say(f"alpha_0 = {al:.10g} (from {al_prev:.4f}, h {rec['h']:.4f}, nominal {h:.4f}): s = {z.real:+.10e} {z.imag:+.12e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  "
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
        h = min(2 * h, hmax)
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
# checks: #517's, with F8 replaced by F8' (the constant window guard)
# ---------------------------------------------------------------------------------------------------------------
_checks_517 = R.checks_track


def checks_track(tr):
    out = [c for c in _checks_517(tr) if not c[0].startswith("F8 ")]
    z = tr["zero"]
    bw = [x for x in tr["attempts"] if abs(x["wim"] - WIN_IM520) > 1e-12]
    out.append((f"F8' {z} window guard |Im s| <= {WIN_IM520} at every attempt", not bw,
                f"{len(tr['attempts'])} attempts, " + (f"{len(bw)} differ, first at {bw[0]['alpha']:.4f}: {bw[0]['wim']:.4f}" if bw else "all equal")))
    return out


O.checks_track = checks_track


def reading(tr):
    """the table of the track: Im s1 against 1 - w, Re s1, the ray lengths of the star's last D are not stored"""
    say(f"== {tr['zero']}: alpha_0, w, 1 - w, s, Im s / (1 - w), class")
    for s in tr["stars"]:
        if not s.get("ok"):
            continue
        w = s["ident"]["w"]
        say(f"  {s['alpha']:.10g}  w {w:.6f}  1-w {1 - w:.6f}  s = {s['s'][0]:+.6e} {s['s'][1]:+.9f}i  Im/(1-w) {s['s'][1] / (1 - w):.4f}  {'above' if s['s'][1] > 1 - w else 'below'} the branch point  {s.get('class')}")


def cmd_report(a):
    for f in a.tracks.split(","):
        reading(json.load(open(f)))
    return O.cmd_report(a)


# ---------------------------------------------------------------------------------------------------------------
# X1 (the coordinator's check of 2026-12-02): the old D (theta = 0, the physical sheet by construction) vanishes at the ray root
# ---------------------------------------------------------------------------------------------------------------
D0_REF = 1e-3                                       # the reference point s0 + D0_REF of |D_0|
BAR_D0 = 1e-2                                       # |D_0(s0)| <= BAR_D0 |D_0(s0 + D0_REF)|


def find_logged(P, s0, nmax=40):
    """#366's secant (T.find_root) that also returns |D(s0)|, the first evaluation"""
    W = T.Logged(P, None)
    try:
        z, r = T.Z.secant(W, s0, nmax=nmax)
    except (ArithmeticError, ValueError, RuntimeError) as e:
        say(f"    secant raised {type(e).__name__}: {e}")
        return complex("nan+nanj"), float("inf"), float("inf"), len(W.log), (abs(W.log[0][1]) if W.log else float("nan"))
    last = abs(W.log[-1][0] - W.log[-2][0]) if len(W.log) > 1 else float("inf")
    return z, float(r), float(last), len(W.log), float(abs(W.log[0][1]))


def cmd_xcheck(a):
    """X1: at each star the secant with the old D (theta = 0) and with the ray D, both from the stored root, agree within BAR_X1, and the old D vanishes at the ray root:
    |D_0(s0)| <= BAR_D0 |D_0(s0 + 1e-3)| and the D_0 secant from s0 converges to within BAR_X1 of s0 (|D_0|, last step within T.BAR_D, T.BAR_STEP).
    Roots: #517's (alpha_0 in 1.0175 .. 1.0575) or --track520's.  --read re-reads the records (x1_shift moves the ray root by 3e-8, x1_ref reads |D_0| at the reference point as
    |D_0(s0)|: the liveness of the two); a run takes ray_short or ray_wrongpair for the ray D"""
    out = []
    if a.read:
        recs = json.load(open(a.read))
    else:
        STATE["method"], STATE["mutate"] = "ray", a.mutate
        roots = dict(accepted517())
        if a.track520:
            roots.update({round(s["alpha"], 4): complex(*s["s"]) for s in json.load(open(a.track520))["stars"] if s.get("ok")})
        recs = []
        for al in (float(x) for x in a.stars.split(",")):
            s0 = roots[round(al, 4)]
            F.ensure_star(al)
            st, ac = CP.make_star(F.spec_of(al, None), 1e-10)
            F.WIN_IM = WIN_IM520
            rec = dict(alpha=al, s0=[s0.real, s0.imag], w=float(st.w))
            for name in ("ray", "old"):
                P = problem(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT) if name == "ray" else _problem_old(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
                t = time.time()

                def one():
                    ref = abs(P.D(s0 + D0_REF)) if name == "old" else None
                    return find_logged(P, s0), ref
                val, done = F.limited(one, a.limit)
                if not done:
                    rec[name] = dict(done=False, sec=time.time() - t)
                    continue
                (z, r, last, n, d0), ref = val
                rec[name] = dict(done=True, s=[z.real, z.imag], absD=r, last=last, nD=n, absD_s0=d0, absD_ref=ref, sec=time.time() - t)
                if name == "ray":
                    rec[name].update(scalar=P.last.get("scalar"), zerilli=P.last.get("zerilli"))
            recs.append(rec)
            say(f"alpha_0 = {al:.4f}: s0 {s0.real:+.10e} {s0.imag:+.12e}i  " + "  ".join(
                f"{n} {'%+.12e %+.12ei' % tuple(rec[n]['s']) if rec[n].get('done') else 'NOT DONE'} ({rec[n]['sec']:.0f} s)" for n in ("ray", "old")))
            if rec["old"].get("done"):
                say(f"    old D: |D_0(s0)| {rec['old']['absD_s0']:.3e}, |D_0(s0 + {D0_REF:g})| {rec['old']['absD_ref']:.3e}, secant {rec['old']['nD']} evaluations")
            if a.out:
                json.dump(recs, open(a.out, "w"), indent=1)
    for rec in recs:
        if not (rec["old"].get("done") and rec["ray"].get("done")):
            out.append((f"X1 {rec['alpha']:.4f}", False, "a root did not finish"))
            continue
        zo, zr = complex(*rec["old"]["s"]), complex(*rec["ray"]["s"]) + (3e-8 if a.mutate == "x1_shift" else 0.0)
        s0 = complex(*rec["s0"])
        d0 = rec["old"]["absD_ref"] if a.mutate == "x1_ref" else rec["old"]["absD_s0"]
        ratio = d0 / rec["old"]["absD_ref"]
        ok = (abs(zo - zr) <= BAR_X1 and rec["old"]["absD"] <= T.BAR_D and rec["ray"]["absD"] <= T.BAR_D and rec["old"]["last"] <= T.BAR_STEP and rec["ray"]["last"] <= T.BAR_STEP
              and ratio <= BAR_D0 and abs(zo - s0) <= BAR_X1)
        out.append((f"X1 {rec['alpha']:.4f}", ok, f"|ray - old| {abs(zo - zr):.2e} (bar {BAR_X1:g}); |old - s0| {abs(zo - s0):.2e}; |D_0(s0)|/|D_0(s0 + {D0_REF:g})| {ratio:.1e} (bar {BAR_D0:g}); "
                    f"|D| ray {rec['ray']['absD']:.1e} old {rec['old']['absD']:.1e}; last step ray {rec['ray']['last']:.1e} old {rec['old']['last']:.1e}"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} X1 checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


def kvals(s, w, theta=THETA0):
    """k+ = sqrt(1 + (s - i w)^2), k- = sqrt(1 + (s + i w)^2) on the principal branch (Re k > 0: the physical sheet for Re s > 0) and Re(k e^{-i theta})"""
    kp, km = np.sqrt(1 + (s - 1j * w) ** 2), np.sqrt(1 + (s + 1j * w) ** 2)
    e = np.exp(-1j * theta)
    return kp, km, (kp * e).real, (km * e).real


def cmd_kmin(a):
    """K1: for every accepted root of the track(s): k+, k- on the physical branch, Re(k+- e^{-i theta}), and the ray lengths (T_s, rate, T_z) the ray D uses there.
    The check K1: Re k- > 0, Re(k+ e^{-i theta}) > 0 and Re(k- e^{-i theta}) > 0 at every accepted root (the exterior solution the ray follows is the physical decaying one and decays
    along the ray); the mutation k_sign reads theta as -theta (fires where Im k- >> Re k-, i.e. past the branch point)"""
    out, rows = [], []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        for st in tr["stars"]:
            if not st.get("ok") or st.get("start") and a.skip_start:
                continue
            z, w = complex(*st["s"]), st["ident"]["w"]
            kp, km, rp, rm_ = kvals(z, w, -THETA0 if a.mutate == "k_sign" else THETA0)
            row = dict(alpha=st["alpha"], w=w, s=[z.real, z.imag], im_over=z.imag / (1 - w), kp=[kp.real, kp.imag], km=[km.real, km.imag], re_kp_e=float(rp), re_km_e=float(rm_))
            if not a.no_ray:
                STATE["method"] = "ray"
                F.ensure_star(st["alpha"])
                stz, ac = CP.make_star(F.spec_of(st["alpha"], None), 1e-10)
                P = problem(stz, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
                P.scalar_plane(z)
                P.zerilli_q(z)
                row.update(Ts=P.last["scalar"]["T"], rate=P.last["scalar"]["rate"], gap=P.last["scalar"]["gap"], chunks=P.last["scalar"]["chunks"], Tz=P.last["zerilli"]["T"])
            rows.append(row)
            ok = km.real > 0 and rp > 0 and rm_ > 0
            say(f"alpha_0 = {st['alpha']:.10g}  Im s/(1-w) {row['im_over']:.4f}  k- = {km.real:+.4e} {km.imag:+.6f}i  k+ = {kp.real:+.6f} {kp.imag:+.3e}i  Re(k- e^-i th) {rm_:+.5f}  Re(k+ e^-i th) {rp:+.5f}"
                + (f"  T_s {row['Ts']:.1f} rate {row['rate']:.5f} T_z {row['Tz']:.1f}" if not a.no_ray else "") + f"  {'ok' if ok else 'FAIL'}")
            out.append((f"K1 {st['alpha']:.10g}", ok, f"Re k- {km.real:.3e}, Re(k+ e^-i th) {rp:.4f}, Re(k- e^-i th) {rm_:.4f}"))
    if a.out:
        json.dump(rows, open(a.out, "w"), indent=1)
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} K1 checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad or not out else 0


def cmd_xstars(a):
    """the X1 stars of the track, by rule: the first accepted star with Im s1 > 1 - w (first past), the accepted star at index (i_first + i_last) // 2 (a later one), the last accepted
    star (the end state); if none is past, the last accepted star only.  Prints them comma-separated."""
    tr = json.load(open(a.track))
    ok = [s for s in tr["stars"] if s.get("ok")]
    past = [i for i, s in enumerate(ok) if s["s"][1] > 1 - s["ident"]["w"]]
    idx = sorted({past[0], (past[0] + len(ok) - 1) // 2, len(ok) - 1}) if past else [len(ok) - 1]
    print(",".join(f"{ok[i]['alpha']:.10g}" for i in idx))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# step 4: the NP-scan failures of #517 (1.0300, 1.0250, 1.0225, 1.0200) with the cubic predictor
# ---------------------------------------------------------------------------------------------------------------
NP_STARS = (1.03, 1.025, 1.0225, 1.02)


def np_arith(mutate=None):
    """pure arithmetic on #517's accepted roots: at each star with three accepted roots above it, the quadratic guess (control NPA: equals #517's stored guess) and the cubic guess
    from the four nearest accepted roots above, with their errors against the accepted root.  Mutation nparith_shift: the quadratic is evaluated at alpha_0 + 1e-6"""
    st = stars517()
    acc = {x: complex(*s["s"]) for x, s in st.items()}
    rows = []
    for al in sorted(acc, reverse=True):
        above = sorted(x for x in acc if x > al + 1e-9)
        if len(above) < 4 or "guess" not in st[al]:
            continue
        h3 = [(x, acc[x]) for x in reversed(above[:3])]
        h4 = [(x, acc[x]) for x in reversed(above[:4])]
        q, c = R.predict(h3, al + (1e-6 if mutate == "nparith_shift" else 0.0)), lagrange(h4, al)
        rows.append(dict(alpha=al, h=st[al]["h"], stored_guess_diff=float(abs(q - complex(*st[al]["guess"]))), start_err_517=st[al]["start_err"],
                         quad_err=float(abs(acc[al] - q)), cubic_err=float(abs(acc[al] - c))))
    return rows


def cmd_nparith(a):
    rows = np_arith(a.mutate)
    say(f"{'alpha_0':>8} {'h':>7} {'#517 start_err':>15} {'quadratic err':>14} {'cubic err':>11} {'|quad - stored guess|':>22}")
    for r in rows:
        say(f"{r['alpha']:8.4f} {r['h']:7.4f} {r['start_err_517']:15.3e} {r['quad_err']:14.3e} {r['cubic_err']:11.3e} {r['stored_guess_diff']:22.1e}")
    bad = [r for r in rows if r["stored_guess_diff"] > 1e-12 or abs(r["quad_err"] - r["start_err_517"]) > 1e-12]
    ok = bool(rows) and not bad
    say(f"{'PASS' if ok else 'FAIL'}  NPA the recomputed quadratic guess equals #517's stored guess to 1e-12 and its error equals #517's start_err at {len(rows)} stars" + ("" if ok else f"; failing {[r['alpha'] for r in bad]}"))
    if a.out:
        json.dump(rows, open(a.out, "w"), indent=1)
    return 0 if ok else 1


def cmd_nprepeat(a):
    """arm A: at each of NP_STARS the old D, the guess cubic through the four nearest accepted roots of #517 above the star, the scan-and-fit and the secant as in #517; NP-scan and NP-fit
    judged as there; NPR1: the root equals #517's within BAR_NPR"""
    STATE["method"], STATE["mutate"] = "old", a.mutate
    st517 = stars517()
    acc = {x: complex(*s["s"]) for x, s in st517.items()}
    recs = json.load(open(a.read)) if a.read else []
    if not a.read:
        for al in (float(x) for x in a.stars.split(",")):
            above = sorted(x for x in acc if x > al + 1e-9)[:4]
            hist = [(x, acc[x]) for x in reversed(above)]
            g = predict4(hist, al, a.mutate)
            rec, P = R.attempt(2, al, g, None, a.mutate, a.limit, False)
            z = complex(*rec["s"])
            rec.update(guess=[g.real, g.imag], start_err=float(abs(z - g)), hist=[x for x, _ in hist], d517=float(abs(z - acc[round(al, 4)])), start_err_517=st517[round(al, 4)]["start_err"])
            recs.append(rec)
            say(f"alpha_0 = {al:.4f}: s = {z.real:+.10e} {z.imag:+.12e}i  cubic guess error {rec['start_err']:.2e} (#517's quadratic {rec['start_err_517']:.2e})  |s - s_517| {rec['d517']:.2e}  status {rec['status']}")
            if a.out:
                json.dump(recs, open(a.out, "w"), indent=1)
    out = []
    for rec in recs:
        al, z = rec["alpha"], complex(*rec["s"])
        out.append((f"NPR1 {al:.4f} root equals #517's", rec["status"] == "converged" and rec["bars"] and rec["d517"] <= BAR_NPR, f"|s - s_517| {rec['d517']:.2e} (bar {BAR_NPR:g}), status {rec['status']}"))
        sc = rec.get("scan")
        if not sc:
            out.append((f"NP-scan {al:.4f}", False, "no scan record"))
            continue
        e = abs(z - complex(*sc["estimate"]))
        out.append((f"NP-scan {al:.4f} the secant moves the scan's estimate by at most {R.BAR_SCAN:g}", (not sc["edge"]) and e <= R.BAR_SCAN,
                    f"cubic guess error {rec['start_err']:.2e}, |root - estimate| {e:.2e}, grid edge {sc['edge']}, {sc['evals']} scan evaluations"))
        fr = R.fit_ratios(rec)
        out.append((f"NP-fit {al:.4f}", bool(fr) and all(x <= R.BAR_FIT for _, x in fr), f"ratios {[(n, round(x, 4)) for n, x in fr]} (bar {R.BAR_FIT})"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} NP-repeat checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


def cmd_npb(a):
    """arm B reader: in the track json of the old-D chain at steps 0.0025 (`track --method=old --anchor=1.035 --end=1.02`), the root at each of NP_STARS equals #517's within BAR_NPR
    (mutation npb_shift moves the read root by 3e-8).  The NP-scan and NP-fit of the chain are `report`'s"""
    tr = json.load(open(a.track))
    st517 = stars517()
    got = {round(s["alpha"], 4): complex(*s["s"]) for s in tr["stars"] if s.get("ok")}
    out = []
    for al in NP_STARS:
        if round(al, 4) not in got:
            out.append((f"NPB {al:.4f} root equals #517's", False, "star not accepted in the chain"))
            continue
        z = got[round(al, 4)] + (3e-8 if a.mutate == "npb_shift" else 0.0)
        d = abs(z - complex(*st517[round(al, 4)]["s"]))
        out.append((f"NPB {al:.4f} root equals #517's", d <= BAR_NPR, f"|s - s_517| {d:.2e} (bar {BAR_NPR:g})"))
    for n_, ok, d in out:
        say(f"{'PASS' if ok else 'FAIL'}  {n_}: {d}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} NPB checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
# boxes on the physical sheet (Re s > 0): CB at every accepted star after the anchor, W (wide) at the two stars that straddle Im s1 = 1 - w and at the last star
# ---------------------------------------------------------------------------------------------------------------
WIN = "$PY -u $NR/compact_polar_branch520_winding.py"
W_BOX = dict(x0=1e-4, x1=0.05, y0=0.01, y1=0.5)
X0_MIN = 1e-6                                        # smallest left edge of a CB box (a root with Re s below it has left the physical sheet)


def box_cmd(spec, x0, x1, y0, y1, px, py, extra=""):
    return f"{extra}{WIN} 2 {x0:.6e} {x1:.6e} {y1:.6f} --y0={y0:.6f} --star={spec} --plant={px:.6e},{py:.6f} --cachedir=$R520/cache"


def box_jobs(tr, prefix="b_"):
    """[(name, command, kind, expected)]: kind CB (expected count 1 if the star's root has Re s > x0, else 0) or W (expected count >= 1 if the root has Re s > W_BOX x0, else >= 0).
    x0 = max(0.5 min(Re s, Re s_prev), X0_MIN) > 0: the physical sheet, the cut Re s = 0 is never enclosed.  A root that has left (Re s <= x0) is expected to count 0."""
    jobs = []
    tag = prefix + tr["zero"]
    stars = [s for s in tr["stars"] if s.get("ok") and not s.get("start")]
    for st in stars:
        al, spec = st["alpha"], st["spec"]
        x, y = st["s"]
        xp, yp = st["prev"]
        m = max(2 * max(abs(x), abs(xp)), 2e-5)
        h = max(2 * abs(y - yp), 1e-3)
        x0 = max(0.5 * min(x, xp), X0_MIN)
        x1 = max(x, xp, x0) + m
        y0, y1 = min(y, yp) - h, max(y, yp) + h
        jobs.append((f"{tag}_a{al:.4f}_CB", box_cmd(spec, x0, x1, y0, y1, x0 + 0.25 * (x1 - x0), y1 - 0.25 * (y1 - y0)), "CB", 1 if x > x0 else 0))
    ok = [s for s in tr["stars"] if s.get("ok")]
    below = [s for s in ok if s["s"][1] < 1 - s["ident"]["w"]]
    above = [s for s in ok if s["s"][1] >= 1 - s["ident"]["w"]]
    pick = ([below[-1]] if below else []) + ([above[0]] if above else []) + [ok[-1]]
    seen = set()
    for st in pick:
        if st["alpha"] in seen:
            continue
        seen.add(st["alpha"])
        b = W_BOX
        jobs.append((f"{tag}_a{st['alpha']:.4f}_W", box_cmd(st["spec"], b["x0"], b["x1"], b["y0"], b["y1"], b["x0"] + 0.37 * (b["x1"] - b["x0"]), b["y0"] + 0.41 * (b["y1"] - b["y0"])),
                     "W", 1 if st["s"][0] > b["x0"] else 0))
    return jobs


def mut_jobs(tr, prefix="b_"):
    """B2: the CB box of the first accepted star past Im s = 1 - w, run with the ray D that takes the two growing scalar eigenvalues (RAY_MUT=wrongpair): a different function D,
    whose count in the box is read, not required"""
    tag = prefix + tr["zero"]
    past = [s for s in tr["stars"] if s.get("ok") and not s.get("start") and s["s"][1] > 1 - s["ident"]["w"]]
    if not past:
        return []
    al = past[0]["alpha"]
    for name, cmd, kind, exp in box_jobs(tr, prefix):
        if name == f"{tag}_a{al:.4f}_CB":
            return [(name + "_m_wrongpair", "env RAY_MUT=wrongpair " + cmd.replace("--cachedir=$R520/cache", "--cachedir=$R520/cache_m_wrongpair"))]
    return []


def three(jobs):
    out = []
    for name, cmd, kind, exp in jobs:
        out += [(name, cmd), (name + "_m_misplant", cmd + " --mutate=misplant"), (name + "_m_reverse", cmd + " --mutate=reverse")]
    return out


def cmd_boxes(a):
    txt = "".join(f"{n}|{c}\n" for f in a.tracks.split(",") for n, c in three(box_jobs(json.load(open(f)), a.prefix)) + mut_jobs(json.load(open(f)), a.prefix))
    if a.out:
        open(a.out, "w").write(txt)
    print(txt, end="")
    return 0


def cmd_boxcheck(a):
    """B1: each CB box passes check3 and counts its expected number (1 if the star's root is inside, 0 if it has left; mutation cb_off expects one more).  B3: each W box passes check3
    and counts at least its expected number (mutation w_off expects one more).  B2 (reading, not a check): the count of the CB box at the first star past 1 - w with the wrongpair ray D"""
    out, cnt, reading_b2 = [], {}, []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        for name, cmd, kind, exp in box_jobs(tr, a.prefix):
            ok, msg, n = R.check3(name, 1)
            if ok and kind == "CB":
                ok = n == exp + (1 if a.mutate == "cb_off" else 0)
            if ok and kind == "W":
                ok = n >= exp + (1 if a.mutate == "w_off" else 0)
            cnt[name] = n
            out.append((f"{'B1' if kind == 'CB' else 'B3'} {name}", ok, msg + f"; expected {'count' if kind == 'CB' else 'at least'} {exp}"))
        for name, cmd in mut_jobs(tr, a.prefix):
            r = R.read_log(name)
            reading_b2.append(f"B2 reading {name}: " + ("NOT RUN" if r is None else f"rc {r['rc']}, count {r['w']}, planted difference {r['d']} (the plain box counts {cnt.get(name[:-len('_m_wrongpair')])})"))
    for name, ok, msg in out:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    bad = sum(not ok for _, ok, _ in out)
    say(f"{len(out) - bad} of {len(out)} box checks pass; counts {cnt}")
    for line in reading_b2:
        say(line)
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("time")
    p.add_argument("--out")
    p.set_defaults(fn=cmd_time)
    p = sub.add_parser("raytime")
    p.add_argument("--out")
    p.set_defaults(fn=cmd_raytime)
    p = sub.add_parser("sim")
    p.add_argument("--end", type=float, default=ALPHA_DILUTE)
    p.add_argument("--ref0", type=float, default=None)
    p.add_argument("--h0", type=float, default=H0)
    p.add_argument("--hmax", type=float, default=HMAX)
    p.set_defaults(fn=cmd_sim)
    p = sub.add_parser("track")
    p.add_argument("--plant", default=None, choices=[None, "P12"])
    p.add_argument("--anchor", type=float, default=ANCHOR)
    p.add_argument("--method", default="ray", choices=["ray", "old"])
    p.add_argument("--end", type=float, default=ALPHA_DILUTE)
    p.add_argument("--ref0", type=float, default=None)
    p.add_argument("--h0", type=float, default=H0)
    p.add_argument("--hmax", type=float, default=HMAX)
    p.add_argument("--l", type=int, default=2)
    p.add_argument("--dir", default="down", choices=["down"])
    p.add_argument("--variants", default="v8", choices=["v8", "none"])
    p.add_argument("--limit", type=float, default=O.LIMIT)
    p.add_argument("--tail", type=int, default=3)
    p.add_argument("--refine", action="store_true")
    p.add_argument("--out", default=None)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_track)
    p = sub.add_parser("report")
    p.add_argument("--tracks", required=True)
    p.set_defaults(fn=cmd_report)
    p = sub.add_parser("xcheck")
    p.add_argument("--stars", default="1.03,1.0225,1.0175")
    p.add_argument("--track520", default=None)
    p.add_argument("--limit", type=float, default=3600.0)
    p.add_argument("--out", default=None)
    p.add_argument("--read", default=None)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_xcheck)
    p = sub.add_parser("kmin")
    p.add_argument("--tracks", required=True)
    p.add_argument("--no-ray", action="store_true")
    p.add_argument("--skip-start", action="store_true")
    p.add_argument("--out", default=None)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_kmin)
    p = sub.add_parser("xstars")
    p.add_argument("--track", required=True)
    p.set_defaults(fn=cmd_xstars)
    p = sub.add_parser("nparith")
    p.add_argument("--out", default=None)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_nparith)
    p = sub.add_parser("nprepeat")
    p.add_argument("--stars", default=",".join(str(x) for x in NP_STARS))
    p.add_argument("--limit", type=float, default=7200.0)
    p.add_argument("--out", default=None)
    p.add_argument("--read", default=None)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_nprepeat)
    p = sub.add_parser("npb")
    p.add_argument("--track", required=True)
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_npb)
    p = sub.add_parser("boxes")
    p.add_argument("--tracks", required=True)
    p.add_argument("--prefix", default="b_")
    p.add_argument("--out", default=None)
    p.set_defaults(fn=cmd_boxes)
    p = sub.add_parser("boxcheck")
    p.add_argument("--tracks", required=True)
    p.add_argument("--prefix", default="b_")
    p.add_argument("--mutate", default=None)
    p.set_defaults(fn=cmd_boxcheck)
    a = ap.parse_args()
    if a.cmd in ("track", "nprepeat") and not os.path.realpath(F.STARS).startswith(os.path.realpath(R520)):
        ap.error(f"CP_SNAP must point into {R520} (stars are built beside it); it is {CP.SNAP}")
    if a.cmd == "xcheck" and not a.read and not os.path.realpath(F.STARS).startswith(os.path.realpath(R520)):
        ap.error(f"CP_SNAP must point into {R520}; it is {CP.SNAP}")
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
