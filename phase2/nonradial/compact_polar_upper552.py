"""
#552: the upper l = 3 zero of the compact star (even parity, #6's determinant D) followed in alpha_0 below 1.10 and above 1.30.

Everything is #518's tracker (M.cmd_track, M.cmd_report), #551's ray q (Q.q_ref), secant route 3 (C.needle_secant), ring part and rule R1..R5 (C.decide), imported unchanged.
New here: (1) a q dispatcher on every problem (q_ref where Re s < -2e-3, #6's zerilli_q elsewhere; #6's files are untouched), (2) the box of half-width
W = max(1e-7, 4 |Re s|), (3) pass 2 per star (ring, box, decide) on a track's accepted star, with the box waived only where |Re s| >= 1e-7, (4) controls.

Commands (bars, mutations: I552-rpi5/README.md):
  track    --zero up|up110 --dir down|up --start-alpha A --end E --ref0 R --r1-first R1 [--plant P5] [--variants v8|none] [--refine] [--seed A1,A2 [--smut seed_swap]] --out O
           #518's tracker, route 3, q dispatcher; --seed puts earlier roots (I518's stored ones or the plant's) before the start star, so the first guess is an extrapolation
  report   --tracks a.json,b.json --out O                                                                                                         #518's report
  parts    --track T.json --alpha A --box yes|no [--tols 1e-10,1e-12] [--mutate=...] --out O     ring, box and decide on an accepted star of a track
  plan     --tracks a.json,b.json --out-dir D                                                      lists of pass-2 jobs, the box rule applied to the tracks
  verdict  --records a.json,... [--mutate=...] --out O
  qcheck   [--mutate=q_short|no_V] --out O        Q1 start independence of q_ref, Q2 agreement with #6's q where it is valid
  selftest [--mutate=waive_all|no_waive]          W1..W3 on built-in records through decide
  synth    [--mutate=...] --out O                 planted zeros at the upper zero's scale through the ring, box (scaled) and decide code
  p3       [--mutate=p3_shift] --out O            the route-3 secant returns #518's stored upper roots from 1e-11 offsets
--mutate=  (parts) ring_shift ring_conj box_shift box_conj box_coarse box_n4 box_w_fixed   (verdict) root_last root_far variant_shift cls_flip sign_flip count_split
           (synth) synth_mirror synth_jitter synth_nospread synth_offsetroot box_shift box_conj box_coarse box_n4 box_w_fixed
"""
import argparse
import cmath
import json
import math
import os
import random
import sys
import time
import types

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np  # noqa: E402,F401
import compact_polar_touch551_cls as C  # noqa: E402
import compact_polar_touch551 as Q  # noqa: E402
sys.argv = _argv

M, F, T, CP, K, Z, say = C.M, C.F, C.T, C.CP, C.K, C.Z, C.say
RAW = os.environ.get("R552", os.path.expanduser("~/Source/negative-mass-raw/I552-rpi5"))
RAW518 = os.environ.get("I518RAW", os.path.expanduser("~/Source/negative-mass-raw/I518-rpi5"))
TOLS = C.TOLS
QREF_RE = -2e-3                   # below this Re s the compass uses q_ref (#551: #6's q is within 1e-4 of it above)
BOX_FLOOR, BOX_MULT = C.BOX_HALF, 4.0
WAIVE_RE = 1e-7                   # the box is waived at or above this |Re s|: R2 resolves the sign with spread <= 1e-8 < |Re s| / 10
TARGET = dict(C.TARGET, box_w_fixed="R4", box_n4="R4")
STAR_MUT = ("ring_shift", "ring_conj", "box_shift", "box_conj", "box_coarse", "box_n4", "box_w_fixed")
Q_BAR_START, Q_BAR_PROD = 1e-9, 1e-4
DECL = dict(WIN_FRAC=0.97, WIN_CAP=0.58, WIN_RING=0.97)      # the window parameters of README item 2; A2 makes them the defaults
PLANT_WIN_RING = {"P7": 0.42, "P7b": 0.39}                                # P7's ring guard is a declared plant geometry
RING_FIT_DECL = 0.8


# ---------------------------------------------------------------------------------------------------------------
# the q dispatcher: every problem built through CP.problem gets it (the compass of M.attempt, the secant, the variants, the ring and the box)
# ---------------------------------------------------------------------------------------------------------------
QMUT = None
_problem = CP.problem


def _problem_q(st, l, **kw):
    P = _problem(st, l, **kw)
    prod = P.zerilli_q

    def zq(s, r_start=None):
        s = complex(s)
        if s.real < QREF_RE and QMUT != "no_qref":
            return Q.q_ref(P, s, 1.0, QMUT if QMUT in ("ray_real", "no_V") else None)
        return prod(s, r_start=r_start)
    P.zerilli_q, P.zerilli_q_prod = zq, prod
    return P


def install(qmut=None):
    global QMUT
    QMUT = qmut
    CP.problem = _problem_q
    C.use_route3(True)


# ---------------------------------------------------------------------------------------------------------------
# sources: #518's stored upper roots, the planted P5
# ---------------------------------------------------------------------------------------------------------------
def stored_up():
    tr = json.load(open(os.path.join(RAW518, "runs", "track_up_down.json")))
    return {round(s["alpha"], 4): C.cx(s["s"]) for s in tr["stars"] if s.get("ok")}


def p5(al):
    """planted zero far from the real zeros: Re p crosses 0 at alpha_0 = 1.06 (3e-5 per unit alpha_0, the scale of the upper zero's Re s), Im p 0.11 + 0.5 (1.30 - alpha_0)"""
    return complex(3.0e-5 * (al - 1.06), 0.11 + 0.5 * (1.30 - al))


def p7(al):
    """planted zero for the ring clamp: Im p rises 0.04 per 0.0125 and curves (the quadratic predictor misses by about 7e-3), so the guard 0.42 (1 - w) of the track is 0.03 above it at 1.2625;
    Re p crosses 0 at 1.2813. Far from the real zeros (the upper zero is at Im 0.26 to 0.28 there)"""
    d = 1.30 - al
    return complex(3.0e-5 * (al - 1.2813), 0.06 + 3.2 * d + 600.0 * d ** 3)


def p7b(al):
    """P7 with the cubic coefficient 250 (not 600): the move per step stays below BAR_JUMP (0.0405, 0.0434, 0.0493); the guess misses by 2.9e-3 and 0.39 (1 - w) is 0.0066 above the clamped ring
    and 0.0136 below the unclamped one at 1.2625"""
    d = 1.30 - al
    return complex(3.0e-5 * (al - 1.2813), 0.06 + 3.2 * d + 250.0 * d ** 3)


def register():
    st = stored_up()
    M.ZEROS["up110"] = dict(s=st[1.1], src="I518-rpi5 runs/track_up_down.json, the accepted star at 1.10")
    F.PLANTS["P5"] = p5
    F.PLANTS["P7"] = p7
    F.PLANTS["P7b"] = p7b


# ---------------------------------------------------------------------------------------------------------------
# the box of half-width W
# ---------------------------------------------------------------------------------------------------------------
def box_w(zc, mutate=None):
    return BOX_FLOOR if mutate == "box_w_fixed" else max(BOX_FLOOR, BOX_MULT * abs(zc.real))


def box_part(D, zc, mutate):
    W = box_w(zc, mutate)
    Dm = (lambda s: D(s).conjugate()) if mutate == "box_conj" else D
    out = dict(W=W)
    for side in "RL":
        re0, re1, im0, im1 = M.box_edges(side, zc, W, "box_shift" if mutate == "box_shift" else None)
        # box_coarse alone is silent in a tiny box: the base grid (n0 = 8, steps <= pi/4) is already below pi/3; n0 = 4 gives pi/2
        kw = dict(n0=4, max_dphi=3.0) if mutate == "box_n4" else dict(max_dphi=3.0 if mutate == "box_coarse" else C.BOX_STEP)
        cnt, smp, mx, passes = K.box_winding(Dm, re0, re1, im0, im1, **kw)
        out[side] = dict(count=cnt, n=len(smp), max_step=mx, passes=passes, dmin=float(min(abs(d) for _, d in smp)))
    return out


# ---------------------------------------------------------------------------------------------------------------
# decide: #551's R1..R5; a record without a box is decided only where |Re s| >= WAIVE_RE (R4 and R5 then read the root's own side)
# ---------------------------------------------------------------------------------------------------------------
_decide = C.decide


def decide(rec, mutate=None):
    z = C.cx(rec["root"]["s"])
    mut = mutate if mutate in C.TARGET else None
    if "box" in rec:
        return _decide(rec, mut)
    waived = (abs(z.real) >= WAIVE_RE or mutate == "waive_all") and mutate != "no_waive"
    r2 = dict(rec)
    if waived:
        one, zero = (1.0, 0.0) if z.real > 0 else (0.0, 1.0)
        r2["box"] = {f"{t:g}": dict(R=dict(count=one, max_step=0.0), L=dict(count=zero, max_step=0.0)) for t in TOLS}
    cls, ck = _decide(r2, mut)
    if waived:
        ck = [(c[0], c[1], c[2] + " [no box run, waived: |Re s| >= %g]" % WAIVE_RE) if c[0] in ("R4", "R5") else c for c in ck]
    return cls, ck


C.decide = decide                       # C.cmd_verdict reads it


# ---------------------------------------------------------------------------------------------------------------
# a track's accepted star as a record
# ---------------------------------------------------------------------------------------------------------------
def rec_from_track(tr, al):
    st = next(s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - al) < 1e-9)
    root = dict(s=st["s"], status=st["status"], last=st["last"], absD=st["absD"], n=st["nD"], start=st["prev"], r1=T.BAR_JUMP, r_m=st["r_m"],
                compass_ok=bool(st.get("compass", {}).get("ok")), sec=st["sec"])
    return dict(alpha=al, spec=st["spec"], ident=st["ident"], root=root, variants=st.get("variants", []), track=dict(zero=tr["zero"], dir=tr["dir"], file=None), seconds={})


def cmd_parts(a):
    al = round(a.alpha, 4)
    tr = json.load(open(a.track))
    if a.record_in:
        rec = json.load(open(a.record_in))
        rec["mutate"] = a.mutate
    else:
        rec = rec_from_track(tr, al)
        rec["mutate"] = a.mutate
    rec["track"]["file"] = os.path.basename(a.track)
    save = lambda: json.dump(rec, open(a.out, "w"), indent=1)
    z = C.cx(rec["root"]["s"])
    tols = tuple(float(x) for x in a.tols.split(","))
    t_all = time.time()
    install(a.qmut)
    say(f"alpha_0 = {al:.4f}: root {z.real:+.10e} {z.imag:+.12e}i from {a.track}, {len(rec['variants'])} variants, box {a.box}")
    parts = ["ring"] + (["box"] if a.box == "yes" else [])
    for part in parts:
        fn = C.ring_part if part == "ring" else box_part
        t0 = time.time()
        rec.setdefault(part, {})
        for tol in tols:
            P, _ = C.problem_of(al, tol)
            t1 = time.time()
            rec[part][f"{tol:g}"] = fn(P.D, z, a.mutate)
            say(f"  {part} rtol {tol:g}: " + json.dumps(rec[part][f"{tol:g}"], default=float)[:230] + f"  ({time.time() - t1:.0f} s)")
            save()
        rec["seconds"][part] = time.time() - t0
    rec["seconds"]["total_this_run"] = time.time() - t_all
    rec["class"], ck = decide(rec, None)
    for cid, ok, msg in ck:
        say(f"  {'PASS' if ok else 'FAIL'} {cid}: {msg}")
    say(f"alpha_0 = {al:.4f}: class {rec['class']}  ({time.time() - t_all:.0f} s)")
    save()
    if a.mutate:
        tgt = TARGET[a.mutate]
        fired = tgt in [c[0] for c in ck if not c[1]]
        say(f"mutation {a.mutate}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 1 if any(not c[1] for c in ck) else 0


# ---------------------------------------------------------------------------------------------------------------
# plan: which stars get the box (declared rule), as lists of pass-2 jobs
# ---------------------------------------------------------------------------------------------------------------
def box_plan(tr):
    """the accepted stars of a track in the order of the track; box at the first (anchor) and last star, where |Re s| < WAIVE_RE, and on both sides of a sign change of Re s"""
    acc = [s for s in tr["stars"] if s.get("ok")]
    yes = {}
    for i, s in enumerate(acc):
        why = []
        if i == 0:
            why.append("anchor")
        if i == len(acc) - 1:
            why.append("last")
        if abs(s["s"][0]) < WAIVE_RE:
            why.append("|Re s| < %g" % WAIVE_RE)
        for j in (i - 1, i + 1):
            if 0 <= j < len(acc) and (acc[j]["s"][0] > 0) != (s["s"][0] > 0):
                why.append(f"sign change with {acc[j]['alpha']:.4f}")
        yes[round(s["alpha"], 4)] = why
    return yes


def cmd_plan(a):
    lines = []
    for f in a.tracks.split(","):
        tr = json.load(open(f))
        name = os.path.splitext(os.path.basename(f))[0]
        for al, why in sorted(box_plan(tr).items(), key=lambda kv: -kv[0] if tr["dir"] == "down" else kv[0]):
            lines.append(f"parts_{al:.4f}|$PY -u compact_polar_upper552.py parts --track=$R552/runs/{name}.json --alpha={al:.4f} --box={'yes' if why else 'no'} --out=$R552/runs/star_{al:.4f}.json")
            say(f"{al:.4f}  box {'yes: ' + ', '.join(why) if why else 'no (waived if |Re s| >= %g)' % WAIVE_RE}")
    if a.out:
        open(a.out, "w").write("\n".join(lines) + "\n")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# qcheck: Q1 start independence of q_ref, Q2 agreement with #6's q where it is valid
# ---------------------------------------------------------------------------------------------------------------
def cmd_qcheck(a):
    install(None)
    z0 = stored_up()[a.alpha]
    P, _ = C.problem_of(a.alpha, 1e-10)
    far = [s for s in K.ring(z0, 1.2e-2, 16, 0.1) if s.real < QREF_RE]                 # where the compass needs q_ref
    near = [s for s in K.ring(z0, 1.5e-3, 12, 0.1) + K.ring(z0, 3e-3, 12, 0.1) if s.real >= QREF_RE] + [complex(QREF_RE, z0.imag)]
    ts = 0.02 if a.mutate == "q_short" else 1.0
    mut = "no_V" if a.mutate == "no_V" else None
    d1 = [abs(Q.q_ref(P, s, ts, None) / Q.q_ref(P, s, 1.3, None) - 1) for s in far]
    d2 = [abs(P.zerilli_q_prod(s) / Q.q_ref(P, s, 1.0, mut) - 1) for s in near]
    ck = [("Q1 q_ref independent of its start offset (x1.0 against x1.3)", max(d1) <= Q_BAR_START, f"max {max(d1):.2e} over {len(far)} points with Re s < {QREF_RE:g} (bar {Q_BAR_START:g})"),
          ("Q2 #6's q agrees with q_ref for Re s >= %g" % QREF_RE, max(d2) <= Q_BAR_PROD, f"max {max(d2):.2e} over {len(near)} points (bar {Q_BAR_PROD:g})")]
    for cid, ok, msg in ck:
        say(f"{'PASS' if ok else 'FAIL'}  {cid}: {msg}")
    if a.out:
        json.dump(dict(alpha=a.alpha, mutate=a.mutate, checks=[dict(id=c[0], ok=bool(c[1]), msg=c[2]) for c in ck]), open(a.out, "w"), indent=1)
    if a.mutate:
        tgt = "Q1" if a.mutate == "q_short" else "Q2"
        fired = not next(c for c in ck if c[0].startswith(tgt))[1]
        say(f"mutation {a.mutate}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 0 if all(c[1] for c in ck) else 1


# ---------------------------------------------------------------------------------------------------------------
# selftest: the waiver
# ---------------------------------------------------------------------------------------------------------------
def fake_record(re, boxed):
    z = complex(re, 0.43)
    rec = dict(alpha=0.0, root=dict(s=[z.real, z.imag], status="converged", last=1e-15, start=[z.real, z.imag], r1=0.05),
               variants=[dict(s=[z.real + 1e-12 * j, z.imag], last=1e-15) for j in range(8)],
               ring={f"{t:g}": dict(wind=1.0) for t in TOLS})
    if boxed:
        rec["box"] = {f"{t:g}": dict(R=dict(count=1.0, max_step=0.9), L=dict(count=0.0, max_step=0.9)) for t in TOLS}
    return rec


def cmd_selftest(a):
    mut = a.mutate
    rows = [("W1 no box, |Re s| = 3e-8: undetermined", decide(fake_record(3e-8, False), mut)[0] == "undetermined"),
            ("W2 no box, |Re s| = 2e-7: growing", decide(fake_record(2e-7, False), mut)[0] == "growing"),
            ("W3 box (1, 0), |Re s| = 3e-8: growing", decide(fake_record(3e-8, True), mut)[0] == "growing"),
            ("W4 no box, Re s = -2e-7: decaying (the waiver reads the root's side)", decide(fake_record(-2e-7, False), mut)[0] == "decaying")]
    for n, ok in rows:
        say(f"{'PASS' if ok else 'FAIL'}  {n}")
    tgt = {"waive_all": "W1", "no_waive": "W2"}.get(mut)
    if mut:
        fired = not next(ok for n, ok in rows if n.startswith(tgt))
        say(f"mutation {mut}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 0 if all(ok for _, ok in rows) else 1


# ---------------------------------------------------------------------------------------------------------------
# synth: planted zeros at the upper zero's scale through the same ring, box (scaled) and decide code
# ---------------------------------------------------------------------------------------------------------------
SYNTH_RE = [1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 1e-9, 1e-10, 1e-11, 3e-13, 1e-13]
SYNTH_TARGET = {"synth_mirror": "S1", "synth_jitter": "S2", "synth_nospread": "S3", "synth_offsetroot": "S4",
                "box_shift": "S2", "box_conj": "S2", "box_coarse": "S2", "box_n4": "S2", "box_w_fixed": "S2"}


def cmd_synth(a):
    install(None)
    C.use_route3(True)
    rng = random.Random(5520)
    rows, mut = [], a.mutate
    bmut = mut if mut in ("box_shift", "box_conj", "box_coarse", "box_n4", "box_w_fixed") else None
    for rep in range(C.SYNTH_REPEAT):
        for kind in ("holomorphic", "cone"):
            for sgn_ in (1, -1):
                for mag in SYNTH_RE:
                    p = complex(sgn_ * mag, 0.40 + 0.03 * rng.uniform(-1, 1))
                    truth = complex(-p.real, p.imag) if mut == "synth_mirror" else p
                    c, ph = complex(rng.uniform(-150, 150), rng.uniform(-150, 150)), rng.uniform(-math.pi, math.pi)
                    clean = lambda q: M.synth_functions(q, c, ph, 1e-6, 0.0, rng)[kind]
                    noisy = lambda q: M.synth_functions(q, c, ph, 1e-6, C.SYNTH_NOISE, rng)[kind]
                    s0 = p + 3e-10 * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
                    f_root = clean(truth)
                    if mut == "synth_offsetroot":
                        f_root = (lambda g: (lambda x: g(x) + 1e-10))(f_root)
                    z, last, st = C.synth_root(f_root, s0)
                    rec = dict(alpha=0.0, seconds={}, hist=[], root=dict(s=[z.real, z.imag], status=st, last=last, start=[s0.real, s0.imag], r1=1e-6))
                    vs = []
                    for j in range(8):
                        pj = truth + (1e-9 if mut == "synth_jitter" else C.SYNTH_JITTER) * complex(rng.gauss(0, 1), rng.gauss(0, 1))
                        zj, lj, sj = C.synth_root(clean(pj), s0)
                        vs.append(dict(s=[zj.real, zj.imag], last=lj if sj == "converged" else float("inf")))
                    if mut == "synth_nospread":
                        vs = [dict(s=[z.real, z.imag], last=last) for _ in vs]
                    rec["variants"] = vs
                    Dn = noisy(truth)
                    rec["ring"] = {f"{t:g}": C.ring_part(Dn, z, None) for t in TOLS}
                    rec["box"] = {f"{t:g}": box_part(Dn, z, bmut) for t in TOLS}
                    cls, ck = decide(rec, None)
                    want = "growing" if p.real > 0 else "decaying"
                    ok_sign = cls in (want, "undetermined")
                    ok_res = (cls == want) if mag >= C.SYNTH_BAR_RESOLVED else True
                    ok_unres = (cls == "undetermined") if mag <= C.SYNTH_BAR_UNRES else True
                    rows.append(dict(rep=rep, kind=kind, re=p.real, cls=cls, want=want, found_re=z.real, err=float(abs(z - truth)), ok_sign=bool(ok_sign), ok_res=bool(ok_res),
                                     ok_unres=bool(ok_unres), failed=[x[0] for x in ck if not x[1]], w=rec["box"]["1e-10"]["W"]))
                    say(f"synth {rep} {kind:11s} Re p {p.real:+.1e}: root error {abs(z - truth):.1e}  class {cls:12s} (planted {want})  failed {rows[-1]['failed']}  "
                        f"{'PASS' if ok_sign and ok_res and ok_unres else 'FAIL'}")
    n = len(rows)
    rec_err = [r["err"] for r in rows if abs(r["re"]) >= C.SYNTH_BAR_RESOLVED]
    checks = [("S1 never the wrong sign", all(r["ok_sign"] for r in rows), f"{sum(r['ok_sign'] for r in rows)} of {n}"),
              ("S2 the planted sign at |Re p| >= %g" % C.SYNTH_BAR_RESOLVED, all(r["ok_res"] for r in rows), f"{sum(r['ok_res'] for r in rows)} of {n}"),
              ("S3 undetermined at |Re p| <= %g (jitter %g)" % (C.SYNTH_BAR_UNRES, C.SYNTH_JITTER), all(r["ok_unres"] for r in rows), f"{sum(r['ok_unres'] for r in rows)} of {n}"),
              ("S4 root recovered to 1e-12 where |Re p| >= %g" % C.SYNTH_BAR_RESOLVED, bool(rec_err) and max(rec_err) <= 1e-12, f"max {max(rec_err):.1e} over {len(rec_err)}")]
    for cid, ok, msg in checks:
        say(f"{'PASS' if ok else 'FAIL'}  {cid}: {msg}")
    if a.out:
        json.dump(dict(mutate=mut, rows=rows, checks=[dict(id=c[0], ok=c[1], msg=c[2]) for c in checks]), open(a.out, "w"), indent=1)
    if mut:
        tgt = SYNTH_TARGET[mut]
        fired = next(c for c in checks if c[0].startswith(tgt))[1] is False
        say(f"mutation {mut}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 1 if any(not c[1] for c in checks) else 0


# ---------------------------------------------------------------------------------------------------------------
# p3: route 3 on #518's stored upper roots
# ---------------------------------------------------------------------------------------------------------------
def cmd_p3(a):
    install(None)
    st = stored_up()
    rows, ok_all = [], True
    for al in [float(x) for x in a.alphas.split(",")]:
        z0 = st[al]
        known = z0 + (1e-9 if a.mutate == "p3_shift" else 0.0)
        P, _ = C.problem_of(al, 1e-12)
        for dl, u, nm in ((1e-11, 1.0, "+Re"), (1e-11, -1j, "-Im")):
            t0 = time.time()
            r = F.secant_fine(P, z0 + dl * u, None, 40, F.LIMIT)
            err = abs(r["s"] - known) if r["status"] == "converged" else float("inf")
            ok = bool(r["status"] == "converged" and err <= C.P3_BAR_ERR and r["last"] <= C.BAR_LAST)
            ok_all = ok_all and ok
            rows.append(dict(alpha=al, delta=dl, dir=nm, status=r["status"], err=float(err), last=float(r["last"]), evals=r["n"], ok=ok, seconds=time.time() - t0))
            say(f"  P3b alpha_0 {al:.4f} offset {dl:.0e} {nm}: {r['status']}  root error {err:.2e}  last step {r['last']:.1e}  evals {r['n']}  {'ok' if ok else 'FAIL'}  ({time.time() - t0:.0f} s)")
    say(f"{'PASS' if ok_all else 'FAIL'}  P3b route 3 returns #518's upper roots from 1e-11 offsets within {C.P3_BAR_ERR:g}: {sum(r['ok'] for r in rows)} of {len(rows)}")
    if a.out:
        json.dump(dict(mutate=a.mutate, rows=rows, P3b=ok_all), open(a.out, "w"), indent=1)
    if a.mutate:
        say(f"mutation {a.mutate}: P3b {'FAILS (fired)' if not ok_all else 'did not fire'}")
        return 0 if ok_all else 1
    return 0 if ok_all else 1


# ---------------------------------------------------------------------------------------------------------------
# track and report: #518's, through the q dispatcher and route 3
# ---------------------------------------------------------------------------------------------------------------
_predict = M.predict
SEEDS = []


def predict_seeded(hist, al, mutate):
    """with a single accepted star the tracker's guess is that star itself; the seeds put earlier roots in front of it, so the first guess is the Lagrange extrapolation"""
    if SEEDS and len(hist) == 1:
        hist[0:0] = SEEDS
    return _predict(hist, al, mutate)


M.predict = predict_seeded


def seeds_of(a):
    if not a.seed:
        return []
    als = [round(float(x), 4) for x in a.seed.split(",")]
    st = None if a.plant else stored_up()
    vals = [F.PLANTS[a.plant](x) if a.plant else st[x] for x in als]
    if a.smut == "seed_swap":
        vals = vals[::-1]
    return list(zip(als, vals))


# ---------------------------------------------------------------------------------------------------------------
# A2: the first compass ring is kept inside the ring guard; the declared window parameters are checked
# ---------------------------------------------------------------------------------------------------------------
RING = dict(fit=0.0, off=False)
A5 = dict(on=False, flag_off=False)
DECL_HMIN, A6_HMIN = 0.0125, 0.003125                      # A6: the smallest step of the down chain below 1.0750
_wcache = {}
_attempt = M.attempt
_locate = M.locate


def locate_a5(D, center, r1, mutate=None, k=M.RING_K, tag=""):
    """A5: a verification ring with winding +1 whose order-0 shift is above BAR_C but inside R_VERIFY lets the secant start from the ring centre"""
    rec = _locate(D, center, r1, mutate, k, tag)
    if A5["on"] and not rec["ok"]:
        v = rec["verify"]
        if abs(v["wind"] - 1) < 1e-9 and v["shift"] <= M.R_VERIFY:
            rec["a5"] = dict(shift=v["shift"], bar=M.BAR_C, r_verify=M.R_VERIFY)
            rec["ok"] = True
            say(f"    A5: winding +1, order-0 shift {v['shift']:.2e} > {M.BAR_C:g} and <= R_VERIFY {M.R_VERIFY:g}: the secant starts from the ring centre")
    return rec


M.locate = locate_a5

_target_of = M.target_of
STEP = dict(progress=True)


def target_of_a6(al_prev, h, dirn, end):
    """#518's snapping to multiples of h, one grid point further when its 4-decimal rounding returns al_prev (h 0.003125 maps 1.0719 to 1.0719)"""
    tgt = _target_of(al_prev, h, dirn, end)
    if STEP["progress"] and (tgt - al_prev) * dirn < 1e-9 and (al_prev - end) * dirn < -1e-9:
        tgt = _target_of(al_prev + dirn * h, h, dirn, end)
    return tgt


M.target_of = target_of_a6


def cmd_steps(a):
    """A6: the step snapping equals #518's wherever #518's makes progress (every step of the earlier chains), and makes progress at h = 0.00625 and 0.003125"""
    STEP["progress"] = a.mutate != "no_progress"
    ck, bad = [], []
    n = 0
    for dirn in (-1, 1):
        for h in (0.0125, 0.025, 0.05):
            for k in range(0, 41):
                for al in (round(1.0125 + 0.0125 * k, 4), round(1.0125 + 0.0125 * k + 0.0031, 4)):
                    for end in (1.0125, 1.0750, 1.51):
                        if (al - end) * dirn < -1e-9 and 1.0 <= al <= 1.52:
                            n += 1
                            if target_of_a6(al, h, dirn, end) != _target_of(al, h, dirn, end):
                                bad.append((al, h, dirn, end))
    ck.append(("S1 the snapping equals #518's wherever #518's makes progress (h 0.0125, 0.025, 0.05, both directions)", not bad, f"{n} cases, {len(bad)} differ" + (f": {bad[:3]}" if bad else "")))
    bad2 = []
    for h in (0.00625, 0.003125):
        for al in (1.075, 1.0719, 1.0688, 1.0656, 1.0625, 1.0594):
            tgt = target_of_a6(al, h, -1, 1.0125)
            if not (0.4 * h <= al - tgt <= 1.6 * h):
                bad2.append(f"h {h}: {al} -> {tgt}")
    ck.append(("S2 a step of h 0.00625 or 0.003125 moves by 0.4 h to 1.6 h", not bad2, "; ".join(bad2) if bad2 else "12 cases"))
    al, seq, ok = 1.075, [1.075], True
    for i in range(12):
        nxt = target_of_a6(al, 0.003125, -1, 1.0125)
        ok = ok and 0.4 * 0.003125 <= al - nxt <= 1.6 * 0.003125
        al = nxt
        seq.append(al)
    ck.append(("S3 twelve steps of h 0.003125 from 1.0750 strictly descend", ok, " ".join(f"{x:.4f}" for x in seq)))
    for name, ok, msg in ck:
        say(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    return 0 if all(c[1] for c in ck) else 1


def star_w(al):
    if al not in _wcache:
        F.ensure_star(al)
        st, _ = CP.make_star(F.spec_of(al, None), 1e-10)
        _wcache[al] = float(st.w)
    return _wcache[al]


def attempt_fit(l, al, s_guess, plant, mutate, limit, first, r1, win_frac, win_cap):
    """ring radius r1 <- max(R1_MIN, min(r1, fit (wring - |Im guess|))): the stage-0 ring's top stays below the ring guard wring = WIN_RING (1 - w)"""
    info = {}
    if not first:
        wring = M.WIN_RING * (1.0 - star_w(al))
        gap = wring - abs(complex(s_guess).imag)
        info = dict(r1_in=r1, ring_gap=gap, wring_fit=wring)
        if RING["fit"] > 0 and not RING["off"]:
            r1 = max(M.R1_MIN, min(r1, RING["fit"] * gap))
        info["r1_used"] = r1
    rec = _attempt(l, al, s_guess, plant, mutate, limit, first, r1, win_frac, win_cap)
    rec.update(info)
    if rec.get("compass", {}).get("a5") and not A5["flag_off"]:
        rec["compass"]["ok"] = False                                    # C2 and the log keep the shortfall; only the rejection is lifted
    return rec


M.attempt = attempt_fit
_checks_track = M.checks_track


def checks_track_552(tr):
    out = _checks_track(tr)
    z, p = tr["zero"], tr["params"]
    want = dict(DECL, WIN_RING=PLANT_WIN_RING.get(tr["plant"], DECL["WIN_RING"]))
    bad = [f"{k} {p.get(k)} (declared {v})" for k, v in want.items() if not abs(p.get(k, float("nan")) - v) <= 1e-12]
    out.append((f"F9 {z} window parameters are the declared ones", not bad, "; ".join(bad) if bad else ", ".join(f"{k} {p[k]}" for k in want)))
    if "RING_FIT" in p:
        fit = p["RING_FIT"]
        nonstart = tr["attempts"][1:]                                    # attempt 0 is the start star, solved from its source value
        at = [x for x in nonstart if "r1_used" in x]
        vac = not nonstart                                               # a start-only record has nothing to test
        e10 = []
        for x in at:
            exp = max(p["R1_MIN"], min(x["r1_in"], fit * x["ring_gap"])) if fit > 0 else x["r1_in"]
            if abs(x["r1_used"] - exp) > 1e-12 * max(1.0, exp):
                e10.append(f"{x['alpha']:.4f}: r1 {x['r1_used']:.4e}, rule {exp:.4e}")
        out.append((f"F10 {z} ring radius is the declared rule (RING_FIT {fit:g})", not e10 and len(at) == len(nonstart), "; ".join(e10) if e10 else (f"{len(at)} attempts" if at else "n/a, start only")))
        e11 = [f"{x['alpha']:.4f}: ring top {abs(x['guess'][1]) + x['r1_used']:.4f} > wring {x['wring_fit']:.4f}" for x in at if abs(x["guess"][1]) + x["r1_used"] > x["wring_fit"] + 1e-12]
        out.append((f"F11 {z} the stage-0 ring stays inside the ring guard", not e11 and len(at) == len(nonstart), "; ".join(e11) if e11 else ("n/a, start only" if vac else f"{len(at)} attempts, smallest margin {min((x['wring_fit'] - abs(x['guess'][1]) - x['r1_used'] for x in at), default=float('nan')):.4f}")))
        if tr["plant"] in ("P7", "P7b"):
            act = [x for x in at if x["r1_used"] < x["r1_in"] - 1e-12]
            out.append((f"F12 {z} the clamp changed r1 on at least one attempt (liveness of the control)", bool(act), f"{len(act)} of {len(at)} attempts: " + ", ".join(f"{x['alpha']:.4f} {x['r1_in']:.4f} -> {x['r1_used']:.4f}" for x in act)))
    if "COMPASS_A5" in p:
        on = bool(p["COMPASS_A5"])
        cs = [x for x in tr["attempts"] if x.get("compass", {}).get("verify")]
        bad, n5 = [], []
        for x in cs:
            c, v = x["compass"], x["compass"]["verify"]
            a5 = c.get("a5")
            if a5:
                n5.append(x)
                if not on:
                    bad.append(f"{x['alpha']:.4f}: A5 record with COMPASS_A5 off")
                if abs(v["wind"] - 1) > 1e-9 or not (p["BAR_C"] < v["shift"] <= p["R_VERIFY"]) or c.get("ok"):
                    bad.append(f"{x['alpha']:.4f}: A5 record with winding {v['wind']:+.0f}, shift {v['shift']:.2e}, compass ok {c.get('ok')}")
            elif x["status"] not in ("compass", "window") and (abs(v["wind"] - 1) > 1e-9 or v["shift"] > p["BAR_C"]):
                bad.append(f"{x['alpha']:.4f}: secant ran after a verification ring with winding {v['wind']:+.0f}, shift {v['shift']:.2e} without A5")
        out.append((f"F13 {z} the compass gate is the declared one (COMPASS_A5 {on})", not bad,
                    "; ".join(bad) if bad else f"{len(cs)} verification rings, {len(n5)} started from the ring centre under A5" + (": " + ", ".join(f"{x['alpha']:.4f} (shift {x['compass']['a5']['shift']:.2e})" for x in n5) if n5 else "")))
    if "A6" in p:
        want_h = A6_HMIN if p["A6"] else DECL_HMIN
        bad = [f"HMIN {p.get('HMIN')} (declared {want_h})"] if not abs(p.get("HMIN", float("nan")) - want_h) <= 1e-12 else []
        zero_arg = p.get("ZERO_ARG", None if tr.get("plant") else tr["zero"])         # a record before ZERO_ARG: a plant names itself in `zero`, so only its direction is tested
        if p["A6"] and (tr["dir"] != "down" or (zero_arg is not None and zero_arg != "up110")):
            bad.append(f"A6 on a {zero_arg} {tr['dir']} chain (declared: up110, down)")
        out.append((f"F14 {z} the smallest step is the declared one (A6 {p['A6']})", not bad, "; ".join(bad) if bad else f"HMIN {p['HMIN']}"))
    return out


M.checks_track = checks_track_552


def cmd_track(a):
    install(a.qmut)
    M.WIN_RING = a.win_ring
    RING.update(fit=a.ring_fit, off=a.rmut == "ring_off")
    A5.update(on=a.compass_a5, flag_off=a.amut == "a5_flag_off")
    if a.a6 and a.amut != "a6_hmin_default":
        a.hmin = A6_HMIN
    SEEDS[:] = seeds_of(a)
    ns = types.SimpleNamespace(zero=a.zero, plant=a.plant, dir=a.dir, start_alpha=a.start_alpha, end=a.end, start_json=a.start_json, out=a.out, mutate=a.mutate, variants=a.variants,
                               limit=a.limit, hmax=a.hmax, hmin=a.hmin, h0=a.h0, ref0=a.ref0, r1_first=a.r1_first, win_frac=a.win_frac, win_cap=a.win_cap, refine=a.refine)
    rc = M.cmd_track(ns)
    if a.out and os.path.exists(a.out):
        tr = json.load(open(a.out))
        if a.seed:
            tr["seed"] = [[al, [z.real, z.imag]] for al, z in SEEDS]
            tr["smut"] = a.smut
        tr["params"]["RING_FIT"] = a.ring_fit
        tr["rmut"] = a.rmut
        tr["params"]["COMPASS_A5"] = a.compass_a5
        tr["params"]["A6"] = a.a6
        tr["params"]["ZERO_ARG"] = a.zero
        tr["amut"] = a.amut
        json.dump(tr, open(a.out, "w"), indent=1)
    return rc


def cmd_c3scale(a):
    """diagnostic, not a check: the stage-1 joint phase fit of #518's compass (rings r and r/10, order 1) about a track's accepted root, at several r"""
    install(a.qmut)
    al = round(a.alpha, 4)
    tr = json.load(open(a.track))
    st = next(s for s in tr["stars"] if s.get("ok") and abs(s["alpha"] - al) < 1e-9)
    z0 = C.cx(st["s"])
    P, _ = C.problem_of(al, 1e-10)
    out = dict(alpha=al, track=os.path.basename(a.track), root=[z0.real, z0.imag], qmut=a.qmut, rows=[])
    say(f"alpha_0 = {al:.4f}: root {z0.real:+.10e} {z0.imag:+.12e}i from {a.track}, q {'production everywhere' if a.qmut == 'no_qref' else 'dispatcher'}")
    for r in (float(x) for x in a.radii.split(",")):
        t0 = time.time()
        pts, ds, wind = [], [], []
        for rr in (r, r / 10):
            p = K.ring(z0, rr, M.RING_K, 0.1 + 0.37)
            d = [P.D(x) for x in p]
            wind.append(K.winding(d))
            pts += p
            ds += d
        fit = K.fit(np.array(pts), np.array(ds), z0, 1, scale=r / 10)
        row = dict(r=r, rms_deg=math.degrees(fit["rms"]), shift=float(abs(fit["z"] - z0)), wind=wind, sec=time.time() - t0)
        out["rows"].append(row)
        say(f"  r {r:.1e}: rms {row['rms_deg']:.4f} deg  fit shift {row['shift']:.2e}  winding {wind}  ({row['sec']:.0f} s)")
        json.dump(out, open(a.out, "w"), indent=1)
    return 0


def cmd_report(a):
    install(None)
    return M.cmd_report(types.SimpleNamespace(tracks=a.tracks, boxes=None, out=a.out))


def main():
    register()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    t.add_argument("--zero", choices=["up", "up110"], default="up")
    t.add_argument("--plant", choices=["P5", "P7", "P7b"])
    t.add_argument("--dir", choices=["down", "up"], required=True)
    t.add_argument("--start-alpha", type=float, default=1.30)
    t.add_argument("--start-json", help="a track whose accepted start star starts this one (not re-solved)")
    t.add_argument("--end", type=float, required=True)
    t.add_argument("--out", required=True)
    t.add_argument("--mutate")
    t.add_argument("--qmut", choices=["no_qref", "ray_real", "no_V"])
    t.add_argument("--seed", help="alphas (farthest first) of earlier roots, #518's stored roots or the plant's values, that make the first guess an extrapolation")
    t.add_argument("--smut", choices=["seed_swap"], help="the seed roots on each other's alphas")
    t.add_argument("--variants", choices=["v8", "none"], default="v8")
    t.add_argument("--limit", type=float, default=F.LIMIT)
    t.add_argument("--hmax", type=float, default=M.HMAX)
    t.add_argument("--hmin", type=float, default=M.HMIN)
    t.add_argument("--h0", type=float, default=M.H0)
    t.add_argument("--ref0", type=float, required=True)
    t.add_argument("--r1-first", type=float, required=True)
    t.add_argument("--win-frac", type=float, default=DECL["WIN_FRAC"])
    t.add_argument("--win-cap", type=float, default=DECL["WIN_CAP"])
    t.add_argument("--win-ring", type=float, default=DECL["WIN_RING"], help="the compass ring guard is win_ring (1 - w)")
    t.add_argument("--ring-fit", type=float, default=0.0, help="A2: r1 = max(R1_MIN, min(r1, ring_fit (wring - |Im guess|))); 0 = #518's rule")
    t.add_argument("--rmut", choices=["ring_off"], help="the clamp is skipped while the record says it was applied (F10, F11)")
    t.add_argument("--compass-a5", action="store_true", help="A5: a verification ring with winding +1 and BAR_C < order-0 shift <= R_VERIFY lets the secant start from the ring centre; C2 keeps the shortfall")
    t.add_argument("--amut", choices=["a5_flag_off", "a6_hmin_default"], help="a5_flag_off: the A5 start is not flagged in the record (F13); a6_hmin_default: --a6 is recorded but HMIN stays at the default (F14)")
    t.add_argument("--a6", action="store_true", help="A6: HMIN 0.003125 (down chain of the upper zero below 1.0750)")
    t.add_argument("--refine", action="store_true")
    c3 = sub.add_parser("c3scale")
    c3.add_argument("--track", required=True)
    c3.add_argument("--alpha", type=float, required=True)
    c3.add_argument("--radii", default="3e-4,1e-3,3e-3,1e-2,3e-2")
    c3.add_argument("--qmut", choices=["no_qref"])
    c3.add_argument("--out", required=True)
    r = sub.add_parser("report")
    r.add_argument("--tracks", required=True)
    r.add_argument("--out")
    p = sub.add_parser("parts")
    p.add_argument("--track", required=True)
    p.add_argument("--alpha", type=float, required=True)
    p.add_argument("--box", choices=["yes", "no"], required=True)
    p.add_argument("--tols", default="1e-10,1e-12")
    p.add_argument("--record-in")
    p.add_argument("--mutate", choices=STAR_MUT)
    p.add_argument("--qmut", choices=["no_qref", "ray_real", "no_V"])
    p.add_argument("--out", required=True)
    pl = sub.add_parser("plan")
    pl.add_argument("--tracks", required=True)
    pl.add_argument("--out")
    v = sub.add_parser("verdict")
    v.add_argument("--records", required=True)
    v.add_argument("--mutate", choices=C.VERD_MUT)
    v.add_argument("--out")
    q = sub.add_parser("qcheck")
    q.add_argument("--alpha", type=float, default=1.30)
    q.add_argument("--mutate", choices=["q_short", "no_V"])
    q.add_argument("--out")
    st = sub.add_parser("steps")
    st.add_argument("--mutate", choices=["no_progress"])
    s = sub.add_parser("selftest")
    s.add_argument("--mutate", choices=["waive_all", "no_waive"])
    y = sub.add_parser("synth")
    y.add_argument("--mutate", choices=list(SYNTH_TARGET))
    y.add_argument("--out")
    p3 = sub.add_parser("p3")
    p3.add_argument("--mutate", choices=["p3_shift"])
    p3.add_argument("--alphas", default="1.3,1.1")
    p3.add_argument("--out")
    a = ap.parse_args()
    if a.cmd in ("track", "parts", "qcheck", "p3", "c3scale") and os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(RAW, "stars552", "snap")):
        ap.error(f"CP_SNAP must be {RAW}/stars552/snap; it is {CP.SNAP}")
    if a.cmd == "verdict":
        install(None)
        return C.cmd_verdict(a)
    return {"track": cmd_track, "report": cmd_report, "parts": cmd_parts, "plan": cmd_plan, "qcheck": cmd_qcheck, "selftest": cmd_selftest, "c3scale": cmd_c3scale, "synth": cmd_synth, "p3": cmd_p3, "steps": cmd_steps}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
