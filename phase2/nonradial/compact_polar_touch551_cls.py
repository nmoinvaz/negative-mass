"""
#551 step 2: the class of c03 (l = 3, even parity) at 4-decimal stars alpha_0 in [1.175, 1.20] under a rule on the root, not on |D|.

Per star (record runs/star_<alpha>.json):
  root      #518's compass from the neighbor's root, then #502's secant at rtol 1e-12 (the #549 needle polish); R1: converged and last step <= 1e-10
  variants  #502's 8 variants at the root (T.run_variants); R2: each converged with last step <= 1e-10, all on one side of Re s = 0 with the base,
            spread <= 1e-8 and spread < |Re s| / 10 (the sign is resolved)
  ring      winding of D on a ring of radius 1e-8 about the root, rtol 1e-10 and 1e-12; R3: +1 at both
  box       winding of D around the boxes R (Re s in [0, 1e-7]) and L ([-1e-7, 0]), Im s within 1e-7 of the root, rtol 1e-10 and 1e-12; R4: integers (1e-6),
            steps <= pi/3, equal at both tolerances, (R, L) = (1, 0) or (0, 1)
  class     R5: the class of the root's Re s and of the box counts agree. All of R1..R5 -> growing (Re s > 0) or decaying; otherwise undetermined.
|D| <= 1e-8 is recorded, not used.

Commands (bars and mutations: I551-rpi5/README.md, part 2; exit status 1 on a failed check, and for a mutation run when the named check fires):
  star     --alpha A (--from518 | --prev-json J | --hist-from J1,J2,..) [--parts root,variants,ring,box] [--record-in J2] [--mutate=...] --out O
           --record-in J2 --parts route2,variants,ring,box   the secant from J2's compass candidate when its verify ring rejected it (README amendment 3)
  verdict  --records a.json,b.json,... [--mutate=...] --out O
  plant2   --record star_1.2000.json [--mutate=r2_nocenter]   route 2 from offsets 3e-9 .. 3e-8 of a known root (README amendment 4)
  plant3   [--mutate=p3_registered|p3_shift] [--skip-real] --out O   the needle secant on a planted needle and on three known roots (README amendment 6)
  synth    [--mutate=...] --out O          planted zeros at Re s = +-1e-13 .. 1e-9 through the same ring, box, secant and decide code
--mutate=  (star) ring_shift ring_conj box_shift box_conj box_coarse box_n4    (verdict) root_last root_far variant_shift cls_flip sign_flip count_split    (synth) synth_mirror synth_jitter synth_nospread synth_noisyroot synth_offsetroot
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
import numpy as np  # noqa: E402
import compact_polar_follow518 as M  # noqa: E402
sys.argv = _argv

F, T, CP, K, Z, say = M.F, M.T, M.CP, M.K, M.Z, M.say
RAW = os.environ.get("R518", os.path.expanduser("~/Source/negative-mass-raw/I551-rpi5"))
RAW518 = os.environ.get("I518RAW", os.path.expanduser("~/Source/negative-mass-raw/I518-rpi5"))
L = 3
TOLS = (1e-10, 1e-12)
FIRST_R = 1e-6                    # a star started from #518's stored root: the root stays within this of it
BAR_LAST = T.BAR_STEP              # 1e-10: last secant step of an accepted root (no |D| bar)
BAR_SPREAD = T.BAR_SPREAD          # 1e-8
SIGN_FRAC = 10.0                   # the sign is resolved if the spread over the 8 is below |Re s| / 10
RING_R, BOX_HALF, BOX_STEP, BOX_INT = M.R_VERIFY, M.BOX_HALF, M.BOX_STEP, M.BOX_INT
WIN_FRAC, WIN_CAP = 0.97, 0.58     # as #518's c03-down track
CHECKS = ("R1", "R2", "R3", "R4", "R5")
TARGET = {"root_last": "R1", "root_far": "R1", "variant_shift": "R2", "cls_flip": "R5", "sign_flip": "R5", "count_split": "R4", "ring_shift": "R3", "ring_conj": "R3", "box_shift": "R4", "box_conj": "R4", "box_coarse": "R4", "box_n4": "R4", "r2_nocenter": "R1"}
STAR_MUT = ("ring_shift", "ring_conj", "box_shift", "box_conj", "box_coarse", "box_n4", "r2_nocenter")
VERD_MUT = ("root_last", "root_far", "variant_shift", "cls_flip", "sign_flip", "count_split")


def cx(v):
    return complex(v[0], v[1])


def sgn(x):
    return 1 if x > 0 else -1 if x < 0 else 0


# ---------------------------------------------------------------------------------------------------------------
# the parts of a star, on any D (a callable) so that `synth` runs the same code
# ---------------------------------------------------------------------------------------------------------------
def ring_part(D, zc, mutate):
    c = zc + (3e-8 if mutate == "ring_shift" else 0.0)                 # a ring moved off the zero (R3 must fire)
    d = [D(x) for x in K.ring(c, RING_R, M.RING_K, 0.1)]
    d = [x.conjugate() for x in d] if mutate == "ring_conj" else d
    return dict(wind=K.winding(d), dmin=float(min(abs(x) for x in d)), dmax=float(max(abs(x) for x in d)))


def box_part(D, zc, mutate):
    out = {}
    Dm = (lambda s: D(s).conjugate()) if mutate == "box_conj" else D
    for side in "RL":
        re0, re1, im0, im1 = M.box_edges(side, zc, BOX_HALF, "box_shift" if mutate == "box_shift" else None)
        # box_coarse alone is silent in a tiny box: the base grid (n0 = 8, steps <= pi/4) is already below pi/3; n0 = 4 gives pi/2
        kw = dict(n0=4, max_dphi=3.0) if mutate == "box_n4" else dict(max_dphi=3.0 if mutate == "box_coarse" else BOX_STEP)
        cnt, smp, mx, passes = K.box_winding(Dm, re0, re1, im0, im1, **kw)
        out[side] = dict(count=cnt, n=len(smp), max_step=mx, passes=passes, dmin=float(min(abs(d) for _, d in smp)))
    return out


def decide(rec, mutate=None):
    """R1..R5 on a record; returns (class, [(id, ok, message)])"""
    z = cx(rec["root"]["s"])
    re = -z.real if mutate == "sign_flip" else z.real
    ck = []
    last = 1e-8 if mutate == "root_last" else rec["root"]["last"]                # a root whose last secant step is 1e-8
    lim = rec["root"].get("r1", float("inf"))
    dist = abs(z - cx(rec["root"]["start"])) if "start" in rec["root"] else 0.0
    dist = 3 * lim if mutate == "root_far" else dist                              # a root three start-radii from the start (another zero)
    ck.append(("R1", bool(rec["root"]["status"] == "converged" and last <= BAR_LAST and dist <= lim),
               f"status {rec['root']['status']}, last step {last:.1e} (bar {BAR_LAST:g}), {dist:.2e} from the start (within {lim:.1e})"
               + (f"; route 2, {rec['root']['d_compass']:.1e} from the rejected compass candidate" if rec["root"].get("route") == 2 else "")))
    vs = [dict(v) for v in rec.get("variants", [])]
    if mutate == "variant_shift" and vs:                                # one variant root 3e-8 off the base
        vs[0]["s"] = [vs[0]["s"][0] + 3e-8, vs[0]["s"][1]]
    spread = max((abs(cx(v["s"]) - z) for v in vs), default=float("inf"))
    sides = {sgn(re)} | {sgn(v["s"][0]) for v in vs}
    vlast = max((v["last"] for v in vs), default=float("inf"))
    res = spread < abs(re) / SIGN_FRAC
    ck.append(("R2", bool(len(vs) == 8 and vlast <= BAR_LAST and spread <= BAR_SPREAD and len(sides) == 1 and 0 not in sides and res),
               f"{len(vs)} variants, last step <= {vlast:.1e}, spread {spread:.2e} (bar {BAR_SPREAD:g}; resolved if < |Re s| / {SIGN_FRAC:g} = {abs(re) / SIGN_FRAC:.2e}: {res}), sides {sorted(sides)}"))
    rg = rec.get("ring", {})
    w = {t: rg.get(f"{t:g}", {}).get("wind", float("nan")) for t in TOLS}
    ck.append(("R3", all(abs(w[t] - 1) < 1e-9 for t in TOLS), "ring winding " + ", ".join(f"{w[t]:+.6f} at {t:g}" for t in TOLS)))
    bx = rec.get("box", {})
    cnt = {t: {s: bx.get(f"{t:g}", {}).get(s, {}).get("count", float("nan")) for s in "RL"} for t in TOLS}
    if mutate == "count_split":                                        # the 1e-12 box count differs from the 1e-10 one
        cnt[TOLS[1]]["R"] = cnt[TOLS[1]]["R"] + 1
    mx = max((bx.get(f"{t:g}", {}).get(s, {}).get("max_step", float("inf")) for t in TOLS for s in "RL"), default=float("inf"))
    fin = all(math.isfinite(cnt[t][s]) for t in TOLS for s in "RL")
    ints = fin and all(abs(cnt[t][s] - round(cnt[t][s])) <= BOX_INT for t in TOLS for s in "RL")
    same = fin and all(abs(cnt[TOLS[0]][s] - cnt[TOLS[1]][s]) <= BOX_INT for s in "RL")
    rl = (round(cnt[TOLS[0]]["R"]), round(cnt[TOLS[0]]["L"])) if ints else None
    ck.append(("R4", bool(ints and same and mx <= BOX_STEP + 1e-9 and rl in ((1, 0), (0, 1))),
               "box (R, L) " + ", ".join(f"({cnt[t]['R']:+.4f}, {cnt[t]['L']:+.4f}) at {t:g}" for t in TOLS) + f", max step {mx:.3f} rad"))
    c_root = "growing" if re > 0 else "decaying" if re < 0 else "none"
    c_root = {"growing": "decaying", "decaying": "growing"}.get(c_root, c_root) if mutate == "cls_flip" else c_root
    c_box = "growing" if rl == (1, 0) else "decaying" if rl == (0, 1) else "none"
    ck.append(("R5", c_root == c_box and c_root != "none", f"class of the root {c_root}, of the boxes {c_box}"))
    return (c_root if all(c[1] for c in ck) else "undetermined"), ck


# ---------------------------------------------------------------------------------------------------------------
# star
# ---------------------------------------------------------------------------------------------------------------
ROUTE3_STEP = 1e-10                                   # second point of the secant: the zero is a needle about 4e-10 wide (README amendment 6)
SECANT_REG = Z.secant                                 # #366's secant as it stands


def needle_secant(P, s0, tol=1e-14, nmax=40, step=None):
    """#366's iteration with the second point at s0 + step s0/|s0| instead of s0 (1 + 1e-6), which lies on the plateau of a needle zero"""
    step = ROUTE3_STEP if step is None else step
    z0, z1 = s0, s0 + step * s0 / abs(s0)
    f0, f1 = P.D(z0), P.D(z1)
    for _ in range(nmax):
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0, z1 = z1, f1, z2
        f1 = P.D(z1)
        if abs(z1 - z0) < tol:
            break
    return z1, abs(f1)


def use_route3(on=True):
    Z.secant = needle_secant if on else SECANT_REG    # F.secant_fine and T.find_root both call Z.secant


STORED518 = ("track_c03_down.json", "track_c03_dip1.json")          # dip1: #518's one-star run at 1.1875 (secant converged, rejected there on |D| only)


def stored_root(al):
    for f in STORED518:
        tr = json.load(open(os.path.join(RAW518, "runs", f)))
        for x in tr["stars"] + tr["attempts"]:
            if abs(x["alpha"] - al) < 1e-9 and x.get("status") == "converged":
                return cx(x["s"]), x
    raise SystemExit(f"no converged root of #518 at alpha_0 = {al}")


def hist_from(files):
    """the accepted roots of earlier records of this task, in the order given (the last is the nearest, as M.r1_of reads it)"""
    out = []
    for f in files:
        r = json.load(open(f))
        if r["root"]["status"] != "converged" or r["root"]["last"] > BAR_LAST:
            raise SystemExit(f"{f}: its root does not pass R1's own conditions, not a history point")
        out.append((round(r["alpha"], 4), cx(r["root"]["s"])))
    return out


def problem_of(al, rtol):
    F.ensure_star(al)
    st, ac = CP.make_star(F.spec_of(al, None), 1e-10)
    T.FOLLOW = F.follow_of(al)
    ident = T.star_identity(al, st, ac)
    return CP.problem(st, L, rtol=rtol, phi_cut=CP.PHICUT), ident


def recenter(al, zc, mutate=None):
    """route 2: the order-0 estimate of the verify ring about a rejected compass candidate becomes the center, and the verify ring about
    it must pass #518's bars (winding +1, order-0 shift <= BAR_C). Returns (ok, z1, info)."""
    Pc, _ = problem_of(al, M.RTOL_C)

    def ring_fit(zz):
        p = K.ring(zz, M.R_VERIFY, M.RING_K, 0.1)
        d = [Pc.D(x) for x in p]
        return K.fit(np.array(p), np.array(d), zz, 0, scale=M.R_VERIFY), K.winding(d)
    f0, w0 = ring_fit(zc)
    z1 = zc if mutate == "r2_nocenter" else f0["z"]                     # the mutation keeps the rejected center
    f1, w1 = ring_fit(z1) if mutate != "r2_nocenter" else (f0, w0)
    ok = bool(abs(w1 - 1) < 1e-9 and abs(f1["z"] - z1) <= M.BAR_C)
    return ok, z1, dict(wind0=float(w0), shift0=float(abs(f0["z"] - zc)), wind1=float(w1), shift1=float(abs(f1["z"] - z1)))


def route2_root(al, zc, limit, mutate=None):
    """recenter, then the secant (M.attempt with first=True: no compass) when the re-centered verify ring passes. Returns M.attempt's record, or a
    status `compass` record at the re-centered point."""
    ok, z1, info = recenter(al, zc, mutate)
    say(f"    route 2: verify ring about the candidate: winding {info['wind0']:+.0f} shift {info['shift0']:.2e}; re-centered: winding {info['wind1']:+.0f} shift {info['shift1']:.2e} "
        f"(bars: winding +1, shift <= {M.BAR_C:g})  {'ok' if ok else 'FAIL'}")
    if not ok:
        return dict(status="compass", s=[z1.real, z1.imag], absD=float("inf"), last=float("inf"), nD=0, r_m=float("nan"), sec=0.0, d_compass=None, route2=info)
    r = M.attempt(L, al, z1, None, None, limit, True, FIRST_R, WIN_FRAC, WIN_CAP)
    r["route2"] = info
    return r


def cmd_star(a):
    al = round(a.alpha, 4)
    parts = a.parts.split(",")
    tols = tuple(float(x) for x in a.tols.split(","))
    out = a.out
    if a.record_in:
        rec = json.load(open(a.record_in))
        rec["mutate"] = a.mutate
        rec["parts_rerun"] = parts
    else:
        rec = dict(alpha=al, mutate=a.mutate, parts_rerun=parts, seconds={})
    save = lambda: json.dump(rec, open(out, "w"), indent=1)
    t_all = time.time()
    if a.route3:
        use_route3()
        rec["route3"] = dict(step=ROUTE3_STEP, parts=parts)
    if "root" in parts:
        t0 = time.time()
        if a.from518:
            s0, x = stored_root(al)
            hist, s_prev, first, r1 = [], s0, True, M.R1_MIN
            say(f"alpha_0 = {al:.4f}: start from #518's stored root {s0.real:+.10e} {s0.imag:+.12e}i")
        else:
            if a.hist_from:
                hist = hist_from(a.hist_from.split(","))
            else:
                pj = json.load(open(a.prev_json))
                hist = [(h[0], cx(h[1])) for h in pj["hist"]]
            s_prev = hist[-1][1]
            s0 = M.predict(hist, al, None)
            first = False
            r1 = a.r1 or M.r1_of(s0, s_prev, False, types.SimpleNamespace(r1_first=M.R1_MIN))
            say(f"alpha_0 = {al:.4f}: start from {hist[-1][0]:.4f}'s root, predicted {s0.real:+.10e} {s0.imag:+.12e}i, compass r1 {r1:.1e}")
        r = M.attempt(L, al, s0, None, None, a.limit, first, r1, WIN_FRAC, WIN_CAP)
        z = cx(r["s"])
        rec["spec"], rec["ident"] = r["spec"], r["ident"]
        rec["root"] = dict(s=r["s"], status=r["status"], last=r["last"], absD=r["absD"], n=r["nD"], r_m=r["r_m"], compass_ok=bool(r["compass"].get("ok")), d_compass=r["d_compass"],
                           c3_rms_deg=[math.degrees(s["rms"]) for s in r["compass"].get("stages", [])], start=[s0.real, s0.imag], first=first, sec=r["sec"],
                           r1=FIRST_R if first else r1)
        rec["hist"] = [[h[0], [h[1].real, h[1].imag]] for h in hist] + ([[al, r["s"]]] if r["status"] == "converged" and r["last"] <= BAR_LAST else [])
        say(f"  root: s = {z.real:+.12e} {z.imag:+.14e}i  status {r['status']}  last step {r['last']:.1e}  |D| {r['absD']:.1e} (recorded, not used)  evals {r['nD']}  compass ok {rec['root']['compass_ok']}  ({time.time() - t0:.0f} s)")
        rec["seconds"]["root"] = time.time() - t0
        save()
    elif "route2" in parts:                                              # the secant from a compass candidate the verify ring rejected
        t0 = time.time()
        old = rec["root"]
        if old["status"] != "compass":
            raise SystemExit(f"route 2 needs a record whose compass verify rejected the candidate, not status {old['status']}")
        s0c = cx(old["s"])
        say(f"alpha_0 = {al:.4f}: route 2 from the rejected candidate {s0c.real:+.10e} {s0c.imag:+.12e}i")
        r = route2_root(al, s0c, a.limit, a.mutate)
        z = cx(r["s"])
        rec["root"] = dict(s=r["s"], status=r["status"], last=r["last"], absD=r["absD"], n=r["nD"], r_m=r["r_m"], compass_ok=False, d_compass=r["d_compass"],
                           c3_rms_deg=old.get("c3_rms_deg"), start=old["start"], first=False, sec=r["sec"], r1=old["r1"], route=2, candidate=old["s"], route2=r["route2"])
        rec["hist"] = list(rec["hist"]) + ([[al, r["s"]]] if r["status"] == "converged" and r["last"] <= BAR_LAST else [])
        say(f"  root: s = {z.real:+.12e} {z.imag:+.14e}i  status {r['status']}  last step {r['last']:.1e}  |D| {r['absD']:.1e} (recorded, not used)  evals {r['nD']}  "
            f"{abs(z - s0c):.2e} from the candidate  ({time.time() - t0:.0f} s)")
        rec["seconds"]["route2"] = time.time() - t0
        save()
    if rec["root"]["status"] != "converged" or rec["root"]["last"] > BAR_LAST:          # R1 fails: variants, ring and box about a non-root add nothing
        say("  no root: the other parts are skipped")
    else:
        z = cx(rec["root"]["s"])
        if "variants" in parts:
            t0 = time.time()
            F.ensure_star(al)
            T.FOLLOW = F.follow_of(al)
            if a.route3 and rec.get("variants") and "variants_registered" not in rec:
                rec["variants_registered"] = rec["variants"]                # the registered secant's variants stay in the record
            vs, done = F.limited(lambda: T.run_variants(rec["spec"], L, z, None), a.limit)
            rec["variants"] = vs if done else []
            rec["variants_done"] = bool(done)
            sp = max((abs(cx(v["s"]) - z) for v in vs), default=float("nan")) if done else float("nan")
            say(f"  variants: spread over the 8 {sp:.2e}  ({time.time() - t0:.0f} s)")
            rec["seconds"]["variants"] = time.time() - t0
            save()
        for part, fn in (("ring", ring_part), ("box", box_part)):
            if part not in parts:
                continue
            t0 = time.time()
            rec.setdefault(part, {})
            for tol in tols:
                P, _ = problem_of(al, tol)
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
    failed = [c[0] for c in ck if not c[1]]
    if a.mutate:                                                        # a mutation run exits 1 when the named check fires
        tgt = TARGET[a.mutate]
        fired = tgt in [c[0] for c in ck if not c[1]]
        say(f"mutation {a.mutate}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 1 if failed else 0


# ---------------------------------------------------------------------------------------------------------------
# verdict
# ---------------------------------------------------------------------------------------------------------------
def cmd_verdict(a):
    recs = sorted((json.load(open(p)) for p in a.records.split(",")), key=lambda r: r["alpha"])
    rows = []
    for r in recs:
        cls, ck = decide(r, a.mutate)
        z = cx(r["root"]["s"])
        rows.append(dict(alpha=r["alpha"], s=[z.real, z.imag], cls=cls, checks=[dict(id=c[0], ok=c[1], msg=c[2]) for c in ck], rec=r))
        say(f"alpha_0 = {r['alpha']:.4f}: Re s {z.real:+.4e}  Im s {z.imag:.10f}  class {cls}" + ("" if cls != "undetermined" else "  (failed: " + ", ".join(c[0] for c in ck if not c[1]) + ")"))
        for cid, ok, msg in ck:
            say(f"    {'PASS' if ok else 'FAIL'} {cid}: {msg}")
    det = [r for r in rows if r["cls"] in ("growing", "decaying")]
    brackets = []
    for u, v in zip(det, det[1:]):
        if u["cls"] != v["cls"]:
            brackets.append(dict(lo=u["alpha"], hi=v["alpha"], between_undetermined=[r["alpha"] for r in rows if u["alpha"] < r["alpha"] < v["alpha"]],
                                 counts={str(x["alpha"]): {t: {s: x["rec"]["box"][t][s]["count"] for s in "RL"} for t in x["rec"]["box"]} for x in (u, v)}))
    for b in brackets:
        say(f"BRACKET ({b['lo']:.4f}, {b['hi']:.4f}) Re s changes sign; box counts {json.dumps(b['counts'])}; undetermined between: {b['between_undetermined']}")
    if not brackets:
        say("no bracket: " + ("no two classified stars of opposite class" if len(det) > 1 else "fewer than two classified stars"))
    nm = {k: sum(1 for r in rows if r["cls"] == k) for k in ("growing", "decaying", "undetermined")}
    say(f"{len(rows)} stars: {nm['growing']} growing, {nm['decaying']} decaying, {nm['undetermined']} undetermined; classified Re s min {min((r['s'][0] for r in det), default=float('nan')):+.3e}")
    res = dict(mutate=a.mutate, rows=[{k: v for k, v in r.items() if k != "rec"} for r in rows], brackets=brackets, counts=nm)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)
    if a.mutate:                                                        # a mutation run exits 1 when the named check fires on some star
        tgt = TARGET[a.mutate]
        fired = [r["alpha"] for r in rows if not next(c for c in r["checks"] if c["id"] == tgt)["ok"]]
        say(f"mutation {a.mutate}: {tgt} {'FAILS at ' + str(fired) if fired else 'did not fire'}")
        return 1 if fired else 0
    return 0


# ---------------------------------------------------------------------------------------------------------------
# route 2 on a known root
# ---------------------------------------------------------------------------------------------------------------
def cmd_plant2(a):
    """route 2 from a candidate placed at known offsets from a star's accepted root (a root found from another start, with its variants, ring
    and boxes): it must return that root. P2: from the offsets <= 1e-8 (both directions) the root within 1e-10 with last step <= 1e-10."""
    rec0 = json.load(open(a.record))
    al, z0 = round(rec0["alpha"], 4), cx(rec0["root"]["s"])
    rows = []
    for dl in (3e-9, 1e-8, 3e-8):
        for u, nm in ((1.0, "+Re"), (-1j, "-Im")):
            t0 = time.time()
            r = route2_root(al, z0 + dl * u, a.limit, a.mutate)
            err = abs(cx(r["s"]) - z0) if r["status"] == "converged" else float("inf")
            ok = bool(r["status"] == "converged" and r["last"] <= BAR_LAST and err <= 1e-10)
            rows.append(dict(delta=dl, dir=nm, ok=ok, status=r["status"], last=r["last"], err=err, route2=r["route2"], seconds=time.time() - t0))
            say(f"  offset {dl:.0e} {nm}: status {r['status']}  last step {r['last']:.1e}  root error {err:.2e}  {'PASS' if ok else 'FAIL'}  ({time.time() - t0:.0f} s)")
    must = [r for r in rows if r["delta"] <= 1e-8]
    p2 = all(r["ok"] for r in must)
    rep = [r for r in rows if r["delta"] > 1e-8]
    say(f"{'PASS' if p2 else 'FAIL'}  P2 route 2 returns the known root from the offsets <= 1e-8: {sum(r['ok'] for r in must)} of {len(must)}; "
        f"offset 3e-8 (reported, no bar): {sum(r['ok'] for r in rep)} of {len(rep)}")
    if a.out:
        json.dump(dict(mutate=a.mutate, alpha=al, root=[z0.real, z0.imag], rows=rows, P2=p2), open(a.out, "w"), indent=1)
    if a.mutate:
        say(f"mutation {a.mutate}: P2 {'FAILS (fired)' if not p2 else 'did not fire'}")
        return 0 if p2 else 1
    return 0 if p2 else 1


# ---------------------------------------------------------------------------------------------------------------
# route 3 (needle secant) on planted and known zeros
# ---------------------------------------------------------------------------------------------------------------
class Needle:
    """D = K u / sqrt(1 + |u|^2), u = (z - p) / w, plus complex Gaussian noise of relative level `noise` (K) per evaluation; logs the points"""

    def __init__(self, p, w, K, noise, seed):
        self.p, self.w, self.K, self.noise, self.rng, self.log = p, w, K, noise, random.Random(seed), []

    def D(self, z):
        self.log.append(z)
        u = (z - self.p) / self.w
        g = complex(self.rng.gauss(0, 1), self.rng.gauss(0, 1)) / math.sqrt(2)
        return self.K * (u / math.sqrt(1 + abs(u) ** 2) + self.noise * g)


P3_P = complex(6.1e-13, 0.4785508589688)
P3_W, P3_K, P3_NOISE = 4e-10, 5.1e-3, 3e-5            # width and plateau read off #551's 1.1812 trace (|D| 3.1e-7 at 2.3e-14 from the root, 5.1e-3 at 4e-7)
P3_OFFSETS = (1e-12, 1e-11, 1e-10, 1e-9)
P3_BAR_OFF = 1e-10                                    # offsets up to this must recover the plant
P3_BAR_ERR = 1e-12


def cmd_plant3(a):
    sec = SECANT_REG if a.mutate == "p3_registered" else needle_secant
    rowsA = []
    for dl in P3_OFFSETS:
        for u, nm in ((1.0, "+Re"), (-1j, "-Im")):
            for seed in range(3):
                W = Needle(P3_P, P3_W, P3_K, P3_NOISE, 5510 + seed)
                try:
                    z, _ = sec(W, P3_P + dl * u, nmax=40)
                    err = abs(z - P3_P)
                    last = abs(W.log[-1] - W.log[-2])
                except (ArithmeticError, ValueError, RuntimeError):         # a failed iteration is a failed run
                    err, last = float("inf"), float("inf")
                ok = bool(err <= P3_BAR_ERR and last <= BAR_LAST)
                rowsA.append(dict(delta=dl, dir=nm, seed=seed, err=float(err), last=float(last), evals=len(W.log), ok=ok))
    must = [r for r in rowsA if r["delta"] <= P3_BAR_OFF]
    ok_a = all(r["ok"] for r in must)
    rep_ = [r for r in rowsA if r["delta"] > P3_BAR_OFF]
    say(f"{'PASS' if ok_a else 'FAIL'}  P3a planted needle (w {P3_W:g}, K {P3_K:g}, noise {P3_NOISE:g} K): {sum(r['ok'] for r in must)} of {len(must)} runs from offsets <= "
        f"{P3_BAR_OFF:g} within {P3_BAR_ERR:g} of the plant with last step <= {BAR_LAST:g}; offset 1e-9 (reported, no bar): {sum(r['ok'] for r in rep_)} of {len(rep_)}")
    rowsB, ok_b = [], True
    if not a.skip_real:
        use_route3(True)
        for al in (1.2000, 1.1875, 1.1750):
            rec0 = json.load(open(os.path.join(RAW, "runs", f"star_{al:.4f}.json")))
            z0 = cx(rec0["root"]["s"])
            known = z0 + (1e-9 if a.mutate == "p3_shift" else 0.0)
            P, _ = problem_of(al, 1e-12)
            for dl, u, nm in ((1e-11, 1.0, "+Re"), (1e-11, -1j, "-Im")):
                t0 = time.time()
                r = F.secant_fine(P, z0 + dl * u, None, 40, F.LIMIT)
                err = abs(r["s"] - known) if r["status"] == "converged" else float("inf")
                ok = bool(r["status"] == "converged" and err <= P3_BAR_ERR and r["last"] <= BAR_LAST)
                ok_b = ok_b and ok
                rowsB.append(dict(alpha=al, delta=dl, dir=nm, status=r["status"], err=float(err), last=float(r["last"]), evals=r["n"], ok=ok, seconds=time.time() - t0))
                say(f"  P3b alpha_0 {al:.4f} offset {dl:.0e} {nm}: {r['status']}  root error {err:.2e}  last step {r['last']:.1e}  evals {r['n']}  "
                    f"{'ok' if ok else 'FAIL'}  ({time.time() - t0:.0f} s)")
        use_route3(False)
        say(f"{'PASS' if ok_b else 'FAIL'}  P3b the needle secant returns the roots of the registered route from 1e-11 offsets within {P3_BAR_ERR:g}: "
            f"{sum(r['ok'] for r in rowsB)} of {len(rowsB)}")
    allok = ok_a and ok_b
    if a.out:
        json.dump(dict(mutate=a.mutate, P3a=ok_a, P3b=ok_b, rowsA=rowsA, rowsB=rowsB), open(a.out, "w"), indent=1)
    if a.mutate:
        say(f"mutation {a.mutate}: P3 {'FAILS (fired)' if not allok else 'did not fire'}")
    return 0 if allok else 1


# ---------------------------------------------------------------------------------------------------------------
# planted zeros through the same code
# ---------------------------------------------------------------------------------------------------------------
class Logged:
    """a D with the log of its evaluations, for the last secant step"""
    def __init__(self, f):
        self.f, self.log = f, []

    def D(self, s):
        v = self.f(s)
        self.log.append(s)
        return v


def synth_root(f, s0):
    """#366's secant on a planted D; returns (root, last step, status)"""
    W = Logged(f)
    try:
        z, _ = Z.secant(W, s0)
    except (ArithmeticError, ValueError):
        return s0, float("inf"), "error"
    return z, float(abs(W.log[-1] - W.log[-2])), "converged"


SYNTH_TARGET = {"synth_mirror": "S1", "synth_jitter": "S2", "synth_nospread": "S3", "synth_noisyroot": "S4", "synth_offsetroot": "S4"}
SYNTH_RE = [1e-9, 1e-10, 1e-11, 3e-12, 1e-12, 3e-13, 1e-13]
SYNTH_REPEAT = 3
SYNTH_NOISE = 6e-6                  # relative noise of a ring or box evaluation, as #518's planted compass; the root finder sees the same D without noise
SYNTH_JITTER = 1e-13                # the spread of the variant roots about the plant
SYNTH_BAR_RESOLVED = 1e-11          # |Re p| at and above which the class must be the planted sign
SYNTH_BAR_UNRES = 3e-13             # |Re p| at and below which the star must be undetermined (the jitter is 1e-13 per axis)


def cmd_synth(a):
    rng = random.Random(5510)
    rows = []
    for rep in range(SYNTH_REPEAT):
        for kind in ("holomorphic", "cone"):
            for sgn_ in (1, -1):
                for mag in SYNTH_RE:
                    p = complex(sgn_ * mag, 0.4864 + 0.003 * rng.uniform(-1, 1))
                    truth = complex(-p.real, p.imag) if a.mutate == "synth_mirror" else p      # the zero on the other side of Re s = 0 than the claim
                    c, ph = complex(rng.uniform(-150, 150), rng.uniform(-150, 150)), rng.uniform(-math.pi, math.pi)
                    clean = lambda q: M.synth_functions(q, c, ph, 1e-6, 0.0, rng)[kind]
                    noisy = lambda q: M.synth_functions(q, c, ph, 1e-6, SYNTH_NOISE, rng)[kind]
                    s0 = p + 3e-10 * cmath.exp(1j * rng.uniform(0, 2 * math.pi))
                    f_root = noisy(truth) if a.mutate == "synth_noisyroot" else clean(truth)      # multiplicative noise leaves the zero in place: this mutation does not fire S4
                    if a.mutate == "synth_offsetroot":                                         # the root finder on D + 1e-10: the zero moves by 1e-10 / slope
                        f_root = (lambda g: (lambda x: g(x) + 1e-10))(f_root)
                    z, last, st = synth_root(f_root, s0)
                    rec = dict(alpha=0.0, seconds={}, hist=[], root=dict(s=[z.real, z.imag], status=st, last=last))
                    vs = []
                    for j in range(8):
                        pj = truth + (1e-9 if a.mutate == "synth_jitter" else SYNTH_JITTER) * complex(rng.gauss(0, 1), rng.gauss(0, 1))
                        zj, lj, sj = synth_root(clean(pj), s0)
                        vs.append(dict(s=[zj.real, zj.imag], last=lj if sj == "converged" else float("inf")))
                    if a.mutate == "synth_nospread":                                            # the resolution rule defeated: no spread among the variants
                        vs = [dict(s=[z.real, z.imag], last=last) for _ in vs]
                    rec["variants"] = vs
                    Dn = noisy(truth)
                    rec["ring"] = {f"{t:g}": ring_part(Dn, z, None) for t in TOLS}
                    rec["box"] = {f"{t:g}": box_part(Dn, z, None) for t in TOLS}
                    cls, ck = decide(rec, None)
                    want = "growing" if p.real > 0 else "decaying"
                    ok_sign = cls in (want, "undetermined")
                    ok_res = (cls == want) if mag >= SYNTH_BAR_RESOLVED else True
                    ok_unres = (cls == "undetermined") if mag <= SYNTH_BAR_UNRES else True
                    rows.append(dict(rep=rep, kind=kind, re=p.real, cls=cls, want=want, found_re=z.real, err=float(abs(z - truth)), ok_sign=bool(ok_sign), ok_res=bool(ok_res),
                                     ok_unres=bool(ok_unres), failed=[x[0] for x in ck if not x[1]]))
                    say(f"synth {rep} {kind:11s} Re p {p.real:+.1e}: root error {abs(z - truth):.1e}  class {cls:12s} (planted {want})  failed {rows[-1]['failed']}  "
                        f"{'PASS' if ok_sign and ok_res and ok_unres else 'FAIL'}")
    n = len(rows)
    rec_err = [r["err"] for r in rows if abs(r["re"]) >= SYNTH_BAR_RESOLVED]
    checks = [("S1 never the wrong sign", all(r["ok_sign"] for r in rows), f"{sum(r['ok_sign'] for r in rows)} of {n}"),
              ("S2 the planted sign at |Re p| >= %g" % SYNTH_BAR_RESOLVED, all(r["ok_res"] for r in rows), f"{sum(r['ok_res'] for r in rows)} of {n}"),
              ("S3 undetermined at |Re p| <= %g (jitter %g)" % (SYNTH_BAR_UNRES, SYNTH_JITTER), all(r["ok_unres"] for r in rows), f"{sum(r['ok_unres'] for r in rows)} of {n}"),
              ("S4 root recovered to 1e-12 where |Re p| >= %g" % SYNTH_BAR_RESOLVED, bool(rec_err) and max(rec_err) <= 1e-12, f"max {max(rec_err):.1e} over {len(rec_err)}")]
    for cid, ok, msg in checks:
        say(f"{'PASS' if ok else 'FAIL'}  {cid}: {msg}")
    if a.out:
        json.dump(dict(mutate=a.mutate, rows=rows, checks=[dict(id=c[0], ok=c[1], msg=c[2]) for c in checks]), open(a.out, "w"), indent=1)
    if a.mutate:
        tgt = SYNTH_TARGET[a.mutate]
        fired = next(c for c in checks if c[0].startswith(tgt))[1] is False
        say(f"mutation {a.mutate}: {tgt} {'FAILS (fired)' if fired else 'did not fire'}")
        return 1 if fired else 0
    return 1 if any(not c[1] for c in checks) else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("star")
    s.add_argument("--alpha", type=float, required=True)
    g = s.add_mutually_exclusive_group()
    g.add_argument("--from518", action="store_true", help="start from #518's stored root at this alpha_0 (no compass)")
    g.add_argument("--prev-json", help="the previous star's record in the chain")
    g.add_argument("--hist-from", help="comma-separated records whose roots form the history, the nearest last")
    s.add_argument("--r1", type=float, help="compass outer radius (default: the step from the previous root, at least 3e-3)")
    s.add_argument("--parts", default="root,variants,ring,box")
    s.add_argument("--route3", action="store_true", help="the secant's second point at s0 + 1e-10 for the root and the variants (README amendment 6)")
    s.add_argument("--record-in", help="a record whose root is kept; --parts then reruns only the named parts")
    s.add_argument("--tols", default="1e-10,1e-12", help="tolerances of the ring and box parts; a mutation run may name one, the others stay from --record-in")
    s.add_argument("--mutate", choices=STAR_MUT)
    s.add_argument("--limit", type=float, default=1800.0)
    s.add_argument("--out", required=True)
    v = sub.add_parser("verdict")
    v.add_argument("--records", required=True)
    v.add_argument("--mutate", choices=VERD_MUT)
    v.add_argument("--out")
    q = sub.add_parser("plant2")
    q.add_argument("--record", required=True, help="a star record whose root is the known answer")
    q.add_argument("--mutate", choices=("r2_nocenter",))
    q.add_argument("--limit", type=float, default=1800.0)
    q.add_argument("--out")
    q3 = sub.add_parser("plant3")
    q3.add_argument("--mutate", choices=("p3_registered", "p3_shift"))
    q3.add_argument("--skip-real", action="store_true", help="P3a only (no D of a star)")
    q3.add_argument("--out")
    y = sub.add_parser("synth")
    y.add_argument("--mutate", choices=list(SYNTH_TARGET))
    y.add_argument("--out")
    a = ap.parse_args()
    if a.cmd == "star":
        if os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(RAW, "stars551", "snap")):
            ap.error(f"CP_SNAP must be {RAW}/stars551/snap; it is {CP.SNAP}")
        if not (a.from518 or a.prev_json or a.hist_from or a.record_in):
            ap.error("one of --from518, --prev-json, --hist-from, --record-in is needed")
    return {"star": cmd_star, "verdict": cmd_verdict, "synth": cmd_synth, "plant2": cmd_plant2, "plant3": cmd_plant3}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
