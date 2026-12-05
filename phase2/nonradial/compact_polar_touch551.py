"""
#551 step 1: why #518's planted continuation misses C3 (compass stage-1 phase-fit rms <= 0.2 deg) at its 1.25 attempts only.

Hypothesis H_ric. #6's polar_solver.zerilli_q integrates the Riccati equation for q = f Z'/Z inward along the real r axis from an |s|-dependent start. For Re s < 0 the decaying solution
is the inward-dominated one only along a rotated ray, so the real-axis integration leaves it (exp(-2 Re s Dr) amplification of the start error, Dr about 960 at Im s 0.109) and D is not the
analytic continuation: its phase on a ring is rough. q_ref integrates the same equation along r = r_m + t u, u = conj(s)/|s|, where s u = |s| and the inward integration contracts.

Commands (declaration and bars: I551-rpi5/README.md; every check prints PASS or FAIL, the exit status is 1 if one fails):
  qtable     q_prod against q_ref on a table of Re s at two Im s (no D): Q0, Q1, Q2
  c3x        the three planted attempts (failA, failB, pass) with production q and with q_ref: X0, X6, X8
  dose       star 1.25, 9 ring centres from Re s +2e-3 to -2e-2, --which=prod|ref
  dosecheck  X10 from the two dose jsons
  bearing    #6's secant at 1.30, 1.20, 1.175 with production q and with q_ref: B1
  --mutate=  pts_rotate (h rotated against its points), ray_real (u = 1: the production's direction), no_V (the potential dropped from q_ref)
Env: CP_SNAP = $R518/stars551/snap, R518 = the raw folder I551-rpi5; I518RAW = I518-rpi5 (read only).
"""
import argparse
import cmath
import json
import math
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
import compact_polar_follow518 as M  # noqa: E402
sys.argv = _argv

F, T, CP, K, say = M.F, M.T, M.CP, M.K, M.say
RAW = os.environ.get("R518", os.path.expanduser("~/Source/negative-mass-raw/I551-rpi5"))
RAW518 = os.environ.get("I518RAW", os.path.expanduser("~/Source/negative-mass-raw/I518-rpi5"))
L = 3
RTOL_C, RTOL_R = 1e-10, 1e-12
BAR_RMS = 0.2                     # deg, C3's bar
MUTATIONS = ("pts_rotate", "ray_real", "no_V")
RE_TABLE = [2e-2, 1e-2, 1e-3, 1e-5, 0.0, -1e-7, -1e-5, -1e-3, -2e-3, -4e-3, -6e-3, -8e-3, -1e-2, -1.5e-2, -2e-2, -3e-2]
IM_TABLE = [(1.25, 0.109), (1.175, 0.4857)]
DOSE_RE = [2e-3, 0.0, -2e-3, -4e-3, -6e-3, -8e-3, -1e-2, -1.5e-2, -2e-2]
DOSE_IM, DOSE_R, DOSE_OFF = 0.1090, 1e-3, 1.14e-3
ROOTS = {1.30: complex(3.053868383730529e-08, 0.3877696008365418), 1.20: complex(1.8358062355421143e-09, 0.45753219312524174),
         1.175: complex(2.306929044722497e-10, 0.48638141609971397)}       # stored accepted roots, I518-rpi5 runs/track_c03_down.json


def build(al, rtol):
    """star alpha_0 = al and #6's problem at rtol; the star's identity is checked"""
    F.ensure_star(al)
    st, ac = CP.make_star(F.spec_of(al, None), 1e-10)
    T.FOLLOW = F.follow_of(al)
    ident = T.star_identity(al, st, ac)
    if not ident["ok"]:
        raise RuntimeError(f"star identity at {al}: {ident}")
    return CP.problem(st, L, rtol=rtol, phi_cut=CP.PHICUT), st


def q_ref(P, s, tscale=1.0, mutate=None):
    """q = f dZ/dr / Z at r_m of the decaying Zerilli solution, integrated along r = r_m + t u from t = tscale T0 to 0; u = conj(s)/|s| (u = 1 under ray_real)"""
    M_, lam, l = P.Mext, (P.l - 1) * (P.l + 2) / 2.0, P.l
    s = complex(s)

    def V(r):
        if mutate == "no_V":
            return 0.0 * r
        f = 1 - 2 * M_ / r
        return 2 * f * (lam ** 2 * r ** 2 * ((lam + 1) * r + 3 * M_) + 9 * M_ ** 2 * (lam * r + M_)) / (r ** 3 * (lam * r + 3 * M_) ** 2)
    t0 = tscale * ((40.0 + 20.0 * l) / abs(s) + 50.0)                       # the production's offset r_start - r_m
    u = complex(1.0, 0.0) if mutate == "ray_real" else s.conjugate() / abs(s)

    def rhs(t, q):
        r = P.rm + t * u
        return u * (s * s + V(r) - q * q) / (1 - 2 * M_ / r)
    q0 = -cmath.sqrt(s * s + V(P.rm + t0 * u))
    if (q0 / s).real > 0:
        q0 = -q0
    sol = solve_ivp(rhs, (t0, 0.0), [q0], method="DOP853", rtol=1e-11, atol=1e-14)
    return complex(sol.y[0, -1])


def patched(P, mutate):
    """P with q_ref in place of production's zerilli_q (an instance attribute; #6's file is untouched)"""
    P.zerilli_q = lambda s, r_start=None: q_ref(P, s, 1.0, mutate)
    return P


def rings(z0, r):
    return np.array(K.ring(z0, r, 8, 0.1 + 0.37) + K.ring(z0, r / 10, 8, 0.1 + 0.37))


def fit_rms(pts, h, p, z0, r, mutate=None):
    """degrees; the record's order-1 phase fit of the planted D = h (s - p)"""
    if mutate == "pts_rotate":
        h = np.roll(h, 1)
    f = K.fit(pts, h * (pts - p), z0, 1, scale=r / 10)
    return math.degrees(f["rms"]), float(abs(f["z"] - p))


def evaluate(P, pts):
    t0 = time.time()
    h = np.array([P.D(s) for s in pts])
    return h, time.time() - t0


def finish(name, out, checks, path):
    out["checks"] = [dict(id=c[0], ok=bool(c[1]), msg=c[2]) for c in checks]
    for cid, ok, msg in checks:
        say(f"{'PASS' if ok else 'FAIL'}  {cid}: {msg}")
    bad = sum(not c[1] for c in checks)
    say(f"{name}: {len(checks) - bad} of {len(checks)} checks pass")
    if path:
        json.dump(out, open(path, "w"), indent=1)
    return 1 if bad else 0


def cx(v):
    return np.array([complex(*q) for q in v])


def cmd_qtable(a):
    t0 = time.time()
    out = dict(mutate=a.mutate, rows=[])
    for al, im in IM_TABLE:
        P, st = build(al, RTOL_C)
        say(f"star {al}: r_m {P.rm:.4f} M_ext {P.Mext:.5f} w {float(st.w):.6f}; Im s {im}")
        for re in RE_TABLE:
            s = complex(re, im)
            qp, qr, qr2 = complex(P.zerilli_q(s)), q_ref(P, s, 1.0, a.mutate), q_ref(P, s, 1.5, a.mutate)
            row = dict(alpha=al, re=re, im=im, q_prod=[qp.real, qp.imag], q_ref=[qr.real, qr.imag], d_prod=abs(qp / qr - 1), d_start=abs(qr / qr2 - 1), branch=float((qp / s).real))
            out["rows"].append(row)
            say(f"  Re s {re:+.1e}: q_ref {qr.real:+.9f}{qr.imag:+.9f}i  |q_prod/q_ref - 1| {row['d_prod']:.2e}  |q_ref(T)/q_ref(1.5T) - 1| {row['d_start']:.2e}  Re(q_prod/s) {row['branch']:+.3f}")
    rows = out["rows"]
    thr = {}
    for al, im in IM_TABLE:
        for tol in (1e-6, 1e-4, 1e-2):
            below = [r["re"] for r in rows if r["alpha"] == al and r["re"] < 0 and r["d_prod"] > tol]
            thr[f"{al}:{tol:g}"] = max(below) if below else None                  # the least negative table Re s with an error above tol
    out["thresholds"] = thr
    say("least negative table Re s with |q_prod/q_ref - 1| above 1e-6 / 1e-4 / 1e-2: " + "; ".join(f"star {al}: " + " / ".join(str(thr[f'{al}:{t:g}']) for t in (1e-6, 1e-4, 1e-2)) for al, _ in IM_TABLE))
    q0 = max(r["d_start"] for r in rows)
    r1a = max(r["d_prod"] for r in rows if r["alpha"] == 1.25 and r["re"] in (-8e-3, -1e-2))
    r1b = max(r["d_prod"] for r in rows if r["alpha"] == 1.25 and r["re"] in (1e-3, 0.0, -1e-3))
    q2 = max(r["d_prod"] for r in rows if r["alpha"] == 1.175 and abs(r["re"]) <= 1e-5)
    checks = [("Q0", q0 <= 1e-9, f"max |q_ref(T)/q_ref(1.5T) - 1| = {q0:.2e} over {len(rows)} points (bar 1e-9)"),
              ("Q1", r1a >= 1e-2 and r1b <= 1e-4, f"Im s 0.109: max error at Re s -8e-3, -1e-2 = {r1a:.2e} (>= 1e-2); at +1e-3, 0, -1e-3 = {r1b:.2e} (<= 1e-4)"),
              ("Q2", q2 <= 1e-5, f"Im s 0.4857, |Re s| <= 1e-5: max |q_prod/q_ref - 1| = {q2:.2e} (bar 1e-5)")]
    say(f"({time.time() - t0:.0f} s)")
    return finish("qtable", out, checks, a.out)


def load_cases():
    tr = json.load(open(os.path.join(RAW518, "runs", "p4a.json")))
    att = [x for x in tr["attempts"] if x.get("compass", {}).get("stages") and len(x["compass"]["stages"]) > 1]
    c = {"failA": next(x for x in att if x["alpha"] == 1.25), "failB": [x for x in att if x["alpha"] == 1.25][-1], "pass": next(x for x in att if x["alpha"] == 1.2875)}
    return c, json.load(open(os.path.join(RAW518, "runs", "c3diag.json")))


def cmd_c3x(a):
    t0 = time.time()
    cases, c3d = load_cases()
    plant = F.PLANTS["P4"]
    out = dict(mutate=a.mutate, cases={})
    checks = []
    stored = {"failA": "failing", "pass": "passing"}
    for name, x in cases.items():
        al, st = x["alpha"], x["compass"]["stages"]
        z0, r, rec = complex(*st[0]["z"]), st[1]["r"], math.degrees(st[1]["rms"])
        p = plant(al)
        pts = rings(z0, r)
        P, _ = build(al, RTOL_C)
        say(f"{name}: alpha {al} z0 {z0.real:+.4e}{z0.imag:+.5f}i r {r:.2e} p {p.real:+.4e}{p.imag:+.3f}i  record rms {rec:.4f} deg  Re s of the points {pts.real.min():+.2e} .. {pts.real.max():+.2e}")
        h_prod, sec1 = evaluate(P, pts)
        rms_prod, zerr_prod = fit_rms(pts, h_prod, p, z0, r, a.mutate)
        say(f"  production: rms {rms_prod:.4f} deg  |z - p| {zerr_prod:.2e}  ({sec1:.0f} s)")
        Pr = patched(build(al, RTOL_C)[0], a.mutate)
        h_ref, sec2 = evaluate(Pr, pts)
        rms_ref, zerr_ref = fit_rms(pts, h_ref, p, z0, r, a.mutate)
        dq = max(abs(complex(P.zerilli_q(s)) / q_ref(P, s, 1.0, a.mutate) - 1) for s in pts)
        dh = float(np.max(np.abs(h_ref / h_prod - 1)))
        say(f"  q_ref:      rms {rms_ref:.4f} deg  |z - p| {zerr_ref:.2e}  ({sec2:.0f} s)  max |q_prod/q_ref - 1| {dq:.2e}  max |h_ref/h_prod - 1| {dh:.2e}")
        res = dict(alpha=al, z0=[z0.real, z0.imag], r=r, p=[p.real, p.imag], record_rms=rec, rms_prod=rms_prod, rms_ref=rms_ref, zerr_prod=zerr_prod, zerr_ref=zerr_ref, dq=dq, dh=dh,
                   h_prod=[[q.real, q.imag] for q in h_prod], h_ref=[[q.real, q.imag] for q in h_ref], pts=[[q.real, q.imag] for q in pts])
        ok0 = abs(rms_prod / rec - 1) <= 0.01
        msg = f"{name}: production rms {rms_prod:.4f} against record {rec:.4f} deg ({rms_prod / rec - 1:+.2%})"
        if name in stored:
            sp = cx(c3d["cases"][stored[name]]["rtol1e-10"]["pts"])
            sh = cx(c3d["cases"][stored[name]]["rtol1e-10"]["h"])
            dp = float(np.max(np.abs(sp - pts)))
            srms, _ = fit_rms(sp, sh, p, z0, r, a.mutate)
            ok0 = ok0 and dp <= 1e-14 and abs(srms / rec - 1) <= 0.01
            msg += f"; points differ from the stored ones by {dp:.1e}; refit of the stored h {srms:.4f} deg ({srms / rec - 1:+.2%})"
            res.update(dp=dp, stored_rms=srms)
        checks.append((f"X0 {name}", ok0, msg))
        out["cases"][name] = res
    ra, rb = out["cases"]["failA"], out["cases"]["failB"]
    for name in ("failA", "failB"):
        c = out["cases"][name]
        checks.append((f"X6 {name}", c["rms_ref"] <= BAR_RMS and c["rms_prod"] / c["rms_ref"] >= 3, f"q_ref rms {c['rms_ref']:.4f} deg (bar {BAR_RMS}), production {c['rms_prod']:.4f}, ratio {c['rms_prod'] / c['rms_ref']:.1f} (bar 3)"))
    c = out["cases"]["pass"]
    checks.append(("X8 pass", c["rms_ref"] <= 2 * c["record_rms"] and c["dq"] <= 1e-4,
                   f"q_ref rms {c['rms_ref']:.4f} deg against 2 x record {2 * c['record_rms']:.4f}; max |q_prod/q_ref - 1| {c['dq']:.2e} (bar 1e-4)"))
    say(f"({time.time() - t0:.0f} s)")
    return finish("c3x", out, checks, a.out)


def cmd_dose(a):
    t0 = time.time()
    plant_p = lambda z0: z0 - DOSE_OFF
    out = dict(which=a.which, mutate=a.mutate, rows=[])
    for which in (["prod", "ref"] if a.which == "both" else [a.which]):
        P, _ = build(1.25, RTOL_C)
        if which == "ref":
            patched(P, a.mutate)
        for re in DOSE_RE:
            z0 = complex(re, DOSE_IM)
            p = plant_p(z0)
            pts = rings(z0, DOSE_R)
            h, sec = evaluate(P, pts)
            rms, zerr = fit_rms(pts, h, p, z0, DOSE_R, a.mutate)
            out["rows"].append(dict(which=which, re=re, rms=rms, zerr=zerr, sec=sec, min_re=float(pts.real.min())))
            say(f"{which} centre Re s {re:+.1e}: ring Re s {pts.real.min():+.2e} .. {pts.real.max():+.2e}  rms {rms:.4f} deg  |z - p| {zerr:.2e}  ({sec:.0f} s)")
    say(f"({time.time() - t0:.0f} s)")
    json.dump(out, open(a.out, "w"), indent=1) if a.out else None
    return 0


def cmd_dosecheck(a):
    pr = {r["re"]: r["rms"] for r in json.load(open(a.prod))["rows"] if r["which"] == "prod"}
    rf = {r["re"]: r["rms"] for r in json.load(open(a.ref))["rows"] if r["which"] == "ref"}
    res = sorted(pr, reverse=True)
    for re in res:
        say(f"centre Re s {re:+.1e}: production {pr[re]:.4f} deg   q_ref {rf.get(re, float('nan')):.4f} deg   ratio {pr[re] / rf[re]:.1f}")
    first = next((re for re in res if pr[re] > BAR_RMS), None)
    ok_a = all(pr[re] <= BAR_RMS for re in res if re >= -2e-3) and pr[-2e-2] >= 1.0 and first is not None and -1.5e-2 <= first <= -4e-3
    ok_b = all(rf[re] <= BAR_RMS for re in res)
    n3 = sum(pr[re] / rf[re] >= 3 for re in res)
    checks = [("X10a production", ok_a, f"rms <= {BAR_RMS} at Re z0 >= -2e-3: {all(pr[re] <= BAR_RMS for re in res if re >= -2e-3)}; at -2e-2 {pr[-2e-2]:.3f} deg (>= 1); first centre above the bar {first} (in [-1.5e-2, -4e-3])"),
              ("X10b q_ref", ok_b, f"max rms {max(rf.values()):.4f} deg (bar {BAR_RMS}) over {len(rf)} centres"),
              ("X10c ratio", n3 >= 3, f"production / q_ref >= 3 at {n3} of {len(res)} centres (bar 3)")]
    return finish("dosecheck", dict(prod=a.prod, ref=a.ref), checks, a.out)


def cmd_bearing(a):
    t0 = time.time()
    F.WIN_IM = 0.5
    out = dict(mutate=a.mutate, stars={})
    checks = []
    for al, s0 in ROOTS.items():
        rec = {}
        for which in ("prod", "ref"):
            if which == "prod" and a.prod_from:                        # the unmutated run's production root, not recomputed
                rec["prod"] = json.load(open(a.prod_from))["stars"][str(al)]["prod"]
                say(f"alpha {al} prod: read from {a.prod_from}")
                continue
            P, _ = build(al, RTOL_R)
            if which == "ref":
                patched(P, a.mutate)
            r = F.secant_fine(P, s0, None, 40, F.LIMIT)
            rec[which] = dict(s=[r["s"].real, r["s"].imag], absD=r["absD"], last=r["last"], n=r["n"], status=r["status"], sec=r["sec"])
            say(f"alpha {al} {which}: s = {r['s'].real:+.12e} {r['s'].imag:+.14e}i  |D| {r['absD']:.1e}  last {r['last']:.1e}  {r['n']} evaluations  {r['status']}  ({r['sec']:.0f} s)")
        zp, zr = complex(*rec["prod"]["s"]), complex(*rec["ref"]["s"])
        bars = all(rec[w]["status"] == "converged" and rec[w]["absD"] <= T.BAR_D and rec[w]["last"] <= T.BAR_STEP for w in rec)
        ok = bars and abs(zr.real - zp.real) <= 0.1 * zp.real
        say(f"  |z_ref - z_prod| {abs(zr - zp):.2e}  Re s shift {zr.real - zp.real:+.2e} against Re s {zp.real:+.3e}")
        rec.update(d=float(abs(zr - zp)), dre=float(zr.real - zp.real))
        out["stars"][str(al)] = rec
        checks.append((f"B1 {al}", ok, f"both roots pass the root bars: {bars}; Re s shift {zr.real - zp.real:+.2e} against 0.1 x {zp.real:.3e}"))
    say(f"({time.time() - t0:.0f} s)")
    return finish("bearing", out, checks, a.out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("qtable", "c3x", "dose", "bearing"):
        s = sub.add_parser(name)
        s.add_argument("--mutate", choices=MUTATIONS)
        s.add_argument("--out")
        if name == "dose":
            s.add_argument("--which", choices=["prod", "ref", "both"], required=True)
        if name == "bearing":
            s.add_argument("--prod-from", dest="prod_from", help="json of an unmutated bearing run; its production roots are reused")
    s = sub.add_parser("dosecheck")
    s.add_argument("--prod", required=True)
    s.add_argument("--ref", required=True)
    s.add_argument("--out")
    a = ap.parse_args()
    if a.cmd != "dosecheck" and os.path.abspath(CP.SNAP) != os.path.abspath(os.path.join(RAW, "stars551", "snap")):
        ap.error(f"CP_SNAP must be {RAW}/stars551/snap; it is {CP.SNAP}")
    return {"qtable": cmd_qtable, "c3x": cmd_c3x, "dose": cmd_dose, "dosecheck": cmd_dosecheck, "bearing": cmd_bearing}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
