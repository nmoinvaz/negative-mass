#!/usr/bin/env python3
"""thinwall.py CMD ...: the checks of "Thin-wall stars (#355)" (phase2/nonradial/taylor_polar.md) for #6's five stars and the weak-field star.

Written after the design (taylor_polar.md, DESIGN.md of the raw folder) and before the runs of record. Every command writes its files into --out
(`OUT/<spec>/...`) and prints one line; the verdicts are made by `verdict` from those files, with the bars of the design. A spec is a1.10, a1.15,
a1.20, a1.25, a1.30 (#6's stars, `I6-mac/stars/follow.jsonl`) or weak (omega = 0.7603, the crate's defaults).

  star SPEC --bin B [--mutate M]     `star starlane=qd` with the star's arguments: STAR/REACH input. weak: `star` with the defaults.
  steps SPEC --bin B                 `starsteps rend=62` of the star (quad-double lane for the compact stars) and, for the compact stars, the
                                     double-double lane on the same pc and zc (REACH: its departure radius)
  reach SPEC --bin B [--rend R]      compact stars: `starcheck` at r = 1..floor(r_m + 1) (1..R, files reach*_rR, with --rend) of the star's pc, zc in the quad-double lane against the double-double
                                     lane (the radius where phi_0 differs by more than the STAR bar) and against quad-double at startol 1e-50 (control)
  ddsolve SPEC --bin B               compact stars: `star` in the double-double lane (no starlane) with the star's arguments: exit code and the radius of
                                     the 200000-step panic, if any (the solve leaves the decaying solution)
  scipy SPEC [--tol T]               scipy's PolarProblem on the BVP star at tolerance 1e-10 (T10; --tol 1e-11 writes scipy_t11.json, a supporting check): r_m, M, phi_c, D at the gammas (Y, STORED)
  crate SPEC --bin B [--mutate M]    `d lane=dd l=2 gammas=1,10,100` on the star at the r_m of `scipy`
  xscipy SPEC [--eta --tau]          scipy's DriftProblem on the crate's star (`steps`): D at the gammas, eta and tau (X)
  miss SPEC --bin B --mutate M       `star starlane=qd` with a bracket mutation: must exit 101 with the bracket panic (MISS)
  control --out OUT [--specs ...]    the controls on the files the mutated runs wrote: each must fire (exit 0 when all fire, 1 when one does not)
  verdict --out OUT [--specs ...]    the tables and the exit code (1 when a check fails)

Exit 0 when the command did its job, 1 when its check fails, 2 on usage. Python: ~/Source/negative-mass-venv314/bin/python.
"""
import argparse
import glob
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
NR = os.path.abspath(os.path.join(HERE, "..", ".."))
RAW6 = os.environ.get("RAW6", os.path.expanduser("~/Source/negative-mass-raw/I6-mac"))
SNAP = os.path.join(RAW6, "stars", "snap")
sys.path.insert(0, NR)

COMPACT = ["a1.10", "a1.15", "a1.20", "a1.25", "a1.30"]
GAMMAS = [1.0, 10.0, 100.0]
LAM, MU = 10240, "21845333.333333332"
STAR_BAR = 1e-7
AGREE_BAR = 1e-8
Y_BAR = 1e-8
STORED_BAR = 1e-8
REND = 62.0
# the design's table: omega, zguess, rnorm, rclass, BVP phi_c, BVP M
TABLE = {
    "a1.10": (0.43125267717778815, 0.8264462809917354, 50.23033886100045, 66.85578928937866, 0.019016636544975516, -0.9503982753067494),
    "a1.15": (0.4228383219690106, 0.7561436672967865, 55.19501414925024, 71.74755767255883, 0.01892763518283, -1.9321614861877305),
    "a1.20": (0.422998999631687, 0.6944444444444444, 59.66318497418941, 76.21709836310188, 0.01887368658437337, -3.1925472726169937),
    "a1.25": (0.4269071267868463, 0.64, 63.771557498494616, 80.35905619103708, 0.018835489563460088, -4.717834972055361),
    "a1.30": (0.4328271212979357, 0.5917159763313609, 67.65203419733598, 84.29139483402705, 0.018806099642715807, -6.501539990528183),
}


def alpha0(spec):
    return float(spec[1:])


def follow_rows():
    rows = [json.loads(x) for x in open(os.path.join(RAW6, "stars", "follow.jsonl"))]
    return [r for r in rows if r.get("target")]


def star_args(spec):
    """the crate arguments of a star, derived from follow.jsonl and checked against the design's table"""
    if spec == "weak":
        return []
    i = COMPACT.index(spec)
    r = follow_rows()[i]
    assert abs(r["alpha_c"] - alpha0(spec)) < 1e-12, (spec, r["alpha_c"])
    k = math.sqrt(1.0 - r["w"] ** 2)
    got = (r["w"], 1.0 / alpha0(spec) ** 2, r["rs"] + 25.0 / k, r["rs"] + 40.0 / k, r["phic"], r["M"])
    for g, t in zip(got, TABLE[spec]):
        assert abs(g - t) <= 1e-12 * max(1.0, abs(t)), (spec, got, TABLE[spec])
    w, zg, rn, rc = TABLE[spec][:4]
    return [f"omega={w!r}", f"zguess={zg!r}", f"rnorm={rn!r}", f"rclass={rc!r}", "eps=-1", f"lam={LAM}", f"mu={MU}"]


def lane_args(spec):
    return [] if spec == "weak" else ["starlane=qd"]


def odir(out, spec):
    d = os.path.join(out, spec)
    os.makedirs(d, exist_ok=True)
    return d


def run(args, outfile, errfile, mutate=None, timeout=None):
    """runs the crate, nice 19, one thread; writes stdout and stderr; returns (exit code, seconds)"""
    if mutate:
        args = args + [f"mutate={mutate}"]
    env = dict(os.environ, OMP_NUM_THREADS="1", RAYON_NUM_THREADS="1")
    t = time.time()
    with open(outfile, "w") as fo, open(errfile, "w") as fe:
        try:
            rc = subprocess.run(["nice", "-n", "19"] + args, stdout=fo, stderr=fe, env=env, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            rc = 124
    sec = time.time() - t
    with open(errfile, "a") as fe:
        fe.write(f"exit {rc} seconds {sec:.1f}\n")
    return rc, sec


def jlines(path):
    return [json.loads(x) for x in open(path) if x.startswith("{")]


def say(spec, what, rc=None, sec=None, extra=""):
    print(f"{spec} {what}" + (f" exit {rc} seconds {sec:.1f}" if rc is not None else "") + (f" {extra}" if extra else ""), flush=True)


def cmd_star(a):
    d = odir(a.out, a.spec)
    tag = "star" + (f"_mut_{a.mutate}" if a.mutate else "")
    rc, sec = run([a.bin, "star"] + star_args(a.spec) + lane_args(a.spec), os.path.join(d, tag + ".json"), os.path.join(d, tag + ".err"), a.mutate)
    say(a.spec, tag, rc, sec)
    return 0 if rc == 0 else 1


def read_star(spec, out):
    s = jlines(os.path.join(out, spec, "star.json"))[0]
    return s


def star_cli(spec, out):
    s = read_star(spec, out)
    return [f"pc={s['pc']}", f"zc={s['zc']}"] + star_args(spec) + lane_args(spec)


def cmd_steps(a):
    d = odir(a.out, a.spec)
    cli = star_cli(a.spec, a.out)
    rc, sec = run([a.bin, "starsteps", f"rend={REND}"] + cli, os.path.join(d, "steps.jsonl"), os.path.join(d, "steps.err"))
    head = jlines(os.path.join(d, "steps.jsonl"))[0] if rc == 0 else {}
    say(a.spec, "steps", rc, sec, f"steps {head.get('steps')} r_end {head.get('r_end')}")
    bad = rc != 0 or head.get("r_end", 0) < REND
    if a.spec != "weak":
        cli_dd = [c for c in cli if not c.startswith("starlane=")]
        rc2, sec2 = run([a.bin, "starsteps", f"rend={REND}"] + cli_dd, os.path.join(d, "steps_dd.jsonl"), os.path.join(d, "steps_dd.err"))
        err = open(os.path.join(d, "steps_dd.err")).read()
        dep = None
        for ln in err.splitlines():
            if "left the decaying solution" in ln and " by r = " in ln:
                dep = float(ln.split(" by r = ")[1].split(" ")[0])
        say(a.spec, "steps_dd", rc2, sec2, f"departure r = {dep}")
        json.dump(dict(exit=rc2, departure=dep), open(os.path.join(d, "steps_dd.json"), "w"))
    return 1 if bad else 0


def starcheck_rows(binary, cli, radii, path, extra=()):
    args = [binary, "starcheck", "r=" + ",".join(f"{r:g}" for r in radii)] + [c for c in cli] + list(extra)
    rc, sec = run(args, path + ".jsonl", path + ".err")
    return rc, sec, [x for x in jlines(path + ".jsonl") if x.get("cmd") == "starcheck"]


def departure(q, o):
    """largest relative phi_0 and m differences of two tables over the radii, and the first radius where phi_0 differs by more than the STAR bar"""
    from decimal import Decimal, getcontext
    getcontext().prec = 40
    out = dict(r=[], phi=[], m=[])
    r_dep = None
    for x, y in zip(q, o):
        ep = abs((Decimal(y["phi0"]) - Decimal(x["phi0"])) / Decimal(x["phi0"]))
        em = abs(Decimal(y["m"]) - Decimal(x["m"])) / max(abs(Decimal(x["m"])), Decimal("1e-300"))
        out["r"].append(x["r"])
        out["phi"].append(float(ep))
        out["m"].append(float(em))
        if r_dep is None and ep > Decimal(repr(STAR_BAR)):
            r_dep = x["r"]
    out["r_dep"] = r_dep
    return out


def cmd_reach(a):
    if a.spec == "weak":
        print("reach: the weak star's pc and zc are double-double, a quad-double build from them leaves the decaying solution; compact stars only", file=sys.stderr)
        return 2
    d = odir(a.out, a.spec)
    cli = star_cli(a.spec, a.out)
    qd = cli
    dd = [c for c in cli if not c.startswith("starlane=")]
    rm = json.load(open(os.path.join(d, "scipy_y.json")))["rm"]
    radii = [float(r) for r in range(1, int(a.rend if a.rend else rm + 1) + 1)]
    tag = f"_r{a.rend:g}" if a.rend else ""
    rc1, s1, tq = starcheck_rows(a.bin, qd, radii, os.path.join(d, "reach_qd" + tag))
    rc2, s2, td = starcheck_rows(a.bin, dd, radii, os.path.join(d, "reach_dd" + tag))
    rc3, s3, tc = starcheck_rows(a.bin, qd, radii, os.path.join(d, "reach_qd50" + tag), ["startol=1e-50"])
    if not (rc1 == rc2 == rc3 == 0 and len(tq) == len(td) == len(tc) == len(radii)):
        say(a.spec, "reach", max(rc1, rc2, rc3), s1 + s2 + s3, "a starcheck failed")
        return 1
    res = dict(spec=a.spec, dd=departure(tq, td), qd50=departure(tq, tc))
    json.dump(res, open(os.path.join(d, f"reach{tag}.json"), "w"))
    say(a.spec, "reach", 0, s1 + s2 + s3, f"dd against qd: first r with phi_0 gap > {STAR_BAR:.0e} is {res['dd']['r_dep']}, largest phi_0 gap {max(res['dd']['phi']):.2e}; "
        f"qd 1e-45 against 1e-50: first r {res['qd50']['r_dep']}, largest gap {max(res['qd50']['phi']):.2e}")
    return 0


def cmd_ddsolve(a):
    if a.spec == "weak":
        print("ddsolve: compact stars only", file=sys.stderr)
        return 2
    d = odir(a.out, a.spec)
    rc, sec = run([a.bin, "star"] + star_args(a.spec), os.path.join(d, "ddsolve.json"), os.path.join(d, "ddsolve.err"), timeout=a.timeout)
    err = open(os.path.join(d, "ddsolve.err")).read()
    dep = None
    for ln in err.splitlines():
        if "left the decaying solution" in ln and " by r = " in ln:
            dep = float(ln.split(" by r = ")[1].split(" ")[0])
    last = [ln for ln in err.splitlines() if ln and not ln.startswith("exit ") and not ln.startswith("DBG")][-1:] or [""]
    json.dump(dict(exit=rc, seconds=sec, departure=dep, last=last[0]), open(os.path.join(d, "ddsolve_result.json"), "w"))
    say(a.spec, "ddsolve", rc, sec, f"departure r = {dep}")
    return 0


def load_scipy_modules():
    os.environ["RAW"] = RAW6
    os.environ["CP_SNAP"] = SNAP
    import compact_polar as CP
    return CP


def cmd_scipy(a):
    CP = load_scipy_modules()
    d = odir(a.out, a.spec)
    st, ac = CP.make_star(a.spec, a.tol)
    P = CP.problem(st, 2, rtol=CP.RTOL, phi_cut=CP.PHICUT)
    row = dict(spec=a.spec, tol=a.tol, rm=P.rm, M=st.M, phic=st.phic, w=st.w, alpha_c=ac, Mext=P.Mext, R=st.R, D={})
    for g in GAMMAS:
        t = time.time()
        row["D"][repr(g)] = float(P.D(g))
        say(a.spec, f"scipy_Y gamma {g:g}", None, None, f"D {row['D'][repr(g)]!r} [{time.time() - t:.0f}s]")
    json.dump(row, open(os.path.join(d, "scipy_y.json" if a.tol == 1e-10 else f"scipy_t{round(-math.log10(a.tol))}.json"), "w"), indent=1)
    return 0


def cmd_crate(a):
    d = odir(a.out, a.spec)
    rm = json.load(open(os.path.join(d, "scipy_y.json")))["rm"]
    tag = "crate_d" + (f"_mut_{a.mutate}" if a.mutate else "")
    gam = ",".join(f"{g:g}" for g in GAMMAS)
    rc, sec = run([a.bin, "d", "lane=dd", "l=2", f"rm={rm!r}", f"gammas={gam}"] + star_cli(a.spec, a.out), os.path.join(d, tag + ".jsonl"), os.path.join(d, tag + ".err"), a.mutate)
    say(a.spec, tag, rc, sec, f"r_m {rm!r}")
    return 0 if rc == 0 else 1


def cmd_xscipy(a):
    CP = load_scipy_modules()
    import taylor_drift as TD
    d = odir(a.out, a.spec)
    ys = json.load(open(os.path.join(d, "scipy_y.json")))
    w = ys["w"]
    star = TD.CrateStar(os.path.join(d, "steps.jsonl"), w=w, eps=-1.0, R=REND)
    DP = TD.make_problem_class()

    def mk(**kw):
        base = dict(rtol=1e-10, phi_cut=1e-9, atol=1e-14, extra_chunks=0, vac_scalar=False, noise_ulp=0.0, noise_seed=0, noise_row=0.0)
        base.update(kw)
        return DP(star, 2, rm=ys["rm"], **base)

    res = dict(spec=a.spec, rm=ys["rm"], D={}, eta={}, tau={}, D_rtol12={}, D_extra1={})
    P0 = mk()
    res["Mext"] = P0.Mext
    for g in GAMMAS:
        t = time.time()
        res["D"][repr(g)] = float(P0.D(g))
        say(a.spec, f"scipy_X gamma {g:g}", None, None, f"D {res['D'][repr(g)]!r} [{time.time() - t:.0f}s]")
        json.dump(res, open(os.path.join(d, "scipy_x.json"), "w"), indent=1)
        if a.eta:
            e1 = float(mk(extra_chunks=1).D(g))
            res["D_extra1"][repr(g)] = e1
            res["eta"][repr(g)] = abs(e1 / res["D"][repr(g)] - 1)
        if a.tau:
            t12 = float(mk(rtol=1e-12).D(g))
            res["D_rtol12"][repr(g)] = t12
            res["tau"][repr(g)] = abs(t12 / res["D"][repr(g)] - 1)
        json.dump(res, open(os.path.join(d, "scipy_x.json"), "w"), indent=1)
        say(a.spec, f"scipy_X gamma {g:g} eta/tau", None, None, f"{res['eta'].get(repr(g))} {res['tau'].get(repr(g))} [{time.time() - t:.0f}s]")
    return 0


def cmd_miss(a):
    d = odir(a.out, a.spec)
    tag = f"miss_{a.mutate}"
    rc, sec = run([a.bin, "star"] + star_args(a.spec) + lane_args(a.spec), os.path.join(d, tag + ".json"), os.path.join(d, tag + ".err"), a.mutate, timeout=a.timeout)
    err = open(os.path.join(d, tag + ".err")).read()
    printed = bool(open(os.path.join(d, tag + ".json")).read().strip())
    ok = rc == 101 and "no bracket of the central amplitude" in err and not printed
    say(a.spec, tag, rc, sec, "MISS " + ("fires (error, no star printed)" if ok else "DOES NOT FIRE"))
    return 0 if ok else 1


def rel(a, b):
    return abs(a / b - 1.0)


def y_verdict(gy, gx, gs, xs):
    """Y: within the bar, or a named difference: the gap is attributed to the evaluator (X outside the bar) or to the star (star gap outside the bar)"""
    if gy <= Y_BAR:
        return "PASS"
    if xs == "FAIL":
        return "FAIL (X)"
    ev, st = gx > Y_BAR, gs > Y_BAR
    if ev and st:
        return "NAMED: evaluator and star"
    if ev:
        return "NAMED: evaluator"
    if st:
        return "NAMED: star"
    return "FAIL (neither gap alone exceeds the bar)"


def verdict(out, specs):
    ok = True
    lines = []

    def P(s=""):
        lines.append(s)
        print(s, flush=True)

    P("STAR and BRK: alpha_c, phi_c, M_ext against alpha_0, the BVP phi_c and the BVP M (bar %.0e); the secant takes fewer than 30 iterations" % STAR_BAR)
    P("| star | iters | alpha_c/alpha_0 - 1 | phi_c/phi_c(BVP) - 1 | M_ext/M(BVP) - 1 | verdict |")
    P("|---|---|---|---|---|---|")
    for spec in specs:
        if spec == "weak":
            continue
        try:
            s = read_star(spec, out)
            c = [x for x in jlines(os.path.join(out, spec, "crate_d.jsonl")) if x.get("cmd") == "setup"][0]
        except Exception as e:
            P(f"| {spec} | missing: {e} | | | | FAIL |")
            ok = False
            continue
        w, zg, rn, rc, phic, M = TABLE[spec]
        e1, e2, e3 = rel(s["alpha_c"], alpha0(spec)), rel(s["phic"], phic), rel(float(c["mext"]), M)
        good = max(e1, e2, e3) <= STAR_BAR and s["secant_iters"] < 30
        ok &= good
        P(f"| {spec} | {s['secant_iters']} | {e1:.2e} | {e2:.2e} | {e3:.2e} | {'PASS' if good else 'FAIL'} |")
    P()
    P("REACH: quad-double star to r = %g; the double-double lane on the same pc, zc" % REND)
    P("| star | qd steps | qd r_end | dd lane exit | dd departure r | r_m + 1 | verdict |")
    P("|---|---|---|---|---|---|---|")
    for spec in specs:
        if spec == "weak":
            continue
        try:
            h = jlines(os.path.join(out, spec, "steps.jsonl"))[0]
            dd = json.load(open(os.path.join(out, spec, "steps_dd.json")))
            rm = json.load(open(os.path.join(out, spec, "scipy_y.json")))["rm"]
        except Exception as e:
            P(f"| {spec} | missing: {e} | | | | | FAIL |")
            ok = False
            continue
        good = h["r_end"] >= REND
        if spec == "a1.30":
            good &= dd["exit"] != 0 and dd["departure"] is not None and dd["departure"] < rm + 1
        ok &= good
        P(f"| {spec} | {h['steps']} | {h['r_end']:g} | {dd['exit']} | {dd['departure']} | {rm + 1:.2f} | {'PASS' if good else 'FAIL'} |")
    P()
    P("REACH3 (amendment): `star` in the double-double lane with the same arguments (the solve, not the table); alpha_0 = 1.30 must stop with the 200000-step panic")
    P("| star | exit | seconds | departure r | last stderr line | verdict |")
    P("|---|---|---|---|---|---|")
    for spec in specs:
        if spec == "weak":
            continue
        try:
            dj = json.load(open(os.path.join(out, spec, "ddsolve_result.json")))
            rm = json.load(open(os.path.join(out, spec, "scipy_y.json")))["rm"]
        except Exception as e:
            P(f"| {spec} | missing: {e} | | | | FAIL |")
            ok = False
            continue
        good = spec != "a1.30" or (dj["exit"] != 0 and dj["departure"] is not None and dj["departure"] < rm + 1)
        ok &= good
        P(f"| {spec} | {dj['exit']} | {dj['seconds']:.0f} | {dj['departure']} | {dj['last'][:70]} | {'PASS' if good else 'FAIL'} |")
    P()
    P("REACH2 (amendment): the double-double table from the quad-double star's pc, zc against the quad-double table, phi_0 at r = 1, 2, ..., floor(r_m + 1); bar %.0e" % STAR_BAR)
    P("| star | r_m + 1 | first r where dd differs > bar | largest dd gap | qd 1e-45 against 1e-50: largest gap | verdict |")
    P("|---|---|---|---|---|---|")
    for spec in specs:
        if spec == "weak":
            continue
        try:
            rj = json.load(open(os.path.join(out, spec, "reach.json")))
            rm = json.load(open(os.path.join(out, spec, "scipy_y.json")))["rm"]
        except Exception as e:
            P(f"| {spec} | missing: {e} | | | | FAIL |")
            ok = False
            continue
        quiet = max(rj["qd50"]["phi"]) <= STAR_BAR
        good = quiet
        if spec == "a1.30":
            good &= rj["dd"]["r_dep"] is not None and rj["dd"]["r_dep"] <= rm + 1
        ok &= good
        P(f"| {spec} | {rm + 1:.2f} | {rj['dd']['r_dep']} | {max(rj['dd']['phi']):.2e} | {max(rj['qd50']['phi']):.2e} | {'PASS' if good else 'FAIL'} |")
    P()
    P("MISS: each bracket mutation exits 101 with the bracket panic and prints no star")
    P("| star | anchor_step | anchor_root | late_off | verdict |")
    P("|---|---|---|---|---|")
    for spec in specs:
        if spec == "weak":
            continue
        cells, good = [], True
        for m in ("anchor_step", "anchor_root", "late_off"):
            try:
                err = open(os.path.join(out, spec, f"miss_{m}.err")).read()
                printed = bool(open(os.path.join(out, spec, f"miss_{m}.json")).read().strip())
                code = int(err.strip().splitlines()[-1].split()[1])
                fired = code == 101 and "no bracket of the central amplitude" in err and not printed
            except Exception:
                code, fired = None, False
            good &= fired
            cells.append(f"exit {code}, {'no star' if fired else 'NOT AN ERROR'}")
        ok &= good
        P(f"| {spec} | {cells[0]} | {cells[1]} | {cells[2]} | {'PASS' if good else 'FAIL'} |")
    P()
    P("X and Y: D(gamma), l = 2. gap_X = D_scipy(crate star)/D_crate - 1; gap_Y = D_scipy(T10 BVP star)/D_crate - 1; star gap = D_scipy(T10)/D_scipy(crate star) - 1.")
    P("AGREE: |gap_X| <= %.0e. FLOOR: |gap_X| <= 3 max(eta, tau). Y: |gap_Y| <= %.0e." % (AGREE_BAR, Y_BAR))
    P("| star | gamma | D crate | D scipy (crate star) | D scipy (T10) | gap_X | eta | tau | X | gap_Y | star gap | Y |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for spec in specs:
        try:
            dcr = {g: float(x["d"]) for x in jlines(os.path.join(out, spec, "crate_d.jsonl")) if x.get("cmd") == "d" for g in [x["gamma"]]}
            sx = json.load(open(os.path.join(out, spec, "scipy_x.json")))
            sy = json.load(open(os.path.join(out, spec, "scipy_y.json")))
        except Exception as e:
            P(f"| {spec} | missing: {e} |")
            ok = False
            continue
        for g in GAMMAS:
            k = repr(g)
            dc, dx, dy = dcr[g], sx["D"][k], sy["D"][k]
            gx, gy, gs = rel(dx, dc), rel(dy, dc), rel(dy, dx)
            eta, tau = sx["eta"].get(k), sx["tau"].get(k)
            floor = 3.0 * max(eta or 0.0, tau or 0.0)
            xs = "AGREE" if gx <= AGREE_BAR else ("FLOOR" if eta is not None and tau is not None and gx <= floor else "FAIL")
            ys = y_verdict(gy, gx, gs, xs)
            ok &= xs != "FAIL" and not ys.startswith("FAIL") and not ys.startswith("OPEN")
            fe = "" if eta is None else f"{eta:.1e}"
            ft = "" if tau is None else f"{tau:.1e}"
            P(f"| {spec} | {g:g} | {dc:.12e} | {dx:.12e} | {dy:.12e} | {gx:.2e} | {fe} | {ft} | {xs} | {gy:.2e} | {gs:.2e} | {ys} |")
    P()
    extra = [(spec, f) for spec in specs for f in sorted(glob.glob(os.path.join(out, spec, "scipy_t*.json")))]
    if extra:
        P("Supporting: scipy's D on a BVP star of a tighter tolerance against the crate's D")
        P("| star | BVP tol | gamma | D scipy | gap | gap (T10) |")
        P("|---|---|---|---|---|---|")
        for spec, f in extra:
            st = json.load(open(f))
            sy = json.load(open(os.path.join(out, spec, "scipy_y.json")))
            dcr = {x["gamma"]: float(x["d"]) for x in jlines(os.path.join(out, spec, "crate_d.jsonl")) if x.get("cmd") == "d"}
            for g in GAMMAS:
                P(f"| {spec} | {st['tol']:g} | {g:g} | {st['D'][repr(g)]:.12e} | {rel(st['D'][repr(g)], dcr[g]):.2e} | {rel(sy['D'][repr(g)], dcr[g]):.2e} |")
        P()
    P("STORED: scipy's D on the T10 star of this run against `I6-mac/data/dcmp_<spec>.json` (D_T10), bar %.0e" % STORED_BAR)
    P("| star | gamma | D now | D stored | relative gap | verdict |")
    P("|---|---|---|---|---|---|")
    for spec in specs:
        path = os.path.join(RAW6, "data", f"dcmp_{spec}.json")
        if not os.path.exists(path):
            continue
        st = {r["gamma"]: r["D_T10"] for r in json.load(open(path))["rows"]}
        sy = json.load(open(os.path.join(out, spec, "scipy_y.json")))
        for g in GAMMAS:
            gap = rel(sy["D"][repr(g)], st[g])
            good = gap <= STORED_BAR
            ok &= good
            P(f"| {spec} | {g:g} | {sy['D'][repr(g)]:.12e} | {st[g]:.12e} | {gap:.2e} | {'PASS' if good else 'FAIL'} |")
    P()
    open(os.path.join(out, "verdict.md"), "w").write("\n".join(lines) + "\n")
    return 0 if ok else 1


def control(out, specs):
    """a control fires when the check it breaks fails: zc1 breaks STAR, mext0 breaks X, a neighbor's stored table breaks STORED"""
    ok = True
    for spec in specs:
        f = os.path.join(out, spec, "star_mut_zc1.json")
        if spec != "weak" and os.path.exists(f):
            s = jlines(f)[0]
            e = rel(s["alpha_c"], alpha0(spec))
            fires = e > STAR_BAR
            ok &= fires
            print(f"control zc1 {spec}: |alpha_c/alpha_0 - 1| = {e:.3e} against the bar {STAR_BAR:.0e}: {'fires' if fires else 'DOES NOT FIRE'}", flush=True)
        f = os.path.join(out, spec, "crate_d_mut_mext0.jsonl")
        if os.path.exists(f):
            dm = {x["gamma"]: float(x["d"]) for x in jlines(f) if x.get("cmd") == "d"}
            sx = json.load(open(os.path.join(out, spec, "scipy_x.json")))
            sy = json.load(open(os.path.join(out, spec, "scipy_y.json")))
            for g in GAMMAS:
                if g in dm:
                    gap, gapy = rel(sx["D"][repr(g)], dm[g]), rel(sy["D"][repr(g)], dm[g])
                    fires = gap > AGREE_BAR and gapy > Y_BAR
                    ok &= fires
                    print(f"control mext0 {spec} gamma {g:g}: gap_X = {gap:.3e} against the bar {AGREE_BAR:.0e}, gap_Y = {gapy:.3e} against {Y_BAR:.0e}: {'fires' if fires else 'DOES NOT FIRE'}", flush=True)
    stored = {}
    for spec in COMPACT:
        path = os.path.join(RAW6, "data", f"dcmp_{spec}.json")
        if os.path.exists(path):
            stored[spec] = {r["gamma"]: r["D_T10"] for r in json.load(open(path))["rows"]}
    names = sorted(stored)
    for i, spec in enumerate(names):
        other = names[(i + 1) % len(names)]
        f = os.path.join(out, spec, "scipy_y.json")
        if spec in specs and other != spec and os.path.exists(f):
            sy = json.load(open(f))
            gap = max(rel(sy["D"][repr(g)], stored[other][g]) for g in GAMMAS)
            fires = gap > STORED_BAR
            ok &= fires
            print(f"control stored {spec} against the table of {other}: largest gap {gap:.3e} against the bar {STORED_BAR:.0e}: {'fires' if fires else 'DOES NOT FIRE'}", flush=True)
    return 0 if ok else 1


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("star", "steps", "reach", "ddsolve", "scipy", "crate", "xscipy", "miss"):
        s = sub.add_parser(name)
        s.add_argument("spec")
        s.add_argument("--out", required=True)
        if name in ("star", "steps", "reach", "ddsolve", "crate", "miss"):
            s.add_argument("--bin", required=True)
        if name in ("star", "crate", "miss"):
            s.add_argument("--mutate", default=None, required=(name == "miss"))
        if name == "xscipy":
            s.add_argument("--eta", action="store_true")
            s.add_argument("--tau", action="store_true")
        if name in ("miss", "ddsolve"):
            s.add_argument("--timeout", type=float, default=900.0)
        if name == "reach":
            s.add_argument("--rend", type=float, default=None)
        if name == "scipy":
            s.add_argument("--tol", type=float, default=1e-10)
    for name in ("verdict", "control"):
        s = sub.add_parser(name)
        s.add_argument("--out", required=True)
        s.add_argument("--specs", nargs="+", default=COMPACT + ["weak"])
    a = p.parse_args()
    if a.cmd == "verdict":
        return verdict(a.out, a.specs)
    if a.cmd == "control":
        return control(a.out, a.specs)
    return globals()["cmd_" + a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
