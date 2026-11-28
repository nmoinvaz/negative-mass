#!/usr/bin/env python3
"""G at D = 6, B = 0.15 and 0.2: the bisection of p*_h and its pair on a triangle that reaches t = 70 (#326).

    python3 drift_b6_long.py fate   --B=0.2 --hk=1 --A=<amplitude> --tcap=X --out=FILE.json        one fate run to #40's event, timed (the pilot and the controls RP)
    python3 drift_b6_long.py bisect --B=0.2 --hk=1 --out=DIR [--resume=POINTS.jsonl] [--tol=1e-12] [--capm=2.5,6]   throat_drift.job_bisect, the triangle sized per run (below)
    python3 drift_b6_long.py pair   --B=0.2 --hk=1 --delta=1e-10 --bis=DIR --out=DIR [--tcap=70]   throat_drift.job_stall with TCAP = tcap (the triangle and the slices t = 2 ... tcap - 3)
    python3 drift_b6_long.py analyze [--dev] [--mutate=NAME]                                       the checks BIS, RP, JOB6L, RDOT, NO6L (--dev: the development case; --mutate: the analysis without and with it)

The code that makes the runs is #255's `throat_drift.job_bisect` and `job_stall` and #225's `sweep`, imported unchanged (through #228's `g_d6.merged`); this file changes the size of the
triangle only, and lets a bisection use the stored points of an earlier bisection of the same (B, h). The fate of an amplitude and the cell and time of its event do not depend on the
triangle as long as the event lies inside it. The triangle of a bisection run (the reach X in t, logged as `X = ...` with the wall time of the run):

  * an amplitude in `--resume` (a stored bisection's points.jsonl) is not run: its stored fate, T and cell are returned, marked `memo`; `fate` runs of some of them are the checks RP;
  * any other amplitude: X = CAPM[0] ln(2 / (hi - lo)) + CAPM[1], never below the job's own cap (14 + ln(1/(hi - lo))/W), hi and lo the ends of the current bracket;
  * a run that ends with no event (fate 0) is repeated with X 1.4 times larger, at most 3 times (the job's own rule).
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g_d6                     # noqa: E402
import threshold as th          # noqa: E402
import throat_drift as td       # noqa: E402
import throat_locus as tl       # noqa: E402

SQ2 = math.sqrt(2.0)
LMUT = None
CAPM = (2.5, 6.0)               # X of a run at an amplitude nobody has run: 2.5 ln(2 / (hi - lo)) + 6 (the + side's T is 2.3 ln(1/d) - 5 at d = 1e-10 ... 4e-12 in #228's B = 0.2 record)
CAP_FLOOR = 15.0


def lmut(name):
    return LMUT == name


def load_points(path):
    """{A: stored point} of a stored bisection's points.jsonl (phase 'bisect': A, fate, T, cell)."""
    out = {}
    if path and os.path.exists(path):
        for l in open(path):
            p = json.loads(l)
            if p.get("phase") == "bisect":
                out[p["A"]] = dict(A=p["A"], fate=p["fate"], T=p["T"], cell=p["cell"], memo=True)
    return out


def install_cap(h, memo):
    """Replace throat_drift.fate_run by a wrapper that (i) returns the stored point of an amplitude that a stored bisection has run, marked memo (the fate is a function of the amplitude;
    the stored points are controlled by `fate` runs, check RP) and runs the others, (ii) sets the triangle per run: CAPM above, never below the job's own cap, and 1.4 times the last
    cap when the same amplitude is repeated after a run without an event. The sweep, the fate and the event are throat_drift.fate_run's."""
    orig = td.fate_run
    st = dict(lo=None, hi=None, A=None, cap=None, runs=0)

    def fate_run(n, B, h_, A, smax):
        if A in memo:
            print(f"    A = {A:.15e}: fate {memo[A]['fate']} T {memo[A]['T']} (stored, not run)", flush=True)
            return dict(memo[A])
        tjob = smax * h_ / SQ2
        if A == st["A"]:
            cap = st["cap"] * 1.4
        elif st["lo"] is None or st["hi"] is None:
            cap = tjob
        else:
            cap = max(CAP_FLOOR, CAPM[0] * math.log(2.0 / max(st["hi"] - st["lo"], 1e-15)) + CAPM[1])
        cap = max(cap, tjob)
        st["A"], st["cap"] = A, cap
        t0 = time.time()
        r = orig(n, B, h_, A, tl.tcap_smax(h_, cap))
        st["runs"] += 1
        if r["fate"] == -1:
            st["lo"] = A if st["lo"] is None else max(st["lo"], A)
        elif r["fate"] == 1:
            st["hi"] = A if st["hi"] is None else min(st["hi"], A)
        print(f"    X = {cap:.1f} for A = {A:.15e}: fate {r['fate']} T {r['T']} in {time.time() - t0:.0f} s", flush=True)
        return r
    td.fate_run = fate_run
    for A, p in memo.items():             # the stored points set the bracket the model reads
        if p["fate"] == -1:
            st["lo"] = A if st["lo"] is None else max(st["lo"], A)
        elif p["fate"] == 1:
            st["hi"] = A if st["hi"] is None else min(st["hi"], A)
    return orig


def cmd_fate(a):
    B, hk = float(a["B"]), int(a["hk"])
    h = th.CRIT["H"][4][hk]
    A, tcap = float(a["A"]), float(a["tcap"])
    t0 = time.time()
    r = td.fate_run(4, B, h, A, tl.tcap_smax(h, tcap))
    r.update(B=B, h=h, X=tcap, smax=tl.tcap_smax(h, tcap), secs=time.time() - t0)
    json.dump(r, open(a["out"], "w"), indent=1)
    print(json.dumps(r), flush=True)
    return r["fate"] != 0


def cmd_bisect(a):
    global CAPM
    g_d6.merged()
    if "tol" in a:                       # the bisection's tolerance (CRIT['bis_tol'], 1e-12 unless the README declares otherwise)
        td.CRIT["bis_tol"] = float(a["tol"])
    if "capm" in a:                      # the cap model's two constants (README part 3)
        CAPM = tuple(float(x) for x in a["capm"].split(","))
    print(f"tolerance {td.CRIT['bis_tol']:g}, cap model X = {CAPM[0]:g} ln(2/(hi - lo)) + {CAPM[1]:g}", flush=True)
    B, hk = float(a["B"]), int(a["hk"])
    h = th.CRIT["H"][4][hk]
    memo = load_points(a.get("resume"))
    print(f"resume: {len(memo)} stored amplitudes from {a.get('resume')}", flush=True)
    install_cap(h, memo)
    return td.job_bisect(6, B, hk, a["out"])


def cmd_pair(a):
    g_d6.merged()
    B, hk = float(a["B"]), int(a["hk"])
    tcap = float(a.get("tcap", 70.0))
    tl.TCAP = tcap
    print(f"X = {tcap:g} (TCAP of throat_locus; slices t = {tl.STALL['t_lo']:g} ... {tcap - 3.0:g})", flush=True)
    return td.job_stall(6, B, hk, a["out"], float(a.get("delta", td.CRIT["delta"])), pstar=float(a["pstar"]) if "pstar" in a else None, bis_dir=a.get("bis"))


# --------------------------------------------------------------------------------------------------------------------
# the analysis: the checks of RAW/README.md (BIS, RP, JOB6L, RDOT, NO6L), on the runs of this task and the stored runs of #228 and #325
# --------------------------------------------------------------------------------------------------------------------
RAW326 = os.path.expanduser(os.environ.get("DRIFT_B6_LONG_RAW", "~/Source/negative-mass-raw/I326-dh610"))
RAW325 = os.path.expanduser(os.environ.get("DRIFT_B6_RAW", "~/Source/negative-mass-raw/I325-dh610"))
RAW228 = g_d6.RAW
H = 0.0025
C = dict(
    Bs=(0.2, 0.15), delta=1e-10, X=70.0, bis_tol=1e-12, bis_secs=10800.0,       # BIS: hi - lo and the total cost of a bisection at h = 0.0025
    ts=(8.0, 10.0, 12.0), rdot_tol=1e-6, odd_max=3e-4, odd_win=(6.5, 12.0), vwin=0.5,   # RDOT: the local rdot at ts against the stored pair; NO6L: the pair's mean is the tuned member
    rp_n={0.2: 4, 0.15: 2},                                                      # RP: the number of controls of each B
)
MUTATIONS = dict(bis_tol="BIS", rp_shift="RP", fate_swap="JOB6L", rdot_off="RDOT", odd_scale="NO6L",       # name: the check whose verdict it must change (computed in dev, README parts 2 and 3)
                 hc_off="HC", hcd_off="HCDEL, HCOFF")
HC = dict(B=0.15, tol=2e-9, secs=7200.0, delta=1e-8, offset=1e-9, del_tol=1e-5, hc_tol=1e-4)                  # README part 3
results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def points_of(path):
    return [json.loads(l) for l in open(path) if json.loads(l).get("phase") == "bisect"]


def last_log_secs(log):
    """The wall time at the last 'bisect run' line of a bisection's log: '(cap X, N s)'."""
    last = None
    for l in open(log):
        if "bisect run" in l:
            last = l
    return float(last.rsplit(",", 1)[1].split("s)")[0])


def load_case(B, dev=False):
    """One case: the pair of record and the stored pair, the bisection, the stored points, the controls. dev: #228's pair at B = 0.1 (fates (-1, +1)) stands for both pairs and #325's
    bisection at B = 0.15 and its two end points for the bisection and the controls: the checks are run on data they must pass, to see each mutation change its check."""
    c = dict(B=B, dev=dev)
    if dev:
        pa = lambda sd: os.path.join(RAW228, "runs", "stall_drift", td.stall_name(6, 0.1, H, C["delta"], sd))
        c["new"] = c["old"] = td.load_pair(pa)
        bd = os.path.join(RAW325, "runs", "bisect", f"D6_B0.15_h{H:g}")
        c["bis"], c["stored_pts"], c["bis_cost"] = json.load(open(os.path.join(bd, "summary.json"))), points_of(os.path.join(bd, "points.jsonl")), 0.0
        ends = [p for p in c["stored_pts"] if p["A"] in (c["bis"]["lo"], c["bis"]["hi"])]
        c["rp"] = [dict(A=p["A"], fate=p["fate"], T=p["T"], cell=p["cell"]) for p in ends]
        c["rp_n"] = 2
        return c
    new = lambda sd: os.path.join(RAW326, "runs", "stall_drift", td.stall_name(6, B, H, C["delta"], sd))
    c["new"] = td.load_pair(new)
    if B == 0.2:
        old_dir, bd = os.path.join(RAW228, "runs", "stall_drift"), os.path.join(RAW228, "runs", "bisect", f"D6_B0.2_h{H:g}")
        c["stored_pts"], c["stored_cost"] = points_of(os.path.join(bd, "points.jsonl")), last_log_secs(os.path.join(RAW228, "runs", "bisect_B0.2_hk1", "job.log"))
        sm = os.path.join(RAW326, "runs", "bisect", f"D6_B0.2_h{H:g}", "summary.json")
        c["bis"] = json.load(open(sm)) if os.path.exists(sm) else None
        c["bis_cost"] = None if c["bis"] is None else c["stored_cost"] + c["bis"]["secs"]
        c["pstar_old"] = json.load(open(os.path.join(bd, "pstar_stopped.json")))["pstar"]
    else:
        old_dir, bd = os.path.join(RAW325, "runs", "stall_drift"), os.path.join(RAW325, "runs", "bisect", f"D6_B{B:g}_h{H:g}")
        c["bis"] = json.load(open(os.path.join(bd, "summary.json")))
        c["stored_pts"], c["bis_cost"] = points_of(os.path.join(bd, "points.jsonl")), c["bis"]["secs"]
        c["pstar_old"] = c["bis"]["pstar"]
    c["old"] = td.load_pair(lambda sd: os.path.join(old_dir, td.stall_name(6, B, H, C["delta"], sd)))
    c["rp"] = []
    for f in sorted(glob.glob(os.path.join(RAW326, "runs", f"rp_B{B:g}_*", "fate.json"))):
        r = json.load(open(f))
        c["rp"].append(dict(A=r["A"], fate=r["fate"], T=r["T"], cell=r["cell"]))
    c["rp_n"] = C["rp_n"][B]
    return c


def run_checks(c):
    B, tag = c["B"], f"B={c['B']:g}"
    # BIS
    s = c["bis"]
    if s is None:
        check(f"BIS[{tag}]", "the bisection of record finished", None, "not finished")
    else:
        tol = 1e-14 if lmut("bis_tol") else C["bis_tol"]
        w = s["hi"] - s["lo"]
        ok = w <= tol and not s.get("stopped") and not s.get("error") and c["bis_cost"] <= C["bis_secs"]
        check(f"BIS[{tag}]", f"the bisection reaches hi - lo <= {tol:g}, not stopped, total cost <= {C['bis_secs']:g} s", ok,
              f"hi - lo {w:.3e}, {s["runs"]} runs counted (stored points included), total cost {c['bis_cost']:.0f} s, p* {s['pstar']:.15e}")
    # RP
    stored = {p["A"]: p for p in c["stored_pts"]}
    keys = sorted(stored)
    if len(c["rp"]) < c["rp_n"]:
        check(f"RP[{tag}]", "the controls reproduce the stored points bit for bit", None, f"{len(c['rp'])} of {c['rp_n']} controls run")
    else:
        bad = []
        for r in c["rp"]:
            p = stored.get(r["A"])
            if lmut("rp_shift") and p is not None:         # rp_shift: each control against the neighbouring stored point
                k = keys.index(r["A"])
                p = stored[keys[k + 1 if k + 1 < len(keys) else k - 1]]
            if p is None or (r["fate"], r["T"], r["cell"]) != (p["fate"], p["T"], p["cell"]):
                bad.append(r["A"])
        check(f"RP[{tag}]", "the controls (fate runs of stored points at X = T + 2) reproduce fate, T and cell bit for bit", not bad, f"{len(c['rp']) - len(bad)} of {len(c['rp'])} equal")
    # the pair
    if c["new"] is None:
        for cid in ("JOB6L", "RDOT", "NO6L"):
            check(f"{cid}[{tag}]", "pair of record", None, "not run")
        return
    La, Lb = c["new"]
    X = La["meta"]["smax"] * La["h"] / SQ2
    fates = (La["meta"]["rec"]["fate40"], Lb["meta"]["rec"]["fate40"])
    if lmut("fate_swap"):
        fates = (fates[1], fates[0])
    Ts = (La["meta"]["rec"]["T40"], Lb["meta"]["rec"]["T40"])
    inside = all(t is not None and t < X for t in Ts)
    check(f"JOB6L[{tag}]", "the pair p* -/+ 1e-10 has fates (-1, +1), both events inside the triangle", fates == (-1, 1) and inside,
          f"fates {fates}, T = {Ts[0]}, {Ts[1]}, X = {X:.2f}, runs {La['meta']['secs']:.0f} s and {Lb['meta']['secs']:.0f} s, p* {La['meta']['pstar']:.15e}")
    S = td.pair_series(La, Lb)
    So = td.pair_series(*c["old"]) if c["old"] is not None else None
    if So is None:
        check(f"RDOT[{tag}]", "the stored pair", None, "missing")
    else:
        d = []
        for t in C["ts"]:
            n_, o_ = g_d6.rdot_at(S, t, C["vwin"]), g_d6.rdot_at(So, t, C["vwin"])
            n_ += 2e-6 if lmut("rdot_off") else 0.0
            d.append((t, n_, o_, n_ - o_))
        ok = all(np.isfinite(x[3]) and abs(x[3]) <= C["rdot_tol"] for x in d)
        check(f"RDOT[{tag}]", f"rdot at t = 8, 10, 12 equals the stored pair's to {C['rdot_tol']:g}", ok, "; ".join(f"t={t:g}: {n_:.6f} vs {o_:.6f} ({dd:+.1e})" for t, n_, o_, dd in d))
    w = (S["t"] >= C["odd_win"][0]) & (S["t"] <= C["odd_win"][1])
    odd = float(np.max(np.abs(S["odd"][w]))) * (1e4 if lmut("odd_scale") else 1.0) if w.any() else float("inf")
    check(f"NO6L[{tag}]", f"max |odd| over t in {C['odd_win']} is at most {C['odd_max']:g}: the pair's mean is the tuned member", odd <= C["odd_max"], f"max |odd| {odd:.2e}")


def post_hoc(c):
    """Post hoc, gates nothing: the pair of record's local rdot, r_th - 1 and |odd| every 2 in t up to the end of the series, the stored pair's rdot where it has one, and the largest difference
    on the slices both pairs have (the longer triangle against the stored one)."""
    if c["new"] is None:
        return
    S = td.pair_series(*c["new"])
    So = td.pair_series(*c["old"]) if c["old"] is not None else None
    print(f"  post hoc, B = {c['B']:g}: the pair's mean series ends at t = {S['t'][-1]:.2f} (stored pair: {So['t'][-1]:.2f}); T of the events {c['new'][0]['meta']['rec']['T40']:.2f} (-), {c['new'][1]['meta']['rec']['T40']:.2f} (+)")
    print("       t    r_th - 1    rdot(new)   rdot(stored)    max|odd| to t")
    for t in np.arange(8.0, S["t"][-1] - 0.5, 2.0):
        k = int(np.argmin(np.abs(S["t"] - t)))
        o = float(np.max(np.abs(S["odd"][:k + 1])))
        rn = g_d6.rdot_at(S, t, C["vwin"])
        ro = g_d6.rdot_at(So, t, C["vwin"]) if So is not None and t <= So["t"][-1] - 0.5 else float("nan")
        print(f"    {t:5.1f}  {S['r'][k] - 1:10.6f}  {rn:10.6f}  {ro:12.6f}  {o:12.2e}")
    if So is not None:
        common = np.intersect1d(S["s"], So["s"])
        i1, i2 = np.searchsorted(S["s"], common), np.searchsorted(So["s"], common)
        print(f"  slices in common {len(common)}: max |dr| {np.max(np.abs(S['r'][i1] - So['r'][i2])):.2e}, max |dtau| {np.max(np.abs(S['tau'][i1] - So['tau'][i2])):.2e}, "
              f"p* shift {c['new'][0]['meta']['pstar'] - c['pstar_old']:+.2e}")


def hc_pairs(dev=False):
    """The pairs of the resolution check HC (README part 3): the centered pair and the offset pair at h = 0.0025, the pair at h = 0.00125, the pair of record, the bisection at h = 0.00125."""
    if dev:         # the development case: #228's B = 0.1 pairs at the two h stand for the three pairs, #325's bisection at B = 0.15 for the bisection
        pa = lambda h: td.load_pair(lambda sd: os.path.join(RAW228, "runs", "stall_drift", td.stall_name(6, 0.1, h, C["delta"], sd)))
        bd = os.path.join(RAW325, "runs", "bisect", f"D6_B0.15_h{H:g}")
        return dict(c25=pa(0.0025), off=pa(0.0025), c125=pa(0.00125), rec=pa(0.0025), bis=json.load(open(os.path.join(bd, "summary.json"))))
    B = HC["B"]
    nm = lambda h, d, base="stall_drift": (lambda sd: os.path.join(RAW326, "runs", base, td.stall_name(6, B, h, d, sd)))
    sm = os.path.join(RAW326, "runs", "bisect_hc", f"D6_B{B:g}_h0.00125", "summary.json")
    return dict(c25=td.load_pair(nm(0.0025, HC["delta"])), off=td.load_pair(nm(0.0025, HC["delta"], "stall_drift_off")), c125=td.load_pair(nm(0.00125, HC["delta"])),
                rec=td.load_pair(nm(0.0025, C["delta"])), bis=json.load(open(sm)) if os.path.exists(sm) else None)


def run_hc(P, dev=False):
    tag = "dev" if dev else f"B={HC['B']:g}"
    s = P["bis"]
    if s is None:
        check(f"HCBIS[{tag}]", "the bisection at h = 0.00125 finished", None, "not finished")
    else:
        ok = s["hi"] - s["lo"] <= HC["tol"] and not s.get("stopped") and not s.get("error") and s["secs"] <= HC["secs"]
        check(f"HCBIS[{tag}]", f"hi - lo <= {HC['tol']:g}, not stopped, within {HC['secs']:g} s", ok, f"hi - lo {s['hi'] - s['lo']:.3e}, {s['runs']} runs, {s['secs']:.0f} s, p* {s['pstar']:.15e}")
    ser, rd, ok_all = {}, {}, True
    for k in ("c25", "off", "c125", "rec"):
        if P[k] is None:
            continue
        La, Lb = P[k]
        S = td.pair_series(La, Lb)
        ser[k] = S
        rd[k] = [g_d6.rdot_at(S, t, C["vwin"]) for t in C["ts"]]
        if k == "c125" and lmut("hc_off"):
            rd[k] = [x + 2e-4 for x in rd[k]]
        if k == "c25" and lmut("hcd_off"):
            rd[k] = [x + 2e-5 for x in rd[k]]
    jb, no = [], []
    for k in ("c25", "c125"):
        if k in ser:
            La, Lb = P[k]
            X = La["meta"]["smax"] * La["h"] / SQ2
            fates = (La["meta"]["rec"]["fate40"], Lb["meta"]["rec"]["fate40"])
            Ts = (La["meta"]["rec"]["T40"], Lb["meta"]["rec"]["T40"])
            jb.append(fates == (-1, 1) and all(t is not None and t < X for t in Ts))
            w = (ser[k]["t"] >= C["odd_win"][0]) & (ser[k]["t"] <= C["odd_win"][1])
            no.append(float(np.max(np.abs(ser[k]["odd"][w]))))
            tm = float(ser[k]["t"][w][int(np.argmax(np.abs(ser[k]["odd"][w])))])
            print(f"    h = {La['h']:g}: p_mid {La['meta']['pstar']:.15e}, fates {fates}, T = {Ts[0]:.2f}, {Ts[1]:.2f}, X = {X:.1f}, max |odd| {no[-1]:.2e} at t = {tm:.2f}", flush=True)
    if "c25" in ser and "c125" in ser:
        if lmut("fate_swap"):
            jb = [False] * len(jb)
        check(f"HCJOB[{tag}]", "the pairs at delta = 1e-8, both h: fates (-1, +1), events inside the triangle", all(jb), "")
        check(f"HCNO[{tag}]", f"max |odd| over t in {C['odd_win']} at most {C['odd_max']:g}, both h", (max(no) * (1e4 if lmut("odd_scale") else 1.0)) <= C["odd_max"], f"{no[0]:.2e} (h = 0.0025), {no[1]:.2e} (h = 0.00125)")
    else:
        for cid in ("HCJOB", "HCNO"):
            check(f"{cid}[{tag}]", "pairs of the resolution check", None, "the pair at h = 0.00125 is missing" + (f"; so far at h = 0.0025: fates ok {jb}, max |odd| {no}" if jb else ""))

    def cmp(a, b, bar, cid, text):
        if a not in ser or b not in ser:
            check(f"{cid}[{tag}]", text, None, "pair missing")
            return
        d = [x - y for x, y in zip(rd[a], rd[b])]
        check(f"{cid}[{tag}]", f"{text} to {bar:g}", all(np.isfinite(x) and abs(x) <= bar for x in d), "; ".join(f"t={t:g}: {rd[a][i]:.6f} vs {rd[b][i]:.6f} ({d[i]:+.1e})" for i, t in enumerate(C["ts"])))
    cmp("c25", "rec", HC["del_tol"], "HCDEL", "rdot of the pair at p* -/+ 1e-8 equals the pair of record's (1e-10), h = 0.0025,")
    cmp("off", "c25", HC["del_tol"], "HCOFF", "rdot of the pair at p* + 1e-9 -/+ 1e-8 equals the centered pair's, h = 0.0025,")
    cmp("c125", "c25", HC["hc_tol"], "HC", "rdot at h = 0.00125 equals h = 0.0025 (both -/+ 1e-8)")
    if "c125" in ser and "c25" in ser and not dev:      # post hoc, gates nothing: the exponent of rdot between B = 0.1 and 0.15 at each h (#228's pairs at B = 0.1), and the HC differences' share of it
        ex = {}
        for h, k in ((0.0025, "c25"), (0.00125, "c125")):
            S01 = td.pair_series(*td.load_pair(lambda sd: os.path.join(RAW228, "runs", "stall_drift", td.stall_name(6, 0.1, h, C["delta"], sd))))
            ex[h] = [math.log(rd[k][i] / g_d6.rdot_at(S01, t, C["vwin"])) / math.log(HC["B"] / 0.1) for i, t in enumerate(C["ts"])]
            print(f"    post hoc: exponent of rdot between B = 0.1 and 0.15 at h = {h:g}, t = 8, 10, 12: " + ", ".join(f"{x:.4f}" for x in ex[h]), flush=True)
        print("    post hoc: resolution part (h = 0.00125 minus 0.0025): " + ", ".join(f"{a - b:+.4f}" for a, b in zip(ex[0.00125], ex[0.0025])), flush=True)


def cmd_analyze(a, mut=None):
    global LMUT
    LMUT = mut
    results.clear()
    g_d6.merged()
    dev = "dev" in a
    for B in ((0.1,) if dev else C["Bs"]):
        print(f"\n---- B = {B:g}{' (development case: #228 pair at B = 0.1, #325 bisection at B = 0.15)' if dev else ''} ----", flush=True)
        c = load_case(B, dev)
        run_checks(c)
        if not dev:
            post_hoc(c)
    print(f"\n---- the resolution check HC at B = {HC['B']:g}{' (development case: #228 pairs at B = 0.1)' if dev else ''} ----", flush=True)
    run_hc(hc_pairs(dev), dev)
    bad = [c for c, v in results if v is False]
    print(f"\n{sum(1 for _, v in results if v)} of {len(results)} checks pass, {sum(1 for _, v in results if v is None)} skipped, {len(bad)} fail" + (f": {', '.join(bad)}" if bad else ""))
    return dict(results)


def cmd_mutate(a):
    base = cmd_analyze(a)
    print("\n==== baseline done; now the mutation ====\n", flush=True)
    mm = cmd_analyze(a, a["mutate"])
    changed = sorted({k.split("[")[0] for k in set(base) | set(mm) if base.get(k) != mm.get(k)})
    print(f"\nmutation {a['mutate']}: verdicts changed against the unmutated analysis: {changed}; declared: [{MUTATIONS.get(a['mutate'])}]")
    return True


def main():
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    a = {}
    for x in rest:
        if x.startswith("--") and "=" in x:
            k, v = x[2:].split("=", 1)
            a[k] = v
        elif x.startswith("--"):
            a[x[2:]] = "1"
    import platform
    la = open("/proc/loadavg").read().split()[:3] if platform.system() == "Linux" else ["?"]
    print(f"drift_b6_long.py {cmd} {a}: numba {td.dn.nb.__version__ if td.dn.HAVE_NUMBA else 'absent'}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, "
          f"load average at start {' '.join(la)}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    t0 = time.time()
    fn = dict(fate=cmd_fate, bisect=cmd_bisect, pair=cmd_pair, analyze=lambda a: (cmd_mutate(a) if "mutate" in a else (lambda r: not any(v is False for v in r.values()))(cmd_analyze(a)))).get(cmd)
    if fn is None:
        sys.exit(f"unknown command {cmd}")
    ok = fn(a)
    print(f"{time.time() - t0:.1f} s", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
