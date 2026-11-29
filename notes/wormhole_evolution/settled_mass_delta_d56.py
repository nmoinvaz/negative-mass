#!/usr/bin/env python3
"""Family G's settled mass against delta and its stall member at D = 5 and 6 (#298).

#246's apparent-horizon chain at D = 5, 6 (settled_mass_d56.py: #41's chain, K = 28, M = r^(n-1)/2 on the horizon) for family G at A = p*_h - delta, and the static
member the data stall near (throat radius r_th, asymmetry gamma_1, speed dr_th/dtau) at departure, measured by #267's reading (settled_mass_b.py's pair, slices and
`member_at`, #225's throat_locus.py) carried to ND = 3, 4. The settled mass is set against the member's radius at departure.

A thin driver. It imports settled_mass_d56.py (#246; and through it settled_mass.py, settled_mass_g.py, threshold.py, dn.py), settled_mass_b.py (#266),
settled_mass_member.py (#267), throat_locus.py (#225) and throat_drift.py (#255), all unchanged.

    python3 settled_mass_delta_d56.py pstar   --n=N --k=K --out=DIR                 copy #246's p*_h of G (D = N + 2, h index K) into DIR, in both layouts
    python3 settled_mass_delta_d56.py job     --n=N --k=K --e=E --out=DIR [--dxp=X]  #246's chain at p*_h - 10^-E (series of M_AH)
    python3 settled_mass_delta_d56.py member  --n=N --k=K --e=E --out=DIR            the pair p*_h -/+ 10^-E kept whole: locus, profile slices, member rows
    python3 settled_mass_delta_d56.py read    --n=N --root=DIR --pstar=DIR [--k=K --e=E]   the member at departure and the plateau of the stored runs (development)
    python3 settled_mass_delta_d56.py planted [--cases=5G,5W,6G,6W] [--mutate=NAME] planted cases (Tangherlini through the chain, member extraction, departure time, function tests)
    python3 settled_mass_delta_d56.py analyze --root=DIR[,DIR2] --pstar=DIR [--mutate=NAME]   every check and table from the stored runs (a run is read from the first root that holds it)

Units: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, D = n + 2, M = r^(n-1)/2 on the apparent horizon (r_+ = 0), t = (x+ + x-)/sqrt2.
Status words as in AGENTS.md: every mass and every member parameter is numerical evidence.
"""
import contextlib
import json
import math
import os
import resource
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_d56 as d56     # noqa: E402  (#246's driver: the chain at D = 5, 6, the planted Tangherlini)
import settled_mass_b as b         # noqa: E402  (#266's pair, slices, departure time, member_at)
import settled_mass_member as mem  # noqa: E402  (#267's pair arrays and speed reading)
dn, sm, smg, th, tl = d56.dn, d56.sm, d56.smg, d56.th, b.tl

SQ2 = math.sqrt(2.0)
MUT = None
CMD = None
FAM, B0 = "G", 0.1
NS = (3, 4)                                                  # D = 5, 6
KS = (1, 2)                                                  # #246's finest two h per D (k = 0, 1, 2 coarse to fine): the two of the relation and of the acceptance
KALL = (0, 1, 2)                                             # k = 0, the coarsest h of #246, is read only for the observed order in h
E_ALL = (11, 10, 9, 8, 7, 6)                                 # delta = 10^-e, fine to coarse: the coordinator's six (>= 10 x the roundoff floor of p*_h, #227); 1e-4 (e = 4) has no stall and is a development record only
DXP = {(4, 11): 18.0}                                        # the horizon's x+ span after formation (#246's dxp = 14 ends D = 6, delta = 1e-11 at e^{-f} = 3.4e8, 'columns exhausted')
I246 = os.path.expanduser("~/Source/negative-mass-raw/I246-dh610")
I267 = os.path.expanduser("~/Source/negative-mass-raw/I267-mac")
EPS_DEP, EPS_ALT = 1e-3, 1e-2                                # #267's departure definition and its post hoc alternative


def mut(name):
    return MUT == name


def delta_of(e):
    return 10.0 ** (-float(e))                               # the chain and the pair use the same double, as #267's `delta_of`


def set_nd(n):
    """Select the dimension in the imported modules; the fit cache of #266's `refit` is keyed without n, so it is emptied."""
    b.ND = n
    b._FIT.clear()


def tag_of(n, k):
    return f"D{n + 2}_G_k{k}"


# --------------------------------------------------------------------------------------------------------------------
# p*_h (#246's, read) and the runs
# --------------------------------------------------------------------------------------------------------------------
def pstar_cmd(n, k, out):
    """#246's p*_h of G at (n, k) copied into `out`: as #246's own json (the layout of settled_mass_d56.job_cmd) and as the summary #266's `member_cmd` reads."""
    src = os.path.join(I246, "runs", f"pstar_D{n + 2}_G_k{k}.json")
    pj = json.load(open(src))
    os.makedirs(out, exist_ok=True)
    json.dump(pj, open(os.path.join(out, os.path.basename(src)), "w"), indent=1)
    h = pj["h"]
    pb = os.path.join(out, "G_B0.1", f"h{h:g}", "pstar")
    os.makedirs(pb, exist_ok=True)
    json.dump(dict(fam=FAM, B=B0, h=h, ps=pj["ps"], lo=pj["lo"], hi=pj["hi"], source=src.replace(os.path.expanduser("~"), "~"), n=n, k=k), open(os.path.join(pb, "summary.json"), "w"), indent=1)
    print(json.dumps(dict(n=n, k=k, h=h, ps=pj["ps"], hi_lo=pj["hi"] - pj["lo"])), flush=True)


def pstar_of(pdir, n, k):
    return json.load(open(os.path.join(pdir, f"pstar_D{n + 2}_G_k{k}.json")))


def job_cmd(n, k, e, out, pdir, dxp=None):
    """The chain at A = p*_h - 10^-e: #246's `job_cmd` unchanged (fates at p*_h -/+ delta, then #41's chain to e^{-f} = 4.0e8 on the horizon), with dxp from DXP unless given."""
    dxp = DXP.get((n, e)) if dxp is None else dxp
    d56.job_cmd(n, FAM, k, delta_of(e), out, pdir, **({} if dxp is None else dict(dxp=float(dxp))))


def member_cmd(n, k, e, out, pdir):
    """#266's `member_cmd` at the pair p*_h -/+ 10^-e at D = n + 2: whole runs through throat_locus.sweep, the locus, profile slices every 0.5 in t, the member fitted on each."""
    set_nd(n)
    pj = pstar_of(pdir, n, k)
    t0 = time.time()
    b.member_cmd(FAM, B0, pj["h"], out, os.path.join(pdir), e=float(e))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    json.dump(dict(n=n, D=n + 2, k=k, e=e, h=pj["h"], ps=pj["ps"], secs=round(time.time() - t0, 1), maxrss_MB=round(rss, 1)), open(os.path.join(out, "summary.json"), "w"), indent=1)


# --------------------------------------------------------------------------------------------------------------------
# readings from the stored runs
# --------------------------------------------------------------------------------------------------------------------
def load_member(base, h):
    return dict(h=h, loc=dict(np.load(base + "/locus.npz")), m=json.load(open(base + "/member.json")))


def member_reading(base, h, n, eps=EPS_DEP):
    """#267's reading at departure (the unstable mode's part of the pair reaches eps of r_th; the member fitted on the pair's mean profile by #225's fit_asym) at D = n + 2:
    t_dep, r_th, s_th, gamma_1, the fit's rms residual at the two slices around it, and dr_th/dtau of the pair's mean at t_dep (#255's local slope)."""
    set_nd(n)
    e = load_member(base, h)
    m = b.member_at(e, eps, "m")
    rows = e["m"]["rows"]
    ts = np.array([r["t"] for r in rows])
    if np.isfinite(m["t_dep"]) and ts[0] <= m["t_dep"] <= ts[-1]:
        k = min(max(int(np.searchsorted(ts, m["t_dep"])), 1), len(rows) - 1)
        m["rms"] = float(max(rows[k - 1]["rms_m"], rows[k]["rms_m"]))
        m["speed"] = mem.speed_at(e["loc"], m["t_dep"])
    else:
        m["rms"], m["speed"] = float("nan"), float("nan")
    m["eps"] = eps
    return m


def load_chain(base, n, h):
    s = dict(np.load(base + "/series.npz"))
    i = json.load(open(base + "/summary.json"))
    return s, i, d56.summary_n(s, h, n)


def read_cmd(n, root, pdir, ks=KS, es=E_ALL):
    """Development listing: for each (k, e) with stored runs under `root`: the plateau of M_AH and the member at departure (eps = 1e-3 and 1e-2)."""
    print(f"D = {n + 2}: h, e, T40(-), T40(+), M plateau (last 1.0 of x+), flux05, t_dep, r_th, gamma_1, speed, rms | eps = 1e-2: t_dep, r_th, gamma_1")
    for k in ks:
        pj = pstar_of(pdir, n, k)
        h = pj["h"]
        for e in es:
            base = os.path.join(root, tag_of(n, k), f"e{e}")
            try:
                s, i, q = load_chain(base + "/chain", n, h)
            except Exception as ex:
                print(f"  k = {k} e = {e}: no chain ({ex!r})")
                continue
            line = f"  h = {h:.6g} e = {e:>2}: T {i['point']['T']:.3f}/{i['up']['T']:.3f} plat {q['plat1']:.6f} flux {q['flux05']:.1e} F_end {s['F'][-1]:.3g} {i['secs']:.0f}s {i['maxrss_MB']:.0f}MB"
            try:
                m3 = member_reading(base + "/member", h, n, EPS_DEP)
                m2 = member_reading(base + "/member", h, n, EPS_ALT)
                line += (f" | t_dep {m3['t_dep']:.3f} r_th {m3['r_th']:.6f} g1 {m3['g1']:.6f} rdot {m3['speed']:+.5f} rms {m3['rms']:.1e}"
                         f" | eps 1e-2: {m2['t_dep']:.3f} {m2['r_th']:.6f} {m2['g1']:.6f}")
            except Exception as ex:
                line += f" | no member ({ex!r})"
            print(line, flush=True)


# --------------------------------------------------------------------------------------------------------------------
# declared bars (the raw README, written before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
CRIT = dict(
    plat_bar=1e-4, flux_bar=1e-5,                 # SETT: #246's RC8 at K = 28 (plateau change over the last 1.0, mean horizon flux over the last 0.5)
    rep_bar=1e-10,                                # REP: the chain at delta = 1e-8, 1e-6 equals #246's (same machine, same code: bit for bit expected)
    hst_bar=1e-4,                                 # HST: the member at departure at the two h, relative (the issue's acceptance)
    t_floor=6.0,                                  # departure_time's t_min (#266): a reading at the floor is not a departure
    step_res=3.0,                                 # FUNC-a: a step of r_th counts as resolved when it is 3 times the h difference of r_th there
    func_b_fac=2.0,                               # FUNC-b: the pooled quadratic's residual is at most this multiple of the largest h difference of M
    prop_bar=5e-3,                                # PROP: spread of M / r_th^(n-1) over the delta at one h (relative to its mean)
    traj_t=(9.0, 10.0, 11.0), traj_odd=3e-4, traj_bar=2e-5,
    pm_g=1e-5, pm_r=1e-6, pm_m=1e-4, dep_bar=2e-5,
)
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} post hoc, gating nothing), {nfail} gating checks failed, {nph} post hoc checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        want = sorted(MUTATIONS.get(MUT, {}).get(CMD, []))
        print(f"mutation {MUT}: fired {fired}, declared {want}: {'MATCH' if fired == want else 'DIFFERENT'}")
        return 0 if fired == want else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# the function tests (pure functions of the readings, so that planted data go through the same code)
# --------------------------------------------------------------------------------------------------------------------
def func_a(r, M, ur):
    """FUNC-a. r, M: arrays over the delta, ordered from the largest delta to the smallest (the departure runs later); ur: the h difference of r at each delta.
    Every step must be resolved in r (|dr| >= step_res x the larger of the two h differences) and r and M must move the same way: M is then single valued in r."""
    dr, dM = np.diff(r), np.diff(M)
    u = np.maximum(ur[:-1], ur[1:])
    res = np.abs(dr) >= CRIT["step_res"] * u
    same = np.sign(dr) == np.sign(dM)
    if mut("fa_nosign"):
        same = np.ones_like(same, bool)
    ok = bool(np.all(res & same & (dr != 0)))
    return ok, res, same


def hst_ok(a, b):
    """HST: two readings of the member at the two h agree to hst_bar relative."""
    bar = 1e-3 if mut("hst_loose") else CRIT["hst_bar"]
    return abs(a - b) / abs(b) <= bar


def prop_spread(y):
    """PROP: the relative spread (max - min) / mean of M / r_th^(n-1) over the delta, and whether it is within prop_bar."""
    sp = (np.max(y) - np.min(y)) / np.mean(y)
    return sp, sp <= (0.5 if mut("prop_loose") else CRIT["prop_bar"])


def func_b(x, M, bar):
    """FUNC-b. x, M: the pooled points of the two h; the least-squares quadratic M = c0 + c1 x + c2 x^2; returns (ok, coefficients, max residual)."""
    A = np.stack([np.ones_like(x), x, x * x], 1)
    c = np.linalg.lstsq(A, M, rcond=None)[0]
    res = float(np.max(np.abs(A @ c - M)))
    return res <= bar * (1e3 if mut("func_loose") else 1.0), c, res


def func_loo(x, M, k):
    """The quadratic fitted without the points of delta index k (all h) and its error at them (post hoc)."""
    idx = np.array([j for j in range(len(x)) if j % 6 != k])
    A = np.stack([np.ones_like(x), x, x * x], 1)
    c = np.linalg.lstsq(A[idx], M[idx], rcond=None)[0]
    return float(np.max(np.abs(A[~np.isin(np.arange(len(x)), idx)] @ c - M[~np.isin(np.arange(len(x)), idx)])))


# --------------------------------------------------------------------------------------------------------------------
# loading the runs
# --------------------------------------------------------------------------------------------------------------------
def member_of(base, h, n, eps):
    if mut("rth_side"):
        set_nd(n)
        e = load_member(base, h)
        m = b.member_at(e, eps, "a")
        rows = e["m"]["rows"]
        ts = np.array([r["t"] for r in rows])
        k_ = min(max(int(np.searchsorted(ts, m["t_dep"])), 1), len(rows) - 1) if np.isfinite(m["t_dep"]) and ts[0] <= m["t_dep"] <= ts[-1] else None
        m.update(rms=float(max(rows[k_ - 1]["rms_a"], rows[k_]["rms_a"])) if k_ else float("nan"), speed=mem.speed_at(e["loc"], m["t_dep"]), eps=eps)
        return m
    return member_reading(base, h, n, eps)


def run_base(roots, n, k, e, part):
    """The first root that holds a finished (rc 0) job of `part` ('job' or 'member') for (n, k, e), else the first root."""
    for r in roots:
        base = os.path.join(r, tag_of(n, k), f"e{e}")
        try:
            if int(open(f"{base}/logs/{part}.rc").read()) == 0:
                return base
        except Exception:
            pass
    return os.path.join(roots[0], tag_of(n, k), f"e{e}")


def load_all(roots, pdir):
    D = {}
    for n in NS:
        for k in KALL:
            pj = pstar_of(pdir, n, k)
            h = pj["h"]
            for e in E_ALL:
                bj, bm = run_base(roots, n, k, e, "job"), run_base(roots, n, k, e, "member")
                d = dict(n=n, k=k, e=e, h=h, ps=pj["ps"], base=bj, base_member=bm)
                try:
                    d["rc"] = (int(open(bj + "/logs/job.rc").read()), int(open(bm + "/logs/member.rc").read()))
                    d["S"], d["I"], d["Q"] = load_chain(bj + "/chain", n, h)
                    d["m3"] = member_of(bm + "/member", h, n, EPS_ALT * 10 if mut("eps_dep") else EPS_DEP)
                    d["m2"] = member_of(bm + "/member", h, n, EPS_ALT)
                    d["loc"] = dict(np.load(bm + "/member/locus.npz"))
                    d["msum"] = json.load(open(bm + "/member/summary.json"))
                except Exception as ex:
                    d["err"] = repr(ex)
                D[(n, k, e)] = d
    return D


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored runs
# --------------------------------------------------------------------------------------------------------------------
def cid(base, n):
    return f"{base}-{n + 2}"


def pstar_dec(e):
    return 10.0 ** (-e)


def plat_of(d):
    q = d["Q"]
    return q["plat1"]


def defined(d, floor=None):
    m = d["m3"]
    fl = CRIT["t_floor"] + 0.05 if floor is None else floor
    return bool(np.isfinite(m["t_dep"]) and m["t_dep"] > fl and np.isfinite(m["r_th"]) and np.isfinite(m["g1"]))


def series_s246(n, k, delta, fam="G"):
    s, i = d56.load_run(I246, d56.tag_of(n, fam, k, delta))
    return s, i


def analyze_cmd(roots, pdir):
    t0 = time.time()
    D = load_all(roots, pdir)
    errs = {key: d["err"] for key, d in D.items() if "err" in d}
    ok_runs = [key for key, d in D.items() if "err" not in d]
    bad = [key for key in ok_runs if D[key]["rc"] != (0, 0)]
    if mut("rc_fake") and ok_runs:
        bad = bad + [ok_runs[0]]
    check("RUNS", f"all {len(D)} chain and pair runs finished with exit code 0 and are readable", not errs and not bad and len(ok_runs) == len(D),
          f"unreadable {sorted(errs)}; nonzero rc {sorted(bad)}" if (errs or bad) else f"{len(ok_runs)} runs")
    if errs:
        for k_, v in sorted(errs.items()):
            print(f"    missing {k_}: {v}")
    D = {key: d for key, d in D.items() if "err" not in d}
    F1K = d56.CRITD["F1"] * 2.0 ** d56.CRITD["K"]
    # SETT and REP ------------------------------------------------------------------------------------------------------
    for n in NS:
        det, ok = [], True
        for (n_, k, e), d in sorted(D.items()):
            if n_ != n:
                continue
            S, I, Q = d["S"], d["I"], d["Q"]
            if mut("short_limit"):
                S = d56.at_limit(S, 1.57e6)
                Q = d56.summary_n(S, d["h"], n)
            g = (I["status"] == "limit" and 0.5 * F1K <= S["F"][-1] < F1K and S["edge"].min() >= I["Nc"] / 8 and abs(Q["dplat"]) <= CRIT["plat_bar"] and Q["flux05"] <= CRIT["flux_bar"])
            ok &= bool(g)
            det.append(f"k{k}e{e}: F_end {S['F'][-1]:.3g}, dplat {Q['dplat']:+.1e}, flux {Q['flux05']:.1e}")
        check(cid("SETT", n), f"D = {n + 2}: every chain ends at the limit e^{{-f}} = {F1K:.3g} (>= half), horizon >= Nc/8 cells from the box edges, and M_AH has settled (plateau change over the last 1.0 <= {CRIT['plat_bar']:g}, "
              f"mean flux over the last 0.5 <= {CRIT['flux_bar']:g})", ok, "; ".join(det))
    rep_ok, det = True, []
    for (n, k, e), d in sorted(D.items()):
        if e not in (8, 6):
            continue
        s246, i246 = series_s246(n, k, 10.0 ** (-e))
        q246 = d56.summary_n(s246, d["h"], n)
        diff = abs(d["Q"]["plat1"] - q246["plat1"]) + (1e-6 if mut("rep_shift") else 0.0)
        dT = abs(d["I"]["point"]["T"] - i246["point"]["T"]) + abs(d["I"]["up"]["T"] - i246["up"]["T"])
        rep_ok &= diff <= CRIT["rep_bar"] and dT == 0.0
        det.append(f"D{n + 2}k{k}e{e}: {diff:.1e}")
    check("REP", f"the chain at delta = 1e-8 and 1e-6 reproduces #246's plateau (|diff| <= {CRIT['rep_bar']:g}) and both lifetimes exactly, at both h and both D", rep_ok, "; ".join(det))

    # tables and the readings --------------------------------------------------------------------------------------------
    A = {}
    for n in NS:
        print(f"\n== D = {n + 2}: family G, B = 0.1; delta = 10^-e; k = 2 is the finest h ({pstar_of(pdir, n, 2)['h']:.6g}), k = 1 the next ({pstar_of(pdir, n, 1)['h']:.6g}), k = 0 the coarsest ({pstar_of(pdir, n, 0)['h']:.6g}, the order in h only)")
        print("    e   k   t_dep    r_th      gamma_1   rdot_th   fit rms  | M plateau  M/r_th^(n-1)  local exponent dlnM/dlnr_th | T- / T+ ")
        for k in (2, 1, 0):
            rows = []
            for e in E_ALL[::-1]:          # coarse delta first: e = 6, 7, 8, 9, 10, 11
                d = D.get((n, k, e))
                if d is None:
                    continue
                rows.append(d)
            prev = None
            for d in rows:
                m = d["m3"]
                M = d["Q"]["plat1"]
                x = m["r_th"] ** (n - 1)
                p = (math.log(M / prev[0]) / math.log(m["r_th"] / prev[1])) if prev is not None and np.isfinite(m["r_th"]) and m["r_th"] != prev[1] else float("nan")
                print(f"    {d['e']:>2}  {k}  {m['t_dep']:7.3f}  {m['r_th']:.6f}  {m['g1']:.6f}  {m['speed']:+.5f}  {m['rms']:.1e}  | {M:.6f}  {M / x:.6f}   {p:+.3f}   | {d['I']['point']['T']:.3f} / {d['I']['up']['T']:.3f}"
                      + ("" if defined(d) else "   (departure at the floor: not defined)"))
                prev = (M, m["r_th"])
        A[n] = {e: {k: D[(n, k, e)] for k in KS if (n, k, e) in D} for e in E_ALL}

    # SIX, HST ----------------------------------------------------------------------------------------------------------------
    for n in NS:
        floor = CRIT["t_floor"] + (3.0 if mut("t_floor") else 0.05)
        und = [f"k{k}e{e}" for e in E_ALL for k in KS if (n, k, e) in D and not defined(D[(n, k, e)], floor)]
        check(cid("SIX", n), f"D = {n + 2}: the member at departure is defined (t_dep above the reading's floor t = {CRIT['t_floor']:g}) at all six delta at both h", not und and all((n, k, e) in D for e in E_ALL for k in KS),
              "not defined: " + ", ".join(und) if und else "all defined")
        okr = okg = True
        detr, detg = [], []
        for e in E_ALL:
            if not all((n, k, e) in D and defined(D[(n, k, e)]) for k in KS):
                detr.append(f"e{e}: n/a")
                detg.append(f"e{e}: n/a")
                continue
            m1, m2 = D[(n, 1, e)]["m3"], D[(n, 2, e)]["m3"]
            r1 = m1["r_th"] * (1.0 + (3e-4 if mut("h_off") else 0.0))
            g1_ = m1["g1"] * (1.0 + (3e-4 if mut("g_off") else 0.0))
            dr = abs(r1 - m2["r_th"]) / m2["r_th"]
            dg = abs(g1_ - m2["g1"]) / m2["g1"]
            okr &= hst_ok(r1, m2["r_th"])
            okg &= hst_ok(g1_, m2["g1"])
            detr.append(f"e{e}: {dr:.1e}")
            detg.append(f"e{e}: {dg:.1e}")
        check(cid("HST-r", n), f"D = {n + 2}: r_th at departure agrees at the two h to {CRIT['hst_bar']:g} relative, every delta where it is defined", okr, "; ".join(detr))
        check(cid("HST-g", n), f"D = {n + 2}: gamma_1 at departure agrees at the two h to {CRIT['hst_bar']:g} relative, every delta where it is defined", okg, "; ".join(detg))

    # FUNC, PROP ---------------------------------------------------------------------------------------------------------------
    for n in NS:
        es = [e for e in E_ALL[::-1] if all((n, k, e) in D and defined(D[(n, k, e)]) for k in KS)]
        if len(es) < 3:
            check(cid("FUNC-a", n), f"D = {n + 2}: fewer than three delta with a defined member", False)
            continue
        ur = np.array([abs(D[(n, 1, e)]["m3"]["r_th"] - D[(n, 2, e)]["m3"]["r_th"]) for e in es])
        okA, detA = True, []
        for k in KS:
            r = np.array([D[(n, k, e)]["m3"]["r_th"] for e in es])
            M = np.array([D[(n, k, e)]["Q"]["plat1"] for e in es])
            if mut("e_swap") and k == 2:
                M[[1, 2]] = M[[2, 1]]
            ok, res, same = func_a(r, M, ur)
            okA &= ok
            detA.append(f"k{k}: r_th {', '.join(f'{x:.4f}' for x in r)}; steps resolved {res.tolist()}, same sign {same.tolist()}")
        check(cid("FUNC-a", n), f"D = {n + 2}: M_settled is single valued in r_th at departure: over the {len(es)} delta with a defined member (e = {es}) every step of r_th is resolved (>= {CRIT['step_res']:g} x the h difference) and M moves with it", okA, " | ".join(detA))
        xs, Ms, hdiff = [], [], 0.0
        for e in es:
            for k in KS:
                rr = D[(n, k, e)]["m3"]["r_th"]
                xs.append(rr ** (n if mut("n_exp") else n - 1))
                Ms.append(D[(n, k, e)]["Q"]["plat1"])
            hdiff = max(hdiff, abs(D[(n, 1, e)]["Q"]["plat1"] - D[(n, 2, e)]["Q"]["plat1"]))
        xs, Ms = np.array(xs), np.array(Ms)
        if mut("e_swap"):
            Ms[[2, 4]] = Ms[[4, 2]]
        bar = CRIT["func_b_fac"] * hdiff
        ok, c, res = func_b(xs, Ms, bar)
        check(cid("FUNC-b", n), f"D = {n + 2}: the points of both h lie on one quadratic M = c0 + c1 x + c2 x^2 in x = r_th^(n-1) to {CRIT['func_b_fac']:g} x the largest h difference of M ({hdiff:.2e})", ok,
              f"max residual {res:.2e} (bar {bar:.2e}); c = ({c[0]:.5f}, {c[1]:.5f}, {c[2]:.5f})")
        loo = [func_loo(xs, Ms, j) for j in range(len(es))]
        print(f"    FUNC-b post hoc: leave-one-delta-out errors of the quadratic at e = {es}: " + ", ".join(f"{x:.1e}" for x in loo))
        okP, detP = True, []
        for k in KS:
            y = np.array([D[(n, k, e)]["Q"]["plat1"] / D[(n, k, e)]["m3"]["r_th"] ** (n if mut("prop_exp") else n - 1) for e in es])
            sp, okk = prop_spread(y)
            okP &= okk
            detP.append(f"k{k}: M/r_th^(n-1) {y.min():.5f} to {y.max():.5f}, spread {sp:.2e}")
        check(cid("PROP", n), f"D = {n + 2}: M follows the member's scale, M / r_th^(n-1) constant over the delta to {CRIT['prop_bar']:g} relative", okP, "; ".join(detP))

    # post hoc: trajectory, t_dep per decade, the relation with gamma_1 and the speed ---------------------------------------
    for n in NS:
        for k in KS:
            vals = {}
            for tc in CRIT["traj_t"]:
                for e in (8, 9, 10, 11):
                    d = D.get((n, k, e))
                    if d is None:
                        continue
                    t, tau, r, odd = mem.pair_arrays(d["loc"])
                    i = int(np.argmin(np.abs(t - tc)))
                    if abs(odd[i]) / r[i] <= CRIT["traj_odd"]:
                        vals.setdefault(tc, []).append((e, float(r[i])))
            sp = {tc: (max(v for _, v in vv) - min(v for _, v in vv)) / np.mean([v for _, v in vv]) for tc, vv in vals.items() if len(vv) >= 2}
            check(cid("TRAJ-ph", n) + f"k{k}", f"D = {n + 2}, k = {k}: the pair's mean throat radius at t = {CRIT['traj_t']} is the same for every delta whose odd part is below {CRIT['traj_odd']:g} (spread <= {CRIT['traj_bar']:g})",
                  (all(v <= CRIT["traj_bar"] for v in sp.values()) if sp else None), ", ".join(f"t = {tc:g}: {sp[tc]:.1e} over e = {[e for e, _ in vals[tc]]}" for tc in sp), ph=True)
        for k in KS:
            td_ = [(e, D[(n, k, e)]["m3"]["t_dep"]) for e in (8, 9, 10, 11) if (n, k, e) in D]
            print(f"    t_dep per decade (D = {n + 2}, k = {k}): " + ", ".join(f"e{a}->{b}: {tb - ta:.3f}" for (a, ta), (b, tb) in zip(td_[:-1], td_[1:])))
        for k in KS:
            try:
                s_ref, _ = series_s246(n, k, 1e-8, fam="S")
                M0 = d56.summary_n(s_ref, D[(n, k, 8)]["h"], n)["plat1"]
            except Exception:
                continue
            es = [e for e in E_ALL[::-1] if (n, k, e) in D and defined(D[(n, k, e)])]
            y = np.array([D[(n, k, e)]["Q"]["plat1"] / D[(n, k, e)]["m3"]["r_th"] ** (n - 1) - M0 for e in es])
            g1 = np.array([D[(n, k, e)]["m3"]["g1"] for e in es])
            rd = np.array([D[(n, k, e)]["m3"]["speed"] for e in es])
            for name, cols in (("a g + b g^2", [g1, g1 ** 2]), ("a g + b g^2 + c rdot", [g1, g1 ** 2, rd])):
                if len(es) > len(cols):
                    A_ = np.stack(cols, 1)
                    c = np.linalg.lstsq(A_, y, rcond=None)[0]
                    print(f"    post hoc relation (#266, #283 form), D = {n + 2}, k = {k}: M/r_th^(n-1) - M_S = {name}, M_S = {M0:.6f} (S, delta = 1e-8, same h), {len(es)} points: coefficients {np.round(c, 4).tolist()}, max residual {np.max(np.abs(A_ @ c - y)):.2e}")
    # the observed order in h from the three h of #246 (k = 0, 1, 2; h falls by 2): post hoc, the coarsest h is used for nothing else ------------------------------
    def order3(x0, x1, x2):
        d01, d12 = abs(x0 - x1), abs(x1 - x2)
        return math.log2(d01 / d12) if d01 > 0 and d12 > 0 else float("nan")
    for n in NS:
        allo = []
        for e in E_ALL[::-1]:
            if not all((n, k, e) in D and defined(D[(n, k, e)]) for k in KALL):
                continue
            q = {name: [D[(n, k, e)]["m3"][name] for k in KALL] for name in ("t_dep", "r_th", "g1")}
            q["M"] = [D[(n, k, e)]["Q"]["plat1"] for k in KALL]
            od = {name: order3(*v) for name, v in q.items()}
            allo.append(od)
            print(f"    order in h (D = {n + 2}, e = {e}; three h, differences {', '.join(f'{name} {abs(q[name][0] - q[name][1]):.1e}/{abs(q[name][1] - q[name][2]):.1e}' for name in ('r_th', 'M'))}): "
                  + ", ".join(f"{name} {od[name]:+.2f}" for name in ("t_dep", "r_th", "g1", "M")))
        inb = [lo <= x <= hi for od in allo for name, x in od.items() for lo, hi in [(1.5, 2.5)] if name in ("r_th", "M")]
        check(cid("ORD-ph", n), f"D = {n + 2}: the observed order in h of r_th(dep) and of M over the three h (k = 0, 1, 2) lies in (1.5, 2.5), every delta", all(inb) if inb else None,
              f"{sum(inb)} of {len(inb)} orders in the band", ph=True)
    # post hoc, not a check: the Richardson values (second order, the two finest h) of r_th(dep) and M, and the quadratic through the six delta -------------------------------
    for n in NS:
        es = [e for e in E_ALL[::-1] if all((n, k, e) in D and defined(D[(n, k, e)]) for k in KS)]
        if len(es) < 4:
            continue
        rich = lambda a1, a2: a2 + (a2 - a1) / 3.0                  # noqa: E731  (h falls by 2: the k = 2 value plus a third of its difference from k = 1)
        rr = np.array([rich(D[(n, 1, e)]["m3"]["r_th"], D[(n, 2, e)]["m3"]["r_th"]) for e in es])
        Mr = np.array([rich(D[(n, 1, e)]["Q"]["plat1"], D[(n, 2, e)]["Q"]["plat1"]) for e in es])
        _, c, res = func_b(rr ** (n - 1), Mr, 0.0)
        e2 = [(D[(n, 2, e)]["m3"]["r_th"] - r_) / r_ for e, r_ in zip(es, rr)]
        eM = [D[(n, 2, e)]["Q"]["plat1"] - m_ for e, m_ in zip(es, Mr)]
        print(f"    post hoc (D = {n + 2}): Richardson values at e = {es}: r_th {', '.join(f'{x:.5f}' for x in rr)}; M {', '.join(f'{x:.5f}' for x in Mr)}; finest h minus Richardson: r_th (relative) up to {max(abs(x) for x in e2):.1e}, "
              f"M up to {max(abs(x) for x in eM):.1e}; the quadratic in r_th^(n-1) through them: max residual {res:.2e}, c = ({c[0]:.5f}, {c[1]:.5f}, {c[2]:.5f})")
    return finish(t0)


# --------------------------------------------------------------------------------------------------------------------
# planted cases
# --------------------------------------------------------------------------------------------------------------------
@contextlib.contextmanager
def planted_static(n, rth, sth):
    """#266's planted slice takes (r_th, s_th, m_+, m_-) from GGS09a's closed form, which exists at D = 4 only: here the member of the numerical static family (tl.static_member,
    the one the fit uses) with the given (r_th, s_th) stands in for it. What is planted is the pipeline slice -> M(r) on both sides -> fit -> (r_th, gamma_1)."""
    mp, mm = tl.asym_masses(n, rth, sth)
    orig = tl.ggs_closed
    tl.ggs_closed = lambda g: (rth, sth, mp, mm)
    try:
        yield
    finally:
        tl.ggs_closed = orig


def check_pmem():
    errs, rows = [], []
    for n in NS:
        set_nd(n)
        h = th.CRIT["H"][n][2]
        for rth, g1 in ((1.0, 0.0), (1.2, 0.05), (1.6, 0.2), (2.0, 0.1), (1.5, 0.3)):
            sth = g1 / math.sqrt(1.0 + g1 * g1)
            with planted_static(n, rth, sth):
                r = b.planted_member_case(h, 13.0, g1)
            errs.append((abs(r["g1_rec"] - g1), abs(r["rth_rec"] - rth) / rth, max(abs(r["mp_rec"] - r["mp"]), abs(r["mm_rec"] - r["mm"]))))
            rows.append(f"D = {n + 2}, h {h:g}, r_th {rth:g}, gamma_1 {g1:g}: err gamma_1 {errs[-1][0]:.1e}, r_th (relative) {errs[-1][1]:.1e}, rms {r['rms']:.1e}")
    for ln in rows:
        print("    PMEM " + ln)
    eg, er = max(x[0] for x in errs), max(x[1] for x in errs)
    check("PMEM", "planted static members (r_th 1.0 to 2.0, gamma_1 0 to 0.3) as profile slices through slice_masses, fit_asym and the parabolic throat minimum at D = 5 and 6, finest h", eg <= CRIT["pm_g"] and er <= CRIT["pm_r"],
          f"max error gamma_1 {eg:.1e} (bar {CRIT['pm_g']:g}), r_th relative {er:.1e} (bar {CRIT['pm_r']:g})")


def check_pdep():
    """The departure time of a planted growing pair at the grid of the finest h of each D (lambda from the measured t_dep per decade, 1.06)."""
    worst = 0.0
    for n in NS:
        h_ = th.CRIT["H"][n][2] / SQ2
        lam, q0 = 1.06, 1e-9
        t = np.arange(0.0, 30.0, h_)
        rt = 1.0 + 0.5 * np.tanh(t / 5.0)
        odd = q0 * np.exp(lam * t) * rt
        for eps in (1e-3, 1e-2):
            worst = max(worst, abs(b.departure_time(t, rt, odd, eps) - math.log(eps / q0) / lam))
    check("PDEP", "planted growing pair (odd part q0 e^{lambda t} r_th(t), known crossing times of 1e-3 and 1e-2) through departure_time at the grids of D = 5 and 6", worst <= CRIT["dep_bar"], f"max |t_dep - exact| {worst:.1e} (bar {CRIT['dep_bar']:g})")


def check_pfun():
    """The function tests on planted readings: a quadratic M(r_th) through six delta at two h passes both; r_th relaxing then rising (as at D = 4) fails FUNC-a; a cubic fails FUNC-b."""
    n = 4
    x_r = np.linspace(1.05, 1.95, 6)
    ur = np.full(6, 1e-5)
    Mq = lambda r: 0.2 + 0.1 * r ** (n - 1) + 0.05 * r ** (2 * (n - 1))              # noqa: E731
    r = x_r
    M1, M2 = Mq(r) + 4e-4, Mq(r)
    oka, _, _ = func_a(r, M2, ur)
    okb, _, resb = func_b(np.concatenate([r ** (n - 1), r ** (n - 1)]), np.concatenate([M1, M2]), CRIT["func_b_fac"] * 4e-4)
    rn = np.array([1.50, 1.35, 1.30, 1.31, 1.38, 1.50])
    Mn = np.linspace(0.3, 1.4, 6)
    okn, _, _ = func_a(rn, Mn, ur)
    Mc = 0.1 + 0.05 * r ** (n - 1) + 0.02 * r ** (2 * (n - 1)) + 0.01 * r ** (3 * (n - 1))
    okc, _, resc = func_b(np.concatenate([r ** (n - 1), r ** (n - 1)]), np.concatenate([Mc + 2e-4, Mc]), CRIT["func_b_fac"] * 2e-4)
    check("PFUN", "planted readings through the function tests: M quadratic in r_th^(n-1) at two h passes FUNC-a and FUNC-b; r_th relaxing then rising with M monotone fails FUNC-a; a cubic fails FUNC-b",
          oka and okb and (not okn) and (not okc), f"quadratic: FUNC-a {oka}, FUNC-b {okb} (residual {resb:.1e}); relaxing: FUNC-a {okn}; cubic: FUNC-b {okc} (residual {resc:.1e})")


def check_phst_pprop():
    """The two-h agreement and the proportionality tests on planted readings: agreement to 2e-5 passes and to 3e-4 fails; M exactly proportional to r_th^(n-1) passes and a 3 % drift fails."""
    n = 4
    r = np.linspace(1.3, 2.0, 6)
    ok_eq = hst_ok(1.5 * (1.0 + 2e-5), 1.5) and hst_ok(0.2 * (1.0 + 2e-5), 0.2)
    ok_off = hst_ok(1.5 * (1.0 + 3e-4), 1.5)
    check("PHST", "planted pairs of readings through the two-h agreement test: a difference of 2e-5 relative passes, 3e-4 fails", ok_eq and not ok_off, f"2e-5: {ok_eq}; 3e-4: {ok_off}")
    y0 = np.full(6, 0.2)
    y1 = 0.2 * (1.0 + 0.03 * np.linspace(0.0, 1.0, 6))
    s0, k0 = prop_spread(y0)
    s1, k1 = prop_spread(y1)
    check("PPROP", "planted M / r_th^(n-1): constant passes the proportionality test, a 3 % drift fails", k0 and not k1, f"constant: spread {s0:.1e} {k0}; drift: spread {s1:.1e} {k1}")


PLANTED_MUTS = ("pmem_sign", "dep_eps", "fa_nosign", "mass_exponent", "tang_kappa")


def planted_cmd(cases=None):
    t0 = time.time()
    if MUT in ("mass_exponent", "tang_kappa", "flux_sign"):
        d56.MUT = MUT
        sm.MUT = smg.MUT = MUT
        dn.MUT = None
    if MUT == "pmem_sign":
        tl.LMUT = "asym_sign"
    if MUT == "dep_eps":
        b.MUT = "dep_eps"
    for n_, lam, kp in ((3, 0.79, 1.74), (4, 1.43, 1.45)):          # W: the horizon radius and stretching of the delta = 1e-11 runs (M = 0.31, 1.46), where the settled mass is largest
        if not any(c["name"] == "W" for c in d56.PLANTED[n_]):
            d56.PLANTED[n_].append(dict(name="W", lam=lam, kp=kp, xh=5.0))
    cases = [(3, "G"), (3, "W"), (4, "G"), (4, "W")] if cases is None else [c for c in cases if c is not None]
    d56.flux_planted()
    d56.pt0_check()
    d56.planted_checks(cases=cases)
    for c_, ok_ in d56.results:
        results.append((c_, ok_, False))
    check_pmem()
    check_pdep()
    check_pfun()
    check_phst_pprop()
    return finish(t0)


# --------------------------------------------------------------------------------------------------------------------
# mutations: name -> the checks that must fire (computed on the development set, raw I298-dh610 dev/mut, declared in its README before the runs of record)
# --------------------------------------------------------------------------------------------------------------------
MUTATIONS = {
    "dep_eps": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PDEP']),
    "e_swap": dict(analyze=['FUNC-a-5', 'FUNC-a-6', 'FUNC-b-5', 'FUNC-b-6', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "eps_dep": dict(analyze=['FUNC-b-5', 'FUNC-b-6', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "fa_nosign": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PFUN']),
    "flux_sign": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['FLX']),
    "func_loose": dict(analyze=['HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PFUN']),
    "g_off": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "h_off": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "hst_loose": dict(analyze=['FUNC-b-5', 'HST-g-6', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PHST']),
    "mass_exponent": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PT1-5G']),
    "n_exp": dict(analyze=['FUNC-b-5', 'FUNC-b-6', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "pmem_sign": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PMEM']),
    "prop_exp": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "prop_loose": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6'], planted=['PPROP']),
    "rc_fake": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6', 'RUNS'], planted=[]),
    "rep_shift": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6', 'REP'], planted=[]),
    "rth_side": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=[]),
    "short_limit": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6', 'SETT-5', 'SETT-6'], planted=[]),
    "t_floor": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6', 'SIX-5', 'SIX-6'], planted=[]),
    "tang_kappa": dict(analyze=['FUNC-b-5', 'HST-g-5', 'HST-g-6', 'HST-r-5', 'HST-r-6', 'ORD-ph-5', 'ORD-ph-6', 'PROP-5', 'PROP-6'], planted=['PT0', 'PT1-5G']),
}


def main():
    global MUT, CMD
    argv = sys.argv[1:]
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    cmd = argv[0] if argv else "help"
    CMD = {"analyze": "analyze", "planted": "planted"}.get(cmd)
    if "mutate" in opts:
        MUT = opts["mutate"]
    import platform
    import numba as nb
    la = open("/proc/loadavg").read().split()[:3] if platform.system() == "Linux" else ["?"]
    print(f"settled_mass_delta_d56.py {cmd} {opts}: numba {nb.__version__}, numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, "
          f"load average at start {' '.join(la)}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "pstar":
        pstar_cmd(int(opts["n"]), int(opts["k"]), opts["out"])
    elif cmd == "job":
        job_cmd(int(opts["n"]), int(opts["k"]), int(opts["e"]), opts["out"], opts["pstar"], dxp=float(opts["dxp"]) if "dxp" in opts else None)
    elif cmd == "member":
        member_cmd(int(opts["n"]), int(opts["k"]), int(opts["e"]), opts["out"], opts["pstar"])
    elif cmd == "read":
        read_cmd(int(opts["n"]), opts["root"], opts["pstar"], ks=(int(opts["k"]),) if "k" in opts else KS, es=(int(opts["e"]),) if "e" in opts else E_ALL)
    elif cmd == "planted":
        sys.exit(planted_cmd(cases=([] if opts["cases"] == "none" else d56.parse_cases(opts["cases"])) if "cases" in opts else None))
    elif cmd == "analyze":
        sys.exit(analyze_cmd(opts["root"].split(","), opts["pstar"]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
