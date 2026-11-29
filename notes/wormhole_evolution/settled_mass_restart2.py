#!/usr/bin/env python3
"""A second restart of family G's D = 4 stall (#388). D = 4 (n = 2), B = 0.1, h = 0.01 and 0.005, corner at t_2 = 34.

#284 re-tuned the pair p*_h -/+ delta once, at the corner (x+_1, x-_1) of its throat locus at t_1 = 18 (`settled_mass_restart.py`, imported unchanged as r1): its pair
A*_1 -/+ delta' (delta' = 4.5e-24, a few ulp of the data) is readable until its unstable mode (rate 1.15 per unit t) reaches |odd| = 3e-4, at t = 38 to 43. Here the same
construction is applied to that pair: evolve it to the corner (x+_2, x-_2) of its own throat locus at t_2 = 34 (where |odd| is about 1e-8 to 1e-7), take the two rays through the
corner as new characteristic data (the pair's mean fields, r re-solved from the ray constraint or unchanged, plus A_2 times the pair's normalized odd part), bisect A_2 on the
fate of the corner's future to the rounding of the data, and read the pair A_2* -/+ delta'' with the readers of #284.

    python3 settled_mass_restart2.py base2   --h=0.01 --arm=grid --i284=DIR --out=DIR [--t2=34]     the first restart's pair evolved to corner 2: rays and window
    python3 settled_mass_restart2.py tune2   --base=DIR --out=DIR --rays=grid [--plant=K]           bisect A_2 on the fate (K: planted mode K delta' added to the data)
    python3 settled_mass_restart2.py read2   --base=DIR --tune=DIR --out=DIR --rays=grid            the pair A_2* -/+ delta'': locus, profile slices, member rows
    python3 settled_mass_restart2.py repro2  --base=DIR --i284=DIR --out=DIR                        the unchanged pair against the first restart's continuation
    python3 settled_mass_restart2.py move2   --h=0.02 --out=DIR                                     planted moving throat through two restarts
    python3 settled_mass_restart2.py analyze --raw=DIR --i284=DIR [--mutate=NAME]                   every check and table from the stored runs

Conventions as settled_mass_restart.py (and throat_locus.py): a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, t = (x+ + x-)/sqrt2,
l = (x+ - x-)/sqrt2. Status words as in AGENTS.md: every number is numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_restart as r1   # noqa: E402  (#284's restart, unchanged)
b, dn, th, tl, td = r1.b, r1.dn, r1.th, r1.tl, r1.td

SQ2 = math.sqrt(2.0)
MUT = None
I284 = os.path.expanduser("~/Source/negative-mass-raw/I284-mac/runs")


class Unmut:
    """The first restart's data and reading are #284's: r1-level mutations (q_scale, q_10, no_fprime, rp0_off, no_offset, corner_off) apply to the second restart only."""

    def __enter__(self):
        self.save = r1.MUT
        r1.MUT = None

    def __exit__(self, *a):
        r1.MUT = self.save


def set_mut(name):
    global MUT
    MUT = name
    r1.MUT = name


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# corner 2: the node of the first restart's pair locus at the slice s_2, and the pair's rays through it
# --------------------------------------------------------------------------------------------------------------------
def corner_from_locus(s_abs, l, r, s2, h):
    """The node (i2, j2), i2 + j2 = s2, nearest to the pair's throat locus (l from the pair's mean) on the absolute slice s2; also l_2 and the locus r_th there."""
    k = int(np.searchsorted(s_abs, s2))
    assert k < len(s_abs) and s_abs[k] == s2, f"no locus slice at s2 = {s2}"
    l2, rth = float(l[k]), float(r[k])
    i2 = int(round((s2 + SQ2 * l2 / h) / 2.0)) + (3 if mut("corner_shift") else 0)         # corner_shift: three nodes off the throat along the slice
    return i2, s2 - i2, s2, l2, rth


def corner2_of(h, arm, t2, root):
    """Corner 2 from the stored locus of #284's pair (read only): root/h<h>/c0/read_<arm>/locus.npz, whose slices are relative to corner 1."""
    d = f"{root}/h{h:g}/c0"
    meta1 = json.load(open(f"{d}/base.json"))
    z = np.load(f"{d}/read_{arm}/locus.npz")
    return corner_from_locus(z["s"] + meta1["i1"] + meta1["j1"], z["l"], z["r"], int(round(t2 * SQ2 / h)), h)


def build_base2(R1, A_pair, corner, nw):
    """The two members A_pair (the first restart's data R1.data(A)) evolved to corner 2: the rays through it, nr2 nodes each, and a window of the continuation.
    The corner is global (x0p = i2 h, x0m = j2 h); R1's data are indexed from corner 1, so rays_of takes the local node."""
    m1, h = R1.meta, R1.h
    i2, j2, s2, l2, rth = corner
    i2l, j2l = i2 - m1["i1"], j2 - m1["j1"]
    if mut("corner2_label"):                            # corner2_label: the rays start one slice-pair past the corner whose label they carry
        i2l, j2l = i2l + 1, j2l + 1
    N = R1.nr
    nr2 = N - max(i2l, j2l)
    assert nr2 > nw + 10, f"rays of the first restart too short: nr2 = {nr2}"
    arrs, dead = {}, {}
    for tag, A in zip(("a", "b"), A_pair):
        d = R1.data(A, N)
        Sp, Sm, blk, dpd, dmd = r1.rays_of(d, i2l, j2l, nr2, nw)
        arrs[f"Sp_{tag}"], arrs[f"Sm_{tag}"], arrs[f"blk_{tag}"] = Sp, Sm, blk
        arrs[f"A_{tag}"] = np.array(A)
        dead[tag] = (dpd, dmd)
    t_c = (i2 + j2) * h / SQ2
    meta = dict(h=h, delta=None, eps=[float(x) for x in m1.get("eps", [-1.0, 1.0])], i1=int(i2), j1=int(j2), s1=int(s2), l1=float(l2), nr=int(nr2), nw=int(nw), t1=float(t_c),
                t_cap=float(t_c + (nr2 - 1) * h / SQ2), dead=dead, rth_locus=float(rth), r_corner=[float(arrs["Sp_a"][0, 0]), float(arrs["Sp_b"][0, 0])],
                corner1=[int(m1["i1"]), int(m1["j1"])], N1=int(N))
    return arrs, meta


def base2_cmd(h, arm, t2, root, out, nw=200):
    """The first restart's pair A*_1 -/+ delta' of `arm` (stored tune and base of #284) evolved to corner 2 (R1.data, rays_of: dn.row_step unchanged)."""
    b.set_family(r1.FAM, r1.B0)
    t0 = time.time()
    d1 = f"{root}/h{h:g}/c0"
    arrs1, meta1 = r1.load_base(d1)
    tj = json.load(open(f"{d1}/tune_{arm}/tune.json"))
    dp = tj["width"] / 2.0                                                                  # read_cmd's dp for dp_k = 1
    corner = corner2_of(h, arm, t2, root)
    os.makedirs(out, exist_ok=True)
    with Unmut():
        R1 = r1.Restart(arrs1, meta1, resolve=(arm == "resolve"))
        arrs, meta = build_base2(R1, [tj["A_star"] - dp, tj["A_star"] + dp], corner, nw)
    meta.update(delta=float(dp), arm=arm, A1_star=float(tj["A_star"]), t2=float(t2), root=root, secs=round(time.time() - t0, 1))
    np.savez_compressed(os.path.join(out, "base.npz"), **arrs)
    json.dump(meta, open(os.path.join(out, "base.json"), "w"), indent=1)
    print(json.dumps(meta), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the second bisection: A_2 on the fate, with an optional planted mode
# --------------------------------------------------------------------------------------------------------------------
def tune2_cmd(base, out, rays="resolve", tol_rel=None, t_end=None, plant_k=0.0, max_runs=90, max_secs=7200.0):
    """Bisect A_2 on the fate of the second restart to hi - lo <= tol_rel x 2 delta' (th.bisect, bracket (-delta', +delta') = the members, widened by x10 only if the ends do not
    straddle). plant_k: the data are M + (A + plant_k delta') Q, a mode of known amplitude added at the corner; A* then moves by -plant_k delta'. The fate runs reach t_end."""
    tol_rel = CRIT["tol_rel"] if tol_rel is None else tol_rel
    tol_rel = 1e-5 if mut("tol_loose2") else tol_rel                                       # tol_loose2: bisection stopped early
    t_end = CRIT["t_end"] if t_end is None else t_end
    t_end = CRIT["t_end_short"] if mut("fate_short") else t_end                              # fate_short: fate runs end before the events
    arrs, meta = r1.load_base(base)
    R = r1.Restart(arrs, meta, resolve=(rays == "resolve"))
    delta = meta["delta"]
    tol = tol_rel * 2.0 * delta
    gam = plant_k * delta * (-1.0 if mut("plant_sign") else 1.0)                               # plant_sign: the planted mode enters with the wrong sign
    Nf = r1.n_fate(meta, t_end)
    os.makedirs(out, exist_ok=True)
    sink = th.Sink(os.path.join(out, "points.jsonl"))
    t0 = time.time()
    cnt = [0]

    def run(A):
        cnt[0] += 1
        if cnt[0] > max_runs or time.time() - t0 > max_secs:                                  # the stop condition: a budget of fate runs and of wall time
            return dict(fate=0, T=None, j=None, i=None, secs=0.0, A=A, budget=True)
        r = r1.fate_run(R.data(A + gam, Nf))
        r["A"] = A
        return r
    lo = hi = None
    stopped = "bracket"
    mult = 1.0
    for mult in (1.0, 10.0, 100.0, 1000.0):
        try:
            lo, hi, stopped = th.bisect(run, -mult * delta, mult * delta, tol, sink)
            break
        except RuntimeError as ex:
            print(f"bracket x{mult:g} failed: {ex}", flush=True)
    if lo is None:
        lo, hi = 0.0, float("inf")
    summ = dict(bracket_mult=mult, rays=rays, h=meta["h"], arm=meta.get("arm"), delta=delta, plant_k=plant_k, plant=gam, lo=lo, hi=hi,
                A_star=0.5 * (lo + hi) if np.isfinite(hi) else 0.0, width=hi - lo, tol=tol, tol_rel=tol_rel, stopped=stopped, runs=cnt[0], Nf=Nf, t_end=t_end,
                secs=round(time.time() - t0, 1))
    summ["alpha_star"] = summ["A_star"] / delta
    json.dump(summ, open(os.path.join(out, "tune.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)
    return summ


def read2_cmd(base, tune, out, rays="resolve"):
    """The pair A_2* -/+ delta'' (the final bracket) through #284's reader: the triangle to the rays' reach, profiles every 0.5 in t from 4 after the corner."""
    meta = json.load(open(os.path.join(base, "base.json")))
    r1.read_cmd(base, tune, out, dp_k=1.0, rays=rays, t_cap=meta["t_cap"], t_prof_after=4.0)


# --------------------------------------------------------------------------------------------------------------------
# reproduction: the unchanged pair at corner 2 against the first restart's continuation
# --------------------------------------------------------------------------------------------------------------------
class MemberPair:
    """Stand-in for r1.Restart whose data(A) is a member's own rays (A < 0 the member a, A > 0 the member b): read_pair(MemberPair, 0, 1) reads the unchanged pair."""

    def __init__(self, arrs, meta):
        self.arrs, self.meta, self.nr = arrs, meta, meta["nr"]

    def data(self, A, N=None):
        return r1.member_data(self.arrs, self.meta, "a" if A < 0 else "b", N=N)


def repro2_cmd(base, out, root):
    """REP2, REP2b (r1.repro_cmd on the second base: a member's own rays reproduce the continuation window bit for bit; the arm's data(A = -/+ delta') to the members), and
    REP2c, REP2d: the unchanged pair read from corner 2 against the first restart's stored locus, and its two fate runs against the events recorded in the first restart's bisection."""
    b.set_family(r1.FAM, r1.B0)
    res = r1.repro_cmd(base, out)
    arrs, meta = r1.load_base(base)
    h, arm = meta["h"], meta["arm"]
    d1 = f"{root}/h{h:g}/c0"
    meta1 = json.load(open(f"{d1}/base.json"))
    s1c1 = meta1["i1"] + meta1["j1"]
    z1 = np.load(f"{d1}/read_{arm}/locus.npz")
    mp = MemberPair(arrs, meta)
    runs, t_c = r1.read_pair(mp, 0.0, 1.0, meta["t_cap"], r1.t_c_of(meta), keep_prof=False)
    rc = {}
    for sd, key in ((-1, "a"), (1, "b")):
        L = runs[sd]
        s2abs = L["s"] + meta["s1"]
        s1abs = z1[f"s_{key}"] + s1c1
        com = np.intersect1d(s2abs, s1abs)
        ia, ib = np.searchsorted(s2abs, com), np.searchsorted(s1abs, com)
        rc[key] = dict(n=int(len(com)), dr=float(np.abs(L["r"][ia] - z1[f"r_{key}"][ib]).max()) if len(com) else float("nan"),
                       dt=float(np.abs(L["t"][ia] - z1[f"t_{key}"][ib]).max()) if len(com) else float("nan"),
                       t_first=float(L["t"][ia][0]) if len(com) else float("nan"), t_last=float(L["t"][ia][-1]) if len(com) else float("nan"))
    t_end = CRIT["t_end"]
    Nf = r1.n_fate(meta, t_end)
    tj1 = json.load(open(f"{d1}/tune_{arm}/tune.json"))
    pts1 = [json.loads(ln) for ln in open(f"{d1}/tune_{arm}/points.jsonl")]
    fd = {}
    for tag, key in (("a", "lo"), ("b", "hi")):
        f2 = r1.fate_run(r1.member_data(arrs, meta, tag, N=Nf))
        p1 = [p for p in pts1 if p["A"] == tj1[key]][-1]
        fd[tag] = dict(fate=f2["fate"], T=f2["T"], j=f2["j"] + meta["j1"] if f2["j"] is not None else None, i=f2["i"] + meta["i1"] if f2["i"] is not None else None,
                       fate1=p1["fate"], T1=p1["T"], j1=p1["j"] + meta1["j1"] if p1["j"] is not None else None, i1=p1["i"] + meta1["i1"] if p1["i"] is not None else None)
    res.update(repc=rc, fate=fd)
    json.dump(dict(h=h, nw=meta["nw"], **res), open(os.path.join(out, "repro.json"), "w"), indent=1)
    print(json.dumps(dict(repc=rc, fate=fd)), flush=True)
    return res


# --------------------------------------------------------------------------------------------------------------------
# planted truth of the new code path: a moving static throat through two restarts
# --------------------------------------------------------------------------------------------------------------------
def move2_cmd(h, out, arm="grid", v=0.13, t1=1.0, t2=2.5, t_cap=5.0, nw=50):
    """The static ghost wormhole boosted by lam (throat l = v t, r_th = 1, f = 0; throat_locus.scaled_rays) restarted at t1 from its rays (pair a = b, Q = 0), the first restart's
    locus read, corner 2 taken from that locus at t2, the first restart's data evolved to it (build_base2), the second restart read to t_cap. Exact: l = v t, tau = sqrt(1 - v^2) t."""
    b.set_family(r1.FAM, r1.B0)
    lam = tl.lam_of_v(v)
    s1 = int(round(t1 * SQ2 / h))
    i1 = int(round(s1 / (1.0 + lam ** 2)))
    j1 = s1 - i1
    nr = int((t_cap - s1 * h / SQ2) * SQ2 / h) + 4
    d = tl.scaled_rays(r1.ND, max(i1, j1) + nr + 2, h, lam, pulses=(), eps=(-1.0,))
    Sp, Sm, blk, dpd, dmd = r1.rays_of(d, i1, j1, nr, nw)
    arrs1 = dict(Sp_a=Sp, Sp_b=Sp, Sm_a=Sm, Sm_b=Sm)
    meta1 = dict(h=h, delta=1.0, i1=i1, j1=j1, nr=nr, eps=[-1.0], s1=s1)
    with Unmut():
        R1 = r1.Restart(arrs1, meta1, resolve=(arm == "resolve"))
        runs1, _ = r1.read_pair(R1, 0.0, 0.0, t_cap, r1.t_c_of(meta1), keep_prof=False)
        L1 = runs1[1]
        corner = corner_from_locus(L1["s"] + s1, L1["l"], L1["r"], int(round(t2 * SQ2 / h)), h)
        arrs2, meta2 = build_base2(R1, [0.0, 0.0], corner, nw)
    meta2["delta"] = 1.0
    R2 = r1.Restart(arrs2, meta2, resolve=(arm == "resolve"))
    runs2, t_c2 = r1.read_pair(R2, 0.0, 0.0, min(t_cap, meta2["t_cap"]), r1.t_c_of(meta2), keep_prof=False)
    lam_v = (1 - lam ** 2) / (1 + lam ** 2)
    res = dict(h=h, v=lam_v, arm=arm, t1=t1, t2=t2, corner=[corner[0], corner[1]], t_c2=t_c2)
    for lev, L, t_c in (("first", runs1[1], r1.t_c_of(meta1)), ("second", runs2[1], t_c2)):
        t, l, r, f, tau = L["t"], L["l"], L["r"], L["f"], L["tau"]
        ok = (t >= t_c + 1.0) & (t >= t2 + 1.0)                              # the same window of t for both levels
        if not ok.any():                                                     # a mutated reading with no slice in the window fails the check
            res[lev] = dict(n=0, l_err=float("inf"), r_err=float("inf"), tau_err=float("inf"), f_err=float("inf"), t_first=float("nan"), t_last=float("nan"))
            continue
        res[lev] = dict(n=int(ok.sum()), l_err=float(np.abs(l[ok] - lam_v * t[ok]).max()), r_err=float(np.abs(r[ok] - 1.0).max()),
                        tau_err=float(np.abs((tau[ok] - tau[ok][0]) - math.sqrt(1 - lam_v ** 2) * (t[ok] - t[ok][0])).max()), f_err=float(np.abs(f[ok]).max()),
                        t_first=float(t[ok][0]), t_last=float(t[ok][-1]))
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, f"move2_{arm}.json"), "w"), indent=1)
    print(json.dumps(res), flush=True)
    return res


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (the raw README, written before the runs of record) and the analysis
# --------------------------------------------------------------------------------------------------------------------
H_REC = (0.01, 0.005)
ARMS = ("resolve", "grid")
CRIT = dict(
    t2=34.0, nw=200, t_end=80.0, t_end_short=46.0, tol_rel=1e-12, plant_k=0.3,
    bar_rep=0.0, bar_repb=1e-9,                                              # REP2: bit for bit; REP2b: the grid arm's data(A = -/+ delta') to the members
    bar_corner=1e-4,                                                         # CORNER: 0 <= r(corner node) - r_th(locus) <= bar_corner (h/0.02)^2
    bar_repc=1e-12, bar_repd=1e-9,                                            # REP2c: unchanged pair's locus against the first restart's; REP2d: its fate runs' event times
    bar_shift=1e-5,                                                          # PLANT2-SHIFT: the recovered shift of A* to 1e-5 of |plant|
    T_band=(1.8, 2.4), T_range_rel=(1e-6, 0.5), T_floor=56.0, n_floor=10,   # TUNE2 (lifetime per decade of |A - A*|, over the range in units of delta'), TUNE3
    t3=36.0, bar_t3=1e-5,                                                    # T3: r_th(t) against the first restart's for t <= 36 (the issue's test)
    bar_t3b=1e-6,                                                            # T3b: the difference is the removed mode, alpha* odd_1(t)
    odd_max=3e-4, end_gain=10.0,                                             # END: the readable stall of the second pair ends >= end_gain after the first's
    ts=(36.0, 40.0, 45.0, 50.0, 55.0), bar_hdiff=1e-4,                       # reported times; HDIFF2: r_th(40) between the two h
    move=dict(v=0.13, t1=1.0, t2=2.5, t_cap=5.0, bars=dict(l=2.2e-4, r=1.5e-3, tau=1.2e-3, f=2.9e-3), h0=0.02),     # PLANT2-MOVE bars at h = 0.02, scaled by (h/0.02)^2
    series=dict(t0=30.0, tau0=28.0, v0=1.5e-3, curv=0.01, t_end=56.0, bar=1e-9, bar_t=0.01),                        # PLANT-SERIES2
)
MUTATIONS = {         # name: the checks that newly fire (computed in the development set at h = 0.02, raw I388-mac dev/mut, before they were declared in the README)
    "q_scale": ["REP2b:grid", "T3b:grid"],     # Q of the second restart normalized by delta' instead of 2 delta'
    "q_10": ["REP2b:grid", "T3b:grid"],     # Q of the second restart normalized by 2.2 delta'
    "corner_off": ["REP2:grid", "REP2:resolve", "REP2c:grid", "REP2c:resolve", "REP2d:grid", "REP2d:resolve"],     # the rays of the unchanged restart start one node past the corner
    "corner2_label": ["PLANT2-MOVE:grid", "PLANT2-MOVE:resolve", "REP2c:grid", "REP2c:resolve", "REP2d:grid", "REP2d:resolve", "T3:grid", "T3:resolve", "T3b:grid"],     # the rays start one slice-pair past the corner whose label they carry
    "corner_shift": ["CORNER:grid", "CORNER:resolve"],     # corner 2 three nodes off the throat along the slice
    "no_offset": ["END:grid", "END:resolve", "PLANT2-MOVE:grid", "PLANT2-MOVE:resolve", "REP2c:grid", "REP2c:resolve"],     # the corner's t and l offsets not added to the sweep's (second reading)
    "no_fprime": ["END:resolve", "PLANT2-SHIFT:resolve", "T3:resolve", "TUNE1:resolve", "TUNE2:resolve", "TUNE3:resolve"],     # f' r' dropped from the second restart's ray constraint
    "rp0_off": ["T3:resolve"],     # r'(0) of the second restart's re-solve shifted by 1e-4
    "tol_loose2": ["PLANT2-SHIFT:grid", "PLANT2-SHIFT:resolve", "TUNE1:grid", "TUNE1:resolve", "TUNE3:resolve"],     # bisection stopped at 1e-5 x 2 delta'
    "fate_short": ["END:grid", "END:resolve", "PLANT2-SHIFT:grid", "PLANT2-SHIFT:resolve", "T3:resolve", "T3b:grid", "TUNE1:grid", "TUNE1:resolve", "TUNE2:grid", "TUNE2:resolve", "TUNE3:grid", "TUNE3:resolve"],     # fate runs end at t = 46, before the events
    "plant_sign": ["PLANT2-SHIFT:grid", "PLANT2-SHIFT:resolve"],     # the planted mode enters with the wrong sign
    "t_unit": ["TUNE2:grid", "TUNE2:resolve"],     # lifetimes in units of sqrt2 t
    "tau_unit": ["PLANT-SERIES2"],     # proper time in units of sqrt2 in the speeds
    "ref_arm": ["T3:grid", "T3:resolve"],     # T3 against the other arm's first restart
    "t3_off": ["PLANT-SERIES2", "T3:grid", "T3:resolve", "T3b:grid"],     # the second series one slice off in T3
    "hdiff_scale": ["HDIFF2:grid", "HDIFF2:resolve"],     # r_th(40) of the first h scaled by 1 + 2e-4
}
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def cid(name, h, arm=None):
    return f"{name}[{h:g}" + (f",{arm}" if arm else "") + "]"


fmt = r1.fmt


def slice_series(loc, s_corner):
    """A stored locus (relative slices) as absolute slices."""
    return loc["s"] + s_corner


def common_idx(la, sa_corner, lb, sb_corner):
    """Indices into la and lb of the slices both hold (absolute slice = relative + the series' corner slice). mut t3_off: lb one slice off."""
    sa, sb = slice_series(la, sa_corner), slice_series(lb, sb_corner)
    com = np.intersect1d(sa, sb)
    ia, ib = np.searchsorted(sa, com), np.searchsorted(sb, com)
    if mut("t3_off"):
        ib = np.minimum(ib + 1, len(sb) - 1)
    return ia, ib


def common_diff(la, sa_corner, lb, sb_corner, t_lo, t_hi, key="r", with_odd=False):
    """lb - la of `key` on the common absolute slices with t_lo <= t <= t_hi (t of la): (t, d), and la's odd part there if with_odd."""
    ia, ib = common_idx(la, sa_corner, lb, sb_corner)
    t = la["t"][ia]
    w = (t >= t_lo) & (t <= t_hi)
    if with_odd:
        return t[w], lb[key][ib][w] - la[key][ia][w], la["odd"][ia][w]
    return t[w], lb[key][ib][w] - la[key][ia][w]


def planted_series2():
    """PLANT-SERIES2: a synthetic pair with a known speed v(tau) = v0 (1 + curv (tau - tau0)) (quadratic r, the local linear fit is exact) and a known end of the readable stall
    (odd = 3e-4 exp(1.15 (t - t_end))), through speeds() and valid_end(), and a synthetic second restart r_2 = r_1 + alpha odd_1 through common_diff on shifted slice labels."""
    P = CRIT["series"]
    h = 0.005
    s_n = np.arange(0, int(40.0 * SQ2 / h))
    t = 30.0 + s_n * h / SQ2
    tau = P["tau0"] + 0.96 * (t - P["t0"])
    r = 1.02 + P["v0"] * ((tau - P["tau0"]) + 0.5 * P["curv"] * (tau - P["tau0"]) ** 2)
    odd = 3e-4 * np.exp(1.15 * (t - P["t_end"]))
    ts = (40.0, 45.0, 50.0, 55.0, 58.0)
    sp = r1.speeds(t, tau * (SQ2 if mut("tau_unit") else 1.0), r, odd, ts)
    want = [P["v0"] * (1.0 + P["curv"] * (float(np.interp(x, t, tau)) - P["tau0"])) for x in ts]
    err = max(abs(a - w) for a, w in zip(sp[:4], want[:4]))
    end = r1.valid_end(t, odd, r, CRIT["odd_max"], 30.0)
    # the second pair's difference to the first: r_2 = r_1 + alpha odd_1(t) on the slices s >= 600 of the first; labels of the second are relative to its own corner
    alpha = 0.37
    la = dict(s=s_n, t=t, r=r, odd=odd)
    k0 = 600
    lb = dict(s=s_n[k0:] - k0, t=t[k0:], r=(r + alpha * odd)[k0:])
    td_, d = common_diff(la, 0, lb, k0, t[k0], 34.0)
    want_d = alpha * odd[np.searchsorted(t, td_)]
    return dict(speed_err=err, nan_beyond=bool(np.isnan(sp[4])), end=end, diff_err=float(np.abs(d - want_d).max()), n=int(len(d)))


def chk_series2():
    P = CRIT["series"]
    ps = planted_series2()
    check("PLANT-SERIES2", "a synthetic pair with a known speed at t = 40, 45, 50, 55, a known end of the readable stall (t = 56) and a known difference alpha odd_1 between two series on relabelled slices "
          "through speeds(), valid_end() and common_diff()",
          ps["speed_err"] <= P["bar"] and ps["nan_beyond"] and abs(ps["end"] - P["t_end"]) <= P["bar_t"] and ps["diff_err"] <= P["bar"] and ps["n"] > 100,
          f"speed error {fmt(ps['speed_err'])}, nan beyond the end {ps['nan_beyond']}, end {ps['end']:.3f} against {P['t_end']}, difference error {fmt(ps['diff_err'])} over {ps['n']} slices")


def load_run2(raw, h, i284):
    D = dict(h=h)
    for arm in ARMS:
        d = f"{raw}/runs/h{h:g}/{arm}"
        A = dict(meta=json.load(open(f"{d}/base.json")), repro=json.load(open(f"{d}/repro.json")), tune=json.load(open(f"{d}/tune/tune.json")),
                 pts=[json.loads(ln) for ln in open(f"{d}/tune/points.jsonl")], loc=dict(np.load(f"{d}/read/locus.npz")), mem=json.load(open(f"{d}/read/member.json")),
                 plant={tg: json.load(open(f"{d}/plant{tg}/tune.json")) for tg in ("p", "m")}, move2=json.load(open(f"{raw}/runs/h{h:g}/planted/move2_{arm}.json")))
        d1 = f"{i284}/h{h:g}/c0"
        A["r1"] = dict(meta=json.load(open(f"{d1}/base.json")), tune=json.load(open(f"{d1}/tune_{arm}/tune.json")), loc=dict(np.load(f"{d1}/read_{arm}/locus.npz")),
                       mem=json.load(open(f"{d1}/read_{arm}/member.json")))
        D[arm] = A
    return D


def analyze_arm(h, arm, D):
    A = D[arm]
    P = CRIT
    meta, rp, tj, m1 = A["meta"], A["repro"], A["tune"], A["r1"]["meta"]
    tag = f"h = {h:g}, {arm} arm"
    sc = (h / 0.02) ** 2
    delta = meta["delta"]
    s_c1, s_c2 = m1["i1"] + m1["j1"], meta["s1"]
    t_c2 = s_c2 * h / SQ2
    # reproduction
    check(cid("REP2", h, arm), f"{tag}: a member's own rays through corner 2 reproduce the first restart's continuation over the {meta['nw']} x {meta['nw']} window bit for bit, both members",
          max(rp["rep_a"], rp["rep_b"]) <= P["bar_rep"], f"max |dG| = {fmt(rp['rep_a'])}, {fmt(rp['rep_b'])}")
    key = "repb_grid" if arm == "grid" else "repb_resolve"
    if arm == "grid":
        check(cid("REP2b", h, arm), f"{tag}: data(A = -/+ delta') as restart data against the members' continuation over the window",
              max(rp[f"{key}_a"], rp[f"{key}_b"]) <= P["bar_repb"], f"max |dG| = {fmt(rp[f'{key}_a'])}, {fmt(rp[f'{key}_b'])}; ray data differ by {fmt(rp['raydiff_grid_a'])}")
    else:
        print(f"    (reported) {tag}: data(A = -/+ delta') against the members over the window: {fmt(rp[f'{key}_a'])}, {fmt(rp[f'{key}_b'])}; r on the rays differs by {fmt(rp['rdiff_resolve_a'])}, {fmt(rp['rdiff_resolve_b'])} (the re-solve)")
    dc = min(meta["r_corner"]) - meta["rth_locus"]
    check(cid("CORNER", h, arm), f"{tag}: the corner node lies on the pair's throat locus: 0 <= r(corner) - r_th(locus at t_2) <= {P['bar_corner']} (h/0.02)^2",
          -1e-9 <= dc <= P["bar_corner"] * sc, f"r(corner) - r_th = {dc:+.3e} (r_th = {meta['rth_locus']:.7f}, corner ({meta['i1']}, {meta['j1']}) at t = {t_c2:.4f}, l = {meta['l1']:.4f}); bar {P['bar_corner'] * sc:.2e}")
    mx = max(rp["repc"]["a"]["dr"], rp["repc"]["b"]["dr"])
    mt = max(rp["repc"]["a"]["dt"], rp["repc"]["b"]["dt"])
    check(cid("REP2c", h, arm), f"{tag}: the unchanged pair read from corner 2 (same reader) reproduces the first restart's stored locus r(t), t on the common slices (both members)",
          np.isfinite(mx) and mx <= P["bar_repc"] and mt <= P["bar_repc"] and min(rp["repc"][k]["n"] for k in "ab") > 100,
          f"max |dr| = {fmt(mx)}, max |dt| = {fmt(mt)} over {rp['repc']['a']['n']}, {rp['repc']['b']['n']} slices, t = {rp['repc']['a']['t_first']:.2f} .. {rp['repc']['a']['t_last']:.2f}")
    fd = rp["fate"]
    dT = abs(fd["a"]["T"] - fd["a"]["T1"]) if (fd["a"]["T"] is not None and fd["a"]["T1"] is not None) else float("inf")
    same_cell = (fd["a"]["j"], fd["a"]["i"]) == (fd["a"]["j1"], fd["a"]["i1"])
    check(cid("REP2d", h, arm), f"{tag}: the unchanged members' fate runs from corner 2 end as the first restart's bracket ends did: fates -1, +1; the collapse event in the same cell (global) at the same time to {P['bar_repd']:g}",
          fd["a"]["fate"] == -1 and fd["b"]["fate"] == 1 and fd["a"]["fate1"] == -1 and fd["b"]["fate1"] == 1 and same_cell and dT <= P["bar_repd"],
          f"fates {fd['a']['fate']}, {fd['b']['fate']}; collapse T {fd['a']['T']:.4f} against {fd['a']['T1']:.4f}, cell ({fd['a']['j']}, {fd['a']['i']}) against ({fd['a']['j1']}, {fd['a']['i1']}); "
          f"expansion T {fd['b']['T']:.3f} against {fd['b']['T1']:.3f} (its event is the rectangle's diagonal cell, which differs between corners: reported)")
    # the bisection
    pts, w = A["pts"], tj["width"]
    check(cid("TUNE1", h, arm), f"{tag}: A_2 bisected on the fate to hi - lo <= {P['tol_rel']:g} x 2 delta' (the bracket (-delta', +delta') widened by 10 only if it does not straddle), fate(lo) = collapse, fate(hi) = expansion",
          w <= P["tol_rel"] * 2.0 * delta * (1.0 + 1e-9) and tj["stopped"] is None, f"hi - lo = {fmt(w)} in {tj['runs']} fate runs; alpha* = A*/delta' = {tj['alpha_star']:+.6f}; bracket x{tj['bracket_mult']:g}; stopped {tj['stopped']}")
    a_star = tj["A_star"]
    col = [((a_star - p["A"]) / delta, p["T"] * (SQ2 if mut("t_unit") else 1.0)) for p in pts if p["fate"] == -1 and p["T"] is not None
           and P["T_range_rel"][0] <= (a_star - p["A"]) / delta <= P["T_range_rel"][1]]
    slope = float(np.polyfit([math.log10(1.0 / d) for d, _ in col], [T for _, T in col], 1)[0]) if len(col) >= 5 else float("nan")
    check(cid("TUNE2", h, arm), f"{tag}: the collapse lifetime grows by {P['T_band'][0]} to {P['T_band'][1]} per decade of 1/|A - A*| over {P['T_range_rel'][0]:g} .. {P['T_range_rel'][1]:g} delta' (ln10/1.15 = 2.0)",
          np.isfinite(slope) and P["T_band"][0] <= slope <= P["T_band"][1], f"slope {slope:.3f} per decade over {len(col)} runs")
    Tl = [p["T"] for p in pts[-P["n_floor"]:] if p["T"] is not None] or [float("nan")]
    med = float(np.median(Tl))
    check(cid("TUNE3", h, arm), f"{tag}: the lifetimes of the last {P['n_floor']} fate runs (the rounding floor) have median >= {P['T_floor']:g} (the first restart's floor is t = 40 .. 54 from a corner at 18)",
          np.isfinite(med) and med >= P["T_floor"], f"median {med:.2f}, range {min(Tl):.1f} .. {max(Tl):.1f}")
    pl = []
    for tg in ("p", "m"):
        pj = A["plant"][tg]
        g = pj["plant_k"] * delta
        pl.append(abs((pj["A_star"] - a_star) + g) / abs(g) if pj["stopped"] is None else float("inf"))
    check(cid("PLANT2-SHIFT", h, arm), f"{tag}: a mode of known amplitude +/- {P['plant_k']:g} delta' added at corner 2 moves the bisected A* by the opposite shift",
          max(pl) <= P["bar_shift"], f"relative error {fmt(pl[0])}, {fmt(pl[1])}; alpha*(0) = {tj['alpha_star']:+.6f}, alpha*(+/-) = {A['plant']['p']['alpha_star']:+.6f}, {A['plant']['m']['alpha_star']:+.6f}")
    mv = A["move2"]
    okm = all(mv["second"][f"{k}_err"] <= P["move"]["bars"][k] * sc for k in ("l", "r", "tau", "f"))
    check(cid("PLANT2-MOVE", h, arm), f"{tag}: a static throat moving at v = {mv['v']:.3f}, restarted at t = {mv['t1']:g} and again at t = {mv['t2']:g} on the first restart's own locus: l = v t, r_th = 1, tau, f = 0 at the scheme's truncation error",
          okm, f"second restart |dl| {fmt(mv['second']['l_err'])}, |dr| {fmt(mv['second']['r_err'])}, |dtau| {fmt(mv['second']['tau_err'])}, |df| {fmt(mv['second']['f_err'])}; "
          f"first restart alone {fmt(mv['first']['l_err'])}, {fmt(mv['first']['r_err'])}, {fmt(mv['first']['tau_err'])}, {fmt(mv['first']['f_err'])}; bars x {sc:.3f}")
    # the issue's test and what follows from it
    ra = D[arm]["r1"]
    r1loc = D["grid" if (mut("ref_arm") and arm == "resolve") else ("resolve" if mut("ref_arm") else arm)]["r1"]["loc"]
    loc2 = A["loc"]
    end1 = r1.valid_end(ra["loc"]["t"], ra["loc"]["odd"], ra["loc"]["r"], P["odd_max"], t_c2 - 16.0)
    if len(loc2["t"]) < 100:
        why = f"the pair could not be read: {len(loc2['t'])} slices"
        check(cid("T3", h, arm), f"{tag}: the second restart's r_th(t) equals the first's for t <= {P['t3']:g} to {P['bar_t3']:g} (the issue's test)", False, why)
        if arm == "grid":
            check(cid("T3b", h, arm), f"{tag}: the difference r_th(second) - r_th(first) is the removed mode, alpha* odd_1(t), to {P['bar_t3b']:g}", False, why)
        check(cid("END", h, arm), f"{tag}: the second pair's readable stall extends at least {P['end_gain']:g} past the first's end", False, why)
        return dict(end2=0.0, end1=end1, reach=0.0, t=loc2["t"], r=loc2["r"], tau=loc2["tau"], odd=loc2["odd"])
    t_a, d3 = common_diff(r1loc, s_c1, loc2, s_c2, t_c2 + 0.5, P["t3"])
    mx3 = float(np.abs(d3).max()) if len(d3) else float("nan")
    k3 = int(np.argmax(np.abs(d3))) if len(d3) else 0
    check(cid("T3", h, arm), f"{tag}: the second restart's r_th(t) equals the first's for t <= {P['t3']:g} to {P['bar_t3']:g} (the issue's test)",
          len(d3) > 100 and np.isfinite(mx3) and mx3 <= P["bar_t3"], (f"max |dr| = {fmt(mx3)} at t = {t_a[k3]:.2f} over {len(d3)} slices from t = {t_a[0]:.2f}; at t = 36: {d3[-1]:+.2e}" if len(d3) else "no common slice"))
    t_b, d3b, odd_b = common_diff(ra["loc"], s_c1, loc2, s_c2, t_c2 + 0.5, min(end1, 44.0), with_odd=True)
    pred = tj["alpha_star"] * odd_b
    res3b = float(np.abs(d3b - pred).max()) if len(d3b) else float("nan")
    if arm == "grid":
        check(cid("T3b", h, arm), f"{tag}: the difference r_th(second) - r_th(first) is the removed mode, alpha* odd_1(t), to {P['bar_t3b']:g} from t_c + 0.5 to min(end of the first pair, 44)",
              np.isfinite(res3b) and res3b <= P["bar_t3b"], f"max |d - alpha* odd_1| = {fmt(res3b)}; max |d| = {fmt(float(np.abs(d3b).max()) if len(d3b) else float('nan'))} at t up to {t_b[-1] if len(t_b) else float('nan'):.2f}; alpha* = {tj['alpha_star']:+.4f}")
    else:
        print(f"    (reported) {tag}: r_th(second) - r_th(first) up to t = {t_b[-1] if len(t_b) else float('nan'):.2f}: max |d| = {fmt(float(np.abs(d3b).max()) if len(d3b) else float('nan'))}; against alpha* odd_1: max |d - alpha* odd_1| = {fmt(res3b)} "
              f"(the re-solve changes the data by O(h^2), so the removed mode is not all of the difference; alpha* = {tj['alpha_star']:+.4f}, bracket x{tj['bracket_mult']:g})")
    # post hoc (added after the runs of record were read; gates nothing): the first restart's own contamination bound against the difference
    t_p, d_p, o_p = common_diff(ra["loc"], s_c1, loc2, s_c2, t_c2 + 0.5, P["t3"], with_odd=True)
    if len(d_p):
        print(f"    (post hoc) {tag}: |odd_1(36)| = {fmt(abs(o_p[-1]))} (the first restart's pair: its mean may carry the mode up to this); |r_2 - r_1| / |odd_1| = {abs(d_p[-1] / o_p[-1]):.3f} at t = 36, "
              f"max {float(np.max(np.abs(d_p) / np.abs(o_p))):.3f} over t = {t_p[0]:.2f} .. 36; alpha* = {tj['alpha_star']:+.4f}")
    t2, tau2, r2, odd2 = loc2["t"] + 0.0, loc2["tau"], loc2["r"], loc2["odd"]
    end2 = r1.valid_end(t2, odd2, r2, P["odd_max"], t_c2)
    reach = float(t2[-1])
    end2_eff = min(end2, reach)
    check(cid("END", h, arm), f"{tag}: the second pair's readable stall (|odd| <= {P['odd_max']:g}), or the reach of the first restart's rays, extends at least {P['end_gain']:g} past the first's end",
          end2_eff >= end1 + P["end_gain"], f"ends at t = {end2:.2f} ({'limited by the reach of the rays, t = ' + format(reach, '.2f') if not np.isfinite(end2) else 'its own end'}) against {end1:.2f} (the first restart's)")
    if not np.isfinite(end2):
        kk = t2 >= reach - 3.0
        sl, ic = np.polyfit(t2[kk], np.log(np.abs(odd2[kk])), 1)
        print(f"    (reported) {tag}: |odd| = {fmt(abs(odd2[-1]))} at the reach t = {reach:.2f}; growth {sl:.3f} per unit t over the last 3; |odd| = {P['odd_max']:g} extrapolated at t = {(math.log(P['odd_max']) - ic) / sl:.2f}")
    # reported: the table of the issue's item 4
    sp = r1.speeds(t2, tau2 * (SQ2 if mut("tau_unit") else 1.0), r2, odd2, P["ts"])
    sp1 = r1.speeds(ra["loc"]["t"], ra["loc"]["tau"], ra["loc"]["r"], ra["loc"]["odd"], P["ts"][:2])
    rows = A["mem"]["rows"]
    gm = []
    for x in P["ts"]:
        cand = [rw for rw in rows if abs(rw["t"] - x) < 0.02 and np.isfinite(rw["g1_m"])]
        gm.append(cand[0]["g1_m"] if cand else float("nan"))
    print(f"    (reported) {tag}: end of the readable stall {end2:.2f} (first restart {end1:.2f}); alpha* = {tj['alpha_star']:+.5f}; floor lifetimes median {med:.1f}")
    for x, s_, g_ in zip(P["ts"], sp, gm):
        k = int(np.argmin(np.abs(t2 - x)))
        print(f"    (reported) {tag}: t = {x:g}: r_th = {float(np.interp(x, t2, r2)):.7f}, dr_th/dtau = {s_:+.4e} (the mean may carry the mode: speed within 1.15 |odd| = {fmt(1.15 * abs(odd2[k]))}), gamma_1 = {g_:.6f}, |odd| = {fmt(abs(odd2[k]))}")
    try:
        fz = td.fit_rdot(t2, tau2, r2, odd2, win=(36.0, min(end2_eff, 56.0)), odd_max=1e-5)
        print(f"    (post hoc) {tag}: dr_th/dtau = a + c exp(-kappa (tau - tau_0)) on t = 36 .. {min(end2_eff, 56.0):.1f} where |odd| <= 1e-5: a = {fz['inf']:+.4e} +- {fz['se_inf']:.1e}, c = {fz['c']:+.3e}, kappa = {fz['kappa']:.3f} +- {fz['se_kappa']:.3f} (rms {fz['rms']:.1e}, n = {fz['n']})")
        rd_all = td.rdot_local(tau2, r2)
        mk = np.isfinite(rd_all) & (t2 >= 36.0) & (np.abs(odd2) <= 1e-5)
        kmax = int(np.argmax(np.where(mk, rd_all, -np.inf)))
        print(f"    (post hoc) {tag}: the speed's maximum where |odd| <= 1e-5 is {rd_all[kmax]:+.4e} at t = {t2[kmax]:.2f}")
    except Exception as ex:                                  # pragma: no cover
        print(f"    (post hoc) {tag}: speed fit failed: {ex!r}")
    print(f"    (reported) {tag}: first restart's dr_th/dtau at t = 36, 40: {sp1[0]:+.4e}, {sp1[1]:+.4e}; second restart's at 36: {sp[0]:+.4e}")
    g1d = []
    for rw in rows:
        q = [x for x in ra["mem"]["rows"] if x["s"] + s_c1 == rw["s"] + s_c2 and np.isfinite(x["g1_m"]) and len(x.get("rr_m", [])) == len(rw.get("rr_m", [])) == 5]
        if q and np.isfinite(rw["g1_m"]):
            g1d.append((rw["t"], rw["g1_m"] - q[0]["g1_m"]))
    if g1d:
        print(f"    (reported) {tag}: gamma_1 second minus first on {len(g1d)} common profile slices: " + ", ".join(f"{t:.1f}: {d:+.1e}" for t, d in g1d[:6]))
    return dict(end2=end2, end1=end1, reach=reach, t=t2, r=r2, tau=tau2, odd=odd2)


def analyze_cmd(raw, i284, hs=H_REC, baseline=None, emit=None):
    t0 = time.time()
    chk_series2()
    out = {}
    for h in hs:
        D = load_run2(raw, h, i284)
        print(f"\n== h = {h:g}: corner 2 at t = {D['grid']['meta']['t1']:.3f}, delta' = {D['grid']['meta']['delta']:.3e}")
        out[h] = {arm: analyze_arm(h, arm, D) for arm in ARMS}
    if len(hs) == 2:
        for arm in ARMS:
            v = []
            for i_h, h in enumerate(hs):
                z = out[h][arm]
                v.append((float(np.interp(40.0, z["t"], z["r"])) if len(z["t"]) else float("nan")) * (1.0 + 2e-4 if (mut("hdiff_scale") and i_h == 0) else 1.0))
            check(f"HDIFF2[{arm}]", f"{arm} arm: r_th(40) at h = {hs[0]:g} and {hs[1]:g} agree within {CRIT['bar_hdiff']:g}", bool(abs(v[0] - v[1]) <= CRIT["bar_hdiff"]),
                  f"{v[0]:.7f}, {v[1]:.7f}: difference {v[0] - v[1]:+.2e}")
            for x in CRIT["ts"][1:]:
                a_, b_ = (float(np.interp(x, out[h][arm]["t"], out[h][arm]["r"])) if min(out[h][arm]["end2"], out[h][arm]["reach"]) > x else float("nan") for h in hs)
                sp_ = [r1.speeds(out[h][arm]["t"], out[h][arm]["tau"], out[h][arm]["r"], out[h][arm]["odd"], (x,))[0] for h in hs]
                print(f"    (reported) {arm} arm, t = {x:g}: r_th {a_:.7f} (h = {hs[0]:g}), {b_:.7f} ({hs[1]:g}), difference {a_ - b_:+.2e}; dr_th/dtau {sp_[0]:+.4e}, {sp_[1]:+.4e}, difference {sp_[0] - sp_[1]:+.2e}")
    fail = sorted({r1.canon(c) for c, ok, ph in results if ok is False and not ph})
    print(f"\n{len(results)} checks, {len(fail)} gating checks failed; {time.time() - t0:.0f} s")
    print("FAILING " + json.dumps(fail))
    if emit:
        json.dump(fail, open(emit, "w"))
    if MUT is not None and baseline:
        base = set(json.load(open(baseline)))
        new = sorted(set(fail) - base)
        want = sorted(MUTATIONS.get(MUT, []))
        print(f"mutation {MUT}: newly failing {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if fail else 0


def main():
    if os.name == "nt":                                    # #480: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--h", type=float)
    ap.add_argument("--arm", default="grid")
    ap.add_argument("--t2", type=float, default=None)
    ap.add_argument("--i284", default=I284)
    ap.add_argument("--out")
    ap.add_argument("--base")
    ap.add_argument("--tune")
    ap.add_argument("--rays", default="grid")
    ap.add_argument("--plant", type=float, default=0.0)
    ap.add_argument("--raw")
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--baseline")
    ap.add_argument("--emit")
    ap.add_argument("--max_secs", type=float, default=7200.0)
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    set_mut(a.mutate)
    t2 = CRIT["t2"] if a.t2 is None else a.t2
    if a.cmd == "base2":
        base2_cmd(a.h, a.arm, t2, a.i284, a.out, nw=CRIT["nw"])
    elif a.cmd == "tune2":
        tune2_cmd(a.base, a.out, rays=a.rays, plant_k=a.plant, max_secs=a.max_secs)
    elif a.cmd == "read2":
        read2_cmd(a.base, a.tune, a.out, rays=a.rays)
    elif a.cmd == "repro2":
        repro2_cmd(a.base, a.out, a.i284)
    elif a.cmd == "move2":
        for arm in ("grid", "resolve"):
            move2_cmd(a.h, a.out, arm=arm, **{k: CRIT["move"][k] for k in ("v", "t1", "t2", "t_cap")})
    elif a.cmd == "analyze":
        raise SystemExit(analyze_cmd(a.raw, a.i284, tuple(float(x) for x in a.hs.split(",")), baseline=a.baseline, emit=a.emit))
    else:
        raise SystemExit(f"unknown command {a.cmd}")


if __name__ == "__main__":
    main()
