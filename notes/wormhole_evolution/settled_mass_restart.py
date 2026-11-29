#!/usr/bin/env python3
"""Follow family G's D = 4 stall past the pair's roundoff floor by restart (#284). D = 4 (n = 2), B = 0.1, h = 0.01 and 0.005.

The tuned member of #267 is the pair p*_h -/+ delta; its unstable mode (rate 1.15 per unit t) reaches the pair's roundoff floor near t = 22, because p*_h is only
fixed to 3e-14. Re-tune by restart: the pair is evolved to the corner (x+_1, x-_1) of the throat locus at t_1, where the odd part is still 1e-4 of r; the rays
x- = x-_1 and x+ = x+_1 through the corner are new characteristic data for the corner's future (dn.Data with x0p, x0m); the mode's amplitude on them is a free
number A, bisected on the fate of the future down to the rounding of the data, and the pair A -/+ delta' is read with the readers of #266 and #267.

    python3 settled_mass_restart.py base    --h=0.01 --e=10 --t1=17 --out=DIR [--c=0]        the pair's rays through the corner and a window of the continuation
    python3 settled_mass_restart.py tune    --base=DIR --out=DIR [--rays=resolve|grid]        bisect A on the fate to the rounding floor
    python3 settled_mass_restart.py read    --base=DIR --tune=DIR --out=DIR [--dp=K]          the pair A -/+ delta': locus, profile slices, member rows
    python3 settled_mass_restart.py repro   --base=DIR                                         the unchanged-rays restart against the base continuation (bit for bit)
    python3 settled_mass_restart.py planted [--mutate=NAME]                                    planted cases of the data path and of the analysis
    python3 settled_mass_restart.py analyze --raw=DIR [--mutate=NAME]                          every check and table from the stored runs

Conventions as throat_locus.py: a = 1 is the throat radius of the initial static wormhole, 8 pi G = 1, t = (x+ + x-)/sqrt2, l = (x+ - x-)/sqrt2, fields
G[q, i, j] with q = 0 r, 1 f, 2 ghost, 3 normal. Status words as in AGENTS.md: every number is numerical evidence.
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
import settled_mass_b as b          # noqa: E402  (#266's driver: dn, threshold, throat_locus and the readers, unchanged)
import throat_drift as td           # noqa: E402  (#255's estimator of the throat radius's speed)
dn, th, tl = b.dn, b.th, b.tl

SQ2 = math.sqrt(2.0)
MUT = None
ND = 2
FAM, B0 = "G", 0.1
I267 = os.path.expanduser(os.environ.get("SETTLED_I267", "~/Source/negative-mass-raw/I267-mac"))   # #399: a #267-layout root of new h
RCUT, FCUT = th.CRIT["rcut"], th.CRIT["fcut"]


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# the base pair: p*_h + c -/+ delta evolved to the corner, the rays through it and a window of the continuation
# --------------------------------------------------------------------------------------------------------------------
def pstar_of(h, i267=I267):
    return json.load(open(f"{i267}/runs/G_B0.1/h{h:g}/pstar/summary.json"))["ps"]


def corner_of(h, e, t1, i267=I267):
    """The node (i1, j1) of the pair's throat locus at the slice s1 = round(t1 sqrt2 / h) (#267's stored locus, read only): the node of the minimum of r."""
    L = np.load(f"{i267}/runs/G_B0.1/h{h:g}/e{int(e)}/member/locus.npz")
    sa, sb = L["s_a"], L["s_b"]
    s1 = int(round(t1 * SQ2 / h))
    ka, kb = int(np.searchsorted(sa, s1)), int(np.searchsorted(sb, s1))
    assert sa[ka] == s1 and sb[kb] == s1, "no locus slice at s1"
    l1 = 0.5 * (float(L["l_a"][ka]) + float(L["l_b"][kb]))
    i1 = int(round((s1 + SQ2 * l1 / h) / 2.0))
    return i1, s1 - i1, s1, l1


def rays_of(d, i1, j1, nr, nw):
    """Evolve d (dn.row_step unchanged, row by row, as dn.evolve's numba path) and return the two rays through the node (i1, j1), nr + 1 nodes each, and the
    window blk[q, i, j] = G[q, i1 + i, j1 + j], 0 <= i, j <= nw. Phase 1 evolves rows 0..j1 over columns 0..i1 + nr; phase 2 rows j1 + 1.. over columns 0..i1 + nw."""
    n, h, eps, nf = d.n, d.h, d.eps, d.nf
    par = dn.kernel_params(n, eps, 1)
    L1 = i1 + nr + 1
    old = np.ascontiguousarray(d.Sp[:, :L1].copy())
    dold = np.zeros(L1, np.uint8)
    new = np.empty_like(old)
    dnew = np.zeros(L1, np.uint8)
    for j in range(1, j1 + 1):
        new[:, 0] = d.Sm[:, j]
        dnew[0] = 0
        dn.row_step(old, new, dold, dnew, h, par, eps, RCUT, FCUT, 1)
        old, new = new, old
        dold, dnew = dnew, dold
    dead_p = int(dold[i1:].sum())
    Sp = old[:, i1:i1 + nr + 1].copy()
    L2 = i1 + nw + 1
    old = np.ascontiguousarray(old[:, :L2].copy())
    dold = dold[:L2].copy()
    new = np.empty_like(old)
    dnew = np.zeros(L2, np.uint8)
    col = np.empty((nf, nr + 1))
    col[:, 0] = old[:, i1]
    blk = np.empty((nf, nw + 1, nw + 1))
    blk[:, :, 0] = old[:, i1:i1 + nw + 1]
    dead_m = int(dold[i1])
    for jj in range(1, nr + 1):
        new[:, 0] = d.Sm[:, j1 + jj]
        dnew[0] = 0
        dn.row_step(old, new, dold, dnew, h, par, eps, RCUT, FCUT, 1)
        col[:, jj] = new[:, i1]
        dead_m += int(dnew[i1])
        if jj <= nw:
            blk[:, :, jj] = new[:, i1:i1 + nw + 1]
        old, new = new, old
        dold, dnew = dnew, dold
    return Sp, col, blk, dead_p, dead_m


def base_cmd(h, e, t1, out, c=0.0, t_cap=52.0, nw=200, i267=I267, corner=None):
    """The members a, b = p*_h + c -/+ 10^-e: the rays through the corner (i1, j1) long enough for the triangle of the reading to t_cap, and the window."""
    b.set_family(FAM, B0)
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    ps = pstar_of(h, i267)
    i1, j1, s1, l1 = corner if corner else corner_of(h, e, t1, i267)
    nr = int((t_cap - s1 * h / SQ2) * SQ2 / h) + 4
    delta = 10.0 ** (-float(e))
    Nd = max(tl.tcap_smax(h, 34.0), i1 + nr + 2, j1 + nr + 2)
    arrs, dead = {}, {}
    for tag, sg in (("a", -1.0), ("b", 1.0)):
        A = ps + c + sg * delta
        d = tl.make_data(ND, FAM, h, Nd, A, bare=True)
        Sp, Sm, blk, dp, dm = rays_of(d, i1, j1, nr, nw)
        arrs[f"Sp_{tag}"], arrs[f"Sm_{tag}"], arrs[f"blk_{tag}"] = Sp, Sm, blk
        dead[tag] = (dp, dm)
        arrs[f"A_{tag}"] = np.array(A)
        print(f"member {tag}: A = {A!r}, dead nodes on the rays {dp}, {dm}, {time.time() - t0:.0f} s", flush=True)
    meta = dict(h=h, e=float(e), delta=delta, ps=ps, c=c, t1=t1, i1=i1, j1=j1, s1=s1, l1=l1, nr=nr, nw=nw, Nd=Nd, t_cap=t_cap, dead=dead, eps=[-1.0, 1.0],
                secs=round(time.time() - t0, 1))
    np.savez_compressed(os.path.join(out, "base.npz"), **arrs)
    json.dump(meta, open(os.path.join(out, "base.json"), "w"), indent=1)
    print(json.dumps(meta), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the restart data: mean + A * (normalized odd part), r re-solved from the ray constraint
# --------------------------------------------------------------------------------------------------------------------
try:
    import numba as nb
    _jit = nb.njit(cache=True)
except Exception:                      # pragma: no cover
    def _jit(f):
        return f


@_jit
def _rk4(r0, v0, S0, Sh, S1, f0, fh, f1, h, n):
    """r'' + f' r' + (S/n) r = 0 (the ray constraint C_++ = 0, S = sum eps phi'^2) by RK4 with the sources at the nodes and half nodes, as dn.ellis_rays."""
    N = len(S0)
    r = np.empty(N + 1)
    v = np.empty(N + 1)
    r[0] = r0
    v[0] = v0
    for i in range(N):
        y0 = r[i]
        y1 = v[i]
        k1a = y1
        k1b = -f0[i] * y1 - (S0[i] / n) * y0
        ya = y0 + 0.5 * h * k1a
        yb = y1 + 0.5 * h * k1b
        k2a = yb
        k2b = -fh[i] * yb - (Sh[i] / n) * ya
        ya = y0 + 0.5 * h * k2a
        yb = y1 + 0.5 * h * k2b
        k3a = yb
        k3b = -fh[i] * yb - (Sh[i] / n) * ya
        ya = y0 + h * k3a
        yb = y1 + h * k3b
        k4a = yb
        k4b = -f1[i] * yb - (S1[i] / n) * ya
        r[i + 1] = y0 + h / 6.0 * (k1a + 2.0 * k2a + 2.0 * k3a + k4a)
        v[i + 1] = y1 + h / 6.0 * (k1b + 2.0 * k2b + 2.0 * k3b + k4b)
    return r


D1_FWD = np.array([-25.0, 48.0, -36.0, 16.0, -3.0]) / 12.0      # fourth-order one-sided first derivative (times 1/h)


def load_base(path):
    z = np.load(os.path.join(path, "base.npz"))
    meta = json.load(open(os.path.join(path, "base.json")))
    return {k: z[k] for k in z.files}, meta


class Restart:
    """Characteristic data on the rays through the corner as a function of A: fields = mean + A Q with Q = (b - a)/(2 delta) of the two members; r is re-solved
    from the ray constraint from the corner values r(0), r'(0) of the same combination (resolve=True), or is the grid's own mean + A Q (resolve=False)."""

    def __init__(self, arrs, meta, resolve=True):
        from scipy.interpolate import make_interp_spline
        self.meta, self.resolve = meta, resolve
        self.h, self.delta = meta["h"], meta["delta"]
        self.i1, self.j1, self.nr = meta["i1"], meta["j1"], meta["nr"]
        self.n, self.eps = ND, np.array(meta.get("eps", [-1.0, 1.0]), float)
        self.nf = 2 + len(self.eps)
        nr, h = self.nr, self.h
        den = self.delta if mut("q_scale") else (2.2 * self.delta if mut("q_10") else 2.0 * self.delta)
        sg = 1.0
        self.M, self.Q = [], []
        for ray in ("Sp", "Sm"):
            a, bb = arrs[f"{ray}_a"], arrs[f"{ray}_b"]
            self.M.append(0.5 * (a + bb))
            self.Q.append(sg * (bb - a) / den)
        if mut("swap_rays"):
            self.M[0], self.M[1] = self.M[1], self.M[0]
            self.Q[0], self.Q[1] = self.Q[1], self.Q[0]
        s = np.arange(nr + 1) * h
        pts = np.concatenate([s[:-1], s[:-1] + 0.5 * h, s[1:]])
        self.dM, self.dQ = [], []
        for ray in range(2):
            dm_, dq_ = {}, {}
            for q in range(1, self.nf):
                dm_[q] = make_interp_spline(s, self.M[ray][q], k=5)(pts, nu=1)
                dq_[q] = make_interp_spline(s, self.Q[ray][q], k=5)(pts, nu=1)
            self.dM.append(dm_)
            self.dQ.append(dq_)

    def solve_r(self, ray, A):
        nr, h = self.nr, self.h
        S = np.zeros(3 * nr)
        for k in range(len(self.eps)):
            dphi = self.dM[ray][2 + k] + A * self.dQ[ray][2 + k]
            S += self.eps[k] * dphi ** 2
        fp = np.zeros(3 * nr) if mut("no_fprime") else self.dM[ray][1] + A * self.dQ[ray][1]
        r0 = self.M[ray][0, 0] + A * self.Q[ray][0, 0]
        rr = self.M[ray][0, :5] + A * self.Q[ray][0, :5]
        v0 = 0.0 if mut("rp0_zero") else float(D1_FWD @ rr) / h + (1e-4 if mut("rp0_off") else 0.0)
        return _rk4(r0, v0, S[:nr], S[nr:2 * nr], S[2 * nr:], fp[:nr], fp[nr:2 * nr], fp[2 * nr:], h, float(self.n))

    def data(self, A, N=None):
        N = self.nr if N is None else min(int(N), self.nr)
        rays = []
        for ray in range(2):
            U = np.empty((self.nf, N + 1))
            U[1:] = (self.M[ray][1:, :N + 1] + A * self.Q[ray][1:, :N + 1])
            U[0] = self.solve_r(ray, A)[:N + 1] if self.resolve else self.M[ray][0, :N + 1] + A * self.Q[ray][0, :N + 1]
            rays.append(U)
        return dn.Data(self.n, self.eps, N, self.h, rays[0], rays[1], x0p=self.i1 * self.h, x0m=self.j1 * self.h, name="restart")


def member_data(arrs, meta, tag, N=None):
    """A member's own rays unchanged (the restart of the base run itself)."""
    nr = meta["nr"]
    N = nr if N is None else min(int(N), nr)
    h, i1, j1 = meta["h"], meta["i1"], meta["j1"]
    sh = 1 if mut("corner_off") else 0                  # corner_off: the rays start one node past the corner
    Sp, Sm = arrs[f"Sp_{tag}"], arrs[f"Sm_{tag}"]
    if mut("swap_rays"):
        Sp, Sm = Sm, Sp
    return dn.Data(ND, meta.get("eps", [-1.0, 1.0]), N - sh, h, Sp[:, sh:N + 1].copy(), Sm[:, :N + 1 - sh].copy(), x0p=i1 * h, x0m=j1 * h, name="restart_unchanged")


def n_fate(meta, t_end=60.0):
    """Side of the rectangle of a fate run: its diagonal reaches t_end."""
    t_c = (meta["i1"] + meta["j1"]) * meta["h"] / SQ2
    return min(meta["nr"], int(math.ceil((t_end - t_c) / (SQ2 * meta["h"]))))


def fate_run(d):
    """One run to #40's event on the restart rectangle: dict(fate, T, cell); fate -1 collapse, +1 expansion, 0 none."""
    t0 = time.time()
    res = dn.evolve(d, stop=True, store=False, tol=th.CRIT["trap_tol"], rexp=th.CRIT["rexp"], rcut=RCUT, fcut=FCUT)
    ev = res.events
    out = dict(fate=0, T=None, j=None, i=None)
    if ev:
        key = next(iter(ev))
        out.update(fate=-1 if key == "collapse" else 1, T=dn.event_time(res, key)[2], j=int(ev[key][0]), i=int(ev[key][1]))
    out["secs"] = round(time.time() - t0, 2)
    return out


def tune_cmd(base, out, rays="resolve", tol=1e-23, nf_t_end=60.0, bracket=None):
    """Bisect A on the fate of the restart to hi - lo <= tol (threshold.bisect, the bracket (-delta, +delta) holds the two members)."""
    tol = 1e-14 if mut("tol_loose") else tol
    arrs, meta = load_base(base)
    R = Restart(arrs, meta, resolve=(rays == "resolve"))
    Nf = n_fate(meta, nf_t_end)
    os.makedirs(out, exist_ok=True)
    sink = th.Sink(os.path.join(out, "points.jsonl"))
    t0 = time.time()
    cnt = [0]

    def run(A):
        cnt[0] += 1
        r = fate_run(R.data(A, Nf))
        r["A"] = A
        return r
    mult, lo, hi, stopped = 1.0, None, None, "bracket"
    for mult in ((1.0,) if bracket else (1.0, 10.0, 100.0, 1000.0, 10000.0)):           # the members (+-delta) bracket the threshold; a mutated data path may need more
        try:
            lo, hi, stopped = th.bisect(run, *(bracket if bracket else (-mult * meta["delta"], mult * meta["delta"])), tol, sink)
            break
        except RuntimeError as ex:
            print(f"bracket x{mult:g} failed: {ex}", flush=True)
    if lo is None:
        lo, hi = 0.0, float("inf")
    summ = dict(bracket_mult=mult, rays=rays, h=meta["h"], e=meta["e"], delta=meta["delta"], c=meta["c"], t1=meta["t1"], lo=lo, hi=hi, A_star=0.5 * (lo + hi) if np.isfinite(hi) else 0.0, width=hi - lo, stopped=stopped,
                runs=cnt[0], Nf=Nf, nf_t_end=nf_t_end, secs=round(time.time() - t0, 1))
    json.dump(summ, open(os.path.join(out, "tune.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)
    return summ


# --------------------------------------------------------------------------------------------------------------------
# the reading: the pair A -/+ delta', locus and profile slices through throat_locus.sweep, offsets of the corner added
# --------------------------------------------------------------------------------------------------------------------
PROF_DT = 0.5


def read_pair(R, A_star, dp, t_cap, t_prof0, log=None, keep_prof=True):
    """The two runs A_star -/+ dp through throat_locus.sweep (dn.row_step unchanged) on the triangle that reaches t_cap; t, l, tau are those of the whole spacetime
    (the sweep's are relative to the corner). Returns {-1: L_a, +1: L_b}, t_corner."""
    meta = R.meta
    h, i1, j1 = meta["h"], meta["i1"], meta["j1"]
    t_c = (i1 + j1) * h / SQ2
    l_c = (i1 - j1) * h / SQ2
    smax = min(int((t_cap - t_c) * SQ2 / h), R.nr)
    s1 = meta["i1"] + meta["j1"]
    tk = [t for t in np.arange(3.0, t_cap - 3.0 + 1e-9, PROF_DT) if t >= t_prof0]       # #267's nominal times, so that its slices s = round(t sqrt2 / h) are ours
    prof_s = sorted({int(round(t * SQ2 / h)) - s1 for t in tk}) if keep_prof else []
    runs = {}
    for sd in (-1, 1):
        t0 = time.time()
        d = R.data(A_star + sd * dp, smax)
        L = tl.sweep(d, smax=smax, stop=True, col_levels=tl.LEVELS["col"], exp_levels=tl.LEVELS["exp"], prof_s=prof_s, log=log)
        tl.locus_series(L)
        if not mut("no_offset"):
            L["t"] = L["t"] + t_c
            L["l"] = L["l"] + l_c
        g = L["dtaudt"]
        L["tau"] = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(L["t"]))]) if len(g) else g       # from the first valid slice; aligned by the caller
        runs[sd] = L
        if log:
            log(f"pair side {sd}: A = {A_star + sd * dp!r}, {time.time() - t0:.0f} s, slices {len(L['s'])}, cross {L['cross']}, ev40 {L['ev40']}")
    return runs, t_c


def gamma_of_s(s):
    return b.gamma_of_s(s)


def restart_rows(La, Lb, t_c, tmax, t_min):
    """b.member_rows with the corner's time offset: for each profile slice, the throat radius of the pair's mean locus and the member fitted on the pair's mean profile."""
    rows = []
    r_pts = np.array(tl.STALL["r_pts"], float)
    sa, sb = La["s"], Lb["s"]
    h = La["h"]
    for s_k in sorted(La["prof"]):
        t = t_c + s_k * h / SQ2
        if t > tmax:
            break
        if t < t_min:
            continue
        ka, kb = np.searchsorted(sa, s_k), np.searchsorted(sb, s_k)
        if ka >= len(sa) or sa[ka] != s_k or kb >= len(sb) or sb[kb] != s_k:
            continue
        rth_a, rth_b = float(La["r"][ka]), float(Lb["r"][kb])
        rth = 0.5 * (rth_a + rth_b)
        row = dict(s=int(s_k), t=float(t), r_th=rth, r_th_a=rth_a, r_th_b=rth_b, v=float(0.5 * (La["v"][ka] + Lb["v"][kb])), f=float(0.5 * (La["f"][ka] + Lb["f"][kb])),
                   l=float(0.5 * (La["l"][ka] + Lb["l"][kb])))
        L1 = {"prof": {s_k: b.mean_profile(La, Lb, s_k)}}
        Mp, Mm, r_node, ic, M = tl.slice_masses(L1, s_k, ND, r_pts * rth)
        good = np.isfinite(Mp) & np.isfinite(Mm)
        if good.sum() >= 3:
            sth, rms = tl.fit_asym(ND, rth, (r_pts * rth)[good], Mp[good], Mm[good])
            row.update(s_m=sth, rms_m=rms, g1_m=gamma_of_s(sth), Mp_m=Mp[good].tolist(), Mm_m=Mm[good].tolist(), rr_m=(r_pts * rth)[good].tolist())
        else:
            row.update(s_m=float("nan"), rms_m=float("nan"), g1_m=float("nan"))
        rows.append(row)
    return rows


def read_cmd(base, tune, out, dp_k=1.0, rays="resolve", t_cap=52.0, t_prof_after=4.0):
    arrs, meta = load_base(base)
    tj = json.load(open(os.path.join(tune, "tune.json")))
    R = Restart(arrs, meta, resolve=(rays == "resolve"))
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    dp = dp_k * tj["width"] / 2.0 if np.isfinite(tj["width"]) else meta["delta"]
    t_c = (meta["i1"] + meta["j1"]) * meta["h"] / SQ2
    runs, t_c = read_pair(R, tj["A_star"], dp, t_cap, t_c + t_prof_after, log=lambda m: print(m, flush=True))
    La, Lb = runs[-1], runs[1]
    # proper time: both runs aligned so that the mean tau at the first common slice is 0 (the caller aligns it to the stored pair)
    sa, sb = La["s"], Lb["s"]
    common = np.intersect1d(sa, sb)
    ia, ib = np.searchsorted(sa, common), np.searchsorted(sb, common)
    t = 0.5 * (La["t"][ia] + Lb["t"][ib])
    tau = 0.5 * (La["tau"][ia] + Lb["tau"][ib])
    r = 0.5 * (La["r"][ia] + Lb["r"][ib])
    odd = 0.5 * (Lb["r"][ib] - La["r"][ia])
    rows = restart_rows(La, Lb, t_c, t_cap, t_c + t_prof_after)
    json.dump(dict(meta=meta, tune=tj, dp=dp, dp_k=dp_k, rays=rays, t_c=t_c, rows=rows, cross_a=La["cross"], cross_b=Lb["cross"], ev40_a={k: list(v) for k, v in La["ev40"].items()},
                   ev40_b={k: list(v) for k, v in Lb["ev40"].items()}, secs=round(time.time() - t0, 1)), open(os.path.join(out, "member.json"), "w"))
    np.savez_compressed(os.path.join(out, "locus.npz"), s=common, t=t, tau=tau, r=r, odd=odd, l=0.5 * (La["l"][ia] + Lb["l"][ib]), f=0.5 * (La["f"][ia] + Lb["f"][ib]),
                        v=0.5 * (La["v"][ia] + Lb["v"][ib]), t_a=La["t"], r_a=La["r"], s_a=La["s"], t_b=Lb["t"], r_b=Lb["r"], s_b=Lb["s"])
    print(json.dumps(dict(dp=dp, t_c=t_c, secs=round(time.time() - t0, 1))), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# checks that need a run: the unchanged-rays restart against the base continuation, and the planted cases of the data path
# --------------------------------------------------------------------------------------------------------------------
def repro_cmd(base, out):
    """REP: a member's own rays as restart data reproduce the base continuation bit for bit over the window. REPb: the A-path data(A = -/+ delta) of each arm against
    the members (the grid arm to the rounding of M + A Q; the resolve arm differs by the re-solve of r: reported)."""
    arrs, meta = load_base(base)
    nw = meta["nw"]
    res = {}
    for tag in ("a", "b"):
        G = dn.evolve(member_data(arrs, meta, tag, N=nw), store=True, stop=False).G
        res[f"rep_{tag}"] = float(np.abs(G - arrs[f"blk_{tag}"][:, :G.shape[1], :G.shape[2]]).max())
    for arm in ("grid", "resolve"):
        R = Restart(arrs, meta, resolve=(arm == "resolve"))
        for tag, sg in (("a", -1.0), ("b", 1.0)):
            d = R.data(sg * meta["delta"], nw)
            G = dn.evolve(d, store=True, stop=False).G
            res[f"repb_{arm}_{tag}"] = float(np.abs(G - arrs[f"blk_{tag}"]).max())
            res[f"raydiff_{arm}_{tag}"] = float(max(np.abs(d.Sp - arrs[f"Sp_{tag}"][:, :nw + 1]).max(), np.abs(d.Sm - arrs[f"Sm_{tag}"][:, :nw + 1]).max()))
            res[f"rdiff_{arm}_{tag}"] = float(max(np.abs(d.Sp[0] - arrs[f"Sp_{tag}"][0, :nw + 1]).max(), np.abs(d.Sm[0] - arrs[f"Sm_{tag}"][0, :nw + 1]).max()))
    os.makedirs(out, exist_ok=True)
    json.dump(dict(h=meta["h"], nw=nw, **res), open(os.path.join(out, "repro.json"), "w"), indent=1)
    print(json.dumps(res), flush=True)
    return res


def resolve_exact_cmd(h, out, L=20.0):
    """Planted truth of the re-solve: the exact static wormhole in the gauge x+~ = F(x+) (throat_locus.gauge_rays, f != 0 on one ray) as the rays of a pair with
    Q = 0; the re-solved r against the exact r on both rays."""
    N = int(round(L / h))
    d = tl.gauge_rays(ND, N, h)
    arrs = dict(Sp_a=d.Sp, Sp_b=d.Sp, Sm_a=d.Sm, Sm_b=d.Sm)
    meta = dict(h=h, delta=1.0, i1=0, j1=0, nr=N, eps=[-1.0])
    R = Restart(arrs, meta, resolve=True)
    U = R.data(0.0)
    err = [float(np.abs(U.Sp[0] - d.Sp[0]).max()), float(np.abs(U.Sm[0] - d.Sm[0]).max())]
    res = dict(h=h, L=L, err_plus=err[0], err_minus=err[1], f_range=float(np.abs(d.Sp[1]).max()))
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, "resolve_exact.json"), "w"), indent=1)
    print(json.dumps(res), flush=True)
    return res


def move_cmd(h, out, v=0.13, t1=1.0, t_cap=5.0, nw=50, arm="grid"):
    """Planted moving static throat (the static ghost wormhole boosted by lam, throat l = v t, r_th = 1, f = 0; throat_locus.scaled_rays): evolved to the corner on
    the throat at t1, restarted from its rays (pair a = b, Q = 0) and read with the offsets; the exact locus is l = v t, tau = sqrt(1 - v^2) t."""
    b.set_family(FAM, B0)
    lam = tl.lam_of_v(v)
    s1 = int(round(t1 * SQ2 / h))
    i1 = int(round(s1 / (1.0 + lam ** 2)))
    j1 = s1 - i1
    nr = int((t_cap - s1 * h / SQ2) * SQ2 / h) + 4
    d = tl.scaled_rays(ND, max(i1, j1) + nr + 2, h, lam, pulses=(), eps=(-1.0,))
    Sp, Sm, blk, dp, dm = rays_of(d, i1, j1, nr, nw)
    arrs = dict(Sp_a=Sp, Sp_b=Sp, Sm_a=Sm, Sm_b=Sm)
    meta = dict(h=h, delta=1.0, i1=i1, j1=j1, nr=nr, eps=[-1.0], s1=s1)
    R = Restart(arrs, meta, resolve=(arm == "resolve"))
    runs, t_c = read_pair(R, 0.0, 0.0, t_cap, t_c_of(meta), keep_prof=False)
    L = runs[1]
    t, l, r, f, tau = L["t"], L["l"], L["r"], L["f"], L["tau"]
    ok = t >= t_c + 1.0
    lam_v = (1 - lam ** 2) / (1 + lam ** 2)
    res = dict(h=h, v=lam_v, arm=arm, t1=t1, s1=s1, i1=i1, j1=j1, t_c=t_c, n=int(ok.sum()), l_err=float(np.abs(l[ok] - lam_v * t[ok]).max()), r_err=float(np.abs(r[ok] - 1.0).max()),
               tau_err=float(np.abs((tau[ok] - tau[ok][0]) - math.sqrt(1 - lam_v ** 2) * (t[ok] - t[ok][0])).max()), f_err=float(np.abs(f[ok]).max()),
               t_first=float(t[ok][0]), t_last=float(t[ok][-1]))
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, f"move_{arm}.json"), "w"), indent=1)
    print(json.dumps(res), flush=True)
    return res


def t_c_of(meta):
    return (meta["i1"] + meta["j1"]) * meta["h"] / SQ2


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (the raw README, written before the runs of record) and the analysis
# --------------------------------------------------------------------------------------------------------------------
H_REC = (0.01, 0.005)                          # the issue's two h
ARMS = ("resolve", "grid")                     # resolve: the ruling's data (r re-solved from the ray constraint); grid: the unchanged mean + A Q (comparison arm)
CRIT = dict(
    e=11, t1=18.0, c_shift=3e-12, dp_k=1.0,                                # base pair 1e-11, corner at t = 18, planted shift of A, the reading pair is the final bracket
    bar_rep=0.0, bar_repb=1e-9,                                            # REP: bit for bit; REPb: the grid arm's data(A = -/+ delta) against the members, window of the base
    bar_shift=0.01,                                                        # PLANT-SHIFT: the recovered shift of A* to 1 % of c
    bar_width=1e-23, T_band=(1.8, 2.4), T_range=(1e-18, 1e-12), T_floor=40.0, n_floor=10,   # TUNE1, TUNE2 (lifetime per decade of |A - A*|), TUNE3 (median of the last 10 lifetimes)
    r20_t=(0.5, 20.0), bar_r20=1e-6,                                       # R20: from t_c + 0.5 to t = 20, against #267's e12 pair
    g1_t=24.0, bar_g1=1e-5,                                                # G1: gamma_1 (slices with all five radii) up to t = 24, against #267's e12 rows
    ext=dict(t0=20.0, t1=30.0, speed=1.26e-3, bar=5e-4), odd_max=3e-4,     # EXT: r_th(30) against r_th(20) + 1.26e-3 (tau - tau_20); the pair is read where |odd| <= odd_max
    bar_hdiff=1e-4,                                                        # HDIFF: r_th(30) between the two h
    bar_exact=2e-6,                                                        # PLANT-EXACT: the re-solved r against the exact r of a planted static wormhole in another gauge
    move=dict(v=0.13, t1=1.0, t_cap=5.0, bars=dict(l=2.2e-4, r=1.5e-3, tau=1.2e-3, f=2.9e-3), h0=0.02, ratio=(3.2, 4.8)),    # PLANT-MOVE bars at h = 0.02, scaled by (h/0.02)^2
    series=dict(r20=1.0069, tau20=19.2, speed=1.26e-3, dev=3e-4, t_end=36.0, bar=1e-9, bar_t=0.01),                               # PLANT-SERIES
)
MUTATIONS = {        # name: the checks that newly fire (computed in the development set at h = 0.02, raw I284-mac dev/mut, before they were declared in the README)
    "q_scale": ["PLANT-SHIFT:grid", "PLANT-SHIFT:resolve", "REPb"],         # Q normalized by delta instead of 2 delta
    "q_10": ["PLANT-SHIFT:grid", "PLANT-SHIFT:resolve", "REPb"],            # Q normalized by 2.2 delta
    "no_offset": ["EXT:grid", "EXT:resolve", "PLANT-MOVE:grid", "PLANT-MOVE:resolve", "R20c:grid"],     # the corner's t and l offsets not added to the sweep's
    "hdiff_scale": ["HDIFF:grid", "HDIFF:resolve"],                         # r_th(30) of the first h scaled by 1 + 2e-4
    "corner_off": ["REP"],                                                  # the rays of the restart start one node past the corner
    "no_fprime": ["EXT:resolve", "G1:resolve", "PLANT-EXACT", "PLANT-SHIFT:resolve", "TUNE1:resolve", "TUNE2:resolve"],     # f' r' dropped from the ray constraint
    "rp0_off": ["G1:resolve", "PLANT-EXACT", "PLANT-MOVE:resolve"],         # r'(0) of the re-solve shifted by 1e-4
    "tol_loose": ["EXT:grid", "EXT:resolve", "TUNE1:grid", "TUNE1:resolve", "TUNE2:grid", "TUNE2:resolve", "TUNE3:grid", "TUNE3:resolve"],     # bisection stopped at 1e-14
    "t_unit": ["TUNE2:grid", "TUNE2:resolve"],                              # lifetimes in units of sqrt2 t
    "tau_unit": ["EXT:grid", "EXT:resolve", "PLANT-SERIES"],                # proper time in units of sqrt2
    "speed_off": ["EXT:grid", "EXT:resolve", "PLANT-SERIES"],               # the extrapolation's speed 0.8 x 1.26e-3
    "ref_off": ["G1:grid", "G1:resolve"],                                   # #267's e11 pair as the reference instead of e12
}
results = []


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(x, f="{:.2e}"):
    return f.format(x) if x is not None and np.isfinite(x) else "nan"


def ref_pair(h, e, i267=I267):
    """#267's pair p*_h -/+ 10^-e (stored locus, read only): the mean on the common slices, the odd part, tau, and the member rows keyed by slice."""
    base = f"{i267}/runs/G_B0.1/h{h:g}/e{int(e)}/member"
    L = np.load(f"{base}/locus.npz")
    sa, sb = L["s_a"], L["s_b"]
    c = np.intersect1d(sa, sb)
    ia, ib = np.searchsorted(sa, c), np.searchsorted(sb, c)
    out = dict(s=c, t=0.5 * (L["t_a"][ia] + L["t_b"][ib]), r=0.5 * (L["r_a"][ia] + L["r_b"][ib]), odd=0.5 * (L["r_b"][ib] - L["r_a"][ia]),
               tau=0.5 * (L["tau_a"][ia] + L["tau_b"][ib]), delta=10.0 ** (-float(e)))
    rows = json.load(open(f"{base}/member.json"))["rows"]
    out["rows"] = {int(r["s"]): r for r in rows}
    return out


def valid_end(t, odd, r, odd_max, t_from):
    """The first time after t_from at which the pair's |odd| exceeds odd_max (the end of the readable stall); inf if never."""
    bad = np.where((t >= t_from) & (np.abs(odd) > odd_max))[0]
    return float(t[bad[0]]) if len(bad) else float("inf")


def at(t, x, t0):
    """x at the slice nearest to t0 (the slices are h/sqrt2 apart)."""
    k = int(np.argmin(np.abs(t - t0)))
    return float(x[k]), float(t[k])


def ext_eval(t, tau, r, odd, ext=None, odd_max=None, speed=None):
    """EXT: the residual r_th(t1) - [r_th(t0) + speed (tau(t1) - tau(t0))] of the pair's mean (r and tau interpolated linearly in t), and the end of the readable stall."""
    ext = dict(CRIT["ext"] if ext is None else ext)
    odd_max = CRIT["odd_max"] if odd_max is None else odd_max
    sp = ext["speed"] * (0.8 if mut("speed_off") else 1.0) if speed is None else speed
    tauu = tau * SQ2 if mut("tau_unit") else tau
    r0, r1 = float(np.interp(ext["t0"], t, r)), float(np.interp(ext["t1"], t, r))
    d_tau = float(np.interp(ext["t1"], t, tauu) - np.interp(ext["t0"], t, tauu))
    pred = r0 + sp * d_tau
    return dict(r0=r0, r1=r1, dtau=d_tau, pred=float(pred), resid=float(r1 - pred), mean_speed=float((r1 - r0) / d_tau), t_end=valid_end(t, odd, r, odd_max, ext["t0"]),
                odd1=float(np.interp(ext["t1"], t, odd)))


def speeds(t, tau, r, odd, ts, odd_max=None):
    """#255's local slope dr/dtau of the pair's mean at the times ts (interpolated), nan beyond the readable stall."""
    odd_max = CRIT["odd_max"] if odd_max is None else odd_max
    rd = td.rdot_local(tau, r)
    ok = np.isfinite(rd)
    out = []
    for x in ts:
        k = int(np.argmin(np.abs(t - x)))
        out.append(float(np.interp(x, t[ok], rd[ok])) if ok.sum() > 2 and abs(odd[k]) <= odd_max else float("nan"))
    return out


def planted_series():
    """PLANT-SERIES: a synthetic pair with a known drift (speed 1.26e-3 (1 + x) per tau, tau = 0.96 t + const), residual dev at t = 30 against the extrapolation, and an
    unstable mode odd = 3e-4 exp(1.15 (t - t_end)) (known end of the readable stall; the mean carries none of it), through ext_eval."""
    P = CRIT["series"]
    h = 0.005
    t = np.arange(18.5, 44.0, h / SQ2)
    tau = P["tau20"] + 0.96 * (t - 20.0)
    x = P["dev"] / (P["speed"] * (0.96 * 10.0))
    r = P["r20"] + P["speed"] * (1.0 + x) * (tau - P["tau20"])
    odd = 3e-4 * np.exp(1.15 * (t - P["t_end"]))
    ev = ext_eval(t, tau, r, odd)
    return dict(resid=ev["resid"], want=P["dev"], t_end=ev["t_end"], want_t_end=P["t_end"])


def chk_series():
    P = CRIT["series"]
    ps = planted_series()
    check("PLANT-SERIES", "a synthetic pair with a known drift (residual 3e-4 at t = 30) and a known unstable-mode end (t = 36) through the extrapolation estimator",
          abs(ps["resid"] - ps["want"]) <= P["bar"] and abs(ps["t_end"] - ps["want_t_end"]) <= P["bar_t"],
          f"residual {fmt(ps['resid'])} against {fmt(ps['want'])}, end of the stall {ps['t_end']:.3f} against {ps['want_t_end']}")


def load_run(raw, h):
    """The stored runs of one h: base meta, the pair's tunes and readings per arm and per planted shift, the repro and planted json."""
    root = os.path.join(raw, "runs", f"h{h:g}")
    D = dict(h=h, root=root)
    D["meta"] = json.load(open(f"{root}/c0/base.json"))
    D["repro"] = json.load(open(f"{root}/c0/repro.json"))
    for arm in ARMS:
        D[("tune", arm, "c0")] = json.load(open(f"{root}/c0/tune_{arm}/tune.json"))
        D[("pts", arm)] = [json.loads(ln) for ln in open(f"{root}/c0/tune_{arm}/points.jsonl")]
        D[("loc", arm)] = dict(np.load(f"{root}/c0/read_{arm}/locus.npz"))
        D[("mem", arm)] = json.load(open(f"{root}/c0/read_{arm}/member.json"))
        for tag in ("cp", "cm"):
            D[("tune", arm, tag)] = json.load(open(f"{root}/{tag}/tune_{arm}/tune.json"))
    D["exact"] = json.load(open(f"{root}/planted/resolve_exact.json"))
    D["move"] = {arm: json.load(open(f"{root}/planted/move_{arm}.json")) for arm in ARMS}
    D["ref"] = ref_pair(h, 12)
    D["ref11"] = ref_pair(h, 11)
    return D


def analyze_h(D):
    h, meta = D["h"], D["meta"]
    P = CRIT
    s1, t_c = meta["s1"], (meta["i1"] + meta["j1"]) * h / SQ2
    tag = f"h = {h:g}"
    rp = D["repro"]
    check(f"REP[{h:g}]", f"{tag}: a member's own rays as restart data reproduce the base continuation bit for bit (window {meta['nw']} x {meta['nw']}), both members",
          max(rp["rep_a"], rp["rep_b"]) <= P["bar_rep"], f"max |dG| = {fmt(rp['rep_a'])}, {fmt(rp['rep_b'])}")
    check(f"REPb[{h:g}]", f"{tag}: the grid arm's data(A = -/+ delta) as restart data against the members' continuation over the window",
          max(rp["repb_grid_a"], rp["repb_grid_b"]) <= P["bar_repb"], f"max |dG| = {fmt(rp['repb_grid_a'])}, {fmt(rp['repb_grid_b'])}; ray data differ by {fmt(rp['raydiff_grid_a'])}")
    print(f"    (reported) the resolve arm's r on the window rays differs from the members' by {fmt(rp['rdiff_resolve_a'])}, {fmt(rp['rdiff_resolve_b'])} (the re-solve's change of the data)")
    check(f"PLANT-EXACT[{h:g}]", f"{tag}: r re-solved from the ray constraint, on exact static data in another gauge (f != 0), against the exact r", max(D["exact"]["err_plus"], D["exact"]["err_minus"]) <= P["bar_exact"],
          f"max |dr| = {fmt(D['exact']['err_plus'])}, {fmt(D['exact']['err_minus'])}, max |f| {D['exact']['f_range']:.3f}")
    mv = P["move"]
    for arm in ARMS:
        m = D["move"][arm]
        sc = (h / mv["h0"]) ** 2
        okm = all(m[f"{k}_err"] <= mv["bars"][k] * sc for k in ("l", "r", "tau", "f"))
        check(f"PLANT-MOVE[{h:g},{arm}]", f"{tag}, {arm} arm: a static throat moving at v = {m['v']:.3f} restarted at t = {m['t1']:g}: l = v t, r_th = 1, tau, f = 0 at the scheme's truncation error",
              okm, f"|dl| {fmt(m['l_err'])}, |dr| {fmt(m['r_err'])}, |dtau| {fmt(m['tau_err'])}, |df| {fmt(m['f_err'])}; bars x {sc:.3f}")
    for arm in ARMS:
        a0 = D[("tune", arm, "c0")]["A_star"]
        sh = []
        for tg, sg in (("cp", 1.0), ("cm", -1.0)):
            c = sg * P["c_shift"]
            sh.append(abs((D[("tune", arm, tg)]["A_star"] - a0) + c) / abs(c))
        check(f"PLANT-SHIFT[{h:g},{arm}]", f"{tag}, {arm} arm: a planted shift of the base pair's parameter by -/+ {P['c_shift']:g} moves the bisected A* by the opposite shift",
              max(sh) <= P["bar_shift"], f"relative error {fmt(sh[0], '{:.2e}')}, {fmt(sh[1], '{:.2e}')}; A*(0) = {a0:.4e}")
    ref = D["ref11"] if mut("ref_off") else D["ref"]
    for arm in ARMS:
        tj = D[("tune", arm, "c0")]
        pts = D[("pts", arm)]
        w = tj["width"]
        check(f"TUNE1[{h:g},{arm}]", f"{tag}, {arm} arm: A bisected on the fate to hi - lo <= {P['bar_width']:g} with fate(lo) = collapse and fate(hi) = expansion",
              (w <= P["bar_width"]) and tj["stopped"] is None, f"hi - lo = {fmt(w)} in {tj['runs']} fate runs; A* = {tj['A_star']:.6e}")
        a_star = tj["A_star"]
        col = [(a_star - p["A"], p["T"] * (SQ2 if mut("t_unit") else 1.0)) for p in pts if p["fate"] == -1 and p["T"] is not None and P["T_range"][0] <= a_star - p["A"] <= P["T_range"][1]]
        if len(col) >= 5:
            xx = np.array([math.log10(1.0 / d) for d, _ in col])
            yy = np.array([T for _, T in col])
            slope = float(np.polyfit(xx, yy, 1)[0])
        else:
            slope = float("nan")
        check(f"TUNE2[{h:g},{arm}]", f"{tag}, {arm} arm: the collapse lifetime grows by {P['T_band'][0]} to {P['T_band'][1]} per decade of 1/|A - A*| (the mode's ln10/1.15 = 2.0) over {P['T_range'][0]:g} .. {P['T_range'][1]:g}",
              np.isfinite(slope) and P["T_band"][0] <= slope <= P["T_band"][1], f"slope {slope:.3f} per decade over {len(col)} runs")
        Tlast = [p["T"] for p in pts[-P["n_floor"]:] if p["T"] is not None]
        med = float(np.median(Tlast)) if Tlast else float("nan")
        check(f"TUNE3[{h:g},{arm}]", f"{tag}, {arm} arm: the lifetimes of the last {P['n_floor']} fate runs (at the rounding floor) have median >= {P['T_floor']:g} (the original pair's floor is t = 22)",
              np.isfinite(med) and med >= P["T_floor"], f"median {med:.2f}, range {min(Tlast):.1f} .. {max(Tlast):.1f}")
    for arm in ARMS:
        z = D[("loc", arm)]
        t, tau, r, odd = z["t"], z["tau"], z["r"], z["odd"]
        s_abs = z["s"] + s1
        # R20: against #267's e12 pair at the same slices
        com = np.intersect1d(s_abs, ref["s"])
        ia, ib = np.searchsorted(s_abs, com), np.searchsorted(ref["s"], com)
        tt = t[ia]
        win = (tt >= t_c + P["r20_t"][0]) & (tt <= P["r20_t"][1])
        rf = ref["r"][ib]
        dr = r[ia] - rf
        mx = float(np.abs(dr[win]).max()) if win.any() else float("nan")
        kmax = int(np.argmax(np.abs(dr[win]))) if win.any() else 0
        det = f"max |dr| = {fmt(mx)} at t = {tt[win][kmax]:.2f}; at t = {tt[win][0]:.2f}: {fmt(dr[win][0])}" if win.any() else "no slice in the window"
        check(f"R20[{h:g},{arm}]", f"{tag}, {arm} arm: the restarted pair's r_th(t) equals #267's e12 pair's from t_c + 0.5 = {t_c + 0.5:.2f} to 20 to {P['bar_r20']:g}",
              np.isfinite(mx) and mx <= P["bar_r20"], det)
        # R20c: the reference carries its own offset of the unstable mode, eps Q_r(t) with Q_r = odd/delta of the e11 pair: the difference after the one-parameter fit of eps
        r11 = D["ref11"]
        c3 = np.intersect1d(com, r11["s"])
        if len(c3):
            Qr = r11["odd"][np.searchsorted(r11["s"], c3)] / r11["delta"]
            dd = r[np.searchsorted(s_abs, c3)] - ref["r"][np.searchsorted(ref["s"], c3)]
            t3 = t[np.searchsorted(s_abs, c3)]
            w3 = (t3 >= t_c + P["r20_t"][0]) & (t3 <= P["r20_t"][1])
            eps_fit = float((dd[w3] @ Qr[w3]) / (Qr[w3] @ Qr[w3])) if w3.any() else float("nan")
            res3 = float(np.abs(dd[w3] - eps_fit * Qr[w3]).max()) if w3.any() else float("nan")
            check(f"R20c[{h:g},{arm}]", f"{tag}, {arm} arm: the same after removing the reference's own offset eps Q_r(t) (one fitted number, Q_r = odd/delta of the e11 pair) to {P['bar_r20']:g}",
                  res3 <= P["bar_r20"], f"max |dr - eps Q_r| = {fmt(res3)}, fitted eps = {eps_fit:.3e}")
            vals = []
            for tq in (19.5, 20.0, 20.5, 21.0):
                k = int(np.argmin(np.abs(t3 - tq)))
                vals.append(dd[k] / Qr[k])
            print(f"    (reported) {arm}: (r - r_e12)/Q_r at t = 19.5, 20, 20.5, 21: " + ", ".join(f"{v:.2e}" for v in vals))
        # G1: gamma_1 against #267's rows, on the slices where both readings use all five radii
        rows = D[("mem", arm)]["rows"]
        dg = []
        for rw in rows:
            q = ref["rows"].get(rw["s"] + s1)
            if q is None or rw["t"] > P["g1_t"] or len(rw.get("rr_m", [])) != 5 or len(q.get("rr_m", [])) != 5:
                continue
            dg.append(rw["g1_m"] - q["g1_m"])
        mg = float(np.max(np.abs(dg))) if dg else float("nan")
        check(f"G1[{h:g},{arm}]", f"{tag}, {arm} arm: gamma_1 of the restarted pair's mean profile equals #267's e12 rows to {P['bar_g1']:g} (slices up to t = {P['g1_t']:g} where both use five radii)",
              len(dg) >= 2 and mg <= P["bar_g1"], f"max |dgamma_1| = {fmt(mg)} over {len(dg)} slices")
        ev = ext_eval(t, tau, r, odd)
        check(f"EXT[{h:g},{arm}]", f"{tag}, {arm} arm: r_th(30) against r_th(20) + {P['ext']['speed']:g} (tau - tau_20) within {P['ext']['bar']:g} (or the change of speed reported, below)",
              abs(ev["resid"]) <= P["ext"]["bar"] and ev["t_end"] > P["ext"]["t1"], f"r_th(20) = {ev['r0']:.7f}, r_th(30) = {ev['r1']:.7f}, tau_30 - tau_20 = {ev['dtau']:.4f}, residual {ev['resid']:+.3e}; mean speed {ev['mean_speed']:.4e}; |odd(30)| = {fmt(abs(ev['odd1']))}; the readable stall ends at t = {ev['t_end']:.2f}")
        ts = (18.0, 20.0, 22.0, 24.0, 26.0, 28.0, 30.0, 32.0, 34.0, 36.0)
        sp = speeds(t, tau, r, odd, ts)
        print(f"    (reported) {arm}: dr_th/dtau at t = " + ", ".join(f"{x:g}: {v:+.3e}" for x, v in zip(ts, sp)))
        try:
            fz = td.fit_rdot(t, tau, r, odd, win=(24.0, ev["t_end"] - 1.0), odd_max=P["odd_max"])
            print(f"    (reported) {arm}: dr/dtau = a + c exp(-kappa (tau - tau_0)) on t = 24 .. {ev['t_end'] - 1.0:.1f}: a = {fz['inf']:+.4e} +- {fz['se_inf']:.1e}, c = {fz['c']:+.3e}, kappa = {fz['kappa']:.3f} +- {fz['se_kappa']:.3f} (rms {fz['rms']:.1e}, n = {fz['n']})")
        except Exception as ex:
            print(f"    (reported) {arm}: speed fit failed: {ex!r}")
        gts = (24.0, 28.0, 32.0, 36.0, 40.0)
        gv = []
        for x in gts:
            cand = [rw for rw in rows if abs(rw["t"] - x) < 0.02 and np.isfinite(rw["g1_m"])]
            gv.append(f"{x:g}: {cand[0]['g1_m']:.6f}" if cand else f"{x:g}: nan")
        print(f"    (reported) {arm}: gamma_1 at t = " + ", ".join(gv) + f"; r_th at 40 = {at(t, r, 40.0)[0]:.6f}; |odd| at 40 = {fmt(abs(at(t, odd, 40.0)[0]))}")
    ra, rg = D[("loc", "resolve")], D[("loc", "grid")]
    print(f"    (reported) {tag}: resolve minus grid, r_th at t = 20, 25, 30, 35: " + ", ".join(f"{at(ra['t'], ra['r'], x)[0] - at(rg['t'], rg['r'], x)[0]:+.2e}" for x in (20.0, 25.0, 30.0, 35.0)))


def canon(cid):
    """R20[0.02,resolve] -> R20:resolve; REP[0.02] -> REP; HDIFF[grid] -> HDIFF:grid."""
    if "[" not in cid:
        return cid
    name, rest = cid.split("[", 1)
    parts = [x for x in rest.rstrip("]").split(",") if x not in {f"{h:g}" for h in (0.02, 0.01, 0.005)}]
    return name + ("".join(":" + x for x in parts))


def analyze_cmd(raw, hs=H_REC, baseline=None, emit=None):
    t0 = time.time()
    chk_series()
    Ds = {}
    for h in hs:
        Ds[h] = load_run(raw, h)
        print(f"\n== h = {h:g}: base pair 10^-{Ds[h]['meta']['e']:g}, corner ({Ds[h]['meta']['i1']}, {Ds[h]['meta']['j1']}) at t_c = {(Ds[h]['meta']['i1'] + Ds[h]['meta']['j1']) * h / SQ2:.3f}")
        analyze_h(Ds[h])
    if len(hs) == 2:
        for arm in ARMS:
            v = []
            for i_h, h in enumerate(hs):
                z = Ds[h][("loc", arm)]
                v.append(float(np.interp(CRIT["ext"]["t1"], z["t"], z["r"])) * (1.0 + 2e-4 if (mut("hdiff_scale") and i_h == 0) else 1.0))
            check(f"HDIFF[{arm}]", f"{arm} arm: r_th(30) at h = {hs[0]:g} and {hs[1]:g} agree within {CRIT['bar_hdiff']:g}", abs(v[0] - v[1]) <= CRIT["bar_hdiff"], f"{v[0]:.7f}, {v[1]:.7f}: difference {v[0] - v[1]:+.2e}")
    fail = sorted({canon(c) for c, ok, ph in results if ok is False and not ph})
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


def re_id(cid):
    return cid.split("[")[0]


# --------------------------------------------------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------------------------------------------------
def main():
    if os.name == "nt":                                    # #399: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--h", type=float)
    ap.add_argument("--e", type=float, default=10.0)
    ap.add_argument("--t1", type=float, default=17.0)
    ap.add_argument("--c", type=float, default=0.0)
    ap.add_argument("--t_cap", type=float, default=52.0)
    ap.add_argument("--out")
    ap.add_argument("--base")
    ap.add_argument("--tune")
    ap.add_argument("--rays", default="resolve")
    ap.add_argument("--dp", type=float, default=1.0)
    ap.add_argument("--tol", type=float, default=1e-23)
    ap.add_argument("--raw")
    ap.add_argument("--hs", default="0.01,0.005")
    ap.add_argument("--baseline")
    ap.add_argument("--emit")
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    MUT = a.mutate
    if a.cmd == "base":
        base_cmd(a.h, a.e, a.t1, a.out, c=a.c, t_cap=a.t_cap)
    elif a.cmd == "tune":
        tune_cmd(a.base, a.out, rays=a.rays, tol=a.tol)
    elif a.cmd == "read":
        read_cmd(a.base, a.tune, a.out, dp_k=a.dp, rays=a.rays, t_cap=a.t_cap)
    elif a.cmd == "analyze":
        raise SystemExit(analyze_cmd(a.raw, tuple(float(x) for x in a.hs.split(",")), baseline=a.baseline, emit=a.emit))
    elif a.cmd == "repro":
        repro_cmd(a.base, a.out)
    elif a.cmd == "resolve_exact":
        resolve_exact_cmd(a.h, a.out)
    elif a.cmd == "move":
        for arm in ("grid", "resolve"):
            move_cmd(a.h, a.out, arm=arm)
    else:
        raise SystemExit(f"unknown command {a.cmd}")


if __name__ == "__main__":
    main()
