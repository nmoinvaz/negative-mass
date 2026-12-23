#!/usr/bin/env python3
"""The c = -1.5 floor of the black-universe evolution (#239). Design and results: evolve_floor.md. Imports evolve.py (unchanged) and adds a kernel with the
static defect of the scheme (the one-step error on the exact member) applied with a weight lambda in a region of the (t, l) plane, data noise, an 80-bit kernel,
and the estimators of the mode content and of what A cannot tune (rho).

    evolve_floor.py check [--only=C1,...] [--mutate=NAME]    the checks C1 to C9; mutations xedge, defect_sign, lam_off, yhat_scale, noise_dead, ld_as_double, reorder_big
    evolve_floor.py est --h=H [--lam=L] [--region=NAME] [--comp=r|f|p|rf..] [--eps=E] [--yext=Y] [--tfit=T --l0=A --l1=B] [--ld=1] [--out=FILE]
                                                              A_inf and rho(t) of one variant (T2, T3, T8, T10, T12, T14, T15; --ld=1 is T5)
    evolve_floor.py noise --h=H --eps=E1,E2,... [--out=FILE]  T4: noise on the data at the clean A_inf, and the log-log slope
    evolve_floor.py series --h=H --variant=bal|std|reorder --out=DIR      T1, T6: the series of #217 about A* (bal: A* = 0 exactly, no bisection)
    evolve_floor.py depart --h=H --eps=E                      T7: the balanced member, A = 0, noise E: departure time
    evolve_floor.py quad --h=H                                T9: the quadratic part in A about A_inf
    evolve_floor.py even --h=H --lam=1 --a=A1,A2 [--yext=Y]   T11: even part S(a), K2 = S / a^2 of the balanced scheme
    evolve_floor.py k2t --h=H                                 T13: K2(t) and its fits
    evolve_floor.py graze                                     T16: the path at the stored A* grazes -Y0; crossing times against the series
    evolve_floor.py defect                                    T17: size and place of the static defect
    evolve_floor.py post --raw=DIR                            every table and the rules of the design, from the stored runs; exit 1 if a rule is not met

Units and conventions as evolve.py. Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import json
import math
import os
import sys
import time

import numba as nb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import dn                      # noqa: E402
import evolve as ev            # noqa: E402
import evolve_potential as ep  # noqa: E402

SQ2 = math.sqrt(2.0)
FMUT = None
FMUTATIONS = {      # name: the checks that must fire
    "xedge": ["C1"], "defect_sign": ["C2", "C4", "C8"], "lam_off": ["C2", "C4"], "yhat_scale": ["C4", "C5", "C6"],
    "noise_dead": ["C7"], "ld_as_double": ["C8"], "reorder_big": ["C9"],
}
C, RC, XRUN = -1.5, 1.0, 22.0
# the stored jobs of #217 (negative-mass-raw I217-mac/runs): FLOOR_STORED, else the raw repository beside the checkout, else the copy on the machine of record
STORED = next((p for p in (os.environ.get("FLOOR_STORED"), os.path.join(HERE, "..", "..", "..", "negative-mass-raw", "I217-mac", "runs"),
                           os.path.expanduser("~/raw239/r/I217-mac/runs")) if p and os.path.isdir(p)), "I217-mac/runs")
CACHE = os.environ.get("FLOOR_CACHE", os.path.join(__import__("tempfile").gettempdir(), "evolve_floor_cache"))      # extracted families, rebuilt when absent
Y0 = 2e-5
TEND = 26.0


def fmut(n):
    return FMUT == n


# --------------------------------------------------------------------------------------------------------------------
# kernel with the static defect: evolve.row_step plus lam * D[m] added to the cell's result after the corrector steps
# --------------------------------------------------------------------------------------------------------------------
@nb.njit(cache=True)
def row_step_D(old, new, dead_old, dead_new, h, par, eps, rcut, fcut, D, jrow, N, lam, reg, reorder, hfac):
    """evolve.row_step (steps hp = hm = h) with + lam D[:, i - jrow + N] on the result of cell (i, jrow) when its centre (t, l) is inside the box
    reg = [tmin, tmax, lmin, lmax]; reorder = 1 associates the sum as E + (W - S) + hh g; hfac scales h*h (a mutation)."""
    nf, n1 = old.shape
    hh = h * h * hfac
    ncorr = int(par[4])
    c = np.empty(nf)
    up = np.empty(nf)
    um = np.empty(nf)
    nh = np.empty(nf)
    g = np.empty(nf)
    for i in range(n1 - 1):
        if dead_old[i] or dead_old[i + 1] or dead_new[i]:
            dead_new[i + 1] = 1
            for q in range(nf):
                new[q, i + 1] = old[q, i + 1]
            continue
        for q in range(nf):
            S = old[q, i]
            E = old[q, i + 1]
            W = new[q, i]
            c[q] = 0.5 * (E + W)
            up[q] = (E - S) / h
            um[q] = (W - S) / h
        ev._F(c, up, um, par, eps, g)
        for q in range(nf):
            if reorder:
                nh[q] = old[q, i + 1] + (new[q, i] - old[q, i]) + hh * g[q]
            else:
                nh[q] = old[q, i + 1] + new[q, i] - old[q, i] + hh * g[q]
        for _ in range(ncorr):
            for q in range(nf):
                S = old[q, i]
                E = old[q, i + 1]
                W = new[q, i]
                c[q] = 0.25 * (S + E + W + nh[q])
                up[q] = (E + nh[q] - S - W) / (2 * h)
                um[q] = (W + nh[q] - S - E) / (2 * h)
            ev._F(c, up, um, par, eps, g)
            for q in range(nf):
                if reorder:
                    nh[q] = old[q, i + 1] + (new[q, i] - old[q, i]) + hh * g[q]
                else:
                    nh[q] = old[q, i + 1] + new[q, i] - old[q, i] + hh * g[q]
        if lam != 0.0:
            tc = (i + jrow + 1.0) * h / 1.4142135623730951
            lc = (i - jrow) * h / 1.4142135623730951
            if tc >= reg[0] and tc < reg[1] and lc >= reg[2] and lc < reg[3]:
                m = i - jrow + N
                for q in range(nf):
                    nh[q] = nh[q] + lam * D[q, m]
        bad = False
        for q in range(nf):
            if not (nh[q] == nh[q]) or abs(nh[q]) > 1e300:
                bad = True
        if excise_flag(bad, nh, rcut, fcut):
            dead_new[i + 1] = 1
            for q in range(nf):
                new[q, i + 1] = old[q, i + 1]
        else:
            dead_new[i + 1] = 0
            for q in range(nf):
                new[q, i + 1] = nh[q]


@nb.njit(cache=True)
def excise_flag(bad, nh, rcut, fcut):
    return bad or nh[0] < rcut or math.exp(-nh[1]) > fcut


def static_nodes(d):
    """G*[:, m + N], m = -N ... N: the member's nodes of the data arrays (Sp for m >= 0, Sm for m <= 0)."""
    N = d.N
    G = np.empty((d.nf, 2 * N + 1))
    G[:, N:] = d.Sp
    G[:, :N + 1] = d.Sm[:, ::-1]
    return G


def defect(d, par):
    """D[:, m + N] = G*(m) - scheme(G*(m), G*(m+1), G*(m-1)), the one-step error of the scheme on the static data, m = -N+1 ... N-1 (0 at the ends)."""
    N, h = d.N, d.h
    Gs = static_nodes(d)
    S, E, W = Gs[:, 1:-1], Gs[:, 2:], Gs[:, :-2]
    h2 = h * h
    ncorr = int(par[4])
    c = 0.5 * (E + W)
    up, um = (E - S) / h, (W - S) / h
    out = E + W - S + h2 * ev.F_np(c, up, um, par, d.eps)
    for _ in range(ncorr):
        c = 0.25 * (S + E + W + out)
        up = (E + out - S - W) / (2 * h)
        um = (W + out - S - E) / (2 * h)
        out = E + W - S + h2 * ev.F_np(c, up, um, par, d.eps)
    D = np.zeros_like(Gs)
    D[:, 1:-1] = S - out
    return -D if fmut("defect_sign") else D


def apply_noise(d, eps, seed=239):
    if eps == 0.0:
        return d
    if fmut("noise_dead"):
        return d
    rng = np.random.default_rng(seed)
    xp = rng.standard_normal(d.Sp.shape)
    xm = rng.standard_normal(d.Sm.shape)
    d.Sp = d.Sp * (1.0 + eps * xp)
    d.Sm = d.Sm * (1.0 + eps * xm)
    d.Sm[:, 0] = d.Sp[:, 0]
    return d


REGIONS = {
    "all": (-1e9, 1e9, -1e9, 1e9),
    "t<3": (-1e9, 3.0, -1e9, 1e9), "3<=t<9": (3.0, 9.0, -1e9, 1e9), "t>=9": (9.0, 1e9, -1e9, 1e9),
    "l<-3": (-1e9, 1e9, -1e9, -3.0), "|l|<=3": (-1e9, 1e9, -3.0, 3.0), "l>3": (-1e9, 1e9, 3.0, 1e9),
    "t<0.3": (-1e9, 0.3, -1e9, 1e9), "0.3<=t<1": (0.3, 1.0, -1e9, 1e9), "1<=t<3": (1.0, 3.0, -1e9, 1e9),
    "|l|<=3&t>=3": (3.0, 1e9, -3.0, 3.0),
}


# --------------------------------------------------------------------------------------------------------------------
# the context of one resolution: extraction (cached), static reference, parameters
# --------------------------------------------------------------------------------------------------------------------
class Ctx:
    def __init__(self, h, X=XRUN, yext=None):
        self.h, self.X = h, X
        self.mem = ep.Member(C)
        self.N = int(round(X / h))
        os.makedirs(CACHE, exist_ok=True)
        self.yext = ev.CRIT["Y_ext"] if yext is None else yext
        f = os.path.join(CACHE, f"ext_h{h:g}.npz" if yext is None else f"ext_h{h:g}_y{yext:g}.npz")
        if os.path.exists(f):
            z = np.load(f)
            self.dR, self.dL, self.ts = z["dR"], z["dL"], float(z["ts"]) if "ts" in z else float("nan")
        else:
            self.dR, self.dL, info = ev.extract_mode(self.mem, RC, h, 50.0 + 25.0, self.yext, ev.CRIT["tmin_extract"])
            self.ts = info["t_s"]
            np.savez(f, dR=self.dR, dL=self.dL, ts=self.ts)
        self.par = ev.params(self.mem)
        self.st = ev.Static(self.mem, RC, self.N, h)
        s = json.load(open(os.path.join(STORED, f"c-1.5_h{h:g}", "summary.json")))
        self.A_r = 0.5 * (s["lo"] + s["hi"])
        self.dmember = ev.member_rays(self.mem, RC, self.N, h)
        self.D = defect(self.dmember, self.par)

    def data(self, A, eps=0.0):
        d = ev.mode_rays(self.mem, RC, self.N, self.h, A, self.dR, self.dL)
        return apply_noise(d, eps)


def sweep(ctx, d, lam=0.0, region="all", reorder=False, y0=Y0, stop=False, tend=TEND, snaps=(), D=None, hfac=1.0, comp=(1.0, 1.0, 1.0)):
    """Row sweep of the (possibly balanced) kernel. Returns dict(t, Y: the diagonal Y per row, dep: first |Y| >= y0 (T, sign), snaps: {t: (l, Y(l))})."""
    N, h = d.N, d.h
    lam = 0.0 if fmut("lam_off") else lam
    if fmut("reorder_big") and reorder:
        hfac = 1.0 + 1e-8
    Dm = (ctx.D if D is None else D) * np.array(comp, float)[:, None]
    reg = np.array(REGIONS[region] if isinstance(region, str) else region, float)
    st = ctx.st
    old = np.ascontiguousarray(d.Sp.copy())
    new = np.empty_like(old)
    dold = np.zeros(N + 1, np.uint8)
    dnew = np.zeros(N + 1, np.uint8)
    ts = np.full(N, np.nan)
    Yd = np.full(N, np.nan)
    dep = None
    pending = sorted(snaps)
    out = {}
    rows = 0
    for j in range(N):
        new[:, 0] = d.Sm[:, j + 1]
        dnew[0] = 0
        row_step_D(old, new, dold, dnew, h, ctx.par, d.eps, 0.05, 25.0, Dm, j, N, lam, reg, 1 if reorder else 0, hfac)
        cc, up, um = ev.cell_arrays(old, new, h)
        alive = ~(dold[:-1].astype(bool) | dold[1:].astype(bool) | dnew[:-1].astype(bool) | dnew[1:].astype(bool))
        rows = j + 1
        tj = (2 * j + 1.0) * h / SQ2
        if alive[j]:
            k = N
            Y = (cc[0, j] - st.R[k]) - st.Q[k] * (cc[2, j] - st.P[k])
            ts[j], Yd[j] = tj, Y
            if dep is None and abs(Y) >= y0:
                dep = dict(T=tj, sign=1 if Y > 0 else -1, Y=float(Y))
        while pending and tj >= pending[0]:
            tt = pending.pop(0)
            ii = np.arange(N)
            ks = ii - j + N
            Yr = (cc[0] - st.R[ks]) - st.Q[ks] * (cc[2] - st.P[ks])
            Yr = np.where(alive, Yr, np.nan)
            out[tt] = ((ii - j) * h / SQ2, Yr)
        if stop and dep is not None:
            break
        if tend is not None and tj > tend and not pending:
            break
        old, new = new, old
        dold, dnew = dnew, dold
    return dict(t=ts[:rows], Y=Yd[:rows], dep=dep, snaps=out, rows=rows)


def at(res, t):
    k = int(np.nanargmin(np.abs(res["t"] - t)))
    return float(res["Y"][k])


# --------------------------------------------------------------------------------------------------------------------
# the estimators
# --------------------------------------------------------------------------------------------------------------------
ALPHA_TOL = 2e-11
LSEL = (4.0, 12.0)
TFIT = 12.0


def estimate(ctx, A_r, lam=0.0, region="all", eps=0.0, reorder=False, d_step=1e-9, tend=TEND, comp=(1.0, 1.0, 1.0)):
    """response yhat, mode content alpha_hat at A_r, A_inf = A_r - alpha_hat refined once, rho(t) = Y_diag at A_inf."""
    kw = dict(lam=lam, region=region, reorder=reorder, tend=tend, snaps=(TFIT,), comp=comp)
    r0 = sweep(ctx, ctx.data(A_r, eps), **kw)
    rp = sweep(ctx, ctx.data(A_r + d_step, eps), **kw)
    rm = sweep(ctx, ctx.data(A_r - d_step, eps), **kw)
    sc = 1.1 if fmut("yhat_scale") else 1.0
    n = min(len(rp["Y"]), len(rm["Y"]))
    yh_diag = sc * (rp["Y"][:n] - rm["Y"][:n]) / (2 * d_step)
    l, Yp = rp["snaps"][TFIT]
    _, Ym = rm["snaps"][TFIT]
    yh_l = sc * (Yp - Ym) / (2 * d_step)
    sel = (l >= LSEL[0]) & (l <= LSEL[1]) & np.isfinite(yh_l)

    def alpha(res):
        return float(yh_l[sel] @ res["snaps"][TFIT][1][sel] / (yh_l[sel] @ yh_l[sel]))
    a1 = alpha(r0)
    A1 = A_r - a1
    r1 = sweep(ctx, ctx.data(A1, eps), **kw)
    a2 = alpha(r1)
    nit = 1
    while abs(a2) > ALPHA_TOL and nit < 6:          # amendment A3: refine until the mode content left is below 2e-11 (a thousandth of the floor)
        A1 = A1 - a2
        r1 = sweep(ctx, ctx.data(A1, eps), **kw)
        a2 = alpha(r1)
        nit += 1
    return dict(A_r=A_r, alpha1=a1, A_inf=A1, alpha2=a2, nit=nit, rho=r1, yh_diag=yh_diag, t=r1["t"], r0=r0, rp=rp, rm=rm, yh_l=yh_l, l=l, sel=sel)


def rate(res, t1, t2):
    a, b = at(res, t1), at(res, t2)
    return math.log(abs(b) / abs(a)) / (t2 - t1) if a * b > 0 else float("nan")


def tres(res, y0=Y0):
    Y = res["Y"]
    k = np.where(np.abs(np.nan_to_num(Y)) >= y0)[0]
    return float(res["t"][k[0]]) if len(k) else None


def model_T(rho, yh, t, dA, y0=Y0):
    """first t at which |rho + dA yh| >= y0 on the common rows (the linear path model of the floor)"""
    n = min(len(rho), len(yh), len(t))
    path = rho[:n] + dA * yh[:n]
    k = np.where(np.abs(np.nan_to_num(path)) >= y0)[0]
    return (float(t[k[0]]), 1 if path[k[0]] > 0 else -1) if len(k) else (None, 0)


# --------------------------------------------------------------------------------------------------------------------
# 80-bit (or double) numpy anti-diagonal kernel
# --------------------------------------------------------------------------------------------------------------------
def pot_ld(phi, c, K, dt):
    s2c = dt(SQ2)
    psi = phi / s2c
    s2, c2 = np.sin(2 * psi), np.cos(2 * psi)
    V = -c * (2 - c2) - K * (dt(1.5) * s2 + psi * (2 - c2))
    Vp = (-2 * c * s2 - 2 * K * (1 + c2 + psi * s2)) / s2c
    return V, Vp


def F_ld(c, up, um, par, eps, mem, dt):
    n, th, sc, pms = dt(par[0]), dt(par[1]), dt(par[2]), dt(par[3])
    emf = np.exp(-c[1])
    Vv, Vp = pot_ld(c[2], dt(mem.c), dt(mem.K), dt)
    rpm = -th * (up[0] * um[0] + dt(0.5) * emf) / c[0] + dt(par[8]) * dt(par[9]) * Vv * c[0] * emf
    spm = dt(eps[0]) * up[2] * um[2]
    g = np.empty_like(c)
    g[0] = rpm
    g[1] = (n / c[0]) * rpm + pms * spm - dt(par[11]) * Vv * emf
    kk = -sc / (dt(2) * c[0])
    g[2] = kk * (up[0] * um[2] + um[0] * up[2]) - dt(par[10]) * dt(0.5) * dt(eps[0]) * emf * Vp
    return g


def run_ld(ctx, d, lam=0.0, ld=True, balance=None):
    """Whole rectangle in dtype (np.longdouble or float64); D computed in that dtype from the data nodes; returns G (nf, N+1, N+1). No excision."""
    dt = np.longdouble if (ld and not fmut("ld_as_double")) else np.float64
    N, h, mem, par = d.N, dt(d.h), ctx.mem, ctx.par
    nf = d.nf
    G = np.zeros((nf, N + 1, N + 1), dt)
    G[:, :, 0] = d.Sp.astype(dt)
    G[:, 0, :] = d.Sm.astype(dt)
    h2 = h * h
    ncorr = int(par[4])

    def scheme(S, E, W):
        c = dt(0.5) * (E + W)
        up, um = (E - S) / h, (W - S) / h
        out = E + W - S + h2 * F_ld(c, up, um, par, d.eps, mem, dt)
        for _ in range(ncorr):
            c = dt(0.25) * (S + E + W + out)
            up = (E + out - S - W) / (dt(2) * h)
            um = (W + out - S - E) / (dt(2) * h)
            out = E + W - S + h2 * F_ld(c, up, um, par, d.eps, mem, dt)
        return out
    if lam != 0.0:
        dm = ctx.dmember
        Gs = static_nodes(dm).astype(dt)
        Dd = np.zeros_like(Gs)
        Dd[:, 1:-1] = Gs[:, 1:-1] - scheme(Gs[:, 1:-1], Gs[:, 2:], Gs[:, :-2])
        if fmut("defect_sign"):
            Dd = -Dd
    for k in range(0, 2 * N - 1):
        lo, hi = max(1, k + 2 - N), min(N, k + 1)
        if hi < lo:
            continue
        I = np.arange(lo, hi + 1)
        J = k + 2 - I
        S, E, W = G[:, I - 1, J - 1], G[:, I, J - 1], G[:, I - 1, J]
        out = scheme(S, E, W)
        if lam != 0.0:
            out = out + dt(lam) * Dd[:, (I - 1) - (J - 1) + N]
        G[:, I, J] = out
    return G


def diag_Y_from_G(ctx, G, N):
    j = np.arange(N)
    cc = [0.25 * (G[q, j, j] + G[q, j + 1, j] + G[q, j, j + 1] + G[q, j + 1, j + 1]) for q in range(3)]
    st = ctx.st
    t = (2 * j + 1.0) * ctx.h / SQ2
    Y = (cc[0].astype(np.float64) - st.R[N]) - st.Q[N] * (cc[2].astype(np.float64) - st.P[N])
    return t, Y


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []
ONLY = None


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def want(cid):
    return ONLY is None or cid in ONLY


def check_C1():
    ctx = Ctx(0.01)
    a = sweep(ctx, ctx.data(ctx.A_r))
    Xs = 12.0 if fmut("xedge") else 50.0
    c2 = Ctx(0.01, X=Xs)
    b = sweep(c2, c2.data(ctx.A_r), tend=TEND)
    n = max(len(a["Y"]), len(b["Y"]))
    pa = np.full(n, np.nan)
    pb = np.full(n, np.nan)
    pa[:len(a["Y"])] = a["Y"]
    pb[:len(b["Y"])] = b["Y"]
    m = np.concatenate([np.where(np.isnan(pa), -1e300, pa), np.where(np.isnan(pb), -1e300, pb)])
    same = bool(np.array_equal(pa, pb, equal_nan=True)) and len(a["Y"]) == len(b["Y"])
    check("C1", f"domain: Y_diag(t <= 26) at A_r, X = 22 against X = {Xs:g}, h = 0.01", same,
          f"{len(a['Y'])} and {len(b['Y'])} rows, max abs difference {np.nanmax(np.abs(pa[:min(len(a['Y']), len(b['Y']))] - pb[:min(len(a['Y']), len(b['Y']))])):.1e}")


def check_C2():
    ctx = Ctx(0.01)
    d0 = ctx.dmember
    r1 = sweep(ctx, ctx.data(0.0), lam=1.0)
    r0 = sweep(ctx, ctx.data(0.0), lam=0.0)
    m1 = float(np.nanmax(np.abs(r1["Y"] - r1["Y"][0])))
    m0 = float(np.nanmax(np.abs(r0["Y"] - r0["Y"][0])))
    check("C2", "balanced scheme (lambda = 1) on the exact member, A = 0: Y_diag stays within 1e-9 of its first value (the standard scheme: 1e-6 or more)", m1 <= 1e-9 and m0 >= 1e-6,
          f"max change of Y_diag: balanced {m1:.1e}, standard {m0:.1e}")


def check_C3():
    ctx = Ctx(0.01)
    d = ctx.data(ctx.A_r)
    a = sweep(ctx, d, lam=0.0)
    b = ev.evolve_dep(ctx.data(ctx.A_r), ctx.par, ctx.st, Y0=1e9, stop=False, record=True, tend=TEND)["rec"]
    n = min(len(a["Y"]), int(np.sum(~np.isnan(b["Y"]))))
    same = np.array_equal(a["Y"][:n], b["Y"][:n], equal_nan=True)
    check("C3", "lambda = 0 equals evolve.evolve_dep, Y_diag(t <= 26) at A_r, bit for bit", same, f"{n} rows, max abs difference {np.nanmax(np.abs(a['Y'][:n] - b['Y'][:n])):.1e}")


def check_C4():
    ctx = Ctx(0.01)
    worst, notes = 0.0, []
    ok = True
    for Ap in (3e-8, -3e-8):
        e = estimate(ctx, Ap, lam=1.0)
        rel = abs(e["alpha1"] - Ap) / abs(Ap)
        r15 = abs(at(e["rho"], 15.0))
        a15 = abs(Ap * float(e["yh_diag"][np.nanargmin(np.abs(e["t"][:len(e["yh_diag"])] - 15.0))]))
        ok &= rel <= 0.02 and r15 <= 1e-3 * a15
        notes.append(f"A = {Ap:+.0e}: alpha_hat {e['alpha1']:+.4e} ({rel:.1e} rel), rho(15) {r15:.1e} against alpha y(15) {a15:.1e}")
    check("C4", "planted truth: the balanced scheme at A = +-3e-8 has A_inf = 0: alpha_hat = A to 2 %, rho(15) <= 1e-3 of alpha y(15)", ok, "; ".join(notes))


def stored_series(h):
    return [json.loads(x) for x in open(os.path.join(STORED, f"c-1.5_h{h:g}", "points.jsonl"))]


def check_C5():
    ctx = Ctx(0.01)
    e = estimate(ctx, ctx.A_r)
    Yb, yh, tt = e["r0"]["Y"], e["yh_diag"], e["r0"]["t"]
    pts = [p for p in stored_series(0.01) if p.get("phase") == "series" and 7.5 <= p["e"] <= 11.5]
    worst, wrow = 0.0, None
    for p in pts:
        T, sg = model_T(Yb, yh, tt, p["A"] - e["A_r"])
        dT = abs(T - p["T"]) if T is not None else 9.9
        if T is not None and sg != p["fate"]:
            dT = 9.9
        if dT > worst:
            worst, wrow = dT, (p["e"], p["side"], p["T"], T)
    sel = (tt >= 10.0) & (tt <= 16.0)
    ymin = float(np.nanmin(Yb[:len(tt)][sel]))
    margin = (Y0 - abs(ymin)) / Y0
    check("C5", "H0: at the stored A* the diagonal Y(t) grazes -Y0 (margin <= 1e-4), and the path Y(A*) + (A - A*) yhat reproduces the stored T of the series points e = 7.5 ... 11.5 (both sides, h = 0.01) to 0.10",
          worst <= 0.10 and abs(margin) <= 1e-4,
          f"min Y(t in [10, 16]) = {ymin:.6e}, margin (Y0 - |min|)/Y0 = {margin:+.1e}; {len(pts)} points, max |dT| {worst:.3f} at (e, side, T stored, T model) = {wrow}; A_inf - A* = {e['A_inf'] - e['A_r']:+.3e}")


def check_C6():
    ctx = Ctx(0.01)
    e = estimate(ctx, ctx.A_r)
    Yb, yh, tt = e["r0"]["Y"], e["yh_diag"], e["r0"]["t"]
    worst, notes = 0.0, []
    for y0 in (1e-5, 4e-5):
        for s in (-1, 1):
            dA = s * 5e-9
            Tm, sm = model_T(Yb, yh, tt, dA, y0)
            r = sweep(ctx, ctx.data(e["A_r"] + dA), y0=y0, stop=True)
            Td = r["dep"]["T"] if r["dep"] else None
            dT = abs(Tm - Td) if (Tm is not None and Td is not None) else 9.9
            worst = max(worst, dT)
            notes.append(f"Y0 {y0:.0e} dA {dA:+.0e}: model {Tm:.3f}, direct {Td:.3f}")
    check("C6", "H0: the path model Y(A*) + (A - A*) yhat at departure levels 1e-5 and 4e-5, A = A* -+ 5e-9, against direct runs", worst <= 0.10, f"max |dT| {worst:.3f}; " + "; ".join(notes))


def check_C7():
    ctx = Ctx(0.01)
    e = estimate(ctx, ctx.A_r)
    y_ref = at(e["rho"], 15.0)
    r = sweep(ctx, ctx.data(e["A_inf"], 1e-7))
    ch = abs(at(r, 15.0) - y_ref) / abs(y_ref)
    check("C7", "control: noise eps = 1e-7 moves rho(15) by at least 3 %", ch >= 0.03, f"change {ch:.2e}")


def check_C8():
    ctx = Ctx(0.02, X=14.0)
    dm = ctx.dmember
    Gs = {ld: run_ld(ctx, dm, lam=0.0, ld=ld) for ld in (False, True)}
    diff = float(np.max(np.abs(Gs[True].astype(np.float64) - Gs[False])[:, 1:, 1:]))
    Gb = {ld: run_ld(ctx, dm, lam=1.0, ld=ld) for ld in (False, True)}
    static = static_nodes(dm)
    N = dm.N
    ii, jj = np.meshgrid(np.arange(N + 1), np.arange(N + 1), indexing="ij")
    ref = static[:, (ii - jj) + N]
    dev = {ld: float(np.max(np.abs(Gb[ld].astype(np.float64) - ref)[:, 1:, 1:])) for ld in (False, True)}
    check("C8", "80-bit control: the standard scheme on the member in 80-bit differs from the double numpy kernel at roundoff (1e-18 < max |dG| <= 1e-6); the balanced static data stay at the static nodes to 1e-12 in both",
          1e-18 < diff <= 1e-6 and max(dev.values()) <= 1e-12, f"max |G_80 - G_double| {diff:.1e}; balanced deviation from G*: double {dev[False]:.1e}, 80-bit {dev[True]:.1e} (h = 0.02, X = 14)")


def check_C9():
    ctx = Ctx(0.01)
    e = estimate(ctx, ctx.A_r)
    a = e["r0"]
    b = sweep(ctx, ctx.data(ctx.A_r), reorder=True)
    n = min(len(a["Y"]), len(b["Y"]), len(e["yh_diag"]))
    t = a["t"][:n]
    sel = (t >= 6.0) & (t <= 15.0)
    aeq = np.abs(a["Y"][:n] - b["Y"][:n])[sel] / np.abs(e["yh_diag"][:n][sel])
    worst = float(np.nanmax(aeq))
    check("C9", "reassociated sums (equal arithmetic) move Y_diag(t in [6, 15]) at A* by an A-equivalent |dY / yhat| of at most 1e-12 (the floor is 2e-8)", worst <= 1e-12,
          f"max A-equivalent {worst:.1e}; max |dY| over t <= 26 {float(np.nanmax(np.abs(a['Y'][:n] - b['Y'][:n]))):.1e}")


CHECKS = dict(C1=check_C1, C2=check_C2, C3=check_C3, C4=check_C4, C5=check_C5, C6=check_C6, C7=check_C7, C8=check_C8, C9=check_C9)


# --------------------------------------------------------------------------------------------------------------------
# runs
# --------------------------------------------------------------------------------------------------------------------
def jl(f, rec):
    if f:
        with open(f, "a") as fh:
            fh.write(json.dumps(rec) + "\n")


def summarize(lbl, e, extra=""):
    rho = e["rho"]
    ts = [9, 12, 15, 17, 19]
    vals = " ".join(f"rho({t}) {at(rho, t):+.3e}" for t in ts)
    print(f"{lbl}: A_r {e['A_r']:.9e}, alpha1 {e['alpha1']:+.3e}, A_inf {e['A_inf']:.9e} (A_inf - A_r {e['A_inf'] - e['A_r']:+.3e}), alpha_left {e['alpha2']:+.2e} after {e['nit']} runs; {vals}; "
          f"T_res {tres(rho)}; rate[15,17] {rate(rho, 15, 17):.3f}, [17,19] {rate(rho, 17, 19):.3f} {extra}", flush=True)


def rec_of(e, **kw):
    rho = e["rho"]
    return dict(A_r=e["A_r"], alpha1=e["alpha1"], A_inf=e["A_inf"], alpha_left=e["alpha2"], nit=e["nit"], T_res=tres(rho),
                rho={str(t): at(rho, t) for t in (6, 9, 12, 13, 14, 15, 16, 17, 18, 19)}, rate_15_17=rate(rho, 15, 17), rate_17_19=rate(rho, 17, 19), **kw)


def cmd_est(kw):
    global TFIT, LSEL
    h = float(kw["h"])
    yext = float(kw["yext"]) if "yext" in kw else None
    if "tfit" in kw:
        TFIT = float(kw["tfit"])
    if "l0" in kw:
        LSEL = (float(kw["l0"]), float(kw["l1"]))
    ctx = Ctx(h, yext=yext)
    lam = float(kw.get("lam", 0.0))
    eps = float(kw.get("eps", 0.0))
    region = kw.get("region", "all")
    if kw.get("ld") == "1":
        # 80-bit against double numpy kernels at the A_inf of the standard estimate
        e = estimate(ctx, ctx.A_r)
        N = int(math.ceil(11.5 / h))
        c2 = Ctx(h, X=N * h)
        res = {}
        for ld in (False, True):
            G = run_ld(c2, c2.data(e["A_inf"]), lam=0.0, ld=ld)
            t, Y = diag_Y_from_G(c2, G, N)
            res[ld] = dict(t=t, Y=Y)
        out = {}
        for tt in (9, 12, 15):
            yd, yl = at(res[False], tt), at(res[True], tt)
            out[tt] = (yd, yl, abs(yl - yd) / abs(yd))
            print(f"T5 h = {h:g}: t = {tt}: double numpy {yd:+.6e}, 80-bit {yl:+.6e}, relative difference {out[tt][2]:.2e}", flush=True)
        jl(kw.get("out"), dict(kind="ld", h=h, **{str(k): v for k, v in out.items()}))
        return all(v[2] <= 0.02 for v in out.values())
    comp = tuple(1.0 if ch in kw.get("comp", "rfp") else 0.0 for ch in "rfp")          # --comp=r, f, p, or a combination: the components of D that are applied
    e = estimate(ctx, ctx.A_r, lam=lam, region=region, eps=eps, comp=comp)
    summarize(f"est h={h:g} lam={lam:g} region={region} comp={kw.get('comp', 'rfp')} eps={eps:g} tfit={TFIT:g} lsel={LSEL} yext={ctx.yext:g} (t_s {ctx.ts:.3f}, max|dR| {np.abs(ctx.dR).max(axis=1).round(3).tolist()}, max|dL| {np.abs(ctx.dL).max(axis=1).round(3).tolist()})", e)
    jl(kw.get("out"), rec_of(e, kind="est", h=h, lam=lam, region=region, comp=kw.get("comp", "rfp"), eps=eps, tfit=TFIT, lsel=list(LSEL), yext=ctx.yext, t_s=ctx.ts, maxdR=np.abs(ctx.dR).max(axis=1).tolist(), maxdL=np.abs(ctx.dL).max(axis=1).tolist()))
    return True


def cmd_quad(kw):
    h = float(kw["h"])
    ctx = Ctx(h)
    e = estimate(ctx, ctx.A_r)
    summarize(f"quad h={h:g}", e)
    a = 3e-8
    rp = sweep(ctx, ctx.data(e["A_inf"] + a))
    rm = sweep(ctx, ctx.data(e["A_inf"] - a))
    n = min(len(rp["Y"]), len(rm["Y"]), len(e["rho"]["Y"]))
    for t in (12, 14, 15, 16, 17):
        k = int(np.nanargmin(np.abs(e["rho"]["t"][:n] - t)))
        Q = 0.5 * (rp["Y"][k] + rm["Y"][k]) - e["rho"]["Y"][k]
        print(f"T9 h={h:g} t={t}: rho {e['rho']['Y'][k]:+.3e}, Q {Q:+.3e}, Q/rho {Q / e['rho']['Y'][k]:+.3e}", flush=True)
        jl(kw.get("out"), dict(kind="quad", h=h, t=t, rho=float(e["rho"]["Y"][k]), Q=float(Q)))
    return True


def cmd_noise(kw):
    """T4: noise eps on the data at the clean A_inf (fixed A) and with A_inf re-estimated; change of rho at t = 12, 15, 17."""
    h = float(kw.get("h", 0.01))
    ctx = Ctx(h)
    e = estimate(ctx, ctx.A_r)
    summarize(f"noise h={h:g} clean", e)
    base = {t: at(e["rho"], t) for t in (12, 15, 17)}
    rows = []
    for eps in [float(x) for x in kw["eps"].split(",")]:
        r = sweep(ctx, ctx.data(e["A_inf"], eps))
        ch = {t: at(r, t) - base[t] for t in base}
        print(f"T4 h={h:g} eps={eps:.0e} fixed A_inf: Y(12) {at(r, 12):+.4e}, Y(15) {at(r, 15):+.4e}, change at 12, 15, 17: {ch[12]:+.2e}, {ch[15]:+.2e}, {ch[17]:+.2e}; "
              f"relative change of rho(15) {ch[15] / base[15]:+.2e}; T_res {tres(r)}", flush=True)
        rows.append(dict(kind="noise", h=h, eps=eps, ch12=ch[12], ch15=ch[15], ch17=ch[17], rel15=ch[15] / base[15], T_res=tres(r)))
        jl(kw.get("out"), rows[-1])
    e2 = [r for r in rows if r["eps"] in (1e-9, 1e-8, 1e-7)]
    if len(e2) == 3:
        xs = np.log10([r["eps"] for r in e2])
        ys = np.log10([abs(r["ch15"]) for r in e2])
        sl = float(np.polyfit(xs, ys, 1)[0])
        ext = 10 ** (np.polyval(np.polyfit(xs, ys, 1), math.log10(1.1e-16)))
        print(f"T4 h={h:g}: log-log slope of |change of Y(15)| over eps = 1e-9, 1e-8, 1e-7: {sl:.3f}; extrapolated change at eps = 1.1e-16: {ext:.2e} ({ext / abs(base[15]):.1e} of rho(15))", flush=True)
        jl(kw.get("out"), dict(kind="noise_slope", h=h, slope=sl, ext=ext, rel=ext / abs(base[15])))
        return 0.75 <= sl <= 1.25 and all(abs(r["rel15"]) <= 0.02 for r in rows if r["eps"] <= 1e-11)
    return True


def cmd_even(kw):
    """T11: the even part S(a) = [Y(c + a) + Y(c - a)]/2 - Y(c) of the diagonal Y about the centre c (c = 0 for the balanced scheme, A_inf for the standard one),
    K2 = S / a^2 at t = 12, 15, 17."""
    h = float(kw.get("h", 0.01))
    lam = float(kw.get("lam", 1.0))
    ctx = Ctx(h, yext=float(kw["yext"]) if "yext" in kw else None)
    if lam == 1.0:
        c0 = 0.0
    else:
        c0 = estimate(ctx, ctx.A_r, lam=lam)["A_inf"]
    r0 = sweep(ctx, ctx.data(c0), lam=lam)
    out = []
    for a in [float(x) for x in kw["a"].split(",")]:
        rp = sweep(ctx, ctx.data(c0 + a), lam=lam)
        rm = sweep(ctx, ctx.data(c0 - a), lam=lam)
        n = min(len(rp["Y"]), len(rm["Y"]), len(r0["Y"]))
        for t in (12, 15, 17):
            k = int(np.nanargmin(np.abs(r0["t"][:n] - t)))
            S = 0.5 * (rp["Y"][k] + rm["Y"][k]) - r0["Y"][k]
            print(f"T11 h={h:g} lam={lam:g} centre {c0:+.3e} a={a:.1e} t={t}: S {S:+.4e}, K2 = S/a^2 = {S / a ** 2:+.4e}; Y(c) {r0['Y'][k]:+.2e}", flush=True)
            jl(kw.get("out"), dict(kind="even", h=h, lam=lam, a=a, t=t, yext=ctx.yext, S=float(S), K2=float(S / a ** 2), Yc=float(r0["Y"][k])))
    return True


def cmd_k2t(kw):
    """T13: the time dependence of K2(t) = S(a, t)/a^2 of the balanced scheme (no defect) and fits: exp(r t), t^q exp(2 W t), t^q exp(r t)."""
    h = float(kw.get("h", 0.01))
    a = float(kw.get("a", 3e-7))
    ctx = Ctx(h)
    rp = sweep(ctx, ctx.data(a), lam=1.0)
    rm = sweep(ctx, ctx.data(-a), lam=1.0)
    n = min(len(rp["Y"]), len(rm["Y"]))
    t = rp["t"][:n]
    K = 0.5 * (rp["Y"][:n] + rm["Y"][:n]) / a ** 2
    sel = (t >= 9.0) & (t <= 18.0) & (K > 0)
    tt, lk = t[sel], np.log(K[sel])
    W = ev.W212[C]
    out = {}
    M = np.vstack([np.ones_like(tt), tt]).T
    co, *_ = np.linalg.lstsq(M, lk, rcond=None)
    out["exp(r t)"] = (float(np.sqrt(np.mean((lk - M @ co) ** 2))), f"r = {co[1]:.4f}")
    y = lk - 2 * W * tt
    M = np.vstack([np.ones_like(tt), np.log(tt)]).T
    co2, *_ = np.linalg.lstsq(M, y, rcond=None)
    out["t^q exp(2Wt)"] = (float(np.sqrt(np.mean((y - M @ co2) ** 2))), f"q = {co2[1]:.3f}")
    M = np.vstack([np.ones_like(tt), tt, np.log(tt)]).T
    co3, *_ = np.linalg.lstsq(M, lk, rcond=None)
    out["t^q exp(r t)"] = (float(np.sqrt(np.mean((lk - M @ co3) ** 2))), f"r = {co3[1]:.4f}, q = {co3[2]:.3f}")
    for tq in (9, 10, 11, 12, 13, 14, 15, 16, 17, 18):
        k = int(np.nanargmin(np.abs(t - tq)))
        d = (np.log(K[min(k + 70, n - 1)]) - np.log(K[max(k - 70, 0)])) / (t[min(k + 70, n - 1)] - t[max(k - 70, 0)])
        print(f"T13 h={h:g} t={tq}: K2 {K[k]:.4e}, d ln K2/dt {d:.4f}", flush=True)
    for k, v in out.items():
        print(f"T13 h={h:g} fit {k}: rms of ln K2 over t = 9 ... 18: {v[0]:.4f}  ({v[1]})", flush=True)
    jl(kw.get("out"), dict(kind="k2t", h=h, fits={k: list(v) for k, v in out.items()}))
    return True


def cmd_graze(kw):
    """T16: at each h, the diagonal Y(t) of the stored A* grazes -Y0, and the first crossings of -Y0 and +Y0 equal the saturated T of the series (e = 11.5)."""
    ok = True
    for h in [float(x) for x in kw.get("h", "0.02,0.01,0.005,0.0025").split(",")]:
        ctx = Ctx(h)
        r = sweep(ctx, ctx.data(ctx.A_r), tend=26.0)
        t, Y = r["t"], r["Y"]
        pts = {(p["e"], p["side"]): p for p in stored_series(h) if p.get("phase") == "series"}
        Tm, Tp = pts[(11.5, -1)]["T"], pts[(11.5, 1)]["T"]
        sel = (t >= 6.0) & (t <= Tm + 1.0)
        ymin = float(np.nanmin(Y[sel]))
        tmin = float(t[np.nanargmin(np.where(sel, Y, np.nan))])
        tneg = float(t[np.where(Y <= -Y0)[0][0]]) if (Y <= -Y0).any() else tmin          # a path that just misses -Y0 touches it at its minimum
        kpos = np.where((Y >= Y0) & (t > t[np.nanargmin(np.where(sel, Y, np.nan))]))[0]
        tpos = float(t[kpos[0]]) if len(kpos) else None
        print(f"T16 h = {h:g}: min Y(t) = {ymin:.6e} (margin (Y0 - |min|)/Y0 = {(Y0 - abs(ymin)) / Y0:+.1e}); first crossing of -Y0 at t = {tneg}, of +Y0 after the minimum at t = {tpos}; stored T at e = 11.5: {Tm:.4f} (side -1), {Tp:.4f} (side +1)", flush=True)
        jl(kw.get("out"), dict(kind="graze", h=h, ymin=ymin, tneg=tneg, tpos=tpos, Tm=Tm, Tp=Tp))
        ok &= tneg is not None and tpos is not None and abs(tneg - Tm) <= 0.05 and abs(tpos - Tp) <= 0.05
    return ok


def cmd_defect(kw):
    """T17: size and place of the static defect D (r, f, phi) per cell, and its order in h."""
    prev = None
    for h in (0.02, 0.01, 0.005, 0.0025):
        d = ev.member_rays(ep.Member(C), RC, int(round(20.0 / h)), h)
        D = defect(d, ev.params(ep.Member(C)))
        N = d.N
        m = np.arange(-N, N + 1)
        l = m * h / SQ2
        mx = np.abs(D[:, 1:-1]).max(axis=1)
        am = [float(l[1:-1][np.argmax(np.abs(D[q, 1:-1]))]) for q in range(3)]
        sm = np.abs(D[:, 1:-1]).sum(axis=1) * h / SQ2
        print(f"T17 h = {h:g}: max |D| (r, f, phi) = {mx[0]:.3e}, {mx[1]:.3e}, {mx[2]:.3e} at l = {am[0]:+.2f}, {am[1]:+.2f}, {am[2]:+.2f}; |D|/h^4 max = {mx[0] / h ** 4:.4f}, {mx[1] / h ** 4:.4f}, {mx[2] / h ** 4:.4f}"
              + ("" if prev is None else f"; ratio to the previous h: {prev[0] / mx[0]:.2f}, {prev[1] / mx[1]:.2f}, {prev[2] / mx[2]:.2f}"), flush=True)
        jl(kw.get("out"), dict(kind="defect", h=h, max=mx.tolist(), at=am))
        prev = mx
    return True


def cmd_depart(kw):
    h = float(kw.get("h", 0.01))
    eps = float(kw["eps"])
    ctx = Ctx(h, X=50.0)
    d = apply_noise(ev.member_rays(ctx.mem, RC, ctx.N, h), eps)
    r = sweep(ctx, d, lam=1.0, y0=Y0, stop=True, tend=None)
    T = r["dep"]["T"] if r["dep"] else None
    print(f"T7 h = {h:g} eps = {eps:g}: departure T = {T}, sign {r['dep']['sign'] if r['dep'] else None}", flush=True)
    jl(kw.get("out"), dict(kind="depart", h=h, eps=eps, T=T))
    return T is not None


def cmd_series(kw):
    h = float(kw["h"])
    variant = kw["variant"]
    ctx = Ctx(h, X=50.0)
    out = kw["out"]
    os.makedirs(out, exist_ok=True)
    sink = ev.Sink(os.path.join(out, "points.jsonl"))
    lam = 1.0 if variant == "bal" else 0.0
    reorder = variant == "reorder"

    def run(A):
        r = sweep(ctx, ctx.data(A), lam=lam, reorder=reorder, y0=Y0, stop=True, tend=None)
        dp = r["dep"]
        return dict(A=A, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"])
    t0 = time.time()
    if variant == "bal":
        # the balanced scheme keeps the exact member bit for bit (C2), so A* = 0 exactly and A = 0 never departs: no bisection, the fates at the bracket ends are checked
        r_lo, r_hi, r_0 = run(-ev.CRIT["bracket"]), run(ev.CRIT["bracket"]), run(0.0)
        for r in (r_lo, r_hi, r_0):
            sink(dict(phase="bracket", **r))
        assert r_lo["fate"] * r_hi["fate"] == -1 and r_0["fate"] == 0, (r_lo, r_hi, r_0)
        lo = hi = 0.0
        fl, k, tol = r_lo["fate"], 3, 0.0
    else:
        tol = ev.CRIT["bisect_tol"]
        lo, hi, fl, k = ev.bisect(run, -ev.CRIT["bracket"], ev.CRIT["bracket"], tol, sink)
    ps = 0.5 * (lo + hi)
    print(f"series h={h:g} {variant}: bisection {k} runs, A* in [{lo!r}, {hi!r}], fate(lo) {fl}, {time.time() - t0:.0f} s", flush=True)
    rows = ev.series(run, ps, ev.es_series(), sink)
    json.dump(dict(h=h, variant=variant, lo=lo, hi=hi, fate_lo=fl, bisect_runs=k, tol=tol), open(os.path.join(out, "summary.json"), "w"))
    # floors as #217
    allf, prim, env = ev.fit_set(rows, ps, fl)
    fls = {s: ev.floor_of(rows, ps, fl, prim["slope"], ev.CRIT["windows"][0], s) for s in (-1, 1)}
    tsat = {s: next((r["T"] for r in rows if r["side"] == s and abs(r["e"] - 11.5) < 1e-9), None) for s in (-1, 1)}
    print(f"series h={h:g} {variant}: primary slope {prim['slope']:.5f} +- {prim['se']:.5f} (1/W = {1 / ev.W212[C]:.5f}), floor |A - A*| (side -1, +1): "
          f"{ev.fmtf(fls[-1])}, {ev.fmtf(fls[1])}; T at e = 11.5: {tsat[-1]}, {tsat[1]}; A* {ps:.6e}; {time.time() - t0:.0f} s", flush=True)
    return True



# --------------------------------------------------------------------------------------------------------------------
# post: every table of the note and the rules of the design, from the stored runs
# --------------------------------------------------------------------------------------------------------------------
def jload(path):
    return [json.loads(x) for x in open(path)] if os.path.exists(path) else []


def rule(rid, text, ok, detail=""):
    results.append((rid, ok))
    print(f"[{'MET' if ok else 'NOT MET'}] {rid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def post(raw):
    R = os.path.join(raw, "runs")
    print(f"post of {raw}")
    # P0: the planted case
    a = [json.loads(x) for x in open(os.path.join(STORED, "c-1.5_h0.01", "points.jsonl"))]
    b = [json.loads(x) for x in open(os.path.join(raw, "probe", "rep_c-1.5_h0.01", "points.jsonl"))]
    sa = json.load(open(os.path.join(STORED, "c-1.5_h0.01", "summary.json")))
    sb = json.load(open(os.path.join(raw, "probe", "rep_c-1.5_h0.01", "summary.json")))
    dA = max(abs(x["A"] - y["A"]) for x, y in zip(a, b))
    dT = max(abs(x["T"] - y["T"]) for x, y in zip(a, b))
    nf = sum(x["fate"] != y["fate"] for x, y in zip(a, b))
    rule("P0", "the job of #217 (c = -1.5, h = 0.01) rerun with evolve.py unchanged equals the stored one", len(a) == len(b) == 91 and dA == 0 and dT == 0 and nf == 0 and sa["lo"] == sb["lo"] and sa["hi"] == sb["hi"],
         f"{len(b)} points, max |dA| {dA:.1e}, max |dT| {dT:.1e}, fate differences {nf}, A* bounds equal {sa['lo'] == sb['lo'] and sa['hi'] == sb['hi']}")
    # T1 and T6: the series
    for name, d in (("T1", "T1_bal_h0.01"), ("T1b", "T1_bal_h0.005"), ("T6", "T6_reorder_h0.01")):
        if not os.path.exists(os.path.join(R, d, "summary.json")):
            continue
        pts = jload(os.path.join(R, d, "points.jsonl"))
        ser = [p for p in pts if p.get("phase") == "series"]
        summ = json.load(open(os.path.join(R, d, "summary.json")))
        ps = 0.5 * (summ["lo"] + summ["hi"])
        allf, prim, env = ev.fit_set(ser, ps, summ["fate_lo"])
        fl = {s: ev.floor_of(ser, ps, summ["fate_lo"], prim["slope"], ev.CRIT["windows"][0], s) for s in (-1, 1)}
        t115 = {s: next((p["T"] for p in ser if p["side"] == s and abs(p["e"] - 11.5) < 1e-9), None) for s in (-1, 1)}
        print(f"{name} series {d}: A* {ps:.6e}, primary slope {prim['slope']:.5f} +- {prim['se']:.5f} (1/W = {1 / ev.W212[C]:.5f}), fit spread [{env[0]:.5f}, {env[1]:.5f}], floors |A - A*| (side -1, +1) {ev.fmtf(fl[-1])}, {ev.fmtf(fl[1])}, "
              f"T at e = 11.5: {t115[-1]:.3f}, {t115[1]:.3f}")
        if name == "T1b":
            rule("T1b", "balanced scheme at h = 0.005: no floor down to 3.2e-12 (the standard scheme: 3.2e-8, T(11.5) 16.8, 18.5), A* = 0",
                 fl[-1] is None and fl[1] is None and abs(ps) <= 1.77e-8, f"floors {ev.fmtf(fl[-1])}, {ev.fmtf(fl[1])}, T(11.5) {t115[-1]:.2f}, {t115[1]:.2f}, A* = {ps:.1e}")
        elif name == "T1":
            rule("T1", "balanced scheme: the floor leaves the series (no departure of T from the window's log law down to 3.2e-12), A* at least 10 times smaller than the standard scheme's -7.04e-7",
                 fl[-1] is None and fl[1] is None and abs(ps) <= 7.04e-8, f"standard floors 5.6e-8, 5.6e-8, T(11.5) 14.96, 16.60; here floors {ev.fmtf(fl[-1])}, {ev.fmtf(fl[1])}, T(11.5) {t115[-1]:.2f}, {t115[1]:.2f}, A* = {ps:.1e}")
        else:
            sa_ = {(p["e"], p["side"]): p for p in a if p.get("phase") == "series"}
            dTs = [abs(p["T"] - sa_[(p["e"], p["side"])]["T"]) for p in ser if p["e"] >= 9.0 and (p["e"], p["side"]) in sa_]
            nfa = sum(p["fate"] != sa_[(p["e"], p["side"])]["fate"] for p in ser if (p["e"], p["side"]) in sa_)
            dAs = abs(ps - 0.5 * (sa["lo"] + sa["hi"]))
            rule("T6", "reassociated sums (equal arithmetic): A* equal to the stored within 1e-12 and T at e = 9 ... 11.5 within 0.05, fates equal",
                 dAs <= 1e-12 and max(dTs) <= 0.05 and nfa == 0, f"|dA*| {dAs:.1e}, max |dT| {max(dTs):.2e} over {len(dTs)} points, fate differences {nfa}")
    # T2
    est = [r for r in jload(os.path.join(R, "T2.jsonl")) if r.get("kind") == "est"]
    est = {r["lam"]: r for r in est}
    r0 = est[0.0]
    print("T2 lambda scan (balanced fraction of the defect everywhere), h = 0.01:")
    print("   lam   A_inf          A_inf/A_inf(0)  rho(9)       rho(12)      rho(15)      rho(15)/rho0(15)  T_res    alpha_left")
    for lam in sorted(est):
        r = est[lam]
        print(f"  {lam:5.2f}  {r['A_inf']:+.4e}  {r['A_inf'] / r0['A_inf']:+.4f}        {r['rho']['9']:+.3e}  {r['rho']['12']:+.3e}  {r['rho']['15']:+.3e}  {r['rho']['15'] / r0['rho']['15']:+.4f}          "
              f"{r['T_res'] if r['T_res'] is None else round(r['T_res'], 3)}  {r['alpha_left']:+.1e}")
    ps_ = {}
    for t in ("12", "15"):
        for lam in (0.5, 1.5):
            ps_[(t, lam)] = math.log(abs(est[lam]["rho"][t] / r0["rho"][t])) / math.log(abs(1 - lam))
    print("T2 exponents p = ln|rho(t; lam)/rho(t; 0)| / ln|1 - lam|: " + ", ".join(f"t = {t}, lam = {l}: {v:.2f}" for (t, l), v in ps_.items()))
    ok1 = all(abs(v - 1) <= 0.15 for v in ps_.values())
    ok2 = all(abs(v - 2) <= 0.15 for v in ps_.values())
    rule("T2", "rho(12), rho(15) scale as |1 - lam|^p with p within 0.15 of 1 (linear) or 2 (quadratic), from lam = 0.5 and 1.5", ok1 or ok2, f"p values {[round(v, 2) for v in ps_.values()]}")
    ok_a = all(abs(est[l]["A_inf"] / r0["A_inf"] - (1 - l)) <= 0.01 for l in est if l != 1.0)
    rule("T2a", "the tuned amplitude A_inf scales as (1 - lam) to 1 % (lam != 1); at lam = 1 it is at least 10 times below 7e-7 * 0.01", ok_a and abs(est[1.0]["A_inf"]) <= 7e-9, f"A_inf(1) = {est[1.0]['A_inf']:.2e}")
    rate0 = r0["rate_15_17"]
    worst = 0.0
    rows = []
    for lam in sorted(est):
        if lam == 1.0 or est[lam]["T_res"] is None:
            continue
        pred = -(2.0 / rate0) * math.log(abs(1 - lam))
        obs = est[lam]["T_res"] - r0["T_res"]
        worst = max(worst, abs(pred - obs))
        rows.append(f"lam {lam:g}: observed {obs:+.2f}, predicted {pred:+.2f}")
    print("T2 shift of T_res (quadratic law -(2/r) ln|1 - lam|, r = rate of rho at lam = 0: %.3f): " % rate0 + "; ".join(rows))
    rule("T2b", "(declared after seeing T2, post hoc) the shift of T_res follows the quadratic law within 0.2", worst <= 0.2, f"max deviation {worst:.2f}")
    # polynomial decomposition in u = 1 - lam
    us = np.array([1 - l for l in sorted(est) if l != 1.0])
    for t in ("9", "12", "15"):
        ys = np.array([est[l]["rho"][t] for l in sorted(est) if l != 1.0])
        M = np.vstack([us, us ** 2, us ** 3]).T
        co, *_ = np.linalg.lstsq(M, ys, rcond=None)
        res = float(np.max(np.abs(ys - M @ co)) / np.max(np.abs(ys)))
        print(f"T2 fit rho(t = {t}) = a1 u + a2 u^2 + a3 u^3, u = 1 - lam, 7 points: a = {co[0]:+.3e}, {co[1]:+.3e}, {co[2]:+.3e}; share of the quadratic term at u = 1: {co[1] / ys[0] if False else co[1] / (co.sum()):+.3f}; max residual {res:.2e} of max|rho|")
    # T3 and T10
    t3 = {r["region"]: r for r in jload(os.path.join(R, "T3.jsonl")) if r.get("kind") == "est"}
    tot = est[1.0]["A_inf"] - r0["A_r"]          # the whole mode seed of the defect: the shift of A_inf when the defect is balanced everywhere
    print("T3 regions, balanced (lam = 1) only inside the region; shift of A_inf = share of the mode seed made there:")
    for k in ("t<0.3", "0.3<=t<1", "1<=t<3", "t<3", "3<=t<9", "t>=9", "l<-3", "|l|<=3", "|l|<=3&t>=3", "l>3"):
        if k in t3:
            r = t3[k]
            sh = r["A_inf"] - r["A_r"]
            print(f"   {k:14s} shift {sh:+.3e}  share {sh / tot:6.1%}   rho(15) {r['rho']['15']:+.3e}  T_res {r['T_res'] if r['T_res'] is None else round(r['T_res'], 2)}")
    s_t = sum(t3[k]["A_inf"] - t3[k]["A_r"] for k in ("t<3", "3<=t<9", "t>=9"))
    s_l = sum(t3[k]["A_inf"] - t3[k]["A_r"] for k in ("l<-3", "|l|<=3", "l>3"))
    s_f = sum(t3[k]["A_inf"] - t3[k]["A_r"] for k in ("t<0.3", "0.3<=t<1", "1<=t<3", "3<=t<9", "t>=9"))
    rule("T3a", "the seed of the mode (shift of A_inf) adds over the three t-regions within 15 % of the total", abs(s_t / tot - 1) <= 0.15, f"sum {s_t / tot:.3f} of the total")
    rule("T3b", "the seed of the mode adds over the three l-regions within 15 %", abs(s_l / tot - 1) <= 0.15, f"sum {s_l / tot:.3f}")
    rule("T3c", "the seed of the mode adds over the five finer t-windows within 15 %", abs(s_f / tot - 1) <= 0.15, f"sum {s_f / tot:.3f}")
    rem = sum(r0["rho"]["15"] - t3[k]["rho"]["15"] for k in ("t<3", "3<=t<9", "t>=9"))
    rule("T3d", "rho(15) removed adds over the three t-regions to the total within 15 % (as declared)", abs(rem / r0["rho"]["15"] - 1) <= 0.15, f"removed {rem / r0['rho']['15']:.2f} of rho(15): not additive, rho is second order")
    t10 = {r["comp"]: r for r in jload(os.path.join(R, "T10.jsonl")) if r.get("kind") == "est"}
    sh10 = {k: t10[k]["A_inf"] - t10[k]["A_r"] for k in t10}
    print("T10 components of D balanced alone: " + "; ".join(f"{k}: shift {v:+.3e} ({v / tot:+.1%}), rho(15) {t10[k]['rho']['15']:+.2e}" for k, v in sh10.items()) + f"; sum of shifts {sum(sh10.values()) / tot:.3f} of the total")
    # T4 T5 T9
    nz = jload(os.path.join(R, "T4.jsonl"))
    base15 = r0["rho"]["15"]
    small = [r for r in nz if r.get("kind") == "noise" and r["eps"] <= 1e-11]
    sl = [r for r in nz if r.get("kind") == "noise_slope"]
    rule("T4", "H1a: noise eps = 1e-15, 1e-13, 1e-11 changes rho(15) by at most 2 %; the changes at 1e-9, 1e-8, 1e-7 scale with log-log slope in [0.75, 1.25]",
         all(abs(r["rel15"]) <= 0.02 for r in small) and sl and 0.75 <= sl[0]["slope"] <= 1.25,
         "relative changes " + ", ".join(f"{r['eps']:.0e}: {r['rel15']:+.1e}" for r in nz if r.get("kind") == "noise") + f"; slope {sl[0]['slope']:.3f}; extrapolated change at 1.1e-16 is {sl[0]['rel']:.1e} of rho(15)")
    ld = [r for r in jload(os.path.join(R, "T5.jsonl")) if r.get("kind") == "ld"]
    worst = max(v[2] for r in ld for k, v in r.items() if k in ("9", "12", "15"))
    rule("T5", "H1b: the 80-bit kernel gives rho(9), rho(12), rho(15) within 2 % of the double numpy kernel (h = 0.02, 0.01)", worst <= 0.02, f"largest relative difference {worst:.1e}")
    qd = [r for r in jload(os.path.join(R, "T9.jsonl")) if r.get("kind") == "quad"]
    rule("T9", "the quadratic part of Y in A about A_inf (a = 3e-8) is at most 5 % of rho at t = 15, 17", all(abs(r["Q"] / r["rho"]) <= 0.05 for r in qd if r["t"] in (15, 17)),
         ", ".join(f"t = {r['t']}: Q/rho {r['Q'] / r['rho']:+.1e}" for r in qd))
    # T7
    dp = sorted(jload(os.path.join(R, "T7.jsonl")), key=lambda r: r["eps"])
    print("T7 departure of the balanced member (A = 0) with noise eps: " + ", ".join(f"{r['eps']:.0e}: T = {r['T']:.2f}" for r in dp))
    decs = [(dp[i]["eps"], dp[i + 1]["eps"], (dp[i]["T"] - dp[i + 1]["T"]) / math.log10(dp[i + 1]["eps"] / dp[i]["eps"])) for i in range(len(dp) - 1)]
    pred = math.log(10.0) / ev.W212[C]
    print("T7 fall of T per decade of eps: " + ", ".join(f"{a:.0e} to {b:.0e}: {v:.2f}" for a, b, v in decs) + f"; predicted ln(10)/W = {pred:.2f}")
    rule("T7", "H1d: the departure time of the balanced member falls by ln(10)/W = 4.66 per decade of noise, within 15 %, for every pair of eps = 1e-13 ... 1e-7",
         all(abs(v / pred - 1) <= 0.15 for _, _, v in decs), "pairs: " + ", ".join(f"{v:.2f}" for _, _, v in decs))
    # T8, T11
    t8 = {r["h"]: r for r in jload(os.path.join(R, "T8.jsonl")) if r.get("kind") == "est"}
    t8[0.01] = r0
    k2 = {}
    for r in jload(os.path.join(R, "T11.jsonl")):
        if r.get("kind") == "even" and r["t"] == 15:
            k2.setdefault(r["h"], []).append(r["K2"])
    print("T8 h scaling, standard scheme:")
    print("   h        A_inf          rho(9)       rho(12)      rho(15)      rho(17)      rho(19)      T_res    rate[15,17]  rate[17,19]  K2(15)       rho(15)/(K2 A_inf^2)")
    hs = sorted(t8, reverse=True)
    for h in hs:
        r = t8[h]
        kk = np.mean(k2[h]) if h in k2 else float("nan")
        print(f"  {h:7.4f}  {r['A_inf']:+.4e}  {r['rho']['9']:+.3e}  {r['rho']['12']:+.3e}  {r['rho']['15']:+.3e}  {r['rho']['17']:+.3e}  {r['rho']['19']:+.3e}  {r['T_res']:.3f}  {r['rate_15_17']:.3f}        {r['rate_17_19']:.3f}        {kk:.3e}  {r['rho']['15'] / (kk * r['A_inf'] ** 2):.3f}")
    print("T8 per halving: " + "; ".join(f"{hs[i]:g} to {hs[i + 1]:g}: A_inf {t8[hs[i]]['A_inf'] / t8[hs[i + 1]]['A_inf']:.2f}, rho(9) {t8[hs[i]]['rho']['9'] / t8[hs[i + 1]]['rho']['9']:.2f}, rho(12) {t8[hs[i]]['rho']['12'] / t8[hs[i + 1]]['rho']['12']:.2f}, "
                                   f"rho(15) {t8[hs[i]]['rho']['15'] / t8[hs[i + 1]]['rho']['15']:.2f}, rho(19) {t8[hs[i]]['rho']['19'] / t8[hs[i + 1]]['rho']['19']:.2f}, dT_res {t8[hs[i + 1]]['T_res'] - t8[hs[i]]['T_res']:+.2f}" for i in range(len(hs) - 1)))
    for h in sorted(k2, reverse=True):
        print(f"T11 h = {h:g}: K2(15) = S/a^2 of the balanced scheme: " + ", ".join(f"{v:.4e}" for v in k2[h]))
    for r in [x for x in jload(os.path.join(R, "T11.jsonl")) if x.get("kind") == "even" and x["h"] == 0.01]:
        pass
    ev11 = [r for r in jload(os.path.join(R, "T11.jsonl")) if r.get("kind") == "even" and r["h"] == 0.01]
    for t in (12, 15, 17):
        v = [r["K2"] for r in ev11 if r["t"] == t]
        print(f"T11 h = 0.01, t = {t}: K2 over a = 3e-8 ... 6.8e-7: " + ", ".join(f"{x:.4e}" for x in v) + f"; spread {(max(v) - min(v)) / np.mean(v):.1e}")
    v15 = [r["K2"] for r in ev11 if r["t"] == 15]
    v12 = [r["K2"] for r in ev11 if r["t"] == 12]
    v17 = [r["K2"] for r in ev11 if r["t"] == 17]
    rule("T11", "the even part of Y in A of the balanced scheme (no defect) is quadratic: K2 = S/a^2 constant to 2 % over a = 3e-8 ... 6.8e-7 at t = 15", (max(v15) - min(v15)) / np.mean(v15) <= 0.02,
         f"K2(12, 15, 17) = {np.mean(v12):.3e}, {np.mean(v15):.3e}, {np.mean(v17):.3e}; growth rate of K2 {math.log(np.mean(v15) / np.mean(v12)) / 3:.3f} (12 to 15), {math.log(np.mean(v17) / np.mean(v15)) / 2:.3f} (15 to 17)")
    # T12
    t12 = [r for r in jload(os.path.join(R, "T12.jsonl")) if r.get("kind") == "est"]
    if t12:
        print("T12 sensitivity of A_inf and rho to the estimator (time of the fit, window in l), standard scheme, h = 0.01:")
        for r in t12:
            print(f"   tfit {r['tfit']:4.0f} window {r['lsel']}: A_inf - A_r {r['A_inf'] - r['A_r']:+.4e}  rho(12) {r['rho']['12']:+.3e}  rho(15) {r['rho']['15']:+.3e}  rho(17) {r['rho']['17']:+.3e}  rho(19) {r['rho']['19']:+.3e}  T_res {r['T_res']:.3f}")
        sp = [r["rho"]["19"] for r in t12] + [r0["rho"]["19"]]
        spa = [r["A_inf"] for r in t12] + [r0["A_inf"]]
        print(f"T12 spread: A_inf {(max(spa) - min(spa)):.2e} ({(max(spa) - min(spa)) / abs(r0['A_inf']):.1e} of A_inf, {(max(spa) - min(spa)) / abs(r0['A_inf'] - r0['A_r']):.2f} of the floor 2.2e-8); rho(19) relative spread {(max(sp) - min(sp)) / r0['rho']['19']:.2e}")
        rule("T12", "rho(19) (its second-order growth) is stable to 10 % over the estimator windows and fit times", (max(sp) - min(sp)) / r0["rho"]["19"] <= 0.10, "")
    gz = [r for r in jload(os.path.join(R, "T16.jsonl")) if r.get("kind") == "graze"]
    if gz:
        print("T16 the diagonal Y at the stored A*: minimum, margin to -Y0, crossing times against the saturated T of the series (e = 11.5):")
        for r in gz:
            print(f"   h = {r['h']:6.4f}: min Y {r['ymin']:+.6e} (margin {(Y0 - abs(r['ymin'])) / Y0:+.1e}); crossing of -Y0 {r['tneg']:.4f} against stored {r['Tm']:.4f} (diff {r['tneg'] - r['Tm']:+.4f}); crossing of +Y0 {r['tpos']:.4f} against {r['Tp']:.4f} (diff {r['tpos'] - r['Tp']:+.4f})")
        rule("T16", "at every h the path at the stored A* grazes -Y0 (margin <= 1e-4) and its crossings equal the saturated T of the series within 0.05",
             all(abs((Y0 - abs(r["ymin"])) / Y0) <= 1e-4 and abs(r["tneg"] - r["Tm"]) <= 0.05 and abs(r["tpos"] - r["Tp"]) <= 0.05 for r in gz),
             "largest difference %.3f" % max(max(abs(r["tneg"] - r["Tm"]), abs(r["tpos"] - r["Tp"])) for r in gz))
    # T14 and T15: the floor depends on the family's extraction level (the shape of the data)
    t14 = sorted([r for r in jload(os.path.join(R, "T14.jsonl")) if r.get("kind") == "est"], key=lambda r: r["yext"])
    k14 = {r["yext"]: r["K2"] for r in jload(os.path.join(R, "T14.jsonl")) if r.get("kind") == "even" and r["t"] == 15}
    t14.insert([r["yext"] for r in t14].index(1e-3) if False else sum(1 for r in t14 if r["yext"] < 2e-4), dict(r0, yext=2e-4, t_s=11.5117, maxdR=[6.474, 7.649, 1.316], maxdL=[3.932, 14.405, 8.739]))
    k14[2e-4] = float(np.mean(k2[0.01]))
    print("T14 family: extraction level Y_ext of the untuned member (t_s), h = 0.01, standard scheme:")
    print("   Y_ext    t_s     max|dR_r|  A_inf          K2(15)       rho(15)      rho(19)      T_res    rho(15)/(K2 A_inf^2)")
    for r in t14:
        kk = k14.get(r["yext"], float("nan"))
        print(f"  {r['yext']:7.0e}  {r['t_s']:6.3f}  {r['maxdR'][0]:7.3f}   {r['A_inf']:+.4e}  {kk:.3e}  {r['rho']['15']:+.3e}  {r['rho']['19']:+.3e}  {r['T_res']:.3f}    {r['rho']['15'] / (kk * r['A_inf'] ** 2):.3f}")
    ys = np.array([r["yext"] for r in t14])
    print(f"T14 log-log slopes against Y_ext: A_inf {np.polyfit(np.log(ys), np.log([abs(r['A_inf']) for r in t14]), 1)[0]:+.3f}, K2(15) {np.polyfit(np.log(ys), np.log([k14[y] for y in ys]), 1)[0]:+.3f}, rho(15) {np.polyfit(np.log(ys), np.log([r['rho']['15'] for r in t14]), 1)[0]:+.3f}")
    t15 = [r for r in jload(os.path.join(R, "T15.jsonl")) if r.get("kind") == "est"]
    e15 = [r for r in jload(os.path.join(R, "T15.jsonl")) if r.get("kind") == "even" and r["t"] == 15]
    if t15 and e15:
        r = t15[0]
        K15 = float(np.mean([x["K2"] for x in e15]))
        ratio = r["rho"]["15"] / r0["rho"]["15"]
        print(f"T15 h = 0.005 with Y_ext = {r['yext']:.0e} (t_s {r['t_s']:.3f}): A_inf {r['A_inf']:+.4e}, K2(15) {K15:.4e}, rho(15) {r['rho']['15']:+.3e} ({ratio:.4f} of the h = 0.01 value, 1/16 = 0.0625), T_res {r['T_res']:.3f}")
        rule("T15", "(prediction declared before the run) at h = 0.005 with the family extracted at the t_s of h = 0.01: K2(15) = 6.8e7 within 15 %, rho(15) 1/16 of the h = 0.01 value within 30 %, T_res = 17.7 +- 0.3",
             abs(K15 / 6.807e7 - 1) <= 0.15 and abs(ratio / 0.0625 - 1) <= 0.30 and abs(r["T_res"] - 17.7) <= 0.3, f"K2 {K15:.3e}, ratio {ratio:.4f}, T_res {r['T_res']:.3f}")
    bad = [rid for rid, ok in results if ok is False]
    print(f"\n{len(results)} rules, {sum(1 for _, ok in results if ok)} met, {len(bad)} not met: {bad}")
    return len(bad) == 0


def main():
    global FMUT, ONLY
    args = sys.argv[1:]
    kw = {a.split("=", 1)[0][2:]: a.split("=", 1)[1] for a in args if a.startswith("--") and "=" in a}
    cmd = args[0]
    FMUT = kw.get("mutate")
    if FMUT is not None and FMUT not in FMUTATIONS:
        sys.exit(f"unknown mutation {FMUT}; known: {', '.join(FMUTATIONS)}")
    ONLY = kw["only"].split(",") if "only" in kw else None
    if cmd == "check":
        for cid, fn in CHECKS.items():
            if want(cid):
                t0 = time.time()
                try:
                    fn()
                except Exception as e:
                    check(cid, "raised", False, repr(e)[:200])
                print(f"    ({cid}: {time.time() - t0:.1f} s)", flush=True)
        bad = [cid for cid, ok in results if ok is False]
        print(f"\n{len(results)} checks, {sum(1 for _, ok in results if ok)} pass, {len(bad)} fail: {bad}; mutation {FMUT}")
        if FMUT is not None:
            fired = sorted(set(bad))
            decl = sorted(FMUTATIONS[FMUT])
            print(f"mutation {FMUT}: fired {fired}, declared {decl}: {'equal' if fired == decl else 'DIFFERENT'}")
        sys.exit(1 if bad else 0)
    if cmd == "post":
        ok = post(kw["raw"])
        sys.exit(0 if ok else 1)
    fn = dict(est=cmd_est, quad=cmd_quad, depart=cmd_depart, series=cmd_series, noise=cmd_noise, even=cmd_even, k2t=cmd_k2t, graze=cmd_graze, defect=cmd_defect)[cmd]
    ok = fn(kw)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
