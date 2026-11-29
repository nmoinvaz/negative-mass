#!/usr/bin/env python3
"""G's prompt branch past level 0, to x+ = x- = 30 (#381): dn.evolve on the whole rectangle, a reader of the r_+ = 0 curve and the throat.

    python3 settled_mass_prompt_late.py run      --B=0.2 --h=0.005 --side=m --out=DIR [--X=30] [--fcut=1e300] [--mutate=NAME]
    python3 settled_mass_prompt_late.py planted  --kind=schw|roberts --h=0.01 --out=DIR [--X=30] [--mutate=NAME]
    python3 settled_mass_prompt_late.py cls_test [--mutate=NAME]               the classifier on synthetic crossing tables
    python3 settled_mass_prompt_late.py data_id  --B=0.2 --h=0.01              the data against #287's (settled_mass_g.run_real_g)
    python3 settled_mass_prompt_late.py throat_id                              the throat reader against dn.throat_min and throat_locus.sweep
    python3 settled_mass_prompt_late.py analyze  --raw=ROOT [--mutate=NAME]    the checks and the table of outcomes from the stored runs
    python3 settled_mass_prompt_late.py depth    --bs=0.2 --hs=0.01 [--X=10]       post hoc: trapped depth against dn's event tolerance, per side
    python3 settled_mass_prompt_late.py sides    --raw=ROOT --bs=... --hs=...      post hoc: the m and p tables against each other (and h against h)

The figure (r_- on r_+ = 0 and the throat radius against x+) is made by graph_prompt_late.py in the raw folder I381-mac, which
imports this module: python graph_prompt_late.py RAWROOT OUT.svg [h] [Bs].

side: m = p*_h - 1e-8 (collapse side), p = p*_h + 1e-8 (expansion side); p*_h from #266's bisections copied to I287-win.
The member is #287's (family G, D = 4, a = 1): dn.ellis_rays with th.family at B, on a square grid of side X.
Reader: node differences r_+ = (r[i+1,j] - r[i-1,j])/2h, r_- = (r[i,j+1] - r[i,j-1])/2h (as I287-mac-review/ind287.py), a crossing is a + to - zero of r_+
along x- in a column between two alive nodes (a node is alive when it and its four neighbours are not dead). Throat: on every anti-diagonal slice
i + j = s with no dead node, the minimum of r with the parabolic refinement of dn.throat_min.
Classes (rules in the raw README, declared before the runs of record): LT, ET, RC, U; see `classify`.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import dn                                                # noqa: E402
import settled_mass_b as b                                # noqa: E402
import threshold as th                                    # noqa: E402
sys.argv = sys_argv

SQ2 = math.sqrt(2.0)
MUT = None
RAWROOT = os.path.expanduser("~/Source/negative-mass-raw")
I287 = os.path.join(RAWROOT, "I287-win", "runs")
DELTA = 1e-8
ND = 2

# classifier constants (declared in the raw README)
CLS = dict(xmin=2.0, bar=1e-3, gap=0.5, minlen=0.1, after=0.5, reach=0.5, throat_reach=1.0, win=5.0, nwin=10)

# planted Schwarzschild (r_h = L in the affine Kruskal gauge) and Roberts (D = 4 ghost, r^2 = a (p^2 + m^2) - p m)
SCHW = dict(L=4.0, V0=1.0, xh=5.0037)
ROB = dict(a=0.55, p0=1.0, m0=5.0)


def mut(name):
    return MUT == name


def jd(x):
    """JSON-safe copy."""
    if isinstance(x, dict):
        return {str(k): jd(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jd(v) for v in x]
    if isinstance(x, np.ndarray):
        return jd(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not math.isfinite(float(x)) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


# --------------------------------------------------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------------------------------------------------
def pstar(B, h):
    p = os.path.join(I287, f"G_B{B:g}_h{h:g}", f"G_B{B:g}", f"h{h:g}", "pstar", "summary.json")
    s = json.load(open(p))
    return s["ps"], s


def member_data(B, h, side, X=30.0):
    """#287's member (dn.ellis_rays of th.family G at B, ghost amplitude p*_h -/+ 1e-8) on the square grid of side X."""
    ps, _ = pstar(B, h)
    b.MUT = "b_offset" if mut("family_B") else None
    b.set_family("G", B)
    sg = {"m": -1.0, "p": 1.0}[side]
    if mut("side_swap"):
        sg = -sg
    A = ps + sg * DELTA + (1e-9 if mut("ps_off") else 0.0)
    pulses, sym, eps = th.family("G", A)
    N = int(round(X / h))
    d = dn.ellis_rays(ND, N, h, pulses=pulses, symmetric=sym, eps=eps)
    d.A, d.ps = A, ps
    return d


def schw_data(h, X=30.0, L=None, V0=None, xh=None):
    """Exact Schwarzschild, r_h = L (D = 4), affine Kruskal gauge x+ = L (V' - V0'), x- = L (U' - U0'): r = L r1(U'V'), f = f1. The horizon is x- = xh,
    where r = L, e^{-f} = 2 and r_- = -(V0' + x+/L). dn.kruskal_exact gives the unit solution (r_h = 1, a = 1)."""
    L = SCHW["L"] if L is None else L
    V0 = SCHW["V0"] if V0 is None else V0
    xh = SCHW["xh"] if xh is None else xh
    N = int(round(X / h))
    s = np.arange(N + 1) * h
    U0 = -xh / L

    def rf(xp, xm):
        r1, f = dn.kruskal_exact(ND, U0 + xm / L, V0 + xp / L)
        return L * r1, f
    Sp, Sm = np.zeros((2, N + 1)), np.zeros((2, N + 1))
    Sp[0], Sp[1] = rf(s, 0 * s)
    Sm[0], Sm[1] = rf(0 * s, s)
    d = dn.Data(ND, [], N, h, Sp, Sm, name="schw_planted")
    d.L, d.V0, d.xh = L, V0, xh
    return d


def roberts_data(h, X=30.0):
    N = int(round(X / h))
    d = dn.roberts_rays(N, h, ROB["a"], ROB["p0"], ROB["m0"])
    return d


# --------------------------------------------------------------------------------------------------------------------
# reader
# --------------------------------------------------------------------------------------------------------------------
def read_crossings(G, dead, h, x0p, x0m, blk=256):
    """Every + to - zero of r_+ along x- in every column i (nodes 1..N-1), between alive nodes: x+, x-, r, r_-, e^{-f} there."""
    R, Fq = G[0], G[1]
    N = R.shape[0] - 1
    D = dead.astype(bool)
    srm = -1.0 if mut("rm_sign") else 1.0
    srp = -1.0 if mut("rp_sign") else 1.0
    out = {k: [] for k in ("i", "xp", "xm", "r", "rm", "F", "rp_hi", "rp_lo")}
    for a in range(1, N, blk):
        e = min(a + blk, N)
        rp = (R[a + 1:e + 1, 1:N] - R[a - 1:e - 1, 1:N]) / (2 * h)
        rm = (R[a:e, 2:N + 1] - R[a:e, 0:N - 1]) / (2 * h)
        if mut("rm_onesided"):
            rm = (R[a:e, 2:N + 1] - R[a:e, 1:N]) / h
        if mut("rm_order1"):
            rm = rm * (1.0 + 0.5 * h)
        if mut("alive_off"):
            alive = np.ones(rp.shape, bool)
        else:
            alive = ~(D[a:e, 1:N] | D[a + 1:e + 1, 1:N] | D[a - 1:e - 1, 1:N] | D[a:e, 2:N + 1] | D[a:e, 0:N - 1])
        sel = alive[:, :-1] & alive[:, 1:] & (srp * rp[:, :-1] > 0) & (srp * rp[:, 1:] <= 0)
        ii, jj = np.nonzero(sel)
        if len(ii) == 0:
            continue
        p0, p1 = rp[ii, jj], rp[ii, jj + 1]
        fr = p0 / (p0 - p1)
        i_nd, j_nd = a + ii, jj + 1                       # node indices of the lower node of the pair
        r0, r1 = R[i_nd, j_nd], R[i_nd, j_nd + 1]
        f0, f1 = Fq[i_nd, j_nd], Fq[i_nd, j_nd + 1]
        out["i"].append(i_nd)
        out["xp"].append(x0p + i_nd * h)
        out["xm"].append(x0m + (j_nd + fr) * h)
        out["r"].append(r0 + fr * (r1 - r0))
        out["rm"].append(srm * (rm[ii, jj] + fr * (rm[ii, jj + 1] - rm[ii, jj])))
        out["F"].append(np.exp(-(f0 + fr * (f1 - f0))))
        out["rp_hi"].append(p0)
        out["rp_lo"].append(p1)
    if mut("xp_scale"):
        out["xp"] = [v * 1.03 for v in out["xp"]]
    return {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in out.items()}


def read_throat(G, dead, h, x0p, x0m):
    """On each slice i + j = s (nodes) with no dead node and the minimum of r interior: t, l, r_min, f (parabolic refinement, dn.throat_min's)."""
    R, Fq = G[0], G[1]
    N = R.shape[0] - 1
    D = dead.astype(bool)
    rows = []
    for s in range(2, 2 * N - 1):
        lo, hi = max(0, s - N), min(N, s)
        i = np.arange(lo, hi + 1)
        j = s - i
        if (D[i, j].any() and not mut("throat_nodead")):
            continue
        v = R[i, j]
        k = int(np.argmin(v)) if not mut("throat_max") else int(np.argmax(v))
        if k == 0 or k == len(v) - 1:
            continue
        y0, y1, y2 = v[k - 1], v[k], v[k + 1]
        den = y0 - 2 * y1 + y2
        dk = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        rmin = y1 - 0.25 * (y0 - y2) * dk
        fv = Fq[i, j]
        f0, f1, f2 = fv[k - 1], fv[k], fv[k + 1]
        fl = f1 + dk * 0.5 * (f2 - f0) + 0.5 * dk * dk * (f0 - 2 * f1 + f2)
        ip = i[k] + dk
        t = (s * h + x0p + x0m) / SQ2
        l = (ip - (s - ip)) * h / SQ2 + (x0p - x0m) / SQ2
        rows.append((s, t, l, rmin, fl))
    a = np.array(rows) if rows else np.zeros((0, 5))
    xp = (a[:, 1] + a[:, 2]) / SQ2 if len(a) else np.zeros(0)
    xm = (a[:, 1] - a[:, 2]) / SQ2 if len(a) else np.zeros(0)
    return dict(s=a[:, 0], t=a[:, 1], l=a[:, 2], r=a[:, 3], f=a[:, 4], xp=xp, xm=xm)


def dead_stats(dead, h, x0p, x0m):
    D = dead.astype(bool)
    N = D.shape[0] - 1
    anyc, anyr = D.any(axis=1), D.any(axis=0)
    first_j = np.where(anyc, D.argmax(axis=1), -1)             # per column i: the smallest dead row j
    allc = D.all(axis=1)
    alive_cols = np.where(~allc)[0]
    d = dict(frac_dead=float(D.mean()), n_dead=int(D.sum()),
             first_row=None, x_alive_end=float(x0p + alive_cols.max() * h) if len(alive_cols) else None)
    if anyr.any():
        j = int(np.where(anyr)[0][0])
        i = int(np.argmax(D[:, j]))
        d["first_row"] = dict(j=j, i=i, xp=float(x0p + i * h), xm=float(x0m + j * h))
    return d, first_j


def evolve_read(d, fcut=1e300, rcut=0.05, log=print):
    t0 = time.time()
    res = dn.evolve(d, store=True, stop=False, rcut=rcut, fcut=fcut)
    t1 = time.time()
    G, dead = res.G, res.dead
    cr = read_crossings(G, dead, d.h, d.x0p, d.x0m)
    t2 = time.time()
    thr = read_throat(G, dead, d.h, d.x0p, d.x0m)
    t3 = time.time()
    ds, first_j = dead_stats(dead, d.h, d.x0p, d.x0m)
    ev = {k: [int(v[0]), int(v[1])] for k, v in res.events.items()}
    info = dict(N=int(d.N), h=float(d.h), nf=int(d.nf), fcut=fcut, rcut=rcut, events=ev, dead=ds, n_cross=int(len(cr["xp"])), n_throat=int(len(thr["t"])),
                secs_evolve=round(t1 - t0, 1), secs_read=round(t2 - t1, 1), secs_throat=round(t3 - t2, 1), x0p=float(d.x0p), x0m=float(d.x0m))
    log(json.dumps(jd(info)))
    return cr, thr, info, first_j, res


def maxrss_mb():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(r / (1024.0 ** 2 if sys.platform == "darwin" else 1024.0), 1)


def save_run(out, cr, thr, info, first_j, extra):
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, "crossings.npz"), **cr)
    np.savez(os.path.join(out, "throat.npz"), **thr)
    np.save(os.path.join(out, "dead_first_j.npy"), first_j)
    info = dict(info, **extra, maxrss_MB=maxrss_mb(), mutation=MUT)
    json.dump(jd(info), open(os.path.join(out, "run.json"), "w"), indent=1)
    return info


def load_run(d):
    cr = dict(np.load(os.path.join(d, "crossings.npz")))
    thr = dict(np.load(os.path.join(d, "throat.npz")))
    info = json.load(open(os.path.join(d, "run.json")))
    return cr, thr, info


# --------------------------------------------------------------------------------------------------------------------
# classifier
# --------------------------------------------------------------------------------------------------------------------
def stretches(xp, rm, c=CLS):
    """Trapped stretches of the crossings after c.xmin: runs of x+ with a crossing r_- < -bar, merged across gaps <= c.gap, kept when longer than c.minlen."""
    sg = -1.0 if mut("cls_sign") else 1.0
    gap = 0.0 if mut("cls_gap0") else c["gap"]
    sel = (xp > c["xmin"]) & (sg * rm < -c["bar"])
    xs = np.unique(xp[sel])
    if len(xs) == 0:
        return []
    cut = np.where(np.diff(xs) > gap + 1e-9)[0]
    st = []
    a = 0
    for k in list(cut) + [len(xs) - 1]:
        lo, hi = float(xs[a]), float(xs[k])
        if hi - lo >= c["minlen"]:
            st.append((lo, hi))
        a = k + 1
    return st


def make_ctx(info, fj):
    """The classifier's context from a stored run."""
    return dict(X=info["x0p"] + info["N"] * info["h"], h=info["h"], top=info["x0m"] + info["N"] * info["h"], x0m=info["x0m"], n_dead=info["dead"]["n_dead"], fj=fj)


def end_cause(cr, ctx, c=CLS):
    """Why the crossing list ends: reaches (the last crossing is within c.reach of the grid), top (the r_+ = 0 curve leaves through x- = top: the last crossing
    advanced by its step from the previous column lies within 2h of the top), dead (a dead node within 3 cells of the last crossing in its column or the next
    three), none (neither: r_+ has no + to - zero beyond)."""
    xp, xm, ii = cr["xp"], cr["xm"], cr["i"]
    h, top = ctx["h"], ctx["top"]
    k = int(np.lexsort((xm, ii))[-1])
    xe = float(xp[k])
    if xe >= ctx["X"] - c["reach"]:
        return "reaches", None
    prev = (ii == ii[k] - 1)
    dx = abs(float(xm[k]) - float(xm[prev][np.argmin(np.abs(xm[prev] - xm[k]))])) if prev.any() else 0.0
    if float(xm[k]) + dx >= top - 2 * h or float(xm[k]) >= top - 3 * h:
        return "top", None
    cells = None
    fj = ctx.get("fj")
    if fj is not None and ctx.get("n_dead", 0) > 0:
        j = int(round((float(xm[k]) - ctx["x0m"]) / h))
        cs = [int(fj[q]) - j for q in range(int(ii[k]), min(int(ii[k]) + 4, len(fj))) if fj[q] >= 0]
        cells = min(cs) if cs else None
        if cells is not None and cells <= 3:
            return "dead", cells
    return "none", cells


def classify(cr, thr, ctx, c=CLS):
    """LT, ET, RC or U (rules in the raw README). ctx: X (side of the grid), h, top (x- of the grid's top edge), x0m, n_dead, fj (first dead j per column).
    S = trapped stretches (r_+ = 0 crossings with r_- < -1e-3 after x+ = 2, gaps up to 0.5 merged, length >= 0.1). X_end = the last crossing's x+; its end is
    'reaches', 'top', 'dead' or 'none' (end_cause). The throat grows when, over its last 5 units of t, the least-squares slope of r_min is > 0 and r_min ends
    above where the window began; it reaches the grid when the last slice's x+ or x- is within 1 of X.
    RC: two or more stretches.
    LT: one stretch, trapped to the last crossing, and the end is 'reaches' or 'top'.
    ET: at most one stretch, r_- > 0 on every crossing from the stretch's end + 0.5 (from x+ = 2 if none), the end is not 'dead', the throat grows and reaches the grid.
    U: anything else, with the reason and, if the crossings end before the grid, the end and its cause."""
    Xg = ctx["X"]
    xp, rm = cr["xp"], cr["rm"]
    out = dict(cls="U", reason="", stretches=[], X_end=None, end="", reaches=False, rm_after_min=None, rm_end=None, throat=None, cells=None)
    if len(xp) == 0:
        out["reason"] = "no crossing"
        return out
    X_end = float(xp.max())
    out["X_end"] = X_end
    out["end"], out["cells"] = end_cause(cr, ctx, c)
    out["reaches"] = out["end"] in ("reaches", "top")
    st = stretches(xp, rm, c)
    out["stretches"] = st
    tw = None
    if len(thr["t"]) >= c["nwin"]:
        t, r, xt = thr["t"], thr["r"], thr["xp"]
        w = t >= t.max() - c["win"]
        if w.sum() >= c["nwin"]:
            slope = float(np.polyfit(t[w], r[w], 1)[0])
            k0 = int(np.argmax(w))
            xe = float(max(xt[-1], thr["xm"][-1]))
            tw = dict(slope=slope, r_start=float(r[k0]), r_end=float(r[-1]), t_start=float(t[k0]), t_end=float(t[-1]), xp_end=float(xt[-1]), x_end=xe,
                      grows=bool(slope > 0 and r[-1] > r[k0]), reaches=bool(xe >= Xg - c["throat_reach"]), r_min=float(r.min()), t_rmin=float(t[np.argmin(r)]))
    out["throat"] = tw
    last = xp > (st[-1][1] + c["after"]) if st else xp > c["xmin"]
    out["rm_after_min"] = float(rm[last].min()) if last.any() else None
    out["rm_end"] = float(rm[np.argmax(xp)])
    cl_txt = "" if out["cells"] is None else ", %d cells to a dead node" % out["cells"]
    endtxt = "the crossings end at x+ = %.3f (%s%s)" % (X_end, out["end"], cl_txt)
    if len(st) >= 2:
        out["cls"] = "RC"
        out["lasting"] = bool(st[-1][1] >= X_end - c["reach"])
        out["reason"] = f"{len(st)} stretches; the last {'reaches' if out['lasting'] else 'ends before'} the end of the crossings; {endtxt}"
        return out
    if len(st) == 1 and st[0][1] >= X_end - c["reach"]:
        if out["reaches"]:
            out["cls"] = "LT"
        else:
            out["reason"] = f"trapped to the last crossing, but {endtxt}"
        return out
    if len(st) <= 1:
        ok_pos = bool(last.any() and (rm[last] > 0).all())
        if out["end"] == "dead":
            out["reason"] = f"{endtxt}: the dead cells end the information"
        elif not ok_pos:
            out["reason"] = "r_- is not positive on every crossing after the stretch" if last.any() else "no crossing after the stretch"
        elif tw is None:
            out["reason"] = "no throat series"
        elif not tw["grows"]:
            out["reason"] = f"the throat does not grow (slope {tw['slope']:+.3e} over t {tw['t_start']:.1f} to {tw['t_end']:.1f})"
        elif not tw["reaches"]:
            out["reason"] = f"the throat series ends at x+ = {tw['xp_end']:.3f}, x- = {tw['x_end']:.3f}"
        else:
            out["cls"] = "ET"
    return out


# --------------------------------------------------------------------------------------------------------------------
# commands: run, planted
# --------------------------------------------------------------------------------------------------------------------
def run_cmd(B, h, side, out, X=30.0, fcut=1e300):
    t0 = time.time()
    d = member_data(B, h, side, X)
    print(f"data B {B:g} h {h:g} side {side} A {d.A!r} ps {d.ps!r} N {d.N} nf {d.nf} in {time.time() - t0:.1f} s", flush=True)
    cr, thr, info, first_j, res = evolve_read(d, fcut=fcut)
    cl = classify(cr, thr, make_ctx(info, first_j))
    info = save_run(out, cr, thr, info, first_j, dict(B=B, side=side, A=d.A, ps=d.ps, X=X, cls=cl["cls"], secs=round(time.time() - t0, 1)))
    print(json.dumps(jd(dict(cls=cl, maxrss_MB=info["maxrss_MB"], secs=info["secs"]))), flush=True)


def planted_cmd(kind, h, out, X=30.0, L=None):
    t0 = time.time()
    d = schw_data(h, X, L=L) if kind == "schw" else roberts_data(h, X)
    cr, thr, info, first_j, res = evolve_read(d)
    cl = classify(cr, thr, make_ctx(info, first_j))
    info = save_run(out, cr, thr, info, first_j, dict(kind=kind, X=X, L=getattr(d, "L", None), cls=cl["cls"], secs=round(time.time() - t0, 1)))
    print(json.dumps(jd(dict(cls=cl, maxrss_MB=info["maxrss_MB"], secs=info["secs"]))), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# synthetic crossing tables for the classifier (PC)
# --------------------------------------------------------------------------------------------------------------------
def table(h, X, segs, default=+0.3, blips=(), xm=None):
    """Crossings at every column of step h from x+ = 0.5 to X - h, r_- = default except on segs [(a, b, value)]; blips [(x, value)]; x- = xm(x+) or x+."""
    ii = np.arange(int(0.5 / h), int(round(X / h)))
    xp = ii * h
    rm = np.full(len(xp), default)
    for a, bb, v in segs:
        rm[(xp >= a) & (xp <= bb)] = v
    for x, v in blips:
        rm[np.argmin(np.abs(xp - x))] = v
    xm = xp.copy() if xm is None else xm(xp)
    return dict(i=ii, xp=xp, rm=rm, r=np.ones(len(xp)), F=np.ones(len(xp)), xm=xm)


def throat_tab(h, X, slope):
    t = np.arange(10, int(round(X / h)) * 2) * h / SQ2 * 1.0
    r = 1.0 + slope * t
    xp = t / SQ2
    return dict(t=t, l=0 * t, r=r, f=0 * t, xp=xp, xm=xp, s=t)


def syn_ctx(h, X=30.0, dead_cells=None, cr=None):
    """A context for a synthetic table: no dead node, or dead nodes `dead_cells` cells above the last crossing."""
    ctx = dict(X=X, h=h, top=X, x0m=0.0, n_dead=0, fj=None)
    if dead_cells is not None:
        k = int(np.argmax(cr["xp"]))
        fj = np.full(int(round(X / h)) + 1, -1)
        j = int(round(cr["xm"][k] / h))
        fj[int(cr["i"][k]):] = j + dead_cells
        ctx.update(n_dead=1, fj=fj)
    return ctx


def cls_cases():
    X = 30.0
    out = []
    for h in (0.01, 0.005):
        grow, flat = throat_tab(h, X, 0.05), throat_tab(h, X, -0.05)
        cx = syn_ctx(h)

        t9 = table(h, 9.0, [(3.6, 5.0, -0.1)], xm=lambda x: np.where(x > 8.5, 30.0 - 2 * h - (9.0 - x) * 3.0, x))      # leaves through the top at 9
        t20 = table(h, 20.0, [(3.6, 5.0, -0.1)])
        t20t = table(h, 20.0, [(3.6, 99, -0.2)])
        t20d = table(h, 20.0, [(3.6, 99, -0.2)])
        t9d = table(h, 9.0, [(3.6, 5.0, -0.1)])
        out += [
            ("LT: trapped 3.6 to the end", table(h, X, [(3.6, 99, -0.2)]), grow, cx, "LT"),
            ("ET: one stretch 3.6-5.0, then positive, throat grows", table(h, X, [(3.6, 5.0, -0.1)]), grow, cx, "ET"),
            ("ET: no stretch at all, throat grows", table(h, X, []), grow, cx, "ET"),
            ("U: one stretch then positive, throat shrinks", table(h, X, [(3.6, 5.0, -0.1)]), flat, cx, "U"),
            ("RC: second stretch 12-15", table(h, X, [(3.6, 5.0, -0.1), (12, 15, -0.2)]), grow, cx, "RC"),
            ("RC: second stretch 12 to the end", table(h, X, [(3.6, 5.0, -0.1), (12, 99, -0.2)]), grow, cx, "RC"),
            ("U: a one-column blip at 20 is not a stretch (not RC), but r_- is not positive on every crossing", table(h, X, [(3.6, 5.0, -0.1)], blips=[(20.0, -0.5)]), grow, cx, "U"),
            ("ET: a gap of 0.3 does not split the stretch", table(h, X, [(3.6, 4.0, -0.1), (4.3, 5.0, -0.1)]), grow, cx, "ET"),
            ("U: r_- dips below 0 after the stretch (-1e-4 is not a stretch)", table(h, X, [(3.6, 5.0, -0.1), (10.0, 10.3, -1e-4)]), grow, cx, "U"),
            ("ET: crossings end at 20 with none beyond (r_+ > 0 there), throat grows", t20, grow, cx, "ET"),
            ("U: trapped to the last crossing at 20, none beyond (the information ends)", t20t, grow, cx, "U"),
            ("U: trapped to the last crossing at 20, dead nodes 2 cells above (the information ends)", t20d, grow, syn_ctx(h, X, 2, t20d), "U"),
            ("U: crossings end at 9 with dead nodes 3 cells above, throat grows (dead cells end the information)", t9d, grow, syn_ctx(h, X, 3, t9d), "U"),
            ("ET: crossings end at 9 with dead nodes 40 cells above (not the cause)", t9d, grow, syn_ctx(h, X, 40, t9d), "ET"),
            ("ET: the curve leaves through the top at 9, throat grows", t9, grow, cx, "ET"),
            ("U: the throat series ends at 15", table(h, X, [(3.6, 5.0, -0.1)]), throat_tab(h, 15.0, 0.05), cx, "U"),
        ]
    return out


def cls_test_cmd():
    bad = []
    for name, cr, thr, cx, want in cls_cases():
        got = classify(cr, thr, cx)["cls"]
        ok = got == want
        print(f"  [{'pass' if ok else 'FAIL'}] {name}: want {want}, got {got}", flush=True)
        if not ok:
            bad.append(name)
    # the stretch ends are read to a column
    cr = table(0.005, 30.0, [(3.6, 5.0, -0.1)])
    st = stretches(cr["xp"], cr["rm"])
    ok = len(st) == 1 and abs(st[0][0] - 3.6) <= 0.005 and abs(st[0][1] - 5.0) <= 0.005
    print(f"  [{'pass' if ok else 'FAIL'}] stretch ends {st} against (3.6, 5.0) within one column", flush=True)
    if not ok:
        bad.append("ends")
    print(f"PC: {len(bad)} failed; mutation {MUT}")
    return 1 if bad else 0


# --------------------------------------------------------------------------------------------------------------------
# data and throat identities
# --------------------------------------------------------------------------------------------------------------------
def data_id_cmd(B, h):
    """My data against settled_mass_g.run_real_g's `data` (what ind287.py reads), the common nodes bit for bit."""
    ps, _ = pstar(B, h)
    b.MUT = "b_offset" if mut("family_B") else None
    b.set_family("G", B)
    try:
        r = b.g.run_real_g(h, DELTA, ps)
    except RuntimeError as e:
        print(f"D1 FAIL: run_real_g refused the member: {e}; mutation {MUT}")
        return 1
    d0 = r["data"]
    d1 = member_data(B, h, "m", X=30.0)
    n = d0.N
    same = bool(np.array_equal(d0.Sp, d1.Sp[:, :n + 1]) and np.array_equal(d0.Sm, d1.Sm[:, :n + 1]))
    print(f"D1 {'pass' if same else 'FAIL'} B {B:g} h {h:g}: run_real_g N = {n}, mine N = {d1.N}; the common {n + 1} nodes of both rays equal bit for bit: {same}; A mine {d1.A!r}")
    print(f"   run_real_g point: fate {r['point']['fate']} cell (j, i) = ({r['point']['j']}, {r['point']['i']}); up: fate {r['up']['fate']}")
    return 0 if same else 1


def throat_id_cmd():
    """The throat reader against dn.throat_min on the stored result and against throat_locus.sweep (rect=True) on #287's member at h = 0.02, X = 15."""
    import throat_locus as tl
    B, h, X = 0.2, 0.02, 15.0
    d = member_data(B, h, "m", X)
    res = dn.evolve(d, store=True, stop=False, rcut=0.05, fcut=25.0)
    mine = read_throat(res.G, res.dead, h, 0.0, 0.0)
    ref = dn.throat_min(res)
    L = tl.sweep(d, rect=True, stop=False, fcut=25.0)
    n1 = len(mine["t"])
    e1 = float(np.max(np.abs(np.column_stack([mine["t"], mine["r"], mine["l"]]) - ref))) if len(ref) == n1 else float("inf")
    ok2 = len(L["t"]) == n1
    e2 = float(max(np.max(np.abs(L["t"] - mine["t"])), np.max(np.abs(L["r"] - mine["r"])), np.max(np.abs(L["l"] - mine["l"]))) if ok2 and n1 else float("inf"))
    e3 = float(np.max(np.abs(L["f"] - mine["f"]))) if ok2 and n1 else float("inf")
    print(f"TH1 B {B:g} h {h:g} X {X:g}: throat slices mine {n1}, dn.throat_min {len(ref)}, throat_locus.sweep {len(L['t'])}; max |difference| (t, r, l) "
          f"vs dn.throat_min {e1:.2e}, vs sweep {e2:.2e}, f vs sweep {e3:.2e}")
    ok = (len(ref) == n1) and ok2 and e1 <= 1e-12 and e2 <= 1e-12 and e3 <= 1e-12 and n1 > 100
    # TH2: the same evolution with a block of nodes marked dead afterwards: the slices through them are skipped by both readers
    d = member_data(B, h, "m", 8.0)
    res = dn.evolve(d, store=True, stop=False, rcut=0.05, fcut=1e300)
    res.dead[260:270, 180:200] = 1
    mine = read_throat(res.G, res.dead, h, 0.0, 0.0)
    ref = dn.throat_min(res)
    full = dn.throat_min(dn.evolve(d, store=True, stop=False, rcut=0.05, fcut=1e300))
    e = float(np.max(np.abs(np.column_stack([mine["t"], mine["r"], mine["l"]]) - ref))) if len(ref) == len(mine["t"]) and len(ref) else float("inf")
    ok2 = len(ref) == len(mine["t"]) and e <= 1e-12 and 0 < len(ref) < len(full)
    print(f"TH2 B {B:g} h {h:g} X 8, nodes [260:270, 180:200] marked dead: throat slices mine {len(mine['t'])}, dn.throat_min {len(ref)}, none dead {len(full)}; "
          f"max |difference| {e:.2e}")
    print(f"TH1: {'pass' if ok and ok2 else 'FAIL'}; mutation {MUT}")
    return 0 if ok and ok2 else 1


# --------------------------------------------------------------------------------------------------------------------
# analyze
# --------------------------------------------------------------------------------------------------------------------
BS = (0.175, 0.2)
HS = (0.01, 0.005)
PH = (0.01, 0.005)
SIDES = ("m", "p")
results = []
PL = dict(thr_rel=2e-2, thr_x=1.5, rel_rm=2e-3, rel_r=2e-3, dxm=0.25, rob_rel={0.01: 1e-2, 0.005: 3e-3}, rob_order=(3.0, 5.0), dead_cells=3)


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def run_dir(raw, B, h, side):
    return os.path.join(raw, "runs", f"G_B{B:g}_h{h:g}_{side}")


def stretch_ends(xp, rm):
    t = (xp > CLS["xmin"]) & (rm < -CLS["bar"])
    return (float(xp[t].min()), float(xp[t].max())) if t.any() else (None, None)


def info_end(cr, info, first_j, h):
    """Cause of a crossing list that ends before the grid: cells between the last crossing and the first dead node of its column (None: no dead node)."""
    if len(cr["xp"]) == 0:
        return dict(cells=None)
    k = int(np.argmax(cr["xp"]))
    i = int(cr["i"][k])
    j = int(round((cr["xm"][k] - info["x0m"]) / h))
    fj = int(first_j[i]) if first_j is not None and 0 <= i < len(first_j) else -1
    return dict(i=i, xp=float(cr["xp"][k]), xm=float(cr["xm"][k]), cells=(fj - j if fj >= 0 else None))


ROBERR = {}


def throat_cross(thr, tscale=1.0):
    """First t (times tscale; a mutation hook) at which the throat radius exceeds PL.thr_x, interpolated linearly; None if it never does."""
    r = thr["r"]
    k = np.where(r > PL["thr_x"])[0]
    if len(k) == 0:
        return None
    k = int(k[0])
    if k == 0:
        return float(thr["t"][0]) * tscale
    t0, t1, r0, r1 = thr["t"][k - 1], thr["t"][k], r[k - 1], r[k]
    return float(t0 + (PL["thr_x"] - r0) / (r1 - r0) * (t1 - t0)) * tscale


def planted_checks(raw):
    """P1 to P5 on the stored planted runs raw/planted/<name>_h<h> (same reader, same dn.evolve)."""
    X = 30.0
    for h in PH:
        d = os.path.join(raw, "planted", f"schwL4_h{h:g}")
        if os.path.exists(os.path.join(d, "run.json")):
            cr, thr, info = load_run(d)
            cl = classify(cr, thr, make_ctx(info, np.load(os.path.join(d, "dead_first_j.npy"))))
            check("P1", f"planted Schwarzschild (r_h = 4, exact, x+ to 30) at h = {h:g}: lasting trapped region", cl["cls"] == "LT", f"class {cl['cls']}, X_end {cl['X_end']}, stretches {cl['stretches']}")
            L, V0, xh = info["L"], SCHW["V0"], SCHW["xh"]
            m = cr["xp"] > CLS["xmin"]
            ex = -(V0 + cr["xp"][m] / L)
            e1 = float(np.max(np.abs(cr["rm"][m] - ex) / np.abs(ex))) if m.any() else float("inf")
            e2 = float(np.max(np.abs(cr["r"][m] - L)) / L) if m.any() else float("inf")
            e3 = float(np.max(np.abs(cr["xm"][m] - xh))) / h if m.any() else float("inf")
            check("P2", f"planted Schwarzschild h = {h:g}: r_-, r and x- on the crossings against the exact horizon (bars {PL['rel_rm']:g}, {PL['rel_r']:g}, {PL['dxm']:g} h)",
                  e1 <= PL["rel_rm"] and e2 <= PL["rel_r"] and e3 <= PL["dxm"], f"max rel r_- {e1:.2e}, rel r {e2:.2e}, |x- - xh|/h {e3:.3f}")
        d = os.path.join(raw, "planted", f"roberts_h{h:g}")
        if os.path.exists(os.path.join(d, "run.json")):
            cr, thr, info = load_run(d)
            cl = classify(cr, thr, make_ctx(info, np.load(os.path.join(d, "dead_first_j.npy"))))
            check("P3", f"planted Roberts (exact, r_- = const > 0 on r_+ = 0) at h = {h:g}: expanding throat", cl["cls"] == "ET", f"class {cl['cls']}, reason {cl['reason']}")
            a = ROB["a"]
            ex = math.sqrt(4 * a * a - 1) / (2 * math.sqrt(a))
            m = cr["xp"] > CLS["xmin"]
            e = float(np.max(np.abs(cr["rm"][m] - ex)) / ex) if m.any() else float("inf")
            ROBERR[h] = e
            check("P3b", f"planted Roberts h = {h:g}: r_- on the crossings = sqrt(4a^2 - 1)/(2 sqrt a) = {ex:.6f} (bar {PL['rob_rel'][h]:g})", e <= PL["rob_rel"][h], f"max rel {e:.2e}")
    if len(ROBERR) == 2:
        q = ROBERR[0.01] / ROBERR[0.005]
        check("P3c", f"planted Roberts: the error ratio h = 0.01 to 0.005 is that of second order (bar {PL['rob_order'][0]:g} to {PL['rob_order'][1]:g})", PL["rob_order"][0] <= q <= PL["rob_order"][1], f"ratio {q:.2f}")
    d = os.path.join(raw, "planted", "schwL1_h0.01")
    if os.path.exists(os.path.join(d, "run.json")):
        cr, thr, info = load_run(d)
        fj = np.load(os.path.join(d, "dead_first_j.npy"))
        cl = classify(cr, thr, make_ctx(info, fj))
        ie = info_end(cr, info, fj, info["h"])
        ok = cl["cls"] == "U" and cl["end"] == "dead" and cl["X_end"] < X - 1
        check("P4", f"planted Schwarzschild r_h = 1 at h = 0.01: the crossings end before x+ = 30 with a dead node within {PL['dead_cells']} cells (the information end)", ok,
              f"class {cl['cls']}, X_end {cl['X_end']}, end {cl['end']}, cells to the first dead node {ie['cells']}")


def table_cmd(S):
    print("  B      h       side  class  stretches (x+)                       X_end    r_- after (min)   r_- at X_end  throat: slope, r_min -> r_end (t)        dead cells")
    for B in BS:
        for side in SIDES:
            for h in HS:
                k = (B, h, side)
                if k not in S:
                    continue
                cl, info = S[k]["cls"], S[k]["info"]
                st = ", ".join(f"{a:.3f}-{c:.3f}" for a, c in cl["stretches"]) or "none"
                tw = cl["throat"]
                ts = (f"{tw['slope']:+.3e}, {tw['r_start']:.4f} -> {tw['r_end']:.4f} ({tw['t_start']:.1f}-{tw['t_end']:.1f})" if tw else "none")
                ra = f"{cl['rm_after_min']:+.4f}" if cl["rm_after_min"] is not None else "n/a"
                dd = info["dead"]
                dstr = f"{dd['n_dead']} ({dd['frac_dead']:.2%})" + (f", first at x+ {dd['first_row']['xp']:.3f} x- {dd['first_row']['xm']:.3f}" if dd["first_row"] else "")
                xe = f"{cl['X_end']:.3f}" if cl["X_end"] is not None else "n/a"
                re_ = f"{cl['rm_end']:+.4f}" if cl["rm_end"] is not None else "n/a"
                print(f"  {B:<6g} {h:<7g} {side:<5} {cl['cls']:<6} {st:<36} {xe:<8} {ra:<17} {re_:<12} {ts:<42} {dstr}" +
                      (f"   [{cl['reason']}]" if cl["reason"] else ""))


def analyze_cmd(raw, bs=None, hs=None, planted=True):
    global results, BS, HS
    results = []
    if bs:
        BS = tuple(bs)
    if hs:
        HS = tuple(hs)
    print(f"settled_mass_prompt_late.py analyze {raw}: numpy {np.__version__}, B {BS}, h {HS}, mutation {MUT}")
    if planted:
        planted_checks(raw)
    S = {}
    for B in BS:
        for h in HS:
            for side in SIDES:
                d = run_dir(raw, B, h, side)
                if not os.path.exists(os.path.join(d, "run.json")):
                    continue
                cr, thr, info = load_run(d)
                fj = np.load(os.path.join(d, "dead_first_j.npy"))
                S[(B, h, side)] = dict(cr=cr, thr=thr, info=info, fj=fj, cls=classify(cr, thr, make_ctx(info, fj)))
    table_cmd(S)
    for k, v in S.items():
        want = "collapse" if k[2] == "m" else "expand"
        got = list(v["info"]["events"].keys())
        check("E1", f"B {k[0]:g} h {k[1]:g} side {k[2]}: the first event is {want}", got == [want], f"events {v['info']['events']}")
        if v["cls"]["end"] != "reaches":
            ie = info_end(v["cr"], v["info"], v["fj"], k[1])
            print(f"   crossings end: B {k[0]:g} h {k[1]:g} side {k[2]}: {v['cls']['end']}; last crossing x+ {ie.get('xp')}, x- {ie.get('xm')}, "
                  f"cells to the first dead node in its column {ie['cells']}")
    for B in BS:
        for h in HS:
            k = (B, h, "m")
            if k not in S:
                continue
            z = np.load(os.path.join(I287, f"G_B{B:g}_h{h:g}", "zeros.npz"))
            s_map, s_me = stretch_ends(z["xp"], z["rm"]), stretch_ends(S[k]["cr"]["xp"], S[k]["cr"]["rm"])
            ok1 = None not in s_me and all(abs(a - c) <= 2 * h + 0.01 * c for a, c in zip(s_me, s_map))
            check("C1", f"B {B:g} h {h:g}: the first trapped stretch against #287's map (bar 2h + 1 %)", ok1, f"mine {s_me}, map {tuple(round(x, 4) for x in s_map)}")
            xp, rm = S[k]["cr"]["xp"], S[k]["cr"]["rm"]
            aft = (xp >= (s_me[1] or 0) + 0.5) & (xp <= 8.0)
            ok2 = bool(aft.any() and (rm[aft] > 0).all())
            check("C2", f"B {B:g} h {h:g}: r_- > 0 on every crossing from the stretch's end + 0.5 to x+ = 8", ok2,
                  f"min {rm[aft].min() if aft.any() else float('nan'):+.4f} over {aft.sum()} crossings")
    for B in BS:
        for side in SIDES:
            if (B, HS[0], side) in S and (B, HS[1], side) in S:
                a, b2 = S[(B, HS[0], side)], S[(B, HS[1], side)]
                c1, c2 = a["cls"], b2["cls"]
                if MUT == "ha_cls":
                    global_mut, globals()["MUT"] = MUT, "cls_sign"
                    c2 = classify(b2["cr"], b2["thr"], make_ctx(b2["info"], b2["fj"]))
                    globals()["MUT"] = global_mut
                check("HA1", f"B {B:g} side {side}: the class at h = {HS[0]:g} and {HS[1]:g}", c1["cls"] == c2["cls"], f"{c1['cls']} and {c2['cls']}")
                if c1["cls"] == c2["cls"] and len(c1["stretches"]) == len(c2["stretches"]):
                    sh = 1.03 if MUT == "ha_shift" else 1.0
                    dev = [abs(x * sh - y) / max(0.02 * abs(y), 0.03) for s1, s2 in zip(c1["stretches"], c2["stretches"]) for x, y in zip(s1, s2)]
                    check("HA2", f"B {B:g} side {side}: the stretch ends at h = {HS[0]:g} against {HS[1]:g} (bar max(2 %, 0.03))", all(v <= 1 for v in dev),
                          f"largest {max(dev) if dev else 0:.2f} of the bar; stretches {c1['stretches']} and {c2['stretches']}")
                else:
                    check("HA2", f"B {B:g} side {side}: the stretch ends agree", False, "the classes or the number of stretches differ")
                if c1["X_end"] is None or c2["X_end"] is None:
                    check("HA3", f"B {B:g} side {side}: the end of the crossings exists at both h", False, f"X_end {c1['X_end']} and {c2['X_end']}")
                elif c1["end"] == c2["end"] and c1["end"] != "reaches":
                    xa, xb = c1["X_end"] * (1.03 if MUT == "ha_shift" else 1.0), c2["X_end"]
                    check("HA3", f"B {B:g} side {side}: the end of the crossings ({c1['end']}) at h = {HS[0]:g} against {HS[1]:g} (bar max(2 %, 0.1))",
                          abs(xa - xb) <= max(0.02 * xb, 0.1), f"x+ {xa:.3f} and {xb:.3f}")
                elif c1["end"] != c2["end"]:
                    check("HA3", f"B {B:g} side {side}: the end of the crossings has the same cause at both h", False, f"{c1['end']} and {c2['end']}")
    for B in BS:
        for side in SIDES:
            if (B, HS[0], side) in S and (B, HS[1], side) in S:
                ta, tb = S[(B, HS[0], side)]["thr"], S[(B, HS[1], side)]["thr"]
                if len(ta["t"]) < 2 or len(tb["t"]) < 2:
                    check("HA4", f"B {B:g} side {side}: the throat series exists at both h", False, f"slices {len(ta['t'])} and {len(tb['t'])}")
                    continue
                sh = 1.03 if MUT == "ha_shift" else 1.0
                tc = min(ta["t"][-1], tb["t"][-1])
                ra, rb = float(np.interp(tc, ta["t"], ta["r"])) * sh, float(np.interp(tc, tb["t"], tb["r"]))
                check("HA4", f"B {B:g} side {side}: the throat radius at the last common t = {tc:.2f}, h = {HS[0]:g} against {HS[1]:g} (bar {PL['thr_rel']:g} relative)",
                      abs(ra - rb) <= PL["thr_rel"] * abs(rb), f"{ra:.5f} and {rb:.5f}, relative {abs(ra - rb) / abs(rb):.2e}")
                xa, xb = throat_cross(ta, sh), throat_cross(tb, 1.0)
                same = (xa is None) == (xb is None) and (xa is None or abs(xa - xb) <= max(0.02 * xb, 0.1))
                check("HA5", f"B {B:g} side {side}: the t at which the throat radius first exceeds {PL['thr_x']:g} agrees (bar max(2 %, 0.1)), or is absent at both", same,
                      f"{xa} and {xb}")
    bad = [r for r in results if not r[1] and r[2]]
    print(f"\n{len(results)} checks, failed {[r[0] for r in bad]}; mutation {MUT}")
    return 1 if bad else 0


def depth_cmd(Bs, hs, X=10.0, tol=1e-2):
    """Post hoc (not in the README's declared table): the depth of the trapped region against dn's event tolerance, per side.
    q = min over alive cells of max(r_+, r_-) (cell-centred, as dn.cell_fields); dn's collapse event needs q < -tol."""
    tl = tol * (1.05 if mut("tol_off") else 1.0)
    ok_all = True
    print("  B      h       side  q = min max(r_+, r_-)   q + tol      cell x+, x-     trapped cells   cells < -tol   dn events    predicted")
    for B in Bs:
        for h in hs:
            for side in ("m", "p"):
                d = member_data(B, h, side, X=X)
                res = dn.evolve(d, store=True, stop=False, rcut=0.05, fcut=1e300)
                c, up, um, alive = dn.cell_fields(res)
                q = np.where(alive, np.maximum(up[0], um[0]), np.inf)
                k = np.unravel_index(np.argmin(q), q.shape)
                qmin = float(q[k])
                ntr = int(np.sum(alive & (up[0] < 0) & (um[0] < 0)))
                ntol = int(np.sum(alive & (up[0] < -tl) & (um[0] < -tl)))
                ev = sorted(res.events)
                pred = "collapse" if qmin < -tl else "no collapse"
                xp, xm = d.x0p + (k[0] + 0.5) * h, d.x0m + (k[1] + 0.5) * h
                want = (side == "m")
                got = ("collapse" in ev)
                ok = (pred == "collapse") == got and got == want
                ok_all &= ok
                print(f"  {B:<6g} {h:<7g} {side:<5} {qmin:+.9f}         {qmin + tol:+.3e}   {xp:5.2f}, {xm:5.2f}   {ntr:<15d} {ntol:<14d} {','.join(ev):<12} {pred}  [{'pass' if ok else 'FAIL'}]", flush=True)
    print(f"DP: dn's collapse event equals q < -tol on every side, and side m collapses, side p does not: {'pass' if ok_all else 'FAIL'}; mutation {MUT}")
    return 0 if ok_all else 1


def sides_cmd(raw, Bs, hs):
    """Post hoc: how far the stored tables of side m and side p differ (same columns, same h), against the h-to-h difference of side m
    read by the same code (r_- on r_+ = 0 interpolated on a common x+ grid over [2, 9], where the curve is a single-valued graph)."""
    print("  B      h       max|dx-|      max|dr|      max|dr_-|     max|de^-f|    throat max|dr|   columns equal")
    for B in Bs:
        for h in hs:
            cm, tm, _ = load_run(run_dir(raw, B, h, "m"))
            cp, tp, _ = load_run(run_dir(raw, B, h, "p"))
            n = min(len(cm["i"]), len(cp["i"]))
            same = bool(len(cm["i"]) == len(cp["i"]) and np.array_equal(cm["i"], cp["i"]))
            f = lambda k: float(np.max(np.abs(cm[k][:n] - cp[k][:n])))
            nt = min(len(tm["r"]), len(tp["r"]))
            print(f"  {B:<6g} {h:<7g} {f('xm'):.3e}    {f('r'):.3e}    {f('rm'):.3e}    {f('F'):.3e}    {float(np.max(np.abs(tm['r'][:nt] - tp['r'][:nt]))):.3e}        {same}")
    print("  control, side m, h = 0.01 against 0.005 (r_- on r_+ = 0, x+ in [2, 9]):")
    xg = np.linspace(2.0, 9.0, 701)
    for B in Bs:
        a, _, _ = load_run(run_dir(raw, B, hs[0], "m"))
        c, _, _ = load_run(run_dir(raw, B, hs[-1], "m"))
        oa, oc = np.argsort(a["xp"], kind="stable"), np.argsort(c["xp"], kind="stable")
        ya = np.interp(xg, a["xp"][oa], a["rm"][oa])
        yc = np.interp(xg, c["xp"][oc], c["rm"][oc])
        print(f"  {B:<6g} max|dr_-| between h = {hs[0]:g} and {hs[-1]:g}: {float(np.max(np.abs(ya - yc))):.3e}")
    return 0


def main():
    global MUT
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    b.MUT = None
    if cmd == "run":
        run_cmd(float(o["B"]), float(o["h"]), o["side"], o["out"], float(o.get("X", 30.0)), float(o.get("fcut", 1e300)))
    elif cmd == "planted":
        planted_cmd(o["kind"], float(o["h"]), o["out"], float(o.get("X", 30.0)), float(o["L"]) if "L" in o else None)
    elif cmd == "cls_test":
        sys.exit(cls_test_cmd())
    elif cmd == "data_id":
        sys.exit(data_id_cmd(float(o["B"]), float(o["h"])))
    elif cmd == "throat_id":
        sys.exit(throat_id_cmd())
    elif cmd == "sides":
        sys.exit(sides_cmd(o["raw"], [float(v) for v in o["bs"].split(",")], [float(v) for v in o["hs"].split(",")]))
    elif cmd == "depth":
        sys.exit(depth_cmd([float(v) for v in o["bs"].split(",")], [float(v) for v in o["hs"].split(",")], float(o.get("X", 10.0))))
    elif cmd == "analyze":
        sys.exit(analyze_cmd(o["raw"], [float(v) for v in o["bs"].split(",")] if "bs" in o else None, [float(v) for v in o["hs"].split(",")] if "hs" in o else None,
                             "noplanted" not in o))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
