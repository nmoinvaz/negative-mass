#!/usr/bin/env python3
"""The trapped region's radius and mass below the ET edge of family G (#396): is there a mass gap?

    python3 settled_mass_prompt_gap.py planted  [--h=0.01] [--out=DIR] [--mutate=NAME]       planted Schwarzschild, synthetic tables and series (no stored data)
    python3 settled_mass_prompt_gap.py read     --raw=ROOT --B=0.175 --h=0.01 --X=30 [--limit=N] [--stop_wall=S] [--fill] [--As=a,b]   re-evolve and read the points below the edge
    python3 settled_mass_prompt_gap.py analyze  --raw=ROOT [--mutate=NAME] [--noplanted]    checks and the verdict from the stored series
    python3 settled_mass_prompt_gap.py table    --raw=ROOT                                  the series tables (post hoc, no checks)

Member and labels: #382's (`settled_mass_prompt_fate`, family G of #287, D = 4, a = 1, dn.evolve on [0, X]^2, labels ET, RC, LTd, LT, U; imported, read only), whose
reader is #381's (`settled_mass_prompt_late`). Added here: the profile of the apparent horizon r_AH(x+) on the *last* trapped stretch of a point (the crossings of
#381's reader with r_- below -1e-3, the outermost one per column), its radius at the start, its maximum and its end, M = r_AH / 2 (r_+ = 0, D = 4), the distance to the
ET edge, and the test of M against the distance. Rules, bars and mutations are in the raw README (I396-mac), written before any record of record was read.
"""
import gc
import glob
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_fate as F                      # noqa: E402

pl, np = F.pl, F.np
MUT = None
RAWROOT = pl.RAWROOT
EXTRA = [x for x in os.environ.get("PROMPT_GAP_EXTRA", "").split(",") if x]   # #470: raw folders (under RAWROOT) whose fine edges and points come first
jd = pl.jd

# declared constants (raw README)
DEC = dict(es_min=2.0,            # a point enters the series at distance >= es_min bracket widths from the edge
           d_floor=1e-13,         # and at distance >= d_floor (#394: below 1e-13 the stretch-start law fails and ET and RC labels interleave; those points are read, reported apart)
           dmax=1e-2,             # and at distance <= dmax in A
           min_cols=5,            # and with at least this many columns on its last stretch
           frac=0.05,             # LIMIT: (max - min) / mean of M over the last three decades <= frac
           m_floor=0.05,          # and the mean >= m_floor
           rms_pow=0.05,          # POWER: rms of ln M about the line ln a + gam ln d over the last six decades <= rms_pow
           gam_min=0.007,         # and gam >= gam_min (ln(1 + frac) / ln(1e3): the smallest exponent that 3 decades can resolve)
           rms_log=0.03,          # LOG (neither of the two): rms of (M - c - kappa ln d) / mean(M) over the last six decades <= rms_log
           per_dec=2,             # coverage: at least per_dec points in each of the six lowest decades above the smallest distance
           span=6.0,              # and a span of at least this many decades
           h_agree=0.05,          # the limits at the two h agree to this fraction
           rel_r=2e-3)            # planted Schwarzschild: r_AH within this fraction of r_h (#381's bar)
SERIES_BS = (0.175, 0.2)
STALL_B = 0.155
HS = (0.01, 0.005)


def mut(name):
    return MUT == name


def bar_r(h, x, L):
    """Bar on |r_AH / r_h - 1| at x+ = x in planted Schwarzschild: 0.5 (h x / L^2)^2 + 2e-4. Development on the planted solution (r_h = 1, 4; h = 0.02, 0.01, 0.005)
    gave max errors 0.3 (h x / L^2)^2 to within 30 %, an O(h^2) error that grows with x+ and with the nearness to the singularity (not real data)."""
    return 0.5 * (h * np.asarray(x, float) / L ** 2) ** 2 + 2e-4


# --------------------------------------------------------------------------------------------------------------------
# the reading of the last trapped stretch
# --------------------------------------------------------------------------------------------------------------------
def profile(cr, c=None):
    """The last trapped stretch (#381's `stretches`: runs of x+ with a crossing r_- < -bar after x+ = 2, gaps <= 0.5 merged, length >= 0.1) and r_AH on it: per column
    the crossing with the largest r among those with r_- < -bar (the outermost trapped boundary), with the number of such crossings in the column."""
    c = c or pl.CLS
    xp, rm, r, ii = cr["xp"], cr["rm"], cr["r"], cr["i"]
    st = pl.stretches(xp, rm, c)
    if not st:
        return None
    lo, hi = st[0] if mut("first_stretch") else st[-1]
    sg = -1.0 if pl.mut("cls_sign") else 1.0
    sel = (xp >= lo - 1e-9) & (xp <= hi + 1e-9) & (sg * rm < -c["bar"])
    if not sel.any():
        return None
    i_, x_, r_, m_ = ii[sel], xp[sel], r[sel], rm[sel]
    o = np.lexsort((r_ if mut("mult_min") else -r_, i_))
    i_, x_, r_, m_ = i_[o], x_[o], r_[o], m_[o]
    first = np.r_[True, i_[1:] != i_[:-1]]
    cnt = np.diff(np.r_[np.nonzero(first)[0], len(i_)])
    return dict(i=i_[first], x=x_[first], r=r_[first], rm=m_[first], mult=cnt, lo=float(lo), hi=float(hi), nst=len(st))


def quantities(P):
    """r_AH at the start, its maximum and at the end of the stretch, with M = r_AH / 2."""
    r, x = P["r"], P["x"]
    k = 1.0 if mut("m_full") else 0.5
    rs, re = float(r[0]), float(r[-1])
    if mut("se_swap"):
        rs, re = re, rs
    kmax = int(np.argmax(r))
    rx = float(r.mean()) if mut("max_mean") else float(r[kmax])
    return dict(x_start=float(x[0]), x_end=float(x[-1]), x_max=float(x[kmax]), r_start=rs, r_max=rx, r_end=re, M_start=k * rs, M_max=k * rx, M_end=k * re,
                ncol=int(len(r)), nmulti=int((P["mult"] > 1).sum()), lo=P["lo"], hi=P["hi"], nst=P["nst"])


# --------------------------------------------------------------------------------------------------------------------
# the test of M against the distance
# --------------------------------------------------------------------------------------------------------------------
def fit_pow(d, m):
    """ln m = ln a + gam ln d by least squares: (gam, a, rms of the residuals in ln m). The mutation fit_lin fits m against d."""
    xv = np.asarray(d, float) if mut("fit_lin") else np.log(np.asarray(d, float))
    g, c0 = np.polyfit(xv, np.log(np.asarray(m, float)), 1)
    res = np.log(np.asarray(m, float)) - (c0 + g * xv)
    return float(g), float(math.exp(c0)), float(np.sqrt(np.mean(res ** 2)))


def fit_log(d, m):
    """m = c + kappa ln d by least squares: (kappa, c, rms of the residuals / mean m)."""
    d, m = np.asarray(d, float), np.asarray(m, float)
    k, c0 = np.polyfit(np.log(d), m, 1)
    res = m - (c0 + k * np.log(d))
    return float(k), float(c0), float(np.sqrt(np.mean(res ** 2)) / np.mean(m))


def series_test(d, m, dec=DEC):
    """LIMIT, POWER or NEITHER for M(d), d = distance to the edge (ascending after sorting). d_lo = the smallest d; the last three decades are d <= 1e3 d_lo, the last six d <= 1e6 d_lo.
    LIMIT: (max - min) / mean of M over the last three decades <= frac and the mean >= m_floor (M_gap = that mean). POWER (not LIMIT): rms of ln M about the line over the last
    six decades <= rms_pow and gam >= gam_min (M falls toward the edge). LOG (neither): M = c + kappa ln d over the last six decades, relative rms <= rms_log (kappa < 0: M rises
    toward the edge). NEITHER otherwise. Coverage: a span of >= `span` decades and >= per_dec points in each of the six lowest decades above d_lo."""
    d, m = np.asarray(d, float), np.asarray(m, float)
    o = np.argsort(d)
    d, m = d[o], m[o]
    out = dict(n=int(len(d)), outcome="none", ok_cov=False)
    if len(d) < 3:
        return out
    dlo = float(d[0])
    k = np.floor(np.log10(d / dlo) + 1e-9).astype(int)
    span = float(math.log10(d[-1] / dlo))
    nk = [int((k == q).sum()) for q in range(6)]
    wi = (k >= int(max(k)) - 2) if mut("win_first") else (k < 3)     # win_first: the three decades farthest from the edge instead of the three nearest
    W, S6 = wi, (k < 6)
    mw = m[W]
    s1 = float((mw.max() - mw.min()) / mw.mean())
    gap = float(mw.mean())
    frac = dec["frac"] * (10.0 if mut("frac_loose") else 1.0)
    g, a, rms = fit_pow(d[S6], m[S6]) if S6.sum() >= 3 else (float("nan"), float("nan"), float("nan"))
    gw, aw, rw = fit_pow(d[W], m[W]) if W.sum() >= 3 else (float("nan"), float("nan"), float("nan"))
    kap, c6, rr = fit_log(d[S6], m[S6]) if S6.sum() >= 3 else (float("nan"), float("nan"), float("nan"))
    if s1 <= frac and gap >= dec["m_floor"]:
        oc = "limit"
    elif rms <= dec["rms_pow"] and g >= dec["gam_min"]:
        oc = "power"
    elif rr <= dec["rms_log"] and not mut("log_off"):
        oc = "log"
    else:
        oc = "neither"
    imin = int(np.argmin(m))
    out.update(outcome=oc, d_lo=dlo, d_hi=float(d[-1]), span=span, per_dec=nk, ok_cov=bool(span >= dec["span"] and min(nk) >= dec["per_dec"]), s1=s1, M_gap=gap,
               gam6=g, a6=a, rms6=rms, gam3=gw, a3=aw, rms3=rw, n3=int(W.sum()), n6=int(S6.sum()), kappa6=kap, c6=c6, rrel6=rr, M_min=float(m[imin]), d_at_min=float(d[imin]))
    return out


def window_slopes(d, m, width=3.0, step=1.0):
    """Supplementary: the log-log slope in sliding windows of `width` decades from d_lo, each shifted by `step` decades (none gates)."""
    d, m = np.asarray(d, float), np.asarray(m, float)
    o = np.argsort(d)
    d, m = d[o], m[o]
    x = np.log10(d / d[0])
    rows = []
    q = 0.0
    while q + width <= x[-1] + 1e-9:
        w = (x >= q - 1e-9) & (x < q + width)
        if w.sum() >= 3:
            g, a, rms = fit_pow(d[w], m[w])
            rows.append((float(d[0] * 10 ** q), float(d[0] * 10 ** (q + width)), int(w.sum()), g, float(m[w].mean()), rms))
        q += step
    return rows


# --------------------------------------------------------------------------------------------------------------------
# the series: stored points, the edge, the distance, the inclusion rule
# --------------------------------------------------------------------------------------------------------------------
def dist_of(A, edge, ps):
    return (ps - A) if mut("dist_ps") else (edge - A)


def included(row, edge, ps, width, dec=DEC):
    """Does a read row enter the series: label RC or LTd, the last trapped stretch ends at dead cells, distance in [max(es_min widths, d_floor), dmax], >= min_cols columns."""
    d = dist_of(row["A"], edge, ps)
    why = None
    if row["label"] not in ("RC", "LTd"):
        why = "label"
    elif not mut("end_any") and row.get("end") != "dead":
        why = "end"
    elif not mut("es_off") and d < dec["es_min"] * width:
        why = "near"
    elif not mut("floor_off") and d < dec["d_floor"]:
        why = "floor"
    elif d > dec["dmax"]:
        why = "far"
    elif row.get("ncol", 0) < dec["min_cols"]:
        why = "short"
    return (why is None), why, d


def assemble(rows, edge, ps, width, key="M_max"):
    d, m, tags = [], [], []
    for r in rows:
        ok, why, dd = included(r, edge, ps, width)
        if ok:
            d.append(dd)
            m.append(r[key])
            tags.append(r.get("tag"))
    return np.array(d), np.array(m), tags


def read_json(p):
    return json.load(open(p)) if os.path.exists(p) else None


def edge_of(B, h, X):
    """(edge, width, source): the bracket's midpoint of the ET | not ET edge, the finest stored one for the grid (X, h)."""
    R = pl.RAWROOT
    for ex in EXTRA:                                       # #470: a finer edge of the grid in an extra folder (fine30's bracket, or the edge driver's record)
        p = os.path.join(R, ex, "bisect", f"X{X:g}_B{B:g}_h{h:g}_fine.json")
        if os.path.exists(p):
            j = json.load(open(p))
            return 0.5 * (j["lo"] + j["hi"]), abs(j["hi"] - j["lo"]), f"{ex} fine"
        p = os.path.join(R, ex, "edge", f"B{B:g}_h{h:g}.json")
        if os.path.exists(p) and X == 30.0:
            j = json.load(open(p))
            if j.get("status") == "ok":
                return j["edge"], j["width"], f"{ex} edge"
    if B in SERIES_BS:
        if h == 0.01:
            p = os.path.join(R, "I394-mac", "bisect", f"X{X:g}_B{B:g}_h{h:g}_fine.json")
            if os.path.exists(p):
                j = json.load(open(p))
                return 0.5 * (j["lo"] + j["hi"]), abs(j["hi"] - j["lo"]), "I394 fine"
        j = json.load(open(os.path.join(R, "I382-mac", "bisect", f"B{B:g}_h{h:g}_dn_et.json")))
        return 0.5 * (j["lo"] + j["hi"]), abs(j["hi"] - j["lo"]), "I382 et"
    j = json.load(open(os.path.join(R, "I395-mac", "edge", f"B{B:g}_h{h:g}.json")))
    return j["edge"], j["width"], "I395 edge"


def stored_rows(B, h, X):
    """Every stored point of the grid, as (source, row), most reliable source first; mutated rows and rows of another X are dropped; one row per A."""
    R = pl.RAWROOT
    cands = []
    for ex in EXTRA:                                       # #470: the extra folders' points first (fine30's X30_ file, the edge driver's file)
        cands += [(ex, os.path.join(R, ex, "points", f"X{X:g}_B{B:g}_h{h:g}.jsonl"))]
        if X == 30.0:
            cands += [(ex, os.path.join(R, ex, "points", f"B{B:g}_h{h:g}.jsonl"))]
    if X == 30.0:
        cands += [("I394", os.path.join(R, "I394-mac", "points", f"X30_B{B:g}_h{h:g}.jsonl"))]
        cands += [("I382", os.path.join(R, "I382-mac", "points", f"B{B:g}_h{h:g}.jsonl"))]
        cands += [("I395", os.path.join(R, "I395-mac", "points", f"B{B:g}_h{h:g}.jsonl"))]
    else:
        cands += [("I394", os.path.join(R, "I394-mac", "points", f"X{X:g}_B{B:g}_h{h:g}.jsonl"))]
    seen, out = set(), []
    for src, p in cands:
        if not os.path.exists(p):
            continue
        for ln in open(p):
            if not ln.strip():
                continue
            r = json.loads(ln)
            if r.get("mutation") is not None or r.get("X", 30.0) != X or r["A"] in seen:
                continue
            seen.add(r["A"])
            out.append((src, r))
    return out


def stored_run_dir(src, B, h, X, tag):
    R = pl.RAWROOT
    if src in EXTRA:                                       # #470: fine30 keeps X-prefixed run folders, the edge driver plain ones
        d = os.path.join(R, src, "runs", f"X{X:g}_B{B:g}_h{h:g}", tag)
        return d if os.path.isdir(d) else os.path.join(R, src, "runs", f"B{B:g}_h{h:g}", tag)
    if src == "I382":
        return os.path.join(R, "I382-mac", "runs", f"B{B:g}_h{h:g}", tag)
    if src == "I395":
        return os.path.join(R, "I395-mac", "runs", f"B{B:g}_h{h:g}", tag)
    return os.path.join(R, "I394-mac", "runs", f"X{X:g}_B{B:g}_h{h:g}", tag)


def series_name(B, h, X):
    return f"X{X:g}_B{B:g}_h{h:g}"


def series_path(raw, B, h, X):
    return os.path.join(raw, "series", series_name(B, h, X) + ".jsonl")


def load_series(raw, B, h, X):
    p = series_path(raw, B, h, X)
    return [json.loads(ln) for ln in open(p) if ln.strip()] if os.path.exists(p) else []


def read_point(raw, B, h, X, A, src, tag, stored_label=None, stored_st=None, edge=None, ps=None, width=None, kind="stored"):
    """Re-evolve the member at (B, h, A) on [0, X]^2, classify with #382's labels, read the last trapped stretch; write the row and the profile."""
    t0 = time.time()
    d = F.member_at(B, h, A, X)
    rec, cr, thr, info, fj = F.evaluate(d)
    del d
    gc.collect()
    row = dict(series=series_name(B, h, X), kind=kind, src=src, tag=tag, B=B, h=h, X=X, A=A, edge=edge, ps=ps, width=width, mutation=MUT,
               label=rec["label"], end=rec["end"], X_end=rec["X_end"], stretches=rec["stretches"], n_dead=rec["n_dead"], secs=round(time.time() - t0, 1),
               label_stored=stored_label, stretches_stored=stored_st, maxrss_MB=pl.maxrss_mb())
    row["dist"] = None if edge is None else dist_of(A, edge, ps)
    row["same_label"] = None if stored_label is None else bool(stored_label == rec["label"])
    row["same_stretches"] = None if stored_st is None else bool(len(stored_st) == len(rec["stretches"]) and all(abs(a - b_) < 1e-9 for s1, s2 in zip(stored_st, rec["stretches"]) for a, b_ in zip(s1, s2)))
    if cr is not None:
        sd = stored_run_dir(src, B, h, X, tag)
        if os.path.exists(os.path.join(sd, "crossings.npz")):
            sc = dict(np.load(os.path.join(sd, "crossings.npz")))
            row["bit_equal"] = bool(F.bit_equal(sc, cr))
        P = profile(cr)
        if P is not None:
            row.update(quantities(P))
            pd = os.path.join(raw, "prof", series_name(B, h, X))
            os.makedirs(pd, exist_ok=True)
            np.savez_compressed(os.path.join(pd, f"{src}_{tag}{'_' + MUT if MUT else ''}.npz"), i=P["i"], x=P["x"], r=P["r"], rm=P["rm"], mult=P["mult"])
    os.makedirs(os.path.dirname(series_path(raw, B, h, X)), exist_ok=True)
    with open(series_path(raw, B, h, X), "a") as f:
        f.write(json.dumps(jd(row)) + "\n")
        f.flush()
    print(f"  read {row['series']} {src}_{tag} A {A!r} dist {row['dist']}: {row['label']} end {row['end']} stretches {row['stretches']} "
          f"M start/max/end {row.get('M_start')}/{row.get('M_max')}/{row.get('M_end')} cols {row.get('ncol')} multi {row.get('nmulti')} in {row['secs']} s, peak {row['maxrss_MB']} MB", flush=True)
    return row


def ps_of(B, h):
    return F.pstar_any(B, h)[0]


def read_cmd(raw, B, h, X, limit=None, stop_wall=None, fill=False, As=None, edge_json=None, order="incl_first"):
    """Read the stored points below the edge that enter the series (ascending distance, the deepest and slowest first); a point already read is not run again.
    `edge_json` (development only): an edge file {edge, width} of a grid with no stored points."""
    if edge_json:
        j = json.load(open(edge_json))
        edge, width, esrc, ps = j["edge"], j["width"], "dev " + os.path.basename(edge_json), j.get("ps")
    else:
        edge, width, esrc = edge_of(B, h, X)
        try:
            ps = ps_of(B, h)
        except Exception:
            ps = None
    done = {(r["src"], r["tag"]) for r in load_series(raw, B, h, X) if r.get("mutation") is None}
    todo = []
    if As:
        for k, A in enumerate(As):
            todo.append((abs(edge - A), "dev", f"dev_{k:03d}", A, None, None, "dev"))
    elif fill:
        rows = load_series(raw, B, h, X)
        inc = [r for r in rows if r.get("mutation") is None and included(r, edge, ps, width)[0]]
        if inc:
            d_lo = min(r["dist"] for r in inc)
            have = {}
            for r in inc:
                have[int(math.floor(math.log10(r["dist"] / d_lo) + 1e-9))] = have.get(int(math.floor(math.log10(r["dist"] / d_lo) + 1e-9)), 0) + 1
            tried = {r["A"] for r in rows} | {r["A"] for _, r in stored_rows(B, h, X)}
            for q in range(6):
                need = DEC["per_dec"] - have.get(q, 0)
                for fr in (0.3, 0.55, 0.8, 0.15, 0.4, 0.65, 0.9, 0.7, 0.2, 0.45):
                    if need <= 0:
                        break
                    dd = d_lo * 10 ** (q + fr)
                    A = edge - dd
                    if A in tried or dd < max(DEC["es_min"] * width, DEC["d_floor"]):
                        continue
                    todo.append((dd, "fill", f"fill_{q}_{int(fr * 100):02d}", A, None, None, "fill"))
                    tried.add(A)
                    need -= 1
        print(f"fill: {len(todo)} new points", flush=True)
    else:
        for src, r in stored_rows(B, h, X):
            if r["label"] not in ("RC", "LTd"):
                continue
            d = dist_of(r["A"], edge, ps)
            if d < DEC["es_min"] * width or d > DEC["dmax"]:
                continue
            todo.append((d, src, r["tag"], r["A"], r["label"], r.get("stretches"), "stored"))
    todo = [t for t in todo if (t[1], t[2]) not in done]
    todo.sort(key=lambda t: t[0] if order == "asc" else (t[0] < DEC["d_floor"], t[0]))     # incl_first: the points of the verdict first, then those below the floor
    print(f"series {series_name(B, h, X)}: edge {edge!r} (width {width:.2e}, {esrc}), p*_h {ps!r}, {len(todo)} points to read (limit {limit})", flush=True)
    t0 = time.time()
    n = 0
    for d, src, tag, A, lab, st, kind in todo:
        if limit is not None and n >= limit:
            break
        if stop_wall is not None and time.time() - t0 > stop_wall:
            print(f"stop: wall {time.time() - t0:.0f} s > {stop_wall:g} s", flush=True)
            break
        read_point(raw, B, h, X, A, src, tag, lab, st, edge, ps, width, kind)
        n += 1
    print(f"read {n} points", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# planted data: synthetic tables, exact Schwarzschild, synthetic series
# --------------------------------------------------------------------------------------------------------------------
def syn_table(h, X=30.0):
    """Two trapped stretches with known r_AH: [3.6, 5.0] at r = 1.1, then [12, 15] with r 0.9 at 12, 1.3 at 13.5, 0.7 at 15 (a gap 13.0 to 13.3, an inner crossing r = 0.3 in every
    column of the second stretch, a one-column blip at 20). Expected r_AH (start, max, end) of the last stretch: (0.9, 1.3, 0.7)."""
    ii = np.arange(int(0.5 / h), int(round(X / h)))
    xp = ii * h
    rm = np.full(len(xp), 0.3)
    r = np.ones(len(xp))
    a = (xp >= 3.6 - 1e-9) & (xp <= 5.0 + 1e-9)
    rm[a], r[a] = -0.1, 1.1
    b_ = (xp >= 12.0 - 1e-9) & (xp <= 15.0 + 1e-9)
    rm[b_] = -0.2
    r[b_] = np.where(xp[b_] <= 13.5 + 1e-9, 0.9 + 0.4 * (xp[b_] - 12.0) / 1.5, 1.3 - 0.6 * (xp[b_] - 13.5) / 1.5)
    gap = (xp > 13.0 + 1e-9) & (xp < 13.3 - 1e-9)
    keep = ~gap
    rm[xp.searchsorted(20.0)] = -0.5
    cr = dict(i=ii[keep], xp=xp[keep], rm=rm[keep], r=r[keep], F=np.ones(keep.sum()), xm=xp[keep])
    inn = b_ & keep
    cr2 = dict(i=ii[inn], xp=xp[inn], rm=np.full(inn.sum(), -0.4), r=np.full(inn.sum(), 0.3), F=np.ones(inn.sum()), xm=xp[inn] - 0.5)
    return {k: np.concatenate([cr[k], cr2[k]]) for k in cr}


PH = 0.01


def planted_checks(out, h):
    res = []

    def chk(cid, text, ok, detail=""):
        res.append((cid, bool(ok)))
        print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)

    # PG1/PG2: exact Schwarzschild through dn.evolve and the same reader and profile
    for cid, L in (("PG1", 4.0), ("PG2", 1.0)):
        d = pl.schw_data(h, 30.0, L=L)
        cr, thr, info, fj, res_ = pl.evolve_read(d, log=lambda s: None)
        del res_
        P = profile(cr)
        if P is None:
            chk(cid, f"planted Schwarzschild r_h = {L:g}, h = {h:g}: a trapped stretch", False, "no stretch")
            continue
        q = quantities(P)
        bnd = lambda x: bar_r(h, x, L)                      # noqa: E731
        e = [abs(q["r_start"] / L - 1) - bnd(q["x_start"]), abs(q["r_max"] / L - 1) - bnd(q["x_max"]), abs(q["r_end"] / L - 1) - bnd(q["x_end"])]
        eM = [abs(q["M_start"] / (L / 2) - 1) - bnd(q["x_start"]), abs(q["M_max"] / (L / 2) - 1) - bnd(q["x_max"]), abs(q["M_end"] / (L / 2) - 1) - bnd(q["x_end"])]
        ev = float(np.max(np.abs(P["r"] / L - 1) - bnd(P["x"])))
        chk(cid, f"planted Schwarzschild r_h = {L:g} (exact, D = 4, h = {h:g}): r_AH at the start, maximum and end = r_h and M = r_h / 2, every column within bar_r(h, x+, r_h)",
            max(e) <= 0 and max(eM) <= 0 and ev <= 0,
            f"r start/max/end {q['r_start']:.6f}/{q['r_max']:.6f}/{q['r_end']:.6f}, M {q['M_start']:.6f}/{q['M_max']:.6f}/{q['M_end']:.6f}, "
            f"worst (|r/L - 1| - bar) {ev:+.2e} (max |r/L - 1| {float(np.max(np.abs(P['r'] / L - 1))):.2e}), stretch {P['lo']:.2f}-{P['hi']:.2f}, cols {q['ncol']}, multi {q['nmulti']}")
    # PT1: the synthetic two-stretch table with an inner crossing in every column and a gap
    for hh in (0.01, 0.005):
        cr = syn_table(hh)
        P = profile(cr)
        q = quantities(P) if P is not None else None
        want = (0.9, 1.3, 0.7)
        got = None if q is None else (q["r_start"], q["r_max"], q["r_end"])
        ok = q is not None and all(abs(a - b_) < 1e-9 for a, b_ in zip(got, want)) and abs(q["M_max"] - 0.65) < 1e-9 and abs(q["M_start"] - 0.45) < 1e-9 and abs(q["M_end"] - 0.35) < 1e-9 \
            and q["nst"] == 2 and q["nmulti"] > 0
        chk("PT1", f"synthetic table (two stretches, inner crossing r = 0.3 in every column, a gap of 0.3, h = {hh:g}): the last stretch's r_AH start/max/end = {want}, M = r/2, 2 stretches", ok,
            f"got {got}, stretches {None if q is None else q['nst']}, multi columns {None if q is None else q['nmulti']}")
    # PS: synthetic series through `series_test` and `assemble`
    rng = np.random.default_rng(396)
    d = np.logspace(-15, -2, 40)
    noise = lambda: np.exp(2e-3 * rng.standard_normal(len(d)))          # noqa: E731
    t1 = series_test(d, 0.45 * noise())
    chk("PS1", "planted plateau M = 0.45 (noise 2e-3 multiplicative) over 13 decades: LIMIT, M_gap = 0.45 within 1 %", t1["outcome"] == "limit" and abs(t1["M_gap"] / 0.45 - 1) < 1e-2,
        f"{t1['outcome']}, M_gap {t1.get('M_gap')}")
    t2 = series_test(d, 2.0 * d ** 0.1 * noise())
    chk("PS2", "planted power law M = 2 d^0.1 (noise 2e-3) over 13 decades: POWER, exponent within 0.005 and prefactor within 3 %",
        t2["outcome"] == "power" and abs(t2["gam6"] - 0.1) < 5e-3 and abs(t2["a6"] / 2.0 - 1) < 3e-2, f"{t2['outcome']}, gam {t2.get('gam6')}, a {t2.get('a6')}")
    t3 = series_test(d, (0.3 + 0.5 * d ** 0.25) * noise())
    chk("PS3", "planted plateau plus power M = 0.3 + 0.5 d^0.25 (noise 2e-3): LIMIT in the last three decades with M_gap = 0.3 within 1 %",
        t3["outcome"] == "limit" and abs(t3["M_gap"] / 0.3 - 1) < 1e-2, f"{t3['outcome']}, M_gap {t3.get('M_gap')}")
    t4 = series_test(d, (0.05 + 0.04 * np.log(d / 1e-15)) * noise())
    chk("PS4", "planted logarithm M = 0.05 + 0.04 ln(d / 1e-15) (noise 2e-3, M falls toward the edge): LOG, kappa within 1e-3 and the intercept 0.05 + 0.04 ln(1e15) within 3e-3",
        t4["outcome"] == "log" and abs(t4["kappa6"] - 0.04) < 1e-3 and abs(t4["c6"] - (0.05 + 0.04 * math.log(1e15))) < 3e-3, f"{t4['outcome']}, kappa {t4.get('kappa6')}, c {t4.get('c6')}, rms6 {t4.get('rms6')}")
    t5 = series_test(d, 0.45 * (d / 1e-15) ** -0.1 * noise())
    chk("PS5", "planted growth M = 0.45 (d / 1e-15)^-0.1 (M rises toward the edge as a power): not LIMIT, not POWER (gam < 0)", t5["outcome"] in ("log", "neither") and t5["gam6"] < 0,
        f"{t5['outcome']}, gam6 {t5.get('gam6')}")
    t8 = series_test(d, (0.5 - 0.02 * np.log(d / 1e-9)) * noise())
    chk("PS8", "planted logarithmic rise M = 0.5 - 0.02 ln(d / 1e-9) (noise 2e-3, M rises toward the edge): LOG, kappa within 5e-4 and M_min at the largest d",
        t8["outcome"] == "log" and abs(t8["kappa6"] + 0.02) < 5e-4 and t8["d_at_min"] > 1e-3, f"{t8['outcome']}, kappa {t8.get('kappa6')}, M_min {t8.get('M_min')} at {t8.get('d_at_min')}")
    ph = 2 * math.pi * np.log10(d) / 1.5
    t9 = series_test(d, 0.45 * (1 + 0.3 * np.sin(ph)) * noise())
    chk("PS9", "planted oscillation M = 0.45 (1 + 0.3 sin(2 pi log10(d) / 1.5)): NEITHER", t9["outcome"] == "neither", f"{t9['outcome']}, S1 {t9.get('s1')}, rms6 {t9.get('rms6')}, rrel6 {t9.get('rrel6')}")
    t6 = series_test(d, 2.0 * d ** 0.004 * noise())
    chk("PS6", "planted power law below the resolution, M = 2 d^0.004: LIMIT (an exponent under gam_min = 0.007 cannot be told from a plateau by three decades)", t6["outcome"] == "limit",
        f"{t6['outcome']}, S1 {t6.get('s1')}")
    t7 = series_test(d, 2.0 * d ** 0.03 * noise())
    chk("PS7", "planted weak power law M = 2 d^0.03 (noise 2e-3), spread 0.2 over the last three decades: POWER (not LIMIT), exponent within 0.005", t7["outcome"] == "power" and abs(t7["gam6"] - 0.03) < 5e-3,
        f"{t7['outcome']}, gam {t7.get('gam6')}, S1 {t7.get('s1')}")
    # PA: the rows through `assemble` (distance, the inclusion rule): a law in the true distance, junk where the rule excludes
    edge, ps, width = 0.05, 0.0505, 1e-12
    rows = []
    for k, dd in enumerate(np.logspace(-11.5, -2.3, 28)):
        rows.append(dict(tag=f"p{k}", A=edge - dd, label="RC" if dd < 1e-6 else "LTd", end="dead", ncol=50, M_max=2.0 * dd ** 0.1))
    rows += [dict(tag="n0", A=edge - 1.5 * width, label="RC", end="dead", ncol=50, M_max=99.0), dict(tag="n1", A=edge - 1e-9, label="RC", end="top", ncol=50, M_max=99.0),
             dict(tag="n2", A=edge - 1e-9 * 1.1, label="ET", end="dead", ncol=50, M_max=99.0), dict(tag="n3", A=edge - 0.5, label="LTd", end="dead", ncol=50, M_max=99.0),
             dict(tag="n4", A=edge - 1e-9 * 1.2, label="RC", end="dead", ncol=2, M_max=99.0)]
    da, ma, tg = assemble(rows, edge, ps, width)
    ta = series_test(da, ma)
    chk("PA1", "rows through `assemble` (law M = 2 d^0.1 in the true distance, five junk rows the rule excludes: inside 2 widths, end top, label ET, beyond dmax, 2 columns): 28 rows kept, POWER, "
        "exponent 0.1 within 1e-6", len(da) == 28 and ta["outcome"] == "power" and abs(ta["gam6"] - 0.1) < 1e-6, f"kept {len(da)}, {ta['outcome']}, gam {ta.get('gam6')}")
    rows2 = [dict(tag=f"q{k}", A=edge - dd, label="RC", end="dead", ncol=50, M_max=2.0 * dd ** 0.1) for k, dd in enumerate(np.logspace(-12.5, -2.3, 30))]
    rows2 += [dict(tag="f0", A=edge - 1e-14, label="RC", end="dead", ncol=50, M_max=99.0), dict(tag="f1", A=edge - 3e-16, label="RC", end="dead", ncol=50, M_max=99.0)]
    d2, m2, _ = assemble(rows2, edge, ps, 1e-16)
    t2a = series_test(d2, m2)
    chk("PA2", "rows through `assemble` with a bracket width of 1e-16 (law M = 2 d^0.1 from 3e-13, two rows at 1e-14 and 3e-16 below d_floor = 1e-13): 30 rows kept (the floor, not the bracket, "
        "cuts), POWER, exponent 0.1 within 1e-6", len(d2) == 30 and t2a["outcome"] == "power" and abs(t2a["gam6"] - 0.1) < 1e-6, f"kept {len(d2)}, {t2a['outcome']}, gam {t2a.get('gam6')}")
    ok_all = all(ok for _, ok in res)
    if out:
        os.makedirs(out, exist_ok=True)
        json.dump(jd(dict(checks=res, mutation=MUT, h=h)), open(os.path.join(out, f"planted_h{h:g}_{MUT or 'real'}.json"), "w"), indent=1)
    print(f"planted: {sum(ok for _, ok in res)} of {len(res)} checks pass" + (f", mutation {MUT}" if MUT else ""), flush=True)
    return 0 if ok_all else 1


# --------------------------------------------------------------------------------------------------------------------
# analysis of the stored series
# --------------------------------------------------------------------------------------------------------------------
GRIDS = [(0.175, 0.01, 30.0), (0.175, 0.005, 30.0), (0.2, 0.01, 30.0), (0.2, 0.005, 30.0), (0.175, 0.01, 60.0), (0.2, 0.01, 60.0),
         (0.155, 0.01, 30.0), (0.155, 0.005, 30.0)]
KEYS = ("M_max", "M_start", "M_end")


def mutated_rows(raw, B, h, X):
    """The stored rows of the series (not read under a mutation), with the analysis mutations applied (development: `synth`)."""
    rows = [dict(r) for r in load_series(raw, B, h, X) if r.get("mutation") is None]
    if not rows:
        return rows
    edge, width, esrc = edge_of(B, h, X)
    for r in rows:
        dd = edge - r["A"]
        if mut("h_shift") and h == 0.005 and "M_max" in r:
            r["M_max"] *= 1.2
        if mut("x60_shift") and X == 60.0 and "M_start" in r:
            r["M_start"] *= 1 + 1e-6
        if mut("x60_flip") and X == 60.0 and "M_max" in r:
            r["M_max"] *= 1.0 + 0.5 * math.log10(max(dd, 1e-16) / 1e-13) / 10.0
    if mut("lab_flip") and rows and rows[0].get("same_label") is not None:
        rows[0]["same_label"] = False
    if mut("drop_dec"):
        inc = sorted(edge - r["A"] for r in rows if included(r, edge, None, width)[0])
        if inc:
            rows = [r for r in rows if not (2.0 <= math.log10(max(edge - r["A"], 1e-300) / inc[0]) < 3.0)]
    return rows


def analyze_grid(raw, B, h, X):
    rows = mutated_rows(raw, B, h, X)
    if not rows:
        return None
    edge, width, esrc = edge_of(B, h, X)
    try:
        ps = ps_of(B, h)
    except Exception:
        ps = None
    out = dict(B=B, h=h, X=X, edge=edge, width=width, edge_src=esrc, ps=ps, n_read=len(rows))
    why = {}
    for r in rows:
        ok, w, _ = included(r, edge, ps, width)
        if not ok:
            why[w] = why.get(w, 0) + 1
    out["excluded"] = why
    out["fid"] = dict(n=sum(1 for r in rows if r.get("same_label") is not None), same_label=sum(1 for r in rows if r.get("same_label") is True),
                      same_stretches=sum(1 for r in rows if r.get("same_stretches") is True), n_stretch=sum(1 for r in rows if r.get("same_stretches") is not None),
                      bit_equal=sum(1 for r in rows if r.get("bit_equal") is True), n_bit=sum(1 for r in rows if r.get("bit_equal") is not None))
    out["tests"] = {}
    for key in KEYS:
        d, m, tg = assemble([dict(r, A=r["A"]) for r in rows if key in r], edge, ps, width, key)
        out["tests"][key] = series_test(d, m) if len(d) >= 3 else dict(n=int(len(d)), outcome="none", ok_cov=False)
    d, m, tg = assemble([r for r in rows if "M_max" in r], edge, ps, width, "M_max")
    o = np.argsort(d)
    out["d"], out["M_max"], out["tag"] = [float(v) for v in d[o]], [float(v) for v in m[o]], [tg[k] for k in o]
    for key in ("r_max", "r_start", "r_end", "M_start", "M_end", "x_start", "x_end", "x_max", "ncol", "nmulti", "label", "end"):
        dd, vv, _ = assemble([r for r in rows if key in r and r[key] is not None], edge, ps, width, key) if key not in ("label", "end") else (None, None, None)
        if dd is not None:
            oo = np.argsort(dd)
            out[key] = [float(v) for v in vv[oo]] if key not in ("ncol", "nmulti") else [int(v) for v in vv[oo]]
    out["label"] = [r["label"] for r in sorted([r for r in rows if "M_max" in r and included(r, edge, ps, width)[0]], key=lambda r: dist_of(r["A"], edge, ps))]
    out["slopes"] = window_slopes(d, m) if len(d) >= 6 else []
    return out


def analyze_cmd(raw, planted=True, outdir=None):
    res = dict(grids={}, checks=[])
    ck = res["checks"]

    def chk(cid, text, ok, detail=""):
        ck.append((cid, text, bool(ok), detail))
        print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)

    if planted:
        for hh in (0.01, 0.005):
            print(f"-- planted, h = {hh:g}", flush=True)
            rc = planted_checks(None, hh)
            chk(f"G0.h{hh:g}", f"the planted checks (Schwarzschild r_h = 4 and 1, synthetic table, synthetic series and rows) all pass at h = {hh:g}", rc == 0)
    for B, h, X in GRIDS:
        g = analyze_grid(raw, B, h, X)
        if g is None:
            print(f"-- no series for B {B:g} h {h:g} X {X:g}", flush=True)
            continue
        res["grids"][series_name(B, h, X)] = g
    # per-grid lines
    for name, g in res["grids"].items():
        t = g["tests"]["M_max"]
        fid = g["fid"]
        print(f"-- {name}: edge {g['edge']!r} (width {g['width']:.2e}, {g['edge_src']}), read {g['n_read']}, included {t['n']}, excluded {g['excluded']}", flush=True)
        if fid["n"]:
            chk(f"G1.{name}", "every rerun point has its stored label", fid["same_label"] == fid["n"], f"{fid['same_label']} of {fid['n']} labels, {fid['same_stretches']} of {fid['n_stretch']} stretch lists, "
                f"{fid['bit_equal']} of {fid['n_bit']} bit-equal crossings")
        if t["n"] >= 3:
            chk(f"G3.{name}", f"coverage: span >= {DEC['span']:g} decades and >= {DEC['per_dec']} points in each of the six lowest decades above d_lo", t["ok_cov"],
                f"span {t['span']:.2f}, per decade {t['per_dec']}, d_lo {t['d_lo']:.2e}, d_hi {t['d_hi']:.2e}")
    # verdict table
    print("\nverdicts on M_max (last three decades: d <= 1e3 d_lo; six decades: d <= 1e6 d_lo)", flush=True)
    print(f"{'series':26s} {'n':>3s} {'d_lo':>9s} {'S1':>7s} {'M_gap':>8s} {'gam6':>8s} {'rms6':>7s} {'kap6':>8s} {'rrel6':>7s}  outcome", flush=True)
    for name, g in res["grids"].items():
        t = g["tests"]["M_max"]
        if t["n"] < 3:
            print(f"{name:26s} {t['n']:3d}  (too few)", flush=True)
            continue
        print(f"{name:26s} {t['n']:3d} {t['d_lo']:9.2e} {t['s1']:7.3f} {t['M_gap']:8.4f} {t['gam6']:8.4f} {t['rms6']:7.4f} {t['kappa6']:8.4f} {t['rrel6']:7.4f}  {t['outcome']}"
              + ("" if t["ok_cov"] else "  (coverage not met)"), flush=True)
    # cross-checks
    G = res["grids"]
    for B in (0.175, 0.2, 0.155):
        a, b_ = G.get(series_name(B, 0.01, 30.0)), G.get(series_name(B, 0.005, 30.0))
        if a and b_ and a["tests"]["M_max"]["n"] >= 3 and b_["tests"]["M_max"]["n"] >= 3:
            ta, tb = a["tests"]["M_max"], b_["tests"]["M_max"]
            same = ta["outcome"] == tb["outcome"]
            if ta["outcome"] == "limit" and same:
                dm = abs(ta["M_gap"] - tb["M_gap"]) / (0.5 * (ta["M_gap"] + tb["M_gap"]))
                ok, det = dm <= DEC["h_agree"], f"M_gap {ta['M_gap']:.4f} (h 0.01), {tb['M_gap']:.4f} (h 0.005), rel diff {dm:.3f}"
            elif ta["outcome"] == "power" and same:
                dg = abs(ta["gam6"] - tb["gam6"])
                ok, det = dg <= 0.02, f"gam {ta['gam6']:.4f}, {tb['gam6']:.4f}, diff {dg:.4f}"
            else:
                ok, det = same, f"outcomes {ta['outcome']}, {tb['outcome']}"
            chk(f"G5.B{B:g}", f"B = {B:g}: the two h give the same outcome and the same M_gap (to {DEC['h_agree']:g}) or exponent (to 0.02)", ok and same, det)
    for B in (0.175, 0.2):
        a, b_ = G.get(series_name(B, 0.01, 30.0)), G.get(series_name(B, 0.01, 60.0))
        if a and b_:
            ra = {r["A"]: r for r in mutated_rows(raw, B, 0.01, 30.0) if "M_start" in r}
            rb = {r["A"]: r for r in mutated_rows(raw, B, 0.01, 60.0) if "M_start" in r}
            com = [A for A in ra if A in rb and ra[A]["x_end"] < 29.0]
            n_eq = sum(1 for A in com if abs(ra[A]["M_start"] - rb[A]["M_start"]) <= 1e-12 * ra[A]["M_start"] and ra[A]["x_start"] == rb[A]["x_start"])
            if com:
                chk(f"G6.B{B:g}", "X = 30 and X = 60 give the same start of the last stretch (x+ and M_start, 1e-12) at the common A, where the X = 30 stretch ends before x+ = 29", n_eq == len(com),
                    f"{n_eq} of {len(com)} common points")
            ta, tb = a["tests"]["M_max"], b_["tests"]["M_max"]
            if ta["n"] >= 3 and tb["n"] >= 3:
                chk(f"G7.B{B:g}", "X = 30 and X = 60 give the same outcome on M_max", ta["outcome"] == tb["outcome"], f"{ta['outcome']} (X 30), {tb['outcome']} (X 60)")
    res["ok"] = all(c[2] for c in ck)
    fl = sum(1 for c in ck if not c[2])
    print(f"\nanalyze: {len(ck)} checks, {fl} fail" + (f", mutation {MUT}" if MUT else ""), flush=True)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        json.dump(jd(res), open(os.path.join(outdir, f"analysis_{MUT or 'real'}.json"), "w"), indent=1)
    return 0 if res["ok"] else 1


def synth_root(root):
    """Development only: a synthetic raw root (edge brackets and series rows for the eight grids) with a planted plateau M_max = 0.45 (noise 2e-3), M_start = 0.6, the X = 60 rows equal
    to the X = 30 rows at h = 0.01, and an analysis that must give LIMIT with M_gap 0.45 on every grid."""
    rng = np.random.default_rng(4396)
    jw = lambda p, o: (os.makedirs(os.path.dirname(p), exist_ok=True), json.dump(o, open(p, "w")))     # noqa: E731
    edges = {}
    for B in (0.175, 0.2, 0.155):
        for h in HS:
            for X in (30.0, 60.0):
                if X == 60.0 and (h != 0.01 or B == 0.155):
                    continue
                e = {0.175: 0.0501, 0.2: 0.0676, 0.155: 0.0382}[B] * (1.0 if h == 0.01 else 0.9998)
                w = 5.6e-17 if (h == 0.01 and B != 0.155) else 8e-11
                edges[(B, h, X)] = (e, w)
                if B == 0.155:
                    jw(os.path.join(root, "I395-mac", "edge", f"B{B:g}_h{h:g}.json"), dict(edge=e, width=w, ps=e + 4e-11))
                elif h == 0.01:
                    jw(os.path.join(root, "I394-mac", "bisect", f"X{X:g}_B{B:g}_h{h:g}_fine.json"), dict(lo=e + w / 2, hi=e - w / 2))
                else:
                    jw(os.path.join(root, "I382-mac", "bisect", f"B{B:g}_h{h:g}_dn_et.json"), dict(lo=e + w / 2, hi=e - w / 2))
    pl.RAWROOT = root
    for (B, h, X), (e, w) in edges.items():
        d_lo = 1e-13 if (h == 0.01 and B != 0.155) else (1.2e-10 if B != 0.155 else 2.7e-10)
        ds = np.concatenate([np.logspace(np.log10(d_lo), -2.1, 8 * int(round(-2.1 - np.log10(d_lo)))), [4e-17]]) if h == 0.01 and B != 0.155 else np.logspace(np.log10(d_lo), -2.1, 40)
        rs = np.random.default_rng(int(B * 1000) + int(h * 1e4))
        for k, dd in enumerate(ds):
            noise = float(np.exp(2e-3 * rs.standard_normal()))
            row = dict(series=series_name(B, h, X), kind="stored", src="synth", tag=f"s{k:03d}", B=B, h=h, X=X, A=e - dd, edge=e, ps=e + 4e-11, width=w, mutation=None,
                       label="RC" if dd < 1e-5 else "LTd", end="dead", stretches=[[3.6, 6.0], [10.0, 20.0]], M_start=0.6, M_max=0.45 * noise if dd >= 1e-13 else 0.9, M_end=0.3, r_max=0.9 * noise,
                       x_start=10.0, x_end=20.0, x_max=10.0, ncol=100, nmulti=0, same_label=True, same_stretches=True, bit_equal=True, secs=1.0, maxrss_MB=100)
            os.makedirs(os.path.join(root, "series"), exist_ok=True)
            with open(series_path(root, B, h, X), "a") as f:
                f.write(json.dumps(row) + "\n")


# --------------------------------------------------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------------------------------------------------
def main():
    global MUT
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    pl.MUT = MUT
    F.MUT = MUT
    F.b.MUT = None
    if os.name == "nt":                                    # #470: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    if cmd == "planted":
        sys.exit(planted_checks(o.get("out"), float(o.get("h", 0.01))))
    elif cmd == "read":
        As = [float(v) for v in o["As"].split(",")] if "As" in o else None
        read_cmd(o["raw"], float(o["B"]), float(o["h"]), float(o.get("X", 30.0)), int(o["limit"]) if "limit" in o else None,
                 float(o["stop_wall"]) if "stop_wall" in o else None, "fill" in o, As, o.get("edge_json"), o.get("order", "incl_first"))
    elif cmd == "analyze":
        if "synth" in o:                                  # development: the synthetic root is built once, later calls read it
            if os.path.exists(os.path.join(o["raw"], "series")):
                pl.RAWROOT = o["raw"]
            else:
                synth_root(o["raw"])
        sys.exit(analyze_cmd(o["raw"], "noplanted" not in o, o.get("out")))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
