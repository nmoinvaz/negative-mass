#!/usr/bin/env python3
"""Family G's lasting fate against the ghost amplitude A, above the stall (#382): classes of #381's reader on x+ = x- = 30, a scan in A and a bisection.

    python3 settled_mass_prompt_fate.py point   --B=0.2 --h=0.005 --A=0.05 --out=DIR [--X=30] [--mutate=NAME]
    python3 settled_mass_prompt_fate.py lane    --raw=ROOT --B=0.2 --h=0.01 --kinds=ref,step1,scan_dn,scan_up [--mutate=NAME]
    python3 settled_mass_prompt_fate.py bisect  --raw=ROOT --B=0.2 --h=0.01 --dir=dn|up [--tol=1e-10] [--edge=et]     --edge=et: the ET edge (post hoc), not the BH-like boundary
    python3 settled_mass_prompt_fate.py planted --kind=schw|roberts --h=0.01 --out=DIR [--L=4] [--X=30]     (#381's, unchanged)
    python3 settled_mass_prompt_fate.py planted_fam --kind=up|dn|none|dn_d --h=0.02 --out=DIR [--edge=et] [--mutate=NAME]  a planted family through scan and bisection
    python3 settled_mass_prompt_fate.py gaps    --raw=ROOT                                                    the unmerged trapped runs and their gaps (post hoc), no checks
    python3 settled_mass_prompt_fate.py edgescale --raw=ROOT                                                  start of the second trapped run against the distance to the ET edge (post hoc)
    python3 settled_mass_prompt_fate.py analyze --raw=ROOT [--mutate=NAME] [--noplanted] [--bs3=B,...]
    python3 settled_mass_prompt_fate.py verdict --raw=ROOT                                                    the tables of fates, no checks

Member: family G of #287 (D = 4, a = 1; ghost pulse A, normal pulse B), A = p*_h - delta, p*_h + delta or f p*_h, on the square [0, X]^2 via dn.evolve. The
reader, the classes LT, ET, RC, U and the data path are #381's `settled_mass_prompt_late` (imported, read only). In #266's and #286's bisections collapse lies at
A < p*_h and expansion at A > p*_h (side m is A < p*_h, side p is A > p*_h).
Added here: the label LTd (class U, the crossings end at dead cells, one trapped stretch reaching the last crossing: a trapped region to the singularity), the
point store (jsonl, resumable), the scan, the bisection and the checks. Rules and bars are in the raw README, declared before the runs of record.
"""
import gc
import json
import math
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_late as pl                     # noqa: E402

np, dn, th, b = pl.np, pl.dn, pl.th, pl.b
MUT = None
RAWROOT = pl.RAWROOT
I286 = os.path.join(RAWROOT, "I286-win", "runs")
I381 = os.path.join(RAWROOT, "I381-mac", "runs")
ND = pl.ND
DELTA_REF = 1e-8                                          # #381's offset

BS1 = (0.175, 0.2)                                        # step 1 and the scan
BS3 = (0.15, 0.155)                                       # step 3 (the stall side)
HS = (0.01, 0.005)
DELTAS = (1e-6, 1e-4, 1e-2)                               # step 1: A = p*_h -/+ delta (absolute)
UP = (1.01, 1.02, 1.03, 1.05, 1.07, 1.1, 1.15, 1.2, 1.3, 1.5, 1.7, 2.0, 3.0, 5.0, 10.0)          # scan up: A = f p*_h
DN = (0.99, 0.98, 0.97, 0.95, 0.93, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5, 0.3, 0.1, 0.0)                # scan down
TOL = 1e-10                                               # bisection width in A
BH = ("LT", "LTd")

# planted families (switches between #381's exact planted solutions, through the real evolve and reader)
PF = dict(up=dict(ac=1.2345678901, grid=UP, dirn="up", lo="roberts", hi="schw"),
          dn=dict(ac=0.6543210987, grid=DN, dirn="dn", lo="schw", hi="roberts"),
          none=dict(ac=None, grid=UP, dirn="up", lo="roberts", hi="roberts"),
          dn_d=dict(ac=0.7654321098, grid=DN, dirn="dn", lo="schw1", hi="roberts"))


def mut(name):
    return MUT == name


def jd(x):
    return pl.jd(x)


# --------------------------------------------------------------------------------------------------------------------
# member and labels
# --------------------------------------------------------------------------------------------------------------------
def pstar_any(B, h):
    """p*_h of family G at B, h: #287's bisections (B >= 0.165) or #286's (B = 0.15, 0.155); the summary dict too."""
    for p in (os.path.join(pl.I287, f"G_B{B:g}_h{h:g}", f"G_B{B:g}", f"h{h:g}", "pstar", "summary.json"),
              os.path.join(I286, f"G_B{B:g}", f"h{h:g}", "pstar", "summary.json")):
        if os.path.exists(p):
            s = json.load(open(p))
            return s["ps"], s
    raise FileNotFoundError(f"no p*_h for B = {B:g}, h = {h:g}")


def member_at(B, h, A, X=30.0):
    """#381's member (`pl.member_data`) at an explicit A."""
    b.MUT = "b_offset" if mut("family_B") else None
    b.set_family("G", B)
    pulses, sym, eps = th.family("G", A)
    N = int(round(X / h))
    d = dn.ellis_rays(ND, N, h, pulses=pulses, symmetric=sym, eps=eps)
    d.A = A
    b.MUT = None
    return d


def label_of(cl):
    """LT, ET, RC, U as classified; LTd = U whose crossings end at dead cells with one trapped stretch reaching the last crossing."""
    c = cl["cls"]
    st = cl["stretches"]
    if c == "U" and cl["end"] == "dead" and len(st) == 1 and cl["X_end"] is not None and st[0][1] >= cl["X_end"] - pl.CLS["reach"]:
        c = "LTd"
    if mut("fate_swap"):
        c = {"LT": "ET", "ET": "LT"}.get(c, c)
    return c


def summarize(cl, info):
    tw = cl["throat"]
    return dict(label=label_of(cl), cls=cl["cls"], end=cl["end"], cells=cl["cells"], X_end=cl["X_end"], stretches=cl["stretches"], reason=cl["reason"],
                rm_after_min=cl["rm_after_min"], rm_end=cl["rm_end"],
                throat=None if tw is None else {k: tw[k] for k in ("slope", "r_start", "r_end", "t_start", "t_end", "r_min", "grows", "reaches")},
                events=info["events"], n_dead=info["dead"]["n_dead"], n_cross=info["n_cross"], secs_evolve=info["secs_evolve"])


def evaluate(d, keep=False):
    """Evolve and read data d: (record, crossings, throat, info, first_j) or, on an exception, an ERR record."""
    t0 = time.time()
    try:
        cr, thr, info, first_j, res = pl.evolve_read(d, fcut=1e300)
    except Exception as e:                                # a failed run is a result, not a crash of the lane
        traceback.print_exc()
        return dict(label="ERR", cls=None, end=None, cells=None, X_end=None, stretches=[], reason=repr(e), rm_after_min=None, rm_end=None, throat=None, events={}, n_dead=None,
                    n_cross=None, secs_evolve=None, error=repr(e), secs=round(time.time() - t0, 1)), None, None, None, None
    del res
    gc.collect()
    cl = pl.classify(cr, thr, pl.make_ctx(info, first_j))
    rec = summarize(cl, info)
    rec["secs"] = round(time.time() - t0, 1)
    rec["maxrss_MB"] = pl.maxrss_mb()
    return rec, cr, thr, info, first_j


def save_point(dirn, rec, cr, thr, info, first_j):
    os.makedirs(dirn, exist_ok=True)
    np.savez_compressed(os.path.join(dirn, "crossings.npz"), **cr)
    np.savez_compressed(os.path.join(dirn, "throat.npz"), **thr)
    np.save(os.path.join(dirn, "dead_first_j.npy"), first_j)
    json.dump(jd(dict(info, rec=rec, mutation=MUT)), open(os.path.join(dirn, "run.json"), "w"), indent=1)


# --------------------------------------------------------------------------------------------------------------------
# the point store: raw/points/B<B>_h<h>.jsonl, one line per evaluation, appended; a point already stored is not run again
# --------------------------------------------------------------------------------------------------------------------
def pts_path(raw, B, h):
    return os.path.join(raw, "points", f"B{B:g}_h{h:g}.jsonl")


def load_pts(raw, B, h):
    p = pts_path(raw, B, h)
    if not os.path.exists(p):
        return []
    return [json.loads(ln) for ln in open(p) if ln.strip()]


def add_pt(raw, B, h, row):
    p = pts_path(raw, B, h)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "a") as f:
        f.write(json.dumps(jd(row)) + "\n")
        f.flush()


class Store:
    """Evaluates the real member at (B, h, A) once; a stored A is returned, not rerun."""

    def __init__(self, raw, B, h, X=30.0, save=True):
        self.raw, self.B, self.h, self.X, self.save = raw, B, h, X, save
        self.rows = load_pts(raw, B, h)
        self.byA = {r["A"]: r for r in self.rows}
        self.ps, _ = pstar_any(B, h)

    def have_tag(self, tag):
        return any(r["tag"] == tag for r in self.rows)

    def get(self, A, kind, tag, extra=None, keep=False, save=None):
        if A in self.byA and not keep:
            return self.byA[A], None
        t0 = time.time()
        d = member_at(self.B, self.h, A, self.X)
        rec, cr, thr, info, fj = evaluate(d)
        del d
        gc.collect()
        row = dict(kind=kind, tag=tag, B=self.B, h=self.h, X=self.X, A=A, ps=self.ps, ratio=A / self.ps if self.ps else None, delta=A - self.ps,
                   mutation=MUT, wall=round(time.time() - t0, 1), **(extra or {}), **rec)
        add_pt(self.raw, self.B, self.h, row)
        self.rows.append(row)
        self.byA[A] = row
        if (self.save if save is None else save) and cr is not None:
            save_point(os.path.join(self.raw, "runs", f"B{self.B:g}_h{self.h:g}", tag), rec, cr, thr, info, fj)
        print(f"  point {kind} {tag} B {self.B:g} h {self.h:g} A {A!r} ratio {row['ratio']}: {rec['label']} (class {rec.get('cls')}, end {rec.get('end')}, "
              f"stretches {rec.get('stretches')}, X_end {rec.get('X_end')}, events {rec.get('events')}) in {row['wall']} s", flush=True)
        return row, (cr, thr, info, fj)


def ref_A(ps, side, delta):
    sg = {"m": -1.0, "p": 1.0}[side]
    if mut("side_swap"):
        sg = -sg
    return ps + sg * delta + (1e-9 if mut("ps_off") else 0.0)


def lane_cmd(raw, B, h, kinds, X=30.0):
    S = Store(raw, B, h, X)
    ps = S.ps
    print(f"lane B {B:g} h {h:g} p*_h {ps!r} kinds {kinds} mutation {MUT}", flush=True)
    if "ref" in kinds:
        for sd in ("m", "p"):
            S.get(ref_A(ps, sd, DELTA_REF), "ref", f"ref_{sd}", dict(side=sd, dlt=DELTA_REF))
    if "step1" in kinds:
        for dl in DELTAS:
            for sd in ("m", "p"):
                S.get(ref_A(ps, sd, dl), "step1", f"d{dl:g}_{sd}", dict(side=sd, dlt=dl))
    if "scan_dn" in kinds:
        for f in DN:
            S.get(f * ps, "scan_dn", f"dn_{f:g}", dict(f=f))
    if "scan_up" in kinds:
        for f in UP:
            S.get(f * ps, "scan_up", f"up_{f:g}", dict(f=f))
    print("lane done", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# scan verdict and bisection (the same code for the real member and the planted families)
# --------------------------------------------------------------------------------------------------------------------
def scan_rows(rows, dirn):
    """The scan's rows in the order outward from p*_h."""
    r = [x for x in rows if x["kind"] == ("scan_dn" if dirn == "dn" else "scan_up")]
    if mut("scan_dir"):
        dirn = "up" if dirn == "dn" else "dn"
    return sorted(r, key=lambda x: x["f"], reverse=(dirn == "dn"))


def first_bh(order, strict=False):
    """Index of the first row outward whose label is LT (strict) or LT/LTd; None if none."""
    want = ("LT",) if strict else BH
    for k, r in enumerate(order):
        if r["label"] in want:
            k += 1 if mut("grid_off") else 0
            return k if k < len(order) else None
    return None


def first_non_et(order):
    """Index of the first row outward whose label is not ET; None if none."""
    for k, r in enumerate(order):
        if r["label"] != "ET":
            return k
    return None


def verdict(rows, dirn):
    o = scan_rows(rows, dirn)
    k, kl = first_bh(o), first_bh(o, True)
    return dict(dirn=dirn, n=len(o), labels=[(r["f"], r["label"]) for r in o], first_bh=None if k is None else o[k]["f"], first_lt=None if kl is None else o[kl]["f"],
                k=k, kl=kl)


def bisect_boundary(oracle, a_in, a_out, tol=TOL, log=print, edge=False):
    """The boundary of BH-like labels between a_in (not BH-like) and a_out (BH-like): oracle(A) -> label. Returns (lo, hi, steps) with lo on the a_in side.
    edge: the boundary of ET instead, a_in ET and a_out not ET (post hoc)."""
    if edge:
        pred = (lambda lab: lab == "ET") if mut("edge_flip") else (lambda lab: lab != "ET")
    else:
        pred = (lambda lab: lab not in BH) if mut("bis_flip") else (lambda lab: lab in BH)
    steps = []
    while abs(a_out - a_in) > tol:
        mid = 0.5 * (a_in + a_out)
        if mid == a_in or mid == a_out:
            steps.append(dict(stop="float"))
            break
        lab = oracle(mid)
        steps.append(dict(A=mid, label=lab))
        if pred(lab):
            a_out = mid
        else:
            a_in = mid
    return a_in, a_out, steps


def bisect_cmd(raw, B, h, dirn, tol=TOL, edge=False):
    """edge: the post hoc ET edge: inner = the last ET point outward from p*_h, outer = the first not-ET point; points are kind `bise`, the result `..._<dir>_et.json`."""
    S = Store(raw, B, h)
    rows = S.rows
    # inner reference: the delta = 1e-8 point on the scan's side of p*_h
    refside = "m" if dirn == "dn" else "p"
    ref = [r for r in rows if r["kind"] == "ref" and r["side"] == refside]
    o = scan_rows(rows, dirn)
    k = first_non_et(o) if edge else first_bh(o)
    if k is None:
        print(f"bisect B {B:g} h {h:g} {dirn}: no {'non-ET point' if edge else 'LT or LTd'} on the grid; nothing to bisect", flush=True)
        return
    outer = o[k]
    inner = o[k - 1] if k > 0 else (ref[0] if ref else None)
    if inner is None or (inner["label"] != "ET" if edge else inner["label"] in BH):
        print(f"bisect B {B:g} h {h:g} {dirn}: inner reference missing or already {'not ET' if edge else 'BH-like'} ({inner and inner['label']}); not bisected", flush=True)
        return
    kd, sfx = ("bise", "_et") if edge else ("bis", "")
    print(f"bisect B {B:g} h {h:g} {dirn}: bracket inner {inner['tag']} A {inner['A']!r} ({inner['label']}), outer {outer['tag']} A {outer['A']!r} ({outer['label']}), tol {tol:g}", flush=True)
    n = [0]
    held = {}

    def oracle(A):
        n[0] += 1
        row, data = S.get(A, kd, f"{kd}_{dirn}_{n[0]:03d}", dict(dirn=dirn), keep=False, save=False)
        if data is not None:
            held[A] = data
        return row["label"]
    lo, hi, steps = bisect_boundary(oracle, inner["A"], outer["A"], tol, edge=edge)
    ends = {}
    for nm, A in (("in", lo), ("out", hi)):
        row = S.byA.get(A) or (inner if A == inner["A"] else outer)
        ends[nm] = dict(A=A, label=row["label"], tag=row["tag"])
        if A in held:                                     # the two ends of the final bracket keep their tables
            cr, thr, info, fj = held[A]
            save_point(os.path.join(raw, "runs", f"B{B:g}_h{h:g}", f"bisend_{dirn}{sfx}_{nm}"), row, cr, thr, info, fj)
    res = dict(B=B, h=h, dirn=dirn, tol=tol, inner0=inner["A"], outer0=outer["A"], lo=lo, hi=hi, width=abs(hi - lo), ends=ends, steps=steps, n_runs=n[0],
               ps=S.ps, ratio_lo=lo / S.ps, ratio_hi=hi / S.ps, mutation=MUT, labels_seen=sorted({s.get("label") for s in steps if "label" in s}),
               edge=bool(edge), n_new=len(held))
    p = os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_{dirn}{sfx}.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    json.dump(jd(res), open(p, "w"), indent=1)
    print(f"bisect B {B:g} h {h:g} {dirn}{sfx}: boundary in [{lo!r}, {hi!r}] (width {abs(hi - lo):.2e}), labels {ends['in']['label']} | {ends['out']['label']}, "
          f"labels met {res['labels_seen']}, {n[0]} steps, {len(held)} new runs", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# planted families
# --------------------------------------------------------------------------------------------------------------------
def pf_data(kind, which, h, X):
    if which == "roberts":
        return pl.roberts_data(h, X)
    if which == "schw":
        return pl.schw_data(h, X, L=4.0)
    if which == "schw1":
        return pl.schw_data(h, X, L=1.0)
    raise ValueError(which)


def planted_fam_cmd(kind, h, out, X=30.0, edge=False):
    """A one-parameter planted family: data = `lo` solution for A <= ac, `hi` solution above, p* = 1; the scan and the bisection are the real ones."""
    P = PF[kind]
    cache = {}
    n = [0]
    rows = []

    def oracle(A, k, tag, extra=None):
        if A in cache:
            return cache[A]
        which = P["lo"] if (P["ac"] is None or A <= P["ac"]) else P["hi"]
        if P["ac"] is None:
            which = P["lo"]
        d = pf_data(kind, which, h, X)
        rec, cr, thr, info, fj = evaluate(d)
        row = dict(kind=k, tag=tag, A=A, f=A / 1.0, which=which, **(extra or {}), **rec)
        cache[A] = row
        rows.append(row)
        print(f"  planted {kind} {tag} A {A!r} data {which}: {rec['label']}", flush=True)
        return row
    grid = P["grid"]
    for f in grid:
        oracle(float(f), "scan_dn" if P["dirn"] == "dn" else "scan_up", f"{P['dirn']}_{f:g}")
    v = verdict(rows, P["dirn"])
    res = dict(kind=kind, h=h, ac=P["ac"], dirn=P["dirn"], verdict=v, labels=v["labels"], mutation=MUT)
    o = scan_rows(rows, P["dirn"])
    k = first_non_et(o) if edge else v["k"]
    if k is not None:
        inner_A = o[k - 1]["A"] if k > 0 else 1.0
        inner_lab = o[k - 1]["label"] if k > 0 else ("ET" if P["lo"] == "roberts" else "U")
        kd = "bise" if edge else "bis"

        def bis_oracle(A):
            n[0] += 1
            return oracle(A, kd, f"{kd}_{n[0]:03d}")["label"]
        a_in, a_out, steps = bisect_boundary(bis_oracle, inner_A, o[k]["A"], TOL, edge=edge)
        res.update(inner0=inner_A, outer0=o[k]["A"], lo=a_in, hi=a_out, width=abs(a_out - a_in), steps=len(steps), inner_label=inner_lab, edge=bool(edge))
    os.makedirs(out, exist_ok=True)
    json.dump(jd(dict(res, rows=rows)), open(os.path.join(out, "fam.json"), "w"), indent=1)
    print(json.dumps(jd(res)), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# analyze: checks on the stored runs
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def bit_equal(da, db):
    ks = sorted(set(da) | set(db))
    return all(k in da and k in db and np.array_equal(da[k], db[k]) for k in ks)


def load_pt_dir(raw, B, h, tag):
    d = os.path.join(raw, "runs", f"B{B:g}_h{h:g}", tag)
    cr, thr, info = pl.load_run(d)
    return cr, thr, info, np.load(os.path.join(d, "dead_first_j.npy"))


def fam_checks(raw):
    exp = dict(up=dict(first="LT", fbh=1.3, inner=1.2), dn=dict(first="LT", fbh=0.6, inner=0.7), none=None, dn_d=dict(first="LTd", fbh=0.7, inner=0.8))
    for kind in ("up", "dn", "none", "dn_d"):
        p = os.path.join(raw, "planted", f"fam_{kind}_h0.02", "fam.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        P = PF[kind]
        v = verdict(r["rows"], P["dirn"])
        if kind == "none":
            ok = v["first_bh"] is None and v["n"] == len(P["grid"]) and all(lab == "ET" for _, lab in v["labels"])
            check("PF3", "planted family, Roberts everywhere: the scan finds no LT or LTd on the grid and reads ET at all 15 points", ok, f"first {v['first_bh']}, labels {sorted({l for _, l in v['labels']})}")
            continue
        e = exp[kind]
        want_lab = e["first"]
        o = scan_rows(r["rows"], P["dirn"])
        k = v["k"]
        ok1 = k is not None and abs(o[k]["f"] - e["fbh"]) < 1e-12 and o[k]["label"] == want_lab and (k == 0 or abs(o[k - 1]["f"] - e["inner"]) < 1e-12)
        ac = P["ac"]
        ok2 = "lo" in r and r["width"] <= TOL * (1 + 1e-9) and min(r["lo"], r["hi"]) <= ac <= max(r["lo"], r["hi"])
        cid = {"up": "PF1", "dn": "PF2", "dn_d": "PF4"}[kind]
        check(cid, f"planted family '{kind}' (data switch at {ac}): the scan's first {want_lab} is at {e['fbh']} after {e['inner']}, and the bisection brackets the switch to {TOL:g}", ok1 and ok2,
              f"first {v['first_bh']} ({o[k]['label'] if k is not None else None}), lo {r.get('lo')!r}, hi {r.get('hi')!r}, width {r.get('width')}, switch {ac!r}")


def fam_edge_checks(raw):
    """PFE1 to PFE3 (post hoc): a planted family bisected at its ET edge, the real scan and bisection code; the bracket holds the switch, its ends are ET and the outer label."""
    exp = dict(up=("PFE1", 1.3, 1.2, "LT"), dn=("PFE2", 0.6, 0.7, "LT"), dn_d=("PFE3", 0.7, 0.8, "LTd"))
    for kind, (cid, fbh, inner, outl) in exp.items():
        p = os.path.join(raw, "planted", f"fam_edge_{kind}_h0.02", "fam.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        P = PF[kind]
        o = scan_rows(r["rows"], P["dirn"])
        k = first_non_et(o)
        ok1 = k is not None and abs(o[k]["f"] - fbh) < 1e-12 and o[k]["label"] == outl and (k == 0 or abs(o[k - 1]["f"] - inner) < 1e-12)
        by = {x["A"]: x["label"] for x in r["rows"]}
        ok2 = "lo" in r and r["width"] <= TOL * (1 + 1e-9) and min(r["lo"], r["hi"]) <= P["ac"] <= max(r["lo"], r["hi"]) and by.get(r["lo"]) == "ET" and by.get(r["hi"]) == outl
        check(cid, f"planted family '{kind}' (data switch at {P['ac']}) at its ET edge: the first non-ET is {outl} at {fbh} after {inner}, and the bracket (ET | {outl}) holds the switch to {TOL:g}",
              ok1 and ok2, f"first {o[k]['f'] if k is not None else None} ({o[k]['label'] if k is not None else None}), lo {r.get('lo')!r} ({by.get(r.get('lo'))}), hi {r.get('hi')!r} ({by.get(r.get('hi'))}), "
              f"width {r.get('width')}, switch {P['ac']!r}")


def edge_checks(raw):
    """EB1 (post hoc): each ET-edge bisection ends in a bracket of width <= tol with an ET inner end and a not-ET outer end, read from the stored points."""
    for B in BS1:
        for h in HS:
            p = os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
            if not os.path.exists(p):
                continue
            j = json.load(open(p))
            by = {r["A"]: r for r in load_pts(raw, B, h)}
            li, lo_ = by.get(j["lo"], {}).get("label"), by.get(j["hi"], {}).get("label")
            ok = j["width"] <= j["tol"] * (1 + 1e-9) and li == "ET" and lo_ not in (None, "ET")
            check("EB1", f"B {B:g} h {h:g}: the ET-edge bracket is at most {j['tol']:g} wide, ET on the inner end and not ET on the outer end", ok,
                  f"[{j['lo']!r}, {j['hi']!r}] width {j['width']:.3e}, ends {li} | {lo_}, {j['n_new']} new runs")


def unmerged(xp, rm, h):
    """Trapped runs of the crossings with no merging (a gap above 1.5 h splits) and the x+ gaps between consecutive runs."""
    st = pl.stretches(xp, rm, dict(pl.CLS, gap=1.5 * h))
    return st, [c0 - a1 for (a0, a1), (c0, c1) in zip(st, st[1:])]


def gap_planted():
    """G1 (post hoc): synthetic crossings with one hole of width 0.40 or 0.60 in the trapped run: the default reader merges the first and not the second; the unmerged gaps read the hole."""
    h = 0.01
    xp = np.round(np.arange(250, 1500) * h, 2)
    for hole, want in ((0.40, 1), (0.60, 2)):
        rm = np.where((xp > 7.0 + 1e-9) & (xp < 7.0 + hole - 1e-9), 1.0, -1.0)
        merged = pl.stretches(xp, rm)
        st, gp = unmerged(xp, rm, h)
        check("G1", f"synthetic hole of width {hole:g} in a trapped run: the default reader reads {want} stretch(es), the unmerged reader two runs with that gap",
              len(merged) == want and len(st) == 2 and len(gp) == 1 and abs(gp[0] - hole) < 1e-9, f"merged {len(merged)}, unmerged {len(st)}, gaps {gp}")


def gap_checks(raw):
    """GAP1 (post hoc, supplementary): at the two ends of the declared bisection's final bracket the gap between the first two unmerged runs straddles the reader's merge gap 0.5."""
    for B in BS1:
        for h in HS:
            g = {}
            for nm in ("in", "out"):
                d = os.path.join(raw, "runs", f"B{B:g}_h{h:g}", f"bisend_dn_{nm}")
                if not os.path.exists(os.path.join(d, "run.json")):
                    break
                cr, thr, info = pl.load_run(d)
                st, gp = unmerged(cr["xp"], cr["rm"], h)
                g[nm] = (len(st), gp[0] if gp else None)
            if len(g) < 2:
                continue
            gm = pl.CLS["gap"] + 1e-9
            ok = g["in"][1] is not None and g["in"][1] > gm and g["out"][1] is not None and g["out"][1] <= gm
            check("GAP1", f"B {B:g} h {h:g}: the first gap between trapped runs is above the merge gap {pl.CLS['gap']:g} at the RC end and at most it at the LTd end of the declared bracket", ok,
                  f"in: {g['in'][0]} runs, gap {g['in'][1]}; out: {g['out'][0]} runs, gap {g['out'][1]}", gate=False)


def gaps_cmd(raw):
    print("trapped runs without merging (a gap above 1.5 h splits) and the gaps between them, from the stored tables; the reader's merge gap is 0.5")
    for B in BS1:
        for h in HS:
            by = {r["tag"]: r for r in load_pts(raw, B, h)}
            base = os.path.join(raw, "runs", f"B{B:g}_h{h:g}")
            if not os.path.isdir(base):
                continue
            ent = []
            for tag in os.listdir(base):
                d = os.path.join(base, tag)
                if not os.path.exists(os.path.join(d, "run.json")):
                    continue
                r = by.get(tag)
                if r is None and tag.startswith("bisend_"):      # an end of a final bracket: its point is named in the bisection's file
                    bp = os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_{tag.split('_')[1]}{'_et' if '_et_' in tag else ''}.json")
                    r = by.get(json.load(open(bp))["ends"][tag.rsplit("_", 1)[1]]["tag"]) if os.path.exists(bp) else None
                ent.append((r["A"] if r else -1.0, tag, r))
            print(f"B {B:g} h {h:g}")
            for _, tag, r in sorted(ent, key=lambda e: e[0]):
                cr, thr, info = pl.load_run(os.path.join(base, tag))
                st, gp = unmerged(cr["xp"], cr["rm"], h)
                m_ = cr["xp"] > pl.CLS["xmin"]
                print(f"   {tag:<16} ratio {r['ratio'] if r else float('nan'):<9.6f} {r['label'] if r else '-':<4} merged {len(pl.stretches(cr['xp'], cr['rm']))} unmerged {len(st)}  "
                      f"rm_min {cr['rm'][m_].min():+.4e} ({int((cr['rm'][m_] < -pl.CLS['bar']).sum())} crossings below the cut)  runs "
                      + ", ".join(f"{a:.3f}-{c:.3f}" for a, c in st[:4]) + ("  gaps " + ", ".join(f"{g:.3f}" for g in gp[:3]) if gp else ""))


ES_REL = 1e-4                                             # the window of the edge reading: distance to the edge <= ES_REL A
ES_MIN = 2.0                                              # and at least ES_MIN bracket widths from it


def es_fit(dist, start):
    """Least-squares line start = c + s ln(dist): (s, c, rms of the residuals). The mutation es_lin fits against dist itself."""
    x = np.asarray(dist, float) if mut("es_lin") else np.log(np.asarray(dist, float))
    s_, c_ = np.polyfit(x, np.asarray(start, float), 1)
    return float(s_), float(c_), float(np.sqrt(np.mean((np.asarray(start, float) - (c_ + s_ * x)) ** 2)))


def es_planted():
    """ES1, ES2 (post hoc): synthetic start = c + s ln(dist) laws recovered by the fit of the real reading (slope to 1e-9, rms below 1e-9)."""
    d = np.logspace(-9.0, -5.0, 17)
    for cid, sl, c0 in (("ES1", -1.0, 3.0), ("ES2", -0.5, 7.0)):
        s_, c_, r_ = es_fit(d, c0 + sl * np.log(d))
        check(cid, f"planted law start = {c0:g} + ({sl:g}) ln(dist) over 17 points from 1e-9 to 1e-5: the fit returns the slope and intercept", abs(s_ - sl) < 1e-9 and abs(c_ - c0) < 1e-7 and r_ < 1e-9,
              f"slope {s_:+.9f}, intercept {c_:.7f}, rms {r_:.2e}")


def es_rows(raw, B, h):
    """The records of the ET-edge bisection's side below the edge that have a second trapped run, inside the window: (dist, start of run 2, ratio, tag); the edge is the bracket's midpoint."""
    p = os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
    if not os.path.exists(p):
        return None
    j = json.load(open(p))
    ae = 0.5 * (j["lo"] + j["hi"])
    out = []
    for r in load_pts(raw, B, h):
        if r.get("kind") != "bise" or r.get("mutation") is not None or not r.get("stretches") or len(r["stretches"]) < 2:
            continue
        dist = ae - r["A"]
        if ES_MIN * j["width"] <= dist <= ES_REL * ae:
            out.append((dist, r["stretches"][1][0], r["ratio"], r["tag"]))
    return ae, j["width"], sorted(out, reverse=True)


def edgescale_cmd(raw):
    """Post hoc reading, no bar on the real data: the start x+ of the second trapped run of the RC reads between the RC | LTd merge boundary and the ET edge, against the distance to the ET edge."""
    print(f"start x+ of the second trapped run of the RC reads of the ET-edge bisection against the distance to the edge (the bracket's midpoint); window {ES_MIN:g} widths <= dist <= {ES_REL:g} A")
    for B in BS1:
        for h in HS:
            r = es_rows(raw, B, h)
            if r is None:
                continue
            ae, wd, rows = r
            print(f"B {B:g} h {h:g}: edge A = {ae!r} (bracket width {wd:.2e}), {len(rows)} reads")
            for dist, st, ra, tag in rows:
                print(f"   {tag:<12} ratio {ra:.10f}  dist {dist:.4e}  ln dist {math.log(dist):+.4f}  start {st:.3f}")
            if len(rows) >= 3:
                s_, c_, r_ = es_fit([x[0] for x in rows], [x[1] for x in rows])
                lo_, hi_ = rows[-1], rows[0]
                print(f"   least squares start = c + s ln(dist): s = {s_:+.4f} per e-fold, c = {c_:.3f}, rms of the residuals {r_:.3f} (a spread about the line, not an error of s); "
                      f"start {hi_[1]:.2f} at dist {hi_[0]:.2e} to {lo_[1]:.2f} at {lo_[0]:.2e}")
    return 0


def fam_agree(raw):
    pa, pb = (os.path.join(raw, "planted", f"fam_dn_h{h}", "fam.json") for h in ("0.02", "0.01"))
    if os.path.exists(pa) and os.path.exists(pb):
        ra, rb = json.load(open(pa))["rows"], json.load(open(pb))["rows"]
        ra = [r for r in ra if r["kind"] == "scan_dn"]
        rb = [r for r in rb if r["kind"] == "scan_dn"]
        ok, va, vb = scan_agree(ra, rb, "dn")
        check("PF5", "planted family 'dn': the scan verdict (the HA2 comparison code) is the same at h = 0.02 and 0.01", ok and va["first_lt"] == 0.6,
              f"h 0.02: LT {va['first_lt']}, LT/LTd {va['first_bh']}; h 0.01: LT {vb['first_lt']}, LT/LTd {vb['first_bh']}")


def ref_checks(raw):
    """R1: the delta = 1e-8 records reproduce #381's stored tables bit for bit; E1: first events."""
    for B in BS1:
        for h in HS:
            for sd in ("m", "p"):
                d1 = os.path.join(I381, f"G_B{B:g}_h{h:g}_{sd}")
                d2 = os.path.join(raw, "runs", f"B{B:g}_h{h:g}", f"ref_{sd}")
                if not (os.path.exists(os.path.join(d1, "run.json")) and os.path.exists(os.path.join(d2, "run.json"))):
                    continue
                c1, t1, i1 = pl.load_run(d1)
                c2, t2, i2 = pl.load_run(d2)
                same = bool(bit_equal(c1, c2) and bit_equal(t1, t2))
                rows = [r for r in load_pts(raw, B, h) if r["tag"] == f"ref_{sd}"]
                Aeq = bool(rows and rows[-1]["A"] == i1["A"])
                check("R1", f"B {B:g} h {h:g} side {sd}: the delta = 1e-8 record equals #381's crossings and throat tables bit for bit, and A equals #381's", same and Aeq,
                      f"tables equal {same}, A equal {Aeq}")
    for B in BS1 + BS3:
        for h in HS:
            for r in load_pts(raw, B, h):
                if r["kind"] == "ref":
                    want = "collapse" if r["side"] == "m" else "expand"
                    check("E1", f"B {B:g} h {h:g} side {r['side']}: the first event is {want}", list(r["events"].keys()) == [want], f"events {r['events']}")


def s3_checks(raw):
    """S3: step 3, B = 0.15, 0.155 at p*_h -/+ 1e-8: A and the event cell equal #266's stored point and up; the classes are LT (m) and ET (p)."""
    for B in BS3:
        for h in HS:
            rows = {r["side"]: r for r in load_pts(raw, B, h) if r["kind"] == "ref"}
            if len(rows) < 2:
                continue
            ch = json.load(open(os.path.join(I286, f"G_B{B:g}", f"h{h:g}", "chain", "summary.json")))
            for sd, key in (("m", "point"), ("p", "up")):
                r, ev = rows[sd], ch[key]
                evk = "collapse" if sd == "m" else "expand"
                cell = r["events"].get(evk)
                ok = r["A"] == ev["A"] and cell is not None and [cell[0], cell[1]] == [ev["j"], ev["i"]]
                check("S3a", f"B {B:g} h {h:g} side {sd}: A and the first event's cell equal #266's stored {key} (A {ev['A']!r}, cell (j, i) = ({ev['j']}, {ev['i']}))", ok,
                      f"A {r['A']!r}, cell {cell}")
            lm, lp = rows["m"]["label"], rows["p"]["label"]
            check("S3", f"B {B:g} h {h:g}: the classes at p*_h -/+ 1e-8 are LT (collapse side) and ET (expansion side), as #266's sides", lm == "LT" and lp == "ET", f"{lm} ({rows['m']['cls']}) and {lp}")
            check("S3d", f"B {B:g} h {h:g}: the collapse side is LT or LTd and the expansion side ET (LTd read as the trapped region to the singularity)", lm in BH and lp == "ET", f"{lm} and {lp}", gate=False)


def swap_labels(rows):
    return [dict(r, label={"LT": "ET", "ET": "LT"}.get(r["label"], r["label"])) for r in rows]


def scan_agree(ra, rb, dirn):
    """The scan's verdict (first LT, first LT or LTd; None if none) is the same in two row sets (two h); mutation ha_swap swaps LT and ET in the second."""
    rb = swap_labels(rb) if mut("ha_swap") else rb
    va, vb = verdict(ra, dirn), verdict(rb, dirn)
    return va["first_bh"] == vb["first_bh"] and va["first_lt"] == vb["first_lt"], va, vb


def ha1_checks(raw):
    """HA1 on the reference and step-1 points: the same label at h = 0.01 and 0.005; HA2: the same scan verdict at both h."""
    for B in BS1 + BS3:
        r1, r2 = {r["tag"]: r for r in load_pts(raw, B, HS[0]) if r["kind"] in ("ref", "step1")}, {r["tag"]: r for r in load_pts(raw, B, HS[1]) if r["kind"] in ("ref", "step1")}
        for tag in sorted(set(r1) & set(r2)):
            a, c = r1[tag], r2[tag]["label"]
            if mut("ha_swap"):
                c = {"LT": "ET", "ET": "LT"}.get(c, c)
            check("HA1", f"B {B:g} {tag}: the label at h = {HS[0]:g} and {HS[1]:g}", a["label"] == c, f"{a['label']} and {c}")
    for B in BS1:
        for dirn in ("dn", "up"):
            ra = [r for r in load_pts(raw, B, HS[0]) if r["kind"] == f"scan_{dirn}"]
            rb = [r for r in load_pts(raw, B, HS[1]) if r["kind"] == f"scan_{dirn}"]
            if ra and rb:
                ok, va, vb = scan_agree(ra, rb, dirn)
                check("HA2", f"B {B:g} scan {dirn}: the first LT and the first LT or LTd are the same at h = {HS[0]:g} and {HS[1]:g}", ok,
                      f"h {HS[0]:g}: LT {va['first_lt']}, LT/LTd {va['first_bh']}; h {HS[1]:g}: LT {vb['first_lt']}, LT/LTd {vb['first_bh']}")


def planted_P4d(raw):
    d = os.path.join(raw, "planted", "schwL1_h0.01")
    if os.path.exists(os.path.join(d, "run.json")):
        cr, thr, info = pl.load_run(d)
        cl = pl.classify(cr, thr, pl.make_ctx(info, np.load(os.path.join(d, "dead_first_j.npy"))))
        lab = label_of(cl)
        check("P4d", "planted Schwarzschild r_h = 1 at h = 0.01 is read LTd (U, dead end, one trapped stretch to the last crossing)", lab == "LTd", f"class {cl['cls']}, label {lab}, end {cl['end']}, stretches {cl['stretches']}, X_end {cl['X_end']}")


def analyze_cmd(raw, planted=True):
    global results
    results = []
    pl.results = []
    print(f"settled_mass_prompt_fate.py analyze {raw}: numpy {np.__version__}, mutation {MUT}", flush=True)
    if planted:
        pl.planted_checks(raw)                            # P1 to P4 (#381's, the same reader)
        results.extend(pl.results)
        planted_P4d(raw)
        fam_checks(raw)
        fam_agree(raw)
        fam_edge_checks(raw)
        gap_planted()
        es_planted()
    ref_checks(raw)
    s3_checks(raw)
    ha1_checks(raw)
    edge_checks(raw)
    gap_checks(raw)
    bad = [r for r in results if not r[1] and r[2]]
    print(f"\n{len(results)} checks, failed {sorted({r[0] for r in bad})}; mutation {MUT}", flush=True)
    return 1 if bad else 0


def verdict_cmd(raw):
    print("fates by A (label per row; class in brackets when it differs):")
    for B in BS1 + BS3:
        for h in HS:
            rows = load_pts(raw, B, h)
            if not rows:
                continue
            print(f"B {B:g} h {h:g} p*_h {pstar_any(B, h)[0]!r}: {len(rows)} points")
            for r in sorted(rows, key=lambda x: x["A"]):
                st = ", ".join(f"{a:.2f}-{c:.2f}" for a, c in r.get("stretches", []))
                tw = r.get("throat")
                print(f"   {r['tag']:<14} A {r['A']:<22.15g} ratio {r['ratio']:<9.6f} {r['label']:<4} {('[' + r['cls'] + ']') if r['cls'] != r['label'] else '':<5} stretches {st or '-':<24} "
                      f"X_end {r['X_end'] if r['X_end'] is None else round(r['X_end'], 3)} ({r['end']}) rm_end {r['rm_end'] if r['rm_end'] is None else round(r['rm_end'], 4)} "
                      f"throat r_end {tw and round(tw['r_end'], 3)} dead {r['n_dead']} events {list(r['events'])}")
            for dirn in ("dn", "up"):
                v = verdict(rows, dirn)
                if v["n"]:
                    print(f"   scan {dirn}: first LT {v['first_lt']}, first LT or LTd {v['first_bh']} of {v['n']} points")
            for dirn, sfx in (("dn", ""), ("up", ""), ("dn", "_et"), ("up", "_et")):
                bp = os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_{dirn}{sfx}.json")
                if not os.path.exists(bp):
                    continue
                bj = json.load(open(bp))
                lo, hi = sorted((bj["inner0"], bj["outer0"]))
                span = sorted((r for r in rows if lo <= r["A"] <= hi), key=lambda r: r["A"])
                runs = []                                   # label runs along A inside the first bracket, lowest A first
                for r in span:
                    if runs and runs[-1][0] == r["label"]:
                        runs[-1][2], runs[-1][4] = r["A"], r["ratio"]
                    else:
                        runs.append([r["label"], r["A"], r["A"], r["ratio"], r["ratio"]])
                e = bj["ends"]
                print(f"   bisect {dirn}{' ET edge (post hoc)' if sfx else ''}: bracket ({bj['lo']!r}, {bj['hi']!r}) width {bj['width']:.3e} ratio {bj['ratio_lo']:.6f} / {bj['ratio_hi']:.6f}; "
                      f"ends {e['in']['label']} (in) | {e['out']['label']} (out); {bj['n_runs']} steps; labels seen {bj['labels_seen']}")
                if sfx:
                    byt = {r["tag"]: r for r in rows}
                    for nm in ("in", "out"):
                        er = byt.get(e[nm]["tag"])
                        if er:
                            print(f"     end {nm}: {er['label']} class {er['cls']}, stretches " + (", ".join(f"{a:.2f}-{c:.2f}" for a, c in er["stretches"]) or "-") + f", X_end {er['X_end']} ({er['end']})")
                print("     label runs along A inside the first bracket (A low to high): "
                      + "; ".join(f"{a} [{r0:.6f}, {r1:.6f}]" for a, _, _, r0, r1 in runs))
    return 0


# --------------------------------------------------------------------------------------------------------------------
def main():
    global MUT, BS3
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    pl.MUT = MUT
    b.MUT = None
    if cmd == "point":
        d = member_at(float(o["B"]), float(o["h"]), float(o["A"]), float(o.get("X", 30.0)))
        rec, cr, thr, info, fj = evaluate(d)
        if cr is not None:
            save_point(o["out"], rec, cr, thr, info, fj)
        print(json.dumps(jd(rec)), flush=True)
    elif cmd == "lane":
        lane_cmd(o["raw"], float(o["B"]), float(o["h"]), o["kinds"].split(","), float(o.get("X", 30.0)))
    elif cmd == "bisect":
        bisect_cmd(o["raw"], float(o["B"]), float(o["h"]), o["dir"], float(o.get("tol", TOL)), edge=o.get("edge") == "et")
    elif cmd == "planted":
        pl.planted_cmd(o["kind"], float(o["h"]), o["out"], float(o.get("X", 30.0)), float(o["L"]) if "L" in o else None)
    elif cmd == "planted_fam":
        planted_fam_cmd(o["kind"], float(o["h"]), o["out"], float(o.get("X", 30.0)), edge=o.get("edge") == "et")
    elif cmd == "edgescale":
        sys.exit(edgescale_cmd(o["raw"]) or 0)
    elif cmd == "gaps":
        sys.exit(gaps_cmd(o["raw"]) or 0)
    elif cmd == "analyze":
        if "bs3" in o:                                    # development only: the stall-side checks on another B
            BS3 = tuple(float(v) for v in o["bs3"].split(","))
        sys.exit(analyze_cmd(o["raw"], "noplanted" not in o))
    elif cmd == "verdict":
        sys.exit(verdict_cmd(o["raw"]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
