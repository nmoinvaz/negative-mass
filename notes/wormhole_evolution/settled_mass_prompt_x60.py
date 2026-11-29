#!/usr/bin/env python3
"""Family G's prompt branch on x+ = x- = 60 (#394): the stored X = 30 points re-read, the ET edge bisected again, #382's log law out of sample.

    python3 settled_mass_prompt_x60.py control   --raw=ROOT --B=0.2 --h=0.01 --A=0.0676 --tag=NAME [--stored=RUNDIR] [--i382=ROOT] [--role=ET]
    python3 settled_mass_prompt_x60.py reads     --raw=ROOT --B=0.2 --h=0.01 [--i382=ROOT] --tier=1|2|all
    python3 settled_mass_prompt_x60.py bisect    --raw=ROOT --B=0.2 --h=0.01 [--i382=ROOT] [--tol=1e-10] [--fine=1e-16]
    python3 settled_mass_prompt_x60.py ladder    --raw=ROOT --B=0.2 --h=0.01 [--i382=ROOT]                       new RC records 1e-15.5 .. 1e-12 below the X = 60 fine edge (step 4)
    python3 settled_mass_prompt_x60.py fine30    --raw=ROOT --B=0.2 --h=0.01 [--i382=ROOT] [--fine=1e-16]      the X = 30 edge to the same width (post hoc)
    python3 settled_mass_prompt_x60.py planted   --raw=ROOT [--h=0.01]                                          PX1: planted data on X = 30 and 60, the control on each
    python3 settled_mass_prompt_x60.py pipe      --raw=ROOT [--h=0.02] [--kind=dn]                              PX3: a planted family through the real pipeline
    python3 settled_mass_prompt_x60.py standin   --raw=ROOT --B=0.2 --h=0.02 --As=A1,A2,...                    development: a stored X = 30 table of the real member
    python3 settled_mass_prompt_x60.py frozen    --raw=ROOT [--i382=ROOT]                                        #382's (c, s, rms) per B, written once, before the X = 60 records
    python3 settled_mass_prompt_x60.py analyze   --raw=ROOT [--bs=0.175,0.2] [--h=0.01] [--i382=ROOT] [--noplanted] [--mutate=NAME]
    python3 settled_mass_prompt_x60.py report    --raw=ROOT [--bs=0.175,0.2] [--h=0.01] [--i382=ROOT]

Imports #382's driver (`settled_mass_prompt_fate`) and #381's reader (`settled_mass_prompt_late`), read only. The member is family G of #287 (D = 4, a = 1)
on the square [0, X]^2 via dn.evolve; X = 30 is #382's grid, X = 60 the new one. A node depends on lower-index nodes only, so the square [0, 30]^2 of an
X = 60 run is the X = 30 run when the rays agree there; the control (K1 to K5) tests that on the real data. The point store is keyed by X and A. Rules, bars
and mutations are in the raw README, declared before the X = 60 records.
"""
import gc
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_fate as F                      # noqa: E402

pl = F.pl
np, dn, th, b = pl.np, pl.dn, pl.th, pl.b
MUT = None
I382 = os.path.join(pl.RAWROOT, "I382-mac")
XA, XB = 30.0, 60.0
I382_ACTIVE = I382
BS = (0.175, 0.2)
H = 0.01
TOL = 1e-10                                               # the brief's bracket width in A
TOL_FINE = 1e-16                                          # the finer stage (declared, beyond the brief): a few ulps of A at 0.05
NEAR = 3                                                  # nearest ET and RC rows per side
LAW_MIN = 27.0                                            # step 4: second stretch starts beyond this
LAW_BAR = 3.0                                             # times #382's fit rms
FIN_BAR = math.log(4.0)                                   # SH: |ln(measured shift / predicted shift)|
LAD_LO, LAD_N, LAD_STEP = -15.5, 29, 0.125                 # the ladder: d = 10^(LAD_LO + k LAD_STEP) below the X = 60 fine edge, k = 0 .. LAD_N - 1
SHIFT_RES = 0.5                                           # resolved when the brackets' midpoints differ by more than this times the sum of the widths


def mut(name):
    return MUT == name


jd = pl.jd


def nodes(X, h):
    return int(round(X / h))


# --------------------------------------------------------------------------------------------------------------------
# data makers: A -> characteristic data on [0, X]^2 (the mutations act on the X = 60 data only)
# --------------------------------------------------------------------------------------------------------------------
def real_maker(B, h, X):
    def mk(A):
        big = X == XB
        Xu = XA if (mut("x_as_30") and big) else X
        Au = A * (1.0 + 1e-4) if (mut("A_shift") and big) else A
        d = F.member_at(B, h, Au, Xu)
        if mut("ray_noise") and big:
            d.Sp = d.Sp.copy()
            d.Sp[:, 7] *= 1.0 + 1e-12
        return d
    return mk


def planted_maker(kind, h, X):
    P = F.PF[kind]

    def mk(A):
        big = X == XB
        Xu = XA if (mut("x_as_30") and big) else X
        Au = A * (1.0 + 1e-4) if (mut("A_shift") and big) else A
        which = P["lo"] if (P["ac"] is None or Au <= P["ac"]) else P["hi"]
        return F.pf_data(kind, which, h, Xu)
    return mk


# --------------------------------------------------------------------------------------------------------------------
# restriction of an X = 60 table to what the X = 30 reader can see
# --------------------------------------------------------------------------------------------------------------------
def restrict(cr, N30, h, x0m=0.0):
    """Crossings of columns i <= N30 - 1 with j_nd <= N30 - 2, i.e. x- <= x0m + (N30 - 1) h: the X = 30 reader's range (mutations: filter_off, filter_i_only)."""
    if mut("filter_off"):
        return cr
    m = cr["i"] <= N30 - 1
    if not mut("filter_i_only"):
        m = m & (cr["xm"] <= x0m + (N30 - 1) * h)
    return {k: v[m] for k, v in cr.items()}


def beq(a, b_):
    """Bit for bit: same shape, dtype and bytes (NaN equal to NaN)."""
    a, b_ = np.ascontiguousarray(a), np.ascontiguousarray(b_)
    if a.shape != b_.shape or a.dtype != b_.dtype:
        return False
    if a.dtype.kind == "f":
        return bool(np.array_equal(a.view(np.uint8), b_.view(np.uint8)))
    return bool(np.array_equal(a, b_))


def tables_equal(ta, tb):
    ks = sorted(set(ta) | set(tb))
    return all(k in ta and k in tb and beq(ta[k], tb[k]) for k in ks)


def rays_equal(d30, d60, n):
    return bool(beq(d30.Sp[:, :n + 1], d60.Sp[:, :n + 1]) and beq(d30.Sm[:, :n + 1], d60.Sm[:, :n + 1]))


def maxdiff(a, b_):
    with np.errstate(all="ignore"):
        x = np.abs(a.astype(float) - b_.astype(float))
        return float(np.nanmax(x)) if x.size else 0.0


# --------------------------------------------------------------------------------------------------------------------
# the control: one member on X = 30 and on X = 60 in one process, the square [0, 30]^2 compared
# --------------------------------------------------------------------------------------------------------------------
def control_run(d30, d60, h):
    """K1 rays, K2 G, K3 dead mask, K4a restricted crossings, K5 throat rows s <= N30, K3b events (report). Returns (ctl, X30 pack, X60 pack)."""
    N30 = int(d30.N)
    c30, t30, i30, f30, r30 = pl.evolve_read(d30, fcut=1e300)
    c60, t60, i60, f60, r60 = pl.evolve_read(d60, fcut=1e300)
    n = N30 + 1
    ctl = dict(N30=N30, N60=int(d60.N), h=h)
    ctl["K1"] = rays_equal(d30, d60, N30) if int(d60.N) >= N30 else False
    G60 = r60.G[:, :n, :n]
    ctl["K2"] = bool(r30.G.shape == G60.shape and beq(r30.G, G60))
    ctl["K2_maxabs"] = maxdiff(r30.G, G60) if r30.G.shape == G60.shape else None
    ctl["K2_G_scale"] = float(np.nanmax(np.abs(r30.G)))
    ctl["K3"] = bool(r30.dead.shape == r60.dead[:n, :n].shape and beq(r30.dead, r60.dead[:n, :n]))
    ctl["K3_n_dead30"], ctl["K3_n_dead60_in_square"] = int(r30.dead.sum()), int(r60.dead[:n, :n].sum())
    del r30, r60
    gc.collect()
    rc60 = restrict(c60, N30, h, i60["x0m"])
    ctl["K4a"] = tables_equal(c30, rc60)
    ctl["K4a_n"] = [int(len(c30["xp"])), int(len(rc60["xp"])), int(len(c60["xp"]))]
    if mut("throat_full"):
        ctl["K5"] = tables_equal(t30, t60)
        ctl["K5_n"] = [int(len(t30["s"])), int(len(t60["s"]))]
    else:
        m30, m60 = t30["s"] <= N30, t60["s"] <= N30
        ctl["K5"] = tables_equal({k: v[m30] for k, v in t30.items()}, {k: v[m60] for k, v in t60.items()})
        ctl["K5_n"] = [int(m30.sum()), int(m60.sum())]
    ctl["K3b_events_equal"] = bool(i30["events"] == i60["events"])
    ctl["events30"], ctl["events60"] = i30["events"], i60["events"]
    cl30 = pl.classify(c30, t30, pl.make_ctx(i30, f30))
    cl60 = pl.classify(c60, t60, pl.make_ctx(i60, f60))
    rec30, rec60 = F.summarize(cl30, i30), F.summarize(cl60, i60)
    ctl["label30"], ctl["label60"] = rec30["label"], rec60["label"]
    return ctl, (rec30, c30, t30, i30, f30), (rec60, c60, t60, i60, f60)


def control_cmd(raw, B, h, A, tag, stored=None, extra=None, i382=None):
    t0 = time.time()
    if i382 and B > 0:
        sr = next((r for r in clean_rows(F.load_pts(i382, B, h)) if r["A"] == A), None)
        if sr is not None:
            extra = dict(read_extras(sr, 1, (extra or {}).get("role", "control")), **(extra or {}))
    mk30, mk60 = real_maker(B, h, XA), real_maker(B, h, XB)
    d30, d60 = mk30(A), mk60(A)
    ctl, p30, p60 = control_run(d30, d60, h)
    ctl.update(B=B, A=A, tag=tag, mutation=MUT)
    if stored is not None and os.path.exists(os.path.join(stored, "crossings.npz")):
        cs, ts, _ = pl.load_run(stored)
        ctl["K4b"] = bool(tables_equal(p30[1], cs) and tables_equal(p30[2], ts))
        ctl["stored"] = stored
    N = int(d60.N)
    del d30, d60
    ctl["secs"] = round(time.time() - t0, 1)
    ctl["maxrss_MB"] = pl.maxrss_mb()
    p60[0]["secs"], p60[0]["maxrss_MB"] = ctl["secs"], ctl["maxrss_MB"]
    out = os.path.join(raw, "control", tag)
    os.makedirs(out, exist_ok=True)
    json.dump(jd(ctl), open(os.path.join(out, "control.json"), "w"), indent=1)
    S = Store60(raw, B, h, XB, mk60)
    rec60, c60, t60, i60, f60 = p60
    S.record(A, "read", f"rd1_{tag}", dict(extra or {}, control=True), rec60, c60, t60, i60, f60, ctl["secs"], N, True)
    print(f"control {tag} B {B:g} h {h:g} A {A!r}: " + ", ".join(f"{k} {ctl[k]}" for k in ("K1", "K2", "K3", "K4a", "K5", "K4b", "K3b_events_equal") if k in ctl)
          + f"; labels X=30 {ctl['label30']}, X=60 {ctl['label60']}; max|dG| {ctl['K2_maxabs']}; peak {ctl['maxrss_MB']} MB, {ctl['secs']} s", flush=True)
    return ctl


# --------------------------------------------------------------------------------------------------------------------
# the point store: raw/points/X<X>_B<B>_h<h>.jsonl (compat: #382's X-less name, the mutation store_xless)
# --------------------------------------------------------------------------------------------------------------------
class Store60:
    def __init__(self, root, B, h, X, maker, ps="auto", compat=False, save=True):
        self.root, self.B, self.h, self.X, self.maker, self.save = root, B, h, X, maker, save
        self.compat = compat
        if ps == "auto":
            try:
                ps = F.pstar_any(B, h)[0]
            except FileNotFoundError:
                ps = None
        self.ps = ps
        self.pre = "" if self.compat else f"X{X:g}_"
        p = self.path()
        self.rows = [json.loads(ln) for ln in open(p) if ln.strip()] if os.path.exists(p) else []
        if not self.compat:
            self.rows = [r for r in self.rows if r.get("X") == X]
        if mut("store_xless") and X == XB:
            self.rows += F.load_pts(I382_ACTIVE, B, h)
        self.byA = {r["A"]: r for r in self.rows}

    def path(self):
        return os.path.join(self.root, "points", f"{self.pre}B{self.B:g}_h{self.h:g}.jsonl")

    def rundir(self, tag):
        return os.path.join(self.root, "runs", f"{self.pre}B{self.B:g}_h{self.h:g}", tag)

    def record(self, A, kind, tag, extra, rec, cr, thr, info, fj, wall, N, save):
        row = dict(kind=kind, tag=tag, B=self.B, h=self.h, X=self.X, N=N, A=A, ps=self.ps, ratio=A / self.ps if self.ps else None,
                   delta=A - self.ps if self.ps else None, mutation=MUT, wall=wall, **(extra or {}), **rec)
        if cr is not None and self.X > XA:
            rc = restrict(cr, nodes(XA, self.h), self.h, info["x0m"])
            row["st_r"] = pl.stretches(rc["xp"], rc["rm"])
        os.makedirs(os.path.dirname(self.path()), exist_ok=True)
        with open(self.path(), "a") as f:
            f.write(json.dumps(jd(row)) + "\n")
            f.flush()
        self.rows.append(row)
        self.byA[A] = row
        if (self.save if save is None else save) and cr is not None:
            F.save_point(self.rundir(tag), rec, cr, thr, info, fj)
        print(f"  point {kind} {tag} X {self.X:g} B {self.B:g} h {self.h:g} A {A!r}: {rec['label']} (class {rec.get('cls')}, end {rec.get('end')}, "
              f"stretches {rec.get('stretches')}, X_end {rec.get('X_end')}) in {wall} s, peak {rec.get('maxrss_MB')} MB", flush=True)
        return row

    def get(self, A, kind, tag, extra=None, keep=False, save=None):
        if A in self.byA and not keep:
            return self.byA[A], None
        t0 = time.time()
        d = self.maker(A)
        N = int(d.N)
        rec, cr, thr, info, fj = F.evaluate(d)
        del d
        gc.collect()
        row = self.record(A, kind, tag, extra, rec, cr, thr, info, fj, round(time.time() - t0, 1), N, save)
        return row, (cr, thr, info, fj)


class SynthStore:
    """A store whose labels come from a function of A (no evolution): the same interface, for the logic checks."""

    def __init__(self, fn, X):
        self.fn, self.X, self.rows, self.byA = fn, X, [], {}

    def get(self, A, kind, tag, extra=None, keep=False, save=None):
        if A in self.byA:
            return self.byA[A], None
        lab = self.fn(A)
        st = [[3.6, 5.0]] + ([[20.0, 25.0]] if lab == "RC" else [])
        row = dict(kind=kind, tag=tag, X=self.X, N=0, A=A, label=lab, stretches=st, st_r=st, end="top", mutation=MUT, **(extra or {}))
        self.rows.append(row)
        self.byA[A] = row
        return row, None


# --------------------------------------------------------------------------------------------------------------------
# step 2 selection, the bracket and the bisection (the same code for the real member, the planted families and the synthetic labels)
# --------------------------------------------------------------------------------------------------------------------
def clean_rows(rows):
    return [r for r in rows if r.get("mutation") is None and r.get("label") not in (None, "ERR")]


def load_stored(i382, B, h):
    rows = clean_rows(F.load_pts(i382, B, h))
    p = os.path.join(i382, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
    return rows, (json.load(open(p)) if os.path.exists(p) else None)


def select_reads(rows, a_et, a_rc, n=NEAR, near="RC", far="LTd"):
    """Tier 1: the n nearest ET rows at or above the ET end (A ascending), the n nearest `near` rows at or below the RC end (A descending), the highest-A
    `far` row below the RC end; [(role, row)], deduplicated by A."""
    et = sorted((r for r in rows if r["label"] == "ET" and r["A"] >= a_et), key=lambda r: r["A"])[:n]
    nr = sorted((r for r in rows if r["label"] == near and r["A"] <= a_rc), key=lambda r: -r["A"])[:n]
    fr = sorted((r for r in rows if far and r["label"] == far and r["A"] < a_rc), key=lambda r: -r["A"])[:1]
    out, seen = [], set()
    for role, grp in (("ET", et), (near, nr), (far, fr)):
        for r in grp:
            if r["A"] not in seen:
                seen.add(r["A"])
                out.append((role, r))
    return out


def read_extras(r, tier, role):
    return dict(tier=tier, role=role, stored_tag=r["tag"], stored_label=r["label"], stored_stretches=r.get("stretches"), stored_end=r.get("end"), stored_X_end=r.get("X_end"))


def tier1_reads(S, rows, ed, near="RC", far="LTd", n=NEAR):
    sel = select_reads(rows, ed["lo"], ed["hi"], n, near, far)
    for role, r in sel:
        S.get(r["A"], "read", f"rd1_{r['tag']}", read_extras(r, 1, role), save=True)
    return sel


def find_bracket(rows):
    """From one row per A: the first not-ET row `o` going down from the top and the row just above it (ET). None if the top row is not ET or no row is not ET."""
    rs = sorted({r["A"]: r for r in rows}.values(), key=lambda r: -r["A"])
    for k, r in enumerate(rs):
        if r["label"] != "ET":
            return (rs[k - 1], r) if k > 0 else None
    return None


def tier1_rows(S):
    return [r for r in S.rows if (r["kind"] == "read" and r.get("tier") == 1) or r["kind"] == "bise"]


def declared_bracket(S, rows, ed, cap):
    """The X = 60 bracket from the tier-1 reads and bisection points; if the highest one is not ET, the stored ET rows above it are read in order until one is."""
    for _ in range(len(rows) + 1):
        br = find_bracket(tier1_rows(S))
        if br:
            return br
        t1 = tier1_rows(S)
        top = max((r["A"] for r in t1), default=ed["lo"])
        up = sorted((r for r in rows if r["label"] == "ET" and top < r["A"] <= cap), key=lambda r: r["A"])
        if not up:
            return None
        S.get(up[0]["A"], "read", f"rd1_{up[0]['tag']}", read_extras(up[0], 1, "ET-up"), save=True)
    return None


def bisect_stage(S, a_in, a_out, tol, stage, held):
    n = [sum(1 for r in S.rows if r["kind"] == "bise")]

    def oracle(A):
        n[0] += 1
        row, data = S.get(A, "bise", f"bise_{stage}_{n[0]:03d}", dict(stage=stage), save=False)
        if data is not None:
            held[A] = data
        return row["label"]
    if mut("bracket_swap"):
        a_in, a_out = a_out, a_in
    return F.bisect_boundary(oracle, a_in, a_out, tol, edge=True)


def bracket_json(S, stage, tol, a_in0, a_out0, lo, hi, steps, held, raw):
    """The bracket's record. The two ends keep their tables (`bisend_<stage>_in|out`); an end evaluated in an earlier process is run again and must read the same label."""
    ends = {}
    for nm, A in (("in", lo), ("out", hi)):
        row = S.byA.get(A)
        ends[nm] = dict(A=A, label=row["label"] if row else None, tag=row["tag"] if row else None)
        if not hasattr(S, "rundir") or row is None:
            continue
        if A in held:
            data = held[A]
        elif row["kind"] == "bise":
            rec, *data = F.evaluate(S.maker(A))
            ends[nm]["rerun_label"] = rec["label"]
            ends[nm]["rerun_equal"] = bool(rec["label"] == row["label"] and rec["stretches"] == row["stretches"])
            data = tuple(data)
        else:
            continue
        cr, thr, info, fj = data
        F.save_point(S.rundir(f"bisend_{stage}_{nm}"), row, cr, thr, info, fj)
    n_new = sum(1 for r in S.rows if r["kind"] == "bise" and r.get("stage") == stage)
    res = dict(B=getattr(S, "B", None), h=getattr(S, "h", None), X=S.X, stage=stage, tol=tol, a_in0=a_in0, a_out0=a_out0, lo=lo, hi=hi, width=abs(hi - lo), ends=ends,
               n_steps=len(steps), n_new=n_new, labels_seen=sorted({s.get("label") for s in steps if "label" in s}), mutation=MUT)
    if raw:
        p = os.path.join(raw, "bisect", f"X{S.X:g}_B{S.B:g}_h{S.h:g}_{stage}.json")
        os.makedirs(os.path.dirname(p), exist_ok=True)
        json.dump(jd(res), open(p, "w"), indent=1)
    return res


def pipeline(S, rows, ed, cap, tol, tol_fine=None, near="RC", far="LTd", raw=None, n=NEAR):
    """Tier 1 reads, the declared bracket, the bisection to tol and, if tol_fine, on to tol_fine. Returns (declared, fine) bracket dicts (None if no bracket)."""
    tier1_reads(S, rows, ed, near, far, n)
    br = declared_bracket(S, rows, ed, cap)
    if br is None:
        print(f"pipeline X {S.X:g}: no ET read above a not-ET read; no bracket", flush=True)
        return None, None
    held = {}
    a_in, a_out = br[0]["A"], br[1]["A"]
    lo, hi, steps = bisect_stage(S, a_in, a_out, tol, "decl", held)
    dec = bracket_json(S, "decl", tol, a_in, a_out, lo, hi, steps, held, raw)
    print(f"pipeline X {S.X:g}: declared bracket [{lo!r}, {hi!r}] width {dec['width']:.3e}, ends {dec['ends']['in']['label']} | {dec['ends']['out']['label']}, {dec['n_new']} bisection runs", flush=True)
    fin = None
    if tol_fine:
        held2 = {}
        lo2, hi2, steps2 = bisect_stage(S, lo, hi, tol_fine, "fine", held2)
        fin = bracket_json(S, "fine", tol_fine, lo, hi, lo2, hi2, steps2, held2, raw)
        print(f"pipeline X {S.X:g}: fine bracket [{lo2!r}, {hi2!r}] width {fin['width']:.3e}, ends {fin['ends']['in']['label']} | {fin['ends']['out']['label']}, {fin['n_new']} bisection runs", flush=True)
    return dec, fin


def edge_mid(j):
    return 0.5 * (j["lo"] + j["hi"])


def shift(ed30, ed60):
    """The edge's shift from X = 30 to X = 60 (bracket midpoints), the two widths and whether the brackets are resolved apart."""
    s = edge_mid(ed60) - edge_mid(ed30)
    if mut("shift_sign"):
        s = -s
    w = ed30["width"] + ed60["width"]
    return dict(shift=s, w30=ed30["width"], w60=ed60["width"], resolved=bool(abs(s) > SHIFT_RES * w))


# --------------------------------------------------------------------------------------------------------------------
# the log law (#382): start of the second stretch = c + s ln(ae - A), frozen
# --------------------------------------------------------------------------------------------------------------------
def frozen_cmd(raw, i382, bs=BS, h=H):
    out = {}
    for B in bs:
        ae, wd, rows = F.es_rows(i382, B, h)
        s, c, rms = F.es_fit([x[0] for x in rows], [x[1] for x in rows])
        out[f"{B:g}"] = dict(B=B, h=h, ae=ae, width=wd, n=len(rows), s=s, c=c, rms=rms, bar=LAW_BAR * rms, start_min=LAW_MIN,
                             dist_start27=math.exp((27.0 - c) / s), dist_start30=math.exp((30.0 - c) / s), dist_start60=math.exp((60.0 - c) / s),
                             tags=[x[3] for x in rows])
    p = os.path.join(raw, "law_frozen.json")
    if os.path.exists(p):
        print(f"{p} exists; not overwritten")
        return
    json.dump(jd(out), open(p, "w"), indent=1)
    print(json.dumps(jd(out), indent=1))


def law_pred(law, A, origin=None):
    s = law["s"] * (1.2 if mut("law_s") else 1.0)
    return law["c"] + s * math.log((law["ae"] if origin is None else origin) - A)


def fine_origin(raw, B, h):
    """The X = 60 fine bracket's midpoint and width (the origin of the law in K10), or None."""
    p = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_fine.json")
    if not os.path.exists(p):
        return None
    j = json.load(open(p))
    return edge_mid(j), j["width"]


def fit_origin(law, pts):
    """K10o: (c, s) frozen, the origin a0 the only free parameter: the a0 > max A that minimizes the sum of squared start residuals of pts [(A, start)]. Returns (a0, max |res|, rms)."""
    from scipy.optimize import minimize_scalar
    s_ = law["s"] * (1.2 if mut("law_s") else 1.0)
    A = np.array([p_[0] for p_ in pts])
    st = np.array([p_[1] for p_ in pts])
    amax = float(A.max())

    def sse(u):
        return float(np.sum((st - (law["c"] + s_ * np.log(amax + np.exp(u) - A))) ** 2))
    us = np.linspace(math.log(1e-18), math.log(1e-6), 4001)
    k = int(np.argmin([sse(u) for u in us]))
    r = minimize_scalar(sse, bounds=(us[max(k - 1, 0)], us[min(k + 1, len(us) - 1)]), method="bounded", options=dict(xatol=1e-12))
    a0 = amax + math.exp(r.x)
    res = st - (law["c"] + s_ * np.log(a0 - A))
    return a0, float(np.max(np.abs(res))), float(math.sqrt(np.mean(res ** 2)))


def law_residuals(law, rows, stored_A, origin=None):
    """New X = 60 RC records (bisection and ladder) below the origin (default #382's ae), A not in the stored set: (A, dist, start, pred, residual)."""
    o = law["ae"] if origin is None else origin
    out = []
    for r in rows:
        if r["kind"] not in ("bise", "ladder") or r["label"] != "RC" or len(r["stretches"]) < 2 or r["A"] in stored_A or r["A"] >= o:
            continue
        st = r["stretches"][1][0]
        pr = law_pred(law, r["A"], o)
        out.append(dict(A=r["A"], dist=o - r["A"], start=st, pred=pr, res=st - pr, tag=r["tag"], stage=r.get("stage")))
    return out


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def px2_logic():
    """PX2: the selection, the bracket and the shift on synthetic labels with a known shift (no evolution). ET above a30 on X = 30 and above a60 = a30 + dlt on X = 60."""
    a30 = 0.4000012345
    for dlt, cid in ((3e-7, "PX2a"), (0.0, "PX2b")):
        a60 = a30 + dlt
        s30 = SynthStore(lambda A: "ET" if A > a30 else "RC", XA)
        lo, hi, _ = F.bisect_boundary(lambda A: s30.get(A, "bise", "s30")[0]["label"], 0.5, 0.3, 1e-12, edge=True)
        ed30 = dict(lo=lo, hi=hi, width=abs(hi - lo))
        s60 = SynthStore(lambda A: "ET" if A > a60 else "RC", XB)
        dec, _ = pipeline(s60, list(s30.rows), ed30, 1.0, 1e-12, None, raw=None, far=None)
        if dec is None:
            check(cid, f"synthetic labels, the X = 60 edge {dlt:g} above the X = 30 edge: a bracket is found", False)
            continue
        sh = shift(ed30, dec)
        ok = dec["width"] <= 1e-12 * (1 + 1e-9) and dec["ends"]["in"]["label"] == "ET" and dec["ends"]["out"]["label"] != "ET" and dec["hi"] <= a60 <= dec["lo"] \
            and abs(sh["shift"] - dlt) <= 2e-12 and sh["resolved"] == (dlt > 0)
        check(cid, f"synthetic labels, X = 30 edge {a30!r}, X = 60 edge {dlt:g} above it: the X = 60 bracket holds the edge to 1e-12 (ET above, not ET below), "
              f"the shift is {dlt:g} +- 2e-12, resolved {'yes' if dlt > 0 else 'no'}", ok,
              f"bracket [{dec['hi']!r}, {dec['lo']!r}] holds {a60!r}, shift {sh['shift']:.3e}, resolved {sh['resolved']}, bisection runs {dec['n_new']}")


def px4_law():
    """PX4: a planted law start = c + s ln(dist) recovered by the fit, frozen, and the out-of-sample residuals of the real prediction code."""
    ae, c0, s0 = 0.3, -3.4, -0.95
    d = np.logspace(-10.0, -5.0, 21)
    st = c0 + s0 * np.log(d)
    s_, c_, r_ = F.es_fit(d, st)
    law = dict(ae=ae, s=s_, c=c_, rms=r_)
    As = [ae - dd for dd in (1e-12, 1e-13, 1e-14, 1e-15)]                         # the truth is planted on the representable distance ae - A
    new = [dict(kind="bise", label="RC", A=A, stretches=[[3.6, 5.0], [c0 + s0 * math.log(ae - A), 40.0]], tag="n", stage="x") for A in As]
    res = law_residuals(law, new, set())
    mx = max(abs(r["res"]) for r in res) if res else float("inf")
    check("PX4", "planted law start = -3.4 - 0.95 ln(dist), 21 points from 1e-10 to 1e-5: the fit returns it, and the frozen prediction gives the starts at distances 1e-12 to 1e-15 to 1e-6",
          abs(s_ - s0) < 1e-9 and abs(c_ - c0) < 1e-7 and len(res) == 4 and mx < 1e-6, f"s {s_:+.9f}, c {c_:.7f}, rms {r_:.1e}, max |residual| {mx:.2e}")


def px4b_k10():
    """PX4b: K10's code on planted records. The law start = -3.4 - 0.95 ln(dist) from an edge 3e-11 below #382's ae (the real edge is known only to the X = 30 bracket), the
    ladder's 29 points below it, starts rounded to h = 0.01: K10 passes and K10lit (origin ae) fails."""
    c0, s0 = -3.4, -0.95
    ae = 0.05
    e = ae - 3.0e-11
    w = 1.0e-16
    law = dict(c=c0, s=s0, rms=0.02, bar=LAW_BAR * 0.02, ae=ae)
    rows = []
    for k in range(LAD_N):
        A = e - 10.0 ** (LAD_LO + k * LAD_STEP)
        rows.append(dict(kind="ladder", label="RC", A=A, tag=f"lad_{k:02d}", stage="ladder", stretches=[[3.6, 5.0], [round(c0 + s0 * math.log(e - A), 2), 40.0]]))
    global results
    keep = results
    results = []
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        k10_checks(law, rows, set(), (e, w), 0.0, pre="PX4b-")
    got = {r[0]: r[1] for r in results}
    results = keep
    check("PX4b", "planted ladder records through K10's code: K10 passes (origin the measured edge) and K10lit fails (origin #382's ae, 3e-11 away)",
          got.get("PX4b-K10") is True and got.get("PX4b-K10lit") is False, f"K10 {got.get('PX4b-K10')}, K10lit {got.get('PX4b-K10lit')}, K10o {got.get('PX4b-K10o')}, K10b {got.get('PX4b-K10b')}")


def px5_classifier():
    """PX5: the classifier on synthetic X = 60 tables (a second stretch beyond x+ = 30 reads RC on 60 and ET on 30; LT, LTd, the end causes)."""
    h = 0.01
    g60, g30 = pl.throat_tab(h, XB, 0.05), pl.throat_tab(h, XA, 0.05)
    c60, c30 = pl.syn_ctx(h, XB), pl.syn_ctx(h, XA)
    segs = [(3.6, 5.0, -0.1), (35.0, 40.0, -0.2)]
    t40 = pl.table(h, 40.0, [(3.6, 99, -0.2)])
    cases = [
        ("X = 60: a second stretch at 35-40 reads RC", pl.table(h, XB, segs), g60, c60, "RC"),
        ("X = 30: the same table cut at x+ = 30 reads ET", pl.table(h, XA, segs), g30, c30, "ET"),
        ("X = 60: one stretch 3.6-5.0, then positive reads ET", pl.table(h, XB, [(3.6, 5.0, -0.1)]), g60, c60, "ET"),
        ("X = 60: trapped from 3.6 to the end reads LT", pl.table(h, XB, [(3.6, 99, -0.2)]), g60, c60, "LT"),
        ("X = 60: trapped to the last crossing at 40, dead nodes 2 cells above, reads LTd", t40, g60, pl.syn_ctx(h, XB, 2, t40), "LTd"),
        ("X = 60: trapped to the last crossing at 40, no dead node, reads U", t40, g60, c60, "U"),
        ("X = 60: crossings end at 9, the curve leaves through the top, one stretch, reads ET",
         pl.table(h, 9.0, [(3.6, 5.0, -0.1)], xm=lambda x: np.where(x > 8.5, XB - 2 * h - (9.0 - x) * 3.0, x)), g60, c60, "ET"),
    ]
    bad = []
    for name, cr, thr, cx, want in cases:
        got = F.label_of(pl.classify(cr, thr, cx))
        if got != want:
            bad.append(f"{name}: {got} not {want}")
    check("PX5", f"classifier on {len(cases)} synthetic X = 60 tables (RC beyond 30, ET cut at 30, ET, LT, LTd, top end)", not bad, "; ".join(bad))


def px1_checks(raw, h):
    """PX1: planted data on X = 60 at h = 0.01 read as planted (Roberts ET, Schwarzschild r_h = 4 LT, r_h = 1 LTd), N = 6000; PX1b: the control's equalities on exact data."""
    want = dict(roberts="ET", schwL4="LT", schwL1="LTd")
    for nm, lab in want.items():
        p = os.path.join(raw, "planted", f"{nm}_X60_h{h:g}", "control.json")
        if not os.path.exists(p):
            continue
        c = json.load(open(p))
        check("PX1", f"planted {nm} on X = 60 at h = {h:g} (N = {c['N60']}) reads {lab} (and on X = 30 {lab})", c["label60"] == lab and c["label30"] == lab and c["N60"] == nodes(XB, h),
              f"X = 60: {c['label60']}, X = 30: {c['label30']}")
        ks = ("K1", "K2", "K3", "K4a", "K5")
        check("PX1b", f"planted {nm}: the control equalities hold on exact data ({', '.join(ks)})", all(c.get(k) for k in ks), ", ".join(f"{k} {c.get(k)}" for k in ks))


def px3_checks(raw, h):
    """PX3: a planted family through the real pipeline (real evolve on X = 30 and 60): the bracket holds the switch, ends ET and LT, the shift is 0 within the widths."""
    p = os.path.join(raw, "planted", f"pipe_dn_h{h:g}", "pipe.json")
    if not os.path.exists(p):
        return
    j = json.load(open(p))
    d, e = j["declared"], j["stored"]
    ac = j["ac"]
    ok = d["width"] <= j["tol"] * (1 + 1e-9) and d["hi"] <= ac <= d["lo"] and d["ends"]["in"]["label"] == "ET" and d["ends"]["out"]["label"] == "LT" and j["n_new"] > 0 \
        and all(r["X"] == XB and r["N"] == nodes(XB, j["h"]) for r in j["rows60"])
    check("PX3", f"planted family 'dn' (data switch at {ac!r}) through the real pipeline on X = 60 at h = {j['h']:g}: the bracket (ET | LT) holds the switch to {j['tol']:g}, "
          f"records on X = 60 with N = {nodes(XB, j['h'])}, new runs {j['n_new']}", ok, f"[{d['hi']!r}, {d['lo']!r}] width {d['width']:.2e}, ends {d['ends']['in']['label']} | {d['ends']['out']['label']}")
    sh = j["shift"]
    check("PX3b", f"planted family 'dn': the shift between the stored X = 30 edge and the X = 60 edge is zero within the widths (|shift| {abs(sh['shift']):.2e} <= {SHIFT_RES:g} x ({sh['w30']:.2e} + {sh['w60']:.2e}))",
          abs(sh["shift"]) <= SHIFT_RES * (sh["w30"] + sh["w60"]) and not sh["resolved"], f"shift {sh['shift']:.3e}, resolved {sh['resolved']}")
    k6 = [r for r in j["rows60"] if r.get("kind") == "read" and r.get("stored_stretches") is not None and r["st_r"] != r["stored_stretches"]]
    check("PX3c", "planted family 'dn': every tier-1 read's restricted stretches equal the stored X = 30 stretches (K6's code on exact data)", not k6, f"{len(k6)} differ")


def rows60_of(raw, B, h):
    p = os.path.join(raw, "points", f"X{XB:g}_B{B:g}_h{h:g}.jsonl")
    return [json.loads(ln) for ln in open(p) if ln.strip()] if os.path.exists(p) else []


def control_checks(raw, B, h):
    d = os.path.join(raw, "control")
    if not os.path.isdir(d):
        return
    for tag in sorted(os.listdir(d)):
        p = os.path.join(d, tag, "control.json")
        if not os.path.exists(p):
            continue
        c = json.load(open(p))
        if c.get("B") != B or c.get("h") != h:
            continue
        what = f"B {B:g} h {h:g} {tag} (A {c['A']!r})"
        check("K1", f"{what}: the rays Sp, Sm of the X = 60 run equal the X = 30 run's on the common nodes, bit for bit", c["K1"], "")
        check("K2", f"{what}: G of the X = 60 run on [0, 30]^2 equals the X = 30 run's bit for bit", c["K2"], f"max |dG| {c['K2_maxabs']}, G scale {c['K2_G_scale']:.3g}")
        check("K3", f"{what}: the dead mask on [0, 30]^2 is equal", c["K3"], f"dead nodes {c['K3_n_dead30']} and {c['K3_n_dead60_in_square']}")
        check("K4a", f"{what}: the X = 60 crossings with i <= {c['N30'] - 1} and x- <= {(c['N30'] - 1) * h:.2f} equal the X = 30 rerun's table bit for bit", c["K4a"],
              f"rows {c['K4a_n'][0]} (X = 30), {c['K4a_n'][1]} (restricted), {c['K4a_n'][2]} (X = 60 all)")
        check("K5", f"{what}: the throat rows with s <= {c['N30']} are equal bit for bit", c["K5"], f"rows {c['K5_n']}")
        if "K4b" in c:
            check("K4b", f"{what}: the X = 30 rerun's crossing and throat tables equal #382's stored tables bit for bit", c["K4b"], c.get("stored", ""))
        check("K3b", f"{what}: the first events (from the grid's first trapped cell) are equal on X = 30 and X = 60", c["K3b_events_equal"], f"X = 30 {c['events30']}; X = 60 {c['events60']}", gate=False)


def mono_violations(rows, cap):
    """Tags of the ET records below the first not-ET record, going down in A from the top (records with A <= cap)."""
    seq = sorted({r["A"]: r for r in rows if r["A"] <= cap}.values(), key=lambda r: -r["A"])
    first = next((k for k, r in enumerate(seq) if r["label"] != "ET"), None)
    return [r["tag"] for r in (seq[first:] if first is not None else []) if r["label"] == "ET"]


def px2c_mono():
    """PX2c: the monotonicity check on synthetic records: clean, and with one ET record planted below the first RC."""
    ok_rows = [dict(A=a, label=l, tag=f"t{k}") for k, (a, l) in enumerate([(0.9, "ET"), (0.8, "ET"), (0.7, "RC"), (0.6, "RC"), (0.5, "LTd")])]
    bad_rows = ok_rows + [dict(A=0.65, label="ET", tag="dip")]
    a, b_ = mono_violations(ok_rows, 1.0), mono_violations(bad_rows, 1.0)
    check("PX2c", "synthetic records: the monotonicity check passes ET, ET, RC, RC, LTd and flags an ET planted below the first RC", a == [] and b_ == ["dip"], f"clean {a}, planted {b_}")


def read_checks(raw, B, h, i382):
    rows = rows60_of(raw, B, h)
    if not rows:
        check("K12", f"B {B:g} h {h:g}: X = 60 records exist (the tier-1 re-reads were run on X = 60)", False, "no X = 60 record in the point store")
        return
    rd = [r for r in rows if r["kind"] == "read"]
    n = nodes(XB, h)
    bad7 = [r["tag"] for r in rows if r.get("X") != XB or r.get("N") != n]
    check("K7", f"B {B:g} h {h:g}: all {len(rows)} X = 60 records carry X = 60 and N = {n}", not bad7, f"bad {bad7[:5]}")
    err = [r["tag"] for r in rows if r["label"] == "ERR"]
    check("K11", f"B {B:g} h {h:g}: no X = 60 record is an error", not err, f"errors {err[:5]}")
    k6 = [r for r in rd if r.get("stored_stretches") is not None and r.get("st_r") != r["stored_stretches"]]
    check("K6", f"B {B:g} h {h:g}: for all {len(rd)} re-reads the stretches of the X = 60 crossings restricted to the X = 30 reader's range equal the stored X = 30 stretches exactly",
          not k6, f"differ: {[r['tag'] for r in k6][:6]}")
    t1 = [r for r in rd if r.get("tier") == 1]
    if t1:
        nE = sum(1 for r in t1 if r["stored_label"] == "ET")
        nR = sum(1 for r in t1 if r["stored_label"] == "RC")
        nL = sum(1 for r in t1 if r["stored_label"] == "LTd")
        check("K13", f"B {B:g} h {h:g}: tier 1 has at least 3 ET, 3 RC and 1 LTd re-reads", nE >= 3 and nR >= 3 and nL >= 1, f"ET {nE}, RC {nR}, LTd {nL}")
    cap = rows[0]["ps"] if rows[0].get("ps") else 1e9
    mono = mono_violations(rows, cap)
    check("K9", f"B {B:g} h {h:g}: along A the X = 60 labels are ET down to one A and not ET below it (no ET below the first not-ET)", not mono, f"ET below: {mono[:6]}", gate=False)


def bisect_checks(raw, B, h, i382):
    rows = rows60_of(raw, B, h)
    by = {r["A"]: r for r in rows}
    for stage, tol, gate in (("decl", TOL, True), ("fine", TOL_FINE, False)):
        p = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_{stage}.json")
        if not os.path.exists(p):
            continue
        j = json.load(open(p))
        li, lo_ = by.get(j["lo"], {}).get("label"), by.get(j["hi"], {}).get("label")
        ok = j["width"] <= tol * (1 + 1e-9) and li == "ET" and lo_ not in (None, "ET")
        check("K8" if gate else "K8f", f"B {B:g} h {h:g}: the {'declared' if gate else 'fine'} X = 60 bracket is at most {tol:g} wide, ET on the high end and not ET on the low end", ok,
              f"[{j['hi']!r}, {j['lo']!r}] width {j['width']:.3e}, ends {li} | {lo_}, {j['n_new']} new runs", gate=gate)


def law_checks(raw, B, h, i382):
    """K10 (gate): (c, s) frozen, the origin the midpoint of the X = 60 fine bracket (measured before the ladder, not refit); the records are the new X = 60 RC
    records with a second stretch starting beyond LAW_MIN and dist >= |s| w / bar (the origin's half width then moves the prediction by at most bar / 2).
    K10lit: the same with #382's own ae as origin (the literal reading; ae is known to the X = 30 bracket width, 6e-11 to 8e-11). K10o: the origin refit.
    K10b: every new RC record with dist >= the same limit, any start (the selection on the start is then removed)."""
    fp = os.path.join(raw, "law_frozen.json")
    if not os.path.exists(fp):
        return
    law = json.load(open(fp))[f"{B:g}"]
    ae, wd, es = F.es_rows(i382, B, h)
    s, c, rms = F.es_fit([x[0] for x in es], [x[1] for x in es])
    check("LAW0", f"B {B:g}: the frozen (c, s, rms) equal the fit recomputed from #382's stored rows", abs(s - law["s"]) < 1e-12 and abs(c - law["c"]) < 1e-12 and abs(rms - law["rms"]) < 1e-12 and ae == law["ae"],
          f"frozen s {law['s']:+.4f}, c {law['c']:.4f}, rms {law['rms']:.4f}; recomputed s {s:+.4f}, c {c:.4f}, rms {rms:.4f}")
    rows = rows60_of(raw, B, h)
    stored_A = {r["A"] for r in F.load_pts(i382, B, h)}
    k10_checks(law, rows, stored_A, fine_origin(raw, B, h), B)


def k10_checks(law, rows, stored_A, fo, B, pre=""):
    lit = [r for r in law_residuals(law, rows, stored_A) if r["start"] > LAW_MIN]
    if lit:
        check(pre + "K10lit", f"B {B:g}: origin = #382's ae: the {len(lit)} new X = 60 RC records with start > {LAW_MIN:g} are predicted to {law['bar']:.4f}", max(abs(r["res"]) for r in lit) <= law["bar"],
              f"max |residual| {max(abs(r['res']) for r in lit):.3f}; dist {min(r['dist'] for r in lit):.2e} to {max(r['dist'] for r in lit):.2e}", gate=False)
    if fo is None:
        print(f"[not tested] {pre}K10: B {B:g}: no X = 60 fine bracket (the origin)", flush=True)
        return
    e, w = fo
    dmin = abs(law["s"]) * w / law["bar"]
    res = [r for r in law_residuals(law, rows, stored_A, e) if r["dist"] >= dmin]
    q = [r for r in res if r["start"] > LAW_MIN]
    if res:
        mxa = max(abs(r["res"]) for r in res)
        check(pre + "K10b", f"B {B:g}: origin = the X = 60 fine edge {e!r}: all {len(res)} new RC records with dist >= {dmin:.2e}, any start, against the same bar", mxa <= law["bar"],
              f"max |residual| {mxa:.4f}; starts {min(r['start'] for r in res):.2f} to {max(r['start'] for r in res):.2f}", gate=False)
    if len(q) >= 3:
        a0, mxo, rmso = fit_origin(law, [(r["A"], r["start"]) for r in q])
        check(pre + "K10o", f"B {B:g}: (c, s) frozen, the origin refit to the {len(q)} records of K10: the residuals stay within {law['bar']:.4f}", mxo <= law["bar"],
              f"origin {a0!r} = fine edge {a0 - e:+.3e}; max |residual| {mxo:.4f}, rms {rmso:.4f}", gate=False)
    if len(q) < 3:
        print(f"[not tested] {pre}K10: B {B:g}: {len(q)} new X = 60 RC records with start > {LAW_MIN:g} and dist >= {dmin:.2e} (3 needed; {len(res)} new RC records have dist >= {dmin:.2e})", flush=True)
        return
    mx = max(abs(r["res"]) for r in q)
    check(pre + "K10", f"B {B:g}: the frozen law, origin the X = 60 fine edge {e!r} (width {w:.1e}), predicts the second stretch's start at the {len(q)} new X = 60 RC records with start > {LAW_MIN:g} "
          f"and dist >= {dmin:.2e} to {law['bar']:.4f} (= {LAW_BAR:g} x #382's rms {law['rms']:.4f})",
          mx <= law["bar"], f"max |residual| {mx:.4f}; starts {min(r['start'] for r in q):.2f} to {max(r['start'] for r in q):.2f}; dist {min(r['dist'] for r in q):.2e} to {max(r['dist'] for r in q):.2e}")


def shift_checks(raw, B, h, i382):
    p60 = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_decl.json")
    p30 = os.path.join(i382, "bisect", f"B{B:g}_h{h:g}_dn_et.json")
    if not (os.path.exists(p60) and os.path.exists(p30)):
        return
    j60, j30 = json.load(open(p60)), json.load(open(p30))
    sh = shift(j30, j60)
    check("SH0", f"B {B:g}: the declared X = 60 bracket overlaps or lies above the X = 30 bracket (the edge does not move down)", sh["shift"] >= -SHIFT_RES * (sh["w30"] + sh["w60"]),
          f"shift {sh['shift']:+.3e} (midpoints), widths {sh['w30']:.2e} and {sh['w60']:.2e}, resolved {sh['resolved']}", gate=False)
    f30 = os.path.join(raw, "bisect", f"X{XA:g}_B{B:g}_h{h:g}_fine.json")
    f60 = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_fine.json")
    fp = os.path.join(raw, "law_frozen.json")
    if os.path.exists(f30) and os.path.exists(f60) and os.path.exists(fp):
        a, b_ = json.load(open(f30)), json.load(open(f60))
        sf = shift(a, b_)
        law = json.load(open(fp))[f"{B:g}"]
        pred = math.exp((30.0 - law["c"]) / law["s"]) - math.exp((60.0 - law["c"]) / law["s"])
        q = sf["shift"] / pred if pred > 0 else float("nan")
        ok = sf["shift"] > 0 and abs(math.log(q)) <= FIN_BAR if q > 0 else False
        check("SH", f"B {B:g}: the fine edge's shift X = 30 to X = 60 is {sf['shift']:.3e} (widths {sf['w30']:.1e}, {sf['w60']:.1e}); the frozen law predicts {pred:.3e} (within a factor 4)", ok,
              f"ratio {q:.3f}, resolved {sf['resolved']}", gate=False)


GROUPS = ("logic", "px1", "px3", "control", "reads", "bisect", "law", "shift")


def analyze_cmd(raw, bs, h, i382, planted=True, groups=GROUPS):
    global results
    results = []
    pl.results = []
    print(f"settled_mass_prompt_x60.py analyze {raw}: numpy {np.__version__}, B {bs}, h {h:g}, groups {','.join(groups)}, mutation {MUT}", flush=True)
    if planted and "px1" in groups:
        px1_checks(raw, h)
    if planted and "px3" in groups:
        px3_checks(raw, h)
    if "logic" in groups:
        px2_logic()
        px2c_mono()
        px4_law()
        px4b_k10()
        px5_classifier()
    for B in bs:
        if "control" in groups:
            control_checks(raw, B, h)
        if "reads" in groups:
            read_checks(raw, B, h, i382)
        if "bisect" in groups:
            bisect_checks(raw, B, h, i382)
        if "law" in groups:
            law_checks(raw, B, h, i382)
        if "shift" in groups:
            shift_checks(raw, B, h, i382)
    bad = [r for r in results if not r[1] and r[2]]
    print(f"\n{len(results)} checks, failed {sorted({r[0] for r in bad})}; mutation {MUT}", flush=True)
    return 1 if bad else 0


# --------------------------------------------------------------------------------------------------------------------
# report: steps 2 to 5 as tables
# --------------------------------------------------------------------------------------------------------------------
def fs(st):
    return ", ".join(f"{a:.2f}-{c:.2f}" for a, c in st) or "-"


def report_cmd(raw, bs, h, i382):
    for B in bs:
        rows = rows60_of(raw, B, h)
        rows30, ed30 = load_stored(i382, B, h)
        if not rows or ed30 is None:
            continue
        ae = edge_mid(ed30)
        print(f"\nB {B:g} h {h:g}: X = 30 edge midpoint {ae!r} (bracket [{ed30['hi']!r}, {ed30['lo']!r}], width {ed30['width']:.3e}); {len(rows)} X = 60 records")
        print("step 2: re-reads, A descending (dist = X = 30 edge midpoint - A; labels X = 30 -> X = 60; stretches X = 60 [x+]; end causes)")
        print(f"  {'stored tag':<13} {'role':<5} {'A':<22} {'dist':>10}  {'30':<4} {'60':<4} {'end30':<7} {'end60':<7} {'X_end60':>8}  stretches X = 60")
        for r in sorted((r for r in rows if r["kind"] == "read"), key=lambda r: -r["A"]):
            print(f"  {r.get('stored_tag', '-'):<13} {r.get('role', '-'):<5} {r['A']:<22.16g} {ae - r['A']:>10.3e}  {r.get('stored_label', '-'):<4} {r['label']:<4} {str(r.get('stored_end')):<7} {str(r['end']):<7} "
                  f"{(r['X_end'] or 0):>8.3f}  {fs(r['stretches'])}")
        for stage in ("decl", "fine"):
            p = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_{stage}.json")
            if os.path.exists(p):
                j = json.load(open(p))
                print(f"step 3 ({'declared' if stage == 'decl' else 'fine, post hoc'}): X = 60 bracket [{j['hi']!r}, {j['lo']!r}] width {j['width']:.3e}, ends {j['ends']['in']['label']} | {j['ends']['out']['label']}, "
                      f"{j['n_new']} new runs; midpoint {edge_mid(j)!r}")
        pl_ = os.path.join(raw, "bisect", f"X{XB:g}_B{B:g}_h{h:g}_decl.json")
        if os.path.exists(pl_):
            sh = shift(ed30, json.load(open(pl_)))
            print(f"  shift of the edge X = 30 -> X = 60 (midpoints): {sh['shift']:+.3e}; widths {sh['w30']:.3e}, {sh['w60']:.3e}; resolved apart: {sh['resolved']}")
        fp = os.path.join(raw, "law_frozen.json")
        if os.path.exists(fp):
            law = json.load(open(fp))[f"{B:g}"]
            fo = fine_origin(raw, B, h)
            e, w = fo if fo else (None, None)
            res = law_residuals(law, rows, {r["A"] for r in F.load_pts(i382, B, h)}, e)
            dmin = abs(law["s"]) * w / law["bar"] if fo else 0.0
            print(f"step 4: frozen law start = {law['c']:.4f} + ({law['s']:.4f}) ln(dist), rms {law['rms']:.4f}, bar {law['bar']:.4f}; origin the X = 60 fine edge {e!r}"
                  f" (width {w}); dist >= {dmin:.2e} counts; new X = 60 RC records below the origin: {len(res)}")
            for r in sorted(res, key=lambda r: r["dist"], reverse=True):
                print(f"   {r['tag']:<16} {str(r.get('stage')):<7} dist {r['dist']:.4e}  start {r['start']:7.3f}  predicted {r['pred']:7.3f}  residual {r['res']:+.4f}"
                      f"{'  (start > %g)' % LAW_MIN if r['start'] > LAW_MIN else ''}{'  (dist < limit)' if r['dist'] < dmin else ''}")
        print("step 5: end causes and late stretches on X = 60")
        ends = {}
        for r in rows:
            ends.setdefault((r["label"], r["end"]), []).append(r["tag"])
        for (lab, en), tg in sorted(ends.items(), key=lambda x: str(x)):
            print(f"   {lab:<4} end {str(en):<8} {len(tg)} records")
        late = [r["tag"] for r in rows if r["label"] == "ET" and any(s[1] > XA for s in r["stretches"])]
        print(f"   ET records with a trapped stretch ending after x+ = 30: {len(late)} {late[:6]}")
    return 0


# --------------------------------------------------------------------------------------------------------------------
# commands
# --------------------------------------------------------------------------------------------------------------------
def reads_cmd(raw, B, h, i382, tier):
    rows, ed = load_stored(i382, B, h)
    S = Store60(raw, B, h, XB, real_maker(B, h, XB))
    done = {r["A"] for r in S.rows}
    t1 = select_reads(rows, ed["lo"], ed["hi"]) if ed else []
    if tier in ("1", "all") and ed:
        for role, r in t1:
            S.get(r["A"], "read", f"rd1_{r['tag']}", read_extras(r, 1, role), save=True)
    if tier in ("2", "all"):
        ae = edge_mid(ed) if ed else 0.0
        first = {r["A"] for _, r in t1}
        rest = sorted((r for r in rows if r["A"] not in first), key=lambda r: abs(ae - r["A"]))
        for r in rest:
            S.get(r["A"], "read", f"rd2_{r['tag']}", read_extras(r, 2, "rest"), save=False)
    print(f"reads B {B:g} h {h:g} tier {tier}: {len(S.rows)} X = 60 records ({len(S.rows) - len(done)} new)", flush=True)


def bisect_cmd(raw, B, h, i382, tol, fine):
    rows, ed = load_stored(i382, B, h)
    S = Store60(raw, B, h, XB, real_maker(B, h, XB))
    cap = S.ps if S.ps else max(r["A"] for r in rows)
    pipeline(S, rows, ed, cap, tol, fine, raw=raw)


def ladder_cmd(raw, B, h, i382):
    """The ladder: X = 60 records at A = e - d, e the fine bracket's midpoint, d = 10^(LAD_LO + k LAD_STEP); new RC records for step 4."""
    fo = fine_origin(raw, B, h)
    if fo is None:
        raise SystemExit("no X = 60 fine bracket; run bisect --fine first")
    e = fo[0]
    S = Store60(raw, B, h, XB, real_maker(B, h, XB))
    for k in range(LAD_N):
        d = 10.0 ** (LAD_LO + k * LAD_STEP)
        S.get(e - d, "ladder", f"lad_{k:02d}", dict(stage="ladder", d_nom=d, origin=e), save=False)
    print(f"ladder B {B:g} h {h:g}: origin {e!r}, {LAD_N} points d from {10.0 ** LAD_LO:.2e} to {10.0 ** (LAD_LO + (LAD_N - 1) * LAD_STEP):.2e}; {len(S.rows)} X = 60 records", flush=True)


def fine30_cmd(raw, B, h, i382, fine):
    rows, ed = load_stored(i382, B, h)
    S = Store60(raw, B, h, XA, real_maker(B, h, XA))
    held = {}
    lo, hi, steps = bisect_stage(S, ed["lo"], ed["hi"], fine, "fine", held)
    j = bracket_json(S, "fine", fine, ed["lo"], ed["hi"], lo, hi, steps, held, raw)
    print(f"fine30 B {B:g} h {h:g}: X = 30 bracket [{hi!r}, {lo!r}] width {j['width']:.3e}, ends {j['ends']['in']['label']} | {j['ends']['out']['label']}, {j['n_new']} bisection runs", flush=True)


def edge30_cmd(raw, B, h, a_in, a_out, tol):
    """Development: a stored X = 30 table in #382's layout (points/B<B>_h<h>.jsonl, bisect/B<B>_h<h>_dn_et.json) from an ET point a_in and a not-ET point a_out."""
    S = Store60(raw, B, h, XA, real_maker(B, h, XA), ps=None, compat=True, save=False)
    held = {}
    lo, hi, steps = bisect_stage(S, a_in, a_out, tol, "decl", held)
    j = bracket_json(S, "decl", tol, a_in, a_out, lo, hi, steps, held, raw)
    json.dump(jd(j), open(os.path.join(raw, "bisect", f"B{B:g}_h{h:g}_dn_et.json"), "w"), indent=1)
    print(f"edge30 B {B:g} h {h:g}: [{hi!r}, {lo!r}] width {j['width']:.3e}, ends {j['ends']['in']['label']} | {j['ends']['out']['label']}", flush=True)


def planted_cmd(raw, h):
    for nm, mk in (("roberts", lambda X: pl.roberts_data(h, X)), ("schwL4", lambda X: pl.schw_data(h, X, L=4.0)), ("schwL1", lambda X: pl.schw_data(h, X, L=1.0))):
        d30, d60 = mk(XA), mk(XB)
        if mut("x_as_30"):
            d60 = mk(XA)
        ctl, p30, p60 = control_run(d30, d60, h)
        ctl.update(name=nm, N60=int(d60.N), mutation=MUT, maxrss_MB=pl.maxrss_mb())
        out = os.path.join(raw, "planted", f"{nm}_X60_h{h:g}")
        os.makedirs(out, exist_ok=True)
        json.dump(jd(ctl), open(os.path.join(out, "control.json"), "w"), indent=1)
        print(f"planted {nm} h {h:g}: " + ", ".join(f"{k} {ctl[k]}" for k in ("K1", "K2", "K3", "K4a", "K5")) + f"; labels X=30 {ctl['label30']}, X=60 {ctl['label60']}, N60 {ctl['N60']}, peak {ctl['maxrss_MB']} MB", flush=True)
        del d30, d60, p30, p60
        gc.collect()


def pipe_cmd(raw, h, kind):
    """PX3: the stored X = 30 table of a planted family (scan, then a bisection to 1e-3), the pipeline on X = 60 to 1e-9; real evolve at both sizes."""
    P = F.PF[kind]
    root = os.path.join(raw, "planted", f"pipe_{kind}_h{h:g}")
    os.makedirs(root, exist_ok=True)
    S30 = Store60(root, 0.0, h, XA, planted_maker(kind, h, XA), ps=1.0, compat=False, save=False)
    for f in P["grid"]:
        S30.get(float(f), "scan_dn", f"dn_{f:g}", dict(f=float(f)), save=False)
    o = F.scan_rows([dict(r, f=r["f"]) for r in S30.rows], "dn")
    k = F.first_non_et(o)
    n = [0]

    def oracle(A):
        n[0] += 1
        return S30.get(A, "bise", f"bise_{n[0]:03d}", save=False)[0]["label"]
    lo, hi, _ = F.bisect_boundary(oracle, o[k - 1]["A"], o[k]["A"], 1e-3, edge=True)
    ed = dict(lo=lo, hi=hi, width=abs(hi - lo))
    rows = list(S30.rows)
    S60 = Store60(root, 0.0, h, XB, planted_maker(kind, h, XB), ps=1.0, save=True)
    tol = 1e-9
    dec, _ = pipeline(S60, rows, ed, 1.0, tol, None, near="LT", far=None, raw=root)
    sh = shift(ed, dec)
    res = dict(kind=kind, h=h, ac=P["ac"], tol=tol, stored=ed, declared=dec, shift=sh, n_new=dec["n_new"], rows60=S60.rows, mutation=MUT)
    json.dump(jd(res), open(os.path.join(root, "pipe.json"), "w"), indent=1)
    print(f"pipe {kind} h {h:g}: stored [{hi!r}, {lo!r}], X = 60 [{dec['hi']!r}, {dec['lo']!r}], switch {P['ac']!r}, shift {sh['shift']:.3e}", flush=True)


def standin_cmd(raw, B, h, As):
    S = Store60(raw, B, h, XA, real_maker(B, h, XA), ps=None, compat=True, save=True)
    for k, A in enumerate(As):
        S.get(A, "scan", f"sc_{k:02d}", save=True)


def main():
    global MUT
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    MUT = o.get("mutate")
    F.MUT = pl.MUT = MUT
    b.MUT = None
    if os.name == "nt":                                    # #470: no `resource` on Windows
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    raw = o.get("raw")
    i382 = o.get("i382", I382)
    global I382_ACTIVE
    I382_ACTIVE = i382
    h = float(o.get("h", H))
    bs = (() if o["bs"] == "none" else tuple(float(v) for v in o["bs"].split(","))) if "bs" in o else BS
    if cmd == "control":
        control_cmd(raw, float(o["B"]), h, float(o["A"]), o["tag"], o.get("stored"), dict(role=o["role"]) if "role" in o else None, i382)
    elif cmd == "reads":
        reads_cmd(raw, float(o["B"]), h, i382, o.get("tier", "1"))
    elif cmd == "bisect":
        bisect_cmd(raw, float(o["B"]), h, i382, float(o.get("tol", TOL)), float(o["fine"]) if "fine" in o else None)
    elif cmd == "ladder":
        ladder_cmd(raw, float(o["B"]), h, i382)
    elif cmd == "fine30":
        fine30_cmd(raw, float(o["B"]), h, i382, float(o.get("fine", TOL_FINE)))
    elif cmd == "edge30":
        edge30_cmd(raw, float(o["B"]), h, float(o["a_in"]), float(o["a_out"]), float(o.get("tol", 1e-6)))
    elif cmd == "planted":
        planted_cmd(raw, h)
    elif cmd == "pipe":
        pipe_cmd(raw, float(o.get("h", 0.02)), o.get("kind", "dn"))
    elif cmd == "standin":
        standin_cmd(raw, float(o["B"]), h, [float(v) for v in o["As"].split(",")])
    elif cmd == "frozen":
        frozen_cmd(raw, i382, bs, h)
    elif cmd == "analyze":
        sys.exit(analyze_cmd(raw, bs, h, i382, "noplanted" not in o, tuple(o["groups"].split(",")) if "groups" in o else GROUPS))
    elif cmd == "report":
        sys.exit(report_cmd(raw, bs, h, i382))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
