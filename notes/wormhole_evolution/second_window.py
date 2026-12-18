#!/usr/bin/env python3
"""Is there a second collapse window on the expanding side? (#42, second bullet.) Design: second_window.md.

Imports dn.py, threshold.py and settled_mass.py unchanged (throat_locus.py lazily, for the edge fits if a window is found).

  python3 second_window.py grid
  python3 second_window.py controls [--mutate=NAME] [--only=C1,C2,...] [--raw40=<negative-mass-raw>/I40-dh610/runs/D4_S_h0.01]
  python3 second_window.py selftest                       every mutation, the listed checks must fire
  python3 second_window.py scan --fam=S --h=0.01 --raw=<dir>        first-event fate, T and E0 of every grid member (resumable)
  python3 second_window.py late --fam=S --h=0.01 --raw=<dir> [--select=auto|all|A=<value>]
  python3 second_window.py analyze --raw=<dir> [--mutate=NAME] [--csv=<file>]

Exit 1 when a check fails. `--mutate=NAME` applies a break on purpose (MUTATIONS) and the named checks must fire.
Status of every number: numerical evidence.
"""
import argparse
import json
import math
import os
import sys
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dn            # noqa: E402
import threshold as th    # noqa: E402

SQ2 = math.sqrt(2.0)
N_SPACE = 2                       # D = 4
XDOM = th.CRIT["X"]["S"][2]       # 28.0, the rectangle side of #40's D = 4 runs
HS = (0.01, 0.005)
FAMS = {"S": dict(xc=3.0, sym=True), "O": dict(xc=3.0, sym=False), "S15": dict(xc=1.5, sym=True)}
TOL, REXP = th.CRIT["trap_tol"], th.CRIT["rexp"]
CHUNK = 200
E0_X = 20.0                      # [SH02] (3.3) is read at x+ = 20
RAW40 = os.path.expanduser("~/Source/negative-mass-raw/I40-dh610/runs/D4_S_h0.01")

# the mutations: name -> checks that must fire (design section 7; the analyze ones are in analyze())
MUTATIONS = {
    "fate_flip": ["C1", "C3", "C4", "C7"],
    "e0_static": ["C2"],
    "parity": ["C3"],
    "xc_ignored": ["C5"],
    "scan_shift": ["C7"],
    "late_blind": ["P1"],
    "window_blind": ["P2"],
    "confirm_ignore": ["P2"],
    "late_ignore": ["P2"],
    "none_as_collapse": ["P3"],
    "grid_sparse": ["P4"],
    "select_skip": ["P5"],
}
ANALYZE_MUTATIONS = {"drop_point": ["A1"], "drop_late": ["A2"], "shift_event": ["A3"], "flip_first": ["A5"]}
MUTS = set()
results = []


def mut(name):
    return name in MUTS


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the amplitude grid (design section 4)
# --------------------------------------------------------------------------------------------------------------------
def r6(x):
    return float(f"{x:.6g}")


def amplitude_grid(per_decade=20):
    """Both signs, |A| = 10^(-3 + k/per_decade) from 1e-3 to 1, and 0.01 m, m = 1 .. 30 on the expanding side (A > 0)."""
    if mut("grid_sparse"):
        per_decade = 5
    logs = [r6(10.0 ** (-3.0 + k / per_decade)) for k in range(3 * per_decade + 1)]
    pos = sorted(set(logs + [r6(0.01 * m) for m in range(1, 31)]))
    neg = [-a for a in logs]
    return sorted(set(neg + pos))


def select_late(As, fates):
    """Positions of the members that get the late check: every fifth, and both neighbors of every fate change (As sorted)."""
    sel = set(range(0, len(As), 5))
    if not mut("select_skip"):
        for k in range(len(As) - 1):
            if fates[k] != fates[k + 1]:
                sel.update((k, k + 1))
    return sorted(sel)


# --------------------------------------------------------------------------------------------------------------------
# data and evolution of one member
# --------------------------------------------------------------------------------------------------------------------
def family_sw(fam, A):
    """(pulses, symmetric, eps) of family fam (S, O, S15) at amplitude A: a phi Gaussian on the ray x- = 0, centre xc, width 0.5."""
    spec = FAMS[fam]
    xc = 3.0 if (fam == "S15" and mut("xc_ignored")) else spec["xc"]
    ghost = dict(field=0, ray="+", A=A, xc=xc, w=th.CRIT["pulse"]["w"])
    if fam in ("S", "S15") and mut("parity"):
        return [ghost, dict(ghost, ray="-")], False, (-1.0,)      # the mirror with the wrong parity
    return [ghost], spec["sym"], (-1.0,)


def build(fam, h, A, X=None):
    pulses, sym, eps = family_sw(fam, A)
    N = int(round((XDOM if X is None else X) / h))
    return dn.ellis_rays(N_SPACE, N, h, pulses=pulses, symmetric=sym, eps=eps)


def evolve_sw(fam, h, A, store=False, stop=True):
    d = build(fam, h, A)
    res = dn.evolve(d, stop=stop, store=store, tol=TOL, rexp=REXP, rcut=th.CRIT["rcut"], fcut=th.CRIT["fcut"])
    return d, res


def flip(fate):
    return -fate if mut("fate_flip") else fate


def point_sw(fam, h, A):
    """The first event of one member, with the status: ok, nonfinite or failed. fate: -1 collapse, +1 expansion, 0 none through X."""
    t0 = time.time()
    out = dict(fam=fam, h=h, A=A, fate=0, T=None, j=None, i=None, status="ok")
    try:
        d, res = evolve_sw(fam, h, A, store=False, stop=True)
        if not (np.isfinite(d.Sp).all() and np.isfinite(d.Sm).all()):
            out["status"] = "nonfinite"
        elif res.events:
            key = next(iter(res.events))
            T = float(dn.event_time(res, key)[2])
            if not math.isfinite(T):
                out["status"] = "nonfinite"
            else:
                out.update(fate=flip(-1 if key == "collapse" else 1), T=T, j=int(res.events[key][0]), i=int(res.events[key][1]))
    except Exception as e:                        # a solver failure is reported, never classified
        out["status"] = f"failed: {type(e).__name__}: {e}"[:200]
    out["secs"] = round(time.time() - t0, 3)
    return out


def e0_member(fam, h, A):
    """[SH02] (3.3) E(20, 0) minus the static value, from the '+' ray data of family fam (settled_mass.initial_energy)."""
    import settled_mass as sm
    pulses, sym, eps = family_sw(fam, A)
    N = int(round(E0_X / h))
    d = dn.ellis_rays(N_SPACE, N, h, pulses=pulses, symmetric=sym, eps=eps)
    e = float(sm.initial_energy(d.Sp, h)[-1])
    if mut("e0_static"):
        return e
    d0 = dn.ellis_rays(N_SPACE, N, h, pulses=[], eps=eps)
    return e - float(sm.initial_energy(d0.Sp, h)[-1])


# --------------------------------------------------------------------------------------------------------------------
# the late-collapse check: a chunked scan of the stored grid (design section 5)
# --------------------------------------------------------------------------------------------------------------------
def scan_grid(d, res, rexp=REXP, tol=TOL, chunk=CHUNK):
    """Scan G[q, i, j] (i: x+, j: x-, 'row' = j) in chunks of columns i with dn.cell_fields / dn.cell_class.
    Returns the first trapped cell, the first diagonal anti-trapped cell with r >= rexp (the events of dn.events_from_grid), the number of alive trapped cells in
    rows after the expansion event, the number of alive anti-trapped cells with r >= rexp in rows after the collapse event, and the number of non-finite entries."""
    N = d.N
    G, dead = res.G, res.dead
    trap_row = np.zeros(N, np.int64)
    anti_row = np.zeros(N, np.int64)
    first_i = np.full(N, -1, np.int64)
    diag_anti = np.zeros(N, bool)
    nonfinite = 0
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        sh = types.SimpleNamespace(G=G[:, i0:i1 + 1, :], dead=dead[i0:i1 + 1, :], d=d)
        c, up, um, alive = dn.cell_fields(sh)
        cc = dn.cell_class(up[0], um[0], tol)
        tr = alive & (cc == -1)
        ar = alive & (cc == 1) & (c[0] >= rexp)
        trap_row += tr.sum(axis=0)
        anti_row += ar.sum(axis=0)
        rows = np.where(tr.any(axis=0))[0]
        for j in rows:
            if first_i[j] < 0:
                first_i[j] = i0 + int(np.argmax(tr[:, j]))
        ii = np.arange(i0, i1)
        diag_anti[ii] = ar[ii - i0, ii]
        nonfinite += int((~np.isfinite(G[:, i0:i1 + 1, :])).sum())
    rows_t = np.where(trap_row > 0)[0]
    jc = int(rows_t[0]) if rows_t.size else None
    ic = int(first_i[jc]) if jc is not None else None
    if jc is not None and mut("scan_shift"):
        jc += 1
    rows_e = np.where(diag_anti)[0]
    je = int(rows_e[0]) if rows_e.size else None
    ev = None
    if jc is not None:
        ev = ("collapse", jc, ic)
    if je is not None and (jc is None or je < jc):
        ev = ("expand", je, je)
    n_trap_after = n_anti_after = None
    if je is not None:
        n_trap_after = 0 if mut("late_blind") else int(trap_row[je + 1:].sum())
    if jc is not None:
        n_anti_after = 0 if mut("late_blind") else int(anti_row[jc + 1:].sum())
    return dict(first_trap=None if jc is None else [jc, ic], first_exp=None if je is None else [je, je], ev=ev,
                n_trap=int(trap_row.sum()), n_trap_after_expand=n_trap_after, n_anti_after_collapse=n_anti_after, n_nonfinite=nonfinite)


def late_member(fam, h, A):
    t0 = time.time()
    d, res = evolve_sw(fam, h, A, store=True, stop=False)
    out = scan_grid(d, res)
    out.update(fam=fam, h=h, A=A, secs=round(time.time() - t0, 2))
    return out


def plant(d, res, kind, j_after, search=400):
    """Planted late event for P1: add a value to the N corner of one alive cell after row j_after so that its r_+ = r_- are shifted by p. kind 'trap' makes
    the cell trapped (both < -tol), kind 'anti' anti-trapped (both > tol) with r >= rexp. Returns the cell (row, column)."""
    h = d.h
    for j in range(j_after + 1, min(d.N, j_after + search)):
        sh = types.SimpleNamespace(G=res.G[:, :, j:j + 2], dead=res.dead[:, j:j + 2], d=d)
        c, up, um, alive = dn.cell_fields(sh)
        ok = alive[:, 0] if kind == "trap" else (alive[:, 0] & (c[0][:, 0] >= REXP + 0.5))
        idx = np.where(ok)[0]
        if idx.size:
            i = int(idx[len(idx) // 2])
            a, b = float(up[0][i, 0]), float(um[0][i, 0])
            p = -(max(a, b) + 1.0) if kind == "trap" else (-min(a, b) + 1.0)
            res.G[0, i + 1, j + 1] += 2.0 * h * p
            return j, i
    raise RuntimeError(f"no alive cell for the plant after row {j_after}")


# --------------------------------------------------------------------------------------------------------------------
# classes, windows (design section 6)
# --------------------------------------------------------------------------------------------------------------------
def member_class(rec, late=None):
    """E, C, E->C, C->E, none, or the status (nonfinite, failed). Never E or C for a run without an event."""
    st = rec.get("status", "ok")
    if st != "ok":
        return "failed" if st.startswith("failed") else st
    f = rec["fate"]
    if f == 0:
        return "C" if mut("none_as_collapse") else "none"
    if f == 1:
        return "E->C" if (late and (late.get("n_trap_after_expand") or 0) > 0) else "E"
    if late and (late.get("n_anti_after_collapse") or 0) > 0 and not mut("late_ignore"):
        return "C->E"
    return "C"


def find_windows(As, cls1, cls2, late1, late2):
    """Windows on the expanding side of one family. As sorted; cls1, cls2 the classes at the two h; late1, late2 booleans: the late check was done.
    Returns dict(threshold=(index of the first E after a C or None), members=[index], windows=[(first, last, A below, A above or None)], disagree=[index],
    unchecked=[index], late_collapse=[index])."""
    n = len(As)
    thr = None
    for k in range(1, n):
        if cls1[k] == "E" and "C" in cls1[:k]:
            thr = k
            break
    out = dict(threshold=thr, members=[], windows=[], disagree=[], unchecked=[], late_collapse=[])
    if thr is None or mut("window_blind"):
        return out
    for k in range(thr, n):
        c1, c2 = cls1[k], cls2[k]
        if "E->C" in (c1, c2):
            out["late_collapse"].append(k)
        if c1 == "C" and (c2 == "C" or mut("confirm_ignore")):
            if (late1[k] and late2[k]) or mut("confirm_ignore"):
                out["members"].append(k)
            else:
                out["unchecked"].append(k)
        elif "C" in (c1, c2):
            out["disagree"].append(k)
    m = out["members"]
    runs = []
    for k in m:
        if runs and k == runs[-1][1] + 1:
            runs[-1][1] = k
        else:
            runs.append([k, k])
    for a, b in runs:
        out["windows"].append((a, b, As[a - 1] if a > 0 else None, As[b + 1] if b + 1 < n else None))
    return out


# --------------------------------------------------------------------------------------------------------------------
# controls and planted checks (design section 7)
# --------------------------------------------------------------------------------------------------------------------
def synth(fates1, fates2=None, late1=None, late2=None, status=None):
    """A synthetic family: As = 1..n, first-event fates at the two h, late counts; returns the inputs of find_windows."""
    n = len(fates1)
    fates2 = fates1 if fates2 is None else fates2
    As = [float(k + 1) for k in range(n)]
    cls = []
    for fs, lt in ((fates1, late1), (fates2, late2)):
        row = []
        for k, f in enumerate(fs):
            rec = dict(fate=f, status=("ok" if status is None or status.get(k) is None else status[k]))
            late = None
            if lt and k in lt:
                late = lt[k]
            row.append(member_class(rec, late))
        cls.append(row)
    done = [True] * n
    return As, cls[0], cls[1], done, done


def controls(only=None, raw40=RAW40):
    import settled_mass as sm
    want = (lambda cid: only is None or cid in only)
    members = [(0.01, 1), (0.05, 1), (0.2, 1), (-0.05, -1)]
    h = 0.01
    pts = {}
    if want("C1") or want("C4") or want("C7"):
        for A, f in members:
            pts[A] = point_sw("S", h, A)
    if want("C1"):
        ok = all(pts[A]["fate"] == f and pts[A]["status"] == "ok" for A, f in members)
        tT = pts[-0.05]["T"]
        ok2 = tT is not None and abs(tT - 3.147) <= 5e-4
        check("C1", "fates of #213's members, S at D = 4, h = 0.01: 0.01, 0.05, 0.2 expand, -0.05 collapses at t = 3.147 +- 5e-4", ok and ok2,
              ", ".join(f"{A}:{pts[A]['fate']}" for A, _ in members) + f"; T(-0.05) = {tT}")
    if want("C2"):
        ref = {0.01: -0.000494, 0.05: -0.012236, 0.2: -0.198737}
        e1 = {A: e0_member("S", 0.01, A) for A, _ in members}
        e2 = {A: e0_member("S", 0.005, A) for A, _ in members}
        a = all(abs(e1[A] - e2[A]) <= 1e-4 * abs(e1[A]) for A in e1)
        b = all(e1[A] < 0 for A in e1)
        c = abs(e1[-0.05] - (-0.01212)) <= 2e-5
        dd = {A: e1[A] / ref[A] - 1.0 for A in ref}
        d_ok = all(abs(v) <= 0.25 for v in dd.values())
        e = all(abs(e1[A] - sm.e0_of_family(0.01, A)) <= 1e-15 for A in e1)
        check("C2", "E0 by (3.3): h-independent to 1e-4, all four negative, E0(-0.05) = -0.01212 +- 2e-5, within 25 % of #213's three, equal to settled_mass.e0_of_family",
              a and b and c and d_ok and e,
              f"E0 = {', '.join(f'{A}:{e1[A]:.6f}' for A in e1)}; vs #213 {', '.join(f'{A}:{v:+.3f}' for A, v in dd.items())}; a,b,c,d,e = {a},{b},{c},{d_ok},{e}")
    if want("C3"):
        s = json.load(open(os.path.join(raw40, "summary.json")))
        try:
            lo, hi, stopped = th.bisect(lambda p: point_sw("S", 0.01, p), th.CRIT["bracket"]["S"][0], th.CRIT["bracket"]["S"][1], th.CRIT["bisect_tol"])
            ok = abs(lo - s["lo"]) <= 1e-13 and abs(hi - s["hi"]) <= 1e-13 and f"{0.5 * (lo + hi):.4e}" == "1.1884e-05"
            detail = f"lo = {lo!r}, hi = {hi!r}; stored {s['lo']!r}, {s['hi']!r}; stopped {stopped}"
        except RuntimeError as e:
            ok, detail = False, f"bisection failed: {e}"
        check("C3", "p*_h of S at h = 0.01 by bisection of (-0.01, 0.01) to 1e-14 equals the stored value to 1e-13 (1.1884e-05)", ok, detail)
    if want("C4"):
        stored = {}
        for ln in open(os.path.join(raw40, "points.jsonl")):
            r = json.loads(ln)
            if r["phase"] == "bisect" and r["A"] in (-0.01, 0.01):
                stored[r["A"]] = r
        oks = []
        det = []
        for A in (-0.01, 0.01):
            p = point_sw("S", 0.01, A)
            oks.append(p["fate"] == stored[A]["fate"] and p["T"] is not None and abs(p["T"] - stored[A]["T"]) <= 1e-9)
            det.append(f"{A}: fate {p['fate']} T {p['T']!r} vs {stored[A]['fate']} {stored[A]['T']!r}")
        check("C4", "S(+-0.01) at h = 0.01: fate and T equal the stored points of #40 (T to 1e-9)", all(oks), "; ".join(det))
    if want("C5"):
        pu, sy, ep = th.family("S", 0.05)
        N = int(round(XDOM / 0.01))
        d3 = dn.ellis_rays(N_SPACE, N, 0.01, pulses=pu, symmetric=sy, eps=ep)
        dsw = build("S", 0.01, 0.05)
        same = np.array_equal(d3.Sp, dsw.Sp) and np.array_equal(d3.Sm, dsw.Sm)
        d15 = build("S15", 0.01, 0.05)
        diff = float(np.max(np.abs(d15.Sp - d3.Sp)))
        check("C5", "family_sw equals threshold.family at x_c = 3 to the bit, and the x_c = 1.5 ray data differ by more than 1e-3", same and diff > 1e-3,
              f"identical {same}; max |Sp(1.5) - Sp(3)| = {diff:.3e}")
    if want("C7") or want("P1"):
        ev_ok, late_ok, det = [], [], []
        grids = {}
        for A, f in members:
            d, res = evolve_sw("S", h, A, store=True, stop=False)
            sc = scan_grid(d, res)
            grids[A] = (d, res, sc)
            p = pts.get(A) or point_sw("S", h, A)
            if want("C7"):
                evn = sc["ev"]
                ev_ok.append(evn is not None and (1 if evn[0] == "expand" else -1) == p["fate"] and [evn[1], evn[2]] == [p["j"], p["i"]])
                late_ok.append((sc["n_trap_after_expand"] == 0) if f == 1 else (sc["n_anti_after_collapse"] == 0))
                det.append(f"{A}: scan {evn}, point ({p['j']}, {p['i']}), late {sc['n_trap_after_expand']}/{sc['n_anti_after_collapse']}")
        if want("C7"):
            check("C7", "the chunked scan reproduces threshold-style first events of the four members and finds no late event in them", all(ev_ok) and all(late_ok),
                  "; ".join(det))
        if want("P1"):
            d, res, sc0 = grids[0.05]
            j0 = sc0["first_exp"][0]
            jp, ip = plant(d, res, "trap", j0 + 100)
            sc1 = scan_grid(d, res)
            ok1 = (sc1["n_trap_after_expand"] or 0) >= 1 and sc1["first_trap"] is not None and sc1["first_trap"][0] == jp and sc0["n_trap_after_expand"] == 0
            d, res, sc0 = grids[-0.05]
            j0 = sc0["first_trap"][0]
            ja, ia = plant(d, res, "anti", j0 + 100)
            sc2 = scan_grid(d, res)
            ok2 = (sc2["n_anti_after_collapse"] or 0) >= 1 and sc0["n_anti_after_collapse"] == 0
            check("P1", "planted late events: a trapped cell after S(0.05)'s expansion row and an anti-trapped cell after S(-0.05)'s collapse row are found, and not before the plant",
                  ok1 and ok2, f"trap planted at row {jp}, column {ip}: n_trap_after {sc1['n_trap_after_expand']}, first trap {sc1['first_trap']}; "
                  f"anti planted at row {ja}, column {ia}: n_anti_after {sc2['n_anti_after_collapse']}")
    if want("P2"):
        cases = []
        # no window: the usual map C below the threshold, E above
        A0, c1, c2, l1, l2 = synth([-1, -1, 1, 1, 1, 1])
        w = find_windows(A0, c1, c2, l1, l2)
        cases.append(("no window", w["windows"] == []))
        # a window at 4..5, confirmed at both h
        A0, c1, c2, l1, l2 = synth([-1, -1, 1, 1, -1, -1, 1, 1])
        w = find_windows(A0, c1, c2, l1, l2)
        cases.append(("window found", w["windows"] == [(4, 5, 4.0, 7.0)]))
        # the same, h = 0.005 disagrees at one member
        A0, c1, c2, l1, l2 = synth([-1, -1, 1, 1, -1, -1, 1, 1], [-1, -1, 1, 1, -1, 1, 1, 1])
        w = find_windows(A0, c1, c2, l1, l2)
        cases.append(("resolution disagreement", w["windows"] == [(4, 4, 4.0, 6.0)] and w["disagree"] == [5]))
        # late check fires on a collapse member: C->E, no window
        A0, c1, c2, l1, l2 = synth([-1, -1, 1, 1, -1, 1, 1], late1={4: dict(n_anti_after_collapse=7)}, late2={4: dict(n_anti_after_collapse=7)})
        w = find_windows(A0, c1, c2, l1, l2)
        cases.append(("late check demotes a collapse", w["windows"] == []))
        # half-open window to the end
        A0, c1, c2, l1, l2 = synth([-1, 1, 1, -1, -1, -1])
        w = find_windows(A0, c1, c2, l1, l2)
        cases.append(("half-open window", w["windows"] == [(3, 5, 3.0, None)]))
        check("P2", "the classifier on synthetic fate maps: none, found with bracket, resolution disagreement, late demotion, half-open", all(v for _, v in cases),
              "; ".join(f"{k}: {v}" for k, v in cases))
    if want("P3"):
        n = 8
        A0, c1, c2, l1, l2 = synth([-1, -1, 1, 1, 0, 1, 1, 1], status={5: "nonfinite", 6: "failed: RuntimeError: x", 7: None})
        w = find_windows(A0, c1, c2, l1, l2)
        okc = c1[4] == "none" and c1[5] == "nonfinite" and c1[6] == "failed" and not any(c in ("E", "C") for c in (c1[4], c1[5], c1[6]))
        check("P3", "a run with no event, a non-finite value or a solver failure is listed as such and never classified E or C or made into a window", okc and w["windows"] == [],
              f"classes {c1}; windows {w['windows']}")
    if want("P4"):
        g = amplitude_grid()
        pos = [a for a in g if a > 0]
        neg = [a for a in g if a < 0]
        dec = lambda xs: [sum(1 for a in xs if 10 ** k <= abs(a) * (1 + 1e-9) < 10 ** (k + 1)) for k in (-3, -2, -1)]       # noqa: E731
        ok = (g == sorted(set(g)) and min(pos) == 1e-3 and max(pos) == 1.0 and min(map(abs, neg)) == 1e-3 and max(map(abs, neg)) == 1.0
              and all(c >= 10 for c in dec(pos)) and all(c >= 10 for c in dec(neg)) and all(r6(0.01 * m) in pos for m in range(1, 31)))
        check("P4", "the grid: >= 10 points per decade per sign over [1e-3, 1], the 0.01 steps up to 0.30 on the expanding side, sorted, no duplicates", ok,
              f"{len(neg)} negative, {len(pos)} positive; per decade {dec(pos)} / {dec(neg)}")
    if want("P5"):
        As = [float(k) for k in range(23)]
        fates = [-1] * 9 + [1] * 14
        sel = select_late(As, fates)
        ok = all(k in sel for k in (0, 5, 10, 15, 20)) and 8 in sel and 9 in sel
        check("P5", "the late-check selection has every fifth member and both neighbors of a fate change", ok, f"selected {sel}")
    bad = [c for c, ok in results if ok is False]
    print(f"controls: {len(results)} checks, {len(bad)} failed" + (f": {bad}" if bad else ""), flush=True)
    return bad


def selftest():
    """Run every mutation on the checks it targets: all of them must fire."""
    missed = []
    for name, ids in MUTATIONS.items():
        MUTS.clear()
        MUTS.add(name)
        results.clear()
        print(f"--- mutation {name}: {ids} must fire", flush=True)
        bad = controls(only=set(ids))
        fired = all(i in bad for i in ids)
        print(f"=== {name}: {'FIRED' if fired else 'MISSED'} {ids}", flush=True)
        if not fired:
            missed.append(name)
    MUTS.clear()
    results.clear()
    print(f"selftest: {len(MUTATIONS)} mutations, missed: {missed if missed else 'none'}", flush=True)
    return missed


# --------------------------------------------------------------------------------------------------------------------
# scan, late, analyze
# --------------------------------------------------------------------------------------------------------------------
def rundir(raw, fam, h):
    d = os.path.join(raw, "runs", f"{fam}_h{h:g}")
    os.makedirs(d, exist_ok=True)
    return d


def read_jsonl(path):
    out = {}
    if os.path.exists(path):
        for ln in open(path):
            if ln.strip():
                r = json.loads(ln)
                out[r["A"]] = r
    return out


def cmd_scan(fam, h, raw):
    path = os.path.join(rundir(raw, fam, h), "points.jsonl")
    done = read_jsonl(path)
    As = amplitude_grid()
    print(f"scan {fam} h = {h}: {len(As)} members, {len(done)} done", flush=True)
    with open(path, "a") as f:
        for k, A in enumerate(As):
            if A in done:
                continue
            p = point_sw(fam, h, A)
            try:
                p["E0"] = e0_member(fam, h, A)
            except Exception as e:                                   # noqa: BLE001
                p["E0"], p["E0_status"] = None, f"failed: {e}"[:120]
            f.write(json.dumps(p) + "\n")
            f.flush()
            print(f"{fam} h={h:g} [{k + 1}/{len(As)}] A = {A:+.6g}  fate {p['fate']:+d}  T = {p['T']}  {p['status']}  {p['secs']} s", flush=True)


def cmd_late(fam, h, raw, select, only_A=None):
    pts = read_jsonl(os.path.join(rundir(raw, fam, h), "points.jsonl"))
    As = sorted(pts)
    if only_A is not None:
        pick = [only_A]
    elif select == "all":
        pick = As
    else:
        fates = [pts[a]["fate"] for a in As]
        pick = [As[k] for k in select_late(As, fates)]
        # every window candidate: a collapse member above the first threshold (also from the other h, if its points exist)
        thr = None
        cls = [member_class(pts[a]) for a in As]
        for k in range(1, len(As)):
            if cls[k] == "E" and "C" in cls[:k]:
                thr = k
                break
        if thr is not None:
            pick = sorted(set(pick) | {As[k] for k in range(thr, len(As)) if cls[k] == "C"})
        other = [x for x in HS if x != h]
        for hh in other:
            po = read_jsonl(os.path.join(rundir(raw, fam, hh), "points.jsonl"))
            if po:
                pick = sorted(set(pick) | {a for a in As if a in po and po[a]["fate"] == -1 and thr is not None and As.index(a) >= thr})
    path = os.path.join(rundir(raw, fam, h), "late.jsonl")
    done = read_jsonl(path)
    print(f"late {fam} h = {h}: {len(pick)} members selected, {len([a for a in pick if a in done])} done", flush=True)
    with open(path, "a") as f:
        for k, A in enumerate(pick):
            if A in done:
                continue
            r = late_member(fam, h, A)
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(f"{fam} h={h:g} [{k + 1}/{len(pick)}] A = {A:+.6g}  event {r['ev']}  n_trap_after_expand {r['n_trap_after_expand']}  "
                  f"n_anti_after_collapse {r['n_anti_after_collapse']}  nonfinite {r['n_nonfinite']}  {r['secs']} s", flush=True)


def cmd_analyze(raw, csv=None):
    bad_checks = []
    rows_csv = []
    for fam in FAMS:
        P = {h: read_jsonl(os.path.join(raw, "runs", f"{fam}_h{h:g}", "points.jsonl")) for h in HS}
        L = {h: read_jsonl(os.path.join(raw, "runs", f"{fam}_h{h:g}", "late.jsonl")) for h in HS}
        if mut("drop_point"):
            P[HS[1]].pop(next(iter(P[HS[1]])), None)
        if mut("drop_late"):
            for h in HS:
                L[h].pop(next(iter(L[h])), None)
        grid = amplitude_grid()
        As = [a for a in grid if all(a in P[h] for h in HS)]
        print(f"\n== family {fam}: {len(grid)} grid members, {len(As)} with both h")
        ok = len(As) == len(grid)
        check("A1", f"{fam}: every grid member has a first-event record at both h", ok, f"{len(As)} of {len(grid)}")
        if not ok:
            continue
        cls = {h: [member_class(P[h][a], L[h].get(a)) for a in As] for h in HS}
        if mut("flip_first"):
            cls[HS[0]] = [{"C": "E", "E": "C"}.get(c, c) for c in cls[HS[0]]]
        late_done = {h: [a in L[h] for a in As] for h in HS}
        w = find_windows(As, cls[HS[0]], cls[HS[1]], late_done[HS[0]], late_done[HS[1]])
        # A2: every window candidate and every selected member has the late record at both h
        thr = w["threshold"]
        cand = [k for k in range(len(As)) if thr is not None and k >= thr and (P[HS[0]][As[k]]["fate"] == -1 or P[HS[1]][As[k]]["fate"] == -1)]
        miss = [(As[k], h) for k in cand for h in HS if As[k] not in L[h]]
        fates1 = [P[HS[0]][a]["fate"] for a in As]
        sel = select_late(As, fates1)
        miss += [(As[k], HS[0]) for k in sel if As[k] not in L[HS[0]]]
        check("A2", f"{fam}: the late check was run on every fifth member, both neighbors of every fate change and every candidate at both h", not miss,
              f"{len(miss)} missing" + (f", first {miss[:3]}" if miss else ""))
        # A3: the scan's first event equals the first event of the run
        dis = []
        for h in HS:
            for a, r in L[h].items():
                p = P[h].get(a)
                if p is None or p["status"] != "ok":
                    continue
                evn = r["ev"]
                if mut("shift_event") and evn:
                    evn = [evn[0], evn[1] + 1, evn[2]]
                f_scan = 0 if evn is None else (1 if evn[0] == "expand" else -1)
                if f_scan != p["fate"] or (evn and [evn[1], evn[2]] != [p["j"], p["i"]]):
                    dis.append((h, a, evn, p["fate"], p["j"], p["i"]))
        check("A3", f"{fam}: the late scan's first event equals the first event of the run, for every late record", not dis,
              f"{len(dis)} differ" + (f", first {dis[:2]}" if dis else ""))
        nf = sum(r["n_nonfinite"] for h in HS for r in L[h].values())
        check("A4", f"{fam}: no non-finite stored value in any late scan", nf == 0, f"{nf} entries")
        if fam == "S":
            # S's p*_h = 1.19e-5 (h = 0.01): -1e-3 collapses and +1e-3 expands; the first threshold sits between them
            kneg, kpos = As.index(-0.001), As.index(0.001)
            check("A5", "S: the first threshold lies between A = -1e-3 and +1e-3 (p*_h = 1.19e-5 at h = 0.01)", cls[HS[0]][kneg] == "C" and cls[HS[0]][kpos] == "E"
                  and thr == kpos, f"classes {cls[HS[0]][kneg]}, {cls[HS[0]][kpos]}; threshold index {thr}")
        # the report
        for h in HS:
            cnt = {}
            for c in cls[h]:
                cnt[c] = cnt.get(c, 0) + 1
            print(f"  h = {h:g}: classes {cnt}")
        print(f"  first threshold: " + ("none found" if thr is None else f"between A = {As[thr - 1]:+.6g} and {As[thr]:+.6g} (h = {HS[0]:g})"))
        print(f"  window members: {[As[k] for k in w['members']]}")
        for a, b, lo, hi in w["windows"]:
            print(f"  WINDOW: A in [{As[a]:+.6g}, {As[b]:+.6g}], bracket ({lo}, {hi if hi is not None else 'half-open: reaches the end of the grid'}), "
                  f"{b - a + 1} members")
        print(f"  resolution disagreements (C at one h, E at the other): {[As[k] for k in w['disagree']]}")
        print(f"  late-collapse members (expansion first, trapped cells later): {[As[k] for k in w['late_collapse']]}")
        print(f"  candidates without a late check: {[As[k] for k in w['unchecked']]}")
        unclass = [(As[k], h, cls[h][k]) for h in HS for k in range(len(As)) if cls[h][k] not in ("E", "C", "E->C", "C->E")]
        print(f"  unclassified runs (none, nonfinite, failed): {unclass}")
        # T diagnostic: a member whose lifetime exceeds the median of its two neighbors by more than 0.5
        Ts = [P[HS[0]][a]["T"] for a in As]
        diag = [(As[k], Ts[k]) for k in range(1, len(As) - 1) if None not in (Ts[k - 1], Ts[k], Ts[k + 1])
                and Ts[k] > sorted((Ts[k - 1], Ts[k + 1]))[1] + 0.5 and cls[HS[0]][k] == cls[HS[0]][k - 1] == cls[HS[0]][k + 1]]
        print(f"  T diagnostic (T above the neighbors' median by > 0.5, same class around): {diag}")
        for k, a in enumerate(As):
            rows_csv.append(dict(fam=fam, A=a, E0=P[HS[0]][a].get("E0"), fate_h1=P[HS[0]][a]["fate"], T_h1=P[HS[0]][a]["T"], fate_h2=P[HS[1]][a]["fate"],
                                 T_h2=P[HS[1]][a]["T"], cls_h1=cls[HS[0]][k], cls_h2=cls[HS[1]][k], late_h1=int(a in L[HS[0]]), late_h2=int(a in L[HS[1]]),
                                 expanding_side=int(thr is not None and k >= thr), window=int(k in w["members"])))
    if csv and rows_csv:
        keys = list(rows_csv[0])
        with open(csv, "w") as f:
            f.write(",".join(keys) + "\n")
            for r in rows_csv:
                f.write(",".join("" if r[k] is None else (f"{r[k]:.10g}" if isinstance(r[k], float) else str(r[k])) for k in keys) + "\n")
        print(f"\nwrote {csv}: {len(rows_csv)} rows")
    bad = [c for c, ok in results if ok is False]
    print(f"analyze: {len(results)} checks, {len(bad)} failed" + (f": {bad}" if bad else ""))
    return bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["grid", "controls", "selftest", "scan", "late", "analyze"])
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--only", default=None)
    ap.add_argument("--raw40", default=RAW40)
    ap.add_argument("--fam", default="S")
    ap.add_argument("--h", type=float, default=0.01)
    ap.add_argument("--raw", default=None)
    ap.add_argument("--select", default="auto")
    ap.add_argument("--A", type=float, default=None)
    ap.add_argument("--csv", default=None)
    a = ap.parse_args()
    if a.mutate:
        if a.mutate not in MUTATIONS and a.mutate not in ANALYZE_MUTATIONS:
            sys.exit(f"unknown mutation {a.mutate}")
        MUTS.add(a.mutate)
    if a.cmd == "grid":
        g = amplitude_grid()
        print(f"{len(g)} amplitudes ({len([x for x in g if x < 0])} negative, {len([x for x in g if x > 0])} positive)")
        print(" ".join(f"{x:g}" for x in g))
        return 0
    if a.cmd == "controls":
        bad = controls(only=set(a.only.split(",")) if a.only else None, raw40=a.raw40)
        if a.mutate:
            want = MUTATIONS.get(a.mutate, [])
            fired = [c for c in want if c in bad]
            print(f"mutation {a.mutate}: expected to fire {want}, fired {fired}")
            return 0 if len(fired) == len(want) else 1
        return 1 if bad else 0
    if a.cmd == "selftest":
        return 1 if selftest() else 0
    if a.cmd == "scan":
        cmd_scan(a.fam, a.h, a.raw)
        return 0
    if a.cmd == "late":
        cmd_late(a.fam, a.h, a.raw, a.select, a.A)
        return 0
    if a.cmd == "analyze":
        bad = cmd_analyze(a.raw, a.csv)
        if a.mutate:
            want = ANALYZE_MUTATIONS.get(a.mutate, [])
            fired = [c for c in want if c in bad]
            print(f"mutation {a.mutate}: expected to fire {want}, fired {fired}")
            return 0 if len(fired) == len(want) else 1
        return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
