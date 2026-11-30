#!/usr/bin/env python3
"""G's ET edge at h = 0.0025 (#411: its detachment between B = 0.155 and 0.16; #397: its h dependence at B = 0.175 and 0.2).

    python3 settled_mass_prompt_edge0025.py pilot  --raw=ROOT --B=0.156 --h=0.0025 [--d=1e-6]        one ladder point (A = p*_h (1 - d)) into ROOT/pilot, with wall time and peak memory
    python3 settled_mass_prompt_edge0025.py edge|gain|second|planted_edge|planted|table|report ...     #395's commands (settled_mass_prompt_edge.py), unchanged, with p*_h from #286's stall scans
    python3 settled_mass_prompt_edge0025.py analyze --raw=ROOT [--mutate=NAME] [--bs=B,...] [--b2=B,...] [--h=H] [--stall_end=B] [--triple=h3,h2,h1] [--tol=T] [--noplanted] [--noreal]

Imports settled_mass_prompt_edge.py (#395) and settled_mass_prompt_edge_grid.py (#410) unchanged. Changes, all here:
  * `ps_rows` also reads #286's stall scans (I286-win/runs/stallscan_B<B>_h<h>/stallscan_h<h>.json) and this folder's (ROOT/runs/stallscan_B<B>_h<h>/, made by
    settled_mass_b_stall_jobs.py, the code of I286-win's scans), at any h; #395's reader of I266-mac and ROOT/stallscan/ stays first.
  * a memory guard: an evolution at h = 0.0025 on X = 30 waits until MemAvailable >= 25 GB (scaled with (X/h)^2 for other sizes); it only waits, nothing is killed.
  * the analysis of #411 and #397 (RUNS, PL, DET, CLS, E3 and #395's EP0, E1, EB1, EM1) and its mutations. Rules and bars are in the raw README (I397-dh610), declared before the records.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import settled_mass_prompt_edge as E                      # noqa: E402  (#395, unchanged)
import settled_mass_prompt_edge_grid as G                 # noqa: E402  (#410, unchanged)

pf, pl, th, b, np = E.pf, E.pl, E.th, E.b, E.np
MUT = None
RAW = None                                                # --raw of the command
MINFREE_GB = 25.0                                         # an X = 30, h = 0.0025 evolution starts only with this much MemAvailable
H3, H2, H1 = 0.0025, 0.005, 0.01                          # E3's h: fine, middle, coarse (#382 holds the last two)
TOL_EDGE = 5e-11                                          # the edge's bracket width in A (#395's 1e-10 gives 2.01e-9 relative at B = 0.156 from the reference pair: RUNS needs <= 2e-9)
RUNS_W = 2e-9                                             # RUNS: bracket width over p*_h
E3_SRCS = ("this", "I382-mac")                               # E3: e at the three h from this folder, else #382
RUNS_HILO = 1e-12                                         # RUNS: #286's stall-scan tolerance
GR1_DT = 1e-6                                             # GR1: |T here - T of #286's scan| for the four T at p*_h -/+ 1e-6, 1e-8 (A different machine)
BLOCK1 = (0.155, 0.156, 0.157, 0.158)                     # #411
BLOCK2 = (0.175, 0.2)                                     # #397
STALL_END_0025 = 0.156                                    # #286's last stall B at h = 0.0025


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# p*_h: #395's reader, plus #286's stall scans and this folder's (a stall scan of #286's code, settled_mass_b_stall_jobs.py)
# --------------------------------------------------------------------------------------------------------------------
_ps_rows_395 = E.ps_rows


def scan_files(B, h):
    """[(source, path)] of the stall scans of (B, h) added here: #286's, then this folder's."""
    out = [("I286-win", os.path.join(E.I286, f"stallscan_B{B:g}_h{h:g}", f"stallscan_h{h:g}.json"))]
    if RAW:
        out.append(("I397-dh610", os.path.join(RAW, "runs", f"stallscan_B{B:g}_h{h:g}", f"stallscan_h{h:g}.json")))
    return [(s, p) for s, p in out if os.path.exists(p)]


def ps_rows(B, h, root=E.I266):
    """#395's rows of (B, h), then the rows of #286's and of this folder's stall scans (file tag `rel`: source/path). The mutation ps_next reads the row of B + 0.001, and of B itself where that has none."""
    for Bq in ((B + 0.001, B) if mut("ps_next") else (B,)):
        out = list(_ps_rows_395(Bq, h, root))
        if root == E.I266:
            for src, p in scan_files(Bq, h):
                out += [(f"{src}/{os.path.basename(os.path.dirname(p))}", r) for r in json.load(open(p)) if abs(r["B"] - Bq) < 1e-9 and abs(r["h"] - h) < 1e-12]
        if out:
            break
    return out


E.ps_rows = ps_rows


# --------------------------------------------------------------------------------------------------------------------
# memory guard: waits, never kills
# --------------------------------------------------------------------------------------------------------------------
def meminfo_gb():
    """MemAvailable in GB from /proc/meminfo (Linux); inf where there is none (Windows, macOS), so the guard never waits there."""
    if not os.path.exists("/proc/meminfo"):
        return float("inf")
    for ln in open("/proc/meminfo"):
        if ln.startswith("MemAvailable"):
            return int(ln.split()[1]) / 1048576.0
    return float("inf")


def install_guard(minfree=MINFREE_GB):
    def wait(X, h, A):
        need = minfree * (X / h / 12000.0) ** 2
        t0, last = time.time(), 0.0
        while need > 1.0 and meminfo_gb() < need:
            if time.time() - last > 600.0:
                print(f"  memory guard: MemAvailable {meminfo_gb():.1f} GB < {need:.1f} GB, waiting since {time.time() - t0:.0f} s (X {X:g}, h {h:g}, A {A!r})", flush=True)
                last = time.time()
            time.sleep(20.0)
    orig_member, orig_T = pf.member_at, E.T_real

    def member_at(B, h, A, X=30.0):
        wait(X, h, A)
        return orig_member(B, h, A, X)

    def T_real(B, h, A):
        wait(28.0, h, A)
        return orig_T(B, h, A)
    pf.member_at = member_at
    E.T_real = T_real


# --------------------------------------------------------------------------------------------------------------------
# pilot: one ladder point of the real member, cost only (its own store under ROOT/pilot)
# --------------------------------------------------------------------------------------------------------------------
def pilot_cmd(raw, B, h, d):
    pr = os.path.join(raw, "pilot")
    S = pf.Store(pr, B, h, 30.0)
    A = S.ps * (1.0 - d)
    print(f"pilot B {B:g} h {h:g} p*_h {S.ps!r} A {A!r} (d {d:g}); MemAvailable {meminfo_gb():.1f} GB", flush=True)
    t0 = time.time()
    row, _ = S.get(A, "lad", f"lad_{d:g}", dict(d=d))
    print(f"pilot done: label {row['label']}, wall {time.time() - t0:.1f} s, evolve {row['secs_evolve']} s, maxrss {row['maxrss_MB']} MB", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the checks: pure functions (one code path for the planted tables and the real records), then the real records
# --------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail="", gate=True):
    results.append((cid, bool(ok), gate))
    print(f"[{'pass' if ok else 'FAIL'}]{'' if gate else ' (supplementary)'} {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def floats(s):
    return tuple(float(v) for v in str(s).split(",") if v)


def runs_edge_ok(j):
    """RUNS, an edge record: status ok and the bracket width over p*_h <= 2e-9. The mutation runs_bar tightens the bar 200-fold."""
    bar = RUNS_W / 200.0 if mut("runs_bar") else RUNS_W
    return j.get("status") == "ok" and j["w_rel"] <= bar, bar


def runs_scan_ok(row, rc):
    """RUNS, a stall-scan row: rc 0, hi - lo <= 1e-12, no stop, collapse at p*_h - 1e-6 and 1e-8, expansion at p*_h + 1e-6 and 1e-8. The mutation runs_bar tightens the bar 100-fold."""
    bar = RUNS_HILO / 100.0 if mut("runs_bar") else RUNS_HILO
    fates = {k: row["T"][k]["fate"] for k in ("m6", "m8", "p6", "p8")}
    return rc and row["hi_lo"] <= bar and row["stopped"] is None and fates == dict(m6=-1, m8=-1, p6=1, p8=1), bar


def det_interval(seq):
    """seq = [(B, e, w)] in B order: (B before, first B) of the last run of detached cells (e < -2w), #410's `first_detached`. The mutation shift_e (#410's) sets e of the first detached cell to 0."""
    if mut("shift_e"):
        seq = list(seq)
        k = next((i for i, (_, e, w) in enumerate(seq) if e < -2.0 * w), None)
        if k is not None:
            seq[k] = (seq[k][0], 0.0, seq[k][2])
    return G.first_detached(seq)


def det_ok(lo, hi, stall_end):
    return lo is not None and abs(lo - stall_end) < 1e-9 and abs(hi - stall_end - 0.001) < 1e-9


def cls_bad(cells):
    """cells = [(B, class at p*_h, detached)]: the B where the gain class and the edge disagree (stall with the edge detached, prompt with it at p*_h, any mixed).
    The mutation cls_swap exchanges the names stall and prompt."""
    bad = []
    for B, cl, det in cells:
        if mut("cls_swap"):
            cl = {"stall": "prompt", "prompt": "stall"}.get(cl, cl)
        if cl == "mixed" or (cl == "stall") == det:
            bad.append(B)
    return bad


def e3_verdict(e3, e2, e1):
    """E3 for e at h3 < h2 < h1: |e3 - e2| < |e2 - e1|, and the observed order log2(|e2 - e1| / |e3 - e2|) for halved h. The mutation e3_swap exchanges e3 and e1."""
    if mut("e3_swap"):
        e3, e1 = e1, e3
    d3, d2 = abs(e3 - e2), abs(e2 - e1)
    return d3 < d2, d3, d2, (math.log2(d2 / d3) if d3 > 0.0 and d2 > 0.0 else None)


def e_any(raw, B, h, srcs=("this", "I410-win", "I395-mac", "I382-mac")):
    """(e, w, source) of the edge at (B, h), from the first of srcs that holds it: this folder's edge record, #410's, #395's, #382's bisection (None when none does).
    E3 reads ("this", "I382-mac"): e(0.005) and e(0.01) are #382's."""
    for nm, root in (("this", raw), ("I410-win", os.path.join(E.RAWROOT_ALL, "I410-win")), ("I395-mac", os.path.join(E.RAWROOT_ALL, "I395-mac"))):
        p = E.edge_path(root, B, h)
        if nm in srcs and os.path.exists(p):
            j = json.load(open(p))
            if j.get("status") == "ok":
                return j["e"], j["w_rel"], nm
    j = E.edge_json_382(B, h) if "I382-mac" in srcs else None
    if j is not None:
        return 0.5 * (j["lo"] + j["hi"]) / j["ps"] - 1.0, abs(j["hi"] - j["lo"]) / j["ps"], "I382-mac"
    return None


E.RAWROOT_ALL = pl.RAWROOT


def planted_checks(raw):
    """PL (#395's planted edges at, det, nonmono at h = 0.02, with DET1, DET2, GN1 to GN3, SG1 of the same function), PD1, PD2 (planted DET tables), PC1 (planted CLS), PO1, PO2 (planted E3), PR1, PR2 (planted RUNS)."""
    miss = [k for k in ("at", "det", "nonmono") if not os.path.exists(os.path.join(raw, "planted", f"edge_{k}_h0.02", "edge.json"))]
    check("PL0", "the three planted edge records of #395 (at, det, nonmono at h = 0.02) exist", not miss, f"missing {miss}")
    E.results = []
    E.planted_edge_checks(raw)
    results.extend(E.results)
    # PD1: a planted table detaching at 0.157 (stall end 0.156); PD2: a planted table with a gap, detached at 0.156 and 0.158 only
    t1 = [(0.155, -1e-9, 2e-9), (0.156, -1e-9, 2e-9), (0.157, -1.34e-4, 2e-9), (0.158, -5.69e-4, 2e-9)]
    lo, hi = det_interval(t1)
    check("PD1", "planted table (e = -1e-9, -1e-9, -1.34e-4, -5.69e-4 at B = 0.155 .. 0.158): the leave-interval is (0.156, 0.157) and equals the stall end 0.156",
          (lo, hi) == (0.156, 0.157) and det_ok(lo, hi, 0.156), f"interval ({lo}, {hi})")
    t2 = [(0.155, -1e-9, 2e-9), (0.156, -1.3e-4, 2e-9), (0.157, -1e-9, 2e-9), (0.158, -5e-4, 2e-9)]
    lo, hi = det_interval(t2)
    check("PD2", "planted table with a gap (detached at 0.156, at p*_h at 0.157, detached at 0.158): the interval is the last run, (0.157, 0.158), and differs from the stall end 0.156",
          (lo, hi) == (0.157, 0.158) and not det_ok(lo, hi, 0.156), f"interval ({lo}, {hi})")
    c1 = [(0.155, "stall", False), (0.156, "stall", False), (0.157, "prompt", True), (0.158, "prompt", True)]
    c2 = [(0.155, "stall", False), (0.156, "stall", True), (0.157, "prompt", True), (0.158, "mixed", True)]
    check("PC1", "planted cells: agreement at c1 (stall at p*_h, prompt detached) and the named disagreeing cells 0.156 (stall, detached) and 0.158 (mixed) at c2",
          cls_bad(c1) == [] and cls_bad(c2) == [0.156, 0.158], f"c1 {cls_bad(c1)}, c2 {cls_bad(c2)}")
    ee = lambda h, p, a: -5.0e-3 - a * h ** p
    ok3, d3, d2, o = e3_verdict(ee(0.0025, 2, 2.6), ee(0.005, 2, 2.6), ee(0.01, 2, 2.6))
    check("PO1", "planted e(h) = -5e-3 - 2.6 h^2: E3 holds and the observed order is 2", ok3 and o is not None and abs(o - 2.0) < 1e-9, f"{d3:.4e} < {d2:.4e}, order {o}")
    ok3, d3, d2, o = e3_verdict(ee(0.0025, 1, 4e-3), ee(0.005, 1, 4e-3), ee(0.01, 1, 4e-3))
    check("PO2", "planted e(h) = -5e-3 - 4e-3 h: E3 holds and the observed order is 1", ok3 and o is not None and abs(o - 1.0) < 1e-9, f"{d3:.4e} < {d2:.4e}, order {o}")
    ok3, d3, d2, o = e3_verdict(ee(0.0025, -1, 1e-6), ee(0.005, -1, 1e-6), ee(0.01, -1, 1e-6))
    check("PO3", "planted e(h) = -5e-3 - 1e-6 / h (the edge moves more at each refinement): E3 fails, as it must", (not ok3) and o is not None and o < 0.0, f"{d3:.4e} vs {d2:.4e}, order {o}")
    ok1, bar = runs_edge_ok(dict(status="ok", w_rel=1.3e-9))
    ok2, _ = runs_edge_ok(dict(status="ok", w_rel=2.1e-9))
    ok3_, _ = runs_edge_ok(dict(status="no bracket", w_rel=1e-9))
    check("PR1", "planted edge records: RUNS holds at w = 1.3e-9 and fails at w = 2.1e-9 and at status no bracket", ok1 and not ok2 and not ok3_, f"bar {bar:g}")
    row = dict(hi_lo=5.8e-13, stopped=None, T={k: dict(T=1.0, fate=f) for k, f in dict(m6=-1, m8=-1, p6=1, p8=1).items()})
    bad_hl = dict(row, hi_lo=2.3e-12)
    bad_stop = dict(row, stopped="static through X")
    bad_fate = dict(row, T=dict(row["T"], p8=dict(T=1.0, fate=-1)))
    r = [runs_scan_ok(x, True)[0] for x in (row, bad_hl, bad_stop, bad_fate)] + [runs_scan_ok(row, False)[0]]
    check("PR2", "planted stall-scan rows: RUNS holds at hi - lo = 5.8e-13 and fails at 2.3e-12, a stop, a wrong fate and rc != 0", r == [True, False, False, False, False], f"{r}")


def stored_scan(B, h):
    """(row, source) of the stored stall scan of (B, h): the first row `ps_rows` returns (#395's folder first, then #286's, then this folder's)."""
    rel, r = ps_rows(B, h)[0]
    return r, rel


def cell_checks(raw, B, h, tol, pilot=False):
    """The checks of one edge cell (B, h) on the stored records: RUNS, PS2, EP0, E1, EB1, EM1."""
    p = E.edge_path(raw, B, h)
    if not os.path.exists(p):
        check("RUNS", f"B {B:g} h {h:g}: the edge record exists", False, p)
        return None
    j = json.load(open(p))
    ok, bar = runs_edge_ok(j)
    check("RUNS", f"B {B:g} h {h:g}: edge status ok and bracket width <= {bar:g} of p*_h", ok, f"status {j['status']}, width {j.get('width', float('nan')):.3e} in A, w {j.get('w_rel', float('nan')):.3e}")
    ps_now, src = E.ps_edge(B, h)
    check("PS2", f"B {B:g} h {h:g}: the p*_h of the edge record equals the stored stall scan's, bit for bit", j["ps"] == ps_now, f"{j['ps']!r} vs {ps_now!r} ({src['src']}); record's source {j.get('ps_src')}")
    lab = {r["tag"]: r["label"] for r in j["ladder"]}
    check("EP0", f"B {B:g} h {h:g}: the reference p*_h + 1e-8 reads ET (the edge lies below it)", lab.get("ref_p") == "ET", f"ref_p {lab.get('ref_p')}, ref_m {lab.get('ref_m')}")
    for r in pf.load_pts(raw, B, h):
        if r["kind"] == "ref":
            want = "collapse" if r["side"] == "m" else "expand"
            check("E1", f"B {B:g} h {h:g} side {r['side']}: the first event is {want}", list(r["events"].keys()) == [want], f"events {r['events']}")
    if j.get("status") != "ok":
        check("EB1", f"B {B:g} h {h:g}: the ET-edge bracket exists", False, f"status {j.get('status')}")
        return j
    by = {r["A"]: r["label"] for r in pf.load_pts(raw, B, h)}
    li, lo_ = by.get(j["a_et"]), by.get(j["a_non"])
    check("EB1", f"B {B:g} h {h:g}: the ET-edge bracket is at most {tol:g} wide, ET on the upper end and RC, LTd, LT or U on the lower end", j["width"] <= tol * (1 + 1e-9) and li == "ET" and lo_ in ("RC", "LTd", "LT", "U"),
          f"[{j['a_non']!r}, {j['a_et']!r}] width {j['width']:.3e}, ends {lo_} | {li}, {j['n_runs']} steps")
    check("EM1", f"B {B:g} h {h:g}: the labels on the ladder are ET and then not ET, none ET below the first non-ET", j["monotone"], "labels " + " ".join(r["label"] for r in j["ladder"]))
    return j


def gains_of(raw, B, h, center="ps"):
    """(gain_m, gain_p, class, T dict, by-A rows) of this folder's gain records at the center, or None."""
    p = E.gains_path(raw, B, h)
    if not os.path.exists(p):
        return None
    have = {(r["center"], r["A"]): r for r in map(json.loads, filter(str.strip, open(p)))}
    if not any(k[0] == center for k in have):
        return None
    g = E.gains(lambda A: have[(center, A)]["T"] if (center, A) in have else None, E.center_A(raw, B, h, center))
    return g, have


def gr1_check(raw, B, h):
    """GR1: the four T of `gain --center=ps` equal the stored scan's (#286's, another machine) to 1e-6 in T, with the same fates. The mutation gr1_T adds 1e-3 to the stored T."""
    got = gains_of(raw, B, h)
    if got is None:
        return
    g, have = got
    row, src = stored_scan(B, h)
    ok, det = True, []
    for key, (sd, e) in dict(m6=(-1, 6), m8=(-1, 8), p6=(1, 6), p8=(1, 8)).items():
        A = row["ps"] + sd * 10.0 ** (-e)
        r = have.get(("ps", A))
        want = row["T"][key]["T"] + (1e-3 if mut("gr1_T") else 0.0)
        good = r is not None and abs(r["T"] - want) <= GR1_DT and r["fate"] == row["T"][key]["fate"]
        ok = ok and good
        det.append(f"{key} {None if r is None else r['T']!r} vs {want!r}" + ("" if r is None else f" ({r['T'] - want:+.1e})"))
    check("GR1", f"B {B:g} h {h:g}: T at p*_h -/+ 1e-6 and 1e-8 equals the stored scan's ({src}) to {GR1_DT:g} in T, same fates", ok, "; ".join(det))


def ctrl_check(raw):
    """CTRL: this machine's run of #286's stall-scan code at (B = 0.175, h = 0.02) equals #266's stored row (I266-mac, another machine) bit for bit: p*_h, hi - lo, the four T and fates.
    The mutation ctrl_T adds 1e-9 to the stored T."""
    p = os.path.join(raw, "runs", "stallscan_B0.175_h0.02", "stallscan_h0.02.json")
    if not os.path.exists(p):
        return
    mine = json.load(open(p))[0]
    ref = next(r for r in json.load(open(os.path.join(E.I266, "stallscan_h0.02.json"))) if abs(r["B"] - 0.175) < 1e-9)
    dt = 1e-9 if mut("ctrl_T") else 0.0
    ok = mine["ps"] == ref["ps"] and mine["hi_lo"] == ref["hi_lo"] and all(mine["T"][k]["T"] == ref["T"][k]["T"] + dt and mine["T"][k]["fate"] == ref["T"][k]["fate"] for k in ("m6", "m8", "p6", "p8"))
    check("CTRL", "the stall-scan code run here at (B = 0.175, h = 0.02) reproduces #266's stored row bit for bit (p*_h, hi - lo, four T, fates)", ok, f"p*_h {mine['ps']!r} vs {ref['ps']!r}; T m6 {mine['T']['m6']['T']!r} vs {ref['T']['m6']['T']!r}")


def real_checks(raw, h, bs, b2, triple, stall_end, tol):
    """Block 1 (bs: DET, CLS), block 2 (b2: E3) and the cell checks of both, on the stored records at h."""
    seq, cells, gains_tab = [], [], {}
    ctrl_check(raw)
    for B in bs:
        j = cell_checks(raw, B, h, tol)
        gr1_check(raw, B, h)
        if j is not None and j.get("status") == "ok":
            seq.append((B, j["e"], j["w_rel"]))
            got = gains_of(raw, B, h)
            if got is not None:
                g = got[0]
                cells.append((B, g["cls"], j["e"] < -2.0 * j["w_rel"]))
                gains_tab[B] = g
                if g["gain_m"] is not None:
                    lo_, hi_ = E.GBAND["stall"], E.GBAND["prompt"]
                    inb = all(lo_[0] <= v <= lo_[1] for v in (g["gain_m"], g["gain_p"])) if g["cls"] == "stall" else all(hi_[0] <= v <= hi_[1] for v in (g["gain_m"], g["gain_p"])) if g["cls"] == "prompt" else False
                    check("GC1", f"B {B:g} h {h:g}: the gains at p*_h are #286's stall (both in {lo_}) or prompt (both in {hi_})", inb, f"gain_m {fmt4(g['gain_m'])}, gain_p {fmt4(g['gain_p'])}, class {g['cls']}", gate=False)
    if bs:
        if len(seq) == len(bs):
            lo, hi = det_interval(seq)
            off = "" if lo is None else f"; offset of the interval from the stall end: {lo - stall_end:+.3f} in B"
            check("DET", f"h = {h:g}: the 0.001 interval of B where the edge first leaves p*_h by more than 2w (every larger B tested also detached) is ({lo}, {hi}); #286's stall end is ({stall_end:g}, {stall_end + 0.001:g})",
                  det_ok(lo, hi, stall_end), f"e < -2w at " + ", ".join(f"{B:g}: {'yes' if e < -2 * w else 'no'}" for B, e, w in seq) + off)
        else:
            check("DET", f"h = {h:g}: every B of the block has an edge record", False, f"records for {[B for B, _, _ in seq]} of {list(bs)}")
        if len(cells) == len(bs):
            bad = cls_bad(cells)
            check("CLS", f"h = {h:g}: the gain class at p*_h and the edge (at p*_h or detached) agree in every cell; disagreeing cells {bad}", not bad,
                  ", ".join(f"{B:g}: {cl}/{'detached' if det else 'at p*_h'}" for B, cl, det in cells))
        else:
            check("CLS", f"h = {h:g}: every B of the block has gains at p*_h", False, f"gains for {[B for B, _, _ in cells]} of {list(bs)}")
    h3, h2, h1 = triple
    for B in b2:
        scan_p = os.path.join(raw, "runs", f"stallscan_B{B:g}_h{h:g}")
        if os.path.exists(os.path.join(scan_p, f"stallscan_h{h:g}.json")):
            import settled_mass_rn_jobs as rj
            rows = [r for r in json.load(open(os.path.join(scan_p, f"stallscan_h{h:g}.json"))) if abs(r["B"] - B) < 1e-9]
            ok, bar = runs_scan_ok(rows[0], rj.rc_ok(scan_p, "stallscan")) if rows else (False, RUNS_HILO)
            check("RUNS", f"B {B:g} h {h:g}: the new stall scan has rc 0, hi - lo <= {bar:g}, no stop and the collapse and expansion fates", ok,
                  f"hi - lo {rows[0]['hi_lo']:.2e}, stopped {rows[0]['stopped']}, p*_h {rows[0]['ps']!r}, gains {rows[0]['gain_m']:.4f}, {rows[0]['gain_p']:.4f}, {rows[0]['secs']} s" if rows else "no row")
        else:
            check("RUNS", f"B {B:g} h {h:g}: the new stall scan exists", False, scan_p)
        j = cell_checks(raw, B, h, tol)
        if j is None:
            continue
        ee = {hh: e_any(raw, B, hh, E3_SRCS) for hh in (h3, h2, h1)}
        if j.get("status") == "ok":
            check("E3a", f"B {B:g}: an ET edge exists below p*_h within the ladder at h = {h:g} (e < -2w)", j["e"] < -2.0 * j["w_rel"], f"e {j['e']:+.6e}, 2w {2 * j['w_rel']:.2e}")
        if all(v is not None for v in ee.values()):
            ok3, d3, d2, o = e3_verdict(ee[h3][0], ee[h2][0], ee[h1][0])
            check("E3", f"B {B:g}: |e({h3:g}) - e({h2:g})| < |e({h2:g}) - e({h1:g})|", ok3,
                  f"e {ee[h3][0]:+.6e} ({ee[h3][2]}), {ee[h2][0]:+.6e} ({ee[h2][2]}), {ee[h1][0]:+.6e} ({ee[h1][2]}); |.| {d3:.4e} vs {d2:.4e}; observed order {o if o is None else round(o, 3)}")
        else:
            check("E3", f"B {B:g}: e at the three h exists", False, f"missing h {[hh for hh, v in ee.items() if v is None]}")
    if os.path.isdir(os.path.join(raw, "pilot")):
        pp = pf.load_pts(os.path.join(raw, "pilot"), 0.156, h)
        for r in pp:
            same = [x for x in pf.load_pts(raw, r["B"], h) if x["A"] == r["A"]]
            if same:
                x = same[-1]
                check("PIL1", f"the pilot point (B {r['B']:g}, A {r['A']!r}) and the lane's record of the same A agree in label, stretches and events", x["label"] == r["label"] and x["stretches"] == r["stretches"] and x["events"] == r["events"],
                      f"pilot {r['label']} {r['stretches']}; lane {x['label']} {x['stretches']}")
    return seq, cells, gains_tab


def fmt4(v):
    return "-" if v is None else f"{v:.4f}"


def tables(raw, h, bs, b2, triple, gains_tab):
    """Readings, no bars: e, w, p*_h, class per cell of block 1 (with the e of #395 and #410 at h = 0.005 and 0.01), then the three-h table of block 2 and the observed order."""
    print(f"\n[reading] block 1 at h = {h:g}: B, p*_h, e = edge/p*_h - 1, w, e < -2w, gains at p*_h (m, p), class; e at h = 0.005 and 0.01 where stored (I410-win, I395-mac)")
    for B in bs:
        p = E.edge_path(raw, B, h)
        if not os.path.exists(p):
            continue
        j = json.load(open(p))
        if j.get("status") != "ok":
            print(f"  {B:<6g} ps {j['ps']:.10e}  edge status: {j.get('status')}")
            continue
        g = gains_tab.get(B)
        o = {hh: e_any(raw, B, hh) for hh in (0.005, 0.01)}
        print(f"  {B:<6g} ps {j['ps']:.10e}  e {j['e']:+.6e}  w {j['w_rel']:.2e}  {'detached' if j['e'] < -2 * j['w_rel'] else 'at p*_h':<9s}  " +
              (f"gains {fmt4(g['gain_m'])}, {fmt4(g['gain_p'])} {g['cls']}" if g else "gains -") + "   e(0.005) " + (f"{o[0.005][0]:+.3e} ({o[0.005][2]})" if o[0.005] else "-") + "  e(0.01) " + (f"{o[0.01][0]:+.3e} ({o[0.01][2]})" if o[0.01] else "-"))
    h3, h2, h1 = triple
    print(f"\n[reading] block 2: e at h = {h3:g}, {h2:g}, {h1:g} (this folder's edge record, else #382's), the differences and the observed order")
    for B in b2:
        ee = {hh: e_any(raw, B, hh, E3_SRCS) for hh in (h3, h2, h1)}
        if any(v is None for v in ee.values()):
            continue
        ok3, d3, d2, o = e3_verdict(ee[h3][0], ee[h2][0], ee[h1][0])
        print(f"  {B:<6g} e({h3:g}) {ee[h3][0]:+.6e}  e({h2:g}) {ee[h2][0]:+.6e}  e({h1:g}) {ee[h1][0]:+.6e}  |d fine| {d3:.4e}  |d coarse| {d2:.4e}  order {o if o is None else round(o, 3)}  w {ee[h3][1]:.2e}")


def analyze_cmd(raw, o):
    global results
    results = []
    h = float(o.get("h", H3))
    bs = floats(o["bs"]) if "bs" in o else BLOCK1
    b2 = floats(o["b2"]) if "b2" in o else BLOCK2
    triple = floats(o["triple"]) if "triple" in o else (H3, H2, H1)
    stall_end = float(o.get("stall_end", STALL_END_0025))
    tol = float(o.get("tol", TOL_EDGE))
    E.MUT = pf.MUT = pl.MUT = MUT
    print(f"settled_mass_prompt_edge0025.py analyze {raw}: numpy {np.__version__}, h {h:g}, block 1 {bs}, block 2 {b2}, triple {triple}, stall end {stall_end:g}, mutation {MUT}", flush=True)
    if "noplanted" not in o:
        planted_checks(raw)
    gains_tab = {}
    if "noreal" not in o:
        seq, cells, gains_tab = real_checks(raw, h, bs, b2, triple, stall_end, tol)
        tables(raw, h, bs, b2, triple, gains_tab)
    bad = [r for r in results if not r[1] and r[2]]
    print(f"\n{len(results)} checks, failed {sorted({r[0] for r in bad})}; mutation {MUT}", flush=True)
    return 1 if bad else 0


# --------------------------------------------------------------------------------------------------------------------
def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def main():
    global MUT, RAW
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = opts(sys.argv[2:])
    MUT = o.get("mutate")
    RAW = os.path.abspath(o["raw"]) if "raw" in o else None
    install_guard(float(o.get("minfree", MINFREE_GB)))
    if cmd == "pilot":
        pf.MUT = pl.MUT = E.MUT = MUT
        pilot_cmd(RAW, float(o["B"]), float(o["h"]), float(o.get("d", 1e-6)))
    elif cmd in ("edge", "gain", "second", "planted_edge", "planted", "table", "report"):
        if RAW and "raw" in o:
            sys.argv = [sys.argv[0], cmd] + [f"--raw={RAW}" if a.startswith("--raw=") else a for a in sys.argv[2:]]
        sys.argv[0] = E.__file__
        E.main()
    elif cmd == "analyze":
        sys.exit(analyze_cmd(RAW, o))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
