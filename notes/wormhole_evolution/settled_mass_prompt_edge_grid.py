#!/usr/bin/env python3
"""#410: where G's ET edge leaves p*_h, on #286's 0.001 grid of B, against #286's stall end (coordinator's reading).

    python3 settled_mass_prompt_edge_grid.py [--raw=<negative-mass-raw>] [--mutate=NAME]

Stored runs only: the edge records (`edge/B<B>_h<h>.json`) and lifetime gains (`gains/B<B>_h<h>.jsonl`) of I395-mac (#395: B = 0.155,
0.16, 0.1625) and I410-win (#410: B = 0.156 ... 0.159 at h = 0.005, 0.161, 0.162 at h = 0.01), written by settled_mass_prompt_edge.py.
Declared in I410-win's README before the runs:
  RUNS  every stall scan hi - lo <= 1e-12; every edge status ok with bracket width w <= 2e-9 (relative to p*_h); #410's runs only
        (#395's cells are read, not gated here).
  DET   at each h, the B interval of width 0.001 in which the edge first leaves p*_h by more than 2 w (e < -2w), against #286's last
        stall B (0.160 at h = 0.01, 0.156 at h = 0.005): they coincide, or the offset is reported.
  CLS   the gain class at p*_h (stall: both gains >= 2, #286's bands) and the edge agree in every cell (stall with the edge at p*_h,
        prompt with it detached), or the disagreeing cells are named.
PL: a planted table with a known detachment B through the same reader. Mutation shift_e (every e of the first detached cell set to 0)
moves DET. Exit 1 when a gated check fails.
"""
import json
import math
import os
import sys

STALL_END = {0.01: 0.160, 0.005: 0.156}                  # #286's last stall B per h
CELLS = {0.005: [("I395-mac", 0.155), ("I410-win", 0.156), ("I410-win", 0.157), ("I410-win", 0.158), ("I410-win", 0.159), ("I395-mac", 0.16)],
         0.01: [("I395-mac", 0.155), ("I395-mac", 0.16), ("I410-win", 0.161), ("I410-win", 0.162), ("I395-mac", 0.1625)]}


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def gain_class(rows):
    ps = [r for r in rows if r["center"] == "ps"]
    a0 = ps[0]["A0"]
    t = {round(r["A"] - a0, 12): r["T"] for r in ps}
    gm = t[round(-1e-8, 12)] - t[round(-1e-6, 12)]
    gp = t[round(1e-8, 12)] - t[round(1e-6, 12)]
    return gm, gp, "stall" if (gm >= 2 and gp >= 2) else "prompt"


def first_detached(seq):
    """seq: [(B, e, w)] in B order; the first B with e < -2w after which every larger B is detached too, and the B before it."""
    det = [e < -2 * w for _, e, w in seq]
    for i in range(len(seq)):
        if all(det[i:]):
            return (seq[i - 1][0] if i > 0 else None), seq[i][0]
    return None, None


def main():
    o = opts(sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"settled_mass_prompt_edge_grid.py: raw {raw}, mutation {mut}")
    bad = []
    # PL: a planted table, detached from the fourth B on
    pl = [(0.155, -1e-9, 2e-9), (0.156, -1e-9, 2e-9), (0.157, -1e-9, 2e-9), (0.158, -1e-4, 2e-9), (0.159, -5e-4, 2e-9)]
    ok = first_detached(pl) == (0.157, 0.158)
    print(f"[{'pass' if ok else 'FAIL'}] PL: planted table detaching at 0.158: {first_detached(pl)}")
    bad += [] if ok else ["PL"]
    for h in (0.005, 0.01):
        seq, cls_rows = [], []
        print(f"\n  h = {h:g}: B, e = edge/p*_h - 1, w, detached (e < -2w), gains at p*_h (m, p), class, stall scan hi - lo")
        for root, B in CELLS[h]:
            E = json.load(open(os.path.join(raw, root, "edge", f"B{B:g}_h{h:g}.json")))
            G = [json.loads(x) for x in open(os.path.join(raw, root, "gains", f"B{B:g}_h{h:g}.jsonl")) if x.strip()]
            e, w = E["e"], E["w_rel"]
            hl = E.get("ps_hi_lo")
            seq.append((B, e, w))
            gm, gp, cl = gain_class(G)
            det = e < -2 * w
            cls_rows.append((B, cl, det))
            okr = E["status"] == "ok" and w <= 2e-9 and (hl is None or hl <= 1e-12) if root == "I410-win" else True   # RUNS: #410's own runs
            print(f"  {B:<7g} {root:<9s} e {e:+.6e}  w {w:.3e}  {'detached' if det else 'at p*_h':<9s} gains {gm:.4f}, {gp:.4f} {cl:<7s} hi-lo {hl if hl is not None else float('nan'):.2e}"
                  f"  RUNS {('pass' if okr else 'FAIL') if root == 'I410-win' else '(#395)'}")
            bad += [] if okr else [f"RUNS B{B:g} h{h:g}"]
        if mut == "shift_e":
            i = next(k for k, (_, e, w) in enumerate(seq) if e < -2 * w)
            seq[i] = (seq[i][0], 0.0, seq[i][2])
        lo, hi = first_detached(seq)
        se = STALL_END[h]
        ok = lo is not None and abs(lo - se) < 1e-9 and abs(hi - se - 0.001) < 1e-9
        print(f"[{'pass' if ok else 'FAIL'}] DET h = {h:g}: the edge leaves p*_h between B = {lo} and {hi}; #286's stall ends between {se:g} and {se + 0.001:g}")
        bad += [] if ok else [f"DET h{h:g}"]
        dis = [B for B, cl, det in cls_rows if (cl == "stall") == det]
        ok = not dis
        print(f"[{'pass' if ok else 'FAIL'}] CLS h = {h:g}: gain class and edge agree in every cell; disagreeing cells {dis}")
        bad += [] if ok else [f"CLS h{h:g}"]
        es = [(B, e) for B, e, w in seq if e < -2 * w]
        mono = all(es[k + 1][1] <= es[k][1] for k in range(len(es) - 1))
        print(f"  (reported) e of the detached cells in B order: {', '.join(f'{B:g}: {e:+.2e}' for B, e in es)}; monotone in B: {mono}")
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
