#!/usr/bin/env python3
"""#411/#397 review: e, DET, CLS and E3 recomputed from the stored records in plain Python (coordinator's independent check).

    python3 settled_mass_prompt_edge0025_ind.py [--raw=<negative-mass-raw>] [--mutate=swap_det]

Criteria in negative-mass-raw I397-mac-review/README.md. Exit 1 when a check fails.
"""
import json
import os
import sys


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"settled_mass_prompt_edge0025_ind.py: raw {raw}, mutation {mut}")
    bad = []
    rec = {}
    for B in (0.155, 0.156, 0.157, 0.158, 0.175, 0.2):
        j = json.load(open(os.path.join(raw, "I397-dh610", "edge", f"B{B:g}_h0.0025.json")))
        e = 0.5 * (j["a_et"] + j["a_non"]) / j["ps"] - 1.0
        w = abs(j["a_et"] - j["a_non"]) / j["ps"]
        ok = abs(e - j["e"]) <= 1e-12 and abs(w - j["w_rel"]) <= 1e-12 and j["status"] == "ok" and w <= 2e-9
        print(f"[{'pass' if ok else 'FAIL'}] REC B = {B:g}: e {e:+.6e} (record {j['e']:+.6e}), w {w:.3e} (record {j['w_rel']:.3e}), status {j['status']}")
        bad += [] if ok else [f"REC {B:g}"]
        rec[B] = (e, w)
    if mut == "swap_det":
        rec[0.156], rec[0.157] = rec[0.157], rec[0.156]
    det = [B for B in (0.155, 0.156, 0.157, 0.158) if rec[B][0] < -2 * rec[B][1]]
    ok = det == [0.157, 0.158]
    print(f"[{'pass' if ok else 'FAIL'}] DET: detached cells {det}; the edge leaves p*_h in (0.156, 0.157) = #286's stall end at h = 0.0025: {ok}")
    bad += [] if ok else ["DET"]
    cls_ok = True
    for B in (0.155, 0.156, 0.157, 0.158):
        rows = [json.loads(x) for x in open(os.path.join(raw, "I397-dh610", "gains", f"B{B:g}_h0.0025.jsonl")) if x.strip()]
        ps = [r for r in rows if r.get("center") == "ps" and r.get("mutation") is None]
        a0 = ps[0]["A0"]
        T = {round((r["A"] - a0) / 1e-8): r["T"] for r in ps}
        gm, gp = T[-1] - T[-100], T[1] - T[100]
        cls = "stall" if (gm >= 2 and gp >= 2) else "prompt"
        at = not (rec[B][0] < -2 * rec[B][1])
        agree = (cls == "stall") == at
        cls_ok &= agree
        print(f"  B = {B:g}: gains {gm:.4f}, {gp:.4f} -> {cls}; edge {'at p*_h' if at else 'detached'}; agree {agree}")
    print(f"[{'pass' if cls_ok else 'FAIL'}] CLS: class and edge agree in every cell")
    bad += [] if cls_ok else ["CLS"]
    for B in (0.175, 0.2):
        es = {}
        for h in (0.005, 0.01):
            j = json.load(open(os.path.join(raw, "I382-mac", "bisect", f"B{B:g}_h{h:g}_dn_et.json")))
            es[h] = 0.5 * (j["lo"] + j["hi"]) / j["ps"] - 1.0
        es[0.0025] = rec[B][0]
        fine, coarse = abs(es[0.0025] - es[0.005]), abs(es[0.005] - es[0.01])
        ok = fine < coarse
        print(f"[{'pass' if ok else 'FAIL'}] E3 B = {B:g}: e(0.0025, 0.005, 0.01) = {es[0.0025]:+.5e}, {es[0.005]:+.5e}, {es[0.01]:+.5e}; |fine| {fine:.3e} < |coarse| {coarse:.3e}")
        bad += [] if ok else [f"E3 {B:g}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
