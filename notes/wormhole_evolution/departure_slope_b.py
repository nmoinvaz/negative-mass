#!/usr/bin/env python3
"""#451: the D = 6 departure slope at B = 0.04, 0.07, 0.2 against #324's model (coordinator's reading of I451-win).

    python3 departure_slope_b.py [--raw=<negative-mass-raw>] [--folder=I451-win] [--tcap=B:X,...] [--tlo=T] [--mutate=NAME]

--tlo=T (post hoc, #493): #324's growth branch starts at t >= T instead of CRIT['t_lo'] = 4. At h = 0.00125, B = 0.04 and 0.2, ln u dips once
just after t = 4 and the declared reader keeps no slice; T = 5 reads them. A run with --tlo gates nothing new: it is a post hoc reading.

#493: --folder=I493-win --tcap=0.2:75 reads that folder's pairs (a pair missing there is read from I451-win and marked so), checks its own
bisections (runs/bisect: hi - lo <= 1e-12, not stopped, the final lo and hi run on that machine, not taken from the stored points) and
reports each new p*_h against the stored one of #228 or #326 (XM). The events of a pair must lie inside t <= its B's tcap (28 by default).

Stored runs only: the laptop's pairs (I451-win/runs/pairs, `departure_lifetime.py pair --B --bis`). #324's reader, imported unchanged:
make_pair, single or splice (the 1e-11 pair spliced with the 1e-12 pair where both separate), depart at eps 0.1, windows of 2 decades,
pred_windows (each window's slope against r_th/(W - rdot) for REL, r_th/W for ABS). Declared in I451-win's README before the runs:
  RUNS   every pair with fates (-1, +1) and both events inside t <= 28 (gated as declared; a pair that fails does not enter SLOPE).
  SLOPE  in each window of each usable (B, h), |slope / model - 1| <= 0.02 for REL and for ABS.
PL: #324's own planted check chk_PLR through the same functions. Mutations are #324's (w_scale, eps_abs, ...), passed through, and
memo_ends (the final lo and hi of each bisection read as stored points: RUNS fails for every bisection of the folder) and xs_flip
(#451's fates reversed: XS fails wherever a #451 run lies outside the bracket).
XS: each run of #451 (I451-win, the same machine) at a bisected (B, h) has the fate the new bracket gives it, -1 at or below lo, +1 at or
above hi.
Exit 1 when a check fails.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import departure_lifetime as dl                           # noqa: E402
sys.argv = sys_argv

PAIRS = [(B, hk, d) for B in (0.04, 0.07, 0.2) for hk in (1, 2) for d in (1e-11, 1e-12)]


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    folder = o.get("folder", "I451-win")
    tcaps = {float(k): float(v) for k, v in (x.split(":") for x in o.get("tcap", "").split(",") if x)}
    dl.LMUT = o.get("mutate")
    if "tlo" in o:
        dl.CRIT["t_lo"] = float(o["tlo"])
        print(f"POST HOC: growth branch from t >= {dl.CRIT['t_lo']:g} (declared 4)")
    print(f"departure_slope_b.py: raw {raw}, folder {folder}, tcap {tcaps or 28}, mutation {dl.LMUT}")
    bad = []
    bdir = os.path.join(raw, folder, "runs", "bisect")
    if folder != "I451-win" and os.path.isdir(bdir):
        ref = {0.04: "I228-dh610", 0.07: "I228-dh610", 0.2: "I326-dh610"}
        for sub_ in sorted(os.listdir(bdir)):
            sm = json.load(open(os.path.join(bdir, sub_, "summary.json")))
            pts = [json.loads(x) for x in open(os.path.join(bdir, sub_, "points.jsonl")) if '"bisect"' in x]
            ends = [p for p in pts if p["A"] in (sm["lo"], sm["hi"])]
            own = len(ends) >= 2 and not any(p.get("memo") or dl.LMUT == "memo_ends" for p in ends)   # memo_ends: the ends read as stored points
            w = sm["hi"] - sm["lo"]
            ok = w <= 1e-12 and not sm.get("stopped") and not sm.get("error") and own
            print(f"[{'pass' if ok else 'FAIL'}] RUNS bisection {sub_}: hi - lo {w:.2e}, stopped {sm.get('stopped')}, final lo and hi run here {own}, "
                  f"{sum(1 for p in pts if not p.get('memo'))} runs here, {sum(1 for p in pts if p.get('memo'))} stored")
            bad += [] if ok else [f"RUNS {sub_}"]
            xs = []                                    # XS: #451's runs at this (B, h) against this bracket (one machine: the fates must agree)
            for f in sorted(os.listdir(os.path.join(raw, "I451-win", "runs", "pairs"))):
                if f.startswith(f"pair_D6_B{sm['B']:g}_h{sm['h']:g}_d"):
                    _, m = dl.load_side(os.path.join(raw, "I451-win", "runs", "pairs", f))
                    fa = m.get("rec", {}).get("fate40")
                    fa = -fa if (dl.LMUT == "xs_flip" and fa) else fa
                    want = -1 if m["A"] <= sm["lo"] else 1 if m["A"] >= sm["hi"] else None
                    xs.append((m["A"] - sm["pstar"], fa, want))
            okx = all(w is None or fa not in (-1, 1) or fa == w for _, fa, w in xs)      # a run with no event (fate 0) is not compared
            print(f"[{'pass' if okx else 'FAIL'}] XS {sub_}: #451's runs at this (B, h) against this bracket: " + "; ".join(
                f"A - p*_h {d:+.2e} fate {fa} (bracket says {w})" for d, fa, w in xs))
            bad += [] if okx else [f"XS {sub_}"]
            rp = os.path.join(raw, ref[sm["B"]], "runs", "bisect", sub_, "summary.json")
            if os.path.exists(rp):
                r0 = json.load(open(rp))
                print(f"  XM (reported) {sub_}: p*_h here {sm['pstar']!r}, {ref[sm['B']]}'s {r0['pstar']!r}: difference {sm['pstar'] - r0['pstar']:+.3e} "
                      f"(brackets {w:.1e}, {r0['hi'] - r0['lo']:.1e})")
    dl.chk_PLR()
    bad += [c[0] for c in getattr(dl, "CHECKS", []) if c[2] is False and c[0].startswith("PLR")]
    D, W = 6, dl.Wm(6)
    P = {}
    for B, hk, d in PAIRS:
        h = dl.hval(D, hk)
        paths = [os.path.join(raw, folder, "runs", "pairs", f"pair_D6_B{B:g}_h{h:g}_d{d:g}_side{sd}.npz") for sd in (-1, 1)]
        src = folder
        if not all(os.path.exists(x) for x in paths):
            paths = [os.path.join(raw, "I451-win", "runs", "pairs", os.path.basename(x)) for x in paths]
            src = "I451-win"
        tc = tcaps.get(B, 28.0)
        fates = []
        for p in paths:
            _, m = dl.load_side(p)
            rec = m.get("rec", {})
            T = rec.get("T40")
            fates.append((rec.get("fate40"), T))
        ok = [f for f, _ in fates] == [-1, 1] and all(T is not None and T <= tc for _, T in fates)
        print(f"  RUNS B = {B:g} h = {h:g} delta = {d:g}{'' if src == folder else ' (from ' + src + ')'}: fates {[f for f, _ in fates]}, T40 {[None if T is None else round(T, 3) for _, T in fates]} -> {'usable' if ok else 'not usable'}")
        if ok:
            P[(B, hk, d)] = dl.make_pair(paths, d)
    okr = len(P) == len(PAIRS)
    print(f"[{'pass' if okr else 'FAIL'}] RUNS: {len(P)} of {len(PAIRS)} pairs with fates (-1, +1) inside t <= tcap")
    bad += [] if okr else ["RUNS"]
    n_used = 0
    for B in (0.04, 0.07, 0.2):
        for hk in (1, 2):
            a, b = P.get((B, hk, 1e-11)), P.get((B, hk, 1e-12))
            if a is None and b is None:
                print(f"  B = {B:g} hk = {hk}: no usable pair")
                continue
            C = dl.splice(a, b) if (a is not None and b is not None) else dl.single(a if a is not None else b)
            how = "spliced 1e-11 | 1e-12" if (a is not None and b is not None) else f"single {(a or b)['delta']:g}"
            rd = {(dl.CRIT["eps_ref"], rel): dl.depart(C, dl.ES, dl.CRIT["eps_ref"], rel=rel) for rel in (True, False)}
            R = dict(D=D, hk=hk, W=W, C=C, rd=rd, ws={k: dl.windows(v, W) for k, v in rd.items()})
            for rel in (True, False):
                pw = dl.pred_windows(R, rel)
                ws = R["ws"][(dl.CRIT["eps_ref"], rel)]
                vals = [(x["a"], x["b"], p) for x, p in zip(ws, pw) if x["ok"] and p is not None]
                ok = bool(vals) and all(abs(p) <= 0.02 for _, _, p in vals)
                n_used += 1 if vals else 0
                print(f"[{'pass' if ok else 'FAIL'}] SLOPE B = {B:g} h = {dl.hval(D, hk):g} ({how}) {'REL r_th/(W - rdot)' if rel else 'ABS r_th/W'}: "
                      + ("; ".join(f"e {x:g}-{y:g} {p:+.4f}" for x, y, p in vals) if vals else "no window") + " (bar 0.02)")
                bad += [] if ok else [f"SLOPE B{B:g} hk{hk} {'REL' if rel else 'ABS'}"]
    print(f"\n{n_used} (B, h, model) cases with windows; failed {bad}; mutation {dl.LMUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
