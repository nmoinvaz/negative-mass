#!/usr/bin/env python3
"""#451: the D = 6 departure slope at B = 0.04, 0.07, 0.2 against #324's model (coordinator's reading of I451-win).

    python3 departure_slope_b.py [--raw=<negative-mass-raw>] [--mutate=NAME]

Stored runs only: the laptop's pairs (I451-win/runs/pairs, `departure_lifetime.py pair --B --bis`). #324's reader, imported unchanged:
make_pair, single or splice (the 1e-11 pair spliced with the 1e-12 pair where both separate), depart at eps 0.1, windows of 2 decades,
pred_windows (each window's slope against r_th/(W - rdot) for REL, r_th/W for ABS). Declared in I451-win's README before the runs:
  RUNS   every pair with fates (-1, +1) and both events inside t <= 28 (gated as declared; a pair that fails does not enter SLOPE).
  SLOPE  in each window of each usable (B, h), |slope / model - 1| <= 0.02 for REL and for ABS.
PL: #324's own planted check chk_PLR through the same functions. Mutations are #324's (w_scale, eps_abs, ...), passed through.
Exit 1 when a check fails.
"""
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
    dl.LMUT = o.get("mutate")
    print(f"departure_slope_b.py: raw {raw}, mutation {dl.LMUT}")
    bad = []
    dl.chk_PLR()
    bad += [c[0] for c in getattr(dl, "CHECKS", []) if c[2] is False and c[0].startswith("PLR")]
    D, W = 6, dl.Wm(6)
    P = {}
    for B, hk, d in PAIRS:
        h = dl.hval(D, hk)
        paths = [os.path.join(raw, "I451-win", "runs", "pairs", f"pair_D6_B{B:g}_h{h:g}_d{d:g}_side{sd}.npz") for sd in (-1, 1)]
        fates = []
        for p in paths:
            _, m = dl.load_side(p)
            rec = m.get("rec", {})
            T = rec.get("T40")
            fates.append((rec.get("fate40"), T))
        ok = [f for f, _ in fates] == [-1, 1] and all(T is not None and T <= 28.0 for _, T in fates)
        print(f"  RUNS B = {B:g} h = {h:g} delta = {d:g}: fates {[f for f, _ in fates]}, T40 {[None if T is None else round(T, 3) for _, T in fates]} -> {'usable' if ok else 'not usable'}")
        if ok:
            P[(B, hk, d)] = dl.make_pair(paths, d)
    okr = len(P) == len(PAIRS)
    print(f"[{'pass' if okr else 'FAIL'}] RUNS: {len(P)} of {len(PAIRS)} pairs with fates (-1, +1) inside t <= 28")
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
