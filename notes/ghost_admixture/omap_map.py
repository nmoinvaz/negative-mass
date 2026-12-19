#!/usr/bin/env python3
"""The outcome map of #46 from stored runs: per-point classes at two dx, boundaries, agreement rule, T_++ signs.

    python3 omap_map.py map   DIR [--dxc=2e-4] [--dxf=1e-4] [--csv=PREFIX] [--mutate=shift|tol_x100]
    python3 omap_map.py cfl   DIR CFLDIR [--dxc=2e-4] [--dxf=1e-4] [--mutate=shiftB]
    python3 omap_map.py cflplan DIR CFLDIR [--dxc=2e-4] [--dxf=1e-4]
    python3 omap_map.py selftest [--mutate=shift|tol_x100]

`map` reads DIR/B*_dx<dx>.jsonl (one file per B and dx, the job format of omap.py), recomputes every class with
omap.classify, and prints: the grid table (class at dx_c / dx_f for every grid point), the boundaries of every B at both
dx with the agreement rule of outcome_map.md section 5, the T_++ readings of every collapsing run, and the readings of the
F runs. With --csv=PREFIX it writes PREFIX_points.csv (every stored run, both dx) and PREFIX_boundaries.csv.
`cfl` compares the class and sub-case of the stored runs of DIR with the same points rerun at other CFL numbers in
CFLDIR (files B*_dx<dx>_cfl<c>.jsonl). It exits 1 when an F point leaves F or any class or sub-case differs; --mutate=shiftB
files each CFL run under the next larger B, and must make it exit 1.
`cflplan` prints the jobs.txt lines of the CFL reruns of outcome_map.md section 5: every F grid point at both dx and every
grid point of B = 0.5 and B = 1.0, at CFL 0.15 and 0.45, without refinement, into CFLDIR.
`selftest` runs the agreement rule on planted boundary lists with known answers; --mutate=shift moves every dx_c bracket
by 1e-4 of its midpoint and --mutate=tol_x100 multiplies the tolerance by 100, and either must make the selftest fail.
Agreement rule (declared in outcome_map.md before data): a boundary of one dx agrees with the other dx when the other has
a boundary with the same lower|upper class pair whose bracket midpoint differs by at most 3e-5 of the midpoint (3e-3 for
F|H, H|F, F|U, U|F). Nothing is averaged; a boundary without a partner is reported with the nearest same-pair distance.
"""
import csv
import glob
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omap  # noqa: E402

AGREE_REL = 3e-5
AGREE_REL_F = 3e-3


def agree_tol(c1, c2, scale=1.0):
    s = {c1, c2}
    return scale * (AGREE_REL_F if "F" in s and not s & {"D", "W"} else AGREE_REL)


def load_dx(d, dx):
    """{B: dict(cfg, runs {p: rec}, cls {p: classify dict})} for the files of one dx."""
    out = {}
    for f in sorted(glob.glob(os.path.join(d, f"B*_dx{dx}.jsonl"))):
        with open(f) as fh:
            lines = [json.loads(x) for x in fh if x.strip()]
        cfg = lines[0]
        if abs(cfg["cfg"]["dx"] - float(dx)) > 1e-12 * float(dx):
            raise SystemExit(f"{f}: dx {cfg['cfg']['dx']} is not {dx}")
        runs = {r["p"]: r for r in lines[1:] if r.get("kind") == "eval"}
        t_end = cfg["cfg"]["t_end"]
        out[cfg["B"]] = dict(cfg=cfg, runs=runs, path=f, cls={p: omap.classify(r, t_end) for p, r in runs.items()})
    return out


def pairs(cls):
    """Adjacent evolved points with different classes: (p_lo, p_hi, class_lo, class_hi)."""
    ps = sorted(cls)
    return [(a, b, cls[a]["cls"], cls[b]["cls"]) for a, b in zip(ps, ps[1:]) if cls[a]["cls"] != cls[b]["cls"]]


def mid(b):
    return 0.5 * (b[0] + b[1])


def match(b, others, scale=1.0):
    """(agrees, nearest relative distance) of boundary b against the boundaries of the other dx with the same pair."""
    same = [o for o in others if o[2] == b[2] and o[3] == b[3]]
    if not same:
        return False, None
    dist = min(abs(mid(o) - mid(b)) / mid(b) for o in same)
    return dist <= agree_tol(b[2], b[3], scale), dist


def shift_boundaries(bs, rel):
    return [(a * (1 + rel), b * (1 + rel), c1, c2) for a, b, c1, c2 in bs]


def agreement(bc, bf, scale=1.0):
    """Boundary lists of the coarse and fine dx at one B: per-boundary results for both."""
    return ([(b, *match(b, bf, scale)) for b in bc], [(b, *match(b, bc, scale)) for b in bf])


def selftest(mutate):
    sc = 100.0 if mutate == "tol_x100" else 1.0
    fine = [(0.4, 0.4000004, "D", "H"), (0.7, 0.7007, "H", "F"), (1.0, 1.0000004, "F", "D")]
    rows = [
        ("same boundary, 1e-6 apart", [(0.4000004, 0.4000008, "D", "H")], True),
        ("same pair, 1e-4 apart", [(0.40004, 0.40004004, "D", "H")], False),
        ("F|H pair, 1e-3 apart is inside 3e-3", [(0.7007, 0.70140, "H", "F")], True),
        ("F|H pair, 1e-2 apart", [(0.7007, 0.7077, "H", "F")], False),
        ("D|H pair at the F|D position", [(1.0, 1.0000004, "D", "H")], False),
        ("no boundary at the other dx", [(2.0, 2.0000004, "D", "H")], False),
    ]
    bad = 0
    for name, bc, want in rows:
        if mutate == "shift":
            bc = shift_boundaries(bc, 1e-4)
        got = agreement(bc, fine, sc)[0][0][1]
        ok = got == want
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'} agreement: {name}: agrees {got}, expected {want}")
    print(f"  {bad} of {len(rows)} planted agreement cases wrong under --mutate={mutate or 'none'}")
    return bad


def point_rows(B, dx, data):
    rows = []
    for p in sorted(data["runs"]):
        r, c = data["runs"][p], data["cls"][p]
        row = dict(B=B, dx=dx, p=repr(p), stage=r["stage"], cls=c["cls"], sub=c["sub"], status=r["status"],
                   t=f"{r['t']:.6g}", peak=f"{r['peak']:.6g}", m_end=f"{r['m_end']:.6g}", nsteps=r["nsteps"],
                   wall=f"{r['wall']:.1f}")
        for k in (1, 2, 3):
            h = r["hz"][k]
            tag = f"t{omap.THR[k]:g}"
            if h is None:
                row.update({f"{tag}_read": "none", f"{tag}_tpp": "", f"{tag}_tpp_rel": "", f"{tag}_tmm": "",
                            f"{tag}_WG_over_wR": "", f"{tag}_hc": ""})
            else:
                row.update({f"{tag}_read": "yes" if omap.readable(h) else "filler", f"{tag}_tpp": f"{h['tpp']:.6e}",
                            f"{tag}_tpp_rel": f"{h['tpp_rel']:.6e}", f"{tag}_tmm": f"{h['tmm']:.6e}",
                            f"{tag}_WG_over_wR": f"{h['ratio']:.6g}", f"{tag}_hc": f"{h['hc']:.3e}"})
        rows.append(row)
    return rows


def lab(c):
    return "-" if c is None else c["cls"] + (c["sub"] or "")


def grid_table(dc, df):
    Bs = sorted(set(dc) | set(df))
    ps = sorted({p for d in (dc, df) for B in d for p, r in d[B]["runs"].items() if r["stage"] == "grid"})
    print("Class at every grid point, dx_c / dx_f (one letter when equal). Columns are B.\n")
    print("| p \\ B | " + " | ".join(f"{B:g}" for B in Bs) + " |")
    print("|" + "---|" * (len(Bs) + 1))
    dis = 0
    n = 0
    for p in ps:
        cells = []
        for B in Bs:
            a = dc.get(B, {}).get("cls", {}).get(p)
            b = df.get(B, {}).get("cls", {}).get(p)
            ca = a["cls"] if a else "-"
            cb = b["cls"] if b else "-"
            if a and b:
                n += 1
                dis += ca != cb
            cells.append(ca if ca == cb else f"{ca}/{cb}")
        print(f"| {p:g} | " + " | ".join(cells) + " |")
    print(f"\nGrid points with a class at both dx: {n}; different class at the two dx: {dis}.")
    return n, dis


def boundary_report(dc, df, scale, mutate, csvw):
    Bs = sorted(set(dc) | set(df))
    tot = dict(n=0, agree=0)
    print("\n| B | dx | lower | upper | p_lo | p_hi | rel width | other dx | nearest same-pair distance |")
    print("|---|---|---|---|---|---|---|---|---|")
    for B in Bs:
        bc = pairs(dc[B]["cls"]) if B in dc else []
        bf = pairs(df[B]["cls"]) if B in df else []
        if mutate == "shift":
            bc = shift_boundaries(bc, 1e-4)
        rc, rf = agreement(bc, bf, scale)
        for name, rr in (("dx_c", rc), ("dx_f", rf)):
            for b, ok, dist in rr:
                tot["n"] += 1
                tot["agree"] += ok
                dd = "no same pair" if dist is None else f"{dist:.2e}"
                print(f"| {B:g} | {name} | {b[2]} | {b[3]} | {b[0]!r} | {b[1]!r} | {(b[1] - b[0]) / b[1]:.2e} | "
                      f"{'agrees' if ok else 'DIFFERS'} | {dd} |")
                if csvw:
                    csvw.writerow(dict(B=B, dx=name, lower=b[2], upper=b[3], p_lo=repr(b[0]), p_hi=repr(b[1]),
                                       rel_width=f"{(b[1] - b[0]) / b[1]:.3e}", agrees=int(ok),
                                       dist="" if dist is None else f"{dist:.3e}"))
    print(f"\nBoundaries: {tot['n']} listed (both dx), {tot['agree']} agree by the rule, {tot['n'] - tot['agree']} do not.")
    return tot


def tpp_report(dc, df):
    print("\n| B | dx | runs | D | H | W | U | F | T_++ > 0 at all readable of 0.9/0.99/0.999 in H | min T_++/(|T_n|+|T_g|) at 0.99 in H "
          "| max W_G/w(R_h) at 0.99 | max T_-- over H at 0.99 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    anyW = []
    for B in sorted(set(dc) | set(df)):
        for name, d in (("dx_c", dc), ("dx_f", df)):
            if B not in d:
                continue
            runs, cl = d[B]["runs"], d[B]["cls"]
            cnt = {k: sum(1 for c in cl.values() if c["cls"] == k) for k in "DHWUF"}
            Hs = [p for p, c in cl.items() if c["cls"] == "H"]
            allpos = sum(1 for p in Hs if all(s > 0 for s in cl[p]["signs"]))
            rel = [runs[p]["hz"][2]["tpp_rel"] for p in Hs]
            ratio = [runs[p]["hz"][2]["ratio"] for p in Hs]
            tmm = [runs[p]["hz"][2]["tmm"] for p in Hs]
            print(f"| {B:g} | {name} | {len(runs)} | {cnt['D']} | {cnt['H']} | {cnt['W']} | {cnt['U']} | {cnt['F']} | "
                  f"{allpos} of {len(Hs)} | {min(rel):.3e} | {max(ratio):.3f} | {max(tmm):.3e} |"
                  if Hs else f"| {B:g} | {name} | {len(runs)} | {cnt['D']} | {cnt['H']} | {cnt['W']} | {cnt['U']} | {cnt['F']} | "
                  f"- | - | - | - |")
            anyW += [(B, name, p, cl[p]["cls"]) for p, c in cl.items() if c["cls"] in ("W", "U")]
    print("\nW or U runs: " + (", ".join(f"B {B:g} {n} p {p!r} {c}" for B, n, p, c in anyW) if anyW else "none"))
    return anyW


def f_report(dc, df):
    print("\n| B | dx | p | F sub-case | status | peak | reading of T_++ at the highest readable lower threshold |")
    print("|---|---|---|---|---|---|---|")
    for B in sorted(set(dc) | set(df)):
        for name, d in (("dx_c", dc), ("dx_f", df)):
            if B not in d:
                continue
            for p in sorted(d[B]["cls"]):
                c = d[B]["cls"][p]
                if c["cls"] != "F":
                    continue
                r = d[B]["runs"][p]
                rd = "none"
                for k in (2, 1, 0):
                    h = r["hz"][k]
                    if omap.readable(h):
                        rd = f"{'+' if h['tpp'] > 0 else '-' if h['tpp'] < 0 else '0'} at {omap.THR[k]:g}"
                        break
                print(f"| {B:g} | {name} | {p!r} | {c['sub']} | {r['status']} | {r['peak']:.4f} | {rd} |")


def run_map(d, o):
    dxc, dxf = o.get("dxc", "2e-4"), o.get("dxf", "1e-4")
    mutate = o.get("mutate", "none")
    scale = 100.0 if mutate == "tol_x100" else 1.0
    dc, df = load_dx(d, dxc), load_dx(d, dxf)
    print(f"Map from {d}: dx_c = {dxc} ({len(dc)} B), dx_f = {dxf} ({len(df)} B); mutate {mutate}\n")
    csvw = pw = None
    if o.get("csv"):
        bf = open(o["csv"] + "_boundaries.csv", "w", newline="")
        csvw = csv.DictWriter(bf, fieldnames=["B", "dx", "lower", "upper", "p_lo", "p_hi", "rel_width", "agrees", "dist"])
        csvw.writeheader()
    grid_table(dc, df)
    boundary_report(dc, df, scale, mutate, csvw)
    anyW = tpp_report(dc, df)
    f_report(dc, df)
    if o.get("csv"):
        bf.close()
        rows = [r for B in sorted(dc) for r in point_rows(B, dxc, dc[B])] + [r for B in sorted(df) for r in point_rows(B, dxf, df[B])]
        with open(o["csv"] + "_points.csv", "w", newline="") as pf:
            pw = csv.DictWriter(pf, fieldnames=list(rows[0]))
            pw.writeheader()
            pw.writerows(rows)
        print(f"\nWrote {o['csv']}_points.csv ({len(rows)} runs) and {o['csv']}_boundaries.csv")
    return anyW


def run_cfl(d, cd, o):
    dxc, dxf = o.get("dxc", "2e-4"), o.get("dxf", "1e-4")
    print("| B | dx | p | CFL 0.3 | CFL 0.15 | CFL 0.45 | F moves |")
    print("|---|---|---|---|---|---|---|")
    moved = 0
    differ = 0
    n = 0
    for dx in (dxc, dxf):
        base = load_dx(d, dx)
        bs = sorted(base)
        alt = {}
        for cflv in ("0.15", "0.45"):
            for f in sorted(glob.glob(os.path.join(cd, f"B*_dx{dx}_cfl{cflv}.jsonl"))):
                with open(f) as fh:
                    lines = [json.loads(x) for x in fh if x.strip()]
                te = lines[0]["cfg"]["t_end"]
                B = lines[0]["B"]
                if o.get("mutate") == "shiftB":
                    B = bs[(bs.index(B) + 1) % len(bs)]
                for r in lines[1:]:
                    if r.get("kind") == "eval":
                        alt[(B, r["p"], cflv)] = omap.classify(r, te)
        keys = sorted({(B, p) for B, p, _ in alt})
        for B, p in keys:
            c0 = base.get(B, {}).get("cls", {}).get(p)
            if c0 is None:
                continue
            cs = [alt.get((B, p, c)) for c in ("0.15", "0.45")]
            n += 1
            mv = c0["cls"] == "F" and any(c is not None and c["cls"] != "F" for c in cs)
            moved += mv
            diff = any(c is not None and (c["cls"], c["sub"]) != (c0["cls"], c0["sub"]) for c in cs)
            differ += diff
            print(f"| {B:g} | {dx} | {p!r} | {lab(c0)} | {lab(cs[0])} | {lab(cs[1])} | "
                  f"{'F MOVES' if mv else 'class differs' if diff else 'no'} |")
    print(f"\nPoints compared: {n}; F points whose class is not F at another CFL: {moved}.")
    return moved + differ


CFL_ALL_B = (0.5, 1.0)
CFL_VALUES = ("0.15", "0.45")


def run_cflplan(d, cd, o):
    n = 0
    for dx in (o.get("dxf", "1e-4"), o.get("dxc", "2e-4")):
        data = load_dx(d, dx)
        for B in sorted(data, reverse=True):
            ps = sorted(p for p, r in data[B]["runs"].items()
                        if r["stage"] == "grid" and (data[B]["cls"][p]["cls"] == "F" or B in CFL_ALL_B))
            if not ps:
                continue
            for c in CFL_VALUES:
                name = f"B{B:g}_dx{dx}_cfl{c}"
                print(f"{name}|job --B={B!r} --dx={dx} --cfl={c} --norefine --ps={','.join(repr(p) for p in ps)} "
                      f"--out={cd}/{name}.jsonl")
                n += len(ps)
    print(f"# {n} evolutions", file=sys.stderr)


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("map", "cfl", "cflplan", "selftest"):
        print(__doc__)
        sys.exit(2)
    o = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--") and "=" in a)
    args = [a for a in sys.argv[2:] if not a.startswith("--")]
    if sys.argv[1] == "selftest":
        sys.exit(1 if selftest(o.get("mutate", "none")) else 0)
    if sys.argv[1] == "map":
        sys.exit(1 if run_map(args[0], o) else 0)
    if sys.argv[1] == "cflplan":
        run_cflplan(args[0], args[1], o)
        return
    sys.exit(1 if run_cfl(args[0], args[1], o) else 0)


if __name__ == "__main__":
    main()
