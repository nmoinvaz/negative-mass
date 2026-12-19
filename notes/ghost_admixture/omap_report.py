#!/usr/bin/env python3
"""Tables from stored omap runs (#46).

    python3 omap_report.py dev  DIR [--dx=2e-3]     per B: class at every evolved p, boundaries, F reasons, initial W_G/W_N
    python3 omap_report.py runs PATH.jsonl [...]    one line per stored run (class, status, peak, T_++ and T_-- at each threshold)
    python3 omap_report.py devmd DIR [--dx=2e-3]    markdown table of the dev scan: first D|non-D boundary per B, class counts
    python3 omap_report.py flat                     c in W_G/W_N(t=0, flat) = c (B/p)^2 for the two Gaussians
    python3 omap_report.py hccond PATH.jsonl [...]  |hc| as a multiple of eps x the largest term of W_N - W_G - w(R_h)
    python3 omap_report.py hccond --mutate=ghostsign_ham [--dx=2e-3]   the same on K5's four runs with a mutation
    python3 omap_report.py signs DIR                T_++ signs of the map at 0.9/0.99/0.999, the U runs, every negative reading
    python3 omap_report.py edges BOUNDARIES.csv     first D to non-D edge per B against the boost hyperbola, upper H|F edge shift
    python3 omap_report.py cflspread DIR CFLDIR     spread of end time and peak max m of each point across CFL 0.3, 0.15, 0.45

Classes are recomputed from the stored runs by omap.classify; nothing is read from a stored class.
"""
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omap  # noqa: E402


def load(path):
    with open(path) as f:
        lines = [json.loads(x) for x in f if x.strip()]
    cfg = lines[0]
    runs = {r["p"]: r for r in lines[1:] if r.get("kind") == "eval"}
    return cfg, runs


def table_dev(d, dx):
    files = sorted(glob.glob(os.path.join(d, f"B*_dx{dx}.jsonl")), key=lambda f: float(os.path.basename(f)[1:].split("_")[0]))
    for f in files:
        cfg, runs = load(f)
        B = cfg["B"]
        t_end = cfg["cfg"]["t_end"]
        ps = sorted(runs)
        cl = {p: omap.classify(runs[p], t_end) for p in ps}
        print(f"B = {B:g}  ({len(ps)} evolutions, {sum(r['wall'] for r in runs.values()):.0f} s)")
        print("  " + " ".join(f"{p:.5g}:{cl[p]['cls']}" for p in ps))
        for a, b in zip(ps, ps[1:]):
            if cl[a]["cls"] != cl[b]["cls"]:
                ea = omap.initial_energies(b, B, cfg["cfg"]["dx"])
                print(f"  boundary {cl[a]['cls']}|{cl[b]['cls']}  p in [{a!r}, {b!r}]  rel width {(b - a) / b:.2e}  "
                      f"W_G/W_N(t=0) at upper end {ea['ratio']:.3f} (flat {ea['ratio_flat']:.3f})")
        why = {}
        for p in ps:
            if cl[p]["cls"] == "F":
                why.setdefault(cl[p]["why"].split(" (")[0], []).append(p)
        for k, v in why.items():
            print(f"  F: {k}: {len(v)} runs at p = {', '.join(f'{x:.6g}' for x in v[:6])}{' ...' if len(v) > 6 else ''}")
        neg = [p for p in ps if cl[p]["cls"] in ("W", "U")]
        if neg:
            print(f"  W/U at p = {neg}")


def f_reading(r):
    """For an F run, the sign of T_++ at the highest readable snapshot of 0.99, 0.9, 0.5. A reading only, never a class."""
    for k in (2, 1, 0):
        h = r["hz"][k]
        if omap.readable(h):
            return f"  reading: T++ {'+' if h['tpp'] > 0 else '-' if h['tpp'] < 0 else '0'} at {omap.THR[k]}"
    return "  reading: none"


def table_runs(paths):
    for path in paths:
        cfg, runs = load(path)
        t_end = cfg["cfg"]["t_end"]
        for p in sorted(runs):
            r = runs[p]
            c = omap.classify(r, t_end)
            tpp = " ".join(f"{h['thr']}:{h['tpp']:.3e}/{h['tmm']:.3e}" if h else f"-" for h in r["hz"][1:])
            print(f"B {r['B']:g} p {p!r} {c['cls']} status {r['status']} peak {r['peak']:.5f} T++/T-- {tpp}"
                  f"{f_reading(r) if c['cls'] == 'F' else ''}")


def table_devmd(d, dx):
    files = sorted(glob.glob(os.path.join(d, f"B*_dx{dx}.jsonl")), key=lambda f: float(os.path.basename(f)[1:].split("_")[0]))
    print("| B | first non-D p bracket | class there | W_G/W_N flat | W_G/W_N with a | evolutions | D | H | F | U | W |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for f in files:
        cfg, runs = load(f)
        B, t_end = cfg["B"], cfg["cfg"]["t_end"]
        ps = sorted(runs)
        cl = {p: omap.classify(runs[p], t_end)["cls"] for p in ps}
        n = {c: sum(1 for p in ps if cl[p] == c) for c in "DHFUW"}
        first = next(((a, b) for a, b in zip(ps, ps[1:]) if cl[a] == "D" and cl[b] != "D"), None)
        if first is None:
            print(f"| {B:g} | none | | | | {len(ps)} | " + " | ".join(str(n[c]) for c in "DHFUW") + " |")
            continue
        a, b = first
        e = omap.initial_energies(b, B, cfg["cfg"]["dx"])
        print(f"| {B:g} | [{a:.6g}, {b:.6g}] | {cl[b]} | {e['ratio_flat']:.2f} | {e['ratio']:.2f} | {len(ps)} | "
              + " | ".join(str(n[c]) for c in "DHFUW") + " |")


def flat_coefficient():
    e = omap.initial_energies(1.0, 1.0, 2e-3)
    print(f"W_G/W_N(t=0, flat) = {e['ratio_flat']:.6f} (B/p)^2")


EPS = 2.0 ** -52


def cond_hc(h):
    """|W_N - W_G - w(R_h)| in units of eps x max(W_N, W_G): what the cancellation alone can cost."""
    return abs(h["hc"]) * h["wR"] / (EPS * max(h["WN"], h["WG"]))


def table_hccond(paths, mutate, dx):
    if mutate:
        recs = [omap.Evaluator(B, omap.make_cfg(dx, mutate=mutate, rg=3.0, dg=1.0), None)(p, "k5")
                for B, p in ((0.5, 0.559017), (1.0, 1.030776), (1.0, 1.280625), (2.0, 2.015564))]
        sets = [(f"K5 runs, dx={dx:g}, {mutate}", recs)]
    else:
        sets = []
        for path in paths:
            with open(path) as f:
                lines = [json.loads(x) for x in f if x.strip()]
            sets.append((os.path.basename(path), [r for r in lines[1:] if r.get("kind") == "eval"]))
    print(f"{'file':<28} {'n':>4} {'worst |hc|':>11} {'over 1e-9':>9} {'worst in eps*Wmax':>18} {'W_G/w there':>12}")
    for label, recs in sets:
        hs = [(r["p"], k, h) for r in recs for k, h in enumerate(r["hz"]) if omap.readable(h)]
        w = max(hs, key=lambda x: cond_hc(x[2]))
        over = sum(abs(h["hc"]) > 1e-9 for _, _, h in hs)
        worst_abs = max(abs(h["hc"]) for _, _, h in hs)
        print(f"{label:<28} {len(hs):>4} {worst_abs:>11.2e} {over:>9} {cond_hc(w[2]):>18.2f} {w[2]['ratio']:>12.3e}"
              f"  (p={w[0]:g}, thr {w[2]['thr']:g}, t={w[2]['t']:.2e})")


def table_signs(d):
    """T_++ signs of every readable snapshot of the map files DIR/B<B>_dx<dx>.jsonl (the CFL files are not read)."""
    import re
    files = sorted((f for f in glob.glob(os.path.join(d, "B*_dx*.jsonl")) if re.fullmatch(r"B[0-9.]+_dx[0-9e.-]+\.jsonl", os.path.basename(f))),
                   key=lambda f: (float(os.path.basename(f)[1:].split("_")[0]), -float(os.path.basename(f).split("_dx")[1][:-6])))
    sign, upat, neg, ncls, grid, cost = {}, {}, [], {}, {}, {}
    tm, wgmax = {}, {}
    for f in files:
        cfg, runs = load(f)
        B, dx, t_end = cfg["B"], cfg["cfg"]["dx"], cfg["cfg"]["t_end"]
        for p in sorted(runs):
            r = runs[p]
            c = omap.classify(r, t_end)
            ncls[c["cls"]] = ncls.get(c["cls"], 0) + 1
            cost[dx] = [cost.get(dx, [0, 0.0])[0] + 1, cost.get(dx, [0, 0.0])[1] + r["wall"]]
            if r["stage"] == "grid":
                k = (dx, c["sub"] or c["cls"])
                grid[k] = grid.get(k, 0) + 1
            pat = ""
            for k in (1, 2, 3):
                h = r["hz"][k]
                if not omap.readable(h):
                    pat += "."
                    continue
                s = "+" if h["tpp"] > 0 else "-" if h["tpp"] < 0 else "0"
                pat += s
                sign[(omap.THR[k], s)] = sign.get((omap.THR[k], s), 0) + 1
                m = "+" if h["tmm"] > 0 else "-" if h["tmm"] < 0 else "0"
                tm[(omap.THR[k], m)] = tm.get((omap.THR[k], m), 0) + 1
                wgmax[omap.THR[k]] = max(wgmax.get(omap.THR[k], 0.0), h["ratio"])
                if s != "+":
                    neg.append((B, dx, p, c["cls"], h, r["hz"][1]))
            if c["cls"] == "U":
                e = upat.setdefault((B, dx, pat), [0, 1e99, -1e99, 1e99, -1e99])
                e[0] += 1
                e[1], e[2] = min(e[1], p), max(e[2], p)
                h = r["hz"][3]
                if omap.readable(h):
                    e[3], e[4] = min(e[3], h["tpp"]), max(e[4], h["tpp"])
    print("runs by class (both dx, grid and bisection): " + ", ".join(f"{k} {v}" for k, v in sorted(ncls.items())) + f"; total {sum(ncls.values())}")
    print("\ngrid points by class and F sub-case (F1 status 2 without a 0.99 snapshot, F2 status 1 without one, F3 status 3, F4 non-finite, F5 status 0 not dispersed)\n")
    names = sorted({k[1] for k in grid})
    print("| dx | " + " | ".join(names) + " | total |\n|" + "---|" * (len(names) + 2))
    for dx in sorted({k[0] for k in grid}, reverse=True):
        print(f"| {dx:g} | " + " | ".join(str(grid.get((dx, n), 0)) for n in names) + f" | {sum(grid.get((dx, n), 0) for n in names)} |")
    print("\nevolutions and wall time summed over the stored runs\n\n| dx | evolutions | wall (h) |\n|---|---|---|")
    for dx in sorted(cost, reverse=True):
        print(f"| {dx:g} | {cost[dx][0]} | {cost[dx][1] / 3600:.2f} |")
    print("\n| threshold | T_++ > 0 | T_++ < 0 | T_++ = 0 |\n|---|---|---|---|")
    for t in omap.THR[1:]:
        print(f"| {t:g} | {sign.get((t, '+'), 0)} | {sign.get((t, '-'), 0)} | {sign.get((t, '0'), 0)} |")
    print("\n| threshold | T_-- > 0 | T_-- < 0 | T_-- = 0 | max W_G/w(R_h) |\n|---|---|---|---|---|")
    for t in omap.THR[1:]:
        print(f"| {t:g} | {tm.get((t, '+'), 0)} | {tm.get((t, '-'), 0)} | {tm.get((t, '0'), 0)} | {wgmax.get(t, 0.0):.6g} |")
    print("\nU runs: signs at 0.9 0.99 0.999 ('.' = no readable snapshot)\n")
    print("| B | dx | signs | runs | p range | T_++ at 0.999, min | T_++ at 0.999, max |\n|---|---|---|---|---|---|---|")
    for (B, dx, pat), e in sorted(upat.items(), key=lambda kv: (kv[0][0], -kv[0][1], kv[0][2])):
        rng = "-" if e[3] > 1e90 else f"{e[3]:.3e} | {e[4]:.3e}"
        print(f"| {B:g} | {dx:g} | {pat} | {e[0]} | {e[1]:.6g} ... {e[2]:.6g} | " + (rng if e[3] < 1e90 else "- | -") + " |")
    print("\nEvery readable snapshot with T_++ <= 0 that is not at 0.999 (R_h and W in code units; T_++ at 0.9 of the same run)\n")
    print("| B | dx | p | class | thr | R_h | cell | a(R_h) | W_N | W_G | w(R_h) | T_++,N | T_++,G | T_++ | T_++/(\\|N\\|+\\|G\\|) | W_G/w | \\|hc\\| | T_++ at 0.9 |")
    print("|" + "---|" * 18)
    for B, dx, p, cl, h, h9 in neg:
        if h["thr"] == 0.999:
            continue
        print(f"| {B:g} | {dx:g} | {p!r} | {cl} | {h['thr']:g} | {h['Rh']:.4f} | {h['ih']} | {h['aR']:.1f} | {h['WN']:.1f} | {h['WG']:.1f} | {h['wR']:.3f} "
              f"| {h['tpp_n']:.3e} | {h['tpp_g']:.3e} | {h['tpp']:.3e} | {h['tpp_rel']:.4f} | {h['ratio']:.2f} | {abs(h['hc']):.1e} | {h9['tpp']:.4f} |")


def table_edges(path):
    import csv
    rows = list(csv.DictReader(open(path)))
    mid = lambda r: (float(r["p_lo"]) + float(r["p_hi"])) / 2
    bs = sorted({float(r["B"]) for r in rows})
    p0 = next(mid(r) for r in rows if float(r["B"]) == 0 and r["dx"] == "dx_c" and r["lower"] == "D")
    print("first edge that leaves D: bracket midpoints, relative widths, and the hyperbola sqrt(p0^2 + B^2) of the boost family\n")
    print("| B | pair | p* dx_c | width dx_c | p* dx_f | width dx_f | (p*_f - p*_c)/p*_c | hyperbola | p*_c / hyperbola |\n|---|---|---|---|---|---|---|---|---|")
    for b in bs:
        for lo, up in sorted({(r["lower"], r["upper"]) for r in rows if float(r["B"]) == b and r["lower"] == "D"}):
            e = {r["dx"]: r for r in rows if float(r["B"]) == b and (r["lower"], r["upper"]) == (lo, up)}
            if len(e) < 2:
                continue
            c, f = e["dx_c"], e["dx_f"]
            hy = (p0 * p0 + b * b) ** 0.5
            print(f"| {b:g} | {lo}|{up} | {mid(c):.6f} | {float(c['rel_width']):.2e} | {mid(f):.6f} | {float(f['rel_width']):.2e} "
                  f"| {100 * (mid(f) / mid(c) - 1):+.4f}% | {hy:.4f} | {mid(c) / hy:.3f} |")
    print("\nlast H|F edge above p = 1.5 (an F1 band: the step falls below the floor, no snapshot at 0.99)\n")
    print("| B | p* dx_c | width dx_c | p* dx_f | width dx_f | shift of the midpoint |\n|---|---|---|---|---|---|")
    for b in bs:
        e = {}
        for r in rows:
            if float(r["B"]) == b and r["lower"] == "H" and r["upper"] == "F" and mid(r) > 1.5:
                e[r["dx"]] = r
        if len(e) == 2:
            c, f = e["dx_c"], e["dx_f"]
            print(f"| {b:g} | {mid(c):.5f} | {float(c['rel_width']):.2e} | {mid(f):.5f} | {float(f['rel_width']):.2e} | {100 * (mid(f) / mid(c) - 1):+.2f}% |")
    kinds = {}
    for r in rows:
        k = r["lower"] + "|" + r["upper"]
        t = kinds.setdefault(k, [0, 0])
        t[0] += 1
        t[1] += int(r["agrees"])
    print("\nboundaries by class pair (both dx), and how many agree by the rule of section 5\n")
    print("| pair | listed | agree |\n|---|---|---|")
    for k, (n, a) in sorted(kinds.items()):
        print(f"| {k} | {n} | {a} |")
    print(f"| all | {sum(v[0] for v in kinds.values())} | {sum(v[1] for v in kinds.values())} |")


def table_cflspread(d, cd):
    import omap_map
    print("each point at CFL 0.15 and 0.45 against CFL 0.3: spread of the stored end time t and peak max m, by class at CFL 0.3")
    print("(peak is compared only where both runs have peak < 1; a status 1 run can overshoot 1 in its last step)\n")
    print("| dx | class | comparisons | status equal | max abs d(t) | max abs d(peak) | peak >= 1 in either | stopped at t = 0 (no step) | T_++ signs equal |\n|---|---|---|---|---|---|---|---|---|")
    moved = []
    for dx in ("2e-4", "1e-4"):
        base = omap_map.load_dx(d, dx)
        groups = {}
        for c in ("0.15", "0.45"):
            for f in sorted(glob.glob(os.path.join(cd, f"B*_dx{dx}_cfl{c}.jsonl"))):
                cfg, runs = load(f)
                for p, r in runs.items():
                    r0 = base[cfg["B"]]["runs"][p]
                    g = groups.setdefault(omap_map.lab(base[cfg["B"]]["cls"][p]), [0, 0, 0.0, 0.0, 0, 0, 0])
                    g[0] += 1
                    g[1] += r["status"] == r0["status"]
                    if r["status"] != r0["status"]:
                        moved.append((cfg["B"], dx, p, c, r0["status"], r["status"]))
                    g[2] = max(g[2], abs(r["t"] - r0["t"]))
                    g[5] += r0["nsteps"] == 0
                    g[6] += omap.classify(r, cfg["cfg"]["t_end"])["signs"] == base[cfg["B"]]["cls"][p]["signs"]
                    if max(r["peak"], r0["peak"]) < 1.0:
                        g[3] = max(g[3], abs(r["peak"] - r0["peak"]))
                    else:
                        g[4] += 1
        for k in sorted(groups):
            n, s, dt, dp, ov, z, sg = groups[k]
            print(f"| {dx} | {k} | {n} | {s} of {n} | {dt:.3e} | {dp:.3e} | {ov} | {z} | {sg} of {n} |")
    print("\nruns whose end status differs from CFL 0.3\n")
    print("| B | dx | p | CFL | status at 0.3 | status at CFL |\n|---|---|---|---|---|---|")
    for B, dx, p, c, s0, s1 in moved:
        print(f"| {B:g} | {dx} | {p!r} | {c} | {s0} | {s1} |")


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == "cflspread":
        table_cflspread(sys.argv[2], sys.argv[3])
        return
    if len(sys.argv) >= 2 and sys.argv[1] == "edges":
        table_edges(sys.argv[2])
        return
    if len(sys.argv) >= 2 and sys.argv[1] == "signs":
        table_signs(sys.argv[2])
        return
    if len(sys.argv) >= 2 and sys.argv[1] == "hccond":
        o = dict(a[2:].split("=", 1) for a in sys.argv[2:] if a.startswith("--") and "=" in a)
        table_hccond([a for a in sys.argv[2:] if not a.startswith("--")], o.get("mutate"), float(o.get("dx", 2e-3)))
        return
    if len(sys.argv) < 2 or sys.argv[1] not in ("dev", "runs", "devmd", "flat"):
        print(__doc__)
        sys.exit(2)
    o = dict(a[2:].split("=", 1) for a in sys.argv[3:] if a.startswith("--") and "=" in a)
    if sys.argv[1] == "flat":
        flat_coefficient()
    elif sys.argv[1] == "devmd":
        table_devmd(sys.argv[2], o.get("dx", "2e-3"))
    elif sys.argv[1] == "dev":
        table_dev(sys.argv[2], o.get("dx", "2e-3"))
    else:
        table_runs([a for a in sys.argv[2:] if not a.startswith("--")])


if __name__ == "__main__":
    main()
