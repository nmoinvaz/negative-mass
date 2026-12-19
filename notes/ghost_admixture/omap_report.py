#!/usr/bin/env python3
"""Tables from stored omap runs (#46).

    python3 omap_report.py dev  DIR [--dx=2e-3]     per B: class at every evolved p, boundaries, F reasons, initial W_G/W_N
    python3 omap_report.py runs PATH.jsonl [...]    one line per stored run (class, status, peak, T_++ and T_-- at each threshold)
    python3 omap_report.py devmd DIR [--dx=2e-3]    markdown table of the dev scan: first D|non-D boundary per B, class counts
    python3 omap_report.py flat                     c in W_G/W_N(t=0, flat) = c (B/p)^2 for the two Gaussians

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


def main():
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
