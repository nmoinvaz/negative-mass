#!/usr/bin/env python3
"""CPU wall time of the runs of record, from the "wall" field of each evaluation record (one process per run).

    python3 admix_cost.py RAW_DIR

Prints a table of the D = 4 families (d4/) and the planted check (planted/dx1e-4/), the sum, and the projection of
pilot/projection.txt beside it.
"""
import glob
import json
import os
import sys


def tally(files):
    out = []
    for f in sorted(files):
        n, w = 0, 0.0
        for line in open(f):
            r = json.loads(line)
            if r.get("kind") == "eval":
                n += 1
                w += r["wall"]
        out.append((os.path.basename(f), n, w / 3600.0))
    return out


def main():
    raw = sys.argv[1]
    print("| file | evaluations | CPU hours |")
    print("|---|---|---|")
    tot = {}
    for name, pat in (("D = 4 families", "d4/B*_dx*.jsonl"), ("planted, unmutated", "planted/dx1e-4/*.jsonl"),
                      ("planted, mutated", "planted/dx1e-4/*.jsonl")):
        files = [f for f in glob.glob(os.path.join(raw, pat))
                 if name == "D = 4 families" or f.endswith("_none.jsonl") == (name == "planted, unmutated")]
        rows = tally(files)
        for r in rows:
            print(f"| {r[0]} | {r[1]} | {r[2]:.3f} |")
        tot[name] = (sum(r[1] for r in rows), sum(r[2] for r in rows))
    print()
    print("| group | evaluations | CPU hours |")
    print("|---|---|---|")
    for k, (n, h) in tot.items():
        print(f"| {k} | {n} | {h:.2f} |")
    print(f"| total | {sum(v[0] for v in tot.values())} | {sum(v[1] for v in tot.values()):.2f} |")


if __name__ == "__main__":
    main()
