#!/usr/bin/env python3
"""Per-triple Delta table behind R2 (post hoc: the rule and its estimator are not changed by this table).

    python3 admix_delta_triples.py ANALYZE.json [...]      (json from admix_analyze.py --json=)

Each run's Delta is the mean of the estimates from extrema triples 2 and 3 (CLD rule). The table lists both triples
per run and their means over runs, so a bias of one triple shows.
"""
import json
import sys

REF = 3.445452402227821


def main():
    print("| B | dx | side | delta | Delta (mean of triples 2, 3) | triple 2 | triple 3 | extrema |")
    print("|---|---|---|---|---|---|---|---|")
    for path in sys.argv[1:]:
        for r in json.load(open(path)):
            runs = r["Delta_runs"]
            for side, d, D, t2, t3, ne in runs:
                print(f"| {r['B']:g} | {r['dx']:g} | {side} | {d:.3e} | {D:.4f} | {t2:.4f} | {t3:.4f} | {ne} |")
            if runs:
                m2 = sum(x[3] for x in runs) / len(runs)
                m3 = sum(x[4] for x in runs) / len(runs)
                print(f"| {r['B']:g} | {r['dx']:g} | mean | | {r['Delta']:.4f} | {m2:.4f} | {m3:.4f} | CLD reference {REF:.4f} |")


if __name__ == "__main__":
    main()
