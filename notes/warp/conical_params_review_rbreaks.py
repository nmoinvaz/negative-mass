#!/usr/bin/env python3
"""#416: how many pairs of the 980 each planted break of R moves, from the full-grid tables of conical_params_review.py.

Usage: conical_params_review_rbreaks.py LOGDIR REFCSV MUTATION...
LOGDIR holds eta_review.csv (my unbroken table) and eta_review_<MUTATION>.csv (the table with that break, written by
`conical_params_review.py --mutate=<MUTATION> --only=table --table-only --grid=full`). For each break the output gives the
number of pairs whose eta_R differs from my unbroken table, the largest difference, and the number of pairs that differ from
REFCSV's eta_R (the 27 of the unbroken comparison plus those moved). Exit 1 if a table is missing or its grid differs.
Standard library only."""
import csv
import os
import sys


def read(path):
    with open(path) as fh:
        return {(r["F_inf"], r["C"]): (int(r["eta_R"]) if r["eta_R"] not in ("", "None") else None) for r in csv.DictReader(fh)}


def main():
    logdir, refcsv, muts = sys.argv[1], sys.argv[2], sys.argv[3:]
    ref, nom = read(refcsv), read(os.path.join(logdir, "eta_review.csv"))
    print(f"unbroken: {sum(nom[k] != ref[k] for k in nom)} of {len(nom)} pairs differ from the reference")
    print(f"{'break':12} {'pairs moved':>11} {'max |d eta|':>11} {'differ from ref':>15}")
    bad = False
    for m in muts:
        path = os.path.join(logdir, f"eta_review_{m}.csv")
        if not os.path.exists(path):
            print(f"{m:12} missing")
            bad = True
            continue
        t = read(path)
        if set(t) != set(nom):
            print(f"{m:12} grid differs")
            bad = True
            continue
        moved = [k for k in nom if t[k] != nom[k]]
        mx = max((abs((t[k] or 0) - nom[k]) for k in moved), default=0)
        print(f"{m:12} {len(moved):>11} {mx:>11} {sum(t[k] != ref[k] for k in ref):>15}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
