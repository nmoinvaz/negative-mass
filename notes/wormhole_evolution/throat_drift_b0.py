#!/usr/bin/env python3
"""#255's throat_drift.py at B = 0 (#392): the static throat's own drift, the baseline for #273's small-B speeds.

    python3 throat_drift_b0.py bisect_stall --D=5 --hk=1 --delta=1e-12 --out=DIR      #255's bisection and pair, unchanged, at B = 0

At B = 0 family G's threshold A* is at the static wormhole (A* scales as B², #255), so #255's bracket (0.3, 3) x (B/0.1)² p*_h is
empty. On the grid the threshold at B = 0 is not at A = 0: truncation moves it (the pilot at h = 0.00707 still collapses at A = 1.6e-5,
as family S's p*_h is truncation-sized). Here bracket_of returns (0, 2e-3) at B = 0; collapse is at A < A*. Nothing else changes.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import throat_drift as td                                 # noqa: E402
sys.argv = sys_argv
_bracket = td.bracket_of


def bracket_b0(D, B, hk):
    return (0.0, 2e-3) if B == 0.0 else _bracket(D, B, hk)


if __name__ == "__main__":
    td.bracket_of = bracket_b0
    if "--B=0" not in sys.argv:
        sys.argv.insert(2, "--B=0")
    td.main()
