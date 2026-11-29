#!/usr/bin/env python3
"""#470: #396's test, unchanged, on the series read to d = 1e-13 at the finer edges of I470-win (coordinator's reading).

    python3 settled_mass_prompt_gap470.py [--raw=<negative-mass-raw>] [--noplanted] [--mutate=NAME]

Builds a series root in a fresh temporary folder: #396's series (I396-mac/series), then I470-win's three series in place of
#396's of the same grid (X30_B0.175_h0.005, X30_B0.2_h0.005, X30_B0.155_h0.01). It sets PROMPT_GAP_EXTRA=I470-win, so the edges
are I470-win's fine brackets (1e-14), and calls settled_mass_prompt_gap.py's analyze_cmd on that root unchanged: the coverage G3,
the verdict S1 / LIMIT / POWER / LOG per series and the h comparison G5, with #396's bars (I470-win README, declared before the runs).
The other series (h = 0.01 at B = 0.175, 0.2; X = 60; B = 0.155 at h = 0.005) are #396's, read again at the same edges as #396.
Mutations are #396's (passed through). Exit code: analyze_cmd's.
"""
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ["PROMPT_GAP_EXTRA"] = "I470-win"
NEW = ("X30_B0.175_h0.005", "X30_B0.2_h0.005", "X30_B0.155_h0.01")


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import settled_mass_prompt_gap as g
    sys.argv = argv
    g.MUT = o.get("mutate")
    g.pl.MUT = g.F.MUT = g.MUT
    root = tempfile.mkdtemp(prefix="gap470_")
    os.makedirs(os.path.join(root, "series"))
    for f in sorted(os.listdir(os.path.join(raw, "I396-mac", "series"))):
        shutil.copy(os.path.join(raw, "I396-mac", "series", f), os.path.join(root, "series", f))
    for n in NEW:
        shutil.copy(os.path.join(raw, "I470-win", "series", n + ".jsonl"), os.path.join(root, "series", n + ".jsonl"))
    print(f"settled_mass_prompt_gap470.py: root {root} (#396's series, I470-win's {', '.join(NEW)}), EXTRA {g.EXTRA}, mutation {g.MUT}", flush=True)
    for B, h in ((0.175, 0.005), (0.2, 0.005), (0.155, 0.01), (0.175, 0.01), (0.2, 0.01)):
        e = g.edge_of(B, h, 30.0)
        print(f"  edge B {B:g} h {h:g}: {e[0]!r}, width {e[1]:.3e} ({e[2]})", flush=True)
    sys.exit(g.analyze_cmd(root, "noplanted" not in o, None))


if __name__ == "__main__":
    main()
