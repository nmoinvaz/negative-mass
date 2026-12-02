#!/usr/bin/env python
"""#520 (README part 4): compact_polar_branch520.py, frozen and imported unchanged, with the projected ray D (compact_polar_branch520_ray2) and two changes of the inputs:
  - env BRANCH520_HISTORY=runs/real_track.json: the history of `track --anchor=A` (the four accepted roots at alpha_0 >= A) comes from that track instead of #517's;
  - the box commands run compact_polar_branch520_winding_proj.py with the cache directory $R520/cache_ray2 (the noisy caches of the frozen ray D stay in $R520/cache), and the CB box
    of alpha_0 = 1.0118 has its left edge at 1e-4 instead of 1e-6 (the ray length 40 / rate is 3e4 at Re s = 1e-6 on the branch point's height: not affordable);
  - every box command runs under `timeout 14400` (rc 124: the box is given up, not done).
Same subcommands and arguments as compact_polar_branch520.py."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar_branch520 as B                  # noqa: E402
import compact_polar_branch520_ray2 as R2            # noqa: E402

B.RayProblem = R2.RayProblem2
B.WIN = "$PY -u $NR/compact_polar_branch520_winding_proj.py"
_box_cmd = B.box_cmd
BOX_TIMEOUT = "timeout 14400 "
BOX_X0_FIX = {a: ("1.000000e-06", "1.000000e-04") for a in ("1.0118", "1.0125", "1.0122", "1.0119")}   # alpha_0: (old left edge, new left edge) of the CB box
# 1.0125, 1.0122, 1.0119 (README part 5): applied only where the generated left edge is 1e-6, i.e. the star has Re s <= 0


def box_cmd(spec, x0, x1, y0, y1, px, py, extra=""):
    cmd = _box_cmd(spec, x0, x1, y0, y1, px, py, extra + BOX_TIMEOUT).replace("--cachedir=$R520/cache", "--cachedir=$R520/cache_ray2")
    old_new = BOX_X0_FIX.get(spec.lstrip("a")) if x1 < 0.05 else None
    if old_new and f" 2 {old_new[0]} " in cmd:
        cmd = cmd.replace(f" 2 {old_new[0]} ", f" 2 {old_new[1]} ", 1)
    return cmd


B.box_cmd = box_cmd

HIST = os.environ.get("BRANCH520_HISTORY")
if HIST:
    def hist_from(anchor, k=4):
        acc = {round(s["alpha"], 4): complex(*s["s"]) for s in json.load(open(HIST))["stars"] if s.get("ok")}
        near = sorted(x for x in acc if x >= anchor - 1e-9)[:k]
        assert abs(near[0] - anchor) < 1e-9 and len(near) == k, near
        return [(x, acc[x]) for x in reversed(near)]
    B.hist517 = hist_from

if __name__ == "__main__":
    sys.exit(B.main())
