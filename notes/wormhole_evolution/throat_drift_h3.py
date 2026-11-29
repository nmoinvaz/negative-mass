#!/usr/bin/env python3
"""#255's throat_drift.py at a fourth h at D = 5, h = 0.000884 (hk = 3), for #393.

    python3 throat_drift_h3.py bisect_stall --D=5 --B=0.01 --hk=3 --delta=1e-12 --out=DIR --raw273=I273-win --raw392=I392-win
    python3 throat_drift_h3.py brackets --raw273=... --raw392=...      print the three brackets and the h (no run)

threshold.CRIT['H'] holds three h per D, so this appends h(hk=2)/2 at D = 5. The bracket of the bisection is p*(hk=2) -/+ 4 |p*(hk=1)
- p*(hk=2)| from the stored bisections of #273 (B = 0.01, 0.014) and #392 (B = 0), as #300 did at k = 3. Collapse is at A < A*.
B = 0 also takes throat_drift_b0's bracket rule for hk <= 2. Nothing else of #255's code changes.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import threshold                                          # noqa: E402
import throat_drift as td                                 # noqa: E402
sys.argv = sys_argv
H5 = tuple(threshold.CRIT["H"][3])
if len(H5) == 3:
    threshold.CRIT["H"][3] = H5 + (H5[2] / 2.0,)
RAW = {}


def stored_ps(B, hk):
    root = RAW["392"] if B == 0.0 else RAW["273"]
    h = threshold.CRIT["H"][3][hk]
    p = os.path.join(root, "runs", f"D5_B{B:g}_hk{hk}", "bisect", f"D5_B{B:g}_h{h:g}", "summary.json")
    return json.load(open(p))["pstar"]


def bracket_h3(D, B, hk):
    if D == 5 and hk == 3:
        p1, p2 = stored_ps(B, 1), stored_ps(B, 2)
        w = 4.0 * abs(p1 - p2)
        return p2 - w, p2 + w
    if B == 0.0:
        return 0.0, 2e-3
    return BR(D, B, hk)


BR = td.bracket_of


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[2:])
    RAW["273"], RAW["392"] = o.pop("raw273"), o.pop("raw392")
    sys.argv = [a for a in sys.argv if not a.startswith("--raw273=") and not a.startswith("--raw392=")]
    td.bracket_of = bracket_h3
    if sys.argv[1] == "brackets":
        for B in (0.0, 0.01, 0.014):
            lo, hi = bracket_h3(5, B, 3)
            print(f"B {B:g}: h {threshold.CRIT['H'][3][3]:.9g}, p*(hk=1) {stored_ps(B, 1):.9e}, p*(hk=2) {stored_ps(B, 2):.9e}, bracket ({lo:.9e}, {hi:.9e})")
        return
    td.main()


if __name__ == "__main__":
    main()
