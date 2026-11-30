#!/usr/bin/env python3
"""#481 review: #396's test on the X = 60, h = 0.005 series recomputed in plain Python from the stored rows (coordinator's independent check).

    python3 settled_mass_prompt_x60h005_ind.py [--raw=<negative-mass-raw>] [--mutate=floor_off]

No numpy and none of #396's or #481's code. Inclusion (I481-dh610 README): label RC or LTd, end = dead, d >= max(2 widths, 1e-13), d <= 1e-2,
>= 5 columns. S1 and M_gap over d <= 1e3 d_lo; kappa6, rrel6 from M = c + kappa ln d over d <= 1e6 d_lo. Checks as declared in
I481-mac-review/README.md: IND (equal to the output of record's rows as printed), LOGV (S1 > 0.05, kappa6 < 0, rrel6 <= 0.03). Exit 1 on a failure.
"""
import json
import math
import os
import sys

REC = {0.175: dict(n=52, d_lo="1.00e-13", S1="0.055", M_gap="0.6006", kappa6="-0.0055", rrel6="0.0020"),   # settled_mass_prompt_x60h005_output.txt
       0.2: dict(n=54, d_lo="1.00e-13", S1="0.081", M_gap="0.6723", kappa6="-0.0087", rrel6="0.0014")}


def line_fit(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    k = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx
    return k, my - k * mx


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    floor = 0.0 if mut == "floor_off" else 1e-13
    print(f"settled_mass_prompt_x60h005_ind.py: raw {raw}, mutation {mut}")
    bad = []
    for B in (0.175, 0.2):
        rows = [json.loads(x) for x in open(os.path.join(raw, "I481-dh610", "series", f"X60_B{B:g}_h0.005.jsonl")) if x.strip()]
        inc = [r for r in rows if r.get("label") in ("RC", "LTd") and r.get("end") == "dead" and r.get("M_max") is not None
               and r["dist"] >= max(2.0 * r["width"], floor) and r["dist"] <= 1e-2 and r.get("ncol", 0) >= 5]
        inc.sort(key=lambda r: r["dist"])
        dlo = inc[0]["dist"]
        w3 = [r["M_max"] for r in inc if r["dist"] <= 1e3 * dlo]
        s6 = [r for r in inc if r["dist"] <= 1e6 * dlo]
        s1 = (max(w3) - min(w3)) / (sum(w3) / len(w3))
        gap = sum(w3) / len(w3)
        x, y = [math.log(r["dist"]) for r in s6], [r["M_max"] for r in s6]
        k, c = line_fit(x, y)
        rr = math.sqrt(sum((b - (c + k * a)) ** 2 for a, b in zip(x, y)) / len(x)) / (sum(y) / len(y))
        got = dict(n=len(inc), d_lo=f"{dlo:.2e}", S1=f"{s1:.3f}", M_gap=f"{gap:.4f}", kappa6=f"{k:.4f}", rrel6=f"{rr:.4f}")
        ok = got == REC[B]
        print(f"[{'pass' if ok else 'FAIL'}] IND B = {B:g}: {got} against the record {REC[B]}")
        bad += [] if ok else [f"IND B{B:g}"]
        okl = s1 > 0.05 and k < 0 and rr <= 0.03
        print(f"[{'pass' if okl else 'FAIL'}] LOGV B = {B:g}: S1 {s1:.4f} > 0.05, kappa6 {k:.5f} < 0, rrel6 {rr:.5f} <= 0.03 -> {'LOG' if okl else 'not LOG'} "
              f"({len(w3)} points in the last three decades, {len(s6)} in six; {len(rows) - len(inc)} rows not included)")
        bad += [] if okl else [f"LOGV B{B:g}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
