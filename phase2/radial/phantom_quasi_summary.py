#!/usr/bin/env python3
"""Summary of the continued branch of #112 from its rows (the numbers quoted in RESULTS.md section 7).

    python phantom_quasi_summary.py ../../../negative-mass-raw/I112-rpi5/run/rows_all.jsonl > phantom_quasi_summary_output.txt
    python phantom_quasi_summary.py ROWS --mutate=bump      # must exit 1
"""
import argparse
import json
import math
import sys


def load(path):
    return [r for r in (json.loads(l) for l in open(path)) if not r.get("stop")]


def slope(rows, key):
    return [(b[key] - a[key]) / (b["alpha_c"] - a["alpha_c"]) for a, b in zip(rows, rows[1:])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rows")
    ap.add_argument("--mutate", default=None, choices=[None, "bump", "flip"])
    a = ap.parse_args()
    rows = load(a.rows)
    if a.mutate == "bump":
        k = len(rows) // 2
        rows[k]["N"] += 0.5 * (rows[k + 1]["N"] - rows[k - 1]["N"]) * 4
    if a.mutate == "flip":
        rows[len(rows) // 3]["ln_wI"] -= 1e3
    fails = []

    print(f"{len(rows)} continued rows, alpha_c {rows[0]['alpha_c']:.6f} to {rows[-1]['alpha_c']:.6f}, "
          f"w {rows[0]['w']:.7f} to {rows[-1]['w']:.6f}")
    dN, dM, dw = slope(rows, "N"), slope(rows, "M"), slope(rows, "w")
    print(f"dN/dalpha_c from {min(dN):.1f} to {max(dN):.1f}; dM/dalpha_c from {min(dM):.1f} to {max(dM):.1f}; "
          f"dw/dalpha_c from {min(dw):.4f} to {max(dw):.4f}")
    if not (min(dN) > 0 and max(dM) < 0 and min(dw) > 0):
        fails.append("N, -M or w not monotone")
    res = [abs((b["M"] - a["M"]) + 0.5 * (a["w"] + b["w"]) * (b["N"] - a["N"])) / abs(b["M"] - a["M"])
           for a, b in zip(rows, rows[1:])]
    print(f"first law dM = -w dN on the continued rows (midpoint w): worst relative residual {max(res):.2e} "
          f"at alpha_c {rows[res.index(max(res))]['alpha_c']:.4f}")
    if max(res) > 1e-4:
        fails.append("first law")
    inc = all(b["ln_wI"] > a["ln_wI"] for a, b in zip(rows, rows[1:]))
    dec = all(b["two_I"] < a["two_I"] for a, b in zip(rows, rows[1:]))
    print(f"ln(-w_I) strictly increasing along the branch: {inc}; 2I(r_s) strictly decreasing: {dec}")
    if not (inc and dec):
        fails.append("ln(-w_I) or 2I not monotone")
    print(f"ln(-w_I) from {rows[0]['ln_wI']:.2f} to {rows[-1]['ln_wI']:.2f}; 2I(r_s) from {rows[0]['two_I']:.2f} to {rows[-1]['two_I']:.2f}; "
          f"minimum 2I {min(r['two_I'] for r in rows):.1f} (stop at 30 never reached)")

    print("\nGamow ratio 2I(r_s) / (2 pi |M| / sqrt(w^2 - 1)), the flat 1/r barrier by hand:")
    print(f"{'alpha_c':>9} {'w':>10} {'w-1':>10} {'2I(r_s)':>11} {'2pi|M|/sqrt(w^2-1)':>19} {'ratio':>7} {'(1-ratio)/sqrt(w-1)':>20}")
    for i in (0, 1, 2, 5, 10, 20, 40, 80, 160, 320, 480, 640, len(rows) - 1):
        r = rows[i]
        g = 2 * math.pi * abs(r["M"]) / math.sqrt(r["w"] ** 2 - 1)
        q = r["two_I"] / g
        print(f"{r['alpha_c']:9.4f} {r['w']:10.6f} {r['w'] - 1:10.2e} {r['two_I']:11.2f} {g:19.2f} {q:7.4f} {(1 - q) / math.sqrt(r['w'] - 1):20.3f}")
    first = rows[:10]
    qs = [(1 - r["two_I"] * math.sqrt(r["w"] ** 2 - 1) / (2 * math.pi * abs(r["M"]))) for r in first]
    xs = [math.sqrt(r["w"] - 1) for r in first]
    c = sum(x * q for x, q in zip(xs, qs)) / sum(x * x for x in xs)
    dev = max(abs(q - c * x) for x, q in zip(xs, qs))
    print(f"through the origin, 1 - ratio = c sqrt(w - 1) over the first 10 stars: c = {c:.3f}, largest residual {dev:.1e}")

    print("\nRe w at which ln(-w_I) first reaches:")
    for t in (-300000, -100000, -30000, -10000, -3000, -2000, -1500):
        r = next(r for r in rows if r["ln_wI"] >= t)
        print(f"  {t:>8}: w {r['w']:.5f} (alpha_c {r['alpha_c']:.4f})")
    print(f"\nR_c from {min(r['R_c'] for r in rows):.1f} to {max(r['R_c'] for r in rows):.1f}; r_t from {min(r['r_t'] for r in rows):.0f} to "
          f"{max(r['r_t'] for r in rows):.0f}; core bvp rms at most {max(r['max_rms'] for r in rows):.2e}; rss at most "
          f"{max(r['rss_mb'] for r in rows):.0f} MB; sum of t_solve {sum(r['t_solve'] for r in rows):.0f} s "
          f"(first star {rows[0]['t_solve']:.0f} s, last {rows[-1]['t_solve']:.1f} s)")
    print(f"|M| passes N between alpha_c {next(r['alpha_c'] for r in rows if -r['M'] > r['N']):.3f} (first row with |M| > N)")
    if fails:
        print("FAIL: " + "; ".join(fails))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
