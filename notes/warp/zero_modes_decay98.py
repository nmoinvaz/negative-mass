#!/usr/bin/env python3
"""The large-v decay of the Witten operator's s_min (#98), fitted only to θ-converged values.

    python3 zero_modes_decay98.py planted [--mutate=p06|nospread]
    python3 zero_modes_decay98.py fit --raw=RAWROOT

Data (fit): s_min of σR = 2 and 4, m = 1/2, -v at fixed speeds on a ladder of θ intervals, from RAW/I536-win/points, RAW/I537-win/points
(when present) and RAW/I526-mac-review/ladder526.json (10 v_c). A speed is used only when #536's declared reading calls it converged: the
last step |s(finest) - s(previous)| is at most 1 % of s and smaller than the step before. The value is the finest rung; its spread is the
last step (a spread over discretizations, not an enclosure). Only v >= 10 v_c enters (s_min tends to 1 at v = 0, so no power law holds
there).

Forms: A  s = c t^(-p)           (t = v / v_c; two parameters)
       B  s = c t^(-p) + d       (three; only with four or more points)
Windows: every run of three or more consecutive converged speeds. Each fit is weighted by the spreads, floored at 1e-6 of s.
Reported: p and, where s would reach 1e-3, t* = the speed at which the fitted form equals 1e-3 (form B: none when d >= 1e-3). The range of
p and t* is the spread over windows and forms; nothing is claimed beyond the largest converged speed but the arithmetic of t*.

planted (declared before any real fit, 2026-12-03): the same code on synthetic s = 0.70 t^(-1/2) at t = 10, 20, 40, 70, 100 with the real
spreads' sizes (2.8e-6, 3e-6, 5.4e-5, 6.6e-4, 3e-3) added as deterministic alternating errors.
  v1 (commit f3e78f6) required every window and form to return p within 0.02 of 0.5 and form A's c within 2 % of 0.70. It FAILED
  on the clean plant (`zero_modes_decay98_planted_v1_output.txt`): form B on 20..100 gives p 0.476 and form A on 40..100 c 0.726, windows
  that rest on the 1 to 4 % spreads at 70 and 100. The fixed bar did not match #98's acceptance ("within the stated error bar").
  v2 (declared after v1's failure, before any real fit): each fit states 1-sigma errors of c and p from its spread-weighted covariance
  (absolute sigma); pass when every fit's p is within 2 sigma_p of 0.5 and form A's c within 2 sigma_c of 0.70. The real fit reports
  each p with its sigma_p, and the range of p and t* over fits.
Mutations: `p06` plants p = 0.6 and must fail the p check; `nospread` drops the weights (all spreads equal), reported, not required to
fail.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

TARGET = 1e-3


def form_a(t, c, p):
    return c * t ** (-p)


def form_b(t, c, p, d):
    return c * t ** (-p) + d


def fits(t, s, e):
    """Every window of >= 3 consecutive points, forms A and B (B with >= 4 points): list of dicts."""
    out = []
    n = len(t)
    sig = np.maximum(e, 1e-6 * s)
    for i in range(n):
        for j in range(i + 3, n + 1):
            tw, sw, ew = t[i:j], s[i:j], sig[i:j]
            pa, ca = curve_fit(form_a, tw, sw, p0=(0.7, 0.5), sigma=ew, absolute_sigma=True, maxfev=20000)
            ta = (pa[0] / TARGET) ** (1 / pa[1])
            out.append(dict(win=(tw[0], tw[-1]), form="A", c=pa[0], p=pa[1], d=0.0, tstar=ta,
                            sc=float(np.sqrt(ca[0, 0])), sp=float(np.sqrt(ca[1, 1])),
                            rms=float(np.sqrt(np.mean(((form_a(tw, *pa) - sw) / ew) ** 2)))))
            if j - i >= 4:
                pb, cb = curve_fit(form_b, tw, sw, p0=(pa[0], pa[1], 0.0), sigma=ew, absolute_sigma=True, maxfev=20000)
                tb = ((pb[0] / (TARGET - pb[2])) ** (1 / pb[1])) if pb[2] < TARGET and pb[1] > 0 else float("inf")
                out.append(dict(win=(tw[0], tw[-1]), form="B", c=pb[0], p=pb[1], d=pb[2], tstar=tb,
                                sc=float(np.sqrt(cb[0, 0])), sp=float(np.sqrt(cb[1, 1])),
                                rms=float(np.sqrt(np.mean(((form_b(tw, *pb) - sw) / ew) ** 2)))))
    return out


def show(rows):
    for r in rows:
        print(f"  window {r['win'][0]:g}..{r['win'][1]:g}  form {r['form']}: c {r['c']:.5f} ({r['sc']:.1e})  p {r['p']:.4f} ({r['sp']:.1e})  d {r['d']:+.2e}  "
              f"t* {r['tstar']:.3g}  rms/spread {r['rms']:.2f}")


def cmd_planted(mut):
    t = np.array([10.0, 20.0, 40.0, 70.0, 100.0])
    e = np.array([2.8e-6, 3e-6, 5.4e-5, 6.6e-4, 3e-3])
    p_true = 0.6 if mut == "p06" else 0.5
    s = 0.70 * t ** (-p_true) + e * np.array([1, -1, 1, -1, 1])
    if mut == "nospread":
        e = np.full_like(e, 1e-3)
    rows = fits(t, s, e)
    show(rows)
    okp = all(abs(r["p"] - 0.5) <= 2 * r["sp"] for r in rows)
    okc = all(abs(r["c"] - 0.70) <= 2 * r["sc"] for r in rows if r["form"] == "A")
    print(f"PL-p {'PASS' if okp else 'FAIL'}: every fit's p within 2 sigma_p of 0.5")
    print(f"PL-c {'PASS' if okc else 'FAIL'}: form A's c within 2 sigma_c of 0.70")
    print(f"planted: {'PASS' if okp and okc else 'FAIL'}" + (f" (mutation {mut})" if mut else ""))
    return 0 if okp and okc else 1


def ladder(raw):
    """{(sigma, t): {nth: s}} from the point files and the Mac ladder."""
    L = {}
    for f in glob.glob(os.path.join(raw, "I53[67]-win", "points", "p_*.json")):
        r = json.load(open(f))
        if r.get("mutation") or r["m"] != 0.5 or r["sign"] != -1:
            continue
        for t, s_, _ in r["rows"]:
            L.setdefault((r["sigma"], round(t, 9)), {})[r["nth"]] = s_
    J = os.path.join(raw, "I526-mac-review", "ladder526.json")
    for r in json.load(open(J)):
        if r["h"] == 0.1:
            L.setdefault((2.0, round(r["t"], 9)), {})[r["nth"]] = r["s"]
    return L


def cmd_fit(raw):
    L = ladder(raw)
    ok = True
    for sR in (2.0, 4.0):
        pts = []
        for (sg, t), rung in sorted(L.items()):
            if sg != sR or t < 10.0 or len(rung) < 3:
                continue
            ks = sorted(rung)
            last, prev = abs(rung[ks[-1]] - rung[ks[-2]]), abs(rung[ks[-2]] - rung[ks[-3]])
            conv = last <= 0.01 * rung[ks[-1]] and last < prev
            print(f"sigma {sR:g} v/vc {t:g}: rungs {ks}, finest {rung[ks[-1]]:.6f}, last step {last:.2e}: {'used' if conv else 'not converged, not used'}")
            if conv:
                pts.append((t, rung[ks[-1]], last))
        if len(pts) < 3:
            print(f"sigma {sR:g}: {len(pts)} converged speeds at v >= 10 v_c, no fit")
            continue
        t, s, e = (np.array(x) for x in zip(*pts))
        print(f"sigma {sR:g}: s sqrt(t) = " + ", ".join(f"{a * np.sqrt(b):.4f} (t {b:g})" for a, b in zip(s, t)))
        rows = fits(t, s, e)
        show(rows)
        ps = [r["p"] for r in rows]
        print("  p with sigma_p: " + ", ".join(f"{r['p']:.4f} +- {r['sp']:.4f} ({r['form']} {r['win'][0]:g}..{r['win'][1]:g})" for r in rows))
        ts = [r["tstar"] for r in rows]
        print(f"RESULT sigma {sR:g}: p in [{min(ps):.4f}, {max(ps):.4f}] over {len(rows)} fits; t* in [{min(ts):.3g}, {max(ts):.3g}] "
              f"(v/v_c where the fit reaches 1e-3; the data end at {t[-1]:g})")
    return 0 if ok else 1


def main():
    cmd = sys.argv[1]
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    if cmd == "planted":
        return cmd_planted(o.get("mutate"))
    if cmd == "fit":
        return cmd_fit(o["raw"])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
