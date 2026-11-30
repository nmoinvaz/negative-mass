#!/usr/bin/env python3
"""#498: G's ET edge offset e(h) = edge/p*_h - 1 at five h, B = 0.175 and 0.2 (coordinator's reading).

    python3 settled_mass_prompt_edge_h5.py [--raw=<negative-mass-raw>] [--planted] [--mutate=drop_h]

e at h = 0.02, 0.0125: I498-win/edge/B<B>_h<h>.json (the laptop, #498); 0.0025: I397-dh610/edge (#397); 0.005, 0.01: #382's bisections
(I382-mac/bisect/B<B>_h<h>_dn_et.json, midpoint of lo and hi over ps), as #397's E3 read them. Criteria in I498-win/README.md, declared
before the runs: MONO (e monotone in h over the five h), FIT (e = e0 + c h^p by least squares, rms residual <= 1e-6; p and e0 reported with
the four-finest-h fit as their spread), PL (a planted e(h) with 1e-8 noise recovers p to 0.02; run with --planted before the reading).
Mutation drop_h (h = 0.02 dropped) changes p. Exit 1 when a check fails.
"""
import json
import math
import os
import sys

import numpy as np

HS = (0.02, 0.0125, 0.01, 0.005, 0.0025)


def fit(h, e):
    """e = e0 + c h^p: p by a golden-section search of the rms over p in [0.2, 4], e0 and c by linear least squares at each p."""
    h, e = np.asarray(h, float), np.asarray(e, float)

    def lin(p):
        A = np.vstack([np.ones_like(h), h ** p]).T
        co, *_ = np.linalg.lstsq(A, e, rcond=None)
        return co, float(np.sqrt(np.mean((A @ co - e) ** 2)))
    ps = np.linspace(0.2, 4.0, 381)
    rm = [lin(p)[1] for p in ps]
    i = int(np.argmin(rm))
    a, b = ps[max(i - 1, 0)], ps[min(i + 1, len(ps) - 1)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(80):
        c1, c2 = b - g * (b - a), a + g * (b - a)
        if lin(c1)[1] < lin(c2)[1]:
            b = c2
        else:
            a = c1
    p = 0.5 * (a + b)
    co, r = lin(p)
    return dict(p=float(p), e0=float(co[0]), c=float(co[1]), rms=r)


def e_of(raw, B, h):
    if h in (0.02, 0.0125):
        j = json.load(open(os.path.join(raw, "I498-win", "edge", f"B{B:g}_h{h:g}.json")))
        return j["e"], j["w_rel"], j["status"], "I498-win"
    if h == 0.0025:
        j = json.load(open(os.path.join(raw, "I397-dh610", "edge", f"B{B:g}_h{h:g}.json")))
        return j["e"], j["w_rel"], j["status"], "I397-dh610"
    j = json.load(open(os.path.join(raw, "I382-mac", "bisect", f"B{B:g}_h{h:g}_dn_et.json")))
    return 0.5 * (j["lo"] + j["hi"]) / j["ps"] - 1.0, abs(j["hi"] - j["lo"]) / j["ps"], "ok", "I382-mac"


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    print(f"settled_mass_prompt_edge_h5.py: raw {raw}, mutation {mut}")
    bad = []
    rng = np.random.default_rng(498)
    for (e0, c, p) in ((-0.0058, 0.06, 1.5), (-0.0097, 0.2, 2.0)):
        e = [e0 + c * h ** p + 1e-8 * rng.standard_normal() for h in HS]
        f = fit(HS, e)
        ok = abs(f["p"] - p) <= 0.02
        print(f"[{'pass' if ok else 'FAIL'}] PL: planted e0 {e0}, c {c}, p {p}, noise 1e-8: fit p {f['p']:.4f}, e0 {f['e0']:.6e}, rms {f['rms']:.1e}")
        bad += [] if ok else ["PL"]
    if "planted" in o:
        print(f"\nfailed {bad}; planted only")
        sys.exit(1 if bad else 0)
    for B in (0.175, 0.2):
        rows = [(h,) + e_of(raw, B, h) for h in HS]
        print(f"\n  B = {B:g}: " + "; ".join(f"h {h:g}: e {e:+.6e} (w {w:.1e}, {st}, {src})" for h, e, w, st, src in rows))
        hs = [r[0] for r in rows if not (mut == "drop_h" and r[0] == 0.02)]
        es = [r[1] for r in rows if not (mut == "drop_h" and r[0] == 0.02)]
        d = np.diff(es)
        mono = bool(np.all(d < 0) or np.all(d > 0))
        print(f"[{'pass' if mono else 'FAIL'}] MONO B = {B:g}: differences along decreasing h " + ", ".join(f"{x:+.3e}" for x in d))
        bad += [] if mono else [f"MONO {B:g}"]
        f = fit(hs, es)
        f4 = fit(hs[1:], es[1:])
        ok = f["rms"] <= 1e-6
        print(f"[{'pass' if ok else 'FAIL'}] FIT B = {B:g}: e = e0 + c h^p over {len(hs)} h: p {f['p']:.3f}, e0 {f['e0']:+.6e}, c {f['c']:+.3e}, rms {f['rms']:.2e} (bar 1e-6); "
              f"four finest: p {f4['p']:.3f}, e0 {f4['e0']:+.6e}, rms {f4['rms']:.2e}")
        bad += [] if ok else [f"FIT {B:g}"]
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
