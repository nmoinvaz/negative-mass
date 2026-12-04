#!/usr/bin/env python
"""#539 step 4: the moment fallback of the track, as a wrapper around #517's `attempt` (the track is not changed).

Imports #527's script (which imports #520's and #517's) unchanged.  The wrapper `with_fallback` runs the track's attempt with the scan and, if that
attempt fails the acceptance the track applies to a scanned star, runs the secant alone (scan off, #527's polish route) from the corrected moment of a
count-1 box (D exp(-q_X) of compact_polar_moment539.py, read from its run record `runs/real539y_none.json`).  An attempt fails when its status is not
converged, its bars fail, the scan stopped on the grid's edge, the secant moved the scan's estimate by more than #517's BAR_SCAN, or a qualifying scan
round has a fit ratio above BAR_FIT (#517's NP-scan and NP-fit).  Without the fallback such an attempt has no accepted root.

  real  [--mutate=]    F1: the real zero at alpha_0 = 1.01265, the secant alone from the corrected moment of locR-BA (no z0 enters the start)
  plant [--mutate=]    F2: a planted zero (#527's make_plant) with the scan started --miss away: the scan fails, the wrapper starts the secant from the planted
                       zero plus the corrected moment's error of locR-BA, the planted analog of the real start
  starts               the starts used (corrected, raw) and their distance to the polished root
  compare              F3: evaluations of the secant from the corrected start against the raw start (real, planted); mutation same

mutations  fb_off      the wrapper does not fall back (plant)
           start_raw   the fallback starts from the uncorrected moment of locR-BA
           start_other the fallback starts --other away from the correct start
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compact_polar_cross527 as X                    # noqa: E402  (the track and the planted zero, unchanged)

R, T, say = X.R, X.T, X.say
A0 = X.A0
Z0_REAL = complex(1.3568958792009093e-4, 0.3210888257195005)   # #527's polished root at 1.01265
BAR_ROOT = 1e-8                                       # F1: the root against the polished one
BAR_EVALS = 14                                        # F1, F2: D evaluations of the fallback secant
BOX = "locR-BA_a1.01265"
MUTATIONS = ("fb_off", "start_raw", "start_other")


def starts():
    """(corrected, raw) moment of the count-1 box BOX, from the record of compact_polar_moment539.py real --px --quad comp"""
    d = json.load(open(os.path.join(os.environ["R539"], "runs", "real539y_none.json")))
    b = [b for b in d["boxes"] if b["name"] == BOX]
    assert len(b) == 1 and abs(b[0]["wind"] - 1) < 1e-6, BOX
    return complex(*b[0]["MX"]), complex(*b[0]["M"])


def scan_ok(rec):
    """the acceptance #517 applies to a scanned star: bars, NP-scan, NP-fit"""
    sc = rec.get("scan")
    if rec["status"] != "converged" or not rec["bars"] or not sc or sc["edge"]:
        return False
    z = complex(*rec["s"])
    if abs(z - complex(*sc["estimate"])) > R.BAR_SCAN:
        return False
    fr = R.fit_ratios(rec)
    return bool(fr) and all(x <= R.BAR_FIT for _, x in fr)


def with_fallback(al, g_scan, plant, g_fb, limit, mutate=None, first=None):
    """-> (accepted record or None, the first attempt's record, the fallback's record or None).  first: the record of a finished first attempt (a mutation of the
    fallback does not change the attempt before it, and the scan costs 13 to 19 min)"""
    rec1 = first if first else R.attempt(2, al, g_scan, plant, None, limit, False, scan=True)[0]
    if scan_ok(rec1):
        return rec1, rec1, None
    say(f"  the scan-and-secant attempt fails its acceptance (status {rec1['status']}, bars {rec1['bars']}, edge {(rec1.get('scan') or {}).get('edge')}); "
        + ("fallback off" if mutate == "fb_off" else f"fallback: the secant alone from {g_fb.real:+.9e} {g_fb.imag:+.12e}i"))
    if mutate == "fb_off":
        return None, rec1, None
    rec2, _ = R.attempt(2, al, g_fb, plant, None, limit, False, scan=False)
    rec2["fallback"] = True
    return rec2, rec1, rec2


def report(name, ok, detail):
    say(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")
    return ok


def cmd_starts(a):
    gx, gr = starts()
    say(f"{BOX}: corrected moment {gx.real:+.10e} {gx.imag:+.13e}i, |start - polished root| {abs(gx - Z0_REAL):.2e}")
    say(f"{BOX}: raw moment       {gr.real:+.10e} {gr.imag:+.13e}i, |start - polished root| {abs(gr - Z0_REAL):.2e}")
    return 0


def cmd_real(a):
    gx, gr = starts()
    other = complex(*(float(x) for x in a.other.split(",")))
    g = {"start_raw": gr, "start_other": gx + other}.get(a.mutate, gx)
    say(f"F1: alpha_0 = {X.tag(A0)}, the secant alone from {g.real:+.10e} {g.imag:+.13e}i ({'corrected' if a.mutate is None else a.mutate}), "
        f"|start - polished root| {abs(g - Z0_REAL):.2e}")
    t = time.time()
    rec, _ = R.attempt(2, A0, g, None, None, a.limit, False, scan=False)
    z = complex(*rec["s"])
    say(f"s = {z.real:+.10e} {z.imag:+.13e}i  |D| {rec['absD']:.1e}  last {rec['last']:.1e}  evals {rec['nD']}  status {rec['status']}  ({time.time() - t:.0f} s)")
    out = [("F1a the root equals the polished root", rec["status"] == "converged" and rec["bars"] and abs(z - Z0_REAL) <= BAR_ROOT,
            f"|s - z0| {abs(z - Z0_REAL):.2e} (bar {BAR_ROOT:g}), status {rec['status']}, bars {rec['bars']}"),
           ("F1b the secant needs at most %d evaluations" % BAR_EVALS, rec["nD"] <= BAR_EVALS, f"{rec['nD']} evaluations"),
           ("F1c the star is the one labeled", bool(rec["ident"]["ok"]), f"dac {rec['ident']['dac']:.1e}, dw {rec['ident']['dw']:.1e}")]
    ok = [report(n, k, d) for n, k, d in out]
    say(f"{sum(ok)} of {len(ok)} fallback checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out:
        json.dump(dict(rec, start=[g.real, g.imag], start_miss=float(abs(g - Z0_REAL)), mutate=a.mutate, checks=[(n, bool(k), d) for (n, _, d), k in zip(out, ok)]), open(a.out, "w"), indent=1)
    return 0 if all(ok) else 1


def cmd_plant(a):
    sgn = 1 if a.case == "pos" else -1
    p = X.make_plant(sgn)
    gx, gr = starts()
    pz = p(A0)
    miss = complex(*(float(x) for x in a.miss.split(",")))
    other = complex(*(float(x) for x in a.other.split(",")))
    eps = {"start_raw": gr - Z0_REAL}.get(a.mutate, gx - Z0_REAL)           # the start's error of the corrected (raw) moment of BOX, carried to the planted zero
    g_fb = pz + eps + (other if a.mutate == "start_other" else 0)
    g_scan = pz + miss
    say(f"F2 planted {a.case}: p({X.tag(A0)}) = {pz.real:+.6e} {pz.imag:+.10e}i, scan start {miss.real:+.1e} {miss.imag:+.1e}i away, fallback start {abs(g_fb - pz):.2e} away"
        + (f" ({a.mutate})" if a.mutate else ""))
    t = time.time()
    first = json.load(open(a.first))["first"] if a.first else None
    if first:
        assert np.allclose(json.load(open(a.first))["scan_start"], [g_scan.real, g_scan.imag], rtol=0, atol=1e-15), "--first is the run of another scan start"
        say(f"the first attempt is the record of {os.path.basename(a.first)}, not repeated")
    acc, rec1, rec2 = with_fallback(A0, g_scan, p, g_fb, a.limit, a.mutate, first)
    z1 = complex(*rec1["s"])
    say(f"first attempt: s = {z1.real:+.10e} {z1.imag:+.13e}i  |s - p| {abs(z1 - pz):.2e}  evals {rec1['nD']}  scan evals {(rec1.get('scan') or {}).get('evals')}  "
        f"edge {(rec1.get('scan') or {}).get('edge')}  status {rec1['status']}  ({time.time() - t:.0f} s)")
    z2 = complex(*acc["s"]) if acc else None
    out = [("F2a the scan misses the planted zero: the attempt fails the track's acceptance", not scan_ok(rec1),
            f"status {rec1['status']}, bars {rec1['bars']}, edge {(rec1.get('scan') or {}).get('edge')}, |s - estimate| "
            + (f"{abs(z1 - complex(*rec1['scan']['estimate'])):.2e}" if rec1.get("scan") else "-")),
           ("F2b the accepted root is the planted zero (the fallback's)", acc is not None and bool(acc.get("fallback")) and acc["status"] == "converged" and acc["bars"] and abs(z2 - pz) <= T.BAR_PLANT,
            "no accepted root" if acc is None else f"|s - p| {abs(z2 - pz):.2e} (bar {T.BAR_PLANT:g}), status {acc['status']}, bars {acc['bars']}, fallback {bool(acc.get('fallback'))}"),
           ("F2c the fallback secant needs at most %d evaluations" % BAR_EVALS, rec2 is not None and rec2["nD"] <= BAR_EVALS, "no fallback run" if rec2 is None else f"{rec2['nD']} evaluations"),
           ("F2d the star is the one labeled", bool(rec1["ident"]["ok"]) and (rec2 is None or bool(rec2["ident"]["ok"])), f"dac {rec1['ident']['dac']:.1e}, dw {rec1['ident']['dw']:.1e}")]
    ok = [report(n, k, d) for n, k, d in out]
    say(f"{sum(ok)} of {len(ok)} planted fallback checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    if a.out:
        json.dump(dict(first=rec1, fallback=rec2, p=[pz.real, pz.imag], scan_start=[g_scan.real, g_scan.imag], fb_start=[g_fb.real, g_fb.imag], mutate=a.mutate,
                       checks=[(n, bool(k), d) for (n, _, d), k in zip(out, ok)]), open(a.out, "w"), indent=1)
    return 0 if all(ok) else 1


def cmd_compare(a):
    """F3: the secant from the corrected moment needs fewer evaluations than from the raw moment, on the real zero and on the planted zero (both arms converged)"""
    rc, rr = json.load(open(a.real)), json.load(open(a.real_raw))
    pc, pr = json.load(open(a.plant))["fallback"], json.load(open(a.plant_raw))["fallback"]
    if a.mutate == "same":                              # the corrected arm replaced by the raw one
        rc, pc = rr, pr
    out = []
    for nm, c, r in (("real zero", rc, rr), ("planted zero", pc, pr)):
        conv = all(x["status"] == "converged" and x["bars"] for x in (c, r))
        out.append((f"F3 {nm}: the corrected start needs fewer evaluations than the raw start", conv and c["nD"] < r["nD"],
                    f"corrected {c['nD']}, raw {r['nD']} evaluations, both converged within the bars: {conv}"))
    ok = [report(n, k, d) for n, k, d in out]
    say(f"{sum(ok)} of {len(ok)} comparison checks pass" + (f" (mutation {a.mutate})" if a.mutate else ""))
    return 0 if all(ok) else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("starts").set_defaults(fn=cmd_starts)
    p = sub.add_parser("compare")
    p.set_defaults(fn=cmd_compare)
    for k in ("real", "real_raw", "plant", "plant_raw"):
        p.add_argument("--" + k, required=True)
    p.add_argument("--mutate", choices=("same",), default=None)
    for nm, fn in (("real", cmd_real), ("plant", cmd_plant)):
        p = sub.add_parser(nm)
        p.set_defaults(fn=fn)
        p.add_argument("--mutate", choices=MUTATIONS, default=None)
        p.add_argument("--other", default="0.0,6.0e-3")
        p.add_argument("--limit", type=float, default=7200.0)
        p.add_argument("--out", default=None)
        if nm == "plant":
            p.add_argument("--case", choices=("pos", "neg"), default="pos")
            p.add_argument("--miss", default="0.0,-2.5e-3")
            p.add_argument("--first", default=None, help="json of a plain run with the same --miss: its first attempt is reused (mutations of the fallback only)")
    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
