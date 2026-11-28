#!/usr/bin/env python3
"""The h^2 part of the D = 6 throat speed on the static wormhole (#352): the pair around A = p*_h(0, h), and the analysis of its rdot(8).

    python3 drift_b6_static.py bisect --hk=K --out=DIR [--D=6]      #228's `drift bisect` at B = 0 from the hand bracket (0.3, 3) x 89 h^2 (the declared bracket is degenerate at B = 0)
    python3 drift_b6_static.py analyze [--base=DIR] [--mutate=NAME] [--quick]     every table and check from the stored runs
    python3 drift_b6_static.py mutate --mutate=NAME [--base=DIR] [--quick]        the analysis without and with the mutation, and the verdicts that changed
    python3 drift_b6_static.py mutate-all [--base=DIR] [--quick]                   the baseline once, then every mutation of this file

The pairs are made by `g_d6.py drift stall --B=0` (#228's driver, unchanged). This file imports g_d6.py, throat_drift.py, threshold.py and drift_b6.py unchanged; it replaces one function
of throat_drift.py at run time (`bracket_of`, whose bracket (B/0.1)^2 p*_h(0.1, h) is empty at B = 0) and adds the analysis of the pairs at B = 0. Criteria: negative-mass-raw I352-dh610/README.md.
Conventions as throat_drift.py: a = 1, 8 pi G = 1, t = (x+ + x-)/sqrt2, r_th the minimum of r on each slice t = const, tau its proper time; family G of #40 with the normal pulse B = 0.
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dn                       # noqa: E402
import drift_b6 as db           # noqa: E402
import g_d6                     # noqa: E402
import threshold as th          # noqa: E402
import throat_drift as td       # noqa: E402

RAW352 = os.path.expanduser(os.environ.get("DRIFT_B6_STATIC_RAW", "~/Source/negative-mass-raw/I352-dh610"))
RAW325 = db.RAW325
LMUT = None


def lmut(name):
    return LMUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (RAW/README.md, part 2)
# --------------------------------------------------------------------------------------------------------------------
C = dict(
    D=6, B=0.0, hks=(0, 1, 2),                                  # th.CRIT["H"][4] = 0.005, 0.0025, 0.00125
    c89=89.0, bracket=(0.3, 3.0), bracket_tol=1e-12,            # the hand bracket (0.3, 3) x 89 h^2 (p*_h(B) = p*(B) + c h^2, c = 89 in #325); BRK: the summary's bracket equals it to this relative error
    delta=1e-10, delta2=1e-11, dlt=0.02, bis_tol=1e-12,         # the primary pair, the second pair, DLT's bar (relative), the bisection's tolerance
    t0=8.0, vwin=0.5, vwins=(0.25, 0.5, 1.0), ts=(6.0, 7.0, 8.0, 9.0, 10.0, 11.0),          # rdot at t0 over +- vwin in tau (#325's reader); the window part over vwins; the times of the reported series
    targets=(-5.8e-4, -1.3e-4, -2.9e-5), nul_tol=0.30,          # the issue's: B = 0.01's rdot(8) at h = 0.005, 0.0025, 0.00125 minus its extrapolation; the bar of NUL
    order=(1.7, 2.3),                                           # ORD: the observed order of rdot(8) over the three h (throat_drift.CRIT["cv"]["order"])
    pls=dict(s=(-5.8e-4, -1.3e-4, -2.9e-5, 0.0, 3.7e-4), a=3e-4, lapse=0.9, noise=1e-9, bar=3e-6, dt=0.002),       # PLS: planted r(tau), bar = 10 % of the smallest target
    pln=dict(d=23.2, raw01=(-2.1e-4, 2.4e-4, 3.4e-4), k1=0.116),   # PLN: the planted triples: -d h^2, the B = 0.01 values themselves, -k h
    ref=dict(Bs=(0.01, 0.014, 0.03), delta=1e-10),                          # the post hoc comparison with #325's record
)
MUTATIONS = {   # name: the checks whose verdict changes against the unmutated analysis (computed in the development runs, RAW/dev/mut, before they were declared in README part 2)
    "bis_tol": None, "brk_scale": None, "fate_swap": None, "dl_scale": None, "rd_scale": None, "tgt_swap": None, "ord_swap": None, "nul_tol": None,
}
FOREIGN = ("odd_scale", "tau_unit", "rth_diag")       # drift_b6.py's and throat_drift.py's names, routed to them
results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(xs, f="{:.2e}"):
    return "[" + ", ".join(f.format(x) for x in xs) + "]"


def hval(hk):
    return th.CRIT["H"][C["D"] - 2][hk]


# --------------------------------------------------------------------------------------------------------------------
# the bisection from the hand bracket
# --------------------------------------------------------------------------------------------------------------------
def bracket_static(D, B, hk):
    """(lo, hi) = (0.3, 3) x 89 h^2 at the h of hk (td.bracket_of's (0.3, 3) x (B/0.1)^2 p*_h(0.1, h) is empty at B = 0)."""
    c = C["c89"] * hval(hk) ** 2
    return C["bracket"][0] * c, C["bracket"][1] * c


# --------------------------------------------------------------------------------------------------------------------
# the stored runs and the estimators of the checks
# --------------------------------------------------------------------------------------------------------------------
def summary_of(base, hk):
    f = os.path.join(base, "bisect", f"D{C['D']}_B{C['B']:g}_h{hval(hk):g}", "summary.json")
    return json.load(open(f)) if os.path.exists(f) else None


def load_pairs(base, delta, B=None, hks=None):
    """The pairs at `delta` at B (default: 0) under base/stall_drift, by hk: drift_b6.load_delta (the p*_h from the bisection in base)."""
    E = db.load_delta(delta, base, base, (C["B"] if B is None else B,), C["hks"] if hks is None else hks)
    return {hk: e for (_, hk), e in E.items()}


def entry(e):
    """What the checks need from one pair: the linear window (t_L, windows at t0), rdot at t0 for every window, r_th - 1 at t = 8, 10, 12, and rdot at the times of C['ts'] (+- vwin)."""
    S = e["S"]
    tL, wok = db.window_stats(S)
    sc = 2.0 if lmut("rd_scale") else 1.0
    rdw = {w: g_d6.rdot_at(S, C["t0"], w) * sc for w in C["vwins"]}
    return dict(hk=e["hk"], h=e["h"], ps=e["pstar"], fate=e["fate"], tL=tL, ok8=C["vwin"] in wok[C["t0"]], wok=wok, rdw=rdw, R=td.Rt(S),
                rd8=rdw[C["vwin"]] if C["vwin"] in wok[C["t0"]] else float("nan"), series={t: g_d6.rdot_at(S, t, C["vwin"]) * sc for t in C["ts"]}, S=S)


def order3(x):
    """The observed order log2((x0 - x1)/(x1 - x2)) of a quantity at h, h/2, h/4 (ord_swap: the h in the wrong order); nan where undefined."""
    x = list(x)[::-1] if lmut("ord_swap") else list(x)
    if not all(math.isfinite(v) for v in x) or x[1] == x[2]:
        return float("nan")
    r = (x[0] - x[1]) / (x[1] - x[2])
    return math.log2(r) if r > 0 else float("nan")


def extrapolate(x):
    """rdot extrapolated to h = 0 with the observed order (x[2] + (x[2] - x[1])/(2^order - 1)) and with the second order (Richardson of the two finest)."""
    q = order3(x)
    return (x[2] + (x[2] - x[1]) / (2.0 ** q - 1.0) if math.isfinite(q) else float("nan")), (4 * x[2] - x[1]) / 3.0


def targets():
    return C["targets"][::-1] if lmut("tgt_swap") else C["targets"]


def nul_ok(x, tgt):
    """NUL: rdot(8) within nul_tol of the target (nul_tol x 10 in the mutation nul_tol)."""
    return bool(math.isfinite(x) and abs(x / tgt - 1.0) <= C["nul_tol"] * (10.0 if lmut("nul_tol") else 1.0))


def ord_ok(x):
    q = order3(x)
    return bool(math.isfinite(q) and C["order"][0] <= q <= C["order"][1]), q


# --------------------------------------------------------------------------------------------------------------------
# the planted controls (PLS: the reader at the scale of the targets; PLN: NUL and ORD on planted triples)
# --------------------------------------------------------------------------------------------------------------------
def chk_PLS():
    """The reader (g_d6.rdot_at, the call of the data) on planted r(tau) = 1 + s x + a x^2/2, x = tau - tau(t = 8), with tau = lapse t on the slices of a run and white noise: the slope at t = 8 must equal s
    to the bar for s at the scale of the three targets, zero and the extrapolated value of B = 0.01 (tau_unit: tau in units of sqrt2 t)."""
    p = C["pls"]
    rng = np.random.default_rng(352)
    t = np.arange(0.0, 14.0, p["dt"])
    tau = p["lapse"] * t
    x = tau - p["lapse"] * C["t0"]
    worst = 0.0
    errs = []
    for s in p["s"]:
        r = 1.0 + s * x + 0.5 * p["a"] * x * x + p["noise"] * rng.standard_normal(len(t))
        tt = tau * (td.SQ2 if td.lmut("tau_unit") else 1.0)
        S = dict(t=t, tau=tt, r=r)
        e = g_d6.rdot_at(S, C["t0"], C["vwin"]) - s
        errs.append(e)
        worst = max(worst, abs(e))
    check("PLS", "the reader on planted r(tau) with known slope at t = 8 at the scale of the targets (and 0): the error is at most the bar (10 % of the smallest target)", worst <= p["bar"],
          f"worst |error| {worst:.1e} (bar {p['bar']:g}) over s = {fmt(p['s'], '{:+.1e}')}; errors {fmt(errs)}")


def chk_PLN():
    """NUL and ORD (the functions of the data) on planted triples at the three h: -d h^2 passes both; no h^2 part (0) fails both; B = 0.01's own rdot(8) fails NUL (the additive part is not there);
    -k h (first order) fails ORD and NUL."""
    p = C["pln"]
    hs = [hval(hk) for hk in C["hks"]]
    fam = dict(good=[-p["d"] * h * h for h in hs], null=[0.0, 0.0, 0.0], raw01=list(p["raw01"]), first=[-p["k1"] * h for h in hs])
    out = {}
    for name, x in fam.items():
        nul = [nul_ok(v, tg) for v, tg in zip(x, targets())]
        o, q = ord_ok(x)
        out[name] = (all(nul), o, q)
    ok = out["good"][0] and out["good"][1] and not out["null"][0] and not out["null"][1] and not out["raw01"][0] and not out["first"][0] and not out["first"][1]
    check("PLN", "NUL and ORD on planted triples: -d h^2 passes both; no h^2 part, B = 0.01's own values and -k h fail NUL; no h^2 part and -k h fail ORD",
          ok, "; ".join(f"{k}: NUL {v[0]}, ORD {v[1]} (order {v[2]:.2f})" for k, v in out.items()))


# --------------------------------------------------------------------------------------------------------------------
# reported (not gated): the series, the p*_h, the extrapolation, #325's B = 0.01
# --------------------------------------------------------------------------------------------------------------------
def report_series(V1, V2):
    print("    rdot(t) of the mean of the pair (local fit over +- %g in tau; in brackets: the pair is not linear over the window |odd| <= %g), at t = %s" % (C["vwin"], db.C["odd_max"], ", ".join(f"{t:g}" for t in C["ts"])))
    for tag, V in ((f"delta {C['delta']:g}", V1), (f"delta {C['delta2']:g}", V2)):
        for hk, v in sorted(V.items()):
            S = v["S"]
            odd = np.abs(S["odd"])
            row = []
            for t in C["ts"]:
                k = int(np.argmin(np.abs(S["t"] - t)))
                m = np.abs(S["tau"] - S["tau"][k]) <= C["vwin"]
                lin = bool(m.any() and odd[m].max() <= db.C["odd_max"])
                row.append(f"{v['series'][t]:+.3e}" if lin else f"({v['series'][t]:+.3e})")
            print(f"       {tag} h {v['h']:g}: " + ", ".join(row))


def report_pstar(base):
    """p*_h(0, h) of the bisections, p*_h/h^2, the observed order and the Richardson p*(0) (the static wormhole's own threshold is A = 0)."""
    S = [summary_of(base, hk) for hk in C["hks"]]
    if not all(S):
        return
    p = [s["pstar"] for s in S]
    hs = [hval(hk) for hk in C["hks"]]
    q = order3(p)
    ex = extrapolate(p)
    print(f"    PHPS (reported): p*_h(0, h) {fmt(p, '{:.9e}')} at h = {hs}; p*_h/h^2 {fmt([x / h / h for x, h in zip(p, hs)], '{:.4f}')}; observed order {q:.3f}; p*(0) extrapolated with it {ex[0]:+.3e}, "
          f"second-order Richardson {ex[1]:+.3e}")


def report_rep(base):
    """The pilot's bisection (RAW/dev, h = 0.005) against the run of record's: the bisection is deterministic, so lo, hi and p*_h should agree bit for bit."""
    dev = os.path.join(RAW352, "dev")
    if os.path.abspath(base) == os.path.abspath(dev):
        return
    s, d = summary_of(base, 0), summary_of(dev, 0)
    if s and d:
        same = (s["lo"], s["hi"], s["pstar"]) == (d["lo"], d["hi"], d["pstar"])
        print(f"    PHREP (reported): the pilot's bisection at h = 0.005 against the record's: p*_h {d['pstar']!r} and {s['pstar']!r}: " + ("bit for bit equal" if same else "DIFFERENT"))


def report_sub(ref, x):
    """Post hoc: rdot(8) of #325's B (the pairs at delta = 1e-10) minus rdot(8) at B = 0 at the same h, and the exponents between neighbouring B from the raw and from the subtracted values at each h."""
    Bs = sorted(ref)
    sub = {B: [v - z for v, z in zip(ref[B][0], x)] for B in Bs}
    print("    PHSUB (reported): rdot(8) of #325's B minus rdot(8) at B = 0 at the same h (h = 0.005, 0.0025, 0.00125): " + "; ".join(f"B {B:g}: {fmt(sub[B], '{:+.4e}')}" for B in Bs))
    for Bb, Ba in zip(Bs[:-1], Bs[1:]):
        raw = [td.expo(ref[Ba][0][i], ref[Bb][0][i], Ba, Bb) for i in range(3)]
        al = [td.expo(sub[Ba][i], sub[Bb][i], Ba, Bb) for i in range(3)]
        rr = td.expo((4 * ref[Ba][0][2] - ref[Ba][0][1]) / 3, (4 * ref[Bb][0][2] - ref[Bb][0][1]) / 3, Ba, Bb)
        print(f"       exponent B {Bb:g} to {Ba:g}: raw {fmt(raw, '{:.3f}')}, raw second-order Richardson {rr:.3f}; after the subtraction {fmt(al, '{:.3f}')}, spread over h {max(al) - min(al):.3f}")


def report_ref():
    """B = 0.01 of #325's record (read only) at the three h (the pairs at delta = 1e-10): rdot(8), the extrapolation with the observed order, and the target it gives (the issue's numbers)."""
    ref = C["ref"]
    out = {}
    for B in ref["Bs"]:
        if not os.path.isdir(os.path.join(RAW325, "runs", "stall_drift")):
            print(f"    PHREF (reported): no {RAW325}/runs/stall_drift")
            return None
        E = db.load_delta(ref["delta"], os.path.join(RAW325, "runs"), os.path.join(db.RAW228, "runs"), (B,), hks=C["hks"])
        x = [entry(E[(B, hk)])["rd8"] if (B, hk) in E else float("nan") for hk in C["hks"]]
        ex = extrapolate(x)
        out[B] = (x, ex)
        print(f"    PHREF (reported) B = {B:g} of #325's record (delta {ref['delta']:g}): rdot(8) {fmt(x, '{:+.4e}')}, observed order {order3(x):.3f}, extrapolated {ex[0]:+.4e} (second-order Richardson {ex[1]:+.4e}); "
              f"difference from the extrapolation {fmt([v - ex[0] for v in x], '{:+.2e}')} (the issue: {C['targets']})")
    return out


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def analyze(base, mutation=None, quick=False):
    results.clear()
    g_d6.results.clear()
    td.results.clear()
    print(f"drift_b6_static.py analyze: base {base}, mutation {mutation}, numba {dn.nb.__version__ if dn.HAVE_NUMBA else 'absent'}, numpy {np.__version__}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    g_d6.merged()
    E1, E2 = load_pairs(base, C["delta"]), load_pairs(base, C["delta2"])
    V1 = {hk: entry(e) for hk, e in sorted(E1.items())}
    V2 = {hk: entry(e) for hk, e in sorted(E2.items())}
    print(f"    records: pairs at delta {C['delta']:g}: h = {[v['h'] for v in V1.values()]}; at delta {C['delta2']:g}: h = {[v['h'] for v in V2.values()]}")
    for hk in C["hks"]:
        h = hval(hk)
        s = summary_of(base, hk)
        if s is None:
            for cid in ("BIS", "BRK"):
                check(f"{cid}[h={h:g}]", "no bisection of this h in the record", None)
            continue
        ok = s.get("stopped") is None and (s["hi"] - s["lo"]) * (1e3 if lmut("bis_tol") else 1.0) <= C["bis_tol"]
        check(f"BIS[h={h:g}]", f"the bisection ends with hi - lo <= {C['bis_tol']:g} and is not stopped", ok,
              f"hi - lo {s['hi'] - s['lo']:.2e}, {s['runs']} runs, {s['secs']:.0f} s, stopped {s['stopped']}, p*_h {s['pstar']:.12e} = {s['pstar'] / h / h:.4f} h^2")
        want = [x * (10.0 if lmut("brk_scale") else 1.0) for x in bracket_static(C["D"], C["B"], hk)]
        okb = len(s["bracket"]) == 2 and all(abs(a / b - 1.0) <= C["bracket_tol"] for a, b in zip(s["bracket"], want))
        check(f"BRK[h={h:g}]", "the bisection started from the hand bracket (0.3, 3) x 89 h^2", okb, f"bracket {s['bracket']}, declared {want}, ends moved: {s['moves']}")
    for tag, V in ((C["delta"], V1), (C["delta2"], V2)):
        for hk, v in sorted(V.items()):
            fate = v["fate"][::-1] if lmut("fate_swap") else v["fate"]
            check(f"JOB0[h={v['h']:g} delta={tag:g}]", "the pair p*_h -/+ delta has fates (collapse, expansion) on #40's events", fate == (-1, 1), f"fates {v['fate']}; p*_h {v['ps']:.12e}")
    for hk, v in sorted(V1.items()):
        check(f"WIN8[h={v['h']:g}]", f"the pair at delta {C['delta']:g} is linear (|odd| <= {db.C['odd_max']:g}) over the fit window of rdot(8) (tau +- {C['vwin']})", v["ok8"],
              f"t_L = {v['tL'] if v['tL'] is None else round(v['tL'], 2)}; windows linear at t = 8, 10, 12: {[v['wok'][t] for t in db.C['ts']]}")
        ws = [v["rdw"][w] for w in v["wok"][C["t0"]]]
        print(f"    DR B = 0 h = {v['h']:g}: p*_h {v['ps']:.9e}; r_th - 1 at t = 8, 10, 12: {fmt(v['R'], '{:+.6f}')}; rdot(8) {v['rd8']:+.4e} (windows linear: {v['wok'][C['t0']]}; "
              + ", ".join(f"+-{w:g}: {v['rdw'][w]:+.4e}" for w in C["vwins"]) + f"; window part {(max(ws) - min(ws)) if ws else float('nan'):.1e})")
    for hk in C["hks"]:
        a, b = V1.get(hk), V2.get(hk)
        if a is None or b is None:
            check(f"DLT[h={hval(hk):g}]", "no pair of both delta in the record", None)
            continue
        x, y = a["rd8"], b["rd8"] * (1.05 if lmut("dl_scale") else 1.0)
        ok = None if not (math.isfinite(x) and math.isfinite(y)) else abs(y / x - 1.0) <= C["dlt"]
        check(f"DLT[h={a['h']:g}]", f"rdot(8) of the pairs at delta = {C['delta2']:g} and {C['delta']:g} agree within {C['dlt']:.0%} (the mean is the tuned member)", ok,
              "no value inside the window" if ok is None else f"{y:.6e} against {x:.6e}: {y / x - 1:+.2e}")
    x = [V1[hk]["rd8"] if hk in V1 else float("nan") for hk in C["hks"]]
    for hk, tg in zip(C["hks"], targets()):
        if hk not in V1:
            check(f"NUL[h={hval(hk):g}]", "no pair at this h in the record", None)
            continue
        v = V1[hk]
        check(f"NUL[h={v['h']:g}]", f"rdot(8) at B = 0 equals the issue's {tg:+.1e} within {C['nul_tol']:.0%}", nul_ok(v["rd8"], tg),
              f"{v['rd8']:+.4e} against {tg:+.1e}: ratio {v['rd8'] / tg:.3f}" if math.isfinite(v["rd8"]) else "no value inside the window")
    if all(math.isfinite(v) for v in x):
        ok, q = ord_ok(x)
        check("ORD", f"the observed order of rdot(8) at B = 0 over h = {[hval(k) for k in C['hks']]} lies in {C['order']}", ok, f"order {q:.3f}; values {fmt(x, '{:+.4e}')}")
        ex = extrapolate(x)
        print(f"    EXT0 (reported): rdot(8) at B = 0 extrapolated to h = 0: {ex[0]:+.3e} with the observed order, {ex[1]:+.3e} second-order Richardson (rdot(8) at the finest h: {x[2]:+.3e}); "
              f"fit -d h^2 to the three: d = {np.mean([-v / hval(k) ** 2 for v, k in zip(x, C['hks'])]):.2f} (per h {fmt([-v / hval(k) ** 2 for v, k in zip(x, C['hks'])], '{:.2f}')})")
    else:
        check("ORD", "the observed order needs the three h", None)
    report_series(V1, V2)
    report_pstar(base)
    report_rep(base)
    ref = report_ref()
    if ref and all(math.isfinite(v) for v in x):
        r01, ex01 = ref[C["ref"]["Bs"][0]]
        d = [a - b for a, b in zip(r01, x)]
        print(f"    PHADD (reported): rdot(8)(B = 0.01) - rdot(8)(B = 0) at the three h: {fmt(d, '{:+.4e}')} (constant in h if the h^2 part is additive); mean {np.mean(d):+.4e}, (max - min)/mean {(max(d) - min(d)) / np.mean(d):.2e}; "
              f"the extrapolation of B = 0.01: {ex01[0]:+.4e} (second-order Richardson {ex01[1]:+.4e}); relative to the extrapolation {fmt([v / ex01[0] - 1.0 for v in d], '{:+.2e}')}")
        report_sub(ref, x)
    chk_PLS()
    chk_PLN()
    if not quick:
        g_d6.chk_planted6()
        results.extend(g_d6.results)
    bad = [c for c, ok in results if ok is False]
    print(f"\n{sum(1 for _, ok in results if ok)} of {len(results)} checks pass; {sum(1 for _, ok in results if ok is None)} skipped; {len(bad)} fail" + (f": {', '.join(bad)}" if bad else ""))
    return dict(results)


def set_mutation(m):
    global LMUT
    LMUT = None
    db.LMUT = None
    g_d6.LMUT = None
    td.LMUT = None
    g_d6.tl.LMUT = None
    if m is None:
        return
    if m in MUTATIONS:
        LMUT = m
    elif m == "odd_scale":
        db.LMUT = m
    elif m in FOREIGN:
        g_d6.set_mutation(m)
    else:
        sys.exit(f"unknown mutation {m}")


def main():
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    if cmd == "bisect":
        td.bracket_of = bracket_static          # job_bisect reads the module global; the bracket is written to summary.json from it
        g_d6.merged()
        sys.argv = ["throat_drift.py", "bisect", "--D=%d" % C["D"], "--B=%g" % C["B"]] + rest
        return td.main()
    a, mut = {}, None
    for x in rest:
        if x.startswith("--mutate="):
            mut = x.split("=", 1)[1]
        elif x == "--quick":
            a["quick"] = True
        elif x.startswith("--") and "=" in x:
            k, v = x[2:].split("=", 1)
            a[k] = v
    base = a.get("base", os.path.join(RAW352, "runs"))
    quick = a.get("quick", False)
    t0 = time.time()
    if cmd == "analyze":
        set_mutation(mut)
        r = analyze(base, mut, quick)
        print(f"{time.time() - t0:.1f} s")
        sys.exit(1 if any(v is False for v in r.values()) else 0)
    if cmd == "mutate":
        set_mutation(None)
        base_r = analyze(base, quick=quick)
        print("\n==== baseline done; now the mutation ====\n", flush=True)
        set_mutation(mut)
        mut_r = analyze(base, mut, quick)
        changed = sorted({c for c in set(base_r) | set(mut_r) if base_r.get(c) != mut_r.get(c)})
        print(f"\nmutation {mut}: verdicts changed against the unmutated analysis: {changed}; {time.time() - t0:.1f} s")
        return
    if cmd == "mutate-all":
        set_mutation(None)
        base_r = analyze(base, quick=quick)
        changed = {}
        for m in list(MUTATIONS) + list(FOREIGN):
            print(f"\n==== mutation {m} ====\n", flush=True)
            set_mutation(m)
            mut_r = analyze(base, m, quick)
            changed[m] = sorted({c for c in set(base_r) | set(mut_r) if base_r.get(c) != mut_r.get(c)})
            set_mutation(None)
        print("\nverdicts changed against the unmutated analysis:")
        for m, c in changed.items():
            print(f"    {m}: {c}")
        print(f"{time.time() - t0:.1f} s")
        return
    sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
