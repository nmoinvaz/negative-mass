#!/usr/bin/env python3
"""The D = 6 throat drift speed of family G against B = 0.01 ... 0.2 (#325): the analysis of #228's and this task's pairs, and the linear response of #272 at D = 6.

    python3 drift_b6.py analyze [--base=DIR] [--base228=DIR] [--mutate=NAME]    every table and check from the stored runs
    python3 drift_b6.py mutate --mutate=NAME [--base=DIR] [--base228=DIR]       the analysis without and with the mutation, and the verdicts that changed
    python3 drift_b6.py mutate-all [--quick]                                    the baseline once, then every mutation of this file
    python3 drift_b6.py linear                                                  only the linear response (ellis_spectrum.evolve at n = 4 and the n = 3 control)

The runs are made by `g_d6.py drift bisect|stall` (#228's driver, unchanged); this file imports g_d6.py, throat_drift.py, threshold.py, throat_locus.py and ellis_spectrum.py unchanged and adds
the nine-B exponent table with its window and resolution parts, the window of linearity of each pair, and the prediction of #272's linear response. Criteria: negative-mass-raw I325-dh610/README.md.
Conventions as throat_drift.py: a = 1, 8 pi G = 1, t = (x+ + x-)/sqrt2, r_th the minimum of r on each slice t = const, tau its proper time; family G of #40 with the normal pulse B free.
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import checks                   # noqa: E402
import dn                       # noqa: E402
import ellis_spectrum as es     # noqa: E402
import g_d6                     # noqa: E402
import threshold as th          # noqa: E402
import throat_drift as td       # noqa: E402

RAW325 = os.path.expanduser(os.environ.get("DRIFT_B6_RAW", "~/Source/negative-mass-raw/I325-dh610"))
RAW228 = g_d6.RAW
LMUT = None


def lmut(name):
    return LMUT == name


# --------------------------------------------------------------------------------------------------------------------
# declared criteria (RAW/README.md, part 2a)
# --------------------------------------------------------------------------------------------------------------------
C = dict(
    Bs=(0.01, 0.014, 0.02, 0.03, 0.04, 0.07, 0.1, 0.15, 0.2),          # the nine B: #228's five and this task's four
    delta=1e-10, delta2=1e-11, dlt=0.02, bis_tol=1e-12,
    ts=(8.0, 10.0, 12.0), vwins=(0.25, 0.5, 1.0), vwin=0.5, odd_max=3e-4, t_lo=6.5,      # local rdot at ts over +- vwin in tau; the pair is linear where |odd| <= odd_max
    lin=dict(hs=(0.01, 0.005), tmax=20.0, c=3.0, w=0.5, guess={4: 4.6866, 3: 2.985}, w2_bar=1e-4, n3_ref=0.2815, n3_bar=3e-3, rate_bar=5e-3, win=(8.0, 12.0)),
    rho=dict(Bs=(0.04, 0.03, 0.02, 0.014, 0.01), last_max=0.05),       # LIN3: rho = rdot(10)/rdot(8) - 1 falls strictly over these B and ends below last_max
    alpha_lin=(1.8, 2.3), pair=(0.01, 0.014),                          # LIN4: the Richardson exponent of rdot(8) between these B
    plx=dict(c=1.0, alpha=2.3, d=1.0, f=(-0.002, 0.0, 0.003), tol=1e-9),   # PLX: rdot_h(B) = c B^alpha - d h^2, window factors (1 + f_w B/0.1)
    pll=dict(rho0=0.15, beta=1.5, flat=0.10, alpha_bad=2.7),           # PLL: planted families for LIN3 and LIN4
)
MUTATIONS = {   # name: the checks whose verdict changes against the unmutated analysis (computed on #228's frozen record and the planted families, RAW/dev/mut, before they were declared)
    "odd_scale": None, "bis_tol": None, "fate_swap": None, "dl_scale": None, "b_label": None, "res_swap": None, "rich_order": None, "lin_n3": None, "rho_swap": None, "alpha_scale": None,
}
results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def fmt(xs, f="{:.2e}"):
    return "[" + ", ".join(f.format(x) for x in xs) + "]"


def bl(B):
    """The B of a record as the table labels it (b_label: a wrong label, B^(1/2) scaling)."""
    return math.sqrt(B * 0.1) if lmut("b_label") else B


# --------------------------------------------------------------------------------------------------------------------
# the linear response at D = 6 (#272's code, unchanged, at n = 4)
# --------------------------------------------------------------------------------------------------------------------
_LIN = {}


def linear_response(n):
    """Throat radius Y(t, 0) and P of ellis_spectrum.evolve for the Gaussian datum (centre 3, width 0.5), the Richardson combination of h = 0.01 and 0.005 (second order), and the unstable W^2 the same way."""
    if n in _LIN:                                                   # the response does not depend on a mutation of this file; computed once per process
        return _LIN[n]
    L = C["lin"]
    f = lambda l: np.exp(-((l - L["c"]) / L["w"]) ** 2 / 2)         # noqa: E731
    ra, rb = (es.evolve(n, h, L["tmax"], f, L["guess"][n]) for h in L["hs"])
    t, Y = ra[0], (4 * rb[1] - ra[1]) / 3
    _LIN[n] = dict(t=t, Y=Y, P=rb[2], w2=(4 * rb[3] - ra[3]) / 3, w2_h=(ra[3], rb[3]), v=np.gradient(Y, t) / rb[2])
    return _LIN[n]


def linear_checks():
    """LIN1: the code that gives the prediction reproduces known answers (the unstable eigenvalue at n = 4 against #195's, v/P at n = 3 against #272's); LIN2: the prediction at D = 6."""
    L = C["lin"]
    n_use = 3 if lmut("lin_n3") else 4
    lr = linear_response(n_use)
    r3 = lr if n_use == 3 else linear_response(3)
    W2 = checks.W_EXACT[4] ** 2
    e1 = abs(lr["w2"] / W2 - 1)
    i10 = int(round(10.0 / 0.1))
    e2 = abs(r3["v"][i10] - L["n3_ref"])
    check("LIN1", "the code of the prediction: unstable W^2 at n = 4 against #195's (checks.W_EXACT[4]) and v/P(t = 10) at n = 3 against #272's",
          e1 <= L["w2_bar"] and e2 <= L["n3_bar"],
          f"W^2 {lr['w2']:.7f} (h = {L['hs'][0]:g}: {lr['w2_h'][0]:.7f}, {L['hs'][1]:g}: {lr['w2_h'][1]:.7f}) against {W2:.7f}: relative {e1:.1e} (bar {L['w2_bar']:g}); "
          f"n = 3: v/P(10) = {r3['v'][i10]:.6f} against {L['n3_ref']} (difference {e2:.1e}, bar {L['n3_bar']:g})")
    i0, i1 = int(round(L["win"][0] / 0.1)), int(round(L["win"][1] / 0.1))
    rate = (math.log(abs(lr["v"][i1])) - math.log(abs(lr["v"][i0]))) / (L["win"][1] - L["win"][0])
    print("    LIN D = 6 (n = 4) linear response, per unit P (P = %.5f for the Gaussian datum, centre %g, width %g): " % (lr["P"], L["c"], L["w"])
          + "; ".join("t = %d: Y/P %.4f, v/P %.5f" % (tt, lr["Y"][int(round(tt / 0.1))] / lr["P"], lr["v"][int(round(tt / 0.1))]) for tt in (4, 6, 8, 10, 12, 15)))
    check("LIN2", f"the prediction: the linear response at D = 6 is a constant throat speed, |d ln v / dt| <= {L['rate_bar']:g} over t in {L['win']}", abs(rate) <= L["rate_bar"],
          f"d ln v/dt = {rate:+.2e}; v/P = {lr['v'][i0]:.6f} at t = {L['win'][0]:g}, {lr['v'][i1]:.6f} at {L['win'][1]:g}; (n = 3: {(math.log(abs(r3['v'][i1])) - math.log(abs(r3['v'][i0]))) / (L['win'][1] - L['win'][0]):+.2e})")
    return lr


# --------------------------------------------------------------------------------------------------------------------
# the stored pairs
# --------------------------------------------------------------------------------------------------------------------
def load_all(base, base228):
    """Entries of #228's record (base228) and of this task's (base): dict (B, hk) -> g_d6's pair entry, with `src` and the bisection's summary."""
    ents = {}
    for src, b, Bs in (("I228", base228, (0.02, 0.04, 0.07, 0.1, 0.2)), ("I325", base, (0.01, 0.014, 0.02, 0.03, 0.15))):
        for k, e in g_d6.load_drift(b, (1, 2), Bs).items():
            assert k not in ents, f"{k} in both records"
            e["src"] = src
            e["bis"] = None
            sp = os.path.join(b, "bisect", f"D6_B{k[0]:g}_h{e['h']:g}", "summary.json")
            if os.path.exists(sp):
                e["bis"] = json.load(open(sp))
            ents[k] = e
    return ents


def load_delta(delta, base, base228, Bs, hks=(1, 2)):
    """The pairs at a delta other than 1e-10 (delta = 1e-11 at h = 0.0025 for LIN3): written by `g_d6.py drift stall --delta=...` into this task's stall_drift; p*_h from whichever record holds its bisection."""
    out = {}
    for B in Bs:
        for hk in hks:
            h = th.CRIT["H"][4][hk]
            pr = td.load_pair(lambda sd: os.path.join(base, "stall_drift", td.stall_name(6, B, h, delta, sd)))
            if pr is None:
                continue
            ps = None
            for b in (base, base228):
                sp = os.path.join(b, "bisect", f"D6_B{B:g}_h{h:g}", "summary.json")
                if os.path.exists(sp):
                    ps = json.load(open(sp))["pstar"]
                    break
            assert ps is not None, f"no bisection for B = {B:g}, h = {h:g}"
            e = td.pair_entry(6, B, hk, pr[0], pr[1], ps)
            e.update(src="I325", bis=None, delta=delta)
            out[(B, hk)] = e
    return out


def window_stats(S):
    """The pair's linear window: the time t_L at which |odd| first exceeds odd_max after t_lo; and, at each t0 of ts, the windows (in tau) over which the pair is linear."""
    odd = np.abs(S["odd"]) * (100.0 if lmut("odd_scale") else 1.0)
    m = (S["t"] >= C["t_lo"]) & (odd > C["odd_max"])
    tL = float(S["t"][m][0]) if m.any() else None
    ok = {}
    for t0 in C["ts"]:
        k = int(np.argmin(np.abs(S["t"] - t0)))
        if abs(S["t"][k] - t0) > 0.1:
            ok[t0] = []
            continue
        ok[t0] = [w for w in C["vwins"] if (np.abs(S["tau"] - S["tau"][k]) <= w).any() and odd[np.abs(S["tau"] - S["tau"][k]) <= w].max() <= C["odd_max"]]
    return tL, ok


def entry_values(e, I2):
    """Everything the tables need from one pair: r_th - 1 and the local rdot at ts for every window, the window flags, the fit of #255, E_net."""
    S = e["S"]
    tL, wok = window_stats(S)
    rdw = {w: [g_d6.rdot_at(S, t, w) for t in C["ts"]] for w in C["vwins"]}
    sc = 100.0 if lmut("odd_scale") else 1.0
    f = td.fit_rdot(S["t"], S["tau"], S["r"], S["odd"] * sc)
    conv = bool(np.isfinite(f["inf"]) and f["kappa"] >= g_d6.C6["fit_ok"]["kappa"] and f["se_inf"] <= g_d6.C6["fit_ok"]["rel_se"] * abs(f["inf"]))
    return dict(B=e["B"], hk=e["hk"], h=e["h"], src=e["src"], ps=e["pstar"], R=td.Rt(S), rdw=rdw, tL=tL, wok=wok, fit=f, conv=conv, E=(e["B"] ** 2 - e["pstar"] ** 2) * I2,
                fate=e["fate"], bis=e["bis"], tmax=float(S["t"][-1]))


def val(V, q):
    """A quantity of an entry as a float, nan where it does not exist. rd*: the local rdot (window +- vwin) only where the pair is linear over that window."""
    if V is None:
        return float("nan")
    if q == "ps":
        return V["ps"]
    if q.startswith("R"):
        return V["R"][{"8": 0, "10": 1, "12": 2}[q[1:]]]
    if q.startswith("rd"):
        i = {"8": 0, "10": 1, "12": 2}[q[2:]]
        return V["rdw"][C["vwin"]][i] if C["vwin"] in V["wok"][C["ts"][i]] else float("nan")
    if q == "inf":
        return V["fit"]["inf"] if V["conv"] else float("nan")
    raise KeyError(q)


def wpart(V, q):
    """The window part of an rd quantity at an entry: the values over the windows in which the pair is linear (spread = max - min)."""
    i = {"8": 0, "10": 1, "12": 2}[q[2:]]
    return [V["rdw"][w][i] for w in V["wok"][C["ts"][i]]]


# --------------------------------------------------------------------------------------------------------------------
# the exponent table: a ~ B^alpha between neighbouring B at the same h, its window part, its resolution part, the Richardson exponent
# --------------------------------------------------------------------------------------------------------------------
QTY = ("ps", "R8", "R10", "rd8", "rd10", "rd12", "inf")


def expo(a, b, Ba, Bb):
    return td.expo(a, b, bl(Ba), bl(Bb))


def rich(x1, x2):
    """The second-order combination of the values at h = 0.0025 (x1) and 0.00125 (x2)."""
    return (2 * x2 - x1) if lmut("rich_order") else (4 * x2 - x1) / 3


def expo_table(Vs, Bs):
    """For each neighbouring pair of B in Bs and each quantity: alpha at each h where both B have it (per_h), alpha at the finest h (fine), the window part of the rd quantities (spread of alpha over the
    windows in which both pairs are linear), the resolution part alpha(h = 0.0025) - alpha(h = 0.00125) and the Richardson exponent where both B have both h."""
    rows = []
    for Bb, Ba in zip(Bs[:-1], Bs[1:]):
        row = dict(Bb=Bb, Ba=Ba, q={})
        for q in QTY:
            per_h = {}
            for hk in (1, 2):
                a, b = val(Vs.get((Ba, hk)), q), val(Vs.get((Bb, hk)), q)
                al = expo(a, b, Ba, Bb)
                if math.isfinite(al):
                    per_h[hk] = al
            fine = per_h[max(per_h)] if per_h else float("nan")
            fhk = max(per_h) if per_h else None
            res = (per_h[1] - per_h[2]) if (1 in per_h and 2 in per_h and lmut("res_swap")) else (per_h[2] - per_h[1]) if (1 in per_h and 2 in per_h) else float("nan")
            r = float("nan")
            if all(math.isfinite(val(Vs.get((B, hk)), q)) for B in (Ba, Bb) for hk in (1, 2)):
                r = expo(rich(val(Vs[(Ba, 1)], q), val(Vs[(Ba, 2)], q)), rich(val(Vs[(Bb, 1)], q), val(Vs[(Bb, 2)], q)), Ba, Bb)
            win = float("nan")
            if q.startswith("rd") and fhk is not None:
                wa, wb = Vs[(Ba, fhk)], Vs[(Bb, fhk)]
                ws = [w for w in C["vwins"] if w in wa["wok"][C["ts"][{"8": 0, "10": 1, "12": 2}[q[2:]]]] and w in wb["wok"][C["ts"][{"8": 0, "10": 1, "12": 2}[q[2:]]]]]
                i = {"8": 0, "10": 1, "12": 2}[q[2:]]
                als = [expo(wa["rdw"][w][i], wb["rdw"][w][i], Ba, Bb) for w in ws]
                win = (max(als) - min(als)) if als else float("nan")
            row["q"][q] = dict(per_h=per_h, fine=fine, fhk=fhk, win=win, res=res, rich=r)
        rows.append(row)
    return rows


def pr_table(rows, hs={1: 0.0025, 2: 0.00125}, qs=("ps", "R8", "rd8", "rd10", "inf"), tag="EXP"):
    for row in rows:
        out = []
        for q in qs:
            x = row["q"][q]
            if x["fhk"] is None:
                out.append(f"{q} n/a")
                continue
            s = f"{q} {x['fine']:.3f} (h = {hs[x['fhk']]:g}"
            if math.isfinite(x["win"]):
                s += f"; window {x['win']:.3f}"
            if math.isfinite(x["res"]):
                s += f"; resolution {x['res']:+.3f}"
            if math.isfinite(x["rich"]):
                s += f"; Richardson {x['rich']:.3f}"
            out.append(s + ")")
        print(f"    {tag} B {row['Bb']:g} to {row['Ba']:g}: " + "; ".join(out))


# --------------------------------------------------------------------------------------------------------------------
# the checks of the new code on planted families (PLX, PLL)
# --------------------------------------------------------------------------------------------------------------------
def planted_vals(fn_rd8, fn_rd10, Bs, ps_fn=lambda B, h: 0.8 * B * B + 90.0 * h * h):
    """Entries as `entry_values` makes them, from planted functions rd8(B, h), rd10(B, h): all windows linear, windows factor (1 + f_w B/0.1) from C['plx']."""
    f = C["plx"]["f"]
    Vs = {}
    for B in Bs:
        for hk, h in ((1, 0.0025), (2, 0.00125)):
            r8, r10 = fn_rd8(B, h), fn_rd10(B, h)
            rdw = {w: [r8 * (1 + f[j] * B / 0.1), r10 * (1 + f[j] * B / 0.1), float("nan")] for j, w in enumerate(C["vwins"])}
            Vs[(B, hk)] = dict(B=B, hk=hk, h=h, ps=ps_fn(B, h), R=[B ** 2.5, 1.5 * B ** 2.5, 2 * B ** 2.5], rdw=rdw, wok={t: list(C["vwins"]) for t in C["ts"]},
                               fit=dict(inf=float("nan")), conv=False)
    return Vs


def posthoc_rho(V11):
    """Post hoc (README part 2c), gates nothing: rho = rdot(10)/rdot(8) - 1 of the pairs at delta = 1e-11 at each h and the Richardson combination, and the exponents of rdot(8), rdot(10) between the B of those pairs."""
    Bs = sorted({B for B, _ in V11})
    print("    PHRHO (post hoc, gates nothing): rho = rdot(10)/rdot(8) - 1 of the pairs at delta = %g, at h = 0.0025, 0.00125 and the Richardson combination of rdot(8), rdot(10)" % C["delta2"])
    for B in Bs:
        r8 = [val(V11.get((B, hk)), "rd8") for hk in (1, 2)]
        r10 = [val(V11.get((B, hk)), "rd10") for hk in (1, 2)]
        rho = [(y / x - 1.0) if (math.isfinite(x) and math.isfinite(y) and x > 0) else float("nan") for x, y in zip(r8, r10)]
        rr = (rich(r10[0], r10[1]) / rich(r8[0], r8[1]) - 1.0) if all(math.isfinite(v) for v in r8 + r10) else float("nan")
        print(f"       B {B:g}: rdot(8) {fmt(r8, '{:.6f}')}, rdot(10) {fmt(r10, '{:.6f}')}; rho {fmt(rho, '{:+.4f}')}, Richardson rho {rr:+.4f}")
    pr_table(expo_table(V11, Bs), qs=("rd8", "rd10"), tag="EXP11")


def posthoc_order(base, base228, I2, Bs=(0.01, 0.014, 0.03)):
    """Post hoc (README part 2d), gates nothing: rdot(8) (delta = 1e-10) and rdot(10) (delta = 1e-11, inside the window) at h = 0.005, 0.0025, 0.00125, the observed order log2((x0 - x1)/(x1 - x2)),
    the value extrapolated with that order, and the exponent between the B at hand from the extrapolated values."""
    print("    PHORD (post hoc, gates nothing): rdot at h = 0.005, 0.0025, 0.00125, observed order, extrapolation with it")
    ext = {}
    for delta, q in ((C["delta"], "rd8"), (C["delta2"], "rd8"), (C["delta2"], "rd10")):
        E = load_delta(delta, base, base228, Bs, hks=(0, 1, 2))
        V = {k: entry_values(e, I2) for k, e in sorted(E.items())}
        for B in Bs:
            x = [val(V.get((B, hk)), q) for hk in (0, 1, 2)]
            if not all(math.isfinite(v) for v in x):
                print(f"       delta {delta:g} B {B:g} {q}: {fmt(x, '{:.6f}')} (not all three h inside the window)")
                continue
            ratio = (x[0] - x[1]) / (x[1] - x[2]) if x[1] != x[2] else float("nan")
            order = math.log2(ratio) if ratio > 0 else float("nan")
            xe = x[2] + (x[2] - x[1]) / (2 ** order - 1) if math.isfinite(order) else float("nan")
            ext[(delta, q, B)] = xe
            print(f"       delta {delta:g} B {B:g} {q}: {fmt(x, '{:.6f}')}, order {order:.2f}, extrapolated {xe:.6f}, second-order Richardson {(4 * x[2] - x[1]) / 3:.6f}")
    for key in ((C["delta"], "rd8"), (C["delta2"], "rd8"), (C["delta2"], "rd10")):
        vals = [(B, ext.get((key[0], key[1], B))) for B in Bs]
        vals = [(B, v) for B, v in vals if v is not None and math.isfinite(v)]
        print(f"       exponents of the extrapolated {key[1]} (delta {key[0]:g}): " + "; ".join(f"B {a:g} to {b:g}: {expo(vb, va, b, a):.3f}" for (a, va), (b, vb) in zip(vals[:-1], vals[1:])))


def chk_PLX():
    """A planted family rdot_h(B) = c B^alpha - d h^2 (an additive h^2 part, as p*_h has) with window factors that depend on B: the table must return alpha_R = alpha, the per-h exponents, the resolution part
    and the window part of the analytic values, for every neighbouring pair of the nine B."""
    p = C["plx"]
    Bs = C["Bs"]
    Vs = planted_vals(lambda B, h: p["c"] * B ** p["alpha"] - p["d"] * h * h, lambda B, h: 1.1 * (p["c"] * B ** p["alpha"] - p["d"] * h * h), Bs)
    rows = expo_table(Vs, Bs)
    worst = 0.0
    for row in rows:
        Ba, Bb = row["Ba"], row["Bb"]
        x = row["q"]["rd8"]
        an = {hk: math.log((p["c"] * Ba ** p["alpha"] - p["d"] * h * h) / (p["c"] * Bb ** p["alpha"] - p["d"] * h * h)) / math.log(Ba / Bb) for hk, h in ((1, 0.0025), (2, 0.00125))}
        als = [math.log((p["c"] * Ba ** p["alpha"] - p["d"] * 0.00125 ** 2) * (1 + fw * Ba / 0.1) / ((p["c"] * Bb ** p["alpha"] - p["d"] * 0.00125 ** 2) * (1 + fw * Bb / 0.1))) / math.log(Ba / Bb) for fw in p["f"]]
        err = max(abs(x["rich"] - p["alpha"]), abs(x["per_h"][1] - an[1]), abs(x["per_h"][2] - an[2]), abs(x["res"] - (an[2] - an[1])), abs(x["win"] - (max(als) - min(als))))
        worst = max(worst, err)
    check("PLX", "a planted family rdot_h(B) = c B^alpha - d h^2 with known window factors through the table code: Richardson exponent, per-h exponents, resolution and window parts to the analytic values",
          worst <= p["tol"], f"worst error {worst:.1e} over {len(rows)} neighbouring pairs (bar {p['tol']:g}); alpha = {p['alpha']}, c = {p['c']}, d = {p['d']}")


def lin3(Vs):
    """LIN3: rho(B) = rdot(10)/rdot(8) - 1 on the pairs Vs (delta = 1e-11, h = 0.0025; hk = 1), at each B of C['rho']['Bs'] where both are inside the window, falls strictly with B and the last is <= last_max.
    None if a point is missing."""
    Bs = C["rho"]["Bs"]
    rho = []
    for B in Bs:
        best = None
        for hk in (1,):
            a, b = val(Vs.get((B, hk)), "rd8"), val(Vs.get((B, hk)), "rd10")
            if math.isfinite(a) and math.isfinite(b) and a > 0:
                best = (hk, (a / b - 1.0) if lmut("rho_swap") else (b / a - 1.0))
                break
        if best is None:
            return None, f"missing at B = {B:g}", rho
        rho.append(best)
    ok = all(rho[i + 1][1] < rho[i][1] for i in range(len(rho) - 1)) and rho[-1][1] <= C["rho"]["last_max"]
    return ok, ", ".join(f"B {B:g}: {r[1]:+.3f} (hk {r[0]})" for B, r in zip(Bs, rho)), rho


def lin4(Vs):
    """LIN4: the Richardson exponent of rdot(8) between the two B of C['pair'] lies in alpha_lin. None if a point is missing."""
    Bb, Ba = C["pair"]
    rows = expo_table(Vs, (Bb, Ba))
    r = rows[0]["q"]["rd8"]["rich"] * (1.3 if lmut("alpha_scale") else 1.0)
    if not math.isfinite(r):
        return None, f"missing: ṙ(8) at both h for B = {Bb:g} and {Ba:g}", r, rows[0]["q"]["rd8"]
    return C["alpha_lin"][0] <= r <= C["alpha_lin"][1], f"Richardson exponent {r:.3f}", r, rows[0]["q"]["rd8"]


def chk_PLL():
    """LIN3 and LIN4 on planted families: a linear-limit family (rho = 0.15 (B/0.04)^1.5, rdot ~ B^2 - d h^2) passes both, a family with rho constant and rdot ~ B^2.7 fails both."""
    p, x = C["pll"], C["plx"]
    Bs = C["Bs"]
    good = planted_vals(lambda B, h: B ** 2 - x["d"] * h * h, lambda B, h: (B ** 2 - x["d"] * h * h) * (1 + p["rho0"] * (B / 0.04) ** p["beta"]), Bs)
    bad = planted_vals(lambda B, h: B ** p["alpha_bad"], lambda B, h: B ** p["alpha_bad"] * (1 + p["flat"]), Bs)
    g3, g4, b3, b4 = lin3(good)[0], lin4(good)[0], lin3(bad)[0], lin4(bad)[0]
    check("PLL", "LIN3 and LIN4 on planted families: the linear-limit family passes both, the family with a constant rho and rdot ~ B^2.7 fails both",
          g3 is True and g4 is True and b3 is False and b4 is False, f"planted good: LIN3 {g3}, LIN4 {g4}; planted bad: LIN3 {b3}, LIN4 {b4}")


# --------------------------------------------------------------------------------------------------------------------
# the analysis
# --------------------------------------------------------------------------------------------------------------------
def analyze(base, base228, mutation=None, quick=False):
    results.clear()
    g_d6.results.clear()
    td.results.clear()
    print(f"drift_b6.py analyze: base {base}, base228 {base228}, mutation {mutation}, numba {dn.nb.__version__ if dn.HAVE_NUMBA else 'absent'}, numpy {np.__version__}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    g_d6.merged()
    I2, _ = td.pulse_integrals(4)
    lr = linear_checks()
    ents = load_all(base, base228)
    Vs = {k: entry_values(e, I2) for k, e in sorted(ents.items())}
    print(f"    records: {len(Vs)} pairs: " + ", ".join(f"B {B:g} h {Vs[(B, hk)]['h']:g} ({Vs[(B, hk)]['src']})" for B, hk in sorted(Vs)))
    for f in sorted(glob.glob(os.path.join(base, "bisect", "D6_B*_h*", "summary.json"))):
        s = json.load(open(f))
        ok = s.get("stopped") is None and (s["hi"] - s["lo"]) * (1e3 if lmut("bis_tol") else 1.0) <= C["bis_tol"]
        check(f"BIS[B={s['B']:g} h={s['h']:g}]", f"the bisection ends with hi - lo <= {C['bis_tol']:g} and is not stopped", ok,
              f"hi - lo {s['hi'] - s['lo']:.2e}, {s['runs']} runs, {s['secs']:.0f} s, stopped {s['stopped']}, bracket moves {s['moves']}, p*_h {s['pstar']:.12e}")
    for (B, hk), V in sorted(Vs.items()):
        h = V["h"]
        fate = V["fate"][::-1] if lmut("fate_swap") else V["fate"]
        check(f"JOB6[B={B:g} h={h:g}]", "the pair p*_h -/+ delta has fates (collapse, expansion) on #40's events", fate == (-1, 1), f"fates {fate}; p*_h {V['ps']:.12e}")
        check(f"WIN8[B={B:g} h={h:g}]", f"the pair is linear (|odd| <= {C['odd_max']:g}) over the fit window of rdot(8) (tau +- {C['vwin']})", C["vwin"] in V["wok"][8.0],
              f"t_L = {V['tL'] if V['tL'] is None else round(V['tL'], 2)}; windows linear at t = 8, 10, 12: {[V['wok'][t] for t in C['ts']]}")
        rd = V["rdw"][C["vwin"]]
        f = V["fit"]
        print(f"    DR B={B:g} h={h:g} ({V['src']}): t_L {V['tL'] if V['tL'] is None else round(V['tL'], 2)} (series to t = {V['tmax']:.1f}); r_th - 1 at t = 8, 10, 12: {fmt(V['R'], '{:.6f}')}; local rdot (+-{C['vwin']}) "
              + ", ".join((f"{x:+.6f}" if C["vwin"] in V["wok"][t] else f"({x:+.6f})") for x, t in zip(rd, C["ts"]))
              + f" (parentheses: the pair is not linear over the window); fit rdot_inf {f['inf']:+.6f} +- {f['se_inf']:.1e}, kappa {f['kappa']:.3f}, n {f['n']} (t {f['t0']:.1f} to {f['t1']:.1f}), "
              + ("converged" if V["conv"] else "NOT converged"))
    print("    E_net = (B^2 - p*_h^2) I_2 (I_2 = %.4f); P_impl = rdot / (v/P) of the linear response at D = 6 (v/P = %.5f at t = 10); P_impl / E_net where the pair is linear; rdot / E_net, rdot_inf / E_net^(3/2) where converged"
          % (I2, lr["v"][100]))
    for (B, hk), V in sorted(Vs.items()):
        s = []
        for i, t in enumerate(C["ts"]):
            x = val(V, ("rd8", "rd10", "rd12")[i])
            if math.isfinite(x):
                s.append(f"t = {t:g}: rdot {x:.6f}, P_impl/E_net {x / lr['v'][int(round(t / 0.1))] / V['E']:.4f}, rdot/E_net {x / V['E']:.4f}")
        if V["conv"]:
            s.append(f"rdot_inf {V['fit']['inf']:.6f}: P_impl/E_net {V['fit']['inf'] / lr['v'][-1] / V['E']:.4f}, rdot_inf/E_net^1.5 {V['fit']['inf'] / V['E'] ** 1.5:.4f}")
        print(f"       B {B:g} h {V['h']:g}: E_net {V['E']:.6f}; " + ("; ".join(s) if s else "no value inside the linear window"))
    Bs = sorted({B for B, _ in Vs})
    print("    local exponents of a ~ B^alpha over the nine B at the finest h with both B (window part: spread over the windows inside the linear window; resolution part: h = 0.00125 minus 0.0025 (#228's sign) where both B have both h):")
    rows = expo_table(Vs, Bs)
    pr_table(rows)
    ents11 = load_delta(C["delta2"], base, base228, C["rho"]["Bs"])
    V11 = {k: entry_values(e, I2) for k, e in sorted(ents11.items())}
    for (B, hk), V in sorted(V11.items()):
        rd = V["rdw"][C["vwin"]]
        print(f"    DR B={B:g} h={V['h']:g} delta = {C['delta2']:g} (I325): t_L {V['tL'] if V['tL'] is None else round(V['tL'], 2)}; local rdot (+-{C['vwin']}) "
              + ", ".join((f"{x:+.6f}" if C["vwin"] in V["wok"][t] else f"({x:+.6f})") for x, t in zip(rd, C["ts"])) + f"; fates {V['fate']}")
        check(f"JOB6d[B={B:g} h={V['h']:g}]", f"the pair at delta = {C['delta2']:g} has fates (collapse, expansion) on #40's events", V["fate"] == (-1, 1), f"fates {V['fate']}")
        V10 = Vs.get((B, hk))
        a, b = val(V10, "rd8"), val(V, "rd8")
        b = b * (1.05 if lmut("dl_scale") else 1.0)
        ok = None if not (math.isfinite(a) and math.isfinite(b)) else abs(b / a - 1.0) <= C["dlt"]
        check(f"DLT[B={B:g} h={V['h']:g}]", f"rdot(8) of the pairs at delta = {C['delta2']:g} and {C['delta']:g} agree within {C['dlt']:.0%} (the mean is the tuned member)", ok,
              "no value inside the window" if ok is None else f"{b:.6f} against {a:.6f}: {b / a - 1:+.2e}")
    posthoc_rho(V11)
    posthoc_order(base, base228, I2)
    lin3r = lin3(V11)
    check("LIN3", f"the shape in the linear limit: rho(B) = rdot(10)/rdot(8) - 1 of the pairs at delta = {C['delta2']:g} (h = 0.0025) falls strictly over B in {C['rho']['Bs']} and ends <= {C['rho']['last_max']}", lin3r[0], lin3r[1])
    lin4r = lin4(Vs)
    check("LIN4", f"the amplitude law in the linear limit: the Richardson exponent of rdot(8) between B = {C['pair'][0]:g} and {C['pair'][1]:g} lies in {C['alpha_lin']}", lin4r[0],
          lin4r[1] + ("" if lin4r[0] is None else f"; per h {lin4r[3]['per_h']}, resolution {lin4r[3]['res']:+.3f}"))
    chk_PLX()
    chk_PLL()
    if not quick:
        g_d6.chk_planted6()
        results.extend(g_d6.results)
    bad = [c for c, ok in results if ok is False]
    print(f"\n{sum(1 for _, ok in results if ok)} of {len(results)} checks pass; {sum(1 for _, ok in results if ok is None)} skipped; {len(bad)} fail" + (f": {', '.join(bad)}" if bad else ""))
    return dict(results), rows, Vs


def set_mutation(m):
    global LMUT
    LMUT = None
    g_d6.LMUT = None
    if m is None:
        return
    if m in MUTATIONS:
        LMUT = m
    else:
        g_d6.set_mutation(m)        # #255's and #225's names (tau_unit, rth_diag, ...): routed as g_d6 does


def main():
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    a, mut = {}, None
    for x in rest:
        if x.startswith("--mutate="):
            mut = x.split("=", 1)[1]
        elif x == "--quick":
            a["quick"] = True
        elif x.startswith("--") and "=" in x:
            k, v = x[2:].split("=", 1)
            a[k] = v
    base = a.get("base", os.path.join(RAW325, "runs"))
    base228 = a.get("base228", os.path.join(RAW228, "runs"))
    t0 = time.time()
    if cmd == "linear":
        results.clear()
        linear_checks()
        sys.exit(1 if any(ok is False for _, ok in results) else 0)
    if cmd == "mutate":
        set_mutation(None)
        base_r, _, _ = analyze(base, base228, quick=a.get("quick", False))
        print("\n==== baseline done; now the mutation ====\n", flush=True)
        set_mutation(mut)
        mut_r, _, _ = analyze(base, base228, mut, quick=a.get("quick", False))
        changed = sorted({c for c in set(base_r) | set(mut_r) if base_r.get(c) != mut_r.get(c)})
        print(f"\nmutation {mut}: verdicts changed against the unmutated analysis: {changed}; {time.time() - t0:.1f} s")
        return
    if cmd == "mutate-all":
        set_mutation(None)
        base_r, _, _ = analyze(base, base228, quick=a.get("quick", False))
        changed = {}
        for m in MUTATIONS:
            print(f"\n==== mutation {m} ====\n", flush=True)
            set_mutation(m)
            mut_r, _, _ = analyze(base, base228, m, quick=a.get("quick", False))
            changed[m] = sorted({c for c in set(base_r) | set(mut_r) if base_r.get(c) != mut_r.get(c)})
            set_mutation(None)
        print("\nverdicts changed against the unmutated analysis:")
        for m, c in changed.items():
            print(f"    {m}: {c}")
        print(f"{time.time() - t0:.1f} s")
        return
    if cmd == "analyze":
        set_mutation(mut)
        r, _, _ = analyze(base, base228, mut, quick=a.get("quick", False))
        print(f"{time.time() - t0:.1f} s")
        sys.exit(1 if any(v is False for v in r.values()) else 0)
    sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
