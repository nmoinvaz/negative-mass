#!/usr/bin/env python3
"""Fits and estimators for the ghost-admixture runs, and the table of results from admix_bisect.py jsonl files.

    python3 admix_analyze.py PATH.jsonl [PATH2.jsonl ...] [--ref=2] [--thr=0.99] [--json=OUT.json]

Every estimator here is also run on planted data by check_admix.py (fits), so the same code path is tested.
x = ln delta, delta = |p - p*| / p*. Fit models (period P = Delta / gamma in ln delta):
  plain:    y = s x + c
  periodic: y = s x + c + a cos(2 pi x / P) + b sin(2 pi x / P)
"""
import json
import math
import sys

import numpy as np

# reference values, choptuik-large-d all_values.csv at commit 8524d1a (gamma, Delta) and notes/wormhole_next.md 1.3 (mu)
REF = {2: dict(gamma=0.37396071598076647, Delta=3.445452402227821, mu=-0.3651202372),
       3: dict(gamma=0.41312693606744594, Delta=3.2217019446266639, mu=-0.4430361582)}

# resolution rules, fixed in admix.md before the runs of record
KAPPA_LC = 25.0   # a run is resolved for the curvature fit when lc = rho_max^(-1/2) >= KAPPA_LC * dx
KAPPA_RH = 25.0   # and for the horizon fits when R_h >= KAPPA_RH * dx
DELTA_TOP = 3e-2  # largest delta in a fit window


def lsq(cols, y):
    A = np.column_stack(cols)
    coef = np.linalg.lstsq(A, y, rcond=None)[0]
    r = y - A @ coef
    dof = len(y) - A.shape[1]
    if dof <= 0:
        return coef, np.full(A.shape[1], np.nan), r
    cov = (r @ r / dof) * np.linalg.inv(A.T @ A)
    return coef, np.sqrt(np.diag(cov)), r


def fit_slope(x, y, period=None):
    """Returns slope, its standard error (least squares, assumes independent scatter), residual rms."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    cols = [x, np.ones_like(x)]
    if period:
        cols += [np.cos(2 * math.pi * x / period), np.sin(2 * math.pi * x / period)]
    coef, se, r = lsq(cols, y)
    return float(coef[0]), float(se[0]), float(np.sqrt(np.mean(r ** 2)))


def slope_with_error(x, y, period=None, trim=math.log(10) * 0.5):
    """Slope on the full window and the spread over windows with 0.5 decade cut from one or both ends.
    err = max(standard error, spread); the two parts are returned separately."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    s, se, rms = fit_slope(x, y, period)
    variants = [s]
    lo, hi = x.min(), x.max()
    for a, b in ((lo + trim, hi), (lo, hi - trim), (lo + trim, hi - trim)):
        k = (x >= a) & (x <= b)
        if k.sum() >= (6 if period else 4) and x[k].max() - x[k].min() >= 2.0 * math.log(10):
            variants.append(fit_slope(x[k], y[k], period)[0])
    spread = max(variants) - min(variants)
    return dict(slope=s, se=se, spread=spread, err=max(se, spread) if se == se else float('inf'), rms=rms, nvar=len(variants),
                npts=int(len(x)), decades=float((hi - lo) / math.log(10)))


def fit_gamma(delta, rho, period=None):
    """gamma from rho = max over t of the central curvature measure ~ delta^(-2 gamma): (1/2) ln rho = -gamma ln delta."""
    x = np.log(np.asarray(delta, float))
    y = 0.5 * np.log(np.asarray(rho, float))
    out = slope_with_error(x, y, period)
    out["gamma"] = -out.pop("slope")
    return out


def fit_power(delta, q, period=None):
    """Exponent s of q ~ delta^s (the fade slope, or gamma from a horizon radius)."""
    x = np.log(np.asarray(delta, float))
    y = np.log(np.asarray(q, float))
    return slope_with_error(x, y, period)


def shrinking_prefix(t):
    """Extremum times up to the turnaround: the gaps of a self-similar approach to T* shrink, and the first gap that
    grows ends the sequence."""
    t = list(t)
    keep = t[:2]
    for k in range(2, len(t)):
        if t[k] - t[k - 1] >= t[k - 1] - t[k - 2]:
            break
        keep.append(t[k])
    return keep


def delta_triples(t, factor=2.0):
    """Delta_k = -factor ln[(t[k+2]-t[k+1]) / (t[k+1]-t[k])] over successive extrema. factor 2: two extrema per echo."""
    return [-factor * math.log((t[k + 2] - t[k + 1]) / (t[k + 1] - t[k])) for k in range(len(t) - 2)]


def delta_cld(t, factor=2.0):
    """The rule of choptuik-large-d (mean of triples 2 and 3, counted from 1), applied to the shrinking prefix.
    Returns (Delta, Delta_2, Delta_3) or None with fewer than five extrema."""
    t = shrinking_prefix(t)
    if len(t) < 5:
        return None
    d = delta_triples(t, factor)
    return 0.5 * (d[1] + d[2]), d[1], d[2]


def load(path):
    cfg, evals, result = None, [], None
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            rec = json.loads(line)
            if rec["kind"] == "cfg":
                cfg = rec
            elif rec["kind"] == "eval":
                evals.append(rec)
            elif rec["kind"] == "result":
                result = rec
    return cfg, evals, result


def ladder_points(evals, pstar, dx):
    """Subcritical and supercritical ladder runs with delta, and the resolved subsets."""
    sub, sup = [], []
    for e in evals:
        if e["stage"] != "ladder":
            continue
        d = abs(e["p"] - pstar) / pstar
        if e["p"] < pstar and e["status"] == 0:
            sub.append((d, e))
        elif e["p"] > pstar and e["status"] in (1, 2):
            sup.append((d, e))
    sub.sort(key=lambda z: z[0], reverse=True)
    sup.sort(key=lambda z: z[0], reverse=True)
    return sub, sup


def hz_at(e, thr):
    """The horizon diagnostics of run e at the sphere where max m first reached thr (None when it did not)."""
    for h in e["hz"]:
        if h is not None and abs(h["thr"] - thr) < 1e-12:
            return h
    return None


def summarize(path, ref_n=2, thr=0.99):
    cfg, evals, result = load(path)
    c = cfg["cfg"]
    dx = c["dx"]
    ref = REF[ref_n]
    ps = result["pstar"]
    sub, sup = ladder_points(evals, ps, dx)
    out = dict(path=path, B=cfg["B"], dx=dx, Lg=c["Lg"], n=c["n"], pstar=ps, bracket=[result["lo"], result["hi"]],
               evals=len(evals), misclassified=result.get("misclassified"))
    # curvature, subcritical
    ds = np.array([d for d, e in sub])
    rho = np.array([e["rho_max"] for d, e in sub])
    res_ok = (rho > 0) & (1.0 / np.sqrt(np.where(rho > 0, rho, 1.0)) >= KAPPA_LC * dx) & (ds <= DELTA_TOP)
    out["curv_n_resolved"] = int(res_ok.sum())
    out["curv_decades"] = float(np.log10(ds[res_ok].max() / ds[res_ok].min())) if res_ok.sum() > 1 else 0.0
    Delta_meas = None
    # Delta from the extrema of the closest runs on each side
    dres = []
    for side, pts in (("sub", sub), ("sup", sup)):
        for d, e in sorted(pts, key=lambda z: z[0])[:3]:
            r = delta_cld([x[0] for x in e["ext"]])
            if r:
                dres.append((side, d, r[0], r[1], r[2], len(e["ext"])))
    out["Delta_runs"] = dres
    if dres:
        vals = [z[2] for z in dres]
        Delta_meas = float(np.mean(vals))
        out["Delta"] = Delta_meas
        out["Delta_spread"] = float(max(vals) - min(vals))
        out["Delta_triple_halfrange"] = float(np.mean([abs(z[3] - z[4]) / 2 for z in dres]))
    gam_for_period = ref["gamma"]
    period = (Delta_meas if Delta_meas else ref["Delta"]) / gam_for_period
    if res_ok.sum() >= 4:
        g_plain = fit_gamma(ds[res_ok], rho[res_ok])
        g_per = fit_gamma(ds[res_ok], rho[res_ok], period)
        out["gamma_curv_plain"] = g_plain
        out["gamma_curv_periodic"] = g_per
    # supercritical horizon fits
    du = np.array([d for d, e in sup])
    hz = [hz_at(e, thr) for d, e in sup]
    have = np.array([h is not None for h in hz])
    if have.any():
        Rh = np.array([h["Rh"] if h else np.nan for h in hz])
        okh = have & (Rh >= KAPPA_RH * dx) & (du <= DELTA_TOP)
        out["hz_n_resolved"] = int(okh.sum())
        out["hz_decades"] = float(np.log10(du[okh].max() / du[okh].min())) if okh.sum() > 1 else 0.0
        if okh.sum() >= 4:
            ratio = np.array([h["ratio"] if h else np.nan for h in hz])
            rpsi = np.array([h["ratio_psi"] if h else np.nan for h in hz])
            tb = np.array([h["tb"] if h else np.nan for h in hz])
            out["gamma_Rh"] = fit_power(du[okh], Rh[okh], period)
            out["fade_raw"] = fit_power(du[okh], ratio[okh], period) if (ratio[okh] > 0).all() else None
            out["fade_psi"] = fit_power(du[okh], rpsi[okh], period) if (rpsi[okh] > 0).all() else None
            out["tb_first_last"] = [float(tb[okh][np.argmax(du[okh])]), float(tb[okh][np.argmin(du[okh])])]
            out["ratio_first_last"] = [float(ratio[okh][np.argmax(du[okh])]), float(ratio[okh][np.argmin(du[okh])])]
            out["tpp_signs"] = sorted({int(np.sign(h["tpp"])) for h, k in zip(hz, okh) if k and h})
    # T++ over every collapsing run in the file, every threshold
    signs = {}
    for e in evals:
        if e["status"] in (1, 2):
            for h in e["hz"]:
                if h:
                    signs.setdefault(h["thr"], set()).add(int(np.sign(h["tpp"])))
    out["tpp_signs_all"] = {str(k): sorted(v) for k, v in signs.items()}
    return out


def main():
    paths = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    ref_n = int(opts.get("ref", 2))
    allres = [summarize(p, ref_n, float(opts.get("thr", 0.99))) for p in paths]
    for r in allres:
        print(json.dumps(r, indent=1, default=float))
    if "json" in opts:
        with open(opts["json"], "w") as f:
            json.dump(allres, f, indent=1, default=float)


if __name__ == "__main__":
    main()
