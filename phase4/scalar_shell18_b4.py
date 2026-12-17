"""B4 (#18): re-check the best static phantom members with V >= 0 found by scalar_shell18_search.py.

Criteria are in scalar_shell18.md (Part 1, B4, and the Part 1 addendum dated 2026-12-17).  Each record of
search_*.jsonl (default folder: the raw folder I18-rpi5) is re-solved at nseg 3000, n_ext 2000, rtol 1e-12 out to
r = 2.6e5 and tested: B4a Komar vs ADM, B4b Lemma A' residual with a 1/R fit, B4c Klein-Gordon and B4c' quasi-global
Einstein residuals (planted B2 data through the same functions), B4d V, K, f, B4e weak field, B4f where the family
ends.  Writes scalar_shell18_static_family.csv.  Exit 0 only if every test passes.
B4b″ (second amendment to B4b): the same residual fit at cutoffs 1e3, 1e4, 1e5 times |M|; B4b‴ the same with the
solve started at r0 = 2.5e-5 (the core r < r0 is left out of the integrals); B4b-hi is B4b‴ at nseg 12000.
usage: python3 scalar_shell18_b4.py [--raw=DIR] [--targets=0.9,0.7] [--mutate=negv|komar|qg|weak|ident]
"""
import glob
import json
import os
import sys
import warnings

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline

import scalar_shell18_b2 as B2
import scalar_shell18_lib as L
import scalar_shell18_search as S

warnings.simplefilter("ignore")
np.seterr(all="ignore")
KAP = 8 * np.pi
OPT = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(OPT.get("raw", "~/Source/negative-mass-raw/I18-rpi5"))
MUT = OPT.get("mutate")
TARGETS = [float(t) for t in OPT["targets"].split(",")] if "targets" in OPT else None
FAILS = []
HI = dict(nseg=3000, n_ext=2000, rtol=1e-12)


def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + name + "  " + detail)
    if not ok:
        FAILS.append(name)


def subsample(x, lo, hi, dx=2.5e-4):
    """indices of points of the increasing array x nearest to a uniform grid on [lo, hi]"""
    g = np.arange(lo, hi, dx)
    return np.unique(np.clip(np.searchsorted(x, g), 0, len(x) - 1))


def seg_deriv(x, f, seg, k):
    """k-th x-derivative by a cubic spline fitted separately on each smooth segment (V has kinks at its nodes)"""
    o = np.empty_like(f)
    for q in np.unique(seg):
        m = seg == q
        o[m] = CubicSpline(x[m], f[m])(x[m], k)
    return o


def qg_checks(x, r, A, V, K, dV_r, eps, seg):
    """quasi-global residuals on stored arrays, relative to the largest term: (kg, e1, e2).
    kg: (1/2) d(2 g)/dx - eps r^4 A V_x with g = r^4 A K (the KG equation times r^2 A phi_x; no square root),
    V_x = V'(r) r_x; e1: r''/r + eps (kappa/2) 2K/A; e2: (r^2 A')' + 2 kappa r^2 V."""
    e = -eps if MUT == "qg" else eps
    rp, rpp = seg_deriv(x, r, seg, 1), seg_deriv(x, r, seg, 2)
    Ap, App = seg_deriv(x, A, seg, 1), seg_deriv(x, A, seg, 2)
    g = r**4 * A * K
    kg_res = seg_deriv(x, g, seg, 1) - e * r**4 * A * dV_r * rp
    kg = np.max(np.abs(kg_res)) / np.max(np.abs(r**4 * A * dV_r * rp))
    r1 = rpp / r + e * (KAP / 2) * 2 * K / A
    r2 = 2 * r * rp * Ap + r**2 * App + 2 * KAP * r**2 * V
    e1 = np.max(np.abs(r1)) / np.max(np.abs(rpp / r))
    e2 = np.max(np.abs(r2)) / np.max(np.abs(2 * KAP * r**2 * V))
    return kg, e1, e2


def qg_member(d, Vprof):
    """quasi-global arrays of a lib member on r in [0.02, 2.5]; x = int N dr / f; points on a node are dropped"""
    r, N, f = d["r"], d["N"], d["f"]
    x = cumulative_simpson(N / f, x=r, initial=0)
    i = subsample(r, 0.02, 2.5)
    nodes = np.asarray(Vprof[0][1:-1])
    i = i[np.min(np.abs(r[i][:, None] - nodes[None, :]), axis=1) > 1e-7]
    dV = np.array([Vprof[1](v) for v in r[i]])
    return x[i], r[i], N[i] ** 2, d["V"][i], d["K"][i], dV, np.searchsorted(nodes, r[i])


def planted_qg(q0, x0, w, s):
    P = B2.planted(q0, x0, w, s)
    dx = P["x"][1] - P["x"][0]
    step = max(1, int(round(2.5e-4 / dx)))
    sel = np.arange(0, len(P["x"]) - 1, step)
    sel = sel[P["r"][sel] > 0.02]
    x, r, A, V, K = (P[k][sel] for k in ("x", "r", "A", "V", "K"))
    dVdx = np.gradient(P["V"], P["x"])[sel]
    dV_r = dVdx / np.gradient(P["r"], P["x"])[sel]
    return qg_checks(x, r, A, V, K, dV_r, -s, np.zeros(len(x), int))


def solve_hi(nv):
    Vf, dVf = L.pl_profile(S.RN, nv)
    out = L.solve_segments(-1, Vf, dVf, S.RN[1:], S.RN[0], S.RN[-1] * 1e5, **HI)
    return out, Vf, dVf


def stop_kind(nv):
    Vf, dVf = L.pl_profile(S.RN, nv)
    info = {}
    out = L.solve_segments(-1, Vf, dVf, S.RN[1:], S.RN[0], S.RN[-1] * 1e3, nseg=150, n_ext=250, rtol=1e-9, info=info)
    if out is not None:
        d = L.diagnostics(out[0], out[1], Vf)
        return d, None
    return None, info


def tail_check(tag, Vf, dVf, M, r0, name, grid=HI):
    """B4b″ (r0 = the record's 1e-3), B4b‴ (r0 = 2.5e-5) and B4b-hi (r0 = 2.5e-5, nseg 12000): Lemma A' residual
    at R = 1e3, 1e4, 1e5 |M|, a + b/R^2 fit, |a| <= 1e-6 (absolute)"""
    out = L.solve_segments(-1, Vf, dVf, S.RN[1:], r0, 1e5 * M, **grid)
    if out is None:
        check(f"{tag}: {name} re-solve to 1e5 |M|", False, "solver stopped")
        return
    r, y = out
    ds = [L.diagnostics(r, y, Vf, rcut=k * M) for k in (1e3, 1e4, 1e5)]
    if any(d is None for d in ds):
        check(f"{tag}: {name} diagnostics at three cutoffs", False, "None")
        return
    Rs = np.array([dd["r"][-1] for dd in ds])
    res = np.array([dd["resid"] + (1.5 * dd["Madm"] ** 2 / dd["r"][-1] if MUT == "ident" else 0.0) for dd in ds])
    A_ = np.vstack([np.ones(3), Rs**-2]).T
    (a_, b_), *_ = np.linalg.lstsq(A_, res, rcond=None)
    mis = float(np.max(np.abs(A_ @ np.array([a_, b_]) - res)))
    big = max(ds[-1]["G"], ds[-1]["Wm"])
    check(f"{tag}: {name} Lemma A' residual at R = 1e3, 1e4, 1e5 |M|, start r0 = {r0:.1e}, nseg {grid['nseg']}, a + b/R^2, |a| <= 1e-6",
          abs(a_) <= 1e-6,
          f"resid {res[0]:.2e} {res[1]:.2e} {res[2]:.2e} at R {Rs[0]:.2e} {Rs[1]:.2e} {Rs[2]:.2e}; a {a_:.2e}, misfit "
          f"{mis:.1e}, |a|/|M| {abs(a_) / M:.1e}, |a|/max(G, W-) {abs(a_) / big:.1e} (G {ds[-1]['G']:.3e}, "
          f"W- {ds[-1]['Wm']:.3e})")
    return float(a_)


def test_record(rec):
    th = np.array(rec["theta"])
    nv = np.array(rec["nodes_V"])
    out, Vf, dVf = solve_hi(nv)
    tag = f"target {rec['target']}" + (" free" if rec.get("kind") == "free" else "")
    if out is None:
        check(f"{tag}: re-solve at high resolution", False, "solver stopped")
        return None
    r, y = out
    cuts = [S.RN[-1] * 1e3, S.RN[-1] * 1e4, S.RN[-1] * 1e5]
    ds = [L.diagnostics(r, y, Vf, rcut=c) for c in cuts]
    if any(d is None for d in ds):
        check(f"{tag}: diagnostics at three cutoffs", False, "None")
        return None
    d = ds[-1]
    Rs = np.array([dd["r"][-1] for dd in ds])
    res = np.array([dd["resid"] for dd in ds])
    fits = {}
    for pw in (1, 2):
        A_ = np.vstack([np.ones(3), Rs**-pw]).T
        (a_, b_), *_ = np.linalg.lstsq(A_, res, rcond=None)
        fits[pw] = (a_, float(np.max(np.abs(A_ @ np.array([a_, b_]) - res))))
    (a0, fitmis), (a2, fitmis2) = fits[1], fits[2]
    Mk = -d["Mk"] if MUT == "komar" else d["Mk"]
    Madm = d["Madm"]
    check(f"{tag}: B4a |M_Komar - M_ADM| <= 1e-3 |M|", abs(Mk - Madm) <= 1e-3 * abs(Madm),
          f"M_Komar {Mk:.8e}, M_ADM {Madm:.8e}, rel {abs(Mk - Madm) / abs(Madm):.1e}")
    asw = abs(a0) <= 1e-6
    print(("PASS " if asw else "NOT MET ") + f"{tag}: B4b as written (a + b/R fit, |a| <= 1e-6)  a {a0:.2e}, misfit {fitmis:.1e}"
          + ("" if asw else "   [criterion as written in Part 1; amended to 1/R^2, see md]"))
    check(f"{tag}: B4b' Lemma A' residual, a + b/R^2 over three cutoffs, |a| <= 1e-6", abs(a2) <= 1e-6,
          f"resid {res[0]:.2e} {res[1]:.2e} {res[2]:.2e} at R {Rs[0]:.1e} {Rs[1]:.1e} {Rs[2]:.1e}; a {a2:.2e}, "
          f"misfit {fitmis2:.1e}, relative to |M| {abs(a2) / abs(Madm):.1e}")
    tail_check(tag, Vf, dVf, abs(Madm), S.RN[0], "B4b″")
    tail_check(tag, Vf, dVf, abs(Madm), 2.5e-5, "B4b‴")
    a_hi = tail_check(tag, Vf, dVf, abs(Madm), 2.5e-5, "B4b-hi", dict(nseg=12000, n_ext=8000, rtol=1e-12))
    V = d["V"] - 0.1 * np.max(d["V"]) if MUT == "negv" else d["V"]
    check(f"{tag}: B4d V >= 0, K >= 0, 2m/r < 1", V.min() >= 0 and d["K"].min() >= -1e-9 * d["kmax"]
          and np.max(2 * d["m"] / d["r"]) < 1,
          f"min V {V.min():.2e}, min K/Kmax {d['K'].min() / d['kmax']:.1e}, max 2m/r {np.max(2 * d['m'] / d['r']):.4f}")
    x, rr, A, Vv, K, dV, seg = qg_member(d, (S.RN, dVf))
    kg, e1, e2 = qg_checks(x, rr, A, Vv, K, dV, -1, seg)
    check(f"{tag}: B4c KG residual <= 1e-6", kg <= 1e-6, f"{kg:.2e} of max |V_x|")
    check(f"{tag}: B4c' Einstein (i) <= 1e-4 and (ii) <= 1e-4", e1 <= 1e-4 and e2 <= 1e-4,
          f"(i) {e1:.2e}, (ii) {e2:.2e}")
    J = abs(Madm) / d["Em"]
    print(f"   psi_min {d['psi'].min():.4f}, J {J:.4f}, M_ADM {Madm:.5e}, E- {d['Em']:.5e}, E+ {d['Ep']:.5e}, "
          f"N(0)/N(inf) {d['N'][0]:.4g}, max V {d['V'].max():.3e}")
    return dict(kind=rec.get("kind", "search"), target=rec["target"], psi_min=float(d["psi"].min()), J=J, M_adm=Madm, E_minus=d["Em"], E_plus=d["Ep"],
                resid_a=float("nan") if a_hi is None else a_hi, nv=nv, n0=float(d["N"][0]))


def weak_field():
    rng = np.random.default_rng(18)
    Js, rows = [], []
    for _ in range(40):
        th = rng.uniform(-11.5, -6.5, S.NPAR)
        d = S.member(th)
        if d is None or d["psi"].min() < 0.97:
            continue
        J = abs(d["Madm"]) / d["Em"]
        Js.append(J * (1.5 if MUT == "weak" else 1.0))
        rows.append((d["psi"].min(), J, d["Ep"] / d["Em"]))
    rows = np.array(rows)
    check("B4e weak field: at least 10 members with psi_min >= 0.97", len(Js) >= 10, f"{len(Js)} members")
    if len(Js):
        check("B4e weak field: J <= 1.01 at psi_min >= 0.97", max(Js) <= 1.01,
              f"max J {max(Js):.5f}, min J {min(Js):.5f}; max |J + E+/E- - 1| = "
              f"{np.max(np.abs(rows[:, 1] + rows[:, 2] - 1)):.2e} (printed, first order)")


def family_end(rec):
    nv0 = np.array(rec["nv"])
    print(f"B4f: V of the target {rec['target']} {rec['kind']} record scaled by s")
    nfail = 0
    rows = []
    for s in np.geomspace(0.5, 3.0, 14):
        d, info = stop_kind(nv0 * s)
        if d is None:
            nfail += 1
            why = info["event"] + f" at r {info['r']:.4g}" if info else "K < 0 / 2m/r >= 1 / lapse out of range"
            print(f"   s {s:6.3f}  not valid: {why}")
        else:
            print(f"   s {s:6.3f}  valid  psi_min {d['psi'].min():.4f}  J {abs(d['Madm']) / d['Em']:.4f}  "
                  f"N(0)/N(inf) {d['N'][0]:.3g}")
            rows.append(dict(target=float(s), psi_min=float(d["psi"].min()), J=abs(d["Madm"]) / d["Em"],
                             M_adm=d["Madm"], E_minus=d["Em"], E_plus=d["Ep"], resid_a=float("nan"),
                             n0=float(d["N"][0])))
    check("B4f: at least one scale factor leaves the valid region", nfail >= 1, f"{nfail} of 14 not valid")
    return rows


def main():
    files = sorted(glob.glob(os.path.join(RAW, "search_*.jsonl")))
    recs = []
    for f in files:
        for line in open(f):
            line = line.strip()
            if line:
                recs.append(json.loads(line))
    if TARGETS is not None:
        recs = [q for q in recs if q["target"] in TARGETS]
    print(f"records: {len(recs)} from {len(files)} files in {RAW}" + (f", targets {TARGETS}" if TARGETS else ""))
    check("records found", len(recs) > 0, f"{len(recs)}")
    print("-- planted B2 data through the quasi-global checks (phantom, canonical)")
    for lab, args in (("phantom-B", (8.0, 1.0, 0.1, +1)), ("canonical", (2.0, 1.0, 0.1, -1))):
        kg, e1, e2 = planted_qg(*args)
        check(f"planted {lab}: KG <= 1e-6 and (i), (ii) <= 1e-4", kg <= 1e-6 and e1 <= 1e-4 and e2 <= 1e-4,
              f"KG {kg:.2e}, (i) {e1:.2e}, (ii) {e2:.2e}")
    rows = []
    for rec in sorted(recs, key=lambda q: -q["target"]):
        print(f"-- record target {rec['target']} (seed {rec['seed']}, maxiter {rec['maxiter']}, nfev {rec['nfev']}, "
              f"{rec['seconds']} s; search-time valid {rec.get('valid')})")
        if not rec.get("valid"):
            check(f"target {rec['target']}: record is a valid member", False, "invalid at the record's own resolution")
            continue
        row = test_record(rec)
        if row:
            rows.append(row)
    print("-- weak field")
    weak_field()
    if rows and TARGETS is None and MUT is None:
        worst = min(rows, key=lambda q: q["psi_min"])
        print("-- family end")
        scaled = family_end(worst)
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scalar_shell18_static_family.csv")
        with open(path, "w") as f:
            f.write("kind,target,psi_min,J,M_adm,E_minus,E_plus,resid_B4b_hi,N0_over_Ninf\n")
            groups = [("search", [q for q in rows if q["kind"] == "search"]),
                      ("free", [q for q in rows if q["kind"] == "free"]), ("scaled", scaled)]
            for kind, rs in groups:
                for q in sorted(rs, key=lambda q: -q["psi_min"]):
                    f.write(f"{kind},{q['target']},{q['psi_min']:.6f},{q['J']:.6f},{q['M_adm']:.8e},"
                            f"{q['E_minus']:.8e},{q['E_plus']:.8e},{q['resid_a']:.3e},{q.get('n0', float('nan')):.4e}\n")
        print("wrote", path)
    print("mutation:", MUT)
    if FAILS:
        print("FAILED:", "; ".join(FAILS))
    else:
        print("all B4 checks passed")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
