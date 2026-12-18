"""Finite-D comparison for merge_limit.md (sections 5 and 6): is eps2*(D - 2)^2 = E + c1 u + c2 u^2 + ... (u = 1/(D - 2))
with E = 1 (the derived limit) consistent with the measured merge points, and are wrong limits excluded?

    python3 merge_fit.py [--mutate=plantE|wrongE]

Data. Old readings: charged_merge.py's quadratic reading of charged_complex_D{4,6,8,10,14,20}_regen.csv, error
|quadratic - linear| (at least 1e-6) in eps2*. New readings: the quartic reading of merge_roots_merge.log, error the
spread |quartic - cubic| (at least 1e-9 eps2*, the tolerance of merge_roots.py's planted test). Each reading is one row,
with sigma = error * (D - 2)^2 in the fitted variable e_task = eps2* (D - 2)^2.

Checks (criteria as written in merge_limit.md section 5):
  P   planted truth, through the same functions: synthetic rows at the real D's and sigmas from E = 1, c = (-1, 1.3, -2,
      3, -4, 5), Gaussian noise of one sigma, 40 draws. R4 must pass in at least 36 draws; each control limit (0.99, 1.01,
      1.0025) must be excluded (R5) in at least 36 draws.
  R2  new readings at D = 10 and 20 against the old quadratic readings: |difference| <= max(2 new spread, 2 old
      |quad - lin|, 1e-6) in eps2*.
  R3  merge_roots_pairs.csv, e = 0.3, 0.5, 0.7: r = What^2 - N1 w0 - w1 (w0 = 1 -+ sqrt(1 - e), w1 from
      merge_scaled.log) falls in size with D = 10, 20, 30, 40, 60 on each branch, and N1 r at D = 40 and 60 agree within 30 %.
  R4  window A (D >= 10) and window B (D >= 20), E = 1 fixed, K = 2 up to the largest K with 2 degrees of freedom: at
      least one (window, K) has max |residual| / sigma <= 3.
  R5  in each window, at its smallest K that passes R4, the same fit with E = 0.99, 1.01 and 1.0025 has max |residual| /
      sigma > 3.
  R6  at the same cases, c1 = -1 within 2 standard errors (formal errors times max(1, sqrt(chi2/dof))).
  R3a a real pair exists at (D, e) exactly when e is below ErmN1 = eps2*(D) (D - 3)^2 read at the same D (list of the 20
      grid points; absent points must be observed in a log, not just not run).
Amendment 2, made after the pairs run at D = 10, e = 0.7 reported no real pair (the merge value there is 0.675) and
before the pairs outputs at D = 20 and D = 30, e = 0.9 were read: R3 is read on the points that exist, and R3a is added.
Amendment, made after the first new reading (D = 10, spread 7e-13) and before any fit of real rows: R4 was first
declared with K <= 4 (window A) and K <= 3 (window B). At a sigma of 1e-9 eps2* the truncation c5 u^5 (3e-5 at D = 10)
cannot be absorbed by K <= 4, whatever E is, so K runs to the largest with 2 degrees of freedom, and R5, R6 are read at
the smallest passing K (most constraint) in each window. The first form is still computed and printed as R4-first; it
is superseded and does not set the exit code.
Also printed, not a check: the free-E fits.
Post hoc block, added after R4 failed on the real rows (the cause: the readings move by up to 2.8e-8 relative when the
stage-2 points move, ten times their cubic-quartic spread at D = 80): the same P, R4, R5, R6 code is run again with the
reading error of every new row raised to that largest move (merge_roots_repeat.log, --scale2 repeats). Its check names
carry "post hoc". It does not replace the declared R4, which stays FAIL.

--mutate=plantE draws the planted data from E = 1.01 and fits them with E = 1; P must then fail. --mutate=wrongE
takes E = 1.01 as the derived limit for R4 to R6; R4 must then fail. Either exits 1.
"""
import csv
import math
import os
import re
import sys
from collections import defaultdict

import numpy as np

OLD_D = (4, 6, 8, 10, 14, 20)
LIMITS = (0.99, 1.01, 1.0025)
NSIG = 3.0
mut = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
if mut not in (None, "plantE", "wrongE") or [a for a in sys.argv[1:] if not a.startswith("--mutate=")]:
    sys.exit("usage: merge_fit.py [--mutate=plantE|wrongE]")
RAW = os.path.dirname(os.path.abspath(__file__)) + "/"
E_DERIVED = 1.01 if mut == "wrongE" else 1.0
FAILS = []


def check(name, ok, detail=""):
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}", flush=True)
    if not ok:
        FAILS.append(name)


def old_rows():
    import charged_merge as cm
    rows = []
    for D in OLD_D:
        _, pts = cm.d_of(f"charged_complex_D{D}_regen.csv")
        q, l, _ = cm.merge(pts)
        rows.append(dict(D=D, src="old", eps2=q, err=max(abs(q - l), 1e-6)))
    return rows


def new_rows(path):
    rows = []
    try:
        lines = open(path).read().splitlines()
    except FileNotFoundError:
        return rows
    pat = re.compile(r"^D = (\d+): eps2\* = (\S+) \(quartic\), (\S+) \(cubic\), spread (\S+);")
    for ln in lines:
        m = pat.match(ln)
        if m:
            D, q, c = int(m.group(1)), float(m.group(2)), float(m.group(3))
            rows.append(dict(D=D, src="new", eps2=q, err=max(abs(q - c), 1e-9 * q)))
    return rows


def finish(rows):
    for r in rows:
        r["u"] = 1.0 / (r["D"] - 2)
        r["y"] = r["eps2"] * (r["D"] - 2) ** 2
        r["sig"] = r["err"] * (r["D"] - 2) ** 2
    return rows


def wls(u, y, sig, K, E=None):
    """y = E + sum_{j=1..K} c_j u^j with E fixed (given) or free; returns coefficients, formal errors, chi2, dof,
    residuals / sigma"""
    cols = [u ** j for j in range(1, K + 1)]
    free = E is None
    if free:
        cols = [np.ones_like(u)] + cols
    A = np.array(cols).T / sig[:, None]
    b = (y if free else y - E) / sig
    scale = np.sqrt((A ** 2).sum(axis=0))
    coef, *_ = np.linalg.lstsq(A / scale, b, rcond=None)
    cov = np.linalg.inv((A / scale).T @ (A / scale))
    coef = coef / scale
    err = np.sqrt(np.diag(cov)) / scale
    res = b - A @ coef
    dof = len(u) - A.shape[1]
    return coef, err, float((res ** 2).sum()), dof, res


WINDOWS = {"A": 10, "B": 20}
FIRST_KMAX = {"A": 4, "B": 3}


def assess(rows, E):
    """R4 to R6 for the limit E; returns a list of dicts for every (window, K) with at least 2 dof"""
    out = []
    for name, dmin in WINDOWS.items():
        sel = [r for r in rows if r["D"] >= dmin]
        u = np.array([r["u"] for r in sel])
        y = np.array([r["y"] for r in sel])
        s = np.array([r["sig"] for r in sel])
        for K in range(2, len(sel) - 1):
            coef, err, chi2, dof, res = wls(u, y, s, K, E)
            birge = max(1.0, math.sqrt(chi2 / dof))
            out.append(dict(win=name, K=K, n=len(sel), dof=dof, chi2=chi2, maxr=float(np.max(np.abs(res))),
                            c=coef, se=err * birge, ok=bool(np.max(np.abs(res)) <= NSIG)))
    return out


def minimal(cases):
    """per window the case with the smallest K that passes"""
    out = {}
    for x in cases:
        if x["ok"] and x["win"] not in out:
            out[x["win"]] = x
    return list(out.values())


def planted(rows, ntrial=40, seed=11):
    """synthetic rows at the real D's and sigmas, truth E_true with c = (-1, 1.3, -2, 3, -4, 5)"""
    E_true = 1.01 if mut == "plantE" else 1.0
    cs = (-1.0, 1.3, -2.0, 3.0, -4.0, 5.0)
    rng = np.random.default_rng(seed)
    n_pass = 0
    n_excl = {lim: 0 for lim in LIMITS}
    for _ in range(ntrial):
        syn = []
        for r in rows:
            u = r["u"]
            y = E_true + sum(c * u ** (j + 1) for j, c in enumerate(cs)) + r["sig"] * rng.standard_normal()
            syn.append(dict(r, y=y))
        a = assess(syn, 1.0)
        passing = minimal(a)
        n_pass += bool(passing)
        for lim in LIMITS:
            n_excl[lim] += bool(passing) and all(
                (not x2["ok"]) for x2 in assess(syn, lim) if any(x2["win"] == p["win"] and x2["K"] == p["K"] for p in passing))
    return E_true, ntrial, n_pass, n_excl


def w1_table():
    """w0, w1 on both branches from merge_scaled.log: {e: {'upper': (w0, w1), 'lower': (w0, w1)}}"""
    tab = defaultdict(dict)
    for ln in open(RAW + "merge_scaled.log"):
        p = ln.split()
        if len(p) == 4 and p[1] in ("upper", "lower"):
            tab[float(p[0])][p[1]] = (float(p[2]), float(p[3]))
    return tab


def presence_check(fitrows, present):
    """R3a: a real pair exists at (D, e = eps2 N1^2) exactly when e is below the merge value eps2*(D) N1^2 read at the
    same D; absent points are read from the 'need 2' lines of the logs"""
    new = {r["D"]: r for r in fitrows if r["src"] == "new"}
    absent = set()
    for fn in ("merge_roots_pairs.log", "merge_roots_pairs_extra.log"):
        try:
            text = open(RAW + fn).read()
        except FileNotFoundError:
            continue
        for m in re.finditer(r"^D = (\d+), eps2 = (\S+): 0 even roots in the scan", text, re.M):
            D = int(m.group(1))
            absent.add((D, round(float(m.group(2)) * (D - 3) ** 2, 6)))
    for D in PAIR_D:
        for e in PAIR_E:
            emerge = new[D]["eps2"] * (D - 3) ** 2 if D in new else None
            if emerge is None:
                continue
            want = e < emerge
            have = (D, e) in present
            seen_absent = (D, e) in absent
            check(f"R3a D = {D}, e = {e}: real pair {'present' if want else 'absent'} (merge value {emerge:.5f})",
                  have == want and (have or seen_absent),
                  "present" if have else ("absent, observed" if seen_absent else "not run"))


PAIR_D = (10, 20, 30, 40, 60)
PAIR_E = (0.3, 0.5, 0.7, 0.9)


def pairs_check(fitrows):
    try:
        rows = list(csv.reader(open(RAW + "merge_roots_pairs.csv")))
    except FileNotFoundError:
        print("R3: no merge_roots_pairs.csv, not run")
        return
    tab = w1_table()
    presence_check(fitrows, {(int(r[0]), float(r[1])) for r in rows})
    data = defaultdict(dict)
    for r in rows:
        D, e = int(r[0]), float(r[1])
        data[e][D] = sorted((float(r[3]) ** 2, float(r[4]) ** 2))
    for e in (0.3, 0.5, 0.7, 0.9):
        for bi, br in enumerate(("lower", "upper")):
            w0, w1 = tab[e][br]
            rs = {D: v[bi] - (D - 3) * w0 - w1 for D, v in sorted(data[e].items())}
            print(f"     e = {e} {br}: r = What^2 - N1 w0 - w1 " + ", ".join(f"D {D}: {r:+.5f} (N1 r {(D - 3) * r:+.4f})"
                                                                           for D, r in rs.items()))
            if e == 0.9:
                continue
            Ds = [D for D in (10, 20, 30, 40, 60) if D in rs]
            fall = all(abs(rs[a]) > abs(rs[b]) for a, b in zip(Ds, Ds[1:]))
            ok60 = 40 in rs and 60 in rs and 0.7 <= (57 * rs[60]) / (37 * rs[40]) <= 1.3
            check(f"R3 e = {e} {br}: |r| falls with D = {Ds} and N1 r agrees within 30 % at D = 40, 60", fall and ok60,
                  f"ratio {(57 * rs[60]) / (37 * rs[40]):.3f}" if 40 in rs and 60 in rs else "D = 40 or 60 missing")


def repeat_floor(rows):
    """largest relative move of the quartic reading when the stage-2 points move (merge_roots_repeat.log, repeats at
    D = 20 and 80 with --scale2 = 0.6 and 1.5), against the base reading at the same D"""
    base = {r["D"]: r["eps2"] for r in rows if r["src"] == "new"}
    try:
        text = open(RAW + "merge_roots_repeat.log").read()
    except FileNotFoundError:
        return 0.0, []
    moves = []
    for m in re.finditer(r"^D = (\d+): eps2\* = (\S+) \(quartic\)", text, re.M):
        D, x = int(m.group(1)), float(m.group(2))
        if D in base:
            moves.append((D, abs(x - base[D]) / base[D]))
    return max((v for _, v in moves), default=0.0), moves


def fit_checks(fitrows, tag):
    """P, R4, R5, R6 on the given rows; tag marks the post hoc pass"""
    E_true, nt, n_pass, n_excl = planted(fitrows)
    check(f"P{tag} planted truth E = {E_true} fitted with E = 1: R4 passes in at least 36 of {nt} draws", n_pass >= 36,
          f"{n_pass} of {nt}")
    for lim in LIMITS:
        check(f"P{tag} planted truth, control E = {lim} excluded in at least 36 of {nt} draws", n_excl[lim] >= 36,
              f"{n_excl[lim]} of {nt}")
    a = assess(fitrows, E_DERIVED)
    for x in a:
        print(f"     E = {E_DERIVED}: window {x['win']} K = {x['K']}: n = {x['n']}, dof {x['dof']}, chi2 {x['chi2']:.2f}, "
              f"max |r|/sigma {x['maxr']:.2f}, c1 = {x['c'][0]:+.4f} +- {x['se'][0]:.4f}, c2 = {x['c'][1]:+.4f} +- "
              f"{x['se'][1]:.4f}")
    anyok = [x for x in a if x["ok"]]
    passing = minimal(a)
    check(f"R4{tag} E = {E_DERIVED}: at least one (window, K) with max |r|/sigma <= {NSIG}", bool(anyok),
          "passing cases " + (", ".join(f"{x['win']}{x['K']}" for x in anyok) or "none"))
    if not tag:
        first = [x for x in a if x["ok"] and x["K"] <= FIRST_KMAX[x["win"]]]
        print(f"{'ok  ' if first else 'FAIL'} R4-first (K <= 4 in window A, K <= 3 in window B; superseded, not counted): "
              f"{', '.join(f'{x['win']}{x['K']}' for x in first) or 'none'}")
    for lim in LIMITS:
        b = {(x["win"], x["K"]): x for x in assess(fitrows, lim)}
        for x in passing:
            y = b[(x["win"], x["K"])]
            check(f"R5{tag} control E = {lim}, window {x['win']} K = {x['K']}", not y["ok"], f"max |r|/sigma {y['maxr']:.2f}")
    for x in passing:
        z = (x["c"][0] + 1) / x["se"][0]
        check(f"R6{tag} window {x['win']} K = {x['K']}: c1 = -1", abs(z) <= 2, f"c1 = {x['c'][0]:+.4f} +- {x['se'][0]:.4f}, "
              f"{z:+.2f} standard errors")
    print(f"free-E fits{tag} (information only):")
    for name, dmin in WINDOWS.items():
        sel = [r for r in fitrows if r["D"] >= dmin]
        u = np.array([r["u"] for r in sel])
        y = np.array([r["y"] for r in sel])
        s = np.array([r["sig"] for r in sel])
        for K in range(2, len(sel) - 2):
            c, se, chi2, dof, res = wls(u, y, s, K, None)
            birge = max(1.0, math.sqrt(chi2 / dof))
            print(f"     window {name} K = {K}: E = {c[0]:.6f} +- {se[0] * birge:.6f}, c1 = {c[1]:+.4f} +- {se[1] * birge:.4f}, "
                  f"chi2 {chi2:.2f} dof {dof}")


def main():
    rows = finish(old_rows() + new_rows(RAW + "merge_roots_merge.log"))
    print(f"merge_fit.py {'--mutate=' + mut if mut else ''}")
    print("rows (D, source, eps2*, error, e_task = eps2* (D - 2)^2, sigma):")
    for r in rows:
        print(f"     D {r['D']:3d} {r['src']}: eps2* = {r['eps2']:.10g} +- {r['err']:.2e}; e_task = {r['y']:.8f} +- "
              f"{r['sig']:.2e}; (e_task - 1 + u)/u^2 = {(r['y'] - 1 + r['u']) / r['u'] ** 2:+.4f}")
    newD = {r["D"] for r in rows if r["src"] == "new"}
    fitrows = [r for r in rows if r["src"] == "new" or r["D"] not in newD]
    print(f"fit rows: {', '.join(f'{r['D']}{r['src'][0]}' for r in fitrows)} (an old reading is left out of the fits "
          f"where a new one exists at the same D; R2 compares the two)")
    old = {r["D"]: r for r in rows if r["src"] == "old"}
    for r in rows:
        if r["src"] == "new" and r["D"] in old:
            tol = max(2 * r["err"], 2 * old[r["D"]]["err"], 1e-6)
            diff = r["eps2"] - old[r["D"]]["eps2"]
            check(f"R2 D = {r['D']}: new reading against the old quadratic reading", abs(diff) <= tol,
                  f"difference {diff:+.2e}, limit {tol:.2e}")
    pairs_check(fitrows)
    fit_checks(fitrows, "")
    floor, moves = repeat_floor(rows)
    print("POST HOC (not declared in advance; the declared R4 above stands as it is): the reading error of a new row is "
          "raised to the largest move seen when the stage-2 points move")
    print("     repeat readings: " + (", ".join(f"D {D}: {v:.2e}" for D, v in moves) or "none") + f"; floor {floor:.2e} "
          "relative, applied to every new row")
    post = [dict(r, sig=max(r["sig"], floor * r["y"]) if r["src"] == "new" else r["sig"]) for r in fitrows]
    fit_checks(post, " post hoc")
    print("PASS" if not FAILS else "FAIL: " + "; ".join(FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
