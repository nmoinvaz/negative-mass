#!/usr/bin/env python
"""Synthetic test: can faster ghost-sector modes pull a peak-equalizing fit of the D = 5 rate down? (#37)

Design and pass rules: d5_faster_modes.md (committed before this script ran).

    d5_faster_modes.py checks [--mutate=NAME]    C1-C4, P1, P2, Z; exit 1 if any fails
    d5_faster_modes.py mutations                 every --mutate must fire its check; exit 1 if one does not
    d5_faster_modes.py run --out FILE.jsonl      checks first, then the grid, then the tables
    d5_faster_modes.py report FILE.jsonl         tables and verdict from a jsonl
    d5_faster_modes.py scan --out FILE.jsonl     post hoc finer amplitude axis for the phase mean (not in the verdict)
"""

import argparse
import collections
import itertools
import json
import math
import os
import subprocess
import sys

import numpy as np
from scipy.optimize import brentq, minimize_scalar

MU1 = -0.4430361582119213          # ghost_mu.jsonl line 1
MU2 = -0.9499683487864483          # modecount_test_axis.jsonl line 1
DELTA = 3.2217019446180597         # ghost_mu.jsonl line 1
OMEGA_FILE = 1.9502689619304534    # ghost_mu.jsonl line 1
OMEGA = 2 * math.pi / DELTA
TAU_REF = -2.0
H = 0.005
BRACKET = (-0.60, -0.30)
WIN_LO, WIN_HI = -0.450, -0.446    # MGM26 line 1236
GAP = MU1 - WIN_HI                 # 0.002964: the shift that reaches the window edge
TOL = 1e-5

WINDOWS = {"W1": (-2.0, 13.5), "W2": (0.0, 13.5), "W3": (2.0, 13.5)}
READINGS = ["R1", "R2", "R3", "R4", "R5", "R6"]
R0_GRID = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0]
R0_CONTEXT = 3.0
PHASES = [k * math.pi / 4 for k in range(8)]
FAMILIES = {"A": ("S-A", "E-A"), "B": ("S-B", "E-B")}   # (odd shape, even shape)
M3_RATES = [-1.0, -1.2, -1.374303, -1.511039, -1.6]
# mode sets: name -> list of (mu, parity); parity "o" odd or "e" even
MODESETS = {"M2-F": [(MU2, "o")], "M2-N": [(MU2, "e")], "G": [(-0.70, "o")],
            "J": [(MU2, "o"), (-1.511039, "o")]}
for _m in M3_RATES:
    MODESETS["M3(%s)" % _m] = [(_m, "o")]
VERDICT_SETS = ["M2-F", "M2-N", "M3(-1.511039)", "J"]

MUTATE = None


# ---------------------------------------------------------------- shapes
def _raw(name, tau, phi):
    th = OMEGA * tau + phi
    if MUTATE == "plant_even" and name in ("S-A", "S-B"):
        return np.cos(2 * th)
    if name == "S-A":
        return np.cos(th)
    if name == "S-B":
        return np.cos(th) + 0.2 * np.cos(3 * th + 0.6)
    if name == "E-A":
        return np.cos(2 * th)
    if name == "E-B":
        return 0.5 + np.cos(2 * th) + 0.2 * np.cos(4 * th + 0.6)
    raise ValueError(name)


_NORM = {}


def norm(name):
    if name not in _NORM:
        t = np.linspace(0.0, DELTA, 400001)
        v = np.abs(_raw(name, t, 0.0))
        i = int(np.argmax(v))
        r = minimize_scalar(lambda x: -abs(_raw(name, x, 0.0)), bounds=(t[max(i - 1, 0)], t[min(i + 1, len(t) - 1)]),
                            method="bounded", options={"xatol": 1e-13})
        _NORM[name] = abs(_raw(name, r.x, 0.0))
    return _NORM[name]


def shape(name, tau, phi=0.0):
    return _raw(name, tau, phi) / norm(name)


# ---------------------------------------------------------------- signal
def fast_amp(mu_k, mu0, tau, r0):
    """amplitude of a faster mode relative to the slowest, r0 at TAU_REF"""
    d = (mu_k - mu0) if MUTATE != "fast_grows" else (mu0 - mu_k)
    return r0 * np.exp(d * (tau - TAU_REF))


def bracket(plant, tau):
    """g(tau) e^{-mu0 tau}: the slowest shape plus the faster modes; plant = dict(mu0, base, modes)"""
    out = shape(plant["base"], tau, 0.0)
    for m in plant["modes"]:
        r0 = m["r0"]
        if MUTATE == "amp_leak" and r0 == 0.0:
            r0 = 0.01
        out = out + fast_amp(m["mu"], plant["mu0"], tau, r0) * shape(m["shape"], tau, m["phi"])
    return out


# ---------------------------------------------------------------- readings
class Fit:
    """One plant on one window: the criterion functions of mu."""

    def __init__(self, plant, win):
        self.plant = plant
        self.ta, self.tb = win
        n = int(round((self.tb - self.ta) / H))
        self.t = self.ta + H * np.arange(n + 1)
        self.B0 = bracket(plant, self.t)
        dper = DELTA * (1.05 if MUTATE == "period_wrong" else 1.0)
        self.dper = dper
        self.nD = int(round((self.tb - dper - self.ta) / H))
        self.nH = int(round((self.tb - dper / 2 - self.ta) / H))
        self.BD = bracket(plant, self.t[: self.nD + 1] + dper)
        self.BH = bracket(plant, self.t[: self.nH + 1] + dper / 2)
        # R6: Gauss-Legendre nodes on the exact band edges
        half = DELTA / 2
        self.nb = int(math.floor((self.tb - self.ta) / half + 1e-12))
        x, w = np.polynomial.legendre.leggauss(64)
        lo = self.ta + half * np.arange(self.nb)[:, None]
        self.gt = lo + 0.5 * half * (x[None, :] + 1.0)
        self.gw = 0.5 * half * w[None, :]
        self.gB = bracket(plant, self.gt)

    def y(self, mu, t, B):
        s = (self.plant["mu0"] + mu) if MUTATE == "mu_sign" else (self.plant["mu0"] - mu)
        return np.exp(s * t) * B

    # peaks of |y|: interior local maxima, parabola-refined
    def peaks(self, mu):
        if MUTATE == "coarse_peaks":
            step = 20
            a = np.abs(self.y(mu, self.t, self.B0))[::step]
            tt = self.t[::step]
            i = np.where((a[1:-1] > a[:-2]) & (a[1:-1] >= a[2:]))[0] + 1
            return tt[i], a[i]
        a = np.abs(self.y(mu, self.t, self.B0))
        i = np.where((a[1:-1] > a[:-2]) & (a[1:-1] >= a[2:]))[0] + 1
        am, a0, ap = a[i - 1], a[i], a[i + 1]
        den = am - 2 * a0 + ap
        p = np.where(den != 0, 0.5 * (am - ap) / np.where(den != 0, den, 1.0), 0.0)
        return self.t[i] + p * H, a0 - 0.25 * (am - ap) * p

    def lnh(self, mu):
        tj, h = self.peaks(mu)
        return tj, np.log(h)

    def f_R1(self, mu):
        tj, lh = self.lnh(mu)
        return np.polyfit(tj, lh, 1)[0]

    def f_R2(self, mu):
        tj, lh = self.lnh(mu)
        if MUTATE == "r2_mid":
            return lh[len(lh) // 2] - lh[0]
        return lh[-1] - lh[0]

    def f_R3(self, mu):
        _, lh = self.lnh(mu)
        return lh.max() - lh.min()

    def _defect(self, mu, n, B, shift, sign):
        y0 = self.y(mu, self.t[: n + 1], self.B0[: n + 1])
        y1 = self.y(mu, self.t[: n + 1] + shift, B)
        return np.trapezoid((y1 + sign * y0) ** 2, dx=H) / np.trapezoid(y0 ** 2, dx=H)

    def f_R4(self, mu):
        return self._defect(mu, self.nD, self.BD, self.dper, -1.0)

    def f_R5(self, mu):
        return self._defect(mu, self.nH, self.BH, self.dper / 2, +1.0)

    def f_R6(self, mu):
        half = DELTA / 2
        y2 = self.y(mu, self.gt, self.gB) ** 2
        lr = 0.5 * np.log(np.sum(y2 * self.gw, axis=1) / half)
        cen = self.ta + (np.arange(self.nb) + 0.5) * half
        return np.polyfit(cen, lr, 1)[0]

    def solve(self, reading):
        lo, hi = BRACKET
        try:
            if reading in ("R1", "R2", "R6"):
                f = {"R1": self.f_R1, "R2": self.f_R2, "R6": self.f_R6}[reading]
                return brentq(f, lo, hi, xtol=1e-13, rtol=1e-13)
            f = {"R3": self.f_R3, "R4": self.f_R4, "R5": self.f_R5}[reading]
            return float(minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": 1e-12}).x)
        except ValueError:
            return float("nan")

    def npeaks(self, mu):
        return int(len(self.peaks(mu)[0]))


def plant_of(mu0, base, modes):
    return {"mu0": mu0, "base": base, "modes": modes}


# ---------------------------------------------------------------- the grid configuration
def config_plant(family, modeset, r0, k):
    odd, even = FAMILIES[family]
    modes = [{"mu": mu, "shape": odd if par == "o" else even, "phi": PHASES[k], "r0": r0}
             for mu, par in MODESETS[modeset]]
    return plant_of(MU1, odd, modes)


def fit_config(reading, wname, family, modeset, r0, k):
    fit = Fit(config_plant(family, modeset, r0, k), WINDOWS[wname])
    mu = fit.solve(reading)
    rec = {"reading": reading, "window": wname, "family": family, "modeset": modeset, "r0": r0, "k": k,
           "mu": mu, "dmu": mu - MU1}
    if reading in ("R1", "R2", "R3") and mu == mu:
        rec["npk"], rec["npk_ref"] = fit.npeaks(mu), fit.npeaks(MU1)
    return rec


# ---------------------------------------------------------------- checks
class Result:
    def __init__(self):
        self.fails = []
        self.n = {}

    def check(self, cid, ok, msg=""):
        self.n[cid] = self.n.get(cid, 0) + 1
        if not ok:
            self.fails.append(cid)
            print("FAIL %s %s" % (cid, msg))

    def summary(self):
        for cid in sorted(self.n):
            bad = self.fails.count(cid)
            print("%-3s %s  (%d cases, %d failed)" % (cid, "FAIL" if bad else "ok", self.n[cid], bad))


def extremum_times(base, ta, tb):
    """analytic extrema of |s| (separate code from the peak finder): sign changes of s' refined by brentq"""
    def ds(t):
        th = OMEGA * t
        if base == "S-A":
            return -OMEGA * np.sin(th)
        return -OMEGA * np.sin(th) - 0.6 * OMEGA * np.sin(3 * th + 0.6)

    def dds(t):
        th = OMEGA * t
        if base == "S-A":
            return -OMEGA ** 2 * np.cos(th)
        return -OMEGA ** 2 * np.cos(th) - 1.8 * OMEGA ** 2 * np.cos(3 * th + 0.6)

    def s(t):
        th = OMEGA * t
        return np.cos(th) if base == "S-A" else np.cos(th) + 0.2 * np.cos(3 * th + 0.6)

    g = np.arange(ta, tb + 1e-9, 0.01)
    d = ds(g)
    out = []
    for i in np.where(d[:-1] * d[1:] < 0)[0]:
        te = brentq(ds, g[i], g[i + 1], xtol=1e-14)
        if s(te) * dds(te) < 0 and ta + H < te < tb - H:
            out.append(te)
    return np.array(out)


def run_checks():
    res = Result()
    res.check("C0", abs(OMEGA - OMEGA_FILE) <= 1e-10, "omega %r vs file %r" % (OMEGA, OMEGA_FILE))

    # C3 parity and normalization
    t = np.linspace(-3, 11, 20001)
    for name in ("S-A", "S-B", "E-A", "E-B"):
        s0, s1 = shape(name, t), shape(name, t + DELTA / 2)
        sign = +1.0 if name.startswith("S") else -1.0
        res.check("C3", np.max(np.abs(s1 + sign * s0)) <= 1e-12, "%s parity defect %g" % (name, np.max(np.abs(s1 + sign * s0))))
        t2 = np.linspace(0, DELTA, 200001)
        res.check("C3", abs(np.max(np.abs(shape(name, t2))) - 1) <= 1e-9, "%s max|s| %g" % (name, np.max(np.abs(shape(name, t2)))))

    # C4 decay of the faster modes
    for mu_k in (MU2, -1.2, -1.511039, -0.70):
        ta, tb = WINDOWS["W1"]
        ratio = float(fast_amp(mu_k, MU1, tb, 0.3) / fast_amp(mu_k, MU1, ta, 0.3))
        want = math.exp((mu_k - MU1) * (tb - ta))
        res.check("C4", ratio < 1 and abs(ratio - want) <= 1e-12 * max(1.0, abs(want)), "mu_k %g ratio %g want %g" % (mu_k, ratio, want))

    # C1, C2 controls
    for mu0, cid in ((MU1, "C1"), (-0.448, "C2")):
        mu0_plant = -0.45 if (MUTATE == "plant_mu" and cid == "C1") else mu0
        for base in ("S-A", "S-B"):
            for w in WINDOWS:
                fit = Fit(plant_of(mu0_plant, base, []), WINDOWS[w])
                for r in READINGS:
                    mu = fit.solve(r)
                    err = mu - mu0
                    res.check(cid, bool(abs(err) <= TOL), "%s %s %s: mu_hat %.9f err %.2e" % (base, w, r, mu, err))

    # P1, P2 planted closed forms (separate code)
    for base, fam in (("S-A", "A"), ("S-B", "B")):
        ta, tb = WINDOWS["W1"]
        te = extremum_times(base, ta, tb)
        for r0 in (0.01, 0.03):
            modes = [{"mu": MU2, "shape": base, "phi": 0.0, "r0": r0}]
            fit = Fit(plant_of(MU1, base, modes), WINDOWS["W1"])
            rj = r0 * np.exp((MU2 - MU1) * (te - TAU_REF))
            lr = np.log1p(rj)
            slope = np.polyfit(te, lr, 1)[0]
            pred1 = MU1 + (-slope if MUTATE == "pred_sign" else slope)
            pred2 = MU1 + (lr[-1] - lr[0]) / (te[-1] - te[0])
            m1, m2 = fit.solve("R1"), fit.solve("R2")
            tol1, tol2 = 0.05 * abs(pred1 - MU1) + 1e-5, 0.05 * abs(pred2 - MU1) + 1e-5
            res.check("P1", bool(abs(m1 - pred1) <= tol1 and pred1 < MU1),
                      "%s r0 %g: R1 mu_hat %.8f pred %.8f tol %.1e" % (base, r0, m1, pred1, tol1))
            res.check("P2", bool(abs(m2 - pred2) <= tol2 and pred2 < MU1),
                      "%s r0 %g: R2 mu_hat %.8f pred %.8f tol %.1e" % (base, r0, m2, pred2, tol2))
            print("P  %s r0=%g  n_extrema %d  R1 %.8f (pred %.8f)  R2 %.8f (pred %.8f)" %
                  (base, r0, len(te), m1, pred1, m2, pred2))

    # Z zero-amplitude rows through the grid path
    for ms, fam, w, r in itertools.product(MODESETS, FAMILIES, WINDOWS, READINGS):
        if ms not in ("M2-F", "M2-N", "G", "J", "M3(-1.511039)"):
            continue
        rec = fit_config(r, w, fam, ms, 0.0, 3)
        res.check("Z", bool(abs(rec["dmu"]) <= TOL), "%s %s %s %s: dmu %.2e" % (ms, fam, w, r, rec["dmu"]))
    return res


EXPECT = {"mu_sign": "C1", "plant_mu": "C1", "coarse_peaks": "C1", "period_wrong": "C1", "plant_even": "C3",
          "fast_grows": "C4", "pred_sign": "P1", "r2_mid": "P2", "amp_leak": "Z"}


def cmd_checks(args):
    global MUTATE
    MUTATE = args.mutate
    res = run_checks()
    res.summary()
    if res.fails:
        print("CHECKS FAILED: %s" % sorted(set(res.fails)))
        return 1
    print("CHECKS PASSED")
    return 0


def cmd_mutations(args):
    py = sys.executable
    base = subprocess.run([py, "-I", os.path.abspath(__file__), "checks"], capture_output=True, text=True,
                          env={**os.environ, "PYTHONHASHSEED": "0"})
    ok = base.returncode == 0
    print("unmutated: exit %d %s" % (base.returncode, "ok" if ok else "NOT ok"))
    for name, cid in EXPECT.items():
        p = subprocess.run([py, "-I", os.path.abspath(__file__), "checks", "--mutate=" + name], capture_output=True,
                           text=True)
        fired = p.returncode != 0 and ("FAIL %s " % cid) in p.stdout
        others = sorted({ln.split()[1] for ln in p.stdout.splitlines() if ln.startswith("FAIL ")} - {cid})
        print("--mutate=%-13s exit %d  expected %-2s  %s%s" % (name, p.returncode, cid, "FIRED" if fired else "MISSED",
                                                             ("  (also %s)" % ",".join(others)) if others else ""))
        ok = ok and fired
    print("MUTATIONS ALL FIRED" if ok else "MUTATIONS FAILED")
    return 0 if ok else 1


# ---------------------------------------------------------------- run and report
def grid():
    for ms, fam, w, r, r0, k in itertools.product(MODESETS, FAMILIES, WINDOWS, READINGS, R0_GRID[1:] + [R0_CONTEXT],
                                                  range(8)):
        yield r, w, fam, ms, r0, k


def cmd_run(args):
    res = run_checks()
    res.summary()
    if res.fails:
        print("CHECKS FAILED: %s; the grid is not run" % sorted(set(res.fails)))
        return 1
    print("CHECKS PASSED; running the grid")
    cfgs = list(grid())
    with open(args.out, "w") as fh:
        # r0 = 0 rows: one per (reading, window, family, modeset); phase does not matter
        for ms, fam, w, r in itertools.product(MODESETS, FAMILIES, WINDOWS, READINGS):
            fh.write(json.dumps(fit_config(r, w, fam, ms, 0.0, 0)) + "\n")
        for i, c in enumerate(cfgs):
            fh.write(json.dumps(fit_config(*c)) + "\n")
            if (i + 1) % 2000 == 0:
                fh.flush()
                print("  %d / %d fits" % (i + 1, len(cfgs)), flush=True)
    print("wrote %s" % args.out)
    return report(args.out)


def load(path):
    return [json.loads(ln) for ln in open(path)]


def report(path):
    rows = load(path)
    by = {}
    for r in rows:
        by.setdefault((r["reading"], r["window"], r["family"], r["modeset"], r["r0"]), []).append(r["mu"])
    bad = [r for r in rows if not (r["mu"] == r["mu"])]
    print("fits: %d, with no root or minimum in the bracket: %d" % (len(rows), len(bad)))
    m2 = {(r["window"], r["family"], r["modeset"], r["r0"], r["k"]): r["mu"] for r in rows if r["reading"] == "R2"}
    pair = [(m2[(r["window"], r["family"], r["modeset"], r["r0"], r["k"])], r["mu"]) for r in rows
            if r["reading"] == "R3" and (r["window"], r["family"], r["modeset"], r["r0"], r["k"]) in m2]
    pair = [(a, b) for a, b in pair if a == a and b == b]
    print("R2 and R3 agree within 5e-5 in %d of %d fits" % (sum(abs(a - b) < 5e-5 for a, b in pair), len(pair)))
    sides = collections.Counter()
    for r in bad:
        fit = Fit(config_plant(r["family"], r["modeset"], r["r0"], r["k"]), WINDOWS[r["window"]])
        f = {"R1": fit.f_R1, "R2": fit.f_R2, "R6": fit.f_R6}[r["reading"]]
        sides["f>0 at both ends (root above %g)" % BRACKET[1] if f(BRACKET[0]) > 0 and f(BRACKET[1]) > 0 else
              "f<0 at both ends (root below %g)" % BRACKET[0] if f(BRACKET[0]) < 0 and f(BRACKET[1]) < 0 else "other"] += 1
    print("NaN fits by side: %s; by r0: %s" % (dict(sides), dict(collections.Counter(r["r0"] for r in bad))))
    flagged = [r for r in rows if r.get("npk") is not None and r["npk"] != r["npk_ref"]]
    print("peak-count flags (npk at mu_hat differs from npk at mu1): %d of %d peak-based fits" %
          (len(flagged), sum(1 for r in rows if "npk" in r)))

    def inwin(x):
        return WIN_LO <= x <= WIN_HI

    def stats(reading, w, fam, ms, r0):
        """min / mean / max over the 8 phases; a cell with a NaN fit has a NaN mean (never counted as in the window)"""
        v = np.array(by[(reading, w, fam, ms, r0)])
        f = v[v == v]
        return (f.min() if len(f) else float("nan")), float(v.mean()), (f.max() if len(f) else float("nan"))

    r0s = R0_GRID[1:]
    print("\nmu_hat by amplitude, window W1 (min / phase mean / max over 8 phases; MGM26 window [-0.450, -0.446]):")
    verdict = {}
    for ms in MODESETS:
        print("\n### mode set %s" % ms)
        print("| reading | family | " + " | ".join("r0 = %g" % x for x in r0s + [R0_CONTEXT]) + " |")
        print("|" + "---|" * (len(r0s) + 3))
        for rd in READINGS:
            for fam in FAMILIES:
                cells = []
                for x in r0s + [R0_CONTEXT]:
                    a, m, b = stats(rd, "W1", fam, ms, x)
                    cells.append("%.4f / %.4f / %.4f" % (a, m, b))
                print("| %s | %s | " % (rd, fam) + " | ".join(cells) + " |")

    print("\nExplains (W1): E-aligned = some family, r0 <= 1, phase in the window; E-robust = phase mean in the window for both "
          "families at some r0 <= 1")
    print("| mode set | " + " | ".join(READINGS) + " | E-aligned count | E-robust count |")
    print("|" + "---|" * (len(READINGS) + 3))
    counts = {}
    for ms in MODESETS:
        al, ro, cells = 0, 0, []
        for rd in READINGS:
            a_ok = any(inwin(x) for fam in FAMILIES for r0 in r0s for x in by[(rd, "W1", fam, ms, r0)])
            r_ok = any(all(inwin(stats(rd, "W1", fam, ms, r0)[1]) for fam in FAMILIES) for r0 in r0s)
            al += a_ok
            ro += r_ok
            cells.append(("robust" if r_ok else "aligned" if a_ok else "no"))
        counts[ms] = (al, ro)
        print("| %s | " % ms + " | ".join(cells) + " | %d | %d |" % (al, ro))

    print("\nSmallest declared r0 for which the best phase reaches the window's upper edge (dmu <= %.6f), W1:" % -GAP)
    print("| mode set | " + " | ".join(READINGS) + " |")
    print("|" + "---|" * (len(READINGS) + 1))
    for ms in MODESETS:
        cells = []
        for rd in READINGS:
            best = {x: min(min(by[(rd, "W1", fam, ms, x)]) for fam in FAMILIES) - MU1 for x in r0s}
            need = None
            prev = (0.0, 0.0)
            for x in r0s:
                if best[x] <= -GAP:
                    if prev[0] == 0.0:
                        need = "<= %g" % x
                    else:
                        f = (-GAP - prev[1]) / (best[x] - prev[1])
                        need = "%.3f" % math.exp(math.log(prev[0]) + f * (math.log(x) - math.log(prev[0])))
                    break
                prev = (x, best[x])
            cells.append(need or "> 1")
        print("| %s | " % ms + " | ".join(cells) + " |")

    print("\nFraction of the 16 (family, phase) fits inside the MGM26 window, W1:")
    print("| mode set | reading | " + " | ".join("r0 = %g" % x for x in r0s) + " |")
    print("|" + "---|" * (len(r0s) + 2))
    for ms in VERDICT_SETS:
        for rd in READINGS:
            cells = []
            for x in r0s:
                v = [m for fam in FAMILIES for m in by[(rd, "W1", fam, ms, x)]]
                cells.append("%d/16" % sum(inwin(m) for m in v))
            print("| %s | %s | " % (ms, rd) + " | ".join(cells) + " |")

    # verdict
    A = [ms for ms in VERDICT_SETS if counts[ms][1] >= 4]
    B = [ms for ms in VERDICT_SETS if counts[ms][0] >= 1]
    print("\nVerdict sets: %s" % VERDICT_SETS)
    print("E-robust in >= 4 of 6 readings: %s" % (A or "none"))
    print("E-aligned in >= 1 of 6 readings: %s" % (B or "none"))
    v = "A" if A else "B" if B else "C"
    print("VERDICT %s" % v)

    print("\nOther windows, E-aligned and E-robust counts (readings of 6):")
    print("| window | mode set | E-aligned | E-robust |")
    print("|---|---|---|---|")
    for w in ("W2", "W3"):
        for ms in VERDICT_SETS:
            al = sum(any(inwin(x) for fam in FAMILIES for r0 in r0s for x in by[(rd, w, fam, ms, r0)]) for rd in READINGS)
            ro = sum(any(all(inwin(stats(rd, w, fam, ms, r0)[1]) for fam in FAMILIES) for r0 in r0s) for rd in READINGS)
            print("| %s | %s | %d | %d |" % (w, ms, al, ro))
    return 0


SCAN_R0 = [0.01 * 10 ** (k / 20) for k in range(0, 51)]    # 0.01 ... 3.16, ratio 1.122


def cmd_scan(args):
    """post hoc, after the grid: a finer r0 axis for the phase mean. Not part of the declared verdict."""
    res = run_checks()
    res.summary()
    if res.fails:
        print("CHECKS FAILED: %s; the scan is not run" % sorted(set(res.fails)))
        return 1
    print("CHECKS PASSED; running the scan")
    with open(args.out, "w") as fh:
        for ms, w, rd in itertools.product(VERDICT_SETS, WINDOWS, READINGS):
            for x in SCAN_R0:
                for fam in FAMILIES:
                    for k in range(8):
                        fh.write(json.dumps(fit_config(rd, w, fam, ms, x, k)) + "\n")
    return scan_report(args.out)


def scan_report(path):
    rows = load(path)
    by = {}
    for r in rows:
        by.setdefault((r["modeset"], r["window"], r["reading"], r["r0"]), {}).setdefault(r["family"], []).append(r["mu"])
    print("POST HOC finer r0 axis (%d fits). Phase mean over 8 phases in the MGM26 window for both families:" % len(rows))
    print("| window | mode set | " + " | ".join(READINGS) + " |")
    print("|" + "---|" * (len(READINGS) + 2))
    for w in WINDOWS:
        for ms in VERDICT_SETS:
            cells = []
            for rd in READINGS:
                hit = [x for x in SCAN_R0 if x <= 1.0 and all(WIN_LO <= float(np.mean(by[(ms, w, rd, x)][f])) <= WIN_HI
                                                                for f in FAMILIES)]
                cells.append("%.3f to %.3f" % (min(hit), max(hit)) if hit else "none")
            print("| %s | %s | " % (w, ms) + " | ".join(cells) + " |")
    return 0


def cmd_verdictcheck(args):
    """planted check of the verdict rule: shifted copies of the stored grid must give A, B and C as built"""
    import contextlib
    import io
    import re
    import tempfile
    rows = load(args.jsonl)
    plants = {                    # name -> (expected verdict, shift rule for r0 > 0 rows)
        "A: every fit at -0.448": ("A", lambda r: -0.448),
        "B: -0.448 at phase 0 only": ("B", lambda r: -0.448 if r["k"] == 0 else MU1),
        "C: every fit at mu1": ("C", lambda r: MU1),
    }
    bad = 0
    for name, (want, fn) in plants.items():
        with tempfile.NamedTemporaryFile("w", suffix=".jsonl", delete=False) as fh:
            for r in rows:
                q = dict(r)
                if q["r0"] > 0:
                    q["mu"] = fn(q)
                fh.write(json.dumps(q) + "\n")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            report(fh.name)
        got = re.search(r"^VERDICT (\w)", buf.getvalue(), re.M).group(1)
        if args.swap:
            want = {"A": "C", "B": "A", "C": "B"}[want]
        ok = got == want
        bad += not ok
        print("%-30s expected %s got %s  %s" % (name, want, got, "ok" if ok else "FAIL"))
        os.replace(fh.name, os.path.join(tempfile.gettempdir(), "d5_verdict_plant.jsonl"))
    print("VERDICT CHECK %s" % ("FAILED" if bad else "PASSED"))
    return 1 if bad else 0


def cmd_report(args):
    return report(args.jsonl)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("checks")
    c.add_argument("--mutate", default=None, choices=sorted(EXPECT))
    c.set_defaults(fn=cmd_checks)
    sub.add_parser("mutations").set_defaults(fn=cmd_mutations)
    r = sub.add_parser("run")
    r.add_argument("--out", required=True)
    r.set_defaults(fn=cmd_run)
    sc = sub.add_parser("scan")
    sc.add_argument("--out", required=True)
    sc.set_defaults(fn=cmd_scan)
    vc = sub.add_parser("verdictcheck")
    vc.add_argument("jsonl")
    vc.add_argument("--swap", action="store_true", help="expect the wrong verdicts, so the check must fail")
    vc.set_defaults(fn=cmd_verdictcheck)
    sr = sub.add_parser("scanreport")
    sr.add_argument("jsonl")
    sr.set_defaults(fn=lambda a: scan_report(a.jsonl))
    p = sub.add_parser("report")
    p.add_argument("jsonl")
    p.set_defaults(fn=cmd_report)
    args = ap.parse_args()
    sys.exit(args.fn(args))


if __name__ == "__main__":
    main()
