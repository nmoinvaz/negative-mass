#!/usr/bin/env python3
"""Items 3 and 4 of #21: constraint, energy-condition and curvature numbers, and merger times, recomputed from the
GRTeclyn pack's .dat files.  Pass criteria are in review/unchecked21.md (Items 3 and 4), written before this ran.

  python -I unchecked21_diag.py [--pack DIR] [--out DIR] [--mutate=scale_ham|flip_nec|rho0_zero]

Exit codes: 0 every control passes and every quoted number is reproduced; 1 a planted control (or mutation) fires;
2 the controls pass and at least one quoted number or sign is not reproduced (a discrepancy to report);
3 the script itself failed.  Nothing from the pack or the papers is executed; the files are only read.
"""
import argparse
import math
import os
import re
import sys
import tempfile
from decimal import Decimal

import numpy as np

PACK = os.path.expanduser("~/Source/GRTeclyn-review/results/bondi-dipole-runaway")
PAPERS = os.path.expanduser("~/Source/negative-mass-raw/I21-rpi5/paper")
OUT = os.path.expanduser("~/Source/negative-mass-raw/I21-rpi5/out")
MUT = ""

FAILS = []
DISCREP = []
NEAR = []
NOTCHK = []


def control(name, ok, detail=""):
    print(f"  control {'PASS' if ok else 'FAIL'}: {name} {detail}")
    if not ok:
        FAILS.append(name)


# ------------------------------------------------------------------------------------------------------- readers
def read_table(path):
    """Header = the first line whose first token (after '#') is 'time'; data = every later line of floats."""
    names, rows = None, []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            body = s.lstrip("#").strip()
            toks = body.split()
            if names is None:
                if toks and toks[0] == "time":
                    names = toks
                continue
            if s.startswith("#"):
                continue
            rows.append([float(x) for x in toks])
    if names is None:
        raise ValueError(f"{path}: no 'time' header")
    a = np.array(rows, dtype=float)
    return names, a


def col(path, name):
    names, a = read_table(path)
    x = a[:, names.index(name)].copy()
    if MUT == "scale_ham" and name.startswith("L2_Ham"):
        x = x * 1.5
    if MUT == "flip_nec" and "NEC" in name:
        x = -x
    return a[:, 0], x


def solver_history(path):
    rows = []
    with open(path) as f:
        next(f)
        for line in f:
            p = line.split()
            if len(p) >= 3:
                rows.append((int(p[0]), float(p[1]), float(p[2])))
    return rows


def compare(value, quoted):
    """Quoted is a string with its printed digits.  Returns (status, units of the last printed digit)."""
    q = Decimal(quoted)
    unit = Decimal(1).scaleb(q.as_tuple().exponent)
    diff = float(abs(Decimal(repr(float(value))) - q) / unit)
    if diff <= 0.5:
        return "reproduced", diff
    if diff <= 2.0:
        return "near miss", diff
    return "DISCREPANCY", diff


# ------------------------------------------------------------------------------------------ planted files (controls)
def write_synthetic(d):
    """A cell directory in the pack's file format with known numbers."""
    os.makedirs(d, exist_ok=True)
    t = np.arange(0.01, 200.5, 0.5)
    ham = 1.0e-5 + 2.0e-4 * np.exp(-t / 1.0)            # first row 2.0e-4 + 1e-5, last row ~1e-5
    with open(os.path.join(d, "constraint_norms.dat"), "w") as f:
        f.write("# downsampled to dt=0.5 from the every-step stream\n# time L2_Ham L2_Mom\n")
        for ti, h in zip(t, ham):
            f.write(f"{ti:.4f} {h:.10e} {0.5 * h:.10e}\n")
    nec = np.full_like(t, -2.20e-4)
    with open(os.path.join(d, "energy_conditions.dat"), "w") as f:
        f.write("# downsampled to dt=0.5 from the every-step stream\n# time matter_min_NEC matter_min_WEC\n")
        for ti, n in zip(t, nec):
            f.write(f"{ti:.4f} {n:.10e} {n:.10e}\n")
    lapse = 1.0 - 0.009 * np.sin(np.pi * t / 400.0)      # minimum 0.991 at the last row
    with open(os.path.join(d, "collapse_diagnostics.dat"), "w") as f:
        f.write("# downsampled to dt=0.5 from the every-step stream\n# time min_lapse min_chi\n")
        for ti, l in zip(t, lapse):
            f.write(f"{ti:.4f} {l:.10e} {0.9889:.10e}\n")
    return t, ham, nec, lapse


def planted_checks(tmp):
    print("planted controls (synthetic cell in the pack's file format, same readers and comparator)")
    d = os.path.join(tmp, "cell")
    t, ham, nec, lapse = write_synthetic(d)
    _, h = col(os.path.join(d, "constraint_norms.dat"), "L2_Ham")
    control("planted L2_Ham first row read back", abs(h[0] / ham[0] - 1) <= 1e-9, f"(got {h[0]:.6e}, planted {ham[0]:.6e})")
    control("planted L2_Ham last row read back", abs(h[-1] / ham[-1] - 1) <= 1e-9, f"(got {h[-1]:.6e}, planted {ham[-1]:.6e})")
    _, n = col(os.path.join(d, "energy_conditions.dat"), "matter_min_NEC")
    control("planted NEC minimum is -2.20e-4 with the right sign", abs(n.min() - nec.min()) <= 1e-15 and n.min() < 0, f"(got {n.min():.4e})")
    _, l = col(os.path.join(d, "collapse_diagnostics.dat"), "min_lapse")
    control("planted minimum lapse is 0.991", compare(l.min(), "0.991")[0] == "reproduced", f"(got {l.min():.6f})")
    control("comparator: 8.621e-4 rounds to 8.6e-4", compare(8.621e-4, "8.6e-4")[0] == "reproduced")
    control("comparator: 8.9e-4 is not 8.6e-4", compare(8.9e-4, "8.6e-4")[0] == "DISCREPANCY")
    control("comparator: 1.15e-5 vs 1.0e-5 (1.5 units) is a near miss, not a pass", compare(1.15e-5, "1.0e-5")[0] == "near miss")
    control("comparator: 1.25e-5 vs 1.0e-5 (2.5 units) is a discrepancy", compare(1.25e-5, "1.0e-5")[0] == "DISCREPANCY")
    control("comparator: 1.04e-5 vs 1.0e-5 (0.4 units) is reproduced", compare(1.04e-5, "1.0e-5")[0] == "reproduced")


# ------------------------------------------------------------------------------------------------------ item 3
def cp(cell, name):
    return os.path.join(PACK, "campaign", cell, name)


def record(label, source, quoted, got, defn, rows, info=False):
    """info=True rows are alternative definitions shown for the reader; they never count as a discrepancy."""
    st, diff = compare(got, quoted)
    rows.append((label, source, quoted, got, defn, "info:" + st if info else st, diff))
    return st


def late_defs(t, x):
    return {"last row": float(x[-1]), "mean 150..200": float(x[(t >= 150) & (t <= 200)].mean()),
            "max t>=10": float(x[t >= 10].max())}


def item3(out):
    rows = []
    print("\nITEM 3. quoted numbers against the pack (digit by digit; two units of the last digit = near miss)")

    # --- solver residuals
    hist = {c: solver_history(cp(c, "Ham_and_Mom_errors.txt")) for c in
            ("runaway_pair_d10_L64_N128_lev0", "runaway_pair_d10_L64_N256_lev0", "deepsolve_pair_d10_L64_N128_lev0")}
    for c, h in hist.items():
        print(f"  {c}: {len(h)} rows, last NL_iteration index {h[-1][0]}, last Ham {h[-1][1]:.4e} %, Mom {h[-1][2]:.4e} %")
    h128, h256, hdeep = (hist[k] for k in hist)
    record("solver residual Ham, base grid N=128", "v1 App. 'Constraint behaviour'", "8.6e-4", h128[-1][1], "last row, %", rows)
    record("solver residual Mom, base grid N=128", "v1 App. 'Constraint behaviour'", "8.0e-4", h128[-1][2], "last row, %", rows)
    record("solver residual Ham, finest rung N=256", "v1 App. 'Constraint behaviour'", "8.7e-5", h256[-1][1], "last row, %", rows)
    record("solver residual Mom, finest rung N=256", "v1 App. 'Constraint behaviour'", "5.1e-5", h256[-1][2], "last row, %", rows)
    record("deep-solve residual Ham", "v1 sec. convergence, campaign README l.178", "1.9e-4", hdeep[-1][1], "last row, %", rows)
    record("deep-solve residual Ham (README, 3 digits)", "campaign/README.md l.178", "1.94e-4", hdeep[-1][1], "last row, %", rows)
    record("v2 'solver residual near 1e-5' at N=128 (percent / 100)", "v2 App. 'Constraint behaviour'", "1e-5", h128[-1][1] / 100.0,
           "last row of Ham_and_Mom_errors.txt, percent converted to a fraction; one digit quoted", rows)
    iters = {"N=128": (len(h128), h128[-1][0]), "N=256": (len(h256), h256[-1][0]), "deep": (len(hdeep), hdeep[-1][0])}
    print(f"  iteration counts (rows, last index): {iters}; v1 says 13 iterations at N=128, 16 at N=256; README says deep exits at pass 16")
    print(f"  deep-solve ladder reproduces the original digit for digit through pass 12: "
          f"{all(a == b for a, b in zip(h128[:13], hdeep[:13]))}")

    # --- t = 0 violation
    n128 = cp("runaway_pair_d10_L64_N128_lev0", "constraint_norms.dat")
    t128, H128 = col(n128, "L2_Ham")
    tdeep, Hdeep = col(cp("deepsolve_pair_d10_L64_N128_lev0", "constraint_norms.dat"), "L2_Ham")
    print(f"  L2_Ham at the first rows, N=128: t = {t128[0]:.2f}: {H128[0]:.4e}, t = {t128[1]:.2f}: {H128[1]:.4e}; deep solve: "
          f"t = {tdeep[0]:.2f}: {Hdeep[0]:.4e}")
    f0 = f"first row (t={t128[0]:.3f})"
    record("t=0 violation, original N=128", "v1 App. 'Constraint behaviour'; campaign README l.190", "2.02e-4", H128[0], "first row, one step in", rows)
    record("t=0 violation, deep-solve twin", "v1 App.; campaign README l.190", "2.00e-4", Hdeep[0], "first row, one step in", rows)
    record("t=0 violation, original N=128 (4 digits)", "campaign/README.md l.190", "2.022e-4", H128[0], "first row, one step in", rows)
    record("t=0 violation, deep-solve twin (4 digits)", "campaign/README.md l.190", "1.999e-4", Hdeep[0], "first row, one step in", rows)
    t0 = {}
    for N in (128, 192, 256):
        tt, HH = col(cp(f"runaway_pair_d10_L64_N{N}_lev0", "constraint_norms.dat"), "L2_Ham")
        t0[N] = (HH[0], HH[1], tt[0], tt[1])
    print("  t=0 L2_Ham ladder (first row at t=dt, second row at t~0.5): " +
          "; ".join(f"N={N}: {a:.3e} (t={ta:.3f}), {b:.3e} (t={tb:.3f})" for N, (a, b, ta, tb) in t0.items()))
    for N, q in zip((128, 192, 256), ("1.1e-4", "1.5e-4", "1.8e-4")):
        record(f"t=0 violation ladder N={N}", "campaign/README.md l.156-157", q, t0[N][1], f"second row (t={t0[N][3]:.2f})", rows)
        record(f"t=0 violation ladder N={N}", "campaign/README.md l.156-157", q, t0[N][0], f"first row (t={t0[N][2]:.3f})", rows, info=True)
    if all(compare(t0[N][1], q)[0] == "reproduced" for N, q in zip((128, 192, 256), ("1.1e-4", "1.5e-4", "1.8e-4"))) and \
            all(compare(t0[N][0], q)[0] != "reproduced" for N, q in zip((128, 192, 256), ("1.1e-4", "1.5e-4", "1.8e-4"))):
        DISCREP.append("campaign/README.md l.156-157 'the t = 0 violation' ladder 1.1e-4, 1.5e-4, 1.8e-4 is the SECOND row (t~0.5) of "
                       "constraint_norms.dat; the first row (t = dt) is 2.0e-4, 3.7e-4, 5.6e-4, and l.190 quotes the first row "
                       "(2.022e-4) for the same N=128 cell under the same words")
    sl = lambda a, b, na, nb: math.log(a / b) / math.log(nb / na)
    print(f"  log-log slope of the t=0 norm against N, 128 -> 256: first row {sl(t0[256][0], t0[128][0], 128, 256):.2f}, "
          f"second row {sl(t0[256][1], t0[128][1], 128, 256):.2f}  (README l.159 says the noise scales as 1/dx^2, slope 2; "
          f"information, no bound set)")
    print(f"  t=0 violation rises with N on both rows: first {t0[128][0] < t0[192][0] < t0[256][0]}, second {t0[128][1] < t0[192][1] < t0[256][1]}")
    print("  v2 'the Hamiltonian norm within r<24 falls at t=0 as dx^2.0': constraint_norms.dat holds whole-domain norms only "
          "(columns L2_Ham, L2_Ham_amr, ...); no regional norm in the pack => not checkable here")
    NOTCHK.append("v2 App. regional constraint norms (r<24, stars, 12<=r<24, absorbing layer) and their orders 2.0 / 3.3 / 3-4: the pack's "
                  "constraint_norms.dat holds whole-domain norms only")

    # --- late-time ladder
    late = {}
    for N in (128, 192, 256):
        tt, HH = col(cp(f"runaway_pair_d10_L64_N{N}_lev0", "constraint_norms.dat"), "L2_Ham")
        late[N] = late_defs(tt, HH)
        print(f"  late-time L2_Ham N={N}: " + ", ".join(f"{k} {v:.3e}" for k, v in late[N].items()))
    for N, qv1, qrd in zip((128, 192, 256), ("1.0e-5", "6.3e-6", "5.4e-6"), ("1.1e-5", "6.6e-6", "5.6e-6")):
        for src, q in (("v1 App. 'Constraint behaviour'", qv1), ("campaign/README.md l.158", qrd)):
            best = min(late[N].items(), key=lambda kv: compare(kv[1], q)[1])
            record(f"late-time L2(H) N={N}", src, q, best[1], f"{best[0]} (closest of the declared definitions)", rows)

    # --- lapse and chi
    ext = {}
    for N in (128, 192, 256):
        tt, lap = col(cp(f"runaway_pair_d10_L64_N{N}_lev0", "collapse_diagnostics.dat"), "min_lapse")
        _, chi = col(cp(f"runaway_pair_d10_L64_N{N}_lev0", "collapse_diagnostics.dat"), "min_chi")
        ext[N] = (float(lap.min()), float(chi.min()), float(lap[tt >= 5].min()), float(chi[tt >= 5].min()))
        print(f"  N={N}: min lapse {ext[N][0]:.5f} (t>=5: {ext[N][2]:.5f}), min chi {ext[N][1]:.5f} (t>=5: {ext[N][3]:.5f})")
    record("minimum lapse, headline cell (N=256)", "v1 'The matter survives the acceleration'", "0.991", ext[256][0], "min over rows", rows)
    record("minimum chi, headline cell (N=256)", "v1 'The matter survives the acceleration'", "0.9889", ext[256][1], "min over rows", rows)
    ok_l = all(ext[N][0] > 0.99 for N in ext)
    ok_c = all(ext[N][1] > 0.98 for N in ext)
    print(f"  v2 'minimum lapse stays above 0.99, minimum chi above 0.98' (every row of the three mixed d=10 cells): lapse {ok_l}, chi {ok_c}")
    if not (ok_l and ok_c):
        DISCREP.append("v2 lapse > 0.99 / chi > 0.98 on the PM10 cells")

    # --- NEC
    print("  energy conditions: min of matter_min_NEC over rows, first row, last row, per cell")
    cells = sorted(d for d in os.listdir(os.path.join(PACK, "campaign")) if os.path.isdir(cp(d, "")))
    ph, nec_rows = [], []
    for c in cells:
        if not os.path.exists(cp(c, "energy_conditions.dat")):
            continue
        tt, n = col(cp(c, "energy_conditions.dat"), "matter_min_NEC")
        names, sb = read_table(cp(c, "sector_barycenters.dat"))
        has_ph = float(sb[0, names.index("total_phantom")]) > 0
        nec_rows.append((c, has_ph, float(n.min()), float(n[0]), float(n[-1]), bool(np.all(n >= 0))))
        if has_ph:
            ph.append(c)
        rng = 100.0 * (n.max() - n.min()) / abs(n[0]) if has_ph else float("nan")
        print(f"    {'phantom' if has_ph else 'no phantom':10s} {c:50s} min {n.min():+.3e} at t={tt[np.argmin(n)]:6.1f}  first {n[0]:+.3e}  "
              f"last {n[-1]:+.3e}  range/|first| {rng:6.1f} %  all rows >= 0: {bool(np.all(n >= 0))}")
    bad = [(c, m) for c, hp, m, f0, l0, _ in nec_rows if hp and compare(m, "-2.20e-4")[0] != "reproduced"]
    print(f"  cells containing a phantom whose minimum NEC does not round to -2.20e-4: {len(bad)} of {len(ph)}")
    for c, m in bad:
        print(f"    {c}: {m:+.3e}")
    if bad:
        DISCREP.append(f"pack README l.128-129 'min NEC -2.20e-4 in every cell containing a phantom, flat over the run': {len(bad)} of {len(ph)} "
                       f"phantom cells do not round to it (the three MM cells reach -5.1e-4 to -5.3e-4 at the merger; the retuned-star cells "
                       f"-1.86e-4 to -2.40e-4; runaway N=192 -2.192e-4); flat holds for the mixed pair only at N=256")
    ref = [r for r in nec_rows if r[0] == "runaway_pair_d10_L64_N256_lev0"][0]
    record("NEC at t=0, reference cell", "pack README l.128-129", "-2.19e-4", ref[3], "first row", rows)
    record("NEC at the end, reference cell", "pack README l.128-129", "-2.19e-4", ref[4], "last row", rows)
    lc = [r for r in nec_rows if r[0] == "control_lone_canonical_L64_N128_lev0"][0]
    record("NEC, lone canonical star", "pack README l.130", "7.5e-42", lc[2], "min over rows", rows)
    if not lc[5]:
        DISCREP.append("v2 'the isolated positive-mass star satisfies the NEC everywhere': a row is negative")
    print(f"  v2 'the isolated positive-mass star satisfies the NEC everywhere': NEC >= 0 on every row: {lc[5]}")
    canon_all = [r for r in nec_rows if (not r[1])]
    print(f"  cells without a phantom with a negative NEC row: {[r[0] for r in canon_all if not r[5]]}")

    # --- lone phantom to t = 1000
    tt, chi = col(cp("control_lone_phantom_t1000_L64_N128_lev0", "collapse_diagnostics.dat"), "min_chi")
    _, hh = col(cp("control_lone_phantom_t1000_L64_N128_lev0", "constraint_norms.dat"), "L2_Ham")
    record("lone phantom to t=1000: min chi at the start", "campaign/README.md l.88; v1", "1.00000", chi[0], "first row", rows)
    record("lone phantom to t=1000: min chi at the end", "campaign/README.md l.88; v1", "1.00033", chi[-1], "last row", rows)
    record("lone phantom to t=1000: L2(H) at the start", "campaign/README.md l.89", "7.5e-4", hh[0], "first row", rows)
    record("lone phantom to t=1000: L2(H) at the end", "campaign/README.md l.89", "1.7e-5", hh[-1], "last row", rows)
    record("lone phantom to t=1000: L2(H) falls 44-fold", "v1 'The phantom was also carried alone'", "44", hh[0] / hh[-1], "first / last row", rows)

    # --- curvature numbers
    print("\n  curvature numbers: no number is quoted from curvature_invariants.dat?  (grep of the four texts, lines with a term and a number)")
    texts = [os.path.join(PAPERS, "v1/src/bondi_dipole.tex"), os.path.join(PAPERS, "v2/src/bondi_dipole.tex"),
             os.path.join(PACK, "README.md"), os.path.join(PACK, "campaign/README.md")]
    pat = re.compile(r"ricci|kretsch|curvature_inv|max_abs_ricci|K_\{?ij|Kij", re.I)
    num = re.compile(r"\d\.\d+(e[-+]?\d+)?|\d+e[-+]?\d+", re.I)
    hits = []
    for p in texts:
        with open(p, errors="replace") as f:
            for i, line in enumerate(f, 1):
                if pat.search(line):
                    hits.append((os.path.relpath(p, os.path.dirname(PACK)) if p.startswith(PACK) else p.replace(PAPERS, "paper"), i,
                                 bool(num.search(pat.sub(" ", line))), line.strip()[:110]))
    for h in hits:
        print(f"    {h[0]}:{h[1]}  number on the line: {h[2]}  {h[3]}")
    print(f"  => lines naming a curvature quantity: {len(hits)}; of those that also carry a number other than the term itself: {sum(h[2] for h in hits)}")
    names, a = read_table(cp("runaway_pair_d10_L64_N256_lev0", "curvature_invariants.dat"))
    print("  curvature_invariants.dat, reference cell (information, nothing to compare): " +
          ", ".join(f"max {nm} {np.nanmax(a[:, i]):.3e}" for i, nm in enumerate(names) if i))

    # --- the tagger
    tt, chi = col(cp("amrcheck_pair_d10_L64_N128_lev1", "collapse_diagnostics.dat"), "min_chi")
    print(f"  v1 'the tagger's threshold (|chi-1| = 0.02) sitting four times above anything these spacetimes produce': "
          f"amrcheck cell min chi {chi.min():.5f} -> |chi-1| {1 - chi.min():.4f}; 0.02 / that = {0.02 / (1 - chi.min()):.2f}")
    for lab, cell in (("PP N=256", "control_pair_pp_d10_L64_N256_lev0"), ("MM N=128 frames", "control_pair_mm_d10_L64_N128_lev0_frames")):
        nm, aa = read_table(cp(cell, "well_tracking.dat"))
        print(f"  well_tracking.dat {lab}: peak of the y-averaged |chi-1| profile {aa[:, nm.index('peak_abs_chi_minus_1')].max():.3e} "
              f"(the README's 'these runs peak near 0.005' is of this kind; the grid minimum of chi gives the larger 1 - min chi = {1 - ext[256][1]:.4f})")
    record("tagger threshold over the largest |chi-1| (min chi side)", "v1 sec. convergence twins", "4", 0.02 / (1 - chi.min()), "amrcheck cell, min chi", rows)

    # --- peaks (outside the written list: v1 and v2 quote them next to the lapse and chi numbers)
    pk = {}
    for lab, cell, colname, quoted, src in (
            ("headline pair N=256, canonical peak, max |change| over t <= 200", "runaway_pair_d10_L64_N256_lev0", "peak_canon", 0.3, "v1 'flat to 0.3 %'; v2 'less than 0.3 %'"),
            ("headline pair N=256, phantom peak, max |change| over t <= 200", "runaway_pair_d10_L64_N256_lev0", "peak_phantom", 0.3, "v1 'flat to 0.3 %'; v2 'less than 0.3 %'"),
            ("lone canonical star N=128, max |change| over t <= 200", "control_lone_canonical_L64_N128_lev0", "peak_canon", 0.5, "v1 'holds its peak to 0.5 %'"),
            ("lone phantom N=128 to t=1000, change at t=1000", "control_lone_phantom_t1000_L64_N128_lev0", "peak_phantom", None, "campaign README l.62 '-5.39 %'")):
        tt, x = col(cp(cell, "sector_dynamics.dat"), colname)
        if quoted is None:
            dev = 100.0 * float(x[-1] / x[0] - 1.0)
            record(lab, src, "-5.39", dev, f"last row against first row (%), t = {tt[-1]:.0f}", rows)
            print(f"  {lab}: {dev:.3f} %; v2 Table 'M-t1000 peak field change +0.11 %' is an N=192 cell: not in the pack (not checkable)")
            NOTCHK.append("v2 M-t1000 (N=192, peak +0.11 %, matter -2.3 %) and PM10-rec (N=192, to t=1000): not in the pack; the pack's N=128 "
                          f"t1000 cell loses {-dev:.2f} % of its peak (README states it)")
            continue
        m = tt <= 200.0
        dev = 100.0 * float(np.max(np.abs(x[m] / x[m][0] - 1.0)))
        pk[lab] = dev
        print(f"  {lab}: {dev:.3f} %  (quoted bound {quoted} %; cell {cell}; {src})")
        if dev > quoted:
            DISCREP.append(f"{lab}: {dev:.3f} % against the quoted {quoted} % [{src}]")
    return rows


# ------------------------------------------------------------------------------------------------------ item 4
def rms_series(path, which):
    names, a = read_table(path)
    t = a[:, 0]
    x = a[:, names.index(f"rms_radius_{which}")]
    return t, x


def merger_time(t, rho, t0, rho0, thr=1.0, tmin=5.0):
    r0 = np.zeros_like(rho) if MUT == "rho0_zero" else np.interp(t, t0, rho0)
    g = 2.0 * np.sqrt(np.maximum(rho ** 2 - r0 ** 2, 0.0))
    idx = np.where((t >= tmin) & (g <= thr) & np.isfinite(g))[0]
    return (float(t[idx[0]]) if len(idx) else None), g


def planted_merger(tmp):
    print("planted control for the estimator: two Gaussian lumps closing at a known rate, written in the pack's file format")
    t = np.arange(0.0, 60.01, 0.5)
    sigma = 2.5
    rho0 = np.sqrt(3.0) * sigma                           # rms radius of one Gaussian lump about its centre
    t_merge = 31.0                                        # separation s(t) = 10 sqrt(1 - (t / 38.5)^2)... crosses 1.0 at known t
    s = np.maximum(10.0 - 9.0 * (t / t_merge) ** 2, 0.0)  # separation: 10 at t = 0, exactly 1.0 at t = t_merge
    rho = np.sqrt(rho0 ** 2 + (s / 2.0) ** 2)
    pair = os.path.join(tmp, "synthetic_pair.dat")
    lone = os.path.join(tmp, "synthetic_lone.dat")
    for p, r in ((pair, rho), (lone, np.full_like(t, rho0))):
        with open(p, "w") as f:
            f.write("# time  total_canon  bary_x_canon  bary_y_canon  bary_z_canon  rms_radius_canon\n")
            for ti, ri in zip(t, r):
                f.write(f"{ti:.4f} 1.0 32.0 32.0 32.0 {ri:.12e}\n")
    tp, rp = rms_series(pair, "canon")
    tl, rl = rms_series(lone, "canon")
    te, _ = merger_time(tp, rp, tl, rl)
    control("planted merger time recovered within 0.5", te is not None and abs(te - t_merge) <= 0.5, f"(got {te}, planted {t_merge})")
    s0 = float(np.max(2.0 * np.sqrt(np.maximum(rp ** 2 - rl[0] ** 2, 0))))
    control("planted initial separation recovered within 1e-6", abs(s0 - 10.0) <= 1e-6, f"(got {s0:.8f})")


def first_merged_frame(path):
    names, a = read_table(path)
    gap = a[:, names.index("gap")]
    i = int(np.where(gap == 0.0)[0][0])
    return float(a[i, 0]), float(a[i - 1, 0]), a, names


def item4(out):
    print("\nITEM 4. merger times")
    lines = []
    # --- direct: the well tracker files
    wt = {}
    for lab, cell in (("PP N=256", "control_pair_pp_d10_L64_N256_lev0"), ("MM N=128 frames", "control_pair_mm_d10_L64_N128_lev0_frames")):
        tm, tl, a, names = first_merged_frame(cp(cell, "well_tracking.dat"))
        wt[lab] = tm
        gaps = {tt: float(a[np.argmin(abs(a[:, 0] - tt)), names.index("gap")]) for tt in (0, 13, 20, 26, 30, 32)}
        print(f"  {lab}: first frame with gap = 0: t = {tm:.1f}; last frame with two maxima t = {tl:.1f}, gap {float(a[np.where(a[:, 0] == tl)[0][0], names.index('gap')]):.3f}; "
              f"gaps at t = 0, 13, 20, 26, 30, 32: " + ", ".join(f"{g:.2f}" for g in gaps.values()))
    for lab, q in (("PP N=256", 33.6), ("MM N=128 frames", 32.8)):
        st = "reproduced" if abs(wt[lab] - q) <= 0.05 else "DISCREPANCY"
        print(f"  claim {lab} quoted {q}: first merged frame {wt[lab]:.1f}: {st}  (v1, campaign README l.281-344)")
        if st != "reproduced":
            DISCREP.append(f"merger time {lab} quoted {q}, tracker gives {wt[lab]}")
    ratio = 100.0 * abs(wt["PP N=256"] - wt["MM N=128 frames"]) / wt["PP N=256"]
    print(f"  difference of the two quoted times: {ratio:.2f} % of the PP time (quoted 2.4 %)")
    for lab, q in (("PP N=256", "2.4"),):
        st = compare(ratio, q)[0]
        print(f"    2.4 % claim: {st}")
        if st == "DISCREPANCY":
            DISCREP.append("merger-time difference 2.4 %")
    print(f"  v2 quotes PP10 34.4 and MM10 33.6, both stated at N=128; the pack's trackers give {wt['PP N=256']:.1f} (PP, N=256) and "
          f"{wt['MM N=128 frames']:.1f} (MM, N=128): v2 minus tracker = {34.4 - wt['PP N=256']:+.1f} and {33.6 - wt['MM N=128 frames']:+.1f}, one tracker step (0.8) each")

    # --- the estimator from sector_barycenters
    lone_c = rms_series(cp("control_lone_canonical_L64_N128_lev0", "sector_barycenters.dat"), "canon")
    lone_p = rms_series(cp("control_lone_phantom_L64_N128_lev0", "sector_barycenters.dat"), "phantom")
    est = {}
    cells = (("PP N=128", "control_pair_pp_d10_L64_N128_lev0", "canon", lone_c),
             ("PP N=192", "control_pair_pp_d10_L64_N192_lev0", "canon", lone_c),
             ("PP N=256", "control_pair_pp_d10_L64_N256_lev0", "canon", lone_c),
             ("MM N=128", "control_pair_mm_d10_L64_N128_lev0", "phantom", lone_p),
             ("MM N=128 frames", "control_pair_mm_d10_L64_N128_lev0_frames", "phantom", lone_p),
             ("MM N=192", "control_pair_mm_d10_L64_N192_lev0", "phantom", lone_p))
    print("  estimator g(t) = 2 sqrt(max(rho^2 - rho0^2, 0)) from sector_barycenters.dat; merged at the first t >= 5 with g <= thr")
    print(f"  {'cell':18s} {'g(0)':>7s} {'thr 0.5':>8s} {'thr 1.0':>8s} {'thr 2.0':>8s}   {'min chi step':>13s} {'max|K| step':>12s}")
    for lab, cell, which, (t0, r0) in cells:
        if not os.path.exists(cp(cell, "sector_barycenters.dat")):
            continue
        t, rho = rms_series(cp(cell, "sector_barycenters.dat"), which)
        ts = {}
        for thr in (0.5, 1.0, 2.0):
            ts[thr], g = merger_time(t, rho, t0, r0, thr)
        tc, chi = col(cp(cell, "collapse_diagnostics.dat"), "min_chi")
        _, K = col(cp(cell, "collapse_diagnostics.dat"), "max_abs_K")
        m = (tc >= 20) & (tc <= 60)
        t_chi = float(tc[m][np.argmax(np.abs(np.gradient(chi[m], tc[m])))])
        t_K = float(tc[m][np.argmax(np.abs(np.gradient(K[m], tc[m])))])
        est[lab] = (ts, t_chi, t_K, float(g[0]))
        f = lambda v: "none" if v is None else f"{v:.1f}"
        print(f"  {lab:18s} {g[0]:7.3f} {f(ts[0.5]):>8s} {f(ts[1.0]):>8s} {f(ts[2.0]):>8s}   {t_chi:13.1f} {t_K:12.1f}")
    for lab, key in (("PP N=256", "PP N=256"), ("MM N=128 frames", "MM N=128 frames")):
        cell = dict((l, c) for l, c, _, _ in cells)[lab]
        which = dict((l, w) for l, _, w, _ in cells)[lab]
        t, rho = rms_series(cp(cell, "sector_barycenters.dat"), which)
        r0 = np.interp(t, *(lone_c if which == "canon" else lone_p))
        g = 2.0 * np.sqrt(np.maximum(rho ** 2 - r0 ** 2, 0.0))
        i = int(np.argmin(abs(t - wt[key])))
        print(f"  {lab}: at the tracker's merger time t = {t[i]:.1f} the estimator gives g = {g[i]:.2f}; min of g over t >= 5 is {g[t >= 5].min():.2f} "
              f"at t = {t[t >= 5][np.argmin(g[t >= 5])]:.1f}; g at t = 80 is {g[np.argmin(abs(t - 80))]:.1f} (the pair's rms radius keeps growing "
              f"after the merger, so no threshold on g is crossed)")
    nm, aa = read_table(cp("control_pair_pp_d10_L64_N256_lev0", "sector_dynamics.dat"))
    cx = aa[:, nm.index("core_x_canon")]
    print(f"  sector_dynamics.dat PP N=256: core_x_canon is {cx.min():.3f} .. {cx.max():.3f} on every row (one global peak at the box centre: no pair gap in that file)")
    # calibration
    print("  calibration against the first merged frame of the well tracker (|difference| must be <= 1.6)")
    ok_cal = True
    for lab, key in (("PP N=256", "PP N=256"), ("MM N=128 frames", "MM N=128 frames")):
        te = est[lab][0][1.0]
        ok = te is not None and abs(te - wt[key]) <= 1.6
        ok_cal &= ok
        print(f"    {lab}: estimator {te} against tracker {wt[key]:.1f}: {'calibrated' if ok else 'NOT calibrated'}")
    if ok_cal:
        for lab, q in (("PP N=128", 34.4), ("MM N=128", 33.6)):
            te = est[lab][0][1.0]
            d = None if te is None else te - q
            st = "reproduced" if d is not None and abs(d) <= 0.5 else ("consistent" if d is not None and abs(d) <= 1.6 else "DISCREPANCY")
            print(f"    v2 {lab} quoted {q}: estimator {te}: {st}")
    else:
        print("    the estimator is not calibrated: it is not used for the N=128 cells (v2's PP10 34.4 and MM10 33.6 are not checkable by it)")
        NOTCHK.append("merger times of the N=128 PP and MM cells by an estimator independent of the tracker: the declared g(t) from "
                      "sector_barycenters.dat never falls below 9.5 (calibration fails on both tracker cells), core_x is 32.000 on every row, "
                      "collapse_diagnostics has no step at the merger; the only pair-gap record is well_tracking.dat (N=256 PP, N=128 MM frames)")
    # same cell, v2 against the tracker
    d_mm = 33.6 - wt["MM N=128 frames"]
    print(f"  MM10 is an N=128 cell in v2 and the tracker cell is the N=128 MM cell: v2 33.6 against tracker {wt['MM N=128 frames']:.1f} ({d_mm:+.1f}); "
          f"PP10 34.4 (N=128) against the N=256 tracker {wt['PP N=256']:.1f} ({34.4 - wt['PP N=256']:+.1f}); no PP tracker file exists at N=128")
    if abs(d_mm) > 0.05:
        DISCREP.append(f"v2 MM10 merger time 33.6 (N=128) against well_tracking.dat of the pack's N=128 MM cell 32.8 (v1 and campaign README quote 32.8): "
                       f"{d_mm:+.1f}, one tracker frame; v2 PP10 34.4 (N=128) against 33.6 at N=256: the pack has no N=128 PP tracker")
    # centroids of the same-sign pairs
    print("  centroid displacement of the same-sign pairs (sector_barycenters.dat, max over rows t<=200 and x,y,z of |b(t) - b(0)|); "
          "v1 'below 8e-4 (all grids)', v2 '4e-13 (PP10), 3e-13 (MM10)' at N=128")
    cen = {}
    for lab, cell, which in (("PP", "control_pair_pp_d10_L64_N{N}_lev0", "canon"), ("MM", "control_pair_mm_d10_L64_N{N}_lev0", "phantom")):
        for N in (128, 192, 256):
            pth = cp(cell.format(N=N), "sector_barycenters.dat")
            if not os.path.exists(pth):
                continue
            nm, aa = read_table(pth)
            m = aa[:, 0] <= 200.0
            dd = max(float(np.nanmax(np.abs(aa[m, nm.index(f"bary_{ax}_{which}")] - aa[0, nm.index(f"bary_{ax}_{which}")]))) for ax in "xyz")
            cen[(lab, N)] = dd
            print(f"    {lab} N={N}: {dd:.3e}")
    if cen:
        v1_ok = all(v < 8e-4 for v in cen.values())
        v2_ok = cen[("PP", 128)] <= 4.5e-13 and cen[("MM", 128)] <= 3.5e-13
        print(f"    v1 bound met on every grid: {v1_ok}; v2 values (4e-13, 3e-13) reproduced at N=128: {v2_ok}")
        if not v1_ok:
            DISCREP.append("v1 same-sign centroids 'below 8e-4 on all grids' not met: " + ", ".join(f"{k[0]}{k[1]} {v:.1e}" for k, v in cen.items() if v >= 8e-4))
        if not v2_ok:
            DISCREP.append(f"v2 same-sign centroid displacements 4e-13 / 3e-13 at N=128: pack gives PP {cen[('PP', 128)]:.1e}, MM {cen[('MM', 128)]:.1e}")
    return est, wt


def main():
    global PACK, OUT, MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default=PACK)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--mutate", default="")
    ap.add_argument("--skip-controls", action="store_true",
                    help="only with --mutate: run the real-data comparisons although the planted controls fire, to show they fire too")
    a = ap.parse_args()
    if a.skip_controls and not a.mutate:
        print("--skip-controls is only for demonstrating a mutation")
        sys.exit(3)
    PACK, OUT = a.pack, a.out
    MUT = a.mutate.replace("--mutate=", "")
    if MUT not in ("", "scale_ham", "flip_nec", "rho0_zero"):
        print(f"unknown mutation {MUT}")
        sys.exit(3)
    with tempfile.TemporaryDirectory() as tmp:
        planted_checks(tmp)
        planted_merger(tmp)
    if FAILS and not a.skip_controls:
        print(f"\nCONTROL FAIL ({len(FAILS)}): " + "; ".join(FAILS[:6]))
        sys.exit(1)
    rows = item3(OUT)
    est, wt = item4(OUT)
    print("\nSUMMARY of item 3 (quoted number, source, recomputed, definition, status)")
    for r in rows:
        print(f"  {r[5]:12s} {r[0]:58s} quoted {r[2]:>9s}  got {r[3]:.4e}  [{r[4]}; {r[1]}]  ({r[6]:.1f} units)")
        if r[5] == "DISCREPANCY":
            DISCREP.append(f"{r[0]}: quoted {r[2]}, got {r[3]:.4e} ({r[4]}) [{r[1]}]")
        elif r[5] == "near miss":
            NEAR.append(f"{r[0]}: quoted {r[2]}, got {r[3]:.4e}")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "diag_item3_table.csv" if not MUT else f"diag_item3_table_mutated_{MUT}.csv"), "w") as f:
        f.write("claim,source,quoted,recomputed,definition,status,units_of_last_digit\n")
        for r in rows:
            f.write(f'"{r[0]}","{r[1]}",{r[2]},{r[3]:.6e},"{r[4]}",{r[5]},{r[6]:.2f}\n')
    if FAILS and not a.skip_controls:
        print(f"\nCONTROL FAIL: {FAILS}")
        sys.exit(1)
    if NOTCHK:
        print(f"\nNOT CHECKABLE with the pack ({len(NOTCHK)}; not counted in the exit code):")
        for d in NOTCHK:
            print("  -", d)
    if DISCREP or NEAR:
        print(f"\nDISCREPANCIES ({len(DISCREP)}), near misses ({len(NEAR)}):")
        for d in DISCREP:
            print("  -", d)
        for d in NEAR:
            print("  - near miss:", d)
        sys.exit(2)
    print("\nall controls pass, all quoted numbers reproduced")


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(3)
