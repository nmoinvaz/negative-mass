#!/usr/bin/env python3
"""Items 1 and 2 of #21: the psi4 falloff of the GRTeclyn wave-zone cell and its luminosity budget.

Reads (never runs) the pack's wave-zone cell.  Pass criteria are in review/unchecked21.md, written before this ran.

  python -I unchecked21_psi4.py [--pack DIR] [--out DIR] [--mutate=drop_r|radii|shuffle]

Exit codes: 0 every control passes and every published claim is reproduced; 1 a planted control (or mutation) fires;
2 the controls pass and at least one published claim is not reproduced by the stated procedure (a discrepancy to
report); 3 the script itself failed (bad file, exception).

File convention (read from grteclyn_wrapper .../extraction/psi4.py, `amp = sum(psi4*conj(Y)*W)*float(r)`): every mode
column of psi4_mode_l2m0.dat and psi4_mode_l2_all.dat is R * Psi4_lm, not Psi4_lm.
"""
import argparse
import math
import os
import sys

import numpy as np

PACK = os.path.expanduser("~/Source/GRTeclyn-review/results/bondi-dipole-runaway/campaign")
OUT = os.path.expanduser("~/Source/negative-mass-raw/I21-rpi5/out")
CELL = "wavezone_pair_d10_L128_N256_lev0"
RADII = np.array([16.0, 24.0, 32.0, 40.0])
MS = (-2, -1, 0, 1, 2)
L3 = 5.9e-18                                      # phase3/RESULTS.md l.263, at d = 10
L_QUAD_README = 3.7e-17                           # pack README l.133 (quadrupole luminosity bound)
M_TOT = 5.5e-5                                    # pack README l.134


class Control(Exception):
    pass


VERDICT = {}
FAILS = []      # control failures
DISCREP = []    # published claims not reproduced


def control(name, ok, detail=""):
    print(f"  control {'PASS' if ok else 'FAIL'}: {name} {detail}")
    if not ok:
        FAILS.append(name)


def claim(name, ok, detail=""):
    print(f"  claim   {'REPRODUCED' if ok else 'NOT REPRODUCED'}: {name} {detail}")
    if not ok:
        DISCREP.append(name)


# ---------------------------------------------------------------------------------------------------------- readers
def load(cell, name, pack):
    path = os.path.join(pack, cell, name)
    with open(path) as f:
        first = f.readline()
    skip = 1 if first.strip() and not first.startswith("#") and any(c.isalpha() for c in first) else 0
    return np.loadtxt(path, comments="#", skiprows=skip)


def read_l2m0(pack):
    d = load(CELL, "psi4_mode_l2m0.dat", pack)
    t = d[:, 0]
    c = d[:, 1::2] + 1j * d[:, 2::2]          # (nt, 4)
    return t, c


def read_l2_all(pack):
    d = load(CELL, "psi4_mode_l2_all.dat", pack)
    t = d[:, 0]
    c = np.empty((len(t), len(RADII), len(MS)), dtype=complex)
    k = 1
    for ir in range(len(RADII)):
        for im in range(len(MS)):
            c[:, ir, im] = d[:, k] + 1j * d[:, k + 1]
            k += 2
    return t, c


# --------------------------------------------------------------------------------------------------- the fit code
# The same functions run on the planted series and on the pack data.
FIT_RADII = RADII.copy()      # replaced under --mutate=radii
DROP_R = False                # replaced under --mutate=drop_r


def quantity(amp, convention):
    """amp: |file| per (t, shell).  'file' = R|Psi4| (the file column), 'psi4' = |Psi4| = file / R."""
    if convention == "file":
        return amp
    if convention == "psi4":
        return amp * FIT_RADII if DROP_R else amp / FIT_RADII
    raise ValueError(convention)


def slope(y):
    return float(np.polyfit(np.log(FIT_RADII), np.log(y), 1)[0])


def window_exponent(t, amp, convention, t0=150.0, t1=200.0):
    m = (t >= t0) & (t <= t1)
    return slope(quantity(amp[m], convention).mean(axis=0))


def snapshot_exponent(t, amp, convention, ts):
    i = int(np.argmin(np.abs(t - ts)))
    return slope(quantity(amp[i][None, :], convention)[0])


def window_ratio(t, amp, t0=150.0, t1=200.0):
    """R16/R40 of the window mean of the file column (R|Psi4|)."""
    m = (t >= t0) & (t <= t1)
    a = amp[m].mean(axis=0)
    return float(a[0] / a[-1])


def sliding(t, amp, convention, width=10.0, t_lo=20.0, t_hi=200.0, step=10.0):
    out = []
    t0 = t_lo
    while t0 + width <= t_hi + 1e-9:
        out.append((t0 + width / 2, window_exponent(t, amp, convention, t0, t0 + width)))
        t0 += step
    return out


# ---------------------------------------------------------------------------------------- near-field / wave tests
def lag_misfit(t, c_in, c_out, dR, t_lo=60.0, t_hi=200.0):
    """Best delay tau and relative misfit of  c_out(t) ~ s * c_in(t - tau).  A wave has tau = dR."""
    m = (t >= t_lo) & (t <= t_hi)
    best = (None, np.inf)
    for tau in np.arange(-20.0, 60.0 + 1e-9, 0.4):
        if t_lo - tau < t[0]:
            continue
        x = np.interp(t[m] - tau, t, c_in)
        y = c_out[m]
        s = float(np.dot(x, y) / np.dot(x, x))
        r = float(np.linalg.norm(y - s * x) / np.linalg.norm(y))
        if r < best[1]:
            best = (float(tau), r)
    return best


def near_field_check(t, c, X, t_lo=50.0, t_hi=200.0):
    """corr(c, X) and the spread of c/X over [t_lo, t_hi]."""
    m = (t >= t_lo) & (t <= t_hi)
    corr = float(np.corrcoef(c[m], X[m])[0, 1])
    ratio = c[m] / X[m]
    spread = float((ratio.max() - ratio.min()) / abs(ratio.mean()))
    return corr, spread


# --------------------------------------------------------------------------------------------------- planted controls
def planted_series(t, p, noise, rng):
    """file-convention series c = R * Psi4,  Psi4 = A(t) R^-p."""
    A = 1.0 + (t / 100.0) ** 2
    c = A[:, None] * RADII[None, :] ** (1.0 - p)
    if noise:
        c = c * np.exp(noise * rng.standard_normal(c.shape))
    return c


def run_planted(t, shuffle):
    rng = np.random.default_rng(21)
    print("planted controls (synthetic c = R*Psi4 = A(t) R^(1-p) on the pack's radii and time samples)")
    for p in (1.0, 4.76, 5.0, 7.0):
        amp = planted_series(t, p, 0.0, rng)
        e_w = window_exponent(t, amp, "psi4")
        e_s = snapshot_exponent(t, amp, "psi4", 199.0)
        e_sl = [e for _, e in sliding(t, amp, "psi4")]
        e_f = window_exponent(t, amp, "file")
        ratio = window_ratio(t, amp)
        control(f"p={p}: window exponent", abs(e_w + p) <= 1e-9, f"(got {e_w:.12f}, want {-p})")
        control(f"p={p}: snapshot exponent", abs(e_s + p) <= 1e-9, f"(got {e_s:.12f})")
        control(f"p={p}: sliding exponents", max(abs(np.array(e_sl) + p)) <= 1e-9, f"(max dev {max(abs(np.array(e_sl)+p)):.2e})")
        control(f"p={p}: file-convention exponent is p-1", abs(e_f + p - 1.0) <= 1e-9, f"(got {e_f:.12f})")
        control(f"p={p}: R16/R40 ratio", abs(ratio / 2.5 ** (p - 1.0) - 1.0) <= 1e-9, f"(got {ratio:.6f}, want {2.5**(p-1):.6f})")
        noisy = planted_series(t, p, 0.02, rng)
        e_n = window_exponent(t, noisy, "psi4")
        control(f"p={p}: window exponent, 2% noise", abs(e_n + p) <= 0.01, f"(got {e_n:.5f}, want {-p})")

    print("planted wave and near-field series (lag and near-field tests)")
    # outgoing wave: R*Psi4 = f(t - R), same on every shell
    f = lambda u: np.where(u > 0, np.sin(2 * np.pi * u / 40.0) * (1 - np.exp(-np.maximum(u, 0) / 20.0)), 0.0)
    c16, c40 = f(t - 16.0), f(t - 40.0)
    tau, mis = lag_misfit(t, c16, c40, 24.0)
    control("planted wave: lag = dR = 24", abs(tau - 24.0) <= 0.8 and mis <= 0.1, f"(lag {tau:.1f}, misfit {mis:.3f})")
    # near field: c = k X(t), X = a t^2 / 2 plus a decaying start, shell scaling R^-3.76
    X = 0.5 * 1e-5 * t ** 2
    n16 = 1e-3 * X
    n40 = n16 * (16.0 / 40.0) ** 3.76
    tau, mis = lag_misfit(t, n16, n40, 24.0)
    control("planted near field: lag is not dR", abs(tau - 24.0) > 4.0, f"(lag {tau:.1f}, misfit {mis:.3f})")
    series = n16.copy()
    if shuffle:
        series = np.random.default_rng(1).permutation(series)
    corr, spread = near_field_check(t, series, X)
    control("planted near field: corr(c, X) >= 0.99 and c/X within 10%", corr >= 0.99 and spread <= 0.10,
            f"(corr {corr:.4f}, spread {spread:.3f})")


# --------------------------------------------------------------------------------------------------------- real run
def fmt(x):
    return f"{x:.4g}"


def real_run(pack, out):
    t, c20 = read_l2m0(pack)
    t2, call = read_l2_all(pack)
    assert np.allclose(t, t2), "l2m0 and l2_all time axes differ"
    assert np.allclose(call[:, :, 2], c20), "m=0 column of l2_all differs from l2m0"
    print(f"\npack data: {CELL}, {len(t)} samples, t = {t[0]:g} .. {t[-1]:g}, step {np.median(np.diff(t)):.3g}")
    amps = {
        "m0": np.abs(c20),
        "Re m0": np.abs(c20.real),
        "Im m0": np.abs(c20.imag),
        "total l=2": np.sqrt((np.abs(call) ** 2).sum(axis=2)),
    }

    print("\nITEM 1. window 150 <= t <= 200: exponent of |Psi4| (= |file|/R) and of R|Psi4| (= |file|), and R16/R40 of R|Psi4|")
    rows = []
    for k, amp in amps.items():
        e_psi, e_file, ratio = window_exponent(t, amp, "psi4"), window_exponent(t, amp, "file"), window_ratio(t, amp)
        rows.append((k, e_psi, e_file, ratio))
        print(f"  {k:10s} exponent |Psi4| {e_psi:8.4f}   exponent R|Psi4| {e_file:8.4f}   R16/R40 of R|Psi4| {ratio:7.3f}"
              f"   R16/R40 of |Psi4| {ratio * 40 / 16:8.3f}")
    # window sensitivity: exponent of the per-time fit, averaged, vs fit of the mean
    m = (t >= 150) & (t <= 200)
    per_t = np.array([slope(quantity(amps['m0'][i][None, :], 'psi4')[0]) for i in np.where(m)[0]])
    print(f"  m0: mean of per-sample exponents {per_t.mean():.4f} (min {per_t.min():.4f}, max {per_t.max():.4f}); "
          f"fit of the window mean {window_exponent(t, amps['m0'], 'psi4'):.4f}")
    print("  mean over 150..200 of |file| per shell (m0):", ", ".join(fmt(v) for v in amps['m0'][m].mean(axis=0)))
    wm = amps["total l=2"][m].mean(axis=0) / FIT_RADII
    loc = [-math.log(wm[i + 1] / wm[i]) / math.log(FIT_RADII[i + 1] / FIT_RADII[i]) for i in range(3)]
    print("  local exponent of |Psi4| between neighbouring shells, total l=2 (R16-24, R24-32, R32-40): "
          + ", ".join(f"{v:.3f}" for v in loc) + "  (a pure l=2 Coulomb field outside its source is 5)")

    print("\n  exponent of |Psi4| in sliding 10-unit windows (m0 / total l=2), step 10")
    for (tc, e0), (_, e1) in zip(sliding(t, amps["m0"], "psi4"), sliding(t, amps["total l=2"], "psi4")):
        print(f"    t = {tc:6.1f}   m0 {e0:8.4f}   total {e1:8.4f}")

    print("\n  snapshots (t = nearest sample): exponent of |Psi4|, exponent of R|Psi4|, R16/R40 of |file|")
    for ts in (50.0, 100.0, 150.0, 198.4, 199.2, 200.0):
        i = int(np.argmin(np.abs(t - ts)))
        a = amps["m0"][i]
        print(f"    t = {t[i]:7.2f}   |Psi4| {snapshot_exponent(t, amps['m0'], 'psi4', ts):8.4f}   "
              f"R|Psi4| {snapshot_exponent(t, amps['m0'], 'file', ts):8.4f}   R16/R40 {a[0] / a[-1]:7.3f}")

    # --- published claims.  Stated procedure = mean over 150 <= t <= 200 of the amplitude on each shell, then a
    # log-log fit over the four shells (v1 fig. 4 caption, v2 fig. caption).  Other declared conventions are reported
    # as "also matched by"; sliding windows are limited to those inside 150..200 (amendment, see unchecked21.md).
    print("\nclaims: reproduced = the stated procedure (window mean 150..200) is within 0.05 (exponent) or 1 (factor)")
    i199 = int(np.argmin(np.abs(t - 199.0)))
    slide_in = [(tc, e) for tc, e in sliding(t, amps["total l=2"], "psi4", t_lo=150.0, t_hi=200.0)]
    slide_in_m0 = [(tc, e) for tc, e in sliding(t, amps["m0"], "psi4", t_lo=150.0, t_hi=200.0)]
    sl_ratio = []
    for t0 in (150.0, 160.0, 170.0, 180.0, 190.0):
        sl_ratio.append((t0 + 5.0, window_ratio(t, amps["total l=2"], t0, t0 + 10.0), window_ratio(t, amps["m0"], t0, t0 + 10.0)))
    exp_conv = {
        "window 150..200, total l=2": -window_exponent(t, amps["total l=2"], "psi4"),
        "window 150..200, m=0": -window_exponent(t, amps["m0"], "psi4"),
        "window 150..200, Re m=0": -window_exponent(t, amps["Re m0"], "psi4"),
        f"snapshot t={t[i199]:.1f}, total l=2": -snapshot_exponent(t, amps["total l=2"], "psi4", 199.0),
        f"snapshot t={t[i199]:.1f}, m=0": -snapshot_exponent(t, amps["m0"], "psi4", 199.0),
    }
    for tc, e in slide_in:
        exp_conv[f"sliding {tc - 5:.0f}..{tc + 5:.0f}, total l=2"] = -e
    for tc, e in slide_in_m0:
        exp_conv[f"sliding {tc - 5:.0f}..{tc + 5:.0f}, m=0"] = -e
    ratio_conv = {
        "window 150..200, total l=2": window_ratio(t, amps["total l=2"]),
        "window 150..200, m=0": window_ratio(t, amps["m0"]),
        "window 150..200, Re m=0": window_ratio(t, amps["Re m0"]),
        f"snapshot t={t[i199]:.1f}, total l=2": float(amps["total l=2"][i199][0] / amps["total l=2"][i199][-1]),
        f"snapshot t={t[i199]:.1f}, m=0": float(amps["m0"][i199][0] / amps["m0"][i199][-1]),
    }
    for tc, rt, rm in sl_ratio:
        ratio_conv[f"sliding {tc - 5:.0f}..{tc + 5:.0f}, total l=2"] = rt
        ratio_conv[f"sliding {tc - 5:.0f}..{tc + 5:.0f}, m=0"] = rm
    stated = [k for k in exp_conv if k.startswith("window 150..200")]
    cases = (
        ("v1 abstract, 'Limits on gravitational radiation', pack README l.109, l.281: |Psi4| ~ r^-4.8", exp_conv, 4.8, 0.05, stated),
        ("v2 section 'Gravitational radiation', figure caption, table row: |Psi4| ~ R^-4.7", exp_conv, 4.7, 0.05, stated),
        ("v1, pack README l.282: R|Psi4| drops by a factor 31", ratio_conv, 31.0, 1.0, stated),
        ("v2: R|Psi4| drops by a factor 30", ratio_conv, 30.0, 1.0, stated),
    )
    for label, table, val, tol, keys in cases:
        by_stated = [k for k in keys if abs(table[k] - val) <= tol]
        also = [k for k in table if k not in keys and abs(table[k] - val) <= tol]
        claim(label, bool(by_stated),
              f"(stated procedure: " + ", ".join(f"{k.split(', ')[1]} {table[k]:.3f}" for k in keys)
              + f"; also matched only by: {', '.join(also) if also else 'no other convention'})")
    spread = [v for k, v in exp_conv.items() if "m=0" not in k or True]
    print(f"    spread of the exponent over the declared conventions (a spread over fit choices, not a statistical error): "
          f"{min(spread):.3f} .. {max(spread):.3f}")

    # campaign README table at t = 199
    cand = {}
    for ts in (198.4, 199.2, 200.0):
        i = int(np.argmin(np.abs(t - ts)))
        a = amps["m0"][i]
        cand[t[i]] = a
    quoted_psi = np.array([3.23e-05, 6.52e-06, 2.17e-06, 7.99e-07])
    quoted_rpsi = np.array([5.16e-04, 1.57e-04, 6.93e-05, 3.20e-05])
    print("\n  campaign/README.md l.368-376 table at t = 199: the row it calls psi4 is |file|; the row it calls r*psi4 is R*|file|")
    best_t, best_err = None, np.inf
    for tt, a in cand.items():
        err = float(np.max(np.abs(a / quoted_psi - 1.0)))
        print(f"    t = {tt:6.2f}: |file| = {', '.join(fmt(v) for v in a)}   max rel. dev. from the quoted psi4 row {err:.2e}")
        if err < best_err:
            best_t, best_err = tt, err
    a = cand[best_t]
    claim("campaign README psi4 row = |file| (three digits)", best_err <= 0.005, f"(t = {best_t:.1f}, worst deviation {best_err:.2e})")
    dev2 = float(np.max(np.abs(a * RADII / quoted_rpsi - 1.0)))
    claim("campaign README r*psi4 row = R * |file| (three digits)", dev2 <= 0.005, f"(worst deviation {dev2:.2e})")
    fac = float((a * RADII)[0] / (a * RADII)[-1])
    claim("campaign README factor 16 (R16/R40 of R*|file|)", abs(fac - 16.0) <= 1.0, f"(got {fac:.2f})")
    e199 = slope(a)
    claim("campaign README psi4 ~ r^-4.0 (exponent of |file| at t = 199)", abs(-e199 - 4.0) <= 0.05, f"(got {-e199:.3f})")
    print("    so the README's 'psi4' is R*Psi4 and its 'r*psi4' is R^2*Psi4: the exponent -4.0 is the exponent of R*Psi4, "
          f"i.e. Psi4 ~ r^{e199 - 1:.2f} at t = 199, and 16 is R^2 Psi4 (R*Psi4 falls by {a[0] / a[-1]:.1f}).")

    # --- radiation tests
    print("\nITEM 1/2. is the signal a wave?  (a) flatness of R|Psi4| across shells, (b) retarded alignment of the shells")
    m = (t >= 150) & (t <= 200)
    flat = amps["m0"][m].mean(axis=0)
    print("  window-mean R|Psi4| per shell:", ", ".join(fmt(v) for v in flat), f"  max/min {flat.max() / flat.min():.1f} (wave: 1)")
    lags = []
    for ir in (1, 2, 3):
        tau, mis = lag_misfit(t, c20[:, 0].real, c20[:, ir].real, RADII[ir] - RADII[0])
        lags.append((float(RADII[ir] - RADII[0]), float(tau)))
        print(f"  Re c20: shell R={RADII[ir]:g} vs R=16: best delay {tau:5.1f} (wave: {RADII[ir] - RADII[0]:g}), misfit {mis:.3f}")

    # --- near field: tracker midpoint
    sd = load(CELL, "sector_dynamics.dat", pack)
    X = 0.5 * (sd[:, 1] + sd[:, 5])
    X = np.interp(t, sd[:, 0], X - X[0])
    print("\n  near field: midpoint drift X(t) of the two cores (sector_dynamics.dat, cols core_x_canon, core_x_phantom); "
          f"X(200) = {np.interp(200.0, t, X):.4f}")
    nf = {}
    for ir in (0, 3):
        for part, c in (("Re", c20[:, ir].real), ("Im", c20[:, ir].imag)):
            corr, spread = near_field_check(t, c, X)
            nf[(ir, part)] = (corr, spread)
            print(f"    {part} c20 at R={RADII[ir]:g}: corr with X over 50..200 = {corr:7.4f}; spread of c/X = {spread:.3f} "
                  f"(near-field criterion: corr >= 0.99 and spread <= 0.10)")
    print("    post hoc, not a criterion: spread of c/X for Re c20 at R=16 over other windows: "
          + ", ".join(f"{lo:g}..200 {near_field_check(t, c20[:, 0].real, X, lo, 200.0)[1]:.3f}" for lo in (75.0, 100.0, 150.0)))
    flat_ratio = float(flat.max() / flat.min())
    a_ok = flat_ratio <= 1.5
    b_ok = all(abs(tau - dR) <= 2.0 for dR, tau in lags)
    c_ok = all(nf[(ir, "Re")][0] >= 0.99 and nf[(ir, "Re")][1] <= 0.10 for ir in (0, 3))
    c16_ok = nf[(0, "Re")][0] >= 0.99 and nf[(0, "Re")][1] <= 0.10
    print("\n  VERDICT on the pre-written test (the signal is NOT radiation if (a) is not flat, (b) lag != dR, (c) tracks X(t)):")
    print(f"    (a) flat across shells (max/min <= 1.5): {a_ok} (max/min {flat_ratio:.1f})")
    print(f"    (b) lag = dR within 2.0 for every shell: {b_ok} (lags {[(dR, round(tau, 1)) for dR, tau in lags]})")
    print(f"    (c) tracks the near field of the accelerating quadrupole at R=16 (corr >= 0.99, c/X within 10 %): {c16_ok}; at R=40: {nf[(3, 'Re')][0] >= 0.99 and nf[(3, 'Re')][1] <= 0.10}")
    radiation = a_ok and b_ok
    print(f"    => radiation excluded by (a) and (b): {not radiation}; signal attributed to the near field by (c): {c_ok}"
          + ("" if c_ok else "  (criterion (c) NOT met: the signal stays unattributed)"))
    VERDICT.update(dict(radiation_excluded=not radiation, near_field_attributed=c_ok))
    print("    exponent of c20(R=16) against X (log-log over 50..200): "
          f"{np.polyfit(np.log(np.abs(X[(t >= 50)])), np.log(np.abs(c20[(t >= 50), 0].real)), 1)[0]:.3f}")
    j = np.where(t >= 150)[0][0]
    print(f"    c20(R=16)/X at t = {t[j]:.1f}: {c20[j, 0].real / X[j]:.3e}; at t = 100: {np.interp(100.0, t, c20[:, 0].real) / np.interp(100.0, t, X):.3e}")

    # --- junk at t = 0
    print("\n  t = 0 content (initial data, before any evolution) against the late value, per shell, m0:")
    for ir, R in enumerate(RADII):
        print(f"    R={R:g}: |file|(0) = {abs(c20[0, ir]):.3e}   |file|(199.2) = {abs(c20[np.argmin(abs(t - 199.2)), ir]):.3e}"
              f"   ratio {abs(c20[0, ir]) / abs(c20[np.argmin(abs(t - 199.2)), ir]):.2e}")

    # --- pack's wavezone_std
    print("\nITEM 1. the pack's wavezone_std (psi4_directional.dat col 6) against two recomputations from psi4_mode_l2_all.dat")
    dd = load(CELL, "psi4_directional.dat", pack)
    P = (np.abs(call) ** 2).sum(axis=2)                   # P_R per (t, shell), already includes R^2 |Psi4|^2
    A_ = RADII[None, :] * np.sqrt(P)                      # what worker.py computes: r * sqrt(P) = R^2 |Psi4|
    B_ = np.sqrt(P)                                       # R |Psi4|
    wA = A_.std(axis=1) / A_.mean(axis=1)
    wB = B_.std(axis=1) / B_.mean(axis=1)
    col = dd[:, 5]
    for lab, w in (("A  std/mean of r*sqrt(P)   (= R^2 |Psi4|, as worker.py l.171)", wA), ("B  std/mean of sqrt(P)     (= R |Psi4|)", wB)):
        mm = dd[:, 0] >= 20
        print(f"    {lab}: max rel. dev. from the file column over t >= 20: {np.max(np.abs(w[mm] / col[mm] - 1.0)):.2e}")
    pk = dd[:, 1]
    print(f"    P_total column vs mean over shells of P_R: max rel. dev. {np.max(np.abs(pk[1:] / P.mean(axis=1)[1:] - 1.0)):.2e}")
    mm = dd[:, 0] >= 20
    devA = float(np.max(np.abs(wA[mm] / col[mm] - 1.0)))
    devB = float(np.max(np.abs(wB[mm] / col[mm] - 1.0)))
    print(f"    => the column is the flatness of R^2|Psi4| (A, dev {devA:.1e}), not of R|Psi4| (B, dev {devB:.2f}). Late values: "
          f"column {col[-1]:.4f}, A {wA[-1]:.4f}, B {wB[-1]:.4f}.")
    wave = np.array([1.0, 1.0, 1.0, 1.0]) * RADII          # R^2|Psi4| of a perfect outgoing wave (R|Psi4| = const)
    print(f"    a perfect outgoing wave (R|Psi4| equal on all shells) would read A = {wave.std() / wave.mean():.4f} here, not 0; "
          "B would read 0.")
    control("wavezone_std column is reproduced by the worker.py formula (A) to 1e-9", devA <= 1e-9, f"(dev {devA:.1e})")

    # --- F2: matter on the shells (model estimate, not a pack measurement)
    kappa = math.sqrt(1.0 - 0.75 ** 2)
    sdc = load(CELL, "sector_dynamics.dat", pack)
    peak = float(sdc[0, 4])
    print("\nITEM 1. does F2 (zero matter term of Psi4) bear on R >= 16?  Model estimate of the field on the shell nearest a star")
    print(f"  Yukawa tail phi ~ phi_m (r_m/s) exp(-kappa (s - r_m)), kappa = sqrt(1 - 0.75^2) = {kappa:.4f}, phi_m = 0.05 peak, "
          f"r_m = 5.2, peak = {peak:.4g}; the star centre sits 5 from the box centre, so the shell is s = R - 5 from it")
    for R in RADII:
        s = R - 5.0
        phi = 0.05 * peak * (5.2 / s) * math.exp(-kappa * (s - 5.2))
        print(f"    R = {R:g}: field {phi:.2e} = {phi / peak:.1e} of peak; energy density ~ field^2 = {(phi / peak) ** 2:.1e} of central")

    # --- ITEM 2 luminosity
    print("\nITEM 2. luminosity IF the l=2 content were radiation: L(t) = (1/16 pi) sum_m |N_m(t)|^2, N_m = int_0^t (R Psi4_m) dt")
    dt = np.diff(t)
    for ir, R in enumerate(RADII):
        N = np.zeros((len(t), len(MS)), dtype=complex)
        for im in range(len(MS)):
            seg = 0.5 * (call[1:, ir, im] + call[:-1, ir, im]) * dt
            N[1:, im] = np.cumsum(seg)
        L = (np.abs(N) ** 2).sum(axis=1) / (16.0 * math.pi)
        E = float(np.sum(0.5 * (L[1:] + L[:-1]) * dt))
        i199 = int(np.argmin(np.abs(t - 199.2)))
        print(f"    R = {R:g}: L(199.2) = {L[i199]:.3e}   L(100) = {np.interp(100.0, t, L):.3e}   energy over the run {E:.3e}")
        if ir == 0:
            L16, E16 = L[i199], E
        if ir == 3:
            L40, E40 = L[i199], E
    print(f"    Phase 3 octupole L3 = {L3:.2e} (d = 10); README quadrupole bound {L_QUAD_README:.1e}; pair mass {M_TOT:.1e}")
    print(f"    ratio L(199.2, R=40)/L3 = {L40 / L3:.2e};  energy(R=40)/pair mass = {E40 / M_TOT:.2e};  "
          f"L differs by {L16 / L40:.1e} between R = 16 and 40 (a flux would not)")
    print(f"    VERDICT: read as radiation the R=16 modes would carry {E16 / M_TOT:.2f} of the pair's mass-energy by t = 200 and the "
          f"R=40 modes {E40 / M_TOT:.1e}, at a luminosity {L40 / L3:.1e} times the octupole budget; the power differs by "
          f"{L16 / L40:.0f} between shells that a flux would see equally. The numbers are not a luminosity.")
    VERDICT.update(L40_over_L3=float(L40 / L3), E16_over_M=float(E16 / M_TOT), E40_over_M=float(E40 / M_TOT))

    bf = load(CELL, "boundary_flux.dat", pack)
    print(f"\nITEM 2. boundary_flux.dat: net_outward_flux max |.| = {np.max(np.abs(bf[:, 1])):.3e}, "
          f"integral over the run = {np.trapezoid(bf[:, 1], bf[:, 0]):.3e}; psi4_boundary_amp t=0 {bf[0, 2]:.3e}, last {bf[-1, 2]:.3e}")

    # CSV for the raw folder
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "psi4_falloff_fits.csv"), "w") as f:
        f.write("amplitude,exponent_Psi4,exponent_RPsi4,ratio_R16_R40_of_RPsi4\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]:.6f},{r[2]:.6f},{r[3]:.6f}\n")
    with open(os.path.join(out, "psi4_sliding_exponents.csv"), "w") as f:
        f.write("t_center,exponent_Psi4_m0,exponent_Psi4_total\n")
        for (tc, e0), (_, e1) in zip(sliding(t, amps["m0"], "psi4", step=5.0), sliding(t, amps["total l=2"], "psi4", step=5.0)):
            f.write(f"{tc:.1f},{e0:.5f},{e1:.5f}\n")


def main():
    global PACK, OUT, FIT_RADII, DROP_R
    ap = argparse.ArgumentParser()
    ap.add_argument("--pack", default=PACK)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    mut = a.mutate.replace("--mutate=", "")
    if mut == "drop_r":
        DROP_R = True
    elif mut == "radii":
        FIT_RADII = np.array([14.0, 30.0, 40.0, 56.0])
    elif mut not in ("", "shuffle"):
        print(f"unknown mutation {mut}")
        sys.exit(3)
    t, _ = read_l2m0(a.pack)
    run_planted(t, shuffle=(mut == "shuffle"))
    if FAILS:
        print(f"\nCONTROL FAIL ({len(FAILS)}): " + "; ".join(FAILS[:6]) + (" ..." if len(FAILS) > 6 else ""))
        sys.exit(1)
    real_run(a.pack, a.out)
    if FAILS:
        print(f"\nCONTROL FAIL: {FAILS}")
        sys.exit(1)
    if DISCREP:
        print(f"\nDISCREPANCIES ({len(DISCREP)}):")
        for d in DISCREP:
            print("  -", d)
        sys.exit(2)
    print("\nall controls pass, all claims reproduced")


if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(3)
