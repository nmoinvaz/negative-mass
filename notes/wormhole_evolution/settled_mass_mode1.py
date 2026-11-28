#!/usr/bin/env python3
"""Is e12's first-order mode roundoff or a common offset of p*_h? (#340). D = 4, family G, B = 0.1.

#318's LIFE measures the first-order mode m1 = D/delta of a pair's mean (D = centre - p_c, the pair is centre -/+ delta, a = centre - delta collapses, b = centre + delta expands)
from the later crossing times of the two throats: T_b - T_a = c(delta) - (1/lambda) ln((delta + D)/(delta - D)), so m1 = -tanh(lambda (dT - c(delta))/2), c(delta) the linear trend of dT
in log10 delta over e7-e10 of the Mac's stored scan and lambda from the gain of T per decade there. This driver reads that relation (a) on #285's stored runs (the Windows laptop,
eight ulp-noise realizations and one noise-free, at the Mac's p*_h and each at its own: `runs/`, `runs_self/`) and (b) on pairs run here at shifted centres.

    python3 settled_mass_mode1.py planted [--mutate=NAME]                           the planted first-order mode through the measurement (PL3)
    python3 settled_mass_mode1.py analyze --raw=DIR [--part=1|2|all] [--runs=DIR] [--mutate=NAME] [--baseline=FILE]
    python3 settled_mass_mode1.py centre --shift=S --e=E --out=DIR --pstore=DIR      one pair at the Mac's p*_h + S (a pstar folder holding the shifted centre is written first)

Status words as in AGENTS.md: every number is numerical evidence. The measurement is #318's LIFE reimplemented from its formula (no import of settled_mass_second.py); the numbers it must
reproduce are parsed from settled_mass_second_output.txt (check R318).
"""
import glob
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
RAW_ROOT = os.path.expanduser("~/Source/negative-mass-raw")
I266, I267, I285 = (os.path.join(RAW_ROOT, x) for x in ("I266-mac", "I267-mac", "I285-win"))
SQ2 = math.sqrt(2.0)
TAG = "G_B0.1"
KA1, KA2, KB1, KB2 = "c:0.75", "c:0.5", "e:2.0", "e:3.0"       # the collapse side (a) and expansion side (b) levels of r_min
FIT_E = (7, 8, 9, 10)                                           # the scan's points of the trend: e7, B0.1 (I266's delta = 1e-8), e9, e10
LAMBDA_118, LAM_PRINTED = 1.1466, 1.1466
BAR_PL, BAR_SLOPE, BAR_SHIFT, NSIG = 0.05, 0.20, 0.20, 2.0
MUT = None
BASE = set()
results = []


def mut(name):
    return MUT == name


def check(cid, text, ok, detail="", ph=False):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok, ph))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {'REPORTED, gates nothing: ' if ph else ''}{text}" + (f"  ({detail})" if detail else ""), flush=True)


def finish(t0):
    nfail = sum(1 for _, ok, ph in results if ok is False and not ph)
    nph = sum(1 for _, ok, ph in results if ok is False and ph)
    print(f"\n{len(results)} checks ({sum(1 for _, _, ph in results if ph)} reported, gating nothing), {nfail} gating checks failed, {nph} non-gating checks failed; {time.time() - t0:.0f} s")
    if MUT is not None:
        fired = sorted({c for c, ok, ph in results if ok is False})
        new = sorted(set(fired) - BASE)
        want = sorted(set(MUTATIONS.get(MUT, [])) - BASE)
        print(f"mutation {MUT}: fired {fired}; failing without a mutation (--baseline) {sorted(BASE)}; newly fired {new}, declared {want}: {'MATCH' if new == want else 'DIFFERENT'}")
        return 0 if new == want else 1
    return 1 if nfail else 0


# --------------------------------------------------------------------------------------------------------------------
# the measurement: crossing indices -> times -> dT -> m1 (#318's LIFE)
# --------------------------------------------------------------------------------------------------------------------
def times(ca, cb, h):
    """The four crossing times (slice index x h/sqrt2; the constant offset of the index cancels in dT and in the gain): collapse c:0.75, c:0.5 of side a, expansion e:2.0, e:3.0 of side b."""
    t_ = lambda k: k * h / SQ2          # noqa: E731
    return dict(a1=t_(ca[KA1]), a2=t_(ca[KA2]), b1=t_(cb[KB1]), b2=t_(cb[KB2]))


def dts(T):
    """dT1 = T_b(e:2.0) - T_a(c:0.75), dT2 = T_b(e:3.0) - T_a(c:0.5)."""
    if mut("dt_swap"):
        return T["b1"] - T["a2"], T["b2"] - T["a1"]
    return T["b1"] - T["a1"], T["b2"] - T["a2"]


def fit_scan(lgd, Ts):
    """lambda from the gain of T per decade of delta over the scan points, the linear trends of dT1, dT2 in log10 delta (all on FIT_E's points)."""
    lg = np.asarray(lgd, float)
    ta = np.array([T["a1"] for T in Ts])
    tb = np.array([T["b1"] for T in Ts])
    gain, gain_b = -np.polyfit(lg, ta, 1)[0], -np.polyfit(lg, tb, 1)[0]
    lam = math.log(10.0) / (0.5 * (gain + gain_b)) * (0.5 if mut("lam_off") else 1.0)
    d = np.array([dts(T) for T in Ts])
    cs = [np.polyfit(lg, d[:, 0], 1), np.polyfit(lg, d[:, 1], 1)]
    if mut("trend_off"):
        cs = [np.array([0.0, d[-1, 0]]), np.array([0.0, d[-1, 1]])]
    return dict(lam=lam, gain=(gain, gain_b), c=cs, scatter=[float(np.max(np.abs(d[:, j] - np.polyval(cs[j], lg)))) for j in (0, 1)])


def m1_of(T, e, fit):
    """The two m1 (crossing pairs 1, 2) of a pair with crossing times T at delta = 10^-e: m1 = -tanh(lambda (dT - c(delta))/2)."""
    d = dts(T)
    sg = -1.0 if mut("m1_sign") else 1.0
    return [sg * -math.tanh(0.5 * fit["lam"] * (d[j] - float(np.polyval(fit["c"][j], -e)))) for j in (0, 1)]


def cross_of(d):
    m = json.load(open(os.path.join(d, "member", "member.json")))
    return m["cross_a"], m["cross_b"]


def scan_dirs(h):
    """The Mac's stored scan at h (read only): I267's e7, e9, e10, e11, e12 and I266's B = 0.1 pair (delta = 1e-8), as #318's E_SCAN."""
    out = {}
    for e in (7, 9, 10, 11, 12):
        out[e] = f"{I267}/runs/{TAG}/h{h:g}/e{e}"
    out[8] = f"{I266}/runs/{TAG}/h{h:g}"
    return out


def mac_scan(h):
    dd = scan_dirs(h)
    T = {e: times(*cross_of(d), h) for e, d in dd.items()}
    fit = fit_scan([-e for e in FIT_E], [T[e] for e in FIT_E])
    return T, fit


# --------------------------------------------------------------------------------------------------------------------
# the planted case: crossing indices from the exact solution of x' = lam x + beta x^2 + gamma x^3 (quadrature, independent of the estimator)
# --------------------------------------------------------------------------------------------------------------------
PL = dict(lam=1.1466, beta=0.10, gamma=0.30, lev_a=(0.05, 0.02), lev_b=(0.88, 1.85), drift=(0.0071, 0.0046), k=1.0)


def t_cross(alpha, X, sgn):
    """Time for the mode x(0) = alpha (|alpha| << 1, sign sgn) to reach |x| = X: T = int du/(lam + beta s e^u + gamma e^{2u}) over u = ln|x| (exact; scipy quad)."""
    from scipy.integrate import quad
    lam, be, ga = PL["lam"], PL["beta"], PL["gamma"]
    f = lambda u: 1.0 / (lam + be * sgn * math.exp(u) + ga * math.exp(2 * u))          # noqa: E731
    u0, u1 = math.log(abs(alpha)), math.log(X)
    pts = [p for p in range(int(math.ceil(u0)), int(math.floor(u1)) + 1)]
    v, _ = quad(f, u0, u1, points=pts or None, epsabs=1e-13, epsrel=1e-13, limit=400)
    return v


def planted_cross(e, m1, h, rng):
    """The pair at delta = 10^-e with the planted first-order mode m1: amplitudes a: -(delta - D), b: +(delta + D) (D = m1 delta), the exact crossing times of the four levels (plus the planted drift of the
    expansion side's time per decade of delta, log-linear), a random sub-step phase for each, quantized to the slice index as the sweep's first slice at or past the level; as member.json's cross_a, cross_b."""
    delta = 10.0 ** (-e)
    D = m1 * delta * (1.2 if mut("plant_scale") else 1.0)
    dt = h / SQ2
    amp_a, amp_b = -(delta - D) * PL["k"], (delta + D) * PL["k"]
    ca, cb = {}, {}
    for key, X in zip((KA1, KA2), PL["lev_a"]):
        T = t_cross(amp_a, X, -1.0)
        ca[key] = int(math.ceil((T + rng.uniform(0.0, dt)) / dt))
    for j, (key, X) in enumerate(zip((KB1, KB2), PL["lev_b"])):
        T = t_cross(amp_b, X, +1.0) + PL["drift"][j] * math.log10(delta * 1e10) * (0.0 if mut("plant_nodrift") else 1.0)
        cb[key] = int(math.ceil((T + rng.uniform(0.0, dt)) / dt))
    return ca, cb


def planted_check(h=0.005, nseed=16):
    """PL3: for planted m1 at e12 (and e11) over nseed random sub-step phases, the scan e7-e10 planted with m1 = 0, through times -> fit_scan -> m1_of."""
    print(f"== PL3: planted first-order mode through the measurement (h = {h:g}; lambda {PL['lam']}, beta {PL['beta']}, gamma {PL['gamma']}; levels a {PL['lev_a']}, b {PL['lev_b']}; planted drift of dT per decade {PL['drift']}; {nseed} phase seeds)")
    worst, rms_max, rows = 0.0, 0.0, []
    ok_all = True
    for m_pl in (-0.14, -0.045, 0.0, 0.045, 0.14):
        rec = {11: [[], []], 12: [[], []]}
        for sd in range(nseed):
            rng = np.random.default_rng(3400 + sd)
            Tsc = {e: times(*planted_cross(e, 0.0, h, rng), h) for e in FIT_E}
            fit = fit_scan([-e for e in FIT_E], [Tsc[e] for e in FIT_E])
            for e in (11, 12):
                mm = m_pl if e == 12 else 0.0
                T = times(*planted_cross(e, mm, h, rng), h)
                v = m1_of(T, e, fit)
                for j in (0, 1):
                    rec[e][j].append(v[j])
        for e in (12, 11):
            for j in (0, 1):
                if e == 11 and m_pl != 0.0:
                    continue                                    # the e11 null is the same for every planted e12 (same seeds): printed and checked once
                a = np.array(rec[e][j])
                mp = m_pl if e == 12 else 0.0
                mean, rms = float(a.mean()), float(a.std(ddof=1))
                err = abs(mean - mp)
                tol = BAR_PL * abs(mp) if mp != 0 else 0.002
                ok = err <= tol and rms <= 0.004
                ok_all &= ok
                worst = max(worst, err / tol)
                rms_max = max(rms_max, rms)
                rows.append((e, j + 1, mp, mean, rms, err, tol, ok))
                print(f"    e{e} pair {j + 1}: planted {mp:+.3f}, recovered mean {mean:+.4f} (sd {rms:.4f} over {nseed} phases), error {err:.4f} against {'5 % ' if mp != 0 else ''}tolerance {tol:.4f}: {'ok' if ok else 'MISS'}")
    check("PL3", "the planted first-order mode (m1 = -0.14, -0.045, 0, +0.045, +0.14 at e12; 0 at e11) is recovered to 5 % (0.002 for 0) in the mean over 16 phase seeds, scatter <= 0.004", ok_all,
          f"worst error/tolerance {worst:.2f}; largest scatter {rms_max:.4f}")
    return rows


def planted_curvature(h=0.005, nseed=16, curv=0.002):
    """Reported, gates nothing: the bias of m1(e12) from a planted curvature of dT in log10 delta (curv per decade^2 about e8.5, both crossing pairs, same sign), which the linear trend of e7-e10 cannot see."""
    rows = []
    for j in (0, 1):
        a = []
        for sd in range(nseed):
            rng = np.random.default_rng(3400 + sd)
            Tsc = {e: times(*planted_cross(e, 0.0, h, rng), h) for e in FIT_E}
            for e in FIT_E:
                Tsc[e]["b1" if j == 0 else "b2"] += curv * (-e + 8.5) ** 2
            fit = fit_scan([-e for e in FIT_E], [Tsc[e] for e in FIT_E])
            T = times(*planted_cross(12, 0.0, h, rng), h)
            T["b1" if j == 0 else "b2"] += curv * (-12 + 8.5) ** 2
            a.append(m1_of(T, 12, fit)[j])
        rows.append(float(np.mean(a)))
    print(f"    extrapolation bias: a planted curvature of {curv:g} per decade^2 in dT (about e8.5) moves m1(e12) by {rows[0]:+.4f} (pair 1), {rows[1]:+.4f} (pair 2); per unit curvature {rows[0] / curv:+.2f}, {rows[1] / curv:+.2f}")
    return rows


# --------------------------------------------------------------------------------------------------------------------
# parse #318's printed LIFE numbers (independent of this code)
# --------------------------------------------------------------------------------------------------------------------
def parse318():
    txt = open(os.path.join(HERE, "settled_mass_second_output.txt")).read()
    lam = float(re.search(r"lambda = ln 10 / mean = ([0-9.]+) per unit t", txt).group(1))
    mm = re.findall(r"m1 = -tanh\(lambda dev / 2\): e11 ([+-][0-9.]+), e12 ([+-][0-9.]+)", txt)
    return dict(lam=lam, e11=[float(a) for a, _ in mm], e12=[float(b) for _, b in mm])


def check_r318():
    T, fit = mac_scan(0.005)
    pr = parse318()
    v11, v12 = m1_of(T[11], 11, fit), m1_of(T[12], 12, fit)
    ok = abs(fit["lam"] - pr["lam"]) <= 5e-5 and all(abs(a - b) <= 5e-5 for a, b in zip(v12, pr["e12"])) and all(abs(a - b) <= 5e-5 for a, b in zip(v11, pr["e11"]))
    print(f"    Mac scan at h = 0.005 (my code): lambda {fit['lam']:.4f} (printed {pr['lam']:.4f}); e11 {v11[0]:+.4f} {v11[1]:+.4f} (printed {pr['e11'][0]:+.4f} {pr['e11'][1]:+.4f}); e12 {v12[0]:+.4f} {v12[1]:+.4f} (printed {pr['e12'][0]:+.4f} {pr['e12'][1]:+.4f}); in-fit scatter of dT {fit['scatter'][0]:.4f}, {fit['scatter'][1]:.4f}")
    check("R318", "this code's LIFE on the Mac's stored scan reproduces #318's printed lambda, m1(e11), m1(e12) (both crossing pairs) to 5e-5", ok)
    return T, fit


MUTATIONS = {      # name: the checks it newly fails; computed in development (raw I340-mac dev/) before being declared in the README stage 2
}


def main():
    argv = sys.argv[1:]
    cmd = argv[0] if argv else "help"
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv[1:])
    global MUT
    if "mutate" in opts:
        MUT = opts["mutate"]
        if "baseline" in opts:
            BASE.update(ln.split("]", 1)[1].split(":", 1)[0].strip() for ln in open(opts["baseline"]) if ln.startswith("[FAIL]"))
    import platform
    t0 = time.time()
    print(f"settled_mass_mode1.py {cmd} {opts}: numpy {np.__version__}, python {platform.python_version()}, {platform.node()}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "planted":
        check_r318()
        planted_check()
        planted_curvature()
        sys.exit(finish(t0))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
