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


# --------------------------------------------------------------------------------------------------------------------
# part 1: #285's stored runs
# --------------------------------------------------------------------------------------------------------------------
H_LIST, E_LIST = (0.005, 0.01), (12, 11)
MAC_BRACKET_318 = (0.014860254854163483, 0.014860254854169168)
ROWS1, ROWS2 = {}, {}           # the rows of the last part 1 and part 2 (read by the graph script)


def pstar_of(root, h):
    return json.load(open(f"{root}/runs/{TAG}/h{h:g}/pstar/summary.json" if root == I267 else f"{root}/{TAG}/h{h:g}/pstar/summary.json"))


def realizations(h, e, kind, fits):
    """The nine realizations of #285 (n64_s1..8 noisy, n0_s0 noise-free) at (h, delta = 1e-e) in `runs` or `runs_self`: own p*_h, the centre used, D = centre - own p*_h (the Mac's p*_h in `runs`, the own in `runs_self`),
    x = D/delta, and m1 of the two crossing pairs. `fits` is the Mac's scan at this h (T, fit)."""
    mac = pstar_of(I267, h)
    rows = []
    for d in sorted(glob.glob(f"{I285}/runs/n*_s*")):
        nm = os.path.basename(d)
        own = pstar_of(d, h)
        mdir = f"{I285}/{'runs' if kind == 'runs' else 'runs_self'}/{nm}/{TAG}/h{h:g}/e{e}"
        if mut("run_miss") and nm == "n64_s3":
            mdir += "_missing"
        if not os.path.exists(f"{mdir}/member/member.json"):
            rows.append(dict(nm=nm, missing=True))
            continue
        mj = json.load(open(f"{mdir}/member/member.json"))
        ca, cb = mj["cross_a"], mj["cross_b"]
        T = times(ca, cb, h)
        delta = 10.0 ** (-e)
        D = float(Fraction(mac["ps"]) - Fraction(own["ps"])) if kind == "runs" else 0.0
        v = m1_of(T, e, fits[1])
        rows.append(dict(nm=nm, noisy=nm != "n0_s0", missing=False, ps_used=mj["ps"], ps_own=own["ps"], ps_mac=mac["ps"], width=own["hi"] - own["lo"], D=D, x=D / delta, m1=v, m1m=0.5 * (v[0] + v[1])))
    return rows


def ols(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    sxx = float(np.sum((x - x.mean()) ** 2))
    sl = float(np.sum((x - x.mean()) * (y - y.mean())) / sxx)
    ic = float(y.mean() - sl * x.mean())
    res = y - ic - sl * x
    s2 = float(np.sum(res ** 2) / (n - 2))
    return dict(slope=sl, icpt=ic, se_slope=math.sqrt(s2 / sxx), se_icpt=math.sqrt(s2 * (1.0 / n + x.mean() ** 2 / sxx)), rms=math.sqrt(s2), n=n)


def xs_of(rows):
    """D_k/delta of the rows in order, with the convention mutations: d_sign flips the sign of D, own_perm gives each realization its neighbour's offset."""
    x = [r["x"] for r in rows]
    if mut("d_sign"):
        x = [-v for v in x]
    if mut("own_perm"):
        x = x[1:] + x[:1]
    return x


def slope_of(rows, key="m1m", sel=lambda r: True):
    rr = [r for r in rows if sel(r)]
    y = [r[key] if key in ("m1m",) else r["m1"][key] for r in rr]
    return ols(xs_of(rr), y)


def planted_s1(rows, sd=0.005):
    """PL4: S1's code on planted `runs` data with the real offsets x_k: m1 = x_k (slope 1), 0, -x_k plus a noise of sd 0.005; only the first may pass the window [0.8, 1.2]."""
    rng = np.random.default_rng(3401)
    xt = np.array([r["x"] for r in rows])
    ok, det = True, []
    for lab, y0, want in (("slope +1", xt, True), ("slope 0", 0.0 * xt, False), ("slope -1", -xt, False)):
        f = ols(xs_of(rows), y0 + rng.normal(0.0, sd, len(xt)))
        got = abs(f["slope"] - 1.0) <= BAR_SLOPE
        ok &= (got == want)
        det.append(f"{lab}: slope {f['slope']:+.3f} +- {f['se_slope']:.3f} ({'in' if got else 'out'})")
    check("PL4", "S1's code on planted data with the real offsets x_k and noise sd 0.005: slope +1 is inside the window [0.8, 1.2], slope 0 and -1 are outside", ok, "; ".join(det))


def power_s1(rows, sd, n=20000):
    """Reported: the chance that S1's window [0.8, 1.2] holds for the real offsets x_k and a noise of sd `sd` (the roundoff scatter), for a true slope of 1 and of 0."""
    rng = np.random.default_rng(3402)
    x = np.array(xs_of(rows))
    sxx = float(np.sum((x - x.mean()) ** 2))
    out = {}
    for tr in (1.0, 0.0):
        sl = []
        for _ in range(n):
            y = tr * x + rng.normal(0.0, sd, len(x))
            sl.append(float(np.sum((x - x.mean()) * (y - y.mean())) / sxx))
        sl = np.array(sl)
        out[tr] = float(np.mean(np.abs(sl - 1.0) <= BAR_SLOPE))
    print(f"    S1's resolving power (noise sd {sd:.4f}, the real x_k, se of the slope {sd / math.sqrt(sxx):.2f}): P(slope within [0.8, 1.2]) = {out[1.0]:.3f} if the true slope is 1, {out[0.0]:.3f} if it is 0")
    return out


def fmt_fit(f):
    return f"slope {f['slope']:+.3f} +- {f['se_slope']:.3f}, intercept {f['icpt']:+.4f} +- {f['se_icpt']:.4f}, rms residual {f['rms']:.4f} (n = {f['n']})"


def part1():
    print("\n== Part 1: #285's stored runs (the Windows laptop), m1 by the Mac's lambda and c(delta) at the same h")
    macs = {h: mac_scan(h) for h in H_LIST}
    for h in H_LIST:
        T, fit = macs[h]
        print(f"    Mac scan h = {h:g}: lambda {fit['lam']:.4f}, in-fit scatter of dT {fit['scatter'][0]:.4f}, {fit['scatter'][1]:.4f}; Mac's own m1 e11 {m1_of(T[11], 11, fit)[0]:+.4f} {m1_of(T[11], 11, fit)[1]:+.4f}, e12 {m1_of(T[12], 12, fit)[0]:+.4f} {m1_of(T[12], 12, fit)[1]:+.4f}")
    allrows, okdata, bad = {}, True, []
    for h in H_LIST:
        for e in E_LIST:
            for kind in ("runs", "runs_self"):
                kk = "runs_self" if (mut("self_as_runs") and kind == "runs") else kind
                rr = realizations(h, e, kk, macs[h])
                if mut("self_as_runs") and kind == "runs":
                    rs = realizations(h, e, "runs", macs[h])
                    for a, b_ in zip(rr, rs):
                        a["x"], a["D"] = b_["x"], b_["D"]
                allrows[(h, e, kind)] = rr
                miss = [r["nm"] for r in rr if r["missing"]]
                if miss or len(rr) != 9:
                    okdata, bad = False, bad + [f"{kind} h{h:g} e{e}: missing {miss}"]
                    continue
                for r in rr:
                    mac_ps, own_ps = r["ps_mac"], r["ps_own"]
                    if kind == "runs" and r["ps_used"] != mac_ps:
                        okdata, bad = False, bad + [f"{r['nm']} runs h{h:g} e{e}: ps {r['ps_used']!r} is not the Mac's {mac_ps!r}"]
                    if kind == "runs_self" and r["ps_used"] != own_ps:
                        okdata, bad = False, bad + [f"{r['nm']} runs_self h{h:g} e{e}: ps {r['ps_used']!r} is not its own {own_ps!r}"]
                    if abs(r["width"] - 5.68e-15) > 1e-16:
                        okdata, bad = False, bad + [f"{r['nm']} bisection width {r['width']:.3e}"]
    mac05 = pstar_of(I267, 0.005)
    okdata &= (mac05["lo"], mac05["hi"]) == MAC_BRACKET_318
    check("DATA", "all 2 sets x 9 realizations x 2 h x 2 delta pairs exist; `runs` pairs sit at the Mac's p*_h and `runs_self` pairs at the realization's own; every bisection is one step wide; the Mac's bracket is #318's", okdata, "; ".join(bad[:4]))
    if not okdata:
        return {}, macs
    for h in H_LIST:
        for e in E_LIST:
            delta = 10.0 ** (-e)
            print(f"\n    h = {h:g}, delta = 1e-{e}: realization | own p*_h - Mac's | x = D/delta (runs) | m1 runs: pair 1, pair 2, mean | m1 runs_self: pair 1, pair 2, mean")
            for a, b_ in zip(allrows[(h, e, "runs")], allrows[(h, e, "runs_self")]):
                if a["missing"] or b_["missing"]:
                    continue
                print(f"      {a['nm']:<7} {a['ps_own'] - a['ps_mac']:+.3e}  {a['x']:+.4f}  | {a['m1'][0]:+.4f} {a['m1'][1]:+.4f} {a['m1m']:+.4f}  | {b_['m1'][0]:+.4f} {b_['m1'][1]:+.4f} {b_['m1m']:+.4f}")
    out = {}
    for h in H_LIST:
        for e in E_LIST:
            delta = 10.0 ** (-e)
            rr, rs = allrows[(h, e, "runs")], allrows[(h, e, "runs_self")]
            if any(r["missing"] for r in rr + rs):
                continue
            f9 = slope_of(rr)
            f8 = slope_of(rr, sel=lambda r: r["noisy"])
            fp = [slope_of(rr, key=j) for j in (0, 1)]
            sd = {k: float(np.std([r["m1"][k] if k in (0, 1) else r["m1m"] for r in rs if r["noisy"]], ddof=1)) for k in (0, 1, "m")}
            sd9 = float(np.std([r["m1m"] for r in rs], ddof=1))
            mean8 = {k: float(np.mean([r["m1"][k] if k in (0, 1) else r["m1m"] for r in rs if r["noisy"]])) for k in (0, 1, "m")}
            out[(h, e)] = dict(f9=f9, f8=f8, fp=fp, sd=sd, sd9=sd9, mean8=mean8)
            print(f"\n    (h {h:g}, delta 1e-{e}) runs: mean of two pairs, nine realizations: {fmt_fit(f9)}")
            print(f"        eight noisy only: {fmt_fit(f8)}; pair 1: slope {fp[0]['slope']:+.3f} +- {fp[0]['se_slope']:.3f}; pair 2: slope {fp[1]['slope']:+.3f} +- {fp[1]['se_slope']:.3f}")
            print(f"        runs_self (D = 0): eight noisy m1 mean {mean8['m']:+.4f} (pair 1 {mean8[0]:+.4f}, pair 2 {mean8[1]:+.4f}), sample sd {sd['m']:.4f} (pair 1 {sd[0]:.4f}, pair 2 {sd[1]:.4f}), sd of the nine {sd9:.4f}; sd x delta = {sd['m'] * delta:.2e}")
            print(f"        runs: mean m1 {np.mean([r['m1m'] for r in rr]):+.4f}, mean x {np.mean([r['x'] for r in rr]):+.4f}, sd x {np.std([r['x'] for r in rr], ddof=1):.4f}")
    k = (0.005, 12)
    planted_s1(allrows[(0.005, 12, "runs")])
    power_s1(allrows[(0.005, 12, "runs")], out[k]["sd"]["m"])
    s1 = out[k]["f9"]
    check("S1", "runs, h = 0.005, delta = 1e-12, nine realizations: the OLS slope of m1 on D_k/delta is within 20 % of 1", abs(s1["slope"] - 1.0) <= BAR_SLOPE, fmt_fit(s1))
    for kk in out:
        if kk != k:
            check(f"S1c-h{kk[0]:g}-e{kk[1]}", f"runs, h = {kk[0]:g}, delta = 1e-{kk[1]}: the slope of m1 on D_k/delta within 20 % of 1", abs(out[kk]["f9"]["slope"] - 1.0) <= BAR_SLOPE, fmt_fit(out[kk]["f9"]), ph=True)
    T, fit = macs[0.005]
    mac_m1 = m1_of(T[12], 12, fit)
    sd = out[k]["sd"]
    sdm = 0.25 if mut("v12_sd") else 1.0
    within = [abs(mac_m1[j]) <= NSIG * sd[j] * sdm for j in (0, 1)]
    check("V12", "e12's m1 of the Mac (both crossing pairs) is within 2 sd of the roundoff scatter (the eight realizations at their own p*_h, h = 0.005, delta = 1e-12), i.e. roundoff", all(within),
          f"Mac {mac_m1[0]:+.4f}, {mac_m1[1]:+.4f}; sd {sd[0]:.4f}, {sd[1]:.4f}; |m1|/sd {abs(mac_m1[0]) / sd[0]:.2f}, {abs(mac_m1[1]) / sd[1]:.2f}")
    mn, sdm_ = out[k]["mean8"], out[k]["sd"]
    check("ZERO", "the eight realizations' mean m1 at their own p*_h is within 2 sd/sqrt(8) of 0 (the const's zero is right), pair 1 and pair 2", all(abs(mn[j]) <= NSIG * sdm_[j] / math.sqrt(8) for j in (0, 1)),
          f"means {mn[0]:+.4f}, {mn[1]:+.4f} against {NSIG * sdm_[0] / math.sqrt(8):.4f}, {NSIG * sdm_[1] / math.sqrt(8):.4f}", ph=True)
    within_m = [abs(mac_m1[j] - mn[j]) <= NSIG * sdm_[j] for j in (0, 1)]
    check("V12m", "e12's m1 of the Mac within 2 sd of the realizations' own mean (the verdict centred on the mean)", all(within_m), f"differences {mac_m1[0] - mn[0]:+.4f}, {mac_m1[1] - mn[1]:+.4f}", ph=True)
    sc = out[(0.005, 11)]["sd"]["m"] * 1e-11 / (out[k]["sd"]["m"] * 1e-12)
    check("SCAL", "sd(m1) x delta at 1e-11 over that at 1e-12 (h = 0.005) is within a factor 2 of 1 (a roundoff of the threshold in p scales as 1/delta)", 0.5 <= sc <= 2.0, f"ratio {sc:.2f}", ph=True)
    ROWS1.update(allrows)
    ph = posthoc1(allrows)
    for e in E_LIST:
        PART1_SD8[e] = out[(0.005, e)]["sd"]["m"]
    return out, macs


def posthoc1(allrows):
    """POST HOC (added after the first development run of part 1, gates nothing): (i) the pair at the Mac's p*_h and the pair at the realization's own p*_h share the realization's roundoff, so
    Delta_k = m1(runs) - m1(runs_self) = D_k/delta + (the difference of the two pairs' roundoff); (ii) the effective offset D_eff = m1 x delta of a `runs_self` pair of one realization at delta = 1e-11 against 1e-12."""
    print("\n== Part 1, post hoc (added after the first development run; gates nothing)")
    res = {}
    for h in H_LIST:
        for e in E_LIST:
            rr, rs = allrows[(h, e, "runs")], allrows[(h, e, "runs_self")]
            if any(r["missing"] for r in rr + rs):
                continue
            x = np.array(xs_of(rr))
            dl = np.array([a["m1m"] - b_["m1m"] for a, b_ in zip(rr, rs)])
            f = ols(x, dl)
            res[(h, e)] = f
            r1 = float(np.sqrt(np.mean((dl - x) ** 2)))
            print(f"    (h {h:g}, delta 1e-{e}) Delta_k = m1(runs) - m1(runs_self) against x_k: {fmt_fit(f)}; mean Delta {dl.mean():+.4f} against mean x {x.mean():+.4f}; rms of Delta - x {r1:.4f}")
    k = (0.005, 12)
    if k in res:
        f = res[k]
        check("PAIRED", "runs minus runs_self (paired by realization), h = 0.005, delta = 1e-12: the slope of Delta on D_k/delta is within 20 % of 1", abs(f["slope"] - 1.0) <= BAR_SLOPE, fmt_fit(f), ph=True)
    for h in H_LIST:
        a12 = np.array([r["m1m"] * 1e-12 for r in allrows[(h, 12, "runs_self")]])
        a11 = np.array([r["m1m"] * 1e-11 for r in allrows[(h, 11, "runs_self")]])
        fc = ols(a11, a12)
        cc = float(np.corrcoef(a11, a12)[0, 1])
        print(f"    h = {h:g}, runs_self: D_eff = m1 delta of each realization, delta = 1e-12 against 1e-11 (nine): correlation {cc:+.3f}, slope {fc['slope']:+.3f} +- {fc['se_slope']:.3f}; mean D_eff {a12.mean():+.2e} (1e-12), {a11.mean():+.2e} (1e-11); sd {a12.std(ddof=1):.2e}, {a11.std(ddof=1):.2e}")
        if h == 0.005:
            check("CORR", "runs_self, h = 0.005: the effective offset D_eff = m1 delta of a realization at delta = 1e-12 and 1e-11 correlates (r > 0.7: the offset is the realization's, not each pair's)", cc > 0.7, f"r = {cc:+.3f}", ph=True)
    return res


# --------------------------------------------------------------------------------------------------------------------
# part 2: pairs run here at shifted centres
# --------------------------------------------------------------------------------------------------------------------
CENTRES = (("z0", "0"), ("p1e-14", "1e-14"), ("m1e-14", "-1e-14"), ("p4e-14", "4e-14"), ("m4e-14", "-4e-14"), ("p7e-14", "7e-14"), ("m7e-14", "-7e-14"),
           ("p1e-13", "1e-13"), ("m1e-13", "-1e-13"), ("p2e-13", "2e-13"), ("m2e-13", "-2e-13"))
ISSUE4 = ("p1e-14", "m1e-14", "p4e-14", "m4e-14")
H2 = 0.005


def prep_cmd(raw):
    """Writes pstore/<label>/G_B0.1/h0.005/pstar/summary.json (the Mac's bisection with `ps` moved by the shift) and centres.json (the shift actually realized as a float centre minus the Mac's ps, exact)."""
    mac = pstar_of(I267, H2)
    out = {}
    for lab, nom in CENTRES:
        ps_new = float(Fraction(mac["ps"]) + Fraction(nom))
        eff = float(Fraction(ps_new) - Fraction(mac["ps"]))
        d = os.path.join(raw, "pstore", lab, TAG, f"h{H2:g}", "pstar")
        os.makedirs(d, exist_ok=True)
        json.dump(dict(mac, ps=ps_new, shift_nominal=nom, shift_eff=eff, ps_mac=mac["ps"], note="the Mac's p*_h of I267-mac with ps moved by the shift (#340); lo, hi are the Mac's"), open(os.path.join(d, "summary.json"), "w"), indent=1)
        out[lab] = dict(nominal=float(nom), eff=eff, ps=ps_new)
        print(f"    {lab}: ps {ps_new!r}, shift nominal {nom}, realized {eff:+.6e}")
    json.dump(out, open(os.path.join(raw, "centres.json"), "w"), indent=1)


def load_member(d):
    mj = json.load(open(f"{d}/member/member.json"))
    return mj, dict(np.load(f"{d}/member/locus.npz"))


def check_devrec(runs, devref):
    """DEVREC: the pairs of record equal the development pairs bit for bit (crossing indices, ps, locus arrays), all 22."""
    bad = []
    for lab, _ in CENTRES:
        for e in (12, 11):
            try:
                a, la = load_member(f"{runs}/{lab}/h{H2:g}/e{e}")
                b_, lb = load_member(f"{devref}/{lab}/h{H2:g}/e{e}")
            except OSError:
                bad.append(f"{lab} e{e} (missing)")
                continue
            if not (a["cross_a"] == b_["cross_a"] and a["cross_b"] == b_["cross_b"] and a["ps"] == b_["ps"] and set(la) == set(lb) and all(np.array_equal(la[k], lb[k]) for k in la)):
                bad.append(f"{lab} e{e}")
    check("DEVREC", "the 22 pairs of record equal the development pairs (crossing indices, ps, locus arrays) bit for bit", not bad, ", ".join(bad[:6]))


def part2(raw, runs, macs, devref=None):
    print(f"\n== Part 2: pairs at the Mac's p*_h + s, h = {H2:g} (runs from {runs})")
    cj = json.load(open(os.path.join(raw, "centres.json")))
    T, fit = macs[H2]
    res = {}
    miss = []
    for lab, _ in CENTRES:
        for e in (12, 11):
            d = f"{runs}/{lab}/h{H2:g}/e{e}"
            if not os.path.exists(f"{d}/member/member.json"):
                miss.append(f"{lab} e{e}")
                continue
            mj, loc = load_member(d)
            Tt = times(mj["cross_a"], mj["cross_b"], H2)
            v = m1_of(Tt, e, fit)
            res[(lab, e)] = dict(mj=mj, loc=loc, m1=v, m1m=0.5 * (v[0] + v[1]), s=(-1.0 if mut("s_sign") else 1.0) * cj[lab]["eff"], ps=mj["ps"])
    check("RUNS2", "all 11 centres x 2 delta pairs of part 2 exist", not miss, ", ".join(miss[:6]))
    if miss:
        return res
    if devref:
        check_devrec(runs, devref)
    for e in (12, 11):
        delta = 10.0 ** (-e)
        print(f"\n    delta = 1e-{e}: centre | shift (realized) | s/delta | m1 pair 1, pair 2, mean | m1 - s/delta")
        for lab, _ in CENTRES:
            r = res[(lab, e)]
            print(f"      {lab:<7} {r['s']:+.4e}  {r['s'] / delta:+.4f}  | {r['m1'][0]:+.4f} {r['m1'][1]:+.4f} {r['m1m']:+.4f}  | {r['m1m'] - r['s'] / delta:+.4f}")
    # REP0: s = 0 equals the stored I267 pair bit for bit
    okrep, det = True, []
    for e in (12, 11):
        e_st = 11 if (mut("rep_off") and e == 12) else e
        mj0, loc0 = load_member(f"{I267}/runs/{TAG}/h{H2:g}/e{e_st}")
        r = res[("z0", e)]
        same = (mj0["cross_a"] == r["mj"]["cross_a"] and mj0["cross_b"] == r["mj"]["cross_b"] and mj0["ps"] == r["mj"]["ps"] and set(loc0) == set(r["loc"]) and all(np.array_equal(loc0[k], r["loc"][k]) for k in loc0))
        okrep &= same
        det.append(f"e{e}: {'equal' if same else 'DIFFERENT'}")
    check("REP0", "the pair at s = 0 equals the Mac's stored I267 pair (crossing indices, ps, locus arrays) bit for bit, e12 and e11", okrep, "; ".join(det))
    fac = 2.0 if mut("centre_x2") else 1.0
    out = {}
    for e in (12, 11):
        delta = 10.0 ** (-e)
        m0 = res[("z0", e)]["m1m"]
        sd8 = out_sd8(e)
        rows = []
        for lab in ISSUE4:
            r = res[(lab, e)]
            pred = fac * r["s"] / delta
            d = r["m1m"] - m0
            rows.append((lab, r["s"], pred, d, abs(d - pred), 0.2 * abs(pred)))
        okP2 = all(a <= b for _, _, _, _, a, b in rows)
        print(f"\n    delta = 1e-{e}: the four issue shifts: " + "; ".join(f"{lab} pred {pr:+.4f} got {d:+.4f} (off {a:.4f} vs {b:.4f}: {'ok' if a <= b else 'MISS'})" for lab, _, pr, d, a, b in rows))
        check("P2" if e == 12 else "P2c", f"delta = 1e-{e}: m1(s) - m1(0) differs from s/delta by at most 20 % of s/delta at each of the four issue shifts (+-1e-14, +-4e-14)", okP2, f"{sum(1 for *_, a, b in rows if a <= b)} of 4", ph=(e != 12))
        x = [fac * res[(lab, e)]["s"] / delta for lab, _ in CENTRES]
        y = [res[(lab, e)]["m1m"] for lab, _ in CENTRES]
        f = ols(x, y)
        out[e] = f
        print(f"    delta = 1e-{e}: all 11 centres: {fmt_fit(f)}")
        check("P2S" if e == 12 else "P2Sc", f"delta = 1e-{e}: over the 11 centres the OLS slope of m1 on s/delta is within 20 % of 1", abs(f["slope"] - 1.0) <= BAR_SLOPE, fmt_fit(f), ph=(e != 12))
        if sd8 is not None:
            tolr = [(lab, abs((res[(lab, e)]["m1m"] - m0) - fac * res[(lab, e)]["s"] / delta), 2 * math.sqrt(2) * sd8) for lab in ISSUE4]
            check("P2n" if e == 12 else "P2nc", f"delta = 1e-{e}: |m1(s) - m1(0) - s/delta| <= 2 sqrt(2) sd8 (sd8 = {sd8:.4f}, part 1's roundoff scatter at h = 0.005) at the four issue shifts", all(a <= b for _, a, b in tolr),
                  ", ".join(f"{lab} {a:.4f}" for lab, a, _ in tolr), ph=True)
        # OFF
        sh = [lab for lab, _ in CENTRES if lab != "z0"]
        dev_ = np.array([res[(lab, e)]["m1m"] - res[(lab, e)]["s"] / delta for lab in sh])
        O, sdO = float(dev_.mean()), float(dev_.std(ddof=1))
        se = sdO / math.sqrt(len(dev_))
        verdict = "roundoff" if abs(O) <= NSIG * se else ("offset" if abs(O - m0) <= NSIG * se else "neither")
        print(f"    delta = 1e-{e}: OFF: mean over the ten shifted centres of m1 - s/delta = {O:+.4f} +- {se:.4f} (sd {sdO:.4f}); m1(0) = {m0:+.4f}; |O - m1(0)|/se {abs(O - m0) / se:.2f}, |O|/se {abs(O) / se:.2f}: {verdict}")
        out[("off", e)] = (O, se, sdO, verdict)
        lit = [abs(res[(lab, e)]["m1m"] - (-0.045)) for lab, _ in CENTRES if lab != "z0" and lab in ISSUE4]
        cor = [abs(res[(lab, e)]["m1m"] - res[(lab, e)]["s"] / delta - (-0.045)) for lab in ISSUE4]
        print(f"    delta = 1e-{e}: ISSUE (literal, against -0.045): |m1(s) + 0.045| at the four shifts {', '.join(f'{v:.4f}' for v in lit)}; after subtracting s/delta {', '.join(f'{v:.4f}' for v in cor)}")
    ROWS2.update(res)
    ROWS2["fit"] = out
    return res, out


def out_sd8(e):
    return PART1_SD8.get(e)


PART1_SD8 = {}


MUTATIONS = {      # name: the checks it newly fails (those failing without a mutation, --baseline, excluded); computed on the development pairs (raw I340-mac dev/runs_dev, dev/mut) before being declared in the README stage 2
    "m1_sign": ["P2S", "P2Sc", "PAIRED", "PL3", "R318"],
    "lam_off": ["P2S", "P2Sc", "PAIRED", "PL3", "R318"],
    "trend_off": ["PL3", "R318", "ZERO"],
    "dt_swap": ["R318"],
    "plant_scale": ["PL3"],
    "d_sign": ["PAIRED", "PL4"],
    "own_perm": ["PAIRED", "PL4"],
    "self_as_runs": ["DATA"],
    "run_miss": ["DATA"],
    "v12_sd": ["V12"],
    "rep_off": ["REP0"],
    "centre_x2": ["P2S", "P2Sc"],
    "s_sign": ["P2S", "P2Sc"],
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
    if cmd == "prep":
        prep_cmd(opts["raw"])
        return
    if cmd == "analyze":
        p_ = opts.get("part", "all")
        raw = opts.get("raw", os.path.join(RAW_ROOT, "I340-mac"))
        runs = opts.get("runs", os.path.join(raw, "runs"))
        check_r318()
        planted_check()
        macs = None
        if p_ in ("1", "all"):
            _, macs = part1()
        if p_ in ("2", "all"):
            if macs is None:
                macs = {h: mac_scan(h) for h in H_LIST}
                for e in E_LIST:
                    PART1_SD8.setdefault(e, None)
            part2(raw, runs, macs, opts.get("devref"))
        sys.exit(finish(t0))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
