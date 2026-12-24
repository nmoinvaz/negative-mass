"""The linear throat response to #255's pulses at D = 6, Y_tt = D Y + S (#351).

    python3 pulse_response_d6.py sym                                  # checked symbolically at n = 4 (sympy)
    python3 pulse_response_d6.py match --D=6|5 --h=0.01|0.005 --cache=DIR [--corr0=FILE]
    python3 pulse_response_d6.py planted --cache=DIR
    python3 pulse_response_d6.py nonlin --cache=DIR                   # small amplitude against dn.py at n = 4
    python3 pulse_response_d6.py control5 --cache=DIR [--match5=DIR]  # #289's printed D = 5 numbers through this driver
    python3 pulse_response_d6.py record --cache=DIR [--mutate=NAME]
    python3 pulse_response_d6.py late|h3 --cache=DIR                  # reported only: the speed to t = 19; a third linear h = 0.0025

Every check prints PASS or FAIL; the exit status is 1 when any check fails. --mutate=NAME runs a control (MUTATIONS).
Imports pulse_response.py (#289: Setup, evolve, match, ray_data, the source, the estimators; written for general n except the
dictionaries of the unstable W^2 guess, which stop at D = 5, and the n = 3 and n = 2 cases of its planted and nonlin stages) and
ellis_spectrum.py (#272's Evo) unchanged. The design is the first section of pulse_response_d6.md.
"""
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dn                      # noqa: E402
import ellis_spectrum as es    # noqa: E402
import pulse_response as pr    # noqa: E402

SQ2 = math.sqrt(2.0)
TM = pr.TM
GUESS = {5: 2.985, 6: 4.6866}          # shift-invert guess of W^2 (n = 3: #272's; n = 4: #195's 4.6866205)
PR_MUT = ("coef_n", "grad_sign", "no_projection", "no_match", "t2_sign")
MUTATIONS = PR_MUT + ("flip_source", "flip_relative", "est_window", "rho_swap", "pstar_raw", "pstar_scale", "sep_sign", "ghost_sign", "ray_B_sign", "chi_p")
MUTATE = None
RESULTS = []
BS = (0.01, 0.014, 0.02, 0.03, 0.04)
TARGET_RD8, TARGET_RHO = 3.76e-4, 0.054


def check(name, ok, text):
    RESULTS.append((name, bool(ok)))
    print(("PASS    " if ok else "FAIL    ") + name + ": " + text, flush=True)


def mu(name):
    return MUTATE == name


def quoted(path, text):
    s = open(os.path.join(HERE, path)).read()
    assert text in s, (path, text)
    return text


# ------------------------------------------------------------------ quoted numbers, read from the committed files
def pstar_h(B, h):
    """p*_h of #325 (drift_b6_output.txt, the BIS or JOB6 line of the bisection)"""
    s = open(os.path.join(HERE, "drift_b6_output.txt")).read()
    m = re.search(r"\[B=%g h=%g\][^\n]*p\*_h ([0-9.]+e[-+][0-9]+)" % (B, h), s)
    assert m, (B, h)
    return float(m.group(1)) * (1.5 if mu("pstar_scale") and h == 0.00125 else 1.0)


def amp(B, hs=(0.0025, 0.00125)):
    """the continuum tuned amplitude: Richardson (second order) of p*_h at the two h; the raw finest p*_h under pstar_raw"""
    if mu("pstar_raw"):
        return pstar_h(B, hs[1])
    return (4 * pstar_h(B, hs[1]) - pstar_h(B, hs[0])) / 3


def targets():
    quoted("drift_b6.md", "Richardson 3.76e-4")
    quoted("drift_b6.md", "0.054")
    return TARGET_RD8, TARGET_RHO


# ------------------------------------------------------------------ the symbolic checks, n = 4
def stage_sym():
    coef = (lambda n: n) if mu("coef_n") else None
    res = pr.sym_run(nvals=(4,), coef=coef, verbose=False)
    for nv, d in res.items():
        for k, v in d.items():
            check("SYM-%s-n%d" % (k, nv), v == 0, "difference %s" % (str(v)[:100] if v != 0 else "0"))


# ------------------------------------------------------------------ the slice data
def stage_match(D, h, cache, corr0file=None):
    n = D - 2
    t0 = time.time()
    s, YA, YN, g = pr.ray_data(n, 60.0)
    mk = lambda f: (lambda t: f(np.minimum(SQ2 * np.asarray(t), 60.0)))     # noqa: E731
    fA, fN, fc = mk(CubicSpline(s, 0.5 * YA)), mk(CubicSpline(s, 0.5 * YN)), mk(CubicSpline(s, 0.5 * g))
    S = pr.Setup(n, h, TM, GUESS[D])
    print("Setup D=%d h=%g: W^2 = %.7f (%.0f s)" % (D, h, S.w2, time.time() - t0), flush=True)
    c0 = dict(np.load(corr0file)) if corr0file else {}
    mi = 30 if D == 6 else 16           # #289's cap is 16; the D = 6 field data need more iterations to reach 1e-6
    out, cors, meta = {}, {}, {}
    for name, f, kind, AY in [("ce", fc, "chi", S.Ae), ("co", fc, "chi", S.Ao), ("A", fA, "Y", None)]:
        Y0, Y1, hist, corr = pr.match(S, f, TM, kind, AY=AY, corr0=c0.get(name), maxit=mi)
        out[name], cors[name], meta[name] = (Y0, Y1), corr, hist
        print("match D=%d h=%g %s: iterations %d, last residual %.2e, %.0f s" % (D, h, name, len(hist), hist[-1], time.time() - t0), flush=True)
    chi = (out["ce"][0], out["ce"][1], out["co"][0], out["co"][1])
    Y0, Y1, hist, corr = pr.match(S, fN, TM, "Y", ssign=1.0, chi=chi, corr0=c0.get("N"), maxit=mi)
    out["N"], cors["N"], meta["N"] = (Y0, Y1), corr, hist
    print("match D=%d h=%g N: iterations %d, last residual %.2e, %.0f s" % (D, h, len(hist), hist[-1], time.time() - t0), flush=True)
    np.savez(os.path.join(cache, "match_D%d_h%g.npz" % (D, h)), **{k + "0": v[0] for k, v in out.items()}, **{k + "1": v[1] for k, v in out.items()})
    np.savez(os.path.join(cache, "corr_D%d_h%g.npz" % (D, h)), **cors)
    json.dump(meta, open(os.path.join(cache, "meta_D%d_h%g.json" % (D, h)), "w"))


def responses(D, h, cache, tmax=TM):
    S = pr.Setup(D - 2, h, TM, GUESS[D])
    d = pr.load(D, h, cache)
    chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
    proj = not mu("no_projection")
    R = dict(S=S)
    R["A"] = pr.evolve(S, *d["A"], None, tmax, project=proj, rec_c=True)
    R["N"] = pr.evolve(S, *d["N"], chi, tmax, ssign=1.0, project=proj, rec_c=True)
    R["Nflip"] = pr.evolve(S, *d["N"], chi, tmax, ssign=-1.0, project=proj, rec_c=True)
    R["Ndata"] = pr.evolve(S, *d["N"], None, tmax, project=proj, rec_c=True)
    return R


def unit_responses(D, cache):
    ser = {}
    for h in (0.01, 0.005):
        ser[h] = responses(D, h, cache)
        print("responses D=%d h=%g done (W^2 = %.7f)" % (D, h, ser[h]["S"].w2), flush=True)
    ha, hb = 0.01, 0.005
    U = {}
    for key in ("A", "N", "Nflip", "Ndata"):
        U[key] = pr.richardson(ser[ha][key]["th"], ser[hb][key]["th"])
        U[key + "_h1"], U[key + "_h2"] = ser[ha][key]["th"], ser[hb][key]["th"]
        c1, c2 = pr.t2_correction(ser[ha]["S"], ser[ha][key], TM), pr.t2_correction(ser[hb]["S"], ser[hb][key], TM)
        U["T2_" + key] = U[key] + pr.richardson(c1, c2)
        U["T2_" + key + "_h1"], U["T2_" + key + "_h2"] = ser[ha][key]["th"] + c1, ser[hb][key]["th"] + c2
        U["lam_" + key] = pr.richardson(pr.lam_inf(ser[ha]["S"], ser[ha][key]), pr.lam_inf(ser[hb]["S"], ser[hb][key]))
    U["Alin"] = -U["lam_N"] / U["lam_A"] if U["lam_A"] != 0 else float("nan")
    return U


# ------------------------------------------------------------------ estimators
def rdot(t, Y, tt, win=0.5):
    """dr_th/dt at tt by a linear fit over +-win (#255's and #325's reading)"""
    w = 2.0 if mu("est_window") else win
    return float(pr.local_speed(t, Y, w)[int(round(tt / 0.1))])


def rho(t, Y, win=0.5):
    a, b = rdot(t, Y, 8.0, win), rdot(t, Y, 10.0, win)
    if mu("rho_swap"):
        return a / b - 1.0
    return b / a - 1.0


# ------------------------------------------------------------------ the record
def stage_record(cache):
    D = 6
    t = np.arange(0, TM + 1e-9, 0.1)
    tg8, tgr = targets()
    U = unit_responses(D, cache)
    print("unit responses D=6: Lambda_inf per unit A and per unit B^2: A %.5e, N %.5e, Ndata %.5e" % (U["lam_A"], U["lam_N"], U["lam_Ndata"]), flush=True)
    print("   A_lin*/B^2 = -Lambda_N / Lambda_A = %.5f" % U["Alin"], flush=True)
    sg_rel = -1.0 if mu("flip_relative") else 1.0
    nrm_key = "Nflip" if mu("flip_source") else "N"

    def ysum(B, A, tag="", suf="", nk=None):
        return A * U[tag + "A" + suf] + sg_rel * B ** 2 * U[tag + (nk or nrm_key) + suf]
    # the amplitude
    rows = {}
    for B in BS:
        A = amp(B)
        rows[B] = dict(A=A, Y=ysum(B, A))
    print("\n== A = Richardson of #325's p*_h at h = 0.0025, 0.00125 (T1 projection as #272; the linear h are 0.01, 0.005, Richardson)")
    for B in BS:
        A = rows[B]["A"]
        Y = rows[B]["Y"]
        r8, r10 = rdot(t, Y, 8.0), rdot(t, Y, 10.0)
        rows[B].update(r8=r8, r10=r10, rho=rho(t, Y))
        Ya, Yn = A * U["A"], sg_rel * B ** 2 * U[nrm_key]
        print("   B = %.3f: A = %.6e (A/B^2 = %.5f); rdot(8) = %+.4e, rdot(10) = %+.4e, rho = %+.4f; ghost part rdot(8) %+.3e, normal part %+.3e (data %+.3e)" % (
            B, A, A / B ** 2, r8, r10, rows[B]["rho"], rdot(t, Ya, 8.0), rdot(t, Yn, 8.0), rdot(t, sg_rel * B ** 2 * U["Ndata"], 8.0)), flush=True)
    R = rows[0.01]
    check("ACC1-D6", abs(R["r8"] / tg8 - 1) <= 0.30, "rdot(8) at B = 0.01 = %.4e against the Richardson value %.2e: ratio %.3f (bar 0.70 to 1.30)" % (R["r8"], tg8, R["r8"] / tg8))
    check("ACC2-D6", abs(R["rho"] - tgr) <= 0.03, "rdot(10)/rdot(8) - 1 at B = 0.01 = %+.4f against %.3f: difference %+.4f (bar 0.03)" % (R["rho"], tgr, R["rho"] - tgr))
    # the flipped source: the sum with S -> -S, the data unchanged
    Yf = ysum(0.01, rows[0.01]["A"], nk="Nflip") if not mu("flip_source") else ysum(0.01, rows[0.01]["A"], nk="N")
    f8, fr = rdot(t, Yf, 8.0), rho(t, Yf)
    c1 = not (abs(f8 / tg8 - 1) <= 0.30)
    c2 = not (abs(fr - tgr) <= 0.03)
    check("CTL-flip-source-D6", c1, "S -> -S: rdot(8) = %+.4e (ratio %.3f), rho = %+.4f; the control must fail ACC1 (fails ACC1: %s; fails ACC2, reported: %s)" % (f8, f8 / tg8, fr, c1, c2))
    # amplitude check
    p1, p2 = rows[0.01]["A"] / 0.01 ** 2, rows[0.014]["A"] / 0.014 ** 2
    ext = p1 - (p2 - p1) / (0.014 ** 2 - 0.01 ** 2) * 0.01 ** 2
    check("TUNE-D6", abs(U["Alin"] / ext - 1) <= 0.02 and np.isfinite(U["Alin"]), "the linear tuning A_lin*/B^2 = %.5f against the B^2 -> 0 extrapolation of #325's h-extrapolated p*_h / B^2 from B = 0.01, 0.014 (%.5f, %.5f -> %.5f) (bar 2 %%)" % (U["Alin"], p1, p2, ext))
    # the two linear h
    Y1 = ysum(0.01, rows[0.01]["A"], suf="_h1")
    Y2 = ysum(0.01, rows[0.01]["A"], suf="_h2")
    a1, a2, b1, b2 = rdot(t, Y1, 8.0), rdot(t, Y2, 8.0), rho(t, Y1), rho(t, Y2)
    print("   B = 0.01 at the linear h = 0.01, 0.005: rdot(8) %+.4e, %+.4e; rho %+.4f, %+.4f" % (a1, a2, b1, b2), flush=True)
    check("H-D6", abs(a1 - a2) <= 0.05 * abs(a2) and abs(b1 - b2) <= 0.01, "the two linear h differ by %.1f %% in rdot(8) (bar 5 %%) and %.4f in rho (bar 0.01)" % (100 * abs(a1 - a2) / abs(a2), abs(b1 - b2)))
    # how the growing mode is removed, and the amplitude: reported; the spread of the speed over T1, T2, T3 is gated
    A = rows[0.01]["A"]
    T2 = ysum(0.01, A, tag="T2_")
    T3 = 0.01 ** 2 * (U["Alin"] * U["T2_A"] + sg_rel * U["T2_" + nrm_key])
    Aalt = amp(0.01, (0.005, 0.0025))
    Ya = ysum(0.01, Aalt)
    var = dict(T1=rdot(t, rows[0.01]["Y"], 8.0), T2=rdot(t, T2, 8.0), T3=rdot(t, T3, 8.0))
    print("   B = 0.01, rdot(8) (rho) by method: T1 (record) %+.4e (%+.4f); T2 late-time subtraction %+.4e (%+.4f); T3 exactly tuned A = A_lin* B^2 %+.4e (%+.4f); A from p*_h at h = 0.005, 0.0025 (%.4e) %+.4e (%+.4f)" % (
        var["T1"], rho(t, rows[0.01]["Y"]), var["T2"], rho(t, T2), var["T3"], rho(t, T3), Aalt, rdot(t, Ya, 8.0), rho(t, Ya)), flush=True)
    sp = (max(var.values()) - min(var.values())) / abs(var["T1"])
    check("METH-D6", sp <= 0.10, "the spread of rdot(8) over T1, T2, T3 at B = 0.01 is %.1f %% of T1 (bar 10 %%)" % (100 * sp))
    for w in (0.25, 0.5, 1.0):
        print("   window +-%.2f: rdot(8) %+.4e, rdot(10) %+.4e, rho %+.4f" % (w, rdot(t, rows[0.01]["Y"], 8.0, w), rdot(t, rows[0.01]["Y"], 10.0, w), rho(t, rows[0.01]["Y"], w)), flush=True)
    es_ = math.log(rows[0.014]["r8"] / rows[0.01]["r8"]) / math.log(1.4) if rows[0.01]["r8"] * rows[0.014]["r8"] > 0 else float("nan")
    print("   exponent of rdot(8) between B = 0.01 and 0.014: %.3f (the data: 2.105); rho at B = 0.01, 0.014, 0.02, 0.03, 0.04: %s" % (es_, np.array2string(np.array([rows[B]["rho"] for B in BS]), precision=4)), flush=True)
    print("   rdot(8) at B = 0.01 ... 0.04: %s; Y(t, 0) = r_th - 1 at t = 8, 10, 12 for B = 0.01: %s" % (
        np.array2string(np.array([rows[B]["r8"] for B in BS]), precision=4), np.array2string(rows[0.01]["Y"][[80, 100, 120]], precision=5)), flush=True)
    json.dump({"%g" % B: dict(A=rows[B]["A"], t=list(t[::10]), Y=list(rows[B]["Y"][::10])) for B in BS}, open(os.path.join(cache, "record_series_D6.json"), "w"))


# ------------------------------------------------------------------ the control at D = 5: #289's printed numbers through this driver
def stage_control5(cache, match5=None, data_only=False):
    D = 5
    t = np.arange(0, TM + 1e-9, 0.1)
    if match5:
        # this driver's own slice data at h = 0.01 against #289's cached data
        a = pr.load(5, 0.01, cache)
        b = pr.load(5, 0.01, match5)
        worst = 0.0
        for k in ("ce", "co", "A", "N"):
            for i in (0, 1):
                worst = max(worst, float(np.max(np.abs(a[k][i] - b[k][i])) / max(1e-300, np.max(np.abs(a[k][i])))))
        check("CTL5-data", worst <= 1e-6, "slice data of this driver's match at D = 5, h = 0.01 against #289's cached data: max relative difference %.2e (bar 1e-6)" % worst)
        if data_only:
            return
    U = unit_responses(D, cache)
    print("   A_lin*/B^2 = %.5f (#289 printed 0.92988)" % U["Alin"], flush=True)
    check("CTL5-Alin", abs(U["Alin"] / 0.92988 - 1) <= 5e-4 and np.isfinite(U["Alin"]), "A_lin*/B^2 = %.5f against #289's printed 0.92988 (relative bar 5e-4: the value depends on the draw of ARPACK's start vector at the 1.6e-4 level, 0.929878 and 0.930031 in two draws of one process)" % U["Alin"])
    B = 0.02
    sg_rel = -1.0 if mu("flip_relative") else 1.0
    nk = "Nflip" if mu("flip_source") else "N"
    A = pr.pstar(5, B, 0.00354)
    A2 = pr.pstar(5, B, 0.00707)

    def sm(Aa, tag="", suf=""):
        return Aa * U[tag + "A" + suf] + sg_rel * B ** 2 * U[tag + nk + suf]
    printed = [("Richardson, fit", sm(A), 1.7896e-04, 5.1e-9, "fit"), ("Richardson, mean speed", sm(A), 1.2395e-04, 5.1e-9, "mean"),
               ("h = 0.01", sm(A, suf="_h1"), 1.7638e-04, 5.1e-9, "used"), ("h = 0.005", sm(A, suf="_h2"), 1.7832e-04, 5.1e-9, "used"),
               ("p*_h of h = 0.00707", sm(A2), 1.6637e-04, 5.1e-9, "used"), ("T2 projection", sm(A, tag="T2_"), 1.6760e-04, 5.1e-9, "used")]
    for name, Y, val, tol, key in printed:
        r = pr.reading(t, Y)
        got = r[key]
        check("CTL5-" + name.replace(" ", "_").replace(",", ""), abs(got - val) <= tol, "D = 5, B = 0.02, %s: %.4e against #289's printed %.4e (to the printed digits, %.1e)" % (name, got, val, tol))


# ------------------------------------------------------------------ planted cases
def stage_planted(cache):
    print("== planted cases through the same code, n = 4")
    n = 4
    # PL-kick6: #272's Gaussian kick through this driver against #325's stored response (drift_b6_output.txt)
    txt = open(os.path.join(HERE, "drift_b6_output.txt")).read()
    ref = [float(re.search(r"t = %d: Y/P ([0-9.]+)" % tt, txt).group(1)) for tt in (8, 10, 12)]
    ser = {}
    for h in (0.01, 0.005):
        S = pr.Setup(n, h, 12.0, GUESS[6])
        Y1 = np.exp(-((S.l - 3) / 0.5) ** 2 / 2)
        P = float(np.sum(Y1 / (S.rp ** 2 * S.rn) * S.r) * h)
        ser[h] = (pr.evolve(S, 0 * S.l, Y1, None, 12.0, project=not mu("no_projection"))["th"], P)
    Yr = pr.richardson(ser[0.01][0], ser[0.005][0]) / ser[0.005][1]
    got = [Yr[int(round(tt / 0.1))] for tt in (8, 10, 12)]
    err = max(abs(a / b - 1) for a, b in zip(got, ref))
    check("PL-kick6", err <= 5e-4, "#272's Gaussian kick at D = 6 through this driver (Richardson of h = 0.01, 0.005): Y/P at t = 8, 10, 12 = %s against #325's stored %s; max relative difference %.1e (bar 5e-4)" % (np.round(got, 4), ref, err))

    # PL-est: the estimators on a series with a known answer
    kinf, c, kap, t0 = 3.8e-4, 0.5, 0.8, 6.5
    t = np.arange(0, TM + 1e-9, 0.1)
    Ypl = kinf * t + kinf * c / kap * np.exp(-kap * (t - t0))
    vt = lambda x: kinf * (1 - c * math.exp(-kap * (x - t0)))        # noqa: E731
    r8t, r10t = vt(8.0), vt(10.0)
    rho_t = r10t / r8t - 1
    e8 = abs(rdot(t, Ypl, 8.0) / r8t - 1)
    rd = rho(t, Ypl)
    check("PL-est", e8 <= 0.03 and abs(rd - rho_t) <= 0.01, "planted v(t) = a (1 - %.1f e^(-%.1f (t - %.1f))): rdot(8) %.4e against the true derivative %.4e (relative %.1e, bar 0.03 from the regression's 3 (x cosh x - sinh x)/x^3 factor, x = 0.4: 1.016); rho %.5f against %.5f (bar 0.01)" % (c, kap, t0, rdot(t, Ypl, 8.0), r8t, e8, rd, rho_t))

    # PL-pstar: the h law of the quoted p*_h at B = 0.01, 0.014 (second order)
    for B in (0.01, 0.014):
        p5, p25, p125 = (pstar_h(B, h) for h in (0.005, 0.0025, 0.00125))
        order = math.log2((p5 - p25) / (p25 - p125))
        check("PL-pstar-B%g" % B, 1.8 <= order <= 2.2, "the observed order of #325's p*_h over h = 0.005, 0.0025, 0.00125 at B = %g is %.2f (bar [1.8, 2.2]); the Richardson amplitude is %.5e and from the coarser pair %.5e" % (B, order, amp(B), amp(B, (0.005, 0.0025))))

    # PL-static6: the assembly of the source for a field with a known stress (even clock chi = c t: T_tt = c^2, M' = r0^n c^2/(2n))
    errs = []
    cc = 0.7
    sol = solve_ivp(lambda l, y: [y[1], (n - 1) * y[0] ** (1 - 2 * n), y[0] ** n], (0, 30.0), [1.0, 0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    for h in (0.02, 0.01):
        S = pr.Setup(n, h, 10.0, GUESS[6])
        z = np.zeros_like(S.l)
        Sdisc = S.source(z, cc + z, z, z, 1.0)
        r_, rp_, F_ = sol.sol(S.l)
        Sex = -((n - 1.0) / n) * cc ** 2 * F_ / (r_ ** n * rp_)
        m = (S.l > 0.5) & (S.l < 20)
        errs.append(float(np.max(np.abs(Sdisc[m] - Sex[m]) / np.abs(Sex[m]))))
    order = math.log2(errs[0] / errs[1]) if errs[1] > 0 else float("nan")
    check("PL-static6", errs[1] <= 1e-3 and 1.7 <= order <= 2.3, "S = -((n-1)/n) c^2 (int_0^l r0^n) / (r0^n r0') for chi = c t at D = 6 against a quadrature of r0^n: max relative error %.2e (h = 0.02), %.2e (h = 0.01), order %.2f (bars 1e-3, [1.7, 2.3])" % (errs[0], errs[1], order))

    # PL-sep: a separable source with a closed-form solution through the same evolution (RK4, the operator, the projection)
    om = 0.8

    class Sep(pr.Setup):
        def source(self, ce, cet, co, cot, ssign):
            tt = ce[0]
            return (-1.0 if mu("sep_sign") else 1.0) * om ** 2 * math.cos(om * tt) * self.r
    errs, ths = {}, {}
    for h in (0.02, 0.01, 0.005):
        S = Sep(n, h, 12.0, GUESS[6])
        z = np.zeros_like(S.l)
        r = pr.evolve(S, z, z, (S.l * 0 + 0.0, S.l * 0 + 1.0, z, z), 12.0, ssign=1.0, project=True)
        tt = np.arange(0, 12.0 + 1e-9, 0.1)
        ex = 1 - np.cos(om * tt)
        errs[h] = float(np.max(np.abs(r["th"] - ex)) / np.max(np.abs(ex)))
        ths[h] = r["th"]
    order = math.log2(errs[0.02] / errs[0.01]) if errs[0.01] > 0 else float("nan")
    order2 = math.log2(errs[0.01] / errs[0.005]) if errs[0.005] > 0 else float("nan")
    ex = 1 - np.cos(om * np.arange(0, 12.0 + 1e-9, 0.1))
    eR = float(np.max(np.abs(pr.richardson(ths[0.01], ths[0.005]) - ex)) / np.max(np.abs(ex)))
    check("PL-sep", eR <= 1e-3 and 1.8 <= order <= 2.2 and 1.8 <= order2 <= 2.2, "S = f''(t) r0 with f = 1 - cos(%.1f t), exact Y = f(t) r0, D = 6, projection on: max |Y(t, 0) - f| / max |f| over t <= 12 = %.2e, %.2e, %.2e at h = 0.02, 0.01, 0.005; orders %.2f, %.2f (bar [1.8, 2.2]); Richardson of h = 0.01, 0.005 (the record's combination): %.2e (bar 1e-3)" % (om, errs[0.02], errs[0.01], errs[0.005], order, order2, eR))

    # the checks that need the matched data
    if os.path.exists(os.path.join(cache, "match_D6_h0.01.npz")):
        # PL-ray6: the linearised ray ODE against dn.ellis_rays' constraint solution
        h, N = 0.01, 6000
        s, YA, YN, g = pr.ray_data(n, 60.0)
        sol4, q = dn.ellis_dense(n, 60.0)
        sg = np.arange(N + 1) * h
        r0 = np.array([sol4(x / SQ2)[0] for x in sg])
        r0p = np.array([sol4(x / SQ2)[1] for x in sg])
        d0 = dn.ellis_rays(n, N, h, pulses=[], eps=(-1.0, 1.0))
        gg, _ = pr.gpulse(sg)
        for name, A, B in (("A", 1e-5, 0.0), ("B", 0.0, 0.01)):
            d = dn.ellis_rays(n, N, h, pulses=[dict(field=0, ray="+", A=A, xc=pr.XC, w=pr.WD), dict(field=1, ray="+", A=B, xc=pr.XC, w=pr.WD)], eps=(-1.0, 1.0))
            dr = d.Sp[0] - d0.Sp[0]
            Ynl = dr - r0p * r0 ** n / q * A * gg
            Ylin = A * np.interp(sg, s, YA) + (-1.0 if (mu("ray_B_sign") and name == "B") else 1.0) * B ** 2 * np.interp(sg, s, YN)
            m = sg >= 2.0
            err = np.max(np.abs(Ynl[m] - Ylin[m])) / np.max(np.abs(Ylin[m]))
            check("PL-ray6-%s" % name, err <= 2e-3, "Y on the ray from dn.ellis_rays' constraint solution (A = %g, B = %g) against the linearised ODE, D = 6, s in [2, 60]: max |difference| / max |Y| = %.2e (bar 2e-3)" % (A, B, err))
        # PL-match6
        d = pr.load(6, 0.01, cache)
        S = pr.Setup(n, 0.01, TM, GUESS[6])
        mk = lambda f: (lambda t: f(np.minimum(SQ2 * np.asarray(t), 60.0)))     # noqa: E731
        tg = np.arange(0, 8.0 + 1e-9, 0.1)
        chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
        fA_, fN_ = mk(CubicSpline(s, 0.5 * YA)), mk(CubicSpline(s, 0.5 * YN))
        if mu("no_match"):
            d = dict(d)
            d["A"] = pr.match(S, fA_, TM, "Y")[:2]
            d["N"] = pr.match(S, fN_, TM, "Y")[:2]
        rA = pr.evolve(S, *d["A"], None, 8.0, project=False)
        rN = pr.evolve(S, *d["N"], chi, 8.0, ssign=1.0, project=False)
        eA = np.max(np.abs(rA["ray"][:len(tg)] - fA_(tg)))
        eN = np.max(np.abs(rN["ray"][:len(tg)] - fN_(tg)))
        scA, scN = np.max(np.abs(fA_(tg))), np.max(np.abs(fN_(tg)))
        check("PL-match6", eA <= 2e-5 * max(1, scA) and eN <= 2e-5 * max(1, scN), "the cached slice data reproduce the half ray data (t <= 8), D = 6: max |difference| A-part %.1e (scale %.2f), N-part %.1e (scale %.2f); bar 2e-5 of the scale" % (eA, scA, eN, scN))
        # PL-energy6
        gz = lambda x: np.exp(-((x - 5.0) / 0.5) ** 2)      # noqa: E731
        c0 = (gz(S.l), 0 * S.l, gz(S.l), 0 * S.l)
        en = lambda ce, cet, co, cot: S.h * np.sum(S.rn * (cet ** 2 + cot ** 2 + S.dl(ce, 1.0) ** 2 + S.dl(co, -1.0) ** 2))     # noqa: E731
        if mu("chi_p"):
            pc = -(n + 1) * S.rp / S.r
            S.Ae, S.Ao = pr.build(S.ev, pc, 0 * pc, 1.0), pr.build(S.ev, pc, 0 * pc, -1.0)
        rc = pr.evolve(S, 0 * S.l, 0 * S.l, c0, 12.0, ssign=1.0, project=False)
        E0, E1 = en(*c0), en(*rc["chi"])
        check("PL-energy6", abs(E1 / E0 - 1) <= 1e-3, "the normal field's energy int r^n (chi_t^2 + chi_l^2) dl for a compact pulse at t = 12 against t = 0, D = 6: relative change %.3e (bar 1e-3)" % abs(E1 / E0 - 1))
        # PL-tuned6
        R = responses(6, 0.01, cache, tmax=14.0)
        tt = np.arange(0, 14.0 + 1e-9, 0.1)
        lA, lN = pr.lam_inf(R["S"], R["A"]), pr.lam_inf(R["S"], R["N"])
        Al = -lN / lA
        T2 = Al * (R["A"]["th"] + pr.t2_correction(R["S"], R["A"], 14.0)) + (R["N"]["th"] + pr.t2_correction(R["S"], R["N"], 14.0))
        uA = pr.evolve(S, *d["A"], None, 8.0, project=False)["th"]
        lit = Al * uA + rN["th"]
        m = (tt >= 1.0) & (tt <= 8.0)
        k = len(lit)
        err = np.max(np.abs(T2[:k][m[:k]] - lit[m[:k]])) / np.max(np.abs(lit[m[:k]]))
        check("PL-tuned6", err <= 2e-3, "the tuned (late-time subtraction) response against a literal unprojected evolution of A_lin* y_A + y_N (A_lin* = %.5f), t in [1, 8], D = 6: max relative difference %.2e (bar 2e-3)" % (Al, err))
    else:
        print("   (no D = 6 slice data in the cache: PL-ray6, PL-match6, PL-energy6, PL-tuned6 not run)")


# ------------------------------------------------------------------ small amplitude against dn.py, n = 4
def stage_nonlin(cache, amp_, hs):
    n = 4
    print("== small amplitude against dn.py (D = 6, the throat radius r_th(t) - 1 on #225's locus)")
    hs = [float(x) for x in hs.split(",")]
    lin = {}
    for h in (0.01, 0.005):
        S = pr.Setup(n, h, TM, GUESS[6])
        d = pr.load(6, h, cache)
        chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
        sg = -1.0 if mu("flip_source") else 1.0
        lin[h] = (pr.evolve(S, *d["A"], None, 9.0, project=False)["th"], pr.evolve(S, *d["N"], chi, 9.0, ssign=sg, project=False)["th"])
    yA = pr.richardson(lin[0.01][0], lin[0.005][0])
    yN = pr.richardson(lin[0.01][1], lin[0.005][1])
    tl_ = np.arange(0, 9.0 + 1e-9, 0.1)
    print("   linear unprojected y_A(t) (per unit A), y_N(t) (per unit B^2) at t = 3, 4, 5, 6: %s | %s" % (np.array2string(yA[[30, 40, 50, 60]], precision=3), np.array2string(yN[[30, 40, 50, 60]], precision=4)), flush=True)
    win = NLWIN
    nlA, nlN = {}, {}
    for h in hs:
        tp, rp_ = pr.nl_series(n, h, amp_, 0.0, NLT)
        _, rm_ = pr.nl_series(n, h, -amp_, 0.0, NLT)
        _, r0_ = pr.nl_series(n, h, 0.0, 0.0, NLT)
        nlA[h] = ((rp_ - rm_) / (2 * amp_), (rp_ + rm_) / 2 - r0_)
        _, r1 = pr.nl_series(n, h, 0.0, 0.02, NLT)
        _, r2 = pr.nl_series(n, h, 0.0, 0.04, NLT)
        f1, f2 = (r1 - r0_) / 0.0004, (r2 - r0_) / 0.0016
        nlN[h] = ((0.0016 * f1 - 0.0004 * f2) / 0.0012, (f2 - f1) / 0.0012)
        print("   nonlinear series at h = %.5f done" % h, flush=True)
    m = (tp >= win[0] - 1e-9) & (tp <= win[1] + 1e-9)
    if not MUTATE:
        np.savez(os.path.join(cache, "nonlin_series.npz"), tp=tp, yA=CubicSpline(tl_, yA)(tp), yN=CubicSpline(tl_, yN)(tp),
                 **{"A_%g" % h: nlA[h][0] for h in hs}, **{"N_%g" % h: nlN[h][0] for h in hs})
    for name, nl, ref_, tolr, tolf in (("A", nlA, yA, 0.01, 0.05), ("N", nlN, yN, 0.05, 0.10)):
        ref = CubicSpline(tl_, ref_)(tp) * (-1.0 if (mu("ghost_sign") and name == "A") else 1.0)
        fine, coarse = nl[hs[-1]][0], nl[hs[0]][0]
        rich = (4 * fine - coarse) / 3
        e_f = np.max(np.abs(fine[m] - ref[m]) / np.abs(ref[m]))
        e_c = np.max(np.abs(coarse[m] - ref[m]) / np.abs(ref[m]))
        e_r = np.max(np.abs(rich[m] - ref[m]) / np.abs(ref[m]))
        tmax_e = tp[m][np.argmax(np.abs(rich[m] - ref[m]) / np.abs(ref[m]))]
        print("   NL-%s: the largest Richardson difference is at t = %.2f" % (name, tmax_e), flush=True)
        k = [int(round((x - 3.0) / 0.05)) for x in (3.2, 3.6, 4.0, 4.4)]
        print("   NL-%s: nonlinear (h = %.5f, %.5f, Richardson) against linear at t = 3.2, 3.6, 4.0, 4.4:\n      coarse %s\n      fine   %s\n      rich   %s\n      linear %s" % (
            name, hs[0], hs[-1], np.round(coarse[k], 4), np.round(fine[k], 4), np.round(rich[k], 4), np.round(ref[k], 4)), flush=True)
        check("NL-%s6" % name, e_r <= tolr and e_f <= tolf and e_f <= e_c, "%s, D = 6, t in %s: max relative difference of the Richardson combination of the two h %.3e (bar %g), of the finest h %.3e (bar %g), of the coarse h %.3e (the finest must be no larger)" % (
            "ghost-only, A = +-%g, odd part of r_th - 1 over 2A" % amp_ if name == "A" else "normal-only, B = 0.02, 0.04, [r_th(B) - r_th(0)]/B^2 extrapolated to B^2 -> 0", win, e_r, tolr, e_f, tolf, e_c))


# ------------------------------------------------------------------ post hoc, reported and not gated (added after the runs of record)
def stage_late(cache):
    """the speed of the record's B = 0.01 series from t = 6 to 19, and the speed's relaxation"""
    t = np.arange(0, TM + 1e-9, 0.1)
    U = unit_responses(6, cache)
    B = 0.01
    Y = amp(B) * U["A"] + B ** 2 * U["N"]
    print("   B = 0.01, rdot(t) of the record series (T1, Richardson of the linear h):")
    for tt in (6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 19):
        print("      t = %4.1f: rdot %+.5e" % (tt, rdot(t, Y, float(tt))), flush=True)
    vl = rdot(t, Y, 19.0)
    print("   rdot(8)/rdot(19) = %.4f, rdot(10)/rdot(19) = %.4f; rdot(t) - rdot(19) at t = 8, 10, 12: %s" % (rdot(t, Y, 8.0) / vl, rdot(t, Y, 10.0) / vl, np.array2string(np.array([rdot(t, Y, x) - vl for x in (8.0, 10.0, 12.0)]), precision=3)), flush=True)


def stage_h3(cache):
    """a third linear h = 0.0025 (the slice data from `match --h=0.0025 --corr0=...`): the observed order of rdot(8) and rho"""
    t = np.arange(0, TM + 1e-9, 0.1)
    U = unit_responses(6, cache)
    R3 = responses(6, 0.0025, cache)
    B = 0.01
    A = amp(B)
    Ys = {0.01: A * U["A_h1"] + B ** 2 * U["N_h1"], 0.005: A * U["A_h2"] + B ** 2 * U["N_h2"], 0.0025: A * R3["A"]["th"] + B ** 2 * R3["N"]["th"]}
    r8 = {h: rdot(t, Y, 8.0) for h, Y in Ys.items()}
    rh = {h: rho(t, Y) for h, Y in Ys.items()}
    for h in Ys:
        print("   h = %.4f: rdot(8) %+.5e, rho %+.5f, W^2 %.7f" % (h, r8[h], rh[h], R3["S"].w2 if h == 0.0025 else float("nan")), flush=True)
    for nm, x in (("rdot(8)", r8), ("rho", rh)):
        o = math.log2((x[0.01] - x[0.005]) / (x[0.005] - x[0.0025])) if (x[0.005] - x[0.0025]) * (x[0.01] - x[0.005]) > 0 else float("nan")
        r_a = (4 * x[0.005] - x[0.01]) / 3
        r_b = (4 * x[0.0025] - x[0.005]) / 3
        print("   %s: observed order %.2f; Richardson of (0.01, 0.005) %.5e, of (0.005, 0.0025) %.5e (difference %.2e)" % (nm, o, r_a, r_b, r_b - r_a), flush=True)
    print("   Richardson of the three (second then fourth order): %s" % ", ".join("%s %.5e" % (nm, (16 * ((4 * x[0.0025] - x[0.005]) / 3) - ((4 * x[0.005] - x[0.01]) / 3)) / 15) for nm, x in (("rdot(8)", r8), ("rho", rh))), flush=True)


NLWIN = (3.2, 4.4)
NLT = 5.5


def main():
    global MUTATE
    args = list(sys.argv[1:])
    stage = args[0]
    kw = {a.split("=")[0]: a.split("=", 1)[1] for a in args[1:] if a.startswith("--") and "=" in a}
    if "--mutate" in kw:
        MUTATE = kw["--mutate"]
        assert MUTATE in MUTATIONS, MUTATE
        if MUTATE in PR_MUT:
            pr.MUTATE = MUTATE
    rev = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    print("pulse_response_d6.py %s  base %s  mutate=%s  numpy %s" % (stage, rev, MUTATE, np.__version__), flush=True)
    cache = kw.get("--cache", "/tmp/prd6_cache")
    os.makedirs(cache, exist_ok=True)
    if stage == "sym":
        stage_sym()
    elif stage == "match":
        stage_match(int(kw["--D"]), float(kw["--h"]), cache, kw.get("--corr0"))
    elif stage == "record":
        stage_record(cache)
    elif stage == "late":
        stage_late(cache)
    elif stage == "h3":
        stage_h3(cache)
    elif stage == "control5":
        stage_control5(cache, kw.get("--match5"), "--data-only" in args)
    elif stage == "planted":
        stage_planted(cache)
    elif stage == "nonlin":
        stage_nonlin(cache, float(kw.get("--amp", "2e-4")), kw.get("--hs", "0.00353553,0.00176777"))
    bad = [n for n, ok in RESULTS if not ok]
    print("\n%d checks, %d pass, %d fail%s" % (len(RESULTS), len(RESULTS) - len(bad), len(bad), (": " + ", ".join(bad)) if bad else ""))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
