#!/usr/bin/env python3
"""The expanding throat's exponent off the mirror symmetry (#281): one-sided data with end values phi_R = phi_inf + b_R, phi_L = -phi_inf - b_L.
Uses dn.py, expansion.py, throat_locus.py and throat_scaling.py unchanged. The declarations (members, predictions, readers, bars, mutations) are section 0 of
asym_throat.md as committed before the runs of record; MEMBERS, BARS and MUTATIONS below are those tables.

    python3 asym_throat.py derive                                  CF5: k and c along u/v = m on the closed form (sympy)
    python3 asym_throat.py plant --i230=DIR                        PL1, PL2, PL3, PL3b: the planted controls, through the locus code
    python3 asym_throat.py job --D=4 --bR=0.4 --bL=0 --h=0.01 --X=400 --out=DIR      one run (npz of throat_locus.save_run)
    python3 asym_throat.py analyze --runs=DIR [--runs=DIR2]        every check and table on the stored runs (exit 1 if a check fails)
    python3 asym_throat.py all --runs=DIR --i230=DIR               derive, plant and analyze
    python3 asym_throat.py noise --runs=DIR [--mutate=noise_off]   post hoc, report only: planted noise (NZ1 to NZ3) and the parity partners' local exponents
    python3 asym_throat.py mutate --mutate=NAME --i230=DIR         derive, plant and the reduced suite with one input broken (a development cache in --cache)
    python3 asym_throat.py dev --i230=DIR                          the same with nothing broken

Units a = 1, 8 pi G = 1. The observer is #225's throat locus (the minimum of r on a slice t = const).
"""
import math
import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dn                      # noqa: E402
import throat_locus as tl      # noqa: E402
import throat_scaling as ts    # noqa: E402

MUT = None
W = ts.CRIT["jump"]["w"]
XC = ts.CRIT["jump"]["xc"]
A_PULSE = ts.CRIT["jump"]["A"]


def mut(name):
    return MUT == name


BARS = dict(k=1e-3, c=1e-3, cx=1e-3, hh=1e-3, spl=1e-3, par=1e-4, par_v=1e-3, par_phi=1e-2, sep=1e-3, phi=1e-2, pl1=1e-4, pl2=1e-12, pl3=1e-10, pl3b=1e-3,
            xmin=20.0, drop=2, slices=(0.7, 0.9, 1.1, 1.3))

# id: (D, b_R, b_L, (h, h/2), X)
MEMBERS = {
    "M0": (4, 0.2, 0.2, (0.02, 0.01), 400.0), "M1": (4, 0.4, 0.0, (0.02, 0.01), 400.0), "M2": (4, 0.0, 0.4, (0.02, 0.01), 400.0),
    "M3": (4, 0.3, 0.1, (0.02, 0.01), 400.0), "M4": (4, 0.5, -0.1, (0.02, 0.01), 400.0), "M5": (4, 0.2, 0.0, (0.02, 0.01), 400.0),
    "M6": (4, 0.2, -0.2, (0.02, 0.01), 400.0), "M7": (4, 0.05, -0.15, (0.02, 0.01), 400.0),
    "M8": (5, 0.4, 0.0, (0.01, 0.005), 200.0), "M9": (5, 0.3, 0.1, (0.01, 0.005), 200.0), "M10": (5, 0.3, -0.05, (0.01, 0.005), 200.0),
    "M11": (6, 0.3, 0.0, (0.012, 0.006), 200.0), "M12": (6, 0.2, 0.1, (0.012, 0.006), 200.0), "M13": (6, 0.3, -0.05, (0.012, 0.006), 200.0),
}
SPL_GROUPS = (("M0", "M1", "M2", "M3", "M4"), ("M8", "M9"), ("M11", "M12"))
PAR_PAIRS = (("M1", "M2"),)

# the reduced suite of the mutation runs (D = 4, h = 0.02, X = 100); members whose checks pass unmutated at this X (addendum 1 of the note)
REDUCED = {"R0": (4, 0.2, 0.2, (0.02,), 100.0), "R1": (4, 0.2, 0.0, (0.02,), 100.0), "R2": (4, 0.0, 0.2, (0.02,), 100.0), "R3": (4, 0.3, 0.1, (0.02,), 100.0)}
RED_SPL = (("R0", "R3"),)
RED_PAR = (("R1", "R2"),)

# the checks each mutation must fire on the reduced suite and the planted cases; 'maybe' are the checks whose effect is within the noise of its bar
MUTATIONS = {
    "A_one_end": (["JTK", "JTC", "JTCX", "ALT", "SEP", "PL3"], ["PHI"]),
    "offset_in": (["SEP", "PHI", "PL3"], []),
    "mirror": (["JTK", "JTC", "JTCX", "ALT", "SEP", "PAR", "SPL"], ["PHI"]),
    "c_no_drift": (["JTC", "JTCX", "CF5"], []),
    "no_last2": (["JTK"], ["ALT", "PAR", "SPL", "HH"]),
    "pl_b": (["PL1"], []),
    "pl_split": (["PL2"], []),
    "noise_off": (["NZ2"], ["NZ3"]),
}

results = []


def check(cid, text, ok, detail="", rec=True):
    ok = None if ok is None else bool(ok)
    if rec:
        results.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the claimed values (mutable)
# --------------------------------------------------------------------------------------------------------------------
def phi_inf(n):
    return math.pi / 2 * math.sqrt(n / (n - 1.0))


def A_total(n, bR, bL):
    return (2 / math.pi) * phi_inf(n) + (bR + bL) / math.pi


def A_R(n, bR, bL):
    return (2 / math.pi) * (phi_inf(n) + bR)


def A_L(n, bR, bL):
    return (2 / math.pi) * (phi_inf(n) + bL)


def A_used(n, bR, bL):
    return A_R(n, bR, bL) if mut("A_one_end") else A_total(n, bR, bL)


def offset_used(bR, bL):
    return 0.0 if mut("offset_in") else (bR - bL) / 2


def k_of(n, A):
    d = n * A * A - n - 1
    return 2 / d if d > 0 else float("inf")


def c0_of(n, A):
    return n * n * A * A / 2


def drift_factor(v):
    return np.ones_like(v) if mut("c_no_drift") else 1 - v ** 2


# --------------------------------------------------------------------------------------------------------------------
# data, runs
# --------------------------------------------------------------------------------------------------------------------
def data(n, h, X, bR, bL):
    """One-sided data: the S pulse of #230 plus a dphi pulse on the + ray (b_R) and on the - ray (-b_L), no mirror; b_R = b_L = b is jump_data(n, h, X, b) bit for bit."""
    if mut("mirror"):
        bL = bR
    N = int(round(X / h))
    pu = ts.ex.PULSE
    p = [dict(field=0, ray="+", A=A_PULSE, xc=pu["xc"], w=pu["w"]), dict(field=0, ray="-", A=-A_PULSE, xc=pu["xc"], w=pu["w"])]
    if bR:
        p.append(dict(field=0, ray="+", A=bR / (W * math.sqrt(math.pi)), xc=XC, w=W, kind="dphi"))
    if bL:
        p.append(dict(field=0, ray="-", A=-bL / (W * math.sqrt(math.pi)), xc=XC, w=W, kind="dphi"))
    return dn.ellis_rays(n, N, h, pulses=p, symmetric=False)


def slice_list(N):
    return sorted({int(f * N) for f in BARS["slices"]})


def run_name(D, bR, bL, h, X):
    return f"D{D}_R{bR:+.2f}_L{bL:+.2f}_h{h:g}_X{X:g}"


def sweep_run(d, N, log=None):
    L = tl.sweep(d, rect=True, stop=False, prof_s=slice_list(N), log=log)
    tl.locus_series(L)
    return L


def cached_run(cache, key, make, N):
    """The sweep is a function of the data alone, so the cache is keyed by the data the builder actually made (a mutation of the data changes the key)."""
    path = os.path.join(cache, key + ".npz")
    if os.path.exists(path):
        return tl.load_run(path)
    t0 = time.time()
    L = sweep_run(make(), N)
    os.makedirs(cache, exist_ok=True)
    tl.save_run(path, L, dict(key=key, secs=time.time() - t0))
    return L


def job(args):
    kv = dict(a.lstrip("-").split("=", 1) for a in args)
    D, bR, bL, h, X, out = int(kv["D"]), float(kv["bR"]), float(kv["bL"]), float(kv["h"]), float(kv["X"]), kv["out"]
    n, N = D - 2, int(round(X / h))
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    print(f"job D={D} bR={bR} bL={bL} h={h} X={X} N={N} {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    d = data(n, h, X, bR, bL)
    L = sweep_run(d, N, log=lambda m: print(m, flush=True))
    secs = time.time() - t0
    path = os.path.join(out, run_name(D, bR, bL, h, X) + ".npz")
    tl.save_run(path, L, dict(D=D, bR=bR, bL=bL, h=h, X=X, secs=secs))
    print(f"done {path} secs {secs:.0f} slices {len(L['s'])} r_end {L['r'][-1]:.1f}", flush=True)


# --------------------------------------------------------------------------------------------------------------------
# the reader
# --------------------------------------------------------------------------------------------------------------------
def reading(L, n, bR, bL):
    """#230's estimators on the locus series (the last BARS['drop'] points dropped), the claimed values, and the field and spatial tests."""
    o = tl.locus_observer(L)
    ok = np.isfinite(L["r"]) & np.isfinite(o["H"]) & np.isfinite(o["rho"]) & np.isfinite(L["tau"]) & np.isfinite(L["v"]) & (o["H"] != 0)
    ix = np.where(ok)[0]
    ix = ix if mut("no_last2") else ix[:-BARS["drop"]]
    tau, r, H, rho, v, phi = L["tau"][ix], L["r"][ix], o["H"][ix], o["rho"][ix], L["v"][ix], L["phi"][ix, 0]
    A = A_used(n, bR, bL)
    phi0 = offset_used(bR, bL)
    kl = ts.local_exponent(tau, H)
    kf, _ = ts.fit_k(tau, r, H)
    ki, g, rms = ts.k_inf(r, kl)
    rc = min(ts.CRIT["c_radius"], 0.8 * r[-1])
    c_raw, rr = ts.c_at(r, rho, H, rc)
    j = min(int(np.searchsorted(r, rc)), len(r) - 1)
    corr = drift_factor(v)
    cx_raw, gc, _ = ts.limit_fit(r, -rho / H ** 2)
    cx, _, _ = ts.limit_fit(r, -rho / H ** 2 / corr)
    k_pred, c_pred = k_of(n, A), c0_of(n, A)
    out = dict(r_end=float(r[-1]), v_end=float(v[-1]), v_c=float(v[j]), kfit=float(kf), kinf=ki, g=g, rms=rms, kl_end=float(kl[-1]), r_c=rr,
               c_raw=float(c_raw), c=float(c_raw / corr[j]), cx_raw=cx_raw, cx=cx, gc=gc, k_pred=k_pred, c_pred=c_pred, A=A, phi0=phi0,
               phi_end=float(phi[-1]), phi_pred=float(phi0 + A * math.asin(max(-1.0, min(1.0, v[-1])))))
    return out


def sep_dev(L, n, A, phi0, xmin=None):
    """Separability of the closed form on stored slices: P+ = (r^n/2)(1 + sin((phi - phi0)/A)) is a function of x+ alone and P- of x- alone. For every pair of
    stored slices s1 < s2: P+ at the same node and P- at the same x-, over live nodes with x+ and x- >= xmin, as |dP|/mean(r^n). Returns the worst over the pairs."""
    xmin = BARS["xmin"] if xmin is None else xmin
    h, N = L["h"], L["N"]
    S = sorted(L["prof"])

    def PP(s):
        p = L["prof"][s]
        r, ph = p["r"], p["phi"][0]
        i = np.arange(s + 1)
        xp, xm = i * h, (s - i) * h
        ok = np.isfinite(r) & np.isfinite(ph) & (~p["dead"]) & (xp >= xmin) & (xm >= xmin) & (xp <= N * h) & (xm <= N * h)
        u = np.sin(np.clip((ph - phi0) / A, -math.pi / 2, math.pi / 2))
        rn = r ** n
        return ok, rn, rn / 2 * (1 + u), rn / 2 * (1 - u)

    worst = 0.0
    for a in range(len(S)):
        for b in range(a + 1, len(S)):
            s1, s2 = S[a], S[b]
            ok1, rn1, Pp1, Pm1 = PP(s1)
            ok2, rn2, Pp2, Pm2 = PP(s2)
            m = s1 + 1
            sel = ok1[:m] & ok2[:m]
            if sel.any():
                worst = max(worst, float(np.max(np.abs(Pp2[:m] - Pp1[:m])[sel] / (0.5 * (rn1[:m] + rn2[:m])[sel]))))
            j = np.arange(s1 + 1)
            i1, i2 = s1 - j, s2 - j
            sel = ok1[i1] & ok2[i2]
            if sel.any():
                worst = max(worst, float(np.max(np.abs(Pm2[i2] - Pm1[i1])[sel] / (0.5 * (rn1[i1] + rn2[i2]))[sel])))
    return worst


def summarize(L, n, bR, bL):
    s = reading(L, n, bR, bL)
    s["sep"] = sep_dev(L, n, s["A"], s["phi0"])
    return s


# --------------------------------------------------------------------------------------------------------------------
# CF5 (sympy; shares nothing with dn.py)
# --------------------------------------------------------------------------------------------------------------------
def chk_CF5():
    """CF5: on the closed form, an observer along u = m v (u, v the closed-form null coordinates, proper time d tau = sqrt(2m) e^{-f/2} ds) has
    k = 2/(nA^2 - n - 1) and c = (n^2 A^2/2)(1 - nu^2), nu = (m - 1)/(m + 1), as exact residuals."""
    import sympy as sp
    bad, lines = [], []
    for nn in ts.CRIT["n_sym"]:
        u, v, A, s, m = sp.symbols("u v A s m", positive=True)
        n = sp.Integer(nn)
        S = u + v
        r = S ** (1 / n)
        phi = A * sp.asin((u - v) / S)
        f = ((n - 1) / n - A ** 2) * sp.log(S / 2) + A ** 2 * sp.log(u * v)
        d = sp.diff
        dtau = sp.sqrt(2 * m) * sp.exp(-f / 2)
        sub = {u: m * s, v: s}
        H = sp.simplify(((m * d(r, u) + d(r, v)) / r / dtau).subs(sub))
        rho = sp.simplify((-sp.exp(f) * (m ** 2 * d(phi, u) ** 2 + d(phi, v) ** 2) / (2 * m)).subs(sub))
        c = sp.simplify(-rho / H ** 2)
        nu = (m - 1) / (m + 1)
        c_claim = n ** 2 * A ** 2 / 2 * (1 if mut("c_no_drift") else (1 - nu ** 2))
        k = sp.simplify(-1 / (sp.diff(1 / H, s) / sp.simplify(dtau.subs(sub))))
        rc, rk = sp.simplify(c - c_claim), sp.simplify(k - 2 / (n * A ** 2 - n - 1))
        lines.append(f"n = {nn}: c residual {rc}, k residual {rk}")
        if rc != 0 or rk != 0:
            bad.append(nn)
    for ln in lines:
        print("    CF5 " + ln)
    check("CF5", "on the closed form along u/v = m: k = 2/(nA^2 - n - 1) and c = (n^2 A^2/2)(1 - nu^2), nu = (m - 1)/(m + 1), exact", not bad,
          f"n = {list(ts.CRIT['n_sym'])}; failing n: {bad}")


# --------------------------------------------------------------------------------------------------------------------
# the planted controls
# --------------------------------------------------------------------------------------------------------------------
def synth_L(n, A, phi0, pp, pm, h=0.02, N=5000, qpow=2.0, cross=0.0):
    """Slices of the closed form with P+ = pp x+^q, P- = pm x-^q (+ cross x+ x-^(q-1) in P+ for the control that must fire)."""
    prof = {}
    for s in slice_list(N):
        i = np.arange(s + 1)
        xp, xm = np.maximum(i * h, 1e-9), np.maximum((s - i) * h, 1e-9)
        Pp = pp * xp ** qpow + cross * xp * xm
        Pm = pm * xm ** qpow
        r = (Pp + Pm) ** (1.0 / n)
        phi = phi0 + A * np.arcsin((Pp - Pm) / (Pp + Pm))
        prof[s] = dict(r=r, phi=phi[None, :], dead=np.zeros(s + 1, bool))
    return dict(h=h, N=N, prof=prof)


def chk_PL3():
    n, bR, bL = 2, 0.4, 0.0
    A_true, phi0_true = A_total(n, bR, bL), (bR - bL) / 2
    L = synth_L(n, A_true, phi0_true, 0.8, 1.3)
    dev = sep_dev(L, n, A_used(n, bR, bL), offset_used(bR, bL))
    check("PL3", "the separability test on the exact closed form with P+ != P- (A = 1.54154, phi0 = 0.2) reads zero", dev <= BARS["pl3"], f"{dev:.2e} (bar {BARS['pl3']:g})")
    dev0 = sep_dev(synth_L(n, A_true, phi0_true, 0.8, 1.3, cross=0.002), n, A_true, phi0_true)
    print(f"    PL3b as first declared (P+ = 0.8 x+^2 + 0.002 x+ x-): {dev0:.2e}, report only (below the bar {BARS['pl3b']:g}: the declared amplitude was too small)")
    devb = sep_dev(synth_L(n, A_true, phi0_true, 0.8, 1.3, cross=0.004), n, A_true, phi0_true)
    check("PL3b", "the same test on a P+ that depends on x- as well (P+ = 0.8 x+^2 + 0.004 x+ x-) must fire", devb > BARS["pl3b"], f"{devb:.2e} (fires above {BARS['pl3b']:g})")


def chk_PL12(cache, i230):
    n, h, X = 2, 0.02, 100.0
    N = int(round(X / h))
    b = 0.19 if mut("pl_b") else 0.2
    Lj = cached_run(cache, f"J_b{b:+.3f}_h{h:g}_X{X:g}", lambda: ts.jump_data(n, h, X, b), N)
    sj = reading(Lj, n, 0.2, 0.2)
    stored = ts.summarize(os.path.join(i230, "runs", "D4_S_b+0.2_h0.02_X100.npz"))
    rel = sj["kinf"] / stored["kinf"] - 1
    check("PL1", "#230's planted mirror member (D = 4, b = 0.2, h = 0.02, X = 100) through the locus reader gives its stored k_inf", abs(rel) <= BARS["pl1"],
          f"locus {sj['kinf']:.9f}, stored {stored['kinf']:.9f}, relative {rel:+.2e} (bar {BARS['pl1']:g}); locus r_end {sj['r_end']:.1f}, stored {stored['r_end']:.1f}")
    bR, bL = (0.21, 0.19) if mut("pl_split") else (0.2, 0.2)
    dj, do = ts.jump_data(n, h, X, 0.2), data(n, h, X, bR, bL)
    dmax = max(float(np.abs(dj.Sp - do.Sp).max()), float(np.abs(dj.Sm - do.Sm).max()))
    Lo = cached_run(cache, f"O_R{bR:+.3f}_L{bL:+.3f}_h{h:g}_X{X:g}", lambda: data(n, h, X, bR, bL), N)
    Lr = cached_run(cache, f"J_b{0.2:+.3f}_h{h:g}_X{X:g}", lambda: ts.jump_data(n, h, X, 0.2), N)
    so, sr = reading(Lo, n, 0.2, 0.2), reading(Lr, n, 0.2, 0.2)
    rk = abs(so["kinf"] / sr["kinf"] - 1)
    check("PL2", "the mirror member written as one-sided data (b_R, b_L) = (0.2, 0.2): the ray arrays equal jump_data's exactly and the locus k_inf equals PL1's",
          dmax == 0.0 and rk <= BARS["pl2"], f"max |dS| {dmax:.1e}, relative k_inf difference {rk:.1e} (bar {BARS['pl2']:g})")


# --------------------------------------------------------------------------------------------------------------------
# the checks on a set of members
# --------------------------------------------------------------------------------------------------------------------
# the runs made while the design was developed (raw I281-dh170/dev/): X = 100 unless stated; none at the second h of any member
DEV = {
    "M0": "D4 h=0.02 X=100", "M1": "D4 h=0.02 X=100, 200, 400", "M2": "D4 h=0.02 X=100", "M3": "D4 h=0.02 X=100", "M4": "D4 h=0.02 X=100",
    "M5": "D4 h=0.02 X=100", "M6": "D4 h=0.02 X=100", "M7": "D4 h=0.02 X=100", "M8": "D5 h=0.01 X=100", "M10": "D5 h=0.01 X=100",
    "M11": "D6 h=0.012 X=100", "M13": "D6 h=0.012 X=100",
}
HELD = tuple(m for m in MEMBERS if m not in DEV)


def members_table(S):
    print("\n    id    D  (bR, bL)        total    A        k_pred    c0        run in development")
    for mid, m in S.items():
        n = m["D"] - 2
        A = A_used(n, m["bR"], m["bL"])
        print(f"    {mid:<4s}  {m['D']}  ({m['bR']:+.2f}, {m['bL']:+.2f})   {m['bR'] + m['bL']:+.2f}   {A:.5f}  {k_of(n, A):8.5f}  {c0_of(n, A):8.5f}  {DEV.get(mid, 'none (held out)') if mid in MEMBERS else 'reduced suite'}")


def tables(S):
    print("\n    k and the field    id    D  (bR, bL)       h        r_end   v_end     k_pred    k_inf     rel      g     kfit     kl_end    SEP     PHI")
    for mid, m in S.items():
        for h, s in sorted(m["runs"].items(), reverse=True):
            print(f"    {mid:<4s}  {m['D']}  ({m['bR']:+.2f}, {m['bL']:+.2f})  {h:<8g} {s['r_end']:8.1f} {s['v_end']:+8.4f} {s['k_pred']:8.5f} {s['kinf']:8.5f} {s['kinf'] / s['k_pred'] - 1:+.1e} {s['g']:5.2f} "
                  f"{s['kfit']:8.5f} {s['kl_end']:8.5f} {s['sep']:.1e} {s['phi_end'] - s['phi_pred']:+.1e}")
    print("\n    c (rel = c / prediction - 1)   at r = r_c: raw c against c0 and against c0 (1 - v_c^2); extrapolated (limit_fit, last e-fold): raw against c0 and against c0 (1 - v_end^2)")
    print("    id    h        r_c     v_c      c        c0       c0(1-v^2)   rel c0     rel c0(1-v^2)   cx_raw    rel c0     rel c0(1-v_end^2)   cx_corr   rel c0")
    for mid, m in S.items():
        for h, s in sorted(m["runs"].items(), reverse=True):
            c0, vc, ve = s["c_pred"], s["v_c"], s["v_end"]
            print(f"    {mid:<4s}  {h:<8g} {s['r_c']:6.1f} {vc:+8.4f} {s['c_raw']:8.5f} {c0:8.5f} {c0 * (1 - vc ** 2):8.5f}   {s['c_raw'] / c0 - 1:+.2e}   {s['c_raw'] / (c0 * (1 - vc ** 2)) - 1:+.2e}"
                  f"        {s['cx_raw']:8.5f}  {s['cx_raw'] / c0 - 1:+.2e}   {s['cx_raw'] / (c0 * (1 - ve ** 2)) - 1:+.2e}            {s['cx']:8.5f}  {s['cx'] / c0 - 1:+.2e}")


def verdicts(S, ids, spl_groups, par_pairs):
    """The checks over the members in ids (SPL: the groups that contain one of them, spread over the whole group; PAR: the pairs that contain one of them)."""
    out = []
    rows = {(mid, h): s for mid, m in S.items() if mid in ids for h, s in m["runs"].items()}

    def gate(cid, text, fn, bar):
        if not rows:
            out.append((cid, text, None, "no run"))
            return
        vals = {k: abs(fn(s)) for k, s in rows.items()}
        who = max(vals, key=lambda k: math.inf if math.isnan(vals[k]) else vals[k])
        w = vals[who]
        out.append((cid, text, (not math.isnan(w)) and w <= bar, f"worst {w:.2e} at {who} (bar {bar:g}), {len(rows)} runs"))

    gate("JTK", "k_inf of every member at every h against 2/(nA^2 - n - 1), A the total step", lambda s: s["kinf"] / s["k_pred"] - 1, BARS["k"])
    gate("JTC", "c at r = 50a (0.8 r_end if shorter) divided by (1 - v^2) against n^2 A^2/2 (conditional on v = nu, nu = (m - 1)/(m + 1))", lambda s: s["c"] / s["c_pred"] - 1, BARS["c"])
    gate("JTCX", "c divided by (1 - v^2), extrapolated (limit_fit over the last e-fold), against n^2 A^2/2 (conditional on v = nu)", lambda s: s["cx"] / s["c_pred"] - 1, BARS["cx"])
    gate("SEP", "the separability test of 0.3 (P+ a function of x+, P- of x-)", lambda s: s["sep"], BARS["sep"])
    gate("PHI", "phi at the locus end against phi0 + A arcsin v", lambda s: s["phi_end"] - s["phi_pred"], BARS["phi"])
    bad, nalt = [], 0
    for mid, m in S.items():
        n = m["D"] - 2
        if mid not in ids or abs(m["bR"] - m["bL"]) < 1e-12:
            continue
        for h, s in m["runs"].items():
            nalt += 1
            kR, kL = k_of(n, A_R(n, m["bR"], m["bL"])), k_of(n, A_L(n, m["bR"], m["bL"]))
            d0 = abs(s["kinf"] - s["k_pred"])
            if not (d0 < abs(s["kinf"] - kR) and d0 < abs(s["kinf"] - kL)):
                bad.append((mid, h))
    out.append(("ALT", "k_inf of each member with b_R != b_L is closer to the claimed k than to the R-only and the L-only k", (not bad) if nalt else None, f"{nalt} runs; failing: {bad}"))
    w, who, nh = 0.0, None, 0
    for mid, m in S.items():
        hs = sorted(m["runs"])
        if mid in ids and len(hs) == 2:
            nh += 1
            x = abs(m["runs"][hs[0]]["kinf"] / m["runs"][hs[1]]["kinf"] - 1)
            if not (x < w):
                w, who = x, mid
    out.append(("HH", "k_inf at the two h of each member", (w <= BARS["hh"]) if nh else None, f"worst {w:.2e} at {who} (bar {BARS['hh']:g}), {nh} members" if nh else "no member with two h"))
    w, who, ng = 0.0, None, 0
    for grp in spl_groups:
        gids = [g for g in grp if g in S]
        if len(gids) < 2 or not (set(gids) & set(ids)):
            continue
        for h_i in range(2):
            ks = []
            for g in gids:
                hs = sorted(S[g]["runs"], reverse=True)
                if h_i < len(hs):
                    ks.append(S[g]["runs"][hs[h_i]]["kinf"])
            if len(ks) >= 2:
                ng += 1
                x = (max(ks) - min(ks)) / (sum(ks) / len(ks))
                if not (x < w):
                    w, who = x, (grp, h_i)
    out.append(("SPL", "k_inf of members with the same total step, max - min over the group, at each h", (w <= BARS["spl"]) if ng else None,
                f"worst {w:.2e} at {who} (bar {BARS['spl']:g}), {ng} groups x h" if ng else "no group"))
    ok, det, npair = True, [], 0
    for a, b in par_pairs:
        if a not in S or b not in S or not ({a, b} & set(ids)):
            continue
        for h in sorted(S[a]["runs"]):
            if h not in S[b]["runs"]:
                continue
            npair += 1
            sa, sb = S[a]["runs"][h], S[b]["runs"][h]
            dk, dv, dp = abs(sa["kinf"] / sb["kinf"] - 1), abs(sa["v_end"] + sb["v_end"]), abs(sa["phi_end"] + sb["phi_end"])
            det.append(f"{a}/{b} h={h:g}: dk {dk:.1e}, |v+v'| {dv:.1e}, |phi+phi'| {dp:.1e}")
            ok = ok and dk <= BARS["par"] and dv <= BARS["par_v"] and dp <= BARS["par_phi"]
    out.append(("PAR", "parity partners: k_inf equal, v and the field at the end of opposite sign", ok if npair else None, "; ".join(det) if npair else "no pair"))
    return out


def analyze(S, spl_groups, par_pairs, held=()):
    members_table(S)
    tables(S)
    print("\n    all members:")
    for cid, text, ok, detail in verdicts(S, set(S), spl_groups, par_pairs):
        check(cid, text, ok, detail)
    h = [m for m in held if m in S]
    if h:
        print(f"\n    held out ({', '.join(h)}: not run in development; the verdicts of the members alone, same bars, not counted twice):")
        for cid, text, ok, detail in verdicts(S, set(h), spl_groups, par_pairs):
            check(cid + " held out", text, ok, detail, rec=False)



# --------------------------------------------------------------------------------------------------------------------
# suites
# --------------------------------------------------------------------------------------------------------------------
def reduced_suite(cache):
    S = {}
    for mid, (D, bR, bL, hs, X) in REDUCED.items():
        n = D - 2
        runs = {}
        for h in hs:
            N = int(round(X / h))
            bRd, bLd = (bR, bR) if mut("mirror") else (bR, bL)
            L = cached_run(cache, f"O_R{bRd:+.3f}_L{bLd:+.3f}_h{h:g}_X{X:g}", lambda: data(n, h, X, bR, bL), N)
            runs[h] = summarize(L, n, bR, bL)
        S[mid] = dict(D=D, bR=bR, bL=bL, runs=runs)
    return S


def stored_suite(dirs):
    S = {}
    for mid, (D, bR, bL, hs, X) in MEMBERS.items():
        n = D - 2
        runs = {}
        for h in hs:
            for dr in dirs:
                p = os.path.join(dr, run_name(D, bR, bL, h, X) + ".npz")
                if os.path.exists(p):
                    runs[h] = summarize(tl.load_run(p), n, bR, bL)
                    break
        if runs:
            S[mid] = dict(D=D, bR=bR, bL=bL, runs=runs)
        else:
            print(f"    {mid}: no stored run")
    return S


# --------------------------------------------------------------------------------------------------------------------
# Post hoc, after the JTK misses of the runs of record were seen. Report only: it changes no bar and no verdict.
# The question: is the miss of k_inf at the finer h the size that the finer h's scatter of the local exponent makes it? Each member's coarser-h series
# gets white noise of the variance that the finer h's fit residual has beyond the coarser h's (sigma^2 = rms_f^2 - rms_c^2), 200 seeds, and the
# unchanged ts.k_inf reads it. Criteria, written before the first run of this command:
#   NZ1  kseries reproduces the stored k_inf of the coarser run to 1e-12 relative, for every member.
#   NZ2  the observed finer-h k_inf (relative to the prediction) lies inside the 2.5 to 97.5 percentile band of the planted ones for at least 12 of the
#        14 members. (--mutate=noise_off sets sigma = 0, the band collapses onto the coarser-h value, and NZ2 must fail.)
#   NZ3  every member whose finer-h read misses the 1e-3 bar has at least 5 % of the planted reads past 1e-3.
# White noise is an assumption: the scatter of a numerical derivative is correlated, so the test is not a proof of the cause; it shows whether the
# observed size is what scatter of the observed size does to this estimator.
# --------------------------------------------------------------------------------------------------------------------
NZ = dict(seeds=200, band=(2.5, 97.5), in_band=12, miss=1e-3, miss_fraction=0.05)


def kseries(L):
    """r and the local exponent of a stored locus series, as `reading` takes them (the last BARS['drop'] points dropped)."""
    o = tl.locus_observer(L)
    ok = np.isfinite(L["r"]) & np.isfinite(o["H"]) & np.isfinite(o["rho"]) & np.isfinite(L["tau"]) & np.isfinite(L["v"]) & (o["H"] != 0)
    ix = np.where(ok)[0][:-BARS["drop"]]
    return L["r"][ix], ts.local_exponent(L["tau"][ix], o["H"][ix])


def chk_noise(S, dirs):
    print("\n    id    D  h_coarse  h_fine    rms_c     rms_f   f/c   sigma     k_inf rel (coarse, fine g)         planted: median     2.5%      97.5%   past bar  g<0.06   in band   kfit rel  kl_end rel (finer h)")
    in_band, misses, nz1, expected = 0, [], [], 0.0
    for mid, m in S.items():
        D, bR, bL, _, X = MEMBERS[mid]
        hc, hf = sorted(m["runs"], reverse=True)
        sc, sf = m["runs"][hc], m["runs"][hf]
        path = next(os.path.join(dr, run_name(D, bR, bL, hc, X) + ".npz") for dr in dirs if os.path.exists(os.path.join(dr, run_name(D, bR, bL, hc, X) + ".npz")))
        r, kl = kseries(tl.load_run(path))
        ki0 = ts.k_inf(r, kl)[0]
        nz1.append(abs(ki0 - sc["kinf"]) / abs(ki0))
        sigma = 0.0 if mut("noise_off") else math.sqrt(max(sf["rms"] ** 2 - sc["rms"] ** 2, 0.0))
        kp = sc["k_pred"]
        planted = np.array([ts.k_inf(r, kl + np.random.default_rng(seed).normal(0.0, sigma, len(kl)))[:2] for seed in range(NZ["seeds"])])
        rel, g = planted[:, 0] / kp - 1, planted[:, 1]
        lo, med, hi = np.percentile(rel, [NZ["band"][0], 50, NZ["band"][1]])
        obs = sf["kinf"] / kp - 1
        inside = lo - 1e-15 <= obs <= hi + 1e-15
        in_band += inside
        past = float(np.mean(np.abs(rel) > NZ["miss"]))
        expected += past
        if abs(obs) > NZ["miss"]:
            misses.append((mid, past))
        print(f"    {mid:<4s}  {D}  {hc:<8g}  {hf:<8g}  {sc['rms']:.2e}  {sf['rms']:.2e}  {sf['rms'] / sc['rms']:4.1f}  {sigma:.2e}  {sc['kinf'] / kp - 1:+.1e}  {obs:+.1e} {sf['g']:4.2f}"
              f"               {med:+.1e}  {lo:+.1e}  {hi:+.1e}   {past:6.1%}  {float(np.mean(g < 0.06)):6.1%}   {'yes' if inside else 'NO':<3s}    {sf['kfit'] / kp - 1:+.1e}  {sf['kl_end'] / kp - 1:+.1e}")
    print(f"    report only: planted noise puts {expected:.2f} of the {len(S)} finer-h reads past the bar; observed {len(misses)}")
    check("NZ1", "kseries reproduces the stored k_inf of the coarser run", max(nz1) <= 1e-12, f"worst {max(nz1):.1e}, {len(nz1)} members")
    check("NZ2", "the observed finer-h k_inf lies in the planted 2.5 to 97.5 percent band", in_band >= NZ["in_band"], f"{in_band} of {len(S)} members (need {NZ['in_band']})")
    check("NZ3", "each finer-h member past the bar has at least 5 % of the planted reads past it", all(f >= NZ["miss_fraction"] for _, f in misses),
          "; ".join(f"{mid} {f:.1%}" for mid, f in misses) or "no member past the bar")


def partners(S, dirs):
    """Report only. The parity partners' (b_R, b_L) = (0.4, 0) and (0, 0.4) data are mirror images: how much do r and the local exponent of the two differ?"""
    ids = [mid for mid, (D, bR, bL, _, _) in MEMBERS.items() if D == 4 and (bR, bL) in ((0.4, 0.0), (0.0, 0.4))]
    print(f"\n    parity partners {ids[0]}, {ids[1]}: the stored r series, the local exponent over the last e-fold of r")
    print("    h        points  max |dr|/r  median |dk_loc|  rms dk_loc  max |dk_loc|  at r      (max outside the window)")
    for h in sorted(S[ids[0]]["runs"], reverse=True):
        series = []
        for mid in ids:
            D, bR, bL, _, X = MEMBERS[mid]
            path = next(os.path.join(dr, run_name(D, bR, bL, h, X) + ".npz") for dr in dirs if os.path.exists(os.path.join(dr, run_name(D, bR, bL, h, X) + ".npz")))
            series.append(kseries(tl.load_run(path)))
        (ra, ka), (rb, kb) = series
        w = ra >= ra[-1] / np.e
        d = np.abs(ka - kb)
        print(f"    {h:<7g}  {int(w.sum()):6d}  {np.max(np.abs(ra - rb) / ra):.1e}    {np.median(d[w]):.1e}        {np.sqrt(np.mean(d[w] ** 2)):.1e}    {np.max(d[w]):.1e}   {ra[w][np.argmax(d[w])]:6.1f}    {np.max(d[~w]):.1e}")


def main():
    global MUT
    argv = sys.argv[1:]
    if not argv:
        sys.exit(__doc__)
    cmd, rest = argv[0], argv[1:]
    runs, i230, cache, mutname = [], None, os.path.join(tempfile.gettempdir(), "asym_throat_cache"), None
    for x in rest:
        if x.startswith("--runs="):
            runs.append(x.split("=", 1)[1])
        elif x.startswith("--i230="):
            i230 = x.split("=", 1)[1]
        elif x.startswith("--cache="):
            cache = x.split("=", 1)[1]
        elif x.startswith("--mutate="):
            mutname = x.split("=", 1)[1]
    if mutname:
        if mutname not in MUTATIONS:
            sys.exit(f"unknown mutation {mutname}; known: {', '.join(sorted(MUTATIONS))}")
        if mutname == "noise_off" and cmd != "noise":
            sys.exit("noise_off belongs to the noise command: python3 asym_throat.py noise --runs=DIR --mutate=noise_off")
        MUT = mutname
    if cmd == "job":
        job([x for x in rest if not x.startswith("--mutate=")])
        return
    print(f"asym_throat.py {cmd}: mutation {MUT}, numba {dn.nb.__version__ if dn.HAVE_NUMBA else 'absent'}, numpy {np.__version__}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd in ("derive", "all", "mutate", "dev"):
        chk_CF5()
    if cmd in ("plant", "all", "mutate", "dev"):
        if i230 is None:
            sys.exit("--i230=DIR (negative-mass-raw/I230-dh610) is needed for PL1")
        chk_PL3()
        chk_PL12(cache, i230)
    if cmd in ("analyze", "all"):
        S = stored_suite(runs)
        analyze(S, SPL_GROUPS, PAR_PAIRS, HELD)
    elif cmd in ("mutate", "dev"):
        analyze(reduced_suite(cache), RED_SPL, RED_PAR)
    elif cmd == "noise":
        chk_noise(stored_suite(runs), runs)
        if not MUT:
            partners(stored_suite(runs), runs)
    bad = [c for c, ok in results if ok is False]
    print(f"\n{sum(1 for _, ok in results if ok)} of {sum(1 for _, ok in results if ok is not None)} checks pass; failing: {bad}")
    if cmd == "mutate" or (cmd == "noise" and MUT):
        sure, maybe = MUTATIONS[mutname]
        fired = set(bad)
        print(f"mutation {mutname}: declared {sorted(sure)} (maybe {sorted(maybe)}); fired {sorted(fired)}; " + ("declared all fired" if set(sure) <= fired else f"SILENT: {sorted(set(sure) - fired)}")
              + ("" if fired <= set(sure) | set(maybe) else f"; extra: {sorted(fired - set(sure) - set(maybe))}"))
    sys.exit(1 if (bad and cmd != "mutate" and not (cmd == "noise" and MUT)) else 0)


if __name__ == "__main__":
    main()
