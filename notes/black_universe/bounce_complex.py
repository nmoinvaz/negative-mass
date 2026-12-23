#!/usr/bin/env python3
"""Growing radial modes of #223's members counted in the complex W plane (argument principle) and the weak modes by mapped
finite differences with Richardson extrapolation (#236). Design: section 1 of bounce_complex.md in this directory.
Imports bounce.py unchanged (the background Bg, member_spec, the shooting pieces, the spectral check).

  bounce_complex.py planted_ap [--mutate=M]            P-A1 (known zeros of a function), P-A2 (Poeschl-Teller, complex depth), D-S
  bounce_complex.py ap ID [--region=C1|C0|C1big] [--res=R1|both] [--out=F.json] [--mutate=M]   count in a rectangle (and the real roots)
  bounce_complex.py spectral_count ID [--region=C1|C0] [--out=F.json]   eigenvalues of bounce's S-A and S-B inside the rectangle
  bounce_complex.py ap_report DIR                      table: AP counts against the spectral counts and #223's roots
  bounce_complex.py merger [--out=F.json] [--mutate=M] merger of the two real roots of S (m = 0.1 ... 0.2)
  bounce_complex.py planted_fd [--mutate=M]            P-B1, P-B2, P-B3: planted weakly bound states through the finite-difference code
  bounce_complex.py fd ID [--out=F.json] [--mutate=M]  weak modes of one member by finite differences with Richardson
  bounce_complex.py fd_report DIR                      B1 ... B5 over the fd_*.json in DIR
  bounce_complex.py planted_fd2 / planted_ellis        P-B1, P-B2, P-B4 (a pole, k = 0.08) / P-B5 (the Ellis wormhole through the pole code)
  bounce_complex.py follow / refine ID Re Im           the pair of S followed in m / the shooting root of a pair near (Re, Im)
  bounce_complex.py vhat_check                         the V-hat of the finite-difference code against Bg.Vhat
  options: planted_ap --part=A1|A2|DS; merger --quick; every command takes --mutate=NAME (bounce's own: eps, ned_off; this file's: see OWN_MUT)

Every command exits 1 when a criterion fails (a mutated run is meant to exit 1). Units: b = 1 (a = 1 for S).
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv0 = sys.argv
sys.argv = [sys.argv[0]]
import bounce as B  # noqa: E402  (unchanged)
sys.argv = _argv0

MUT = set()            # this file's mutations; bounce's own (eps, ned_off, ...) go to B.MUT
_NORMC_ORIG = B.normc


def mutating(name):
    return name in MUT


def normc_real(s):
    """division by max(|Y|, |Y_x|): a real positive number, so the phase of the Wronskian mismatch is that of the analytic
    determinant and no pole is added (bounce.normc divides by Y + c Y_x, which can vanish at complex W)"""
    s[1:] /= max(abs(s[1]), abs(s[2]))
    return s


def install_normc():
    B.normc = _NORMC_ORIG if mutating("norm_analytic") else normc_real


# ---------------------------------------------------------------------------------------------- declared settings
THETA = 0.7                  # largest phase increment between neighbouring contour nodes at level 2 (rad)
N0 = 20                      # initial intervals per 2.0 of edge length
MAXDEPTH = 10
INT_MARGIN = 0.05            # the raw winding must be within this of an integer
REGIONS = {"C1": (0.03, 2.0, -1.2, 1.2), "C0": (0.004, 0.03, -0.1, 0.1), "C1big": (0.03, 4.0, -3.0, 3.0)}
S_GRID = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
B1_GRID = [0.74, 0.745, 0.75, 0.755, 0.76, 0.765, 0.77, 0.775]
C0_MEMBERS = ["S_m0.3", "S_m0.35", "S_m0.4", "S_m0.45"]
# roots of #223 (README Sec. 4 and 7) restricted to the region: real W, complex pairs counted twice
PRED = {("S_m0.1", "C1"): 2, ("S_m0.2", "C1"): 2, ("S_m0.3", "C1"): 2, ("S_m0.4", "C1"): 0, ("S_m0.45", "C1"): 1,
        ("B1_q0.74", "C1"): 2, ("B1_q0.76", "C1"): 2, ("B1_q0.77", "C1"): 3, ("B1_q0.775", "C1"): 1,
        ("S_m0.3", "C0"): 0, ("S_m0.4", "C0"): 1, ("S_m0.45", "C0"): 0}
SEC223 = {  # the same, as lists (Sec. 4, 7), for the table
    "S_m0.1": ["0.55641", "0.608131"], "S_m0.2": ["0.506993 +- 0.36810i"], "S_m0.3": ["0.398398 +- 0.38720i"],
    "S_m0.4": ["0.0107401"], "S_m0.45": ["0.0942891"],
    "B1_q0.74": ["0.0502899", "0.224485"], "B1_q0.76": ["0.102543", "0.152211"], "B1_q0.77": ["0.0395523", "0.12126 +- 0.09153i"],
    "B1_q0.775": ["0.0737792"]}
PT_NU = 2.3 + 0.2j
PT_REGIONS = {"P": (0.1, 3.0, -0.6, 0.6, 6), "Pp": (1.0, 3.0, -0.6, 0.6, 4)}   # re0, re1, im0, im1, known count


def say(ok, tag, msg):
    print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)
    return bool(ok)


# ---------------------------------------------------------------------------------------------- the argument principle
def rect(re0, re1, im0, im1):
    return [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]


def ap_count(F, corners, ts_init=None, n0=N0, theta=THETA):
    """winding number of F along the closed rectangle (counterclockwise), by the sum of arg(F_(k+1)/F_k). Level 1: nodes bisected
    until every increment <= theta; level 2: every interval halved once, then the same rule. F is evaluated once per node."""
    cache = {}
    nev = [0]
    coarse = mutating("ap_coarse")
    if coarse:
        n0, theta = 1.5, 3.1

    def val(z):
        key = (round(z.real, 12), round(z.imag, 12))
        if key not in cache:
            cache[key] = complex(F(z))
            nev[0] += 1
        return cache[key]
    edges = [(corners[i], corners[(i + 1) % 4]) for i in range(4)]
    pos = lambda e, t: edges[e][0] + (edges[e][1] - edges[e][0]) * t   # noqa: E731
    dphi = lambda e, t0, t1: (-1.0 if mutating("ap_conj") else 1.0) * float(np.angle(val(pos(e, t1)) * np.conj(val(pos(e, t0)))))   # noqa: E731
    elen = [abs(b - a) for a, b in edges]

    def refine(ts):
        again = True
        while again:
            again = False
            for e in range(4):
                new = [ts[e][0]]
                for t0, t1 in zip(ts[e][:-1], ts[e][1:]):
                    if abs(dphi(e, t0, t1)) > theta and (t1 - t0) * elen[e] > 2.0 / N0 * 2.0**-MAXDEPTH:
                        new.append(0.5 * (t0 + t1))
                        again = True
                    new.append(t1)
                ts[e] = new
        return ts

    def total(ts):
        sums = [sum(dphi(e, t0, t1) for t0, t1 in zip(ts[e][:-1], ts[e][1:])) for e in range(4)]
        if mutating("ap_open"):
            sums = sums[:3]
        return sum(sums) / (2 * math.pi), max(abs(dphi(e, t0, t1)) for e in range(4) for t0, t1 in zip(ts[e][:-1], ts[e][1:]))
    if ts_init is None:
        ts = [list(np.linspace(0, 1, max(2, int(math.ceil(n0 * elen[e] / 2.0))) + 1)) for e in range(4)]
    else:
        ts = [list(t) for t in ts_init]
    ts1 = refine(ts)
    N1, m1 = total(ts1)
    ts1_save = [list(t) for t in ts1]
    if coarse:
        ts2 = ts1
    else:
        ts2 = [[x for t0, t1 in zip(t[:-1], t[1:]) for x in (t0, 0.5 * (t0 + t1))] + [t[-1]] for t in ts1]
        ts2 = refine(ts2)
    N2, m2 = total(ts2)
    ab = {k: abs(v) for k, v in cache.items()}
    kmin = min(ab, key=ab.get)
    ref = float(np.median(list(ab.values())))
    return dict(N1=N1, N2=N2, I1=int(round(N1)), I2=int(round(N2)), margin1=abs(N1 - round(N1)), margin2=abs(N2 - round(N2)),
                maxstep1=m1, maxstep2=m2, nodes1=sum(len(t) for t in ts1_save), nodes2=sum(len(t) for t in ts2), nev=nev[0],
                minabs=ab[kmin], minabs_rel=ab[kmin] / ref, W_at_min=[kmin[0], kmin[1]], ts1=ts1_save)


def ap_criteria(tag, r, known=None):
    """(a) integer margin at both levels, (b) the levels agree, (c) no increment above THETA at level 2; known: the exact count"""
    ok = True
    ok &= say(r["margin1"] <= INT_MARGIN and r["margin2"] <= INT_MARGIN, tag + " (a) integer margin",
              f"raw winding {r['N1']:.4f} (level 1, {r['nodes1']} nodes), {r['N2']:.4f} (level 2, {r['nodes2']} nodes), declared within {INT_MARGIN} of an integer")
    ok &= say(r["I1"] == r["I2"], tag + " (b) levels agree", f"{r['I1']} against {r['I2']}")
    ok &= say(r["maxstep2"] <= THETA + 1e-9, tag + " (c) step", f"largest increment at level 2 {r['maxstep2']:.3f} rad, declared <= {THETA}")
    if known is not None:
        ok &= say(r["I2"] == known, tag + " known count", f"{r['I2']} against the known {known}")
    return ok


# ---------------------------------------------------------------------------------------------- planted: a function
def planted_function(W):
    zs = [0.3, 0.7, 1.0 + 0.4j, 1.0 - 0.4j, 3.0, 0.031]
    out = np.exp(W)
    for z in zs:
        out = out * (W - z)
    return out


# ---------------------------------------------------------------------------------------------- planted: Poeschl-Teller
def pt_D(nu, W, res, depth=1.0):
    """Wronskian mismatch of u'' = (V + W^2) u, V = -depth nu (nu + 1) sech^2 x, decaying at both ends (as bounce's P4); for
    Re nu > 0 the bound states are W = nu - n (Re > 0)"""
    p = dict(B.RES[res]); rtol = p["rtol"]
    V = lambda x: -depth * nu * (nu + 1) / np.cosh(np.clip(x, -300, 300))**2   # noqa: E731
    xw = 60.0
    r0 = max(p["rmax0"], 20.0 / W.real, xw + 60.0)
    f = lambda x, s: [1.0, s[2], (V(s[0].real) + W * W) * s[1]]   # noqa: E731
    at = [1e-12, 1e-30, 1e-30]
    sl = np.array([-r0, 1.0, W], dtype=complex); sl = B.normc(sl)
    sl = B.run_chunks_c(f, sl, +1, W, rtol, at, B.make_ev_c(-xw, 1))
    sol = solve_ivp(f, [sl[0].real, 0.0], sl, method="DOP853", rtol=rtol, atol=at, max_step=0.5); sl = B.normc(sol.y[:, -1].copy())
    sr = np.array([r0, 1.0, -W], dtype=complex); sr = B.normc(sr)
    sr = B.run_chunks_c(f, sr, -1, W, rtol, at, B.make_ev_c(xw, -1))
    sol = solve_ivp(f, [sr[0].real, 0.0], sr, method="DOP853", rtol=rtol, atol=at, max_step=0.5); sr = B.normc(sol.y[:, -1].copy())
    return (sl[1] * sr[2] - sl[2] * sr[1]) * np.exp(-1j * W.imag * 2 * r0)


def planted_ap_command(part=None):
    install_normc()
    ok_all = True
    run = lambda p: part is None or part == p   # noqa: E731
    print("# P-A1: F(W) = (W-0.3)(W-0.7)(W-1-0.4i)(W-1+0.4i)(W-3)(W-0.031) e^W on C1 = Re [0.03, 2], Im [-1.2, 1.2]; known: 5 zeros inside", flush=True)
    if run("A1"):
        r = ap_count(planted_function, rect(*REGIONS["C1"]))
        ok_all &= ap_criteria("P-A1", r, known=5)
    print("# P-A2: product of the Poeschl-Teller determinants for nu = 2.3+0.2i and its conjugate; zeros nu-n, conj(nu)-n, n = 0, 1, 2", flush=True)
    depth = 0.2 if mutating("pt_depth") else 1.0
    for res in (("R1",) if part == "A2" else ("R1", "R2")):
        if not run("A2"):
            break
        F = lambda W, res=res: pt_D(PT_NU, W, res, depth) * pt_D(np.conj(PT_NU), W, res, depth)   # noqa: E731
        for key, (a, b, c, d, known) in PT_REGIONS.items():
            r = ap_count(F, rect(a, b, c, d))
            ok_all &= ap_criteria(f"P-A2 {res} {key}", r, known=known)
    print("# D-S: D(conj W) = conj D(W) for S m = 0.2 (the real positive normalization keeps the symmetry)", flush=True)
    if not run("DS"):
        return ok_all
    bg = B.Bg("sv", 0.2, 0.0, "R1", False)
    worst = 0.0
    for W in (0.5 + 0.3j, 0.2 + 0.7j, 1.1 + 0.1j, 0.8 + 1.0j, 0.1 + 0.05j):
        d1 = B.mismatch_c(bg, W); d2 = B.mismatch_c(bg, np.conj(W))
        worst = max(worst, abs(d2 - np.conj(d1)) / abs(d1))
    ok_all &= say(worst <= 1e-6, "D-S", f"max |D(conj W) - conj D(W)| / |D| = {worst:.2e}, declared <= 1e-6")
    return ok_all


# ---------------------------------------------------------------------------------------------- members
def phase_S(bg, W):
    """length S such that D carries the fast phase exp(i Im W S): the start radii of the two solutions (left: -r0 or the horizon
    start at z0, right: r0). exp(-i Im W S) is entire, nowhere zero and of modulus 1: it changes no zero count and removes the winding
    of the phase along the contour that costs nodes"""
    p = bg.res
    r0 = max(p["rmax0"], p["rmaxW"] / W.real)
    return 2 * r0 if bg.kind == "twoend" else r0 - math.log(p["z0"]) / bg.A1


def member_D(mid, res):
    """the determinant as a function of complex W (real positive normalization), and the Bg"""
    spec = B.member_spec(mid)
    bg = B.Bg(spec["fam"], spec["m"], spec["q"], res, spec["at_throat"])
    rm = B.match_point(bg)
    if bg.kind == "twoend" or bg.xh < 0:
        return (lambda W: B.mismatch_c(bg, complex(W)) * np.exp(-1j * complex(W).imag * phase_S(bg, complex(W)))), bg
    if bg.xh == 0.0:
        raise ValueError(mid + ": horizon at the throat (rho_h = 0), not counted")

    def D(W):
        W = complex(W); p = bg.res
        s = np.array([math.log(p["z0"]), 1.0, W], dtype=complex); s = B.normc(s)

        def ev(x, ss):
            return bg.xh + math.exp(ss[0].real) - rm
        ev.terminal = True; ev.direction = 1
        s = B.run_chunks_c(B.rhs_zeta_c(bg, W), s, +1, W, p["rtol"], [1e-12, 1e-30, 1e-30], ev)
        Rv = B.right_solution_c(bg, W, rm)
        return (s[1] * Rv[2] - s[2] * Rv[1]) * np.exp(-1j * W.imag * phase_S(bg, W))
    return D, bg


def real_roots(D, lo, hi, n):
    """sign changes of Re D on a log grid of real W, refined by Brent; max |Im D / Re D| reported"""
    Ws = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    vals = [D(W) for W in Ws]
    re = np.array([v.real for v in vals])
    im = max(abs(v.imag) / max(abs(v.real), 1e-300) for v in vals)
    roots = [brentq(lambda W: D(W).real, Ws[i], Ws[i + 1], xtol=1e-13, rtol=1e-13) for i in range(n - 1) if np.sign(re[i]) != np.sign(re[i + 1])]
    return roots, im


def ap_command(mid, region, both, out):
    install_normc()
    reg = REGIONS[region]
    corners = rect(*reg)
    print(f"# {mid} {region}: Re W in [{reg[0]}, {reg[1]}], Im W in [{reg[2]}, {reg[3]}], mutations {sorted(MUT | B.MUT)}", flush=True)
    t0 = time.time()
    D1, bg1 = member_D(mid, "R1")
    if bg1.xh is not None and bg1.xh == 0.0:
        raise SystemExit("horizon at the throat")
    r1 = ap_count(D1, corners)
    print(f"  R1: {r1['nev']} evaluations, {time.time() - t0:.0f} s, min |D| = {r1['minabs']:.3e} ({r1['minabs_rel']:.1e} of the median) at W = {r1['W_at_min'][0]:.4f}{r1['W_at_min'][1]:+.4f}i", flush=True)
    ok = ap_criteria(f"{mid} {region} R1", r1)
    res = dict(id=mid, region=region, rect=list(reg), x_h=bg1.xh, kind=bg1.kind, R1={k: v for k, v in r1.items() if k != "ts1"}, mutate=sorted(MUT | B.MUT))
    if both:
        t1 = time.time()
        D2, _ = member_D(mid, "R2")
        r2 = ap_count(D2, corners, ts_init=r1["ts1"])
        print(f"  R2: {r2['nev']} evaluations, {time.time() - t1:.0f} s, min |D| = {r2['minabs']:.3e}", flush=True)
        ok &= ap_criteria(f"{mid} {region} R2", r2)
        ok &= say(r1["I2"] == r2["I2"], f"{mid} {region} (d) R1 against R2", f"{r1['I2']} against {r2['I2']}")
        res["R2"] = {k: v for k, v in r2.items() if k != "ts1"}
    key = (mid, region)
    if key in PRED:
        ok &= say(r1["I2"] == PRED[key], f"{mid} {region} count against #223's roots", f"{r1['I2']} against {PRED[key]} ({'; '.join(SEC223.get(mid, []))})")
    if region == "C1" and not B.MUT and not MUT:
        lo = max(reg[0], 0.03)
        roots, im = real_roots(D1, lo, reg[1], 120)
        res["real_roots"] = roots; res["real_imag_ratio"] = im
        n_c = r1["I2"] - len(roots)
        res["complex_zeros"] = n_c
        print(f"  real roots in [{lo}, {reg[1]}] (120-point scan, R1): {['%.8f' % w for w in roots]}; Im D / Re D <= {im:.1e}; so {n_c} zero(s) off the real axis"
              + (" (a conjugate pair per 2)" if n_c % 2 == 0 else " (ODD: not a set of pairs)"), flush=True)
    res["ok"] = bool(ok)
    res["seconds"] = time.time() - t0
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return ok


# ---------------------------------------------------------------------------------------------- spectral comparison
def spectral_count_command(mid, region, out):
    reg = REGIONS[region]
    spec = B.member_spec(mid)
    Wref = 0.01 if region == "C0" else 0.03
    res = dict(id=mid, region=region, W_ref=Wref)
    lam_min_223 = B.LAM_MIN
    B.LAM_MIN = -100.0        # bounce keeps only Re lambda > 1e-6, which drops growing modes with |arg W| > 45 degrees (Re lambda = Re W^2 - Im W^2 < 0); both counts are kept
    for which in ("S-A", "S-B"):
        t0 = time.time()
        form, ev, X, bg = B.spectral_member(spec, which, Wref)
        W = np.sqrt(ev.astype(complex)); W = np.where(W.real < 0, -W, W)
        inside = [w for w in W if reg[0] <= w.real <= reg[1] and reg[2] <= w.imag <= reg[3]]
        n223 = sum(1 for w in inside if (w * w).real > lam_min_223)
        res[which] = dict(count=len(inside), count_filter223=n223, W=[[w.real, w.imag] for w in inside], X=X, form=form, seconds=time.time() - t0)
        print(f"{mid} {region} {which} ({form}-form, X = {X:.0f}): {len(inside)} eigenvalue(s) in the rectangle ({n223} with Re lambda > {lam_min_223:g}, #223's filter): "
              + ", ".join(f"{w.real:.6f}{w.imag:+.6f}i" for w in inside) + f" ({time.time() - t0:.0f} s)", flush=True)
    res["stable"] = res["S-A"]["count"] == res["S-B"]["count"]
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return True


def ap_report_command(d):
    ok_all = True
    rows = {}
    for fn in sorted(glob.glob(d + "/ap_*.json")):
        o = json.load(open(fn))
        rows[(o["id"], o["region"])] = o
    sp = {}
    for fn in sorted(glob.glob(d + "/spec_*.json")):
        o = json.load(open(fn))
        sp[(o["id"], o["region"])] = o
    print("member, region | AP R1 (lev 1 / 2) | AP R2 | real roots; off-axis | spectral S-A / S-B | #223 | verdict")
    for key in sorted(rows, key=lambda k: (k[1], k[0][0], float(k[0].split("_")[1][1:]))):
        o = rows[key]; r1 = o["R1"]; r2 = o.get("R2")
        s = sp.get(key)
        if s is not None:
            # Y-form (throat in the static region): the Dirichlet box leaves a line of pseudo-continuum eigenvalues at Re W ~ 0.04 to 0.06 that is not
            # a mode; only eigenvalues with Re W >= 0.1 are counted, plus the AP's own real roots below 0.1 (rule fixed after the first spectral output)
            for wch in ("S-A", "S-B"):
                if s[wch]["form"] == "Y" and key[1] != "C0":
                    below = sum(1 for w in o.get("real_roots", []) if w < 0.1)
                    s[wch]["iso"] = sum(1 for w in s[wch]["W"] if w[0] >= 0.1) + below
                else:
                    s[wch]["iso"] = s[wch]["count"]
            s["stable"] = s["S-A"]["iso"] == s["S-B"]["iso"]
        sc = "-" if s is None else f"{s['S-A']['iso']} / {s['S-B']['iso']}" + ("" if s["stable"] else " (unstable)")
        real = "-" if "real_roots" not in o else f"{len(o['real_roots'])} ({', '.join('%.5f' % w for w in o['real_roots'])}); {o['complex_zeros']}"
        v = []
        c = r1["I2"]
        if r2 is not None and r2["I2"] != c:
            v.append("R1 != R2")
        if s is not None and s["stable"] and s["S-B"]["iso"] != c:
            v.append(f"AP {c} != spectral {s['S-B']['iso']}")
        if key in PRED and PRED[key] != c:
            v.append(f"AP {c} != #223 {PRED[key]}")
        if not o.get("ok", False):
            v.append("ap criteria failed")
        ok_all &= not v
        print(f"{key[0]} {key[1]} | {r1['I1']} / {r1['I2']} ({r1['N2']:.3f}) | {'-' if r2 is None else str(r2['I2']) + ' (%.3f)' % r2['N2']} | {real} | {sc} | "
              f"{'; '.join(SEC223.get(key[0], [])) or '-'} | {'ok' if not v else 'FAIL ' + '; '.join(v)}")
    return ok_all


# ---------------------------------------------------------------------------------------------- the merger
M_WIN = (0.40, 0.80)


def merger_command(out, quick=False):
    install_normc()
    ok_all = True
    res = {}
    Dm = {}

    def D_of(m, res_="R1"):
        key = (m, res_)
        if key not in Dm:
            bg = B.Bg("sv", m, 0.0, res_, False)
            Dm[key] = lambda W, bg=bg: B.mismatch_c(bg, complex(W)) * np.exp(-1j * complex(W).imag * phase_S(bg, complex(W)))
        return Dm[key]

    win = (0.20, 0.30) if mutating("merge_wrong") else M_WIN

    def real_count(m, n=240):
        D = D_of(m)
        Ws = np.linspace(win[0], win[1], n)
        s = np.sign([D(W).real for W in Ws])
        return int(np.sum(s[:-1] != s[1:]))
    t0 = time.time()
    if quick:                                  # controls only: the ends of the real-root count and the reproduction of #223's roots
        n_lo, n_hi = real_count(0.10), real_count(0.20)
        ok_all &= say(n_lo == 2 and n_hi == 0, "M1 ends (quick)", f"real-root count in the window: m = 0.10: {n_lo} (expect 2), m = 0.20: {n_hi} (expect 0)")
    grid = []
    # a grid first: the total count against the real-root count
    print("# m grid: real-root count (240 points of W in [0.4, 0.8], R1) and the AP count on Re [0.2, 1.0], |Im| <= 0.8", flush=True)
    for m in ([] if quick else [0.10 + 0.01 * i for i in range(11)]):
        nr = real_count(m)
        D = D_of(m)
        r = ap_count(D, rect(0.2, 1.0, -0.8, 0.8))
        grid.append(dict(m=m, real=nr, total=r["I2"], N=r["N2"], margin=r["margin2"], step=r["maxstep2"]))
        print(f"  m = {m:.2f}: real roots {nr}, AP total {r['I1']}/{r['I2']} (raw {r['N2']:.3f}), {time.time() - t0:.0f} s", flush=True)
    res["grid"] = grid
    if quick:
        return _merger_repro(ok_all, D_of, res, out)
    ok_all &= say(all(g["total"] == 2 and g["margin"] <= INT_MARGIN for g in grid), "M total count", "the AP count on [0.2, 1.0] x [-0.8, 0.8] is 2 at all 11 values of m, margins <= 0.05")
    seq = [g["real"] for g in grid]
    steps = sum(1 for a, b in zip(seq[:-1], seq[1:]) if a != b)
    ok_all &= say(seq[0] == 2 and seq[-1] == 0 and steps == 1 and all(a >= b for a, b in zip(seq[:-1], seq[1:])), "M real count monotone with one step", f"{seq}")
    # M1: bisection on the real-axis count
    lo, hi = 0.10, 0.20
    while hi - lo > 2e-4:
        mid = 0.5 * (lo + hi)
        if real_count(mid) == 2:
            lo = mid
        else:
            hi = mid
    m1 = 0.5 * (lo + hi)
    res["M1"] = dict(lo=lo, hi=hi, m=m1)
    ok_all &= say(hi - lo <= 2e-4 + 1e-12, "M1 bracket", f"real-root count 2 -> 0: [{lo:.6f}, {hi:.6f}], m* = {m1:.5f} ({time.time() - t0:.0f} s)")
    # M2: bisection on the count of zeros with Im W > 0.01
    def upper(m):
        r = ap_count(D_of(m), rect(0.2, 1.0, 0.01, 0.8))
        return r["I2"], r["margin2"]
    lo2, hi2 = 0.10, 0.20
    nlo, nhi = upper(lo2), upper(hi2)
    ok_all &= say(nlo[0] == 0 and nhi[0] == 1, "M2 ends", f"zeros with Im W > 0.01: m = 0.10: {nlo}, m = 0.20: {nhi}")
    while hi2 - lo2 > 2e-4:
        mid = 0.5 * (lo2 + hi2)
        n, mg = upper(mid)
        if mg > INT_MARGIN:
            ok_all &= say(False, "M2 margin", f"m = {mid:.6f}: raw winding not an integer")
        if n == 0:
            lo2 = mid
        else:
            hi2 = mid
    m2 = 0.5 * (lo2 + hi2)
    res["M2"] = dict(lo=lo2, hi=hi2, m=m2)
    ok_all &= say(hi2 - lo2 <= 2e-4 + 1e-12, "M2 bracket", f"zeros with Im W > 0.01, 0 -> 1: [{lo2:.6f}, {hi2:.6f}], m* = {m2:.5f} ({time.time() - t0:.0f} s)")
    # M3: the double root, g(m) = min over W of s D = 0
    Dref = lambda m: D_of(m, "R2")   # noqa: E731

    def g(m):
        D = Dref(m)
        sgn = np.sign(D(0.45).real)
        r = minimize_scalar(lambda W: sgn * D(W).real, bounds=(0.45, 0.75), method="bounded", options=dict(xatol=1e-9))
        return r.fun, r.x
    m3 = brentq(lambda m: g(m)[0], 0.10, 0.20, xtol=1e-9, rtol=1e-12)
    W3 = g(m3)[1]
    res["M3"] = dict(m=m3, W=W3)
    ok_all &= say(abs(m3 - m1) <= 1e-3 and abs(m2 - m1) <= 1e-3, "M merger located to 1e-3",
                  f"M1 {m1:.5f}, M2 {m2:.5f}, M3 (double root, R2) {m3:.7f} at W = {W3:.6f}; |M2 - M1| = {abs(m2 - m1):.1e}, |M3 - M1| = {abs(m3 - m1):.1e}, declared <= 1e-3")
    return _merger_repro(ok_all, D_of, res, out)


def _merger_repro(ok_all, D_of, res, out):
    # reproduction of #223's roots at the two ends
    r_lo, _ = real_roots(D_of(0.1, "R2"), 0.3, 0.9, 120)
    ref = [0.55641, 0.608131]
    ok_all &= say(len(r_lo) == 2 and all(abs(a / b - 1) <= 1e-5 for a, b in zip(r_lo, ref)), "M reproduction m = 0.1", f"R2 roots {['%.6f' % w for w in r_lo]} against #223's {ref} (declared 1e-5 relative)")
    Dp = D_of(0.2, "R2")
    pair = (0.506993, 0.36810)
    from scipy.optimize import root as sproot
    sol = sproot(lambda v: [Dp(complex(v[0], v[1])).real, Dp(complex(v[0], v[1])).imag], [0.507, 0.368], method="hybr", tol=1e-12)
    ok_all &= say(abs(sol.x[0] - pair[0]) <= 1e-4 * pair[0] and abs(sol.x[1] - pair[1]) <= 1e-4 * pair[1], "M reproduction m = 0.2",
                  f"pair {sol.x[0]:.6f} +- {sol.x[1]:.6f}i against #223's {pair[0]} +- {pair[1]}i (declared 1e-4 relative)")
    res["ok"] = bool(ok_all)
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return ok_all


def refine_command(mid, w0, out=None):
    """root of the compensated mismatch near w0 (2-D hybrid Powell) at R1 and R2, and its distance from the spectral value; reported"""
    install_normc()
    from scipy.optimize import root as sproot
    res = {}
    for r in ("R1", "R2"):
        D, bg = member_D(mid, r)
        sc = abs(D(w0 * 1.01))
        sol = sproot(lambda v: [D(complex(v[0], v[1])).real / sc, D(complex(v[0], v[1])).imag / sc], [w0.real, w0.imag], method="hybr", tol=1e-13)
        W = complex(sol.x[0], sol.x[1])
        res[r] = W
        print(f"  {mid} {r}: root W = {W.real:.9f} {W.imag:+.9f}i (start {w0.real:.5f}{w0.imag:+.5f}i), |D|/scale at the root {abs(D(W)) / sc:.1e}, lambda = W^2 = {(W * W).real:+.6f} {(W * W).imag:+.6f}i", flush=True)
    ok = abs(res["R1"] - res["R2"]) / abs(res["R2"]) <= 1e-6
    say(ok, f"{mid} refine R1 against R2", f"{abs(res['R1'] - res['R2']) / abs(res['R2']):.1e}, declared <= 1e-6")
    if out:
        json.dump({r: [w.real, w.imag] for r, w in res.items()}, open(out, "w"))
    return ok


def follow_command(m0=0.3, m1=0.45, dm=0.01, out=None):
    """follow the complex pair of S from m0 upward by a 2-D root of the compensated mismatch (R1, previous root as the start); reported, not gated"""
    install_normc()
    from scipy.optimize import root as sproot
    W = complex(0.398398, 0.38720)
    rows = []
    m = m0
    while m <= m1 + 1e-9:
        bg = B.Bg("sv", m, 0.0, "R1", False)
        D = lambda w, bg=bg: B.mismatch_c(bg, complex(w)) * np.exp(-1j * complex(w).imag * phase_S(bg, complex(w)))   # noqa: E731
        sc = abs(D(W * 1.01))
        sol = sproot(lambda v: [D(complex(v[0], v[1])).real / sc, D(complex(v[0], v[1])).imag / sc], [W.real, W.imag], method="hybr", tol=1e-12)
        Wn = complex(sol.x[0], sol.x[1])
        res = float(np.hypot(*[D(Wn).real / sc, D(Wn).imag / sc]))
        print(f"  m = {m:.3f}: W = {Wn.real:.6f} {Wn.imag:+.6f}i, residual {res:.1e}, success {bool(sol.success)}", flush=True)
        rows.append(dict(m=m, W=[Wn.real, Wn.imag], residual=res, success=bool(sol.success)))
        if not sol.success or res > 1e-6 or Wn.real < 0.003:
            print("  (stopped: the root is lost or leaves Re W > 0)", flush=True)
            break
        W = Wn
        m += dm
    if out:
        json.dump(rows, open(out, "w"), indent=1)
    return True


# ---------------------------------------------------------------------------------------------- Part B: mapped finite differences
FD = dict(h0=0.02, alpha=0.03, h0_pole=0.002, alpha_pole=0.01, alpha_weak=0.003, sigma=0.4, eta=0.5, K=30.0, Wfloor=1e-3, Wmax=0.1, ERANGE=(-0.0105, -1e-9))
SHIFTS = [-0.07, -0.03, -0.01, -3e-3, -1e-3, -3e-4]
REF_RATE = {"B3_q0.03": 0.0015382718, "B3_q0.06": 0.0062920317, "B3_q0.09": 0.0146503994, "B2_q0.1": 0.0037625403, "S_m0.6": 0.0023933649}
FD_COUNTED = ["B3_q0.03", "B3_q0.06", "B3_q0.09", "S_m0.6"]     # B2 q = 0.1 has its horizon at rho_h = 0: reported, not counted


class Prob:
    """-(a d/dzeta)^2 u + V u = E u on zeta in [zlo, zhi], Dirichlet; ev(zeta) -> (a, V), complex-capable; map zeta(tau) with
    zeta_tau = h0 (1 + cl e^(-alpha tau) + cr e^(alpha tau)); pole: the zeta of a 2/x^2 singularity the contour passes above"""

    def __init__(self, name, ev, zc, zlo, zhi, cl, cr, pole=None, h0=None, alpha=None):
        self.name, self.ev, self.zc, self.zlo, self.zhi, self.cl, self.cr, self.pole = name, ev, zc, zlo, zhi, cl, cr, pole
        self.h0 = h0 or FD["h0"]; self.alpha = alpha or FD["alpha"]
        self.tauR = brentq(lambda t: self.zmap(t)[0] - zhi, 0.0, 600.0 / self.alpha)
        self.tauL = brentq(lambda t: self.zmap(t)[0] - zlo, -600.0 / self.alpha, 0.0)
        self.n1 = int(math.ceil(self.tauR - self.tauL))

    def zmap(self, tau):
        al = self.alpha
        z = self.zc + self.h0 * (tau + self.cl * (1 - np.exp(-al * tau)) / al + self.cr * (np.exp(al * tau) - 1) / al)
        dz = self.h0 * (1 + self.cl * np.exp(-al * tau) + self.cr * np.exp(al * tau))
        return z, dz


def contour(prob, tau, eta):
    zr, dz = prob.zmap(tau)
    if eta != 0.0 and prob.pole is not None:
        s = FD["sigma"]
        g = np.exp(-((zr - prob.pole) / s)**2)
        gp = -2 * (zr - prob.pole) / s**2 * g
        return zr + 1j * eta * g, dz * (1 + 1j * eta * gp)
    return zr.astype(float), dz


def fd_modes(prob, n, eta):
    """eigenvalues E in FD['ERANGE'] of the n-interval grid; real symmetric (eta = 0 or no pole), complex symmetric otherwise"""
    from scipy.linalg import eigh_tridiagonal
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    tau = np.linspace(prob.tauL, prob.tauR, n + 1); dt = (prob.tauR - prob.tauL) / n
    th = 0.5 * (tau[:-1] + tau[1:])
    zn, ztn = contour(prob, tau, eta)
    zh, zth = contour(prob, th, eta)
    an, Vn = prob.ev(zn)
    ah, _ = prob.ev(zh)
    w = ztn / an
    P = ah / zth
    if mutating("fd_vhat"):
        Vn = Vn * 1.05
    wall = None
    if mutating("fd_wall") and prob.pole is not None:
        wall = int(np.argmin(np.abs(zn.real - prob.pole)))
    j = np.arange(1, n)
    d = (P[j] + P[j - 1]) / (dt * dt * w[j]) + Vn[j]
    if wall is not None:
        d[wall - 1] = 1e14
    cplx = np.iscomplexobj(d)
    lo, hi = FD["ERANGE"]
    if not cplx:
        e = -P[1:n - 1] / (dt * dt * np.sqrt(w[1:n - 1] * w[2:n]))
        E = eigh_tridiagonal(d, e, select="v", select_range=(lo, hi), eigvals_only=True)
        return np.sort(E), 0.0
    up = -P[1:n - 1] / (dt * dt * w[1:n - 1])
    lw = -P[1:n - 1] / (dt * dt * w[2:n])
    C = sp.diags([lw, d, up], [-1, 0, 1], format="csc", dtype=complex)
    found = []
    for sig in SHIFTS:
        try:
            vals = spl.eigs(C, k=12, ncv=48, sigma=sig, which="LM", tol=1e-11, maxiter=3000, v0=np.ones(n - 1, dtype=complex), return_eigenvectors=False)
        except spl.ArpackNoConvergence as ex:
            vals = ex.eigenvalues                                           # the converged ones; the others are ignored
        found += list(vals)
    found = np.array(found)
    good = found[(found.real > lo) & (found.real < hi)]
    if len(good):                                                           # Rayleigh quotient iteration on the complex symmetric pencil
        import scipy.sparse.linalg as spl2
        Kd = sp.diags([-P[1:n - 1] / dt**2, (P[j] + P[j - 1]) / dt**2 + w[j] * Vn[j] + (1e14 * w[j] if wall is not None and False else 0), -P[1:n - 1] / dt**2], [-1, 0, 1], format="csc", dtype=complex)
        if wall is not None:
            Kd = Kd + sp.diags([np.where(np.arange(n - 1) == wall - 1, 1e14 * w[j], 0)], [0], format="csc", dtype=complex)
        Md = sp.diags([w[j]], [0], format="csc", dtype=complex)
        ref = []
        for mu in good:
            x = np.ones(n - 1, dtype=complex)
            for _ in range(6):
                try:
                    x = spl2.spsolve((Kd - mu * Md).tocsc(), Md @ x)
                except Exception:
                    break
                x = x / np.max(np.abs(x))
                mu_new = (x @ (Kd @ x)) / (x @ (Md @ x))
                done = abs(mu_new - mu) <= 1e-15 * abs(mu)
                mu = mu_new
                if done:
                    break
            ref.append(mu)
        good = np.array(ref)
    good = np.array(sorted(good, key=lambda z: z.real))
    uniq = []
    for z in good:
        if not uniq or abs(z - uniq[-1]) > 1e-5 * abs(z):
            uniq.append(z)
    uniq = np.array(uniq)
    imag = float(np.max(np.abs(uniq.imag) / np.abs(uniq.real))) if len(uniq) else 0.0
    return np.sort(uniq.real), imag


def richardson(E1, E2):
    return (4 * E2 - E1) / 3


def fd_levels(prob, eta, mult=(1, 2, 4)):
    out = []
    for mlt in mult:
        n = prob.n1 * mlt
        t0 = time.time()
        E, im = fd_modes(prob, n, eta)
        out.append(dict(n=n, E=[float(x) for x in E], imag=im, seconds=time.time() - t0))
    return out


def pair_values(levels, i):
    """Richardson W of the i-th mode from levels[i] and levels[i+1] (same mode index); the unextrapolated W of each"""
    Ea = np.array(levels[i]["E"]); Eb = np.array(levels[i + 1]["E"])
    if len(Ea) != len(Eb):
        return None
    return np.sqrt(-richardson(Ea, Eb)), np.sqrt(-Ea), np.sqrt(-Eb)


def sinh_pole_ev(k):
    def ev(zeta):
        z = np.asarray(zeta)
        with np.errstate(all="ignore"):
            V = 2 * k * k / np.sinh(k * z)**2
        V = np.where(np.isfinite(V), V, 1e300)
        return np.ones(z.shape, dtype=z.dtype), V
    return ev


def pt_ev(nu):
    def ev(zeta):
        z = np.asarray(zeta)
        return np.ones(z.shape, dtype=z.dtype), -nu * (nu + 1) / np.cosh(np.clip(z, -300, 300))**2
    return ev


def box_K():
    return 0.5 if mutating("fd_box") else (0.2 if mutating("fd_box2") else FD["K"])


def planted_fd_command(second=False):
    ok_all = True
    X = box_K() / FD["Wfloor"]
    hp, ap_ = FD["h0_pole"], FD["alpha_pole"]
    # name, potential, exact W, eta, pole, h0, alpha, declared relative tolerance on W at (n2, n3)
    cases = [("P-B1", pt_ev(3e-3), 3e-3, 0.0, None, FD["h0"], FD["alpha"], 1e-5), ("P-B2", pt_ev(3e-3), 3e-3, FD["eta"], 0.0, hp, ap_, 1e-6),
             ("P-B3", sinh_pole_ev(0.03), 0.03, FD["eta"], 0.0, hp, FD["alpha_weak"], 1e-4)]
    if second:                       # P-B3 (declared) failed in the first run; P-B4 is added after that run, a pole case with a shorter tail
        cases = cases[:2] + [("P-B4", sinh_pole_ev(0.08), 0.08, FD["eta"], 0.0, hp, ap_, 1e-4)]
    if mutating("fd_nodeform"):
        cases = [(a, b, c, 0.0, p, q, r, s_) for a, b, c, d, p, q, r, s_ in cases]
    for name, ev, W0, eta, pole, h0c, alc, tol in cases:
        prob = Prob(name, ev, 0.0, -X, X, 1, 1, pole=pole, h0=h0c, alpha=alc)
        lev = fd_levels(prob, eta)
        modes = [len(l["E"]) for l in lev]
        if len(set(modes)) != 1 or modes[0] != 1:
            ok_all &= say(False, name + " mode count", f"eigenvalues per grid {modes}, expected exactly 1 each; E = {[l['E'] for l in lev]} (mode lost or extra)")
            continue
        W = [math.sqrt(-l["E"][0]) for l in lev]
        e = [abs(w / W0 - 1) for w in W]
        R12 = float(pair_values(lev, 0)[0][0]); R23 = float(pair_values(lev, 1)[0][0])
        order = math.log2(abs(lev[0]["E"][0] + W0**2) / abs(lev[1]["E"][0] + W0**2))
        ok_all &= say(abs(R23 / W0 - 1) <= tol and abs(R12 / W0 - 1) <= 1e3 * tol, name + " Richardson",
                      f"exact W = {W0:g}; unextrapolated n = {[l['n'] for l in lev]}: {['%.8g' % w for w in W]} (rel. errors {['%.1e' % x for x in e]}); Richardson (n1,n2) {R12:.8g} ({abs(R12 / W0 - 1):.1e}), "
                      f"(n2,n3) {R23:.9g} ({abs(R23 / W0 - 1):.1e}); declared (n2,n3) <= {tol:g}, (n1,n2) <= {1e3 * tol:g}; imag E/E <= {max(l['imag'] for l in lev):.1e}")
        ok_all &= say(abs(R12 / W0 - 1) < e[1] and 1.7 <= order <= 2.3, name + " order",
                      f"extrapolated (n1,n2) error {abs(R12 / W0 - 1):.1e} below the unextrapolated n2 error {e[1]:.1e}; observed order of the unextrapolated energy errors n1 -> n2: {order:.2f}, declared in [1.7, 2.3]")
    return ok_all


def planted_ellis_command():
    """P-B5: the Ellis wormhole (S at m = 0: A = 1, Vhat = 2/x^2 + 1/R^4 - 2/R^2, R^2 = x^2 + 1) through the complex-contour code: its pole at the
    throat and a short-range tail, W^2 = 1.397052434332 (stability_output.txt, as #223's P1). Strongly bound, not weak."""
    ok_all = True
    W0 = math.sqrt(float(B.planted_value()))
    old = (FD["ERANGE"], list(SHIFTS))
    FD["ERANGE"] = (-3.0, -1e-3)
    SHIFTS[:] = [-1.4, -0.7, -2.0]

    def ev(zeta):
        x = np.asarray(zeta)
        R2 = x * x + 1
        with np.errstate(all="ignore"):
            V = 2 / (x * x) + 1 / R2**2 - 2 / R2
        return np.ones(x.shape, dtype=x.dtype), np.where(np.isfinite(V), V, 1e300)
    try:
        X = 40.0
        eta = 0.0 if mutating("fd_nodeform") else FD["eta"]
        prob = Prob("P-B5", ev, 0.0, -X, X, 1, 1, pole=0.0, h0=FD["h0_pole"], alpha=FD["alpha_pole"])
        lev = fd_levels(prob, eta)
        modes = [len(l["E"]) for l in lev]
        if len(set(modes)) != 1 or modes[0] != 1:
            return say(False, "P-B5 mode count", f"eigenvalues per grid {modes}: {[l['E'] for l in lev]}")
        E = [l["E"][0] for l in lev]
        R12 = math.sqrt(-richardson(E[0], E[1])); R23 = math.sqrt(-richardson(E[1], E[2]))
        ok_all &= say(abs(R23 / W0 - 1) <= 1e-6 and abs(R12 / W0 - 1) <= 1e-4, "P-B5 Ellis Richardson",
                      f"exact W = {W0:.10f}; unextrapolated {['%.8f' % math.sqrt(-e) for e in E]}; Richardson (n1,n2) {R12:.10f} ({abs(R12 / W0 - 1):.1e}), (n2,n3) {R23:.10f} ({abs(R23 / W0 - 1):.1e}); declared (n2,n3) <= 1e-6, (n1,n2) <= 1e-4")
    finally:
        FD["ERANGE"], SHIFTS[:] = old[0], old[1]
    return ok_all


def member_prob(mid, K=None):
    spec = B.member_spec(mid)
    stage = "low" if spec["fam"] == "bbs" else "main"
    bg = B.Bg(spec["fam"], spec["m"], spec["q"], "R2", spec["at_throat"], stage)
    K = K or box_K()
    X = K / FD["Wfloor"]

    def apply(f, x):
        if np.iscomplexobj(x) or not bg.series:
            return f(x)
        out = np.empty(x.shape); hi = x >= B.SER_X
        if hi.any():
            out[hi] = f(x[hi])
        if (~hi).any():
            out[~hi] = f(x[~hi])
        return out

    def a_of(z):
        if bg.fam == "sv":
            R = np.sqrt((bg.xh + z)**2 + 1)
            return (2 * bg.xh + z) / (R * (R + 2 * bg.m))
        out = np.empty(z.shape, dtype=z.dtype)
        small = np.abs(z) < 0.05
        if small.any():
            out[small] = np.polynomial.polynomial.polyval(z[small], bg.taylor[1:])
        if (~small).any():
            out[~small] = apply(bg.A, bg.xh + z[~small]) / z[~small]
        return out

    def ev(zeta):
        zeta = np.asarray(zeta)
        cplx = np.iscomplexobj(zeta)
        a = np.full(zeta.shape, bg.A1, dtype=complex if cplx else float)
        V = np.zeros(zeta.shape, dtype=complex if cplx else float)
        m = zeta.real > -40.0
        z = np.exp(zeta[m]); x = bg.xh + z
        am = a_of(z)
        A = z * am
        Ap = apply(bg.Ap, x)
        R2 = x * x + 1
        Ar = A / x
        a[m] = am
        V[m] = 2 * Ar**2 - (1 + 1 / R2) * Ar * Ap + A * A / R2**2 - 2 * A / R2 - bg.ned * A * bg.RL(x)
        return a, V
    throat = bg.xh < 0
    zpole = math.log(-bg.xh) if throat else None
    zc = zpole if throat else 0.0
    zhi = math.log(X - bg.xh)
    zlo = -10.0 - bg.A1 * X
    h0, al = (FD['h0_pole'], FD['alpha_pole']) if throat else (FD['h0'], FD['alpha'])
    return Prob(mid, ev, zc, zlo, zhi, 1, 0, pole=zpole, h0=h0, alpha=al), bg


def vhat_check_command():
    """the V-hat of the finite-difference code (A = z a, no cancellation) against Bg.Vhat at 200 radii x - x_h in [1e-2, 50] per member"""
    ok_all = True
    for mid in ["B3_q0.03", "B3_q0.06", "B3_q0.09", "S_m0.6", "B2_q0.1"]:
        prob, bg = member_prob(mid)
        z = np.exp(np.linspace(math.log(1e-2), math.log(50.0), 200))
        zeta = np.log(z)
        _, V = prob.ev(zeta)
        x = bg.xh + z
        keep = np.abs(x) > 1e-3
        Vref = np.array([float(bg.Vhat(xx)) for xx in x[keep]])
        d = float(np.max(np.abs(V[keep] - Vref)))
        ok_all &= say(d <= 1e-10, f"V-hat check {mid}", f"max |V_fd - Bg.Vhat| = {d:.2e} over {int(keep.sum())} radii, declared <= 1e-10")
    return ok_all


def fd_member_command(mid, out):
    ok_all = True
    prob, bg = member_prob(mid)
    spec = B.member_spec(mid)
    counted = mid in FD_COUNTED
    ref = REF_RATE[mid]
    eta = 0.0 if (mutating("fd_nodeform") or prob.pole is None) else FD["eta"]
    print(f"# {mid}: x_h = {bg.xh:.6g}, A1 = {bg.A1:.6g}, {'throat in the static region, complex path eta = %g' % eta if prob.pole is not None else 'self-adjoint'}; "
          f"n1 = {prob.n1}, box K = {box_K():g} (X = {box_K() / FD['Wfloor']:g}); {'COUNTED' if counted else 'horizon at rho_h = 0: reported, not counted'}", flush=True)
    t0 = time.time()
    lev = fd_levels(prob, eta)
    res = dict(id=mid, x_h=bg.xh, counted=counted, n=[l["n"] for l in lev], E=[l["E"] for l in lev], imag=[l["imag"] for l in lev], ref=ref, mutate=sorted(MUT | B.MUT))
    modes = [[math.sqrt(-e) for e in l["E"]] for l in lev]
    print("  all FD modes W in [3e-4, 0.1] at n =", [l["n"] for l in lev], ":", [["%.8g" % w for w in ws] for ws in modes], f"({time.time() - t0:.0f} s)", flush=True)
    sel = [[w for w in ws if FD["Wmax"] >= w >= 3e-4] for ws in modes]
    ok_all &= say(all(len(s) == 1 for s in sel), mid + " B4 one mode in [3e-4, 0.1]", f"counts {[len(s) for s in sel]}")
    if all(len(s) == 1 for s in sel):
        Wn = [s[0] for s in sel]
        Rp = []
        for i in range(2):
            Ea = [e for e in lev[i]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]][0]; Eb = [e for e in lev[i + 1]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]][0]
            Rp.append(math.sqrt(-richardson(Ea, Eb)))
        rel = [abs(r / ref - 1) for r in Rp]
        un = [abs(w / ref - 1) for w in Wn]
        use = Wn[0] if mutating("fd_norich") else None
        if use is not None:
            rel = [abs(use / ref - 1)] * 2
        ok_all &= say(all(r <= 1e-3 for r in rel), mid + " B1 against the shooting",
                      f"reference {ref:.10g}; unextrapolated {['%.8g' % w for w in Wn]} ({['%+.1e' % (w / ref - 1) for w in Wn]}); Richardson (n1,n2) {Rp[0]:.8g} ({Rp[0] / ref - 1:+.2e}, abs {Rp[0] - ref:+.2e}), "
                      f"(n2,n3) {Rp[1]:.8g} ({Rp[1] / ref - 1:+.2e}, abs {Rp[1] - ref:+.2e}); declared |rel| <= 1e-3" + (" [MUTATED: unextrapolated n1 value]" if use is not None else ""))
        ok_all &= say(abs(Rp[0] / Rp[1] - 1) <= 3e-4, mid + " B2 pairs agree", f"{abs(Rp[0] / Rp[1] - 1):.2e}, declared <= 3e-4")
        res.update(W_unextrap=Wn, W_rich=Rp, rel_rich=[r / ref - 1 for r in Rp])
    # B3: box K = 40
    if not (mutating("fd_box") or mutating("fd_box2")):
        prob2, _ = member_prob(mid, K=FD["K"] + 10.0)
        l2 = fd_levels(prob2, eta, mult=(2, 4))
        E2 = [e for e in l2[1]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]
        E1a = [e for e in lev[1]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]; E1b = [e for e in lev[2]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]
        E2a = [e for e in l2[0]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]
        if len(E2) == 1 and len(E1b) == 1 and len(E2a) == 1:
            Rb = math.sqrt(-richardson(E2a[0], E2[0])); Ra = math.sqrt(-richardson(E1a[0], E1b[0]))
            ok_all &= say(abs(Rb / Ra - 1) <= 1e-4, mid + " B3 box K = 30 against 40", f"{Ra:.9g} against {Rb:.9g}: {abs(Rb / Ra - 1):.2e}, declared <= 1e-4")
            res["box40"] = Rb
        else:
            ok_all &= say(False, mid + " B3 box", f"mode count at K = 40: {len(E2)}")
    if prob.pole is not None and not mutating("fd_nodeform"):
        for eta2 in (0.3, -0.5):
            l3 = fd_levels(prob, eta2, mult=(2, 4))
            E3 = [e for e in l3[1]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]; E3a = [e for e in l3[0]["E"] if 3e-4 <= math.sqrt(-e) <= FD["Wmax"]]
            if len(E3) == 1 and len(E3a) == 1 and "W_rich" in res:
                Rc = math.sqrt(-richardson(E3a[0], E3[0]))
                d = abs(Rc / res["W_rich"][1] - 1)
                if eta2 > 0:
                    ok_all &= say(d <= 1e-4, mid + f" B6 contour eta = {eta2:g} against {eta:g}", f"{d:.2e}, declared <= 1e-4")
                else:
                    print(f"  (reported, not gated) contour below the pole eta = {eta2:g}: W = {Rc:.9g}, difference {d:.2e} from the upper contour", flush=True)
                res[f"eta{eta2:g}"] = Rc
            else:
                print(f"  contour eta = {eta2:g}: modes found {len(E3)}", flush=True)
    # B5: re-shoot with bounce.mismatch (R2)
    if not MUT and not B.MUT and "W_rich" in res:
        bgs = B.Bg(spec["fam"], spec["m"], spec["q"], "R2", spec["at_throat"])
        W0 = res["W_rich"][1]
        t1 = time.time()
        Wsh = brentq(lambda W: B.mismatch(bgs, W), 0.98 * W0, 1.02 * W0, xtol=1e-14, rtol=1e-12)
        ok_all &= say(abs(Wsh / ref - 1) <= 1e-8, mid + " B5 re-shot (R2)", f"{Wsh:.10g} against the table {ref:.10g}: {abs(Wsh / ref - 1):.1e}, declared <= 1e-8 ({time.time() - t1:.0f} s)")
        res["W_shot"] = Wsh
    res["ok"] = bool(ok_all)
    res["seconds"] = time.time() - t0
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return ok_all


def fd_report_command(d):
    ok_all = True
    print("member | reference (shooting R2) | FD unextrapolated n1 / n2 / n3 | Richardson (n1,n2) | (n2,n3) | rel. diff (n2,n3) | counted")
    for mid in ["B3_q0.03", "B3_q0.06", "B3_q0.09", "S_m0.6", "B2_q0.1"]:
        fn = f"{d}/fd_{mid}.json"
        if not os.path.exists(fn):
            print(mid, "missing"); ok_all = False; continue
        o = json.load(open(fn))
        print(f"{mid} | {o['ref']:.10g} | {' / '.join('%.8g' % w for w in o.get('W_unextrap', []) )} | {o['W_rich'][0]:.8g} | {o['W_rich'][1]:.8g} | {o['rel_rich'][1]:+.2e} | {o['counted']} | ok={o['ok']}")
        if o["counted"]:
            ok_all &= o["ok"]
    return ok_all


def main():
    argv = []
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            for nme in a.split("=", 1)[1].split(","):
                (MUT if nme in OWN_MUT else B.MUT).add(nme)
        else:
            argv.append(a)
    opts = {a.split("=")[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    pos = [a for a in argv if not a.startswith("--")]
    if not pos:
        raise SystemExit(__doc__)
    cmd = pos[0]
    if cmd == "planted_ap":
        sys.exit(0 if planted_ap_command(opts.get("--part")) else 1)
    if cmd == "ap":
        reg = opts.get("--region", "C1")
        sys.exit(0 if ap_command(pos[1], reg, opts.get("--res", "R1") == "both", opts.get("--out")) else 1)
    if cmd == "spectral_count":
        sys.exit(0 if spectral_count_command(pos[1], opts.get("--region", "C1"), opts.get("--out")) else 1)
    if cmd == "ap_report":
        sys.exit(0 if ap_report_command(pos[1]) else 1)
    if cmd == "merger":
        sys.exit(0 if merger_command(opts.get("--out"), "--quick" in argv) else 1)
    if cmd == "refine":
        sys.exit(0 if refine_command(pos[1], complex(float(pos[2]), float(pos[3])), opts.get("--out")) else 1)
    if cmd == "planted_ellis":
        sys.exit(0 if planted_ellis_command() else 1)
    if cmd == "follow":
        sys.exit(0 if follow_command(out=opts.get("--out")) else 1)
    if cmd == "planted_fd":
        sys.exit(0 if planted_fd_command() else 1)
    if cmd == "planted_fd2":
        sys.exit(0 if planted_fd_command(second=True) else 1)
    if cmd == "vhat_check":
        sys.exit(0 if vhat_check_command() else 1)
    if cmd == "fd":
        sys.exit(0 if fd_member_command(pos[1], opts.get("--out")) else 1)
    if cmd == "fd_report":
        sys.exit(0 if fd_report_command(pos[1]) else 1)
    raise SystemExit(__doc__)


OWN_MUT = {"ap_conj", "ap_open", "ap_coarse", "pt_depth", "norm_analytic", "merge_wrong", "fd_box", "fd_box2", "fd_wall", "fd_nodeform", "fd_vhat", "fd_norich"}

if __name__ == "__main__":
    main()
