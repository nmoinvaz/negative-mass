#!/usr/bin/env python3
"""eta_R for #372's three pairs off #180's grid (issue #434; continues conical_params.md, #180).

#180 proves (Theorem D) that the pair (F_inf = f > 0, C) is realized as a germ at infinity for every integer eta_0 >= eta_R(f, C),
the first integer at which five exact-rational conditions hold (`conical_params.certificate`); F_inf < 0 is (-F_inf, -C) (Theorem C).
#372 names four pairs, (1, 0), (-1, 2), (1/3, -1), (2, 1/2); only (1, 0) is on #180's grid. This script computes eta_R for the other
three by #180's code, imported read-only, and tests it. Planted and anchor checks run first, through the same functions.
  A1 anchor_table    the driver on all 252 printed values of the table of conical_params.md section 6 (parsed from the text)
  A2 planted_pairs   the planted model (closed form) through the same certificate, at f = 1, 1/3, 2: inside certified, outside refused,
                     the exact preimage recovered by Newton on the planted integrator
  R1 pair_eta_R      eta_R of (1, 0), (1, -2) = (-1, 2), (1/3, -1), (2, 1/2) = the box floor ceil(sqrt(1000 (1 + f^2))), below 1000
  R2 pair_scan       every integer 3 <= n < 3 eta_R: the first certified integer is eta_R, and every n in [eta_R, 3 eta_R) is certified
  R3 cert_agree      an independent re-typing of the five conditions (mp.iv logs, own exp bound) against `certificate`: the six truth values at
                     every n and 300 random triples, R, up, dn to 1e-20 at n >= 20
  R4 pair_closed     the closed form eta_* of Proposition 7 certifies at eta_*, 2 eta_*, 10 eta_*, and eta_R <= eta_*
  R5 pair_remainder  |I| <= R on the c-faces (G_0 in {G_a, G_b}, zeta_0 = +-1/4) at eta_R and 2 eta_R, true I from the integrator
  R6 pair_realize    Newton on the integrator at eta_R and at #372's start eta = 1000: the preimage of (f, c*) is in the box, a second start
                     gives the same, 12 face signs
  R7 pair_direct     N = 0 integrated directly (RK4, printed a-form) from the preimage at eta_R to eta = 200 against the order-9 series of the
                     realized pair (1e-13) and of the stated pair (1e-10); (-1, 2) with the start negated
  R8 mirror_series   the series of (-f, -C) is the negative of the series of (f, C), exactly (Theorem C at the series level)
  R9 deps            conical_params.py --no-controls as a subprocess: 17 of 17
Usage: conical_params_pairs.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--logdir=DIR] [--jsonl=FILE].
Exit 1 if a check fails or a control does not fire on its target only."""
import importlib.util
import json
import math
import os
import random
import re
import subprocess
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))

# name: (checks that must fail, what the mutation does). Targets are the checks that failed in the development run of the mutation
# (raw I434-rpi5, dev/). A name in CP_MUTS is conical_params.py's own mutation, applied to the imported module.
CP_MUTS = ("faces-swap", "Gb-low", "c-nozeta", "R-drop3", "int-zeta", "phi-noz", "phi1-6", "plant-const", "plant-E1", "KE-half", "a-form-typo")
ALL9 = ["anchor_table", "planted_pairs", "pair_eta_R", "pair_scan", "cert_agree", "pair_closed", "pair_remainder", "pair_realize", "pair_direct"]
MUTATIONS = {
    "faces-swap": (ALL9, "conical_params: the two c-face inequalities exchanged"),
    "Gb-low": (ALL9, "conical_params: G_b = F_inf (1 - 2 sigma_0) in place of (1 - 3 sigma_0/2)"),
    "c-nozeta": (ALL9, "conical_params: the face values without the eta_0^2/4 term"),
    "driver-nomirror": (["pair_eta_R", "pair_scan", "pair_closed", "pair_remainder", "pair_realize", "pair_direct"], "F_inf < 0 handed to eta_R without (-F, -C)"),
    "R-drop3": (["anchor_table", "cert_agree", "pair_remainder"], "conical_params: R without the zeta z/2 term"),
    "KE-half": (["cert_agree"], "conical_params: K_E = 1/2 in place of 1"),
    "int-zeta": (["pair_remainder", "pair_direct"], "conical_params: the integrator's f with an extra zeta/10"),
    "phi-noz": (["planted_pairs", "pair_remainder", "pair_realize", "pair_direct"], "conical_params: the integrator starts at z_0 = 0 whatever zeta_0"),
    "phi1-6": (["planted_pairs", "pair_remainder", "pair_direct"], "conical_params: phi_1 = -4 (g + 6) in the extraction of c"),
    "plant-const": (["planted_pairs"], "conical_params: the planted certificate with G_inf in [G_0 e^{sigma_0}, G_0 e^{sigma_0}]"),
    "plant-E1": (["planted_pairs"], "conical_params: the planted closed form with E1(2 sigma_0) in place of E1(4 sigma_0)"),
    "a-form-typo": (["pair_direct"], "conical_params: a_2 of the a-form with an extra F F' eta"),
    "link-15": (["pair_direct"], "C = F (F^2 + 14 - c)/4 in the link of the preimage to the pair"),
    "link-C-sign": (["pair_direct"], "the series of (F_inf, -C) compared with the direct run"),
    "c2-box-1100": (["cert_agree"], "the retyped box condition with 1/1100 in place of 1/1000"),
    "eta-star-half": (["pair_closed"], "Proposition 7's eta_* halved"),
    "box-shift": (["pair_realize"], "the box of the realization shifted by 1/(1 + 2 sigma_0)"),
    "mirror-C": (["mirror_series"], "the series of (-f, +C) compared with the negative of (f, C)"),
    "scan-hole": (["pair_scan"], "the certificate refused at the integers m = 5 mod 17 above 45"),
    "deps-mut": (["deps"], "conical_params.py run with --mutate=faces-swap on its three exact checks"),
}

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

# conical_params.py reads its mutation from sys.argv at import; hand it ours when it is one of its own
_argv, sys.argv = sys.argv, [sys.argv[0]] + ([f"--mutate={MUT}"] if MUT in CP_MUTS else [])
_spec = importlib.util.spec_from_file_location("conical_params", os.path.join(HERE, "conical_params.py"))
cp = importlib.util.module_from_spec(_spec)
sys.modules["conical_params"] = cp
_spec.loader.exec_module(cp)
sys.argv = _argv
ca = cp.ca


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def jsonl(rec):
    if "jsonl" in OPTS:
        with open(OPTS["jsonl"], "a") as fh:
            fh.write(json.dumps(rec) + "\n")


# the four pairs of #372, and the pair actually computed for each (F_inf < 0 is (-F_inf, -C), Theorem C)
START_ETA = 1000                                            # #372's start eta
PAIRS = [("(1, 0)", Fr(1), Fr(0)), ("(-1, 2)", Fr(-1), Fr(2)), ("(1/3, -1)", Fr(1, 3), Fr(-1)), ("(2, 1/2)", Fr(2), Fr(1, 2))]


def positive(f, C):
    """(f, C) with f > 0 (Theorem C)."""
    return (f, C) if f > 0 else (-f, -C)


def pair_eta_R(f, C):
    """the driver of this script: eta_R of the pair (f != 0, C) by #180's `eta_R` on the positive representative."""
    f, C = (Fr(f), Fr(C)) if MUT == "driver-nomirror" else positive(Fr(f), Fr(C))
    return cp.eta_R(f, C)


def box_floor(f):
    """condition 1 of Theorem D with G_b <= f: the least integer n with n^2 >= 1000 (1 + f^2), in exact integers."""
    f = Fr(f)
    N = -((-1000 * (f.numerator ** 2 + f.denominator ** 2)) // f.denominator ** 2)     # ceil(1000 (1 + f^2))
    return math.isqrt(N - 1) + 1


# ---------------------------------------------------------------------------------------------------------------
# A1: the printed table of conical_params.md section 6 (parsed, not typed)
# ---------------------------------------------------------------------------------------------------------------
def parse_table():
    txt = open(os.path.join(HERE, "conical_params.md"), encoding="utf-8").read()
    block = txt.split("F_inf < 0 is (-F_inf, -C)):\n", 1)[1].split("```", 1)[0]
    lines = [ln for ln in block.splitlines() if ln.strip()]
    cols = [int(c.split("=")[1]) for c in lines[0].split()[1:]]
    rows = {}
    for ln in lines[1:]:
        tok = ln.split()
        rows[Fr(tok[0])] = [int(t) for t in tok[1:]]
    return cols, rows


def c_anchor_table():
    cols, rows = parse_table()
    bad, n, t0 = [], 0, time.time()
    for f, vals in rows.items():
        for C, v in zip(cols, vals):
            n += 1
            got = pair_eta_R(f, Fr(C))
            if got != v:
                bad.append((float(f), C, got, v))
    check("anchor_table", not bad and n == 252,
          f"pair_eta_R on {n} values of the table printed in conical_params.md section 6 ({len(rows)} F_inf x {len(cols)} C): "
          f"{n - len(bad)} equal, mismatches {bad[:4]} ({time.time() - t0:.0f} s)")


# ---------------------------------------------------------------------------------------------------------------
# A2: the planted model at the f values of the pairs
# ---------------------------------------------------------------------------------------------------------------
def c_planted_pairs():
    rows, sound, refused, newton = [], True, True, True
    cases = []
    for f in (Fr(1), Fr(1, 3), Fr(2)):
        for z0 in (0.2, -0.2, 0.3, -0.3):
            cases.append((f, 100, z0))
    for f, e0, z0 in cases:
        s0 = 1.0 / e0 ** 2
        G0 = float(f) * math.exp(-2 * s0)
        Gi, cs = cp.planted_closed(G0, z0, float(e0))
        Cv = Fr(Gi) * (Fr(Gi) ** 2 + 15 - Fr(cs)) / 4
        cert = cp.certificate(Fr(Gi), Cv, e0, cp.PLANT)
        inside = abs(z0) <= 0.25
        found = None
        if cert["ok"]:
            v, it, _, _ = cp.newton_solve(Gi, float(cert["cstar"]), e0, [Gi * (1 + 1e-3 * s0 * e0), 0.5 * z0], model="plant")
            found = bool(it < 25 and float(cert["Ga"]) <= v[0] <= float(cert["Gb"]) and abs(v[1] - z0) <= 1e-8 and abs(v[0] - G0) <= 1e-8)
            newton &= found
        if inside:
            sound &= cert["ok"]
        else:
            refused &= not cert["ok"]
        rows.append((float(f), z0, cert["ok"], found))
    check("planted_pairs", sound and refused and newton,
          "planted model (G_inf = G_0 e^{2 s0}, closed-form c), the certificate function of the pairs, at f = 1, 1/3, 2, eta_0 = 100, zeta_0 = +-0.2 (inside) and +-0.3 (outside): "
          f"inside certified {sound}, outside refused {refused}, planted integrator recovers (G_0, zeta_0) to 1e-8 {newton}; (f, zeta_0, certified, found) {rows}")


# ---------------------------------------------------------------------------------------------------------------
# R1, R2
# ---------------------------------------------------------------------------------------------------------------
_ETA = {}


def etas():
    if not _ETA:
        for name, f, C in PAIRS:
            _ETA[name] = pair_eta_R(f, C)
    return _ETA


def eta_of(name):
    n = etas()[name]
    if n is None:
        raise RuntimeError(f"eta_R of {name} not found below the cap 1e10")
    return n


def c_pair_eta_R():
    rows, ok = [], True
    for name, f, C in PAIRS:
        n = etas()[name]
        fp, Cp = positive(f, C)
        floor = box_floor(fp)
        good = n is not None and 3 <= n < 1000 and n == floor and cp.certificate(fp, Cp, n)["ok"] and cp.c_from_C(fp, Cp) == cp.c_from_C(f, C)
        ok &= good
        jsonl({"pair": name, "eta_R": n, "floor": floor})
        rows.append(f"{name} -> ({fp}, {Cp}): eta_R = {n}, box floor {floor}")
    check("pair_eta_R", ok, "eta_R by the driver, below 1000, equal to the box floor ceil(sqrt(1000 (1 + f^2))), certified there, c* of (f, C) = c* of (-f, -C): " + "; ".join(rows))


def cert_scan(f, C, m):
    r = cp.certificate(f, C, m)
    if MUT == "scan-hole" and m >= 45 and m % 17 == 5:       # the certificate refused at isolated integers above eta_R
        r = dict(r, ok=False)
    return r


def c_pair_scan():
    rows, ok = [], True
    for name, f, C in PAIRS:
        n = etas()[name]
        fp, Cp = positive(f, C)
        if n is None:
            rows.append(f"{name}: eta_R None")
            ok = False
            continue
        oks = {m: cert_scan(fp, Cp, m) for m in range(3, 3 * n)}
        first = min(m for m, r in oks.items() if r["ok"]) if any(r["ok"] for r in oks.values()) else None
        above = all(oks[m]["ok"] for m in range(n, 3 * n))
        below = [m for m in range(3, n) if oks[m]["ok"]]
        only_box = all(not oks[m]["box"] and oks[m]["plus"] and oks[m]["minus"] and oks[m]["gface_a"] and oks[m]["gface_b"] for m in range(max(3, n - 5), n))
        good = first == n and above and not below
        ok &= good
        rows.append(f"{name}: first certified integer {first}, all of [{n}, {3 * n - 1}] certified {above}, certified below {len(below)}, the 5 integers below fail by the box only {only_box}")
    check("pair_scan", ok, "every integer 3 <= m < 3 eta_R through `certificate`: " + "; ".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# R3: independent re-typing of the five conditions of conical_params.md section 3 and Proposition 6
# ---------------------------------------------------------------------------------------------------------------
_LN2 = {}


def ln_iv(n):
    """exact Fractions lo <= ln n <= hi from mpmath interval arithmetic (independent of conical_params.ln_bounds)."""
    if n not in _LN2:
        mp.iv.dps = 60
        a, b = mp.iv.log(mp.iv.mpf(int(n)))._mpi_

        def fr(t):
            sign, man, ex, _ = t
            return Fr((-1) ** sign * int(man)) * (Fr(2) ** int(ex))
        _LN2[n] = (fr(a), fr(b))
    return _LN2[n]


def exp_up(x, N=12):
    """rigorous upper bound of e^x for rational 0 <= x < 1: partial sum plus the geometric tail."""
    x = Fr(x)
    tot, term = Fr(0), Fr(1)
    for k in range(N):
        tot += term
        term = term * x / (k + 1)
    return tot + term / (1 - x / (N + 1))


def cert2(f, C, n):
    """the five conditions of Theorem D, retyped from conical_params.md section 3 and the R_i of Proposition 6 (a = 1/4, K_E = 1)."""
    f, C, n = Fr(f), Fr(C), Fr(n)
    s0 = 1 / n ** 2
    Ga, Gb = f * (1 - Fr(5, 2) * s0), f * (1 - Fr(3, 2) * s0)
    elo, ehi = 1 + Fr(7, 4) * s0, exp_up(Fr(9, 4) * s0)
    glo, ghi = (Ga * elo) ** 2, (Gb * ehi) ** 2
    tlo, thi = ln_iv(int(n))
    a = Fr(1, 4)
    ubar = exp_up(Fr(9, 2) * s0) * s0 * (1 + Gb ** 2)
    bb = 50 * ubar
    k = Fr(114, 100)
    Ri = 9 * ghi * s0
    Rii = k * (15 + ghi) * (a / 2 + bb / 4)
    Riii = k ** 2 / 2 * n ** 2 * (a * a / 2 + a * bb / 2 + bb * bb / 4)
    Riv = 2 * k ** 2 * (a * a / 4 + a * bb / 8 + bb * bb / 32)
    Rv = Fr(81, 16) * s0 * (1 + ghi) ** 2
    R = Ri + Rii + Riii + Riv + Rv
    cstar = f * f + 15 - 4 * C / f
    c1 = s0 * (1 + Gb ** 2) <= (Fr(1, 1100) if MUT == "c2-box-1100" else Fr(1, 1000))
    c2 = Ga * ehi < f
    c3 = Gb * elo > f
    up = n ** 2 / 4 + 4 * (glo + 7) * tlo - R
    dn = -n ** 2 / 4 + 4 * (ghi + 7) * thi + R
    if MUT == "c2-R-drop":
        R_ = R - Riii
        up, dn = up + R - R_, dn - R + R_
    c4, c5 = up > cstar, dn < cstar
    return dict(ok=c1 and c2 and c3 and c4 and c5, box=c1, gface_a=c2, gface_b=c3, plus=c4, minus=c5, R=R, up=up, dn=dn)


def c_cert_agree():
    rng = random.Random(434)
    trip = []
    for name, f, C in PAIRS:
        fp, Cp = positive(f, C)
        n = etas()[name] or 50
        trip += [(fp, Cp, m) for m in range(3, 3 * n)]
    for _ in range(300):
        f = Fr(math.exp(rng.uniform(math.log(1e-3), math.log(300)))).limit_denominator(10 ** 6)
        C = Fr(rng.choice([-1, 1]) * math.exp(rng.uniform(0, math.log(1e8)))).limit_denominator(10 ** 3)
        trip.append((f, C, rng.randrange(20, 3000)))
    bad_bool, worst = [], Fr(0)
    for f, C, m in trip:
        a, b = cp.certificate(f, C, m), cert2(f, C, m)
        for key in ("ok", "box", "gface_a", "gface_b", "plus", "minus"):
            if bool(a[key]) != bool(b[key]):
                bad_bool.append((float(f), float(C), m, key))
        if m >= 20:                                                  # below it the two exp enclosures (x up to 1/4) differ by 1e-16
            for key in ("R", "up", "dn"):
                worst = max(worst, abs(a[key] - b[key]) / (1 + abs(a[key])))
    check("cert_agree", not bad_bool and worst <= Fr(1, 10 ** 20),
          f"`certificate` against the retyped five conditions at {len(trip)} (f, C, n) (every integer 3 <= n < 3 eta_R of the four pairs, 300 random): "
          f"truth values of the six flags differ at {len(bad_bool)} {bad_bool[:3]}; max relative difference of R, up, dn at n >= 20 {float(worst):.2e} (<= 1e-20)")


# ---------------------------------------------------------------------------------------------------------------
# R4: Proposition 7
# ---------------------------------------------------------------------------------------------------------------
def eta_star(f, C):
    ns = cp.eta_star(f, C)
    return (ns + 1) // 2 if MUT == "eta-star-half" else ns


def c_pair_closed():
    rows, ok = [], True
    for name, f, C in PAIRS:
        fp, Cp = positive(f, C)
        ns = eta_star(fp, Cp)
        n = etas()[name]
        good = n is not None and n <= ns and all(cp.certificate(fp, Cp, ns * m)["ok"] for m in (1, 2, 10))
        ok &= good
        rows.append(f"{name}: eta_* = {ns}, eta_R = {n}")
    check("pair_closed", ok, "Proposition 7's closed form certifies at eta_*, 2 eta_*, 10 eta_* and eta_R <= eta_*: " + "; ".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# R5, R6, R7: the integrator at the pairs
# ---------------------------------------------------------------------------------------------------------------
def c_pair_remainder():
    rows, ok, worst = [], True, 0.0
    for name, f, C in PAIRS:
        n = eta_of(name)
        fp, Cp = positive(f, C)
        for nn in (n, 2 * n):
            s0 = Fr(1, nn * nn)
            Ga, Gb = fp * (1 - Fr(5, 2) * s0), fp * (1 - Fr(3, 2) * s0)
            ghi = (Gb * cp.exp_upper(cp.HI_EXP * s0)) ** 2
            R = float(cp.R_real(Fr(nn), s0, Gb, ghi, Fr(1, 4)))
            wr = 0.0
            for G0 in (float(Ga), float(Gb)):
                for z0 in (0.25, -0.25):
                    Gi, c, cprev, T = cp.phi("real", G0, z0, float(nn))
                    I = c - nn ** 2 * z0 - 4 * (Gi ** 2 + 7) * math.log(nn)
                    good = abs(I) <= R and cp.limit_ok(c, cprev)
                    ok &= good
                    wr = max(wr, abs(I) / R)
            worst = max(worst, wr)
            rows.append(f"{name} eta {nn}: max |I|/R {wr:.3f}")
    check("pair_remainder", ok, "|I| <= R and the limit test at the four corners (G_0 in {G_a, G_b}, zeta_0 = +-1/4) of the box at eta_R and 2 eta_R, I from the integrator; "
          f"max |I|/R = {worst:.3f}; " + "; ".join(rows))


_PRE = {}


def realize_pair(name, f, C, n=None):
    """the preimage of (f, c*) in the box at eta_0 = n (default eta_R) by Newton on the integrator, a second start, the 12 face signs."""
    n = n or eta_of(name)
    fp, Cp = positive(f, C)
    cert = cp.certificate(fp, Cp, n)
    cs = float(cert["cstar"])
    v, it, Gi, c = cp.newton_solve(float(fp), cs, n, cp.initial_guess(fp, Cp, n))
    v2, it2, _, _ = cp.newton_solve(float(fp), cs, n, [v[0] * (1 + 2e-5), 0.5 * v[1] + 0.02])
    Ga, Gb = cert["Ga"], cert["Gb"]
    if MUT == "box-shift":
        s0 = Fr(1, n * n)
        Ga, Gb = Ga / (1 + 2 * s0), Gb / (1 + 2 * s0)
    inbox = float(Ga) <= v[0] <= float(Gb) and abs(v[1]) <= 0.25
    unique = abs(v2[0] - v[0]) <= 1e-9 * v[0] and abs(v2[1] - v[1]) <= 1e-9
    signs = []
    for Gf, s_exp in ((float(Ga), -1), (float(Gb), +1)):
        for zf in (-0.25, 0.0, 0.25):
            signs.append(np.sign(cp.phi("real", Gf, zf, float(n))[0] - float(fp)) == s_exp)
    for zf, s_exp in ((0.25, +1), (-0.25, -1)):
        for Gf in (float(Ga), 0.5 * float(Ga + Gb), float(Gb)):
            signs.append(np.sign(cp.phi("real", Gf, zf, float(n))[1] - cs) == s_exp)
    if n == eta_of(name):
        _PRE[name] = (v, n, cs)
    return n, v, it, it2, inbox, unique, signs


def c_pair_realize():
    rows, ok = [], True
    for name, f, C in PAIRS:
        for n in (eta_of(name), START_ETA):
            n, v, it, it2, inbox, unique, signs = realize_pair(name, f, C, n)
            good = it < 25 and it2 < 25 and inbox and unique and all(signs)
            ok &= good
            rows.append(f"{name} eta_0 = {n}: (G_0, zeta_0) = ({v[0]:.10f}, {v[1]:.8f}) after {it} steps, in box {inbox}, second start same {unique}, "
                        f"face signs {sum(map(bool, signs))}/{len(signs)}")
    check("pair_realize", ok, "Newton on the integrator for the target (F_inf, c*) at eta_R and at #372's start eta = 1000: " + "; ".join(rows))


def direct_signed(G0, zeta0, eta0, eta_end, sign, h=1e-3):
    """cp.direct_run with the start multiplied by sign (N is even under (F, F', F'') -> -(F, F', F''))."""
    a3, a2, a1, a0, (F, Fp, eta) = cp.parse_a_form()
    fn = sp.lambdify((F, Fp, eta), [a3, a2, a1, a0], "math")
    s0 = 1.0 / eta0 ** 2
    y0 = 4 + zeta0
    p0 = s0 * y0 * G0
    x, _ = cp.huge_state(G0, s0, y0)
    q0 = -x * p0 * p0
    state = {"z": sign * (q0 - p0) / eta0 ** 2}

    def rhs(t, Y):
        Fv, p = Y
        et = eta0 * math.exp(t)
        c3, c2, c1, c0 = fn(Fv, p / et, et)
        zz = state["z"]
        for _ in range(60):
            fz = ((c3 * zz + c2) * zz + c1) * zz + c0
            dz = (3 * c3 * zz + 2 * c2) * zz + c1
            step = fz / dz
            zz -= step
            if abs(step) <= 1e-15 * abs(zz):
                break
        state["z"] = zz
        return [p, et * et * zz + p]

    Y = [sign * G0, sign * p0]
    nstep = int(round(math.log(eta_end / eta0) / h))
    hh = math.log(eta_end / eta0) / nstep
    t = 0.0
    for _ in range(nstep):
        Y = ca.rk4(rhs, t, Y, hh)
        t += hh
    return Y[0]


def c_pair_direct():
    rows, ok = [], True
    for name, f, C in PAIRS:
        if name not in _PRE:
            realize_pair(name, f, C)
        v, n, cs = _PRE[name]
        sign = 1 if f > 0 else -1
        fp, Cp = positive(f, C)
        Gi, c, _, _ = cp.phi("real", v[0], v[1], float(n))
        Cn = cp.C_from_c(Gi, c)                                      # the pair the preimage actually realizes, positive representative
        if MUT == "link-15":
            Cn = Gi * (Gi * Gi + 14 - c) / 4
        hit = abs(Gi - float(fp)) <= 1e-13 * float(fp) and abs(Cn - float(Cp)) <= 1e-7 * (1 + abs(float(Cp)))
        Cser = -Cn if MUT == "link-C-sign" else Cn
        g, _ = ca.solve_series(Fr(sign * Gi), Fr(sign * Cser), kmax=9)
        Fser = cp.series_value(g, sign * Gi, 200.0)
        Fdir = direct_signed(v[0], v[1], float(n), 200.0, sign)
        d = abs(Fdir - Fser)
        gx, _ = ca.solve_series(f, C, kmax=9)
        dx = abs(Fdir - cp.series_value(gx, float(f), 200.0))      # the exact pair of the statement: differs by the Newton tolerance of c
        good = hit and d <= 1e-13 and dx <= 1e-10
        ok &= good
        rows.append(f"{name}: (G_inf, C) of the preimage ({sign * Gi:.14f}, {sign * Cn:.9f}) vs ({f}, {C}), hit {hit}; F(200) direct {Fdir:.15f} vs series {Fser:.15f}, "
                    f"diff {d:.1e}; vs the series of the exact pair diff {dx:.1e}")
    check("pair_direct", ok, "N = 0 integrated directly (RK4, h = 1e-3 in ln eta, the printed a-form, F < 0 by the start negated) from the preimage at eta_R to eta = 200, "
          "against the order-9 series of the realized pair (diff <= 1e-13) and of the exact pair (diff <= 1e-10): " + "; ".join(rows))


def c_mirror_series():
    ok, rows = True, []
    for name, f, C in PAIRS:
        fp, Cp = positive(f, C)
        g1, _ = ca.solve_series(fp, Cp, kmax=9)
        g2, _ = ca.solve_series(-fp, -Cp if MUT != "mirror-C" else Cp, kmax=9)
        keys = set(g1.d) | set(g2.d)
        same = all(g2.d.get(k, 0) == -g1.d.get(k, 0) for k in keys)
        ok &= same
        rows.append(f"({fp}, {Cp}) vs ({-fp}, {-Cp}): {len(keys)} coefficients, negatives {same}")
    check("mirror_series", ok, "the series of (-f, -C) is the exact negative of the series of (f, C), kmax 9: " + "; ".join(rows))


def c_deps():
    if MUT is not None and MUT != "deps-mut":                # the dependency is run once, unmutated, in the record run
        return
    args = ["--no-controls"] if MUT is None else ["--only=certificate,eta_table,suff", "--mutate=faces-swap"]
    pr = subprocess.run([sys.executable, os.path.join(HERE, "conical_params.py")] + args, capture_output=True, text=True)
    m = re.search(r"checks: (\d+) passed, (\d+) failed", pr.stdout)
    npass, nfail = (int(m.group(1)), int(m.group(2))) if m else (0, 99)
    check("deps", pr.returncode == 0 and npass == 17 and nfail == 0, f"conical_params.py {' '.join(args)}: exit {pr.returncode}, {npass} passed, {nfail} failed")


CHECKS = [("anchor_table", c_anchor_table), ("planted_pairs", c_planted_pairs), ("pair_eta_R", c_pair_eta_R), ("pair_scan", c_pair_scan),
          ("cert_agree", c_cert_agree), ("pair_closed", c_pair_closed), ("pair_remainder", c_pair_remainder), ("pair_realize", c_pair_realize),
          ("pair_direct", c_pair_direct), ("mirror_series", c_mirror_series), ("deps", c_deps)]


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS and MUT not in CP_MUTS and "dev" not in OPTS:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            try:
                fn()
            except Exception as ex:                        # a raised exception is a failed check, not a crash of the run
                check(name, False, f"raised {type(ex).__name__}: {ex}")
            print(f"  ({time.time() - t1:.0f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None and MUT in MUTATIONS:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    failed = main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        for name, (want, what) in MUTATIONS.items():
            pr = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(pr.stdout + pr.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{pr.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in pr.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and pr.returncode == 1
            extra = [f for f in fails if f not in want and f not in failed]
            controls_ok &= fired and not extra
            print(f"[{'FIRED' if fired and not extra else 'SILENT' if not fired else 'EXTRA'}] --mutate={name} ({what}): exit {pr.returncode}, failed {fails}", flush=True)
            if pr.returncode not in (0, 1):
                print(pr.stderr[-2000:])
        print(f"controls: {'all fired on target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
