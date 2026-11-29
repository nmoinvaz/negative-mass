#!/usr/bin/env python3
"""Which (F_inf, C) the conical limit family realizes (issue #180; continues conical_attraction.md, #168).

#168 proves (Theorem A) that every solution of N = 0 with data near the line of equilibria (G, 4G, 0) at some eta_0
tends to F_inf, and (Theorem B, M10) that its series has C = F_inf (F_inf^2 + 15 - c)/4 for the asymptotic phase
c = lim (z - phi_1 t), z = zeta/sigma, phi_1 = -4 (F_inf^2 + 7). This script checks every constant of the proofs in
conical_params.md that
  D  every pair (F_inf != 0, C real) is realized (Poincare-Miranda on a box of Theorem A's data, explicit remainder),
  E  the map (G_0, zeta_0) -> (G_inf, c) is injective on the box, hence open (contraction on the difference).
Planted cases run first, through the same functions.
  P1 planted_map    the integrator on (ln G)' = 4 sigma, zeta' = -2 zeta - 4 sigma (g + 7) against its closed form (Ein)
  P2 planted_cert   the same certificate function on that model: soundness, and refusal outside the window
  P3 planted_neg    the rate-1 plant is rejected by the limit test, the rate-2 plant accepted
  C1 algebra        the exact remainder E of the huge root, the decomposition of f and of z' (sympy)
  C2 symmetry       the a-form of conical_global.md section 1 equals the theta-form, both even
  C3 E_bound        |E| <= K_E u^2 by exact interval arithmetic
  C4 E_numeric      the huge root by Newton on P and on the fixed-point form, sup |E|/u^2, |e|/u
  C5 f_shape        f(0,0,g) = 0, f_zeta = 0, f_sigma = -4 (g + 7), f_g = O(sigma): the Jordan structure used by E
  C6 remainder      the true I = c - eta_0^2 zeta_0 - 4 (g_inf + 7) ln eta_0 against the bound R
  C7 link_m11       F_inf and C from the integrator against M11 of #168 (mpmath, series fit)
  C8 certificate    the exact-rational face inequalities on M11's pair and two refusals
  C9 eta_table      eta_R(F_inf, C) on the grids of #167 and #183, re-checked at 1.5 eta_R and 2 eta_R
  C10 suff          the closed-form eta_*(F_inf, C) is sufficient: R <= 0.0225 eta^2 + K_1(f) and the certificate at eta_*
  C11 realize       Newton on the integrator at 5 targets: the solution lies in the box, the faces have the signs
  C12 direct_n      N = 0 integrated directly (a-form) against the series of (G_inf, C) from the reduced system
  C13 jacobian      the Jacobian of (G_0, zeta_0) -> (G_inf, c) on a grid of the box
  C14 deps          #168's checks n_identity, shape, ehat, theorem_a, reduction, expansion_link as a subprocess
Usage: conical_params.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--skip-num] [--logdir=DIR].
Exit 1 if a check fails or a control does not fire on its target only."""
import importlib.util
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
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))

# name: (checks that must fail, what the mutation does). Targets are the checks that failed in the development run of the mutation
# (raw I180-rpi5, dev/); a mutation of code that several checks share (the certificate, the integrator) has several.
MUTATIONS = {
    "E-sign": (["algebra", "E_numeric"], "E typed with -(b - sigma) omega"),
    "KE-half": (["E_bound", "E_numeric"], "K_E = 1/2 in place of 1"),
    "phi1-6": (["planted_map", "planted_cert", "planted_neg", "remainder", "link_m11", "direct_n"], "phi_1 = -4 (g + 6) in the extraction of c"),
    "link-15": (["link_m11", "direct_n"], "C = F (F^2 + 14 - c)/4"),
    "R-drop3": (["remainder"], "R without the zeta z/2 term"),
    "faces-swap": (["planted_cert", "certificate", "eta_table", "suff", "realize"], "the two c-face inequalities exchanged"),
    "Gb-low": (["planted_cert", "certificate", "eta_table", "suff", "realize"], "G_b = F_inf (1 - 2 sigma_0) in place of (1 - 3 sigma_0/2)"),
    "box-shift": (["realize"], "the box of realize shifted by 1/(1 + 2 sigma_0)"),
    "c-nozeta": (["planted_cert", "certificate", "eta_table", "suff", "realize"], "the face values without the eta_0^2/4 term"),
    "f-zeta": (["f_shape"], "f typed with an extra zeta/10"),
    "int-zeta": (["remainder", "link_m11", "direct_n", "jacobian"], "the integrator's f with an extra zeta/10"),
    "phi-noz": (["planted_map", "planted_cert", "remainder", "link_m11", "realize", "direct_n", "jacobian"], "the integrator starts at z_0 = 0 whatever zeta_0"),
    "plant-E1": (["planted_map", "planted_cert"], "the planted closed form with E1(2 sigma_0) in place of E1(4 sigma_0)"),
    "plant-const": (["planted_cert"], "the planted certificate with G_inf in [G_0 e^{sigma_0}, G_0 e^{sigma_0}]"),
    "plant-neg-accept": (["planted_neg"], "the rate-1 plant integrated with rate 2"),
    "a-form-typo": (["symmetry", "direct_n"], "a_2 of the a-form with an extra F F' eta"),
    "deps-mut": (["deps"], "#168's theorem_a run with --mutate=A-u0"),
    "K1-low": (["suff"], "K_1(f) = 1/2 + f^2/10"),
}
NUMERIC = ("planted_map", "planted_cert", "planted_neg", "E_numeric", "remainder", "link_m11", "realize", "direct_n", "jacobian")

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

# conical_attraction.py parses sys.argv at import
_argv, sys.argv = sys.argv, [sys.argv[0]]
_spec = importlib.util.spec_from_file_location("conical_attraction", os.path.join(HERE, "conical_attraction.py"))
ca = importlib.util.module_from_spec(_spec)
sys.modules["conical_attraction"] = ca
_spec.loader.exec_module(ca)
sys.argv = _argv
Iv, exp_upper = ca.Iv, ca.exp_upper


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    if "skip-num" in OPTS and name in NUMERIC and not (MUT and name in MUTATIONS[MUT][0]):
        return False
    return ONLY is None or name in ONLY


# constants of the proof (every one is used in conical_params.md; the checks below test them)
K_E = Fr(1, 2) if MUT == "KE-half" else Fr(1)           # |E| <= K_E u^2
EPS_MAX = Fr(77, 25)                                     # |e| <= 3.08 u from Lemma 2 of #168 on y in [7/2, 9/2]
C_ZETA = Fr(114, 100)                                    # Theorem A (c): |zeta| <= 1.14 (|zeta_0| + 50 ubar tau) e^{-2 tau}
LO_EXP, HI_EXP = Fr(7, 4), Fr(9, 4)                      # Theorem A (e): G_0 e^{7 s/4} <= G_inf <= G_0 e^{9 s/4}
BOX_U = Fr(1, 1000)                                      # Theorem A: u_0 <= 1/1000
A_SUFF = Fr(9, 400)                                      # R <= A eta^2 + K_1(f) for eta^2 >= 2000 (1 + f^2)
W_SUFF = Fr(1, 4) - A_SUFF


def K1(f):
    return (Fr(1, 2) + Fr(1, 10) * f * f) if MUT == "K1-low" else Fr(23, 10) + Fr(4, 25) * f * f


# ---------------------------------------------------------------------------------------------------------------
# exact bounds on ln n for an integer n (atanh series, integer arithmetic): no mpmath in the certificate
# ---------------------------------------------------------------------------------------------------------------
_LN = {}


def atanh_bounds(p, q, N=32):
    """lower and upper bounds of atanh(p/q) for 0 <= p/q <= 1/3 (series with an explicit tail)."""
    SC = 1 << 120
    lo = hi = 0
    pp, qq = p, q
    for j in range(N):
        t = pp * SC // (qq * (2 * j + 1))
        lo += t
        hi += t + 1
        pp *= p * p
        qq *= q * q
    hi += (pp * SC * 9) // (qq * (2 * N + 1) * 8) + 1        # tail <= x^(2N+1)/((2N+1)(1 - x^2)), 1/(1 - x^2) <= 9/8
    return Fr(lo, SC), Fr(hi, SC)


def ln_bounds(n):
    n = int(n)
    if n not in _LN:
        k = n.bit_length() - 1
        l2 = atanh_bounds(1, 3)
        lm = atanh_bounds(n - (1 << k), n + (1 << k))
        _LN[n] = (2 * (k * l2[0] + lm[0]), 2 * (k * l2[1] + lm[1]))
    return _LN[n]


# ---------------------------------------------------------------------------------------------------------------
# the remainder R and the certificate (exact rationals), generic in the model
# ---------------------------------------------------------------------------------------------------------------
def R_real(n, s0, Gb, ghi, a):
    """bound of |I| = |int_0^inf rho d tau| for |zeta_0| <= a and G_0 <= Gb (g_inf <= ghi); terms i-v of conical_params.md section 3."""
    ubar = exp_upper(Fr(9, 2) * s0) * s0 * (1 + Gb ** 2)
    b = 50 * ubar
    Ri = 9 * ghi * s0
    Rii = (15 + ghi) * C_ZETA * (a / 2 + b / 4)
    Riii = 0 if MUT == "R-drop3" else n ** 2 * C_ZETA ** 2 / 2 * (a * a / 2 + a * b / 2 + b * b / 4)
    Riv = 2 * C_ZETA ** 2 * (a * a / 4 + a * b / 8 + b * b / 32)
    Rv = Fr(81, 16) * K_E * s0 * (1 + ghi) ** 2
    return Ri + Rii + Riii + Riv + Rv


def R_plant(n, s0, Gb, ghi, a):
    return 8 * ghi * s0                                     # int 4 (g_inf - g) d tau, g = g_inf e^{-4 sigma}


class Model:
    def __init__(self, name, lo, hi, R):
        self.name, self.lo, self.hi, self.R = name, Fr(lo), Fr(hi), R


REAL = Model("real", LO_EXP, HI_EXP, R_real)
PLANT = Model("plant", 1 if MUT == "plant-const" else 2, 1 if MUT == "plant-const" else 2, R_plant)


def certificate(f, C, eta0, model=REAL):
    """exact-rational test of the sufficient conditions of Theorem D for the pair (f > 0, C) at the integer eta_0."""
    f, C, n = Fr(f), Fr(C), Fr(int(eta0))
    s0 = 1 / n ** 2
    cstar = f * f + 15 - 4 * C / f
    Ga = f * (1 - Fr(5, 2) * s0)
    Gb = f * (1 - 2 * s0) if MUT == "Gb-low" else f * (1 - Fr(3, 2) * s0)
    elo, ehi = 1 + model.lo * s0, exp_upper(model.hi * s0)  # G_inf/G_0 in [e^{lo s}, e^{hi s}]
    gface_a = Ga * ehi < f
    gface_b = Gb * elo > f
    box = s0 * (1 + Gb ** 2) <= BOX_U
    glo, ghi = (Ga * elo) ** 2, (Gb * ehi) ** 2
    t_lo, t_hi = ln_bounds(n)
    R = model.R(n, s0, Gb, ghi, Fr(1, 4))
    q = Fr(0) if MUT == "c-nozeta" else n ** 2 / 4
    up = q + 4 * (glo + 7) * t_lo - R                        # lower bound of c on zeta_0 = +1/4
    dn = -q + 4 * (ghi + 7) * t_hi + R                       # upper bound of c on zeta_0 = -1/4
    plus, minus = (up < cstar, dn > cstar) if MUT == "faces-swap" else (up > cstar, dn < cstar)
    return dict(ok=bool(gface_a and gface_b and box and plus and minus), gface_a=gface_a, gface_b=gface_b, box=box, plus=plus, minus=minus,
                Ga=Ga, Gb=Gb, R=R, cstar=cstar, up=up, dn=dn, glo=glo, ghi=ghi)


def eta_R(f, C, model=REAL, cap=10 ** 10):
    """an integer at which the certificate holds, with the previous integer of the bisection failing."""
    f = Fr(f)
    n0 = max(3, math.isqrt(int(1000 * (1 + f * f))) + 1)
    if certificate(f, C, n0, model)["ok"]:
        return n0
    lo, hi = n0, n0
    while hi < cap:
        lo, hi = hi, int(hi * 1.3) + 1
        if certificate(f, C, hi, model)["ok"]:
            break
    else:
        return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if certificate(f, C, mid, model)["ok"] else (mid, hi)
    return hi


def eta_star(f, C):
    """the closed-form sufficient eta_0 of conical_params.md section 3 (proved by hand, checked by suff)."""
    f, C = float(f), float(C)
    cs = f * f + 15 - 4 * C / f
    k1 = float(K1(Fr(f)))
    w = float(W_SUFF)
    B = 1.5 * (f * f + 7)
    n1 = math.sqrt(2000 * (1 + f * f))
    n2 = math.sqrt(max(0.0, cs + k1) / w)
    n3 = (B + math.sqrt(B * B + 4 * w * max(0.0, k1 - cs))) / (2 * w)
    return int(math.ceil(max(n1, n2, n3))) + 1


# ---------------------------------------------------------------------------------------------------------------
# the integrator of the reduced system (float64, DOP853) and its planted models
# ---------------------------------------------------------------------------------------------------------------
def huge_state(Gv, sg, y):
    """huge root x of P(-x) = 0 by Newton, and e-hat = y^2 e from the fixed-point form (no cancellation)."""
    om = 2.0 / y
    b, a = Gv * Gv * sg, Gv * sg
    kap = 1 - b + sg
    mu = 1 + 3 * sg - b + 2 * sg * sg - 6 * b * sg
    c = 1 + 2 * sg
    M = mu + (b - sg) * om
    x = M / (2 * a * kap)
    for _ in range(100):
        f = 2 * a * kap * x ** 3 - M * x ** 2 - 4 * a * c * x + c * c - om * om
        d = 6 * a * kap * x ** 2 - 2 * M * x - 4 * a * c
        dx = f / d
        x -= dx
        if abs(dx) <= 1e-15 * abs(x):
            break
    km = -(2 * sg + 2 * sg * sg - 6 * b * sg) - (b - sg) * om
    eh = y * y * (km - 4 * a * c / x - (om * om - c * c) / (x * x)) / kap
    return x, eh


def phi(model, G0, zeta0, eta0, sigend=1e-14, rtol=1e-13):
    """(G_inf, c) of the solution with data (G_0, zeta_0) at eta_0, integrated in tau = ln(eta/eta_0) in (L = ln G, z = zeta/sigma).
    Returns (G_inf, c, c at T - 3, T)."""
    s0 = 1.0 / eta0 ** 2
    rate_neg = model == "plant1" and MUT != "plant-neg-accept"

    def rhs(tau, Y):
        L, z = Y
        sg = s0 * math.exp(-2 * tau)
        if model == "real":
            zeta = sg * z
            y = 4 + zeta
            _, eh = huge_state(math.exp(L), sg, y)
            f = -zeta ** 2 / 2 + eh / 2 - sg * y * y
            if MUT == "int-zeta":
                f += zeta / 10
            return [sg * y, f / sg]
        return [4 * sg, (z if rate_neg else 0.0) - 4 * (math.exp(2 * L) + 7)]

    T = max(0.5 * math.log(s0 / sigend), 1.0)
    z0 = 0.0 if MUT == "phi-noz" else zeta0 * eta0 ** 2
    sol = solve_ivp(rhs, [0, T], [math.log(G0), z0], method="DOP853", rtol=rtol, atol=[1e-15, 1e-9], dense_output=True)
    k6 = 6 if MUT == "phi1-6" else 7

    def est(tau):
        L, z = sol.sol(tau)
        sg = s0 * math.exp(-2 * tau)
        Linf = L + 2 * sg                                     # int_tau^inf sigma y d tau = 2 sigma (1 + O(sigma t))
        return math.exp(Linf), z + 4 * (math.exp(2 * Linf) + k6) * (math.log(eta0) + tau)

    Ginf, c = est(T)
    return Ginf, c, est(T - 3 if T > 4 else T / 2)[1], T


def limit_ok(c, c_prev):
    return abs(c - c_prev) <= 1e-6 * (1 + abs(c))


def planted_closed(G0, zeta0, eta0):
    mp.mp.dps = 30
    s0 = 1 / mp.mpf(eta0) ** 2
    Ginf = G0 * mp.e ** (2 * s0)
    g = Ginf ** 2
    arg = 2 * s0 if MUT == "plant-E1" else 4 * s0
    Ein = mp.euler + mp.log(4 * s0) + mp.e1(arg)
    return float(Ginf), float(eta0 ** 2 * zeta0 + 4 * (g + 7) * mp.log(eta0) + 2 * g * Ein)


def c_from_C(f, C):
    return f * f + 15 - 4 * C / f


def C_from_c(f, c):
    return f * (f * f + 15 - c) / 4


# ---------------------------------------------------------------------------------------------------------------
# P1, P2, P3
# ---------------------------------------------------------------------------------------------------------------
def c_planted_map():
    wc = wg = 0.0
    for G0, z0, e0 in [(1.0, 0.2, 45.0), (0.5, -0.25, 100.0), (2.0, 0.25, 60.0), (0.3, 0.0, 300.0)]:
        Gi, c, cp, T = phi("plant", G0, z0, e0)
        Gc, cc = planted_closed(G0, z0, e0)
        wc, wg = max(wc, abs(c - cc)), max(wg, abs(Gi / Gc - 1))
    check("planted_map", wc <= 1e-7 and wg <= 1e-11,
          f"integrator vs closed form c = eta0^2 zeta0 + 4 (g + 7) ln eta0 + 2 g Ein(4 sigma0) at 4 data: max |dc| = {wc:.2e} (<= 1e-7), max |dG/G| = {wg:.2e} (<= 1e-11)")


def c_planted_cert():
    """targets built from the closed form (independent of the integrator); the certificate decides; for the certified ones Newton on the
    integrator, started away from the exact preimage, must find a preimage in the box."""
    rows, sound, complete_in, refuse_out = [], True, True, True
    for f, e0, z0 in [(1, 50, 0.2), (1, 100, -0.2), (0.5, 100, 0.1), (2, 100, 0.0), (0.25, 300, -0.24), (1.5, 300, 0.24), (1, 100, 0.26), (1, 100, -0.26), (3, 300, 0.5)]:
        s0 = 1.0 / e0 ** 2
        G0 = f * math.exp(-2 * s0)
        Gi, cs = planted_closed(G0, z0, float(e0))
        Cv = Fr(Gi) * (Fr(Gi) ** 2 + 15 - Fr(cs)) / 4
        cert = certificate(Fr(Gi), Cv, e0, PLANT)
        inside = abs(z0) <= 0.25
        found = None
        if cert["ok"]:
            v, it, _, _ = newton_solve(Gi, float(cert["cstar"]), e0, [Gi * (1 + 1e-3 * s0 * e0), 0.5 * z0], model="plant")
            found = bool(it < 25 and float(cert["Ga"]) <= v[0] <= float(cert["Gb"]) and abs(v[1]) <= 0.25 and abs(v[1] - z0) <= 1e-8)
            sound &= found
            complete_in &= inside
        else:
            refuse_out &= not inside
        rows.append((f, e0, z0, cert["ok"], found))
    check("planted_cert", sound and complete_in and refuse_out,
          "planted model, same certificate function (G_inf = G_0 e^{2 s0}, R = 8 g_hi s0), targets from the closed form: a certified target has a preimage in the box found by Newton on "
          f"the integrator from a start away from it ({sound}), the 6 targets with the exact preimage inside the box are certified ({complete_in}), the 3 outside refused ({refuse_out}); "
          f"(F, eta_0, zeta_0, certified, found) {rows}")


def c_planted_neg():
    r2 = phi("plant", 1.0, 0.2, 45.0)
    r1 = phi("plant1", 1.0, 0.2, 45.0)
    accept2, accept1 = limit_ok(r2[1], r2[2]), limit_ok(r1[1], r1[2])
    check("planted_neg", accept2 and not accept1,
          f"limit test |c(T) - c(T-3)| <= 1e-6 (1 + |c|): rate-2 plant c = {r2[1]:.9g}, c(T-3) = {r2[2]:.9g} accepted = {accept2}; "
          f"rate-1 plant (z grows like e^tau) c = {r1[1]:.3g}, c(T-3) = {r1[2]:.3g} accepted = {accept1}")


# ---------------------------------------------------------------------------------------------------------------
# C1 algebra, C2 symmetry, C3 E_bound, C4 E_numeric, C5 f_shape
# ---------------------------------------------------------------------------------------------------------------
def c_algebra():
    sg, b, om, e, a = sp.symbols("sigma b omega e a", positive=True)
    kap, mu, c, M = ca.cubic_params(sg, b, om)
    x = (1 - e) / (2 * a)
    Q = om ** 2 + 2 * c * (1 - e) - c ** 2
    fp = (1 - e) ** 2 * (kap * (1 - e) - M) - 4 * sg * b * Q                         # a^2 = sigma b by definition
    ok = {}
    ok["A1 4a^2 P(-x) = (1-e)^2 (kappa (1-e) - M) - 4a^2 Q"] = sp.simplify(
        4 * a ** 2 * ca.Pcubic(-x, a, kap, M, c, om) - ((1 - e) ** 2 * (kap * (1 - e) - M) - 4 * a ** 2 * Q)) == 0
    ok["A2 kappa - M"] = sp.expand((kap - M) - (-(2 * sg + 2 * sg ** 2 - 6 * b * sg) - (b - sg) * om)) == 0
    sgn = -1 if MUT == "E-sign" else 1
    E = e + 2 * sg + sgn * (b - sg) * om
    rhs = 4 * sg * b * (1 - Q / (1 - e) ** 2) - (b - sg) ** 2 * om
    ok["A3 kappa E = 4a^2 (1 - Q/(1-e)^2) - (b - s)^2 omega"] = sp.simplify(kap * E - rhs + fp / (1 - e) ** 2) == 0
    ok["A4 (1-e)^2 - Q = (e + 2 s)^2 - omega^2"] = sp.expand((1 - e) ** 2 - Q - ((e + 2 * sg) ** 2 - om ** 2)) == 0
    th, u, ep = sp.symbols("theta u epsilon", positive=True)
    sub = {sg: th * u, b: (1 - th) * u, e: ep * u}
    lhs = (rhs / kap).subs(sub) / u ** 2
    scaled = (4 * th * (1 - th) * ((u * (ep + 2 * th)) ** 2 - om ** 2) / (1 - ep * u) ** 2 - (1 - 2 * th) ** 2 * om) / (1 - u * (1 - 2 * th))
    ok["A5 E/u^2 in (theta, u, omega, epsilon)"] = sp.simplify(lhs - scaled) == 0
    s = sp.Symbol("s")
    e1 = sp.Symbol("e1")
    fps = sp.series(fp.subs({sg: s * sg, b: s * b, e: s * e1}), s, 0, 2).removeO()
    sol1 = sp.solve(sp.expand(fps).coeff(s, 1), e1)
    ok["A6 e = -2 s - (b - s) omega + O(2)"] = len(sol1) == 1 and sp.simplify(sol1[0] + 2 * sg + (b - sg) * om) == 0
    zt, g, z = sp.symbols("zeta g z")
    y = 4 + zt
    om_y = 2 / y
    Ey = e + 2 * sg + sgn * (g * sg - sg) * om_y
    f_orig = -zt ** 2 / 2 + y ** 2 * e / 2 - sg * y ** 2
    f_dec = -zt ** 2 / 2 - sg * y * (2 * y + g - 1) + y ** 2 * Ey / 2
    ok["A7 f = -zeta^2/2 - s y (2y + g - 1) + y^2 E/2"] = sp.simplify(f_orig - f_dec) == 0
    zprime = -4 * (g + 7) - zt * (15 + g) - zt * (zt / sg) / 2 - 2 * zt ** 2 + y ** 2 * Ey / (2 * sg)
    ok["A8 z' = f/sigma = -4(g+7) - zeta(15+g) - zeta z/2 - 2 zeta^2 + y^2 E/(2 s)"] = sp.simplify(f_orig / sg - zprime) == 0
    check("algebra", all(ok.values()), "; ".join(f"{k}: {v}" for k, v in ok.items()))


A_TXT = None


SUP = dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789"))


def tokenize_a(txt):
    """printed a-coefficient (unicode: F, F′, η, superscripts, juxtaposition) -> sympy-parsable string with explicit * and **."""
    out, i, prev = [], 0, None                                 # prev: 'atom' after a number, symbol or ')'
    txt = txt.replace(" ", "")
    while i < len(txt):
        ch = txt[i]
        if ch in SUP:
            j = i
            while j < len(txt) and txt[j] in SUP:
                j += 1
            out.append("**" + "".join(SUP[c] for c in txt[i:j]))
            i = j
            continue
        if ch.isdigit():
            j = i
            while j < len(txt) and txt[j].isdigit():
                j += 1
            tok, kind = txt[i:j], "atom"
            i = j
        elif ch == "F":
            if i + 1 < len(txt) and txt[i + 1] == "′":
                tok, i = "Fp", i + 2
            else:
                tok, i = "F", i + 1
            kind = "atom"
        elif ch == "η":
            tok, i, kind = "eta", i + 1, "atom"
        elif ch in "+−":
            out.append("+" if ch == "+" else "-")
            i, prev = i + 1, None
            continue
        elif ch == "(":
            tok, i, kind = "(", i + 1, "open"
        elif ch == ")":
            out.append(")")
            i, prev = i + 1, "atom"
            continue
        else:
            raise ValueError(f"unexpected character {ch!r} in {txt!r}")
        if prev == "atom" and kind in ("atom", "open"):
            out.append("*")
        out.append(tok)
        prev = "atom" if kind == "atom" else None
    return "".join(out)


def parse_a_form():
    """a_3 ... a_0 of conical_global.md section 1, parsed from the printed lines."""
    global A_TXT
    if A_TXT is None:
        F, Fp, eta = sp.symbols("F Fp eta")
        coeffs = {}
        for ln in open(os.path.join(HERE, "conical_global.md"), encoding="utf-8"):
            m = re.match(r"^    (a[₀-₃]) = (.*)$", ln.rstrip("\n"))
            if m:
                coeffs[m.group(1)] = sp.sympify(tokenize_a(m.group(2)), locals=dict(F=F, Fp=Fp, eta=eta))
        assert sorted(coeffs) == ["a₀", "a₁", "a₂", "a₃"], coeffs.keys()
        A_TXT = (coeffs["a₃"], coeffs["a₂"], coeffs["a₁"], coeffs["a₀"], (F, Fp, eta))
    a3, a2, a1, a0, syms = A_TXT
    if MUT == "a-form-typo":
        F, Fp, eta = syms
        a2 = a2 + F * Fp * eta
    return a3, a2, a1, a0, syms


def c_symmetry():
    a3, a2, a1, a0, (F, Fp, eta) = parse_a_form()
    Fpp = sp.Symbol("Fpp")
    Na = a3 * Fpp ** 3 + a2 * Fpp ** 2 + a1 * Fpp + a0
    Gs, p, q, nu = ca.G, ca.p, ca.q, ca.nu
    Nb = sp.expand(Na.subs({F: Gs, Fp: p / eta, Fpp: (q - p) / eta ** 2}, simultaneous=True))
    Nth = sp.expand(ca.N_TH.subs(nu, 1 / eta))
    diff_form = sp.simplify(Nb - Nth)
    even = sp.expand(Na.subs({F: -F, Fp: -Fp, Fpp: -Fpp}, simultaneous=True) - Na)
    check("symmetry", diff_form == 0 and even == 0,
          f"a_3..a_0 parsed from the printed lines of conical_global.md section 1: N_a(G, p/eta, (q - p)/eta^2; eta) - N_theta(G, p, q; nu = 1/eta) = {diff_form}; "
          f"N_a(-F, -F', -F'') - N_a = {even}")


def rec(x):
    assert x.lo > 0
    return Iv(1 / x.hi, 1 / x.lo)


def E_over_u2(th, u, om, ep):
    one = Iv(1)
    kap = one - u * (one - 2 * th)
    d = one - ep * u
    num = 4 * th * (one - th) * (((u * (ep + 2 * th)) ** 2 - om ** 2) * rec(d ** 2)) - (one - 2 * th) ** 2 * om
    return num * rec(kap)


def c_E_bound():
    nth, nom, nep = 32, 4, 4
    u = Iv(0, Fr(1, 500))
    worst, arg = Fr(0), None
    for i in range(nth):
        th = Iv(Fr(i, nth), Fr(i + 1, nth))
        for j in range(nom):
            om = Iv(Fr(4, 9) + (Fr(4, 7) - Fr(4, 9)) * Fr(j, nom), Fr(4, 9) + (Fr(4, 7) - Fr(4, 9)) * Fr(j + 1, nom))
            for k in range(nep):
                ep = Iv(-EPS_MAX + 2 * EPS_MAX * Fr(k, nep), -EPS_MAX + 2 * EPS_MAX * Fr(k + 1, nep))
                m = E_over_u2(th, u, om, ep).mag()
                if m > worst:
                    worst, arg = m, (i, j, k)
    check("E_bound", worst <= K_E,
          f"|E|/u^2 <= {float(worst):.4f} on theta in [0,1] (32 pieces), u <= 1/500, omega in [4/9, 4/7] (4), e/u in [-3.08, 3.08] (4), exact Fraction intervals; "
          f"K_E = {K_E} (box {arg})")


def c_E_numeric():
    mp.mp.dps = 40
    rng = random.Random(180)
    worst_E = worst_e = worst_fp = worst_form = 0
    worst_small = 0
    n = 1500
    for i in range(n):
        th = mp.mpf(rng.choice([rng.random(), 1e-4 * rng.random(), 1 - 1e-4 * rng.random()]))
        u = mp.mpf(10) ** (-rng.uniform(2.7, 9.0))
        y = mp.mpf(rng.uniform(3.5, 4.5))
        sg, b, om = th * u, (1 - th) * u, 2 / y
        kap, mu, c, M = ca.cubic_params(sg, b, om)
        a = mp.sqrt(sg * b)
        x = M / (2 * a * kap)
        for _ in range(200):
            f = 2 * a * kap * x ** 3 - M * x ** 2 - 4 * a * c * x + c * c - om * om
            d = 6 * a * kap * x ** 2 - 2 * M * x - 4 * a * c
            dx = f / d
            x -= dx
            if abs(dx) < mp.mpf(10) ** -35 * abs(x):
                break
        eP = 1 - 2 * a * x
        Qf = lambda ee: om ** 2 + 2 * c * (1 - ee) - c ** 2
        eF = mp.findroot(lambda ee: (1 - ee) ** 2 * (kap * (1 - ee) - M) - 4 * a * a * Qf(ee), -2 * sg - (b - sg) * om)
        sgn = -1 if MUT == "E-sign" else 1
        Edef = eP + 2 * sg + sgn * (b - sg) * om
        Eform = (4 * sg * b * (1 - Qf(eP) / (1 - eP) ** 2) - (b - sg) ** 2 * om) / kap
        worst_fp = max(worst_fp, abs(eP - eF) / u)
        worst_form = max(worst_form, abs(Edef - Eform) / u ** 2)
        worst_E = max(worst_E, abs(Edef) / u ** 2)
        worst_e = max(worst_e, abs(eP) / u)
        if u < 1e-5:
            lead = -4 * th * (1 - th) * om ** 2 - (1 - 2 * th) ** 2 * om
            worst_small = max(worst_small, abs(Edef / u ** 2 - lead))
    ok = worst_fp <= 1e-25 and worst_form <= 1e-20 and worst_E <= float(K_E) and worst_e <= float(EPS_MAX) and worst_small <= 1e-3
    check("E_numeric", ok,
          f"{n} random (theta, u in [2e-3, 1e-9], y in [7/2, 9/2]) at 40 digits: |e_P - e_fixed-point|/u <= {float(worst_fp):.1e} (<= 1e-25), "
          f"|E_def - E_formula|/u^2 <= {float(worst_form):.1e} (<= 1e-20), sup |E|/u^2 = {float(worst_E):.4f} (<= K_E = {K_E}), sup |e|/u = {float(worst_e):.4f} (<= 3.08), "
          f"|E/u^2 - leading| <= {float(worst_small):.1e} at u < 1e-5 (<= 1e-3)")


def c_f_shape():
    sg, e, zt, g = sp.symbols("sigma e zeta g")
    y = 4 + zt
    om = 2 / y
    b = g * sg
    kap, mu, c, M = ca.cubic_params(sg, b, om)
    Q = om ** 2 + 2 * c * (1 - e) - c ** 2
    Phi = (1 - e) ** 2 * (kap * (1 - e) - M) - 4 * g * sg ** 2 * Q                  # a^2 = g sigma^2
    P0 = Phi.subs({sg: 0, e: 0})
    Pe = sp.diff(Phi, e).subs({sg: 0, e: 0})
    Ps = sp.diff(Phi, sg).subs({sg: 0, e: 0})
    e_s = sp.simplify(-Ps / Pe)                                                        # implicit function e(zeta, sigma, g)
    free_g = sp.simplify(sp.diff(Phi.subs(sg, 0), g)) == 0
    f_expr = -zt ** 2 / 2 + y ** 2 * e / 2 - sg * y ** 2 + (zt / 10 if MUT == "f-zeta" else 0)
    f0 = sp.simplify(f_expr.subs({sg: 0, e: 0}))                                       # e(zeta, 0, g) = 0
    f_z = sp.simplify(sp.diff(f_expr.subs({sg: 0, e: 0}), zt).subs(zt, 0))
    f_s = sp.simplify((sp.diff(f_expr, sg) + sp.diff(f_expr, e) * e_s).subs({sg: 0, e: 0, zt: 0}))
    f_g = sp.simplify(sp.diff(f_expr.subs({sg: 0, e: 0}), g))
    ok = P0 == 0 and Pe == -1 and free_g and sp.simplify(f0 + zt ** 2 / 2) == 0 and f_z == 0 and sp.expand(f_s + 4 * (g + 7)) == 0 and f_g == 0
    check("f_shape", ok,
          f"Phi(0; zeta, 0, g) = {P0}, Phi_e = {Pe}, Phi(e, sigma = 0) free of g: {free_g}; f(zeta, 0, g) = {f0}, f_zeta(0, 0, g) = {f_z}, "
          f"f_sigma(0, 0, g) = {sp.factor(f_s)}, f_g(zeta, 0, g) = {f_g}")


# ---------------------------------------------------------------------------------------------------------------
# C6 remainder, C7 link_m11
# ---------------------------------------------------------------------------------------------------------------
def c_remainder():
    rows, ok, worst = [], True, 0.0
    for G0, z0, e0 in [(1.0, 0.2, 45), (1.0, -0.25, 45), (1.0, 0.25, 45), (0.5, 0.25, 60), (1.5, -0.25, 100), (2.0, 0.0, 300), (0.25, 0.25, 100), (1.0, 0.25, 1000)]:
        Gi, c, cp, T = phi("real", G0, z0, float(e0))
        I = c - e0 ** 2 * z0 - 4 * (Gi ** 2 + 7) * math.log(e0)
        s0 = Fr(1, e0 ** 2)
        Gb = Fr(G0)
        ghi = (Gb * exp_upper(HI_EXP * s0)) ** 2
        R = float(R_real(Fr(e0), s0, Gb, ghi, Fr(abs(z0)).limit_denominator(10 ** 6)))
        good = abs(I) <= R and limit_ok(c, cp)
        ok &= good
        worst = max(worst, abs(I) / R)
        rows.append(f"(G0 {G0}, zeta0 {z0}, eta0 {e0}): I = {I:.5g}, R = {R:.5g}")
    check("remainder", ok, f"|I| <= R at 8 data and c(T) - c(T-3) passes the limit test; max |I|/R = {worst:.3f}; " + "; ".join(rows))


M11_F = Fr("1.0010119468011741555")
M11_C = Fr("-123.013983339")


def parse_m11():
    txt = open(os.path.join(HERE, "conical_attraction_output.txt"), encoding="utf-8").read()
    m = re.search(r"numeric_b: mpmath \(30 digits\) from G_0 = 1, zeta_0 = 1/5, eta_0 = 45 to 1e7: F_inf = ([-0-9.e+]+), C = ([-0-9.e+]+)", txt)
    return Fr(m.group(1)), Fr(m.group(2))


def c_link_m11():
    F11, C11 = parse_m11()
    Gi, c, cp, T = phi("real", 1.0, 0.2, 45.0)
    Cn = C_from_c(Gi, c)
    if MUT == "link-15":
        Cn = Gi * (Gi * Gi + 14 - c) / 4
    dF, dC = abs(Gi - float(F11)), abs(Cn - float(C11))
    check("link_m11", dF <= 1e-12 and dC <= 1e-8 and limit_ok(c, cp),
          f"integrator at G_0 = 1, zeta_0 = 1/5, eta_0 = 45: F_inf = {Gi:.17g} (M11 {float(F11):.17g}, diff {dF:.1e} <= 1e-12), c = {c:.9f}, "
          f"C = F (F^2 + 15 - c)/4 = {Cn:.9f} (M11 {float(C11):.9f}, diff {dC:.1e} <= 1e-8), c(T) - c(T-3) = {c - cp:.1e}")


# ---------------------------------------------------------------------------------------------------------------
# C8 certificate, C9 eta_table, C10 suff
# ---------------------------------------------------------------------------------------------------------------
def c_certificate():
    F11, C11 = parse_m11()
    r = certificate(F11, C11, 45)
    G0, z0 = Fr(1), Fr(1, 5)
    inbox = r["Ga"] <= G0 <= r["Gb"] and abs(z0) <= Fr(1, 4)
    r44 = certificate(F11, C11, 44)
    rfar = certificate(Fr(1), Fr(-10 ** 6), 45)
    ok = r["ok"] and inbox and not r44["ok"] and not r44["box"] and not rfar["ok"] and not rfar["plus"]
    check("certificate", ok,
          f"M11's pair at eta_0 = 45: certified = {r['ok']} (faces G {r['gface_a']}/{r['gface_b']}, box {r['box']}, c-faces {r['plus']}/{r['minus']}), "
          f"c* = {float(r['cstar']):.4f} in ({float(r['dn']):.2f}, {float(r['up']):.2f}), R = {float(r['R']):.3f}, (1, 1/5) in the box [{float(r['Ga']):.6f}, {float(r['Gb']):.6f}]: {inbox}; "
          f"eta_0 = 44 refused (box condition {r44['box']}); (F = 1, C = -1e6) at 45 refused (c* = {float(rfar['cstar']):.4g} > {float(rfar['up']):.2f})")


FS_167 = [Fr(1, 4), Fr(1, 2), Fr(3, 4), Fr(1), Fr(3, 2), Fr(2), Fr(3), Fr(4)]
FS_183B = [Fr(2, 10), Fr(15, 100), Fr(1, 10), Fr(7, 100), Fr(5, 100), Fr(3, 100), Fr(2, 100), Fr(1, 100), Fr(5, 1000), Fr(2, 1000), Fr(1, 1000)]
FS_183C = [Fr(x) for x in (5, 6, 8, 12, 16, 24, 32, 64, 128)]
CS_183 = sorted([0] + [s * v for v in (1, 3, 10, 30, 100, 300, 1000, 3000, 10 ** 4, 3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5, 10 ** 6, 3 * 10 ** 6, 10 ** 7, 3 * 10 ** 7, 10 ** 8) for s in (1, -1)])
ALL_F = sorted(set(FS_167 + FS_183B + FS_183C))
TABLE_C = [-10 ** 8, -10 ** 5, -3000, -100, 0, 100, 3000, 10 ** 5, 10 ** 8]
_TABLE = {}


def table():
    if not _TABLE:
        for f in ALL_F:
            for C in CS_183:
                n = eta_R(f, Fr(C))
                _TABLE[(f, C)] = (n, certificate(f, Fr(C), int(1.5 * n) + 1)["ok"] and certificate(f, Fr(C), 2 * n)["ok"]) if n else (None, False)
    return _TABLE


def c_eta_table():
    T = table()
    bad = [k for k, v in T.items() if v[0] is None or not v[1]]
    ns = [v[0] for v in T.values() if v[0]]
    n200 = sum(1 for v in ns if v <= 200)
    n1000 = sum(1 for v in ns if v <= 1000)
    print("  eta_R(F_inf, C), first integer eta_0 at which the certificate holds (F_inf > 0; F_inf < 0 is (-F_inf, -C)):")
    print("  " + f"{'F_inf':>8} " + " ".join(f"{('C=' + str(c)):>10}" for c in TABLE_C))
    for f in ALL_F:
        print("  " + f"{float(f):>8.4g} " + " ".join(f"{T[(f, c)][0] if T[(f, c)][0] else 'none':>10}" for c in TABLE_C))
    if "logdir" in OPTS:
        with open(os.path.join(OPTS["logdir"], "eta_table.csv"), "w") as fh:
            fh.write("F_inf,C,eta_R,recheck_1.5_2\n")
            for (f, C), (n, okk) in sorted(T.items()):
                fh.write(f"{float(f)},{C},{n},{okk}\n")
    check("eta_table", not bad,
          f"{len(T)} pairs (F_inf in {len(ALL_F)} values, C in {len(CS_183)} values of #183): all certified, and again at 1.5 eta_R and 2 eta_R (failures {bad[:5]}); "
          f"eta_R <= 200 for {n200}, <= 1000 for {n1000}, max eta_R = {max(ns, default=None)} at {max(T, key=lambda k: T[k][0] or 0)}")


def c_suff():
    rng = random.Random(181)
    bad_R = []
    fs = [Fr(x) for x in ("0.001", "0.01", "0.1", "0.5", "1", "2", "4", "16", "128", "1000")]
    for f in fs:
        n0 = math.isqrt(int(2000 * (1 + f * f))) + 1
        for mult in (1, 1.3, 3, 30):
            n = int(n0 * mult)
            s0 = Fr(1, n * n)
            Gb = f * (1 - Fr(3, 2) * s0)
            ghi = (Gb * exp_upper(HI_EXP * s0)) ** 2
            R = R_real(Fr(n), s0, Gb, ghi, Fr(1, 4))
            if R > A_SUFF * n * n + K1(f):
                bad_R.append((float(f), n, float(R), float(A_SUFF * n * n + K1(f))))
    bad_c, ratios = [], []
    for f in ALL_F:
        for C in CS_183:
            ns = eta_star(f, Fr(C))
            r = table()[(f, C)][0]
            for m in (1, 2, 10):
                if not certificate(f, Fr(C), ns * m)["ok"]:
                    bad_c.append((float(f), C, ns * m))
            ratios.append(ns / r)
    for _ in range(300):
        f = Fr(math.exp(rng.uniform(math.log(1e-3), math.log(300))))
        f = f.limit_denominator(10 ** 6)
        C = Fr(rng.choice([-1, 1]) * math.exp(rng.uniform(0, math.log(1e9)))).limit_denominator(10 ** 3)
        ns = eta_star(f, C)
        if not certificate(f, C, ns)["ok"]:
            bad_c.append((float(f), float(C), ns))
    check("suff", not bad_R and not bad_c,
          f"R(eta, G_b) <= 0.0225 eta^2 + K_1(f) at 10 values of f and 4 values of eta >= sqrt(2000 (1 + f^2)): violations {bad_R[:3]}; the closed-form eta_* certifies at 1, 2, 10 eta_* "
          f"for all {len(ALL_F) * len(CS_183)} grid pairs and 300 random pairs: failures {bad_c[:3]}; eta_*/eta_R between {min(ratios):.2f} and {max(ratios):.2f}")


# ---------------------------------------------------------------------------------------------------------------
# C11 realize, C12 direct_n, C13 jacobian
# ---------------------------------------------------------------------------------------------------------------
def newton_solve(f, cstar, eta0, start, model="real"):
    """(G_0, zeta_0) with Phi = (f, c*), 2-D Newton with finite-difference Jacobian on the integrator."""
    v = list(start)
    for it in range(25):
        Gi, c, _, _ = phi(model, v[0], v[1], float(eta0))
        r = np.array([Gi - f, (c - cstar) / eta0 ** 2])
        if abs(r[0]) <= 1e-14 * f and abs(c - cstar) <= 1e-9 * (1 + abs(cstar)):
            return v, it, Gi, c
        h0, h1 = 1e-7 * v[0], 1e-8
        G1, c1, _, _ = phi(model, v[0] + h0, v[1], float(eta0))
        G2, c2, _, _ = phi(model, v[0], v[1] + h1, float(eta0))
        J = np.array([[(G1 - Gi) / h0, (G2 - Gi) / h1], [(c1 - c) / eta0 ** 2 / h0, (c2 - c) / eta0 ** 2 / h1]])
        try:
            dv = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:                      # singular map: report non-convergence
            return v, 99, Gi, c
        v = [v[0] + dv[0], max(-0.3, min(0.3, v[1] + dv[1]))]
    return v, 99, Gi, c


REAL_TARGETS = [(Fr(1), Fr("-123.013983339")), (Fr(1, 2), Fr(10)), (Fr(2), Fr(-500)), (Fr(1, 4), Fr(3000)), (Fr(4), Fr(2000))]


def initial_guess(f, C, eta0):
    cs = float(c_from_C(f, C))
    s0 = 1.0 / eta0 ** 2
    w = (cs - 4 * (float(f) ** 2 + 7) * math.log(eta0)) / eta0 ** 2
    z0 = w / (1 - w / 4)
    return [float(f) * math.exp(-2 * s0), max(-0.24, min(0.24, z0))]


def c_realize():
    rows, ok = [], True
    for f, C in REAL_TARGETS:
        n = eta_R(f, C)
        cert = certificate(f, C, n)
        cs = float(cert["cstar"])
        v, it, Gi, c = newton_solve(float(f), cs, n, initial_guess(f, C, n))
        v2, it2, _, _ = newton_solve(float(f), cs, n, [v[0] * (1 + 2e-5), 0.5 * v[1] + 0.02])
        Ga, Gb = cert["Ga"], cert["Gb"]
        if MUT == "box-shift":
            s0 = Fr(1, n * n)
            Ga, Gb = Ga / (1 + 2 * s0), Gb / (1 + 2 * s0)
        inbox = float(Ga) <= v[0] <= float(Gb) and abs(v[1]) <= 0.25
        unique = abs(v2[0] - v[0]) <= 1e-9 * v[0] and abs(v2[1] - v[1]) <= 1e-9
        # signs on the faces (the sufficient conditions of the certificate, tested on the integrator itself)
        signs = []
        for Gf, s_exp in ((float(Ga), -1), (float(Gb), +1)):
            for zf in (-0.25, 0.0, 0.25):
                signs.append(np.sign(phi("real", Gf, zf, float(n))[0] - float(f)) == s_exp)
        for zf, s_exp in ((0.25, +1), (-0.25, -1)):
            for Gf in (float(Ga), 0.5 * float(Ga + Gb), float(Gb)):
                signs.append(np.sign(phi("real", Gf, zf, float(n))[1] - cs) == s_exp)
        good = it < 25 and it2 < 25 and inbox and unique and all(signs)
        ok &= good
        rows.append(f"(F {float(f):g}, C {float(C):g}) eta_R = {n}: (G_0, zeta_0) = ({v[0]:.10f}, {v[1]:.8f}) after {it} steps, in box {inbox}, "
                    f"second start -> same {unique}, face signs {sum(map(bool, signs))}/{len(signs)}")
    check("realize", ok, "Newton on the integrator at 5 targets, at eta_R of the table: " + "; ".join(rows))


def series_value(g, Finf, eta, kmax=9):
    T, nv = math.log(eta), 1.0 / eta
    tot = Finf
    for (n, j), v in g.d.items():
        if n <= kmax:
            tot += float(v) * nv ** n * T ** j
    return tot


def direct_run(G0, zeta0, eta0, eta_end, h=1e-3):
    a3, a2, a1, a0, (F, Fp, eta) = parse_a_form()
    fn = sp.lambdify((F, Fp, eta), [a3, a2, a1, a0], "math")
    s0 = 1.0 / eta0 ** 2
    y0 = 4 + zeta0
    p0 = s0 * y0 * G0
    x, _ = huge_state(G0, s0, y0)
    q0 = -x * p0 * p0
    state = {"z": (q0 - p0) / eta0 ** 2}
    A = fn(G0, p0 / eta0, eta0)
    z = state["z"]
    res0 = abs(((A[0] * z + A[1]) * z + A[2]) * z + A[3]) / (abs(A[0] * z ** 3) + abs(A[1] * z ** 2) + abs(A[2] * z) + abs(A[3]))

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

    Y = [G0, p0]
    nstep = int(round(math.log(eta_end / eta0) / h))
    hh = math.log(eta_end / eta0) / nstep
    t = 0.0
    for _ in range(nstep):
        Y = ca.rk4(rhs, t, Y, hh)
        t += hh
    return Y[0], res0


def c_direct_n():
    rows, ok = [], True
    for G0, z0, e0, ee in [(1.0, 0.2, 45.0, 200.0), (0.5, -0.2, 60.0, 200.0)]:
        Gi, c, cp, T = phi("real", G0, z0, e0)
        Cn = C_from_c(Gi, c)
        if MUT == "link-15":
            Cn = Gi * (Gi * Gi + 14 - c) / 4
        g, _ = ca.solve_series(Fr(Gi), Fr(Cn), kmax=9)
        Fser = series_value(g, Gi, ee)
        Fdir, res0 = direct_run(G0, z0, e0, ee)
        d = abs(Fdir - Fser)
        good = d <= 1e-13 and res0 <= 1e-10
        ok &= good
        rows.append(f"(G_0 {G0}, zeta_0 {z0}, eta_0 {e0}): F_inf = {Gi:.15f}, C = {Cn:.9f}; N residual at the start {res0:.1e} (<= 1e-10); "
                    f"F({ee:g}) direct {Fdir:.15f} vs series {Fser:.15f}, diff {d:.1e} (<= 1e-13)")
    check("direct_n", ok, "N = 0 integrated directly (RK4, h = 1e-3 in ln eta, F'' by Newton from the cubic of conical_global.md section 1): " + "; ".join(rows))


def c_jacobian():
    f, n = 1.0, 100
    s0 = 1.0 / n ** 2
    Ga, Gb = f * (1 - 2.5 * s0), f * (1 - 1.5 * s0)
    dets = []
    for G0 in np.linspace(Ga, Gb, 5):
        for z0 in np.linspace(-0.24, 0.24, 5):
            hG, hz = 1e-6 * G0, 1e-6
            a = phi("real", G0 + hG, z0, float(n))
            b = phi("real", G0 - hG, z0, float(n))
            c_ = phi("real", G0, z0 + hz, float(n))
            d = phi("real", G0, z0 - hz, float(n))
            J = np.array([[(a[0] - b[0]) / (2 * hG), (c_[0] - d[0]) / (2 * hz)], [(a[1] - b[1]) / (2 * hG), (c_[1] - d[1]) / (2 * hz)]])
            dets.append(np.linalg.det(J) / n ** 2)
    dets = np.array(dets)
    check("jacobian", dets.min() >= 0.8 and dets.max() <= 1.3,
          f"det d(G_inf, c)/d(G_0, zeta_0) / eta_0^2 on a 5 x 5 grid of the box at F_inf = 1, eta_0 = 100: min {dets.min():.4f}, max {dets.max():.4f} (in [0.8, 1.3]; evidence, not the proof)")


def c_deps():
    mut = ["--mutate=A-u0"] if MUT == "deps-mut" else []
    only = "n_identity,shape,ehat,theorem_a,reduction,expansion_link"
    pr = subprocess.run([sys.executable, os.path.join(HERE, "conical_attraction.py"), f"--only={only}", "--skip-num", "--no-controls"] + mut,
                        capture_output=True, text=True)
    m = re.search(r"checks: (\d+) passed, (\d+) failed", pr.stdout)
    npass, nfail = (int(m.group(1)), int(m.group(2))) if m else (0, 99)
    check("deps", pr.returncode == 0 and npass == 6 and nfail == 0, f"conical_attraction.py --only={only}: exit {pr.returncode}, {npass} passed, {nfail} failed")


CHECKS = [("planted_map", c_planted_map), ("planted_cert", c_planted_cert), ("planted_neg", c_planted_neg), ("algebra", c_algebra), ("symmetry", c_symmetry),
          ("E_bound", c_E_bound), ("E_numeric", c_E_numeric), ("f_shape", c_f_shape), ("remainder", c_remainder), ("link_m11", c_link_m11),
          ("certificate", c_certificate), ("eta_table", c_eta_table), ("suff", c_suff), ("realize", c_realize), ("direct_n", c_direct_n),
          ("jacobian", c_jacobian), ("deps", c_deps)]


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS:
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
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    failed = main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None and "skip-num" not in OPTS:
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        for name, (want, what) in MUTATIONS.items():
            args = [sys.executable, __file__, f"--mutate={name}"]
            pr = subprocess.run(args, capture_output=True, text=True)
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
