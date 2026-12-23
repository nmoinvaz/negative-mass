#!/usr/bin/env python3
"""Two more families for #217's lifetime slope at c = -1.5 (#240): a one-sided pulse whose own response has decayed before the departure is read,
and the growing mode built by the analytic route (#212's Y(rho) and its gauge transformation to data on the two rays). Uses evolve.py,
evolve_potential.py, stability.py and ../wormhole_evolution/dn.py unchanged. Design, criteria and mutations: evolve_families.md (opening section).

    evolve_families.py check [--only=G1,G2,...] [--mutate=NAME]    code checks: G1 (gauge algebra, sympy, 50 digits), G2 (ray constraint), G3 (the kernel evolves
                                                                    the analytic data as A e^{Wt}), G4 (profile), PP, PX (planted pulse series), PL, PX2 (planted mode series)
    evolve_families.py job --family=pulse|analytic --h=H --out=DIR [--pulse=P1|P2|P3]      extraction-free families: bisection of the departure sign, series
    evolve_families.py analyze --raw=DIR --mode=DIR [--mutate=time_unit|pstar_off]         A*_h orders and slopes against the mode family's, from stored jobs
    evolve_families.py xi --mode=DIR --out=DIR                                              the mode family at X = 16 against the stored X = 50 job (h = 0.01)

Units b = 1, 8 pi G = 1, D = 4, eps = -1. c = -1.5 only (at c = -1 #232 and #250: no growing mode of #212's equation to build). T is the Killing time t of the
diagonal cell, as in evolve.py. Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import json
import math
import os
import sys
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import dn                      # noqa: E402
import evolve as ev            # noqa: E402
import evolve_potential as ep  # noqa: E402
import stability as sb         # noqa: E402

SQ2 = math.sqrt(2.0)
MUT = None

C = -1.5
RC = 1.0
X = 16.0                        # rectangle side: sqrt2 X = 22.6 exceeds every departure (T up to 20.4 at the finest h); the diagonal cell's domain of dependence is the square [0, j]^2
Y0 = 2e-5                       # departure level, as the mode family
HS = (0.02, 0.01, 0.005, 0.0025)
BRACKET = dict(analytic=1e-4, pulse=3e-5)
ES_AN = [5.0 + 0.25 * k for k in range(17)]                       # A = A* -/+ 10^-e, e = 5 to 9; not fitted below 1e-7
ES_PU = [4.75 + 0.125 * k for k in range(19)]                     # e = 4.75 to 7
WIN_AN = ev.CRIT["windows"]                                        # [1e-7, 1e-5] primary, as the mode family


def win_e(pairs):
    """windows in |A - A*| from (e_lo, e_hi) pairs: [10^-e_hi, 10^-e_lo]"""
    return [(10.0 ** -b, 10.0 ** -a) for a, b in pairs]


PULSES = {     # ray, centre, width, tmin (the time from which the departure is read), windows (e pairs, the first is primary)
    "P1": dict(ray="-", xc=1.5, w=0.3, tmin=5.0, wins=win_e([(5.0, 6.0), (5.25, 6.0), (5.0, 5.75), (5.25, 5.75), (5.0, 5.5)])),
    "P2": dict(ray="+", xc=1.5, w=0.3, tmin=5.0, wins=win_e([(5.0, 6.0), (5.25, 6.0), (5.0, 5.75), (5.25, 5.75), (5.0, 5.5)])),
    "P3": dict(ray="-", xc=3.0, w=0.5, tmin=6.0, wins=win_e([(5.25, 6.0), (5.5, 6.0), (5.25, 5.75), (5.5, 5.75), (5.25, 5.5)])),
}
OWN_BAR = 0.05                  # the pulse's own response |Y(t; A*)| / Y0 on [tmin, tmin + 2] at most this ("decayed")
CLIP_MARGIN = 1.0               # a fitted point needs T >= tmin + this
ORDER_BAND = (1.75, 2.25)
TOL = dict(pulse=0.05, analytic=0.01)
W212 = ev.W212[C]


def mut(name):
    return MUT == name


# ------------------------------------------------------------------------------------------------------------------------------------------
# G1: the gauge algebra. #212's gauge (delta phi = 0, diagonal metric in (t, rho)) to the kernel's double-null gauge, as a derivation on a ring of jets
# ------------------------------------------------------------------------------------------------------------------------------------------
rho_s, W_s, c_s = sp.symbols("rho W c")
Y_s, Yx_s, N_s, Xp_s, Xm_s, E_s = sp.symbols("Y Yx N Xp Xm E")
bj = sp.symbols("b0:5")
aj = sp.symbols("a0:5")
As_s, Aps_s, Apps_s = sp.symbols("As Aps Apps")


def ring(Aexpr, m=()):
    """Everything is a function of the jets (rho, Y, Y_x, N, Xi+, Xi-, E = e^{Wt}, the jets of b(x+) and a(x-)); x = (x+ - x-)/sqrt2, t = (x+ + x-)/sqrt2, d rho/dx = A.
    #212: delta r = Y e^{Wt}, delta lambda = L e^{Wt}, delta nu = N e^{Wt}, delta phi = 0; L = (Y' - A'Y/2A)/R' (t-rho equation), N' = L' - (2Y/R)' + 2 L A'/A
    (scalar equation, phi0' = sqrt2/R^2 so A R^2 phi0' = sqrt2 A), Y'' from the master equation. The gauge vector xi+- = Xi+- E + (b(x+), a(x-)) makes
    h_{++} = h_{--} = 0: d_+ xi- = (L - N)E/2, d_- xi+ = (L - N)E/2. delta f = h_{+-}/A."""
    R = sp.sqrt(rho_s ** 2 + 1)
    Ap = sp.diff(Aexpr, rho_s)
    Rp = sp.diff(R, rho_s)
    phi0p = sp.sqrt(2) / (rho_s ** 2 + 1)
    s2 = sp.sqrt(2)
    q = 1 / R ** 4 - Ap / (Aexpr * rho_s * R ** 2) - 2 / (Aexpr * R ** 2) + W_s ** 2 / Aexpr ** 2
    sgL = -1 if "L_sign" in m else 1
    L = (Yx_s / Aexpr - sgL * Ap * Y_s / (2 * Aexpr)) / Rp
    Yxx = (2 * Aexpr / rho_s) * Yx_s + Aexpr ** 2 * q * Y_s

    def Dx0(e):
        e = sp.sympify(e)
        return sp.diff(e, rho_s) * Aexpr + sp.diff(e, Y_s) * Yx_s + sp.diff(e, Yx_s) * Yxx
    kN = sp.Rational(1, 2) if "N_coef" in m else 1
    DN = Dx0(L) - Dx0(2 * Y_s / R) + 2 * kN * Ap * L
    S0 = (L - N_s) / 2
    DXm = s2 * S0 - W_s * Xm_s
    DXp = W_s * Xp_s + s2 * S0 if "S0_sign" in m else W_s * Xp_s - s2 * S0

    def Dx(e):
        e = sp.sympify(e)
        return Dx0(e) + sp.diff(e, N_s) * DN + sp.diff(e, Xp_s) * DXp + sp.diff(e, Xm_s) * DXm

    def Dp(e):
        e = sp.sympify(e)
        return (Dx(e) + W_s * E_s * sp.diff(e, E_s)) / s2 + sum(sp.diff(e, bj[k]) * bj[k + 1] for k in range(4))

    def Dm(e):
        e = sp.sympify(e)
        return (-Dx(e) + W_s * E_s * sp.diff(e, E_s)) / s2 + sum(sp.diff(e, aj[k]) * aj[k + 1] for k in range(4))
    xp_ = Xp_s * E_s + bj[0]
    xm_ = Xm_s * E_s + aj[0]
    xix = (xp_ - xm_) / s2
    dr = E_s * Y_s + (-1 if "xi_sign" in m else 1) * xix * Aexpr * Rp
    dph = xix * Aexpr * phi0p
    hpp = Aexpr * (L - N_s) * E_s - 2 * Aexpr * Dp(xm_)
    hmm = Aexpr * (L - N_s) * E_s - 2 * Aexpr * Dm(xp_)
    hpm = -Aexpr * (N_s + L) * E_s - xp_ * Dp(Aexpr) - xm_ * Dm(Aexpr) - Aexpr * (Dp(xp_) + Dm(xm_))
    return dict(L=L, DN=DN, df=hpm / Aexpr, dr=dr, dph=dph, hpp=hpp, hmm=hmm, Dp=Dp, Dm=Dm, R=R)


def symbolic_residuals(m=()):
    """The linearized kernel equations (r_{+-}, f_{+-}, phi_{+-}, C_{++}, C_{--}; evolve_derive.py's) about the member for the transformed perturbation: the zeroth
    order (the member solves them) and the first order, with the double-null conditions h_{++} = h_{--} = 0. Closed forms with c symbolic."""
    K = -2 * c_s / sp.pi
    A = 1 + c_s * (rho_s ** 2 + 1) + K * (rho_s + (rho_s ** 2 + 1) * sp.atan(rho_s))
    B = ring(A, m)
    Dp, Dm = B["Dp"], B["Dm"]
    R = B["R"]
    psi = sp.Symbol("psi")
    Vpsi = -c_s * (2 - sp.cos(2 * psi)) - K * (sp.Rational(3, 2) * sp.sin(2 * psi) + psi * (2 - sp.cos(2 * psi)))
    V0 = Vpsi.subs(psi, sp.atan(rho_s))
    V1 = (sp.diff(Vpsi, psi) / sp.sqrt(2)).subs(psi, sp.atan(rho_s))
    V2 = (sp.diff(Vpsi, psi, 2) / 2).subs(psi, sp.atan(rho_s))
    eta = sp.Symbol("eta")
    eps = -1
    r = R + eta * B["dr"]
    fd = eta * B["df"]
    phd = eta * B["dph"]
    f0 = -sp.log(A)
    phi0 = sp.sqrt(2) * sp.atan(rho_s)
    r_p, r_m = Dp(r), Dm(r)
    emf = A * sp.exp(-fd)
    ph_p, ph_m = Dp(phi0) + Dp(phd), Dm(phi0) + Dm(phd)
    V = V0 + eta * V1 * B["dph"]
    V1f = V1 + eta * V2 * B["dph"]
    Er = Dm(r_p) + (r_p * r_m + emf / 2) / r - sp.Rational(1, 2) * V * r * emf
    Ef = Dm(Dp(f0 + fd)) + 2 * (r_p * r_m + emf / 2) / r ** 2 - eps * ph_p * ph_m
    Ep = Dm(Dp(phi0 + phd)) + (r_p * ph_m + r_m * ph_p) / r + sp.Rational(eps, 2) * emf * V1f
    Cp = Dp(r_p) + (Dp(f0) + Dp(fd)) * r_p + r / 2 * eps * ph_p ** 2
    Cm = Dm(r_m) + (Dm(f0) + Dm(fd)) * r_m + r / 2 * eps * ph_m ** 2
    out = {}
    for name, e in (("r+-", Er), ("f+-", Ef), ("phi+-", Ep), ("C++", Cp), ("C--", Cm)):
        out[name + " order 0"] = e.subs(eta, 0)
        out[name + " order 1"] = sp.diff(e, eta).subs(eta, 0)
    out["h++ (double-null)"] = B["hpp"]
    out["h-- (double-null)"] = B["hmm"]
    return out


G1_SYMS = [rho_s, W_s, c_s, Y_s, Yx_s, N_s, Xp_s, Xm_s, E_s] + list(bj) + list(aj)


def check_G1():
    import mpmath as mp
    import random
    mp.mp.dps = 50
    res = symbolic_residuals(tuple([MUT] if MUT else []))
    rnd = random.Random(1)
    worst = {}
    for k, e in res.items():
        if e == 0:
            worst[k] = 0.0
            continue
        fn = sp.lambdify(G1_SYMS, e, "mpmath")
        w = mp.mpf(0)
        for _ in range(3):
            vals = [mp.mpf(rnd.uniform(0.4, 1.8)) for _ in G1_SYMS]
            vals[2] = mp.mpf(rnd.choice([-1.5, -0.3, -1.01, -2.2]))
            w = max(w, abs(fn(*vals)))
        worst[k] = float(w)
    big = max(worst.values())
    check("G1", "the transformed #212 perturbation (Y, delta lambda, delta nu, gauge vector with h_{++} = h_{--} = 0) solves the linearized kernel equations (r_{+-}, f_{+-}, phi_{+-}, "
          "C_{++}, C_{--}, with the member's V) and the member solves them at order 0: sympy, c symbolic, 50 digits, 3 random jets at c = -1.5, -0.3, -1.01, -2.2, a(x-), b(x+) free",
          big <= 1e-40, f"max residual {big:.1e} over {len(res)} expressions (bar 1e-40); worst " + ", ".join(f"{k} {v:.0e}" for k, v in sorted(worst.items(), key=lambda kv: -kv[1])[:3]))


# ------------------------------------------------------------------------------------------------------------------------------------------
# the analytic mode on the rays
# ------------------------------------------------------------------------------------------------------------------------------------------
_NF = {}


def numeric_funcs(m=()):
    """lambdified L and D_x N with A, A', A'' passed as numbers (A is accurate near the horizon from z a(z), not from the closed form)"""
    key = tuple(m)
    if key in _NF:
        return _NF[key]
    Af = sp.Function("A")(rho_s)
    rg = ring(Af, m)

    def tosym(e):
        e = e.subs(sp.Derivative(Af, (rho_s, 3)), sp.Symbol("Appps"))
        return e.subs(sp.Derivative(Af, (rho_s, 2)), Apps_s).subs(sp.Derivative(Af, rho_s), Aps_s).subs(Af, As_s)
    base = (rho_s, As_s, Aps_s, Apps_s, W_s, Y_s, Yx_s)
    dsyms = base + (N_s, Xp_s, Xm_s, E_s, bj[0], bj[1], aj[0], aj[1])
    dfe = tosym(rg["df"])
    out = dict(L=sp.lambdify(base, tosym(rg["L"]), "numpy"), DN=sp.lambdify(base, tosym(rg["DN"]), "numpy"),
               bsolve=sp.lambdify(dsyms, sp.solve(dfe, bj[1])[0], "numpy"), asolve=sp.lambdify(dsyms, sp.solve(dfe, aj[1])[0], "numpy"))
    _NF[key] = out
    return out


class Profile:
    """#212's growing mode at c = -1.5 on the whole static region (Y = 1 at rho_c), built from stability.py's right-hand sides, and the gauge functions N and Xi+-"""

    def __init__(self, c=C, rc=RC, Xray=X, m=()):
        self.c, self.rc, self.m = c, rc, tuple(m)
        self.mem = ep.Member(c)
        self.fam = sb.Fam(c, "R2")
        fam = self.fam
        W0 = ev.W212[c]
        f = lambda w: sb.mismatch(fam, w)
        lo, hi = W0 * (1 - 1e-6), W0 * (1 + 1e-6)
        if f(lo) * f(hi) >= 0:
            raise RuntimeError("no sign change of #212's mismatch near W")
        Wr = brentq(f, lo, hi, xtol=1e-15, rtol=1e-14)
        self.W_root = Wr
        self.W = Wr * (1.1 if "W_off" in m else 1.0)
        W = self.W
        p = fam.res
        s0 = np.array([math.log(p["z0"]), 1.0, W])
        evL = lambda x, s: fam.rh + math.exp(s[0]) - rc
        evL.terminal, evL.direction = True, 1
        self.solL = solve_ivp(sb.rhs_zeta(fam, W), [0.0, 1e3], s0, method="DOP853", rtol=1e-13, atol=[1e-13, 1e-300, 1e-300], dense_output=True, events=evL)
        self.xl_end = self.solL.t[-1]
        r0 = max(p["rmax0"], p["rmaxW"] / W)
        lg = -W - fam.Vhat(r0) / (2 * W)
        s2 = np.array([r0, 1.0, fam.A(r0) / r0 + lg])
        s2[1:] /= np.hypot(s2[1], s2[2])
        evR = lambda x, s: s[0] - rc
        evR.terminal, evR.direction = True, -1
        self.solR = solve_ivp(sb.rhs_x(fam, W), [0.0, -1e3], s2, method="DOP853", rtol=1e-13, atol=[1e-13, 1e-300, 1e-300], dense_output=True, events=evR)
        self.xr_end = self.solR.t[-1]
        yl, yr = self.solL.sol(self.xl_end), self.solR.sol(self.xr_end)
        self.sl, self.sr = 1.0 / yl[1], 1.0 / yr[1]
        self.mismatch = abs(yl[2] / yl[1] - yr[2] / yr[1]) / abs(yl[2] / yl[1])
        self.nf = numeric_funcs(m)
        self.xmax = Xray / SQ2 + 1.0
        self.passes()

    def geom(self, z, r):
        A = z * self.mem.a_over_z(z)
        return A, self.mem.Ap(r), 2 * self.c + 2 * self.mem.K * (np.arctan(r) + r / (1 + r * r))

    def Yf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        z = np.empty_like(x)
        r = np.empty_like(x)
        Yv = np.empty_like(x)
        Yxv = np.empty_like(x)
        mk = x <= 0
        if mk.any():
            s = self.solL.sol(x[mk] + self.xl_end)
            z[mk], Yv[mk], Yxv[mk] = np.exp(s[0]), s[1] * self.sl, s[2] * self.sl
            r[mk] = self.fam.rh + z[mk]
        if (~mk).any():
            s = self.solR.sol(x[~mk] + self.xr_end)
            r[~mk], Yv[~mk], Yxv[~mk] = s[0], s[1] * self.sr, s[2] * self.sr
            z[~mk] = r[~mk] - self.fam.rh
        return z, r, Yv, Yxv

    def fields(self, x):
        z, r, Yv, Yxv = self.Yf(x)
        A, Ap, App = self.geom(z, r)
        return dict(z=z, r=r, A=A, Ap=Ap, App=App, Y=Yv, Yx=Yxv, L=self.nf["L"](r, A, Ap, App, self.W, Yv, Yxv), DN=self.nf["DN"](r, A, Ap, App, self.W, Yv, Yxv))

    def passes(self):
        W = self.W
        xs, xe = -self.xmax, self.xmax
        self.solN = solve_ivp(lambda x, y: [self.fields(np.array([x]))["DN"][0]], [xe, xs], [0.0], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        Nf = lambda x: self.solN.sol(x)[0]
        f = self.fields(np.array([xs]))
        A1 = 2 * self.mem.kappa
        n1 = f["DN"][0] / (W - A1)
        n0 = Nf(np.array([xs]))[0] - n1
        s1, s0 = (f["L"][0] - n1) / 2, -n0 / 2
        xim0 = SQ2 * s1 / (2 * W - A1) + SQ2 * s0 / W

        def fXm(x, y):
            return [SQ2 * (self.fields(np.array([x]))["L"][0] - Nf(x)) / 2 - W * y[0]]
        self.solXm = solve_ivp(fXm, [xs, xe], [xim0], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        sgn = 1.0 if mut("S0_sign") else -1.0
        xip0 = SQ2 * (self.fields(np.array([xe]))["L"][0] / 2) / (2 * W)

        def fXp(x, y):
            return [W * y[0] + sgn * SQ2 * (self.fields(np.array([x]))["L"][0] - Nf(x)) / 2]
        self.solXp = solve_ivp(fXp, [xe, xs], [xip0], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)

    def rays(self, h, Nn):
        """delta-hat on the two rays, (3, Nn + 1) each (rows delta r, delta f = 0, delta phi), in the kernel's gauge, Y = 1 at the corner. The gauge functions b(x+), a(x-) are
        the solutions of delta f = 0 on the rays (RK4 on the grid of h/2) with b(0) = a(0) = 0 and b'(0) = a'(0) = u."""
        W = self.W
        sf = np.arange(0, 2 * Nn + 1) * h / 2.0
        raw = {}
        for ray in ("+", "-"):
            x = sf / SQ2 if ray == "+" else -sf / SQ2
            d = self.fields(x)
            d.update(x=x, N=self.solN.sol(x)[0], Xp=self.solXp.sol(x)[0], Xm=self.solXm.sol(x)[0], E=np.exp(W * sf / SQ2))
            raw[ray] = d
        nf = self.nf

        def args(d, i, b0, b1, a0, a1):
            return (d["r"][i], d["A"][i], d["Ap"][i], d["App"][i], W, d["Y"][i], d["Yx"][i], d["N"][i], d["Xp"][i], d["Xm"][i], d["E"][i], b0, b1, a0, a1)
        c0 = raw["+"]
        g = lambda u: nf["bsolve"](*args(c0, 0, 0.0, 0.0, 0.0, u)) - u
        g0 = g(0.0)
        u = -g0 / (g(1.0) - g0)
        self.u = float(u)
        sg = -1.0 if mut("xi_sign") else 1.0
        out = {}
        for ray in ("+", "-"):
            d = raw[ray]
            if ray == "+":
                fn = lambda i, y: nf["bsolve"](*args(d, i, y, 0.0, 0.0, u))
            else:
                fn = lambda i, y: nf["asolve"](*args(d, i, 0.0, u, y, 0.0))
            y = np.zeros(Nn + 1)
            for k in range(Nn):
                i = 2 * k
                k1 = fn(i, y[k])
                k2 = fn(i + 1, y[k] + 0.5 * h * k1)
                k3 = fn(i + 1, y[k] + 0.5 * h * k2)
                k4 = fn(i + 2, y[k] + h * k3)
                y[k + 1] = y[k] + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            E, r, A = d["E"][::2], d["r"][::2], d["A"][::2]
            xiP = d["Xp"][::2] * E + (y if ray == "+" else 0.0)
            xiM = d["Xm"][::2] * E + (y if ray == "-" else 0.0)
            xix = (xiP - xiM) / SQ2
            out[ray] = np.array([d["Y"][::2] * E + sg * xix * A * r / np.sqrt(r * r + 1), np.zeros(Nn + 1), xix * A * SQ2 / (r * r + 1)])
        return out["+"], out["-"]


# ------------------------------------------------------------------------------------------------------------------------------------------
# families: data, departure runs
# ------------------------------------------------------------------------------------------------------------------------------------------
_TR = {}
_tr0 = ev.tortoise_rho


def _tr_cached(mem, rho_c, xs):
    k = (mem.c, rho_c, np.asarray(xs).tobytes())
    if k not in _TR:
        _TR[k] = _tr0(mem, rho_c, xs)
    return _TR[k]


ev.tortoise_rho = _tr_cached     # the same function, with its results kept (the member's rays are rebuilt for every amplitude)


def analytic_run(h, X=X, Wm=None):
    mem = ep.Member(C)
    N = int(round(X / h))
    P = Profile(C, RC, X, m=((MUT,) if MUT in ("L_sign", "N_coef", "xi_sign", "S0_sign", "W_off") else ()))
    dR, dL = P.rays(h, N)
    ds = ev.member_rays(mem, RC, N, h)
    par, st = ev.params(mem), ev.Static(mem, RC, N, h)

    def run(A):
        d = dn.Data(2, [-1.0], N, h, ds.Sp + A * dR, ds.Sm + A * dL, name="analytic")
        dp = ev.evolve_dep(d, par, st, Y0=Y0)["dep"]
        return dict(A=A, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"])
    return run, P, dict(W=P.W, W_root=P.W_root, mismatch=P.mismatch, u=P.u, maxd_R=np.abs(dR).max(axis=1).tolist(), maxd_L=np.abs(dL).max(axis=1).tolist())


def pulse_run(h, pl, X=X):
    mem = ep.Member(C)
    N = int(round(X / h))
    par, st = ev.params(mem), ev.Static(mem, RC, N, h)

    def run(A, record=False, tend=None):
        d = ev.member_rays(mem, RC, N, h, pulse=dict(A=A, ray=pl["ray"], xc=pl["xc"], w=pl["w"]))
        if record:
            return ev.evolve_dep(d, par, st, Y0=1e9, stop=False, record=True, tend=tend)
        dp = ev.evolve_dep(d, par, st, Y0=Y0, tmin=pl["tmin"])["dep"]
        return dict(A=A, fate=0 if dp is None else dp["sign"], T=None if dp is None else dp["T"])
    return run


def own_response(run, ps, pl):
    """the pulse's own response at the tuned amplitude: |Y(t; A*)| / Y0 on the diagonal. peak: its maximum; t_d: the first time after the peak at which it is below OWN_BAR;
    at_tmin: its maximum on [tmin, tmin + 2] (the check D1: <= OWN_BAR)."""
    r = run(ps, record=True, tend=pl["tmin"] + 2.5)
    t, Y = r["rec"]["t"], np.abs(r["rec"]["Y"]) / Y0
    m = np.isfinite(t)
    t, Y = t[m], Y[m]
    ip = int(np.argmax(Y))
    after = np.where((t > t[ip]) & (Y < OWN_BAR))[0]
    w = (t >= pl["tmin"]) & (t <= pl["tmin"] + 2.0)
    return dict(peak=float(Y[ip]), t_peak=float(t[ip]), t_d=None if len(after) == 0 else float(t[after[0]]), at_tmin=float(Y[w].max()), at_tmin_value=float(Y[w][0]))


def job(family, h, out, pulse="P1", bracket=None, Xr=None):
    Xr = Xr or X
    os.makedirs(out, exist_ok=True)
    sink = ev.Sink(os.path.join(out, "points.jsonl"))
    t0 = time.time()
    summ = dict(family=family, c=C, h=h, X=Xr, rho_c=RC, N=int(round(Xr / h)), Y0=Y0, mutation=MUT, bracket=bracket)
    try:
        if family == "analytic":
            run, P, info = analytic_run(h, Xr)
            summ["profile"] = info
            br, es = bracket or BRACKET["analytic"], ES_AN
        else:
            pl = PULSES[pulse]
            summ.update(pulse=pulse, **{k: pl[k] for k in ("ray", "xc", "w", "tmin")})
            run = pulse_run(h, pl, Xr)
            br, es = bracket or BRACKET["pulse"], ES_PU
        lo, hi, fl, k = ev.bisect(run, -br, br, ev.CRIT["bisect_tol"], sink)
        summ.update(lo=lo, hi=hi, fate_lo=fl, bisect_runs=k, bisect_secs=round(time.time() - t0, 1))
        json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
        ps = 0.5 * (lo + hi)
        if family == "pulse":
            summ["own"] = own_response(run, ps, pl)
            json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
        ev.series(run, ps, es, sink)
        summ["status"] = "done"
    except Exception as e:
        import traceback
        traceback.print_exc()
        summ["status"] = "failed: " + repr(e)
    summ["secs"] = round(time.time() - t0, 1)
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)
    return summ["status"] == "done"


# ------------------------------------------------------------------------------------------------------------------------------------------
# checks
# ------------------------------------------------------------------------------------------------------------------------------------------
results = []


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    results.append((cid, ok))
    print(f"[{'SKIP' if ok is None else ('pass' if ok else 'FAIL')}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


G4_W, G4_MISMATCH = 1e-9, 1e-9


def check_G4():
    P = Profile(C, RC, 8.0, m=((MUT,) if MUT in ("L_sign", "N_coef", "xi_sign", "S0_sign", "W_off") else ()))
    dW = abs(P.W / W212 - 1)
    check("G4", "the profile: the root of stability.py's mismatch near #212's W is #212's W (relative <= 1e-9), and the horizon-regular and the decaying solutions join at rho_c with the "
          "same Y'/Y (relative <= 1e-9)", dW <= G4_W and P.mismatch <= G4_MISMATCH, f"W = {P.W:.13f} (#212: {W212:.10f}, relative {dW:.1e}); mismatch {P.mismatch:.1e}")


G2_BAR = 1e-4


def check_G2():
    h, Xr = 0.002, 12.0
    Nn = int(round(Xr / h))
    P = Profile(C, RC, Xr, m=((MUT,) if MUT in ("L_sign", "N_coef", "xi_sign", "S0_sign", "W_off") else ()))
    dR, dL = P.rays(h, Nn)
    mem = P.mem

    def cres(d, sgn):
        s = np.arange(Nn + 1) * h
        rho, A, f = _tr_cached(mem, RC, sgn * s / SQ2)
        R = mem.R(rho)
        phis = sgn * (SQ2 / (rho ** 2 + 1)) * A / SQ2
        fs = np.gradient(-np.log(A), h, edge_order=2)
        dr, dph = d[0], d[2]
        drs = np.gradient(dr, h, edge_order=2)
        drss = np.gradient(drs, h, edge_order=2)
        dphs = np.gradient(dph, h, edge_order=2)
        res = drss + fs * drs - 0.5 * dr * phis ** 2 - R * phis * dphs
        sc = np.abs(drss).max() + np.abs(fs * drs).max() + np.abs(R * phis * dphs).max()
        return float(np.abs(res[5:-5]).max() / sc)
    a, b = cres(dR, +1), cres(dL, -1)
    check("G2", "the constraint C_{++} linearized about the member, with delta f = 0, holds along the + ray of the analytic data (and C_{--} along the - ray): residual relative to the "
          "largest term, second-order differences at h = 0.002", max(a, b) <= G2_BAR, f"{a:.1e}, {b:.1e} (bar {G2_BAR:g})")


G3_BAR = 1e-3


def check_G3():
    h, Xr, A = 0.01, 16.0, 1e-4
    Nn = int(round(Xr / h))
    mem = ep.Member(C)
    P = Profile(C, RC, Xr, m=((MUT,) if MUT in ("L_sign", "N_coef", "xi_sign", "S0_sign", "W_off") else ()))
    dR, dL = P.rays(h, Nn)
    ds = ev.member_rays(mem, RC, Nn, h)
    st, par = ev.Static(mem, RC, Nn, h), ev.params(mem)
    recs = []
    for s in (+1, -1):
        d = dn.Data(2, [-1.0], Nn, h, ds.Sp + s * A * dR, ds.Sm + s * A * dL, name="g3")
        recs.append(ev.evolve_dep(d, par, st, Y0=1e9, stop=False, record=True, tend=10.0)["rec"])
    t = recs[0]["t"]
    m = np.isfinite(t) & (t <= 10.0)
    odd = 0.5 * (recs[0]["Y"] - recs[1]["Y"])[m]
    pred = A * np.exp(W212 * t[m])
    dev = float(np.max(np.abs(odd / pred - 1)))
    check("G3", "the double-null code evolves the analytic data as #212 says: the odd part of Y(t) on the diagonal for A = +-1e-4 equals A e^{W t} Y(rho_c) for t <= 10 (h = 0.01, "
          "X = 16, W = #212's); the odd part removes the truncation seed", dev <= G3_BAR, f"max relative deviation {dev:.1e} (bar {G3_BAR:g}); at t = 10: {odd[-1] / pred[-1] - 1:+.1e}")


# planted pulse series ---------------------------------------------------------------------------------------------------------------------
def planted_pulse_oracle(h, tmin, seed, own_slow=1.0):
    """run(A) of a synthetic threshold with the structure seen in the pulse's departure: Y(t) = s(A) [mu |A - Ac| + f_side] e^{W t} + A g(t) on the rows t_j = (2j+1)h/sqrt2,
    first row t >= tmin with |Y| >= Y0; fate = sign(Y). f_side is the floor amplitude of each side (the seed A cannot tune), g the pulse's own response (a damped oscillation).
    Parameters are drawn from the ranges of the development runs (h = 0.01, 0.005). Returns run, Ac (the planted threshold)."""
    rng = np.random.default_rng(seed)
    mu = rng.uniform(0.05, 0.10)
    fl = {-1: rng.uniform(0.3e-9, 1.0e-9), 1: rng.uniform(2e-9, 6e-9)}
    Ac = rng.uniform(2e-6, 1e-5)
    peak = rng.uniform(0.08, 0.3)
    gam = rng.uniform(0.4, 0.7) / own_slow
    om = rng.uniform(1.0, 3.0)
    ph = rng.uniform(0, 2 * math.pi)
    G = peak * Y0 / Ac
    J = int(30.0 / (SQ2 * h))
    t = (2 * np.arange(J) + 1) * h / SQ2
    g = G * np.exp(-gam * np.maximum(t - 1.0, 0.0)) * np.cos(om * t + ph)
    ok = t >= tmin

    def run(A):
        d = A - Ac
        sg = 1.0 if d >= 0 else -1.0
        side = 1 if d >= 0 else -1
        Y = sg * (mu * abs(d) + fl[side]) * np.exp(W212 * t) + A * g
        hit = np.where(ok & (np.abs(Y) >= Y0))[0]
        if len(hit) == 0:
            return dict(A=A, fate=0, T=None)
        j = hit[0]
        return dict(A=A, fate=1 if Y[j] > 0 else -1, T=float(t[j]))
    return run, Ac


def check_planted_pulse():
    """PP: planted pulse series through the same bisect, series, fit_set and the same window rule; pass: A* recovered to 3e-14, the primary slope within 2.5 % of 1/W
    in at least 36 of 40 seeds, the comparison with the mode family's slope (5 %) passes in at least 36 of 40. PX: the time unit scaled by sqrt2 is rejected in 40 of 40.
    PS: the same oracle with the own response decaying six times slower (not decayed by tmin) must fail PP's slope rule in at least 20 of 40 seeds (the rule can fail)."""
    pl = PULSES["P1"]
    h = 0.005
    seeds = range(1, 41)
    cp = ok_s = ok_c = rej = slow_bad = 0
    errs = []
    for sd in seeds:
        for variant in ("true", "sqrt2", "slow"):
            run, Ac = planted_pulse_oracle(h, pl["tmin"], sd, own_slow=6.0 if variant == "slow" else 1.0)
            lo, hi, fl, k = ev.bisect(run, -BRACKET["pulse"], BRACKET["pulse"], ev.CRIT["bisect_tol"])
            ps = 0.5 * (lo + hi) + (3e-8 if MUT == "pstar_off" else 0.0)
            rows = ev.series(run, ps, ES_PU)
            sc = SQ2 if (variant == "sqrt2" or MUT == "time_unit") else 1.0
            rows = [dict(r, T=None if r["T"] is None else r["T"] * sc) for r in rows if r["T"] is not None and r["T"] >= pl["tmin"] + CLIP_MARGIN]
            allf, prim, env = ev.fit_set(rows, ps, fl, pl["wins"])
            rel = prim["slope"] * W212 - 1.0
            if variant == "true":
                cp += abs(ps - Ac) <= 3e-14
                ok_s += abs(rel) <= 0.025
                ok_c += abs(prim["slope"] / (1.0 / W212) - 1) <= TOL["pulse"]
                errs.append(rel)
            elif variant == "sqrt2":
                rej += abs(prim["slope"] / (1.0 / W212) - 1) > TOL["pulse"]
            else:
                slow_bad += abs(rel) > 0.025
    m = len(list(seeds))
    check("PP", "planted pulse series (own response, two floors, row quantization; ranges of the development runs) through bisect, series, fit_set and the window rule: A* recovered to 3e-14, "
          "primary slope within 2.5 % of 1/W and within the 5 % comparison", cp == m and ok_s >= 0.9 * m and ok_c >= 0.9 * m,
          f"A* recovered {cp} of {m}; within 2.5 %: {ok_s} of {m}; within 5 %: {ok_c} of {m}; mean error {np.mean(errs):+.1e}, max |error| {np.max(np.abs(errs)):.1e}")
    check("PX", "the same planted pulse series with the time unit scaled by sqrt2 fails the 5 % comparison in every seed", rej == m, f"{rej} of {m}")
    check("PS", "the same planted series with the own response decaying six times slower (undecayed at tmin) fails the 2.5 % slope rule in at least half of the seeds: the rule can fail",
          slow_bad >= m // 2, f"{slow_bad} of {m}")


def check_planted_mode():
    ev.MUT = MUT if MUT in ("pstar_off", "time_unit") else None
    ev.results.clear()
    ev.check_planted()
    for cid, ok in ev.results:
        results.append((cid + "(mode window)", ok))
    ev.MUT = None


QUICK = dict(G1=check_G1, G4=check_G4, G2=check_G2, G3=check_G3, PP=check_planted_pulse, PL=check_planted_mode)

MUTATIONS = {   # name: the checks that must fire in `check`; computed in the development runs (negative-mass-raw I240-negative-mass-sprite2/dev/check_dev_*.log) before they were declared
    "L_sign": ["G1", "G2", "G3"],       # the sign of the A'Y/2A term of delta lambda
    "N_coef": ["G1", "G2", "G3"],       # the coefficient of the 2 L A'/A term of delta nu'
    "xi_sign": ["G1", "G2", "G3"],      # the sign of the gauge shift of delta r
    "S0_sign": ["G1", "G2", "G3"],      # the sign of the source of Xi+
    "W_off": ["G3", "G4"],              # the profile built with W 10 % off (the master equation solved for the wrong rate)
    "time_unit": ["PL", "PP", "PX"],    # T scaled by sqrt2 in the fits (also fails FS in `analyze`)
    "pstar_off": ["PL", "PP"],          # A* shifted by 3e-8 in the fits
}


# ------------------------------------------------------------------------------------------------------------------------------------------
# analysis of stored jobs
# ------------------------------------------------------------------------------------------------------------------------------------------
def load(raw):
    jobs = {}
    if not os.path.isdir(raw):
        return jobs
    for name in sorted(os.listdir(raw)):
        p = os.path.join(raw, name)
        if os.path.isfile(os.path.join(p, "summary.json")):
            s = json.load(open(os.path.join(p, "summary.json")))
            if s.get("family") not in ("pulse", "analytic"):
                continue
            pts = [json.loads(x) for x in open(os.path.join(p, "points.jsonl"))] if os.path.exists(os.path.join(p, "points.jsonl")) else []
            key = (s.get("pulse") if s.get("family") == "pulse" else "AN", s["h"])
            jobs[key] = dict(s, pts=pts)
    return jobs


def fits_of(j, kind):
    """(ps, prim, env, rows used, clipped) of a stored family job; the family's T is scaled by sqrt2 under the time-unit mutation, A* shifted under pstar_off"""
    ps = 0.5 * (j["lo"] + j["hi"]) + (3e-8 if MUT == "pstar_off" else 0.0)
    sc = SQ2 if MUT == "time_unit" else 1.0
    rows = [dict(p, T=None if p["T"] is None else p["T"] * sc) for p in j["pts"] if p.get("phase") == "series"]
    clipped = 0
    wins = WIN_AN
    if kind == "pulse":
        wins = PULSES[j["pulse"]]["wins"]
        tm = j["tmin"] * sc
        keep = []
        for r in rows:
            if r["T"] is not None and r["T"] < tm + CLIP_MARGIN * sc:
                clipped += (wins[0][0] * (1 - 1e-6) <= abs(r["A"] - ps) <= wins[0][1] * (1 + 1e-6))
                continue
            keep.append(r)
        rows = keep
    allf, prim, env = ev.fit_set(rows, ps, j["fate_lo"], wins)
    return ps, prim, env, rows, clipped, allf


def mode_ref(rawmode):
    out = {}
    for (c, h), j in ev.load_jobs(rawmode).items():
        if c != C or not str(j.get("status", "")).startswith("done"):
            continue
        ps = 0.5 * (j["lo"] + j["hi"])
        rows = [p for p in j["pts"] if p.get("phase") == "series"]
        allf, prim, env = ev.fit_set(rows, ps, j["fate_lo"])
        out[h] = dict(ps=ps, prim=prim, env=env)
    return out


def analyze(raw, rawmode):
    ev.MUT = "pstar_off" if MUT == "pstar_off" else None
    jobs = load(raw)
    ref = mode_ref(rawmode)
    print(f"{len(jobs)} family jobs in {raw}; mode family (#217) at h = {sorted(ref, reverse=True)} from {rawmode}; mutation {MUT}")
    for h in sorted(ref, reverse=True):
        r = ref[h]
        print(f"  mode family, h = {h:g}: A*_h = {r['ps']:.6e}; primary slope {r['prim']['slope']:.5f} +- {r['prim']['se']:.5f} (n = {r['prim']['n']}); 1/W = {1 / W212:.5f}; spread [{r['env'][0]:.5f}, {r['env'][1]:.5f}]")
    fam_keys = [("P1", "pulse"), ("P2", "pulse"), ("P3", "pulse"), ("AN", "analytic")]
    for fk, kind in fam_keys:
        hs = sorted([h for (k, h) in jobs if k == fk and str(jobs[(k, h)].get("status", "")).startswith("done")], reverse=True)
        if not hs:
            continue
        name = {"AN": "analytic mode", "P1": "pulse P1 (- ray, centre 1.5, width 0.3)", "P2": "pulse P2 (+ ray, centre 1.5, width 0.3)", "P3": "pulse P3 (- ray, centre 3, width 0.5)"}[fk]
        S = {}
        for h in hs:
            j = jobs[(fk, h)]
            ps, prim, env, rows, clipped, allf = fits_of(j, kind)
            S[h] = dict(ps=ps, prim=prim, env=env, clipped=clipped, allf=allf, rows=rows, j=j)
            m = ref.get(h)
            rel = None if m is None else prim["slope"] / m["prim"]["slope"] - 1
            relW = prim["slope"] * W212 - 1
            fl = {s: ev.floor_of(rows, ps, j["fate_lo"], prim["slope"], (PULSES[fk]["wins"] if kind == "pulse" else WIN_AN)[0], s) for s in (-1, 1)}
            own = j.get("own")
            print(f"  {name}, h = {h:g}: A*_h = {ps:.6e} ({j['bisect_runs']} runs, {j['secs']:.0f} s); primary slope {prim['slope']:.5f} +- {prim['se']:.5f} (n = {prim['n']}), "
                  f"relative to 1/W {relW:+.2e}" + ("" if m is None else f", to the mode family's {m['prim']['slope']:.5f}: {rel:+.2e}") + f"; fit spread [{env[0]:.5f}, {env[1]:.5f}]"
                  + (f", mode family's slope inside: {env[0] <= m['prim']['slope'] <= env[1]}" if m else "") + f"; floor |A - A*| {ev.fmtf(fl[-1])}, {ev.fmtf(fl[1])}"
                  + (f"; own response: peak {own['peak']:.3f} Y0 at t = {own['t_peak']:.1f}, below {OWN_BAR} Y0 from t = {own['t_d']}, max on [tmin, tmin + 2] {own['at_tmin']:.3f}" if own else "")
                  + (f"; points below tmin + {CLIP_MARGIN:g} inside the primary window: {S[h]['clipped']}" if kind == "pulse" else ""))
            if kind == "pulse":
                check(f"D1[{fk}, h = {h:g}]", f"the pulse's own response is decayed when the departure is read: |Y(t; A*_h)| / Y0 <= {OWN_BAR} on [tmin, tmin + 2] = [{j['tmin']:g}, {j['tmin'] + 2:g}]",
                      own["at_tmin"] <= OWN_BAR, f"{own['at_tmin']:.3f}" if own else "")
                check(f"FC[{fk}, h = {h:g}]", "no point of the primary window has T below tmin + 1 (the departure is read, not clipped by tmin)", S[h]["clipped"] == 0, f"{S[h]['clipped']} points")
        # A*_h order
        if len(hs) >= 4 and fk in ("P1", "AN"):
            a = [S[h]["ps"] for h in hs]
            o = [math.log2(a[i] / a[i + 1]) for i in range(len(a) - 1)]
            rich = a[-1] + (a[-1] - a[-2]) / 3.0
            ok = all(ORDER_BAND[0] <= x <= ORDER_BAND[1] for x in o)
            check(f"FA8[{fk}]", f"A*_h of the {name} converges at second order in h (successive orders within {list(ORDER_BAND)})", ok,
                  f"h {hs}: " + ", ".join(f"{x:.5e}" for x in a) + "; orders " + ", ".join(f"{x:.3f}" for x in o) + f"; Richardson (order 2) A* = {rich:+.2e}")
        elif len(hs) >= 2:
            a = [S[h]["ps"] for h in hs]
            print(f"    {name}: A*_h ratios " + ", ".join(f"{a[i] / a[i + 1]:.3f}" for i in range(len(a) - 1)) + f" over h = {hs}")
        # slope against the mode family's
        fin = [h for h in hs if h in ref][-2:] if len(hs) >= 2 else []
        tol = TOL[kind]
        if fk in ("P1", "AN") and len(fin) == 2:
            dev = [S[h]["prim"]["slope"] / ref[h]["prim"]["slope"] - 1 for h in fin]
            check(f"FS[{fk}]", f"the lifetime slope of the {name} is within {tol:.0%} of the mode family's at the two finest h ({fin[0]:g}, {fin[1]:g})", all(abs(d) <= tol for d in dev),
                  "relative differences " + ", ".join(f"{d:+.2e}" for d in dev) + "; slopes " + ", ".join(f"{S[h]['prim']['slope']:.5f}" for h in fin) + " against " + ", ".join(f"{ref[h]['prim']['slope']:.5f}" for h in fin))
        elif len(fin) == 2:
            dev = [S[h]["prim"]["slope"] / ref[h]["prim"]["slope"] - 1 for h in fin]
            print(f"    {name}: slope against the mode family's at h = {fin}: " + ", ".join(f"{d:+.2e}" for d in dev) + " (reported)")


def xi(rawmode, out):
    """the mode family at c = -1.5, h = 0.01 with X = 16 (the extraction rectangle X + 25 = 41), against the stored job (X = 50): the diagonal cell's domain of dependence does not
    reach the boundary, so A*_h and every T must agree"""
    ok = ev.job(C, 0.01, out, X=X, rc=RC)
    a = json.load(open(os.path.join(out, "summary.json")))
    b = json.load(open(os.path.join(rawmode, "c-1.5_h0.01", "summary.json")))
    pa = [json.loads(x) for x in open(os.path.join(out, "points.jsonl"))]
    pb = [json.loads(x) for x in open(os.path.join(rawmode, "c-1.5_h0.01", "points.jsonl"))]
    same = (a["lo"] == b["lo"] and a["hi"] == b["hi"] and len(pa) == len(pb) and all(x["T"] == y["T"] and x["fate"] == y["fate"] and x["A"] == y["A"] for x, y in zip(pa, pb)))
    check("XI", "the mode family at X = 16 equals the stored X = 50 job (c = -1.5, h = 0.01): A*_h and the 91 points, bit for bit", ok and same,
          f"A*_h {0.5 * (a['lo'] + a['hi']):.15e} against {0.5 * (b['lo'] + b['hi']):.15e}; {len(pa)} points")


def main():
    global MUT
    args = sys.argv[1:]
    kw = {a.split("=", 1)[0][2:]: a.split("=", 1)[1] for a in args if a.startswith("--") and "=" in a}
    cmd = args[0]
    MUT = kw.get("mutate")
    only = kw["only"].split(",") if "only" in kw else None
    if cmd == "check":
        for cid, fn in QUICK.items():
            if only is None or cid in only:
                t0 = time.time()
                try:
                    fn()
                except Exception as e:
                    check(cid, "raised", False, repr(e)[:200])
                print(f"    ({cid}: {time.time() - t0:.1f} s)", flush=True)
        bad = [cid for cid, ok in results if ok is False]
        print(f"\n{len(results)} checks, {sum(1 for _, ok in results if ok)} pass, {len(bad)} fail: {bad}; mutation {MUT}")
        if MUT is not None and MUT in MUTATIONS:
            fired = sorted({cid.split('[')[0].split('(')[0] for cid in bad})
            decl = sorted(MUTATIONS[MUT])
            print(f"mutation {MUT}: fired {fired}, declared {decl}: {'equal' if fired == decl else 'DIFFERENT'}")
        sys.exit(1 if bad else 0)
    if cmd == "job":
        ok = job(kw["family"], float(kw["h"]), kw["out"], kw.get("pulse", "P1"), float(kw["bracket"]) if "bracket" in kw else None, float(kw["X"]) if "X" in kw else None)
        sys.exit(0 if ok else 1)
    if cmd == "analyze":
        analyze(kw["raw"], kw["mode"])
        bad = [cid for cid, ok in results if ok is False]
        print(f"\n{len(results)} criteria, {sum(1 for _, ok in results if ok)} met, {len(bad)} not met: {bad}; mutation {MUT}")
        sys.exit(1 if bad else 0)
    if cmd == "xi":
        xi(kw["mode"], kw["out"])
        sys.exit(0 if all(ok for _, ok in results) else 1)
    sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
