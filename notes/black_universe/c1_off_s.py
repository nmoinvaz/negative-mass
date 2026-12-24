#!/usr/bin/env python3
"""c1 from one point of a slice that misses the bifurcation sphere (#303).

#259's first integral Theta_gen lives on V + U = 0. Here its covariant form is found,

    Phi = r (V F_V - 1) dr + r (V dr_V + U dr_U) + eps r^2 V phi_V dphi + r V r_V dF,        Pi = -V U, eps = -1,

and shown (sympy) to satisfy d_V Phi = d_U Phi = 0 on every solution of the linearized double-null system (three evolution equations, both constraints), so
c1 = -Phi at any point. On the slice V + U = 2 w (V = w + s, U = w - s) the dr term is r (s dr' + w n), dr' = d_s dr, n = (d_V + d_U) dr: the w n term is the
normal-derivative term that #259's Theta lacks. In #232's chart (V, U) = (e^{b p}, -Q(sigma)):

    Phi = (r/b) [dr_p + f_p dr + r_p df + eps r phi_p dphi] + r (Q/Q') dr_sigma,     Q/Q' = -tanh(b (sigma* - sigma))/b.

    c1_off_s.py derive [--mutate=NAME]                       sympy checks (S-series)
    c1_off_s.py march CLASS [--cache=DIR] [--h=0.01,..]      #232's solver on a class, readings at the lattice -> DIR/CLASS_h.npz  (CLASS: L G R A0 A1R A1L mode)
    c1_off_s.py check [--only=K0,..] [--mutate=NAME] [--cache=DIR]   numerical checks (K, P, C series) from the caches; exit 1 when one fails
    c1_off_s.py table [--cache=DIR]                          the numbers of the note
    c1_off_s.py mutations DIR                                fired sets of the stored logs DIR/mutd_<name>.log, DIR/mut_<name>.log against the declared ones

Reads horizon_sector.py, linear.py, static_c1.py (read-only imports). Python: ~/venv/bin/python, one thread.
"""
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
import linear as lin  # noqa: E402
import static_c1 as sc  # noqa: E402
sys.argv = _ARGV

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
CACHE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--cache=")),
             os.path.expanduser("~/out303/raw/I303-negative-mass-sprite2/cache"))
HOPT = next((tuple(float(x) for x in a.split("=", 1)[1].split(",")) for a in sys.argv[1:] if a.startswith("--h=")), None)

# mutation -> checks that must fire; the sets were computed in the development runs (raw folder `dev/`) and declared in the design before the runs of record.
MUT_D = {
    "s_alpha": ["S1", "S2", "S4"],    # alpha = r V F_V (the -r of a dropped)
    "s_gam": ["S1", "S2"],            # sign of the dphi coefficient
    "s_zeta": ["S1", "S2"],           # dF coefficient dropped
    "s_noN": ["S1", "S2", "S4"],      # r (V dr_V + U dr_U) replaced by r s (dr_V - dr_U): the normal-derivative term dropped
    "s_gsign": ["S2"],                # sign of the xi', eta' terms in dF of the pure-gauge solution
    "s_tanh": ["S3"],                 # sign of the Q/Q' term of the chart form
}
MUT_N = {
    "n_noN": ["K1", "K2", "K4", "P1", "P2", "P3", "P4"],             # the control of the issue applied to the main functional
    "n_noF": ["K1", "K2", "K4", "P1", "P2", "P3", "P4"],
    "n_nophi": ["K1", "K2", "K4", "P1", "P2", "P3", "P4"],
    "n_alpha": ["K1", "K2", "K4", "P1", "P2", "P3", "P4"],
    "n_gam": ["K1", "K2", "K4", "P1", "P2", "P3", "P4"],
    "n_tanh": ["K3", "K4", "P1", "P2", "P3", "P4"],                   # chart form only
    "n_scale": ["K1", "K4", "P3", "P4"],                              # Phi times 1.01: only the checks with c1 != 0
    "n_bgrel": ["K0"],                                                # the potential term of the background relation with the wrong sign
}
KNOWN = tuple(MUT_D) + tuple(MUT_N)
assert MUT is None or MUT in KNOWN or len(sys.argv) < 2 or sys.argv[1] in ("march", "mutations"), MUT

C = -1.0
EPS = -1.0
SQ2 = math.sqrt(2.0)
P232 = 7.0
H232 = (0.01, 0.005, 0.0025)
SPEC = {"A0": dict(a0=1e-3), "A1R": dict(a1R=1e-3), "A1L": dict(a1L=1e-3), "L": dict(L=(1e-3, 3.5, 0.5)), "R": dict(R=(1e-3, 3.5, 0.5)),
        "G": dict(L=(1e-3, 3.5, 0.5), R=(1e-3, 3.5, 0.5))}
AMP_PULSE = 1e-3
MODE_AMP = 2e-3
FIVE = ((1.0, 3.5), (3.5, 1.0), (3.5, 3.5), (2.0, 4.0), (5.0, 3.0))                  # (p, sigma): five distinct slices V + U = 2 w, w = 1.21, 11.5, 11.7, 3.01, 45.0
LAT_P = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)
LAT_S = (2.0, 6.0, 10.0, 14.0, 15.5, 16.0, 17.0, 18.5, 20.0)                          # static region, horizon node (sigma* = 16), interior
LAT = tuple(FIVE) + tuple((p, s) for p in LAT_P for s in LAT_S)
BAR_ABS = 1e-6 * AMP_PULSE                      # the issue's 1e-6, in units of the pulse amplitude (c1 = 0 for the pulses)
BAR_REL = 1e-6
BAR_MODE = 1e-9
BAR_GAUGE = 1e-8
CTRL_MIN = 1e3 * BAR_ABS                        # the control must miss by at least this
WS_MODE = (-1.0, -0.45, -0.25, -0.1, 0.1, 0.25, 0.45, 1.0, 2.5)
S_MODE = (-30.0, -3.0, -1.0, -0.3, 0.0, 0.2, 0.5, 1.0, 3.0, 10.0, 100.0, 1e4)
WS_GAUGE = (-0.6, -0.15, 0.15, 0.4, 1.5)
S_GAUGE = (-2.0, -0.7, -0.2, 0.3, 0.9, 2.5)


# ----------------------------------------------------------------------------------------------------------------------
# symbolic part
# ----------------------------------------------------------------------------------------------------------------------
RESULTS = []


def want(cid):
    return ONLY is None or cid in ONLY


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def sci(x):
    return f"{x:.2e}"


def derive_setup():
    import sympy as sp
    V, U = sp.symbols("V U")
    Pi = -V * U
    rr, r1, r2, F1, F2, p1, p2, E, V0, V1, V2, s, x = sp.symbols("rr r1 r2 F1 F2 p1 p2 E V0 V1 V2 s x")
    a, aV, aU, aVV, aVU, aUU, d, dV, dU, e, eV, eU = sp.symbols("a aV aU aVV aVU aUU d dV dU e eV eU")
    rV, rU, pV, pU, FV, FU = -U * r1, -V * r1, -U * p1, -V * p1, -U * F1, -V * F1
    Rr, Rp, Rm, PHp, PHm = sp.symbols("Rr Rp Rm PHp PHm")
    Vq, Vpq = V0 + V1 * x + V2 * x ** 2 / 2, V1 + V2 * x
    Fr = -(Rp * Rm + E / 2) / Rr + Vq * Rr * E / 2
    Ff = -2 * (Rp * Rm + E / 2) / Rr ** 2 + EPS * PHp * PHm
    Fp = -(Rp * PHm + Rm * PHp) / Rr - sp.Rational(int(EPS), 2) * E * Vpq
    pert = {Rr: rr + s * a, Rp: rV + s * aV, Rm: rU + s * aU, E: E * sp.exp(-s * d), PHp: pV + s * eV, PHm: pU + s * eU, x: s * e}
    Lr = sp.expand(sp.diff(Fr.subs(pert, simultaneous=True), s).subs(s, 0))
    # background relations of the member (Pi-form): evolution equations for r_PiPi, F_PiPi, phi_PiPi, and the constraint, which fixes F_Pi
    r2ev = sp.solve(sp.Eq(-r1 - Pi * r2, -(-Pi * r1 ** 2 + E / 2) / rr + V0 * rr * E / 2), r2)[0]
    F2ev = sp.solve(sp.Eq(-F1 - Pi * F2, -2 * (-Pi * r1 ** 2 + E / 2) / rr ** 2 + EPS * (-Pi) * p1 ** 2), F2)[0]
    p2ev = sp.solve(sp.Eq(-p1 - Pi * p2, -(-2 * Pi * r1 * p1) / rr - sp.Rational(int(EPS), 2) * E * V1), p2)[0]
    r2con = -F1 * r1 - sp.Rational(int(EPS), 2) * rr * p1 ** 2
    F1sol = sp.solve(sp.Eq(r2ev, r2con), F1)[0]
    CVV = aVV + FV * aV + dV * rV + sp.Rational(int(EPS), 2) * (a * pV ** 2 + 2 * rr * pV * eV)
    CUU = aUU + FU * aU + dU * rU + sp.Rational(int(EPS), 2) * (a * pU ** 2 + 2 * rr * pU * eU)
    return dict(sp=sp, V=V, U=U, Pi=Pi, rr=rr, r1=r1, r2=r2, F1=F1, F2=F2, p1=p1, p2=p2, E=E, V0=V0, V1=V1, V2=V2, a=a, aV=aV, aU=aU, aVV=aVV, aVU=aVU, aUU=aUU, d=d, dV=dV,
                dU=dU, e=e, eV=eV, eU=eU, rV=rV, rU=rU, pV=pV, pU=pU, FV=FV, FU=FU, Lr=Lr, r2ev=r2ev, F2ev=F2ev, p2ev=p2ev, F1sol=F1sol, CVV=CVV, CUU=CUU)


def phi_sym(g):
    """Phi in the jets, with the symbolic mutations."""
    sp = g["sp"]
    V, U, Pi, rr, r1, F1, p1, a, aV, aU, d, e = (g[k] for k in ("V", "U", "Pi", "rr", "r1", "F1", "p1", "a", "aV", "aU", "d", "e"))
    al = rr * (Pi * F1 - (0 if MUT == "s_alpha" else 1))
    ga = (-1 if MUT == "s_gam" else 1) * EPS * rr ** 2 * Pi * p1
    ze = (0 if MUT == "s_zeta" else 1) * rr * Pi * r1
    if MUT == "s_noN":
        dr_term = rr * (V - U) / 2 * (aV - aU)
    else:
        dr_term = rr * (V * aV + U * aU)
    return al * a + dr_term + ga * e + ze * d


def derive_S1():
    g = derive_setup()
    sp = g["sp"]
    V, U, rr, r1, r2, F1, F2, p1, p2, E, V0, V1, V2 = (g[k] for k in ("V", "U", "rr", "r1", "r2", "F1", "F2", "p1", "p2", "E", "V0", "V1", "V2"))
    a, aV, aU, aVV, aVU, aUU, d, dV, dU, e, eV, eU = (g[k] for k in ("a", "aV", "aU", "aVV", "aVU", "aUU", "d", "dV", "dU", "e", "eV", "eU"))
    Phi = phi_sym(g)

    def DV(ex):
        ex = sp.sympify(ex)
        out = sp.diff(ex, V) + sp.diff(ex, rr) * g["rV"] + sp.diff(ex, r1) * (-U * r2) + sp.diff(ex, F1) * (-U * F2) + sp.diff(ex, p1) * (-U * p2)
        out += sp.diff(ex, E) * (-g["FV"] * E) + sp.diff(ex, V0) * V1 * g["pV"] + sp.diff(ex, V1) * V2 * g["pV"]
        out += sp.diff(ex, a) * aV + sp.diff(ex, aV) * aVV + sp.diff(ex, aU) * aVU + sp.diff(ex, e) * eV + sp.diff(ex, d) * dV
        return out

    def DU(ex):
        ex = sp.sympify(ex)
        out = sp.diff(ex, U) + sp.diff(ex, rr) * g["rU"] + sp.diff(ex, r1) * (-V * r2) + sp.diff(ex, F1) * (-V * F2) + sp.diff(ex, p1) * (-V * p2)
        out += sp.diff(ex, E) * (-g["FU"] * E) + sp.diff(ex, V0) * V1 * g["pU"] + sp.diff(ex, V1) * V2 * g["pU"]
        out += sp.diff(ex, a) * aU + sp.diff(ex, aU) * aUU + sp.diff(ex, aV) * aVU + sp.diff(ex, e) * eU + sp.diff(ex, d) * dU
        return out
    sub1 = {aVV: sp.solve(g["CVV"], aVV)[0], aUU: sp.solve(g["CUU"], aUU)[0], aVU: g["Lr"]}
    vars_ = [a, aV, aU, e, eV, eU, d, dV, dU]

    def red(ex):
        ex = ex.subs({r2: g["r2ev"], F2: g["F2ev"], p2: g["p2ev"]}).subs(F1, g["F1sol"])
        return sp.simplify(ex)
    worst = {}
    for nm, D in (("d_V", DV), ("d_U", DU)):
        ex = sp.expand(D(Phi).subs(sub1))
        res = [red(ex.coeff(v)) for v in vars_] + [red(ex.subs({v: 0 for v in vars_}))]
        worst[nm] = sum(0 if r == 0 else 1 for r in res)
    return worst, g


def derive_S2(g):
    """Phi of the pure gauge L_xi(member), xi = xi(V) d_V + eta(U) d_U: dr = xi r_V + eta r_U, dphi likewise, dF = xi F_V + eta F_U - xi' - eta'."""
    sp = g["sp"]
    V, U, rr, r1, r2, F1, p1 = (g[k] for k in ("V", "U", "rr", "r1", "r2", "F1", "p1"))
    xi, xip, eta, etap = sp.symbols("xi xip eta etap")
    rVV, rVU, rUU = U ** 2 * r2, -r1 - g["Pi"] * r2, V ** 2 * r2
    dr = xi * g["rV"] + eta * g["rU"]
    drV = xip * g["rV"] + xi * rVV + eta * rVU
    drU = xi * rVU + etap * g["rU"] + eta * rUU
    dphi = xi * g["pV"] + eta * g["pU"]
    dF = xi * g["FV"] + eta * g["FU"] - (-1 if MUT == "s_gsign" else 1) * (xip + etap)
    sub = {"a": dr, "aV": drV, "aU": drU, "e": dphi, "d": dF}
    Phi = phi_sym(g).subs({g[k]: v for k, v in sub.items()}, simultaneous=True)
    ex = sp.simplify(Phi.subs(r2, g["r2ev"]).subs(F1, g["F1sol"]))
    return 0 if ex == 0 else 1


def derive_S3():
    """The chart form: (V, U) = (e^{bp}, -Q(sigma)), f = F - ln(b V (-Q')), Phi_Kruskal = (r/b)[dr_p + f_p dr + r_p df + eps r phi_p dphi] + r (Q/Q') dr_sigma."""
    import sympy as sp
    b, p, sg = sp.symbols("b p sigma", positive=True)
    Q = sp.Function("Q")(sg)
    V, U = sp.exp(b * p), -Q
    r, drr, drp, drs, dphi, df = sp.symbols("r drr drp drs dphi df")
    rp, php, fp = sp.symbols("rp php fp")                      # chart derivatives of the background: r_p, phi_p, f_p
    Qp = sp.diff(Q, sg)
    rV, phV = rp / (b * V), php / (b * V)
    FV = (fp + b) / (b * V)                                    # F = f + ln(b V (-Q')), F_p = f_p + b
    drV, drU = drp / (b * V), drs / (-Qp)
    PhiK = r * (V * FV - 1) * drr + r * (V * drV + U * drU) + EPS * r ** 2 * V * phV * dphi + r * V * rV * df
    tsign = -1 if MUT == "s_tanh" else 1
    Phic = r / b * (drp + fp * drr + rp * df + EPS * r * php * dphi) + tsign * r * Q / Qp * drs
    return 0 if sp.simplify(PhiK - Phic) == 0 else 1


def derive_S4():
    """Slice form: V = w + s, U = w - s. Phi = a dr + r (s dr' + w n) + c dphi + z dF with a = r (Pi F' - 1): at w = 0 the coefficients are #259's, a = mu P - mu_s with
    P = s F' + 2 s r'/r, mu = s r, mu_s = r + 2 s^2 r' (primes d/dPi)."""
    import sympy as sp
    w, s = sp.symbols("w s")
    rr, rp_, Fp_, drV, drU = sp.symbols("rr rp_ Fp_ drV drU")
    V, U = w + s, w - s
    Pi = -V * U
    n, drs = drV + drU, drV - drU
    cov = rr * (V * drV + U * drU)
    sl = rr * (s * drs + (0 if MUT == "s_noN" else 1) * w * n)
    ok1 = sp.simplify(cov - sl) == 0
    mu = s * rr
    P = s * Fp_ + 2 * s * rp_ / rr
    a259 = mu * P - (rr + 2 * s ** 2 * rp_)
    a_new = rr * ((s ** 2 - w ** 2) * Fp_ - (0 if MUT == "s_alpha" else 1))
    ok2 = sp.simplify(a259 - a_new.subs(w, 0)) == 0
    return 0 if (ok1 and ok2) else 1


def run_derive():
    t0 = time.time()
    worst, g = derive_S1()
    want_ = {"S1": worst["d_V"] + worst["d_U"] == 0}
    check("S1", "d_V Phi = d_U Phi = 0 on the linearized system: the three evolution equations and both constraints eliminate dr_VV, dr_UU, dr_VU; the member's r_PiPi, F_PiPi, phi_PiPi and F_Pi "
          "(constraint against evolution) from its own equations; every coefficient of the jet reduces to 0", want_["S1"], f"nonzero coefficients: d_V {worst['d_V']}, d_U {worst['d_U']}")
    res2 = derive_S2(g)
    check("S2", "Phi of the pure gauge L_xi(member), xi(V), eta(U) arbitrary (dF != 0): reduces to 0", res2 == 0, f"residual {'0' if res2 == 0 else 'nonzero'}")
    res3 = derive_S3()
    check("S3", "chart form of #232: Phi = (r/b)[dr_p + f_p dr + r_p df + eps r phi_p dphi] + r (Q/Q') dr_sigma", res3 == 0, f"residual {'0' if res3 == 0 else 'nonzero'}")
    res4 = derive_S4()
    check("S4", "slice form: r (V dr_V + U dr_U) = r (s dr' + w n) on V = w + s, U = w - s; at w = 0 the coefficient a = r (Pi F' - 1) is #259's mu P - mu_s", res4 == 0, f"residual {'0' if res4 == 0 else 'nonzero'}")
    print(f"{sum(ok for _, ok in RESULTS)} of {len(RESULTS)} derive checks pass ({time.time() - t0:.0f} s)")
    return all(ok for _, ok in RESULTS)


# ----------------------------------------------------------------------------------------------------------------------
# the functional in numbers
# ----------------------------------------------------------------------------------------------------------------------
_KC = {}


def kchart():
    if "k" not in _KC:
        _KC["k"] = hs.KChart(C, pi_max=1e12, pi_min=2.0)
    return _KC["k"]


def kjets(V, U):
    """r, r_V, r_U, phi_V, phi_U, F_V, F_U, e^{-F}, potential V0, at (V, U) of the Kruskal chart."""
    kc = kchart()
    x, d, r, rV, rU, pV, pU, V0, V1, V2, E, FV, FU, rhoV, rhoU = hs.jetsK(V, U, kc.par, kc.tab, 0.0)
    return r, rV, rU, pV, pU, FV, FU, E, V0


def phi_cov(V, U, dr, drV, drU, dphi, dF, noN=False):
    """Phi at (V, U) from the jets of the perturbation. noN drops the normal-derivative part: r (V dr_V + U dr_U) -> r s (dr_V - dr_U), s = (V - U)/2 (the issue's control);
    the mutations of the main functional are applied here when noN is False."""
    r, rV, rU, pV, pU, FV, FU, E, V0 = kjets(V, U)
    fa = (0.0 if MUT == "n_alpha" else 1.0)
    al = r * (V * FV - fa)
    ga = (0.0 if MUT == "n_nophi" else (-1.0 if MUT == "n_gam" else 1.0)) * EPS * r * r * V * pV
    ze = (0.0 if MUT == "n_noF" else 1.0) * r * V * rV
    if noN or MUT == "n_noN":
        dr_term = r * 0.5 * (V - U) * (drV - drU)
    else:
        dr_term = r * (V * drV + U * drU)
    out = al * dr + dr_term + ga * dphi + ze * dF
    return out * (1.01 if MUT == "n_scale" else 1.0)


def phi_slice(w, s, dr, drs, n, dphi, dF, noN=False):
    """Phi on the slice V + U = 2 w from the slice data (dr, d_s dr, n = (d_V + d_U) dr, dphi, dF) at V = w + s, U = w - s."""
    V, U = w + s, w - s
    r, rV, rU, pV, pU, FV, FU, E, V0 = kjets(V, U)
    fa = (0.0 if MUT == "n_alpha" else 1.0)
    al = r * (V * FV - fa)
    ga = (0.0 if MUT == "n_nophi" else (-1.0 if MUT == "n_gam" else 1.0)) * EPS * r * r * V * pV
    ze = (0.0 if MUT == "n_noF" else 1.0) * r * V * rV
    wn = 0.0 if (noN or MUT == "n_noN") else r * w * n
    return (al * dr + r * s * drs + wn + ga * dphi + ze * dF) * (1.01 if MUT == "n_scale" else 1.0)


def mode():
    return sc.mode()


def mode_jets(V, U):
    """exact static mass mode (unit dL) at (V, U): dr, dr_V, dr_U, dphi, dF; dr_V = -U dr_Pi, dr_U = -V dr_Pi."""
    dr, dr_P, dphi, dF = mode().fields(-V * U)
    return dr, -U * dr_P, -V * dr_P, dphi, dF


def check_K0():
    """the background relation used by S1 (constraint against evolution equation gives F_Pi), on the member."""
    worst = 0.0
    for (V, U) in ((0.5, -0.3), (1.0, -1.0), (2.0, -0.4), (0.3, 0.2), (1.5, 0.05), (-0.2, 0.6), (3.0, -2.0), (0.7, -0.7), (-0.4, -0.3), (4.0, 0.01)):
        r, rV, rU, pV, pU, FV, FU, E, V0 = kjets(V, U)
        Pi = -V * U
        r1, p1, F1 = rV / (-U), pV / (-U), FV / (-U)
        pot = (-1.0 if MUT == "n_bgrel" else 1.0) * E * V0 * r / (2 * U * V * r1)
        rhs = -pot + E / (2 * U * V * r1 * r) + p1 ** 2 * r / (2 * r1) + r1 / r - 1.0 / (U * V)
        worst = max(worst, abs(F1 - rhs) / max(abs(F1), abs(rhs), 1e-3))
    return worst


def mode_slice_values(w, s):
    V, U = w + s, w - s
    dr, drV, drU, dphi, dF = mode_jets(V, U)
    return phi_slice(w, s, dr, drV - drU, drV + drU, dphi, dF), phi_slice(w, s, dr, drV - drU, drV + drU, dphi, dF, noN=True), V, U


def pi_ok(w, s):
    Pi = s * s - w * w
    return -0.24 <= Pi <= 1e11


def run_K1():
    """exact static mode (c1 = 1/2 per unit dL): Phi = -1/2 on slices V + U = 2 w, w != 0, over s; and the control."""
    worst, wc, nrow = 0.0, 1e300, 0
    rows = []
    for w in WS_MODE:
        wrow, crow = 0.0, 0.0
        for s in S_MODE:
            if not pi_ok(w, s):
                continue
            ph, phc, V, U = mode_slice_values(w, s)
            wrow = max(wrow, abs(ph + 0.5))
            crow = max(crow, abs(phc + 0.5))
            nrow += 1
        worst = max(worst, wrow)
        wc = min(wc, crow)
        rows.append((w, wrow, crow))
    return worst, wc, nrow, rows


def run_K2():
    """exact pure gauge L_xi(member) on slices w != 0: Phi = 0 to 1e-8 of the largest term; control."""
    worst, wc, nrow = 0.0, 1e300, 0
    e = 1e-3
    xi_f = lambda V: (0.7 * math.sin(1.3 * V + 0.2) + 0.4 * V ** 2 - 0.3, 0.7 * 1.3 * math.cos(1.3 * V + 0.2) + 0.8 * V)
    et_f = lambda U: (0.5 * math.cos(0.9 * U) + 0.6 * U ** 3 + 0.2 * U, -0.5 * 0.9 * math.sin(0.9 * U) + 1.8 * U ** 2 + 0.2)
    rV_ = lambda V, U: kjets(V, U)[1]
    rU_ = lambda V, U: kjets(V, U)[2]

    def d4(f, V, U, dV, dU):
        return (-f(V + 2 * e * dV, U + 2 * e * dU) + 8 * f(V + e * dV, U + e * dU) - 8 * f(V - e * dV, U - e * dU) + f(V - 2 * e * dV, U - 2 * e * dU)) / (12 * e)
    for w in WS_GAUGE:
        for s in S_GAUGE:
            V, U = w + s, w - s
            if abs(V) < 0.1 or abs(U) < 0.1 or -V * U < -0.2:
                continue
            r, rV, rU, pV, pU, FV, FU, E, V0 = kjets(V, U)
            rVV, rVU, rUU = d4(rV_, V, U, 1, 0), d4(rV_, V, U, 0, 1), d4(rU_, V, U, 0, 1)
            xi, xip = xi_f(V)
            eta, etap = et_f(U)
            dr = xi * rV + eta * rU
            drV = xip * rV + xi * rVV + eta * rVU
            drU = xi * rVU + etap * rU + eta * rUU
            dphi = xi * pV + eta * pU
            dF = xi * FV + eta * FU - xip - etap
            ph = phi_cov(V, U, dr, drV, drU, dphi, dF)
            phc = phi_cov(V, U, dr, drV, drU, dphi, dF, noN=True)
            al = r * (V * FV - 1.0)
            scale = max(abs(al * dr), abs(r * V * drV), abs(r * U * drU), abs(EPS * r * r * V * pV * dphi), abs(r * V * rV * dF))
            worst = max(worst, abs(ph) / scale)
            wc = min(wc, abs(phc) / scale)
            nrow += 1
    return worst, wc, nrow


def chart_objs():
    if "ch" not in _KC:
        ch = lin.Chart(C, rho_c=1.0, sig_star=16.0, p_max=P232, q_int=0.05)
        _KC["ch"] = ch
    return _KC["ch"]


def chart_coef(p, sg):
    """(r, r_p, f_p, phi_p, tanh u / b, b) of the member at (p, sigma) from linear.bg."""
    ch = chart_objs()
    par, tab = ch.par, ch.tab
    rho, d, rho_p, rho_s, E, fp, fs = lin.bg(p, sg, par, tab, 0.0)
    R = math.sqrt(rho * rho + 1.0)
    rp = rho / R * rho_p
    php = SQ2 / (1.0 + rho * rho) * rho_p
    b, sst = par[lin.P_B], par[lin.P_SS]
    return R, rp, fp, php, math.tanh(b * (sst - sg)) / b, b, rho_s, fs


def phi_chart(p, sg, dr, df, dphi, drp, drs, noN=False):
    """Phi in #232's chart; returns (Phi, the five terms)."""
    r, rp, fp, php, tb, b, rho_s, fs = chart_coef(p, sg)
    fa = 0.0 if MUT == "n_alpha" else 1.0
    t_dr = r / b * (fp + b * (1.0 - fa)) * dr
    t_F = (0.0 if MUT == "n_noF" else 1.0) * r / b * rp * df
    t_ph = (0.0 if MUT == "n_nophi" else (-1.0 if MUT == "n_gam" else 1.0)) * EPS * r * r / b * php * dphi
    tt = (-1.0 if MUT == "n_tanh" else 1.0) * tb
    V, U = math.exp(b * p), -math.sinh(b * (chart_objs().par[lin.P_SS] - sg)) / chart_objs().par[lin.P_SINH]
    if noN or MUT == "n_noN":
        Qp = -b * math.cosh(b * (chart_objs().par[lin.P_SS] - sg)) / chart_objs().par[lin.P_SINH]
        s_ = 0.5 * (V - U)
        t_N = r * s_ * (drp / (b * V) + drs / Qp)
        t_p = 0.0
        t_s = 0.0
    else:
        t_N = 0.0
        t_p = r / b * drp
        t_s = -r * tt * drs
    terms = [t_dr, t_F, t_ph, t_p, t_s, t_N]
    return sum(terms) * (1.01 if MUT == "n_scale" else 1.0), terms


def run_K3():
    """the chart's coefficients against the Kruskal chart's, independent code (linear.bg against horizon_sector.jetsK), at 30 points including the horizon and the interior:
    alpha from the V side r f_p/b, from the U side -r (tanh/b) f_sigma/... and Kruskal's r (V F_V - 1), r (U F_U - 1)."""
    ch = chart_objs()
    par = ch.par
    b, sst, sinh_ = par[lin.P_B], par[lin.P_SS], par[lin.P_SINH]
    worst = 0.0
    n = 0
    for p in (0.3, 1.0, 2.5, 4.0, 6.0):
        for sg in (0.5, 3.0, 9.0, 15.0, 15.99, 16.0, 16.4, 18.0):
            r, rp, fp, php, tb, b_, rho_s, fs = chart_coef(p, sg)
            V = math.exp(b * p)
            Q = math.sinh(b * (sst - sg)) / sinh_
            U = -Q
            kr, krV, krU, kpV, kpU, kFV, kFU, kE, kV0 = kjets(V, U)
            if abs(U) < 1e-9:
                U = 0.0
            al_c = r * fp / b
            al_K = kr * (V * kFV - 1.0)
            ga_c = EPS * r * r * php / b
            ga_K = EPS * kr * kr * V * kpV
            ze_c = r * rp / b
            ze_K = kr * V * krV
            kr_c = r
            Qp = -b * math.cosh(b * (sst - sg)) / sinh_
            tU_c = -r * tb                                  # coefficient of dr_sigma
            tU_K = kr * U / (-Qp)
            al_U = kr * (U * kFU - 1.0)                     # the U-side alpha: equal to the V side because F depends on Pi only
            scale = max(abs(al_K), abs(ga_K), abs(ze_K), abs(tU_K), 1e-3)
            sgn = -1.0 if MUT == "n_tanh" else 1.0
            dev = max(abs(al_c - al_K), abs(ga_c - ga_K), abs(ze_c - ze_K), abs(kr_c - kr), abs(sgn * tU_c - tU_K), abs(al_U - al_K))
            worst = max(worst, dev / scale)
            n += 1
    return worst, n


def load(name, h):
    f = os.path.join(CACHE, f"{name}_{h:g}.npz")
    if not os.path.exists(f):
        raise FileNotFoundError(f)
    return np.load(f)


def readings(z, k):
    """Phi at lattice point k of a cache."""
    ph, terms = phi_chart(float(z["p"][k]), float(z["s"][k]), float(z["dr"][k]), float(z["df"][k]), float(z["dphi"][k]), float(z["drp"][k]), float(z["drs"][k]))
    phc, _ = phi_chart(float(z["p"][k]), float(z["s"][k]), float(z["dr"][k]), float(z["df"][k]), float(z["dphi"][k]), float(z["drp"][k]), float(z["drs"][k]), noN=True)
    return -ph, -phc, terms


def rich(v1, v2):
    return (4.0 * v2 - v1) / 3.0


def cls_arrays(name, hs_=H232):
    """c1 from the lattice points and from the horizon fit, per h: (c1pt[h][k], c1ctl[h][k], scale[h][k]), c1fit[h]."""
    out = {}
    for h in hs_:
        z = load(name, h)
        n = len(z["p"])
        pt, ct, sc_ = np.zeros(n), np.zeros(n), np.zeros(n)
        for k in range(n):
            a, c, terms = readings(z, k)
            pt[k], ct[k], sc_[k] = a, c, max(abs(t) for t in terms)
        out[h] = (pt, ct, sc_, float(z["c1fit"]), float(z["c2fit"]))
    return out


def run_K4():
    """the exact mode as ray data through #232's solver: c1 = amp/2 at the lattice points and from the horizon fit, Richardson of the two finest h; the ratio of the errors; the control."""
    d = cls_arrays("mode")
    h1, h2 = H232[-2], H232[-1]
    ex = MODE_AMP / 2.0
    pt = rich(d[h1][0], d[h2][0])
    ct = rich(d[h1][1], d[h2][1])
    fit = rich(d[h1][3], d[h2][3])
    err = np.abs(pt - ex) / ex
    e_raw = [np.max(np.abs(d[h][0][:5] - ex)) for h in H232]
    rat = e_raw[-2] / max(e_raw[-1], 1e-300)
    return err[:5].max(), err.max(), abs(fit - ex) / ex, rat, np.abs(ct[:5] - ex).min() / ex, e_raw


def run_P(name):
    """a class of #232: c1 at the five points and over the lattice against the horizon fit; Richardson of the two finest h."""
    d = cls_arrays(name)
    h1, h2 = H232[-2], H232[-1]
    pt = rich(d[h1][0], d[h2][0])
    ct = rich(d[h1][1], d[h2][1])
    fit = rich(d[h1][3], d[h2][3])
    sc2 = rich(d[h1][2], d[h2][2])
    dev = np.abs(pt - fit)
    devc = np.abs(ct - fit)
    raw = [np.max(np.abs(d[h][0][:5] - d[h][3])) for h in H232]
    return dict(pt=pt, ct=ct, fit=fit, dev=dev, devc=devc, raw=raw, scale=sc2, c2=rich(d[h1][4], d[h2][4]))


def check_all():
    t0 = time.time()
    if want("K0"):
        e = check_K0()
        check("K0", "background relation of S1 on the member at 10 points of the Kruskal chart (F_Pi from constraint against evolution equation), relative", e <= 1e-8, sci(e))
    if want("K1"):
        w, c, n, rows = run_K1()
        check("K1", f"exact static mass mode (dL = 1, c1 = 1/2) on slices V + U = 2 w, w = {', '.join(f'{x:g}' for x in WS_MODE)}, {n} points s: Phi = -1/2 (the slice form with the w n term)",
              w <= BAR_MODE, f"max |Phi + 1/2| {sci(w)}; bar {BAR_MODE:.0e}")
    if want("K2"):
        w, c, n = run_K2()
        check("K2", f"exact pure gauge L_xi(member) (xi(V), eta(U) with dF != 0) at {n} points on slices w = {', '.join(f'{x:g}' for x in WS_GAUGE)}: |Phi| / largest term", w <= BAR_GAUGE, f"{sci(w)}; bar {BAR_GAUGE:.0e}")
    if want("K3"):
        w, n = run_K3()
        check("K3", f"chart coefficients of linear.bg against the Kruskal chart's (jetsK) at {n} points of #232's chart through the horizon and the interior, relative", w <= 1e-8, sci(w))
    if want("K4"):
        e5, ea, ef, rat, ctl, e_raw = run_K4()
        check("K4", "exact mode (amp 2e-3, c1 = 1e-3) as ray data through #232's solver, Richardson of h = 0.005, 0.0025: c1 from Phi at the five points, over the lattice, and the horizon fit, relative; "
              "error ratio at the last halving", e5 <= BAR_REL and ea <= BAR_REL and ef <= BAR_REL and 3.0 <= rat <= 5.0,
              f"five points {sci(e5)}, lattice {sci(ea)}, fit {sci(ef)}; raw errors {', '.join(sci(x) for x in e_raw)}, ratio {rat:.2f}")
    res = {}
    for nm, cid in (("L", "P1"), ("G", "P2")):
        if want(cid):
            r = run_P(nm)
            res[nm] = r
            e5 = r["dev"][:5].max()
            rt = r["raw"][-2] / max(r["raw"][-1], 1e-300)
            check(cid, f"#232 class {nm} (pulse amp 1e-3): c1 from Phi at the five points {', '.join(f'({p:g},{s:g})' for p, s in FIVE)} equals the horizon fit; Richardson of h = 0.005, 0.0025",
                  e5 <= BAR_ABS and 3.0 <= rt <= 5.0, f"max |c1pt - c1fit| {sci(e5)} (bar {BAR_ABS:.0e}); fit {r['fit']:.2e}; raw errors {', '.join(sci(x) for x in r['raw'])}, ratio {rt:.2f}")
    if want("P3"):
        det, ok = [], True
        for nm in ("A0", "A1R", "A1L"):
            r = run_P(nm)
            rel = r["dev"][:5].max() / abs(r["fit"])
            relA = r["dev"].max() / abs(r["fit"])
            ok = ok and rel <= BAR_REL
            det.append(f"{nm}: c1 fit {r['fit']:.7e}, five points {sci(rel)}, lattice {sci(relA)}")
        check("P3", "corner classes (c1 != 0) of #232: c1 from Phi at the five points against the horizon fit, relative to |c1|", ok, "; ".join(det))
    if want("P4"):
        det, ok = [], True
        for nm in ("L", "G", "R"):
            r = res.get(nm) or run_P(nm)
            ok = ok and r["dev"].max() <= BAR_ABS
            det.append(f"{nm}: max |c1pt - c1fit| {sci(r['dev'].max())} over {len(r['dev'])} points")
        for nm in ("A0", "A1R", "A1L"):
            r = run_P(nm)
            rel = r["dev"].max() / abs(r["fit"])
            ok = ok and rel <= BAR_REL
            det.append(f"{nm}: {sci(rel)} relative")
        check("P4", f"lattice of {len(LAT)} points (p = {LAT_P[0]:g}..{LAT_P[-1]:g}, sigma = {LAT_S[0]:g}..{LAT_S[-1]:g}: static region, horizon node, interior): Phi against the horizon fit, "
              f"absolute {BAR_ABS:.0e} for the pulses L, G, R, relative {BAR_REL:.0e} for A0, A1R, A1L", ok, "; ".join(det))
    if want("C1"):
        k1 = run_K1()
        k2 = run_K2()
        det, ok = [f"mode: on every slice w the control misses by >= {sci(k1[1])} at its worst s", f"gauge: min |Phi_noN|/term {sci(k2[1])}"], k1[1] >= 1e-3 and k2[1] >= 1e-3
        for nm in ("L", "G"):
            r = res.get(nm) or run_P(nm)
            miss = np.abs(r["ct"][:5] - r["fit"])
            nbig = int(np.sum(miss >= CTRL_MIN))
            det.append(f"{nm}: control misses by " + ", ".join(sci(x) for x in miss) + f" ({nbig} of 5 >= {CTRL_MIN:.0e})")
            ok = ok and nbig >= 3
        check("C1", "the control that drops the normal-derivative terms fails: on every slice w of the exact mode (>= 1e-3 at its worst s), on the gauge solution (>= 1e-3 of the largest term at every point), "
              "and at >= 3 of the five points of L and of G (>= 1000 x the bar; the term is small where the pulse is absent)", ok, "; ".join(det))
    n_ok = sum(ok for _, ok in RESULTS)
    print(f"{n_ok} of {len(RESULTS)} checks pass ({time.time() - t0:.0f} s)")
    return all(ok for _, ok in RESULTS)


# ----------------------------------------------------------------------------------------------------------------------
# the solver stage: readings at the lattice
# ----------------------------------------------------------------------------------------------------------------------
def mode_rays(su, h):
    """ray data of the exact mode on p = 0 (V = 1, U = -Q(sigma)) and sigma = 0 (U = -1, V = e^{bp}): the same function of Pi as the Kruskal chart's."""
    par = su.chart.par
    b, sst, sinh_ = par[lin.P_B], par[lin.P_SS], par[lin.P_SINH]
    m = mode()
    UL = np.zeros((3, su.Ns + 1))
    UR = np.zeros((3, su.Np + 1))
    for i in range(su.Ns + 1):
        Q = math.sinh(b * (sst - i * su.hs)) / sinh_
        dr, _, dphi, dF = m.fields(Q)
        UL[:, i] = MODE_AMP * np.array([dr, dF, dphi])
    for j in range(su.Np + 1):
        dr, _, dphi, dF = m.fields(math.exp(b * j * su.hp))
        UR[:, j] = MODE_AMP * np.array([dr, dF, dphi])
    return UL, UR


def run_march(name, h):
    t0 = time.time()
    su = lin.mksetup(C, h, P232, {} if name == "mode" else SPEC[name])
    if name == "mode":
        su.UL, su.UR = mode_rays(su, h)
    U = lin.march_full(su.UL, su.UR, su.chart.par, su.chart.tab, su.hp, su.hs)
    par = su.chart.par
    b = par[lin.P_B]
    p = h * np.arange(su.Np + 1)
    c1, c2, res = hs.horizon_fit(U[0, :, su.jh], np.exp(b * p))
    n = len(LAT)
    arr = {k: np.zeros(n) for k in ("p", "s", "dr", "df", "dphi", "drp", "drs")}
    for k, (pp, ss) in enumerate(LAT):
        j, i = int(round(pp / h)), int(round(ss / h))
        arr["p"][k], arr["s"][k] = j * h, i * h
        arr["dr"][k], arr["df"][k], arr["dphi"][k] = U[0, j, i], U[1, j, i], U[2, j, i]
        arr["drp"][k] = hs.fd4(U[0], j, i, 1, 0, h)
        arr["drs"][k] = hs.fd4(U[0], j, i, 0, 1, h)
    os.makedirs(CACHE, exist_ok=True)
    f = os.path.join(CACHE, f"{name}_{h:g}.npz")
    np.savez(f, c1fit=c1, c2fit=c2, res=res, h=h, wall=time.time() - t0, **arr)
    print(f"{name} h = {h:g}: wall {time.time() - t0:.0f} s, c1 fit {c1:.9e}, c2 fit {c2:.7e}, residual {res:.1e} -> {f}", flush=True)


def report_table():
    print("# five points: c1 = -Phi against the horizon fit (Richardson of h = 0.005, 0.0025)")
    for nm in ("L", "G", "R", "A0", "A1R", "A1L", "mode"):
        try:
            r = run_P(nm) if nm != "mode" else None
        except FileNotFoundError:
            continue
        if r is None:
            continue
        print(f"class {nm}: c1 fit {r['fit']:.9e}, c2 fit {r['c2']:.7e}")
        ch = chart_objs()
        b, sst, sinh_ = ch.par[lin.P_B], ch.par[lin.P_SS], ch.par[lin.P_SINH]
        for k, (p, s) in enumerate(FIVE):
            V = math.exp(b * p)
            U = -math.sinh(b * (sst - s)) / sinh_
            print(f"  (p, sigma) = ({p:g}, {s:g})  w = {(V + U) / 2:.4f}  c1 from Phi {r['pt'][k]:.9e}  |c1pt - c1fit| {r['dev'][k]:.2e}  control {r['ct'][k]:.3e}")
        print(f"  lattice: max |c1pt - c1fit| {r['dev'].max():.2e} over {len(r['dev'])} points; raw five-point errors at h = 0.01, 0.005, 0.0025: {', '.join(sci(x) for x in r['raw'])}")
    try:
        e5, ea, ef, rat, ctl, e_raw = run_K4()
        print(f"mode (amp 2e-3, c1 = 1e-3): five points {sci(e5)}, lattice {sci(ea)}, fit {sci(ef)} relative; raw errors {', '.join(sci(x) for x in e_raw)}")
    except FileNotFoundError:
        pass
    w, c, n, rows = run_K1()
    print(f"exact mode on slices: max |Phi + 1/2| {sci(w)} over {n} points; control: smallest over w of the largest deviation over s {sci(c)}")
    for (wv, a, b_) in rows:
        print(f"  w = {wv:6.2f}: max |Phi + 1/2| {sci(a)}, control, largest |Phi_noN + 1/2| over s {sci(b_)}")


def report_mutations(raw):
    """fired sets of the stored logs raw/mutd_<name>.log (derive) and raw/mut_<name>.log (check) against the declared ones."""
    bad = 0
    n = 0
    for table, prefix in ((MUT_D, "mutd_"), (MUT_N, "mut_")):
        for name, want_ in table.items():
            n += 1
            f = os.path.join(raw, f"{prefix}{name}.log")
            if not os.path.exists(f):
                print(f"{name}: no log {f}")
                bad += 1
                continue
            fired = sorted(set(re.findall(r"\[FAIL\] (\w+):", open(f).read())))
            ok = fired == sorted(want_)
            bad += 0 if ok else 1
            print(f"{'ok  ' if ok else 'DIFF'} {name}: fired {' '.join(fired) or '-'}; declared {' '.join(sorted(want_))}")
    print(f"{n - bad} of {n} fired sets equal the declared ones")
    return bad == 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "derive":
        if MUT is not None and MUT not in MUT_D:
            sys.exit(f"{MUT} is not a derive mutation")
        sys.exit(0 if run_derive() else 1)
    if cmd == "march":
        names = [a for a in sys.argv[2:] if not a.startswith("--")]
        for nm in names:
            for h in (HOPT or H232):
                run_march(nm, h)
        sys.exit(0)
    if cmd == "check":
        if MUT is not None and MUT not in MUT_N:
            sys.exit(f"{MUT} is not a numerical mutation")
        sys.exit(0 if check_all() else 1)
    if cmd == "table":
        report_table()
        sys.exit(0)
    if cmd == "mutations":
        sys.exit(0 if report_mutations(sys.argv[2]) else 1)
    sys.exit("usage: c1_off_s.py derive|march|check|table|mutations")
