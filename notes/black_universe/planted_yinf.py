#!/usr/bin/env python3
"""Planted Y_inf: the exact growing solutions V Y_b and V Y_inf of #262's c = -1 mode equation as ray data of #322's march (#336).

#322 found that the remainder of smooth data grows at kappa with a / c2 = -J / I0. This script puts the exact solutions with that rate through the same march and the same readings:
V Y_b = V R J(rho(Pi)) (c2 = 0 on the horizon) and V Y_inf = c2 V R (1 - J / I0), whose remainder Y_rem / R = -c2 V J / I0 is exactly a V with a / c2 = -J / I0.

    planted_yinf.py derive [--mutate=NAME]               sympy: the linearized equations of the ingoing chart from the 4D Ricci tensor; residuals of (Y, f, g) (E-series)
    planted_yinf.py check  [--only=..] [--mutate=NAME] [--cache=DIR]    constraint checks of the data before evolution (C-series), readings of the evolved data (A-series); exit 1 when one fails
    planted_yinf.py warm [--cache=DIR] [--items=inf,b] [--hl=..]        evolve the data at the h of #322 and store the readouts
    planted_yinf.py table [--cache=DIR]                  the numbers of the note
    planted_yinf.py dump DIR [--cache=DIR]               graph_data.json and the Richardson series of the three items
    planted_yinf.py mutations DIR PREFIX                 fired sets of the stored logs DIR/PREFIX<name>.log against the declared ones

Data. In the ingoing chart ds^2 = -F dv^2 + 2 G dv drho + r^2 dOmega^2, phi = sqrt2 arctan rho (#269), a mode e^{kappa v} (dr, dF, dG) = (Y, f, g)(rho) with dphi = 0 is built from Y by the
linearized (rho rho), (v rho), (theta theta) equations; g' follows from (rho rho), f - 2 A g from (v rho). It is turned into the double-null gauge of the Kruskal chart (#302) by the vector
xi^u with d_V xi^u = (g - f / A) / kappa, zero on the ray V = V0; the data are the fields on V = V0 and U = U0. Reads horizon_basis.py, remainder.py (read-only imports).
Python: ~/Source/negative-mass-venv314/bin/python.
"""
import math
import os
import re
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
import horizon_basis as hb  # noqa: E402
import remainder as rm  # noqa: E402
sys.argv = _ARGV

SQ2 = math.sqrt(2.0)
K = rm.KAPPA                                # kappa = K = 2 / pi at c = -1
MUT = next((a.split("=", 1)[1] for a in _ARGV[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in _ARGV[1:] if a.startswith("--only=")), None)
CACHE = next((a.split("=", 1)[1] for a in _ARGV[1:] if a.startswith("--cache=")), None)
ITEMS = next((a.split("=", 1)[1].split(",") for a in _ARGV[1:] if a.startswith("--items=")), None)
HLS = next((tuple(float(x) for x in a.split("=", 1)[1].split(",")) for a in _ARGV[1:] if a.startswith("--hl=")), None)
KNOWN_E = ("h_sign",)
KNOWN_D = ("I0_off", "g_drop", "xi_off", "dF_off")
KNOWN_R = ("J_sign", "pi_off", "c2_sign")
KNOWN = KNOWN_E + KNOWN_D + KNOWN_R
assert MUT is None or MUT in KNOWN, MUT
rm.MUT = MUT if MUT in KNOWN_R else None
rm.CACHE = CACHE

HL = HLS or rm.HL
AMP = rm.BETA / 2.0                         # 1e-3: the amplitude of V R J (Y_b) and the c2 of Y_inf
RECT = rm.RECT_G
PIS, PIS_ALL, VA, VB = rm.PIS, rm.PIS_ALL, rm.VA, rm.VB
CEN = [("Hp05", 0.5, 0.0), ("Hp1", 1.0, 0.0)]
RESULTS = []


def sci(x):
    return f"{x:.3e}"


def want(cid):
    return ONLY is None or cid in ONLY


def check(cid, text, ok, detail=""):
    if re.search(r"(?<![a-z])(nan|-?inf)(?![a-z])", str(detail).lower()):
        ok = False
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# the profiles: Y, f, g of the ingoing-chart modes as functions of rho (vectorized)
# ----------------------------------------------------------------------------------------------------------------------
def Tm(r):
    """(arctan r - r) / r^3 = -1/3 + r^2/5 - ..., series below 0.1."""
    r = np.asarray(r, float)
    q = r * r
    s = np.zeros_like(r)
    p = np.ones_like(r)
    for n in range(1, 14):
        s += (-1) ** n * p / (2 * n + 1)
        p = p * q
    big = np.abs(r) >= 0.1
    rb = np.where(big, r, 1.0)
    return np.where(big, (np.arctan(rb) - rb) / rb ** 3, s)


def a_of(r):
    """A = rho a(rho), a(0) = 2 K: A = -rho^2 + K (rho + R^2 arctan rho)."""
    r = np.asarray(r, float)
    return -r + K * (1.0 + (1.0 + r * r) * (1.0 + r * r * Tm(r)))


R0 = 1e-4
_PR = {}


def _hjg_rhs(r, y):
    H, J, g = y
    a = float(a_of(r))
    A = r * a
    e = math.exp(-2.0 * H)
    return [(2 * K * r - A) / (2 * r * A), 2 * K * e / (a * (1 + r * r)), 4 * K * K * e * float(Tm(r)) / (a * a)]


def hjg_sols():
    """(H, J, g) by DOP853 from |rho| = R0 with the series H = rho/(4K) + .., J = rho - 7 rho^3/18, g = -rho/3 (g' = 4 K^2 e^{-2H} Tm / a^2, g(0) = 0); I0 = J(40)."""
    if "s" not in _PR:
        sols = []
        for s, rend in ((1.0, 40.0), (-1.0, -2.9)):
            rr = s * R0
            H0 = rr / (4 * K) + 0.5 * rr * rr * (1 / (4 * K)) * (1 / (2 * K) - 2 * K / 3)
            sols.append(solve_ivp(_hjg_rhs, [rr, rend], [H0, rr - 7 * rr ** 3 / 18, -rr / 3], method="DOP853", rtol=1e-13, atol=1e-18, dense_output=True))
        _PR["s"] = sols
        _PR["I0"] = float(sols[0].y[1, -1])
    return _PR["s"]


def I0():
    hjg_sols()
    return _PR["I0"]


def hjg(rho):
    sp_, sn_ = hjg_sols()
    r = np.atleast_1d(np.asarray(rho, float))
    H, J, g = np.empty_like(r), np.empty_like(r), np.empty_like(r)
    small = np.abs(r) < R0
    for m, sol in ((~small & (r > 0), sp_), (~small & (r < 0), sn_)):
        if m.any():
            H[m], J[m], g[m] = sol.sol(r[m])
    rs = r[small]
    H[small], J[small], g[small] = rs / (4 * K), rs - 7 * rs ** 3 / 18, -rs / 3
    return H, J, g


def prof(rho):
    """dict of arrays at rho: R, A, Ap and, per kind, Y0, Y1, Y2 (Y, Y', Y''), f, f1 (f, f'), g, g1 (g, g'); kinds 'ref' (Y = R: f = -2 (1 + K rho), g = 0), 'b' (Y = R J), 'inf' (ref - b / I0)."""
    r = np.atleast_1d(np.asarray(rho, float))
    R = np.sqrt(1.0 + r * r)
    a = a_of(r)
    A = r * a
    Ap = 2.0 * (K - r + r * A) / (1.0 + r * r)
    H, J, g = hjg(r)
    e = np.exp(-2.0 * H)
    w = 2 * K * e / (a * R * R)                                    # J'
    S = r * (2 * K * Tm(r) / a - 2.0 / (R * R))                    # J'' / J' = S
    Y0 = R * J
    Y1 = r / R * J + R * w
    Y2 = J / R ** 3 + 2 * r / R * w + R * w * S
    X = (A * (2 * r * r + 1) * Y0 - 2 * A * r * (r * r + 1) * Y1 - A * (r * r + 1) ** 2 * Y2 + 2 * K * r * Y0
         - 2 * K * (r ** 4 + 3 * r * r + 2) * Y1 - (4 * r * r + 2) * Y0 + 2 * r * (r * r + 1) * Y1)
    h = X / R ** 3                                                 # f - 2 A g
    if MUT == "h_sign":
        h = -h
    f = h + 2 * A * g
    g1 = 4 * K * K * e * Tm(r) / (a * a)
    with np.errstate(all="ignore"):
        f1 = (4 * A * Y0 * r * r - 4 * A * Y1 * r ** 3 - 4 * A * Y1 * r + 6 * A * g * r * r * R + 2 * A * g * R - 2 * K * Y0 * r ** 3 - 2 * K * Y1 * r ** 4
              - 6 * K * Y1 * r * r - 4 * K * Y1 + 4 * K * g * r * R - 4 * Y0 * r * r - 2 * Y0 + 2 * Y1 * r ** 3 + 2 * Y1 * r - f * R ** 3 - 4 * g * r * r * R) / (r * R ** 3)
    out = dict(R=R, A=A, Ap=Ap, rho=r)
    out["ref"] = dict(Y0=R, Y1=r / R, Y2=1.0 / R ** 3, f=-2.0 * (1.0 + K * r), f1=-2.0 * K * np.ones_like(r), g=np.zeros_like(r), g1=np.zeros_like(r))
    out["b"] = dict(Y0=Y0, Y1=Y1, Y2=Y2, f=f, f1=f1, g=g, g1=g1)
    c = 1.0 / (I0() * (1.01 if MUT == "I0_off" else 1.0))
    out["inf"] = {k: out["ref"][k] - c * out["b"][k] for k in out["ref"]}
    if MUT == "g_drop":
        for kd in ("b", "inf"):
            out[kd]["g"] = np.zeros_like(r)
            out[kd]["g1"] = np.zeros_like(r)
    return out


def wfun(kind, rho):
    """W = g - f / A and dW / drho of the mode, scalars."""
    p = prof(rho)
    k = p[kind]
    A, Ap = p["A"], p["Ap"]
    W = k["g"] - k["f"] / A
    Wr = k["g1"] - k["f1"] / A + k["f"] * Ap / (A * A)
    return float(W[0]), float(Wr[0])


# ----------------------------------------------------------------------------------------------------------------------
# the double-null gauge: xi^u on a line of constant U, the fields on the Kruskal chart
# ----------------------------------------------------------------------------------------------------------------------
def _rhs(Vv, y, U, kind):
    """y = (xi^u, d_U xi^u) at fixed U along V: xi_V = W / kappa, (d_U xi)_V = -V W_rho G / kappa, G = kappa e^{-F}."""
    rho, E = hb._jets(Vv, U)
    W, Wr = wfun(kind, rho)
    return [W / K, -Vv * Wr * K * E / K]


def xi_line(Vs, U, Vb, kind):
    """(xi^u, d_U xi^u) at the points Vs (all > 0) on the line U = const, zero on V = Vb."""
    Vs = np.asarray(Vs, float)
    out = np.zeros((2, len(Vs)))
    if MUT == "xi_off":
        return out
    for sgn in (+1, -1):
        sel = np.where(sgn * (Vs - Vb) > 1e-14)[0]
        if len(sel) == 0:
            continue
        order = sel[np.argsort(sgn * Vs[sel])]
        sol = solve_ivp(_rhs, [Vb, Vs[order[-1]]], [0.0, 0.0], args=(U, kind), method="DOP853", rtol=1e-13, atol=1e-18, t_eval=Vs[order])
        out[:, order] = sol.y
    return out


def fields(V, U, xi, dxi, kind, rho=None):
    """(dr, dF, dphi) at (V, U) of the mode (amplitude 1: dr_ingoing = Y V) in the double-null gauge from xi^u = xi, d_U xi^u = dxi."""
    if rho is None:
        rho = hb._jets(V, U)[0]
    p = prof(rho)
    k = p[kind]
    R, A, Ap = p["R"][0], p["A"][0], p["Ap"][0]
    dr = k["Y0"][0] * V - xi * A * rho / (2 * R)
    dphi = -xi * A / (SQ2 * R * R)
    dF = 0.5 * Ap * xi + K * U * dxi - (0.0 if MUT == "dF_off" else k["g"][0] * V)
    return dr, dF, dphi


def ray_data(kind, rect=RECT, h=None, amp=AMP):
    """(UL, UR) of shape (3, N): amp x the fields on V = V0 (xi = 0) and on U = U0 (xi^u from the quadrature)."""
    V0, V1, U0, U1 = rect
    Nv, Nu = int(round((V1 - V0) / h)), int(round((U1 - U0) / h))
    Us = U0 + h * np.arange(Nu + 1)
    Vs = V0 + h * np.arange(Nv + 1)
    UL, UR = np.zeros((3, Nu + 1)), np.zeros((3, Nv + 1))
    for i in range(Nu + 1):
        UL[:, i] = amp * np.array(fields(V0, Us[i], 0.0, 0.0, kind))
    xi = xi_line(Vs, U0, V0, kind)
    for j in range(Nv + 1):
        UR[:, j] = amp * np.array(fields(Vs[j], U0, xi[0, j], xi[1, j], kind))
    return UL, UR


# ----------------------------------------------------------------------------------------------------------------------
# E-series: the linearized equations of the ingoing chart from the 4D Ricci tensor (sympy), residuals of (Y, f, g)
# ----------------------------------------------------------------------------------------------------------------------
_EQ = {}


def ingoing_equations():
    """R_ab + phi_a phi_b - V g_ab (a, b = vv, v rho, rho rho, theta theta; phantom sign) and the wave equation, linearized in eps about r = R, F = A, G = 1 for the perturbation e^{kappa v} (Y, f, g)
    with dphi = 0; A', A'' replaced by the c = -1 relations A' = 2 (K - rho + rho A) / R^2, A'' = 2 (A - 1) / R^2 and V(rho) by the (rho rho)-free background equation. Returns lambdified
    residuals E[(a, b)](rho, A, K, kappa, Y0, Y1, Y2, f0, f1, f2, g0, g1), the three values of V(rho) of the background equations and the lambdified scalar equation."""
    if "E" in _EQ:
        return _EQ["E"]
    import sympy as sp
    rho, v, th, ph, eps, kap, Ks = sp.symbols("rho v theta phi_ eps kappa K")
    A = sp.Function("A")(rho)
    Y, f, g, Vp = (sp.Function(n)(rho) for n in ("Y", "f", "g", "Vp"))
    R = sp.sqrt(1 + rho ** 2)
    E = sp.exp(kap * v)
    F, G, r = A + eps * f * E, 1 + eps * g * E, R + eps * Y * E
    x = [v, rho, th, ph]
    gm = sp.Matrix([[-F, G, 0, 0], [G, 0, 0, 0], [0, 0, r ** 2, 0], [0, 0, 0, r ** 2 * sp.sin(th) ** 2]])
    gi = gm.inv()

    def Gam(a, b, c):
        return sum(gi[a, d] * (sp.diff(gm[d, b], x[c]) + sp.diff(gm[d, c], x[b]) - sp.diff(gm[b, c], x[d])) for d in range(4)) / 2

    Gm = [[[Gam(a, b, c) for c in range(4)] for b in range(4)] for a in range(4)]

    def Ric(b, c):
        s = 0
        for a in range(4):
            s += sp.diff(Gm[a][b][c], x[a]) - sp.diff(Gm[a][b][a], x[c])
            for d in range(4):
                s += Gm[a][a][d] * Gm[d][b][c] - Gm[a][c][d] * Gm[d][b][a]
        return s

    phi = sp.sqrt(2) * sp.atan(rho)
    Ap = 2 * (Ks - rho + rho * A) / (1 + rho ** 2)
    App = 2 * (A - 1) / (1 + rho ** 2)
    Vbg = -(2 * rho * (Ks + rho * A - rho) + (1 + rho ** 2) * (A - 1)) / (1 + rho ** 2) ** 2
    Asym = sp.Symbol("Asym")
    jets = {}
    for n, fn in (("Y", Y), ("f", f), ("g", g)):
        for k in (3, 2, 1, 0):
            jets[(fn, k)] = sp.Symbol(f"{n}{k}")

    def red(e):
        e = e.subs(Vp, Vbg).doit()
        for _ in range(3):
            e = e.subs(sp.Derivative(A, (rho, 3)), sp.diff(App, rho).subs(sp.Derivative(A, rho), Ap))
            e = e.subs(sp.Derivative(A, (rho, 2)), App).subs(sp.Derivative(A, rho), Ap)
        for n, fn in (("Y", Y), ("f", f), ("g", g)):
            for k in (3, 2, 1):
                e = e.subs(sp.Derivative(fn, (rho, k)), jets[(fn, k)])
            e = e.subs(fn, jets[(fn, 0)])
        return e.subs(A, Asym)

    syms = [rho, Asym, Ks, kap] + [jets[(fn, k)] for fn, ks in ((Y, (0, 1, 2)), (f, (0, 1, 2)), (g, (0, 1))) for k in ks]
    out = {}
    bgV = {}
    for (a, b) in [(0, 0), (0, 1), (1, 1), (2, 2)]:
        e = Ric(a, b) + sp.diff(phi, x[a]) * sp.diff(phi, x[b]) - Vp * gm[a, b]
        e1 = sp.diff(e, eps).subs(eps, 0).doit().subs({v: 0, th: sp.pi / 2})
        out[(a, b)] = sp.lambdify(syms, red(e1), "numpy")
        e0 = e.subs(eps, 0).doit()
        sol = sp.solve(e0, Vp)
        bgV[(a, b)] = sp.lambdify([rho, Asym, Ks], red(sol[0]) if sol else 0 * rho, "numpy") if sol else None
    box = (sp.diff(r ** 2 * F * sp.diff(phi, rho) / G, rho) + sp.diff(r ** 2, v) * sp.diff(phi, rho)) / (G * r ** 2)
    sc = sp.diff(box, eps).subs(eps, 0).doit().subs({v: 0, th: sp.pi / 2})
    out["sc"] = sp.lambdify(syms, red(sc), "numpy")
    _EQ["E"] = (out, bgV, Vbg, Asym, rho, Ks)
    return _EQ["E"]


C1 = np.array([-1 / 60, 3 / 20, -3 / 4, 0, 3 / 4, -3 / 20, 1 / 60])
C2 = np.array([1 / 90, -3 / 20, 3 / 2, -49 / 18, 3 / 2, -3 / 20, 1 / 90])


def ingoing_resid(rho, kind, d=3e-3):
    """residuals of the five linearized equations for the mode of the given kind at rho: f', f'' by 6th-order differences of f (step d), g' from the profile."""
    E = ingoing_equations()[0]
    pts = np.array([rho + k * d for k in range(-3, 4)])
    p = prof(pts)[kind]
    f1, f2 = float(C1 @ p["f"] / d), float(C2 @ p["f"] / d ** 2)
    P = prof(rho)
    k = P[kind]
    args = (rho, float(P["A"][0]), K, K, float(k["Y0"][0]), float(k["Y1"][0]), float(k["Y2"][0]), float(k["f"][0]), f1, f2, float(k["g"][0]), float(k["g1"][0]))
    return {key: float(E[key](*args)) for key in E}, f1, float(k["f1"][0]), (k, P)


def run_derive():
    t0 = time.time()
    t1 = time.time()
    E, bgV, Vbg, Asym, rho_s, Ks = ingoing_equations()
    print(f"    (sympy: {time.time() - t1:.0f} s)")
    import sympy as sp
    vals = []
    for r in (-0.9, 0.3, 2.0):
        Av = float(prof(r)["A"][0])
        vs = [float(bgV[k](r, Av, K)) for k in bgV if bgV[k] is not None]
        vals.append(max(vs) - min(vs))
    check("E0", "the background (static ingoing metric, phi = sqrt2 arctan rho, A of c = -1) solves the (v v), (v rho), (theta theta) equations with one V(rho)", max(vals) <= 1e-12, f"spread of V over the three equations {sci(max(vals))}")
    rhos = (-0.9, -0.4, -0.05, 0.02, 0.3, 1.0, 3.0)
    worst = {}
    f1err = 0.0
    for kind in ("ref", "b", "inf"):
        w = 0.0
        for r in rhos:
            res, f1n, f1a, _ = ingoing_resid(r, kind)
            w = max(w, max(abs(v) for v in res.values()))
            f1err = max(f1err, abs(f1n - f1a))
        worst[kind] = w
    check("E1", "the ingoing-chart modes (Y, f, g) = (R, -2 (1 + K rho), 0) [Y_ref], (R J, f, g) [Y_b], their combination [Y_inf] solve the linearized (v v), (v rho), (rho rho), (theta theta) and wave equations "
          "(rho = -0.9 ... 3, f', f'' by 6th-order differences, step 3e-3): residuals <= 2e-9", all(v <= 2e-9 for v in worst.values()),
          "; ".join(f"Y{k}: {sci(v)}" for k, v in worst.items()) + f"; |f' formula - difference| {sci(f1err)}")
    bad = [c for c, ok in RESULTS if not ok]
    print(f"derive: {len(RESULTS) - len(bad)} of {len(RESULTS)} pass ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


# ----------------------------------------------------------------------------------------------------------------------
# C-series: the data before evolution
# ----------------------------------------------------------------------------------------------------------------------
RECT_C = (0.05, 8.0, -2.0, 0.06)
BAR_C0 = 1e-10                              # Y_ref against #302's builder (absolute, data of amplitude 1)
BAR_C2 = 1e-6                               # constraint residual of the ray data / the largest term
BAR_C3 = 1e-6                               # the linear system's residual / the largest term
BAR_S1 = 1e-8                               # polynomial fit across U = 0
BAR_C4 = 1e-9                               # linearity of the builder
D1_ = np.array([-1 / 60, 3 / 20, -3 / 4, 0, 3 / 4, -3 / 20, 1 / 60])
D2_ = np.array([1 / 90, -3 / 20, 3 / 2, -49 / 18, 3 / 2, -3 / 20, 1 / 90])


def check_C0():
    """Y_ref as ray data equals #302's growing_ray_data (beta = 2) on the whole of both rays (h = 0.01, V1 = 24)."""
    h = 0.01
    ul, ur = ray_data("ref", RECT, h=h, amp=1.0)
    hl_, hr_ = hb.growing_ray_data(RECT, h, 2.0)
    dev = max(float(np.max(np.abs(ul - hl_))), float(np.max(np.abs(ur - hr_))))
    check("C0", f"the builder's Y_ref (Y = R, f = -2 (1 + K rho), g = 0) reproduces horizon_basis.growing_ray_data(beta = 2) on both rays of {RECT} at h = {h}, to {BAR_C0:g} (data of size {max(float(np.max(np.abs(ul))), float(np.max(np.abs(ur)))):.3g})",
          dev <= BAR_C0, f"max |difference| {sci(dev)}")


def _jet_arr(V, U):
    kc = hb._chart()
    return hs.jetsK(V, U, kc.par, kc.tab, 0.0)


def ray_residual(arr, nodes, along):
    """linearized Raychaudhuri residual along a ray: arr = (dr, dF, dphi) at the nodes; along 'V' (U fixed at nodes[1]) or 'U' (V fixed). Sixth-order differences; returns (max |res|, largest term)."""
    h = float(nodes[0][1] - nodes[0][0]) if along == "V" else float(nodes[0][1] - nodes[0][0])
    t, fixed = nodes
    n = len(t)
    jets = [(_jet_arr(x, fixed) if along == "V" else _jet_arr(fixed, x)) for x in t]
    r = np.array([j[2] for j in jets])
    rd = np.array([j[3] if along == "V" else j[4] for j in jets])
    pd = np.array([j[5] if along == "V" else j[6] for j in jets])
    Fd = np.array([j[11] if along == "V" else j[12] for j in jets])
    dr, dF, dp = arr
    sl = slice(3, n - 3)

    def d1(a):
        return sum(D1_[k] * a[3 + k - 3 + 0: n - 3 + k - 3] for k in range(7)) / h

    def d2(a):
        return sum(D2_[k] * a[k: n - 6 + k] for k in range(7)) / h ** 2

    drd, drdd, dFd, dpd = d1(dr), d2(dr), d1(dF), d1(dp)
    terms = np.array([drdd, Fd[sl] * drd, rd[sl] * dFd, -0.5 * pd[sl] ** 2 * dr[sl], -r[sl] * pd[sl] * dpd])
    return float(np.max(np.abs(terms.sum(axis=0)))), float(np.max(np.abs(terms)))


def check_C2():
    """linearized Raychaudhuri equations along both rays on the actual data arrays, for Y_ref (against #302's data, fixing the sign), Y_b and Y_inf: dr_VV + F_V dr_V + r_V dF_V - phi_V^2 dr / 2 - r phi_V dphi_V = 0
    (and the U version on V = V0), h = 0.0025, rect (0.05, 8, -2, 0.06)."""
    h = 0.0025
    out, ok = [], True
    for kind in ("ref", "b", "inf"):
        ul, ur = ray_data(kind, RECT_C, h=h, amp=1.0)
        V0, V1, U0, U1 = RECT_C
        Vs = V0 + h * np.arange(ur.shape[1])
        Us = U0 + h * np.arange(ul.shape[1])
        e_r, s_r = ray_residual(ur, (Vs, U0), "V")
        e_l, s_l = ray_residual(ul, (Us, V0), "U")
        good = e_r <= BAR_C2 * s_r and e_l <= BAR_C2 * s_l
        ok = ok and good
        out.append(f"Y{kind}: U = {U0:g} ray {sci(e_r / s_r)}, V = {V0:g} ray {sci(e_l / s_l)}")
    check("C2", f"the data on both rays satisfy the linearized Raychaudhuri constraints to {BAR_C2:g} of the largest term (Y_ref, Y_b, Y_inf)", ok, "; ".join(out))


def _stencil(V, U, kind, hV, hU):
    """fields of the mode on the 5 x 5 stencil around (V, U): out[q, a, b] at (V + (a - 2) hV, U + (b - 2) hU)."""
    Vs = V + hV * (np.arange(5) - 2)
    out = np.zeros((3, 5, 5))
    for b in range(5):
        Ub = U + hU * (b - 2)
        xi = xi_line(Vs, Ub, RECT[0], kind)
        for a in range(5):
            out[:, a, b] = fields(Vs[a], Ub, xi[0, a], xi[1, a], kind)
    return out


def _res_vec(V, U, kind, sc, B0, Bp, Bm):
    hV, hU = sc * V, sc * abs(U)
    g = _stencil(V, U, kind, hV, hU)
    cV = np.array([1 / 12, -2 / 3, 0, 2 / 3, -1 / 12]) / hV
    cU = np.array([1 / 12, -2 / 3, 0, 2 / 3, -1 / 12]) / hU
    u = g[:, 2, 2]
    uV = np.einsum("a,qab->qb", cV, g)[:, 2]
    uU = np.einsum("b,qab->qa", cU, g)[:, 2]
    uVU = np.einsum("a,b,qab->q", cV, cU, g)
    terms = np.array([uVU, B0 @ u, Bp @ uV, Bm @ uU])
    return uVU - (B0 @ u + Bp @ uV + Bm @ uU), float(np.max(np.abs(terms)))


def system_residual(V, U, kind, sc=0.01):
    """(max |residual|, largest term) of U_VU = B0 U + Bp U_V + Bm U_U (horizon_sector.coefK) at (V, U) for the mode: fourth-order differences with steps sc V, sc |U| and 2 sc V, 2 sc |U|, residual extrapolated (error ~ h^4)."""
    kc = hb._chart()
    B0, Bp, Bm = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    hs.coefK(V, U, kc.par, kc.tab, 0.0, B0, Bp, Bm)
    r1, s1 = _res_vec(V, U, kind, sc, B0, Bp, Bm)
    r2, _ = _res_vec(V, U, kind, 2 * sc, B0, Bp, Bm)
    return float(np.max(np.abs((16 * r1 - r2) / 15))), s1


C3_POINTS = [(0.8, -1.1), (2.5, -0.3), (6.0, -0.5), (2.0, 0.05), (5.0, 0.03), (1.0, 0.1), (10.0, 0.02), (0.3, 0.2)]


def check_C3():
    """the linear system of #322 (U_VU = B0 U + Bp U_V + Bm U_U, fields (dr, dF, dphi)) is satisfied by the mode in the interior, at Pi > 0 and Pi < 0, for Y_ref, Y_b, Y_inf (fourth-order differences with steps 0.01 V, 0.01 |U| and twice that, extrapolated)."""
    out, ok = [], True
    for kind in ("ref", "b", "inf"):
        w = 0.0
        for V, U in C3_POINTS:
            e, sc = system_residual(V, U, kind)
            w = max(w, e / sc)
        ok = ok and w <= BAR_C3
        out.append(f"Y{kind}: {sci(w)}")
    check("C3", f"the mode in the double-null gauge solves the linear system of #322 at {len(C3_POINTS)} interior points (Pi = {', '.join(f'{-V * U:g}' for V, U in C3_POINTS)}): residual <= {BAR_C3:g} of the largest term", ok, "; ".join(out))


def check_S1():
    """smoothness through the horizon U = 0 at fixed V = 1: the fields at U = -0.06 ... 0.06 (step 0.01, none at 0) fit a polynomial of degree 9 to {BAR_S1:g}; xi^u = B / U has 1/U terms whose cancellation this tests."""
    Us = np.array([x for x in np.arange(-0.06, 0.0601, 0.01) if abs(x) > 1e-9])
    ok, out = True, []
    for kind in ("ref", "b", "inf"):
        vals = np.zeros((3, len(Us)))
        for i, U in enumerate(Us):
            xi = xi_line(np.array([1.0]), U, RECT[0], kind)
            vals[:, i] = fields(1.0, U, xi[0, 0], xi[1, 0], kind)
        worst = 0.0
        for q in range(3):
            co = np.polyfit(Us, vals[q], 9)
            worst = max(worst, float(np.max(np.abs(np.polyval(co, Us) - vals[q]))) / max(float(np.max(np.abs(vals[q]))), 1e-300))
        ok = ok and worst <= BAR_S1
        out.append(f"Y{kind}: {sci(worst)}")
    check("S1", f"the fields at V = 1 are smooth through U = 0 (degree-9 fit over {len(Us)} points on [-0.06, 0.06], none at 0): relative residual <= {BAR_S1:g}", ok, "; ".join(out))


def check_C4():
    """linearity of the builder: Y_inf built directly (its own xi quadrature) equals Y_ref - Y_b / I0 built separately, on both rays (h = 0.01)."""
    h = 0.01
    ui, ri = ray_data("inf", RECT, h=h, amp=1.0)
    ul, rl = ray_data("ref", RECT, h=h, amp=1.0)
    bl, br = ray_data("b", RECT, h=h, amp=1.0)
    c = 1.0 / I0()
    dev = max(float(np.max(np.abs(ui - (ul - c * bl)))), float(np.max(np.abs(ri - (rl - c * br)))))
    check("C4", f"Y_inf built directly equals Y_ref - Y_b / I0 built separately, to {BAR_C4:g} (h = {h}; I0 = {I0():.13f})", dev <= BAR_C4, f"max |difference| {sci(dev)}")


def check_C1():
    """the closed forms of this script (H, J, g by DOP853 with the 3rd-order series start, I0) against remainder.closed_form (H, J from |rho| = 1e-4 with J = rho) and #262's I0."""
    cf = rm.closed_form()
    rhos = np.array([-2.5, -0.9, -0.3, -0.01, 0.01, 0.3, 0.68, 1.0, 1.37, 3.0, 20.0])
    dJ = max(abs(float(hjg(r)[1][0]) - cf["J"](r)) for r in rhos)
    dI = abs(I0() - rm.I0_262)
    check("C1", "J(rho) at 11 values of rho in [-2.5, 20] equals remainder.closed_form's to 1e-11 (it starts at J = rho: O(4e-13)) and I0 equals #262's 1.0149036099284089 to 1e-12", dJ <= 1e-11 and dI <= 1e-12, f"max |dJ| {sci(dJ)}, |dI0| {sci(dI)}")


# ----------------------------------------------------------------------------------------------------------------------
# predictions: the effect of each mutation, from the linear operators applied to the closed-form change of the data
# ----------------------------------------------------------------------------------------------------------------------
def _ing_delta(rho, Y=(0.0, 0.0, 0.0), f=None, g=(0.0, 0.0), d=3e-3):
    """max over the five equations of the ingoing-chart operator applied to the change (Y, f, g): f is a function of rho (f', f'' by sixth-order differences)."""
    E = ingoing_equations()[0]
    pts = np.array([rho + k * d for k in range(-3, 4)])
    f0 = f1 = f2 = 0.0
    if f is not None:
        fv = f(pts)
        f0, f1, f2 = float(fv[3]), float(C1 @ fv / d), float(C2 @ fv / d ** 2)
    A = float(prof(rho)["A"][0])
    args = (rho, A, K, K, Y[0], Y[1], Y[2], f0, f1, f2, g[0], g[1])
    return max(abs(float(E[key](*args))) for key in E)


def run_predict():
    """the expected effect of every mutation, computed before the mutations run (design section 6 of the note)."""
    rhos = (-0.9, -0.4, -0.05, 0.02, 0.3, 1.0, 3.0)
    h_of = lambda r: (lambda P: P["b"]["f"] - 2 * P["A"] * P["b"]["g"])(prof(np.atleast_1d(r)))
    gb = lambda r: prof(np.atleast_1d(r))["b"]
    print("== E1 residual (max over rho = -0.9 ... 3 and the five equations) of the change of the data, for kind Y_b (kind Y_inf: the Y_b part divided by I0)")
    print(f"h_sign: f -> f - 2 h: {max(_ing_delta(r, f=lambda x: -2 * h_of(x)) for r in rhos):.4e}")
    print(f"g_drop: g -> 0 (f kept): {max(_ing_delta(r, g=(-float(gb(r)['g'][0]), -float(gb(r)['g1'][0]))) for r in rhos):.4e}")
    print("== dF_off: the change is Delta = (0, g V, 0) (kind Y_b); C2, C3 residual of Delta over the largest term of the unmutated data (kind Y_inf: Delta / I0 on the Y_b part, no change of the ratio)")
    global fields
    true_fields = fields
    h = 0.0025
    V0, V1, U0, U1 = RECT_C
    Vs = V0 + h * np.arange(int(round((V1 - V0) / h)) + 1)
    Us = U0 + h * np.arange(int(round((U1 - U0) / h)) + 1)
    gV = lambda V, U: float(prof(hb._jets(V, U)[0])["b"]["g"][0]) * V
    dUR = np.array([[0.0] * len(Vs), [gV(V, U0) for V in Vs], [0.0] * len(Vs)])
    dUL = np.array([[0.0] * len(Us), [gV(V0, U) for U in Us], [0.0] * len(Us)])
    ul, ur = ray_data("b", RECT_C, h=h, amp=1.0)
    e_r, _ = ray_residual(dUR, (Vs, U0), "V")
    e_l, _ = ray_residual(dUL, (Us, V0), "U")
    _, s_r = ray_residual(ur, (Vs, U0), "V")
    _, s_l = ray_residual(ul, (Us, V0), "U")
    print(f"C2 (Y_b): U = {U0:g} ray {e_r / s_r:.3e}, V = {V0:g} ray {e_l / s_l:.3e}")
    fields = lambda V, U, xi, dxi, kind, rho=None: (0.0, gV(V, U), 0.0)
    w = 0.0
    kc = hb._chart()
    for V, U in C3_POINTS:
        B0, Bp, Bm = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
        hs.coefK(V, U, kc.par, kc.tab, 0.0, B0, Bp, Bm)
        r1, _ = _res_vec(V, U, "b", 0.01, B0, Bp, Bm)
        r2, _ = _res_vec(V, U, "b", 0.02, B0, Bp, Bm)
        fields = true_fields
        _, scl = _res_vec(V, U, "b", 0.01, B0, Bp, Bm)
        fields = lambda V, U, xi, dxi, kind, rho=None: (0.0, gV(V, U), 0.0)
        w = max(w, float(np.max(np.abs((16 * r1 - r2) / 15))) / scl)
    fields = true_fields
    print(f"C3 (Y_b): {w:.3e}")
    h = 0.01
    Vs = RECT[0] + h * np.arange(int(round((RECT[1] - RECT[0]) / h)) + 1)
    xi = hb.xi_line(Vs, RECT[2], RECT[0])
    dev = 0.0
    for j, V in enumerate(Vs):
        rho, _ = hb._jets(V, RECT[2])
        R, A, Ap = math.sqrt(1 + rho * rho), hb.sc.A_(rho), hb.sc.Ap_(rho)
        dev = max(dev, 2 * abs(xi[0, j] * A * rho / (2 * R)), 2 * abs(xi[0, j] * A / (SQ2 * R * R)), 2 * abs(0.5 * Ap * xi[0, j] + K * RECT[2] * xi[1, j]))
    print(f"== xi_off: C0 deviation = max over the ray U = -2 of the dropped terms of the beta = 2 data (xi from horizon_basis.xi_line): {dev:.4e}")
    cf = rm.closed_form()
    print(f"== the readings: I0 = {I0():.13f}")
    print("| Pi | rho | J(rho) | Q_pred = -J/I0 | J_sign: dev from Q_pred | I0_off: dev | pi_off: dev (Y_inf) | pi_off: dev (Y_b) | c2_sign: dev | no_c2: dev |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for Pi in PIS:
        rho, R = rm.rho_R(Pi)
        J = float(hjg(rho)[1][0])
        r2 = rm.rho_R(1.05 * Pi)[0]
        J2 = float(hjg(r2)[1][0])
        print(f"| {Pi:g} | {rho:.4f} | {J:+.6f} | {-J / I0():+.6f} | {2 * abs(J) / I0():.3e} | {abs(J / I0() * (1 - 1 / 1.01)):.3e} | {abs(-J2 / I0() + J / I0()):.3e} | {abs(J2 - J):.3e} | 2 | 1 |")
    return 0


C_CHECKS = [("C0", check_C0), ("C1", check_C1), ("C2", check_C2), ("C3", check_C3), ("S1", check_S1), ("C4", check_C4)]


def run_cchecks():
    for cid, f in C_CHECKS:
        if not want(cid):
            continue
        t1 = time.time()
        f()
        print(f"    ({cid}: {time.time() - t1:.0f} s)", flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# A-series: the evolved data through #322's march and reading
# ----------------------------------------------------------------------------------------------------------------------
BAR_A = 1e-3                                # |a / c2 - Q_pred| (Y_inf), |a / amp - J| (Y_b), their pair change, |c1|, |c2|, |b| over amp (Y_b)
BAR_ALPHA = 1e-2                            # |alpha - 1| of Y_inf
BAR_A3 = 1e-8                               # linearity of the evolution over amp
BAR_A4 = 1e-4                               # the h^2 ratios are held where the first error of the pair is at least this
_MEM = {}
_SER = {}


def run_planted(kind, h):
    fac = 1.01 if (MUT == "I0_off" and kind == "inf") else 1.0
    key = f"planted|{kind}|{h}|{fac}|{RECT}|{AMP}|{rm.PCAP}|{PIS_ALL}|{rm.NW}"
    if key not in _MEM:
        def go():
            t0 = time.time()
            UL, UR = ray_data(kind, RECT, h, AMP)
            print(f"    ({kind} h = {h}: data built in {time.time() - t0:.0f} s)", flush=True)
            return rm.stream_run(UL, UR, RECT, h, PIS_ALL, CEN)
        _MEM[key] = rm.cached(key, go)
    return _MEM[key]


def planted_series(kind):
    if kind not in _SER:
        out = []
        for h in HL:
            ro = run_planted(kind, h)
            cs = rm.c_read(ro, "g")
            out.append((ro, cs, [rm.series(ro, k, cs) for k in range(len(PIS_ALL))]))
        _SER[kind] = out
    return _SER[kind]


def J_pred(rho):
    return (-1.0 if MUT == "J_sign" else 1.0) * rm.closed_form()["J"](rho)


def raw_fits(runs, k):
    """(a, b, d) of Y_rem / R = aV + b + d/V over the window at each h (no Richardson), and c2 of each."""
    fits = []
    for r in runs:
        j, V, w = r[2][k]
        fits.append(rm.fit_poly3(V, w)[:3])
    return fits


def ratio_ok(errs):
    """the h^2 ratio of consecutive errors in BAR_RATIO where the first error of the pair is >= BAR_A4; the others are reported."""
    out, ok = [], True
    for e1, e2 in zip(errs[:-1], errs[1:]):
        r = e1 / max(e2, 1e-300)
        held = e1 >= BAR_A4
        out.append(f"{r:.2f}" + ("" if held else " (floor)"))
        if held and not (rm.BAR_RATIO[0] <= r <= rm.BAR_RATIO[1]):
            ok = False
    return ok, out


def check_A0():
    runs = planted_series("ref")
    c2 = abs(rm.rich(runs[1][1][1], runs[2][1][1]))
    ok, outs = True, []
    for k in range(len(PIS)):
        fl = []
        for r in runs:
            j, V, w = r[2][k]
            m = (V >= VA) & (V <= VB)
            fl.append(float(np.max(np.abs(w[m]) / (abs(r[1][1]) * V[m]))))
        R2 = rm.rich_series(runs[1][2][k], runs[2][2][k])
        m = (R2[1] >= VA) & (R2[1] <= VB)
        fr = float(np.max(np.abs(R2[2][m]) / (c2 * R2[1][m])))
        rt = [fl[0] / fl[1], fl[1] / fl[2]]
        ok = ok and all(rm.BAR_RATIO[0] <= x <= rm.BAR_RATIO[1] for x in rt) and fr <= rm.BAR_P1
        outs.append(f"Pi {PIS[k]}: raw {', '.join(sci(x) for x in fl)} (ratios {rt[0]:.2f}, {rt[1]:.2f}), Richardson {sci(fr)}")
    check("A0", f"planted zero: Y_ref (amp {AMP:g}) through this builder and the marcher: max |Y_rem/R| / (|c2| V) over V in [{VA:g}, {VB:g}] falls by {rm.BAR_RATIO[0]} to {rm.BAR_RATIO[1]} per halving of h and is "
          f"<= {rm.BAR_P1:.0e} after Richardson", ok, "; ".join(outs) + f"; c2 {c2:.9e}")


def check_A1():
    runs = planted_series("inf")
    c2, c2_1 = rm.rich(runs[1][1][1], runs[2][1][1]), rm.rich(runs[0][1][1], runs[1][1][1])
    ok, outs = abs(c2 / AMP - 1) <= BAR_A, []
    for k in range(len(PIS)):
        an = rm.analyse(runs, k)
        rho = rm.rho_R(PIS[k])[0]
        qp = rm.Q_pred(rho)
        q2, q1 = an["R2"]["a"] / c2, an["R1"]["a"] / c2_1
        al = an["R2"]["alpha"]
        good = abs(q2 - qp) <= BAR_A and abs(q2 - q1) <= BAR_A and abs(al - 1) <= BAR_ALPHA
        ok = ok and good
        outs.append(f"Pi {PIS[k]} (rho {rho:+.4f}): Q {q2:+.6f} pred {qp:+.6f} diff {q2 - qp:+.2e} pair {q2 - q1:+.2e} alpha {al:.5f}")
    check("A1", f"Y_inf: a / c2 (Richardson h = {HL[1]:g}, {HL[2]:g}) against Q_pred = -J/I0 to {BAR_A:.0e}, the pair (h = {HL[0]:g}, {HL[1]:g}) within {BAR_A:.0e}, |c2/amp - 1| <= {BAR_A:.0e}, |alpha - 1| <= {BAR_ALPHA:g}",
          ok, "; ".join(outs) + f"; c2/amp - 1 = {c2 / AMP - 1:+.2e}")


def check_A2():
    runs = planted_series("b")
    cs = [rm.rich(runs[1][1][i], runs[2][1][i]) for i in range(3)]
    ok = max(abs(cs[0]), abs(cs[1]), abs(cs[2])) / AMP <= BAR_A
    outs = []
    for k in range(len(PIS)):
        an = rm.analyse(runs, k)
        rho = rm.rho_R(PIS[k])[0]
        jp = J_pred(rho)
        q2, q1 = an["R2"]["a"] / AMP, an["R1"]["a"] / AMP
        bb = an["R2"]["b"] / AMP
        good = abs(q2 - jp) <= BAR_A and abs(q2 - q1) <= BAR_A and abs(bb) <= BAR_A
        ok = ok and good
        outs.append(f"Pi {PIS[k]} (rho {rho:+.4f}): a/amp {q2:+.6f} J {jp:+.6f} diff {q2 - jp:+.2e} pair {q2 - q1:+.2e} b/amp {bb:+.2e}")
    check("A2", f"Y_b: a / amp against J(rho(Pi)) to {BAR_A:.0e}, the pair within {BAR_A:.0e}, |b|/amp, |c1|/amp, |c2|/amp <= {BAR_A:.0e}", ok, "; ".join(outs)
          + f"; c1/amp {cs[0] / AMP:+.2e}, c2/amp {cs[1] / AMP:+.2e}")


def check_A3():
    ri, rr, rb = planted_series("inf"), planted_series("ref"), planted_series("b")
    i0 = I0()
    worst = 0.0
    for ci, cr, cb in zip(ri, rr, rb):
        for k in range(len(PIS_ALL)):
            wi, wr, wb = ci[2][k], cr[2][k], cb[2][k]
            assert np.array_equal(wi[0], wr[0]) and np.array_equal(wi[0], wb[0])
            worst = max(worst, float(np.max(np.abs(wi[2] - (wr[2] - wb[2] / i0)))) / AMP)
    check("A3", f"linearity: the evolved readings of Y_inf equal those of Y_ref - Y_b / I0 at every node, h and Pi (over amp) <= {BAR_A3:.0e}", worst <= BAR_A3, f"max {sci(worst)}")


def check_A4():
    ok, outs = True, []
    for kind in ("inf", "b"):
        runs = planted_series(kind)
        c2s = [r[1][1] for r in runs]
        for k in range(len(PIS)):
            rho = rm.rho_R(PIS[k])[0]
            fits = raw_fits(runs, k)
            if kind == "inf":
                errs = [abs(f[0] / c2 - rm.Q_pred(rho)) for f, c2 in zip(fits, c2s)]
            else:
                errs = [abs(f[0] / AMP - J_pred(rho)) for f in fits]
            good, rt = ratio_ok(errs)
            ok = ok and good
            outs.append(f"Y{kind} Pi {PIS[k]}: errors {', '.join(sci(e) for e in errs)} ratios {', '.join(rt)}")
    check("A4", f"h^2 convergence of the raw readings (h = {', '.join(f'{x:g}' for x in HL)}): consecutive errors of a/c2 (Y_inf) and a/amp (Y_b) fall by {rm.BAR_RATIO[0]} to {rm.BAR_RATIO[1]} where the first is >= {BAR_A4:.0e}", ok, "; ".join(outs))


A_CHECKS = [("A0", check_A0), ("A1", check_A1), ("A2", check_A2), ("A3", check_A3), ("A4", check_A4)]
SCOPE = ("E0", "E1", "C0", "C1", "C2", "C3", "S1", "C4", "A0", "A1", "A2", "A3", "A4")
DECLARED = {
    "h_sign": {"E1", "C2", "C3", "S1"}, "g_drop": {"E1", "C2", "C3"}, "xi_off": {"C0", "C2", "C3"}, "dF_off": {"C2", "C3"}, "I0_off": {"C4", "A1", "A3", "A4"},
    "J_sign": {"A1", "A2", "A4"}, "pi_off": {"A1", "A2", "A4"}, "c2_sign": {"A0", "A1", "A4"},
}


def run_check():
    t0 = time.time()
    if MUT in KNOWN_R:
        print(f"E, C and S checks not run under {MUT}: it changes only the readings")
    else:
        if want("E0") or want("E1"):
            run_derive()
        run_cchecks()
    if MUT in KNOWN_E + KNOWN_D and MUT != "I0_off":
        print(f"A-series not judged under {MUT}: the data is not a solution, so its evolution would only be a different non-solution")
    else:
        for cid, f in A_CHECKS:
            if want(cid):
                t1 = time.time()
                f()
                print(f"    ({cid}: {time.time() - t1:.0f} s)", flush=True)
    bad = [c for c, ok in RESULTS if not ok]
    print(f"check: {len(RESULTS) - len(bad)} of {len(RESULTS)} pass ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


def run_warm():
    assert CACHE, "--cache=DIR required"
    names = ITEMS or ["ref", "b", "inf"]
    t0 = time.time()
    for n in names:
        for h in HL:
            t1 = time.time()
            ro = run_planted(n, h)
            print(f"{n} h = {h}: {time.time() - t1:.0f} s (march {float(ro['wall']):.0f} s)", flush=True)
    print(f"warm: {len(names)} items ({time.time() - t0:.0f} s)")
    return 0


def run_table():
    cf = rm.closed_form()
    print(f"== I0 = {cf['I0']:.15f}; amp = {AMP:g}; fits over V in [{VA:g}, {VB:g}] of Y_rem/R = a V + b + d/V (Richardson h = {HL[1]:g}, {HL[2]:g}; pair h = {HL[0]:g}, {HL[1]:g})")
    runs = planted_series("inf")
    c2, c2_1 = rm.rich(runs[1][1][1], runs[2][1][1]), rm.rich(runs[0][1][1], runs[1][1][1])
    print(f"== Y_inf: c1 {rm.rich(runs[1][1][0], runs[2][1][0]):+.3e}, c2 {c2:.9e} (c2/amp - 1 = {c2 / AMP - 1:+.2e}), c2' {rm.rich(runs[1][1][2], runs[2][1][2]):+.3e}")
    print("| Pi | rho | a/c2 | -J/I0 | diff | pair change | b/c2 | d/c2 | alpha | fit residual |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for k in range(len(PIS)):
        an = rm.analyse(runs, k)
        rho = rm.rho_R(PIS[k])[0]
        q2, q1, qp = an["R2"]["a"] / c2, an["R1"]["a"] / c2_1, rm.Q_pred(rho)
        print(f"| {PIS[k]:g} | {rho:+.4f} | {q2:+.6f} | {qp:+.6f} | {q2 - qp:+.2e} | {q2 - q1:+.2e} | {an['R2']['b'] / c2:+.2e} | {an['R2']['d'] / c2:+.2e} | {an['R2']['alpha']:.5f} | {an['R2']['res']:.1e} |")
    runs = planted_series("b")
    cs = [rm.rich(runs[1][1][i], runs[2][1][i]) for i in range(3)]
    print(f"== Y_b: c1/amp {cs[0] / AMP:+.3e}, c2/amp {cs[1] / AMP:+.3e}, c2'/amp {cs[2] / AMP:+.3e}")
    print("| Pi | rho | a/amp | J | diff | pair change | b/amp | d/amp | fit residual |")
    print("|---|---|---|---|---|---|---|---|---|")
    for k in range(len(PIS)):
        an = rm.analyse(runs, k)
        rho = rm.rho_R(PIS[k])[0]
        q2, q1, jp = an["R2"]["a"] / AMP, an["R1"]["a"] / AMP, J_pred(rho)
        print(f"| {PIS[k]:g} | {rho:+.4f} | {q2:+.6f} | {jp:+.6f} | {q2 - jp:+.2e} | {q2 - q1:+.2e} | {an['R2']['b'] / AMP:+.2e} | {an['R2']['d'] / AMP:+.2e} | {an['R2']['res']:.1e} |")
    print("== raw errors at each h (no Richardson): Y_inf |a/c2 - Q_pred|, Y_b |a/amp - J|")
    print("| item | Pi | " + " | ".join(f"h = {h:g}" for h in HL) + " |")
    print("|---|---|" + "---|" * len(HL))
    for kind in ("inf", "b"):
        runs = planted_series(kind)
        for k in range(len(PIS)):
            rho = rm.rho_R(PIS[k])[0]
            fits = raw_fits(runs, k)
            errs = [abs(f[0] / r[1][1] - rm.Q_pred(rho)) if kind == "inf" else abs(f[0] / AMP - J_pred(rho)) for f, r in zip(fits, runs)]
            print(f"| {kind} | {PIS[k]:g} | " + " | ".join(sci(e) for e in errs) + " |")
    print("== wall time of the marches (s)")
    for kind in ("ref", "b", "inf"):
        runs = planted_series(kind)
        print(f"| {kind} | " + " | ".join(f"{float(r[0]['wall']):.0f}" for r in runs) + " |")
    return 0


def run_dump(outdir):
    """DIR/graph_data.json (the readings behind the graph) and DIR/series_<item>.npz (Richardson series Y_rem / R at the four Pi, h = 0.000625, 0.0003125, thinned to <= 4000 points)."""
    import json
    os.makedirs(outdir, exist_ok=True)
    cf = rm.closed_form()
    rhos = [rm.rho_R(p)[0] for p in PIS]
    grid = [-0.45 + 0.01 * i for i in range(int(round((1.5 + 0.45) / 0.01)) + 1)]
    out = dict(pis=list(PIS), rho=rhos, h=list(HL), amp=AMP, I0=cf["I0"], curve=dict(rho=grid, J=[cf["J"](r) for r in grid]), items={}, wall={})
    for kind in ("ref", "b", "inf"):
        runs = planted_series(kind)
        out["wall"][kind] = [float(r[0]["wall"]) for r in runs]
        npz = {}
        for k in range(len(PIS_ALL)):
            j, V, w = rm.rich_series(runs[1][2][k], runs[2][2][k])
            st = max(1, len(V) // 4000)
            npz[f"V_{k}"], npz[f"w_{k}"] = V[::st], w[::st]
        np.savez_compressed(os.path.join(outdir, f"series_{kind}.npz"), Pis=np.array(PIS_ALL), **npz)
        if kind == "ref":
            continue
        c2, c2_1 = rm.rich(runs[1][1][1], runs[2][1][1]), rm.rich(runs[0][1][1], runs[1][1][1])
        norm = c2 if kind == "inf" else AMP
        norm1 = c2_1 if kind == "inf" else AMP
        rows = []
        for k in range(len(PIS)):
            an = rm.analyse(runs, k)
            pred = rm.Q_pred(rhos[k]) if kind == "inf" else J_pred(rhos[k])
            fits = raw_fits(runs, k)
            errs = [abs(f[0] / (r[1][1] if kind == "inf" else AMP) - pred) for f, r in zip(fits, runs)]
            rows.append(dict(pi=PIS[k], rho=rhos[k], value=an["R2"]["a"] / norm, pair=an["R1"]["a"] / norm1, pred=pred, err_h=errs, b=an["R2"]["b"] / norm, alpha=an["R2"]["alpha"]))
        out["items"][kind] = dict(c1=rm.rich(runs[1][1][0], runs[2][1][0]), c2=c2 if kind == "inf" else rm.rich(runs[1][1][1], runs[2][1][1]), rows=rows)
    with open(os.path.join(outdir, "graph_data.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"dump: {outdir}")
    return 0


def run_mutations(raw, prefix):
    bad = 0
    for name in KNOWN:
        path = os.path.join(raw, f"{prefix}{name}.log")
        if not os.path.exists(path):
            print(f"{name}: no log {path}")
            bad += 1
            continue
        fired = set()
        for line in open(path):
            if line.startswith("[FAIL] "):
                fired.add(line[7:].split(":")[0])
        inscope = {c for c in fired if c in SCOPE}
        ok = inscope == DECLARED.get(name)
        bad += 0 if ok else 1
        print(f"{name}: fired {sorted(inscope)}; declared {sorted(DECLARED.get(name, []))}; {'equal' if ok else 'DIFFERENT'}")
    print(f"{len(KNOWN) - bad} of {len(KNOWN)} fired sets equal the declared ones")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = next((a for a in _ARGV[1:] if not a.startswith("--")), "check")
    if cmd == "derive":
        sys.exit(run_derive())
    if cmd == "predict":
        sys.exit(run_predict())
    if cmd == "cchecks":
        run_cchecks()
        bad = [c for c, ok in RESULTS if not ok]
        print(f"cchecks: {len(RESULTS) - len(bad)} of {len(RESULTS)} pass")
        sys.exit(1 if bad else 0)
    if cmd == "check":
        sys.exit(run_check())
    if cmd == "warm":
        sys.exit(run_warm())
    if cmd == "table":
        sys.exit(run_table())
    if cmd == "dump":
        sys.exit(run_dump([a for a in _ARGV[1:] if not a.startswith("--")][1]))
    if cmd == "mutations":
        pos = [a for a in _ARGV[1:] if not a.startswith("--")]
        sys.exit(run_mutations(pos[1], pos[2]))
    sys.exit(f"unknown command {cmd}")
