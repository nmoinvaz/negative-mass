#!/usr/bin/env python3
"""The static amplitude y1 of smooth c = -1 data read from the slice at S (#335).

y11 is the coefficient of V U in the Taylor series of Y = dr - g dphi at the bifurcation surface S (V = U = 0) of the Kruskal chart (D6 of
horizon_sector.py). It is read from the evolved data on the slice V + U = 0 (route A) and, as cross-checks, on the line V = U (route B), as a mixed
second derivative (route C), from dr and dphi (route D) and from the constraint at S (route E), and compared with #322's static amplitude y1 = b R / f0 through y11 = -G0 y1. The design,
the relation and the verdict rule are the first section of static_amplitude.md. horizon_sector.py, horizon_basis.py, remainder.py and full_slice.py are
imported unchanged.

    static_amplitude.py plants [--only=P0,..] [--mutate=NAME]       planted truth through the readers (P0 to P6; P1 evolves)
    static_amplitude.py refs                                        the references: #322's series refit, #279's class R refit
    static_amplitude.py data [--cache=DIR] [--hs=h,h,h]             the 13 data at three h: routes, convergence, c's, the verdict of acceptance 1 (E1 to E4, E7, E8)
    static_amplitude.py datumR                                      #258's datum R from its exact slice values against #279's refit (E6)
    static_amplitude.py check [--cache=DIR]                         all of the above; exit 1 when a control fails
    static_amplitude.py mutations DIR PREFIX                        fired sets of the stored logs DIR/PREFIX<name>.log against the declared ones

Mutations: s2_sign fd_w1 no_gphi g_off G0_off f0_W pi_off plant_dphi ref_aVb R_G.
Python: ~/Source/negative-mass-venv314/bin/python (versions in static_amplitude.md).
"""
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_ARGV = sys.argv
sys.argv = sys.argv[:1]                     # the imported modules parse --mutate / --only themselves
import horizon_sector as hs  # noqa: E402
import remainder as rem  # noqa: E402
import full_slice as fs  # noqa: E402
sys.argv = _ARGV


def opt(name, default=None):
    return next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith(f"--{name}=")), default)


MUT = opt("mutate")
ONLY = opt("only").split(",") if opt("only") else None
CACHE = opt("cache")
RAW322 = opt("raw322", os.path.expanduser("~/Source/negative-mass-raw/I322-mac"))
RAW279 = opt("raw279", os.path.expanduser("~/Source/negative-mass-raw/I279-negative-mass-sprite1"))
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "check")
KNOWN = ("s2_sign", "fd_w1", "no_gphi", "g_off", "G0_off", "f0_W", "pi_off", "plant_dphi", "ref_aVb", "R_G")
assert MUT is None or MUT in KNOWN, MUT

C = -1.0
SQ2 = math.sqrt(2.0)
KAPPA = 2.0 / math.pi
RECT = (-0.1, 0.12, -2.0, 0.12)             # V0, V1, U0, U1: #322's rays V = -0.1 and U = -2, cut to the domain of dependence of the window at S
HL = tuple(float(x) for x in opt("hs", "0.00125,0.000625,0.0003125").split(","))
WH = 1 if MUT == "fd_w1" else 4             # half-width of the stencil of the primary reading
WS = (3, 5)                                 # other half-widths: part of the reading error
WMAX = 6                                    # nodes kept on each side of S on the line V = U
NWIN = 0.1                                  # half-length of the slice kept
BAR = 1e-3                                  # the issue's bar
BAR_P = 1e-8                                # planted readers (P0, P3)
BAR_E1 = 1e-5                               # routes A to E agree, relative to |y11|
BAR_SPREAD = 0.1                            # #322's D2: spread of y1 over the three Pi, over the mean
BAR_RR = 1e-8                               # datum R: |y11|
BAR_G = 1e-6                                # datum G of #258: |y11| >= (the reader can fire)
BAR_CC = 1e-6                               # c1, c2, c2' of the lines against #322's, relative to the largest of the three
TOL_E2 = 0.3                                # Cauchy ratio of route A: 4 +- TOL_E2
BAR_E8 = 1e-4                               # L and G: same local data (y11, c1, c2, c2', dphi(S)) to this relative size
G0T = rem.G0()                              # the true G0
G0 = G0T * (1.01 if MUT == "G0_off" else 1.0)
GCO = 0.0 if MUT == "no_gphi" else (1.01 if MUT == "g_off" else 1.0)
KC = rem.kchart()
PIS = (-0.1, 0.5, 1.0)
RESULTS = []


def sci(x):
    return f"{x:+.4e}"


def want(cid):
    return ONLY is None or any(cid == o or cid.startswith(o) for o in ONLY)


def check(cid, text, ok, detail="", control=True):
    RESULTS.append((cid, bool(ok), control))
    tag = "pass" if ok else ("FAIL" if control else "NOT MET")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def rich(a, b):
    return (4.0 * b - a) / 3.0


# ----------------------------------------------------------------------------------------------------------------------
# the readers: y11 from values of Y on a line through S
# ----------------------------------------------------------------------------------------------------------------------
_W = {}


def stencil(order, w, h):
    key = (order, w, h)
    if key not in _W:
        ks = np.arange(-w, w + 1)
        _W[key] = np.linalg.inv(np.vander(ks, 2 * w + 1, increasing=True).astype(float))[order] * math.factorial(order) / h ** order
    return _W[key]


def deriv(line, h, order, w):
    j = len(line) // 2
    return float(stencil(order, w, h) @ line[j - w: j + w + 1])


def y11_A(YT, h, w=None):
    """Y(V = s, U = -s) = c1 + (c2 - c2') s - y11 s^2 + ..., so y11 = -Y_TT / 2 (mutation s2_sign: +)."""
    return (0.5 if MUT == "s2_sign" else -0.5) * deriv(YT, h, 2, WH if w is None else w)


def y11_B(YN, h, w=None):
    """Y(V = t, U = t) = c1 + (c2 + c2') t + y11 t^2 + ..., so y11 = Y_NN / 2."""
    return 0.5 * deriv(YN, h, 2, WH if w is None else w)


def y11_C(YT, YN, h, w=None):
    """Y_VU = (Y_NN - Y_TT) / 4."""
    w = WH if w is None else w
    return 0.25 * (deriv(YN, h, 2, w) - deriv(YT, h, 2, w))


def y11_D(drT, drN, dphiS, h, w=None):
    """Y_VU = dr_VU + (G0 / sqrt2) dphi(S): g = rho R / sqrt2 with rho = -G0 V U + ... has g_VU = -G0 / sqrt2 and g = g_V = g_U = 0 at S."""
    w = WH if w is None else w
    return 0.25 * (deriv(drN, h, 2, w) - deriv(drT, h, 2, w)) + G0 / SQ2 * dphiS


def consts_S():
    """E(S) and beta = (E V1 R + sqrt2 G0) / 2 at S (R = 1, rho = 0): the slice constraint dr'' + P dr' + Q dr = -E V1 r dphi at s = 0 has P = 0, Q = 2 E (V0 = 1, r = 1)."""
    j = hs.jetsK(0.0, 0.0, KC.par, KC.tab, 0.0)
    return j[10], 0.5 * (j[10] * j[8] * j[2] + SQ2 * G0)


def y11_E(c1, dphiS):
    """route E: Y_TT = dr_TT - g_TT dphi(S) with g_TT = sqrt2 G0 and dr_TT = -Q dr - E V1 r dphi at S, so y11 = -Y_TT / 2 = E(S) c1 + beta dphi(S)."""
    E0, beta = consts_S()
    return E0 * c1 + beta * dphiS


def readings(d, h):
    YT, YN, c1, p = YT_of(d), YN_of(d), None, None
    j = len(YT) // 2
    c1, p = float(YT[j]), float(d["pT"][j])
    out = dict(A=y11_A(YT, h), B=y11_B(YN, h), C=y11_C(YT, YN, h), D=y11_D(d["drT"], d["drN"], p, h), E=y11_E(c1, p))
    out["Aw"] = [y11_A(YT, h, w) for w in WS]
    out["Cw"] = [y11_C(YT, YN, h, w) for w in WS]
    return out


def c_read(d, h):
    """c1, c2, c2' from the lines: dY/ds on the slice is c2 - c2', dY/dt on the line V = U is c2 + c2'."""
    YT, YN = YT_of(d), YN_of(d)
    aT, aN = deriv(YT, h, 1, 4), deriv(YN, h, 1, 4)
    return float(YT[len(YT) // 2]), 0.5 * (aN + aT), 0.5 * (aN - aT)


# ----------------------------------------------------------------------------------------------------------------------
# the lines through S of an evolved (or planted) array
# ----------------------------------------------------------------------------------------------------------------------
def g_of(V, U):
    x, d, r = hs.jetsK(V, U, KC.par, KC.tab, 0.0)[:3]
    return x * r / SQ2


def lines_from(Uarr, h):
    """raw lines of an array: dr, dphi and g along the slice V = s, U = -s (|s| <= NWIN; T) and the line V = U = t (|t| <= WMAX h; N)."""
    V0, U0 = RECT[0], RECT[2]
    j0, i0 = int(round(-V0 / h)), int(round(-U0 / h))
    n = int(round(NWIN / h))
    kT = np.arange(-n, n + 1)
    kN = np.arange(-WMAX, WMAX + 1)
    return dict(drT=np.array([Uarr[0, j0 + k, i0 - k] for k in kT]), drN=np.array([Uarr[0, j0 + k, i0 + k] for k in kN]),
                pT=np.array([Uarr[2, j0 + k, i0 - k] for k in kT]), pN=np.array([Uarr[2, j0 + k, i0 + k] for k in kN]),
                gT=np.array([g_of(k * h, -k * h) for k in kT]), gN=np.array([g_of(k * h, k * h) for k in kN]), h=h)


def YT_of(d):
    return d["drT"] - GCO * d["gT"] * d["pT"]


def YN_of(d):
    return d["drN"] - GCO * d["gN"] * d["pN"]


def run_datum(name, spec, h):
    """raw lines of datum `name` at step h; evolved once and cached (no mutation acts on the evolution)."""
    fn = os.path.join(CACHE, f"{name}_{h}.npz") if CACHE else None
    if fn and os.path.exists(fn):
        return dict(np.load(fn))
    t0 = time.time()
    su = hs.KSetup(C, h, *RECT, spec, kc=KC)
    Uarr = su.run()
    d = lines_from(Uarr, h)
    d["wall"] = np.array(time.time() - t0)
    del Uarr
    if fn:
        os.makedirs(CACHE, exist_ok=True)
        np.savez(fn, **d)
    return d


# ----------------------------------------------------------------------------------------------------------------------
# f0: the regular static solution of #262's equation at W = 0 (Y = rho + ...), and the references
# ----------------------------------------------------------------------------------------------------------------------
_F0 = {}


def f0_fn(W2=0.0):
    """rho -> f0(rho), vanishing linearly at the horizon: DOP853 from |rho| = 1e-4 (series rho + rho^3 / 6 below). W2 = W^2 of #262's equation."""
    from scipy.integrate import solve_ivp
    if W2 in _F0:
        return _F0[W2]

    def rhs(r, y):
        A, Ap = rem._A(r), rem._Ap(r)
        R2 = 1 + r * r
        P = 2 / r - Ap / A
        Q = 1 / R2 ** 2 - Ap / (A * r * R2) - 2 / (A * R2) + W2 / A ** 2
        return [y[1], P * y[1] + Q * y[0]]
    sols = {s: solve_ivp(rhs, [s * 1e-4, rend], [s * 1e-4, 1.0], method="DOP853", rtol=1e-12, atol=1e-18, dense_output=True)
            for s, rend in ((1.0, 6.0), (-1.0, -0.95))}

    def f(rho):
        rho = float(rho)
        return rho + rho ** 3 / 6.0 if abs(rho) < 1e-4 else float(sols[1.0 if rho > 0 else -1.0].sol(rho)[0])
    _F0[W2] = f
    return f


def f0_reader():
    return f0_fn(0.09 if MUT == "f0_W" else 0.0)


def rho_R_of(Pi):
    return rem.rho_R(Pi * (1.05 if MUT == "pi_off" else 1.0))


WINS = ((6.0, 24.0), (8.0, 24.0), (10.0, 24.0), (12.0, 24.0))
MODELS = ("aVbd", "aVbdd2")
CHOICES = [(w_, m_) for w_ in WINS for m_ in MODELS]
PRIMARY = ((8.0, 24.0), "aVbd")


def fit_b(V, w, win, model):
    """the constant b of w = a V + b + d / V (+ e / V^2) over win."""
    m = (V >= win[0]) & (V <= win[1])
    X, Y = V[m], w[m]
    cols = [X, np.ones_like(X)] + ([] if model == "aVb" else [1.0 / X]) + ([1.0 / X ** 2] if model == "aVbdd2" else [])
    return float(np.linalg.lstsq(np.vstack(cols).T, Y, rcond=None)[0][1])


def y1_choices(Vs, ws, Pis):
    """y1 = b R / f0(rho) per Pi (rows) and fit choice (columns of CHOICES)."""
    f0 = f0_reader()
    out = np.zeros((len(Pis), len(CHOICES)))
    for k, Pi in enumerate(Pis):
        rho, R = rho_R_of(Pi)
        for c, (win, mod) in enumerate(CHOICES):
            out[k, c] = fit_b(Vs[k], ws[k], win, "aVb" if MUT == "ref_aVb" else mod) * R / f0(rho)
    return out


def reference(tab):
    """(ybar, e_ref, spread over Pi, primary per Pi): ybar is the mean over the Pi of the primary choice, e_ref the largest |y1 - ybar| over all choices and Pi."""
    prim = tab[:, CHOICES.index(PRIMARY)]
    ybar = float(prim.mean())
    return ybar, float(np.max(np.abs(tab - ybar))), float((prim.max() - prim.min()) / abs(ybar)), prim


def ref322(name):
    """#322's stored series of datum `name` (I322-mac/runs/r1/series): (ybar, e_ref, spread, primary per Pi, (c1, c2, c2') of the Richardson of its two finest h)."""
    z = np.load(os.path.join(RAW322, "runs", "r1", "series", f"series_{name}.npz"))
    assert np.allclose([float(p) for p in z["Pis"][:3]], PIS)
    tab = y1_choices([z[f"V_{k}"] for k in range(3)], [z[f"w_{k}"] for k in range(3)], PIS)
    cs = tuple(float(rich(z[k][1], z[k][2])) for k in ("c1", "c2", "c2p"))
    return reference(tab) + (cs,)


def table322():
    """{(datum, Pi): y1} of #322's recorded table (remainder_output.txt, column 'static y1')."""
    out = {}
    with open(os.path.join(HERE, "remainder_output.txt")) as f:
        for ln in f:
            p = [x.strip() for x in ln.strip().strip("|").split("|")]
            if len(p) == 12 and p[1] in ("-0.1", "0.5", "1"):
                out[(p[0], float(p[1]))] = float(p[11])
    return out


XS279 = (-0.5, 0.0, 0.5, 1.0)
WINS279 = ((6.0, 20.0), (8.0, 20.0), (10.0, 20.0), (12.0, 20.0))


def ref279():
    """#279's class R at four observers (cache/R_<h>.npz, Richardson of h = 0.0025, 0.00125): y1 = b / f0(rho) with b the constant of Y = a e^{kappa t} + b + d e^{-kappa t},
    over the windows of #279 (primary (8, 20)). Returns (ybar over the observers, e_ref, b / f0 table (4 x windows), b of x = 0 at the primary window)."""
    a = np.load(os.path.join(RAW279, "cache", "R_0.0025.npz"))
    b = np.load(os.path.join(RAW279, "cache", "R_0.00125.npz"))
    f0 = f0_reader()
    tab, bx0 = np.zeros((4, len(WINS279))), None
    for ix in range(4):
        n = min(len(a["t"][ix]), len(b["t"][ix][::2]))
        t = b["t"][ix][::2][:n]
        Y = (4.0 * b["Y"][ix][::2][:n] - a["Y"][ix][:n]) / 3.0
        assert abs(float(b["xs"][ix]) - XS279[ix]) < 1e-12
        rho = rem.rho_R(math.exp(2 * KAPPA * XS279[ix]) * (1.05 if MUT == "pi_off" else 1.0))[0]
        for c, (t1, t2) in enumerate(WINS279):
            m = (t >= t1) & (t <= t2)
            M = np.vstack([np.exp(KAPPA * t[m]), np.ones(m.sum()), np.exp(-KAPPA * t[m])]).T
            wt = 1.0 / np.abs(Y[m])
            cs = np.linalg.norm(M * wt[:, None], axis=0)
            co = np.linalg.lstsq(M * wt[:, None] / cs, Y[m] * wt, rcond=1e-13)[0] / cs
            tab[ix, c] = co[1] / f0(rho)
            if ix == 1 and (t1, t2) == (8.0, 20.0):
                bx0 = co[1]
    ybar = float(tab[:, WINS279.index((8.0, 20.0))].mean())
    return ybar, float(np.max(np.abs(tab - ybar))), tab, bx0


# ----------------------------------------------------------------------------------------------------------------------
# the verdict of acceptance 1
# ----------------------------------------------------------------------------------------------------------------------
def verdict(ys, e_S, yref, e_ref, bar=BAR):
    """ys: y1 of the slice, e_S its reading error, yref the reference and e_ref its error (spreads over reading or fit choices, not enclosures).
    met iff (|ys - yref| + e_S + e_ref) / |yref| <= bar; not met (decided) iff (|ys - yref| - e_S - e_ref) / |yref| > bar; otherwise undecided at the bar, not met."""
    d = abs(ys - yref)
    lo, hi = max(0.0, d - e_S - e_ref) / abs(yref), (d + e_S + e_ref) / abs(yref)
    return ("met" if hi <= bar else ("not met (decided)" if lo > bar else "undecided at the bar, not met")), d / abs(yref), lo, hi


# ----------------------------------------------------------------------------------------------------------------------
# planted truth
# ----------------------------------------------------------------------------------------------------------------------
def planted_lines(Yf, phif, h):
    """raw lines of a synthetic Y(V, U) with dphi = phif(V, U) and dr = Y + g dphi (so the mutations of the Y reader act as on evolved data)."""
    n = int(round(NWIN / h))
    kT = np.arange(-n, n + 1)
    kN = np.arange(-WMAX, WMAX + 1)

    def lines(pts):
        p = np.array([phif(V, U) for V, U in pts])
        g = np.array([g_of(V, U) for V, U in pts])
        return np.array([Yf(V, U) for V, U in pts]) + g * p, p, g
    drT, pT, gT = lines([(k * h, -k * h) for k in kT])
    drN, pN, gN = lines([(k * h, k * h) for k in kN])
    return dict(drT=drT, drN=drN, pT=pT, pN=pN, gT=gT, gN=gN, h=h)


def check_P0():
    """synthetic Y with a known y11 and a smooth dphi. (i) obeying the horizon law (y20 = y02 = 0): a polynomial and the bump amp exp(V U / w^2), w = 0.03, whose V U coefficient is amp / w^2:
    all routes recover y11 + amp / w^2. (ii) with the law broken by kk (V^2 + U^2): routes C and D still recover it, A and B are off by -2 kk and +2 kk."""
    h = 0.00125
    y11, amp, w, p, kk = 0.37, 2e-3, 0.03, 0.3, 0.17

    def Yf(V, U):
        return 0.2 + 0.5 * V - 0.3 * U + y11 * V * U + 0.21 * V ** 2 * U - 0.4 * V * U ** 2 + 0.15 * V ** 2 * U ** 2 + amp * math.exp(V * U / w ** 2)

    def Yk(V, U):
        return Yf(V, U) + kk * (V ** 2 + U ** 2)
    phi = lambda V, U: p + 0.2 * V - 0.1 * U
    truth = y11 + amp / w ** 2
    r, rk = readings(planted_lines(Yf, phi, h), h), readings(planted_lines(Yk, phi, h), h)
    e1 = {k: abs(r[k] - truth) / abs(truth) for k in "ABCD"}
    e2 = dict(C=abs(rk["C"] - truth) / truth, D=abs(rk["D"] - truth) / truth, A=abs(rk["A"] - (truth - 2 * kk)) / truth, B=abs(rk["B"] - (truth + 2 * kk)) / truth)
    check("P0", f"synthetic Y (y11 {y11} plus a bump of width {w}: V U coefficient {truth:+.6f}), dphi(S) = {p}: (i) routes A to D recover it to {BAR_P:g}; (ii) with y20 = y02 = {kk}: C and D recover it, "
          f"A and B are off by -+2 {kk} to {BAR_P:g}", max(e1.values()) <= BAR_P and max(e2.values()) <= BAR_P, "(i) " + ", ".join(f"{k} {v:.1e}" for k, v in e1.items()) + "; (ii) " + ", ".join(f"{k} {v:.1e}" for k, v in e2.items()))


EPS_P = 1e-3


def plant_f0(h, eps=EPS_P):
    f0 = f0_fn(0.0)

    def Yf(V, U):
        return eps * f0(hs.jetsK(V, U, KC.par, KC.tab, 0.0)[0])
    return planted_lines(Yf, lambda V, U: 1e-3 * (1.0 + 0.5 * V - 0.4 * U), h)


def check_P2():
    """array-level plant Y = eps f0(rho(V, U)) with dphi != 0: y11 = -G0 eps (f0 = rho + ..., rho = -G0 V U + ...), so y1 = -y11 / G0 = eps (routes A to D)."""
    h = 0.00125
    r = readings(plant_f0(h), h)
    truth = -G0T * EPS_P
    errs = {k: abs(r[k] - truth) / abs(truth) for k in "ABCD"}
    ey = abs(-r["A"] / G0 - EPS_P) / EPS_P
    check("P2", f"planted Y = eps f0(rho), eps = {EPS_P:g}, dphi(S) = {1e-3:g}: y11 = -G0 eps (routes A to D) and y1 = -y11 / G0 = eps to 1e-7", max(errs.values()) <= 1e-7 and ey <= 1e-7,
          ", ".join(f"{k} {sci(r[k])} (rel {errs[k]:.1e})" for k in "ABCD") + f"; y1 rel {ey:.1e}")


def planted_series(eps=EPS_P):
    f0, V = f0_fn(0.0), np.linspace(4.0, 24.0, 4000)
    Vs, ws = [], []
    for Pi in PIS:
        rho, R = rem.rho_R(Pi)
        Vs.append(V)
        ws.append(0.01 * V + eps * f0(rho) / R + 0.05 / V)
    return Vs, ws


def check_P3():
    """series-level plant w = a V + eps f0(rho) / R + d / V at the three Pi: the reference reader returns eps at every Pi and fit choice."""
    tab = y1_choices(*planted_series(), PIS)
    err = float(np.max(np.abs(tab - EPS_P)) / EPS_P)
    check("P3", f"planted w = a V + eps f0(rho) / R + d / V (eps = {EPS_P:g}): the reference reader returns eps at Pi = -0.1, 0.5, 1 and every fit choice to {BAR_P:g}", err <= BAR_P,
          f"max relative error {err:.2e}; per Pi {', '.join(f'{float(np.max(np.abs(tab[k] - EPS_P)) / EPS_P):.1e}' for k in range(3))}")


def check_P4():
    """the comparison of acceptance 1 on planted data with the same truth on both sides (P2's slice, P3's series): met with the right f0, not with a wrong one."""
    h = 0.00125
    r = readings(plant_f0(h), h)
    e_S = max(abs(r["A"] - x) for x in r["Aw"] + r["Cw"] + [r["B"], r["C"], r["D"]]) / G0
    ybar, e_ref, spread, prim = reference(y1_choices(*planted_series(), PIS))
    v, rel, lo, hi = verdict(-r["A"] / G0, e_S, ybar, e_ref)
    check("P4", "planted comparison: y1 of the slice (P2) against y1 of the series (P3), same truth: verdict met", v == "met",
          f"{v}; |dy1| / |y1| {rel:.2e}, bounds [{lo:.2e}, {hi:.2e}], e_S {e_S:.1e}, e_ref {e_ref:.1e}, spread over Pi {spread:.2e}")


def check_P1():
    """exact pure-gauge solutions (xi, eta polynomials, amplitude eps) have y11 = 0 (Y_gauge = -H(Pi) (xi U + eta V), H(0) = 0). (a) the readers on the exact array give |y11| <= 1e-12 G0 eps;
    (b) evolved from the exact rays at h = 0.00125, 0.000625 the reading falls by 4 +- 0.3 (second order); (c) its Richardson value is <= 1e-5 G0 eps."""
    eps = 1e-3

    def xi_f(V):
        return eps * (0.5 + 0.8 * V + 0.3 * V ** 2 - 0.2 * V ** 3), eps * (0.8 + 0.6 * V - 0.6 * V ** 2)

    def eta_f(U):
        return eps * (-0.4 + 0.7 * U + 0.25 * U ** 2), eps * (0.7 + 0.5 * U)
    lx, ev_r = [], []
    for h in (0.00125, 0.000625):
        V0, V1, U0, U1 = RECT
        Nv, Nu = int(round((V1 - V0) / h)), int(round((U1 - U0) / h))
        ex = hs.gauge_arrays_K(KC, V0, U0, h, h, Nv, Nu, xi_f, eta_f)
        UL, UR = ex[:, 0, :].copy(), ex[:, :, 0].copy()
        if MUT == "plant_dphi":
            UL[2] = 0.0
            UR[2] = 0.0
        ev = hs.march_K(UL, UR, V0, U0, KC.par, KC.tab, h, h)
        lx.append(max(abs(readings(lines_from(ex, h), h)[k]) for k in "ABCD") / (G0T * eps))
        ev_r.append(readings(lines_from(ev, h), h))
        del ex, ev
    ra = abs(ev_r[0]["A"]) / max(abs(ev_r[1]["A"]), 1e-300)
    rich_ = max(abs(rich(ev_r[0][k], ev_r[1][k])) for k in "ABCD") / (G0T * eps)
    ok = max(lx) <= 1e-12 and abs(ra - 4.0) <= 0.3 and rich_ <= 1e-5
    check("P1", "exact gauge solutions (y11 = 0): exact array |y11| <= 1e-12 G0 eps, evolved reading falls by 4 +- 0.3 from h = 0.00125 to 0.000625, Richardson value <= 1e-5 G0 eps", ok,
          f"exact array {max(lx):.1e}; evolved A {', '.join(sci(r['A']) for r in ev_r)} (D {', '.join(sci(r['D']) for r in ev_r)}), ratio {ra:.2f}; Richardson {rich_:.1e}")


def y11_slice_exact(d, sp=0.005):
    """route A on the exact slice values of a full_slice datum (spacing 0.005, 9 points) and the same with half-widths 2, 3."""
    Ys = np.array([d.Y(k * sp) for k in range(-4, 5)])
    return -0.5 * deriv(Ys, sp, 2, 4), [-0.5 * deriv(Ys, sp, 2, w) for w in (2, 3)]


def check_P5():
    """datum R of #258 has Y = 0 on |s| <= 0.5 (E7 of full_slice.py), so y11 = 0 by the reader on its exact slice values (spacing 0.005). Datum G of #258 (dphi(S) != 0) is the control that the reader fires
    and carries the constraint identity on exact values: y11 = E(S) dr(S) + beta dphi(S) to 1e-8."""
    res = {}
    for nm in ("R", "G"):
        d = fs.datum("G" if (MUT == "R_G" and nm == "R") else nm)
        res[nm] = (y11_slice_exact(d)[0], y11_E(d.ev(0.0)[0], d.dphi.f(0.0)))
    ident = abs(res["G"][0] - res["G"][1]) / abs(res["G"][1])
    ok = abs(res["R"][0]) <= BAR_RR and abs(res["G"][0]) >= BAR_G and ident <= 1e-8
    check("P5", f"y11 of #258's datum R from its exact slice values is 0 (|y11| <= {BAR_RR:g}); that of datum G is not (|y11| >= {BAR_G:g}) and equals E(S) dr(S) + beta dphi(S) to 1e-8", ok,
          f"R {sci(res['R'][0])}, G {sci(res['G'][0])}, route E on G {sci(res['G'][1])}, relative difference {ident:.1e}")


def check_P6():
    """the constants of route E in closed form: E(S) = G0 / kappa and beta = -G0 / sqrt2, so y1 of the slice, -y11 / G0, is dphi(S) / sqrt2 - c1 / kappa."""
    E0, beta = consts_S()
    e1, e2 = abs(E0 / (G0T / KAPPA) - 1.0), abs(beta / (-G0T / SQ2) - 1.0)
    check("P6", "E(S) = G0 / kappa and beta = (E V1 + sqrt2 G0) / 2 = -G0 / sqrt2 at S to 1e-9 (background table)", max(e1, e2) <= 1e-9, f"E(S) {E0:.12f} ({e1:.1e}), beta {beta:.12f} ({e2:.1e})")


# ----------------------------------------------------------------------------------------------------------------------
# references
# ----------------------------------------------------------------------------------------------------------------------
NAMES11 = ("A0", "A1R", "A1L", "L", "G", "Lm", "Gb", "rand0", "rand1", "rand2", "rand3")
EXTRA = ("Rb", "R")


def check_E0():
    rec = table322()
    worst, n = 0.0, 0
    for name in NAMES11 + EXTRA:
        prim = ref322(name)[3]
        for k, Pi in enumerate(PIS):
            q = rec[(name, Pi)]
            worst = max(worst, abs(prim[k] - q) / abs(q))
            n += 1
    check("E0", f"the refit of #322's stored series (V in [8, 24], a V + b + d / V, y1 = b R / f0) reproduces #322's table of static y1 ({n} values) to 2e-3", worst <= 2e-3, f"worst relative difference {worst:.2e}")


def check_E5():
    ybar, e, tab, bx0 = ref279()
    check("E5", "the refit of #279's class R cache (window (8, 20), x = 0) reproduces #279's b = -1.510e-3 to 1e-3", abs(bx0 + 1.510e-3) / 1.510e-3 <= 1e-3, f"b {sci(bx0)}")


# ----------------------------------------------------------------------------------------------------------------------
# the data
# ----------------------------------------------------------------------------------------------------------------------
def datum_reading(name, spec):
    ds = [run_datum(name, spec, h) for h in HL]
    rd = [readings(d, h) for d, h in zip(ds, HL)]
    best = {k: rich(rd[-2][k], rd[-1][k]) for k in "ABCDE"}
    best["Aw"] = [rich(a, b) for a, b in zip(rd[-2]["Aw"], rd[-1]["Aw"])]
    best["Cw"] = [rich(a, b) for a, b in zip(rd[-2]["Cw"], rd[-1]["Cw"])]
    prev = rich(rd[-3]["A"], rd[-2]["A"]) if len(HL) >= 3 else None
    cs = [c_read(d, h) for d, h in zip(ds, HL)]
    return dict(rd=rd, best=best, prev=prev, pS=float(ds[-1]["pT"][len(ds[-1]["pT"]) // 2]), c=tuple(rich(cs[-2][i], cs[-1][i]) for i in range(3)), wall=[float(d["wall"]) if "wall" in d else 0.0 for d in ds])


def run_data(items):
    out = {}
    for name, spec in items:
        t0 = time.time()
        out[name] = datum_reading(name, spec)
        b = out[name]["best"]
        print(f"  {name:6s} y11 A {sci(b['A'])} B {sci(b['B'])} C {sci(b['C'])} D {sci(b['D'])} E {sci(b['E'])}  y1 = -A/G0 {sci(-b['A'] / G0)}  ({time.time() - t0:.0f} s)", flush=True)
    return out


def check_data(res):
    out = {}
    for name in NAMES11 + EXTRA:
        if name not in res:
            continue
        b, rd = res[name]["best"], res[name]["rd"]
        ybar, e_ref, spread, prim, cr = ref322(name)
        scale = max(abs(b["A"]), 1e-300)
        ra = max(abs(b[k] - b["A"]) for k in "BCDE") / scale
        rw = max(abs(x - b["A"]) for x in b["Aw"] + b["Cw"]) / scale
        if want("E1"):
            check("E1", f"{name}: routes A to E agree on y11 (and half-widths 3, 5) to {BAR_E1:g}", max(ra, rw) <= BAR_E1, f"routes {ra:.1e}, half-widths {rw:.1e}, y11 {sci(b['A'])}")
        if want("E2") and res[name]["prev"] is not None:
            a = [r["A"] for r in rd]
            ratio = abs(a[0] - a[1]) / max(abs(a[1] - a[2]), 1e-300)
            check("E2", f"{name}: the Cauchy ratio of route A over h = {', '.join(f'{h:g}' for h in HL)} is 4 +- {TOL_E2} (second order)", abs(ratio - 4.0) <= TOL_E2,
                  f"ratio {ratio:.2f}, change of the Richardson value {abs(b['A'] - res[name]['prev']) / scale:.1e}")
        if want("E7"):
            cs = res[name]["c"]
            err = max(abs(cs[i] - cr[i]) for i in range(3)) / max(abs(x) for x in cr)
            check("E7", f"{name}: c1, c2, c2' read from the lines agree with #322's (horizon fits, Richardson of its two finest h) to {BAR_CC:g} of the largest", err <= BAR_CC,
                  f"read {', '.join(sci(x) for x in cs)}; #322 {', '.join(sci(x) for x in cr)}; error {err:.1e}")
        e_S = max([abs(x - b["A"]) for x in b["Aw"] + b["Cw"] + [b["B"], b["C"], b["D"], b["E"]]] + [abs(b["A"] - res[name]["prev"]) if res[name]["prev"] is not None else 0.0]) / G0
        y_s = -b["A"] / G0
        v, rel, lo, hi = verdict(y_s, e_S, ybar, e_ref)
        out[name] = (y_s, e_S, ybar, e_ref, v, rel, lo, hi, spread)
        if want("E4") and name in NAMES11:
            check("E4", f"{name}: the reference y1 agrees at the three Pi to {BAR_SPREAD} (spread over the mean, #322's D2)", spread <= BAR_SPREAD, f"spread {spread:.2e}, y1 {', '.join(sci(x) for x in prim)}")
        if want("E3"):
            check("E3", f"{name}: y1 of the slice equals #322's y1 to {BAR:g} (relative)", v == "met",
                  f"{v}; y1 slice {sci(y_s)} +- {e_S:.1e}, #322 {sci(ybar)} +- {e_ref:.1e}, |dy1| / |y1| {rel:.3e}, bounds [{lo:.2e}, {hi:.2e}]" + ("" if name in NAMES11 else " (extra row, c2 = 0)"),
                  control=False)
    if want("E8") and "L" in res and "G" in res:
        L, G = res["L"], res["G"]
        loc = max(abs(L["best"]["A"] - G["best"]["A"]) / abs(G["best"]["A"]), abs(L["c"][1] - G["c"][1]) / abs(G["c"][1]), abs(L["pS"] - G["pS"]) / abs(G["pS"]))
        yL, yG, eL, eG = out["L"][2], out["G"][2], out["L"][3], out["G"][3]
        sep = abs(yL - yG)
        check("E8", f"L and G have the same local data at S (y11, c2, dphi(S)) to {BAR_E8:g}, yet #322's y1 differ by more than 3 times the larger reference error", loc <= BAR_E8 and sep > 3 * max(eL, eG),
              f"local difference {loc:.1e}; y1 {sci(yL)} (L), {sci(yG)} (G): difference {sep / abs(0.5 * (yL + yG)):.3e} of the mean, e_ref {max(eL, eG):.1e}", control=False)
    return out


def check_datumR():
    ybar, e_ref, tab, bx0 = ref279()
    y11, alt = y11_slice_exact(fs.datum("G" if MUT == "R_G" else "R"))
    e_S = max(abs(a - y11) for a in alt) / G0
    y_s = -y11 / G0
    v, rel, lo, hi = verdict(y_s, e_S, ybar, e_ref)
    check("E6", f"#258's datum R: y1 from its slice data equals the value b / f0 of #279's run to {BAR:g}", v == "met",
          f"{v}; y1 slice {sci(y_s)} +- {e_S:.1e}, #279 {sci(ybar)} +- {e_ref:.1e} (windows and observers), b / f0 per observer {', '.join(sci(x) for x in tab[:, WINS279.index((8.0, 20.0))])}, "
          f"bounds [{lo:.2e}, {hi:.2e}]", control=False)


# ----------------------------------------------------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------------------------------------------------
def run_plants():
    for cid, fn in (("P0", check_P0), ("P1", check_P1), ("P2", check_P2), ("P3", check_P3), ("P4", check_P4), ("P5", check_P5), ("P6", check_P6)):
        if want(cid):
            fn()


DECLARED = {
    "s2_sign": ("E1", "P0", "P2", "P4"),
    "fd_w1": ("P0", "P1", "P2"),
    "no_gphi": ("E1", "P0", "P2", "P4"),
    "g_off": ("E1", "P0", "P2", "P4"),
    "G0_off": ("E1", "P0", "P2", "P4", "P5", "P6"),
    "f0_W": ("E0", "E4", "P3", "P4"),
    "pi_off": ("E0", "P3", "P4"),
    "plant_dphi": ("P1",),
    "ref_aVb": ("E0", "P3", "P4"),
    "R_G": ("P5",),
}


def run_mutations(d, prefix):
    """fired sets (ids of the [FAIL] lines) of the logs d/<prefix><mutation>.log against DECLARED (fixed before the runs of record); exit 1 on a mismatch or a missing log."""
    bad = 0
    for m in KNOWN:
        fn = os.path.join(d, f"{prefix}{m}.log")
        if not os.path.exists(fn):
            print(f"[FAIL] {m}: no log {fn}")
            bad += 1
            continue
        got = sorted({ln.split(":")[0][7:] for ln in open(fn) if ln.startswith("[FAIL] ")})
        exp = sorted(DECLARED.get(m, ()))
        ok = got == exp
        bad += not ok
        print(f"[{'pass' if ok else 'FAIL'}] {m}: fired {', '.join(got) or 'nothing'}; declared {', '.join(exp) or 'nothing'}", flush=True)
    sys.exit(1 if bad else 0)


def main():
    if CMD == "mutations":
        run_mutations(*[a for a in sys.argv[1:] if not a.startswith("--")][1:3])
    t0 = time.time()
    print(f"static_amplitude.py {CMD}  mutate={MUT}  hs={HL}  G0 = {G0T:.15f}", flush=True)
    if CMD in ("plants", "check"):
        run_plants()
    if CMD in ("refs", "check"):
        if want("E0"):
            check_E0()
        if want("E5"):
            check_E5()
    if CMD in ("data", "check"):
        res = run_data([it for it in rem.data_items() if it[0] in NAMES11 + EXTRA])
        check_data(res)
    if CMD in ("datumR", "check") and want("E6"):
        check_datumR()
    nf = sum(1 for _, ok, ctl in RESULTS if not ok and ctl)
    nm = sum(1 for _, ok, ctl in RESULTS if not ok and not ctl)
    print(f"{CMD}: {sum(1 for _, ok, _c in RESULTS if ok)} pass, {nf} FAIL, {nm} NOT MET ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
