#!/usr/bin/env python3
"""The rate bound W < K for c < -1 from the factorization at the exact solution, and the throat term for c > -1 (#270).

#212's equation for Y = dR (gauge dphi = 0, e^{Wt}), Y'' = P Y' + Q Y, in x = int d rho/A with u = Y/rho, is
    -u_xx + U u = -W^2 u,      U + K^2 = w^2 + w_x,      w = K - A/(rho R^2),      A = 1 + c R^2 + K (rho + R^2 arctan rho),  K = -2c/pi,
that is H + K^2 = Af^dag Af, Af f = -f_x + w f, Af^dag f = f_x + w f (Af is the operator; A = A(rho) is the metric function).  psi_0 = R e^{Kx}/rho = Y_ref/rho solves Af psi_0 = 0.
The pointwise identity  (K^2 - W^2) u^2 = (Af u)^2 + (u Af u)_x  gives, on the static region minus |rho| < d,
    (K^2 - W^2) N_out(d) = D_out(d) + B(d),     N_out = int u^2 dx,  D_out = int (Af u)^2 dx,  B(d) = [u Af u]_{-d} - [u Af u]_{+d}   (the throat term).
For c < -1 the static region is rho > rho_h > 0, there is no throat, B = 0 and the integrals are positive: W < K.  For c > -1 it contains rho = 0,
u = Y/rho ~ Y(0)/rho, B(d) = 2 (K^2 - W^2) Y(0)^2/((1 + c) d) + O(d), and the Hadamard finite part N = lim (N_out - 2 Y(0)^2/((1 + c) d)) obeys
(K^2 - W^2) N = D = int (Af u)^2 dx > 0, with N < 0 at every member computed.

    rate_bound270.py derive   [--mutate=NAME]               sympy checks S1 - S8; exit 1 when one fails
    rate_bound270.py check    [--quick] [--only=..] [--mutate=NAME]   numerical checks N0 - N9; exit 1 when one fails
    rate_bound270.py table                                  the per-member table of the note
    rate_bound270.py controls                               runs every mutation once and compares the fired set with the declared one

Status words as in AGENTS.md.  #212's code (stability.py) is imported unchanged for the rates and the equation.
"""
import math
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
QUICK = "--quick" in sys.argv
RESULTS = []


def want(cid):
    return ONLY is None or cid in ONLY


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# declared before the runs of record: the checks each mutation must fire (and no others)
DECLARED = {
    "w_sign": ("derive", {"S1", "S2"}),
    "w_K": ("derive", {"S1", "S2"}),
    "drop_B": ("derive", {"S3"}),
    "frob_y1": ("derive", {"S6"}),
    "doob_sign": ("derive", {"S7"}),
    "drop_throat": ("check", {"N2", "N3"}),
    "W_off": ("check", {"N2", "N6", "N7"}),
    "ctl_full": ("check", {"N9"}),
    "pole_off": ("check", {"N7"}),
}


# ----------------------------------------------------------------------------------------------------------------------
# symbolic checks
# ----------------------------------------------------------------------------------------------------------------------
def derive():
    import sympy as sp
    rho, T, c, W, K0 = sp.symbols("rho T c W K0")
    Kc = -2 * c / sp.pi
    R2 = 1 + rho ** 2
    A = 1 + c * R2 + Kc * (rho + R2 * T)                       # T stands for arctan(rho); D is the total derivative
    D = lambda f: sp.diff(f, rho) + sp.diff(f, T) / R2
    Ap = D(A)
    kw = Kc * (sp.Rational(101, 100) if MUT == "w_K" else 1)
    w = kw - A / (rho * R2)
    if MUT == "w_sign":
        w = -w
    wx = A * D(w)
    zero = lambda e: sp.cancel(sp.together(e)) == 0

    # S1: U + K^2 = w^2 + w_x, U = #212's Vhat (stability.py Fam.Vhat, the potential of u_xx = (U + W^2) u)
    Vh = 2 * A ** 2 / rho ** 2 - (1 + 1 / R2) * A * Ap / rho + A ** 2 / R2 ** 2 - 2 * A / R2
    check("S1", "U + K^2 = w^2 + w_x with U the potential of #212's equation (c symbolic)", zero(Vh + Kc ** 2 - (w ** 2 + wx)))

    # S2: A psi_0 = 0 for psi_0 = R e^{Kx}/rho:  (ln psi_0)_x = A (rho/R^2 - 1/rho) + K = w
    lnpsi_x = A * (rho / R2 - 1 / rho) + Kc
    check("S2", "w = (ln psi_0)_x for psi_0 = R e^{Kx}/rho, so A psi_0 = 0", zero(w - lnpsi_x))

    # S3: pointwise Green identity  u (Af^dag Af u) = (Af u)^2 + (u Af u)_x  for arbitrary u, w
    u = sp.Function("u")(rho)
    ux = lambda f: A * sp.diff(f, rho)
    Au = -ux(u) + w * u
    lhs = u * (ux(Au) + w * Au)
    rhs = Au ** 2 + (0 if MUT == "drop_B" else ux(u * Au))
    check("S3", "u Af^dag Af u = (Af u)^2 + (u Af u)_x for arbitrary u (Af = -d_x + w, Af^dag = d_x + w)", sp.simplify(sp.expand(lhs - rhs)) == 0)

    # S4: #212's equation, u = Y/rho:  u_xx - (U + W^2) u = (A^2/rho) (Y'' - P Y' - Q Y)
    Y = sp.Function("Y")(rho)
    P = 2 / rho - Ap / A
    Q = 1 / R2 ** 2 - Ap / (A * rho * R2) - 2 / (A * R2) + W ** 2 / A ** 2
    uu = Y / rho
    # derivative of Y'' with T: sp.diff handles Y(rho); A depends on rho and T, use D for A-type objects
    def Dgen(f):
        return sp.diff(f, rho) + sp.diff(f, T) / R2
    uxx = A * Dgen(A * Dgen(uu))
    res = uxx - (Vh + W ** 2) * uu - (A ** 2 / rho) * (Dgen(Dgen(Y)) - P * Dgen(Y) - Q * Y)
    ys = sp.symbols("Y0 Y1 Y2")
    res = sp.expand(res.subs(sp.Derivative(Y, (rho, 2)), ys[2]).subs(sp.Derivative(Y, rho), ys[1]).subs(Y, ys[0]))
    check("S4", "u_xx - (U + W^2) u = (A^2/rho)(Y'' - P Y' - Q Y) for u = Y/rho: the Schroedinger form is #212's equation",
          all(zero(res.coeff(yy)) for yy in ys) and not res.has(Y))

    # S5: the static region.  A - 1 = -K R^2 h, h = arccot(rho) - rho/R^2; h' = -2/R^4; g = 1/(rho R^2) - h has g' = -1/(rho^2 R^2)
    h = sp.acot(rho) - rho / (1 + rho ** 2)
    okA = sp.simplify((1 + c * R2 + Kc * (rho + R2 * sp.atan(rho))).subs(c, -sp.pi * K0 / 2) - (1 - K0 * R2 * h)) == 0
    # sympy's acot is pi/2 - atan on the real line for rho > 0 and arccot in (0, pi) in general; test at rho > 0
    okA = all(abs(sp.N((1 + c * R2 + Kc * (rho + R2 * sp.atan(rho))).subs(c, -sp.pi * K0 / 2).subs({K0: kk, rho: rr}) - (1 - K0 * R2 * h).subs({K0: kk, rho: rr}), 30)) < 1e-25
              for kk in (sp.Rational(3, 5), sp.Rational(7, 3)) for rr in (sp.Rational(1, 7), sp.Rational(5, 2), sp.Integer(40)))
    hp = sp.simplify(sp.diff(h, rho) + 2 / R2 ** 2) == 0
    g = 1 / (rho * R2) - h
    gp = sp.simplify(sp.diff(g, rho) + 1 / (rho ** 2 * R2)) == 0
    A0 = sp.simplify(A.subs({rho: 0, T: 0})) - (1 + c) == 0
    A1 = sp.simplify(Ap.subs({rho: 0, T: 0})) - 2 * Kc == 0
    check("S5", "A - 1 = -K R^2 (arccot rho - rho/R^2) (checked at 6 rational points, 30 digits), h' = -2/R^4, (1/(rho R^2) - h)' = -1/(rho^2 R^2), A(0) = 1 + c, A'(0) = 2K",
          okA and hp and gp and A0 and A1)

    # S6: Frobenius at the throat: y1 = K/(1 + c) is forced, y2, y3 free of y1-obstruction; the 1/rho terms of Af u and of Y^2/(A rho^2) vanish
    N = 6
    Tser = sum(sp.Rational((-1) ** m, 2 * m + 1) * rho ** (2 * m + 1) for m in range(4))
    Aser = sp.expand(1 + c * R2 + Kc * (rho + R2 * Tser))
    Apser = sp.diff(Aser, rho)
    y = sp.symbols("y1:6")
    y1v = Kc if MUT == "frob_y1" else Kc / (1 + c)
    Yser = 1 + sum(y[i] * rho ** (i + 1) for i in range(5))
    Yp, Ypp = sp.diff(Yser, rho), sp.diff(Yser, rho, 2)
    # multiply Y'' - P Y' - Q Y = 0 by rho A^2 R^4
    eq = sp.expand(rho * Aser ** 2 * R2 ** 2 * Ypp - (2 * Aser ** 2 * R2 ** 2 - rho * Aser * Apser * R2 ** 2) * Yp
                   - (rho * Aser ** 2 - Aser * Apser * R2 - 2 * rho * Aser * R2 + rho * W ** 2 * R2 ** 2) * Yser)
    co = [sp.simplify(eq.coeff(rho, k)) for k in range(0, 5)]
    # order 0 (the equation is of order rho^1 in y3: no y3 below order 3)
    sol1 = sp.solve(co[0], y[0])
    ok1 = len(sol1) == 1 and sp.simplify(sol1[0] - y1v) == 0
    c1 = co[1].subs(y[0], y1v)
    sol2 = sp.solve(c1, y[1])
    y2v = sol2[0]
    c2 = sp.simplify(co[2].subs({y[0]: y1v, y[1]: y2v}))
    free3 = sp.simplify(sp.diff(c2, y[2])) == 0 and sp.simplify(c2.subs(y[2], 0)) == 0
    Ys = Yser.subs({y[0]: y1v, y[1]: y2v})
    u_ = Ys / rho
    a0 = 1 + c
    Aexp = sp.series(Aser, rho, 0, 4).removeO()
    wser = sp.series(Kc - Aser / (rho * R2), rho, 0, 3).removeO()
    Auser = sp.series(-Aexp * sp.diff(u_, rho) + wser * u_, rho, 0, 2).removeO()
    Au_m1 = sp.simplify(Auser.coeff(rho, -1))
    Au_m2 = sp.simplify(Auser.coeff(rho, -2))
    Au0 = sp.simplify(Auser.coeff(rho, 0) + (Kc ** 2 - W ** 2) / a0)
    integrand = sp.series(Ys ** 2 / (Aser * rho ** 2), rho, 0, 1).removeO()
    i_m2 = sp.simplify(integrand.coeff(rho, -2) - 1 / a0)
    i_m1 = sp.simplify(integrand.coeff(rho, -1))
    check("S6", "Frobenius at rho = 0: y1 = K/(1 + c); y3 free (no log); Af u = -(K^2 - W^2)/(1 + c) + O(rho) with no 1/rho or 1/rho^2 term (Y(0) = 1); Y^2/(A rho^2) = 1/((1 + c) rho^2) + 0/rho + O(1)",
          ok1 and free3 and Au_m1 == 0 and Au_m2 == 0 and Au0 == 0 and i_m2 == 0 and i_m1 == 0,
          f"orders 0..4 of the equation; y2 = {sp.simplify(y2v)}")

    # S7: Doob form, Af(psi_0 f) = -psi_0 f_x when (psi_0)_x = w psi_0
    p0 = sp.Function("p0")(rho)
    f = sp.Function("f")(rho)
    sgn = -1 if MUT == "doob_sign" else 1
    expr = -ux(p0 * f) + w * p0 * f - (-p0 * ux(f))
    expr = expr.subs(sp.Derivative(p0, rho), w * p0 / A)
    expr = expr.subs(sp.Derivative(p0, rho), w * p0 / A)
    if MUT == "doob_sign":
        expr = expr + 2 * p0 * ux(f)
    check("S7", "Af(psi_0 f) = -psi_0 f_x whenever psi_0,x = w psi_0 (so (Af u)^2 = psi_0^2 f_x^2, f = Y/Y_ref)", sp.simplify(sp.expand(expr)) == 0)

    # S8: the finite-part identity.  Any two sides: B(d) = [u Af u]_{-d} - [u Af u]_{d} with u Af u = g0/rho + g1 + g2 rho + ...: B(d) = -2 g0/d - 2 g2 d - ...
    g0, g1, g2, g3, d = sp.symbols("g0 g1 g2 g3 d")
    uAu = lambda r_: g0 / r_ + g1 + g2 * r_ + g3 * r_ ** 2
    Bd = sp.expand(uAu(-d) - uAu(d))
    check("S8", "B(d) = [u Af u]_{-d} - [u Af u]_{d} = -2 g0/d - 2 g2 d (no finite part): the Hadamard finite part drops nothing else",
          sp.simplify(Bd - (-2 * g0 / d - 2 * g2 * d)) == 0)
    return None


# ----------------------------------------------------------------------------------------------------------------------
# numerics (#212's Fam, rhs_x, rhs_zeta, rhs_arc, mismatch unchanged)
# ----------------------------------------------------------------------------------------------------------------------
def load():
    global np, st, solve_ivp, brentq
    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    import stability as st
    return st


def table_members():
    """(c, W, K) of #212's table (README.md Sec. 4), c = -1 left out"""
    out = {}
    sec, seen = False, False
    for line in open(os.path.join(HERE, "README.md")):
        if line.startswith("## "):
            if sec:
                seen = True
            sec = line.startswith("## 4.") and not seen
        cells = [x.strip().replace("−", "-") for x in line.split("|")]
        if sec and len(cells) > 6 and re.fullmatch(r"-?\d+(\.\d+)?", cells[1]) and re.fullmatch(r"\d+\.\d+", cells[5] or ""):
            c, W = float(cells[1]), float(cells[5])
            if abs(c + 1) > 1e-12:
                out[c] = W
    return out


def root(c, Wguess, res="R1"):
    fam = st.Fam(c, res)
    return brentq(lambda W: st.mismatch(fam, W), 0.95 * Wguess, 1.05 * Wguess, xtol=1e-15, rtol=1e-14)


def scan_root(c, res="R1"):
    """a member not in the table: a sign change of #212's mismatch on a log grid, then brentq"""
    fam = st.Fam(c, res)
    Ws = np.exp(np.linspace(math.log(0.02), math.log(2.0), 40))
    D = [st.mismatch(fam, W) for W in Ws]
    ch = [i for i in range(len(Ws) - 1) if np.sign(D[i]) != np.sign(D[i + 1])]
    if not ch:
        return None, 0
    i = ch[0]
    return brentq(lambda W: st.mismatch(fam, W), Ws[i], Ws[i + 1], xtol=1e-15, rtol=1e-14), len(ch)


def profile(c, W, res="R1", d_scale=1.0, circle=True):
    """Integrates u = Y/rho for the mode at W: N = FP int u^2 dx, D = int (Af u)^2 dx, over the static region.  For c > -1 the throat is crossed on the
    upper half circle |rho| = d (d = 0.5 |rho_h| * d_scale), and N_out, D_out are the real-line pieces with |rho| > d.  Y normalized as #212's left solution."""
    fam = st.Fam(c, res)
    p = fam.res
    rtol = p["rtol"]
    K = fam.K
    Wm = W * (1.002 if MUT == "W_off" else 1.0)
    base_x, base_z = st.rhs_x(fam, Wm), st.rhs_zeta(fam, Wm)

    def aux(r, Y, Yx):
        A = fam.A(r)
        R2 = 1 + r * r
        u = Y / r
        ux = Yx / r - A * Y / r ** 2
        Au = -ux + (K - A / (r * R2)) * u
        return u * u, Au * Au, u * Au

    def fx(x, s):
        n, dd, _ = aux(*s[:3])
        return base_x(x, s[:3]) + [n, dd]

    def fz(x, s):
        r = fam.rh + np.exp(s[0])
        n, dd, _ = aux(r, s[1], s[2])
        return base_z(x, s[:3]) + [n, dd]

    rm = st.match_point(fam)
    atol = [1e-12, 1e-30, 1e-30, 1e-30, 1e-30]

    def run(f, s, direction, ev):
        x = 0.0
        while True:
            sol = solve_ivp(f, [x, x + direction * 6 / W], s, method="DOP853", rtol=rtol, atol=atol, events=[ev])
            s = sol.y[:, -1].copy()
            x = sol.t[-1]
            if sol.status == 1:
                return s

    out = dict(c=c, W=W, K=K, rh=fam.rh)
    z0 = p["z0"]
    s0 = np.array([math.log(z0), 1.0, Wm, 0.0, 0.0])
    r_start = fam.rh + z0
    _, _, ub_left = aux(r_start, 1.0, Wm)
    if fam.rh > 0:
        s = run(fz, s0, 1, st.make_ev(lambda x, ss: fam.rh + np.exp(ss[0]) - rm, 1, True))
        out.update(N_out_left_extra=0.0, arcN=0.0, arcD=0.0, a=None)
    else:
        d = min(p["delta"], 0.5 * abs(fam.rh)) * d_scale
        s = run(fz, s0, 1, st.make_ev(lambda x, ss: fam.rh + np.exp(ss[0]) + d, 1, True))
        r0 = fam.rh + np.exp(s[0])
        d_arc = -r0
        e = fam.eps

        def fa(th, y):
            Y, Yr, N_, D_ = y
            r = d_arc * np.exp(1j * th)
            A = fam.A(r)
            Ap = fam.Ap(r)
            R2 = r * r + 1
            P1 = -2 * e / (r * R2) + 2 * r / R2 - Ap / A
            P0 = -e / R2 ** 2 + e * Ap / (A * r * R2) - 2 / (A * R2)
            u = Y / r
            ux = A * (Yr / r - Y / r ** 2)
            Au = -ux + (K - A / (r * R2)) * u
            dr = 1j * r
            return [dr * Yr, dr * (P1 * Yr + P0 * Y + Wm * Wm * Y / A ** 2), dr * u * u / A, dr * Au * Au / A]
        sa = solve_ivp(fa, [np.pi, 0.0], [s[1] + 0j, s[2] / fam.A(r0) + 0j, 0j, 0j], method="DOP853", rtol=rtol, atol=1e-30)
        Yc, Yrc, Nc, Dc = sa.y[:, -1]
        out.update(arcN=Nc, arcD=Dc, a=None, imag_Y=abs(Yc.imag / Yc), d=d_arc)
        if circle:
            ths = np.linspace(np.pi, -np.pi, 513)
            sc_ = solve_ivp(lambda th, y: fa(th, list(y) + [0j, 0j])[:2], [np.pi, -np.pi], [s[1] + 0j, s[2] / fam.A(r0) + 0j],
                            method="DOP853", rtol=rtol, atol=1e-30, t_eval=ths)
            Ys = sc_.y[0]
            out["a"] = (Ys[:-1].mean()).real
            out["a_imag"] = abs(Ys[:-1].mean().imag) / abs(out["a"])
            out["a_back"] = abs(Ys[-1] - Ys[0]) / abs(Ys[0])
        s = np.array([d_arc, Yc.real, (Yrc * fam.A(d_arc)).real, s[3] + Nc.real, s[4] + Dc.real])
        out["N_pre"], out["D_pre"] = float(s[3]), float(s[4])
        s = run(fx, s, 1, st.make_ev(lambda x, ss: ss[0] - rm, 1, True))
    YL, YxL, NL, DL = s[1], s[2], s[3], s[4]
    r1 = max(p["rmax0"], p["rmaxW"] / W)
    lg = -Wm - fam.Vhat(r1) / (2 * Wm)
    sr = np.array([r1, 1.0, fam.A(r1) / r1 + lg, 0.0, 0.0])
    _, _, ub_right = aux(r1, 1.0, sr[2])
    sr = run(fx, sr, -1, st.make_ev(lambda x, ss: ss[0] - rm, -1, True))
    sc = YL / sr[1]
    out["match"] = abs(YxL - sc * sr[2]) / math.hypot(YxL, W * YL)
    N = NL - sc ** 2 * sr[3]
    D = DL - sc ** 2 * sr[4]
    out.update(YL=YL, N=N, D=D, ub_left=ub_left, ub_right=ub_right * sc ** 2)
    out["arcN"] = complex(out["arcN"])
    out["arcD"] = complex(out["arcD"])
    out["N_out"] = N - out["arcN"].real
    out["D_out"] = D - out["arcD"].real
    return out


def kappa_free(c, W):
    return -2 * c / math.pi


def members(newc=True):
    tab = table_members()
    ms = [(c, W, True) for c, W in sorted(tab.items())]
    return ms


SELECT_QUICK = (-10.0, -3.0, -1.1, -1.0001, -0.9999, -0.9, -0.5, -0.1)
NEW_MEMBERS = (-30.0, -5.0, -1.25, -0.6, -0.05, -0.005)
_CACHE = {}


def get_members():
    if "m" in _CACHE:
        return _CACHE["m"]
    tab = table_members()
    out = []
    for c, Wt in sorted(tab.items()):
        if QUICK and c not in SELECT_QUICK:
            continue
        W = root(c, Wt)
        out.append(dict(c=c, Wtab=Wt, W=W, new=False))
    cs = NEW_MEMBERS if not QUICK else (-1.25, -0.6)
    for c in cs:
        W, nroots = scan_root(c)
        out.append(dict(c=c, Wtab=None, W=W, new=True, nroots=nroots))
    for m in out:
        t = time.time()
        m["prof"] = profile(m["c"], m["W"]) if m["W"] else None
        m["t"] = time.time() - t
    _CACHE["m"] = out
    return out


def minus_one_closed_form():
    """c = -1: K = kappa = 2/pi, Y_ref = R e^{kappa x}, e^{2 kappa x} = rho e^{2H}; I0 = int_0^inf 2K rho e^{-2H}/(A R^2) d rho, Y_inf = Y_ref J/I0 (#262).
    By scipy (double), own quadrature; returns I0, Y_inf(1), D0 = 2K/(I0 Y_inf(1)^2), and N0 = -1/Y_inf(1)^2."""
    K = 2 / math.pi
    Af = lambda r: -r * r + K * (r + (1 + r * r) * math.atan(r))
    h0 = 1 / (4 * K)
    r0 = 1e-4

    def f(r, s):
        H, I = s
        return [K / Af(r) - 1 / (2 * r), 2 * K * r * math.exp(-2 * H) / (Af(r) * (1 + r * r))]
    sol = solve_ivp(f, [r0, 1.0], [h0 * r0, 0.0], method="DOP853", rtol=1e-13, atol=1e-16)
    H1, I01 = sol.y[0, -1], sol.y[1, -1] + r0
    sol2 = solve_ivp(f, [1.0, 400.0], [H1, 0.0], method="DOP853", rtol=1e-13, atol=1e-16)
    J1 = sol2.y[1, -1]
    I0 = I01 + J1
    Yref1 = math.sqrt(2.0) * math.exp(H1)
    Yinf1 = Yref1 * J1 / I0
    return dict(I0=I0, Yinf1=Yinf1, D0=2 * K / (I0 * Yinf1 ** 2), N0=-1 / Yinf1 ** 2, K=K, J1=J1, Yref1=Yref1)


def numeric():
    load()
    t0 = time.time()
    ms = get_members()
    tabm = [m for m in ms if not m["new"]]
    # N0: rates against #212's table
    if want("N0"):
        d = max(abs(m["W"] - m["Wtab"]) / m["Wtab"] for m in tabm)
        check("N0", "W refined with #212's mismatch (R1, brentq) against the README table value, every tabulated member", d < 2e-6,
              f"{len(tabm)} members; largest relative difference {d:.1e} (bar 2e-6); {time.time() - t0:.0f} s")
    # N1: static-region geometry
    if want("N1"):
        bad = []
        for m in ms:
            fam = st.Fam(m["c"], "R1")
            a0 = 1 + m["c"]
            rr = np.linspace(0.0, 60.0, 6001)
            mono = bool(np.all(np.diff(fam.A(rr)) > 0))
            ok = (fam.rh > 0) == (m["c"] < -1) and (fam.rh < 0) == (m["c"] > -1) and abs(fam.A(0.0) - a0) < 1e-12 and mono and abs(fam.Ap(0.0) - 2 * fam.K) < 1e-12
            if not ok:
                bad.append(m["c"])
        check("N1", "rho_h > 0 iff c < -1, rho_h < 0 iff c > -1, A(0) = 1 + c, A'(0) = 2K, A increasing on rho >= 0 (S5), every member computed", not bad,
              f"{len(ms)} members; failures {bad}")
    use_out = MUT == "drop_throat"
    # N2: the identity
    if want("N2"):
        worst, wc = 0.0, None
        for m in ms:
            pr = m["prof"]
            if pr is None:
                continue
            K = pr["K"]
            N = pr["N_out"] if (use_out and pr["rh"] < 0) else pr["N"]
            D = pr["D_out"] if (use_out and pr["rh"] < 0) else pr["D"]
            rel = abs((K * K - pr["W"] ** 2) * N - D) / abs(D)
            if rel > worst:
                worst, wc = rel, pr["c"]
        check("N2", "(K^2 - W^2) N = D = int (Af u)^2 dx at every member (N the finite part for c > -1)", worst < 1e-3, f"largest relative difference {worst:.1e} at c = {wc} (bar 1e-3)")
    # N3: signs
    if want("N3"):
        bad = []
        for m in ms:
            pr = m["prof"]
            if pr is None:
                continue
            K = pr["K"]
            N = pr["N_out"] if (use_out and pr["rh"] < 0) else pr["N"]
            lam = K * K - pr["W"] ** 2
            below = pr["c"] < -1
            ok = pr["D"] > 0 and (np.sign(N) == np.sign(lam)) and ((lam > 0) == below) and ((N > 0) == below)
            if not ok:
                bad.append(pr["c"])
        new = [m for m in ms if m["new"]]
        check("N3", "D > 0; sign N = sign (K^2 - W^2); c < -1: N > 0, W < K; c > -1: N < 0, W > K (every member, incl. those not in #212's table)", not bad and all(m["W"] for m in new),
              f"{len(ms)} members, {len(new)} not in the table (c = {', '.join(format(m['c'], 'g') for m in new)}; sign changes of #212's mismatch on W in [0.02, 2]: {[m['nroots'] for m in new]}); failures {bad}")
    # N4: the finite part does not depend on the circle
    if want("N4"):
        worst = 0.0
        for c in ((-0.5, -0.9, -0.99) if not QUICK else (-0.5,)):
            m = next((x for x in ms if abs(x["c"] - c) < 1e-12), None)
            if m is None:
                continue
            p2 = profile(c, m["W"], d_scale=0.5, circle=False)
            worst = max(worst, abs(p2["N"] - m["prof"]["N"]) / abs(m["prof"]["N"]), abs(p2["D"] - m["prof"]["D"]) / m["prof"]["D"])
        check("N4", "N and D unchanged when the circle radius d is halved (the finite part is the Hadamard one)", worst < 1e-5, f"largest relative change {worst:.1e} (bar 1e-5)")
    # N5: no logarithm, Y single valued, Im parts vanish (1/rho coefficients are zero, S6)
    if want("N5"):
        worst = 0.0
        for m in ms:
            pr = m["prof"]
            if pr is None or pr["rh"] >= 0:
                continue
            worst = max(worst, abs(pr["arcN"].imag) / abs(pr["arcN"].real), abs(pr["arcD"].imag) / abs(pr["arcD"].real + 1e-300) if abs(pr["arcD"].real) > 0 else 0.0, pr["imag_Y"],
                        pr["a_back"], pr["a_imag"])
        check("N5", "c > -1: Im of the arc integrals, Im Y after the half circle, Y single valued on the full circle, Im Y(0): all zero", worst < 1e-6, f"largest {worst:.1e} (bar 1e-6)")
    # N6: end terms
    if want("N6"):
        worst, wm = 0.0, 0.0
        for m in ms:
            pr = m["prof"]
            if pr is None:
                continue
            lam = abs(pr["K"] ** 2 - pr["W"] ** 2)
            worst = max(worst, abs(pr["ub_left"]) / (lam * abs(pr["N"])), abs(pr["ub_right"]) / (lam * abs(pr["N"])))
            wm = max(wm, pr["match"])
        check("N6", "boundary terms u Af u at the two ends of the integration, and the Y_x match at rho = 1, relative to |K^2 - W^2| N", worst < 1e-4 and wm < 2e-3, f"end terms largest {worst:.1e} (bar 1e-4); match largest {wm:.1e} (bar 2e-3; set by R1's resolution of W at |c + 1| = 1e-4)")
    # N7: the pole at c = -1 against the closed form at c = -1 (shares with the solver only the equation)
    if want("N7"):
        cf = minus_one_closed_form()
        worst = 0.0
        det = []
        for e in (1e-3, 1e-4):
            ps = []
            for sg in (-1, 1):
                c = -1 + sg * e
                m = next((x for x in ms if abs(x["c"] - c) < 1e-12), None)
                if m is None:
                    ps = None
                    break
                ps.append(m["prof"])
            if ps is None:
                continue
            Dn = np.mean([p["D"] / p["YL"] ** 2 for p in ps])
            Nn = np.mean([p["N"] / p["YL"] ** 2 * (p["c"] + 1) for p in ps])
            eD, eN = abs(Dn - cf["D0"]) / cf["D0"], abs(Nn - cf["N0"]) / abs(cf["N0"])
            if MUT == "pole_off":
                eN = abs(Nn - 1.01 * cf["N0"]) / abs(cf["N0"])
            worst = max(worst, eD, eN)
            det.append(f"eps = {e:g}: D/Y^2 = {Dn:.5f}, N eps/Y^2 = {Nn:.5f}")
        check("N7", "c = -1 closed form (own quadrature, I0 = %.9f): D -> D0 = 2K/(I0 Y_inf(1)^2) = %.5f and N eps -> -1/Y_inf(1)^2 = %.5f, from the pairs c = -1 -/+ eps"
              % (cf["I0"], cf["D0"], cf["N0"]), worst < 2e-3, "; ".join(det) + f"; largest relative difference {worst:.1e} (bar 2e-3)")
        stored = float(re.search(r"I0\s+=\s+([0-9.]+)", open(os.path.join(HERE, "cminus1_mode_output.txt")).read()).group(1))
        check("N7b", "own quadrature of I0 against #262's value in cminus1_mode_output.txt", abs(cf["I0"] - stored) < 1e-8, f"{cf['I0']:.12f} against {stored:.12f}")
    # N8: the throat term B(d) = 2 (K^2 - W^2) Y(0)^2/((1 + c) d) + O(d), at two smaller circles
    if want("N8"):
        rows, ok8 = [], True
        for c in ((-0.9, -0.5, -0.1) if not QUICK else (-0.5,)):
            m = next((x for x in ms if abs(x["c"] - c) < 1e-12), None)
            if m is None:
                continue
            errs = []
            for ds in (0.25, 0.0625):
                pr = profile(c, m["W"], d_scale=ds)
                lam = pr["K"] ** 2 - pr["W"] ** 2
                B = lam * pr["N_out"] - pr["D_out"]
                pred = 2 * lam * pr["a"] ** 2 / ((1 + c) * abs(pr["d"]))
                errs.append(abs(B - pred) / abs(B))
            ok8 = ok8 and errs[1] < 2e-3 and errs[1] < 0.15 * errs[0]
            rows.append(f"c = {c:g}: {errs[0]:.1e} at d = {0.25:g} d0, {errs[1]:.1e} at d = {0.0625:g} d0")
        check("N8", "throat term B(d) = (K^2 - W^2) N_out - D_out equals 2 (K^2 - W^2) Y(0)^2/((1 + c) d) + O(d) (Y(0) = circle mean); relative error < 2e-3 at d0/16 and shrinking by > 6 per quartering",
              ok8, "; ".join(rows))
    # N9: the control
    if want("N9"):
        wrong, total, rows = 0, 0, []
        for m in ms:
            pr = m["prof"]
            if pr is None or pr["rh"] >= 0:
                continue
            total += 1
            K = pr["K"]
            if MUT == "ctl_full":
                pred = pr["D"] / pr["N"]
            else:
                pred = pr["D_out"] / pr["N_out"]
            true = K * K - pr["W"] ** 2
            wrong += int(np.sign(pred) != np.sign(true))
            if abs(pr["c"] + 0.5) < 1e-12:
                rows.append(f"c = -0.5: dropped-throat K^2 - W^2 = {pred:.4g} (W < K), tabulated W = {pr['W']:.6f} > K = {K:.6f} (true K^2 - W^2 = {true:.4g})")
        check("N9", "control: the derivation with the throat term dropped (D_out/N_out on |rho| > d) gives K^2 - W^2 > 0, the wrong sign, at every c > -1 member including the tabulated c = -0.5",
              total > 0 and wrong == total, f"wrong sign at {wrong} of {total} members; " + "; ".join(rows))


def table():
    load()
    ms = get_members()
    cf = minus_one_closed_form()
    print("per member (the last column is normalization free; d = 0 means no circle: c < -1):")
    print("(N, N_out, D with Y = 1 at the match point, rho = 1 (rho_h + 1 when rho_h >= 0.5), on the left solution; d = min(0.3, |rho_h|/2) is the circle radius, N_out the integral over the static region with |rho| < d left out)")
    print("| c | rho_h | K | W | W - K | d | N_out | throat piece N - N_out | N | D | (K^2-W^2) N / D |")
    for m in ms:
        pr = m["prof"]
        if pr is None:
            print(f"| {m['c']:g} | no root found |")
            continue
        K, W = pr["K"], pr["W"]
        print(f"| {m['c']:g}{'*' if m['new'] else ''} | {pr['rh']:.6f} | {K:.6f} | {W:.9f} | {W - K:+.6f} | {abs(pr['d']) if 'd' in pr else 0:.4g} | {pr['N_out'] / pr['YL'] ** 2:.5g} | {(pr['N'] - pr['N_out']) / pr['YL'] ** 2:.5g} | "
              f"{pr['N'] / pr['YL'] ** 2:.5g} | {pr['D'] / pr['YL'] ** 2:.5g} | {(K * K - W * W) * pr['N'] / pr['D']:.7f} |")
    print("(* not in #212's table)")
    print(f"c = -1 closed form: I0 = {cf['I0']:.12f}, Y_inf(1) = {cf['Yinf1']:.9f}, D0 = {cf['D0']:.6f}, N eps -> {cf['N0']:.6f}; slope 1/I0 = {1 / cf['I0']:.9f}")


def run_check():
    numeric()


def controls():
    bad = []
    for name, (cmd, declared) in DECLARED.items():
        args = [sys.executable, os.path.abspath(__file__), cmd, f"--mutate={name}"] + (["--quick"] if cmd == "check" else [])
        r = subprocess.run(args, capture_output=True, text=True)
        fired = set(re.findall(r"\[FAIL\] (\w+):", r.stdout))
        ok = r.returncode != 0 and fired == declared
        print(f"{'ok  ' if ok else 'BAD '} {name:12s} exit {r.returncode}  fired {sorted(fired)}  declared {sorted(declared)}", flush=True)
        if not ok:
            bad.append(name)
    print("controls:", "all fired as declared" if not bad else f"MISMATCH {bad}")
    return 1 if bad else 0


def main():
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
    if cmd == "controls":
        sys.exit(controls())
    if cmd == "table":
        table()
        return
    t0 = time.time()
    if cmd == "derive":
        derive()
    elif cmd == "check":
        run_check()
    else:
        print(__doc__)
        sys.exit(2)
    nfail = sum(1 for _, ok in RESULTS if not ok)
    print(f"{len(RESULTS) - nfail} of {len(RESULTS)} pass; {time.time() - t0:.0f} s")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
