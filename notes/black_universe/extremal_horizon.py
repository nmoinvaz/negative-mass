#!/usr/bin/env python3
"""The horizon law of delta r at the extremal Simpson-Visser black bounce, a = 2M (#276).

    extremal_horizon.py derive [--mutate=NAME]         sympy checks of the chart and the equations (D-series)
    extremal_horizon.py check  [--only=N1,N3] [--mutate=NAME]   numerical checks, planted cases, controls (N-series); exit 1 when one fails
    extremal_horizon.py time                            time one run at the finest level
    extremal_horizon.py table                           the horizon-law tables of the classes (numbers of record)

The design (cases, controls, pass rules, mutations with their predicted effect) is the opening section of extremal_horizon.md.
Chart for kappa = 0: null coordinates (v, U), U = -1/u, u = t - x*, v = t + x*; the metric is -2E dU dv + r^2 dOmega^2 with E = A/(2 U^2) analytic
across U = 0 (H+). The non-extremal contrast uses U = -exp(-kappa u). The equations are the double-null system of #217/#232/#248 with the extra
NED terms of #223; the cell scheme is linear._cell's.
"""
import math
import os
import sys
import time

os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba_cache276")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
SQ2 = math.sqrt(2.0)
RESULTS = []


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def want(cid):
    return ONLY is None or cid in ONLY or any(cid.startswith(o) for o in ONLY)


def finish():
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass" + (f"; FAILED: {', '.join(bad)}" if bad else ""), flush=True)
    if MUT is not None:
        print(f"mutation {MUT}: fired {sorted(set(bad))}", flush=True)
    return 1 if bad else 0


# ======================================================================================================================
# D-series: sympy
# ======================================================================================================================
D_MUTATIONS = ("d_lam", "d_V", "d_chartw", "d_shift", "d_cross", "d_ned", "d_gsign", "d_master", "d_K")


def sym_setup(wexpr=None, mval=None):
    """Background as rational functions of t = e^y, x = sinh y, R = cosh y; chart derivation rules for E = A/(2 w(U)): x_v = A/2, x_U = -E."""
    import sympy as sp
    S = {}
    t, m, v, U = sp.symbols("t m v U", positive=True)
    if mval is not None:
        m = sp.Rational(mval)
    w = sp.Function("w")(U) if wexpr is None else wexpr(U)
    x = (t - 1 / t) / 2
    R = (t + 1 / t) / 2
    x0 = sp.Rational(1, 10) if MUT == "d_shift" else 0     # throat position of the radius function (control)
    if MUT == "d_shift":
        # r = sqrt((x - x0)^2 + 1): the radius has its minimum away from the horizon x = 0
        R = sp.sqrt((x - x0) ** 2 + 1)
    A = 1 - 2 * m / ((t + 1 / t) / 2)
    Rb = (t + 1 / t) / 2                               # the metric function's R (horizon at x = 0 for m = 1/2)
    Phip = sp.sqrt(2) / Rb ** 2
    cV = sp.Rational(3, 5) if MUT == "d_V" else sp.Rational(4, 5)
    V = cV * m / Rb ** 5
    Lam = 0 * m if MUT == "d_lam" else 6 * m / (5 * Rb ** 5)
    dtdx = t / Rb

    def Dx(f):
        return sp.diff(f, t) * dtdx
    S.update(sp=sp, t=t, m=m, v=v, U=U, w=w, x=x, R=R, Rb=Rb, A=A, Phip=Phip, V=V, Lam=Lam, Dx=Dx)
    xv = A / 2
    E = A / (2 * w)
    xU = -E

    def Dv(f):
        return sp.diff(f, v) + Dx(f) * xv

    def DU(f):
        return sp.diff(f, U) + Dx(f) * xU
    S.update(Dv=Dv, DU=DU, E=E)
    return S


def derive_D1(S):
    sp = S["sp"]
    Dv, DU, E, R, A, Phip, V, Lam, Dx = (S[k] for k in ("Dv", "DU", "E", "R", "A", "Phip", "V", "Lam", "Dx"))
    eps = -1
    r = R
    F = -sp.log(E)
    pv, pU = Phip * A / 2, -Phip * E
    rv, rU, Fv, FU = Dv(r), DU(r), Dv(F), DU(F)
    Vphi = Dx(V) / Phip
    Lr = Dx(Lam) / Dx(R)
    res = {
        "r_vU": Dv(rU) + (rv * rU + E / 2) / r - (V + Lam) * r * E / 2,
        "F_vU": DU(Fv) + 2 * (rv * rU + E / 2) / r ** 2 - eps * pv * pU + (r * Lr / 2) * E,
        "phi_vU": DU(pv) + (rv * pU + rU * pv) / r + (eps / 2) * E * Vphi,
        "C_vv": Dv(rv) + Fv * rv + (r / 2) * eps * pv ** 2,
        "C_UU": DU(rU) + FU * rU + (r / 2) * eps * pU ** 2,
    }
    out = {k: sp.simplify(e) for k, e in res.items()}
    nz = [k for k, e in out.items() if e != 0]
    check("D1", "the chart's background (generic w(U), E = A/(2w), x_v = A/2, x_U = -E, m symbolic) solves the 3 evolution equations and "
          "both constraints derived from the metric", not nz, "nonzero residuals: " + (", ".join(nz) if nz else "none (0 of 5)"))
    return out


def series_chart(order=7):
    """x(v, U) as a truncated power series in U from x/P(x) = s = 2U/(1+vU) (m = 1/2), P = x^2 - 1 - R + x asinh x. Series are sympy Poly in U over QQ[v],
    truncated at U^order after each product; returns the series of x, R(x) and P(x)."""
    import sympy as sp
    v, U, X = sp.symbols("v U X")
    N = order
    dom = sp.QQ[v]

    def P_(e):
        return sp.Poly(e, U, domain=dom)

    def trunc(p):
        return P_(sum(p.coeff_monomial(U ** k) * U ** k for k in range(N + 1)))

    def mul(a, b):
        return trunc(a * b)

    def compose(coeffs, xs):                                   # sum_k coeffs[k] xs^k by Horner, truncated
        out = P_(0)
        for c in reversed(coeffs):
            out = trunc(mul(out, xs) + P_(c))
        return out
    Rser = sp.series(sp.sqrt(1 + X ** 2), X, 0, N + 1).removeO()
    Aser = sp.series(sp.asinh(X), X, 0, N + 1).removeO()
    Rc = [Rser.coeff(X, k) for k in range(N + 1)]
    Ac = [Aser.coeff(X, k) for k in range(N + 1)]
    Pc = [(1 if k == 2 else 0) - (1 if k == 0 else 0) - Rc[k] + (Ac[k - 1] if k >= 1 else 0) for k in range(N + 1)]
    s = P_(sum(2 * U * (-v * U) ** k for k in range(N)))
    xs = P_(0)
    for _ in range(N + 1):                                     # x = s P(x), a contraction at s = 0
        xs = mul(s, compose(Pc, xs))
    return dict(sp=sp, v=v, U=U, x=xs, R=compose(Rc, xs), P=compose(Pc, xs), order=N, mul=mul, trunc=trunc, P_=P_)


def derive_D2():
    C = series_chart(7)
    sp, v, U, N = C["sp"], C["v"], C["U"], C["order"]
    xs, Rs, Ps, mul, trunc, P_ = C["x"], C["R"], C["P"], C["mul"], C["trunc"], C["P_"]

    def inverse(a, a0):                                        # Newton for 1/a, a = a0 + O(U^2)
        inv = P_(sp.Rational(1, 1) / a0)
        for _ in range(4):
            inv = mul(inv, P_(2) - mul(a, inv))
        return inv
    Ax = trunc(P_(1) - inverse(Rs, 1))                         # A = 1 - 1/R at m = 1/2
    coeffs = [sp.expand(Ax.coeff_monomial(U ** k)) for k in range(N + 1)]
    if MUT == "d_chartw":
        E = [sp.expand(-c / 2) for c in coeffs[1:]]            # w = -U: E = -A/(2U)
        low_ok = coeffs[1] == 0
    else:
        E = [sp.expand(c / 2) for c in coeffs[2:]]             # w = U^2
        low_ok = coeffs[0] == 0 and coeffs[1] == 0
    E0 = sp.simplify(E[0])
    inv = inverse(trunc(mul(Rs, trunc(Rs + P_(1)))), 2)
    vU2 = P_(sum((k + 1) * (-v) ** k * U ** k for k in range(N + 1)))        # 1/(1 + vU)^2
    Ecl = trunc(mul(P_(2) * mul(Ps, Ps), mul(inv, vU2)))
    same = low_ok and all(sp.simplify(sp.expand(Ecl.coeff_monomial(U ** k) - E[k])) == 0 for k in range(min(len(E), N - 1)))
    r_ok = sp.expand(Rs.coeff_monomial(1) - 1) == 0 and Rs.coeff_monomial(U) == 0
    x_lin = sp.simplify(xs.coeff_monomial(U))
    ok = (E0 == 4) and r_ok and sp.simplify(x_lin + E0) == 0 and same
    check("D2", "chart regular at U = 0, kappa = 0: x(v,U), r, E have analytic series (polynomials in v at each order, no logarithm); E(v,0) = 4, x_U = -E, "
          "r - 1 = O(U^2); E = A/(2U^2) equals 2P^2/(R(R+1)(1+vU)^2) to O(U^%d)" % (N - 3), ok, f"E(v,0) = {E0}, x_U(v,0) = {x_lin}, closed form agrees: {same}")


def derive_D3(S):
    sp = S["sp"]
    t, v = S["t"], S["v"]
    Dv, DU, R = S["Dv"], S["DU"], S["R"]
    jets = {"r_v": Dv(R), "r_U": DU(R) / S["E"], "phi_v": S["Phip"] * S["A"] / 2, "F_v": Dv(-sp.log(S["E"]))}      # r_U / E: the factor E is nonzero (D2)
    at_h = {k: sp.simplify(sp.simplify(e).subs(t, 1).subs(S["m"], sp.Rational(1, 2))) for k, e in jets.items()}
    zero = all(e == 0 for e in at_h.values())
    a = sp.Function("a")(v)
    Fv0, rv0, pv0 = at_h["F_v"], at_h["r_v"], at_h["phi_v"]
    b = sp.Function("b")(v)
    c = sp.Function("c")(v)
    dC = sp.diff(a, v, 2) + Fv0 * sp.diff(a, v) + rv0 * sp.diff(b, v) + (-1 * sp.Rational(1, 2)) * pv0 ** 2 * a - pv0 * c.diff(v)
    ok = zero and sp.simplify(dC - sp.diff(a, v, 2)) == 0
    check("D3", "on H+ (x = 0): r_v = r_U/E = phi_v = F_v = 0, so the linearized C_vv is dr_vv and dr_H = c1 + c2 v (NED has no T_vv)", ok,
          "jets at x = 0: " + ", ".join(f"{k}={e}" for k, e in at_h.items()))


def series_E_jets(C):
    """E, x, r, phi_c, g as truncated series from the chart series; returns sympy expressions in (v, U) (polynomials in U) at order N."""
    sp, v, U, N = C["sp"], C["v"], C["U"], C["order"]
    xs, Rs, Ps, mul, trunc, P_ = C["x"], C["R"], C["P"], C["mul"], C["trunc"], C["P_"]

    def inverse(a, a0):
        inv = P_(sp.Rational(1, 1) / a0)
        for _ in range(4):
            inv = mul(inv, P_(2) - mul(a, inv))
        return inv
    d0 = trunc(mul(Rs, trunc(Rs + P_(1))))
    inv = inverse(d0, 2)
    vU2 = P_(sum((k + 1) * (-v) ** k * U ** k for k in range(N + 1)))
    E = trunc(mul(P_(2) * mul(Ps, Ps), mul(inv, vU2)))
    X = sp.Symbol("X")
    atc = sp.series(sp.atan(X), X, 0, N + 1).removeO()
    at = P_(0)
    for k in reversed(range(N + 1)):
        at = trunc(mul(at, xs) + P_(atc.coeff(X, k)))
    return dict(E=E, x=xs, r=Rs, atan=at, inverse=inverse, mul=mul, trunc=trunc, P_=P_)


def derive_D8():
    """Pure gauge on H+ of the extremal chart, from the series of D2: closed forms used by P1."""
    import sympy as sp
    C = series_chart(7)
    J = series_E_jets(C)
    v, U, N = C["v"], C["U"], C["order"]
    E, xs, Rs, at, inverse, mul, trunc, P_ = (J[k] for k in ("E", "x", "r", "atan", "inverse", "mul", "trunc", "P_"))
    Ee, xe, re_, phe = E.as_expr(), xs.as_expr(), Rs.as_expr(), SQ2e(sp) * at.as_expr()
    Fe = -sp.log(Ee)
    ge = xe * re_ / sp.sqrt(2)
    xi = sp.Function("xi")(v)
    e0, e1, e2 = sp.symbols("eta0 eta1 eta2")
    eta = e0 + e1 * U + e2 * U ** 2
    sg = -1 if MUT == "d_gsign" else 1
    dr = xi * sp.diff(re_, v) + eta * sp.diff(re_, U)
    dph = xi * sp.diff(phe, v) + eta * sp.diff(phe, U)
    dF = xi * sp.diff(Fe, v) + eta * sp.diff(Fe, U) - sg * (sp.diff(xi, v) + sp.diff(eta, U))
    dY = dr - ge * dph
    at0 = lambda e: sp.simplify(sp.series(e, U, 0, 1).removeO().subs(U, 0)) if False else sp.simplify(e.subs(U, 0))
    got = {
        "dr_H": at0(dr), "dphi_H": at0(dph), "dF_H": at0(dF), "d_U dr": at0(sp.diff(dr, U)), "d_U dphi": at0(sp.diff(dph, U)), "d_U Y": at0(sp.diff(dY, U)),
    }
    want = {
        "dr_H": 0, "dphi_H": -4 * sp.sqrt(2) * e0, "dF_H": 2 * v * e0 - sp.diff(xi, v) - e1, "d_U dr": 16 * e0,
        "d_U dphi": -4 * sp.sqrt(2) * e1 + 8 * sp.sqrt(2) * e0 * v, "d_U Y": 0,
    }
    bad = [k for k in got if sp.simplify(got[k] - want[k]) != 0]
    check("D8", "pure gauge on H+ (extremal chart series, generic xi(v), eta(U)): dr_H = 0, dphi_H = -4 sqrt2 eta(0), dF_H = 2 v eta(0) - xi' - eta'(0), d_U dr_H = 16 eta(0), "
          "d_U dphi_H = -4 sqrt2 eta'(0) + 8 sqrt2 eta(0) v, d_U Y_H = 0", not bad, "mismatch: " + (", ".join(bad) if bad else "none") + "; " + "; ".join(f"{k} = {got[k]}" for k in got))


def SQ2e(sp):
    return sp.sqrt(2)


def derive_D9(B):
    """Horizon equations of the linearized system at U = 0 of the extremal chart (jets: r = 1, r_v = r_U = phi_v = 0, phi_U = -4 sqrt2, E = 4, V1 = 0, V2 = -1,
    Lambda = 3/5, Lambda_r = -3): d_v d_U dr = -2 dr_H and d_v d_U dphi = -2 dphi_H + 4 sqrt2 d_v dr_H; with D3 they give d_U dr_H = D0 - 2 c1 v - c2 v^2."""
    import sympy as sp
    B0, Bp, Bq, syms = B
    r, rp, rq, pp, pq, E, V0, V1, V2, L0, L1, L2 = syms
    m = sp.Rational(1, 2)
    R0 = 1
    sub = {r: 1, rp: 0, rq: 0, pp: 0, pq: -4 * sp.sqrt(2), E: 4, V0: 4 * m / 5, V1: 0, V2: -2 * m, L0: 6 * m / 5, L1: -5 * 6 * m / 5, L2: 30 * 6 * m / 5}
    M0, Mp, Mq = (M.subs(sub) for M in (B0, Bp, Bq))
    v = sp.Symbol("v")
    a, b, c = (sp.Function(n)(v) for n in "abc")                  # horizon values of dr, dF, dphi
    aU, bU, cU = (sp.Function(n)(v) for n in ("aU", "bU", "cU"))   # their U-derivatives on H+
    f = sp.Matrix([a, b, c])
    fv = f.diff(v)
    fU = sp.Matrix([aU, bU, cU])
    rhs = M0 * f + Mp * fv + Mq * fU
    # d_v d_U f_i = rhs_i on U = 0
    r0 = sp.simplify(rhs[0])
    r2 = sp.simplify(rhs[2])
    ok = sp.simplify(r0 + 2 * a) == 0 and sp.simplify(r2 - (-2 * c + 4 * sp.sqrt(2) * sp.diff(a, v))) == 0
    check("D9", "horizon equations on U = 0 of the extremal chart from the matrices of D4: d_v d_U dr = -2 dr_H, d_v d_U dphi = -2 dphi_H + 4 sqrt2 d_v dr_H "
          "(so d_U dr_H = D0 - 2 c1 v - c2 v^2 when dr_H = c1 + c2 v)", ok, f"row 0 -> {r0}; row 2 -> {r2}")


# ---- D4: the linear system U_vU = B0 U + Bv U_v + BU U_U, U = (dr, dF, dphi), from the nonlinear right-hand sides --------------------------
def linear_matrices(sp, with_ned=True):
    """Symbolic B0, Bp, Bq (3x3) in the jets (r, rp, rq, php, phq, E, V0, V1, V2, L0, L1, L2); p = v, q = U. eps = -1."""
    r, rp, rq, pp, pq, E, V0, V1, V2, L0, L1, L2 = sp.symbols("r rp rq pp pq E V0 V1 V2 L0 L1 L2")
    F, ph = sp.symbols("F ph")
    Es = sp.exp(-F)
    Vf, Lf = sp.Function("Vf"), sp.Function("Lf")
    ned = 1 if with_ned else 0
    rhs = [-(rp * rq + Es / 2) / r + (Vf(ph) + ned * Lf(r)) * r * Es / 2,
           -2 * (rp * rq + Es / 2) / r ** 2 - pp * pq - ned * (r * sp.diff(Lf(r), r) / 2) * Es,
           -(rp * pq + rq * pp) / r + Es * sp.diff(Vf(ph), ph) / 2]
    fld, dp, dq = [r, F, ph], [rp, None, pp], [rq, None, pq]

    def jets(e):
        e = e.subs(sp.Derivative(Vf(ph), (ph, 2)), V2).subs(sp.Derivative(Vf(ph), ph), V1).subs(Vf(ph), V0)
        e = e.subs(sp.Derivative(Lf(r), (r, 2)), L2).subs(sp.Derivative(Lf(r), r), L1).subs(Lf(r), L0)
        return sp.simplify(e.subs(sp.exp(-F), E).subs(sp.exp(F), 1 / E))
    B0 = sp.zeros(3, 3)
    Bp = sp.zeros(3, 3)
    Bq = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            B0[i, j] = jets(sp.diff(rhs[i], fld[j]))
            Bp[i, j] = jets(sp.diff(rhs[i], dp[j])) if dp[j] is not None else 0
            Bq[i, j] = jets(sp.diff(rhs[i], dq[j])) if dq[j] is not None else 0
    return B0, Bp, Bq, (r, rp, rq, pp, pq, E, V0, V1, V2, L0, L1, L2)


def coefK_reference(sp, syms):
    """horizon_sector.coefK transcribed (potential only; p = V, m = U there): the entries of #248's linear system."""
    r, rp, rq, pp, pq, E, V0, V1, V2, L0, L1, L2 = syms
    B0 = sp.zeros(3, 3)
    Bp = sp.zeros(3, 3)
    Bq = sp.zeros(3, 3)
    B0[0, 0] = E * V0 / 2 + E / (2 * r ** 2) + rq * rp / r ** 2
    B0[0, 1] = -E * V0 * r / 2 + E / (2 * r)
    B0[0, 2] = E * V1 * r / 2
    Bp[0, 0] = -rq / r
    Bq[0, 0] = -rp / r
    B0[1, 0] = 2 * E / r ** 3 + 4 * rq * rp / r ** 3
    B0[1, 1] = E / r ** 2
    Bp[1, 0] = -2 * rq / r ** 2
    Bq[1, 0] = -2 * rp / r ** 2
    Bp[1, 2] = -pq
    Bq[1, 2] = -pp
    B0[2, 0] = (pq * rp + pp * rq) / r ** 2
    B0[2, 1] = -E * V1 / 2
    B0[2, 2] = E * V2 / 2
    Bp[2, 0] = -pq / r
    Bq[2, 0] = -pp / r
    Bp[2, 2] = -rq / r
    Bq[2, 2] = -rp / r
    return B0, Bp, Bq


def derive_D4():
    import sympy as sp
    B0, Bp, Bq, syms = linear_matrices(sp, with_ned=(MUT != "d_ned"))
    r, rp, rq, pp, pq, E, V0, V1, V2, L0, L1, L2 = syms
    if MUT == "d_cross":
        Bp[1, 2] = pq                                       # the sign of the phi_p phi_q cross term of the F equation
    # at L0 = L1 = L2 = 0 the matrices equal horizon_sector.coefK
    R0, Rp, Rq = coefK_reference(sp, syms)
    z = {L0: 0, L1: 0, L2: 0}
    diffs = [sp.simplify((M.subs(z) - Mr)) for M, Mr in ((B0, R0), (Bp, Rp), (Bq, Rq))]
    same248 = all(d == sp.zeros(3, 3) for d in diffs)
    # the NED part: only B0[0,0], B0[0,1](via E V0 -> E (V0 + L0)), B0[1,2]... listed
    ned = sp.simplify(B0 - B0.subs(z))
    ned_entries = {f"B0[{i},{j}]": ned[i, j] for i in range(3) for j in range(3) if ned[i, j] != 0}
    nonzero_ok = set(ned_entries) == {"B0[0,0]", "B0[0,1]", "B0[1,0]", "B0[1,1]"}
    ok = same248 and nonzero_ok
    check("D4", "the linear system derived from the nonlinear right-hand sides equals horizon_sector.coefK's entries at Lambda = 0; the NED terms enter "
          "B0[0,0], B0[0,1], B0[1,0], B0[1,1] only", ok, "NED entries: " + "; ".join(f"{k} = {e}" for k, e in ned_entries.items()))
    return B0, Bp, Bq, syms


def chart_jets(S):
    """The background jets of the chart as expressions in (t, m, U, w(U)): r, r_v, r_U, phi_v, phi_U, E, F_v, F_U, V0, V1, V2, L0, L1, L2."""
    sp = S["sp"]
    Dv, DU, E, R, Phip, V, Lam, Dx, A = (S[k] for k in ("Dv", "DU", "E", "R", "Phip", "V", "Lam", "Dx", "A"))
    F = -sp.log(E)
    J = dict(r=R, rv=Dv(R), rU=DU(R), pv=Phip * A / 2, pU=-Phip * E, E=E, Fv=Dv(F), FU=DU(F), V0=V)
    J["V1"] = Dx(V) / Phip
    J["V2"] = Dx(J["V1"]) / Phip
    J["L0"] = Lam
    J["L1"] = Dx(Lam) / Dx(R)
    J["L2"] = Dx(J["L1"]) / Dx(R)
    return J


def derive_D5(S, B):
    """pure gauge dr = xi r_v + eta r_U, dphi = xi phi_v + eta phi_U, dF = xi F_v + eta F_U - xi' - eta' solves the linearized evolution equations and the two
    constraints for generic xi(v), eta(U), generic w(U); the invariant Y = dr - g dphi, g = R'/Phi' = x R/sqrt2, vanishes on it."""
    sp = S["sp"]
    B0, Bp, Bq, syms = B
    v, U = S["v"], S["U"]
    Dv, DU = S["Dv"], S["DU"]
    J = chart_jets(S)
    sub = dict(zip(syms, (J["r"], J["rv"], J["rU"], J["pv"], J["pU"], J["E"], J["V0"], J["V1"], J["V2"], J["L0"], J["L1"], J["L2"])))
    xi, eta = sp.Function("xi")(v), sp.Function("eta")(U)
    sg = -1 if MUT == "d_gsign" else 1
    d = [xi * J["rv"] + eta * J["rU"], xi * J["Fv"] + eta * J["FU"] - sg * (sp.diff(xi, v) + sp.diff(eta, U)), xi * J["pv"] + eta * J["pU"]]
    M0, Mp, Mq = (M.subs(sub) for M in (B0, Bp, Bq))
    dv = [Dv(e) for e in d]
    dU = [DU(e) for e in d]
    res = []
    for i in range(3):
        rhs = sum(M0[i, j] * d[j] + Mp[i, j] * dv[j] + Mq[i, j] * dU[j] for j in range(3))
        res.append(sp.simplify(DU(dv[i]) - rhs))
    eps = -1
    CV = Dv(dv[0]) + J["Fv"] * dv[0] + J["rv"] * dv[1] + sp.Rational(eps, 2) * J["pv"] ** 2 * d[0] + eps * J["r"] * J["pv"] * dv[2]
    CU = DU(dU[0]) + J["FU"] * dU[0] + J["rU"] * dU[1] + sp.Rational(eps, 2) * J["pU"] ** 2 * d[0] + eps * J["r"] * J["pU"] * dU[2]
    res += [sp.simplify(CV), sp.simplify(CU)]
    g = (S["x"] * S["Rb"]) / sp.sqrt(2)
    Yinv = sp.simplify(d[0] - g * d[2])
    nz = [i for i, e in enumerate(res) if e != 0]
    ok = not nz and Yinv == 0
    check("D5", "exact pure gauge (generic xi(v), eta(U), w(U)) solves the 3 linearized evolution equations and both linearized constraints; "
          "Y = dr - (xR/sqrt2) dphi is zero on it", ok, f"nonzero residuals among [r, F, phi, C_vv, C_UU]: {nz}; Y = {Yinv}")


def derive_D6(B):
    import sympy as sp
    for mv in ((sp.Rational(1, 2), sp.Rational(7, 10)) if MUT != 'dbg' else (sp.Rational(1, 2),)):
        derive_D6_at(B, mv)


def derive_D6_at(B, mv):
    """The chart's linearized system for perturbations exp(W t) f(x), t = (v + u)/2, u = -1/U (w = U^2): the gauge-invariant Y = dr - g dphi, g = xR/sqrt2,
    obeys bounce.py's master equation, written in x, up to the constraints: the residual Z_W of bounce's equation is a combination of C_vv and C_UU (W symbolic).
    At W = 0 the two constraints coincide and Z_0 is not in their span: the static solutions carry the extra static term of #232's Part C.
    The scalar is rescaled, dphi = sqrt2 dpsi, so that every coefficient is a rational function of (t, m, W)."""
    import sympy as sp
    S = sym_setup(wexpr=lambda U: U ** 2, mval=mv)
    B0, Bp, Bq, syms = B
    t, m, U, W = S["t"], S["m"], S["U"], sp.Symbol("W")
    Dx, A, Rb, Lam, E = S["Dx"], S["A"], S["Rb"], S["Lam"], S["E"]
    J = chart_jets(S)
    sub = dict(zip(syms, (J["r"], J["rv"], J["rU"], J["pv"], J["pU"], J["E"], J["V0"], J["V1"], J["V2"], J["L0"], J["L1"], J["L2"])))
    s2 = sp.sqrt(2)
    Dm, Dmi = sp.diag(1, 1, s2), sp.diag(1, 1, 1 / s2)
    M0, Mp, Mq = (sp.simplify(Dmi * M.subs(sub) * Dm) for M in (B0, Bp, Bq))
    names = ["a", "b", "c"]                                   # c = dpsi, dphi = sqrt2 dpsi
    jet = {n: sp.symbols(f"{n}0 {n}1 {n}2 {n}3") for n in names}

    def Dxj(e):
        out = sp.diff(e, t) * t / Rb
        for n in names:
            for k in range(3):
                out += sp.diff(e, jet[n][k]) * jet[n][k + 1]
        return out

    def Dv(e):
        return A / 2 * Dxj(e) + W / 2 * e

    def DU(e):
        return sp.diff(e, U) - E * Dxj(e) + W / (2 * U ** 2) * e
    f = [jet[n][0] for n in names]
    fv = [Dv(e) for e in f]
    fU = [DU(e) for e in f]
    rows = [DU(fv[i]) - sum(M0[i, j] * f[j] + Mp[i, j] * fv[j] + Mq[i, j] * fU[j] for j in range(3)) for i in range(3)]
    sol = {}
    for i, n in enumerate(names):
        j2 = jet[n][2]
        cf = sp.cancel(sp.diff(rows[i], j2))
        sol[j2] = sp.cancel(-(rows[i] - cf * j2).subs(j2, 0) / cf)
    pvp, pUp = sp.cancel(J["pv"] / s2), sp.cancel(J["pU"] / s2)               # psi_v, psi_U of the background
    Cvv = Dv(fv[0]) + J["Fv"] * fv[0] + J["rv"] * fv[1] - pvp ** 2 * f[0] - 2 * J["r"] * pvp * fv[2]
    Cuu = DU(fU[0]) + J["FU"] * fU[0] + J["rU"] * fU[1] - pUp ** 2 * f[0] - 2 * J["r"] * pUp * fU[2]
    Cvv, Cuu = (sp.cancel(sp.expand(c_.subs(sol))) for c_ in (Cvv, Cuu))
    g = S["x"] * Rb                                            # g sqrt2: Y = dr - g dphi = a - (x R) dpsi
    Y0 = jet["a"][0] - g * jet["c"][0]
    Y1 = Dxj(Y0)
    Y2 = sp.cancel(sp.expand(Dxj(Y1).subs(sol)))
    Ap = Dx(A)
    LamR = Dx(Lam) / Dx(Rb)
    ned = 0 if MUT == "d_ned" else 1
    cy1 = 3 / S["x"] if MUT == "d_master" else 2 / S["x"]
    P1 = cy1 - Ap / A
    P0 = 1 / Rb ** 4 - Ap / (S["x"] * A * Rb ** 2) - 2 / (A * Rb ** 2) - ned * Rb * LamR / A
    Zr = sp.expand(Y2 - (P1 * Y1 + (P0 + W ** 2 / A ** 2) * Y0))
    vars_ = [jet[n][k] for k in (0, 1) for n in names]
    co = lambda e: [sp.cancel(sp.expand(e).coeff(s_)) for s_ in vars_]
    z, c1, c2 = co(Zr), co(Cvv), co(Cuu)
    l1, l2 = sp.symbols("l1 l2")
    eqs = [z[i] - l1 * c1[i] - l2 * c2[i] for i in range(6)]
    solv = sp.solve(eqs[:2], [l1, l2], dict=True)
    in_span = bool(solv) and all(sp.cancel(e.subs(solv[0])) == 0 for e in eqs)
    def up_to_scalar(vec):                                       # U-free up to an overall factor (a power of U): every ratio to the first nonzero entry has no U
        ref = next(e for e in vec if e != 0)
        return all(not sp.cancel(e / ref).has(U) for e in vec)
    Ufree = all(up_to_scalar(vv_) for vv_ in (z, c1, c2))
    z0, cc0 = [sp.cancel(e.subs(W, 0)) for e in z], [sp.cancel(e.subs(W, 0)) for e in c1]
    minors0 = [sp.cancel(z0[i] * cc0[j] - z0[j] * cc0[i]) for i in range(6) for j in range(i + 1, 6)]
    static_extra = any(mn != 0 for mn in minors0)
    ok = in_span and Ufree and static_extra
    check("D6" + ("" if mv == sp.Rational(1, 2) else "'"), "m = %s: perturbations exp(Wt) f(x) of the chart's system:" % mv + " bounce.py's master equation for Y = dr - g dphi holds up to the constraints (Z_W in span{C_vv, C_UU}, "
          "W symbolic; Z, C_vv, C_UU have no U in any coefficient up to an overall factor); at W = 0 the span is one constraint and Z_0 is outside it (the static term of #232 Part C)", ok,
          f"in span: {in_span}; U-free: {Ufree}; static extra term at W = 0: {static_extra}")
    # numeric: Vhat from the Y equation's coefficients against bounce.Bg.Vhat
    import bounce
    worst = 0.0
    bg = bounce.Bg("sv", float(mv))
    Vh = sp.lambdify(t, A ** 2 * (P1 + S["x"] * P0) / S["x"], "mpmath")
    for xv in (0.3, 0.8, 1.7, 3.1):
        tv = xv + math.sqrt(xv * xv + 1)                       # e^y with x = sinh y
        ref = float(bg.Vhat(np.array(xv)))
        worst = max(worst, abs(float(Vh(tv)) - ref) / max(abs(ref), 1e-30))
    check("D6b" + ("" if mv == sp.Rational(1, 2) else "'"), "m = %s: the Y equation's potential, from the coefficients used in D6, equals bounce.Bg.Vhat (four x)" % mv, worst < 1e-12, f"max relative difference {worst:.2e}")


def derive_D7():
    """closed forms used by the sub-extremal contrast (m > 1/2, a_h = sqrt(4m^2-1), c = 2m = R_h): Pi~ = exp(2 kappa x*) = e^{2 kappa (x + 2m asinh x)} (x - a_h)/(c x + a_h R),
    kappa = a_h/(8 m^2); (x - a_h)/Pi~ -> K at the horizon with K = 2 a_h c e^{-2 kappa (a_h + 2m asinh a_h)}."""
    import sympy as sp
    x, m = sp.symbols("x m", positive=True)
    R = sp.sqrt(x ** 2 + 1)
    a = sp.sqrt(4 * m ** 2 - 1)
    c = 2 * m
    kap = a / (8 * m ** 2)
    A = 1 - 2 * m / R
    lnPi = 2 * kap * (x + 2 * m * sp.asinh(x)) + sp.log(x - a) - sp.log(c * x + a * R)
    if MUT == "d_K":
        lnPi = 2 * kap * (x + 2 * m * sp.asinh(x)) + sp.log(x - a) - sp.log(c * x - a * R)
    resid = sp.diff(lnPi, x) / (2 * kap) - 1 / A
    worst = 0.0
    for mv in (0.52, 0.55, 0.7, 1.3):
        for xv in (0.5, 1.1, 2.7):
            val = resid.subs({m: sp.Rational(str(mv)), x: sp.Rational(str(xv))})
            worst = max(worst, abs(float(val)))
    kap_ok = max(abs(float(sp.simplify((sp.diff(A, x) / 2).subs(x, a) - kap).subs(m, sp.Rational(str(mv))))) for mv in (0.52, 0.7, 1.3)) < 1e-14
    check("D7", "kappa = A'(a_h)/2 = a_h/(8m^2) and d ln(Pi~)/dx / (2 kappa) = 1/A (the closed form of x*), four members, three points each",
          worst < 1e-12 and kap_ok, f"max |residual| {worst:.2e}")


def derive_command():
    S = sym_setup()
    if want("D1"):
        derive_D1(S)
    if want("D2"):
        derive_D2()
    if want("D3"):
        derive_D3(S)
    B = derive_D4() if any(want(c) for c in ("D4", "D5", "D6", "D9")) else None
    if want("D5"):
        derive_D5(S, B)
    if want("D6"):
        derive_D6(B)
    if want("D7"):
        derive_D7()
    if want("D8"):
        derive_D8()
    if want("D9"):
        derive_D9(B)
    return finish()



# ======================================================================================================================
# N-series: the solver
# ======================================================================================================================
import numba as nb  # noqa: E402

# parameter slots: 0 E multiplier (k_E), 1 NED multiplier (k_ned), 2 sign of the phi_p phi_q cross terms (k_cross), 3 sign of the ray constraint source (k_con)
PAR0 = np.array([1.0, 1.0, 1.0, 1.0])
if MUT == "k_E":
    PAR0[0] = 1.01
if MUT == "k_ned":
    PAR0[1] = 0.0
if MUT == "k_cross":
    PAR0[2] = -1.0
if MUT == "k_con":
    PAR0[3] = -1.0

# chart kinds: bg = (kind, m, kappa, a_h); kind 0 = extremal (U = -1/u), 1 = sub-extremal (U = -exp(-kappa u))


def make_bg(m):
    m = float(m)
    if abs(m - 0.5) < 1e-14:
        return np.array([0.0, 0.5, 0.0, 0.0])
    a = math.sqrt(4 * m * m - 1)
    return np.array([1.0, m, a / (8 * m * m), a])


@nb.njit(cache=True)
def _solve_x(bg, v, U):
    """x(v, U): extremal x/P(x) = 2U/(1+vU); sub-extremal Q(x) = -U e^{kappa v}."""
    m = bg[1]
    if bg[0] == 0.0:
        s = 2.0 * U / (1.0 + v * U)
        x = -2.0 * s
        for _ in range(60):
            R = math.sqrt(1.0 + x * x)
            ash = math.asinh(x)
            P = x * x - 1.0 - R + x * ash
            g = x - s * P
            gp = 1.0 - s * (2.0 * x + ash)
            dx = g / gp
            x -= dx
            if abs(dx) < 1e-16 * (1.0 + abs(x)):
                break
        return x
    kap, a = bg[2], bg[3]
    c = 2.0 * m
    Pt = -U * math.exp(kap * v)
    x = a
    R = math.sqrt(1.0 + x * x)
    Qp0 = math.exp(2 * kap * (x + 2 * m * math.asinh(x))) / (c * x + a * R)
    x = a + Pt / Qp0
    for _ in range(80):
        R = math.sqrt(1.0 + x * x)
        ex = math.exp(2 * kap * (x + 2 * m * math.asinh(x)))
        den = c * x + a * R
        Q = ex * (x - a) / den
        dQ = ex * (2 * kap * (1.0 + 2 * m / R) * (x - a) / den + ((c * x + a * R) - (x - a) * (c + a * x / R)) / den ** 2)
        dx = (Q - Pt) / dQ
        xn = x - dx
        if xn <= -a + 1e-6:
            xn = 0.5 * (x - a + 1e-6)
        x = xn
        if abs(dx) < 1e-16 * (1.0 + abs(x)):
            break
    return x


@nb.njit(cache=True)
def jets(bg, v, U):
    """(x, r, r_v, r_U, phi_v, phi_U, E, F_v, F_U, V0, V1, V2, L0, L1, L2) of the sourced SV background at (v, U); eps = -1; phi canonical (sqrt2 arctan x)."""
    m = bg[1]
    x = _solve_x(bg, v, U)
    R = math.sqrt(1.0 + x * x)
    A = 1.0 - 2.0 * m / R
    Rp = x / R
    Php = SQ2 / (R * R)
    if bg[0] == 0.0:
        ash = math.asinh(x)
        P = x * x - 1.0 - R + x * ash
        dP = 2.0 * x + ash
        den = 1.0 + v * U
        E = 2.0 * P * P / (R * (R + 1.0) * den * den)
        ex = 2.0 * dP / P - Rp / R - Rp / (R + 1.0)
        Fv = -ex * A / 2.0 + 2.0 * U / den
        FU = ex * E + 2.0 * v / den
    else:
        kap, a = bg[2], bg[3]
        c = 2.0 * m
        E = (x + a) * (c * x + a * R) * math.exp(-2 * kap * (x + 2 * m * math.asinh(x)) + kap * v) / (2 * kap * R * (R + 2 * m))
        ex = 1.0 / (x + a) + (c + a * Rp) / (c * x + a * R) - 2 * kap * (1.0 + 2 * m / R) - Rp / R - Rp / (R + 2 * m)
        Fv = -ex * A / 2.0 - kap
        FU = ex * E
    r = R
    V0 = 4.0 * m / (5.0 * R ** 5)
    V1 = -2.0 * SQ2 * m * x / R ** 5
    V2 = -2.0 * m * (1.0 / R ** 3 - 5.0 * x * x / R ** 5)
    L0 = 6.0 * m / (5.0 * R ** 5)
    L1 = -5.0 * L0 / r
    L2 = 30.0 * L0 / (r * r)
    return x, r, Rp * A / 2.0, -Rp * E, Php * A / 2.0, -Php * E, E, Fv, FU, V0, V1, V2, L0, L1, L2


@nb.njit(cache=True)
def coef(bg, par, v, U, B0, Bp, Bq):
    x, r, rp, rq, pp, pq, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, v, U)
    E = E * par[0]
    n = par[1]
    cr = par[2]
    for i in range(3):
        for j in range(3):
            B0[i, j] = 0.0
            Bp[i, j] = 0.0
            Bq[i, j] = 0.0
    r2 = r * r
    B0[0, 0] = E * V0 / 2 + E / (2 * r2) + rq * rp / r2 + n * E * (L0 + r * L1) / 2
    B0[0, 1] = -E * V0 * r / 2 + E / (2 * r) - n * E * L0 * r / 2
    B0[0, 2] = E * V1 * r / 2
    Bp[0, 0] = -rq / r
    Bq[0, 0] = -rp / r
    B0[1, 0] = 2 * E / (r2 * r) + 4 * rq * rp / (r2 * r) - n * E * (L1 + r * L2) / 2
    B0[1, 1] = E / r2 + n * E * r * L1 / 2
    Bp[1, 0] = -2 * rq / r2
    Bq[1, 0] = -2 * rp / r2
    Bp[1, 2] = -cr * pq
    Bq[1, 2] = -cr * pp
    B0[2, 0] = (pq * rp + pp * rq) / r2
    B0[2, 1] = -E * V1 / 2
    B0[2, 2] = E * V2 / 2
    Bp[2, 0] = -pq / r
    Bq[2, 0] = -pp / r
    Bp[2, 2] = -rq / r
    Bq[2, 2] = -rp / r


@nb.njit(cache=True)
def _solve3(M, rhs, out):
    a = M.copy()
    b = rhs.copy()
    for c in range(3):
        p = c
        for r_ in range(c + 1, 3):
            if abs(a[r_, c]) > abs(a[p, c]):
                p = r_
        if p != c:
            for k in range(3):
                a[c, k], a[p, k] = a[p, k], a[c, k]
            b[c], b[p] = b[p], b[c]
        for r_ in range(c + 1, 3):
            f = a[r_, c] / a[c, c]
            for k in range(c, 3):
                a[r_, k] -= f * a[c, k]
            b[r_] -= f * b[c]
    for c in range(2, -1, -1):
        s = b[c]
        for k in range(c + 1, 3):
            s -= a[c, k] * out[k]
        out[c] = s / a[c, c]


@nb.njit(cache=True)
def march(bg, par, UL, UR, v0, U0, hv, hU):
    """The rectangle v in [v0, v0 + Nv hv], U in [U0, U0 + Nu hU]. UL[:, i] = data on v = v0, UR[:, j] = data on U = U0. Returns Ua[q, j, i]. Cell scheme of linear._cell."""
    Nu = UL.shape[1] - 1
    Nv = UR.shape[1] - 1
    Ua = np.zeros((3, Nv + 1, Nu + 1))
    for q in range(3):
        for i in range(Nu + 1):
            Ua[q, 0, i] = UL[q, i]
        for j in range(Nv + 1):
            Ua[q, j, 0] = UR[q, j]
    B0 = np.zeros((3, 3))
    Bp = np.zeros((3, 3))
    Bq = np.zeros((3, 3))
    M = np.zeros((3, 3))
    rhs = np.zeros(3)
    out = np.zeros(3)
    H = hv * hU
    for j in range(Nv):
        for i in range(Nu):
            coef(bg, par, v0 + (j + 0.5) * hv, U0 + (i + 0.5) * hU, B0, Bp, Bq)
            for a_ in range(3):
                s = Ua[a_, j + 1, i] + Ua[a_, j, i + 1] - Ua[a_, j, i]
                for b_ in range(3):
                    M[a_, b_] = (1.0 if a_ == b_ else 0.0) - H * B0[a_, b_] / 4 - 0.5 * hU * Bp[a_, b_] - 0.5 * hv * Bq[a_, b_]
                    S_, E_, W_ = Ua[b_, j, i], Ua[b_, j + 1, i], Ua[b_, j, i + 1]
                    s += H * (B0[a_, b_] * (S_ + E_ + W_) / 4 + Bp[a_, b_] * (E_ - S_ - W_) / (2 * hv) + Bq[a_, b_] * (W_ - S_ - E_) / (2 * hU))
                rhs[a_] = s
            _solve3(M, rhs, out)
            for a_ in range(3):
                Ua[a_, j + 1, i + 1] = out[a_]
    return Ua


@nb.njit(cache=True)
def gauge_field(bg, v, U, xi, xip, eta, etap):
    x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, v, U)
    return xi * rv + eta * rU, xi * Fv + eta * FU - xip - etap, xi * pv + eta * pU


GAUGE = dict(xi=(0.03, 0.05), eta=(0.03, 4.0))          # xi(v) = 0.03 (1 + 0.05 v), eta(U) = 0.03 (1 + 4 U)
GSIGN = -1.0 if MUT == "k_dF" else 1.0


def gauge_arrays(bg, v0, U0, hv, hU, Nv, Nu, gp=GAUGE):
    out = np.zeros((3, Nv + 1, Nu + 1))
    a0, a1 = gp["xi"]
    b0, b1 = gp["eta"]
    for j in range(Nv + 1):
        v = v0 + j * hv
        xi, xip = a0 * (1 + a1 * v), a0 * a1
        for i in range(Nu + 1):
            U = U0 + i * hU
            eta, etap = b0 * (1 + b1 * U), b0 * b1
            r_, f_, p_ = gauge_field(bg, v, U, xi, GSIGN * xip, eta, GSIGN * etap)
            out[0, j, i], out[1, j, i], out[2, j, i] = r_, f_, p_
    return out


@nb.njit(cache=True)
def _ray_rhs(bg, par, s, axis, fixed, y0, y1, amp, s0, w):
    if axis == 0:                                           # along v at U = fixed
        x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, s, fixed)
        phd, fd = pv, Fv
    else:                                                   # along U at v = fixed
        x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, fixed, s)
        phd, fd = pU, FU
    xx = (s - s0) / w
    ep = amp * (-2.0 * xx / w) * math.exp(-xx * xx)
    return y1, par[3] * r * phd * ep - fd * y1 + 0.5 * phd * phd * y0


@nb.njit(cache=True)
def ray_data(bg, par, axis, fixed, s_start, n, h, amp, s0, w, a0, a1, nsub):
    """(3, n+1) data on a ray with nodes s = s_start + i h: dr from the linearized constraint (RK4), dF = 0, dphi = pulse - pulse(start). Also returns dr_s and dphi_s."""
    out = np.zeros((3, n + 1))
    ds = np.zeros((3, n + 1))
    y0, y1 = a0, a1
    out[0, 0] = y0
    ds[0, 0] = y1
    xx0 = (s_start - s0) / w
    g0 = amp * math.exp(-xx0 * xx0)
    ds[2, 0] = amp * (-2.0 * xx0 / w) * math.exp(-xx0 * xx0)
    hh = h / nsub
    for i in range(n):
        for k in range(nsub):
            s = s_start + i * h + k * hh
            k1a, k1b = _ray_rhs(bg, par, s, axis, fixed, y0, y1, amp, s0, w)
            k2a, k2b = _ray_rhs(bg, par, s + 0.5 * hh, axis, fixed, y0 + 0.5 * hh * k1a, y1 + 0.5 * hh * k1b, amp, s0, w)
            k3a, k3b = _ray_rhs(bg, par, s + 0.5 * hh, axis, fixed, y0 + 0.5 * hh * k2a, y1 + 0.5 * hh * k2b, amp, s0, w)
            k4a, k4b = _ray_rhs(bg, par, s + hh, axis, fixed, y0 + hh * k3a, y1 + hh * k3b, amp, s0, w)
            y0 += hh / 6 * (k1a + 2 * k2a + 2 * k3a + k4a)
            y1 += hh / 6 * (k1b + 2 * k2b + 2 * k3b + k4b)
        out[0, i + 1] = y0
        ds[0, i + 1] = y1
        xx = (s_start + (i + 1) * h - s0) / w
        out[2, i + 1] = amp * math.exp(-xx * xx) - g0
        ds[2, i + 1] = amp * (-2.0 * xx / w) * math.exp(-xx * xx)
    return out, ds


RECT = (0.0, 12.0, -0.06, 0.06)                          # v0, v1, U0, U1
BASE = (120, 24)                                         # Nv, Nu at level 0; level k doubles both
CLASSES = {
    "L": dict(L=(1e-3, 0.0, 0.015)),                     # pulse on the ray v = 0, centred on the horizon
    "R": dict(R=(1e-3, 6.0, 1.0)),                       # pulse on the ray U = U0, support away from the crossing
    "G": dict(L=(1e-3, 0.0, 0.015), R=(1e-3, 6.0, 1.0)),
    "A0": dict(a0=1e-3), "A1R": dict(a1R=1e-3), "A1L": dict(a1L=1e-3),
}


class Run:
    """one characteristic rectangle at level k"""

    def __init__(self, m, k, spec=None, gauge=False, rect=RECT, par=None, nsub=6):
        self.bg = make_bg(m)
        self.par = PAR0.copy() if par is None else par
        self.k = k
        v0, v1, U0, U1 = rect
        self.v0, self.v1, self.U0, self.U1 = rect
        self.Nv, self.Nu = int(round((v1 - v0) / 0.1)) * 2 ** k, int(round((U1 - U0) / 0.005)) * 2 ** k          # level 0: h_v = 0.1, h_U = 0.005
        self.hv, self.hU = (v1 - v0) / self.Nv, (U1 - U0) / self.Nu
        self.ih = self.Nu // 2
        assert abs(U0 + self.ih * self.hU) < 1e-12
        self.v = v0 + self.hv * np.arange(self.Nv + 1)
        self.U = U0 + self.hU * np.arange(self.Nu + 1)
        if gauge:
            self.ex = gauge_arrays(self.bg, v0, U0, self.hv, self.hU, self.Nv, self.Nu)
            self.UL = self.ex[:, 0, :].copy()
            self.UR = self.ex[:, :, 0].copy()
        else:
            spec = spec or {}
            Rr = spec.get("R", (0.0, 3.0, 0.5))
            Ll = spec.get("L", (0.0, 3.0, 0.5))
            a0 = spec.get("a0", 0.0)
            self.UR, self.dUR = ray_data(self.bg, self.par, 0, U0, v0, self.Nv, self.hv, Rr[0], Rr[1], Rr[2], a0, spec.get("a1R", 0.0), nsub)
            self.UL, self.dUL = ray_data(self.bg, self.par, 1, v0, U0, self.Nu, self.hU, Ll[0], Ll[1], Ll[2], a0, spec.get("a1L", 0.0), nsub)
            self.ex = None
        t0 = time.time()
        self.Ua = march(self.bg, self.par, self.UL, self.UR, v0, U0, self.hv, self.hU)
        self.wall = time.time() - t0

    def horizon(self, q=0):
        return self.Ua[q, :, self.ih]

    def trans(self, q=0, order=1):
        f, i, h = self.Ua[q], self.ih, self.hU
        if order == 1:
            return (-f[:, i + 2] + 8 * f[:, i + 1] - 8 * f[:, i - 1] + f[:, i - 2]) / (12 * h)
        return (-f[:, i + 2] + 16 * f[:, i + 1] - 30 * f[:, i] + 16 * f[:, i - 1] - f[:, i - 2]) / (12 * h * h)


def subsample(a, k_from, k_to):
    """restrict a level-k_from array (axes 1, 2) to the nodes of the level-k_to grid (k_to < k_from)"""
    st = 2 ** (k_from - k_to)
    return a[:, ::st, ::st]


def legendre_fit(x, y, deg):
    """least-squares polynomial fit in an orthonormal (Legendre) basis on x; returns (power-basis coefficients, residual max / max|y|)"""
    t = 2 * (x - x[0]) / (x[-1] - x[0]) - 1
    Vd = np.polynomial.legendre.legvander(t, deg)
    co = np.linalg.lstsq(Vd, y, rcond=None)[0]
    res = float(np.max(np.abs(Vd @ co - y)) / max(np.max(np.abs(y)), 1e-300))
    return co, res


def poly_fit(x, y, deg):
    """fit c0 + c1 (x - x0) + ... ; returns the coefficients in powers of (x - x[0]) and the relative residual"""
    co_l, res = legendre_fit(x, y, deg)
    t = np.polynomial.polynomial.Polynomial(np.polynomial.legendre.leg2poly(co_l))
    # t is in the variable tau = 2 (x - x0)/(L) - 1
    L = x[-1] - x[0]
    P = t(np.polynomial.polynomial.Polynomial([-1.0, 2.0 / L]))
    return P.coef, res


# ---- data of the checks ------------------------------------------------------------------------------------------------------------------------
G_XI0, G_XI1 = GAUGE["xi"]
G_ETA0, G_ETA1 = GAUGE["eta"]
ETA0, ETAP0 = G_ETA0, G_ETA0 * G_ETA1                     # eta(0), eta'(0)
SUBM = 0.52                                               # the sub-extremal contrast


def kfun(bg):
    """(K, kappa, a_h, c): x - a_h = -K e^{kappa v} U on H+ of the sub-extremal chart"""
    m, kap, a = bg[1], bg[2], bg[3]
    c = 2 * m
    return 2 * a * c * math.exp(-2 * kap * (a + 2 * m * math.asinh(a))), kap, a, c


def richardson(f_h, f_h2):
    return (4.0 * f_h2 - f_h) / 3.0


def cauchy(vals):
    return [abs(vals[k] - vals[k + 1]) / max(abs(vals[k + 1] - vals[k + 2]), 1e-300) for k in range(len(vals) - 2)]


def N0():
    import sympy as sp
    B0s, Bps, Bqs, syms = linear_matrices(sp, with_ned=True)
    fB = sp.lambdify(syms, [B0s, Bps, Bqs], "numpy")
    worst = {"fd": 0.0, "eq": 0.0, "B": 0.0}
    hv, hU = 2e-3, 2.5e-4                                  # the stencil's truncation error scales as (h / 0.05)^4; the first development run used 2e-3 in U (error 1.4e-6, falling x16 per halving)
    st = [-2, -1, 1, 2]
    cw = {-2: 1 / 12, -1: -2 / 3, 1: 2 / 3, 2: -1 / 12}
    for m in (0.5, SUBM):
        bg = make_bg(m)
        for (v, U) in [(2.0, -0.04), (5.0, 0.03), (9.0, -0.05), (7.5, 0.0), (0.5, 0.05), (11.0, -0.02)]:
            def fld(vv, UU):
                x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, vv, UU)
                return r, -math.log(E), SQ2 * math.atan(x), x

            def d1(idx, axis):
                return sum(cw[k] * (fld(v + k * hv, U)[idx] if axis == 0 else fld(v, U + k * hU)[idx]) for k in st) / (hv if axis == 0 else hU)

            def mixed(idx):
                return sum(cw[a_] * cw[b_] * fld(v + a_ * hv, U + b_ * hU)[idx] for a_ in st for b_ in st) / (hv * hU)
            x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, v, U)
            fd = [d1(0, 0) - rv, d1(0, 1) - rU, d1(1, 0) - Fv, d1(1, 1) - FU, d1(2, 0) - pv, d1(2, 1) - pU, d1(3, 0) - _xv(bg, x), d1(3, 1) + E]
            worst["fd"] = max(worst["fd"], max(abs(z) / max(1.0, abs(Fv), abs(FU), abs(rU)) for z in fd))
            rhs_r = -(rv * rU + E / 2) / r + (V0 + L0) * r * E / 2
            rhs_F = -2 * (rv * rU + E / 2) / r ** 2 - pv * pU - (r * L1 / 2) * E
            rhs_p = -(rv * pU + rU * pv) / r + E * V1 / 2
            FvU = sum(cw[k] * jets(bg, v, U + k * hU)[7] for k in st) / hU
            worst["eq"] = max(worst["eq"], abs(mixed(0) - rhs_r) / max(1.0, abs(rhs_r)), abs(FvU - rhs_F) / max(1.0, abs(rhs_F)), abs(mixed(2) - rhs_p) / max(1.0, abs(rhs_p)))
            B0n, Bpn, Bqn = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
            coef(bg, PAR0, v, U, B0n, Bpn, Bqn)
            ref = fB(r, rv, rU, pv, pU, E, V0, V1, V2, L0, L1, L2)
            worst["B"] = max(worst["B"], max(np.max(np.abs(np.array(ref[i], dtype=float) - M)) / max(1.0, np.max(np.abs(M))) for i, M in enumerate((B0n, Bpn, Bqn))))
    ok = worst["fd"] < 1e-8 and worst["eq"] < 1e-6 and worst["B"] < 1e-12
    check("N0", "the code's background jets against central differences of r(v,U), F, phi, x and the three nonlinear equations (m = 0.5, 0.52, six points each); the "
          "coefficient matrices against the sympy matrices of D4", ok, f"jets {worst['fd']:.1e} (bar 1e-8), equations {worst['eq']:.1e} (bar 1e-6), matrices {worst['B']:.1e} (bar 1e-12)")


def _xv(bg, x):
    return (1.0 - 2.0 * bg[1] / math.sqrt(1 + x * x)) / 2.0


# ---- N1: the planted case P1 ----------------------------------------------------------------------------------------------------------------
LEV_P = (4, 5, 6)


def N1():
    runs = {}
    rows = []
    for k in LEV_P:
        runs[k] = Run(0.5, k, gauge=True)
        r = runs[k]
        mx = np.abs(r.ex).max(axis=(1, 2))
        rows.append((k, np.abs(r.Ua - r.ex).max(axis=(1, 2)) / mx, np.abs(r.horizon(0)).max() / mx[0]))
        print(f"      P1 level {k}: raw max error / max |exact| (dr, dF, dphi) = {rows[-1][1][0]:.3e} {rows[-1][1][1]:.3e} {rows[-1][1][2]:.3e}; "
              f"max |dr_H| / max |dr| = {rows[-1][2]:.3e}; march {r.wall:.2f} s", flush=True)
    ratios = [rows[i][1] / rows[i + 1][1] for i in range(len(rows) - 1)]
    rich = []
    for k in LEV_P[:-1]:
        c, f = runs[k], runs[k + 1]
        Rk = richardson(c.Ua, subsample(f.Ua, k + 1, k))
        mx = np.abs(c.ex).max(axis=(1, 2))
        rich.append(np.abs(Rk - c.ex).max(axis=(1, 2)) / mx)
        print(f"      P1 Richardson ({k},{k+1}): error / max |exact| (dr, dF, dphi) = {rich[-1][0]:.3e} {rich[-1][1]:.3e} {rich[-1][2]:.3e}", flush=True)
    hr = []
    for k in LEV_P[:-1]:
        hk = runs[k].horizon(0)
        hf = runs[k + 1].horizon(0)[::2]
        hr.append(np.abs(richardson(hk, hf)).max() / np.abs(runs[k].ex[0]).max())
    ok_rich = all(np.max(x) <= 1e-8 for x in rich)
    ok_ratio = all(3.8 <= q <= 4.2 for rr in ratios for q in rr)
    ok_h = all(h <= 1e-8 for h in hr)
    check("N1", "P1: exact pure gauge (xi(v), eta(U)) of the extremal member through the solver, two Richardson pairs; delta r on H+ is zero", ok_rich and ok_ratio and ok_h,
          f"Richardson errors {[f'{np.max(x):.2e}' for x in rich]} (bar 1e-8); raw ratios {[[round(float(q), 2) for q in rr] for rr in ratios]} (bar [3.8, 4.2]); "
          f"max |dr_H| Richardson / max |dr| {[f'{h:.1e}' for h in hr]} (bar 1e-8)")
    return runs


def N6(runs):
    """P1's transverse derivatives and horizon values against the closed forms of D8; the invariant d_U Y vanishes."""
    k0, k1 = LEV_P[-2], LEV_P[-1]
    c, f = runs[k0], runs[k1]
    v = c.v
    exact = {
        "dphi_H": -4 * SQ2 * ETA0 * np.ones_like(v),
        "dF_H": 2 * v * ETA0 - G_XI0 * G_XI1 - ETAP0,
        "d_U dr": 16 * ETA0 * np.ones_like(v),
        "d_U dphi": -4 * SQ2 * ETAP0 + 8 * SQ2 * ETA0 * v,
    }
    num = {
        "dphi_H": richardson(c.horizon(2), f.horizon(2)[::2]),
        "dF_H": richardson(c.horizon(1), f.horizon(1)[::2]),
        "d_U dr": richardson(c.trans(0), f.trans(0)[::2]),
        "d_U dphi": richardson(c.trans(2), f.trans(2)[::2]),
    }
    errs = {k: float(np.max(np.abs(num[k] - exact[k])) / np.max(np.abs(exact[k]))) for k in exact}
    dUY = num["d_U dr"] + 2 * SQ2 * num["dphi_H"]
    inv = float(np.max(np.abs(dUY)) / (16 * ETA0))
    ok = all(e <= 1e-6 for e in errs.values()) and inv <= 1e-6
    check("N6", "P1 on H+: dphi_H = -4 sqrt2 eta(0), dF_H, d_U dr = 16 eta(0), d_U dphi = -4 sqrt2 eta'(0) + 8 sqrt2 eta(0) v (closed forms of D8) and the invariant "
          "d_U Y_H = d_U dr + 2 sqrt2 dphi_H = 0, Richardson of levels (%d, %d)" % (k0, k1), ok,
          "relative errors " + ", ".join(f"{k}: {e:.1e}" for k, e in errs.items()) + f"; invariant {inv:.1e} (bars 1e-6)")


# ---- N2, N4: the horizon law of the classes -------------------------------------------------------------------------------------------------
LEV_L = (4, 5, 6)
CL_C2 = ("L", "G", "A0", "A1R", "A1L")


def law_table(m, name, levels=LEV_L, spec=None, runs_out=None):
    """per level: c1, c2 (degree-1 fit in v - v0), the degree-0..3 residuals, the quadratic coefficient c3 (v - v0)^2 relative to max |dr_H|"""
    out = []
    for k in levels:
        r = Run(m, k, spec if spec is not None else CLASSES[name])
        y = r.horizon(0)
        res = [poly_fit(r.v, y, d)[1] for d in range(4)]
        co1, _ = poly_fit(r.v, y, 1)
        co2, _ = poly_fit(r.v, y, 2)
        mx = float(np.max(np.abs(y)))
        out.append(dict(k=k, c1=co1[0], c2=co1[1], res=res, c3=co2[2], c3rel=abs(co2[2]) * (r.v1 - r.v0) ** 2 / max(mx, 1e-300), mx=mx, yh=y.copy(), wall=r.wall,
                        dUr=r.trans(0).copy(), dUph=r.trans(2).copy(), ph=r.horizon(2).copy(), v=r.v.copy(), rmax=float(np.abs(r.Ua[0]).max())))
        if runs_out is not None:
            runs_out[k] = r
    return out


def form_of(vs, ys, tol_ratio=(3.5, 4.5), maxdeg=4):
    """The lowest polynomial degree d whose fit residual (relative to max |y|, per level) falls by a factor in tol_ratio between consecutive levels, or whose residual is
    at the roundoff floor (< 1e-13) at every level. ys: list of arrays on the same grid, finest last. Returns (d, residual table)."""
    tab = []
    for d in range(maxdeg + 1):
        tab.append([poly_fit(vv, y, d)[1] for vv, y in zip(vs, ys)])
        rs = tab[-1]
        rat = [rs[i] / max(rs[i + 1], 1e-300) for i in range(len(rs) - 1)]
        if all(r_ < 1e-13 for r_ in rs) or all(tol_ratio[0] <= q <= tol_ratio[1] for q in rat):
            return d, tab
    return None, tab


def N2():
    store = {}
    msgs = []
    ok_all = True
    n_lin = 0
    for name in CL_C2:
        T = law_table(0.5, name)
        store[name] = T
        r1 = [T[i]["res"][1] / T[i + 1]["res"][1] for i in range(len(T) - 1)]
        r3 = [T[i]["c3rel"] / max(T[i + 1]["c3rel"], 1e-300) for i in range(len(T) - 1)]
        r0 = T[-1]["res"][0] / max(T[-1]["res"][1], 1e-300)
        c2R = richardson(T[-2]["c2"], T[-1]["c2"])
        c1R = richardson(T[-2]["c1"], T[-1]["c1"])
        mxR = float(np.max(np.abs(richardson(T[-2]["yh"], T[-1]["yh"][::2]))))
        span = T[-1]["v"][-1] - T[-1]["v"][0]
        linear = abs(c2R) * span > 1e-6 * mxR and r0 > 10
        form = "linear" if linear else "constant"
        n_lin += linear
        law_ok = all(3.5 <= q <= 4.5 for q in r1) and all(q >= 3.0 for q in r3)
        ok_all &= law_ok
        msgs.append(f"{name}: form {form}; c1 = {c1R:.6e}, c2 = {c2R:.6e}; linear-fit residual ratios {[round(q, 2) for q in r1]}, quadratic-coefficient ratios {[round(float(q), 2) for q in r3]}, "
                    f"constant-fit / linear-fit residual {r0:.1e}")
    for mm in msgs:
        print("      N2 " + mm, flush=True)
    ok_all = ok_all and n_lin >= 1
    if MUT == "fit_deg0":
        ok_all = all(T[-1]["res"][0] < 1e-6 for T in store.values())          # the constant-only law: fails for every class with c2 != 0
    check("N2", "horizon law at m = 1/2: delta r_H is a polynomial of degree <= 1 in v for classes L, G, A0, A1R, A1L (degree-1 residual falls x4 per halving, quadratic coefficient "
          "falls) and at least one class has c2 != 0, levels %s" % (LEV_L,), ok_all, f"{n_lin} of 5 classes linear")
    return store


def N4():
    T = law_table(0.5, "R")
    rel = [t["mx"] / t["rmax"] for t in T]
    ratios = [rel[i] / rel[i + 1] for i in range(len(rel) - 1)]
    ok = all(3.5 <= q <= 4.5 for q in ratios) and rel[-1] <= 1e-6
    check("N4", "C1: class R (pulse on U = U0 at v = 6, nothing on v = 0): max |dr_H| / max |dr| falls x4 per halving and is <= 1e-6 at the finest level", ok,
          f"{[f'{x:.2e}' for x in rel]}, ratios {[round(q, 2) for q in ratios]}")
    return T


# ---- N3: the sub-extremal contrast -----------------------------------------------------------------------------------------------------------
def exp_fit(v, y, kap):
    M = np.vstack([np.ones_like(v), np.exp(kap * v)]).T
    co = np.linalg.lstsq(M, y, rcond=None)[0]
    return co, float(np.max(np.abs(M @ co - y)) / max(np.max(np.abs(y)), 1e-300))


def N3():
    bg = make_bg(SUBM)
    K, kap, a, c = kfun(bg)
    kfit = kap * 1.1 if MUT == "k_kappa" else kap
    gh = a * c / SQ2                                       # g at x_h: x_h R_h / sqrt2
    runs = {k: Run(SUBM, k, gauge=True) for k in LEV_P}
    c2_known = -ETA0 * (a / c) * K
    c2s, c1s = [], []
    for k in LEV_P:
        co, res = exp_fit(runs[k].v, runs[k].horizon(0), kfit)
        c1s.append(co[0])
        c2s.append(co[1])
    c2R = [richardson(c2s[i], c2s[i + 1]) for i in range(2)]
    c1R = [richardson(c1s[i], c1s[i + 1]) for i in range(2)]
    errs = [abs(x - c2_known) / abs(c2_known) for x in c2R]
    rich_all = []
    for k in LEV_P[:-1]:
        Rk = richardson(runs[k].Ua, subsample(runs[k + 1].Ua, k + 1, k))
        rich_all.append(float((np.abs(Rk - runs[k].ex).max(axis=(1, 2)) / np.abs(runs[k].ex).max(axis=(1, 2))).max()))
    Yr = [float(np.max(np.abs(richardson(runs[k].horizon(0) - gh * runs[k].horizon(2), (runs[k + 1].horizon(0) - gh * runs[k + 1].horizon(2))[::2]))) / np.abs(runs[k].ex[0]).max())
          for k in LEV_P[:-1]]
    ok_p2 = all(e <= 1e-8 for e in errs) and all(abs(x) <= 1e-8 * abs(c2_known) for x in c1R) and all(e <= 1e-8 for e in rich_all) and all(y <= 1e-8 for y in Yr)
    print(f"      P2 (m = {SUBM}, kappa = {kap:.6f}, K = {K:.6f}): c2 known {c2_known:.10e}; fit raw {['%.10e' % x for x in c2s]}; Richardson {['%.10e' % x for x in c2R]}; "
          f"c1 Richardson {['%.2e' % x for x in c1R]}; whole-rectangle Richardson errors {[f'{e:.2e}' for e in rich_all]}; Y_H Richardson {[f'{y:.2e}' for y in Yr]}", flush=True)
    check("N3a", "P2: exact pure gauge at m = %g through the same solver, Kruskal-type chart: the fit c1 + c2 e^{kappa v} returns c1 = 0 and the closed-form c2 = -eta(0) R'(x_h) K, "
          "Y_H = dr_H - g_h dphi_H = 0, whole rectangle to 1e-8 (Richardson pairs)" % SUBM, ok_p2, f"c2 relative errors {[f'{e:.1e}' for e in errs]} (bar 1e-8)")
    T = law_table(SUBM, "L", levels=LEV_L)
    ex_res, lin_res = [], []
    for t in T:
        co, res = exp_fit(t["v"], t["yh"], kfit)
        ex_res.append(res)
        lin_res.append(t["res"][1])
    rr = [ex_res[i] / ex_res[i + 1] for i in range(len(ex_res) - 1)]
    lr = [lin_res[i] / lin_res[i + 1] for i in range(len(lin_res) - 1)]
    ok = all(3.5 <= q <= 4.5 for q in rr) and lin_res[-1] > 10 * ex_res[-1] and all(q < 1.5 for q in lr)
    check("N3b", "P3: class L at m = %g: the law c1 + c2 e^{kappa v} (residual falls x4 per halving) and not linear in v (residual does not fall, > 10x the exponential's)" % SUBM, ok,
          f"exponential residuals {[f'{x:.1e}' for x in ex_res]} ratios {[round(q, 2) for q in rr]}; linear residuals {[f'{x:.1e}' for x in lin_res]} ratios {[round(q, 2) for q in lr]}")
    return T


# ---- N5: the independent transport of c1, c2 along the ray v = v0 --------------------------------------------------------------------------
def transport(m, spec, v0=RECT[0], U0=RECT[2], par=None):
    """c1 = dr(v0, 0), c2 = dr_v(v0, 0) from the ray data on v = v0 and the ODE d_U (U_v) = B0 U + Bp U_v + Bq U_U integrated from U0 to 0 (scipy DOP853);
    shares with the 2D solver the jets, the matrices B and the ray ODE; shares no grid, no march, no fit."""
    from scipy.integrate import solve_ivp
    bg = make_bg(m)
    par = PAR0 if par is None else par
    Rr = spec.get("R", (0.0, 3.0, 0.5))
    Ll = spec.get("L", (0.0, 3.0, 0.5))
    a0 = spec.get("a0", 0.0)
    a1L = spec.get("a1L", 0.0)
    a1R = spec.get("a1R", 0.0)
    B0, Bp, Bq = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    amp, s0, w = Ll
    xx0 = (U0 - s0) / w
    g0 = amp * math.exp(-xx0 * xx0)
    sgn = -1.0 if MUT == "tr_sign" else 1.0

    def rhs(U, y):
        a, ap, q0, q1, q2 = y
        x, r, rv, rU, pv, pU, E, Fv, FU, V0, V1, V2, L0, L1, L2 = jets(bg, v0, U)
        xx = (U - s0) / w
        ep = amp * (-2.0 * xx / w) * math.exp(-xx * xx)
        dph = amp * math.exp(-xx * xx) - g0
        coef(bg, par, v0, U, B0, Bp, Bq)
        Ub = np.array([a, 0.0, dph])
        Uq = np.array([ap, 0.0, ep])
        q = np.array([q0, q1, q2])
        dq = B0 @ Ub + Bp @ q + sgn * (Bq @ Uq)
        return [ap, par[3] * r * pU * ep - FU * ap + 0.5 * pU * pU * a, dq[0], dq[1], dq[2]]
    xr = (v0 - Rr[1]) / Rr[2]
    q2_0 = Rr[0] * (-2.0 * xr / Rr[2]) * math.exp(-xr * xr)
    sol = solve_ivp(rhs, (U0, 0.0), [a0, a1L, a1R, 0.0, q2_0], method="DOP853", rtol=1e-13, atol=1e-18)
    return sol.y[0, -1], sol.y[2, -1]


def N5(store=None):
    ok = True
    for name in ("L", "G", "A0", "A1R", "A1L"):
        spec = CLASSES[name]
        c1t, c2t = transport(0.5, spec)
        T = store[name] if store else law_table(0.5, name)
        c1f, c2f = richardson(T[-2]["c1"], T[-1]["c1"]), richardson(T[-2]["c2"], T[-1]["c2"])
        span = T[-1]["v"][-1] - T[-1]["v"][0]
        sc = max(abs(c1t), span * abs(c2t), 1e-300)            # the size of dr_H on the interval: errors are relative to it
        e2 = span * abs(c2f - c2t) / sc
        e1 = abs(c1f - c1t) / sc
        raw2 = span * abs(T[-1]["c2"] - c2t) / sc
        print(f"      N5 {name}: c2 transport {c2t:.9e}, fit {c2f:.9e} (rel {e2:.1e}, raw level {T[-1]['k']} {raw2:.1e}); c1 transport {c1t:.9e}, fit {c1f:.9e} (rel {e1:.1e})", flush=True)
        ok &= (e2 <= 1e-6 and e1 <= 1e-6)
    check("N5", "C3: c1 = dr(0, 0) and c2 = dr_v(0, 0) from the transport ODE along the ray v = 0 (no 2D solver) against the 2D fit, Richardson of levels 5, 6 "
          "(five classes); shares the jets, matrices and ray ODE, not the grid or the march", ok)


# ---- N7: the transverse-derivative identity on H+ -----------------------------------------------------------------------------------------
def N7(store=None):
    from scipy.integrate import cumulative_simpson
    ok = True
    for name in ("L", "G", "A0", "A1R", "A1L", "R"):
        T = (store or {}).get(name) or law_table(0.5, name)
        e1s, e2s = [], []
        for t in T:
            v, y, dU = t["v"], t["yh"], t["dUr"]
            id1 = dU - dU[0] + 2 * cumulative_simpson(y, x=v, initial=0)
            e1s.append(float(np.max(np.abs(id1)) / max(np.max(np.abs(dU)), t["rmax"] / (RECT[3] - RECT[2]))))     # scale: max |d_U dr_H|, or max |dr| / Delta U when that is truncation noise
            ph, dUp = t["ph"], t["dUph"]
            id2 = dUp - dUp[0] + 2 * cumulative_simpson(ph, x=v, initial=0) - 4 * SQ2 * (y - y[0])
            e2s.append(float(np.max(np.abs(id2)) / max(np.max(np.abs(dUp)), np.max(np.abs(ph)), t["rmax"] / (RECT[3] - RECT[2]))))
        r1 = [e1s[i] / max(e1s[i + 1], 1e-300) for i in range(len(e1s) - 1)]
        r2 = [e2s[i] / max(e2s[i + 1], 1e-300) for i in range(len(e2s) - 1)]
        print(f"      N7 {name}: dr identity {[f'{e:.2e}' for e in e1s]} ratios {[round(q, 2) for q in r1]}; dphi identity {[f'{e:.2e}' for e in e2s]} ratios {[round(q, 2) for q in r2]}", flush=True)
        ok &= e1s[-1] <= 1e-5 and e2s[-1] <= 1e-5 and all(3.5 <= q <= 4.5 for q in r1 + r2)
    check("N7", "transverse derivatives on H+: d_v d_U dr = -2 dr_H and d_v d_U dphi = -2 dphi_H + 4 sqrt2 d_v dr_H (D9) hold in the evolved solutions, six classes, levels %s" % (LEV_L,), ok,
          "both identities' errors fall x4 per halving and are <= 1e-5 at the finest level")


def coeff_str(c):
    return "[" + ", ".join(f"{x:.5e}" for x in c) + "]"


def table_command():
    """the numbers of record for the note: per class, the forms and Richardson coefficients of dr_H, d_U dr_H, dphi_H, d_U Y_H at m = 1/2; the sub-extremal contrast"""
    print("== horizon law at m = 1/2 (a = 2M), levels", LEV_L, ", rectangle v in [0, 12], U in [-0.06, 0.06]; coefficients in powers of v, Richardson of the two finest levels")
    for name in ("L", "R", "G", "A0", "A1R", "A1L"):
        T = law_table(0.5, name)
        ys = {k: [t[k] for t in T] for k in ("yh", "dUr", "dUph", "ph")}
        span = T[-1]["v"]
        v = T[-1]["v"]
        row = {}
        for key in ("yh", "dUr", "ph"):
            ysl = [t[key] for t in T]
            d, tab = form_of([t["v"] for t in T], ysl)
            fine = ysl[-1]
            coarse = ysl[-2][::2] if False else None
            cR = None
            if d is not None:
                c_f = poly_fit(v, ysl[-1], d)[0]
                c_c = poly_fit(T[-2]["v"], ysl[-2], d)[0]
                cR = richardson(c_c, c_f)
            row[key] = (d, cR)
        dUY = [t["dUr"] + 2 * SQ2 * t["ph"] for t in T]
        dY, _ = form_of([t["v"] for t in T], dUY)
        cY = richardson(poly_fit(T[-2]["v"], dUY[-2], dY)[0], poly_fit(v, dUY[-1], dY)[0]) if dY is not None else None
        print(f"class {name}:")
        for key, lab in (("yh", "dr_H(v)"), ("dUr", "d_U dr_H(v)"), ("ph", "dphi_H(v)")):
            d, cR = row[key]
            print(f"    {lab:14s} degree {d}  coefficients {coeff_str(cR) if cR is not None else 'n/a'}")
        print(f"    {'d_U Y_H(v)':14s} degree {dY}  coefficients {coeff_str(cY) if cY is not None else 'n/a'}")
    print("== sampled values on H+ at m = 1/2 (Richardson of levels 5, 6): v, dr_H, d_U dr_H, dphi_H, d_U dphi_H, d_U Y_H = d_U dr_H + 2 sqrt2 dphi_H")
    for name in ("L", "R", "A1R"):
        T = law_table(0.5, name)
        i5, i6 = T[-2], T[-1]
        print(f"class {name}:")
        for vv in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0):
            j5 = int(round(vv / (i5["v"][1] - i5["v"][0])))
            j6 = int(round(vv / (i6["v"][1] - i6["v"][0])))
            vals = [richardson(i5[key][j5], i6[key][j6]) for key in ("yh", "dUr", "ph", "dUph")]
            print(f"    v = {vv:5.1f}  " + "  ".join(f"{x: .6e}" for x in vals) + f"  {vals[1] + 2 * SQ2 * vals[2]: .6e}")
    bg = make_bg(SUBM)
    K, kap, a, c = kfun(bg)
    print(f"== sub-extremal contrast m = {SUBM}: kappa = {kap:.6f}, x_h = {a:.6f}, K = {K:.6f}")
    for name in ("L", "A1R"):
        T = law_table(SUBM, name)
        fits = [exp_fit(t["v"], t["yh"], kap) for t in T]
        c1s = [f[0][0] for f in fits]
        c2s = [f[0][1] for f in fits]
        print(f"class {name}: c1 + c2 e^(kappa v): c1 = {richardson(c1s[-2], c1s[-1]):.6e}, c2 = {richardson(c2s[-2], c2s[-1]):.6e}; exponential-fit residuals "
              f"{[f'{f[1]:.1e}' for f in fits]}; linear-fit residuals {[f'{t['res'][1]:.1e}' for t in T]}")
    return 0


# mutation -> checks it must fire (the design's declarations; D8, D9, D6b and N7 were added after, see the note's amendments)
DECLARED = {
    "d_lam": ["D1"], "d_V": ["D1"], "d_chartw": ["D2"], "d_shift": ["D3"], "d_cross": ["D4"], "d_ned": ["D4", "D6", "D9", "D6b"], "d_gsign": ["D5", "D8"],
    "d_master": ["D6", "D6b"], "d_K": ["D7"],
    "k_E": ["N0", "N1", "N3", "N6", "N7"], "k_ned": ["N1", "N7"], "k_cross": ["N1"], "k_dF": ["N1"], "k_con": ["N2", "N4"], "fit_deg0": ["N2"], "k_kappa": ["N3"], "tr_sign": ["N5"],
}


def mutations_command(d):
    """fired sets of the stored logs d/mut_<name>.log against DECLARED; exit codes from d/exit_codes.txt ('mut_<name> <code>')"""
    import re
    codes = {}
    p = os.path.join(d, "exit_codes.txt")
    if os.path.exists(p):
        for line in open(p):
            parts = line.split()
            if len(parts) == 2:
                codes[parts[0]] = parts[1]
    bad = 0
    print(f"{'mutation':10s} {'declared to fire':28s} {'observed fired':40s} {'exit':>4s}  declared <= observed")
    for name, decl in DECLARED.items():
        f = os.path.join(d, f"mut_{name}.log")
        if not os.path.exists(f):
            print(f"{name:10s} {', '.join(decl):28s} (no log)")
            bad += 1
            continue
        txt = open(f).read()
        mt = re.findall(r"mutation %s: fired \[(.*?)\]" % name, txt)
        obs = sorted(set(re.findall(r"'([A-Za-z0-9]+)'", mt[-1]))) if mt else []
        ok = all(any(o.startswith(c) for o in obs) for c in decl) and codes.get("mut_" + name, "1") != "0"
        extra = [o for o in obs if not any(o.startswith(c) for c in decl)]
        print(f"{name:10s} {', '.join(decl):28s} {', '.join(obs):40s} {codes.get('mut_' + name, '?'):>4s}  {'yes' if ok else 'NO'}" + (f"; also fired: {', '.join(extra)}" if extra else ""))
        bad += 0 if ok else 1
    print(f"{len(DECLARED) - bad} of {len(DECLARED)} mutations fire what was declared")
    return 1 if bad else 0


RECT_LONG = (0.0, 60.0, -0.015, 0.015)                  # 1 + vU >= 0.1


def long_command():
    """exploratory: the late-v behaviour of the horizon values and of the transverse derivatives at m = 1/2, v up to 60 (levels 3, 4, 5, Richardson of 4, 5)"""
    from scipy.integrate import cumulative_simpson
    print("== long run at m = 1/2: rectangle v in [0, 60], U in [-0.015, 0.015]; levels 3, 4, 5; values are Richardson of levels 4, 5 at the nodes shown")
    for name in ("R", "L", "A1R"):
        runs = {}
        for k in (3, 4, 5):
            runs[k] = Run(0.5, k, CLASSES[name], rect=RECT_LONG)
        r4, r5 = runs[3 + 1], runs[3 + 2]
        j = lambda r, vv: int(round(vv / (r.v[1] - r.v[0])))
        print(f"class {name}:  v, dr_H, d_U dr_H, dphi_H, d_U dphi_H, d_U Y_H")
        for vv in (0.0, 6.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0):
            vals = []
            for q, tr in ((0, False), (0, True), (2, False), (2, True)):
                f4 = (r4.trans(q) if tr else r4.horizon(q))[j(r4, vv)]
                f5 = (r5.trans(q) if tr else r5.horizon(q))[j(r5, vv)]
                vals.append(richardson(f4, f5))
            print(f"    v = {vv:5.1f}  " + "  ".join(f"{x: .6e}" for x in vals) + f"  {vals[1] + 2 * SQ2 * vals[2]: .6e}")
        idn = []
        for r in (runs[4], runs[5]):
            y, dU = r.horizon(0), r.trans(0)
            ph, dUp = r.horizon(2), r.trans(2)
            id1 = dU - dU[0] + 2 * cumulative_simpson(y, x=r.v, initial=0)
            id2 = dUp - dUp[0] + 2 * cumulative_simpson(ph, x=r.v, initial=0) - 4 * SQ2 * (y - y[0])
            sc = max(np.max(np.abs(dU)), np.max(np.abs(dUp)), np.max(np.abs(ph)), r.Ua[0].max() / (RECT_LONG[3] - RECT_LONG[2]))
            idn.append((float(np.max(np.abs(id1)) / sc), float(np.max(np.abs(id2)) / sc)))
        print(f"    identities of D9 at levels 4, 5 (relative to the largest of the three): {[f'{a:.1e}, {b:.1e}' for a, b in idn]}")
    return 0


def time_command():
    t0 = time.time()
    r = Run(0.5, 6, CLASSES["L"])
    print(f"level 6 (Nv = {r.Nv}, Nu = {r.Nu}, {r.Nv * r.Nu / 1e6:.1f}e6 cells), class L at m = 1/2: ray data and march {time.time() - t0:.1f} s (march alone {r.wall:.1f} s)")
    return 0


def check_command():
    t0 = time.time()
    if want("N0"):
        N0()
    runs = None
    if want("N1") or want("N6"):
        runs = N1() if want("N1") else None
        if want("N6"):
            if runs is None:
                runs = {k: Run(0.5, k, gauge=True) for k in LEV_P}
            N6(runs)
    store = None
    if want("N2") or want("N5") or want("N7"):
        store = N2()
    if want("N3"):
        N3()
    if want("N4"):
        N4()
    if want("N5"):
        N5(store)
    if want("N7"):
        N7(store)
    print(f"elapsed {time.time() - t0:.0f} s", flush=True)
    return finish()


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
    if cmd == "derive":
        sys.exit(derive_command())
    elif cmd == "check":
        sys.exit(check_command())
    elif cmd == "table":
        sys.exit(table_command())
    elif cmd == "time":
        sys.exit(time_command())
    elif cmd == "long":
        sys.exit(long_command())
    elif cmd == "mutations":
        sys.exit(mutations_command(sys.argv[sys.argv.index("mutations") + 1]))
    else:
        sys.exit("usage: extremal_horizon.py derive|check|time|table [--only=..] [--mutate=NAME]")
