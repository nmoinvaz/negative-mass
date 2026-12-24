#!/usr/bin/env python3
"""Is #303's Phi the spherically reduced Iyer-Wald charge delta Q_xi - xi.Theta(delta g)? And the quotes of #312's literature entries.

    first_law_lit.py quotes [--src=DIR] [--mutate=quote_alter]    each quoted passage of the entries is a substring of the stored source text; exit 1 on a miss
    first_law_lit.py derive [--only=S0,..] [--mutate=NAME]        symbolic checks S0-S6 (sympy); exit 1 when one fails
    first_law_lit.py planted [--only=P1,P2] [--mutate=NAME]       P1 (Schwarzschild, mpmath), P2 (the exact mass mode of #259 through #303's chart code, read-only)
    first_law_lit.py mutations DIR                                fired sets of the stored logs DIR/mut_<name>.log against the declared ones
    first_law_lit.py dump                                         the quote table (id, source, path, text)

Theory: S = (1/16 pi) int sqrt(-g) [R - eps (grad phi)^2 - 2 V(phi)], eps = -1, G = 1; ds^2 = -2 e^{-F} dV dU + r^2 dOmega^2 (the chart of #248, #303).
Iyer-Wald (PRD 50, 846): Theta^d = (1/16pi) g^{de} g^{fh} (D_f dg_{eh} - D_e dg_{fh}) [their (thgr)] + the scalar part -(eps/8pi) D^d phi dphi (derived in S1),
Theta_{abc} = eps_{dabc} Theta^d, Q_{ab} = -(1/16pi) eps_{abcd} D^c xi^d [(Qegrav)], W = dQ[xi] - xi.Theta; xi = kappa (V d_V - U d_U), d xi = 0.
Orientation: (t, r, theta, phi) is positive in IW; with V = e^{k(t+r*)}, U = -e^{-k(t-r*)}, dV^dU = 2 k^2 V U dt^dr*, so eps_{V U theta phi} = -sqrt(-g) (SIG).
The sphere integral of W is 4 pi f, f = W_{theta phi}/sin(theta).
"""
import os
import sys
import time

import sympy as sp

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
SRC = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--src=")), os.path.expanduser("~/out312/raw/I312-negative-mass-sprite2"))

MUT_D = {
    "m_eps": ["S0", "S1"],
    "m_pot": ["S0"],
    "m_thphi": ["S1", "S3", "S4", "S5", "P2"],
    "m_thgr": ["S1", "S3", "S4", "S5", "P1", "P2"],
    "m_noxth": ["S3", "S4", "S5", "P1", "P2"],
    "m_q2": ["S2", "S3", "S4", "S5", "P1", "P2"],
    "m_or": ["S4", "P1", "P2"],
    "m_dxi": ["P1"],
    "m_alpha": ["S4"],
    "m_gam": ["S4"],
    "m_noN": ["S4"],
    "m_S6": ["S6"],
    "m_D1": ["D1"],
    "q5_plant": ["Q5"],
    "quote_alter": ["Q1"],
}
if MUT is not None and MUT not in MUT_D:
    sys.exit(f"unknown mutation {MUT}; known: {', '.join(MUT_D)}")

EPS = int(next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--eps=')), '-1'))
SIG = 1 if MUT == "m_or" else -1
RESULTS = []


def want(cid):
    return ONLY is None or cid in ONLY


def check(cid, text, ok, detail=""):
    RESULTS.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# 4D geometry on the ansatz
# ----------------------------------------------------------------------------------------------------------------------
V, U, TH, PH, S = sp.symbols("V U theta phi s")
X4 = (V, U, TH, PH)
r, F, p, dr, dF, dp = (sp.Function(n)(V, U) for n in ("r", "F", "p", "dr", "dF", "dp"))


class Vp(sp.Function):
    """the potential V(phi); fdiff gives V', V'' as undefined functions of the same argument."""
    def fdiff(self, argindex=1):
        return Vp1(self.args[0])


Vp1 = sp.Function("Vp1")


class Geom:
    """metric matrix g (4x4 in X4), inverse, Christoffels, Ricci scalar, Einstein tensor."""

    def __init__(self, g, X=X4):
        self.X, self.g = X, g
        self.gi = g.inv().applyfunc(sp.simplify)
        n = 4
        gi = self.gi
        self.Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2)
                      for c in range(n)] for b in range(n)] for a in range(n)]
        self.sqrtg = None

    def ricci(self):
        n, G, X = 4, self.Gam, self.X
        Ric = sp.zeros(n, n)
        for b in range(n):
            for c in range(b, n):
                e = 0
                for a in range(n):
                    e += sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c])
                    for d in range(n):
                        e += G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a]
                Ric[b, c] = Ric[c, b] = sp.simplify(e)
        return Ric

    def cov_h(self, h):
        """D_f h_{eh} as a 3-index list [f][e][h]."""
        n, G, X = 4, self.Gam, self.X
        return [[[sp.diff(h[e, hh], X[f]) - sum(G[k][f][e] * h[k, hh] + G[k][f][hh] * h[e, k] for k in range(n)) for hh in range(n)] for e in range(n)] for f in range(n)]


def sph(rr, FF, extra=None):
    """metric of the ansatz with r -> rr, F -> FF (expressions), plus an optional 4x4 matrix `extra` added (components outside the ansatz)."""
    g = sp.zeros(4, 4)
    g[0, 1] = g[1, 0] = -sp.exp(-FF)
    g[2, 2] = rr ** 2
    g[3, 3] = rr ** 2 * sp.sin(TH) ** 2
    if extra is not None:
        g = g + extra
    return g


def sqrt_minus_g(rr, FF):
    return sp.exp(-FF) * rr ** 2 * sp.sin(TH)


def field_equations(rr, FF, pp):
    """Einstein and scalar equations E_ab = G_ab - T_ab, E_phi, with T_ab = eps (d_a p d_b p - g_ab (dp)^2/2) - g_ab V; evaluated on the ansatz."""
    geo = Geom(sph(rr, FF))
    Ric = geo.ricci()
    g, gi = geo.g, geo.gi
    Rs = sp.simplify(sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4)))
    dpv = [sp.diff(pp, V), sp.diff(pp, U), 0, 0]
    dp2 = sum(gi[a, b] * dpv[a] * dpv[b] for a in range(4) for b in range(4))
    eps_t = -EPS if MUT == "m_eps" else EPS
    pot = 1 if MUT == "m_pot" else 2
    Vv = Vp(pp)
    E = {}
    for (a, b, name) in ((0, 0, "VV"), (0, 1, "VU"), (1, 1, "UU"), (2, 2, "thth")):
        G_ab = Ric[a, b] - g[a, b] * Rs / 2
        T_ab = eps_t * (dpv[a] * dpv[b] - g[a, b] * dp2 / 2) - g[a, b] * Vv * pot / 2
        E[name] = sp.simplify(G_ab - T_ab)
    box = sum(gi[a, b] * (sp.diff(pp, X4[a], X4[b]) - sum(geo.Gam[k][a][b] * sp.diff(pp, X4[k]) for k in range(4))) for a in range(4) for b in range(4))
    E["phi"] = sp.simplify(eps_t * box - sp.diff(Vv, pp) * (pot / 2))
    return E, geo, Rs


def project_rules():
    """the project's three evolution equations and the constraints (linear_derive.py header), solved for the second derivatives; V0 = V(p), V1 = V'(p)."""
    Ef = sp.exp(-F)
    V0, V1 = Vp(p), Vp1(p)
    rVU = -(sp.diff(r, V) * sp.diff(r, U) + Ef / 2) / r + V0 * r * Ef / 2
    FVU = -2 * (sp.diff(r, V) * sp.diff(r, U) + Ef / 2) / r ** 2 + EPS * sp.diff(p, V) * sp.diff(p, U)
    pVU = -(sp.diff(r, V) * sp.diff(p, U) + sp.diff(r, U) * sp.diff(p, V)) / r - sp.Rational(EPS, 2) * Ef * V1
    rVV = -sp.diff(F, V) * sp.diff(r, V) - sp.Rational(EPS, 2) * r * sp.diff(p, V) ** 2
    rUU = -sp.diff(F, U) * sp.diff(r, U) - sp.Rational(EPS, 2) * r * sp.diff(p, U) ** 2
    return {"rVU": rVU, "FVU": FVU, "pVU": pVU, "rVV": rVV, "rUU": rUU}


def check_S0():
    """the 4D equations of the action on the ansatz give the project's equations."""
    E, geo, Rs = field_equations(r, F, p)
    rules = project_rules()
    sol = sp.solve([E["VU"], E["thth"], E["phi"]], [sp.diff(r, V, U), sp.diff(F, V, U), sp.diff(p, V, U)], dict=True)
    ok = len(sol) == 1
    resid = []
    if ok:
        sol = sol[0]
        for key, d in (("rVU", sp.diff(r, V, U)), ("FVU", sp.diff(F, V, U)), ("pVU", sp.diff(p, V, U))):
            resid.append(sp.simplify(sol[d] - rules[key]))
    for key, comp, fld in (("rVV", "VV", V), ("rUU", "UU", U)):
        d2 = sp.diff(r, fld, fld)
        s2 = sp.solve(E[comp], d2)
        resid.append(sp.simplify(s2[0] - rules[key]) if s2 else sp.Symbol("nosol"))
    nz = [x for x in resid if x != 0]
    check("S0", "the 4D equations of the action on the ansatz equal the project's three evolution equations and both constraints", ok and not nz,
          f"{len(resid) - len(nz)} of {len(resid)} residuals 0")
    return ok and not nz


# ----------------------------------------------------------------------------------------------------------------------
# Theta, Q, W
# ----------------------------------------------------------------------------------------------------------------------
def theta_up(geo, h, dphi_, pp):
    """Theta^d (d = 0..3): gravity part (IW thgr) with h = delta g_ab, scalar part -(eps/8pi) D^d p dphi."""
    gi = geo.gi
    Dh = geo.cov_h(h)
    out = []
    for d in range(4):
        grav = sum(gi[d, e] * gi[f, hh] * (Dh[f][e][hh] - Dh[e][f][hh]) for e in range(4) for f in range(4) for hh in range(4)) / (16 * sp.pi)
        sgn = -1 if MUT == "m_thphi" else 1
        if MUT == "m_thgr":
            grav = sum(gi[d, e] * gi[f, hh] * Dh[f][e][hh] for e in range(4) for f in range(4) for hh in range(4)) / (16 * sp.pi)
        mat = sgn * (-sp.Rational(EPS, 8) / sp.pi) * sum(gi[d, a] * sp.diff(pp, X4[a]) for a in range(2)) * dphi_
        out.append(sp.simplify(grav + mat))
    return out


def Q_thph(geo, rr, FF, xi):
    """Q_{theta phi}/sin(theta) = -(1/16pi) eps_{theta phi c d} D^c xi^d, eps_{V U theta phi} = SIG sqrt(-g); xi = (xi^V, xi^U) functions."""
    gi, G = geo.gi, geo.Gam
    Dxi = [[sp.diff(xi[d], X4[a]) + sum(G[d][a][b] * xi[b] for b in range(2)) for d in range(2)] for a in range(2)]      # D_a xi^d
    up = [[sum(gi[c, a] * Dxi[a][d] for a in range(2)) for d in range(2)] for c in range(2)]                              # D^c xi^d
    sg = sqrt_minus_g(rr, FF) / sp.sin(TH)
    q = -(1 / (16 * sp.pi)) * SIG * sg * (up[0][1] - up[1][0])
    return sp.simplify(q * (2 if MUT == "m_q2" else 1))


def check_S1():
    """off-shell: delta(sqrt(-g) L) - d_a(sqrt(-g) Theta^a) has no derivative of dr, dF, dp left."""
    t0 = time.time()
    sg = sqrt_minus_g
    rr, FF, pp = r + S * dr, F + S * dF, p + S * dp
    geo = Geom(sph(rr, FF))
    Ric = geo.ricci()
    gi = geo.gi
    Rs = sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4))
    dpv = [sp.diff(pp, V), sp.diff(pp, U)]
    kin = sum(gi[a, b] * dpv[a] * dpv[b] for a in range(2) for b in range(2))
    Lag = sg(rr, FF) * (Rs - EPS * kin - 2 * Vp(pp)) / (16 * sp.pi) / sp.sin(TH)
    dL = sp.diff(Lag, S).subs(S, 0)
    geo0 = Geom(sph(r, F))
    h = sp.zeros(4, 4)
    h[0, 1] = h[1, 0] = sp.exp(-F) * dF
    h[2, 2] = 2 * r * dr
    h[3, 3] = 2 * r * dr * sp.sin(TH) ** 2
    Th = theta_up(geo0, h, dp, p)
    sg0 = sg(r, F) / sp.sin(TH)
    div = sp.diff(sg0 * Th[0], V) + sp.diff(sg0 * Th[1], U)
    D = sp.expand(sp.simplify(dL - div))
    derivs = [a for a in D.atoms(sp.Derivative) if a.expr in (dr, dF, dp)]
    bad = [a for a in derivs if sp.simplify(sp.diff(D, a)) != 0]
    E, _, _ = field_equations(r, F, p)
    sgn0 = sg(r, F) / sp.sin(TH)
    want_c = {dp: sgn0 * E["phi"] / (8 * sp.pi), dF: -sgn0 * sp.exp(F) * E["VU"] / (8 * sp.pi), dr: -sgn0 * E["thth"] / (4 * sp.pi * r ** 3)}
    badc = [str(k) for k, w in want_c.items() if sp.simplify(sp.diff(D, k).doit() - w) != 0]
    ok = not bad and not badc
    check("S1", "delta(sqrt(-g) L) - d_a(sqrt(-g) Theta^a) = E_r dr + E_F dF + E_phi dphi with the equations of S0 and no derivative of dr, dF, dp",
          ok, f"{len(derivs)} derivative jets examined, {len(bad)} nonzero; coefficients off: {','.join(badc) or 'none'}; {time.time() - t0:.0f} s")
    return ok


def check_S2():
    """on shell, for arbitrary xi^V(V,U), xi^U(V,U): J = Theta(L_xi) - xi.L equals dQ."""
    t0 = time.time()
    xV, xU = sp.Function("xV")(V, U), sp.Function("xU")(V, U)
    xi = (xV, xU)
    geo = Geom(sph(r, F))
    Ric = geo.ricci()
    gi, g = geo.gi, geo.g
    Rs = sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4))
    dpv = [sp.diff(p, V), sp.diff(p, U)]
    kin = sum(gi[a, b] * dpv[a] * dpv[b] for a in range(2) for b in range(2))
    Lag = (Rs - EPS * kin - 2 * Vp(p)) / (16 * sp.pi)
    xv4 = [xV, xU, 0, 0]
    h = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            h[a, b] = sum(xv4[c] * sp.diff(g[a, b], X4[c]) + g[c, b] * sp.diff(xv4[c], X4[a]) + g[a, c] * sp.diff(xv4[c], X4[b]) for c in range(2))
    dphi_ = xV * sp.diff(p, V) + xU * sp.diff(p, U)
    Th = theta_up(geo, h, dphi_, p)
    sg0 = sqrt_minus_g(r, F) / sp.sin(TH)
    # (J)_{V th ph} = -SIG sg (Theta^U - xi^U L), (J)_{U th ph} = SIG sg (Theta^V - xi^V L); (dQ)_{V th ph} = d_V q
    JV = -SIG * sg0 * (Th[1] - xU * Lag)
    JU = SIG * sg0 * (Th[0] - xV * Lag)
    qq = Q_thph(geo, r, F, xi)
    eqs = [sp.diff(qq, V) - JV, sp.diff(qq, U) - JU]
    rules = project_rules()
    sub = {sp.diff(r, V, U): rules["rVU"], sp.diff(F, V, U): rules["FVU"], sp.diff(p, V, U): rules["pVU"], sp.diff(r, V, V): rules["rVV"], sp.diff(r, U, U): rules["rUU"]}
    out = []
    for e in eqs:
        e = e.doit()
        e2 = sp.simplify(sp.expand(e.subs(sub)))
        out.append(e2)
    ok = all(x == 0 for x in out)
    check("S2", "J = Theta(phi, L_xi phi) - xi.L equals dQ on shell for arbitrary xi^V, xi^U", ok, f"{sum(x == 0 for x in out)} of 2 components 0; {time.time() - t0:.0f} s")
    return ok


# ----------------------------------------------------------------------------------------------------------------------
# W = dQ - xi.Theta on the member, the reduction modulo the equations, Phi of #303
# ----------------------------------------------------------------------------------------------------------------------
KAP = sp.Symbol("kappa", positive=True)
PI = -V * U


def pert_h():
    h = sp.zeros(4, 4)
    h[0, 1] = h[1, 0] = sp.exp(-F) * dF
    h[2, 2] = 2 * r * dr
    h[3, 3] = 2 * r * dr * sp.sin(TH) ** 2
    return h


def W_reduced(h=None, dphi_=None, killing=True):
    """f = (dQ[xi] - xi.Theta)_{theta phi}/sin(theta) for the perturbation (h, dphi_) (default: the ansatz perturbation dr, dF, dp), xi = kappa (V, -U)."""
    xi = (KAP * V, -KAP * U)
    geo0 = Geom(sph(r, F))
    sg0 = sqrt_minus_g(r, F) / sp.sin(TH)
    if h is None:
        h, dphi_ = pert_h(), dp
        gs = Geom(sph(r + S * dr, F + S * dF))
        dQ = sp.diff(Q_thph(gs, r + S * dr, F + S * dF, xi), S).subs(S, 0)
    else:
        raise NotImplementedError
    Th = theta_up(geo0, h, dphi_, p)
    xth = SIG * sg0 * (xi[1] * Th[0] - xi[0] * Th[1])
    if MUT == "m_noxth":
        xth = 0
    return sp.simplify(dQ - xth)


def phi303(dr_, dF_, dp_):
    """Phi of #303 (c1_off_s.py docstring) in the jets of the perturbation dr_, dF_, dp_."""
    al = r * (V * sp.diff(F, V) - (0 if MUT == "m_alpha" else 1))
    ga = (-1 if MUT == "m_gam" else 1) * EPS * r ** 2 * V * sp.diff(p, V)
    ze = r * V * sp.diff(r, V)
    if MUT == "m_noN":
        dr_term = r * (V - U) / 2 * (sp.diff(dr_, V) - sp.diff(dr_, U))
    else:
        dr_term = r * (V * sp.diff(dr_, V) + U * sp.diff(dr_, U))
    return al * dr_ + dr_term + ga * dp_ + ze * dF_


# jets of the member: fields are functions of Pi = -V U
R1, R2, F1, F2, P1, P2, V0s, V1s = sp.symbols("R1 R2 F1 F2 P1 P2 V0s V1s")


def bg_rep():
    rep = {}
    for fld, a1, a2 in ((r, R1, R2), (F, F1, F2), (p, P1, P2)):
        rep[sp.diff(fld, V, V)] = U ** 2 * a2
        rep[sp.diff(fld, U, U)] = V ** 2 * a2
        rep[sp.diff(fld, V, U)] = -a1 - PI * a2
        rep[sp.diff(fld, V)] = -U * a1
        rep[sp.diff(fld, U)] = -V * a1
    return rep


def lin_rules():
    """linearized second derivatives of dr, dF, dp from the nonlinear rules (project_rules) at r + s dr, F + s dF, p + s dp."""
    rr, FF, pp = r + S * dr, F + S * dF, p + S * dp
    Ef = sp.exp(-FF)
    V0, V1 = Vp(pp), Vp1(pp)
    rV, rU, pV, pU = (sp.diff(rr, V), sp.diff(rr, U), sp.diff(pp, V), sp.diff(pp, U))
    rules = {
        "rVU": -(rV * rU + Ef / 2) / rr + V0 * rr * Ef / 2,
        "FVU": -2 * (rV * rU + Ef / 2) / rr ** 2 + EPS * pV * pU,
        "pVU": -(rV * pU + rU * pV) / rr - sp.Rational(EPS, 2) * Ef * V1,
        "rVV": -sp.diff(FF, V) * rV - sp.Rational(EPS, 2) * rr * pV ** 2,
        "rUU": -sp.diff(FF, U) * rU - sp.Rational(EPS, 2) * rr * pU ** 2,
    }
    return {k: sp.diff(v, S).doit().subs(S, 0) for k, v in rules.items()}


def reduce_mod_eqs(expr):
    """expr in the functions r, F, p, dr, dF, dp: replace the second derivatives of dr, dF, dp by the linearized equations, then the background by its Pi-jets with the
    evolution equations (R2, F2, P2) and the constraint (F1) of the member; returns a rational function of V, U, r, R1, P1, F, dr-jets."""
    lr = lin_rules()
    rep = {sp.diff(dr, V, U): lr["rVU"], sp.diff(dF, V, U): lr["FVU"], sp.diff(dp, V, U): lr["pVU"],
           sp.diff(dr, V, V): lr["rVV"], sp.diff(dr, U, U): lr["rUU"]}
    e = expr.doit().xreplace(rep)
    e = e.xreplace(bg_rep())
    e = e.replace(lambda x: isinstance(x, sp.Function) and x.func == Vp1, lambda x: V1s).replace(lambda x: isinstance(x, sp.Function) and x.func == Vp, lambda x: V0s)
    Ef = sp.exp(-F)
    r2s = sp.solve(sp.Eq(-R1 - PI * R2, -(U * V * R1 ** 2 + Ef / 2) / r + V0s * r * Ef / 2), R2)[0]
    F2s = sp.solve(sp.Eq(-F1 - PI * F2, -2 * (U * V * R1 ** 2 + Ef / 2) / r ** 2 + EPS * U * V * P1 ** 2), F2)[0]
    P2s = sp.solve(sp.Eq(-P1 - PI * P2, -(-2 * PI * R1 * P1) / r - sp.Rational(EPS, 2) * Ef * V1s), P2)[0]
    e = e.subs({R2: r2s, F2: F2s, P2: P2s})
    F1s = sp.solve(sp.Eq(r2s, -F1 * R1 - sp.Rational(EPS, 2) * r * P1 ** 2), F1)[0]
    e = e.subs(F1, F1s)
    return sp.simplify(e)


def check_S3(cache={}):
    t0 = time.time()
    f = W_reduced()
    cache["f"] = f
    res = []
    for fld in (V, U):
        e = reduce_mod_eqs(sp.diff(f, fld))
        res.append(e)
    ok = all(x == 0 for x in res)
    check("S3", "f_V = f_U = 0 on every solution of the linearized equations about the member", ok, f"{sum(x == 0 for x in res)} of 2 reduce to 0; {time.time() - t0:.0f} s")
    if not ok:
        for x in res:
            print("   residual:", sp.count_ops(x), "ops;", str(x)[:300], flush=True)
    return ok


def check_S4(cache={}):
    t0 = time.time()
    f = cache.get("f")
    if f is None:
        f = W_reduced()
    g1 = reduce_mod_eqs(f)
    g2 = reduce_mod_eqs(phi303(dr, dF, dp))
    lam = sp.simplify(g1 / g2) if g2 != 0 else None
    resid = sp.simplify(g1 + KAP / (4 * sp.pi) * g2)
    ok = resid == 0
    check("S4", "f = -(kappa/4 pi) Phi as a polynomial in the first jets of (dr, dF, dp), modulo the background relations", ok,
          f"multiplier f/Phi = {lam}; residual {'0' if resid == 0 else str(resid)[:200]}; {time.time() - t0:.0f} s")
    return ok


def check_S5():
    t0 = time.time()
    eV, eU = sp.Function("etaV")(V), sp.Function("etaU")(U)
    drg = eV * sp.diff(r, V) + eU * sp.diff(r, U)
    dFg = eV * sp.diff(F, V) + eU * sp.diff(F, U) - sp.diff(eV, V) - sp.diff(eU, U)
    dpg = eV * sp.diff(p, V) + eU * sp.diff(p, U)
    # L_eta g computed from the definition, compared with the ansatz perturbation
    g = sph(r, F)
    eta4 = [eV, eU, 0, 0]
    h = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            h[a, b] = sum(eta4[c] * sp.diff(g[a, b], X4[c]) + g[c, b] * sp.diff(eta4[c], X4[a]) + g[a, c] * sp.diff(eta4[c], X4[b]) for c in range(2))
    hd = (h - pert_h().subs({dr: drg, dF: dFg}).doit()).applyfunc(sp.simplify)
    h_ok = hd == sp.zeros(4, 4)
    f = W_reduced()
    fg = f.subs({dr: drg, dF: dFg, dp: dpg}).doit()
    phg = phi303(drg, dFg, dpg)
    a1, a2 = reduce_mod_eqs(fg), reduce_mod_eqs(phg)
    ok = h_ok and a1 == 0 and a2 == 0
    check("S5", "pure gauge L_eta(member), eta^V(V), eta^U(U): L_eta g is the ansatz perturbation; f = 0 and Phi = 0", ok,
          f"L_eta g matches: {h_ok}; f -> {'0' if a1 == 0 else str(a1)[:120]}; Phi -> {'0' if a2 == 0 else str(a2)[:120]}; {time.time() - t0:.0f} s")
    return ok


def check_S4_off_shell():
    """the identity holds with only the Killing relations (no field equation used)."""
    f = W_reduced()
    ph = phi303(dr, dF, dp)
    e = (f + KAP / (4 * sp.pi) * ph).doit().xreplace(bg_rep())
    e = sp.simplify(e)
    ok = e == 0
    check("S4a", "f = -(kappa/4 pi) Phi using only V r_V = U r_U, V F_V = U F_U, V p_V = U p_U (no field equation)", ok, "residual " + ("0" if ok else str(e)[:160]))
    return ok


def check_S6():
    """static chart: Q at the horizon and at infinity, J = dQ with J = -xi.L, and the integrated relation kappa r_S^2 + rho_h = 3 M."""
    t0 = time.time()
    rho, t = sp.symbols("rho t")
    A, Rf, ph = (sp.Function(n)(rho) for n in ("A", "R", "ph"))
    X = (t, rho, TH, PH)
    g = sp.diag(-A, 1 / A, Rf ** 2, Rf ** 2 * sp.sin(TH) ** 2)
    geo = Geom(g, X)
    Ric = geo.ricci()
    gi = geo.gi
    Rs = sp.simplify(sum(gi[a, b] * Ric[a, b] for a in range(4) for b in range(4)))
    dph = [0, sp.diff(ph, rho), 0, 0]
    dp2 = sum(gi[a, b] * dph[a] * dph[b] for a in range(4) for b in range(4))
    Vs = sp.Symbol("Vpot")
    eps_t = EPS
    T = lambda a, b: eps_t * (dph[a] * dph[b] - g[a, b] * dp2 / 2) - g[a, b] * Vs
    Eq = {k: sp.simplify(Ric[a, b] - g[a, b] * Rs / 2 - T(a, b)) for k, (a, b) in {"tt": (0, 0), "rr": (1, 1), "thth": (2, 2)}.items()}
    sol = sp.solve([Eq["tt"], Eq["rr"], Eq["thth"]], [Vs, sp.diff(ph, rho) ** 2, sp.diff(A, rho, 2)], dict=True)
    ok_a = len(sol) == 1
    VR2 = None
    if ok_a:
        sol = sol[0]
        VR2 = sp.simplify(sol[Vs] * Rf ** 2)
        target = 1 - sp.diff(A * sp.diff(Rf ** 2, rho), rho) / 2
        ok_a = sp.simplify(VR2 - target) == 0
    check("S6a", "static equations: V R^2 = 1 - (A (R^2)')'/2 from G_tt, G_rho rho, G_theta theta (computed from the metric)", ok_a, f"{time.time() - t0:.0f} s")
    # Q at xi = d_t, orientation (t, rho, theta, phi) positive
    Gm = geo.Gam
    xi = [1, 0, 0, 0]
    Dxi = [[sp.diff(xi[d], X[a]) + sum(Gm[d][a][b] * xi[b] for b in range(4)) for d in range(4)] for a in range(4)]
    up = [[sum(gi[c, a] * Dxi[a][d] for a in range(4)) for d in range(4)] for c in range(4)]
    sg = Rf ** 2
    q = sp.simplify(-(1 / (16 * sp.pi)) * sg * (up[0][1] - up[1][0]) * (2 if MUT == "m_q2" else 1))
    ok_q = sp.simplify(q - Rf ** 2 * sp.diff(A, rho) / (16 * sp.pi)) == 0
    # on shell L = (R - eps (dp)^2 - 2V)/16 pi; J_{rho th ph}/sin = -xi^t eps_{t rho th ph} L = -R^2 L; dQ = q'
    Lag = (Rs - eps_t * dp2 - 2 * Vs) / (16 * sp.pi)
    res = sp.simplify((sp.diff(q, rho) + sg * Lag).subs({sp.diff(A, rho, 2): sol[sp.diff(A, rho, 2)], sp.diff(ph, rho) ** 2: sol[sp.diff(ph, rho) ** 2]}).subs(Vs, sol[Vs]))
    ok_j = ok_a and res == 0
    check("S6b", "Q_{theta phi}[d_t] = R^2 A'/16 pi, and dQ = J = -xi.L on shell (xi = d_t)", ok_q and ok_j, f"Q form {ok_q}; residual of dQ - J: {'0' if res == 0 else str(res)[:100]}")
    # integrated relation. Q(rho_h) with A(rho_h) = 0, A'(rho_h) = 2 kappa; Q(inf) with A -> 1 - 2M/rho, (R^2)' -> 2 rho
    kap, rh, M, Rh = sp.symbols("kappa rho_h M R_h", positive=True)
    q_h = Rh ** 2 * 2 * kap / (16 * sp.pi)
    q_inf = M / (8 * sp.pi)
    # on shell L = V/8 pi: q' = -R^2 V/8 pi, so q_inf - q_h = -(1/8 pi) int V R^2 d rho ; int V R^2 = [rho - A (R^2)'/2] = (2M) - rho_h
    int_VR2 = (2 * M) - rh
    sgn = 1 if MUT == "m_S6" else -1
    rel = sp.simplify((q_inf - q_h) - sgn * int_VR2 / (8 * sp.pi))
    rel_solved = sp.solve(rel, M)
    want_M = (kap * Rh ** 2 + rh) / 3
    ok_r = len(rel_solved) == 1 and sp.simplify(rel_solved[0] - want_M) == 0
    check("S6c", "M/8pi - kappa R_h^2/8pi = -(2M - rho_h)/8pi gives kappa r_S^2 + rho_h = 3 M", ok_r, f"solved M = {rel_solved[0] if rel_solved else None}")
    return ok_a and ok_q and ok_j and ok_r


def check_S6n():
    """numbers: the three members of #301 from the closed form of A(rho) (#212): 3M = kappa r_S^2 + rho_h, M from the tail of A, and int V R^2 = 2M - rho_h
    with V R^2 = 1 - (A (R^2)')'/2 = 1 - A - rho A' written out."""
    import mpmath as mp
    mp.mp.dps = 50
    out = []
    for c in (mp.mpf(-1), mp.mpf("-1.5"), mp.mpf("-0.3")):
        K = -2 * c / mp.pi
        A = lambda x: 1 + c * (1 + x ** 2) + K * (x + (1 + x ** 2) * mp.atan(x))
        Ap = lambda x: 2 * c * x + K * (2 + 2 * x * mp.atan(x))
        rh = mp.findroot(A, 0.3 if c != -1 else 0.0)
        kap = Ap(rh) / 2
        M = K / 3
        big = mp.mpf(10) ** 8
        Minf = big * (1 - A(big)) / 2
        integ = mp.quad(lambda x: 1 - A(x) - x * Ap(x), [rh, 1, 10, 100, 1e4, 1e6, big])
        out.append((c, rh, kap * (1 + rh ** 2) + rh - 3 * M, Minf - M, integ - (2 * M - rh)))
    ok = all(abs(x[2]) < 1e-30 and abs(x[3]) < 1e-14 and abs(x[4]) < 1e-12 for x in out)
    check("S6n", "c = -1, -1.5, -0.3 from the closed A(rho): kappa r_S^2 + rho_h - 3M; M from the tail of A; int V R^2 - (2M - rho_h) (upper limit 1e8)", ok,
          "; ".join(f"c={float(x[0]):g}: {float(x[2]):.1e}, {float(x[3]):.1e}, {float(x[4]):.1e}" for x in out))
    return ok


# ----------------------------------------------------------------------------------------------------------------------
# planted cases
# ----------------------------------------------------------------------------------------------------------------------
JETS = sp.symbols("r_ r_V r_U F_ F_V F_U p_ p_V p_U dr_ dr_V dr_U dF_ dF_V dF_U dp_ dp_V dp_U")


def jet_map():
    objs = [r, sp.diff(r, V), sp.diff(r, U), F, sp.diff(F, V), sp.diff(F, U), p, sp.diff(p, V), sp.diff(p, U),
            dr, sp.diff(dr, V), sp.diff(dr, U), dF, sp.diff(dF, V), sp.diff(dF, U), dp, sp.diff(dp, V), sp.diff(dp, U)]
    return dict(zip(objs, JETS))


def f_function():
    """lambdified f (the Iyer-Wald expression, not Phi) in the first jets, and Q of the background (for the dxi control)."""
    f = W_reduced().doit()
    rep = jet_map()
    # derivatives first (longest first), then functions
    ders = {o: s_ for o, s_ in rep.items() if isinstance(o, sp.Derivative)}
    fun = {o: s_ for o, s_ in rep.items() if not isinstance(o, sp.Derivative)}
    fe = f.xreplace(ders).xreplace(fun)
    assert not fe.atoms(sp.Function) - {sp.sin, sp.cos}, fe.atoms(sp.Function)
    xi = (KAP * V, -KAP * U)
    Qb = Q_thph(Geom(sph(r, F)), r, F, xi).doit().xreplace(ders).xreplace(fun)
    args = (V, U, KAP) + tuple(JETS)
    import mpmath as mp
    return sp.lambdify(args, fe, "mpmath"), sp.lambdify(args, Qb, "mpmath"), sp.lambdify(args, phi303(dr, dF, dp).doit().xreplace(ders).xreplace(fun), "mpmath")


def schw_jets(Vn, Un, M):
    """Schwarzschild in the Kruskal chart (V = T + X, U = T - X): r(Pi), e^{-F} = (16 M^3/r) e^{-r/2M}, Pi = -V U = (r/2M - 1) e^{r/2M}; the variation dM at fixed (V, U):
    dr = r/M, dF = -2/M (derived by hand: implicit differentiation of Pi at fixed Pi), phi = 0."""
    import mpmath as mp
    Pi = -Vn * Un
    x = mp.lambertw(Pi / mp.e)
    rr = 2 * M * (1 + x.real)
    rPi = 4 * M ** 2 * mp.exp(-rr / (2 * M)) / rr
    FPi = (1 / (2 * M) + 1 / rr) * rPi
    Fv = rr / (2 * M) + mp.log(rr / (16 * M ** 3))
    rV, rU = -Un * rPi, -Vn * rPi
    FV, FU = -Un * FPi, -Vn * FPi
    drr = rr / M
    return dict(r_=rr, r_V=rV, r_U=rU, F_=Fv, F_V=FV, F_U=FU, p_=0, p_V=0, p_U=0, dr_=drr, dr_V=rV / M, dr_U=rU / M, dF_=-2 / M, dF_V=0, dF_U=0, dp_=0, dp_V=0, dp_U=0)


def check_P1():
    import mpmath as mp
    mp.mp.dps = 50
    ff, qq, pp = f_function()
    M = mp.mpf(1)
    kap = 1 / (4 * M)
    pts = [(0.7, -0.3), (1.0, -1.0), (2.0, -0.4), (0.3, -2.5), (5.0, -0.05), (0.9, 0.5), (0.4, 0.6), (-0.6, 0.8), (-2.0, 0.9), (-1.0, 3.0), (0.2, -0.1), (1e-3, -1e-3), (3.0, 0.1), (0.8, 1.1)]
    worst = (0, 0)
    sanity = 0
    for Vn, Un in pts:
        Vn, Un = mp.mpf(Vn), mp.mpf(Un)
        if Vn * Un > 1 - mp.mpf("1e-9"):
            continue
        j = schw_jets(Vn, Un, M)
        # the planted background must solve the vacuum equation r_VU = -(r_V r_U + e^{-F}/2)/r
        rfun = lambda a, b: 2 * M * (1 + mp.lambertw(-a * b / mp.e).real)
        rVU = mp.diff(rfun, (Vn, Un), (1, 1))
        sanity = max(sanity, abs(rVU + (j["r_V"] * j["r_U"] + mp.exp(-j["F_"]) / 2) / j["r_"]))
        vals = [j[str(x)] for x in JETS]
        f4 = 4 * mp.pi * ff(Vn, Un, kap, *vals)
        if MUT == "m_dxi":
            dkap_over_kap = -1 / M * mp.mpf(1)      # kappa' = 1/(4 (M + dM)): d kappa / kappa = -dM / M for dM = 1
            f4 = f4 + dkap_over_kap * 4 * mp.pi * qq(Vn, Un, kap, *vals)
        ph = pp(Vn, Un, kap, *vals)
        worst = (max(worst[0], abs(f4 - 1)), max(worst[1], abs(f4 + kap * ph)))
    ok = worst[0] < 1e-35 and worst[1] < 1e-35 and sanity < 1e-20
    check("P1", "Schwarzschild mass variation, Kruskal chart at fixed (V, U), xi = (1/4M)(V d_V - U d_U): 4 pi f = dM and 4 pi f = -kappa Phi", ok,
          f"{len(pts)} points; max |4 pi f - 1| = {float(worst[0]):.1e}, max |4 pi f + kappa Phi| = {float(worst[1]):.1e}; background equation residual {float(sanity):.1e}")
    return ok


def check_P2():
    import mpmath as mp
    import math
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    argv = sys.argv
    sys.argv = sys.argv[:1]
    try:
        import c1_off_s as c3
    finally:
        sys.argv = argv
    ff, qq, pp = f_function()
    kap = 2 / math.pi
    worst, n = 0.0, 0
    for w in (-1.0, 0.25, 1.0, 2.5):
        for s_ in (-30.0, -10.0, -3.0, -1.5, -0.7, 0.3, 0.8, 1.0, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1e3, 1e4):
            Vn, Un = w + s_, w - s_
            if not c3.pi_ok(w, s_) or abs(Vn) < 1e-6 or abs(Un) < 1e-6:
                continue
            r_, rV, rU, pV, pU, FV, FU, E, V0 = c3.kjets(Vn, Un)
            d_r, d_rV, d_rU, d_phi, d_F = c3.mode_jets(Vn, Un)
            vals = dict(r_=r_, r_V=rV, r_U=rU, F_=-math.log(E), F_V=FV, F_U=FU, p_=0.0, p_V=pV, p_U=pU, dr_=d_r, dr_V=d_rV, dr_U=d_rU, dF_=d_F, dF_V=0.0, dF_U=0.0,
                        dp_=d_phi, dp_V=0.0, dp_U=0.0)
            f4 = 4 * math.pi * ff(Vn, Un, kap, *[vals[str(x)] for x in JETS])
            worst = max(worst, float(abs(f4 - 1 / math.pi)))
            n += 1
    ok = n >= 40 and worst < 1e-8
    check("P2", "the exact mass mode of #259 (c = -1) through #303's chart code: 4 pi f = kappa c1 = 1/pi per unit dL", ok, f"{n} points on slices w != 0; max |4 pi f - 1/pi| = {worst:.1e}")
    return ok


# ----------------------------------------------------------------------------------------------------------------------
# D1: the Smarr formula printed for the [BF06] black universe by Ding et al. (arXiv:2407.16916) against its own T, S, M
# ----------------------------------------------------------------------------------------------------------------------
def check_D1():
    """Ding et al. (App. C, no-LV case): f(rho) = 1 - (3M/p)[(1 + rho^2/p^2)(pi/2 - arctan(rho/p)) - rho/p], T = (3M - rho_h)/(2 pi (p^2 + rho_h^2)), S = pi (p^2 + rho_h^2),
    printed Smarr formula M = 2TS + (2M - rho_h). Evaluate at p = 1, 3M = K = -2c/pi for c = -1.5, -0.3 (the members of #301): T against f'(rho_h)/(4 pi), the printed Smarr
    formula and the one of S6 (M = 2TS - (2M - rho_h)) against M."""
    import mpmath as mp
    mp.mp.dps = 40
    rows = []
    ok = True
    for c in (mp.mpf("-1.5"), mp.mpf("-0.3")):
        p_ = mp.mpf(1)
        M = (-2 * c / mp.pi) / 3
        f = lambda x: 1 - (3 * M / p_) * ((1 + x ** 2 / p_ ** 2) * (mp.pi / 2 - mp.atan(x / p_)) - x / p_)
        rh = mp.findroot(f, 0.3)
        T_f = mp.diff(f, rh) / (4 * mp.pi)
        T_p = (3 * M - rh) / (2 * mp.pi * (p_ ** 2 + rh ** 2))
        S_ = mp.pi * (p_ ** 2 + rh ** 2)
        printed = M - (2 * T_p * S_ + (2 * M - rh))
        ours = M - (2 * T_p * S_ - (2 * M - rh)) * (-1 if MUT == "m_D1" else 1)
        rows.append((c, rh, T_f - T_p, printed, ours))
        ok = ok and abs(T_f - T_p) < 1e-30 and abs(ours) < 1e-30 and abs(printed) > 1e-3
    check("D1", "Ding et al.'s T equals f'(rho_h)/4 pi at c = -1.5, -0.3; their printed Smarr formula M = 2TS + (2M - rho_h) fails by the amount shown; M = 2TS - (2M - rho_h) holds", ok,
          "; ".join(f"c={float(x[0]):g}: rho_h={float(x[1]):.6f}, T-f'/4pi={float(x[2]):.1e}, printed misses by {float(x[3]):.4f}, S6 form misses by {float(x[4]):.1e}" for x in rows))
    return ok


# ----------------------------------------------------------------------------------------------------------------------
# quotes
# ----------------------------------------------------------------------------------------------------------------------
SRCFILES = {
    "iw": "papers/iw94/9403028.tex",
    "w93": "papers/w93/9307038.tex",
    "lr": "papers/second_hand/gr-qc_9912119/lrgr2.tex",
    "bo": "papers/second_hand/2308.04994/paper.tex",
    "ding": "papers/second_hand/2407.16916/src/2024_8_20_Bumblebee_Phantom.tex",
    "mn": "papers/second_hand/2505.02368/src/paper.tex",
    "behiel": "queries/q02_signerrors_record.json",
    "gkk": "papers/second_hand/hep-th_9607108/paper.tex",
}
QUOTES = [
    # (id, source, text)
    ("iw_abs", "iw", r"We consider a general, classical theory of gravity with arbitrary matter fields in $n$ dimensions, arising from a diffeomorphism invariant Lagrangian, $\bL$."),
    ("iw_delL", "iw", r"\delta \bL = \bE \delta \phi + d \th"),
    ("iw_thgr", "iw", r"\th_{abc}=\eps_{dabc}\frac{1}{16\pi}g^{de}g^{fh} \left(\del_f\de g_{eh}-\del_e\de g_{fh}\right)."),
    ("iw_Legrav", "iw", r"\bL_{abcd}=\frac{1}{16\pi}\eps_{abcd}R"),
    ("iw_omega", "iw", r"\om (\phi, \de_1 \phi, \de_2 \phi) = \de_2 \th (\phi,\de_1 \phi)-\de_1\th (\phi,\de_2 \phi)"),
    ("iw_J", "iw", r"\bJ = \th (\phi, \cal{L_\k} \phi) - \k \cd \bL"),
    ("iw_Q", "iw", r"\bJ = d \bQ"),
    ("iw_Qegrav", "iw", r"\bQ_{ab}=-\frac{1}{16 \pi} \eps_{abcd} \del^c \xi^d"),
    ("iw_deltaj", "iw", r"\om (\phi, \de \phi, \Liek \phi) = \de \bJ - d(\k \cd \th)"),
    ("iw_fundid", "iw", r"\int_{\partial \Xi} \de \bQ [\k] - \k \cd \th (\phi, \de \phi) = 0"),
    ("iw_fundcond", "iw", r"We emphasize that the only conditions needed for the validity of eq.(\ref{fundid}) are that $\phi$ be a solution to the equations of motion, $\bE = 0$, satisfying $\Liek \phi = 0$, and $\de \phi$ be a solution of the linearized equations (not necessarily satisfying $\Liek \de \phi = 0$)."),
    ("iw_E", "iw", r"{\cal E} \equiv \int_\infty (\bQ [t] - t \cd \bB)"),
    ("iw_Komar", "iw", r"is precisely one-half of the Komar mass"),
    ("iw_ADM", "iw", r"&=& M_{ADM}"),
    ("iw_longrange", "iw", r"Note, however, that additional contributions to $\cal E$ in general relativity can occur when long range matter fields are present"),
    ("iw_k", "iw", r"\k^a = t^a + \Omega_H^{(\mu)} \varphi^a_{(\mu)}"),
    ("iw_tunit", "iw", r"where $t^a$ is the stationary Killing field with unit norm at infinity"),
    ("iw_fl", "iw", r"\de \int_{\Sigma} \bQ [\k] = \de {\cal E} - \Omega_H^{(\mu)} \de {\cal J}_{(\mu)}."),
    ("iw_S", "iw", r"S = 2 \pi \int_{\Sigma} \bX^{cd} \eps_{cd}"),
    ("iw_1law", "iw", r"\frac{\kap}{2 \pi} \de S = \de {\cal E} - \Omega_H^{(\mu)} \de {\cal J}_{(\mu)}"),
    ("iw_kappa", "iw", r"where $\kap$ is the surface gravity of the black hole."),
    ("iw_thm", "iw", r"Let $\phi$ be an asymptotically flat stationary black hole solution with a bifurcate killing horizon, and let $\de \phi$ be a (not necessarily stationary), asymptotically flat solution of the linearized equations about $\phi$."),
    ("iw_dS", "iw", r"\de \int_{\Sigma} \bQ [\k] = \frac{\kap}{2 \pi} \de S"),
    ("iw_X", "iw", r"(X^{cd})_{ab} = - \frac{1}{16 \pi} {\eps_{ab}}^{cd}"),
    ("iw_area", "iw", r"& = & \frac{\mbox{Area}[{\cal C}]}{4}"),
    ("iw_matter", "iw", r"so eq.(\ref{A}) also holds for general relativity with matter present, provided only that the matter does not have an explicit coupling to the curvature in the Lagrangian."),
    ("iw_examples", "iw", r"Our second example is 2-dimensional dilaton gravity"),
    ("iw_lovelock", "iw", r"As our final example, we consider the special case of Lovelock gravity"),
    ("w_kappa", "w93", r"\xi^a \nabla_a \xi^b = \kappa \xi^b"),
    ("w_j", "w93", r"{\bf j} = {\bf \Theta}(\phi, {\cal L}_{\xi} \phi) - \xi \cdot {\bf L}"),
    ("w_Q", "w93", r"{\bf j} = d{\bf Q}"),
    ("w_delj", "w93", r"\delta {\bf j} = {\bf \Omega}(\phi, \delta \phi, {\cal L}_{\xi} \phi) + d (\xi \cdot {\bf \Theta})"),
    ("w_dE", "w93", r"\delta {\cal E} = \int_{\infty} (\delta {\bf Q}[t] - t \cdot {\bf \Theta})"),
    ("w_ADM", "w93", r"""Note that ${\cal E}$ corresponds to the ``ADM mass" of general relativity plus possible additional contributions from any long-range matter fields that may be present"""),
    ("w_fl", "w93", r"\delta \int_{\Sigma} {\bf Q} = \delta {\cal E} - \Omega^{(\mu)}_H \delta {\cal J}_{(\mu)}"),
    ("w_Qt", "w93", r"\delta {\bf Q} = \kappa \delta \tilde{{\bf Q}}"),
    ("w_fl2", "w93", r"\frac{\kappa}{2 \pi} \delta S = \delta {\cal E} - \Omega^{(\mu)}_H \delta {\cal J}_{(\mu)}"),
    ("w_S", "w93", r"S = 2 \pi \int_{\Sigma} \tilde{{\bf Q}}"),
    ("w_unit", "w93", r"normalized so as to have unit surface gravity"),
    ("w_bch", "w93", r"The original derivation of the laws of black hole mechanics in classical general relativity \cite{bch} used many detailed properties of the Einstein field equations"),
    ("w_nonstat", "w93", r"Note that eq.(\ref{fl'}) has been derived only for the case of perturbations to nearby stationary black holes, even though eq.(\ref{fl}) holds in the more general case of non-stationary perturbations."),
    ("w_zeroth", "w93", r"the zeroth law trivially holds for spherically symmetric black holes"),
    ("w_jprime", "w93", r"{\bf j} = - \xi \cdot {\bf L}"),
    ("w_action", "w93", r"{\cal E} - \Omega^{(\mu)}_H {\cal J}_{(\mu)} - \int_{\Sigma} {\bf Q} = - \int_{{\cal C}}\xi \cdot {\bf L} - \int_{\infty} t \cdot {\bf B}"),
    ("lr_bh1", "lr", r"\delta M = \frac{1}{8 \pi} \kappa \delta A + \Omega \delta J."),
    ("lr_stat", "lr", r"In the original derivation of this law \cite{bch}, it was required that the perturbation be stationary."),
    ("lr_first", "lr", r"\delta M = \frac{\kappa}{2 \pi} \delta S_{\rm bh} + \Omega \delta J + ...,"),
    ("lr_long", "lr", r"where the ``...'' denote possible additional contributions from long range matter fields"),
    ("lr_zeroth", "lr", r"The second, due to Bardeen, Carter, and Hawking \cite{bch} states that if Einstein's equation holds with the matter stress-energy tensor satisfying the dominant energy condition, then $\kappa$ must be constant on any Killing horizon."),
    ("behiel_abs", "behiel", r"Equation (33) feeds into the differential mass formula, equation (34), which is the first law of black hole mechanics."),
    ("bo_abs", "bo", r"We study the extended thermodynamics of these systems, deriving a first law and a Smarr formula."),
    ("bo_smarr", "bo", r"2ST -\frac{1}{8\pi G_{N}^{(4)}}"),
    ("bo_smarr2", "bo", r"M = 2ST +2\alpha \Phi_{\alpha}"),
    ("bo_iV", "bo", r"-R^{2}(\rho)V(\phi(\rho))d\rho \wedge \omega_{(2)}"),
    ("bo_Phi", "bo", r"\Phi_{\alpha} = \frac{1}{4G_{N}^{(4)}} \int^{\infty}_{\rho_{h}} R^{2}\frac{\partial V}{\partial \alpha}d\rho"),
    ("bo_dim", "bo", r"The scalar potential must be proportional to one or several dimensionful coupling constants."),
    ("bo_dual", "bo", r"in order to derive the first law of black-hole mechanics using Wald's formalism in theories with dimensionful parameters such as those that must necessarily occur in the scalar potential"),
    ("ding_abs", "ding", r"but for no LV case, i.e., the regular phantom black hole reported in [Phys. Rev. Lett. {\bf96}, 251101], the first law cannot be constructed at all."),
    ("ding_f", "ding", r"f(\rho)=1-\frac{3M}{p}\Big[\big(1+\frac{\rho^2}{p^2}\big)\big(\frac{\pi}{2} -\arctan\frac{\rho}{p}\big)-\frac{\rho}{p}\Big]."),
    ("ding_T", "ding", r"T=\frac{3M-\rho_h}{2\pi (p^2+\rho_h^2)}"),
    ("ding_inf", "ding", r"=\big(M-2M\big)"),
    ("ding_hor", "ding", r"=\big(2TS-\rho_h\big)"),
    ("ding_smarr", "ding", r"M=2TS+\big(2M-\rho_h\big)"),
    ("ding_strange", "ding", r"which is very strange to us. And we find that the first law cannot be constructed."),
    ("gkk_1", "gkk", r"dM = {\kappa dA\over 8\pi} + \Omega dJ + \psi^\Lambda dq_\Lambda + \chi_\Lambda dp^\Lambda"),
    ("gkk_T", "gkk", r"the temperature $T= {\kappa \over 2\pi}$, where $\kappa$ is the surface gravity"),
    ("gkk_3", "gkk", r"\left( {\partial M \over \partial \phi^a}\right)_{A, J, p,q} = - G_{ab}(\phi_{\infty}) \Sigma ^b"),
    ("gkk_BCH", "gkk", r"or by covariant methods, following the older procedure of Bardeen, Carter and Hawking \cite{BCH}"),
    ("gkk_9", "gkk", r"dM - {\kappa dA\over 8\pi} - \Omega dJ =- \Sigma^a G_{ab} d\phi^b"),
    ("gkk_10", "gkk", r"M = {\kappa A\over 4\pi} +2\Omega J + \psi^\Lambda q_\Lambda + \chi_\Lambda p^\Lambda"),
    ("mn_abs", "mn", r"We first demonstrate that the traditional thermodynamic approach fails to yield a consistent Smarr formula for both solutions under consideration."),
]


def _norm(t):
    import re
    return re.sub(r"\s+", " ", t).strip()


def check_quotes():
    texts = {}
    miss, n = [], 0
    qs = list(QUOTES)
    if MUT == "quote_alter":
        i, k, t = qs[0]
        qs[0] = (i, k, t[:20] + ("Z" if t[20] != "Z" else "Y") + t[21:])
    for qid, key, text in qs:
        path = SRCFILES.get(key)
        if path is None:
            continue
        if key not in texts:
            texts[key] = _norm(open(os.path.join(SRC, path), encoding="latin1").read())
        n += 1
        if _norm(text) not in texts[key]:
            miss.append(qid)
    check("Q1", f"every quoted passage is a substring of the stored source text ({n} quotes, {len(texts)} sources)", not miss, "missing: " + ",".join(miss) if miss else "none missing")
    note = _norm(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "literature.md"), encoding="utf-8").read())
    absent = [qid for qid, key, text in QUOTES if SRCFILES.get(key) is not None and _norm(text) not in note]
    if ONLY is None or "Q1n" in ONLY:
        check("Q1n", "every quote of the table appears verbatim in notes/literature.md", not absent, "absent from the note: " + ",".join(absent) if absent else "none absent")
    return not miss and not absent


def check_S7():
    """the scalar's share of the surface term at infinity: -4 pi (xi.Theta_phi)_{theta phi}/sin(theta) for xi = d_t in the static chart, with phi = phi_inf + q/rho."""
    rho, qq, dpi, ph_inf = sp.symbols("rho q dphi_inf phi_inf")
    A, Rf = sp.Function("A")(rho), sp.Function("R")(rho)
    ph = ph_inf + qq / rho
    dph = dpi + sp.Symbol("dq") / rho
    Th_rho = -(sp.Rational(EPS, 8) / sp.pi) * A * sp.diff(ph, rho) * dph
    sg = Rf ** 2
    xth = -sg * Th_rho                       # sum_{d,a} xi^a eps_{d a theta phi} Theta^d with xi = d_t: only d = rho, a = t, eps_{rho t theta phi} = -sqrt(-g)
    surf = sp.limit((-4 * sp.pi * xth).subs({A: 1 - 2 * sp.Symbol("M") / rho, Rf: rho}), rho, sp.oo)
    ok = sp.simplify(surf - sp.Rational(EPS, 2) * qq * dpi) == 0
    check("S7", "surface term of the scalar at infinity: -4 pi (xi.Theta_phi) -> (eps/2) q dphi_inf for phi = phi_inf + q/rho", ok, f"limit = {surf}")
    return ok


def cmd_mutations(d):
    import re
    bad = 0
    for name, declared in MUT_D.items():
        path = os.path.join(d, f"mut_{name}.log")
        if not os.path.exists(path):
            print(f"{name:12s} no log {path}")
            bad += 1
            continue
        fired = sorted(set(re.findall(r"^\[FAIL\] (\w+):", open(path).read(), re.M)))
        same = fired == sorted(declared)
        bad += 0 if same else 1
        print(f"{name:12s} fired {','.join(fired) or '-':32s} declared {','.join(sorted(declared)):32s} {'equal' if same else 'DIFFERS'}")
    print(f"{len(MUT_D) - bad} of {len(MUT_D)} fired sets equal the declared ones")
    return bad == 0


def check_S6d():
    """the potential of a member depends on c: V R^2 = 1 - A - rho A' (S6a) with A = 1 + c R^2 + K (rho + R^2 arctan rho), K = -2c/pi (#212)."""
    c, x = sp.symbols("c rho", real=True)
    Rq = 1 + x ** 2
    A = 1 + c * Rq - 2 * c / sp.pi * (x + Rq * sp.atan(x))
    VR2 = sp.simplify(1 - A - x * sp.diff(A, x))
    v0 = sp.simplify(VR2.subs(x, 0) / Rq.subs(x, 0))
    dv = sp.simplify(sp.diff(VR2.subs(x, 0), c))
    ok = sp.simplify(v0 + c) == 0 and dv != 0
    check("S6d", "V(phi = 0) = -c at the throat of the member c (V R^2 = 1 - A - rho A'), so V depends on c", ok, f"V(0) = {v0}, d(V R^2)/dc at 0 = {dv}")
    return ok


def check_Q5():
    import re
    pat = re.compile(r"ignore|instruction|language model|assistant|\bAI\b" + (r"|\bthe\b" if MUT == "q5_plant" else ""), re.I)
    pat_case = re.compile(r"\bAI\b")
    hits = []
    for key, path in SRCFILES.items():
        if path is None:
            continue
        full = os.path.join(SRC, path)
        for ln, line in enumerate(open(full, encoding="latin1"), 1):
            if pat.search(line) and not (pat.search(line).group(0).lower() == "ai" and not pat_case.search(line)):
                hits.append((key, ln, line.strip()[:110]))
    for h in hits[:20]:
        print(f"   Q5 match {h[0]}:{h[1]}: {h[2]}")
    check("Q5", "no text addressed to an AI agent in the stored sources (a match fails the check until it is read and quoted in the note, not acted on)", not hits,
          f"{len(hits)} matches in {len([1 for p in SRCFILES.values() if p])} files")
    return not hits


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "derive":
        if want("S0"):
            check_S0()
        if want("S1"):
            check_S1()
        if want("S2"):
            check_S2()
        cache = {}
        if want("S3"):
            check_S3(cache)
        if want("S4"):
            check_S4(cache)
        if want("S4"):
            check_S4_off_shell()
        if want("S5"):
            check_S5()
        if want("S6"):
            check_S6()
            check_S6n()
        if want("S6"):
            check_S6d()
        if want("S7"):
            check_S7()
        if want("D1"):
            check_D1()
    if cmd == "mutations":
        sys.exit(0 if cmd_mutations(sys.argv[2]) else 1)
    if cmd == "quotes":
        check_quotes()
        if ONLY is None or "Q5" in ONLY:
            check_Q5()
    if cmd == "dump":
        for qid, key, text in QUOTES:
            print(f"{qid}\t{key}\t{SRCFILES.get(key)}\t{_norm(text)}")
    if cmd == "planted":
        if want("P1"):
            check_P1()
        if want("P2"):
            check_P2()
    nfail = sum(1 for _, ok in RESULTS if not ok)
    if RESULTS:
        print(f"{len(RESULTS) - nfail} of {len(RESULTS)} checks pass" + (f"; mutation {MUT} fires {','.join(c for c, ok in RESULTS if not ok) or 'none'}" if MUT else ""))
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
