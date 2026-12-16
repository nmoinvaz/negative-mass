#!/usr/bin/env python3
"""Mars's stability operator on a spherical Killing horizon, in #248's Kruskal chart, against the lemma's gauge shift (#275).

    python3 mars_operator275.py [--mutate=NAME]        exit 1 when a check fails; NAME in MUTATIONS below

Setting: -2 e^{-F} dV dU + r^2 dOmega_n, r(Pi), F(Pi), Pi = -V U, Killing field xi = kappa (V d_V - U d_U), horizon H+ : U = 0
(horizon_lemma.md, horizon_sector.md). [Mars12] = M. Mars, "Stability of MOTS in totally geodesic null horizons" (arXiv:1205.1724).
(Class. Quantum Grav. 29, 145019 (2012), doi 10.1088/0264-9381/29/14/145019 per the arXiv record; title and author checked
against the arXiv listing and the source.) Its Prop. 2 (source label `stability2`, quoted as Eq. (11) in horizon_literature.md) says, for a section S0 of a totally geodesic
null horizon with null normal l, <l,k> = -2 on S0:

    L psi = delta_{-psi k/2} theta_l = -Lap psi + 2 s_l(grad psi) + psi (2 div s_l - 1/2 kappa_l theta_k + 1/2 <k, tr_h N^l>).

Conventions used as in [Mars12] Sec. 2: chi(X,Y) = -(nabla_X Y)^perp, theta_k = tr_h <chi, k>, s_l(X) = -1/2 <k, nabla_X l>,
nabla_l l = kappa_l l, N^l(X,Y)^g = X^a Y^b (nabla_a nabla_b l^g - R_{mu a b}^g l^mu), Riem(X,Y)Z = nabla_X nabla_Y Z - ..., and
R^a_{bcd} = (Riem(e_c,e_d) e_b)^a.

Checks (each can fail; --mutate=NAME breaks one input, see MUTATIONS; the theta_k sign mutation cannot fire at c = -1, where
theta_k = 0 and both sides vanish):
 K0  the chart: xi is Killing (n = 2, 3); the chart metric is the static form -A dt^2 + d rho^2/A when d rho/d Pi = A/(2 kappa Pi).
 K1  [Mars12]'s ingredients from their definitions, brute force in the chart (n = 2; n = 3 without N): kappa_l = kappa, s_l = 0,
     <k, tr_h N> = 0, theta_k = -2 n e^{F0} r1/(kappa r0), so L psi = -1/2 kappa theta_k psi = n e^{F0} r1 psi / r0 (psi constant on S0).
 K2  the same number as a direct first variation: theta_l of the section U = eta at V = V0 (l_eta any positive multiple of d_V),
     d/d eta at 0, with eta = zeta^U for zeta = -psi k/2. No formula of [Mars12] is used, only theta = -h^{AB} Gamma^mu_{AB} l_mu.
 K3  the lemma, item 2: d_V (L_xi r)|_{U=0} for xi = eta d_U is -eta r1; and the variation of theta_l = n kappa V d_V r / r is
     n kappa V0 (-eta r1) / r0. This is K2's number.
 K4  [Mars12] Cor. 1 (Ein(l,k) = Scal_h + kappa_l theta_k when s = 0, N = 0), against the Einstein tensor of the chart metric at
     n = 2, and the scalar source: with R_mn = eps d_m phi d_n phi + W g_mn (phi_V = 0 on U = 0) Ein(l,k) = n W_h, so
     W_h = (n-1)/r0^2 - 2 kappa R'(rho_h)/r0 (r1 = R' rho'(0), e^{F0} rho'(0) = kappa).
 K5  members (series of the chart from A(rho), R(rho)): c = -1 and Schwarzschild exactly, c = -3/2 to 50 digits. Mars side, direct
     side and lemma side agree, for two normalizations rho'(0) of Pi; the value is n kappa R'/R times psi; W_h is [BF06] (14).
 K6  an independent chart (ingoing Eddington-Finkelstein, -f dv^2 + 2 dv d rho + R^2 dOmega): the same number n kappa R'/R.
"""
import itertools
import sys

import mpmath as mp
import sympy as sp

MUTATIONS = {
    "theta_k_sign": "theta_k -> -theta_k on [Mars12]'s side (the issue's sign mutation)",
    "k_norm": "<l,k> = -1 instead of -2",
    "kappa_double": "kappa_l -> 2 kappa_l on [Mars12]'s side",
    "lemma_sign": "the lemma's shift +eta r1 instead of -eta r1",
    "eta_map": "eta = +psi k^U/2 (zeta = +psi k/2) in the direct variation",
    "n_off": "n -> n - 1 in theta_k on [Mars12]'s side",
    "riem_sign": "N with +R instead of -R",
    "rp_member": "R'(rho_h) of every member + 1/100 on the direct side only (fires at c = -1 too)",
    "pot_off": "the potential V(psi_h) + 1/100",
    "ef_sign": "kappa_l -> -kappa_l in the Eddington-Finkelstein chart",
    "kill_sign": "xi = kappa (V d_V + U d_U)",
}
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
assert MUT is None or MUT in MUTATIONS, MUT
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def zero(e):
    return sp.simplify(e) == 0


V, U = sp.symbols("V U", real=True)
kap = sp.Symbol("kappa", positive=True)
V0 = sp.Symbol("V0", positive=True)
psi, eta = sp.symbols("psi eta", real=True)
q = sp.Symbol("q")
r_s = sp.symbols("r0:4")
F_s = sp.symbols("F0:4")
Pi = -V * U


def poly(c):  # sum c_j Pi^j / j!, so c_j = d^j/dPi^j at 0
    return sum(c[j] * Pi ** j / sp.factorial(j) for j in range(4))


def christoffel(g, X):
    gi = g.inv()
    d = len(X)
    return [[[sp.simplify(sum(gi[a, e] * (sp.diff(g[e, b], X[c]) + sp.diff(g[e, c], X[b]) - sp.diff(g[b, c], X[e])) for e in range(d)) / 2)
              for c in range(d)] for b in range(d)] for a in range(d)]


def kruskal(nn):
    th = sp.symbols(f"t0:{nn}")
    X = [V, U, *th]
    r, F = poly(r_s), poly(F_s)
    g = sp.zeros(nn + 2, nn + 2)
    g[0, 1] = g[1, 0] = -sp.exp(-F)
    w = r ** 2
    for k in range(nn):
        g[2 + k, 2 + k] = w
        w = w * sp.sin(th[k]) ** 2
    return X, g, r, F


def killing(nn):
    X, g, r, F = kruskal(nn)
    sgn = 1 if MUT == "kill_sign" else -1
    xi = [kap * V, sgn * kap * U] + [sp.Integer(0)] * nn
    d = nn + 2
    L = sp.zeros(d, d)
    for m, nu in itertools.product(range(d), repeat=2):
        L[m, nu] = sum(xi[a] * sp.diff(g[m, nu], X[a]) + g[a, nu] * sp.diff(xi[a], X[m]) + g[m, a] * sp.diff(xi[a], X[nu]) for a in range(d))
    return sp.simplify(L)


# ---------------------------------------------------------------------------------------------------------------------
# K0
# ---------------------------------------------------------------------------------------------------------------------
res = [killing(2), killing(3)]
check("K0a", all(x == sp.zeros(*x.shape) for x in res), f"L_xi g = 0 for xi = kappa (V d_V - U d_U), n = 2 and n = 3, general r(Pi), F(Pi)")

t, s, A = sp.symbols("t s A")
Af = sp.Function("A")
Vt, Ut = sp.exp(kap * (s + t)), -sp.exp(kap * (s - t))
Pit = -Vt * Ut
em = Af(s) / (2 * kap ** 2 * Pit)                      # e^{-F} = G/kappa with G = d rho/d Pi = A/(2 kappa Pi)
dV, dU = [sp.diff(Vt, x) for x in (t, s)], [sp.diff(Ut, x) for x in (t, s)]
gts = sp.Matrix(2, 2, lambda i, j: sp.simplify(-em * (dV[i] * dU[j] + dV[j] * dU[i])))
check("K0b", zero(gts[0, 0] + Af(s)) and zero(gts[1, 1] - Af(s)) and zero(gts[0, 1]),
      f"-2 e^(-F) dV dU with e^(-F) = A/(2 kappa^2 Pi) is A(-dt^2 + ds^2), ds = d rho/A: g_tt = {gts[0, 0]}, g_ss = {gts[1, 1]}, g_ts = {gts[0, 1]}")

# ---------------------------------------------------------------------------------------------------------------------
# K1: [Mars12]'s ingredients from their definitions
# ---------------------------------------------------------------------------------------------------------------------
def mars_ingredients(nn, with_N):
    X, g, r, F = kruskal(nn)
    d = nn + 2
    gi = g.inv()
    G = christoffel(g, X)
    sgn = 1 if MUT == "kill_sign" else -1
    xi = [kap * V, sgn * kap * U] + [sp.Integer(0)] * nn
    at = {U: 0}
    # l = xi on U = 0; k = kU d_U with <l,k> = -2 (-1 under k_norm)
    kU = sp.Symbol("kU")
    norm = -1 if MUT == "k_norm" else -2
    solk = sp.solve(sp.Eq((g[0, 1] * xi[0] * kU).subs(at), norm), kU)[0]
    kv = [sp.Integer(0), solk] + [sp.Integer(0)] * nn
    kl = [sum(g[a, b] * kv[b] for b in range(d)) for a in range(d)]                 # k_mu
    # nabla_a xi^b
    Dxi = [[sp.diff(xi[b], X[a]) + sum(G[b][a][c] * xi[c] for c in range(d)) for b in range(d)] for a in range(d)]
    # kappa_l: nabla_xi xi = kappa_l xi on U = 0
    acc = [sp.simplify(sum(xi[a] * Dxi[a][b] for a in range(d)).subs(at)) for b in range(d)]
    kappa_l = sp.simplify(acc[0] / xi[0].subs(at))
    rest = [sp.simplify(acc[b] - kappa_l * xi[b].subs(at)) for b in range(d)]
    # s_l(X_A) = -1/2 <k, nabla_A xi>
    s_l = [sp.simplify((-sp.Rational(1, 2) * sum(kl[b] * Dxi[2 + A][b] for b in range(d))).subs(at)) for A in range(nn)]
    # theta_k = -h^{AB} Gamma^mu_{AB} k_mu, h^{AB} = g^{AB} on the sphere
    theta_k = sp.simplify(-sum(gi[2 + A, 2 + A] * sum(G[m][2 + A][2 + A] * kl[m] for m in range(d)) for A in range(nn)).subs(at))
    out = {"kU": solk, "kappa_l": kappa_l, "rest": rest, "s": s_l, "theta_k": theta_k}
    if with_N:
        # N^g(X,Y) = X^a Y^b (nabla_a nabla_b xi^g - R_{mu a b}^g xi^mu), R^a_{bcd} = d_c Gam^a_{db} - d_d Gam^a_{cb} + Gam^a_{cs} Gam^s_{db} - ...
        def Riem(a, b, c, e):
            return (sp.diff(G[a][e][b], X[c]) - sp.diff(G[a][c][b], X[e]) + sum(G[a][c][m] * G[m][e][b] - G[a][e][m] * G[m][c][b] for m in range(d)))
        rs = -1 if MUT == "riem_sign" else 1
        DDxi = lambda a, b, c: (sp.diff(Dxi[b][c], X[a]) - sum(G[m][a][b] * Dxi[m][c] for m in range(d)) + sum(G[c][a][m] * Dxi[b][m] for m in range(d)))  # noqa: E731
        trN_k = 0
        for A in range(nn):
            a = 2 + A
            for gam in range(d):
                # R_{mu a b}^gam xi^mu = g^{gam delta} xi_sigma R^sigma_{a b delta}, xi_sigma = g_{sigma tau} xi^tau
                lowR = sum(gi[gam, dl] * sum(g[sg, tau] * xi[tau] * Riem(sg, a, a, dl) for sg in range(d) for tau in range(d)) for dl in range(d))
                Ngam = DDxi(a, a, gam) - rs * lowR
                trN_k += gi[a, a] * kl[gam] * Ngam
        out["trN_k"] = sp.simplify(trN_k.subs(at))
    return out


m2 = mars_ingredients(2, True)
m3 = mars_ingredients(3, False)
kU2 = sp.simplify(m2["kU"])
check("K1a", zero(m2["kappa_l"] - kap) and all(zero(x) for x in m2["rest"]) and zero(m3["kappa_l"] - kap) and all(zero(x) for x in m3["rest"]),
      f"nabla_l l = kappa_l l on U = 0 with kappa_l = {m2['kappa_l']} (n = 2), {m3['kappa_l']} (n = 3), other components {m2['rest']}")
check("K1b", all(zero(x) for x in m2["s"]) and all(zero(x) for x in m3["s"]), f"s_l(X_A) = {m2['s']} (n = 2), {m3['s']} (n = 3)")
check("K1c", zero(m2["trN_k"]), f"<k, tr_h N^l> = {m2['trN_k']} (n = 2, from the definition of N with the Riemann tensor of the chart)")
theta_formula = lambda nn: -2 * nn * sp.exp(F_s[0]) * r_s[1] / (kap * r_s[0])  # noqa: E731
# with <l,k> = -2: k^U = 2 e^{F0}/(kappa V), r_U = -V r1 on U = 0
check("K1d", zero(m2["theta_k"] - theta_formula(2)) and zero(m3["theta_k"] - theta_formula(3)),
      f"theta_k = {sp.simplify(m2['theta_k'])} (n = 2), {sp.simplify(m3['theta_k'])} (n = 3); expected -2 n e^F0 r1/(kappa r0)")

# Mars side: L psi = -1/2 kappa_l theta_k psi for a constant psi on the sphere. Mutations act here only.
def mars_L(nn, mi):
    th = mi["theta_k"]
    kl_ = mi["kappa_l"]
    if MUT == "theta_k_sign":
        th = -th
    if MUT == "kappa_double":
        kl_ = 2 * kl_
    if MUT == "n_off":
        th = th * sp.Rational(nn - 1, nn)
    return sp.simplify(-sp.Rational(1, 2) * kl_ * th * psi)


L2, L3 = mars_L(2, m2), mars_L(3, m3)
print(f"  Mars side: L psi = {L2} (n = 2), {L3} (n = 3)")

# ---------------------------------------------------------------------------------------------------------------------
# K2: direct first variation of theta_l under U -> U + eta, n = 2 and 3
# ---------------------------------------------------------------------------------------------------------------------
def direct(nn):
    X, g, r, F = kruskal(nn)
    d = nn + 2
    gi = g.inv()
    G = christoffel(g, X)
    Q = 1 + q * (U - 0)                          # a positive rescaling of l along the family; must not matter
    lv = [kap * V0 * Q.subs(U, eta), 0] + [0] * nn   # l = l^V d_V on the section V = V0, U = eta
    ll = [sum(g[a, b] * lv[b] for b in range(d)) for a in range(d)]
    ll = [x.subs({V: V0, U: eta}) for x in ll]
    gi_ = gi.subs({V: V0, U: eta})
    th = -sum(gi_[2 + A, 2 + A] * sum(G[m][2 + A][2 + A].subs({V: V0, U: eta}) * ll[m] for m in range(d)) for A in range(nn))
    return sp.simplify(th)


th2, th3 = direct(2), direct(3)
dth2, dth3 = [sp.simplify(sp.diff(x, eta).subs(eta, 0)) for x in (th2, th3)]
th2_0 = sp.simplify(th2.subs(eta, 0))
check("K2a", zero(th2_0) and zero(sp.simplify(th3.subs(eta, 0))) and zero(dth2 - sp.simplify(2 * kap * V0 * (-r_s[1]) / r_s[0])) and zero(dth3 - sp.simplify(3 * kap * V0 * (-r_s[1]) / r_s[0])),
      f"theta_l(eta = 0) = {th2_0}; d theta_l/d eta = {dth2} (n = 2), {dth3} (n = 3), independent of the rescaling q")
# zeta = -psi k / 2, so eta = zeta^U = -psi kU / 2 (V = V0)
eta_psi = (1 if MUT == "eta_map" else -1) * psi * kU2.subs(V, V0) / 2
Ld2 = sp.simplify(dth2 * eta_psi)
Ld3 = sp.simplify(dth3 * (1 if MUT == "eta_map" else -1) * psi * sp.simplify(m3["kU"]).subs(V, V0) / 2)
print(f"  direct side: delta theta_l = {Ld2} (n = 2), {Ld3} (n = 3), eta = {sp.simplify(eta_psi)}")
check("K2b", zero(Ld2 - L2) and zero(Ld3 - L3), f"direct variation minus [Mars12] Eq. (11): n = 2: {sp.simplify(Ld2 - L2)}, n = 3: {sp.simplify(Ld3 - L3)}")

# ---------------------------------------------------------------------------------------------------------------------
# K3: the lemma's item 2
# ---------------------------------------------------------------------------------------------------------------------
Xk, gk, rk, Fk = kruskal(2)
lie = sp.diff(eta * sp.diff(rk, U), V).subs(U, 0)                            # d_V (L_xi r), xi = eta d_U, eta constant
lem_shift = (1 if MUT == "lemma_sign" else -1) * eta * r_s[1]
check("K3a", zero(lie - (-eta * r_s[1])), f"d_V (L_xi r)|_(U=0) for xi = eta d_U: {sp.simplify(lie)} = -eta r1, r1 = d_Pi r(0) = R'(rho_h) rho'(0)")
lem_dtheta = 2 * kap * V0 * lem_shift / r_s[0]                               # delta theta_l = n kappa V0 c2 / r0
Lem = sp.simplify(lem_dtheta.subs(eta, eta_psi))
check("K3b", zero(Lem - L2) and zero(Lem - Ld2),
      f"lemma: delta theta_l = n kappa V0 (-eta r1)/r0 at eta = zeta^U gives {Lem}; minus Mars side: {sp.simplify(Lem - L2)}")

# ---------------------------------------------------------------------------------------------------------------------
# K4: Cor. 1 and the scalar source, n = 2
# ---------------------------------------------------------------------------------------------------------------------
def einstein_lk():
    X, g, r, F = kruskal(2)
    gi = g.inv()
    G = christoffel(g, X)
    d = 4
    Ric = sp.zeros(d, d)
    for b in range(d):
        for dd in range(b, d):
            e = sum(sp.diff(G[a][b][dd], X[a]) - sp.diff(G[a][b][a], X[dd]) for a in range(d))
            e += sum(G[a][a][k] * G[k][b][dd] - G[a][dd][k] * G[k][b][a] for a in range(d) for k in range(d))
            Ric[b, dd] = Ric[dd, b] = e
    Ric0, g0, gi0 = Ric.subs(U, 0), g.subs(U, 0), gi.subs(U, 0)
    scal = sp.simplify(sum(gi0[a, b] * Ric0[a, b] for a in range(d) for b in range(d)))
    kU = sp.Symbol("kU")
    lv = [kap * V, 0, 0, 0]
    kv = [0, 2 * sp.exp(F_s[0]) / (kap * V), 0, 0]
    Rlk = sp.simplify(sum(Ric0[a, b] * lv[a] * kv[b] for a in range(d) for b in range(d)))
    glk = sp.simplify(sum(g0[a, b] * lv[a] * kv[b] for a in range(d) for b in range(d)))
    return sp.simplify(Rlk - scal * glk / 2), glk, sp.simplify(Ric0[0, 0])


Ein_lk, glk, RicVV = einstein_lk()
cor1 = 2 / r_s[0] ** 2 + kap * m2["theta_k"]                                  # Scal_h + kappa_l theta_k (s = 0, N = 0)
check("K4a", zero(glk + 2) and zero(RicVV) and zero(Ein_lk - cor1),
      f"g(l,k) = {glk}, Ric_VV|_(U=0) = {RicVV}; Ein(l,k) = {Ein_lk}; [Mars12] Cor. 1: Scal_h + kappa theta_k = {sp.simplify(cor1)}; difference {sp.simplify(Ein_lk - cor1)}")
# Ein(l,k) = n W_h: Ric(l,k) = W g(l,k) = -2 W, Scal = (n + 2) W, so Ein = -2W + (n + 2) W = n W
W_geo = sp.simplify(Ein_lk / 2)
print(f"  geometry gives W_h = Ein(l,k)/2 = {W_geo} = 1/r0^2 - 2 e^F0 r1/r0, and e^F0 r1 = kappa R'(rho_h) in the members")

# ---------------------------------------------------------------------------------------------------------------------
# K5: members
# ---------------------------------------------------------------------------------------------------------------------
PREC = 50
mp.mp.dps = PREC + 10
rho = sp.Symbol("rho")
Pv = sp.Symbol("Pi")


def member(name, p1):
    """series of the chart at Pi = 0: r_j, F_j, phi_h data, kappa, R'(rho_h), r_h, W_h from the potential"""
    if name == "schw":
        Aex, Rex, h, kap_v, c, K = 1 - 1 / rho, rho, sp.Integer(1), sp.Rational(1, 2), None, None
        exact = True
    else:
        c = sp.Integer(-1) if name == "c-1" else sp.Rational(-3, 2)
        K = -2 * c / sp.pi
        Aex = 1 + c * (rho ** 2 + 1) + K * (rho + (rho ** 2 + 1) * sp.atan(rho))
        Rex = sp.sqrt(rho ** 2 + 1)
        if name == "c-1":
            h, exact = sp.Integer(0), True
        else:
            hh = mp.findroot(sp.lambdify(rho, Aex, "mpmath"), 0.5)
            h, exact = sp.Float(str(hh), PREC + 5), False
        kap_v = sp.diff(Aex, rho).subs(rho, h) / 2
        if not exact:
            kap_v = sp.N(kap_v, PREC + 5)
    # rho(Pi) = h + p1 Pi + p2 Pi^2 + p3 Pi^3 from 2 kappa Pi rho' = A(rho)
    ps = sp.symbols("p2 p3")
    rs_ = h + p1 * Pv + ps[0] * Pv ** 2 + ps[1] * Pv ** 3
    ode = sp.series(2 * kap_v * Pv * sp.diff(rs_, Pv) - Aex.subs(rho, rs_), Pv, 0, 4).removeO()
    sol = sp.solve([ode.coeff(Pv, 2), ode.coeff(Pv, 3)], ps, dict=True)[0]
    rs_ = rs_.subs(sol)
    if not exact:
        rs_ = sp.expand(rs_.evalf(PREC + 5)) if False else rs_
    resid1 = sp.simplify(ode.coeff(Pv, 1).subs(sol)) if exact else sp.N(ode.coeff(Pv, 1).subs(sol), 20)
    rser = sp.series(Rex.subs(rho, rs_), Pv, 0, 3).removeO()
    Fser = sp.series(-sp.log(sp.diff(rs_, Pv) / kap_v), Pv, 0, 3).removeO()
    rj = [rser.coeff(Pv, j) * sp.factorial(j) for j in range(3)]
    Fj = [Fser.coeff(Pv, j) * sp.factorial(j) for j in range(3)]
    Rp = sp.diff(Rex, rho).subs(rho, h)
    r_h = Rex.subs(rho, h)
    return dict(name=name, c=c, K=K, A=Aex, R=Rex, h=h, kappa=kap_v, p1=p1, rj=rj, Fj=Fj, Rp=Rp, r_h=r_h, exact=exact, resid1=resid1)


def pot_V(m):
    if m["name"] == "schw":
        return sp.Integer(0)
    ps = sp.atan(m["h"])
    c, K = m["c"], m["K"]
    return -c * (3 - 2 * sp.cos(ps) ** 2) - K * (3 * sp.sin(ps) * sp.cos(ps) + ps * (3 - 2 * sp.cos(ps) ** 2))


def agree(e, exact):
    if exact:
        return sp.simplify(e) == 0
    return abs(sp.N(e, PREC)) < sp.Float(10) ** (-(PREC - 8))


TABLE = []
for name, label in (("c-1", "c = -1"), ("c-3/2", "c = -3/2"), ("schw", "Schwarzschild (2M = 1)")):
    for p1 in (sp.Integer(1), sp.Rational(2, 5)):
        m = member(name, p1)
        sub = {kap: m["kappa"], r_s[0]: m["rj"][0], r_s[1]: m["rj"][1], F_s[0]: m["Fj"][0], V0: sp.Rational(7, 3), psi: 1}
        sub_d = dict(sub)
        if MUT == "rp_member":
            sub_d[r_s[1]] = m["rj"][1] + sp.Rational(1, 100)
        mars = L2.subs(sub)
        dirv = Ld2.subs(sub_d)
        lem = Lem.subs(sub)
        n3 = L3.subs({**sub, **{}})
        static = 2 * m["kappa"] * m["Rp"] / m["r_h"]                                   # n kappa R'(rho_h) / R(rho_h), n = 2
        Wg = W_geo.subs(sub)
        Wp = pot_V(m) + (sp.Rational(1, 100) if MUT == "pot_off" else 0)
        W_static = 1 / m["r_h"] ** 2 - 2 * m["kappa"] * m["Rp"] / m["r_h"]
        ex = m["exact"]
        c1 = agree(dirv - mars, ex) and agree(lem - mars, ex) and agree(mars - static, ex)
        # chart identities: e^{F0} rho'(0) = kappa, r1 = R' rho'(0), kappa = A'(rho_h)/2 (by construction of the ODE; residual of its O(Pi) term)
        c2 = agree(sp.exp(m["Fj"][0]) * p1 - m["kappa"], ex) and agree(m["rj"][1] - m["Rp"] * p1, ex) and agree(m["rj"][0] - m["r_h"], ex) and agree(m["resid1"], ex)
        c3 = agree(Wg - W_static, ex) and agree(Wg - Wp, ex)
        check(f"K5 {label} p1={p1}", c1 and c2 and c3,
              f"L psi (psi = 1): Mars {sp.N(mars, 15)}, direct {sp.N(dirv, 15)}, lemma {sp.N(lem, 15)}, static 2 kappa R'/R {sp.N(static, 15)}; "
              f"W_h: geometry {sp.N(Wg, 15)}, [BF06] potential {sp.N(Wp, 15)}; chart identities {c2}")
        if p1 == 1:
            TABLE.append((label, m["kappa"], m["Rp"], m["r_h"], mars, Wp))

print("\n  member table (psi = 1, n = 2): kappa, R'(rho_h), r_h = R(rho_h), L psi = 2 kappa R'/r_h, W_h = V(phi_h)")
for lab, k_, rp_, rh_, mars, wp in TABLE:
    print(f"  {lab:24s} kappa = {sp.N(k_, 12)}  R' = {sp.N(rp_, 12)}  r_h = {sp.N(rh_, 12)}  L psi = {sp.N(mars, 12)}  W_h = {sp.N(wp, 12)}")

# ---------------------------------------------------------------------------------------------------------------------
# K6: independent chart, ingoing Eddington-Finkelstein  -f dv^2 + 2 dv d rho + R(rho)^2 dOmega_2
# ---------------------------------------------------------------------------------------------------------------------
v, rr, th1, th2_ = sp.symbols("v rr th1 th2")
f, Rf = sp.Function("f")(rr), sp.Function("R")(rr)
XE = [v, rr, th1, th2_]
gE = sp.Matrix([[-f, 1, 0, 0], [1, 0, 0, 0], [0, 0, Rf ** 2, 0], [0, 0, 0, Rf ** 2 * sp.sin(th1) ** 2]])
GE = christoffel(gE, XE)
giE = gE.inv()
lE = [1, f / 2, 0, 0]                                   # outgoing null normal, = d_v on f = 0
llE = [sum(gE[a, b] * lE[b] for b in range(4)) for a in range(4)]
kE = [0, -2, 0, 0]
klE = [sum(gE[a, b] * kE[b] for b in range(4)) for a in range(4)]
thl = sp.simplify(-sum(giE[A, A] * sum(GE[m][A][A] * llE[m] for m in range(4)) for A in (2, 3)))
thk = sp.simplify(-sum(giE[A, A] * sum(GE[m][A][A] * klE[m] for m in range(4)) for A in (2, 3)))
# on f = 0: f' -> F1, f -> 0 (the derivative is replaced before f, which would otherwise zero it)
F1 = sp.Symbol("F1")
at_h = lambda e: sp.simplify(e.subs(sp.Derivative(f, rr), F1).subs(f, 0))  # noqa: E731
# kappa_l: nabla_l l = Gamma^mu_vv d_mu = kappa_l d_v where f = 0 (l = d_v there, Killing)
accE = [at_h(GE[m][0][0]) for m in range(4)]
kapE = accE[0]
kapE = -kapE if MUT == "ef_sign" else kapE
sE = [at_h(-sp.Rational(1, 2) * sum(klE[b] * GE[b][A][0] for b in range(4))) for A in (2, 3)]   # s_l(X_A), l = d_v
dthl = sp.diff(thl, rr)                                 # zeta = -psi k / 2 = psi d_rho
LdE = at_h(psi * dthl)
MarsE = at_h(-sp.Rational(1, 2) * kapE * thk * psi)
check("K6", zero(at_h(thl)) and zero(kapE - F1 / 2) and zero(accE[1]) and all(zero(x) for x in sE) and zero(LdE - MarsE),
      f"EF chart (f = 0): nabla_l l components {accE}, s = {sE}, theta_l = {at_h(thl)}, theta_k = {at_h(thk)}; "
      f"direct psi d_rho theta_l = {LdE}, -kappa theta_k psi/2 = {MarsE}")
kk = sp.Symbol("kk")
check("K6b", zero(MarsE.subs(F1, 2 * kk) - 2 * kk * sp.diff(Rf, rr) / Rf * psi),
      f"EF chart: L psi = {MarsE.subs(F1, 2 * kk)} = n kappa R'/R psi (n = 2, f' = 2 kappa), the Kruskal chart's number")

bad = [nm for nm, ok in RESULTS if not ok]
print(f"\n{len(RESULTS)} checks, {len(RESULTS) - len(bad)} pass; failed: {bad}; mutation {MUT}", flush=True)
sys.exit(1 if bad else 0)
