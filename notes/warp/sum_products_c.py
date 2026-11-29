#!/usr/bin/env python3
"""Case (c) of #169: u = A(x) R(rho) + B(x) + v with det R_3 = 0 (issue #182).

E = 8 D of #169 (sum_products.py, read-only) at R2 = 1 (b0 = 1, b1 = b2 = 0) is a1^2 E', with E' a polynomial of degree 2 in
S = R'' + R'/rho and 12 monomials in (R, P, S), P = R'^2 (the 12 rho-functions of #169 sec 6). The script
  engine      E' from E, its 12 x-coefficients f_k typed independently, v absorbed into B, the compact form
              A^2 E' = U1 U2 - U3^2, E' against D from derivatives of explicit u (exact, three points);
  plant       planted: the additive family (A = 1, B = c x) is found (S = eps (P + 2 c^2)); perturbed X and perturbed R rejected;
  case_i      Zariski case trdeg 2: S = sigma(R, P), sigma of weighted degree <= 2, and the system is the unit ideal for A A' != 0;
  case_ii_p   Zariski case trdeg 1 (R algebraic): the valuation table at a pole of R (finite pole impossible; pole at infinity
              forces f12 = 0 and f11 = lambda f7);
  case_ii_x   then A = x^(1/2) or x^(-2/5), B in an explicit 3-parameter family, and the class coefficients are the unit ideal;
  strata      the exact d_G of power-law rho-sides, against the bound d_F >= 4: the rank bound alone leaves strata;
  cross       an independent route for nine explicit power-law rho-sides: the class coefficients in the Laurent monomials of rho,
              as many classes as d_G, are the unit ideal in the x-jets (no Zariski, valuation or weight argument).
Imported read-only: sum_products (E_SYM, jet symbols, blocks, D_of, zero). Usage: sum_products_c.py [--no-controls]
[--mutate=NAME] [--only=a,b] [--logdir=DIR]. Exit 1 if a check fails or a control does not fire on its target only."""
import itertools
import os
import shutil
import subprocess
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv
sys.argv = [_argv[0]]  # sum_products reads sys.argv at import
sys.path.insert(0, HERE)
import sum_products as S  # noqa: E402
sys.argv = _argv

# name: (target check, what the mutation does)
MUTATIONS = {
    "c-compact-sign": ("engine", "U3 = A^3 S - A' y in the compact form"),
    "c-v-shift": ("engine", "v absorbed as B -> B - v in place of B -> B + v"),
    "c-engine-lap": ("engine", "u_rho_rho without u_rho/rho in the explicit-u derivative check"),
    "c-gauge-pow": ("engine", "kappa^3 in place of kappa^2 in the gauge identity E'(kappa A, R) = kappa^2 E'(A, kappa R)"),
    "c-reflect": ("engine", "the reflection x -> -x taken as A' -> -A' only (B' unchanged)"),
    "c-plant-const": ("plant", "the planted relation S = eps (P + c^2) in place of eps (P + 2 c^2)"),
    "c-plant-xpert": ("plant", "the planted jets with B'' = 1/5 (X = c x + x^2/10) in place of B'' = 0"),
    "c-pert-zero": ("plant", "the perturbation delta = 0 in the perturbed-R test"),
    "c-case1-nosat": ("case_i", "saturation by A only (A' = 0 allowed): the additive family is in the variety"),
    "c-case1-weight": ("case_i", "weights (R, P) = (1, 1) in place of (1, 2) in the weighted-degree bound (allowed sigma-monomials 1, R, P, R^2, R P, P^2)"),
    "c-pole-lap": ("case_ii_p", "S = R'' only (no R'/rho) in the leading coefficient of S"),
    "c-pole-expo": ("case_ii_p", "the exponent of P taken as 2 gamma in place of 2 gamma - 2"),
    "c-x-exp": ("case_ii_x", "A = x^(-1/5) in place of x^(-2/5)"),
    "c-x-part": ("case_ii_x", "particular solution of f11 = lambda f7 with the wrong exponent (x^3 resp. x^2 in place of x^(5/2) resp. x^(8/5))"),
    "c-strata-s": ("strata", "the leading exponent of S taken as gamma - 1 in place of gamma - 2 in the exponent table"),
    "c-cross-s": ("cross", "S = R'' only (no R'/rho) in the explicit power-law rho-sides"),
}
# silent in dev run 2, declared in the README before the runs of record: reported, not counted among the fired controls
DECLARED_SILENT = {"c-case1-drop": ("case_i", "the R^3 coefficient equation dropped from the system (the other 8 equations are already the unit ideal)"),
                   "c-x-part-scale": ("case_ii_x", "particular solution with 2k in place of k (a reparametrization of k: lambda = 24k)")}
RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

A0, A1, A2, B0, B1, B2, a0, a1, a2, b0, b1, b2, v = (S.A0, S.A1, S.A2, S.B0, S.B1, S.B2, S.a0, S.a1, S.a2, S.b0, S.b1, S.b2, S.v)
Rr, Pp, Ss = sp.symbols("R P S")
XJ = (A0, A1, A2, B0, B1, B2)


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def zero(e):
    return S.zero(e)


def build_ep(vv=None):
    """E' = E/a1^2 at R2 = 1, as a polynomial in (R, P = a1^2, S) and the x-jets (and v if vv is None)."""
    E = sp.expand(S.E_SYM.subs({b0: 1, b1: 0, b2: 0}) if vv is None else S.E_SYM.subs({b0: 1, b1: 0, b2: 0, v: vv}))
    q = sp.cancel(E / a1**2)
    assert sp.fraction(sp.together(q))[1] == 1, "E is not divisible by a1^2"
    q = sp.expand(sp.Poly(q, a1).as_expr().subs(a1, sp.sqrt(Pp)))
    return sp.expand(q.subs({a0: Rr, a2: Ss}))


EP_V = build_ep()  # with v
EP = sp.expand(EP_V.subs(v, 0))  # v absorbed into B
MONS = sorted(sp.Poly(EP, Rr, Pp, Ss).terms())
FCOEF = {m: c for m, c in MONS}  # monomial (i, j, k) of R^i P^j S^k -> f_k(x)

# the 12 x-coefficients typed independently of the engine (f_k of the note)
m_ = 2 * A0 * B1 + A1 * B0
F_TYPED = {
    (0, 0, 2): -A0**4,
    (0, 0, 1): -2 * A0 * A1 * m_,
    (1, 0, 1): -6 * A0**2 * A1**2,
    (0, 2, 0): A0**6,
    (0, 1, 0): A0**2 * (m_**2 + A1**2),
    (1, 1, 0): 6 * A0**3 * A1 * m_,
    (2, 1, 0): 9 * A0**4 * A1**2,
    (4, 0, 0): -2 * A0**2 * (A0 * A2 + A1**2) * (2 * A0 * A2 - 7 * A1**2),
    (3, 0, 0): -2 * A0 * (4 * A0**3 * A2 * B2 - 5 * A0**2 * A1**2 * B2 - 4 * A0**2 * A1 * A2 * B1 + 4 * A0**2 * A2**2 * B0
                          - 22 * A0 * A1**3 * B1 - 11 * A0 * A1**2 * A2 * B0 - 6 * A1**4 * B0),
}


# ---------------------------------------------------------------------------------------------------------------
# engine
# ---------------------------------------------------------------------------------------------------------------
def c_engine():
    n_mon = len(MONS)
    expect_mons = {(0, 0, 2), (0, 0, 1), (1, 0, 1), (0, 2, 0), (0, 1, 0), (1, 1, 0), (2, 1, 0), (0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0)}
    i_ok = n_mon == 12 and set(FCOEF) == expect_mons
    ii_ok = all(zero(FCOEF[m] - F_TYPED[m]) for m in F_TYPED)
    # v absorbed: E'(v) with B0 -> B0 + v equals E'(0) (the mutation shifts the wrong way)
    sh = -v if MUT == "c-v-shift" else v
    iii_ok = zero(EP_V - EP.subs(B0, B0 + sh))
    # compact form A^2 E' = U1 U2 - U3^2, with y = 3 A A' R + m, Theta = (u_x^2 + u u_xx)
    y = 3 * A0 * A1 * Rr + m_
    th = (A1 * Rr + B1) ** 2 + (A0 * Rr + B0) * (A2 * Rr + B2)
    sgn = -1 if MUT == "c-compact-sign" else 1
    U1 = A1**2 + A0**4 * Pp + 2 * A0**2 * th
    U2 = y**2 + A0**4 * Pp - 2 * A0**2 * th
    U3 = A0**3 * Ss + sgn * A1 * y
    iv_ok = zero(A0**2 * EP - (U1 * U2 - U3**2))
    # gauge (A, R) -> (kappa A, R/kappa) and the reflection x -> -x (A', B' change sign): E' is invariant
    kap = sp.symbols("kappa")
    gp = 3 if MUT == "c-gauge-pow" else 2
    g_ok = zero(EP.subs({A0: kap * A0, A1: kap * A1, A2: kap * A2}, simultaneous=True) - kap**gp * EP.subs({Rr: kap * Rr, Pp: kap**2 * Pp, Ss: kap * Ss}, simultaneous=True))
    r_ok = zero(EP.subs({A1: -A1, B1: B1 if MUT == "c-reflect" else -B1}, simultaneous=True) - EP)
    # E' against D from derivatives of explicit u (exact, three points); u = A(x) R(rho) + B(x) + v
    x_, r_ = sp.symbols("x rho")
    Af, Bf, Rf, vv = x_**2 + x_ / 3 + 1, x_**3 - 2 * x_, r_**3 - r_**2 + 2 * r_, sp.Rational(2, 5)
    u = Af * Rf + Bf + vv
    ur = sp.diff(u, r_)
    lap = sp.diff(u, r_, 2) + (0 if MUT == "c-engine-lap" else ur / r_)
    D = S.D_of(*S.blocks(u, sp.diff(u, x_), ur, sp.diff(u, x_, 2), sp.diff(u, x_, r_), lap))
    v_ok = True
    for (xp, rp) in ((sp.Rational(1, 2), sp.Rational(3, 2)), (sp.Rational(-1, 3), sp.Rational(2, 1)), (sp.Rational(2, 1), sp.Rational(5, 4))):
        jets = {A0: Af, A1: sp.diff(Af, x_), A2: sp.diff(Af, x_, 2), B0: Bf + vv, B1: sp.diff(Bf, x_), B2: sp.diff(Bf, x_, 2)}
        rj = {Rr: Rf, Pp: sp.diff(Rf, r_) ** 2, Ss: sp.diff(Rf, r_, 2) + sp.diff(Rf, r_) / r_}
        e1 = EP.subs({k_: s_.subs({x_: xp}) for k_, s_ in jets.items()}, simultaneous=True)
        e2 = e1.subs({k_: s_.subs({r_: rp}) for k_, s_ in rj.items()}, simultaneous=True)
        val = sp.diff(Rf, r_).subs(r_, rp) ** 2 * e2
        v_ok &= sp.simplify(8 * D.subs({x_: xp, r_: rp}) - val) == 0
    check("engine", i_ok and ii_ok and iii_ok and iv_ok and v_ok and g_ok and r_ok,
          f"E at R2 = 1 is a1^2 E' with {n_mon} monomials in (R, P, S): {i_ok}; the 12 x-coefficients f_k equal the typed forms (S^2: -A^4, P^2: A^6, RS: -6A^2A'^2, "
          f"R^2 P: 9A^4A'^2, R^4: -2A^2(AA''+A'^2)(2AA''-7A'^2), ...): {ii_ok}; v absorbed (E'(B, v) = E'(B + v, 0)): {iii_ok}; compact form "
          f"A^2 E' = U1 U2 - U3^2: {iv_ok}; gauge E'(kappa A; R, P, S) = kappa^2 E'(A; kappa R, kappa^2 P, kappa S): {g_ok}; reflection x -> -x: {r_ok}; 8D from derivatives of u = A R + B + v at 3 exact points equals a1^2 E': {v_ok}")


# ---------------------------------------------------------------------------------------------------------------
# helpers for ideals
# ---------------------------------------------------------------------------------------------------------------
def singular_unit(eqs, vars_):
    """True iff the ideal generated by eqs is the unit ideal over Q (Singular std, char 0)."""
    names = [str(x) for x in vars_]
    clear = [sp.expand(sp.fraction(sp.together(sp.expand(q)))[0]) for q in eqs]  # integer coefficients (Singular reads x/625 badly)
    prog = f"ring r = 0,({','.join(names)}),dp;\noption(redSB);\nideal I = " + ",\n".join(str(q).replace("**", "^") for q in clear) \
        + ";\nideal J = std(I);\nprint(J[1]);\nquit;\n"
    out = subprocess.run(["/usr/bin/Singular", "-q"], input=prog, capture_output=True, text=True, timeout=1800)
    return out.stdout.strip() == "1"


def sympy_unit(eqs, vars_):
    G = sp.groebner([sp.expand(q) for q in eqs], *vars_, order="grevlex", domain=sp.QQ)
    return list(G.exprs) == [1]


def sigma_system(jets, sig_mons):
    """Coefficient equations of E'(R, P, sigma(R, P)) = 0 for sigma = sum s_m R^i P^j over sig_mons, at the jets (dict)."""
    s_ = sp.symbols(f"s0:{len(sig_mons)}")
    sig = sum(sk * Rr**i * Pp**j for sk, (i, j) in zip(s_, sig_mons))
    e = sp.expand(EP.subs(jets, simultaneous=True).subs(Ss, sig))
    return s_, [c for m, c in sp.Poly(e, Rr, Pp).terms()]


# ---------------------------------------------------------------------------------------------------------------
# plant
# ---------------------------------------------------------------------------------------------------------------
def c_plant():
    c = sp.Rational(3, 10)
    cc = c**2 if MUT == "c-plant-const" else 2 * c**2
    b2v = sp.Rational(1, 5) if MUT == "c-plant-xpert" else 0
    # (a) the additive jets (A = 1, B = c x): E' = (P + 2 c^2)^2 - S^2 identically in (R, P, S)
    cs = sp.symbols("c")
    Ea = sp.expand(EP.subs({A0: 1, A1: 0, A2: 0, B1: cs, B2: 0}))
    a_ok = zero(Ea - ((Pp + 2 * cs**2) ** 2 - Ss**2)) and not Ea.has(Rr) and not Ea.has(B0)
    # (b) the sigma-system at these jets (c = 3/10, x0 = 1/2): the solutions are exactly sigma = eps (P + 2c^2), eps = +-1
    jets = {A0: 1, A1: 0, A2: 0, B0: c / 2 + b2v / 8, B1: c + b2v / 2, B2: b2v}
    mons = [(0, 0), (1, 0), (2, 0), (0, 1)]
    s_, eqs = sigma_system(jets, mons)
    G = sp.groebner(eqs, *s_, order="lex", domain=sp.QQ)
    want = [s_[0] - cc * s_[3], s_[1], s_[2], s_[3] ** 2 - 1]
    Gw = sp.groebner(want, *s_, order="lex", domain=sp.QQ)
    b_ok = all(G.contains(w) for w in want) and all(Gw.contains(q) for q in eqs) and not G.contains(sp.Integer(1))  # the two ideals are equal
    # (c) perturbed X = c x + x^2/10: at x0 = 1 the jets B = c + 1/10, B' = c + 1/5, B'' = 1/5 give the unit ideal (rejected, exact)
    jets_p = {A0: 1, A1: 0, A2: 0, B0: c + sp.Rational(1, 10), B1: c + sp.Rational(1, 5), B2: sp.Rational(1, 5)}
    s2_, eqs2 = sigma_system(jets_p, mons)
    c_ok = sympy_unit(eqs2, s2_)
    # (d) perturbed R: the Bessel family has S = eps (R'^2 + 2 c^2); R + delta, delta = rho^3/10, gives E' != 0 (exact, three points)
    rho, g = sp.symbols("rho g")
    d_ok = True
    for eps in (1, -1):
        dl = rho**3 / 10 * (0 if MUT == "c-pert-zero" else 1)
        dp, dpp = sp.diff(dl, rho), sp.diff(dl, rho, 2)
        Pt = (g + dp) ** 2
        St = eps * (g**2 + 2 * c**2) + dpp + dp / rho
        Et = sp.expand(((Pt + 2 * c**2) ** 2 - St**2))
        vals = [Et.subs({g: gv, rho: rv}) for gv, rv in ((sp.Rational(1, 2), sp.Rational(1, 1)), (sp.Rational(-1, 3), sp.Rational(3, 2)), (sp.Rational(2, 1), sp.Rational(2, 1)))]
        d_ok &= Et != 0 and all(x != 0 for x in vals)
    check("plant", a_ok and b_ok and c_ok and d_ok,
          f"additive jets (A = 1, B = c x): E' = (P + 2c^2)^2 - S^2 identically: {a_ok}; sigma-system at c = 3/10 has exactly sigma = eps (P + 2c^2): {b_ok}; "
          f"perturbed X = c x + x^2/10 gives the unit ideal (rejected): {c_ok}; perturbed R + rho^3/10 has E' != 0 at three exact points, both eps: {d_ok}")


# ---------------------------------------------------------------------------------------------------------------
# case_i: trdeg 2, S = sigma(R, P)
# ---------------------------------------------------------------------------------------------------------------
def c_case_i():
    # support facts for the weighted-degree argument
    Pl = sp.Poly(EP, Rr, Pp, Ss)
    s_terms = {m: c for m, c in Pl.terms() if m[2] >= 1}
    h_terms = {m: c for m, c in Pl.terms() if m[2] == 0}
    sup_S = set(s_terms) == {(0, 0, 2), (0, 0, 1), (1, 0, 1)}
    sup_H = set((m[0], m[1]) for m in h_terms) == {(0, 2), (0, 1), (1, 1), (2, 1), (0, 0), (1, 0), (2, 0), (3, 0), (4, 0)}
    lc_ok = zero(s_terms[(0, 0, 2)] + A0**4)
    wa, wb = (1, 1) if MUT == "c-case1-weight" else (1, 2)  # weights of R and P
    hw = max(wa * m[0] + wb * m[1] for m in h_terms)  # degree of the S-free part
    dmax = max(wa, sp.Rational(hw, 2))  # d <= max(a, h/2)
    allowed = sorted((i, j) for i in range(12) for j in range(6) if wa * i + wb * j <= dmax)
    w_ok = sup_S and sup_H and lc_ok and allowed == [(0, 0), (0, 1), (1, 0), (2, 0)]
    # the system: coefficients of E'(R, P, sigma) in R^i P^j, saturated by t A A' - 1
    mons = [(0, 0), (1, 0), (2, 0), (0, 1)]
    s_vars = sp.symbols("s0:4")
    sig = sum(sk * Rr**i * Pp**j for sk, (i, j) in zip(s_vars, mons))
    e = sp.expand(EP.subs(Ss, sig))
    terms = sp.Poly(e, Rr, Pp).terms()
    if MUT == "c-case1-drop":
        terms = [(m, c) for m, c in terms if m != (3, 0)]  # declared silent
    eqs = [c for m, c in terms]
    t = sp.symbols("t")
    sat = t * A0 - 1 if MUT == "c-case1-nosat" else t * A0 * A1 - 1
    vars_ = [t, A0, A1, A2, B0, B1, B2, *s_vars]
    sing_ok = singular_unit(eqs + [sat], vars_)
    # sympy confirms only a unit ideal (47 s); skipped when Singular finds a proper ideal and in the controls that do not target this check
    if sing_ok and (MUT is None or MUT.startswith("c-case1")):
        sym_ok = sympy_unit(eqs + [sat], vars_)
    else:
        sym_ok = sing_ok if (MUT is not None and not MUT.startswith("c-case1")) else False
    # without the A' saturation the ideal is proper and the additive point (A' = A'' = B'' = 0, B' = c, s = (2 c^2, 0, 0, 1)) lies in it
    eqs_ns = eqs
    pt = {A0: 1, A1: 0, A2: 0, B2: 0, B1: sp.Rational(3, 10), s_vars[0]: 2 * sp.Rational(3, 10) ** 2, s_vars[1]: 0, s_vars[2]: 0, s_vars[3]: 1}
    pt_ok = all(sp.expand(q.subs(pt)) == 0 for q in eqs_ns)
    proper = not singular_unit(eqs_ns + [t * A0 - 1], vars_)
    # robustness: sigma with the extra monomial R P (not allowed by the weight argument) is also the unit ideal
    mons_b = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1)]
    sb = sp.symbols(f"u0:{len(mons_b)}")
    sigb = sum(sk * Rr**i * Pp**j for sk, (i, j) in zip(sb, mons_b))
    eb = sp.expand(EP.subs(Ss, sigb))
    eqs_b = [c for m, c in sp.Poly(eb, Rr, Pp).terms()]
    big_ok = singular_unit(eqs_b + [t * A0 * A1 - 1], [t, A0, A1, A2, B0, B1, B2, *sb])
    check("case_i", w_ok and sing_ok and sym_ok and pt_ok and proper and big_ok,
          f"S-support {{S^2, S, RS}} and H-support (9 monomials) as used: {sup_S and sup_H}; weights (R, P) = ({wa}, {wb}): h = {hw}, d <= {dmax}, sigma-monomials {allowed}: {w_ok}; "
          f"the {len(eqs)} coefficient equations with t A A' - 1: unit ideal over Q by Singular: {sing_ok}, by sympy: {sym_ok}; "
          f"without saturation by A' the ideal is proper and the additive point is a zero: {proper and pt_ok}; sigma with the extra monomial R P: unit ideal: {big_ok}")


# ---------------------------------------------------------------------------------------------------------------
# case_ii_p: valuation table at a pole of R
# ---------------------------------------------------------------------------------------------------------------
MON12 = [(0, 0, 2), (0, 0, 1), (1, 0, 1), (0, 2, 0), (0, 1, 0), (1, 1, 0), (2, 1, 0), (0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0)]


def c_case_ii_p():
    gam, cc, rho, dl = sp.symbols("gamma c rho Delta")
    # leading terms of R = c rho^gamma (rho -> infinity or 0) and R = c Delta^gamma (rho - rho0 = Delta, finite rho0 != 0)
    Rinf = cc * rho**gam
    Rp = sp.diff(Rinf, rho)
    Sinf = sp.diff(Rinf, rho, 2) + (0 if MUT == "c-pole-lap" else Rp / rho)
    lead_S_inf = sp.simplify(Sinf / rho ** (gam - 2))
    lead_P = sp.simplify(Rp**2 / rho ** (2 * gam - 2))
    Rfin = cc * dl**gam
    Sfin = sp.diff(Rfin, dl, 2)  # R'/rho is of lower order at a finite rho0 != 0
    lead_S_fin = sp.simplify(Sfin / dl ** (gam - 2))
    coef_ok = sp.simplify(lead_S_inf - cc * gam**2) == 0 and sp.simplify(lead_P - cc**2 * gam**2) == 0 and sp.simplify(lead_S_fin - cc * gam * (gam - 1)) == 0
    # nonvanishing: at infinity gamma > 0 gives c gamma^2 != 0; finite or zero pole gamma < 0 gives c gamma (gamma - 1) != 0
    nz_ok = sp.simplify(lead_S_inf.subs({cc: 1, gam: 1})) != 0 and sp.simplify(lead_S_fin.subs({cc: 1, gam: -1})) != 0
    pexp = 2 * gam if MUT == "c-pole-expo" else 2 * gam - 2
    e = {m: m[0] * gam + m[1] * pexp + m[2] * (gam - 2) for m in MON12}

    def strictly_pos(expr, interval):
        """expr (linear in gamma) > 0 on the open interval (lo, hi)."""
        lo, hi = interval
        sol = sp.solve_univariate_inequality(expr > 0, gam, relational=False)
        return sp.Interval.open(lo, hi).is_subset(sol)

    P2 = (0, 2, 0)
    fin_ok = all(strictly_pos(e[m] - e[P2], (-sp.oo, 0)) for m in MON12 if m != P2)  # P^2 has the strictly smallest exponent for gamma < 0
    R4 = (4, 0, 0)
    inf_ok = all(strictly_pos(e[R4] - e[m], (0, sp.oo)) for m in MON12 if m != R4)  # R^4 strictly largest for gamma > 0
    R3, R2P = (3, 0, 0), (2, 1, 0)
    lt2_ok = all(strictly_pos(e[R3] - e[m], (0, 2)) for m in MON12 if m not in (R4, R3))  # 0 < gamma < 2: R^3 strictly largest after R^4
    gt2_ok = all(strictly_pos(e[R2P] - e[m], (2, sp.oo)) for m in MON12 if m not in (R4, R2P))  # gamma > 2: R^2 P strictly largest after R^4
    # gamma = 2: after R^4 the maximal exponent is attained by exactly R^3 and R^2 P
    e2 = {m: sp.simplify(e[m].subs(gam, 2)) for m in MON12 if m != R4}
    top = max(e2.values())
    tie_ok = sorted(m for m, x_ in e2.items() if x_ == top) == sorted([R3, R2P]) and top == 6
    # leading coefficients at gamma = 2: R^3 -> c^3, R^2 P -> c^2 (2 c)^2 = 4 c^4, so f11 c^3 + 4 c^4 f7 = 0, f11 = -4 c f7
    lc_R3 = sp.simplify((Rinf**3 / rho ** (3 * gam)).subs(gam, 2))
    lc_R2P = sp.simplify((Rinf**2 * Rp**2 / rho ** (4 * gam - 2)).subs(gam, 2))
    lc_ok = sp.simplify(lc_R3 - cc**3) == 0 and sp.simplify(lc_R2P - 4 * cc**4) == 0
    check("case_ii_p", coef_ok and nz_ok and fin_ok and inf_ok and lt2_ok and gt2_ok and tie_ok and lc_ok,
          f"leading coefficients of S (c gamma^2 at 0/infinity, c gamma (gamma - 1) at a finite pole), P (c^2 gamma^2): {coef_ok and nz_ok}; gamma < 0: P^2 strictly least exponent "
          f"(no pole at a finite rho, f4 = A^6 != 0): {fin_ok}; gamma > 0: R^4 strictly greatest (f12 = 0): {inf_ok}; then 0 < gamma < 2: R^3 strictly greatest (f11 = 0): {lt2_ok}; "
          f"gamma > 2: R^2 P strictly greatest (f7 = 0, contradiction): {gt2_ok}; gamma = 2: exactly R^3 and R^2 P at exponent 6: {tie_ok}, c^3 f11 + 4 c^4 f7 = 0: {lc_ok}")


# ---------------------------------------------------------------------------------------------------------------
# case_ii_x: f12 = 0 gives A, f11 = lambda f7 gives B, the classes are the unit ideal
# ---------------------------------------------------------------------------------------------------------------
def c_case_ii_x():
    x = sp.symbols("x", positive=True)
    Af = sp.Function("A")(x)
    f12 = F_TYPED[(4, 0, 0)]
    fac_ok = zero(f12 + 2 * A0**2 * (A0 * A2 + A1**2) * (2 * A0 * A2 - 7 * A1**2)) and zero(FCOEF[(4, 0, 0)] - f12)
    # (AA'' + A'^2) = (A^2)''/2 and 2AA'' - 7A'^2 = -(4/5) A^(9/2) (A^(-5/2))''
    id1 = zero(sp.diff(Af**2, x, 2) / 2 - (Af * sp.diff(Af, x, 2) + sp.diff(Af, x) ** 2))
    id2 = zero(sp.diff(Af ** sp.Rational(-5, 2), x, 2) + sp.Rational(5, 4) * Af ** sp.Rational(-9, 2) * (2 * Af * sp.diff(Af, x, 2) - 7 * sp.diff(Af, x) ** 2))
    sA = sp.Rational(-1, 5) if MUT == "c-x-exp" else sp.Rational(-2, 5)
    # A = x^(1/2) and A = x^(-2/5) (x^(-1/5) under the mutation): f12 = 0
    f12_ok = True
    for s_ in (sp.Rational(1, 2), sA):
        Aa = x**s_
        f12_ok &= zero(f12.subs({A0: Aa, A1: sp.diff(Aa, x), A2: sp.diff(Aa, x, 2)}))
    y = sp.symbols("y", positive=True)  # x = y^10
    k, be1, be2 = sp.symbols("k beta1 beta2")
    dx = lambda f: sp.diff(f, y) / (10 * y**9)  # noqa: E731
    kk = 2 * k if MUT == "c-x-part-scale" else k
    p1, p2 = (30, 20) if MUT == "c-x-part" else (25, 16)  # exponents of y = x^(1/10) of the particular solutions x^(5/2), x^(8/5)
    fam = {"x^(1/2)": (y**5, kk * y**p1 + be1 * y**5 + be2 / y**5, sp.Rational(1, 2)),
           "x^(-2/5)": (y**-4, kk * y**p2 + be1 / y**2 + be2 / y**4, sA)}
    det = []
    for name, (Aa, Ba, s_) in fam.items():
        jets = {A0: Aa, A1: dx(Aa), A2: dx(dx(Aa)), B0: Ba, B1: dx(Ba), B2: dx(dx(Ba))}
        f11 = sp.simplify(FCOEF[(3, 0, 0)].subs(jets, simultaneous=True))
        f7 = sp.simplify(FCOEF[(2, 1, 0)].subs(jets, simultaneous=True))
        lam_val = sp.simplify((f11 / f7).subs({be1: 0, be2: 0, k: 1}))
        rel_ok = (not lam_val.has(y)) and sp.simplify(f11 - lam_val * k * f7) == 0  # lambda must be a constant, independent of x
        # homogeneous solutions B = x^a of f11 = 0: f11 = ind(a) x^(a + w) with ind the indicial polynomial
        a_ = sp.symbols("a", real=True)
        xs = sp.symbols("xs", positive=True)
        Aa_x = xs**s_
        hom = sp.simplify(FCOEF[(3, 0, 0)].subs({A0: Aa_x, A1: sp.diff(Aa_x, xs), A2: sp.diff(Aa_x, xs, 2), B0: xs**a_, B1: a_ * xs ** (a_ - 1),
                                                  B2: a_ * (a_ - 1) * xs ** (a_ - 2)}, simultaneous=True))
        ind = sp.factor(sp.simplify((hom / xs**a_).subs(xs, 1)))
        pure = not sp.simplify(hom / (ind * xs**a_)).has(a_)
        roots = sorted(sp.solve(ind, a_))
        roots_ok = pure and len(roots) == 2
        # the classes: E' on the family, coefficients of the powers of y
        e = sp.expand(sp.simplify(EP.subs(jets, simultaneous=True)))
        e = sp.expand(e * y**200)
        cl = [c for m, c in sp.Poly(e, y).terms()]
        t = sp.symbols("t")
        vars_ = [t, Rr, Pp, Ss, k, be1, be2]
        eqs = [sp.expand(c) for c in cl] + [t * Pp - 1]
        good = rel_ok and roots_ok  # a proper ideal (a mutated family) can take minutes: the ideals are tested only on the true family
        sing = singular_unit(eqs, vars_) if good else False
        symu = sympy_unit(eqs, vars_) if good else False
        det.append((name, len(cl), lam_val, rel_ok and roots_ok, sing, symu, roots))
    ok_all = fac_ok and id1 and id2 and f12_ok and all(d[3] and d[4] and d[5] for d in det)
    check("case_ii_x", ok_all,
          f"f12 = -2A^2 (A A'' + A'^2)(2 A A'' - 7 A'^2): {fac_ok}; (A^2)''/2 = A A'' + A'^2: {id1}; (A^(-5/2))'' = -(5/4) A^(-9/2)(2 A A'' - 7 A'^2): {id2}; "
          f"f12 = 0 on A = x^(1/2) and on A = x^(-2/5): {f12_ok}; " + "; ".join(
              f"A = {n}: homogeneous B = x^a with a in {rt} (indicial roots), B = k x^p + b1 x^q1 + b2 x^q2 has f11 = lam f7 with lam = {lv} k: {ro}, "
              f"the {nc} class coefficients with t P - 1: unit ideal (Singular {sg}, sympy {sy})" for n, nc, lv, ro, sg, sy, rt in det))


# ---------------------------------------------------------------------------------------------------------------
# strata: the rank bound alone
# ---------------------------------------------------------------------------------------------------------------
def c_strata():
    rows, ok = [], True
    want = {sp.Integer(2): 5, sp.Integer(1): 7, sp.Rational(2, 3): 8, sp.Rational(1, 2): 10, sp.Integer(3): 11}
    for g_ in (sp.Integer(2), sp.Integer(1), sp.Rational(2, 3), sp.Rational(1, 2), sp.Integer(3)):
        sg = g_ - 1 if MUT == "c-strata-s" else g_ - 2  # leading exponent of S (the mutation takes g - 1)
        ex = {m: m[0] * g_ + m[1] * (2 * g_ - 2) + m[2] * sg for m in MON12}
        dG = len(set(ex.values()))
        rows.append((g_, dG, 12 - dG))
        ok &= dG == want[g_]
    # d_F >= 4 when A is a power law (f1, f3, f4, f7 are four distinct powers of x)
    dF_ok = True
    for s_ in (sp.Rational(1, 2), sp.Rational(-2, 5)):
        ex = [4 * s_, 6 * s_, 4 * s_ - 2, 6 * s_ - 2]
        dF_ok &= len(set(ex)) == 4
    check("strata", ok and dF_ok,
          "exact d_G of R = c rho^gamma (monomial rho-functions; d_G = number of distinct exponents) and the bound d_F <= 12 - d_G: " + "; ".join(
              f"gamma = {g_}: d_G = {dg}, d_F <= {df}" for g_, dg, df in rows) + f"; for A = x^(1/2) and x^(-2/5) the four f1, f3, f4, f7 are distinct powers of x, so d_F >= 4: {dF_ok}")


# ---------------------------------------------------------------------------------------------------------------
# cross: an independent route for explicit rho-sides
# ---------------------------------------------------------------------------------------------------------------
def c_cross():
    w, t = sp.symbols("w t", positive=True)
    xj = [t, A0, A1, A2, B0, B1, B2]
    rows, ok = [], True
    for g_ in ("2", "3", "1", "1/2", "2/3", "3/2", "4", "1/3", "5/2"):
        g = sp.Rational(g_)
        N, p = g.q, int(g * g.q)  # rho = w^N, R = rho^g = w^p
        R, rho = w**p, w**N
        Rp = sp.diff(R, w) / sp.diff(rho, w)
        Rpp = sp.diff(Rp, w) / sp.diff(rho, w)
        Sx = Rpp + (0 if MUT == "c-cross-s" else Rp / rho)
        e = sp.expand(sp.simplify(EP.subs({Rr: R, Pp: Rp**2, Ss: Sx}, simultaneous=True)))
        cl = [c for m, c in sp.Poly(sp.expand(e * w ** (40 * N)), w).terms()]
        unit = singular_unit(cl + [t * A0 * A1 - 1], xj)
        dG = len({m[0] * g + m[1] * (2 * g - 2) + m[2] * (g - 2) for m in MON12})  # as in `strata`
        rows.append((g_, len(cl), dG, unit))
        ok &= unit and len(cl) == dG
    check("cross", ok, "R = rho^gamma, E' expanded in the Laurent monomials of rho (no valuation or Zariski argument): " + "; ".join(
        f"gamma = {g_}: {nc} classes (d_G = {dg}), unit ideal with t A A' - 1: {un}" for g_, nc, dg, un in rows))


CHECKS = [("engine", c_engine), ("plant", c_plant), ("case_i", c_case_i), ("case_ii_p", c_case_ii_p), ("case_ii_x", c_case_ii_x), ("strata", c_strata), ("cross", c_cross)]


def wanted(name):
    return ONLY is None or name in ONLY


def verdict():
    ok = {n: s_ for n, s_ in RESULTS}
    print("\nverdicts:")
    print("  engine (E', the 12 f_k, v absorbed, compact form): " + ("established" if ok.get("engine", False) else "NOT established"))
    print("  planted additive family (A = 1): " + ("found; perturbed X and R rejected exactly" if ok.get("plant", False) else "NOT established"))
    print("  trdeg 2 (S = sigma(R, P)): " + ("no solution with A A' != 0 (unit ideal)" if ok.get("case_i", False) else "NOT established"))
    print("  trdeg 1 (R algebraic): " + ("no solution (no finite pole; pole at infinity forces f12 = 0, f11 = lambda f7, A and B explicit, unit ideal)"
          if ok.get("case_ii_p", False) and ok.get("case_ii_x", False) else "NOT established"))


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS and MUT not in DECLARED_SILENT:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"  ({time.time() - t1:.1f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    verdict()
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None:
        tg = MUTATIONS[MUT][0] if MUT in MUTATIONS else DECLARED_SILENT[MUT][0]
        print(f"control {MUT}: target check {tg}, fired {tg in failed}")
    return failed


if __name__ == "__main__":
    failed = main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        print("\n== Controls: each mutation must make exactly its target check fail ==", flush=True)
        for name, (target, what) in MUTATIONS.items():
            p = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            extra = [f for f in fails if f != target and f not in failed]
            fired = target in fails and not extra and p.returncode == 1
            controls_ok &= fired
            print(f"[{'FIRED' if fired else 'SILENT' if target not in fails else 'EXTRA'}] --mutate={name} ({what}): exit {p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        for name, (target, what) in DECLARED_SILENT.items():
            p = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            print(f"[{'SILENT (declared in README A1, not counted)' if target not in fails else 'FIRED (unexpected)'}] --mutate={name} ({what}): exit {p.returncode}, "
                  f"failed {fails}", flush=True)
        print(f"controls: {'all fired on their target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
