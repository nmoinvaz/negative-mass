#!/usr/bin/env python3
"""Two products u = X1(x) R1(rho) + X2(x) R2(rho) + v with det R_3 = 0, x-side with constant coefficients: complex
exponents (e^(ax) cos bx, e^(ax) sin bx) and the double root (e^(kx), x e^(kx)) (issue #181, after #169).

E = 8 D is imported from sum_products.py (read-only; its 376-term polynomial in the 12 jets and v) and expanded on the
x-side jets. For a pair X1 = e^(k1 x), X2 = e^(k2 x) (real, complex conjugate, or the double root) E is a finite sum of
x-exponentials (times powers of x for the double root); a function in each class is independent of the others on an
interval, so each class coefficient vanishes. The script
  engine      cross-checks the expansions against D computed from derivatives of explicit u (numerical, 60 digits);
  pl_real     planted 1: Theorem E's real case (#169 sec 5b) recovered through the same coefficient and unit-ideal code;
  pl_planar   planted 2: the planar analog of E (no u_rho/rho term) has a known solution on the branch R1' = 2 i k1 R1;
  pl_additive planted 3: the double root at k = 0 finds the additive family u = c x + g(rho) of #80 on its branch;
  cc_top      the top class z1^6 for complex k1: a1^2 (a1^2 + 4 k1^2 a0^2)(a1^2 + 5 k1^2 a0^2) = 0, five branches;
  cc_freq     the exponent classes of the conjugate pair: distinct for a != 0, merged by i - j for a = 0;
  cc_branch   each branch R1 = c e^(lam rho), lam^2 = -4 k1^2 or -5 k1^2: the z1^i coefficients are the unit ideal;
  cc_wronskian W_rho of the real pair (P, Q) is -4 Im(lam) |c|^2 e^(2 Re(lam) rho): zero for real lam (trig, lam = 0);
  dr_top      double root k != 0: x^6 z^6 coefficient b1^2 (b1^2 + 4 k^2 b0^2)(b1^2 + 5 k^2 b0^2), then 20 a1^2 c^4 k^4;
  dr_zero     double root k = 0: x^6 coefficient b1^6, then E = a1^2 ((a1^2 + 2 c^2)^2 - a2^2) (the additive family);
  singular    the unit ideals of cc_branch and dr_top again with Singular (char 0, std), independent of sympy.
Imported: sum_products (E_SYM, jet symbols, blocks, D_of, zero, XEXP_Q, bessel_R), det_classify (E_add_poly only as a
comparison target). Usage: sum_products_cc.py [--no-controls] [--mutate=NAME] [--only=a,b] [--logdir=DIR].
Exit 1 if a check fails or a control does not fire on its target only."""
import os
import shutil
import subprocess
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv
sys.argv = [_argv[0]]  # sum_products reads sys.argv at import
sys.path.insert(0, HERE)
import det_classify as dc  # noqa: E402  (E_add_poly only)
import sum_products as S  # noqa: E402
sys.argv = _argv

# name: (target check, what the mutation does)
MUTATIONS = {
    "s-xjet": ("engine", "double-root jet B1 = k x e^(kx) in place of (1 + k x) e^(kx)"),
    "s-plreal-coef": ("pl_real", "6 k1^2 a0^2 in place of 5 k1^2 a0^2 in the second factor of the z1^6 coefficient"),
    "s-plreal-planar": ("pl_real", "unit ideal of the coefficients of E, not E'' = E/(z2^2 b1^2): the planar family is in the variety"),
    "s-plplanar-iota": ("pl_planar", "the branch ideal built with the u_rho/rho term (cylindrical E) in place of the planar one"),
    "s-pladd-sign": ("pl_additive", "S = eps (R'^2 - 2 c^2) in place of eps (R'^2 + 2 c^2) for the known solution"),
    "s-cctop-coef": ("cc_top", "6 k1^2 a0^2 in place of 5 k1^2 a0^2 in the second factor"),
    "s-ccfreq-real": ("cc_freq", "the exponent of z1^i z2^j taken as i + j (k2 = k1: no imaginary part) in place of (i + j, i - j)"),
    "s-ccbranch-iota": ("cc_branch", "a2 = lam^2 a0 (the u_rho/rho term dropped) in place of lam^2 a0 + lam a0/rho"),
    "s-ccbranch-sat": ("cc_branch", "no saturation by lam k1"),
    "s-ccwr-lam": ("cc_wronskian", "the trig branch lam = +-2 k1 (no i) in place of +-2 i k1"),
    "s-drtop-coef": ("dr_top", "6 k^2 b0^2 in place of 5 k^2 b0^2 in the second factor of the z^6 x^6 coefficient"),
    "s-drtop-sat": ("dr_top", "no saturation by c a1 k"),
    "s-drzero-sign": ("dr_zero", "E = a1^2 ((a1^2 - 2 c^2)^2 - a2^2) expected in place of (a1^2 + 2 c^2)^2"),
    "s-singular-sat": ("singular", "the cc_branch ideals given to Singular without the saturation polynomial"),
}
DECLARED_SILENT = {}
RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
mp.mp.dps = 60

E = S.E_SYM
A0, A1, A2, B0, B1, B2, a0, a1, a2, b0, b1, b2, v = S.A0, S.A1, S.A2, S.B0, S.B1, S.B2, S.a0, S.a1, S.a2, S.b0, S.b1, S.b2, S.v
k1, k2, z1, z2, x, z, k, c, t, lam, io = sp.symbols("k1 k2 z1 z2 x z k c t lam io")
zero = S.zero


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# the engine: E on an x-side, coefficient classes, unit ideals
# ---------------------------------------------------------------------------------------------------------------
_CACHE = {}


def pair_poly():
    """E for (X1, X2) = (e^(k1 x), e^(k2 x)) as a polynomial in z1 = X1, z2 = X2 (k1, k2 symbols: real, or complex conjugate)."""
    if "pair" not in _CACHE:
        sub = {A0: z1, A1: k1 * z1, A2: k1**2 * z1, B0: z2, B1: k2 * z2, B2: k2**2 * z2}
        _CACHE["pair"] = sp.Poly(sp.expand(E.subs(sub, simultaneous=True)), z1, z2)
    return _CACHE["pair"]


def double_jets(kk, mut=False):
    b1jet = kk * x * z if mut else (1 + kk * x) * z
    return {A0: z, A1: kk * z, A2: kk**2 * z, B0: x * z, B1: b1jet, B2: (2 * kk + kk**2 * x) * z}


def double_poly(mutated=True):
    """E for (X1, X2) = (e^(kx), x e^(kx)) as a polynomial in z = e^(kx) and x."""
    mut = mutated and MUT == "s-xjet"
    key = ("double", mut)
    if key not in _CACHE:
        _CACHE[key] = sp.Poly(sp.expand(E.subs(double_jets(k, mut), simultaneous=True)), z, x)
    return _CACHE[key]


def zero_k_poly():
    """E for (X1, X2) = (1, x): the double root at k = 0, a polynomial in x."""
    if "k0" not in _CACHE:
        _CACHE["k0"] = sp.Poly(sp.expand(E.subs({A0: 1, A1: 0, A2: 0, B0: x, B1: 1, B2: 0}, simultaneous=True)), x)
    return _CACHE["k0"]


def merge_classes(coefs, freq):
    """coefs: {exponent key: polynomial}; freq: key -> hashable frequency. Sum of the coefficients in each frequency class."""
    out = {}
    for key_, cc in coefs.items():
        f = freq(key_)
        out[f] = out.get(f, 0) + cc
    return out


def is_unit(polys, gens):
    G = sp.groebner([sp.expand(p) for p in polys], *gens, order="grevlex")
    return G.exprs == [1], G


def singular_unit(polys, gens):
    """Singular over Q: std of the ideal, True if it is the unit ideal. Polynomials have integer coefficients."""
    sing = shutil.which("Singular") or "/usr/bin/Singular"
    ps = ", ".join(str(sp.expand(p)).replace("**", "^") for p in polys)
    prog = f"ring r = 0, ({','.join(str(g) for g in gens)}), dp;\nideal I = {ps};\nideal G = std(I);\nprint(size(G));\nprint(G[1]);\nquit;\n"
    res = subprocess.run([sing, "-q"], input=prog, capture_output=True, text=True, timeout=3600)
    out = [ln for ln in res.stdout.split() if ln]
    return len(out) >= 2 and out[0] == "1" and out[1] == "1", res.stdout.strip().replace("\n", " ")[:80]


# ---------------------------------------------------------------------------------------------------------------
# engine: cross-check against D from derivatives of explicit u
# ---------------------------------------------------------------------------------------------------------------
def direct_E(u, xs, rs):
    ux, ur = sp.diff(u, xs), sp.diff(u, rs)
    return 8 * S.D_of(*S.blocks(u, ux, ur, sp.diff(u, xs, 2), sp.diff(u, xs, rs), sp.diff(u, rs, 2) + ur / rs))


def jets_of(R, rs):
    return R, sp.diff(R, rs), sp.diff(R, rs, 2) + sp.diff(R, rs) / rs


def num(e, subs):
    return mp.mpmathify(sp.N(e.subs(subs), 60))


def c_engine():
    xs, rs = sp.symbols("xs rs", positive=True)
    pts = [(sp.Rational(2, 5), sp.Rational(3, 7)), (sp.Rational(-1, 3), sp.Rational(5, 4)), (sp.Rational(7, 10), sp.Rational(9, 5))]
    vv = sp.Rational(2, 5)
    worst = mp.mpf(0)
    # (i) double root, k = 3/7 (and k = 0)
    kk = sp.Rational(3, 7)
    R1, R2 = rs**3 + 2 * rs, rs**2 + 1 / rs
    u = sp.exp(kk * xs) * (R1 + xs * R2) + vv
    Ed = direct_E(u, xs, rs)
    Pd = double_poly()
    j1, j2 = jets_of(R1, rs), jets_of(R2, rs)
    jets = {a0: j1[0], a1: j1[1], a2: j1[2], b0: j2[0], b1: j2[1], b2: j2[2], v: vv, k: kk}
    for (xv, rv) in pts:
        eng = sum(cc.subs(jets).subs(rs, rv) * sp.exp(kk * xv) ** n * xv**m for (n, m), cc in Pd.terms())
        dr = Ed.subs({xs: xv, rs: rv})
        worst = max(worst, abs(num(eng - dr, {})) / abs(num(dr, {})))
    u0 = R1 + xs * R2 + vv
    E0 = direct_E(u0, xs, rs)
    P0 = zero_k_poly()
    for (xv, rv) in pts:
        eng = sum(cc.subs(jets).subs(rs, rv) * xv**m for (m,), cc in P0.terms())
        worst = max(worst, abs(num(eng - E0.subs({xs: xv, rs: rv}), {})) / abs(num(E0.subs({xs: xv, rs: rv}), {})))
    # (ii) conjugate pair, k1 = a + ib, u = e^(ax) (cos bx P + sin bx Q) + v, R1~ = (P - iQ)/2, R2~ = conj
    aa, bb = sp.Rational(1, 3), sp.Rational(3, 2)
    Pf, Qf = rs**2 + 1, rs**3 - rs
    uc = sp.exp(aa * xs) * (sp.cos(bb * xs) * Pf + sp.sin(bb * xs) * Qf) + vv
    Ec = direct_E(uc, xs, rs)
    Rt1, Rt2 = (Pf - sp.I * Qf) / 2, (Pf + sp.I * Qf) / 2
    jc1, jc2 = jets_of(Rt1, rs), jets_of(Rt2, rs)
    jets2 = {a0: jc1[0], a1: jc1[1], a2: jc1[2], b0: jc2[0], b1: jc2[1], b2: jc2[2], v: vv, k1: aa + sp.I * bb, k2: aa - sp.I * bb}
    Pp = pair_poly()
    for (xv, rv) in pts:
        Z1, Z2 = sp.exp((aa + sp.I * bb) * xv), sp.exp((aa - sp.I * bb) * xv)
        eng = sum(cc.subs(jets2).subs(rs, rv) * Z1**i * Z2**j for (i, j), cc in Pp.terms())
        worst = max(worst, abs(num(eng - Ec.subs({xs: xv, rs: rv}), {})) / abs(num(Ec.subs({xs: xv, rs: rv}), {})))
    check("engine", worst < mp.mpf(10) ** -40,
          f"E expanded on the x-jets (double root k = 3/7, the pair (1, x) at k = 0, conjugate pair a = 1/3, b = 3/2) against 8D from sympy derivatives of explicit u, "
          f"3 points each, 60 digits: largest relative difference {mp.nstr(worst, 3)} (needs < 1e-40)")


# ---------------------------------------------------------------------------------------------------------------
# planted 1: Theorem E's real case, through the same coefficient and unit-ideal code
# ---------------------------------------------------------------------------------------------------------------
def c_pl_real():
    Pg = pair_poly()
    top = Pg.coeff_monomial(z1**6)
    fac = a1**2 + (6 if MUT == "s-plreal-coef" else 5) * k1**2 * a0**2
    i_ok = zero(top - a1**2 * (a1**2 + 4 * k1**2 * a0**2) * fac)
    support_ok = all(i + j <= 6 for (i, j) in Pg.monoms())
    # frequency 6 k1 shared with z1^i z2^j iff 6 q = i q + j, q = k1/k2: needs 0 <= q <= 1 when (i, j) != (6, 0)
    freq_ok = all(i < 6 and sp.Rational(j, 6 - i) <= 1 for (i, j) in Pg.monoms() if (i, j) != (6, 0))
    # R1 = c1 (a0 = c1, a1 = a2 = 0): E = z2^2 b1^2 E''
    c1 = sp.Symbol("c1")
    sub = {a0: c1, a1: 0, a2: 0}
    coefs = {key_: sp.expand(cc.subs(sub)) for key_, cc in Pg.terms()}
    coefs = {key_: cc for key_, cc in coefs.items() if cc != 0}
    div_ok = all(sp.cancel(cc / b1**2).is_polynomial(b0, b1, b2, c1, k1, k2, v) for cc in coefs.values()) and all(j >= 2 for (i, j) in coefs)
    planar_ok = all(sp.expand(cc.subs(b1, 0)) == 0 for cc in coefs.values())  # E = 0 at b1 = 0: the planar family is in the variety
    Epp = {(i, j - 2): sp.expand(sp.cancel(cc / b1**2)) for (i, j), cc in coefs.items()}
    use = coefs if MUT == "s-plreal-planar" else Epp
    sat = t * c1 * k1 * k2 * (k1 - k2) * (1 if MUT == "s-plreal-planar" else b1) - 1
    if MUT == "s-plreal-planar":
        sat = t * c1 * k1 * k2 * (k1 - k2) - 1
    gens = (t, b0, b1, b2, c1, k1, k2, v)
    gen_ok, _ = is_unit(list(use.values()) + [sat], gens)
    mons = list(use)
    qs = sorted({sp.Rational(j2 - j, i - i2) for (i, j) in mons for (i2, j2) in mons if i != i2} - {sp.Integer(1)}, key=lambda q: (abs(q), q))
    qs = [q for q in qs if abs(q) >= 1]
    q_ok = qs == sorted(S.XEXP_Q, key=lambda q: (abs(q), q))
    res_ok, res_units = True, []
    for q in qs:
        cls = merge_classes(use, lambda ij, q=q: ij[0] * q + ij[1])
        cls = {f: sp.expand(cc.subs(k1, q * k2)) for f, cc in cls.items()}
        satq = t * c1 * k2 * (1 if MUT == "s-plreal-planar" else b1) - 1
        okq, _ = is_unit(list(cls.values()) + [satq], (t, b0, b1, b2, c1, k2, v))
        res_units.append(okq)
        res_ok &= okq
    check("pl_real", i_ok and support_ok and freq_ok and div_ok and planar_ok and gen_ok and q_ok and res_ok,
          f"Theorem E recovered on (e^(k1 x), e^(k2 x)): z1^6 coefficient = a1^2 (a1^2 + 4 k1^2 a0^2)(a1^2 + 5 k1^2 a0^2): {i_ok}; support i + j <= 6: {support_ok}; "
          f"6q = iq + j has no other solution with |q| >= 1, q != 1: {freq_ok}; R1 = c1 gives E = z2^2 b1^2 E'': {div_ok}, E = 0 at b1 = 0 (planar family, the planted solution): {planar_ok}; "
          f"{len(use)} coefficients with the saturation: unit ideal (generic frequencies): {gen_ok}; resonant ratios {[str(q) for q in qs]} (as in #169: {q_ok}), "
          f"merged classes unit: {res_units}")


# ---------------------------------------------------------------------------------------------------------------
# the complex pair: top class, branches
# ---------------------------------------------------------------------------------------------------------------
def c_cc_top():
    Pg = pair_poly()
    top = Pg.coeff_monomial(z1**6)
    s5 = 6 if MUT == "s-cctop-coef" else 5
    fact = a1**2 * (a1 - 2 * sp.I * k1 * a0) * (a1 + 2 * sp.I * k1 * a0) * (a1 - sp.I * sp.sqrt(s5) * k1 * a0) * (a1 + sp.I * sp.sqrt(s5) * k1 * a0)
    i_ok = zero(top - fact)
    i2_ok = zero(Pg.coeff_monomial(z2**6) - top.subs({a0: b0, a1: b1, k1: k2}))
    lam_roots = sp.solve(sp.Poly(sp.expand(top.subs({a0: 1})), a1).as_expr() / a1**2, a1)
    roots_ok = set(sp.simplify(r_) for r_ in lam_roots) == {2 * sp.I * k1, -2 * sp.I * k1, sp.I * sp.sqrt(5) * k1, -sp.I * sp.sqrt(5) * k1}
    check("cc_top", i_ok and i2_ok and roots_ok,
          f"z1^6 coefficient of E for complex k1 = a1^2 (a1 - 2i k1 a0)(a1 + 2i k1 a0)(a1 - i sqrt5 k1 a0)(a1 + i sqrt5 k1 a0): {i_ok}; z2^6 coefficient is the same with "
          f"(a0, a1, k1) -> (b0, b1, k2): {i2_ok}; the roots a1/a0 besides 0 are +-2i k1, +-i sqrt5 k1: {roots_ok}")


def c_cc_freq():
    Pg = pair_poly()
    mons = Pg.monoms()
    # k1 = a + ib, k2 = a - ib: i k1 + j k2 = (i + j) a + i (i - j) b
    freq = (lambda ij: ij[0] + ij[1]) if MUT == "s-ccfreq-real" else (lambda ij: (ij[0] + ij[1], ij[0] - ij[1]))
    # a != 0 and b != 0: the class of (i, j) is the pair (i + j, i - j)
    cls = merge_classes({m: 1 for m in mons}, lambda m: ("c", freq(m)))
    distinct = len(cls) == len(mons)
    top_alone = sum(1 for m in mons if freq(m) == freq((6, 0))) == 1
    # a = 0 (trigonometric): the class of (i, j) is i - j
    cls0 = {}
    for m in mons:
        cls0.setdefault(m[0] - m[1], []).append(m)
    top0 = cls0[6] == [(6, 0)]
    shared4 = sorted(cls0[4]) == [(4, 0), (5, 1)]
    # real and imaginary parts of i k1 + j k2 for k1 = a + ib, k2 = a - ib, with real a, b, i, j
    a_, b_, ii, jj = sp.symbols("a b ii jj", real=True)
    fr = ii * (a_ + sp.I * b_) + jj * (a_ - sp.I * b_)
    gen_ok = sp.simplify(sp.re(fr) - (ii + jj) * a_) == 0 and sp.simplify(sp.im(fr) - (ii - jj) * b_) == 0
    check("cc_freq", distinct and top_alone and top0 and shared4 and gen_ok,
          f"the {len(mons)} monomials z1^i z2^j of E (3 <= i + j <= 6): frequency i k1 + j k2 = (i + j) a + i (i - j) b, so for a != 0, b != 0 the classes are the pairs "
          f"(i + j, i - j): {len(cls)} classes, all distinct: {distinct}, the class of (6,0) alone: {top_alone}; for a = 0 the classes are i - j: the class 6 is (6,0) alone: {top0}, "
          f"the class 4 is (4,0) and (5,1): {shared4}; Re = (i + j) a and Im = (i - j) b: {gen_ok}")


def branch_polys(rel, planar):
    Pg = pair_poly()
    polys = []
    for i in range(0, 7):
        ci = Pg.coeff_monomial(z1**i)
        if ci == 0:
            continue
        e = sp.expand(ci.subs({a0: 1, a1: lam, a2: lam**2 + (0 if planar else lam * io)}))
        polys += [sp.expand(cc) for cc in sp.Poly(e, io).all_coeffs()]
    return polys


def c_cc_branch():
    planar = MUT == "s-ccbranch-iota"
    Pg = pair_poly()
    # each z1^i coefficient is homogeneous of degree i in (a0, a1, a2): a0 = 1 loses nothing (the factor (c e^(lam rho))^i is common)
    present = [i for i in range(7) if Pg.coeff_monomial(z1**i) != 0]
    homog = all(sp.Poly(Pg.coeff_monomial(z1**i), a0, a1, a2).is_homogeneous and sp.Poly(Pg.coeff_monomial(z1**i), a0, a1, a2).total_degree() == i for i in present)
    ok, lines = homog and present == [3, 4, 5, 6], []
    for s2 in (4, 5):
        rel = lam**2 + s2 * k1**2
        sat = [] if MUT == "s-ccbranch-sat" else [t * lam * k1 - 1]
        polys = branch_polys(rel, planar) + [rel] + sat
        unit, G = is_unit(polys, (t, lam, k1, v))
        ok &= unit
        lines.append(f"lam^2 = -{s2} k1^2: unit ideal {unit}" + ("" if unit else f" (basis {G.exprs})"))
    check("cc_branch", ok,
          f"z1^i coefficients present for i in {present}, each homogeneous of degree i in (a0, a1, a2): {homog}; "
          "branch R1 = c e^(lam rho), a0 = 1, a1 = lam, a2 = lam^2 + lam iota (iota = 1/rho): the coefficients of iota^m in the z1^i coefficients of E (i = 3..6) with the "
          "relation and t lam k1 - 1 in Q[t, lam, k1, v]: " + "; ".join(lines))


def c_cc_wronskian():
    r = sp.symbols("rho", real=True)
    cr, ci, lr, li = sp.symbols("c_r c_i l_r l_i", real=True)
    R1 = (cr + sp.I * ci) * sp.exp((lr + sp.I * li) * r)
    Pp, Qq = R1 + sp.conjugate(R1), sp.I * (R1 - sp.conjugate(R1))
    W = sp.simplify(sp.expand(Pp * sp.diff(Qq, r) - Qq * sp.diff(Pp, r)))
    w_ok = zero(W + 4 * li * (cr**2 + ci**2) * sp.exp(2 * lr * r))
    a_, b_ = sp.symbols("a b", real=True)
    kk = a_ + sp.I * b_
    mult = 1 if MUT == "s-ccwr-lam" else sp.I
    lams = [2 * mult * kk, -2 * mult * kk, mult * sp.sqrt(5) * kk, -mult * sp.sqrt(5) * kk]
    im_ok = all(sp.simplify(sp.im(sp.expand(l.subs(a_, 0)))) == 0 for l in lams)  # a = 0: every branch exponent is real
    im_a = [sp.simplify(sp.im(sp.expand(l))) for l in lams]
    lam0_ok = zero(W.subs({li: 0}))
    check("cc_wronskian", w_ok and im_ok and lam0_ok,
          f"R1 = c e^(lam rho), (P, Q) = (2 Re R1, -2 Im R1): W_rho = P Q' - Q P' = -4 Im(lam) |c|^2 e^(2 Re(lam) rho): {w_ok}; it is 0 for real lam: {lam0_ok}; "
          f"at a = 0 every branch exponent +-2i k1, +-i sqrt5 k1 is real (k1 = ib): {im_ok}; for a != 0 the imaginary parts are {[str(i) for i in im_a]} (a times a nonzero constant), so W_rho != 0 there")


# ---------------------------------------------------------------------------------------------------------------
# the double root
# ---------------------------------------------------------------------------------------------------------------
def c_dr_top():
    Pd = double_poly()
    mons = Pd.monoms()
    top = Pd.coeff_monomial(z**6 * x**6)
    s5 = 6 if MUT == "s-drtop-coef" else 5
    i_ok = zero(top - b1**2 * (b1**2 + 4 * k**2 * b0**2) * (b1**2 + s5 * k**2 * b0**2))
    supp_ok = all(m <= n <= 6 for (n, m) in mons) and (6, 6) in mons and len(mons) == 22
    # R2 = c constant (b0 = c, b1 = b2 = 0): all coefficients, and the (6, 4) one
    cc_ = {key_: sp.factor(sp.expand(cf.subs({b0: c, b1: 0, b2: 0}))) for key_, cf in Pd.terms()}
    c64_ok = zero(cc_[(6, 4)] - 20 * a1**2 * c**4 * k**4)
    sat = [] if MUT == "s-drtop-sat" else [t * c * a1 * k - 1]
    unit, G = is_unit([sp.expand(p) for p in cc_.values() if p != 0] + sat, (t, a0, a1, a2, c, v, k))
    check("dr_top", i_ok and supp_ok and c64_ok and unit,
          f"E on (e^(kx), x e^(kx)): the z^6 x^6 coefficient = b1^2 (b1^2 + 4 k^2 b0^2)(b1^2 + 5 k^2 b0^2): {i_ok}; support z^n x^m with m <= n <= 6, {len(mons)} monomials: {supp_ok}; "
          f"with R2 = c constant the z^6 x^4 coefficient is 20 a1^2 c^4 k^4: {c64_ok}; all {sum(1 for p in cc_.values() if p != 0)} coefficients with t c a1 k - 1 generate the unit ideal "
          f"in Q[t, a0, a1, a2, c, v, k]: {unit}" + ("" if unit else f" (basis {G.exprs})"))


def c_dr_zero():
    P0 = zero_k_poly()
    mons = sorted(m[0] for m in P0.monoms())
    top = P0.coeff_monomial(x**6)
    top_ok = zero(top - b1**6) and mons[-1] == 6
    Ec = sp.expand(sum(cf.subs({b0: c, b1: 0, b2: 0}) * x**m for (m,), cf in P0.terms()))
    sgn = -2 if MUT == "s-drzero-sign" else 2
    want = a1**2 * ((a1**2 + sgn * c**2) ** 2 - a2**2)
    rem_ok = zero(Ec - want)
    comp2_ok = zero(Ec - 4 * a1**2 * dc.E_add_poly(c * x + v, c, 0, a0, a1, a2))
    # a2 = eps (a1^2 + 2 c^2), eps = +-1: the ODE g'' + g'/rho = eps (g'^2 + 2 c^2) of bessel_closure.md (#162)
    fact_ok = zero(Ec - a1**2 * (a1**2 - a2 + 2 * c**2) * (a1**2 + a2 + 2 * c**2))
    check("dr_zero", top_ok and rem_ok and comp2_ok and fact_ok,
          f"E on (1, x): degree {mons[-1]} in x, x^6 coefficient = b1^6: {top_ok}; with R2 = c, b1 = b2 = 0 only x^0 survives and E = a1^2 ((a1^2 + 2c^2)^2 - a2^2) "
          f"= a1^2 (a1^2 - a2 + 2c^2)(a1^2 + a2 + 2c^2): {rem_ok and fact_ok}; E = 4 a1^2 E_add(c x + v, c, 0, a0, a1, a2) with det_classify.E_add_poly: {comp2_ok}; "
          f"so a2 = eps (a1^2 + 2 c^2), eps = +-1, the ODE of #162")


# ---------------------------------------------------------------------------------------------------------------
# planted 2 and 3
# ---------------------------------------------------------------------------------------------------------------
def c_pl_planar():
    # exact: the planar D (Q = -u_yy/2, no u_y/y term) of u = c e^(k (x + 2 i y)) is 0, the cylindrical one is not
    xs, ys, kk, cc_ = sp.symbols("xs ys kk cc_")
    u = cc_ * sp.exp(kk * (xs + 2 * sp.I * ys))
    ux, uy = sp.diff(u, xs), sp.diff(u, ys)
    Dp = S.D_of(*S.blocks(u, ux, uy, sp.diff(u, xs, 2), sp.diff(u, xs, ys), sp.diff(u, ys, 2)))
    Dc = S.D_of(*S.blocks(u, ux, uy, sp.diff(u, xs, 2), sp.diff(u, xs, ys), sp.diff(u, ys, 2) + uy / ys))
    ex_ok = zero(sp.simplify(Dp))
    cyl_ok = not zero(sp.simplify(Dc))
    # engine: the branch ideal of the planar system
    res, lines = {}, []
    for s2 in (4, 5):
        rel = lam**2 + s2 * k1**2
        cyl = MUT == "s-plplanar-iota"
        polys = branch_polys(rel, planar=not cyl) + [rel, t * lam * k1 - 1]
        unit, G = is_unit(polys, (t, lam, k1, v))
        res[s2] = (unit, G)
        lines.append(f"lam^2 = -{s2} k1^2: " + ("unit ideal" if unit else f"basis {G.exprs}"))
    found = (not res[4][0]) and res[4][1].contains(v) and res[4][1].contains(lam**2 + 4 * k1**2) and res[5][0]
    # the planted jets (v = 0, lam = 2 i k1) are a zero of every coefficient of the planar system
    pl = [sp.expand(p.subs({lam: 2 * sp.I * k1, v: 0})) for p in branch_polys(lam**2 + 4 * k1**2, planar=True)]
    zero_ok = all(p == 0 for p in pl)
    check("pl_planar", ex_ok and cyl_ok and found and zero_ok,
          f"planted system: E with the u_rho/rho term removed (planar), known solution u = c e^(k (x + 2 i rho)) with v = 0 (R1' = 2 i k1 R1): exact D_planar = 0: {ex_ok}; "
          f"D with the 1/rho term is nonzero: {cyl_ok}; the engine on the same branches (one complex product, z1^i, i = 3..6): " + "; ".join(lines) +
          f"; found: ideal contains v and lam^2 + 4 k1^2 on the branch 2 i k1 and is the unit ideal on i sqrt5 k1: {found}; the planted jets are a common zero: {zero_ok}")


def c_pl_additive():
    # engine at k = 0 (done in dr_zero) gives a2 = eps (a1^2 + 2 c^2); the known solution R = -eps ln psi, psi'' + psi'/rho + 2 c^2 psi = 0
    rho, cs = sp.symbols("rho c", positive=True)
    psi = sp.Function("psi")(rho)
    ok_exact = True
    for e in (1, -1):
        R = -e * sp.log(psi)
        R1p = sp.diff(R, rho)
        Sv = sp.diff(R, rho, 2) + R1p / rho
        Sv = Sv.subs(sp.Derivative(psi, (rho, 2)), -sp.Derivative(psi, rho) / rho - 2 * cs**2 * psi)
        sg = -2 if MUT == "s-pladd-sign" else 2
        res = sp.simplify(Sv - e * (R1p**2 + sg * cs**2))
        ok_exact &= res == 0
    # numerical Bessel members at 60 digits: E of the engine vanishes along u = c x + R(rho), and W_rho = -c R' != 0
    worst, wr_ok = mp.mpf(0), True
    Ec = sp.expand(sum(cf.subs({b0: c, b1: 0, b2: 0}) * x**m for (m,), cf in zero_k_poly().terms()))
    for (cv, e) in S.BESSEL_CASES:
        R = S.bessel_R(cv, e)
        R1p = sp.diff(R, S.rho_s)
        Sv = sp.diff(R, S.rho_s, 2) + R1p / S.rho_s
        f = sp.lambdify(S.rho_s, [R, R1p, Sv], "mpmath")
        for zz in (mp.mpf(1) / 2, mp.mpf(9) / 10, mp.mpf(3) / 2):
            rv = zz / (mp.sqrt(2) * mp.mpf(cv.p) / cv.q)
            r0, r1, r2 = f(rv)
            val = Ec.subs({a0: sp.Float(r0, 60), a1: sp.Float(r1, 60), a2: sp.Float(r2, 60), c: sp.Rational(cv.p, cv.q), x: 0, v: 0})
            worst = max(worst, abs(mp.mpmathify(sp.N(val, 60))) / (abs(mp.mpf(r1)) ** 2 * (abs(mp.mpf(r1)) ** 4 + 1)))
            wr_ok &= abs(r1) > 0
    check("pl_additive", ok_exact and worst < mp.mpf(10) ** -40 and wr_ok,
          f"planted known solution on the branch b1 = 0 (R2 = c): u = c x + R(rho) with R = -eps ln psi, psi'' + psi'/rho + 2c^2 psi = 0: S = eps (R'^2 + 2 c^2) exactly "
          f"for eps = +-1: {ok_exact}; the engine's E (k = 0, R2 = c) on Bessel members c in {{3/10, 1/2, 1, 3/2, 2}}, eps = +-1, 3 points each, 60 digits: largest scaled residual "
          f"{mp.nstr(worst, 3)} (needs < 1e-40); R' != 0 there so W_rho = -c R' != 0: {wr_ok}")


def c_singular():
    res, lines = True, []
    for s2, polys in zip((4, 5), branch_ideals_plain()):
        use = polys[:-1] if MUT == "s-singular-sat" else polys
        unit, out = singular_unit(use, (t, lam, k1, v))
        res &= unit
        lines.append(f"cc_branch lam^2 = -{s2} k1^2: std = 1: {unit}" + ("" if unit else f" ({out})"))
    unit, out = singular_unit(dr_ideal_plain(), (t, a0, a1, a2, c, v, k))
    res &= unit
    lines.append(f"dr_top: std = 1: {unit}" + ("" if unit else f" ({out})"))
    check("singular", res, "Singular 4.4.1 over Q, std of the ideals of cc_branch and dr_top: " + "; ".join(lines))


def branch_ideals_plain():
    """The two branch ideals of cc_branch, built without any mutation (the Singular check is independent of the others' controls)."""
    out = []
    for s2 in (4, 5):
        rel = lam**2 + s2 * k1**2
        out.append(branch_polys(rel, False) + [rel, t * lam * k1 - 1])
    return out


def dr_ideal_plain():
    cc_ = [sp.expand(cf.subs({b0: c, b1: 0, b2: 0})) for _, cf in double_poly(mutated=False).terms()]
    return [p for p in cc_ if p != 0] + [t * c * a1 * k - 1]


CHECKS = [("engine", c_engine), ("pl_real", c_pl_real), ("pl_planar", c_pl_planar), ("pl_additive", c_pl_additive), ("cc_top", c_cc_top),
          ("cc_freq", c_cc_freq), ("cc_branch", c_cc_branch), ("cc_wronskian", c_cc_wronskian), ("dr_top", c_dr_top), ("dr_zero", c_dr_zero),
          ("singular", c_singular)]


def wanted(name):
    return ONLY is None or name in ONLY


def verdict():
    ok = {n: s_ for n, s_ in RESULTS}
    allv = lambda *ns: all(ok.get(n, False) for n in ns)  # noqa: E731
    print("\nverdicts:")
    print("  planted (Theorem E real case recovered; planar analog branch solution found; additive family found at k = 0): "
          + ("found" if allv("pl_real", "pl_planar", "pl_additive") else "NOT established"))
    print("  complex exponents, a != 0: " + ("no solution (top class forces R1 = c e^(lam rho), lam in {0, +-2i k1, +-i sqrt5 k1}; lam = 0 has W_rho = 0, "
          "the other four give the unit ideal)" if allv("engine", "cc_top", "cc_freq", "cc_branch", "cc_wronskian") else "NOT established"))
    print("  trigonometric (a = 0): " + ("no solution (every branch exponent is real, so W_rho = 0)" if allv("cc_top", "cc_freq", "cc_wronskian") else "NOT established"))
    print("  double root k != 0: " + ("no solution (b1 = 0 from the z^6 x^6 class, then z^6 x^4 = 20 a1^2 c^4 k^4 != 0)" if allv("engine", "dr_top") else "NOT established"))
    print("  double root k = 0: " + ("R2 = c constant (x^6 coefficient b1^6), E = a1^2((a1^2 + 2c^2)^2 - a2^2): exactly the additive family of #80, 1 in V_R, "
          "closure fails on every member (#162)" if allv("engine", "dr_zero", "pl_additive") else "NOT established"))
    print("  independent confirmation of the unit ideals by Singular: " + ("std = 1 in each" if allv("singular") else "NOT established"))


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
        print(f"controls: {'all fired on their target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
