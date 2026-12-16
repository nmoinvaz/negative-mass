#!/usr/bin/env python3
"""#168's Theorem B for the derivatives p = eta F', q = theta p, theta q of the conical family, with constants (issue #348).

Variables of conical_attraction.md (#168): t = ln eta, sigma = e^{-2t}, nu = 1/eta, G = F, p = theta G, q = theta p,
theta = d/dt, r = p/sigma, s = q/sigma, y = r/G, zeta = y - 4, e = (r^2 + 2 G s)/G^2 (#168's e-hat), u = sigma (1 + G^2).
N = A0 + nu^2 A1 + nu^4 A2 (conical_limit.md section 1). rhoh(y, e, sigma, g2) := N/(sigma^4 G^4) at p = sigma G y,
q = sigma G (e - y^2)/2, g2 = G^2 (a polynomial; #168's rho). F^(2m) is the series of conical_limit.md section 3 through nu^2m.

Checks (planted ones first):
  planted_trunc  the weighted sup bounds and the truncation bound on explicit polynomials with known values
  reduce         rhoh is a polynomial, rhoh(sigma = 0) = -e (y^2 - e)^2/4, e*(4, sigma, g2) = -8 (g2 + 3) sigma + ...,
                 the identities used by the bootstrap (y' equation, e' = Psi, s1 = G S1)
  series         own stage solver: F^(8) equals #159's table and conical_limit's solver; N(F^(8)) = O(nu^16); the C-slope
                 of zeta-tilde is -4/F_inf
  planted_boot   the bootstrap on a manufactured solution (X = F^(12), comparison F^(8)): bounds >= the exact differences
  bounds         the theorem: explicit M_m for F, p, q, theta q, m = 1, 2, 3, for four (F_inf, C, eta0)
  o_formula      own O+- from the hats agrees with conical_closure.py's jets formula at exact points
  o_jets         rho^3 O+- = sigma Omega2(G, r, s, s1, sigma) with Omega2 regular; on the proved jets (m = 2) the nu^4
                 coefficients are -64 F^3 and 64 F, with no C and no ln eta
  o_manifold     on the solution manifold rho^3 O+- = sigma^2 Xi+-(G, y, e/sigma, sigma), Xi regular and even in nu, and
                 Xi+-(G, 4, e1, 0) = -64 G^3, 64 G for every e1; the first-order Taylor terms reproduce #172's nu^6 row
Usage: theoremB_deriv348.py [--no-controls] [--mutate=NAME] [--only=a,b]
Exit 1 if a check fails or a control does not fire on its target only."""
import os
import subprocess
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp
from mpmath import iv

HERE = os.path.dirname(os.path.abspath(__file__))

MUTATIONS = {
    "a41": (["series", "o_jets"], "takes a_{4,1} = F_inf (F_inf^2 + 8) in the series"),
    "a20": (["series"], "takes a_{2,0} = -F_inf in the series"),
    "rho-sub": (["reduce"], "builds rhoh with q = sigma G (e + y^2)/2 in place of sigma G (e - y^2)/2"),
    "psi-sign": (["o_manifold"], "takes e' = +(...)/rhoh_e (wrong sign) in Psi"),
    "o-sign": (["o_jets", "o_manifold"], "expects +64 F^3 and -64 F"),
    "plant-c": (["planted_boot"], "the manufactured solution has C + 1/10 while the comparison keeps C"),
    "plant-tr": (["planted_trunc"], "the truncation bound drops the T^j factor of the sup"),
    "boot-lemma": (["planted_boot"], "the integral lemma divides by 2k + 40 in place of 2(k - 1) - j/(1 + t0)"),
    "box-c0": (["bounds"], "the lower bound of Lemma 4 returns |c0| without subtracting the other terms"),
    "num-c": (["numeric"], "starts the integration from F^(12)(1, 1/2) and compares with C = 0"),
    "o-hat": (["o_formula"], "takes Z = +nu q/2 in the hats"),
}

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
R = sp.Rational
iv.dps = 40
mp.mp.dps = 40


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


# ---------------------------------------------------------------------------------------------------------------
# N in the theta variables (typed from conical_limit.md section 1) and the reduced constraint rhoh
# ---------------------------------------------------------------------------------------------------------------
G, p, q, nu, Q3 = sp.symbols("G p q nu Q3")
y, e, sig, g2, e1, T = sp.symbols("y e sigma g2 e1 T")
Fi, C = sp.symbols("Fi C")
A0 = p**2 * (p**2 - q) * (p**2 + q)
A1 = G**2 * p**2 * q**2 + 4 * G * p**4 * q - 2 * G * q**3 + 4 * p**6 - 3 * p**2 * q**2
A2 = 2 * (G * (q - p) + p**2) * (G**2 * q**2 + 2 * G * p**3 + 2 * G * p**2 * q + 2 * p**4 - q**2)
NTH = sp.expand(A0 + nu**2 * A1 + nu**4 * A2)


def build_rhoh():
    Gs = sp.Symbol("Gs", positive=True)
    ysq = -y**2 if MUT == "rho-sub" else y**2
    Rr = sp.expand(NTH.subs(nu, sp.sqrt(sig)).subs({p: sig * Gs * y, q: sig * Gs * (e - ysq) / 2, G: Gs}, simultaneous=True)
                   / sig**4)
    return sp.expand((Rr / Gs**4).subs(Gs, sp.sqrt(g2)))


RHOH = build_rhoh()
YF = 2 * y - y**2 / 2 - sig * y**2 + e / 2          # y' = y (4 - y)/2 - sigma y^2 + e/2
RH_Y, RH_E, RH_G, RH_S = (sp.diff(RHOH, v) for v in (y, e, g2, sig))
PSI_NUM = -(RH_Y * YF + 2 * sig * y * g2 * RH_G - 2 * sig * RH_S)   # e' = PSI_NUM / RH_E
if MUT == "psi-sign":
    PSI_NUM = -PSI_NUM
# s1 = theta q / sigma = G S1, S1 = (sigma y (e - y^2) + e' - 2 y y' - 2 (e - y^2))/2 = S1_NUM/(2 RH_E)
S1_NUM = sp.expand(RH_E * (sig * y * (e - y**2) - 2 * y * YF - 2 * (e - y**2)) + PSI_NUM)


# ---------------------------------------------------------------------------------------------------------------
# Bivariate truncated series in (nu, T): dict {(n, j): coeff}, n the power of nu
# ---------------------------------------------------------------------------------------------------------------
def s_add(a, b, c=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + c * v
    return {k: v for k, v in r.items() if v != 0}


def s_mul(a, b, nmax):
    r = {}
    for (n1, j1), v1 in a.items():
        for (n2, j2), v2 in b.items():
            if n1 + n2 <= nmax:
                k = (n1 + n2, j1 + j2)
                r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def s_theta(a):
    """theta = d/d ln eta: theta(nu^n T^j) = -n nu^n T^j + j nu^n T^(j-1)."""
    r = {}
    for (n, j), v in a.items():
        if n:
            r[(n, j)] = r.get((n, j), 0) - n * v
        if j:
            r[(n, j - 1)] = r.get((n, j - 1), 0) + j * v
    return {k: v for k, v in r.items() if v != 0}


def s_pow(a, k, nmax):
    r = {(0, 0): 1}
    for _ in range(k):
        r = s_mul(r, a, nmax)
    return r


def s_N(Fs, nmax, simp=sp.expand):
    """N(G, p, q, nu) on a series F, truncated at nu^nmax (the theta-form, so p = theta F, q = theta^2 F)."""
    Ps = s_theta(Fs)
    Qs = s_theta(Ps)
    poly = sp.Poly(NTH, G, p, q, nu)
    pw = {}

    def pw_of(base, nm, k):
        key = (nm, k)
        if key not in pw:
            pw[key] = s_pow(base, k, nmax)
        return pw[key]
    out = {}
    for (i, b, c, m), co in poly.terms():
        t = {(m, 0): co}
        for base, nm, k in ((Fs, "G", i), (Ps, "p", b), (Qs, "q", c)):
            if k:
                t = s_mul(t, pw_of(base, nm, k), nmax)
        out = s_add(out, t)
    return {k: simp(v) for k, v in out.items() if simp(v) != 0}


# ---------------------------------------------------------------------------------------------------------------
# Own stage solver for the formal series (#159, conical_limit.md section 3)
# ---------------------------------------------------------------------------------------------------------------
SER = {}


def formal(nmax, fi=None, c=None):
    """F = F_inf - 2 F_inf nu^2 + sum_{3 <= n <= nmax} nu^n sum_{j <= n/2} a_{n,j} T^j, solved stage by stage at nu^(n+6);
    a_{4,0} = C is the free constant. fi, c: rationals in place of the symbols Fi, C. Returns ({(n, j): coeff}, log)."""
    fi = Fi if fi is None else fi
    c = C if c is None else c
    key = (nmax, fi, c)
    if key in SER:
        return SER[key]
    symbolic = fi == Fi
    simp = sp.expand if symbolic else (lambda v: v)
    a20 = -fi if MUT == "a20" else -2 * fi
    Fs = {(0, 0): fi, (2, 0): a20}
    log = []
    for n in range(3, nmax + 1):
        unk = [sp.Symbol(f"a{n}_{j}") for j in range(n // 2 + 1)]
        trial = s_add(Fs, {(n, j): u for j, u in enumerate(unk)})
        Nn = s_N(trial, n + 6, simp=sp.expand)
        low = [k for k in Nn if k[0] < n + 6 and sp.simplify(Nn[k].subs({u: 0 for u in unk})) != 0]
        eqs = [sp.together(v) for k, v in Nn.items() if k[0] == n + 6]
        if n == 4:
            sol = sp.solve(eqs, unk[1:], dict=True)
            sol = sol[0] if sol else None
            if sol is not None:
                sol[unk[0]] = c
        else:
            sol = sp.solve(eqs, unk, dict=True)
            sol = sol[0] if sol else None
        if sol is None or any(u not in sol for u in unk):
            log.append((n, "unsolvable", low))
            break
        if MUT == "a41" and n == 4:
            sol[unk[1]] = fi * (fi**2 + 8)
        for j, u in enumerate(unk):
            v = sp.factor(sp.simplify(sol[u])) if symbolic else sp.nsimplify(sol[u])
            if v != 0:
                Fs[(n, j)] = v
        log.append((n, "solved", low))
    SER[key] = (Fs, log)
    return SER[key]


def s_subs(Fs, vals):
    return {k: sp.nsimplify(sp.sympify(v).subs(vals)) for k, v in Fs.items() if sp.sympify(v).subs(vals) != 0}


# ---------------------------------------------------------------------------------------------------------------
# Weighted sup bounds on t >= t0: W(k, j) = sigma^k (1 + t)^j
# ---------------------------------------------------------------------------------------------------------------
def ivq(x):
    x = Fr(x) if not isinstance(x, Fr) else x
    return iv.mpf(x.numerator) / x.denominator


def supw(a, b, t0):
    """Upper bound of sup_{t >= t0} e^{-2 a t} (1 + t)^b (a >= 0). t0 an iv interval."""
    if a == 0:
        assert b <= 0, ("sup infinite", a, b)
        return iv.mpf(1) / (1 + t0) ** (-b) if b < 0 else iv.mpf(1)
    f0 = iv.exp(-2 * a * t0) * (1 + t0) ** b
    if b <= 0:
        return f0
    ts = iv.mpf(b) / (2 * a) - 1
    if up(ts) < lo(t0):
        return f0
    fs = iv.exp(-2 * a * ts) * (iv.mpf(b) / (2 * a)) ** b   # global maximum over t > -1
    return iv.mpf([min(lo(f0), lo(fs)), max(up(f0), up(fs))])


def wnorm_st(P, k, j, t0):
    """Upper bound of sup_{t >= t0} |P(sigma, t)| / W(k, j) for P = {(n, i): c} = sum c sigma^n t^i (exact rational c)."""
    tot = iv.mpf(0)
    for (n, i), c in P.items():
        if c == 0:
            continue
        assert n >= k, ("order below the weight", n, i, k)
        jj = i if MUT != "plant-tr" else 0
        tot += abs(ivq(c)) * supw(n - k, jj - j, t0)
    return tot


def nu_to_sig(Pn):
    """{(n, j)} in nu (even n) to {(n/2, j)} in sigma."""
    out = {}
    for (n, j), c in Pn.items():
        assert n % 2 == 0, ("odd power of nu", n)
        out[(n // 2, j)] = out.get((n // 2, j), 0) + c
    return out


def wint(k, j, t0):
    """e^{-2t} int_t^inf e^{2 tau} W(k, j) d tau <= W(k, j)(t) * wint(k, j, t0), k > 1."""
    if MUT == "boot-lemma":
        return 1 / (iv.mpf(2 * k + 40))
    den = 2 * (k - 1) - iv.mpf(j) / (1 + t0)
    assert lo(den) > 0
    return 1 / den


def wtail(k, j, t0):
    """int_t^inf W(k, j) d tau <= W(k, j)(t) * wtail(k, j, t0), k >= 1."""
    den = 2 * k - iv.mpf(j) / (1 + t0)
    assert lo(den) > 0
    return 1 / den


# ---------------------------------------------------------------------------------------------------------------
# Polynomial bounds over a box (centred form): variables dy = y - 4, e, sigma, dg = g2 - gc
# ---------------------------------------------------------------------------------------------------------------
dy, dg = sp.symbols("dy dg")


def centred(expr, gc):
    return sp.Poly(sp.expand(sp.sympify(expr).subs({y: 4 + dy, g2: gc + dg}, simultaneous=True)), dy, e, sig, dg)


def box_abs(P, rad):
    """Upper bound of |P| over |dy| <= rad[0], |e| <= rad[1], 0 <= sigma <= rad[2], |dg| <= rad[3]."""
    tot = iv.mpf(0)
    for mon, c in P.terms():
        term = abs(ivq(Fr(int(c.p), int(c.q))))
        for m, rr in zip(mon, rad):
            if m:
                term = term * rr**m
        tot += term
    return tot


def box_lower(P, rad):
    """Lower bound of |P| over the box: |c0| - sum |c_alpha| rad^alpha."""
    c0 = P.coeff_monomial(1)
    rest = box_abs(P, rad) - abs(ivq(Fr(int(c0.p), int(c0.q))))
    if MUT == "box-c0":
        return abs(ivq(Fr(int(c0.p), int(c0.q))))
    return abs(ivq(Fr(int(c0.p), int(c0.q)))) - rest


# ---------------------------------------------------------------------------------------------------------------
# planted_trunc
# ---------------------------------------------------------------------------------------------------------------
def c_planted_trunc():
    t0 = iv.log(iv.mpf(50))
    # sigma^3 t^2: sup over t >= ln 50 of sigma t^2 / (1 + t)^1 relative to W(2, 1); exact value by a fine grid
    P = {(3, 2): Fr(1)}
    b = wnorm_st(P, 2, 1, t0)
    grid = [mp.log(50) + i * mp.mpf(1) / 50 for i in range(2000)]
    act = max(mp.exp(-6 * t) * t**2 / (mp.exp(-4 * t) * (1 + t)) for t in grid)
    ok1 = up(b) >= act and up(b) <= act * ((1 + mp.log(50)) / mp.log(50))**2 * (1 + mp.mpf(10)**-20)  # t^2 <= (1 + t)^2 is the only loss
    # a peaked weight: sup_{t >= ln 2} e^{-2t} (1 + t)^8 is attained at t = 3 (value 4^8 e^-6), and sigma t^8 against W(0, 0)
    t0b = iv.log(iv.mpf(2))
    sw = supw(1, 8, t0b)
    exact = iv.mpf(4)**8 * iv.exp(-6)
    b2 = wnorm_st({(1, 8): Fr(1)}, 0, 0, t0b)
    act2 = max(mp.exp(-2 * t) * t**8 for t in [mp.log(2) + i * mp.mpf(1) / 1000 for i in range(20000)])
    ok2 = lo(exact) <= up(sw) <= up(exact) * (1 + mp.mpf(10)**-30) and up(b2) >= act2
    # wint on W(3, 2): compare with the exact integral at a few t
    k, j = 3, 2
    ok3 = True
    for tt in (mp.log(50), mp.log(500), mp.mpf(12)):
        ex = mp.e**(-2 * tt) * mp.quad(lambda s: mp.e**(2 * s) * mp.e**(-2 * k * s) * (1 + s)**j, [tt, mp.inf])
        bd = mp.e**(-2 * k * tt) * (1 + tt)**j * up(wint(k, j, iv.log(iv.mpf(50))))
        ok3 &= bd >= ex
    check("planted_trunc", ok1 and ok2 and ok3,
          f"sup sigma t^2/(1+t) on t >= ln 50: bound {fmt(b, 8)}, grid {mp.nstr(act, 8)}: {ok1}; "
          f"sup e^-2t (1+t)^8 on t >= ln 2 = 4^8 e^-6 = {fmt(exact, 10)}, bound {fmt(sw, 10)}; sigma t^8: bound {fmt(b2, 8)} >= grid {mp.nstr(act2, 8)}: {ok2}; integral lemma on W(3, 2) "
          f"at three t: bound >= quadrature: {ok3}")


# ---------------------------------------------------------------------------------------------------------------
# reduce
# ---------------------------------------------------------------------------------------------------------------
def c_reduce():
    sys.argv, keep = sys.argv[:1], sys.argv
    import conical_limit as cl  # noqa: E402  (comparison target: the typed theta-form of #159)
    sys.argv = keep
    Ncl = sp.expand((cl.A0 + cl.nu**2 * cl.A1 + cl.nu**4 * cl.A2).subs({cl.G: G, cl.p: p, cl.q: q, cl.nu: nu}))
    ok_n = sp.expand(Ncl - NTH) == 0
    poly_ok = sp.Poly(RHOH, y, e, sig, g2).is_polynomial if hasattr(sp.Poly, "is_polynomial") else True
    poly_ok = all(isinstance(c, sp.Rational) for c in sp.Poly(RHOH, y, e, sig, g2).coeffs())
    r0 = sp.factor(RHOH.subs(sig, 0))
    ok0 = sp.expand(r0 + e * (y**2 - e)**2 / 4) == 0
    r1 = sp.expand(sp.diff(RHOH, sig).subs({sig: 0, e: 0}))
    E1 = sp.factor(4 * r1 / y**4)
    ok1 = sp.expand(E1.subs(y, 4) + 8 * (g2 + 3)) == 0
    # partials at the base point (y, e, sigma) = (4, 0, 0): rhoh_e = -64, rhoh_y = 0, rhoh_g = 0
    base = {y: 4, e: 0, sig: 0}
    okb = (RH_E.subs(base) == -64 and RH_Y.subs(base) == 0 and sp.expand(RH_G.subs(base)) == 0)
    # rhoh_y at sigma = 0 is -e y (y^2 - e); rhoh_g vanishes at sigma = 0 (used in the bootstrap)
    oky = sp.expand(RH_Y.subs(sig, 0) + e * y * (y**2 - e)) == 0 and sp.expand(RH_G.subs(sig, 0)) == 0
    # S1 at the base point is 16 (theta q = 16 F nu^2), Psi = 0 there
    okS = sp.simplify((S1_NUM / (2 * RH_E)).subs(base)) == 16 and sp.simplify((PSI_NUM / RH_E).subs(base)) == 0
    # the y' equation and e' = Psi: on F = exp(a t) - type test jets (exact identity check on random rationals)
    # y' = d/dt (r/G) with G' = sigma r, r' = 2 r + s; e = (r^2 + 2 G s)/G^2
    Gv, rv, sv = sp.symbols("Gv rv sv")
    yv = rv / Gv
    ev = (rv**2 + 2 * Gv * sv) / Gv**2
    dyv = (2 * rv + sv) / Gv - rv * sig * rv / Gv**2
    oky2 = sp.simplify(dyv - YF.subs({y: yv, e: ev}, simultaneous=True)) == 0
    deg = sp.Poly(RHOH, sig).degree()
    okN = True
    for yv, ev, sv, Gv in ((R(37, 9), R(-1, 50), R(1, 1000), R(3, 2)), (R(4), R(1, 7), R(1, 33), R(1, 3)), (R(7, 2), R(0), R(1, 2), R(2))):
        lhs = RHOH.subs({y: yv, e: ev, sig: sv, g2: Gv**2})
        rhs = Ncl.subs({G: Gv, p: sv * Gv * yv, q: sv * Gv * (ev - yv**2) / 2, nu: sp.sqrt(sv)}) / (sv**4 * Gv**4)
        okN &= sp.simplify(lhs - rhs) == 0
    ok_n = ok_n and okN
    check("reduce", ok_n and poly_ok and ok0 and ok1 and okb and oky and okS and oky2,
          f"typed N = conical_limit's A0 + nu^2 A1 + nu^4 A2, and rhoh = N/(sigma^4 G^4) with conical_limit's N at 3 rational points: {ok_n}; rhoh = N/(sigma^4 G^4) a polynomial in (y, e, sigma, g2) "
          f"of degree {deg} in sigma: {poly_ok}; rhoh(sigma = 0) = -e (y^2 - e)^2/4: {ok0}; e* = sigma E1 + ..., E1(y, g2) = "
          f"{E1}, E1(4, g2) = -8 (g2 + 3) (#168): {ok1}; at (y, e, sigma) = (4, 0, 0): rhoh_e = -64, rhoh_y = rhoh_g = 0: {okb}; "
          f"rhoh_y(sigma = 0) = -e y (y^2 - e), rhoh_g(sigma = 0) = 0: {oky}; S1 = 16 and Psi = 0 at the base point: {okS}; "
          f"y' = y(4 - y)/2 - sigma y^2 + e/2 from G' = sigma r, r' = 2r + s: {oky2}")


# ---------------------------------------------------------------------------------------------------------------
# series
# ---------------------------------------------------------------------------------------------------------------
TABLE159 = {  # conical_limit.md section 3, typed
    (2, 0): -2 * Fi, (4, 0): C, (4, 1): Fi * (Fi**2 + 7),
    (6, 0): -(107 * Fi**6 - 134 * Fi**4 + 587 * Fi**2 + 48 * C * Fi**3 - 384 * C * Fi + 144 * C**2) / (216 * Fi),
    (6, 1): -2 * (Fi**2 + 7) * (Fi**3 - 8 * Fi + 6 * C) / 9, (6, 2): -2 * Fi * (Fi**2 + 7)**2 / 3,
    (8, 3): Fi * (Fi**2 + 7)**3 / 2}


def series_state(Fs):
    """From F (a series in nu, T) the polynomials of the bootstrap: G, r = theta F/sigma, s = theta^2 F/sigma (in nu)."""
    Ps = s_theta(Fs)
    Qs = s_theta(Ps)
    r = {(n - 2, j): v for (n, j), v in Ps.items()}
    s = {(n - 2, j): v for (n, j), v in Qs.items()}
    assert all(n >= 0 for n, j in r) and all(n >= 0 for n, j in s)
    return Fs, r, s


def c_series():
    Fs, log = formal(8)
    ok_solved = all(st == "solved" and not low for n, st, low in log)
    ok_tab = all(sp.simplify(Fs.get(k, 0) - v) == 0 for k, v in TABLE159.items())
    ok_odd = all(n % 2 == 0 for (n, j) in Fs)
    sys.argv, keep = sys.argv[:1], sys.argv
    import conical_limit as cl  # noqa: E402  (comparison target: #159's solver)
    sys.argv = keep
    gcl, lg = cl.formal_series(cl.N_theta(), cl.Fi, 2, -2 * cl.Fi, 8, cl.jlog)
    dcl = {k: sp.sympify(v).subs({cl.Fi: Fi, sp.Symbol("a4_0", real=True): C}) for k, v in gcl.d.items()}
    dcl[(0, 0)] = Fi
    keys = set(dcl) | set(Fs)
    ok_cl = all(sp.simplify(sp.sympify(Fs.get(k, 0)) - dcl.get(k, 0)) == 0 for k in keys)
    # N(F^(8)) = O(nu^16) exactly (all coefficients below nu^16 vanish), T-degree of the nu^16 term
    Nfull = s_N(Fs, 16, simp=lambda v: sp.factor(sp.together(v)))
    low = sorted(k for k in Nfull if k[0] < 16)
    t16 = max([j for (n, j) in Nfull if n == 16], default=None)
    ok_res = not low and t16 is not None and t16 <= 4
    # the C-slope of zeta-tilde: sigma coefficient of eta^3 F'/F - 4 is F^2 + 15 - 4C/F (#168 M10)
    _, r, s = series_state(Fs)
    # zeta = r/G - 4 to first order: r = r0 + sigma r1 + ..., G = Fi + sigma G1
    r0, r1, r1T = r.get((0, 0), 0), r.get((2, 0), 0), r.get((2, 1), 0)
    z1 = sp.simplify((r1 - 4 * Fs.get((2, 0), 0)) / Fi)
    ok_c = sp.simplify(r0 - 4 * Fi) == 0 and sp.simplify(z1 - (Fi**2 + 15 - 4 * C / Fi)) == 0 and \
        sp.simplify(r1T / Fi + 4 * (Fi**2 + 7)) == 0
    check("series", ok_solved and ok_tab and ok_odd and ok_cl and ok_res and ok_c,
          f"stages 3..8 solved, no lower-order residue: {ok_solved}; #159's typed table (n <= 6 and a_8,3): {ok_tab}; odd "
          f"coefficients zero: {ok_odd}; equal to conical_limit.formal_series through nu^8: {ok_cl}; N(F^(8)) has no "
          f"coefficient below nu^16 ({low[:4]}), T-degree {t16} at nu^16: {ok_res}; zeta-tilde = sigma (F^2 + 15 - 4C/F "
          f"- 4 (F^2 + 7) t) + ... (slope in C: -4/F): {ok_c}")
    return Fs


# ---------------------------------------------------------------------------------------------------------------
# The bootstrap (section 3 of the note): from the a priori bounds to explicit constants
# ---------------------------------------------------------------------------------------------------------------
def sigpoly(Fn):
    """nu-indexed even series to sigma-indexed {(k, j)} with Fraction coefficients."""
    return {k: Fr(int(sp.Rational(v).p), int(sp.Rational(v).q)) for k, v in nu_to_sig(Fn).items()}


def p_add(a, b, c=1):
    return s_add(a, b, c)


def p_mul(a, b):
    return s_mul(a, b, 10**9)


def p_theta(a):
    """theta on sigma-indexed polynomials: theta(sigma^n t^j) = -2n sigma^n t^j + j sigma^n t^(j-1)."""
    r = {}
    for (n, j), v in a.items():
        if n:
            r[(n, j)] = r.get((n, j), 0) - 2 * n * v
        if j:
            r[(n, j - 1)] = r.get((n, j - 1), 0) + j * v
    return {k: v for k, v in r.items() if v != 0}


def p_shift(a, m):
    return {(n + m, j): v for (n, j), v in a.items()}


def state_polys(Fn):
    """For a series F (nu-indexed, exact rationals): G, r = theta F/sigma, s = theta^2 F/sigma, and the polynomials
    zN = r - 4G (= zeta G), eN = r^2 + 2 G s (= e G^2), eps = N(F)/sigma^4 (= rhoh G^4), and the numerator of e-hat'
    (G theta eps - 4 eps theta G = (eps/G^4)' G^5), all sigma-indexed in (sigma, t)."""
    Gp = sigpoly(Fn)
    Pp = p_theta(Gp)
    Qp = p_theta(Pp)
    rp, sp_ = p_shift(Pp, -1), p_shift(Qp, -1)
    zN = p_add(rp, Gp, -4)
    eN = p_add(p_mul(rp, rp), p_mul(Gp, sp_), 2)
    Nf = s_N({k: sp.Rational(v) for k, v in Fn.items()}, 10**6, simp=lambda v: v)
    eps = p_shift({k: Fr(int(v.p), int(v.q)) for k, v in nu_to_sig(Nf).items()}, -4)
    assert all(n >= 0 for n, j in eps)
    epn = p_add(p_mul(Gp, p_theta(eps)), p_mul(eps, Pp), -4)
    return dict(G=Gp, P=Pp, Q=Qp, r=rp, s=sp_, zN=zN, eN=eN, eps=eps, epn=epn)


def prior_series(Fn, fi, t0):
    """Explicit a priori bounds on t >= t0 for the state of a series F (polynomials, exact coefficients)."""
    S = state_polys(Fn)
    dG = p_add(S["G"], {(0, 0): Fr(fi)}, -1)
    dGs = wnorm_st(dG, 0, 0, t0)
    Gmin, Gmax = ivq(fi) - dGs, ivq(fi) + dGs
    assert lo(Gmin) > 0
    x = dGs / ivq(fi)
    lnG = x / (1 - x)
    return dict(S=S, Gmin=Gmin, Gmax=Gmax, lnG=lnG,
                zeta11=wnorm_st(S["zN"], 1, 1, t0) / Gmin, zeta_sup=wnorm_st(S["zN"], 0, 0, t0) / Gmin,
                e10=wnorm_st(S["eN"], 1, 0, t0) / Gmin**2, e_sup=wnorm_st(S["eN"], 0, 0, t0) / Gmin**2,
                eps44=wnorm_st(S["eps"], 4, 4, t0) / Gmin**4, epsp44=wnorm_st(S["epn"], 4, 4, t0) / Gmin**5,
                eps_k={k: wnorm_st(S["eps"], k, k, t0) / Gmin**4 for k in (2, 3)})


def prior_theoremA(fi, eta0, Z0=Fr(1, 4)):
    """#168 Theorem A on t >= t0 = ln eta0 for a solution in its class with limit fi > 0: |zeta| <= 1.14 (Z0 + 50 ubar tau)
    e^{-2 tau}, |e| <= 58 u <= 58 ubar e^{-2 tau}, |ln(G/G_inf)| <= (9/4) sigma, G <= G_inf (G increases)."""
    s0 = ivq(Fr(1, eta0**2))
    u0 = s0 * (1 + ivq(fi)**2)
    assert up(u0) <= mp.mpf(1) / 1000, "u0 > 1/1000: eta0 is below Theorem A's range for this F_inf"
    ub = iv.exp(9 * s0 / 2) * u0
    assert up(ub) <= mp.mpf("1.0046e-3")
    e2 = ivq(eta0**2)
    z0 = mp.mpf(Fr(Z0).numerator) / Fr(Z0).denominator
    zmax = min(mp.mpf("0.451"), up(ivq(Fr(114, 100)) * ivq(Z0))) if z0 > 25 * up(ub) else mp.mpf("0.451")
    z11 = ivq(Fr(114, 100)) * e2 * iv.mpf(max(z0, up(50 * ub)))
    return dict(ub=ub, zeta11=z11,
                zeta_sup=zmax, e10=58 * ub * e2, e_sup=58 * ub, lnG=iv.mpf(9) / 4 * s0,
                Gmin=ivq(fi) * iv.exp(-iv.mpf(9) / 4 * s0), Gmax=ivq(fi), eps44=iv.mpf(0), epsp44=iv.mpf(0),
                eps_k={2: iv.mpf(0), 3: iv.mpf(0)})


def up(x):
    """Upper end of an iv interval, as a zero-width interval (identity on numbers)."""
    return x.b if hasattr(x, "_mpi_") else x


def lo(x):
    return x.a if hasattr(x, "_mpi_") else x


def upf(x):
    """Upper end as an mpf, for printing and sampling."""
    return mp.make_mpf(x._mpi_[1]) if hasattr(x, "_mpi_") else mp.mpf(x)


def lof(x):
    return mp.make_mpf(x._mpi_[0]) if hasattr(x, "_mpi_") else mp.mpf(x)


def fmt(x, n=6):
    return mp.nstr(upf(x), n)


BOXCACHE = {}


def box_consts(fi, Ymax, Emax, s0, glo, ghi):
    """Bounds over the box |y - 4| <= Ymax, |e| <= Emax, 0 <= sigma <= s0, g2 in [glo, ghi] (centre fi^2)."""
    gc = sp.Rational(fi)**2
    gci = ivq(Fr(int(gc.p), int(gc.q)))
    rg = max(up(iv.mpf(ghi) - gci), up(gci - iv.mpf(glo)))
    rad = (iv.mpf(Ymax), iv.mpf(Emax), iv.mpf(s0), iv.mpf(rg))
    me = box_lower(centred(RH_E, gc), rad)
    assert lo(me) > 0, ("rhoh_e not bounded away from 0 on the box", me)
    piy = sp.expand(sp.cancel((RH_Y - RH_Y.subs(sig, 0)) / sig))
    pig = sp.expand(sp.cancel(RH_G / sig))
    out = dict(me=me, piy=box_abs(centred(piy, gc), rad), pig=box_abs(centred(pig, gc), rad),
               S1max=box_abs(centred(S1_NUM, gc), rad) / (2 * me), rad=rad, gc=gc, polys=dict(piy=piy, pig=pig))
    for v, nm in ((y, "dS1y"), (e, "dS1e"), (g2, "dS1g")):
        num = sp.expand(sp.diff(S1_NUM, v) * RH_E - S1_NUM * sp.diff(RH_E, v))
        out[nm] = box_abs(centred(num, gc), rad) / (2 * me**2)
    return out


def bootstrap(fi, eta0, act, ser):
    """Explicit constants of section 3. act, ser: a priori bounds of the solution and of the comparison series.
    Returns the norms of X - X-tilde in W(5, 4) for X = F, p, q, theta q, and the intermediate constants."""
    t0 = iv.log(ivq(eta0))
    s0 = ivq(Fr(1, eta0**2))
    Ymax = max(up(act["zeta_sup"]), up(ser["zeta_sup"]))
    Emax = max(up(act["e_sup"]), up(ser["e_sup"]))
    glo = lo(iv.mpf(min(lo(act["Gmin"]), lo(ser["Gmin"])))**2)
    ghi = up(iv.mpf(max(up(act["Gmax"]), up(ser["Gmax"])))**2)
    B = box_consts(fi, Ymax, Emax, up(s0), iv.mpf(glo), ghi)
    me = B["me"]
    ymax = 4 + iv.mpf(Ymax)
    Gmax = iv.mpf(max(up(act["Gmax"]), up(ser["Gmax"])))
    lmax = act["lnG"] + ser["lnG"]
    Z = {1: act["zeta11"] + ser["zeta11"]}                       # ||z||_{1,1}
    K1 = Z[1] / 2 + (8 + 2 * iv.mpf(Ymax)) / (1 + t0)            # ||kappa||_{1,1}
    EW = iv.mpf(max(up(act["e10"]), up(ser["e10"])))
    cy = EW * ymax * (ymax**2 + Emax) + B["piy"]                 # |rhoh_y| <= cy sigma on the segment
    cg = B["pig"]                                                # |rhoh_g| <= cg sigma
    steps = []
    for k in (1, 2, 3):
        Lk = Z[k] * wtail(k + 1, k, t0)
        Dk = 2 * Gmax**2 * iv.exp(2 * lmax) * Lk
        if k + 1 < 4:
            Eps = ser["eps_k"][k + 1] + act["eps_k"][k + 1]
        else:
            Eps = ser["eps44"] + act["eps44"]
        Delta = (Eps + cy * Z[k] / (1 + t0) + cg * Dk * s0 / (1 + t0)) / me
        Z[k + 1] = (K1 * Z[k] + Delta / 2) * wint(k + 1, k + 1, t0)
        steps.append(dict(k=k, L=Lk, D=Dk, Delta=Delta, Z=Z[k + 1]))
    Z4 = Z[4]
    L4 = Z4 * wtail(5, 4, t0)
    D4 = 2 * Gmax**2 * iv.exp(2 * lmax) * L4
    Delta4 = (ser["eps44"] + act["eps44"] + cy * Z4 * s0 + cg * D4 * s0) / me
    BF = Gmax * iv.exp(lmax) * L4
    Bp = s0 * ymax * BF + Gmax * Z4
    Bq = (s0 * BF * (Emax + ymax**2) + Gmax * (Delta4 + 2 * ymax * Z4)) / 2
    Bt = (s0 * BF * B["S1max"] + Gmax * (B["dS1y"] * Z4 + B["dS1e"] * Delta4 + B["dS1g"] * s0 * D4)
          + Gmax * (ser["epsp44"] + act["epsp44"]) / (2 * me))
    return dict(F=BF, p=Bp, q=Bq, tq=Bt, Z4=Z4, Delta4=Delta4, L4=L4, box=B, Ymax=Ymax, Emax=Emax, K1=K1, cy=cy, cg=cg,
                steps=steps, Z1=Z[1])


def trunc_polys(Fn):
    """X-tilde for X = F, p, q, theta q (sigma-indexed polynomials of the series F)."""
    Gp = sigpoly(Fn)
    Pp = p_theta(Gp)
    Qp = p_theta(Pp)
    return dict(F=Gp, p=Pp, q=Qp, tq=p_theta(Qp))


def constants(fi, c, eta0, Bs, Fn):
    """M_m(X) = ||X - X-tilde||_{5,4} sup W(5,4)/W(m+1,m) + ||X-tilde - X^(2m)||_{m+1,m}, m = 1, 2, 3."""
    t0 = iv.log(ivq(eta0))
    Tp = trunc_polys(Fn)
    out = {}
    for X in ("F", "p", "q", "tq"):
        for m in (1, 2, 3):
            tail = {(n, j): v for (n, j), v in Tp[X].items() if n > m}
            Tm = wnorm_st(tail, m + 1, m, t0)
            out[(X, m)] = Bs[X] * supw(4 - m, 4 - m, t0) + Tm
    return out


def ev_poly(P, t):
    s = mp.e**(-2 * t)
    return sum(mp.mpf(c.numerator) / c.denominator * s**n * t**j for (n, j), c in P.items())


def num_subs(fi, c, nmax):
    if nmax <= 8:
        Fs, _ = formal(nmax)
        return s_subs(Fs, {Fi: sp.Rational(fi.numerator, fi.denominator), C: sp.Rational(c.numerator, c.denominator)})
    Fs, log = formal(nmax, sp.Rational(fi.numerator, fi.denominator), sp.Rational(c.numerator, c.denominator))
    assert all(st == "solved" for n, st, low in log), log
    return {k: sp.Rational(v) for k, v in Fs.items()}


# ---------------------------------------------------------------------------------------------------------------
# planted_boot: the bootstrap on a manufactured solution with a known expansion
# ---------------------------------------------------------------------------------------------------------------
def c_planted_boot():
    fi, c, eta0 = Fr(1), Fr(0), 45
    t0 = iv.log(ivq(eta0))
    F8 = num_subs(fi, c, 8)
    cx = c + Fr(1, 10) if MUT == "plant-c" else c
    F12 = num_subs(fi, cx, 12)
    ser = prior_series(F8, fi, t0)
    act = prior_series(F12, fi, t0)            # the manufactured solution: rhoh(X) = eps_hat(X) != 0, explicit bounds
    Bs = bootstrap(fi, eta0, act, ser)
    T8, T12 = trunc_polys(F8), trunc_polys(F12)
    grid = [mp.log(eta0) + i * mp.mpf(1) / 20 for i in range(600)]
    rows, ok = [], True
    for X in ("F", "p", "q", "tq"):
        D = p_add(T12[X], T8[X], -1)
        worst = max(abs(ev_poly(D, tt)) / (mp.e**(-10 * tt) * (1 + tt)**4) for tt in grid)
        ok &= worst <= lo(Bs[X])
        rows.append(f"{X}: exact max {mp.nstr(worst, 4)}, bound {fmt(Bs[X], 4)} (ratio {mp.nstr(upf(Bs[X]) / worst, 3)})")
    check("planted_boot", ok,
          f"X = F^(12)(1, {cx}) as the solution of rhoh(X) = rhoh(X^(12)), comparison F^(8)(1, 0), eta0 = 45, the same bootstrap "
          f"code: sup_t |X - X-tilde|/W(5, 4) on t in [ln 45, ln 45 + 30] against the bound: " + "; ".join(rows))


def sample_box(fi, Bs, n=300):
    """The enclosures of Lemma 4 against the functions at random points of the box (they must contain every value)."""
    import random
    rnd = random.Random(348)
    B = Bs["box"]
    rad = [upf(r) for r in B["rad"]]
    gc = B["gc"]
    fns = {"me": sp.lambdify((y, e, sig, g2), RH_E, "mpmath"),
           "piy": sp.lambdify((y, e, sig, g2), B["polys"]["piy"], "mpmath"),
           "pig": sp.lambdify((y, e, sig, g2), B["polys"]["pig"], "mpmath"),
           "S1max": sp.lambdify((y, e, sig, g2), S1_NUM / (2 * RH_E), "mpmath")}
    for v, nm in ((y, "dS1y"), (e, "dS1e"), (g2, "dS1g")):
        fns[nm] = sp.lambdify((y, e, sig, g2), sp.diff(S1_NUM / (2 * RH_E), v), "mpmath")
    worst = {k: 0 for k in fns}
    worst["me"] = mp.inf
    for _ in range(n):
        pt = (4 + rad[0] * (2 * rnd.random() - 1), rad[1] * (2 * rnd.random() - 1), rad[2] * rnd.random(),
              mp.mpf(gc.p) / gc.q + rad[3] * (2 * rnd.random() - 1))
        pt = [mp.mpf(v) for v in pt]
        for k, f in fns.items():
            v = abs(f(*pt))
            worst[k] = min(worst[k], v) if k == "me" else max(worst[k], v)
    ok = worst["me"] >= lo(B["me"]) and all(worst[k] <= up(B[k]) for k in fns if k != "me")
    txt = ", ".join(f"{k} {mp.nstr(worst[k], 4)} vs {mp.nstr(lof(B[k]) if k == 'me' else upf(B[k]), 4)}" for k in fns)
    return ok, f"{'contained' if ok else 'NOT contained'} ({txt})"


# ---------------------------------------------------------------------------------------------------------------
# bounds: the theorem's constants for four (F_inf, C, eta0)
# ---------------------------------------------------------------------------------------------------------------
EXAMPLES = [(Fr(1), Fr(0), 45), (Fr(1), Fr(-2), 45), (Fr(1, 3), Fr(-1), 34), (Fr(2), Fr(1, 2), 71)]
CONSTS = {}


def c_bounds():
    ok = True
    lines = []
    for fi, c, eta0 in EXAMPLES:
        t0 = iv.log(ivq(eta0))
        F8 = num_subs(fi, c, 8)
        ser = prior_series(F8, fi, t0)
        act = prior_theoremA(fi, eta0)
        Bs = bootstrap(fi, eta0, act, ser)
        M = constants(fi, c, eta0, Bs, F8)
        CONSTS[(fi, c, eta0)] = (Bs, M)
        fin = all(mp.isfinite(up(v)) and up(v) > 0 for v in M.values()) and lo(Bs["box"]["me"]) > 0
        smp = sample_box(fi, Bs)
        ok &= fin and smp[0]
        print(f"    Lemma 4 on 300 random points of the box: {smp[1]}")
        print(f"  (F_inf, C, eta0) = ({fi}, {c}, {eta0}): box |y - 4| <= {fmt(Bs['Ymax'], 4)}, |e| <= {fmt(Bs['Emax'], 4)}, "
              f"|rhoh_e| >= {mp.nstr(lof(Bs['box']['me']), 5)}; ||z||_(1,1) <= {fmt(Bs['Z1'], 5)}, ||z||_(4,4) <= "
              f"{fmt(Bs['Z4'], 5)}, ||d||_(4,4) <= {fmt(Bs['Delta4'], 5)}")
        for X in ("F", "p", "q", "tq"):
            print(f"    {X:2s}: ||X - X^(8)||_(5,4) <= {fmt(Bs[X], 5)};  M_1 = {fmt(M[(X, 1)], 5)}, "
                  f"M_2 = {fmt(M[(X, 2)], 5)}, M_3 = {fmt(M[(X, 3)], 5)}")
        lines.append(f"({fi}, {c}, {eta0}): M_3(theta q) = {fmt(M[('tq', 3)], 4)}")
    check("bounds", ok, "every constant finite and positive, |rhoh_e| bounded away from 0 on each box; " + "; ".join(lines)
          + " (the case F_inf < 0 is F -> -F, C -> -C: (-1, 2) is the row (1, -2))")


# ---------------------------------------------------------------------------------------------------------------
# O+- from the hats (conical_closure.md section 1), in the theta variables at rho = 1
# ---------------------------------------------------------------------------------------------------------------
OC = {}


def o_theta():
    """rho^3 O+- = X1 +- w X2, w = sqrt(w2), as functions of (nu, G, p, q, Q3 = theta q). Hats: P = -nu^2 (p^2 + G (q - p)),
    Q = -q/2, Z = -nu q/2, Y = -nu (p^2 + G q/2), h = p^2/2, A = P - h, B = -P - h; d/dx = nu theta, d/d rho = -theta."""
    if OC:
        return OC
    Ph = -nu**2 * (p**2 + G * (q - p))
    Qh, Zh, Yh, h = -q / 2, (1 if MUT == "o-hat" else -1) * nu * q / 2, -nu * (p**2 + G * q / 2), p**2 / 2
    A, Bh = Ph - h, -Ph - h

    def th(f):
        return -nu * sp.diff(f, nu) + p * sp.diff(f, G) + q * sp.diff(f, p) + Q3 * sp.diff(f, q)

    def dX(f):
        return nu * th(f)

    def dR(f):
        return -th(f)
    S01, S11 = Qh - Zh * Yh / h, Bh - Yh**2 / h
    L2 = [Zh / h, Yh / h, sp.Integer(1)]
    L1 = [S01 / S11, sp.Integer(1), sp.Integer(0)]
    w2 = -S11 / h

    def co(a):
        return [a[0] + a[1] * G, a[1], a[2]]

    def Wd(a, b):
        a, b = co(a), co(b)
        return a[0] * (dX(b[2]) - dR(b[1])) + a[1] * dR(b[0]) - a[2] * dX(b[0])
    c2, c1 = co(L2), co(L1)
    dw = [0, dX(w2), dR(w2)]
    det3 = (c2[0] * (dw[1] * c1[2] - dw[2] * c1[1]) - c2[1] * (dw[0] * c1[2] - dw[2] * c1[0])
            + c2[2] * (dw[0] * c1[1] - dw[1] * c1[0]))
    E = Wd(L2, L2) + w2 * Wd(L1, L1)
    Bq = Wd(L2, L1) + Wd(L1, L2) + det3 / (2 * w2)
    OC.update(X1=2 * h * E, X2=2 * h * Bq, w2=w2)
    return OC


def c_o_formula():
    O = o_theta()
    sys.argv, keep = sys.argv[:1], sys.argv
    import conical_closure as cc  # noqa: E402  (comparison target: #172's hats, pair and Frobenius coefficients)
    sys.argv = keep
    H = cc.hats().subs(cc.rho, 1)
    pr = cc.pair(H)
    E, Bq = cc.EB(pr["L2"], pr["L1"], pr["w2"], cc.F0, cc.Deta, lambda f: -cc.eta * cc.Deta(f))
    h = pr["h"]
    pts = [(R(7), R(1), R(2, 343), R(-1, 400), R(3, 1000)), (R(11, 2), R(-3, 2), R(5, 100), R(1, 7), R(-2, 9)),
           (R(20), R(2), R(1, 1000), R(-3, 10**5), R(1, 10**6)), (R(3), R(1, 3), R(-1, 5), R(2, 5), R(1, 11))]
    ok = True
    for et, f0, f1, f2, f3 in pts:
        jets = {cc.eta: et, cc.F0: f0, cc.F1: f1, cc.F2: f2, cc.F3: f3}
        X1c, X2c, w2c = (sp.nsimplify(sp.simplify(v.subs(jets))) for v in (2 * h * E, 2 * h * Bq, pr["w2"]))
        th = {nu: 1 / et, G: f0, p: et * f1, q: et**2 * f2 + et * f1, Q3: et**3 * f3 + 3 * et**2 * f2 + et * f1}
        X1m, X2m, w2m = (sp.simplify(O[k].subs(th)) for k in ("X1", "X2", "w2"))
        ok &= sp.simplify(X1c - X1m) == 0 and sp.simplify(X2c - X2m) == 0 and sp.simplify(w2c - w2m) == 0
    check("o_formula", ok, "2hE, 2hB and w^2 in the theta variables (own code) equal conical_closure.py's hats/pair/EB with "
          "d/d eta jets, exactly, at 4 rational points (eta, F, F', F'', F''')")


def lin_coeff(num, den, base, dirs):
    """First-order coefficient of num/den along base + lambda dirs (a dict var -> direction)."""
    n0, d0 = num.subs(base), den.subs(base)
    n1 = sum(sp.diff(num, v).subs(base) * dv for v, dv in dirs.items())
    d1 = sum(sp.diff(den, v).subs(base) * dv for v, dv in dirs.items())
    return sp.simplify(n0 / d0), sp.simplify((n1 * d0 - n0 * d1) / d0**2)


def s_inv(a, nmax):
    a0 = a[(0, 0)]
    x = {k: -v / a0 for k, v in a.items() if k != (0, 0)}
    out, term = {(0, 0): 1}, {(0, 0): 1}
    while True:
        term = s_mul(term, x, nmax)
        if not term:
            break
        out = s_add(out, term)
    return {k: sp.simplify(v / a0) for k, v in out.items()}


def c_o_jets():
    """Route A: rho^3 O+- = sigma Omega2+-(G, r, s, s1, sigma) on scaled jets; first-order Taylor along the proved jets."""
    O = o_theta()
    r_, s_, s1_, sg = sp.symbols("r_ s_ s1_ sg", positive=True)
    sub = {p: nu**2 * r_, q: nu**2 * s_, Q3: nu**2 * s1_}
    fr = {}
    for k in ("X1", "X2", "w2"):
        n_, d_ = sp.fraction(sp.cancel(sp.together(O[k].subs(sub))))
        fr[k] = (sp.Poly(sp.expand(n_), nu), sp.Poly(sp.expand(d_), nu))
    # orders in nu: X1 = nu^2 (...), X2 = nu^3 (...), w2 = nu^-2 (...)
    def low(P):
        return min(m[0] for m in P.monoms())
    ordok = (low(fr["X1"][0]) - low(fr["X1"][1]) == 2 and low(fr["X2"][0]) - low(fr["X2"][1]) == 3
             and low(fr["w2"][0]) - low(fr["w2"][1]) == -2)
    def reg(k, shift):   # num/den divided by nu^shift, as functions of sigma = nu^2
        n_, d_ = fr[k]
        n2 = sp.expand(n_.as_expr() / nu**(shift + low(fr[k][1])))
        d2 = sp.expand(d_.as_expr() / nu**low(fr[k][1]))
        return n2, d2
    a_n, a_d = reg("X1", 2)
    b_n, b_d = reg("X2", 3)
    c_n, c_d = reg("w2", -2)
    J0 = {G: Fi, r_: 4 * Fi, s_: -8 * Fi, s1_: 16 * Fi, nu: 0}
    den_ok = all(sp.simplify(dd.subs(J0)) != 0 for dd in (a_d, b_d, c_d)) and sp.simplify(c_n.subs(J0) / c_d.subs(J0)) == R(1, 4)
    # jets of the series through nu^4 (the m = 2 truncation), with a_{4,1} from the solver (or a symbol Bs for display)
    Bs = sp.Symbol("Bs")
    Fs4, _ = formal(4)
    out = {}
    for label, b41 in (("free", Bs), ("series", Fs4[(4, 1)])):
        F4 = {(0, 0): Fi, (2, 0): Fs4[(2, 0)], (4, 0): C, (4, 1): b41}
        P4 = s_theta(F4)
        Q4 = s_theta(P4)
        T4 = s_theta(Q4)
        def cf(Sx, n):
            return sum(v * T**j for (m, j), v in Sx.items() if m == n)
        dirs = {G: cf(F4, 2), r_: cf(P4, 4), s_: cf(Q4, 4), s1_: cf(T4, 4)}
        # sigma enters through nu^2: direction 1 in sigma; the functions are even in nu, so differentiate in nu^2
        res = []
        for sgn in (1, -1):
            a0, a1 = lin_coeff(a_n.subs(nu, sp.sqrt(sg)), a_d.subs(nu, sp.sqrt(sg)), {**J0, sg: 0}, {**dirs, sg: 1})
            b0, b1 = lin_coeff(b_n.subs(nu, sp.sqrt(sg)), b_d.subs(nu, sp.sqrt(sg)), {**J0, sg: 0}, {**dirs, sg: 1})
            c0, c1 = lin_coeff(c_n.subs(nu, sp.sqrt(sg)), c_d.subs(nu, sp.sqrt(sg)), {**J0, sg: 0}, {**dirs, sg: 1})
            sq0 = sp.sqrt(c0)
            v0 = sp.simplify(a0 + sgn * sq0 * b0)
            v1 = sp.factor(sp.expand(a1 + sgn * (c1 / (2 * sq0) * b0 + sq0 * b1)))
            res.append((v0, v1))
        out[label] = res
    sgn = -1 if MUT == "o-sign" else 1
    (p0f, p1f), (m0f, m1f) = out["free"]
    (p0, p1), (m0, m1) = out["series"]
    ok_free = p0f == 0 and m0f == 0 and sp.expand(p1f - 16 * (Bs - 5 * Fi**3 - 7 * Fi)) == 0 and sp.expand(m1f - 64 * Fi) == 0
    ok_ser = (p0 == 0 and m0 == 0 and sp.expand(p1 + sgn * 64 * Fi**3) == 0 and sp.expand(m1 - sgn * 64 * Fi) == 0
              and not p1.has(T) and not p1.has(C) and not m1.has(C))
    check("o_jets", ordok and den_ok and ok_free and ok_ser,
          f"scaled jets J = (G, r, s, s1), p = sigma r, q = sigma s, theta q = sigma s1: X1 = O(nu^2), X2 = O(nu^3), w^2 = O(nu^-2), so "
          f"rho^3 O+- = sigma Omega2+- with Omega2 regular at J0 = (F, 4F, -8F, 16F), sigma = 0 (denominators nonzero, nu^2 w^2 -> "
          f"1/4): {ordok and den_ok}; Omega2+-(J0, 0) = {p0}, {m0}; first-order Taylor along the jets of F^(4) with a_4,1 = B free: "
          f"sigma^2 coefficients {p1f} and {m1f}: {ok_free}; with the solver's a_4,1 = {Fs4[(4, 1)]}: {p1} and {m1} (expected "
          f"{-sgn * 64}F^3 and {sgn * 64}F, no C, no T): {ok_ser}")


ROW172 = {  # conical_closure.md section 3, the nu^6 row (T = ln eta), typed
    "+": 8 * Fi**2 * (28 * C - 11 * Fi**3 - 85 * Fi) + 224 * Fi**3 * (Fi**2 + 7) * T,
    "-": -24 * (4 * C + 3 * Fi**3 - 3 * Fi) - 96 * Fi * (Fi**2 + 7) * T}


def c_o_manifold():
    """Route B: on the solution manifold (p, q from (G, y, e), theta q from the equation) rho^3 O+- = sigma^2 Xi+-."""
    O = o_theta()
    Gm = sp.Symbol("Gm", positive=True)
    S1 = S1_NUM / (2 * RH_E)
    man = {p: nu**2 * Gm * y, q: nu**2 * Gm * (e - y**2) / 2, Q3: nu**2 * Gm * S1, G: Gm}
    fr = {}
    for k, sh in (("X1", 4), ("X2", 5), ("w2", -2)):
        f = O[k].subs(man, simultaneous=True).subs({sig: nu**2, g2: Gm**2}).subs(e, nu**2 * e1)
        n_, d_ = sp.fraction(sp.cancel(sp.together(f / nu**sh)))
        fr[k] = (sp.expand(n_), sp.expand(d_))
    even = all(sp.expand(v.subs(nu, -nu) - v) == 0 for k in fr for v in fr[k])
    base = {nu: 0, y: 4}
    dens = [sp.factor(fr[k][1].subs(nu, 0)) for k in fr]
    reg = all(sp.simplify(d.subs(y, 4)) != 0 for d in dens)
    a0 = sp.factor(fr["X1"][0].subs(nu, 0) / fr["X1"][1].subs(nu, 0))
    b0 = sp.factor(fr["X2"][0].subs(nu, 0) / fr["X2"][1].subs(nu, 0))
    c0 = sp.factor(fr["w2"][0].subs(nu, 0) / fr["w2"][1].subs(nu, 0))
    Xp0 = sp.factor(a0 + b0 / 2)
    Xm0 = sp.factor(a0 - b0 / 2)
    sgn = -1 if MUT == "o-sign" else 1
    ok0 = (c0 == R(1, 4) and sp.expand(Xp0.subs(y, 4) + sgn * 64 * Gm**3) == 0 and sp.expand(Xm0.subs(y, 4) - sgn * 64 * Gm) == 0)
    # first-order terms along the formal series: G = F - 2F sigma, y = 4 + sigma y1(T), e/sigma = e1* + sigma e2(T)
    Fs6, _ = formal(6)
    r6 = {(n - 2, j): v for (n, j), v in s_theta(Fs6).items()}
    s6 = {(n - 2, j): v for (n, j), v in s_theta(s_theta(Fs6)).items()}
    Gi = s_inv(Fs6, 4)
    yt = s_mul(r6, Gi, 4)
    et = s_mul(s_add(s_mul(r6, r6, 4), s_mul(Fs6, s6, 4), 2), s_mul(Gi, Gi, 4), 4)
    def cf(Sx, n):
        return sp.simplify(sum(v * T**j for (m, j), v in Sx.items() if m == n))
    e1s = cf(et, 2)
    ok_e1 = sp.simplify(e1s + 8 * (Fi**2 + 3)) == 0 and sp.simplify(cf(et, 0)) == 0 and sp.simplify(cf(yt, 0) - 4) == 0
    sg = sp.Symbol("sg", positive=True)
    pt = {Gm: Fi, y: 4, e1: e1s, sg: 0}
    dirs = {Gm: cf(Fs6, 2), y: cf(yt, 2), e1: cf(et, 4), sg: 1}
    lin = {}
    for k in fr:
        n_, d_ = (v.subs(nu, sp.sqrt(sg)) for v in fr[k])
        lin[k] = lin_coeff(n_, d_, pt, dirs)
    (A0_, A1_), (B0_, B1_), (C0_, C1_) = lin["X1"], lin["X2"], lin["w2"]
    sq0 = sp.sqrt(C0_)
    rows = {}
    for nm, s_ in (("+", 1), ("-", -1)):
        rows[nm] = sp.expand(A1_ + s_ * (C1_ / (2 * sq0) * B0_ + sq0 * B1_))
    ok6 = all(sp.simplify(rows[nm] - ROW172[nm]) == 0 for nm in rows)
    check("o_manifold", even and reg and ok0 and ok_e1 and ok6,
          f"Xi = rho^3 O/sigma^2 with p = sigma G y, q = sigma G (e - y^2)/2, theta q = sigma G S1(y, e, sigma, G^2), e = sigma e1: "
          f"even in nu: {even}; denominators at sigma = 0: {dens} (nonzero at y = 4): {reg}; nu^2 w^2 -> {c0}; Xi+(G, y, e1, 0) = "
          f"{Xp0}, Xi-(G, y, e1, 0) = {Xm0}: at y = 4 they are -64 G^3 and 64 G for every e1: {ok0}; the series has e/sigma -> "
          f"{e1s}, y -> 4: {ok_e1}; first-order terms along the series: nu^6 coefficients {sp.factor(rows['+'])} and "
          f"{sp.factor(rows['-'])}, equal to #172's table row: {ok6}")


# ---------------------------------------------------------------------------------------------------------------
# numeric: the bounds along an integrated solution (numerical evidence)
# ---------------------------------------------------------------------------------------------------------------
def c_numeric():
    fi, c, eta0 = EXAMPLES[0]
    if (fi, c, eta0) not in CONSTS:
        c_bounds_quiet()
    Bs, M = CONSTS[(fi, c, eta0)]
    mp.mp.dps = 30
    F12 = num_subs(fi, c + Fr(1, 2) if MUT == "num-c" else c, 12)
    ser = [(n, j, mp.mpf(sp.Rational(v).p) / sp.Rational(v).q) for (n, j), v in F12.items()]
    Nl = sp.lambdify((G, p, q, nu), NTH, "mpmath")
    Nq = sp.lambdify((G, p, q, nu), sp.diff(NTH, q), "mpmath")
    NG, Np, Nn = (sp.lambdify((G, p, q, nu), sp.diff(NTH, v), "mpmath") for v in (G, p, nu))

    def qroot(Gv, pv, n):
        qq = -pv**2 / (2 * Gv * n**2)
        for _ in range(100):
            dq = Nl(Gv, pv, qq, n) / Nq(Gv, pv, qq, n)
            qq -= dq
            if abs(dq) < mp.mpf(10)**-27 * abs(qq):
                return qq
        raise RuntimeError("Newton")
    ts = mp.log(1000)

    def rhs(tau, Y):   # tau = ts - t: inward
        n = mp.e**(-(ts - tau))
        return [-Y[1], -qroot(Y[0], Y[1], n)]
    n0 = mp.mpf(1) / 1000
    G0 = sum(co * n0**n * ts**j for n, j, co in ser)
    p0 = sum(co * (-n * n0**n * ts**j + j * n0**n * ts**(j - 1 if j else 0) * (1 if j else 0)) for n, j, co in ser)
    sol = mp.odefun(rhs, 0, [G0, p0], tol=mp.mpf(10)**-24, degree=12)
    Tp = trunc_polys(num_subs(fi, c, 8))
    worst = {}
    okA = True
    for et in (45, 60, 100, 200, 400):
        t = mp.log(et)
        Gv, pv = sol(ts - t)
        n = 1 / mp.mpf(et)
        qv = qroot(Gv, pv, n)
        tq = (n * Nn(Gv, pv, qv, n) - pv * NG(Gv, pv, qv, n) - qv * Np(Gv, pv, qv, n)) / Nq(Gv, pv, qv, n)
        act = dict(F=Gv, p=pv, q=qv, tq=tq)
        if et == eta0:   # Theorem A's hypotheses at eta0 for this solution
            s0 = n**2
            yv = pv / (s0 * Gv)
            ev = ((pv / s0)**2 + 2 * Gv * qv / s0) / Gv**2
            okA = abs(yv - 4) <= mp.mpf(1) / 4 and s0 * (1 + Gv**2) <= mp.mpf(1) / 1000 and abs(ev) <= 1
            hyp = f"zeta0 = {mp.nstr(yv - 4, 4)}, u0 = {mp.nstr(s0 * (1 + Gv**2), 5)}, e0 = {mp.nstr(ev, 4)}"
        for X in act:
            for m in (1, 2, 3):
                tr = {(k, j): v for (k, j), v in Tp[X].items() if k <= m}
                val = abs(act[X] - ev_poly(tr, t)) / (mp.e**(-2 * (m + 1) * t) * (1 + t)**m)
                worst[(X, m)] = max(worst.get((X, m), 0), val)
    mp.mp.dps = 40
    ok = okA and all(worst[k] <= lo(M[k]) for k in worst)
    tab = "; ".join(f"{X} m={m}: {mp.nstr(worst[(X, m)], 3)} <= {fmt(M[(X, m)], 3)}" for X in ("F", "p", "q", "tq") for m in (1, 2, 3))
    check("numeric", ok, f"N = 0 integrated inward from F^(12)(1, 0) at eta = 1000 (mpmath odefun, 30 digits); Theorem A's "
          f"hypotheses at eta0 = 45: {hyp}: {okA}; max over eta in {{45, 60, 100, 200, 400}} of |X - X^(2m)|/(eta^(-2m-2) "
          f"(1 + ln eta)^m) against M_m: {tab}")


def c_bounds_quiet():
    for fi, c, eta0 in EXAMPLES[:1]:
        t0 = iv.log(ivq(eta0))
        F8 = num_subs(fi, c, 8)
        Bs = bootstrap(fi, eta0, prior_theoremA(fi, eta0), prior_series(F8, fi, t0))
        CONSTS[(fi, c, eta0)] = (Bs, constants(fi, c, eta0, Bs, F8))


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("planted_trunc", c_planted_trunc), ("reduce", c_reduce), ("series", c_series), ("planted_boot", c_planted_boot),
          ("bounds", c_bounds), ("numeric", c_numeric), ("o_formula", c_o_formula), ("o_jets", c_o_jets), ("o_manifold", c_o_manifold)]


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    print(f"theoremB_deriv348.py  sympy {sp.__version__}  mpmath {mp.__version__}  mutate={MUT}", flush=True)
    for name, fn in CHECKS:
        if not wanted(name):
            continue
        t1 = time.time()
        try:
            fn()
        except Exception as ex:  # a check that cannot run has failed
            check(name, False, f"exception {type(ex).__name__}: {ex}")
        print(f"  ({name}: {time.time() - t1:.1f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"checks: {len(RESULTS) - len(failed)} of {len(RESULTS)} pass; failed {failed}")
    controls_ok = True
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}, other failures "
              f"{[n for n in failed if n not in want]}")
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        print("controls (each must exit 1 with its target checks failing):")
        for name, (want, what) in MUTATIONS.items():
            pr = subprocess.run([sys.executable, __file__, f"--mutate={name}"], capture_output=True, text=True)
            fails = [ln.split(":")[0][7:] for ln in pr.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = pr.returncode == 1 and all(w in fails for w in want)
            extra = [f for f in fails if f not in want]
            controls_ok &= fired
            print(f"[{'FIRED' if fired else 'SILENT'}] --mutate={name} ({what}): exit {pr.returncode}, failed {fails}"
                  + (f" (beyond the target: {extra})" if extra else ""), flush=True)
            if pr.returncode not in (0, 1):
                print(pr.stderr[-2000:])
        print(f"controls: {'all fired on their targets' if controls_ok else 'SOME DID NOT FIRE'}")
    if MUT is not None:
        sys.exit(1 if failed else 0)       # a control run exits 1 when a check fails
    sys.exit(0 if not failed and controls_ok else 1)


if __name__ == "__main__":
    main()
