#!/usr/bin/env python3
"""The conical ODE N = 0 at eta = 0 without a leading-power hypothesis, and across the curve F^2 = eta^2 + 1. (issue #185)

N(F, F', F''; eta) is det_classify.conical_N() (cubic in F''). With t = ln eta, P = eta F' = F_t, Q = eta^2 F'' + eta F' = F_tt:
  A1 reduction       eta^4 N = N0 + eta^2 N2 + eta^4 N4 exactly, N0 = -2 A B (two branches), no odd powers
  A2 planted         the dominant-balance code on six planted equations with known local solutions
  A3 table           the code on N: exponents and coefficients for F -> f, f = 0, +-1, F -> infinity, P -> p0, F ~ ln T
  A4 ift_row1        a C^1 solution with F'(0) = g != 0, F(0) = f not in {0, +-1} is the analytic family
  B1 floor15         the 15 inward flows that end at the floor eta = 1e-6, continued below it along branch II
  B2 iia_exists      branch II orbits with P -> 0 like 1/t^2 (F - f ~ c/|ln eta|)
  C1 kappa_symbolic  the escaping root at kappa = F^2 - eta^2 - 1 = 0: the desingularized flow and its scaled normal form
  C2 kappa_cross     the three a3->0 ends of #167: the solution crosses kappa = 0 (high precision)
  C3 kappa_retrace   the physical ODE integrated back from the crossing state to the crate's state at eta* + 1e-4, two step sizes
Usage: conical_eta0.py [--mutate=NAME] [--only=a,b] [--no-controls] [--logdir=DIR] [--dry-controls]
Exit 1 if a check fails or a control does not fire. A control runs only the checks it names.
Controls: red-factor (A1), bal-weight (A2), n-c33 (A3, C1), ift-sq (A4), floor-sign (B1), iia-sign (B2), cross-root (C2), retrace-root (C3).
"""
import json
import os
import subprocess
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
CRATE = os.path.join(HERE, "conical_global")
BIN = os.path.join(CRATE, "target", "release", "conical_global")
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

_argv, sys.argv = sys.argv, [sys.argv[0]]
sys.path.insert(0, HERE)
import det_classify as dc  # noqa: E402
sys.argv = _argv

F0, F1, F2, ETA = dc.F0_, dc.F1_, dc.F2_, dc.ETA
RESULTS = []
sys.set_int_max_str_digits(0)


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def N_expr(c33=2):
    return sp.expand(dc.conical_N(c33))


# ---------------------------------------------------------------------------------------------------------------
# the dominant-balance (Newton polygon) code. Equation: a polynomial E(F, P, Q; s) in t = ln eta, s = eta^2.
# ---------------------------------------------------------------------------------------------------------------
Fs, Ps, Qs, Ss, Ds = sp.symbols("F P Q s d")


def monos(expr, variables):
    p = sp.Poly(sp.expand(expr), *variables)
    return {m: c for m, c in zip(p.monoms(), p.coeffs()) if c != 0}


def envelope(lines, extremum="min", zmin=Fraction(0), zmax=None, incl_max=False):
    """lines {key: (a, b)}: weight a + b z. Returns ('interval', (z0, z1), keys) for the dominant keys between breakpoints and
    (z, keys) at every breakpoint z where >= 2 distinct lines tie for dominance (min or max)."""
    sgn = 1 if extremum == "min" else -1
    groups = {}
    for k, (a, b) in lines.items():
        groups.setdefault((Fraction(a), Fraction(b)), []).append(k)
    ln = list(groups)

    def best(z):
        w = {g: sgn * (g[0] + g[1] * z) for g in ln}
        m = min(w.values())
        return [g for g in ln if w[g] == m]

    cand = set()
    for i in range(len(ln)):
        for j in range(i + 1, len(ln)):
            (a1, b1), (a2, b2) = ln[i], ln[j]
            if b1 != b2:
                z = (a2 - a1) / (b1 - b2)
                if z > zmin and (zmax is None or z < zmax or (incl_max and z == zmax)):
                    cand.add(z)
    pts = sorted(z for z in cand if len(best(z)) >= 2)
    edges = [zmin] + pts + ([zmax] if zmax is not None and (not pts or pts[-1] != zmax) else [])
    out = []
    for z0, z1 in zip(edges[:-1], edges[1:]):
        out.append(("interval", (z0, z1), [k for g in best((z0 + z1) / 2) for k in groups[g]]))
    if zmax is None:
        z0 = edges[-1]
        out.append(("interval", (z0, None), [k for g in best(z0 + 1) for k in groups[g]]))
    res = [(z, [k for g in best(z) for k in groups[g]]) for z in pts]
    return sorted(out + res, key=lambda r: (r[1][0] if r[0] == "interval" else r[0], 0 if r[0] == "interval" else 1))


def poly_d(E, f):
    """E at F = f + d as {(a, b, c, e): coeff} over (d, P, Q, s)"""
    return monos(E.subs(Fs, f + Ds), (Ds, Ps, Qs, Ss))


def regime_exp(E, f):
    """F = f + c e^{pt} (times powers of T = -t allowed): d, P = p d, Q = p^2 d ~ X, s = X^sigma, sigma = 2/p; weight deg + sigma e, min.
    Vertex faces give g(p) (all p of the sigma range allowed); ties give p = 2/sigma and the equation for c."""
    mo = poly_d(E, f)
    lines = {m: (m[0] + m[1] + m[2], m[3]) for m in mo}
    out = []
    p = sp.Symbol("p", positive=True)
    c = sp.Symbol("c", real=True)
    pp = sp.Symbol("p")
    for ev in envelope(lines, "min"):
        if ev[0] == "interval":
            _, rng, keys = ev
            tops = {}
            for k in keys:
                tops.setdefault((k[0] + k[1] + k[2], k[3]), []).append(k)
            assert len(tops) == 1
            (deg, e), ks = list(tops.items())[0]
            g = sp.expand(sum(mo[k] * pp ** (k[1] + 2 * k[2]) for k in ks))
            out.append({"kind": "vertex", "sigma_range": rng, "deg": deg, "e": e, "g": sp.factor(g),
                        "roots_p": sp.roots(sp.Poly(g, pp)) if g != 0 else {}})
        else:
            sig, keys = ev
            pv = sp.Rational(2) / sp.Rational(sig.numerator, sig.denominator)
            expr = sp.expand(sum(mo[k] * c ** (k[0] + k[1] + k[2]) * pv ** (k[1] + 2 * k[2]) for k in keys))
            cmin = min(k[0] + k[1] + k[2] for k in keys)
            out.append({"kind": "tie", "sigma": sig, "p": pv, "eq": sp.factor(expr), "c": sp.solve(sp.cancel(expr / c**cmin), c)})
    return out


def regime_alg(E, f):
    """F = f + c T^{-g}: P = c g T^{-g-1}, Q = c g (g + 1) T^{-g-2}; weight g (a + b + c) + b + 2c (min); s is dropped."""
    mo = poly_d(E, f)
    qw = 1 if MUT == "bal-weight" else 2  # mutation: the weight of Q in T is g + 1 in place of g + 2
    lines = {m: (m[1] + qw * m[2], m[0] + m[1] + m[2]) for m in mo if m[3] == 0}
    out = []
    c = sp.Symbol("c", real=True)
    for ev in envelope(lines, "min"):
        if ev[0] == "interval":
            continue
        g, keys = ev
        gv = sp.Rational(g.numerator, g.denominator)
        expr = sp.expand(sum(mo[k] * c ** k[0] * (c * gv) ** k[1] * (c * gv * (gv + 1)) ** k[2] for k in keys))
        cmin = min(k[0] + k[1] + k[2] for k in keys)
        out.append({"gamma": gv, "keys": keys, "eq": sp.factor(expr),
                    "c": [sp.simplify(x) for x in sp.solve(sp.cancel(expr / c**cmin), c) if x != 0]})
    return out


def regime_const(E):
    """P -> p0 != 0, F ~ T, Q ~ T^{-theta}: weight a - theta c (max); admissible iff theta >= 1 (Q = P_t of a bounded P)."""
    mo = monos(E, (Fs, Ps, Qs, Ss))
    lines = {m: (m[0], -m[2]) for m in mo if m[3] == 0}
    ev = envelope(lines, "max")
    ties = [{"theta": z, "admissible": z >= 1, "keys": k} for z, k in [e for e in ev if e[0] != "interval"]]
    tops = [e for e in ev if e[0] == "interval" and (e[1][1] is None or e[1][1] > 1)]
    # dominant face for theta >= 1: p0 free iff no monomial of it carries P
    face = tops[-1][2] if tops else []
    free = bool(face) and all(k[1] == 0 for k in face)
    return {"ties": ties, "face_theta_ge_1": face, "p0_free": free}


def regime_iter(E):
    """P = a T^-m, Q = a m T^{-m-1}, F ~ T^{1-m} (ln T at m = 1): weight (a_F - c) - m (a_F + b + c) (max), 0 < m <= 1."""
    mo = monos(E, (Fs, Ps, Qs, Ss))
    lines = {m: (Fraction(m[0] - m[2]), Fraction(-m[0] - m[1] - m[2])) for m in mo if m[3] == 0}
    a = sp.Symbol("a")
    out = []
    for ev in envelope(lines, "max", zmin=Fraction(0), zmax=Fraction(1), incl_max=True):
        if ev[0] == "interval":
            continue
        m, keys = ev
        mv = sp.Rational(m.numerator, m.denominator)
        expr = sp.expand(sum(mo[k] * Fs ** k[0] * a ** k[1] * (a * mv) ** k[2] for k in keys))
        out.append({"m": mv, "keys": keys, "eq": sp.factor(expr), "a": [x for x in sp.solve(sp.cancel(expr / a), a) if x != 0]})
    return out


def regime_big(E):
    """F = c e^{-pt} large: (F, P, Q) = F (1, -p, p^2); the top-degree part gives g(p)."""
    mo = monos(E, (Fs, Ps, Qs, Ss))
    p = sp.Symbol("p")
    top = max(m[0] + m[1] + m[2] for m in mo if m[3] == 0)
    g = sp.expand(sum(c_ * (-p) ** m[1] * (p**2) ** m[2] for m, c_ in mo.items() if m[3] == 0 and m[0] + m[1] + m[2] == top))
    return {"deg": top, "g": sp.factor(g), "roots_p": sp.roots(sp.Poly(g, p))}


def to_t(Nexpr):
    """eta^4 N as a polynomial E(F, P, Q; s), s = eta^2"""
    e = sp.Symbol("e")
    Nt = sp.expand(sp.expand(Nexpr.subs({F0: Fs, F1: Ps / e, F2: (Qs - Ps) / e**2, ETA: e})) * e**4)
    return sp.expand(Nt.subs(e, sp.sqrt(Ss))), Nt, e


# ---------------------------------------------------------------------------------------------------------------
# A1 reduction
# ---------------------------------------------------------------------------------------------------------------
def AB_factors():
    A = Fs * (Ps - Qs) - Ps**2
    B = (Fs**2 - 1) * Qs**2 + 2 * Fs * Ps**2 * Qs + (3 if MUT == "red-factor" else 2) * Fs * Ps**3 + 2 * Ps**4
    return A, B


def c_reduction():
    N = N_expr()
    E, Nt, e = to_t(N)
    pe = sp.Poly(Nt, e)
    odd = [pe.coeff_monomial(e**k) for k in (1, 3, 5, 7)]
    N0, N2, N4 = (pe.coeff_monomial(e**k) for k in (0, 2, 4))
    A, B = AB_factors()
    f0 = sp.expand(N0 + 2 * A * B)
    f2 = sp.expand(N2 - (Fs**2 * Ps**2 * Qs**2 + 4 * Fs * Ps**4 * Qs - 2 * Fs * Qs**3 + 4 * Ps**6 - 3 * Ps**2 * Qs**2))
    f4 = sp.expand(N4 - Ps**2 * (Ps**2 - Qs) * (Ps**2 + Qs))
    ok = f0 == 0 and f2 == 0 and f4 == 0 and all(o == 0 for o in odd) and pe.degree() == 4
    # N0 = 0 is A = 0 (F^2 = a + b eta) or B = 0; A = -(eta^2)(F F'' + F'^2) = -(eta^2/2)(F^2)''
    chk = sp.expand(A.subs({Ps: ETA * F1, Qs: ETA**2 * F2 + ETA * F1}) + ETA**2 * (Fs * F2 + F1**2)).subs(Fs, F0)
    ok = ok and sp.expand(chk) == 0
    check("reduction", ok,
          f"eta^4 N = N0 + eta^2 N2 + eta^4 N4, no odd powers (degree {pe.degree()} in eta); N0 = -2 A B with A = F(P - Q) - P^2 = -eta^2 (F F'' + F'^2), "
          f"B = (F^2 - 1) Q^2 + 2 F P^2 Q + 2 F P^3 + 2 P^4; N2 = {sp.factor(N2)}; N4 = P^2 (P^4 - Q^2); residuals {f0 == 0}, {f2 == 0}, {f4 == 0}")


# ---------------------------------------------------------------------------------------------------------------
# A2 planted equations
# ---------------------------------------------------------------------------------------------------------------
def c_planted():
    f = sp.Symbol("f")
    rows, ok = [], True
    t, T0 = sp.symbols("t T0")
    # PL1 log: E = Q, exact F = a + p0 t (P = p0)
    r = regime_const(Qs)
    ex = sp.simplify(sp.diff(sp.Symbol("a") + sp.Symbol("p0") * t, t, 2))
    pl1 = r["p0_free"] and ex == 0
    rows.append(f"PL1 E = Q (F = a + p0 ln eta): p0 free {r['p0_free']}, exact Q = {ex}")
    # PL2 non-power: E = Q^2 - 2 P^3, exact F = f0 + 2/T0, T0 = t0 - t, P = 2/T0^2
    a = regime_alg(Qs**2 - 2 * Ps**3, sp.Integer(0))
    Fex = 2 / (T0)
    Pex = -sp.diff(Fex, T0)
    Qex = -sp.diff(Pex, T0)
    ex2 = sp.simplify(Qex**2 - 2 * Pex**3)
    pl2 = len(a) == 1 and a[0]["gamma"] == 1 and a[0]["c"] == [2] and ex2 == 0
    rows.append(f"PL2 E = Q^2 - 2 P^3 (F - f0 = 2/(t0 - t)): code gamma = {a[0]['gamma'] if a else None}, c = {a[0]['c'] if a else None}; exact residual {ex2}")
    # PL3 iterated log: E = Q - P^2, exact P = 1/T0, F = -ln T0
    it = regime_iter(Qs - Ps**2)
    Pex3 = sp.Integer(1) / T0
    ex3 = sp.simplify(-sp.diff(Pex3, T0) - Pex3**2)  # Q = P_t = -dP/dT0
    pl3 = len(it) == 1 and it[0]["m"] == 1 and it[0]["a"] == [1] and ex3 == 0
    rows.append(f"PL3 E = Q - P^2 (F = -ln(t0 - t)): code m = {it[0]['m'] if it else None}, a = {it[0]['a'] if it else None}; exact residual {ex3}")
    # PL4 oscillation: E = Q - 2 al P + (al^2 + be^2) F, exact F = e^{al t} cos(be t)
    al, be = sp.Rational(1, 2), sp.Integer(3)
    r4 = regime_exp(Qs - 2 * al * Ps + (al**2 + be**2) * Fs, sp.Integer(0))
    Fex4 = sp.exp(al * t) * sp.cos(be * t)
    ex4 = sp.simplify(sp.diff(Fex4, t, 2) - 2 * al * sp.diff(Fex4, t) + (al**2 + be**2) * Fex4)
    rts = r4[0]["roots_p"] if r4 else {}
    cplx = sorted(rts, key=lambda z: sp.im(z))
    pl4 = len(r4) == 1 and set(rts) == {al + sp.I * be, al - sp.I * be} and ex4 == 0
    rows.append(f"PL4 E = Q - P + 9.25 F (F = e^(t/2) cos 3t): indicial roots {cplx}: complex pair, no real p; exact residual {ex4}")
    # PL5 double root: log factor
    r5 = regime_exp(Qs - 2 * al * Ps + al**2 * Fs, sp.Integer(0))
    rts5 = r5[0]["roots_p"] if r5 else {}
    Fex5 = sp.exp(al * t) * (1 + 2 * t)
    ex5 = sp.simplify(sp.diff(Fex5, t, 2) - 2 * al * sp.diff(Fex5, t) + al**2 * Fex5)
    pl5 = len(r5) == 1 and rts5 == {al: 2} and ex5 == 0
    rows.append(f"PL5 E = Q - P + F/4 (F = e^(t/2)(1 + 2t)): indicial root {rts5}: double, a factor T^r is allowed; exact residual {ex5}")
    # PL6 branch A at f generic and at f = 0: F^2 = a + b eta
    ra = regime_exp(Fs * (Ps - Qs) - Ps**2, f)
    ra0 = regime_exp(Fs * (Ps - Qs) - Ps**2, sp.Integer(0))
    gA = ra[0]["roots_p"] if ra else {}
    gA0 = ra0[0]["roots_p"] if ra0 else {}
    pl6 = gA == {1: 1, 0: 1} and gA0 == {sp.Rational(1, 2): 1, 0: 1}
    rows.append(f"PL6 A = F (P - Q) - P^2 (F^2 = a + b eta): roots {gA} at f != 0, {gA0} at f = 0 (F = sqrt(b eta))")
    ok = all((pl1, pl2, pl3, pl4, pl5, pl6))
    check("planted", ok, "; ".join(rows) + f"; each equal to the planted truth: {[pl1, pl2, pl3, pl4, pl5, pl6]}")


# ---------------------------------------------------------------------------------------------------------------
# A3 the table for N
# ---------------------------------------------------------------------------------------------------------------
def table_data():
    c33 = 3 if MUT == "n-c33" else 2
    E, _, _ = to_t(N_expr(c33))
    return E


def c_table():
    E = table_data()
    f = sp.Symbol("f")
    rows, ok = [], True
    # generic f
    ex = regime_exp(E, f)
    al = regime_alg(E, f)
    g_exp = ex[0]["g"] if len(ex) == 1 else None
    want_g = 2 * f * (f**2 - 1) * sp.Symbol("p") ** 5 * (sp.Symbol("p") - 1)
    ok_g = len(ex) == 1 and ex[0]["sigma_range"] == (0, None) and sp.simplify(g_exp - want_g) == 0 and ex[0]["roots_p"] == {1: 1, 0: 5}
    cc = al[0]["c"][0] if len(al) == 1 and al[0]["c"] else None
    ok_a = len(al) == 1 and al[0]["gamma"] == 1 and cc is not None and sp.simplify(cc - 2 * (1 - f**2) / f) == 0
    rows.append(f"f generic: exp g(p) = {ex[0]['g'] if ex else None} (face {ex[0]['deg'] if ex else None}, roots {ex[0]['roots_p'] if ex else None}); "
                f"alg gamma = {al[0]['gamma'] if al else None}, c = {cc} (= 2 (1 - f^2)/f)")
    ok = ok and ok_g and ok_a
    # f = 0
    ex0, al0 = regime_exp(E, sp.Integer(0)), regime_alg(E, sp.Integer(0))
    ok0 = (len(ex0) == 1 and ex0[0]["roots_p"] == {sp.Rational(1, 2): 1, 0: 5} and len(al0) == 1 and al0[0]["gamma"] == sp.Rational(1, 2)
           and sorted(al0[0]["c"]) == [-sp.Rational(3, 2), sp.Rational(3, 2)])
    rows.append(f"f = 0: exp roots {ex0[0]['roots_p'] if ex0 else None}; alg gamma = {al0[0]['gamma'] if al0 else None}, c = {al0[0]['c'] if al0 else None}")
    ok = ok and ok0
    # f = +-1
    for fv in (1, -1):
        exv = regime_exp(E, sp.Integer(fv))
        ties = [r for r in exv if r["kind"] == "tie"]
        verts = [r for r in exv if r["kind"] == "vertex"]
        top = [r for r in verts if r["sigma_range"][1] is None]
        okv = (len(ties) == 1 and ties[0]["p"] == 2 and ties[0]["c"] == [sp.Rational(2, 5) * fv] and len(top) == 1
               and top[0]["roots_p"] == {1: 1, -sp.Rational(1, 2): 1, 0: 4} and regime_alg(E, sp.Integer(fv)) == [])
        rows.append(f"f = {fv:+d}: tie sigma = {ties[0]['sigma'] if ties else None} (p = {ties[0]['p'] if ties else None}), c = {ties[0]['c'] if ties else None} "
                    f"({ties[0]['eq'] if ties else None}); sigma > 1 face roots {top[0]['roots_p'] if top else None}; no algebraic balance")
        ok = ok and okv
    # P -> p0
    rc = regime_const(E)
    okc = (not any(t["admissible"] for t in rc["ties"])) and not rc["p0_free"] and all(k[1] > 0 for k in rc["face_theta_ge_1"])
    rows.append(f"P -> p0: ties {[(str(t['theta']), t['admissible']) for t in rc['ties']]}; dominant face for theta >= 1: {rc['face_theta_ge_1']} (carries P^4: p0 = 0 forced)")
    ok = ok and okc
    # iterated log
    ri = regime_iter(E)
    oki = ri == []
    rows.append(f"F ~ T^(1-m), ln T (P = a T^-m, 0 < m <= 1): ties {[str(r['m']) for r in ri]} (none: the dominant monomial F^2 P^4 stands alone)")
    ok = ok and oki
    # big F
    rb = regime_big(E)
    okb = rb["roots_p"] == {-sp.Rational(1, 2): 1, sp.Rational(2, 5): 1, 0: 4}
    rows.append(f"F = c e^(-pt) large: g(p) = {rb['g']}: p = 2/5 (F ~ eta^(-2/5)); p = -1/2 belongs to F ~ sqrt(eta) (A = 0)")
    ok = ok and okb
    check("table", ok, " | ".join(rows))


# ---------------------------------------------------------------------------------------------------------------
# A4 a C^1 solution with F'(0) = g != 0 is the analytic family
# ---------------------------------------------------------------------------------------------------------------
def c_ift_row1():
    N = N_expr()
    f, g, x, e = sp.symbols("f g x e")
    P = sp.Poly(N, F2)
    a3, a2, a1, a0 = (sp.expand(c.subs({F0: f, F1: g, ETA: e})) for c in P.all_coeffs())
    at0 = [sp.expand(c.subs(e, 0)) for c in (a3, a2, a1, a0)]
    k = 3 if MUT == "ift-sq" else 2  # mutation: the perfect square's coefficient
    ok = at0[0] == 0 and at0[1] == 0
    ok = ok and sp.expand(at0[2] - 2 * g**2 * f * (f**2 - 1)) == 0 and sp.expand(at0[3] - 2 * g**4 * (f**2 - 1)) == 0
    # F'' = x: roots of N as eta -> 0 with F' -> g: one finite root x0 = -g^2/f; the other two are -g/eta + O(eta^-1/2)
    x0 = sp.simplify(-at0[3] / at0[2])
    ok = ok and sp.simplify(x0 + g**2 / f) == 0
    # the part a3 F''^2 + a2 F'' + a1 (orders eta^2, eta, 1) is 2 f (f^2 - 1) (eta F'' + g)^2
    quad = sp.expand(sp.Poly(a3, e).coeff_monomial(e**2) * (e * x) ** 2 + sp.Poly(a2, e).coeff_monomial(e) * (e * x) + at0[2])
    ok = ok and sp.expand(quad - k * f * (f**2 - 1) * (e * x + g) ** 2) == 0
    check("ift_row1", ok,
          f"at eta = 0: a3 = a2 = 0, a1 = 2 g^2 f (f^2 - 1), a0 = 2 g^4 (f^2 - 1); the root of the cubic that stays finite is F'' -> -g^2/f (N_F'' = a1 != 0 for g != 0, f not in {{0, +-1}}), "
          f"the other two are the double root of 2 f (f^2 - 1)(eta F'' + g)^2 (the part a3 F''^2 + a2 F'' + a1): F'' ~ -g/eta, F' ~ -g ln eta unbounded: "
          f"a real C^1 solution with F'(0) = g != 0 has F'' -> -g^2/f, and the analytic family is the only one ({ok})")


# ---------------------------------------------------------------------------------------------------------------
# B1 the 15 flows that end at the floor; B2 branch II orbits with P -> 0
# ---------------------------------------------------------------------------------------------------------------
FLOOR_PTS = [(0.25, 30), (0.25, 100), (0.25, 300), (0.25, 1000), (0.25, 3000), (0.5, 100), (0.5, 300), (0.5, 1000), (0.5, 3000), (0.75, 1000),
             (0.75, 3000), (-0.5, -3000), (-0.5, -1000), (-0.5, -300), (-0.5, -100)]


def crate_json(args):
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, env=dict(os.environ, RAYON_NUM_THREADS="2"))
    if p.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, args))}: exit {p.returncode}: {p.stderr[-300:]}")
    return json.loads(p.stdout.strip().splitlines()[-1])


def branch2_rate(F, P, sign_root):
    """branch II root of B = (F^2 - 1) Q^2 + 2 F P^2 Q + 2 F P^3 + 2 P^4 = 0: Q = (F P^2 -+ sqrt(D))/(1 - F^2), D = P^3 (F^2 P + 2 (1 - F^2)(F + P))"""
    D = P**3 * (F * F * P + 2 * (1 - F * F) * (F + P))
    if D < 0:
        return None
    return (F * P * P + sign_root * np.sqrt(D)) / (1 - F * F)


def E_resid_numpy(Eexpr):
    return sp.lambdify((Fs, Ps, Qs, Ss), Eexpr, "numpy")


def floor_flow(fi, c, sign_root, tmin=-9000.0):
    j = crate_json(["walk", fi, c])
    assert j["class"] == "FLOOR", j["class"]
    F, F1_, F2_ = [v[0] for v in j["floor"][-1]]
    x = j["x_last"]
    P, Q = x * F1_, x * x * F2_ + x * F1_
    t0 = float(np.log(x))

    # work with F > 0 (the mirror is exact); the fold of B is h = F^2 P + 2 (1 - F^2)(F + P) = 0 (D = P^3 h)
    sgn = 1.0 if F > 0 else -1.0
    y0 = [abs(F), abs(P)]

    def hfun(y):
        return y[0] ** 2 * y[1] + 2 * (1 - y[0] ** 2) * (y[0] + y[1])

    def rhs_pos(t, y):
        D = y[1] ** 3 * hfun(y)
        return [y[1], (y[0] * y[1] ** 2 + sign_root * np.sqrt(max(D, 0.0))) / (1 - y[0] ** 2)]

    def ev_D(t, y):
        return hfun(y)
    ev_D.terminal = True
    ev_D.direction = -1
    sol = solve_ivp(rhs_pos, [t0, tmin], y0, method="DOP853", rtol=1e-12, atol=1e-30, events=ev_D, dense_output=True)
    out = {"t0": t0, "F0": F, "P0": P, "Q0": Q, "tend": float(sol.t[-1]), "yend": sol.y[:, -1].tolist(),
           "fold": bool(len(sol.t_events[0])), "sol": sol, "sgn": sgn}
    return out


def c_floor15():
    E, _, _ = to_t(N_expr())
    En = E_resid_numpy(E)
    sr = +1.0 if MUT == "floor-sign" else -1.0  # mutation: the other root of B
    rows, ok = [], True
    res = {}
    for fi, c in FLOOR_PTS:
        r = floor_flow(fi, c, sr)
        res[(fi, c)] = r
    # (a) at the floor each state is on branch II with Q < 0 (sign of P): relative B residual with the stored Q
    worst_b, worst_s = 0.0, 0.0
    tfold = {}
    for (fi, c), r in res.items():
        F, P, Q = r["F0"], r["P0"], r["Q0"]
        B = (F * F - 1) * Q * Q + 2 * F * P * P * Q + 2 * F * P**3 + 2 * P**4
        scale = abs((F * F - 1) * Q * Q) + abs(2 * F * P * P * Q) + abs(2 * F * P**3) + 2 * P**4
        worst_b = max(worst_b, abs(B) / scale)
        # (b) the neglected s-terms along the path: |s N2 + s^2 N4| / |N0| at the floor t0 and at the fold
        sol = r["sol"]
        for t in (r["t0"], r["tend"]):
            y = sol.sol(t) if t >= sol.t[-1] else sol.y[:, -1]
            Fv, Pv = r["sgn"] * y[0], r["sgn"] * y[1]
            Qv = r["sgn"] * branch2_rate(y[0], y[1], sr) if branch2_rate(y[0], y[1], sr) is not None else 0.0
            sv = np.exp(2 * t)
            n_full = En(Fv, Pv, Qv, sv)
            n_aut = En(Fv, Pv, Qv, 0.0)
            worst_s = max(worst_s, abs(n_full - n_aut) / (abs(Pv) ** 3 * abs(Fv) + abs(Pv) ** 4 + 1e-300))
        tfold[(fi, c)] = r["tend"]
    allfold = all(r["fold"] for r in res.values())
    rng = (min(r["tend"] for r in res.values()), max(r["tend"] for r in res.values()))
    # (c) the law P^(-1/2)(t) = P0^(-1/2) + (sqrt(kappa)/2)(t - t0), kappa = 2 F/(1 - F^2), ten e-folds below the floor, for P0 < 5e-4
    lawdev, nlaw = 0.0, 0
    for (fi, c), r in res.items():
        if abs(r["P0"]) < 5e-4:
            sol = r["sol"]
            t1 = r["t0"] - 10.0
            kap = 2 * abs(r["F0"]) / (1 - r["F0"] ** 2)
            pred = abs(r["P0"]) ** -0.5 + np.sqrt(kap) / 2 * (t1 - r["t0"])
            lawdev = max(lawdev, abs(sol.sol(t1)[1] ** -0.5 / pred - 1))
            nlaw += 1
    mirror = max(abs(res[(0.5, abs(c))]["tend"] - res[(-0.5, -abs(c))]["tend"]) for c in (100, 300, 1000, 3000))
    ok = worst_b < 1e-9 and allfold and worst_s < 1e-9 and lawdev < 0.01 and mirror < 1e-9 and rng[1] < -14.0 and rng[0] > -1000.0 and nlaw == 4
    tab = "; ".join(f"({fi:g}, {c:g}): P0 {r['P0']:.3g}, t_fold {r['tend']:.2f}" for (fi, c), r in res.items() if fi > 0)
    check("floor15", ok, f"15 of 15 flows continued below the floor along branch II (the root of B with Q < 0), all reach the fold D = 0 of B at t_fold in [{rng[0]:.2f}, {rng[1]:.2f}] "
          f"(eta_fold = e^t_fold): {allfold}; the stored Q satisfies B = 0 to {worst_b:.2e} relative; the neglected s-terms are <= {worst_s:.2e} of the leading terms; "
          f"P^(-1/2) linear in t with slope sqrt(kappa)/2 (kappa = 2F/(1 - F^2)) to {lawdev:.4f} ten e-folds below the floor ({nlaw} points with |P0| < 5e-4); mirror (F -> -F) differs by {mirror:.1e}. {tab}")


def c_iia():
    sr = -1.0 if MUT == "iia-sign" else +1.0  # mutation: the repelling root
    rows, ok = [], True
    worst = 0.0
    out = []
    for f0, P0 in ((0.5, 1e-3), (0.25, 1e-4), (0.75, 1e-3)):
        def rhs(t, y):
            r = branch2_rate(y[0], y[1], sr)
            return [y[1], r if r is not None else np.nan]
        t0, tend = -13.8, -4.0e5
        sol = solve_ivp(rhs, [t0, tend], [f0, P0], method="DOP853", rtol=1e-12, atol=1e-40, dense_output=True)
        fT, pT = sol.y[0, -1], sol.y[1, -1]
        kap = 2 * fT / (1 - fT * fT)
        # P ~ 4 / (kappa T^2): P T^2 kappa / 4 -> 1 with O(1/T) corrections; (F - f_inf) T kappa / 4 -> 1
        T = -sol.t[-1]
        ratio = pT * T * T * kap / 4
        # the fit of the T^-2 coefficient with the shift: P^(-1/2) is linear in T: slope sqrt(kappa)/2
        ta, tb_ = -2.0e5, -4.0e5
        sl = (sol.sol(tb_)[1] ** -0.5 - sol.sol(ta)[1] ** -0.5) / (ta - tb_)
        slr = sl / (np.sqrt(kap) / 2)
        # F - f_inf = c / T with c = 2 (1 - f^2)/f: c from F at T = 2e5 and 4e5, f_inf = F(T = 4e5)
        cfit = (sol.sol(ta)[0] - sol.sol(tb_)[0]) / (1 / (-ta) - 1 / (-tb_))
        cpred = 2 * (1 - fT * fT) / fT
        out.append((f0, P0, fT, ratio, slr, cfit / cpred))
        worst = max(worst, abs(ratio - 1), abs(slr - 1), abs(cfit / cpred - 1))
    ok = bool(worst < 0.01)
    check("iia_exists", ok, "orbits of branch II with Q > 0 started at t = -13.8 (F, P) = (0.5, 1e-3), (0.25, 1e-4), (0.75, 1e-3), walked to t = -4e5: "
          + "; ".join(f"f_inf {fT:.5f}: P T^2 kappa/4 = {ratio:.4f}, slope of P^(-1/2) over sqrt(kappa)/2 = {slr:.4f}, c from F over 2 (1 - f^2)/f = {cr:.4f}" for (_, _, fT, ratio, slr, cr) in out)
          + f"; worst deviation from the dominant balance P = 4/(kappa T^2), F - f = c/T is {worst:.4f} (F - f ~ 2 (1 - f^2)/(f |ln eta|): F' ~ 1/(eta ln^2 eta), not C^1)")


# ---------------------------------------------------------------------------------------------------------------
# C the curve kappa = F^2 - eta^2 - 1 = 0
# ---------------------------------------------------------------------------------------------------------------
def coef_lambdas(c33=2):
    N = N_expr(c33)
    P = sp.Poly(N, F2)
    return [sp.lambdify((F0, F1, ETA), c, "mpmath") for c in P.all_coeffs()]


def c_kappa_symbolic():
    c33 = 3 if MUT == "n-c33" else 2
    N = N_expr(c33)
    P = sp.Poly(N, F2)
    a3, a2, a1, a0 = P.all_coeffs()
    F, e = sp.symbols("F e", positive=True)
    g = sp.Symbol("g", real=True)
    # a3 = 2 F e^2 kappa
    ok3 = sp.expand(a3.subs({F0: F, ETA: e}) - 2 * F * e**2 * (F**2 - e**2 - 1)) == 0
    # on kappa = 0: a2 = 2 g e^2 (2 g (e^2 + 1) - F e)
    a2k = sp.expand(a2.subs({F0: F, F1: g, ETA: e}).subs(F, sp.sqrt(e**2 + 1)))
    ok2 = sp.simplify(a2k - 2 * g * e**2 * (2 * g * (e**2 + 1) - sp.sqrt(e**2 + 1) * e)) == 0
    Fk = sp.sqrt(e**2 + 1)
    ge = e / (2 * Fk)  # the nonzero root of a2 on kappa = 0
    ok_e = sp.simplify(a2k.subs(g, ge)) == 0
    kappap = sp.simplify(2 * Fk * ge - 2 * e)  # kappa' = 2 F F' - 2 eta
    ok_kp = sp.simplify(kappap + e) == 0
    alpha = 2 * Fk * e**2
    beta = sp.simplify(sp.diff(a2.subs({F0: Fk, ETA: e}), F1).subs(F1, ge))
    ok_b = sp.simplify(beta - 2 * Fk * e**3) == 0
    lam_k = sp.simplify(alpha * kappap)  # d(kappa)/dtau = kappa' a3
    ok_l = sp.simplify(lam_k + beta) == 0
    a1e = sp.simplify(a1.subs({F0: Fk, F1: ge, ETA: e}))
    ok_a1 = sp.simplify(a1e - e**6 * (e**2 + 2) / (4 * Fk**3)) == 0
    # the monic cubic w^3 + a2 w^2 + a1 a3 w + a0 a3^2 (w = a3 F''), scaled kappa = -s^2, y = F' - F'_e = s Y, w = s Om: leading order s^3 [Om^3 + beta Y Om^2 - a1 alpha Om]
    s, Y, Om, A1, AL, BE = sp.symbols("s Y Om A1 AL BE", positive=True)
    cub = Om**3 * s**3 + (BE * s * Y) * (Om * s) ** 2 + (A1 * (-AL * s**2)) * Om * s
    lead = sp.expand(cub / s**3)
    ok_cub = sp.simplify(lead - (Om**3 + BE * Y * Om**2 - A1 * AL * Om)) == 0
    # the roots Om = 0, Om = (-BE Y +- sqrt(BE^2 Y^2 + 4 A1 AL))/2; dY/dtau = Om + (BE/2) Y on the escaping root equals (1/2) sqrt(BE^2 Y^2 + 4 A1 AL)
    om = (-BE * Y - sp.sqrt(BE**2 * Y**2 + 4 * A1 * AL)) / 2  # root that is -BE Y for Y > 0 large
    ep = sp.simplify(om + BE * Y / 2)
    Ydot = -ep  # for the other root (Y < 0 escaping, +): Om_+ + BE Y/2 = +(1/2) sqrt(.)
    ok_ode = sp.simplify(Ydot - sp.sqrt(BE**2 * Y**2 + 4 * A1 * AL) / 2) == 0
    # exact solution Y = (2 sqrt(A1 AL)/BE) sinh(BE (tau - tau0)/2)
    tau, tau0 = sp.symbols("tau tau0")
    Ysol = 2 * sp.sqrt(A1 * AL) / BE * sp.sinh(BE * (tau - tau0) / 2)
    ok_sinh = sp.simplify(sp.expand(sp.diff(Ysol, tau) ** 2 - (BE**2 * Ysol**2 + 4 * A1 * AL) / 4).rewrite(sp.exp)) == 0
    # y_inf = (sqrt(A1 AL)/BE) sqrt(kappa_z), kappa_z = |kappa| where y = 0
    coef = sp.simplify(sp.sqrt(a1e * alpha) / beta)
    ok_c = sp.simplify(coef - e * sp.sqrt(e**2 + 2) / (2 * sp.sqrt(2) * (e**2 + 1))) == 0
    ok = all((ok3, ok2, ok_e, ok_kp, ok_b, ok_l, ok_a1, ok_cub, ok_ode, ok_sinh, ok_c))
    check("kappa_symbolic", ok,
          f"a3 = 2 F eta^2 kappa: {ok3}; on kappa = 0, a2 = 2 g eta^2 (2 g (eta^2 + 1) - F eta): {ok2}, zeros g = 0 and g_e = eta/(2F): {ok_e}; kappa' = -eta there: {ok_kp}; "
          f"beta = da2/dg = 2 F eta^3: {ok_b}; the two eigenvalues of the desingularized flow (eta', F', g') = (a3, g a3, w), w^3 + a2 w^2 + a1 a3 w + a0 a3^2 = 0, equal -2 F eta^3 (1:1 resonance): {ok_l}; "
          f"a1(E) = eta^6 (eta^2 + 2)/(4 F^3) != 0: {ok_a1}; scaled cubic Om^3 + beta Y Om^2 - a1 alpha Om: {ok_cub}; dY/dtau = (1/2) sqrt(beta^2 Y^2 + 4 a1 alpha): {ok_ode}, "
          f"solved by Y = (2 sqrt(a1 alpha)/beta) sinh(beta (tau - tau0)/2): {ok_sinh}; y_inf = c sqrt(|kappa_z|), c = eta sqrt(eta^2 + 2)/(2 sqrt(2) F^2): {ok_c}")


KPTS = [(1.5, 3000), (2.0, 3000), (-2.0, -3000)]


def wroot(a, w0, dps):
    a3, a2, a1, a0 = a
    w = w0
    tol = mp.mpf(10) ** (-(dps - 8))
    for _ in range(80):
        G = ((w + a2) * w + a1 * a3) * w + a0 * a3**2
        dG = (3 * w + 2 * a2) * w + a1 * a3
        step = G / dG
        w -= step
        if abs(step) <= tol * (abs(w) + mp.mpf(10) ** (-80)):
            break
    return w


def kappa_cross(fi, c, h, delta=1e-4, tau_max=80, dps=50):
    """walk (crate, double-double) to eta* + delta, then the desingularized flow (eta, F, g)' = (a3, g a3, w) in tau, RK4 step h, at dps digits"""
    mp.mp.dps = dps
    co = coef_lambdas()
    j = crate_json(["walk", fi, c])
    xs = mp.mpf(j["xstar"])
    h = h / (2 * mp.sqrt(xs**2 + 1) * xs**3)  # h is relative to the rate beta = 2 F eta^3 of the approach to kappa = 0
    x0 = float(xs + mp.mpf(delta))
    jj = crate_json(["walk", fi, c, repr(x0), 30, "1e-32", 0.5])
    s = [mp.mpf(v[0]) + mp.mpf(v[1]) for v in jj["state"]]
    x = mp.mpf(jj["x"])
    f, g, f2 = s
    st = {"w": co[0](f, g, x) * f2}
    sgn = 1 if f > 0 else -1  # the flow (a3, g a3, w) runs inward for F > 0; for F < 0 a3 changes sign, so tau is reversed

    def coefs(f_, g_, x_):
        return [cc(f_, g_, x_) for cc in co]

    def rhs(yv):
        a = coefs(yv[1], yv[2], yv[0])
        w = wroot(a, st["w"], dps)
        if MUT == "cross-root":  # mutation: follow the third root (the finite root -a0/a1) in place of the escaping one
            w = -a[3] * a[0] / a[2]
        return [sgn * a[0], sgn * yv[2] * a[0], sgn * w], w, a
    y = [x, f, g]
    hist = []
    i = 0
    stop = mp.mpf(10) ** (-(dps - 22))  # |kappa| below this: the end (kappa carries dps - ~1 digits of F^2 - eta^2 - 1)
    while True:
        k1, w, a = rhs(y)
        kap = y[1] ** 2 - y[0] ** 2 - 1
        hist.append((float(i * h), y[0], y[1], y[2], kap, y[2] - y[0] / (2 * y[1]), w / a[0] if a[0] != 0 else mp.inf))
        if abs(kap) < stop or i * h > tau_max:
            break
        st["w"] = w
        k2, w2, _ = rhs([y[m] + h / 2 * k1[m] for m in range(3)])
        st["w"] = w2
        k3, w3, _ = rhs([y[m] + h / 2 * k2[m] for m in range(3)])
        st["w"] = w3
        k4, w4, _ = rhs([y[m] + h * k3[m] for m in range(3)])
        y = [y[m] + h / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]) for m in range(3)]
        st["w"] = w4
        i += 1
    k1, w, a = rhs(y)
    return {"xs": xs, "walk": jj, "end": y, "F2": w / a[0], "hist": hist, "a": a, "j": j}


def kz_pred(res):
    """y_inf predicted from the point where y crosses 0: y_inf = c sqrt(|kappa_z|), c at the end point, kappa_z by interpolation between steps"""
    hist = res["hist"]
    kz = None
    for prev, cur in zip(hist[:-1], hist[1:]):
        if prev[5] * cur[5] < 0:
            lam = (0 - prev[5]) / (cur[5] - prev[5])
            kz = abs(prev[4]) * (abs(cur[4]) / abs(prev[4])) ** lam
            break
    if kz is None:
        return None, None
    x, f = res["end"][0], res["end"][1]
    cc = x * mp.sqrt(x**2 + 2) / (2 * mp.sqrt(2) * f**2)
    return cc * mp.sqrt(kz), kz


def c_kappa_cross():
    rows, ok = [], True
    outs = {}
    for fi, c in KPTS:
        r1 = kappa_cross(fi, c, mp.mpf("0.02"))
        r2 = kappa_cross(fi, c, mp.mpf("0.01"))
        x, f, g = r1["end"]
        kap = f**2 - x**2 - 1
        ge = x / (2 * f)
        yinf = g - ge
        pred, kz = kz_pred(r1)
        x2, f2_, g2 = r2["end"]
        d_h = max(abs(x - x2) / abs(x), abs(g - g2) / abs(g), abs(r1["F2"] - r2["F2"]) / abs(r1["F2"]))
        # the first-pass estimate and the refined (R <= 1e-8) estimate of the locator
        ref = crate_json(["scan", fi, c])["ref"]
        sgn = 1 if fi > 0 else -1
        near = abs(x - mp.mpf(ref["xstar"]))
        sign_ok = (sgn * yinf > 0)
        rel = abs(abs(yinf) / abs(pred) - 1) if pred is not None else mp.inf
        N_res = mp.mpf(0)
        co = coef_lambdas()
        a = [cc(f, g, x) for cc in co]
        N_res = abs(((a[0] * r1["F2"] + a[1]) * r1["F2"] + a[2]) * r1["F2"] + a[3])
        N_scale = abs(a[0] * r1["F2"] ** 3) + abs(a[1] * r1["F2"] ** 2) + abs(a[2] * r1["F2"]) + abs(a[3])
        outs[(fi, c)] = dict(x=x, f=f, g=g, kap=kap, yinf=yinf, pred=pred, rel=rel, F2=r1["F2"], d_h=d_h, near=near, nres=N_res / N_scale)
        cc_ = x * mp.sqrt(x**2 + 2) / (2 * mp.sqrt(2) * f**2)
        F2_lin = -(1 if fi > 0 else -1) * cc_ * x / mp.sqrt(kz) if kz is not None else None  # information: y linear through kappa = 0, F'' = -c eta/sqrt(kappa_z)
        outs[(fi, c)]["F2_lin"] = F2_lin
        pt_ok = (abs(kap) < mp.mpf("1e-26") and sign_ok and rel < mp.mpf("2e-3") and d_h < mp.mpf("1e-7") and near < mp.mpf("1e-8")
                 and N_res / N_scale < mp.mpf("1e-30") and abs(r1["F2"]) < 1e5)
        if MUT == "cross-root":
            pt_ok = pt_ok
        ok = ok and pt_ok
        rows.append(f"({fi:g}, {c:g}): eta_kappa = eta*(crate) + {mp.nstr(x - r1['xs'], 6)}, kappa = {mp.nstr(kap, 3)}, F = {mp.nstr(f, 12)}, F' = {mp.nstr(g, 12)} = eta/(2F) + {mp.nstr(yinf, 6)}, "
                    f"F'' = {mp.nstr(r1['F2'], 10)}, y_inf predicted {mp.nstr(pred, 6) if pred is not None else None} (kappa_z = {mp.nstr(kz, 4) if kz is not None else None}): "
                    f"ratio {mp.nstr(abs(yinf) / abs(pred), 6) if pred is not None else None}; F'' from y linear through kappa = 0 (-c eta/sqrt(kappa_z), information): {mp.nstr(F2_lin, 8) if F2_lin is not None else None}, ratio {mp.nstr(r1['F2'] / F2_lin, 6) if F2_lin is not None else None}; step 0.02/beta vs 0.01/beta: {mp.nstr(d_h, 2)}; |eta_kappa - xstar_ref| = {mp.nstr(near, 3)}; N/scale {mp.nstr(N_res / N_scale, 2)}")
    # mirror
    a_, b_ = outs[(2.0, 3000)], outs[(-2.0, -3000)]
    mir = max(abs(a_["x"] - b_["x"]), abs(a_["f"] + b_["f"]), abs(a_["g"] + b_["g"]), abs(a_["F2"] + b_["F2"]) / abs(a_["F2"]))
    ok = ok and mir < mp.mpf("1e-12")
    check("kappa_cross", ok, "; ".join(rows) + f"; mirror (2, 3000) against (-2, -3000): {mp.nstr(mir, 2)}")


def physical_ode(fi, c, h_rel, dps=50, direction=+1, dist_max="1e-3"):
    """F'' = the root of N tracked by Newton from the crossing state of kappa_cross; RK4 in eta with step max(1e-12, h_rel * distance).
    direction +1: upward to the state the crate gave at eta* + 1e-4 (the retrace); -1: downward from the crossing, dist_max below it (information only)."""
    mp.mp.dps = dps
    r = kappa_cross(fi, c, mp.mpf("0.02"), dps=dps)
    co = coef_lambdas()
    x0, f0, g0 = r["end"]
    st = {"x": r["F2"]}

    def xroot(a, xg):
        a3, a2, a1, a0 = a
        xx = xg
        for _ in range(80):
            G = ((a3 * xx + a2) * xx + a1) * xx + a0
            dG = (3 * a3 * xx + 2 * a2) * xx + a1
            stp = G / dG
            xx -= stp
            if abs(stp) <= mp.mpf(10) ** (-(dps - 10)) * abs(xx):
                break
        return xx

    def rp(eta_, Y):
        a = [cc(Y[0], Y[1], eta_) for cc in co]
        xx = -a[3] / a[2] if MUT == "retrace-root" else xroot(a, st["x"])  # mutation: the root -a0/a1 in place of the tracked one
        st["x"] = xx
        return [Y[1], xx]
    eta_ = x0
    Y = [f0, g0]
    target = mp.mpf(r["walk"]["x"]) if direction > 0 else x0 - mp.mpf(dist_max)
    h0 = mp.mpf("1e-12")
    n = 0
    marks = [mp.mpf(10) ** (-k) for k in (9, 8, 7, 6)]
    snap = []
    while (target - eta_) * direction > 0:
        dist = abs(eta_ - x0)
        h = direction * max(h0, mp.mpf(h_rel) * dist)
        if (target - (eta_ + h)) * direction < 0:
            h = target - eta_
        k1 = rp(eta_, Y)
        k2 = rp(eta_ + h / 2, [Y[0] + h / 2 * k1[0], Y[1] + h / 2 * k1[1]])
        k3 = rp(eta_ + h / 2, [Y[0] + h / 2 * k2[0], Y[1] + h / 2 * k2[1]])
        k4 = rp(eta_ + h, [Y[0] + h * k3[0], Y[1] + h * k3[1]])
        Y = [Y[0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), Y[1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])]
        eta_ += h
        n += 1
        st["x"] = rp(eta_, Y)[1]
        while marks and abs(eta_ - x0) >= marks[0] and direction < 0:
            snap.append((marks[0], Y[1] - eta_ / (2 * Y[0]), st["x"], Y[0] ** 2 - eta_**2 - 1))
            marks.pop(0)
    out = {"n": n, "end": [eta_, Y[0], Y[1], st["x"]], "snap": snap, "r": r}
    return out


def c_kappa_retrace():
    """from the crossing state (kappa = -1e-28 on the finite root, F'' = -a1/a2) integrate the physical ODE in eta upward to the state the crate gave
    at eta* + 1e-4 on the escaping root: the two roots are one analytic curve, with no desingularization in the integration"""
    rows, ok = [], True
    for fi, c in KPTS[:2]:
        A = physical_ode(fi, c, "0.01")
        B = physical_ode(fi, c, "0.005")
        st = [mp.mpf(v[0]) + mp.mpf(v[1]) for v in A["r"]["walk"]["state"]]
        ea, fa, ga, xa = A["end"]
        eb, fb, gb, xb = B["end"]
        dA = max(abs(fa - st[0]) / abs(st[0]), abs(ga - st[1]) / abs(st[1]), abs(xa - st[2]) / abs(st[2]))
        dB = max(abs(fb - st[0]) / abs(st[0]), abs(gb - st[1]) / abs(st[1]), abs(xb - st[2]) / abs(st[2]))
        pt_ok = dA < mp.mpf("1e-7") and dB < mp.mpf("1e-7") and abs(dA - dB) < mp.mpf("1e-9") and A["end"][0] == B["end"][0]
        ok = ok and pt_ok
        rows.append(f"({fi:g}, {c:g}): {A['n']} steps (step 1% of the distance) upward from kappa = {mp.nstr(A['r']['end'][1] ** 2 - A['r']['end'][0] ** 2 - 1, 3)} to eta* + 1e-4: "
                    f"F, F', F'' differ from the crate's state by {mp.nstr(dA, 3)} (step 0.5%: {mp.nstr(dB, 3)})")
    info = []
    D = physical_ode(1.5, 3000, "0.005", direction=-1, dist_max="1e-6")
    info.append("below the crossing at (1.5, 3000), the tracked root (information only, a fold of the cubic in w is passed near 5e-9 and the tracker may change root there): "
                + ", ".join(f"d = {mp.nstr(s[0], 1)}: F' - F'_e = {mp.nstr(s[1], 4)}, F'' = {mp.nstr(s[2], 7)}, kappa = {mp.nstr(s[3], 3)}" for s in D["snap"]))
    check("kappa_retrace", ok, "; ".join(rows) + ". " + info[0])


# ---------------------------------------------------------------------------------------------------------------
CHECKS = [("reduction", c_reduction), ("planted", c_planted), ("table", c_table), ("ift_row1", c_ift_row1), ("floor15", c_floor15),
          ("iia_exists", c_iia), ("kappa_symbolic", c_kappa_symbolic), ("kappa_cross", c_kappa_cross), ("kappa_retrace", c_kappa_retrace)]
MUTATIONS = {
    "red-factor": (["reduction"], "B with 3 F P^3 in place of 2 F P^3"),
    "bal-weight": (["planted"], "the weight of Q in T is g + 1 in place of g + 2 in the algebraic regime"),
    "n-c33": (["table", "kappa_symbolic"], "N with the coefficient 3 in place of 2 on F^3 F''^3 eta^2 (det_classify.conical_N(c33=3))"),
    "ift-sq": (["ift_row1"], "the perfect square's coefficient 3 f (f^2 - 1) in place of 2 f (f^2 - 1)"),
    "floor-sign": (["floor15"], "the other root of B (Q > 0) for the continuation below the floor"),
    "iia-sign": (["iia_exists"], "the other root of B (Q < 0) for the orbits with P -> 0"),
    "cross-root": (["kappa_cross"], "the flow follows the root -a0 a3/a1 in place of the escaping root"),
    "retrace-root": (["kappa_retrace"], "the retrace takes the root -a0/a1 in place of the tracked root"),
}


def run_controls():
    logdir = OPTS.get("logdir", ".")
    allok = True
    for name, (targets, what) in MUTATIONS.items():
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--only={','.join(targets)}"]
        if "dry-controls" in OPTS:
            print("  ", " ".join(cmd))
            continue
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        txt = p.stdout + p.stderr
        fired = p.returncode != 0 and all(f"[FAIL] {t}" in txt for t in targets)
        extra = [ln for ln in txt.splitlines() if ln.startswith("[FAIL]") and not any(ln.startswith(f"[FAIL] {t}:") for t in targets)]
        allok &= fired and not extra
        print(f"[{'PASS' if fired and not extra else 'FAIL'}] control {name} ({what}): exit {p.returncode}, fails its targets {targets}: {fired}, others: {extra}, {time.time() - t0:.0f} s", flush=True)
        with open(os.path.join(logdir, f"control_{name}.log"), "w") as fh:
            fh.write(txt)
    return allok


def main():
    t0 = time.time()
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            try:
                fn()
            except Exception as ex:  # a check that raises has failed
                import traceback
                traceback.print_exc()
                check(name, False, f"raised {type(ex).__name__}: {ex}")
            print(f"    ({name}: {time.time() - t1:.1f} s)", flush=True)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass in {time.time() - t0:.0f} s" + (f"; failed: {bad}" if bad else ""))
    ctrl_ok = True
    if MUT is None and ONLY is None and "no-controls" not in OPTS:
        ctrl_ok = run_controls()
    sys.exit(0 if not bad and ctrl_ok else 1)


if __name__ == "__main__":
    main()
