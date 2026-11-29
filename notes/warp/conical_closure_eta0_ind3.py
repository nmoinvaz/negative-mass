#!/usr/bin/env python3
"""The order of F that the leading coefficients of O+ and O- need on #349's generic family (issue #477).

Metric ds^2 = -dt^2 + (dx + u dt)^2 + d rho^2 + rho^2 d phi^2, u = F(x/rho), eta = x/rho. Where det R_3 = 0 the Ricci tensor
is R = (k m + m k)/4 for two covectors, and rho^3 O+-, the coefficients of dt ^ dx ^ d rho in k ^ dk and m ^ dm with
k_rho = m_rho = u_rho, are evaluated at rho = 1, x = eta. On the generic analytic family F(0) = f not in {0, +-1},
F'(0) = g, conical_closure_eta0.md (#349) prints O+ = -2 g^3 (f^2 + 1)/(f^2 - 1) eta^3 + ... and O- = -8 g (f^2 - 1)/eta + ...
and says the leading coefficient of O+ needs F through eta^6 (a_6), of O- through eta^3 (a_3), "the first truncations at
which this code's series class certifies the coefficient": an upper bound. #428 measured the known order on the
F(0) = +-1 and even families; the generic family was not measured.

Measured here. "O+ computed from F through a_m": replace a_j, j > m, by free symbols T_j, run #376's series layer unchanged
on F = a_0 + ... + a_m eta^m + T_{m+1} eta^(m+1) + ... + T_K eta^K (K = 8), and read the coefficient of O+ at its
valuation. The order is the smallest m for which, at every m' from m to K - 1, that coefficient has no T_j and equals the
coefficient from the true jets, as an element of Q(f, g) (f, g symbols) and at five rational points. The sensitivity at
m - 1 is the exact difference of the two coefficients. The coefficient field of #347's `Ser` class is replaced in the
process by Q(F, C, T_2, ..., T_8) (F = f, C = g); no file is edited.

Own here: the Taylor recursion of N = 0 on that field (symbolic f, g), the tail substitution, the order search, the
planted dependence, the per-coefficient tail-set law, the comparison with the layer's own precision bookkeeping, and an
explicit-function path. Imported read-only from #376: the series layer around eta = 0 (d/d eta, Ricci block on series,
pair, Frobenius coefficient, N from #347's Ricci tensor) and its guard checks; from #347: Ricci tensor, `Ser`,
`direct_functions`. Shared with #349 and #376: the metric, the normalization k_rho = m_rho = u_rho, the cubic N = 0, sympy;
the series path shares #347's Ricci tensor with the explicit-function path. Typed comparison targets, not inputs: #349's
leading coefficients of O+-, its stated orders (read from conical_closure_eta0.md), #376's slope of order j of N in a_(j+2),
a_2 = -g^2/(2 f); and the dev-measured slope 24 g (f^2 - 1)/f of the eta^3 coefficient of O+ in a_4 (pinned, then
confirmed by the explicit-function path, which shares no series code with it).

Checks (each can fail, each has a --mutate control):
  ricci_guard, conical_guard, homog_guard, planted_bessel_guard, planted_eta   #347's and #376's checks of the code used
  jets_typed     own jets of N = 0 on Q(f, g): a_2, slope of a_(j+2) of order j, N(F) = 0
  link376        own jets and the full-jets run, replaced field, equal #376's run_point (K = 12) at five points, as rationals;
                 the symbolic run evaluated at the five points equals them too
  planted_order  O+'s eta^3 coefficient plus lam (a_P - true a_P): the same search returns max(4, P) for P = 3, 5, 7, the
                 difference at m = P - 1 is exactly lam (T_P - a_P), a null plant returns 4
  order_sym      symbolic (f, g): order of O+ = 4 and of O- = 1, the typed leading coefficients, m = 3 differs by exactly
                 24 g (f^2 - 1)/f (T_4 - a_4), m = 1, 2 have O+ valuation 2
  order_points   the same order and difference at the five rational points, with #376's K = 12 coefficients as the full value
  order_law      eta^n of O+ depends on exactly the T_j with m < j <= n + 1, eta^n of O- on m < j <= n + 2, all m, six points
  bookkeeping    the layer's own known order (prec > valuation, true jets through a_K): O+ at K = 4, O- at K = 2
  direct_indep   explicit-function path at 100 digits, shares no series code: F through a_4 with random a_5 .. a_8 gives
                 O+/eta^3 -> c_3, the remainder at eta = 1e-3 more than 5 times the one with the true a_5 .. a_8; a_4 shifted
                 by 1/3 gives c_3 + 36/3
  vs349          the measured orders are at most the orders #349 states; the stated orders are in the note
Usage: conical_closure_eta0_ind3.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--logdir=DIR].
Exit 1 if a check fails or a control does not fire on exactly its declared checks."""
import importlib.util
import os
import random
import subprocess
import sys
import time
from functools import lru_cache

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

HERE = os.path.dirname(os.path.abspath(__file__))
R_ = sp.Rational

# name: (checks that must fail, what the mutation does); the declared sets are the effects computed in development runs
MUTATIONS = {
    "ric-gamma": (
        ("ricci_guard", "conical_guard", "planted_bessel_guard", "jets_typed", "link376", "planted_order", "order_sym",
         "order_points", "order_law", "bookkeeping", "direct_indep", "vs349"),
        "own Ricci tensor (#347) with the sign of the last quadratic Christoffel term flipped (#376)"),
    "jets-urr": (("conical_guard", "homog_guard", "direct_indep"), "u_rho,rho = (2 eta F' - eta^2 F'')/rho^2 in the chain rule (#347, #376)"),
    "frob-rho": (("homog_guard", "planted_eta", "order_sym", "order_points", "order_law", "bookkeeping"), "d_rho f = -f - f' (the factor eta dropped) in the rho = 1 evaluation of O (#347, #376)"),
    "plant-pass": (("planted_eta",), "#376's planted closed pair spoiled: k_x + eta"),
    "plant-fail": (("planted_eta",), "#376's planted non-integrable delta replaced by 0"),
    "deta-prec": (("jets_typed", "bookkeeping"), "d/d eta keeps the known order of its argument in place of lowering it by 1 (#376)"),
    "jets-a3": (("link376", "order_points", "direct_indep"), "a_3 + 1 in #376's own jets, not in this script's"),
    "own-slope": (("jets_typed",), "the slopes this script's jets routine reports with 1 added to each, the recursion unchanged"),
    "own-a4": (("jets_typed", "link376", "order_sym", "order_points"), "this script's true a_4 + 1"),
    "tails-off": (("planted_order", "order_sym", "order_points", "order_law"), "the free tails T_j replaced by the true a_j"),
    "tails-first": (("order_law",), "only the next coefficient a_(m+1) free, the later ones true"),
    "plant-idx": (("planted_order",), "the planted term reads a_(P+1) in place of a_P"),
    "min-lenient": (("planted_order", "order_sym", "order_points"), "the order search compares only the valuation of the leading coefficient"),
    "law-shift": (("order_law",), "the expected set of O+ coefficients m < j <= n + 2 in place of n + 1"),
    "typed-lead": (("order_sym",), "the typed leading coefficient of O+ with the opposite sign"),
    "typed-slope": (("order_sym", "order_points", "direct_indep"), "the typed slope 25 g (f^2-1)/f in place of 24"),
    "dir-delta0": (("direct_indep",), "the explicit-function shift of a_4 set to 0, the expected shift kept"),
    "dir-tails-true": (("direct_indep",), "the explicit-function case with random a_5..a_8 run with the true a_5..a_8"),
    "typed-a2": (("jets_typed",), "the typed a_2 = +g^2/(2 f) in place of -g^2/(2 f)"),
    "link-a": (("link376",), "the comparison of this script's a_3 with #376's offset by 1"),
    "pts-full": (("order_points",), "the comparison of the full leading coefficient of O+ at the five points with #376's offset by 1"),
    "bk-offset": (("bookkeeping",), "the layer's expected known order of O+ eta^3 set to K = 5 in place of 4"),
    "bound349": (("vs349",), "#349's stated order of O+ typed as 3 in place of 6"),
    "quote349": (("vs349",), "the typed sentence of #349's note with eta^7 in place of eta^6"),
}

# the mutations that act inside conical_closure_eta0_ind.py (#376) or, through it, conical_closure_ind.py (#347)
E376_MUTS = ("ric-gamma", "jets-urr", "frob-rho", "plant-pass", "plant-fail", "deta-prec", "jets-a3")

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")
KTOP = 8  # F = a_0 + ... + a_KTOP eta^KTOP
KSNAP = 12  # #376's run_point order for the reference values


def load376():
    keep = sys.argv
    sys.argv = [keep[0]] + ([f"--mutate={MUT}"] if MUT in E376_MUTS else [])
    try:
        spec = importlib.util.spec_from_file_location("e376", os.path.join(HERE, "conical_closure_eta0_ind.py"))
        m = importlib.util.module_from_spec(spec)
        sys.modules["e376"] = m
        spec.loader.exec_module(m)
    finally:
        sys.argv = keep
    return m


e = load376()
cci = e.cci
Ser, kf, INF = e.Ser, e.kf, e.INF
POINTS = tuple(e.REQ + e.EXTRA)  # five (f, g)
PNAMES = ["sym"] + [f"({f},{g})" for f, g in POINTS]

# ================================================================ reference values from #376, taken before the field is replaced
SNAP = {}
PATCHED = False


def snap():
    """#376's own jets (K = 8) and its K = 12 coefficients of O+ and O- at the five points, as rationals."""
    if SNAP:
        return
    assert not PATCHED
    for f, g in POINTS:
        r = e.run_point(f, g, KSNAP)
        a8, _ = e.taylor_jets(f, g, KTOP)
        SNAP[(f, g)] = dict(a={n: e.rat(a8[n]) for n in range(KTOP + 1)},
                            Op={n: e.coef(r["Op"], n) for n in range(0, r["Op"].prec)},
                            Om={n: e.coef(r["Om"], n) for n in range(-1, r["Om"].prec)})


# ================================================================ the replaced field
NAMES = ["F", "C"] + [f"T{j}" for j in range(2, KTOP + 1)]
KF2 = None
GEN = {}
SYM = {n: sp.Symbol(n) for n in NAMES}


def patch():
    """Q(F, C, T_2 .. T_KTOP) as #347's coefficient field. The caches of #376 and #347 hold old-field elements: cleared."""
    global KF2, PATCHED
    if PATCHED:
        return
    snap()
    KF2, *gens = field(",".join(NAMES), QQ)
    cci.KF = KF2
    for mod in (e, cci):
        for v in list(vars(mod).values()):
            if hasattr(v, "cache_clear"):
                v.cache_clear()
    e.Z = Ser({(1, 0): kf(1)}, INF)
    GEN.update(dict(zip(NAMES, gens)))
    PATCHED = True


def fe(expr):
    """An expression (string) in F, C, T_j as an element of the replaced field."""
    return KF2.from_expr(sp.cancel(sp.sympify(expr, locals=SYM)))


def at(x, pt):
    """A tail-free element evaluated at a point ('sym' stays an element, a rational point gives a sympy Rational)."""
    if pt == "sym":
        return x
    f, g = POINTS[PNAMES.index(pt) - 1]
    v = x.as_expr().subs({SYM["F"]: f, SYM["C"]: g})
    return sp.Rational(v)


def tails_of(x):
    if x is None or not x:
        return frozenset()
    return frozenset(int(s.name[1:]) for s in x.as_expr().free_symbols if s.name.startswith("T"))


def tfmt(s):
    return "{" + ",".join(f"a{j}" for j in sorted(s)) + "}" if s else "{}"


# ---------------------------------------------------------------- jets of N = 0 on the replaced field
def jets_field(f, g, K):
    """a_0 .. a_K of F with F(0) = f, F'(0) = g and N = 0 (f, g elements of the field): order j of N is linear in a_(j+2),
    found from three trial values (linearity asserted). Returns the jets and the slopes."""
    a = {0: f, 1: g}
    slopes = []
    for j in range(K - 1):
        vals = []
        for trial in (0, 1, 2):
            c = {(n, 0): a[n] for n in range(j + 2)}
            c[(j + 2, 0)] = kf(trial)
            S = e.n_ser(Ser(c, j + 3))
            assert S.prec >= j + 1, (j, S.prec)
            vals.append(S.c.get((j, 0), kf(0)))
        slope = vals[1] - vals[0]
        assert vals[2] - vals[1] == slope, f"order {j} of N is not linear in a_{j + 2}"
        slopes.append(slope + kf(1) if MUT == "own-slope" else slope)  # mutation: the reported slope off by one
        a[j + 2] = -vals[0] / slope
    if MUT == "own-a4":
        a[4] = a[4] + kf(1)
    return a, slopes


@lru_cache(None)
def true_jets(pt):
    patch()
    if pt == "sym":
        return jets_field(GEN["F"], GEN["C"], KTOP)
    f, g = POINTS[PNAMES.index(pt) - 1]
    return jets_field(kf(f), kf(g), KTOP)


@lru_cache(None)
def tail_run(pt, m):
    """O- and O+ of F with the true jets through a_m and the symbols T_j for j > m (#376's layer, replaced field)."""
    patch()
    a = dict(true_jets(pt)[0])
    for j in range(m + 1, KTOP + 1):
        if MUT == "tails-off":
            continue  # mutation: the tails keep their true values
        if MUT == "tails-first" and j > m + 1:
            continue  # mutation: only the next coefficient is free
        a[j] = GEN[f"T{j}"]
    G = Ser({(n, 0): a[n] for n in range(KTOP + 1)}, KTOP + 1)
    en, ur = e.eval_block_eta(G)
    kb, ks, Delta, sq = e.pair_eta(en, ur)
    return dict(Om=e.frob(kb), Op=e.frob(ks), a=a, m=m)


def lead(S):
    """(valuation, coefficient at it)."""
    v = S.val
    return v, S.c.get((v, 0))


def op_lead(run, pt, plant=None):
    v, c = lead(run["Op"])
    if plant is not None and v == 3:
        P, lam = plant
        P = P + 1 if MUT == "plant-idx" else P
        c = c + kf(lam) * (run["a"][P] - true_jets(pt)[0][P])
    return v, c


def om_lead(run, pt):
    return lead(run["Om"])


def min_order(pt, getter):
    """The smallest m such that for every m' from m to KTOP - 1 the leading coefficient from F through a_m' (the rest free)
    equals the one from the true jets (valuation and element). Returns (m or None, {m: equal})."""
    full = getter(tail_run(pt, KTOP), pt)
    ok = {}
    for m in range(1, KTOP):
        g_ = getter(tail_run(pt, m), pt)
        if MUT == "min-lenient":
            ok[m] = g_[0] == full[0]  # mutation: only the valuation is compared
        else:
            ok[m] = g_ == full
    best = None
    for m in range(KTOP - 1, 0, -1):
        if not ok[m]:
            break
        best = m
    return best, ok, full


# ================================================================ typed targets
LEAD_OP = "-2*C**3*(F**2 + 1)/(F**2 - 1)"  # #349: O+ = -2 g^3 (f^2 + 1)/(f^2 - 1) eta^3 + ... on the analytic family
LEAD_OM = "-8*C*(F**2 - 1)"  # #349: O- = -8 g (f^2 - 1) eta^-1 + ...
SLOPE3 = "24*C*(F**2 - 1)/F"  # dev-measured: d(eta^3 coefficient of O+)/d a_4 at m = 3
if MUT == "typed-lead":
    LEAD_OP = "2*C**3*(F**2 + 1)/(F**2 - 1)"
if MUT == "typed-slope":
    SLOPE3 = "25*C*(F**2 - 1)/F"
NOTE349 = os.path.join(HERE, "conical_closure_eta0.md")
QUOTE349 = ("the leading coefficient of O₋ needs F through η³ (a₃) on the analytic and F(0) = ±1 families, of O₊ through η⁶ and η⁵")
if MUT == "quote349":
    QUOTE349 = QUOTE349.replace("η⁶", "η⁷")
BOUND349 = {"Op": 6, "Om": 3}  # m = 6 and 3: F through eta^6 and eta^3
if MUT == "bound349":
    BOUND349["Op"] = 3

# ================================================================ checks
RESULTS = []
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


# ---------------------------------------------------------------- 0. #347's and #376's checks of the code used
@check
def ricci_guard():
    return e.ricci_guard()


@check
def conical_guard():
    return e.conical_guard()


@check
def homog_guard():
    return e.homog_guard()


@check
def planted_bessel_guard():
    return e.planted_bessel_guard()


@check
def planted_eta():
    return e.planted_eta()


# ---------------------------------------------------------------- 1. the jets on the replaced field
@check
def jets_typed():
    patch()
    a, slopes = true_jets("sym")
    F, C = GEN["F"], GEN["C"]
    a2 = a[2] == fe("C**2/(2*F)" if MUT == "typed-a2" else "-C**2/(2*F)")
    sl = all(s == fe(f"2*C**2*F*(F**2 - 1)*{(j + 2) * (j + 1)}") for j, s in enumerate(slopes))
    Gs = Ser({(n, 0): a[n] for n in range(KTOP + 1)}, KTOP + 1)
    res = e.n_ser(Gs)
    z = not res.c and res.prec >= KTOP - 1
    return a2 and sl and z, (f"symbolic (f, g): a_2 = -g^2/(2f): {a2}; slope of a_(j+2) = 2g^2 f (f^2-1)(j+2)(j+1), j <= {KTOP - 2}: {sl}; "
                                    f"N(F) = 0 through eta^{res.prec - 1}: {z}")


# ---------------------------------------------------------------- 2. the link to #376 unchanged
@check
def link376():
    patch()
    msgs, ok = [], True
    for pt in PNAMES[1:]:
        f, g = POINTS[PNAMES.index(pt) - 1]
        S = SNAP[(f, g)]
        a_own = true_jets(pt)[0]
        ja = all(e.rat(a_own[n]) + (1 if MUT == "link-a" and n == 3 else 0) == S["a"][n] for n in range(KTOP + 1))
        run = tail_run(pt, KTOP)
        runs = tail_run("sym", KTOP)
        op = all(e.coef(run["Op"], n) == S["Op"][n] for n in range(0, KTOP))
        om = all(e.coef(run["Om"], n) == S["Om"][n] for n in range(-1, run["Om"].prec))
        sop = all(at(runs["Op"].c.get((n, 0), KF2.zero), pt) == S["Op"][n] for n in range(0, KTOP))
        som = all(at(runs["Om"].c.get((n, 0), KF2.zero), pt) == S["Om"][n] for n in range(-1, runs["Om"].prec))
        good = ja and op and om and sop and som
        ok &= good
        msgs.append(f"({f}, {g}): a_0..a_{KTOP} = #376's: {ja}; O+ eta^0..{KTOP - 1}, O- eta^-1..{run['Om'].prec - 1} = #376's K = {KSNAP}: {op and om}; "
                    f"symbolic run evaluated there: {sop and som}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 3. planted dependence of known order
PLANTS = ((3, R_(2, 3)), (5, R_(2, 3)), (7, R_(-5, 4)), (5, R_(0)))  # (P, lam): lam = 0 is the null plant


@check
def planted_order():
    patch()
    msgs, ok = [], True
    for pt in ("sym", PNAMES[1]):
        for P, lam in PLANTS:
            want = max(4, P) if lam else 4
            getter = lambda run, p, P=P, lam=lam: op_lead(run, p, (P, lam))
            best, okm, full = min_order(pt, getter)
            good = best == want
            if lam and P >= 5:
                # at m = P - 1 only T_P enters the planted coefficient, exactly with lam
                v, c = getter(tail_run(pt, P - 1), pt)
                diff = c - full[1]
                exact = diff == kf(lam) * (GEN[f"T{P}"] - true_jets(pt)[0][P])
                good &= exact and v == 3
            else:
                exact = None
            ok &= good
            msgs.append(f"{pt}, plant a_{P} x {lam}: order {best} (planted {want}): {good}" + (f", exact slope {lam}: {exact}" if exact is not None else ""))
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 4. the order, symbolic (f, g)
def table(pt):
    """Lines m, valuation of O+, tails and equality of the leading coefficients."""
    lines = []
    full_p = op_lead(tail_run(pt, KTOP), pt)
    full_m = om_lead(tail_run(pt, KTOP), pt)
    for m in range(1, KTOP + 1):
        r = tail_run(pt, m)
        vp, cp = op_lead(r, pt)
        vm, cm = om_lead(r, pt)
        lines.append(f"    m = {m}: O+ val {vp}, lead tails {tfmt(tails_of(cp))}, = full: {(vp, cp) == full_p}; "
                     f"O- val {vm}, lead tails {tfmt(tails_of(cm))}, = full: {(vm, cm) == full_m}")
    return "\n".join(lines)


@check
def order_sym():
    patch()
    pt = "sym"
    best_p, ok_p, full_p = min_order(pt, op_lead)
    best_m, ok_m, full_m = min_order(pt, om_lead)
    typ = full_p == (3, fe(LEAD_OP)) and full_m == (-1, fe(LEAD_OM))
    a4 = true_jets(pt)[0][4]
    v3, c3 = op_lead(tail_run(pt, 3), pt)
    lin = v3 == 3 and (c3 - full_p[1]) == fe(SLOPE3) * (GEN["T4"] - a4)
    v2 = op_lead(tail_run(pt, 2), pt)[0]
    v1 = op_lead(tail_run(pt, 1), pt)[0]
    val12 = v1 == 2 and v2 == 2
    good = best_p == 4 and best_m == 1 and typ and lin and val12
    print("  (f, g) symbolic, O+ and O- leading coefficients from F through a_m, K = 8:\n" + table(pt))
    return good, (f"order of O+ = {best_p}, of O- = {best_m}; full leading coefficients are #349's: {typ}; "
                  f"m = 3: eta^3 coefficient - full = 24 g (f^2-1)/f (T_4 - a_4) exactly: {lin}; valuation of O+ at m = 1, 2: {v1}, {v2}")


# ---------------------------------------------------------------- 5. the order at five rational points
@check
def order_points():
    patch()
    msgs, ok = [], True
    for pt in PNAMES[1:]:
        f, g = POINTS[PNAMES.index(pt) - 1]
        best_p, ok_p, full_p = min_order(pt, op_lead)
        best_m, ok_m, full_m = min_order(pt, om_lead)
        S = SNAP[(f, g)]
        ref = full_p[0] == 3 and e.rat(full_p[1]) == S["Op"][3] + (1 if MUT == "pts-full" else 0) and full_m[0] == -1 and e.rat(full_m[1]) == S["Om"][-1]
        a4 = true_jets(pt)[0][4]
        v3, c3 = op_lead(tail_run(pt, 3), pt)
        slope = kf(sp.Rational(fe(SLOPE3).as_expr().subs({SYM["F"]: f, SYM["C"]: g})))
        lin = v3 == 3 and (c3 - full_p[1]) == slope * (GEN["T4"] - a4)
        good = best_p == 4 and best_m == 1 and ref and lin
        ok &= good
        msgs.append(f"({f}, {g}): order O+ {best_p}, O- {best_m}; full leading = #376's K = {KSNAP} ({S['Op'][3]}, {S['Om'][-1]}): {ref}; "
                    f"m = 3 difference = slope {e.rat(slope)} x (T_4 - a_4): {lin}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 6. which jets each coefficient depends on
@check
def order_law():
    patch()
    msgs, ok = [], True
    shift = 2 if MUT == "law-shift" else 1
    for pt in PNAMES:
        bad = []
        full = tail_run(pt, KTOP)
        n_checked = 0
        for m in range(1, KTOP):
            r = tail_run(pt, m)
            for name, lo, hi, off in (("Op", 3, r["Op"].prec - 1, shift), ("Om", -1, r["Om"].prec - 1, 2)):
                for n in range(lo, hi + 1):
                    c = r[name].c.get((n, 0))
                    want = frozenset(j for j in range(m + 1, KTOP + 1) if j <= n + off)
                    got = tails_of(c)
                    n_checked += 1
                    if got != want:
                        bad.append((name, m, n, tfmt(got), tfmt(want)))
                    elif not want and c != full[name].c.get((n, 0)):
                        bad.append((name, m, n, "tail-free but not the full value", ""))
        ok &= not bad
        msgs.append(f"{pt}: {n_checked} coefficients, O+ eta^n on exactly a_j with m < j <= n + 1, O- on m < j <= n + 2: {not bad}" + (f" {bad[:3]}" if bad else ""))
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 7. the layer's own known order
def first_known(pt, name, lo_pow):
    """The smallest K for which the layer with the true jets through a_K knows the coefficient at lo_pow (prec > lo_pow),
    and the value there equals the full one from K = KTOP for every larger K."""
    patch()
    a = true_jets(pt)[0]
    vals = {}
    for K in range(1, KTOP + 1):
        G = Ser({(n, 0): a[n] for n in range(K + 1)}, K + 1)
        try:
            en, ur = e.eval_block_eta(G)
            kb, ks, Delta, sq = e.pair_eta(en, ur)
            S = e.frob(kb if name == "Om" else ks)
            vals[K] = (S.prec > lo_pow, S.c.get((lo_pow, 0)))
        except (AssertionError, ValueError):  # both roots cancel: nothing is known at this K
            vals[K] = (False, None)
    first = next((K for K in range(1, KTOP + 1) if vals[K][0]), None)
    final = all(vals[K][0] and vals[K][1] == vals[KTOP][1] for K in range(first, KTOP + 1)) if first else False
    return first, final


@check
def bookkeeping():
    patch()
    msgs, ok = [], True
    want = {"Op": 5 if MUT == "bk-offset" else 4, "Om": 2}
    for pt in ("sym", PNAMES[1]):
        fp, finp = first_known(pt, "Op", 3)
        fm, finm = first_known(pt, "Om", -1)
        best_p = min_order(pt, op_lead)[0]
        best_m = min_order(pt, om_lead)[0]
        good = fp == want["Op"] and fm == want["Om"] and finp and finm and fp >= best_p and fm >= best_m
        ok &= good
        msgs.append(f"{pt}: layer knows O+ eta^3 from K = {fp} (final: {finp}), O- eta^-1 from K = {fm} (final: {finm}); "
                    f"orders by free tails {best_p} and {best_m}: {good}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 8. explicit functions, no series code
@check
def direct_indep():
    patch()
    mp.mp.dps = 100
    f, g = POINTS[0]
    S = SNAP[(f, g)]
    a = dict(S["a"])
    rng = random.Random(477)
    for j in range(5, KTOP + 1):
        a[j] = R_(rng.randint(-9, 9), rng.randint(1, 9))
    c3 = S["Op"][3]
    slope = sp.Rational(fe(SLOPE3).as_expr().subs({SYM["F"]: f, SYM["C"]: g}))
    etas = (mp.mpf(10) ** -3, mp.mpf(10) ** -6)

    def op_over_eta3(coefs):
        Fe = sum((R_(c) * cci.ETA_S**n for n, c in coefs.items()), sp.Integer(0))
        fa, fb, fd = cci.direct_functions(Fe)
        out = []
        for eta in etas:
            va, vb = fa(eta, mp.mpf(1)), fb(eta, mp.mpf(1))
            out.append(sorted((va, vb), key=lambda v: -abs(v))[1] / eta**3)
        return out

    msgs, ok = [], True
    delta = R_(0) if MUT == "dir-delta0" else R_(1, 3)
    cases = [("a_1..a_4 true, a_5..a_8 random", dict(a), c3, dict(S["a"])),
             ("a_4 + 1/3, a_5..a_8 random", {**a, 4: a[4] + delta}, c3 + slope * R_(1, 3), {**S["a"], 4: S["a"][4] + delta})]
    if MUT == "dir-tails-true":
        cases[0] = ("a_1..a_8 true", dict(S["a"]), c3, dict(S["a"]))
    for k, (label, coefs, want, ref_coefs) in enumerate(cases):
        v = op_over_eta3(coefs)
        vr = op_over_eta3(ref_coefs)  # the same a_1..a_4 with the true a_5..a_8
        w = mp.mpf(want.p) / want.q
        rem = [abs(x - w) for x in v]
        rem_ref = abs(vr[0] - w)
        shrink = rem[1] / rem[0]
        scales = shrink < mp.mpf(3) / 1000  # the remainder is the eta^4 coefficient times eta
        live = rem[0] > 5 * rem_ref  # the random a_5..a_8 do enter at the next order: the remainder is not the true-tail one
        far = k == 0 or abs(v[1] - mp.mpf(c3.p) / c3.q) > 1  # the shifted case is far from c_3
        good = scales and live and far
        ok &= good
        msgs.append(f"{label}: O+/eta^3 = {mp.nstr(v[0], 10)} (eta = 1e-3), {mp.nstr(v[1], 10)} (1e-6) vs {want} = {mp.nstr(w, 10)}; "
                    f"remainders {mp.nstr(rem[0], 3)}, {mp.nstr(rem[1], 3)}, ratio {mp.nstr(shrink, 3)} < 3e-3: {scales}; "
                    f"true-tail remainder at 1e-3 {mp.nstr(rem_ref, 3)}, random > 5 x that: {live}; shift seen: {far}")
    return ok, "; ".join(msgs)


# ---------------------------------------------------------------- 9. against what #349 states
@check
def vs349():
    patch()
    text = open(NOTE349, encoding="utf-8").read()
    quoted = QUOTE349 in text
    bp = min_order("sym", op_lead)[0]
    bm = min_order("sym", om_lead)[0]
    good = quoted and bp <= BOUND349["Op"] and bm <= BOUND349["Om"]
    return good, (f"#349's note states the orders ('{QUOTE349[:60]}...'): {quoted}; measured O+ {bp} <= {BOUND349['Op']}, "
                  f"O- {bm} <= {BOUND349['Om']}: sharper by {BOUND349['Op'] - bp} and {BOUND349['Om'] - bm}")


# ================================================================ runner
def run_checks(only):
    failed = []
    t_all = time.time()
    for fn in CHECKS:
        name = fn.__name__
        if only is not None and name not in only:
            continue
        t0 = time.time()
        try:
            ok, text = fn()
        except Exception as ex:  # a crash is a failure of the check
            ok, text = False, f"EXCEPTION {type(ex).__name__}: {ex}"
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}\n  ({time.time() - t0:.0f} s)", flush=True)
        RESULTS.append((name, ok))
        if not ok:
            failed.append(name)
    return failed, time.time() - t_all


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    only = ONLY.split(",") if ONLY else None
    failed, secs = run_checks(only)
    n = len([1 for fn in CHECKS if only is None or fn.__name__ in only])
    print(f"\nchecks: {n - len(failed)} passed, {len(failed)} failed {failed}. {secs:.0f} s")
    print("FAILED: " + ",".join(failed))
    if MUT is not None:
        declared = MUTATIONS[MUT][0]
        print(f"control {MUT}: declared {declared}, failed {sorted(failed)}")
        return 1 if failed else 0
    rc = 1 if failed else 0
    if "no-controls" not in OPTS and only is None:
        print("\n== Controls: each mutation must make exactly its declared checks fail ==")
        bad = 0
        logdir = OPTS.get("logdir")
        for name, (want, what) in MUTATIONS.items():
            t0 = time.time()
            p = subprocess.run([sys.executable, os.path.abspath(__file__), f"--mutate={name}"], capture_output=True, text=True)
            if logdir:
                with open(os.path.join(logdir, f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
            got = []
            for line in p.stdout.splitlines():
                if line.startswith("FAILED: "):
                    got = [a for a in line[8:].split(",") if a]
            state = "FIRED" if want is not None and sorted(got) == sorted(want) else "SILENT" if not got else "EXTRA"
            if state != "FIRED":
                bad += 1
            print(f"[{state}] --mutate={name} ({what}): exit {p.returncode}, failed {got}, declared {want} ({time.time() - t0:.0f} s)",
                  flush=True)
        print(f"controls: {len(MUTATIONS) - bad} of {len(MUTATIONS)} fired as declared")
        rc = rc or (1 if bad else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
