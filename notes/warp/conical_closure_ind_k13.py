#!/usr/bin/env python3
"""#347's typed series table extended to K = 13, issue #433.

#347 (conical_closure_ind.py) types #159's series F = F_inf + sum a_{n,j} nu^n T^j (nu = 1/eta, T = ln eta) through n = 8, so its O
series is known through nu^8 (O+) and nu^10 (O-). #372 (conical_actual_ind.py) found that no numerical test passes 1e-8 against it:
the K = 8 O series is off by up to 1.26e-6 at eta = 100 (its own truncation). This module adds the n = 10 and n = 12 terms of #159's
formal solver (odd n vanish) to the typed table, as typed strings (EXTRA below, transcribed from the solver's output), and runs
#347's own pipeline (Ricci block, null pair, Frobenius coefficient, class Ser) on the K = 13 input. Nothing in the repository is
modified: conical_closure_ind is imported and its table SERIES159 is extended in this process.

Checks, in order:
  planted_k8     #347's own five checks (series_resid, series_pair, obstruction, compare172, truncation), unchanged, on the table
                 extended to n = 12; they use K <= 8, so the new entries are not read and the extension must not disturb them
  transcription  the typed table equals #159's formal solver run in this process (or its cache), exact (sympy), all 21 entries
  resid13        det R_3 of the K = 13 table (own Ricci tensor) and N of conical_limit.md have no nonzero coefficient below nu^20;
                 a_{n,j} + 1 moves the first nonzero order of det R_3 to nu^(n+6) for the 11 new entries and for odd n = 9, 11, 13;
                 the perturbation polynomials at nu^(n+6) are linearly independent for n = 10 and 12
  series_pair13  Delta = 16F^4 nu^6 + ..., a perfect square, R_ab = (k+_a k-_b + k-_a k+_b)/4 on all six entries to the known order
  obstruction13  rho^3 O+- leading coefficients, product order, O+ known through nu^13 and O- through nu^15, #172's table through nu^8
  trunc13        O+- of K = 4, 6, 8, 10, 12 equal those of K = 13 wherever both are known
  direct13       sympy differentiation of the explicit K = 13 function (900 digits, nu = 1e-10, 1e-20, 1e-40) against the series: the
                 remainder / nu^prec grows at most like T^D; a planted 1e-3 nu^(prec-1) must break that
  pair_planted13 conical_actual_ind's own pair_planted (exact jets of the series, dual numbers) against the K = 13 typed O series
  explains_372   O+- of K = 13 against K = 8 at eta = 200, 100, four pairs: the relative difference equals #372's printed
                 "vs K = 8 series" column (integrated jets against the K = 8 series) to its three digits, plus its K = 13 column
  actual_k8      conical_actual_ind's own check actual_k8, unmodified, with the reference O series read from the K = 13 typed table
  matches_372    the cells of actual_k8 against #372's printed "vs K = 13 series" column, three digits
  deps           the three imported scripts are unmodified against HEAD; the committed conical_actual_ind.py still fails actual_k8
                 (K = 8 reference) and still fires --mutate=start-coef on start_series and actual
Usage: conical_closure_ind_k13.py [--no-controls] [--mutate=NAME] [--only=a,b] [--logdir=DIR] [--sercache=FILE] [--table=FILE]
                                  [--direct-k=K] [--direct-dps=N]
Exit 1 if a check fails or a control does not fire on exactly its declared checks."""
import os
import re
import subprocess
import sys
import time
from contextlib import contextmanager
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS.get("only")

_argv, sys.argv = sys.argv, [sys.argv[0]]  # the imported scripts parse sys.argv at import
import conical_closure_ind as ci  # noqa: E402  (#347)
import conical_actual_ind as ca  # noqa: E402  (#372)
from conical_closure_ind import Ser, kf  # noqa: E402
sys.argv = _argv
ci.MUT = None
ci.ONLY = None
ca.MUT = MUT if MUT in ("start-coef",) else None  # #372's own mutation, applied to its start series
ca.ONLY = None
if "sercache" in OPTS:
    ca.OPTS["sercache"] = OPTS["sercache"]

TYPED8 = dict(ci.SERIES159)  # #347's table before the extension
RES_SHOW = []

# #159's coefficients a_{n,j} for n = 10, 12 as typed strings (F = F_inf, C = a_{4,0}); transcribed from the output of
# conical_limit.formal_series (the cache of #372's record run), the match is the check `transcription`
EXTRA = {
    (10, 0): (
        "-(8640000*C**4 + 7776000*C**3*F**3 - 82368000*C**3*F + 15292800*C**2*F**6 - 57520800*C**2*F**4 "
        "+ 325927200*C**2*F**2 + 628560*C*F**9 - 33759240*C*F**7 + 108156320*C*F**5 - 567266920*C*F**3 "
        "+ 4934106*F**12 - 35590307*F**10 + 133234789*F**8 - 36690393*F**6 + 379118781*F**4)/(21600000*F**3)"
    ),
    (10, 1): (
        "-(F**2 + 7)*(864000*C**3 + 583200*C**2*F**3 - 6177600*C**2*F + 764640*C*F**6 - 2876040*C*F**4 "
        "+ 16296360*C*F**2 + 15714*F**9 - 843981*F**7 + 2703908*F**5 - 14181673*F**3)/(540000*F**2)"
    ),
    (10, 2): "-(F**2 + 7)**2*(21600*C**2 + 9720*C*F**3 - 102960*C*F + 6372*F**6 - 23967*F**4 + 135803*F**2)/(9000*F)",
    (10, 3): "-(F**2 + 7)**3*(120*C + 27*F**3 - 286*F)/75",
    (10, 4): "-2*F*(F**2 + 7)**4/5",
    (12, 0): (
        "(777600000*C**5 + 907200000*C**4*F**3 - 10316160000*C**4*F + 1857600000*C**3*F**6 "
        "- 9525384000*C**3*F**4 + 57554712000*C**3*F**2 + 488700000*C**2*F**9 - 10008205200*C**2*F**7 "
        "+ 33586207200*C**2*F**5 - 161075674800*C**2*F**3 + 845887500*C*F**12 - 5524574790*C*F**10 "
        "+ 31874297910*C*F**8 - 53282441130*C*F**6 + 225480114030*C*F**4 - 274265625*F**15 + 2996982521*F**13 "
        "- 14120775062*F**11 + 4472583174*F**9 + 43256959487*F**7 - 124568377679*F**5)/(2332800000*F**4)"
    ),
    (12, 1): (
        "(F**2 + 7)*(129600000*C**4 + 120960000*C**3*F**3 - 1375488000*C**3*F + 185760000*C**2*F**6 "
        "- 952538400*C**2*F**4 + 5755471200*C**2*F**2 + 32580000*C*F**9 - 667213680*C*F**7 + 2239080480*C*F**5 "
        "- 10738378320*C*F**3 + 28196250*F**12 - 184152493*F**10 + 1062476597*F**8 - 1776081371*F**6 "
        "+ 7516003801*F**4)/(77760000*F**3)"
    ),
    (12, 2): (
        "(F**2 + 7)**2*(2160000*C**3 + 1512000*C**2*F**3 - 17193600*C**2*F + 1548000*C*F**6 - 7937820*C*F**4 "
        "+ 47962260*C*F**2 + 135750*F**9 - 2780057*F**7 + 9329502*F**5 - 44743243*F**3)/(648000*F**2)"
    ),
    (12, 3): "(F**2 + 7)**3*(36000*C**2 + 16800*C*F**3 - 191040*C*F + 8600*F**6 - 44099*F**4 + 266457*F**2)/(10800*F)",
    (12, 4): "(F**2 + 7)**4*(150*C + 35*F**3 - 398*F)/90",
    (12, 5): "F*(F**2 + 7)**5/3",
}

# ---------------------------------------------------------------- table mutations (strings of EXTRA before the table is loaded)
EXTRA_M = dict(EXTRA)
LOC = {"F": ci.SF, "C": ci.SC}


def _sub1(key, old, new):
    s = EXTRA_M[key]
    assert s.count(old) == 1, (key, old)
    EXTRA_M[key] = s.replace(old, new)


if MUT == "a10-typo":
    _sub1((10, 3), "286*F", "287*F")
elif MUT == "a10-lead":
    _sub1((10, 0), "-(8640000*C**4", "-(8640001*C**4")
elif MUT == "a12-tail":
    _sub1((12, 4), "398*F", "399*F")
elif MUT == "a12-sign":
    EXTRA_M[(12, 5)] = "-(" + EXTRA_M[(12, 5)] + ")"
elif MUT == "a12-drop":
    for _k in [k for k in EXTRA_M if k[0] == 12]:
        del EXTRA_M[_k]
elif MUT == "odd-11":
    EXTRA_M[(11, 0)] = "F"

ci.SERIES159.update(EXTRA_M)  # the extension of #347's table, in this process only
TYPED_EXPR = {k: sp.sympify(s, locals=LOC) for k, s in ci.SERIES159.items()}
_solver_table = ca.series_table  # #159's formal solver (or its cache), kept for `transcription`
ca.series_table = lambda: TYPED_EXPR  # #372's start series and reference series read the typed table
CI_MUTS = ("ser-a2", "pair-vieta", "frob-rho")  # #347's own mutations, applied to the series pipeline only
if MUT in ("start-coef", "f3-sign"):
    ca.MUT = MUT  # #372's own mutations (its start series, its F''' step)
REF13 = MUT != "ref-k8"  # the reference series of actual_k8 is read from the K = 13 table


@contextmanager
def civ():
    ci.MUT = MUT if MUT in CI_MUTS else None
    try:
        yield
    finally:
        ci.MUT = None


@lru_cache(None)
def o_typed(K):
    with civ():
        return ci.obstruction_ser(K)


def _o_series(K):
    r = o_typed(13 if (REF13 and K == 8) else K)
    return r["Op"], r["Om"]


ca.o_series = _o_series

CHECKS = []
NEW_KEYS = sorted(EXTRA)  # the 11 new entries, whatever the mutation did to them
PAIRS = ca.PAIRS
FR, CR = sp.Rational(3, 2), sp.Rational(-5, 7)


def check(fn):
    CHECKS.append(fn)
    return fn


def fmt(x, n=3):
    return mp.nstr(x, n)


# ---------------------------------------------------------------- 1. planted: the K = 8 part of the table, #347's own checks
@check
def planted_k8():
    names = ("series_resid", "series_pair", "obstruction", "compare172", "truncation")
    res = []
    with civ():
        for nm in names:
            ok, text = getattr(ci, nm)()
            res.append((nm, ok))
    ok = all(o for _, o in res)
    return ok, ("#347's own checks run unchanged on the table extended to n = 12 (K = 8 input, so the new entries are not used): "
                + ", ".join(f"{nm} {o}" for nm, o in res))


# ---------------------------------------------------------------- 2. the typed entries against #159's formal solver
@check
def transcription():
    sol = {k: v for k, v in _solver_table().items() if k != (0, 0)}
    typ = {k: v for k, v in TYPED_EXPR.items() if k != (0, 0)}
    only_t, only_s = sorted(set(typ) - set(sol)), sorted(set(sol) - set(typ))
    bad = [k for k in sorted(set(typ) & set(sol)) if sp.cancel(sp.together(typ[k] - sol[k])) != 0]
    ok = not only_t and not only_s and not bad and len(typ) == 21
    return ok, (f"{len(typ)} typed entries (n = 2..12) against the solver's {len(sol)} (n <= 12): entries only typed {only_t}, only in "
                f"the solver {only_s}, differing {bad} (sympy cancel of the difference); no odd n in the solver output through n = 13: "
                f"{all(n % 2 == 0 for n, _ in sol)}")


# ---------------------------------------------------------------- 3. det R_3 and N on the K = 13 series
def perturbed_det(G, key):
    c = dict(G.c)
    c[key] = c.get(key, kf(0)) + kf(1)
    e, _ = ci.eval_block(Ser(c, G.prec))
    return ci.det_ser(e)


@check
def resid13():
    with civ():
        r = o_typed(13)
        D = r["D"]
        N = ci.n_typed(r["G"])
        ok1 = D.known_zero() and D.prec == 20
        ok2 = N.known_zero() and N.prec >= 20
        G = ci.series_input(13)
        sens, ok3 = [], True
        rows = {12: [], 10: []}
        for key in NEW_KEYS + [(9, 0), (11, 0), (13, 0)]:
            D2 = perturbed_det(G, key)
            good = D2.val == key[0] + 6
            ok3 &= good
            sens.append(f"a_{{{key[0]},{key[1]}}}: {D2.val}")
            if key[0] in rows:
                rows[key[0]].append(D2.coeff(key[0] + 6))
    ok4, rk = True, []
    if MUT == "rank-dup":
        rows[12][1] = rows[12][0]  # mutation: one perturbation polynomial repeated
    for n, polys in rows.items():
        mat = [[sp.Poly(sp.expand(p.subs({ci.SF: FR, ci.SC: CR})), ci.ST).coeff_monomial(ci.ST**i) for i in range(6)] for p in polys]
        rank = sp.Matrix(mat).rank()
        rk.append(f"n = {n}: rank {rank} of {len(polys)}")
        ok4 &= rank == len(polys)
    return ok1 and ok2 and ok3 and ok4, (
        f"det R_3 of the typed K = 13 series (own Ricci tensor) has no nonzero coefficient below nu^{D.prec} (known {ok1}); N of "
        f"conical_limit.md on it, no nonzero coefficient below nu^{N.prec}: {ok2}; first order of det R_3 after a_{{n,j}} + 1 "
        f"(predicted n + 6): " + ", ".join(sens) + f": {ok3}; the perturbation polynomials at nu^(n+6) at (F, C) = (3/2, -5/7) are "
        f"linearly independent, so det R_3 = 0 fixes the a_{{n,*}} order by order: " + "; ".join(rk) + f": {ok4}")


# ---------------------------------------------------------------- 4. the null pair on the K = 13 series
@check
def series_pair13():
    r = o_typed(13)
    e, kp, km, Delta, sq = r["e"], r["kp"], r["km"], r["Delta"], r["sq"]
    ok_D = Delta.val == 6 and Delta.coeff(6) == 16 * ci.SF**4 and sq.val == 3 and sq.coeff(3) == 4 * ci.SF**2
    lead = [(kp[1] / kp[2]).val, (km[1] / km[2]).val]
    ok_lab = lead == [-1, 1]
    names = {(0, 0): "tt", (0, 1): "tx", (0, 2): "t rho", (1, 1): "xx", (1, 2): "x rho", (2, 2): "rho rho"}
    ok_rec, precs = True, []
    for (a, b), nm in names.items():
        diff = e[(a, b)] - (kp[a] * km[b] + km[a] * kp[b]) * sp.Rational(1, 4)
        ok_rec &= diff.known_zero() and diff.prec >= 14
        precs.append(f"{nm} {diff.prec}")
    return ok_D and ok_lab and ok_rec, (
        f"Delta = 16F^4 nu^6 + ... with sqrt 4F^2 nu^3 + ... (a square): {ok_D}; k_x/k_rho ~ nu^{lead[0]} (k+), nu^{lead[1]} (k-): "
        f"{ok_lab}; R_ab - (k+_a k-_b + k-_a k+_b)/4 has no known nonzero coefficient, known orders ({', '.join(precs)}), each >= 14: {ok_rec}")


# ---------------------------------------------------------------- 5. the obstruction through nu^13 / nu^15
@check
def obstruction13():
    r = o_typed(13)
    Op, Om, P = r["Op"], r["Om"], r["prod"]
    c_p, c_m = Op.coeff(4), Om.coeff(4)
    ok_lead = sp.expand(c_p + 64 * ci.SF**3) == 0 and sp.expand(c_m - 64 * ci.SF) == 0 and Op.val == 4 and Om.val == 4
    ok_prod = P.val == 8 and sp.expand(P.coeff(8) + 4096 * ci.SF**4) == 0
    ok_noC = not P.coeff(8).has(ci.SC) and not c_p.has(ci.SC) and not c_m.has(ci.SC)
    ok_prec = Op.prec == 14 and Om.prec == 16 and P.prec == 18
    loc = {"F": ci.SF, "C": ci.SC, "T": ci.ST}
    ok172 = True
    for n, (tp, tm) in ci.T172.items():
        ok172 &= sp.simplify(Op.coeff(n) - sp.sympify(tp, locals=loc)) == 0 and sp.simplify(Om.coeff(n) - sp.sympify(tm, locals=loc)) == 0
    return ok_lead and ok_prod and ok_noC and ok_prec and ok172, (
        f"rho^3 O+ = -64F^3 nu^4 + ..., rho^3 O- = 64F nu^4 + ..., rho^6 O+O- = -4096F^4 nu^8 + ..., no C: {ok_lead and ok_prod and ok_noC}; "
        f"O+ known through nu^{Op.prec - 1}, O- through nu^{Om.prec - 1}, product through nu^{P.prec - 1} (predicted 13, 15, 17): {ok_prec}; "
        f"coefficients nu^4, nu^6, nu^8 equal #172's table: {ok172}")


# ---------------------------------------------------------------- 6. truncations of the K = 13 series
def o_truncated(K):
    """The O series of the input truncated at nu^K. Under --mutate=trunc-skew the K = 10 and 12 truncations are built from a table
    with 287F in place of 286F in (10,3) while K = 13 is not."""
    if MUT == "trunc-skew" and K in (10, 12):
        old = ci.SERIES159[(10, 3)]
        ci.SERIES159[(10, 3)] = old.replace("286*F", "287*F")
        try:
            with civ():
                return ci.obstruction_ser(K)
        finally:
            ci.SERIES159[(10, 3)] = old
    return o_typed(K)


@check
def trunc13():
    ref = o_typed(13)
    msgs, ok_all = [], True
    for K in (4, 6, 8, 10, 12):
        r = o_truncated(K)
        good = True
        for name in ("Op", "Om"):
            lim = min(r[name].prec, ref[name].prec)
            for n in range(4, lim):
                good &= sp.expand(r[name].coeff(n) - ref[name].coeff(n)) == 0
        msgs.append(f"K = {K}: O+ through nu^{r['Op'].prec - 1}, O- through nu^{r['Om'].prec - 1}: {good}")
        ok_all &= good
    return ok_all, "O+- of the truncated inputs equal those of K = 13 wherever both are known: " + "; ".join(msgs)


# ---------------------------------------------------------------- 7. sympy differentiation of an explicit function
# The explicit function is the typed series input through nu^K as a function of eta, differentiated in (x, rho) as in #347's
# `direct`. Its O+- minus the series' known terms is the remainder r(nu) = nu^p P(T) + ..., p = S.prec, T = ln(1/nu), with the
# log degree of P at most the largest T-power j of the typed input plus one. So q = |r| / nu^p grows at most like T^D with
# D = 3 + (largest j in the typed table); it falls when the coefficient of nu^p vanishes by parity. A wrong coefficient at order
# n < p makes q grow like nu^(n - p). Test: q(nu_2) <= q(nu_1) (T_2 / T_1)^D for (nu_1, nu_2) = (1e-10, 1e-20) and (1e-20, 1e-40).
# Planted: +1e-3 nu^(p-1) in the series must break the second.
DK = int(OPTS.get("direct-k", "13"))
DIRECT_DPS = int(OPTS.get("direct-dps", "900"))
PLANT_DELTA = mp.mpf("1e-3")
NUS = [mp.mpf(10) ** -10, mp.mpf(10) ** -20, mp.mpf(10) ** -40]


def direct_functions_cse(Fe):
    """#347's `direct_functions` (coordinate differentiation of u = Fe(x/rho), pencil, Frobenius O), lambdified with common
    subexpression elimination (one process, 10 s at K = 13; the plain lambdify takes 17 min to evaluate)."""
    u = Fe.subs(ci.ETA_S, ci.x / ci.rho)
    jets = dict(zip(ci.JETS, [u, u.diff(ci.x), u.diff(ci.rho), u.diff(ci.x, 2), u.diff(ci.x, ci.rho), u.diff(ci.rho, 2)]))
    Rb = ci.block3().subs(jets, simultaneous=True)
    kap = ci.pencil_sym(Rb, jets[ci.JUR])  # index 1 is the dominant root (k+), index 0 the small one (k-)
    f_plus = sp.lambdify((ci.x, ci.rho), ci.frob_xy(list(kap[1])), "mpmath", cse=True)
    f_minus = sp.lambdify((ci.x, ci.rho), ci.frob_xy(list(kap[0])), "mpmath", cse=True)
    return f_plus, f_minus


@check
def direct13():
    mp.mp.dps = DIRECT_DPS
    r = o_typed(DK)
    with civ():
        Fe = ci.explicit_F(DK, FR, CR)
    fp, fm = direct_functions_cse(Fe)  # built outside civ: the explicit function is differentiated unmutated
    D = 3 + max(j for (_, j) in TYPED_EXPR)
    msgs, ok_all = [], True
    for name, S, f in (("O+", r["Op"], fp), ("O-", r["Om"], fm)):
        p = S.prec
        q, qw = [], []
        for nu in NUS:
            rem = f(1 / nu, mp.mpf(1)) - ci.ser_value(S, FR, CR, nu)
            q.append(abs(rem) / nu**p)
            qw.append(abs(rem - PLANT_DELTA * nu ** (p - 1)) / nu**p)  # the same series with +1e-3 nu^(p-1) planted
        use = qw if MUT == "dir-wrong" else q
        T = [-mp.log(nu) for nu in NUS]
        goods = [use[i + 1] <= use[i] * (T[i + 1] / T[i]) ** D for i in range(2)]
        planted = qw[2] > qw[1] * (T[2] / T[1]) ** D
        ok_all &= all(goods) and planted
        msgs.append(f"{name} (known through nu^{p - 1}): q = |r|/nu^{p} = {fmt(q[0])}, {fmt(q[1])}, {fmt(q[2])} at nu = 1e-10, 1e-20, 1e-40, "
                    f"ratios {fmt(q[1] / q[0])}, {fmt(q[2] / q[1])} <= (T_2/T_1)^D = {fmt((T[1] / T[0]) ** D)}, {fmt((T[2] / T[1]) ** D)}: {goods}; "
                    f"with 1e-3 nu^{p - 1} planted the last ratio is {fmt(qw[2] / qw[1])} and breaks the bound as it must: {planted}")
    mp.mp.dps = ca.DPS
    return ok_all, (f"explicit K = {DK} function at (F, C) = (3/2, -5/7), {DIRECT_DPS} digits, full (x, rho) differentiation, against the "
                    f"series, D = {D}: " + "; ".join(msgs))


# ---------------------------------------------------------------- 8. #372's evaluator on the exact jets of the typed series
@check
def pair_planted13():
    ok, text, lines = ca.pair_planted()
    return ok, f"#372's pair_planted (exact jets of the typed K = 13 series, dual numbers, 60 digits) against the typed O series: {text}; " + "; ".join(lines[-4:])


# ---------------------------------------------------------------- #372's printed table
ROWT = re.compile(r"^\| \((.+?), (.+?)\) \| (\d+) \| (\S+) / (\S+) \| (\S+) / (\S+) \|$")


def parse372():
    out = {}
    for ln in open(os.path.join(HERE, "conical_actual_ind.md"), encoding="utf-8"):
        m = ROWT.match(ln.strip().replace("−", "-"))
        if m:
            out[(f"({m.group(1)}, {m.group(2)})", int(m.group(3)))] = tuple(m.group(i) for i in (4, 5, 6, 7))
    return out


def within_digits(mine, printed, extra=0):
    """mine within half a unit of the last printed digit of `printed` (3 significant digits), plus `extra`."""
    p = mp.mpf(printed)
    e = int(mp.floor(mp.log10(abs(p))))
    return abs(mine - p) <= mp.mpf("0.5001") * mp.mpf(10) ** (e - 2) + extra


SCALE = mp.mpf("1.01") if MUT == "digit-1pct" else mp.mpf(1)


@check
def explains_372():
    tab = parse372()
    r13, r8 = o_typed(13), o_typed(8)
    lines, ok = [], len(tab) == 8
    worst = mp.mpf(0)
    for ip, pr in enumerate(PAIRS):
        for eta in ca.ETAS:
            p13p, p13m, p8p, p8m = (mp.mpf(s) for s in tab[(ca.pname(pr), eta)])
            nu = 1 / mp.mpf(eta)
            v13 = (ci.ser_value(r13["Op"], pr[0], pr[1], nu), ci.ser_value(r13["Om"], pr[0], pr[1], nu))
            v8 = (ci.ser_value(r8["Op"], pr[0], pr[1], nu), ci.ser_value(r8["Om"], pr[0], pr[1], nu))
            for k, (a13, a8, p13, p8) in enumerate(zip(v13, v8, (p13p, p13m), (p8p, p8m))):
                pred = SCALE * abs(a13 - a8) / abs(a8)
                good = within_digits(pred, str(p8), extra=p13)
                ok &= good
                worst = max(worst, abs(pred - p8) / p8)
                lines.append(f"{ca.pname(pr)} eta {eta} O{'+-'[k]}: series K = 13 vs K = 8 {fmt(pred)}, #372 vs K = 8 series {fmt(p8)} "
                             f"(its K = 13 column {fmt(p13)}) {'ok' if good else 'FAIL'}")
    return ok, (f"|O(K = 13) - O(K = 8)| / |O(K = 8)| from the two typed series equals #372's integrated 'vs K = 8 series' column to its three "
                f"digits plus its 'vs K = 13' column, 16 of 16 cells (largest relative gap {fmt(worst)}); {len(tab)} table rows parsed"), lines


# ---------------------------------------------------------------- 9. the acceptance of #433 and the regression against #372's table
@check
def actual_k8():
    ok, text, lines = ca.actual_k8()
    # ca's message says "K = 8 reference series"; under the patch its reference is this module's K = 13 typed series
    text = text.replace("K = 8 reference series", "reference series typed to K = 13 (ca's text says K = 8)")
    return ok, f"#372's actual_k8, unmodified, reference O series read from the typed table of this module: {text}", lines


@check
def matches_372():
    tab = parse372()
    lines, ok = [], len(tab) == 8
    for ip, eta, Op, Om, rp, rm, dp, dm in ca.actual_rows(8, 13):
        p13p, p13m, _, _ = tab[(ca.pname(PAIRS[ip]), eta)]
        for k, (mine, pr) in enumerate(((dp, p13p), (dm, p13m))):
            good = within_digits(SCALE * mine, pr)
            ok &= good
            lines.append(f"{ca.pname(PAIRS[ip])} eta {eta} O{'+-'[k]}: {fmt(SCALE * mine)} against #372's printed {pr} {'ok' if good else 'FAIL'}")
    return ok, "the integrated O+- of the K = 8 start against the typed K = 13 series, 16 of 16 numbers equal #372's printed 'vs K = 13 series' column to three digits", lines


# ---------------------------------------------------------------- 10. the unmodified scripts
@check
def deps():
    clean = {}
    for f in ("conical_closure_ind.py", "conical_actual_ind.py", "conical_limit.py"):
        clean[f] = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", f], cwd=HERE).returncode == 0
    env = dict(os.environ, OMP_NUM_THREADS="1")
    sc = [f"--sercache={OPTS['sercache']}"] if "sercache" in OPTS else []
    script = os.path.join(HERE, "conical_actual_ind.py")
    # (a) the committed actual_k8 fails by design: its O reference is the K = 8 truncation
    p = subprocess.run([sys.executable, script, "--only=actual_k8"] + sc, capture_output=True, text=True, env=env)
    m = re.search(r"\[FAIL\] actual_k8: .*worst relative difference (\S+)", p.stdout)
    worst = mp.mpf(m.group(1)) if m else None
    ok_a = p.returncode == 1 and worst is not None and worst > ca.ACC
    if MUT == "deps-expect":
        ok_a = p.returncode == 0  # the mutation expects the committed K = 8 reference to pass
    # (b) the acceptance clause: the committed script's own --mutate=start-coef still fires
    q = subprocess.run([sys.executable, script, "--mutate=start-coef", "--only=start_series,actual"] + sc, capture_output=True, text=True, env=env)
    got = [a for ln in q.stdout.splitlines() if ln.startswith("FAILED: ") for a in ln[8:].split(",") if a]
    ok_b = q.returncode == 1 and sorted(got) == ["actual", "start_series"]
    ok = all(clean.values()) and ok_a and ok_b
    return ok, (f"the three imported scripts are unmodified against HEAD: {clean}; conical_actual_ind.py --only=actual_k8 as committed: exit "
                f"{p.returncode}, worst relative difference {m.group(1) if m else None} (fails by design at the K = 8 O series, above 1e-8): {ok_a}; "
                f"conical_actual_ind.py --mutate=start-coef --only=start_series,actual as committed: exit {q.returncode}, failed {sorted(got)}: {ok_b}")


# ================================================================ the O table
def write_table(path):
    r = o_typed(13)
    with open(path, "w") as fh:
        fh.write("# rho^3 O+ and rho^3 O-: coefficient of nu^n, polynomial in T = ln eta, entries in Q(F, C), F = F_inf, C = a_{4,0}\n")
        fh.write("# from the typed series through n = 12 (K = 13); O+ known through nu^13, O- through nu^15\n")
        for name in ("Op", "Om"):
            S = r[name]
            for n in range(4, S.prec):
                c = sp.expand(S.coeff(n))
                parts = []
                for j in range(S.tdeg(n), -1, -1):
                    cf = sp.factor(sp.cancel(c.coeff(ci.ST, j)))
                    if cf != 0:
                        parts.append(f"[{cf}] T^{j}")
                fh.write(f"{'O+' if name == 'Op' else 'O-'} nu^{n}: " + " + ".join(parts) + "\n")


# ================================================================ mutations (declared sets from the development runs)
MUTATIONS = {
    "a10-typo": (["actual_k8", "explains_372", "matches_372", "resid13", "series_pair13", "transcription"], "the typed (10,3) with 287F in place of 286F"),
    "a10-lead": (["matches_372", "resid13", "series_pair13", "transcription"], "the typed (10,0) with 8640001 C^4 in place of 8640000 C^4"),
    "a12-tail": (["matches_372", "resid13", "series_pair13", "transcription"], "the typed (12,4) with 399F in place of 398F"),
    "a12-sign": (["actual_k8", "explains_372", "matches_372", "resid13", "series_pair13", "transcription"], "the typed (12,5) with the opposite sign"),
    "a12-drop": (["actual_k8", "explains_372", "matches_372", "resid13", "series_pair13", "transcription"], "the n = 12 entries left out of the table"),
    "odd-11": (["matches_372", "resid13", "series_pair13", "transcription"], "a typed a_{11,0} = F (odd n vanish in #159)"),
    "ser-a2": (["actual_k8", "explains_372", "matches_372", "obstruction13", "pair_planted13", "planted_k8", "resid13", "series_pair13"], "#347's own: a_{2,0} = -F in the series input"),
    "pair-vieta": (["actual_k8", "direct13", "explains_372", "matches_372", "obstruction13", "pair_planted13", "planted_k8", "series_pair13"], "#347's own: the small pencil root as a product in place of a quotient"),
    "frob-rho": (["actual_k8", "direct13", "explains_372", "matches_372", "obstruction13", "pair_planted13", "planted_k8"], "#347's own: the factor eta dropped in d_rho of the Frobenius coefficient"),
    "start-coef": (["actual_k8", "matches_372", "pair_planted13"], "#372's own: a_{4,1} = F (F^2 + 8) in the integrator's start series"),
    "f3-sign": (["actual_k8", "matches_372"], "#372's own: the sign of the F' N_F term of F''' flipped"),
    "rank-dup": (["resid13"], "resid13's rank test with one perturbation polynomial of n = 12 repeated"),
    "trunc-skew": (["trunc13"], "the K = 10 and 12 truncations built from a table with 287F in place of 286F in (10,3)"),
    "dir-wrong": (["direct13"], "direct13 judges the series with 1e-3 nu^(p-1) planted in it"),
    "ref-k8": (["actual_k8"], "the reference series of actual_k8 left at K = 8 (the table not used)"),
    "digit-1pct": (["explains_372", "matches_372"], "my numbers scaled by 1.01 before the digit comparison with #372's table"),
    "deps-expect": (["deps"], "deps expects the committed actual_k8 to pass"),
}


# ================================================================ runner
def run_checks(only):
    failed = []
    t_all = time.time()
    for fn in CHECKS:
        name = fn.__name__
        if only is not None and name not in only:
            continue
        if name == "deps" and MUT not in (None, "deps-expect") and only is None:
            continue  # the unmodified-script check runs in the baseline and under its own mutation only
        t0 = time.time()
        try:
            res = fn()
            ok, text = res[0], res[1]
            lines = res[2] if len(res) > 2 else []
        except Exception as ex:  # a crash is a failure of the check
            ok, text, lines = False, f"EXCEPTION {type(ex).__name__}: {ex}", []
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {text}\n  ({time.time() - t0:.0f} s)", flush=True)
        for ln in lines:
            print("    " + ln)
        if not ok:
            failed.append(name)
        sys.stdout.flush()
    return failed, time.time() - t_all


def main():
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    ca.apply_mutation()
    only = ONLY.split(",") if ONLY else None
    print(f"conical_closure_ind_k13.py: mpmath {mp.__version__}, sympy {sp.__version__}, mutation {MUT}, sercache {OPTS.get('sercache')}", flush=True)
    failed, secs = run_checks(only)
    n = len([1 for fn in CHECKS if only is None or fn.__name__ in only])
    print(f"\nchecks: {n - len(failed)} passed, {len(failed)} failed {failed}. {secs:.0f} s")
    print("FAILED: " + ",".join(failed))
    if "table" in OPTS and MUT is None:
        write_table(OPTS["table"])
        print(f"table written to {OPTS['table']}")
    if MUT is not None:
        print(f"control {MUT}: declared {MUTATIONS[MUT][0]}, failed {sorted(failed)}")
        return 1 if failed else 0
    rc = 1 if failed else 0
    if "no-controls" not in OPTS and only is None:
        print("\n== Controls: each mutation must make exactly its declared checks fail ==")
        bad = 0
        logdir = OPTS.get("logdir")
        for name, (want, what) in MUTATIONS.items():
            t0 = time.time()
            cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}"] + ([f"--sercache={OPTS['sercache']}"] if "sercache" in OPTS else [])
            p = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
            if logdir:
                with open(os.path.join(logdir, f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(logdir, f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            got = []
            for line in p.stdout.splitlines():
                if line.startswith("FAILED: "):
                    got = [a for a in line[8:].split(",") if a]
            state = "FIRED" if want is not None and sorted(got) == sorted(want) else "SILENT" if not got else "EXTRA"
            if state != "FIRED":
                bad += 1
            print(f"[{state}] --mutate={name} ({what}): exit {p.returncode}, failed {got}, declared {want} ({time.time() - t0:.0f} s)", flush=True)
        print(f"controls: {len(MUTATIONS) - bad} of {len(MUTATIONS)} fired as declared")
        rc = rc or (1 if bad else 0)
    return rc


if __name__ == "__main__":
    sys.exit(main())
