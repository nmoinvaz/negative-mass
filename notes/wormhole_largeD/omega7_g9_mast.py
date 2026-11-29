"""Stage C of the by-hand reduction of G9 (issue #379): the exact IBP relations that remove the primitives N2, N3, NL, MX from I_final, the translation of the
remaining monomials into the generators of order9_reduce_mv.py (K3 = -3 Q13 + (3/2) th^2 C - (3/2) th D3 + (3/4) G4, D4 = G4) and their values from the 270 derived masters of
issue #378 (table_270.json). Nothing here uses a number of #315."""
import json
import os
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9_fp as fpm  # noqa: E402
import omega7_g9_rel as rel  # noqa: E402
import order9_reduce_mv as X  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import mpmath as mp  # noqa: E402
import time  # noqa: E402

GN = fpm.GN
PI_, Z3_, Z5_, Z7_, Z53_ = sp.symbols("pi_ z3 z5 z7 z53")
LOC = {"pi_": PI_, "z3": Z3_, "z5": Z5_, "z7": Z7_, "z53": Z53_}
MV = {g[0]: sp.Symbol("mv_" + g[0]) for g in X.GEN}
MUTATE = None
TABLE_PATH = os.path.expanduser("~/Source/negative-mass-raw/I378-mac/table_270.json")


def load_table(path=TABLE_PATH):
    raw = json.load(open(path))
    return {k: sp.sympify(v, locals=LOC) for k, v in raw.items()}


def key_of(m):
    return X.master_name(m)


Fr = Fraction
CONSTSYM = {"pi": PI_, "z3": Z3_, "z5": Z5_, "z7": Z7_, "z53": Z53_}
W7_ = sp.Symbol("w7")
C0_, C3_ = sp.symbols("c0 c3")        # N2_tr(0), N3_tr(0): the translations are primitives up to a constant; true N = N_tr - c
JN_ = {n: sp.Symbol(n) for n in ("Jn2", "Jn3", "Jnl", "Jmx")}
D = None                      # the driver module, set by omega7_g9.main
_SETUP = False


def setup():
    global _SETUP
    if not _SETUP:
        X.setup()
        _SETUP = True


def lt_free_trans():
    """K3, D4, N2, N3 as lt-free polynomials in the generators and constants of order9_reduce_mv.py (found by exact linear algebra over the lt-free monomials, prim.py in the
    scratch; N2' = K2, N3' = K3, D4' = 2 D3, K3' = lt^3; TR checks the derivatives, TRV the values at pi/2)"""
    V, ps, pa, pm = X.V, X.pscale, X.padd, X.pmul
    p13c = Fr(-1, 4) if MUTATE == "tr_N2" else Fr(-1, 2)
    N2 = pa(pa(ps(V("P22"), Fr(-1, 4)), ps(V("P13"), p13c)), ps(pm(V("th"), V("K2")), Fr(1, 2)))
    K3 = pa(pa(pa(ps(V("Q13"), -3), ps(pm(pm(V("th"), V("th")), V("C")), Fr(3, 2))), ps(pm(V("th"), V("D3")), Fr(-3, 2))), ps(V("G4"), Fr(3, 4)))
    if MUTATE == "tr_K3":
        K3 = pa(K3, ps(V("G4"), Fr(1, 4)))
    D4 = V("G4")
    N3 = pa(pa(pa(pa(ps(V("P23"), Fr(3, 2)), ps(V("G5"), Fr(-9, 8))), ps(pm(V("th"), V("G4")), Fr(-3, 2))), ps(pm(pm(V("th"), V("th")), V("z3")), Fr(27, 16))),
            ps(pm(pm(V("th"), V("th")), V("D3")), Fr(3, 4)))
    return {"N2": N2, "K3": K3, "D4": D4, "N3": N3}


def deriv_poly(p):
    """d/dtheta of an lt-free polynomial of the ring (derivatives of the generators from order9_reduce_mv.DER)"""
    out = {}
    LT, TH = X.GI["lt"], X.GI["th"]
    for k, v in p.items():
        assert k[LT] == 0
        for i in range(X.NG):
            if k[i]:
                dg = X.const(1) if i == TH else X.DER[i]
                rest = list(k)
                rest[i] -= 1
                out = X.padd(out, X.pmul({tuple(rest): v * k[i]}, dg))
    return out


def poly_to_sympy(p):
    """{exponent: Fraction} over the generators and constants -> sympy, generators as mv_<name>"""
    tot = sp.Integer(0)
    for k, v in p.items():
        t = sp.Rational(v.numerator, v.denominator)
        for i, e in enumerate(k[:X.NG]):
            if e:
                t *= MV[X.GEN[i][0]] ** e
        for (cn, _), e in zip(X.CONST, k[X.NG:]):
            if e:
                t *= CONSTSYM[cn] ** e
        tot += t
    return sp.expand(tot)


def value_pi2(p):
    """the value at theta = pi/2 of an lt-free polynomial (order9_reduce_mv.VAL for the generators), a sympy expression in pi_, z3, ..."""
    tot = sp.Integer(0)
    for k, v in p.items():
        t = X.const(1)
        for i, e in enumerate(k[:X.NG]):
            if e:
                t = X.pmul(t, X.ppow(X.VAL[i], e))
        t = X.pmul(t, {tuple([0] * X.NG + list(k[X.NG:])): v})
        tot += poly_to_sympy(t)
    return sp.expand(tot)


def mv_poly(ge, tr):
    """a monomial of the integrand ring (exponent tuple in GN order) as a polynomial of the generators of order9_reduce_mv.py (X dict); u, 1/u, NL, MX must not occur"""
    d = dict(zip(GN, ge))
    bad = {n: d[n] for n in ("u", "ui", "NL", "MX") if d[n]}
    assert not bad, ("monomial outside the ring of the table", bad)
    out = X.const(1)
    for n in ("lt", "th", "C", "D3", "K2"):
        if d[n]:
            out = X.pmul(out, X.ppow(X.V(n), d[n]))
    for n, src in (("K3", "K3"), ("N2", "N2"), ("N3", "N3"), ("D4", "D4")):
        if d[n]:
            out = X.pmul(out, X.ppow(tr[src], d[n]))
    return out


ODD = None


def odd_values(jn2):
    """the means of the odd monomials of I_final (elementary): <th> = pi^2/8, <C> = D3(pi/2)/2 = 7 zeta(3)/8, <lt C> = [C^2/4] = 0, <K2> = N2(pi/2)"""
    c = Fr(7, 8) * 2 if MUTATE == "rd_master" else Fr(7, 8)
    return {"th": PI_**2 / 8, "C": sp.Rational(c.numerator, c.denominator) * Z3_, "lt*C": sp.Integer(0), "K2": jn2}


def mv_terms(ge, tr):
    """{(mv monomial name, parity): sympy coefficient} of the translation of a monomial"""
    out = {}
    for k, v in mv_poly(ge, tr).items():
        nme = X.master_name(tuple(k[:X.NG]))
        cf = sp.Rational(v.numerator, v.denominator)
        for (cn, _), e in zip(X.CONST, k[X.NG:]):
            if e:
                cf *= CONSTSYM[cn] ** e
        key = (nme, X.par_of(k))
        out[key] = out.get(key, 0) + cf
    return out


def mean_value_ring(ge, tr, tab, odd):
    """(<monomial> as sympy, [names of the masters used], [names missing from the table]) from the table (even) or the elementary values (odd);
    N2, N3 stand for their translations (primitives up to a constant)"""
    tot, used, missing = sp.Integer(0), [], []
    for (nme, par), cf in mv_terms(ge, tr).items():
        if par == 1:
            assert nme in odd, ("an odd monomial without a value", nme, ge)
            tot += cf * odd[nme]
        elif nme in tab:
            tot += cf * tab[nme]
        else:
            missing.append(nme)
        used.append(nme)
    return sp.expand(tot), used, missing


def mean_value(ge, tr, tab, odd):
    """as mean_value_ring, with the true primitives N2 = N2_tr - c0 and N3 = N3_tr - c3 (binomial expansion in the symbols c0, c3)"""
    out = [(tuple(ge), sp.Integer(1))]
    for nme, sym in (("N2", C0_), ("N3", C3_)):
        i = GN.index(nme)
        nxt = []
        for g, cf in out:
            e = g[i]
            for k in range(e + 1):
                g2 = list(g)
                g2[i] = k
                nxt.append((tuple(g2), cf * sp.binomial(e, k) * (-sym) ** (e - k)))
        out = nxt
    tot, used, missing = sp.Integer(0), [], []
    for g, cf in out:
        v, u, m = mean_value_ring(g, tr, tab, odd)
        tot += cf * v
        used += u
        missing += m
    return sp.expand(tot), used, missing


def reduce_by_relations(I_final, kit=None, wF=9, wm=8):
    """eliminate the primitives from I_final with the exact relations; returns (red {monomial: PR}, const PR, pivots, independent monomials, rows)"""
    rows = rel.relations(wF, kit)
    if MUTATE == "rel_row":
        ge, a, b = rows[34][2], rows[34][1], rows[34][0]            # F = C^3: the rows that feed I_final's constant (54 of 102) include this one
        rows[34] = (b, a + fpm.rq(1, 3) * fpm.PPI**4, ge)
    mons = rel.enum(wm, 0)
    piv, indep = rel.eliminate(rows, mons)
    red = {}
    const = fpm.PR.zero
    for ge, c in I_final.d.items():
        if ge in piv:
            r, rhs = piv[ge]
            const = const + c * rhs
            for k, v in r.items():
                red[k] = red.get(k, fpm.PR.zero) - c * fpm.rq(v.numerator, v.denominator)
        else:
            red[ge] = red.get(ge, fpm.PR.zero) + c
    red = {k: v for k, v in red.items() if v != 0}
    return red, const, piv, indep, rows


def gname(ge):
    return "*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(GN, ge) if e) or "1"


# ---------------------------------------------------------------------------------------------------------------
Q_ = sp.Symbol("q")
MGRID = (80, (1, 4), 34, 145)          # the grid of the masters (#316, #378): N 80, w 1/4, V 34, 145 working digits


def num_consts(expr, dps, c0=0, c3=0):
    """a polynomial in q, pi_, z3, z5, z7, z53, c0, c3 at dps digits"""
    import order9_reduce_mzv as M
    with mp.workdps(dps + 15):
        f = sp.lambdify([Q_, PI_, Z3_, Z5_, Z7_, Z53_, C0_, C3_], expr, "mpmath")
        v = f(mp.ln2, mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7), M.mzv_numeric((5, 3)), c0, c3)
    return v


def nielsen(n, p, x, dps):
    """S_{n,p}(x) = (-1)^(n+p-1) / ((n-1)! p!) int_0^1 ln^(n-1)(t) ln^p(1 - x t) / t dt"""
    with mp.workdps(dps + 10):
        f = lambda t: (mp.log(t) ** (n - 1) if n > 1 else 1) * mp.log(1 - x * t) ** p / t  # noqa: E731
        v = mp.quad(f, [0, mp.mpf(1) / 2, 1])
        return (-1) ** (n + p - (0 if MUTATE == "ns_sign" else 1)) * v / (mp.factorial(n - 1) * mp.factorial(p))


def check_ns(dps):
    """NS (planted): the Nielsen routine at x = 1 against the known multiple zeta values zeta(3,1) = pi^4/360, zeta(2,1,1) = zeta(4), zeta(3,1,1) = 2 zeta(5) - zeta(2) zeta(3)"""
    with mp.workdps(dps + 10):
        want = {(2, 2): mp.pi**4 / 360, (1, 3): mp.zeta(4), (2, 3): 2 * mp.zeta(5) - mp.zeta(2) * mp.zeta(3)}
        got = {k: nielsen(k[0], k[1], 1, dps) for k in want}
        dd = {k: dg(got[k], want[k]) for k in want}
    D.report("NS", min(dd.values()) >= dps - 5, "Nielsen routine at x = 1 against zeta(3,1), zeta(2,1,1), zeta(3,1,1): "
             + ", ".join(f"S{k[0]}{k[1]} {float(v):.1f}" for k, v in dd.items()) + f" digits (bar {dps - 5})")


def constants_zero(dps):
    """c0 = N2_tr(0) = -S22(-1)/4 - S13(-1)/2 and c3 = N3_tr(0) = (3/2) S23(-1): the even generators at theta = 0 (x = -z = -1), the odd ones and G5, D3 vanish there"""
    with mp.workdps(dps + 10):
        s22, s13, s23 = nielsen(2, 2, -1, dps), nielsen(1, 3, -1, dps), nielsen(2, 3, -1, dps)
        if MUTATE == "c0_wrong":
            s22 = 0
        return -s22 / 4 - s13 / 2, mp.mpf(3) / 2 * s23


def dg(a, b):
    """digits of agreement of a with b (relative; absolute when b is 0)"""
    if b == 0:
        return -mp.log10(abs(a)) if a != 0 else mp.mpf(999)
    if a == 0:                                                              # an exact zero against a quadrature: absolute digits
        return -mp.log10(abs(b))
    d = abs(a - b)
    return mp.mpf(999) if d == 0 else -mp.log10(d / max(abs(a), abs(b)))


def check_tr(tr):
    """TR: the translations of K3, D4, N2, N3 into the generators of order9_reduce_mv.py: the theta-derivative is the definition (exact in the ring)"""
    exp = {"N2": X.V("K2"), "K3": X.const(1, lt=3), "D4": X.pscale(X.V("D3"), 2), "N3": tr["K3"]}
    bad = {n: len(X.padd(deriv_poly(tr[n]), exp[n], -1)) for n in tr}
    lens = {n: len(tr[n]) for n in tr}
    D.report("TR", not any(bad.values()), "translations into #378's generators, the theta-derivative against the definition (N2' = K2, K3' = lt^3, D4' = 2 D3, N3' = K3), "
             f"residual terms {bad}, terms in the translations {lens}; NL and MX have no ring primitive (eliminated by the relations instead)")


def stage_c(bc):
    """the masters of I_final: relations, translation, table, C0, MA, RD3, RD7, LN2, REL"""
    t0 = time.time()
    setup()
    tr = lt_free_trans()
    check_tr(tr)
    tab = load_table()
    if MUTATE == "tab_entry":
        tab["lt^8"] = tab["lt^8"] + sp.Rational(1, 7) * PI_
    if MUTATE == "ma_drop":
        del tab["lt^8"]
    red, const, piv, indep, rows = reduce_by_relations(bc.If, bc.kit)
    print(f"  INFO REL0: {len(rows)} relations <F'> = B[F] (odd lt-free F of weight <= 9) over {len(rel.enum(8, 0))} even monomials of weight <= 8: {len(piv)} pivots, {len(indep)} independent; "
             f"I_final has {len(bc.If)} monomials, {len(red)} remain after the relations ({time.time() - t0:.0f} s)", flush=True)
    # the masters used, and the constants
    jn2 = value_pi2(tr["N2"]) - (2 if MUTATE == "c0c_shift" else 1) * C0_                                                # N2(pi/2) = N2_tr(pi/2) - c0
    jn3 = value_pi2(tr["N3"]) - C3_
    jmx = 2 * tab["C^2"] - tab["lt^4"]
    if MUTATE == "c0_N2":
        jn2 = jn2 + PI_**4 / 480
    odd_sym = odd_values(JN_["Jn2"])
    used, missing, odd_used = {}, [], set()
    tot = const.as_expr() + bc.Bsum.as_expr()
    for ge, c in red.items():
        v, u, m = mean_value(ge, tr, tab, odd_sym)
        missing += m
        for nme in u:
            used[nme] = used.get(nme, 0) + 1
        tot += c.as_expr() * v
    names_odd = sorted(n for n in used if n in odd_sym)
    names_even = sorted(n for n in used if n not in odd_sym)
    D.report("MA", not missing, f"{len(names_even)} even masters in the table (all weights <= 8, none free: missing {sorted(set(missing)) or 'none'}), {len(names_odd)} elementary odd means {names_odd}; "
             f"the primitives left after the relations: {[gname(g) for g in red if g[GN.index('N2')] or g[GN.index('N3')]]}")
    tot = sp.expand(tot)
    P = sp.Poly(tot, *JN_.values())
    rest = {mon: cf for mon, cf in P.terms() if any(mon)}
    D.report("C0", not rest, "coefficients of the constants Jn2, Jn3, Jnl, Jmx (the values at pi/2 of the primitives N2, N3, NL, MX; Jn2 = pi^4/240 by the translation, Jmx = 2<C^2> - <lt^4> by the table) "
             "in sum B + const + sum red <.> (declared 0): " + ("0" if not rest else "; ".join(f"{list(JN_)[[i for i, e in enumerate(mon) if e][0]] if sum(mon) == 1 else mon}: {sp.factor(cf)}" for mon, cf in rest.items())))
    sub = {JN_["Jn2"]: jn2, JN_["Jn3"]: jn3, JN_["Jmx"]: jmx}
    total = sp.expand(tot.subs(sub))
    c0c = sp.expand(sp.diff(total, C0_))
    c3c = sp.expand(sp.diff(total, C3_))
    D.report("C0c", c0c == 0 and c3c == 0, "the constants of integration of the translations (N2 = N2_tr - c0 with c0 = N2_tr(0), N3 = N3_tr - c3): coefficient of c0 in the total "
             f"{sp.factor(c0c)}, of c3 {sp.factor(c3c)} (declared in the amendment A1 after the first development run: the translations are primitives up to a constant)")
    total = sp.expand(total.subs({C0_: 0, C3_: 0}))
    left = sorted(str(s) for s in total.free_symbols if str(s) not in ("q", "pi_", "z3", "z5", "z7", "z53", "w7"))
    slope = sp.expand(sp.diff(total, W7_))
    D.report("RD3", sp.expand(slope + 4 * PI_) == 0 and not left, f"slope in w7 of sum B + const + sum red <.> (Jn2 = {jn2} with c0 -> 0, Jn3 = {jn3}, Jmx = {sp.factor(jmx)}): {slope} (-4 pi expected); free symbols left besides the constants: {left or 'none'}")
    om7 = sp.expand(sp.expand(total.subs(W7_, 0)) / (4 * PI_))
    if MUTATE == "ln2_leak":
        om7 = om7 + 16 * Q_ * PI_**2 * Z3_
    print("  Omega_7 =", sp.sstr(om7), flush=True)
    omc = [o.as_expr() for o in __import__("omega7_g9_ibp").omega_closed()]
    f8 = sp.expand(om7 + sum(omc[j] * (4 * Q_) ** (7 - j) / sp.factorial(7 - j) for j in range(7)) + (4 * Q_) ** 8 / sp.factorial(8))
    dq = sp.expand(sp.diff(f8, Q_))
    print("  f8 =", sp.sstr(f8), flush=True)
    D.report("LN2", dq == 0, f"f8 = Omega_7 + sum Omega_j (4 ln 2)^(7-j)/(7-j)! + (4 ln 2)^8/8! from the reduction: d f8/d(ln 2) = {dq}; terms of Omega_7: {len(sp.Add.make_args(om7))}, of f8: {len(sp.Add.make_args(f8))}")
    return dict(tr=tr, tab=tab, red=red, const=const, tot=tot, total=total, om7=om7, f8=f8, jn2=jn2, jn3=jn3, jmx=jmx, odd_sym=odd_sym, c0c=c0c)


def stage_c_numeric(bc, sc):
    """REL (the relations, numerically) and RD7 (Omega_7 of the reduction against the hierarchy's own) on one grid"""
    t0 = time.time()
    grid = D.CGRID if D.CGRID_ON else nm.EGRID
    bar = D.report_bar["C"] if D.CGRID_ON else D.report_bar["E"]
    N, w, V, dps = grid
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        nd = nm.Nodes8(B)
        dl = {}
        for lab, o7 in (("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            pv = nd.params()
            pv["w7"] = o7
            nd.pvals = pv
            lhs = nd.integral(nd.valuesX(bc.If))
            rhs = nd.pr_value(sc["const"])
            for ge, c in sc["red"].items():
                rhs += nd.pr_value(c) * nd.integral(nd.monoval(ge, GN))
            dl[lab] = (lhs, rhs, dg(lhs, rhs))
        D.report("REL", all(v[2] >= bar for v in dl.values()), "quadrature of I_final against const + sum red x quadrature of the remaining monomials (Omega_7 = 0, 1/2): "
                 + ", ".join(f"{nm.nd(v[0], 20)} / {nm.nd(v[1], 20)}: {float(v[2]):.1f}" for v in dl.values()) + f" digits (bar {bar}; {time.time() - t0:.0f} s)")
        Om, _, _, _ = nm.omega_chain(B, 9)
        left = sc["om7"].free_symbols - {Q_, PI_, Z3_, Z5_, Z7_, Z53_, C0_, C3_}
        if left:
            D.report("RD7", False, f"Omega_7 of the reduction not evaluated: free symbols left {sorted(map(str, left))} (the constants of integration do not cancel)")
            return
        with mp.workdps(60):
            v7 = mp.mpf(str(num_consts(sc["om7"], 60)))
            d7 = dg(Om[7], v7)
            bar7 = bar if D.CGRID_ON else 40
            D.report("RD7", d7 >= bar7, f"Omega_7 of the reduction = {nm.nd(v7, 40)} against the hierarchy's own Omega_7 = {nm.nd(Om[7], 40)} (grid N = {N}, w = {w[0]}/{w[1]}, V = {V}): "
                     f"{float(d7):.1f} digits (bar {bar7}; {time.time() - t0:.0f} s)")


def check_mq(bc, sc):
    """MQ: every master of I_final (its closed form from the table, translated, true primitives) and the constants Jn2, Jn3, Jmx against the quadrature of the master grid"""
    t0 = time.time()
    N, w, V, dps = D.CGRID if D.CGRID_ON else ((76,) + MGRID[1:] if D.MGRID2_ON else MGRID)
    bar = 12 if D.CGRID_ON else 100
    tr, tab = sc["tr"], sc["tab"]
    check_ns(dps)
    c0n, c3n = constants_zero(dps)
    print(f"  c0 = {nm.nd(c0n, 30)}, c3 = {nm.nd(c3n, 30)} ({time.time() - t0:.0f} s)", flush=True)
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        nd = nm.Nodes8(B)
        print(f"  master grid built ({time.time() - t0:.0f} s)", flush=True)
        odd = odd_values(sc["jn2"])
        res = []
        for ge in sc["red"]:
            v, _, miss = mean_value(ge, tr, tab, odd)
            if miss:
                continue
            ref = nd.integral(nd.monoval(ge, GN))
            res.append((gname(ge), dg(num_consts(v, dps - 5, c0n, c3n), ref), num_consts(v, dps - 5, c0n, c3n), ref))
        jc = [("Jn2", sc["jn2"], nd.Jn2), ("Jn3", sc["jn3"], nd.Jn3), ("Jmx", sc["jmx"], nd.Jmx)]
        jres = [(n, dg(num_consts(v, dps - 5, c0n, c3n), ref), num_consts(v, dps - 5, c0n, c3n), ref) for n, v, ref in jc]
        for n, d, a, b in sorted(res + jres, key=lambda r: r[1])[:6]:
            print(f"  lowest: {n}: {float(d):.1f} digits, closed form {nm.nd(a, 25)}, quadrature {nm.nd(b, 25)}", flush=True)
    worst = min(r[1] for r in res)
    wj = min(r[1] for r in jres)
    D.report("MQ", worst >= bar and wj >= bar, f"{len(res)} monomials of I_final after the relations (closed forms from the table, translated, true primitives with c0 = N2_tr(0) from the Nielsen integrals) "
             f"against the quadrature of the master grid (N = {N}, w = {w[0]}/{w[1]}, V = {V}, {dps} digits): worst {float(worst):.1f} digits at {min(res, key=lambda r: r[1])[0]} (bar {bar}); constants "
             + ", ".join(f"{n} {float(d):.1f}" for n, d, _, _ in jres) + f" digits ({time.time() - t0:.0f} s)")
