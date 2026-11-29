"""#439: which masters carry zeta(5,3) into f8's coefficient -413696 = -2^12 * 101 (README of negative-mass-raw/I439-mac).

Rebuilds #379's chain and the 38 monomials of I_final left after the 102 odd relations (omega7_g9_red.BC, omega7_g9_mast.reduce_by_relations, imported unmodified), translates each into the
masters of #378's table (mast.mv_terms) and tabulates the zeta(5,3) part of c_m <m> at w7 = 0, constants at the closed forms of #438:
  layer A  per monomial m of the 38:   a_m = alpha_m / 4, with [zeta(5,3)](c_m <m>) = alpha_m pi + beta_m q
  layer B  per even master n:          b_n = sum_m alpha_mn / 4
f8's coefficient is that of Omega_7 = total(w7 = 0) / (4 pi). Checks PL1 PL2 T0 .. T6 as declared in the README.

    python omega7_g9_followups_439.py [--mutate=NAME] [--chain-cache=PATH] [--out=DIR]

Run from notes/wormhole_largeD with the repository venv. Exit status 1 when a check fails. --out writes contrib_A / contrib_B (json, csv) and is ignored under --mutate."""
import csv
import json
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_followups_438 as F  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_red as red  # noqa: E402
import order9_reduce_mv as X  # noqa: E402

MUTATIONS = ("tab_z53", "red_coef", "drop_master", "norm", "item_dup", "shape_q", "shape_rat", "w7_master", "tab_missing", "agg_dup", "list_drop")
MUTATE = None
RESULTS = []
PI_, Q_, Z3_, Z53_, W7_, C0_, C3_ = mast.PI_, mast.Q_, mast.Z3_, mast.Z53_, mast.W7_, mast.C0_, mast.C3_
TARGET = -413696                                  # -2^12 * 101, the issue's number; compared with, never used to build anything
NORM = 4                                          # Omega_7 = total / (4 pi): the pi cancels against the pi of the weight-9 coefficient


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def name_weight(nme):
    """weight of a master from its name (tokens g or g^e of order9_reduce_mv.GEN); '1' has weight 0"""
    if nme == "1":
        return 0
    w = 0
    for tok in nme.split("*"):
        g, _, e = tok.partition("^")
        assert g in X.GI, ("unknown generator in a master name", nme, g)
        w += X.WT[X.GI[g]] * (int(e) if e else 1)
    return w


def z53_of(expr):
    """the coefficient of zeta(5,3) in a polynomial (first power asserted)"""
    e = sp.expand(expr)
    assert e.coeff(Z53_, 2) == 0 and not e.coeff(Z53_, 0).has(Z53_), ("zeta(5,3) beyond first power", e)
    return sp.expand(e.coeff(Z53_, 1))


def split_pq(val):
    """val = alpha pi + beta q with rational alpha, beta (the zeta(5,3) part of a weight-9 quantity); anything else is an error"""
    val = sp.expand(val)
    if val == 0:
        return sp.Integer(0), sp.Integer(0)
    P = sp.Poly(val, PI_, Q_)
    assert set(P.monoms()) <= {(1, 0), (0, 1)}, ("zeta(5,3) part is not alpha pi + beta q", val)
    a, b = P.coeff_monomial(PI_), P.coeff_monomial(Q_)
    assert a.is_Rational and b.is_Rational, (a, b)
    return a, b


def clean(expr, fm):
    """a PR coefficient with the Jn symbols at the closed forms, c0 = c3 = 0 and w7 = 0"""
    return sp.expand(F.substitute(expr, fm).subs({C0_: 0, C3_: 0, W7_: 0}))


def aggregate(coefs, mvf, valf, norm=NORM, drop=None, dup=None):
    """{monomial: c} {monomial: {(master, parity): t}} {(master, parity): value}: A[m] = (a_m, beta_m / norm, {master: alpha_mn / norm}), B[n] = (b_n, q-part)"""
    A, B = {}, {}
    bugged = False
    for m, c in coefs.items():
        row = {}
        for (n, par), t in mvf(m).items():
            val = valf(n, par)
            if val == 0 or t == 0:
                continue
            a, b = split_pq(z53_of(c * t * val))
            if (a, b) != (0, 0):
                row[n] = (a, b)
        a_m = sum((a for a, b in row.values()), sp.Integer(0)) / norm
        q_m = sum((b for a, b in row.values()), sp.Integer(0)) / norm
        A[m] = (a_m, q_m, {n: ab[0] / norm for n, ab in row.items()})
        if dup == m:
            A[("dup", m)] = A[m]
        for n, (a, b) in row.items():
            if n == drop:
                continue
            ob = B.get(n, (sp.Integer(0), sp.Integer(0)))
            k = 2 if (MUTATE == "agg_dup" and not bugged) else 1       # control: the first item enters layer B twice
            bugged = True
            B[n] = (ob[0] + k * a / norm, ob[1] + k * b / norm)
    return A, B


def sums(A, B):
    return (sp.Add(*[v[0] for v in A.values()]), sp.Add(*[v[1] for v in A.values()]),
            sp.Add(*[v[0] for v in B.values()]), sp.Add(*[v[1] for v in B.values()]))


def check_pl1():
    """PL1: the aggregation routine on a synthetic reduction with hand-computed contributions (alpha, beta before the division by 4)"""
    coefs = {"A": 2 * PI_ + Q_, "B": 3 * PI_ - Q_, "C": 5 * PI_}
    mv = {"A": {("m1", 0): 1, ("m2", 0): 2}, "B": {("m1", 0): -1, ("m3", 0): 4}, "C": {("m2", 0): 1, ("o1", 1): 3}}
    tab = {("m1", 0): 7 * Z53_ + PI_ * Z3_, ("m2", 0): 3 * Z53_ - 2 * PI_**4, ("m3", 0): Z3_, ("o1", 1): PI_**2}
    A, B = aggregate(coefs, lambda m: mv[m], lambda n, p: tab[(n, p)])
    ea = {"A": (sp.Rational(26, 4), sp.Rational(13, 4)), "B": (sp.Rational(-21, 4), sp.Rational(7, 4)), "C": (sp.Rational(15, 4), 0)}
    eb = {"m1": (sp.Rational(-7, 4), sp.Rational(7, 2)), "m2": (sp.Rational(27, 4), sp.Rational(3, 2))}
    sa_, qa_, sb_, qb_ = sums(A, B)
    ok = all((A[k][0], A[k][1]) == v for k, v in ea.items()) and set(A) == set(ea) and B == eb and (sa_, qa_, sb_, qb_) == (5, 5, 5, 5)
    report("PL1", ok, f"planted: items {sorted((k, (str(v[0]), str(v[1]))) for k, v in A.items())}, masters {sorted((k, (str(v[0]), str(v[1]))) for k, v in B.items())}; "
           f"hand-computed per item and per master; sums (a, q, b, q) = {(sa_, qa_, sb_, qb_)}, 5 expected in each")


def table_survey(tab):
    """T0: zeta(5,3) in the table: counts by weight and first power (z53_of asserts it); the coefficients are returned, not asserted"""
    carriers, by_w, n_w = {}, {}, {}
    for n, e in tab.items():
        w = name_weight(n)
        n_w[w] = n_w.get(w, 0) + 1
        z = z53_of(e)
        if z != 0:
            carriers[n] = z
            by_w[w] = by_w.get(w, 0) + 1
    return carriers, by_w, n_w


def main(argv):
    global MUTATE
    out = None
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--chain-cache="):
            red.CACHE = a.split("=", 1)[1]
        elif a.startswith("--out="):
            out = os.path.expanduser(a.split("=", 1)[1])
        else:
            raise SystemExit(f"unknown argument {a}")
    t0 = time.time()
    red.D = D
    mast.D = D
    fm = F.forms()
    tab = mast.load_table()
    mast.setup()
    tr = mast.lt_free_trans()
    odd = mast.odd_values(fm["Jn2"])
    print(f"closed forms: " + "; ".join(f"{n} = {v}" for n, v in fm.items()) + f"; control: {MUTATE}", flush=True)
    check_pl1()
    carriers0, _, _ = table_survey(tab)
    tstar = max(carriers0, key=lambda n: abs(z53_of(tab[n]) / PI_))           # the carrier with the largest |alpha| of the unmutated table
    if MUTATE == "tab_z53":
        tab[tstar] = tab[tstar] + PI_ * Z53_
    if MUTATE == "shape_q":
        tab[tstar] = tab[tstar] + Q_ * Z53_
    if MUTATE == "shape_rat":
        tab[tstar] = tab[tstar] + Z53_
    # T0
    carriers, by_w, n_w = table_survey(tab)
    nonrat = sorted(n for n, z in carriers.items() if not z.is_Rational)
    ok0 = len(carriers) == 98 and by_w == {8: 98} and n_w.get(8) == 124 and not nonrat
    report("T0", ok0, f"table of {len(tab)} entries: zeta(5,3) in {len(carriers)} entries, by weight {dict(sorted(by_w.items()))}; weight-8 entries {n_w.get(8)}; first power; "
           f"rational coefficients as declared: {len(carriers) - len(nonrat)} of {len(carriers)} (#378: 98 of 124, none below weight 8)")
    shapes, badshape = {}, []
    for n, z in carriers.items():
        try:
            shapes[n] = split_pq(z)
        except AssertionError:
            badshape.append(n)
    okb = not badshape and all(b_ == 0 and a_ != 0 for a_, b_ in shapes.values())
    report("T0b", okb, f"the coefficient of zeta(5,3) of each of the {len(carriers)} carriers is alpha pi with alpha rational and nonzero (q-part 0): {sum(1 for a_, b_ in shapes.values() if b_ == 0 and a_ != 0)} of {len(carriers)}; "
           f"alpha from {min(a_ for a_, b_ in shapes.values())} to {max(a_ for a_, b_ in shapes.values())}" + (f"; not alpha pi + beta q: {badshape}" if badshape else ""))
    if badshape:
        print("stopped: a coefficient of zeta(5,3) in the table is not alpha pi + beta q, so no contribution is tabulated")
        bad = [c for c, ok in RESULTS if not ok]
        print(f"\n{len(RESULTS)} checks, {len(bad)} failed: {', '.join(bad)} ({time.time() - t0:.0f} s)")
        return 1
    # the reduction
    bc = red.BC()
    if bc.error:
        report("T1", False, bc.error)
        return 1
    red_, const, piv, indep, rows = mast.reduce_by_relations(bc.If, bc.kit)
    print(f"  I_final {len(bc.If)} monomials; {len(piv)} pivots; {len(red_)} monomials remain ({time.time() - t0:.0f} s)", flush=True)
    assert not (const.as_expr() + bc.Bsum.as_expr()).has(Z53_), "const or sum B carries zeta(5,3)"
    coefs = {ge: clean(c.as_expr(), fm) for ge, c in red_.items()}
    mvt = {ge: mast.mv_terms(ge, tr) for ge in red_}
    valf0 = lambda n, p: (tab[n] if p == 0 else odd[n])  # noqa: E731
    A0, B0 = aggregate(coefs, lambda m: mvt[m], valf0)
    mstar = max(A0, key=lambda m: abs(A0[m][0]))
    nstar = max(B0, key=lambda n: abs(B0[n][0]))
    print(f"  INFO control targets chosen from the unmutated pass: monomial {mast.gname(mstar)} (|a| = {abs(A0[mstar][0])}), master {nstar} (|b| = {abs(B0[nstar][0])})", flush=True)
    norm, drop, dup = NORM, None, None
    if MUTATE == "w7_master":
        n7 = sorted(n for ge in mvt for (n, p) in mvt[ge] if p == 0 and name_weight(n) == 7)[0]
        tab[n7] = tab[n7] + PI_ * Z53_
        print(f"  control w7_master: zeta(5,3) pi added to the weight-7 master {n7}", flush=True)
    if MUTATE == "tab_missing":
        del tab[nstar]
    if MUTATE == "red_coef":
        coefs[mstar] = 2 * coefs[mstar]
    if MUTATE == "drop_master":
        drop = nstar
    if MUTATE == "norm":
        norm = 2
    if MUTATE == "item_dup":
        dup = mstar
    valf = lambda n, p: (tab[n] if p == 0 else odd[n])  # noqa: E731
    # T5: before any contribution is formed
    used_even = {n for ge in mvt for (n, p) in mvt[ge] if p == 0}
    miss = sorted(n for n in used_even if n not in tab)
    carr5, _, _ = table_survey({n: e for n, e in tab.items() if n in used_even})
    wts = sorted({name_weight(n) for n in carr5})
    report("T5", not miss and set(wts) <= {8}, f"masters used by the translation (even) {len(used_even)}, of them with zeta(5,3) in the table {len(carr5)}; missing from the table {miss or 'none'}; weights of those with zeta(5,3) {wts}")
    if miss:
        bad = [c for c, ok in RESULTS if not ok]
        print(f"\nstopped: masters missing from the table\n{len(RESULTS)} checks, {len(bad)} failed: {', '.join(bad)} ({time.time() - t0:.0f} s)")
        return 1
    try:
        A, B = aggregate(coefs, lambda m: mvt[m], valf, norm, drop, dup)
    except AssertionError as e:
        report("T4", False, f"a contribution is not alpha pi + beta q with rational alpha, beta: {e}")
        bad = [c for c, ok in RESULTS if not ok]
        print(f"\n{len(RESULTS)} checks, {len(bad)} failed: {', '.join(bad)} ({time.time() - t0:.0f} s)")
        return 1
    sa, qa, sb, qb = sums(A, B)
    nz_a = sum(1 for v in A.values() if v[0] != 0 or v[1] != 0)
    # the assembled route (a second reduction, the full total, constants closed, c0 = c3 = w7 = 0)
    total, _ = F.build_total(bc, tab, bc.Bsum.as_expr())
    ta, tb = split_pq(z53_of(clean(total, fm)))
    f8z, f8q = ta / 4, tb / 4
    # PL2: the table's zeta(5,3) coefficients replaced by distinct primes times pi on every second carrier
    primes = list(sp.primerange(2, 400))
    tabp = dict(mast.load_table())
    for i, n in enumerate(sorted(carriers)):
        rho = primes[i // 2] if i % 2 == 0 else 0
        tabp[n] = sp.expand(tabp[n] - z53_of(tabp[n]) * Z53_ + rho * PI_ * Z53_)
    Ap, Bp = aggregate(coefs, lambda m: mvt[m], lambda n, p: (tabp[n] if p == 0 else odd[n]))
    totp, _ = F.build_total(bc, tabp, bc.Bsum.as_expr())
    tpa, tpb = split_pq(z53_of(clean(totp, fm)))
    spa, spq, spb, spbq = sums(Ap, Bp)
    report("PL2", spa == tpa / 4 and spb == tpa / 4 and spq == tpb / 4 and spbq == tpb / 4,
           f"planted: zeta(5,3) coefficients of the {len(carriers)} carriers replaced by prime * pi on every second one (0 on the others); layer A sum {spa} (q-part {spq}), layer B sum {spb} (q-part {spbq}), "
           f"assembled total {tpa / 4} (q-part {tpb / 4})")
    # T1 .. T6
    report("T1", sa == TARGET, f"layer A: sum of a_m over the {len(A)} monomials ({nz_a} nonzero) = {sa} (target {TARGET} = -2^12 * 101)")
    report("T2", sb == TARGET, f"layer B: sum of b_n over the {len(B)} even masters carrying zeta(5,3) = {sb} (target {TARGET})")
    report("T3", f8z == TARGET and sa == f8z and sb == f8z and f8z == -(2**12) * 101,
           f"assembled route: [zeta(5,3)] of Omega_7 from the full total = {f8z} (q-part {f8q}); equals layer A {sa} and layer B {sb}; -2^12 * 101 = {-(2**12) * 101}")
    report("T4", qa == 0 and qb == 0 and f8q == 0, f"the q-terms cancel: sum of the q-parts over layer A {qa}, over layer B {qb}, in the assembled total {f8q}; the zeta(5,3) part of the total is alpha pi + beta q with "
           f"alpha/4 = {f8z}, beta/4 = {f8q} and nothing else (split_pq asserts that form for every item)")
    # T6: the listing
    lab = lambda m: ("dup of " + mast.gname(m[1])) if m and m[0] == "dup" else mast.gname(m)  # noqa: E731
    rows_a = [(lab(m), v) for m, v in A.items() if v[0] != 0 or v[1] != 0]
    rows_a.sort(key=lambda r: -abs(r[1][0]))
    if MUTATE == "list_drop":
        rows_a = rows_a[1:]                                                      # control: the listing loses its largest row
    rows_b = sorted(((n, v) for n, v in B.items() if v[0] != 0 or v[1] != 0), key=lambda r: -abs(r[1][0]))
    print(f"\nlayer A: the {len(rows_a)} monomials of I_final with a zeta(5,3) part (a_m = alpha/4, q-part beta/4, share of {TARGET}, numerator factorized)")
    print("| monomial | masters used (alpha/4) | a_m | q-part | share | factorization of the numerator |\n|---|---|---|---|---|---|")
    jrow_a = []
    for g, (a_m, q_m, row) in rows_a:
        fz = sp.factorint(abs(a_m.p)) if a_m != 0 else {}
        sh = a_m / TARGET
        mm = ", ".join(f"{n}: {v}" for n, v in sorted(row.items()))
        print(f"| {g} | {mm} | {a_m} | {q_m} | {sh} | {'-' if a_m < 0 else ''}{'*'.join(f'{p}^{e}' if e > 1 else str(p) for p, e in fz.items()) or '0'} / {a_m.q} |")
        jrow_a.append(dict(monomial=g, a=str(a_m), q=str(q_m), share=str(sh), masters={n: str(v) for n, v in row.items()}))
    print(f"\nlayer B: the {len(rows_b)} even masters with a zeta(5,3) contribution (table coefficient [zeta(5,3)]tab[n], b_n, share, numerator factorized)")
    print("| master | weight | [zeta(5,3)] in the table | b_n | q-part | share | factorization of the numerator |\n|---|---|---|---|---|---|---|")
    jrow_b = []
    for n, (b_n, q_n) in rows_b:
        zc = z53_of(tab[n])
        fz = sp.factorint(abs(b_n.p)) if b_n != 0 else {}
        sh = b_n / TARGET
        print(f"| {n} | {name_weight(n)} | {zc} | {b_n} | {q_n} | {sh} | {'-' if b_n < 0 else ''}{'*'.join(f'{p}^{e}' if e > 1 else str(p) for p, e in fz.items()) or '0'} / {b_n.q} |")
        jrow_b.append(dict(master=n, weight=name_weight(n), table_z53=str(zc), b=str(b_n), q=str(q_n), share=str(sh)))
    la, lb = sp.Add(*[r[1][0] for r in rows_a]), sp.Add(*[r[1][0] for r in rows_b])
    report("T6", la == sa and lb == sb, f"the printed listings sum to the layer sums: layer A {la} over {len(rows_a)} rows, layer B {lb} over {len(rows_b)} rows")
    if out and MUTATE is None:
        json.dump(dict(A=jrow_a, B=jrow_b, total=str(f8z), target=TARGET), open(os.path.join(out, "contrib.json"), "w"), indent=1)
        for nm_, rows_, keys in (("A", jrow_a, ("monomial", "a", "q", "share")), ("B", jrow_b, ("master", "weight", "table_z53", "b", "q", "share"))):
            with open(os.path.join(out, f"contrib_{nm_}.csv"), "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(keys)
                for r in rows_:
                    w.writerow([r[k] for k in keys])
    bad = [c for c, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed{': ' + ', '.join(bad) if bad else ''} ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
