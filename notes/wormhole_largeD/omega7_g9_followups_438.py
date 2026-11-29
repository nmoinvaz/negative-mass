"""#438: SB and C0 of #379 restated with the constants Jn2, Jn3, Jmx at their closed forms (README of negative-mass-raw/I438-mac).

Rebuilds #379's chain, Laurent integrand, integrations by parts and boundary terms (omega7_g9_red.BC, imported unmodified), then checks
  JT, JT2  the declared closed forms equal what #378's table and #379's translations give (sympy)
  K1       the closed forms against mp.quad of their defining integrals (60 digits)
  PL1      planted: the substitution routine on polynomials with a known result
  SB1      sum B[F] with the closed forms: 0 exactly, no free symbol
  SBS      sum B[F] = (Jmx - Jmx*) P exactly, P != 0
  JNL0     Jnl does not occur in sum B[F] nor in the total of stage C
  C0r      the total of stage C with the closed forms: no Jn symbol, c0 and c3 cancel, only the constants and w7 left
  LN2r     f8 from that total is free of ln 2

    python omega7_g9_followups_438.py [--mutate=NAME] [--chain-cache=PATH]

Run from notes/wormhole_largeD with the repository venv. Exit status 1 when a check fails. --chain-cache=PATH reads (or, if absent, writes) the pickle of the chain's
weights; no mutation of this script touches the chain."""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9 as D  # noqa: E402
import omega7_g9_ibp as ibp  # noqa: E402
import omega7_g9_mast as mast  # noqa: E402
import omega7_g9_red as red  # noqa: E402

MUTATIONS = ("jmx_pert", "jmx_sign", "jmx_tab", "jn2_pert", "jn3_pert", "c0_shift", "sb_drop", "sub_skip", "jnl_leak")
MUTATE = None
RESULTS = []
PI_, Z3_, Z5_, Z7_, Z53_, Q_, W7_, C0_, C3_ = mast.PI_, mast.Z3_, mast.Z5_, mast.Z7_, mast.Z53_, mast.Q_, mast.W7_, mast.C0_, mast.C3_
JN = mast.JN_                                  # the symbols Jn2, Jn3, Jnl, Jmx
CONSTS = {"q", "pi_", "z3", "z5", "z7", "z53", "w7"}


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def forms():
    """the declared closed forms of Jmx, Jn2, Jn3 (sympy, c0 and c3 symbolic), with the control's break applied"""
    jmx = -sp.Rational(49, 1440) * PI_**5
    jn2 = PI_**4 / 240 - C0_
    jn3 = -C3_ - PI_**2 * Z3_ / 16 + sp.Rational(105, 128) * Z5_
    if MUTATE == "jmx_pert":
        jmx = jmx + PI_**5 / 1000
    if MUTATE == "jmx_sign":
        jmx = -jmx
    if MUTATE == "jn2_pert":
        jn2 = jn2 + PI_**4 / 480
    if MUTATE == "c0_shift":
        jn2 = PI_**4 / 240 - 2 * C0_
    if MUTATE == "jn3_pert":
        jn3 = jn3 + PI_**2 * Z3_ / 16
    return {"Jmx": jmx, "Jn2": jn2, "Jn3": jn3}


def substitute(expr, fm):
    """the closed forms in place of the constants (the routine every check below uses); sub_skip leaves Jmx free, the declared form of #379"""
    sub = {JN[n]: v for n, v in fm.items() if not (MUTATE == "sub_skip" and n == "Jmx")}
    return sp.expand(sp.sympify(expr).subs(sub))


def numeric(expr, c0, c3):
    return sp.lambdify([PI_, Z3_, Z5_, C0_, C3_], expr, "mpmath")(mp.pi, mp.zeta(3), mp.zeta(5), c0, c3)


def check_jt(tab, tr, fm):
    """JT: Jmx from the table; JT2: Jn2, Jn3 from the translations of N2, N3 (values at pi/2 minus the constants c0, c3)"""
    jmx_tab = sp.expand(2 * tab["C^2"] - tab["lt^4"])
    d1 = sp.expand(jmx_tab - fm["Jmx"])
    report("JT", d1 == 0, f"Jmx = 2 tab[C^2] - tab[lt^4] = {jmx_tab} against the declared {fm['Jmx']}: difference {d1}")
    jn2 = sp.expand(mast.value_pi2(tr["N2"]) - C0_)
    jn3 = sp.expand(mast.value_pi2(tr["N3"]) - C3_)
    d2, d3 = sp.expand(jn2 - fm["Jn2"]), sp.expand(jn3 - fm["Jn3"])
    report("JT2", d2 == 0 and d3 == 0, f"Jn2 = value at pi/2 of the translation of N2 - c0 = {jn2}, Jn3 = {jn3}, against the declared forms: differences {d2}, {d3}")


def check_k1(fm, dps=60):
    """K1: the declared forms (c0, c3 from the Nielsen routine) against quadratures of the defining integrals"""
    t0 = time.time()
    mp.mp.dps = dps
    lt = lambda a: mp.log(2 * mp.cos(a))  # noqa: E731
    Cf = lambda a: mp.clsin(2, mp.pi - 2 * a)  # noqa: E731
    pts = [0, mp.pi / 4, mp.pi / 2]
    q = {"Jmx": mp.quad(lambda a: 2 * Cf(a) ** 2 - lt(a) ** 4, pts),
         "Jn2": mp.quad(red.K2f, pts),
         "Jn3": mp.quad(lambda p: (mp.pi / 2 - p) * lt(p) ** 3, pts)}
    c0, c3 = mast.constants_zero(dps)
    dd = {n: mast.dg(numeric(fm[n], c0, c3), q[n]) for n in q}
    report("K1", min(dd.values()) >= 45, "closed forms against mp.quad of Jmx = int (2C^2 - lt^4), Jn2 = int K2, Jn3 = int (pi/2 - phi) lt^3 at 60 digits: "
           + ", ".join(f"{n} {float(d):.1f}" for n, d in dd.items()) + f" digits (bar 45; {time.time() - t0:.0f} s)")


def check_pl1(fm):
    """PL1: the substitution routine on planted polynomials with known results"""
    p1 = (JN["Jmx"] + sp.Rational(49, 1440) * PI_**5) * (Q_ + 1)
    p2 = p1 + (Q_ + 1) * PI_**5 / 1000
    r1, r2 = substitute(p1, fm), substitute(p2, fm)
    ok = r1 == 0 and sp.expand(r2 - (Q_ + 1) * PI_**5 / 1000) == 0
    report("PL1", ok, f"planted (Jmx + 49 pi^5/1440)(q + 1) -> {r1} (0 expected); the same plus (q + 1) pi^5/1000 -> {r2} ((q + 1) pi^5/1000 expected)")


def build_total(bc, tab, bsum):
    """the total sum B + const + sum red <.> of #379's stage C (omega7_g9_mast.stage_c, the lines before C0), constants symbolic"""
    mast.setup()
    tr = mast.lt_free_trans()
    red_, const, piv, indep, rows = mast.reduce_by_relations(bc.If, bc.kit)
    odd_sym = mast.odd_values(JN["Jn2"])
    tot = const.as_expr() + bsum
    for ge, c in red_.items():
        v, u, m = mast.mean_value(ge, tr, tab, odd_sym)
        assert not m, ("master missing from the table", m)
        tot += c.as_expr() * v
    return sp.expand(tot), tr


def main(argv):
    global MUTATE
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--chain-cache="):
            red.CACHE = a.split("=", 1)[1]
        else:
            raise SystemExit(f"unknown argument {a}")
    t0 = time.time()
    mp.mp.dps = 60
    red.D = D
    mast.D = D
    fm = forms()
    print(f"declared closed forms: " + "; ".join(f"{n} = {v}" for n, v in fm.items()) + f"; control: {MUTATE}", flush=True)
    tab = mast.load_table()
    if MUTATE == "jmx_tab":
        tab["lt^4"] = tab["lt^4"] + PI_**5 / 480
    mast.setup()
    tr = mast.lt_free_trans()
    check_jt(tab, tr, fm)
    check_pl1(fm)
    check_k1(fm)
    bc = red.BC()
    if bc.error:
        report("SB1", False, bc.error)
    else:
        print(f"  chain {bc.t_chain:.0f} s; Laurent integrand {len(bc.I)} monomials; {bc.nsteps} integrations by parts; I_final {len(bc.If)} monomials ({bc.t_build:.0f} s)", flush=True)
        bsum = bc.Bsum.as_expr()
        if MUTATE == "sb_drop":
            bsum = bsum - sp.Rational(12544, 135) * PI_**7 * Q_
        nterms = len(sp.Add.make_args(sp.expand(bsum)))
        # SB1
        sb = substitute(bsum, fm)
        report("SB1", sb == 0 and not sb.free_symbols, f"sum of the {len(bc.Bs)} boundary terms ({nterms} terms before the substitution, constants Jn2, Jn3, Jnl, Jmx) with the declared closed forms: "
               f"{sb}; free symbols {sorted(map(str, sb.free_symbols)) or 'none'}")
        # SBS
        P = sp.expand(sp.diff(bsum, JN["Jmx"]))
        rest = sp.expand(bsum - P * (JN["Jmx"] - fm["Jmx"]))
        okp = P != 0 and {str(s) for s in P.free_symbols} <= {"q", "pi_", "z3"}
        report("SBS", rest == 0 and okp, f"sum B - (Jmx - Jmx*) P with P = d(sum B)/dJmx = {sp.factor(P)}: remainder {rest}; P != 0, free symbols of P {sorted(map(str, P.free_symbols))}")
        # stage C total
        total, _ = build_total(bc, tab, bsum)
        if MUTATE == "jnl_leak":
            total = total + JN["Jnl"]
        cj = {n: sp.factor(sp.expand(sp.diff(total, JN[n]))) for n in ("Jn2", "Jn3", "Jnl", "Jmx")}
        print("  INFO coefficients of the constants in the total (#379's C0 declared them 0): " + "; ".join(f"{n}: {v}" for n, v in cj.items()), flush=True)
        jb = sp.expand(sp.diff(bsum, JN["Jnl"]))
        report("JNL0", jb == 0 and cj["Jnl"] == 0, f"coefficient of Jnl in sum B: {jb}; in the total: {cj['Jnl']}")
        ts = substitute(total, fm)
        c0c, c3c = sp.expand(sp.diff(ts, C0_)), sp.expand(sp.diff(ts, C3_))
        names = {str(s) for s in ts.free_symbols}
        left_j = sorted(n for n in names if n.startswith("Jn") or n == "Jmx")
        extra = sorted(names - CONSTS - {"c0", "c3"})
        report("C0r", not left_j and c0c == 0 and c3c == 0 and not extra and not ({"c0", "c3"} & names),
               f"total with the declared closed forms: Jn symbols left {left_j or 'none'}; coefficient of c0 {sp.factor(c0c)}, of c3 {sp.factor(c3c)}; free symbols {sorted(names)}")
        total0 = sp.expand(ts.subs({C0_: 0, C3_: 0}))
        om7 = sp.expand(sp.expand(total0.subs(W7_, 0)) / (4 * PI_))
        omc = [o.as_expr() for o in ibp.omega_closed()]
        f8 = sp.expand(om7 + sum(omc[j] * (4 * Q_) ** (7 - j) / sp.factorial(7 - j) for j in range(7)) + (4 * Q_) ** 8 / sp.factorial(8))
        dq = sp.expand(sp.diff(f8, Q_))
        slope = sp.expand(sp.diff(total0, W7_))
        print(f"  INFO slope in w7 of the total: {slope} (-4 pi expected); terms of Omega_7 {len(sp.Add.make_args(om7))}, of f8 {len(sp.Add.make_args(f8))}; "
              f"coefficient of z53 in f8 {sp.expand(f8).coeff(Z53_, 1)}", flush=True)
        report("LN2r", dq == 0, f"f8 = Omega_7 + sum Omega_j (4 ln 2)^(7-j)/(7-j)! + (4 ln 2)^8/8! from the total with the declared closed forms: d f8/d(ln 2) = {dq}")
    bad = [c for c, ok in RESULTS if not ok]
    print(f"{len(RESULTS)} checks, {len(bad)} failed{': ' + ', '.join(bad) if bad else ''} ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
