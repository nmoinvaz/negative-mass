"""Issue #378: the reduction of order8_reduce_mv2.py (issue #316) extended to weight 8, its Euler-sum closure, and the checks.

    python3 order9_reduce.py [exact] [w7] [num] [pslq] [table] [--masters=FILE.json] [--masters2=FILE2.json] [--digits=D] [--nq=Q] [--mutate=NAME] [--out=FILE.json] [--stats=FILE.json]

exact   the multiple zeta values of weight <= 8 (MZ1, MZ2), the tables against mpmath's own evaluators (TB1 .. TB5), the system without and with the Euler-sum relations
        (CONS, FULL, RES0, RES1), the planted weight-8 integrands by direct quadrature (PL8)
w7      the planted weight-7 part: the old ring reproduces #316 (W7A), its Euler-sum closure equals #316's identified closed forms (W7B) and #377's (W7C), the extended
        ring does not change a weight-7 master of the old ring (W7D), and without Euler sums it leaves two weight-7 masters free whose Euler-sum values reproduce #377's (W7E)
num     the masters file (order9_reduce_num.py): the node samples (ND4, ND6), the Beta moments (BETA), every relation of the system (REL), every derived master (SOL), the grids (GRID)
pslq    PSLQ of each master the system without Euler sums leaves free, in pi x (pi^8, pi^2 z3^2, z3 z5, zeta(5,3)), with its controls (PS*, PC*)
table   the closed forms of all masters (output of record)
Every check prints `CHECK id PASS|FAIL detail`; the exit status is 1 if any fails.  --mutate=NAME breaks one step on purpose (names in the raw README)."""
import json
import math
import os
import re
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import order9_reduce_es as E  # noqa: E402
import order9_reduce_mv as X  # noqa: E402
import order9_reduce_mzv as M  # noqa: E402
import order9_reduce_num as N  # noqa: E402

RAWD = os.path.join(HERE, "..", "..", "..", "negative-mass-raw")
J316 = os.path.join(RAWD, "I316-mac", "masters_119_ident.json")
J377 = os.path.join(RAWD, "I377-mac", "masters_derived_03.json")
MUTATE = None
RESULTS = []
PERMASTER = {}                                                            # per master: weight, digits of the closed form against the quadrature, digits between grids
CS = [c[0] for c in X.CONST]
SYMS = sp.symbols("pi_ z3 z5 z7 z53", real=True)
DIGITS = 100
NQ = 30                                                                   # working digits of the quadrature of the Nielsen rows in PL8


def check(cid, ok, detail=""):
    RESULTS.append((cid, bool(ok), detail))
    print(f"CHECK {cid} {'PASS' if ok else 'FAIL'} {detail}", flush=True)


def digits(err, scale=1):
    err = abs(err)
    if err == 0:
        return 999.0
    return float(-mp.log10(err / max(abs(scale), mp.mpf(1))))


def setup_all(mut, ring="ext"):
    X.setup(mut, ring=ring)
    M.setup(mut)
    E.setup(mut)
    E.reset_all()
    N.setup(mut)


# ---------------------------------------------------------------- exact: the multiple zeta values
def part_mzv():
    t0 = time.time()
    VAL, infos = M.reduce_all(8)
    rows = [f"{w}: unknowns {i.get('unknowns')}, relations {i.get('relations')}, rank {i.get('rank')}, free {i.get('free')}" for w, i in sorted(infos.items()) if w > 2]
    for r in rows:
        print("  MZV weight " + r, flush=True)
    ok = all(infos.get(w, {}).get("consistent", False) and infos.get(w, {}).get("determined", False) for w in range(3, 9)) and infos.get(8, {}).get("rank") == 63
    check("MZ1", ok, f"consistent and determined through weight 8; weight 8: {infos.get(8, {}).get('unknowns')} unknowns, rank {infos.get(8, {}).get('rank')} (zeta(5,3) the one free value)")
    if not ok:
        check("MZ2", False, "no closed forms to compare")
        return None
    with mp.workdps(70):
        zv = M.numeric_consts(70)
        worst, cnt = mp.mpf(0), 0
        for c, P in VAL.items():
            ref = M.mzv_numeric(c)
            err = abs(P.num(zv) - ref)
            worst = max(worst, err / max(abs(ref), mp.mpf(10) ** -20))
            cnt += 1
        check("MZ2", worst < mp.mpf(10) ** -45, f"{cnt} admissible values of weight 2 .. 8 against the iterated-integral evaluator: worst relative difference {mp.nstr(worst, 3)} ({time.time() - t0:.0f} s)")
    return VAL


# ---------------------------------------------------------------- exact: the tables against mpmath
THETAS = [mp.mpf("0.4"), mp.mpf("0.9"), mp.mpf("1.35")]


def part_tables():
    with mp.workdps(40):
        cv = N.consts(40)
        names = [g[0] for g in X.GEN]
        e1 = e3 = e5 = mp.mpf(0)
        for th in THETAS:
            gv = N.direct_gens(th)
            a = mp.pi - 2 * th
            for n in range(1, 9):
                A, B = X.AB[n]
                e1 = max(e1, abs(N.poly_eval(A, gv, cv) - mp.clcos(n, a)), abs(N.poly_eval(B, gv, cv) + mp.clsin(n, a)))
            hv = N.direct_holo(th)
            for hn, (w, (Re, Im)) in X.HOLO.items():
                z = mp.mpc(N.poly_eval(Re, gv, cv), N.poly_eval(Im, gv, cv))
                e5 = max(e5, abs(z - hv[hn]))
        check("TB1", e1 < mp.mpf(10) ** -30, f"A_n, B_n (n = 1 .. 8) of the exact tables against clcos, clsin at three angles: {mp.nstr(e1, 3)}")
        th0 = mp.mpf("0.9")
        gv0 = N.direct_gens(th0)
        e2 = mp.mpf(0)
        worst2 = ""
        for i, poly in sorted(X.DER.items()):
            name = X.GEN[i][0]
            num = mp.diff(lambda t: N.direct_one(name, t), th0)
            err = abs(N.poly_eval(poly, gv0, cv) - num)
            if err > e2:
                e2, worst2 = err, name
        check("TB2", e2 < mp.mpf(10) ** -20, f"the derivative law of every generator (mp.diff of the direct function) at theta = 0.9: worst {mp.nstr(e2, 3)} ({worst2})")
        e4 = mp.mpf(0)
        hpi = mp.pi / 2
        gpi = N.direct_gens(hpi, lt_ok=False)
        for i, poly in sorted(X.VAL.items()):
            name = X.GEN[i][0]
            e4 = max(e4, abs(N.poly_eval(poly, {}, cv) - gpi[name]))
        check("TB3", e4 < mp.mpf(10) ** -30, f"the value of every generator at theta = pi/2 against the direct evaluators: {mp.nstr(e4, 3)}")
        check("TB4", e5 < mp.mpf(10) ** -30, f"the holomorphic blocks f, L_2 .. L_8, six Nielsen functions (real and imaginary parts of the tables) at three angles: {mp.nstr(e5, 3)}")


# ---------------------------------------------------------------- the systems
def to_sym(val, fs=None):
    return X.to_sympy(val, fs)


def to_sym_s(val, S):
    """closed form of a solved master; a system that leaves masters free (a broken relation set) gives them symbols, so comparisons fail instead of crashing"""
    return X.to_sympy(val, [sp.Symbol(f"E{i}") for i in range(len(S.free))])


def residual_check(S, cid, label):
    """every relation with the solution substituted, in sympy: residual 0"""
    t0 = time.time()
    fs = [sp.Symbol(f"F{i}") for i in range(len(S.free))]
    ksym = {}
    bad, nrow = 0, 0
    worst = None
    for w, eqs in sorted(S.eqs.items()):
        for tag, R, extra in eqs:
            tot = -to_sym({(cpart, -1): v for cpart, v in _const_part(extra).items()})
            for k, v in R.items():
                m = X.gpart(k)
                if m not in ksym:
                    ksym[m] = to_sym(S.known[m], fs)
                cm = sp.Mul(*[SYMS[i] ** e for i, e in enumerate(X.cpart(k))])
                tot += sp.Rational(v.numerator, v.denominator) * cm * ksym[m]
            r = sp.expand(tot)
            nrow += 1
            if r != 0:
                bad += 1
                worst = worst or (tag, str(r)[:80])
    check(cid, bad == 0, f"{label}: {nrow} relations (Beta, MV, IBP{' and ES' if cid == 'RES1' else ''}) with the solution substituted, {bad} nonzero residuals ({time.time() - t0:.0f} s) {worst or ''}")


def _const_part(extra):
    out = {}
    for k, v in extra.items():
        assert not any(k[:X.NG])
        out[X.cpart(k)] = out.get(X.cpart(k), 0) + v
    return out


def part_systems():
    """S0: extended ring, no Euler sums (the masters left free); S1: with them"""
    t0 = time.time()
    try:
        S0 = X.solve(8, verbose=True)
    except RuntimeError as err:                                              # a broken relation set: the check fails, the run goes on
        check("CONS", False, "without Euler sums: " + str(err)[:200])
        return None, None
    fr0 = [(w, X.master_name(m)) for w, m in S0.free]
    print("  masters left free without Euler sums:", fr0, flush=True)
    print("  per weight (unknowns, relations, rank, free):", {w: (i["unknowns"], i["relations"], i["rank"], len(i["free"])) for w, i in S0.info.items()}, flush=True)
    S1 = None
    try:
        S1 = X.solve(8, verbose=True, es=E.es_relations)
        check("CONS", True, f"no relation inconsistent (Beta, MV, IBP, ES) through weight 8 ({time.time() - t0:.0f} s)")
    except RuntimeError as err:
        check("CONS", False, str(err)[:200])
    if S1 is not None:
        nfree = len(S1.free)
        rows = {w: (i["unknowns"], i["relations"], i["rank"]) for w, i in S1.info.items()}
        check("FULL", nfree == 0, f"with the Euler-sum relations {nfree} masters of weight <= 8 stay free (unknowns, relations, rank by weight: {rows})")
    if MUTATE == "sol_perturb":                                              # break the solution of one weight-8 master in each system
        from fractions import Fraction
        for S in (S0, S1):
            if S is None:
                continue
            m = next(m for m in sorted(S.known) if X.wt_of(m + (0,) * X.NC) == 8 and m not in S.freeidx)
            S.known[m] = dict(S.known[m])
            key = ((0,) * X.NC, -1)
            S.known[m][key] = S.known[m].get(key, 0) + Fraction(1, 7)
    residual_check(S0, "RES0", "without Euler sums")
    if S1 is not None:
        residual_check(S1, "RES1", "with Euler sums")
    return S0, S1


# ---------------------------------------------------------------- planted weight 8 by direct quadrature
def parse_tag(tag):
    m = re.match(r"(ES j=(\d+)|MV) (.*)$", tag)
    j = int(m.group(2)) if m.group(2) else 0
    key = m.group(3)
    parts = key.split("*")
    a = int(parts[0][2:])
    ex = [(p.split("^")[0], int(p.split("^")[1])) for p in parts[1:]]
    return j, a, ex


def part_pl8(S1):
    """weight-8 rows without Nielsen functions, and one row per Nielsen function, against mp.quad of the defining integrand (30 digits)"""
    if S1 is None:
        check("PL8", False, "no system")
        return
    t0 = time.time()
    with mp.workdps(NQ):
        cv = N.consts(NQ)
        sel = []
        seen = set()
        for tag, R, extra in S1.eqs[8]:
            if tag.startswith("IBP"):
                continue
            j, a, ex = parse_tag(tag)
            has_s = any(n.startswith("S") for n, _ in ex)
            if not has_s:
                sel.append((tag, j, a, ex, extra, NQ))
            else:
                kinds = tuple(sorted({n for n, _ in ex if n.startswith("S")}))
                if kinds not in seen and j >= 1:
                    seen.add(kinds)
                    sel.append((tag, j, a, ex, extra, NQ))
        worst, wtag, n_ok = mp.mpf(0), "", 0
        bykind = {}
        names_all = sorted({n for _, _, _, ex, _, _ in sel for n, _ in ex})
        for tag, j, a, ex, extra, dq in sel:
            names = {n for n, _ in ex}

            def integrand(sv, j=j, a=a, ex=ex, names=names):                   # sv = pi/2 - theta
                hv = N.direct_holo_s(sv, names | {"f"})
                H = hv["f"] ** a
                for n, k in ex:
                    H *= hv[n] ** k
                return (mp.log(2 * mp.sin(sv)) ** j) * H.real
            with mp.workdps(dq):
                val = mp.quad(integrand, [0, mp.mpf(10) ** -6, mp.mpf(10) ** -3, mp.pi / 4, mp.pi / 2])
            ref = N.poly_eval(extra, {}, cv) if extra else mp.mpf(0)
            err = abs(val - ref)
            kind = "S" if any(n.startswith("S") for n in names) else "pure"
            bykind[kind] = max(bykind.get(kind, mp.mpf(0)), err / max(abs(ref), mp.mpf(1)))
            if err / max(abs(ref), mp.mpf(1)) > worst:
                worst, wtag = err / max(abs(ref), mp.mpf(1)), tag
            n_ok += 1
        check("PL8", worst < mp.mpf(10) ** -(NQ - 15), f"{n_ok} weight-8 relations (MV, ES; every holomorphic factor f, L_2 .. L_8, S_12 .. S_32 among them) against mp.quad of the defining integrand: worst {mp.nstr(worst, 3)} at {wtag}; by kind {({k: mp.nstr(v, 3) for k, v in bykind.items()})} ({time.time() - t0:.0f} s)")


# ---------------------------------------------------------------- weight 7 (planted)
def to_exact_equal(e1, e2):
    return sp.expand(e1 - e2) == 0


def part_w7(S0, S1):
    """W7A .. W7D"""
    import order8_reduce_mv2 as V2
    names12 = [str(g) for g in V2.GENS]
    # my old ring, no Euler sums
    setup_all(MUTATE, ring="old")
    try:
        S7 = X.solve(7)
    except RuntimeError as err:
        check("W7A", False, "the old ring without Euler sums: " + str(err)[:150])
        setup_all(MUTATE, ring="ext")
        return None, None
    fr7 = [X.master_name(m) for w, m in S7.free]
    fs = [sp.Symbol(f"F{i}") for i in range(len(S7.free))]

    def to21(e12):
        d = dict(zip(names12, e12))
        return tuple(d.get(g[0], 0) for g in X.GEN)
    known2, free2 = V2.solve(7)
    mine = {m: to_sym(S7.known[m], fs) for m in S7.known}
    sub = {}
    for m12, sym in free2.items():
        sub[sym] = mine[to21(m12)]
    bad = 0
    for m12, expr in known2.items():
        e = sp.expand(sp.sympify(expr).subs(sub)) if not isinstance(expr, (int, sp.Integer)) else sp.Integer(expr)
        if not to_exact_equal(e, mine[to21(m12)]):
            bad += 1
    ok = len(known2) + len(free2) == len(S7.known) and len(free2) == len(S7.free) and bad == 0
    check("W7A", ok, f"the old ring without Euler sums: {len(S7.free)} free masters {fr7} (#316: {len(free2)}); {len(S7.known)} masters of weight <= 7 ({len(known2)} determined in #316), {bad} differ from order8_reduce_mv2.py after substituting its free masters")
    # old ring + ES
    S7e = None
    try:
        S7e = X.solve(7, es=E.es_relations)
    except RuntimeError as err:
        check("W7B", False, "old ring with Euler sums: " + str(err)[:150])
        check("W7C", False, "no system")
    if S7e is not None:
        ident = json.load(open(J316))
        names11 = ["lt", "u", "ui", "th", "C", "D3", "K2", "K3", "N2", "D4", "N3"]
        n_cmp, n_bad, n_zero = 0, 0, 0
        for key, ent in ident.items():
            ge = [int(x) for x in key.split(",")]
            d = dict(zip(names11, ge))
            if any(d[n] for n in ("u", "ui", "K3", "N2", "D4", "N3")) or ent is None:
                continue
            m = tuple(d.get(g[0], 0) for g in X.GEN)
            if m not in S7e.known:
                n_bad += 1
                continue
            mine_v = to_sym_s(S7e.known[m], S7e)
            if ent.get("zero"):
                ref = sp.Integer(0)
                n_zero += 1
            else:
                pi_, z3, z5, z7, _ = SYMS
                ref = 0
                for b, c in ent["coef"].items():
                    a_, bb, cc, dd = eval(b, {"__builtins__": {}})
                    ref += sp.Rational(c, ent["den"]) * pi_ ** (2 * a_) * z3**bb * z5**cc * z7**dd
                ref = pi_ * ref
            n_cmp += 1
            if not to_exact_equal(mine_v, ref):
                n_bad += 1
        check("W7B", n_cmp > 0 and n_bad == 0 and not S7e.free, f"old ring with Euler sums: all {len(S7e.known)} masters of weight <= 7 determined (free {len(S7e.free)}); {n_cmp} of #316's identified closed forms ({n_zero} zero) compared exactly, {n_bad} differ")
        d377 = json.load(open(J377))
        nm = {"lt4D3": "lt^4*D3", "lt4thC": "lt^4*th*C", "lt3thK2": "lt^3*th*K2", "lt4P12": "lt^4*P12", "lt2CK2": "lt^2*C*K2"}
        bad377, got = 0, 0
        loc = {"pi_": SYMS[0], "z3": SYMS[1], "z5": SYMS[2], "z7": SYMS[3]}
        for k, sv in d377.items():
            ref = sp.sympify(sv, locals=loc)
            for m, val in S7e.known.items():
                if X.master_name(m) == nm[k]:
                    got += 1
                    if not to_exact_equal(to_sym_s(val, S7e), ref):
                        bad377 += 1
        check("W7C", got == len(d377) and bad377 == 0, f"#377's {len(d377)} derived weight-7 masters equal the closed forms of this system exactly ({bad377} differ)")
    # extended ring
    setup_all(MUTATE, ring="ext")
    if S0 is not None and S1 is not None:
        d377 = json.load(open(J377))
        nm = {"lt4D3": "lt^4*D3", "lt4thC": "lt^4*th*C", "lt3thK2": "lt^3*th*K2", "lt4P12": "lt^4*P12", "lt2CK2": "lt^2*C*K2"}
        loc = {"pi_": SYMS[0], "z3": SYMS[1], "z5": SYMS[2], "z7": SYMS[3]}
        fs = [sp.Symbol(f"F{i}") for i in range(len(S0.free))]
        sub = {fs[i]: to_sym_s(S1.known[m], S1) for i, (w, m) in enumerate(S0.free)}
        free7 = sorted(X.master_name(m) for w, m in S0.free if w == 7)
        bad, got = 0, 0
        for k, sv in d377.items():
            for m, val in S0.known.items():
                if X.master_name(m) == nm[k]:
                    got += 1
                    e = to_sym(val, fs)
                    if not to_exact_equal(e.subs(sub), sp.sympify(sv, locals=loc)):
                        bad += 1
        # the extended ring leaves two masters of weight 7 free where the old ring leaves four; the other three of #377's five follow from them
        ok = got == len(d377) and bad == 0 and len(free7) == 2 and all(f in nm.values() for f in free7)
        check("W7E", ok, f"the extended ring without Euler sums leaves {len(free7)} masters of weight 7 free ({', '.join(free7)}); all {got} of #377's weight-7 masters, with the Euler-sum values of the free masters substituted, equal #377's closed forms ({bad} differ)")
    if S1 is not None and S7e is not None:
        bad, n = 0, 0
        for m, val in S7e.known.items():
            if X.wt_of(m + (0,) * X.NC) > 7:
                continue
            n += 1
            if m not in S1.known or not to_exact_equal(to_sym_s(val, S7e), to_sym_s(S1.known[m], S1)):
                bad += 1
        check("W7D", bad == 0, f"the extended ring (Li_8, G8 and the six Nielsen functions added) leaves the {n} masters of weight <= 7 of the old ring unchanged ({bad} differ)")
    return S7, S7e


# ---------------------------------------------------------------- numeric
def load_masters(path):
    d = json.load(open(path))
    grid = d["_grid"]
    prec = grid[3]
    with mp.workdps(prec + 10):
        masters = {k: mp.mpf(v) for k, v in d.items() if not k.startswith("_")}
        return d, masters, prec


def part_num(S0, S1, mpath, mpath2, dgt):
    d, mv, prec = load_masters(mpath)
    mp.mp.dps = prec + 10
    cv = N.consts(prec + 10)
    # ND4: node samples against the direct evaluators
    t0 = time.time()
    worst, wname = mp.mpf(0), ""
    for nd in d["_nodes"]:
        th = mp.mpf(nd["th"])
        extra = max(0, int(-mp.log10(mp.pi / 2 - th))) + 5                      # nodes crowd toward pi/2: carry the distance in the working digits
        with mp.workdps(40 + extra):
            gv = N.direct_gens(th)
            for k, v in gv.items():
                ref = mp.mpf(nd[k])
                err = abs(ref - v) / max(abs(v), mp.mpf(1))
                if err > worst:
                    worst, wname = err, k
    mp.mp.dps = prec + 10
    check("ND4", worst < mp.mpf(10) ** -dgt_nodes(dgt), f"{len(d['_nodes'])} interior nodes, every generator at the node against the direct evaluator (clcos, clsin, mp.quad of the integral representation) at 40 digits: worst {mp.nstr(worst, 3)} ({wname}) ({time.time() - t0:.0f} s)")
    k2 = mp.mpf(d["_last"]["K2"])
    e = abs(k2 - mp.pi**3 / 24)
    check("ND6", e < mp.mpf(10) ** -(dgt // 2), f"K2 at the last node against pi^3/24: {mp.nstr(e, 3)}; <1> against pi/2: {mp.nstr(abs(mv['1'] - mp.pi / 2), 3)}; <lt^2> against pi^3/24: {mp.nstr(abs(mv['lt^2'] - mp.pi**3 / 24), 3)}")
    # BETA: the exact Beta family against the file (and the planted integrands against mp.quad)
    beta = X.beta_family(8)
    worst = mp.mpf(0)
    for m, p in beta.items():
        ex = N.poly_eval(p, {}, cv)
        worst = max(worst, abs(ex - mv[X.master_name(m)]) / max(abs(ex), mp.mpf(1)))
    with mp.workdps(60):
        wq = mp.mpf(0)
        for (a, b) in [(8, 0), (6, 2), (4, 4), (2, 6), (0, 8), (7, 0), (5, 2)]:
            q = mp.quad(lambda x: mp.log(2 * mp.sin(x)) ** a * (mp.pi / 2 - x) ** b, [0, mp.mpf(10) ** -6, mp.mpf(10) ** -3, mp.pi / 4, mp.pi / 2])      # x = pi/2 - theta
            nm_ = X.master_name(tuple(a if i == X.GI["lt"] else (b if i == X.GI["th"] else 0) for i in range(X.NG)))
            wq = max(wq, abs(q - mv[nm_]) / max(abs(q), 1))
    check("BETA", worst < mp.mpf(10) ** -(dgt - 10) and wq < mp.mpf(10) ** -min(dgt, 40), f"{len(beta)} Beta moments (exact series) against the file: {mp.nstr(worst, 3)}; seven weight-7 and 8 planted moments against mp.quad at 60 digits: {mp.nstr(wq, 3)}")
    # REL: every relation of the system
    for cid, S in (("REL", S1), ("REL0", S0)):
        if S is None:
            check(cid, False, "no system")
            continue
        worst, wtag, n = mp.mpf(0), "", 0
        mind = 999.0
        for w, eqs in sorted(S.eqs.items()):
            for tag, R, extra in eqs:
                tot, scale = mp.mpf(0), mp.mpf(1)
                for k, v in R.items():
                    cm = mp.mpf(v.numerator) / v.denominator
                    for i, e_ in enumerate(X.cpart(k)):
                        if e_:
                            cm *= cv[CS[i]] ** e_
                    t = cm * mv[X.master_name(X.gpart(k))]
                    tot += t
                    scale = max(scale, abs(t))
                ref = N.poly_eval(extra, {}, cv) if extra else mp.mpf(0)
                if S is S0 and any(fi >= 0 for fi in ()):
                    pass
                dd = digits(tot - ref, max(scale, abs(ref)))
                n += 1
                if dd < mind:
                    mind, wtag = dd, tag
        check(cid, mind >= dgt, f"{n} relations (Beta, MV, IBP{', ES' if S is S1 else ''}) against the quadrature: fewest digits of agreement {mind:.1f} at {wtag}")
    # SOL: every derived master against its quadrature
    if S1 is not None:
        mind, wn, n = 999.0, "", 0
        per_w = {}
        for m, val in S1.known.items():
            ex = mp.mpf(0)
            for (ce, fi), v in val.items():
                t = mp.mpf(v.numerator) / v.denominator
                for i, e_ in enumerate(ce):
                    if e_:
                        t *= cv[CS[i]] ** e_
                ex += t
            name = X.master_name(m)
            dd = digits(ex - mv[name], ex)
            n += 1
            w = X.wt_of(m + (0,) * X.NC)
            per_w[w] = min(per_w.get(w, 999.0), dd)
            PERMASTER[name] = {"w": w, "sol": float(dd)}
            if dd < mind:
                mind, wn = dd, name
        print("  digits of agreement of the derived masters with the quadrature, worst by weight:", {w: round(x, 1) for w, x in sorted(per_w.items())}, flush=True)
        check("SOL", mind >= dgt, f"{n} masters of weight <= 8 (closed forms, Euler-sum closure) against the quadrature: fewest digits {mind:.1f} at {wn}")
    # GRID
    gdig = None
    if mpath2:
        d2, mv2, prec2 = load_masters(mpath2)
        mind = 999.0
        for k, v in mv.items():
            if k in mv2:
                dg = digits(v - mv2[k], v)
                mind = min(mind, dg)
                PERMASTER.setdefault(k, {})["grid"] = float(dg)
        gdig = mind
        check("GRID", mind >= min(dgt, 60), f"the masters on two grids ({d['_grid']} and {d2['_grid']}) agree to {mind:.1f} digits")
    return mv, cv, prec, gdig


def dgt_nodes(dgt):
    return min(dgt, 30)


# ---------------------------------------------------------------- PSLQ
def pslq_find(v, basis, d, Hmax=10**12):
    """relation c0 v + sum c_i basis_i = 0 (integers) or None, at tolerance 10^-(d - 10)"""
    vec = [v] + list(basis)
    rel = mp.pslq(vec, tol=mp.mpf(10) ** (-(d - 10)), maxcoeff=Hmax, maxsteps=10**6)
    if rel is None or rel[0] == 0:
        return None
    return [int(r) for r in rel]


def counts(rel, d, n):
    """a relation counts when its coefficient budget (n + 1) log10(2 H + 1) + 1 plus the slack 30 is below d"""
    H = max(abs(r) for r in rel)
    return (n + 1) * math.log10(2 * H + 1) + 1 + 30 < d


def part_pslq(S0, S1, mv, cv, prec, gdig):
    # the digits PSLQ may use are the digits two grids agree to, less 20 (the derivation sets none of it)
    d = int(min(gdig if gdig is not None else 0, prec)) - 20
    mp.mp.dps = prec + 10
    pi = mp.pi
    z3, z5 = cv["z3"], cv["z5"]
    z53 = cv["z53"]
    names = ["pi^8", "pi^2 z3^2", "z3 z5", "z53"]
    basis = [pi**8, pi**2 * z3**2, z3 * z5, z53]
    mainb = basis[:3] if MUTATE == "pslq_noz53" else basis                    # the mutation drops zeta(5,3) from the basis of the identification
    # planted: a known combination through the same function (coefficients arbitrary, of the height PSLQ must reach)
    planted = pi * (mp.mpf(13791394) / 2835 * pi**8 - mp.mpf(226048) / 3 * pi**2 * z3**2 + 6190080 * z3 * z5 - 387331 * z53) / 10**4
    rel = pslq_find(planted / pi, basis, d)
    # the planted relation is read back as a rational vector and compared with the planted coefficients
    want = [mp.mpf(13791394) / 2835 / 10**4, -mp.mpf(226048) / 3 / 10**4, mp.mpf(6190080) / 10**4, -mp.mpf(387331) / 10**4]
    ok = rel is not None and counts(rel, d, 4) and all(abs(-mp.mpf(r) / rel[0] - w) < mp.mpf(10) ** -30 for r, w in zip(rel[1:], want))
    check("PC1", ok, f"planted: a weight-8 combination with coefficients of height 6e6 and a divisor 2835 x 10^4 is found in the basis {names} at {d} digits: {rel}")
    if S0 is None or S1 is None:
        check("PS", False, "no system")
        return
    free = [(w, m) for w, m in S0.free if w == 8]
    print(f"  PSLQ at {d} digits: {len(free)} free masters of weight 8", flush=True)
    pert = [basis[0], basis[1], basis[2], z53 + mp.sqrt(2) / 1000]
    nz = 0
    all_ok = True
    for w, m in free:
        name = X.master_name(m)
        v = mv[name] / pi
        if MUTATE == "pslq_value":
            v = v + mp.mpf(10) ** -(d // 2)
        rel = pslq_find(v, mainb, d)
        # the derived value
        ex = S1.known[m]
        der = {}
        for (ce, fi), c in ex.items():
            der[ce] = der.get(ce, 0) + c
        # derived coefficients of v = value/pi on pi^8, pi^2 z3^2, z3 z5, z53
        target = [der.get((9, 0, 0, 0, 0), 0), der.get((3, 2, 0, 0, 0), 0), der.get((1, 1, 1, 0, 0), 0), der.get((1, 0, 0, 0, 1), 0)]
        # the exponents above are those of the master (a pi times the weight-8 basis element): pi^9, pi^3 z3^2, pi z3 z5, pi z53
        extra_terms = [k for k in der if k not in {(9, 0, 0, 0, 0), (3, 2, 0, 0, 0), (1, 1, 1, 0, 0), (1, 0, 0, 0, 1)}]
        got = None if rel is None else [-mp.mpf(r) / rel[0] for r in rel[1:]]
        eq = got is not None and not extra_terms and all(abs(g - mp.mpf(t.numerator) / t.denominator) < mp.mpf(10) ** -40 for g, t in zip(got, target))
        found = rel is not None and counts(rel, d, 4)
        zz = target[3] != 0
        nz += 1 if zz else 0
        # perturbed basis: ln-free constant z53 changed by sqrt(2) 10^-3; must fail when z53 has a nonzero coefficient
        relp = pslq_find(v, pert, d)
        pert_ok = (relp is None or not counts(relp, d, 4)) if zz else True
        # basis without z53: must fail when z53 enters
        reln = pslq_find(v, basis[:3], d)
        noz_ok = (reln is None or not counts(reln, d, 3)) if zz else (reln is not None)
        okm = found and eq and pert_ok and noz_ok
        all_ok &= okm
        cstr = ", ".join(f"{t}" for t in target)
        check(f"PS:{name}", okm, f"found {found} equal to the derived coefficients {eq} (derived: [{cstr}] on pi^8, pi^2 z3^2, z3 z5, zeta(5,3)); perturbed basis fails {pert_ok}; basis without zeta(5,3) fails {noz_ok}; relation {rel}")
    check("PS", all_ok and len(free) > 0, f"{len(free)} free masters of weight 8 identified in pi x (pi^8, pi^2 z3^2, z3 z5, zeta(5,3)); zeta(5,3) enters {nz} of them")


# ---------------------------------------------------------------- output
def part_table(S1, S0):
    """the closed forms of all masters of weight <= 8, and where zeta(5,3) enters"""
    out = {}
    if S1 is None:
        check("ZW", False, "no system")
        return
    z53 = {}
    for m, val in sorted(S1.known.items(), key=lambda kv: (X.wt_of(kv[0] + (0,) * X.NC), X.master_name(kv[0]))):
        out[X.master_name(m)] = str(to_sym_s(val, S1))
        c = sum(v for (ce, fi), v in val.items() if ce[4] != 0)
        w = X.wt_of(m + (0,) * X.NC)
        if any(ce[4] != 0 for (ce, fi) in val):
            z53[X.master_name(m)] = (w, {ce: v for (ce, fi), v in val.items() if ce[4] != 0})
    by_w = {}
    for nm_, (w, _) in z53.items():
        by_w[w] = by_w.get(w, 0) + 1
    n8 = sum(1 for m in S1.known if X.wt_of(m + (0,) * X.NC) == 8)
    check("ZW", set(by_w) <= {8} and by_w.get(8, 0) > 0, f"zeta(5,3) enters {by_w.get(8, 0)} of the {n8} masters of weight 8 and none of weight <= 7 (by weight {dict(sorted(by_w.items()))})")
    print("  masters of weight 8 with a zeta(5,3) term (coefficient of pi zeta(5,3)):", flush=True)
    for nm_, (w, d) in z53.items():
        print(f"    {nm_}: {', '.join(str(v) for v in d.values())}", flush=True)
    return out


def main(argv):
    global MUTATE, NQ
    parts = [a for a in argv if not a.startswith("--")]
    kv = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    MUTATE = kv.get("mutate")
    NQ = int(kv.get("nq", NQ))
    dgt = int(kv.get("digits", DIGITS))
    if not parts:
        parts = ["exact", "w7", "num", "pslq", "table"]
    print(f"order9_reduce.py {' '.join(argv)}  mutate={MUTATE}", flush=True)
    setup_all(MUTATE, "ext")
    S0 = S1 = None
    mv = cv = prec = None
    if "exact" in parts:
        part_mzv()
        part_tables()
        S0, S1 = part_systems()
        part_pl8(S1)
    if "w7" in parts:
        if S1 is None and "exact" not in parts:
            S0, S1 = part_systems()
        part_w7(S0, S1)
    if ("num" in parts or "pslq" in parts):
        if S1 is None:
            S0 = X.solve(8)
            try:
                S1 = X.solve(8, es=E.es_relations)
            except RuntimeError:
                S1 = None
        mv, cv, prec, gdig = part_num(S0, S1, kv["masters"], kv.get("masters2"), dgt)
    if "pslq" in parts:
        part_pslq(S0, S1, mv, cv, prec, gdig)
    if "table" in parts:
        tab = part_table(S1, S0)
        if tab and kv.get("out"):
            json.dump(tab, open(kv["out"], "w"), indent=1)
            print(f"table of {len(tab)} derived masters written to {kv['out']}")
    if kv.get("stats"):
        json.dump(PERMASTER, open(kv["stats"], "w"), indent=1)
        print(f"per-master digits of {len(PERMASTER)} masters written to {kv['stats']}")
    fails = [c for c, ok, _ in RESULTS if not ok]
    print("SUMMARY", "FAIL: " + ",".join(fails) if fails else "all checks pass", flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
