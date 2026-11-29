"""The by-hand reduction of G9 toward Omega_7 (issue #379; order8_reduce.py of #316 at k = 9): driver, checks and controls.

Stage A: E1 .. E3 at k = 9, then the L rule (E2, E2W) and the Y rule (E3, E4, E5) level by level (omega7_g9_chain.py), each rule checked
symbolically (P' = alpha u, W' = beta, the constants and the orders at 0 and pi/2) and numerically on a hierarchy of method B that uses no closed form
of Y_k, L_k and no input value of Omega_k (omega7_g9_num.py).

    python3 omega7_g9.py sym rules stageA [--cgrid] [--mutate=NAME]

Parts:
    sym      TB: the table c_m/S (Laurent in u) against c_m of order8.py, m = 1 .. 8, and the generic c_m (CMG, E0_9), symbolically
    rules    XS: the primitives of the L and Y rules at levels 8 .. 4, symbolically, and BND: the orders at the two ends
    stageA   E1_8, R_*, S_*: E1 and every rule on the hierarchy of one grid, at Omega_7 = its root, 0 and 1/2
Exit status 1 when a check fails. Mutations: --mutate=NAME (MUTATIONS below).
"""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9_chain as ch8  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import order8 as o8  # noqa: E402
import order4 as o4  # noqa: E402

MUTATIONS = tuple(["e1_sign", "l8_alpha", "cS_drop", "c9_sign"] + [f"{k}{m}_{v}" for m in (8, 7, 6, 5, 4) for k in ("P", "W") for v in ("const", "drop")]
                  + ["cf_Y3", "cf_L3", "rd_B", "rd_step", "rd_Om6", "rd_kit", "tr_N2", "tr_K3", "rd_master", "tab_entry", "c0_N2", "c0_wrong", "ln2_leak", "rel_row",
                                                          "cmg_sign", "e0_hk", "ns_sign", "rd_w7", "ma_drop", "c0c_shift"])
MUTATE = None
CGRID_ON = False
MGRID2_ON = False                  # the second master grid (N 76): the quadrature against itself
PARTS = []
RESULTS = []
CGRID = (24, (1, 1), 12, 60)

report_bar = {"E": 30, "C": 12}


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def parse(argv):
    global MUTATE, CGRID_ON, MGRID2_ON, PARTS
    parts = []
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a == "--cgrid":
            CGRID_ON = True
        elif a == "--mgrid2":
            MGRID2_ON = True
        elif a.startswith("--chain-cache="):
            import omega7_g9_red as red
            red.CACHE = a.split("=", 1)[1]
        else:
            parts.append(a)
    PARTS = parts or ["sym", "rules", "stageA", "cf", "reduce", "rd4"]
    ch8.MUTATE = MUTATE


_CHAIN_MEMO = {}


def build_chain(levels=(8, 7, 6, 5, 4), upto=None, verbose=False):
    """the chain after E1 and the rules at the given levels; returns (chain, stages) with stages = [(name, snapshot of the weights)]; built once per process
    (the checks of one run share it; a mutation is fixed for the process)"""
    key = (tuple(levels), upto)
    if key not in _CHAIN_MEMO:
        _CHAIN_MEMO[key] = _build_chain(levels, upto, verbose)
    return _CHAIN_MEMO[key]


def _build_chain(levels=(8, 7, 6, 5, 4), upto=None, verbose=False):
    ch = ch8.Chain(9, lambda kind, tg, m: ch8.make_prim(kind, tg, m, verbose=verbose))
    stages = [("E1", dict(alpha=dict(ch.alpha), beta=dict(ch.beta)))]
    for m in levels:
        for kind in ("L", "Y"):
            (ch.Lrule if kind == "L" else ch.Yrule)(m)
            stages.append((f"{kind}{m}", dict(alpha=dict(ch.alpha), beta=dict(ch.beta))))
    return ch, stages


# ---------------------------------------------------------------------------------------------------------------
def check_sym():
    """TB: S * (c_m/S) = c_m with S = u^2/(1+u^2), 1/R = 1/(1+u^2), l = -2 (lt - q), m = 1 .. 9; CMG: the generic c_m against order8.py's table, m = 1 .. 8;
    E0_9: h_k (k = 0 .. 9) and dY_k/dl (k = 1 .. 9) from the epsilon-expansion of the master equation against the table with the generic c_9"""
    t0 = time.time()
    u = ch8.U
    S = u**2 / (1 + u**2)
    res = []
    for m in range(1, 10):
        cS = ch8.c_over_S(m).subs(ch8.UI, 1 / u)
        c = ch8.c_plain(m)
        r = sp.symbols("r")
        c = c.subs(r, 1 / (1 + u**2)) if c.has(r) else c
        res.append(sp.simplify(sp.expand(S * cS - c)))
    report("TB", all(x == 0 for x in res), f"c_m/S (Laurent in u, 1/S = 1 + ui^2, 1/(R S) = ui^2) times S = c_m (generic bracket coefficient), m = 1 .. 9: residuals "
           f"{[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    l, R = sp.symbols("l R")
    Om = sp.symbols("Omega0:9")
    res = [sp.simplify(sp.expand(ch8.cc_gen(m, Om, l, R, mutate=(MUTATE == "cmg_sign" and m == 5)) - nm._cc8(m, Om, l, R))) for m in range(1, 9)]
    report("CMG", all(x == 0 for x in res), f"the generic c_m = sum_j Om_j l^(m-1-j)/(m-1-j)! + (1 - (-1)^m/2) l^m/m! - (-1)^(m-1) l^(m-1)/(m-1)! (1 - 1/R) against order8.cc, "
           f"m = 1 .. 8 (planted, no input of #315): residuals {[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    R, eps, l = sp.symbols("R epsilon l", positive=True)
    Om = sp.symbols("Omega0:9")
    Ys, Ls = sp.symbols("Y0:10"), sp.symbols("L0:10")
    kk = 9
    r = sum((eps * l) ** j / sp.factorial(j) for j in range(kk + 1))
    rinv = sum((-eps * l) ** j / sp.factorial(j) for j in range(kk + 1))
    Y = sum(Ys[k] * eps**k for k in range(kk + 1))
    L = sum(Ls[k] * eps**k for k in range(kk + 1))
    O = sum(Om[k] * eps**k for k in range(kk))
    half = sp.Rational(1, 2)
    rhs = ((1 + eps * O) * r * Y + L / (2 * R) + (half + eps) * L * (R - 1) / R - (half + eps) * Y * (R - 1) / R * rinv - Y / (2 * R) * rinv)
    ser = sp.expand(rhs)
    yser = sp.expand(eps * L * r)
    res = []
    for k in range(kk + 1):
        res.append(sp.simplify(ser.coeff(eps, k) - Ls[k] / 2 - o8.hk(k, Om, l, R, Ys, Ls) - (Ls[k] if MUTATE == "e0_hk" and k == 9 else 0)))
        if k >= 1:
            res.append(sp.simplify(yser.coeff(eps, k) - o8.Fsum(k, Ls, l)))
    report("E0_9", all(x == 0 for x in res), f"h_k (k = 0 .. 9) and dY_k/dl (k = 1 .. 9) from the epsilon-expansion of the master equation against the table (c_9 generic): "
           f"residuals {[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")


def show_chain():
    """the weights of the rules: P and W at levels 8 .. 4 (full for levels 7 and 6, sizes and generators below), the weights left on Y_0 .. Y_3, L_0 .. L_3"""
    ch, _ = build_chain()
    print("  E1 at k = 9: alpha_8 = 4, alpha_{8-j} = 2 l^j/j! (j = 1 .. 8), beta_j = 2 c_{9-j}/S (j = 1 .. 8), beta_0 = 2 (c_9 - Omega_8)/S, l = -2 (lt - ln 2)")
    for kind, m, w, F in ch.log:
        gens = sorted(str(g) for g in ch8.GENS if F.has(g))
        nt = len(sp.Add.make_args(sp.expand(F)))
        tag = "P" if kind == "L" else "W"
        full = f" = {sp.expand(F)}" if m >= 7 and nt <= 20 else ""
        print(f"  {tag}_{m}: {nt} terms in {', '.join(gens)}{full}")
    for m in range(4):
        a, b = sp.expand(ch.alpha[m]), sp.expand(ch.beta[m])
        print(f"  weights on L_{m}: {len(sp.Add.make_args(a))} terms; on Y_{m}: {len(sp.Add.make_args(b))} terms")
    print("  hypotheses of the rules: G_4 = ... = G_8 = 0 (L rule at levels 8 .. 4); Omega_0 and Omega_1 at their roots for the constants of W (W(pi/2) = 0)")


def check_rules():
    """XS and BND on the chain of rules at levels 8 .. 4"""
    t0 = time.time()
    ch, stages = build_chain()
    kit = ch8.kit()
    ok_xs, ok_bnd, lines = True, True, []
    for kind, m, w, F in ch.log:
        if kind == "L":
            res = sp.expand(ch8.ddth(F) - sp.expand(ch8.norm_u(w * ch8.U)))
        else:
            res = sp.expand(ch8.ddth(F) - sp.expand(w))
        ok_xs &= (res == 0)
        # orders at the ends: L: P(0) = 0 and P = O(theta^2) (alpha regular at 0), no pole at pi/2; Y: W = O(1/theta) at 0 (Y_m = O(theta^2)), W = O(x l^s) at pi/2
        c0, d0 = ch8.endpoint_const(F, "zero")
        c1, d1 = ch8.endpoint_const(F, "pi2")
        s0 = ch8.endpoint_series(F, "zero")
        s1 = ch8.endpoint_series(F, "pi2")
        lo0 = min((n for (n, k_), v in s0.items() if v != 0), default=99)
        lo1 = min((n for (n, k_), v in s1.items() if v != 0), default=99)
        if kind == "L":
            good = (c0 == 0) and lo0 >= 2 and lo1 >= 0
            lines.append(f"P{m}: P(0) = {c0}, lowest power of theta {lo0}, lowest power of x at pi/2 {lo1}")
        else:
            good = (lo0 >= -1) and (lo1 >= 1)
            lines.append(f"W{m}: W(pi/2) = 0, lowest power of theta {lo0}, lowest power of x {lo1}")
        ok_bnd &= good
    report("XS", ok_xs, "the primitives P' = alpha u (L rule) and W' = beta (Y rule) at levels 8 .. 4: sympy residual 0 for each of the " + str(len(ch.log)) + " rules")
    report("BND", ok_bnd, "the boundary terms vanish: " + "; ".join(lines) + f" ({time.time() - t0:.0f} s)")


def check_stageA():
    t0 = time.time()
    grid = CGRID if CGRID_ON else nm.EGRID
    bar = report_bar["C"] if CGRID_ON else report_bar["E"]
    N, w, V, dps = grid
    mp.mp.dps = 60
    ch, stages = build_chain()
    names = [n for n, _ in stages]
    import omega7_g9_ibp as ibp
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, slopes, secs, resid = nm.omega_chain(B, 9)
        cl = nm.closed_omegas()
        f6 = sp.lambdify([ibp.Q_, ibp.PI_, ibp.Z3_, ibp.Z5_, ibp.Z7_], ibp.OM6_282, "mpmath")(mp.ln2, mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7))
        cl = list(cl) + [f6]
        print(f"  grid N = {N}, w = {w[0]}/{w[1]}, V = {V}, dps {dps}, {B.P} panels; its Omega0 .. Omega6 meet the closed forms (Omega6 of #282) to "
              + ", ".join(f"{float(nm.digits(c, o)):.1f}" for c, o in zip(cl, Om)) + f" digits; Omega7 = {nm.nd(Om[7], 30)} ({time.time() - t0:.0f} s)", flush=True)
        res = {}
        for label, o7 in (("root", Om[7]), ("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            Om9 = list(Om[:7]) + [o7, mp.mpf(0)]
            fl = nm.Fields8(B, Om9, 9)
            cache = {}
            vals, scales = [], []
            for name, snap in stages:
                tmp = type("T", (), {})()
                tmp.alpha, tmp.beta = snap["alpha"], snap["beta"]
                tot, parts = nm.functional(tmp, fl, cache)
                vals.append(tot)
                scales.append(max(abs(v) for v in parts.values()))
            res[label] = (fl.G[9], vals, scales)
            print(f"  Omega7 = {label}: G9 = {nm.nd(fl.G[9], 25)} ({time.time() - t0:.0f} s)", flush=True)
    # E1_9: the initial functional against G_9; R_x: each rule against the stage before; S_x: each stage against G_9
    def dg(a, b, sc):
        d = abs(a - b)
        return mp.mpf(99) if d == 0 else -mp.log10(d / sc)
    e1 = {lab: dg(v[1][0], v[0], v[2][0]) for lab, v in res.items()}
    report("E1_9", all(d >= bar for d in e1.values()), "G_9 of the hierarchy against E1's functional 4 int L_8 + 2 int (F_8 - L_8) + 2 int (S_9 - Omega_8)/S (c_m/S in its Laurent form): "
           + ", ".join(f"{float(d):.1f} digits at Omega7 = {lab}" for lab, d in e1.items()) + f" (bar {bar}, relative to the largest term)")
    for i in range(1, len(names)):
        loc = {lab: dg(v[1][i], v[1][i - 1], max(v[2][i], v[2][i - 1])) for lab, v in res.items()}
        cum = {lab: dg(v[1][i], v[0], v[2][i]) for lab, v in res.items()}
        kind, m = names[i][0], int(names[i][1:])
        what = ("L rule (E2" + ("" if m == 8 else "W") + ") at level " + str(m)) if kind == "L" else ("Y rule (E3" if m == 8 else "Y rule (E4/E5") + ") at level " + str(m)
        report(f"R_{names[i]}", all(d >= bar for d in loc.values()), f"{what}, the functional after against before: "
               + ", ".join(f"{float(d):.1f}" for d in loc.values()) + f" digits at Omega7 = root, 0, 1/2 (bar {bar})")
        report(f"S_{names[i]}", all(d >= bar for d in cum.values()), "the functional after this rule against G_9: " + ", ".join(f"{float(d):.1f}" for d in cum.values()) + " digits")
    print(f"  ({time.time() - t0:.0f} s)")


# ---------------------------------------------------------------------------------------------------------------
def main(argv):
    parse(argv)
    t0 = time.time()
    mp.mp.dps = 60
    if "sym" in PARTS:
        check_sym()
    if "show" in PARTS:
        show_chain()
    if "rules" in PARTS:
        check_rules()
    if "stageA" in PARTS:
        check_stageA()
    if {"cf", "reduce", "rd4", "mq"} & set(PARTS):
        import omega7_g9_red as red
        red.D = sys.modules[__name__]
        if "cf" in PARTS:
            red.check_cf()
        if "rd4" in PARTS:
            red.check_rd4()
        if "reduce" in PARTS or "mq" in PARTS:
            bc = red.BC()
            if bc.error:
                report("RD1", False, bc.error)
            else:
                print(f"  chain {bc.t_chain:.0f} s; Laurent integrand {len(bc.I)} monomials; {bc.nsteps} integrations by parts; I_final {len(bc.If)} monomials ({bc.t_build:.0f} s)", flush=True)
                red.check_reduce(bc)
                red.check_sb(bc)
                red.check_rd6(bc)
                import omega7_g9_mast as mast
                mast.D = sys.modules[__name__]
                mast.MUTATE = MUTATE
                if not all(ge[red.ibp.IDX["u"]] == 0 and ge[red.ibp.IDX["ui"]] == 0 for ge in bc.If.d):
                    print("  stage C not run: I_final still has u or 1/u (RD2 fails), its monomials are outside the ring of the table", flush=True)
                else:
                    sc = mast.stage_c(bc)
                    if "nonum" not in PARTS:
                        mast.stage_c_numeric(bc, sc)
                    if "mq" in PARTS:
                        mast.check_mq(bc, sc)
    bad = [c for c, ok in RESULTS if not ok]
    print(f"{len(RESULTS)} checks, {len(bad)} failed{': ' + ', '.join(bad) if bad else ''} ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
