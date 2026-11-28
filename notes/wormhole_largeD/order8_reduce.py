"""The by-hand reduction of G8 to masters (issue #316): driver, checks and controls.

Stage A: E1 .. E3 at k = 8, then the L rule (E2, E2W) and the Y rule (E3, E4, E5) level by level (order8_reduce_chain.py), each rule checked
symbolically (P' = alpha u, W' = beta, the constants and the orders at 0 and pi/2) and numerically on a hierarchy of method B that uses no closed form
of Y_k, L_k and no input value of Omega_k (order8_reduce_num.py).

    python3 order8_reduce.py sym rules stageA [--cgrid] [--mutate=NAME]

Parts:
    sym      TB: the table c_m/S (Laurent in u) against c_m of order8.py, m = 1 .. 8, symbolically
    rules    XS: the primitives of the L and Y rules at levels 7 .. 4, symbolically, and BND: the orders at the two ends
    stageA   E1_8, R_*, S_*: E1 and every rule on the hierarchy of one grid, at Omega_6 = its root, 0 and 1/2
Exit status 1 when a check fails. Mutations: --mutate=NAME (MUTATIONS below).
"""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_reduce_chain as ch8  # noqa: E402
import order8_reduce_num as nm  # noqa: E402
import order4 as o4  # noqa: E402

MUTATIONS = tuple(["e1_sign", "l7_alpha", "cS_drop"] + [f"{k}{m}_{v}" for m in (7, 6, 5, 4) for k in ("P", "W") for v in ("const", "drop")])
MUTATE = None
CGRID_ON = False
PARTS = []
RESULTS = []
CGRID = (24, (1, 1), 12, 60)

report_bar = {"E": 30, "C": 12}


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def parse(argv):
    global MUTATE, CGRID_ON, PARTS
    parts = []
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a == "--cgrid":
            CGRID_ON = True
        else:
            parts.append(a)
    PARTS = parts or ["sym", "show", "rules", "stageA", "cf", "rd4", "reduce", "masters", "rel", "x1"]
    ch8.MUTATE = MUTATE


def build_chain(levels=(7, 6, 5, 4), upto=None, verbose=False):
    """the chain after E1 and the rules at the given levels; returns (chain, stages) with stages = [(name, snapshot of the weights)]"""
    ch = ch8.Chain(8, lambda kind, tg, m: ch8.make_prim(kind, tg, m, verbose=verbose))
    stages = [("E1", dict(alpha=dict(ch.alpha), beta=dict(ch.beta)))]
    for m in levels:
        for kind in ("L", "Y"):
            (ch.Lrule if kind == "L" else ch.Yrule)(m)
            stages.append((f"{kind}{m}", dict(alpha=dict(ch.alpha), beta=dict(ch.beta))))
    return ch, stages


# ---------------------------------------------------------------------------------------------------------------
def check_sym():
    """TB: S * (c_m/S) = c_m with S = u^2/(1+u^2), 1/R = 1/(1+u^2), l = -2 (lt - q), m = 1 .. 8"""
    t0 = time.time()
    u = ch8.U
    S = u**2 / (1 + u**2)
    res = []
    for m in range(1, 9):
        cS = ch8.c_over_S(m).subs(ch8.UI, 1 / u)
        c = ch8.c_plain(m)
        r = sp.symbols("r")
        c = c.subs(r, 1 / (1 + u**2)) if c.has(r) else c
        res.append(sp.simplify(sp.expand(S * cS - c)))
    report("TB", all(x == 0 for x in res), f"c_m/S (Laurent in u, 1/S = 1 + ui^2, 1/(R S) = ui^2) times S = c_m of order8.py's table, m = 1 .. 8: residuals "
           f"{[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")


def show_chain():
    """the weights of the rules: P and W at levels 7 .. 4 (full for levels 7 and 6, sizes and generators below), the weights left on Y_0 .. Y_3, L_0 .. L_3"""
    ch, _ = build_chain()
    print("  E1 at k = 8: alpha_7 = 4, alpha_{7-j} = 2 l^j/j! (j = 1 .. 7), beta_j = 2 c_{8-j}/S (j = 1 .. 7), beta_0 = 2 (c_8 - Omega_7)/S, l = -2 (lt - ln 2)")
    for kind, m, w, F in ch.log:
        gens = sorted(str(g) for g in ch8.GENS if F.has(g))
        nt = len(sp.Add.make_args(sp.expand(F)))
        tag = "P" if kind == "L" else "W"
        full = f" = {sp.expand(F)}" if m >= 6 and nt <= 20 else ""
        print(f"  {tag}_{m}: {nt} terms in {', '.join(gens)}{full}")
    for m in range(4):
        a, b = sp.expand(ch.alpha[m]), sp.expand(ch.beta[m])
        print(f"  weights on L_{m}: {len(sp.Add.make_args(a))} terms; on Y_{m}: {len(sp.Add.make_args(b))} terms")
    print("  hypotheses of the rules: G_4 = ... = G_7 = 0 (L rule at levels 7 .. 4); Omega_0 and Omega_1 at their roots for the constants of W (W(pi/2) = 0)")


def check_rules():
    """XS and BND on the chain of rules at levels 7 .. 4"""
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
    report("XS", ok_xs, "the primitives P' = alpha u (L rule) and W' = beta (Y rule) at levels 7 .. 4: sympy residual 0 for each of the 8 (" + str(len(ch.log)) + " rules)")
    report("BND", ok_bnd, "the boundary terms vanish: " + "; ".join(lines) + f" ({time.time() - t0:.0f} s)")


def check_stageA():
    t0 = time.time()
    grid = CGRID if CGRID_ON else nm.EGRID
    bar = report_bar["C"] if CGRID_ON else report_bar["E"]
    N, w, V, dps = grid
    mp.mp.dps = 60
    ch, stages = build_chain()
    names = [n for n, _ in stages]
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, slopes, secs, resid = nm.omega_chain(B, 8)
        cl = nm.closed_omegas()
        print(f"  grid N = {N}, w = {w[0]}/{w[1]}, V = {V}, dps {dps}, {B.P} panels; its Omega0 .. Omega5 meet the closed forms to "
              + ", ".join(f"{float(nm.digits(c, o)):.1f}" for c, o in zip(cl, Om)) + f" digits; Omega6 = {nm.nd(Om[6], 30)} ({time.time() - t0:.0f} s)", flush=True)
        K2f = lambda a: o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a  # noqa: E731
        Jn2 = mp.quad(K2f, [0, mp.pi / 2])
        res = {}
        for label, o6 in (("root", Om[6]), ("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            Om8 = list(Om[:6]) + [o6, mp.mpf(0)]
            fl = nm.Fields8(B, Om8, 8, jn=(Jn2, mp.mpf(0)))
            cache = {}
            vals, scales = [], []
            for name, snap in stages:
                tmp = type("T", (), {})()
                tmp.alpha, tmp.beta = snap["alpha"], snap["beta"]
                tot, parts = nm.functional(tmp, fl, cache)
                vals.append(tot)
                scales.append(max(abs(v) for v in parts.values()))
            res[label] = (fl.G[8], vals, scales)
            print(f"  Omega6 = {label}: G8 = {nm.nd(fl.G[8], 25)} ({time.time() - t0:.0f} s)", flush=True)
    # E1_8: the initial functional against G_8; R_x: each rule against the stage before; S_x: each stage against G_8
    def dg(a, b, sc):
        d = abs(a - b)
        return mp.mpf(99) if d == 0 else -mp.log10(d / sc)
    e1 = {lab: dg(v[1][0], v[0], v[2][0]) for lab, v in res.items()}
    report("E1_8", all(d >= bar for d in e1.values()), "G_8 of the hierarchy against E1's functional 4 int L_7 + 2 int (F_7 - L_7) + 2 int (S_8 - Omega_7)/S (c_m/S in its Laurent form): "
           + ", ".join(f"{float(d):.1f} digits at Omega6 = {lab}" for lab, d in e1.items()) + f" (bar {bar}, relative to the largest term)")
    for i in range(1, len(names)):
        loc = {lab: dg(v[1][i], v[1][i - 1], max(v[2][i], v[2][i - 1])) for lab, v in res.items()}
        cum = {lab: dg(v[1][i], v[0], v[2][i]) for lab, v in res.items()}
        kind, m = names[i][0], int(names[i][1:])
        what = ("L rule (E2" + ("" if m == 7 else "W") + ") at level " + str(m)) if kind == "L" else ("Y rule (E3" if m == 7 else "Y rule (E4/E5") + ") at level " + str(m)
        report(f"R_{names[i]}", all(d >= bar for d in loc.values()), f"{what}, the functional after against before: "
               + ", ".join(f"{float(d):.1f}" for d in loc.values()) + f" digits at Omega6 = root, 0, 1/2 (bar {bar})")
        report(f"S_{names[i]}", all(d >= bar for d in cum.values()), "the functional after this rule against G_8: " + ", ".join(f"{float(d):.1f}" for d in cum.values()) + " digits")
    print(f"  ({time.time() - t0:.0f} s)")


# ---------------------------------------------------------------------------------------------------------------
# stage B and C
# ---------------------------------------------------------------------------------------------------------------
import json  # noqa: E402
import random  # noqa: E402

import order8_reduce_fp as fpm  # noqa: E402
import order8_reduce_ibp as ibp  # noqa: E402
import order8_reduce_masters as mm  # noqa: E402
import order8_reduce_rel as rel  # noqa: E402
import order8_reduce_mvr as mvr  # noqa: E402

MUTATIONS_BC = ("cf_Y3", "cf_L3", "rd_B", "rd_step", "rd_master", "rd_J7", "rd_Om5", "rd_kit", "ln2_leak", "rel_rhs", "c0_N2", "mv_beta", "mv_mean", "mv_ibp")
MUTATIONS = tuple(MUTATIONS) + MUTATIONS_BC
MASTERS_FILE = "../../../negative-mass-raw/I316-mac/masters_119.json"
Q_, PI_, Z3_, Z5_, Z7_ = sp.symbols("q pi_ z3 z5 z7")
W6_ = sp.Symbol("w6")

# #282's closed forms (omega6.md, "The closed form of Omega6", lines 45 and 49-52): the target of X1, read only there
F7_282 = (sp.Rational(7656704, 2835) * PI_**6 + sp.Rational(328672, 45) * PI_**4 * Z3_ - sp.Rational(74752, 5) * PI_**4 + 30720 * PI_**2 * Z3_ - 2176 * PI_**2 * Z5_
          + 36864 * Z3_**2 + 565248 * Z3_ - 307200 * Z5_ + 974336 * Z7_)
OM6_282 = (sp.Rational(155248, 315) * PI_**6 * Q_ + sp.Rational(7656704, 2835) * PI_**6 - sp.Rational(704, 135) * PI_**4 * Q_**3 - sp.Rational(19456, 45) * PI_**4 * Q_**2
           - sp.Rational(157696, 45) * PI_**4 * Q_ + sp.Rational(328672, 45) * PI_**4 * Z3_ - sp.Rational(74752, 5) * PI_**4 - sp.Rational(256, 45) * PI_**2 * Q_**5
           - 1280 * PI_**2 * Z3_ * Q_**2 + sp.Rational(1024, 3) * PI_**2 * Z3_ * Q_ + 30720 * PI_**2 * Z3_ - 2176 * PI_**2 * Z5_ - sp.Rational(1024, 315) * Q_**7
           + sp.Rational(2560, 3) * Z3_ * Q_**4 + 4096 * Z3_ * Q_**3 + 24576 * Z3_ * Q_**2 - 83456 * Z5_ * Q_**2 - 12800 * Z3_**2 * Q_ + 147456 * Z3_ * Q_ - 296960 * Z5_ * Q_
           + 36864 * Z3_**2 + 565248 * Z3_ - 307200 * Z5_ + 974336 * Z7_)


JN2_ = sp.Symbol("Jn2")
JN3_ = sp.Symbol("Jn3")
_JN2_VAL = {}


def num_consts(expr, dps):
    if not _JN2_VAL:
        K2f = lambda a: o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a  # noqa: E731
        with mp.workdps(max(dps, 60) + 10):
            _JN2_VAL["v"] = sp.Float(str(mp.quad(K2f, [0, mp.pi / 2])), max(dps, 60) + 10)
    return sp.N(expr.subs({Q_: sp.log(2), PI_: sp.pi, Z3_: sp.zeta(3), Z5_: sp.zeta(5), Z7_: sp.zeta(7), JN2_: _JN2_VAL["v"], JN3_: 0}), dps)


def beta_moments():
    """J~_n = int_0^{pi/2} ln^n(2 cos th) dth = n! [a^n] (pi/2) Gamma(a+1)/Gamma(a/2+1)^2, n <= 7, in pi, zeta(3), zeta(5), zeta(7) (sympy exact)"""
    a = sp.Symbol("a")
    zs = {2: PI_**2 / 6, 3: Z3_, 4: PI_**4 / 90, 5: Z5_, 6: PI_**6 / 945, 7: Z7_}
    ex = sum((-1) ** k * zs[k] * (1 - sp.Rational(1, 2 ** (k - 1))) * a**k / k for k in range(2, 8))
    ser = sp.series(sp.exp(ex), a, 0, 8).removeO()
    J = [sp.expand(sp.factorial(n) * sp.expand(ser).coeff(a, n) * PI_ / 2) for n in range(8)]
    if MUTATE == "rd_J7":
        J[7] = J[7] + 4 * PI_ * Z7_
    return J


def master_value_expr(key, ident):
    e = mm.master_expr(ident[key])
    return e


class BC:
    """the state of stage B and C: chain, integrand, reduction, masters"""

    def __init__(self):
        t0 = time.time()
        ibp.MUTATE = MUTATE
        fpm_mut = MUTATE == "rd_kit"
        self.chain = ch8.Chain(8, lambda kind, tg, m: ch8.make_prim(kind, tg, m, verbose=False))
        for m in (7, 6, 5, 4):
            self.chain.Lrule(m)
            self.chain.Yrule(m)
        self.error = None
        try:
            self.I = ibp.assemble(self.chain, verbose=False)
        except ValueError as e:
            self.error = f"the integrand is not a Laurent polynomial in u: {e}"
            self.I = ibp.X()
            self.R = ibp.Red(self.I)
            self.nsteps = 0
            self.If, self.Bs, self.Bsum = ibp.X(), [], fpm.PR.zero
            self.t_build = time.time() - t0
            return
        self.R = ibp.Red(self.I)
        self.nsteps = self.R.remove_u()
        if MUTATE == "rd_step":
            name, F = self.R.steps[7]
            self.R.steps[7] = (name, F.scale(2))
        self.If = self.R.I
        if MUTATE == "c0_N2":
            iN2 = ibp.IDX["N2"]
            for ge in list(self.If.d):
                if ge[iN2] and sum(1 for e in ge if e) == 2:
                    self.If.d[ge] = self.If.d[ge] + fpm.rq(1, 3)
                    break
        kit = fpm.Kit(12)
        if fpm_mut:
            kit = self._kit_mutated()
        self.kit = kit
        self.Bs = [(name, self.R.bnd(F, kit)) for name, F in self.R.steps]
        if MUTATE == "rd_B":
            self.Bs[3] = (self.Bs[3][0], -self.Bs[3][1])
        self.Bsum = fpm.PR.zero
        for _, b in self.Bs:
            self.Bsum = self.Bsum + b
        self.t_build = time.time() - t0

    def _kit_mutated(self):
        """the series of C at pi/2 with the sign of q flipped (the control rd_kit)"""
        k = fpm.Kit(12)
        lt = k.pi2["lt"]
        bad = fpm.Ser({(0, 1): fpm.PR.one}).add(fpm.Ser({(0, 0): -fpm.PQ_})).add(fpm.Ser({kk: v for kk, v in lt.d.items() if kk not in ((0, 1), (0, 0))}))
        k.pi2["C"] = bad.integ0().scale(-2)
        k.cache_pi2 = {}
        return k


def check_cf(bc=None):
    """CF: the closed forms of Y_0 .. Y_3, L_0 .. L_3 (generator form) against the hierarchy's nodes"""
    t0 = time.time()
    grid = CGRID if CGRID_ON else nm.EGRID
    bar = report_bar["C"] if CGRID_ON else report_bar["E"]
    N, w, V, dps = grid
    ibp.MUTATE = MUTATE
    Ys, Ls = ibp.closed_forms_sympy()
    args = (ibp._L, ibp._U, ibp._TH, ibp._C, ibp._D3, ibp._K2, ibp._Q, ibp._W[0], ibp._W[1], ibp._W[2], ibp.S_)
    fn = [sp.lambdify(args, e, "mpmath") for e in Ys + Ls]
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, _, _, _ = nm.omega_chain(B, 8)
        fl = nm.Fields8(B, list(Om[:7]) + [mp.mpf(0)], 8, jn=(mp.mpf(0), mp.mpf(0)))
        S = fl.flat(fl.S)
        lv = fl.flat(fl.l)
        lcut = max(lv) - mp.mpf(8) * bar                      # the hierarchy's tail beyond V is neglected: its error at l is about exp(-(l_max - l)/2)
        idx = [i for i in range(fl.M) if lv[i] <= lcut]
        worst = []
        for j in range(8):
            f = fn[j]
            hier = fl.Yf(j) if j < 4 else fl.Lf(j - 4)
            sc = max(abs(hier[i]) for i in idx)
            d = max(abs(f(fl.gen["lt"][i], fl.gen["u"][i], fl.gen["th"][i], fl.gen["C"][i], fl.gen["D3"][i], fl.gen["K2"][i], mp.ln2, Om[0], Om[1], Om[2], S[i]) - hier[i])
                    for i in idx)
            worst.append(-mp.log10(d / sc) if d != 0 else mp.mpf(dps))
    report("CF", all(x >= bar for x in worst), f"the closed forms Y_0 .. Y_3 and L_0 .. L_3 (lt, u, th, C, D3, K2, S) against the hierarchy at the {len(idx)} of {fl.M} nodes with l <= l_max - 8 bar (the neglected tail beyond V): worst "
           + ", ".join(f"{float(x):.1f}" for x in worst) + f" digits (bar {bar}; {time.time() - t0:.0f} s)")


def eval_X_point(x, gv, pv):
    """an X at one theta: gv = {generator name: value}, pv = {parameter name: value}"""
    tot = mp.mpf(0)
    for ge, c in x.d.items():
        cf = mp.mpf(0)
        for mon, r in c.terms():
            t = mp.mpf(int(r.numerator)) / int(r.denominator)
            for nm_, e in zip(fpm.PNAMES, mon):
                if e:
                    t *= pv[nm_] ** e
            cf += t
        for nm_, e in zip(fpm.GN, ge):
            if e:
                cf *= gv[nm_] ** e
        tot += cf
    return tot


def gens_at(th, dps=60):
    """the generators at one theta (K3, N2 by nested quadrature at the working precision)"""
    q = mp.ln2
    with mp.extradps(10):
        lt = mp.log(2 * mp.cos(th))
        C = mp.clsin(2, mp.pi - 2 * th)
        D3 = mp.clcos(3, mp.pi - 2 * th) + 3 * mp.zeta(3) / 4
        K2f = lambda a: o4.Lc2_poly(a) + q * mp.clsin(2, mp.pi - 2 * a) - q**2 * a  # noqa: E731
        K3 = mp.quad(lambda p: mp.log(2 * mp.cos(p)) ** 3, [0, th])
        N2 = mp.quad(K2f, [0, th])
        return dict(lt=lt, u=mp.tan(th), ui=1 / mp.tan(th), th=th, C=C, D3=D3, K2=K2f(th), K3=K3, N2=N2, D4=mp.mpf(0), N3=mp.mpf(0))


def check_reduce(bc):
    t0 = time.time()
    cgrid = CGRID_ON
    bar = report_bar["C"] if cgrid else report_bar["E"]
    # RD2: the integrations by parts are exact identities of the ring
    r = bc.If
    for _, F in bc.R.steps:
        r = r + ibp.deriv(F)
    diff = r - bc.I
    no_u = all(ge[ibp.IDX["u"]] == 0 and ge[ibp.IDX["ui"]] == 0 for ge in bc.If.d)
    report("RD2", len(diff) == 0 and no_u, f"{bc.nsteps} integrations by parts I <- I - dF (u^e, e >= 2; u; 1/u^n, n >= 2): I_final + sum dF - I has {len(diff)} terms; no u or 1/u in I_final: {no_u}; "
           f"I_final has {len(bc.If)} monomials ({bc.t_build:.0f} s)")
    # RD1: the Laurent integrand against the unreduced sum with the closed forms, at four theta
    Ys, Ls = ibp.closed_forms_sympy()
    om = [mp.mpf(0)] * 8
    cl = nm.closed_omegas()
    for i in range(6):
        om[i] = cl[i]
    om[6] = mp.mpf(3) / 10
    gsym = (ibp._L, ibp._U, ibp._TH, ibp._C, ibp._D3, ibp._K2, ibp._Q, ibp._W[0], ibp._W[1], ibp._W[2], ibp.S_)
    cfun = [sp.lambdify(gsym, e, "mpmath") for e in Ys + Ls]
    mp.mp.dps = 50
    worst = mp.mpf(99)
    pv = {"q": mp.ln2, "pi_": mp.pi, "z3": mp.zeta(3), "z5": mp.zeta(5), "z7": mp.zeta(7), "Jn2": mp.mpf(0), "Jn3": mp.mpf(0)}
    pvs = dict(pv)
    for i in range(8):
        pvs[f"w{i}"] = om[i]
    Iw = bc.I                                                                # with the Omega's at closed forms and w6 symbolic: evaluated with w6 = 3/10
    pv_red = dict(pvs)
    # the integrand in bc.I has w0 .. w5 already at their closed forms (parameters q, pi_, z3, z5) and w6
    wargs = [ch8.LT, ch8.U, ch8.UI, ch8.TH, ch8.C, ch8.D3, ch8.K2, ch8.K3, ch8.N2, ch8.Q, ch8.PI, ch8.Z3, ch8.Z5, ch8.Z7, ch8.JN2, ch8.JN3] + list(ch8.OM)
    wts = {m: (sp.lambdify(wargs, bc.chain.alpha[m], "mpmath"), sp.lambdify(wargs, bc.chain.beta[m], "mpmath")) for m in range(4)}
    for thv in ("0.2", "0.7", "1.1", "1.4"):
        th = mp.mpf(thv)
        gv = gens_at(th)
        S = mp.sin(th) ** 2
        cfv = [f(gv["lt"], gv["u"], th, gv["C"], gv["D3"], gv["K2"], mp.ln2, om[0], om[1], om[2], S) for f in cfun]
        un = mp.mpf(0)
        for m in range(4):
            a, b = wts[m]
            ar = (gv["lt"], gv["u"], gv["ui"], th, gv["C"], gv["D3"], gv["K2"], gv["K3"], gv["N2"], mp.ln2, mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7), mp.mpf(0), mp.mpf(0)) + tuple(om)
            un += a(*ar) * cfv[4 + m] + b(*ar) * cfv[m]
        lv = eval_X_point(Iw, gv, pv_red)
        worst = min(worst, nm.digits(un, lv))
    report("RD1", worst >= 30, f"the Laurent integrand (S = u^2/(1+u^2), exact division by 1 + u^2, Omega_0 .. Omega_5 at their closed forms, Omega_6 = 3/10) against the sum of alpha_m L_m + beta_m Y_m "
           f"with the closed forms at theta = 0.2, 0.7, 1.1, 1.4: worst {float(worst):.1f} digits (bar 30)")
    mp.mp.dps = 60
    return bc


def check_masters(bc):
    """RD3, C0, BETA, REL, RD5, RD5b, PQ, RD6, RD7, LN2, X1"""
    t0 = time.time()
    cgrid = CGRID_ON
    bar = report_bar["C"] if cgrid else report_bar["E"]
    raw = json.load(open(MASTERS_FILE))
    dpsm = int(raw["_grid"][4]) - 5
    mp.mp.dps = dpsm + 10
    # PQ: the planted relation and the perturbed basis, for every weight of the bases used
    rnd = random.Random(316)
    pq_ok, pq_lines = True, []
    for w in range(0, 8):
        bs = mm.basis(w)
        if not bs:
            continue
        vals = [mm.bvalue(b, 100) for b in bs]
        co = [rnd.choice([-1, 1]) * rnd.randint(1, 40) for _ in bs]
        x = sum(c * v for c, v in zip(co, vals)) / rnd.randint(2, 9)
        den = None
        rel_ = mp.pslq([x] + vals, tol=mp.mpf(10) ** -90, maxcoeff=10**8, maxsteps=10**6)
        okp = rel_ is not None and rel_[0] != 0 and all(sum(r * v for r, v in zip(rel_, [x] + vals)) == sum(r * v for r, v in zip(rel_, [x] + vals)) for _ in [0])
        # the recovered relation must reproduce x
        okp = okp and abs(sum(r * v for r, v in zip(rel_[1:], vals)) + rel_[0] * x) < mp.mpf(10) ** -80
        xb = x + mp.sqrt(2) / 1000
        relb = mp.pslq([xb] + vals, tol=mp.mpf(10) ** -90, maxcoeff=10**15, maxsteps=10**6)
        okb = relb is None or relb[0] == 0
        pq_ok &= okp and okb
        pq_lines.append(f"w{w} ({len(bs)}): planted {'recovered' if okp else 'MISSED'}, perturbed {'nothing' if okb else 'FOUND ' + str(relb)}")
    report("PQ", pq_ok, "PSLQ controls for every basis of the masters (weights 0 .. 7): " + "; ".join(pq_lines))
    # identification at 100 digits, verification at the full digits of the grid
    ident = {}
    verif = {}
    t1 = time.time()
    for k, vs in raw.items():
        if k.startswith("_"):
            continue
        ge = tuple(int(x) for x in k.split(","))
        w = mm.weight(ge)
        v = mp.mpf(vs)
        if abs(v) < mp.mpf(10) ** -(95):
            ident[k] = {"zero": True}
            verif[k] = abs(v)
            continue
        bs = mm.basis(w)
        vec = [v / mp.pi] + [mm.bvalue(b, 100) for b in bs]
        relv = mp.pslq(vec, tol=mp.mpf(10) ** -90, maxcoeff=10**15, maxsteps=10**6) if bs else None
        if relv is None or relv[0] == 0:
            ident[k] = None
            continue
        ident[k] = {"weight": w, "den": int(relv[0]), "coef": {str(b): int(-r) for b, r in zip(bs, relv[1:]) if r != 0}}
        if MUTATE == "rd_master" and w == 7 and k == ",".join(["0", "0", "0", "0", "0", "0", "1", "1", "0", "0", "0"]):
            ident[k]["coef"]["(0, 0, 0, 1)"] = ident[k]["coef"].get("(0, 0, 0, 1)", 0) + ident[k]["den"]
    miss = [k for k, v in ident.items() if v is None]
    # RD5: every master of I_final against the 119-digit value, closed form vs value
    needed = [",".join(str(e) for e in ge) for ge in bc.If.d]
    absent = [k for k in needed if k not in raw]
    if absent:
        report("RD5", False, f"{len(absent)} monomials of I_final are not among the {len(raw) - 1} masters of weight <= 7 (even parity) computed: {absent[:6]}")
        return None, None, ident, None
    dg, zeros = {}, {}
    mp.mp.dps = dpsm + 10
    for k in needed:
        e = ident.get(k)
        val = mp.mpf(raw[k])
        if e is None:
            dg[k] = mp.mpf(0)
            continue
        if e.get("zero"):
            zeros[k] = abs(val)
            continue
        ce = mm.master_expr(e)
        cv = mp.mpf(str(sp.N(ce.subs({PI_: sp.pi, Z3_: sp.zeta(3), Z5_: sp.zeta(5), Z7_: sp.zeta(7)}), dpsm + 5)))
        dg[k] = mp.mpf(dpsm) if cv == val else -mp.log10(abs(cv - val) / abs(val))
    nm_ = lambda ge: "*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(fpm.GN, ge) if e) or "1"  # noqa: E731
    if os.environ.get("RD5_VERBOSE"):
        for k, v in sorted(dg.items(), key=lambda kv: kv[1]):
            print("   ", nm_(tuple(int(x) for x in k.split(","))), float(v))
    zmax = max(zeros.values()) if zeros else mp.mpf(0)
    report("RD5", not miss and min(dg.values()) >= 100 and zmax < mp.mpf(10) ** -85,
           f"the {len(needed)} masters of I_final (u-free monomials, N2 as N2~ = N2 - c0): PSLQ at 100 digits in pi x (monomials of pi^2, z3, z5, z7 of the weight), "
           f"closed form against the {dpsm}-digit value of the panel quadrature: worst {float(min(dg.values())):.1f} digits over {len(dg)} nonzero masters (bar 100); {len(zeros)} masters are zero "
           f"(<lt>, <lt C^2>: |value| <= {mp.nstr(zmax, 3)}, bar 1e-85); not identified: {miss or 'none'} ({time.time() - t1:.0f} s)")
    # RD6, RD7, RD3 and the assembly
    mpx = {k: mm.master_expr(v) for k, v in ident.items() if v is not None}
    tot = sp.Integer(0)
    for ge, c in bc.If.d.items():
        k = ",".join(str(e) for e in ge)
        tot += c.as_expr() * mpx[k]
    totB = bc.Bsum.as_expr()
    total = sp.expand(tot + totB)
    slope = sp.simplify(sp.diff(total, W6_))
    report("RD3", sp.simplify(slope + 4 * PI_) == 0, f"the slope of sum B[F] + <I_final> in Omega_6 is {slope} (exact; -4 pi expected); sum B[F] over the {len(bc.Bs)} steps = {totB}")
    om6 = sp.expand(total.subs(W6_, 0) / (4 * PI_))
    if MUTATE == "ln2_leak":
        om6 = om6 + 16 * Q_ * PI_**2 * Z3_
    cl_om = sp.symbols("w0:6")
    # f7 = Omega6 + sum_{j<=5} Omega_j (4q)^{6-j}/(6-j)! + (4q)^7/7!, Omega_0 .. Omega_5 at their closed forms
    omc = [o.as_expr() for o in ibp.omega_closed()]
    omc = [e.subs({sp.Symbol("q"): Q_, sp.Symbol("pi_"): PI_, sp.Symbol("z3"): Z3_, sp.Symbol("z5"): Z5_}) for e in omc]
    f7 = sp.expand(om6 + sum(omc[j] * (4 * Q_) ** (6 - j) / sp.factorial(6 - j) for j in range(6)) + (4 * Q_) ** 7 / sp.factorial(7))
    dq = sp.simplify(sp.diff(f7, Q_))
    report("LN2", dq == 0, f"f7 = Omega_6 + sum Omega_j (4 ln 2)^(6-j)/(6-j)! + (4 ln 2)^7/7! from the reduction: d f7/d(ln 2) = {dq}; f7 = {f7}")
    # RD7: against the hierarchy's own Omega_6
    grid = CGRID if cgrid else nm.EGRID
    N, w, V, dps = grid
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, _, _, _ = nm.omega_chain(B, 8)
        with mp.workdps(60):
            om6v = mp.mpf(str(num_consts(om6, 60)))
            d7 = nm.digits(Om[6], om6v)
            report("RD7", d7 >= (bar + 8 if not cgrid else bar), f"Omega_6 of the reduction = {nm.nd(om6v, 40)} against the hierarchy's own Omega_6 = {nm.nd(Om[6], 40)} (grid N = {N}, w = {w[0]}/{w[1]}, V = {V}): "
                   f"{float(d7):.1f} digits (bar {bar + 8 if not cgrid else bar})")
        # RD6: quadrature of the Laurent integrand against sum B + quadrature of I_final, at Omega_6 = 0
        K2f = lambda a: o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a  # noqa: E731
        jn2 = mp.quad(K2f, [0, mp.pi / 2])
        ndn = nm.Nodes8(B, jn=(jn2, mp.mpf(0)))
        pvn = ndn.params()
        pvn["w6"] = mp.mpf(0)
        ndn.pvals = pvn
        v1 = ndn.integral(ndn.valuesX(bc.I))
        v2 = ndn.integral(ndn.valuesX(bc.If)) + ndn.pr_value(bc.Bsum)
        d6 = nm.digits(v1, v2)
        report("RD6", d6 >= bar, f"G_8(Omega_6 = 0) = quadrature of the Laurent integrand {nm.nd(v1, 30)} against sum B[F] + quadrature of I_final {nm.nd(v2, 30)}: {float(d6):.1f} digits (bar {bar})")
    mp.mp.dps = 60
    return om6, f7, ident, mpx


def check_c0(bc, J):
    """C0: N2 = N2~ + c0 with the alternating constant c0 = Jn2 - pi^4/160; the coefficient of c0 in <I_final> is Q = sum_k coefficient(lt^k N2) J~_k, which must vanish"""
    iN2 = ibp.IDX["N2"]
    Q = sp.Integer(0)
    terms = []
    for ge, c in bc.If.d.items():
        if ge[iN2]:
            rest = {fpm.GN[i]: e for i, e in enumerate(ge) if e and i != iN2}
            assert set(rest) <= {"lt"} and ge[iN2] == 1, rest
            k = rest.get("lt", 0)
            Q += c.as_expr() * J[k]
            terms.append(f"lt^{k}")
    Q = sp.expand(Q)
    report("C0", Q == 0, f"the terms N2 lt^k of I_final ({', '.join(terms)}) have the coefficient Q = sum c_k J~_k of the alternating constant c0 = Jn2 - pi^4/160 in <I_final>: Q = {Q} (sympy, with J~_0 .. J~_3 of the Beta function)")


def check_beta(ident):
    J = beta_moments()
    bad = []
    for n in range(8):
        key = ",".join(str(e) for e in [n] + [0] * 10)
        e = ident.get(key)
        ce = mm.master_expr(e) if e is not None else None
        if ce is None:
            bad.append(n)
            continue
        if sp.expand(ce - J[n]) != 0:
            bad.append(n)
    report("BETA", not bad, f"J~_n = int ln^n(2 cos th) = n! [a^n] (pi/2) Gamma(a+1)/Gamma(a/2+1)^2 (sympy, exact; Beta function) against PSLQ's closed form of <lt^n>, n = 0 .. 7: differ at {bad or 'none'}")
    return J


def check_x1(om6, f7):
    """X1: the comparison with #282, exact and numerical"""
    d_om = sp.expand(om6 - OM6_282)
    d_f7 = sp.expand(f7 - F7_282)
    mp.mp.dps = 130
    nv = mp.mpf(str(num_consts(om6, 125)))
    rv = mp.mpf(str(num_consts(OM6_282, 125)))
    nf = mp.mpf(str(num_consts(f7, 125)))
    rf = mp.mpf(str(num_consts(F7_282, 125)))
    dd = nm.digits(nv, rv)
    df = nm.digits(nf, rf)
    report("X1", d_om == 0 and d_f7 == 0 and dd >= 100 and df >= 100,
           f"the reduction's Omega_6 and f7 against #282's closed forms (omega6.md): (a) exact: Omega_6 difference = {d_om}, f7 difference = {d_f7}; (b) numerical at 125 digits: "
           f"Omega_6 {float(dd):.1f}, f7 {float(df):.1f} digits (bar 100); Omega_6 = {nm.nd(nv, 60)}")
    mp.mp.dps = 60


def check_rel(bc, ident):
    """REL: the exact IBP relations among the u-free masters reduce I_final to independent masters; the reduced form against the masters' values"""
    t0 = time.time()
    rows = rel.relations(8)
    if MUTATE == "rel_rhs":
        rows = [(r, rhs + fpm.PG[1], F) if i == 10 else (r, rhs, F) for i, (r, rhs, F) in enumerate(rows)]
    mons = rel.enum(7, 0)
    piv, indep = rel.eliminate(rows, mons)
    raw = json.load(open(MASTERS_FILE))
    mp.mp.dps = 110
    val = {tuple(int(x) for x in k.split(",")): mp.mpf(v) for k, v in raw.items() if not k.startswith("_")}
    pi_n, z3_n = mp.pi, mp.zeta(3)

    def prv(c):
        t = mp.mpf(0)
        for mon, r in c.terms():
            tt = mp.mpf(int(r.numerator)) / int(r.denominator)
            for nm_, e in zip(fpm.PNAMES, mon):
                if e:
                    tt *= {"pi_": pi_n, "z3": z3_n, "q": mp.ln2, "z5": mp.zeta(5), "z7": mp.zeta(7)}.get(nm_, mp.mpf(0)) ** e
            t += tt
        return t
    # every pivot row: m + sum v other = rhs
    def rdg(a, b, terms):
        sc = max([abs(t) for t in terms] + [abs(a), abs(b), mp.mpf(1)])
        d = abs(a - b)
        return mp.mpf(130) if d == 0 else -mp.log10(d / sc)
    worst = mp.mpf(99)
    for m, (r, rhs) in piv.items():
        terms = [val[m]] + [mp.mpf(v.numerator) / v.denominator * val[k] for k, v in r.items()]
        worst = min(worst, rdg(sum(terms), prv(rhs), terms))
    red = {}
    const = fpm.PR.zero
    for ge, c in bc.If.d.items():
        if ge in piv:
            r, rhs = piv[ge]
            const = const + c * rhs
            for k, v in r.items():
                red[k] = red.get(k, fpm.PR.zero) - c * fpm.rq(v.numerator, v.denominator)
        else:
            red[ge] = red.get(ge, fpm.PR.zero) + c
    red = {k: v for k, v in red.items() if v != 0}
    t1 = [prv(c) * val[ge] for ge, c in bc.If.d.items()]
    t2 = [prv(const)] + [prv(c) * val[k] for k, c in red.items()]
    dr = rdg(sum(t1), sum(t2), t1 + t2)
    report("REL", worst >= 85 and dr >= 85 and len(indep) > 0, f"{len(rows)} exact IBP relations <F'> = B[F] (F odd, lt-free, weight <= 8) among the {len(mons)} even monomials of weight <= 7: every pivot row holds on the "
           f"panel quadrature values to {float(worst):.1f} digits; I_final reduces to {len(red)} independent masters plus a constant, and the reduced sum equals the original to {float(dr):.1f} digits (bar 85, relative to the largest term or to 1; {time.time() - t0:.0f} s)")
    mp.mp.dps = 60
    return red, const


def check_mvr(bc, red, const):
    """MVR: the masters of I_final from the exact relations (complex Beta function, mean values of holomorphic monomials, IBP), the four free weight-7 masters identified"""
    t0 = time.time()
    mv_mut = {"mv_beta": "beta", "mv_mean": "mean", "mv_ibp": "ibp"}.get(MUTATE)
    mvr.mv.MUTATE = mv_mut
    mvr._SOL.clear()
    try:
        known, free = mvr.solve()
    except RuntimeError as e:
        report("MVR", False, f"the exact relations are inconsistent: {e}")
        return Q_ * 0, None, None
    raw = json.load(open(MASTERS_FILE))
    dpsm = int(raw["_grid"][4]) - 5
    mp.mp.dps = dpsm + 10
    pi_r, z3_r, z5_r, z7_r = mvr.mv.pi, mvr.mv.z3, mvr.mv.z5, mvr.mv.z7
    cvt = {sp.Symbol("pi_"): pi_r, sp.Symbol("z3"): z3_r, sp.Symbol("z5"): z5_r, sp.Symbol("z7"): z7_r}
    numsub = {pi_r: sp.pi, z3_r: sp.zeta(3), z5_r: sp.zeta(5), z7_r: sp.zeta(7)}
    names = mvr.free_names()
    # 1. every derived master (no free symbol) against the panel quadrature
    worst, nder, nfr = mp.mpf(999), 0, 0
    for k, vs in raw.items():
        if k.startswith("_"):
            continue
        ge = tuple(int(x) for x in k.split(","))
        if ge[fpm.GN.index("N2")]:
            continue
        v = mvr.value(ge)
        if v.free_symbols & set(names):
            nfr += 1
            continue
        val = mp.mpf(vs)
        cv = mp.mpf(str(sp.N(v.subs(numsub), dpsm + 5)))
        worst = min(worst, mp.mpf(dpsm) if cv == val else -mp.log10(abs(cv - val) / max(abs(val), mp.mpf(1))))
        nder += 1
    # 2. the free masters: identified by PSLQ (the three that are monomials of the data, and <lt^2 C K2>, which fixes <lt^4 P12>)
    def key(**kw):
        return ",".join(str(kw.get(n, 0)) for n in fpm.GN)
    F = {}
    idf = {}
    for nm_, k in (("F1", key(lt=4, D3=1)), ("F2", key(lt=4, th=1, C=1)), ("F3", key(lt=3, th=1, K2=1)), ("F5", key(lt=2, C=1, K2=1))):
        v = mp.mpf(raw[k])
        bs = mm.basis(7)
        vec = [v / mp.pi] + [mm.bvalue(b, 100) for b in bs]
        relv = mp.pslq(vec, tol=mp.mpf(10) ** -90, maxcoeff=10**15, maxsteps=10**6)
        assert relv is not None and relv[0] != 0, nm_
        idf[nm_] = {"weight": 7, "den": int(relv[0]), "coef": {str(b): int(-r) for b, r in zip(bs, relv[1:]) if r != 0}}
        F[nm_] = mm.master_expr(idf[nm_]).subs({sp.Symbol("pi_"): pi_r, sp.Symbol("z3"): z3_r, sp.Symbol("z5"): z5_r, sp.Symbol("z7"): z7_r})
    fsym = {v: k for k, v in names.items()}
    sF1, sF2, sF3, sF4 = (next(s for s, n in names.items() if n == nn) for nn in ("lt^4*D3", "lt^4*th*C", "lt^3*th*K2", "lt^4*P12"))
    v5 = mvr.value(tuple(int(x) for x in key(lt=2, C=1, K2=1).split(",")))
    sol4 = sp.solve(sp.Eq(v5.subs({sF1: F["F1"], sF2: F["F2"], sF3: F["F3"]}), F["F5"]), sF4)
    assert len(sol4) == 1
    fvals = {sF1: F["F1"], sF2: F["F2"], sF3: F["F3"], sF4: sp.expand(sol4[0])}
    if MUTATE == "rd_master":
        fvals[sF1] = fvals[sF1] + pi_r * z7_r
    # 3. Omega_6 = (const + sum red * value)/(4 pi) at w6 = 0, with the free masters symbolic and then identified
    tot = sp.expand(const.as_expr().subs({sp.Symbol("w6"): 0}).subs(cvt))
    q_s = sp.Symbol("q")
    for ge, c in red.items():
        tot += c.as_expr().subs(cvt) * mvr.value(ge)
    tot = sp.expand(tot)
    om_sym = sp.expand(tot / (4 * pi_r))
    om_id = sp.expand(om_sym.subs(fvals))
    om6 = om_id.subs({pi_r: PI_, z3_r: Z3_, z5_r: Z5_, z7_r: Z7_, q_s: Q_})
    # the dependence of Omega_6 on the four identified masters: linear, coefficients rational / pi, only weight-7 monomials in pi, zeta
    kap = {names[s]: sp.simplify(sp.diff(om_sym, s) * pi_r) for s in names}
    d_id = sp.expand(om_sym.subs({s: 0 for s in names}))
    weight7_only = all(sp.expand(kap[n]).is_number for n in kap)
    def mono_weight(term):
        pw = sp.Poly(term, pi_r, z3_r, z5_r, z7_r, sp.Symbol("q"))
        return pw
    report("MVR", worst >= 100 and weight7_only,
           f"{len(known)} masters of the generators lt, th, C, D3, D4, A5, B6, A7, K2, S12, S13 of weight <= 7 from the exact relations (complex Beta function; mean values of f^a prod L_n^k S12^i S13^j; IBP of "
           f"odd lt-free F): {nder} masters of the data are derived (no free symbol) and agree with the {dpsm}-digit quadrature to {float(worst):.1f} digits (bar 100); {nfr} depend on the four free "
           f"weight-7 masters {', '.join(sorted(names.values()))}; the coefficients of the free masters in {chr(79)}mega_6 x pi are rational numbers {[str(kap[n]) for n in sorted(kap)]} ({time.time() - t0:.0f} s)")
    # the four identified masters: relations and the check against the data
    lines = []
    for nm_, e in idf.items():
        lines.append(f"{nm_}: den {e['den']} {e['coef']}")
    print("  identified (PSLQ, 100 digits, basis pi x {pi^4 z3, pi^2 z5, z7}): " + "; ".join(lines))
    print("  Omega_6 with the four masters as symbols: " + str(om_sym))
    print("  the independent masters of I_final after the IBP relations (value; provenance):")
    beta_keys = set(mvr.mv.beta_family(7))
    for ge in sorted(red, key=lambda g: (rel.weight(g), g)):
        v = mvr.value(ge)
        mk = tuple(m for m in sp.Poly(mvr.to_mv(ge), *mvr.mv.GENS).monoms())
        nm_ = "*".join(f"{n}^{e}" if e > 1 else n for n, e in zip(fpm.GN, ge) if e) or "1"
        if len(mk) == 1 and mk[0] in beta_keys:
            prov = "complex Beta function"
        elif v.free_symbols & set(names):
            prov = "exact relations + identified free masters"
        else:
            prov = "exact relations (mean values, IBP, Beta)"
        vv = sp.expand(v.subs(fvals)) if v.free_symbols & set(names) else v
        print(f"    <{nm_}> (weight {rel.weight(ge)}) = {vv};  {prov}")
    mp.mp.dps = 60
    return om6, om_sym, fvals


def check_rd4():
    """RD4: the series of the generators at pi/2 and 0 against the functions at x = theta = 1/200"""
    kt = fpm.Kit(12)
    if MUTATE == "rd_kit":
        kt = BC._kit_mutated(None) if False else _mut_kit()
    mp.mp.dps = 40
    q = mp.ln2
    z3 = mp.zeta(3)
    K2f = lambda a: o4.Lc2_poly(a) + q * mp.clsin(2, mp.pi - 2 * a) - q**2 * a  # noqa: E731
    lt = lambda a: mp.log(2 * mp.cos(a))  # noqa: E731
    Cf = lambda a: mp.clsin(2, mp.pi - 2 * a)  # noqa: E731
    D3f = lambda a: mp.clcos(3, mp.pi - 2 * a) + 3 * z3 / 4  # noqa: E731
    K3f = lambda a: mp.quad(lambda p: lt(p) ** 3, [0, a])  # noqa: E731
    N2f = lambda a: mp.quad(K2f, [0, a])  # noqa: E731
    D4f = lambda a: 2 * mp.quad(D3f, [0, a])  # noqa: E731
    N3f = lambda a: mp.quad(K3f, [0, a])  # noqa: E731
    jn2, jn3 = N2f(mp.pi / 2), N3f(mp.pi / 2)
    vals = {"q": q, "pi_": mp.pi, "z3": z3, "z5": mp.zeta(5), "z7": mp.zeta(7), "Jn2": jn2, "Jn3": jn3}
    x = mp.mpf(1) / 200

    def ev(ser, which):
        tot = mp.mpf(0)
        for (n, k), c in ser.d.items():
            cv = mp.mpf(0)
            for mon, cf in c.terms():
                t = mp.mpf(int(cf.numerator)) / int(cf.denominator)
                for nm_, e in zip(fpm.PNAMES, mon):
                    if e:
                        t *= vals.get(nm_, mp.mpf(0)) ** e
                cv += t
            tot += cv * x**n * (mp.log(x) ** k if which == "pi2" else 1)
        return tot
    worst = mp.mpf(99)
    for which in ("pi2", "zero"):
        th = mp.pi / 2 - x if which == "pi2" else x
        ref = {"lt": lt(th), "u": mp.tan(th), "ui": 1 / mp.tan(th), "th": th, "C": Cf(th), "D3": D3f(th), "K2": K2f(th), "K3": K3f(th), "N2": N2f(th), "D4": D4f(th), "N3": N3f(th)}
        src = kt.pi2 if which == "pi2" else kt.zero
        for g in fpm.GN:
            v = ev(src[g], which)
            worst = min(worst, -mp.log10(abs(v - ref[g]) / max(1, abs(ref[g]))))
    report("RD4", worst >= 25, f"the series (order 12) of lt, u, 1/u, th, C, D3, K2, K3, N2, D4, N3 at pi/2 (x, ln x) and at 0 against the functions at x = theta = 1/200: worst {float(worst):.1f} digits (bar 25)")
    mp.mp.dps = 60


def _mut_kit():
    k = fpm.Kit(12)
    lt = k.pi2["lt"]
    bad = fpm.Ser({(0, 1): fpm.PR.one}).add(fpm.Ser({(0, 0): -fpm.PQ_})).add(fpm.Ser({kk: v for kk, v in lt.d.items() if kk not in ((0, 1), (0, 0))}))
    k.pi2["C"] = bad.integ0().scale(-2)
    return k


def main():
    parse(sys.argv[1:])
    mp.mp.dps = 60
    print(f"order8_reduce.py  mutate={MUTATE}  parts={PARTS}  cgrid={CGRID_ON}  mpmath {mp.__version__}  sympy {sp.__version__}", flush=True)
    t0 = time.time()
    ibp.MUTATE = MUTATE
    if "sym" in PARTS:
        check_sym()
    if "show" in PARTS:
        show_chain()
    if "rules" in PARTS:
        check_rules()
    if "stageA" in PARTS:
        check_stageA()
    if "cf" in PARTS:
        check_cf()
    if "rd4" in PARTS:
        check_rd4()
    if any(p in PARTS for p in ("reduce", "masters", "rel", "x1")):
        bc = BC()
        print(f"  chain, integrand ({len(bc.I)} monomials), {bc.nsteps} integrations by parts, boundary terms: {bc.t_build:.0f} s", flush=True)
        if bc.error:
            report("RD1", False, bc.error)
        elif "reduce" in PARTS:
            check_reduce(bc)
        if bc.error:
            pass
        elif "masters" in PARTS or "x1" in PARTS or "rel" in PARTS:
            om6, f7, ident, mpx = check_masters(bc)
            if om6 is None:
                nfail = sum(1 for _, ok in RESULTS if not ok)
                print(f"\n{len(RESULTS) - nfail} passed, {nfail} failed of {len(RESULTS)} checks; {time.time() - t0:.0f} s")
                sys.exit(1)
            J = check_beta(ident)
            check_c0(bc, J)
            if "rel" in PARTS:
                red_, const_ = check_rel(bc, ident)
                om6_mv, om_sym, fv = check_mvr(bc, red_, const_)
                if "x1" in PARTS and om_sym is not None:
                    print("  X1 on the Omega_6 of the relations route:")
                    d = sp.expand(om6_mv - OM6_282)
                    report("X1b", d == 0, f"the Omega_6 assembled from the exact relations with four identified masters minus #282's closed form: {d}")
            if "x1" in PARTS:
                check_x1(om6, f7)
    nfail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS) - nfail} passed, {nfail} failed of {len(RESULTS)} checks; {time.time() - t0:.0f} s")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
