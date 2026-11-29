"""Stage B of the by-hand reduction of G9 (issue #379; order8_reduce.py of #316 at k = 9): the closed forms CF, the Laurent integrand RD1, the integrations by parts
RD2, the boundary terms and the series RD4. The driver is omega7_g9.py; the checks report through its `report`."""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omega7_g9_chain as ch8  # noqa: E402
import omega7_g9_fp as fpm  # noqa: E402
import omega7_g9_ibp as ibp  # noqa: E402
import omega7_g9_num as nm  # noqa: E402
import order4 as o4  # noqa: E402

D = None                     # the driver module (report, CGRID_ON, MUTATE, report_bar), set by omega7_g9.main
LEVELS = (8, 7, 6, 5, 4)


CHAIN_MUTATIONS = tuple(["e1_sign", "l8_alpha", "cS_drop", "c9_sign"] + [f"{k}{m}_{v}" for m in (8, 7, 6, 5, 4) for k in ("P", "W") for v in ("const", "drop")])
CACHE = None                 # path of a pickle of the chain's weights (alpha, beta), set by the driver for development runs only


def build_chain(verbose=False):
    import pickle
    import types
    if CACHE and D.MUTATE not in CHAIN_MUTATIONS and os.path.exists(CACHE):
        alpha, beta = pickle.load(open(CACHE, "rb"))
        print(f"  chain weights loaded from {CACHE}", flush=True)
        return types.SimpleNamespace(alpha=alpha, beta=beta)
    ch = ch8.Chain(9, lambda kind, tg, m: ch8.make_prim(kind, tg, m, verbose=verbose))
    for m in LEVELS:
        ch.Lrule(m)
        ch.Yrule(m)
    if CACHE and D.MUTATE not in CHAIN_MUTATIONS:
        pickle.dump((dict(ch.alpha), dict(ch.beta)), open(CACHE, "wb"))
    return ch


class BC:
    """the state of stage B: chain, Laurent integrand, integrations by parts, boundary terms"""

    def __init__(self):
        t0 = time.time()
        ibp.MUTATE = D.MUTATE
        self.chain = build_chain()
        self.t_chain = time.time() - t0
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
        if D.MUTATE == "rd_step":
            name, F = self.R.steps[7]
            self.R.steps[7] = (name, F.scale(2))
        self.If = self.R.I
        kit = fpm.Kit(12)
        if D.MUTATE == "rd_kit":
            kit = mutated_kit()
        self.kit = kit
        self.Bs = [(name, self.R.bnd(F, kit)) for name, F in self.R.steps]
        if D.MUTATE == "rd_B":
            self.Bs[3] = (self.Bs[3][0], -self.Bs[3][1])
        self.Bsum = fpm.PR.zero
        for _, b in self.Bs:
            self.Bsum = self.Bsum + b
        self.t_build = time.time() - t0


def mutated_kit():
    """the series of C at pi/2 with the sign of q flipped (the control rd_kit)"""
    k = fpm.Kit(12)
    lt = k.pi2["lt"]
    bad = fpm.Ser({(0, 1): fpm.PR.one}).add(fpm.Ser({(0, 0): -fpm.PQ_})).add(fpm.Ser({kk: v for kk, v in lt.d.items() if kk not in ((0, 1), (0, 0))}))
    k.pi2["C"] = bad.integ0().scale(-2)
    k.cache_pi2 = {}
    return k


def omega6_value():
    """#282's Omega_6 (an allowed input) at the working precision"""
    return sp.lambdify([ibp.Q_, ibp.PI_, ibp.Z3_, ibp.Z5_, ibp.Z7_], ibp.OM6_282, "mpmath")(mp.ln2, mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7))


def closed_args():
    return (ibp._L, ibp._U, ibp._TH, ibp._C, ibp._D3, ibp._K2, ibp._Q, ibp._W[0], ibp._W[1], ibp._W[2], ibp.S_)


def check_cf():
    """CF: the closed forms of Y_0 .. Y_3, L_0 .. L_3 (generator form) against the hierarchy's nodes"""
    t0 = time.time()
    grid = D.CGRID if D.CGRID_ON else nm.EGRID
    bar = D.report_bar["C"] if D.CGRID_ON else D.report_bar["E"]
    N, w, V, dps = grid
    ibp.MUTATE = D.MUTATE
    Ys, Ls = ibp.closed_forms_sympy()
    fn = [sp.lambdify(closed_args(), e, "mpmath") for e in Ys + Ls]
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, _, _, _ = nm.omega_chain(B, 9)
        fl = nm.Fields8(B, list(Om[:8]) + [mp.mpf(0)], 9, jn=(mp.mpf(0),) * 4)
        S = fl.flat(fl.S)
        lv = fl.flat(fl.l)
        lcut = max(lv) - mp.mpf(8) * bar              # the hierarchy's tail beyond V is neglected: its error at l is about exp(-(l_max - l)/2)
        idx = [i for i in range(fl.M) if lv[i] <= lcut]
        worst = []
        for j in range(8):
            f = fn[j]
            hier = fl.Yf(j) if j < 4 else fl.Lf(j - 4)
            sc = max(abs(hier[i]) for i in idx)
            d = max(abs(f(fl.gen["lt"][i], fl.gen["u"][i], fl.gen["th"][i], fl.gen["C"][i], fl.gen["D3"][i], fl.gen["K2"][i], mp.ln2, Om[0], Om[1], Om[2], S[i]) - hier[i])
                    for i in idx)
            worst.append(-mp.log10(d / sc) if d != 0 else mp.mpf(dps))
    D.report("CF", all(x >= bar for x in worst), f"the closed forms Y_0 .. Y_3 and L_0 .. L_3 (lt, u, th, C, D3, K2, S) against the hierarchy at the {len(idx)} of {fl.M} nodes with "
             f"l <= l_max - 8 bar (the neglected tail beyond V): " + ", ".join(f"{float(x):.1f}" for x in worst) + f" digits (bar {bar}; {time.time() - t0:.0f} s)")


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


def K2f(a):
    return o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a


def gens_at(th):
    """the generators at one theta (K3, N2, D4, N3, NL, MX by nested quadrature at the working precision)"""
    with mp.extradps(10):
        lt = lambda a: mp.log(2 * mp.cos(a))  # noqa: E731
        Cf = lambda a: mp.clsin(2, mp.pi - 2 * a)  # noqa: E731
        D3f = lambda a: mp.clcos(3, mp.pi - 2 * a) + 3 * mp.zeta(3) / 4  # noqa: E731
        K3f = lambda a: mp.quad(lambda p: lt(p) ** 3, [0, a])  # noqa: E731
        return dict(lt=lt(th), u=mp.tan(th), ui=1 / mp.tan(th), th=th, C=Cf(th), D3=D3f(th), K2=K2f(th), K3=K3f(th),
                    N2=mp.quad(K2f, [0, th]), D4=2 * mp.quad(D3f, [0, th]), N3=mp.quad(K3f, [0, th]),
                    NL=mp.quad(lambda a: lt(a) * K2f(a), [0, th]), MX=mp.quad(lambda a: 2 * Cf(a) ** 2 - lt(a) ** 4, [0, th]))


def check_reduce(bc):
    """RD2: the integrations by parts are exact identities of the ring; RD1: the Laurent integrand against the sum with the closed forms at four theta"""
    cgrid = D.CGRID_ON
    mp.mp.dps = 60
    r = bc.If
    for _, F in bc.R.steps:
        r = r + ibp.deriv(F)
    diff = r - bc.I
    no_u = all(ge[ibp.IDX["u"]] == 0 and ge[ibp.IDX["ui"]] == 0 for ge in bc.If.d)
    D.report("RD2", len(diff) == 0 and no_u, f"{bc.nsteps} integrations by parts I <- I - dF (u^e, e >= 2; u; 1/u^n, n >= 2): I_final + sum dF - I has {len(diff)} terms; "
             f"no u or 1/u in I_final: {no_u}; I_final has {len(bc.If)} monomials ({bc.t_build:.0f} s)")
    Ys, Ls = ibp.closed_forms_sympy()
    cl = nm.closed_omegas()
    om = [mp.mpf(0)] * 9
    for i in range(6):
        om[i] = cl[i]
    om[6] = omega6_value()
    om[7] = mp.mpf(3) / 10
    cfun = [sp.lambdify(closed_args(), e, "mpmath") for e in Ys + Ls]
    mp.mp.dps = 50
    worst = mp.mpf(99)
    pv = {"q": mp.ln2, "pi_": mp.pi, "z3": mp.zeta(3), "z5": mp.zeta(5), "z7": mp.zeta(7), "Jn2": mp.mpf(0), "Jn3": mp.mpf(0), "Jnl": mp.mpf(0), "Jmx": mp.mpf(0)}
    for i in range(9):
        pv[f"w{i}"] = om[i]
    wargs = list(ch8.GENS) + list(ch8.PARAMS)
    wts = {m: (sp.lambdify(wargs, bc.chain.alpha[m], "mpmath"), sp.lambdify(wargs, bc.chain.beta[m], "mpmath")) for m in range(4)}
    for thv in ("0.2", "0.7", "1.1", "1.4"):
        th = mp.mpf(thv)
        gv = gens_at(th)
        S = mp.sin(th) ** 2
        cfv = [f(gv["lt"], gv["u"], th, gv["C"], gv["D3"], gv["K2"], mp.ln2, om[0], om[1], om[2], S) for f in cfun]
        un = mp.mpf(0)
        ar = tuple(gv[str(g)] for g in ch8.GENS) + (mp.ln2, mp.pi, mp.zeta(3), mp.zeta(5), mp.zeta(7), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)) + tuple(om)
        for m in range(4):
            a, b = wts[m]
            un += a(*ar) * cfv[4 + m] + b(*ar) * cfv[m]
        lv = eval_X_point(bc.I, gv, pv)
        worst = min(worst, nm.digits(un, lv))
    D.report("RD1", worst >= 30, f"the Laurent integrand (S = u^2/(1+u^2), exact division by 1 + u^2, Omega_0 .. Omega_6 at their closed forms, Omega_7 = 3/10) against the sum of "
             f"alpha_m L_m + beta_m Y_m with the closed forms at theta = 0.2, 0.7, 1.1, 1.4: worst {float(worst):.1f} digits (bar 30)")
    mp.mp.dps = 60


def check_rd4():
    """RD4: the series of the generators at pi/2 and 0 against the functions at x = theta = 1/200"""
    kt = fpm.Kit(12)
    if D.MUTATE == "rd_kit":
        kt = mutated_kit()
    mp.mp.dps = 40
    lt = lambda a: mp.log(2 * mp.cos(a))  # noqa: E731
    Cf = lambda a: mp.clsin(2, mp.pi - 2 * a)  # noqa: E731
    D3f = lambda a: mp.clcos(3, mp.pi - 2 * a) + 3 * mp.zeta(3) / 4  # noqa: E731
    K3f = lambda a: mp.quad(lambda p: lt(p) ** 3, [0, a])  # noqa: E731
    gens_f = {"N2": lambda a: mp.quad(K2f, [0, a]), "D4": lambda a: 2 * mp.quad(D3f, [0, a]), "N3": lambda a: mp.quad(K3f, [0, a]),
              "NL": lambda a: mp.quad(lambda p: lt(p) * K2f(p), [0, a]), "MX": lambda a: mp.quad(lambda p: 2 * Cf(p) ** 2 - lt(p) ** 4, [0, a])}
    vals = {"q": mp.ln2, "pi_": mp.pi, "z3": mp.zeta(3), "z5": mp.zeta(5), "z7": mp.zeta(7)}
    for jn, g in (("Jn2", "N2"), ("Jn3", "N3"), ("Jnl", "NL"), ("Jmx", "MX")):
        vals[jn] = gens_f[g](mp.pi / 2)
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
    names = {}
    for which in ("pi2", "zero"):
        th = mp.pi / 2 - x if which == "pi2" else x
        ref = {"lt": lt(th), "u": mp.tan(th), "ui": 1 / mp.tan(th), "th": th, "C": Cf(th), "D3": D3f(th), "K2": K2f(th), "K3": K3f(th)}
        for g, f in gens_f.items():
            ref[g] = f(th)
        src = kt.pi2 if which == "pi2" else kt.zero
        for g in fpm.GN:
            v = ev(src[g], which)
            d = -mp.log10(abs(v - ref[g]) / max(1, abs(ref[g])))
            names[(which, g)] = d
            worst = min(worst, d)
    D.report("RD4", worst >= 25, f"the series (order 12) of {', '.join(fpm.GN)} at pi/2 (x, ln x) and at 0 against the functions at x = theta = 1/200: worst {float(worst):.1f} digits "
             f"(bar 25; NL {float(min(names[('pi2', 'NL')], names[('zero', 'NL')])):.1f}, MX {float(min(names[('pi2', 'MX')], names[('zero', 'MX')])):.1f})")
    mp.mp.dps = 60


def check_sb(bc):
    """SB: the sum of the boundary terms B[F] over all steps vanishes in the parameter ring (declared exact; #316 had 0 at k = 8)"""
    tot = bc.Bsum
    terms = len(list(tot.terms()))
    jn = {n: sum(1 for mon, _ in tot.terms() if mon[fpm.PNAMES.index(n)]) for n in ("Jn2", "Jn3", "Jnl", "Jmx")}
    D.report("SB", tot == 0, f"sum of the {len(bc.Bs)} boundary terms B[F] in the parameter ring: {terms} terms, terms carrying Jn2, Jn3, Jnl, Jmx: {jn} (declared 0)")
    return tot


def check_rd6(bc):
    """RD6: quadrature of the Laurent integrand against sum B[F] + quadrature of I_final at Omega_7 = 0 and 1/2 (Omega_0 .. Omega_6 inside the integrand at their closed
    forms), and the numerical slope in Omega_7 of both against -4 pi (RD3n)"""
    t0 = time.time()
    grid = D.CGRID if D.CGRID_ON else nm.EGRID
    bar = D.report_bar["C"] if D.CGRID_ON else D.report_bar["E"]
    N, w, V, dps = grid
    out = {}
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        nd = nm.Nodes8(B)
        for lab, o7 in (("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            pv = nd.params()
            pv["w7"] = o7
            nd.pvals = pv
            v1 = nd.integral(nd.valuesX(bc.I))
            v2 = nd.integral(nd.valuesX(bc.If)) + nd.pr_value(bc.Bsum)
            out[lab] = (v1, v2)
        d6 = {lab: nm.digits(v1, v2) for lab, (v1, v2) in out.items()}
        D.report("RD6", all(d >= bar for d in d6.values()), "G_9 at Omega_7 = 0, 1/2: quadrature of the Laurent integrand " + ", ".join(nm.nd(out[lab][0], 25) for lab in out)
                 + " against sum B[F] + quadrature of I_final " + ", ".join(nm.nd(out[lab][1], 25) for lab in out) + ": " + ", ".join(f"{float(d):.1f}" for d in d6.values()) + f" digits (bar {bar}; {time.time() - t0:.0f} s)")
        sl1 = (out["1/2"][0] - out["0"][0]) * 2
        sl2 = (out["1/2"][1] - out["0"][1]) * 2
        dd = min(nm.digits(sl1, -4 * mp.pi), nm.digits(sl2, -4 * mp.pi))
        D.report("RD3n", dd >= bar, f"slope in Omega_7 of the integrand's quadrature {nm.nd(sl1, 25)} and of sum B + I_final {nm.nd(sl2, 25)} against -4 pi: {float(dd):.1f} digits (bar {bar})")
