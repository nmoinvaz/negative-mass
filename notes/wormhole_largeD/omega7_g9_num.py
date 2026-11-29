"""Numerical side of the order-9 reduction (issue #379; order8_reduce_num.py of #316 at k = 9): the hierarchy of method B at k = 9 on one small grid, the
generators and the weights of omega7_g9_chain.py at its nodes, and the functionals sum_m int (alpha_m L_m + beta_m Y_m) dtheta after each rule.

No closed form of Y_k, L_k (k >= 4) and no input value of Omega_k is used: Omega_0 .. Omega_7 come from the grid's own chain (omega_chain), and
the hierarchy is the definition of G_9 (C_right(0)).

c_m of order8.py is extended to m = 9 by the generic bracket coefficient cc_gen (the table of order8.py is kept for m <= 8)."""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8 as o8  # noqa: E402
import omega7_g9_chain as ch8  # noqa: E402

_cc8 = o8.cc


def cc9(m, Om, l, R):
    """the table of order8.py for m <= 8, the generic bracket coefficient for m = 9"""
    return _cc8(m, Om, l, R) if m <= 8 else ch8.cc_gen(m, Om, l, R)


o8.cc = cc9                                    # PanelK.cg and order8.hk look cc up in the module's globals

PanelK, omega_chain, closed_omegas = o8.PanelK, o8.omega_chain, o8.closed_omegas
digits, nd = o8.digits, o8.nd

EGRID = (40, (1, 2), 18, 100)


class Nodes8:
    """the generators lt, u, ui, th, C, D3, K2, K3, N2, D4, N3, NL, MX at the nodes of one PanelK (no hierarchy); the constants Jn2, Jn3, Jnl, Jmx (the values of
    N2, N3, NL, MX at pi/2) are this grid's own integrals over (0, pi/2) unless given"""

    def __init__(self, B, jn=None):
        self.B = B
        self.P, self.N = B.P, B.N
        q = mp.ln2
        g = B.grid
        self.l, self.R, self.u = B.l, B.R, B.u
        self.S = g(lambda p, i: B.Rm1[p][i] / B.R[p][i])
        self.ell = g(lambda p, i: -B.l[p][i] / 2)
        self.W = g(lambda p, i: B.half * B.wend[i] * B.v[p][i] / B.u[p][i])
        cs = g(lambda p, i: mp.exp(-B.l[p][i] / 2))
        th = g(lambda p, i: mp.acos(cs[p][i]))
        a2 = g(lambda p, i: 2 * mp.asin(cs[p][i]))
        C = g(lambda p, i: mp.clsin(2, a2[p][i]))
        D3 = g(lambda p, i: mp.clcos(3, a2[p][i]) + 3 * mp.zeta(3) / 4)
        lt = g(lambda p, i: self.ell[p][i] + q)
        dth = g(lambda p, i: B.v[p][i] / B.u[p][i])                       # dtheta = (v/u) dv
        Lc2 = B.cum_left(g(lambda p, i: self.ell[p][i] ** 2 * dth[p][i]))
        K2 = g(lambda p, i: Lc2[p][i] + q * C[p][i] - q**2 * th[p][i])
        K3 = B.cum_left(g(lambda p, i: lt[p][i] ** 3 * dth[p][i]))
        N2 = B.cum_left(g(lambda p, i: K2[p][i] * dth[p][i]))
        N3 = B.cum_left(g(lambda p, i: K3[p][i] * dth[p][i]))
        D4 = B.cum_left(g(lambda p, i: 2 * D3[p][i] * dth[p][i]))
        NL = B.cum_left(g(lambda p, i: lt[p][i] * K2[p][i] * dth[p][i]))
        MX = B.cum_left(g(lambda p, i: (2 * C[p][i] ** 2 - lt[p][i] ** 4) * dth[p][i]))
        flat = lambda a: [x for row in a for x in row]  # noqa: E731
        self.flat = flat
        self.gen = {"lt": flat(lt), "u": flat(self.u), "ui": flat(g(lambda p, i: 1 / self.u[p][i])), "th": flat(th), "C": flat(C), "D3": flat(D3),
                    "K2": flat(K2), "K3": flat(K3), "N2": flat(N2), "N3": flat(N3), "D4": flat(D4), "NL": flat(NL), "MX": flat(MX)}
        self.Wf = flat(self.W)
        self.M = len(self.Wf)
        if jn is None:        # the values at pi/2 are the integrals of the derivatives K2, K3, lt K2, 2 C^2 - lt^4 over (0, pi/2), on this grid
            integrands = (self.gen["K2"], self.gen["K3"], [a * b for a, b in zip(self.gen["lt"], self.gen["K2"])],
                          [2 * a * a - b**4 for a, b in zip(self.gen["C"], self.gen["lt"])])
            jn = tuple(mp.fdot(self.Wf, f) for f in integrands)
        self.Jn2, self.Jn3, self.Jnl, self.Jmx = jn
        self.pw = {}
        self.pvals = None

    def params(self):
        if self.pvals is not None:
            return self.pvals
        vals = {"q": mp.ln2, "pi_": mp.pi, "z3": mp.zeta(3), "z5": mp.zeta(5), "z7": mp.zeta(7), "Jn2": self.Jn2, "Jn3": self.Jn3, "Jnl": self.Jnl, "Jmx": self.Jmx}
        for i in range(9):
            vals[f"w{i}"] = mp.mpf(0)
        return vals

    def power(self, name, e):
        key = (name, e)
        if key not in self.pw:
            if e == 0:
                self.pw[key] = None
            elif e == 1:
                self.pw[key] = self.gen[name]
            else:
                a = self.power(name, e - 1)
                self.pw[key] = [x * y for x, y in zip(a, self.gen[name])]
        return self.pw[key]

    def monoval(self, ge, names):
        arr = None
        for nm_, e in zip(names, ge):
            if e == 0:
                continue
            pa = self.power(nm_, e)
            arr = pa if arr is None else [x * y for x, y in zip(arr, pa)]
        return arr

    def values(self, expr):
        """the node values of a polynomial in the generators (a sympy expression)"""
        T = ch8.to_dict(expr)
        pv = self.params()
        pnames = [str(p) for p in ch8.PARAMS]
        out = [mp.mpf(0)] * self.M
        names = [str(g) for g in ch8.GENS]
        for ge, pd in T.items():
            cf = mp.mpf(0)
            for pe, c in pd.items():
                t = mp.mpf(c.numerator) / c.denominator
                for nm_, e in zip(pnames, pe):
                    if e:
                        t *= pv[nm_] ** e
                cf += t
            if cf == 0:
                continue
            arr = self.monoval(ge, names)
            out = [o + cf for o in out] if arr is None else [o + cf * a for o, a in zip(out, arr)]
        return out

    def pr_value(self, c):
        """a parameter-ring element at the numeric parameters"""
        import omega7_g9_fp as fpm
        pv = self.params()
        tot = mp.mpf(0)
        for mon, cf in c.terms():
            t = mp.mpf(int(cf.numerator)) / int(cf.denominator)
            for nm_, e in zip(fpm.PNAMES, mon):
                if e:
                    t *= pv[nm_] ** e
            tot += t
        return tot

    def valuesX(self, x):
        """the node values of an X (order8_reduce_ibp) expression"""
        import omega7_g9_fp as fpm
        names = fpm.GN
        out = [mp.mpf(0)] * self.M
        for ge, c in x.d.items():
            cf = self.pr_value(c)
            if cf == 0:
                continue
            arr = self.monoval(ge, names)
            out = [o + cf for o in out] if arr is None else [o + cf * a for o, a in zip(out, arr)]
        return out

    def integral(self, vals):
        return mp.fdot(self.Wf, vals)


class Fields8(Nodes8):
    """Nodes8 plus the hierarchy Y_0 .. Y_k, L_0 .. L_k, G_k for one Omega list (length 9)"""

    def __init__(self, B, Om, k=9, jn=None):
        super().__init__(B, jn)
        self.Om, self.k = list(Om), k
        self.Y, self.L, self.G = B.hierarchy(self.Om, k)
        self.pvals = None

    def params(self):
        vals = super().params()
        for i in range(9):
            vals[f"w{i}"] = self.Om[i] if i < len(self.Om) else mp.mpf(0)
        return vals

    def Lf(self, m):
        return self.flat(self.L[m])

    def Yf(self, m):
        return self.flat(self.Y[m])


def functional(chain, fl, cache):
    """sum over levels of int (alpha_m L_m + beta_m Y_m) for the chain's current weights (cache: expression string -> node values)"""
    tot = mp.mpf(0)
    parts = {}
    for m in sorted(chain.alpha):
        for kind, wexpr, f in (("L", chain.alpha[m], fl.Lf), ("Y", chain.beta[m], fl.Yf)):
            if wexpr == 0:
                continue
            key = (kind, m, str(wexpr))
            if key not in cache:
                cache[key] = fl.values(wexpr)
            v = cache[key]
            fv = f(m)
            parts[(kind, m)] = mp.fdot([a * b for a, b in zip(v, fv)], fl.Wf)
            tot += parts[(kind, m)]
    return tot, parts
