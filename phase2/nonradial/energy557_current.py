"""
#557, stage B: the canonical energy current of a field system whose equations are the Euler-Lagrange rows of a quadratic
action: the polar perturbation of the phantom star (rows of energy557_linearize.py) and, with the same class, the planted toy
of energy557_plant.py.

The rows (P u)_I = delta S2 / delta u_I of real fields u(t, r) are written as jets sum_{J,m,n} c[I,J,m,n](r) d_t^m d_r^n u_J,
m + n <= 2, with time-independent coefficients.  For the star the background is in the symbols a = e^{nu0/2}, b = e^{lam0/2},
P0 = phi0, P1 = phi0' (D_r closes on them through the background equations); u = (H0, H1, H2, K, F, G), RW gauge, Y normalized.

 1. P is self-adjoint (the formal adjoint equals P, exactly): this tests the relative weights of the metric and scalar blocks and
    every cross term.
 2. L1 = -1/2 d_a u^T M^ab d_b u + 1/2 u^T N^b d_b u + 1/2 u^T C u is the first-derivative Lagrangian of L0 = 1/2 u^T P u
    (M^tt = c20, M^rr = c02, M^tr = c11/2, N^b = c_(b) - D_a M^ab, C = c00); self-adjointness makes N^t, N^r antisymmetric.
 3. Noether (t-translation of the Z frame):  e = pi^t.u_t - L1,  j = pi^r.u_t, so
        e = -1/2 u_t M^tt u_t + 1/2 u_r M^rr u_r - 1/2 u N^r u_r - 1/2 u C u,    j = -u_t M^tr u_t - u_r M^rr u_t + 1/2 u N^r u_t.
    The identity  d_t e + d_r j + u_t . (P u) = 0  holds for arbitrary fields u(t, r); on the perturbation equations the
    divergence therefore vanishes.  The check is exact (sympy.cancel) on the coefficient of every jet product.
 4. --mutate=drop_H0F zeroes the H0-F cross entries of L1 (M, N, C, both orders); the identity of step 3 must then fail.
Writes (with --out=FILE) the quadratic-form matrices E (e) and J (j) over x = (u, u_t, u_r) as sympy matrices for
energy557_lib.py.   Exit 0 when every check passes, 1 when one fails (a mutated run must exit 1).
Usage:  python energy557_current.py --rows=FILE [--mutate=drop_H0F] [--out=FILE]
"""
import os
import pickle
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

T0 = time.time()
ORD = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]


def tidy(z):
    return sp.cancel(sp.together(z))


class System:
    """names: field names; Dr: d/dr of a coefficient (closing the background chain rule); t, r: the independent symbols."""

    def __init__(self, names, Dr, t, r):
        self.names, self.NI, self.Dr, self.t, self.r = tuple(names), len(names), Dr, t, r
        self.JET = {(i, m, n): sp.Symbol('%s_%d%d' % (self.names[i], m, n)) for i in range(self.NI) for (m, n) in ORD}
        self.FUN = {sp.Function(self.names[i])(t, r): i for i in range(self.NI)}

    def jets_of(self, expr, bg):
        """time-domain expression -> polynomial in jet symbols; bg maps background functions, and their derivatives, to symbols."""
        t, r = self.t, self.r
        reps = {}
        for d in expr.atoms(sp.Derivative):
            f = d.expr
            vc = {v: k for v, k in d.variable_count}
            if f in self.FUN:
                reps[d] = self.JET[(self.FUN[f], vc.get(t, 0), vc.get(r, 0))]
            elif d in bg:
                reps[d] = bg[d]
            else:
                raise ValueError('unexpected derivative %s' % d)
        expr = expr.xreplace(reps)
        expr = expr.xreplace({f: self.JET[(i, 0, 0)] for f, i in self.FUN.items()})
        return expr.xreplace({k: v for k, v in bg.items() if not isinstance(k, sp.Derivative)})

    def coefficients(self, rows, bg):
        c = {}
        for I, row in enumerate(rows):
            e = sp.expand(self.jets_of(row, bg))
            acc = 0
            for J in range(self.NI):
                for (m, n) in ORD:
                    co = e.coeff(self.JET[(J, m, n)])
                    if co != 0:
                        c[(I, J, m, n)] = tidy(co)
                        acc += c[(I, J, m, n)]*self.JET[(J, m, n)]
            assert sp.expand(e - acc) == 0, ('row not linear in the jets', I)
        return c

    def adjoint(self, c):
        """(P^+ v)_J = sum (-1)^(m+n) d_t^m d_r^n (c[I,J,m,n] v_I); returns adj[(J,I,m,k)]."""
        out = {}
        for (I, J, m, n), co in c.items():
            for k in range(n + 1):
                d = co
                for _ in range(n - k):
                    d = self.Dr(d)
                key = (J, I, m, k)
                out[key] = out.get(key, 0) + (-1)**(m + n)*sp.binomial(n, k)*d
        return out

    def selfadjoint(self, c):
        adj = self.adjoint(c)
        bad = []
        for key in sorted(set(adj) | set(c)):
            dif = tidy(adj.get(key, 0) - c.get(key, 0))
            if dif != 0:
                bad.append((key, dif))
        return bad

    def lagrangian(self, c, drop=None):
        NI, Dr = self.NI, self.Dr
        g = lambda I, J, m, n: c.get((I, J, m, n), 0)
        M = {k: sp.zeros(NI) for k in (('t', 't'), ('t', 'r'), ('r', 'r'))}
        Nt, Nr, C = sp.zeros(NI), sp.zeros(NI), sp.zeros(NI)
        for I in range(NI):
            for J in range(NI):
                M[('t', 't')][I, J] = g(I, J, 2, 0)
                M[('r', 'r')][I, J] = g(I, J, 0, 2)
                M[('t', 'r')][I, J] = g(I, J, 1, 1)/2
                Nt[I, J] = tidy(g(I, J, 1, 0) - Dr(g(I, J, 1, 1)/2))
                Nr[I, J] = tidy(g(I, J, 0, 1) - Dr(g(I, J, 0, 2)))
                C[I, J] = g(I, J, 0, 0)
        if drop is not None:
            i, j = drop
            for X in (M[('t', 't')], M[('t', 'r')], M[('r', 'r')], Nt, Nr, C):
                X[i, j] = 0
                X[j, i] = 0
        return M, Nt, Nr, C

    def vec(self, m, n):
        return sp.Matrix([self.JET[(i, m, n)] for i in range(self.NI)])

    def current(self, M, Nt, Nr, C):
        u, ut, ur = self.vec(0, 0), self.vec(1, 0), self.vec(0, 1)
        Mtt, Mtr, Mrr = M[('t', 't')], M[('t', 'r')], M[('r', 'r')]
        e = (-(ut.T*Mtt*ut)/2 + (ur.T*Mrr*ur)/2 - (u.T*Nr*ur)/2 - (u.T*C*u)/2)[0]
        j = (-(ut.T*Mtr*ut) - (ur.T*Mrr*ut) + (u.T*Nr*ut)/2)[0]
        return e, j

    def total_dt(self, expr):
        """d_t of a polynomial in the jets (time-independent coefficients)."""
        out = 0
        for (i, m, n), s in self.JET.items():
            d = sp.diff(expr, s)
            if d != 0:
                out += d*self.JET[(i, m + 1, n)]
        return out

    def total_dr(self, expr):
        out = self.Dr(expr)
        for (i, m, n), s in self.JET.items():
            d = sp.diff(expr, s)
            if d != 0:
                out += d*self.JET[(i, m, n + 1)]
        return out

    def noether_defect(self, c, e, j):
        """d_t e + d_r j + u_t.(P u): zero iff e, j are the Noether pair of an L1 whose Euler-Lagrange equation is P u."""
        JET, NI = self.JET, self.NI
        Pu = [sum(c.get((I, J, m, n), 0)*JET[(J, m, n)] for J in range(NI) for (m, n) in ORD) for I in range(NI)]
        ex = sp.expand(self.total_dt(e) + self.total_dr(j) + sum(JET[(I, 1, 0)]*Pu[I] for I in range(NI)))
        if ex == 0:
            return []
        syms = [s for s in JET.values() if ex.has(s)]
        bad = []
        for mon, co in sp.Poly(ex, *syms).terms():
            cc = tidy(co)
            if cc != 0:
                bad.append((mon, cc))
        return bad

    def quad_matrix(self, expr):
        xs = [self.JET[(i, 0, 0)] for i in range(self.NI)] + [self.JET[(i, 1, 0)] for i in range(self.NI)] + \
             [self.JET[(i, 0, 1)] for i in range(self.NI)]
        return (sp.hessian(expr, xs)/2).applyfunc(tidy), [str(x) for x in xs]

    def analyze(self, rows, bg, drop=None, label=''):
        """Every check of stage B; returns (ok, E, J, xs, c)."""
        ok = True
        c = self.coefficients(rows, bg)
        print('%scoefficients: %d nonzero  %.0fs' % (label, len(c), time.time() - T0), flush=True)
        bad = self.selfadjoint(c)
        print('%sP = P^+ : %s  (%d mismatches)  %.0fs' % (label, 'YES' if not bad else 'NO', len(bad), time.time() - T0), flush=True)
        for key, dif in bad[:6]:
            print('   mismatch', key, str(dif)[:120])
        ok &= not bad
        M, Nt, Nr, C = self.lagrangian(c, drop)
        NI = self.NI
        asym = [(I, J) for I in range(NI) for J in range(I + 1) if tidy(Nt[I, J] + Nt[J, I]) != 0 or tidy(Nr[I, J] + Nr[J, I]) != 0]
        print('%sN^t, N^r antisymmetric: %s' % (label, 'YES' if not asym else 'NO %s' % asym[:6]), flush=True)
        e, j = self.current(M, Nt, Nr, C)
        bad = self.noether_defect(c, e, j)
        print('%sNoether identity d_t e + d_r j + u_t.(P u) = 0 exactly: %s  (%d nonzero jet products)  %.0fs'
              % (label, 'YES' if not bad else 'NO', len(bad), time.time() - T0), flush=True)
        for mon, co in bad[:4]:
            print('   residual', mon, str(co)[:100])
        ok &= not bad
        E, xs = self.quad_matrix(e)
        Jm, _ = self.quad_matrix(j)
        return ok, E, Jm, xs, c


def polar_system():
    """The polar perturbation of the phantom star: the System, the background substitution and the symbols of E, J."""
    import lincommon as lc
    t, r, nu0, lam0, p0 = lc.t, lc.r, lc.nu0, lc.lam0, lc.p0
    a, b, P0, P1 = sp.symbols('a b P0 P1', positive=True)
    sub = {sp.diff(p0, r): P1}
    rep = lambda z: sp.sympify(z).xreplace(sub).xreplace({nu0: 2*sp.log(a), lam0: 2*sp.log(b), p0: P0})
    DN, DL, DDP = rep(lc.dnu0), rep(lc.dlam0), rep(lc.ddp0)

    def Dr(c):
        return sp.diff(c, r) + sp.diff(c, a)*a*DN/2 + sp.diff(c, b)*b*DL/2 + sp.diff(c, P0)*P1 + sp.diff(c, P1)*DDP

    sysm = System(('H0', 'H1', 'H2', 'K', 'F', 'G'), Dr, t, r)
    bg = {sp.diff(p0, r): P1, nu0: 2*sp.log(a), lam0: 2*sp.log(b), p0: P0}
    syms = dict(r=r, a=a, b=b, P0=P0, P1=P1, w=lc.w, eps=lc.eps, LAM=lc.LAM, MU=lc.MU, LL=lc.LL)
    return sysm, bg, syms


def main(argv):
    arg = dict(x[2:].partition('=')[::2] for x in argv if x.startswith('--'))
    mut = arg.get('mutate') or None
    if mut not in (None, 'drop_H0F'):
        raise SystemExit('unknown mutation %s' % mut)
    el = pickle.load(open(arg['rows'], 'rb'))['el']
    sysm, bg, syms = polar_system()
    ok, E, Jm, xs, c = sysm.analyze(el, bg, drop=(0, 4) if mut else None)
    if 'out' in arg:
        with open(arg['out'], 'wb') as fh:
            pickle.dump(dict(E=E, J=Jm, xs=xs, mut=mut, c=c, names=sysm.names, syms=syms), fh)
        print('wrote', arg['out'], flush=True)
    print('RESULT %s mutation=%s' % ('PASS' if ok else 'FAIL', mut), flush=True)
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
