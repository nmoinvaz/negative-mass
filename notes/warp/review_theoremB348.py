#!/usr/bin/env python3
"""Independent review of #348's Theorem B' and of the leading terms of O+- (issue #573).

Own code throughout; imports nothing from this repository. It shares with theoremB_deriv348.py only:
  - the typed theta-form A0 + nu^2 A1 + nu^4 A2 of conical_limit.md section 1, used as a comparison target
    for N, which is built here from an own Ricci tensor (check ricci);
  - sympy and mpmath;
  - the hypotheses of #168 Theorem A (the numbers 58, 50, 1.14, 9/4 and 1/1000 are copied from its statement).
Checks (each can fail; --mutate=NAME runs one control):
  ricci     own 4D Ricci tensor of ds^2 = -dt^2 + (dx + F(x/rho) dt)^2 + drho^2 + rho^2 dphi^2, frame block R3,
            R(e_phi, .) = 0, N = 8 det(rho^2 R3) equals the typed theta-form
  series    own staged series solver: symbolic through nu^6, exact rationals through nu^8 at four pairs,
            N(F^(8)) = O(nu^16) with log degree 4, odd coefficients zero, a_{2,0} from the edge polynomial
  reduce    rho-hat = N/(sigma^4 G^4), its sigma = 0 form, rho-hat_e, the splits of rho-hat_y and rho-hat_g2,
            e* to first order, eq (1)-(3) of the note on the series (with the residual term), the algebra of (4),
            the sigma coefficient of zeta-tilde (Lemma 1's slope in C)
  lemmas    Lemma 2 (integral) and Lemma 3 (sup) against quadrature and grids
  omega     rho^3 O+- = sigma (A +- sqrt(c) b): denominators, parity, c(J0, 0) = 1/4, Omega(J0, 0) = 0;
            route A: the nu^4 coefficient from the m = 2 jets (a_{4,1} = B free: 16(B - 5F^3 - 7F), 64F);
            the sensitivities of O+- to the four jets, which give the least m that works
  routeB    route B: rho^3 O+- = sigma^2 Xi+-(G, y, e1, sigma) with the note's Xi+-(G, y, e1, 0), and
            Xi(G, 4, e1, 0) = -64 G^3, 64 G; the same through a series in zeta = sigma z (no z at nu^4)
  numeric   own 45-digit integration of N = 0 (huge root); e_m(eta) for F, p, q, theta q, m = 1, 2, 3
  edge      two own integrations at the boundary of Theorem A's class (|zeta0| = 1/4) against own M_m(X)
  constants own interval/rational code for M_m(X) of the note's section 3 at (F_inf, C, eta0) = (1, 0, 45),
            compared with the note's section 4, and tested against the integrated solutions
Usage: review_theoremB348.py [--only=a,b] [--mutate=NAME] [--no-controls] [--controls-only]   (exit 1 if a check fails or a control
does not fire on its target).
"""
import itertools
import math
import os
import random
import sys
import time
from fractions import Fraction

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.rings import ring

OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
RESULTS = []

# name: (target checks, what the control changes)
MUTATIONS = {
    "ricci-y": (["ricci"], "the frame block entry Y gets the sign of u u_x_rho/2 - u_x u_rho"),
    "a20": (["series"], "the series starts from a_{2,0} = -F instead of -2F"),
    "a41": (["omega"], "route A uses a_{4,1} = F(F^2 + 8)"),
    "rho-sub": (["reduce"], "rho-hat built with q = sigma G (e + y^2)/2"),
    "lemma2-den": (["lemmas", "constants"], "Lemma 2 divides by 2k + 40 in place of 2(k - 1) - j/(1 + t0)"),
    "e1-drop": (["routeB"], "route B takes e* = 0 (drops the first-order term of e*)"),
    "xi-sign": (["routeB"], "the typed Xi+ has the sign of its first term flipped"),
    "sens-m": (["omega"], "the least-m rule is applied with errors of order nu^(2m+1)"),
    "num-c": (["numeric"], "the comparison series uses C + 1/10"),
    "const-cy": (["constants"], "the c_y term of Delta_k is dropped (a smaller bound)"),
    "const-lt": (["constants"], "the truncation term of M_m uses the weight W(m, m) in place of W(m+1, m)"),
    "edge-c": (["edge"], "the comparison series for the boundary solutions uses C + 1/10"),
}


def wanted(name):
    if ONLY is not None and name not in ONLY:
        return False
    return True


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------
# typed comparison target (conical_limit.md section 1)
G, p, q, nu = sp.symbols("G p q nu")


def typed_N():
    A0 = p**2 * (p**2 - q) * (p**2 + q)
    A1 = G**2 * p**2 * q**2 + 4 * G * p**4 * q - 2 * G * q**3 + 4 * p**6 - 3 * p**2 * q**2
    A2 = 2 * (G * (q - p) + p**2) * (G**2 * q**2 + 2 * G * p**3 + 2 * G * p**2 * q + 2 * p**4 - q**2)
    return sp.expand(A0 + nu**2 * A1 + nu**4 * A2)


# --------------------------------------------------------------------------------------------------------------
# check ricci
_BLOCK = {}


def own_block():
    """frame block rho^2 R3 in theta variables (G, p, q, nu), from the 4D Ricci tensor"""
    if "B" in _BLOCK:
        return _BLOCK["B"], _BLOCK["R"]
    t, x, rho, phi = sp.symbols("t x rho phi", positive=True)
    u = sp.Function("u")(x, rho)
    X = [t, x, rho, phi]
    g = sp.Matrix([[-1 + u**2, u, 0, 0], [u, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, rho**2]])
    gi = sp.simplify(g.inv())

    def Gam(a, b, c):
        return sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                   for d in range(4)) / 2

    Ga = [[[sp.simplify(Gam(a, b, c)) for c in range(4)] for b in range(4)] for a in range(4)]

    def Ric(b, c):
        r = 0
        for a in range(4):
            r += sp.diff(Ga[a][b][c], X[a]) - sp.diff(Ga[a][b][a], X[c])
            for d in range(4):
                r += Ga[a][a][d] * Ga[d][b][c] - Ga[a][c][d] * Ga[d][b][a]
        return sp.simplify(r)

    Rm = sp.Matrix(4, 4, lambda i, j: Ric(i, j))
    e = [sp.Matrix([1, -u, 0, 0]), sp.Matrix([0, 1, 0, 0]), sp.Matrix([0, 0, 1, 0])]
    R3 = sp.Matrix(3, 3, lambda a, b: sp.simplify((e[a].T * Rm * e[b])[0]))
    if mut("ricci-y"):
        ux, ur, uxr = sp.diff(u, x), sp.diff(u, rho), sp.diff(u, x, rho)
        R3[1, 2] = R3[2, 1] = u * uxr / 2 - ux * ur
    F0, F1, F2 = sp.symbols("F0 F1 F2")
    rep2 = {sp.Derivative(u, (x, 2)): F2 / rho**2, sp.Derivative(u, x, rho): -F1 / rho**2 - x * F2 / rho**3,
            sp.Derivative(u, (rho, 2)): 2 * x * F1 / rho**3 + x**2 * F2 / rho**4}
    rep1 = {sp.Derivative(u, x): F1 / rho, sp.Derivative(u, rho): -x * F1 / rho**2}
    eta = sp.Symbol("eta", positive=True)

    def sub(e_):
        return sp.simplify(e_.subs(rep2).subs(rep1).subs(u, F0).subs(x, eta * rho) * rho**2)

    B = R3.applyfunc(sub)
    Bt = B.applyfunc(lambda e_: sp.simplify(e_.subs({F0: G, F1: nu * p, F2: nu**2 * (q - p)}).subs(eta, 1 / nu)))
    _BLOCK["B"], _BLOCK["R"] = Bt, Rm
    return Bt, Rm


def check_ricci():
    Bt, Rm = own_block()
    ephi = all(sp.simplify(Rm[3, j]) == 0 for j in range(4))
    N = sp.expand(8 * Bt.det())
    diff = sp.expand(N - typed_N())
    # entries as in det_classify.md Setup, static u: P = -u u_xx - u_x^2, h = u_rho^2/2 ... (theta form below)
    h_ok = sp.simplify(Bt[2, 2] - p**2 / 2) == 0
    Q_ok = sp.simplify(Bt[0, 1] + q / 2) == 0
    Nm = N.subs({G: -G, p: -p, q: -q}, simultaneous=True)
    sym = sp.expand(Nm - N) == 0
    Nn_ = N.subs(nu, -nu)
    par = sp.expand(Nn_ - N) == 0
    check("ricci", ephi and diff == 0 and h_ok and Q_ok and sym and par,
          f"R(e_phi, .) = 0: {ephi}; h = p^2/2: {h_ok}; Q = -q/2: {Q_ok}; 8 det(rho^2 R3) - typed theta-form = {diff}; "
          f"N(-G, -p, -q) = N {sym}; N even in nu {par}")


# --------------------------------------------------------------------------------------------------------------
# staged series solver, own: generic over the coefficient domain
Fs_, Cs_ = sp.symbols("Fi C")


class SerRing:
    def __init__(self, dom):
        self.K = dom
        self.R, self.nu, self.T = ring("nu,T", dom)

    def theta(self, f):
        return -self.nu * f.diff(self.nu) + f.diff(self.T)

    def trunc(self, f, n):
        return self.R.from_dict({m: c for m, c in f.terms() if m[0] <= n})

    def Nof(self, Fv, nmax):
        Gg = Fv
        pp = self.theta(Gg)
        qq = self.theta(pp)
        n2 = self.nu**2
        A0 = pp**2 * (pp**2 - qq) * (pp**2 + qq)
        A1 = Gg**2 * pp**2 * qq**2 + 4 * Gg * pp**4 * qq - 2 * Gg * qq**3 + 4 * pp**6 - 3 * pp**2 * qq**2
        A2 = 2 * (Gg * (qq - pp) + pp**2) * (Gg**2 * qq**2 + 2 * Gg * pp**3 + 2 * Gg * pp**2 * qq + 2 * pp**4 - qq**2)
        return self.trunc(A0 + n2 * A1 + n2**2 * A2, nmax)

    def coef(self, f, n, j):
        if (n, j) == (0, 0):
            return f.coeff(1)
        return f.coeff(self.nu**n * self.T**j)

    def build(self, a, Fv):
        f = self.R(Fv)
        for (n, j), v in a.items():
            f += v * self.nu**n * self.T**j
        return f

    def solve(self, Fv, Cv, Kmax, a2=None, verbose=False):
        """stages k = 3..Kmax with a_{2,0} = a2 (default -2F) and a_{4,0} = C; unknowns a_{k,j}, j <= k/2 + 1"""
        K = self.K
        a = {(2, 0): (-2 * Fv if a2 is None else a2), (4, 0): Cv}
        info = {}
        for k in range(3, Kmax + 1):
            J = k // 2 + 1
            unk = [(k, j) for j in range(J + 1) if not (k == 4 and j == 0)]
            base = dict(a)
            for u_ in unk:
                base[u_] = K.zero
            N0 = self.Nof(self.build(base, Fv), k + 6)
            for n in range(0, k + 6):
                for j in range(0, J + 6):
                    if self.coef(N0, n, j) != K.zero:
                        info["low"] = (k, n, j)
            r0 = [self.coef(N0, k + 6, j) for j in range(J + 2)]
            rows = []
            for u_ in unk:
                b2 = dict(base)
                b2[u_] = K.one
                N1 = self.Nof(self.build(b2, Fv), k + 6)
                rows.append([self.coef(N1, k + 6, j) - r0[j] for j in range(J + 2)])
            Ms = sp.Matrix([[K.to_sympy(rows[i][j]) for i in range(len(unk))] for j in range(J + 2)])
            rs = sp.Matrix([K.to_sympy(-r0[j]) for j in range(J + 2)])
            syms = sp.symbols("s0:%d" % len(unk))
            sol = sp.linsolve((Ms, rs), *syms)
            info[("rank", k)] = (Ms.rank(), len(unk), bool(sol))
            s = list(sol)[0] if sol else [0] * len(unk)
            for u_, v in zip(unk, s):
                a[u_] = K.from_sympy(sp.factor(v))
        return a, info


_SER = {}


def series_at(Fv, Cv, Kmax, a2=None):
    """exact rational series through nu^Kmax at rational (F, C); returns dict (n, j) -> Fraction, the F^(Kmax)"""
    key = (Fv, Cv, Kmax, a2)
    if key not in _SER:
        S = SerRing(QQ)
        a, info = S.solve(QQ.convert(Fv), QQ.convert(Cv), Kmax,
                          None if a2 is None else QQ.convert(a2))
        _SER[key] = ({k: Fraction(int(v.numerator), int(v.denominator)) for k, v in a.items()}, info, S, a)
    return _SER[key]


def check_series():
    t0 = time.time()
    # symbolic through nu^6
    S = SerRing(QQ.frac_field(Fs_, Cs_))
    Kd = S.K
    Fv, Cv = Kd.convert(Fs_), Kd.convert(Cs_)
    a, info = S.solve(Fv, Cv, 6, a2=(-Fv if mut("a20") else None))
    sy = {k: sp.factor(Kd.to_sympy(v)) for k, v in a.items()}
    F_, C_ = Fs_, Cs_
    ok_low = "low" not in info
    ok_a41 = sp.simplify(sy[(4, 1)] - F_ * (F_**2 + 7)) == 0
    ok_odd = all(sy[k] == 0 for k in sy if k[0] % 2 == 1)
    ok_rank = all(info[("rank", k)][0] == info[("rank", k)][1] and info[("rank", k)][2] for k in range(3, 7))
    a60 = sp.simplify(sy[(6, 0)] + (144 * C_**2 + 48 * C_ * F_**3 - 384 * C_ * F_ + 107 * F_**6 - 134 * F_**4
                                      + 587 * F_**2) / (216 * F_))
    a62 = sp.simplify(sy[(6, 2)] + 2 * F_ * (F_**2 + 7)**2 / 3)
    ok_sym = all(sp.simplify(v.subs({F_: -F_, C_: -C_}, simultaneous=True) + v) == 0 for k, v in sy.items() if k[0] > 0)
    # edge polynomial at nu^8: F = F_inf + c nu^2 -> -64 c^3 (c + 2 F) (own computation)
    c = sp.Symbol("c")
    Ns = sp.expand(typed_N().subs({G: Fs_, p: -2 * c * nu**2, q: 4 * c * nu**2}))
    edge = sp.factor(sp.expand(Ns).coeff(nu, 8))
    ok_edge = sp.simplify(edge + 64 * c**3 * (c + 2 * Fs_)) == 0
    # exact rationals through nu^8 at four pairs, residual order of N(F^(8))
    res = []
    for (Fv_, Cv_) in ((Fraction(1), Fraction(0)), (Fraction(1), Fraction(-2)), (Fraction(1, 3), Fraction(-1)),
                       (Fraction(2), Fraction(1, 2))):
        a8, inf8, S8, a8r = series_at(Fv_, Cv_, 8, None if not mut("a20") else -Fv_)
        Fser = S8.build({k: S8.K.convert(v) for k, v in a8.items() if k != (0, 0)}, S8.K.convert(Fv_))
        Nf = S8.Nof(Fser, 40)
        terms = [(m, c_) for m, c_ in Nf.terms() if c_ != 0]
        nmin = min(m[0] for m, _ in terms) if terms else None
        jmax = max(m[1] for m, _ in terms if m[0] == nmin) if terms else None
        odd = all(v == 0 for k, v in a8.items() if k[0] % 2 == 1)
        a43 = a8[(4, 1)] == Fv_ * (Fv_**2 + 7)
        logdeg = all(j <= n // 2 - 1 for (n, j), v in a8.items() if v != 0 and n >= 2) and \
            a8[(8, 3)] == Fv_ * (Fv_**2 + 7)**3 / 2 and a8[(8, 4)] == 0
        res.append((nmin == 16 and jmax == 4 and "low" not in inf8 and odd and a43 and logdeg, nmin, jmax))
    typed_ok = True
    for (Fv_, Cv_) in ((Fraction(1), Fraction(0)), (Fraction(1), Fraction(-2)), (Fraction(1, 3), Fraction(-1)),
                       (Fraction(2), Fraction(1, 2))):
        a8, _, _, _ = series_at(Fv_, Cv_, 8, None if not mut("a20") else -Fv_)
        for k, v in TYPED_A.items():
            val = sp.sympify(v).subs({Fs_: sp.Rational(Fv_.numerator, Fv_.denominator),
                                      Cs_: sp.Rational(Cv_.numerator, Cv_.denominator)})
            if sp.Rational(a8[k].numerator, a8[k].denominator) != val:
                typed_ok = False
    check("series", typed_ok and ok_low and ok_a41 and ok_odd and ok_rank and a60 == 0 and a62 == 0 and ok_edge and ok_sym
          and all(r[0] for r in res),
          f"stages 3..6 symbolic: no residue below nu^(k+6) {ok_low}, a41 = F(F^2+7) {ok_a41}, odd zero {ok_odd}, "
          f"overdetermined stage systems consistent with full rank {ok_rank}; a_{{6,0}}, a_{{6,2}} equal #159's "
          f"typed values {a60 == 0 and a62 == 0}; the table of a_{{6,j}}, a_{{8,j}} used by `numeric` and `edge` equals the solver's at the 4 pairs {typed_ok}; edge polynomial -64c^3(c + 2F) {ok_edge}; every a_{{n,j}}(-F, -C) = -a_{{n,j}}(F, C) (the F -> -F reduction) {ok_sym}; N(F^(8)) at 4 pairs: "
          f"first term nu^{[r[1] for r in res]} with log degree {[r[2] for r in res]}; at each pair the coefficients obey "
          f"j <= n/2 - 1, a_{{8,3}} = F(F^2+7)^3/2, a_{{8,4}} = 0 (so the nu^(2m+2) terms have log degree <= m) "
          f"({time.time() - t0:.0f} s)")
    return sy


# --------------------------------------------------------------------------------------------------------------
# check reduce
sig, y, e, g2 = sp.symbols("sigma y e g2")


def rhohat():
    qq = sig * sp.sqrt(g2) * ((e + y**2) if mut("rho-sub") else (e - y**2)) / 2
    pp = sig * sp.sqrt(g2) * y
    N = typed_N().subs({G: sp.sqrt(g2), p: pp, q: qq}).subs(nu, sp.sqrt(sig))
    return sp.expand(sp.cancel(sp.expand(N) / (sig**4 * g2**2)))


def check_reduce():
    rho = rhohat()
    P = sp.Poly(rho, y, e, sig, g2)
    deg_s = sp.degree(rho, sig)
    r0 = sp.factor(rho.subs(sig, 0))
    ok0 = sp.simplify(r0 + e * (y**2 - e)**2 / 4) == 0
    re_ = sp.diff(rho, e)
    ok_re = sp.simplify(re_.subs({e: 0, sig: 0}) + y**4 / 4) == 0 and re_.subs({y: 4, e: 0, sig: 0}) == -64
    pi_y = sp.cancel((sp.diff(rho, y) + e * y * (y**2 - e)) / sig)
    pi_g = sp.cancel(sp.diff(rho, g2) / sig)
    ok_split = all(sp.denom(sp.together(x_)).is_number for x_ in (pi_y, pi_g))
    # e* to first order
    e1 = sp.Symbol("e1")
    r1 = sp.expand(rho.subs(e, e1 * sig)).coeff(sig, 1)
    e1v = sp.solve(r1, e1)[0]
    ok_e1 = sp.simplify(e1v + 2 * y * (g2 + y - 1)) == 0 and sp.simplify(e1v.subs(y, 4) + 8 * (g2 + 3)) == 0
    # (1), (2), (3) on the polynomial series with residual: exact rational check at random (sigma, t) points
    a8, inf8, S8, _ = series_at(Fraction(1), Fraction(0), 8, None)
    s_, t_ = sp.symbols("s t")
    Gt = sp.Integer(1) + sum(sp.Rational(v.numerator, v.denominator) * s_**(n // 2) * t_**j
                             for (n, j), v in a8.items() if (n, j) != (0, 0))

    def th(f):
        return sp.expand(-2 * s_ * sp.diff(f, s_) + sp.diff(f, t_))
    rt = sp.cancel(th(Gt) / s_)
    st = sp.cancel(th(th(Gt)) / s_)
    yt = rt / Gt
    et = (rt**2 + 2 * Gt * st) / Gt**2
    Rpoly = sp.expand(typed_N().subs({G: Gt, p: s_ * rt, q: s_ * st}).subs(nu, sp.sqrt(s_)) / s_**4)
    epshat = sp.cancel(Rpoly / Gt**4)
    rho_f = sp.lambdify((y, e, sig, g2), rho, "sympy")
    rhoe = sp.diff(rho, e)
    rhoy = sp.diff(rho, y)
    rhog = sp.diff(rho, g2)
    rhos = sp.diff(rho, sig)
    Yf = 2 * y - y**2 / 2 - sig * y**2 + e / 2
    Psi = -(rhoy * Yf + 2 * sig * y * g2 * rhog - 2 * sig * rhos) / rhoe
    S1 = (sig * y * (e - y**2) + Psi - 2 * y * Yf - 2 * (e - y**2)) / 2
    rnd = random.Random(5)
    ok1 = ok2 = ok3 = ok4 = True
    for _ in range(4):
        sv = sp.Rational(rnd.randint(1, 9), 1000)
        tv = sp.Rational(rnd.randint(30, 60), 10)
        sub = {s_: sv, t_: tv}
        vals = {y: yt.subs(sub), e: et.subs(sub), sig: sv, g2: (Gt**2).subs(sub)}
        # rho-hat(tilde) = eps-hat
        ok1 &= sp.simplify(rho.subs(vals) - epshat.subs(sub)) == 0
        # (1): y' = Y(y, e, sigma) on the series (tilde y' by d/dt)
        ok2 &= sp.simplify(th(yt).subs(sub) - Yf.subs(vals)) == 0
        # e' = Psi + eps'/rho_e
        ok3 &= sp.simplify(th(et).subs(sub) - (Psi.subs(vals) + th(epshat).subs(sub) / rhoe.subs(vals))) == 0
        # theta q / sigma = G S1 + G eps'/(2 rho_e)
        thq = sp.cancel(th(th(th(Gt)))) / sv
        ok4 &= sp.simplify(thq.subs(sub) - (Gt.subs(sub) * S1.subs(vals)
                                            + Gt.subs(sub) * th(epshat).subs(sub) / (2 * rhoe.subs(vals)))) == 0
    # (4): z' = Y(y,e) - Y(y~,e~) = -2 z + kappa z + d/2
    yv, ev, yt_, et_ = sp.symbols("yv ev yt_ et_")
    Yg = lambda yy, ee: 2 * yy - yy**2 / 2 - sig * yy**2 + ee / 2
    z_, d_ = yv - yt_, ev - et_
    kap = -((yv - 4) + (yt_ - 4)) / 2 - sig * (yv + yt_)
    ok_err4 = sp.expand(Yg(yv, ev) - Yg(yt_, et_) - (-2 * z_ + kap * z_ + d_ / 2)) == 0
    # sigma coefficient of zeta~ for the series at symbolic (F, C): F^2 + 15 - 4C/F  (Lemma 1's slope)
    Fv = sp.Symbol("F")
    Cv = sp.Symbol("C")
    sy = {(2, 0): -2 * Fv, (4, 0): Cv, (4, 1): Fv * (Fv**2 + 7),
          (6, 0): -(144 * Cv**2 + 48 * Cv * Fv**3 - 384 * Cv * Fv + 107 * Fv**6 - 134 * Fv**4 + 587 * Fv**2) / (216 * Fv)}
    Gs = Fv + sum(v * s_**(n // 2) * t_**j for (n, j), v in sy.items())
    zeta_t = sp.series(sp.cancel(th(Gs) / s_) / Gs - 4, s_, 0, 2).removeO()
    zcoef = sp.simplify(sp.expand(zeta_t).coeff(s_, 1) - (-4 * (Fv**2 + 7) * t_ + Fv**2 + 15 - 4 * Cv / Fv))
    ok_zeta = zcoef == 0
    check("reduce", deg_s == 4 and ok0 and ok_re and ok_split and ok_e1 and ok1 and ok2 and ok3 and ok4
          and ok_err4 and ok_zeta,
          f"rho-hat degree {deg_s} in sigma, sigma = 0 form -e(y^2-e)^2/4 {ok0}, rho-hat_e = -y^4/4 (-64 at base) "
          f"{ok_re}, polynomial pi_y, pi_g {ok_split}, e1 = -2y(g2+y-1), -8(g2+3) at y = 4 {ok_e1}; on the series at "
          f"4 exact points: rho-hat(X~) = eps-hat {ok1}, (1) {ok2}, e~' = Psi + eps'/rho_e {ok3}, "
          f"theta q~/sigma = G S1 + G eps'/(2 rho_e) {ok4}; algebra of (4) {ok_err4}; zeta~ sigma coefficient "
          f"F^2 + 15 - 4C/F, sigma t coefficient -4(F^2+7) {ok_zeta}")


# --------------------------------------------------------------------------------------------------------------
# check lemmas (own quadrature / grids)
mp.mp.dps = 30


def lemma2_den(k, j, t0):
    if mut("lemma2-den"):
        return 2 * k + 40
    return 2 * (k - 1) - mp.mpf(j) / (1 + t0)


def check_lemmas():
    bad = []
    worst = []
    for (k, j, t0) in [(2, 1, 3.8), (3, 3, 3.8), (5, 4, 3.8), (2, 2, 1.0), (4, 4, 3.5), (2, 0, 0.0)]:
        t0 = mp.mpf(t0)
        if 2 * (k - 1) <= j / (1 + t0):
            continue
        for tt in (t0, t0 + 1, t0 + 5):
            lhs = mp.e**(-2 * tt) * mp.quad(lambda tau: mp.e**(2 * tau) * mp.e**(-2 * k * tau) * (1 + tau)**j, [tt, mp.inf])
            rhs = mp.e**(-2 * k * tt) * (1 + tt)**j / lemma2_den(k, j, t0)
            worst.append(lhs / rhs)
            if lhs > rhs * (1 + mp.mpf(10)**-12):
                bad.append(("L2a", k, j, tt))
            lhs = mp.quad(lambda tau: mp.e**(-2 * k * tau) * (1 + tau)**j, [tt, mp.inf])
            rhs = mp.e**(-2 * k * tt) * (1 + tt)**j / (2 * k - mp.mpf(j) / (1 + t0)) if not mut("lemma2-den") \
                else mp.e**(-2 * k * tt) * (1 + tt)**j / (2 * k + 40)
            if lhs > rhs * (1 + mp.mpf(10)**-12):
                bad.append(("L2b", k, j, tt))
    # Lemma 3: sup_{t >= t0} e^{-2at}(1+t)^b
    def sup3(a, b, t0):
        if b <= 0 or mp.mpf(b) / (2 * a) <= 1 + t0:
            return mp.e**(-2 * a * t0) * (1 + t0)**b
        return mp.e**(2 * a - b) * (mp.mpf(b) / (2 * a))**b
    for (a, b, t0) in [(1, 4, 3.8), (1, 8, 0.7), (2, 8, 0.0), (3, 1, 3.8), (1, -2, 1.0), (2, 3, 2.0)]:
        grid = max(mp.e**(-2 * a * tt) * (1 + tt)**b for tt in [mp.mpf(t0) + mp.mpf(i) / 50 for i in range(0, 1500)])
        bnd = sup3(a, b, mp.mpf(t0))
        if grid > bnd * (1 + mp.mpf(10)**-12) or bnd > grid * 1.001 + 1e-30 and b > 0 and mp.mpf(b) / (2 * a) > 1 + t0:
            bad.append(("L3", a, b, t0))
    check("lemmas", not bad, f"Lemma 2 (both integrals) vs quadrature at 18 points, tightest lhs/rhs "
          f"{mp.nstr(max(worst), 4)}; Lemma 3 vs grids at 6 cases; violations: {bad}")


# --------------------------------------------------------------------------------------------------------------
# Laurent series arithmetic for O (own), generic over the coefficient domain
class LaurentFactory:
    def __init__(self, dom, nmax):
        self.K = dom
        self.R, self.nu, self.T = ring("nu,T", dom)
        self.nmax = nmax
        fac = self

        class LS:
            def __init__(s, pol, sh=0):
                if pol == 0:
                    s.p = fac.R.zero
                    s.s = 0
                    return
                m = min(mm[0] for mm in pol.keys())
                if m > 0:
                    pol = fac.R.from_dict({(a_ - m, b_): c_ for (a_, b_), c_ in pol.terms()})
                    sh += m
                lim = fac.nmax - sh
                s.p = fac.R.from_dict({m_: c_ for m_, c_ in pol.terms() if m_[0] <= lim})
                s.s = sh if s.p != 0 else 0

            @staticmethod
            def lift(o):
                return o if isinstance(o, LS) else LS(fac.R(fac.K.convert(o)), 0)

            def iszero(s):
                return s.p == 0

            def __add__(a, b):
                b = LS.lift(b)
                if a.iszero():
                    return b
                if b.iszero():
                    return a
                sh = min(a.s, b.s)
                return LS(a.p * fac.nu**(a.s - sh) + b.p * fac.nu**(b.s - sh), sh)
            __radd__ = __add__

            def __neg__(a):
                return LS(-a.p, a.s)

            def __sub__(a, b):
                return a + (-LS.lift(b))

            def __rsub__(a, b):
                return LS.lift(b) - a

            def __mul__(a, b):
                b = LS.lift(b)
                if a.iszero() or b.iszero():
                    return LS(fac.R.zero)
                return LS(a.p * b.p, a.s + b.s)
            __rmul__ = __mul__

            def _norm(a):
                m0 = min(mm[0] for mm in a.p.keys())
                lead = fac.R.from_dict({(0, b_): c_ for (a_, b_), c_ in a.p.terms() if a_ == m0})
                assert all(mm[1] == 0 for mm in lead.keys()), "leading coefficient carries ln"
                c0 = lead.coeff(1)
                pn = fac.R.from_dict({m_: c_ / c0 for m_, c_ in a.p.terms()})
                gp = fac.R.from_dict({(a_ - m0, b_): c_ for (a_, b_), c_ in pn.terms()}) - fac.R.one
                return m0, c0, gp

            def inv(a):
                m0, c0, gp = a._norm()
                res = LS(fac.R.one)
                term = LS(fac.R.one)
                mg = LS(-gp, 0)
                for _ in range(fac.nmax + 6):
                    term = term * mg
                    if term.iszero() or term.s > fac.nmax + 8:
                        break
                    res = res + term
                return LS(res.p * (fac.K.one / c0), res.s - (m0 + a.s))

            def sqrt(a, cs):
                m0, c0, gp = a._norm()
                assert (m0 + a.s) % 2 == 0 and fac.K.convert(cs)**2 == c0
                res = LS(fac.R.one)
                term = LS(fac.R.one)
                g_ = LS(gp, 0)
                coef = fac.K.one
                for i in range(1, fac.nmax + 6):
                    coef = coef * (fac.K.convert(sp.Rational(1, 2)) - (i - 1)) / i
                    term = term * g_
                    if term.iszero() or term.s > fac.nmax + 8:
                        break
                    res = res + term * coef
                return LS(res.p * fac.K.convert(cs), res.s + (m0 + a.s) // 2)

            def theta(a):
                if a.iszero():
                    return a
                return LS(-a.s * a.p - fac.nu * a.p.diff(fac.nu) + a.p.diff(fac.T), a.s)

            def order(a):
                if a.iszero():
                    return None
                return min(mm[0] for mm in a.p.keys()) + a.s

            def coeff(a, n):
                if a.iszero():
                    return sp.Integer(0)
                d = {}
                for (m_, b_), c_ in a.p.terms():
                    if m_ + a.s == n:
                        d[b_] = d.get(b_, 0) + fac.K.to_sympy(c_)
                return sum(sp.factor(v) * sp.Symbol("T")**b_ for b_, v in d.items())

        self.LS = LS

    def fromdict(self, d):
        r = self.R.zero
        for (n, j), v in d.items():
            r += self.K.convert(v) * self.nu**n * self.T**j
        return self.LS(r, 0)


class Dual:
    """pair (value, theta-derivative) of Laurent series"""
    def __init__(s, v, dv):
        s.v, s.dv = v, dv

    def __add__(a, b):
        b = Dual.lift(a, b)
        return Dual(a.v + b.v, a.dv + b.dv)
    __radd__ = __add__

    @staticmethod
    def lift(a, o):
        if isinstance(o, Dual):
            return o
        Lz = type(a.v)
        return Dual(Lz.lift(o), Lz.lift(0))

    def __neg__(a):
        return Dual(-a.v, -a.dv)

    def __sub__(a, b):
        return a + (-Dual.lift(a, b))

    def __rsub__(a, b):
        return Dual.lift(a, b) - a

    def __mul__(a, b):
        b = Dual.lift(a, b)
        return Dual(a.v * b.v, a.v * b.dv + a.dv * b.v)
    __rmul__ = __mul__

    def inv(a):
        iv_ = a.v.inv()
        return Dual(iv_, -a.dv * iv_ * iv_)

    def sqrt(a, cs):
        s_ = a.v.sqrt(cs)
        return Dual(s_, a.dv * s_.inv() * sp.Rational(1, 2))


def O_from_jets(fac, Gv, pv, qv, rv, cs=sp.Rational(1, 2)):
    """rho^3 O+- from the jets (G, p, q, theta q) as Laurent series in nu; own derivation: block hats, Schur pivot h,
    k = u_rho (L2 + sg w L1), coordinate components of k, and the curl-type coefficient of dt^dx^drho"""
    LS = fac.LS
    Gd = Dual(Gv, pv)
    pd = Dual(pv, qv)
    qd = Dual(qv, rv)
    nuD = Dual(LS(fac.nu), -LS(fac.nu))
    nu2 = nuD * nuD
    half = sp.Rational(1, 2)
    R01 = -half * qd
    R02 = -half * nuD * qd
    R11 = -Gd * nu2 * (pd - qd) + nu2 * pd * pd - half * pd * pd
    R12 = -half * nuD * (Gd * qd + 2 * pd * pd)
    hd = half * pd * pd
    hi = hd.inv()
    L20 = R02 * hi
    L21 = R12 * hi
    S11 = R11 - R12 * R12 * hi
    S01 = R01 - R02 * R12 * hi
    L10 = S01 * S11.inv()
    w2 = -S11 * hi
    W = w2.sqrt(cs)
    out = {}
    for sg in (1, -1):
        k0 = -pd * (L20 + sg * W * L10)
        k1 = -pd * (L21 + sg * W)
        k2 = -pd
        at = k0 + k1 * Gd
        O = at.v * (nuD.v * k2.dv + k1.dv) - at.dv * (k1.v + nuD.v * k2.v)
        out[sg] = O
    return out, w2


def jets_from_F(fac, Fser):
    pp = Fser.theta()
    qq = pp.theta()
    return Fser, pp, qq, qq.theta()


def check_omega(sy):
    t0 = time.time()
    # (a) the typed hats and structure: Omega = A + sqrt(c) b, denominators, J0 -- own sympy
    Gs_, ps, qs, rs, W = sp.symbols("G p q r W")
    nus = sp.Symbol("nu", positive=True)
    half = sp.Rational(1, 2)

    def th(e_, wd):
        return (sp.diff(e_, Gs_) * ps + sp.diff(e_, ps) * qs + sp.diff(e_, qs) * rs - nus * sp.diff(e_, nus)
                + sp.diff(e_, W) * wd)
    R02 = -half * nus * qs
    R12 = -half * nus * (Gs_ * qs + 2 * ps**2)
    R01 = -half * qs
    R11 = -Gs_ * nus**2 * (ps - qs) + nus**2 * ps**2 - half * ps**2
    h = half * ps**2
    S11 = sp.together(R11 - R12**2 / h)
    S01 = sp.together(R01 - R02 * R12 / h)
    w2 = sp.together(-S11 / h)
    L20, L21, L10 = R02 / h, R12 / h, S01 / S11
    wd = th(w2, 0) / (2 * W)
    rJ, sJ, s1 = sp.symbols("rJ sJ s1")
    sg2 = nus**2
    sub = {ps: sg2 * rJ, qs: sg2 * sJ, rs: sg2 * s1}
    dens = []
    ok_par = ok_zero = True
    Aexp = {}
    cexpr = sp.factor(sp.together((nus**2 * w2).subs(sub)))
    ok_c = sp.simplify(cexpr.subs({rJ: 4 * Gs_, sJ: -8 * Gs_, s1: 16 * Gs_}).subs(nus, 0) - sp.Rational(1, 4)) == 0
    J0 = {rJ: 4 * Gs_, sJ: -8 * Gs_, s1: 16 * Gs_}
    for sg in (1, -1):
        k0 = -ps * (L20 + sg * W * L10)
        k1 = -ps * (L21 + sg * W)
        k2 = -ps
        at = k0 + k1 * Gs_
        O = at * (nus * th(k2, wd) + th(k1, wd)) - th(at, wd) * (k1 + nus * k2)
        num, den = sp.fraction(sp.together(O))

        def split(e_):
            P = sp.Poly(sp.expand(e_), W)
            e0 = e1 = 0
            for (k,), c_ in P.terms():
                if k % 2 == 0:
                    e0 += c_ * w2**(k // 2)
                else:
                    e1 += c_ * w2**(k // 2)
            return e0, e1
        n0, n1 = split(num)
        d0, d1 = split(den)
        Dd = sp.together(d0**2 - w2 * d1**2)
        A = sp.factor(sp.together(((n0 * d0 - w2 * n1 * d1) / Dd).subs(sub) / sg2))
        Bq = sp.factor(sp.together(((n1 * d0 - n0 * d1) / Dd).subs(sub) / sg2 / nus))
        ok_par &= sp.simplify(A.subs(nus, -nus) - A) == 0 and sp.simplify(Bq.subs(nus, -nus) - Bq) == 0
        a0 = sp.simplify(A.subs(J0).subs(nus, 0))
        b0 = sp.simplify(Bq.subs(J0).subs(nus, 0))
        ok_zero &= a0 == 0 and b0 == 0
        dens.append((sp.factor(sp.fraction(A)[1].subs(nus, 0)), sp.factor(sp.fraction(Bq)[1].subs(nus, 0)),
                     sp.factor(sp.fraction(cexpr)[1].subs(nus, 0))))
    den_ok = (sp.simplify(dens[0][0] / (rJ * Gs_**2 * sJ**2)) != 0 and
              sp.simplify(dens[0][1] - Gs_**4 * sJ**4) == 0 and dens[0][2] == rJ**4)
    den_ok = den_ok and dens[0][0].subs(J0) != 0 and dens[0][1].subs(J0) != 0 and dens[0][2].subs(J0) != 0
    # (b) route A: the nu^4 coefficient from the jets of the m = 2 series, a_{4,1} = B free
    Kd = QQ.frac_field(Fs_, Cs_, sp.Symbol("B"))
    fac = LaurentFactory(Kd, 12)
    Bs = sp.Symbol("B")
    F_ = Fs_
    a41 = F_ * (F_**2 + 8) if mut("a41") else F_ * (F_**2 + 7)
    d4 = {(0, 0): F_, (2, 0): -2 * F_, (4, 0): Cs_, (4, 1): Bs}
    jets4 = jets_from_F(fac, fac.fromdict(d4))
    O4, _ = O_from_jets(fac, *jets4)
    resA = {sg: sp.factor(O4[sg].coeff(4)) for sg in (1, -1)}
    expA = {1: 16 * (Bs - 5 * F_**3 - 7 * F_), -1: 64 * F_}
    okA = all(sp.simplify(resA[sg] - expA[sg]) == 0 for sg in (1, -1))
    valA = {sg: sp.factor(resA[sg].subs(Bs, a41)) for sg in (1, -1)}
    okA2 = sp.simplify(valA[1] + 64 * F_**3) == 0 and sp.simplify(valA[-1] - 64 * F_) == 0
    # (c) the full series (through nu^6): the nu^4 and nu^6 rows of #172's table, as an own check of the pipeline
    d6 = {(0, 0): F_, (2, 0): -2 * F_, (4, 0): Cs_, (4, 1): F_ * (F_**2 + 7),
          (6, 0): sy[(6, 0)], (6, 1): sy[(6, 1)], (6, 2): sy[(6, 2)]}
    Kd2 = QQ.frac_field(Fs_, Cs_)
    fac2 = LaurentFactory(Kd2, 10)
    O6, _ = O_from_jets(fac2, *jets_from_F(fac2, fac2.fromdict(d6)))
    Tt = sp.Symbol("T")
    row6p = sp.expand(O6[1].coeff(6) - (8 * F_**2 * (28 * Cs_ - 11 * F_**3 - 85 * F_) + 224 * F_**3 * (F_**2 + 7) * Tt))
    row6m = sp.expand(O6[-1].coeff(6) - (-24 * (4 * Cs_ + 3 * F_**3 - 3 * F_) - 96 * F_ * (F_**2 + 7) * Tt))
    ok6 = sp.simplify(row6p) == 0 and sp.simplify(row6m) == 0 and sp.simplify(O6[1].coeff(4) + 64 * F_**3) == 0 \
        and sp.simplify(O6[-1].coeff(4) - 64 * F_) == 0 and O6[1].coeff(5) == 0 and O6[-1].coeff(5) == 0
    # (d) sensitivities: first-order response of rho^3 O to a perturbation nu^N of each jet, at exact (F, C)
    Fv, Cv = Fraction(1), Fraction(0)
    a6, _, S6, _ = series_at(Fv, Cv, 8)
    facn = LaurentFactory(QQ, 18)
    dn = {k: v for k, v in a6.items() if k[0] <= 6}
    dn[(0, 0)] = Fv
    jets = list(jets_from_F(facn, facn.fromdict(dn)))
    base, _ = O_from_jets(facn, *jets)
    Npert = 6
    orders = {}
    for i, name in enumerate(["F", "p", "q", "thq"]):
        j2 = list(jets)
        j2[i] = jets[i] + facn.LS(facn.nu**Npert)
        o2, _ = O_from_jets(facn, *j2)
        for sg in (1, -1):
            df = o2[sg] - base[sg]
            orders[(name, sg)] = None if df.iszero() else df.order() - Npert
    shift = 1 if mut("sens-m") else 0
    # error of the m-th jets is nu^(2m+2) (1+ln)^m; its effect on rho^3 O is of order ord + 2m + 2 and must exceed 4
    mmin = {}
    for sg in (1, -1):
        worst = min(orders[(n_, sg)] for n_ in ("p", "q", "thq", "F"))
        mmin[sg] = next(m for m in range(0, 6) if worst + 2 * m + 2 + shift > 4)
    ok_sens = (orders[("p", 1)] == 0 and orders[("q", 1)] == 0 and orders[("thq", 1)] == 0 and orders[("F", 1)] == 4
               and orders[("p", -1)] == 2 and orders[("q", -1)] == 2 and orders[("thq", -1)] == 2
               and mmin[1] == 2 and mmin[-1] == 1)
    check("omega", ok_par and ok_zero and den_ok and ok_c and okA and okA2 and ok6 and ok_sens,
          f"rho^3 O = sigma(A +- sqrt(c) b~), A and b~ even in nu: {ok_par}; denominators at sigma = 0 "
          f"{[str(d_) for d_ in dens[0]]} nonzero at J0 = (F, 4F, -8F, 16F): {den_ok}; c(J0, 0) = 1/4 {ok_c}; "
          f"A(J0, 0) = b~(J0, 0) = 0 {ok_zero}; route A from the m = 2 jets, B free: O+ = {resA[1]}, O- = {resA[-1]} "
          f"{okA}; with B = F(F^2+{8 if mut('a41') else 7}) = {valA[1]}, {valA[-1]} {okA2}; rows nu^4, nu^6 of #172 "
          f"reproduced from the full series {ok6}; orders of d(rho^3 O)/d(jet) at (1, 0): {orders}; least m: "
          f"O+ {mmin[1]}, O- {mmin[-1]} {ok_sens} ({time.time() - t0:.0f} s)")


# --------------------------------------------------------------------------------------------------------------
# route B
def check_routeB():
    t0 = time.time()
    yv, ev = sp.symbols("yv ev")
    # own rho-hat (not rhohat() so that the rho-sub control does not enter here)
    qq = sig * sp.sqrt(g2) * (ev - yv**2) / 2
    pp = sig * sp.sqrt(g2) * yv
    N = typed_N().subs({G: sp.sqrt(g2), p: pp, q: qq}).subs(nu, sp.sqrt(sig))
    rho = sp.expand(sp.cancel(sp.expand(N) / (sig**4 * g2**2)))
    Kd = QQ.frac_field(Fs_, Cs_, sp.Symbol("e1"))     # Fi = G, C = y, e1
    Gs_, ys, e1s = Fs_, Cs_, sp.Symbol("e1")
    fac = LaurentFactory(Kd, 10)
    LS = fac.LS
    nuL = LS(fac.nu)
    sg_ = nuL * nuL
    # state (G, y, e) as Dual with the exact flow: G' = sigma G y, y' = Y, e' = Psi; e = sigma e1 (e1 a symbol)
    one = LS(fac.R.one)
    Gv = LS(fac.R(Kd.convert(Gs_)))
    yvs = LS(fac.R(Kd.convert(ys)))
    evs = sg_ * LS(fac.R(Kd.convert(e1s)))
    g2v = Gv * Gv
    sigv = sg_

    def poly_eval(expr, vals):
        P = sp.Poly(expr, yv, ev, sig, g2)
        acc = LS(fac.R.zero)
        for (i, j, k, l), c_ in P.terms():
            tt = LS(fac.R(Kd.convert(sp.Rational(c_))))
            for _ in range(i):
                tt = tt * vals[0]
            for _ in range(j):
                tt = tt * vals[1]
            for _ in range(k):
                tt = tt * vals[2]
            for _ in range(l):
                tt = tt * vals[3]
            acc = acc + tt
        return acc
    vals = (yvs, evs, sigv, g2v)
    rho_e = poly_eval(sp.diff(rho, ev), vals)
    rho_y = poly_eval(sp.diff(rho, yv), vals)
    rho_g = poly_eval(sp.diff(rho, g2), vals)
    rho_s = poly_eval(sp.diff(rho, sig), vals)
    Yf = 2 * yvs - yvs * yvs * sp.Rational(1, 2) - sigv * yvs * yvs + evs * sp.Rational(1, 2)
    Psi = -(rho_y * Yf + LS(fac.R(Kd.convert(2))) * sigv * yvs * g2v * rho_g
            - LS(fac.R(Kd.convert(2))) * sigv * rho_s) * rho_e.inv()
    # consistency: rho-hat vanishes only if e solves it; here e = sigma e1 is free, so the Dual below uses Psi from
    # the formula (valid on solutions); the state is then (G, y, e) with their derivatives
    Gd = Dual(Gv, sigv * Gv * yvs)
    yd = Dual(yvs, Yf)
    ed = Dual(evs, Psi)
    sd = Dual(sigv, LS(fac.R(Kd.convert(-2))) * sigv)
    pD = sd * Gd * yd
    qD = sd * Gd * (ed - yd * yd) * sp.Rational(1, 2)
    res, _ = O_from_jets(fac, Gd.v, pD.v, qD.v, qD.dv)
    # Xi = rho^3 O / sigma^2 = nu^-4 rho^3 O
    Xi = {sg: sp.factor(res[sg].coeff(4)) for sg in (1, -1)}
    ok_ord = all(res[sg].order() == 4 and res[sg].coeff(5) == 0 and res[sg].coeff(7) == 0 for sg in (1, -1))
    Gq, yq, e1q = Gs_, ys, e1s
    note_p = -Gq * (Gq**2 * yq**3 - 4 * Gq**2 * yq**2 + 16 * Gq**2 * yq - 3 * e1q * yq + 12 * e1q - 6 * yq**3
                    + 30 * yq**2 - 24 * yq)
    if mut("xi-sign"):
        note_p = -note_p
    note_m = 2 * Gq * yq * (yq + 4)
    ok_p = sp.simplify(Xi[1] - note_p) == 0
    ok_m = sp.simplify(Xi[-1] - note_m) == 0
    at4 = {sg: sp.simplify(Xi[sg].subs(ys, 4)) for sg in (1, -1)}
    ok4 = sp.simplify(at4[1] + 64 * Gq**3) == 0 and sp.simplify(at4[-1] - 64 * Gq) == 0
    dpar = sp.simplify(sp.diff(Xi[1], e1q) - 3 * Gq * (yq - 4)) == 0
    # (b) the same through zeta = sigma z and e* from the first-order solution of rho-hat = 0 (own)
    KB = QQ.frac_field(Fs_, Cs_)       # Fi = G, C = z
    facb = LaurentFactory(KB, 12)
    LSb = facb.LS
    nb = LSb(facb.nu)
    sb = nb * nb
    Gb = LSb(facb.R(KB.convert(Fs_)))
    zb = LSb(facb.R(KB.convert(Cs_)))
    e1sol = -2 * yv * (g2 + yv - 1)
    e2sol = sp.Symbol("e2s")
    # second coefficient from rho-hat (own): solve at order sigma^2 with e = e1 sigma + e2 sigma^2
    e1_, e2_ = sp.symbols("e1_ e2_")
    ser = sp.expand(rho.subs(ev, e1_ * sig + e2_ * sig**2))
    e1_sol = sp.solve(ser.coeff(sig, 1), e1_)[0]
    e2_sol = sp.solve(sp.expand(ser.subs(e1_, e1_sol)).coeff(sig, 2), e2_)[0]
    ok_e2 = sp.simplify(e1_sol - e1sol) == 0
    coefs_full = [e1_sol, e2_sol]
    coefs_mut = [sp.Integer(0), sp.Integer(0)] if mut("e1-drop") else coefs_full

    def poly_evalb(expr, vals_):
        P = sp.Poly(expr, yv, g2)
        acc = LSb(facb.R.zero)
        for (i, l), c_ in P.terms():
            tt = LSb(facb.R(KB.convert(sp.Rational(c_))))
            for _ in range(i):
                tt = tt * vals_[0]
            for _ in range(l):
                tt = tt * vals_[1]
            acc = acc + tt
        return acc

    def ehat_dual(yD_, sD_, GD_, coefs):
        out = Dual(LSb(facb.R.zero), LSb(facb.R.zero))
        g2D = GD_ * GD_
        skD = Dual(LSb(facb.R(KB.one)), LSb(facb.R.zero))
        for k, ck in enumerate(coefs, 1):
            skD = skD * sD_
            num, den = sp.fraction(sp.together(ck))
            def ev_(ex):
                Pp = sp.Poly(ex, yv, g2)
                acc = Dual(LSb(facb.R.zero), LSb(facb.R.zero))
                for (i, l), c_ in Pp.terms():
                    tt = Dual(LSb(facb.R(KB.convert(sp.Rational(c_)))), LSb(facb.R.zero))
                    for _ in range(i):
                        tt = tt * yD_
                    for _ in range(l):
                        tt = tt * g2D
                    acc = acc + tt
                return acc
            val = ev_(num)
            if den != 1:
                val = val * ev_(den).inv()
            out = out + val * skD
        return out
    def zroute(coefs):
        # zeta' needs ehat (values only first); build via two passes
        zeta_v = sb * zb
        y_v = LSb(facb.R(KB.convert(4))) + zeta_v
        z0 = LSb(facb.R.zero)
        Gtmp = Dual(Gb, z0)
        ytmp = Dual(y_v, z0)
        stmp = Dual(sb, z0)
        eh_v = ehat_dual(ytmp, stmp, Gtmp, coefs).v
        fourv = LSb(facb.R(KB.convert(4)))
        zeta_p = (-2) * zeta_v - zeta_v * zeta_v * sp.Rational(1, 2) + eh_v * sp.Rational(1, 2) - sb * (fourv + zeta_v) * (fourv + zeta_v)
        pG = sb * Gb * (fourv + zeta_v)
        GD = Dual(Gb, pG)
        zD = Dual(zeta_v, zeta_p)
        sD = Dual(sb, LSb(facb.R(KB.convert(-2))) * sb)
        yD = zD + 4
        eh = ehat_dual(yD, sD, GD, coefs)
        pD2 = sD * GD * yD
        qD2 = sD * GD * (eh - yD * yD) * sp.Rational(1, 2)
        consist = (pD2.dv - qD2.v).iszero() or (pD2.dv - qD2.v).order() > 12 - 1
        resb, _ = O_from_jets(facb, GD.v, pD2.v, qD2.v, qD2.dv)
        return resb, consist
    resb, consist = zroute(coefs_mut)
    resn, _ = zroute([sp.Integer(0), sp.Integer(0)])
    lead = {sg: sp.factor(resb[sg].coeff(4)) for sg in (1, -1)}
    nz = sp.Symbol("T")
    okz = sp.simplify(lead[1] + 64 * Fs_**3) == 0 and sp.simplify(lead[-1] - 64 * Fs_) == 0
    noe1 = sp.factor(resn[1].coeff(4))
    ok_noe1 = sp.simplify(noe1 + 64 * Fs_**3) != 0 and sp.simplify(resn[-1].coeff(4) - 64 * Fs_) == 0
    sixp = sp.factor(resb[1].coeff(6))
    sixm = sp.factor(resb[-1].coeff(6))
    check("routeB", ok_p and ok_m and ok4 and dpar and okz and ok_e2 and consist and ok_ord and ok_noe1,
          f"rho^3 O = O(nu^4) for generic y, e1, even in nu {ok_ord}; Xi+(G, y, e1, 0) equals the note's polynomial {ok_p}, Xi- = 2Gy(y+4) {ok_m}; at y = 4: {at4[1]}, "
          f"{at4[-1]} {ok4}; d Xi+/d e1 = 3G(y-4) {dpar}; through zeta = sigma z with e* from rho-hat = 0 (own, "
          f"e1 = -2y(g2+y-1) {ok_e2}): nu^4 coefficients {lead[1]}, {lead[-1]} (no z) {okz}; with e* = 0 the nu^4 coefficient of O+ is {noe1} (not -64G^3) and of O- still 64G {ok_noe1}; "
          f"theta p = q holds on that state {consist}; nu^6 coefficients {sixp}, {sixm} ({time.time() - t0:.0f} s)")


# --------------------------------------------------------------------------------------------------------------
# own integration of N = 0 on the huge root
mp.mp.dps = 45
_Npoly = sp.Poly(typed_N(), q)
_cs = [sp.lambdify((G, p, nu), c_, "mpmath") for c_ in _Npoly.all_coeffs()]
_dN = {v: sp.lambdify((G, p, q, nu), sp.diff(typed_N(), v), "mpmath") for v in (G, p, q, nu)}


def huge_root(Gv, pv, nuv):
    c = [f(Gv, pv, nuv) for f in _cs]
    x = -pv**2 / (2 * Gv * nuv**2)
    for _ in range(80):
        fx = ((c[0] * x + c[1]) * x + c[2]) * x + c[3]
        dx = fx / ((3 * c[0] * x + 2 * c[1]) * x + c[2])
        x -= dx
        if abs(dx) <= mp.mpf(10)**(-mp.mp.dps + 4) * abs(x):
            break
    return x


def theta_q(Gv, pv, qv, nuv):
    return -(_dN[G](Gv, pv, qv, nuv) * pv + _dN[p](Gv, pv, qv, nuv) * qv - _dN[nu](Gv, pv, qv, nuv) * nuv) \
        / _dN[q](Gv, pv, qv, nuv)


def rhs(t, yy):
    return [yy[1], huge_root(yy[0], yy[1], mp.e**(-t))]


def series_jets_fn(a, M):
    """lambdified jets (F, p, q, theta q) of the series truncated at nu^M, symbols (Fi, C, nu, T)"""
    nus, Ts = sp.symbols("nu T")
    Fe = Fs_ + sum(v * nus**n * Ts**j for (n, j), v in a.items() if n <= M)

    def thx(f):
        return -nus * sp.diff(f, nus) + sp.diff(f, Ts)
    pe = thx(Fe)
    qe = thx(pe)
    re_ = thx(qe)
    return [sp.lambdify((Fs_, Cs_, nus, Ts), x_, "mpmath") for x_ in (Fe, pe, qe, re_)]


# the series through nu^8 as solved by the own solver (check series compares it with the solver at four pairs)
_F, _C = Fs_, Cs_
TYPED_A = {
    (2, 0): -2 * _F, (4, 0): _C, (4, 1): _F * (_F**2 + 7),
    (6, 0): -(144 * _C**2 + 48 * _C * _F**3 - 384 * _C * _F + 107 * _F**6 - 134 * _F**4 + 587 * _F**2) / (216 * _F),
    (6, 1): -2 * (_F**2 + 7) * (6 * _C + _F**3 - 8 * _F) / 9,
    (6, 2): -2 * _F * (_F**2 + 7)**2 / 3,
    (8, 0): (6912 * _C**3 + 4320 * _C**2 * _F**3 - 41184 * _C**2 * _F + 8424 * _C * _F**6 - 21072 * _C * _F**4
             + 104424 * _C * _F**2 - 1647 * _F**9 + 5893 * _F**7 + 17651 * _F**5 - 78089 * _F**3) / (13824 * _F**2),
    (8, 1): (_F**2 + 7) * (864 * _C**2 + 360 * _C * _F**3 - 3432 * _C * _F + 351 * _F**6 - 878 * _F**4
                            + 4351 * _F**2) / (576 * _F),
    (8, 2): (_F**2 + 7)**2 * (72 * _C + 15 * _F**3 - 143 * _F) / 48,
    (8, 3): _F * (_F**2 + 7)**3 / 2,
}
_JETS = {}


def typed_jets():
    if "J" not in _JETS:
        _JETS["J"] = {M: series_jets_fn(TYPED_A, M) for M in (2, 4, 6, 8)}
    return _JETS["J"]


def fit_solution(G0, z0, eta0, etaf, J):
    """integrate from (G0, zeta0, eta0) to etaf; fit (F_inf, C) with the nu^8 series there; Theorem A's data"""
    sg0 = 1 / mp.mpf(eta0)**2
    p0 = sg0 * G0 * (4 + z0)
    f = mp.odefun(rhs, mp.log(eta0), [G0, p0], tol=mp.mpf(10)**-38, degree=24)
    Tf = mp.log(mp.mpf(etaf))
    nuf = 1 / mp.mpf(etaf)
    Gv, pv = f(Tf)

    def eqs(Fin, Cin):
        return [J[8][0](Fin, Cin, nuf, Tf) - Gv, J[8][1](Fin, Cin, nuf, Tf) - pv]
    Finf, Cc = mp.findroot(eqs, (G0 * mp.mpf("1.001"), mp.mpf(-100)))
    q0 = huge_root(G0, p0, mp.mpf(1) / eta0)
    e0 = ((4 + z0)**2 * G0**2 + 2 * G0 * q0 / sg0) / G0**2
    u0 = sg0 * (1 + G0**2)
    hyp = abs(z0) <= mp.mpf(1) / 4 and u0 <= mp.mpf(1) / 1000 and abs(e0) <= 1 \
        and sg0 * (1 + Finf**2) <= mp.mpf(1) / 1000
    return f, Finf, Cc, hyp, e0, u0


def e_table(f, Finf, Cc, J, etas):
    sup = {}
    for eta in etas:
        nuv = 1 / mp.mpf(eta)
        Tv = mp.log(eta)
        Gv_, pv_ = f(Tv)
        qv_ = huge_root(Gv_, pv_, nuv)
        rv_ = theta_q(Gv_, pv_, qv_, nuv)
        X = [Gv_, pv_, qv_, rv_]
        for m in (1, 2, 3):
            for i in range(4):
                val = abs(X[i] - J[2 * m][i](Finf, Cc, nuv, Tv)) / (nuv**(2 * m + 2) * (1 + Tv)**m)
                sup[(m, i)] = max(sup.get((m, i), 0), val)
    return sup


def check_edge():
    t0 = time.time()
    J = typed_jets()
    rows = []
    ok = True
    for (G0, z0, eta0) in ((mp.mpf("0.9"), -mp.mpf(1) / 4, 45), (mp.mpf(2), mp.mpf(1) / 4, 71)):
        f, Finf, Cc, hyp, e0, u0 = fit_solution(G0, z0, eta0, 3000, J)
        Cuse = Cc + (mp.mpf(1) / 10 if mut("edge-c") else 0)
        sup = e_table(f, Finf, Cuse, J, [eta0, eta0 + 15, 2 * eta0, 4 * eta0, 8 * eta0])
        Fr = Fraction(int(mp.nint(Finf * 10**12)), 10**12)
        Cr = Fraction(int(mp.nint(Cc * 10**9)), 10**9)
        M, _ = constants(Fr, Cr, eta0)
        viol = [(m, i) for m in (1, 2, 3) for i in range(4) if not sup[(m, i)] <= mp.mpf(M[(m, i)].b)]
        slack = min(mp.mpf(M[(m, i)].b) / sup[(m, i)] for m in (1, 2, 3) for i in range(4))
        ok &= hyp and not viol
        rows.append(f"G0 = {mp.nstr(G0, 3)}, zeta0 = {mp.nstr(z0, 3)}, eta0 = {eta0}: u0 = {mp.nstr(u0, 4)}, e0 = "
                    f"{mp.nstr(e0, 4)}, hypotheses {hyp}; F_inf = {mp.nstr(Finf, 12)}, C = {mp.nstr(Cc, 9)}; "
                    f"smallest M_m/sup e_m over the 12 jets = {mp.nstr(slack, 4)}; violations {viol}")
    check("edge", ok, "solutions on the boundary of Theorem A's class (|zeta0| = 1/4), own constants against own "
          "integration, 5 radii each: " + " | ".join(rows) + f" ({time.time() - t0:.0f} s)")


def check_numeric():
    t0 = time.time()
    J = typed_jets()
    # (1) solution from Theorem A-class data at eta0 = 45: G0 = 1, zeta0 = 1/5
    eta0 = 45
    G0 = mp.mpf(1)
    f, Finf, Cc, hyp, e0, u0 = fit_solution(G0, mp.mpf(1) / 5, eta0, 10**4, J)
    Ccomp = Cc + (mp.mpf(1) / 10 if mut("num-c") else 0)
    # (2) e_m(eta) for the four jets
    table = {}
    worst = {}
    etas = [45, 60, 100, 200, 400, 800, 1600]
    for eta in etas:
        nuv = 1 / mp.mpf(eta)
        Tv = mp.log(eta)
        Gv_, pv_ = f(Tv)
        qv_ = huge_root(Gv_, pv_, nuv)
        rv_ = theta_q(Gv_, pv_, qv_, nuv)
        X = [Gv_, pv_, qv_, rv_]
        for m in (1, 2, 3):
            for i in range(4):
                val = abs(X[i] - J[2 * m][i](Finf, Ccomp, nuv, Tv)) / (nuv**(2 * m + 2) * (1 + Tv)**m)
                table[(eta, m, i)] = val
    mono = all(table[(etas[k + 1], m, i)] < table[(etas[k], m, i)] for k in range(len(etas) - 1)
               for m in (1, 2, 3) for i in range(4))
    big = max(table.values())
    # sup over the grid for later comparison with the constants
    sup = {(m, i): max(table[(eta, m, i)] for eta in etas) for m in (1, 2, 3) for i in range(4)}
    # M-independent sanity of scaling: e_m changes by a bounded factor from eta = 400 to 1600 (no growth)
    nogrow = all(table[(1600, m, i)] < 1.0 * table[(400, m, i)] for m in (1, 2, 3) for i in range(4))
    # (3) the note's own solution: inward from the series at eta = 1000 at (F, C) = (1, 0), ratios of its section 4
    Fi1, C1 = mp.mpf(1), mp.mpf(0)
    eta_s = mp.mpf(1000)
    nus_ = 1 / eta_s
    Ts_ = mp.log(eta_s)
    yy0 = [J[8][0](Fi1, C1, nus_, Ts_), J[8][1](Fi1, C1, nus_, Ts_)]
    g_rev = mp.odefun(lambda sv, yy: [-v for v in rhs(Ts_ - sv, yy)], 0, yy0, tol=mp.mpf(10)**-38, degree=24)

    def g_in(Tv):
        return g_rev(Ts_ - Tv)
    ratios = {}
    for eta in (45, 60, 100, 200, 400):
        nuv = 1 / mp.mpf(eta)
        Tv = mp.log(eta)
        Gv_, pv_ = g_in(Tv)
        qv_ = huge_root(Gv_, pv_, nuv)
        rv_ = theta_q(Gv_, pv_, qv_, nuv)
        X = [Gv_, pv_, qv_, rv_]
        for m in (1, 2, 3):
            for i in range(4):
                ratios[(eta, m, i)] = abs(X[i] - J[2 * m][i](Fi1, C1, nuv, Tv)) / (nuv**(2 * m + 2) * (1 + Tv)**m)
    own_sup = {(m, i): max(ratios[(eta, m, i)] for eta in (45, 60, 100, 200, 400)) for m in (1, 2, 3) for i in range(4)}
    note_q = {(1, 0): 6.85, (2, 0): 29.9, (3, 0): 144, (1, 1): 26.3, (2, 1): 169, (3, 1): 1080,
              (1, 2): 100, (2, 2): 954, (3, 2): 8050, (1, 3): 384, (2, 3): 5380, (3, 3): 60000}
    agree = all(abs(float(own_sup[k]) / v - 1) < 0.01 for k, v in note_q.items())
    check("numeric", hyp and mono and nogrow and agree,
          f"own solution G0 = 1, zeta0 = 1/5, eta0 = 45 meets Theorem A's hypotheses (u0 = {mp.nstr(u0, 5)}, "
          f"e0 = {mp.nstr(e0, 5)}): {hyp}; F_inf = {mp.nstr(Finf, 20)}, C = {mp.nstr(Cc, 12)} (#168's M11: "
          f"1.00101194680117415, -123.0139833); e_m(eta) = |X - X^(2m)|/(eta^(-2m-2)(1 + ln eta)^m) for X = F, p, q, "
          f"theta q, m = 1..3 at eta in {etas}: decreasing in eta for all 12 {mono}, no growth 400 -> 1600 {nogrow}; "
          f"sup over the grid, m = 1: {[mp.nstr(sup[(1, i)], 4) for i in range(4)]}, m = 2: "
          f"{[mp.nstr(sup[(2, i)], 4) for i in range(4)]}, m = 3: {[mp.nstr(sup[(3, i)], 4) for i in range(4)]}; "
          f"the note's integrated (1, 0) solution reproduced inward from the series at eta = 1000: ratios within 1% "
          f"of its section 4 quotes (6.85, 29.9, 144 / 26.3, 169, 1.08e3 / 100, 954, 8.05e3 / 384, 5.38e3, 6.0e4): "
          f"{agree} (own: {[mp.nstr(own_sup[(m, i)], 4) for i in range(4) for m in (1, 2, 3)]}) "
          f"({time.time() - t0:.0f} s)")
    return Finf, Cc, sup


# --------------------------------------------------------------------------------------------------------------
# constants: own interval/rational code for the note's section 3 procedure
iv = mp.iv
iv.dps = 40


def up(x):
    """rigorous upper end of an iv number or of a Fraction/int"""
    if isinstance(x, (Fraction, int)):
        return iv.mpf(x).b if not isinstance(x, Fraction) else (iv.mpf(x.numerator) / iv.mpf(x.denominator)).b
    return x.b


def fr_iv(x):
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


s_, t_ = sp.symbols("s t")


def poly_th(P):
    return sp.expand(-2 * s_ * sp.diff(P, s_) + sp.diff(P, t_))


def sup_term(a, b, t0):
    """upper bound of sup_{t >= t0} e^{-2 a t} (1 + t)^b, a >= 0 integer, b integer (Lemma 3)"""
    a = int(a)
    if a == 0:
        if b > 0:
            raise ValueError("Lemma 3 with a = 0 needs b <= 0")
        return (1 + t0)**b
    if b <= 0 or iv.mpf(b) / (2 * a) <= 1 + t0:
        return iv.exp(-2 * a * t0) * (1 + t0)**b
    # (1 + t0) < b/(2a) is not decidable by a single comparison of intervals if close; take the larger
    return iv.exp(2 * a - b) * (iv.mpf(b) / (2 * a))**b


def norm_bound(P, k, j, t0):
    """upper bound of ||P||_{k,j} for P in Q[s, t] (Lemma 3, with t^i <= (1 + t)^i); every term has n >= k"""
    Pp = sp.Poly(sp.expand(P), s_, t_)
    tot = iv.mpf(0)
    for (n, i), c_ in Pp.terms():
        c_ = sp.Rational(c_)
        if n < k:
            raise ValueError("term below the weight")
        tot += abs(iv.mpf(c_.p) / iv.mpf(c_.q)) * sup_term(n - k, i - j, t0)
    return tot


def lemma4_box(f, radii, centers):
    """f polynomial in (y, e, sig, g2); returns (c0, sum of |c_a| r^a over a != 0) in centered variables"""
    uy, ue, us_, ug = sp.symbols("uy ue us ug")
    fc = sp.expand(f.subs({y: centers[0] + uy, e: centers[1] + ue, sig: centers[2] + us_, g2: centers[3] + ug}))
    P = sp.Poly(fc, uy, ue, us_, ug)
    c0 = iv.mpf(0)
    tot = iv.mpf(0)
    for mon, c_ in P.terms():
        c_ = sp.Rational(c_)
        cv = iv.mpf(c_.p) / iv.mpf(c_.q)
        if mon == (0, 0, 0, 0):
            c0 = cv
        else:
            term = abs(cv)
            for r_, m_ in zip(radii, mon):
                term = term * r_**m_
            tot += term
    return c0, tot


def constants(Fin, Cin, eta0, want_m=(1, 2, 3), s_override=None, lmax_mult=1):
    """the note's section 3 procedure, own code. Fin, Cin: Fractions. Returns dict M[(m, X)], and intermediates."""
    a8, inf8, S8, _ = series_at(Fin, Cin, 8)
    t0 = iv.log(iv.mpf(eta0))
    sig0 = iv.mpf(1) / (iv.mpf(eta0) * eta0)
    F_ = sp.Rational(Fin.numerator, Fin.denominator)
    Ft = F_ + sum(sp.Rational(v.numerator, v.denominator) * s_**(n // 2) * t_**j
                  for (n, j), v in a8.items() if (n, j) != (0, 0))
    Gp = Ft
    rp = sp.cancel(poly_th(Gp) / s_)
    sp_ = sp.cancel(poly_th(poly_th(Gp)) / s_)
    # R = N(G, sigma r, sigma s, nu^2 = sigma)/sigma^4
    Npoly = sp.expand(typed_N().subs(nu, sp.sqrt(s_)))
    Rp = sp.expand(sp.cancel(sp.expand(Npoly.subs({G: Gp, p: s_ * rp, q: s_ * sp_}, simultaneous=True)) / s_**4))
    ep_num = sp.expand(rp**2 + 2 * Gp * sp_)
    zt_num = sp.expand(rp - 4 * Gp)
    # Step 1
    dG = sp.expand(Gp - F_)
    gdev = norm_bound(dG, 0, 0, t0)
    Fv_iv = fr_iv(Fin)
    Gmin = Fv_iv - gdev
    Gmax = Fv_iv + gdev
    zt11 = norm_bound(zt_num, 1, 1, t0) / Gmin
    zt00 = norm_bound(zt_num, 0, 0, t0) / Gmin
    e10 = norm_bound(ep_num, 1, 0, t0) / Gmin**2
    e00 = norm_bound(ep_num, 0, 0, t0) / Gmin**2
    eps_n = {k_: norm_bound(Rp, k_, k_, t0) / Gmin**4 for k_ in (2, 3, 4)}
    dR = sp.expand(Gp * poly_th(Rp) - 4 * Rp * poly_th(Gp))
    epsp44 = norm_bound(dR, 4, 4, t0) / Gmin**5
    # Step 0
    ubar = iv.exp(iv.mpf(9) / 2 * sig0) * sig0 * (1 + fr_iv(Fin)**2)
    eta0sq = iv.mpf(eta0)**2
    Aa = iv.mpf("1.14") * eta0sq * max(iv.mpf(1) / 4, 50 * ubar)
    Ysol = iv.mpf("1.14") / 4
    Esol = 58 * ubar
    E10sol = 58 * ubar * eta0sq
    Glo = Fv_iv * iv.exp(-iv.mpf(9) / 4 * sig0)
    # Step 2: box
    Ybox = max(Ysol, zt00)
    Ebox = max(Esol, e00)
    EW = max(E10sol, e10)
    g2lo = min(Glo**2, Gmin**2)
    g2hi = max(Fv_iv**2, Gmax**2)
    rg = max(g2hi - Fv_iv**2, Fv_iv**2 - g2lo)
    ymax = 4 + Ybox
    rho = rhohat_clean()
    rho_e = sp.diff(rho, e)
    rho_y = sp.diff(rho, y)
    rho_g = sp.diff(rho, g2)
    rho_s = sp.diff(rho, sig)
    pi_y = sp.cancel((rho_y + e * y * (y**2 - e)) / sig)
    pi_g = sp.cancel(rho_g / sig)
    cent = (4, 0, 0, sp.Rational(Fin.numerator, Fin.denominator)**2)
    rad = (Ybox, Ebox, sig0, rg)
    c0, tot = lemma4_box(rho_e, rad, cent)
    m_e = abs(c0) - tot
    assert m_e.a > 0, "m_e not positive"
    P_y = lemma4_box(pi_y, rad, cent)
    P_y = abs(P_y[0]) + P_y[1]
    P_g = lemma4_box(pi_g, rad, cent)
    P_g = abs(P_g[0]) + P_g[1]
    cy = EW * ymax * (ymax**2 + Ebox) + P_y
    cg = P_g
    # S1 and its y, e, g2 derivatives
    Yf = 2 * y - y**2 / 2 - sig * y**2 + e / 2
    Nn = -(rho_y * Yf + 2 * sig * y * g2 * rho_g - 2 * sig * rho_s)
    polyS = sig * y * (e - y**2) - 2 * y * Yf - 2 * (e - y**2)
    def ubound(f):
        c0_, tot_ = lemma4_box(sp.expand(f), rad, cent)
        return abs(c0_) + tot_
    Sbd = (ubound(polyS) + ubound(Nn) / m_e) / 2
    Sder = {}
    for v in (y, e, g2):
        num = sp.expand(sp.diff(Nn, v) * rho_e - Nn * sp.diff(rho_e, v))
        Sder[v] = (ubound(sp.diff(polyS, v)) + ubound(num) / m_e**2) / 2
    if s_override is not None:
        Sbd = iv.mpf(s_override["S"])
        Sder = {y: iv.mpf(s_override["y"]), e: iv.mpf(s_override["e"]), g2: iv.mpf(s_override["g"])}
    # Step 3
    K1 = None
    Z = {1: Aa + zt11}
    K1 = Z[1] / 2 + (8 + 2 * Ybox) / (1 + t0)
    lmax = iv.mpf(9) / 4 * sig0 + max(abs(iv.log(Gmin / Fv_iv)), abs(iv.log(Gmax / Fv_iv)))
    lmax = lmax * lmax_mult
    Gm = Gmax
    cy_on = 0 if mut("const-cy") else 1
    for k in (1, 2, 3):
        Lk = Z[k] / (2 * (k + 1) - iv.mpf(k) / (1 + t0))
        Dk = 2 * Gm**2 * iv.exp(2 * lmax) * Lk
        Dl = (eps_n[k + 1] + cy_on * cy * Z[k] / (1 + t0) + cg * Dk * sig0 / (1 + t0)) / m_e
        den = (2 * k - iv.mpf(k + 1) / (1 + t0)) if not mut("lemma2-den") else (2 * k + 40)
        Z[k + 1] = (K1 * Z[k] + Dl / 2) / den
    L4 = Z[4] / ((10 - iv.mpf(4) / (1 + t0)) if not mut("lemma2-den") else (10 + 40))
    D4 = 2 * Gm**2 * iv.exp(2 * lmax) * L4
    Dl4 = (eps_n[4] + cy_on * cy * Z[4] * sig0 + cg * D4 * sig0) / m_e
    BF = Gm * iv.exp(lmax) * L4
    Bp = sig0 * ymax * BF + Gm * Z[4]
    Bq = (sig0 * BF * (Ebox + ymax**2) + Gm * (Dl4 + 2 * ymax * Z[4])) / 2
    Bt = sig0 * BF * Sbd + Gm * (Sder[y] * Z[4] + Sder[e] * Dl4 + Sder[g2] * sig0 * D4) + Gm * epsp44 / (2 * m_e)
    B = [BF, Bp, Bq, Bt]
    # Step 5 and the assembly
    M = {}
    for m in want_m:
        lt = []
        for kk in range(4):
            trunc_poly = sp.Integer(0)
            for (n, j), v in a8.items():
                if n > 2 * m and (n, j) != (0, 0):
                    trunc_poly += sp.Rational(v.numerator, v.denominator) * s_**(n // 2) * t_**j
            tp = trunc_poly
            for _ in range(kk):
                tp = poly_th(tp)
            ksh = m if mut("const-lt") else m + 1
            lt.append(norm_bound(tp, ksh, m, t0) if tp != 0 else iv.mpf(0))
        fac = (sig0 * (1 + t0))**(4 - m)
        for kk in range(4):
            M[(m, kk)] = B[kk] * fac + lt[kk]
    info = dict(t0=t0, A=Aa, Z=Z, m_e=m_e, B=B, box=(Ybox, Ebox, EW, rg), cy=cy, cg=cg, S=Sbd, Sder=Sder, lmax=lmax,
                Gmin=Gmin, Gmax=Gmax, eps=eps_n, epsp=epsp44, d4=Dl4, zt11=zt11)
    return M, info


_RHO = {}


def rhohat_clean():
    if "r" not in _RHO:
        qq = sig * sp.sqrt(g2) * (e - y**2) / 2
        pp = sig * sp.sqrt(g2) * y
        N = typed_N().subs({G: sp.sqrt(g2), p: pp, q: qq}).subs(nu, sp.sqrt(sig))
        _RHO["r"] = sp.expand(sp.cancel(sp.expand(N) / (sig**4 * g2**2)))
    return _RHO["r"]


NOTE_M1 = {(1, 0, 45): [9.41, 46.3, 198, 1.55e3]}
NOTE_ALL = {
    (1, 0, 45): {1: [9.41, 46.3, 198, 1.55e3], 2: [592, 5.29e3, 2.37e4, 4.03e5], 3: [2.30e5, 2.11e6, 9.20e6, 1.65e8]},
    (Fraction(1, 3), -1, 34): {1: [2.92, 13.8, 58.8, 399], 2: [83.6, 720, 3.35e3, 5.30e4],
                               3: [1.77e4, 1.61e5, 7.05e5, 1.26e7]},
}


def check_constants(num_result=None):
    t0 = time.time()
    lines = []
    ok = True
    Fi, Ci, e0 = Fraction(1), Fraction(0), 45
    M, info = constants(Fi, Ci, e0)
    names = ["F", "p", "q", "thq"]
    cmp_rows = []

    def n5(x_):
        return mp.nstr(mp.mpf(x_.b), 5)
    for m in (1, 2, 3):
        row = [float(M[(m, kk)].b) for kk in range(4)]
        note = NOTE_ALL[(1, 0, 45)][m]
        rel = [abs(row[kk] / note[kk] - 1) for kk in range(4)]
        # the note rounds up at the third digit; an own bound within 1.5% (m = 1, 2) of the quoted one is a reproduction
        tol = 0.015 if m < 3 else 0.03
        ok &= all(r_ < tol for r_ in rel[:3])
        cmp_rows.append((m, [f"{v:.4g}" for v in row], note, [f"{r_:.2%}" for r_ in rel]))
    lines.append(f"(F_inf, C, eta0) = (1, 0, 45): own M_m (F, p, q, theta q) against the note's section 4: {cmp_rows}")
    # theta q: the note's S1 enclosures (printed in its output) are looser than the own ones; the same formula with them
    Mo, io = constants(Fi, Ci, e0, s_override=dict(S="42.47", y="76.5", e="11.5", g="0.02341"))
    rel_t = [abs(float(Mo[(m, 3)].b) / NOTE_ALL[(1, 0, 45)][m][3] - 1) for m in (1, 2, 3)]
    ok &= all(r_ < 0.015 for r_ in rel_t)
    ok &= all(float(M[(m, 3)].b) <= NOTE_ALL[(1, 0, 45)][m][3] for m in (1, 2, 3))
    lines.append(f"theta q: own enclosures S = {n5(info['S'])}, S_y = {n5(info['Sder'][y])}, "
                 f"S_e = {n5(info['Sder'][e])}, S_g2 = {n5(info['Sder'][g2])} (the note prints "
                 f"42.47, 76.5, 11.5, 0.02341; mine are tighter and contain the sampled maxima); with the note's "
                 f"values in the same formula: B_thq = {n5(io['B'][3])} (note 6.9315e10), M_1..M_3(theta q) = "
                 f"{[f'{float(Mo[(m, 3)].b):.4g}' for m in (1, 2, 3)]} (note 1548.1, 4.0282e5, 1.6472e8)")
    # sampled maxima of S1 and its partials on the box are below the own enclosures
    rho = rhohat_clean()
    rho_e_, rho_y_, rho_g_, rho_s_ = (sp.diff(rho, v) for v in (e, y, g2, sig))
    Yf_ = 2 * y - y**2 / 2 - sig * y**2 + e / 2
    S1_ = (sig * y * (e - y**2) - sp.Rational(1, 1) * (rho_y_ * Yf_ + 2 * sig * y * g2 * rho_g_ - 2 * sig * rho_s_) / rho_e_
           - 2 * y * Yf_ - 2 * (e - y**2)) / 2
    fns = [sp.lambdify((y, e, sig, g2), x_, "math") for x_ in (S1_, sp.diff(S1_, y), sp.diff(S1_, e), sp.diff(S1_, g2))]
    Yb, Eb, _, rg_ = [float(x_.b) for x_ in info["box"]]
    sg0_ = 1 / 2025.0
    samp = [0.0] * 4
    rnd = random.Random(11)
    pts = [(4 + Yb * a_, Eb * b_, sg0_ * c_, 1 + float(rg_) * d_) for a_, b_, c_, d_ in
           itertools.product((-1, 0, 1), (-1, 0, 1), (0, 1), (-1, 0, 1))]
    pts += [(4 + Yb * rnd.uniform(-1, 1), Eb * rnd.uniform(-1, 1), sg0_ * rnd.random(), 1 + float(rg_) * rnd.uniform(-1, 1))
            for _ in range(300)]
    for pt in pts:
        for ii, fn in enumerate(fns):
            samp[ii] = max(samp[ii], abs(fn(*pt)))
    encl = [float(info["S"].b), float(info["Sder"][y].b), float(info["Sder"][e].b), float(info["Sder"][g2].b)]
    ok_samp = all(samp[ii] <= encl[ii] for ii in range(4))
    ok &= ok_samp
    lines.append(f"sampled maxima of |S1|, |S1_y|, |S1_e|, |S1_g2| on the box at 354 points {[f'{v:.5g}' for v in samp]} "
                 f"<= own enclosures {ok_samp}")
    lines.append(f"intermediates: m_e >= {n5(info['m_e'].a)} (note 42.493), box |y-4| <= {n5(info['box'][0])}, "
                 f"|e| <= {n5(info['box'][1])}, ||z||_(1,1) <= {n5(info['Z'][1])} (note 613.21), ||z||_(4,4) <= "
                 f"{n5(info['Z'][4])} (note 8.8395e8), ||d||_(4,4) <= {n5(info['d4'])} (note 1.4114e8), B_F <= "
                 f"{n5(info['B'][0])} (note 9.6718e7), B_thq <= {n5(info['B'][3])} with own S-enclosures (note "
                 f"6.9315e10)")
    # sensitivity to l_max, which the note's Step 3 uses without defining
    M2l, _ = constants(Fi, Ci, e0, lmax_mult=2)
    chg = max(abs(float(M2l[(m, kk)].b) / float(M[(m, kk)].b) - 1) for m in (1, 2, 3) for kk in range(4))
    ok &= chg < 0.01
    lines.append(f"M_m with l_max doubled changes by at most {chg:.2%} (all 12 constants)")
    # second pair
    Fi2, Ci2, e2 = Fraction(1, 3), Fraction(-1), 34
    M2, info2 = constants(Fi2, Ci2, e2)
    row = [float(M2[(1, kk)].b) for kk in range(4)]
    note = NOTE_ALL[(Fraction(1, 3), -1, 34)][1]
    rel = [abs(row[kk] / note[kk] - 1) for kk in range(4)]
    ok &= all(r_ < 0.015 for r_ in rel[:3])
    lines.append(f"(1/3, -1, 34): own M_1 {[f'{v:.4g}' for v in row]} against {note}: {[f'{r_:.2%}' for r_ in rel]}")
    # own constants against the own integrated solution (F_inf ~ 1.00101, C ~ -123.014, eta0 = 45)
    if num_result is not None:
        Finf, Cc, sup = num_result
        Fr = Fraction(int(mp.nint(Finf * 10**12)), 10**12)
        Cr = Fraction(int(mp.nint(Cc * 10**9)), 10**9)
        M3, info3 = constants(Fr, Cr, 45)
        viol = []
        for m in (1, 2, 3):
            for kk in range(4):
                if not (sup[(m, kk)] <= mp.mpf(M3[(m, kk)].b)):
                    viol.append((m, names[kk]))
        ok &= not viol
        lines.append(f"own constants at ({float(Fr):.8f}, {float(Cr):.6f}, 45) against the own integrated solution: "
                     f"M_1 = {[f'{float(M3[(1, kk)].b):.4g}' for kk in range(4)]} vs observed sups "
                     f"{[mp.nstr(sup[(1, kk)], 4) for kk in range(4)]}; M_3(theta q) = {float(M3[(3, 3)].b):.4g} vs "
                     f"{mp.nstr(sup[(3, 3)], 4)}; violations of |X - X^(2m)| <= M_m eta^(-2m-2)(1 + ln eta)^m on the "
                     f"grid: {viol}")
    check("constants", ok, " | ".join(lines) + f" ({time.time() - t0:.0f} s)")


# --------------------------------------------------------------------------------------------------------------
def main():
    print(f"review_theoremB348.py  sympy {sp.__version__}  mpmath {mp.__version__}  mutate={MUT}", flush=True)
    sy = None
    num = None
    if "controls-only" in OPTS:
        ONLY_SAVE = ["__none__"]
        globals()["ONLY"] = ONLY_SAVE
    if wanted("ricci"):
        check_ricci()
    if wanted("series") or wanted("omega"):
        if wanted("series") or True:
            sy = check_series() if wanted("series") else None
    if wanted("reduce"):
        check_reduce()
    if wanted("lemmas"):
        check_lemmas()
    if wanted("omega"):
        if sy is None:
            S = SerRing(QQ.frac_field(Fs_, Cs_))
            Kd = S.K
            a, _ = S.solve(Kd.convert(Fs_), Kd.convert(Cs_), 6)
            sy = {k: sp.factor(Kd.to_sympy(v)) for k, v in a.items()}
        check_omega(sy)
    if wanted("routeB"):
        check_routeB()
    if wanted("numeric") or wanted("constants"):
        num = check_numeric() if wanted("numeric") else None
    if wanted("edge"):
        check_edge()
    if wanted("constants"):
        check_constants(num)
    fails = [n for n, ok_ in RESULTS if not ok_]
    print(f"checks: {sum(1 for _, ok_ in RESULTS if ok_)} of {len(RESULTS)} pass; failed {fails}", flush=True)
    if MUT is None and "no-controls" not in OPTS and (ONLY is None or "controls-only" in OPTS):
        import subprocess
        bad = []
        for name, (targets, what) in MUTATIONS.items():
            cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", "--only=" + ",".join(targets)]
            pr = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True)
            failed = [ln.split("]")[1].split(":")[0].strip() for ln in pr.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = pr.returncode == 1 and set(failed) >= set(targets[:1]) and "Traceback" not in pr.stderr
            print(f"[{'FIRED' if fired else 'NOT FIRED'}] --mutate={name} ({what}): exit {pr.returncode}, failed {failed}",
                  flush=True)
            if not fired:
                bad.append(name)
        print("controls: " + ("all fired on their targets" if not bad else f"not fired: {bad}"), flush=True)
        sys.exit(0 if not fails and not bad else 1)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
