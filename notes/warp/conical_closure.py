#!/usr/bin/env python3
"""Closure on the conical family's asymptotic series (issue #172).

Metric ds^2 = -dt^2 + (dx + u dt)^2 + d rho^2 + rho^2 d phi^2 with u = F(x/rho), eta = x/rho, on the ODE N = 8 rho^6 det R3 = 0
(det_classify.md section 6), in the family F = F_inf - 2 F_inf/eta^2 + (C + F_inf (F_inf^2 + 7) ln eta)/eta^4 + ...
(conical_limit.md). Coframe th0 = dt, th1 = dx + u dt, th2 = d rho. The Ricci tensor is R = R3_ab th^a th^b with
R3 = [[A, Q, Z], [Q, B, Y], [Z, Y, h]]. On D = det R3 = 0 with h > 0 and the Schur entry S11 = B - Y^2/h < 0,
R(xi, xi) = h L2(xi)^2 + S11 L1(xi)^2 = h (L2 + w L1)(xi) (L2 - w L1)(xi), w^2 = -S11/h, L2 = (Z/h, Y/h, 1), L1 = (S01/S11, 1, 0).
So the null covectors are k = u_rho (L2 + w L1) and m = u_rho (L2 - w L1) (k m = 2 R(xi, xi); both have th2-component
u_rho, the normalization of bessel_closure.md, where k = sqrt2 (a + b)). With E = L2 ^ dL2 + w^2 L1 ^ dL1 and B = L2 ^ dL1 +
L1 ^ dL2 + L2 ^ d(w^2) ^ L1/(2 w^2) (coefficients of dt ^ dx ^ d rho) the two Frobenius obstructions are

    O+ = k ^ dk = 2h (E + w B),   O- = m ^ dm = 2h (E - w B),   O+ + O- = 4 h E.

Closure of two_scalars.md needs k ^ dk = 0 and m ^ dm = 0 (bessel_closure.md section 1). This script:
  ricci         own Ricci tensor of a generic static shift equals the printed block; R(e_phi, .) = 0; the entries and 8 rho^6 D
                for u = F(x/rho) equal det_classify's typed N and the theta-form of conical_limit
  factor        h L2 L2 + S11 L1 L1 = R3 up to diag(D/(h S11), 0, 0); the formula O = 2h (E +- w B) against a direct sympy
                derivative of the explicit covector at exact points
  planted_bessel the Bessel family u = c x + g(rho) of #162, through the same functions: E = (g'^2 + 4 c^2)/g', w = W/g',
                O+ + O- = 2 g' (g'^2 + 4 c^2), and {O+, O-} = {O_k, O_m} at exact jets
  planted_pairs closed pairs give (0, 0); non-integrable pairs give the predicted nonzero pair
  series_resid  the formal series of F (through eta^-13) makes det R3 vanish to the order it is known; h > 0, S11 < 0
  obstruction   the series of rho^3 O+ and rho^3 O- in (F_inf, C): the first order and coefficient
  truncation    series through eta^-4, -6, -9, -13, -17 agree where they overlap; what the nu^4 coefficient rests on
  zero_set      the zero set of the leading coefficients
  jets_num      N = 0 integrated inward from the series; O+, O- from the exact jets of the solution against the series
  coord_num     O+, O- by numerical differentiation of the explicit covectors at 40 digits against the series
  mirror        eta -> -eta (the isometry t, x -> -t, -x): the unordered pair {O+, O-} is unchanged
Imports (read-only): conical_limit (formal_series, the typed theta-form, only the series solver), det_classify.conical_N
(a comparison target). Everything else is this file's: Ricci tensor, block, factorization, obstruction, series arithmetic.
Usage: conical_closure.py [--no-controls] [--mutate=NAME] [--only=check1,check2] [--skip-num] [--logdir=DIR]
Exit 1 if a check fails or a control does not fire on its target only."""
import os
import random
import subprocess
import sys
import time

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = _argv[:1]  # conical_limit and det_classify read sys.argv when imported
import conical_limit as cl  # noqa: E402
import det_classify as dc  # noqa: E402
sys.argv = _argv

# name: (checks that must fail, what the mutation does)
MUTATIONS = {
    "ric-ysign": (["ricci"], "builds Y of the printed block as u u_xrho/2 - u_x u_rho"),
    "fac-pivot": (["factor"], "takes L1 = (S01/S00, 1, 0) in place of (S01/S11, 1, 0)"),
    "eb-cross": (["factor"], "drops L2 ^ d(w^2) ^ L1/(2 w^2) from B"),
    "bes-sum": (["planted_bessel"], "expects O+ + O- = 2 g'(g'^2 + 2 c^2)"),
    "bes-ode": (["planted_bessel"], "reduces on the ODE with -eps in place of eps"),
    "plant-pass": (["planted_pairs"], "multiplies the boosted planted m by the non-integrable (dt - dx + x d rho)"),
    "plant-fail": (["planted_pairs"], "replaces the planted non-integrable (dt, x d rho) by the closed (dt, rho d rho)"),
    "ser-b8": (["series_resid"], "takes a_{4,1} = F_inf (F_inf^2 + 8) in the series"),
    "ser-a2": (["series_resid"], "takes a_{2,0} = -F_inf in the series"),
    "obs-sign": (["obstruction"], "expects +64 F_inf^3 and -64 F_inf for the leading coefficients"),
    "trunc-b": (["truncation"], "takes a_{4,1} = F_inf (F_inf^2 + 8) in the K = 9 member"),
    "zset-sum": (["zero_set"], "expects the sum's leading coefficient to have the zero set {0}"),
    "jets-f3": (["jets_num"], "takes F''' from N_eta - F' N_F in place of N_eta + F' N_F"),
    "coord-u": (["coord_num"], "takes the coordinate components k_t = alpha - beta u"),
    "mirror-f": (["mirror"], "mirrors F(eta) to -F(-eta) in place of F(-eta)"),
}

RESULTS = []
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in _argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
R = sp.Rational


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


NUMERIC = ("jets_num", "coord_num", "mirror")


def wanted(name):
    if "skip-num" in OPTS and name in NUMERIC and not (MUT and name in MUTATIONS[MUT][0]):
        return False
    return ONLY is None or name in ONLY


def zero(e):
    return sp.simplify(e) == 0


# ---------------------------------------------------------------------------------------------------------------
# Own Ricci tensor, the frame block, the null pair and the Frobenius coefficients (exact, sympy)
# ---------------------------------------------------------------------------------------------------------------
t, x, rho, phi = sp.symbols("t x rho phi", positive=True)
X4 = [t, x, rho, phi]
eta = sp.Symbol("eta", positive=True)
F0, F1, F2, F3, F4 = sp.symbols("F0 F1 F2 F3 F4")
JET = [F0, F1, F2, F3, F4]


def ricci(gm, X):
    """Ricci tensor R_bc of a metric in coordinates (own code: Christoffel symbols, then the contraction)."""
    n = len(X)
    gi = gm.inv().applyfunc(sp.simplify)
    dg = [[[sp.diff(gm[b, c], X[a]) for c in range(n)] for b in range(n)] for a in range(n)]
    Gam = [[[sp.simplify(sum(gi[a, d] * (dg[b][d][c] + dg[c][d][b] - dg[d][b][c]) for d in range(n)) / 2)
             for c in range(n)] for b in range(n)] for a in range(n)]
    Ric = sp.zeros(n, n)
    for b in range(n):
        for c in range(b, n):
            s = 0
            for a in range(n):
                s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][a][b], X[c])
                for d in range(n):
                    s += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][a][b]
            Ric[b, c] = Ric[c, b] = sp.simplify(s)
    return Ric


def shift_metric(u):
    return sp.Matrix([[-1 + u**2, u, 0, 0], [u, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, rho**2]])


def frame_block(Rc, u):
    """R3_ab in the coframe th0 = dt, th1 = dx + u dt, th2 = d rho (dx = th1 - u th0)."""
    Rtt, Rtx, Rtr, Rxx, Rxr, Rrr = Rc[0, 0], Rc[0, 1], Rc[0, 2], Rc[1, 1], Rc[1, 2], Rc[2, 2]
    return sp.Matrix([[Rtt - 2 * u * Rtx + u**2 * Rxx, Rtx - u * Rxx, Rtr - u * Rxr],
                      [Rtx - u * Rxx, Rxx, Rxr], [Rtr - u * Rxr, Rxr, Rrr]])


def printed_block(u, dxf, drf, rr, ysign=1):
    """The block of det_classify.md Setup for a static shift: P = -(u u_xx + u_x^2), Q = -(u_rr + u_r/rho)/2, Z = u_xr/2,
    Y = u u_xr/2 + ysign u_x u_r, h = u_r^2/2; R3 = [[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]]."""
    ux, ur = dxf(u), drf(u)
    P = -(u * dxf(ux) + ux**2)
    Q = -(drf(ur) + ur / rr) / 2
    Z = dxf(ur) / 2
    Y = u * dxf(ur) / 2 + ysign * ux * ur
    h = ur**2 / 2
    return sp.Matrix([[P - h, Q, Z], [Q, -P - h, Y], [Z, Y, h]])


def Deta(e):
    """d/d eta along a function of (eta, F, F', F'', F''', ...)."""
    return sp.diff(e, eta) + sum(sp.diff(e, JET[i]) * JET[i + 1] for i in range(4))


def jet_dx(e):
    return Deta(e) / rho


def jet_dr(e):
    return sp.diff(e, rho) - eta * Deta(e) / rho


def hats(ysign=1):
    """rho^2 R3 for u = F(x/rho) in the jets (eta, F0, F1, F2): entries of the printed block with the chain rule."""
    return sp.simplify(rho**2 * printed_block(F0, jet_dx, jet_dr, rho, ysign)).applyfunc(sp.factor)


def pair(R3, pivot=1, bad=False):
    """The null pair of R3 = [[A, Q, Z], [Q, B, Y], [Z, Y, h]]: R3(xi, xi) = h L2^2 + S L1^2 and w^2 = -S/h, where S = S11
    with L1 = (S01/S11, 1, 0) for pivot 1, and S = S00 with L1 = (1, S01/S00, 0) for pivot 0."""
    A, Q, Z, B, Y, h = R3[0, 0], R3[0, 1], R3[0, 2], R3[1, 1], R3[1, 2], R3[2, 2]
    S00, S01, S11 = A - Z**2 / h, Q - Z * Y / h, B - Y**2 / h
    L2 = [Z / h, Y / h, sp.Integer(1)]
    if pivot == 1:
        L1 = [S01 / (S00 if bad else S11), sp.Integer(1), sp.Integer(0)]
        w2 = -S11 / h
    else:
        L1 = [sp.Integer(1), S01 / S00, sp.Integer(0)]
        w2 = -S00 / h
    return dict(L2=L2, L1=L1, w2=w2, h=h, S00=S00, S01=S01, S11=S11)


def EB(L2, L1, w2, uu, dX, dR, drop_cross=False):
    """E = L2 ^ dL2 + w^2 L1 ^ dL1 and B = L2 ^ dL1 + L1 ^ dL2 + L2 ^ d(w^2) ^ L1/(2 w^2), as coefficients of dt ^ dx ^ d rho,
    for covectors a0 th0 + a1 th1 + a2 th2 that do not depend on t. Their coordinate components are (a0 + a1 u, a1, a2).
    dX and dR are d/dx and d/d rho (any object that supports + - * / and d/dx, d/d rho: sympy, or the series below)."""
    def co(a):
        return [a[0] + a[1] * uu, a[1], a[2]]

    def Wd(a, b):  # a ^ db
        a, b = co(a), co(b)
        return a[0] * (dX(b[2]) - dR(b[1])) + a[1] * dR(b[0]) - a[2] * dX(b[0])
    c2, c1 = co(L2), co(L1)
    dw = [0 * w2, dX(w2), dR(w2)]
    det3 = (c2[0] * (dw[1] * c1[2] - dw[2] * c1[1]) - c2[1] * (dw[0] * c1[2] - dw[2] * c1[0])
            + c2[2] * (dw[0] * c1[1] - dw[1] * c1[0]))
    E = Wd(L2, L2) + w2 * Wd(L1, L1)
    B = Wd(L2, L1) + Wd(L1, L2) + (0 if drop_cross else det3 / (2 * w2))
    return E, B


def direct_O(kc):
    """Coefficient of dt ^ dx ^ d rho in k ^ dk for coordinate components kc = (k_t, k_x, k_rho) of (x, rho) only."""
    return kc[0] * (sp.diff(kc[2], x) - sp.diff(kc[1], rho)) + kc[1] * sp.diff(kc[0], rho) - kc[2] * sp.diff(kc[0], x)


# ---------------------------------------------------------------------------------------------------------------
# Laurent series in nu = 1/eta with powers of T = ln eta, coefficients in Q(Fi, C, Bb)
# ---------------------------------------------------------------------------------------------------------------
K, Fi, C, Bb = field("Fi,C,Bb", QQ)
INF = 10**9


class Ls:
    """sum c[(n, j)] nu^n T^j known for n < prec (prec is the first order that is not known); n may be negative."""
    __slots__ = ("d", "prec")

    def __init__(self, d=None, prec=INF):
        self.prec = prec
        self.d = {k: v for k, v in (d or {}).items() if v != 0 and k[0] < prec}

    def val(self):
        return min((n for n, j in self.d), default=self.prec)

    def __add__(s, o):
        o = o if isinstance(o, Ls) else Ls({(0, 0): K(o)})
        r = dict(s.d)
        for k, v in o.d.items():
            r[k] = r.get(k, 0) + v
        return Ls(r, min(s.prec, o.prec))
    __radd__ = __add__

    def __neg__(s):
        return Ls({k: -v for k, v in s.d.items()}, s.prec)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Ls) else Ls({(0, 0): K(o)})))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, Ls):
            o = K(o)
            return Ls({k: v * o for k, v in s.d.items()}, s.prec)
        pr = min(s.prec + o.val(), o.prec + s.val())
        r = {}
        for (n1, j1), v1 in s.d.items():
            for (n2, j2), v2 in o.d.items():
                if n1 + n2 < pr:
                    kk = (n1 + n2, j1 + j2)
                    r[kk] = r.get(kk, 0) + v1 * v2
        return Ls(r, pr)
    __rmul__ = __mul__

    def shift(s, m):
        return Ls({(n + m, j): v for (n, j), v in s.d.items()}, s.prec + m if s.prec < INF else INF)

    def _lead(s):
        v = s.val()
        assert s.d, "zero series"
        a = [(j, c) for (n, j), c in s.d.items() if n == v]
        assert len(a) == 1 and a[0][0] == 0, ("the leading term is not T-free", a)
        return v, a[0][1]

    def _rel(s, v, a0, rel):
        return Ls({(n - v, j): c / a0 for (n, j), c in s.d.items() if n > v}, rel)

    def inv(s):
        v, a0 = s._lead()
        rel = s.prec - v
        mr = -s._rel(v, a0, rel)
        out = Ls({(0, 0): K(1)}, rel)
        term = Ls({(0, 0): K(1)}, rel)
        while True:  # 1/(1 + r) = sum (-r)^k, truncated at the relative precision
            term = Ls((term * mr).d, rel)
            if not term.d:
                break
            out = out + term
        return Ls({(n - v, j): c / a0 for (n, j), c in Ls(out.d, rel).d.items()}, rel - v)

    def __truediv__(s, o):
        if not isinstance(o, Ls):
            return s * (K(1) / K(o))
        return s * o.inv()

    def sqrt(s):
        v, a0 = s._lead()
        assert v % 2 == 0
        sa = sp.sqrt(a0.as_expr())
        assert sa.is_Rational, ("the leading coefficient is not a rational square", a0)
        rel = s.prec - v
        r = s._rel(v, a0, rel)
        out = Ls({(0, 0): K(1)}, rel)
        term = Ls({(0, 0): K(1)}, rel)
        k = 0
        while True:  # sqrt(1 + r) = sum binom(1/2, k) r^k
            k += 1
            term = Ls((term * r).d, rel)
            if not term.d:
                break
            out = out + term * K(sp.binomial(R(1, 2), k))
        return Ls({(n + v // 2, j): c * K(sa) for (n, j), c in Ls(out.d, rel).d.items()}, rel + v // 2)

    def Dt(s):
        """theta = d/d ln eta: theta(nu^n T^j) = -n nu^n T^j + j nu^n T^(j-1)."""
        r = {}
        for (n, j), v in s.d.items():
            if n:
                r[(n, j)] = r.get((n, j), 0) - n * v
            if j:
                r[(n, j - 1)] = r.get((n, j - 1), 0) + j * v
        return Ls(r, s.prec)

    def at(self, fi, c, bb=0):
        """The series as a function of (nu, T) with Fi, C, Bb replaced by rationals; returns a callable on mpf."""
        sub = {sp.Symbol("Fi"): fi, sp.Symbol("C"): c, sp.Symbol("Bb"): bb}
        terms = [(n, j, sp.Rational(v.as_expr().subs(sub))) for (n, j), v in self.d.items()]
        terms = [(n, j, mp.mpf(r.p) / r.q) for n, j, r in terms]
        return lambda nu, T: sum(co * nu**n * T**j for n, j, co in terms)

    def show(s, upto=None, indent="    "):
        for (n, j), v in sorted(s.d.items()):
            if upto is None or n <= upto:
                print(f"{indent}nu^{n} T^{j}: {sp.factor(v.as_expr())}")
        print(f"{indent}(known below nu^{s.prec})")


def sdx(f):  # d/dx of a function of eta alone, times rho: nu theta f
    return f.Dt().shift(1)


def sdr(f):  # d/d rho of a function of eta alone, times rho: -theta f
    return -f.Dt()


SERIES = {}


def theta_N():
    """N = 8 det R3 hats in the theta-variables (G, p, q, nu): F' = nu p, F'' = nu^2 (q - p), eta = 1/nu (own derivation of the
    hats in hats(), det of the 3 x 3 block); returned as a polynomial in conical_limit's symbols so that its solver applies."""
    H = hats()
    d = sp.expand(sp.simplify(H.det()))
    sub = {F0: cl.G, F1: cl.p * cl.nu, F2: (cl.q - cl.p) * cl.nu**2, eta: 1 / cl.nu}
    return sp.expand(sp.simplify(8 * d.subs(rho, 1).subs(sub)))


def formal_F(kmax):
    """F as an Ls through nu^kmax (including the constant F_inf), from the solver of conical_limit on this file's N."""
    key = kmax
    if key in SERIES:
        return SERIES[key]
    if "N" not in SERIES:
        SERIES["N"] = theta_N()
    g, log = cl.formal_series(SERIES["N"], cl.Fi, 2, -2 * cl.Fi, kmax, cl.jlog)
    assert all(r["status"] == "solved" for r in log), [r["status"] for r in log]
    d = {}
    for kk, v in g.d.items():
        e = sp.sympify(v).subs({cl.Fi: sp.Symbol("Fi"), sp.Symbol("a4_0", real=True): sp.Symbol("C")})
        d[kk] = K.from_expr(e)
    G = Ls(d, kmax + 1) + Fi
    SERIES[key] = G
    return G


def tweak(G, kind):
    """A mutated copy of the series: kind 'b8' takes a_{4,1} = F_inf (F_inf^2 + 8), 'a2' takes a_{2,0} = -F_inf."""
    d = dict(G.d)
    if kind == "b8":
        d[(4, 1)] = Fi * (Fi**2 + 8)
    if kind == "a2":
        d[(2, 0)] = -Fi
    return Ls(d, G.prec)


def hat_series(G):
    """The hats of R3 as series (rho^2 R3 at rho = 1) from G = F: P = -nu^2 (p^2 + G (q - p)), Q = -q/2, Z = -nu q/2,
    Y = -nu (p^2 + G q/2), h = p^2/2, A = P - h, B = -P - h (the entries of hats(), written in the theta-variables)."""
    p = G.Dt()
    q = p.Dt()
    nu1, nu2 = Ls({(1, 0): K(1)}), Ls({(2, 0): K(1)})
    half = K(R(1, 2))
    P = -(nu2 * (p * p + G * (q - p)))
    Qh = -(q * half)
    Z = -(nu1 * q * half)
    Y = -(nu1 * (p * p + G * q * half))
    h = p * p * half
    return dict(A=P - h, Q=Qh, Z=Z, B=-P - h, Y=Y, h=h, G=G, p=p, q=q)


def obstruction_series(G):
    """The pair of section 'factor' on the series: returns h, S11, w^2, E, B, w, O+ = 2h(E + wB), O- = 2h(E - wB)."""
    H = hat_series(G)
    h = H["h"]
    hi = h.inv()
    S11 = H["B"] - H["Y"] * H["Y"] * hi
    S01 = H["Q"] - H["Z"] * H["Y"] * hi
    w2 = -(S11 * hi)
    L2 = [H["Z"] * hi, H["Y"] * hi, Ls({(0, 0): K(1)})]
    L1 = [S01 / S11, Ls({(0, 0): K(1)}), Ls({})]
    E, B = EB(L2, L1, w2, G, sdx, sdr)
    w = w2.sqrt()
    Op = (E + w * B) * h * K(2)
    Om = (E - w * B) * h * K(2)
    return dict(h=h, S11=S11, w2=w2, E=E, B=B, w=w, Op=Op, Om=Om, H=H)


# ---------------------------------------------------------------------------------------------------------------
# C1 ricci
# ---------------------------------------------------------------------------------------------------------------
def c1_ricci():
    uf = sp.Function("u")(x, rho)
    Rc = ricci(shift_metric(uf), X4)
    R3 = frame_block(Rc, uf)
    Rp = printed_block(uf, lambda e: sp.diff(e, x), lambda e: sp.diff(e, rho), rho, -1 if MUT == "ric-ysign" else 1)
    ok_a = all(zero(e) for e in (R3 - Rp))
    ok_phi = all(zero(Rc[3, i]) for i in range(4))
    H = hats(-1 if MUT == "ric-ysign" else 1)
    w = F1 + eta * F2
    hand = sp.Matrix([[0, -eta * w / 2, -w / 2], [-eta * w / 2, 0, -(eta * F1**2 + F0 * w / 2)],
                      [-w / 2, -(eta * F1**2 + F0 * w / 2), eta**2 * F1**2 / 2]])
    Pp = -(F1**2 + F0 * F2)
    hh = eta**2 * F1**2 / 2
    hand[0, 0], hand[1, 1] = Pp - hh, -Pp - hh
    ok_b = all(zero(e) for e in (H - hand))
    Nown = sp.expand(sp.simplify(8 * H.det()))
    typed = dc.conical_N().subs({dc.F0_: F0, dc.F1_: F1, dc.F2_: F2, dc.ETA: eta})
    ok_c = zero(Nown - typed)
    Nt = sp.expand(sp.simplify(8 * H.det().subs(rho, 1)).subs({F0: cl.G, F1: cl.p * cl.nu, F2: (cl.q - cl.p) * cl.nu**2, eta: 1 / cl.nu}))
    ok_d = zero(Nt - (cl.A0 + cl.nu**2 * cl.A1 + cl.nu**4 * cl.A2))
    check("ricci", ok_a and ok_phi and ok_b and ok_c and ok_d,
          f"own Ricci tensor of a generic static u(x, rho): the frame block equals the printed [[P - h, Q, Z], [Q, -P - h, Y], "
          f"[Z, Y, h]]: {ok_a}; R(e_phi, .) = 0: {ok_phi}; for u = F(x/rho) the hats rho^2 R3 are the hand entries "
          f"(P = -(F'^2 + F F''), Q = -eta w/2, Z = -w/2, Y = -(eta F'^2 + F w/2), h = eta^2 F'^2/2, w = F' + eta F''): {ok_b}; "
          f"8 det of the hats equals det_classify.conical_N(): {ok_c} and its theta-form equals A0 + nu^2 A1 + nu^4 A2: {ok_d}")


# ---------------------------------------------------------------------------------------------------------------
# C2 factor
# ---------------------------------------------------------------------------------------------------------------
def c2_factor():
    A, Q, Z, B, Y, h = sp.symbols("A Q Z B Y h")
    R3 = sp.Matrix([[A, Q, Z], [Q, B, Y], [Z, Y, h]])
    pr = pair(R3, bad=(MUT == "fac-pivot"))
    L2, L1 = sp.Matrix(pr["L2"]), sp.Matrix(pr["L1"])
    Dd = R3.det()
    diff = R3 - (h * L2 * L2.T + pr["S11"] * L1 * L1.T)
    want = sp.zeros(3, 3)
    want[0, 0] = Dd / (h * pr["S11"])
    ok_a = all(zero(e) for e in (diff - want))
    xi = sp.Matrix(sp.symbols("xi0 xi1 xi2"))
    kmx = ((L2.T * xi)[0] + sp.Symbol("w") * (L1.T * xi)[0]) * ((L2.T * xi)[0] - sp.Symbol("w") * (L1.T * xi)[0])
    ok_b = zero((h * kmx.subs(sp.Symbol("w"), sp.sqrt(pr["w2"])) - (xi.T * R3 * xi)[0] + Dd / (h * pr["S11"]) * xi[0]**2))
    # E, B against a direct derivative of the explicit covector, exact points, a generic polynomial shift
    uu = (x**3 + 2 * x**2 * rho - x * rho**2 + 3 * rho**3 + 5 * x * rho + 2 * x - rho) / 10
    R3u = printed_block(uu, lambda e: sp.diff(e, x), lambda e: sp.diff(e, rho), rho)
    p2 = pair(R3u)
    E, Bq = EB(p2["L2"], p2["L1"], p2["w2"], uu, lambda f: sp.diff(f, x), lambda f: sp.diff(f, rho),
               drop_cross=(MUT == "eb-cross"))
    w = sp.sqrt(p2["w2"])
    ok_c, npts = True, 0
    for xv, rv in ((R(3, 2), R(2, 3)), (R(-1, 2), 1), (4, R(7, 3)), (R(1, 3), R(5, 2))):
        pt = {x: xv, rho: rv}
        if not (p2["w2"].subs(pt) > 0 and p2["h"].subs(pt) != 0):
            continue
        npts += 1
        for s in (1, -1):
            a = [p2["L2"][i] + s * w * p2["L1"][i] for i in range(3)]
            kc = [a[0] + a[1] * uu, a[1], a[2]]
            Od = direct_O(kc).subs(pt)
            Of = (E + s * w * Bq).subs(pt)
            ok_c &= zero(Od - Of)
    ok_c &= npts >= 2
    check("factor", ok_a and ok_b and ok_c,
          f"R3 - (h L2 L2 + S11 L1 L1) = diag(D/(h S11), 0, 0) for a symbolic block: {ok_a}; h (L2 + wL1)(L2 - wL1) = R3(xi, xi) "
          f"up to that term: {ok_b}; the coefficient of k ^ dk for k = L2 +- w L1 from direct derivatives equals E +- w B at "
          f"{npts} exact points of a polynomial shift: {ok_c}")


# ---------------------------------------------------------------------------------------------------------------
# C3 planted_bessel
# ---------------------------------------------------------------------------------------------------------------
JETS_B = [(2, 1, R(5, 7)), (6, 17, R(5, 7)), (3, R(7, 2), R(2, 3)), (-6, 7, R(3, 11)), (-2, 1, R(4, 39))]


def O_closed(s, eps, G, W, r, cc):
    """bessel_closure.md: O_k (s = 1) and O_m (s = -1) on the ODE."""
    return G * (G**2 + 4 * cc**2 + s * (5 * cc * eps * W - 2 * cc * G * r / W))


def c3_planted_bessel():
    c = sp.Symbol("c", real=True)
    g = sp.Function("g")(rho)
    u = c * x + g
    Rc = ricci(shift_metric(u), X4)
    R3 = frame_block(Rc, u)
    pr = pair(R3)
    E, Bq = EB(pr["L2"], pr["L1"], pr["w2"], u, lambda f: sp.diff(f, x), lambda f: sp.diff(f, rho))
    g1, g2, g3 = sp.diff(g, rho), sp.diff(g, rho, 2), sp.diff(g, rho, 3)
    ok_E, ok_w, ok_O, rows = True, True, True, []
    for eps in (1, -1):
        e = -eps if MUT == "bes-ode" else eps
        r2 = e * (g1**2 + 2 * c**2) - g1 / rho
        r3 = sp.diff(r2, rho).subs(g2, r2)

        def red(ex, r2=r2, r3=r3):
            return sp.simplify(ex.subs(g3, r3).subs(g2, r2))
        Gsym = sp.Symbol("Gsym")
        Ee, Be, w2e, he = (red(ex).subs(g1, Gsym) for ex in (E, Bq, pr["w2"], pr["h"]))
        factor_sum = (g1**2 + (2 if MUT == "bes-sum" else 4) * c**2)
        ok_E &= zero(4 * he * Ee - 2 * Gsym * factor_sum.subs(g1, Gsym))
        ok_w &= zero(w2e - (Gsym**2 + 2 * c**2) / Gsym**2)
        for cc, gv, rv in JETS_B:
            pt = {c: cc, Gsym: gv, rho: rv}
            Wv = sp.sqrt(gv**2 + 2 * cc**2)
            wv = Wv / gv
            hv = he.subs(pt)
            Op = sp.simplify(2 * hv * (Ee.subs(pt) + wv * Be.subs(pt)))
            Om = sp.simplify(2 * hv * (Ee.subs(pt) - wv * Be.subs(pt)))
            ok_k = sp.simplify(O_closed(1, eps, gv, Wv, 1 / rv, cc))
            ok_m = sp.simplify(O_closed(-1, eps, gv, Wv, 1 / rv, cc))
            same = (zero(Op - ok_k) and zero(Om - ok_m)) or (zero(Op - ok_m) and zero(Om - ok_k))
            ok_O &= same
            if eps == 1:
                rows.append((cc, gv, str(rv), sp.nsimplify(Op), sp.nsimplify(Om)))
    print("  (c, g', rho, O+, O-) at eps = +1; eps = -1 swaps or negates the pair as bessel_closure.md's table:")
    for rw in rows:
        print("   ", rw)
    check("planted_bessel", ok_E and ok_w and ok_O,
          f"u = c x + g(rho), own Ricci, the same pair() and EB(): on the ODE (eps = +-1) 4 h E = 2 g'(g'^2 + 4 c^2) exactly: "
          f"{ok_E}; w^2 = (g'^2 + 2 c^2)/g'^2: {ok_w}; at {len(JETS_B)} exact jets {{O+, O-}} = {{O_k, O_m}} of bessel_closure.md: {ok_O}")


# ---------------------------------------------------------------------------------------------------------------
# C4 planted_pairs
# ---------------------------------------------------------------------------------------------------------------
def theta_comps(K3, u):
    """Coordinate covector (K_t, K_x, K_rho) as components on (th0, th1, th2)."""
    return [K3[0] - u * K3[1], K3[1], K3[2]]


def run_pair(k3, m3, u, pivot=1):
    """R3 = (k m + m k)/2 from a coordinate pair, then pair(), EB(), O+ and O- (exact, w2 a perfect square)."""
    kk, mm = sp.Matrix(theta_comps(k3, u)), sp.Matrix(theta_comps(m3, u))
    R3 = ((kk * mm.T + mm * kk.T) / 2).applyfunc(sp.simplify)
    pr = pair(R3, pivot)
    E, Bq = EB(pr["L2"], pr["L1"], pr["w2"], u, lambda f: sp.diff(f, x), lambda f: sp.diff(f, rho))
    E, Bq = sp.simplify(E), sp.simplify(Bq)
    w = sp.simplify(sp.sqrt(sp.simplify(pr["w2"])))
    h = pr["h"]
    return sp.simplify(2 * h * (E + w * Bq)), sp.simplify(2 * h * (E - w * Bq))


def c4_planted_pairs():
    c = sp.Symbol("c", real=True)
    g = sp.Function("g")(rho)
    u = c * x + g
    chi = c * x + g
    one = sp.Integer(1)
    # P1: closed (a, b) = (d rho, dt), k = a + b, m = a - b
    O1 = run_pair([one, 0, one], [-one, 0, one], u, pivot=0)
    ok1 = all(sp.simplify(e) == 0 for e in O1)
    # P2: k = e^-chi d(t + x + rho), m = e^chi d(t - x + rho^2/2): both closed after the factors
    mfac = (x if MUT == "plant-pass" else rho)
    k2 = [sp.exp(-chi), sp.exp(-chi), sp.exp(-chi)]
    m2 = [sp.exp(chi), -sp.exp(chi), sp.exp(chi) * (rho if mfac == rho else x)]
    if MUT == "plant-pass":
        m2 = [sp.exp(chi), -sp.exp(chi), sp.exp(chi) * x]  # m ^ dm = e^2chi (dt - dx + x d rho) ^ dx ^ d rho != 0
    O2 = run_pair(k2, m2, u)
    ok2 = all(sp.simplify(e) == 0 for e in O2)
    # P3: (a, b) = (dt, x d rho): k = dt + x d rho, m = dt - x d rho, O(k) = 1, O(m) = -1, so the pair gives 2 (m2/k2) O(k) and
    # 2 (k2/m2) O(m) = -2 and +2 (R3 = (k m + m k)/2 has h = k_rho m_rho; the pair has th2-component sqrt(2h))
    b3 = rho if MUT == "plant-fail" else x
    k3, m3 = [one, 0, b3], [one, 0, -b3]
    O3 = run_pair(k3, m3, u, pivot=0)
    dk = direct_O([k3[0], k3[1], k3[2]])
    dm = direct_O([m3[0], m3[1], m3[2]])
    want = {sp.simplify(2 * (m3[2] / k3[2]) * dk), sp.simplify(2 * (k3[2] / m3[2]) * dm)}
    ok3 = {sp.simplify(e) for e in O3} == want and want == {-2, 2}
    check("planted_pairs", ok1 and ok2 and ok3,
          f"through pair() and EB() with u = c x + g(rho): the closed (d rho, dt) gives (O+, O-) = {tuple(O1)}: {ok1}; the "
          f"boosted closed pair k = e^-chi d(t + x + rho), m = e^chi d(t - x + rho^2/2), chi = c x + g gives {tuple(O2)}: {ok2}; "
          f"the non-integrable (dt, x d rho) gives {{O+, O-}} = {set(O3)} against the predicted {{-2, 2}}: {ok3}")


# ---------------------------------------------------------------------------------------------------------------
# C5 series_resid
# ---------------------------------------------------------------------------------------------------------------
KREC = 13


def c5_series_resid():
    G = tweak(formal_F(KREC), {"ser-b8": "b8", "ser-a2": "a2"}.get(MUT))
    H = hat_series(G)
    A, Q, Z, B, Y, h = (H[k] for k in ("A", "Q", "Z", "B", "Y", "h"))
    D = A * (B * h - Y * Y) - Q * (Q * h - Y * Z) + Z * (Q * Y - B * Z)
    ok_zero = not D.d
    ok_prec = D.prec >= 18
    hv, S11v = h.val(), None
    ob = obstruction_series(G)
    lead_h = ob["h"].d.get((4, 0))
    lead_S = ob["S11"].d.get((2, 0))
    lead_w2 = ob["w2"].d.get((-2, 0))
    ok_sign = (ob["h"].val() == 4 and lead_h == 8 * Fi**2 and ob["S11"].val() == 2 and lead_S == -2 * Fi**2
               and ob["w2"].val() == -2 and lead_w2 == K(R(1, 4)))
    check("series_resid", ok_zero and ok_prec and ok_sign,
          f"the K = {KREC} series: det of the hats of R3 has no nonzero coefficient below nu^{D.prec}: {ok_zero} (lowest nonzero "
          f"order {D.val() if D.d else None}; known to {D.prec} >= 18: {ok_prec}); signature: h = 8 F_inf^2 nu^4 + ... > 0, S11 = -2 F_inf^2 nu^2 + ... < 0, "
          f"w^2 = nu^-2/4 + ... > 0 for every real F_inf != 0: {ok_sign}")


# ---------------------------------------------------------------------------------------------------------------
# C6 obstruction
# ---------------------------------------------------------------------------------------------------------------
def c6_obstruction():
    G = formal_F(KREC)
    ob = obstruction_series(G)
    Op, Om = ob["Op"], ob["Om"]
    sgn = -1 if MUT == "obs-sign" else 1
    lead_p, lead_m = -64 * Fi**3 * sgn, 64 * Fi * sgn
    low_p = Op.val() == 4 and all(j == 0 for (n, j) in Op.d if n == 4) and Op.d.get((4, 0)) == lead_p
    low_m = Om.val() == 4 and all(j == 0 for (n, j) in Om.d if n == 4) and Om.d.get((4, 0)) == lead_m
    nuC = not any(v.as_expr().has(sp.Symbol("C")) for (n, j), v in Op.d.items() if n == 4) and \
        not any(v.as_expr().has(sp.Symbol("C")) for (n, j), v in Om.d.items() if n == 4)
    sumc = (Op + Om).d.get((4, 0))
    difc = (Op - Om).d.get((4, 0))
    ok_sd = sumc == -64 * Fi * (Fi**2 - 1) * sgn and difc == -64 * Fi * (Fi**2 + 1) * sgn
    ok_prec = Op.prec >= 14 and Om.prec >= 14
    print("  rho^3 O+ (k ^ dk), series in nu = 1/eta, T = ln eta:")
    Op.show(10, "    ")
    print("  rho^3 O- (m ^ dm):")
    Om.show(10, "    ")
    print("  rho^3 (O+ + O-) = 4 h E:")
    (Op + Om).show(8, "    ")
    check("obstruction", low_p and low_m and nuC and ok_sd and ok_prec,
          f"K = {KREC} series, own pair: rho^3 O+ = {lead_p.as_expr()} nu^4 + O(nu^6 ln eta): {low_p}; rho^3 O- = "
          f"{lead_m.as_expr()} nu^4 + O(nu^6 ln eta): {low_m}; C does not enter at nu^4: {nuC}; sum {sumc.as_expr()}, difference "
          f"{difc.as_expr()} (the sum has the zeros F_inf = +-1 at this order, the difference none): {ok_sd}; known below "
          f"nu^{min(Op.prec, Om.prec)}: {ok_prec}")


# ---------------------------------------------------------------------------------------------------------------
# C7 truncation
# ---------------------------------------------------------------------------------------------------------------
def c7_truncation():
    ref = obstruction_series(formal_F(KREC))
    ks = [4, 6, 9, 13, 17]
    rows, ok = [], True
    for k in ks:
        G = tweak(formal_F(k), "b8" if (MUT == "trunc-b" and k == 9) else None)
        ob = obstruction_series(G)
        same = True
        for nm in ("Op", "Om"):
            a, b = ob[nm], ref[nm]
            lim = min(a.prec, b.prec)
            same &= {kk: v for kk, v in a.d.items() if kk[0] < lim} == {kk: v for kk, v in b.d.items() if kk[0] < lim}
        ok &= same and ob["Op"].prec == k + 1 and ob["Om"].prec == k + 1
        rows.append(f"K = {k}: known below nu^{ob['Op'].prec}, agrees with K = {KREC} where both are known: {same}")
    # what nu^4 rests on: a_{2,0} = -2 F_inf, a_{4,0} = C and a_{4,1} = Bb free
    Gf = Ls({(2, 0): -2 * Fi, (4, 0): C, (4, 1): Bb}, 5) + Fi
    obf = obstruction_series(Gf)
    cp, cm = obf["Op"].d.get((4, 0)), obf["Om"].d.get((4, 0))
    ok_rest = (cp == 16 * (Bb - 5 * Fi**3 - 7 * Fi) and cm == 64 * Fi and obf["Op"].prec == 5 and obf["Om"].prec == 5)
    sub = cp.as_expr().subs(sp.Symbol("Bb"), sp.Symbol("Fi") * (sp.Symbol("Fi")**2 + 7))
    ok_rest &= sp.simplify(sub + 64 * sp.Symbol("Fi")**3) == 0
    check("truncation", ok and ok_rest,
          "; ".join(rows) + f". With only a_{{2,0}} = -2 F_inf, a_{{4,0}} = C, a_{{4,1}} = Bb free and nothing beyond nu^4: "
          f"the nu^4 coefficient of O- is {cm.as_expr()} (no C, no Bb) and of O+ is {cp.as_expr()} (no C; at Bb = F_inf (F_inf^2 + "
          f"7) it is -64 F_inf^3): {ok_rest}")


# ---------------------------------------------------------------------------------------------------------------
# C8 zero_set
# ---------------------------------------------------------------------------------------------------------------
def c8_zero_set():
    Fv = sp.Symbol("Fv", real=True)
    cp, cm = -64 * Fv**3, 64 * Fv
    s = -64 * Fv * (Fv**2 - 1)
    d = -64 * Fv * (Fv**2 + 1)
    if MUT == "zset-sum":
        s = -64 * Fv * (Fv**2 + 1)
    rp, rm = sp.real_roots(sp.Poly(cp, Fv)), sp.real_roots(sp.Poly(cm, Fv))
    rs, rd = sp.real_roots(sp.Poly(s, Fv)), sp.real_roots(sp.Poly(d, Fv))
    ok = set(rp) == {0} and set(rm) == {0} and set(rs) == {-1, 0, 1} and set(rd) == {0}
    G = formal_F(KREC)
    ob = obstruction_series(G)
    c4p, c4m = ob["Op"].d[(4, 0)].as_expr(), ob["Om"].d[(4, 0)].as_expr()
    ok &= sp.simplify(c4p.subs(sp.Symbol("Fi"), Fv) - cp) == 0 and sp.simplify(c4m.subs(sp.Symbol("Fi"), Fv) - cm) == 0
    # the values at the F_inf = +-1 zeros of the sum
    at1 = (cp.subs(Fv, 1), cm.subs(Fv, 1), cp.subs(Fv, -1), cm.subs(Fv, -1))
    ok &= at1 == (-64, 64, 64, -64)
    check("zero_set", ok,
          f"leading coefficients -64 F^3 and 64 F: real zeros {sorted(rp)} and {sorted(rm)}, so only F_inf = 0, which is outside the "
          f"family; sum -64 F (F^2 - 1): zeros {sorted(rs)}; difference -64 F (F^2 + 1): zeros {sorted(rd)}; at F_inf = +-1 the "
          f"pair (O+, O-) is {at1[:2]} and {at1[2:]}, each nonzero")


# ---------------------------------------------------------------------------------------------------------------
# C9 jets_num
# ---------------------------------------------------------------------------------------------------------------
mp.mp.dps = 40
NUM = {}


def jets_setup():
    if NUM:
        return NUM
    H = hats().subs(rho, 1)
    pr = pair(H)
    E, Bq = EB(pr["L2"], pr["L1"], pr["w2"], F0,
               Deta, lambda f: -eta * Deta(f))
    h = pr["h"]
    Nj = sp.expand(8 * H.det())
    N3 = -(sp.diff(Nj, eta) + (-1 if MUT == "jets-f3" else 1) * (F1 * sp.diff(Nj, F0) + F2 * sp.diff(Nj, F1))) / sp.diff(Nj, F2)
    args = (eta, F0, F1, F2, F3)
    NUM["E"] = sp.lambdify(args, E, "mpmath", cse=True)
    NUM["B"] = sp.lambdify(args, Bq, "mpmath", cse=True)
    NUM["w2"] = sp.lambdify(args, pr["w2"], "mpmath", cse=True)
    NUM["h"] = sp.lambdify(args, h, "mpmath", cse=True)
    NUM["N3"] = sp.lambdify((eta, F0, F1, F2), N3, "mpmath", cse=True)
    NUM["N"] = sp.lambdify((eta, F0, F1, F2), Nj, "mpmath", cse=True)
    NUM["dN2"] = sp.lambdify((eta, F0, F1, F2), sp.diff(Nj, F2), "mpmath", cse=True)
    return NUM


def jets_O(Nm, e, f0, f1, f2):
    """O+ and O- (rho^3 normalized) from the exact jets, with F''' from N_eta + F' N_F + F'' N_F' = 0."""
    f3 = Nm["N3"](e, f0, f1, f2)
    args = (e, f0, f1, f2, f3)
    w = mp.sqrt(Nm["w2"](*args))
    h = Nm["h"](*args)
    E, B = Nm["E"](*args), Nm["B"](*args)
    return 2 * h * (E + w * B), 2 * h * (E - w * B)


def q_root(Nm, Gv, pv, n):
    """Root of N(eta = 1/n, F, nu p, nu^2 (q - p)) = 0 in q near q = -p^2/(2 G nu^2), by Newton (own N from the hats)."""
    e = 1 / n
    q = -pv**2 / (2 * Gv * n**2)
    for _ in range(200):
        f2 = n**2 * (q - pv)
        dq = Nm["N"](e, Gv, n * pv, f2) / (Nm["dN2"](e, Gv, n * pv, f2) * n**2)
        q -= dq
        if abs(dq) <= mp.mpf(10) ** (-mp.mp.dps + 8) * abs(q):
            return q
    raise RuntimeError("Newton did not converge")


CASES = [(R(1), R(0)), (R(-1), R(2)), (R(1, 3), R(-1)), (R(2), R(1, 2))]


def series_value(ser, fi, c, e):
    f = ser.at(fi, c)
    return f(1 / mp.mpf(e), mp.log(e))


def c9_jets_num():
    Nm = jets_setup()
    G13 = formal_F(KREC)
    ob = obstruction_series(G13)
    Gf = G13.at
    pser = G13.Dt()
    e1 = mp.mpf(1000)
    t1 = mp.log(e1)
    rows, ok, worst = [], True, mp.mpf(0)
    for fi, cc in CASES:
        y0 = [Gf(fi, cc)(1 / e1, t1), pser.at(fi, cc)(1 / e1, t1)]
        sol = mp.odefun(lambda tau, y: [-v for v in (y[1], q_root(Nm, y[0], y[1], mp.e ** (-(t1 - tau))))], 0, y0,
                        tol=mp.mpf(10) ** -24, degree=12)
        for e2 in (200, 100):
            y = sol(t1 - mp.log(e2))
            n2 = mp.mpf(1) / e2
            qv = q_root(Nm, y[0], y[1], n2)
            f1, f2 = n2 * y[1], n2**2 * (qv - y[1])
            Op, Om = jets_O(Nm, mp.mpf(e2), y[0], f1, f2)
            Sp, Sm = series_value(ob["Op"], fi, cc, e2), series_value(ob["Om"], fi, cc, e2)
            rp, rm = abs(Op - Sp) / abs(Sp), abs(Om - Sm) / abs(Sm)
            worst = max(worst, rp, rm)
            ok &= rp <= mp.mpf("1e-8") and rm <= mp.mpf("1e-8")
            rows.append(f"(F_inf, C) = ({fi}, {cc}), eta = {e2}: O+ = {mp.nstr(Op, 10)} (series {mp.nstr(Sp, 10)}), O- = "
                        f"{mp.nstr(Om, 10)} (series {mp.nstr(Sm, 10)}), relative differences {mp.nstr(rp, 2)}, {mp.nstr(rm, 2)}")
    for rw in rows:
        print("   ", rw)
    check("jets_num", ok,
          f"N = 0 (own N from the hats) integrated inward from the K = {KREC} series at eta = 1000 with odefun (tolerance 1e-24, 40 "
          f"digits); F''' from N_eta + F' N_F + F'' N_F' = 0; O+ and O- from the exact-jet formula agree with the series to "
          f"1e-8 relative at eta = 200, 100 for 4 (F_inf, C) (worst {mp.nstr(worst, 3)}): {ok}")


# ---------------------------------------------------------------------------------------------------------------
# C10 coord_num, C11 mirror
# ---------------------------------------------------------------------------------------------------------------
def explicit_u(fi, cc, mirror=False):
    """u(x, rho) = F(x/rho) (or F(-x/rho)) from the K = 13 series, as exact sympy derivatives lambdified to mpmath."""
    G = formal_F(KREC)
    ex = 0
    s = sp.Symbol("s", positive=True)
    sub = {sp.Symbol("Fi"): fi, sp.Symbol("C"): cc, sp.Symbol("Bb"): 0}
    for (n, j), v in G.d.items():
        co = v.as_expr().subs(sub)
        ex += co * s ** (-n) * sp.log(s) ** j
    ex = ex.subs(s, (-x if mirror else x) / rho)
    if MUT == "mirror-f" and mirror:
        ex = -ex
    ders = [ex, sp.diff(ex, x), sp.diff(ex, rho), sp.diff(ex, x, 2), sp.diff(ex, x, rho), sp.diff(ex, rho, 2)]
    return sp.lambdify((x, rho), ders, "mpmath")


def coord_cov(fu, xv, rv, sgn, bad=False):
    """Coordinate components (k_t, k_x, k_rho) of k = u_rho (L2 + sgn w L1) at (x, rho), numerically."""
    u, ux, ur, uxx, uxr, urr = fu(xv, rv)
    P = -(u * uxx + ux**2)
    Q = -(urr + ur / rv) / 2
    Z = uxr / 2
    Y = u * uxr / 2 + ux * ur
    h = ur**2 / 2
    A, B = P - h, -P - h
    S01, S11 = Q - Z * Y / h, B - Y**2 / h
    w = mp.sqrt(-S11 / h)
    a = [Z / h + sgn * w * S01 / S11, Y / h + sgn * w, mp.mpf(1)]
    a = [ur * c for c in a]
    ut = -u if bad else u
    return [a[0] + a[1] * ut, a[1], a[2]]


def coord_O(fu, xv, rv, sgn, bad=False):
    f = lambda i: (lambda xx, rr: coord_cov(fu, xx, rr, sgn, bad)[i])  # noqa: E731
    kt, kx, kr = coord_cov(fu, xv, rv, sgn, bad)
    dkr_x = mp.diff(f(2), (xv, rv), (1, 0))
    dkx_r = mp.diff(f(1), (xv, rv), (0, 1))
    dkt_r = mp.diff(f(0), (xv, rv), (0, 1))
    dkt_x = mp.diff(f(0), (xv, rv), (1, 0))
    return kt * (dkr_x - dkx_r) + kx * dkt_r - kr * dkt_x


def c10_coord_num():
    ob = obstruction_series(formal_F(KREC))
    rows, ok, worst = [], True, mp.mpf(0)
    for fi, cc in CASES:
        fu = explicit_u(fi, cc)
        for e in (200, 100):
            rv = mp.mpf(1) / 2
            xv = e * rv
            bad = MUT == "coord-u"
            Op, Om = coord_O(fu, xv, rv, 1, bad), coord_O(fu, xv, rv, -1, bad)
            Sp, Sm = series_value(ob["Op"], fi, cc, e) / rv**3, series_value(ob["Om"], fi, cc, e) / rv**3
            rp, rm = abs(Op - Sp) / abs(Sp), abs(Om - Sm) / abs(Sm)
            worst = max(worst, rp, rm)
            ok &= rp <= mp.mpf("1e-8") and rm <= mp.mpf("1e-8")
            rows.append(f"(F_inf, C) = ({fi}, {cc}), eta = {e}, rho = 1/2: O+ = {mp.nstr(Op, 10)} (series {mp.nstr(Sp, 10)}), O- = "
                        f"{mp.nstr(Om, 10)} (series {mp.nstr(Sm, 10)}), relative differences {mp.nstr(rp, 2)}, {mp.nstr(rm, 2)}")
    for rw in rows:
        print("   ", rw)
    check("coord_num", ok,
          f"k = u_rho (L2 +- w L1) built numerically from u(x, rho) = F(x/rho) (the K = {KREC} series, exact derivatives), k ^ dk from "
          f"mpmath numerical derivatives of the components at 40 digits, times rho^3 = 1/8: agrees with the series to 1e-8 "
          f"relative at 8 points (worst {mp.nstr(worst, 3)}): {ok}")


def c11_mirror():
    rows, ok = [], True
    for fi, cc in CASES[:3]:
        fp, fm = explicit_u(fi, cc), explicit_u(fi, cc, mirror=True)
        for e in (200, 100):
            rv = mp.mpf(1) / 2
            xv = e * rv
            a = sorted([coord_O(fp, xv, rv, 1), coord_O(fp, xv, rv, -1)])
            b = sorted([coord_O(fm, -xv, rv, 1), coord_O(fm, -xv, rv, -1)])
            rel = max(abs(a[0] - b[0]) / abs(a[0]), abs(a[1] - b[1]) / abs(a[1]))
            ok &= rel <= mp.mpf("1e-12")
            rows.append(f"(F_inf, C) = ({fi}, {cc}), |eta| = {e}: {{O+, O-}} at +eta {[mp.nstr(v, 8) for v in a]}, at -eta of F(-eta) "
                        f"{[mp.nstr(v, 8) for v in b]}, relative difference {mp.nstr(rel, 2)}")
    for rw in rows:
        print("   ", rw)
    check("mirror", ok,
          "u~(x, rho) = F(-x/rho) is the image of u under (t, x) -> (-t, -x) (an isometry that keeps dt ^ dx ^ d rho and the th2 "
          "normalization), so the unordered pair {O+, O-} at -x equals the pair at +x to 1e-12 relative for 3 (F_inf, C) "
          f"at |eta| = 200, 100: {ok}")


CHECKS = [("ricci", c1_ricci), ("factor", c2_factor), ("planted_bessel", c3_planted_bessel), ("planted_pairs", c4_planted_pairs),
          ("series_resid", c5_series_resid), ("obstruction", c6_obstruction), ("truncation", c7_truncation),
          ("zero_set", c8_zero_set), ("jets_num", c9_jets_num), ("coord_num", c10_coord_num), ("mirror", c11_mirror)]


def main():
    t0 = time.time()
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        sys.exit(2)
    for name, fn in CHECKS:
        if wanted(name):
            t1 = time.time()
            fn()
            print(f"  ({time.time() - t1:.0f} s)", flush=True)
    failed = [n for n, ok in RESULTS if not ok]
    print(f"\nchecks: {len(RESULTS) - len(failed)} passed, {len(failed)} failed {failed}. {time.time() - t0:.0f} s")
    if MUT is not None:
        want = MUTATIONS[MUT][0]
        print(f"control {MUT}: target checks {want}, fired {[n for n in want if n in failed]}")
    return failed


if __name__ == "__main__":
    failed = main()
    controls_ok = True
    if MUT is None and "no-controls" not in OPTS and ONLY is None:
        print("\n== Controls: each mutation must make its target checks fail, and no others ==", flush=True)
        for name, (want, what) in MUTATIONS.items():
            args = [sys.executable, __file__, f"--mutate={name}"]
            if not any(w in NUMERIC for w in want):
                args.append("--skip-num")
            p = subprocess.run(args, capture_output=True, text=True)
            if "logdir" in OPTS:
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.log"), "w") as fh:
                    fh.write(p.stdout + p.stderr)
                with open(os.path.join(OPTS["logdir"], f"ctl_{name}.rc"), "w") as fh:
                    fh.write(f"{p.returncode}\n")
            fails = [ln.split(":")[0][7:] for ln in p.stdout.splitlines() if ln.startswith("[FAIL]")]
            fired = all(w in fails for w in want) and p.returncode == 1
            extra = [f for f in fails if f not in want and f not in failed]
            controls_ok &= fired and not extra
            print(f"[{'FIRED' if fired and not extra else 'SILENT' if not fired else 'EXTRA'}] --mutate={name} ({what}): exit "
                  f"{p.returncode}, failed {fails}", flush=True)
            if p.returncode not in (0, 1):
                print(p.stderr[-2000:])
        print(f"controls: {'all fired on target only' if controls_ok else 'SOME DID NOT FIRE ON TARGET ONLY'}")
    sys.exit(0 if not failed and controls_ok else 1)
