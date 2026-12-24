#!/usr/bin/env python3
"""ellis_qnm2: an independent code for the near-cut zeros of #272 (issue #292).

A Leaver-type series about the throat. Y = Phi(x) h(u), x = 1/r, u = 1 - x/x0; h's Taylor series about the throat
u = 0 has a recurrence whose minimal solution is the outgoing one (analytic in W on the sheet cut along the negative
real axis). The zero condition is the residual of the truncated recurrence. No integrator, no contour rotation.

  python3 ellis_qnm2.py run [--groups=SYM,BG,ENG,PT,TAIL,ANCHOR,ZERO,BLIND,WIND] [--mutate=NAME]
  python3 ellis_qnm2.py conv                           (a table of the zeros against N and the precision; no verdict)

Exit 1 when a check fails. Design and criteria: ellis_qnm2.md, section "Design".
"""
import sys, os, re, time, math
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATIONS = ("wrong_p", "bg_exponent", "engine_q", "engine_B", "pt_V", "pt_parity", "tail_nu", "trunc", "parity_swap", "wind_shift")
MUTATE = None
RESULTS = []
T0 = time.time()


def out(s):
    print(s, flush=True)


def check(name, ok, msg):
    RESULTS.append((name, bool(ok)))
    out("%s    %s: %s" % ("PASS" if ok else "FAIL", name, msg))


def mut(name):
    return MUTATE == name


# ---------------------------------------------------------------- symbolic: the field equations -------------
t_, l_, eps_ = sp.symbols("t l epsilon")
_RIC = {}


def ricci(n):
    """Ricci tensor of -e^{2 eps N} dt^2 + e^{2 eps L} dl^2 + (r0 + eps Y)^2 dOmega_n, background and first order.
    Components tt, tl, ll, and the angular one divided by rho^2 (call it 'ab')."""
    if n in _RIC:
        return _RIC[n]
    th = sp.symbols("th1:%d" % (n + 1))
    N = sp.Function("N")(t_, l_)
    L = sp.Function("L")(t_, l_)
    Y = sp.Function("Y")(t_, l_)
    r0 = sp.Function("r0")(l_)
    rho = r0 + eps_ * Y
    co = [t_, l_] + list(th)
    gd = [-sp.exp(2 * eps_ * N), sp.exp(2 * eps_ * L)]
    s = 1
    for i in range(n):
        gd.append(rho ** 2 * s)
        s = s * sp.sin(th[i]) ** 2
    g = sp.diag(*gd)
    gi = sp.diag(*[1 / v for v in gd])
    D = len(co)
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], co[c]) + sp.diff(g[d, c], co[b]) - sp.diff(g[b, c], co[d])) for d in range(D)) / 2
             for c in range(D)] for b in range(D)] for a in range(D)]

    def Ric(b, c):
        e = 0
        for a in range(D):
            e += sp.diff(Gam[a][b][c], co[a]) - sp.diff(Gam[a][b][a], co[c])
            for d in range(D):
                e += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
        return e

    res = {}
    for name, (b, c) in {"tt": (0, 0), "tl": (0, 1), "ll": (1, 1), "ab": (2, 2)}.items():
        e = Ric(b, c)
        if name == "ab":
            e = e / rho ** 2
        res[name] = (sp.simplify(e.subs(eps_, 0)), sp.simplify(sp.diff(e, eps_).subs(eps_, 0)))
    _RIC[n] = (res, (N, L, Y, r0))
    return _RIC[n]


Rs, ws = sp.symbols("R w", positive=True)


def reduce_w(e, n):
    """reduce a rational function of R, w modulo w^2 = 1 - R^(-2(n-1)); returns (numerator remainder, denominator)"""
    e = sp.together(e)
    num, den = sp.fraction(e)
    num = sp.expand(num)
    c = 1 - Rs ** (-2 * (n - 1))
    rem = sp.rem(sp.Poly(num, ws), sp.Poly(ws ** 2 - c, ws)).as_expr()
    return sp.simplify(rem), den


def bg_rules(e, n):
    """r0 -> R, r0' -> w, r0'' and r0''' from r0'' = (n-1) r0^(1-2n)"""
    r0 = sp.Function("r0")(l_)
    e = e.subs(sp.diff(r0, l_, 3), (n - 1) * (1 - 2 * n) * r0 ** (-2 * n) * sp.diff(r0, l_))
    e = e.subs(sp.diff(r0, l_, 2), (n - 1) * r0 ** (1 - 2 * n))
    return e.subs(sp.diff(r0, l_), ws).subs(r0, Rs)


def derive_operator(n):
    """From the linearized field equations (L = Y'/r0' + g, N = L - nY/r0 + c, the integrals of E1tl and of the
    scalar equation) return p, q, and the coefficient of g in Y_tt = Y'' - p Y' + q Y + gc * g, as functions of R, w."""
    res, (N, L, Y, r0) = ricci(n)
    g = sp.Function("g")(l_)
    c = sp.Function("c")(t_)
    Ls = sp.diff(Y, l_) / sp.diff(r0, l_) + g
    Ns = Ls - n * Y / r0 + c
    ab = sp.simplify(res["ab"][1].subs({L: Ls, N: Ns}).doit())
    Ytt = sp.diff(Y, t_, 2)
    eq = sp.expand(ab * r0)
    assert sp.simplify(eq.coeff(Ytt)) == 1
    rest = sp.expand(eq - Ytt)
    Y2, Y1 = sp.diff(Y, l_, 2), sp.diff(Y, l_)
    a2, a1 = rest.coeff(Y2), rest.coeff(Y1)
    a0 = rest.subs({Y2: 0, Y1: 0}).coeff(Y)
    gt = sp.expand(rest.subs({Y2: 0, Y1: 0, Y: 0}))
    red = lambda e: reduce_w(bg_rules(e, n), n)
    return {"a2": red(a2), "p": red(a1), "q": red(-a0), "g": red(-gt), "ab_sub": ab, "Ls": Ls, "Ns": Ns, "fs": (N, L, Y, r0, g, c)}


def note_pq(n):
    """The operator as #272's note writes it: p = 2 r0''/r0' + n r0'/r0, q = n r0'^2/r0^2 + r0''/r0"""
    rp = (n - 1) * Rs ** (1 - 2 * n)
    npp = n + 1 if mut("wrong_p") else n
    return 2 * rp / ws + npp * ws / Rs, n * ws ** 2 / Rs ** 2 + rp / Rs


def zero_after_reduce(e, n):
    num, den = reduce_w(e, n)
    return sp.simplify(num) == 0


def sym_checks(ns=(2, 3)):
    out("== symbolic: the background and the operator, derived from the field equations (sympy)")
    for n in ns:
        res, (N, L, Y, r0) = ricci(n)
        ab0, ll0 = res["ab"][0], res["ll"][0]
        # R_ab = 0 fixes r0'' ; the first integral F = r0'^2 - 1 + r0^(-2(n-1)) obeys F' = -2(n-1)(r0'/r0) F
        r2 = sp.symbols("r2")
        r0f = sp.Function("r0")(l_)
        ab_s = sp.simplify(ab0.subs(sp.diff(r0f, l_, 2), r2)).subs(sp.diff(r0f, l_), ws).subs(r0f, Rs)
        r2sol = sp.solve(ab_s, r2)[0]
        ex = 2 * n if mut("bg_exponent") else 2 * (n - 1)
        F = ws ** 2 - 1 + Rs ** (-ex)
        dF = 2 * ws * r2sol - ex * Rs ** (-ex - 1) * ws
        resid = sp.simplify(dF + 2 * (n - 1) * (ws / Rs) * F)
        # R_ll = -2 phi'^2 with phi' = C/r0^n needs C^2 = n(n-1)/2 independent of R
        ll_s = sp.simplify(bg_rules(ll0, n))
        Csq = sp.simplify(-ll_s * Rs ** (2 * n) / 2)
        check("SYM-BG-n%d" % n, resid == 0 and sp.simplify(sp.diff(Csq, Rs)) == 0 and sp.simplify(Csq - sp.Rational(n * (n - 1), 2)) == 0,
              "R_ab = 0 gives r0'' = %s and F' + 2(n-1)(r0'/r0)F = %s for F = r0'^2 - 1 + r0^(-%d) (so F = 0 through the throat); R_ll = -2 phi'^2 needs C^2 = %s (constant: %s)"
              % (sp.simplify(r2sol), resid, ex, Csq, sp.simplify(sp.diff(Csq, Rs)) == 0))
    # D = 4 closed form r0 = sqrt(1 + l^2)
    res, (N, L, Y, r0) = ricci(2)
    ab0 = res["ab"][0].subs(r0, sp.sqrt(1 + l_ ** 2)).doit()
    ll0 = res["ll"][0].subs(r0, sp.sqrt(1 + l_ ** 2)).doit()
    check("SYM-BG-closed", sp.simplify(ab0) == 0 and sp.simplify(ll0 * (1 + l_ ** 2) ** 2 + 2) == 0,
          "D = 4: r0 = sqrt(1 + l^2) gives R_ab = %s and R_ll (1 + l^2)^2 = -2 (C^2 = 1 = n(n-1)/2)" % sp.simplify(ab0))
    for n in ns:
        d = derive_operator(n)
        pn, qn = note_pq(n)
        dp = zero_after_reduce(d["p"][0] / d["p"][1] - pn, n)
        dq = zero_after_reduce(d["q"][0] / d["q"][1] - qn, n)
        gcf = sp.simplify(d["g"][0] / d["g"][1] / d["fs"][4])
        gc = sp.simplify(gcf * Rs + 2 * (n - 1))
        a2 = sp.simplify(d["a2"][0] / d["a2"][1])
        check("SYM-OP-n%d" % n, dp and dq and gc == 0 and a2 == -1,
              "derived Y_tt = Y'' - pY' + qY - 2(n-1)g/R (g enters with coefficient %s), p - p_note = 0: %s, q - q_note = 0: %s" % (
                  gcf, dp, dq))
        # E1tt and E1ll vanish at g = 0 once Y_tt = D Y is used (D as the note writes it) and its l-derivative
        N_, L_, Y_, r0_, g_, c_ = d["fs"]
        res, _ = ricci(n)
        r0f = sp.Function("r0")(l_)
        pfun = pn.subs({Rs: r0f, ws: sp.diff(r0f, l_)})
        qfun = qn.subs({Rs: r0f, ws: sp.diff(r0f, l_)})
        Dy = sp.diff(Y_, l_, 2) - pfun * sp.diff(Y_, l_) + qfun * Y_
        okc = True
        for key in ("tt", "ll"):
            e = res[key][1].subs({L_: d["Ls"].subs(g_, 0), N_: d["Ns"].subs(g_, 0).subs(c_, 0)}).doit()
            e = e.subs(sp.diff(Y_, t_, t_, l_), sp.diff(Dy, l_)).subs(sp.diff(Y_, t_, t_), Dy).doit()
            num, den = reduce_w(bg_rules(sp.expand(e), n), n)
            okc = okc and sp.simplify(num) == 0
        check("SYM-CONS-n%d" % n, okc, "E1tt and E1ll vanish at g = 0 once Y_tt = DY (and its l-derivative) is used")


def x_operator(n):
    """The derived operator on x = 1/r0 (chain rule): A f'' + B f' + C f, from the derived p, q (not typed in)."""
    d = derive_operator(n)
    pfun = d["p"][0] / d["p"][1]
    qfun = d["q"][0] / d["q"][1]
    x = sp.symbols("x", positive=True)
    f = sp.Function("f")
    s = sp.sqrt(1 - x ** (2 * (n - 1)))
    wv = s
    Rv = 1 / x
    pv = pfun.subs({Rs: Rv, ws: wv})
    qv = qfun.subs({Rs: Rv, ws: wv})
    xl = -x ** 2 * wv                      # dx/dl = -r0'/r0^2
    fl = lambda e: sp.diff(e, x) * xl
    Yl = fl(f(x))
    Yll = fl(Yl)
    expr = sp.expand(sp.simplify(Yll - pv * Yl + qv * f(x)))
    A = sp.simplify(expr.coeff(sp.diff(f(x), x, 2)))
    B = sp.simplify(expr.coeff(sp.diff(f(x), x)))
    C = sp.simplify(expr.subs({sp.diff(f(x), x, 2): 0, sp.diff(f(x), x): 0}).coeff(f(x)))
    if mut("engine_q"):
        C = C * (1 + sp.Rational(1, 100))
    if mut("engine_B"):
        B = B * (1 + sp.Rational(1, 100))
    return x, A, B, C


def x_hand(n, x):
    s2 = 1 - x ** (2 * (n - 1))
    return x ** 4 * s2, (n + 2) * x ** 3 * s2 + (n - 1) * x ** (2 * n + 1), n * x ** 2 * s2 + (n - 1) * x ** (2 * n)


def sym_x_check(ns=(2, 3)):
    for n in ns:
        x, A, B, C = x_operator(n)
        hA, hB, hC = x_hand(n, x)
        ok = sp.simplify(A - hA) == 0 and sp.simplify(B - hB) == 0 and sp.simplify(C - hC) == 0
        check("SYM-X-n%d" % n, ok, "chain rule x = 1/r0 turns the derived operator into x^4 s^2 f'' + [(n+2) x^3 s^2 + (n-1) x^(2n+1)] f' + [n x^2 s^2 + (n-1) x^(2n)] f, s^2 = 1 - x^(2(n-1)); differences %s, %s, %s"
              % (sp.simplify(A - hA), sp.simplify(B - hB), sp.simplify(C - hC)))


# ---------------------------------------------------------------- the series engine --------------------------------
W = sp.symbols("W")
u = sp.symbols("u")


class Series:
    """ODE A Y'' + B Y' + (C - W^2) Y = 0 in a variable xs with the singular point xs = 0 at u = 1 (xs = xs0 (1 - u)),
    Y = Phi h, a = Phi'/Phi. Builds the polynomial coefficients of the h equation in u and the recurrence tables."""

    def __init__(self, xs, A, B, C, a, xs0, bc):
        P2 = A
        P1 = 2 * a * A + B
        P0 = (a ** 2 + sp.diff(a, xs)) * A + a * B + C
        P = [sp.together(sp.expand(p)) for p in (P0, P1, P2)]
        den = sp.lcm([sp.fraction(p)[1] for p in P])
        P = [sp.cancel(p * den) for p in P]
        k = -1 / xs0
        sub = lambda e: sp.expand(e.subs(xs, xs0 * (1 - u)))
        Pu = [sub(P[0]), sub(P[1]) * k, sub(P[2]) * k ** 2]
        g = sp.gcd(sp.gcd(Pu[0], Pu[1]), Pu[2])
        Pu = [sp.cancel(p / g) for p in Pu]
        self.Pu = Pu
        self.tab = {}
        for i, Pi in enumerate(Pu):
            pol = sp.Poly(sp.expand(Pi), u)
            for (j,), cf in pol.terms():
                cfw = sp.Poly(sp.expand(cf), W)
                self.tab[(i, j)] = [mp.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in reversed(cfw.all_coeffs())]
        self.ds = sorted(set(j - i for (i, j) in self.tab))
        self.q = -self.ds[0]
        self.bc = bc

    def indicial(self, s):
        """value of the indicial polynomial at exponent s (q = 1: coefficient of a_0 in E_{-1})"""
        tot = 0
        for (i, j), cl in self.tab.items():
            if j - i == -1:
                ff = 1
                for r in range(i):
                    ff *= (s - r)
                tot += cl[0] * ff
        return tot

    def residual(self, Wv, N, s=0):
        """F(W) = the residual of the last recurrence equation of the series truncated at a_N (a_{N+1} = 0)"""
        Wv = mp.mpmathify(Wv)
        s = mp.mpf(s)
        pw = [mp.mpf(1), Wv, Wv * Wv]
        num = {}
        for key, cl in self.tab.items():
            num[key] = sum(c * pw[e] for e, c in enumerate(cl))
        zero = mp.mpf(0)
        # per offset d the three numerators n0, n1, n2
        dl = []
        for d in self.ds:
            dl.append((d, num.get((0, d), zero), num.get((1, 1 + d), zero), num.get((2, 2 + d), zero)))
        q = self.q
        lead = [e for e in dl if e[0] == -q][0]
        rest = [e for e in dl if e[0] != -q]
        a = []
        if q == 1:
            a.append(mp.mpf(1))
        else:
            al, be = self.bc(Wv)
            if be == 0:
                a.extend([mp.mpf(0), mp.mpf(1)])
            else:
                a.extend([mp.mpf(1), -al / be])

        def C(e, m):
            d, n0, n1, n2 = e
            kk = m - d + s
            return n0 + n1 * kk + n2 * kk * (kk - 1)

        top = N + 1 - q
        for m in range(top):
            tot = 0
            for e in rest:
                k = m - e[0]
                if 0 <= k < len(a):
                    tot += C(e, m) * a[k]
            a.append(-tot / C(lead, m))
        m = top
        tot = 0
        for e in rest + [lead]:
            k = m - e[0]
            if 0 <= k < len(a):
                tot += C(e, m) * a[k]
        return tot


def secant(f, w0, w1, tol=1e-18, maxit=80):
    f0, f1 = f(w0), f(w1)
    for it in range(maxit):
        if f1 == f0:
            return w1, it
        w2 = w1 - f1 * (w1 - w0) / (f1 - f0)
        w0, f0, w1 = w1, f1, w2
        f1 = f(w1)
        if abs(w1 - w0) < tol * max(1, abs(w1)):
            return w1, it
    return w1, -1


def winding(f, center, radius, npts):
    ph = []
    for k in range(npts):
        z = center + radius * mp.expjpi(2 * mp.mpf(k) / npts)
        v = f(z)
        ph.append(mp.arg(v))
    steps = []
    tot = 0
    for k in range(npts):
        dphi = ph[(k + 1) % npts] - ph[k]
        while dphi > mp.pi:
            dphi -= 2 * mp.pi
        while dphi <= -mp.pi:
            dphi += 2 * mp.pi
        tot += dphi
        steps.append(abs(dphi))
    return int(mp.nint(tot / (2 * mp.pi))), float(max(steps))


# ---------------------------------------------------------------- the problems ------------------------------------
_ELLIS = {}


def ellis_series(n):
    key = n
    if key in _ELLIS:
        return _ELLIS[key]
    x, A, B, C = x_operator(n)
    a = W / x ** 2 - sp.Rational(n, 2) / x
    ser = Series(x, A, B, C - W ** 2, a, 1, None)
    _ELLIS[key] = ser
    return ser


def pt_series(parity, V0):
    y = sp.symbols("y", positive=True)
    A, B = 4 * y ** 2, 4 * y
    C = -4 * V0 * y / (1 + y) ** 2 - W ** 2
    a = W / (2 * y)
    if parity == "even":
        bc = lambda Wv: (-Wv / 2, mp.mpf(1))
    else:
        bc = lambda Wv: (mp.mpf(1), mp.mpf(0))
    return Series(y, A, B, C, a, 1, bc)


def tail_params(nu, av, dps=40):
    """plant: Y'' = (W^2 + c/(l + a)^2) Y on l > 0, c = nu^2 - 1/4, Y'(0) = kappa Y(0), with a zero beside the cut.
    The outgoing solution is sqrt(z) K_nu(W z), z = l + a (principal branch). For rational nu and a, the target
    W0 = -4.2347 + i b has b fixed by Im(lambda) = 0, lambda = Y_out'(0)/Y_out(0); kappa = Re(lambda)."""
    mp.mp.dps = dps
    nu_, a_ = mp.mpf(nu.p) / nu.q, mp.mpf(av.p) / av.q
    lam = lambda Wv: mp.diff(lambda z: mp.sqrt(z) * mp.besselk(nu_, Wv * z), a_) / (mp.sqrt(a_) * mp.besselk(nu_, Wv * a_))
    b = mp.findroot(lambda bb: lam(mp.mpc("-4.2347", bb)).imag, mp.mpf("0.3743"), tol=1e-30)
    W0 = mp.mpc("-4.2347", b)
    return W0, lam(W0).real


def tail_series(nu, av, kappa):
    x = sp.symbols("x", positive=True)
    c = nu ** 2 - sp.Rational(1, 4)
    A, B = x ** 4, 2 * x ** 3
    C = -c * x ** 2 - W ** 2
    a = W / x ** 2
    x0 = 1 / av
    kap = mp.mpf(kappa)
    avm = mp.mpf(av.p) / av.q
    bc = lambda Wv: (-(kap + Wv) * avm, mp.mpf(1))
    return Series(x, A, B, C, a, x0, bc)


# ---------------------------------------------------------------- references from #272's committed output ---------
def ref272():
    """zeros and unstable W^2 as #272's ellis_spectrum_output.txt records them"""
    zer, w2 = {}, {}
    cur = None
    for line in open(os.path.join(HERE, "ellis_spectrum_output.txt")):
        m = re.match(r"\s+D = (\d) (even|odd): ", line)
        if m:
            cur = (int(m.group(1)), m.group(2))
            zer.setdefault(cur, [])
            continue
        m = re.match(r"\s+zero at W = (-?\d+\.\d+) ([+-]\d+\.\d+)i; .*spread (\S+)", line)
        if m and cur:
            zer[cur].append((mp.mpc(m.group(1), m.group(2)), float(m.group(3))))
        m = re.match(r"PASS\s+W1-D(\d): unstable W\^2 .* \(qd\) (\S+):", line)
        if m:
            w2[int(m.group(1))] = mp.mpf(m.group(2))
    return zer, w2


def near(zs, target):
    return min(zs, key=lambda z: abs(z[0] - target))


# ---------------------------------------------------------------- the groups --------------------------------------
SET_A = {"N": 4000, "dps": 15}
SET_B = {"N": 16000, "dps": 40}
SET_PT = ({"N": 60, "dps": 15}, {"N": 120, "dps": 40})
SET_TAIL = ({"N": 16000, "dps": 15}, {"N": 32000, "dps": 40})
SET_W2 = ({"N": 1000, "dps": 15}, {"N": 4000, "dps": 40})
TRUNC = 50


def NN(n):
    return max(2, n // TRUNC) if mut("trunc") else n


def polish(ser, start, s, N, dps, tol=1e-16):
    mp.mp.dps = dps
    z = mp.mpmathify(start)
    r, it = secant(lambda Wv: ser.residual(Wv, NN(N), s), z + mp.mpc("1e-5", "1e-5"), z + mp.mpc("2e-5", "1e-5"), tol=tol)
    return r, it


def group_bg():
    import numpy as np
    from scipy.integrate import solve_ivp
    out("== the background r(l) by integrating R_ab = 0 (r r'' = (n-1)(1 - r'^2), from the throat r = 1, r' = 0); the engine itself does not use r(l)")
    for n in (2, 3):
        f = lambda l, y: [y[1], (n - 1) * (1 - y[1] ** 2) / y[0]]
        L = 20.0
        sol = solve_ivp(f, (0, L), [1.0, 0.0], rtol=1e-12, atol=1e-14, dense_output=True, method="DOP853")
        ls = np.linspace(0, L, 401)
        r = sol.sol(ls)
        ex = 2 * n if mut("bg_exponent") else 2 * (n - 1)
        fi = float(np.max(np.abs(r[1] ** 2 - (1 - r[0] ** (-ex)))))
        cf = float(np.max(np.abs(r[0] - np.sqrt(1 + ls ** 2)))) if n == 2 else float("nan")
        mp.mp.dps = 20
        lq = lambda x: mp.quad(lambda xi: 1 / (xi ** 2 * mp.sqrt(1 - xi ** (2 * (n - 1)))), [x, 1])
        errs = [float(abs(lq(1 / mp.mpf(float(sol.sol(l0)[0]))) - l0)) for l0 in (1.0, 5.0, 20.0)]
        ok = fi <= 1e-9 and max(errs) <= 1e-8 and (n != 2 or cf <= 1e-9)
        check("BG-n%d" % n, ok, "first integral r'^2 - 1 + r^(-%d) along the solution: max %.1e (bar 1e-9)%s; l(x) = int_x^1 dxi/(xi^2 sqrt(1 - xi^%d)) at l = 1, 5, 20: errors %s (bar 1e-8)"
              % (ex, fi, "; against the closed form sqrt(1 + l^2): max %.1e (bar 1e-9)" % cf if n == 2 else "", 2 * (n - 1), ", ".join("%.1e" % e for e in errs)))


def group_eng():
    out("== the series engine: exponents at the throat")
    for n in (2, 3):
        ser = ellis_series(n)
        v0, v32, v1, v12 = ser.indicial(mp.mpf(0)), ser.indicial(mp.mpf(3) / 2), ser.indicial(mp.mpf(1)), ser.indicial(mp.mpf(1) / 2)
        check("ENG-IND-n%d" % n, v0 == 0 and v32 == 0 and v1 != 0 and v12 != 0,
              "lowest index offset -%d, offsets %s; indicial polynomial at s = 0: %s, 3/2: %s (Y ~ 1 and Y ~ l^3 at the throat), at s = 1: %s, 1/2: %s (not exponents)"
              % (ser.q, ser.ds, v0, v32, v1, v12))


def group_pt():
    out("== planted: Poeschl-Teller V0 = 2.5, alpha = 1, W = -i omega, exact W_k = -(k + 1/2) + 1.5 i")
    V0 = sp.Rational(13, 5) if mut("pt_V") else sp.Rational(5, 2)
    for k in range(3):
        par = "even" if k % 2 == 0 else "odd"
        if mut("pt_parity"):
            par = "odd" if par == "even" else "even"
        ser = pt_series(par, V0)
        exact = mp.mpc(-(k + 0.5), 1.5)
        errs, roots = [], []
        for st in SET_PT:
            mp.mp.dps = st["dps"]
            ex = mp.mpc(-(k + 0.5), 1.5)
            r, it = secant(lambda Wv: ser.residual(Wv, NN(st["N"])), ex + mp.mpc("0.05", "0.03"), ex + mp.mpc("0.04", "0.02"), tol=1e-30 if st["dps"] > 20 else 1e-13)
            errs.append(abs(r - ex))
            roots.append(r)
        check("PT-n%d" % k, max(errs) <= 1e-8,
              "%s, W = %s; |W - exact| = %.2e (N = %d, %d digits), %.2e (N = %d, %d digits); bar 1e-8"
              % (par, mp.nstr(roots[1], 14), errs[0], SET_PT[0]["N"], SET_PT[0]["dps"], errs[1], SET_PT[1]["N"], SET_PT[1]["dps"]))


def group_tail():
    nu, av = sp.Rational(17, 10), sp.Rational(3, 40)
    W0, kap = tail_params(nu, av)
    out("== planted: a power-law tail beside a cut. Y'' = (W^2 + c/(l + a)^2) Y, l > 0, nu = 17/10 (c = nu^2 - 1/4), a = 3/40, Y'(0) = kappa Y(0)")
    out("   outgoing solution sqrt(z) K_nu(W z), z = l + a, principal branch (mpmath besselk); kappa = %s fixes a zero at W0 = %s (%.4f of arc from the cut)"
        % (mp.nstr(kap, 15), mp.nstr(W0, 15), float(mp.pi - mp.arg(W0))))
    nue = sp.Rational(9, 5) if mut("tail_nu") else nu
    ser = tail_series(nue, av, kap)
    errs = []
    z = W0 + mp.mpc("0.02", "0.01")
    for N in (1000, 4000):
        mp.mp.dps = 15
        z, it = secant(lambda Wv: ser.residual(Wv, NN(N)), z, z + mp.mpc("1e-3", "1e-3"), tol=1e-12)
    roots = []
    for st in SET_TAIL:
        r, it = polish(ser, z, 0, st["N"], st["dps"], tol=1e-14)
        mp.mp.dps = st["dps"]
        errs.append(abs(r - W0))
        roots.append(r)
        z = r
    check("TAIL", errs[0] <= 1e-7 and errs[1] <= 1e-9,
          "W = %s; |W - W0| = %.2e (N = %d, %d digits; bar 1e-7), %.2e (N = %d, %d digits; bar 1e-9)"
          % (mp.nstr(roots[1], 14), errs[0], SET_TAIL[0]["N"], SET_TAIL[0]["dps"], errs[1], SET_TAIL[1]["N"], SET_TAIL[1]["dps"]))


def group_anchor():
    zer, w2 = ref272()
    out("== anchor: the unstable mode (Re W > 0), W^2 against #195's crate as #272's output records it")
    for n in (3, 2):
        D = n + 2
        ser = ellis_series(n)
        s = mp.mpf(3) / 2 if mut("parity_swap") else 0
        start = {3: mp.mpf("1.7277"), 2: mp.mpf("1.18197")}[n]
        res = []
        for st in SET_W2:
            r, it = polish(ser, start, s, st["N"], st["dps"], tol=1e-18)
            res.append(r)
            start = r
        ref = w2[D]
        errs = [abs(r * r - ref) / ref for r in res]
        check("ANCHOR-D%d" % D, max(errs) <= 1e-10,
              "W = %s, W^2 relative to %s: %.2e (N = %d, %d digits), %.2e (N = %d, %d digits); bar 1e-10"
              % (mp.nstr(res[1], 12), mp.nstr(ref, 15), errs[0], SET_W2[0]["N"], SET_W2[0]["dps"], errs[1], SET_W2[1]["N"], SET_W2[1]["dps"]))


ZERO_CASES = [  # (D, label, parity, start near #272's entry, kind, bar on |W_A - W_B|)
    (5, "D5-even", "even", mp.mpc("-4.2347", "0.3743"), "required", 1e-6),
    (4, "D4-even", "even", mp.mpc("-2.6187", "0.1527"), "required", 1e-6),
    (4, "D4-even-2", "even", mp.mpc("-5.6668", "0.2475"), "extra", 1e-4),
    (4, "D4-odd", "odd", mp.mpc("-4.1310", "0.2149"), "extra", 1e-4),
    (5, "D5-odd-cand", "odd", mp.mpc("-6.781", "0.467"), "candidate", 1e-6),
    (4, "D4-odd-cand", "odd", mp.mpc("-7.218", "0.266"), "candidate", 1e-6),
]
FOUND = {}


def exponent(parity):
    s = mp.mpf(0) if parity == "even" else mp.mpf(3) / 2
    if mut("parity_swap"):
        s = mp.mpf(3) / 2 - s
    return s


def group_zero():
    zer, w2 = ref272()
    out("== the zeros of #272, each at two settings (A: N = 4000, 15 digits; B: N = 16000, 40 digits); reference = ellis_spectrum_output.txt (5 decimals)")
    for D, label, parity, guess, kind, sbar in ZERO_CASES:
        ref, spread272 = near(zer[(D, parity)], guess)
        rbar = 1e-4 if kind != "candidate" else max(1e-4, spread272)
        ser = ellis_series(D - 2)
        s = exponent(parity)
        z = ref
        res = []
        mp.mp.dps = 15
        z, it = secant(lambda Wv: ser.residual(Wv, NN(1000), s), z, z + mp.mpc("1e-3", "1e-3"), tol=1e-13)
        for st in (SET_A, SET_B):
            t0 = time.time()
            r, it = polish(ser, z, s, st["N"], st["dps"])
            res.append(r)
            z = r
            out("   %s N = %d, %d digits: W = %s  (%d iterations, %.0f s)" % (label, st["N"], st["dps"], mp.nstr(r, 15), it, time.time() - t0))
        FOUND[label] = res[1]
        dref = [abs(r - ref) for r in res]
        spread = abs(res[0] - res[1])
        r5 = mp.mpc(round(float(res[1].real), 5), round(float(res[1].imag), 5))
        tag = {"required": "", "extra": " [extra, not in the issue]",
               "candidate": " [#272's unconfirmed candidate (its spread %.1e); bar = that spread]" % spread272}[kind]
        check("ZERO-%s" % label, max(dref) <= rbar and spread <= sbar,
              "W = %s; |W - #272's %s| = %.2e, %.2e (settings A, B; bar %.0e; both round to #272's 5 decimals: %s); |W_A - W_B| = %.2e (bar %.0e)%s"
              % (mp.nstr(res[1], 12), mp.nstr(ref, 8), dref[0], dref[1], rbar, abs(r5 - ref) < 1e-9, spread, sbar, tag))


def count_box(f, re0, re1, im0, im1, h):
    """number of zeros of f in the box: the winding of f along its boundary, sampled at spacing h"""
    pts = []
    for (a, b) in (((re0, im0), (re1, im0)), ((re1, im0), (re1, im1)), ((re1, im1), (re0, im1)), ((re0, im1), (re0, im0))):
        m = max(2, int(math.ceil(abs(complex(b[0] - a[0], b[1] - a[1])) / h)))
        for k in range(m):
            t = mp.mpf(k) / m
            pts.append(mp.mpc(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    ph = [mp.arg(f(z)) for z in pts]
    tot, mx = 0, 0
    for k in range(len(ph)):
        d = ph[(k + 1) % len(ph)] - ph[k]
        while d > mp.pi:
            d -= 2 * mp.pi
        while d <= -mp.pi:
            d += 2 * mp.pi
        tot += d
        mx = max(mx, abs(d))
    return int(mp.nint(tot / (2 * mp.pi))), float(mx)


def group_blind():
    zer, w2 = ref272()
    out("== a blind search: argument-principle count in a box around each required zero (N = 500, 15 digits), bisected to the zero")
    for D, label, parity, guess, kind, sbar in ZERO_CASES[:2]:
        ser = ellis_series(D - 2)
        s = exponent(parity)
        mp.mp.dps = 15
        f = lambda Wv: ser.residual(Wv, NN(500), s)
        box = [float(guess.real) - 0.3, float(guess.real) + 0.3, 0.04, float(guess.imag) + 0.3]
        n0, mx = count_box(f, *box, 0.015)
        ref = FOUND.get(label)
        if ref is None:
            ref = near(zer[(D, parity)], guess)[0]
        nbis, root, ok = 0, None, n0 == 1
        while ok and max(box[1] - box[0], box[3] - box[2]) > 0.05:
            if box[1] - box[0] >= box[3] - box[2]:
                mid = 0.5 * (box[0] + box[1])
                c1, c2 = [box[0], mid, box[2], box[3]], [mid, box[1], box[2], box[3]]
            else:
                mid = 0.5 * (box[2] + box[3])
                c1, c2 = [box[0], box[1], box[2], mid], [box[0], box[1], mid, box[3]]
            k1, m1 = count_box(f, *c1, 0.015)
            box = c1 if k1 == 1 else c2
            nbis += 1
        if ok:
            st = mp.mpc(0.5 * (box[0] + box[1]), 0.5 * (box[2] + box[3]))
            try:
                root, it = secant(f, st, st + mp.mpc("1e-3", "1e-3"), tol=1e-12, maxit=40)
            except (ZeroDivisionError, ValueError):
                root, it = None, -1
            ok = root is not None and it >= 0 and abs(root - ref) < 2e-3
        check("BLIND-%s" % label, ok, "box Re W in [%.2f, %.2f], Im W in [%.2f, %.2f]: %d zero(s); bisected %d times to a %.3f box; the root there %s is %s from the converged zero (bar 2e-3 at N = 500)"
              % (guess.real - 0.3, guess.real + 0.3, 0.04, float(guess.imag) + 0.3, n0, nbis, max(box[1] - box[0], box[3] - box[2]),
                 mp.nstr(root, 8) if root is not None else "none", mp.nstr(abs(root - ref), 2) if root is not None else "n/a"))


def group_wind():
    out("== argument principle on a circle of radius 0.05 (80 points, N = 2000, 15 digits): one zero inside")
    for D, label, parity, guess, kind, sbar in [c for c in ZERO_CASES if c[4] != "extra"]:
        ser = ellis_series(D - 2)
        s = exponent(parity)
        mp.mp.dps = 15
        center = FOUND.get(label)
        if center is None:
            center = ref272()[0][(D, parity)][0][0]
        if mut("wind_shift"):
            center = center + mp.mpf("0.3")
        wn, mx = winding(lambda Wv: ser.residual(Wv, NN(2000), s), center, mp.mpf("0.05"), 80)
        check("WIND-%s" % label, wn == 1 and mx < 1.5, "winding number %d (want 1), largest phase step between points %.2f rad (bar 1.5)" % (wn, mx))


GROUPS = ("SYM", "BG", "ENG", "PT", "TAIL", "ANCHOR", "ZERO", "BLIND", "WIND")
DEFAULT_MUT = {
    "wrong_p": "SYM", "bg_exponent": "SYM,BG", "engine_B": "SYM,ENG", "engine_q": "SYM,ANCHOR,ZERO,BLIND,WIND", "pt_V": "PT", "pt_parity": "PT", "tail_nu": "TAIL",
    "trunc": "PT,TAIL,ANCHOR,ZERO,BLIND,WIND", "parity_swap": "ANCHOR,ZERO,BLIND,WIND", "wind_shift": "WIND",
}


def run(groups):
    out("ellis_qnm2.py  mutate=%s  groups=%s  mpmath %s sympy %s" % (MUTATE, ",".join(groups), mp.__version__, sp.__version__))
    out("")
    if "SYM" in groups:
        sym_checks()
        sym_x_check()
    if "BG" in groups:
        group_bg()
    if "ENG" in groups:
        group_eng()
    if "PT" in groups:
        group_pt()
    if "TAIL" in groups:
        group_tail()
    if "ANCHOR" in groups:
        group_anchor()
    if "ZERO" in groups:
        group_zero()
    if "BLIND" in groups:
        group_blind()
    if "WIND" in groups:
        group_wind()
    nf = sum(1 for _, ok in RESULTS if not ok)
    out("")
    out("%d checks, %d pass, %d fail%s  (%.0f s)" % (len(RESULTS), len(RESULTS) - nf, nf, ": " + ", ".join(n for n, ok in RESULTS if not ok) if nf else "", time.time() - T0))
    return 1 if nf else 0


def conv():
    """a table, no verdict: the zero of F_N against the number of terms, and against the precision"""
    out("== convergence of the truncated residual's zero (15 digits unless stated); each N starts from the root of the previous one")
    zer, w2 = ref272()
    cases = [("D5-even", 5, "even", mp.mpc("-4.2347", "0.3743")), ("D4-even", 4, "even", mp.mpc("-2.6187", "0.1527"))]
    final = {}
    for label, D, parity, guess in cases:
        ser = ellis_series(D - 2)
        s = exponent(parity)
        mp.mp.dps = 15
        z = near(zer[(D, parity)], guess)[0]
        rows = []
        for N in (250, 500, 1000, 2000, 4000, 8000, 16000, 32000):
            t0 = time.time()
            z, it = secant(lambda Wv: ser.residual(Wv, N, s), z, z + mp.mpc("1e-4", "1e-4"), tol=1e-15)
            rows.append((N, z, time.time() - t0))
        final[label] = rows[-1][1]
        for N, r, dt in rows:
            out("   %s N = %5d: W = %s   |W - W(N = 32000)| = %.2e   (%.0f s)" % (label, N, mp.nstr(r, 14), abs(r - final[label]), dt))
    ser = ellis_series(3)
    zref = final["D5-even"]
    for dps in (6, 10, 12, 15, 40):
        mp.mp.dps = dps
        r, it = secant(lambda Wv: ser.residual(Wv, 4000, 0), zref + mp.mpc("1e-5", "1e-5"), zref + mp.mpc("2e-5", "1e-5"), tol=1e-10 if dps < 15 else 1e-16)
        out("   D5-even N = 4000, %2d digits: |W - W(N = 32000, 15 digits)| = %.2e" % (dps, abs(r - zref)))
    return 0


def main(argv):
    global MUTATE
    if len(argv) >= 2 and argv[1] == "conv":
        return conv()
    if len(argv) < 2 or argv[1] not in ("run",):
        print(__doc__)
        return 2
    groups = None
    for a in argv[2:]:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            if MUTATE not in MUTATIONS:
                print("unknown mutation", MUTATE)
                return 2
        elif a.startswith("--groups="):
            groups = a.split("=", 1)[1].split(",")
    if groups is None:
        groups = DEFAULT_MUT[MUTATE].split(",") if MUTATE else list(GROUPS)
    return run(groups)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
