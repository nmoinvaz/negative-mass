"""The charged symmetric wormhole's merge at large D: the scaled problem and its solvability conditions (merge_limit.md).

Scaling (N1 = D - 3, throat radius a = 1, x = 1/N1): eps2 = e x^2 with e fixed, W^2 = w / x = N1 w, w = w0 + x w1 + ...
At fixed y in (-pi/2, pi/2) the exact master equation (master_general.py) is  Y'' + p Y' + q Y = 0  with
  p = p0 + x p1 + x^2 p2 + x^3 p3,   q = x q1 + x^2 q2 + x^3 q3        (CLAIMED below; checked in check_series)
and the ladder  L Y_k = -F_k,  L = d^2/dy^2 - 2/(sin y cos y) d/dy = tan^2 y d/dy (cot^2 y d/dy),  Y_0 = 1,  Y_k(0) = 0.
The solution regular at the throat (even in y) has Y_k' ~ tan^2 y * (-G_k) with G_k the finite part of the integral of
cot^2 F_k from 0; the far zone admits no tan^2 y growth (hypothesis H, merge_limit.md), so G_k(pi/2) = 0, that is
  I_k(w0, e) = f.p. int_0^{pi/2} cot^2 y F_k dy = 0.
I_2 fixes w0 (w0^2 - 2 w0 + e = 0, merge at e = 1); I_3 is linear in w1; at (w0, e) = (1, 1) I_2 is stationary and
I_3' = I_3(w1 = 0) shifts the merge: e* = 1 - 3x + ...

Checks (each prints ok or FAIL; exit 1 on any FAIL):
  bg      the symmetric background nu = -ln cos(sqrt(eps2) y): Liouville nu'' = eps2 e^{2 nu}, nu'^2 - nu'' = Lam^2 = -eps2,
          and master_general.background_exprs() gives the same nu                                  [symbolic + 50-digit]
  near    leading.py's near-zone first-order system at omega = 0, expanded to first order in eps2, gives the charge terms
          of p2 and q2                                                                              [symbolic]
  series  the coefficients p0..p3, q1..q3 above equal the 1/N1 series of the exact master equation   [symbolic, sympy series]
  ladder  the closed forms Y1, Y2 solve L Y1 = -F1, L Y2 = -F2 (residual at sample points), and the closed form
          I_2 = (pi/2)(w0^2 - 2 w0 + e) equals the quadrature of F_2 to 1e-30
  planted e = 0: roots w0 = 2 and w0 = 0 (zero mode); w1(2, 0) = -4 ln 2 (README) and w1(0, 0) = 0 (W = 0 is exact);
          the coefficient of w1 in I_3 equals dI_2/dw0 = pi (w0 - 1); an exactly solvable deformation
          Y = cos(y)^(-kappa x), for which I_2 = I_3 = 0 identically
  merge   quadrature roots of I_2 below (real pair) and above (complex pair) e = 1 equal 1 -+ sqrt(1 - e), 1 -+ i sqrt(e - 1);
          I_2 and dI_2/dw0 vanish at (1, 1); I_3'(1, 1) = 3 pi / 2

    python3 merge_scaled.py [--mutate=NAME]        NAME: bg near q3 q2e ladder integral family y2
Each --mutate breaks one input and must make the run exit 1 (the check named after it fires).
"""
import sys
import time

import mpmath as mp
import sympy as sp

import derive_general as d
import master_general as mg

mp.mp.dps = 60
TOL = mp.mpf(10) ** -30
MUTATIONS = ("bg", "near", "q3", "q2e", "ladder", "integral", "family", "y2")
mut = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
if mut is not None and mut not in MUTATIONS:
    sys.exit(f"unknown --mutate={mut} ({' '.join(MUTATIONS)})")

y = d.x
e = sp.Symbol("e", positive=True)
w = sp.Symbol("w", positive=True)
w0, w1, kap = sp.symbols("w0 w1 kappa", real=True)
s, c, t, lc = sp.sin(y), sp.cos(y), sp.tan(y), sp.log(sp.cos(y))
FAILS = []
T0 = time.time()


def guarded(name, fn):
    """run one group of checks; an exception counts as a failed check, not a crash"""
    try:
        return fn()
    except Exception as ex:
        check(f"{name} group completed", False, f"raised {type(ex).__name__}: {str(ex)[:80]}")
        return None


def check(name, ok, detail=""):
    print(f"{'ok  ' if ok else 'FAIL'} {name}: {detail}  [{time.time() - T0:.0f} s]", flush=True)
    if not ok:
        FAILS.append(name)


def claimed():
    """p0..p3 and q1..q3 (functions of w), as read from the series of the exact master equation"""
    p = [-2 / (s * c), -2 * t, 2 * e * (1 / t - y / s**2), 2 * e * y]

    def q1(ww):
        return (1 - ww) / c**2

    def q2(ww):
        return (1 if mut == "q2e" else 2) * e * y / (s * c) - 2 * e + 2 * ww * lc / c**2 + t**2

    def q3(ww):
        return e * ww * y**2 / c**2 - (0 if mut == "q3" else e) - 2 * ww * lc**2 / c**2

    return p, (q1, q2, q3)


def sample_points():
    return [(mp.mpf(a), mp.mpf(b), mp.mpf(g)) for a, b, g in
            ((0.31, 0.7, 1.9), (0.62, 1.3, 0.4), (0.97, 0.15, 2.6), (1.25, 2.2, 1.1), (0.45, 0.9, 0.8), (1.4, 0.05, 3.0))]


def check_background():
    eps = sp.Symbol("eps", positive=True)
    nu = -sp.log(sp.cosh(sp.sqrt(eps) * y)) if mut == "bg" else -sp.log(sp.cos(sp.sqrt(eps) * y))
    r1 = sp.simplify(sp.diff(nu, y, 2) - eps * sp.exp(2 * nu))
    r2 = sp.simplify(sp.diff(nu, y) ** 2 - sp.diff(nu, y, 2) + eps)
    check("bg Liouville nu'' = eps2 e^{2 nu}", r1 == 0, f"residual {r1}")
    check("bg nu'^2 - nu'' = Lam^2 = -eps2", r2 == 0, f"residual {r2}")
    nu_mg = mg.background_exprs()[0]
    worst = mp.mpf(0)
    for yy, ee, _ in sample_points():
        yy = yy / 2
        sub = {mg.y: sp.Float(yy, 50), mg.g1: 0, mg.e2: sp.Float(ee / 5, 50)}
        v_mg = sp.N(nu_mg.subs(sub), 50)
        v_me = sp.N(nu.subs({y: sp.Float(yy, 50), eps: sp.Float(ee / 5, 50)}), 50)
        worst = max(worst, mp.mpf(str(sp.N(sp.Abs(v_mg - v_me), 50))))
    check("bg nu equals master_general.background_exprs()[0] at gamma1 = 0", worst < mp.mpf(10) ** -40,
          f"max difference {mp.nstr(worst, 3)}")


def check_near():
    """leading.py's first-order system (Y, Lt), gamma1 = 0, omega = 0, to first order in eps2 = k^2"""
    k = sp.Symbol("k", positive=True)
    eps = k**2
    Lam2 = eps if mut == "near" else -eps
    nu = -sp.log(sp.cos(k * y))
    nup = sp.diff(nu, y)
    Bp = t - nup
    Yf = sp.Function("Yf")(y)
    Lt = (sp.diff(Yf, y) - nup * Yf) / Bp
    Ltp = ((-Lam2 * c**2) * Yf + (1 - s * c * nup + Lam2 * c**2) * Lt) / (c**2 * Bp)
    Ypp = sp.diff(nup, y) * Yf + nup * sp.diff(Yf, y) + sp.diff(Bp, y) * Lt + Bp * Ltp
    Yp, Y0 = sp.symbols("Yp Y0")
    ex = Ypp.subs(sp.Derivative(Yf, y), Yp).subs(Yf, Y0)
    P = -sp.diff(ex, Yp)
    Q = -sp.diff(ex, Y0)
    ps = sp.series(P, k, 0, 3).removeO()
    qs = sp.series(Q, k, 0, 3).removeO()
    p_claim, (_, q2f, _) = claimed()
    for name, got, want in (
            ("p at eps2^0 equals p0", ps.coeff(k, 0), p_claim[0]),
            ("p at eps2^1 equals the e-part of p2", ps.coeff(k, 2), p_claim[2].subs(e, 1)),
            ("q at eps2^0 vanishes", qs.coeff(k, 0), 0),
            ("q at eps2^1 equals the e-part of q2", qs.coeff(k, 2),
             (q2f(w) - q2f(w).subs(e, 0)).subs(e, 1))):
        diff = sp.simplify(got - want)
        vals = [abs(sp.N(diff.subs(y, sp.Float(v, 30)), 30)) for v in (0.3, 0.8, 1.3)]
        check(f"near {name}", diff == 0 or max(vals) < 1e-25, f"difference {diff if diff == 0 else max(vals)}")


def check_series():
    """the claimed coefficients against the 1/N1 series of the exact master equation (series1.py with order 4)"""
    a2, a1, a0, first, Ls, Ns = mg.master_coeffs()
    x = sp.Symbol("x", positive=True)
    N1 = 1 / x
    n = N1 + 1
    eps2 = e * x**2
    nu = -sp.log(sp.cos(sp.sqrt(e) * x * y))
    cc = sp.log(x)
    beta = (-sp.log(N1 * sp.exp(cc) * sp.cos(y)) - nu) * x
    lam = nu + n * beta + cc
    r = sp.exp(beta)
    P = sp.sqrt(n * (1 - eps2) / (n - 1))
    qq = sp.sqrt(n * eps2 * sp.exp(-2 * cc) / (n - 1))
    W = sp.sqrt(w / x)
    sub = {d.nu0: nu, d.lam0: lam, d.r0: r, d.P: P, d.q: qq, d.W: W}

    def S(a):
        return a.subs(sub).doit().subs(d.n, n)

    A2, A1, A0 = S(a2), S(a1), S(a0)
    pc, qc = claimed()
    for name, expr, want in (("p", A1 / A2, {k: pc[k] for k in range(4)}),
                             ("q", A0 / A2, {k: qc[k - 1](w) for k in (1, 2, 3)})):
        ser = sp.series(expr, x, 0, 4).removeO()
        for k in range(-2, 4):
            got = ser.coeff(x, k)
            diff = sp.simplify(sp.expand_log(got - want.get(k, 0), force=True))
            if diff == 0:
                check(f"series {name} x^{k}", True, "symbolic zero")
                continue
            worst = max(abs(sp.N(diff.subs({y: sp.Float(a, 30), e: sp.Float(b, 30), w: sp.Float(g, 30)}), 30))
                        for a, b, g in sample_points())
            check(f"series {name} x^{k}", worst < 1e-25, f"simplify left {diff}; sample points differ by {worst:.1e}")


def fp(F, args, h=mp.mpf(10) ** -15):
    """finite part of the integral of cot^2 F over (0, pi/2): cot^2 F - F(0) csc^2 integrated (the finite part of the
    integral of csc^2 is 0); F(0) from F(h), F(2h) by Richardson (F is even in y)"""
    F0 = (4 * F(h, *args) - F(2 * h, *args)) / 3

    def g(yy):
        return mp.cot(yy) ** 2 * F(yy, *args) - F0 / mp.sin(yy) ** 2

    half = mp.mpf(1) / 2
    return mp.quad(g, [0, half], method="gauss-legendre") + mp.quad(g, [half, mp.pi / 4, mp.pi / 2])


def build(argsyms, p, Q, Y1, Y2, drop_p1=False):
    """lambdified F2, F3 and the residuals of L Y1 + Q1, L Y2 + F2"""
    L = lambda Y: sp.diff(Y, y, 2) + p[0] * sp.diff(Y, y)
    F2 = p[1] * sp.diff(Y1, y) + Q[0] * Y1 + Q[1]
    F3 = (0 if drop_p1 else p[1] * sp.diff(Y2, y)) + p[2] * sp.diff(Y1, y) + Q[0] * Y2 + Q[1] * Y1 + Q[2]
    return [sp.lambdify((y,) + argsyms, ex, "mpmath") for ex in (F2, F3, L(Y1) + Q[0], L(Y2) + F2)]


def real_problem():
    p, (q1, q2, q3) = claimed()
    W_ = sp.Symbol("W_")
    Q = (q1(w0), q2(w0) + w1 * sp.diff(q1(W_), W_), q3(w0) + w1 * sp.diff(q2(W_), W_))
    Y1 = (w0 - 1) * lc
    A, B = 2 * w0 - 1, -(w0**2) + 4 * w0 - 1
    if mut == "y2":
        B = B + 1
    Y2 = (-((A - B + 2 * e) * (y * t + lc - y**2 / 2) + B / 2 * lc**2 - e * (y * t + 2 * lc))) + w1 * lc
    return p, Q, Y1, Y2


def check_ladder():
    p, Q, Y1, Y2 = real_problem()
    F2, F3, r1, r2 = build((e, w0, w1), p, Q, Y1, Y2, drop_p1=(mut == "ladder"))
    worst1 = worst2 = mp.mpf(0)
    for yy, ee, ww in sample_points():
        yy = yy / 2
        worst1 = max(worst1, abs(r1(yy, ee, ww, ww / 3)))
        worst2 = max(worst2, abs(r2(yy, ee, ww, ww / 3 - 1)))
    check("ladder L Y1 = -Q1", worst1 < mp.mpf(10) ** -45, f"max residual {mp.nstr(worst1, 3)}")
    check("ladder L Y2 = -F2 (closed-form Y2)", worst2 < mp.mpf(10) ** -45, f"max residual {mp.nstr(worst2, 3)}")
    J = mp.pi / 2 if mut == "integral" else mp.pi / 4
    worst = mp.mpf(0)
    for _, ee, ww in sample_points():
        num = fp(F2, (ee, ww, 0))
        closed = (mp.pi / 2) * (2 * ww - 1) - (mp.pi / 2) * (-(ww**2) + 4 * ww - 1) + 2 * ee * J
        worst = max(worst, abs(num - closed))
    check("ladder I2 closed form (pi/2)(w0^2 - 2 w0 + e) = quadrature of F2", worst < TOL,
          f"max difference {mp.nstr(worst, 3)} at 6 points")
    return F2, F3


def w1_of(F3, ee, w0v):
    """w1 from I_3 = alpha + beta w1 = 0 (F3 is linear in w1)"""
    a = fp(F3, (ee, w0v, 0))
    b = fp(F3, (ee, w0v, 1)) - a
    return -a / b, a, b


def check_planted(F2, F3):
    ln2 = mp.log(2)
    for w0v in (2, 0):
        i2 = fp(F2, (0, w0v, 0))
        check(f"planted e = 0: I2(w0 = {w0v}) = 0", abs(i2) < TOL, f"I2 = {mp.nstr(i2, 3)}")
    w1v, a, b = w1_of(F3, 0, 2)
    check("planted e = 0, w0 = 2: w1 = -4 ln 2 (README: W^2 a^2 = 2(D-3) - 4 ln 2 + ...)", abs(w1v + 4 * ln2) < TOL,
          f"w1 = {mp.nstr(w1v, 30)}, -4 ln 2 = {mp.nstr(-4 * ln2, 30)}")
    w1z, a, b = w1_of(F3, 0, 0)
    check("planted e = 0, w0 = 0: w1 = 0 (W = 0 is exact)", abs(w1z) < TOL, f"w1 = {mp.nstr(w1z, 3)}")
    for ee, w0v in ((0, 2), (0, 0), (mp.mpf(1) / 2, 1 + mp.sqrt(mp.mpf(1) / 2)), (mp.mpf(1) / 2, 1 - mp.sqrt(mp.mpf(1) / 2))):
        _, a, b = w1_of(F3, ee, w0v)
        check(f"planted w1 coefficient of I3 = dI2/dw0 = pi (w0 - 1), e = {mp.nstr(ee, 3)}, w0 = {mp.nstr(w0v, 6)}",
              abs(b - mp.pi * (w0v - 1)) < TOL, f"{mp.nstr(b, 25)} vs {mp.nstr(mp.pi * (w0v - 1), 25)}")
    # exactly solvable deformation: Y = cos(y)^(-kappa x) solves Y'' + p0 Y' + q Y = 0 with q = x kappa sec^2 - x^2 kappa^2 tan^2
    pf = [-2 / (s * c), 0, 0, 0]
    sign = 1 if mut == "family" else -1
    Qf = (kap / c**2, sign * kap**2 * t**2, 0 * y)
    Y1f = -kap * lc
    Y2f = kap**2 / 2 * lc**2
    F2f, F3f, r1f, r2f = build((kap,), pf, Qf, Y1f, Y2f)
    res = max(abs(r1f(mp.mpf("0.9"), mp.mpf("0.7"))), abs(r2f(mp.mpf("0.9"), mp.mpf("0.7"))))
    i2 = fp(F2f, (mp.mpf("0.7"),))
    i3 = fp(F3f, (mp.mpf("0.7"),))
    check("planted solvable family: Y1, Y2 solve the ladder", res < mp.mpf(10) ** -45, f"residual {mp.nstr(res, 3)}")
    check("planted solvable family: I2 = 0", abs(i2) < TOL, f"I2 = {mp.nstr(i2, 3)}")
    check("planted solvable family: I3 = 0", abs(i3) < TOL, f"I3 = {mp.nstr(i3, 3)}")


def check_merge(F2, F3):
    def root(ee, guess):
        return mp.findroot(lambda ww: fp(F2, (ee, ww, 0)), guess, tol=mp.mpf(10) ** -35, maxsteps=40)

    for delta in (mp.mpf("0.2"), mp.mpf("0.01")):
        eb = 1 - delta
        r = [root(eb, 1 + sg * mp.sqrt(delta) * (1 + mp.mpf("0.07"))) for sg in (-1, 1)]
        ok = all(abs(mp.im(v)) < TOL for v in r) and abs(r[0] - (1 - mp.sqrt(delta))) < TOL and abs(r[1] - (1 + mp.sqrt(delta))) < TOL
        check(f"merge below: e = 1 - {mp.nstr(delta, 3)}: real pair 1 -+ sqrt(delta)", ok,
              f"w = {mp.nstr(mp.re(r[0]), 15)}, {mp.nstr(mp.re(r[1]), 15)}")
        ea = 1 + delta
        r = [root(ea, 1 + sg * 1j * mp.sqrt(delta) * (1 + mp.mpf("0.07"))) for sg in (-1, 1)]
        ok = abs(r[0] - (1 - 1j * mp.sqrt(delta))) < TOL and abs(r[1] - (1 + 1j * mp.sqrt(delta))) < TOL
        check(f"merge above: e = 1 + {mp.nstr(delta, 3)}: complex pair 1 -+ i sqrt(delta)", ok,
              f"w = {mp.nstr(r[0], 12)}, {mp.nstr(r[1], 12)}")
    h = mp.mpf(10) ** -12
    i2 = fp(F2, (1, 1, 0))
    d2 = (fp(F2, (1, 1 + h, 0)) - fp(F2, (1, 1 - h, 0))) / (2 * h)
    check("merge: I2(1, 1) = 0 and dI2/dw0(1, 1) = 0 (double root)", abs(i2) < TOL and abs(d2) < mp.mpf(10) ** -20,
          f"I2 = {mp.nstr(i2, 3)}, dI2/dw0 = {mp.nstr(d2, 3)}")
    i3 = fp(F3, (1, 1, 0))
    check("merge: I3'(1, 1) = 3 pi / 2", abs(i3 - 3 * mp.pi / 2) < TOL,
          f"I3' = {mp.nstr(i3, 30)}, 3 pi/2 = {mp.nstr(3 * mp.pi / 2, 30)}")
    eps1 = -2 * i3 / mp.pi
    print(f"     e*(x) = 1 + x eps1 with eps1 = -(2/pi) I3' = {mp.nstr(eps1, 20)} (e = eps2 N1^2, x = 1/N1); with "
          f"e_task = eps2 (D-2)^2 = e (1 + x)^2 and u = 1/(D-2): e*_task = 1 + c1 u + ..., c1 = eps1 + 2 = "
          f"{mp.nstr(eps1 + 2, 20)}", flush=True)
    return eps1


def table(F3):
    print("     w1 on both branches (e = eps2 N1^2): Wh^2 = N1 w0 + w1 + O(1/N1)")
    print("     e      branch      w0                      w1")
    for ee in ("0", "0.1", "0.3", "0.5", "0.7", "0.9"):
        ev = mp.mpf(ee)
        for sg, name in ((1, "upper"), (-1, "lower")):
            w0v = 1 + sg * mp.sqrt(1 - ev)
            w1v = w1_of(F3, ev, w0v)[0]
            print(f"     {ee:5s}  {name}      {mp.nstr(w0v, 20):24s}{mp.nstr(w1v, 20)}", flush=True)


def main():
    print(f"merge_scaled.py {'--mutate=' + mut if mut else ''}", flush=True)
    guarded("background", check_background)
    guarded("near", check_near)
    guarded("series", check_series)
    got = guarded("ladder", check_ladder)
    if got is None:
        print("FAIL: ladder did not complete; the checks that need its integrands are not run")
        sys.exit(1)
    F2, F3 = got
    guarded("planted", lambda: check_planted(F2, F3))
    guarded("merge", lambda: check_merge(F2, F3))
    guarded("table", lambda: table(F3))
    print("PASS" if not FAILS else "FAIL: " + "; ".join(FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
