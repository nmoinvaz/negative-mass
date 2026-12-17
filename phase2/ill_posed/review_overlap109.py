#!/usr/bin/env python3
"""Independent review of overlap109.md (#574).

Shares no code with overlap109_*.py, modes.py, common.py, causal.py. Everything is rebuilt from the
statements in dg_proof/RESULTS.md (Lemma A for chi, Theorems 1, 3, 4) and from the reviewer's own
derivation of the Riccati comparison (review_overlap109.md section 1).

  python3 review_overlap109.py                 all checks, exit 1 if any fails
  python3 review_overlap109.py --mutate=NAME   break one input on purpose, must exit non-zero
  python3 review_overlap109.py --run-mutations run every mutation in a subprocess, exit 1 unless all fire
  python3 review_overlap109.py --part=A,B      run only some parts (A exact algebra, B shape, C rho_e,
                                               D K(6), E real mode, F tail/P)

Libraries: fractions (exact), mpmath (iv for enclosures, mp for the real mode), sympy (exact root counts).
What is shared with the note: the formulas V (static Zerilli, dg_proof 4.2), chi (Lemma A) and the
statement of Theorems 1, 3, 4 and of the certified monotone c*r_neg(l).  Nothing else.
"""
import sys, math, subprocess, time
from fractions import Fraction as F
from math import factorial
import mpmath as mpm
from mpmath import mp, iv
import sympy as sp

ARGS = sys.argv[1:]
MUT = None
PARTS = set("ABCDEFG")
for a in ARGS:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]
    if a.startswith("--part="):
        PARTS = set(a.split("=", 1)[1].split(","))

FAILS = []
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond), detail))
    print(("PASS " if cond else "FAIL ") + name + ("  " + detail if detail else ""), flush=True)
    if not cond:
        FAILS.append(name)


def hdr(s):
    print("\n== " + s, flush=True)


# ---------------------------------------------------------------- exact objects (Fractions)
def cof(l):
    L = l * (l + 1)
    c = (l + 2) * (l - 1)
    k = c * (c + 2) // 6
    return L, c, k


def chi_coeffs(l):
    """Lemma A: c_n = (n-2)((n-4)L+n-1)(l-n+3)_{2n-4}/(2^n (n-1)!^2); c_1 = 3/2 (the n = 1 Pochhammer
    index is -2 and is 1/L, so (n-2)(n-4)L/L/2 = 3/2), c_2 = 0."""
    L, c, k = cof(l)
    cn = {1: F(3, 2), 2: F(0)}
    for n in range(3, l + 3):
        p = 1
        for j in range(2 * n - 4):
            p *= (l - n + 3 + j)
        cn[n] = F((n - 2) * ((n - 4) * L + n - 1) * p, 2 ** n * factorial(n - 1) ** 2)
    return cn


def peval(coef, r):
    """coef: dict power->Fraction"""
    s = F(0)
    for n, v in coef.items():
        s += v * r ** n
    return s


def pder(coef):
    return {n - 1: n * v for n, v in coef.items() if n > 0}


def exact_funcs(l):
    """returns functions of a Fraction r > 0: chi, g (d/dx of log psi0), V, Vhat_a = 2g^2-V, Vhat_b = g^2 - g_x"""
    L, c, k = cof(l)
    cn = chi_coeffs(l)
    d1 = pder(cn)
    d2 = pder(d1)
    lam = F(c, 2)
    vfac = F(1) if MUT != "Vcoef" else F(101, 100)

    def V(r):
        f = 1 + 2 / r
        return vfac * 2 * f * (lam ** 2 * r ** 2 * ((lam + 1) * r - 3) + 9 * (lam * r - 1)) / (r ** 3 * (lam * r - 3) ** 2)

    def parts(r):
        X0, X1, X2 = peval(cn, r), peval(d1, r), peval(d2, r)
        f = 1 + 2 / r
        u = X1 / X0
        du = X2 / X0 - u * u
        den = c * r - 6
        h = c / den
        dh = -c * c / den ** 2
        g = f * (u - h)
        g_r = (-2 / r ** 2) * (u - h) + f * (du - dh)
        g_x = f * g_r
        return g, g_x, X0

    def Vhat_a(r):
        g, g_x, X0 = parts(r)
        return 2 * g * g - V(r)

    def Vhat_b(r):
        g, g_x, X0 = parts(r)
        return g * g - g_x

    def zres(r):
        # psi0 = chi/(c r - 6); psi0_xx - V psi0, evaluated exactly
        X0, X1, X2 = peval(cn, r), peval(d1, r), peval(d2, r)
        den = c * r - 6
        f = 1 + 2 / r
        p = X0 / den
        p_r = X1 / den - c * X0 / den ** 2
        p_rr = X2 / den - 2 * c * X1 / den ** 2 + 2 * c * c * X0 / den ** 3
        f_r = -2 / r ** 2
        p_xx = f * (f_r * p_r + f * p_rr)
        return p_xx - V(r) * p

    return dict(cn=cn, d1=d1, V=V, parts=parts, Vhat_a=Vhat_a, Vhat_b=Vhat_b, zres=zres, c=c, k=k, L=L)


# ---------------------------------------------------------------- part A
def partA():
    hdr("A. exact algebra (Fractions): chi solves the static Zerilli equation, Vhat = g^2 - g' = 2g^2 - V")
    for l in (3, 6, 12, 24):
        E = exact_funcs(l)
        pts = [F(1, 7), F(3, 10), F(5, 3), F(11, 2), F(40, 3)]
        pts = [p for p in pts if abs(E["c"] * p - 6) > F(1, 100)]
        worst = max(abs(E["zres"](p)) for p in pts)
        check(f"A1 l={l}: psi0_xx = V psi0 exactly at {len(pts)} rational r", worst == 0, f"max|res|={float(worst):.3g}")
        worst2 = max(abs(E["Vhat_a"](p) - E["Vhat_b"](p)) for p in pts)
        check(f"A2 l={l}: g^2-g_x == 2g^2-V exactly", worst2 == 0, f"max|diff|={float(worst2):.3g}")
    # A3: the rescaled form V/c^4 = 8(2+eps rho)N_Z/(rho^4 (rho-6)^2) used by the staircase
    for l in (6, 9, 40):
        E = exact_funcs(l)
        c = E["c"]
        ok = True
        for rr in (F(1, 5), F(3, 7), F(2), F(9, 2)):
            rho = c * rr
            eps = F(1, c)
            NZ = (1 + 2 * eps) * rho ** 3 / 8 - 3 * rho ** 2 / 4 + 9 * rho / 2 - 9
            form = c ** 4 * 8 * (2 + eps * rho) * NZ / (rho ** 4 * (rho - 6) ** 2)
            ok &= (form == E["V"](rr))
        check(f"A3 l={l}: V = c^4 * 8(2+eps rho)N_Z/(rho^4(rho-6)^2) exactly", ok)


# ---------------------------------------------------------------- part B  (shape of Vhat, Pi)
def numer_poly_Vhat(l):
    """exact numerator polynomial (in r) of Vhat for given l, removable factor at r_s cancelled."""
    L, c, k = cof(l)
    cn = chi_coeffs(l)
    r = sp.symbols("r", positive=True)
    chi = sum(sp.Rational(v.numerator, v.denominator) * r ** n for n, v in cn.items())
    lam = sp.Rational(c, 2)
    f = 1 + 2 / r
    V = 2 * f * (lam ** 2 * r ** 2 * ((lam + 1) * r - 3) + 9 * (lam * r - 1)) / (r ** 3 * (lam * r - 3) ** 2)
    g = f * (sp.diff(chi, r) / chi - c / (c * r - 6))
    Vh = sp.cancel(sp.together(2 * g ** 2 - V))
    num, den = sp.fraction(Vh)
    return r, sp.Poly(num, r), sp.Poly(den, r)


def partB():
    hdr("B. sign pattern of Vhat for l = 6..12 from the exact numerator (Theorems 3, 4, the shape the Lemma G uses)")
    for l in range(6, 13):
        L, c, k = cof(l)
        r, N, D = numer_poly_Vhat(l)
        # denominator must have no zero on (0, inf): factors r^a (r+2)^b chi^2 ...  check by root count
        D0 = strip_r(D, r)
        dpos = D0.count_roots(0, None) if D0.degree() > 0 else 0
        # a removable singularity at r_s must be gone
        rs = sp.Rational(6, c)
        gone = (D.eval(rs) != 0)
        N0 = strip_r(N, r)
        npos = N0.count_roots(0, None)
        nsq = sp.Poly(sp.quo(N0, sp.gcd(N0, N0.diff(r))), r).count_roots(0, None) if N0.degree() > 0 else 0
        check(f"B1 l={l}: denominator of Vhat has no positive root and no pole at r_s", dpos == 0 and gone, f"deg num={N.degree()} deg den={D.degree()}")
        check(f"B2 l={l}: Vhat has exactly 2 positive zeros, both simple", npos == 2 and nsq == 2, f"count={npos}, squarefree count={nsq}")
        # order: sign on (0, r_s) positive, then negative, then positive
        E = exact_funcs(l)
        s_small = E["Vhat_a"](F(1, 10 * c))
        s_rs = E["Vhat_a"](F(6, c) + F(1, 1000 * c)) if False else E["Vhat_a"](F(6, c) * F(1001, 1000))
        mid = E["Vhat_a"](F(8, c))
        far = E["Vhat_a"](F(11, c))
        check(f"B3 l={l}: signs (0,r_s)+, r_s+, rho=8 -, rho=11 +", s_small > 0 and s_rs > 0 and mid < 0 and far > 0,
              f"rho=0.1:{float(s_small):.3g} 6.006:{float(s_rs):.3g} 8:{float(mid):.3g} 11:{float(far):.3g}")
    # Psi-hat = (r+2)^k e^{-k r/2} Pi(r)/(r chi): exact division by (c r - 6) and positivity of Pi
    for l in (6, 8, 12, 16):
        L, c, k = cof(l)
        Pi = Pi_poly(l)
        r = sp.symbols("r")
        P = sp.Poly(sum(sp.Rational(v.numerator, v.denominator) * r ** n for n, v in Pi.items()), r)
        low = min(n for n, v in Pi.items() if v != 0)
        P0 = strip_r(P, r)
        npos = P0.count_roots(0, None)
        check(f"B4 l={l}: Pi divisible by (cr-6); Pi ~ r^{low} at 0; no root in (0, inf)",
              low == 5 and npos == 0 and all(v > 0 for n, v in Pi.items() if n >= low),
              f"lowest power {low}, all coefficients > 0: {all(v > 0 for n, v in Pi.items() if n >= low)}")


def partB5():
    ok, worst = True, 0
    for l in range(2, 121):
        Pi = Pi_poly(l)
        low = min(Pi)
        ok &= (low == 5 and all(v > 0 for v in Pi.values()))
    check("B5 Pi has lowest power r^5 and every coefficient > 0 for l = 2..120 (exact division by (cr-6), remainder 0), so psi > 0", ok)


def strip_r(P, r):
    """divide out the factor r^m (roots at 0 are not in (0, inf))"""
    while P.eval(0) == 0 and not P.is_zero:
        P = sp.Poly(sp.quo(P.as_expr(), r), r)
    return P


def pdivmod_lin(coef, a, b):
    """divide polynomial by (a r - b) exactly (Fractions), returns quotient dict and remainder"""
    deg = max(coef)
    cs = [coef.get(n, F(0)) for n in range(deg + 1)]
    q = [F(0)] * deg
    rem = cs[:]
    for n in range(deg, 0, -1):
        q[n - 1] = rem[n] / a
        rem[n - 1] += q[n - 1] * b
        rem[n] = F(0)
    return {n: v for n, v in enumerate(q)}, rem[0]


def Pi_poly(l):
    """Psi-hat = f Psi_DG (chi'/chi - 1/r - k/(r+2) + k/2): P = r(r+2)chi' - chi((r+2) + k r - k r (r+2)/2), Pi = P/(cr-6)."""
    L, c, k = cof(l)
    cn = chi_coeffs(l)
    d1 = pder(cn)
    P = {}

    def add(n, v):
        P[n] = P.get(n, F(0)) + v

    for n, v in d1.items():
        add(n + 2, v)
        add(n + 1, 2 * v)
    for n, v in cn.items():
        add(n + 1, -v)                       # -(r+2) chi -> -r chi - 2 chi
        add(n, -2 * v)
        add(n + 1, -k * v)                   # -k r chi
        add(n + 2, k * v / 2)                # + k r(r+2)/2 chi
        add(n + 1, k * v)
    q, rem = pdivmod_lin(P, c, 6)
    assert rem == 0, ("remainder", l, rem)
    return {n: v for n, v in q.items() if v != 0}


# ---------------------------------------------------------------- part C  (rho_e)
def bisect_sign(fn, lo, hi, n=50):
    """fn(lo) and fn(hi) of opposite sign (exact); returns bracket (lo, hi) of width (hi-lo)/2^n"""
    slo = fn(lo) > 0
    assert (fn(hi) > 0) != slo
    for _ in range(n):
        mid = (lo + hi) / 2
        if (fn(mid) > 0) == slo:
            lo = mid
        else:
            hi = mid
    return lo, hi


def rho_neg_bracket(l, n=50):
    E = exact_funcs(l)
    c = E["c"]
    lo, hi = bisect_sign(lambda rho: E["Vhat_a"](rho / c), F(9), F(11), n)
    return lo, hi


def rho_star_bracket(l, n=50):
    E = exact_funcs(l)
    c = E["c"]

    def gsign(rho):
        g, gx, X0 = E["parts"](rho / c)
        return g

    return bisect_sign(gsign, F(7), F(10), n)


RHO_E6 = None


def partC():
    global RHO_E6
    hdr("C. certified rho_e(6) >= c r_neg(l) for l >= 6 (exact signs), and spot checks of the monotone hypotheses")
    E6 = exact_funcs(6)
    lo, hi = rho_neg_bracket(6, 60)
    print(f"  c*r_neg(6) in [{float(lo):.9f}, {float(hi):.9f}]")
    rho_e = F(math.ceil(float(hi) * 10 ** 6), 10 ** 6) + F(1, 10 ** 6)
    if MUT == "xe":
        rho_e = F(9)
    RHO_E6 = rho_e
    # Theorem 3: Vhat < 0 on [r_*, r_neg), Vhat > 0 beyond; rho_e > r_* so Vhat(rho_e) > 0 puts rho_e beyond r_neg
    check("C1 Vhat_6(rho_e/c) > 0 exactly at rho_e = %s and rho_e > 9.1152" % float(rho_e),
          E6["Vhat_a"](rho_e / 40) > 0 and rho_e > F(91152, 10000), f"rho_e={float(rho_e):.6f}")
    check("C2 Vhat_6 < 0 at rho_e - 5e-5 (so rho_e is close to the root, no slack hidden)", E6["Vhat_a"]((rho_e - F(5, 10 ** 5)) / 40) < 0)
    prev = None
    ok_dec, ok_below, ok_star = True, True, True
    rows = []
    for l in list(range(6, 41)) + [60, 100]:
        a, b = rho_neg_bracket(l, 40)
        sa, sb = rho_star_bracket(l, 40)
        rows.append((l, float(b), float(sb)))
        if prev is not None:
            ok_dec &= (b < prev)
        prev = b
        ok_below &= (b < rho_e)
        ok_star &= (sb < F(91152, 10000))
    print("  c r_neg(l):", ", ".join(f"{l}:{x:.5f}" for l, x, _ in rows[:6]), "...", f"100:{rows[-1][1]:.5f}")
    print("  c r_*(l):  ", ", ".join(f"{l}:{x:.5f}" for l, _, x in rows[:6]), "...", f"100:{rows[-1][2]:.5f}")
    check("C3 (listed hypothesis, spot check l=6..40,60,100) c*r_neg(l) strictly decreasing and below rho_e(6)", ok_dec and ok_below)
    check("C4 (listed hypothesis, spot check) c*r_*(l) <= 9.1152 for l=6..40,60,100", ok_star)
    check("C5 (listed) 9.6359 <= c*r_neg(l) for the same l", all(x >= 9.6359 for _, x, _ in rows))


# ---------------------------------------------------------------- part D  (K(L0) by staircase)
iv.dps = 40


def ivsqrt(x):
    return iv.sqrt(x)


def Vh_hat(rho, eps):
    """V/c^4 as a function of rho = c r, eps = 1/c"""
    NZ = (1 + 2 * eps) * rho ** 3 / 8 - 3 * rho ** 2 / 4 + 9 * rho / 2 - 9
    return 8 * (2 + eps * rho) * NZ / (rho ** 4 * (rho - 6) ** 2)


def up(x):
    return iv.mpf(x.b)


def lo_(x):
    return iv.mpf(x.a)


def Phi(a, d, G, mut=None):
    q = (G + a) / (G - a)
    if mut == "phi":
        q = (G - a) / (G + a)
    e = iv.exp(2 * a * d)
    return a * (q * e + 1) / (q * e - 1)


def K_uniform(L0, rho_e, ratio=F(1002, 1000), rhoT=2000, t=F(3, 2), theta=F(9, 10), mut=None, verbose=True):
    L, c0, k0 = cof(L0)
    eps0 = iv.mpf(1) / c0
    eps0f = F(1, c0)
    # grid of exact dyadic rationals
    rhos = []
    x = F(13, 2)
    SC = 2 ** 40
    while True:
        xr = F(round(x * SC), SC)
        rhos.append(xr)
        if xr >= rhoT:
            break
        x = x * ratio
    N = len(rhos) - 1
    rho_iv = [iv.mpf(r.numerator) / iv.mpf(r.denominator) for r in rhos]
    eps_a = eps0 if mut != "eps0" else iv.mpf(0)
    a = []
    for k in range(N + 1):
        v = Vh_hat(rho_iv[k], eps_a)
        ak = up(ivsqrt(v))
        if mut == "ahalf":
            ak = ak / 2
        a.append(ak)
    d = []
    for k in range(N):
        dk = (rho_iv[k + 1] ** 2 - rho_iv[k] ** 2) / (2 * (2 + eps0 * rho_iv[k + 1]))
        d.append(lo_(dk))
    G = [None] * (N + 1)
    G[1] = up(a[0] * (iv.exp(2 * a[0] * d[0]) + 1) / (iv.exp(2 * a[0] * d[0]) - 1))
    ok_gt = True
    for k in range(1, N):
        ok_gt &= bool(a[k] < G[k])
        G[k + 1] = up(Phi(a[k], d[k], G[k], mut))
    ok_gt &= bool(a[N] < G[N])
    ok_dec = all(G[k + 1] < G[k] for k in range(1, N))
    # S': suffix maxima of 2 G_j^2 - Vlow(rho_{j+1})
    def Vlow(rho):
        NZ0 = rho ** 3 / 8 - 3 * rho ** 2 / 4 + 9 * rho / 2 - 9
        return lo_(8 * 2 * NZ0 / (rho ** 4 * (rho - 6) ** 2))

    R = [None] * (N + 1)
    R[N] = up(2 * G[N] ** 2)
    for j in range(N - 1, 0, -1):
        cand = up(2 * G[j] ** 2 - Vlow(rho_iv[j + 1]))
        R[j] = cand if cand > R[j + 1] else R[j + 1]
    om = iv.mpf(1) / 12
    kk0 = max(k for k in range(N + 1) if rhos[k] <= F(96359, 10000))
    steps = iv.mpf(0)
    for k in range(kk0, N):
        ell = up((rho_iv[k + 1] ** 2 - rho_iv[k] ** 2) / 4)
        steps += (iv.sqrt(om ** 2 + R[k]) - om) * ell
    steps = steps.b
    Rhump = R[kk0] if mut != "hump" else R[kk0] / 100
    width = rho_e ** 2 / 4 - F(9) / (1 + 3 * eps0f)
    hump = ((iv.sqrt(om ** 2 + Rhump) - om) * iv.mpf(width.numerator) / iv.mpf(width.denominator)).b
    rT = iv.mpf(rhoT)
    th, tt = iv.mpf(theta.numerator) / theta.denominator, iv.mpf(t.numerator) / t.denominator
    T = (12 * (1 + tt) / (th ** 2 * (th * rT - 6)) + 48 * (1 + 1 / tt) * (1 / rT ** 2 + eps0 / rT) / (1 - th ** 2) ** 2).b
    if mut == "tail":
        T = (iv.mpf(T) / 30).b
    xe_term = iv.log((1 + 2 * eps0) * iv.mpf(rho_e.numerator) ** 2 / iv.mpf(rho_e.denominator) ** 2 / 48 + iv.mpf(1) / 2) / 2
    xs_term = 3 * (1 + 2 * eps0) / (4 * (1 + 3 * eps0))
    K = (xe_term - xs_term + hump + steps + T).b
    out = dict(K=float(K), hump=float(hump), steps=float(steps), T=float(T), N=N, kk0=kk0,
               ratio_Rneg=float((144 * R[kk0]).b), xe_term=float(xe_term.b), xs_term=float(xs_term.a),
               ok_gt=ok_gt, ok_dec=ok_dec, rhos=rhos, G=[float(g.b) if g is not None else None for g in G],
               R=[float(r.b) if r is not None else None for r in R])
    out["Rraw_iv"] = R
    return out


KRES = {}


def partD():
    hdr("D. K(6): reviewer's own staircase (Lemma S, S'), hump and tail terms of Corollary U, in mpmath iv")
    if RHO_E6 is None:
        partC()
    t0 = time.time()
    r = K_uniform(6, RHO_E6, mut=MUT)
    KRES["6"] = r
    print(f"  grid points {r['N']+1}, k0={r['kk0']}, rho_k0={float(r['rhos'][r['kk0']]):.4f}  ({time.time()-t0:.0f}s)")
    print(f"  xe-term {r['xe_term']:.4f}  -xs-term {-r['xs_term']:.4f}  hump {r['hump']:.4f}  steps {r['steps']:.4f}  tail T {r['T']:.4f}  R(x_neg)/w^2 <= {r['ratio_Rneg']:.3f}")
    print(f"  K(6) = {r['K']:.4f}   (note: 5.972 = 0.476 - 0.733 + 2.048 + 4.132 + 0.049)")
    check("D0 staircase hypotheses on the 1.002 grid: a_k < G_k, G_k strictly decreasing", r["ok_gt"] and r["ok_dec"])
    rows = [("1.002 (the note's grid)", r)]
    for ratio, name in ((F(1001, 1000), "1.001"), (F(10005, 10000), "1.0005")):
        rr = K_uniform(6, RHO_E6, ratio=ratio, mut=MUT)
        rows.append((name, rr))
        KRES["6@" + name] = rr
    print("  grid ratio         K(6)     hump    steps    T       grid points")
    for name, rr in rows:
        print(f"  {name:<22} {rr['K']:.4f}  {rr['hump']:.4f}  {rr['steps']:.4f}  {rr['T']:.4f}  {rr['N']+1}")
    check("D1 staircase hypotheses: a_k < G_k at every grid point, G_k strictly decreasing (all three grids)",
          all(rr["ok_gt"] and rr["ok_dec"] for _, rr in rows))
    check("D2 K(6) reproduced on the note's grid: |K - 5.972| <= 0.01", abs(r["K"] - 5.972) <= 0.01, f"K={r['K']:.4f}, difference {r['K']-5.972:+.4f}")
    check("D3 a bound at least as strong as K(6) = 5.972 exists: K(6) <= 5.972 on the 1.001 grid", rows[1][1]["K"] <= 5.972, f"K={rows[1][1]['K']:.4f}")
    check("D4 K(6) <= 6 (the note's U1 cap)", r["K"] <= 6)
    # K(L0) table, own rho_e(L0) from exact signs
    print("  K(L0) with the reviewer's own rho_e(L0), grid 1.001  (note: 5.006, 4.331, 3.926, 3.838, 3.796)")
    note = {8: 5.006, 12: 4.331, 24: 3.926, 40: 3.838, 100: 3.796}
    okK = True
    for L0 in (8, 12, 24, 40, 100):
        hi = rho_neg_bracket(L0, 50)[1]
        re = F(math.ceil(float(hi) * 10 ** 6), 10 ** 6) + F(1, 10 ** 6)
        rr = K_uniform(L0, re, ratio=F(1001, 1000), mut=MUT)
        KRES[f"K{L0}"] = rr
        okK &= abs(rr["K"] - note[L0]) <= 0.02 and rr["ok_gt"]
        print(f"    L0={L0:<4} rho_e={float(re):.6f}  K={rr['K']:.4f}  (note {note[L0]})  hump {rr['hump']:.3f} steps {rr['steps']:.3f} T {rr['T']:.3f}")
    check("D5 K(L0) for L0 = 8, 12, 24, 40, 100 within 0.02 of the note's table (or below)", okK)
    # K(1000): rho_e from the listed Theorem M, c r_neg(l) <= rho_neg + 6.101/c for l >= 500 (rho_neg = 9.635989442586144)
    c1000 = cof(1000)[1]
    re1000 = F(9635989443, 10 ** 9) + F(6101, 1000) / c1000
    re1000 = F(math.ceil(float(re1000) * 10 ** 6), 10 ** 6)
    r1000 = K_uniform(1000, re1000, ratio=F(1001, 1000), mut=MUT)
    KRES["K1000"] = r1000
    print(f"    L0=1000 rho_e={float(re1000):.6f} (listed Theorem M)  K={r1000['K']:.4f}  (note 3.788)")
    check("D6 K(1000) within 0.02 of the note's 3.788 (or below)", r1000["K"] <= 3.788 + 0.02 and r1000["ok_gt"], f"K={r1000['K']:.4f}")


# ---------------------------------------------------------------- part E  (the real mode against each lemma)
mp.dps = 50


class Mode:
    """psi_l = Psi-hat/||Psi-hat|| built from the exact polynomials chi, Pi (own code)."""

    def __init__(self, l):
        self.l = l
        L, c, k = cof(l)
        self.c, self.k, self.L = c, k, L
        self.om = mpm.mpf(k) / 2
        cn = chi_coeffs(l)
        d1 = pder(cn)
        Pi = Pi_poly(l)
        self.chi = [mpm.mpf(cn.get(n, 0).numerator) / cn.get(n, F(1)).denominator for n in range(max(cn) + 1)]
        self.chi1 = [mpm.mpf(d1.get(n, F(0)).numerator) / d1.get(n, F(1)).denominator for n in range(max(d1) + 1)]
        self.Pi = [mpm.mpf(Pi.get(n, F(0)).numerator) / Pi.get(n, F(1)).denominator for n in range(max(Pi) + 1)]
        self.Pi1 = [n * self.Pi[n] for n in range(1, len(self.Pi))]
        self.lam = mpm.mpf(c) / 2

    @staticmethod
    def horner(co, r):
        s_ = mpm.mpf(0)
        for v in reversed(co):
            s_ = s_ * r + v
        return s_

    def lnpsi_un(self, r):
        r = mpm.mpf(r)
        return (self.k * mpm.log(r + 2) - self.k * r / 2 + mpm.log(self.horner(self.Pi, r))
                - mpm.log(r) - mpm.log(self.horner(self.chi, r)))

    def dln_dr(self, r):
        r = mpm.mpf(r)
        return (self.k / (r + 2) - mpm.mpf(self.k) / 2 + self.horner(self.Pi1, r) / self.horner(self.Pi, r)
                - 1 / r - self.horner(self.chi1, r) / self.horner(self.chi, r))

    def w(self, r):
        r = mpm.mpf(r)
        return -(1 + 2 / r) * self.dln_dr(r)

    def g(self, r):
        r = mpm.mpf(r)
        return (1 + 2 / r) * (self.horner(self.chi1, r) / self.horner(self.chi, r) - self.c / (self.c * r - 6))

    def V(self, r):
        r = mpm.mpf(r)
        lam = self.lam
        return 2 * (1 + 2 / r) * (lam ** 2 * r ** 2 * ((lam + 1) * r - 3) + 9 * (lam * r - 1)) / (r ** 3 * (lam * r - 3) ** 2)

    def Vhat(self, r):
        return 2 * self.g(r) ** 2 - self.V(r)

    @staticmethod
    def x_of_r(r):
        r = mpm.mpf(r)
        return r - 2 * mpm.log(1 + r / 2)

    @staticmethod
    def r_of_x(x):
        x = mpm.mpf(x)
        r0 = 2 * mpm.sqrt(x) * (1 + mpm.sqrt(x) / 3) if x < 1 else x + 2 * mpm.log(1 + x)
        return mpm.findroot(lambda r: r - 2 * mpm.log(1 + r / 2) - x, r0, tol=mpm.mpf(10) ** -40)

    def setup(self):
        # peak of psi: w(r_m) = 0 between r_low and r_neg
        c = self.c
        rl = rho_low_bracket(self.l)
        rn = rho_neg_bracket(self.l, 50)
        self.rho_low = (float(rl[0]), float(rl[1]))
        self.rho_neg = (float(rn[0]), float(rn[1]))
        a, b = mpm.mpf(self.rho_low[1]) / c, mpm.mpf(self.rho_neg[0]) / c
        self.r_m = mpm.findroot(lambda r: self.w(r), (a, b), solver="anderson", tol=mpm.mpf(10) ** -35)
        self.lnpk = self.lnpsi_un(self.r_m)
        # norm: int Psi^2 dx = int Psi^2 r/(r+2) dr
        def integrand(r):
            return mpm.exp(2 * (self.lnpsi_un(r) - self.lnpk)) * r / (r + 2)

        r_up = self.r_m
        while 2 * (self.lnpsi_un(r_up) - self.lnpk) > -150:
            r_up *= mpm.mpf(3) / 2
        nodes = [mpm.mpf(0)] + [self.r_m * mpm.mpf(f_) for f_ in (0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.5, 2, 3)]
        nodes = [q for q in nodes if q < r_up] + [r_up]
        self.lnN = self.lnpk / 1 * 0 + mpm.log(mpm.quad(integrand, nodes)) / 2   # ln of ||Psi||/Psi_max
        self.lnpsi_max = -self.lnN                                                  # ln psi_max = ln(Psi_max/||Psi||)
        return self

    def lnpsi(self, r):
        return self.lnpsi_un(r) - self.lnpk - self.lnN + 0 * self.lnpk + self.lnpk * 0 + self.lnpk - self.lnpk

    def lnpsi_norm(self, r):
        """ln psi(r) with the unit L2(dx) normalisation"""
        return self.lnpsi_un(r) - self.lnpk - self.lnN


def rho_low_bracket(l, n=50):
    E = exact_funcs(l)
    c = E["c"]
    return bisect_sign(lambda rho: E["Vhat_a"](rho / c), F(6) + F(1, 100), F(8), n)


def partE():
    hdr("E. the real mode (own exact Pi, chi; mp 50 digits) against each lemma")
    if RHO_E6 is None:
        partC()
    if "6" not in KRES:
        KRES["6"] = K_uniform(6, RHO_E6, mut=MUT)
    KRES["6f"] = K_uniform(6, RHO_E6, ratio=F(1001, 1000), mut=MUT)
    kr = KRES["6"]
    for l in (6, 8, 12, 16):
        t0 = time.time()
        M = Mode(l).setup()
        c, k, om = M.c, M.k, M.om
        print(f"  -- l={l}: c={c} omega={k//2} rho_low={M.rho_low[1]:.5f} rho_neg={M.rho_neg[0]:.5f} peak rho_m={float(M.r_m*c):.5f} ({time.time()-t0:.0f}s)")
        # E1 ODE: w' = w^2 - (Vhat + omega^2), in x
        worst = 0
        for rr in (M.r_m * 0.5, M.r_m, M.r_m * 1.3, M.r_m * 2, M.r_m * 5, mpm.mpf(1)):
            dw = mpm.diff(lambda q: M.w(q), rr) * (1 + 2 / rr)
            lhs = M.w(rr) ** 2 - (M.Vhat(rr) + om ** 2)
            worst = max(worst, abs(dw - lhs) / (abs(lhs) + abs(dw) + 1))
        check(f"E1 l={l}: own Psi-hat satisfies w' = w^2 - (Vhat + omega^2) with Vhat = 2g^2 - V", worst < mpm.mpf(10) ** -20, f"rel.res={float(worst):.2e}")
        # E2 positivity (exact for l in B4), and psi_max location
        check(f"E2 l={l}: x_low < x_m < x_neg (peak inside the negative well)", M.rho_low[1] < float(M.r_m * c) < M.rho_neg[0], f"{M.rho_low[1]:.4f} < {float(M.r_m*c):.4f} < {M.rho_neg[0]:.4f}")
        # normalisation consistent: int psi^2 dx = 1 by construction; check psi_max^2 against lemma G.4
        rho_e_l = rho_neg_bracket(l, 50)[1]
        xe = M.x_of_r(mpm.mpf(rho_e_l.numerator) / rho_e_l.denominator / c)
        lnpm = M.lnpsi_max
        bound = -mpm.log(xe + 1 / (2 * om))
        xe_used = xe / 10 if MUT == "psimax" else xe
        bound_used = -mpm.log(xe_used + 1 / (2 * om))
        check(f"E3 l={l}: Lemma G.4  psi_max^2 >= 1/(x_e + 1/(2w))   (ln psi_max^2 = {float(2*lnpm):.4f}, ln bound = {float(bound_used):.4f})",
              2 * lnpm >= bound_used - mpm.mpf(10) ** -30, f"slack = {float(2*lnpm - bound_used):.3f} nats")
        # E4 Lemma G.3: w >= omega on [x_neg, inf)
        om_t = om * (mpm.mpf(105) / 100 if MUT == "decay" else 1)
        rs_ = [M.rho_neg[1] / c * (mpm.mpf(1) + q) for q in (0, 0.001, 0.01, 0.05, 0.2, 0.5, 1, 2, 5, 20, 100, 1000)]
        wmin = min(M.w(r_) / om_t for r_ in rs_)
        check(f"E4 l={l}: Lemma G.3  w >= omega on [x_neg, inf) (sampled 12 points to r = 1000 r_neg), min w/omega", wmin >= 1, f"min w/omega = {float(wmin):.4f}")
        # E5 Lemma R: w(z) <= sqrt(omega^2 + R(z)) with R from the staircase (hat units, eps0 = 1/40, valid for l>=6)
        rhos, Rh = kr["rhos"], kr["R"]
        k0 = kr["kk0"]
        ok = True
        worst_ratio = 0
        for j in range(k0, len(rhos) - 1, 7):
            r_ = mpm.mpf(rhos[j].numerator) / rhos[j].denominator / c
            Qh = mpm.sqrt((M.om / c ** 2) ** 2 + Rh[j])
            worst_ratio = max(worst_ratio, (M.w(r_) / c ** 2) / Qh)
        # on [x_m, x_neg] R = R(x_neg) <= R_k0
        for fr in (0, 0.25, 0.5, 0.75, 1.0):
            r_ = M.r_m + (mpm.mpf(M.rho_neg[0]) / c - M.r_m) * fr
            Qh = mpm.sqrt((M.om / c ** 2) ** 2 + Rh[k0])
            worst_ratio = max(worst_ratio, (M.w(r_) / c ** 2) / Qh)
        check(f"E5 l={l}: Lemma R  w <= sqrt(omega^2+R) with the staircase R, max ratio", worst_ratio <= 1, f"max w/Q = {float(worst_ratio):.4f}")
        # E6 staircase: sup_{x>=y_k} g <= G_k (hat), and R_k >= sup Vhat^+
        Gh = kr["G"]
        pts = list(range(1, len(rhos) - 1, 11))
        gh = {}
        vh = {}
        for j in pts:
            r_ = mpm.mpf(rhos[j].numerator) / rhos[j].denominator / c
            gh[j] = M.g(r_) / c ** 2
            vh[j] = max(M.Vhat(r_) / c ** 4, 0)
        gsuf, vsuf = -1e9, 0
        okG, okR, minG, minR = True, True, 1e9, 1e9
        for j in reversed(pts):
            gsuf = max(gsuf, gh[j])
            vsuf = max(vsuf, vh[j])
            if j >= 1 and Gh[j] is not None:
                okG &= (gsuf <= Gh[j])
                minG = min(minG, Gh[j] / gsuf if gsuf > 0 else 1e9)
            if j >= k0 and Rh[j] is not None:
                okR &= (vsuf <= Rh[j])
                minR = min(minR, Rh[j] / vsuf if vsuf > 0 else 1e9)
        check(f"E6 l={l}: Lemma S  sup_(x>=y_k) g <= G_k at {len(pts)} sample points (min G_k/sup g = {float(minG):.3f})", okG)
        check(f"E7 l={l}: Lemma S' sup_(x>=y_k) Vhat^+ <= R_k, k >= k0 (min R_k/sup = {float(minR):.3f})", okR)
        KRES[f"mode{l}"] = dict(minG=float(minG), minR=float(minR), slack_psimax=float(2 * lnpm - bound))
    # tail check for l = 6 : true int_{x(rho_T)}^inf (Q_true - omega) dz <= T
    M = Mode(6)
    c = 40
    om = M.om
    rT = mpm.mpf(2000) / c

    def Qm(z_r):
        return mpm.sqrt(om ** 2 + max(M.Vhat(z_r), 0)) - om

    # Vhat decreasing beyond rho_T (checked on a grid), so sup_{x>=z} Vhat = Vhat(z)
    grid = [rT * mpm.mpf(1.3) ** j for j in range(0, 30)]
    mono = all(M.Vhat(a_) >= M.Vhat(b_) for a_, b_ in zip(grid, grid[1:]))
    tail = mpm.quad(lambda r_: Qm(r_) * r_ / (r_ + 2), [rT, 2 * rT, 10 * rT, 100 * rT, 10 ** 4 * rT, 10 ** 8 * rT])
    Tn = KRES["6"]["T"] * (1 / mpm.mpf(200) if MUT == "tail" else 1)
    check(f"E8 l=6: tail beyond rho_T=2000: Vhat decreasing there and true int (Q - omega) dz = {float(tail):.4g} <= T = {float(Tn):.4g}", mono and tail <= Tn, f"ratio T/true = {float(Tn/tail):.1f}")


# ---------------------------------------------------------------- part F  (Lemma E, Proposition P, elementary inequalities)
def sup_vhat(M, r_from, r_to=None, n=700):
    """max of Vhat on [r_from, r_to] by a geometric grid (own mode object), plus local refinement"""
    r_to = r_to or r_from * 2000
    best, arg = mpm.mpf(-1), None
    ratio = (mpm.mpf(r_to) / r_from) ** (mpm.mpf(1) / n)
    r_ = mpm.mpf(r_from)
    for _ in range(n + 1):
        v = M.Vhat(r_)
        if v > best:
            best, arg = v, r_
        r_ *= ratio
    return best, arg


def partF():
    hdr("F. Lemma E, Proposition P and the elementary inequalities")
    # F1: u - ln(1+u) >= u^2/(2(1+u)) and x <= r^2/4 on a grid; the bound for omega*x_s in Corollary U
    us = [mpm.mpf(j) / 50 for j in range(1, 4000)]
    ok1 = all(u - mpm.log(1 + u) >= u * u / (2 * (1 + u)) for u in us)
    ok2 = all(2 * (u - mpm.log(1 + u)) <= u * u for u in us)
    check("F1 x(r) = r - 2 ln(1+r/2) satisfies x >= (r^2/4)/(1+r/2) and x <= r^2/4 (4000 points, r = 0.04..400)", ok1 and ok2)
    # F2: V <= V+ = c^2 (c+2)(2+r)/(r(cr-6)^2) exactly at rational points, V+ decreasing in r
    ok = True
    for l in (3, 6, 12, 24, 40):
        E = exact_funcs(l)
        c = E["c"]
        for rr in (F(61, 10) / c, F(8) / c, F(10) / c, F(30) / c, F(1), F(7), F(50)):
            Vp = F(c * c * (c + 2)) * (2 + rr) / (rr * (c * rr - 6) ** 2)
            ok &= E["V"](rr) <= Vp
    check("F2 V <= V+ (exact rationals, l = 3..40, r > r_s)", ok)
    # F3: Lemma E  sup_{x>=z} Vhat <= 2(sqrt V(y) + 1/(z-y))^2 for z >= x_*, x_s < y < z
    worst = mpm.mpf(0)
    for l in (6, 12, 24):
        M = Mode(l)
        c = M.c
        for zr, yr in ((9.2, 6.5), (10, 9.5), (12, 9), (15, 12), (30, 20), (100, 60), (300, 250), (1000, 500)):
            z, y = mpm.mpf(zr) / c, mpm.mpf(yr) / c
            if l > 6 and zr < 9.2:
                continue
            supv, _ = sup_vhat(M, z, z * 3000, 500)
            dz = M.x_of_r(z) - M.x_of_r(y)
            rhs = 2 * (mpm.sqrt(M.V(y)) + 1 / dz) ** 2
            worst = max(worst, supv / rhs)
    check("F3 Lemma E: sup_(x>=z) Vhat <= 2(sqrt(V(y)) + 1/(z-y))^2 at 24 (l, y, z) triples; max LHS/RHS", worst <= 1, f"max ratio = {float(worst):.4f}")
    # F4: Proposition P
    rows = []
    okP = True
    scale = mpm.mpf(1) / 60 if MUT == "Pl" else mpm.mpf(1)
    for l in (8, 12, 16, 24, 32, 40, 100):
        M = Mode(l)
        c = M.c
        for x1 in (mpm.mpf("0.02"), mpm.mpf("0.1"), mpm.mpf(1), mpm.mpf(10)):
            s_ = mpm.sqrt(2 * x1)
            if c * s_ < 12:
                continue
            r1 = M.r_of_x(x1)
            supv, _ = sup_vhat(M, r1, r1 * 4000, 500)
            P = scale * (16 * (l * l + l) * (2 + s_) / s_ ** 3 + 16 / x1 ** 2)
            okP &= (P >= supv)
            rows.append((l, float(x1), float(P / supv)))
    print("  P(l)/sup Vhat:", "; ".join(f"l={l},x1={x}: {q:.1f}" for l, x, q in rows[:12]), "...")
    check(f"F4 Proposition P: P(l) >= sup_(x>=x1) Vhat at {len(rows)} (l, x1) pairs with c*sqrt(2 x1) >= 12 (min ratio {min(q for _,_,q in rows):.1f})", okP)


# ---------------------------------------------------------------- part G  (Theorem O against the true overlaps)
def lna_true(M, x1, x2):
    """ln int_{x1}^{x2} psi dx, own normalised mode"""
    om = M.om
    x2 = min(mpm.mpf(x2), mpm.mpf(x1) + 80 / om)
    ra, rb = M.r_of_x(x1), M.r_of_x(x2)
    lref = M.lnpsi_norm(ra)
    nodes = [ra]
    q = mpm.mpf(1) / 8
    while True:
        xx = mpm.mpf(x1) + q / om
        if xx >= x2:
            break
        nodes.append(M.r_of_x(xx))
        q *= 2
    nodes.append(rb)
    val = mpm.quad(lambda r_: mpm.exp(M.lnpsi_norm(r_) - lref) * r_ / (r_ + 2), nodes)
    return lref + mpm.log(val)


def partG():
    hdr("G. Theorem O / Corollary U against the true overlaps (h = indicator of [0.02, 0.05]), and where the slack sits")
    if RHO_E6 is None:
        partC()
    if "6@1.001" not in KRES:
        KRES["6@1.001"] = K_uniform(6, RHO_E6, ratio=F(1001, 1000), mut=MUT)
    kr = KRES["6@1.001"]
    K6 = kr["K"]
    rhos, Rh = kr["rhos"], kr["R"]
    x1, eta = mpm.mpf("0.02"), mpm.mpf("0.03")
    omscale = {"omega": mpm.mpf(99) / 100, "omegaup": mpm.mpf(101) / 100}.get(MUT, mpm.mpf(1))
    print("  l     omega   ln a_true   bound(K6)   gap  | slack: psi_max  Riccati(I_R-I)  tail-past-x1  uniform-K | 1% omega error shifts bound by")
    okB, minmut = True, None
    tab = []
    for l in (6, 8, 12, 16, 24, 32, 40):
        t0 = time.time()
        M = Mode(l).setup()
        c, om = M.c, M.om
        r1 = M.r_of_x(x1)
        if l >= 24:
            worst = 0
            for rr in (M.r_m * 0.5, M.r_m, M.r_m * 2, M.r_m * 5):
                dw = mpm.diff(lambda q: M.w(q), rr) * (1 + 2 / rr)
                lhs = M.w(rr) ** 2 - (M.Vhat(rr) + om ** 2)
                worst = max(worst, abs(dw - lhs) / (abs(lhs) + abs(dw) + 1))
            check(f"E1 l={l}: own Psi-hat satisfies w' = w^2 - (Vhat + omega^2)", worst < mpm.mpf(10) ** -15, f"rel.res={float(worst):.2e}")
        rho1 = c * r1
        k1 = max(k for k in range(len(rhos)) if float(rhos[k]) <= rho1)
        R1 = c ** 4 * Rh[k1]
        Q1 = mpm.sqrt(om ** 2 + R1)
        D = (1 - mpm.exp(-Q1 * eta)) / Q1
        lna = lna_true(M, x1, x1 + eta)
        bound = -omscale * om * x1 - mpm.log(om) / 2 - K6 + mpm.log(om * D)
        # decomposition
        rho_e_l = rho_neg_bracket(l, 40)[1]
        xe = M.x_of_r(mpm.mpf(rho_e_l.numerator) / rho_e_l.denominator / c)
        B1 = -mpm.log(xe + 1 / (2 * om))
        s1 = M.lnpsi_max - B1 / 2 * 0 - B1 / 2 * 0  # ln psi_max - (1/2)*(ln of bound on psi_max^2)
        s1 = M.lnpsi_max - B1 / 2
        # I_true = int_{x_m}^{x1} w = ln psi_max - ln psi(x1)
        I_true = M.lnpsi_max - M.lnpsi_norm(r1)
        # I_R = int_{x_m}^{x1} Q, Q^2 = omega^2 + c^4 R_k  (R_k0 on [x_m, y_k0 + 1 step])
        k0 = kr["kk0"]
        xm = M.x_of_r(M.r_m)
        def Qk(k):
            return mpm.sqrt(om ** 2 + c ** 4 * Rh[k])
        x_k0 = M.x_of_r(mpm.mpf(rhos[k0].numerator) / rhos[k0].denominator / c)
        I_R = Qk(k0) * (x_k0 - xm) if x_k0 > xm else mpm.mpf(0)
        for k in range(k0, k1):
            xa = M.x_of_r(mpm.mpf(rhos[k].numerator) / rhos[k].denominator / c)
            xb = M.x_of_r(mpm.mpf(rhos[k + 1].numerator) / rhos[k + 1].denominator / c)
            I_R += Qk(k) * (xb - xa)
        xa = M.x_of_r(mpm.mpf(rhos[k1].numerator) / rhos[k1].denominator / c)
        I_R += Qk(k1) * (x1 - xa)
        s2 = I_R - I_true
        # past x1: ln a_true - (ln psi(x1) + ln D)
        s4 = lna - (M.lnpsi_norm(r1) + mpm.log(D))
        # the uniform form versus the per-l pieces:  B2 = B1' - I_R + ln D, B_U = bound
        B2 = M.lnpsi_max * 0 + B1 / 2 - I_R + mpm.log(D)
        s5 = B2 - (-om * x1 - mpm.log(om) / 2 - K6 + mpm.log(om * D))
        gap = lna - bound
        shift = om * x1 * mpm.mpf(1) / 100
        tab.append((l, float(om), float(lna), float(bound), float(gap), float(s1), float(s2), float(s4), float(s5), float(shift)))
        print(f"  {l:<4} {float(om):>8.0f} {float(lna):>11.3f} {float(bound):>11.3f} {float(gap):>6.2f} | {float(s1):>10.3f} {float(s2):>14.3f} {float(s4):>12.3f} {float(s5):>10.3f} | {float(shift):>8.2f}  ({time.time()-t0:.0f}s)")
        okB &= bool(lna >= bound)
        # consistency of the decomposition: gap = s1 + s2 + s4 + s5 ?
        check(f"G1 l={l}: Corollary U with K(6) lies below the true ln a_l (gap {float(gap):.2f} nats)", lna >= bound, f"ln a = {float(lna):.3f}, bound = {float(bound):.3f}")
        # Theorem O's own chain, each step: psi(x1) >= psi_max exp(-I_R); psi_max^2 >= 1/(xe + 1/2w)
        check(f"G2 l={l}: Riccati step  ln psi(x1) >= ln psi_max - int Q  (I_R - I_true = {float(s2):.3f} >= 0)", s2 >= 0)
    # sensitivity table: what omega error does the bound-vs-truth check detect?
    print("  smallest relative omega error eps such that bound(omega(1-eps)) > ln a_true  (gap / (omega x1)):")
    print("   l:    " + "  ".join(f"{t[0]:>8}" for t in tab))
    print("   eps:  " + "  ".join(f"{t[4]/(t[1]*0.02):8.5f}" for t in tab))
    KRES["G"] = tab


def true_components(l, rho_e6):
    """numerical references (sampling) for the terms of K: with the true sup of Vhat^+ over [z, inf)
    hump_true = (Q(x_neg) - omega)(x_e - x_s),  steps_true = int_{x_neg}^inf (Q - omega) dz,
    xe_true = (1/2) ln(omega x_e + 1/2), xs_true = omega x_s, with x_e = x(rho_e(6)/c)."""
    M = Mode(l)
    c, om = M.c, M.om
    rn = rho_neg_bracket(l, 50)[1]
    r_neg = mpm.mpf(rn.numerator) / rn.denominator / c
    xs = M.x_of_r(mpm.mpf(6) / c)
    xe = M.x_of_r(mpm.mpf(rho_e6.numerator) / rho_e6.denominator / c)
    # grid in r: fine near the hump, coarser far out
    rs_ = []
    r_ = r_neg
    while r_ < mpm.mpf(60) / c:
        rs_.append(r_)
        r_ *= mpm.mpf("1.003")
    while r_ < mpm.mpf(4000):
        rs_.append(r_)
        r_ *= mpm.mpf("1.03")
    vals = [max(M.Vhat(q), 0) for q in rs_]
    suf = []
    m = mpm.mpf(0)
    for v in reversed(vals):
        m = max(m, v)
        suf.append(m)
    suf.reverse()
    Qm = [mpm.sqrt(om ** 2 + v) - om for v in suf]
    xs_grid = [M.x_of_r(q) for q in rs_]
    steps = mpm.mpf(0)
    for i in range(len(rs_) - 1):
        steps += Qm[i] * (xs_grid[i + 1] - xs_grid[i])        # R non-increasing: left value is an upper sum
    steps += (mpm.mpf(M.L) / (2 * om)) / xs_grid[-1]          # ~ int L/(2 om z^2), Vhat ~ L/r^2 beyond r = 4000
    hump = Qm[0] * (xe - xs)
    return dict(hump=float(hump), steps=float(steps), xe=float(mpm.log(om * xe + mpm.mpf(1) / 2) / 2), xs=float(om * xs), supV_over_om2=float(suf[0] / om ** 2))


def partG2():
    hdr("G3. component references: each term of K(6) against the same term computed from the true Vhat (sampled)")
    kr = KRES["6@1.001"]
    rows = []
    ok = True
    for l in (6, 8, 12, 24, 40):
        tcomp = true_components(l, RHO_E6)
        rows.append((l, tcomp))
        print(f"  l={l:<3} sup_(x>=x_neg)Vhat/w^2 = {tcomp['supV_over_om2']:.3f}  hump_true {tcomp['hump']:.3f}  steps_true {tcomp['steps']:.3f}  xe-term {tcomp['xe']:.3f}  w*x_s {tcomp['xs']:.4f}")
    hump_K, steps_K = kr["hump"], kr["steps"] + kr["T"]
    xe_K, xs_K = kr["xe_term"], kr["xs_term"]
    if MUT == "steps":
        steps_K *= 0.3
    if MUT == "xs":
        xs_K = xs_K * 1.1
    if MUT == "xeterm":
        xe_K = xe_K / 3
    print(f"  K(6) terms (1.001 grid): hump {hump_K:.3f}, steps+T {steps_K:.3f}, xe-term {xe_K:.3f}, -xs-term {-xs_K:.3f}")
    check("G3a hump term of K(6) >= (Q_true(x_neg) - omega)(x_e - x_s) at l = 6, 8, 12, 24, 40", all(hump_K >= t["hump"] for _, t in rows),
          "min hump_K - true = %.3f" % min(hump_K - t["hump"] for _, t in rows))
    check("G3b steps + tail terms of K(6) >= int_(x_neg)^inf (Q_true - omega) dz at the same l", all(steps_K >= t["steps"] for _, t in rows),
          "min steps_K - true = %.3f" % min(steps_K - t["steps"] for _, t in rows))
    check("G3c 1/2 ln(omega x_e + 1/2) term of K(6) >= true value at the same l", all(xe_K >= t["xe"] - 1e-9 for _, t in rows),
          "min diff = %.4f" % min(xe_K - t["xe"] for _, t in rows))
    check("G3d omega*x_s lower bound of K(6) <= true omega*x_s at the same l", all(xs_K <= t["xs"] + 1e-9 for _, t in rows),
          "min diff = %.4f" % min(t["xs"] - xs_K for _, t in rows))
    Ktrue = [(l, t["xe"] - t["xs"] + t["hump"] + t["steps"]) for l, t in rows]
    print("  K_true(l) = xe - xs + hump + steps from the true sup Vhat:", ", ".join(f"l={l}: {v:.3f}" for l, v in Ktrue), f"  (K(6) = {kr['K']:.3f})")
    check("G3e K(6) >= K_true(l) at the same l (assembly)", all(kr["K"] >= v for _, v in Ktrue))


def partG3():
    hdr("G5. re-derivation of L(delta) for the indicator [0.02, 0.05] from the reviewer's own K(L0)")
    Ktab = {6: KRES["6@1.001"]["K"]}
    for L0 in (8, 12, 24, 40, 100):
        Ktab[L0] = KRES[f"K{L0}"]["K"]
    note = {0.1: 15, 0.25: 12, 0.5: 10, 1: 9, 2: 8}
    x1 = mpm.mpf("0.02")
    res = {}
    for dr, nl in note.items():
        delta = dr * x1
        holds = {}
        for l in range(8, 400):
            c = (l + 2) * (l - 1)
            om = mpm.mpf(c * (c + 2)) / 12
            s_ = mpm.sqrt(2 * x1)
            P = 16 * (l * l + l) * (2 + s_) / s_ ** 3 + 16 / x1 ** 2
            Kl = min(v for L0, v in Ktab.items() if L0 <= l)
            Q1 = mpm.sqrt(om ** 2 + P)
            lhs = om * delta
            rhs = mpm.log(om) / 2 + Kl + mpm.log(1 + P / om ** 2) / 2 - mpm.log(1 - mpm.exp(-mpm.mpf("0.03") * om))
            holds[l] = lhs >= rhs
        # first l from which it holds for all l' >= l up to 399
        L = 400
        for l in range(399, 7, -1):
            if holds[l]:
                L = l
            else:
                break
        res[dr] = L
    print("  delta/x1:    ", "  ".join(f"{k:>5}" for k in note))
    print("  own L(delta):", "  ".join(f"{v:>5}" for v in res.values()))
    print("  note:        ", "  ".join(f"{v:>5}" for v in note.values()))
    check("G5 L(delta) from the reviewer's K(L0) is <= the note's L(delta) at all five delta/x1", all(res[k] <= note[k] for k in note))


MUTATIONS = {
    # name: (parts to run, what is broken, the check expected to fire)
    "Vcoef": ("A", "static Zerilli V scaled by 1.01", "A1/A2/A3"),
    "xe": ("C", "rho_e set to 9.0, below c r_neg(6)", "C1"),
    "phi": ("C,D,E", "Phi(a,d,G) with q inverted", "E6/E7 (staircase against the real g)"),
    "ahalf": ("C,D,E", "a_k = sqrt(V)/2 in the staircase", "E6/E7"),
    "eps0": ("C,D,E", "staircase built with eps0 = 0 instead of 1/c(L0)", "E6/E7"),
    "hump": ("C,D,G", "hump term from R_k0/100", "G3a"),
    "steps": ("C,D,G", "steps+tail term x 0.3", "G3b"),
    "xs": ("C,D,G", "omega x_s lower bound overstated x 1.1", "G3d"),
    "xeterm": ("C,D,G", "1/2 ln(omega x_e + 1/2) term / 3", "G3c"),
    "tail": ("C,D,E", "tail term T / 6000", "E8"),
    "omega": ("C,D,G", "bound uses 0.99 omega in the exponent", "G1 at l >= 24"),
    "psimax": ("C,E", "x_e / 10 in psi_max^2 >= 1/(x_e + 1/2w)", "E3"),
    "decay": ("C,E", "omega x 1.05 in w >= omega beyond x_neg", "E4"),
    "Pl": ("F", "P(l) / 60", "F4"),
}


SILENT_OK = {"omegaup": ("C,D,G", "bound uses 1.01 omega in the exponent (bound gets weaker)", "none: the check is one-sided")}


def run_mutations():
    me = sys.argv[0]
    rc0 = subprocess.run([sys.executable, "-I", me], capture_output=True, text=True).returncode
    print(f"unmutated run: exit {rc0}", flush=True)
    bad = [] if rc0 == 0 else ["unmutated"]
    print(f"{'mutation':<8} {'exit':>4} {'#FAIL':>5}  {'expected':<34} what is broken  ->  first check that fired")
    for name, (parts, what, expect) in MUTATIONS.items():
        r = subprocess.run([sys.executable, "-I", me, f"--mutate={name}", f"--part={parts}"], capture_output=True, text=True)
        fired = [ln.split("  ")[0][5:] for ln in r.stdout.splitlines() if ln.startswith("FAIL")]
        print(f"{name:<8} {r.returncode:>4} {len(fired):>5}  {expect:<34} {what}  ->  {fired[0][:70] if fired else '(none)'}", flush=True)
        if r.returncode == 0 or not fired:
            bad.append(name)       # a crash without a FAIL line does not count as firing
    for name, (parts, what, expect) in SILENT_OK.items():
        r = subprocess.run([sys.executable, "-I", me, f"--mutate={name}", f"--part={parts}"], capture_output=True, text=True)
        fired = [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL")]
        print(f"{name:<8} {r.returncode:>4} {len(fired):>5}  {expect:<34} {what}  (expected to stay silent)", flush=True)
    print("mutations that did NOT fire:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    if "--run-mutations" in ARGS:
        sys.exit(run_mutations())
    t0 = time.time()
    if "A" in PARTS:
        partA()
    if "B" in PARTS:
        partB()
    if "B" in PARTS:
        partB5()
    if "C" in PARTS:
        partC()
    if "D" in PARTS:
        partD()
    if "E" in PARTS:
        partE()
    if "F" in PARTS:
        partF()
    if "G" in PARTS:
        partG()
        partG2()
        partG3()
    print(f"\nelapsed {time.time()-t0:.1f}s; failures: {FAILS}")
    sys.exit(1 if FAILS else 0)
