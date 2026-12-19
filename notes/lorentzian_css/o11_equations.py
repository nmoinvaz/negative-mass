#!/usr/bin/env python3
"""Sympy derivation of the O(1,1) CSS equations (issue #47) from the covariant equations.

    python3 o11_equations.py                    all checks, exit 0 only if every one passes
    python3 o11_equations.py --dump=FILE        also write a' from the two constraints (read by o11_lateral.py)
    python3 o11_equations.py --mutate=NAME      break one input on purpose; the run must exit non-zero
        NAME in: nu_ghost (phi_- taken as (-t)^(+nu)), u_sign (sign of the algebraic u), stress_sign (ghost
        stress taken with the normal sign), rhs_minus (sign of the 2 nu x term in the phi_- equation)

The action is S = int sqrt(-g) [R - 2 (grad phi_+ . grad phi_-)] with phi_+- real and independent, kappa = 0.  With
phi_+- = phi_1 +- phi_2 this is a normal scalar phi_1 plus a ghost phi_2 (A0).  It is the complexified HE action with
F -> phi_+, Fbar -> phi_-, so the covariant equations are choptuik-large-d's (CSS.md section 1, checked there in
css_equations.py parts A and B) with kappa = 0.  Here they are reduced from the PDEs with the ansatz
    phi_+ = s^nu f_+(x),  phi_- = s^(-nu) f_-(x),  s = -t,  x = r/s,  alpha = alpha(x),  a = a(x),  b = alpha/a,
(a real nu: the real form of iomega -> nu) and compared with the ODEs used in o11_lateral.py:
    p_+ = (nu f_+ - x q_+)/b,  p_- = (-nu f_- - x q_-)/b,  q_+- = f_+-',
    u = 2x/(n(n-1)) [x (p_+ p_- + q_+ q_-) + b (p_+ q_- + p_- q_+)],       x b'/b = (n-1) u,   Delta = b^2 - x^2,
    Delta f_+'' = q_+ [A - 2 nu x] - f_+ [-nu^2 + nu (1 - (n-1) u)],
    Delta f_-'' = q_- [A + 2 nu x] - f_- [-nu^2 - nu (1 - (n-1) u)],   A = 2x - (n-1) u x - (b^2/x)(n + (n-1) u).
"""
import sys
import sympy as sp

MUT = None
for arg in sys.argv[1:]:
    if arg.startswith("--mutate="):
        MUT = arg.split("=", 1)[1]
        if MUT not in ("nu_ghost", "u_sign", "stress_sign", "rhs_minus"):
            raise SystemExit("unknown mutation %s" % MUT)

ok_all = True


def report(name, expr):
    global ok_all
    z = sp.simplify(expr) == 0
    ok_all &= z
    print("  %-78s %s" % (name, "0" if z else "NONZERO"))
    return z


# ---------------------------------------------------------------------------------------------------------------
print("A0. phi_+- = phi_1 +- phi_2: the phi_+ phi_- form is a normal scalar plus a ghost")
d1a, d1b, d2a, d2b = sp.symbols("d1a d1b d2a d2b")           # d_a phi_1, d_b phi_1, d_a phi_2, d_b phi_2
dpa, dpb, dma, dmb = d1a + d2a, d1b + d2b, d1a - d2a, d1b - d2b
report("d_a phi_+ d_b phi_- + d_b phi_+ d_a phi_-  =  2 (d_a phi_1 d_b phi_1 - d_a phi_2 d_b phi_2)",
       dpa * dmb + dpb * dma - 2 * (d1a * d1b - d2a * d2b))
report("d phi_+ . d phi_-  =  (d phi_1)^2 - (d phi_2)^2   (one index pair, ghost has the minus sign)",
       dpa * dma - (d1a ** 2 - d2a ** 2))
report("phi_+ phi_-  =  phi_1^2 - phi_2^2", (d1a + d2a) * (d1a - d2a) - (d1a ** 2 - d2a ** 2))

# ---------------------------------------------------------------------------------------------------------------
print("A. PDE reduction with the ansatz (n general; the curvature formulas are CSS.md / css_equations.py A)")
s, x = sp.symbols("s x", positive=True)
n, nu = sp.symbols("n nu", positive=True)
fp, fm, bF, aF = [sp.Function(nm)(x) for nm in ("fp", "fm", "b", "a")]
r = x * s
Dr = lambda E: sp.diff(E, x) / s                                 # d/dr at fixed t
Ds = lambda E: sp.diff(E, s) - x / s * sp.diff(E, x)             # d/ds at fixed r;  d/dt = -d/ds
Dt = lambda E: -Ds(E)
nuM = nu if MUT == "nu_ghost" else -nu
Fp = s ** nu * fp
Fm = s ** nuM * fm
al = bF * aF
Ft, Fr, Gt, Gr = Dt(Fp), Dr(Fp), Dt(Fm), Dr(Fm)
box_p = -Dt(aF * r ** n * Ft / al) + Dr(al * r ** n * Fr / aF)         # alpha a r^n box phi_+
box_m = -Dt(aF * r ** n * Gt / al) + Dr(al * r ** n * Gr / aF)
sgn = -1 if MUT == "stress_sign" else 1
PiPi = (aF / al) ** 2 * Ft * Gt
PhiPhi = Fr * Gr
ham = Dr(aF) / aF - (r / n * sgn * (PiPi + PhiPhi) - (n - 1) * (aF ** 2 - 1) / (2 * r))
sli = Dr(al) / al - Dr(aF) / aF - (n - 1) * (aF ** 2 - 1) / r
mom = n * Dt(aF) / (r * aF) - sgn * (Ft * Gr + Gt * Fr)

f, fmv, q, qm, fpp, fmpp, b, A_, ap, bp = sp.symbols("f fm q qm fpp fmpp b A ap bp")
B2 = sp.symbols("B2", positive=True)


def to_symbols(E):
    E = E.doit()
    rep = [(sp.Derivative(fp, (x, 2)), fpp), (sp.Derivative(fm, (x, 2)), fmpp),
           (sp.Derivative(fp, x), q), (sp.Derivative(fm, x), qm),
           (sp.Derivative(bF, x), bp), (sp.Derivative(aF, x), ap)]
    for old, new in rep:
        E = E.subs(old, new)
    return E.subs({fp: f, fm: fmv, bF: b, aF: A_})


box_p, box_m, ham, sli, mom = [to_symbols(E) for E in (box_p, box_m, ham, sli, mom)]
# the constraints carry a known power of s (1/s, 1/s, 1/s^2): strip it
strip = lambda E: sp.simplify(sp.powsimp(sp.expand(E), force=True))
ham_x = strip(ham * s)
sli_x = strip(sli * s)
mom_x = strip(mom * s ** 2)
for name, E in (("Hamiltonian", ham_x), ("slicing", sli_x), ("momentum", mom_x)):
    ok = E.has(s) is False
    report("%s residual is a function of x only (self-similar)" % name, 0 if ok else 1)

u = A_ ** 2 - 1
bp_s = sp.solve(sli_x, bp)[0]
report("slicing:  b'/b = (n-1) u / x", bp_s / b - (n - 1) * u / x)
# the slicing equation was written with alpha = b a: it contains d alpha, so ap cancels; check
report("slicing contains no a'", sp.diff(sli_x, ap))
ap_h = sp.solve(ham_x.subs(bp, bp_s), ap)[0]
ap_m = sp.solve(mom_x.subs(bp, bp_s), ap)[0]
for arg in sys.argv[1:]:
    if arg.startswith("--dump="):          # a' from the Hamiltonian and from the momentum constraint, for the numeric check
        import json
        json.dump({"ap_h": str(ap_h), "ap_m": str(ap_m)}, open(arg.split("=", 1)[1], "w"))
p_ = (nu * f - x * q) / b
pm_ = (-nu * fmv - x * qm) / b
u_alg = 2 * x / (n * (n - 1)) * (x * (p_ * pm_ + q * qm) + b * (p_ * qm + pm_ * q))
if MUT == "u_sign":
    u_alg = -u_alg
Cn = sp.simplify(u - u_alg)
K = sp.simplify(ap_h - ap_m)
coef = -(n - 1) * A_ / (2 * x)                  # expected, written down before the check
print("  Hamiltonian-minus-momentum a' = K;  expected K = -(n-1) a/(2x) (u - u_alg)")
report("K - expected = 0: the two constraints combine to the algebraic u", K - coef * Cn)

# wave equations: write as  Delta f'' - rhs  and compare, modulo the algebraic constraint C = 0
Dl = b ** 2 - x ** 2
Aq = 2 * x - (n - 1) * u * x - b ** 2 / x * (n + (n - 1) * u)
sg_m = -1 if MUT == "rhs_minus" else 1
rhs_p = q * (Aq - 2 * nu * x) - f * (-nu ** 2 + nu * (1 - (n - 1) * u))
rhs_m = qm * (Aq + 2 * sg_m * nu * x) - fmv * (-nu ** 2 - nu * (1 - (n - 1) * u))
# the wave equation involves only b (through Pi = phi_t/b and b' = (n-1) b u/x), not a', so the check needs no
# constraint beyond the slicing equation; u enters as the symbol u = A^2 - 1
for name, box, fpp_, rhs_ in (("phi_+", box_p, fpp, rhs_p), ("phi_-", box_m, fmpp, rhs_m)):
    E = sp.powsimp(sp.expand(box.subs(bp, bp_s)), force=True)
    report("%s: box phi has no a'" % name, sp.diff(E, ap))
    cf = sp.simplify(sp.diff(E, fpp_))                      # coefficient of f'' (carries the overall factor)
    E_monic = sp.simplify(E / cf)                           # = f'' - (stuff)
    report("%s: alpha a r^n box phi  =  (factor) (Delta f'' - rhs)/Delta,  rhs as in the module doc" % name,
           E_monic - (Dl * fpp_ - rhs_) / Dl)

# centre series coefficients
print("B. centre series (hand result checked symbolically)")
f0, g0 = sp.symbols("f0 g0")                   # f_+(0), f_-(0)
f2p = -f0 * nu * (1 - nu) / (2 * (n + 1))
f2m = g0 * nu * (1 + nu) / (2 * (n + 1))
# f'' equation at x -> 0 with b = 1, u = O(x^2), q = 2 f2 x:  2 f2 = -2 n f2 - f0 (-nu^2 + nu)   (phi_+)
report("f_+ series: 2 f2 (n+1) + f0 nu (1 - nu) = 0", 2 * f2p * (n + 1) + f0 * nu * (1 - nu))
report("f_- series: 2 f2 (n+1) - g0 nu (1 + nu) = 0", 2 * f2m * (n + 1) - g0 * nu * (1 + nu))
u2 = 2 / (n * (n - 1)) * (-nu ** 2 * f0 * g0 + 2 * nu * (f0 * f2m - g0 * f2p))
report("u2 = -2 nu^2 f_+(0) f_-(0) / (n (n+1))", u2 + 2 * nu ** 2 * f0 * g0 / (n * (n + 1)))
# u_alg expanded in x agrees with u2 x^2
xs = sp.symbols("xs", positive=True)
ser = u_alg.subs({f: f0 + f2p * x ** 2, fmv: g0 + f2m * x ** 2, q: 2 * f2p * x, qm: 2 * f2m * x, b: 1})
report("u_alg(series) / x^2 -> u2 at x -> 0", sp.limit(sp.simplify(ser / x ** 2), x, 0) - u2)

# flat space: f_- = 0, u = 0, b = 1
print("C. flat space (f_- = 0): exact polynomial and hypergeometric solutions")
flat_rhs = lambda ff, qq: qq * (2 * x - n / x - 2 * nu * x) - ff * (-nu ** 2 + nu)
for nuv, fx in ((1, sp.Integer(1)), (2, 1 + x ** 2 / (n + 1))):
    lhs = (1 - x ** 2) * sp.diff(fx, x, 2)
    report("nu = %d: f_+ = %s solves the flat equation" % (nuv, fx), (lhs - flat_rhs(fx, sp.diff(fx, x)).subs(nu, nuv)))
w = sp.symbols("w")
for nm, sg in (("f_+ = 2F1(-nu/2, (1-nu)/2; (n+1)/2; x^2)", 1), ("f_- = 2F1(nu/2, (1+nu)/2; (n+1)/2; x^2)", -1)):
    nn = sg * nu
    # F(w) = 2F1(-nn/2, (1-nn)/2; (n+1)/2; w) as a series to order 6, substituted in w = x^2
    terms = 7
    fs = sum(sp.rf(-nn / 2, k) * sp.rf((1 - nn) / 2, k) / (sp.rf((n + 1) / 2, k) * sp.factorial(k)) * x ** (2 * k)
             for k in range(terms))
    resid = (1 - x ** 2) * sp.diff(fs, x, 2) - (sp.diff(fs, x) * (2 * x - n / x - 2 * nn * x) - fs * (-nn ** 2 + nn))
    # series residual must vanish through order x^(2 terms - 2)
    ex = sp.expand(sp.simplify(resid))
    low = sum(ex.coeff(x, k) * x ** k for k in range(0, 2 * terms - 3))
    report("%s solves the flat equation (series to x^%d)" % (nm, 2 * terms - 4), sp.simplify(low))

print("\nALL CHECKS PASSED" if ok_all else "\nSOME CHECKS FAILED")
sys.exit(0 if ok_all else 1)
