#!/usr/bin/env python3
"""Symbolic checks for the static Einstein-scalar equations used in #18 (status: checked symbolically).

ds^2 = -A dt^2 + dx^2/A + r(x)^2 dOmega^2 (quasi-global gauge) and the areal gauge
ds^2 = -N^2 dt^2 + dr^2/(1-2m/r) + r^2 dOmega^2.  kappa = 8 pi.
T_mn = eps [d_m phi d_n phi - g_mn (dphi)^2 / 2] - g_mn V,  eps = +1 canonical, -1 phantom.

Run: python3 scalar_shell18_sym.py [--mutate=eps|factor|pt|weight]
Exit 0 when every residual is exactly 0; exit 1 otherwise.  A mutation must exit 1.
"""
import sys
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
kap = 8 * sp.pi


def einstein_mixed(g, coords):
    n = len(coords)
    gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b])
                             - sp.diff(g[b, c], coords[d])) for d in range(n)) / 2
             for c in range(n)] for b in range(n)] for a in range(n)]

    def ric(b, c):
        e = 0
        for a in range(n):
            e += sp.diff(Gam[a][b][c], coords[a]) - sp.diff(Gam[a][b][a], coords[c])
            for d in range(n):
                e += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
        return e
    Ric = sp.Matrix(n, n, lambda b, c: ric(b, c))
    Rmix = gi * Ric
    R = sp.simplify(Rmix.trace())
    Gmix = Rmix - R * sp.eye(n) / 2
    return sp.simplify(Gmix), sp.simplify(Rmix)


fails = []


def check(name, expr):
    v = sp.simplify(expr)
    ok = v == 0
    print(f"{'ok  ' if ok else 'FAIL'} {name}" + ("" if ok else f"   residual = {v}"))
    if not ok:
        fails.append(name)


t, x, th, ph = sp.symbols("t x theta phi_ang", positive=True)
A = sp.Function("A")(x)
r = sp.Function("r")(x)
V = sp.Function("V")(x)
P = sp.Function("P")(x)          # P = phi'^2 >= 0
coords = [t, x, th, ph]
g = sp.diag(-A, 1 / A, r**2, r**2 * sp.sin(th)**2)
G, Rm = einstein_mixed(g, coords)

# T^t_t = -eps K0 - V, T^x_x = eps K0 - V, T^th_th = -eps K0 - V with K0 = A P / 2; phantom eps = -1
eps_T = -1 if mut != "eps" else +1
eK = eps_T * A * P / 2
Ttrue = sp.diag(-eK - V, eK - V, -eK - V, -eK - V)
if mut == "pt":
    Ttrue = sp.diag(-eK - V, eK - V, eK + V, eK + V)
E = sp.simplify(G - kap * Ttrue)

# solve tt and xx for V and P = phi'^2
sol = sp.solve([E[0, 0], E[1, 1]], [V, P], dict=True)[0]
Vs, Ps = sol[V], sol[P]
print("V  =", sp.simplify(Vs))
print("P  =", sp.simplify(Ps))

# (i) phantom: r''/r = +(kappa/2) phi'^2 >= 0
check("(i) r''/r - (kappa/2) phi'^2 = 0", sp.diff(r, x, 2) / r - kap / 2 * Ps)

# theta-theta equation = the remaining field equation C(A, r) = 0; use it to eliminate A''
Eth = sp.simplify(E[2, 2].subs({V: Vs, P: Ps}).doit())
App = sp.solve(Eth, sp.diff(A, x, 2))
if not App:
    check("theta-theta equation solvable for A''", 1)
else:
    App = App[0]
    # (ii) (r^2 A')' = -2 kappa r^2 V on-shell
    fac = 2 if mut != "factor" else 1
    lhs = sp.diff(r**2 * sp.diff(A, x), x)
    res = (lhs + fac * kap * r**2 * Vs).subs(sp.diff(A, x, 2), App)
    check("(ii) (r^2 A')' + 2 kappa r^2 V = 0 on shell", res)
    # (iii) p_t = -mu : T^th_th = T^t_t
    mu = -Ttrue[0, 0]
    check("(iii) p_t + mu = 0 (stress)", Ttrue[2, 2] + mu)
    # R^t_t = kappa V on shell and R^t_t = -(r^2 A')'/(2 r^2)
    check("(ii') R^t_t = -(r^2 A')'/(2r^2) (geometry)", Rm[0, 0] + lhs / (2 * r**2))

# ---------------- areal gauge ----------------
rr = sp.symbols("r", positive=True)
m = sp.Function("m")(rr)
N = sp.Function("N")(rr)
f = 1 - 2 * m / rr
ga = sp.diag(-N**2, 1 / f, rr**2, rr**2 * sp.sin(th)**2)
Ga, Rma = einstein_mixed(ga, [t, rr, th, ph])
mu_a = -Ga[0, 0] / kap
pr_a = Ga[1, 1] / kap
pt_a = Ga[2, 2] / kap
# Bianchi identity: p_r' + (mu + p_r) N'/N + 2 (p_r - p_t)/r = 0 for arbitrary m, N
bian = sp.diff(pr_a, rr) + (mu_a + pr_a) * sp.diff(N, rr) / N + 2 * (pr_a - pt_a) / rr
check("(iv-a) Bianchi: p_r' + (mu+p_r)N'/N + 2(p_r-p_t)/r = 0", bian)
# with p_t = -mu: (r^2 N p_r)' = -mu (r^2 N)'
mu_f, pr_f = sp.symbols("mu_f p_r_f")
Nf = sp.Function("Nf")(rr)
prf = sp.Function("prf")(rr)
muf = sp.Function("muf")(rr)
cons = sp.diff(prf, rr) + (muf + prf) * sp.diff(Nf, rr) / Nf + 2 * (prf + muf) / rr   # p_t = -mu
w = rr**2 * Nf if mut != "weight" else rr * Nf
lhs2 = sp.diff(rr**2 * Nf * prf, rr)
rhs2 = -muf * sp.diff(w, rr)
# (r^2 N p_r)' + mu (r^2 N)' = r^2 N * cons
check("(iv-b) (r^2 N p_r)' + mu (r^2 N)' = r^2 N * [conservation with p_t=-mu]",
      lhs2 - rhs2 - rr**2 * Nf * cons)
# (v) D^2 N / N = -R^t_t; and kappa (T^t_t - T/2) = kappa V for the scalar stress
sqrtg = rr**2 / sp.sqrt(f)
D2N = sp.diff(sqrtg * f * sp.diff(N, rr), rr) / sqrtg
check("(v-a) R^t_t = -D^2N / N (areal gauge geometry)", Rma[0, 0] + D2N / N)
mu_s, pr_s, pt_s, Vv, eKv = sp.symbols("mu_s pr_s pt_s Vv eKv")
Ts = sp.diag(-eKv - Vv, eKv - Vv, -eKv - Vv, -eKv - Vv)
Ttr = Ts.trace()
Rtt = kap * (Ts[0, 0] - Ttr / 2)
check("(v-b) kappa (T^t_t - T/2) = kappa V for the scalar stress", Rtt - kap * Vv)

print()
if fails:
    print("FAILED:", "; ".join(fails))
    sys.exit(1)
print("all symbolic checks passed")
sys.exit(0)
