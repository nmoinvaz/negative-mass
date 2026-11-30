#!/usr/bin/env python3
"""K3: the divergence form of the psi equation equals the covariant wave equation (sympy).

Covariant: (1/sqrt(-g)) d_mu (sqrt(-g) g^{mu nu} d_nu psi) - L psi / r^2 = 0 on
ds^2 = -(a c)^2 dt^2 + a^2 dr^2 + r^2 dOmega_n, with t = -exp(-tau), r = x exp(-tau).
Divergence form (ghost_indep.md section 2), after dividing by x^n exp((2-n) tau):
  -(D+1)[(D psi)/c] + x^{-n} d_x (c x^n psi_x) - L a^2 c psi / x^2,   D = d_tau + x d_x.
Prints the difference; exits 1 unless it is 0.  --mutate=L2 scales L by 2 in the divergence form
(the difference must then not vanish, exit 0 when it fires).
"""
import sys
import sympy as sp

mutate = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")]
mutate = mutate[0] if mutate else ""

tau, x, n, L = sp.symbols("tau x n L", positive=True)
a = sp.Function("a")(tau, x)
c = sp.Function("c")(tau, x)
psi = sp.Function("psi")(tau, x)

s = sp.exp(-tau)  # -t


def dt(f):
    return (sp.diff(f, tau) + x * sp.diff(f, x)) / s


def dr(f):
    return sp.diff(f, x) / s


r = x * s
# sqrt(-g) = a^2 c r^n; sqrt(-g) g^tt = -r^n / c; sqrt(-g) g^rr = c r^n; sqrt(-g) (-L / r^2) = -L a^2 c r^(n-2)
cov = -dt(r**n * dt(psi) / c) + dr(c * r**n * dr(psi)) - L * a**2 * c * r ** (n - 2) * psi
cov = cov / (s ** (n - 2) * x**n)


def Dop(f):
    return sp.diff(f, tau) + x * sp.diff(f, x)


Lm = 2 * L if mutate == "L2" else L
F = Dop(psi) / c
div = -(Dop(F) + F) + sp.diff(c * x**n * sp.diff(psi, x), x) / x**n - Lm * a**2 * c * psi / x**2

diff = sp.simplify(sp.expand(cov - div))
print("difference:", diff)
if mutate:
    print("mutation", mutate, "fires" if diff != 0 else "DOES NOT FIRE")
    sys.exit(0 if diff != 0 else 1)
sys.exit(0 if diff == 0 else 1)
