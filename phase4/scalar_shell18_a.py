#!/usr/bin/env python3
"""Stage A of #18: a phantom scalar with phi_dot = 0 and V = 0 realises the §3(b) shells on one slice.

For g = psi^4 delta, K_ij = 0, phi = phi(rho): mu = -(1/2) psi^-4 phi_rho^2 (phantom), J = 0.
Given the shell mu_tilde = mu psi^5 of witten_bound.py, phi_rho = psi^2 sqrt(2 mu_minus) reproduces it.

The shell, solve and trap code is read from witten_bound.py by AST (that file runs boson stars at import).
Run: python3 scalar_shell18_a.py [--mutate=sign|psi5|scale]      exit 0 only when every check passes.
"""
import ast
import os
import sys
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid as ctz

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "witten_bound.py")).read()
tree = ast.parse(src)
keep = []
for node in tree.body:
    if isinstance(node, ast.FunctionDef) and node.name in ("trap", "shell", "solve"):
        keep.append(node)
    elif isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == "r":
        keep.append(node)
ns = {"np": np, "ctz": ctz, "quad": quad}
exec(compile(ast.Module(body=keep, type_ignores=[]), "witten_bound(extract)", "exec"), ns)
r, shell, solve, trap = ns["r"], ns["shell"], ns["solve"], ns["trap"]

# rows quoted in RESULTS.md §3(b): |M|, psi_min, E-, |M|/E-, W-, printed identity residual
rows = [(0.1, "0.950", "0.0952", "1.05", "0.116", 1e-12),
        (1.0, "0.501", "0.515", "1.94", "7.33", 1e-8),
        (1.8, "0.102", "0.229", "7.85", "1006", 2e-5),
        (1.95, "0.027", "0.107", "18.3", "27582", 1e-3)]


def half_ulp(txt):
    """half a unit of the last printed digit"""
    return 0.5 * 10.0 ** (-len(txt.split(".")[1])) if "." in txt else 0.5


def matches(val, txt, ulps=0.5):
    return abs(val - float(txt)) <= ulps * 2 * half_ulp(txt) * 1.0001
fails = []


def check(name, ok, detail="", as_written=False):
    """as_written: a criterion that was amended after the first run; reported, not counted"""
    if as_written:
        print(f"{'ok  ' if ok else 'NOT MET'} {name} {detail}   [as written in Part 1; amended, see md]")
        return
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        fails.append(name)


def identity(mt, psi, dpsi, Mt, sgn_weight=-1):
    """returns E, W, G, residual for mu_tilde = mt (signed)."""
    mu = mt * psi**-5
    if mut == "psi5":
        mu = mt                                  # mutation: drop the psi^-5
    mua = np.abs(mu)
    E = trap(4 * np.pi * r**2 * mua * psi**6, r)
    W = trap(4 * np.pi * r**2 * mua * psi**2, r)
    tail = 6 * (Mt**2 / 4) * quad(lambda s: s**-2 * (1 + Mt / (2 * s)) ** -4, r[-1], np.inf)[0]
    G = 6 * trap(dpsi**2 * psi**-4 * r**2, r) + tail
    Mid = Mt * (1.01 if mut == "scale" else 1.0)
    res = Mid - (G + sgn_weight * W) if mt.max() <= 0 else Mid - (G + W)
    return E, W, G, res, mu


print("Phantom (eps = -1), V = 0, phi_dot = 0.  g = psi^4 delta, K_ij = 0, J = 0.")
print(f"{'|M|':>5} {'psi_min':>8} {'E-':>9} {'|M|/E-':>8} {'W-':>11} {'residual':>10}   {'mu rebuild':>10} {'Poisson':>9}")
for Mabs, psim, Em, Jr, Wm, resp in rows:
    mt = shell(Mabs)
    psi, dpsi, Mt = solve(mt)
    E, W, G, res, mu = identity(mt, psi, dpsi, Mt)
    mum = -mu                                   # mu_minus >= 0
    # A1: phi_rho from mu_minus and psi, rebuild mu
    phi_rho = psi**2 * np.sqrt(2 * np.abs(mum))
    sgn = -1.0 if mut != "sign" else +1.0       # mutation: treat the shell as canonical in the rebuild
    mu_re = sgn * 0.5 * psi**-4 * phi_rho**2
    mu_true = mt * psi**-5
    e_re = np.max(np.abs(mu_re - mu_true)) / np.max(np.abs(mu_true))
    # independent Hamiltonian-constraint check: second differences of psi, not the solver's dpsi
    h = r[1] - r[0]
    lap = (psi[2:] - 2 * psi[1:-1] + psi[:-2]) / h**2 + 2 * (psi[2:] - psi[:-2]) / (2 * h * r[1:-1])
    rhs = -2 * np.pi * mt[1:-1]                      # mu psi^5 = mu_tilde
    i0, i1 = 2000, 300000
    e_p = np.max(np.abs(lap[i0:i1] - rhs[i0:i1])) / np.max(np.abs(rhs[i0:i1]))
    floor = (h / 0.05) ** 2 / 4                      # trapezoid error of Q' at the Gaussian peak: h^2 f''/4 / f
    print(f"{Mabs:5} {psi.min():8.4f} {E:9.4f} {abs(Mt)/E:8.2f} {W:11.2f} {res:+10.1e}   {e_re:10.1e} {e_p:9.1e}")
    check(f"A1 mu rebuild |M|={Mabs}", e_re <= 1e-12, f"(rel err {e_re:.1e})")
    check(f"A1 Poisson, criterion as written (<= 1e-6) |M|={Mabs}", e_p <= 1e-6, f"(rel err {e_p:.4e})", as_written=True)
    check(f"A1 Poisson at the predicted floor |M|={Mabs}", 0.5 * floor <= e_p <= 1.1 * floor,
          f"(err {e_p:.4e}, predicted trapezoid floor h^2/(4 w^2) = {floor:.4e})")
    check(f"A2 psi_min |M|={Mabs}", matches(psi.min(), psim), f"({psi.min():.4f} vs {psim})")
    check(f"A2 E- |M|={Mabs}", matches(E, Em), f"({E:.4f} vs {Em})")
    check(f"A2 |M|/E- |M|={Mabs}", matches(abs(Mt) / E, Jr, 1.0), f"({abs(Mt)/E:.4f} vs printed {Jr}; one unit allowed for double rounding)")
    check(f"A2 W- |M|={Mabs}", matches(W, Wm), f"({W:.2f} vs {Wm})")
    check(f"A2 residual |M|={Mabs}", abs(res) <= 10 * resp, f"({abs(res):.1e} vs printed {resp:.0e}, limit x10)")

print("\nControl: canonical sign (eps = +1), same |phi_rho|, V = 0.  mu = +mu_minus >= 0.")
print(f"{'M':>5} {'psi_min':>8} {'E+':>9} {'M/E+':>8} {'W+':>9} {'residual M-(G+W+)':>18}")
for Mabs, *_ in rows:
    mt = shell(Mabs, sign=+1)
    psi, dpsi, Mt = solve(mt)
    mu = mt * psi**-5
    Ep = trap(4 * np.pi * r**2 * mu * psi**6, r)
    Wp = trap(4 * np.pi * r**2 * mu * psi**2, r)
    tail = 6 * (Mt**2 / 4) * quad(lambda s: s**-2 * (1 + Mt / (2 * s)) ** -4, r[-1], np.inf)[0]
    G = 6 * trap(dpsi**2 * psi**-4 * r**2, r) + tail
    res = Mt - (G + Wp)
    print(f"{Mt:5.3f} {psi.min():8.4f} {Ep:9.4f} {Mt/Ep:8.3f} {Wp:9.4f} {res:+18.1e}")
    check(f"A3 canonical mu >= 0 |M|={Mabs}", bool(np.all(mu >= 0)))
    check(f"A3 canonical M > 0 |M|={Mabs}", Mt > 0, f"(M = {Mt:.4f})")
    check(f"A3 canonical identity |M|={Mabs}", abs(res) <= 1e-7, f"({res:.1e})")

print()
if fails:
    print(f"FAILED {len(fails)}: " + "; ".join(fails[:6]) + (" ..." if len(fails) > 6 else ""))
    sys.exit(1)
print("all Stage A checks passed")
