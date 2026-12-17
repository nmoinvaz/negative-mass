#!/usr/bin/env python3
"""Issue #14, planted check of the conformal weight bound on conformally flat (spherical) data (criteria: weight14.md section 6).

    python phase4/weight14_sph.py [--part=all|shell|star] [--mutate=NAME] [--selftest]

Data: Gaussian shells in isotropic r with prescribed mu_tilde = mu psi^5 (phantom, canonical, mixed; psi from Lap psi = -2 pi mu_tilde,
psi -> 1), and the Shirokov canonical and phantom boson stars of witten_bound.py (areal gauge, mu = eps * rho).
Solver: (-8 Lap_g + 16 pi mu) u = 0, regular at the origin, normalized to u -> 1, by shooting with DOP853 (shells: (psi^2 r^2 u')' =
2 pi mu_tilde psi r^2 u; stars: (r^2 u'/a)' = 2 pi mu a r^2 u).  The solver never uses u = 1/psi; that is what is tested.
Checks (tolerances fixed in weight14.md before the first run; shells / stars):
  S1  max |u psi - 1| <= 1e-8 / 1e-6              (u = 1/psi recovered)
  S2  |int mu u dV_g - M| / scale <= 1e-8 / 1e-6  and  |M + 2A| / scale <= 1e-8 / 1e-6   (A from the exterior of u: m(u^4 g) = 0),
      scale = int |mu| dV-flat = |M| for one-sign data (the criteria first said |M|; the mixed row M = 0 made that undefined)
  S3  phantom data: -int mu_- u dV_g = M to the S2 tolerance, and  -W_- < M  (Witten weight is weaker)
  S4  u > 0 and psi > 0 everywhere
  D0  stars: M = int 4 pi r^2 mu dr to 1e-6 (the data satisfy their own Hamiltonian constraint)
Mutations: coef sign shift u4 psi5 (each must exit 1).  Exit 1 if any check fails.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp, cumulative_trapezoid as ctz
from scipy.interpolate import CubicSpline

MUTATIONS = ["coef", "sign", "shift", "u4", "psi5"]
ap = argparse.ArgumentParser()
ap.add_argument("--part", default="all")
ap.add_argument("--mutate", default="")
ap.add_argument("--selftest", action="store_true")
ap.add_argument("--cache", default="", help="directory for the star profiles (computed once, about 20 s each)")
args = ap.parse_args()
MUT = args.mutate
FAILS = []
trap = np.trapezoid
S0 = 3 * (np.pi / 2) ** (4 / 3)


def check(name, ok, detail=""):
    print(f"    {'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAILS.append(name)


def mutated_source():
    c = 2 * np.pi
    if MUT == "coef":
        c = np.pi
    if MUT == "sign":
        c = -2 * np.pi
    return c


# ----------------------------------------------------------------------------------------------------- shells
R0, RM = 1e-6, 60.0
GRID = np.linspace(R0, RM, 600001)


def shell_data(parts):
    """parts: list of (signed mass, centre, width). Returns mu_tilde(r) callable."""
    comps = []
    for m, c, w in parts:
        norm = quad(lambda s: 4 * np.pi * s * s * np.exp(-0.5 * ((s - c) / w) ** 2), 0, RM, points=[c], limit=400)[0]
        comps.append((m / norm, c, w))

    def mt(r):
        return sum(a * np.exp(-0.5 * ((r - c) / w) ** 2) for a, c, w in comps)
    return mt


def run_shell(name, parts):
    mt = shell_data(parts)
    # pass 1: Q = int mu_tilde d^3x, psi_p with psi = c + psi_p
    def f1(r, y):
        return [4 * np.pi * r * r * mt(r), -y[0] / (2 * r * r)]
    s1 = solve_ivp(f1, (R0, RM), [0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-16)
    M, psip_end = s1.y[0, -1], s1.y[1, -1]
    c = 1.0 + M / (2 * RM) - psip_end
    k = mutated_source()

    # pass 2: u from the equation, never from 1/psi
    def f2(r, y):
        psi = c + y[1]
        return [4 * np.pi * r * r * mt(r), -y[0] / (2 * r * r), y[3] / (psi**2 * r * r), k * mt(r) * psi * r * r * y[2]]
    s2 = solve_ivp(f2, (R0, RM), [0.0, 0.0, 1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-16, t_eval=GRID)
    r = s2.t
    psi = c + s2.y[1]
    u, F = s2.y[2], s2.y[3, -1]
    shift = RM if MUT == "shift" else RM + M / 2
    uinf = u[-1] + F / shift
    u = u / uinf
    A = -F / uinf
    mu = mt(r) * psi**-5
    dV = 4 * np.pi * r**2 * psi**6
    pw = 4 if MUT == "u4" else 1
    if MUT == "psi5":
        u_used = psi**-4.0
    else:
        u_used = u
    Iu = trap(mu * u_used**pw * dV, r)
    Im = trap(np.clip(-mu, 0, None) * u_used**pw * dV, r)
    Em = trap(np.clip(-mu, 0, None) * dV, r)
    W = trap(np.clip(-mu, 0, None) * psi**-4 * dV, r)
    L32 = trap(np.clip(-mu, 0, None) ** 1.5 * dV, r) ** (2 / 3)
    Sg = S0 * (psi.min() / max(psi.max(), 1.0)) ** 2
    kap0 = 4 * np.pi * L32 / Sg
    kap, kapc = 2 * kap0 / 3, kap0 / 2
    s1err = np.max(np.abs(u_used * psi - 1))
    print(f"  {name:28s} M={M:+.8f}  psi_min={psi.min():.5f}  u_max={u_used.max():9.4f}  int mu u dV={Iu:+.8f}  -int mu_- u dV={-Im:+.8f}  "
          f"-W_-={-W:+.4f}  kappa={kap:.3e} kappa_c={kapc:.3e}  2A={2 * A:+.8f}")
    tol = 1e-8
    sc = trap(4 * np.pi * r**2 * np.abs(mt(r)), r)          # int |mu_tilde| d^3x, equal to |M| for one-sign data
    check("S1 max|u psi - 1|", s1err <= tol, f"= {s1err:.2e}")
    check("S2 |int mu u dV - M|/scale", abs(Iu - M) / sc <= tol, f"= {abs(Iu - M) / sc:.2e}")
    check("S2 |M + 2A|/scale", abs(M + 2 * A) / sc <= tol, f"= {abs(M + 2 * A) / sc:.2e}")
    if Em > 0 and np.all(mu <= 0):
        check("S3 -int mu_- u dV = M", abs(-Im - M) / sc <= tol, f"= {abs(-Im - M) / sc:.2e}")
        check("S3 -W_- < M", -W < M, f"({-W:+.4f} < {M:+.6f})")
    check("S4 u > 0, psi > 0", bool(u_used.min() > 0 and psi.min() > 0), f"(min u {u_used.min():.4f}, min psi {psi.min():.5f})")


def part_shell():
    print("shells (isotropic gauge, Gaussian mu_tilde, R = 1, width 0.05 unless stated)")
    for Mabs in [0.1, 0.5, 1.0, 1.5, 1.95]:
        run_shell(f"phantom |M|={Mabs}", [(-Mabs, 1.0, 0.05)])
    run_shell("phantom wide |M|=1.0 w=0.3", [(-1.0, 1.0, 0.3)])
    run_shell("canonical M=+1.0", [(1.0, 1.0, 0.05)])
    for mp, mm in [(0.5, 0.5), (1.0, 0.5), (0.3, 1.8)]:
        run_shell(f"mixed +{mp} (R=3) -{mm} (R=1)", [(mp, 3.0, 0.05), (-mm, 1.0, 0.05)])


# ----------------------------------------------------------------------------------------------------- stars
def load_star_funcs():
    spec_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "witten_bound.py")
    src = open(spec_path).read().split('print("(1)')[0]
    ns = {"__file__": spec_path}
    exec(src, ns)
    return ns


def qint(x, y):
    """Integral of the cubic interpolant of y(x) over the grid (the solver's grid has steps up to 0.05, too coarse for a trapezoid sum)."""
    return CubicSpline(x, y).integrate(x[0], x[-1])


def star_data(ns, w_t, eps):
    if args.cache:
        f = os.path.join(args.cache, f"star_w{w_t}_eps{eps:+d}.npz")
        if os.path.exists(f):
            z = np.load(f)
            return z["rA"], z["a"], z["rho"], float(z["M"])
    rA, a, rho, M = ns["star_profile"](w_t, eps)
    if args.cache:
        os.makedirs(args.cache, exist_ok=True)
        np.savez(f, rA=rA, a=a, rho=rho, M=M)
    return rA, a, rho, M


def run_star(ns, name, w_t, eps):
    rA, a, rho, M = star_data(ns, w_t, eps)
    mu = eps * rho
    rc = rA[-1]
    sa, smu = CubicSpline(rA, a), CubicSpline(rA, mu)
    k = mutated_source()

    def f(r, y):
        return [y[1] * sa(r) / (r * r), k * smu(r) * sa(r) * r * r * y[0]]
    s = solve_ivp(f, (rA[0], rc), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-16, t_eval=rA)
    u, F = s.y[0], s.y[1, -1]
    if MUT == "shift":
        uinf = u[-1] + F / rc
    else:
        uinf = u[-1] + F * (1 - np.sqrt(1 - 2 * M / rc)) / M
    u = u / uinf
    A = -F / uinf
    riso_c = 0.5 * (rc - M + np.sqrt(rc * rc - 2 * M * rc))
    I = -ctz(((a - 1.0) / rA)[::-1], rA[::-1], initial=0.0)[::-1]
    riso = np.exp(np.log(riso_c) - (np.log(rc) - np.log(rA)) - I)
    psi = np.sqrt(rA / riso)
    dV = 4 * np.pi * rA**2 * a
    u_used = psi**-4.0 if MUT == "psi5" else u
    pw = 4 if MUT == "u4" else 1
    Iu = qint(rA, mu * u_used**pw * dV)
    Im = qint(rA, np.clip(-mu, 0, None) * u_used**pw * dV) if eps < 0 else 0.0
    t = ns["witten_terms_schw"](rA, a, rho, M)
    Mq = qint(rA, 4 * np.pi * rA**2 * mu)
    print(f"  {name:28s} M={M:+.8f}  psi_min={psi.min():.5f}  u_max={u_used.max():9.4f}  int mu u dV={Iu:+.8f}  -int mu_- u dV={-Im:+.8f}  "
          f"-W_-={-t['W'] if eps < 0 else 0.0:+.6f}  2A={2 * A:+.8f}")
    tol = 1e-6
    s1err = np.max(np.abs(u_used * psi - 1))
    sc = qint(rA, 4 * np.pi * rA**2 * np.abs(mu))           # int |mu| d^3x
    check("D0 |M - int 4 pi r^2 mu dr|/scale", abs(Mq - M) / sc <= 1e-6, f"= {abs(Mq - M) / sc:.2e}")
    check("S1 max|u psi - 1|", s1err <= tol, f"= {s1err:.2e}")
    check("S2 |int mu u dV - M|/scale", abs(Iu - M) / sc <= tol, f"= {abs(Iu - M) / sc:.2e}")
    check("S2 |M + 2A|/scale", abs(M + 2 * A) / sc <= tol, f"= {abs(M + 2 * A) / sc:.2e}")
    if eps < 0:
        check("S3 -int mu_- u dV = M", abs(-Im - M) / sc <= tol, f"= {abs(-Im - M) / sc:.2e}")
        check("S3 -W_- < M", -t["W"] < M, f"({-t['W']:+.6f} < {M:+.8f})")
    check("S4 u > 0, psi > 0", bool(u_used.min() > 0 and psi.min() > 0), f"(min u {u_used.min():.4f}, min psi {psi.min():.5f})")


def part_star():
    print("boson stars (areal gauge, data of witten_bound.py; phantom mu = -rho)")
    ns = load_star_funcs()
    for w_t, eps, name in [(0.750, +1, "canonical w=0.750"), (0.7603, -1, "phantom w=0.7603"), (0.9050, -1, "phantom w=0.9050")]:
        run_star(ns, name, w_t, eps)


if args.selftest:
    import tempfile
    cache = args.cache or tempfile.mkdtemp()
    base = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--cache={cache}"], capture_output=True, text=True)
    print(base.stdout, end="")
    print(f"base exit {base.returncode}")
    bad = base.returncode != 0
    for m in MUTATIONS:
        p = subprocess.run([sys.executable, __file__, f"--part={args.part}", f"--mutate={m}", f"--cache={cache}"], capture_output=True, text=True)
        fails = sorted({ln.split()[1] + " " + ln.split()[2] for ln in p.stdout.splitlines() if "FAIL" in ln and not ln.startswith("FAILED")})
        print(f"  mutate {m:6s} exit {p.returncode}  fired: {', '.join(fails) if fails else '(none)'}")
        if p.returncode != 1:
            bad = True
    sys.exit(1 if bad else 0)

if args.part in ("all", "shell"):
    part_shell()
if args.part in ("all", "star"):
    part_star()
print("FAILED: " + ", ".join(sorted(set(FAILS))) if FAILS else "all checks passed")
sys.exit(1 if FAILS else 0)
