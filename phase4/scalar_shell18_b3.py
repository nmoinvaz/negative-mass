"""B3 obstruction (#18): a slice with mu <= 0 everywhere is not a static slice with one AF end, for any V.

Static phantom or canonical scalar with phi = phi(r): p_t = -mu, so the radial conservation law is
    p_r' = -(mu + p_r) (N'/N + 2/r),  N'/N = (m + 4 pi r^3 p_r) / (r (r - 2m)),
equivalently y = r^2 N p_r obeys y' = -mu w with w = (r^2 N)'.  For an AF end y(r) -> 0 (p_r ~ r^-4), so
int mu w dr = 0 (y(0) = 0).  If w > 0 on the whole slice, mu cannot keep one sign.
(a) planted: on the F2 phantom member of scalar_shell18_b2 (both signs of V), y' = -mu w to 1e-6 and y(end) -> 0.
(b) the four §3(b) rows (mu = -mu_minus <= 0, m and r from the Poisson solution of witten_bound.py): the
    regular-centre solution of the conservation law has w/N > 0 everywhere and y(end) = int(-mu) w dr > 0, so
    the row is not a static AF slice for any V.  If w <= 0 anywhere the script exits non-zero.
usage: python3 scalar_shell18_b3.py [--mutate=weight|flipmu]
"""
import ast
import os
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid as ctz, quad, solve_ivp, simpson
from scipy.interpolate import CubicSpline

import scalar_shell18_b2 as B2

TE = 4
MUT = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
FAILS = []


def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + name + "  " + detail)
    if not ok:
        FAILS.append(name)


def part_a():
    print("-- (a) planted phantom member (q0=8, x0=1, w=0.1): y' = -mu w")
    P = B2.planted(8.0, 1.0, 0.1, +1)
    x, r, rp, N, K, V = P["x"], P["r"], P["rp"], P["N"], P["K"], P["V"]
    mu, pr = -K + V, -K - V
    y = r**2 * N * pr
    sel = (x > 0.05) & (x < 1.0 + 10 * 0.1)
    dy = np.gradient(y, x) / rp
    wgt = np.gradient(r**2 * N, x) / rp if MUT != "weight" else (r**2 * N) / r      # mutation: r N instead of (r^2 N)'
    lhs, rhs = dy[sel], -mu[sel] * wgt[sel]
    err = np.max(np.abs(lhs - rhs)) / np.max(np.abs(lhs))
    check("planted y' = -mu w", err <= 1e-6, f"max rel err {err:.2e} (limit 1e-6)")
    i0, i1 = np.searchsorted(x, 0.05), np.searchsorted(x, 1.0 + 10 * 0.1)
    integral = simpson((mu * wgt)[i0:i1 + 1], x=r[i0:i1 + 1])
    scale = simpson(np.abs(mu * wgt)[i0:i1 + 1], x=r[i0:i1 + 1])
    resid = integral - (y[i0] - y[i1])
    check("planted int mu w dr = y(0) - y(end)", abs(resid) <= 1e-6 * scale,
          f"residual {resid:.2e} vs scale int|mu w| {scale:.3e}")
    check("planted y(end) -> 0 (AF)", abs(y[i1]) <= 1e-6 * np.nanmax(np.abs(y)), f"y(end)/max|y| = {abs(y[i1]) / np.nanmax(np.abs(y)):.1e}")
    print(f"   planted: int mu w dr = {integral:.4e} (V takes both signs, so mu changes sign: min V {np.nanmin(V[sel]):.3f})")


def load_shell():
    here = os.path.dirname(os.path.abspath(__file__))
    tree = ast.parse(open(os.path.join(here, "witten_bound.py")).read())
    keep = [n for n in tree.body if (isinstance(n, ast.FunctionDef) and n.name in ("trap", "shell", "solve"))
            or (isinstance(n, ast.Assign) and getattr(n.targets[0], "id", None) == "r")]
    ns = {"np": np, "ctz": ctz, "quad": quad}
    exec(compile(ast.Module(body=keep, type_ignores=[]), "witten_bound(extract)", "exec"), ns)
    return ns["r"], ns["shell"], ns["solve"]


def part_b():
    print("-- (b) §3(b) rows: regular-centre solution of the conservation law for mu = -mu_minus")
    rho, shell, solve = load_shell()
    for Mabs, psim in [(0.1, 0.950), (1.0, 0.501), (1.8, 0.102), (1.95, 0.027)]:
        mt = shell(Mabs)
        psi, dpsi, Mt = solve(mt)
        mu = mt * psi**-5 * (-1 if MUT == "flipmu" else 1)
        f = 1 + 2 * rho * dpsi / psi
        rA = rho * psi**2
        m = rA * (1 - f**2) / 2
        rA_rho = psi**2 * f                                  # dr/drho = r f / rho
        ok_geom = f.min() > 0.5
        # data check: m from psi equals int 4 pi r^2 mu dr with the unmutated mu
        m_int = ctz(4 * np.pi * rA**2 * (mt * psi**-5) * rA_rho, rho, initial=0)
        m_err = np.max(np.abs(m - m_int)) / abs(Mt)
        sp_mu, sp_f, sp_psi, sp_m = (CubicSpline(rho, a) for a in (mu, f, psi, m))

        def rhs(t, z):
            p, lnN = z
            ff, mm, ps, mu_ = sp_f(t), sp_m(t), sp_psi(t), sp_mu(t)
            r = t * ps**2
            rr = ps**2 * ff
            dlnN = rr * (mm + 4 * np.pi * r**3 * p) / (r**2 * ff**2)
            return [-rr * (mu_ + p) * (dlnN / rr + 2 / r), dlnN]

        sol = solve_ivp(rhs, [rho[0], rho[-1]], [-mu[0], 0.0], t_eval=rho[::TE], rtol=1e-11, atol=1e-16, method="DOP853")
        ok = sol.status == 0
        rr = rho[::TE][:sol.y.shape[1]]
        ps = sp_psi(rr)
        r = rr * ps**2
        p, lnN = sol.y
        N = np.exp(lnN)
        ff, mm = sp_f(rr), sp_m(rr)
        wN = 2 * r + (mm + 4 * np.pi * r**3 * p) / ff**2           # w / N
        y = r**2 * N * p
        wmin = np.min(wN / r)
        # identity: y(end) - y(0) = int (-mu) w dr  (trapezoid on the sampled points)
        rA_s = r
        w_s = wN * N
        mu_s = sp_mu(rr)
        integral = simpson(-mu_s * w_s, x=rA_s)
        check(f"row |M|={Mabs}: regular-centre solve", ok and np.all(np.isfinite(y)), f"{sol.message}")
        check(f"row |M|={Mabs}: areal radius monotone (f > 1/2, dr/drho = psi^2 f)", ok_geom, f"min f = {f.min():.4f}, data m' check {m_err:.1e}")
        check(f"row |M|={Mabs}: w > 0 on the whole grid", wmin > 0, f"min w/(N r) = {wmin:.4f}")
        check(f"row |M|={Mabs}: y(end) > 0 (not AF)", y[-1] > 0 and np.all(np.diff(y) >= -1e-9 * np.nanmax(np.abs(y))),
              f"y(end) = {y[-1]:.4e}")
        check(f"row |M|={Mabs}: y(end) = int(-mu) w dr", abs(y[-1] - integral) <= 1e-5 * abs(integral),
              f"y(end) {y[-1]:.6e} vs integral {integral:.6e}, rel diff {abs(y[-1] - integral) / abs(integral):.1e} (limit 1e-5)")
        print(f"   psi_min = {psi.min():.3f}, N(end)/N(0) = {N[-1]:.4g} (N grows like ln r when y(end) != 0)")


if __name__ == "__main__":
    part_a()
    part_b()
    print("mutation:", MUT)
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all B3 checks passed")
    sys.exit(1 if FAILS else 0)
