"""B2 planted truth for the areal-gauge forward solver (#18).  Exit 0 only if every check passes.

Inverse method in the quasi-global gauge ds^2 = -A dt^2 + dx^2/A + r(x)^2 dOmega^2: choose r'' = s q(x) r with a
Gaussian q >= 0 (s = +1 phantom, s = -1 canonical), r(0) = 0, r'(0) = a, r'(inf) = 1; then
    A = 2 r^2 I,  I = int_x^inf xi r^-4 dxi   (regular centre, A(inf) = 1)
    V = [1 + 2 x r'/r - (6 r^2 r'^2 + 2 r^3 r'') I] / (kappa r^2),   K = A q / kappa,
    m = r (1 - A r'^2) / 2,  N = sqrt(A),  M = c/3 for r = x + c at large x.
Only V(r) (cubic spline on NODES nodes, r from the planted metric) is given to the forward solver in
scalar_shell18_lib (areal gauge, independent derivation), started from the planted m, N, K at the first node.
Pass criteria (written before the run, in scalar_shell18.md B2):
    max|m - m_true| <= 1e-6 max|m|;  max|N - N_true| <= 1e-6;  max|K - K_true| <= 1e-5 max K;
    |M_adm - c/3| <= 1e-6 |M|;  with NODES/2 nodes the m error is at least 3x larger.
usage: python3 scalar_shell18_b2.py [--mutate=ndot|gsrc]
"""
import sys

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import CubicSpline

import scalar_shell18_lib as L

KAP = 8 * np.pi
MUT = next((a.split("=")[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
NODES = 20000
FAILS = []


def check(name, ok, detail):
    print(("PASS " if ok else "FAIL ") + name + "  " + detail)
    if not ok:
        FAILS.append(name)


def planted(q0, x0, w, s, nx=800001):
    """planted metric on a uniform x grid; returns dict of arrays"""
    xe = x0 + 12 * w + 3.0 * x0
    x = np.linspace(0, xe, nx)
    q = q0 * np.exp(-0.5 * ((x - x0) / w) ** 2)
    sol = solve_ivp(lambda t, y: [y[1], s * q0 * np.exp(-0.5 * ((t - x0) / w) ** 2) * y[0]], [0, xe], [0, 1.0],
                    t_eval=x, rtol=1e-13, atol=1e-15, method="DOP853")
    L1 = sol.y[1][-1]
    r, rp = sol.y[0] / L1, sol.y[1] / L1
    rpp = s * q * r
    c = r[-1] - x[-1]
    rend = r[-1]
    f = np.zeros_like(x)
    f[1:] = x[1:] * r[1:] ** -4
    f[0] = f[1]
    # I from the far end: I(x) = I(xe) + int_x^xe, tail beyond xe analytic for r = x + c
    I_end = 1 / (2 * rend**2) - c / (3 * rend**3)
    I = I_end + cumulative_simpson(f[::-1], x=-x[::-1], initial=0)[::-1]    # + int_x^xe
    A = 2 * r**2 * I
    with np.errstate(all="ignore"):
        V = (1 + 2 * x * rp / r - (6 * r**2 * rp**2 + 2 * r**3 * rpp) * I) / (KAP * r**2)
    K = A * q / KAP
    m = r * (1 - A * rp**2) / 2
    return dict(x=x, r=r, rp=rp, A=A, V=V, K=K, m=m, N=np.sqrt(A), c=c, M=c / 3, q=q, xe=xe, x0=x0, w=w)


def forward(P, nodes, i0, i1):
    """forward areal solve from sample i0 to the end of V's support (index i1), then to r = 1e5 r(i1)"""
    sel = np.unique(np.linspace(i0, i1, nodes).astype(int))
    rn, Vn = P["r"][sel], P["V"][sel]
    sp = CubicSpline(rn, Vn)
    dsp = sp.derivative()
    eps = -P["s"]
    Vf = lambda r: float(sp(r)) if r <= rn[-1] else 0.0
    dVf = lambda r: float(dsp(r)) if r <= rn[-1] else 0.0
    rhs0 = L.make_rhs(eps, Vf, dVf)

    def rhs(r, y):
        out = rhs0(r, y)
        m, lnN, g = y
        V, dV = Vf(r), dVf(r)
        N = np.exp(lnN)
        K = g / (r * r * N) ** 2
        if MUT == "ndot":                              # flip the sign of K + V in N'
            out[1] = -(m + 4 * np.pi * r**3 * (eps * K - V)) / (r * (r - 2 * m))
        if MUT == "gsrc":                              # drop the sign eps in g'
            out[2] = dV * (r * r * N) ** 2
        return out

    y0 = [P["m"][i0], np.log(P["N"][i0]), P["K"][i0] * (P["r"][i0] ** 2 * P["N"][i0]) ** 2]
    sol = solve_ivp(rhs, [rn[0], rn[-1]], y0, t_eval=P["r"][sel], rtol=1e-13, atol=1e-16, method="DOP853")
    return sel, sol, rhs, eps, Vf, dVf


def run(label, q0, x0, w, s):
    print(f"-- member {label}: q0={q0} x0={x0} w={w} s={s:+d}")
    P = planted(q0, x0, w, s)
    P["s"] = s
    x = P["x"]
    i0 = np.searchsorted(x, 0.05)
    i1 = np.searchsorted(x, x0 + 10 * w)          # q is below 1e-21 q0 beyond; V is exactly zero past here
    print(f"   M = c/3 = {P['M']:.8f}, a = r'(0) = {P['rp'][0]:.5f}, V range [{np.nanmin(P['V'][i0:i1]):.4f}, "
          f"{np.nanmax(P['V'][i0:i1]):.4f}]")
    errs = {}
    for nodes in (NODES, NODES // 2):
        sel, sol, rhs, eps, Vf, dVf = forward(P, nodes, i0, i1)
        if sol.status != 0 or sol.y.shape[1] != len(sel):
            check(f"{label} forward solve ({nodes})", False, sol.message)
            return
        m, lnN, g = sol.y
        r = P["r"][sel]
        N = np.exp(lnN)
        K = g / (r * r * N) ** 2
        errs[nodes] = (np.max(np.abs(m - P["m"][sel])) / np.max(np.abs(P["m"][sel])),
                       np.max(np.abs(N - P["N"][sel])),
                       np.max(np.abs(K - P["K"][sel])) / np.max(P["K"][sel]))
    em, eN, eK = errs[NODES]
    check(f"{label} m", em <= 1e-6, f"max rel err {em:.2e} (limit 1e-6)")
    check(f"{label} N", eN <= 1e-6, f"max abs err {eN:.2e} (limit 1e-6)")
    check(f"{label} K", eK <= 1e-5, f"max rel err {eK:.2e} (limit 1e-5)")
    em2 = errs[NODES // 2][0]
    check(f"{label} convergence", em2 >= 3 * em, f"m error {em2:.2e} at {NODES // 2} nodes vs {em:.2e} at {NODES}")
    # mass from the forward solution beyond the support (V = 0), through the library's diagnostics
    sel, sol, rhs, eps, Vf, dVf = forward(P, NODES, i0, i1)
    sol2 = solve_ivp(rhs, [P["r"][sel][-1], 1e5 * P["r"][sel][-1]], sol.y[:, -1], t_eval=np.geomspace(
        P["r"][sel][-1], 1e5 * P["r"][sel][-1], 400)[1:], rtol=1e-13, atol=1e-16, method="DOP853")
    rr = np.concatenate([P["r"][sel], sol2.t])
    yy = np.concatenate([sol.y, sol2.y], axis=1)
    d = L.diagnostics(rr, yy, Vf, eps=eps)
    if d is None:
        check(f"{label} diagnostics", False, "diagnostics returned None")
        return
    check(f"{label} M_adm", abs(d["Madm"] - P["M"]) <= 1e-6 * abs(P["M"]),
          f"M_adm {d['Madm']:.8f} vs c/3 {P['M']:.8f}, rel diff {abs(d['Madm'] - P['M']) / abs(P['M']):.1e}")
    print(f"   (Komar over the same data, start at x = 0.05 so the core is missing: {d['Mk']:.6f}; not tested)")


if __name__ == "__main__":
    run("phantom-A", 2.0, 1.0, 0.1, +1)
    run("phantom-B", 8.0, 1.0, 0.1, +1)
    run("canonical", 2.0, 1.0, 0.1, -1)
    print("mutation:", MUT)
    print("FAILED: " + ", ".join(FAILS) if FAILS else "all B2 checks passed")
    sys.exit(1 if FAILS else 0)
