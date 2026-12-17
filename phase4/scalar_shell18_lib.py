"""Shared code for #18 Stage B: static spherically symmetric Einstein-scalar solutions in areal gauge.

ds^2 = -N^2 dt^2 + dr^2/f^2 + r^2 dOmega^2, f = sqrt(1 - 2m/r), kappa = 8 pi.  Scalar with
mu = eps K + V,  p_r = eps K - V,  p_t = -mu,  K = (1/2) f^2 phi'^2 >= 0  (eps = -1 phantom).
Given V(r) the system closes on (m, ln N, g) with g = K (r^2 N)^2:
    m'      = 4 pi r^2 (eps K + V)
    (lnN)'  = (m + 4 pi r^3 (eps K - V)) / (r (r - 2m))
    g'      = +eps V' (r^2 N)^2            (conservation with p_t = -mu; checked symbolically)
Regular centre: m ~ (4 pi/3) V(0) r^3, g = 0.
"""
import numpy as np
from scipy.integrate import solve_ivp, simpson, cumulative_simpson

KAP = 8 * np.pi


def make_rhs(eps, Vf, dVf):
    def rhs(r, y):
        m, lnN, g = y
        V, dV = Vf(r), dVf(r)
        N = np.exp(lnN)
        K = g / (r * r * N) ** 2
        return [4 * np.pi * r * r * (eps * K + V),
                (m + 4 * np.pi * r**3 * (eps * K - V)) / (r * (r - 2 * m)),
                eps * dV * (r * r * N) ** 2]
    return rhs


def _events():
    horizon = lambda r, y: (r - 2 * y[0]) - 1e-6 * r
    horizon.terminal = True
    deadN = lambda r, y: y[1] + 40.0
    deadN.terminal = True
    return [horizon, deadN]


def solve_segments(eps, Vf, dVf, breaks, r0, rmax, nseg=1500, n_ext=400, rtol=1e-11, y0=None, info=None):
    """integrate segment by segment between `breaks` (V smooth inside a segment, breaks[-1] = end of
    the support of V); dense output on nseg points per segment, then n_ext log-spaced tail points.
    Returns r, y arrays or None when the solution leaves the valid region (horizon or N -> 0); `info`, if a dict,
    receives the event and the radius where it stopped."""
    br = np.concatenate([[r0], np.asarray(breaks, float)])
    if y0 is None:
        y0 = [4 * np.pi * Vf(r0) * r0**3 / 3, 0.0, 0.0]
    rhs = make_rhs(eps, Vf, dVf)
    rs, ys = [], []
    cur = np.array(y0, float)
    segs = list(zip(br[:-1], br[1:])) + [(br[-1], rmax)]
    for k, (a, b) in enumerate(segs):
        tail = k == len(segs) - 1
        sol = solve_ivp(rhs, [a, b], cur, events=_events(), rtol=rtol, atol=1e-15, method="DOP853",
                        dense_output=True)
        if sol.status != 0:
            if info is not None:
                info["event"] = "horizon" if len(sol.t_events[0]) else ("N -> 0" if len(sol.t_events[1]) else "other")
                info["r"] = float(sol.t[-1])
            return None
        n = n_ext if tail else nseg
        te = np.geomspace(a, b, n + 1) if (tail or b > 2 * a) else np.linspace(a, b, n + 1)
        if rs:
            te = te[1:]
        rs.extend(te)
        ys.extend(sol.sol(te).T)
        cur = sol.y[:, -1]
    ys = np.array(ys).T
    if not np.all(np.isfinite(ys)):
        return None
    return np.array(rs), ys


def pl_profile(nr, nv):
    """piecewise-linear V through nodes (nr, nv), zero beyond the last node"""
    nr, nv = np.asarray(nr, float), np.asarray(nv, float)
    sl = np.diff(nv) / np.diff(nr)

    def V(r):
        if r >= nr[-1]:
            return 0.0
        i = min(max(np.searchsorted(nr, r, side="right") - 1, 0), len(sl) - 1)
        return nv[i] + sl[i] * (r - nr[i])

    def dV(r):
        if r >= nr[-1]:
            return 0.0
        i = min(max(np.searchsorted(nr, r, side="right") - 1, 0), len(sl) - 1)
        return sl[i]
    return V, dV


def trz(y, x):
    return simpson(y, x=x)


def diagnostics(r, y, Vf, eps=-1, rcut=None):
    """valid members only (K >= 0, 1 - 2m/r > 0, N > 0); returns dict or None.  rcut: use r <= rcut with tails."""
    if rcut is not None:
        sel = r <= rcut
        r, y = r[sel], y[:, sel]
    m, lnN, g = y
    if np.max(np.abs(lnN)) > 30:
        return None
    N = np.exp(lnN)
    V = np.array([Vf(x) for x in r])
    K = g / (r * r * N) ** 2
    kmax = np.max(np.abs(K[1:]))
    if np.any(K < -1e-9 * kmax) or np.any(1 - 2 * m / r <= 0):
        return None
    R = r[-1]
    tailK = 4 * np.pi * g[-1] / (N[-1] ** 2 * R)             # int_R^inf 4 pi r^2 K dr for K = g/(r^4 N^2)
    Madm = m[-1] + eps * tailK                 # m' = 4 pi r^2 eps K outside the support of V
    Nn = N / (N[-1] * np.exp(Madm / R))        # N at infinity from N = N_inf (1 - M/r)
    f = np.sqrt(1 - 2 * m / r)
    dVg = 4 * np.pi * r**2 / f
    mu = eps * K + V
    Mk = -2 * trz(Nn * V * dVg, r)
    # m(R) - M = int_R^inf 4 pi r^2 K dr (eps = -1: m' = -4 pi r^2 K), so M = m(R) - tailK
    Em = trz(np.maximum(-mu, 0) * dVg, r) + (tailK if eps == -1 else 0.0)
    Ep = trz(np.maximum(mu, 0) * dVg, r) + (tailK if eps == 1 else 0.0)
    integ = 1 / (r * f) - 1 / r
    I = cumulative_simpson(integ, x=r, initial=0)
    lnrr = -(I[-1] - I) - Madm / R
    rho = r * np.exp(lnrr)
    psi = np.sqrt(r / rho)
    G = 1.5 * trz((rho / r) ** 2 * (1 - f) ** 2 / f, r) + 1.5 * Madm**2 / R
    Wm = 4 * np.pi * trz(np.maximum(-mu, 0) * rho**2 / f, r) + (tailK if eps == -1 else 0.0)
    Wp = 4 * np.pi * trz(np.maximum(mu, 0) * rho**2 / f, r) + (tailK if eps == 1 else 0.0)
    if not all(np.isfinite(v) for v in (Mk, Madm, Em, Ep, Wm, Wp, G)):
        return None
    return dict(r=r, m=m, N=Nn, g=g, K=K, V=V, mu=mu, f=f, rho=rho, psi=psi, Mk=Mk, Madm=Madm, Em=Em, Ep=Ep,
                G=G, Wm=Wm, Wp=Wp, resid=Mk - (G + Wp - Wm), tailK=tailK, kmax=kmax)
