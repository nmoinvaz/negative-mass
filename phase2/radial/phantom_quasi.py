#!/usr/bin/env python3
"""Continue the phantom family (eps = -1) past w = 1 as quasi-bound stars (#112). Design: RESULTS.md section 7.

    python phantom_quasi.py controls [P1 P2 P3 K1 K1X K2 K3 K4 K5] [--mutate=NAME] [--raw DIR]
    python phantom_quasi.py selftest [NAMES] [--raw DIR]
    python phantom_quasi.py follow --out FILE.jsonl --ckpt CKPT.npz [--alpha-stop A] [--max-stars N] [--max-seconds S]
    python phantom_quasi.py check FILE.jsonl [--mutate=bump|eps|fold]

Every control exits 1 when its check fails, so `--mutate=NAME` (one named mutation per control, see below) must exit 1.

Fields of a leaking star: psi = psi_R + i psi_I, u = psi' = u_R + i u_I, w = w_R + i w_I (w_I < 0, outgoing). In the
exterior (m = M < 0, a^-2 = alpha^2 = f = 1 - 2M/r) the radial equation is phi'' + p phi' + Q phi = 0 with
p = 2/r + f'/f and Q = (w^2/f - 1)/f. The flux W = r^2 (alpha/a) e^{2 psi_R} u_I is constant outside the matter
(u_I' = -(2 u_R + p) u_I there), and inside it W(R) = -w_I N(R) / (2 pi), N(R) = 4 pi w_R int r^2 (a/alpha) |phi|^2 dr.
"""
import argparse
import json
import math
import os
import sys
import time
import warnings

import numpy as np
import sympy as sp
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

XI0 = 1e-2             # R_far: first r beyond the turning point with |Q~'| / Q~^(3/2) <= XI0
XC = 24.0              # R_c: depth psi_c - psi(R_c) of the matching radius
CHUNK = 20.0           # largest change of ln u_I inside one integration chunk
RTOL = 1e-10
MUT = None             # the active mutation, set from --mutate


def mut(name):
    return MUT == name or (MUT is not None and MUT.split("=")[0] == name)


# ---------------------------------------------------------------- media: p, Q, K^2 = -Q + p^2/4 + p'/2 ------------
_r, _M, _w2, _g, _E = sp.symbols("r M w2 g E", real=True)
_f = 1 - 2 * _M / _r
_pe = 2 / _r + sp.diff(_f, _r) / _f
_Qe = (_w2 / _f - 1) / _f
_K2e = -_Qe + _pe ** 2 / 4 + sp.diff(_pe, _r) / 2
_ext = sp.lambdify((_r, _M, _w2), [_pe, _Qe, _K2e, sp.diff(_K2e, _r), sp.diff(_K2e, _r, 2)], "numpy")
_K2c = _g / _r - _E
_cou = sp.lambdify((_r, _g, _E), [_K2c, sp.diff(_K2c, _r), sp.diff(_K2c, _r, 2)], "numpy")


class Med:
    """p(r), Q(r) (real part, no source), K^2(r) with two derivatives, ln(alpha/a)(r)."""
    def __init__(self, kind, a, b):
        self.kind, self.a, self.b = kind, float(a), float(b)
        self.pqm = mut("pq")

    def p(self, r):
        if self.kind == "ext":
            f = 1.0 - 2.0 * self.a / r
            fp = 2.0 * self.a / (r * r)
            return 2.0 / r + (0.0 if self.pqm else fp / f)
        return 2.0 / r

    def Q(self, r):
        if self.kind == "ext":
            f = 1.0 - 2.0 * self.a / r
            return (self.b / f - 1.0) / f
        return self.b - self.a / r

    def K2d(self, r):
        if self.kind == "ext":
            e = _ext(r, self.a, self.b)
            return e[2], e[3], e[4]
        return tuple(_cou(r, self.a, self.b))

    def lng(self, r):
        return math.log(1.0 - 2.0 * self.a / r) if self.kind == "ext" else 0.0


def ext_med(M, w):
    return Med("ext", M, w * w)


def cou_med(g, E):
    return Med("cou", g, E)


def wkb_u(med, r, order=2, ingoing=False):
    """u = psi' of the decaying (K^2 > 0) or outgoing (K^2 < 0) solution, WKB to order 1 or 2 in chi'' = K^2 chi."""
    K2, d1, d2 = med.K2d(r)
    if K2 > 0:
        K = complex(math.sqrt(K2))
    else:
        ing = ingoing or mut("ingoing")
        K = complex(0.0, (1 if ing else -1) * math.sqrt(-K2))
    Kp = d1 / (2 * K)
    w = -K - Kp / (2 * K)
    if order >= 2:
        Kpp = d2 / (2 * K) - d1 * d1 / (4 * K ** 3)
        w += -Kpp / (4 * K ** 2) + 3 * Kp ** 2 / (8 * K ** 3)
    return w - med.p(r) / 2


def turning_point(med, r_lo, r_hi_max=1e12):
    """First r above r_lo where K^2 changes sign (K^2(r_lo) > 0 is required)."""
    r = r_lo
    while True:
        r2 = r * 1.5
        if med.K2d(r2)[0] < 0:
            return brentq(lambda x: med.K2d(x)[0], r, r2, xtol=1e-12 * r, rtol=1e-14)
        r = r2
        if r > r_hi_max:
            return None


def far_radius(med, r_t, xi0=XI0):
    """First r above r_t with |Q~'|/Q~^(3/2) <= xi0, Q~ = -K^2 (the WKB parameter of the outgoing wave)."""
    def xi(x):
        K2, d1, _ = med.K2d(x)
        return abs(d1) / max(-K2, 1e-300) ** 1.5
    grid = r_t * np.concatenate([[1 + 1e-6], np.geomspace(1.001, 1e6, 6000)])
    for i, x in enumerate(grid):
        if med.K2d(x)[0] < 0 and xi(x) <= xi0:
            if i == 0:
                return x
            lo, hi = grid[i - 1], x
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if med.K2d(mid)[0] < 0 and xi(mid) <= xi0:
                    hi = mid
                else:
                    lo = mid
            return hi
    raise RuntimeError("no radius with a small WKB parameter beyond the turning point")


def leak(med, r_c, xi0=XI0, order=2):
    """The outgoing solution of the exterior followed from R_far inward to r_c. Returns the sign of u_I, L = ln|u_I| and
    u_R at r_c (u_I and the flux are then known up to the normalization psi_R(r_c) of the star, see lnW). The Riccati
    system for (u_R, L) is integrated in chunks, so the change of L (about -2I, tens of thousands) is a sum of pieces
    of at most CHUNK and not one big state."""
    r_t = turning_point(med, r_c)
    r_far = far_radius(med, r_t, xi0)
    u0 = wkb_u(med, r_far, order)
    uR, L, sign = u0.real, math.log(abs(u0.imag)), (1 if u0.imag > 0 else -1)
    r = r_far
    parts = [L]

    def rhs(x, y, L0):
        pp = med.p(x)
        return [-y[0] ** 2 + math.exp(min(2.0 * (L0 + y[1]), 600.0)) - pp * y[0] - med.Q(x), -2.0 * y[0] - pp]

    nsteps = 0
    segs = []

    def rhs_n(x, y, L0):
        d = rhs(x, y, L0)
        return d + [y[0], x * x * math.exp(-med.lng(x) + 2.0 * y[2])]

    while r > r_c * (1 + 1e-15):
        rate = abs(2 * uR + med.p(r))
        dr = min(CHUNK / max(rate, 1e-14), 0.5 * r, r - r_c)
        inside = r <= r_t * (1 + 1e-14)
        if not inside:
            dr = min(dr, r - r_t)
        sol = solve_ivp(rhs_n if inside else rhs, (r, r - dr), [uR, 0.0, 0.0, 0.0] if inside else [uR, 0.0],
                        args=(L,), method="DOP853", rtol=RTOL, atol=1e-16)
        if sol.status != 0:
            raise RuntimeError("leak integration failed: " + sol.message)
        uR = float(sol.y[0, -1])
        parts.append(float(sol.y[1, -1]))
        if inside:
            segs.append((float(sol.y[2, -1]), -float(sol.y[3, -1])))
        L = math.fsum(parts)
        r -= dr
        nsteps += int(sol.t.size)
    # the barrier part of the norm: integral of r^2 (a/alpha) e^{2 psi_R} from r_c to r_t, psi_R(r_c) = 0
    terms, S = [], 0.0
    for dpsi, nrel in reversed(segs):
        S += dpsi
        terms.append(-2.0 * S + math.log(nrel))
    m = max(terms) if terms else -math.inf
    ln_tail = m + math.log(math.fsum(math.exp(t - m) for t in terms)) if terms else -math.inf
    return dict(sign=sign, L_c=L, u_R_c=uR, r_c=r_c, r_t=r_t, r_far=r_far, nsteps=nsteps, ln_n_tail=ln_tail)


def lnW(lk, med, psi_c):
    """ln |W|, W = r^2 (alpha/a) e^{2 psi_R} u_I at r_c, for psi_R(r_c) = psi_c."""
    return lk["L_c"] + 2.0 * psi_c + math.log(lk["r_c"] ** 2) + med.lng(lk["r_c"])


def ln_minus_wI(sign, lnW, lnN, planar=False):
    """ln(-w_I) from (F): w_I = -2 pi W / N, N the star's N(R_c) (planar: E_I = -W/n for the planted wells)."""
    if mut("nonorm"):
        lnN = lnN + math.log(2.0)
    if sign < 0:
        return float("nan")
    return (0.0 if planar else math.log(2 * math.pi)) + lnW - lnN


# ---------------------------------------------------------------- planted wells (no gravity, or the exterior alone) -
class Toy:
    """A well r < R0 and an exterior r > R0 that is a Coulomb barrier ('cou', p = 2/r, Q = E - g/r, par = g) or the
    exterior of the phantom star ('ext', par = M < 0). Inside the well Q = E + D ('cou'; regular at r = 0) or
    (E/f - 1 + D)/f with p of the exterior ('ext'; a reflecting wall phi' = 0 at r_s)."""
    def __init__(self, kind, par, R0, r_s):
        self.kind, self.par, self.R0, self.r_s = kind, float(par), float(R0), float(r_s)

    def med(self, E):
        return cou_med(self.par, E) if self.kind == "cou" else ext_med(self.par, math.sqrt(E))

    def p_in(self, r):
        return 2.0 / r if self.kind == "cou" else _ext(r, self.par, 1.0)[0]

    def Q_in(self, r, E, D):
        if self.kind == "cou":
            return E + D
        f = 1.0 - 2.0 * self.par / r
        return (E / f - 1.0 + D) / f

    def lng_in(self, r):
        return 0.0 if self.kind == "cou" else math.log(1.0 - 2.0 * self.par / r)

    def start(self, E, D):
        if self.kind == "cou":
            r = 1e-6 * self.R0
            return r, -self.Q_in(r, E, D) * r / 3.0, r ** 3 / 3.0
        return self.r_s, 0.0, 0.0


def ric_leg(p, Q, lng, r_a, r_b, u_a, n_a=0.0):
    """(u, psi, n) at r_b from (u_a, 0, n_a) at r_a, n' = r^2 e^{-lng} e^{2 psi}; either direction, psi(r_a) = 0."""
    def rhs(r, y):
        return [-y[0] ** 2 - p(r) * y[0] - Q(r), y[0], r * r * math.exp(-lng(r) + 2.0 * y[1])]
    def pole(r, y):
        return abs(y[0]) - 1e7
    pole.terminal = True
    sol = solve_ivp(rhs, (r_a, r_b), [u_a, 0.0, n_a], method="DOP853", rtol=RTOL, atol=1e-300, events=pole)
    if sol.status == 1:
        return math.copysign(math.inf, sol.y[0, -1]), sol.y[1, -1], sol.y[2, -1]
    if sol.status != 0:
        raise RuntimeError("riccati leg failed: " + sol.message)
    return sol.y[0, -1], sol.y[1, -1], sol.y[2, -1]


def toy_core(toy, E, depth=XC, xi0=XI0):
    """Real quasi-bound level of the toy at energy E (the well depth D solves the matching at R0), then the leak.
    The normalization is psi_R(R_c) = 0. Returns D, R_c, ln W (planted), ln n and ln(-E_I) with its sign."""
    med = toy.med(E)
    from scipy.integrate import quad
    r_t = turning_point(med, toy.R0 * 1.0000001)
    Kint = lambda x: math.sqrt(max(med.K2d(x)[0], 0.0))
    I_tot = quad(Kint, toy.R0, r_t, epsabs=1e-12, epsrel=1e-12)[0]
    depth = min(depth, 0.5 * I_tot)
    R_c = brentq(lambda x: quad(Kint, toy.R0, x, epsabs=1e-12, epsrel=1e-12)[0] - depth, toy.R0 * 1.0000001, r_t * (1 - 1e-9))
    lk = leak(med, R_c, xi0)
    u_c = lk["u_R_c"]
    u_in, psi_in, n_in = ric_leg(med.p, med.Q, med.lng, R_c, toy.R0, u_c)
    n_in = -n_in

    def leg_out(D):
        r_a, u_a, n_a = toy.start(E, D)
        return ric_leg(toy.p_in, lambda x: toy.Q_in(x, E, D), toy.lng_in, r_a, toy.R0, u_a, n_a)
    D_lo, step = 0.0, 0.5
    while leg_out(D_lo)[0] - u_in < 0:
        D_lo, step = D_lo - step, step
        if D_lo < -50:
            raise RuntimeError("toy: no shallow well below the level")
    D_hi = D_lo + step
    while leg_out(D_hi)[0] - u_in > 0:
        D_lo, D_hi = D_hi, D_hi + step
        if D_hi > 1000:
            raise RuntimeError("toy: no level found")
    Ds = [D_lo, D_hi]
    i = 0
    D = brentq(lambda d: np.clip(leg_out(d)[0], -1e12, 1e12) - u_in, Ds[0], Ds[1], xtol=1e-14, rtol=1e-15)
    u_o, psi_o, n_o = leg_out(D)
    n_tot = n_in + n_o * math.exp(2.0 * (psi_in - psi_o)) + math.exp(lk["ln_n_tail"])
    lw = lnW(lk, med, 0.0)
    return dict(D=D, R_c=R_c, r_t=r_t, depth=depth, twoI=2 * I_tot, lnW=lw, sign=lk["sign"], ln_n=math.log(n_tot),
                lnEI=ln_minus_wI(lk["sign"], lw, math.log(n_tot), planar=True))


def coulomb_exact_lnEI(g, D, R0, E_guess, dps):
    """Exact complex E of the 'cou' toy and ln(-Im E): sin(k_in r)/r inside r < R0, the outgoing Whittaker function
    W_{kappa,1/2}(-2 i k r)/r outside (chi'' = (g/r - E) chi, kappa = -i g / (2k)), matched in chi'/chi at R0.
    z W' = (z/2 - kappa) W - W_{kappa+1,1/2} (checked against mp.diff). Shares only g, D, R0 with the pipeline."""
    import mpmath as mp
    mp.mp.dps = dps
    g, D, R0 = mp.mpf(g), mp.mpf(D), mp.mpf(R0)

    def chi_out(E):
        k = mp.sqrt(E)
        kap = -1j * g / (2 * k)
        z = -2j * k * R0
        W = mp.whitw(kap, mp.mpf(1) / 2, z)
        W1 = mp.whitw(kap + 1, mp.mpf(1) / 2, z)
        return -2j * k * ((mp.mpf(1) / 2 - kap / z) - W1 / (z * W))

    def match(E):
        kin = mp.sqrt(E + D)
        return kin * mp.cot(kin * R0) - chi_out(E)
    E = mp.findroot(match, mp.mpc(E_guess), solver="secant", tol=mp.mpf(10) ** (-(dps - 12)), maxsteps=80)
    return E, float(mp.log(-E.imag)), abs(match(E))


def ext_tortoise_lnEI(M, D, R0, r_s, w_guess, r_max=3000.0, xi_max=1e-3):
    """Complex quasi-bound omega of the 'ext' toy by tortoise-coordinate shooting, independent of the Riccati pipeline:
    chi = r phi, chi_** + (omega^2 - V) chi = 0, V = f (1 - D[r<R0] + f'/r), f = 1 - 2M/r, integrated outward in r from
    the wall (phi' = 0 at r_s) as (chi, pi = f chi_r). The outgoing condition at r_max is first-order WKB in r*
    (w = i k - k_*/(2k)). The root in complex omega is found by a secant iteration. Returns omega and ln(-Im omega)."""
    import cmath

    def Vfun(r, inside):
        f = 1.0 - 2.0 * M / r
        fp = 2.0 * M / r ** 2
        return f * ((1.0 - (D if inside else 0.0)) + fp / r)

    def mismatch(w):
        w2 = w * w

        def rhs(r, y, inside):
            f = 1.0 - 2.0 * M / r
            return [y[1] / f, -(w2 - Vfun(r, inside)) * y[0] / f]
        f_s = 1.0 - 2.0 * M / r_s
        y0 = [1.0 + 0j, f_s / r_s + 0j]
        s1 = solve_ivp(rhs, (r_s, R0), y0, args=(True,), method="DOP853", rtol=1e-13, atol=1e-300)
        s2 = solve_ivp(rhs, (R0, r_max), s1.y[:, -1], args=(False,), method="DOP853", rtol=1e-13, atol=1e-300)
        chi, pi = s2.y[0, -1], s2.y[1, -1]
        f = 1.0 - 2.0 * M / r_max
        k = cmath.sqrt(w2 - Vfun(r_max, False))
        dr = 1e-4 * r_max
        kp = (cmath.sqrt(w2 - Vfun(r_max + dr, False)) - cmath.sqrt(w2 - Vfun(r_max - dr, False))) / (2 * dr) * f
        wout = 1j * k - kp / (2 * k)
        return pi / chi - wout
    w1, w2_ = complex(w_guess), complex(w_guess) * (1 + 1e-6)
    f1, f2 = mismatch(w1), mismatch(w2_)
    for _ in range(60):
        w3 = w2_ - f2 * (w2_ - w1) / (f2 - f1)
        w1, f1, w2_ = w2_, f2, w3
        f2 = mismatch(w2_)
        if abs(w2_ - w1) < 1e-15 * abs(w2_):
            break
    return w2_, math.log(-w2_.imag), abs(f2)


# ---------------------------------------------------------------- the star: core (real), leak, coupled --------------
import background as B  # noqa: E402
import phantom_follow as PF  # noqa: E402

EPS = -1
R0_STAR = 1e-3


def tail_u(M, w, R):
    """Real part of the WKB-2 tail of the barrier at R (K^2 > 0), or the Yukawa condition under --mutate=yukawa."""
    if mut("yukawa"):
        return -math.sqrt(1.0 - w * w) - 1.0 / R
    return wkb_u(ext_med(M, w), R, 2).real


def core_bcs(ya, yb, p, r0, R, nuc):
    res = B.bcs_lapse(ya, yb, p, r0, R, EPS, nuc).copy()
    res[2] = yb[1] - tail_u(float(yb[2]), float(p[0]), R)
    return res


def solve_core(alpha_c, guess, R, r0=R0_STAR, tol=1e-8, max_nodes=200000):
    """phantom_follow.solve_lapse with the tail condition at R replaced by the WKB-2 barrier condition. The mesh and
    the start come from guess; beyond guess.R the tail is the WKB one."""
    xo = guess.sol.x
    idx = np.unique(np.linspace(0, xo.size - 1, min(xo.size, 1500)).astype(int))
    x = xo[idx]
    x = x[x <= R]
    gR = min(guess.R, R)
    if x[-1] < gR:
        x = np.append(x, gR)
    if R > guess.R:
        x = np.concatenate([x, np.linspace(guess.R, R, max(3, int((R - guess.R) / 2)) + 1)[1:]])
    elif x[-1] < R:
        x = np.append(x, R)
    y0 = guess.sol.sol(np.minimum(x, guess.R))[:4]
    far = x > guess.R
    if far.any():
        m_end = float(y0[2, ~far][-1])
        ut = np.array([tail_u(m_end, guess.w, xx) for xx in x[far]])
        y0[1, far] = ut
        y0[0, far] = y0[0, ~far][-1] + np.concatenate([[0.0], np.cumsum(0.5 * (ut[1:] + ut[:-1]) * np.diff(x[far]))]) \
            + ut[0] * (x[far][0] - guess.R)
        y0[2, far] = m_end
        y0[3, far] = np.log(1 - 2 * m_end / x[far])
    nuc = 2 * np.log(alpha_c)
    sol = solve_bvp(lambda r, y, p: B.odes(r, y, p[0], EPS), lambda ya, yb, p: core_bcs(ya, yb, p, r0, R, nuc),
                    x, y0, p=[guess.w], tol=tol, max_nodes=max_nodes, bc_tol=1e-10)
    if sol.status != 0:
        err = RuntimeError(f"core bvp failed alpha_c={alpha_c} R={R:.1f}: {sol.message}")
        err.status, err.nmesh = sol.status, sol.x.size
        raise err
    return B.StarP(sol, EPS, r0, R)


def as_guess(st):
    s = st.sol
    return PF.Guess(s.x, s.y, s.yp, s.p, st.R)


class VScale:
    """v = u_I / w_I = -E(r) w with w of order 1: E = r exp(ls), ls a spline of ln(-v/r) of the real star, and
    F(r) = E(r)/E(R), so that u_I = -q F w with q = w_I E(R) of order u_I(R)."""
    def __init__(self, x, ls):
        from scipy.interpolate import CubicSpline
        self.ls = CubicSpline(x, ls)
        self.dls = self.ls.derivative()
        self.lvR = math.log(x[-1]) + float(ls[-1])
        self.V = math.exp(self.lvR)

    def lv(self, r):
        return np.log(r) + self.ls(r)

    def dlv(self, r):
        return 1.0 / r + self.dls(r)

    def F(self, r):
        return np.exp(self.lv(r) - self.lvR)


def odes5(r, y, p, sc):
    psi, u, m, nu, w = y
    wR, q = p[0], p[1]
    wI = q / sc.V
    uI = -q * sc.F(r) * w
    phi2 = np.exp(2 * psi)
    a2 = 1.0 / (1.0 - 2.0 * m / r)
    al2 = np.exp(nu)
    kin = 0.5 * ((wR * wR + wI * wI) * phi2 / al2 + (u * u + uI * uI) * phi2 / a2)
    rho, pr = kin + B.V(phi2), kin - B.V(phi2)
    dm = 4 * np.pi * r * r * EPS * rho
    dnu = (a2 - 1.0) / r + 8 * np.pi * r * a2 * EPS * pr
    dlam = (1.0 - a2) / r + 8 * np.pi * r * a2 * EPS * rho
    pp = 2.0 / r + 0.5 * (dnu - dlam)
    du = -u * u + uI * uI - pp * u + a2 * (B.dV2(phi2) - (wR * wR - wI * wI) / al2)
    dw = -(2.0 * u + pp + sc.dlv(r)) * w + 2.0 * wR * (a2 / al2) * np.exp(-sc.lv(r))
    return np.vstack([u, du, dm, dnu, dw])


def bcs5(ya, yb, p, r0, R, nuc, uT, sc):
    wR, q = p[0], p[1]
    wI = q / sc.V
    phi2 = np.exp(2 * ya[0])
    al2 = np.exp(ya[3])
    c = B.dV2(phi2) - (wR * wR - wI * wI) / al2
    rho_c = 0.5 * (wR * wR + wI * wI) * phi2 / al2 + B.V(phi2)
    return np.array([ya[1] - r0 * c / 3.0,
                     ya[2] - 4 * np.pi / 3 * EPS * rho_c * r0 ** 3,
                     yb[1] - tail_u(float(yb[2]), float(wR), R),
                     yb[3] - np.log(1.0 - 2.0 * yb[2] / R),
                     ya[3] - nuc,
                     ya[4] - (r0 / 3.0) * 2.0 * wR / al2 * math.exp(-float(sc.lv(r0))),
                     q + uT / yb[4]])


def solve_coupled(alpha_c, st, uT=0.0, uI0=1e-3, tol=1e-8, max_nodes=200000):
    """Piece 3 on the mesh of a core star st (R = st.R): unknown (w_R, q = w_I E(R)) with u_I(R) = uT. The v guess
    integrates the linear v' = -(2 u + p) v - 2 w a^2/alpha^2 on st."""
    from scipy.interpolate import CubicSpline
    r0, R = st.r0, st.R
    x = st.sol.x
    y4 = st.sol.sol(x)
    w = st.w
    a2 = 1.0 / (1.0 - 2.0 * y4[2] / x)
    al2 = np.exp(y4[3])
    kin = 0.5 * (w * w * np.exp(2 * y4[0]) / al2 + y4[1] ** 2 * np.exp(2 * y4[0]) / a2)
    rho, pr = kin + B.V(np.exp(2 * y4[0])), kin - B.V(np.exp(2 * y4[0]))
    dnu = (a2 - 1.0) / x + 8 * np.pi * x * a2 * EPS * pr
    dlam = (1.0 - a2) / x + 8 * np.pi * x * a2 * EPS * rho
    cf, uf, sf = (CubicSpline(x, t) for t in (0.5 * (dnu - dlam), y4[1], a2 / al2))
    sv = solve_ivp(lambda r, v: -(2.0 * uf(r) + 2.0 / r + cf(r)) * v - 2.0 * w * sf(r), (r0, R),
                   [-(r0 / 3.0) * 2.0 * w / al2[0]], t_eval=x, method="DOP853", rtol=1e-10, atol=1e-300)
    sc = VScale(x, np.log(-sv.y[0] / x))
    y0 = np.vstack([y4, np.ones_like(x)])
    nuc = 2 * np.log(alpha_c)
    sol = solve_bvp(lambda r, y, p: odes5(r, y, p, sc), lambda ya, yb, p: bcs5(ya, yb, p, r0, R, nuc, uT, sc), x, y0,
                    p=[w, -uI0], tol=tol, max_nodes=max_nodes, bc_tol=1e-10)
    if sol.status != 0:
        raise RuntimeError(f"coupled bvp failed alpha_c={alpha_c} R={R:.1f}: {sol.message}")
    sol.sc = sc
    return sol


def coupled_numbers(sol, r0, R):
    """w_R, w_I, N(R), M from a piece-3 solution; N with |phi|^2 = e^{2 psi_R} and the flux-identity value of w_I."""
    wR, wI = float(sol.p[0]), float(sol.p[1]) / sol.sc.V
    rr = np.linspace(r0, R, 20001)
    y = sol.sol(rr)
    a = 1.0 / np.sqrt(1.0 - 2 * y[2] / rr)
    al = np.exp(y[3] / 2)
    n = float(np.trapezoid(rr ** 2 * np.exp(2 * y[0]) * a / al, rr))
    N = 4 * np.pi * wR * n
    uI_R = -float(sol.p[1]) * float(sol.y[4, -1])
    W = R * R * (al[-1] / a[-1]) * math.exp(2 * float(sol.y[0, -1])) * uI_R
    ln_nonorm = math.log(2.0) if mut("nonorm") else 0.0
    wI_F = -2 * np.pi * W / (N * math.exp(ln_nonorm))
    return dict(w_R=wR, w_I=wI, N=N, M=float(sol.y[2, -1]), wI_flux=wI_F, uI_R=uI_R)


# ---------------------------------------------------------------- following the family -------------------------------
I_MIN = 14.0           # least barrier integral from R_c to the turning point (the wrong-branch error is below e^(-2 I_MIN))
D_MIN = 6.0            # least depth of R_c
TWO_I_STOP = 30.0
RAW10 = os.path.expanduser("~/Source/negative-mass-raw/I10-rpi5")


class Thin(RuntimeError):
    pass


def barrier_I(M, w, r_a):
    """Turning point and I = integral of kappa dr from r_a to it, kappa as in phantom_barrier.py (leading order)."""
    from scipy.integrate import quad
    mass = -M
    rt = 2.0 * mass / (w * w - 1.0)
    if rt <= r_a:
        return rt, 0.0
    k = lambda r: math.sqrt(max((1.0 / (1.0 + 2.0 * mass / r)) * (1.0 - w * w / (1.0 + 2.0 * mass / r)), 0.0))
    return rt, quad(k, r_a, rt, limit=400, epsabs=0, epsrel=1e-10)[0]


def depth_radius(guess, depth):
    """First r after the maximum of psi with psi_max - psi >= depth; a mesh that ends short is extended with the local
    decay rate. Returns r and the depth reached by the mesh."""
    x = guess.sol.x
    y = guess.sol.sol(x)
    psi = y[0]
    i0 = int(np.argmax(psi))
    d = psi[i0] - psi
    idx = np.nonzero((d >= depth) & (np.arange(x.size) >= i0))[0]
    if idx.size:
        return float(x[idx[0]]), float(d[-1])
    rate = max(abs(float(y[1, -1])), 1e-4)
    return float(x[-1] + 1.1 * (depth - d[-1]) / rate), float(d[-1])


def pick_Rc(guess, M, w, depth=XC):
    """R_c at the requested depth; beyond w = 1 no closer to the barrier than I_MIN to its turning point."""
    d = depth
    while True:
        R, _ = depth_radius(guess, d)
        if w <= 1.0:
            return R, d, None, None
        rt, I = barrier_I(M, w, R)
        if I >= I_MIN:
            return R, d, rt, I
        d -= 1.0
        if d < D_MIN:
            raise Thin(f"barrier too thin: I = {I:.2f} at depth {d + 1:.0f} (w = {w:.6f}, M = {M:.3f})")


def row_q(st, alpha_c, h, dt, depth, lk, two_i_rs):
    r = np.linspace(st.r0, st.R, 6000)
    al, a, phi, u = st.bg(r)
    ln_wI = lk["ln_wI"]
    row = dict(alpha_c=alpha_c, w=st.w, ln_wI=(ln_wI if math.isfinite(ln_wI) else None),
               wI=(-math.exp(ln_wI) if ln_wI > -700 else 0.0), N=lk.get("N_tot", st.N), N_core=st.N, M=st.M,
               phic=st.phic, rs=PF.matching_radius(st), r_half=PF.half_radius(st), alpha_wall=float(al[np.argmax(phi < 0.5 * phi[0])]),
               R_c=st.R, depth=depth, nmesh=st.nmesh, max_rms=st.max_res, h=h, t_solve=dt, rss_mb=PF.rss_mb())
    for k in ("r_t", "r_far", "L_c", "lnW", "ln_N", "ln_N_tail", "sign", "nsteps", "u_R_c"):
        if k in lk:
            row[k] = lk[k]
    row["two_I"] = two_i_rs
    row["psi_rs"] = float(st.sol.sol(row["rs"])[0])
    row["b2_design"] = (bool(abs(ln_wI + two_i_rs) <= 10.0) if math.isfinite(ln_wI) else None)
    row["b2"] = (bool(abs(ln_wI + two_i_rs - 2.0 * row["psi_rs"]) <= 10.0) if math.isfinite(ln_wI) else None)
    return row


def leak_star(st, xi0=XI0, order=2):
    w = st.w * (1.01 if mut("omega") else 1.0)
    Mc, Rc = st.M, st.R
    psi_Rc = float(st.sol.y[0, -1])
    out = dict(w_R=st.w, R_c=Rc, M_c=Mc, psi_Rc=psi_Rc)
    if w <= 1.0:
        out.update(ln_wI=-math.inf, sign=0, N_tot=st.N)
        return out
    med = ext_med(Mc, w)
    lk = leak(med, Rc, xi0, order)
    lw = lnW(lk, med, psi_Rc)
    ln_tail = lk["ln_n_tail"] + 2.0 * psi_Rc + math.log(4.0 * math.pi * st.w)
    lnN_core = math.log(st.N)
    lnN = lnN_core + math.log1p(math.exp(ln_tail - lnN_core)) if math.isfinite(ln_tail) else lnN_core
    out.update(sign=lk["sign"], lnW=lw, ln_N=lnN, ln_N_tail=ln_tail, N_tot=math.exp(lnN), L_c=lk["L_c"], r_t=lk["r_t"],
               r_far=lk["r_far"], u_R_c=lk["u_R_c"], ln_wI=ln_minus_wI(lk["sign"], lw, lnN), nsteps=lk["nsteps"])
    return out


def rs_two_I(st):
    if st.w <= 1.0:
        return 0.0
    return 2.0 * barrier_I(st.M, st.w, PF.matching_radius(st))[1]


def walk(guess, ac, ac_target, h=0.01, depth=XC, hmin=1e-7):
    """Core stars from (guess, ac) to ac_target in steps of at most h; returns the last star and its guess."""
    st = None
    M_g = float(guess.sol.sol(guess.R)[2])
    w_g = guess.w
    while ac < ac_target - 1e-13:
        step = min(h, ac_target - ac)
        while True:
            try:
                R, d, _, _ = pick_Rc(guess, M_g, w_g, depth)
                st = solve_core(ac + step, guess, R)
                break
            except (RuntimeError, Thin):
                step /= 2
                if step < hmin:
                    raise
        ac += step
        guess, M_g, w_g = as_guess(st), st.M, st.w
    if st is None:
        R, d, _, _ = pick_Rc(guess, M_g, w_g, depth)
        st = solve_core(ac_target, guess, R)
    return st, ac


def snap_guess(alpha_target):
    """The stored star of #10 with the largest alpha_c not above alpha_target (follow_ckpt.npz counts as 4.01790625)."""
    import glob
    cands = []
    for f in glob.glob(os.path.join(RAW10, "snap", "star_a*.npz")) + [os.path.join(RAW10, "follow_ckpt.npz")]:
        g, a = PF.load_checkpoint(f)
        if a <= alpha_target + 1e-12:
            cands.append((a, f))
    a, f = max(cands)
    g, a = PF.load_checkpoint(f)
    return g, a


def stored_rows():
    return [r for r in (json.loads(l) for l in open(os.path.join(RAW10, "follow.jsonl"))) if not r.get("stop")]


def omega_star(w_target, alpha_start=4.01790625, h=0.001):
    """Walk the family from the end of #10 to the first star with w >= w_target (core + leak per step is not needed)."""
    g, a = snap_guess(alpha_start)
    st = None
    ac = a
    while True:
        st, ac = walk(g, ac, ac + h, h=h)
        g = as_guess(st)
        if st.w >= w_target:
            return st, ac


def save_ckpt(path, st, alpha_c):
    PF.save_checkpoint(path, st, alpha_c)


# ---------------------------------------------------------------- controls ------------------------------------------
P1_GAMMA = [18.0, 40.0, 150.0, 330.0, 445.0]        # barrier strengths g of K^2 = g/r - E, E = 4, R0 = 1
P1_E, P1_R0 = 4.0, 1.0
P2_CASES = [(-8.0, 1.2, 4.0, 2.0), (-8.0, 1.2, 8.0, 4.0), (-16.0, 1.4, 8.0, 4.0), (-12.0, 1.3, 6.0, 3.0)]
P2_INFO = (-8.0, 1.4, 4.0, 2.0)                      # ln(-w_I) near -7: outside the stated range, reported only
P3_POINTS = [(-610.49, 1.0026, 700.0), (-610.49, 1.0026, 2500.0), (-8.0, 1.2, 5.0), (-8.0, 1.4, 40.0), (-30.0, 1.1, 90.0)]
TOL_LN = 1e-4
MUTATIONS = {"P1": ["ingoing", "nonorm"], "P2": ["ingoing", "pq"], "P3": ["pq"]}
OUT = []


def say(*a):
    print(*a, flush=True)


def ref_cached(refs, key, D, fn):
    c = refs.get(key)
    if c is not None and abs(c["D"] - D) <= 1e-12 * abs(D):
        return c["ln"], True
    val = fn()
    refs[key] = {"D": D, "ln": val}
    return val, False


def control_P1(refs):
    import mpmath as mp
    rows, ok = [], True
    for g in P1_GAMMA:
        try:
            r = toy_core(Toy("cou", g, P1_R0, 0.0), P1_E)
            lnp = r["lnEI"]
        except Exception as e:
            r, lnp = {"D": float("nan")}, float("nan")
        if math.isfinite(lnp):
            dps = int(-lnp / 2.3) + 40
            ref, hit = ref_cached(refs, f"P1:{g}", r["D"], lambda: coulomb_exact_lnEI(
                g, r["D"], P1_R0, mp.mpc(P1_E, -mp.e ** lnp) if dps < 400 else None, dps)[1])
            d = lnp - ref
        else:
            ref, d = float("nan"), float("nan")
        good = bool(abs(d) <= TOL_LN)
        ok &= good
        rows.append(dict(g=g, D=r["D"], ln_pipeline=lnp, ln_exact=ref, diff=d, ok=good))
        say(f"  P1 g={g:6.1f}  ln(-Im E): pipeline {lnp:12.6f}  exact (Whittaker, mpmath) {ref:12.6f}  diff {d:+.2e}  "
            f"{'ok' if good else 'FAIL'}")
    return ok, rows


def control_P2(refs):
    rows, ok = [], True
    for case in P2_CASES + [P2_INFO]:
        M, w, R0, rs = case
        info = case == P2_INFO
        try:
            r = toy_core(Toy("ext", M, R0, rs), w * w)
            lnp = r["lnEI"] - math.log(2 * w)
        except Exception:
            r, lnp = {"D": float("nan")}, float("nan")
        if math.isfinite(lnp):
            ref, hit = ref_cached(refs, f"P2:{case}", r["D"], lambda: ext_tortoise_lnEI(
                M, r["D"], R0, rs, complex(w, -math.exp(lnp)))[1])
            d = lnp - ref
        else:
            ref, d = float("nan"), float("nan")
        good = bool(abs(d) <= TOL_LN)
        if not info:
            ok &= good
        rows.append(dict(M=M, w=w, R0=R0, r_s=rs, D=r["D"], ln_pipeline=lnp, ln_tortoise=ref, diff=d, ok=good, info=info))
        say(f"  P2 M={M:6.1f} w={w:.2f} R0={R0:4.1f}  ln(-w_I): pipeline {lnp:10.6f}  tortoise {ref:10.6f}  diff {d:+.2e}  "
            f"{'info (not in the pass)' if info else ('ok' if good else 'FAIL')}")
    return ok, rows


def control_P3(refs):
    import background as B
    rows, ok = [], True
    for M, w, r in P3_POINTS:
        f = 1.0 - 2.0 * M / r
        y = lambda u: np.array([[-60.0], [u], [M], [math.log(f)]])
        du0 = float(B.odes(np.array([r]), y(0.0), w, -1.0)[1, 0])
        du1 = float(B.odes(np.array([r]), y(1.0), w, -1.0)[1, 0])
        Qb, pb = -du0, -1.0 - (du1 - du0)
        med = ext_med(M, w)
        dp, dQ = abs(med.p(r) - pb) / abs(pb), abs(med.Q(r) - Qb) / abs(Qb)
        good = bool(max(dp, dQ) <= 1e-12)
        ok &= good
        rows.append(dict(M=M, w=w, r=r, p=med.p(r), p_B=pb, Q=med.Q(r), Q_B=Qb, rel_p=dp, rel_Q=dQ, ok=good))
        say(f"  P3 M={M:8.2f} w={w:.4f} r={r:7.1f}  rel p {dp:.1e}  rel Q {dQ:.1e}  {'ok' if good else 'FAIL'}")
    return ok, rows


CONTROLS = {"P1": control_P1, "P2": control_P2, "P3": control_P3}


# ---------------------------------------------------------------- controls on stars (K1-K5) ---------------------------
K1_SNAPS = [1.3, 2.0, 3.0]
K1_LAST = 10
K2_ALPHA, K2_DEPTH, K2_UT = 4.0, 6.0, 0.05
K3K4_ALPHA = 4.024
K5_ALPHAS = [4.009, 4.018, 4.021, 4.027, 4.03]
TOL_STAR = 1e-8


def rel(a, b):
    return abs(a / b - 1.0)


def mut_value(name, default):
    if MUT is not None and MUT.split("=")[0] == name:
        return float(MUT.split("=")[1]) if "=" in MUT else default
    return default


def control_K1(refs):
    """Piece 3 on stored stars below w = 1: restart from the nearest snap by continuation, w_I started at 1e-3 (scaled)."""
    rows = stored_rows()
    by_alpha = {round(r["alpha_c"], 9): r for r in rows}
    targets = [a for a in K1_SNAPS if round(a, 9) in by_alpha] + [r["alpha_c"] for r in rows[-K1_LAST:]]
    uT = mut_value("u_i", 0.0)
    depth = D_MIN if uT else XC
    ok, out = True, []
    for a in targets:
        ref = by_alpha[round(a, 9)]
        try:
            g, a0 = snap_guess(a - 1e-9)
            st, _ = walk(g, a0, a, h=0.01, depth=depth)
            sol = solve_coupled(a, st, uT=uT, uI0=1e-3)
            nm = coupled_numbers(sol, st.r0, st.R)
            d_core = max(rel(st.w, ref["w"]), rel(st.N, ref["N"]), rel(st.M, ref["M"]))
            d3 = max(rel(nm["w_R"], ref["w"]), rel(nm["N"], ref["N"]), rel(nm["M"], ref["M"]))
            wI = abs(nm["w_I"])
            good = bool(d_core <= TOL_STAR and d3 <= TOL_STAR and wI < 1e-12)
            row = dict(alpha_c=a, from_alpha=a0, w=nm["w_R"], d_core=d_core, d_piece3=d3, w_I=nm["w_I"], R_c=st.R, ok=good)
        except Exception as e:
            good = False
            row = dict(alpha_c=a, error=str(e)[:200], ok=False)
        ok &= good
        out.append(row)
        say(f"  K1 alpha_c={a:.8f} w={ref['w']:.8f}  max rel (core) {row.get('d_core', float('nan')):.1e}  "
            f"(piece 3) {row.get('d_piece3', float('nan')):.1e}  |w_I| {abs(row.get('w_I', float('nan'))):.1e}  "
            f"{'ok' if good else 'FAIL'}")
    return ok, out


def control_K2(refs):
    """Flux identity: piece 3 with u_I(R) = 0.05 at a depth where w_I is about 1e-8, against (F) from its own psi_R and N."""
    g, a0 = snap_guess(K2_ALPHA)
    st, _ = walk(g, a0, K2_ALPHA, h=0.01, depth=K2_DEPTH)
    sol = solve_coupled(K2_ALPHA, st, uT=K2_UT, uI0=1e-3)
    nm = coupled_numbers(sol, st.r0, st.R)
    d = abs(nm["wI_flux"] / nm["w_I"] - 1.0)
    ok = bool(d <= 1e-6 and nm["w_I"] < 0)
    say(f"  K2 alpha_c={K2_ALPHA} depth {K2_DEPTH:.0f} R_c={st.R:.1f}  w_I {nm['w_I']:.6e}  (F) {nm['wI_flux']:.6e}  rel {d:.1e}  "
        f"{'ok' if ok else 'FAIL'}")
    return ok, [dict(alpha_c=K2_ALPHA, depth=K2_DEPTH, R_c=st.R, w_I=nm["w_I"], w_I_flux=nm["wI_flux"], rel=d, ok=ok)]


def omega_gt1_star(alpha=K3K4_ALPHA, depth=XC):
    g, a0 = snap_guess(4.02)
    st, _ = walk(g, a0, alpha, h=0.003, depth=depth)
    return st


def control_K3(refs):
    """Outgoing wave: u_I > 0 at R_c gives w_I < 0 by piece 2 (the leak and (F)) and by piece 3 (u_I(R) = +0.05)."""
    st = omega_gt1_star()
    lk = leak_star(st)
    sign = lk["sign"]
    ok2 = bool(sign == 1 and math.isfinite(lk["ln_wI"]))
    sol = solve_coupled(K3K4_ALPHA, st, uT=0.05 * (1 if sign >= 0 else -1), uI0=1e-3)
    nm = coupled_numbers(sol, st.r0, st.R)
    ok3 = bool(nm["w_I"] < 0)
    ok = ok2 and ok3
    say(f"  K3 alpha_c={K3K4_ALPHA} w={st.w:.6f}  u_I sign {sign:+d}  piece 2 ln(-w_I) {lk['ln_wI']:.3f}  piece 3 w_I sign "
        f"{'-' if nm['w_I'] < 0 else '+'}  {'ok' if ok else 'FAIL'}")
    return ok, [dict(alpha_c=K3K4_ALPHA, w=st.w, sign=sign, ln_wI=lk["ln_wI"], w_I_piece3=nm["w_I"], ok=ok)]


def control_K4(refs):
    """R-independence on a star beyond w = 1: R_c against 1.5 R_c, and xi0 against xi0 / 2."""
    depth = D_MIN if mut("shallow") else XC
    st = omega_gt1_star(depth=depth)
    lk = leak_star(st)
    st2 = solve_core(K3K4_ALPHA, as_guess(st), 1.5 * st.R)
    lk2 = leak_star(st2)
    lk3 = leak_star(st, xi0=XI0 / 2)
    rows, ok = [], True
    for tag, s, k in (("1.5 R_c", st2, lk2), ("xi0/2", st, lk3)):
        dw, dN, dM = rel(s.w, st.w), rel(k["N_tot"], lk["N_tot"]), rel(s.M, st.M)
        dl = abs(k["ln_wI"] - lk["ln_wI"])
        good = bool(max(dw, dN, dM) <= TOL_STAR and dl <= TOL_LN)
        ok &= good
        rows.append(dict(variant=tag, rel_w=dw, rel_N=dN, rel_M=dM, d_ln_wI=dl, ok=good))
        say(f"  K4 {tag:8s} alpha_c={K3K4_ALPHA} R_c={st.R:.1f} depth {depth:.0f}: rel w {dw:.1e} N {dN:.1e} M {dM:.1e}  "
            f"|d ln(-w_I)| {dl:.1e}  {'ok' if good else 'FAIL'}")
    return ok, rows


def control_K5(refs):
    """Five rows of #10's S4 (a real tail that carries the solve past w = 1), three of them beyond w = 1."""
    s4 = json.load(open(os.path.join(RAW10, "stop.json")))["tests"]["S4"]["rows"]
    ok, out = True, []
    for a in K5_ALPHAS:
        ref = min(s4, key=lambda r: abs(r["alpha_c"] - a))
        try:
            g, a0 = snap_guess(4.0)
            st, _ = walk(g, a0, ref["alpha_c"], h=0.003)
            d = max(rel(st.w, ref["w"]), rel(st.N, ref["N"]), rel(st.M, ref["M"]))
            good = bool(d <= TOL_STAR)
            row = dict(alpha_c=ref["alpha_c"], w=st.w, w_S4=ref["w"], rel=d, ok=good)
        except Exception as e:
            good = False
            row = dict(alpha_c=ref["alpha_c"], w_S4=ref["w"], error=str(e)[:200], ok=False)
        ok &= good
        out.append(row)
        say(f"  K5 alpha_c={ref['alpha_c']:.6f} w(S4)={ref['w']:.8f}  max rel w/N/M {row.get('rel', float('nan')):.1e}  "
            f"{'ok' if good else 'FAIL'}")
    return ok, out


K1X_ALPHA = 1.3


def control_K1X(refs):
    """Post hoc: the K1 miss at alpha_c = 1.3. The stored star (Yukawa tail at its R) and the WKB-tail star at R_c solved at
    tol 1e-8, 1e-9, 1e-10 from the same snap; the converged values must agree to 1e-9."""
    gs, aa = PF.load_checkpoint(os.path.join(RAW10, "snap", "star_a1.3000.npz"))
    depth = D_MIN if mut("shallow") else XC
    R, _, _, _ = pick_Rc(gs, float(gs.sol.sol(gs.R)[2]), gs.w, depth)
    rows, last = [], None
    for tol in (1e-8, 1e-9, 1e-10):
        s0 = PF.solve_lapse(aa, EPS, gs, gs.R, tol=tol, max_nodes=800000)
        s1 = solve_core(aa, gs, R, tol=tol, max_nodes=800000)
        d_tail = max(rel(s1.w, s0.w), rel(s1.N, s0.N), rel(s1.M, s0.M))
        rows.append(dict(tol=tol, w_stored_bc=s0.w, N_stored_bc=s0.N, M_stored_bc=s0.M, w=s1.w, N=s1.N, M=s1.M, rel_tails=d_tail))
        say(f"  K1x tol {tol:.0e}: stored-BC w {s0.w:.12f} N {s0.N:.9f} M {s0.M:.9f}   WKB-BC (R_c = {R:.1f}) w {s1.w:.12f} "
            f"N {s1.N:.9f} M {s1.M:.9f}   rel {d_tail:.1e}")
        last = (s0, s1)
    ref = [r for r in stored_rows() if abs(r["alpha_c"] - K1X_ALPHA) < 1e-9][0]
    s0 = last[1]
    d_lim = max(rel(s0.w, ref["w"]), rel(s0.N, ref["N"]), rel(s0.M, ref["M"]))
    d_tail = rows[-1]["rel_tails"]
    ok = bool(d_tail <= 1e-9)
    say(f"  K1x: stored row (tol 1e-8) against the converged value: rel w {rel(s0.w, ref['w']):.1e} N {rel(s0.N, ref['N']):.1e} "
        f"M {rel(s0.M, ref['M']):.1e}; tails at tol 1e-10 differ by {d_tail:.1e}  {'ok' if ok else 'FAIL'}")
    return ok, rows + [dict(stored_row_vs_converged=d_lim, ok=ok)]


CONTROLS.update({"K1X": control_K1X, "K1": control_K1, "K2": control_K2, "K3": control_K3, "K4": control_K4, "K5": control_K5})
MUTATIONS.update({"K1X": ["shallow"], "K1": ["u_i=0.05"], "K2": ["nonorm"], "K3": ["ingoing"], "K4": ["shallow"], "K5": ["yukawa"]})


# ---------------------------------------------------------------- the follow and the checks on its rows --------------
def step_star(alpha_c, guess, M_g, w_g, depth=XC, tol=1e-8, leak_max_2i=math.inf):
    """One star of the family at alpha_c from the previous one: core, then the leak unless 2I at r_s exceeds leak_max_2i.
    Returns (core star, leak dict, depth, seconds, 2I at r_s)."""
    t0 = time.time()
    R, d, _, _ = pick_Rc(guess, M_g, w_g, depth)
    st = solve_core(alpha_c, guess, R, tol=tol)
    two_i = rs_two_I(st)
    if two_i > leak_max_2i:
        lk = dict(ln_wI=math.nan, sign=0, N_tot=st.N, skipped=True)
    else:
        lk = leak_star(st)
    return st, lk, d, time.time() - t0, two_i


def cmd_follow(args):
    global MUT
    MUT = args.mutate
    start = args.resume or args.start or os.path.join(RAW10, "follow_ckpt.npz")
    guess, ac = PF.load_checkpoint(start)
    M_g, w_g = float(guess.sol.sol(guess.R)[2]), guess.w
    h, n, t_start, stop, rows = args.h0, 0, time.time(), None, []

    def emit(rec):
        with open(args.out, "a") as f:
            f.write(json.dumps(rec, default=float) + "\n")

    say(f"follow from alpha_c = {ac:.8f} (w {w_g:.8f}) [{start}]  h0 {h:g} hmax {args.hmax:g} depth {args.depth:g} "
        f"leak_max_2i {args.leak_max_2i:g}" + (f" mutation {MUT}" if MUT else ""))
    while True:
        if n >= args.max_stars:
            stop = "max-stars"
        elif time.time() - t_start > args.max_seconds:
            stop = "max-seconds"
        elif ac >= args.alpha_stop - 1e-13:
            stop = "alpha-stop"
        if stop:
            break
        step = min(h, args.alpha_stop - ac)
        try:
            st, lk, d, dt, two_i = step_star(ac + step, guess, M_g, w_g, args.depth, leak_max_2i=args.leak_max_2i)
        except Thin as e:
            stop = f"thin: {e}"
            break
        except RuntimeError as e:
            h = step / 2
            say(f"  solve failed at step {step:.2e} (alpha_c {ac:.8f}): {str(e)[:120]}; h -> {h:.2e}")
            if h < args.hmin:
                stop = f"solve failed at h < {args.hmin:g} (alpha_c {ac:.8f}): {str(e)[:200]}"
                break
            continue
        row = row_q(st, ac + step, step, dt, d, lk, two_i)
        row["leak"] = "none" if st.w <= 1.0 else ("skipped" if lk.get("skipped") else "done")
        emit(row)
        rows.append(row)
        n += 1
        ac += step
        guess, M_g, w_g = as_guess(st), st.M, st.w
        tmp = args.ckpt + ".tmp.npz"
        save_ckpt(tmp, st, ac)
        os.replace(tmp, args.ckpt)
        h = min(1.3 * step, args.hmax)
        say(f"  {n:4d} alpha_c {ac:.8f}  w {st.w:.8f}  N {row['N']:.6f}  M {st.M:.6f}  R_c {st.R:.0f} depth {d:.0f}  "
            f"ln(-w_I) {row['ln_wI'] if row['ln_wI'] is not None else float('nan'):.2f}  2I(r_s) {two_i:.1f}  "
            f"b2 {row['b2']}  {dt:.1f} s  rss {row['rss_mb']:.0f} MB")
        if st.w > 1.0 and two_i < TWO_I_STOP:
            stop = f"2I(r_s) = {two_i:.1f} < {TWO_I_STOP:g}"
            break
    emit(dict(stop=True, alpha_c=ac, status=stop, n_stars=n, seconds=time.time() - t_start))
    say(f"stop: {stop}  ({n} stars, {time.time() - t_start:.0f} s)")
    return 0


def cmd_check(args):
    """B1: the claims of phantom_checks.py on #10's rows followed by the new rows; B2: the Gamow exponent against ln(-w_I)."""
    import phantom_checks as PC
    old, _ = PC.load(args.stored)
    new, stop = PC.load(args.rows)
    rows = old + [r for r in new if r["alpha_c"] > old[-1]["alpha_c"] + 1e-12]
    if args.mutate:
        rows = PC.mutate_rows(rows, args.mutate)
    ok, res = PC.claims(rows, stop)
    b2 = [r for r in new if r.get("b2") is not None]
    bad = [r for r in b2 if not r["b2"]]
    devs = [abs(r["ln_wI"] + r["two_I"] - 2.0 * r["psi_rs"]) for r in b2]
    ok2 = bool(b2) and not bad
    bd = [r for r in b2 if not r["b2_design"]]
    devd = [abs(r["ln_wI"] + r["two_I"]) for r in b2]
    print(("PASS " if ok2 else "FAIL ") + f"B2' ln(-w_I) = -2I(r_s) + 2 psi(r_s) within 10: {len(b2)} rows with a leak, "
          f"{len(bad)} outside" + (f", largest deviation {max(devs):.2f}" if devs else ""))
    print(f"INFO B2 as designed (no amplitude term): {len(bd)} of {len(b2)} rows outside 10"
          + (f", largest deviation {max(devd):.2f}" if devd else "") + "  (see RESULTS.md, discrepancies)")
    print(f"B3 piece 2 against piece 3 by a star: " + ("tested at 2I < 30" if any(r.get("two_I", 1e9) < TWO_I_STOP for r in new)
                                                       else "not reached by a star (2I stays above 30); tested by K2 and the toy only"))
    return 0 if (ok and ok2) else 1


def cmd_controls(args):
    global MUT
    MUT = args.mutate
    names = args.names or list(CONTROLS)
    raw = args.raw
    refs_path = os.path.join(raw, "controls_refs.json") if raw else None
    refs = json.load(open(refs_path)) if refs_path and os.path.exists(refs_path) else {}
    allok, out = True, {}
    for n in names:
        t = time.time()
        say(f"{n}" + (f" [mutation {MUT}]" if MUT else ""))
        ok, rows = CONTROLS[n](refs)
        say(f"{n}: {'PASS' if ok else 'FAIL'}  ({time.time() - t:.0f} s)")
        allok &= ok
        out[n] = dict(ok=ok, rows=rows)
        if refs_path:
            json.dump(refs, open(refs_path, "w"), indent=1)
    if raw:
        tag = "_".join(names) + (f"__mut_{MUT.replace('=', '-')}" if MUT else "")
        json.dump(dict(mutate=MUT, controls=out), open(os.path.join(raw, f"controls_{tag}.json"), "w"), indent=1, default=float)
    say("controls: " + ("all pass" if allok else "FAIL"))
    return 0 if allok else 1


def cmd_selftest(args):
    import subprocess
    miss = 0
    for n, muts in MUTATIONS.items():
        if args.names and n not in args.names:
            continue
        for m in muts:
            cmd = [sys.executable, os.path.abspath(__file__), "controls", n, f"--mutate={m}"] + (["--raw", args.raw] if args.raw else [])
            rc = subprocess.run(cmd, capture_output=True, text=True).returncode
            say(f"selftest {n} --mutate={m}: " + ("FIRED" if rc != 0 else "DID NOT FIRE"))
            miss += rc == 0
    return 1 if miss else 0


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("controls", cmd_controls), ("selftest", cmd_selftest)):
        sp_ = sub.add_parser(name)
        sp_.add_argument("names", nargs="*")
        sp_.add_argument("--mutate", default=None)
        sp_.add_argument("--raw", default=None)
        sp_.set_defaults(fn=fn)
    sp_ = sub.add_parser("follow")
    sp_.add_argument("--out", required=True)
    sp_.add_argument("--ckpt", required=True)
    sp_.add_argument("--start", default=None)
    sp_.add_argument("--resume", default=None)
    sp_.add_argument("--h0", type=float, default=5e-4)
    sp_.add_argument("--hmax", type=float, default=0.01)
    sp_.add_argument("--hmin", type=float, default=1e-6)
    sp_.add_argument("--depth", type=float, default=XC)
    sp_.add_argument("--alpha-stop", type=float, default=12.0)
    sp_.add_argument("--max-stars", type=int, default=10 ** 9)
    sp_.add_argument("--max-seconds", type=float, default=1e12)
    sp_.add_argument("--leak-max-2i", type=float, default=math.inf)
    sp_.add_argument("--mutate", default=None)
    sp_.set_defaults(fn=cmd_follow)
    sp_ = sub.add_parser("check")
    sp_.add_argument("rows")
    sp_.add_argument("--stored", default=os.path.join(RAW10, "follow.jsonl"))
    sp_.add_argument("--mutate", default=None)
    sp_.set_defaults(fn=cmd_check)
    args = ap.parse_args()
    sys.exit(args.fn(args))


if __name__ == "__main__":
    main()
