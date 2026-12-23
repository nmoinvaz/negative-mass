#!/usr/bin/env python3
"""Time evolution of #223's sourced black bounce S (#237): #217's double-null kernel with the magnetic NED term added, the scheme's own
static solution plus a small pulse, and the complex growth rate of the gauge-invariant Y by a matrix pencil. Design: bounce_evolve.md.

    bounce_evolve.py check [--only=D1,D2,K1,K2,K3,S1,Q1,P1] [--mutate=NAME]
    bounce_evolve.py pilot --out=DIR
    bounce_evolve.py analyze --raw=DIR [--only=E1,L1,L2,R1] [--mutate=NAME]    runs what DIR does not hold yet, then judges

Units b = 1, 8 pi G = 1, D = 4, eps = -1. t = (x+ + x-)/sqrt2 is the Killing time of the static member (e^{-f} = A).
Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import math
import os
import sys
import time

import numba as nb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import dn                      # noqa: E402
import evolve as ev            # noqa: E402
import evolve_potential as ep  # noqa: E402

SQ2 = math.sqrt(2.0)
MUT = None
M_S = 0.3
TARGET = (0.3984, 0.3872)                                  # #223 Sec. 7, frozen
KERNEL_MUTATIONS = ("k_lambda", "vnorm", "ned_off", "ned_scale", "ned_half", "full_field", "pert_shift")     # these change the runs themselves
W_ELLIS = 1.18197
CASES = dict(S=dict(m=M_S, X=38.0, Ap=1e-11, H=(0.02, 0.01, 0.005), windows=((12, 46), (12, 40), (18, 46), (14, 44))),
             ellis=dict(m=0.0, X=20.0, Ap=1e-12, H=(0.01, 0.005), windows=((8, 18), (6, 16), (8, 16), (10, 18))))
ORDERS = (4, 6, 8)
PRIMARY_M = 6
OBS = (0.0, -3.0, 3.0)                                     # tortoise positions of the static observers, the throat first
PULSE = dict(xc=3.0, w=0.5)
DT = 0.1


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# the static member: A = 1 - 2m/R, R = sqrt(rho^2 + 1), phi = sqrt2 arctan rho (m = 0 is Ellis)
# --------------------------------------------------------------------------------------------------------------------
class SV:
    rh = None                                              # no horizon for m < 1/2

    def __init__(self, m):
        if not 0.0 <= m < 0.5:
            raise ValueError("this code is for the two-way wormhole, 0 <= m < 1/2")
        self.m = m

    def R(self, rho):
        return np.sqrt(np.asarray(rho) ** 2 + 1.0)

    def A(self, rho):
        return 1.0 - 2.0 * self.m / self.R(rho)

    def Ap(self, rho):
        return 2.0 * self.m * np.asarray(rho) / self.R(rho) ** 3

    def phi(self, rho):
        return SQ2 * np.arctan(rho)


# --------------------------------------------------------------------------------------------------------------------
# kernel: #217's right-hand side with a second potential and the NED term
# --------------------------------------------------------------------------------------------------------------------
# par[0:12] as evolve.params; par[12] 0: the potential of [BF06], 1: V = par[13] cos^5(par[14] phi); par[15] = Lambda r^5,
# par[16] = (Lambda + r Lambda'/2) r^5
def params_bf(mem):
    par = np.zeros(17)
    par[:12] = ev.params(mem)
    if mut("k_lambda"):
        par[15] = 1e-12
        par[16] = 1e-12
    return par


def params_sv(mem):
    par = np.zeros(17)
    par[:5] = dn.kernel_params(2, [-1.0])
    m = mem.m
    par[5] = 1.0 if m != 0.0 else 0.0
    par[8], par[9], par[10], par[11] = 1.0, 0.5, 1.0, 1.0
    par[12] = 1.0
    par[13] = 4.0 * m / 5.0
    par[14] = 1.0 if mut("vnorm") else 1.0 / SQ2
    lam, lamT = 6.0 * m / 5.0, -9.0 * m / 5.0
    if mut("ned_off"):
        lam = lamT = 0.0
    if mut("ned_scale"):
        lam, lamT = 1.01 * lam, 1.01 * lamT
    if mut("ned_half"):
        lamT = lam
    par[15], par[16] = lam, lamT
    return par


@nb.njit(cache=False)
def _F(c, up, um, par, eps, g):
    n, th, sc, pms = par[0], par[1], par[2], par[3]
    nf = c.shape[0]
    emf = math.exp(-c[1])
    rpm = -th * (up[0] * um[0] + 0.5 * emf) / c[0]
    hasV = par[5] != 0.0
    Vv = Vp = 0.0
    if hasV:
        if par[12] == 0.0:
            Vv, Vp = ep.pot(c[2], par[6], par[7])
        else:
            co = math.cos(par[14] * c[2])
            co4 = co * co * co * co
            Vv = par[13] * co4 * co
            Vp = -5.0 * par[13] * par[14] * co4 * math.sin(par[14] * c[2])
        rpm += par[8] * par[9] * Vv * c[0] * emf
    ned = par[15] != 0.0
    if ned:
        r5 = c[0] * c[0] * c[0] * c[0] * c[0]
        rpm += 0.5 * (par[15] / r5) * c[0] * emf
    spm = 0.0
    for k in range(nf - 2):
        spm += eps[k] * up[2 + k] * um[2 + k]
    g[0] = rpm
    g1 = (n / c[0]) * rpm + pms * spm
    if hasV:
        g1 -= par[11] * Vv * emf
    if ned:
        g1 -= (par[16] / r5) * emf
    g[1] = g1
    kk = -sc / (2.0 * c[0])
    for k in range(2, nf):
        g[k] = kk * (up[0] * um[k] + um[0] * up[k])
    if hasV:
        g[2] -= par[10] * 0.5 * eps[0] * emf * Vp


@nb.njit(cache=False)
def row_step(old, new, dead_old, dead_new, hp, hm, par, eps, rcut, fcut, excise):
    """evolve.row_step, calling the kernel above."""
    nf, n1 = old.shape
    hh = hp * hm
    ncorr = int(par[4])
    c = np.empty(nf)
    up = np.empty(nf)
    um = np.empty(nf)
    nh = np.empty(nf)
    g = np.empty(nf)
    for i in range(n1 - 1):
        if dead_old[i] or dead_old[i + 1] or dead_new[i]:
            dead_new[i + 1] = 1
            for q in range(nf):
                new[q, i + 1] = old[q, i + 1]
            continue
        for q in range(nf):
            S = old[q, i]
            E = old[q, i + 1]
            W = new[q, i]
            c[q] = 0.5 * (E + W)
            up[q] = (E - S) / hp
            um[q] = (W - S) / hm
        _F(c, up, um, par, eps, g)
        for q in range(nf):
            nh[q] = old[q, i + 1] + new[q, i] - old[q, i] + hh * g[q]
        for _ in range(ncorr):
            for q in range(nf):
                S = old[q, i]
                E = old[q, i + 1]
                W = new[q, i]
                c[q] = 0.25 * (S + E + W + nh[q])
                up[q] = (E + nh[q] - S - W) / (2 * hp)
                um[q] = (W + nh[q] - S - E) / (2 * hm)
            _F(c, up, um, par, eps, g)
            for q in range(nf):
                nh[q] = old[q, i + 1] + new[q, i] - old[q, i] + hh * g[q]
        bad = False
        for q in range(nf):
            if not (nh[q] == nh[q]) or abs(nh[q]) > 1e300:
                bad = True
        if excise and (bad or nh[0] < rcut or math.exp(-nh[1]) > fcut):
            dead_new[i + 1] = 1
            for q in range(nf):
                new[q, i + 1] = old[q, i + 1]
        else:
            dead_new[i + 1] = 0
            for q in range(nf):
                new[q, i + 1] = nh[q]


def F_np(c, up, um, par, eps):
    """the numpy reference of _F for the second potential (arrays (nf, L)). The terms are grouped as in _F: with another grouping the two differ by 1 ulp
    per cell, which the unstable solution grows to 2.5e-12 on K2's grid."""
    n, th, sc, pms = par[0], par[1], par[2], par[3]
    r, emf = c[0], np.exp(-c[1])
    rpm = -th * (up[0] * um[0] + 0.5 * emf) / r
    co = np.cos(par[14] * c[2])
    co4 = co * co * co * co
    V = par[13] * co4 * co
    Vp = -5.0 * par[13] * par[14] * co4 * np.sin(par[14] * c[2])
    rpm += par[8] * par[9] * V * r * emf
    r5 = r * r * r * r * r
    rpm += 0.5 * (par[15] / r5) * r * emf
    g = np.empty_like(c)
    g[0] = rpm
    g[1] = (n / r) * rpm + pms * (eps[0] * up[2] * um[2]) - par[11] * V * emf - (par[16] / r5) * emf
    g[2] = -sc / (2.0 * r) * (up[0] * um[2] + um[0] * up[2]) - par[10] * 0.5 * eps[0] * emf * Vp
    return g


def rows_iter(Sp, Sm, h, par, rcut=0.05, fcut=25.0):
    """evolve.rows_iter on arrays: after row j yields (j, old, new, dold, dnew)."""
    N = Sp.shape[1] - 1
    eps = np.array([-1.0])
    old = np.ascontiguousarray(Sp.copy())
    new = np.empty_like(old)
    dold = np.zeros(N + 1, np.uint8)
    dnew = np.zeros(N + 1, np.uint8)
    for j in range(N):
        new[:, 0] = Sm[:, j + 1]
        dnew[0] = 0
        row_step(old, new, dold, dnew, h, h, par, eps, rcut, fcut, 1)
        yield j, old, new, dold, dnew
        old, new = new, old
        dold, dnew = dnew, dold


def run_grid(Sp, Sm, h, par, kernel="numba"):
    N = Sp.shape[1] - 1
    G = np.empty((3, N + 1, N + 1))
    dead = np.zeros((N + 1, N + 1), np.uint8)
    G[:, :, 0] = Sp
    G[:, 0, :] = Sm
    if kernel == "numba":
        for j, old, new, dold, dnew in rows_iter(Sp, Sm, h, par):
            G[:, :, j + 1] = new
            dead[:, j + 1] = dnew
        return G, dead
    eps = np.array([-1.0])
    spert = 1.0 + 1e-8 if mut("numpy_pert") else 1.0
    for k in range(0, 2 * N - 1):
        lo, hi = max(1, k + 2 - N), min(N, k + 1)
        if hi < lo:
            continue
        I = np.arange(lo, hi + 1)
        J = k + 2 - I
        S = G[:, I - 1, J - 1] * spert
        E = G[:, I, J - 1]
        W = G[:, I - 1, J]
        out = E + W - S + h * h * F_np(0.5 * (E + W), (E - S) / h, (W - S) / h, par, eps)
        for _ in range(int(par[4])):
            out = E + W - S + h * h * F_np(0.25 * (S + E + W + out), (E + out - S - W) / (2 * h), (W + out - S - E) / (2 * h), par, eps)
        G[:, I, J] = out
    return G, dead


# --------------------------------------------------------------------------------------------------------------------
# the same scheme for the departure v = u - U from the static solution U_(i-j): the source is g(U + v) - g(U), so rounding is relative to v
# (amendment of 2026-12-23 in the note). v = 0 stays 0 exactly.
# --------------------------------------------------------------------------------------------------------------------
@nb.njit(cache=False)
def static_stages(U, h, par, eps):
    """per static index m = k + N: the predictor's source, the predicted corner and the corrector's source of the static solution"""
    nf, n1 = U.shape
    g0p, Np, g0c = np.zeros((nf, n1)), np.zeros((nf, n1)), np.zeros((nf, n1))
    c, up, um, g = np.empty(nf), np.empty(nf), np.empty(nf), np.empty(nf)
    hh = h * h
    for m in range(1, n1 - 1):
        for q in range(nf):
            S, E, W = U[q, m], U[q, m + 1], U[q, m - 1]
            c[q] = 0.5 * (E + W)
            up[q] = (E - S) / h
            um[q] = (W - S) / h
        _F(c, up, um, par, eps, g)
        for q in range(nf):
            g0p[q, m] = g[q]
            Np[q, m] = U[q, m + 1] + U[q, m - 1] - U[q, m] + hh * g[q]
        for q in range(nf):
            S, E, W = U[q, m], U[q, m + 1], U[q, m - 1]
            c[q] = 0.25 * (S + E + W + Np[q, m])
            up[q] = (E + Np[q, m] - S - W) / (2 * h)
            um[q] = (W + Np[q, m] - S - E) / (2 * h)
        _F(c, up, um, par, eps, g)
        for q in range(nf):
            g0c[q, m] = g[q]
    return g0p, Np, g0c


@nb.njit(cache=False)
def row_departure(old, new, j, U, g0p, Np, g0c, h, par, eps):
    """fills new[:, 1:] (row j + 1 of v) from old (row j) and new[:, 0]"""
    nf, n1 = old.shape
    N = n1 - 1
    hh = h * h
    c, up, um, g, vp = np.empty(nf), np.empty(nf), np.empty(nf), np.empty(nf), np.empty(nf)
    for i in range(N):
        m = i - j + N
        for q in range(nf):
            S, E, W = U[q, m], U[q, m + 1], U[q, m - 1]
            vS, vE, vW = old[q, i], old[q, i + 1], new[q, i]
            c[q] = 0.5 * (E + W) + 0.5 * (vE + vW)
            up[q] = (E - S) / h + (vE - vS) / h
            um[q] = (W - S) / h + (vW - vS) / h
        _F(c, up, um, par, eps, g)
        for q in range(nf):
            vp[q] = old[q, i + 1] + new[q, i] - old[q, i] + hh * (g[q] - g0p[q, m])
        for q in range(nf):
            S, E, W = U[q, m], U[q, m + 1], U[q, m - 1]
            vS, vE, vW = old[q, i], old[q, i + 1], new[q, i]
            c[q] = 0.25 * (S + E + W + Np[q, m]) + 0.25 * (vS + vE + vW + vp[q])
            up[q] = (E + Np[q, m] - S - W) / (2 * h) + (vE + vp[q] - vS - vW) / (2 * h)
            um[q] = (W + Np[q, m] - S - E) / (2 * h) + (vW + vp[q] - vS - vE) / (2 * h)
        _F(c, up, um, par, eps, g)
        for q in range(nf):
            new[q, i + 1] = old[q, i + 1] + new[q, i] - old[q, i] + hh * (g[q] - g0c[q, m])


def rows_departure(vp, vm, U, h, par):
    """after the update of row j yields (j, old, new) of v; vp on x- = 0, vm on x+ = 0"""
    if par[4] != 1.0:
        raise ValueError("written for one corrector")
    N = vp.shape[1] - 1
    eps = np.array([-1.0])
    if mut("pert_shift"):
        U = np.roll(U, -1, axis=1)
    U = np.ascontiguousarray(U)
    g0p, Np, g0c = static_stages(U, h, par, eps)
    old = np.ascontiguousarray(vp.copy())
    new = np.empty_like(old)
    for j in range(N):
        new[:, 0] = vm[:, j + 1]
        row_departure(old, new, j, U, g0p, Np, g0c, h, par, eps)
        yield j, old, new
        old, new = new, old


# --------------------------------------------------------------------------------------------------------------------
# data: the exact member on the two rays, the scheme's own static solution, the pulse
# --------------------------------------------------------------------------------------------------------------------
def exact_static(mem, ks, h):
    rho, A, f = ev.tortoise_rho(mem, 0.0, ks * h / SQ2)
    return np.array([mem.R(rho), f, mem.phi(rho)]), rho


def step(S, E, W, h, par):
    """the fourth corner from S, E, W, through the kernel's own arithmetic"""
    old = np.ascontiguousarray(np.array([S, E]).T)
    new = np.ascontiguousarray(np.array([W, W]).T)
    d0, d1 = np.zeros(2, np.uint8), np.zeros(2, np.uint8)
    row_step(old, new, d0, d1, h, h, par, np.array([-1.0]), 0.05, 25.0, 0)
    return new[:, 1].copy()


def solve_corner(guess, residual, gain):
    """fixed-point iteration x <- x - residual(x)/gain (the Jacobian is gain + O(h)) until the residual stops falling"""
    x, F = guess, residual(guess)
    for _ in range(60):
        y = x - F / gain
        G = residual(y)
        if not np.max(np.abs(G)) < np.max(np.abs(F)):
            break
        x, F = y, G
    return x, float(np.max(np.abs(F)))


def discrete_static(mem, N, h, par):
    """U[:, k + N], k = -N..N: node values depending on i - j alone that the step reproduces, mirror symmetric about the throat (U_-k = r, f, -phi of U_k).
    U_0 and phi_1 are the exact values; r_1, f_1 solve the two equations at k = 0. Returns U and the largest residual."""
    ex, _ = exact_static(mem, np.arange(0, 2), h)
    U = np.empty((3, N + 1))
    U[:, 0] = ex[:, 0]
    U[:, 0][2] = 0.0
    mirror = np.array([1.0, 1.0, -1.0])

    def res0(v):
        u1 = np.array([v[0], v[1], ex[2, 1]])
        return step(U[:, 0], u1, mirror * u1, h, par)[:2] - U[:2, 0]
    v, worst = solve_corner(ex[:2, 1].copy(), res0, 2.0)
    U[:, 1] = v[0], v[1], ex[2, 1]
    for k in range(1, N):
        S, W = U[:, k].copy(), U[:, k - 1].copy()
        U[:, k + 1], r = solve_corner(2 * S - W, lambda E: step(S, E, W, h, par) - S, 1.0)
        worst = max(worst, r)
    return np.concatenate([(mirror[:, None] * U[:, 1:])[:, ::-1], U], axis=1), worst


def pulse_deviation(mem, N, h, Ap):
    """the change (dr, df = 0, dphi) on the ray x- = 0: dphi = Ap (g(x+) - g(0)), dr from the constraint (RK4 on the deviation, as evolve.member_rays)"""
    s = np.arange(N + 1) * h
    g = lambda ss: np.exp(-((ss - PULSE["xc"]) / PULSE["w"]) ** 2)
    g0 = float(g(0.0))

    def coeffs(ss):
        rho, A, _ = ev.tortoise_rho(mem, 0.0, ss / SQ2)
        R = mem.R(rho)
        ph0s = (SQ2 / (rho * rho + 1.0)) * A / SQ2
        ps = ph0s + Ap * (-2.0 * (ss - PULSE["xc"]) / PULSE["w"] ** 2) * g(ss)
        return 0.5 * R * (ps - ph0s) * (ps + ph0s), 0.5 * ps ** 2, -mem.Ap(rho) / SQ2
    S0, Q0, fn = coeffs(s)
    Sh, Qh, fh = coeffs(s[:-1] + 0.5 * h)
    out = np.zeros((3, N + 1))
    a = b = 0.0

    def dd(y0, y1, S, Q, fq):
        return y1, S + Q * y0 - fq * y1
    for i in range(N):
        k1 = dd(a, b, S0[i], Q0[i], fn[i])
        k2 = dd(a + 0.5 * h * k1[0], b + 0.5 * h * k1[1], Sh[i], Qh[i], fh[i])
        k3 = dd(a + 0.5 * h * k2[0], b + 0.5 * h * k2[1], Sh[i], Qh[i], fh[i])
        k4 = dd(a + h * k3[0], b + h * k3[1], S0[i + 1], Q0[i + 1], fn[i + 1])
        a, b = a + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), b + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        out[0, i + 1] = a
    out[2] = Ap * (g(s) - g0)
    return out


# --------------------------------------------------------------------------------------------------------------------
# one run: Y = dr - (rho R/sqrt2) dphi at the observers, d taken against the scheme's static solution
# --------------------------------------------------------------------------------------------------------------------
def evolve_series(case, h, Ap, base="disc", wall=None, ymax=None):
    mem = SV(CASES[case]["m"])
    N = int(round(CASES[case]["X"] / h))
    par = params_sv(mem)
    t0 = time.time()
    U, resid = discrete_static(mem, N, h, par)
    vp, vm = np.zeros((3, N + 1)), np.zeros((3, N + 1))
    if base == "exact":
        d = ev.member_rays(mem, 0.0, N, h)
        vp, vm = d.Sp - U[:, N:], d.Sm - U[:, N::-1]
    if Ap != 0.0:
        vp = vp + pulse_deviation(mem, N, h, Ap)
    full = mut("full_field")                               # evolve u itself and subtract U afterwards
    ks = [int(round(l * SQ2 / h)) for l in OBS]
    st = []
    for k in ks:
        c = 0.25 * (U[:, k - 1 + N] + 2 * U[:, k + N] + U[:, k + 1 + N]) if full else np.zeros(3)
        rho = float(ev.tortoise_rho(mem, 0.0, np.array([k * h / SQ2]))[0][0])
        st.append((k, c[0], c[2], rho * math.sqrt(rho * rho + 1.0) / SQ2))
    T = [np.full(N, np.nan) for _ in ks]
    Y = [np.full(N, np.nan) for _ in ks]
    if full:
        rows = ((j, old, new, dnew) for j, old, new, dold, dnew in rows_iter(U[:, N:] + vp, U[:, N::-1] + vm, h, par))
    else:
        rows = ((j, old, new, None) for j, old, new in rows_departure(vp, vm, U, h, par))
    dead = 0
    alive = [True] * len(ks)                               # a series ends where its cell is excised or stops being finite
    for j, old, new, dnew in rows:
        if full:
            dead += int(dnew.sum())
        for n, (k, rs, ps, q) in enumerate(st):
            i = j + k
            if alive[n] and 0 <= i < N:
                cr = 0.25 * (old[0, i] + old[0, i + 1] + new[0, i] + new[0, i + 1])
                cp = 0.25 * (old[2, i] + old[2, i + 1] + new[2, i] + new[2, i + 1])
                if (full and (dnew[i] or dnew[i + 1])) or not math.isfinite(cr + cp):
                    alive[n] = False
                    continue
                T[n][j] = (i + j + 1.0) * h / SQ2
                Y[n][j] = (cr - rs) - q * (cp - ps)
        if j % 200 == 0:
            if wall is not None and time.time() - t0 > wall:
                raise RuntimeError(f"stop condition: wall time over {wall} s at row {j} of {N}")
            if ymax is not None and np.nanmax(np.abs(np.nan_to_num(Y[0][:j + 1]))) > ymax:
                raise RuntimeError(f"stop condition: |Y| over {ymax} at the throat by row {j}")
    out = dict(h=h, Ap=Ap, N=N, resid=resid, dead=dead, wall=time.time() - t0)
    for n, l in enumerate(OBS):
        m = np.isfinite(T[n])
        out[f"t{n}"], out[f"Y{n}"] = T[n][m], Y[n][m]
    return out


def series(raw, case, h, Ap, base="disc", **kw):
    """the run from raw, made and stored if absent; mutated kernels are stored under their own name"""
    tag = f"{case}_h{h:g}_Ap{Ap:g}" + ("_exact" if base == "exact" else "") + (f"_{MUT}" if MUT in KERNEL_MUTATIONS else "")
    path = os.path.join(raw, tag + ".npz")
    if os.path.exists(path):
        return dict(np.load(path))
    out = evolve_series(case, h, Ap, base, **kw)
    np.savez_compressed(path + ".tmp.npz", **out)
    os.replace(path + ".tmp.npz", path)
    print(f"  ran {tag}: N = {out['N']}, {out['wall']:.1f} s, static residual {out['resid']:.1e}, dead cells {out['dead']}", flush=True)
    return out


# --------------------------------------------------------------------------------------------------------------------
# the extractor: matrix pencil on a window, with the exponential shift found from the data
# --------------------------------------------------------------------------------------------------------------------
def pencil_poles(y, M):
    L = len(y)
    P = L // 3
    H = np.lib.stride_tricks.sliding_window_view(y, P + 1)
    _, _, Vt = np.linalg.svd(H, full_matrices=False)
    V = Vt[:M].T
    z = np.linalg.eigvals(np.linalg.lstsq(V[:-1], V[1:], rcond=None)[0]).astype(complex)
    amp = np.linalg.lstsq(z[None, :] ** np.arange(L)[:, None], y.astype(complex), rcond=None)[0]
    return z, amp


def extract(t, Y, window, M):
    """(Re W, |Im W|, poles): W is the pole with the largest contribution at the window's end."""
    dt_row = t[1] - t[0]
    stride = max(1, int(round(DT / dt_row)))
    i0 = int(np.searchsorted(t, window[0]))
    sel = np.arange(i0, len(t), stride)
    sel = sel[t[sel] <= window[1]]
    if t[-1] < window[1] - dt_row or len(sel) < 4 * M:
        raise RuntimeError(f"the series ends at t = {t[-1]:.2f}, window {window}")
    ts, ys = t[sel], Y[sel]
    dt = (ts[1] - ts[0]) * (1.01 if mut("pencil_dt") else 1.0)
    sig = 0.0
    for _ in range(12):
        shifted = ys * np.exp(-sig * (ts - ts[0]))
        scale = np.max(np.abs(shifted))
        z, amp = pencil_poles(shifted / scale, M)
        lam = np.log(z) / dt + (0.0 if mut("pencil_noshift") else sig)
        size = np.abs(amp) * np.exp(lam.real * (ts[-1] - ts[0]))
        d = int(np.argmax(size))
        W = complex(lam[d].real, abs(lam[d].imag))
        if abs(W.real - sig) < 1e-6:
            break
        sig = W.real
    return W.real, W.imag, (lam, size / size[d])


def variants(t, Y, windows):
    out = {}
    for w in windows:
        for M in ORDERS:
            out[(w, M)] = extract(t, Y, w, M)[:2]
    return out


def spread(v):
    re = [a for a, _ in v.values()]
    im = [b for _, b in v.values()]
    return (min(re), max(re)), (min(im), max(im))


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
results = []
ONLY = None


def check(cid, text, ok, detail=""):
    results.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"\n       {detail}" if detail else ""), flush=True)


def want(cid):
    return ONLY is None or cid in ONLY


def ricci(g, X):
    import sympy as sp
    gi = g.inv()
    n = len(X)
    G = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2)
           for c in range(n)] for b in range(n)] for a in range(n)]

    def R(b, c):
        return sp.simplify(sum(sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c])
                               + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(n)) for a in range(n)))
    return R, gi


def check_D1():
    """the three evolution equations and the constraint from R_mn and the NED stress tensor on the double-null metric"""
    import sympy as sp
    u, v, th, az = sp.symbols("u v theta varphi")
    q, m = sp.symbols("q m", positive=True)
    X = [u, v, th, az]
    r, f, ph = [sp.Function(s)(u, v) for s in ("r", "f", "phi")]
    g = sp.zeros(4, 4)
    g[0, 1] = g[1, 0] = -sp.exp(-f)
    g[2, 2], g[3, 3] = r ** 2, r ** 2 * sp.sin(th) ** 2
    R, gi = ricci(g, X)
    Fs = sp.Symbol("Fs", positive=True)
    Lf = sp.Function("Lf")
    Fl = sp.zeros(4, 4)
    Fl[2, 3], Fl[3, 2] = q * sp.sin(th), -q * sp.sin(th)
    Fmix = Fl * gi                                                     # F_m^s
    Fin = sp.simplify(sum(Fl[a, b] * (gi * Fl * gi)[a, b] for a in range(4) for b in range(4)))
    LF = sp.diff(Lf(Fs), Fs).subs(Fs, Fin)
    T = sp.Matrix(4, 4, lambda a, b: 2 * LF * sum(Fl[a, s] * Fmix[b, s] for s in range(4)) - g[a, b] * Lf(Fin) / 2)
    trT = sum(gi[a, b] * T[a, b] for a in range(4) for b in range(4))
    S = {(a, b): T[a, b] - g[a, b] * trT / 2 for a, b in ((0, 0), (0, 1), (2, 2))}
    rr = sp.Symbol("rr", positive=True)
    Lam = Lf(2 * q ** 2 / rr ** 4) / 2
    S2 = Lam + rr * sp.diff(Lam, rr) / 2

    def on_r(e):
        return e.subs(rr, r).doit()
    struct = [sp.simplify(S[(0, 0)]), sp.simplify((S[(0, 1)] - on_r(S2) * g[0, 1]).doit()), sp.simplify((S[(2, 2)] - on_r(Lam) * g[2, 2]).doit())]
    kappa = sp.Rational(12, 5) * m / (2 * q ** 2) ** sp.Rational(5, 4)
    L54 = kappa * (2 * q ** 2 / rr ** 4) ** sp.Rational(5, 4)
    struct.append(sp.simplify(L54 / 2 - sp.Rational(6, 5) * m / rr ** 5))
    struct.append(sp.simplify(L54 / 2 + rr * sp.diff(L54 / 2, rr) / 2 + sp.Rational(9, 5) * m / rr ** 5))
    check("D1a", "L(F) with F_thph = q sin(th) on the double-null metric: S_uu = 0, S_uv = (Lam + r Lam'/2) g_uv, S_thth = Lam g_thth, Lam = L/2; "
          "L = 12m/(5r^5) gives 6m/(5r^5) and -9m/(5r^5)", all(x == 0 for x in struct), f"residuals {struct}")

    # field equations with V, Lam, S2 as symbols, solved for the mixed derivatives
    V, L1, L2 = sp.symbols("V Lambda S2")
    eps = -1
    Euv = R(0, 1) - eps * sp.diff(ph, u) * sp.diff(ph, v) - (V + L2) * g[0, 1]
    Eth = R(2, 2) - (V + L1) * g[2, 2]
    Euu = R(0, 0) - eps * sp.diff(ph, u) ** 2
    ruv = sp.solve(Eth, sp.diff(r, u, v))[0]
    dV = sp.Symbol("dV")
    sq = sp.exp(-f) * r ** 2 * sp.sin(th)
    box = sum(sp.diff(sq * gi[a, b] * sp.diff(ph, X[b]), X[a]) for a in range(4) for b in range(4)) / sq
    phuv = sp.solve(sp.simplify(eps * box - dV), sp.diff(ph, u, v))[0]
    fuv = sp.solve(Euv.subs(sp.diff(r, u, v), ruv), sp.diff(f, u, v))[0]
    con = sp.simplify(Euu + (2 / r) * (sp.diff(r, u, 2) + sp.diff(f, u) * sp.diff(r, u) + r / 2 * eps * sp.diff(ph, u) ** 2))
    check("D1b", "R_uu - eps phi_u^2 = -(2/r) (r_uu + f_u r_u + (r/2) eps phi_u^2): the constraint has neither V nor Lambda", con == 0, f"residual {con}")

    sy = sp.symbols("r0 f0 phi0 rp rm pp pm")
    rep = [(sp.diff(r, u), sy[3]), (sp.diff(r, v), sy[4]), (sp.diff(ph, u), sy[5]), (sp.diff(ph, v), sy[6]), (r, sy[0]), (f, sy[1]), (ph, sy[2])]
    r0, f0, p0, rp, rm, pp, pm = sy
    Vm = sp.Rational(4, 5) * m * sp.cos(p0 / sp.sqrt(2)) ** 5
    sub = {V: Vm, L1: sp.Rational(6, 5) * m / r0 ** 5, L2: -sp.Rational(9, 5) * m / r0 ** 5}
    exprs = [ruv.subs(rep).subs(sub), fuv.subs(rep).subs(sub), phuv.subs(dV, sp.diff(Vm, p0)).subs(rep)]
    fn = sp.lambdify((r0, f0, p0, rp, rm, pp, pm, m), exprs, "numpy")
    rng = np.random.default_rng(237)
    worst = 0.0
    for mm in (0.05, 0.3, 0.45):
        par = params_sv(SV(mm))
        for _ in range(40):
            st = [rng.uniform(0.6, 3), rng.uniform(-0.5, 2), rng.uniform(-2.2, 2.2), *rng.normal(size=4)]
            out = np.empty(3)
            _F(np.array(st[:3]), np.array([st[3], 0.0, st[5]]), np.array([st[4], 0.0, st[6]]), par, np.array([-1.0]), out)
            ref = np.array(fn(*st, mm), float)
            worst = max(worst, float(np.max(np.abs(out - ref) / (1.0 + np.abs(ref)))))
    check("D1c", "the kernel's right-hand side equals r_uv, f_uv solved from the Ricci tensor and phi_uv from eps box phi = V' at 120 random states, "
          "m = 0.05, 0.3, 0.45", worst <= 1e-13, f"max relative difference {worst:.1e}, tolerance 1e-13")


def check_D2():
    """S in Killing coordinates satisfies #223's equations with phi = sqrt2 arctan x"""
    import sympy as sp
    t, x, th, az = sp.symbols("t x theta varphi")
    m = sp.Symbol("m", positive=True)
    Rr = sp.sqrt(x ** 2 + 1)
    A = 1 - 2 * m / Rr
    g = sp.diag(-A, 1 / A, Rr ** 2, Rr ** 2 * sp.sin(th) ** 2)
    R, gi = ricci(g, [t, x, th, az])
    phi = sp.sqrt(2) * sp.atan(x)
    p = sp.Symbol("p")
    scale = 1 if mut("vnorm") else 1 / sp.sqrt(2)
    V = sp.Rational(4, 5) * m * sp.cos(scale * p) ** 5
    Vx = V.subs(p, phi)
    St, Sth = -sp.Rational(9, 5) * m / Rr ** 5, sp.Rational(6, 5) * m / Rr ** 5
    eps = -1
    res = []
    for a, S in ((0, St), (1, St), (2, Sth)):
        dphi = sp.diff(phi, x) if a == 1 else 0
        res.append(sp.simplify(R(a, a) - eps * dphi ** 2 - (Vx + S) * g[a, a]))
    sq = Rr ** 2 * sp.sin(th)
    box = sp.diff(sq * gi[1, 1] * sp.diff(phi, x), x) / sq
    res.append(sp.simplify(eps * box - sp.diff(V, p).subs(p, phi)))
    ok = all(sp.simplify(e.rewrite(sp.sqrt)) == 0 for e in res)
    check("D2", "S (A = 1 - 2m/R, phi = sqrt2 arctan x, V = (4m/5) cos^5(phi/sqrt2), Lambda = 6m/(5R^5)) solves the tt, xx, theta and scalar equations",
          ok, "residuals " + ", ".join(str(sp.simplify(e.rewrite(sp.sqrt))) for e in res))


def check_K1():
    worst, notes, same = 0.0, [], True
    cases = []
    for c, rc in ((-0.3, 0.0), (-1.5, 1.0), (-1.0, 1.0)):
        mem = ep.Member(c)
        cases.append((f"c = {c}, pulse", mem, ev.member_rays(mem, rc, 250, 0.04, pulse=dict(A=0.02, xc=3.0, w=0.5, ray="+"))))
    cases.append(("c = -0.3 on a collapsing pulse", ep.Member(-0.3), dn.ellis_rays(2, 400, 0.04, pulses=[dict(field=0, ray="+", A=-0.05, xc=3.0, w=0.5)])))
    for name, mem, d in cases:
        Ga, da = ev.run_grid(d, ev.params(mem))
        Gb, db = run_grid(d.Sp, d.Sm, d.h, params_bf(mem))
        diff = float(np.max(np.abs(Ga - Gb)))
        eq = np.array_equal(Ga, Gb) and np.array_equal(da, db)
        worst, same = max(worst, diff), same and eq
        notes.append(f"{name}: max |dG| {diff:.1e}, {int(da.sum())} dead cells" + ("" if eq else " DIFFER"))
    check("K1", "the new kernel with Lambda = 0 and #217's potential gives evolve.py's kernel bit for bit", same and worst == 0.0, "; ".join(notes))


def check_K2():
    mem = SV(M_S)
    N, h = 250, 0.04
    d = ev.member_rays(mem, 0.0, N, h, pulse=dict(A=0.02, xc=3.0, w=0.5, ray="+"))
    par = params_sv(mem)
    Ga, da = run_grid(d.Sp, d.Sm, h, par)
    Gb, _ = run_grid(d.Sp, d.Sm, h, par, kernel="numpy")
    diff = float(np.max(np.abs(Ga - Gb)))
    check("K2", "numba and numpy agree on S with a pulse (N = 250, h = 0.04)", diff <= 1e-12 and not da.any(), f"max |dG| {diff:.1e}, tolerance 1e-12, dead cells {int(da.sum())}")


def check_K3():
    mem = SV(M_S)
    h = 0.02
    N = int(round(15.0 / h))
    par = params_sv(mem)
    U, _ = discrete_static(mem, N, h, par)
    vp = pulse_deviation(mem, N, h, 1e-5)
    vm = np.zeros((3, N + 1))
    G, dead = run_grid(U[:, N:] + vp, U[:, N::-1] + vm, h, par)
    V = np.empty((3, N + 1, N + 1))
    V[:, :, 0], V[:, 0, :] = vp, vm
    for j, old, new in rows_departure(vp, vm, U, h, par):
        V[:, :, j + 1] = new
    kk = np.arange(N + 1)[:, None] - np.arange(N + 1)[None, :] + N
    diff = float(np.max(np.abs(U[:, kk] + V - G)))
    size = float(np.abs(V).max())
    check("K3", "the departure form equals the full-field kernel (S, h = 0.02, X = 15, A_p = 1e-5, every node)", diff <= 1e-8 and size >= 1e-4 and not dead.any(),
          f"max |U + v - u| {diff:.1e} (tolerance 1e-8), max |v| {size:.1e} (at least 1e-4), dead cells {int(dead.sum())}")


def order_text(hs, errs):
    o = [math.log(errs[i] / errs[i + 1]) / math.log(hs[i] / hs[i + 1]) for i in range(len(hs) - 1)]
    return o, "errors " + ", ".join(f"{e:.3e}" for e in errs) + "; orders " + ", ".join(f"{x:.3f}" for x in o)


def static_error(mem, X, h, tmax):
    N = int(round(X / h))
    d = ev.member_rays(mem, 0.0, N, h)
    ex, _ = exact_static(mem, np.arange(-N, N + 1), h)
    i = np.arange(N + 1)
    worst = np.zeros(3)
    for j, old, new, dold, dnew in rows_iter(d.Sp, d.Sm, h, params_sv(mem)):
        m = (i + j + 1) * h / SQ2 <= tmax
        if not m.any():
            break
        err = np.abs(new[:, m] - ex[:, i[m] - (j + 1) + N])
        worst = np.maximum(worst, err.max(axis=1) if not dnew[m].any() else np.inf)
    return worst


def check_S1():
    hs = (0.04, 0.02, 0.01, 0.005)
    errs = [static_error(SV(M_S), 15.0, h, 10.0) for h in hs]
    o, text = order_text(hs, [float(e.max()) for e in errs])
    parts = "; ".join(f"h = {h}: r {e[0]:.2e}, f {e[1]:.2e}, phi {e[2]:.2e}" for h, e in zip(hs, errs))
    check("S1", "the exact member S (m = 0.3) stays static over t <= 10 to the truncation error, converging at second order",
          all(1.75 <= x <= 2.25 for x in o), f"{text}. {parts}" + ("  (inf: cells excised inside the window)" if any(np.isinf(e).any() for e in errs) else ""))


def check_Q1():
    mem = SV(M_S)
    hs = (0.02, 0.01, 0.005)
    errs, resid = [], []
    for h in hs:
        N = int(round(10.0 * SQ2 / h))
        U, r = discrete_static(mem, N, h, params_sv(mem))
        ex, _ = exact_static(mem, np.arange(-N, N + 1), h)
        errs.append(float(np.abs(U - ex).max()))
        resid.append(r)
    o, text = order_text(hs, errs)
    check("Q1", "the scheme's static solution converges to the exact member over |l| <= 10 at second order",
          all(1.75 <= x <= 2.25 for x in o) and max(resid) <= 1e-13, f"{text}; largest step residual {max(resid):.1e}")


# planted signals for the extractor: the run's own time grid (h = 0.01 at the throat) and windows
def planted(seed, kind, window):
    h = 0.01
    t = (2 * np.arange(int(round(38.0 / h))) + 1) * h / SQ2
    s = t - window[0]
    rng = np.random.default_rng(seed)
    if kind == "real":
        rho = W_ELLIS
        y = np.exp(rho * s) + np.exp(-0.3 * s) + 0.1
        return t, y + 1e-3 * np.exp(rho * s) * rng.standard_normal(len(t)), (rho, 0.0)
    rho, om = kind
    y = np.exp(rho * s) * np.cos(om * t + 0.7) + 0.1 * np.exp(0.25 * s) + np.exp(-0.3 * s) + 0.1
    return t, y + 1e-3 * np.exp(rho * s) * rng.standard_normal(len(t)), (rho, om)


def check_P1():
    ok, notes = True, []
    for name, kind, windows in (("pair (0.3984, 0.3872)", (0.3984, 0.3872), CASES["S"]["windows"]), ("pair (0.30, 0.45)", (0.30, 0.45), CASES["S"]["windows"]),
                                (f"real {W_ELLIS}", "real", CASES["ellis"]["windows"])):
        worst_re, worst_im, over = {}, {}, 0
        for w in windows:
            for M in ORDERS:
                for seed in range(1, 21):
                    t, y, truth = planted(seed, kind, w)
                    keep = (t >= w[0] - 0.1) & (t <= w[1] + 0.1)
                    a, b, _ = extract(t[keep], y[keep], w, M)
                    worst_re[M] = max(worst_re.get(M, 0.0), abs(a - truth[0]))
                    worst_im[M] = max(worst_im.get(M, 0.0), abs(b - truth[1]))
                    over += abs(a - truth[0]) > 1e-3
        if kind == "real":
            ok &= max(worst_im.values()) <= 1e-3
            notes.append(f"{name}: |Im W| " + ", ".join(f"M = {M} {v:.1e}" for M, v in worst_im.items())
                         + "; its Re W (not part of the rule) " + ", ".join(f"M = {M} {v:.1e}" for M, v in worst_re.items()) + f", over 1e-3 in {over} of 240 fits")
        else:
            both = {M: max(worst_re[M], worst_im[M]) for M in worst_re}
            ok &= max(both.values()) <= 1e-3
            notes.append(f"{name}: " + ", ".join(f"M = {M} {v:.1e}" for M, v in both.items()))
    check("P1", "planted signals (20 seeds, every window and order): each pair comes back within 1e-3 in both parts, the real-only signal with |Im W| <= 1e-3",
          ok, "; ".join(notes))


CHECKS = dict(D1=check_D1, D2=check_D2, K1=check_K1, K2=check_K2, K3=check_K3, S1=check_S1, Q1=check_Q1, P1=check_P1)


# --------------------------------------------------------------------------------------------------------------------
# the runs of record
# --------------------------------------------------------------------------------------------------------------------
def throat(raw, case, h, Ap=None, base="disc"):
    s = series(raw, case, h, CASES[case]["Ap"] if Ap is None else Ap, base)
    t = s["t0"] * (SQ2 if mut("time_unit") else 1.0)
    return t, s["Y0"], s


def primary(v, case):
    return v[(CASES[case]["windows"][0], PRIMARY_M)]


def table(case, h, v):
    (r0, r1), (i0, i1) = spread(v)
    a, b = primary(v, case)
    print(f"  | {h:g} | {a:.6f} | {r0:.6f} .. {r1:.6f} | {b:.6f} | {i0:.6f} .. {i1:.6f} |")


def check_E1(raw):
    ok, rows = True, []
    for h in CASES["ellis"]["H"]:
        t, Y, _ = throat(raw, "ellis", h)
        v = variants(t, Y, CASES["ellis"]["windows"])
        rows.append((h, v))
        ok &= all(abs(a - W_ELLIS) <= 1e-2 and abs(b) < 1e-2 for a, b in v.values())
    print("Ellis (m = 0): W at the throat\n  | h | Re W | over variants | Im W | over variants |\n  |---|---|---|---|---|")
    for h, v in rows:
        table("ellis", h, v)
    worst = max(abs(a - W_ELLIS) for _, v in rows for a, _ in v.values())
    worst_i = max(b for _, v in rows for _, b in v.values())
    check("E1", f"Ellis: every variant has |Re W - {W_ELLIS}| <= 1e-2 and |Im W| < 1e-2", ok, f"largest |Re W - {W_ELLIS}| {worst:.1e}, largest |Im W| {worst_i:.1e}")


def reaches(t, window):
    return len(t) > 0 and t[-1] >= window[1] - DT


def peak(t, Y, window, rho=0.0):
    """max |Y| e^(-rho t) over the window, inf when the series stops before the window's end"""
    if not reaches(t, window):
        return math.inf
    m = (t >= window[0]) & (t <= window[1])
    return float(np.max(np.abs(Y[m]) * np.exp(-rho * t[m])))


def check_L1(raw):
    peaks = []
    for case in ("S", "ellis"):
        for h in CASES[case]["H"]:
            t, Y, _ = throat(raw, case, h, Ap=1e-6 if mut("amp_big") and case == "S" else None)
            for w in CASES[case]["windows"]:
                peaks.append((peak(t, Y, w), case, h, w))
    top = max(peaks)
    Ap = 1e-6 if mut("amp_big") else CASES["S"]["Ap"]
    try:
        W = []
        for A in (Ap, 10 * Ap):
            t, Y, _ = throat(raw, "S", 0.01, Ap=A)
            W.append(extract(t, Y, CASES["S"]["windows"][0], PRIMARY_M)[:2])
        a, b = W
        move = max(abs(a[0] - b[0]), abs(a[1] - b[1]))
        text = f"W at A_p = {Ap:g}: {a[0]:.6f}, {a[1]:.6f}; at x10: {b[0]:.6f}, {b[1]:.6f}; moved {move:.1e}"
    except RuntimeError as e:
        move, text = math.inf, f"no W at h = 0.01: {e}"
    check("L1", "linearity: |Y| <= 1e-3 over every window, and A_p x 10 moves the primary W by at most 1e-3 (S, h = 0.01)", top[0] <= 1e-3 and move <= 1e-3,
          f"largest |Y| {top[0]:.2e} ({top[1]}, h = {top[2]}, window {top[3]}); {text}")


def check_L2(raw):
    base_worst, scale_worst = [], []
    for case in ("S", "ellis"):
        for h in CASES[case]["H"]:
            t, Y, _ = throat(raw, case, h)
            tb, Yb, _ = throat(raw, case, h, Ap=0.0, base="exact" if mut("eq_exact") else "disc")
            ts, Ys, _ = throat(raw, case, h, Ap=CASES[case]["Ap"] / 10)
            rho = extract(t, Y, CASES[case]["windows"][0], PRIMARY_M)[0]
            n = min(len(t), len(ts))
            for w in CASES[case]["windows"]:
                size = peak(t, Y, w, rho)
                if not math.isfinite(size):
                    raise RuntimeError(f"the pulse run stops before the window {w} ({case}, h = {h})")
                base_worst.append((peak(tb, Yb, w, rho) / size, case, h, w))
                scale_worst.append((peak(t[:n], 10 * Ys[:n] - Y[:n], w, rho) / size, case, h, w))
    a, b = max(base_worst), max(scale_worst)
    check("L2", "noise, in every window and weighted by e^(-Re W t): the zero-pulse run is at most 1e-3 of the pulse run, and 10 x the run at A_p/10 is within 1e-3 of it",
          a[0] <= 1e-3 and b[0] <= 1e-3, f"largest base/pulse {a[0]:.2e} ({a[1]}, h = {a[2]}, window {a[3]}); largest |10 Y(A_p/10) - Y(A_p)|/|Y(A_p)| {b[0]:.2e} ({b[1]}, h = {b[2]}, window {b[3]})")


def check_R1(raw):
    ok, rows = True, []
    for h in CASES["S"]["H"]:
        t, Y, _ = throat(raw, "S", h)
        v = variants(t, Y, CASES["S"]["windows"])
        rows.append((h, v))
        if h in (0.01, 0.005):
            ok &= all(abs(a - TARGET[0]) <= 1e-2 and abs(b - TARGET[1]) <= 1e-2 for a, b in v.values())
    print(f"S, m = 0.3: W at the throat against {TARGET[0]} +- {TARGET[1]}i\n  | h | Re W | over variants | Im W | over variants |\n  |---|---|---|---|---|")
    for h, v in rows:
        table("S", h, v)
    w = {h: primary(v, "S") for h, v in rows}
    d1 = (w[0.02][0] - w[0.01][0], w[0.02][1] - w[0.01][1])
    d2 = (w[0.01][0] - w[0.005][0], w[0.01][1] - w[0.005][1])
    print(f"  primary differences h 0.02 - 0.01: {d1[0]:.2e}, {d1[1]:.2e}; h 0.01 - 0.005: {d2[0]:.2e}, {d2[1]:.2e}")
    ex = tuple((4 * w[0.005][k] - w[0.01][k]) / 3 for k in (0, 1))
    print(f"  Richardson (second order) from h = 0.01, 0.005: {ex[0]:.7f}, {ex[1]:.7f}   (#223: 0.3983976, 0.3872015)")
    print("  all variants:")
    for h, v in rows:
        for (win, M), (a, b) in v.items():
            print(f"    h = {h:g}, window {win}, M = {M}: {a:.7f}, {b:.7f}")
    print("  other observers, primary window and order (diagnostic):")
    for h in CASES["S"]["H"]:
        s = series(raw, "S", h, CASES["S"]["Ap"])
        for n, l in enumerate(OBS[1:], 1):
            a, b, _ = extract(s[f"t{n}"], s[f"Y{n}"], CASES["S"]["windows"][0], PRIMARY_M)
            print(f"    h = {h:g}, l = {l:+g}: {a:.7f}, {b:.7f}")
    t, Y, _ = throat(raw, "S", 0.005)
    lam, size = extract(t, Y, CASES["S"]["windows"][0], 8)[2]
    print("  poles at h = 0.005, primary window, M = 8 (size at the window's end relative to the dominant):")
    for k in np.argsort(-size):
        print(f"    {lam[k].real:+.6f} {lam[k].imag:+.6f}i   {size[k]:.2e}")
    far = max(max(abs(a - TARGET[0]), abs(b - TARGET[1])) for h, v in rows if h < 0.02 for a, b in v.values())
    check("R1", "S at h = 0.01 and 0.005: every variant within 1e-2 of 0.3984 and 0.3872", ok, f"largest difference from the targets {far:.2e}")


RUNS = dict(E1=check_E1, L1=check_L1, L2=check_L2, R1=check_R1)


def pilot(out):
    """amplitudes only, at the finest h of each case: no rate is extracted"""
    os.makedirs(out, exist_ok=True)
    for case in ("S", "ellis"):
        h, A = CASES[case]["H"][-1], CASES[case]["Ap"]
        runs = {Ap: series(out, case, h, Ap, wall=600.0, ymax=0.1 if case == "S" else None) for Ap in (A, 0.0, A / 10)}
        p, b, q = runs[A], runs[0.0], runs[A / 10]
        print(f"  {case}, h = {h:g}, A_p = {A:g}: throat series to t = {p['t0'][-1]:.2f}")
        rho = TARGET[0] if case == "S" else W_ELLIS            # the weight only
        n = min(len(p["t0"]), len(q["t0"]))
        for w in CASES[case]["windows"]:
            size = peak(p["t0"], p["Y0"], w, rho)
            print(f"  window {w}: max |Y| {peak(p['t0'], p['Y0'], w):.3e} (gate 1e-3), base/pulse {peak(b['t0'], b['Y0'], w, rho) / size:.2e} (gate 1e-3), "
                  f"10 Y(A/10) - Y(A) over Y(A) {peak(p['t0'][:n], 10 * q['Y0'][:n] - p['Y0'][:n], w, rho) / size:.2e} (gate 1e-3)")


def main(argv):
    global MUT, ONLY
    if not argv:
        print(__doc__)
        return 2
    cmd, opts = argv[0], dict(a.lstrip("-").split("=", 1) for a in argv[1:])
    MUT = opts.get("mutate")
    ONLY = set(opts["only"].split(",")) if "only" in opts else None
    t0 = time.time()
    if MUT:
        print(f"MUTATION {MUT}")
    if cmd == "check":
        for cid, fn in CHECKS.items():
            if want(cid):
                fn()
    elif cmd == "pilot":
        pilot(opts["out"])
    elif cmd == "analyze":
        raw = opts["raw"]
        os.makedirs(raw, exist_ok=True)
        for cid, fn in RUNS.items():
            if want(cid):
                try:
                    fn(raw)
                except RuntimeError as e:
                    check(cid, "the runs and fits of this check complete", False, str(e))
    else:
        print(__doc__)
        return 2
    bad = [c for c, ok in results if not ok]
    print(f"{cmd}: {len(results) - len(bad)} of {len(results)} pass" + (f", FAILED: {', '.join(bad)}" if bad else "") + f"; {time.time() - t0:.0f} s")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
