#!/usr/bin/env python3
"""A second double-null code, written from the field equations, run on [SH02]'s Table I data (#245).

    python3 sh02_second_code.py planted [--only=ID,ID] [--mutate=NAME]       planted cases and controls (exit 1 if one fails)
    python3 sh02_second_code.py run --row=K --N=9600 [--xminus=10] [--exc=inf] [--variant=l|x] [--nit=4] --out=DIR
    python3 sh02_second_code.py read --runs=DIR [--chain=sh02_h0.005.json] [--mutate=NAME]   readings of the stored runs against [SH02]'s Table I
    python3 sh02_second_code.py coincide --runs=DIR                                            where the three curves agree, against [SH02]'s M
    python3 sh02_second_code.py graph --runs=DIR --chain=FILE --out=FILE.svg                 the figure

Shares with dn.py, checks.py and settled_mass.py: the field equations (derive.py Part B, read as equations), the numpy/numba stack, and the
definition of [SH02]'s data (their (2.35), (3.1)). It imports none of them.

Equations, D = 4, ds^2 = -2 e^{-f} dx+ dx- + r^2 dOmega^2, one ghost field in [SH02]'s normalization (R_ab = -2 d_a phi d_b phi); below
a = r_+, b = r_-, p = f_+, q = f_-, u = phi_+, v = phi_- (subscripts are x+, x-):

    r_+- = -(a b + e^{-f}/2) / r                     f_+- = -(2 a b + e^{-f}) / r^2 - 2 u v          phi_+- = -(a v + b u) / r
    C_++ = r_++ + f_+ r_+ - r phi_+^2 = 0            C_-- likewise                                   E = r/2 + e^f r a b

State per node: y = (r, f, phi, a, b, p, q, u, v). Node N is updated from W = (x+ - h, x-) and E = (x+, x- - h) in two routes, each trapezoid:
    W -> N (integrate along x+):  r, f, phi with (a, p, u);  b, q, v with the mixed equations
    E -> N (integrate along x-):  r, f, phi with (b, q, v);  a, p, u with the mixed equations
r, f, phi at N are the mean of the two routes; the right-hand sides use (W + N)/2 and (E + N)/2 and are iterated `nit` times. The gap between
the two routes is the integrability residual (IR). The constraints are not enforced; they are monitored.
"""
import json
import math
import os
import sys
import time

import numpy as np
from numba import njit

SQ2 = math.sqrt(2.0)
IR_, IF_, IPH, IA_, IB_, IP_, IQ_, IU_, IV_ = range(9)

# coefficients of the equations: [sphere, f, ghost sign, scalar, mass]; a mutation edits exactly one of them
P0 = np.array([1.0, 1.0, 1.0, 1.0, 2.0])
MUTATIONS = {
    "sphere_coef": ([0, 2.0], "r_+- coefficient (n-1) -> n"),
    "f_coef": ([1, 2.0], "f_+- geometric term doubled"),
    "ghost_sign": ([2, -1.0], "ghost -> normal field in f_+-"),
    "scalar_coef": ([3, 2.0], "phi_+- coefficient n/2 -> n"),
    "mass_coef": ([4, 1.0], "E = r/2 + e^f r a b with 2 -> 1 (E = r/2 (1 + c e^f a b))"),
}


def params(mut=None):
    P = P0.copy()
    if mut in MUTATIONS:
        k, val = MUTATIONS[mut][0]
        P[k] = val
    return P


# ---------------------------------------------------------------------------------------------------------------------------------
# kernels
# ---------------------------------------------------------------------------------------------------------------------------------
@njit(cache=True)
def mixed(r, f, a, b, u, v, P):
    ef = math.exp(-f)
    R = -P[0] * (a * b + 0.5 * ef) / r
    F = -P[1] * (2.0 * a * b + ef) / (r * r) - 2.0 * P[2] * u * v
    Ph = -P[3] * (a * v + b * u) / r
    return R, F, Ph


@njit(cache=True)
def update(W, E, N, h, P, nit):
    """One node from W and E (arrays of 9). Returns the integrability residual max |route W - route E| over (r, f, phi)."""
    RW, FW, PW = mixed(W[IR_], W[IF_], W[IA_], W[IB_], W[IU_], W[IV_], P)
    RE, FE, PE = mixed(E[IR_], E[IF_], E[IA_], E[IB_], E[IU_], E[IV_], P)
    N[IB_] = W[IB_] + h * RW
    N[IQ_] = W[IQ_] + h * FW
    N[IV_] = W[IV_] + h * PW
    N[IA_] = E[IA_] + h * RE
    N[IP_] = E[IP_] + h * FE
    N[IU_] = E[IU_] + h * PE
    gap = 0.0
    for it in range(nit + 1):
        rW = W[IR_] + 0.5 * h * (W[IA_] + N[IA_])
        fW = W[IF_] + 0.5 * h * (W[IP_] + N[IP_])
        pW = W[IPH] + 0.5 * h * (W[IU_] + N[IU_])
        rE = E[IR_] + 0.5 * h * (E[IB_] + N[IB_])
        fE = E[IF_] + 0.5 * h * (E[IQ_] + N[IQ_])
        pE = E[IPH] + 0.5 * h * (E[IV_] + N[IV_])
        gap = max(abs(rW - rE), abs(fW - fE), abs(pW - pE))
        N[IR_] = 0.5 * (rW + rE)
        N[IF_] = 0.5 * (fW + fE)
        N[IPH] = 0.5 * (pW + pE)
        if it == nit:
            break
        mr = 0.5 * (W[IR_] + N[IR_])
        mf = 0.5 * (W[IF_] + N[IF_])
        R1, F1, P1 = mixed(mr, mf, 0.5 * (W[IA_] + N[IA_]), 0.5 * (W[IB_] + N[IB_]), 0.5 * (W[IU_] + N[IU_]), 0.5 * (W[IV_] + N[IV_]), P)
        mr = 0.5 * (E[IR_] + N[IR_])
        mf = 0.5 * (E[IF_] + N[IF_])
        R2, F2, P2 = mixed(mr, mf, 0.5 * (E[IA_] + N[IA_]), 0.5 * (E[IB_] + N[IB_]), 0.5 * (E[IU_] + N[IU_]), 0.5 * (E[IV_] + N[IV_]), P)
        N[IB_] = W[IB_] + h * R1
        N[IQ_] = W[IQ_] + h * F1
        N[IV_] = W[IV_] + h * P1
        N[IA_] = E[IA_] + h * R2
        N[IP_] = E[IP_] + h * F2
        N[IU_] = E[IU_] + h * P2
    return gap


@njit(cache=True)
def energy(r, f, a, b, P):
    return 0.5 * r * (1.0 + P[4] * math.exp(f) * a * b)


@njit(cache=True)
def march(B, L, h, Nm, P, nit, exc, cols, store):
    """Rows of x- = 0, h, ..., Nm h. B: (9, Np+1) data on x- = 0; L: (9, Nm+1) data on x+ = 0. Returns per-column series, the first
    r_+ = 0 crossing of every column, row maxima, and (store) the whole grid."""
    Np = B.shape[1] - 1
    nc = cols.shape[0]
    prev = B.copy()
    cur = np.empty_like(prev)
    dprev = np.zeros(Np + 1, np.uint8)
    dcur = np.zeros(Np + 1, np.uint8)
    Ecol = np.full((nc, Nm + 1), np.nan)
    Ycol = np.full((nc, 9, Nm + 1), np.nan)
    xah = np.full(Np + 1, np.nan)
    rah = np.full(Np + 1, np.nan)
    eah = np.full(Np + 1, np.nan)
    fah = np.full(Np + 1, np.nan)
    found = np.zeros(Np + 1, np.uint8)
    irmax = np.zeros(Nm + 1)
    fmax = np.zeros(Nm + 1)
    ndead = 0
    G = np.full((1, 1, 1), np.nan)
    if store:
        G = np.full((Nm + 1, 9, Np + 1), np.nan)
        for k in range(9):
            G[0, k, :] = B[k, :]
    for k in range(nc):
        i = cols[k]
        Ecol[k, 0] = energy(B[IR_, i], B[IF_, i], B[IA_, i], B[IB_, i], P)
        for c in range(9):
            Ycol[k, c, 0] = B[c, i]
    W = np.empty(9)
    E = np.empty(9)
    N = np.empty(9)
    for j in range(Nm):
        for c in range(9):
            cur[c, 0] = L[c, j + 1]
        dcur[0] = 0
        gmax = 0.0
        fm = 0.0
        for i in range(Np):
            if dcur[i] or dprev[i + 1]:
                dcur[i + 1] = 1
                for c in range(9):
                    cur[c, i + 1] = np.nan
                continue
            for c in range(9):
                W[c] = cur[c, i]
                E[c] = prev[c, i + 1]
            gap = update(W, E, N, h, P, nit)
            ok = N[IR_] > 0.0 and np.isfinite(N[IR_]) and np.isfinite(N[IF_]) and np.isfinite(N[IA_]) and np.isfinite(N[IB_])
            if ok and exc < 1e300:
                ef = math.exp(-N[IF_])
                if abs(2.0 * N[IA_]) > exc or abs(2.0 * N[IB_]) > exc or ef > exc:
                    ok = False
            if not ok:
                dcur[i + 1] = 1
                ndead += 1
                for c in range(9):
                    cur[c, i + 1] = np.nan
                continue
            dcur[i + 1] = 0
            for c in range(9):
                cur[c, i + 1] = N[c]
            if gap > gmax:
                gmax = gap
            if -N[IF_] > fm:
                fm = -N[IF_]
            ip = i + 1
            if found[ip] == 0 and not dprev[ip] and prev[IA_, ip] > 0.0 and N[IA_] <= 0.0:
                s = prev[IA_, ip] / (prev[IA_, ip] - N[IA_])
                found[ip] = 1
                xah[ip] = (j + s) * h
                rah[ip] = prev[IR_, ip] + s * (N[IR_] - prev[IR_, ip])
                e0 = energy(prev[IR_, ip], prev[IF_, ip], prev[IA_, ip], prev[IB_, ip], P)
                e1 = energy(N[IR_], N[IF_], N[IA_], N[IB_], P)
                eah[ip] = e0 + s * (e1 - e0)
                fah[ip] = prev[IF_, ip] + s * (N[IF_] - prev[IF_, ip])
        irmax[j + 1] = gmax
        fmax[j + 1] = fm
        for k in range(nc):
            i = cols[k]
            if dcur[i] == 0:
                Ecol[k, j + 1] = energy(cur[IR_, i], cur[IF_, i], cur[IA_, i], cur[IB_, i], P)
                for c in range(9):
                    Ycol[k, c, j + 1] = cur[c, i]
        if store:
            for c in range(9):
                for i in range(Np + 1):
                    G[j + 1, c, i] = cur[c, i]
        for i in range(Np + 1):
            dprev[i] = dcur[i]
            for c in range(9):
                prev[c, i] = cur[c, i]
    return Ecol, Ycol, xah, rah, eah, fah, irmax, fmax, ndead, G


# ---------------------------------------------------------------------------------------------------------------------------------
# characteristic data: both rays integrated from the corner by RK4 (f = 0 on the rays)
# ---------------------------------------------------------------------------------------------------------------------------------
@njit(cache=True)
def _wp(x, s0, ca, cb, cc, variant):
    arg = x / SQ2 if variant == 0 else x
    return s0 / math.sqrt(2.0 + x * x) + ca * math.exp(-cb * (arg - cc) ** 2)


@njit(cache=True)
def _rhs_plus(x, y, s0, ca, cb, cc, variant):
    # y = (r, a, b, q, phi, v) on x- = 0; u = wp / r, f = p = 0
    r, a, b, q, v = y[0], y[1], y[2], y[3], y[5]
    u = _wp(x, s0, ca, cb, cc, variant) / r
    out = np.empty(6)
    out[0] = a
    out[1] = r * u * u
    out[2] = -(a * b + 0.5) / r
    out[3] = -(2.0 * a * b + 1.0) / (r * r) - 2.0 * u * v
    out[4] = u
    out[5] = -(a * v + b * u) / r
    return out


@njit(cache=True)
def _rhs_minus(x, y, s0):
    # y = (r, b, a, p, phi, u) on x+ = 0; v = wp- / r with the static wp- = -s0/sqrt(2 + x^2), f = q = 0
    r, b, a, p, u = y[0], y[1], y[2], y[3], y[5]
    v = -s0 / math.sqrt(2.0 + x * x) / r
    out = np.empty(6)
    out[0] = b
    out[1] = r * v * v
    out[2] = -(a * b + 0.5) / r
    out[3] = -(2.0 * a * b + 1.0) / (r * r) - 2.0 * u * v
    out[4] = v
    out[5] = -(b * u + a * v) / r
    return out


@njit(cache=True)
def rays(Np, Nm, h, rc, ac, bc, s0, ca, cb, cc, variant, sub):
    """B (9, Np+1) on x- = 0 and L (9, Nm+1) on x+ = 0 from the corner (rc, ac, bc, u = s0/(sqrt2 rc), v = -u), RK4 with `sub` steps per cell."""
    B = np.zeros((9, Np + 1))
    L = np.zeros((9, Nm + 1))
    u0 = s0 / (SQ2 * rc)
    y = np.array([rc, ac, bc, 0.0, 0.0, -u0])
    dh = h / sub
    for i in range(Np + 1):
        x = i * h
        wp = _wp(x, s0, ca, cb, cc, variant)
        B[IR_, i], B[IA_, i], B[IB_, i], B[IQ_, i], B[IPH, i], B[IV_, i] = y[0], y[1], y[2], y[3], y[4], y[5]
        B[IU_, i] = wp / y[0]
        if i == Np:
            break
        for s in range(sub):
            xs = x + s * dh
            k1 = _rhs_plus(xs, y, s0, ca, cb, cc, variant)
            k2 = _rhs_plus(xs + 0.5 * dh, y + 0.5 * dh * k1, s0, ca, cb, cc, variant)
            k3 = _rhs_plus(xs + 0.5 * dh, y + 0.5 * dh * k2, s0, ca, cb, cc, variant)
            k4 = _rhs_plus(xs + dh, y + dh * k3, s0, ca, cb, cc, variant)
            y = y + dh / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    y = np.array([rc, bc, ac, 0.0, 0.0, u0])
    for j in range(Nm + 1):
        x = j * h
        L[IR_, j], L[IB_, j], L[IA_, j], L[IP_, j], L[IPH, j], L[IU_, j] = y[0], y[1], y[2], y[3], y[4], y[5]
        L[IV_, j] = -s0 / math.sqrt(2.0 + x * x) / y[0]
        if j == Nm:
            break
        for s in range(sub):
            xs = x + s * dh
            k1 = _rhs_minus(xs, y, s0)
            k2 = _rhs_minus(xs + 0.5 * dh, y + 0.5 * dh * k1, s0)
            k3 = _rhs_minus(xs + 0.5 * dh, y + 0.5 * dh * k2, s0)
            k4 = _rhs_minus(xs + dh, y + dh * k3, s0)
            y = y + dh / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return B, L


def sh02_rays(ca, cb, cc, Np, Nm, h, variant="l", sub=8, P=None):
    """[SH02] Sec. III.B: the static wormhole (corner r = 1, a = b = 0) with the pulse ca exp(-cb (l - cc)^2) added to wp+ on x- = 0, l = x+/sqrt2
    (variant 'l', as (3.1) is printed) or l = x+ (variant 'x', the 'pulses hit the throat at x+ = x- = 3' reading)."""
    return rays(Np, Nm, h, 1.0, 0.0, 0.0, 1.0, ca, cb, cc, 0 if variant == "l" else 1, sub)


def E_of(Y, P=P0):
    """E = r/2 (1 + c e^f a b) from rows of the state (any leading shape)."""
    return 0.5 * Y[IR_] * (1.0 + P[4] * np.exp(Y[IF_]) * Y[IA_] * Y[IB_])


# ---------------------------------------------------------------------------------------------------------------------------------
# exact solutions
# ---------------------------------------------------------------------------------------------------------------------------------
class Schwarzschild:
    """Exact Schwarzschild (D = 4, mass M) with f = 0 on both rays of the corner (r_c, a0, b0), a0 b0 = M/r_c - 1/2, through Kruskal U, V:
    F(r) = (1 - r/2M) e^{r/2M} = U V, ds^2 = -(32 M^3/r) e^{-r/2M} dU dV; x+ = (r - r_c)/a0 on U = U0, x- = (r - r_c)/b0 on V = V0 = 1."""

    def __init__(self, M, rc, a0):
        self.M, self.rc, self.a0 = M, rc, a0
        self.b0 = (M / rc - 0.5) / a0
        self.V0 = 1.0
        self.U0 = self.F(rc) / self.V0

    def F(self, r):
        return (1.0 - r / (2 * self.M)) * np.exp(r / (2 * self.M))

    def dF(self, r):
        return -(r / (4 * self.M ** 2)) * np.exp(r / (2 * self.M))

    def r_of_UV(self, UV):
        """r with F(r) = UV; NaN where UV >= 1 (the singularity r = 0 lies at UV = 1)."""
        from scipy.optimize import brentq
        lo, hi = 1e-9, 60.0 * self.M + 60.0 * self.rc
        out = [brentq(lambda r: self.F(r) - w, lo, hi, xtol=1e-15, rtol=1e-15) if w < self.F(lo) else np.nan for w in np.ravel(UV)]
        return np.array(out).reshape(np.shape(UV))

    def exact(self, xp, xm):
        """r, f on the node arrays xp (x+), xm (x-), same shape. e^{-f} = (16 M^3 / r) e^{-r/2M} U'(x-) V'(x+)."""
        rp_ = self.rc + self.a0 * xp
        rm_ = self.rc + self.b0 * xm
        V = self.F(rp_) / self.U0
        U = self.F(rm_) / self.V0
        r = self.r_of_UV(U * V)
        dV = self.dF(rp_) * self.a0 / self.U0
        dU = self.dF(rm_) * self.b0 / self.V0
        emf = 16 * self.M ** 3 / r * np.exp(-r / (2 * self.M)) * dU * dV
        return r, -np.log(emf)

    @property
    def xm_horizon(self):
        return (self.rc - 2 * self.M) / (-self.b0)


class Roberts:
    """The exact dynamical ghost solution of derive.py D7 (n = 2, f = 0): r^2 = a (x+^2 + x-^2) - x+ x-, [SH02]'s phi = atan(x- sin(th) / (x+ - x- cos(th))),
    cos(th) = 1/(2a), a > 1/2."""

    def __init__(self, a=0.75):
        self.a = a
        self.c = 1.0 / (2 * a)
        self.s = math.sqrt(1 - self.c ** 2)

    def state(self, p, m):
        a, c, s = self.a, self.c, self.s
        Rr = a * (p * p + m * m) - p * m
        r = np.sqrt(Rr)
        ra = (2 * a * p - m) / (2 * r)
        rb = (2 * a * m - p) / (2 * r)
        D = (p - m * c) ** 2 + (m * s) ** 2
        ph = np.arctan2(m * s, p - m * c)
        u = -m * s / D
        v = s * p / D
        z = np.zeros_like(r)
        return np.array([r, z, ph, ra, rb, z, z, u, v])


# ---------------------------------------------------------------------------------------------------------------------------------
# the three-curve reading
# ---------------------------------------------------------------------------------------------------------------------------------
def read_range(xm, E3, lo, hi):
    """x- in [lo, hi] where the three curves E3 (3, n) agree best: minimum of the spread (max - min) / mean over the nodes where all three are finite.
    Returns (x_c, M_c, spread, M_lo, M_hi, n): M_c is the mean of the three curves at x_c; [M_lo, M_hi] is the range of that mean over the run of
    consecutive nodes around x_c whose spread is at most max(1e-3, 2 * minimum spread) (an estimator range: the minimum is flat where the curves
    merge, and E rises there, so the location of the minimum is uncertain), n its length."""
    nan = float("nan")
    sel = np.where((xm >= lo) & (xm <= hi) & np.all(np.isfinite(E3), axis=0))[0]
    if len(sel) == 0:
        return nan, nan, nan, nan, nan, 0
    Es = E3[:, sel]
    mean = Es.mean(0)
    spread = (Es.max(0) - Es.min(0)) / mean
    k = int(np.argmin(spread))
    lim = max(1e-3, 2.0 * spread[k])
    a = b = k
    while a > 0 and spread[a - 1] <= lim and sel[a - 1] == sel[a] - 1:
        a -= 1
    while b < len(sel) - 1 and spread[b + 1] <= lim and sel[b + 1] == sel[b] + 1:
        b += 1
    return float(xm[sel[k]]), float(mean[k]), float(spread[k]), float(mean[a:b + 1].min()), float(mean[a:b + 1].max()), int(b - a + 1)


def read_common(xm, E3, lo, hi):
    return read_range(xm, E3, lo, hi)[:3]


# ---------------------------------------------------------------------------------------------------------------------------------
# data of [SH02] Table I (black-hole rows, read from the paper's PDF): (c_a, c_b, E0/a, x-_H/a, M/a)
# ---------------------------------------------------------------------------------------------------------------------------------
SH02_ROWS = [(-1e-4, 3.0, 4.39e-5, 8.42, 0.296), (-1e-3, 3.0, 4.38e-4, 6.98, 0.310), (-1e-2, 3.0, 4.32e-3, 5.64, 0.325),
             (-1e-1, 3.0, 3.70e-2, 4.46, 0.420), (-1e-1, 6.0, 2.60e-2, 4.82, 0.38), (-1e-1, 9.0, 2.12e-2, 4.90, 0.35)]
XCOLS = (12.0, 16.0, 20.0)
NIT = 4

# mutation -> checks that must fire (computed in development, negative-mass-raw I245-dh610 dev/; see its README)
EXPECT = {
    "planted:sphere_coef": ["PL1a", "PL1b", "PL1c", "PL2a", "PL2b", "PL3", "ST"],
    "planted:f_coef": ["PL1a", "PL1b", "PL1c", "PL2a", "PL3", "ST"],
    "planted:ghost_sign": ["PL3", "ST"],
    "planted:scalar_coef": ["PL3", "ST"],
    "planted:mass_coef": ["D1", "PL1a", "PL1b", "PL2a", "PL3", "ST"],
    "planted:window": ["RD"],
    "read:window": ["GR", "RC1", "RC3", "RC4"],
    "read:grid_ignored": ["GR"],
}
READ_MUT = {"window": "reading window ends at x- = 2 (before the curves meet)", "grid_ignored": "the N/2 run is replaced by the N run"}

results = []


def check(cid, text, ok, detail=""):
    results.append((cid, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def orders(errs):
    return [math.log2(a / b) if a > 0 and b > 0 else float("nan") for a, b in zip(errs[:-1], errs[1:])]


def fmt(xs, f="{:.2e}"):
    return " ".join(f.format(x) for x in xs)


# ---------------------------------------------------------------------------------------------------------------------------------
# planted cases and controls
# ---------------------------------------------------------------------------------------------------------------------------------
def chk_d0(P):
    h, Np, Nm = 0.01, 2000, 1000
    B, L = sh02_rays(0.0, 3.0, 3.0, Np, Nm, h)
    x = np.arange(Np + 1) * h
    r = np.sqrt(1 + x ** 2 / 2)
    e = max(np.abs(B[IR_] - r).max(), np.abs(B[IA_] - x / (2 * r)).max(), np.abs(B[IB_] + x / (2 * r)).max(),
            np.abs(B[IU_] - 1 / (SQ2 * r ** 2)).max(), np.abs(B[IV_] + 1 / (SQ2 * r ** 2)).max(), np.abs(B[IQ_]).max(),
            np.abs(B[IPH] - np.arctan(x / SQ2)).max(), np.abs(L[IR_] - r[:Nm + 1]).max(), np.abs(L[IA_] + x[:Nm + 1] / (2 * r[:Nm + 1])).max(),
            np.abs(L[IP_]).max())
    check("D0", "ray data (RK4 from the corner) equals the static wormhole r = sqrt(1 + l^2), a, b, u, v, phi, q, p", e <= 1e-12, f"max error {e:.2e}, bar 1e-12")


def chk_d1(P):
    ratios = []
    for ca, cb, E0p, xHp, Mp in SH02_ROWS:
        N = 9600
        B, _ = sh02_rays(ca, cb, 3.0, N, 4, 20.0 / N)
        B0, _ = sh02_rays(0.0, cb, 3.0, N, 4, 20.0 / N)
        ratios.append((E_of(B[:, N], P) - E_of(B0[:, N], P)) / E0p)
    check("D1", "E0 = E(20, 0) - E_static(20, 0) of the data equals [SH02]'s Table I E0 in each of six rows", all(abs(r - 1) <= 0.05 for r in ratios),
          "ratios " + fmt(ratios, "{:.4f}") + ", bar 5 %")


def chk_st(P):
    errs = {"r": [], "E": []}
    for h in (0.04, 0.02, 0.01):
        Np, Nm = int(round(6 / h)), int(round(3 / h))
        B, L = sh02_rays(0.0, 3.0, 3.0, Np, Nm, h)
        *_, G = march(B, L, h, Nm, P, NIT, np.inf, np.array([Np], dtype=np.int64), True)
        l = (np.arange(Np + 1)[None, :] - np.arange(Nm + 1)[:, None]) * h / SQ2
        r_ex = np.sqrt(1 + l * l)
        E = 0.5 * G[:, 0, :] * (1 + P[4] * np.exp(G[:, 1, :]) * G[:, 3, :] * G[:, 4, :])
        errs["r"].append(np.nanmax(np.abs(G[:, 0, :] - r_ex)))
        errs["E"].append(np.nanmax(np.abs(E - 0.5 / r_ex)))
    o = orders(errs["r"]) + orders(errs["E"])
    check("ST", "static Ellis wormhole stays static: r and E converge at second order (x+ <= 6, x- <= 3, h = 0.04, 0.02, 0.01)",
          all(1.75 <= x <= 2.25 for x in o), f"max err r {fmt(errs['r'])}, E {fmt(errs['E'])}; orders r {fmt(o[:2], '{:.2f}')}, E {fmt(o[2:], '{:.2f}')}; band [1.75, 2.25]")


def chk_pl1(P):
    M, rc, a0 = 0.3, 1.0, 0.5
    sc = Schwarzschild(M, rc, a0)
    X, Y = 4.0, 1.4
    er, ef, eE, ex, erh, eEh = [], [], [], [], [], []
    for h in (0.02, 0.01, 0.005, 0.0025):
        Np, Nm = int(round(X / h)), int(round(Y / h))
        B, L = rays(Np, Nm, h, rc, a0, sc.b0, 0.0, 0.0, 1.0, 1.0, 0, 8)
        _, _, xah, rah, eah, fah, _, _, nd, G = march(B, L, h, Nm, P, NIT, np.inf, np.array([Np], dtype=np.int64), True)
        st = int(round(0.02 / h))
        ii, jj = np.arange(0, Np + 1, st), np.arange(0, Nm + 1, st)
        XP, XM = np.meshgrid(ii * h, jj * h)
        r_ex, f_ex = sc.exact(XP, XM)
        msk = np.isfinite(r_ex) & (r_ex >= 0.3) & (-f_ex <= math.log(20.0))
        Gs = G[np.ix_(jj, np.arange(9), ii)]
        E = 0.5 * Gs[:, 0, :] * (1 + P[4] * np.exp(Gs[:, 1, :]) * Gs[:, 3, :] * Gs[:, 4, :])
        er.append(np.abs(Gs[:, 0, :] - r_ex)[msk].max())
        ef.append(np.abs(Gs[:, 1, :] - f_ex)[msk].max())
        eE.append(np.abs(E - M)[msk].max())
        xs = np.arange(Np + 1) * h
        _, f_h = sc.exact(xs, np.full(Np + 1, sc.xm_horizon - 1e-12))
        okc = np.isfinite(xah) & (-f_h <= math.log(20.0))
        ex.append(np.abs(xah[okc] - sc.xm_horizon).max())
        erh.append(np.abs(rah[okc] - 2 * M).max())
        eEh.append(np.abs(eah[okc] - M).max())
    o = orders(er)[0:], orders(ef), orders(eE)
    check("PL1a", "planted Schwarzschild (M = 0.3, ray gauge f = 0, horizon at x- = 1, through it): E = M recovered, bar 1e-3 at h = 0.0025", eE[-1] <= 1e-3,
          f"max|E - M| at h = 0.02 ... 0.0025: {fmt(eE)}")
    check("PL1b", "same run: r, f and E converge at second order in the exact-regular region (r >= 0.3, e^-f <= 20)",
          all(1.75 <= x <= 2.25 for oo in o for x in oo), f"orders r {fmt(o[0], '{:.2f}')}; f {fmt(o[1], '{:.2f}')}; E {fmt(o[2], '{:.2f}')}; band [1.75, 2.25]")
    check("PL1c", "same run: the apparent horizon (first zero of r_+ along x-) lies at x-_H with r = 2M and E = M",
          ex[-1] <= 1e-4 and erh[-1] <= 3e-4 and eEh[-1] <= 2e-4, f"at h = 0.0025: |x- - x-_H| {ex[-1]:.1e} (bar 1e-4), |r - 2M| {erh[-1]:.1e} (3e-4), |E - M| {eEh[-1]:.1e} (2e-4)")


def chk_pl2(P):
    M = 0.3
    sc = Schwarzschild(M, 1.0, 1 / SQ2)
    rel = {}
    lasts = {}
    for N in (4800, 9600, 19200):
        h = 20.0 / N
        Nm = int(round((sc.xm_horizon + 0.6) / h))
        cols = np.array([int(round(x / h)) for x in XCOLS], dtype=np.int64)
        B, L = rays(N, Nm, h, 1.0, sc.a0, sc.b0, 0.0, 0.0, 1.0, 1.0, 0, 8)
        Ecol, *_ = march(B, L, h, Nm, P, NIT, np.inf, cols, False)
        for k in range(3):
            jl = int(np.where(np.isfinite(Ecol[k]))[0][-1])
            rel[(N, k)] = {n: (Ecol[k, jl - n] - M) / M for n in (0, 1, 2, 3, 5, 9, 20, 40)}
    _, f_h = sc.exact(np.array(XCOLS), np.full(3, sc.xm_horizon - 1e-9))
    far = max(abs(v[n]) for v in rel.values() for n in (5, 9, 20, 40) if n >= 5)
    far20 = max(abs(v[n]) for v in rel.values() for n in (20, 40))
    check("PL2a", "planted Schwarzschild on [SH02]'s grid size (x+ in [0, 20], N = 9600; also 4800, 19200; e^-f on the horizon 1e7 to 7e8 at x+ = 12 to 20): "
          "E = M to 1 % at 5 or more nodes before the last live node of each column, to 0.1 % at 20 or more", far <= 0.01 and far20 <= 1e-3,
          f"max |E/M - 1| at n >= 5: {far:.1e} (bar 1e-2), at n >= 20: {far20:.1e} (bar 1e-3); e^-f at the horizon {fmt(np.exp(-f_h), '{:.1e}')}")
    last = [rel[(N, k)][0] for N in (4800, 9600, 19200) for k in range(3)]
    check("PL2b", "same runs: the last live node of every column reads E above M by 3 % or more (the unresolved-layer overshoot)", min(last) >= 0.03,
          "E/M - 1 at the last live node, x+ = 12, 16, 20: " + "; ".join(f"N = {N}: " + fmt([rel[(N, k)][0] for k in range(3)], "{:+.3f}") for N in (4800, 9600, 19200)))
    print("   E/M - 1 at n nodes before the last live node (n = 0, 1, 2, 3, 5, 9, 20, 40):")
    for N in (4800, 9600, 19200):
        for k, x in enumerate(XCOLS):
            print(f"     N = {N:5d}, x+ = {x:4.0f}: " + fmt([rel[(N, k)][n] for n in (0, 1, 2, 3, 5, 9, 20, 40)], "{:+.4f}"))


def chk_pl3(P):
    ro = Roberts(0.75)
    p0 = m0 = 1.0
    X = 2.0
    errs = []
    for h in (0.04, 0.02, 0.01, 0.005):
        Np = int(round(X / h))
        xp, xm = p0 + np.arange(Np + 1) * h, m0 + np.arange(Np + 1) * h
        B, L = ro.state(xp, m0), ro.state(p0, xm)
        *_, G = march(np.array(B), np.array(L), h, Np, P, NIT, np.inf, np.array([Np], dtype=np.int64), True)
        XP, XM = np.meshgrid(xp, xm)
        ex = ro.state(XP, XM)
        E = 0.5 * G[:, 0, :] * (1 + P[4] * np.exp(G[:, 1, :]) * G[:, 3, :] * G[:, 4, :])
        Eex = 0.5 * ex[0] * (1 + 2 * ex[3] * ex[4])
        errs.append([np.nanmax(np.abs(G[:, 0, :] - ex[0])), np.nanmax(np.abs(G[:, 2, :] - ex[2])), np.nanmax(np.abs(E - Eex)), np.nanmax(np.abs(G[:, 1, :]))])
    errs = np.array(errs)
    o = [orders(list(errs[:, k])) for k in range(4)]
    check("PL3", "exact dynamical ghost solution (Roberts, r^2 = a(x+^2 + x-^2) - x+ x-, f = 0, a = 3/4): r, phi, E, f converge at second order, E error <= 3e-5 at h = 0.005",
          all(1.75 <= x <= 2.25 for oo in o for x in oo) and errs[-1, 2] <= 3e-5,
          f"max err (r, phi, E, |f|) at h = 0.005: {fmt(errs[-1])}; orders r {fmt(o[0], '{:.2f}')}, phi {fmt(o[1], '{:.2f}')}, E {fmt(o[2], '{:.2f}')}, f {fmt(o[3], '{:.2f}')}")


def chk_rd(mut):
    h = 20.0 / 9600
    xm = np.arange(0, 4801) * h
    jc = 2040
    xc0, Mc0 = xm[jc], 0.25
    s, c = (-0.12, -0.05, 0.10), (0.01, -0.02, 0.015)
    E3 = np.array([Mc0 + s[k] * (xm - xc0) + c[k] * (xm - xc0) ** 2 for k in range(3)])
    E3[:, jc + 8:] = np.nan
    E3[:, jc + 7] = [0.4, 0.2, 0.3]
    lo, hi = (0.0, 2.0) if mut == "window" else (0.0, xm[-1])
    xc, Mc, sp, Mlo, Mhi, nn = read_range(xm, E3, lo, hi)
    check("RD", "the three-curve reading recovers a planted crossing (x-, M) = (%.4f, 0.25) of curves that then end in garbage" % xc0,
          abs(xc - xc0) <= 0.5 * h and abs(Mc - Mc0) <= 1e-12 and Mlo <= Mc0 <= Mhi, f"read ({xc:.5f}, {Mc:.6f}), spread {sp:.1e}, range [{Mlo:.6f}, {Mhi:.6f}] over {nn} nodes")


def planted_cmd(only, mut):
    P = params(mut)
    ids = {"D0": chk_d0, "D1": chk_d1, "ST": chk_st, "PL1": chk_pl1, "PL2": chk_pl2, "PL3": chk_pl3}
    for k, fn in ids.items():
        if only is None or k in only:
            t0 = time.time()
            fn(P)
            print(f"   ({k}: {time.time() - t0:.1f} s)", flush=True)
    if only is None or "RD" in only:
        chk_rd(mut)
    return finish(mut, "planted")


def finish(mut, cmd):
    bad = [c for c, ok in results if not ok]
    print(f"\n{len(results) - len(bad)} of {len(results)} checks pass" + (f"; failed: {', '.join(bad)}" if bad else ""))
    if mut:
        fired = {c for c in bad}
        want = set(EXPECT.get(f"{cmd}:{mut}", []))
        print(f"mutation {mut}: declared {sorted(want)}; fired {sorted(fired)}; " + ("MATCH" if fired == want else "DIFFERS"))
        return 0 if fired == want else 1
    return 1 if bad else 0


# ---------------------------------------------------------------------------------------------------------------------------------
# runs of [SH02]'s data
# ---------------------------------------------------------------------------------------------------------------------------------
def run_name(variant, exc, nit, N, row):
    return f"N{N:05d}_r{row}_{variant}_x{'inf' if not math.isfinite(exc) else int(exc)}_n{nit}"


def run_cmd(row, N, X, exc, variant, nit, out, mut=None):
    P = params(mut)
    ca, cb, E0p, xHp, Mp = SH02_ROWS[row]
    h = 20.0 / N
    Nm = int(round(X / h))
    cols = np.array([int(round(x / h)) for x in XCOLS], dtype=np.int64)
    B, L = sh02_rays(ca, cb, 3.0, N, Nm, h, variant)
    B0, _ = sh02_rays(0.0, cb, 3.0, N, Nm, h, variant)
    E0 = float(E_of(B[:, N], P) - E_of(B0[:, N], P))
    t0 = time.time()
    Ecol, Ycol, xah, rah, eah, fah, irmax, fmax, nd, _ = march(B, L, h, Nm, P, nit, exc, cols, False)
    wall = time.time() - t0
    xm = np.arange(Nm + 1) * h
    live = np.isfinite(Ecol)
    jl = [int(np.where(live[k])[0][-1]) for k in range(3)]
    xc, Mc, sp, Mlo, Mhi, nn = read_range(xm, Ecol, 0.0, float(xm[min(jl)]))
    tail = np.full((3, 9, 65), np.nan)
    for k in range(3):
        tail[k] = Ycol[k, :, jl[k] - 64:jl[k] + 1]
    d = dict(row=row, N=N, h=h, X=X, exc=exc if math.isfinite(exc) else "inf", variant=variant, nit=nit, c_a=ca, c_b=cb, E0=E0, E0_SH02=E0p, xH_SH02=xHp, M_SH02=Mp,
             x_c=xc, M_c=Mc, spread=sp, M_lo=Mlo, M_hi=Mhi, n_near=nn, j_last=jl, x_last=[float(xm[j]) for j in jl], E_last=[float(Ecol[k, jl[k]]) for k in range(3)], ndead=int(nd),
             max_neg_f=float(fmax.max()), irmax=float(irmax.max()), wall_s=wall, ah_found=int(np.isfinite(xah[cols]).sum()))
    if out:
        os.makedirs(out, exist_ok=True)
        base = os.path.join(out, run_name(variant, exc, nit, N, row))
        for suffix in (".json", ".npz"):
            if os.path.exists(base + suffix):
                sys.exit(f"{base + suffix} exists; never overwrite a run (number the rerun)")
        np.savez_compressed(base + ".npz", Ecol=Ecol, xm=xm, tail=tail, irmax=irmax, fmax=fmax, cols=cols)
        json.dump(d, open(base + ".json", "w"), indent=1)
    print(f"row {row} N {N} {variant} exc {d['exc']} nit {nit}: E0 {E0:.4e} (SH02 {E0p:.2e}); common x- {xc:.4f} M {Mc:.5f} spread {sp:.1e}; "
          f"last live x- {d['x_last'][0]:.4f}, E_last {fmt(d['E_last'], '{:.4f}')}; dead {nd}; {wall:.0f} s", flush=True)
    return d


# ---------------------------------------------------------------------------------------------------------------------------------
# readings of the stored runs
# ---------------------------------------------------------------------------------------------------------------------------------
def load_runs(runs):
    idx = {}
    for fn in sorted(os.listdir(runs)):
        if fn.endswith(".json"):
            d = json.load(open(os.path.join(runs, fn)))
            z = np.load(os.path.join(runs, fn[:-5] + ".npz"))
            ex = "inf" if d["exc"] == "inf" else str(int(d["exc"]))
            idx[(d["variant"], ex, d["nit"], d["N"], d["row"])] = (d, z)
    return idx


def reading_range(z, mut=None):
    xm, Ecol = z["xm"], z["Ecol"]
    jl = min(int(np.where(np.isfinite(Ecol[k]))[0][-1]) for k in range(3))
    hi = 2.0 if mut == "window" else float(xm[jl])
    return read_range(xm, Ecol, 0.0, hi)


def reading(z, mut=None):
    return reading_range(z, mut)[:3]


def read_cmd(runs, chain, mut):
    idx = load_runs(runs)
    Ns = sorted({k[3] for k in idx if k[:3] == ("l", "inf", NIT)})
    print(f"runs: {len(idx)} stored; primary set (data variant l, no excision, nit {NIT}) at N = {Ns}\n")
    # Table A: SH02's grid size
    NS = 9600
    print("A. [SH02]'s grid size, N = 9600 (9601 points), common point of E(12, x-), E(16, x-), E(20, x-)")
    print("   row  c_a     c_b  E0 here/SH02  x-_c    M_c      range of M_c over the near-coincidence set  spread   M_SH02  M_c/M_SH02  x-_H SH02  within 5 %")
    A = []
    for row in range(6):
        d, z = idx[("l", "inf", NIT, NS, row)]
        xc, Mc, sp, Mlo, Mhi, nn = reading_range(z, mut)
        A.append((row, xc, Mc, sp, d))
        print(f"   {row}   {d['c_a']:<7g} {d['c_b']:<3g}  {d['E0'] / d['E0_SH02']:.4f}      {xc:.4f}  {Mc:.5f}  [{Mlo:.5f}, {Mhi:.5f}] {nn:4d} nodes       {sp:.1e}  {d['M_SH02']:.3f}   {Mc / d['M_SH02']:.3f}      {d['xH_SH02']:.2f}      "
              f"{'yes' if abs(Mc / d['M_SH02'] - 1) <= 0.05 else 'no'}")
    # Table B: M_c(N)
    print("\nB. M_c against N (x-_c in brackets)")
    print("   N       " + "  ".join(f"row {r}          " for r in range(6)))
    MC, RNG = {}, {}
    for N in Ns:
        line = []
        for row in range(6):
            xc, Mc, sp, Mlo, Mhi, nn = reading_range(idx[("l", "inf", NIT, N, row)][1], mut)
            MC[(N, row)] = (xc, Mc, sp)
            RNG[(N, row)] = (Mlo, Mhi)
            line.append(f"{Mc:.5f} ({xc:.3f})")
        print(f"   {N:6d}  " + "  ".join(line))
    ch = json.load(open(chain)) if chain else None
    if ch:
        print("   chain   " + "  ".join(f"{r['M_end']:.5f} ({r['xH']:.3f})" for r in ch) + "   (#41, h = 0.005, settled M_AH and x-_H)")
    print("   ranges [M_lo, M_hi] of the near-coincidence set:")
    for N in Ns:
        print(f"   {N:6d}  " + "  ".join(f"[{RNG[(N, r)][0]:.4f},{RNG[(N, r)][1]:.4f}]" for r in range(6)))
    # Table C: last live node
    print("\nC. E at the last live node of each column (the unresolved-layer reading), x+ = 12, 16, 20")
    for N in Ns:
        line = []
        for row in range(6):
            d = idx[("l", "inf", NIT, N, row)][0]
            line.append("/".join(f"{e:.3f}" for e in d["E_last"]))
        print(f"   {N:6d}  " + "  ".join(line))
    # Table D, E: other variants
    for tag, key in (("excision at 25 (|theta|, e^-f; [SH02]'s rule)", ("l", "25", NIT)), ("Gaussian in x+ (the 'x+ = x- = 3' reading)", ("x", "inf", NIT))):
        ks = sorted({k[3] for k in idx if k[:3] == key})
        if ks:
            print(f"\nD. {tag}, N = {ks}: M_c (spread), E0 here/SH02")
            for N in ks:
                line = []
                for row in range(6):
                    d, z = idx[key + (N, row)]
                    xc, Mc, sp = reading(z, mut)
                    line.append(f"{Mc:.4f} ({sp:.0e}) {d['E0'] / d['E0_SH02']:.3f}")
                print(f"   {N:6d}  " + "  ".join(line))
    print()
    # checks
    d1 = [idx[("l", "inf", NIT, NS, r)][0]["E0"] / idx[("l", "inf", NIT, NS, r)][0]["E0_SH02"] for r in range(6)]
    check("D2", "the data of the runs of record reproduce [SH02]'s Table I E0 in each row (the stored runs)", all(abs(x - 1) <= 0.05 for x in d1), "ratios " + fmt(d1, "{:.4f}") + ", bar 5 %")
    check("RC1", "a common point exists at N = 9600: the three curves agree within 1 % at some x- in every row", all(a[3] <= 0.01 for a in A),
          "spreads " + fmt([a[3] for a in A]) + ", bar 1e-2")
    if 4800 in Ns:
        dM = []
        for row in range(6):
            n2 = 4800
            M1 = MC[(NS, row)][1]
            M2 = MC[(n2 if mut != "grid_ignored" else NS, row)][1]
            dM.append(abs(M1 - M2) / M1)
        check("GR", "the grid-size mutation N = 9600 -> 4800 changes M_c in every row", all(x >= 3e-3 for x in dM), "relative changes " + fmt(dM, "{:.4f}") + ", bar 3e-3")
    Nf = max(Ns)
    if ch:
        diffs = [MC[(Nf, r)][1] - ch[r]["M_end"] for r in range(6)]
        check("RC3", f"cross-check against #41's chain on the same data: M_c at N = {Nf} lies below the chain's settled M_AH and within 0.01 of it (first law: E <= M_AH on a column)",
              all(-0.01 <= x <= 0.002 for x in diffs), "M_c - M_chain " + fmt(diffs, "{:+.4f}") + ", band [-0.01, +0.002]")
        dx = [MC[(Nf, r)][0] - ch[r]["xH"] for r in range(6)]
        check("RC4", f"cross-check: the common point's x- at N = {Nf} equals the chain's final horizon x-_H within 0.05 in rows 1 to 5 (row 0 depends on the truncation seed)",
              all(abs(x) <= 0.05 for x in dx[1:]), "x-_c - x-_H " + fmt(dx, "{:+.3f}") + ", bar 0.05 (rows 1 to 5)")
    if ("l", "inf", 8, NS, 0) in idx:
        dn = [abs(reading(idx[("l", "inf", 8, NS, r)][1], mut)[1] - MC[(NS, r)][1]) for r in range(6)]
        check("NI", "nit = 8 changes M_c by 1e-7 or less at N = 9600", all(x <= 1e-7 for x in dn), "|M_c(nit 8) - M_c(nit 4)| " + fmt(dn))
    # findings (not checks)
    print("\nResults (not checks):")
    ok5 = [abs(a[2] / a[4]["M_SH02"] - 1) <= 0.05 for a in A]
    print(f"  AC1  M_c within 5 % of [SH02]'s six values at N = 9600: {sum(ok5)} of 6; M_c/M_SH02 = " + fmt([a[2] / a[4]["M_SH02"] for a in A], "{:.3f}"))
    mono = []
    for row in range(6):
        seq = [MC[(N, row)][1] for N in Ns if N >= 1600]
        mono.append(all(b >= a - 1e-6 for a, b in zip(seq, seq[1:])))
    print(f"  TR   M_c non-decreasing in N from N = 1600 to {Nf}: {sum(mono)} of 6 rows")
    return finish(mut, "read")


def coincide_cmd(runs):
    """Report (added after the runs of record, on the same stored runs; no check): the highest E at which the three curves agree within 1 % and within 10 %,
    over all live nodes, for every primary run, against [SH02]'s M; and how many last-live-node values land within 5 % of it."""
    idx = load_runs(runs)
    Ns = sorted({k[3] for k in idx if k[:3] == ("l", "inf", NIT)})
    print("highest mean E over live nodes where the three curves agree within 1 % (10 %); [SH02]'s M in the last row")
    hit1 = hit10 = tot = 0
    for N in Ns:
        line = []
        for row in range(6):
            z = idx[("l", "inf", NIT, N, row)][1]
            E3 = z["Ecol"]
            ok = np.all(np.isfinite(E3), axis=0)
            mean = np.where(ok, E3.mean(0), np.nan)
            spread = np.where(ok, (E3.max(0) - E3.min(0)) / mean, np.nan)
            m1 = np.nanmax(np.where(spread <= 0.01, mean, np.nan))
            m10 = np.nanmax(np.where(spread <= 0.10, mean, np.nan))
            tot += 1
            hit1 += m1 >= 0.95 * SH02_ROWS[row][4]
            hit10 += m10 >= 0.95 * SH02_ROWS[row][4]
            line.append(f"{m1:.4f} ({m10:.4f})")
        print(f"   {N:6d}  " + "  ".join(line))
    print("   SH02    " + "  ".join(f"{r[4]:.4f}         " for r in SH02_ROWS))
    print(f"runs (N, row) whose highest agreeing-within-1 % E reaches 95 % of [SH02]'s M: {hit1} of {tot}; within 10 %: {hit10} of {tot}")
    n5 = n = 0
    for N in Ns:
        for row in range(6):
            d = idx[("l", "inf", NIT, N, row)][0]
            for e in d["E_last"]:
                n += 1
                n5 += abs(e / SH02_ROWS[row][4] - 1) <= 0.05
    print(f"last-live-node values (one per column) within 5 % of [SH02]'s M: {n5} of {n}")


def graph_cmd(runs, chain, out):
    """Figure: the three curves of row 3 at N = 9600 near the horizon, and M_c against N for the six rows with [SH02]'s printed values."""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "..", "phase2", "nonradial"))
    import subprocess
    import data_graphs as dg
    idx = load_runs(runs)
    Ns = sorted({k[3] for k in idx if k[:3] == ("l", "inf", NIT)})
    ch = json.load(open(chain)) if chain else None
    svg = dg.Svg(760)
    X0, PW, PH = 86, 600, 200
    y = 28
    # panel A
    d, z = idx[("l", "inf", NIT, 9600, 3)]
    xm, Ecol = z["xm"], z["Ecol"]
    xc, Mc, sp, Mlo, Mhi, nn = reading_range(z)
    jl = min(int(np.where(np.isfinite(Ecol[k]))[0][-1]) for k in range(3))
    lo, hi = 3.6, float(xm[jl]) + 0.01
    y = dg.caption(svg, 16, y, "The three curves E(x+, x-) at x+ = 12, 16, 20 meet, then the grid loses the horizon",
                   "row 4 of Table I (c_a = -0.1, c_b = 3), uniform grid N = 9600 (9601 points), no zoom; nodes to the last live one")
    xmap, ymap = dg.axes(svg, X0, y, PW, PH, (lo, hi), (0.10, 0.45), "x- (a)", "E (a)", xfmt=lambda v: f"{v:.1f}", yfmt=lambda v: f"{v:.2f}")
    sel = (xm >= lo) & (xm <= hi)
    for k, xp in enumerate((12, 16, 20)):
        pts = [(xmap(x), ymap(e)) for x, e in zip(xm[sel], Ecol[k][sel]) if np.isfinite(e)]
        svg.add(f'<polyline fill="none" stroke="{dg.SERIES[k]}" stroke-width="1.5" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) + '"/>')
        j = int(np.where(np.isfinite(Ecol[k]))[0][-1])
        dg.marker(svg, "circle", xmap(xm[j]), ymap(Ecol[k, j]), dg.SERIES[k], f"x+ = {xp}: last live node x- = {xm[j]:.4f}, E = {Ecol[k, j]:.4f}")
    for yv, lab in ((d["M_SH02"], f"[SH02] M = {d['M_SH02']}"), (ch[3]["M_end"] if ch else None, "#41 chain, settled M_AH")):
        if yv:
            svg.add(f'<line x1="{X0}" y1="{ymap(yv):.1f}" x2="{X0 + PW}" y2="{ymap(yv):.1f}" stroke="{dg.SERIES[-1]}" stroke-width="1" stroke-dasharray="4 3"/>')
            svg.text(X0 + 6, ymap(yv) - 4, lab, size=10, fill=dg.INK)
    dg.callout(svg, xmap(xc), ymap(Mc), f"common point x- = {xc:.3f}, M_c = {Mc:.3f}", dx=-70, dy=-40)
    dg.legend(svg, X0 + PW, y - 10, [("x+ = 12", dg.SERIES[0]), ("x+ = 16", dg.SERIES[1]), ("x+ = 20", dg.SERIES[2])])
    # panel B
    y1 = y + PH + 62
    y = dg.caption(svg, 16, y1, "M_c, the E where the three curves meet, against the grid size", "six rows of Table I; diamonds: [SH02]'s printed M (drawn at N = 9600); bars: #41's settled M_AH at the right edge")
    xmap, ymap = dg.axes(svg, X0, y, PW, PH, (Ns[0] / 1.15, Ns[-1] * 1.9, "log"), (0.18, 0.44), "grid cells N over x+ in [0, 20] (SH02: 9600)", "M_c (a)", xfmt=lambda v: f"{int(v)}", yfmt=lambda v: f"{v:.2f}")
    for row in range(6):
        col = dg.SERIES[row]
        ys = [reading_range(idx[("l", "inf", NIT, N, row)][1])[1] for N in Ns]
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="1.5" points="' + " ".join(f"{xmap(N):.1f},{ymap(v):.1f}" for N, v in zip(Ns, ys)) + '"/>')
        for N, v in zip(Ns, ys):
            dg.marker(svg, "circle", xmap(N), ymap(v), col, f"row {row + 1}, N = {N}: M_c = {v:.5f}")
        dg.marker(svg, "diamond", xmap(9600) + 3 * row - 7, ymap(SH02_ROWS[row][4]), col, f"row {row + 1}: [SH02] M = {SH02_ROWS[row][4]}")
        if ch:
            svg.add(f'<line x1="{xmap(Ns[-1] * 1.4):.1f}" y1="{ymap(ch[row]["M_end"]):.1f}" x2="{xmap(Ns[-1] * 1.8):.1f}" y2="{ymap(ch[row]["M_end"]):.1f}" stroke="{col}" stroke-width="4"/>')
    dg.legend(svg, X0 + PW, y - 10, [(f"row {r + 1}", dg.SERIES[r]) for r in range(6)])
    try:
        commit = subprocess.check_output(["git", "-C", here, "rev-parse", "--short", "HEAD"], text=True).strip()
    except (subprocess.SubprocessError, OSError):
        commit = "?"
    height = dg.footnote(svg, [f"sh02_second_code.py {commit}", "chain #41", "raw I245-dh610"], dg.host_specs(),
                         ["the last live node of each column is the unresolved layer (planted overshoot +4.5 % to +52 %), not a mass"], y + PH + 70,
                         repo_url="https://github.com/nmoinvaz/negative-mass")
    open(out, "w").write(svg.finish(height))
    print("wrote", out)


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        return 0
    cmd, opts = a[0], {x.split("=", 1)[0].lstrip("-"): x.split("=", 1)[1] for x in a[1:] if "=" in x}
    mut = opts.get("mutate")
    if mut and mut not in MUTATIONS and mut not in READ_MUT:
        sys.exit(f"unknown mutation {mut}; known: {', '.join(list(MUTATIONS) + list(READ_MUT))}")
    if cmd == "planted":
        return planted_cmd(set(opts["only"].split(",")) if "only" in opts else None, mut)
    if cmd == "run":
        run_cmd(int(opts["row"]), int(opts["N"]), float(opts.get("xminus", 10.0)), float(opts.get("exc", "inf")), opts.get("variant", "l"), int(opts.get("nit", NIT)), opts.get("out"), mut)
        return 0
    if cmd == "read":
        return read_cmd(opts["runs"], opts.get("chain"), mut)
    if cmd == "coincide":
        coincide_cmd(opts["runs"])
        return 0
    if cmd == "graph":
        graph_cmd(opts["runs"], opts.get("chain"), opts["out"])
        return 0
    sys.exit("commands: planted, run, read")


if __name__ == "__main__":
    sys.exit(main())
