#!/usr/bin/env python3
"""An M-AdS wormhole on #217's double-null kernel with a boundary at the AdS end (#244): the kernel and potential (evolve.py, evolve_potential.py, dn.py,
imported unchanged) on a strip that ends at a timelike boundary line at a finite tortoise coordinate (the AdS end, cut off at rho_b < 0).
Design, derivation, results and what fails: evolve_mads.md.

    evolve_mads.py check [--only=ID,ID] [--mutate=NAME]      the declared checks (R1 R2 W1 B1 B2 B3 LR B4); exit 1 if one fails
    evolve_mads.py variants                                  the development table: every boundary closure tried, static order and the growth rate of the seed
    evolve_mads.py wb --c=C --rho_b=R                        the cutoff problem's growth rate W_b and #218's W (1D shooting)

Units b = 1, 8 pi G = 1, D = 4, eps = -1.  Node (i, j) is at x+ = i h, x- = j h; t = (x+ + x-)/sqrt2 is the member's Killing time (e^{-f} = A) and
l = (x+ - x-)/sqrt2 its tortoise coordinate.  The grid has ONE data ray, x- = 0, from the boundary corner (node (0, 0), l = l_b) to large l; the boundary line
is i = j.  The observer (rho = 1, l = 0) is at i - j = m.  Exit status 1 when a check fails (a mutated run is meant to exit 1).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "wormhole_evolution"))
import evolve as ev                # noqa: E402
import evolve_potential as ep      # noqa: E402

SQ2 = math.sqrt(2.0)
MUT = None                          # --mutate=NAME; names in MUTATIONS
MUTATIONS = ("bc_dirichlet", "bc_phi_sign", "bc_f_sign", "rb_off")
RHO_C = 1.0
EPS = np.array([-1.0])
THETA = float(os.environ.get("MADS_THETA", "0.2"))      # relaxation of f toward its constraint value
BC_F = os.environ.get("MADS_BC_F", "dirichlet")      # 'dirichlet': f at the boundary nodes = the member's; 'normal': the normal-derivative relation (Gnormal)


def mut(name):
    return MUT == name


# --------------------------------------------------------------------------------------------------------------------
# geometry: the boundary line in the double-null grid
# --------------------------------------------------------------------------------------------------------------------
def phi_member(r):
    """phi of the member on the AdS side as a function of the areal radius, rho = -sqrt(r^2 - 1)."""
    return SQ2 * np.arctan(-np.sqrt(np.maximum(r * r - 1.0, 0.0)))


class Geom:
    """Member c; the boundary line at rho_b < 0, l_b = -int_{rho_b}^{rho_c} drho / A, rho_c = 1 the observer (l = 0).
    The node (i, j) has l = l_b + (i - j) h / sqrt2.  The observer is at i - j = m, so h = sqrt2 |l_b| / m.
    kind 'ads': pure AdS, phi = phi_b = -pi/sqrt2 (V' = 0 there), r = cot(kap (l - l*)) / kap, kap = sqrt(2c); rho_b is then the areal radius of the cutoff."""

    def __init__(self, c, rho_b, m, kind="member", rho_c=RHO_C):
        from scipy.integrate import quad
        self.mem = ep.Member(c)
        self.c, self.rho_b, self.m, self.kind, self.rho_c = float(c), float(rho_b), int(m), kind, float(rho_c)
        self.kap = math.sqrt(2.0 * self.c)
        if kind == "member":
            self.lb = -quad(lambda r: 1.0 / self.mem.A(r), rho_b, self.rho_c, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
            self.Rb = float(self.mem.R(rho_b))
            self.phi_ref = phi_member
            self.linf = self.lb - quad(lambda r: 1.0 / self.mem.A(r), -np.inf, rho_b, epsabs=1e-14, epsrel=1e-12, limit=200)[0] if self.c > 0 else -1e9
        else:
            self.lstar = -math.atan2(1.0, self.kap) / self.kap          # r(l = 0) = 1
            self.Rb = float(rho_b)
            self.lb = self.lstar + math.atan2(1.0, self.kap * self.Rb) / self.kap
            self.linf = self.lstar
            self.phi_ref = lambda r: -math.pi / SQ2 * np.ones_like(np.asarray(r, float))
        self.h = SQ2 * abs(self.lb) / self.m
        self.fb = float(self.member_nodes(np.array([self.lb]))[1, 0])

    def lnode(self, k):
        return self.lb + np.asarray(k, float) * self.h / SQ2

    def member_nodes(self, ls):
        """(r, f, phi) of the static member (or AdS) at tortoise coordinates ls."""
        ls = np.asarray(ls, float)
        if self.kind == "member":
            rho, A, f = ev.tortoise_rho(self.mem, self.rho_c, ls)
            return np.array([self.mem.R(rho), f, self.mem.phi(rho)])
        s = np.sin(self.kap * (ls - self.lstar))
        r = np.cos(self.kap * (ls - self.lstar)) / (self.kap * s)
        return np.array([r, 2.0 * np.log(s), -math.pi / SQ2 * np.ones_like(ls)])

    def ray(self, N):
        """the data on the ray x- = 0: nodes (i, 0), i = 0..N, at l = l_b + i h / sqrt2 (the last node of the left end is the boundary corner)."""
        U = self.member_nodes(self.lnode(np.arange(N + 1)))
        U[0, 0] = self.Rb                                                  # the corner is on the line r = R_b exactly
        return U


# --------------------------------------------------------------------------------------------------------------------
# the boundary condition and the sweep
# --------------------------------------------------------------------------------------------------------------------
def Phit(u, g):
    """the scalar combination whose normal derivative vanishes at the AdS end: r^2 (phi - phi_member(r)); = sqrt2 Y (1 + O(1/rho^2)) at linear order."""
    return u[0] ** 2 * (u[2] - g.phi_ref(u[0]))


def phi_ref_prime(g, r):
    """d phi_ref / d r of the member on the AdS side (rho = -sqrt(r^2 - 1)): sqrt2 / (1 + rho^2) * (r / rho)."""
    if g.kind != "member":
        return 0.0
    rho = -math.sqrt(max(r * r - 1.0, 1e-300))
    return SQ2 / (1.0 + rho * rho) * (r / rho)


def Gnormal(g, Rb, a, phi, pm, f):
    """f_+ - f_- on the line r = R_b; a = r_+ = -r_-, pm = phi_-; phi_+ - phi_- from the Neumann condition on Phi (d_n Phi = 0, r_n = r_+ - r_- = 2 a).
    From r constant along the line, C_++ = C_-- = 0 and the r_{+-} equation (eps = -1):
        r_+ (f_+ - f_-) = (r/2)(phi_+^2 + phi_-^2) + 2 r_{+-},   r_{+-} = (r_+^2 - e^{-f}/2)/r + V r e^{-f}/2."""
    rn = 2.0 * a
    pn = phi_ref_prime(g, Rb) * rn - 2.0 * rn * (phi - float(g.phi_ref(Rb))) / Rb
    pp = pm + pn
    V = ep.pot(phi, g.c, g.mem.K)[0]
    ef = math.exp(-f)
    sg = -1.0 if mut("bc_f_sign") else 1.0
    return sg * (0.5 * Rb * (pp * pp + pm * pm) + 2.0 * (a * a - 0.5 * ef) / Rb + V * Rb * ef) / a


def column_a_pm(Rb, phi, c0, c1, h):
    """r_+ = -r_- and phi_- at a boundary node from the column nodes c0 (one step back), c1 (two steps back): one-sided, second order."""
    a = -(3.0 * Rb - 4.0 * c0[0] + c1[0]) / (2.0 * h)
    pm = (3.0 * phi - 4.0 * c0[2] + c1[2]) / (2.0 * h)
    return a, pm


def corner_G(g, ray, h):
    """G = f_+ - f_- at the corner node (0, 0): r_+ along the ray (one-sided), phi_- = phi_+ - (phi_+ - phi_-) with phi_+ along the ray."""
    Rb = float(ray[0, 0])
    a = (-3.0 * ray[0, 0] + 4.0 * ray[0, 1] - ray[0, 2]) / (2.0 * h)
    pp = (-3.0 * ray[2, 0] + 4.0 * ray[2, 1] - ray[2, 2]) / (2.0 * h)
    rn = 2.0 * a
    phi = float(ray[2, 0])
    pn = phi_ref_prime(g, Rb) * rn - 2.0 * rn * (phi - float(g.phi_ref(Rb))) / Rb
    return Gnormal(g, Rb, a, phi, pp - pn, float(ray[1, 0])), Rb


def bc_node(g, S, E, E2, E3, GS, h):
    """The new boundary node N = (ib, j+1) and G = f_+ - f_- at it, from S = (ib-1, j) (boundary node, with G_S), E = (ib, j), E2 = (ib, j-1), E3 = (ib+1, j-1).
    r = R_b: the line is the cutoff surface.
    phi: Phi = r^2 (phi - phi_ref(r)) has zero normal derivative at the midpoint M of S N (second order: E and E3 lie on the normal line through M).
    f: the normal derivative G of the note (Gnormal) at M, the mean of G_S and G_N, by the same midpoint rule: f_N = (9 f_E - f_E3 - 3 h G_M)/4 - f_S, iterated.
    The first boundary node (1, 1) is set to the corner's values by `sweep` (no previous row exists)."""
    Rb = g.Rb * (1.0 + 1e-3 if mut("rb_off") else 1.0)
    if BC_F == "conformal":
        return bc_conformal(g, S, E, E2, E3, h, Rb)
    if BC_F == "fixf":
        return bc_conformal(g, S, E, E2, E3, h, Rb, tie=False)
    if BC_F == "constraintE":
        return bc_constraintE(g, S, E, E2, E3, h, Rb)
    if BC_F == "robin":
        return bc_robin(g, S, E, E2, E3, h), 0.0
    if BC_F.startswith("ghost"):
        return bc_ghost(g, S, E, h)
    if BC_F == "line":
        return bc_line(g, S, E, E2, E3, h, Rb)
    if BC_F == "euler":
        return bc_constraintE(g, S, E, E2, E3, h, Rb, euler=True)
    if mut("bc_dirichlet"):
        PN = 0.0
    elif mut("bc_phi_sign"):
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 + Phit(S, g)
    else:
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 - Phit(S, g)
    phiN = float(g.phi_ref(Rb)) + PN / Rb ** 2
    a, pm = column_a_pm(Rb, phiN, E, E2, h)
    if BC_F == "dirichlet":
        f = g.fb + (0.01 if mut("bc_f_sign") else 0.0)
        return np.array([Rb, f, phiN]), 0.0
    f = S[1]
    for _ in range(30):
        GN = Gnormal(g, Rb, a, phiN, pm, f)
        f_new = (9.0 * E[1] - E3[1] - 1.5 * h * (GS + GN)) / 4.0 - S[1]
        if abs(f_new - f) < 1e-14:
            f = f_new
            break
        f = f_new
    GN = Gnormal(g, Rb, a, phiN, pm, f)
    return np.array([Rb, f, phiN]), GN


LINE = {}
PAR_CACHE = {}


def diamond(S, E, W, h, par):
    """the kernel's second-order predictor-corrector diamond (ev.row_step's arithmetic) for one cell, numpy."""
    ncorr = int(par[4])
    SS, EE, WW = S[:, None], E[:, None], W[:, None]
    c = 0.5 * (EE + WW)
    up, um = (EE - SS) / h, (WW - SS) / h
    Nn = EE + WW - SS + h * h * ev.F_np(c, up, um, par, EPS)
    for _ in range(ncorr):
        c = 0.25 * (SS + EE + WW + Nn)
        up = (EE + Nn - SS - WW) / (2 * h)
        um = (WW + Nn - SS - EE) / (2 * h)
        Nn = EE + WW - SS + h * h * ev.F_np(c, up, um, par, EPS)
    return Nn[:, 0]


def bc_robin(g, S, E, E2, E3, h):
    """The boundary node from the falloffs of the perturbations at the AdS end, as three local conditions at the midpoint of S N (E and E3 on its normal line):
    d_n (Delta dr) = 0 (r = beta/Delta + ..., Delta = l - l_inf), d_n df = 0 (e^{-f} Delta^2 -> const), d_n (r^2 dphi) = 0 (source-free scalar); dX = X - X_member(l).
    Explicit and local; the leading errors are O(Delta^2) relative."""
    Um = g.member_nodes(g.lb + np.array([0.0, 1.0, 3.0]) * h / SQ2)
    D = g.lb + np.array([0.0, 1.0, 3.0]) * h / SQ2 - g.linf
    sg = -1.0 if mut("bc_f_sign") else 1.0
    sS, sE, sE3 = D[0] * (S[0] - Um[0, 0]), D[1] * (E[0] - Um[0, 1]), D[2] * (E3[0] - Um[0, 2])
    rN = Um[0, 0] + ((9.0 * sE - sE3) / 4.0 - sS) / D[0] * (1.0 + (1e-3 if mut("rb_off") else 0.0))
    dS, dE, dE3 = S[1] - Um[1, 0], E[1] - Um[1, 1], E3[1] - Um[1, 2]
    fN = Um[1, 0] + sg * ((9.0 * dE - dE3) / 4.0 - dS)
    if mut("bc_dirichlet"):
        PN = 0.0
    elif mut("bc_phi_sign"):
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 + Phit(S, g)
    else:
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 - Phit(S, g)
    phiN = float(g.phi_ref(rN)) + PN / rN ** 2
    return np.array([rN, fN, phiN])


def bc_ghost(g, S, E, h):
    """ghost node W = the member's value there + (parity) x (E's deviation from the member); N from the unchanged diamond update.  BC_F = 'ghost_xyz': the
    parities (o = odd, e = even) of the deviations of r, f, phi."""
    pr, pf, pp = [1.0 if ch == "e" else -1.0 for ch in BC_F[-3:]]
    k = LINE["k"]                                   # E = (ib, j) has k = i - j = ib - j = 1: l = l_b + h/sqrt2; the ghost is at l_b - h/sqrt2
    Um = g.member_nodes(np.array([g.lb + h / SQ2, g.lb - h / SQ2]))
    dE = E - Um[:, 0]
    W = Um[:, 1] + np.array([pr, pf, pp]) * dE
    par = PAR_CACHE.setdefault("par", ev.params(g.mem))
    return diamond(S, E, W, h, par), 0.0




def bc_line(g, S, E, E2, E3, h, Rb):
    """r = R_b, Phi Neumann (as bc_node); f along the boundary line by the constraint-derived ODE f_T = f_+ + f_- = 2 f_+ - G, with f_+ at S one-sided along the old
    row (S, E, Ep), G from Gnormal at S (a = r_+ at S, phi_+ at S one-sided along the row), advanced by Adams-Bashforth 2 (Euler on the first step)."""
    Ep = LINE["Ep"]
    if mut("bc_dirichlet"):
        PN = 0.0
    elif mut("bc_phi_sign"):
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 + Phit(S, g)
    else:
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 - Phit(S, g)
    phiN = float(g.phi_ref(Rb)) + PN / Rb ** 2
    a = (-3.0 * S[0] + 4.0 * E[0] - Ep[0]) / (2.0 * h)
    pp = (-3.0 * S[2] + 4.0 * E[2] - Ep[2]) / (2.0 * h)
    fp = (-3.0 * S[1] + 4.0 * E[1] - Ep[1]) / (2.0 * h)
    rn = 2.0 * a
    phiS = S[2]
    pn = phi_ref_prime(g, Rb) * rn - 2.0 * rn * (phiS - float(g.phi_ref(Rb))) / Rb
    G = Gnormal(g, Rb, a, phiS, pp - pn, S[1])
    sg = -1.0 if mut("bc_f_sign") else 1.0
    F = sg * (2.0 * fp - G)
    prev = LINE.get("F")
    f = S[1] + h * (F if prev is None else 1.5 * F - 0.5 * prev)
    LINE["F"] = F
    return np.array([Rb, f, phiN]), 0.0


def bc_constraintE(g, S, E, E2, E3, h, Rb, euler=False):
    """r = R_b, Phi Neumann (as above); f_N from C_-- = 0 at E, centred on the column (E2, E, N): r_-- + f_- r_- - (r/2) phi_-^2 = 0, solved for f_N."""
    if mut("bc_dirichlet"):
        PN = 0.0
    elif mut("bc_phi_sign"):
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 + Phit(S, g)
    else:
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 - Phit(S, g)
    phiN = float(g.phi_ref(Rb)) + PN / Rb ** 2
    rmm = (Rb - 2.0 * E[0] + E2[0]) / h ** 2
    rm = (Rb - E2[0]) / (2.0 * h)
    pm = (phiN - E2[2]) / (2.0 * h)
    sg = -1.0 if mut("bc_f_sign") else 1.0
    fm = sg * (0.5 * E[0] * pm * pm - rmm) / rm
    if euler:                                   # one-step: f_N = f_E + h f_-(E) (the leapfrog form has a parasitic root that grows)
        return np.array([Rb, E[1] + h * fm, phiN]), 0.0
    fC = E2[1] + 2.0 * h * fm
    return np.array([Rb, S[1] + THETA * (fC - S[1]), phiN]), 0.0


def bc_conformal(g, S, E, E2, E3, h, Rb, tie=True):
    """The boundary node from three conditions: (i) the conformal boundary metric is fixed, e^{-f}/r^2 = e^{-f_b}/R_b^2 (f = f_b + 2 ln(R_b/r));
    (ii) C_-- = r_-- + f_- r_- - (r/2) phi_-^2 = 0 at E, centred on the column (E2, E, N), second order, solved for r_N by iteration (this keeps the constraint
    that the boundary condition would otherwise leak); (iii) Phi = r^2 (phi - phi_ref(r)) has zero normal derivative at the midpoint of S N (as above)."""
    if mut("bc_dirichlet"):
        PN = 0.0
    elif mut("bc_phi_sign"):
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 + Phit(S, g)
    else:
        PN = (9.0 * Phit(E, g) - Phit(E3, g)) / 4.0 - Phit(S, g)
    sg = -1.0 if mut("bc_f_sign") else 1.0
    rN = 2.0 * E[0] - E2[0]
    for _ in range(60):
        fN = g.fb + (sg * 2.0 * math.log(Rb / rN) if tie else (0.01 if mut("bc_f_sign") else 0.0))
        phiN = float(g.phi_ref(rN)) + PN / rN ** 2
        rm = (rN - E2[0]) / (2.0 * h)
        fm = (fN - E2[1]) / (2.0 * h)
        pm = (phiN - E2[2]) / (2.0 * h)
        rn_new = 2.0 * E[0] - E2[0] - h * h * (fm * rm - 0.5 * E[0] * pm * pm)
        if abs(rn_new - rN) < 1e-15 * abs(rN):
            rN = rn_new
            break
        rN = rn_new
    rN = S[0] + THETA * (rN - S[0])             # low-pass: the boundary radius follows the constraint value with a lag
    fN = g.fb + (sg * 2.0 * math.log(Rb / rN) if tie else (0.01 if mut("bc_f_sign") else 0.0))
    phiN = float(g.phi_ref(rN)) + PN / rN ** 2
    return np.array([rN, fN, phiN]), 0.0


def sweep(g, par, ray, N):
    """Row sweep: yields (j, old, new, ib) after the update of row j+1; old = row j, new = row j+1; the valid nodes of the new row are i >= ib = j + 1.
    ray: (3, N+1), the data on x- = 0.  No excision (the kernel's excise flag is 0)."""
    h = g.h
    older = None
    old = np.ascontiguousarray(ray.copy())
    new = np.empty_like(old)
    dold = np.zeros(N + 1, np.uint8)
    dnew = np.zeros(N + 1, np.uint8)
    GS, _ = corner_G(g, ray, h)
    LINE.clear()
    for j in range(N):
        ib = j + 1
        if j == 0:                                  # the first boundary node: the corner's values (the member's boundary nodes are all equal)
            nd = old[:, 0].copy()
        else:
            LINE["Ep"] = old[:, ib + 1] if ib + 1 <= N else old[:, ib]
            LINE["k"] = 1
            nd, GS = bc_node(g, old[:, ib - 1], old[:, ib], older[:, ib], older[:, ib + 1], GS, h)
        new[:, ib] = nd
        dnew[ib] = 0
        ev.row_step(old[:, ib:], new[:, ib:], dold[ib:], dnew[ib:], h, h, par, EPS, 0.05, 1e300, 0)
        yield j, old, new, ib
        if older is None:
            older = np.empty_like(old)
        older, old, new = old, new, older


def obs_state(g):
    """the static member at the observer cell centre (R, P, Q): as ev.Static, Q = rho R / sqrt2 at rho = rho_c."""
    h = g.h
    ls = np.array([-h / SQ2, 0.0, h / SQ2])
    U = g.member_nodes(ls)
    R = 0.25 * (2 * U[0, 1] + U[0, 2] + U[0, 0])
    P = 0.25 * (2 * U[2, 1] + U[2, 2] + U[2, 0])
    Q = g.rho_c * math.sqrt(g.rho_c ** 2 + 1.0) / SQ2 if g.kind == "member" else 0.0
    return R, P, Q


def obs_cell(g, old, new, j):
    """the observer cell of row j (nodes i = j + m, j + m + 1)."""
    k = j + g.m
    return 0.25 * (old[:, k] + old[:, k + 1] + new[:, k] + new[:, k + 1])


def t_obs(g, j):
    return (2 * j + 1.0) * g.h / SQ2


def evolve_dep(g, par, ray, N, Y0=2e-5, tmin=0.0, stop=True, record=False, Ylimit=None, Yref=None, jmax=None):
    """Row sweep; the observer cell's Y = (r - R) - Q (phi - P) against the static member; departure = the first row (t >= tmin) with |Y| >= Y0, fate = sign of Y.
    With Yref (an array over rows) Y is read relative to it: the departure from the tuned run, so that what the tuned run carries (the reflected truncation
    error) cancels.  t_obs(j) = (2j + 1) h / sqrt2 is the time of row j since the corner."""
    Rs, Ps, Qs = obs_state(g)
    dep = None
    rec = [] if record else None
    for j, old, new, ib in sweep(g, par, ray, N):
        if j + g.m + 1 > N:
            break
        cc = obs_cell(g, old, new, j)
        Yraw = (cc[0] - Rs) - Qs * (cc[2] - Ps)
        tj = t_obs(g, j)
        if record:
            rec.append((tj, Yraw))
        Y = Yraw - Yref[j] if Yref is not None else Yraw
        if dep is None and tj >= tmin and abs(Y) >= Y0:
            dep = dict(j=j, T=tj, sign=1 if Y > 0 else -1, Y=float(Y))
            if stop:
                break
        if (Ylimit is not None and abs(Yraw) > Ylimit) or (jmax is not None and j + 1 >= jmax):
            break
    return dict(dep=dep, rec=rec, rows=j + 1)


def static_error(g, N, J):
    """max |G - exact member| over the valid nodes of rows 1..J (static data on the ray), separately for r, f, phi."""
    par = ev.params(g.mem)
    ray = g.ray(N)
    U = g.member_nodes(g.lnode(np.arange(N + 1)))                         # index k = i - j
    err = np.zeros(3)
    for j, old, new, ib in sweep(g, par, ray, N):
        if j + 1 > J:
            break
        i = np.arange(ib, N + 1)
        d = np.abs(new[:, ib:] - U[:, i - (j + 1)])
        err = np.maximum(err, d.max(axis=1))
    return err


# --------------------------------------------------------------------------------------------------------------------
# planted case: a test scalar reflected off the boundary in pure AdS (phi = phi_b, V' = 0, V = -6c), against the exact reflection
# --------------------------------------------------------------------------------------------------------------------
def ads_reflection(Rb, m, w=0.2, a=1e-6, c=0.5, lc_off=0.3, kp_off=0.5, Tend=1.9, bcf=None):
    """AdS vacuum A = 1 + 2c r^2, tortoise l, r = cot(kap (l - l*)) / kap, kap = sqrt(2c); a conformally coupled scalar (m^2 l_AdS^2 = -2) has u = r dphi obeying
    u_tt = u_ll exactly, and the source-free (Dirichlet at l*) solution is u = F(t + sigma) - F(t - sigma), sigma = l - l*.  Data on the ray x- = 0: u = F(2 l - l_b - l*)
    (a Gaussian of width w centred lc_off right of the cutoff line, so that only the reflected pulse reaches the probe).  The code evolves phi on the strip cut at the
    areal radius Rb; the probe is the cell at l = l_b + kp_off.  Returns the time series (t, u_code, u_exact); u_code = r dphi at the cell centre.
    The domain stays clear of the centre r = 0 (l* + pi/2/kap): the ray ends at l = (t + l_p + l_b)/2 < 0.78."""
    global BC_F
    old_bcf = BC_F
    if bcf is not None:
        BC_F = bcf
    try:
        g = Geom(c, Rb, m, kind="ads")
        h = g.h
        kp = int(round(kp_off * SQ2 / h))
        J = int((Tend * SQ2 / h - kp) / 2.0)
        N = J + kp + 4
        ray = g.ray(N)
        li = g.lnode(np.arange(N + 1))
        z0 = 2.0 * (g.lb + lc_off) - g.lb - g.lstar
        Fz = lambda z: a * np.exp(-((z - z0) / w) ** 2)
        ray[2] = ray[2] + Fz(2.0 * li - g.lb - g.lstar) / ray[0]
        par = ev.params(g.mem)
        phib = -math.pi / SQ2
        t_l, u_l = [], []
        for j, old, new, ib in sweep(g, par, ray, N):
            if j >= J:
                break
            cc = 0.25 * (old[:, j + kp] + old[:, j + kp + 1] + new[:, j + kp] + new[:, j + kp + 1])
            t = (2 * j + 1 + kp) * h / SQ2
            t_l.append(t)
            u_l.append(cc[0] * (cc[2] - phib))
        t_a, u_a = np.array(t_l), np.array(u_l)
        lp = g.lb + kp * h / SQ2
        u_ex = Fz(t_a + lp - g.lstar) - Fz(t_a - lp + g.lstar)
        return t_a, u_a, u_ex, g
    finally:
        BC_F = old_bcf


def ads_cutoff_exact(g, t, lp, a=1e-6, w=0.2, lc_off=0.3):
    """The exact reflection off the cutoff itself: u = F(t + sigma) + G(t - sigma), sigma = l - l*, with the condition d_l (r u) = 0 at l_b, i.e.
    u_l = (A/r) u = k u with k = (1 + 2c R_b^2) / R_b.  G solves G' + k G = F'(s + 2 sigma_b) - k F(s + 2 sigma_b) (an ODE in s = t - sigma_b, solved
    here by an integrating factor on a fine grid; it shares nothing with the grid code)."""
    from scipy.integrate import solve_ivp
    sb = g.lb - g.lstar
    k = (1.0 + 2.0 * g.c * g.Rb ** 2) / g.Rb
    z0 = 2.0 * (g.lb + lc_off) - g.lb - g.lstar
    F = lambda z: a * np.exp(-((z - z0) / w) ** 2)
    Fp = lambda z: F(z) * (-2.0 * (z - z0) / w ** 2)
    rhs = lambda s, G: -k * G + Fp(s + 2 * sb) - k * F(s + 2 * sb)
    s0 = float(t.min()) - 3.0 * w - 2 * sb - lp + g.lstar
    s_end = float(t.max()) - (lp - g.lstar) + 1e-9
    sol = solve_ivp(rhs, [s0, s_end], [0.0], method="Radau", rtol=1e-11, atol=1e-16, dense_output=True)
    Gv = sol.sol(t - (lp - g.lstar))[0]
    return F(t + lp - g.lstar) + Gv


def pulse_ray(g, N, A, xc, w):
    """The member on the ray x- = 0 plus a Gaussian pulse A (G(s) - G(0)) in phi, s = x+ measured from the corner, with the constraint C_++ = 0 solved for the
    change of r by RK4 on the deviation (as ev.member_rays does for its rays): exactly the member at A = 0."""
    ray = g.ray(N)
    if A == 0.0:
        return ray
    h = g.h
    s = np.arange(N + 1) * h
    gc = lambda ss: np.exp(-((ss - xc) / w) ** 2)
    g0 = math.exp(-(xc / w) ** 2)
    ray[2] = ray[2] + A * (gc(s) - g0)

    def at(ss):
        l = g.lb + ss / SQ2
        rho, Av, _ = ev.tortoise_rho(g.mem, g.rho_c, l)
        R = g.mem.R(rho)
        ph0s = (SQ2 / (rho * rho + 1.0)) * Av / SQ2
        ps = ph0s + A * (-2.0 * (ss - xc) / w ** 2) * gc(ss)
        return R, ph0s, ps, -g.mem.Ap(rho) / SQ2
    Rn, ph0n, psn, fsn = at(s)
    Rh, ph0h, psh, fsh = at(s[:-1] + 0.5 * h)
    S0, Sh = 0.5 * Rn * (psn ** 2 - ph0n ** 2), 0.5 * Rh * (psh ** 2 - ph0h ** 2)
    Q0, Qh = 0.5 * psn ** 2, 0.5 * psh ** 2
    dl, dv = np.zeros(N + 1), np.zeros(N + 1)

    def dd(y, S, Q, fq):
        return (y[1], S + Q * y[0] - fq * y[1])
    for i in range(N):
        y = (dl[i], dv[i])
        k1 = dd(y, S0[i], Q0[i], fsn[i])
        k2 = dd((y[0] + 0.5 * h * k1[0], y[1] + 0.5 * h * k1[1]), Sh[i], Qh[i], fsh[i])
        k3 = dd((y[0] + 0.5 * h * k2[0], y[1] + 0.5 * h * k2[1]), Sh[i], Qh[i], fsh[i])
        k4 = dd((y[0] + h * k3[0], y[1] + h * k3[1]), S0[i + 1], Q0[i + 1], fsn[i + 1])
        dl[i + 1] = y[0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        dv[i + 1] = y[1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    ray[0] = ray[0] + dl
    return ray


# --------------------------------------------------------------------------------------------------------------------
# the 1D problem (shares polar.py's radial equation and the throat arc; nothing of the double-null code)
# --------------------------------------------------------------------------------------------------------------------
def _polar():
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/nm_i244_numba")
    import polar
    import stability as st
    return polar, st


def W_cutoff(c, rho_b, mode, W0):
    """Growth rate of the cutoff problem: the radial equation of #212/#218 for Y(rho) from rho_b (mode 'neu': Y' = 0, the source-free condition at the cutoff;
    'dir': Y = 0), through the throat by the complex arc of polar.py, matched at rho = 1 to the solution that decays at +infinity."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    polar, st = _polar()
    fam = st.Fam(c, "R2")
    p = polar.RES["R2"]

    def mism(W):
        s = np.array([0.0, 1.0]) if mode == "dir" else np.array([1.0, 0.0])
        f = polar.rhs_rho(fam, W)
        d, rtol = p["delta"], p["rtol"]
        r = rho_b
        while r < -d - 1e-12:
            r2 = min(-d, r + max(2.0, abs(r) * 0.5))
            sol = solve_ivp(f, [r, r2], s, method="DOP853", rtol=rtol, atol=[1e-30, 1e-30])
            s = sol.y[:, -1]
            s = s / np.hypot(*s)
            r = r2
        sol = solve_ivp(lambda th, y: st.rhs_arc(fam, W, d)(th, y), [np.pi, 0.0], [s[0] + 0j, s[1] + 0j], method="DOP853", rtol=rtol, atol=1e-30)
        Yc, Yrc = sol.y[:, -1]
        s0 = np.array([d, Yc.real, (Yrc * fam.A(d)).real])
        s0[1:] /= np.hypot(s0[1], s0[2])
        stop = st.make_ev(lambda x, ss: ss[0] - 1.0, 1, True)
        s1, _, _ = st.run_chunks(st.rhs_x(fam, W), s0, +1, W, rtol, [1e-12, 1e-30, 1e-30], stop, None)
        fam.res = dict(rtol=p["rtol"], rmax0=p["rmax0"], rmaxW=p["rmaxW"], delta=p["delta"])
        _, Yr, Yrx, _ = st.right_solution(fam, W, 1.0)
        return s1[1] * Yrx - s1[2] * Yr
    return brentq(mism, W0 * 0.7, W0 * 1.3, xtol=1e-12, rtol=1e-12)


def W_218(c, W0):
    """#218's M-AdS root (Dirichlet at the AdS end, series start at |rho| >= max(100, ...)) by polar.mads_mismatch, R2 settings, near W0."""
    from scipy.optimize import brentq
    polar, st = _polar()
    fam = st.Fam(c, "R2")
    p = polar.RES["R2"]
    return brentq(lambda W: polar.mads_mismatch(fam, W, p), W0 * (1 - 2e-3), W0 * (1 + 2e-3), xtol=1e-14, rtol=1e-13)


# --------------------------------------------------------------------------------------------------------------------
# growth rate of the seed, linear response, constraint diagnostic
# --------------------------------------------------------------------------------------------------------------------
def run_untuned(c, rho_b, m, Tend, Ylimit=0.05):
    g = Geom(c, rho_b, m)
    h = g.h
    J = int(Tend / (SQ2 * h))
    N = J + m + 4
    r = evolve_dep(g, ev.params(g.mem), g.ray(N), N, Y0=1e300, stop=False, record=True, Ylimit=Ylimit, jmax=J)
    rec = np.array(r["rec"])
    return g, rec[:, 0], rec[:, 1]


def fit_rate(t, Y, t0, t1):
    """slope of ln|Y| over t0 <= t <= t1 (least squares); None if Y changes sign there."""
    sel = (t >= t0) & (t <= t1) & np.isfinite(Y)
    if sel.sum() < 10 or np.sign(Y[sel]).min() != np.sign(Y[sel]).max():
        return None
    return float(np.polyfit(t[sel], np.log(np.abs(Y[sel])), 1)[0])


def linear_response(c, rho_b, m, Tend, Ap=1e-6, xc=1.0, w=0.3):
    """the odd part (in the sign of the pulse) of Y on the observer: a compact pulse on the ray, the constraint solved for r; the truncation seed cancels."""
    g = Geom(c, rho_b, m)
    h = g.h
    J = int(Tend / (SQ2 * h))
    N = J + m + 4
    par = ev.params(g.mem)
    Ys = {}
    for sgn in (1, -1):
        r = evolve_dep(g, par, pulse_ray(g, N, sgn * Ap, xc, w), N, Y0=1e300, stop=False, record=True, jmax=J)
        rec = np.array(r["rec"])
        t, Ys[sgn] = rec[:, 0], rec[:, 1]
    return t, 0.5 * (Ys[1] - Ys[-1])


def constraint_ratio(c, rho_b, m, Tobs):
    """C_-- = r_-- + f_- r_- - (r/2) phi_-^2 on the observer's column at time Tobs (second differences over rows j-1, j, j+1), minus the same on the exact member's
    nodes (the grid's own truncation), against |Y| there.  Zero for a perturbation that satisfies the constraint."""
    g = Geom(c, rho_b, m)
    h = g.h
    j0 = int(Tobs / (SQ2 * h))
    N = j0 + m + 6
    par = ev.params(g.mem)
    ray = g.ray(N)
    U = g.member_nodes(g.lnode(np.arange(N + 1)))
    rows = {}
    for j, old, new, ib in sweep(g, par, ray, N):
        rows[j + 1] = new.copy()
        rows.pop(j - 2, None)
        if j + 1 == j0 + 1:
            break
    i = j0 + m

    def Cmm(u0, u1, u2):
        rm, rmm = (u2[0] - u0[0]) / (2 * h), (u2[0] - 2 * u1[0] + u0[0]) / h ** 2
        fm, pm = (u2[1] - u0[1]) / (2 * h), (u2[2] - u0[2]) / (2 * h)
        return rmm + fm * rm - 0.5 * u1[0] * pm ** 2
    num = Cmm(rows[j0 - 1][:, i], rows[j0][:, i], rows[j0 + 1][:, i])
    ex = Cmm(U[:, i - (j0 - 1)], U[:, i - j0], U[:, i - (j0 + 1)])
    Rs, Ps, Qs = obs_state(g)
    cc = obs_cell(g, rows[j0], rows[j0 + 1], j0)
    Y = (cc[0] - Rs) - Qs * (cc[2] - Ps)
    return num - ex, Y


def constraint_ratio_plain(c=-1.5, h=0.01, X=16.0, Tobs=14.0):
    """The same measure of C_-- on #217's unchanged two-ray rectangle at a black universe (c = -1.5, where the nonlinear code reproduces #212's W): the control for B4."""
    mem = ep.Member(c)
    N = int(round(X / h))
    d = ev.member_rays(mem, 1.0, N, h)
    par = ev.params(mem)
    G, dead = ev.run_grid(d, par, rcut=0.05, fcut=1e300)
    st = ev.Static(mem, 1.0, N, h)
    j0 = int(round(Tobs / (SQ2 * h)))
    i = j0
    ks = np.arange(-N, N + 1)
    rho, A, f = ev.tortoise_rho(mem, 1.0, ks * h / SQ2)
    U = np.array([mem.R(rho), f, mem.phi(rho)])

    def Cmm(u0, u1, u2):
        rm, rmm = (u2[0] - u0[0]) / (2 * h), (u2[0] - 2 * u1[0] + u0[0]) / h ** 2
        fm, pm = (u2[1] - u0[1]) / (2 * h), (u2[2] - u0[2]) / (2 * h)
        return rmm + fm * rm - 0.5 * u1[0] * pm ** 2
    num = Cmm(G[:, i, j0 - 1], G[:, i, j0], G[:, i, j0 + 1])
    ex = Cmm(U[:, i - (j0 - 1) + N], U[:, i - j0 + N], U[:, i - (j0 + 1) + N])
    cc = 0.25 * (G[:, j0, j0] + G[:, j0 + 1, j0] + G[:, j0, j0 + 1] + G[:, j0 + 1, j0 + 1])
    Y = ev.Ycell(cc, st, N)
    return num - ex, Y


# --------------------------------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------------------------------
RESULTS = []
ONLY = None
W218_STORED = {0.5: 1.7097870029, 3.0: 5.2037281506}      # polar.md Sec. 4
A_STAR_217 = -7.041130273137242e-07                       # evolve_families.md, development record: evolve.py job --c=-1.5 --h=0.01, lo
CFG = {0.5: dict(rho_b=-6.0, ms=(512, 1024, 2048), tchk=3.0, m_rate=1024, T_rate=9.0, win=(7.0, 9.0), Wtol=5e-5),
       3.0: dict(rho_b=-3.0, ms=(1024, 2048, 4096), tchk=0.8, m_rate=2048, T_rate=3.0, win=(2.0, 3.0), Wtol=2e-3)}
ORDER_LO, ORDER_HI = 1.75, 2.25
RATE_TOL = 0.015


def check(cid, text, ok, detail=""):
    ok = None if ok is None else bool(ok)
    RESULTS.append((cid, ok))
    tag = "SKIP" if ok is None else ("pass" if ok else "FAIL")
    print(f"[{tag}] {cid}: {text}" + (f"  ({detail})" if detail else ""), flush=True)


def want(cid):
    return ONLY is None or cid.split(".")[0] in ONLY or cid in ONLY


def check_R1():
    if not want("R1"):
        return
    for c, W in W218_STORED.items():
        w = W_218(c, W)
        check(f"R1.c{c}", f"#218's M-AdS root through polar.py (R2 settings) against polar.md Sec. 4: {w:.10f} vs {W}", abs(w / W - 1) <= 1e-9, f"rel {abs(w / W - 1):.1e}, bar 1e-9")


def check_R2():
    if not want("R2"):
        return
    import tempfile
    import time as _t
    t0 = _t.time()
    d = tempfile.mkdtemp(prefix="i244_r2_")
    ok = ev.job(-1.5, 0.01, d)
    summ = json.load(open(os.path.join(d, "summary.json")))
    rel = abs(summ["lo"] / A_STAR_217 - 1)
    check("R2", f"evolve.py job --c=-1.5 --h=0.01, unchanged: lo = {summ['lo']!r} vs {A_STAR_217!r}", ok and rel <= 1e-9, f"rel {rel:.1e}, bar 1e-9, {_t.time() - t0:.0f} s")


def check_W1():
    if not want("W1"):
        return
    for c, cfg in CFG.items():
        rb = cfg["rho_b"]
        W218v = W218_STORED[c]
        wn = W_cutoff(c, rb, "neu", W218v)
        wd = W_cutoff(c, rb, "dir", W218v)
        check(f"W1.c{c}.neu", f"cutoff problem (Y' = 0 at rho_b = {rb}): W_b = {wn:.8f} against #218's {W218v}", abs(wn / W218v - 1) <= cfg["Wtol"], f"rel {abs(wn / W218v - 1):.1e}, bar {cfg['Wtol']:g}")
        check(f"W1.c{c}.dirctl", f"control, Y = 0 at the cutoff: W = {wd:.8f}, must differ from #218's by >= 1%", abs(wd / W218v - 1) >= 0.01, f"rel {abs(wd / W218v - 1):.1e}")


def check_B1():
    if not want("B1"):
        return
    for c, cfg in CFG.items():
        errs = []
        for m in cfg["ms"]:
            g = Geom(c, cfg["rho_b"], m)
            J = int(cfg["tchk"] / (SQ2 * g.h))
            errs.append(static_error(g, J + m + 4, J))
        errs = np.array(errs)
        ords = np.log2(errs[:-1] / errs[1:])
        okord = bool(np.all((ords >= ORDER_LO) & (ords <= ORDER_HI)))
        check(f"B1.c{c}.order", f"static member, t <= {cfg['tchk']}, m = {cfg['ms']}: orders of max|r|, |f|, |phi| error {np.round(ords, 3).tolist()}", okord, f"bar [{ORDER_LO}, {ORDER_HI}]")
        check(f"B1.c{c}.size", f"static member, error at the finest m: {errs[-1].tolist()}", bool(errs[-1].max() <= 1e-4), "bar 1e-4")


def check_B2():
    if not want("B2"):
        return
    errc, errt = {}, {}
    for Rb in (5.0, 10.0, 20.0):
        for m in (256, 512, 1024):
            t, u, ue, g = ads_reflection(Rb, m, bcf="dirichlet")
            lp = g.lb + int(round(0.5 * SQ2 / g.h)) * g.h / SQ2
            uc = ads_cutoff_exact(g, t, lp)
            errc[(Rb, m)] = np.abs(u - uc).max() / 1e-6
            errt[(Rb, m)] = np.abs(u - ue).max() / 1e-6
    e = [errc[(10.0, m)] for m in (256, 512, 1024)]
    check("B2a.acc", f"test scalar in pure AdS, cutoff R_b = 10, against the exact reflection off the cutoff: error/peak at m = 256, 512, 1024: {np.round(e, 5).tolist()}", e[2] <= 0.02, "bar 2% at m = 1024")
    check("B2a.order", f"the same, order of convergence m = 512 -> 1024: {math.log2(e[1] / e[2]):.2f}", math.log2(e[1] / e[2]) >= ORDER_LO, f"bar >= {ORDER_LO}")
    et = [errt[(Rb, 1024)] for Rb in (5.0, 10.0, 20.0)]
    check("B2b", f"against the true (source-free) reflection at r = infinity: error/peak at R_b = 5, 10, 20 (m = 1024): {np.round(et, 4).tolist()}; the cutoff error falls by {et[0] / et[1]:.1f} and {et[1] / et[2]:.1f}",
          et[0] / et[1] >= 3.0 and et[1] / et[2] >= 3.0, "bar >= 3 per doubling of R_b")


def check_B3():
    if not want("B3"):
        return
    for c, cfg in CFG.items():
        g, t, Y = run_untuned(c, cfg["rho_b"], cfg["m_rate"], cfg["T_rate"])
        rate = fit_rate(t, Y, *cfg["win"])
        Wb = W_cutoff(c, cfg["rho_b"], "neu", W218_STORED[c])
        if rate is None:
            check(f"B3.c{c}", f"growth rate of Y at the observer from the truncation seed, t in {cfg['win']}: no one-signed growth; W_b = {Wb:.5f}", False, "Y changes sign in the window")
        else:
            check(f"B3.c{c}", f"growth rate of Y at the observer from the truncation seed, t in {cfg['win']}, m = {cfg['m_rate']}: {rate:.4f}; W_b = {Wb:.5f}", abs(rate / Wb - 1) <= RATE_TOL, f"rel {rate / Wb - 1:+.3f}, bar {RATE_TOL}")


def check_B3x():
    """added after the design: the same rate at c = 0 (Ellis, the wall needs no stress: a control that must pass) and at small c (the trend)."""
    if not want("B3"):
        return
    W0s = {0.0: 1.1819, 0.1: 1.2643, 0.2: 1.3591, 0.3: 1.4400}
    rows = []
    for c, W0 in W0s.items():
        g, t, Y = run_untuned(c, -6.0, 1024, 9.0)
        rate = fit_rate(t, Y, 5.0, 8.0)
        Wb = W_cutoff(c, -6.0, "neu", W0)
        rows.append((c, rate, Wb))
        if c == 0.0:
            check("B3c0", f"control, c = 0 (Ellis), rho_b = -6, m = 1024, t in [5, 8]: rate {rate:.5f}, cutoff problem W_b = {Wb:.5f}", rate is not None and abs(rate / Wb - 1) <= RATE_TOL, f"rel {rate / Wb - 1:+.1e}, bar {RATE_TOL}")
    print("[diag] B3x: c, strip rate, cutoff W_b, relative difference (rho_b = -6, m = 1024, t in [5, 8]):")
    for c, rate, Wb in rows:
        print(f"         c = {c:<4} rate {rate:.4f}  W_b {Wb:.4f}  rel {rate / Wb - 1:+.3f}", flush=True)


def check_LR():
    if not want("LR"):
        return
    c, cfg = 0.5, CFG[0.5]
    t, odd = linear_response(c, cfg["rho_b"], cfg["m_rate"], cfg["T_rate"])
    rate = fit_rate(t, odd, *cfg["win"])
    Wb = W_cutoff(c, cfg["rho_b"], "neu", W218_STORED[c])
    check("LR", f"linear response of Y to a +- 1e-6 pulse (odd part), t in {cfg['win']}: rate {rate if rate is None else round(rate, 4)}; W_b = {Wb:.5f}", rate is not None and abs(rate / Wb - 1) <= RATE_TOL,
          "" if rate is None else f"rel {rate / Wb - 1:+.3f}, bar {RATE_TOL}")


def check_B4():
    if not want("B4"):
        return
    dCp, Yp = constraint_ratio_plain()
    print(f"[diag] B4c: the same measure on #217's unchanged kernel at c = -1.5 (no boundary), t = 14: C_-- {dCp:.3e}, Y {Yp:.3e}, ratio {dCp / Yp:+.4f}", flush=True)
    print("[diag] B4: C_-- (grid minus the exact member's grid) on the observer's column, against Y there (zero for a perturbation that satisfies the constraint):", flush=True)
    for c, Ts in ((0.5, (4.0, 6.0, 8.0)), (0.0, (5.0, 7.0))):
        for T in Ts:
            dC, Y = constraint_ratio(c, -6.0, 1024, T)
            print(f"         c = {c} (rho_b = -6, m = 1024), t = {T}: C_-- {dC:+.3e}, Y {Y:+.3e}, ratio {dC / Y:+.3f}", flush=True)


def checks_main(argv):
    global MUT, ONLY
    for a in argv:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
            if MUT not in MUTATIONS:
                sys.exit(f"unknown mutation {MUT}; known: {MUTATIONS}")
        if a.startswith("--only="):
            ONLY = set(a.split("=", 1)[1].split(","))
    for f in (check_R1, check_R2, check_W1, check_B1, check_B2, check_B3, check_B3x, check_LR, check_B4):
        f()
    bad = [cid for cid, ok in RESULTS if ok is False]
    print(f"\n{sum(1 for _, o in RESULTS if o)} of {sum(1 for _, o in RESULTS if o is not None)} checks pass" + (f"; failing: {', '.join(bad)}" if bad else "") + (f"; mutation {MUT}" if MUT else ""))
    return 1 if bad else 0


# --------------------------------------------------------------------------------------------------------------------
# the development table: every boundary closure tried
# --------------------------------------------------------------------------------------------------------------------
VARIANTS = [("dirichlet", {}), ("normal", {}), ("conformal", {"MADS_THETA": 1.0}), ("conformal", {"MADS_THETA": 0.1}), ("fixf", {}), ("constraintE", {"MADS_THETA": 1.0}),
            ("constraintE", {"MADS_THETA": 0.05}), ("euler", {}), ("line", {}), ("robin", {}), ("ghost_eoo", {}), ("ghost_eee", {})]


def variants_main():
    global BC_F, THETA
    c, rb = 0.5, -6.0
    Wb = W_cutoff(c, rb, "neu", W218_STORED[c])
    print(f"c = {c}, rho_b = {rb}; the cutoff problem's W_b = {Wb:.5f}; static t <= 3 at m = 512, 1024, 2048; growth rate of the seed at m = 1024, t in [7, 9] (or the last window before |Y| = 0.05)")
    print(f"{'closure':>22}  {'static orders (max err, m=2048)':>34}  {'rate':>8}")
    for name, kw in VARIANTS:
        BC_F, THETA = name, kw.get("MADS_THETA", 0.2)
        label = name + (f"(theta={THETA})" if "MADS_THETA" in kw else "")
        try:
            errs = []
            for m in (512, 1024, 2048):
                g = Geom(c, rb, m)
                J = int(3.0 / (SQ2 * g.h))
                with np.errstate(all="ignore"):
                    errs.append(static_error(g, J + m + 4, J))
            errs = np.array(errs)
            if not np.all(np.isfinite(errs)) or errs.max() > 1.0:
                st = "unstable"
            else:
                st = f"{np.round(np.log2(errs[:-1] / errs[1:]).min(axis=1), 2).tolist()}  {errs[-1].max():.1e}"
        except Exception as e:                                     # an overflow is an unstable closure
            st = "unstable (" + type(e).__name__ + ")"
        try:
            with np.errstate(all="ignore"):
                g, t, Y = run_untuned(c, rb, 1024, 9.0)
            r = fit_rate(t, Y, max(t[-1] - 2.0, 3.0), t[-1])
            rs = "none" if r is None else f"{r:.3f}"
        except Exception as e:
            rs = "unstable (" + type(e).__name__ + ")"
        print(f"{label:>22}  {st:>34}  {rs:>8}", flush=True)
    BC_F, THETA = "dirichlet", 0.2


# --------------------------------------------------------------------------------------------------------------------
# diagnostic added after the design: the linear spectrum of the code's own one-row map about the static member
# --------------------------------------------------------------------------------------------------------------------
def advance(g, par, row, older):
    """One row of the sweep in the index k = i - j: row (3, K+1) is row j, older is row j-1; returns row j+1 (k = 0..K).  The right end is an outflow: the node
    beyond k = K carries the member's value plus the deviation of the node K (nothing is reflected back in at first order).  The static member is a fixed point
    of this map up to the truncation error."""
    K = row.shape[1] - 1
    h = g.h
    new = np.empty_like(row)
    nd, _ = bc_node(g, row[:, 0], row[:, 1], older[:, 2], older[:, 3], 0.0, h)
    new[:, 0] = nd
    ext = MEMBER_K[1] + (row[:, K] - MEMBER_K[0])
    sl_old = np.ascontiguousarray(np.concatenate([row[:, 1:], ext[:, None]], axis=1))       # k = 1 .. K+1
    sl_new = np.empty_like(sl_old)
    sl_new[:, 0] = nd
    dold = np.zeros(sl_old.shape[1], np.uint8)
    dnew = np.zeros(sl_old.shape[1], np.uint8)
    ev.row_step(sl_old, sl_new, dold, dnew, h, h, par, EPS, 0.05, 1e300, 0)
    new[:, 1:K + 1] = sl_new[:, 1:K + 1]
    return new


MEMBER_K = [None, None]


def spectrum_main(c=0.5, rho_b=-4.0, m=256, lmax=3.0, nshow=8):
    g = Geom(c, rho_b, m)
    h = g.h
    K = int((lmax - g.lb) * SQ2 / h)
    par = ev.params(g.mem)
    U = g.member_nodes(g.lnode(np.arange(K + 2)))
    MEMBER_K[0], MEMBER_K[1] = U[:, K].copy(), U[:, K + 1].copy()
    U = U[:, :K + 1]
    n = 3 * (K + 1)
    base = advance(g, par, U, U)
    print(f"c = {c}, rho_b = {rho_b}, m = {m}, h = {h:.5f}, K = {K}, state {2 * n}; fixed-point residual max {np.abs(base - U).max():.2e} (truncation)", flush=True)
    eps = 1e-7
    J1 = np.zeros((n, n))
    for q in range(n):
        s = U.copy()
        s[q // (K + 1), q % (K + 1)] += eps
        J1[:, q] = ((advance(g, par, s, U) - base) / eps).ravel()
    J2 = np.zeros((n, n))
    for k in (2, 3):
        for f in range(3):
            o = U.copy()
            o[f, k] += eps
            J2[:, f * (K + 1) + k] = ((advance(g, par, U, o) - base) / eps).ravel()
    M = np.block([[J1, J2], [np.eye(n), np.zeros((n, n))]])
    w, V = np.linalg.eig(M)
    dt = SQ2 * h
    lam = np.log(w.astype(complex)) / dt
    order = np.argsort(-lam.real)
    print(f"leading eigenvalues (growth rate Re ln mu / dt, Im), of {len(w)}:")
    for q in order[:nshow]:
        print(f"   {lam[q].real:+.5f} {lam[q].imag:+.5f}   |mu| = {abs(w[q]):.8f}")
    real = [q for q in order if abs(lam[q].imag) < 1e-6 * max(1.0, abs(lam[q].real))]
    print("leading real eigenvalues:", [round(float(lam[q].real), 5) for q in real[:6]])
    q0 = real[0] if real else order[0]
    v = V[:n, q0].real.reshape(3, K + 1) if abs(lam[q0].imag) < 1e-6 else None
    if v is not None:
        l = g.lnode(np.arange(K + 1))
        rho, _, _ = ev.tortoise_rho(g.mem, 1.0, l)
        Q = rho * g.mem.R(rho) / SQ2
        Y = v[0] - Q * v[2]
        k0 = int(round(-g.lb * SQ2 / h))
        print("Y(l)/Y(0) of the leading real eigenvector:", {round(x, 1): round(float(Y[int(round((x - g.lb) * SQ2 / h))] / Y[k0]), 3) for x in (-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0) if g.lb < x <= lmax})
    return lam[order]


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    cmd = sys.argv[1]
    if cmd == "check":
        sys.exit(checks_main(sys.argv[2:]))
    if cmd == "variants":
        variants_main()
    elif cmd == "spectrum":
        kw = {a[2:].split("=")[0]: a[2:].split("=")[1] for a in sys.argv[2:] if a.startswith("--")}
        spectrum_main(float(kw.get("c", 0.5)), float(kw.get("rho_b", -4.0)), int(kw.get("m", 256)), float(kw.get("lmax", 3.0)))
    elif cmd == "wb":
        kw = dict(a[2:].split("=") for a in sys.argv[2:] if a.startswith("--"))
        c, rb = float(kw["c"]), float(kw["rho_b"])
        print(f"c = {c}, rho_b = {rb}: W_b(Y' = 0) = {W_cutoff(c, rb, 'neu', W218_STORED[c]):.9f}, W_b(Y = 0) = {W_cutoff(c, rb, 'dir', W218_STORED[c]):.9f}, #218: {W_218(c, W218_STORED[c]):.10f}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()


