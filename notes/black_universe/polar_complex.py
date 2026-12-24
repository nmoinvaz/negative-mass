#!/usr/bin/env python3
"""Growing polar l = 1, 2 modes of the black universes in the complex W plane, by the argument principle (#242).
Design: section 1 of polar_complex.md in this directory.  Imports polar.py and stability.py unchanged (the coefficient
kernels, the background, the horizon series).  W is the growth rate, the mode is e^(W t), units b = 1.

    polar_complex.py repro                         reproduce #218's stored determinants through polar.py unchanged (R0)
    polar_complex.py planted [--part=AP|QNM|RHP] [--mutate=M]   planted cases (P-AP, P-QNM l = 1, 2, 3, 4, P-RHP, P-RHP2)
    polar_complex.py checks [--mutate=M]           D-S, D-SIGN, D-START, D-DIV
    polar_complex.py count ELL c [--res=R1|R2|both] [--out=F.json] [--height=H] [--expect=N] [--mutate=M]   argument-principle count
    polar_complex.py report DIR                    table of the counts
    polar_complex.py dips ELL c / locate ELL c     real-axis double zeros counted by the argument principle / zeros off the axis (use with --mutate=L_sign)
    polar_complex.py lsign_compare                 polar.py's own L_sign roots against this file's determinant
    polar_complex.py controls                      runs every --mutate=M and asserts that its target fires

Every command exits 1 when a criterion fails (a mutated run is meant to exit 1).
"""
import glob
import json
import math
import os
import subprocess
import sys
import time

os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/nm_i242_numba")
import numpy as np
from numba import njit
from scipy.integrate import ode, quad
from scipy.optimize import root

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import polar as P          # unchanged: kernels m4c, m3c, g3c, Aval, Apval, Frobenius helpers
import stability as st     # unchanged: Fam, MEMBERS

MUT = set()


def mutating(name):
    return name in MUT


def say(ok, tag, msg):
    print(("PASS  " if ok else "FAIL  ") + tag + ": " + msg, flush=True)
    return bool(ok)


# ------------------------------------------------------------------------------------------------ declared settings
RE_LO, RE_HI, IM_HI = 0.01, 8.0, 8.0         # contour: the upper half of the rectangle Re W in [0.01, 8], |Im W| <= 8
RES = {                                      # R1 / R2 as in polar.py, with the far boundary set by Re W
    "R1": dict(rtol=1e-9, rmax0=150.0, rmaxW=16.0, z0=0.04, nfrob=10, chunk=20.0),
    "R2": dict(rtol=1e-12, rmax0=300.0, rmaxW=24.0, z0=0.03, nfrob=12, chunk=20.0),
}
THETA = 0.7          # largest phase increment between neighbouring nodes at level 2 (rad)
N0 = 24              # initial intervals per unit of edge length scale (see ap_upper)
MAXDEPTH = 12
INT_MARGIN = 0.05    # the raw winding must be within this of an integer
I218_RAW = os.environ.get("I218_RAW", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../negative-mass-raw/I218-dh610"))
Q0_SEED = {"R": 3, "L": 4}
NRM = 1  # component of the eigenvector set to 1: Pi (l = 2) and H2~ (l = 1) are nonzero for every W, see polar_complex.md 1.2



# ------------------------------------------------------------------------------------------------ kernels (real-split state)
Aval, Apval = P.Aval, P.Apval
m4c, m3c = P.m4c, P.m3c


@njit
def rhs4_x(rho, y, lam, L, c, K, sh):
    """l = 2 frame, 4 x 2 complex, y = (re, im) flat; dy = (M + sh/A) y with sh = +-W the scaling exp(+-W x*)"""
    As = Aval(rho, c, K)
    A1 = Apval(rho, c, K)
    m = m4c(rho, lam, L, As, A1)
    out = np.empty(16)
    s = sh / As
    for col in range(2):
        for i in range(4):
            acc = s * (y[i * 2 + col] + 1j * y[8 + i * 2 + col])
            for j in range(4):
                acc += m[i * 4 + j] * (y[j * 2 + col] + 1j * y[8 + j * 2 + col])
            out[i * 2 + col] = acc.real
            out[8 + i * 2 + col] = acc.imag
    return out


@njit
def rhs3_x(rho, y, lam, c, K, sh):
    """l = 1 frame, 3 x 1"""
    As = Aval(rho, c, K)
    A1 = Apval(rho, c, K)
    m = m3c(rho, lam, As, A1)
    out = np.empty(6)
    s = sh / As
    for i in range(3):
        acc = s * (y[i] + 1j * y[3 + i])
        for j in range(3):
            acc += m[i * 3 + j] * (y[j] + 1j * y[3 + j])
        out[i] = acc.real
        out[3 + i] = acc.imag
    return out


@njit
def rhs4_hz_x(z, y, lam, L, c, K, rh):
    """(H0, Pi, K, Ft), F = Ft/z: Fuchsian at the horizon; complex lam"""
    rho = rh + z
    As = Aval(rho, c, K)
    A1 = Apval(rho, c, K)
    m = m4c(rho, lam, L, As, A1)
    out = np.empty(16)
    t = np.array([1.0, 1.0, 1.0, 1.0 / z])
    for col in range(2):
        for i in range(4):
            acc = 0j
            for j in range(4):
                acc += m[i * 4 + j] * t[j] / t[i] * (y[j * 2 + col] + 1j * y[8 + j * 2 + col])
            if i == 3:
                acc += (y[i * 2 + col] + 1j * y[8 + i * 2 + col]) / z
            out[i * 2 + col] = acc.real
            out[8 + i * 2 + col] = acc.imag
    return out


@njit
def rhs3_hz_x(z, y, lam, c, K, rh):
    """(H0, Ht, F), H2 = z Ht"""
    rho = rh + z
    As = Aval(rho, c, K)
    A1 = Apval(rho, c, K)
    m = m3c(rho, lam, As, A1)
    out = np.empty(6)
    t = np.array([1.0, z, 1.0])
    for i in range(3):
        acc = 0j
        for j in range(3):
            acc += m[i * 3 + j] * t[j] / t[i] * (y[j] + 1j * y[3 + j])
        if i == 1:
            acc -= (y[i] + 1j * y[3 + i]) / z
        out[i] = acc.real
        out[3 + i] = acc.imag
    return out


def qr_pos(Y):
    """Gram-Schmidt with a positive real diagonal of R: the wedge of the columns changes by a positive real factor only"""
    Q, R = np.linalg.qr(Y)
    d = np.diag(R)
    return Q * (d / np.abs(d))[None, :]


def frame_c(f, args, s0, s1, Y0, chunk, rtol):
    """complex dim x k frame from s0 to s1 in chunks (a float length or a list of nodes), QR between chunks"""
    dim, k = Y0.shape
    Q = qr_pos(Y0.astype(complex))
    if isinstance(chunk, (list, tuple)):
        nodes = list(chunk)
    else:
        d = 1.0 if s1 > s0 else -1.0
        n = int(math.ceil(abs(s1 - s0) / chunk - 1e-12))
        nodes = [s0 + d * min(i * chunk, abs(s1 - s0)) for i in range(n + 1)]
    solver = ode(f).set_integrator("dop853", rtol=rtol, atol=0.1 * rtol, nsteps=2000000)
    for s, s2 in zip(nodes[:-1], nodes[1:]):
        solver.set_initial_value(np.concatenate([Q.real.reshape(-1), Q.imag.reshape(-1)]), s).set_f_params(*args)
        y = solver.integrate(s2)
        if not solver.successful():
            raise RuntimeError("dop853 failed at s = %g" % s)
        n2 = dim * k
        Q = qr_pos((y[:n2] + 1j * y[n2:]).reshape(dim, k))
    return Q


# ------------------------------------------------------------------------------------------------ horizon series, complex W
class Horizon:
    """Taylor coefficients of S(z) = z M'(z) for lam = 0 and lam = 1 (the system is linear in lam = W^2), by FFT on a circle,
    so that C(W) = C0 + lam (C1 - C0) costs nothing per W"""

    def __init__(self, fam, ell, L=6.0):
        self.fam, self.ell, self.L = fam, ell, L
        ent, nd, tf, extra = (P.m4_entries, 4, P.S4, (L,)) if ell == 2 else (P.m3_entries, 3, P.S3, ())
        self.C0 = P.taylor_S(ent, nd, tf, fam.c, fam.rh, 0.0, extra)
        C1 = P.taylor_S(ent, nd, tf, fam.c, fam.rh, 1.0, extra)
        self.dC = [a - b for a, b in zip(C1, self.C0)]
        # linearity check at lam = 2.5
        C25 = P.taylor_S(ent, nd, tf, fam.c, fam.rh, 2.5, extra, nterm=3)
        self.lin_err = max(np.abs(C25[n] - (self.C0[n] + 2.5 * self.dC[n])).max() for n in range(3))
        self.T = {}

    def C(self, lam):
        return [a + lam * b for a, b in zip(self.C0, self.dC)]

    def Tl(self, z0, rm):
        """tortoise length from rh + z0 to rm: the entire factor exp(n W T) that carries the fast phase of the ingoing columns"""
        key = (z0, rm)
        if key not in self.T:
            f = self.fam
            self.T[key] = quad(lambda r: 1.0 / f.A(r), f.rh + z0, rm, epsabs=1e-14, epsrel=1e-13, limit=200)[0]
        return self.T[key]


def frob_c(C, s, z0, nmax, nrm_idx):
    """polar.frob_vec with a complex result: solution z^s sum a_n z^n at z0; a_0 the eigenvector of C0 for the exponent s with a_0[nrm_idx] = 1;
    returns the vector, the worst relative inconsistency of the recursion, and |component| of the unit eigenvector (the divisor)"""
    nd = C[0].shape[0]
    w, V = np.linalg.eig(C[0])
    j = np.argmin(abs(w - s))
    if abs(w[j] - s) > 1e-6 * max(1.0, abs(s)):
        raise RuntimeError("Frobenius exponent %s not an eigenvalue of the residue matrix (%s)" % (s, np.round(w, 6)))
    v0 = V[:, j] / np.linalg.norm(V[:, j])
    div = abs(v0[nrm_idx])
    a = [v0 / v0[nrm_idx]]
    incons = 0.0
    for n in range(1, nmax + 1):
        rhs = sum(C[k] @ a[n - k] for k in range(1, n + 1))
        Mn = (s + n) * np.eye(nd) - C[0]
        sol = np.linalg.lstsq(Mn, rhs, rcond=1e-12)[0]
        incons = max(incons, np.linalg.norm(Mn @ sol - rhs) / (np.linalg.norm(rhs) + 1e-300))
        a.append(sol)
    v = sum(a[n] * z0**n for n in range(nmax + 1)) * z0**s
    return v, incons, div



# ------------------------------------------------------------------------------------------------ start frames at the far ends
def n_matrix(ell, fam, rho, W, L, sh):
    """the scaled matrix M + sh/A at rho (sh = +W right end, -W left end): the decaying solutions have eigenvalues near 0, the growing ones near 2 sh"""
    As = float(Aval(rho, fam.c, fam.K))
    A1 = float(Apval(rho, fam.c, fam.K))
    if ell == 2:
        M = np.array(P.m4c(rho, W * W, L, As, A1)).reshape(4, 4)
    else:
        M = np.array(P.m3c(rho, W * W, As, A1)).reshape(3, 3)
    return M + sh / As * np.eye(M.shape[0])


def dec_projector(N, k, right):
    """Riesz projector onto the k eigenvalues of N of smallest (right end) or largest (left end) real part: the decaying solutions"""
    w, R = np.linalg.eig(N)
    idx = np.argsort(w.real)
    idx = idx[:k] if right else idx[::-1][:k]
    return R[:, idx] @ np.linalg.inv(R)[idx, :]


def e_ref(ell, fam, L, right):
    """the fixed real matrix E whose projection onto the decaying space starts the frame: a basis of the decaying space at W = 1, |rho| = 150"""
    k = 2 if ell == 2 else 1
    sh = 1.0 if right else -1.0
    Pm = dec_projector(n_matrix(ell, fam, 150.0 if right else -150.0, 1.0, L, sh), k, right)
    E0 = np.random.RandomState(1).randn(Pm.shape[0], k)
    return np.linalg.qr((Pm @ E0).real)[0]


def start_frame(ell, fam, rho, W, L, right, E):
    """Q0 = P_dec(W) E: its wedge is analytic in W and, on the contour, never small (polar_complex.md 1.2); a random Q0 has a wedge
    component along the decaying wedge that vanishes at isolated W, where the sign of D flips (control rand_start)"""
    k = 2 if ell == 2 else 1
    if mutating("rand_start"):
        return np.random.RandomState(Q0_SEED["R"] if right else Q0_SEED["L"]).randn(4 if ell == 2 else 3, k)
    sh = W if right else -W
    return dec_projector(n_matrix(ell, fam, rho, W, L, sh), k, right) @ E

# ------------------------------------------------------------------------------------------------ the determinants D(W), complex W
def match_point(fam):
    return P.match_point(fam)


def far_radius(W, p):
    return max(p["rmax0"], p["rmaxW"] / max(W.real, 1e-3))


def D_l2_c(W, fam, p, hz=None, L=6.0, info=None, E_R=None, E_L=None):
    """analytic polar l = 2 determinant, times a positive real: det[QL | QR] at the matching point, QL the two ingoing (c < 0) or left-decaying (c = 0)
    solutions, QR the two decaying at +infinity, each frame in the scaling exp(+-W x*) and the ingoing one divided by exp(2 W T)"""
    W = complex(W)
    lam = W * W
    rm = match_point(fam)
    rfar = far_radius(W, p)
    shR = -W if mutating("scale_sign") else W
    Y0 = start_frame(2, fam, rfar, W, L, True, E_R)
    QR = frame_c(rhs4_x, (lam, L, fam.c, fam.K, shR), rfar, rm, Y0, p["chunk"], p["rtol"])
    if fam.rh is None:
        Y0l = start_frame(2, fam, -rfar, W, L, False, E_L)
        QL = frame_c(rhs4_x, (lam, L, fam.c, fam.K, -W), -rfar, rm, Y0l, p["chunk"], p["rtol"])
        fac = 1.0
    else:
        mu = W / fam.A1
        C = hz.C(lam)
        v1, i1, d1 = frob_c(C, 1 + mu, p["z0"], p["nfrob"], NRM)
        v2, i2, d2 = frob_c(C, -1 + mu, p["z0"], p["nfrob"], NRM)
        if max(i1, i2) > 1e-6:
            raise RuntimeError("Frobenius recursion inconsistent: %g" % max(i1, i2))
        if info is not None:
            info.update(incons=max(i1, i2), div=min(d1, d2))
        nodes = P.hz_nodes(p["z0"], rm - fam.rh, 1 + abs(mu))
        QL = frame_c(rhs4_hz_x, (lam, L, fam.c, fam.K, fam.rh), p["z0"], rm - fam.rh, np.stack([v1, v2], axis=1), nodes, p["rtol"]).copy()
        QL[3, :] /= rm - fam.rh
        fac = 1.0 if mutating("no_fastphase") else np.exp(2 * W * hz.Tl(p["z0"], rm) + (0.0 if mutating("fp_old") else 2 * W * math.log(p["z0"]) / fam.A1))
        if not mutating("no_divisor"):
            fac = fac / (mu - 0.5)          # the ingoing vector of exponent -1 + mu has a simple pole at mu = 1/2 (W = kappa): multiplied out
    return complex(np.linalg.det(np.hstack([QL, QR]))) / fac


def gauge_c(rho, lam, fam):
    g = np.array(P.g3c(rho, lam, float(Aval(rho, fam.c, fam.K)), float(Apval(rho, fam.c, fam.K))), dtype=complex)
    return g / np.linalg.norm(g)


def D_l1_c(W, fam, p, hz=None, info=None, E_R=None, E_L=None):
    """analytic polar l = 1 determinant, times a positive real: det[QL | QR | g], g the pure-gauge solution (entire in W^2)"""
    W = complex(W)
    lam = W * W
    rm = match_point(fam)
    rfar = far_radius(W, p)
    Y0 = start_frame(1, fam, rfar, W, 0.0, True, E_R)
    QR = frame_c(rhs3_x, (lam, fam.c, fam.K, W), rfar, rm, Y0, p["chunk"], p["rtol"])
    if fam.rh is None:
        Y0l = start_frame(1, fam, -rfar, W, 0.0, False, E_L)
        QL = frame_c(rhs3_x, (lam, fam.c, fam.K, -W), -rfar, rm, Y0l, p["chunk"], p["rtol"])
        fac = 1.0
    else:
        mu = W / fam.A1
        v, inc, dv = frob_c(hz.C(lam), mu, p["z0"], p["nfrob"], NRM)
        if inc > 1e-6:
            raise RuntimeError("Frobenius recursion inconsistent: %g" % inc)
        if info is not None:
            info.update(incons=inc, div=dv)
        QL = frame_c(rhs3_hz_x, (lam, fam.c, fam.K, fam.rh), p["z0"], rm - fam.rh, v.reshape(3, 1), P.hz_nodes(p["z0"], rm - fam.rh, 1 + abs(mu)), p["rtol"]).copy()
        QL[1, :] *= rm - fam.rh
        QL = QL / np.linalg.norm(QL)
        fac = 1.0 if mutating("no_fastphase") else np.exp(W * hz.Tl(p["z0"], rm) + (0.0 if mutating("fp_old") else W * math.log(p["z0"]) / fam.A1))
    return complex(np.linalg.det(np.column_stack([QL[:, 0], QR[:, 0], gauge_c(rm, lam, fam)]))) / fac


class Prob:
    """one problem: member c, l, resolution; D(W) with the horizon series cached"""

    def __init__(self, ell, c, res, L=6.0):
        if mutating("L_sign"):
            L = -L                                   # control: attractive angular term, in the series, the start frames and the ODEs alike
        self.ell, self.c, self.res, self.L = ell, c, res, L
        self.fam = st.Fam(c, "R2")
        self.p = RES[res]
        self.hz = Horizon(self.fam, ell, L) if self.fam.rh is not None else None
        self.E_R = e_ref(ell, self.fam, L, True)
        self.E_L = e_ref(ell, self.fam, L, False) if self.fam.rh is None else None

    def __call__(self, W, info=None):
        if self.ell == 2:
            return D_l2_c(W, self.fam, self.p, self.hz, self.L, info, self.E_R, self.E_L)
        return D_l1_c(W, self.fam, self.p, self.hz, info, self.E_R, self.E_L)


# ------------------------------------------------------------------------------------------------ the argument principle
def upper_edges(n_right=16, n_top=30, n_left=40):
    """upper half of the rectangle, counterclockwise from (RE_HI, 0): edges (a, b, ts) with ts the parameters of the initial nodes"""
    a0, a1, a2, a3 = complex(RE_HI, 0), complex(RE_HI, IM_HI), complex(RE_LO, IM_HI), complex(RE_LO, 0)
    tt = np.linspace(0, 1, n_right + 1)
    top_re = np.exp(np.linspace(math.log(RE_HI), math.log(RE_LO), n_top + 1))
    t_top = (RE_HI - top_re) / (RE_HI - RE_LO)
    t_left = 1 - (1 - np.arange(n_left + 1) / n_left) ** 3        # Im W = IM_HI (i/n)^3 read from the top: dense near the real axis
    return [(a0, a1, list(tt)), (a1, a2, list(t_top)), (a2, a3, list(np.sort(t_left)))]


def rect_edges(re0, re1, im0, im1, n=12):
    cs = [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]
    return [(cs[i], cs[(i + 1) % 4], list(np.linspace(0, 1, n + 1))) for i in range(4)]


def ap_count(F, edges, norm, ts_init=None):
    """sum of arg(F_(k+1)/F_k) along the edges, divided by norm (2 pi for a closed rectangle, pi for the upper half of a symmetric one). Level 1: nodes
    bisected until every increment <= THETA; level 2: every interval of level 1 halved once, then the same rule. F is evaluated once per node."""
    cache = {}
    coarse = mutating("ap_coarse")

    def val(z):
        key = (round(z.real, 13), round(z.imag, 13))
        if key not in cache:
            cache[key] = complex(F(z))
        return cache[key]
    pos = lambda e, t: edges[e][0] + (edges[e][1] - edges[e][0]) * t   # noqa: E731
    sgn = -1.0 if mutating("ap_conj") else 1.0
    dphi = lambda e, t0, t1: sgn * float(np.angle(val(pos(e, t1)) * np.conj(val(pos(e, t0)))))   # noqa: E731
    elen = [abs(b - a) for a, b, _ in edges]

    def refine(ts):
        again = True
        while again:
            again = False
            for e in range(len(edges)):
                new = [ts[e][0]]
                for t0, t1 in zip(ts[e][:-1], ts[e][1:]):
                    if abs(dphi(e, t0, t1)) > THETA and (t1 - t0) * elen[e] > 1e-7 * 2.0**(12 - MAXDEPTH):
                        new.append(0.5 * (t0 + t1))
                        again = True
                    new.append(t1)
                ts[e] = new
        return ts

    def total(ts):
        sums = [sum(dphi(e, t0, t1) for t0, t1 in zip(ts[e][:-1], ts[e][1:])) for e in range(len(edges))]
        if mutating("ap_open"):
            sums = sums[:-1]
        return sum(sums) / norm, max(abs(dphi(e, t0, t1)) for e in range(len(edges)) for t0, t1 in zip(ts[e][:-1], ts[e][1:]))
    if coarse:
        ts = [[0.0, 0.5, 1.0] for _ in edges]
    elif ts_init is not None:
        ts = [list(t) for t in ts_init]
    else:
        ts = [list(t) for _, _, t in edges]
    ts1 = [list(t) for t in ts] if coarse else refine(ts)
    N1, m1 = total(ts1)
    ts1_save = [list(t) for t in ts1]
    if coarse:
        ts2 = ts1
    else:
        ts2 = refine([[x for t0, t1 in zip(t[:-1], t[1:]) for x in (t0, 0.5 * (t0 + t1))] + [t[-1]] for t in ts1])
    N2, m2 = total(ts2)
    ab = {k: abs(v) for k, v in cache.items()}
    kmin = min(ab, key=ab.get)
    return dict(N1=N1, N2=N2, I1=int(round(N1)), I2=int(round(N2)), margin1=abs(N1 - round(N1)), margin2=abs(N2 - round(N2)), maxstep1=m1, maxstep2=m2,
                nodes1=sum(len(t) for t in ts1_save), nodes2=sum(len(t) for t in ts2), nev=len(cache), minabs=ab[kmin], minabs_rel=ab[kmin] / float(np.median(list(ab.values()))),
                W_at_min=[kmin[0], kmin[1]], ts1=ts1_save)


def ap_criteria(tag, r, known=None, quiet=False):
    ok = True
    ok &= say(r["margin1"] <= INT_MARGIN and r["margin2"] <= INT_MARGIN, tag + " (a) integer margin",
              "raw winding %.4f (level 1, %d nodes), %.4f (level 2, %d nodes), declared within %g of an integer" % (r["N1"], r["nodes1"], r["N2"], r["nodes2"], INT_MARGIN))
    ok &= say(r["I1"] == r["I2"], tag + " (b) levels agree", "%d against %d" % (r["I1"], r["I2"]))
    ok &= say(r["maxstep2"] <= THETA + 1e-9, tag + " (c) step", "largest increment at level 2 %.3f rad, declared <= %g" % (r["maxstep2"], THETA))
    if known is not None:
        ok &= say(r["I2"] == known, tag + " known count", "%d against the known %d" % (r["I2"], known))
    return ok


def real_signs(prob, n=60):
    """D-REAL: sign changes of D on n log-spaced real W in [0.01, 8] (#218's R1 grid), and the largest |Im D|/|D|"""
    Ws = np.exp(np.linspace(math.log(RE_LO), math.log(RE_HI), n))
    D = np.array([prob(W) for W in Ws])
    s = np.sign(D.real)
    return int(np.sum(s[1:] != s[:-1])), float(np.max(np.abs(D.imag) / np.abs(D)))


def start_min(prob, nre=40, nim=41):
    """D-START: min over the region of |wedge(P_dec E)| (product of singular values of P_dec E)"""
    fam, p = prob.fam, prob.p
    k = 2 if prob.ell == 2 else 1
    best, arg = 1e9, None
    for re in np.exp(np.linspace(math.log(RE_LO), math.log(RE_HI), nre)):
        for im in np.linspace(0, IM_HI, nim):
            W = complex(re, im)
            rf = far_radius(W, p)
            Pm = dec_projector(n_matrix(prob.ell, fam, rf, W, prob.L, W), k, True)
            s = float(np.prod(np.linalg.svd(Pm @ prob.E_R, compute_uv=False)))
            if s < best:
                best, arg = s, W
    return best, arg


# ------------------------------------------------------------------------------------------------ count command
def count_command(ell, c, res, out=None, both=False, height=None, expect=0):
    global IM_HI
    if height is not None:
        IM_HI = height
    t0 = time.time()
    pr = Prob(ell, c, res)
    ns, imax = real_signs(pr)
    r = ap_count(pr, upper_edges(), math.pi)
    o = dict(ell=ell, c=c, res=res, rh=pr.fam.rh, kappa=None if pr.fam.rh is None else pr.fam.A1 / 2, IM_HI=IM_HI, real_sign_changes=ns, real_imag_max=imax,
             expect=expect, mutate=sorted(MUT), seconds=time.time() - t0)
    o.update({k: v for k, v in r.items() if k != "ts1"})
    if both:
        pr2 = Prob(ell, c, "R2")
        r2 = ap_count(pr2, upper_edges(), math.pi, ts_init=r["ts1"])
        o["R2"] = {k: v for k, v in r2.items() if k != "ts1"}
        o["seconds"] = time.time() - t0
    if out:
        json.dump(o, open(out, "w"), indent=1)
    print(json.dumps(o, indent=1))
    ok = r["margin1"] <= INT_MARGIN and r["margin2"] <= INT_MARGIN and r["I1"] == r["I2"] and r["maxstep2"] <= THETA + 1e-9 and r["I2"] == ns and r["I2"] == expect
    if both:
        ok = ok and o["R2"]["I2"] == r["I2"] and o["R2"]["margin2"] <= INT_MARGIN
    return ok


# ------------------------------------------------------------------------------------------------ planted: Ellis quasinormal modes on a rotated contour
@njit
def rhs4_rot(s, y, e, lam, L, sh):
    """Ellis (A = 1), l >= 2, along rho = s e, scaled by exp(sh rho): dy/ds = e (M + sh) y"""
    m = m4c(s * e, lam, L, 1.0, 0.0)
    out = np.empty(16)
    for col in range(2):
        for i in range(4):
            acc = sh * (y[i * 2 + col] + 1j * y[8 + i * 2 + col])
            for j in range(4):
                acc += m[i * 4 + j] * (y[j * 2 + col] + 1j * y[8 + j * 2 + col])
            acc *= e
            out[i * 2 + col] = acc.real
            out[8 + i * 2 + col] = acc.imag
    return out


@njit
def rhs3_rot(s, y, e, lam, sh):
    m = m3c(s * e, lam, 1.0, 0.0)
    out = np.empty(6)
    for i in range(3):
        acc = sh * (y[i] + 1j * y[3 + i])
        for j in range(3):
            acc += m[i * 3 + j] * (y[j] + 1j * y[3 + j])
        acc *= e
        out[i] = acc.real
        out[3 + i] = acc.imag
    return out


class QNM:
    """analytic Ellis polar determinant at complex W, contour rho = s e^(i theta); frames start at |s| = 22/Re(W e) as in polar.py, from P_dec E"""

    def __init__(self, ell, theta, W_ref):
        self.ell, self.theta, self.e = ell, theta, np.exp(1j * theta)
        self.k = 2 if ell >= 2 else 1
        self.L = ell * (ell + 1.0)
        self.E = {}
        for right in (True, False):
            self.E[right] = self.proj(W_ref, right) @ np.random.RandomState(1).randn(4 if self.k == 2 else 3, self.k)
        self.minwedge = 1e9

    def Nm(self, W, S, right):
        sh = W if right else -W
        s = S if right else -S
        rho = s * self.e
        if self.k == 2:
            M = np.array(m4c(rho, W * W, self.L, 1.0, 0.0)).reshape(4, 4)
        else:
            M = np.array(m3c(rho, W * W, 1.0, 0.0)).reshape(3, 3)
        return self.e * (M + sh * np.eye(M.shape[0]))

    def proj(self, W, right):
        S = 22.0 / abs((W * self.e).real)
        return dec_projector(self.Nm(W, S, right), self.k, right)

    def __call__(self, W):
        W = complex(W)
        e, lam = self.e, W * W
        S = 22.0 / abs((W * e).real)
        chunk = 6.0 / abs((W * e).real)
        fr = {}
        for right in (True, False):
            Y0 = self.proj(W, right) @ self.E[right]
            if right:
                self.minwedge = min(self.minwedge, float(np.prod(np.linalg.svd(Y0, compute_uv=False))) / max(1e-300, float(np.prod(np.linalg.svd(self.E[right], compute_uv=False)))))
            sh = W if right else -W
            if self.k == 2:
                L = self.L + (1.0 if mutating("qnm_L") else 0.0)
                fr[right] = frame_c(rhs4_rot, (e, lam, L, sh), S if right else -S, 0.0, Y0, chunk, 1e-11)
            else:
                fr[right] = frame_c(rhs3_rot, (e, lam, sh), S if right else -S, 0.0, Y0, chunk, 1e-11)
        if self.k == 2:
            return complex(np.linalg.det(np.hstack([fr[False], fr[True]])))
        g = np.array(P.g3c(0.0, lam, 1.0, 0.0), dtype=complex)
        return complex(np.linalg.det(np.column_stack([fr[False][:, 0], fr[True][:, 0], g / np.linalg.norm(g)])))


QNM_CASES = {2: (complex(1.737692, -0.305138), 0.5, 2), 3: (complex(2.952415, -0.409984), 0.5, 2), 4: (complex(4.076253, -0.449105), 0.5, 2),
             1: (complex(0.681367187, -0.617753448), 1.1, 1)}
QNM_HALF = 0.2


def planted_command(part=None):
    ok_all = True
    want = lambda x: part is None or part == x   # noqa: E731
    if want("AP"):
        poles = [0.5]
        zeros = [0.3, 0.7, 1 + 0.4j, 1 - 0.4j, 3, 0.031, 9, 0.005, 4 + 9j, 4 - 9j]
        F = lambda W: np.prod([W - z for z in zeros]) * np.exp(W) / np.prod([W - q for q in poles])   # noqa: E731
        r = ap_count(F, upper_edges(), math.pi)
        ok_all &= ap_criteria("P-AP", r, 5)
    for ell in (2, 3, 4, 1):
        if not want("QNM") or ell not in QNM_CASES:
            continue
        om, th, known = QNM_CASES[ell]
        Wst = -1j * om
        D = QNM(ell, th, Wst)
        ed = rect_edges(Wst.real - QNM_HALF, Wst.real + QNM_HALF, Wst.imag - QNM_HALF, Wst.imag + QNM_HALF)
        r = ap_count(D, ed, 2 * math.pi)
        ok_all &= ap_criteria("P-QNM l = %d (W = %.6f %+.6fi, theta = %g, rectangle +-%g)" % (ell, Wst.real, Wst.imag, th, QNM_HALF), r, known)
        say(D.minwedge >= 0.1, "P-QNM l = %d start" % ell, "min |wedge(P_dec E)| / |wedge E| on the contour %.3f (declared >= 0.1)" % D.minwedge)
        ok_all &= D.minwedge >= 0.1
        ed2 = rect_edges(Wst.real + 0.6 - QNM_HALF, Wst.real + 0.6 + QNM_HALF, Wst.imag - QNM_HALF, Wst.imag + QNM_HALF)
        r2 = ap_count(D, ed2, 2 * math.pi)
        ok_all &= ap_criteria("P-QNM l = %d shifted by +0.6 in Re W" % ell, r2, 0)
    if want("RHP"):
        pr = Prob(2, 0.0, "R1", L=-1.0)
        r = ap_count(pr, upper_edges(), math.pi)
        ok_all &= ap_criteria("P-RHP Ellis l = 2, L = -1 (bound states 0.421976, 1.473675, each double), as declared in 1.4", r, 4)
        ok_all &= ap_criteria("P-RHP2 the same, bound states 1.473675, 0.421976, 0.058011, 0.010959 per the finite-difference code (amendment A1)", r, 8)
    return ok_all


def checks_command():
    ok_all = True
    rng = np.random.RandomState(7)
    for ell, c in ((2, -0.3), (1, -0.3), (2, 0.0), (1, 0.0)):
        pr = Prob(ell, c, "R1")
        errs = []
        for _ in range(5):
            W = complex(rng.uniform(0.05, 4), rng.uniform(0.05, 4))
            d1, d2 = pr(W), pr(W.conjugate())
            errs.append(abs(d2 - d1.conjugate()) / abs(d1))
        ok_all &= say(max(errs) <= 1e-9, "D-S l = %d c = %g" % (ell, c), "max |D(conj W) - conj D(W)| / |D| = %.1e (declared <= 1e-9)" % max(errs))
    for ell, c in ((2, -0.3), (2, -1.5), (2, -10.0), (1, -0.3), (1, -1.5), (1, -10.0), (2, 0.0), (1, 0.0)):
        pr = Prob(ell, c, "R1")
        Ws = np.exp(np.linspace(math.log(RE_LO), math.log(RE_HI), 20))
        rat = [pr(W).real / (P.D_l2(W, pr.fam, P.RES["R1"], pr.L) if ell == 2 else P.D_l1(W, pr.fam, P.RES["R1"])) for W in Ws]
        sg = set(np.sign(rat))
        ok_all &= say(len(sg) == 1, "D-SIGN l = %d c = %g" % (ell, c), "sign of D / (polar.py D) over 20 real W: %s (declared one fixed sign)" % sorted(sg))
        s, at = start_min(pr)
        ok_all &= say(s >= 0.1, "D-START l = %d c = %g" % (ell, c), "min |wedge(P_dec E)| over 40 x 41 nodes %.3f at W = %s (declared >= 0.1)" % (s, at))
    for ell in (2, 1):
        pr = Prob(ell, -0.3, "R1")
        kap = pr.fam.A1 / 2
        r = ap_count(pr, rect_edges(kap - 0.05, kap + 0.05, -0.05, 0.05, n=16), 2 * math.pi)
        ok_all &= ap_criteria("D-DIV l = %d c = -0.3, rectangle +-0.05 around W = kappa = %.6f" % (ell, kap), r, 0)
    return ok_all


def locate_command(ell, c, nre=36, nim=36):
    """zeros of D off the real axis (upper half), for the L_sign control: grid minima of |D| / median, then Newton on (Re D, Im D)"""
    pr = Prob(ell, c, "R1")
    Ws = [complex(re, im) for re in np.exp(np.linspace(math.log(RE_LO), math.log(RE_HI), nre)) for im in np.linspace(0.02, IM_HI, nim)]
    vals = np.array([abs(pr(W)) / abs(pr(W.real)) for W in Ws]).reshape(nre, nim)
    cand = [Ws[i * nim + j] for i in range(nre) for j in range(nim) if vals[i, j] <= vals[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2].min() and vals[i, j] < 0.5]
    found = []
    for w0 in cand:
        f = lambda v: (lambda d: [d.real, d.imag])(pr(complex(v[0], v[1])))   # noqa: E731
        r = root(f, [w0.real, w0.imag], tol=1e-12)
        w = complex(r.x[0], r.x[1])
        if r.success and RE_LO <= w.real <= RE_HI and 0 < w.imag <= IM_HI and abs(pr(w)) < 1e-8 * abs(pr(w0)) and all(abs(w - u) > 1e-6 for u in found):
            found.append(w)
    print(json.dumps(dict(ell=ell, c=c, mutate=sorted(MUT), candidates=len(cand), zeros_upper=[[w.real, w.imag] for w in found])))
    return True


def dips_command(ell, c, n=240):
    """real-axis dips of |D| (D real there) below 1e-3 of both neighbours on n log-spaced W, each refined by a bounded search and counted by the
    argument principle on the rectangle W (1 +- 0.03) x +-0.03 W: the zeros that polar.py counts as flagged dips"""
    from scipy.optimize import minimize_scalar
    pr = Prob(ell, c, "R1")
    Ws = np.exp(np.linspace(math.log(RE_LO), math.log(RE_HI), n))
    a = np.array([abs(pr(W)) for W in Ws])
    out = []
    for i in range(1, n - 1):
        if a[i] < a[i - 1] and a[i] < a[i + 1]:
            r = minimize_scalar(lambda w: abs(pr(w)), bounds=(Ws[i - 1], Ws[i + 1]), method="bounded", options=dict(xatol=1e-13))
            w0 = r.x
            if r.fun >= 1e-3 * min(a[i - 1], a[i + 1]):
                continue
            ap = ap_count(pr, rect_edges(w0 * 0.97, w0 * 1.03, -0.03 * w0, 0.03 * w0, n=12), 2 * math.pi)
            out.append(dict(W=w0, Dmin=r.fun, ratio=r.fun / min(a[i - 1], a[i + 1]), N=ap["I2"], margin=ap["margin2"]))
    print(json.dumps(dict(ell=ell, c=c, mutate=sorted(MUT), dips=out, total=sum(d["N"] for d in out))))
    return True


def lsign_compare_command():
    """the control L_sign through polar.py (R1, c = -0.3, l = 2): its roots (sign changes of its D) and dips, the value of its D at each root, and this file's D at the same W"""
    import polar as PP
    PP.MUT.add("L_sign")
    MUT.add("L_sign")
    o = PP.count_polar(2, -0.3, "R1")
    pr = Prob(2, -0.3, "R1")
    rows = []
    for W in o["roots"]:
        rows.append(dict(W=W, D_polar=PP.D_l2(W, pr.fam, PP.RES["R1"]), D_here=abs(pr(W)), D_here_left=pr(W * 0.999).real, D_here_right=pr(W * 1.001).real))
    print(json.dumps(dict(n_roots=o["n_roots"], sign_changes=o["sign_changes"], flagged_dips=[d["W"] for d in o["dips"] if d["flagged"]], roots=rows)))
    return True


def repro_command():
    ok_all = True
    import polar as PP
    PP.MUT |= MUT
    for ell, c in ((2, -0.3), (1, -0.3)):
        o = json.load(open(os.path.join(I218_RAW, "results/polar_l%d_%g_R2.json" % (ell, c))))
        fam = st.Fam(c, "R2")
        errs = []
        for W in PP.PROBES:
            d = PP.D_l2(W, fam, PP.RES["R2"]) if ell == 2 else PP.D_l1(W, fam, PP.RES["R2"])
            errs.append(abs(d - o["probes"]["%g" % W]) / abs(d))
        ok_all &= say(max(errs) <= 1e-12, "R0 l = %d c = %g" % (ell, c), "polar.py at W = %s against #218's stored determinants: max relative difference %.1e (declared <= 1e-12)" % (PP.PROBES, max(errs)))
    return ok_all


# ------------------------------------------------------------------------------------------------ report
def report_command(d):
    rows = {}
    for fn in glob.glob(d + "/ap_l*_*.json"):
        o = json.load(open(fn))
        rows[(o["ell"], o["c"])] = o
    ok_all = True
    for ell in (2, 1):
        print("Polar l = %d, argument-principle count on the upper half of Re W in [0.01, 8], |Im W| <= 8 (N = real + 2 x upper-half zeros)" % ell)
        print("%8s %9s | %-3s %-3s | %-8s %-9s | %-4s %-6s | %-9s %-8s %s" % ("c", "kappa", "N1", "N2", "margin", "maxstep", "real", "nodes", "R2 N", "R2 marg", "status"))
        for (e, c) in sorted(rows):
            if e != ell:
                continue
            o = rows[(e, c)]
            r2 = o.get("R2")
            ok = o["margin1"] <= INT_MARGIN and o["margin2"] <= INT_MARGIN and o["I1"] == o["I2"] and o["maxstep2"] <= THETA + 1e-9 and o["I2"] == o["real_sign_changes"] == 0
            if r2:
                ok = ok and r2["I2"] == o["I2"] and r2["margin2"] <= INT_MARGIN
            ok_all &= ok
            print("%8g %9s | %-3d %-3d | %-8.1e %-9.3f | %-4d %-6d | %-9s %-8s %s%s" % (c, "-" if o["kappa"] is None else "%.6f" % o["kappa"], o["I1"], o["I2"], max(o["margin1"], o["margin2"]), o["maxstep2"],
                  o["real_sign_changes"], o["nodes2"], "-" if not r2 else r2["I2"], "-" if not r2 else "%.1e" % r2["margin2"], "ok" if ok else "FAIL", "  (c = -1: own row, conditional on the horizon condition, #249)" if c == -1.0 else ""))
        print()
    return ok_all


CONTROL_TIMEOUT = 600
CONTROLS = [
    ("ap_conj", ["planted", "--part=AP"], "P-AP known count"), ("ap_open", ["planted", "--part=AP"], "P-AP (a) integer margin"),
    ("ap_coarse", ["planted", "--part=AP"], "P-AP"), ("qnm_L", ["planted", "--part=QNM"], "P-QNM l = 2"),
    ("no_divisor", ["checks"], "D-DIV l = 2"), ("no_divisor", ["count", "2", "-0.3", "--res=R1"], None), ("rand_start", ["count", "2", "0.0", "--res=R1"], None),
    ("no_fastphase", ["count", "2", "-10.0", "--res=R1"], None), ("L_sign", ["count", "2", "-0.3", "--res=R1"], None),
    ("scale_sign", ["count", "2", "-0.3", "--res=R1"], None),
]


def controls_command():
    ok_all = True
    for m, args, tgt in CONTROLS:
        try:
            r = subprocess.run([sys.executable, __file__] + args + ["--mutate=" + m], capture_output=True, text=True, timeout=CONTROL_TIMEOUT)
        except subprocess.TimeoutExpired:
            print("SILENT  --mutate=%s (%s): no result in %d s (reported as not fired)" % (m, " ".join(args), CONTROL_TIMEOUT), flush=True)
            ok_all = False
            continue
        txt = r.stdout + r.stderr
        if tgt:
            fired = r.returncode == 1 and any(tgt in l and l.startswith("FAIL") for l in txt.splitlines())
            detail = "; ".join(l[:160] for l in txt.splitlines() if l.startswith("FAIL"))[:400]
        else:
            try:
                o = json.loads(txt[txt.index("{"):txt.rindex("}") + 1])
                detail = "N = %d (level 1), %d (level 2), margin %.1e, real sign changes %d, max step %.2f" % (o["I1"], o["I2"], max(o["margin1"], o["margin2"]), o["real_sign_changes"], o["maxstep2"])
            except Exception:
                detail = txt[-300:]
            fired = r.returncode == 1
        print(("fires   " if fired else "SILENT  ") + "--mutate=%s (%s): exit %d; %s" % (m, " ".join(args), r.returncode, detail), flush=True)
        ok_all &= fired
    return ok_all


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            MUT.update(a.split("=", 1)[1].split(","))
    opts = {a.split("=")[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    pos = [a for a in argv if not a.startswith("--")]
    cmd = pos[0] if pos else None
    if cmd == "repro":
        sys.exit(0 if repro_command() else 1)
    if cmd == "planted":
        sys.exit(0 if planted_command(opts.get("--part")) else 1)
    if cmd == "checks":
        sys.exit(0 if checks_command() else 1)
    if cmd == "count":
        res = opts.get("--res", "R1")
        sys.exit(0 if count_command(int(pos[1]), float(pos[2]), "R1" if res == "both" else res, opts.get("--out"), both=(res == "both"),
                                    height=float(opts["--height"]) if "--height" in opts else None, expect=int(opts.get("--expect", 0))) else 1)
    if cmd == "lsign_compare":
        sys.exit(0 if lsign_compare_command() else 1)
    if cmd == "dips":
        sys.exit(0 if dips_command(int(pos[1]), float(pos[2])) else 1)
    if cmd == "locate":
        sys.exit(0 if locate_command(int(pos[1]), float(pos[2])) else 1)
    if cmd == "report":
        sys.exit(0 if report_command(pos[1]) else 1)
    if cmd == "controls":
        sys.exit(0 if controls_command() else 1)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
