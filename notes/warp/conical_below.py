#!/usr/bin/env python3
"""The conical ODE N = 0 below its crossing of F^2 = eta^2 + 1: which continuation is the solution. (issue #345)

N(F, F', F''; eta) is det_classify.conical_N(), cubic in F'' (#185). Below the crossing the orbit touches the discriminant of the cubic
at d_t = eta_k - eta_t; this script follows the orbit from the crossing state s0 with six computations that share only N and s0:
  W  Taylor walk of F (series of order M, step ratio * radius)            L  lifted flow X = (N_F'', F'N_F'', F''N_F'', -T) in (eta, F, F', F'')
  A  tau-flow of #185, root by continuity   R  same, root by rank   S  same, continuity until the least root gap, then the neighbor root
d = eta_s0 - eta, grid d = 1e-10 .. 1e-3. Plants P1, P2n, P2c (closed forms) run first. Output of a real point: JSON in --logdir.
Usage: conical_below.py [--only=P1,P2n,P2c,real1,real2,real3] [--methods=W,L,A,R,S] [--mutate=NAME] [--logdir=DIR] [--s0dir=DIR]
       [--controls] [--slow=STEPS] [--wall=SECONDS] [--maxl=STEPS] [--maxt=STEPS] [--trace]
A computation ends as "slow" after --slow accepted steps without reaching the next grid point (default 4000) or after --wall seconds
(default 6 h), and as "steps" after --maxl steps of L (default 40000) or --maxt of A, R, S (default 60000). Exit 1 if a check fails or a control does not fire. Mutations: rank-A, c-sign, lift-sign, walk-order, seed-root, euler, floor-up.
"""
import json
import math
import os
import subprocess
import sys
import time
from collections import namedtuple

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
LOGDIR = OPTS.get("logdir", ".")
TRACE = "trace" in OPTS or bool(os.environ.get("CB_TRACE"))
SLOW = int(OPTS.get("slow", 4000))
WALL = float(OPTS.get("wall", 6 * 3600))
MAXL = int(OPTS.get("maxl", 40000))
MAXT = int(OPTS.get("maxt", 60000))

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

_argv, sys.argv = sys.argv, [sys.argv[0]]
sys.path.insert(0, HERE)
import conical_eta0 as ce  # noqa: E402
sys.argv = _argv

DPS = 60
mp.mp.dps = DPS
sys.set_int_max_str_digits(0)
F0S, F1S, F2S, ETAS = ce.F0, ce.F1, ce.F2, ce.ETA
Seed = namedtuple("Seed", "eta F F1 F2")
GRID = [mp.mpf(10) ** -k for k in range(10, 2, -1)]
G_FLOOR = mp.mpf("1e-2") if MUT == "floor-up" else mp.mpf("1e-20")
EQ_LEVEL = mp.mpf("1e-32")
M_ORDER = 6 if MUT == "walk-order" else 70
RATIO = mp.mpf("0.2")
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY or name.split("-")[0] in ONLY


def S(x, n=30):
    return mp.nstr(x, n)


def relerr(x, ref):
    return abs(x - ref) / abs(ref)


class FlowError(Exception):
    pass


# ---------------------------------------------------------------------------------------------------------------
# the equation as a polynomial in F'' with coefficients polynomial in (F, F', eta)
# ---------------------------------------------------------------------------------------------------------------
def powers(x, m):
    out = [mp.mpf(1)]
    for _ in range(m):
        out.append(out[-1] * x)
    return out


class Eq:
    def __init__(self, expr, kappa, ytil, name):
        P = sp.Poly(sp.expand(expr), F2S, F0S, F1S, ETAS)
        self.terms = [[] for _ in range(4)]
        for (l, i, j, q), c in zip(P.monoms(), P.coeffs()):
            self.terms[l].append((mp.mpf(int(c.p)) / int(c.q), i, j, q))
        allt = [t for ts in self.terms for t in ts]
        self.imax = max(t[1] for t in allt)
        self.jmax = max(t[2] for t in allt)
        self.qmax = max(t[3] for t in allt)
        self.combos = sorted({(t[1], t[2]) for t in allt})
        self.kappa, self.ytil, self.name = kappa, ytil, name

    def coefs(self, F, F1, eta):
        Fp, F1p, ep = powers(F, self.imax), powers(F1, self.jmax), powers(eta, self.qmax)
        return [sum(c * Fp[i] * F1p[j] * ep[q] for c, i, j, q in ts) for ts in self.terms]

    def full(self, F, F1, eta, f2):
        """N, N_eta, N_F, N_F', N_F'' and the coefficients a_0..a_3 at the lifted state"""
        Fp, F1p, ep = powers(F, self.imax), powers(F1, self.jmax), powers(eta, self.qmax)
        a, aE, aF, aG = [], [], [], []
        for ts in self.terms:
            s = sE = sF = sG = mp.mpf(0)
            for c, i, j, q in ts:
                cb = c * Fp[i] * F1p[j] * ep[q]
                s += cb
                if q:
                    sE += c * q * Fp[i] * F1p[j] * ep[q - 1]
                if i:
                    sF += c * i * Fp[i - 1] * F1p[j] * ep[q]
                if j:
                    sG += c * j * Fp[i] * F1p[j - 1] * ep[q]
            a.append(s)
            aE.append(sE)
            aF.append(sF)
            aG.append(sG)
        p = powers(f2, 3)
        N = sum(a[l] * p[l] for l in range(4))
        Ne = sum(aE[l] * p[l] for l in range(4))
        NF = sum(aF[l] * p[l] for l in range(4))
        NG = sum(aG[l] * p[l] for l in range(4))
        N2 = a[1] + 2 * a[2] * f2 + 3 * a[3] * p[2]
        return N, Ne, NF, NG, N2, a


def real_eq():
    return Eq(ce.N_expr(2), lambda F, eta: F * F - eta * eta - 1,
              lambda F, F1, eta: F1 - eta / (2 * F), "conical")


def plant_eq(a, c2, R, eta0):
    kap = eta0 - ETAS
    return Eq((F2S - R) * (a * kap * F2S**2 + F1S * F2S + c2), lambda F, eta: eta0 - eta, lambda F, F1, eta: F1, "plant")


WINDOW = DEAD = mp.mpf("1e-8")
NWIN = [0]


def cubic_roots(b2, b1, b0, hint):
    """roots of w^3 + b2 w^2 + b1 w + b0: Newton from hint, the other two by deflation, each polished. Where Newton does not
    settle (the roots next to the hint are a nearly double or complex pair) the pair is read off the critical point of the cubic"""
    tolr, tolg = mp.mpf(10) ** -(DPS - 6), mp.mpf(10) ** -(DPS - 4)
    w = hint
    for _ in range(300):
        G = ((w + b2) * w + b1) * w + b0
        dG = (3 * w + 2 * b2) * w + b1
        if dG == 0:
            if abs(G) <= tolg * (abs(w) ** 3 + abs(b2 * w * w) + abs(b1 * w) + abs(b0)):
                break
            w = None
            break
        dw = G / dG
        w -= dw
        if abs(dw) <= tolr * abs(w) or G == 0:
            break
        if abs(G) <= tolg * (abs(w) ** 3 + abs(b2 * w * w) + abs(b1 * w) + abs(b0)):
            break
    else:
        w = None
    if w is None:
        disc = b2 * b2 - 3 * b1
        if disc < 0:
            raise FlowError("no critical point")
        sq = mp.sqrt(disc)
        wc = min(((-b2 + sq) / 3, (-b2 - sq) / 3), key=lambda x: abs(x - hint))
        G2 = 6 * wc + 2 * b2
        if G2 == 0:
            raise FlowError("triple root")
        G = ((wc + b2) * wc + b1) * wc + b0
        dl = mp.sqrt(-2 * G / G2)
        w3 = -b2 - 2 * wc
        for _ in range(3):
            G = ((w3 + b2) * w3 + b1) * w3 + b0
            dG = (3 * w3 + 2 * b2) * w3 + b1
            if dG == 0:
                break
            w3 -= G / dG
        p = b2 + w3
        re = -p / 2
        if isinstance(dl, mp.mpf):
            two = []
            for x in (re + dl, re - dl):
                for _ in range(3):
                    G = ((x + b2) * x + b1) * x + b0
                    dG = (3 * x + 2 * b2) * x + b1
                    if dG == 0:
                        break
                    x -= G / dG
                two.append(x)
            two.sort(key=lambda x: abs(x - hint))
            return two + [w3]
        return [mp.mpc(re, dl.imag), mp.mpc(re, -dl.imag), w3]
    p = b2 + w
    sq = mp.sqrt(p * p - 4 * (b1 + w * p))
    rts = [w, (-p + sq) / 2, (-p - sq) / 2]
    for k in (1, 2):
        x = rts[k]
        for _ in range(3):
            G = ((x + b2) * x + b1) * x + b0
            dG = (3 * x + 2 * b2) * x + b1
            if dG == 0:
                break
            x -= G / dG
        rts[k] = x
    return rts


def real_part(x):
    """a real root, or the real part of a pair whose imaginary part is below WINDOW (the roots are a double root to that order)"""
    if isinstance(x, mp.mpc):
        if abs(x.imag) > WINDOW * abs(x):
            raise FlowError("complex root")
        NWIN[0] += 1
        return x.real
    return x


def taylor(eq, eta0, F, F1, F2, M):
    f = [F, F1, F2 / 2]
    F2s = [F2]
    imax, jmax = eq.imax, eq.jmax
    Fk = [[F**i] for i in range(imax + 1)]
    F1k = [[F1**j] for j in range(jmax + 1)]
    G = {(i, j): [F**i * F1**j] for i, j in eq.combos}
    F2k = [None, [F2], [F2**2], [F2**3]]
    ep = [[mp.binomial(q, r) * eta0 ** (q - r) for r in range(q + 1)] for q in range(eq.qmax + 1)]
    A = [[] for _ in range(4)]

    def acoef(l, n):
        s = mp.mpf(0)
        for c, i, j, q in eq.terms[l]:
            g = G[(i, j)]
            s += c * sum(ep[q][r] * g[n - r] for r in range(min(q, n) + 1))
        return s

    for l in range(4):
        A[l].append(acoef(l, 0))
    N0 = A[0][0] + A[1][0] * F2 + A[2][0] * F2**2 + A[3][0] * F2**3
    for n in range(1, M + 1):
        if imax:
            Fk[1].append(f[n])
        for i in range(2, imax + 1):
            Fk[i].append(sum(Fk[1][u] * Fk[i - 1][n - u] for u in range(n + 1)))
        if jmax:
            F1k[1].append((n + 1) * f[n + 1])
        for j in range(2, jmax + 1):
            F1k[j].append(sum(F1k[1][u] * F1k[j - 1][n - u] for u in range(n + 1)))
        for i, j in eq.combos:
            if i == 0 and j == 0:
                G[(i, j)].append(mp.mpf(0))
            elif j == 0:
                G[(i, j)].append(Fk[i][n])
            elif i == 0:
                G[(i, j)].append(F1k[j][n])
            else:
                G[(i, j)].append(sum(Fk[i][u] * F1k[j][n - u] for u in range(n + 1)))
        for l in range(4):
            A[l].append(acoef(l, n))
        F2k[1].append(mp.mpf(0))
        F2k[2].append(sum(F2s[u] * F2s[n - u] for u in range(1, n)))
        F2k[3].append(sum(F2s[u] * F2k[2][n - u] for u in range(n)))
        Nn = A[0][n] + sum(A[l][m] * F2k[l][n - m] for l in (1, 2, 3) for m in range(n + 1))
        N2 = A[1][0] + 2 * A[2][0] * F2s[0] + 3 * A[3][0] * F2s[0] ** 2
        F2n = -Nn / N2
        F2s.append(F2n)
        f.append(F2n / ((n + 1) * (n + 2)))
        F2k[1][n] = F2n
        F2k[2][n] += 2 * F2s[0] * F2n
        F2k[3][n] += 3 * F2s[0] ** 2 * F2n
    return f, N0


def radius(f, M):
    lo = max(3, M - 10)
    m = max((abs(f[k]) ** (mp.mpf(1) / k) for k in range(lo, len(f)) if f[k] != 0), default=mp.mpf(0))
    return 1 / m if m > 0 else mp.inf


def horner(c, t):
    s = c[-1]
    for x in reversed(c[:-1]):
        s = s * t + x
    return s


def series_at(f, t):
    d1 = [k * f[k] for k in range(1, len(f))]
    d2 = [k * (k - 1) * f[k] for k in range(2, len(f))]
    return horner(f, t), horner(d1, t), horner(d2, t)


# ---------------------------------------------------------------------------------------------------------------
# diagnostics at a lifted state (d, v, z3, F''): v = F - F_s0, z3 = F' - F'_s0
# ---------------------------------------------------------------------------------------------------------------
def diag(eq, s0, d, v, z3, F2, with_g=True):
    eta, F, F1 = s0.eta - d, s0.F + v, s0.F1 + z3
    N, Ne, NF, NG, N2, a = eq.full(F, F1, eta, F2)
    T = Ne + F1 * NF + F2 * NG
    den = abs(Ne) + abs(F1 * NF) + abs(F2 * NG)
    scale = sum(abs(a[l]) * abs(F2) ** l for l in range(4))
    out = dict(d=d, v=v, z3=z3, F2=F2, F=F, F1=F1, eta=eta, y=eq.ytil(F, F1, eta), kap=eq.kappa(F, eta),
               Nres=abs(N) / scale if scale else mp.mpf(0), N2=N2, T=T, Tt=abs(T) / den if den else mp.mpf(0), a3=a[3],
               rel=abs(N2) / (abs(a[1]) + 2 * abs(a[2] * F2) + 3 * abs(a[3]) * F2 * F2))
    out["g"], out["other"] = mp.mpf(0), F2
    if with_g and a[3] != 0:
        a3 = a[3]
        w = a3 * F2
        try:
            rts = cubic_roots(a[2], a[1] * a3, a[0] * a3 * a3, w)
        except FlowError:
            out["g"] = mp.nan
            return out
        oth = min(rts[1:], key=lambda r: abs(r - w))
        out["g"] = abs(w - oth) / (abs(w) + abs(oth))
        out["other"] = oth / a3
    return out


# ---------------------------------------------------------------------------------------------------------------
# Gragg-Bulirsch-Stoer extrapolation with exact landing on a grid value of Z[0] (d)
# ---------------------------------------------------------------------------------------------------------------
def mmid(fn, t, Z, k0, H, n):
    h = H / n
    z0 = Z
    z1 = [a + h * b for a, b in zip(Z, k0)]
    for i in range(1, n):
        k = fn(t + i * h, z1)
        z2 = [a + 2 * h * b for a, b in zip(z0, k)]
        z0, z1 = z1, z2
    k = fn(t + H, z1)
    return [(a + b + h * c) / 2 for a, b, c in zip(z0, z1, k)]


def bs_step(fn, begin, t, Z, k0, H, floors, tol, jmax=16):
    if MUT == "euler":
        return [a + H * b for a, b in zip(Z, k0)], 1
    sc = [abs(z) + fl for z, fl in zip(Z, floors)]
    T = []
    for j in range(jmax):
        n = 2 * (j + 1)
        begin()
        try:
            row = [mmid(fn, t, Z, k0, H, n)]
        except FlowError:
            return None
        for k in range(1, j + 1):
            ratio = (mp.mpf(n) / (2 * (j + 1 - k))) ** 2
            row.append([a + (a - b) / (ratio - 1) for a, b in zip(row[k - 1], T[j - 1][k - 1])])
        T.append(row)
        if j >= 1:
            err = max(abs(a - b) / s for a, b, s in zip(row[j], row[j - 1], sc))
            if err < tol:
                return row[j], j + 1
    return None


class XiField:
    """the flow with d as the independent variable (exact landing on a grid value)"""

    def __init__(self, flow):
        self.flow = flow

    def f(self, xi, Y):
        k = self.flow.f(0, [xi] + Y)
        return [x / k[0] for x in k[1:]]


def land(flow, Z, target, depth=0):
    if depth > 40:
        return None
    xf = XiField(flow)
    flow.begin_at(Z)
    k0 = xf.f(Z[0], Z[1:])
    H = target - Z[0]
    out = bs_step(xf.f, flow.begin, Z[0], Z[1:], k0, H, flow.floors[1:], flow.tol)
    if out is None:
        mid = Z[0] + H / 2
        Zm = land(flow, Z, mid, depth + 1)
        return None if Zm is None else land(flow, Zm, target, depth + 1)
    return [target] + out[0]


def advance(flow, Z, fZ, H):
    flow.amb = 0
    flow.begin_at(Z)
    fZ = flow.f(0, Z)
    out = bs_step(flow.f, flow.begin, 0, Z, fZ, H, flow.floors, flow.tol)
    if out is not None and flow.amb and H > flow.hamb:
        return None
    return out


def locate_fold(flow, Z, fZ, H):
    """largest step s in (0, H) along the orbit from Z with dd/ds > 0 at its end; returns the state there"""
    lo, hi = mp.mpf(0), H
    best = Z
    for _ in range(110):
        mid = (lo + hi) / 2
        out = advance(flow, Z, fZ, mid)
        if out is not None and flow.f(0, out[0])[0] > 0:
            lo, best = mid, out[0]
        else:
            hi = mid
    return best


def follow(flow, Z, grid, H, hmin, maxsteps, gi=0, log=None, label=""):
    """integrate dZ/dt = flow.f(t, Z) from Z (Z[0] = d increasing) landing on every grid value. flow.stop(Z, fZ) ends it early,
    flow.folds says dd/dt <= 0 is a fold. Returns (records at grid values, accepted states, reason, final Z, steps)"""
    hist, recs, steps, reason = [Z], {}, 0, "done"
    fZ = flow.f(0, Z)
    t0, since = time.time(), 0
    while gi < len(grid):
        if steps >= maxsteps:
            reason = "steps"
            break
        if since >= SLOW or time.time() - t0 > WALL:
            reason = f"slow at d = {S(Z[0], 25)} ({since} steps since the last grid point, {time.time() - t0:.0f} s)"
            break
        out = advance(flow, Z, fZ, H)
        if TRACE:
            print(f"      d {S(Z[0], 24)} H {S(H, 4)} {'rej' if out is None else out[1]} amb {flow.amb} nev {flow.nev}", flush=True)
        if out is None:
            H /= mp.mpf("2.5")
            if H < hmin:
                reason = f"stalled at d = {S(Z[0], 25)} (step {S(H, 3)} below {S(hmin, 3)})"
                break
            continue
        Zn, cols = out
        fn = flow.f(0, Zn)
        if flow.folds and fn[0] <= 0:
            Z = locate_fold(flow, Z, fZ, H)
            hist.append(Z)
            reason = "fold"
            break
        landed = False
        if Zn[0] >= grid[gi]:
            Zl = land(flow, Z, grid[gi])
            if Zl is None:
                H /= 2
                if H < hmin:
                    reason = f"landing failed at d = {S(Z[0], 25)}"
                    break
                continue
            Zn, landed = Zl, True
            fn = flow.f(0, Zn)
        Z, fZ = Zn, fn
        steps += 1
        since += 1
        flow.accept(Z)
        hist.append(Z)
        why = flow.stop(Z, fZ)
        if landed:
            recs[gi] = Z
            if log:
                log(f"    {label} d = {S(grid[gi], 3)}: step {steps}, H {S(H, 3)}, evals {flow.nev}, {time.time() - t0:.0f} s")
            gi += 1
            since = 0
        if why:
            reason = why
            break
        H *= (mp.mpf("1.3") if cols <= flow.target - 2 else mp.mpf("0.7") if cols >= flow.target + 3 else 1)
    return recs, hist, reason, Z, steps


# ---------------------------------------------------------------------------------------------------------------
# A, R, S: the tau-flow of #185 on kappa > 0, state Z = (d, v, z3), w = a3 F'' a root of the monic cubic
# ---------------------------------------------------------------------------------------------------------------
class TauFlow:
    def __init__(self, eq, s0, mode, w0, rank, d0):
        self.eq, self.s0, self.mode, self.rank = eq, s0, mode, rank
        a3 = eq.coefs(s0.F + 0, s0.F1, s0.eta - d0)[3]
        self.rho = 1 if a3 > 0 else -1
        self.w_acc = self.w_last = w0
        self.hd, self.hw = [mp.mpf(d0)], [w0]
        self.wmap = {}
        self.amb = self.nev = self.dead = 0
        self.w_hist = w0
        self.hamb = mp.mpf("1e-12")
        self.folds = False
        self.tol, self.target = mp.mpf(10) ** -24, 8
        self.floors = [d0, abs(s0.F1) * d0, abs(s0.F2) * d0]

    def begin(self):
        self.w_last = self.w_acc

    def begin_at(self, Z):
        self.w_last = self.w_acc

    def accept(self, Z):
        self.w_acc = self.w_last
        self.wmap[Z[0]] = self.w_acc
        if Z[0] != self.hd[-1]:
            self.hd.append(Z[0])
            self.hw.append(self.w_hist)
            del self.hd[:-3], self.hw[:-3]

    def refw(self, d):
        """w at d extrapolated (quadratic, through the last three accepted states) from the accepted states"""
        pts = list(zip(self.hd, self.hw))
        tot = mp.mpf(0)
        for i, (di, wi) in enumerate(pts):
            term = wi
            for j, (dj, _) in enumerate(pts):
                if i != j:
                    term *= (d - dj) / (di - dj)
            tot += term
        return tot

    def stop(self, Z, fZ):
        return None

    def pick(self, rts, ref):
        """the root followed: rank (R) or the one nearest ref (A). A pair closer than DEAD (relative), real or complex, is read as its
        mean, so that a double root does not make the field noisy; A then records ref in place of the pair"""
        rr = sorted(real_part(r) for r in rts)
        if self.mode == "R":
            k = self.rank
        else:
            dist = sorted((abs(r - ref), i) for i, r in enumerate(rr))
            k = dist[0][1]
            if dist[0][0] > dist[1][0] / 2 and dist[1][0] > mp.mpf("1e-25") * abs(rr[k]):
                self.amb += 1
        w = rr[k]
        nb = min((j for j in range(3) if j != k), key=lambda j: abs(rr[j] - w))
        if abs(rr[nb] - w) <= DEAD * abs(w):
            self.dead += 1
            self.w_hist = ref if self.mode == "A" else (w + rr[nb]) / 2
            return (w + rr[nb]) / 2
        self.w_hist = w
        return w

    def f(self, t, Z):
        s0 = self.s0
        d, v, z3 = Z
        eta, F, F1 = s0.eta - d, s0.F + v, s0.F1 + z3
        a = self.eq.coefs(F, F1, eta)
        a3 = a[3]
        ref = self.refw(d)
        rts = cubic_roots(a[2], a[1] * a3, a[0] * a3 * a3, ref)
        w = self.pick(rts, ref)
        self.w_last = w
        self.nev += 1
        al = self.rho * a3
        return [al, -F1 * al, -self.rho * w]

    def roots_at(self, Z):
        s0 = self.s0
        d, v, z3 = Z
        eta, F, F1 = s0.eta - d, s0.F + v, s0.F1 + z3
        a = self.eq.coefs(F, F1, eta)
        a3 = a[3]
        return a3, cubic_roots(a[2], a[1] * a3, a[0] * a3 * a3, self.w_acc)


# ---------------------------------------------------------------------------------------------------------------
# L: the lifted flow, state Z = (d, v, z3, F''), X = (N_F'', F' N_F'', F'' N_F'', -T) scaled by phi(d)/m0
# ---------------------------------------------------------------------------------------------------------------
class LiftFlow:
    """X scaled by phi(d)/|N_F''| taken at the start of each step: the scale is constant inside a step, so the field is smooth there"""

    def __init__(self, eq, s0, dscale):
        self.eq, self.s0, self.dscale = eq, s0, dscale
        N, Ne, NF, NG, N2, a = eq.full(s0.F, s0.F1, s0.eta, s0.F2)
        self.m = abs(N2)
        self.sigma = -1 if N2 > 0 else 1
        self.amb = self.nev = 0
        self.hamb = mp.mpf(0)
        self.floors = [dscale, abs(s0.F1) * dscale, abs(s0.F2) * dscale, abs(s0.F2) * mp.mpf("1e-6")]
        self.folds = True
        self.rel = mp.mpf(1)
        self.tol, self.target = mp.mpf(10) ** -40, 11

    def begin(self):
        pass

    def begin_at(self, Z):
        d, v, z3, F2 = Z
        N2 = self.eq.full(self.s0.F + v, self.s0.F1 + z3, self.s0.eta - d, F2)[4]
        self.m = abs(N2)

    def accept(self, Z):
        pass

    def f(self, t, Z):
        s0 = self.s0
        d, v, z3, F2 = Z
        eta, F, F1 = s0.eta - d, s0.F + v, s0.F1 + z3
        N, Ne, NF, NG, N2, a = self.eq.full(F, F1, eta, F2)
        T = Ne + F1 * NF + F2 * NG
        k = self.sigma * mp.sqrt(d * d + self.dscale**2) / self.m
        self.rel = abs(N2) / (abs(a[1]) + 2 * abs(a[2] * F2) + 3 * abs(a[3]) * F2 * F2)
        self.nev += 1
        return [-k * N2, F1 * k * N2, F2 * k * N2, k * (T if MUT == "lift-sign" else -T)]

    def stop(self, Z, fZ):
        return "equilibrium" if self.rel < EQ_LEVEL else None


# ---------------------------------------------------------------------------------------------------------------
# the computations on a case
# ---------------------------------------------------------------------------------------------------------------
RES_TOL = mp.mpf(10) ** (10 if MUT == "walk-order" else -44)


def run_walk(eq, s0, log, start=None, maxsteps=6000):
    """Taylor walk from s0, or from start = (d, v, z3, F'') (a state of the orbit, d measured from s0). A step is accepted when |N|/scale at
    its end point is at most RES_TOL; F'' of the accepted state is then moved onto N = 0 by Newton steps (the move is at most that
    residual over N_F'', reported as maxcorr), so the residuals do not add up from step to step. maxres is the residual before the move."""
    t0 = time.time()
    d, v, z3, F2 = start if start else (mp.mpf(0), mp.mpf(0), mp.mpf(0), s0.F2)
    F, F1 = s0.F + v, s0.F1 + z3
    gi = sum(1 for g in GRID if g <= d)
    recs, steps, reason, maxres, rads, shrinks, hist = {}, 0, "done", mp.mpf(0), [], 0, []
    maxcorr = mp.mpf(0)
    while gi < len(GRID):
        if steps >= maxsteps:
            reason = f"steps at d = {S(d, 30)}"
            break
        f, N0 = taylor(eq, s0.eta - d, F, F1, F2, M_ORDER)
        r = radius(f, M_ORDER)
        h = RATIO * r
        rem = GRID[gi] - d
        landed = h >= rem
        if landed:
            h = rem
        while h >= mp.mpf("1e-30"):
            Fn, F1n, F2n = series_at(f, -h)
            dn = GRID[gi] if landed else d + h
            dg = diag(eq, s0, dn, Fn - s0.F, F1n - s0.F1, F2n)
            if dg["Nres"] <= RES_TOL:
                break
            h /= 2
            landed = False
            shrinks += 1
        if h < mp.mpf("1e-30"):
            reason = f"stall at d = {S(d, 30)} (radius {S(r, 3)})"
            break
        N, _, _, _, N2, _ = eq.full(Fn, F1n, s0.eta - dn, F2n)
        corr = abs(N / N2 / F2n)
        if corr < mp.mpf("1e-30"):
            F2n -= N / N2
            maxcorr = max(maxcorr, corr)
            dgp = diag(eq, s0, dn, Fn - s0.F, F1n - s0.F1, F2n)
            dgp["Nres"] = dg["Nres"]
            dg = dgp
        F, F1, F2, d = Fn, F1n, F2n, dn
        steps += 1
        rads.append(r)
        hist.append(dg)
        maxres = max(maxres, dg["Nres"])
        if landed:
            recs[gi] = dg
            log(f"    W d = {S(GRID[gi], 3)}: step {steps}, radius {S(r, 3)}, {time.time() - t0:.0f} s")
            gi += 1
    return dict(recs=recs, reason=reason, steps=steps, maxres=maxres, d_end=d, time=time.time() - t0, shrinks=shrinks, hist=hist,
                radius0=(rads[0] if rads else None), maxcorr=maxcorr)


def seed_jet(eq, s0, d0):
    f, N0 = taylor(eq, s0.eta, s0.F, s0.F1, s0.F2, 12)
    F, F1, F2 = series_at(f, -d0)
    return F - s0.F, F1 - s0.F1, F2, abs(N0)


def run_tau(eq, s0, mode, d0, log, start=None):
    """mode A: root by continuity, R: root by rank, S: A until start (a stored state and its neighbor root), then continuity"""
    t0, nw0 = time.time(), NWIN[0]
    v, z3, F2j, N0 = seed_jet(eq, s0, d0)
    Z = [d0, v, z3]
    eta, F, F1 = s0.eta - d0, s0.F + v, s0.F1 + z3
    a = eq.coefs(F, F1, eta)
    w0 = a[3] * F2j
    rts = sorted((real_part(r) for r in cubic_roots(a[2], a[1] * a[3], a[0] * a[3] ** 2, w0)))
    rank = min(range(3), key=lambda k: abs(rts[k] - w0))
    if MUT == "seed-root" and mode == "A":
        w0 = rts[(rank + 1) % 3]
    flow = TauFlow(eq, s0, "R" if mode == "R" or MUT == "rank-A" else "A", w0, rank, d0)
    gi = 0
    if start is not None:
        Z, flow.w_acc = list(start[0]), start[1]
        flow.w_last = flow.w_acc
        flow.hd, flow.hw = [Z[0]], [flow.w_acc]
        gi = sum(1 for g in GRID if g <= Z[0])
    recs, hist, reason, Zend, steps = follow(flow, Z, GRID, mp.mpf("0.1"), mp.mpf("1e-14"), MAXT, gi=gi, log=log, label=mode)
    return dict(recs={k: diag_tau(eq, s0, flow, Zk) for k, Zk in recs.items()}, reason=reason, steps=steps, nev=flow.nev, nwin=NWIN[0] - nw0, dead=flow.dead,
                time=time.time() - t0, hist=hist, d_end=Zend[0], N0=N0, w0=w0, seed=(d0, v, z3, F2j), flow=flow)


def diag_tau(eq, s0, flow, Z):
    d, v, z3 = Z
    a3 = eq.coefs(s0.F + v, s0.F1 + z3, s0.eta - d)[3]
    return diag(eq, s0, d, v, z3, flow.wmap[d] / a3)


def run_lift(eq, s0, dscale, log):
    t0 = time.time()
    flow = LiftFlow(eq, s0, dscale)
    Z = [mp.mpf(0), mp.mpf(0), mp.mpf(0), s0.F2]
    recs, hist, reason, Zend, steps = follow(flow, Z, GRID, mp.mpf("0.1"), mp.mpf("1e-45"), MAXL, log=log, label="L")
    hd = [diag(eq, s0, *Zk) for Zk in hist]
    return dict(recs={k: diag(eq, s0, *Zk) for k, Zk in recs.items()}, reason=reason, steps=steps, nev=flow.nev, time=time.time() - t0,
                hist=hd, d_end=Zend[0], maxres=max(h["Nres"] for h in hd), flow=flow)


# ---------------------------------------------------------------------------------------------------------------
# plants: N = (F'' - R) Q, Q = a kappa F''^2 + y F'' + c^2, kappa = eta0 - eta, y = F'. Closed form with p = -F'' as parameter.
# ---------------------------------------------------------------------------------------------------------------
class Plant:
    def __init__(self, a, c2, C, R, eta0=1, F0=2):
        self.a, self.c2, self.C, self.R = (mp.mpf(x.p) / x.q if hasattr(x, "p") else mp.mpf(x) for x in (a, c2, C, R))
        self.eq = plant_eq(a, c2, R, eta0)
        self.y0 = self.c2 / self.C
        self.s0 = Seed(mp.mpf(eta0), mp.mpf(F0), self.y0, -self.C)
        self.kz = self.c2 / self.C**2
        self.c = mp.sqrt(abs(self.c2))
        self.r = (2 - self.a) / (1 - self.a) if self.a != 1 else None

    def kappa(self, p):
        return self.c2 * (1 - (p / self.C) ** self.r) / ((2 - self.a) * p * p)

    def dkappa(self, p):
        return self.c2 / (2 - self.a) * (-2 / p**3 - (self.r - 2) * self.C ** -self.r * p ** (self.r - 3))

    def y(self, p):
        return self.a * self.kappa(p) * p + self.c2 / p

    def p_at(self, kap):
        """p on the orbit through (kappa = 0, p = C) at kappa; None past the fold"""
        C = self.C
        if self.a < 1:
            lo, hi = mp.mpf(0), C
            for _ in range(300):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if self.kappa(mid) > kap else (lo, mid)
            return (lo + hi) / 2
        pf = self.p_fold()
        if kap > self.kappa(pf):
            return None
        lo, hi = C, pf
        for _ in range(300):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if self.kappa(mid) < kap else (lo, mid)
        return (lo + hi) / 2

    def p_fold(self):
        """the maximum of kappa(p) for a > 1: (p/C)^r = 2 (a - 1)/a"""
        return self.C * (2 * (self.a - 1) / self.a) ** (1 / self.r)

    def v_at(self, p):
        return -mp.quad(lambda q: self.y(q) * self.dkappa(q), [self.C, p])

    def exact(self, d):
        """(y, v, F'') of the orbit from the crossing at d = kappa; None past the fold"""
        if self.a == 1:
            return self.line(d)
        p = self.p_at(d)
        if p is None:
            return None
        return self.y(p), self.v_at(p), -p

    def line(self, d):
        y = self.y0 + self.C * d
        return y, -(self.y0 * d + self.C * d * d / 2), -self.C

    def env(self, d):
        c, kz = self.c, self.kz
        if d <= kz:
            return self.line(d)
        y = 2 * c * mp.sqrt(d)
        yz, vz, _ = self.line(kz)
        return y, vz - (4 * c / 3) * (d ** mp.mpf(1.5) - kz ** mp.mpf(1.5)), -c / mp.sqrt(d)

    def hyb(self, d, k2):
        c = self.c
        if d <= k2:
            return self.env(d)
        s2 = mp.sqrt(k2)
        ve = self.env(k2)[1]
        return c * d / s2 + c * s2, ve - (c / s2 * (d * d - k2 * k2) / 2 + c * s2 * (d - k2)), -c / s2

    def kappa2(self, d, y):
        """the Clairaut branch parameter kappa_2 = s_-^2 of a point (d, y), s_- the smaller root of s^2 - (y/c) s + d"""
        D = (y / self.c) ** 2 - 4 * d
        if D < 0:
            return None
        return ((y / self.c - mp.sqrt(D)) / 2) ** 2


# ---------------------------------------------------------------------------------------------------------------
# ---------------------------------------------------------------------------------------------------------------
# drivers
# ---------------------------------------------------------------------------------------------------------------
def log(m):
    print(m, flush=True)


def ref_from(info):
    return {k: (dg["y"], dg["v"], dg["F2"]) for k, dg in info["recs"].items()}


def ref_plant(pl):
    out = {}
    for k, d in enumerate(GRID):
        ex = pl.exact(d)
        if ex is not None:
            out[k] = ex
    return out


def worst(info, ref):
    w, n = mp.mpf(0), 0
    for k, dg in info["recs"].items():
        if k in ref:
            y, v, f2 = ref[k]
            w = max(w, relerr(dg["y"], y), relerr(dg["v"], v), relerr(dg["F2"], f2))
            n += 1
    return w, n


def gmin(info):
    """least g over the accepted states (the first state excluded) and the d of it"""
    best = (mp.mpf(2), None)
    for h in info["hist"][1:]:
        if h["g"] < best[0]:
            best = (h["g"], h["d"])
    return best


def dump(label, method, info, extra=None):
    os.makedirs(LOGDIR, exist_ok=True)
    keys = ("y", "v", "z3", "F2", "kap", "Nres", "g", "N2", "Tt")
    out = dict(reason=info["reason"], steps=info["steps"], time=info["time"], d_end=S(info["d_end"], 30),
               recs={S(GRID[k], 3): {q: S(dg[q], 45) for q in keys} for k, dg in info["recs"].items()}, **(extra or {}))
    h = info["hist"]
    if method in ("W", "L") and len(h) > 1 and isinstance(h[0], dict):
        gm = min(h[1:], key=lambda x: x["g"])
        stride = max(1, len(h) // 400)
        out["gmin"] = dict(g=S(gm["g"], 12), d=S(gm["d"], 12), kap=S(gm["kap"], 12), y=S(gm["y"], 12), Tt=S(gm["Tt"], 6))
        out["last"] = dict(d=S(h[-1]["d"], 20), rel=S(h[-1]["rel"], 6), Tt=S(h[-1]["Tt"], 6), g=S(h[-1]["g"], 12))
        out["trace"] = [dict(d=S(x["d"], 8), g=S(x["g"], 6), kap=S(x["kap"], 8), y=S(x["y"], 8), Tt=S(x["Tt"], 6)) for x in h[1::stride]]
    with open(os.path.join(LOGDIR, f"{label}_{method}.json"), "w") as fh:
        json.dump(out, fh, indent=1)


def end_state(eq, s0, info):
    """diagnostics at the last accepted state of a computation: where it stopped and why (a3, N_F'', root gap, F'')"""
    h = info["hist"]
    if len(h) < 2:
        return None
    if isinstance(h[-1], dict):
        dg = h[-1]
    else:
        d, v, z3 = h[-1]
        w = info["flow"].wmap.get(d)
        a3 = eq.coefs(s0.F + v, s0.F1 + z3, s0.eta - d)[3]
        if w is None or a3 == 0:
            return None
        dg = diag(eq, s0, d, v, z3, real_part(w) / a3)
    return {q: S(dg[q], 12) for q in ("d", "kap", "y", "F2", "a3", "rel", "g", "Tt", "Nres")}


def branch_label(pl, d, y, v):
    for name, ex in (("LINE", pl.line(d)), ("ENV", pl.env(d))):
        if relerr(y, ex[0]) < mp.mpf("1e-12") and relerr(v, ex[1]) < mp.mpf("1e-12"):
            return name
    k2 = pl.kappa2(d, y)
    if k2 is not None and k2 >= pl.kz * (1 - mp.mpf("1e-9")):
        h = pl.hyb(d, k2)
        if relerr(y, h[0]) < mp.mpf("1e-12") and relerr(v, h[1]) < mp.mpf("1e-12"):
            return f"HYB({S(k2, 6)})"
    return "OTHER"


def path_label(pl, info):
    """branch of the last grid point reached, and the grid points past it where it stopped"""
    if not info["recs"]:
        return "none"
    k = max(info["recs"])
    dg = info["recs"][k]
    return branch_label(pl, GRID[k], dg["y"], dg["v"]) + ("" if k == len(GRID) - 1 else f" (to d = {S(GRID[k], 3)})")


def switch_state(info, flow):
    """the state of A where the relative root gap has its first local minimum below 1 (else its least value), with the neighbor root"""
    h = info["hist"]
    gs = []
    for Z in h:
        d, v, z3 = Z
        eta, F, F1 = flow.s0.eta - d, flow.s0.F + v, flow.s0.F1 + z3
        a = flow.eq.coefs(F, F1, eta)
        a3 = a[3]
        w = info["flow"].wmap.get(d, info["w0"])
        rts = cubic_roots(a[2], a[1] * a3, a[0] * a3 * a3, w)
        oth = min(rts[1:], key=lambda r: abs(r - w))
        gs.append((abs(w - oth) / (abs(w) + abs(oth)), oth))
    pick = None
    for i in range(1, len(gs) - 1):
        if gs[i][0] < gs[i - 1][0] and gs[i][0] <= gs[i + 1][0] and gs[i][0] < mp.mpf("0.5"):
            pick = i
            break
    if pick is None:
        pick = min(range(1, len(gs)), key=lambda i: gs[i][0])
    return h[pick], real_part(gs[pick][1]), gs[pick][0], pick


def classify(L, W):
    """the rule of 1.3 on L, repeated on W; returns (class, detail)"""
    if not L["hist"]:
        return "?", f"L {L['reason']}"
    gl, dgl = gmin(L)
    gw, dgw = gmin(W) if W and W.get("hist") else (mp.mpf(2), None)
    last = L["hist"][-1]
    tt = last["Tt"]
    if L["reason"] == "done" and (W is None or W["reason"] == "done"):
        ok = min(gl, gw) >= G_FLOOR
        return ("U" if ok else "?"), f"L and W reach d = 1e-3; g_min L {S(gl, 4)} at d = {S(dgl, 4)}, W {S(gw, 4)}"
    if L["reason"] in ("fold", "equilibrium"):
        if tt < mp.mpf("1e-30") and last["rel"] < mp.mpf("1e-30"):
            return "N", f"L stops at d = {S(L['d_end'], 20)} with N_F'' relative {S(last['rel'], 3)}, T~ {S(tt, 3)}"
        if L["reason"] == "fold" and tt >= mp.mpf("1e-30"):
            return "C", f"L folds at d_f = {S(L['d_end'], 20)}, T~ {S(tt, 4)}, N_F'' relative {S(last['rel'], 3)}"
    return "?", f"L {L['reason']}, W {W['reason'] if W else None}, T~ {S(tt, 3)}"


class Case:
    """a plant or a real point: its equation, crossing state and scales"""

    def __init__(self, name, eq, s0, kz, dt, ref=None, pl=None):
        self.name, self.eq, self.s0, self.kz, self.dt, self.ref, self.pl = name, eq, s0, kz, dt, ref, pl
        self.res = {}


def guard(label, fn):
    try:
        return fn()
    except (FlowError, ArithmeticError, ValueError) as ex:
        log(f"    {label} raised {type(ex).__name__}: {ex}")
        return dict(recs={}, reason=f"raised {type(ex).__name__}: {ex}", steps=0, nev=0, time=0.0, hist=[], d_end=mp.mpf(0), maxres=mp.inf, w0=None)


def methods_wanted():
    return OPTS["methods"].split(",") if "methods" in OPTS else ["W", "L", "A", "R", "S"]


def run_methods(case, methods):
    eq, s0, res = case.eq, case.s0, case.res

    def keep(m):
        if case.pl is None:
            dump(case.name, m, res[m])
    if "W" in methods:
        res["W"] = guard("W", lambda: run_walk(eq, s0, log))
        keep("W")
    if "L" in methods:
        res["L"] = guard("L", lambda: run_lift(eq, s0, case.dt / 10, log))
        keep("L")
    d0 = case.dt * mp.mpf("1e-6")
    if "A" in methods or "S" in methods:
        res["A"] = guard("A", lambda: run_tau(eq, s0, "A", d0, log))
        keep("A")
    if "R" in methods:
        res["R"] = guard("R", lambda: run_tau(eq, s0, "R", d0, log))
        keep("R")
    if "S" in methods and res["A"]["hist"]:
        A = res["A"]
        A["flow"].wmap.setdefault(A["hist"][0][0], A["w0"])
        Z, w_other, g, idx = switch_state(A, case)
        a3 = eq.coefs(s0.F + Z[1], s0.F1 + Z[2], s0.eta - Z[0])[3]
        res["S"] = guard("S", lambda: run_tau(eq, s0, "A", d0, log, start=(Z, w_other)))
        res["WS"] = guard("WS", lambda: run_walk(eq, s0, log, start=(Z[0], Z[1], Z[2], w_other / a3)))
        for k, dg in A["recs"].items():
            if GRID[k] <= Z[0]:
                res["S"]["recs"][k] = res["WS"]["recs"][k] = dg
        res["S"]["switch"] = dict(d=Z[0], g=g, index=idx, F2=w_other / a3)
    return res


def plant_case(name, a, R=3):
    pl = Plant(a, sp.Rational(9, 100), sp.Integer(3000), sp.Integer(R))
    if MUT == "c-sign":
        pl = Plant(a, sp.Rational(-9, 100), sp.Integer(3000), sp.Integer(R))
    return Case(name, pl.eq, pl.s0, pl.kz, pl.kz, ref=None, pl=pl)


def check_plant(case, methods):
    pl, res, nm = case.pl, case.res, case.name
    ref = ref_plant(pl)
    tol = mp.mpf("1e-12")
    a = pl.a
    for m in methods:
        if m not in res or m in ("S",):
            continue
        info = res[m]
        if m == "L":
            check(f"{nm}:L-Nres", info["maxres"] <= mp.mpf("1e-40"), f"max |N|/scale along L {S(info['maxres'], 3)} (<= 1e-40)")
        if m == "W":
            check(f"{nm}:W-Nres", info["maxres"] <= mp.mpf("1e-40"), f"max |N|/scale along W {S(info['maxres'], 3)} (<= 1e-40)")
    if a == 1:
        for m in methods:
            if m in res and m != "S":
                lab = path_label(pl, res[m])
                want = {"W": "LINE", "A": "LINE", "R": "ENV"}.get(m)
                if m in ("W", "A"):
                    check(f"{nm}:{m}-branch", lab == want, f"{m} on {lab}, reason {res[m]['reason']}, predicted {want}")
                if m == "R":
                    at_kz = lab.startswith("LINE (to d") and relerr(res[m]["d_end"], pl.kz) < mp.mpf("1e-3") and not res[m]["reason"] == "done"
                    check(f"{nm}:R-branch", lab.startswith("ENV") or at_kz, f"R on {lab}, reason {res[m]['reason']}; ends on the envelope or at the touching point d = {S(pl.kz, 6)}")
        if "L" in res:
            L = res["L"]
            check(f"{nm}:L-touch", L["reason"] in ("equilibrium", "fold") and abs(L["d_end"] - pl.kz) / abs(pl.kz) < mp.mpf("1e-6"),
                  f"L {L['reason']} at d = {S(L['d_end'], 12)}; touching point d = {S(pl.kz, 12)}")
        for m in ("S", "WS"):
            if m in res:
                check(f"{nm}:{m}-branch", path_label(pl, res[m]) != "OTHER", f"{m} on {path_label(pl, res[m])}, reason {res[m]['reason']}")
        if "L" in res and "W" in res:
            cls, det = classify(res["L"], res["W"])
            check(f"{nm}:class", cls == "N", f"class {cls}: {det}")
    elif a < 1:
        for m in methods:
            if m in res and m != "S":
                w, n = worst(res[m], ref)
                full = len(res[m]["recs"]) == len(GRID)
                check(f"{nm}:{m}-closed", full and w <= tol, f"{m}: worst rel. error {S(w, 3)} over {n} grid points ({res[m]['reason']}); closed form")
        if "S" in res and "WS" in res:
            w, n = worst(res["S"], ref_from(res["WS"]))
            check(f"{nm}:S-vs-W", len(res["S"]["recs"]) == len(GRID) and w <= tol, f"S against a walk from its switch state: {S(w, 3)} over {n} points; switch at d = {S(res['S']['switch']['d'], 6)}, g {S(res['S']['switch']['g'], 4)}")
        if "L" in res and "W" in res:
            cls, det = classify(res["L"], res["W"])
            check(f"{nm}:class", cls == "U", f"class {cls}: {det}")
    else:
        pf = pl.p_fold()
        df = pl.kappa(pf)
        if "L" in res:
            L = res["L"]
            check(f"{nm}:L-fold", L["reason"] == "fold" and relerr(L["d_end"], df) < tol, f"L {L['reason']} at d = {S(L['d_end'], 15)}; closed form d_f = {S(df, 15)} (d_f/kappa_z = {S(df / pl.kz, 6)})")
        if "W" in res:
            W = res["W"]
            check(f"{nm}:W-stall", W["reason"].startswith("stall") and abs(W["d_end"] - df) / df < mp.mpf("1e-6"), f"W {W['reason']}; d_f = {S(df, 15)}")
        for m in ("A", "R"):
            if m in res:
                w, n = worst(res[m], {k: v for k, v in ref.items()})
                check(f"{nm}:{m}-stop", len(res[m]["recs"]) == len([d for d in GRID if d < df]) and w <= tol and abs(res[m]["d_end"] - df) / df < mp.mpf("1e-6"),
                      f"{m} {res[m]['reason']}; d_end = {S(res[m]['d_end'], 12)}, closed form d_f = {S(df, 12)}; worst error before it {S(w, 3)}")
        if "L" in res and "W" in res:
            cls, det = classify(res["L"], res["W"])
            check(f"{nm}:class", cls == "C", f"class {cls}: {det}")


def plants(selected, methods):
    for key, a in (("P1", sp.Integer(1)), ("P2n-2", 1 - sp.Rational(1, 100)), ("P2n-3", 1 - sp.Rational(1, 1000)),
                   ("P2c-2", 1 + sp.Rational(1, 100)), ("P2c-3", 1 + sp.Rational(1, 1000))):
        if not wanted(key):
            continue
        log(f"== plant {key}")
        case = plant_case(key, a)
        run_methods(case, methods)
        for m, info in case.res.items():
            dump(key, m, info)
        check_plant(case, methods)


# ---------------------------------------------------------------------------------------------------------------
# real points
# ---------------------------------------------------------------------------------------------------------------
REAL = {"real1": (1.5, 3000, "-5607.753422"), "real2": (2.0, 3000, "-4547.849256"), "real3": (-2.0, -3000, "4547.849256")}
S0DIR = OPTS.get("s0dir", LOGDIR)


def real_s0(key):
    fi, c, _ = REAL[key]
    path = os.path.join(S0DIR, f"{key}_s0.json")
    if os.path.exists(path):
        j = json.load(open(path))
    else:
        r = ce.kappa_cross(fi, c, mp.mpf("0.02"), dps=DPS)
        eta, F, F1 = r["end"]
        j = dict(eta=S(eta, DPS), F=S(F, DPS), F1=S(F1, DPS), F2=S(r["F2"], DPS), point=[fi, c], dps=DPS)
        os.makedirs(S0DIR, exist_ok=True)
        json.dump(j, open(path, "w"), indent=1)
    return Seed(*(mp.mpf(j[k]) for k in ("eta", "F", "F1", "F2")))


def real_case(key):
    eq = real_eq()
    s0 = real_s0(key)
    yinf = eq.ytil(s0.F, s0.F1, s0.eta)
    c1 = s0.eta * mp.sqrt(s0.eta**2 + 2) / (2 * mp.sqrt(2) * s0.F**2)
    kz = yinf**2 / c1**2
    case = Case(key, eq, s0, kz, kz / s0.eta)
    case.yinf, case.c1 = yinf, c1
    return case


def agree(info, ref, what):
    """first grid d where info differs from ref by more than 1e-12, and the worst relative error up to it and past it"""
    rows = []
    for k in sorted(set(info["recs"]) & set(ref["recs"])):
        a, b = info["recs"][k], ref["recs"][k]
        rows.append((k, max(relerr(a[q], b[q]) for q in ("y", "v", "F2"))))
    first = next((GRID[k] for k, e in rows if e > mp.mpf("1e-12")), None)
    return rows, first


def result(name, ok, detail):
    print(f"[RESULT] {name}: {'agree' if ok else 'differ'}: {detail}", flush=True)


def real_point(key, methods):
    case = real_case(key)
    s0, res = case.s0, case.res
    log(f"== {key}: crossing eta {S(s0.eta, 20)} F {S(s0.F, 20)} F' {S(s0.F1, 20)} F'' {S(s0.F2, 12)}; y_inf {S(case.yinf, 6)}, kappa_z/eta {S(case.dt, 6)}")
    check(f"{key}:crossing", S(s0.F2, 10).startswith(REAL[key][2][:9]) or abs(s0.F2 - mp.mpf(REAL[key][2])) < mp.mpf("1e-6") * abs(s0.F2),
          f"F'' at the crossing {S(s0.F2, 12)} against #185 {REAL[key][2]}")
    run_methods(case, methods)
    for m, info in res.items():
        dump(key, m, info, dict(kappa_z=S(case.kz, 12), d_t=S(case.dt, 12), yinf=S(case.yinf, 12), end=end_state(case.eq, s0, info)))
    for m in ("W", "L"):
        if m in res:
            check(f"{key}:{m}-Nres", res[m]["maxres"] <= mp.mpf("1e-40"), f"max |N|/scale along {m} {S(res[m]['maxres'], 3)} (<= 1e-40), {res[m]['steps']} steps, {res[m]['reason']}")
    if "W" in res:
        for m in ("L", "A", "R", "S"):
            if m in res:
                rows, first = agree(res[m], res["W"], m)
                full = len(res[m]["recs"]) == len(GRID) and len(res["W"]["recs"]) == len(GRID)
                err = max((e for _, e in rows), default=None)
                msg = f"{m} against W over {len(rows)} grid points: worst {S(err, 3) if err is not None else None}, first above 1e-12 at {S(first, 3) if first else None}; {m} {res[m]['reason']}, W {res['W']['reason']}"
                if m == "L":
                    check(f"{key}:L-vs-W", full and first is None, msg)
                else:
                    result(f"{key}:{m}-vs-W", full and first is None, msg)
    if "S" in res and "WS" in res:
        rows, first = agree(res["S"], res["WS"], "S")
        result(f"{key}:S-vs-WS", len(res["S"]["recs"]) == len(GRID) and first is None, f"worst {S(max((e for _, e in rows), default=None), 3)}; switch at {res['S'].get('switch')}")
    if "L" in res and "W" in res:
        cls, det = classify(res["L"], res["W"])
        print(f"[RESULT] {key}:class {cls}: {det}; kappa at g_min {S(next((h['kap'] for h in res['L']['hist'][1:] if h['d'] == gmin(res['L'])[1]), mp.mpf(0)), 6)}", flush=True)
    report_table(case)


def report_table(case):
    """y against the leading-order line and envelope of the Clairaut reduction, per method and grid point"""
    c1, yinf = case.c1, case.yinf
    C = c1**2 / yinf
    for m in ("W", "L", "A", "R", "S"):
        if m not in case.res:
            continue
        for k, dg in sorted(case.res[m]["recs"].items()):
            kap = dg["kap"]
            line, env = C * kap + c1**2 / C, 2 * c1 * mp.sqrt(kap)
            print(f"    {m} d {S(GRID[k], 2):>6} y {S(dg['y'], 12)} y/line {S(dg['y'] / line, 8)} y/env {S(dg['y'] / env, 8)} F'' {S(dg['F2'], 12)} g {S(dg['g'], 4)} Ttilde {S(dg['Tt'], 4)}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# mutations and controls
# ---------------------------------------------------------------------------------------------------------------
MUTATIONS = {
    "rank-A": (["P1:A-branch"], "P1", "L,A", "A picks the root by rank"),
    "c-sign": (["P1:L-touch"], "P1", "L", "plant c^2 -> -c^2"),
    "lift-sign": (["P2n-2:L-Nres"], "P2n-2", "L", "-T -> +T in the lifted field"),
    "walk-order": (["P2n-2:W-closed"], "P2n-2", "W", "walk order 70 -> 6 without the residual test"),
    "seed-root": (["P2n-2:A-closed"], "P2n-2", "A", "A seeded on the other finite root"),
    "euler": (["P2n-2:A-closed", "P2n-2:L-closed"], "P2n-2", "L,A", "Euler in place of BS in A and L"),
    "floor-up": (["P2n-3:class"], "P2n-3", "L,W", "g_floor 1e-20 -> 1e-2"),
}


def run_controls():
    allok = True
    for name, (targets, only, methods, what) in MUTATIONS.items():
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--only={only}", f"--methods={methods}", f"--logdir={os.path.join(LOGDIR, 'mut_' + name)}", f"--slow={250 if only == 'P1' else 20000}"]
        if "dry-controls" in OPTS:
            print("  ", " ".join(cmd))
            continue
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        txt = p.stdout + p.stderr
        fired = p.returncode != 0 and all(f"[FAIL] {t}:" in txt for t in targets)
        other = [ln.split(": ")[0][7:] for ln in txt.splitlines() if ln.startswith("[FAIL]") and not any(ln.startswith(f"[FAIL] {t}:") for t in targets)]
        allok &= fired
        print(f"[{'PASS' if fired else 'FAIL'}] control {name} ({what}): exit {p.returncode}, fires {targets}: {fired}; also fails: {other}; {time.time() - t0:.0f} s", flush=True)
        os.makedirs(LOGDIR, exist_ok=True)
        with open(os.path.join(LOGDIR, f"control_{name}.log"), "w") as fh:
            fh.write(txt)
    return allok


def main():
    t0 = time.time()
    methods = methods_wanted()
    plants(ONLY, methods)
    for key in REAL:
        if ONLY and key in ONLY:
            try:
                real_point(key, methods)
            except Exception as ex:
                import traceback
                traceback.print_exc()
                check(f"{key}:run", False, f"raised {type(ex).__name__}: {ex}")
    bad = [n for n, ok in RESULTS if not ok]
    print(f"{len(RESULTS) - len(bad)} of {len(RESULTS)} checks pass in {time.time() - t0:.0f} s" + (f"; failed: {bad}" if bad else ""), flush=True)
    ctrl_ok = True
    if "controls" in OPTS and MUT is None:
        ctrl_ok = run_controls()
    sys.exit(0 if not bad and ctrl_ok else 1)


if __name__ == "__main__":
    main()
