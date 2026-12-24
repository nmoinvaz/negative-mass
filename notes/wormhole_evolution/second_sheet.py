"""The second sheet of the Ellis resolvent and |W| < 0.2: argument-principle counts of the zeros of the Wronskian J(W) (#290).

J(W) is the Wronskian of the throat solution (even or odd) and the outgoing solution of E2 (ellis_spectrum.py, #272), normalized so that it
does not depend on the matching point, the ray or the far point. The outgoing solution is defined by decay along a ray from l_m; rays
beyond -pi/2 continue J below the negative real axis. The same code (ray planner, edge scan, counting, splitting, polishing) runs on a
planted Schroedinger problem with a c/l^4 tail whose second-sheet pole is known by an independent mpmath route (section REF).

    python3 second_sheet.py run [--only=ref,sheet,planted,ellis] [--mutate=NAME] [--sector=D,parity] [--dump=DIR]

Every check prints PASS or FAIL; the exit status is 1 when any check fails. --mutate=NAME runs a control (see MUTATIONS).
ellis_spectrum.py is imported unchanged.
"""
import json
import os
import sys
import time as _time
import warnings

import mpmath as mp
import numpy as np
from scipy.special import kve

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ellis_spectrum as E  # noqa: E402

warnings.simplefilter("ignore")
MUTATIONS = ("ref_pert", "scan_a", "ref_box", "across_branch", "no_weight", "scan_c", "empty_pole", "shift_off", "no_split",
             "first_sheet", "coarse_edges", "mono_ray", "x1_shift")
MUTATE = None
DUMP = None
RESULTS = []
BEST_SECTOR = None

PLANT = dict(c=3.0, a=1.0, g=-0.3435, b=0.5)
EMPTY = dict(c=3.0, a=1.0, g=0.0, b=0.5)
SING = {"planted": 0.5, 4: 1.0, 5: 0.5990700}          # nearest singularity of the background on the imaginary l axis
TIERS = ((2.0, -2.4), (5.0, -2.8), (8.0, -2.95))        # (l_m, smallest ray angle)
SET1 = dict(T=24.0, rtol=1e-12, mu=0.3, tier0=0, name="S1")
SET2 = dict(T=32.0, rtol=1e-11, mu=0.45, tier0=0, name="S2")
H1, H2 = 0.02, 0.01
STEP_BAR, INT_BAR, DEPTH = 0.6, 0.05, 4
KNOWN = {(4, "even"): -2.6187 + 0.1527j, (5, "even"): -4.2347 + 0.3743j, (4, "odd"): -4.1310 + 0.2149j}   # #272


def check(name, ok, text):
    RESULTS.append((name, bool(ok)))
    print(("PASS    " if ok else "FAIL    ") + name + ": " + text, flush=True)


# ---------------------------------------------------------------------------------------------------- the planted problem
def tail_series(P, K=40):
    v = np.zeros(K + 1)
    for amp, s in ((P["c"], P["a"]), (P["g"], P["b"])):
        for k in range(0, (K - 4) // 2 + 1):
            v[4 + 2 * k] += amp * (-1) ** k * (k + 1) * s ** (2 * k)
    return v


def planted_potential(P):
    return lambda l: P["c"] / (l * l + P["a"] ** 2) ** 2 + P["g"] / (l * l + P["b"] ** 2) ** 2


def planted_start(W, lfar, v, M=16):
    b = np.zeros(M + 1, complex)
    b[0] = 1
    for m in range(1, M + 1):
        s = sum(v[j] * b[m + 1 - j] for j in range(4, m + 2) if m + 1 - j >= 0)
        b[m] = (s - (m - 1) * m * b[m - 1]) / (2 * W * m)
    x = 1 / lfar
    S = sum(b[k] * x ** k for k in range(M + 1))
    Sp = -sum(k * b[k] * x ** (k + 1) for k in range(1, M + 1))
    return S, -W * S + Sp


def J_planted(W, par, theta, sfar, lm, rtol, P):
    """u'' = (W^2 + V) u, outgoing u -> e^{-W l}; J = u_th' u_out - u_th u_out' (constant in l)"""
    V = planted_potential(P)
    f = lambda l, y: [y[1], (W * W + V(l)) * y[0]]
    s = E.path(f, [1.0 + 0j, 0j] if par == "even" else [0j, 1.0 + 0j], 0.0, 1.0, lm, rtol)
    d = np.exp(1j * theta)
    lfar = lm + d * sfar
    S, Sp = planted_start(W, lfar, tail_series(P))
    back = E.path(f, [S, Sp], lfar, d, -sfar, rtol)
    return (s[1] * back[0] - s[0] * back[1]) * np.exp(-W * lfar)


# ---------------------------------------------------------------------------------------------------- the Ellis problem
def offset_c0(n):
    """lim (r0 - l) as l -> infinity: 1 - integral_1^inf (1/sqrt(1 - x^(-2(n-1))) - 1) dx (0 at D = 4)"""
    from scipy.integrate import quad
    u = lambda x: 1 / np.sqrt(1 - x ** (-2.0 * (n - 1))) - 1
    head = quad(lambda s: u(1 + s * s) * 2 * s, 0, 1, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    tail = quad(u, 2, np.inf, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
    return 1 - (head + tail)


C0 = {2: offset_c0(2), 3: offset_c0(3)}


def ellis_amplitude(n, W, rho):
    """A = sqrt(2 z/pi) e^z K_nu(z), z = W rho, nu = (n - 1)/2: the outgoing solution of Y'' - (n/rho) Y' + (n/rho^2) Y = W^2 Y is
    rho^{n/2} e^{-W rho} A; returns A and dA/drho"""
    nu = (n - 1) / 2
    z = W * rho
    k0, k1 = kve(nu, z), kve(nu - 1, z)
    A = np.sqrt(2 * z / np.pi) * k0
    return A, W * (A / (2 * z) + np.sqrt(2 * z / np.pi) * (k0 - k1 - nu / z * k0))


def J_ellis(W, n, par, theta, sfar, lm, rtol, parts=False):
    """analytic Wronskian of the throat and outgoing solutions of E2, divided by r0'^2 r0^n (so independent of l_m), with the outgoing
    solution normalized to rho^{n/2} e^{-W rho}, rho = r0(l)"""
    f = E.rhs_e2(n, W * W)
    R, Rp, Y, Yp = E.frob(n, W * W, par, 0.25)
    s = E.path(f, [R, Rp, Y, Yp], 0.0, 1.0, lm - 0.25, rtol)
    d = np.exp(1j * theta)
    bg = E.path(lambda l, y: [y[1], (n - 1) * y[0] ** (1 - 2 * n)], [s[0], s[1]], lm, d, sfar, rtol)
    lfar = lm + d * sfar
    rho = lfar + C0[n]
    A, dA = ellis_amplitude(n, W, rho)
    back = E.path(f, [bg[0], bg[1], A, (n / (2 * rho) - W) * A + dA], lm, d, -sfar, rtol)
    wr = s[3] * back[2] - s[2] * back[3]
    weight = 1.0 if MUTATE == "no_weight" else s[1] ** 2 * s[0] ** n
    J = wr * rho ** (n / 2) * np.exp(-W * rho) / weight
    if parts:
        pred = (s[1] ** 2 * s[0] ** n) / (rho ** (n / 2) * np.exp(-W * rho) * A) * np.exp(-W * (lfar - lm)) * (lfar / lm) ** (-n / 2)
        return J, pred
    return J


# ---------------------------------------------------------------------------------------------------- ray planner and evaluator
def phi_of(W):
    p = np.arctan2(W.imag, W.real)
    return p + 2 * np.pi if p < 0 else p


def plan(W, S):
    """(l_m, theta, sfar) for W on the sheet reached from the upper half plane through rays below -pi/2, or None"""
    phi = phi_of(W)
    for need in (0.15, 0.05):
        for ti in range(S["tier0"], len(TIERS)):
            lm, thmin = TIERS[ti]
            if MUTATE == "mono_ray":
                thmin = max(thmin, -np.pi / 2)
            th = float(np.clip(np.pi / 2 - S["mu"] - phi, thmin, 0.0))
            mu_act = np.pi / 2 - phi - th
            if mu_act >= need:
                m = abs(W) * np.cos(phi + th)
                return lm, th, S["T"] / m
    return None


class Problem:
    """one resolvent problem: kind 'ellis' (D, parity) or 'planted' (potential, parity)"""

    def __init__(self, kind, par, D=None, P=None):
        self.kind, self.par, self.D, self.P = kind, par, D, P
        self.cache = {}
        self.name = ("D=%d %s" % (D, par)) if kind == "ellis" else "planted %s" % par
        self.sing = SING[D] if kind == "ellis" else SING["planted"]

    def raw(self, W, theta, sfar, lm, rtol, parts=False):
        if self.kind == "ellis":
            return J_ellis(W, self.D - 2, self.par, theta, sfar, lm, rtol, parts)
        return J_planted(W, self.par, theta, sfar, lm, rtol, self.P)

    def __call__(self, W, S=SET1):
        W = complex(W)
        key = (round(W.real, 9), round(W.imag, 9), S["name"])
        if key in self.cache:
            return self.cache[key]
        if MUTATE == "first_sheet" and W.imag < 0:
            v = np.conj(self(np.conj(W), S))
        else:
            pl = plan(W, S)
            if pl is None:
                v = None
            else:
                lm, th, sfar = pl
                v = self.raw(W, th, sfar, lm, S["rtol"])
        self.cache[key] = v
        return v


# ---------------------------------------------------------------------------------------------------- counting
def edge_points(x1, x2, y1, y2, h):
    pts = []
    for a, b in (((x1, y1), (x2, y1)), ((x2, y1), (x2, y2)), ((x2, y2), (x1, y2)), ((x1, y2), (x1, y1))):
        k = max(int(np.ceil(np.hypot(b[0] - a[0], b[1] - a[1]) / h - 1e-9)), 2)
        pts += [complex(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])) for t in np.linspace(0, 1, k, endpoint=False)]
    return pts


def loop(prob, box, h, S=SET1):
    pts = edge_points(*box, h)
    vals = [prob(w, S) for w in pts]
    if any(v is None for v in vals):
        return None
    v = np.array(vals)
    ph = np.angle(np.roll(v, -1) / v)
    a = np.abs(v)
    i = int(np.argmin(a))
    return dict(w=ph.sum() / (2 * np.pi), step=float(np.abs(ph).max()), amin=float(a[i]), at=pts[i], amed=float(np.median(a)), n=len(pts))


def count_box(prob, box, S=SET1, depth=0, h1=None, h2=None):
    """returns a list of resolved leaves (box, count, info) and a list of unresolved leaves"""
    h1 = h1 or (0.2 if MUTATE == "coarse_edges" else H1)
    h2 = h2 or (0.1 if MUTATE == "coarse_edges" else H2)
    r1, r2 = loop(prob, box, h1, S), loop(prob, box, h2, S)
    if r1 is None or r2 is None:
        return [], [(box, "uncovered by the ray plan")]
    w1, w2 = r1["w"], r2["w"]
    ok = (abs(w1 - round(w1)) <= INT_BAR and abs(w2 - round(w2)) <= INT_BAR and round(w1) == round(w2) and r2["step"] <= STEP_BAR)
    if MUTATE == "no_split" and depth == 0:
        ok = True
    info = dict(w1=w1, w2=w2, step1=r1["step"], step2=r2["step"], amin1=r1["amin"], amin2=r2["amin"], at=r2["at"], amed=r2["amed"])
    if ok:
        return [(box, int(round(w2)), info)], []
    x1, x2, y1, y2 = box
    if depth >= DEPTH or max(x2 - x1, y2 - y1) < 0.04:
        return [], [(box, "unresolved: w = %.3f, %.3f, step %.2f" % (w1, w2, r2["step"]))]
    f = 0.382
    if (x2 - x1) >= (y2 - y1):
        xm = x1 + f * (x2 - x1)
        parts = [(x1, xm, y1, y2), (xm, x2, y1, y2)]
    else:
        ym = y1 + f * (y2 - y1)
        parts = [(x1, x2, y1, ym), (x1, x2, ym, y2)]
    good, bad = [], []
    for p in parts:
        g, b = count_box(prob, p, S, depth + 1, h1, h2)
        good += g
        bad += b
    return good, bad


def partition(prob, xs, y1, y2, label):
    """boxes between consecutive x edges; the interior edges are shifted (0, -0.05, +0.05, -0.1, +0.1) until every box resolves"""
    res = None
    for sh in (0.0, -0.05, 0.05, -0.1, 0.1):
        e = [xs[0]] + [x + sh for x in xs[1:-1]] + [xs[-1]]
        out = []
        for i in range(len(e) - 1):
            box = (e[i], e[i + 1], y1, y2)
            good, bad = count_box(prob, box)
            out.append((box, good, bad))
        res = (sh, out)
        if all(not bad for _, _, bad in out):
            break
    return res


def polish(prob, w0, S):
    r, it = E.secant(lambda w: prob(w, S), complex(w0), complex(w0) * 1.002 + 0.001j, tol=1e-13, maxit=40)
    return complex(r)


def locate(prob, leaves):
    """zeros in the counted leaves: split each leaf with count > 0 (at 0.382, 0.618, 0.5, ... of the longer side, so that no cut passes
    through a zero) down to 0.06 and polish from the center of each piece at two settings"""
    out = []

    def rec(box, c):
        x1, x2, y1, y2 = box
        if c == 0:
            return
        if max(x2 - x1, y2 - y1) <= 0.06:
            out.append((complex((x1 + x2) / 2, (y1 + y2) / 2), c))
            return
        for f in (0.382, 0.618, 0.5, 0.3, 0.7):
            if (x2 - x1) >= (y2 - y1):
                xm = x1 + f * (x2 - x1)
                parts = [(x1, xm, y1, y2), (xm, x2, y1, y2)]
            else:
                ym = y1 + f * (y2 - y1)
                parts = [(x1, x2, y1, ym), (x1, x2, ym, y2)]
            res = [count_box(prob, q) for q in parts]
            if all(not b for _, b in res):
                for g, _ in res:
                    for qb, qc, _i in g:
                        rec(qb, qc)
                return
        out.append((complex((x1 + x2) / 2, (y1 + y2) / 2), c))
    for box, c, _ in leaves:
        rec(box, c)
    pairs = []
    for c0, c in out:
        try:
            z1, z2 = polish(prob, c0, SET1), polish(prob, c0, SET2)
        except Exception:
            continue
        if abs(z1 - c0) < 0.2 and not any(abs(z1 - p[0]) < 1e-6 for p in pairs):
            pairs.append((z1, z2))
    return pairs


def run_box(prob, box, label, locate_zeros=True):
    t0 = _time.time()
    good, bad = count_box(prob, box)
    total = sum(c for _, c, _ in good)
    amin = min((i["amin2"] for _, _, i in good), default=float("nan"))
    amed = np.median([i["amed"] for _, _, i in good]) if good else float("nan")
    worst = max(good, key=lambda g: g[2]["step2"])[2]["step2"] if good else float("nan")
    where = min(good, key=lambda g: g[2]["amin2"])[2]["at"] if good else None
    zeros = locate(prob, good) if (locate_zeros and total > 0) else []
    nsplit = len(good)
    print("   %s %s: box Re [%.3f, %.3f] Im [%.3f, %.3f]: count %d in %d resolved leaf(s), %d unresolved; edge windings %s; min|J| on edges %.3e at %s "
          "(median |J| %.2e); max phase step %.2f; %.0f s" % (
              prob.name, label, *box, total, nsplit, len(bad), ["%.3f/%.3f" % (i["w1"], i["w2"]) for _, _, i in good][:4], amin,
              "%.4f%+.4fi" % (where.real, where.imag) if where is not None else "-", amed, worst, _time.time() - t0), flush=True)
    for z1, z2 in zeros:
        print("      zero at W = %.8f %+.8fi (S1), %.8f %+.8fi (S2): settings differ by %.1e" % (z1.real, z1.imag, z2.real, z2.imag, abs(z1 - z2)), flush=True)
    for b, why in bad:
        print("      unresolved leaf %s: %s" % (np.round(b, 4), why), flush=True)
    if DUMP:
        with open(os.path.join(DUMP, "boxes.jsonl"), "a") as fh:
            fh.write(json.dumps(dict(problem=prob.name, label=label, box=box, count=total, leaves=len(good), unresolved=len(bad),
                                     amin=amin, amed=float(amed), zeros=[[z1.real, z1.imag, z2.real, z2.imag] for z1, z2 in zeros],
                                     mutate=MUTATE)) + "\n")
    return total, good, bad, zeros


# ---------------------------------------------------------------------------------------------------- the independent route (mpmath only)
def _pmul(mp, p, q):
    r = [mp.mpf(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def _pshift(p, l0):
    p = list(p)
    n = len(p)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            p[j] = p[j] + l0 * p[j + 1]
    return p


class Ref:
    """J of u'' = (W^2 + V) u by Taylor stepping of (l^2+a^2)^2 (l^2+b^2)^2 u'' = [W^2 (..) + c (l^2+b^2)^2 + g (l^2+a^2)^2] u in mpmath, the
    far start from the asymptotic series in mpmath. Shares with the scanning code only the formula of V; own integrator, own series, own path."""

    def __init__(self, c, a, g, b, dps):
        import mpmath as mp
        self.mp = mp
        mp.mp.dps = dps
        self.dps = dps
        self.c, self.a, self.g, self.b = (mp.mpf(repr(float(x))) for x in (c, a, g, b))
        la, lb = [self.a ** 2, 0, 1], [self.b ** 2, 0, 1]
        la2, lb2 = _pmul(mp, la, la), _pmul(mp, lb, lb)
        self.Pol = _pmul(mp, la2, lb2)
        self.Q0 = [self.c * lb2[i] + self.g * la2[i] for i in range(5)] + [0] * 4
        self.sing = [mp.mpc(0, s * x) for s in (1, -1) for x in (self.a, self.b)]
        self.N = int(dps / 0.45) + 8

    def step(self, W2, l0, u, up, h):
        mp = self.mp
        Ps = _pshift(self.Pol, l0)
        Qs = _pshift(self.Q0, l0)
        Qs = [W2 * Ps[i] + Qs[i] for i in range(len(Ps))]
        co = [u, up]
        for m in range(self.N):
            s = mp.mpf(0)
            for j in range(1, len(Ps)):
                k = m - j + 2
                if k >= 2:
                    s += Ps[j] * k * (k - 1) * co[k]
            for j in range(len(Qs)):
                if m - j >= 0:
                    s -= Qs[j] * co[m - j]
            co.append(-s / (Ps[0] * (m + 2) * (m + 1)))
        return mp.polyval(co[::-1], h), mp.polyval([k * co[k] for k in range(len(co) - 1, 0, -1)], h)

    def walk(self, W, zA, zB, u, up, frac=0.3):
        mp = self.mp
        W2 = W * W
        z = mp.mpc(zA)
        while True:
            dz = zB - z
            dist = abs(dz)
            if dist == 0:
                break
            d = min(abs(z - s) for s in self.sing)
            hs = min(frac * d, dist, 1.5 / abs(W))
            h = dz / dist * hs
            u, up = self.step(W2, z, u, up, h)
            z = z + h
            if hs == dist:
                break
        return u, up

    def J(self, W, theta, lm=2, par="even"):
        mp = self.mp
        mp.mp.dps = self.dps
        W = mp.mpc(W)
        T = self.dps * 1.3 + 6
        uin = (mp.mpc(1), mp.mpc(0)) if par == "even" else (mp.mpc(0), mp.mpc(1))
        uin = self.walk(W, mp.mpc(0), mp.mpc(lm), *uin)
        d = mp.expjpi(mp.mpf(theta) / mp.pi)
        sfar = T / (W * d).real
        lfar = lm + d * sfar
        M = int(1.9 * abs(W * lfar)) + 2
        v = {4 + 2 * k: (-1) ** k * (k + 1) * (self.c * self.a ** (2 * k) + self.g * self.b ** (2 * k)) for k in range(M + 4)}
        b = [mp.mpc(1)]
        for m in range(1, M + 1):
            s = sum(v.get(j, 0) * b[m + 1 - j] for j in range(4, m + 2))
            b.append((s - (m - 1) * m * b[m - 1]) / (2 * W * m))
        x = 1 / lfar
        S = sum(b[k] * x ** k for k in range(M + 1))
        Sp = -sum(k * b[k] * x ** (k + 1) for k in range(1, M + 1))
        ou, oup = self.walk(W, lfar, mp.mpc(lm), S, -W * S + Sp)
        return (uin[1] * ou - uin[0] * oup) * mp.exp(-W * lfar)

    def winding(self, box, h):
        pts = edge_points(*box, h)
        ray = lambda w: float(np.clip(np.pi / 2 - 0.3 - phi_of(w), -2.9, 0.0))
        v = np.array([complex(self.J(w, ray(w), 3)) for w in pts])
        ph = np.angle(np.roll(v, -1) / v)
        return ph.sum() / (2 * np.pi), float(np.abs(ph).max())


def _pmul2(p, q):
    r = [mp.mpf(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): r[i + j] += x * y
    return r
def _pshift2(p, l0):
    p = list(p); n = len(p)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1): p[j] = p[j] + l0 * p[j + 1]
    return p
class RefEllis4:
    """Independent route for D = 4, where r0 = sqrt(1 + l^2): Y'' - (2/l) Y' + (2 l^2 + 1)/(1 + l^2)^2 Y = W^2 Y as
    P Y'' + R Y' + (Q0 + W^2 Q1) Y = 0 with polynomial coefficients. Frobenius series at the throat, Taylor stepping and the far
    asymptotic series are all in mpmath; shares with the scanning code only the equation."""
    def __init__(self, dps):
        mp.mp.dps = dps; self.dps = dps
        one = [mp.mpf(1), 0, 1]
        sq = _pmul2(one, one)
        self.P = _pmul2([0, 1], sq)                # l (1+l^2)^2
        self.R = [-2 * c for c in sq]            # -2 (1+l^2)^2
        self.Q0 = [mp.mpf(0), 1, 0, 2]           # l (2 l^2 + 1)
        self.Q1 = [-c for c in _pmul2([0, 1], sq)] # - l (1+l^2)^2
        self.sing = [mp.mpc(0, 0), mp.mpc(0, 1), mp.mpc(0, -1)]
        self.N = int(dps / 0.45) + 8
    def coeffs(self, W2, l0):
        Ps, Rs = _pshift2(self.P, l0), _pshift2(self.R, l0)
        Q0, Q1 = _pshift2(self.Q0, l0), _pshift2(self.Q1, l0)
        Q0 = Q0 + [0] * (len(Ps) - len(Q0)); Q1 = Q1 + [0] * (len(Ps) - len(Q1))
        return Ps, Rs, [Q0[i] + W2 * Q1[i] for i in range(len(Ps))]
    def frob(self, W, par, l0, K=90):
        W2 = W * W
        P, R, Q = self.coeffs(W2, mp.mpf(0))
        c = [mp.mpc(0)] * (K + 1)
        c[0 if par == 'even' else 3] = mp.mpc(1)
        for k in range(1, K + 1):
            if k == 3 or (par == 'odd' and k < 3): continue
            p = k - 1
            s = mp.mpc(0)
            for j in range(len(P)):
                kk = p + 2 - j
                if j != 1 and 0 <= kk <= K: s += P[j] * kk * (kk - 1) * c[kk]
            for j in range(len(R)):
                kk = p + 1 - j
                if j != 0 and 0 <= kk <= K: s += R[j] * kk * c[kk]
            for j in range(len(Q)):
                kk = p - j
                if 0 <= kk <= K: s += Q[j] * c[kk]
            c[k] = -s / (k * (k - 3))
        l0 = mp.mpf(l0)
        return mp.polyval(c[::-1], l0), mp.polyval([k * c[k] for k in range(K, 0, -1)], l0)
    def step(self, W2, l0, y, yp, h):
        Ps, Rs, Qs = self.coeffs(W2, l0)
        c = [y, yp]
        for m in range(self.N):
            s = mp.mpc(0)
            for j in range(1, len(Ps)):
                k = m - j + 2
                if k >= 2: s += Ps[j] * k * (k - 1) * c[k]
            for j in range(len(Rs)):
                k = m - j + 1
                if k >= 1: s += Rs[j] * k * c[k]
            for j in range(len(Qs)):
                if m - j >= 0: s += Qs[j] * c[m - j]
            c.append(-s / (Ps[0] * (m + 2) * (m + 1)))
        return mp.polyval(c[::-1], h), mp.polyval([k * c[k] for k in range(len(c) - 1, 0, -1)], h)
    def walk(self, W, zA, zB, y, yp, frac=0.3):
        W2 = W * W; z = mp.mpc(zA)
        while True:
            dz = zB - z; dist = abs(dz)
            if dist == 0: break
            d = min(abs(z - s) for s in self.sing)
            hs = min(frac * d, dist, 1.5 / abs(W))
            h = dz / dist * hs
            y, yp = self.step(W2, z, y, yp, h); z = z + h
            if hs == dist: break
        return y, yp
    def J(self, W, theta, lm=5, par='even', l0=0.3):
        mp.mp.dps = self.dps
        W = mp.mpc(W); T = self.dps * 1.3 + 6
        yin = self.frob(W, par, l0)
        yin = self.walk(W, mp.mpf(l0), mp.mpf(lm), *yin)
        d = mp.expjpi(mp.mpf(theta) / mp.pi)
        sfar = T / (W * d).real
        lfar = lm + d * sfar
        M = int(1.9 * abs(W * lfar)) + 2
        v = {4 + 2 * k: (-1) ** k * (k + 3) for k in range(M + 4)}
        b = [mp.mpc(1)]
        for m in range(1, M + 1):
            s = sum(v.get(j, 0) * b[m + 1 - j] for j in range(4, m + 2))
            b.append((s - (m - 1) * m * b[m - 1]) / (2 * W * m))
        x = 1 / lfar
        S = sum(b[k] * x ** k for k in range(M + 1))
        Sp = -sum(k * b[k] * x ** (k + 1) for k in range(1, M + 1))
        Y0 = lfar * S; Y1 = S + lfar * (-W * S + Sp)
        yo, ypo = self.walk(W, lfar, mp.mpc(lm), Y0, Y1)
        r0 = mp.sqrt(1 + mp.mpf(lm) ** 2); r0p = lm / r0
        return (yin[1] * yo - yin[0] * ypo) * mp.exp(-W * lfar) / (r0p ** 2 * r0 ** 2)


def _pmul5(p, q):
    r = [mp.mpf(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): r[i + j] += x * y
    return r
def _pshift5(p, l0):
    p = list(p); n = len(p)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1): p[j] = p[j] + l0 * p[j + 1]
    return p
class RefEllis5:
    """Independent route for D = 5 with r0 as the variable (no background integration):
    (r^6 - r^2) Y'' - (3 r^5 - r) Y' + (3 r^4 - 1 - W^2 r^6) Y = 0, polynomial coefficients; Frobenius at the throat r = 1
    (exponents 0 and 3/2), Taylor stepping along a straight path in the r plane, all in mpmath; the far start is the leading
    asymptotic form (its error is suppressed by e^{-2T} on the way in). Shares with the scanning code only the equation."""
    def __init__(self, dps):
        mp.mp.dps = dps; self.dps = dps
        self.P = [0, 0, -1, 0, 0, 0, 1]
        self.R = [0, 1, 0, 0, 0, -3]
        self.Q0 = [-1, 0, 0, 0, 3]
        self.Q1 = [0, 0, 0, 0, 0, 0, -1]
        self.sing = [mp.mpc(x) for x in (0, 1, -1, 1j, -1j)]
        self.N = int(dps / 0.45) + 8
    def coeffs(self, W2, r0):
        pad = lambda p, n: [mp.mpf(c) for c in p] + [mp.mpf(0)] * (n - len(p))
        n = 7
        Ps, Rs = _pshift5(pad(self.P, n), r0), _pshift5(pad(self.R, n), r0)
        Q0, Q1 = _pshift5(pad(self.Q0, n), r0), _pshift5(pad(self.Q1, n), r0)
        return Ps, Rs, [Q0[i] + W2 * Q1[i] for i in range(n)]
    def throat(self, W, par, r1, K=70):
        P, R, Q = self.coeffs(W * W, mp.mpf(1))
        sg = mp.mpf(0) if par == 'even' else mp.mpf(3) / 2
        c = [mp.mpc(0)] * (K + 1); c[0] = mp.mpc(1)
        for k in range(1, K + 1):
            p = k - 1
            s = mp.mpc(0)
            for j in range(len(P)):
                kk = p + 2 - j
                if j != 1 and 0 <= kk <= K: s += P[j] * (sg + kk) * (sg + kk - 1) * c[kk]
            for j in range(len(R)):
                kk = p + 1 - j
                if j != 0 and 0 <= kk <= K: s += R[j] * (sg + kk) * c[kk]
            for j in range(len(Q)):
                kk = p - j
                if 0 <= kk <= K: s += Q[j] * c[kk]
            lead = P[1] * (sg + k) * (sg + k - 1) + R[0] * (sg + k)
            c[k] = -s / lead
        h = mp.mpf(r1) - 1
        y = h ** sg * mp.polyval(c[::-1], h)
        yp = sum((sg + k) * c[k] * h ** (sg + k - 1) for k in range(K + 1))
        return y, yp
    def step(self, W2, r0, y, yp, h):
        Ps, Rs, Qs = self.coeffs(W2, r0)
        c = [y, yp]
        for m in range(self.N):
            s = mp.mpc(0)
            for j in range(1, len(Ps)):
                k = m - j + 2
                if k >= 2: s += Ps[j] * k * (k - 1) * c[k]
            for j in range(len(Rs)):
                k = m - j + 1
                if k >= 1: s += Rs[j] * k * c[k]
            for j in range(len(Qs)):
                if m - j >= 0: s += Qs[j] * c[m - j]
            c.append(-s / (Ps[0] * (m + 2) * (m + 1)))
        return mp.polyval(c[::-1], h), mp.polyval([k * c[k] for k in range(len(c) - 1, 0, -1)], h)
    def walk(self, W, zA, zB, y, yp, frac=0.3):
        W2 = W * W; z = mp.mpc(zA)
        while True:
            dz = zB - z; dist = abs(dz)
            if dist == 0: break
            d = min(abs(z - s) for s in self.sing)
            hs = min(frac * d, dist, 1.5 / abs(W))
            h = dz / dist * hs
            y, yp = self.step(W2, z, y, yp, h); z = z + h
            if hs == dist: break
        return y, yp
    def J(self, W, theta, rm=3, par='odd', r1=1.25):
        mp.mp.dps = self.dps
        W = mp.mpc(W); T = self.dps * 1.3 + 6
        yin = self.throat(W, par, r1)
        yin = self.walk(W, mp.mpf(r1), mp.mpf(rm), *yin)
        d = mp.expjpi(mp.mpf(theta) / mp.pi)
        sfar = T / (W * d).real
        rfar = rm + d * sfar
        Y0 = mp.mpc(1); Y1 = mp.mpf(3) / (2 * rfar) - W
        yo, ypo = self.walk(W, rfar, mp.mpc(rm), Y0, Y1)
        return (yin[1] * yo - yin[0] * ypo) * mp.exp(-W * rfar) * rfar ** (-mp.mpf(3) / 2)


def ref_pole(dps, theta=-2.3, lm=2, P=PLANT):
    mp = __import__("mpmath")
    R = Ref(P["c"], P["a"], P["g"], P["b"], dps)
    if MUTATE == "ref_pert" and theta != -2.3:
        R = Ref(P["c"], P["a"], P["g"] * (1 + 1e-6), P["b"], dps)
    z = mp.findroot(lambda w: R.J(w, theta, lm), (mp.mpc(-0.27, -0.09), mp.mpc(-0.268, -0.091)), solver="secant",
                    tol=mp.mpf(10) ** (-dps + 8), maxsteps=40)
    return z


# ---------------------------------------------------------------------------------------------------- the stages
POLE = None            # filled by stage_ref: the planted pole (complex), from the independent route


def stage_ref():
    global POLE
    import mpmath as mp
    print("== REF: the planted pole by an independent route (mpmath Taylor stepping, own series start, two precisions, two paths)")
    t0 = _time.time()
    runs = [(30, -2.3, 2), (45, -2.3, 2), (30, -2.0, 3), (45, -2.0, 3)]
    zs = []
    for dps, th, lm in runs:
        z = ref_pole(dps, th, lm)
        zs.append(z)
        print("   dps %d, ray %.1f, l_m %d: W = %s" % (dps, th, lm, mp.nstr(z, 26)), flush=True)
    spread = max(abs(z - zs[1]) for z in zs)
    POLE = complex(zs[1])
    check("REF1", spread <= 1e-20, "pole of the planted potential (c = 3, a = 1, g = -0.3435, b = 0.5, even): W* = %s; spread over two precisions and two paths %s (bar 1e-20); %.0f s"
          % (mp.nstr(zs[1], 20), mp.nstr(spread, 3), _time.time() - t0))
    prob = Problem("planted", "even", P=dict(PLANT, a=PLANT["a"] * (1.001 if MUTATE == "scan_a" else 1.0)))
    worst = 0
    for w in (-0.4 - 0.05j, -0.3 + 0.02j, -0.7 - 0.2j):
        R = Ref(PLANT["c"], PLANT["a"], PLANT["g"], PLANT["b"], 30)
        a, b = complex(R.J(w, -2.3)), prob(w)
        worst = max(worst, abs(a - b) / abs(a))
    check("REF2", worst <= 1e-9, "the scanning code's J equals the independent route's J at three points of the second sheet and the cut: worst relative difference %.1e (bar 1e-9)" % worst)
    if MUTATE == "ref_box":
        boxes = [((-1.0, -0.45, -0.2, 0.05), 1, "P1 box shifted off the pole"), ((-0.5, -0.2, -0.2, 0.05), 0, "empty box")]
    else:
        boxes = [((-0.5, -0.2, -0.2, 0.05), 1, "P1 box"), ((-0.5, -0.2, -0.2, 0.05), 0, "empty box (g = 0)")]
    for (box, want, lab), P in zip(boxes, (PLANT, EMPTY)):
        R = Ref(P["c"], P["a"], P["g"], P["b"], 20)
        t0 = _time.time()
        w, st = R.winding(box, 0.05)
        w2, st2 = R.winding(box, 0.025)
        check("REF3-%s" % ("P1" if want else "P2"), abs(w - want) < 0.05 and abs(w2 - want) < 0.05,
              "independent winding of J over the %s, 20 digits, edge steps 0.05 and 0.025: %.3f and %.3f (want %d), max phase steps %.2f, %.2f; %.0f s" % (lab, w, w2, want, st, st2, _time.time() - t0))


def stage_sheet():
    print("== SHEET: how the second sheet is reached, continuity with #272's first-sheet values, independence of ray and l_m")
    print("   rays used, S1: (l_m, theta, mu = pi/2 - arg(W e^{i theta})), W = -0.4 + i y and -0.15 + i y")
    for x in (-0.4, -0.15):
        row = []
        for y in (0.05, 0.0, -0.1, -0.2, -0.3, -0.4):
            pl = plan(complex(x, y), SET1)
            row.append("y %+.2f: " % y + ("(%.0f, %.2f, %.2f)" % (pl[0], pl[1], np.pi / 2 - phi_of(complex(x, y)) - pl[1]) if pl else "none"))
        print("     Re W = %+.2f: %s" % (x, "; ".join(row)), flush=True)
    xs = (-1.2, -0.8, -0.5, -0.3, -0.15)
    for D in (4, 5):
        n = D - 2
        for par in ("even", "odd"):
            prob = Problem("ellis", par, D=D)
            worst1, worst2 = 0.0, 0.0
            for x in xs:
                for y in (0.0, 0.03, 0.05):
                    W = complex(x, y)
                    th272 = E.ray_angle(W)
                    m = (W * np.exp(1j * th272)).real
                    sf = 20.0 / m
                    Ma = E.Ma_e2(n, W, par, th272, sf)
                    J, pred = J_ellis(W, n, par, th272, sf, 2.0, 1e-12, parts=True)
                    worst1 = max(worst1, abs(Ma / (J * pred) - 1))
                    thb = -2.3
                    if MUTATE == "across_branch":
                        thb = -np.pi + np.arctan(SING[D] / 2.0) - 0.2
                    mb = (W * np.exp(1j * thb)).real
                    Jb = J_ellis(W, n, par, thb, 24.0 / mb, 2.0, 1e-12)
                    worst2 = max(worst2, abs(Jb / J - 1))
            bar1, bar2 = (1e-9, 1e-4) if D == 4 else (5e-4, 1e-5)
            check("C1a-D%d-%s" % (D, par), worst1 <= bar1, "first-sheet strip Im W in {0, 0.03, 0.05}, Re W in %s: #272's M_a = J x (known amplitude factor) to %.1e (bar %.0e)" % (xs, worst1, bar1))
            check("C1b-D%d-%s" % (D, par), worst2 <= bar2, "same strip: J on a ray at theta = %.2f (beyond -pi/2) against J on #272's ray: relative difference %.1e (bar %.0e)" % (
                -2.3 if MUTATE != "across_branch" else thb, worst2, bar2))
    pts = [complex(x, y) for x in (-1.2, -0.7, -0.4, -0.25) for y in (-0.05, -0.15, -0.3)] + [-0.15 - 0.2j, -0.12 - 0.15j]
    for D in (4, 5):
        for par in ("even", "odd"):
            prob = Problem("ellis", par, D=D)
            worst, nn = 0.0, 0
            lines = []
            for W in pts:
                vals = []
                for S in (SET1, SET2, dict(SET1, tier0=2, name="S3")):
                    v = prob(W, S)
                    if v is not None:
                        vals.append(v)
                if len(vals) >= 2:
                    rel = max(abs(a - b) / abs(vals[0]) for a in vals for b in vals)
                    worst = max(worst, rel)
                    nn += 1
            bar = 1e-5
            check("C2-D%d-%s" % (D, par), worst <= bar and nn >= 8, "second sheet, %d points (Im W < 0): J at l_m = 2, 5, 8 (settings S1, S2, S3: different rays, far points, tolerances) agrees to %.1e (bar %.0e)" % (nn, worst, bar))


def pole_in(zeros, z0, tol):
    return any(min(abs(a - z0), abs(b - z0)) <= tol for a, b in zeros)


def stage_planted():
    print("== PLANTED: the pole just across the cut through the scanning code")
    pol = POLE if POLE is not None else complex(-0.2817190051675942, -0.0958394080614090)
    P = dict(PLANT, c=PLANT["c"] * (1.01 if MUTATE == "scan_c" else 1.0))
    prob = Problem("planted", "even", P=P)
    box = (-0.5, -0.2, -0.2, 0.05)
    n, good, bad, zeros = run_box(prob, box, "P1")
    errs = []
    for a, b in zeros:
        errs += [abs(a - pol), abs(b - pol)]
    ok = n == 1 and not bad and len(zeros) == 1 and max(errs) <= 1e-6
    check("P1", ok, "planted pole found: count %d, unresolved %d; position S1 %.10f %+.10fi, S2 %.10f %+.10fi; error against the independent route %s (bar 1e-6)" % (
        n, len(bad), *(sum(([z.real, z.imag] for z in zeros[0]), []) if zeros else [np.nan] * 4), ["%.1e" % e for e in errs]))
    pe = Problem("planted", "even", P=PLANT if MUTATE == "empty_pole" else EMPTY)
    n0, g0, b0, _ = run_box(pe, box, "P2")
    check("P2", n0 == 0 and not b0, "no pole in the box (g = 0): count %d, unresolved %d (the independent winding of the same box is REF3-P2)" % (n0, len(b0)))
    x = pol.real
    prob2 = Problem("planted", "even", P=P)
    tiles = [(-0.5, x, -0.2, 0.05), (x, -0.2, -0.2, 0.05)]
    tops = [loop(prob2, t, H2) for t in tiles]
    flagged = [len(count_box(prob2, t)[1]) > 0 for t in tiles]
    sh, parts = partition(prob2, (-0.5, x, -0.2), -0.2, 0.05, "P4")
    cnt = [sum(c for _, c, _ in g) for _, g, _ in parts]
    nbad = sum(len(bd) for _, _, bd in parts)
    zs = []
    for (bx, g, bd) in parts:
        if g:
            zs += locate(prob2, g)
    errs2 = [abs(a - pol) for a, _ in zs] + [abs(b - pol) for _, b in zs]
    print("   planted P4: tiles split at Re W = %.7f (the pole): unsplit windings %s, max phase steps %s; partition shifted by %+.2f resolves with counts %s, %d unresolved" % (
        x, ["%.3f" % tp["w"] if tp else "-" for tp in tops], ["%.2f" % tp["step"] if tp else "-" for tp in tops], sh, cnt, nbad), flush=True)
    check("P4", all(flagged) and sum(cnt) == 1 and nbad == 0 and len(zs) == 1 and max(errs2) <= 1e-6,
          "two tiles sharing an edge through the pole: the counting rule leaves both with an unresolved leaf, not counted (%s); the shifted partition counts %s (sum %d), unresolved %d; pole error %s" % (
              flagged, cnt, sum(cnt), nbad, ["%.1e" % e for e in errs2]))
    sizes = {"A": (0.7, 0.45), "B": (0.3, 0.45), "C": (0.3, 0.45), "F": (1.3, 0.45)}
    for lab, (w, h) in sizes.items():
        fx, fy = (0.85, 0.45) if MUTATE != "shift_off" else (0.85, 1.6)
        b = (pol.real - fx * w, pol.real - fx * w + w, pol.imag - fy * h, pol.imag - fy * h + h)
        n3, g3, b3, z3 = run_box(prob, b, "P3-%s (Ellis box size, shifted onto the pole)" % lab)
        found = pole_in(z3, pol, 1e-6)
        check("P3-%s" % lab, found and n3 == len(z3) and not b3, "box of the size of Ellis box %s (%.3f x %.2f) shifted to contain the planted pole: count %d, zeros located %d, pole found to 1e-6: %s" % (
            lab, w, h, n3, len(z3), found))


def pick_paths(W):
    phi = phi_of(W)
    return [(lm, th) for lm, th in ((2.0, -2.3), (5.0, -2.7), (8.0, -2.9), (8.0, -2.7)) if 0.1 <= np.pi / 2 - phi - th <= 0.5]


def verify_zero(D, par, z0):
    """a zero found by the scan is re-found by an mpmath route that does not use the scan's integrator, series or paths (D = 4: Y(l) with
    r0 = sqrt(1 + l^2); D = 5: r0 as the variable), at two precisions and two paths; for D = 5 also by #272's own M_a on a ray beyond -pi/2"""
    tag = "D%d-%s-%.3f%+.3fi" % (D, par, z0.real, z0.imag)
    if D == 4:
        paths = pick_paths(z0)
        runs = [(30, paths[0]), (30, paths[1]), (40, paths[0])]
        zs = []
        for dps, (lm, th) in runs:
            R = RefEllis4(dps)
            if MUTATE == "ref_pert" and (lm, th) == paths[1]:
                R.Q0 = [R.Q0[0], R.Q0[1] * (1 + 1e-6)] + R.Q0[2:]
            z = mp.findroot(lambda w: R.J(w, th, lm, par), (mp.mpc(z0), mp.mpc(z0) * (1 + 1e-5)), solver="secant", tol=mp.mpf(10) ** (-dps + 8), maxsteps=40)
            zs.append(z)
            print("      independent route (mpmath, own integrator and series), %d digits, l_m %g, ray %.1f: W = %s" % (dps, lm, th, mp.nstr(z, 22)), flush=True)
        spread = max(abs(z - zs[2]) for z in zs)
        diff = abs(complex(zs[2]) - z0)
        check("REF4-" + tag, spread <= 1e-20 and diff <= 1e-9, "independent mpmath route re-finds the zero: spread over two precisions and two paths %s (bar 1e-20); scan minus route %.1e (bar 1e-9)" % (mp.nstr(spread, 3), diff))
    else:
        runs = [(30, (-2.7, 3)), (30, (-2.8, 4)), (40, (-2.7, 3))]
        zs = []
        for dps, (th, rm) in runs:
            R = RefEllis5(dps)
            if MUTATE == "ref_pert" and (th, rm) == (-2.8, 4):
                R.Q0 = [R.Q0[0] * (1 + 1e-6)] + R.Q0[1:]
            z = mp.findroot(lambda w: R.J(w, th, rm, par), (mp.mpc(z0), mp.mpc(z0) * (1 + 1e-5)), solver="secant", tol=mp.mpf(10) ** (-dps + 8), maxsteps=40)
            zs.append(z)
            print("      independent route (mpmath, r0 as variable), %d digits, r_m %g, ray %.1f: W = %s" % (dps, rm, th, mp.nstr(z, 22)), flush=True)
        spread = max(abs(z - zs[2]) for z in zs)
        diff = abs(complex(zs[2]) - z0)
        check("REF4-" + tag, spread <= 1e-20 and diff <= 1e-9, "independent mpmath route (variable r0, no background integration) re-finds the zero: spread over two precisions and two paths %s (bar 1e-20); scan minus route %.1e (bar 1e-9)" % (mp.nstr(spread, 3), diff))
        th = -2.4
        n = D - 2
        F = lambda w: E.Ma_e2(n, w, par, th, 24.0 / ((w * np.exp(1j * th)).real))
        try:
            r, _ = E.secant(F, z0, z0 * 1.001 + 0.001j, tol=1e-13, maxit=40)
            err = abs(r - z0 - (1e-4 if MUTATE == "x1_shift" else 0.0))
        except Exception:
            r, err = complex("nan"), float("inf")
        check("X1-" + tag, err <= 1e-6, "#272's own M_a (ellis_spectrum.Ma_e2, l_m = 2) on the ray theta = %.1f finds the zero at %.10f %+.10fi: difference from the scan %.1e (bar 1e-6)" % (th, r.real, r.imag, err))


def ellis_boxes():
    return {"A": (-1.4, -0.7, -0.4, 0.05), "B": (-0.7, -0.4, -0.4, 0.05), "C": (-0.4, -0.1, -0.4, 0.05)}


def stage_ellis(sector):
    D, par = sector
    print("== ELLIS D = %d %s: zeros of J in the boxes of Re W in [-1.4, -0.1], Im W in [-0.4, 0.05]" % (D, par))
    prob = Problem("ellis", par, D=D)
    boxes = ellis_boxes()
    F = (-1.4, -0.1, -0.4, 0.05)
    nF, gF, bF, zF = run_box(prob, F, "whole box F", locate_zeros=False)
    sh, parts = partition(prob, (-1.4, -0.7, -0.4, -0.1), -0.4, 0.05, "ellis")
    print("   partition of F into three boxes: interior edges shifted by %+.2f" % sh, flush=True)
    tot = 0
    for lab, (bx, g, bd) in zip("ABC", parts):
        n = sum(c for _, c, _ in g)
        zeros = locate(prob, g) if n > 0 else []
        amin = min((i["amin2"] for _, _, i in g), default=float("nan"))
        print("   %s box %s: Re [%.3f, %.3f] Im [%.3f, %.3f]: count %d, %d resolved leaf(s), %d unresolved; edge windings (h = %.2f / %.2f) %s; min|J| on edges %s (h = %.2f / %.2f) "
              "at %s; max phase step %.2f" % (
                  prob.name, lab, *bx, n, len(g), len(bd), H1, H2, ["%.3f/%.3f" % (i["w1"], i["w2"]) for _, _, i in g],
                  ["%.3e/%.3e" % (i["amin1"], i["amin2"]) for _, _, i in g], H1, H2,
                  ["%.4f%+.4fi" % (i["at"].real, i["at"].imag) for _, _, i in g], max((i["step2"] for _, _, i in g), default=float("nan"))), flush=True)
        for z1, z2 in zeros:
            print("      zero at W = %.8f %+.8fi (S1), %.8f %+.8fi (S2): settings differ by %.1e; rate %.5f, frequency %.5f, period %.2f, e-folding time %.2f" % (
                z1.real, z1.imag, z2.real, z2.imag, abs(z1 - z2), -z1.real, abs(z1.imag), 2 * np.pi / abs(z1.imag), 1 / abs(z1.real)), flush=True)
            check("S-D%d-%s" % (D, par), abs(z1 - z2) <= 1e-6, "the zero at %.8f %+.8fi agrees between settings S1 and S2 (far point, ray, tolerance): %.1e (bar 1e-6)" % (z1.real, z1.imag, abs(z1 - z2)))
            verify_zero(D, par, z1)
        tot += n
        check("E1-D%d-%s-%s" % (D, par, lab), not bd, "box %s resolved: %d leaf(s), %d unresolved, count %d" % (lab, len(g), len(bd), n))
    check("E2-D%d-%s" % (D, par), not bF and nF == tot, "whole box F: count %d against the sum %d of boxes A, B, C; unresolved %d" % (nF, tot, len(bF)))
    sizes = {k: (v[1] - v[0], v[3] - v[2]) for k, v in boxes.items()}
    kz = KNOWN.get((D, par))
    for lab, (w, h) in sizes.items():
        if kz is None:
            continue
        fx, fy = (0.85, 0.5) if MUTATE != "shift_off" else (0.85, 1.7)
        b = (kz.real - fx * w, kz.real - fx * w + w, kz.imag - fy * h, kz.imag - fy * h + h)
        n3, g3, b3, z3 = run_box(prob, b, "control-%s (box %s size, shifted onto #272's zero %.4f %+.4fi)" % (lab, lab, kz.real, kz.imag))
        found = pole_in(z3, kz, 5e-4)
        check("E3-D%d-%s-%s" % (D, par, lab), found and n3 == len(z3) and not b3,
              "box of the size of box %s shifted onto #272's zero: count %d, located %d, #272's zero found within 5e-4: %s" % (lab, n3, len(z3), found))
    return nF


def main():
    global MUTATE, DUMP
    args = sys.argv[1:]
    only, sector = None, None
    for a in args:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, MUTATE
        elif a.startswith("--only="):
            only = a.split("=", 1)[1].split(",")
        elif a.startswith("--sector="):
            d, p = a.split("=", 1)[1].split(",")
            sector = (int(d), p)
        elif a.startswith("--dump="):
            DUMP = a.split("=", 1)[1]
            os.makedirs(DUMP, exist_ok=True)
    import hashlib
    sha = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:12]
    print("second_sheet.py  sha256 %s  mutate=%s  only=%s  sector=%s\n" % (sha, MUTATE, only, sector), flush=True)
    stages = [("ref", stage_ref), ("sheet", stage_sheet), ("planted", stage_planted)]
    for k, f in stages:
        if only is None or k in only:
            try:
                f()
            except Exception as e:
                import traceback
                traceback.print_exc()
                check("stage-" + k, False, "stopped by %s: %s" % (type(e).__name__, str(e)[:200]))
    if only is None or "ellis" in only:
        secs = [sector] if sector else [(4, "even"), (4, "odd"), (5, "even"), (5, "odd")]
        for s in secs:
            try:
                stage_ellis(s)
            except Exception as e:
                import traceback
                traceback.print_exc()
                check("stage-ellis-%s" % (s,), False, "stopped by %s: %s" % (type(e).__name__, str(e)[:200]))
    bad = [n for n, ok in RESULTS if not ok]
    print("\n%d checks, %d pass, %d fail%s" % (len(RESULTS), len(RESULTS) - len(bad), len(bad), (": " + ", ".join(bad)) if bad else ""))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
