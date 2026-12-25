#!/usr/bin/env python3
"""The even sector and complex mu of #34's D = infinity inner Stokes problem (issue #362).

#34's det S(mu) (mu_inf_stokes.py, imported unchanged) is real for real mu. Here it is continued to complex mu. The jump is
J(mu) = Y+(mu) - Y-(mu), where Y+ is the lateral sum from above and Y- the one from below. The equations are real in theta
space, so conjugating a solution at the conjugate point xi gives a solution at mu-bar: Y-(mu) = conj(Y+(mu-bar) with the
harmonics reversed). #34 uses mu-bar = mu. Here Y+ is integrated at mu and at mu-bar, J(mu) = Y+(mu) - conj(Y+(mu-bar))
reversed, demixed with r1^{2 mu} (analytic, the same scale for both parts), and f(mu) = det S (times -i when the number of
harmonics is odd, so that f is real on the real axis). f is analytic in mu, f(mu-bar) = conj f(mu), and f at real mu equals
#34's real determinant. Zeros of f are counted with the argument principle on rectangles; a conjugate-symmetric rectangle
needs only its upper half contour.

Commands:
  check      the planted cases and controls (Q0 to Q6), each with a --mutate= that fires; exit 1 if one fails
  even       real zeros of a sector in a window (grid, then Brent), at one (r1, rtol)
  count      zeros in a conjugate-symmetric rectangle [a, b] x [-h, h] (h = hf * omega), by the argument principle
  landscape  log|f| on a grid of the upper half plane and Mueller from the deepest dips (used once, to look for the even sector's
             extra zeros; the polish command located them)
  polish     Mueller's method on f from three starting points
  table      the tables of the raw records (the output of record)

    CLD_CLONE=~/cld360 RAW34=~/raw362/r/I34-mac python3 mu_inf_sectors.py --help
"""
import argparse
import json
import os
import sys
import time

sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mu_inf_stokes as S34                                   # noqa: E402  #34, unchanged
I = S34.I

MUT_OWN = {"nomubar", "scale_half", "ph_part", "cnt_half", "cnt_coarse", "cnt_alias"}


def raw34_path(M):
    base = os.environ.get("RAW34")
    if not base:
        sys.exit("set RAW34 to the folder holding #34's bg_M{3,5}_run01.json (negative-mass-raw I34-mac)")
    return os.path.join(base, f"bg_M{M}_run01.json")


def load_x(M, bg=None):
    return json.load(open(bg or raw34_path(M)))["x"]


class CSector(S34.Stokes):
    """#34's test field at complex mu; f(mu) from two integrations (mu and mu-bar)"""

    def __init__(self, M, x, mode="test", parity="odd", mut=(), kmax=None):
        mut = list(mut)
        own = {m for m in mut if m in MUT_OWN}
        Mt = None if kmax is None else (kmax - 1 if parity == "even" else kmax)
        super().__init__(M, x, mode, parity, [m for m in mut if m not in MUT_OWN], Mt)
        self.own = own
        self.neval = 0
        self.cache = {}
        self.r1, self.rtol = 0.2, 1e-12

    def set_grid(self, r1, rtol):
        if (r1, rtol) != (self.r1, self.rtol):
            self.cache = {}
        self.r1, self.rtol = r1, rtol

    def Dplus(self, mu):
        """Y+ test block Dt[harmonic, seed] at complex mu: lateral sum from above, ray then arc (as Stokes.jumps)"""
        self.mu = complex(mu)
        phi = (np.pi / 2 + I.DELTA) / 2
        r0 = self.r0_for()
        xi0 = r0 * np.exp(1j * phi)
        Yb, Yt, info = self.series(xi0, int(1.2 / (2 * r0 * r0)) + 40)
        Y = np.concatenate([Yb, Yt])
        Y = self.integrate(Y, "ray", r0, self.r1, phi, self.rtol)
        Ye = self.integrate(Y, "arc", phi, 0.0, self.r1, self.rtol)
        nb, ns, nt = self.nb, self.nt, self.nt
        self.neval += 1
        return Ye[nb:nb + ns * nt].reshape(ns, nt).T

    def fvalue(self, mu, Dm, Dc):
        """f at mu from Y+(mu) = Dm and Y+(mu-bar) = Dc"""
        sgn = -1.0 if "jump_sum" in self.mut else 1.0
        src = Dm if "nomubar" in self.own else Dc
        Jm = Dm - sgn * np.conj(src[::-1, ::-1])
        self.mu = complex(mu) / 2 if "scale_half" in self.own else complex(mu)
        Smat = self.demix(Jm, self.r1)
        self.mu = complex(mu)
        sign, logabs = np.linalg.slogdet(Smat)
        odd_n = self.nt % 2 == 1
        if "ph_part" in self.own:
            odd_n = not odd_n
        ph = sign * (-1j if odd_n else 1.0)
        return ph, float(logabs), Smat

    def pair(self, mu, force=False):
        """(f(mu), f(mu-bar)) as (unit phase, log|f|, ...); one integration at real mu, two otherwise (or when forced); cached"""
        mu = complex(mu)
        key = (round(mu.real, 12), round(mu.imag, 12))
        if key in self.cache and not force:
            return self.cache[key]
        Dm = self.Dplus(mu)
        real = mu.imag == 0 and not force
        Dc = Dm if real else self.Dplus(mu.conjugate())
        a = self.fvalue(mu, Dm, Dc)
        b = a if real else self.fvalue(mu.conjugate(), Dc, Dm)
        out = (a[0], a[1], b[0], b[1])
        self.cache[key] = out
        return out

    def ft(self, mu):
        """f(mu) / r1^{2 mu n}: analytic and zero-free factor removed; the function whose zeros are counted"""
        mu = complex(mu)
        n = self.nt
        return self.g(mu) * np.exp(self.pair(mu)[1] - 2 * n * mu.real * np.log(self.r1))

    def g(self, mu):
        """unit-modulus f / |f| of f/r1^{2 mu nt}: all the argument principle needs"""
        ph, la, _, _ = self.pair(mu)
        return ph * np.exp(-2j * complex(mu).imag * self.nt * np.log(self.r1))

    def mismatch(self, mu):
        """|f(mu-bar) - conj f(mu)| / |f(mu)| (zero in exact arithmetic): the noise of f at mu"""
        ph, la, pb, lb = self.pair(mu)
        return float(abs(pb * np.exp(lb - la) - np.conj(ph)))

    def real_val(self, mu):
        """real part of f at real mu with the other part, as #34's det: (value, other)"""
        ph, la, _, _ = self.pair(mu)
        v = ph * np.exp(la)
        return float(v.real), float(v.imag)


# ----------------------------------------------------------------------------------------- the argument principle
class Undersampled(Exception):
    pass


def edge_phase(G, z0, z1, dmax=np.pi / 4, nmin=9, nmax=4000, stats=None, sp=None):
    """phase change of G along the segment z0 -> z1, bisecting until every step is below dmax; sp is the initial spacing"""
    if sp:
        nmin = max(nmin, int(np.ceil(abs(z1 - z0) / sp)) + 1)
    ts = list(np.linspace(0.0, 1.0, nmin))
    zs = [z0 + t * (z1 - z0) for t in ts]
    gs = [G(z) for z in zs]
    i = 0
    while i < len(ts) - 1:
        d = abs(np.angle(gs[i + 1] / gs[i]))
        if d > dmax:
            if len(ts) >= nmax:
                raise Undersampled(f"edge {z0} -> {z1}: {nmax} points, step {d:.2f} rad at t = {ts[i]:.5f}")
            t = 0.5 * (ts[i] + ts[i + 1])
            z = z0 + t * (z1 - z0)
            ts.insert(i + 1, t)
            zs.insert(i + 1, z)
            gs.insert(i + 1, G(z))
        else:
            i += 1
    steps = [np.angle(gs[j + 1] / gs[j]) for j in range(len(gs) - 1)]
    if stats is not None:
        stats["points"] = stats.get("points", 0) + len(ts)
        stats["maxstep"] = max(stats.get("maxstep", 0.0), max(abs(s) for s in steps))
    return float(sum(steps))


def count_rect(G, a, b, c, d, own=(), **kw):
    """zeros of G inside the rectangle [a, b] x [c, d], counterclockwise contour"""
    kw = dict(kw)
    if "cnt_coarse" in own:
        kw.update(dmax=3.0, nmin=3, sp=None)
    pts = [complex(a, c), complex(b, c), complex(b, d), complex(a, d), complex(a, c)]
    tot = sum(edge_phase(G, pts[i], pts[i + 1], **kw) for i in range(4))
    return tot / (2 * np.pi)


def count_sym(G, a, b, h, own=(), **kw):
    """zeros in [a, b] x [-h, h] for G with G(conj z) = conj G(z), a and b real and G real there: the phase change along the
    upper half contour (b, 0) -> (b, h) -> (a, h) -> (a, 0) is half the total, so N = change / pi"""
    kw = dict(kw)
    if "cnt_coarse" in own:
        kw.update(dmax=3.0, nmin=3, sp=None)
    if "cnt_alias" in own:
        kw.update(nmin=9, sp=None)
    pts = [complex(b, 0), complex(b, h), complex(a, h), complex(a, 0)]
    tot = sum(edge_phase(G, pts[i], pts[i + 1], **kw) for i in range(3))
    return tot / (np.pi if "cnt_half" not in own else 2 * np.pi)


def integer_ok(n, tol=0.15):
    return abs(n - round(n)) <= tol


def mueller(F, z0, z1, z2, tol=1e-11, maxit=60):
    """Mueller's method on an analytic F; returns (root, iterations)"""
    x0, x1, x2 = complex(z0), complex(z1), complex(z2)
    f0, f1, f2 = F(x0), F(x1), F(x2)
    for it in range(maxit):
        h1, h2 = x1 - x0, x2 - x1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        bq = a * h2 + d2
        disc = np.sqrt(bq * bq - 4 * f2 * a + 0j)
        den = bq + disc if abs(bq + disc) > abs(bq - disc) else bq - disc
        dx = -2 * f2 / den
        x3 = x2 + dx
        x0, x1, x2 = x1, x2, x3
        f0, f1, f2 = f1, f2, F(x3)
        if abs(dx) < tol * max(1.0, abs(x3)):
            return x3, it + 1
    return x2, maxit


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------------------- real-axis zeros
def real_zeros(st, lo, hi, step, nfac=3.0):
    """sign changes of the real value on a grid and Brent on each; a sign change counts when both ends have |value| above
    nfac times their other part (not noise). Returns (zeros, rejected sign changes, grid values)"""
    mus = np.arange(lo, hi + 1e-9, step)
    vals = [st.real_val(m) for m in mus]
    zs, rej = [], []
    for k in range(len(mus) - 1):
        (v0, o0), (v1, o1) = vals[k], vals[k + 1]
        if v0 * v1 < 0:
            z = brentq(lambda m: st.real_val(m)[0], mus[k], mus[k + 1], xtol=1e-12, rtol=1e-13)
            vz, oz = st.real_val(z)
            clean = abs(v0) > nfac * abs(o0) and abs(v1) > nfac * abs(o1)
            (zs if clean else rej).append((z, clean, abs(o0) / abs(v0), abs(o1) / abs(v1)))
    return zs, rej, vals


def cmd_even(a, head):
    mut = [m for m in a.mutate.split(",") if m]
    x = load_x(a.M, a.bg)
    st = CSector(a.M, x, "test", a.parity, mut, a.kmax)
    st.set_grid(a.r1, a.rtol)
    log(f"even/real axis M {a.M} parity {a.parity} harmonics {[int(k) for k in st.tk]} r1 {a.r1} rtol {a.rtol:g} window "
        f"[{a.lo}, {a.hi}] step {a.step}")
    t0 = time.time()
    zs, rej, vals = real_zeros(st, a.lo, a.hi, a.step)
    for z, clean, r0_, r1_ in zs:
        log(f"  zero {z:.9f}  (other/value at the bracket ends {r0_:.1e}, {r1_:.1e})")
    for z, clean, r0_, r1_ in rej:
        log(f"  rejected sign change near {z:.6f} (noise: other/value {r0_:.1e}, {r1_:.1e})")
    nz = sum(1 for v in vals if v[0] == 0)
    rec = {"cmd": "even", "M": a.M, "parity": a.parity, "kmax": int(np.abs(st.tk).max()), "r1": a.r1, "rtol": a.rtol,
           "lo": a.lo, "hi": a.hi, "step": a.step, "zeros": [z[0] for z in zs], "rejected": [z[0] for z in rej],
           "nzero_grid_points": nz, "seconds": time.time() - t0, "evals": st.neval, "cld": head, "mutate": mut}
    log(f"  [{rec['seconds']:.0f} s, {st.neval} integrations]")
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps(rec) + "\n")
    return 0


# ----------------------------------------------------------------------------------------- argument principle on the Stokes f
def count_stokes(st, a_, b_, h, own, **kw):
    stats = {}
    t0 = time.time()
    last = [0]

    def G(z):
        v = st.g(z)
        if st.neval - last[0] >= 20:
            last[0] = st.neval
            log(f"    ... {st.neval} integrations, {time.time() - t0:.0f} s, at {z:.3f}")
        return v

    n = count_sym(G, a_, b_, h, own, stats=stats, **kw)
    # noise of f on the contour: the conjugate-symmetry mismatch at every cached point of the upper half
    inside = [k for k in st.cache if 0 < k[1] <= h + 1e-9]
    mm = [st.mismatch(complex(k[0], k[1])) for k in inside]
    worst = sorted(((st.mismatch(complex(k[0], k[1])), k[0], k[1]) for k in inside), reverse=True)[:5]
    rec = dict(worst=[[float(w[0]), w[1], w[2]] for w in worst], a=a_, b=b_, h=h, hf=h / st.w, N=n, points=stats.get("points"), maxstep=stats.get("maxstep"),
               max_mismatch=max(mm) if mm else 0.0, seconds=time.time() - t0, integrations=st.neval)
    return rec


def cmd_count(a, head):
    mut = [m for m in a.mutate.split(",") if m]
    x = load_x(a.M, a.bg)
    st = CSector(a.M, x, a.mode, a.parity, mut, a.kmax)
    st.set_grid(a.r1, a.rtol)
    probe = None
    if a.h is not None:
        h = a.h
    elif a.hf == "auto":
        hf, ms = probe_hf(st, a.lo)
        probe = [float(m) for m in ms]
        log(f"  probe mismatch at {a.lo} + i 0.25 j w, j = 1..6: {['%.1e' % m for m in ms]} -> hf {hf}")
        if hf == 0:
            log("  NOT RESOLVED: the first probe point is above the bar")
            return 0
        h = hf * st.w
    else:
        h = float(a.hf) * st.w
    log(f"count M {a.M} mode {a.mode} parity {a.parity} harmonics {[int(k) for k in st.tk]} omega {st.w:.6f} r1 {a.r1} "
        f"rtol {a.rtol:g} rectangle [{a.lo}, {a.hi}] x [-{h:.4f}, {h:.4f}] (= {h / st.w:.3f} w), spacing {a.sp}")
    try:
        rec = count_stokes(st, a.lo, a.hi, h, set(st.own), nmax=a.nmax, sp=a.sp)
        rec["status"] = "ok"
    except Undersampled as e:
        rec = dict(status="undersampled", msg=str(e), integrations=st.neval)
    rec.update(cmd="count", M=a.M, mode=a.mode, parity=a.parity, kmax=int(np.abs(st.tk).max()), r1=a.r1, rtol=a.rtol,
               cld=head, mutate=mut, probe=probe, spacing=a.sp)
    if rec["status"] == "ok":
        valid = integer_ok(rec["N"]) and rec["max_mismatch"] <= a.mis
        rec["valid"] = bool(valid)
        log(f"  N = {rec['N']:+.4f}  (integer {'yes' if integer_ok(rec['N']) else 'NO'}), {rec['points']} points, max phase step "
            f"{rec['maxstep']:.2f}, max conjugate mismatch {rec['max_mismatch']:.2e} (bar {a.mis}), {rec['integrations']} "
            f"integrations, {rec['seconds']:.0f} s -> {'valid' if valid else 'NOT RESOLVED'}")
        log("  worst mismatch points (m, Re, Im): " + "; ".join(f"{w[0]:.2e} at {w[1]:+.3f}{w[2]:+.3f}i" for w in rec["worst"]))
    else:
        log("  " + rec["msg"])
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps(rec) + "\n")
    return 0


# ----------------------------------------------------------------------------------------- probe, checks
def probe_hf(st, a_, bar=0.05, steps=(1.5, 1.25, 1.0, 0.75, 0.5, 0.25)):
    """largest hf in the ladder with conjugate mismatch <= bar at mu = a + i 0.25 j omega for every probe point up to hf"""
    ms = []
    for j in range(1, 7):
        ms.append(st.mismatch(complex(a_, 0.25 * j * st.w)))
    best = 0.0
    for j in range(1, 7):
        if max(ms[:j]) <= bar:
            best = 0.25 * j
        else:
            break
    return best, ms


def planted_g1(z):
    return z * (z + 1) * (z - (0.4 + 1.3j)) * (z - (0.4 - 1.3j)) * np.exp(-1.7 * z)


def planted_g2(z):
    return z * (z + 1) * np.exp(-6 * z * z)


def unit(f):
    return lambda z: f(z) / abs(f(z))


def rho_c(raw34):
    """contraction of #34's K4 error at lambda = 2 between M = 3 and 5, from its raw records"""
    err = {}
    for line in open(os.path.join(raw34, "run_check.jsonl")):
        r = json.loads(line)
        if r.get("mutate"):
            continue
        for c in r["checks"]:
            if "lambda = 2" in c["tag"]:
                err[r["M"]] = abs(float(c["text"].split("zero at ")[1].split(" ")[0]) - 2.0)
    return err[3] / err[5], err


def check(a, head):
    mut = [m for m in a.mutate.split(",") if m]
    M = a.M
    x = load_x(M, a.bg)
    res, bad = [], 0

    def rep(tag, ok, text):
        nonlocal bad
        bad += not ok
        log(f"{'PASS' if ok else 'FAIL'}  {tag}  {text}")
        res.append({"tag": tag, "ok": bool(ok), "text": text})

    want = set(a.only.split(",")) if a.only else None

    def on(tag):
        return want is None or tag in want

    own = {m for m in mut if m in MUT_OWN}
    sp = 0.1

    if on("Q0"):
        ref = {p: S34.Stokes(M, x, "test", p, (), 3 if p == "even" else None) for p in ("odd", "even")}
        ra = rb = 0.0
        for p in ("odd", "even"):
            c = CSector(M, x, "test", p, mut, 4 if p == "even" else None)
            c.set_grid(0.2, 1e-12)
            for mu in (-0.5, 0.2):
                v, _, _, _ = ref[p].det(mu, 0.2, 1e-12)
                c.cache = {}
                ph, la, _, _ = c.pair(mu, force=True)
                w = float((ph * np.exp(la)).real)
                ra = max(ra, abs(w - v) / abs(v))
                f0 = ph * np.exp(la)
                ph1, la1, _, _ = c.pair(complex(mu, 1e-6))
                r = ph1 * np.exp(la1) / f0
                rb = max(rb, abs(r * np.exp(-2j * 1e-6 * c.nt * np.log(0.2)) - 1))
        rep("Q0a f at real mu = #34's det", ra < 1e-12, f"max relative difference {ra:.2e}")
        rep("Q0b f(mu + 1e-6 i) against f(mu)", rb < 1e-3, f"max |ratio - 1| {rb:.2e}")
    if on("Q1"):
        worst = 0.0
        for mode, par in (("test", "odd"), ("test", "even"), ("flat", "odd")):
            c = CSector(M, x, mode, par, mut, 4 if (par == "even" and mode == "test") else None)
            c.set_grid(0.2 if mode == "test" else 0.3, 1e-12)
            for mu in ((-0.7 + 1.0j, 0.3 + 2.5j, -0.5 + 5.0j) if M == 3 else (-0.7 + 1.0j, 0.3 + 1.0j, 1.0 + 2.0j)):
                worst = max(worst, c.mismatch(mu))
        rep("Q1 conjugate symmetry f(mu-bar) = conj f(mu)", worst < 1e-2, f"max mismatch {worst:.2e}")
    if on("Q2"):
        bad2 = []
        for nm, fn, rects in (("g1", planted_g1, [((-0.3, 3, -2, 2), 3), ((-1.5, 3, -2, 2), 4), ((1, 3, -2, 2), 0),
                                                  ((0.2, 0.6, 0.9, 1.7), 1)]),
                              ("g2", planted_g2, [((-0.3, 3, -2, 2), 1), ((-1.5, 3, -2, 2), 2), ((1, 3, -2, 2), 0),
                                                  ((0.2, 0.6, 0.9, 1.7), 0)])):
            for (lo, hi, c0, d0), want_n in rects:
                try:
                    n = count_rect(unit(fn), lo, hi, c0, d0, own, sp=0.05)
                    if (c0, d0) == (-2, 2):
                        n2 = count_sym(unit(fn), lo, hi, 2.0, own, sp=0.05)
                    else:
                        n2 = n
                except Undersampled as e:
                    n = n2 = float("nan")
                for lab, v in (("rect", n), ("sym", n2)):
                    if not abs(v - want_n) < 1e-6:
                        bad2.append(f"{nm} [{lo},{hi}]x[{c0},{d0}] {lab} {v:.4f} want {want_n}")
        rep("Q2 counter on planted analytic functions", not bad2, "all 16 counts exact" if not bad2 else "; ".join(bad2))
    cnt_kw = dict(sp=sp)
    if on("Q3a"):
        for p in ("even",):
            c = CSector(M, x, "flat", p, mut)
            c.set_grid(0.3, 1e-12)
            zs, rej, _ = real_zeros(c, -3.5, -0.5, 0.25)
            z = [q[0] for q in zs]
            err = max(abs(np.array(z) - np.array([-3.0, -2.0, -1.0]))) if len(z) == 3 else float("inf")
            rep("Q3a planted heat modes mu = -1, -2, -3 (even class, pair path)", err < 1e-6,
                f"zeros {['%.9f' % v for v in z]} max |err| {err:.1e}")
    if on("Q3b"):
        c = CSector(M, x, "flat", "even", mut)
        c.set_grid(0.3, 1e-12)
        try:
            n = count_sym(c.g, -3.5, -0.5, 1.5 * c.w, own, **cnt_kw)
        except Undersampled:
            n = float("nan")
        rep("Q3b flat even count [-3.5, -0.5] x 1.5w", abs(n - 3) < 0.15, f"N = {n:.4f}, want 3 ({c.neval} integrations)")
    if on("Q3c") and M == 3:
        c = CSector(M, x, "flat", "even", mut)
        c.set_grid(0.3, 1e-12)
        try:
            n = count_sym(c.g, -1.5, -0.5, 2.5 * c.w, own, **cnt_kw)
        except Undersampled:
            n = float("nan")
        rep("Q3c flat even count [-1.5, -0.5] x 2.5w (-1 and -1 -+ 2iw)", abs(n - 3) < 0.15, f"N = {n:.4f}, want 3")
    if on("Q3d"):
        c = CSector(M, x, "flat", "odd", mut)
        c.set_grid(0.3, 1e-12)
        out = []
        for lo, hi in ((-1.5, -0.5), (-2.5, -1.5)):
            try:
                out.append(count_sym(c.g, lo, hi, 1.5 * c.w, own, **cnt_kw))
            except Undersampled:
                out.append(float("nan"))
        zc, it = mueller(c.ft, -0.8 + 3.5j, -0.7 + 3.9j, -0.9 + 3.7j)
        err = abs(zc - complex(-1.0, c.w))
        rep("Q3d flat odd: counts 2 and 2 (-n -+ iw) and the zero -1 + iw",
            all(abs(v - 2) < 0.15 for v in out) and err < 1e-6,
            f"N = {out[0]:.4f}, {out[1]:.4f}; Mueller zero {zc.real:.9f}{zc.imag:+.9f}i (-1 + {c.w:.9f}i), error {err:.1e}")
    if on("Q4"):
        c = CSector(M, x, "test", "odd", mut)
        c.set_grid(0.2, 1e-12)
        zs, rej, _ = real_zeros(c, -0.103, 0.12, 0.06)
        zb = min((q[0] for q in zs), key=abs) if zs else float("inf")
        rep("Q4a boost on the axis: zero of the odd f at mu = 0", abs(zb) < 1e-4, f"zero at {zb:.3e}")
        try:
            n = count_sym(c.g, -0.3, 0.3, 0.5 * c.w, own, **cnt_kw)
        except Undersampled:
            n = float("nan")
        roots = []
        for s0 in ((0.04 + 0.08j, 0.0 + 0.1j, 0.02 + 0.05j), (-0.03 + 0.05j, -0.05 + 0.1j, 0.0 + 0.06j),
                   (0.02 - 0.06j, 0.0 - 0.1j, 0.05 - 0.05j)):
            try:
                roots.append(mueller(c.ft, *s0)[0])
            except Exception:
                roots.append(complex("nan"))
        err = max(abs(r) for r in roots)
        rep("Q4b boost off the axis: count 1 on [-0.3, 0.3] x 0.5w and Mueller zero at 0", abs(n - 1) < 0.15 and err < 1e-4,
            f"N = {n:.4f}; Mueller zeros {['%.1e%+.1ei' % (r.real, r.imag) for r in roots]}, max |zero| {err:.1e}")
    if on("Q5"):
        c = CSector(M, x, "test", "odd", mut)
        c.set_grid(0.2, 1e-12)
        h = float(a.hf) * c.w
        out = []
        for spq in (0.1, 0.05):
            try:
                out.append(count_sym(c.g, -0.3, a.hi, h, own if spq == 0.1 else set(), sp=spq))
            except Undersampled:
                out.append(float("nan"))
        rep("Q5 sampling: count at initial spacing 0.1 and 0.05", abs(out[0] - out[1]) < 1e-6,
            f"N = {out[0]:.4f} and {out[1]:.4f} on [-0.3, {a.hi}] x {a.hf}w")
    if on("Q6"):
        c = CSector(M, x, "test", "odd", mut)
        c.set_grid(0.2, 1e-12)
        rec = None
        for line in open(os.path.join(os.environ["RAW34"], "run_result.jsonl")):
            r = json.loads(line)
            if r["M"] == M and abs(r["r1"] - 0.2) < 1e-12 and abs(r["rtol"] - 1e-12) < 1e-20 and not r.get("mutate"):
                rec = r
        mus = np.linspace(-1.25, -0.75, 7)
        vals = [c.real_val(m)[0] for m in mus]
        z = [brentq(lambda m: c.real_val(m)[0], mus[k], mus[k + 1], xtol=1e-12, rtol=1e-13)
             for k in range(6) if vals[k] * vals[k + 1] < 0]
        ref = rec["zeros"]["zero1"][0]
        err = abs(z[0] - ref) if z else float("inf")
        rep("Q6 regression: #34's odd first zero at (r1, rtol) = (0.2, 1e-12)", err < (1e-7 if M == 3 else 1.9e-3),
            f"zero {z[0] if z else float('nan'):.10f} against #34's record {ref:.10f}, difference {err:.1e}")
    log(f"exit {1 if bad else 0}")
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps({"cmd": "check", "M": M, "mutate": mut, "cld": head, "checks": res}) + "\n")
    return 1 if bad else 0


def cmd_landscape(a, head):
    """log|f/r1^{2 mu n}| on a grid of the upper half plane, then Mueller polish from the deepest dips"""
    mut = [m for m in a.mutate.split(",") if m]
    st = CSector(a.M, load_x(a.M, a.bg), a.mode, a.parity, mut, a.kmax)
    st.set_grid(a.r1, a.rtol)
    xs = np.arange(a.lo, a.hi + 1e-9, a.dx)
    ys = np.arange(a.dy, (a.h if a.h else 1.5 * st.w) + 1e-9, a.dy)
    log(f"landscape M {a.M} {a.mode} {a.parity} harmonics {[int(k) for k in st.tk]} Re in [{a.lo}, {a.hi}] step {a.dx}, Im in "
        f"[{a.dy}, {ys[-1]:.3f}] step {a.dy}")
    tab = {}
    for y in ys:
        row = []
        for x in xs:
            z = complex(x, y)
            la = st.pair(z)[1] - 2 * st.nt * x * np.log(st.r1)
            tab[(float(x), float(y))] = la
            row.append(la)
        log(f"  Im {y:.3f}: " + " ".join(f"{v:6.2f}" for v in row))
    log("  columns Re = " + " ".join(f"{x:6.2f}" for x in xs))
    # dips: points whose log|f| is below the mean of the four grid neighbours by the most
    dips = []
    for (x, y), v in tab.items():
        nb = [tab.get((x + dx, y + dy)) for dx, dy in ((a.dx, 0), (-a.dx, 0), (0, a.dy), (0, -a.dy))]
        nb = [q for q in nb if q is not None]
        if len(nb) >= 3:
            dips.append((v - float(np.mean(nb)), x, y))
    dips.sort()
    out = []
    for d, x, y in dips[:a.ndips]:
        z0 = complex(x, y)
        try:
            zr, it = mueller(st.ft, z0, z0 + 0.1, z0 + 0.1j)
            out.append((d, z0, zr, it))
            log(f"  dip {d:+.2f} at {z0:.3f}: Mueller -> {zr.real:+.9f}{zr.imag:+.9f}i in {it} iterations")
        except Exception as e:
            log(f"  dip {d:+.2f} at {z0:.3f}: Mueller failed {e}")
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps({"cmd": "landscape", "M": a.M, "parity": a.parity, "kmax": int(np.abs(st.tk).max()),
                                "r1": a.r1, "rtol": a.rtol, "roots": [[float(r[2].real), float(r[2].imag), r[3]] for r in out]}) + "\n")
    return 0


def cmd_polish(a, head):
    """Mueller's method on f from a triple of starts (--starts re,im,re,im,re,im); the zero and its offset from i w"""
    mut = [m for m in a.mutate.split(",") if m]
    st = CSector(a.M, load_x(a.M, a.bg), a.mode, a.parity, mut, a.kmax)
    st.set_grid(a.r1, a.rtol)
    v = [float(q) for q in a.starts.split(",")]
    pts = [complex(v[i], v[i + 1]) for i in range(0, 6, 2)]
    z, it = mueller(st.ft, *pts, tol=1e-10, maxit=a.maxit)
    conv = it < a.maxit
    rec = dict(cmd="polish", M=a.M, mode=a.mode, parity=a.parity, kmax=int(np.abs(st.tk).max()), r1=a.r1, rtol=a.rtol,
               start=[[p.real, p.imag] for p in pts], zero=[z.real, z.imag], iterations=it, converged=bool(conv), omega=st.w,
               integrations=st.neval, cld=head, mutate=mut)
    log(f"polish M {a.M} {a.mode} {a.parity} harmonics {[int(k) for k in st.tk]} r1 {a.r1} rtol {a.rtol:g}: zero "
        f"{z.real:+.9f}{z.imag:+.9f}i in {it} iterations ({'converged' if conv else 'NOT converged'}); omega {st.w:.9f}; "
        f"zero - i omega = {z.real:+.3e}{z.imag - st.w:+.3e}i")
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps(rec) + "\n")
    return 0


# ----------------------------------------------------------------------------------------- the table of the records
def clusters(rows, gap=0.05):
    """group the zeros of all grid points by proximity: list of (center, [zeros], npoints)"""
    allz = sorted((z, i) for i, r in enumerate(rows) for z in r["zeros"])
    out = []
    for z, i in allz:
        if out and z - out[-1][1][-1] < gap:
            out[-1][1].append(z)
            out[-1][2].add(i)
        else:
            out.append([z, [z], {i}])
    return [(float(np.mean(c[1])), c[1], len(c[2])) for c in out]


def load_jsonl(path):
    return [json.loads(l) for l in open(path)] if os.path.exists(path) else []


def cmd_table(a):
    d = a.rawdir
    P = lambda *s: print(*s)
    rc, errs = rho_c(os.environ["RAW34"])
    P(f"# #362 even sector and complex mu: table of the records in {os.path.basename(os.path.abspath(d))}")
    P(f"# rho_c from #34's K4 (lambda = 2) errors {errs}: {rc:.2f}")
    ev = [r for r in load_jsonl(os.path.join(d, a.even)) if not r.get("mutate")]
    cases = sorted({(r["M"], r["kmax"]) for r in ev})
    summ = {}
    P("\n## A. even sector, real zeros in the window (zero near -1, near -2, others)")
    for M, km in cases:
        rows = [r for r in ev if r["M"] == M and r["kmax"] == km]
        P(f"M {M} kmax {km}: {len(rows)} grid points (r1, rtol): {[(r['r1'], r['rtol']) for r in rows]}")
        for c, zs, n in clusters(rows):
            S = (max(zs) - min(zs)) / 2
            P(f"  zero {c:+.9f}  at {n} of {len(rows)} grid points, half range S {S:.1e}  (min {min(zs):+.9f}, max {max(zs):+.9f})")
            if abs(c + 1) < 0.2 and n == len(rows):
                summ[(M, km, "m1")] = (c, S)
            if abs(c + 2) < 0.2 and n == len(rows):
                summ[(M, km, "m2")] = (c, S)
        rj = sorted({round(z, 3) for r in rows for z in r["rejected"]})
        if rj:
            P(f"  rejected sign changes (noise), rounded: {rj}")
    P("\n## A'. sign of the departure from -1 and the bar")
    for tag, target in (("m1", -1.0), ("m2", -2.0)):
        if (3, 4, tag) in summ and (5, 4, tag) in summ:
            m3, s3 = summ[(3, 4, tag)]
            m5, s5 = summ[(5, 4, tag)]
            E5 = abs(m5 - m3) / (rc - 1)
            B5 = E5 + s5
            D3, D5 = m3 - target, m5 - target
            P(f"zero near {target:+.0f}: mu_3 {m3:+.9f} (D3 {D3:+.3e}, S3 {s3:.1e}); mu_5 {m5:+.9f} (D5 {D5:+.3e}, S5 {s5:.1e}); "
              f"E5 {E5:.2e}, bar B5 = E5 + S5 = {B5:.2e}")
            verdict = "decided: " + ("below" if D5 < 0 else "above") + f" {target:+.0f}" if abs(D5) > B5 else "undecided"
            P(f"  sign at M = 5: {verdict} (|D5| {abs(D5):.2e} vs bar {B5:.2e}); alternation M = 3 -> 5: "
              f"{'yes' if D3 * D5 < 0 else 'no'}; ratio |D3|/|D5| {abs(D3) / max(abs(D5), 1e-300):.1f}")
    for r in load_jsonl(os.path.join(d, "run_evenright.jsonl")):
        P(f"\nA''. even sector, real zeros on [{r['lo']}, {r['hi']}] step {r['step']} (M {r['M']}, kmax {r['kmax']}, r1 {r['r1']}, rtol "
          f"{r['rtol']:g}): zeros {['%.6f' % z for z in r['zeros']]}, rejected {['%.4f' % z for z in r['rejected']]}")
    P("\n## B. argument-principle counts")
    for r in load_jsonl(os.path.join(d, a.count)):
        if r.get("mutate"):
            continue
        if r["status"] != "ok":
            P(f"M {r['M']} {r['mode']} {r['parity']} kmax {r['kmax']} r1 {r['r1']}: UNDERSAMPLED {r.get('msg')}")
            continue
        P(f"M {r['M']} {r['mode']} {r['parity']} kmax {r['kmax']} r1 {r['r1']} rtol {r['rtol']:g} sp {r.get('spacing')}: "
          f"[{r['a']}, {r['b']}] x [-{r['h']:.3f}, {r['h']:.3f}] ({r['hf']:.2f} w): N {r['N']:+.4f}, points {r['points']}, max step "
          f"{r['maxstep']:.2f}, max mismatch {r['max_mismatch']:.1e}, {r['integrations']} integrations -> "
          f"{'valid' if r['valid'] else 'NOT RESOLVED'}")
        if r.get("worst"):
            P("    worst mismatch points (m, Re, Im): " + "; ".join(f"{w[0]:.2e} at {w[1]:+.3f}{w[2]:+.3f}i" for w in r["worst"][:3]))
        if r.get("probe"):
            P("    probe (m at a + 0.25 j w i, j = 1..6): " + " ".join(f"{m:.1e}" for m in r["probe"]))
    P("\n## B'. zeros polished by Mueller's method")
    for r in load_jsonl(os.path.join(d, a.polish)):
        if r.get("mutate"):
            continue
        P(f"M {r['M']} {r['mode']} {r['parity']} kmax {r['kmax']} r1 {r['r1']}: zero {r['zero'][0]:+.9f}{r['zero'][1]:+.9f}i "
          f"({'converged' if r['converged'] else 'NOT converged'}, {r['iterations']} iterations, from {r['start'][0]}); "
          f"zero - i omega = {r['zero'][0]:+.3e}{r['zero'][1] - r['omega']:+.3e}i")
    P("\n## C. checks of record")
    for r in load_jsonl(os.path.join(d, a.checks)):
        if r.get("mutate"):
            continue
        for c in r["checks"]:
            P(f"M {r['M']}  {'PASS' if c['ok'] else 'FAIL'}  {c['tag']}  {c['text']}")
    P("\n## C'. checks run before the code was frozen (development baselines; same code path for the tags listed)")
    for r in load_jsonl(os.path.join(d, a.dev)):
        if r.get("mutate"):
            continue
        for c in r["checks"]:
            P(f"M {r['M']}  {'PASS' if c['ok'] else 'FAIL'}  {c['tag']}  {c['text']}")
    P("\n## D. mutations (development runs)")
    for r in load_jsonl(os.path.join(d, a.dev)):
        if not r.get("mutate"):
            continue
        fired = [c["tag"].split()[0] for c in r["checks"] if not c["ok"]]
        held = [c["tag"].split()[0] for c in r["checks"] if c["ok"]]
        P(f"--mutate={','.join(r['mutate'])} (M {r['M']}): fired {fired}; held {held}")
        for c in r["checks"]:
            if not c["ok"]:
                P(f"    {c['tag']}: {c['text']}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["check", "even", "count", "landscape", "polish", "table"])
    ap.add_argument("--M", type=int, default=3)
    ap.add_argument("--kmax", type=int, default=None, help="largest test harmonic (default: #34's)")
    ap.add_argument("--mode", default="test", choices=["test", "flat"])
    ap.add_argument("--parity", default="even", choices=["odd", "even"])
    ap.add_argument("--lo", type=float, default=-4.0)
    ap.add_argument("--hi", type=float, default=0.2)
    ap.add_argument("--step", type=float, default=0.1)
    ap.add_argument("--hf", default="1.5", help="rectangle half height in units of omega, or auto (the probe ladder)")
    ap.add_argument("--r1", type=float, default=0.2)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--mis", type=float, default=0.2, help="largest conjugate mismatch for a valid count")
    ap.add_argument("--nmax", type=int, default=4000)
    ap.add_argument("--out", default=None)
    ap.add_argument("--mutate", default="")
    ap.add_argument("rawdir", nargs="?", help="table: the raw folder")
    ap.add_argument("--even", default="run_even.jsonl")
    ap.add_argument("--count", default="run_count.jsonl")
    ap.add_argument("--checks", default="run_check.jsonl")
    ap.add_argument("--dev", default="dev_check.jsonl")
    ap.add_argument("--polish", default="run_polish.jsonl")
    ap.add_argument("--dx", type=float, default=0.5)
    ap.add_argument("--dy", type=float, default=0.5)
    ap.add_argument("--ndips", type=int, default=6)
    ap.add_argument("--starts", default="0.05,3.9,-0.05,3.85,0.0,3.95")
    ap.add_argument("--maxit", type=int, default=60)
    ap.add_argument("--only", default="", help="check: comma list of Q tags to run")
    ap.add_argument("--h", type=float, default=None, help="count: absolute half height (overrides --hf)")
    ap.add_argument("--sp", type=float, default=0.1, help="count: initial spacing on every edge")
    ap.add_argument("--bg", default=None)
    a = ap.parse_args()
    if a.cmd == "table":
        sys.exit(cmd_table(a))
    head = S34.cld_state()
    log(f"CLD {S34.CLD} at {head}; cmd {a.cmd} mutate '{a.mutate}'")
    if a.cmd == "check":
        sys.exit(check(a, head))
    if a.cmd == "even":
        sys.exit(cmd_even(a, head))
    if a.cmd == "count":
        sys.exit(cmd_count(a, head))
    if a.cmd == "polish":
        sys.exit(cmd_polish(a, head))
    if a.cmd == "landscape":
        sys.exit(cmd_landscape(a, head))
    sys.exit("not written")


if __name__ == "__main__":
    main()
