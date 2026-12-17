#!/usr/bin/env python
"""#567: c03 (and the control s1) followed through the branch point s = i (1 - w) in the k plane, k = sqrt(1 + (s + i w)^2) = a + i b.

D of #520's ray (compact_polar_branch520_proj's RayProblem2, imported unchanged through compact_polar_cross527) is analytic in k, not in s: s(k) = -i w + i sqrt(1 - k^2)
is even in k, so the s plane folds the two sheets together and every root path is sqrt-singular at k = 0.  The tracker takes z = k as the unknown.  With k^2 = x + i eta,
x = a^2 - b^2 and eta = 2 a b = 2 Re s (1 + O(k^2)):  Im s - (1 - w) = -x/2 + O(k^4).

  seed --kind=c03|s1 --out=F                                               the stored roots that start a track (#565's keys; #520's tracks)
  track --fam=c03|s1 --seeds=F [--alphas=A,B,..] [--end=A] [--limit=SEC] --out=F   follow the zero down in alpha_0 (c03: adaptive from 1.1281; s1: the listed stars)
  report --track=F                                                         the (a, b, x, eta, Re s, Im s / (1 - w)) table and the registered readings of P4 and P2
  keys --track=F --out=F                                                   the star keys of the T, C and E jobs (determinate stars, with their side of 1 - w)
  ctrl --track=F --stored=F [--mutate=ctrl_offset]                         the s1 control against #520's stored roots and crossing
  selftest [--mutate=M]                                                    planted truth: the same tracker on a synthetic D of known zero path (no PDE)

Mutations (--mutate=): eta_sign (class from -Re s), swap_ab (x and eta built from k with a and b exchanged), no_theta (theta fixed at 0.6), s_plane (secant in s),
start_shift (the start-root check against a root moved by 3e-8), variant_noop (the variants repeat the base), no_cone (the cone stage off: T7), ctrl_offset (the control compared against a root moved by 3e-6;
ctrl only), swap_ab on ctrl (the stored kind of the control bracket exchanged).
Environment: scripts/env567.sh of the raw folder (CP_SNAP = stars559/snap for c03; stars567/snap_s1 for s1)."""
import argparse
import cmath
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

R567 = os.environ.get("R567") or os.path.expanduser("~/Source/negative-mass-raw/I567-rpi5")

# bars (declared in the README before any run of record)
BAR_D = 1e-8            # |D| at an accepted root (#502)
BAR_STEP = 1e-10        # last secant step in s (#502)
BAR_DK = 1e-9           # last secant step in k
BAR_VAR = 1e-9          # |s_variant - s_base| at an accepted star (F7)
BAR_START = 1e-8        # anchor re-solved against the stored root (#520's T1')
BAR_CTRL = 1e-7         # control star against the stored root
SIG_VAR = 10.0          # a class needs |Re s| > SIG_VAR x the variant spread
THETA0, NSC0, TH_Q = 0.6, 40.0, 0.05
L_STOPS = (4e-6, 4e-7, 4e-8)   # bracket lengths at which the secant is tried
W0_MIN = 1.5e-4
CONE_ITERS, CONE_STOP, CONE_HMIN = 6, 3e-6, 2e-7   # cone stage: iterations, apex step that ends it, smallest point spacing
CONE_H2 = 4e-6               # second cone probe where the first returns nothing: below the doublet's convex range (gamma/sqrt 3 = 1.5e-5 at gamma 2.6e-5)
FINE_X = 1.5e-4         # |x| below which the star step is one label (1e-5)
LABEL = 1e-5


def say(*a):
    print(*a, flush=True)


# ---------------------------------------------------------------------------------------------------------------
# k and s
# ---------------------------------------------------------------------------------------------------------------
def s_of_k(k, w):
    return -1j * w + 1j * cmath.sqrt(1 - k * k)


def k_of_s(s, w):
    return cmath.sqrt(1 + (s + 1j * w) ** 2)


def theta_of_k(k, mutate=None):
    """rotation of the ray: 0.6 while Re(e^{-i theta} k) stays at least cos(1.0) |k|, else turned with arg k (sheet II of the scalar block is a < 0, b > 0)"""
    if mutate == "no_theta":
        return THETA0
    ph = cmath.phase(k)
    th = THETA0
    if ph > 1.6:
        th = min(ph - 1.0, math.pi - THETA0)
    elif ph < -0.3:
        th = max(0.2, ph + 1.0)
    return round(th / TH_Q) * TH_Q             # quantized: few distinct problems per star


def rate_frac(k, th):
    """Re(e^{-i theta} k) / |k|: the ray's decay rate of the scalar exponent in units of |k|; the sheet is followed while it is positive and not small"""
    return (cmath.exp(-1j * th) * k).real / abs(k)


def lagrange(pts, x):
    v = 0.0
    for i, (xi, yi) in enumerate(pts):
        wt = 1.0
        for j, (xj, _) in enumerate(pts):
            if j != i:
                wt *= (x - xj) / (xi - xj)
        v += yi * wt
    return v


def dlagrange(pts, x, h=1e-7):
    return (lagrange(pts, x + h) - lagrange(pts, x - h)) / (2 * h)


class KD:
    """D as a function of k at one star: the problem P is rebuilt when theta changes; every evaluation is logged"""

    def __init__(self, backend, alpha, w, mutate=None, kref=None, **variant):
        self.be, self.alpha, self.w, self.mutate, self.variant, self.kref = backend, alpha, w, mutate, variant, kref
        self.Ps, self.log, self.t = {}, [], 0.0
        self.limit = float("inf")
        self.dth = self.theta_shift()

    def theta_shift(self):
        """a theta variant is an offset from the star's own angle, signed so that the sheet stays on the ray's decaying side"""
        dt = self.variant.get("dtheta")
        if dt is None:
            return None
        base = theta_of_k(self.kref, self.mutate)
        for d in (dt, -dt):
            if rate_frac(self.kref, base + d) >= 0.15:
                return d
        return 0.0

    def P(self, th):
        key = round(th, 9)
        if key not in self.Ps:
            kw = {k: v for k, v in self.variant.items() if k != "dtheta"}
            kw["theta"] = th
            self.Ps[key] = self.be.problem(self.alpha, **kw)
        return self.Ps[key]

    def D(self, k):
        k = complex(k)
        if self.t > self.limit:
            raise TimeoutError(f"star limit {self.limit:g} s")
        th = theta_of_k(k, self.mutate) if self.dth is None else round((theta_of_k(self.kref, self.mutate) + self.dth) / TH_Q) * TH_Q
        t = time.time()
        d = complex(self.P(th).D(s_of_k(k, self.w)))
        self.t += time.time() - t
        self.log.append((k, d))
        return d


# ---------------------------------------------------------------------------------------------------------------
# the zero: bracket the sign flip on the ray through the prediction, bisect, secant
# ---------------------------------------------------------------------------------------------------------------
def secant_k(W, k0, dk0, nmax=30, tolk=1e-12):
    z0, z1 = k0, k0 + dk0
    f0, f1 = W.D(z0), W.D(z1)
    for _ in range(nmax):
        if f1 == f0:
            break
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0, z1 = z1, f1, z2
        f1 = W.D(z1)
        if abs(z1 - z0) < tolk:
            break
    return z1, float(abs(f1)), float(abs(z1 - z0))


def find_zero_s(W, kp, w, rec):
    """the mutation: the same secant with s as the unknown and the principal k(s), as the s-plane trackers do"""
    def f(sv):
        return W.D(cmath.sqrt(1 + (sv + 1j * w) ** 2))
    z0 = s_of_k(kp, w)
    z1 = z0 + 1e-7
    f0, f1 = f(z0), f(z1)
    try:
        for _ in range(30):
            if f1 == f0:
                break
            z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
            z0, f0, z1 = z1, f1, z2
            f1 = f(z1)
            if abs(z1 - z0) < 1e-13:
                break
        k = k_of_s(z1, w)
    except (ArithmeticError, ValueError):
        rec.update(status="nonconv", n=len(W.log))
        return rec
    ok = abs(f1) <= BAR_D and abs(z1 - z0) <= BAR_STEP
    rec.update(status="converged" if ok else "nonconv", k=k, absD=float(abs(f1)), last_k=float(abs(z1 - z0)), last_s=float(abs(z1 - z0)), n=len(W.log))
    return rec


def cone_locate(W, kp, h0):
    """|D| is a cone |D'| |k - k0| about a simple zero whatever the phase of D does (at s1's 1.0128 the phase turns by 1 rad per 1e-4 in k and a sign bracket
    on Re(D conj(ref)) lands 3e-3 from the zero); four points fix the apex of |D|^2 = A + B x + C y + c (x^2 + y^2).  None when |D| is no cone here (a saturated doublet) or does not descend"""
    z, h = kp, h0
    f0 = abs(W.D(z))
    for _ in range(CONE_ITERS):
        gp, gm, gi = (abs(W.D(z + d)) ** 2 for d in (h, -h, 1j * h))
        c = (gp + gm - 2 * f0 * f0) / (2 * h * h)
        if not c > 0:
            return None
        u = -complex((gp - gm) / (2 * h), (gi - f0 * f0 - c * h * h) / h) / (2 * c)
        if abs(u) > 4 * h:
            return None
        z = z + u
        if abs(u) < CONE_STOP:
            return z
        fn = abs(W.D(z))
        if not fn < 0.5 * f0:
            return None
        f0, h = fn, max(0.3 * abs(u), CONE_HMIN)
    return None


def find_zero(W, kp, w, W0, mutate=None):
    """line k = kp + t u, u = kp/|kp|; f(t) = Re(D(t) conj(D(-W))) changes sign across the zero.  Returns dict(status, k, absD, last_k, last_s, n, W, brk)"""
    u = kp / abs(kp)
    rec = dict(status="nobracket", k=kp, absD=float("inf"), last_k=float("inf"), last_s=float("inf"), n=0, Wb=None, stage="bracket")
    if mutate == "s_plane":
        return find_zero_s(W, kp, w, rec)
    zc = None if mutate == "no_cone" else cone_locate(W, kp, W0)
    if zc is None and mutate not in ("no_cone", "no_retry"):
        zc = cone_locate(W, kp, CONE_H2)       # the first probe spans a saturated doublet (concave), the second its quadratic core
    if zc is not None:
        try:
            z, r, lk = secant_k(W, zc, 1e-7 * u)
            ls = float(abs(s_of_k(z, w) - s_of_k(W.log[-2][0], w)))
            ok = r <= BAR_D and lk <= BAR_DK and ls <= BAR_STEP
            if ok:
                rec.update(status="converged", k=z, absD=r, last_k=lk, last_s=ls, stage="cone", n=len(W.log))
                return rec
        except (ArithmeticError, ValueError, RuntimeError) as e:
            say(f"    cone stage raised {type(e).__name__}: {e}")
    lo = hi = None
    for i in range(7):
        Wd = W0 * 2 ** i
        dl, dr = W.D(kp - Wd * u), W.D(kp + Wd * u)
        if (dl * dr.conjugate()).real < 0:
            lo, hi, rec["Wb"] = (-Wd, dl), (Wd, dr), Wd
            break
    if lo is None:
        rec["n"] = len(W.log)
        return rec
    ref = lo[1]
    z, r, lk = kp, float("inf"), float("inf")
    for L in L_STOPS:
        while hi[0] - lo[0] > L:
            tm = 0.5 * (lo[0] + hi[0])
            dm = W.D(kp + tm * u)
            if (dm * ref.conjugate()).real > 0:
                lo = (tm, dm)
            else:
                hi = (tm, dm)
        tm = 0.5 * (lo[0] + hi[0])
        try:
            z, r, lk = secant_k(W, kp + tm * u, 1e-7 * u)
        except (ArithmeticError, ValueError, RuntimeError) as e:
            say(f"    secant raised {type(e).__name__}: {e}")
            continue
        ls = float(abs(s_of_k(z, w) - s_of_k(W.log[-2][0], w))) if len(W.log) > 1 else float("inf")
        if r <= BAR_D and lk <= BAR_DK and ls <= BAR_STEP:
            rec.update(status="converged", k=z, absD=r, last_k=lk, last_s=ls)
            break
        rec.update(status="nonconv", k=z, absD=r, last_k=lk, last_s=ls)
    rec["n"] = len(W.log)
    return rec


# ---------------------------------------------------------------------------------------------------------------
# backends: the stars of #6 (real) and a planted zero (selftest)
# ---------------------------------------------------------------------------------------------------------------
class RealBackend:
    force_fallback = False       # starcheck only: take the neighbour route even where the star's own mesh works
    wrong_fallback = False       # mutation build_wrong: return the neighbour's star unsolved

    def __init__(self, ell):
        import compact_polar_cross527 as X
        self.X, self.l = X, ell
        self.CP, self.F, self.T, self.say = X.CP, X.F, X.T, X.say
        self.cache = {}

    def star10(self, alpha, spec, rf=1.0):
        """CP.make_star at tol 1e-10.  The re-solve from the star's own 1e-8 mesh can run out of mesh nodes (1.01258 does); then the same BVP is solved from the
        1e-10 solution of the nearest other snapshot, a different initial guess.  star_identity still compares w with #6's row."""
        CP, X = self.CP, self.X
        if not self.force_fallback:
            try:
                return CP.make_star(spec, 1e-10, rf), "own"
            except RuntimeError as e:
                if "bvp" not in str(e):
                    raise
                self.say(f"  star {spec} at tol 1e-10 from its own mesh failed ({e}); re-solving from a neighbour's")
        _, ac = X.PF.load_checkpoint(X.snap_path(CP.SNAP, alpha))
        snaps = sorted(float(f[6:-4]) for f in os.listdir(CP.SNAP) if f.startswith("star_a") and f.endswith(".npz"))
        for a_nb in sorted((x for x in snaps if abs(x - alpha) > 1e-9), key=lambda x: abs(x - alpha))[:6]:
            try:
                nb = CP.make_star(X.spec_of(a_nb), 1e-10)[0]
            except RuntimeError as e:
                if "bvp" not in str(e):
                    raise
                continue
            st = nb if self.wrong_fallback else X.PF.solve_lapse(ac, CP.EPS, nb, nb.R * rf, tol=1e-10)
            CP._cache[(spec, 1e-10, rf)] = (st, ac)
            return (st, ac), f"neighbor {a_nb:g}"
        raise RuntimeError(f"no neighbour of alpha_0 = {alpha} gave a tol 1e-10 star")

    def star(self, alpha):
        X = self.X
        X.F.ensure_star(alpha)
        spec = X.F.spec_of(alpha, None)
        (st, ac), build = self.star10(alpha, spec)
        self.T.FOLLOW = X.F.follow_of(alpha)
        ident = self.T.star_identity(alpha, st, ac)
        self.cache[round(alpha, 7)] = st
        return dict(spec=spec, w=float(st.w), ident=ident, build=build)

    def problem(self, alpha, theta=THETA0, nsc=NSC0, zscale=1.0, v=None):
        st = self.cache[round(alpha, 7)]
        kw = dict(rtol=self.CP.RTOL, phi_cut=self.CP.PHICUT)
        kw.update(v or {})
        rf = kw.pop("rfac", 1.0)
        if rf != 1.0:
            st = self.star10(alpha, self.X.F.spec_of(alpha, None), rf)[0][0]
        return self.CP.problem(st, self.l, theta=theta, nsc=nsc, zscale=zscale, **kw)

    def clear(self):
        self.CP._cache.clear()


class PlantedP:
    """a synthetic D with a zero at k0 and the saturating profile of the real one: D = 0.03 i (k - k0) / sqrt((k - k0)^2 + g^2), k the exponent the ray selects at s"""

    def __init__(self, be, alpha, theta, nsc=NSC0):
        self.be, self.alpha, self.theta, self.nsc = be, alpha, theta, nsc

    def D(self, s):
        k = cmath.sqrt(1 + (s + 1j * self.be.w_of(self.alpha)) ** 2)
        if (cmath.exp(-1j * self.theta) * k).real < 0:
            k = -k
        k0 = self.be.k0(self.alpha)
        if self.be.case == "E":
            k0 = k0 + 2e-7 * (self.nsc - 40.0) / 20.0       # a D that depends on a numerical choice: the variant check must see it
        if self.be.case == "G":                          # the saturating doublet of c03 with the phase of s1 turning through it: the sign bracket lands on a phase flip
            z = k - k0
            return 0.03j * z / cmath.sqrt(z * z + self.be.gam ** 2) * cmath.exp(1j * (1.1e4 * z.real + 0.8e4 * z.imag))
        if self.be.case == "F":                          # s1's profile at 1.0128: |D| a cone of slope 0.267 with 3 % anisotropy, the phase turning 1e4 per unit of k
            z = k - k0
            return 0.267 * z * (1 + 35.0 * z.imag) * cmath.exp(1j * (1.1e4 * z.real + 0.8e4 * z.imag))
        return 0.03j * (k - k0) / cmath.sqrt((k - k0) ** 2 + self.be.gam ** 2)


class PlantedBackend:
    """planted zero k0(alpha) with x = Re k0^2 = 4.9 (alpha - alpha_c); w smooth.
    A: eta = 2 a b stays > 0 (the zero goes real -> imaginary through the first quadrant);  B: eta flips at x < 0 (a flips at b > 0: sheet II);
    C: eta flips at x > 0 (b flips at a > 0);  D: B with eta of order 4 |x| (arg k reaches 2.26: the ray must turn);
    F: B with a cone-and-turning-phase D in place of the saturating doublet (the bracket stage cannot find it);
    G: B with the saturating doublet times a turning phase (the cone stage cannot find it at the first probe, the sign bracket lands on a phase flip)"""

    def __init__(self, case, ac=1.12475, gam=2.6e-5):
        self.case, self.ac, self.gam, self.l = case, ac, gam, 3
        off = 3.3e-6                                   # the flips sit between labels: a flip exactly on a label gives an undetermined star and a 5e-5 bracket
        self.eta_flip = {"A": None, "B": ac - 0.0035 + off, "C": ac + 0.0006 + off, "D": ac - 0.0035 + off, "E": None, "F": ac - 0.0035 + off, "G": ac - 0.0035 + off}[case]

    def w_of(self, al):
        return 0.4249 + 0.5 * (al - 1.1281)

    def x_of(self, al):
        return 4.9 * (al - self.ac)

    def eta_of(self, al):
        if self.case in ("A", "E"):
            return 7.5e-8 + 1.0e-6 * (al - 1.1281)
        if self.case == "D":
            return 60.0 * (al - self.eta_flip)          # arg k reaches 2.26 rad at 1.1190: beyond the 2.17 that theta = 0.6 serves
        return 6.0e-5 * (al - self.eta_flip)

    def k0(self, al):
        x, eta = self.x_of(al), self.eta_of(al)
        k = cmath.sqrt(complex(x, eta))                 # principal: a >= 0
        if self.case in ("B", "D", "F", "G") and al < self.eta_flip:
            k = -k                                      # a < 0, b > 0: the continuation of the zero through the b axis (eta < 0 on sheet II)
        return k

    def truth_kind(self):
        return {"A": None, "B": "a", "C": "b", "D": "a", "E": None, "F": "a", "G": "a"}[self.case]

    def star(self, alpha):
        return dict(spec=f"planted{alpha:.5f}", w=self.w_of(alpha), ident=dict(ok=True))

    def problem(self, alpha, theta=THETA0, nsc=NSC0, **kw):
        return PlantedP(self, alpha, theta, nsc)

    def clear(self):
        pass


# ---------------------------------------------------------------------------------------------------------------
# one star
# ---------------------------------------------------------------------------------------------------------------
VARIANTS_BASE = [("theta +0.3", dict(dtheta=0.3)), ("nsc 60", dict(nsc=60.0))]
VARIANTS_FULL = VARIANTS_BASE + [("zscale x2", dict(zscale=2.0)), ("theta -0.3", dict(dtheta=-0.3)), ("rtol 1e-12", dict(v=dict(rtol=1e-12))),
                                 ("phi_cut 1e-12", dict(v=dict(phi_cut=1e-12))), ("R x1.25", dict(v=dict(rfac=1.25))), ("r0 = 3e-3", dict(v=dict(r0=3e-3)))]


def k_summary(k, w):
    s = s_of_k(k, w)
    return dict(k=[k.real, k.imag], a=k.real, b=k.imag, x=(k * k).real, eta=(k * k).imag, s=[s.real, s.imag], re_s=s.real, im_s=s.imag, ratio=s.imag / (1 - w))


def star_attempt(be, alpha, kp, W0, mutate=None, variants=VARIANTS_BASE, limit=1800.0):
    info = be.star(alpha)
    w = info["w"]
    t0 = time.time()
    W = KD(be, alpha, w, mutate, kref=kp)
    W.limit = limit
    if rate_frac(kp, theta_of_k(kp, mutate)) < 0.15:
        z = dict(status="sheet_limit", k=kp, absD=float("inf"), last_k=float("inf"), last_s=float("inf"), n=0, Wb=None)
    else:
        try:
            z = find_zero(W, kp, w, W0, mutate)
        except TimeoutError as e:
            say(f"    {e}")
            z = dict(status="timeout", k=kp, absD=float("inf"), last_k=float("inf"), last_s=float("inf"), n=len(W.log), Wb=None, stage="timeout")
    rec = dict(alpha=alpha, spec=info["spec"], build=info.get("build", "own"), ident=info["ident"], omega=w, status=z["status"], absD=z["absD"], last_k=z["last_k"], last_s=z["last_s"], nD=z["n"],
               bracket=z["Wb"], stage=z.get("stage", "bracket"), kp=[kp.real, kp.imag], kerr=float(abs(z["k"] - kp)), W0=W0, **k_summary(z["k"], w))
    rec["bars"] = bool(z["status"] == "converged")
    rec["theta"] = theta_of_k(z["k"], mutate)
    if rec["bars"]:
        vs = []
        for name, kw in variants:
            if mutate == "variant_noop":
                kw = {}
            Wv = KD(be, alpha, w, mutate, kref=z["k"], **kw)
            Wv.limit = limit
            try:
                sec, r, lk = secant_k(Wv, z["k"], 1e-7 * z["k"] / abs(z["k"]))
                ok = r <= BAR_D and lk <= BAR_DK
            except (ArithmeticError, ValueError, RuntimeError, TimeoutError) as e:
                say(f"    variant {name} raised {type(e).__name__}: {e}")
                sec, r, lk, ok = z["k"], float("inf"), float("inf"), False
            sv = s_of_k(sec, w)
            vs.append(dict(name=name, k=[sec.real, sec.imag], s=[sv.real, sv.imag], absD=r, last_k=lk, ok=bool(ok), d_s=float(abs(sv - s_of_k(z["k"], w))),
                           d_re=float(abs(sv.real - s_of_k(z["k"], w).real)), sec=Wv.t))
            say(f"    {name:14s}: k = {sec.real:+.10e} {sec.imag:+.10e}i  |D| {r:.1e}  |ds| {vs[-1]['d_s']:.2e}  ({Wv.t:.0f} s)")
            be.clear()
        rec["variants"] = vs
        rec["spread"] = float(max([v["d_re"] for v in vs] + [0.0]))
        rec["var_ok"] = bool(all(v["ok"] and v["d_s"] <= BAR_VAR for v in vs))
    rec["sec"] = time.time() - t0
    rec["class"] = classify(rec, mutate)
    return rec


def classify(rec, mutate=None):
    if not rec.get("bars") or not rec.get("var_ok", False):
        return "undetermined"
    re_s = -rec["re_s"] if mutate == "eta_sign" else rec["re_s"]
    sp = max(rec["spread"], 1e-18)
    if abs(re_s) <= SIG_VAR * sp:
        return "undetermined"
    return "growing" if re_s > 0 else "decaying"


# ---------------------------------------------------------------------------------------------------------------
# the track
# ---------------------------------------------------------------------------------------------------------------
def predict(hist, alpha, mutate=None):
    """cubic Lagrange of k^2 = x + i eta through the last four stars, the root of it nearest the previous k; returns (k, spread vs the quadratic)"""
    pts = [(a, k * k) for a, k in hist[-4:]]
    k2 = lagrange(pts, alpha)
    k2q = lagrange(pts[-3:], alpha)
    kprev = hist[-1][1]
    k = cmath.sqrt(k2)
    if abs(k - kprev) > abs(-k - kprev):
        k = -k
    kq = cmath.sqrt(k2q)
    if abs(kq - kprev) > abs(-kq - kprev):
        kq = -kq
    return k, float(abs(k - kq))


def next_alpha(hist, alpha, d_prev, end):
    pts = [(a, (k * k).real) for a, k in hist[-4:]]
    x = (hist[-1][1] ** 2).real
    slope = abs(dlagrange(pts, alpha))
    if x > 2 * FINE_X:
        d = (x / 2) / slope
    elif x > -FINE_X:
        d = LABEL
    else:
        d = min(2 * d_prev, 0.0016)
    d = max(LABEL, round(d / LABEL) * LABEL)
    return max(round(alpha - d, 5), round(end, 5)), d


def hist_stars(be, fam, alphas, roots):
    """history entries (alpha, k) from stored roots s (the star's w from its snapshot)"""
    out = []
    for al, s in zip(alphas, roots):
        w = be.star(al)["w"]
        out.append((al, k_of_s(complex(*s), w)))
    return out


def predict_near(allst, alpha):
    """as predict, from the four stars nearest in alpha_0 (the bisection stars sit inside a bracket)"""
    near = sorted(allst, key=lambda t: abs(t[0] - alpha))[:4]
    near.sort(key=lambda t: t[0])
    pts = [(a, k * k) for a, k in near]
    kref = min(near, key=lambda t: abs(t[0] - alpha))[1]
    k2, k2q = lagrange(pts, alpha), lagrange(pts[-3:] if alpha >= pts[-1][0] else pts[:3], alpha)
    out = []
    for z in (k2, k2q):
        k = cmath.sqrt(z)
        out.append(k if abs(k - kref) <= abs(-k - kref) else -k)
    return out[0], float(abs(out[0] - out[1]))


def flip_kind(r_hi, r_lo, mutate=None):
    """which of k = a + i b changes sign across a bracket: a (the root leaves Re k > 0: sheet II, b > 0) or b (the root crosses the real k axis)"""
    fa = r_hi["a"] * r_lo["a"] < 0
    fb = r_hi["b"] * r_lo["b"] < 0
    kind = "a" if fa and not fb else "b" if fb and not fa else "both" if fa and fb else "none"
    if mutate == "swap_ab":
        kind = {"a": "b", "b": "a"}.get(kind, kind)
    return kind


def refine_bracket(be, res, allst, r_up, r_dn, mut, limit):
    """bisection in alpha_0 at the label resolution between two determinate stars of opposite class"""
    steps = 0
    while r_up["alpha"] - r_dn["alpha"] > 1.5 * LABEL and steps < 8:
        mid = round(0.5 * (r_up["alpha"] + r_dn["alpha"]), 5)
        if mid in (r_up["alpha"], r_dn["alpha"]):
            break
        kp, err = predict_near(allst, mid)
        t = time.time()
        try:
            rec = star_attempt(be, mid, kp, max(W0_MIN, 8 * err), mut, VARIANTS_BASE, limit)
        except RuntimeError as e:      # a star that cannot be built ends the refinement; the bracket found so far is kept
            res.setdefault("notes", []).append(f"refine stopped at {mid:.5f}: {e}")
            break
        rec.update(prev_alpha=r_up["alpha"], h=r_up["alpha"] - mid, pred_err=err, refine=True)
        ok = rec["bars"] and rec.get("var_ok", False) and rec["ident"]["ok"]
        rec["ok"] = bool(ok)
        say(f"  bisect alpha_0 = {mid:.5f}: a {rec['a']:+.6e} b {rec['b']:+.6e}  x {rec['x']:+.4e} eta {rec['eta']:+.4e}  Re s {rec['re_s']:+.5e}  "
            f"Im s/(1-w) {rec['ratio']:.7f}  |D| {rec['absD']:.1e}  {rec['status']}  {rec['class']}  ({time.time() - t:.0f} s)")
        res["attempts"].append(rec)
        res["stars"].append(rec)
        steps += 1
        be.clear()
        if not ok or rec["class"] == "undetermined":
            res.setdefault("notes", []).append(f"refine stopped at {mid:.5f}: {rec['status']} {rec['class']}")
            break
        allst.append((mid, complex(*rec["k"])))
        if rec["class"] == r_up["class"]:
            r_up = rec
        else:
            r_dn = rec
    return r_up, r_dn, steps


def cmd_track(a):
    mut = a.mutate
    fam = a.fam
    ell = 3 if fam == "c03" else 2
    be = PlantedBackend(a.case) if a.planted else RealBackend(ell)
    res = dict(fam=fam, l=ell, mutate=mut, stars=[], attempts=[], lost_at=None, reason=None, brackets=[], params=dict(
        BAR_D=BAR_D, BAR_STEP=BAR_STEP, BAR_DK=BAR_DK, BAR_VAR=BAR_VAR, BAR_START=BAR_START, SIG_VAR=SIG_VAR, THETA0=THETA0, NSC0=NSC0, W0_MIN=W0_MIN,
        L_STOPS=L_STOPS, FINE_X=FINE_X, LABEL=LABEL, END=a.end, LIMIT=a.limit))

    def save():
        if a.out:
            json.dump(res, open(a.out, "w"), indent=1)

    if a.planted:
        alphas0 = [1.1344, 1.1328, 1.1313, 1.1297, 1.1281]
        hist = [(al, be.k0(al)) for al in alphas0]
        stored = {round(al, 5): s_of_k(be.k0(al), be.star(al)["w"]) for al in alphas0}
    else:
        seeds = sorted(json.load(open(a.seeds)), key=lambda v: -v["alpha"])[-4:]
        alphas0 = [v["alpha"] for v in seeds]
        hist = hist_stars(be, fam, alphas0, [v["s"] for v in seeds])
        stored = {round(v["alpha"], 5): complex(*v["s"]) for v in seeds}
    anchor = hist[-1][0]
    t = time.time()
    k_a = hist[-1][1]
    shift = 3e-8 if mut == "start_shift" else 0.0
    rec = star_attempt(be, anchor, k_a, W0_MIN, mut, VARIANTS_FULL, a.limit)
    s_ref = (stored.get(round(anchor, 5)) or s_of_k(k_a, rec["omega"])) + shift
    rec["d_stored"] = float(abs(complex(*rec["s"]) - s_ref))
    rec["start_ok"] = bool(rec["bars"] and rec["d_stored"] <= BAR_START)
    say(f"alpha_0 = {anchor:.5f} (start): k = {rec['a']:+.10e} {rec['b']:+.10e}i  s = {rec['re_s']:+.10e} {rec['im_s']:+.12e}i  |D| {rec['absD']:.1e}  evals {rec['nD']}  "
        f"|s - stored| {rec['d_stored']:.2e} (bar {BAR_START:g})  {rec['class']}  ratio {rec['ratio']:.6f}  ({time.time() - t:.0f} s)")
    res["attempts"].append(dict(rec, ok=rec["start_ok"]))
    if not rec["start_ok"]:
        res["lost_at"], res["reason"] = anchor, "start root misses the bars"
        res["stars"].append(dict(rec, ok=False))
        save()
        return res
    rec["ok"] = True
    res["stars"].append(rec)
    hist[-1] = (anchor, complex(*rec["k"]))
    allst = list(hist)
    last_det = rec if rec["class"] in ("growing", "decaying") else None
    save()
    forced = sorted([float(x) for x in a.alphas.split(",")], reverse=True) if a.alphas else None
    alpha, d_prev, n = anchor, LABEL * 2, 0
    while (forced and any(f < alpha - 1e-9 for f in forced)) or (not forced and alpha > a.end + 1e-9):
        if forced:
            al = [f for f in forced if f < alpha - 1e-9][0]
            d = alpha - al
        else:
            al, d = next_alpha(hist, alpha, d_prev, a.end)
        kp, err = predict(hist, al, mut)
        W0 = max(W0_MIN, 8 * err)
        full = (n % 4 == 3) or abs((kp * kp).real) < 5 * FINE_X and n % 2 == 0
        t = time.time()
        rec = star_attempt(be, al, kp, W0, mut, VARIANTS_FULL if full else VARIANTS_BASE, a.limit)
        rec.update(prev_alpha=alpha, h=d, pred_err=err)
        ok = rec["bars"] and rec.get("var_ok", False) and rec["ident"]["ok"]
        rec["ok"] = bool(ok)
        say(f"alpha_0 = {al:.5f} (h {d:.5f}): k = {rec['a']:+.8e} {rec['b']:+.8e}i  x {rec['x']:+.4e} eta {rec['eta']:+.4e}  Re s {rec['re_s']:+.5e}  "
            f"Im s/(1-w) {rec['ratio']:.7f}  |D| {rec['absD']:.1e}  evals {rec['nD']}  kerr {rec['kerr']:.1e}  {rec['status']}  {rec['class']}  ({time.time() - t:.0f} s)")
        res["attempts"].append(rec)
        if not ok:
            res["lost_at"], res["reason"] = al, rec["status"] if not rec["bars"] else ("variants" if not rec.get("var_ok", False) else "identity")
            res["stars"].append(rec)
            save()
            say(f"  LOST at alpha_0 = {al:.5f}: {res['reason']}")
            break
        res["stars"].append(rec)
        hist.append((al, complex(*rec["k"])))
        allst.append(hist[-1])
        alpha, d_prev, n = al, d, n + 1
        be.clear()
        if rec["class"] in ("growing", "decaying"):
            if last_det is not None and last_det["class"] != rec["class"]:
                say(f"  class change between {last_det['alpha']:.5f} ({last_det['class']}) and {al:.5f} ({rec['class']}): bisecting at the label resolution")
                r_up, r_dn, steps = refine_bracket(be, res, allst, last_det, rec, mut, a.limit)
                br = dict(alpha_hi=r_up["alpha"], alpha_lo=r_dn["alpha"], width=r_up["alpha"] - r_dn["alpha"], class_hi=r_up["class"], class_lo=r_dn["class"],
                          kind=flip_kind(r_up, r_dn, mut), steps=steps, hi={k: r_up[k] for k in ("a", "b", "x", "eta", "re_s", "im_s", "ratio")},
                          lo={k: r_dn[k] for k in ("a", "b", "x", "eta", "re_s", "im_s", "ratio")})
                res["brackets"].append(br)
                say(f"  BRACKET [{br['alpha_lo']:.5f}, {br['alpha_hi']:.5f}] {br['class_hi']} -> {br['class_lo']}: flip of {br['kind']}, Im s/(1-w) {br['hi']['ratio']:.6f} / {br['lo']['ratio']:.6f}, "
                    f"x {br['hi']['x']:+.3e} / {br['lo']['x']:+.3e}")
            last_det = rec
        save()
    save()
    return res


# ---------------------------------------------------------------------------------------------------------------
# seeds, report, keys, control, selftest
# ---------------------------------------------------------------------------------------------------------------
R565 = os.path.expanduser("~/Source/negative-mass-raw/I565-rpi5")     # read-only sources of the stored roots (env567.sh points R520 at this task's folder)
R520 = os.path.expanduser("~/Source/negative-mass-raw/I520-rpi5")


def cmd_seed(a):
    """the stored roots that start a track: c03 from #565's keys (last four stars), s1 from #520's frozen and projected tracks"""
    if a.kind == "c03":
        ks = json.load(open(os.path.join(R565, "runs", "keys_c03.json")))
        rows = sorted(({"alpha": v["alpha"], "s": v["s"], "src": "I565 keys_c03.json"} for v in ks.values()), key=lambda v: -v["alpha"])
        out = dict(seeds=rows, stored=[])
    else:
        rt = json.load(open(os.path.join(R520, "runs", "real_track.json")))
        pt = json.load(open(os.path.join(R520, "runs", "refine_track.json")))
        rows = [{"alpha": x["alpha"], "s": x["s"], "src": "I520 real_track.json"} for x in rt["stars"] if x["alpha"] in (1.0175, 1.015, 1.0137)]
        rows.append({"alpha": 1.0131, "s": [x for x in pt["stars"] if x["alpha"] == 1.0131][0]["s"], "src": "I520 refine_track.json"})
        st = [{"alpha": x["alpha"], "s": x["s"], "src": "I520 refine_track.json"} for x in pt["stars"] if x["alpha"] in (1.0128, 1.0125, 1.0122)]
        out = dict(seeds=sorted(rows, key=lambda v: -v["alpha"]), stored=st)
    json.dump(out["seeds"], open(a.out, "w"), indent=1)
    if out["stored"]:
        json.dump(out["stored"], open(a.out.replace(".json", "_stored.json"), "w"), indent=1)
    for r in out["seeds"][-4:]:
        say(f"seed {r['alpha']:.5f}  s = {r['s'][0]:+.12e} {r['s'][1]:+.12e}i  ({r['src']})")


def load_stars(path):
    d = json.load(open(path))
    return d, [x for x in d["stars"] if x.get("ok") and "a" in x]


def below(r):
    return r["ratio"] < 1.0


def cmd_report(a):
    d, st = load_stars(a.track)
    say(f"{'alpha_0':>9} {'a':>13} {'b':>13} {'x':>11} {'eta':>11} {'Re s':>12} {'Im s':>11} {'Im s/(1-w)':>11} {'spread':>9} class")
    for r in sorted(st, key=lambda r: -r["alpha"]):
        say(f"{r['alpha']:9.5f} {r['a']:+13.6e} {r['b']:+13.6e} {r['x']:+11.3e} {r['eta']:+11.3e} {r['re_s']:+12.5e} {r['im_s']:11.7f} {r['ratio']:11.7f} "
            f"{r.get('spread', 0.0):9.1e} {r['class']}{'  (bisect)' if r.get('refine') else ''}")
    lo = [r for r in st if below(r) and r["class"] in ("growing", "decaying")]
    p4_bad = [r for r in lo if r["class"] == "decaying"]
    und = [r for r in st if r["class"] == "undetermined"]
    score = dict(track=a.track, stars=len(st), below=len(lo), p4_falsifying=[r["alpha"] for r in p4_bad], undetermined=[r["alpha"] for r in und],
                 lost_at=d.get("lost_at"), reason=d.get("reason"), brackets=d.get("brackets", []))
    score["P4"] = ("FALSIFIED" if p4_bad else "SUPPORTED") if lo else "NOT SCORED"
    p2 = []
    for b in d.get("brackets", []):
        rh, rl = b["hi"]["ratio"], b["lo"]["ratio"]
        p2.append("R-A (both ends above 1-w): consistent" if rh > 1 and rl > 1 else "R-B (both ends below 1-w): P2 FALSIFIED" if rh < 1 and rl < 1 else
                  "R-C (the bracket straddles 1-w)")
    score["P2"] = p2 if p2 else ["no sign change down to the end of the track: P2's 'only at or above' is not tested (nothing to falsify)"]
    say(f"P4: {score['P4']}  ({len(lo)} determinate stars with Im s < 1-w, {len(p4_bad)} decaying, {len(und)} undetermined)")
    for b in d.get("brackets", []):
        say(f"bracket [{b['alpha_lo']:.5f}, {b['alpha_hi']:.5f}] {b['class_hi']} -> {b['class_lo']}: flip of {b['kind']}, ratio {b['hi']['ratio']:.6f} / {b['lo']['ratio']:.6f}")
    say("P2: " + "; ".join(score["P2"]))
    if d.get("lost_at"):
        say(f"track stopped at {d['lost_at']:.5f}: {d['reason']}")
    if a.out:
        json.dump(score, open(a.out, "w"), indent=1)
    return score


def cmd_keys(a):
    """keys of the T, C (R1 record) and E jobs, in the format of runs/keys_<fam>.json of #559: every star with a determinate class, with its side of 1 - w (the jobs of the
    delay sign run at all of them; the E side only below 1 - w)"""
    d, st = load_stars(a.track)
    keys = {}
    for r in sorted(st, key=lambda r: -r["alpha"]):
        if r["class"] in ("growing", "decaying"):
            keys[f"{d['fam']}_{r['alpha']:.5f}"] = dict(alpha=r["alpha"], fam=d["fam"], s=r["s"], track="k567", cls=r["class"], spread=r.get("spread", 0.0),
                                                        ratio=r["ratio"], below=bool(below(r)))
    json.dump(keys, open(a.out, "w"), indent=1)
    say(f"{len(keys)} keys ({sum(v['below'] for v in keys.values())} below 1 - w) -> {a.out}: " + " ".join(keys))


CTRL_OFFSET = 3e-6


def cmd_ctrl(a):
    """the control: s1's #520 crossing reproduced by the k-plane tracker"""
    d, st = load_stars(a.track)
    stored = json.load(open(a.stored))
    off = CTRL_OFFSET if a.mutate == "ctrl_offset" else 0.0
    by = {round(r["alpha"], 5): r for r in st}
    chk, ok_all = [], True
    for x in stored:
        r = by.get(round(x["alpha"], 5))
        if r is None:
            chk.append((f"C1 root at {x['alpha']}", "NOT RUN", None, BAR_CTRL))
            ok_all = False
            continue
        ds = float(abs(complex(*r["s"]) - (complex(*x["s"]) + off)))
        sign_ok = (r["re_s"] > 0) == (x["s"][0] > 0)
        good = ds <= BAR_CTRL and sign_ok
        ok_all &= good
        chk.append((f"C1 root at {x['alpha']}", "PASS" if good else "FAIL", ds, BAR_CTRL))
    br = d.get("brackets", [])
    b = br[0] if br else None
    if b and a.mutate == "swap_ab":                  # the kind read with a and b exchanged: C3 must fail
        b = dict(b, kind={"a": "b", "b": "a"}.get(b["kind"], b["kind"]))
    c2 = bool(b and b["class_hi"] == "growing" and b["class_lo"] == "decaying" and 1.0125 <= b["alpha_lo"] and b["alpha_hi"] <= 1.0126 + 1e-9 and b["width"] <= 2e-5 + 1e-9)
    c3 = bool(b and b["kind"] == "a" and b["hi"]["ratio"] > 1 and b["lo"]["ratio"] > 1)
    chk.append(("C2 bracket inside #520/#527 (1.0125, 1.0126), width <= 2e-5", "PASS" if c2 else "FAIL", b["width"] if b else None, 2e-5))
    chk.append(("C3 flip of a at b > 0, above 1-w at both ends", "PASS" if c3 else "FAIL", (b["hi"]["ratio"], b["lo"]["ratio"]) if b else None, 1.0))
    ok_all &= c2 and c3
    for n, v, x, bar in chk:
        say(f"{n:70s} {v:8s} {x if x is not None else '-'}  (bar {bar})")
    if a.out:
        json.dump([dict(check=n, verdict=v, value=x, bar=bar) for n, v, x, bar in chk], open(a.out, "w"), indent=1)
    if a.mutate:
        say(f"mutation {a.mutate}: {'NOT FIRED' if ok_all else 'FIRED'}")
        return 0 if not ok_all else 2
    return 0 if ok_all else 1


def cmd_starcheck(a):
    """the neighbour route of RealBackend.star10 against the star's own build: ident ok (w against #6's row, 1e-6) and, where the own build works, |dw| <= 1e-8"""
    be = RealBackend(2)
    al = a.alpha
    be.X.F.ensure_star(al)
    spec = be.X.F.spec_of(al, None)
    own = None
    try:
        own = be.CP.make_star(spec, 1e-10)[0]
        say(f"own build: w {own.w!r}")
    except RuntimeError as e:
        say(f"own build fails: {e}")
    be.CP._cache.clear()
    be.force_fallback, be.wrong_fallback = True, a.mutate == "build_wrong"
    (st, ac), build = be.star10(al, spec)
    be.T.FOLLOW = be.X.F.follow_of(al)
    ident = be.T.star_identity(al, st, ac)
    dw = abs(float(st.w) - float(own.w)) if own is not None else None
    ok = ident["ok"] and (dw is None or dw <= 1e-8)
    say(f"{build}: w {st.w!r}  ident dw {ident['dw']:.2e} ok {ident['ok']}  |w - own| {dw if dw is None else format(dw, '.2e')}  ->  {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_selftest(a):
    """planted truth: the same tracker on a synthetic D with a known zero path (no PDE); criteria written in the README before the first run"""
    import types
    mut = a.mutate
    out = []

    def run(case, end):
        ns = types.SimpleNamespace(fam="c03", seeds=None, end=end, limit=a.limit, planted=True, case=case, mutate=mut, out=None, alphas=None)
        be = PlantedBackend(case)
        res = cmd_track(ns)
        return be, res

    def kerr(be, res):
        m = 0.0
        for r in res["stars"]:
            if r.get("ok") and "k" in r:
                m = max(m, abs(complex(*r["k"]) - be.k0(r["alpha"])))
        return m

    def cls_ok(be, res):
        for r in res["stars"]:
            if r.get("ok") and r["class"] in ("growing", "decaying"):
                tr = "growing" if (be.k0(r["alpha"]) ** 2).imag > 0 else "decaying"
                if r["class"] != tr:
                    return False
        return True

    def add(cid, case, ok, val, bar):
        out.append(dict(id=cid, case=case, verdict="PASS" if ok else "FAIL", value=val, bar=bar))

    be, r = run("A", 1.1190)
    add("T1", "A", r["lost_at"] is None and kerr(be, r) <= 1e-8 and cls_ok(be, r) and any(abs(x["x"]) < 1e-9 for x in r["stars"] if "x" in x), kerr(be, r), "reaches 1.1190 through x = 0, |k-k0| <= 1e-8, class = truth")
    be, r = run("B", 1.1190)
    b = r["brackets"]
    add("T2", "B", len(b) == 1 and b[0]["alpha_lo"] <= be.eta_flip <= b[0]["alpha_hi"] and b[0]["width"] <= 1.5e-5 and b[0]["kind"] == "a" and b[0]["hi"]["ratio"] > 1 and r["lost_at"] is None
        and cls_ok(be, r), [x["kind"] for x in b], "one bracket around 1.12125, width <= 1.5e-5, flip of a, above 1-w")
    be, r = run("C", 1.1190)
    b = r["brackets"]
    add("T3", "C", len(b) == 1 and b[0]["alpha_lo"] <= be.eta_flip <= b[0]["alpha_hi"] and b[0]["width"] <= 1.5e-5 and b[0]["kind"] == "b" and b[0]["hi"]["ratio"] < 1 and cls_ok(be, r),
        [x["kind"] for x in b], "one bracket around 1.12535, width <= 1.5e-5, flip of b, below 1-w")
    be, r = run("D", 1.1190)
    b = r["brackets"]
    add("T4", "D", len(b) == 1 and b[0]["alpha_lo"] <= be.eta_flip <= b[0]["alpha_hi"] and b[0]["kind"] == "a" and r["lost_at"] is None and kerr(be, r) <= 1e-8 and cls_ok(be, r),
        kerr(be, r), "as T2 with arg k to 2.5 rad (the ray must turn), reaches 1.1190")
    be, r = run("E", 1.1240)
    add("T5", "E", r["reason"] == "variants", r["reason"], "a D that depends on nsc: LOST with reason 'variants'")
    be, r = run("A", 1.1270)
    add("T6", "A", bool(r["attempts"][0].get("start_ok")) and r["attempts"][0].get("d_stored", 1) <= BAR_START, r["attempts"][0].get("d_stored"), f"anchor re-solved within {BAR_START:g} of the planted root")
    be, r = run("F", 1.1190)
    b = r["brackets"]
    add("T7", "F", len(b) == 1 and b[0]["alpha_lo"] <= be.eta_flip <= b[0]["alpha_hi"] and b[0]["kind"] == "a" and r["lost_at"] is None and kerr(be, r) <= 1e-8 and cls_ok(be, r),
        kerr(be, r), "as T2 with D a cone of turning phase: one bracket, flip of a, reaches 1.1190")
    be, r = run("G", 1.1190)
    b = r["brackets"]
    add("T8", "G", len(b) == 1 and b[0]["alpha_lo"] <= be.eta_flip <= b[0]["alpha_hi"] and b[0]["kind"] == "a" and r["lost_at"] is None and kerr(be, r) <= 1e-8 and cls_ok(be, r),
        kerr(be, r), "as T2 with D a saturating doublet of turning phase: one bracket, flip of a, reaches 1.1190")
    for o in out:
        say(f"{o['id']} {o['case']:2s} {o['verdict']}  {o['value']}  ({o['bar']})")
    fails = [o["id"] for o in out if o["verdict"] == "FAIL"]
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    if mut:
        want = EXPECT.get(mut, [])
        fired = [f for f in want if f in fails]
        say(f"mutation {mut}: failed {fails or 'none'}; expected to fire {want}: {'FIRED' if fired else 'NOT FIRED'}")
        return 0 if fired else 2
    say("selftest: " + ("PASS" if not fails else f"FAIL {fails}"))
    return 0 if not fails else 1


EXPECT = dict(eta_sign=["T1", "T2", "T3", "T4"], swap_ab=["T2", "T3", "T4"], no_theta=["T4"], s_plane=["T2", "T4"], start_shift=["T6"], variant_noop=["T5"], no_cone=["T7"], no_retry=["T8"])


# ---------------------------------------------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("track")
    t.add_argument("--fam", default="c03")
    t.add_argument("--seeds", default=None)
    t.add_argument("--alphas", default=None)
    t.add_argument("--end", type=float, default=1.115)
    t.add_argument("--limit", type=float, default=1800.0)
    t.add_argument("--planted", action="store_true")
    t.add_argument("--case", default="A")
    t.add_argument("--mutate", default=None)
    t.add_argument("--out", default=None)
    sd = sub.add_parser("seed")
    sd.add_argument("--kind", required=True, choices=["c03", "s1"])
    sd.add_argument("--out", required=True)
    r = sub.add_parser("report")
    r.add_argument("--track", required=True)
    r.add_argument("--out", default=None)
    k = sub.add_parser("keys")
    k.add_argument("--track", required=True)
    k.add_argument("--out", required=True)
    c = sub.add_parser("ctrl")
    c.add_argument("--track", required=True)
    c.add_argument("--stored", required=True)
    c.add_argument("--mutate", default=None)
    c.add_argument("--out", default=None)
    st = sub.add_parser("selftest")
    st.add_argument("--mutate", default=None)
    sc = sub.add_parser("starcheck")
    sc.add_argument("--alpha", type=float, required=True)
    sc.add_argument("--mutate", default=None)
    st.add_argument("--limit", type=float, default=1800.0)
    st.add_argument("--out", default=None)
    a = p.parse_args()
    sys.exit({"track": lambda a: (cmd_track(a), 0)[1], "seed": lambda a: cmd_seed(a) or 0, "report": lambda a: (cmd_report(a), 0)[1], "keys": lambda a: cmd_keys(a) or 0,
              "ctrl": cmd_ctrl, "selftest": cmd_selftest, "starcheck": cmd_starcheck}[a.cmd](a))


if __name__ == "__main__":
    main()
