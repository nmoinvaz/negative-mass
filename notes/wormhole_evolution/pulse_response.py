"""The linear throat response to #255's pulses, Y_tt = D Y + S (#289).

    python3 pulse_response.py sym                          # checked symbolically (sympy, n = 2, 3)
    python3 pulse_response.py match --D=5 --h=0.01 --cache=DIR [--corr0=FILE]   # slice data that reproduce the ray data
    python3 pulse_response.py planted --cache=DIR
    python3 pulse_response.py nonlin --cache=DIR           # small-amplitude comparison with dn.py
    python3 pulse_response.py record --cache=DIR [--mutate=NAME]

Every check prints PASS or FAIL; the exit status is 1 when any check fails. --mutate=NAME runs a control (MUTATIONS).
Imports ellis_spectrum.py (Evo, the time-domain operator, the unstable mode) and dn.py unchanged. The design is the first section of pulse_response.md.
"""
import json
import math
import os
import re
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sp_
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dn                      # noqa: E402
import ellis_spectrum as es    # noqa: E402

SQ2 = math.sqrt(2.0)
XC, WD = 3.0, 0.5
MUTATIONS = ("flip_source", "flip_relative", "coef_n", "grad_sign", "no_projection", "no_match", "t2_sign")
MUTATE = None
RESULTS = []
TM = 20.0


def check(name, ok, text):
    RESULTS.append((name, ok))
    print(("PASS    " if ok else "FAIL    ") + name + ": " + text, flush=True)


def mu(name):
    return MUTATE == name


def quoted(path, text):
    s = open(os.path.join(HERE, path)).read()
    assert text in s, (path, text)
    return text


# ------------------------------------------------------------------ the quoted numbers (each checked to be in the committed file)
PSTAR255 = {   # throat_drift_output.txt: p*_h of D = 5 at h = 0.00707107, 0.00353553 (post hoc scan lines)
    (0.02, 0.00707): "9.501365e-04", (0.02, 0.00354): "5.179191e-04",
    (0.04, 0.00707): "2.092898e-03", (0.04, 0.00354): "1.662513e-03"}
PSTAR291 = {   # throat_tail.md: D = 4, B = 0.02
    0.01: "5.8719937e-4", 0.005: "5.6939539e-4"}
RDOT255 = ("throat_drift_output.txt", "rdot_inf +0.00021 (kappa 0.651")
TARGET_D4 = {10: 2.13, 12: 2.19, 15: 2.29}


def pstar(D, B, hk):
    if D == 5:
        quoted("throat_drift_output.txt", "p* " + PSTAR255[(B, hk)])
        return float(PSTAR255[(B, hk)])
    assert D == 4 and B == 0.02
    quoted("throat_tail.md", PSTAR291[hk])
    return float(PSTAR291[hk])


# ------------------------------------------------------------------ the symbolic checks
import sympy as sp    # noqa: E402


def sym_run(nvals=(2, 3), coef=None, verbose=True):
    sp_, t, l, n_s, r0, (N, L, Y), lin = es.sym_system()
    out = {}
    for nv in nvals:
        n = sp.Integer(nv)
        rr = sp.Function('rr')(l); q = sp.diff(rr, l)
        rpp = (n - 1) * rr ** (1 - 2 * n)
        R, Qs = sp.symbols('R Q')
        def bg(e):
            for k in (6, 5, 4, 3):
                e = e.subs(sp.Derivative(rr, (l, k)), sp.diff(rpp, l, k - 2))
            return e.subs(sp.Derivative(rr, (l, 2)), rpp)
        c = sp.Function('c')(t); chi = sp.Function('chi')(t, l); M = sp.Function('M')(t, l); G = sp.Function('G')(t, l)
        cf = (n - 1) if coef is None else coef(n)
        def system(Gexpr):
            Lc = sp.diff(Y, l) / q + Gexpr; Nc = Lc - n * Y / rr + c
            ex = {k: bg(sp.expand(e.subs(n_s, n).subs(r0, rr).doit().subs({N: Nc, L: Lc}).doit())) for k, e in lin.items()}
            return ex
        ex = system(G)
        pred = sp.diff(Y, l, 2) - (2 * rpp / q + n * q / rr) * sp.diff(Y, l) + (n * q ** 2 / rr ** 2 + rpp / rr) * Y - 2 * (n - 1) * G / rr
        Ytt = sp.solve(ex['E2'], sp.diff(Y, t, 2))[0]
        d1 = sp.simplify(bg(sp.expand(Ytt - pred)).subs(sp.Derivative(rr, l), sp.sqrt(1 - rr ** (2 - 2 * n))))
        # reduction of E1* with Y_tt eliminated
        def fin(e):
            e = sp.expand(e)
            e = e.subs(sp.Derivative(Y, (t, 2), l), sp.diff(Ytt, l)).subs(sp.Derivative(Y, l, (t, 2)), sp.diff(Ytt, l))
            return bg(sp.expand(e.subs(sp.Derivative(Y, (t, 2)), Ytt)))
        red = {k: fin(ex[k]) for k in ('E1tl', 'E1tt', 'E1ll')}
        W = lambda e: sp.simplify(sp.together(e.subs(sp.Derivative(rr, l), sp.sqrt(1 - rr ** (2 - 2 * n))).subs(rr, R)))
        d2 = W(red['E1tl'] - n * q / rr * sp.diff(G, t))
        d3 = W(red['E1tt'] + red['E1ll'] - 2 * n / rr * (q * sp.diff(G, l) + (n - 1) * G / rr))
        # source consistency: G = M/(rr^(n-1) q), M_l = rr^n (chi_t^2 + chi_l^2)/(2n), M_t = rr^n chi_t chi_l / n, wave equation for chi
        Gm = M / (rr ** (n - 1) * q)
        Ml = rr ** n * (sp.diff(chi, t) ** 2 + sp.diff(chi, l) ** 2) / (2 * n)
        Mt = cf / (n - 1) * rr ** n * sp.diff(chi, t) * sp.diff(chi, l) / n if coef is not None else rr ** n * sp.diff(chi, t) * sp.diff(chi, l) / n
        if coef is not None:
            Ml = Ml * cf / (n - 1)
        wave = sp.diff(chi, l, 2) + n * q / rr * sp.diff(chi, l)
        def chired(e):
            for _ in range(4):
                e = e.subs(sp.Derivative(chi, (t, 4)), sp.diff(wave, t, 2)).subs(sp.Derivative(chi, (t, 3)), sp.diff(wave, t)).subs(sp.Derivative(chi, (t, 2), l), sp.diff(wave, l)).subs(sp.Derivative(chi, l, (t, 2)), sp.diff(wave, l))
                e = e.subs(sp.Derivative(chi, (t, 3), l), sp.diff(wave, t, l)).subs(sp.Derivative(chi, (t, 2), (l, 2)), sp.diff(wave, l, 2))
                e = e.subs(sp.Derivative(chi, (t, 2)), wave)
                e = bg(sp.expand(e.doit()))
            return e
        ex2 = system(Gm)
        red2 = {}
        for k in ('E1tl', 'E1tt', 'E1ll'):
            e = ex2[k]
            e = e.subs(sp.Derivative(M, (t, 2)), sp.diff(Mt, t)).subs(sp.Derivative(M, (l, 2)), sp.diff(Ml, l)).subs(sp.Derivative(M, t, l), sp.diff(Ml, t)).subs(sp.Derivative(M, l, t), sp.diff(Ml, t))
            e = e.subs(sp.Derivative(M, t), Mt).subs(sp.Derivative(M, l), Ml)
            red2[k] = e
        Yt2 = sp.solve(ex2['E2'], sp.diff(Y, t, 2))[0]
        def fin2(e):
            e = sp.expand(e)
            e = e.subs(sp.Derivative(Y, (t, 2), l), sp.diff(Yt2, l)).subs(sp.Derivative(Y, l, (t, 2)), sp.diff(Yt2, l))
            e = e.subs(sp.Derivative(Y, (t, 2)), Yt2)
            e = e.subs(sp.Derivative(M, (t, 2)), sp.diff(Mt, t)).subs(sp.Derivative(M, (l, 2)), sp.diff(Ml, l)).subs(sp.Derivative(M, t, l), sp.diff(Ml, t)).subs(sp.Derivative(M, l, t), sp.diff(Ml, t))
            e = e.subs(sp.Derivative(M, t), Mt).subs(sp.Derivative(M, l), Ml)
            return chired(bg(sp.expand(e.doit())))
        T = {'E1tl': sp.diff(chi, t) * sp.diff(chi, l), 'E1tt': sp.diff(chi, t) ** 2, 'E1ll': sp.diff(chi, l) ** 2}
        d4 = {}
        for k in ('E1tl', 'E1tt', 'E1ll'):
            e = fin2(ex2[k]) - chired(T[k])
            d4[k] = sp.simplify(sp.together(e.subs(sp.Derivative(rr, l), sp.sqrt(1 - rr ** (2 - 2 * n))).subs(rr, R)))
        out[nv] = dict(E2=d1, E1tl=d2, sum=d3, **{'src_' + k: v for k, v in d4.items()})
        if verbose: print('n =', nv, {k: (v if v == 0 else str(v)[:80]) for k, v in out[nv].items()}, flush=True)
    return out



def stage_sym():
    coef = (lambda n: n) if mu("coef_n") else None
    res = sym_run(coef=coef, verbose=False)
    for nv, d in res.items():
        for k, v in d.items():
            check("SYM-%s-n%d" % (k, nv), v == 0, "difference %s" % (str(v)[:100] if v != 0 else "0"))


# ------------------------------------------------------------------ ray data (#255's characteristic data), linearised
def gpulse(s):
    g = np.exp(-((s - XC) / WD) ** 2)
    g0 = math.exp(-(XC / WD) ** 2)
    return g - g0, -2 * (s - XC) / WD ** 2 * g


def ray_data(n, smax, ns=40001):
    """Y on the ray x- = 0 per unit A (ghost pulse) and per unit B^2 (normal pulse), and the normal field per unit B.
    delta r'' = (phi0_s^2 / n) delta r - (r0 / n) delta S along the ray (the Raychaudhuri constraint of dn.ellis_rays);
    Y = delta r - (r0' / phi0_l) delta phi_ghost with phi0_l = q / r0^n."""
    sol, q = dn.ellis_dense(n, smax / SQ2 + 2.0)
    s = np.linspace(0, smax, ns)

    def rhs(sv, y, kind):
        r0 = sol(sv / SQ2)[0]
        ph = q / (SQ2 * r0 ** n)
        g, gs = gpulse(sv)
        src = 2 * r0 * ph * gs / n if kind == "A" else -r0 * gs ** 2 / n
        return [y[1], ph ** 2 / n * y[0] + src]
    out = {}
    for kind in "AN":
        out[kind] = solve_ivp(rhs, (0, smax), [0, 0], args=(kind,), t_eval=s, method="DOP853", rtol=1e-12, atol=1e-16).y[0]
    r0 = np.array([sol(x / SQ2)[0] for x in s])
    r0p = np.array([sol(x / SQ2)[1] for x in s])
    g, _ = gpulse(s)
    sg = -1.0 if mu("grad_sign") else 1.0
    YA = out["A"] - sg * r0p * r0 ** n / q * g
    return s, YA, out["N"], g


# ------------------------------------------------------------------ the time-domain code: #272's operator, RK4, projection, with the source added
def build(ev, p, q, sgn):
    h = ev.h
    lo, di, up = 1 / h ** 2 + p / (2 * h), -2 / h ** 2 + q, 1 / h ** 2 - p / (2 * h)
    diag = di.copy()
    diag[0] += sgn * lo[0]
    diag[-1] += 2 * up[-1]
    lower, upper = lo[1:].copy(), up[:-1].copy()
    lower[-1] -= up[-1]
    return sp_.diags([lower, diag, upper], [-1, 0, 1], format="csr")


class Setup:
    def __init__(self, n, h, tmax, guess):
        self.n, self.h = n, h
        self.ev = ev = es.Evo(n, h, tmax + 40.0)
        self.l, self.r, self.rp = ev.l, ev.r, ev.rp
        self.AY = ev.A
        pc = -n * self.rp / self.r
        self.Ae = build(ev, pc, 0 * pc, 1.0)
        self.Ao = build(ev, pc, 0 * pc, -1.0)
        w2, v, lv = ev.unstable(guess)
        self.w2, self.W, self.v, self.lv = w2, math.sqrt(w2), v, lv
        self.den = 2 * self.W * (lv @ v)
        self.nst = int(np.ceil(0.1 / (0.4 * h)))
        self.dt = 0.1 / self.nst
        self.rn = self.r ** n

    def dl(self, x, sgn):
        d = np.empty_like(x)
        d[1:-1] = (x[2:] - x[:-2]) / (2 * self.h)
        d[0] = (x[1] - sgn * x[0]) / (2 * self.h)
        d[-1] = (x[-1] - x[-2]) / self.h
        return d

    def source(self, ce, cet, co, cot, ssign):
        """S = -2 (n-1) G / r0, G = M / (r0^(n-1) r0'), M' = r0^n (T_tt + T_ll) / (2n), the stress of the even-sector part of the normal field"""
        n, h = self.n, self.h
        f = self.rn * (cet ** 2 + cot ** 2 + self.dl(ce, 1.0) ** 2 + self.dl(co, -1.0) ** 2)
        F = h * (np.cumsum(f) - 0.5 * f)
        return ssign * (-(n - 1.0 if not mu("coef_n") else float(n)) / n) * F / (self.rn * self.rp)


def evolve(S, Y0, Y1, chi, tmax, ssign=0.0, project=True, rec_c=False, AY=None):
    A, Ae, Ao = (S.AY if AY is None else AY), S.Ae, S.Ao
    Y, Ys = Y0.copy(), Y1.copy()
    zero = np.zeros_like(Y)
    ce, cet, co, cot = ([x.copy() for x in chi] if chi is not None else [zero, zero, zero, zero])
    dt, W, v, lv, den = S.dt, S.W, S.v, S.lv, S.den
    c_init = 0.0
    if project:
        c_init = lv @ (Ys + W * Y) / den
        Y, Ys = Y - c_init * v, Ys - c_init * W * v
    use = ssign != 0.0 and chi is not None

    def F(Y, Ys, ce, cet, co, cot):
        so = S.source(ce, cet, co, cot, ssign) if use else 0.0
        return Ys, A @ Y + so, cet, Ae @ ce, cot, Ao @ co

    def rayval(t, Yv):
        x = t / S.h - 0.5
        if x < 1 or x > len(Yv) - 3:
            return 0.0
        i = int(math.floor(x))
        u = x - i
        w = np.array([-u * (u - 1) * (u - 2) / 6, (u + 1) * (u - 1) * (u - 2) / 2, -(u + 1) * u * (u - 2) / 2, (u + 1) * u * (u - 1) / 6])
        return float(w @ Yv[i - 1:i + 3])
    ts, th, ray, cs = [0.0], [(9 * Y[0] - Y[1]) / 8], [rayval(0.0, Y)], []
    for k in range(int(round(tmax / dt))):
        st = (Y, Ys, ce, cet, co, cot)
        k1 = F(*st)
        k2 = F(*[a + 0.5 * dt * b for a, b in zip(st, k1)])
        k3 = F(*[a + 0.5 * dt * b for a, b in zip(st, k2)])
        k4 = F(*[a + dt * b for a, b in zip(st, k3)])
        Y, Ys, ce, cet, co, cot = [a + dt / 6 * (b + 2 * c_ + 2 * d + e) for a, b, c_, d, e in zip(st, k1, k2, k3, k4)]
        if project:
            c = lv @ (Ys + W * Y) / den
            Y, Ys = Y - c * v, Ys - c * W * v
            if rec_c:
                cs.append(c)
        if (k + 1) % S.nst == 0:
            t = (k + 1) * dt
            ts.append(t)
            th.append((9 * Y[0] - Y[1]) / 8)
            ray.append(rayval(t, Y))
    return dict(t=np.array(ts), th=np.array(th), ray=np.array(ray), c=np.array(cs), c_init=float(c_init), chi=(ce, cet, co, cot))


def wkb_amp(S, kind):
    n = S.n

    def a(l):
        r = np.where(l > S.l[-1], l, np.interp(l, S.l, S.r))
        rp = np.interp(l, S.l, S.rp)
        return r ** (-n / 2) if kind == "chi" else np.sqrt(rp ** 2 + 0.1 ** 2) * r ** (n / 2)
    return a


def match(S, ftar, tm, kind, ssign=0.0, chi=None, AY=None, corr0=None, maxit=16, tol=1e-6, log=print):
    """Slice data (Y0, Y1) on the half line whose solution has Y(t, l = t) = ftar(t) for t <= tm (the characteristic data of the wedge).
    Start: an ingoing wave with the WKB amplitude; then the additive fixed point on the ray residual. Unprojected."""
    tg = np.arange(0, tm + 1e-9, 0.1)
    a = wkb_amp(S, kind)

    def data(corr):
        cs = CubicSpline(tg, corr)
        Phi = lambda u: (ftar(u / 2.0) + np.where(u / 2 <= tm, cs(np.minimum(u / 2, tm)), 0.0)) * a(u) / a(u / 2.0)
        return Phi(S.l), (Phi(S.l + 1e-4) - Phi(S.l - 1e-4)) / 2e-4
    scale = max(1.0, float(np.max(np.abs(ftar(tg)))))
    corr = np.zeros_like(tg) if corr0 is None else np.interp(tg, np.arange(len(corr0)) * 0.1, corr0)
    if mu("no_match"):
        Y0, Y1 = data(np.zeros_like(tg))
        return Y0, Y1, [1.0], corr
    hist = []
    for it in range(maxit):
        Y0, Y1 = data(corr)
        r = evolve(S, Y0, Y1, chi, tm, ssign=ssign, project=False, AY=AY)
        res = ftar(tg) - r["ray"][:len(tg)]
        hist.append(float(np.max(np.abs(res))) / scale)
        log("   match %s iter %d: max |ray - target| / scale = %.3e" % (kind, it, hist[-1]))
        if hist[-1] < tol or (it >= 2 and hist[-1] > 0.9 * hist[-2]):
            break
        corr = corr + res
    return Y0, Y1, hist, corr


def stage_match(D, h, cache, corr0file=None):
    n = D - 2
    guess = {4: 1.397, 5: 2.985}[D]
    t0 = time.time()
    s, YA, YN, g = ray_data(n, 60.0)
    mk = lambda f: (lambda t: f(np.minimum(SQ2 * np.asarray(t), 60.0)))
    fA, fN, fc = mk(CubicSpline(s, 0.5 * YA)), mk(CubicSpline(s, 0.5 * YN)), mk(CubicSpline(s, 0.5 * g))
    S = Setup(n, h, TM, guess)
    c0 = dict(np.load(corr0file)) if corr0file else {}
    out, cors, meta = {}, {}, {}
    for name, f, kind, AY, kw in [("ce", fc, "chi", S.Ae, {}), ("co", fc, "chi", S.Ao, {}), ("A", fA, "Y", None, {})]:
        Y0, Y1, hist, corr = match(S, f, TM, kind, AY=AY, corr0=c0.get(name))
        out[name] = (Y0, Y1)
        cors[name] = corr
        meta[name] = hist
        print("match D=%d h=%g %s: iterations %d, last residual %.2e, %.0f s" % (D, h, name, len(hist), hist[-1], time.time() - t0), flush=True)
    chi = (out["ce"][0], out["ce"][1], out["co"][0], out["co"][1])
    Y0, Y1, hist, corr = match(S, fN, TM, "Y", ssign=1.0, chi=chi, corr0=c0.get("N"))
    out["N"], cors["N"], meta["N"] = (Y0, Y1), corr, hist
    print("match D=%d h=%g N: iterations %d, last residual %.2e, %.0f s" % (D, h, len(hist), hist[-1], time.time() - t0), flush=True)
    np.savez(os.path.join(cache, "match_D%d_h%g.npz" % (D, h)), **{k + "0": v[0] for k, v in out.items()}, **{k + "1": v[1] for k, v in out.items()})
    np.savez(os.path.join(cache, "corr_D%d_h%g.npz" % (D, h)), **cors)
    json.dump(meta, open(os.path.join(cache, "meta_D%d_h%g.json" % (D, h)), "w"))


# ------------------------------------------------------------------ responses (unit amplitudes) from the matched data
def load(D, h, cache):
    m = np.load(os.path.join(cache, "match_D%d_h%g.npz" % (D, h)))
    return {k: (m[k + "0"], m[k + "1"]) for k in ("ce", "co", "A", "N")}


def responses(D, h, cache, tmax=TM):
    n = D - 2
    S = Setup(n, h, TM, {4: 1.397, 5: 2.985}[D])
    d = load(D, h, cache)
    chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
    proj = not mu("no_projection")
    R = dict(S=S)
    R["A"] = evolve(S, *d["A"], None, tmax, project=proj, rec_c=True)
    R["N"] = evolve(S, *d["N"], chi, tmax, ssign=1.0, project=proj, rec_c=True)
    R["Nflip"] = evolve(S, *d["N"], chi, tmax, ssign=-1.0, project=proj, rec_c=True)
    R["Ndata"] = evolve(S, *d["N"], None, tmax, project=proj, rec_c=True)
    return R


def t2_correction(S, R, tmax):
    """Y_T2(t) - Y_T1(t) at the throat: minus the growing mode's amplitude the tuned solution has, sum over t_k > t of exp(W (t - t_k)) c_k, times v(0)"""
    c = R["c"]
    dt = S.dt
    tk = (np.arange(len(c)) + 1) * dt
    v0 = (9 * S.v[0] - S.v[1]) / 8
    t = np.arange(0, tmax + 1e-9, 0.1)
    sg = -1.0 if mu("t2_sign") else 1.0
    out = np.empty_like(t)
    for i, ti in enumerate(t):
        m = tk > ti
        out[i] = -sg * v0 * np.sum(np.exp(S.W * (ti - tk[m])) * c[m])
    return out


def lam_inf(S, R):
    tk = (np.arange(len(R["c"])) + 1) * S.dt
    return float(R["c_init"] + np.sum(np.exp(-S.W * tk) * R["c"]))


def richardson(ya, yb):
    return (4 * yb - ya) / 3


# ------------------------------------------------------------------ estimators (#255's)
def local_speed(t, Y, win=0.5):
    v = np.full_like(Y, np.nan)
    k = int(round(win / (t[1] - t[0])))
    for i in range(k, len(t) - k):
        v[i] = np.polyfit(t[i - k:i + k + 1], Y[i - k:i + k + 1], 1)[0]
    return v


def fit255(t, v, lo=6.5, hi=12.0):
    m = (t >= lo) & (t <= hi)
    f = lambda tt, a, c, k: a + c * np.exp(-k * (tt - lo))
    try:
        p, cov = curve_fit(f, t[m], v[m], p0=[v[m][-1], v[m][0] - v[m][-1], 0.4], maxfev=40000)
        return float(p[0]), float(p[2]), float(np.sqrt(cov[0, 0]))
    except Exception:
        return float("nan"), float("nan"), float("nan")


def mean_speed(t, Y, lo=6.5, hi=12.0):
    i, j = int(round(lo / 0.1)), int(round(hi / 0.1))
    return float((Y[j] - Y[i]) / (t[j] - t[i]))


def rate_t(t, v, tt):
    i = int(round(tt / 0.1))
    return -(np.log(abs(v[i + 5])) - np.log(abs(v[i - 5]))) * tt


def reading(t, Y):
    """the declared reading: #255's fit if it converges (kappa in [0.05, 5], se <= 25 % of the value, value > 0), else the mean speed"""
    v = local_speed(t, Y)
    a, k, se = fit255(t, v)
    ok = np.isfinite(a) and 0.05 <= k <= 5 and se <= 0.25 * abs(a) and a > 0
    return dict(fit=a, kappa=k, se=se, fit_ok=bool(ok), mean=mean_speed(t, Y), used=(a if ok else mean_speed(t, Y)), which=("fit" if ok else "mean"), v=v)


# ------------------------------------------------------------------ stages
def stage_record(cache):
    t = np.arange(0, TM + 1e-9, 0.1)
    unit = {}
    for D in (5, 4):
        ser, extra = {}, {}
        for h in (0.01, 0.005):
            if not os.path.exists(os.path.join(cache, "match_D%d_h%g.npz" % (D, h))):
                continue
            R = responses(D, h, cache)
            ser[h] = R
            print("responses D=%d h=%g done (W^2 = %.7f)" % (D, h, R["S"].w2), flush=True)
        if len(ser) < 2:
            continue
        ha, hb = 0.01, 0.005
        U = {}
        for key in ("A", "N", "Nflip", "Ndata"):
            U[key] = richardson(ser[ha][key]["th"], ser[hb][key]["th"])
            U[key + "_h1"], U[key + "_h2"] = ser[ha][key]["th"], ser[hb][key]["th"]
            U["T2_" + key] = U[key] + richardson(t2_correction(ser[ha]["S"], ser[ha][key], TM), t2_correction(ser[hb]["S"], ser[hb][key], TM))
            U["T2_" + key + "_h1"] = ser[ha][key]["th"] + t2_correction(ser[ha]["S"], ser[ha][key], TM)
            U["T2_" + key + "_h2"] = ser[hb][key]["th"] + t2_correction(ser[hb]["S"], ser[hb][key], TM)
            U["lam_" + key] = richardson(lam_inf(ser[ha]["S"], ser[ha][key]), lam_inf(ser[hb]["S"], ser[hb][key]))
        unit[D] = U
        print("unit responses D=%d: Lambda_inf (growing-mode amplitude removed, per unit A and per unit B^2): A %.5e, N %.5e, Ndata %.5e" % (D, U["lam_A"], U["lam_N"], U["lam_Ndata"]), flush=True)
        Alin = -U["lam_N"] / U["lam_A"]
        print("   A_lin*/B^2 = -Lambda_N / Lambda_A = %.5f" % Alin, flush=True)
        if D == 5:
            for fn, tx in (("throat_drift_output.txt", "p*_h 1.554973e-03"), ("throat_drift_output.txt", "p*_h 1.071568e-02")):
                pass
            p4 = [2.092898e-03, 1.662513e-03, 1.554974e-03]
            p1 = [1.123301e-02, 1.081912e-02, 1.071568e-02]
            for tx in ("1.554974e-03", "1.662513e-03", "1.071568e-02", "1.081912e-02"):
                quoted("throat_drift_output.txt", tx)
            r4 = (4 * p4[2] - p4[1]) / 3 / 0.04 ** 2
            r1 = (4 * p1[2] - p1[1]) / 3 / 0.1 ** 2
            ext = r4 - (r1 - r4) / (0.1 ** 2 - 0.04 ** 2) * 0.04 ** 2
            print("   #255's p*_h / B^2 Richardson in h (the two finest): %.5f (B = 0.04), %.5f (B = 0.1); linear in B^2 to B^2 -> 0: %.5f" % (r4, r1, ext), flush=True)
            check("TUNE-D5", abs(Alin / ext - 1) <= 0.02, "the linear tuning A_lin*/B^2 = %.5f against the B^2 -> 0 extrapolation of #255's h-extrapolated p*_h / B^2 = %.5f (bar 2 %%)" % (Alin, ext))
        else:
            quoted("throat_tail.md", "5.8719937e-4")
            quoted("throat_tail.md", "5.6939539e-4")
            ext = (4 * 5.6939539e-4 - 5.8719937e-4) / 3 / 0.02 ** 2
            check("TUNE-D4", abs(Alin / ext - 1) <= 0.02, "the linear tuning A_lin*/B^2 = %.5f against #291's p*_h / B^2 Richardson in h at B = 0.02 = %.5f (bar 2 %%)" % (Alin, ext))
    cases = [(5, 0.02), (5, 0.04), (4, 0.02)]
    sums = {}
    for D, B in cases:
        if D not in unit:
            continue
        U = unit[D]
        for hk in ((0.00354, 0.00707) if D == 5 else (0.005, 0.01)):
            A = pstar(D, B, hk)
            sg = -1.0 if mu("flip_relative") else 1.0
            for tag in ("", "T2_"):
                for hs, suf in (("R", ""), ("h1", "_h1"), ("h2", "_h2")):
                    ya, yn = U[tag + "A" + suf], U[tag + "N" + suf]
                    yfl = U[tag + "Nflip" + suf]
                    yd = U[tag + "Ndata" + suf]
                    nrm = (yfl if mu("flip_source") else yn)
                    sums[(D, B, hk, tag, hs)] = dict(Y=A * ya + sg * B ** 2 * nrm, ghost=A * ya, normal=sg * B ** 2 * nrm, flip=A * ya + B ** 2 * yfl,
                                                     rel=A * ya - B ** 2 * yn, data=sg * B ** 2 * yd, A=A)
    json.dump({"%s" % (k,): dict(A=v["A"], t=list(t[::10]), Y=list(v["Y"][::10])) for k, v in sums.items()}, open(os.path.join(cache, "record_series.json"), "w"))
    # D = 5
    if 5 in unit:
        print("\n== D = 5: the speed of the linear response over t in [6.5, 12], A = p*_h of #255 at h = 0.00354 (the finest it gives for both B), projection as #272")
        rows = {}
        for B in (0.02, 0.04):
            for part in ("Y", "ghost", "normal", "rel", "data", "flip"):
                r = reading(t, sums[(5, B, 0.00354, "", "R")][part])
                rows[(B, part)] = r
                print("   B = %.2f %-7s: fit rdot_inf %+.4e (kappa %.3f, se %.1e, %s), mean speed %+.4e, used (%s) %+.4e" % (B, part, r["fit"], r["kappa"], r["se"], "ok" if r["fit_ok"] else "not ok", r["mean"], r["which"], r["used"]), flush=True)
        target = 2.1e-4
        quoted(*RDOT255)
        v2, v4 = rows[(0.02, "Y")]["used"], rows[(0.04, "Y")]["used"]
        e = math.log(v4 / v2) / math.log(2) if v2 * v4 > 0 else float("nan")
        check("ACC1-D5", abs(v2 / target - 1) <= 0.30, "linear speed at B = 0.02 over t in [6.5, 12] (%s) = %.4e against 2.1e-4: ratio %.3f (bar 0.70 to 1.30)" % (rows[(0.02, "Y")]["which"], v2, v2 / target))
        check("ACC2-D5", np.isfinite(e) and abs(e / 2.8 - 1) <= 0.20, "B exponent between 0.02 and 0.04 = %.3f against 2.8 (bar 2.24 to 3.36)" % e)
        fl2, fl4 = rows[(0.02, "flip")]["used"], rows[(0.04, "flip")]["used"]
        ef = math.log(fl4 / fl2) / math.log(2) if fl2 * fl4 > 0 else float("nan")
        c1 = not (abs(fl2 / target - 1) <= 0.30)
        c2 = not (np.isfinite(ef) and abs(ef / 2.8 - 1) <= 0.20)
        check("CTL-flip-source-D5", c1 and c2, "S -> -S: speed %.4e (ratio %.3f), exponent %.3f; the control must fail both (fails ACC1: %s, fails ACC2: %s)" % (fl2, fl2 / target, ef, c1, c2))
        rr_ = [rows[(B, "rel")]["used"] for B in (0.02, 0.04)]
        er = math.log(rr_[1] / rr_[0]) / math.log(2) if rr_[0] * rr_[1] > 0 else float("nan")
        print("   flip the relative sign of ghost and normal parts: speed at B = 0.02 %+.4e, exponent %.3f (reported)" % (rr_[0], er), flush=True)
        # parts and the exponent
        ga, nb = rows[(0.02, "ghost")]["used"], rows[(0.02, "normal")]["used"]
        f = ga / (ga + nb) if ga + nb != 0 else float("nan")
        print("   at B = 0.02 the ghost part is %+.4e and the normal part %+.4e (ghost fraction f = %.3f); exponent of the parts: ghost %.3f, normal %.3f; the prediction e = log2(4 - 0.790 f) = %.3f" % (
            ga, nb, f, math.log(rows[(0.04, "ghost")]["used"] / ga) / math.log(2) if ga > 0 else float("nan"), math.log(rows[(0.04, "normal")]["used"] / nb) / math.log(2) if nb > 0 else float("nan"),
            math.log2(4 - 0.790 * f) if 4 - 0.790 * f > 0 else float("nan")), flush=True)
        check("PRED-D5", np.isfinite(e) and 1.9 <= e <= 2.1, "design's prediction: exponent near 2, in [1.9, 2.1] (e = log2(4 - 0.790 f) for ghost fraction f; 1.68 to 2.0 for f in [0, 1]); got %.3f" % e)
        # h dependence and the choice of p*_h
        for B in (0.02, 0.04):
            a1 = reading(t, sums[(5, B, 0.00354, "", "h1")]["Y"])["used"]
            a2 = reading(t, sums[(5, B, 0.00354, "", "h2")]["Y"])["used"]
            a3 = reading(t, sums[(5, B, 0.00707, "", "R")]["Y"])["used"]
            a4 = reading(t, sums[(5, B, 0.00354, "T2_", "R")]["Y"])["used"]
            print("   B = %.2f: speed at the linear h = 0.01, 0.005: %+.4e, %+.4e (Richardson %+.4e); with p*_h of h = 0.00707 instead: %+.4e; with the tuned (late-time subtraction, T2) projection: %+.4e" % (B, a1, a2, rows[(B, "Y")]["used"], a3, a4), flush=True)
        a1 = reading(t, sums[(5, 0.02, 0.00354, "", "h1")]["Y"])["used"]
        a2 = reading(t, sums[(5, 0.02, 0.00354, "", "h2")]["Y"])["used"]
        check("H-D5", abs(a1 - a2) <= 0.05 * abs(a2) + 1e-9, "the speed at B = 0.02 at the two linear h differs by %.1f %% (bar 5 %%)" % (100 * abs(a1 - a2) / abs(a2)))
        # exact tuning: A = A_lin*
        U = unit[5]
        Al = -U["lam_N"] / U["lam_A"]
        ytun = Al * U["T2_A"] + U["T2_N"]
        ytun4 = Al * U["A"] + U["N"]
        s_a = [reading(t, B ** 2 * ytun)["used"] for B in (0.02, 0.04)]
        print("   exactly tuned linear member A = A_lin* = %.5f B^2: speed %+.4e at B = 0.02, exponent %.3f (algebraically 2)" % (Al, s_a[0], math.log(s_a[1] / s_a[0]) / math.log(2) if s_a[0] > 0 and s_a[1] > 0 else float("nan")), flush=True)
        # the series
        print("   Y(t, 0) = r_th - 1 of the linear response, B = 0.02 and 0.04 (T1): t = 8, 10, 12: %s | %s" % (
            np.array2string(sums[(5, 0.02, 0.00354, "", "R")]["Y"][[80, 100, 120]], precision=4), np.array2string(sums[(5, 0.04, 0.00354, "", "R")]["Y"][[80, 100, 120]], precision=4)), flush=True)
    # D = 4
    if 4 in unit:
        print("\n== D = 4, B = 0.02: rate x t of the throat speed, A = p*_h of #291 at h = 0.005")
        got = {}
        for hs in ("R", "h1", "h2"):
            Y = sums[(4, 0.02, 0.005, "", hs)]["Y"]
            v = local_speed(t, Y)
            got[hs] = [rate_t(t, v, tt) for tt in (10, 12, 15)]
        for tag in ("", "T2_"):
            Y = sums[(4, 0.02, 0.005, tag, "R")]["Y"]
            v = local_speed(t, Y)
            print("   %s: v(10, 12, 15) = %s; rate x t = %s" % (tag or "T1", np.array2string(v[[100, 120, 150]], precision=4), np.array2string(np.array([rate_t(t, v, tt) for tt in (10, 12, 15)]), precision=3)), flush=True)
        for part in ("ghost", "normal", "flip", "rel"):
            Y = sums[(4, 0.02, 0.005, "", "R")][part]
            v = local_speed(t, Y)
            print("   part %-6s: v(10, 12, 15) = %s; rate x t = %s" % (part, np.array2string(v[[100, 120, 150]], precision=4), np.array2string(np.array([rate_t(t, v, tt) for tt in (10, 12, 15)]), precision=3)), flush=True)
        tg = np.array([TARGET_D4[k] for k in (10, 12, 15)])
        d = np.abs(np.array(got["R"]) - tg)
        check("ACC4-D4", bool(np.all(d <= 0.1)), "rate x t at t = 10, 12, 15 = %s against %s (bar 0.1): |diff| = %s" % (np.round(got["R"], 3), tg, np.round(d, 3)))
        vf = local_speed(t, sums[(4, 0.02, 0.005, "", "R")]["flip"])
        gf = np.array([rate_t(t, vf, tt) for tt in (10, 12, 15)])
        df = np.abs(gf - tg)
        check("CTL-flip-source-D4", bool(np.any(df > 0.1)), "S -> -S: rate x t = %s, |diff| = %s; the control must fail (some |diff| > 0.1)" % (np.round(gf, 3), np.round(df, 3)))
        dh = np.max(np.abs(np.array(got["h1"]) - np.array(got["h2"])))
        check("H-D4", dh <= 0.05, "rate x t at the two linear h differ by at most %.3f (bar 0.05): %s, %s" % (dh, np.round(got["h1"], 3), np.round(got["h2"], 3)))
    return


def kick_ref():
    """#272's stored response to the Gaussian kick (c = 3, w = 0.5) at D = 5: Y at t = 8, 10, 12, 15 from ellis_spectrum_output.txt"""
    for line in open(os.path.join(HERE, "ellis_spectrum_output.txt")):
        if line.strip().startswith("D = 5 (c=3 w=0.5"):
            return [float(m) for m in re.findall(r"t=(?:8|10|12|15): Y ([0-9.]+)", line)]
    raise RuntimeError("no D = 5 line")


def stage_planted(cache):
    print("== planted cases through the same code")
    ref = kick_ref()
    ser = {}
    for h in (0.01, 0.005):
        S = Setup(3, h, 15.0, 2.985)
        Y1 = np.exp(-((S.l - 3) / 0.5) ** 2 / 2)
        ser[h] = evolve(S, 0 * S.l, Y1, None, 15.0, project=not mu("no_projection"))["th"]
    ext = richardson(ser[0.01], ser[0.005])
    got = [ext[int(round(tt / 0.1))] for tt in (8, 10, 12, 15)]
    err = max(abs(a / b - 1) for a, b in zip(got, ref))
    check("PL-kick", err <= 5e-4, "#272's Gaussian kick at D = 5 through this driver (Richardson of h = 0.01, 0.005): Y(t, 0) at t = 8, 10, 12, 15 = %s against the stored %s; max relative difference %.1e (bar 5e-4)" % (np.round(got, 4), ref, err))
    # the ray data against dn.py's constraint solution
    n, h, N = 3, 0.01, 6000
    s, YA, YN, g = ray_data(n, 60.0)
    sol, q = dn.ellis_dense(n, 60.0)
    sg = np.arange(N + 1) * h
    r0 = np.array([sol(x / SQ2)[0] for x in sg])
    r0p = np.array([sol(x / SQ2)[1] for x in sg])
    d0 = dn.ellis_rays(n, N, h, pulses=[], eps=(-1.0, 1.0))
    gg, _ = gpulse(sg)
    for name, A, B in (("A", 1e-5, 0.0), ("B", 0.0, 0.01)):
        d = dn.ellis_rays(n, N, h, pulses=[dict(field=0, ray="+", A=A, xc=XC, w=WD), dict(field=1, ray="+", A=B, xc=XC, w=WD)], eps=(-1.0, 1.0))
        dr = d.Sp[0] - d0.Sp[0]
        Ynl = dr - r0p * r0 ** n / q * A * gg
        Ylin = A * np.interp(sg, s, YA) + B ** 2 * np.interp(sg, s, YN)
        m = sg >= 2.0
        err = np.max(np.abs(Ynl[m] - Ylin[m])) / np.max(np.abs(Ylin[m]))
        check("PL-ray-%s" % name, err <= 2e-3, "Y on the ray from dn.ellis_rays' constraint solution (A = %g, B = %g) against the linearised ODE, s in [2, 60]: max |difference| / max |Y| = %.2e (bar 2e-3)" % (A, B, err))
    # the source assembly against a static exact case (D = 4: chi' = 1 / r0^2, chi = arctan l, odd)
    errs = []
    for h in (0.02, 0.01):
        S = Setup(2, h, 10.0, 1.397)
        z = np.zeros_like(S.l)
        Sdisc = S.source(z, z, np.arctan(S.l), z, 1.0)
        Sex = -np.arctan(S.l) / (2 * S.l * np.sqrt(1 + S.l ** 2))
        m = (S.l > 0.5) & (S.l < 20)
        errs.append(np.max(np.abs(Sdisc[m] - Sex[m]) / np.abs(Sex[m])))
    order = math.log2(errs[0] / errs[1]) if errs[1] > 0 else float("nan")
    check("PL-static", errs[1] <= 1e-3 and 1.7 <= order <= 2.3, "S = -arctan l / (2 l sqrt(1 + l^2)) for the static odd field chi = arctan l at D = 4: max relative error %.2e (h = 0.02), %.2e (h = 0.01), order %.2f (bars 1e-3, [1.7, 2.3])" % (errs[0], errs[1], order))
    # matched data reproduce the ray, energy of chi conserved, the projection (T2) against a literal tuned evolution
    f5 = os.path.join(cache, "match_D5_h0.01.npz")
    if os.path.exists(f5):
        d = load(5, 0.01, cache)
        S = Setup(3, 0.01, TM, 2.985)
        s, YA, YN, g = ray_data(3, 60.0)
        mk = lambda f: (lambda t: f(np.minimum(SQ2 * np.asarray(t), 60.0)))
        tg = np.arange(0, 8.0 + 1e-9, 0.1)
        chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
        fA_, fN_ = mk(CubicSpline(s, 0.5 * YA)), mk(CubicSpline(s, 0.5 * YN))
        if mu("no_match"):
            d = dict(d)
            d["A"] = match(S, fA_, TM, "Y")[:2]
            d["N"] = match(S, fN_, TM, "Y")[:2]
        rA = evolve(S, *d["A"], None, 8.0, project=False)
        rN = evolve(S, *d["N"], chi, 8.0, ssign=1.0, project=False)
        eA = np.max(np.abs(rA["ray"][:len(tg)] - mk(CubicSpline(s, 0.5 * YA))(tg)))
        eN = np.max(np.abs(rN["ray"][:len(tg)] - mk(CubicSpline(s, 0.5 * YN))(tg)))
        scA, scN = np.max(np.abs(mk(CubicSpline(s, 0.5 * YA))(tg))), np.max(np.abs(mk(CubicSpline(s, 0.5 * YN))(tg)))
        check("PL-match", eA <= 2e-5 * max(1, scA) and eN <= 2e-5 * max(1, scN), "the cached slice data reproduce the half ray data (the even part of Y on the ray x- = 0, t <= 8) : max |difference| A-part %.1e (scale %.2f), N-part %.1e (scale %.2f); bar 2e-5 of the scale" % (eA, scA, eN, scN))
        # energy of chi: a compact pulse (the matched data carry a tail far outside the wedge, which is not a physical energy)
        gz = lambda x: np.exp(-((x - 5.0) / 0.5) ** 2)
        c0 = (gz(S.l), 0 * S.l, gz(S.l), 0 * S.l)
        en = lambda ce, cet, co, cot: S.h * np.sum(S.rn * (cet ** 2 + cot ** 2 + S.dl(ce, 1.0) ** 2 + S.dl(co, -1.0) ** 2))
        rc = evolve(S, 0 * S.l, 0 * S.l, c0, 12.0, ssign=1.0, project=False)
        E0, E1 = en(*c0), en(*rc["chi"])
        check("PL-energy", abs(E1 / E0 - 1) <= 1e-3, "the normal field's energy int r^n (chi_t^2 + chi_l^2) dl for a compact pulse at t = 12 against t = 0, even and odd parts, same loop: relative change %.3e (bar 1e-3)" % abs(E1 / E0 - 1))
        # T2 against a literal tuned evolution
        R = responses(5, 0.01, cache, tmax=14.0)
        t = np.arange(0, 14.0 + 1e-9, 0.1)
        lA, lN = lam_inf(R["S"], R["A"]), lam_inf(R["S"], R["N"])
        Al = -lN / lA
        T2 = Al * (R["A"]["th"] + t2_correction(R["S"], R["A"], 14.0)) + (R["N"]["th"] + t2_correction(R["S"], R["N"], 14.0))
        uA = evolve(S, *d["A"], None, 8.0, project=False)["th"]
        uN = rN["th"]
        lit = Al * uA + uN
        m = (t >= 1.0) & (t <= 8.0)
        err = np.max(np.abs(T2[:len(lit)][m[:len(lit)]] - lit[m[:len(lit)]])) / np.max(np.abs(lit[m[:len(lit)]]))
        check("PL-tuned", err <= 2e-3, "the tuned (late-time subtraction) response against a literal unprojected evolution of A_lin* y_A + y_N (A_lin* = %.5f, Lambda_inf = %.2e, %.2e), t in [1, 8]: max relative difference %.2e (bar 2e-3; the run is truncated at t = 14, T2's sum needs t_k >> t)" % (Al, lA, lN, err))


def nl_series(n, h, A, B, tmax):
    import throat_locus as tl
    smax = int(tmax * SQ2 / h)
    d = dn.ellis_rays(n, smax, h, pulses=[dict(field=0, ray="+", A=A, xc=XC, w=WD), dict(field=1, ray="+", A=B, xc=XC, w=WD)], eps=(-1.0, 1.0))
    L = tl.sweep(d, smax=smax, stop=False, need_loc=True)
    tg = np.arange(3.0, tmax - 0.5 + 1e-9, 0.05)
    t_, r_ = np.array(L["t"]), np.array(L["r"]) - 1.0
    ok = np.isfinite(r_) & np.isfinite(t_)
    return tg, np.interp(tg, t_[ok], r_[ok])


def stage_nonlin(cache, amp, hs):
    print("== small amplitude against dn.py (D = 5, the throat radius r_th(t) - 1 on #225's locus)")
    hs = [float(x) for x in hs.split(",")]
    lin = {}
    for h in (0.01, 0.005):
        S = Setup(3, h, TM, 2.985)
        d = load(5, h, cache)
        chi = (d["ce"][0], d["ce"][1], d["co"][0], d["co"][1])
        sg = -1.0 if mu("flip_source") else 1.0
        lin[h] = (evolve(S, *d["A"], None, 9.0, project=False)["th"], evolve(S, *d["N"], chi, 9.0, ssign=sg, project=False)["th"])
    yA = richardson(lin[0.01][0], lin[0.005][0])
    yN = richardson(lin[0.01][1], lin[0.005][1])
    tl_ = np.arange(0, 9.0 + 1e-9, 0.1)
    print("   linear unprojected y_A(t) (per unit A), y_N(t) (per unit B^2) at t = 4, 5, 6, 7, 8: %s | %s" % (np.array2string(yA[[40, 50, 60, 70, 80]], precision=3), np.array2string(yN[[40, 50, 60, 70, 80]], precision=4)), flush=True)
    win = (4.0, 5.5)
    nlA, nlN = {}, {}
    for h in hs:
        tp, rp_ = nl_series(3, h, amp, 0.0, 9.0)
        _, rm_ = nl_series(3, h, -amp, 0.0, 9.0)
        _, r0_ = nl_series(3, h, 0.0, 0.0, 9.0)
        nlA[h] = ((rp_ - rm_) / (2 * amp), (rp_ + rm_) / 2 - r0_)
        _, r1 = nl_series(3, h, 0.0, 0.02, 9.0)
        _, r2 = nl_series(3, h, 0.0, 0.04, 9.0)
        f1, f2 = (r1 - r0_) / 0.0004, (r2 - r0_) / 0.0016
        nlN[h] = ((0.0016 * f1 - 0.0004 * f2) / 0.0012, (f2 - f1) / 0.0012)
    m = (tp >= win[0]) & (tp <= win[1])
    for name, nl, ref_, tolr, tolf in (("A", nlA, yA, 0.01, 0.05), ("N", nlN, yN, 0.05, 0.10)):
        ref = np.interp(tp, tl_, ref_)
        fine, coarse = nl[hs[-1]][0], nl[hs[0]][0]
        rich = (4 * fine - coarse) / 3
        e_f = np.max(np.abs(fine[m] - ref[m]) / np.abs(ref[m]))
        e_c = np.max(np.abs(coarse[m] - ref[m]) / np.abs(ref[m]))
        e_r = np.max(np.abs(rich[m] - ref[m]) / np.abs(ref[m]))
        k = [int(round((x - 3.0) / 0.05)) for x in (4.0, 4.5, 5.0, 5.5)]
        print("   NL-%s: nonlinear (h = %.5f, %.5f, Richardson) against linear at t = 4, 4.5, 5, 5.5:\n      coarse %s\n      fine   %s\n      rich   %s\n      linear %s\n      second part (%s) at t = 5: %.3e" % (
            name, hs[0], hs[-1], np.round(coarse[k], 4), np.round(fine[k], 4), np.round(rich[k], 4), np.round(ref[k], 4), "A^2 / the even part" if name == "A" else "the B^2 slope", nl[hs[-1]][1][k[2]]), flush=True)
        check("NL-%s" % name, e_r <= tolr and e_f <= tolf and e_f <= e_c, "%s, D = 5, t in %s: max relative difference of the Richardson combination of the two h %.3e (bar %g), of the finest h %.3e (bar %g), of the coarse h %.3e (the finest must be no larger)" % (
            "ghost-only, A = +-%g, odd part of r_th - 1 over 2A" % amp if name == "A" else "normal-only, B = 0.02, 0.04, [r_th(B) - r_th(0)]/B^2 extrapolated to B^2 -> 0", win, e_r, tolr, e_f, tolf, e_c))


def main():
    global MUTATE
    args = [a for a in sys.argv[1:]]
    stage = args[0]
    kw = {a.split("=")[0]: a.split("=", 1)[1] for a in args[1:] if a.startswith("--") and "=" in a}
    if "--mutate" in kw:
        MUTATE = kw["--mutate"]
        assert MUTATE in MUTATIONS, MUTATE
    rev = subprocess.run(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    print("pulse_response.py %s  base %s  mutate=%s  numpy %s" % (stage, rev, MUTATE, np.__version__), flush=True)
    cache = kw.get("--cache", "/tmp/pr_cache")
    os.makedirs(cache, exist_ok=True)
    if stage == "sym":
        stage_sym()
    elif stage == "match":
        stage_match(int(kw["--D"]), float(kw["--h"]), cache, kw.get("--corr0"))
    elif stage == "record":
        stage_record(cache)
    elif stage == "planted":
        stage_planted(cache)
    elif stage == "nonlin":
        stage_nonlin(cache, float(kw.get("--amp", "2e-4")), kw.get("--hs", "0.00707107,0.00353553"))
    bad = [n for n, ok in RESULTS if not ok]
    print("\n%d checks, %d pass, %d fail%s" % (len(RESULTS), len(RESULTS) - len(bad), len(bad), (": " + ", ".join(bad)) if bad else ""))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
