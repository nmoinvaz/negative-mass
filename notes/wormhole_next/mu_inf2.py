#!/usr/bin/env python3
"""mu_inf, second attempt (notes/wormhole_next/mu_inf2.md, #33).

    python3 mu_inf2.py --stage=noise [--mutate=bump_point]
    python3 mu_inf2.py --stage=diagnose
    python3 mu_inf2.py --stage=plants [--round=1|2] [--mutate=...]
    python3 mu_inf2.py --stage=range
    python3 mu_inf2.py --stage=range_v
    python3 mu_inf2.py --stage=bias
    python3 mu_inf2.py --stage=real --candidate=<id> [--mutate=skip_gate]

This file holds the stages in the order they were written. The design and pass criteria are in mu_inf2.md.

Stage noise: how smooth the real data are. It fits low-degree polynomials to subsets of the records and prints the
residual at each point. It never extrapolates and never prints a fitted limit. The noise model of the
planted test is two constants, NOISE_LO and NOISE_HI. Each must bound the largest residual of its records and be at
most twice it; the stage exits 1 if not. Mutations: bump_point (one record moved by 1e-4), noise_lo_x10.
"""
import os
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 50

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mu_inf import load  # noqa: E402  (the selection rule of mu_inf.py: mode 1, unplanted, D >= 16, ratio < 1e-4)

RECORDS = [os.path.join(HERE, f) for f in ("ghost_mu.jsonl", "ghost_mu2.jsonl")]
NOISE_LO = 1e-7  # sigma of the records at D <= D_SPLIT
NOISE_HI = 8e-6  # sigma of the records at D >= D_SPLIT
D_SPLIT = 62.0


def data():
    D, y = load(RECORDS, 16.0, 1e-4)
    return D, y


def smooth_residuals(D, y, sel, deg):
    """residuals of a degree-deg polynomial in t = 1/(D - 2), fitted to the records `sel`, at all those records"""
    t = 1.0 / (D - 2.0)
    tt = t[sel]
    x = (tt - tt.mean()) / (tt.max() - tt.min())
    c = np.polyfit(x, y[sel], deg)
    return y[sel] - np.polyval(c, x)


def stage_noise(mutate):
    D, y = data()
    noise_lo, noise_hi = NOISE_LO, NOISE_HI
    if mutate == "bump_point":
        y = y.copy()
        y[list(D).index(60.002)] += 1e-4
    elif mutate == "noise_lo_x10":
        noise_lo *= 10
    print(f"data: {len(D)} records, D = {[float(d) for d in D]}")
    lo = D <= 60.1
    hi = D >= 67.0
    r5 = smooth_residuals(D, y, lo, 5)
    print("D <= 60 about its own degree-5 polynomial in 1/n (8 points, 2 degrees of freedom):")
    for d, r in zip(D[lo], r5):
        print(f"    D = {d:8.4f}  residual {r:+.2e}")
    s45 = D >= 45.0
    r4 = smooth_residuals(D, y, s45, 4)
    print("D >= 45 about the degree-4 polynomial fitted to them (8 points, 3 degrees of freedom):")
    for d, r in zip(D[s45], r4):
        print(f"    D = {d:8.4f}  residual {r:+.2e}")
    for deg in (3, 5, 6):
        r = smooth_residuals(D, y, D >= 45.0, deg) if deg < 6 else smooth_residuals(D, y, np.ones(len(D), bool), deg)
        top = r[-3:]
        print(f"the three highest D about a degree-{deg} polynomial fitted to {'D >= 45' if deg < 6 else 'all'}: "
              f"{', '.join(f'{v:+.1e}' for v in top)}")
    lo_max = float(np.abs(r5).max())
    hi_max = float(np.abs(r4[D[s45] >= 67.0]).max())
    print(f"model NOISE_LO {noise_lo:.1e} must lie in [{lo_max:.2e}, {2 * lo_max:.2e}], NOISE_HI {noise_hi:.1e} "
          f"in [{hi_max:.2e}, {2 * hi_max:.2e}] (it bounds the largest residual and is at most twice it)")
    ok = (lo_max <= noise_lo <= 2 * lo_max) and (hi_max <= noise_hi <= 2 * hi_max)
    print(f"{'PASS' if ok else 'FAIL'}  the data give the noise model's two constants")
    return 0 if ok else 1


EXT_SIGMA = None  # sigma of records beyond the real grid (D > 71), set by the range stage only


def sigma_of(D):
    """the noise model: NOISE_LO below D_SPLIT, NOISE_HI above; records beyond the real grid take EXT_SIGMA"""
    D = np.asarray(D)
    s = np.where(D < D_SPLIT, NOISE_LO, NOISE_HI)
    if EXT_SIGMA is not None:
        s = np.where(D > 71.0, EXT_SIGMA, s)
    return s


def wls(A, y, sig):
    """weighted least squares for y = A c with weights 1/sig, in 50-digit arithmetic: the coefficients"""
    Am = mp.matrix(A.tolist())
    W = mp.diag([mp.mpf(1) / mp.mpf(float(s)) ** 2 for s in sig])
    c = mp.lu_solve(Am.T * W * Am, Am.T * W * mp.matrix([float(v) for v in y]))
    return np.array([float(v) for v in c])


# the plant families: basis functions of t = 1/n, n = D - 2. The last one of T2, T4 and T5 is the one outside the
# polynomial class (index NONCLASS); the others are t .. t^4.
POLE_T = 0.12  # pole at t = -0.12, n = -8.3
FAMILY = {
    "T1": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 5],
    "T2": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 2 * np.log(1 / t)],
    "T4": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 3 / (1 + t / POLE_T)],
    "T5": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 2.5],
}
FAMILY.update({
    "V1": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 1.5],
    "V2": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 4, lambda t: t ** 3 / (1 + t / 0.06)],
    "V3": [lambda t: t, lambda t: t ** 2, lambda t: t ** 3, lambda t: t ** 2.5, lambda t: t ** 2 * np.log(1 / t)],
})
LIMITS = (-0.98, -1.00, -1.02)
V_LIMITS = (-0.98, -0.99, -1.00, -1.01, -1.02)
FORCED = 1e-3  # the non-class term, when forced, is +-FORCED at the lowest D


def plant(fam, L0, D, y, sig, forced=0.0):
    """the model L0 + sum c_j phi_j(t) fitted (weights 1/sig) to the real y with L0 held; with `forced` != 0 the
    non-class term is held at forced * phi(t) / phi(t_max) and the other four are fitted. Returns the model on D."""
    t = 1.0 / (D - 2.0)
    phis = FAMILY[fam]
    cols = np.stack([f(t) for f in phis], 1)
    if forced == 0.0:
        c = wls(cols, y - L0, sig)
        return L0 + cols @ c
    nc = cols[:, 4] * forced / cols[np.argmax(t), 4]
    c = wls(cols[:, :4], y - L0 - nc, sig)
    return L0 + cols[:, :4] @ c + nc


def plants(D, y):
    """name -> (family, L0, forced, clean model values). T1 once per limit, T2/T4/T5 refitted and forced +-"""
    sig = sigma_of(D)
    out = {}
    for fam in ("T1", "T2", "T4", "T5"):
        for L0 in LIMITS:
            out[f"{fam}r@{L0:+.2f}"] = (fam, L0, 0.0, plant(fam, L0, D, y, sig))
            if fam != "T1":
                for sg in (1, -1):
                    out[f"{fam}f{'+' if sg > 0 else '-'}@{L0:+.2f}"] = (fam, L0, sg * FORCED, plant(fam, L0, D, y, sig, sg * FORCED))
    return out


def stage_diagnose():
    import mu_inf as old

    D, y = data()
    n = D - 2.0
    sig = sigma_of(D)
    print(f"data: {len(D)} records, D = {[float(d) for d in D]}")
    print("\nthe old estimator's nine fits (terms to 1/n^k, from the record `start`) on its own planted T1 models "
          "(unweighted 5-term fits to the real data, L held, no noise):")
    for L0 in (-1.00, -0.98, -1.02):
        _, c, res = old.fit(n, y, 5, L=L0)
        syn = L0 + sum(c[j - 1] * n ** -j for j in range(1, 6))
        mid, half, Ls = old.estimate(D, syn)
        print(f"  L0 {L0:+.2f}: midpoint {mid:+.5f} half-range {half:.5f}; max residual of the plant to the data {res:.1e}")
        print("      " + "  ".join(f"k{k}/D{d:.0f}:{L:+.4f}" for k, d, L, _ in Ls))
        _, c5, _ = old.fit(n, syn, 5)
        _, c6, _ = old.fit(n, syn, 6)
        print(f"      free 5-term fit {old.fit(n, syn, 5)[0]:+.6f}, free 6-term fit {old.fit(n, syn, 6)[0]:+.6f}")
    print("\nhow far apart the three T1 models are (weighted by the noise model, so in sigma units), and how large the "
          "misfit is when one is fitted with the limit of another held (5 terms):")
    t = 1.0 / n
    cols = np.stack([t ** j for j in range(1, 6)], 1)
    models = {L0: plant("T1", L0, D, y, sig) for L0 in LIMITS}
    for La in LIMITS:
        for Lb in LIMITS:
            if La == Lb:
                continue
            c = wls(cols, models[La] - Lb, sig)
            r = models[La] - Lb - cols @ c
            print(f"  model {La:+.2f} fitted with limit {Lb:+.2f}: max |residual| {np.abs(r).max():.2e}, "
                  f"max |residual|/sigma {np.abs(r / sig).max():.1f}, chi^2 {float(((r / sig) ** 2).sum()):.3g}")
    print("\nthe plants (residual of each to the real data):")
    for name, (fam, L0, forced, m) in plants(D, y).items():
        r = m - y
        print(f"  {name:12s} max |resid| {np.abs(r).max():.2e}  max |resid|/sigma {np.abs(r / sig).max():8.1f}")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# the planted test (mu_inf2.md sections 3 to 6)
# ---------------------------------------------------------------------------------------------------------------
UT = 0.07  # scale of t in the float64 fits and in the priors
NDRAW = 21
SEED = 33
SHIFT = -0.05


def plant_set(D, y):
    """24 plants: family x limit x fit rule (w weighted, u unweighted), the clean model on D; then the T3 control"""
    sig = sigma_of(D)
    out = {}
    for fam in ("T1", "T2", "T4", "T5"):
        for rule in ("w", "u"):
            for L0 in LIMITS:
                s = sig if rule == "w" else np.ones_like(sig)
                out[f"{fam}{rule}@{L0:+.2f}"] = (fam, L0, plant(fam, L0, D, y, s))
    return out


def plant_eval(fam, L0, D0, y0, sig0, Dnew):
    """the plant of (fam, L0) fitted to the real records (D0, y0), evaluated at Dnew"""
    cols0 = np.stack([f(1.0 / (D0 - 2.0)) for f in FAMILY[fam]], 1)
    c = wls(cols0, y0 - L0, sig0)
    colsn = np.stack([f(1.0 / (Dnew - 2.0)) for f in FAMILY[fam]], 1)
    return L0 + colsn @ c


def plant_set_ext(D0, y0, Dnew):
    """the 24 plants of plant_set, evaluated at Dnew, and the T3 control"""
    sig0 = sigma_of(D0)
    out = {}
    for fam in ("T1", "T2", "T4", "T5"):
        for rule in ("w", "u"):
            for L0 in LIMITS:
                s0 = sig0 if rule == "w" else np.ones_like(sig0)
                out[f"{fam}{rule}@{L0:+.2f}"] = (fam, L0, plant_eval(fam, L0, D0, y0, s0, Dnew))
    m = plant_eval("T1", -1.00, D0, y0, sig0, Dnew)
    return out, (-1.00 + SHIFT, m + SHIFT)


def plant_set_v(D, y):
    """the 15 held-out plants (families V1 to V3, five limits, weighted fit)"""
    sig = sigma_of(D)
    out = {}
    for fam in ("V1", "V2", "V3"):
        for L0 in V_LIMITS:
            out[f"{fam}w@{L0:+.2f}"] = (fam, L0, plant(fam, L0, D, y, sig))
    return out


def control(D, y, shift):
    """T3: the T1w model at -1.00, shifted by `shift` at every point; its truth is -1.00 + shift"""
    m = plant("T1", -1.00, D, y, sigma_of(D))
    return -1.00 + shift, m + shift


class Lin:
    """fixed-order polynomial fit L + sum c_j t^j (exponents `exps`) on the records with D >= start, weights 1/sigma^2.
    The weights of L, the hat matrix and the noise of L are computed in 50-digit arithmetic and kept as float64."""

    def __init__(self, D, start, k, exps=None, perturb=False):
        sig = sigma_of(D)
        self.sel = D >= start - 1e-9
        self.k = k
        t = 1.0 / (D[self.sel] - 2.0)
        s = sig[self.sel]
        exps = list(range(0, k + 1)) if exps is None else exps
        A = mp.matrix([[mp.mpf(float(tt)) ** e for e in exps] for tt in t])
        W = mp.diag([mp.mpf(1) / mp.mpf(float(v)) ** 2 for v in s])
        Li = (A.T * W * A) ** -1
        G = Li * A.T * W
        self.w = np.array([float(v) for v in G[0, :]])
        self.H = np.array([[float(v) for v in row] for row in (A * G).tolist()])
        self.sigL = float(mp.sqrt(Li[0, 0]))
        self.s = s
        Aw = np.stack([(t / UT) ** e for e in exps], 1) / s[:, None]
        P = np.linalg.pinv(Aw)
        self.w64 = P[0] / s
        if perturb:
            self.w64 = self.w64.copy()
            self.w64[3] *= 1 + 1e-6

    def L(self, y):
        return float(self.w @ y[self.sel])

    def chi2(self, y):
        """chi^2 of the fit to the records it used, and its degrees of freedom"""
        yy = y[self.sel]
        return float((((yy - self.H @ yy) / self.s) ** 2).sum()), int(self.sel.sum()) - (self.k + 1)

    def loo(self, y):
        yy = y[self.sel]
        e = (yy - self.H @ yy) / (1.0 - np.diag(self.H))
        return float(((e / self.s) ** 2).sum())


_cache = {}


def lin(D, start, k, exps=None, perturb=False):
    key = (tuple(D), start, k, tuple(exps) if exps else None, perturb)
    if key not in _cache:
        _cache[key] = Lin(D, start, k, exps, perturb)
    return _cache[key]


def nbr_orders(m, k):
    """neighbor orders of k that a fit on m records allows (dof >= 1, k >= 2)"""
    return [j for j in (k - 1, k + 1) if 2 <= j <= m - 2]


def fixed_order(start, k):
    def f(D, y):
        c = lin(D, start, k)
        m = int(c.sel.sum())
        Lk = c.L(y)
        rng = max([abs(Lk - lin(D, start, j).L(y)) for j in nbr_orders(m, k)] or [0.0])
        return Lk, rng + 2 * c.sigL
    return f


def cv_order(D, y):
    ks = range(3, 8)
    ks = [k for k in ks if k <= int((D >= 0).sum()) - 2]
    scores = [lin(D, 0.0, k).loo(y) for k in ks]
    k = ks[int(np.argmin(scores))]
    c = lin(D, 0.0, k)
    Lk = c.L(y)
    rng = max([abs(Lk - lin(D, 0.0, j).L(y)) for j in (k - 1, k + 1) if j in ks] or [0.0])
    return Lk, rng + 2 * c.sigL


def stack_mean(D, y):
    cs = [lin(D, 0.0, k) for k in (4, 5, 6)]
    Ls = [c.L(y) for c in cs]
    w = sum(c.w for c in cs) / 3.0
    sigL = float(np.sqrt(((w * cs[0].s) ** 2).sum()))
    return sum(Ls) / 3.0, 0.5 * (max(Ls) - min(Ls)) + 2 * sigL


def pade_fit(D, y, p, q):
    """L = a0 of (a0 + .. + a_p u^p) / (1 + b_1 u + .. + b_q u^q), u = t / UT, weighted least squares from the
    linearized (Levy) fit. Returns L and its noise from the Jacobian."""
    from scipy.optimize import least_squares

    t = 1.0 / (D - 2.0)
    u = t / UT
    s = sigma_of(D)
    # linearized: y (1 + sum b u^j) - sum a u^i = 0  =>  y = sum a u^i - y sum b u^j
    M = np.concatenate([np.stack([u ** i for i in range(p + 1)], 1), np.stack([-y * u ** j for j in range(1, q + 1)], 1)], 1)
    x0 = np.linalg.lstsq(M / s[:, None], y / s, rcond=None)[0]

    def res(x):
        a, b = x[: p + 1], x[p + 1:]
        num = sum(a[i] * u ** i for i in range(p + 1))
        den = 1.0 + sum(b[j - 1] * u ** j for j in range(1, q + 1))
        return (num / den - y) / s

    r = least_squares(res, x0, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    cov = np.linalg.pinv(r.jac.T @ r.jac)
    return float(r.x[0]), float(np.sqrt(abs(cov[0, 0]))), float(2 * r.cost)


def pade(D, y):
    L, sL, _ = pade_fit(D, y, 3, 3)
    others = [pade_fit(D, y, 4, 2)[0], pade_fit(D, y, 3, 2)[0]]
    return L, max(abs(L - o) for o in others) + 2 * sL


class EB:
    """degree-9 polynomial in u = t / UT, c_j ~ N(0, (a b^j)^2), L ~ N(0, 10^2); (a, b) by the largest marginal
    likelihood on a fixed grid. Everything linear in y at fixed (a, b) is kept as float64 from 50-digit arithmetic."""
    DEG = 9
    A_GRID = (0.03, 0.1, 0.3, 1.0, 3.0, 10.0)
    B_GRID = (0.3, 0.5, 0.7, 1.0, 1.4, 2.0)

    def __init__(self, D):
        t = 1.0 / (D - 2.0)
        s = sigma_of(D)
        self.s = s
        A = mp.matrix([[(mp.mpf(float(tt)) / mp.mpf(UT)) ** e for e in range(self.DEG + 1)] for tt in t])
        W = mp.diag([mp.mpf(1) / mp.mpf(float(v)) ** 2 for v in s])
        self.pts = []
        for a in self.A_GRID:
            for b in self.B_GRID:
                pv = [mp.mpf(100)] + [(mp.mpf(a) * mp.mpf(b) ** j) ** 2 for j in range(1, self.DEG + 1)]
                Lam = A.T * W * A + mp.diag([1 / v for v in pv])
                Li = Lam ** -1
                G = Li * A.T * W
                Bm = np.array([[float(v) for v in row] for row in G.tolist()])
                H = np.array([[float(v) for v in row] for row in (A * G).tolist()])
                logdet = float(sum(mp.log(v) for v in mp.eigsy(Lam, eigvals_only=True)) + sum(mp.log(v) for v in pv))
                self.pts.append((a, b, Bm, H, float(mp.sqrt(Li[0, 0])), logdet, np.array([float(1 / v) for v in pv])))

    def __call__(self, y):
        best = None
        for a, b, Bm, H, sL, logdet, pinv in self.pts:
            r = (y - H @ y) / self.s
            beta = Bm @ y
            score = -0.5 * (float((r ** 2).sum()) + float((beta ** 2 * pinv).sum())) - 0.5 * logdet
            if best is None or score > best[0]:
                best = (score, float(beta[0]), sL)
        return best[1], 2 * best[2]


_eb = {}


def eb(D, y):
    key = tuple(D)
    if key not in _eb:
        _eb[key] = EB(D)
    return _eb[key](y)


def old_estimator(D, y):
    import mu_inf as old

    mid, half, _ = old.estimate(D, y)
    return mid, half


def candidates():
    c = {"C0": old_estimator}
    for k in (4, 5, 6, 7):
        c[f"C1k{k}"] = fixed_order(0.0, k)
    for k in (4, 5, 6):
        c[f"C2k{k}"] = fixed_order(20.0, k)
    for k in (4, 5):
        c[f"C3k{k}"] = fixed_order(30.0, k)
    c["C4"] = cv_order
    c["C5"] = stack_mean
    c["C6"] = pade
    c["C7"] = eb
    return c


def fixed_order_x(start, k, factor=1.0, fixed=None):
    """a fixed-order fit with a bar of factor times the neighbor-order range plus twice the noise, or a fixed bar"""
    def f(D, y):
        c = lin(D, start, k)
        m = int(c.sel.sum())
        Lk = c.L(y)
        rng = max([abs(Lk - lin(D, start, j).L(y)) for j in nbr_orders(m, k)] or [0.0])
        return Lk, (fixed if fixed is not None else factor * rng + 2 * c.sigL)
    return f


def candidates2():
    return {"R1": fixed_order_x(0.0, 6, factor=2.0), "R2": fixed_order_x(20.0, 5, factor=2.0),
            "R3": fixed_order_x(0.0, 6, fixed=0.01), "R4": fixed_order_x(20.0, 5, fixed=0.01)}


BASE_OF = {"R1": "C1k6", "R2": "C2k5", "R3": "C1k6", "R4": "C2k5"}

LINEAR = [(f"C1k{k}", 0.0, k) for k in (4, 5, 6, 7)] + [(f"C2k{k}", 20.0, k) for k in (4, 5, 6)] + \
         [(f"C3k{k}", 30.0, k) for k in (4, 5)]


def draws(clean, sig, index, noise_scale):
    """21 data sets: the clean model, then 20 with Gaussian noise of the model's size"""
    rng = np.random.default_rng(SEED + index)
    out = [clean.copy()]
    for _ in range(NDRAW - 1):
        out.append(clean + noise_scale * sig * rng.standard_normal(len(clean)))
    return out


def run_plants(D, plants_, ctrl, names, mutate, seed0=SEED):
    """for every candidate: per plant arrays of estimate and bar over the draws, and the control (if any)"""
    sig = sigma_of(D)
    nscale = 30.0 if mutate == "noise_x30" else 1.0
    cands = {**candidates(), **candidates2()}
    results = {}
    for cid in names:
        f = cands[cid]
        res = {}
        for ip, (pname, (fam, L0, clean)) in enumerate(plants_.items()):
            truth = L0 + (0.03 if mutate == "shift_plant" and fam == "T2" else 0.0)
            Ls, bars = [], []
            for yy in draws(clean, sig, ip + seed0 - SEED, nscale):
                try:
                    L, bar = f(D, yy)
                except Exception:  # a failed fit counts as a failure of the rules
                    L, bar = float("nan"), float("nan")
                Ls.append(L + (0.02 if mutate == "bias_est" else 0.0))
                bars.append(bar * (0.01 if mutate == "bar_x001" else 1.0))
            res[pname] = (fam, truth, np.array(Ls), np.array(bars))
        if ctrl is not None:
            Ls, bars = [], []
            for yy in draws(ctrl[1], sig, len(plants_) + seed0 - SEED, nscale):
                try:
                    L, bar = f(D, yy)
                except Exception:
                    L, bar = float("nan"), float("nan")
                Ls.append(L + (0.02 if mutate == "bias_est" else 0.0))
                bars.append(bar)
            res["T3"] = ("T3", ctrl[0], np.array(Ls), np.array(bars))
        results[cid] = res
    return results


def m1_check(D, y, names, mutate):
    """P5 / M1: the 50-digit and the float64 weights give the same L on every plant (noiseless)"""
    plants_ = plant_set(D, y)
    worst = {}
    for cid, start, k in LINEAR:
        if cid not in names:
            continue
        c = lin(D, start, k, perturb=(mutate == "perturb_w"))
        w = 0.0
        for fam, L0, clean in plants_.values():
            w = max(w, abs(float(c.w @ clean[c.sel]) - float(c.w64 @ clean[c.sel])))
        worst[cid] = w
    return worst


def exact_recovery(D, y, mutate):
    """E1: the noiseless T1 plants through the in-class k = 5 fit return L0 to 1e-9"""
    exps = [0, 2, 3, 4, 5, 6] if mutate == "free_exponent" else None
    c = Lin(D, 0.0, 5, exps)
    worst = 0.0
    for name, (fam, L0, clean) in plant_set(D, y).items():
        if fam == "T1":
            worst = max(worst, abs(c.L(clean) - L0))
    return worst


def verdict(res):
    """the rules P1 to P4 for one candidate's results; returns the numbers and the four flags"""
    graded = [(n, v) for n, v in res.items() if v[0] in ("T2", "T4", "T5")]
    t1 = [(n, v) for n, v in res.items() if v[0] == "T1"]

    def worst(items):
        w = 0.0
        for n, (fam, L0, L, bar) in items:
            e = np.abs(L - L0)
            w = np.nan if np.isnan(e).any() else max(w, float(e.max()))
            if np.isnan(w):
                return w
        return w

    w1, w2 = worst(graded), worst(t1)
    p1 = bool(w1 <= 0.01)
    p2 = bool(w2 <= 0.01)
    c = res["T3"]
    seen = float(np.nanmin(np.abs(c[2] - (-1.00)))) if not np.isnan(c[2]).any() else float("nan")
    p3 = bool(seen >= 0.04)
    cover, medbar, p4 = [], [], True
    for n, (fam, L0, L, bar) in [(n, v) for n, v in res.items() if v[0] != "T3"]:
        cov = int((np.abs(L - L0) <= bar).sum())
        mb = float(np.median(bar))
        cover.append(cov)
        medbar.append(mb)
        if not (cov >= 20 and mb <= 0.01):
            p4 = False
    return dict(w1=w1, w2=w2, seen=seen, mincover=min(cover), maxmedbar=max(medbar), P1=p1, P2=p2, P3=p3, P4=p4)


def table_row(cid, v):
    flag = lambda b: "ok" if b else "--"
    return (f"{cid:6s} {v['w1']:9.2e} {v['w2']:9.2e} {v['seen']:8.4f} {v['mincover']:5d} {v['maxmedbar']:8.1e}   "
            f"{flag(v['P1'])} {flag(v['P2'])} {flag(v['P3'])} {flag(v['P4'])} {flag(v['P5'])}")


HEADER = (f"{'cand':6s} {'P1 worst':>9s} {'P2 worst':>9s} {'P3 seen':>8s} {'cover':>5s} {'med bar':>8s}   P1 P2 P3 P4 P5")


def worst_error(res):
    w = 0.0
    for n, (fam, L0, L, bar) in res.items():
        e = np.abs(L - L0)
        if np.isnan(e).any():
            return float("nan")
        w = max(w, float(e.max()))
    return w


LAST = {}


def stage_plants(mutate, rnd=1):
    D, y = data()
    names = list(candidates()) if rnd == 1 else list(candidates2())
    plants_ = plant_set(D, y)
    print(f"planted test, round {rnd}: {len(plants_)} plants + the T3 control, {NDRAW} draws each "
          f"(draw 0 noiseless, seeds {SEED}..), mutation: {mutate or 'none'}")
    ex = exact_recovery(D, y, mutate)
    ok_ex = ex <= 1e-9
    print(f"E1 exact recovery of the noiseless T1 plants by the in-class k = 5 fit: {ex:.2e}  "
          f"{'PASS' if ok_ex else 'FAIL'}")
    m1 = m1_check(D, y, names + sorted(set(BASE_OF.get(n, n) for n in names)), mutate)
    bad_m1 = {k: v for k, v in m1.items() if v > 1e-9}
    print("M1 50-digit against float64 weights on the plants: " + ", ".join(f"{k} {v:.1e}" for k, v in m1.items()))
    print(f"M1 {'PASS' if not bad_m1 else 'FAIL ' + str(sorted(bad_m1))}")
    results = run_plants(D, plants_, control(D, y, 0.0 if mutate == "no_shift" else SHIFT), names, mutate)
    print("\nper candidate: worst |error| over the graded out-of-class plants (P1) and the T1 plants (P2), the "
          "smallest |estimate + 1.00| on the T3 control (P3), the fewest covered draws of 21 and the largest median bar (P4)\n")
    print(HEADER)
    rows = {}
    for cid in names:
        v = verdict(results[cid])
        v["P5"] = bool(m1.get(BASE_OF.get(cid, cid), 0.0) <= 1e-9)
        rows[cid] = v
        print(table_row(cid, v))
    print("\nper plant, worst |error| over the 21 draws (the T3 control: error against its shifted truth):")
    pn = list(results[names[0]])
    print(f"{'plant':12s} " + " ".join(f"{c:>8s}" for c in names))
    for p in pn:
        line = []
        for cid in names:
            fam, L0, L, bar = results[cid][p]
            line.append(f"{float(np.abs(L - L0).max()):8.1e}")
        print(f"{p:12s} " + " ".join(line))
    if rnd == 2:
        vplants = plant_set_v(D, y)
        allnames = list(candidates()) + names
        vres = run_plants(D, vplants, None, allnames, mutate, seed0=SEED + 100)
        print(f"\nP6, the held-out plants V1 to V3 x {len(V_LIMITS)} limits, worst |error| over the draws (round-1 candidates reported, not graded):")
        print(f"{'cand':6s} {'worst':>9s} " + " ".join(f"{p.split('w@')[0] + p.split('@')[1]:>9s}" for p in vplants))
        for cid in allnames:
            w = worst_error(vres[cid])
            per = " ".join(f"{float(np.abs(vres[cid][p][2] - vres[cid][p][1]).max()):9.1e}" for p in vplants)
            print(f"{cid:6s} {w:9.2e} {per}")
            if cid in rows:
                rows[cid]["P6"] = bool(w <= 0.01)
                rows[cid]["w6"] = w
    need = ("P1", "P2", "P3", "P4", "P5") + (("P6",) if rnd == 2 else ())
    passing = [c for c in names if all(rows[c][r] for r in need)]
    ok = ok_ex and not bad_m1
    print(f"\ncandidates passing {'/'.join(need)}: {passing or 'none'}")
    if passing:
        pick = min(passing, key=lambda c: max(rows[c]["w1"], rows[c]["w2"], rows[c].get("w6", 0.0)))
        print(f"smallest worst-case error among them: {pick}")
    else:
        ok = False
    print(f"{'PASS' if ok else 'FAIL'}  planted test, round {rnd}")
    LAST.update(rows=rows, passing=passing, ok=ok)
    return 0 if ok else 1


BAR_KIND = {"R3": "an estimator range calibrated on plants (fixed at the largest plant error, rounded up)",
            "R4": "an estimator range calibrated on plants (fixed at the largest plant error, rounded up)"}
DEFAULT_KIND = "an estimator range (the difference to the neighbor orders, scaled as the candidate says) plus twice the propagated noise"


def stage_real(cid, mutate):
    """one run on the real records, only if the candidate passes the planted test of its round, rerun here first"""
    rnd = 2 if cid.startswith("R") else 1
    print(f"real-data stage for {cid}: the planted test of round {rnd} runs first\n")
    stage_plants("bias_est" if mutate == "skip_gate" else "", rnd)
    if cid not in LAST.get("passing", []):
        print(f"\nREFUSED: {cid} does not pass the planted test, so it is not applied to the real records")
        return 1
    D, y = data()
    f = {**candidates(), **candidates2()}[cid]
    L, bar = f(D, y)
    print(f"\nreal records: {len(D)}, D = {D[0]} to {D[-1]}")
    print(f"{cid}: mu_inf = {L:+.5f} +- {bar:.5f}")
    print(f"error bar: {BAR_KIND.get(cid, DEFAULT_KIND)}; it is not a rigorous bound and is calibrated only on the "
          f"plant families of mu_inf2.md section 3 (and V1 to V3 for round 2)")
    base = BASE_OF.get(cid, cid)
    c = {"C1k6": lin(D, 0.0, 6), "C2k5": lin(D, 20.0, 5)}.get(base)
    if c is not None:
        chi, dof = c.chi2(y)
        print(f"fit quality on the real records: chi^2 = {chi:.3g} for {dof} degrees of freedom (noise model of section 2)")
    print(f"the weighted free 5-term fit on all records (C1k5): {lin(D, 0.0, 5).L(y):+.5f}")
    print("\nafterwards, the comparisons:")
    print(f"  #34 gives -1.0020 +- 0.0026; difference {L - (-1.0020):+.5f}, "
          f"{abs(L + 1.0020) / np.hypot(bar, 0.0026):.2f} of the combined bar")
    print(f"  mu_inf = -1 lies {'inside' if abs(L + 1.0) <= bar else 'outside'} the interval (distance {L + 1.0:+.5f})")
    return 0


GRIDS = {"G0": [], "G1": [75.0, 85.0, 100.0], "G2": [75.0, 85.0, 100.0, 125.0, 150.0],
         "G3": [75.0, 85.0, 100.0, 125.0, 150.0, 175.0, 200.0, 215.0]}


def stage_range():
    """the planted test of round 1 on the real grid extended by records of #32's range (mu_inf2.md section 11)"""
    global EXT_SIGMA
    D0, y0 = data()
    names = list(candidates())
    summary = []
    for label, ext in (("sigma_hi", NOISE_HI), ("sigma_lo", NOISE_LO)):
        EXT_SIGMA = ext
        for g, add in GRIDS.items():
            if g == "G0" and label == "sigma_lo":
                continue
            D = np.concatenate([D0, add])
            plants_, ctrl = plant_set_ext(D0, y0, D)
            results = run_plants(D, plants_, ctrl, names, "")
            print(f"\n=== grid {g} ({len(D)} records, added D = {add}), added records sigma = {ext:.0e} ({label}) ===")
            print(HEADER[:-9])
            for cid in names:
                v = verdict(results[cid])
                print(f"{cid:6s} {v['w1']:9.2e} {v['w2']:9.2e} {v['seen']:8.4f} {v['mincover']:5d} {v['maxmedbar']:8.1e}   "
                      f"{'ok' if v['P1'] else '--'} {'ok' if v['P2'] else '--'} {'ok' if v['P3'] else '--'} {'ok' if v['P4'] else '--'}")
                summary.append((label, g, cid, v))
    EXT_SIGMA = None
    print("\nsummary: candidates meeting P1 and P2, and P4 as well, by grid and noise of the added records")
    for label in ("sigma_hi", "sigma_lo"):
        for g in GRIDS:
            rows = [(c, v) for (lb, gg, c, v) in summary if lb == label and gg == g]
            if not rows:
                continue
            acc = [c for c, v in rows if v["P1"] and v["P2"] and v["P3"]]
            full = [c for c, v in rows if v["P1"] and v["P2"] and v["P3"] and v["P4"]]
            best = min(rows, key=lambda r: max(r[1]["w1"], r[1]["w2"]) if not np.isnan(r[1]["w1"]) else 9)
            print(f"  {label} {g}: P1+P2+P3 {acc or 'none'}; with P4 {full or 'none'}; smallest worst error "
                  f"{max(best[1]['w1'], best[1]['w2']):.1e} ({best[0]})")
    return 0


def plant_set_v_ext(D0, y0, Dnew):
    """the 15 held-out plants fitted to the real records, evaluated at Dnew"""
    sig0 = sigma_of(D0)
    return {f"{fam}w@{L0:+.2f}": (fam, L0, plant_eval(fam, L0, D0, y0, sig0, Dnew))
            for fam in ("V1", "V2", "V3") for L0 in V_LIMITS}


def stage_range_v():
    """supplement to the range stage, added after it ran: the held-out plants V1 to V3 on the same extended grids"""
    global EXT_SIGMA
    D0, y0 = data()
    names = list(candidates())
    print("held-out plants V1 to V3 on the extended grids (post hoc supplement to the range stage, mu_inf2.md section 12)")
    print("worst |error| over the 15 plants x 21 draws; the P6 limit is 0.01\n")
    print(f"{'noise':9s} {'grid':4s} " + " ".join(f"{c:>8s}" for c in names))
    for label, ext in (("sigma_hi", NOISE_HI), ("sigma_lo", NOISE_LO)):
        EXT_SIGMA = ext
        for g, add in GRIDS.items():
            if g == "G0" and label == "sigma_lo":
                continue
            D = np.concatenate([D0, add])
            res = run_plants(D, plant_set_v_ext(D0, y0, D), None, names, "", seed0=SEED + 100)
            print(f"{label:9s} {g:4s} " + " ".join(f"{worst_error(res[c]):8.1e}" for c in names), flush=True)
    EXT_SIGMA = None
    return 0


def stage_bias():
    """diagnostic, added after the planted tests: for every round-1 candidate on the weighted out-of-class plants, the
    error of the noiseless draw (bias), the mean error of the 20 noisy draws and their spread. Prints a table, no verdict."""
    D, y = data()
    sig = sigma_of(D)
    P = plant_set(D, y)
    names = list(candidates())
    cands = candidates()
    print("signed errors (estimate - L0) on the 9 weighted out-of-class plants (T2w, T4w, T5w x -0.98, -1.00, -1.02)")
    print("bias = the noiseless draw; mean = mean of the 20 noisy draws; sd = their spread\n")
    print(f"{'cand':6s} {'max|bias|':>10s} {'max|mean-bias|':>15s} {'max sd':>9s}")
    detail = {}
    for cid in names:
        bias, dmean, sd = [], [], []
        for ip, (pn, (fam, L0, clean)) in enumerate(P.items()):
            if fam == "T1" or pn.split("@")[0][2] != "w":
                continue
            ds = draws(clean, sig, ip, 1.0)
            L = np.array([cands[cid](D, d)[0] for d in ds])
            bias.append(L[0] - L0)
            dmean.append(L[1:].mean() - L[0])
            sd.append(L[1:].std())
            detail[(cid, pn)] = (L[0] - L0, L[1:].mean() - L0, L[1:].std())
        print(f"{cid:6s} {np.abs(bias).max():10.2e} {np.abs(dmean).max():15.2e} {max(sd):9.2e}", flush=True)
    for cid in ("C1k6", "C2k5"):
        print(f"\n{cid}: signed error of the noiseless draw, of the noisy mean, and the spread, per plant")
        for (c, pn), (b, m, s) in detail.items():
            if c == cid:
                print(f"  {pn:11s} bias {b:+.2e}  mean {m:+.2e}  sd {s:.2e}")
    return 0


def main():
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    stage = opts.get("stage", "")
    mutate = opts.get("mutate", "")
    if stage == "noise":
        sys.exit(stage_noise(mutate))
    if stage == "diagnose":
        sys.exit(stage_diagnose())
    if stage == "plants":
        sys.exit(stage_plants(mutate, int(opts.get("round", "1"))))
    if stage == "real":
        sys.exit(stage_real(opts.get("candidate", ""), mutate))
    if stage == "range":
        sys.exit(stage_range())
    if stage == "range_v":
        sys.exit(stage_range_v())
    if stage == "bias":
        sys.exit(stage_bias())
    print(__doc__)
    sys.exit(2)


if __name__ == "__main__":
    main()
