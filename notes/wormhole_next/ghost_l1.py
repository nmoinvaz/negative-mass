#!/usr/bin/env python3
"""The ghost sector's test field with angular momentum l, on choptuik-large-d's critical solution (issue #36).

A second massless scalar psi = e^{lambda tau} q(tau, x) Y_l on the fixed background (a, c) obeys, with n = D - 2,
L = l (l + n - 1), T = omega D_theta + lambda (the folded odd-sector matrix of the background's own grid), p, m the
null-derivative fields of CLD's `hp/src/model.rs` and y = p + m:

    x q_x = y,        T q + y = c (p - m) / x,                  (psi_r = Phi, psi_t = c Pi)
    x (x - c) p_x = -x T p + (G - c) p + (n/2) c y - (L/2) c a^2 q
    x (x + c) m_x = -x T m + (c - G) m - (n/2) c y + (L/2) c a^2 q,         G = (n - 1) c (a^2 - 1).

p - m = (x / c)(T q + y) is algebraic, so (q, y) is a first-order system of dimension 2M, Y_x = A(x; lambda) Y, with
regular singular points at x = 0 (exponents l and -(l + n - 1)) and at the past light cone x = 1. At l = 0, L = 0 and the
(p, m) equations are CLD's test-field equations (hp/modecount_cx, GHOST_ADMIXTURE.md section 1).

The determinant det [Y_c | Y_h](x_m) vanishes at the growth rates: Y_c are the M solutions regular at the centre
(q ~ x^l), Y_h the M regular at x = 1 (analytic in u = 1 - x). Both families start from Frobenius series built from
numerical Laurent coefficients of x A(x), taken on a circle with the background's own series (CLD's), and are integrated
to x_m by DOP853 on the background tables of ghost_l1_export.py. Nothing here imports CLD's kernel.

    python3 ghost_l1.py BG.npz --l=1 --det=RE,IM          one determinant
    python3 ghost_l1.py BG.npz --l=1 --scan=LO,HI,H       real-axis scan, sign changes refined (Illinois)
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from scipy.integrate import solve_ivp

sys.dont_write_bytecode = True


class Bg:
    """The background tables of one state: a, c on Chebyshev pieces (real x), their series at the two ends (complex t)."""

    def __init__(self, path):
        z = np.load(path)
        self.meta = json.loads(str(z["meta"]))
        m = self.meta
        self.D, self.n, self.M, self.omega = m["D"], m["n"], m["M"], m["omega"]
        self.Dm = z["Dmat"]
        self.C = (z["C0"][:, 2:4, :], z["C1"][:, 2:4, :])  # (orders, [a, c], M)
        self.sig = (m["sig0"], m["sig1"])
        self.px, self.pa, self.pc = z["px"], z["pa"], z["pc"]
        self.bnds = np.array(m["bnds"])
        N = self.px.shape[1]
        self.t = np.cos(np.pi * np.arange(N) / (N - 1))[::-1]
        w = (-1.0) ** np.arange(N)[::-1]
        w[0] *= 0.5
        w[-1] *= 0.5
        self.w = w
        self.ah = z["ah"]

    def radius(self, which, n=20):
        """radius of convergence of the end's series in its variable (CLD's series_tail estimate: the per-order ratio of the
        largest terms over the last n orders, at t = sigma)"""
        E = np.abs(self.C[which]).max(axis=(1, 2))
        E = np.maximum(E[1:], E[:-1])
        rho = (E[-1] / E[-1 - n]) ** (1.0 / n)
        return self.sig[which] / rho

    def ac(self, x):
        """(c, a^2) at real x in [s0, 1 - s0], barycentric Chebyshev interpolation on the piece holding x."""
        i = min(max(int(np.searchsorted(self.bnds, x)) - 1, 0), len(self.bnds) - 2)
        xa, xb = self.bnds[i], self.bnds[i + 1]
        t = (2 * x - xa - xb) / (xb - xa)
        d = t - self.t
        k = np.flatnonzero(np.abs(d) < 1e-15)
        if k.size:
            a, c = self.pa[i, k[0]], self.pc[i, k[0]]
        else:
            wd = self.w / d
            s = wd.sum()
            a, c = (wd @ self.pa[i]) / s, (wd @ self.pc[i]) / s
        return c, a * a

    def ser(self, which, t):
        """(c, a^2) at x = t (which 0) or x = 1 - t (which 1) from the series, t complex"""
        C, sig = self.C[which], self.sig[which]
        v = np.zeros((2, self.M), complex)
        for k in range(C.shape[0] - 1, -1, -1):
            v = v * (t / sig) + C[k]
        return v[1], v[0] * v[0]


def rhs(x, c, a2, T, n, L, Yq, Yy):
    """dq/dx, dy/dx for the columns (Yq, Yy) at x with background c, a^2 (arrays over the tau grid)."""
    G = (n - 1) * c * (a2 - 1)
    cc = c[:, None]
    TYq, TYy = T @ Yq, T @ Yy
    B = (x / cc) * (TYq + Yy)
    TB = T @ B
    p, m = 0.5 * (Yy + B), 0.5 * (Yy - B)
    s = (0.5 * L) * (c * a2)[:, None] * Yq
    Np = -x * 0.5 * (TYy + TB) + (G - c)[:, None] * p + (0.5 * n) * cc * Yy - s
    Nm = -x * 0.5 * (TYy - TB) + (c - G)[:, None] * m - (0.5 * n) * cc * Yy + s
    return Yy / x, Np / (x * (x - c))[:, None] + Nm / (x * (x + c))[:, None]


class Solver:
    def __init__(self, bg, l, K=30, s0=None, r=None, Nc=96, rtol=1e-12, xm=0.5, mutate=None, kf=None):
        if mutate == "ell0":
            l = 0  # control: the l = 0 equations under an l label
        self.bg, self.l, self.K, self.Nc, self.rtol, self.xm = bg, l, K, Nc, rtol, xm
        self.kf = kf
        self.U = None
        if kf is not None:
            # data and matching rows restricted to the odd harmonics |k| <= kf of the tau grid (CLD's kfreeze idea)
            th = np.pi * np.arange(bg.M) / bg.M
            cols = []
            for k in range(1, kf + 1, 2):
                cols += [np.cos(k * th), np.sin(k * th)]
            self.U, _ = np.linalg.qr(np.array(cols).T)
        self.n, self.M, self.omega = bg.n, bg.M, bg.omega
        self.L = l * (l + bg.n - 1)
        self.s0 = bg.meta["s0"] if s0 is None else s0
        self.r = r if r is not None else tuple(min(0.5 * bg.radius(e), 0.3) for e in (0, 1))
        self.mutate = mutate
        if mutate == "noL":
            self.L = 0.0
        self.Dw = bg.omega * bg.Dm
        if mutate == "signD":
            self.Dw = -self.Dw
        self._laurent()

    # ---- the matrix A and its Laurent coefficients
    def _A(self, x, c, a2, lam):
        M = self.M
        T = self.Dw + lam * np.eye(M)
        I = np.eye(2 * M)
        dq, dy = rhs(x, c, a2, T, self.n, self.L, I[:M].astype(complex), I[M:].astype(complex))
        return np.vstack([dq, dy])

    def _laurent(self):
        M, K, Nc = self.M, self.K, self.Nc
        self.S = []
        for e in (0, 1):
            r = self.r[e]
            ph = 2 * np.pi * (np.arange(Nc) + 0.5) / Nc
            ss = r * np.exp(1j * ph)
            acc = np.zeros((3, K + 1, 2 * M, 2 * M), complex)
            for s in ss:
                x = s if e == 0 else 1 - s
                c, a2 = self.bg.ser(e, s)
                sg = 1.0 if e == 0 else -1.0
                A = [sg * s * self._A(x, c, a2, lam) for lam in (0.0, 1.0, -1.0)]
                P = (A[0], 0.5 * (A[1] - A[2]), 0.5 * (A[1] + A[2]) - A[0])
                for j in range(K + 1):
                    f = s ** (-j) / Nc
                    for q in range(3):
                        acc[q, j] += f * P[q]
            self.S.append(acc)

    def _Sj(self, e, lam):
        a = self.S[e]
        return a[0] + lam * a[1] + (lam * lam) * a[2]

    # ---- Frobenius starts
    def _frob(self, e, lam, K=None):
        M = self.M
        K = self.K if K is None else K
        S = self._Sj(e, lam)
        I = np.eye(M)
        if e == 0:
            nu = self.l
            Y0 = np.vstack([I, nu * I]).astype(complex)
            res0 = np.abs(S[0] @ Y0 - nu * Y0).max()
        else:
            nu = 0
            Syq, Syy = S[0][M:, :M], S[0][M:, M:]
            Y0 = np.vstack([I, -np.linalg.solve(Syy, Syq)]).astype(complex)
            res0 = max(np.abs(S[0][:M]).max(), np.abs(S[0] @ Y0).max())
        Y = [Y0]
        Id = np.eye(2 * M)
        for k in range(1, K + 1):
            rr = sum(S[j] @ Y[k - j] for j in range(1, k + 1))
            Y.append(np.linalg.solve((nu + k) * Id - S[0], rr))
        self.res0 = res0
        return Y

    def start(self, e, lam, K=None):
        Y = self._frob(e, lam, K)
        s0 = self.s0
        tot = sum(Yk * s0 ** k for k, Yk in enumerate(Y))
        return tot, self.res0

    # ---- integration
    def _integrate(self, x0, x1, Y0, lam):
        M = self.M
        T = self.Dw + lam * np.eye(M)
        k = Y0.shape[1]

        def f(x, y):
            Y = y.reshape(2 * M, k)
            c, a2 = self.bg.ac(x)
            dq, dy = rhs(x, c, a2, T, self.n, self.L, Y[:M], Y[M:])
            return np.vstack([dq, dy]).ravel()

        mesh = getattr(self, "mesh", None)
        if mesh is not None:
            # fixed step sequence: one DOP853 step per mesh interval, so the discretization error is smooth in lambda
            ts = mesh[0] if x1 > x0 else mesh[1]
            y = Y0.ravel()
            for a, b in zip(ts[:-1], ts[1:]):
                s = solve_ivp(f, (a, b), y, method="DOP853", rtol=1e-2, atol=1e-2 * np.abs(Y0).max(),
                              first_step=abs(b - a), max_step=abs(b - a))
                if s.status != 0 or len(s.t) != 2:
                    raise RuntimeError(f"mesh step {a} -> {b}: {len(s.t) - 1} steps, {s.message}")
                y = s.y[:, -1]
            return y.reshape(2 * M, k)
        sol = solve_ivp(f, (x0, x1), Y0.ravel(), method="DOP853", rtol=self.rtol, atol=1e-14 * np.abs(Y0).max(),
                        first_step=abs(x1 - x0) * 1e-3)
        if sol.status != 0:
            raise RuntimeError("solve_ivp: " + sol.message)
        self.nfev = getattr(self, "nfev", 0) + sol.nfev
        self.last_t = sol.t
        return sol.y[:, -1].reshape(2 * M, k)

    def build_mesh(self, lam, refine=1):
        """the accepted steps of the adaptive run at lam (each split in `refine` equal parts), for both families"""
        s0 = self.s0
        self.mesh = None
        Yc0, _ = self.start(0, lam)
        Yh0, _ = self.start(1, lam)
        if self.U is not None:
            Yc0, Yh0 = Yc0 @ self.U, Yh0 @ self.U
        self._integrate(s0, self.xm, Yc0, lam)
        tc = np.array(self.last_t)
        self._integrate(1 - s0, self.xm, Yh0, lam)
        th = np.array(self.last_t)
        def split(ts):
            out = [ts[0]]
            for a, b in zip(ts[:-1], ts[1:]):
                out += [a + (b - a) * j / refine for j in range(1, refine + 1)]
            return np.array(out)
        self.mesh = (split(tc), split(th))
        return len(tc) - 1, len(th) - 1

    def matching(self, lam):
        """the 2M x 2M matrix [Y_c | Y_h] at x_m, columns unscaled"""
        s0 = self.s0
        Yc0, rc = self.start(0, lam)
        Yh0, rh = self.start(1, lam)
        if self.U is not None:
            Yc0, Yh0 = Yc0 @ self.U, Yh0 @ self.U
        Yc = self._integrate(s0, self.xm, Yc0, lam)
        Yh = self._integrate(1 - s0, self.xm, Yh0, lam)
        Mx = np.hstack([Yc, Yh])
        if self.U is not None:
            M = self.M
            Mx = np.vstack([self.U.T @ Mx[:M], self.U.T @ Mx[M:]])
        return Mx, (rc, rh)

    def det(self, re, im=0.0):
        """(ln|det|, arg det, pmin, pmax) of the matching matrix at lambda = re + i im; the columns are scaled by their
        norms for the LU and the scales put back"""
        t0 = time.time()
        Mx, _ = self.matching(complex(re, im))
        nrm = np.linalg.norm(Mx, axis=0)
        lu, piv = sla.lu_factor(Mx / nrm)
        d = np.diag(lu)
        sgn = (-1.0) ** int(np.sum(piv != np.arange(len(piv))))
        la = float(np.sum(np.log(np.abs(d))) + np.sum(np.log(nrm)))
        arg = float(np.angle(sgn * np.prod(d / np.abs(d))))
        self.sec = time.time() - t0
        return la, arg, float(np.abs(d).min()), float(np.abs(d).max())


def horizon_poles(bg, kmax):
    """candidate poles of det: eigenvalues of -(omega D + diag kappa_kk), kappa_kk = (c1 + 1)(kk + 1) - n/2, c1 = (n - 1)
    (1 - a_h^2), as CLD's modecount_common.horizon_poles (the horizon solves are the same in the (q, y) system)"""
    c1 = (bg.n - 1) * (1 - bg.ah ** 2)
    Dw = bg.omega * bg.Dm
    out = []
    for kk in range(kmax + 1):
        ev = np.linalg.eigvals(Dw + np.diag((c1 + 1) * (kk + 1) - bg.n / 2))
        out += [-complex(e) for e in ev]
    return out


def illinois(f, a, b, fa, fb, tol=1e-13, itmax=60):
    side = 0
    for it in range(itmax):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if abs(b - a) < tol:
            return c, it
        if fc * fb > 0:
            b, fb = c, fc
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb *= 0.5
            side = 1
    return c, itmax


def signed(sv, lam, ref=0.0):
    """Re det, scaled by exp(-ref): the sign and size of the real determinant at real lam"""
    la, arg, _, _ = sv.det(lam)
    return math.exp(la - ref) * math.cos(arg), la


def locate(sv, lo, hi, w=3e-4, npts=13, tol=3e-4):
    """Real zero in (lo, hi) where the sign of Re det changes: bisection to tol, then a cubic fit of Re det over +-w.
    Returns (root, fit residual / amplitude, bracket)."""
    flo, _ = signed(sv, lo)
    fhi, _ = signed(sv, hi)
    if flo * fhi > 0:
        raise ValueError("no sign change")
    a, b, fa = lo, hi, flo
    while b - a > tol:
        m = 0.5 * (a + b)
        fm, _ = signed(sv, m)
        if fm * fa > 0:
            a, fa = m, fm
        else:
            b = m
    c = 0.5 * (a + b)
    ds = np.linspace(-w, w, npts)
    la = []
    ar = []
    for d in ds:
        l_, a_, _, _ = sv.det(c + d)
        la.append(l_)
        ar.append(a_)
    la, ar = np.array(la), np.array(ar)
    s = np.exp(la - la.max()) * np.cos(ar)
    co = np.polyfit(ds, s, 3)
    r = np.roots(co)
    r = r[np.isreal(r)].real
    root = c + (r[np.argmin(abs(r))] if len(r) else float("nan"))
    return root, float(np.abs(np.polyval(co, ds) - s).max() / np.abs(s).max()), (a, b)


def cmd_count(bg, sv, opts):
    """the argument-principle count of CLD's modecount_wind.count (imported read-only) on this module's determinant"""
    import cmath
    hp = opts["hp"]
    sys.path.insert(0, hp)
    from modecount_wind import count  # noqa: E402
    plant = complex(opts["plant"].replace(" ", "")) if "plant" in opts else None
    data = opts["data"]
    os.makedirs(data, exist_ok=True)
    tag = opts["tag"] + (f"_plant{plant.real:g}{plant.imag:+g}j" if plant is not None else "")
    logf = open(os.path.join(data, f"{tag}.log"), "a")

    def log(m):
        print(m, flush=True)
        logf.write(m + "\n")
        logf.flush()

    raw_path = os.path.join(data, f"{opts['tag']}_raw.jsonl")
    raw = {}
    if os.path.exists(raw_path):
        for line in open(raw_path):
            r = json.loads(line)
            raw[(r["re"], r["im"])] = r
    rf = open(raw_path, "a")

    def det_fn(re, im):
        if (re, im) not in raw:
            la, arg, pmin, pmax = sv.det(re, im)
            r = dict(re=re, im=im, lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(sv.sec, 2))
            raw[(re, im)] = r
            rf.write(json.dumps(r) + "\n")
            rf.flush()
        r = raw[(re, im)]
        la, arg = r["lnabs"], r["arg"]
        if plant is not None:
            lam = complex(re, im)
            f = cmath.log(lam - plant) + cmath.log(lam - plant.conjugate())
            la, arg = la + f.real, arg + f.imag
        return la, arg, r["pmin"], r["pmax"]

    c1 = (bg.n - 1) * (1 - bg.ah ** 2)
    info = dict(D=bg.D, M=bg.M, omega=bg.omega, lam_g=1 + float(np.mean(c1)), lam_f=2.0, l=sv.l, kf=sv.kf, L=sv.L,
                state=os.path.basename(opts["bg"]), solver="ghost_l1.py (f64 DOP853, Frobenius ends)", plant=None if plant is None else [plant.real, plant.imag],
                mutate=sv.mutate)
    poles = horizon_poles(bg, sv.K - 1)
    copts = {k: opts[k] for k in ("aLL", "aL", "aR", "a1", "a2", "h0", "tol", "Im2") if k in opts}
    copts.update(data=data, cache=tag.split("_plant")[0] + ("_plant" + tag.split("_plant")[1] if "_plant" in tag else ""))
    log(f"=== {time.strftime('%Y-%m-%d %H:%M:%S')} count: D {bg.D}, M {bg.M}, l {sv.l}, kf {sv.kf}, omega {bg.omega:.6f}"
        + (f"; planted pair {plant}" if plant is not None else ""))
    boxes = opts["boxes"].split(",") if "boxes" in opts else None
    return count(det_fn, info, poles, copts, log, tag, os.path.join(data, "results.jsonl"), expected=[], boxes_only=boxes)


def cmd_axis(bg, sv, opts):
    """the line Im lambda = omega: phase of det between samples, jumps of pi mark zeros (other parity sector)"""
    lo, hi, h = (float(v) for v in opts["axis"].split(","))
    xs = np.arange(lo, hi + 1e-12, h)
    prev = None
    for x in xs:
        la, arg, _, _ = sv.det(x, bg.omega)
        d = None if prev is None else math.remainder(arg - prev, 2 * math.pi)
        print(f"  {x:+.4f} + i omega: ln|det| {la:+.3f} arg {arg:+.4f} step {'' if d is None else f'{d:+.3f}'}", flush=True)
        prev = arg


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    opts["bg"] = args[0]
    bg = Bg(args[0])
    sv = Solver(bg, int(opts.get("l", 0)), K=int(opts.get("K", 30)), rtol=float(opts.get("rtol", 1e-13)),
                xm=float(opts.get("xm", 0.5)), mutate=opts.get("mutate"),
                kf=int(opts["kf"]) if "kf" in opts else None)
    print(f"D {bg.D} M {bg.M} omega {bg.omega:.9f} l {sv.l} L {sv.L} kf {sv.kf} rtol {sv.rtol} xm {sv.xm}", flush=True)
    if "det" in opts:
        re, im = (float(v) for v in opts["det"].split(","))
        print(sv.det(re, im), f"{sv.sec:.1f} s", flush=True)
    if "scan" in opts:
        lo, hi, h = (float(v) for v in opts["scan"].split(","))
        for x in np.arange(lo, hi + 1e-12, h):
            la, arg, pmin, pmax = sv.det(x)
            sg = 1 if math.cos(arg) > 0 else -1
            print(f"  {x:+.6f} ln|det| {la:+.4f} sign {sg:+d} arg {arg:+.4f} pmin {pmin:.2e} {sv.sec:.1f} s", flush=True)
    if "zero" in opts:
        lo, hi = (float(v) for v in opts["zero"].split(","))
        root, res, br = locate(sv, lo, hi)
        print(f"zero {root:.12f} fit residual {res:.3f} bracket {br}", flush=True)
    if "axis" in opts:
        cmd_axis(bg, sv, opts)
    if "count" in opts:
        cmd_count(bg, sv, opts)


if __name__ == "__main__":
    main()
