#!/usr/bin/env python3
"""mu_inf at M = 7 from the D = infinity inner Stokes problem: the test field with a Schur-corrected jump (issue #360).

Imports mu_inf_stokes.py (#34, read only) and adds a test field whose high harmonics are eliminated. Why: the jump matrix
S(mu) of #34 is graded like e^{pi (nu - 1) omega / 2} between harmonics, a further e^{pi omega} per pair of harmonics. At
M = 7 the Schur complement of its +-1 block is below the rounding noise of the columns, which are integrated one seed at a
time and each carry the full fast-mode content of their own harmonic (#34's det S has an imaginary part, zero in exact
arithmetic, as large as its real part: `olddet`).

The Schur-corrected jump (class `Schur`, one real value f(mu) per mu):
  1. one integration of all seeds gives the matrix T (rows read at the jump radius, demixed as in #34);
  2. for each seed e_l of the lowest harmonics L (+-1) the combination alpha = (e_l, alpha_H) is built so that the rows of
     the higher harmonics H (3, 5, 7) vanish: alpha_H starts at -T_HH^-1 T_HL e_l and is refined with the residual of ONE
     integration of the combination (not of the columns): alpha_H <- alpha_H - T_HH^-1 R_H(alpha);
  3. what is left of R_H is removed as CLD's hier.Hier does: R_L <- R_L - T_LH T_HH^-1 R_H;
  4. Sigma = [R_L(e_l)] (2 x 2) is the Schur complement; f = its determinant (real part for an even number of harmonics,
     imaginary part for an odd number, as in #34);
  5. the background's own fast-mode content (its residuals at levels 5 and up, read from the background state of the same
     integration) is converted to offsets of its unknowns and Sigma is corrected by the derivative along them.
`--noschur` and the mutation `nosch` stop after step 1 (T's own Schur complement); at M = 3 the zeros with and without
agree (control X1). The step control of the test field's integration sees the background only, and every integration
carries the same number of rows (zero rows pad), so the background trajectory is the same in every call (X0b).

    python3 mu_inf_stokes7.py --help
Python: ~/venv/bin/python; CLD_CLONE=~/cld360 (read only). The background refinement (`bg`) needs numba, and is the only
command that imports hier_nb (it replaces inner_np.Inner by a compiled class for that process); set NUMBA_CACHE_DIR to a
directory outside the clone.
"""
import argparse
import json
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                        # noqa: E402
from scipy.integrate import solve_ivp, DOP853             # noqa: E402
from scipy.integrate._ivp.common import select_initial_step   # noqa: E402
from scipy.optimize import brentq                         # noqa: E402

import mu_inf_stokes as MS                                # noqa: E402  (puts CLD's inner_stokes on sys.path)

I = MS.I
CLD = MS.CLD
ZERO_MP = os.path.join(CLD, "solver", "proof", "data", "M7_zero_mp.json")


class Comb(MS.Stokes):
    """test field integrated for m seed combinations at once (rows of A), reading Y+ at several radii. With mpad every
    integration carries the same number of rows (zero rows pad), so the background's own arithmetic is the same
    in every call (a different vector length changes BLAS's summation order and so the rounding of the background,
    whose fast-mode content is rounding)"""
    mpad = 0

    def rhs(self, xi, Y):
        bg, nb, nt, n = self.bg, self.nb, self.nt, self.n
        m = (len(Y) - nb) // (2 * nt + (self.ne if self.full else 0))
        Yb = Y[:nb]
        dYb = bg.rhs(xi, Yb)
        D, S, C = bg.unpack(Yb)
        dD, _, _ = bg.unpack(dYb)
        o, e = bg.odd, bg.even
        ti, tm = self.ti, self.tmask
        Dt = np.zeros((m, n), complex)
        St = np.zeros((m, n), complex)
        Dt[:, ti] = Y[nb:nb + m * nt].reshape(m, nt)
        St[:, ti] = Y[nb + m * nt:nb + 2 * m * nt].reshape(m, nt)
        sx = self.sfac() * xi
        if bg.grav:
            E = bg.mul(D, D, e) / 2
            cE = bg.mul(C, E, e)
        else:
            E = cE = np.zeros(n, complex)
        c34 = 3.0 if "coef34" in self.mut else 1.0
        mT = self.mulT
        if "dropE" in self.mut:
            cE = 0 * cE
        if self.full:
            Ct = np.zeros((m, n), complex)
            Ct[:, self.ei] = Y[nb + 2 * m * nt:].reshape(m, self.ne)
            dDt = (mT(C, St) + mT(S, Ct) - sx * Dt) / (xi * xi) * tm
            dEt = mT(D, Dt) * self.emask
            dcE = (mT(E, Ct) + mT(C, dEt)) * self.emask
            dSt = (mT(C, xi * dDt) + xi * mT(dD, Ct) + mT(D, dcE) + mT(cE, Dt) - mT(D, Ct) - mT(C, Dt)
                   - sx * St) / (xi * xi)
            dCt = dcE / xi
        else:
            dDt = (mT(C, St) - sx * Dt) / (xi * xi) * tm
            dSt = (mT(C, xi * dDt) + c34 * mT(cE, Dt) - mT(C, Dt) - sx * St) / (xi * xi)
        out = [dYb, (dDt * tm)[:, ti].ravel(), (dSt * tm)[:, ti].ravel()]
        if self.full:
            out.append((dCt * self.emask)[:, self.ei].ravel())
        return np.concatenate(out)

    def solver(self):
        nb = self.nb

        class BgDOP853(DOP853):
            """DOP853 whose step control sees the background's components only: the background is integrated
            exactly as it is without the test field, whatever the test field is (any m, any mu)"""

            def _estimate_error_norm(self, K, h, scale):
                return DOP853._estimate_error_norm(self, K[:, :nb], h, scale[:nb])
        return BgDOP853

    def integrate(self, Y, kind, a, b, par, rtol=1e-12, atol=1e-16):
        if kind == "ray":
            u = np.exp(1j * par)
            f = lambda t, Z: self.rhs(t * u, Z) * u
            fb = lambda t, Z: self.bg.rhs(t * u, Z) * u
        else:
            r = par
            f = lambda t, Z: self.rhs(r * np.exp(1j * t), Z) * 1j * r * np.exp(1j * t)
            fb = lambda t, Z: self.bg.rhs(r * np.exp(1j * t), Z) * 1j * r * np.exp(1j * t)
        nb = self.nb
        yb = Y[:nb]
        if "unmasked" in self.mut:
            sol = solve_ivp(f, (a, b), Y, method="DOP853", rtol=rtol, atol=atol)
        else:
            fb0 = fb(a, yb)
            h0 = select_initial_step(fb, a, yb, b, np.inf, fb0, np.sign(b - a), 7, rtol, atol)
            sol = solve_ivp(f, (a, b), Y, method=self.solver(), rtol=rtol, atol=atol, first_step=h0)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.nfev = getattr(self, "nfev", 0) + sol.nfev
        return sol.y[:, -1]

    def bg_rows(self, Yb, r1):
        """CLD's demixed residual of the background at r1 from its state at the real axis: [Re r_1, Im r_1, Re r_3, ...]"""
        D, S, C = self.bg.unpack(Yb)
        Jd = D - np.conj(D[::-1])
        Jm = Jd[self.ti][:, None]
        mu, self.mu = self.mu, 0.0
        try:
            Sd = self.demix(Jm, r1)[:, 0]
        finally:
            self.mu = mu
        out = []
        for nu in range(1, self.M + 1, 2):
            z = Sd[list(self.tk).index(nu)]
            out += [z.real, z.imag]
        return np.array(out)

    def bg_residual(self, radii, rtol):
        """background alone: dict r -> demixed residual vector (the test field is not integrated)"""
        sd = self.seeds(0.0)
        Y = sd["Yb"]
        out, rprev = {}, sd["r0"]
        for r1 in sorted(radii):
            Y = self.integrate(Y, "ray", rprev, r1, sd["phi"], rtol)
            rprev = r1
            Ye = self.integrate(Y, "arc", sd["phi"], 0.0, r1, rtol)
            out[r1] = self.bg_rows(Ye[:self.nb], r1)
        return out

    def seeds(self, mu):
        """formal series of the background and of every seed at mu, summed to the optimal truncation at xi0"""
        self.mu = float(mu)
        phi = (np.pi / 2 + I.DELTA) / 2
        r0 = self.r0_for()
        xi0 = r0 * np.exp(1j * phi)
        Yb, Yt, info = self.series(xi0, int(1.2 / (2 * r0 * r0)) + 40)
        nt = self.nt
        parts = [Yt[:nt * nt].reshape(nt, nt), Yt[nt * nt:2 * nt * nt].reshape(nt, nt)]
        if self.full:
            parts.append(Yt[2 * nt * nt:].reshape(nt, self.ne))
        return dict(phi=phi, r0=r0, Yb=Yb, parts=parts, info=info, mu=float(mu))

    def traj(self, sd, A, radii, rtol):
        """Y+ at the real axis for the combinations A (m x nt, rows: coefficients of the seeds) at each radius:
        dict r -> array [harmonic, combination] of Dd_psi"""
        self.mu = sd["mu"]
        self.last_bg = {}
        A = np.atleast_2d(np.asarray(A, complex))
        m0 = A.shape[0]
        if self.mpad:
            A = np.vstack([A, np.zeros((self.mpad - m0, A.shape[1]), complex)])
        m = A.shape[0]
        nt = self.nt
        Yt = np.concatenate([(A @ p).ravel() for p in sd["parts"]]) if m else np.zeros(0, complex)
        Y = np.concatenate([sd["Yb"], Yt])
        out, rprev = {}, sd["r0"]
        for r1 in sorted(radii):
            Y = self.integrate(Y, "ray", rprev, r1, sd["phi"], rtol)
            rprev = r1
            Ye = self.integrate(Y, "arc", sd["phi"], 0.0, r1, rtol)
            out[r1] = Ye[self.nb:self.nb + m * nt].reshape(m, nt).T[:, :m0]
            self.last_bg[r1] = Ye[:self.nb].copy()
        return out


class Schur:
    """f(mu): the determinant of the Schur-corrected jump matrix (see the module docstring)"""

    def __init__(self, st, rad, schur=True, rtol=1e-12, nref=3, x_in=None, sfd=1000.0):
        self.st, self.rad, self.schur, self.rtol, self.nref = st, rad, schur, rtol, nref
        self.x_in = np.array(x_in if x_in is not None else st.x, float)
        self.sfd, self.KH = sfd, None
        self.hk = [2 + 2 * ((nu - 3) // 2) + c for nu in range(5, st.M + 1, 2) for c in (0, 1)]   # B5, C5, B7, C7, ...
        k = st.tk
        self.lev = np.abs(k)
        self.kmin = int(self.lev.min())
        self.L = [i for i in range(len(k)) if self.lev[i] == self.kmin]
        self.H = [i for i in range(len(k)) if self.lev[i] != self.kmin]
        self.radii = sorted(set(rad[int(v)] for v in self.lev))
        self.rowr = np.array([rad[int(v)] for v in self.lev])
        self.log = []

    def rows(self, Jm_by_r):
        """demix at each radius and read row a at its own radius: Jm_by_r[r] is [harmonic, column]"""
        out = None
        for r, Jm in Jm_by_r.items():
            S = self.st.demix(Jm, r)
            if out is None:
                out = np.zeros_like(S)
            sel = self.rowr == r
            out[sel, :] = S[sel, :]
        return out

    def jump_rows(self, sd, alphas):
        """R[:, c] = rows of the demixed jump (own radii) of the combination alphas[c] (columns paired automatically)"""
        st = self.st
        al = np.asarray(alphas, complex)                              # [combination, seed]
        be = np.conj(al[:, ::-1])
        both = np.vstack([al, be])
        out = st.traj(sd, both, self.radii, self.rtol)
        m = al.shape[0]
        sg = -1.0 if "jump_sum" in st.mut else 1.0
        Jr = {r: Dt[:, :m] - sg * np.conj(Dt[:, m:][::-1, :]) for r, Dt in out.items()}
        return self.rows(Jr)

    def evaluate_raw(self, mu, st=None):
        st = st or self.st
        sd = st.seeds(mu)
        nt = st.nt
        T = self.jump_rows(sd, np.eye(nt))                               # columns: seeds
        H, L = self.H, self.L
        THH, THL, TLH, TLL = T[np.ix_(H, H)], T[np.ix_(H, L)], T[np.ix_(L, H)], T[np.ix_(L, L)]
        Tinv = np.linalg.inv(THH)
        if not self.schur or "nosch" in st.mut:
            Sg = TLL - TLH @ Tinv @ THL
            return self.scalar(Sg), dict(sd=sd, T=T, Sigma=Sg)
        nL = len(L)
        alpha = np.zeros((nL, nt), complex)
        for c, l in enumerate(L):
            alpha[c, l] = 1.0
            alpha[c, H] = -Tinv @ THL[:, c]
        hist = []
        for it in range(self.nref + 1):
            R = self.jump_rows(sd, alpha)                                # [row, combination]
            RH = R[H, :]
            hist.append(float(np.abs(RH).max() / np.abs(THL).max()))
            if it == self.nref:
                break
            alpha[:, H] = alpha[:, H] + (1.0 if "ref_sign" in st.mut else -1.0) * (Tinv @ RH).T
        RL = R[L, :] - (0.0 if "nocorr" in st.mut else 1.0) * (TLH @ (Tinv @ RH))
        Sg = RL
        self.log.append(hist)
        return self.scalar(Sg), dict(sd=sd, T=T, Sigma=Sg, alpha=alpha, hist=hist, RLraw=R[L, :])

    def factory(self, xx):
        st = self.st
        c = Comb(st.M, list(xx), st.mode, st.parity, st.mut, st.Mt)
        c.mpad = st.mpad
        return c

    def bg_K(self, steps=1e-12):
        """K_HH = d r_H / d x_H of the background's own residuals at the levels 5 and up, at the rows' radius"""
        R, hk = float(self.rowr[0]), self.hk
        r0 = self.st.bg_residual([R], self.rtol)[R][[k for k in hk]]
        K = np.zeros((len(hk), len(hk)))
        for j, k in enumerate(hk):
            xp = self.x_in.copy()
            h = steps * abs(xp[k])
            xp[k] += h
            h = xp[k] - self.x_in[k]
            K[:, j] = (self.factory(xp).bg_residual([R], self.rtol)[R][hk] - r0) / h
        return K

    def evaluate(self, mu):
        """f(mu) with the background's own fast-mode content removed from the test field. The background is
        rounding at the level of the fast modes it carries (one ulp of B_7 is 400 in f), and the test field rides on that
        same trajectory: the content of levels 5 and up is read from the background state of this very integration
        (r_H), converted to the offset delta = K_HH^-1 r_H of the unknowns, and Sigma is corrected by -D Sigma . delta,
        the derivative by one displaced background x + s delta (s delta about 1e3 ulps, linear, and large against the
        run-to-run rounding of Sigma). As CLD's hier.Hier corrects r_l by K_lH K_HH^-1 r_H."""
        f0, info = self.evaluate_raw(mu)
        st = self.st
        if "bgcorr_off" in st.mut or st.M < 5 or st.mode == "flat" or not self.schur:
            return f0, info
        if self.KH is None:
            self.KH = self.bg_K()
        R = float(self.rowr[0])
        rH = st.bg_rows(st.last_bg[R], R)[self.hk]
        delta = np.linalg.solve(self.KH, rH)
        ulp = np.spacing(np.abs(self.x_in[self.hk]))
        s = self.sfd / max(np.abs(delta / ulp).max(), 1e-3)
        xs = self.x_in.copy()
        xs[self.hk] = xs[self.hk] + s * delta
        sg = -1.0 if "bgcorr_sign" in st.mut else 1.0
        f1, info1 = self.evaluate_raw(mu, self.factory(xs))
        Sg = info["Sigma"] - sg * (info1["Sigma"] - info["Sigma"]) / s
        return self.scalar(Sg), dict(info, Sigma=Sg, f_raw=f0, delta_ulps=(delta / ulp).tolist(), s=s)

    def scalar(self, Sg):
        d = np.linalg.det(Sg)
        return d.real if self.st.nt % 2 == 0 else d.imag


def cmd_bg(a):
    """background refinement with CLD's numba hierarchical solver (hier_nb.LazyHier), fixed (A, w), Schur correction.
    Start: the stored 256-bit M = 7 zero (solver/proof/data/M7_zero_mp.json) rounded to double, or --x0 JSON."""
    os.environ.setdefault("NUMBA_CACHE_DIR", os.path.expanduser("~/out360/numba_cache"))
    if a.rtol != 1e-12:
        os.environ["INNER_NB_RTOL"] = repr(a.rtol)        # read by inner_nb at import
    import hier_nb as HN                                  # noqa: E402  (installs inner_nb.InnerNB in this process)
    import hier as H                                      # noqa: E402
    M, r1 = a.M, a.radius
    head = MS.cld_state()
    if a.x0:
        x0 = np.array(json.load(open(a.x0))["x"], float)
        src = a.x0
    elif M == 7:
        x0 = np.array([float(v) for v in json.load(open(ZERO_MP))["zero"]])
        src = ZERO_MP
    else:
        x0 = np.array(MS.BG[M], float)
        src = "mu_inf_stokes.BG"
    print(f"CLD {CLD} at {head}; M {M}; xi1 {r1}; start {src}: {x0.tolist()}", flush=True)
    t0 = time.time()
    if a.pretune:
        x0 = HN.pretune(x0.copy(), M, r1)
    if a.h3:
        HN.FD_STEP[3] = a.h3
    h = HN.LazyHier(M, r1, top=3, verbose=2)
    h.predict, h.tol, h.fasttrial, h.floorstop, h.floor_max, h.schur = True, 0.0, False, True, float("inf"), True
    h.approach, h.polish = {}, {}
    low, pol = h.radii(x0)
    print("level radii (approach -> polish): " + ", ".join(f"r_{nu} {low[nu]:.4f} -> {pol[nu]:.4f}" for nu in low), flush=True)
    r0 = h.res(x0)
    print("start residuals " + str(r0.tolist()), flush=True)
    x, r = h.solve_from(3, x0)
    rr = h.res_raw(x)
    print(f"done in {time.time() - t0:.0f} s; |r_corrected| {np.abs(r).max():.3e}; raw {np.abs(rr).max():.3e}", flush=True)
    H.report(x, r, M, "FIXED-A")
    json.dump({"M": M, "cld": head, "src": src, "radius": r1, "x0": x0.tolist(), "x": [float(v) for v in x],
               "r": [float(v) for v in r], "r_raw": [float(v) for v in rr], "K": h.K.tolist() if h.K is not None else None,
               "seconds": time.time() - t0}, open(a.out, "w"), indent=1)
    print("wrote", a.out, flush=True)
    return 0


def load_x(a):
    if a.bg:
        return json.load(open(a.bg))["x"]
    if a.M == 7:
        return [float(v) for v in json.load(open(ZERO_MP))["zero"]]
    return MS.BG[a.M]


def make(a, mode, parity, mut, x):
    st = Comb(a.M, x, mode, parity, mut, a.Mt)
    st.mpad = 2 * st.nt
    n = {int(v) for v in np.abs(st.tk)}
    rad = {v: a.r1 for v in n}
    return st, Schur(st, rad, not a.noschur, a.rtol, x_in=x)


def zeros_of(sc, lo, hi, npts, log=None):
    """sign changes of the real scalar f on a grid, then Brent (as mu_inf_stokes.zeros_in, with the Schur-corrected f)"""
    mus = np.linspace(lo, hi, npts)
    vals = []
    for m in mus:
        vals.append(sc.evaluate(m)[0])
        if log:
            log(f"    mu {m:+.6f} f {vals[-1]:+.4e}")
    out = []
    for k in range(npts - 1):
        if vals[k] * vals[k + 1] < 0:
            out.append(brentq(lambda m: sc.evaluate(m)[0], mus[k], mus[k + 1], xtol=1e-12, rtol=1e-13))
    return out


def cmd_check(a):
    """K1 to K4 and the controls of this note; exit 1 if one fails (a --mutate must make the declared ones fail)"""
    mut = [m for m in a.mutate.split(",") if m]
    x = load_x(a)
    M, res, bad = a.M, [], 0
    quiet = (lambda *_: None)

    def rep(tag, ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  {tag}  {text}", flush=True)
        res.append({"tag": tag, "ok": bool(ok), "text": text})
    only = set(a.only.split(",")) if a.only else None
    want = lambda t: only is None or t in only

    st, sc = make(a, "test", "odd", mut, x)
    if want("K1"):
        r0 = st.r0_for()
        xi0 = r0 * np.exp(1j * (np.pi / 2 + I.DELTA) / 2)
        J = int(1.2 / (2 * r0 * r0)) + 40
        Yb, Yt, info = st.series(xi0, J)
        ref, jt, terr = st.bg.series_at(xi0, J=J)
        d = np.abs(Yb - ref).max() / np.abs(ref).max()
        rep("K1 background series = CLD's series_at", d < 1e-14, f"max rel diff {d:.2e}")
    if want("X0"):
        import hier as H
        r = st.bg_residual([a.r1], a.rtol)[a.r1]
        rc = H.demixed_multi(np.array(x, float), M, [a.r1])[a.r1]
        d = np.abs(r - rc).max() / np.abs(rc).max()
        rep("X0 background-only residual = CLD's demixed_multi", d < 1e-9, f"max rel diff {d:.2e}")
    if want("X0b"):
        sd = st.seeds(-1.0)
        st.traj(sd, np.eye(st.nt)[:2], [a.r1], a.rtol)
        b1 = st.last_bg[a.r1].copy()
        st.traj(sd, np.eye(st.nt)[:4] * 0.5, [a.r1], a.rtol)
        b2 = st.last_bg[a.r1]
        d = np.abs(b1 - b2).max() / np.abs(b1).max()
        rep("X0b background trajectory does not depend on the test field (rows, scale)", d == 0.0, f"max rel diff {d:.2e}")
    if want("K2"):
        s2, c2 = make(a, "flat", "even", mut, x)
        z = zeros_of(c2, -3.5, -0.5, 13)
        err = max(abs(np.array(z) - np.array([-3.0, -2.0, -1.0]))) if len(z) == 3 else float("inf")
        rep("K2 planted heat modes mu = -1, -2, -3 (even class)", err < 1e-6, f"zeros {['%.9f' % v for v in z]} max |err| {err:.1e}")
    if want("K3"):
        z = zeros_of(sc, -0.12, 0.12, 5)
        zb = min(z, key=abs) if z else float("inf")
        rep("K3 boost: zero of the test field at mu = 0", abs(zb) < 1e-4, f"zero at {zb:.3e} (all in +-0.12: {['%.2e' % v for v in z]})")
    if want("K4"):
        s4, c4 = make(a, "full", "odd", mut, x)
        tol2 = {1: 0.5, 3: 1.5e-2, 5: 1e-3, 7: 1e-4}[M]
        for c0, w0, tol in ((0.0, 0.06, 2e-3), (1.0, 0.06, 2e-3), (2.0, 0.12, tol2)):
            if str(int(c0)) not in a.k4lams.split(","):
                continue
            z = zeros_of(c4, c0 - w0, c0 + w0, 5)
            zz = min(z, key=lambda v: abs(v - c0)) if z else float("inf")
            rep(f"K4 CLD Prop. 5: full linearization zero at lambda = {c0:g}", abs(zz - c0) < tol,
                f"zero at {zz:.7f} (|err| {abs(zz - c0):.1e}, tolerance {tol:g})")
    if want("X1"):
        sn, cn = make(a, "test", "odd", mut + ["nosch"], x)
        z1 = zeros_of(sc, -1.25, -0.75, a.npts)
        z0 = zeros_of(cn, -1.25, -0.75, a.npts)
        d = abs(z1[0] - z0[0]) if z1 and z0 else float("inf")
        rep("X1 Schur correction exact where not needed: zero1 with and without it", d <= a.x1tol, f"{z1} vs {z0}, |diff| {d:.2e} (bar {a.x1tol:g})")
    print(f"exit {1 if bad else 0}", flush=True)
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps({"cmd": "check", "M": M, "mutate": mut, "r1": a.r1, "rtol": a.rtol, "bg": a.bg,
                                "checks": res}) + "\n")
    return 1 if bad else 0


def cmd_result(a):
    out = []
    mut = [m for m in a.mutate.split(",") if m]
    x = load_x(a)
    for r1 in [float(v) for v in a.r1s.split(",")]:
        for rtol in [float(v) for v in a.rtols.split(",")]:
            a.r1, a.rtol = r1, rtol
            st, sc = make(a, "test", "odd", mut, x)
            t0 = time.time()
            row = {"M": a.M, "r1": r1, "rtol": rtol, "zeros": {}, "bg": a.bg}
            for name, lo, hi in (("zero1", -1.25, -0.75), ("zero2", -2.25, -1.75), ("boost", -0.12, 0.12)):
                if a.only and name not in a.only.split(","):
                    continue
                row["zeros"][name] = zeros_of(sc, lo, hi, a.npts)
            row["seconds"] = time.time() - t0
            print(f"M {a.M} r1 {r1} rtol {rtol:g}: " + "  ".join(f"{k} {['%.9f' % v for v in z]}" for k, z in row["zeros"].items())
                  + f"  [{row['seconds']:.0f} s]", flush=True)
            if a.out:
                with open(a.out, "a") as f:
                    f.write(json.dumps(row) + "\n")
    return 0


def cmd_olddet(a):
    """#34's det S (mu_inf_stokes.Stokes.det, columns integrated one seed at a time) at the given mu: its real part and
    the part that is zero in exact arithmetic, and the conditioning of S"""
    x = load_x(a)
    st = MS.Stokes(a.M, x, "test", "odd", [m for m in a.mutate.split(",") if m], a.Mt)
    for mu in [float(v) for v in a.mus.split(",")]:
        t0 = time.time()
        v, off, sv, info = st.det(mu, a.r1, a.rtol)
        print(f"M {a.M} r1 {a.r1} rtol {a.rtol:g} mu {mu:+.5f}: det {v:+.4e} other part {off:+.2e} (ratio {abs(off / v):.2f}) "
              f"smin/smax {sv.min() / sv.max():.1e} [{time.time() - t0:.1f} s]", flush=True)
    return 0


def cmd_table(a):
    """the numbers of mu_inf_stokes7.md from the raw records (RAW/run_check_M*.jsonl, RAW/run_result_M*.jsonl): controls,
    R0 to R3 as #34's mu_inf_stokes_table.py states them, and the acceptance lines of #360"""
    import glob
    import re
    raw = a.raw
    print("Controls (mu_inf_stokes7.py check; one record per M, no mutation)")
    lam2 = {}
    allk = {}
    for M in (3, 5, 7):
        for f in sorted(glob.glob(f"{raw}/run_check_M{M}*.jsonl")):
            for line in open(f):
                rec = json.loads(line)
                if rec["mutate"]:
                    continue
                allk[M] = allk.get(M, True) and all(c["ok"] for c in rec["checks"])
                for c in rec["checks"]:
                    print(f"  M {M}  {'PASS' if c['ok'] else 'FAIL'}  {c['tag']}  {c['text']}")
                    if "lambda = 2" in c["tag"]:
                        lam2[M] = float(re.search(r"\|err\| ([0-9.e+-]+|inf)", c["text"]).group(1))
    print("\nZeros of the test field's Schur-corrected determinant (boost sector) on the grid r1 x rtol")
    res = {}
    for M in (3, 5, 7):
        rows = []
        for f in sorted(glob.glob(f"{raw}/run_result_M{M}*.jsonl")):
            rows += [json.loads(line) for line in open(f)]
        valid, every = [], []
        for r in rows:
            z = r["zeros"]
            b = z.get("boost", [])
            bz = min(b, key=abs) if b else float("inf")
            ok0 = abs(bz) < 1e-4
            z1 = z.get("zero1", [])
            print(f"  M {M}  r1 {r['r1']:.2f}  rtol {r['rtol']:g}  zero1 {['%.9f' % v for v in z1]}  zero2 {['%.9f' % v for v in z.get('zero2', [])]}  "
                  f"boost {['%.3e' % v for v in b]}  R0 {'ok' if ok0 else 'FAILS'}")
            if len(z1) == 1:
                every.append(z1[0])
            if ok0 and len(z1) == 1:
                valid.append(z1[0])
        if valid:
            res[M] = (float(np.mean(valid)), (max(valid) - min(valid)) / 2, len(valid), len(rows))
            print(f"  M {M}: {len(valid)} of {len(rows)} grid points valid (R0 and one zero1); zero1 mean {res[M][0]:.7f}, half range {res[M][1]:.1e}"
                  + (f"; over all {len(every)} points with one zero1: half range {(max(every) - min(every)) / 2:.1e}" if len(every) > 1 else ""))
    print("\nResult (R1 to R3)")
    for M, (mu, S, nv, nr) in res.items():
        print(f"  M {M}: mu_M = {mu:.7f}  integration half range S_M {S:.1e}  |mu_M + 1| = {abs(mu + 1):.2e}  ({nv} of {nr} grid points)")
    Ms = [M for M in (3, 5, 7) if M in res]
    for M in Ms:
        if M - 2 in res and M in lam2 and M - 2 in lam2:
            rho = lam2[M - 2] / lam2[M]
            if rho <= 1.5:
                print(f"  M {M}: rho_c = {rho:.2f} (lambda = 2 errors {lam2[M - 2]:.2e}, {lam2[M]:.2e}): the control does not contract, E_M undefined")
                continue
            E = abs(res[M][0] - res[M - 2][0]) / (rho - 1)
            print(f"  M {M}: mu_M - mu_(M-2) = {res[M][0] - res[M - 2][0]:+.3e}  rho_c = {rho:.2f} (lambda = 2 errors {lam2[M - 2]:.2e}, {lam2[M]:.2e})  "
                  f"E_M = {E:.2e}  E_M + S_M = {E + res[M][1]:.2e}")
    good = [M for M in Ms if allk.get(M) and res[M][1] <= 5e-3 and res[M][2] >= 2 and res[M][2] == res[M][3]]
    print(f"  largest M with K1 to K4, R0 and R1 satisfied: {max(good) if good else 'none'}")
    if good:
        M = max(good)
        mu, S = res[M][0], res[M][1]
        ok = M - 2 in res and M in lam2 and M - 2 in lam2 and lam2[M - 2] / lam2[M] > 1.5
        E = abs(mu - res[M - 2][0]) / (lam2[M - 2] / lam2[M] - 1) if ok else float("nan")
        verdict = ("consistent with -1" if abs(mu + 1) <= E + S else "excludes -1") if ok else "no verdict (E_M undefined)"
        print(f"  mu_inf = {mu:.6f} +- {E + S:.1e} (E_M = {E:.1e} truncation estimate calibrated on the lambda = 2 control, S_M = {S:.1e} integration half range; M = {M}); "
              f"|mu_inf + 1| = {abs(mu + 1):.1e}: {verdict}; E + S {'below' if E + S < 1e-3 else 'not below'} 1e-3")
    if 5 in res and 7 in res and 7 not in good:
        print("  sign of mu_7 + 1 against mu_5 + 1: not determined (M = 7 does not satisfy K1 to K4, R0 and R1)")
    elif 5 in res and 7 in res:
        print(f"  sign of mu_7 + 1 = {np.sign(res[7][0] + 1):+.0f}, of mu_5 + 1 = {np.sign(res[5][0] + 1):+.0f}: "
              f"{'alternates' if (res[7][0] + 1) * (res[5][0] + 1) < 0 else 'monotone'}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["bg", "check", "result", "olddet", "table"])
    ap.add_argument("--M", type=int, default=7)
    ap.add_argument("--Mt", type=int, default=None)
    ap.add_argument("--radius", type=float, default=0.15, help="bg: xi1 of the refinement")
    ap.add_argument("--x0", default=None)
    ap.add_argument("--pretune", action="store_true")
    ap.add_argument("--h3", type=float, default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--bg", default=None, help="JSON with the refined background x (bg command output)")
    ap.add_argument("--r1", type=float, default=0.2)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--r1s", default="0.2")
    ap.add_argument("--rtols", default="1e-12")
    ap.add_argument("--npts", type=int, default=7)
    ap.add_argument("--mutate", default="")
    ap.add_argument("--only", default=None)
    ap.add_argument("--noschur", action="store_true", help="T's own Schur complement: no combination, no refinement")
    ap.add_argument("--mus", default="-1.0")
    ap.add_argument("--k4lams", default="0,1,2")
    ap.add_argument("--raw", default=None)
    ap.add_argument("--x1tol", type=float, default=3e-9)
    a = ap.parse_args()
    if a.cmd not in ("bg", "table"):
        head = MS.cld_state()
        print(f"CLD {CLD} at {head}; M {a.M} mutate '{a.mutate}' r1 {a.r1} rtol {a.rtol:g} bg {a.bg}", flush=True)
    sys.exit({"bg": cmd_bg, "check": cmd_check, "result": cmd_result, "olddet": cmd_olddet, "table": cmd_table}[a.cmd](a))


if __name__ == "__main__":
    main()
