#!/usr/bin/env python3
"""mu_inf from the D = infinity inner Stokes problem: the test field psi on the inner background (issue #34).

Equations (notes/wormhole_next.md 1.5; choptuik-large-d's solver/inner_stokes, read only). Inner variables xi, theta,
Dd = y, sigma, c with L = xi^2 d_xi + omega xi d_theta; the DSS background solves
    L y = c sigma,  L sigma = c xi y_xi + c (y^2/2 - 1) y,  xi c_xi = c y^2/2.
A test field psi ~ e^{mu tau} obeys the same two equations in (Dd, sigma) with c frozen (delta c = 0), with L replaced by
xi^2 d_xi + xi (mu + omega d_theta): the inner system linearized with delta c = 0 and the cubic coefficient 3/4 -> 1/4
(inner_test_field.py). Modes of the test field are the mu for which the solution regular at xi = 0 has no Stokes jump
across the real xi axis. Here: formal series at xi = 0 for each harmonic seed, lateral Borel sum from above along a ray,
jump J = y+ - conj(y+ reversed) on the real axis (as inner_np.Inner.jumps does for the background), demixed, and
det S(mu) = 0 is the condition. The background is integrated with the test field on the same path (CLD's own rhs).

Modes (--mode):
  test  the ghost field (c frozen, coefficient y^2/2)                     parity odd: the sector of the boost, mu = 0
  flat  no gravity: c = 1, E = 0, the heat equation psi_s = psi_tt         zeros at mu + i nu omega = -1, -2, ...
  full  the full linearization (delta c dynamic, coefficient 3 y^2/2)      control: growth rates 0, 1 (exact), 2 (Prop. 5)
In test and full mode Dd, sigma of the field are the (Psi, Sigma) of the note: Psi = 2 psi_t / c, so psi = const
(mu = 0) is invisible and the flat zeros start at mu = -1.

    python3 mu_inf_stokes.py --help
"""
import argparse
import json
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

CLD = os.environ.get("CLD_CLONE", os.path.expanduser("~/Source/negative-mass-i34-cld"))
sys.path.insert(0, os.path.join(CLD, "solver", "inner_stokes"))
import inner_np as I                                     # noqa: E402  Inner, Fh_from, Kp, W0, DELTA

W0 = I.W0

# CLD's background zeros, x = [A, w/w_inf, B3, C3, B5, C5, ...]: README "Theorem A", proof/A_M2.md, proof/B_tail_M7.md
BG = {
    1: [2.5421480476, 0.7769940136],
    3: [2.7264758856, 1.0156030949, 0.1444194785, 0.0110874259],
    5: [2.71857918921174, 0.999228403206567, 0.149203574672, 0.014719052460, 0.008405346879, 0.001470345176],
    7: [2.719213648, 1.000019347, 0.148978088, 0.01477086, 0.008424263, 0.001511212, 0.000474211, 0.000121683],
}


def cld_state():
    """CLD's commit; refuse a dirty clone"""
    dirty = subprocess.run(["git", "status", "--porcelain"], cwd=CLD, capture_output=True, text=True).stdout.strip()
    head = subprocess.run(["git", "rev-parse", "--short=8", "HEAD"], cwd=CLD, capture_output=True, text=True).stdout.strip()
    if dirty:
        sys.exit(f"refusing to run: {CLD} has local changes")
    return head


class Stokes:
    """test field (Dd, sigma)_psi on the inner background, seeds e_kappa, Stokes jump matrix"""

    def __init__(self, M, x, mode="test", parity="odd", mut=(), Mt=None):
        self.M, self.mode, self.parity, self.mut = M, mode, parity, set(mut)
        self.Mt = M if Mt is None else Mt
        x = list(x)
        if "detune" in self.mut:
            x[0] *= 1 + 1e-3
        self.x = x
        self.w = W0 * x[1]
        self.Fh = I.Fh_from(np.array(x, float), M)
        self.flat = mode == "flat"
        if mode == "full" and "dc_off" in self.mut:
            mode, self.mode = "test", "test"
            self.mut.add("coef34")
        self.full = mode == "full"
        self.bg = bg = I.Inner(M, self.w, self.Fh, gravity=not self.flat)
        self.L = L = bg.L
        self.k = k = bg.k
        n = 2 * L + 1
        self.n = n
        Mt = self.Mt
        if parity == "odd":
            self.tmask = (np.abs(k) <= Mt) & (k % 2 != 0)
        else:
            self.tmask = (np.abs(k) <= Mt + 1) & (k % 2 == 0)
        self.emask = bg.even
        self.tk = k[self.tmask]
        self.nt = len(self.tk)
        self.ne = int(self.emask.sum())
        self.nb = 2 * int(bg.odd.sum()) + int(bg.even.sum())
        ii = np.arange(n)
        self.TI = ii[:, None] - ii[None, :] + 2 * L
        self.ti = np.nonzero(self.tmask)[0]
        self.ei = np.nonzero(self.emask)[0]
        self.mu = 0.0
        self.F2 = float(sum(abs(v) ** 2 for v in self.Fh.values())) if not self.flat else 0.0
        self.cvals = {}

    # harmonic convolution of a dense vector c with every row of X
    def mulT(self, c, X):
        cp = np.zeros(4 * self.L + 1, complex)
        cp[self.L:3 * self.L + 1] = c
        return X @ cp[self.TI].T

    def sfac(self):
        s = self.mu + 1j * self.k * self.w
        if "mu_sign" in self.mut:
            s = -self.mu + 1j * self.k * self.w
        return s * self.tmask

    # ---- formal series at xi0: background as inner_np.Inner.series_at, then the test field per seed
    def series(self, xi0, J):
        bg = self.bg
        q = xi0 * xi0
        o, e, k, tm, n, ns = bg.odd, bg.even, bg.k, self.tmask, self.n, self.nt
        zero = np.zeros(n, complex)
        zr = np.zeros((ns, n), complex)
        st = self.sfac()
        seed = zr.copy()
        for a, i in enumerate(self.ti):
            seed[a, i] = 1.0
        mul, mT = bg.mul, self.mulT
        D, S, G = [2 * bg.F], [], [e * (k == 0) * (1.0 + 0j)]
        E, CE = [zero], [zero]
        mags = [np.abs(D[0]).max()]
        Dt, St, magt = [seed], [], [1.0]
        if self.full:
            dG, dE, dCE = [zr], [zr], [zr]
        c34 = 3.0 if "coef34" in self.mut else 1.0
        for j in range(J):
            sj = (2 * j + 1) * D[j] + bg.imw * D[j]
            for i in range(1, j + 1):
                sj = sj - mul(G[i], S[j - i], o)
            S.append(sj * o)
            m = j + 1
            if bg.grav:
                em = zero.copy()
                for i in range(m):
                    em = em + mul(D[i], D[m - 1 - i], e)
                E.append(q * em / 2)
                cm = zero.copy()
                for i in range(m):
                    cm = cm + mul(G[i], E[m - i], e)
                CE.append(cm)
                G.append(cm / (2 * m))
            else:
                E.append(zero); CE.append(zero); G.append(zero)
            num = q * ((2 * j + 2) * S[j] + bg.imw * S[j])
            for i in range(1, j + 2):
                num = num - 2 * (j + 1 - i) * mul(G[i], D[j + 1 - i], o)
            if bg.grav and "bgdrop" not in self.mut:
                for mm in range(1, j + 2):
                    num = num - mul(CE[mm], D[j + 1 - mm], o)
            D.append(num * o / (2 * j + 2))
            mags.append(np.abs(D[-1]).max())
            # test field
            sj = (2 * j + 1 + st) * Dt[j]
            for i in range(1, j + 1):
                sj = sj - mT(G[i], St[j - i])
                if self.full:
                    sj = sj - mT(S[j - i], dG[i])
            St.append(sj * tm)
            if self.full:
                dEm = zr.copy()
                for i in range(m):
                    dEm = dEm + mT(D[i], Dt[m - 1 - i])
                dE.append(q * dEm * e)
                dc = zr.copy()
                for i in range(1, m):
                    dc = dc + mT(E[m - i], dG[i])
                for i in range(m):
                    dc = dc + mT(G[i], dE[m - i])
                dc = dc * e
                dCE.append(dc)
                dG.append(dc / (2 * m))
            numt = q * ((2 * j + 2 + st) * St[j])
            for i in range(1, j + 2):
                numt = numt - 2 * (j + 1 - i) * mT(G[i], Dt[j + 1 - i])
                if self.full:
                    numt = numt - 2 * (j + 1 - i) * mT(D[j + 1 - i], dG[i])
            if bg.grav:
                for mm in range(1, j + 2):
                    numt = numt - c34 * mT(CE[mm], Dt[j + 1 - mm])
                    if self.full:
                        numt = numt - mT(D[j + 1 - mm], dCE[mm])
            Dt.append(numt * tm / (2 * j + 2))
            magt.append(np.abs(Dt[-1]).max())
            if j > 10 and mags[-1] > 10 * min(mags) and magt[-1] > 10 * min(magt):
                break
        jb = int(np.argmin(mags[1:])) + 1
        jt = int(np.argmin(magt[1:])) + 1
        Yb = bg.pack(xi0 * sum(D[:jb]), q * sum(S[:jb]), sum(G[:jb]))
        parts = [(xi0 * sum(Dt[:jt]))[:, self.ti], (q * sum(St[:jt]))[:, self.ti]]
        if self.full:
            parts.append(sum(dG[:jt])[:, self.ei])
        Yt = np.concatenate([p.ravel() for p in parts])
        return Yb, Yt, (jb, jt, mags[jb] / mags[0], magt[jt] / magt[0])

    # ---- right-hand side of background + test field (derivative in xi)
    def rhs(self, xi, Y):
        bg, nb, ns, nt, n = self.bg, self.nb, self.nt, self.nt, self.n
        Yb = Y[:nb]
        dYb = bg.rhs(xi, Yb)
        D, S, C = bg.unpack(Yb)
        dD, _, _ = bg.unpack(dYb)
        o, e = bg.odd, bg.even
        Dt = np.zeros((ns, n), complex); St = np.zeros((ns, n), complex)
        Dt[:, self.ti] = Y[nb:nb + ns * nt].reshape(ns, nt)
        St[:, self.ti] = Y[nb + ns * nt:nb + 2 * ns * nt].reshape(ns, nt)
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
            Ct = np.zeros((ns, n), complex)
            Ct[:, self.ei] = Y[nb + 2 * ns * nt:].reshape(ns, self.ne)
            dDt = (mT(C, St) + mT(S, Ct) - sx * Dt) / (xi * xi) * self.tmask
            dEt = mT(D, Dt) * self.emask
            dcE = (mT(E, Ct) + mT(C, dEt)) * self.emask
            dSt = (mT(C, xi * dDt) + xi * mT(dD, Ct) + mT(D, dcE) + mT(cE, Dt) - mT(D, Ct) - mT(C, Dt)
                   - sx * St) / (xi * xi)
            dCt = dcE / xi
        else:
            dDt = (mT(C, St) - sx * Dt) / (xi * xi) * self.tmask
            dSt = (mT(C, xi * dDt) + c34 * mT(cE, Dt) - mT(C, Dt) - sx * St) / (xi * xi)
        out = [dYb, (dDt * self.tmask)[:, self.ti].ravel(), (dSt * self.tmask)[:, self.ti].ravel()]
        if self.full:
            out.append((dCt * self.emask)[:, self.ei].ravel())
        return np.concatenate(out)

    def integrate(self, Y, kind, a, b, par, rtol=1e-12, atol=1e-15):
        if kind == "ray":
            u = np.exp(1j * par)
            f = lambda t, Z: self.rhs(t * u, Z) * u
        else:
            r = par
            f = lambda t, Z: self.rhs(r * np.exp(1j * t), Z) * 1j * r * np.exp(1j * t)
        sol = solve_ivp(f, (a, b), Y, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.nfev = getattr(self, "nfev", 0) + sol.nfev
        return sol.y[:, -1]

    def r0_for(self, margin=12.0):
        sd = np.sin(I.DELTA)
        mm = max(self.M, int(np.abs(self.tk).max()))  # the background's fast modes set r0
        return float(np.sqrt(sd / (2 * (mm * self.w * (np.pi / 2 + I.DELTA) + margin))))

    def jumps(self, mu, r1s=(0.2,), rtol=1e-12):
        """raw jump matrices J[a, b] (harmonic a of seed b) of the test field at each r1 (real mu)"""
        self.mu = float(mu)
        phi = (np.pi / 2 + I.DELTA) / 2
        r0 = self.r0_for()
        xi0 = r0 * np.exp(1j * phi)
        Yb, Yt, info = self.series(xi0, int(1.2 / (2 * r0 * r0)) + 40)
        Y = np.concatenate([Yb, Yt])
        out, rprev = {}, r0
        nb, ns, nt = self.nb, self.nt, self.nt
        for r1 in sorted(r1s):
            Y = self.integrate(Y, "ray", rprev, r1, phi, rtol)
            rprev = r1
            Ye = self.integrate(Y, "arc", phi, 0.0, r1, rtol)
            Dt = Ye[nb:nb + ns * nt].reshape(ns, nt).T            # [harmonic a, seed b]
            Jm = Dt - np.conj(Dt[::-1, ::-1])
            if "jump_sum" in self.mut:
                Jm = Dt + np.conj(Dt[::-1, ::-1])
            out[r1] = (Jm, Dt)
        return out, (r0,) + info

    def demix(self, Jm, r1, NTH=64):
        """S[a, b]: harmonic a of the multiplier S(theta0) of seed b, rows scaled by 2 pi |K'(i nu omega)|"""
        w, k = self.w, self.tk
        if "raw" in self.mut:
            return Jm
        th = 2 * np.pi * np.arange(NTH) / NTH
        if self.flat:
            Pi = np.zeros(NTH)
        else:
            kk = np.fft.fftfreq(NTH, 1 / NTH)
            Fth = sum(v * np.exp(1j * mu * th) for mu, v in self.Fh.items()).real
            F2h = np.fft.fft(Fth ** 2) / NTH
            Pi = np.real(np.fft.ifft(np.where(kk != 0, F2h / (1j * kk + (kk == 0)), 0)) * NTH) / w
        if "nodemix" in self.mut:
            Pi = 0 * Pi
        Jth = np.exp(1j * np.outer(th, k)) @ Jm                   # [theta, seed]
        qh = np.fft.fft(Jth * np.exp(-Pi)[:, None], axis=0) / NTH
        sh = np.exp(2j * w * k * np.log(r1)) if "nodemix" not in self.mut else np.ones(len(k))
        S = qh[k % NTH, :] * sh[:, None]
        sc = np.exp(1 / (2 * r1 * r1)) * r1 ** (-2 * self.F2 + 2 * self.mu)
        kp = np.array([abs(I.Kp(1j * v * w)) for v in k])
        return S * sc / (2 * np.pi * kp)[:, None]

    def det(self, mu, r1=0.2, rtol=1e-12):
        """real part of det S (even size) or imaginary part (odd size), with the other part as a check"""
        out, info = self.jumps(mu, (r1,), rtol)
        S = self.demix(out[r1][0], r1)
        d = np.linalg.det(S)
        sv = np.linalg.svd(S, compute_uv=False)
        val, off = (d.real, d.imag) if self.nt % 2 == 0 else (d.imag, d.real)
        return val, off, sv, info


def scan(st, lo, hi, npts, r1, rtol, log=print):
    """values of the real determinant on a grid, and the zeros by Brent on sign changes"""
    mus = np.linspace(lo, hi, npts)
    vals = []
    for mu in mus:
        t0 = time.time()
        v, off, sv, info = st.det(mu, r1, rtol)
        vals.append(v)
        log(f"  mu {mu:+.6f}  det {v:+.6e}  (other part {off:+.1e})  smin/smax {sv.min() / sv.max():.2e}  "
            f"[{time.time() - t0:.1f} s, series j {info[1]},{info[2]}]")
    zeros = []
    for a in range(npts - 1):
        if vals[a] * vals[a + 1] < 0:
            f = lambda m: st.det(m, r1, rtol)[0]
            z = brentq(f, mus[a], mus[a + 1], xtol=1e-12, rtol=1e-13)
            zeros.append(z)
            log(f"  zero at mu = {z:.10f}")
    return mus, vals, zeros


def zeros_in(st, lo, hi, npts, r1, rtol, log=None):
    """zeros of the real determinant in [lo, hi]: grid, then Brent on each sign change"""
    mus = np.linspace(lo, hi, npts)
    vals = [st.det(m, r1, rtol)[0] for m in mus]
    out = []
    for a in range(npts - 1):
        if vals[a] * vals[a + 1] < 0:
            out.append(brentq(lambda m: st.det(m, r1, rtol)[0], mus[a], mus[a + 1], xtol=1e-12, rtol=1e-13))
    return out


def check(a, x, head):
    """the controls of the issue, each with a pass criterion declared in README.md; exit 1 if one fails"""
    mut = [m for m in a.mutate.split(",") if m]
    M, r1, rtol = a.M, a.r1, a.rtol
    res, bad = [], 0

    def rep(tag, ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  {tag}  {text}", flush=True)
        res.append({"tag": tag, "ok": bool(ok), "text": text})

    # K1: the background series of this code equals inner_np.Inner.series_at (CLD's), same input
    st = Stokes(M, x, "test", "odd", mut)
    r0 = st.r0_for()
    xi0 = r0 * np.exp(1j * (np.pi / 2 + I.DELTA) / 2)
    J = int(1.2 / (2 * r0 * r0)) + 40
    Yb, Yt, info = st.series(xi0, J)
    ref, jt, terr = st.bg.series_at(xi0, J=J)
    d = np.abs(Yb - ref).max() / np.abs(ref).max()
    rep("K1 background series = CLD's series_at", d < 1e-14, f"max rel diff {d:.2e} (truncation index {info[0]} vs {jt})")
    # K2: planted heat equation, even class: zeros at -1, -2, -3 (the Psi system does not see psi = const)
    sf = Stokes(M, x, "flat", "even", mut)
    z = zeros_in(sf, -3.5, -0.5, 13, 0.3, rtol)
    err = max(abs(np.array(z) - np.array([-3.0, -2.0, -1.0]))) if len(z) == 3 else float("inf")
    rep("K2 planted heat modes mu = -1, -2, -3 (even class)", err < 1e-6, f"zeros {['%.9f' % v for v in z]} max |err| {err:.1e}")
    # K3: boost mu = 0 (test mode, odd class) and its jump equals CLD's background jump
    z = zeros_in(Stokes(M, x, "test", "odd", mut), -0.12, 0.12, 5, r1, rtol)
    zb = min(z, key=abs) if z else float("inf")
    rep("K3 boost: zero of the test field at mu = 0", abs(zb) < 1e-4, f"zero at {zb:.3e} (all in +-0.12: {['%.2e' % v for v in z]})")
    # K4: CLD's Proposition 5: full linearization has growth rates 0, 1 (exact) and 2 (exact at D = inf)
    sg = Stokes(M, x, "full", "odd", mut)
    tol2 = {1: 0.5, 3: 1.5e-2, 5: 1e-3, 7: 1e-4}[M]
    got = []
    for c0, w0, tol in ((0.0, 0.06, 2e-3), (1.0, 0.06, 2e-3), (2.0, 0.12, tol2)):
        z = zeros_in(sg, c0 - w0, c0 + w0, 5, r1, rtol)
        zz = min(z, key=lambda v: abs(v - c0)) if z else float("inf")
        got.append(zz)
        rep(f"K4 CLD Prop. 5: full linearization zero at lambda = {c0:g}", abs(zz - c0) < tol,
            f"zero at {zz:.7f} (|err| {abs(zz - c0):.1e}, tolerance {tol:g})")
    print(f"exit {1 if bad else 0}", flush=True)
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps({"cmd": "check", "M": M, "mutate": mut, "cld": head, "r1": r1, "rtol": rtol,
                                "checks": res}) + "\n")
    return 1 if bad else 0


def result(a, x, head):
    """real zeros of the test field's determinant (odd class) near -1 and -2, at several r1 and rtol"""
    out = []
    for r1 in [float(v) for v in a.r1s.split(",")]:
        for rtol in [float(v) for v in a.rtols.split(",")]:
            st = Stokes(a.M, x, "test", "odd", [m for m in a.mutate.split(",") if m], a.Mt)
            t0 = time.time()
            row = {"M": a.M, "Mt": st.Mt, "r1": r1, "rtol": rtol, "cld": head, "zeros": {}}
            for name, lo, hi in (("zero1", -1.25, -0.75), ("zero2", -2.25, -1.75), ("boost", -0.12, 0.12)):
                row["zeros"][name] = zeros_in(st, lo, hi, a.npts, r1, rtol)
            row["seconds"] = time.time() - t0
            print(f"M {a.M} r1 {r1} rtol {rtol:g}: " + "  ".join(f"{k} {['%.9f' % v for v in z]}" for k, z in row["zeros"].items())
                  + f"  [{row['seconds']:.0f} s]", flush=True)
            out.append(row)
            if a.out:
                with open(a.out, "a") as f:
                    f.write(json.dumps(row) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["scan", "series_check", "check", "result", "boostjump"])
    ap.add_argument("--M", type=int, default=3, help="background harmonics")
    ap.add_argument("--Mt", type=int, default=None, help="test-field harmonics (default M)")
    ap.add_argument("--mode", default="test", choices=["test", "flat", "full"])
    ap.add_argument("--parity", default="odd", choices=["odd", "even"])
    ap.add_argument("--lo", type=float, default=-1.5)
    ap.add_argument("--hi", type=float, default=-0.5)
    ap.add_argument("--npts", type=int, default=11)
    ap.add_argument("--r1", type=float, default=0.2)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--r1s", default="0.2")
    ap.add_argument("--rtols", default="1e-12")
    ap.add_argument("--out", default=None, help="append JSON records here")
    ap.add_argument("--mutate", default="")
    ap.add_argument("--bg", default=None, help="JSON from mu_inf_stokes_bg.py: refined background x (full precision)")
    a = ap.parse_args()
    head = cld_state()
    print(f"CLD {CLD} at {head}; M {a.M} Mt {a.Mt} mode {a.mode} parity {a.parity} mutate '{a.mutate}' r1 {a.r1} rtol {a.rtol}",
          flush=True)
    x = json.load(open(a.bg))["x"] if a.bg else BG[a.M]
    if a.cmd == "boostjump":
        # the test field at mu = 0 seeded with 2F is the boost: its jump must equal CLD's background jump
        st = Stokes(a.M, x, "test", "odd", [m for m in a.mutate.split(",") if m])
        out, info = st.jumps(0.0, (a.r1,), a.rtol)
        Jm = out[a.r1][0]
        alpha = np.array([2 * st.Fh.get(int(k), 0) for k in st.tk])
        mine = Jm @ alpha
        Jd = st.bg.jumps((a.r1,), rtol=a.rtol)[0][a.r1]
        cld = np.array([Jd[int(k) + st.bg.L] for k in st.tk])
        print(f"boost jump of the test field  {np.abs(mine)}\nCLD background jump           {np.abs(cld)}")
        print(f"max |mine - CLD| {np.abs(mine - cld).max():.3e}; max |CLD| {np.abs(cld).max():.3e}; "
              f"max |J entry| of the test matrix {np.abs(Jm).max():.3e}")
        sys.exit(0)
    if a.cmd == "check":
        sys.exit(check(a, x, head))
    if a.cmd == "result":
        sys.exit(result(a, x, head))
    st = Stokes(a.M, x, a.mode, a.parity, [m for m in a.mutate.split(",") if m], a.Mt)
    print(f"  w/w_inf {st.x[1]}  test harmonics {list(st.tk)}  r0 {st.r0_for():.4f}", flush=True)
    if a.cmd == "series_check":
        r0 = st.r0_for()
        xi0 = r0 * np.exp(1j * (np.pi / 2 + I.DELTA) / 2)
        Yb, Yt, info = st.series(xi0, int(1.2 / (2 * r0 * r0)) + 40)
        ref, jt, terr = st.bg.series_at(xi0, J=int(1.2 / (2 * r0 * r0)) + 40)
        print(f"bg series: mine vs inner_np.series_at max |diff| {np.abs(Yb - ref).max():.3e} (|ref| {np.abs(ref).max():.3e}), "
              f"jt {info[0]} vs {jt}")
        return
    scan(st, a.lo, a.hi, a.npts, a.r1, a.rtol)


if __name__ == "__main__":
    main()
