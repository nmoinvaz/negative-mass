#!/usr/bin/env python3
"""The first 1/n correction mu_1 of the test-field decay rate on the D = infinity inner solution (issue #361).

Route: choptuik-large-d's (CLD) first-order selection (notes/FIRST_ORDER.md, read only) applied to the test field of
#34 (mu_inf_stokes.py, imported unchanged). Everything is a jet of the lateral Stokes-jump integration of CLD's
solver/inner_pert/first_order_jet.py (imported, not changed). Design, controls and mutations: mu_first_order.md.

Equations to O(eps), eps = 1/n, L = xi^2 d_xi + xi (omega d_theta + lambda), E = y^2/2, Psi = sigma^2/2 - xi y y_xi:
    L y = c sigma - eps c (sigma - xi sigma_xi - E sigma),  L sigma = c xi y_xi + (c E + eps c Psi) y - c y,
    xi c_xi = c E + eps c Psi.
A test field (u, s) obeys the same two equations in (y, sigma) -> (u, s) where they are linear, with c, E, Psi of the
background and no delta c (command p0 derives this from the exact equations).

Commands (all print PASS/FAIL lines or records; exit 1 if a check fails):
    p0                       sympy: the O(eps) test equations from the exact equations (mutation p0sign)
    check   --M 3 [--k0]     K0 (with --k0), K1, K2, K3, P1 at one (r1, rtol); mutations by --mutate=; --bg i34|cld picks the
                             background zero (#34's refined x, or CLD's stored first-order zero)
    result  --M 3 --r1s ..   mu_1 of the first zero (+ --second, boost unless --noboost, --gauge0) per (r1, rtol), records to --out
    flat                     P2: flat space (c = 1), theta-independent test field, zeros -1, -2, -3 and mu_1 = 0
    pilot   --M 3            time the omega_1 step and one jet pass
    table   RAWDIR           the numbers of mu_first_order.md from the raw records

Mutations (--mutate=NAME[,NAME]): p0sign, q1y (CLD's), gauge, pgauge, omega1x, tdc, jumpsum, musign (flat only).
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CLD = os.environ.setdefault("CLD_CLONE", os.path.expanduser("~/cld360"))
sys.path.insert(0, os.path.join(CLD, "solver", "inner_pert"))
sys.path.insert(0, HERE)
import first_order_jet as FJ                                                # noqa: E402  (CLD, read only)
from first_order_jet import JetModel, Dir, Fh_from, dFh, F2h, demix_matrix, ri, W0   # noqa: E402

T0 = time.time()
MUT = set()


def log(*a):
    print(*a, f"[{time.time() - T0:.0f} s]", flush=True)


def cld_state():
    dirty = subprocess.run(["git", "status", "--porcelain"], cwd=CLD, capture_output=True, text=True).stdout.strip()
    head = subprocess.run(["git", "rev-parse", "--short=9", "HEAD"], cwd=CLD, capture_output=True, text=True).stdout.strip()
    if dirty:
        sys.exit(f"refusing to run: {CLD} has local changes")
    return head


# ---------------------------------------------------------------- the jet model with a test sector
class TestJetModel(JetModel):
    """JetModel in which every component that contains a perturbation direction is a test field: its c-sector (E, cE,
    Psi, c products, everything computed in the even space) is zeroed, so delta c = 0 and the test field sees the
    background's c, E, Psi only. test=False is CLD's own full linearization (delta c dynamic)."""

    def __init__(self, *a, test=True, **k):
        super().__init__(*a, **k)
        self.test = test
        self.tcomp = np.array([bool(m & self.pertbits) for m in self.masks]) if test else np.zeros(self.nc, bool)

    def mul(self, a, b, space):
        out = super().mul(a, b, space)
        if self.test and space is self.even:
            out[self.tcomp] = 0
        return out

    def jumps(self, r1s=(0.2,), r0=None, rtol=1e-12):
        out, info = super().jumps(r1s, r0, rtol)
        if "jumpsum" in MUT:
            out = {r: self.ends[r][0] + np.conj(self.ends[r][0][:, ::-1]) for r in out}
        return out, info


def gauge_data(g1):
    s = -1.0
    if "gauge" in MUT:
        s = 1.0
    return {k: s * v for k, v in g1.items()}


# ---------------------------------------------------------------- linear algebra of CLD's route (restated)
def schur_solve(K, b):
    """solve K x = b by eliminating the harmonic >= 3 rows and columns first (the jumps of the high harmonics leak into
    the harmonic-1 rows with weights up to 1e4 at M = 3)"""
    if K.shape[0] == 2:
        return np.linalg.solve(K, b)
    Kll, Klh, Khl, Khh = K[:2, :2], K[:2, 2:], K[2:, :2], K[2:, 2:]
    X = np.linalg.solve(Khh, Khl)
    y = np.linalg.solve(Khh, b[2:])
    xl = np.linalg.solve(Kll - Klh @ X, b[:2] - Klh @ y)
    return np.concatenate([xl, y - X @ xl])


def null_vectors(S):
    """right and left near-null vectors f, ell of S (S f ~ 0, ell S ~ 0) by block elimination of the harmonics >= 3;
    returns f, ell and the singular values of the 2 x 2 Schur complement"""
    if S.shape[0] == 2:
        U, sv, Vt = np.linalg.svd(S)
        return Vt[-1], U[:, -1], sv
    Sll, Slh, Shl, Shh = S[:2, :2], S[:2, 2:], S[2:, :2], S[2:, 2:]
    X = np.linalg.solve(Shh, Shl)
    U, sv, Vt = np.linalg.svd(Sll - Slh @ X)
    e, ll = Vt[-1], U[:, -1]
    f = np.concatenate([e, -X @ e])
    lh = -np.linalg.solve(Shh.T, Slh.T @ ll)
    return f, np.concatenate([ll, lh]), sv


def pert_basis(M):
    out = []
    for nu in range(1, M + 1, 2):
        out.append({nu: 1 / 2j, -nu: -1 / 2j})
        out.append({nu: 0.5, -nu: 0.5})
    return out


def profile_of(vec, M):
    out = {}
    for b, c in zip(pert_basis(M), vec):
        for k, v in b.items():
            out[k] = out.get(k, 0) + c * v
    return out


# ---------------------------------------------------------------- one jet pass = residual rows of every component
def hprof(a, M):
    """profile from the coordinates a of the harmonics >= 3 in the (sin 3, cos 3, sin 5, cos 5, ...) basis"""
    out = {}
    for j, aj in enumerate(a):
        for k, v in pert_basis(M)[2 + j].items():
            out[k] = out.get(k, 0) + aj * v
    return out


def addprof(p, q):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, 0) + v
    return out


class Ctx:
    """One (M, x, r1, rtol). The jumps of the harmonics >= 3 leak into the harmonic-1 rows with weights up to 1e11 at
    M = 5, so every harmonic-1 direction and every free-standing component is deflated: seeds in the harmonics >= 3 are
    added, from the block solve a <- a - S_HH^-1 J_H, until the jump of those harmonics stops falling (the same idea as
    CLD's `first_order_hier.py`, restated; not imported). Quantities that enter the result are invariant under it."""

    def __init__(self, M, x, r1=0.2, rtol=1e-12, maxdef=6):
        self.M, self.x, self.r1, self.rtol, self.maxdef = M, np.array(x, float), r1, rtol, maxdef
        self.npar = M + 1
        self.nH = self.npar - 2
        self.passes = 0
        self.secs = 0.0
        self.hist = {}

    def run(self, dirs, masks, data, test=False):
        M, x = self.M, self.x
        t0 = time.time()
        jm = TestJetModel(M, W0 * x[1], Fh_from(x, M), dirs, masks, data, test=test)
        J, info = jm.jumps((self.r1,), rtol=self.rtol)
        dm = demix_matrix(x, M, self.r1)
        R = np.array([ri(dm(J[self.r1][c])) for c in range(jm.nc)])
        self.passes += 1
        self.secs += time.time() - t0
        return R, jm

    # --- the background's O(1/n) selection (CLD steps 1-2)
    def _pass_params(self, aA, aW, an, gauge_zero):
        M, n = self.M, self.npar
        dirs, masks, data = [], [0], {}
        for p in range(n):
            dirs.append(Dir(f"x{p}", omega=W0 if p == 1 else 0.0))
            masks.append(1 << p)
            seed = dFh(p, M)
            if p == 0 and self.nH:
                seed = addprof(seed, hprof(aA, M))
            if p == 1 and self.nH:
                seed = hprof(aW, M)
            data[1 << p] = (seed, {})
        dirs.append(Dir("n", q1=True))
        masks.append(1 << n)
        g1 = F2h(Fh_from(self.x, M), M)
        data[1 << n] = (hprof(an, M) if self.nH else {}, {} if gauge_zero else gauge_data(g1))
        return self.run(dirs, masks, data)[0]

    def omega1(self, gauge_zero=False):
        M, n, nH = self.M, self.npar, self.nH
        aA, aW, an = np.zeros(nH), np.zeros(nH), np.zeros(nH)
        R = self._pass_params(aA, aW, an, gauge_zero)
        K0 = R[1:1 + n].T
        KHH = K0[2:, 2:]
        hist, best = [], None
        for it in range(self.maxdef if nH else 0):
            Kc, Jn = R[1:1 + n].T, R[1 + n]
            hn = float(np.linalg.norm(np.concatenate([Kc[2:, 0], Kc[2:, 1], Jn[2:]])))
            hist.append(hn)
            if best is None or hn < best[0]:
                best = (hn, aA.copy(), aW.copy(), an.copy(), R)
            else:
                break
            if hn < 1e-8:
                break
            aA = aA - np.linalg.solve(KHH, Kc[2:, 0])
            aW = aW - np.linalg.solve(KHH, Kc[2:, 1])
            an = an - np.linalg.solve(KHH, Jn[2:])
            R = self._pass_params(aA, aW, an, gauge_zero)
        if best is None:
            best = (0.0, aA, aW, an, R)
        _, aA, aW, an, R = best
        Kc, Jn = R[1:1 + n].T, R[1 + n]
        self.hist["omega1"] = hist
        if nH:
            Kll, KlH, KcHl = Kc[:2, :2], K0[:2, 2:], Kc[2:, :2]
            X = np.linalg.solve(KHH, np.column_stack([KcHl, Jn[2:]]))
            dxl = np.linalg.solve(Kll - KlH @ X[:, :2], -(Jn[:2] - KlH @ X[:, 2]))
            y = -X[:, 2] - X[:, :2] @ dxl
            dx = np.concatenate([dxl, aA * dxl[0] + aW * dxl[1] + an + y])
        else:
            dx = np.linalg.solve(Kc, -Jn)
        return dict(dx=dx, omega1=W0 * dx[1], Jn_l=Jn[:2].tolist(), defl=hist, K0=K0)

    def refine(self, maxit=6, tol=1e-9):
        """CLD step 1: Newton on the Schur-corrected harmonic-1 residual of the background at this (r1, rtol), exact
        Jacobian from the jets; keeps the x with the smallest corrected residual. The corrected residual is
        r_l - K_lH K_HH^-1 r_H (the harmonics >= 3 are small at a zero; the correction removes their leakage)."""
        n, nH = self.npar, self.nH
        z = np.zeros(nH)
        best, hist = None, []
        for it in range(maxit):
            try:
                R = self._pass_params(z, z, z, False)
            except (ValueError, RuntimeError):
                break
            K, r = R[1:1 + n].T, R[0]
            X = np.linalg.solve(K[2:, 2:], np.column_stack([K[2:, :2], r[2:]]))
            rc = r[:2] - K[:2, 2:] @ X[:, 2]
            Kc = K[:2, :2] - K[:2, 2:] @ X[:, :2]
            nr = float(np.linalg.norm(rc))
            hist.append(nr)
            if not np.isfinite(nr):
                break
            if best is None or nr < best[0]:
                best = (nr, self.x.copy())
            else:
                break
            if nr < tol:
                break
            dxl = -np.linalg.solve(Kc, rc)
            dxH = -X[:, 2] - X[:, :2] @ dxl
            xn = self.x + np.concatenate([dxl, dxH])
            if not np.all(np.isfinite(xn)) or not np.isfinite(nr):
                break
            self.x = xn
        if best is not None:
            self.x = best[1]
        self.hist["refine"] = hist
        return hist

    def K1profile(self, dx):
        K1 = {}
        for p in range(self.npar):
            if p == 1:
                continue
            for k, v in dFh(p, self.M).items():
                K1[k] = K1.get(k, 0) + dx[p] * v
        return K1

    # --- jump matrix of the perturbation seeds (CLD step 3); test = the test field, else the full linearization
    def _pass_matrix(self, lam, test, a):
        M = self.M
        basis = pert_basis(M)
        nb = len(basis)
        dirs = [Dir(f"pert{i}", lam=lam) for i in range(nb)] + [Dir("l", dlam=True)]
        lb = 1 << nb
        masks = [0] + [1 << i for i in range(nb)] + [(1 << i) | lb for i in range(nb)]
        data = {}
        for i in range(nb):
            seed = basis[i]
            if i < 2 and self.nH:
                seed = addprof(seed, hprof(a[:, i], M))
            data[1 << i] = (seed, {})
        R, jm = self.run(dirs, masks, data, test=test and "tdc" not in MUT)
        return R[1:1 + nb].T, R[1 + nb:1 + 2 * nb].T

    def smatrix(self, lam, test):
        """S (columns 0, 1 deflated) and dS/dlam, and the deflation coordinates a (nH x 2)"""
        nH = self.nH
        a = np.zeros((nH, 2))
        S, dS = self._pass_matrix(lam, test, a)
        if not nH:
            return S, dS, a
        SHH = S[2:, 2:]
        best, hist = None, []
        for it in range(self.maxdef):
            hn = float(np.linalg.norm(S[2:, :2]))
            hist.append(hn)
            if best is None or hn < best[0]:
                best = (hn, a.copy(), S, dS)
            else:
                break
            if hn < 1e-8:
                break
            a = a - np.linalg.solve(SHH, S[2:, :2])
            S, dS = self._pass_matrix(lam, test, a)
        self.hist["matrix"] = hist
        _, a, S, dS = best
        S = S.copy()
        S[2:, 2:] = SHH
        return S, dS, a

    def find_root(self, lam, test, deflate=(), maxit=12, cap=0.15, tol=2e-9):
        """Newton on det S'_ll(lam) / prod (lam - d), S'_ll the 2 x 2 block of the deflated harmonic-1 columns"""
        prev = None
        for it in range(maxit):
            S, dS, a = self.smatrix(lam, test)
            dSch = dS[:2, :2] - S[:2, 2:] @ np.linalg.solve(S[2:, 2:], dS[2:, :2]) if self.nH else dS[:2, :2]
            dl = np.trace(np.linalg.solve(S[:2, :2], dSch)) - sum(1 / (lam - d) for d in deflate)
            step = float(np.clip(-1 / dl, -cap, cap))
            log(f"   root it {it}: {lam:.12f} step {step:+.2e}")
            if prev is not None and abs(step) >= abs(prev) and abs(step) < 1e-8:
                break
            lam += step
            prev = step
            if abs(step) < tol:
                break
        S, dS, a = self.smatrix(lam, test)
        return lam, S, dS, a

    def null_vectors(self, S, a):
        """f (profile coordinates), ell for S with deflated harmonic-1 columns"""
        nH = self.nH
        U, sv, Vt = np.linalg.svd(S[:2, :2])
        e, ll = Vt[-1], U[:, -1]
        if not nH:
            return e, ll, sv
        SHH, SlH, SHl = S[2:, 2:], S[:2, 2:], S[2:, :2]
        y = -np.linalg.solve(SHH, SHl @ e)
        f = np.concatenate([e, a @ e + y])
        lH = -np.linalg.solve(SHH.T, SlH.T @ ll)
        return f, np.concatenate([ll, lH]), sv

    # --- first-order shift of a zero: hyper-dual (e, n, l)
    def _pass_shift(self, lam, test, prof, dx, aen, ael, omega_scale, gauge_zero, h1):
        M = self.M
        Fh = Fh_from(self.x, M)
        g1 = F2h(Fh, M)
        K1 = self.K1profile(dx)
        e, n, l = 1, 2, 4
        dirs = [Dir("pert", lam=lam), Dir("n", q1=True, omega=W0 * dx[1] * omega_scale), Dir("l", dlam=True)]
        masks = [0, e, n, e | n, e | l]
        gd = {} if gauge_zero else gauge_data(g1)
        gen = {} if (test or gauge_zero) else {k: (-v if "pgauge" in MUT else v) for k, v in gauge_data(h1).items()}
        data = {e: (prof, {}), n: (K1, gd),
                e | n: (hprof(aen, M) if self.nH else {}, gen)}
        if self.nH:
            data[e | l] = (hprof(ael, M), {})
        R, jm = self.run(dirs, masks, data, test=test and "tdc" not in MUT)
        idx = jm.idx
        return R[idx[e]], R[idx[n]], R[idx[e | n]], R[idx[e | l]]

    def shift(self, lam, S, a, test, dx, omega_scale=1.0, gauge_zero=False):
        """lam1 = -(ell . J_en) / (ell . J_el), f and ell the null vectors of S(lam); J_en, J_el deflated"""
        M, nH = self.M, self.nH
        f, ell, sv = self.null_vectors(S, a)
        f = f / f[np.argmax(np.abs(f))]
        prof = profile_of(f, M)
        Fh = Fh_from(self.x, M)
        h1 = {}
        if not test:
            for a_, fa in Fh.items():
                for b_, fb in prof.items():
                    if abs(a_ + b_) <= M + 1:
                        h1[a_ + b_] = h1.get(a_ + b_, 0) + 2 * fa * fb
        aen, ael = np.zeros(nH), np.zeros(nH)
        SHH = S[2:, 2:]
        hist, best = [], None
        for it in range(self.maxdef):
            Je, Jn, Jen, Jel = self._pass_shift(lam, test, prof, dx, aen, ael, omega_scale, gauge_zero, h1)
            hn = float(np.linalg.norm(np.concatenate([Jen[2:], Jel[2:]]))) if nH else 0.0
            hist.append(hn)
            if best is None or hn < best[0]:
                best = (hn, Je, Jn, Jen, Jel)
            else:
                break
            if not nH or hn < 1e-8:
                break
            aen = aen - np.linalg.solve(SHH, Jen[2:])
            ael = ael - np.linalg.solve(SHH, Jel[2:])
        self.hist["shift"] = hist
        _, Je, Jn, Jen, Jel = best
        den = ell @ Jel
        return dict(lam1=-(ell @ Jen) / den, ell_Je=float(ell @ Je), ell_Jel=float(den), ell_Jen=float(ell @ Jen),
                    sv=sv.tolist(), f=f.tolist(), Jn_norm=float(np.linalg.norm(Jn)), defl=hist)


# ---------------------------------------------------------------- P2: flat space, theta-independent test field
class FlatModel(TestJetModel):
    """c = 1, no gravity, no background (F = 0): y, sigma, c live on the harmonic 0 only. The test field is then the
    radial wave equation of flat space in D = n + 2 dimensions, whose polynomial solutions t, t^2 + r^2/(D-1), ... are
    exact at every D: mu = -1, -2, -3 and mu_1 = 0."""

    def __init__(self, dirs, masks, data):
        super().__init__(1, W0, {}, dirs, masks, {}, test=True)
        self.odd = self.k == 0
        self.even = self.k == 0
        self.F = np.zeros(2 * self.L + 1, complex)
        self.d0 = np.zeros((self.nc, 2 * self.L + 1), complex)
        self.g0 = np.zeros((self.nc, 2 * self.L + 1), complex)
        self.g0[0][self.L] = 1.0
        self.d0[0][self.L] = 1e-30        # series truncation is read off the background's magnitudes: a zero one cuts it at one term
        for m, (fk, gk) in data.items():
            self.d0[self.idx[m]] = 2 * self._harm(fk) * self.odd
            self.g0[self.idx[m]] = self._harm(gk) * self.even


def flat_run(mu, r1, rtol, with_en):
    """returns Im J_0 rows (scaled) of the seed e, its mu-derivative e|l and (with_en) the 1/n component e|n"""
    e, n, l = 1, 2, 4
    dirs = [Dir("pert", lam=-mu if "musign" in MUT else mu), Dir("n", q1=True), Dir("l", dlam=True)]
    masks = [0, e, e | l] + ([n, e | n] if with_en else [])
    jm = FlatModel(dirs, masks, {e: ({0: 0.5}, {})})
    J, info = jm.jumps((r1,), rtol=rtol)
    sc = np.exp(1 / (2 * r1 * r1)) / (2 * np.pi * abs(FJ.Kp(0.0)))
    row = lambda c: (J[r1][jm.idx[c]][jm.L].imag) * sc
    out = dict(Je=row(e), Jel=row(e | l))
    if with_en:
        out["Jen"] = row(e | n)
    return out


def flat(a, head):
    """P2: zeros of the flat test field near -1, -2, -3 and their first-order shifts"""
    res, bad = [], 0
    for start, tgt in ((-0.98, -1.0), (-1.98, -2.0), (-2.98, -3.0)):
        from scipy.optimize import brentq
        lo, hi = tgt - 0.1, tgt + 0.1
        flo, fhi = flat_run(lo, a.r1, a.rtol, False)["Je"], flat_run(hi, a.r1, a.rtol, False)["Je"]
        if flo * fhi > 0:
            mu = float("nan")
        else:
            mu = brentq(lambda m: flat_run(m, a.r1, a.rtol, False)["Je"], lo, hi, xtol=1e-13, rtol=1e-13)
        mu1 = float("nan")
        if mu == mu:
            o = flat_run(mu, a.r1, a.rtol, True)
            mu1 = float(-o["Jen"] / o["Jel"])
        ok = mu == mu and abs(mu - tgt) < 1e-6 and abs(mu1) < 1e-4
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  P2 flat zero near {tgt:g}: mu_0 {mu:.10f} (|err| {abs(mu - tgt):.1e}, tol 1e-6), "
              f"mu_1 {mu1:.3e} (tol 1e-4)", flush=True)
        res.append(dict(tag=f"P2 {tgt:g}", ok=bool(ok), mu0=mu, mu1=float(mu1)))
    print(f"exit {1 if bad else 0}", flush=True)
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps(dict(kind="check", M=0, mutate=sorted(MUT), cld=head, r1=a.r1, rtol=a.rtol, checks=res)) + "\n")
    return 1 if bad else 0


# ---------------------------------------------------------------- background data
def load_bg(M, which="i34"):
    if which == "cld":
        return json.load(open(os.path.join(CLD, "solver", "inner_pert", "data", f"first_order_hier_M{M}_xi0.2.json")))["x"]
    for base in (os.environ.get("RAW34", os.path.expanduser("~/raw361/r/I34-mac")),):
        fn = os.path.join(base, f"bg_M{M}_run01.json")
        if os.path.exists(fn):
            return json.load(open(fn))["x"]
    raise SystemExit(f"no refined background for M = {M}")


# ---------------------------------------------------------------- P0: the O(eps) test equations from the exact ones
def p0():
    import sympy as sp
    xi, tau, nu = sp.symbols("xi tau nu", positive=True)
    y = sp.Function("y")(xi, tau); sg = sp.Function("sigma")(xi, tau); c = sp.Function("c")(xi, tau)
    u = sp.Function("u")(xi, tau); s = sp.Function("s")(xi, tau)
    n = nu ** -2
    x = xi / nu
    E = y ** 2 / 2
    Psi = sg ** 2 / 2 - xi * y * sp.diff(y, xi)
    eta = E + nu ** 2 * (E + Psi)                 # eta slaved to the background (CLD FIRST_ORDER 1)
    b = 1 + eta * nu ** 2
    G = (n - 1) * c * (b - 1)
    dx = lambda f: sp.diff(f, xi) * nu
    p = (u + nu * s) / 2
    m = (nu * s - u) / 2
    E_p = x * (x - c) * dx(p) + x * sp.diff(p, tau) - G * p + c * p - n / 2 * c * (p + m)
    E_m = x * (x + c) * dx(m) + x * sp.diff(m, tau) + G * m - c * m + n / 2 * c * (p + m)
    Ey = sp.expand(nu * (E_p - E_m))
    Es = sp.expand(E_p + E_m)
    L = lambda f: xi ** 2 * sp.diff(f, xi) + xi * sp.diff(f, tau)
    sgn = -1 if "p0sign" in MUT else 1
    cl_u = L(u) - (c * s - sgn * nu ** 2 * c * (s - xi * sp.diff(s, xi) - E * s))
    cl_s = L(s) - (c * xi * sp.diff(u, xi) + (c * E + nu ** 2 * c * Psi) * u - c * u)
    bad = 0
    for name, ex, cl in (("y equation of the test field", Ey, cl_u), ("sigma equation of the test field", Es, cl_s)):
        e = sp.expand(ex)
        tr = sum(e.coeff(nu, k) * nu ** k for k in range(0, 3))
        d = sp.simplify(sp.expand(tr - cl))
        d2 = sp.simplify(sp.expand(tr + cl))
        odd = [k for k in (1, 3) if sp.simplify(e.coeff(nu, k)) != 0]
        ok = (d == 0 or d2 == 0) and not odd
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  P0 {name}: exact equation to O(nu^2) vs the claimed form: "
              f"{'equal' if d == 0 else ('equal up to sign' if d2 == 0 else 'different')}; odd powers of nu {odd}",
              flush=True)
    print(f"exit {1 if bad else 0}", flush=True)
    return 1 if bad else 0


# ---------------------------------------------------------------- checks
CRIT = {  # declared in mu_first_order.md before the runs of record
    3: dict(w1=-23.709, w1_tol=5e-4, w1_stored=-23.70893486, lam=2.006804, lam_tol=1e-5, l1=3.0797, l1_tol=1e-3),
    5: dict(w1=-24.1485, w1_tol=1.5e-3, lam=1.999669, lam_tol=1e-5, l1=3.023, l1_tol=2e-3),
}


def check(a, head):
    M = a.M
    x = load_bg(M, a.bg)
    cx = Ctx(M, x, a.r1, a.rtol)
    if not a.norefine:
        log(f"zero refinement: corrected residual norms {cx.refine()}")
    cr = CRIT[M]
    bad, res = 0, []

    def rep(tag, ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'PASS' if ok else 'FAIL'}  {tag}  {text}", flush=True)
        res.append(dict(tag=tag, ok=bool(ok), text=text))

    t0 = time.time()
    # K1
    o = cx.omega1()
    dx = o["dx"]
    w1 = o["omega1"]
    log(f"omega1 {w1:.6f}; dx {np.array2string(dx, precision=6)}; deflation history {o['defl']}")
    ok = abs(w1 - cr["w1"]) < cr["w1_tol"] and (M != 3 or abs(w1 - cr["w1_stored"]) < cr["w1_tol"])
    rep("K1 omega_1 (CLD's -23.709 / -24.1485)", ok, f"omega1 {w1:.6f}, target {cr['w1']}, tol {cr['w1_tol']:g}")
    if a.only_k1:
        return finish(a, head, res, bad, M, dict(omega1=w1, dx=dx.tolist()))
    # K2
    lam, S, dS, aa = cx.find_root(2.0, False, deflate=(0.0, 1.0))
    ok2 = abs(lam - cr["lam"]) < cr["lam_tol"]
    sh = cx.shift(lam, S, aa, False, dx)
    l1 = sh["lam1"]
    ok3 = abs(l1 - cr["l1"]) < cr["l1_tol"]
    rep("K2 lambda* and lambda_1 (CLD's 2.006804 / 3.0797)", ok2 and ok3,
        f"lambda* {lam:.9f} (target {cr['lam']}, tol {cr['lam_tol']:g}); lambda_1 {l1:.6f} (target {cr['l1']}, "
        f"tol {cr['l1_tol']:g}); ell.J_e {sh['ell_Je']:.2e} vs ell.J_el {sh['ell_Jel']:.2e}")
    # K3: lambda = 0
    S0, dS0, a0 = cx.smatrix(0.0, False)
    sh0 = cx.shift(0.0, S0, a0, False, dx)
    rep("K3 theta-shift mode lambda_1(0) = 0", abs(sh0["lam1"]) < 1e-3,
        f"lambda_1(0) {sh0['lam1']:.3e} (tolerance 1e-3); Schur singular values {sh0['sv']}")
    # P1: boost
    mu, Sb, dSb, ab = cx.find_root(0.0, True)
    shb = cx.shift(mu, Sb, ab, True, dx, omega_scale=1.1 if "omega1x" in MUT else 1.0)
    rep("P1 boost: zero at 0 and mu_1 = 0", abs(shb["lam1"]) < 1e-4 and abs(mu) < 1e-5,
        f"mu_0 {mu:.3e}, mu_1 {shb['lam1']:.3e} (tolerance 1e-4); ell.J_e {shb['ell_Je']:.2e} vs ell.J_el {shb['ell_Jel']:.2e}")
    if a.k0:
        import mu_inf_stokes as MS
        st = MS.Stokes(M, x, "test", "odd", [])
        z = MS.zeros_in(st, -1.05, -0.9, 5, a.r1, a.rtol) if M == 3 else MS.zeros_in(st, -1.1, -0.9, 5, a.r1, a.rtol)
        tgt = -0.9651545 if M == 3 else -1.0020146
        mu1z, S1, _, _ = cx.find_root(-0.95 if M == 3 else -0.99, True)
        okk = bool(z) and abs(z[0] - tgt) < (1e-5 if M == 3 else 2e-3) and abs(mu1z - z[0]) < 1e-5 and abs(mu) < 1e-5
        rep("K0 test field at eps = 0 against #34", okk, f"#34 code zeros {['%.7f' % v for v in z]}; jets zero {mu1z:.7f}; "
            f"boost zero {mu:.2e}")
    log(f"check wall time {time.time() - t0:.0f} s, {cx.passes} jet passes ({cx.secs:.0f} s)")
    return finish(a, head, res, bad, M, dict(omega1=w1, dx=dx.tolist(), lam=lam, lam1=l1, lam1_0=sh0["lam1"],
                                              mu_boost=mu, mu1_boost=shb["lam1"]))


def finish(a, head, res, bad, M, extra):
    print(f"exit {1 if bad else 0}", flush=True)
    if a.out:
        with open(a.out, "a") as f:
            f.write(json.dumps(dict(kind="check", M=M, mutate=sorted(MUT), cld=head, r1=a.r1, rtol=a.rtol, checks=res,
                                    **extra)) + "\n")
    return 1 if bad else 0


def result(a, head):
    M = a.M
    x = load_bg(M, a.bg)
    for r1 in [float(v) for v in a.r1s.split(",")]:
        for rtol in [float(v) for v in a.rtols.split(",")]:
            cx = Ctx(M, x, r1, rtol)
            t0 = time.time()
            row_ref = cx.refine() if not a.norefine else []
            o = cx.omega1()
            dx = o["dx"]
            row = dict(kind="result", M=M, bg=a.bg, r1=r1, rtol=rtol, cld=head, mutate=sorted(MUT), omega1=o["omega1"],
                       dx=dx.tolist(), x=cx.x.tolist(), refine=row_ref, zeros={})
            og = cx.omega1(gauge_zero=True) if a.gauge0 else None
            if og is not None:
                row["omega1_gauge0"] = og["omega1"]
            for name, start in (("first", -0.95 if M == 3 else -1.0), ("second", -2.0), ("boost", 0.0)):
                if (name == "second" and not a.second) or (name == "boost" and a.noboost):
                    continue
                mu, S, dS, aa = cx.find_root(start, True)
                sh = cx.shift(mu, S, aa, True, dx)
                row["zeros"][name] = dict(mu0=mu, mu1=sh["lam1"], ell_Je=sh["ell_Je"], ell_Jel=sh["ell_Jel"], sv=sh["sv"])
                log(f"M {M} r1 {r1} rtol {rtol:g}: {name} zero mu0 {mu:.9f}  mu1 {sh['lam1']:+.6f}")
                if a.gauge0 and name == "first":
                    sg = cx.shift(mu, S, aa, True, og["dx"], gauge_zero=True)
                    row["mu1_gauge0"] = sg["lam1"]
            row["seconds"] = time.time() - t0
            print(json.dumps(row), flush=True)
            if a.out:
                with open(a.out, "a") as f:
                    f.write(json.dumps(row) + "\n")
    return 0


def pilot(a, head):
    M = a.M
    x = load_bg(M, a.bg)
    cx = Ctx(M, x, a.r1, a.rtol)
    t0 = time.time()
    o = cx.omega1()
    log(f"pilot M {M}: omega1 {o['omega1']:.6f} in {time.time() - t0:.0f} s (one pass with {cx.npar + 2} components)")
    t0 = time.time()
    S, dS, aa = cx.smatrix(2.0, False)
    log(f"pilot M {M}: one perturbation-matrix pass ({1 + 2 * 2 * ((M + 1) // 2)} components) in {time.time() - t0:.0f} s")
    return 0


def conv(r, name):
    """a zero counts when the Schur complement of the deflated harmonic-1 block is singular to the noise floor
    (smallest/largest singular value <= 1e-4; the converged points have 1e-9 at M = 3 and 2e-5 to 4e-5 at M = 5)"""
    sv = r["zeros"][name]["sv"]
    return sv[1] / sv[0] <= 1e-4


def table(a):
    """the numbers of mu_first_order.md from the raw records (run_*.jsonl): per M and background the grid mean and half
    range S of mu_0 and mu_1, the truncation estimate and bar of the declared rules R1 to R3, and the check lines"""
    recs = []
    for fn in sorted(glob.glob(os.path.join(a.rawdir, "run_*.jsonl"))):
        recs += [json.loads(l) for l in open(fn) if l.strip()]
    print(f"records: {len(recs)} from {a.rawdir}")
    res = [r for r in recs if r["kind"] == "result" and not r["mutate"]]
    for r in res:
        r.setdefault("bg", "i34")
    summary = {}
    for M in sorted({r["M"] for r in res}):
        for name in ("first", "second", "boost"):
            for label, rows in (("A (#34's x)", [r for r in res if r["M"] == M and r["bg"] == "i34"]),
                                ("B (CLD's x)", [r for r in res if r["M"] == M and r["bg"] == "cld"]),
                                ("A+B", [r for r in res if r["M"] == M])):
                rows = [r for r in rows if name in r["zeros"]]
                bad = [r for r in rows if not conv(r, name)]
                for r in bad:
                    print(f"M {M} background {label:12s} {name:6s}: grid point r1 {r['r1']} rtol {r['rtol']:g} NOT CONVERGED "
                          f"(Schur sv ratio {r['zeros'][name]['sv'][1] / r['zeros'][name]['sv'][0]:.1e} > 1e-4; mu0 "
                          f"{r['zeros'][name]['mu0']:+.5f}, mu1 {r['zeros'][name]['mu1']:+.4f}): left out of the statistics below")
                    if name == "first" and label == "B (CLD's x)":
                        allv = [q["zeros"][name]["mu1"] for q in rows]
                        print(f"   with it included: mu1 half range {(max(allv) - min(allv)) / 2:.2f} over {len(allv)} points")
                rows = [r for r in rows if conv(r, name)]
                if not rows or (label == "A+B" and len({r["bg"] for r in rows}) < 2):
                    continue
                v = [r["zeros"][name]["mu1"] for r in rows]
                m0 = [r["zeros"][name]["mu0"] for r in rows]
                S1 = (max(v) - min(v)) / 2
                print(f"M {M} background {label:12s} {name:6s}: mu0 {np.mean(m0):+.7f} (half range {(max(m0) - min(m0)) / 2:.1e})  "
                      f"mu1 {np.mean(v):+.5f}  S {S1:.1e}  over {len(v)} grid points")
                summary[(M, label, name)] = (float(np.mean(v)), S1)
        for label, rows in (("A (#34's x)", [r for r in res if r["M"] == M and r["bg"] == "i34"]),
                            ("B (CLD's x)", [r for r in res if r["M"] == M and r["bg"] == "cld"])):
            if rows:
                w = [r["omega1"] for r in rows]
                tgt, tol = (-23.709, 5e-4) if M == 3 else (-24.1485, 1.5e-3)
                line = (f"M {M} background {label:12s} omega1 {np.mean(w):.5f}  S {(max(w) - min(w)) / 2:.1e}; per grid point "
                        + ", ".join(f"{x:.5f}{'' if abs(x - tgt) <= tol else ' (K1 FAIL)'}" for x in w))
                g = [r["mu1_gauge0"] for r in rows if "mu1_gauge0" in r]
                if g:
                    line += f"; gauge-0 variant: omega1 {np.mean([r['omega1_gauge0'] for r in rows if 'omega1_gauge0' in r]):.5f}, mu1 {np.mean(g):+.4f}"
                print(line)
    k3 = ("A+B" if (3, "A+B", "first") in summary else "A (#34's x)")
    if (3, "A (#34's x)", "first") in summary:
        m3, S3 = summary[(3, "A (#34's x)", "first")]
        k5 = "A+B" if (5, "A+B", "first") in summary else "B (CLD's x)"
        if (5, k5, "first") in summary:
            m5, S5 = summary[(5, k5, "first")]
            E5 = abs(m5 - m3) / 18.5
            U5 = E5 + S5
            print(f"R2: E5 = |mu1(5) - mu1(3)|/18.5 = {E5:.3e}, bar U5 = E5 + S5 = {U5:.3e} (S5 over {k5})")
            print(f"R3: mu1 = 0 is {'supported' if abs(m5) <= U5 else 'contradicted'} (|mu1(5)| = {abs(m5):.4f} against U5 = {U5:.4f})")
            print(f"remark, not a bar: alternating geometric limit with rho 19.5: {(19.5 * m5 + m3) / 20.5:+.4f}; "
                  f"E5 with rho 5: {abs(m5 - m3) / 4:.3f}")
            print(f"R1: acceptance 'mu1 to 1e-2' on the numerics: S3 {S3:.1e} ({'holds' if S3 <= 5e-3 else 'fails'}), "
                  f"S5 {S5:.1e} ({'holds' if S5 <= 5e-3 else 'fails'}); truncation estimate E5 {E5:.2e} ({'within' if E5 <= 1e-2 else 'above'} 1e-2)")
        else:
            print(f"R2: no truncation estimate (M = 5 not run); R3 at M = 3 alone: "
                  f"{'contradicted' if abs(m3) > 0.5 else 'undecided'} (|mu1(3)| = {abs(m3):.4f}, rule threshold 0.5)")
    for fn in sorted(glob.glob(os.path.join(a.rawdir, "expl_*.log"))):
        rows = [json.loads(l) for l in open(fn) if l.startswith("{")]
        rows = [r for r in rows if "mu" in r or "fit_zero" in r]
        pts = [r for r in rows if "mu" in r]
        if pts:
            print(f"exploratory (no declared rule) {os.path.basename(fn)}: mu, det of the deflated harmonic-1 block, mu1 off the zero")
            for r in pts:
                print(f"    mu {r['mu']:+.7f}  det {r.get('det', float('nan')):+.4e}  mu1 {r['mu1']:+.4f}  smallest/largest sv {r['sv'][1] / r['sv'][0]:.1e}")
            if len(pts) >= 4 and all("det" in r for r in pts):
                mu = np.array([r["mu"] for r in pts]); dt = np.array([r["det"] for r in pts]); m1 = np.array([r["mu1"] for r in pts])
                p1 = np.polyfit(mu, dt, 1)
                mz = -p1[1] / p1[0]
                q = np.polyfit(mu, m1, 2)
                print(f"    straight-line fit of det over {len(pts)} points: zero {mz:+.7f} (slope {p1[0]:.3e}, rms residual "
                      f"{np.std(dt - np.polyval(p1, mu)):.2e}); quadratic fit of mu1 read at that zero: {np.polyval(q, mz):+.4f}; "
                      f"slope of mu1 in mu at the zero {np.polyval(np.polyder(q), mz):+.0f}")
    for r in recs:
        if r["kind"] == "check":
            print(f"check M {r['M']} mutate {r['mutate']} r1 {r['r1']} rtol {r['rtol']}: " +
                  "; ".join(f"{c['tag'].split()[0]} {'PASS' if c['ok'] else 'FAIL'}" for c in r["checks"]))
            for c in r["checks"]:
                print(f"    {'PASS' if c['ok'] else 'FAIL'}  {c.get('text', c.get('tag', ''))}"
                      if "text" in c else f"    {'PASS' if c['ok'] else 'FAIL'}  {c['tag']}: mu0 {c['mu0']:.10f}, mu1 {c['mu1']:+.3e}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["p0", "check", "result", "pilot", "table", "flat"])
    ap.add_argument("rawdir", nargs="?")
    ap.add_argument("--M", type=int, default=3)
    ap.add_argument("--r1", type=float, default=0.2)
    ap.add_argument("--rtol", type=float, default=1e-12)
    ap.add_argument("--r1s", default="0.2")
    ap.add_argument("--rtols", default="1e-12")
    ap.add_argument("--out", default=None)
    ap.add_argument("--mutate", default="")
    ap.add_argument("--k0", action="store_true")
    ap.add_argument("--norefine", action="store_true")
    ap.add_argument("--bg", default="i34", choices=["i34", "cld"])
    ap.add_argument("--only-k1", action="store_true", dest="only_k1")
    ap.add_argument("--second", action="store_true")
    ap.add_argument("--noboost", action="store_true")
    ap.add_argument("--gauge0", action="store_true")
    a = ap.parse_args()
    MUT.update(m for m in a.mutate.split(",") if m)
    FJ.MUTATE.update(m for m in MUT if m == "q1y")
    if a.cmd == "table":
        sys.exit(table(a))
    if a.cmd == "p0":
        sys.exit(p0())
    head = cld_state()
    print(f"CLD {CLD} at {head}; cmd {a.cmd} M {a.M} r1 {a.r1} rtol {a.rtol} mutate {sorted(MUT)}", flush=True)
    sys.exit({"check": check, "result": result, "pilot": pilot, "flat": flat}[a.cmd](a, head))


if __name__ == "__main__":
    main()
