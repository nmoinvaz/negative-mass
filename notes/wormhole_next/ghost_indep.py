#!/usr/bin/env python3
"""Independent solver for the l >= 0 ghost test field on Choptuik's critical background (issue #365).

Shares no code with ghost_l1*.py, ghost_dd* or CLD.  Only the stored background states are read.

Test field: box psi = 0 on ds^2 = -(a c)^2 dt^2 + a^2 dr^2 + r^2 dOmega_n, psi = e^{mu tau} q(theta, x) Y_l,
x = r/(-t), tau = -ln(-t), theta = omega tau.  With D = d_tau + x d_x, T = mu + omega d_theta, L = l (l + n - 1):
    -(D + 1)[(D psi)/c] + x^{-n} d_x (c x^n psi_x) - L a^2 c psi / x^2 = 0.
First-order form in (psi, s = x psi_x), chi = (T psi + s)/c, h = (n - 1)(a^2 - 1):
    psi'            = s / x
    s' (c/x - x/c)  = T chi + (1 - h) chi + T s / c - (n - 1)(c a^2 / x^2) s + L a^2 c psi / x^2
(the background constraint x c_x = (n - 1)(c a^2 - c) removes c_x).  Odd theta-harmonics only (psi(theta + pi) = -psi).

Matching: columns regular at x = 0 (psi ~ x^l) and analytic at x = 1 (Frobenius series in u = 1 - x), integrated to
x_m with segment-wise QR; the log determinant is analytic in mu.

Mutations (--mutate=NAME in ghost_indep_check.py): lscale=F, noh, signT, omega=F (background check only), gap
(drop the last centre piece).
"""
import json
import numpy as np
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------------------------------------
# spectral matrices on the half-period grid
# ---------------------------------------------------------------------------------------------
def deriv_matrices(M):
    """d/dtheta on the M-point grid theta_j = j pi / M.  Do: odd fields (f(theta + pi) = -f), De: even fields."""
    N = 2 * M
    k = np.fft.fftfreq(N, d=1.0 / N)
    Do = np.zeros((M, M))
    for j in range(M):
        e = np.zeros(M)
        e[j] = 1.0
        F = np.fft.fft(np.concatenate([e, -e]))
        F[np.abs(k) == M] = 0.0
        Do[:, j] = np.fft.ifft(1j * k * F).real[:M]
    kk = np.fft.fftfreq(M, d=1.0 / M) * 2.0
    De = np.zeros((M, M))
    for j in range(M):
        e = np.zeros(M)
        e[j] = 1.0
        F = np.fft.fft(e)
        F[np.abs(kk) == M] = 0.0
        De[:, j] = np.fft.ifft(1j * kk * F).real
    return Do, De


def odd_basis(M, kf):
    """Real orthonormal basis (M x r) of the odd harmonics 1, 3, ..., kf (cos and sin): r = kf + 1 columns."""
    j = np.arange(M)
    cols = []
    for k in range(1, kf + 1, 2):
        ang = np.pi * ((k * j) % (2 * M)) / M          # reduced argument: no rounding growth with k
        cols.append(np.cos(ang))
        cols.append(np.sin(ang))
    Q = np.array(cols).T * np.sqrt(2.0 / M)
    return Q


# ---------------------------------------------------------------------------------------------
# stored state
# ---------------------------------------------------------------------------------------------
def load_state(path):
    d = np.load(path, allow_pickle=True)
    meta = json.loads(str(d["meta"]))
    z = d["zh"] + d["zl"]
    M = meta["M"]
    nodes = meta["nodes"]
    K = len(nodes)
    return dict(D=meta["D"], M=M, nodes=np.array(nodes), p1=z[:M], c0=z[M:2 * M],
                nd=z[2 * M:2 * M + 4 * M * K].reshape(K, 4, M),
                mh=z[2 * M + 4 * M * K:3 * M + 4 * M * K], ah=z[3 * M + 4 * M * K:4 * M + 4 * M * K],
                Delta=z[-1], meta=meta)


# ---------------------------------------------------------------------------------------------
# series helpers (arrays [K+1, M], pointwise in theta)
# ---------------------------------------------------------------------------------------------
def conv(A, B, k):
    """coefficient k of the product of series A and B (broadcast over trailing axes of B)."""
    return np.einsum('im,im...->m...', A[k::-1][:k + 1], B[:k + 1]) if B.ndim == 2 else \
        np.einsum('im,imr->mr', A[k::-1][:k + 1], B[:k + 1])


def smul(A, B):
    out = np.zeros_like(A)
    for k in range(A.shape[0]):
        out[k] = np.einsum('im,im->m', A[:k + 1], B[k::-1][:k + 1])
    return out


def sinv(A):
    B = np.zeros_like(A)
    B[0] = 1.0 / A[0]
    for k in range(1, A.shape[0]):
        B[k] = -np.einsum('im,im->m', A[1:k + 1], B[k - 1::-1][:k]) / A[0]
    return B


def horner(S, x):
    out = np.zeros(S.shape[1:])
    for k in range(S.shape[0] - 1, -1, -1):
        out = out * x + S[k]
    return out


# ---------------------------------------------------------------------------------------------
# background
# ---------------------------------------------------------------------------------------------
class Background:
    """Critical background: node values, own series at the centre and at the light cone, Chebyshev segments."""

    def __init__(self, path=None, flat=False, D=None, M=64, omega=None, mutate=None, Kc=24, Kh=80):
        self.flat = flat
        self.mutate = mutate or {}
        if flat:
            self.D = float(D)
            self.M = M
            self.omega = float(omega)
        else:
            st = load_state(path)
            self.st = st
            self.D = st["D"]
            self.M = st["M"]
            self.omega = 2 * np.pi / st["Delta"]
        if "omega" in self.mutate:
            self.omega *= self.mutate["omega"]
        self.n = self.D - 2.0
        self.Do, self.De = deriv_matrices(self.M)
        M = self.M
        self.Kc, self.Kh = Kc, Kh
        if flat:
            self.nodes = np.array([0.01, 0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6, 0.7])
            self.Ca = np.zeros((Kc + 1, M))
            self.Ca[0] = 1.0
            self.Cc = self.Ca.copy()
            self.Ha = np.zeros((Kh + 1, M))
            self.Ha[0] = 1.0
            self.Hc = self.Ha.copy()
            self.cheb = {}
        else:
            self.nodes = st["nodes"]
            S = self.centre_series(Kc)
            self.Ca, self.Cc = S["a"], S["c"]
            H = self.horizon_series(Kh)
            self.Ha, self.Hc = H["a"], H["c"]
            self.hp, self.hm = H["p"], H["m"]
            self.cheb = {}
            self.build_cheb()

    # -- background equations -------------------------------------------------------------
    def rhs(self, x, y):
        M, n, w = self.M, self.n, self.omega
        p, m, a, c = y[:M], y[M:2 * M], y[2 * M:3 * M], y[3 * M:]
        G = (n - 1) * (c * a * a - c)
        cp = G / x
        ap = (a * (p * p + m * m) + (n - 1) * (a - a ** 3)) / (2 * x)
        pp = (-w * x * (self.Do @ p) + G * p - c * p + 0.5 * n * c * (p + m)) / (x * (x - c))
        mp = (-w * x * (self.Do @ m) - G * m + c * m - 0.5 * n * c * (p + m)) / (x * (x + c))
        return np.concatenate([pp, mp, ap, cp])

    # -- own series at the centre: p ~ x p1, m_1 = -p_1, a_0 = 1, c_0 = c0 ----------------------
    def centre_series(self, K):
        st, M, n, w, Do = self.st, self.M, self.n, self.omega, self.Do
        p = np.zeros((K + 1, M)); m = np.zeros((K + 1, M)); a = np.zeros((K + 1, M)); c = np.zeros((K + 1, M))
        a2 = np.zeros((K + 1, M)); a3 = np.zeros((K + 1, M)); pm2 = np.zeros((K + 1, M)); G = np.zeros((K + 1, M))
        a[0] = 1.0; a2[0] = 1.0; a3[0] = 1.0
        c[0] = st["c0"]; p[1] = st["p1"]; m[1] = -st["p1"]
        for j in range(1, K + 1):
            pm2[j] = conv(p, p, j) + conv(m, m, j)
            a_pm = conv(a, pm2, j)
            a[j] = 0.0
            a2j0 = conv(a, a, j)
            a2[j] = a2j0
            R3 = conv(a2, a, j)
            a[j] = (a_pm - (n - 1) * R3) / (2 * j + 2 * (n - 1))
            a2[j] = a2j0 + 2 * a[j] * a[0]
            a3[j] = R3 + 3 * a[j]
            s = np.zeros(M)
            for i in range(1, j + 1):
                s += c[j - i] * a2[i]
            c[j] = (n - 1) * s / j
            G[j] = j * c[j]
            if j >= 2:
                LHS_p = (j - 1) * p[j - 1] - sum(c[j - i] * i * p[i] for i in range(1, j))
                RHS_p = (-w * (Do @ p[j - 1]) + conv(G, p, j) - conv(c, p, j) + 0.5 * n * (conv(c, p, j) + conv(c, m, j)))
                LHS_m = (j - 1) * m[j - 1] + sum(c[j - i] * i * m[i] for i in range(1, j))
                RHS_m = (-w * (Do @ m[j - 1]) - conv(G, m, j) + conv(c, m, j) - 0.5 * n * (conv(c, p, j) + conv(c, m, j)))
                rp = LHS_p - RHS_p
                rm = LHS_m - RHS_m
                c0 = c[0]
                ap_ = -c0 * (j - 1 + n / 2); bp = -0.5 * n * c0
                am_ = c0 * (j - 1 + n / 2); bm = 0.5 * n * c0
                det = ap_ * am_ - bp * bm
                p[j] = (-rp * am_ + rm * bp) / det
                m[j] = (-rm * ap_ + rp * bm) / det
        return dict(p=p, m=m, a=a, c=c)

    # -- own series at the light cone x = 1, u = 1 - x, free data m_h, a_h -----------------------
    def horizon_series(self, K):
        st, M, n, w, Do = self.st, self.M, self.n, self.omega, self.Do
        p = np.zeros((K + 1, M)); m = np.zeros((K + 1, M)); a = np.zeros((K + 1, M)); c = np.zeros((K + 1, M))
        a2 = np.zeros((K + 1, M)); a3 = np.zeros((K + 1, M)); pm2 = np.zeros((K + 1, M))
        G = np.zeros((K + 1, M)); ca2 = np.zeros((K + 1, M))
        c[0] = 1.0; a[0] = st["ah"]; m[0] = st["mh"]
        a2[0] = a[0] ** 2; a3[0] = a[0] ** 3; ca2[0] = c[0] * a2[0]; G[0] = (n - 1) * (ca2[0] - c[0])
        A0 = w * Do - np.diag(G[0] - 1 + 0.5 * n)
        p[0] = np.linalg.solve(A0, 0.5 * n * m[0])
        pm2[0] = p[0] ** 2 + m[0] ** 2
        for j in range(1, K + 1):
            k = j - 1
            apm = conv(a, pm2, k)
            a[j] = (k * a[k] - 0.5 * (apm + (n - 1) * (a[k] - a3[k]))) / j
            c[j] = (k * c[k] - (n - 1) * (ca2[k] - c[k])) / j
            a2[j] = conv(a, a, j)
            a3[j] = conv(a2, a, j)
            ca2[j] = conv(c, a2, j)
            G[j] = (n - 1) * (ca2[j] - c[j])
            V = np.zeros((k + 1, M))
            for i in range(0, k + 1):
                V[i] = c[i] - (c[i - 1] if i >= 1 else 0.0) + {0: 1.0, 1: -2.0, 2: 1.0}.get(i, 0.0)
            S = np.zeros(M)
            for i in range(1, k + 1):
                S += V[i] * (k - i + 1) * m[k - i + 1]
            rhs = (-w * (Do @ m[k] - (Do @ m[k - 1] if k >= 1 else 0.0))
                   - conv(G, m, k) + conv(c, m, k) - 0.5 * n * (conv(c, p, k) + conv(c, m, k)))
            m[j] = -(rhs + S) / (2 * j)

            def Q(i):
                return 1.0 + c[1] if i == 0 else c[i + 1]

            def W(i):
                return Q(i) - (Q(i - 1) if i >= 1 else 0.0)
            S2 = np.zeros(M)
            for i in range(1, j):
                S2 += W(j - i) * i * p[i]
            Gp = sum(G[j - i] * p[i] for i in range(0, j))
            cp = sum(c[j - i] * p[i] for i in range(0, j))
            cm = conv(c, m, j)
            Rj = w * (Do @ p[j - 1]) + Gp - cp + 0.5 * n * (cp + cm)
            Aj = j * np.diag(1.0 + c[1]) + w * Do - np.diag(G[0] - 1 + 0.5 * n)
            p[j] = np.linalg.solve(Aj, Rj - S2)
            pm2[j] = conv(p, p, j) + conv(m, m, j)
        return dict(p=p, m=m, a=a, c=c)

    # -- Chebyshev segments of (a, c) between stored nodes (background integrated from the lower node) ----
    def build_cheb(self, tol=1e-14, Nmax=96):
        st = self.st
        for i in range(len(self.nodes) - 1):
            xa, xb = self.nodes[i], self.nodes[i + 1]
            N = 32
            while True:
                j = np.arange(N)
                t = np.cos(np.pi * (j + 0.5) / N)
                xs = 0.5 * (xa + xb) + 0.5 * (xb - xa) * t
                order = np.argsort(xs)
                sol = solve_ivp(self.rhs, (xa, xb), st["nd"][i].reshape(-1), method="DOP853", rtol=1e-13,
                                atol=1e-15, t_eval=xs[order])
                Y = np.zeros((N, 4, self.M))
                Y[order] = sol.y.T.reshape(N, 4, self.M)
                A = Y[:, 2, :]
                C = Y[:, 3, :]
                k = np.arange(N)
                Tm = np.cos(np.outer(k, np.pi * (j + 0.5) / N))
                ca = (2.0 / N) * Tm @ A
                cc = (2.0 / N) * Tm @ C
                ca[0] *= 0.5
                cc[0] *= 0.5
                tail = max(np.abs(ca[-8:]).max(), np.abs(cc[-8:]).max())
                if tail < tol or N >= Nmax:
                    break
                N *= 2
            self.cheb[i] = dict(xa=xa, xb=xb, ca=ca, cc=cc, N=N, tail=tail)

    # -- evaluation of a, c --------------------------------------------------------------------
    def ac(self, x, piece):
        kind = piece[0]
        if kind == 'flat':
            one = np.ones(self.M)
            return one, one
        if kind == 'cs':
            pw = x ** np.arange(self.Kc + 1)
            return pw @ self.Ca, pw @ self.Cc
        if kind == 'hs':
            pw = (1.0 - x) ** np.arange(self.Kh + 1)
            return pw @ self.Ha, pw @ self.Hc
        seg = self.cheb[piece[1]]
        t = (2 * x - seg['xa'] - seg['xb']) / (seg['xb'] - seg['xa'])
        Tk = np.cos(np.arange(seg['N']) * np.arccos(np.clip(t, -1.0, 1.0)))
        return Tk @ seg['ca'], Tk @ seg['cc']

    def pieces(self):
        """Ordered list of (xa, xb, piece) covering [1e-8, 1] for the integrators."""
        out = []
        for e in range(-8, -2):
            out.append((10.0 ** e, 10.0 ** (e + 1), ('flat',) if self.flat else ('cs',)))
        if self.nodes[0] > 1e-2 * (1 + 1e-12):   # the first node of D >= 5 states is 0.02: the series reaches it (K1)
            out.append((1e-2, float(self.nodes[0]), ('flat',) if self.flat else ('cs',)))
        if "gap" in self.mutate:                 # mutation: drop the last centre piece
            out.pop()
        for i in range(len(self.nodes) - 1):
            out.append((self.nodes[i], self.nodes[i + 1], ('flat',) if self.flat else ('ch', i)))
        for lo, hi in [(0.7, 0.8), (0.8, 0.9), (0.9, 1.0)]:
            out.append((lo, hi, ('flat',) if self.flat else ('hs',)))
        return out


# ---------------------------------------------------------------------------------------------
# the test field
# ---------------------------------------------------------------------------------------------
class Ghost:
    """psi equation of the module docstring on one background, one l, harmonics 1..kf (Galerkin projection P L P)."""

    def __init__(self, bg, ell, kf=None, mutate=None, rtol=1e-12, atol=1e-13):
        self.bg = bg
        self.ell = ell
        self.mutate = dict(mutate or {})
        M = bg.M
        self.kf = M - 1 if kf is None else kf
        self.Q = odd_basis(M, self.kf)
        self.r = self.Q.shape[1]
        self.n = bg.n
        self.L = ell * (ell + bg.n - 1) * self.mutate.get("lscale", 1.0)
        self.rtol, self.atol = rtol, atol
        self.Dq = bg.omega * bg.Do
        self.nfev = 0
        self._hor = {}

    # -- right-hand side in reduced coordinates --------------------------------------------------
    def make_rhs(self, mu, piece):
        bg, Q, r, n, L = self.bg, self.Q, self.r, self.n, self.L
        Dq = self.Dq
        sgn = -1.0 if "signT" in self.mutate else 1.0
        noh = "noh" in self.mutate
        QT = Q.T

        def T(X):
            return sgn * (mu * X + Dq @ X)

        def f(x, y):
            self.nfev += 1
            Y = y.reshape(2 * r, r)
            a, c = bg.ac(x, piece)
            a2 = a * a
            hm1 = np.ones_like(a) if noh else 1.0 - (n - 1) * (a2 - 1.0)
            psi = Q @ Y[:r]
            s = Q @ Y[r:]
            both = T(np.hstack([psi, s]))
            Tpsi, Ts = both[:, :r], both[:, r:]
            cin = (1.0 / c)[:, None]
            chi = cin * (Tpsi + s)
            E = T(chi) + hm1[:, None] * chi + cin * Ts - ((n - 1) * c * a2 / x ** 2)[:, None] * s \
                + (L * a2 * c / x ** 2)[:, None] * psi
            sp = (x * c / (c * c - x * x))[:, None] * E
            return np.vstack([QT @ (s / x), QT @ sp]).ravel()
        return f

    # -- horizon series ----------------------------------------------------------------------------
    def hor_diag(self, K):
        if K in self._hor:
            return self._hor[K]
        bg, n = self.bg, self.n
        M = bg.M
        c = bg.Hc[:K + 2]
        a = bg.Ha[:K + 2]
        xx = np.zeros((K + 2, M)); xx[0] = 1.0; xx[1] = -1.0
        cc = smul(c, c)
        P = cc - smul(xx, xx)
        assert np.abs(P[0]).max() < 1e-12
        g = smul(smul(xx, c)[:K + 1], sinv(P[1:]))
        a2 = smul(a, a)
        hm1 = -(n - 1) * a2[:K + 1]
        hm1[0] += 1.0 + (n - 1)
        xinv2 = np.tile((np.arange(K + 1) + 1.0)[:, None], (1, M))
        ca2x = smul(smul(c, a2)[:K + 1], xinv2)
        cinv = sinv(c)[:K + 1]
        if "noh" in self.mutate:
            hm1 = np.zeros_like(hm1); hm1[0] = 1.0
        out = dict(g=g[:K + 1], hm1=hm1, ca2x=ca2x, cinv=cinv, a0=a[0], hm10=hm1[0])
        self._hor[K] = out
        return out

    def horizon_start(self, mu, u0, K):
        """Analytic solution at x = 1: M... r free parameters psi_0 = Q; returns Y (2r x r) at x = 1 - u0, log det of
        the pole matrices B_k."""
        bg, Q, r, n, L = self.bg, self.Q, self.r, self.n, self.L
        M = bg.M
        d = self.hor_diag(K)
        g, hm1, ca2x, cinv = d["g"], d["hm1"], d["ca2x"], d["cinv"]
        sgn = -1.0 if "signT" in self.mutate else 1.0
        Dq = self.Dq
        dt = np.result_type(np.asarray(mu).dtype, float)
        Tm = sgn * (mu * np.eye(M) + Dq)

        def T(X):
            return Tm @ X
        Amat = 2 * Tm + np.diag(d["hm10"] - (n - 1) * d["a0"] ** 2)
        GA = Q.T @ (g[0][:, None] * Amat) @ Q
        psi = np.zeros((K + 1, M, r), dtype=dt)
        s = np.zeros_like(psi)
        Tpsi = np.zeros_like(psi)
        Ts = np.zeros_like(psi)
        uu = np.zeros_like(psi)
        chi = np.zeros_like(psi)
        E = np.zeros_like(psi)
        psi[0] = Q
        logpole = 0.0
        for k in range(K + 1):
            if k >= 1:
                psi[k] = ((k - 1) * psi[k - 1] - s[k - 1]) / k
            Tpsi[k] = T(psi[k])
            uu[k] = Tpsi[k]
            chi[k] = conv(cinv, uu, k)

            def Ek():
                return (T(chi[k]) + conv(hm1, chi, k) + conv(cinv, Ts, k) - (n - 1) * conv(ca2x, s, k)
                        + L * conv(ca2x, psi, k))
            E[k] = Ek()
            B = GA + k * np.eye(r)
            sol = np.linalg.solve(B, -(Q.T @ conv(g, E, k)))
            if k >= 1:
                sg, la = np.linalg.slogdet(B)
                logpole += np.log(complex(sg)) + la
            s[k] = Q @ sol
            Ts[k] = T(s[k])
            uu[k] = Tpsi[k] + s[k]
            chi[k] = conv(cinv, uu, k)
            E[k] = Ek()
        pw = u0 ** np.arange(K + 1)
        psi_u = np.tensordot(pw, psi, axes=(0, 0))
        s_u = np.tensordot(pw, s, axes=(0, 0))
        tail = np.abs(psi[K] * pw[K]).max() / max(np.abs(psi_u).max(), 1e-300)
        return np.vstack([Q.T @ psi_u, Q.T @ s_u]), logpole, tail

    def poles(self, kmax=12, K=8):
        """Poles of the matching determinant: zeros of det(k I + GA(mu)), k = 0, 1, ..., kmax (the horizon series
        divides by it).  GA(mu) = 2 sgn mu N + GA_w, so mu = -eig(N^-1 (k I + GA_w)) / (2 sgn).  Returns (k, mu) pairs."""
        d = self.hor_diag(K)
        Q, n, r = self.Q, self.n, self.r
        sgn = -1.0 if "signT" in self.mutate else 1.0
        N = Q.T @ (d["g"][0][:, None] * Q)
        Aw = 2 * sgn * self.Dq + np.diag(d["hm10"] - (n - 1) * d["a0"] ** 2)
        GAw = Q.T @ (d["g"][0][:, None] * Aw) @ Q
        out = []
        for k in range(0, kmax + 1):
            ev = np.linalg.eigvals(np.linalg.solve(N, k * np.eye(r) + GAw))
            out += [(k, complex(-e / (2 * sgn))) for e in ev]
        return out

    def poles_in(self, re0, re1, im0, im1, kmax=40):
        return [(k, m) for (k, m) in self.poles(kmax) if re0 <= m.real <= re1 and im0 <= m.imag <= im1]

    # -- integration with QR ----------------------------------------------------------------------------
    def segments(self, xa, xb):
        lo, hi = min(xa, xb), max(xa, xb)
        segs = []
        for (pl, ph, pc) in self.bg.pieces():
            a, b = max(pl, lo), min(ph, hi)
            if b > a * (1 + 1e-14) and b - a > 0:
                segs.append((a, b, pc))
        segs.sort(key=lambda t: t[0])
        if "gap" not in self.bg.mutate:
            for (a0, b0, _), (a1, b1, _) in zip(segs, segs[1:]):
                if abs(a1 - b0) > 1e-14 * max(a1, 1e-300):
                    raise RuntimeError("background pieces leave a gap in [%.6g, %.6g]" % (b0, a1))
            if segs and (segs[0][0] > lo * (1 + 1e-12) or segs[-1][1] < hi * (1 - 1e-12)):
                raise RuntimeError("background pieces do not cover [%.6g, %.6g]" % (lo, hi))
        if xa > xb:
            segs = [(b, a, pc) for (a, b, pc) in reversed(segs)]
        return segs

    def propagate(self, Y, mu, xa, xb):
        ld = 0.0
        for (p, q, pc) in self.segments(xa, xb):
            f = self.make_rhs(mu, pc)
            sol = solve_ivp(f, (p, q), Y.ravel(), method="DOP853", rtol=self.rtol, atol=self.atol)
            if sol.status != 0:
                raise RuntimeError("integration failed: " + sol.message)
            Y = sol.y[:, -1].reshape(2 * self.r, self.r)
            Qm, R = np.linalg.qr(Y)
            ld += np.sum(np.log(np.diag(R).astype(complex)))
            Y = Qm
        return Y, ld

    def centre_start(self, mu):
        r = self.r
        dt = np.result_type(np.asarray(mu).dtype, float)
        return np.vstack([np.eye(r, dtype=dt), self.ell * np.eye(r, dtype=dt)])

    def logdet(self, mu, xm=0.5, u0=0.1, K=24, x0=1e-6, detail=False):
        """log of det [Y_c | Y_h] at x_m (complex; analytic in mu up to the poles of the horizon series)."""
        Yc, ldc = self.propagate(self.centre_start(mu), mu, x0, xm)
        Yh0, lpole, tail = self.horizon_start(mu, u0, K)
        Yh0, R0 = np.linalg.qr(Yh0)
        Yh, ldh = self.propagate(Yh0, mu, 1.0 - u0, xm)
        ldh = ldh + np.sum(np.log(np.diag(R0).astype(complex)))
        Z = np.hstack([Yc, Yh])
        sg, la = np.linalg.slogdet(Z)
        tot = ldc + ldh + (np.log(complex(sg)) + la if sg != 0 else -np.inf)
        if detail:
            return tot, dict(lpole=lpole, tail=tail, ldc=ldc, ldh=ldh, sv=np.linalg.svd(Z, compute_uv=False))
        return tot

    def signed_sigma(self, mu, **kw):
        """Real mu only: sign(det) * smallest singular value of the matching matrix (columns orthonormal per block).
        Continuous, zero exactly at the zeros of det, locally linear."""
        ld, d = self.logdet(mu, detail=True, **kw)
        sign = np.sign(np.exp(ld).real) if np.isfinite(ld.real) else 0.0
        if sign == 0.0:
            sign = 1.0
        return sign * d["sv"][-1]


# ---------------------------------------------------------------------------------------------
# evaluation cache, argument-principle counts, Muller refinement
# ---------------------------------------------------------------------------------------------
EVLOG = None   # default jsonl path for every Evaluator that is not given its own
PRELOAD = []   # jsonl files of earlier runs, loaded into every new Evaluator's cache (matching problem and parameters)


class Evaluator:
    """Caches log det over mu for one Ghost and one parameter set.  ld(conj mu) = conj ld(mu) (real problem).
    Every evaluation is appended to a jsonl file when `log` is given."""

    def __init__(self, G, xm=0.5, u0=0.1, K=40, x0=1e-6, log=None, tag=""):
        self.G, self.kw, self.log, self.tag = G, dict(xm=xm, u0=u0, K=K, x0=x0), log or EVLOG, tag
        self.cache = {}     # raw log det (before the shift), keyed by mu with Im >= 0
        self.neval = 0
        self.maxtail = 0.0
        self.gshift = 0.0   # ld() returns raw - gshift * mu: the entire zero-free factor exp(g mu) divided out
        for path in PRELOAD:
            self.preload(path)

    def mutkey(self):
        """The mutations of the background and the test field: a cached value is only valid for the same ones."""
        return json.dumps(sorted((str(k), str(v)) for k, v in {**self.G.bg.mutate, **self.G.mutate}.items()))

    def preload(self, path):
        """Fill the cache from a jsonl written by an Evaluator of the same problem and parameters."""
        n = 0
        for line in open(path):
            r = json.loads(line)
            if ((r["ell"], r["kf"], r["D"], r.get("mut", "[]")) == (self.G.ell, self.G.kf, self.G.bg.D, self.mutkey())
                    and all(r[k] == v for k, v in self.kw.items())):
                self.cache[complex(*r["mu"])] = complex(*r["ld"])
                n += 1
        return n

    def set_gshift(self, re0, re1, y):
        """g = d Re ld / d Re mu between Re = re0 and re1 at height y > 0 (any real g is valid; this one makes the
        phase gradient small, so edges need few points)."""
        g = ((self.raw(complex(re1, y)) - self.raw(complex(re0, y))) / (re1 - re0)).real
        self.gshift = float(g)
        return self.gshift

    def raw(self, mu):
        g, self.gshift = self.gshift, 0.0
        try:
            return self.ld(mu)
        finally:
            self.gshift = g

    def ld(self, mu):
        mu = complex(mu)
        flip = mu.imag < 0
        key = complex(mu.real, abs(mu.imag))
        if key not in self.cache:
            arg = key.real if key.imag == 0.0 else key
            v, det = self.G.logdet(arg, detail=True, **self.kw)
            v = complex(v)
            self.cache[key] = v
            self.neval += 1
            self.maxtail = max(self.maxtail, float(det["tail"]))
            if self.log:
                with open(self.log, "a") as fh:
                    fh.write(json.dumps(dict(tag=self.tag, ell=self.G.ell, kf=self.G.kf, D=self.G.bg.D, mu=[key.real, key.imag],
                                             ld=[v.real, v.imag], tail=float(det["tail"]), mut=self.mutkey(), **self.kw)) + "\n")
        v = self.cache[key]
        v = v.conjugate() if flip else v
        return v - self.gshift * mu

    def H(self, mu, ref):
        """exp(ld(mu) - ref): analytic, finite range near a chosen reference."""
        return np.exp(self.ld(mu) - ref)


def edge_phase(ev, a, b, la=None, lb=None, dphi=0.6, dre=2.5, hmax=0.05, hmin=2e-4, depth=0):
    """Change of Im ld along the segment a -> b by adaptive bisection (principal-value steps).  A segment longer than
    hmax is always split: the phase gradient is ~80 rad per unit, so two far endpoints can agree mod 2 pi by chance (after the shift the residual
    gradient is ~15 rad per unit)."""
    la = ev.ld(a) if la is None else la
    lb = ev.ld(b) if lb is None else lb
    d = np.angle(np.exp(1j * (lb.imag - la.imag)))
    if abs(b - a) <= hmax and ((abs(d) < dphi and abs(lb.real - la.real) < dre) or abs(b - a) < hmin or depth > 40):
        ev.maxstep = max(getattr(ev, "maxstep", 0.0), abs(d))
        return d
    m = 0.5 * (a + b)
    lm = ev.ld(m)
    return (edge_phase(ev, a, m, la, lm, dphi, dre, hmax, hmin, depth + 1)
            + edge_phase(ev, m, b, lm, lb, dphi, dre, hmax, hmin, depth + 1))


def auto_shift(ev, re0, re1, im0, im1):
    y = 0.5 * (im0 + im1) if im0 + im1 > 0 else 0.4 * im1
    return ev.set_gshift(re0, re1, y)


def count_rect(ev, re0, re1, im0, im1, shift=True, **kw):
    """Zeros (minus poles) of exp(ld) inside the rectangle, counterclockwise.  Returns (W, W_float).  With shift, the
    factor exp(g mu) (g from the rectangle's own width) is divided out first, which leaves the count unchanged."""
    if shift:
        auto_shift(ev, re0, re1, im0, im1)
    c = [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]
    tot = sum(edge_phase(ev, c[i], c[(i + 1) % 4], **kw) for i in range(4))
    w = tot / (2 * np.pi)
    return int(round(w)), w


def edge_moment(ev, a, b, la=None, lb=None, dphi=0.6, dre=2.5, hmax=0.05, hmin=2e-4, depth=0):
    """Sum of z d(ld) along a -> b, over the same adaptive split as edge_phase (all points cached): midpoint rule with the
    continuous change d(ld) = (change of Re ld) + i (principal-value change of Im ld)."""
    la = ev.ld(a) if la is None else la
    lb = ev.ld(b) if lb is None else lb
    d = np.angle(np.exp(1j * (lb.imag - la.imag)))
    if abs(b - a) <= hmax and ((abs(d) < dphi and abs(lb.real - la.real) < dre) or abs(b - a) < hmin or depth > 40):
        return 0.5 * (a + b) * complex(lb.real - la.real, d)
    m = 0.5 * (a + b)
    lm = ev.ld(m)
    return (edge_moment(ev, a, m, la, lm, dphi, dre, hmax, hmin, depth + 1)
            + edge_moment(ev, m, b, lm, lb, dphi, dre, hmax, hmin, depth + 1))


def rect_moment(ev, re0, re1, im0, im1, **kw):
    """(1 / 2 pi i) oint z d(ld) = (sum of zeros) - (sum of poles) in the rectangle, to the quadrature error of the
    boundary samples (~1e-2 of the cell size): a seed for Muller, never a result."""
    c = [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]
    tot = sum(edge_moment(ev, c[i], c[(i + 1) % 4], **kw) for i in range(4))
    return tot / (2j * np.pi)


def muller(H, z0, z1, z2, tol=1e-13, maxit=40, maxstep=np.inf):
    """Muller's method on the analytic function H; returns (root, residual |H|, iterations).  A step longer than
    maxstep is shortened to it.  The iteration count equals maxit when it did not converge."""
    f0, f1, f2 = H(z0), H(z1), H(z2)
    for it in range(maxit):
        h1, h2 = z1 - z0, z2 - z1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        b = a * h2 + d2
        disc = np.sqrt(b * b - 4 * a * f2 + 0j)
        den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
        if den == 0:
            return z2, abs(f2), it
        dz = -2 * f2 / den
        if abs(dz) > maxstep:
            dz = dz * (maxstep / abs(dz))
        z3 = z2 + dz
        z0, z1, z2 = z1, z2, z3
        f0, f1, f2 = f1, f2, H(z3)
        if abs(dz) < tol:
            return z3, abs(f2), it + 1
    return z2, abs(f2), maxit


def find_zeros(ev, re0, re1, im0, im1, poles=(), min_size=0.04, tol=1e-12, verbose=True, log=None):
    """Quadtree isolation by counts (winding of the determinant plus the known poles in the cell), then Muller
    refinement of the pole-cancelled function in every cell holding one zero.  Rectangles are symmetric about the real
    axis (im0 = -im1) or lie above it.  Returns (zeros, unresolved cells).  Zeros are simple by assumption; a cell with
    count above 1 that cannot be split further is returned as unresolved."""
    zeros, bad = [], []
    poles = [complex(q) for q in poles]

    def npoles(r0, r1, i0, i1):
        return sum(1 for q in poles if r0 < q.real < r1 and (i0 < q.imag < i1 or (i0 == -i1 and abs(q.imag) < i1)))

    def rec(r0, r1, i0, i1):
        W, wf = count_rect(ev, r0, r1, i0, i1)
        Z = W + npoles(r0, r1, i0, i1)
        if log:
            log(dict(cell=[r0, r1, i0, i1], W=W, Wf=wf, poles=npoles(r0, r1, i0, i1), zeros=Z))
        if abs(wf - W) > 0.15:
            bad.append((r0, r1, i0, i1, wf, "winding not integer"))
            return
        if Z == 0:
            return
        sym = (i0 == -i1)
        size = (r1 - r0) if sym else max(r1 - r0, i1 - i0)
        if Z == 1 and size <= min_size * 2.5:
            zc = complex(0.5 * (r0 + r1), 0.5 * (i0 + i1))
            inc = [q for q in poles if r0 < q.real < r1 and (i0 < q.imag < i1 or (i0 == -i1 and abs(q.imag) < i1))]
            seed = rect_moment(ev, r0, r1, i0, i1) + sum(inc)
            if sym:
                seed = complex(seed.real, 0.0)
            if not (r0 <= seed.real <= r1 and i0 - 1e-9 <= seed.imag <= i1 + 1e-9):
                seed = zc
            h = 0.01 * size
            near = [q for q in poles if abs(q - seed) < 3 * size + 1.0]
            ref = ev.ld(seed)
            f0 = np.prod([seed - q for q in near]) if near else 1.0

            def Hf(z):
                return ev.H(z, ref) * (np.prod([z - q for q in near]) if near else 1.0) / f0
            if sym:
                z, res, it = muller(Hf, seed - h, seed, seed + h, tol=tol, maxstep=0.2 * size)
            else:
                z, res, it = muller(Hf, seed - h, seed + h * 0.3j, seed + h * (0.7 + 0.5j), tol=tol, maxstep=0.2 * size)
            inside = (r0 <= z.real <= r1) and (i0 - 1e-9 <= z.imag <= i1 + 1e-9)
            if it >= 40 or not inside:
                bad.append((r0, r1, i0, i1, z, "Muller did not converge inside the cell (it %d, seed %s)" % (it, seed)))
                if log:
                    log(dict(unconverged=[z.real, z.imag], seed=[seed.real, seed.imag], it=it, cell=[r0, r1, i0, i1]))
                return
            zeros.append((z, res, it, inside))
            if verbose:
                print("  zero %.12f %+.12fi  (res %.1e, it %d, in-cell %s)" % (z.real, z.imag, res, it, inside), flush=True)
            if log:
                log(dict(zero=[z.real, z.imag], res=res, it=it, inside=bool(inside), cell=[r0, r1, i0, i1]))
            return
        if size <= min_size * 0.6:
            if sym and Z % 2 == 0:
                rec(r0, r1, 0.0, i1)
                return
            bad.append((r0, r1, i0, i1, Z, "count above one at minimum size"))
            return
        rm, im_ = 0.5 * (r0 + r1), 0.5 * (i0 + i1)
        if sym:
            for a, b in [(r0, rm), (rm, r1)]:
                rec(a, b, i0, i1)
        else:
            for a, b in [(r0, rm), (rm, r1)]:
                for c_, d_ in [(i0, im_), (im_, i1)]:
                    rec(a, b, c_, d_)

    rec(re0, re1, im0, im1)
    return zeros, bad
