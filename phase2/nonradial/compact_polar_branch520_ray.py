#!/usr/bin/env python
"""#520: polar_solver.PolarProblem with the exterior 'decaying' objects defined by decay along a ray of the complex r plane (the method change of #520).
Imported by compact_polar_branch520.py (the track, the checks) and compact_polar_branch520_winding.py (winding2.py with this D)."""
import numpy as np
from scipy.integrate import solve_ivp

from polar_solver import PolarProblem

THETA0 = 0.6                                        # rotation angle of the ray (rad)
NSC = 40.0                                          # decay lengths of the start radius, as polar_solver's 40


class RayProblem(PolarProblem):
    """PolarProblem whose two exterior 'decaying' objects (the Zerilli Riccati variable q and the scalar 2-plane) are defined by decay along the
    ray r = r_0 + t e^{-i theta}, t >= 0, instead of along the real axis.  The exterior equations are analytic in r (vacuum, f = 1 - 2 M/r), so the subdominant
    solution on the ray is the analytic continuation of the real-axis one wherever both decay (Re k > 0 on the principal branch), and the ray decays at the
    rate Re(e^{-i theta} k), which stays of order |k| where Re k -> 0 (Im s beyond the branch point i (1 - w) of k-).  The start radius is then NSC / rate with
    rate of order |k|, not NSC / Re k.  The two decaying scalar eigenvalues are those with the smallest Re(e^{-i theta} lambda), which continues them
    analytically across the cut Re s = 0, Im s > 1 - w (the other sheet of k-) while rate > 0.
    The scalar 2-plane runs from R_c + T e^{-i theta} along the ray to R_c = max(R_star, r_m), then along the real axis to r_m through the same J as polar_solver
    (the star's background below R_star, vacuum above).
    zscale multiplies the Zerilli ray length (variants of the check F7); wrongpair (a mutation) takes the two growing scalar eigenvalues instead."""

    def __init__(self, star, l, theta=THETA0, nsc=NSC, zscale=1.0, wrongpair=False, **kw):
        super().__init__(star, l, **kw)
        self.theta, self.nsc, self.e = float(theta), float(nsc), np.exp(-1j * float(theta))
        self.zscale, self.wrongpair = float(zscale), bool(wrongpair)
        self.Rc = max(float(star.R), float(self.rm))
        self.last = {}

    def _path(self, Y, ra, rb, s, jf, nchunks):
        k = Y.shape[1]
        grid = ra + (rb - ra) * np.linspace(0.0, 1.0, nchunks + 1)
        Q, ph = self._qr(Y)
        for i in range(nchunks):
            a0, d = grid[i], grid[i + 1] - grid[i]
            sol = solve_ivp(lambda tau, yv: d * (jf(a0 + d * tau, s) @ yv.reshape(6, k)).ravel(), (0.0, 1.0), Q.ravel(),
                            method="DOP853", rtol=self.rtol, atol=1e-14)
            Q, p = self._qr(sol.y[:, -1].reshape(6, k))
            ph *= p
        return Q, ph

    def scalar_plane(self, s):
        e = self.e
        lam0 = np.linalg.eigvals(self._Jvac(self.Rc + 0j, s)[2:, 2:])
        dec = np.sort((e * lam0).real)
        rate = -dec[1]
        if rate <= 1e-9 or dec[2] <= dec[1]:
            raise ValueError(f"the ray does not separate the decaying scalar pair at s = {s}")
        T = self.nsc / rate
        rfar = self.Rc + T * e
        lam, vec = np.linalg.eig(self._Jvac(rfar, s)[2:, 2:])
        order = np.argsort((e * lam).real)
        idx = order[2:] if self.wrongpair else order[:2]
        Vinv = np.linalg.inv(vec)
        P = vec[:, idx] @ Vinv[idx, :]                      # spectral projector of the two decaying eigenvalues: holomorphic in s
        Y = np.zeros((6, 2), dtype=complex)
        Y[2:, 0] = P[:, 0]
        Y[2:, 1] = P[:, 2]
        n1 = int(max(20, T * max(1.0, abs(s)) / 2.0))
        Q, ph = self._path(Y, rfar, self.Rc, s, self._Jvac, n1)
        if self.Rc > self.rm:
            jf = lambda r, s_: self._Jvac(r, s_) if r > self.st.R else self.J(r, s_)
            n2 = int(max(20, (self.Rc - self.rm) * max(1.0, abs(s)) / 2.0))
            Q, p = self._path(Q, self.Rc, self.rm, s, jf, n2)
            ph *= p
        self.last["scalar"] = dict(T=float(T), rate=float(rate), chunks=n1, gap=float(dec[2] - dec[1]))
        return Q[2:, :], ph

    def zerilli_q(self, s, r_start=None):
        e, M, lam = self.e, self.Mext, (self.l - 1) * (self.l + 2) / 2.0

        def V(r):
            f = 1 - 2 * M / r
            return 2 * f * (lam ** 2 * r ** 2 * ((lam + 1) * r + 3 * M) + 9 * M ** 2 * (lam * r + M)) / (r ** 3 * (lam * r + 3 * M) ** 2)
        rate = (s * e).real
        if rate <= 1e-9:
            raise ValueError(f"the ray does not damp the Zerilli solution at s = {s}")
        Tz = self.zscale * ((self.nsc + 20.0 * self.l) / rate + 50.0)
        q0 = -np.sqrt(complex(s * s + V(self.rm + Tz * e)))
        if (q0 / s).real > 0:
            q0 = -q0
        sol = solve_ivp(lambda t, q: e * (s * s + V(self.rm + t * e) - q * q) / (1 - 2 * M / (self.rm + t * e)), (Tz, 0.0), [q0],
                        method="DOP853", rtol=1e-11, atol=1e-14)
        self.last["zerilli"] = dict(T=float(Tz), rate=float(rate))
        return sol.y[0, -1]


class RayBoxProblem(RayProblem):
    """for winding2.py: its `P.Rs_fixed` (the start radius, read after each D to remove the trivial phase exp[(k+ + k-)(R_s - r_m)]) is the complex start point
    R_c + T e^{-i theta} of the latest scalar plane.  The ray length T = NSC / rate(s) is a continuous function of s, so what winding2 integrates is D times a
    continuous nonvanishing factor, which winds zero times around any closed contour in the box: the count of zeros is that of D."""

    @property
    def Rs_fixed(self):
        sc = self.last.get("scalar")
        return float(self.rm) if sc is None else self.Rc + sc["T"] * self.e

    @Rs_fixed.setter
    def Rs_fixed(self, value):
        pass
