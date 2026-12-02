#!/usr/bin/env python
"""#520 (README part 4): compact_polar_branch520_ray.RayProblem / RayBoxProblem with the Zerilli rows of the scalar plane projected to zero.
The vacuum Jacobian is block diagonal (J[0:2, 2:] = J[2:, 0:2] = 0 exactly), so the scalar 2-plane has zero Zerilli rows 0:2 in exact arithmetic.  The Householder QR
leaks about 1e-16 into them after every chunk, and the leak grows inward along the ray faster than the weak scalar column once the scalar rate is below about 0.09
(Im s within about 0.003 of 1 - w at Re s ~ 7e-4): the frozen ray D is noise there.  Here rows 0:2 are set to zero after each QR of the first stage (vacuum, from the far point to
R_c), where the block structure holds; the second stage (through the star) is unchanged.  Env RAY2_MUT=noproj switches the projection off (the mutation of the check
scripts/proj_probe.py).  The frozen module is imported unchanged."""
import os

import numpy as np
from scipy.integrate import solve_ivp

from compact_polar_branch520_ray import RayProblem, RayBoxProblem, THETA0, NSC   # noqa: F401

PROJ = os.environ.get("RAY2_MUT", "") != "noproj"


class _Proj:
    def _path(self, Y, ra, rb, s, jf, nchunks):
        if not PROJ or jf != self._Jvac:
            return super()._path(Y, ra, rb, s, jf, nchunks)
        k = Y.shape[1]
        grid = ra + (rb - ra) * np.linspace(0.0, 1.0, nchunks + 1)
        Q, ph = self._qr(Y)
        Q[:2, :] = 0.0
        for i in range(nchunks):
            a0, d = grid[i], grid[i + 1] - grid[i]
            sol = solve_ivp(lambda tau, yv: d * (jf(a0 + d * tau, s) @ yv.reshape(6, k)).ravel(), (0.0, 1.0), Q.ravel(),
                            method="DOP853", rtol=self.rtol, atol=1e-14)
            Yn = sol.y[:, -1].reshape(6, k)
            Yn[:2, :] = 0.0
            Q, p = self._qr(Yn)
            Q[:2, :] = 0.0
            ph *= p
        return Q, ph


class RayProblem2(_Proj, RayProblem):
    pass


class RayBoxProblem2(_Proj, RayBoxProblem):
    pass
