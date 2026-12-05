"""
#518 compass: locate a zero z of #6's polar determinant D from its phase alone.

Near a zero D(s) = (s - z) h(s) with h smooth and nonzero, or the non-holomorphic cone D = i K g / sqrt(|g|^2 + nu^2) (#512,
g = s - z) times a smooth factor. In both cases arg D = arg(s - z) + phi0 + (smooth, O(|g|)), while |D| saturates away from
the zero and carries the noise of the integrator (rtol 1e-10: 1e-8 against |D| of 1.6e-3 at 1e-8 from c03). So the bearing
of z, fitted on a ring of points around a guess, locates z to about (ring radius) x (phase scatter) from a start far
outside the needle (width 1e-8) where |D| gives no gradient.

order 0: arg D = arg(s - z) + phi0                      (unknowns Re z, Im z, phi0)
order 1: ... + Im(c (s - z)), c complex                 (the log derivative of h; five unknowns)

No scipy or star import: the module is tested on planted data with a known zero (compact_polar_follow518.py `planted`).
"""
import cmath
import math

import numpy as np
from scipy.optimize import least_squares


def ring(center, r, k, ang0=0.1):
    return [complex(center) + r * cmath.exp(1j * (ang0 + 2 * math.pi * j / k)) for j in range(k)]


def wrap(x):
    return (np.asarray(x) + np.pi) % (2 * np.pi) - np.pi


def winding(ds):
    """net phase change of D around the closed ring of samples, in turns (the samples must be less than pi apart in phase)"""
    a = np.angle(np.asarray(ds, dtype=complex))
    return float(np.sum(wrap(np.diff(np.append(a, a[0])))) / (2 * np.pi))


def _model(p, pts, order):
    z = complex(p[0], p[1])
    g = pts - z
    m = np.angle(g) + p[2]
    if order >= 1:
        m = m + np.imag((p[3] + 1j * p[4]) * g)
    return m


def fit(pts, ds, z0, order=0, scale=None):
    """fit z (and phi0, c) to the phases of D at pts; z0 is the start (the ring centre). Returns dict(z, phi0, c, rms, err, ok).
    rms is the residual scatter in radians; err is the 1-sigma position error from the Jacobian times rms, floored at the
    scatter times the ring's own scale (a fit with 8 points and 3 or 5 unknowns has few degrees of freedom)."""
    pts = np.asarray(pts, dtype=complex)
    ph = np.angle(np.asarray(ds, dtype=complex))
    r = float(np.mean(np.abs(pts - np.mean(pts)))) if scale is None else scale
    phi_start = float(np.angle(np.mean(np.exp(1j * (ph - np.angle(pts - z0))))))
    p0 = [complex(z0).real, complex(z0).imag, phi_start] + ([0.0, 0.0] if order >= 1 else [])
    xs = [max(r, 1e-300)] * 2 + [1.0] + ([1.0 / max(r, 1e-300)] * 2 if order >= 1 else [])
    res = least_squares(lambda p: wrap(_model(p, pts, order) - ph), p0, x_scale=xs, xtol=1e-15, ftol=1e-15, gtol=1e-15, method="lm")
    resid = wrap(_model(res.x, pts, order) - ph)
    dof = len(pts) - len(p0)
    rms = float(np.sqrt(np.sum(resid ** 2) / max(dof, 1)))
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * rms ** 2
        v = cov[0, 0] + cov[1, 1]
        err = float(math.sqrt(v)) if v >= 0 else float("inf")       # one ring leaves c undetermined: the covariance is not positive
    except np.linalg.LinAlgError:
        err = float("inf")
    c = complex(res.x[3], res.x[4]) if order >= 1 else 0j
    return dict(z=complex(res.x[0], res.x[1]), phi0=float(res.x[2]), c=c, rms=rms, err=err, nfev=int(res.nfev), dof=dof)


def box_winding(D, re0, re1, im0, im1, n0=8, max_dphi=math.pi / 3, max_pts=600, min_len=1e-15):
    """winding number of D around the rectangle [re0, re1] x [im0, im1], counterclockwise, from samples refined until no two neighbors differ in phase
    by more than max_dphi (the count is then the sum of the wrapped steps over 2 pi). D is any callable of s. Returns (count, samples, max step, passes);
    samples are (s, D(s)) in boundary order. An edge shorter than min_len is not split further."""
    cor = [complex(re0, im0), complex(re1, im0), complex(re1, im1), complex(re0, im1)]
    pts = [cor[k] + (cor[(k + 1) % 4] - cor[k]) * j / n0 for k in range(4) for j in range(n0)]
    ds = [D(s) for s in pts]
    passes = 0
    while True:
        a = np.angle(np.asarray(ds, dtype=complex))
        step = wrap(np.diff(np.append(a, a[0])))
        bad = [i for i in range(len(pts)) if abs(step[i]) > max_dphi and abs(pts[(i + 1) % len(pts)] - pts[i]) > min_len]
        if not bad or len(pts) + len(bad) > max_pts:
            break
        passes += 1
        new = {i: 0.5 * (pts[i] + pts[(i + 1) % len(pts)]) for i in bad}
        nd = {i: D(s) for i, s in new.items()}
        pts2, ds2 = [], []
        for i in range(len(pts)):
            pts2.append(pts[i])
            ds2.append(ds[i])
            if i in new:
                pts2.append(new[i])
                ds2.append(nd[i])
        pts, ds = pts2, ds2
    a = np.angle(np.asarray(ds, dtype=complex))
    step = wrap(np.diff(np.append(a, a[0])))
    return float(np.sum(step) / (2 * np.pi)), list(zip(pts, ds)), float(np.max(np.abs(step))), passes
