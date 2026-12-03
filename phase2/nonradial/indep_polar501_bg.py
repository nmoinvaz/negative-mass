"""
#501: backgrounds for the independent l = 2 polar solver.

  * SnapBG: the stored T10 snapshot (I6-mac/stars/snap/star_a1.3000.npz), cubic Hermite from (x, y, yp).
  * Star529BG: the profile of #529's star solver (Richardson-extrapolated, written by indep_ownbg533.py), degree-9
        spline through its nodes with an analytic exterior; SnapBG(path) returns it for a file that has the key 'Y'.
  * own_star(...): own solution of the static star ODEs for any (eps, Lam, mu, w_phys), written here:
        shoot in (phi, phi', m, nu) to bracket phi_c, then polish with solve_bvp in (psi = ln phi, u, m, nu).
    Used for the planted eps = +1, Lam = mu = 0 star (Mini BS I) and for a background-sensitivity re-solve.
Both return an object with  .arrays(r) -> (A, B, u, F2)  and  .par = dict(w, Q, LAM, MU, Mext, R).
Conventions: ds^2 = -A dt^2 + B dr^2 + r^2 dOmega^2, A = e^nu, B = 1/(1 - 2m/r), Phi = f e^{-i w t},
u = f'/f, F2 = f^2, V(z) = z/2 - Lam z^2/4 + mu z^3/6, Q = 8 pi eps.
"""
import sys, json
import numpy as np
from scipy.interpolate import CubicHermiteSpline, make_interp_spline
from scipy.integrate import solve_ivp, solve_bvp
from scipy.optimize import brentq


TAILS = ('yukawa', 'true1', 'true2')
TAIL_MUT = ('msign', 'nok')


def tail_coef(M, k, ell=0, spec='true2', mut=None):
    """(c1, c2) of  d ln(phi) / dr = -k + c1/r + c2/r^2 + ...  for a scalar of decay constant k = sqrt(1 - Om^2) and
    multipole ell on Schwarzschild of mass M (series of the radial equation, indep_tail535.py):
        c1 = -(2 M k^2 - M + k)/k,  c2 = -(8 M^2 k^4 - 4 M^2 k^2 - M^2 + M k + (ell^2 + ell) k^2)/(2 k^3).
    spec 'yukawa' returns (-1, 0), the earlier -k - 1/r; 'true1' returns c2 = 0.  Mutations: msign takes M -> -M,
    nok drops the 1/k of the M term in c1.
    """
    if spec == 'yukawa':
        return -1.0, 0.0
    Ms = -M if mut == 'msign' else M
    c1 = -(1.0 + Ms * (2 * k * k - 1) / (1.0 if mut == 'nok' else k))
    c2 = 0.0
    if spec == 'true2':
        c2 = -(8 * Ms**2 * k**4 - 4 * Ms**2 * k**2 - Ms**2 + Ms * k + (ell * ell + ell) * k * k) / (2 * k**3)
    return c1, c2


def make_V(LAM, MU):
    V = lambda z: z / 2 - LAM * z**2 / 4 + MU * z**3 / 6
    dV2 = lambda z: 1 - LAM * z + MU * z**2          # 2 V'(z)
    return V, dV2


class SnapBG:
    def __new__(cls, path=None, *args, **kw):
        if cls is SnapBG and path is not None:
            with np.load(path) as d:
                if 'Y' in d.files:
                    return object.__new__(Star529BG)
        return object.__new__(cls)

    def __init__(self, path, LAM=10240.0, MU=10240.0**2 / 4.8, Q=-8 * np.pi):
        d = np.load(path)
        self.x, self.y, self.yp = d['x'], d['y'], d['yp']
        self.spl = CubicHermiteSpline(self.x, self.y.T, self.yp.T)
        self.par = dict(w=float(d['p'][0]), Q=Q, LAM=LAM, MU=MU, Mext=float(self.y[2, -1]), R=float(self.x[-1]))

    def arrays(self, r):
        psi, u, m, nu = self.spl(r).T
        return np.exp(nu), 1.0 / (1.0 - 2.0 * m / r), u, np.exp(2.0 * psi)


class Star529BG(SnapBG):
    """#529's profile (psi, u, m, nu) at the nodes r of its mesh, file keys r, Y (4, n) and omega.

    No ODE-derived derivatives enter the spline, so ode_residual stays an independent check of it.  Beyond the last node
    the exterior is analytic and has the form of the star's own outer boundary condition: m constant,
    nu = ln(1 - 2 m / r), u = -k - 1 / r, psi continued with that u.  tail: 'yukawa' (this), 'flat' (m = 0 beyond, a
    mutation), 'nolog' (u = -k, a mutation).  ext: 'yukawa' (this), 'true1' or 'true2' replace -1/r by c1/r (+ c2/r^2)
    of tail_coef with M = Mext, l = 0, Om = omega; 'nolog' then drops the c terms, 'flat' still sets m = 0.
    """
    DEG = 9

    def __init__(self, path, LAM=10240.0, MU=10240.0**2 / 4.8, Q=-8 * np.pi):
        d = np.load(path)
        self.x, self.y = d['r'], d['Y']
        self.yp = None
        w = float(d['omega'])
        self.spl = make_interp_spline(self.x, self.y.T, k=self.DEG)
        self.par = dict(w=w, Q=Q, LAM=LAM, MU=MU, Mext=float(self.y[2, -1]), R=float(self.x[-1]))
        self.k = np.sqrt(1.0 - w * w)
        self.tail = 'yukawa'
        self.ext, self.tmut = 'yukawa', None

    def arrays(self, r):
        r = np.asarray(r, dtype=float)
        R = self.par['R']
        if r.min() < self.x[0]:
            raise ValueError(f"r = {r.min():g} is inside the first node {self.x[0]:g}")
        psi, u, m, nu = self.spl(np.minimum(r, R)).T
        out = r > R
        if out.any():
            rr = r[out]
            if self.ext == 'yukawa':
                u[out] = -self.k - (0.0 if self.tail == 'nolog' else 1.0 / rr)
                psi[out] = psi[out] - self.k * (rr - R) - (0.0 if self.tail == 'nolog' else np.log(rr / R))
            else:
                c1, c2 = tail_coef(self.par['Mext'], self.k, 0, self.ext, self.tmut)
                if self.tail == 'nolog':
                    c1 = c2 = 0.0
                u[out] = -self.k + c1 / rr + c2 / rr**2
                psi[out] = psi[out] - self.k * (rr - R) + c1 * np.log(rr / R) + c2 * (1.0 / R - 1.0 / rr)
            m[out] = 0.0 if self.tail == 'flat' else m[out]
            nu[out] = np.log(1.0 - 2.0 * m[out] / rr)
        return np.exp(nu), 1.0 / (1.0 - 2.0 * m / r), u, np.exp(2.0 * psi)


class OwnBG(SnapBG):
    """Own solution; the polished BVP node values and derivatives are stored as a Hermite spline too."""
    def __init__(self, sol, w, Q, LAM, MU, R):
        self.x, self.y, self.yp = sol.x, sol.y, sol.yp
        self.spl = CubicHermiteSpline(self.x, self.y.T, self.yp.T)
        self.par = dict(w=w, Q=Q, LAM=LAM, MU=MU, Mext=float(sol.y[2, -1]), R=R)
        self.rms = float(sol.rms_residuals.max())

    def save(self, path):
        np.savez(path, x=self.x, y=self.y, yp=self.yp, par=json.dumps(self.par))

    @staticmethod
    def load(path):
        d = np.load(path)
        o = OwnBG.__new__(OwnBG)
        o.x, o.y, o.yp = d['x'], d['y'], d['yp']
        o.spl = CubicHermiteSpline(o.x, o.y.T, o.yp.T)
        o.par = json.loads(str(d['par']))
        return o


def _rhs_phi(r, y, w, Q, V, dV2):
    phi, dphi, m, nu = y
    A = np.exp(nu); B = 1.0 / (1.0 - 2.0 * m / r)
    kin = 0.5 * (w * w * phi * phi / A + dphi * dphi / B)
    rho = kin + V(phi * phi); pr = kin - V(phi * phi)
    dnu = (B - 1.0) / r + Q * r * B * pr
    dlam = (1.0 - B) / r + Q * r * B * rho
    ddphi = -(2.0 / r + 0.5 * dnu - 0.5 * dlam) * dphi + B * (dV2(phi * phi) - w * w / A) * phi
    return [dphi, ddphi, 0.5 * Q * r * r * rho, dnu]


def _shoot(phic, w, Q, V, dV2, rend, r0=1e-4):
    """Returns (flag, sol): +1 if phi crossed zero (w too large), -1 if phi turned upward / grew (w too small)."""
    c = dV2(phic**2) - w * w
    y0 = [phic * (1 + c * r0**2 / 6), phic * c * r0 / 3, 0.5 * Q * r0**3 / 3 * (0.5 * w * w * phic**2 + V(phic**2)), 0.0]
    ev0 = lambda r, y, *a: y[0]; ev0.terminal = True; ev0.direction = -1
    ev1 = lambda r, y, *a: y[1] - 1e-14 * phic if r > 2 * r0 else -1.0; ev1.terminal = True; ev1.direction = 1
    ev2 = lambda r, y, *a: y[0] - 2.0 * phic; ev2.terminal = True; ev2.direction = 1
    ev3 = lambda r, y, *a: (1.0 - 2.0 * y[2] / r) - 1e-6; ev3.terminal = True; ev3.direction = -1
    sol = solve_ivp(_rhs_phi, [r0, rend], y0, args=(w, Q, V, dV2), events=[ev0, ev1, ev2, ev3], rtol=1e-10, atol=1e-14,
                    method='DOP853', dense_output=True)
    if sol.t_events[0].size or sol.t_events[3].size:
        return +1, sol
    if sol.t_events[1].size or sol.t_events[2].size:
        return -1, sol
    return (0 if sol.status == 0 else +1), sol


def rhs_psi(r, y, w, Q, V, dV2):
    """Static star ODEs in (psi = ln phi, u = phi'/phi, m, nu); y has shape (4, n)."""
    psi, u, m, nu = y
    phi2 = np.exp(2 * psi); A = np.exp(nu); B = 1.0 / (1.0 - 2.0 * m / r)
    kin = 0.5 * (w**2 * phi2 / A + u * u * phi2 / B)
    rho = kin + V(phi2); pr = kin - V(phi2)
    dnu = (B - 1.0) / r + Q * r * B * pr
    dlam = (1.0 - B) / r + Q * r * B * rho
    du = -u * u - (2.0 / r + 0.5 * dnu - 0.5 * dlam) * u + B * (dV2(phi2) - w**2 / A)
    return np.vstack([u, du, 0.5 * Q * r * r * rho, dnu])


def ode_residual(bg, mutate=None, rmin=1e-2):
    """Residual of the static-star ODEs on the background spline at the midpoints of its nodes,
    max |spl'(r) - rhs(r, spl(r))| / max|spl'| per component.  mutate: bgq (Q -> -Q), bglam (Lam -> 0)."""
    par = bg.par
    Q = -par['Q'] if mutate == 'bgq' else par['Q']
    LAM = 0.0 if mutate == 'bglam' else par['LAM']
    V, dV2 = make_V(LAM, par['MU'])
    xm = 0.5 * (bg.x[1:] + bg.x[:-1])
    xm = xm[xm > rmin]
    y = bg.spl(xm).T
    yp = bg.spl.derivative()(xm).T
    res = rhs_psi(xm, y, par['w'], Q, V, dV2) - yp
    return np.max(np.abs(res), axis=1) / np.max(np.abs(yp), axis=1)


def own_star(w_phys, Q, LAM, MU, R=60.0, rend=25.0, tol=1e-10, verbose=False, tail='yukawa', tmut=None):
    V, dV2 = make_V(LAM, MU)
    k = np.sqrt(1.0 - w_phys**2)

    def eigen_wc(phic):
        lo, hi = 1.0, 4.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fl, sol = _shoot(phic, mid, Q, V, dV2, rend)
            if fl > 0: hi = mid
            elif fl < 0: lo = mid
            else: break
            if hi - lo < 1e-12: break
        return mid, sol

    def wphys_of(phic):
        wc, sol = eigen_wc(phic)
        r_use = min(0.7 * sol.t[-1], 14.0)
        y = sol.sol(r_use)
        nu_inf = y[3] - np.log(1.0 - 2.0 * y[2] / r_use)
        return wc * np.exp(-0.5 * nu_inf), wc, sol, r_use

    grid = np.geomspace(0.004, 0.4, 12)
    vals = []
    for pc in grid:
        vals.append(wphys_of(pc)[0] - w_phys)
        if verbose: print(f"  phi_c={pc:.5f} w_phys={vals[-1] + w_phys:.6f}", flush=True)
    root = None
    for i in range(len(grid) - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            root = brentq(lambda pc: wphys_of(pc)[0] - w_phys, grid[i], grid[i + 1], xtol=1e-9)
            break
    if root is None:
        raise RuntimeError("no central amplitude found")
    wp, wc, sol, r_use = wphys_of(root)
    phic = root
    if verbose:
        print(f"shooting: w_code={wc:.12f} phi_c={phic:.12f} r_use={r_use:.2f} w_phys={wp:.12f}")
    # splice with the Yukawa tail and polish as a BVP
    nu_inf = sol.sol(r_use)[3] - np.log(1.0 - 2.0 * sol.sol(r_use)[2] / r_use)
    x = np.concatenate([np.linspace(1e-3, r_use, 500), np.linspace(r_use, R, 120)[1:]])
    yy = sol.sol(np.minimum(x, r_use))
    psi = np.log(np.abs(yy[0])); u = yy[1] / yy[0]; m = yy[2]; nu = yy[3] - nu_inf
    out = x > r_use
    psi[out] = psi[~out][-1] - k * (x[out] - r_use); u[out] = -k - 1.0 / x[out]
    m[out] = m[~out][-1]; nu[out] = np.log(1.0 - 2.0 * m[out] / x[out])
    y0 = np.vstack([psi, u, m, nu])

    odes = lambda r, y: rhs_psi(r, y, w_phys, Q, V, dV2)

    r0 = 1e-3
    def bcs(ya, yb):
        phi2 = np.exp(2 * ya[0]); A0 = np.exp(ya[3])
        c = dV2(phi2) - w_phys**2 / A0
        rho_c = 0.5 * w_phys**2 * phi2 / A0 + V(phi2)
        if tail == 'yukawa':
            rb = yb[1] + k + 1.0 / R
        else:
            c1, c2 = tail_coef(yb[2], k, 0, tail, tmut)
            rb = yb[1] + k - c1 / R - c2 / R**2
        return np.array([ya[1] - r0 * c / 3.0, ya[2] - 0.5 * Q * rho_c * r0**3 / 3.0,
                         rb, yb[3] - np.log(1.0 - 2.0 * yb[2] / R)])
    bvp = solve_bvp(odes, bcs, x, y0, tol=tol, max_nodes=400000, bc_tol=1e-11)
    if bvp.status != 0:
        raise RuntimeError("bvp failed: " + bvp.message)
    return OwnBG(bvp, w_phys, Q, LAM, MU, R)


if __name__ == "__main__":
    bg = own_star(0.853087, 8 * np.pi, 0.0, 0.0, verbose=True)
    print("mini BS I: M =", bg.par['Mext'], "(paper 0.633), phi_c =", np.exp(bg.y[0, 0]), " nodes", bg.x.size,
          " max rms residual", bg.rms)
    bg.save(sys.argv[1] if len(sys.argv) > 1 else 'indep_polar501_minibs.npz')
