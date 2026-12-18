"""
Two-field spherical collapse, normal (eps = +1) plus ghost (eps = -1) massless scalar, polar-areal gauge in
D = n + 2, l = 0. Adapted from choptuik-large-d solver/matter/ell_collapse.py (commit 8524d1a) at l = 0; the changes
are listed in admix.md section 2. This file shares its machinery with that code on purpose, so the B = 0 check against
it (check_admix.py cld) is not an independent check.

Fields chi_i (even), X_i = chi_i,r (odd), Pt_i = (a/alpha) chi_i,t (even), i = 0 normal, i = 1 ghost. c = alpha / a.
  chi_t = c Pt,  X_t = (c Pt)_r,  Pt_t = r^-n (r^n c X)_r      (each field; eps does not enter)
  K = r sum_i eps_i (X_i^2 + Pt_i^2),  w = r^(n-1) (1 - 1/a^2)
  w_r + 2 K w = 2 r^(n-1) K,  (ln alpha)_r = K + (n-1)(a^2-1)/(2r),  alpha(t, 0) = 1 (t = central proper time).
Momentum constraint (used as a residual only): a_t / a = 2 r c sum_i eps_i Pt_i X_i.
"""
import math
import numpy as np
from numba import njit

MUT = {"none": 0, "ghostsign_ham": 1, "ghostdrop_slice": 2, "ghostsign_slice": 3, "ghost_speed": 4,
       "lapse_coeff": 5, "ham_coeff": 6}
NSNAP = 9  # chi_N, X_N, Pt_N, chi_G, X_G, Pt_G, a, alpha, m


def make_grid(dx, Lg, rmax):
    xmax = Lg * np.arcsinh(rmax / Lg)
    nn = int(round(xmax / dx))
    x = np.arange(nn + 1) * dx
    return Lg * np.sinh(x / Lg)


def make_pw(r, n):
    """Same table as ell_collapse.run at l = 0; the entries singular at r = 0 are set to 0 (they multiply zero fields)."""
    with np.errstate(all="ignore"):
        pw = np.stack([r ** (n - 1), r ** (-1.0), r ** (n - 2.0), r ** (-2.0), r ** float(n), r ** (n + 1.0)])
    pw[1, 0] = 0.0
    pw[2, 0] = 0.0
    pw[3, 0] = 0.0
    return pw


@njit(cache=True)
def solve_constraints(r, chi, X, Pt, n, a, alpha, mu, pw, eh, es, mut):
    """Hamiltonian constraint and slicing condition, marching out from r = 0. eh, es: eps of the two fields in the
    Hamiltonian constraint and in the slicing condition. Returns (max m, index of max m); 1.0 on m >= 0.999999."""
    N = r.shape[0]
    w_prev = 0.0
    mu[0] = 0.0
    a[0] = 1.0
    lnal = np.empty(N)
    lnal[0] = 0.0
    g_prev = 0.0
    maxmu = 0.0
    imax = 0
    cl = 1.0
    ch = 1.0
    if mut == 5:
        cl = 1.0 + 1e-6
    if mut == 6:
        ch = 1.0 + 1e-6
    for i in range(N - 1):
        h = r[i + 1] - r[i]
        ri, rj = r[i], r[i + 1]
        sni = (ri * X[0, i]) ** 2 + ri * ri * Pt[0, i] ** 2
        sgi = (ri * X[1, i]) ** 2 + ri * ri * Pt[1, i] ** 2
        snj = (rj * X[0, i + 1]) ** 2 + rj * rj * Pt[0, i + 1] ** 2
        sgj = (rj * X[1, i + 1]) ** 2 + rj * rj * Pt[1, i + 1] ** 2
        Ki = eh[0] * (pw[1, i] * sni) + eh[1] * (pw[1, i] * sgi)
        Kj = eh[0] * (pw[1, i + 1] * snj) + eh[1] * (pw[1, i + 1] * sgj)
        si = ch * (2 * pw[0, i] * Ki)
        sj = ch * (2 * pw[0, i + 1] * Kj)
        w_new = (w_prev * (1 - h * Ki) + 0.5 * h * (si + sj)) / (1 + h * Kj)
        m = w_new / pw[0, i + 1]
        if m >= 0.999999:
            for j in range(i + 1, N):
                mu[j] = m
                a[j] = 1e6
                alpha[j] = 0.0
            return 1.0, i + 1
        mu[i + 1] = m
        if m > maxmu:
            maxmu = m
            imax = i + 1
        a[i + 1] = 1.0 / np.sqrt(1.0 - m)
        a2 = a[i + 1] ** 2
        Ksj = es[0] * (pw[1, i + 1] * snj) + es[1] * (pw[1, i + 1] * sgj)
        g_new = Ksj + cl * ((n - 1) * (a2 - 1) / (2 * rj))
        lnal[i + 1] = lnal[i] + 0.5 * h * (g_prev + g_new)
        g_prev = g_new
        w_prev = w_new
    for i in range(N):
        alpha[i] = np.exp(lnal[i])
    return maxmu, imax


@njit(cache=True)
def compute_rhs(r, chi, X, Pt, a, alpha, n, dchi, dX, dPt, eps, pw, mut):
    N = r.shape[0]
    Ne = n
    f = np.empty(N)
    g = np.empty(N)
    gs = 1.0
    if mut == 4:
        gs = 1.001
    for fld in range(2):
        for i in range(N):
            c = alpha[i] / a[i]
            if fld == 1:
                c = c * gs
            f[i] = c * X[fld, i]
            g[i] = c * Pt[fld, i]
        r1, r2 = r[1], r[2]
        dchi[fld, 0] = g[0]
        dX[fld, 0] = 0.0
        c1 = (f[1] * r2 ** 3 - f[2] * r1 ** 3) / (r1 * r2 ** 3 - r2 * r1 ** 3)
        dPt[fld, 0] = (Ne + 1) * c1
        for i in range(1, N - 1):
            dchi[fld, i] = g[i]
            dX[fld, i] = (g[i + 1] - g[i - 1]) / (r[i + 1] - r[i - 1])
            dPt[fld, i] = (Ne + 1) * (pw[4, i + 1] * f[i + 1] - pw[4, i - 1] * f[i - 1]) / (pw[5, i + 1] - pw[5, i - 1])
        k = N - 1
        c = alpha[k] / a[k]
        if fld == 1:
            c = c * gs
        q0, q1, q2 = r[k - 2], r[k - 1], r[k]
        w0 = (q2 - q1) / ((q0 - q1) * (q0 - q2))
        w1 = (q2 - q0) / ((q1 - q0) * (q1 - q2))
        w2 = (2 * q2 - q0 - q1) / ((q2 - q0) * (q2 - q1))
        s = 0.5 * Ne
        dchi[fld, k] = -c * (w0 * chi[fld, k - 2] + w1 * chi[fld, k - 1] + w2 * chi[fld, k] + s * chi[fld, k] / q2)
        dX[fld, k] = -c * (w0 * X[fld, k - 2] + w1 * X[fld, k - 1] + w2 * X[fld, k] + s * X[fld, k] / q2)
        dPt[fld, k] = -c * (w0 * Pt[fld, k - 2] + w1 * Pt[fld, k - 1] + w2 * Pt[fld, k] + s * Pt[fld, k] / q2)
        if eps > 0.0:
            for i in range(0, N - 2):
                hloc = r[i + 1] - r[i]
                sc = eps / (16.0 * hloc)
                for which in range(3):
                    if which == 0:
                        u = chi[fld]
                        du = dchi[fld]
                        par = 1.0
                    elif which == 1:
                        u = X[fld]
                        du = dX[fld]
                        par = -1.0
                    else:
                        u = Pt[fld]
                        du = dPt[fld]
                        par = 1.0
                    um2 = u[i - 2] if i >= 2 else par * u[2 - i]
                    um1 = u[i - 1] if i >= 1 else par * u[1]
                    d4 = u[i + 2] - 4.0 * u[i + 1] + 6.0 * u[i] - 4.0 * um1 + um2
                    du[i] -= sc * d4
        dX[fld, 0] = 0.0


@njit(cache=True)
def cfl_dt(r, a, alpha, cfl):
    m = 1e300
    for i in range(r.shape[0] - 1):
        c = max(alpha[i] / a[i], alpha[i + 1] / a[i + 1])
        if c <= 0.0:
            continue
        h = (r[i + 1] - r[i]) / c
        if h < m:
            m = h
    return cfl * m


@njit(cache=True)
def mom_residual(r, chi, X, Pt, a, alpha, mu, a_old, mom_old, dt, eg, mmax, rmax_res, mom_new):
    """Time-centred momentum-constraint residual: max |(ln a_new - ln a_old)/dt - (M_old + M_new)/2| over the region
    m < mmax, r < rmax_res, and max |(M_old + M_new)/2| there. mom_old is M at the start of the step; mom_new is
    filled. Returns (worst, scale); evolve keeps the maxima over steps and the caller divides."""
    N = r.shape[0]
    for i in range(N):
        mom_new[i] = 2.0 * r[i] * (alpha[i] / a[i]) * (Pt[0, i] * X[0, i] + eg * Pt[1, i] * X[1, i])
    worst = 0.0
    scale = 0.0
    for i in range(1, N):
        if mu[i] >= mmax or r[i] > rmax_res:
            continue
        res = abs((math.log(a[i]) - math.log(a_old[i])) / dt - 0.5 * (mom_old[i] + mom_new[i]))
        sc = 0.5 * abs(mom_old[i] + mom_new[i])
        if res > worst:
            worst = res
        if sc > scale:
            scale = sc
    return worst, scale


@njit(cache=True)
def evolve(r, chi, X, Pt, n, t_end, cfl, eps, bh_thresh, central_dt, disp_tmin, disp_frac, pw, rdisp, dt_floor,
           max_central, eh, es, eg, mut, thr, res_stride, res_mmax, res_rmax, max_steps):
    """RK4 in central proper time with the CFL step recomputed every step (as ell_collapse.evolve).
    status: 1 black hole (max m >= bh_thresh), 2 dt below dt_floor, 3 step cap, 0 no collapse (dispersal or t_end).
    thr: values of max m at which the full state is stored (first crossing of each).
    Returns status, t, peak, nsteps, central, ext, stats, snap_t, snap, snap_ok, resmax."""
    N = r.shape[0]
    mu = np.zeros(N)
    a = np.ones(N)
    alpha = np.ones(N)
    k1 = np.zeros((3, 2, N))
    k2 = np.zeros((3, 2, N))
    k3 = np.zeros((3, 2, N))
    k4 = np.zeros((3, 2, N))
    t1 = np.zeros((2, N))
    t2 = np.zeros((2, N))
    t3 = np.zeros((2, N))
    central = np.zeros((max_central, 8))
    nc = 0
    ext = np.zeros((400, 4))
    ne = 0
    nthr = thr.shape[0]
    snap_t = np.zeros(nthr)
    snap = np.zeros((nthr, 9, N))
    snap_ok = np.zeros(nthr, dtype=np.int64)
    a_old = np.ones(N)
    mom_old = np.zeros(N)
    mom_new = np.zeros(N)
    stats = np.zeros(8)  # rho max, t of it, PtN^2 max, PtG^2 max, max abs residual, t of it, max |M|, 0
    maxmu, imax = solve_constraints(r, chi, X, Pt, n, a, alpha, mu, pw, eh, es, mut)
    peak = 0.0
    status = 0
    t = 0.0
    next_c = 0.0
    nsteps = 0
    ya = chi[0, 0]
    yb = chi[0, 0]
    ta = 0.0
    tb = 0.0
    nh = 0
    resmax = 0.0
    while True:
        dt = cfl_dt(r, a, alpha, cfl)
        if t >= next_c and nc < max_central:
            central[nc, 0] = t
            central[nc, 1] = chi[0, 0]
            central[nc, 2] = chi[1, 0]
            central[nc, 3] = Pt[0, 0]
            central[nc, 4] = Pt[1, 0]
            central[nc, 5] = maxmu
            central[nc, 6] = dt
            central[nc, 7] = alpha[N - 1]
            nc += 1
            next_c = t + central_dt
        inner = 0.0
        for i in range(N):
            if r[i] > rdisp:
                break
            if mu[i] > inner:
                inner = mu[i]
        if inner > peak:
            peak = inner
        if maxmu >= bh_thresh:
            status = 1
            break
        if dt < dt_floor:
            status = 2
            break
        if nsteps >= max_steps:
            status = 3
            break
        if t > disp_tmin and inner < disp_frac * peak and inner < 0.3:
            break
        if t >= t_end:
            break
        do_res = res_stride > 0 and nsteps % res_stride == 0
        if do_res:
            for i in range(N):
                a_old[i] = a[i]
                mom_old[i] = 2.0 * r[i] * (alpha[i] / a[i]) * (Pt[0, i] * X[0, i] + eg * Pt[1, i] * X[1, i])
        compute_rhs(r, chi, X, Pt, a, alpha, n, k1[0], k1[1], k1[2], eps, pw, mut)
        for f in range(2):
            for i in range(N):
                t1[f, i] = chi[f, i] + 0.5 * dt * k1[0, f, i]
                t2[f, i] = X[f, i] + 0.5 * dt * k1[1, f, i]
                t3[f, i] = Pt[f, i] + 0.5 * dt * k1[2, f, i]
        c_, i_ = solve_constraints(r, t1, t2, t3, n, a, alpha, mu, pw, eh, es, mut)
        if c_ >= 1.0:
            status = 1
            break
        compute_rhs(r, t1, t2, t3, a, alpha, n, k2[0], k2[1], k2[2], eps, pw, mut)
        for f in range(2):
            for i in range(N):
                t1[f, i] = chi[f, i] + 0.5 * dt * k2[0, f, i]
                t2[f, i] = X[f, i] + 0.5 * dt * k2[1, f, i]
                t3[f, i] = Pt[f, i] + 0.5 * dt * k2[2, f, i]
        c_, i_ = solve_constraints(r, t1, t2, t3, n, a, alpha, mu, pw, eh, es, mut)
        if c_ >= 1.0:
            status = 1
            break
        compute_rhs(r, t1, t2, t3, a, alpha, n, k3[0], k3[1], k3[2], eps, pw, mut)
        for f in range(2):
            for i in range(N):
                t1[f, i] = chi[f, i] + dt * k3[0, f, i]
                t2[f, i] = X[f, i] + dt * k3[1, f, i]
                t3[f, i] = Pt[f, i] + dt * k3[2, f, i]
        c_, i_ = solve_constraints(r, t1, t2, t3, n, a, alpha, mu, pw, eh, es, mut)
        if c_ >= 1.0:
            status = 1
            break
        compute_rhs(r, t1, t2, t3, a, alpha, n, k4[0], k4[1], k4[2], eps, pw, mut)
        for f in range(2):
            for i in range(N):
                chi[f, i] += dt / 6.0 * (k1[0, f, i] + 2 * k2[0, f, i] + 2 * k3[0, f, i] + k4[0, f, i])
                X[f, i] += dt / 6.0 * (k1[1, f, i] + 2 * k2[1, f, i] + 2 * k3[1, f, i] + k4[1, f, i])
                Pt[f, i] += dt / 6.0 * (k1[2, f, i] + 2 * k2[2, f, i] + 2 * k3[2, f, i] + k4[2, f, i])
            X[f, 0] = 0.0
        maxmu, imax = solve_constraints(r, chi, X, Pt, n, a, alpha, mu, pw, eh, es, mut)
        t += dt
        nsteps += 1
        if do_res and maxmu < 1.0:
            rw, rs = mom_residual(r, chi, X, Pt, a, alpha, mu, a_old, mom_old, dt, eg, res_mmax, res_rmax, mom_new)
            if rw > stats[4]:
                stats[4] = rw
                stats[5] = t
            if rs > stats[6]:
                stats[6] = rs
        rho = eh[0] * Pt[0, 0] ** 2 + eh[1] * Pt[1, 0] ** 2
        if rho > stats[0]:
            stats[0] = rho
            stats[1] = t
        if Pt[0, 0] ** 2 > stats[2]:
            stats[2] = Pt[0, 0] ** 2
        if Pt[1, 0] ** 2 > stats[3]:
            stats[3] = Pt[1, 0] ** 2
        for k in range(nthr):
            if snap_ok[k] == 0 and maxmu >= thr[k]:
                snap_ok[k] = 1
                snap_t[k] = t
                for i in range(N):
                    snap[k, 0, i] = chi[0, i]
                    snap[k, 1, i] = X[0, i]
                    snap[k, 2, i] = Pt[0, i]
                    snap[k, 3, i] = chi[1, i]
                    snap[k, 4, i] = X[1, i]
                    snap[k, 5, i] = Pt[1, i]
                    snap[k, 6, i] = a[i]
                    snap[k, 7, i] = alpha[i]
                    snap[k, 8, i] = mu[i]
        # extrema of the central normal field in t, by the vertex of the parabola through three successive points
        yc = chi[0, 0]
        if nh >= 2:
            if (yb - ya) * (yc - yb) < 0.0 and ne < 400:
                tc = t
                d1 = (tb - ta) * (yb - yc)
                d2 = (tb - tc) * (yb - ya)
                den = d1 - d2
                if den != 0.0:
                    te = tb - 0.5 * ((tb - ta) * d1 - (tb - tc) * d2) / den
                    ext[ne, 0] = te
                    ext[ne, 1] = yb
                    ext[ne, 2] = chi[1, 0]
                    ext[ne, 3] = t
                    ne += 1
        ya, ta = yb, tb
        yb, tb = yc, t
        nh += 1
    if stats[6] > 0.0:
        resmax = stats[4] / stats[6]
    return status, t, peak, nsteps, central[:nc], ext[:ne], stats, snap_t, snap, snap_ok, resmax


def initial_data(r, p, B, r0=3.0, delta=1.0, rg=2.0, dg=0.7):
    """Time-symmetric Gaussians: normal chi = p exp(-((r-r0)/delta)^2), ghost chi = B exp(-((r-rg)/dg)^2)."""
    chi = np.zeros((2, r.shape[0]))
    X = np.zeros_like(chi)
    Pt = np.zeros_like(chi)
    chi[0] = p * np.exp(-((r - r0) / delta) ** 2)
    X[0] = -2.0 * (r - r0) / delta ** 2 * chi[0]
    chi[1] = B * np.exp(-((r - rg) / dg) ** 2)
    X[1] = -2.0 * (r - rg) / dg ** 2 * chi[1]
    X[:, 0] = 0.0
    return chi, X, Pt


DEFAULT = dict(n=2, dx=4e-4, Lg=0.05, rmax=30.0, t_end=15.0, cfl=0.3, eps=0.5, bh_thresh=0.9999, central_dt=0.01,
               disp_tmin=7.0, disp_frac=0.1, rdisp=6.0, dt_floor_rel=1e-7, r0=3.0, delta=1.0, rg=2.0, dg=0.7,
               epsG=-1.0, thr=(0.5, 0.9, 0.99, 0.999), res_stride=0, res_mmax=0.3, res_rmax=8.0, max_steps=40_000_000,
               mutate="none")


def run(p, B=0.0, **kw):
    """One evolution. Returns a dict with arrays; scalars are plain floats and ints."""
    c = dict(DEFAULT)
    c.update(kw)
    n = int(c["n"])
    mut = MUT[c["mutate"]]
    r = make_grid(c["dx"], c["Lg"], c["rmax"])
    chi, X, Pt = initial_data(r, p, B, c["r0"], c["delta"], c["rg"], c["dg"])
    pw = make_pw(r, n)
    eG = float(c["epsG"])
    eh = np.array([1.0, -eG if mut == 1 else eG])
    if mut == 2:
        es = np.array([1.0, 0.0])
    elif mut == 3:
        es = np.array([1.0, -eG])
    else:
        es = np.array([1.0, eG])
    max_central = int(c["t_end"] / c["central_dt"]) + 10
    out = evolve(r, chi, X, Pt, float(n), c["t_end"], c["cfl"], c["eps"], c["bh_thresh"], c["central_dt"],
                 c["disp_tmin"], c["disp_frac"], pw, c["rdisp"], c["dt_floor_rel"] * c["dx"] * c["cfl"], max_central,
                 eh, es, eG, mut, np.array(c["thr"], dtype=float), int(c["res_stride"]), c["res_mmax"],
                 c["res_rmax"], int(c["max_steps"]))
    status, t, peak, nsteps, central, ext, stats, snap_t, snap, snap_ok, resmax = out
    return dict(status=int(status), t=float(t), peak=float(peak), nsteps=int(nsteps), central=central, ext=ext,
                stats=stats, snap_t=snap_t, snap=snap, snap_ok=snap_ok, resmax=float(resmax), r=r, n=n, cfg=c,
                chi=chi, X=X, Pt=Pt)


def horizon_diag(res, k, n=None):
    """Energies inside the sphere where m first reaches thr[k], and T_++ there. None if the threshold was not reached.
    W_i = int_0^R 2 r^n (X_i^2 + Pt_i^2) / a^2 dr (trapezoid); W_N - W_G = w(R) = R^(n-1) m by the Hamiltonian
    constraint. tb is the weighted projection of the ghost field on the normal one (the boost angle), W_psi the ghost
    energy left after removing tb times the normal field, W_G = tb^2 W_N + W_psi."""
    if not res["snap_ok"][k]:
        return None
    n = res["n"] if n is None else n
    r = res["r"]
    s = res["snap"][k]
    thr = res["cfg"]["thr"][k]
    m = s[8]
    ih = int(np.argmax(m >= thr))
    sl = slice(0, ih + 1)
    rr = r[sl]
    a = s[6][sl]
    wt = 2.0 * rr ** n / a ** 2
    XN, PN, XG, PG = s[1][sl], s[2][sl], s[4][sl], s[5][sl]
    eG = res["cfg"]["epsG"]

    def integ(f):
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(rr)))

    WN = integ(wt * (XN ** 2 + PN ** 2))
    WG = integ(wt * (XG ** 2 + PG ** 2))
    cross = integ(wt * (XG * XN + PG * PN))
    tb = cross / WN if WN > 0 else 0.0
    Wpsi = integ(wt * ((XG - tb * XN) ** 2 + (PG - tb * PN) ** 2))
    Rh = float(rr[-1])
    wR = Rh ** (n - 1) * float(m[ih])
    tpp_n = float((PN[-1] + XN[-1]) ** 2 / a[-1] ** 2)
    tpp_g = float((PG[-1] + XG[-1]) ** 2 / a[-1] ** 2)
    return dict(thr=thr, t=float(res["snap_t"][k]), Rh=Rh, ih=ih, WN=WN, WG=WG, wR=wR, hc=(WN + eG * WG - wR) / wR,
                tb=tb, Wpsi=Wpsi, tpp_n=tpp_n, tpp_g=tpp_g, tpp=tpp_n + eG * tpp_g,
                ratio=WG / wR, ratio_psi=Wpsi / wR)
