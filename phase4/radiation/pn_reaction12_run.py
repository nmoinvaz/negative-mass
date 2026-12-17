"""Near-rest integration of the typed 3.5PN equations with exact Lorentz reboosts (issue #12).

  python pn_reaction12_run.py --check=pt1 [--mutate=NAME]    planted truth for the reboost chain (positive masses)
  python pn_reaction12_run.py --check=ctl [--mutate=NAME]    rigid-pair control N, C, H of pn_reaction12.md section 5

Units G = c = 1. The typed (203) is split by the parity of the power of c: even powers are conservative, odd powers
(c^-5, c^-7) are the reaction. The energy is the typed v6 energy (3PN plus the 2.5PN Schott term), rest mass included.
Each leg is integrated in a frame in which the pair moves slower than vthr; at the end of a leg the data are boosted
exactly to the frame comoving with the pair (per-body simultaneity solved on the dense output), and the next leg
starts there. All boosts are along z.
"""
import argparse
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import pn_reaction12 as P12
import pn_reaction12_eom as E
import pn_reaction12_tex as T

RTOL, ATOL = 1e-13, 1e-16
MUTATIONS = ("boost_nosim", "boost_galilean", "react_zero")


def split_c(expr, pmax=None):
    """(even, odd) parts of expr in powers of c, evaluated at G = c = 1; terms beyond c^-pmax dropped."""
    expr = sp.expand(expr.subs(E.G, 1))
    ev, od = sp.S(0), sp.S(0)
    for term in sp.Add.make_args(expr):
        p = int(term.as_powers_dict().get(E.c, 0))
        if pmax is not None and -p > pmax:
            continue
        if p % 2:
            od += term
        else:
            ev += term
    return ev.subs(E.c, 1), od.subs(E.c, 1)


class Eom:
    """Typed equations for the pair (m1, m2), reaction scaled by rscale (1 on, 0 off)."""

    _cache = {}

    def __init__(self, m1, m2, r0=1.0, rscale=1.0, pmax=None):
        self.m1, self.m2, self.r0, self.rscale = m1, m2, r0, rscale
        if pmax not in Eom._cache:
            t2, t6 = E.typed(None, "v2"), E.typed(None, "v6")
            syms = (E.m1, E.m2, E.r, E.nv1, E.nv2, E.v1sq, E.v2sq, E.v1v2, E.rp0)
            parts = []
            for expr in (t2["A1"], t2["B1"], -T.swap_labels(t2["A1"]), -T.swap_labels(t2["B1"])):
                parts += list(split_c(expr, pmax))
            f = sp.lambdify(syms, parts, modules="numpy", cse=True)
            ev, od = split_c(t6["E"], pmax)
            fE = sp.lambdify(syms, ev + od, modules="numpy", cse=True)
            fEc = sp.lambdify(syms, ev, modules="numpy", cse=True)
            Eom._cache[pmax] = (f, fE, fEc)
        self.f, self.fE, self.fEc = Eom._cache[pmax]

    def coeffs(self, r, nv1, nv2, v1sq, v2sq, v1v2):
        q = self.f(self.m1, self.m2, r, nv1, nv2, v1sq, v2sq, v1v2, self.r0)
        s = self.rscale
        return q[0] + s * q[1], q[2] + s * q[3], q[4] + s * q[5], q[6] + s * q[7]

    def rhs(self, t, y):
        x1, x2, v1, v2 = y[0:3], y[3:6], y[6:9], y[9:12]
        d = x1 - x2
        r = np.sqrt(d @ d)
        n = d / r
        A1, B1, A2, B2 = self.coeffs(r, n @ v1, n @ v2, v1 @ v1, v2 @ v2, v1 @ v2)
        v12 = v1 - v2
        return np.concatenate([v1, v2, A1 * n + B1 * v12, A2 * n + B2 * v12,
                               [np.sqrt(1 - v1 @ v1), np.sqrt(1 - v2 @ v2)]])

    def energy(self, y):
        """Rest masses plus typed E on the 12-vector of positions and velocities."""
        x1, x2, v1, v2 = y[0:3], y[3:6], y[6:9], y[9:12]
        d = x1 - x2
        r = np.sqrt(d @ d)
        n = d / r
        return self.m1 + self.m2 + self.fE(self.m1, self.m2, r, n @ v1, n @ v2, v1 @ v1, v2 @ v2, v1 @ v2, self.r0)

    def energy_cons(self, y):
        """Rest masses plus the even-in-c (conservative) part of the typed E."""
        x1, x2, v1, v2 = y[0:3], y[3:6], y[6:9], y[9:12]
        d = x1 - x2
        r = np.sqrt(d @ d)
        n = d / r
        return self.m1 + self.m2 + self.fEc(self.m1, self.m2, r, n @ v1, n @ v2, v1 @ v1, v2 @ v2, v1 @ v2, self.r0)

    def frame_velocity(self, y, mode):
        if mode == "mean":
            return 0.5 * (y[8] + y[11])
        return (self.m1 * y[8] + self.m2 * y[11]) / (self.m1 + self.m2)


def rigid_delta(eps, mode="energy", d0=1.0, r0=1.0, pmax=None):
    """Roots delta for mu1 = m, mu2 = -m (1 + delta) at r = d0, v = 0, scanned around eps/(1 - eps).

    energy: E_rest = mu1 + mu2 + E_typed = 0 (the rigid pair, E_tot = 0). bell: a1 = a2 (equal accelerations in the
    lab frame, a Bell pair whose proper separation grows; kept only as the first, erroneous run of the control).
    """
    m = eps * d0
    d3 = eps / (1 - eps)
    eom = Eom(m, -m * (1 + d3), r0, 1.0, pmax)
    y0 = np.array([0, 0, d0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])

    def g(dl):
        eom.m2 = -m * (1 + dl)
        if mode == "energy":
            return eom.energy(y0)
        q = eom.coeffs(d0, 0.0, 0.0, 0.0, 0.0, 0.0)
        return q[0] - q[2]
    grid = d3 * np.geomspace(0.25, 4.0, 400)
    vals = [g(x) for x in grid]
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0:
            lo, hi, flo = grid[i], grid[i + 1], vals[i]
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                fm = g(mid)
                lo, flo, hi = (mid, fm, hi) if fm * flo > 0 else (lo, flo, mid)
            roots.append(0.5 * (lo + hi))
    return roots, d3


def boost_events(sol, te, V, mutate=None):
    """Data of the two bodies boosted along z by V at a common new time.

    The new time is the earlier of the two bodies' new times at te; the other body is moved back along its own dense output
    to the event with the same new time. Returns (12-vector, proper time of body 1, proper time of body 2).
    """
    g = 1.0 / np.sqrt(1.0 - V * V)
    ye = sol.sol(te)
    Ts = min(g * (te - V * ye[2]), g * (te - V * ye[5]))
    ta, ya = [te, te], [ye, ye]
    if mutate != "boost_nosim":
        for a in (0, 1):
            t = te
            for _ in range(20):
                yy = sol.sol(t)
                f = g * (t - V * yy[3 * a + 2]) - Ts
                if abs(f) < 1e-16 * max(1.0, abs(t)):
                    break
                t -= f / (g * (1 - V * yy[6 + 3 * a + 2]))
            ta[a], ya[a] = t, sol.sol(t)
    out = np.empty(12)
    for a in (0, 1):
        yy = ya[a]
        out[3 * a: 3 * a + 3] = [yy[3 * a], yy[3 * a + 1], g * (yy[3 * a + 2] - V * ta[a])]
        v = yy[6 + 3 * a: 9 + 3 * a]
        den = 1 - V * v[2]
        if mutate == "boost_galilean":
            out[6 + 3 * a: 9 + 3 * a] = [v[0], v[1], v[2] - V]
        else:
            out[6 + 3 * a: 9 + 3 * a] = [v[0] / (g * den), v[1] / (g * den), (v[2] - V) / den]
    return out, ya[0][12], ya[1][13]


def evolve(eom, y0, vthr, tau_end, tcap, mode="mean", mutate=None, kicks=None, efun=None):
    """Chain of legs from 12-vector y0. Rows (tau, eta, E, d, |v12|) at the start and at each reboost event."""
    efun = efun or eom.energy
    y = np.concatenate([y0, [0.0, 0.0]])
    phi, k = 0.0, 0
    rows = [(0.0, 0.0, efun(y0), np.linalg.norm(y0[0:3] - y0[3:6]), np.linalg.norm(y0[6:9] - y0[9:12]))]
    while True:
        v0 = eom.frame_velocity(y, mode)

        def ev(t, yy, v0=v0):
            return abs(eom.frame_velocity(yy, mode) - v0) - vthr
        ev.terminal, ev.direction = True, 1
        sol = solve_ivp(eom.rhs, [0, tcap], y, method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True, events=ev)
        te = sol.t[-1]
        V = eom.frame_velocity(sol.sol(te), mode)
        yr, t1, t2 = boost_events(sol, te, V, mutate)
        rows.append((0.5 * (t1 + t2), phi + np.arctanh(V), efun(yr), np.linalg.norm(yr[0:3] - yr[3:6]),
                     np.linalg.norm(yr[6:9] - yr[9:12])))
        if rows[-1][0] >= tau_end:
            return np.array(rows)
        w = 0.0 if kicks is None else kicks(k)
        Vn = (V + w) / (1 + V * w)
        ycont = boost_events(sol, te, Vn, mutate)[0] if w != 0.0 else yr
        phi += np.arctanh(Vn)
        y = np.concatenate([ycont, [t1, t2]])
        k += 1
        if k > 5 * 10**6:
            raise RuntimeError("leg limit")


# ---------------------------------------------------------------------------------------------------------------------
def cm_circular_data(nu_str, gam):
    """Circular orbit in the CM frame, G m/r = gam (G = 1, M = 1, gauge constants 1), orbit in the x-z plane.

    Positions from the typed CM relations y1 = [X2 + nu D P] x + nu D Q v, y2 = [-X1 + nu D P] x + nu D Q v (rotated so that
    the orbital velocity is along z). Returns the 12-vector of positions and velocities, the masses, r and Omega.
    """
    mp.mp.dps = 30
    N = E.Numeric(None)
    nu_ = mp.mpf(nu_str)
    ma_, mb_, x, v = P12.circular_state(N, gam, nu_)
    v1, v2v, _ = E.cm_state(N, 1, ma_, mb_, x, v)
    M = ma_ + mb_
    X1, X2, D = ma_ / M, mb_ / M, (ma_ - mb_) / M
    r_ = mp.sqrt(E.dot(x, x))
    rd_ = E.dot(x, v) / r_
    args = (1, M, r_, nu_, rd_, E.dot(v, v), 1, 1, 1)
    Pc, Qc = N.P(*args), N.Q(*args)
    y1 = E.add(E.scal(X2 + nu_ * D * Pc, x), E.scal(nu_ * D * Qc, v))
    y2 = E.add(E.scal(-X1 + nu_ * D * Pc, x), E.scal(nu_ * D * Qc, v))

    def rot(a):  # rotation about x by 90 degrees: orbital velocity y -> z
        return [float(a[0]), -float(a[2]), float(a[1])]
    return (np.array(rot(y1) + rot(y2) + rot(v1) + rot(v2v)), float(ma_), float(mb_), float(r_),
            float(mp.sqrt(E.dot(v, v)) / r_))


def pt1(mutate):
    gam = "0.01"
    y0, ma, mb, r0, omega = cm_circular_data("0.24", gam)
    nu = ma * mb
    x = omega ** (2.0 / 3.0)
    Torb = 2 * np.pi / omega
    tau_end = 5 * Torb
    rmut = mutate if mutate in ("boost_nosim", "boost_galilean") else None
    print(f"PT1 mutation={mutate} m1 {ma:.6g} m2 {mb:.6g} G m/r {gam} r {r0:.6g} omega {omega:.6g} x {x:.6g} T_orb {Torb:.6g}")
    out = {}
    for tag, rscale in (("Off", 0.0), ("On", 0.0 if mutate == "react_zero" else 1.0)):
        eom = Eom(ma, mb, 1.0, rscale)
        kick = lambda k: 0.03 if k % 2 == 0 else -0.03
        rows = evolve(eom, y0, 1.0, tau_end, Torb / 8, mode="cm", mutate=rmut, kicks=kick)
        out[tag] = rows
        print(f"  {tag}: {len(rows) - 1} reboost events, tau_end {rows[-1, 0]:.6g}, E_rest(0) {rows[0, 2]:.12f}")
    eb = out["Off"][0, 2] - ma - mb
    dev = np.max(np.abs(out["Off"][:, 2] - out["Off"][0, 2])) / abs(eb)
    ok_a = dev <= 1e-5
    print(f"  PT1a max |E_rest - E_rest(0)| / |E_bind| = {dev:.3e} (need <= 1e-5)  {'ok' if ok_a else 'FAIL'}")
    tau, Er = out["On"][:, 0], out["On"][:, 2]
    slope = np.polyfit(tau, Er, 1)[0]
    F = 32.0 / 5 * nu ** 2 * x ** 5 * (1 - (1247.0 / 336 + 35.0 * nu / 12) * x)
    ratio = slope / (-F)
    ok_b = abs(ratio - 1) <= 60 * x ** 2
    print(f"  PT1b slope of E_rest(tau) {slope:.6e}, -F_1PN {-F:.6e}, ratio {ratio:.6f}, |ratio - 1| {abs(ratio - 1):.3e} "
          f"(need <= {60 * x ** 2:.3e})  {'ok' if ok_b else 'FAIL'}")
    ok = ok_a and ok_b
    print(f"PT1 {'PASS' if ok else 'FAIL'}")
    return ok


def rigid_run(eps, delta, vthr, f, rscale, mutate):
    """E_rest(tau) of the rigid pair released at rest; returns rows and the quantities of section 5."""
    d0, m = 1.0, eps
    L0 = 24.0 / 35 * m ** 6 / d0 ** 6
    T = d0 ** 3 / (24.0 * m ** 6 / 35) ** (1.0 / 3)
    eom = Eom(m, -m * (1 + delta), d0, rscale)
    y0 = np.array([0, 0, d0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])
    rows = evolve(eom, y0, vthr, f * T, 50.0 / (m / d0 ** 2), mode="mean", mutate=mutate)
    lam = -(rows[-1, 2] - rows[0, 2]) / (L0 * rows[-1, 0])
    return rows, lam, L0, T


def ctl(mutate, rigid):
    rmut = mutate if mutate in ("boost_nosim", "boost_galilean") else None
    print(f"CTL mutation={mutate} rigid={rigid}; pair mu1 = m, mu2 = -m(1 + delta_rig), d0 = r'0 = 1, frame V = (v1 + v2)/2")
    lam_on, lam_off, ok = {}, {}, True
    for eps in (0.2, 0.1, 0.05):
        roots, d3 = rigid_delta(eps, rigid)
        print(f"  eps {eps}: Phase-3 1PN delta {d3:.9f}; typed rigid roots near it: "
              f"{', '.join(f'{x:.9f}' for x in roots) if roots else 'NONE'}")
        if not roots:
            ok = False
            continue
        dl = min(roots, key=lambda x: abs(x - d3))
        for f in (0.05, 0.5):
            for vthr in (0.02, 0.01):
                rs_on = 0.0 if mutate == "react_zero" else 1.0
                ron, lon, L0, T = rigid_run(eps, dl, vthr, f, rs_on, rmut)
                roff, loff, _, _ = rigid_run(eps, dl, vthr, f, 0.0, rmut)
                lam_on[(eps, f, vthr)], lam_off[(eps, f, vthr)] = lon, loff
                print(f"    f {f} vthr {vthr}: tau {ron[-1, 0]:.6g} (T {T:.6g}, L0 {L0:.4e}) E_rest(0) {ron[0, 2]:.9e} "
                      f"d/d0 {ron[-1, 3]:.9f} eta {ron[-1, 1]:.6g}  Lambda_on {lon:.6e} Lambda_off {loff:.6e}")
    Nok = all(abs(v) <= 0.1 for v in lam_off.values())
    Cok = True
    for f in (0.05, 0.5):
        R = [abs(lam_on[(e, f, 0.02)] - 1) for e in (0.2, 0.1, 0.05) if (e, f, 0.02) in lam_on]
        if len(R) < 3:
            Cok = False
            continue
        sl = np.polyfit(np.log([0.2, 0.1, 0.05]), np.log(R), 1)[0]
        good = all(r <= 5 * e for r, e in zip(R, (0.2, 0.1, 0.05))) and 0.8 <= sl <= 1.2
        Cok &= good
        print(f"  C f {f}: R_c = {', '.join(f'{r:.3e}' for r in R)}; log-slope in eps {sl:.3f}  {'ok' if good else 'FAIL'}")
    Hok = all(abs(lam_on[(e, f, 0.02)] - lam_on[(e, f, 0.01)]) <= 0.02 for (e, f, v) in lam_on if v == 0.02)
    print(f"  N (|Lambda_off| <= 0.1 everywhere) {'ok' if Nok else 'FAIL'}; C {'ok' if Cok else 'FAIL'}; "
          f"H (|Lambda_on(0.02) - Lambda_on(0.01)| <= 0.02) {'ok' if Hok else 'FAIL'}")
    ok = ok and Nok and Cok and Hok
    print(f"CTL {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", required=True, choices=("pt1", "ctl"))
    ap.add_argument("--mutate", default=None, choices=MUTATIONS)
    ap.add_argument("--rigid", default="energy", choices=("energy", "bell"))
    a = ap.parse_args()
    ok = pt1(a.mutate) if a.check == "pt1" else ctl(a.mutate, a.rigid)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
