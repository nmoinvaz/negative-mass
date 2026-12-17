"""Cause-finding for the failed rigid-pair control of issue #12 (pn_reaction12.md section 6). No criterion is changed here.
Run from phase4/radiation: python pn_reaction12_ctl_diag.py [--check=schott [--mutate=schott_coef]]; about 2 minutes.

  D1  instantaneous dE_typed/dt at v = 0 on the rigid pair, reaction on and off, against L0.
  D2  within the first leg (no reboost) the lab-frame energy change E(t) - E(0), reaction on and off, against L0 t.
  D4  Off and On chains with the even (conservative) part of the energy only.
  D5  one leg in the lab frame, reaction off, no reboost: drift of E_cons, contraction of d.
  D6  Off chain, per-leg increments of E_cons and the relative velocity left after each reboost.
  D3  Lambda_off (f = 0.05, V_thr = 0.02) with the conservative part truncated at 2PN and at 3PN: how the drift moves with order.
"""
import argparse
import sys

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

import pn_reaction12_eom as E

import pn_reaction12_run as R


def dEdt(eom, y):
    h = 1e-4
    f = eom.rhs(0.0, np.concatenate([y, [0, 0]]))[:12]
    return (eom.energy(y + h * f) - eom.energy(y - h * f)) / (2 * h)


def schott_rest(mutate=None):
    """Exact c^-7 coefficient of dE_S/dt at v = 0, with E_S = E(v6) - E(v2) the 2.5PN Schott term and the typed accelerations.

    At rest a_k = A_k n12 (the reaction terms carry n.v or v12 factors), and d(n.v_k)/dt = n.a_k, so
    dE_S/dt = dE_S/d(nv1) A_1 + dE_S/d(nv2) A_2.
    """
    t2, t6 = E.typed(None, "v2"), E.typed(None, "v6")
    S = sp.expand(t6["E"] - t2["E"])
    if mutate == "schott_coef":
        S = sp.Rational(3, 4) * S
    zero = {E.nv1: 0, E.nv2: 0, E.v1sq: 0, E.v2sq: 0, E.v1v2: 0}
    A1 = t2["A1"].subs(zero)
    A2 = (-E.swap_args(t2["A1"])).subs(zero)
    d = sp.expand((sp.diff(S, E.nv1) * A1 + sp.diff(S, E.nv2) * A2).subs(zero).subs(E.G, 1))
    c7 = sp.simplify(d.coeff(E.c, -7))
    c5 = sp.simplify(d.coeff(E.c, -5))
    want = -sp.Rational(8, 5) * E.m1 ** 2 * E.m2 ** 2 * (E.m1 - E.m2) ** 2 / E.r ** 6
    return c5, c7, sp.simplify(c7 - want)


def check_schott(mutate):
    c5, c7, diff = schott_rest(mutate)
    print(f"SCHOTT mutation={mutate}: dE_S/dt at v = 0, c^-5 coefficient {c5}; c^-7 coefficient {c7}")
    print(f"  minus -(8/5) m1^2 m2^2 (m1 - m2)^2 / r^6 : {diff}")
    ok = c5 == 0 and diff == 0
    print("SCHOTT PASS" if ok else "SCHOTT FAIL")
    return 0 if ok else 1


def main():
    print("D1: dE_typed/dt at v = 0 (rigid delta from E_rest = 0), numerical central difference along the typed flow")
    for eps in (0.2, 0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        L0 = 24.0 / 35 * eps ** 6
        y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])
        on, off = R.Eom(eps, -eps * (1 + dl), 1.0, 1.0), R.Eom(eps, -eps * (1 + dl), 1.0, 0.0)
        print(f"  eps {eps}: dE/dt on {dEdt(on, y0):.3e} off {dEdt(off, y0):.3e}  L0 {L0:.3e}  (on - off)/L0 {(dEdt(on, y0) - dEdt(off, y0)) / L0:.3e}")
    print("D2: first leg from rest, lab-frame energy change over the leg: (E(t_end) - E(0)) / (L0 t_end)")
    for eps in (0.2, 0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        L0 = 24.0 / 35 * eps ** 6
        res = []
        for rs in (1.0, 0.0):
            eom = R.Eom(eps, -eps * (1 + dl), 1.0, rs)
            y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0, 0, 0])

            def ev(t, yy):
                return abs(0.5 * (yy[8] + yy[11])) - 0.02
            ev.terminal, ev.direction = True, 1
            sol = R.solve_ivp(eom.rhs, [0, 1e4], y0, method="DOP853", rtol=R.RTOL, atol=R.ATOL, events=ev)
            te = sol.t[-1]
            res.append((te, (eom.energy(sol.y[:12, -1]) - eom.energy(y0[:12])) / (L0 * te)))
        print(f"  eps {eps}: leg {res[0][0]:.4g}  on {res[0][1]:.4e}  off {res[1][1]:.4e}   (loss at rate L0 would give -1)")
    print("D2b: first leg, reaction off: energy change over L0 t_end for E_cons (even in c) and E_typed, in the lab frame at the "
          "leg end and after the boost to V = (v1 + v2)/2")
    for eps in (0.2, 0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        L0 = 24.0 / 35 * eps ** 6
        eom = R.Eom(eps, -eps * (1 + dl), 1.0, 0.0)
        y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0, 0, 0])

        def ev(t, yy):
            return abs(0.5 * (yy[8] + yy[11])) - 0.02
        ev.terminal, ev.direction = True, 1
        sol = R.solve_ivp(eom.rhs, [0, 1e4], y0, method="DOP853", rtol=R.RTOL, atol=R.ATOL, dense_output=True, events=ev)
        te = sol.t[-1]
        yl = sol.sol(te)[:12]
        V = eom.frame_velocity(sol.sol(te), "mean")
        yr = R.boost_events(sol, te, V)[0]
        e0c, e0 = eom.energy_cons(y0[:12]), eom.energy(y0[:12])
        print(f"  eps {eps}: leg {te:.4g} V {V:.4g}  lab: cons {(eom.energy_cons(yl) - e0c) / (L0 * te):.4e} typed {(eom.energy(yl) - e0) / (L0 * te):.4e}"
              f"   boosted: cons {(eom.energy_cons(yr) - e0c) / (L0 * te):.4e} typed {(eom.energy(yr) - e0) / (L0 * te):.4e}")
    print("D3: Lambda_off over f = 0.05 T, V_thr = 0.02, by the order kept in the conservative part (reaction off)")
    for eps in (0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        m = eps
        T = 1.0 / (24.0 * m ** 6 / 35) ** (1.0 / 3)
        L0 = 24.0 / 35 * m ** 6
        for pmax, name in ((4, "2PN"), (6, "3PN")):
            roots2, _ = R.rigid_delta(eps, "energy", pmax=pmax)
            d2 = min(roots2, key=lambda x: abs(x - d3))
            eom = R.Eom(m, -m * (1 + d2), 1.0, 0.0, pmax)
            y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])
            rows = R.evolve(eom, y0, 0.02, 0.05 * T, 50.0 / m)
            lam = -(rows[-1, 2] - rows[0, 2]) / (L0 * rows[-1, 0])
            print(f"  eps {eps} {name}: delta_rig {d2:.9f}  Lambda_off {lam:.4e}  d/d0 at tau {rows[-1, 0]:.4g}: {rows[-1, 3]:.8f}")


def d4():
    print("D4: Off and On chains (V_thr = 0.02), conservative part E_cons only: Lambda_cons = -[E_cons(tau) - E_cons(0)]/(L0 tau)")
    for eps in (0.2, 0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        L0 = 24.0 / 35 * eps ** 6
        T = 1.0 / (24.0 * eps ** 6 / 35) ** (1.0 / 3)
        for f in (0.05, 0.5):
            out = []
            for rs in (0.0, 1.0):
                eom = R.Eom(eps, -eps * (1 + dl), 1.0, rs)
                y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])
                rows = R.evolve(eom, y0, 0.02, f * T, 50.0 / eps, efun=eom.energy_cons)
                out.append((-(rows[-1, 2] - rows[0, 2]) / (L0 * rows[-1, 0]), rows[-1, 3]))
            tau = rows[-1, 0]
            a_eff = -2.0 * (out[0][1] - 1.0) / tau ** 2 / eps ** 6
            print(f"  eps {eps} f {f}: Lambda_cons off {out[0][0]:.4e} on {out[1][0]:.4e}  on - off {out[1][0] - out[0][0]:.4e}"
                  f"  d/d0 off {out[0][1]:.6f} on {out[1][1]:.6f}  -2(d/d0 - 1)/(tau^2 eps^6) off {a_eff:.1f}")


def d5():
    print("D5: one leg in the lab frame, reaction off, no reboost: [E_cons(t) - E_cons(0)]/(L0 t), d/d0 against 1/gamma(V)")
    for eps in (0.1, 0.05):
        roots, d3 = R.rigid_delta(eps)
        dl = min(roots, key=lambda x: abs(x - d3))
        L0 = 24.0 / 35 * eps ** 6
        eom = R.Eom(eps, -eps * (1 + dl), 1.0, 0.0)
        y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0, 0, 0])
        sol = R.solve_ivp(eom.rhs, [0, 4.0 / eps], y0, method="DOP853", rtol=R.RTOL, atol=R.ATOL, dense_output=True)
        e0 = eom.energy_cons(y0[:12])
        ts = np.linspace(0, sol.t[-1], 4001)
        vs = np.array([0.5 * (sol.sol(t)[8] + sol.sol(t)[11]) for t in ts])
        for V in (0.005, 0.01, 0.02, 0.05, 0.1):
            t = ts[np.argmax(vs >= V)]
            y = sol.sol(t)[:12]
            print(f"  eps {eps} V {V}: t {t:.4g}  dE_cons/(L0 t) {(eom.energy_cons(y) - e0) / (L0 * t):.4e}  "
                  f"d/d0 {np.linalg.norm(y[0:3] - y[3:6]):.8f}  sqrt(1 - V^2) {np.sqrt(1 - V * V):.8f}")


def d6():
    print("D6: Off chain at eps 0.1, V_thr 0.02: per-leg increment of E_cons, d and |v12| after each reboost")
    eps = 0.1
    roots, d3 = R.rigid_delta(eps)
    dl = min(roots, key=lambda x: abs(x - d3))
    L0 = 24.0 / 35 * eps ** 6
    eom = R.Eom(eps, -eps * (1 + dl), 1.0, 0.0)
    y0 = np.array([0, 0, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0])
    rows = R.evolve(eom, y0, 0.02, 1.2, 50.0 / eps, efun=eom.energy_cons)
    print("  leg  tau  eta  dE_cons  dE_cons/(L0 dtau)  d  |v12|")
    for k in range(1, len(rows)):
        dt = rows[k, 0] - rows[k - 1, 0]
        print(f"  {k:3d} {rows[k, 0]:.4f} {rows[k, 1]:.5f} {rows[k, 2] - rows[k - 1, 2]:+.3e} "
              f"{(rows[k, 2] - rows[k - 1, 2]) / (L0 * dt):+.3f} {rows[k, 3]:.7f} {rows[k, 4]:.3e}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", default="diag", choices=("diag", "schott"))
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    if a.check == "schott":
        sys.exit(check_schott(a.mutate))
    main()
    d4()
    d5()
    d6()
