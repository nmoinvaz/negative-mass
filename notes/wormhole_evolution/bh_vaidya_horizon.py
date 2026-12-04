#!/usr/bin/env python3
"""#546: the exact event horizon of #522's planted spacetime, and code 1's boundary ray against it.

    python3 bh_vaidya_horizon.py v0 [--mutate=vfac]                       control V0: the v map of the dust-free ray
    python3 bh_vaidya_horizon.py exact [--case=small] [--mutate=sign]     control X: the exact horizon r_EH(x+)
    python3 bh_vaidya_horizon.py ray --case=small --h=H [--out=FILE]       reading D: code 1's deepest last ESC ray against r_EH
    python3 bh_vaidya_horizon.py carry --ray=FILE [--x0=2.5,2.8,3.0] [--mutate=nocarry]
                                       D's named departure: the exact outgoing ray from code 1's r at x0, carried to 3.5

Method. In ingoing Vaidya form the ingoing rays x+ = const are v = const, so x+ labels v everywhere and m(v) is the Misner-Sharp mass
M(x+) of the reference ray x- = 0. Along that ray dr/dv = (1 - 2M/r)/2 gives dv/dx+ = 2 r_+ / (1 - 2M/r); the event horizon obeys
dr/dx+ = (dv/dx+) (1 - 2M(x+)/r) / 2, is r = 2 M1 after the dust, and is integrated backward from XP (an attractor backward in x+).
Shared with bh_vaidya_planted.py: the reference ray only. Criteria and mutations: negative-mass-raw I546-mac/README.md.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
from scipy.integrate import solve_ivp                     # noqa: E402
import bh_vaidya_planted as P                             # noqa: E402
sys.argv = argv
MUT = None


def ray_fields(Q, case):
    """Dense reference ray x- = 0: x+ -> (r, r_+, M)."""
    sol = P.integrate(Q, case)

    def at(x):
        y = sol.sol(x)
        return y[0], y[1], P.mass(x, y)
    return at


def dvdx(at, x):
    r, rp, M = at(x)
    return (1.0 if MUT == "vfac" else 2.0) * rp / (1.0 - 2.0 * M / r)


def horizon(Q, case, M1, xs):
    """r_EH at the x+ values xs (ascending), from r = 2 M1 at XP backward."""
    at = ray_fields(Q, case)
    XP = P.CASES[case]["XP"]

    def rhs(x, y):
        return [0.5 * dvdx(at, x) * (1.0 - 2.0 * at(x)[2] / y[0])]
    sol = solve_ivp(rhs, (XP, float(xs[0])), [2.0 * M1], method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True,
                    max_step=P.CASES[case]["wd"] / 50)
    return sol.sol(np.asarray(xs, float))[0], at


def cmd_v0(o):
    at = ray_fields(0.0, "mid")
    xs = np.linspace(0.0, 10.0, 201)
    d = np.array([dvdx(at, x) for x in xs])
    want = 2.0 * P.LAM0 * P.KP
    err = float(np.max(np.abs(d - want)))
    ok = err <= 1e-10
    print(f"V0 Q = 0: max |dv/dx+ - 2 lam0 KP| = {err:.2e} over x+ in [0, 10] (2 lam0 KP = {want}; bar 1e-10)")
    print(f"V0 {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def reference(case):
    Q = P.solve_Q(case)
    after = P.masses(Q, case)[1]
    M1 = float(np.mean(after))
    return Q, M1


def cmd_exact(o):
    case = o.get("case", "small")
    Q, M1 = reference(case)
    target = 2.0 * M1
    if MUT == "sign":
        Q = -Q
        M1 = float(np.mean(P.masses(Q, case)[1]))
    xs = np.linspace(0.0, 3.5, 3501)
    r, _ = horizon(Q, case, M1, xs)
    e35 = abs(r[-1] - target) / target
    dec = bool(np.all(np.diff(r) <= 1e-13))
    ok = e35 <= 1e-6 and dec
    for x in (0.0, 2.5, 3.0, 3.2, 3.3, 3.36, 3.4, 3.45, 3.5):
        print(f"  r_EH({x:.2f}) = {r[int(round(x * 1000))]:.10f}")
    print(f"X {case}: r_EH(3.5) = {r[-1]:.12f} against 2 M1 = {target:.12f}, rel {e35:.1e} (bar 1e-6); nonincreasing on [0, 3.5]: {dec}")
    print(f"X {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def cmd_ray(o):
    import bh_phantom_endstate as be
    import settled_mass as sm
    case, h = o["case"], float(o["h"])
    c = P.CASES[case]
    Q, M1 = reference(case)
    Np = int(round(c["XP"] / h))
    xp = np.arange(Np + 1) * h
    sol = P.integrate(Q, case, xs_eval=xp)
    Sp = np.zeros((2, Np + 1))
    Sp[0] = sol.y[0]
    Sp[1] = np.array([P.gauge_f(x)[0] for x in xp])

    def left(x):
        r, f = sm.schw_exact(P.LAM0, P.KP, P.XH, 0.0, x, P.XS)
        return np.array([float(r), float(f)])
    M = be.March(2, [], h, Np, left, float(o.get("rcut", 0.02)))
    lev = be.zoom(M, Sp, c["YM"], 16, 6, log=lambda *a, **k: None)
    rd = be.readings(lev)
    row = lev[-1].get("_row")
    if row is None:
        print(f"ray {case} h {h:g}: no deepest ESC row")
        return 1
    r1 = row[0]
    i35 = int(round(3.5 / h))
    rEH, _ = horizon(Q, case, M1, xp[:i35 + 1])
    rel = np.abs(r1[:i35 + 1] - rEH) / rEH
    first = {t: (float(xp[np.argmax(rel > t)]) if np.any(rel > t) else float("nan")) for t in (1e-3, 1e-2)}
    k = int(np.argmin(r1))
    bias = float(r1[k] - 2.0 * M1)
    dk = float(r1[k] - rEH[k]) if k <= i35 else float("nan")
    print(f"ray {case} h {h:g}: code 1 rmin {r1[k]:.10f} at x+ {xp[k]:.4f}, bias {bias:+.3e} ({bias / (2 * M1):+.3e}); "
          f"r_EH there {rEH[k] if k <= i35 else float('nan'):.10f}, r_1 - r_EH there {dk:+.3e}")
    print(f"ray {case} h {h:g}: first x+ with |r_1 - r_EH| / r_EH > 1e-3: {first[1e-3]:.4f}; > 1e-2: {first[1e-2]:.4f}")
    for x in (1.0, 2.0, 2.5, 2.8, 3.0, 3.1, 3.2, 3.3, 3.36, 3.4, 3.45, 3.5):
        i = int(round(x / h))
        print(f"  x+ {x:.2f}: r_1 {r1[i]:.10f}, r_EH {rEH[i]:.10f}, rel {(r1[i] - rEH[i]) / rEH[i]:+.3e}")
    if o.get("out"):
        step = max(1, int(round(0.001 / h)))
        json.dump(dict(case=case, h=h, M1=M1, x_c=rd.get("x_c"), rmin_seq=rd.get("rmin_seq"), xp=xp[:i35 + 1:step].tolist(),
                       r1=r1[:i35 + 1:step].tolist(), rEH=rEH[::step].tolist()), open(o["out"], "w"))
    return 0


def cmd_carry(o):
    """Carry code 1's ray from its r at x0 forward with the exact outgoing-ray equation, and compare least radii (D)."""
    d = json.load(open(o["ray"]))
    case, M1 = d["case"], d["M1"]
    Q, _ = reference(case)
    at = ray_fields(Q, case)
    xp, r1, rEH = np.array(d["xp"]), np.array(d["r1"]), np.array(d["rEH"])
    k1 = int(np.argmin(r1))
    bias1 = r1[k1] - 2 * M1
    ok = True
    for x0 in (float(v) for v in o.get("x0", "2.5,2.8,3.0").split(",")):
        i0 = int(np.argmin(np.abs(xp - x0)))
        start = rEH[i0] if MUT == "nocarry" else r1[i0]

        def rhs(x, y):
            return [0.5 * dvdx(at, x) * (1.0 - 2.0 * at(x)[2] / y[0])]
        sol = solve_ivp(rhs, (xp[i0], 3.5), [start], method="DOP853", rtol=1e-13, atol=1e-16, t_eval=xp[i0:], max_step=0.002)
        rc = sol.y[0]
        kc = int(np.argmin(rc))
        biasc = rc[kc] - 2 * M1
        ratio = biasc / bias1
        good = 0.5 <= ratio <= 2.0
        ok &= good
        dev = float(np.max(np.abs(rc - r1[i0:]) / r1[i0:]))
        print(f"carry {case} h {d['h']:g} from x+ {xp[i0]:.3f} (offset r_1 - r_EH {r1[i0] - rEH[i0]:+.2e}): least r {rc[kc]:.10f} at "
              f"x+ {sol.t[kc]:.4f}, bias {biasc:+.3e} against code 1's {bias1:+.3e} at x+ {xp[k1]:.4f}, ratio {ratio:.3f}; "
              f"max |r_carry - r_1| / r_1 on [x0, 3.5] {dev:.1e}: {'within 2' if good else 'outside 2'}")
    print(f"D {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def main():
    global MUT
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    MUT = o.get("mutate")
    return {"v0": cmd_v0, "exact": cmd_exact, "ray": cmd_ray, "carry": cmd_carry}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
