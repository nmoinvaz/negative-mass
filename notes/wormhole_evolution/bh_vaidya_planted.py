#!/usr/bin/env python3
"""#522: a planted horizon that shrinks to a known least radius, read through code 1's march and zoom unchanged.

    python3 bh_vaidya_planted.py ref  [--case=mid|small] [--mutate=sign]      the initial ray, M0 and M1 (no march)
    python3 bh_vaidya_planted.py run  --case=mid|small --h=H [--XP=X] [--rcut=R] [--out=FILE]   march and zoom (code 1's March, zoom, readings)
    python3 bh_vaidya_planted.py check --raw=DIR [--mutate=shift]              the declared checks over DIR/runs/*.json

Physics. Ingoing null dust T = mu k k with k_a = d_a x+ has only T_{++} != 0; it is trace-free, so R_{+-} = R_thth = 0 and code 1's
evolution equations (dn.py: r_{+-}, f_{+-}) are those of vacuum. The dust enters only the constraint along the initial outgoing ray x- = 0,
    r_{++} + f_+ r_+ = -(r/2) T_{++}       (D = 4, 8 pi G = 1),
and is carried off it by the Bianchi identity. So Vaidya data are code 1's vacuum march started from a ray that solves this constraint.
The left column x+ = 0 is exact Schwarzschild of horizon radius lam0 (settled_mass.schw_exact, PL1's gauge); on the ray x- = 0 the gauge
f(x+) is that of the same exact solution, and (r, r_+, r_-) are integrated in x+ from the exact values at x+ = 0 with
    r_{++} = -f_+ r_+ - (r/2) T_{++},     (r_-)_+ = -(r_+ r_- + e^{-f}/2) / r,      T_{++} = -Q b((x+ - xd)/wd) / r^2,
b(u) = (1 - u^2)^4 on |u| < 1 (C^3, compact), Q > 0 for negative energy (DOP853, rtol 1e-13). The Misner-Sharp mass
M = (r/2)(1 + 2 e^f r_+ r_-) is lam0/2 before the dust and M1 after it, constant to the integration error. After the dust the spacetime
is Schwarzschild of mass M1, so the event horizon ends at r = 2 M1, and the least r of the escaping rays (readings' rmin_seq, as PL2 reads
it for static Schwarzschild) tends to 2 M1 as the boundary converges: the planted least radius.

Cases: `mid` (lam0 0.6 to 2 M1 about 0.3) and `small` (lam0 0.6 to 2 M1 about 0.06, ten times smaller, the regime of #514's holes).
Q is solved (brentq) to hit the target M1; the M1 the ODE gives is the reference, whatever it is.

Criteria (declared 2026-12-03 before any march; the kit's README repeats them):
- RF1: before the dust M = lam0/2 to 1e-12 along the ray; after it M is constant to 1e-11 (the reference M1).
- RF2 (mutation `sign`): Q -> -Q (positive energy of the same size) must fail RF1 (M1 > M0, or the ray collapses).
- V1: at the finest h, |rmin - 2 M1| <= 1 % of 2 M1 (the low end of #516's 1 to 4 % scatter) in both cases.
- V2: the error rmin - 2 M1 shrinks with h; its ratio over the two finest halvings is reported as an order (first order expected, as PL1).
- V3 (mutation `shift`): the check against 2 (M1 + 0.02 lam0) fails V1 in both cases.
- Reported, not gated: the small case at one h with XP = 14 and with rcut = 0.005 (the kit's diag folder), to see what sets
  any bias.
Development marches on the Mac (before the kit, after these criteria were written; not runs of record): mid h 0.005 to 0.0003125
read 2 M1 +1.4e-3, +2.0e-3, +6.5e-4, +2.0e-4, +2.4e-4 relative; small +4.9e-2, +3.9e-2, +2.9e-2, +5.0e-2, +3.0e-2.
"""
import glob
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
from scipy.integrate import solve_ivp                     # noqa: E402
from scipy.optimize import brentq                         # noqa: E402
import bh_phantom_endstate as be                          # noqa: E402
import settled_mass as sm                                 # noqa: E402
sys.argv = argv

LAM0, KP, XH, XS = 0.6, 2.0, 2.0, 3.0                     # PL1's exact Schwarzschild
CASES = dict(mid=dict(target=0.15, xd=3.0, wd=0.5, XP=10.0, YM=2.9), small=dict(target=0.03, xd=3.0, wd=0.5, XP=10.0, YM=2.9))
MUT = None


def schw_ray_quants(xp):
    """Exact r, r_+, r_-, f, f_+ of Schwarzschild lam0 on x- = 0 at x+ = xp (settled_mass.schw_exact's gauge)."""
    lam, Up = LAM0, (0.0 - XH) / LAM0
    lnVp = -math.log(2.0 * KP * lam) + KP * (xp - XS)
    Z = -Up * math.exp(lnVp)
    w = float(sm.lambertw0(np.array([Z]))[0])
    rpr = 1.0 + w
    r = lam * rpr
    dw_dZ = w / (Z * (1.0 + w))
    r_p = lam * dw_dZ * KP * Z                                  # dZ/dx+ = kp Z
    r_m = lam * dw_dZ * (-math.exp(lnVp) / lam)                 # dZ/dx- = -e^{lnVp} / lam
    f = -(math.log(2.0) - math.log(rpr) + 1.0 - rpr + math.log(KP * lam) + lnVp)
    rpr_x = KP * w / (1.0 + w)
    f_p = rpr_x * (1.0 / rpr + 1.0) - KP
    return r, r_p, r_m, f, f_p


def gauge_f(xp):
    return schw_ray_quants(xp)[3], schw_ray_quants(xp)[4]


def bump(u):
    return np.where(np.abs(u) < 1.0, (1.0 - u * u) ** 4, 0.0)


def integrate(Q, case, xs_eval=None):
    c = CASES[case]

    def rhs(x, y):
        r, rp, rm = y
        f, fp = gauge_f(x)
        Tpp = -Q * float(bump((x - c["xd"]) / c["wd"])) / (r * r)
        return [rp, -fp * rp - 0.5 * r * Tpp, -(rp * rm + 0.5 * math.exp(-f)) / r]
    r0, rp0, rm0, _, _ = schw_ray_quants(0.0)
    return solve_ivp(rhs, (0.0, c["XP"]), [r0, rp0, rm0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True,
                     t_eval=xs_eval, max_step=c["wd"] / 50)


def mass(x, y):
    f = gauge_f(x)[0]
    return 0.5 * y[0] * (1.0 + 2.0 * math.exp(f) * y[1] * y[2])


def masses(Q, case):
    c = CASES[case]
    sol = integrate(Q, case)
    before = [mass(x, sol.sol(x)) for x in np.linspace(0.0, c["xd"] - c["wd"], 7)]
    after = [mass(x, sol.sol(x)) for x in np.linspace(c["xd"] + c["wd"], c["XP"], 7)]
    return before, after, sol


def solve_Q(case):
    c = CASES[case]
    return brentq(lambda q: masses(q, case)[1][-1] - c["target"], 0.0, 5.0, xtol=1e-14)


def reference(case):
    Q = solve_Q(case)
    if MUT == "sign":
        Q = -Q
    before, after, sol = masses(Q, case)
    return Q, before, after, sol


def cmd_ref(o):
    case = o.get("case", "mid")
    Q, before, after, _ = reference(case)
    M0, M1 = LAM0 / 2, float(np.mean(after))
    d0, d1 = max(abs(m - M0) for m in before), max(abs(m - M1) for m in after)
    ok = d0 <= 1e-12 and d1 <= 1e-11 and M1 < M0
    print(f"ref {case}: Q {Q:.12f}, M0 {M0:.12f} (max dev {d0:.1e}), M1 {M1:.13f} (max dev {d1:.1e}), 2 M1 {2 * M1:.12f}")
    print(f"RF1 {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def cmd_run(o):
    case, h = o["case"], float(o["h"])
    c = dict(CASES[case])
    c["XP"] = float(o.get("XP", c["XP"]))
    rcut = float(o.get("rcut", 0.02))
    t0 = time.time()
    Q, before, after, _ = reference(case)
    M1 = float(np.mean(after))
    Np = int(round(c["XP"] / h))
    xp = np.arange(Np + 1) * h
    CASES[case]["XP"] = c["XP"]
    sol = integrate(Q, case, xs_eval=xp)
    Sp = np.zeros((2, Np + 1))
    Sp[0] = sol.y[0]
    Sp[1] = np.array([gauge_f(x)[0] for x in xp])

    def left(x):
        r, f = sm.schw_exact(LAM0, KP, XH, 0.0, x, XS)
        return np.array([float(r), float(f)])
    M = be.March(2, [], h, Np, left, rcut)
    lev = be.zoom(M, Sp, c["YM"], 16, 6, log=lambda *a, **k: None)
    rd = be.readings(lev)
    for L in lev:
        L.pop("_row", None)
    rmin = rd["rmin_seq"][-1] if rd.get("boundary") else float("nan")
    rec = dict(case=case, h=h, XP=c["XP"], rcut=rcut, Q=Q, M1=M1, target=2 * M1, rmin=rmin, rmin_seq=rd.get("rmin_seq"), xpmin_seq=rd.get("xpmin_seq"), x_c=rd.get("x_c"), gap=rd.get("gap"),
               depth=rd.get("depth"), secs=time.time() - t0)
    if o.get("out"):
        json.dump(rec, open(o["out"], "w"), indent=1, default=float)
    print(f"run {case} h {h:g}: 2 M1 {2 * M1:.10f}, rmin {rmin:.10f} (rel {rmin / (2 * M1) - 1:+.3e}) at x+ {(rd.get('xpmin_seq') or [float('nan')])[-1]:.4f}, x_c {rd.get('x_c')}, depth {rd.get('depth')}; "
          f"{rec['secs']:.0f} s", flush=True)
    return 0 if rd.get("boundary") else 1


def cmd_check(o):
    runs = [r for r in (json.load(open(f)) for f in sorted(glob.glob(os.path.join(o["raw"], "runs", "*.json"))))
            if r.get("rcut", 0.02) == 0.02 and r.get("XP") == CASES[r["case"]]["XP"]]
    ok = True
    for case in ("mid", "small"):
        rs = sorted((r for r in runs if r["case"] == case), key=lambda r: -r["h"])
        if len(rs) < 3:
            print(f"V {case}: {len(rs)} runs, need 3")
            ok = False
            continue
        tgt = rs[-1]["target"] + (2 * 0.02 * LAM0 if MUT == "shift" else 0.0)
        errs = [r["rmin"] - tgt for r in rs]
        rel = errs[-1] / tgt
        v1 = abs(rel) <= 0.01
        ok &= v1
        order = math.log(abs(errs[-2] / errs[-1]), 2) if errs[-1] != 0 and errs[-2] != 0 else float("nan")
        print(f"{case}: h {[r['h'] for r in rs]}, rmin - 2 M1 {[f'{e:+.3e}' for e in errs]}, 2 M1 {tgt:.10f}")
        print(f"V1 {'PASS' if v1 else 'FAIL'}: {case} at the finest h, |rmin - 2 M1| / 2 M1 = {abs(rel):.3e} (bar 1e-2)")
        print(f"V2 (reported): {case} errors shrink with h: {all(abs(a) > abs(b) for a, b in zip(errs[:-1], errs[1:]))}; order over the last halving {order:.2f}")
    print(f"check: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def main():
    global MUT
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    MUT = o.get("mutate")
    return {"ref": cmd_ref, "run": cmd_run, "check": cmd_check}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
