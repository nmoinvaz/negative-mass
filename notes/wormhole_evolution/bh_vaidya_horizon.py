#!/usr/bin/env python3
"""#546: the exact event horizon of #522's planted spacetime, and code 1's boundary ray against it.

    python3 bh_vaidya_horizon.py v0 [--mutate=vfac]                       control V0: the v map of the dust-free ray
    python3 bh_vaidya_horizon.py exact [--case=small] [--mutate=sign]     control X: the exact horizon r_EH(x+)
    python3 bh_vaidya_horizon.py ray --case=small --h=H [--out=FILE]       reading D: code 1's deepest last ESC ray against r_EH
    python3 bh_vaidya_horizon.py carry --ray=FILE [--x0=2.5,2.8,3.0] [--mutate=nocarry]
                                       D's named departure: the exact outgoing ray from code 1's r at x0, carried to 3.5
    python3 bh_vaidya_horizon.py int2                                      control: integrate2 against #522's integrator on `small`
    python3 bh_vaidya_horizon.py refB --t2=2M1 --wd=W [--mutate=sign]      B0: the tiny case's reference ray and exact horizon
    python3 bh_vaidya_horizon.py runB --t2=2M1 --wd=W --h=H --out=FILE      code 1 on the tiny case (as bh_vaidya_planted run)
    python3 bh_vaidya_horizon.py checkB --raw=DIR [--mutate=shift]         B1 and B2 over DIR/runs/*.json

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


def integrate2(Q, case, xs_eval=None, force=False):
    """bh_vaidya_planted.integrate's equations, with the small step only inside the dust (narrow dust in part 2)."""
    c = P.CASES[case]
    if c["wd"] >= 0.1 and not force:
        return P.integrate(Q, case, xs_eval)

    def rhs(x, y):
        r, rp, rm = y
        f, fp = P.gauge_f(x)
        Tpp = -Q * float(P.bump((x - c["xd"]) / c["wd"])) / (r * r)
        return [rp, -fp * rp - 0.5 * r * Tpp, -(rp * rm + 0.5 * math.exp(-f)) / r]
    r0, rp0, rm0, _, _ = P.schw_ray_quants(0.0)
    edges = [0.0, c["xd"] - c["wd"], c["xd"] + c["wd"], c["XP"]]
    steps = [0.05, c["wd"] / 50, 0.05]
    y, sols, ts, ys = [r0, rp0, rm0], [], [], []
    for a, b, ms in zip(edges[:-1], edges[1:], steps):
        te = None if xs_eval is None else xs_eval[(xs_eval >= a) & ((xs_eval < b) | (b == edges[-1]))]
        so = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True, t_eval=te, max_step=ms)
        sols.append((a, b, so.sol))
        if te is not None:
            ts.append(so.t)
            ys.append(so.y)
        y = so.sol(b)

    class Sol:
        pass
    out = Sol()

    def dense(x):
        for a, b, f in sols:
            if x <= b:
                return f(x)
        return sols[-1][2](x)
    out.sol = dense
    if xs_eval is not None:
        out.t, out.y = np.concatenate(ts), np.concatenate(ys, axis=1)
    return out


def masses2(Q, case):
    c = P.CASES[case]
    sol = integrate2(Q, case)
    before = [P.mass(x, sol.sol(x)) for x in np.linspace(0.0, c["xd"] - c["wd"], 7)]
    after = [P.mass(x, sol.sol(x)) for x in np.linspace(c["xd"] + c["wd"], c["XP"], 7)]
    return before, after, sol


def add_case(t2, wd):
    name = f"B_{t2:g}_{wd:g}"
    P.CASES[name] = dict(target=t2 / 2.0, xd=3.0, wd=wd, XP=10.0, YM=2.9)
    return name


def solve_Q2(case):
    from scipy.optimize import brentq
    c = P.CASES[case]
    return brentq(lambda q: masses2(q, case)[1][-1] - c["target"], 0.0, 4.0 * 0.5 / c["wd"], xtol=1e-14 / c["wd"])


def ray_fields(Q, case):
    """Dense reference ray x- = 0: x+ -> (r, r_+, M). Outside the dust m(v) is constant in Vaidya, so M there is lam0/2 before
    and the ray's mean M1 after; the ray's own M carries roundoff near 1e-12 that stalls the stiff horizon march at small M1."""
    sol = integrate2(Q, case)
    c = P.CASES[case]
    lo, hi = c["xd"] - c["wd"], c["xd"] + c["wd"]
    M1 = float(np.mean([P.mass(x, sol.sol(x)) for x in np.linspace(hi, c["XP"], 7)]))

    def at(x):
        y = sol.sol(x)
        M = P.LAM0 / 2 if x <= lo else (M1 if x >= hi else P.mass(x, y))
        return y[0], y[1], M
    return at


def dvdx(at, x):
    r, rp, M = at(x)
    return (1.0 if MUT == "vfac" else 2.0) * rp / (1.0 - 2.0 * M / r)


def horizon(Q, case, M1, xs):
    """r_EH at the x+ values xs (ascending), from r = 2 M1 at XP backward; small steps only inside the dust."""
    at = ray_fields(Q, case)
    c = P.CASES[case]

    def rhs(x, y):
        return [0.5 * dvdx(at, x) * (1.0 - 2.0 * at(x)[2] / y[0])]
    x0 = float(xs[0])
    lo, hi = c["xd"] - c["wd"], c["xd"] + c["wd"]
    knots = [c["XP"]] + [k for k in (hi, lo) if x0 < k < c["XP"]] + [x0]
    y, segs = [2.0 * M1], []
    for a, b in zip(knots[:-1], knots[1:]):
        inside = b >= lo - 1e-12 and a <= hi + 1e-12
        so = solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-13, atol=1e-16, dense_output=True,
                       max_step=min(0.01, c["wd"] / 50) if inside else 0.01)
        segs.append((b, a, so.sol))
        y = so.sol(b)
    xs = np.asarray(xs, float)
    out = np.empty_like(xs)
    for i, x in enumerate(xs):
        for lo, hi, f in segs:
            if lo - 1e-15 <= x <= hi + 1e-15:
                out[i] = f(x)[0]
                break
    return out, at


def carry_least(at, x0, r0, x1):
    """Least r of the exact outgoing ray from r0 at x0, on [x0, x1]."""
    def rhs(x, y):
        return [0.5 * dvdx(at, x) * (1.0 - 2.0 * at(x)[2] / y[0])]
    so = solve_ivp(rhs, (x0, x1), [r0], method="DOP853", rtol=1e-13, atol=1e-18, dense_output=True, max_step=(x1 - x0) / 400)
    t = np.linspace(x0, x1, 40001)
    r = so.sol(t)[0]
    return float(r.min()), float(t[np.argmin(r)])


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


def cmd_int2(o):
    Q = P.solve_Q("small")
    xs = np.linspace(0.0, 10.0, 2001)
    a = P.integrate(Q, "small", xs_eval=xs).y
    b = integrate2(Q, "small", xs, force=True).y
    if MUT == "q":
        b = integrate2(Q * (1 + 1e-9), "small", xs, force=True).y
    err = float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(a))))
    ok = err <= 1e-11
    print(f"int2: max scaled |integrate2 - integrate| on `small`, x+ in [0, 10] = {err:.2e} (bar 1e-11)")
    print(f"int2 {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def cmd_refB(o):
    t2, wd = float(o["t2"]), float(o["wd"])
    case = add_case(t2, wd)
    c = P.CASES[case]
    Q = solve_Q2(case)
    if MUT == "sign":
        Q = -Q
    before, after, _ = masses2(Q, case)
    M0, M1 = P.LAM0 / 2, float(np.mean(after))
    d0, d1 = max(abs(m - M0) for m in before), max(abs(m - M1) for m in after)
    rf = d0 <= 1e-12 and d1 <= 1e-11 and abs(M1 - t2 / 2) <= 1e-10
    print(f"B0 {case}: Q {Q:.10f}, M0 dev {d0:.1e}, M1 {M1:.13f} (dev {d1:.1e}, target {t2 / 2:.13f}): RF {'PASS' if rf else 'FAIL'}")
    xe = c["xd"] + c["wd"]
    xs = np.linspace(0.0, xe, 4001)
    try:
        r, _ = horizon(Q, case, M1 if MUT != "sign" else M1, xs)
        ex = abs(r[-1] - t2) / t2
        dec = bool(np.all(np.diff(r) <= 1e-13))
    except Exception as e:                                     # noqa: BLE001
        print(f"B0 {case}: horizon failed: {e}")
        ex, dec = float("inf"), False
    xok = ex <= 1e-6 and dec
    print(f"B0 {case}: r_EH(xd + wd) against 2 M1 = {t2}: rel {ex:.1e} (bar 1e-6), nonincreasing {dec}: X {'PASS' if xok else 'FAIL'}")
    ok = rf and xok
    print(f"B0 {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def cmd_runB(o):
    import time
    import bh_phantom_endstate as be
    import settled_mass as sm
    t0 = time.time()
    t2, wd, h = float(o["t2"]), float(o["wd"]), float(o["h"])
    case = add_case(t2, wd)
    c = P.CASES[case]
    rcut = float(o.get("rcut", 0.0003))
    Q = solve_Q2(case)
    M1 = float(np.mean(masses2(Q, case)[1]))
    Np = int(round(c["XP"] / h))
    xp = np.arange(Np + 1) * h
    sol = integrate2(Q, case, xs_eval=xp)
    Sp = np.zeros((2, Np + 1))
    Sp[0] = sol.y[0]
    Sp[1] = np.array([P.gauge_f(x)[0] for x in xp])

    def left(x):
        r, f = sm.schw_exact(P.LAM0, P.KP, P.XH, 0.0, x, P.XS)
        return np.array([float(r), float(f)])
    M = be.March(2, [], h, Np, left, rcut)
    lev = be.zoom(M, Sp, c["YM"], 16, 6, log=lambda *a, **k: None)
    rd = be.readings(lev)
    rmin = rd["rmin_seq"][-1] if rd.get("boundary") else float("nan")
    rec = dict(case=case, t2=t2, wd=wd, h=h, XP=c["XP"], rcut=rcut, Q=Q, M1=M1, target=2 * M1, rmin=rmin, rmin_seq=rd.get("rmin_seq"),
               xpmin_seq=rd.get("xpmin_seq"), x_c=rd.get("x_c"), gap=rd.get("gap"), depth=rd.get("depth"), secs=time.time() - t0)
    json.dump(rec, open(o["out"], "w"), indent=1, default=float)
    print(f"runB {case} h {h:g}: 2 M1 {2 * M1:.10f}, rmin {rmin:.10f} (rel {rmin / (2 * M1) - 1:+.3e}) at x+ "
          f"{(rd.get('xpmin_seq') or [float('nan')])[-1]:.5f}, x_c {rd.get('x_c')}, depth {rd.get('depth')}; {rec['secs']:.0f} s", flush=True)
    return 0 if rd.get("boundary") else 1


def amplification(t2, wd, delta=1e-9):
    case = add_case(t2, wd)
    c = P.CASES[case]
    Q = solve_Q2(case)
    M1 = float(np.mean(masses2(Q, case)[1]))
    x0 = c["xd"] - c["wd"]
    r0, at = horizon(Q, case, M1, np.array([x0, x0 + 1e-9]))
    least, where = carry_least(at, x0, r0[0] + delta, min(c["XP"], c["xd"] + 6 * c["wd"]))
    return (least - 2 * M1) / delta, where


def cmd_checkB(o):
    runs = [json.load(open(f)) for f in sorted(__import__("glob").glob(os.path.join(o["raw"], "runs", "*.json")))]
    cases = sorted({(r["t2"], r["wd"]) for r in runs})
    dec_a = []
    print("B1 case (2 M1, wd): bias (rmin - 2 M1) / 2 M1 by h; change between the two h; exact amplification A at offset 1e-9")
    for t2, wd in cases:
        rs = sorted((r for r in runs if (r["t2"], r["wd"]) == (t2, wd)), key=lambda r: -r["h"])
        tgt = [r["target"] - (0.0004 if MUT == "shift" else 0.0) for r in rs]
        b = [(r["rmin"] - t) / t for r, t in zip(rs, tgt)]
        A, where = amplification(t2, wd)
        ch = b[-1] - b[-2] if len(b) > 1 else float("nan")
        print(f"B1 ({t2:g}, {wd:g}): " + ", ".join(f"h {r['h']:g} {x:+.3e}" for r, x in zip(rs, b)) + f"; change {ch:+.2e}; A {A:.3e} (least r at x+ {where:.4f})")
        if abs(t2 - 0.00107) < 1e-9:
            dec_a.append(b[-1])
    if len(dec_a) != 3:
        print(f"B2: {len(dec_a)} `a` cases, need 3")
        return 3
    if all(x < 0.30 for x in dec_a):
        d, rc = "stands", 0
    elif all(x >= 0.30 for x in dec_a):
        d, rc = "withdrawn", 2
    else:
        d, rc = "undecided", 3
    print(f"B2 #523's ruling-out {d}: `a` biases at the finest h {[f'{x:+.3e}' for x in dec_a]} (bar +30 %)" + (f" (mutation {MUT})" if MUT else ""))
    return rc


def main():
    global MUT
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    MUT = o.get("mutate")
    return {"v0": cmd_v0, "exact": cmd_exact, "ray": cmd_ray, "carry": cmd_carry, "int2": cmd_int2, "refB": cmd_refB, "runB": cmd_runB,
            "checkB": cmd_checkB}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
