#!/usr/bin/env python3
"""#513: what a phantom pulse leaves of a black hole. Classifies each outgoing ray x- = const and zooms on the boundary between the rays
that escape and those that do not (coordinator's driver).

    python3 bh_phantom_endstate.py run --C=0.2 --eps3=-1 [--h=0.000625] [--XP=14] [--YM=3] [--rcut=0.02] [--R=16] [--levels=6] --out=FILE.json
    python3 bh_phantom_endstate.py planted [--mutate=NAME]       exact Schwarzschild through the same march and zoom (criteria PL)
    python3 bh_phantom_endstate.py analyze515 --raw=DIR [--cuts=0.02,0.01,0.005] [--targets=-0.3,-0.6,-1.2,-2.4] [--width=W3] [--pred=W3,E,LO,HI] [--mutate=rmin_scale]
                                                                 the checks declared in I515-win (pulse widths) and its follow-ups
    python3 bh_phantom_endstate.py energy --C=0.1 [--eps3=-1] [--w3=0.4] [--h=0.0003125]   the third pulse's energy on the initial ray
    python3 bh_phantom_endstate.py analyze --raw=DIR [--raw508=DIR] [--mutate=rmin_scale]   the checks declared in the raw README (I513-win)

Data as #508 (bh_phantom_pulse.py): family G at D = 4, A = p*_h (1 - dA) on the collapse side, normal pulse B, and a third field
(eps3 = -1 phantom, +1 normal control) with a Gaussian of amplitude C at x+ = xc3 on the '+' ray, which falls in after the hole forms.

Level 0 marches the rectangle x+ in [0, XP], x- in [0, YM] at spacing h without storing it: each row of the march is one outgoing ray
x- = const, read whole. A ray is ESC (alive at XP with r_+ > 0), TRAP (alive at XP with r_+ <= 0) or CRASH (dead before XP: r < rcut on
it or in its past; T = the first dead x+). Level k >= 1 is a box of R + 4 rows of width hm/R over all x+, whose lower ray is the previous
level's last ESC row before its first non-ESC row (exact) and whose left ray is the initial column (static data, cubic). Characteristic
evolution has no upstream dependence, so each box is exact in its domain. Per level: the boundary, the last ESC ray's min of r (where
r_+ = 0: it crosses the trapping horizon there, M = r/2) and x+ there, its r at XP, and the first non-ESC ray's T.

A horizon makes T diverge as x- comes down to the boundary x_c: near a hole of surface gravity kappa (per unit x+), T = a - b ln(x- - x_c)
with b = 1/kappa. A singularity seen from outside makes T finite there. The escaping rays' min r tends to the event horizon's least radius.
Units: a = 1, 8 pi G = 1, D = 4. Mutations: planted `hm_coarse` (the boxes march with the coarse hm: PL1-PL3 fail), `row_off` (each box's
lower ray taken one row below the last ESC row it is labelled with).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import dn                                                 # noqa: E402
import settled_mass as sm                                 # noqa: E402
sys.argv = sys_argv

MUT = None
ESC, TRAP, CRASH = 0, 1, 2


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


class March:
    """Rows of the march over x+ nodes 0..Np at spacing hp; left(x) gives the initial column at x- = x (all fields)."""

    def __init__(self, n, eps, hp, Np, left, rcut):
        self.n, self.eps, self.hp, self.Np, self.left, self.rcut = n, np.asarray(eps, float), hp, Np, left, rcut
        self.par = dn.kernel_params(n, self.eps, 1)

    def ray(self, row, drow, rm_end=float("nan")):
        """(class, min r over live nodes, x+ there, T, r at XP, r_+ at XP, Misner-Sharp M at XP from rm_end = r_- there)."""
        al = drow == 0
        ii = np.flatnonzero(al)
        k = ii[np.argmin(row[0, ii])]
        rmin, xpmin = float(row[0, k]), k * self.hp
        if not al.all():
            return CRASH, rmin, xpmin, float(np.argmin(al) * self.hp), float("nan"), float("nan"), float("nan")
        rp = (3 * row[0, -1] - 4 * row[0, -2] + row[0, -3]) / (2 * self.hp)
        r = float(row[0, -1])
        Mxp = 0.5 * r * (1 + 2 * math.exp(row[1, -1]) * rp * rm_end)            # D = 4: M = r/2 (1 + 2 e^f r_+ r_-)
        return (ESC if rp > 0 else TRAP), rmin, xpmin, float("inf"), r, float(rp), float(Mxp)

    def box(self, lower, x0, hm, nrows, xmin=1.0, stop=False):
        """March rows x0 + m hm, m = 1..nrows, from the lower row at x0 (alive, counted ESC). Returns the rays and the boundary: the last
        ESC row (its values) before the first non-ESC row with x- > xmin."""
        old = np.ascontiguousarray(lower.copy())
        new = np.empty_like(old)
        dold = np.zeros(self.Np + 1, np.uint8)
        dnew = np.zeros_like(dold)
        hk = self.hp if MUT == "hm_coarse" else hm
        rays, bnd = [], None
        prev = (x0, self.ray(old, dold), old.copy())
        pprev = prev
        for m in range(1, nrows + 1):
            x = x0 + m * hm
            new[:, 0] = self.left(x)
            dnew[0] = 0
            sm.row_step2(old, new, dold, dnew, self.hp, hk, self.par, self.eps, self.rcut, 1e300)
            st = self.ray(new, dnew, (new[0, -1] - old[0, -1]) / hm if dold[-1] == 0 and dnew[-1] == 0 else float("nan"))
            rays.append((x,) + st)
            if bnd is None and x > xmin and prev[1][0] == ESC and st[0] != ESC:
                bnd = dict(x_esc=prev[0], x_non=x, row=pprev[2] if MUT == "row_off" else prev[2], esc=prev[1], non=st)
                if stop:
                    break
            pprev = prev
            prev = (x, st, new.copy() if st[0] == ESC else None)
            old, new = new, old
            dold, dnew = dnew, dold
        return rays, bnd


def cubic_left(col, h, shift=0.0):
    """The column col[:, j] at x- = j h, by 4-point Lagrange interpolation."""
    def left(x):
        s = x / h + shift
        j = int(math.floor(s))
        t = s - j
        if abs(t) < 1e-12:
            return col[:, j].copy()
        w = (-t * (1 - t) * (2 - t) / 6, (1 + t) * (1 - t) * (2 - t) / 2, (1 + t) * t * (2 - t) / 2, -(1 + t) * t * (1 - t) / 6)
        return w[0] * col[:, j - 1] + w[1] * col[:, j] + w[2] * col[:, j + 1] + w[3] * col[:, j + 2]
    return left


def zoom(M, Sp, YM, R, levels, xmin=1.0, log=print):
    """Level 0 over x- in (0, YM] at hm = hp, then `levels` boxes. Returns per level: rays and boundary readings."""
    t0 = time.time()
    hp = M.hp
    rays, b = M.box(Sp, 0.0, hp, int(round(YM / hp)), xmin=xmin)
    out = []
    hm = hp
    for k in range(levels + 1):
        rec = dict(level=k, hm=hm, rays=[list(r) for r in rays])
        if b is None:
            rec["boundary"] = None
            out.append(rec)
            log(f"  level {k}: no ESC to non-ESC boundary")
            break
        e, n = b["esc"], b["non"]
        rec["boundary"] = dict(x_esc=b["x_esc"], x_non=b["x_non"], non_class=n[0], T_non=n[3], rp_non=n[5],
                               esc_rmin=e[1], esc_xpmin=e[2], esc_rend=e[4], esc_rpend=e[5])
        out.append(rec)
        log(f"  level {k}: hm {hm:.3e}, x_esc {b['x_esc']:.15f}, ESC rmin {e[1]:.6f} at x+ {e[2]:.4f}, r(XP) {e[4]:.4f}, r_+(XP) {e[5]:+.2e}; "
            f"non-ESC {'ESC TRAP CRASH'.split()[n[0]]} T {n[3]:.4f}  ({time.time() - t0:.0f} s)", flush=True)
        if k == levels:
            out[-1]["_row"] = b["row"]                           # the deepest level's last ESC row (all fields), for --dump
            break
        hm = hm / R
        rays, b = M.box(b["row"], b["x_esc"], hm, R + 4, xmin=xmin)
        if b is not None:
            out[-1]["_row"] = None
    return out


def logfit(levels, x_c, dmin):
    """T = a + b (-ln(x - x_c)) over the CRASH rays of levels >= 1 with x - x_c >= max(dmin, 2 hm_k) and <= 1e-3 (TRAP rays excluded).
    Each box marches with its own hm, so its discrete horizon is offset from the deepest one by O(hm_k); level 0 and rays within two of
    their own rows of the boundary are left out. Returns b, a, rms, n and the range of -ln d."""
    pts = [(r[0] - x_c, r[4]) for L in levels if L["level"] >= 1 for r in L["rays"]
           if r[1] == CRASH and r[0] - x_c >= max(dmin, 2 * L["hm"]) and r[0] - x_c <= 1e-3]
    if len(pts) < 4:
        return dict(b=float("nan"), n=len(pts))
    d, T = np.array(pts).T
    X = -np.log(d)

    def fit(sel):
        Amat = np.vstack([np.ones(sel.sum()), X[sel]]).T
        (a, b), *_ = np.linalg.lstsq(Amat, T[sel], rcond=None)
        return float(a), float(b), float(np.sqrt(np.mean((T[sel] - (a + b * X[sel])) ** 2)))
    a, b, rms = fit(np.ones(len(X), bool))
    mid = 0.5 * (X.min() + X.max())
    lo, hi = X < mid, X >= mid                                     # far half (larger d) and near half (smaller d) of the -ln d range
    b_far = fit(lo)[1] if lo.sum() >= 3 else float("nan")
    b_near = fit(hi)[1] if hi.sum() >= 3 else float("nan")
    return dict(b=b, a=a, rms=rms, n=int(len(T)), lnd=[float(X.min()), float(X.max())], b_far=b_far, b_near=b_near)


def readings(levels):
    """The run's readings from its levels (the rule that uses them is declared in the raw README)."""
    good = [L for L in levels if L.get("boundary")]
    if not good:
        return dict(boundary=False)
    last = good[-1]["boundary"]
    x_c = 0.5 * (last["x_esc"] + last["x_non"])
    seq = [L["boundary"] for L in good]
    fit = logfit(good, x_c, dmin=10 * (last["x_non"] - last["x_esc"]))
    return dict(boundary=True, x_c=x_c, gap=last["x_non"] - last["x_esc"], depth=len(good) - 1,
                rmin_seq=[s["esc_rmin"] for s in seq], xpmin_seq=[s["esc_xpmin"] for s in seq], rend_seq=[s["esc_rend"] for s in seq],
                T_seq=[s["T_non"] if s["non_class"] == CRASH else None for s in seq], cls_seq=[s["non_class"] for s in seq], fit=fit)


RULE = dict(b_H=0.02, b_E=0.005, keep=0.5, nfit=10, span=5.0, T_flat=0.05)


def classify(rd, rule=RULE):
    """H (a horizon remains), E (the rays at the boundary see r -> small in finite x+: no horizon) or U, by the rule declared in the raw
    README: H if the deepest level's first non-ESC ray is TRAP (alive and trapped at XP), or if the log fit over >= nfit CRASH rays spanning
    >= span in -ln d has b >= b_H and its near half keeps b_near >= b_H and >= keep b_far (a log divergence, not a slowing approach);
    E if b_near <= b_E and the last three levels' T agree within T_flat; U otherwise."""
    if not rd.get("boundary"):
        return "U", "no boundary"
    if rd["cls_seq"][-1] == TRAP:
        return "H", "deepest first non-ESC ray alive and trapped at XP"
    f = rd["fit"]
    ok_fit = f.get("n", 0) >= rule["nfit"] and f["lnd"][1] - f["lnd"][0] >= rule["span"]
    if ok_fit and f["b"] >= rule["b_H"] and f["b_near"] >= rule["b_H"] and f["b_near"] >= rule["keep"] * f["b_far"]:
        return "H", f"b = {f['b']:.4f} (far {f['b_far']:.4f}, near {f['b_near']:.4f}) over {f['n']} rays"
    T3 = [t for t in rd["T_seq"][-3:] if t is not None]
    if ok_fit and f["b_near"] <= rule["b_E"] and len(T3) == 3 and max(T3) - min(T3) <= rule["T_flat"]:
        return "E", f"b_near = {f['b_near']:.4f} <= {rule['b_E']}, last T {T3}"
    return "U", f"b = {f.get('b', float('nan')):.4f} (far {f.get('b_far', float('nan')):.4f}, near {f.get('b_near', float('nan')):.4f}), n {f.get('n')}, T {rd['T_seq'][-3:]}"


def g_data(o, Np, Nm, h):
    import threshold as th
    import throat_locus as tl
    hk = int(o.get("hk", 1))
    ps = tl.pstar_raw40(4, "G", hk)[0]
    A = ps * (1.0 - float(o.get("dA", 0.05)))
    pu = th.CRIT["pulse"]
    C, eps3 = float(o.get("C", 0.0)), float(o.get("eps3", -1.0))
    pulses = [dict(field=0, ray="+", A=A, xc=pu["xc"], w=pu["w"]), dict(field=1, ray="+", A=float(o.get("B", 0.3)), xc=pu["xc"], w=pu["w"])]
    if C != 0.0:
        pulses.append(dict(field=2, ray="+", A=C, xc=float(o.get("xc3", 5.5)), w=float(o.get("w3", 0.4))))
    eps = (-1.0, 1.0, eps3)
    d = dn.ellis_rays(2, max(Np, Nm) + 3, h, pulses=pulses, symmetric=False, eps=eps)
    return d, eps, dict(hk=hk, pstar=ps, A=A, C=C, eps3=eps3, B=float(o.get("B", 0.3)), dA=float(o.get("dA", 0.05)),
                        xc3=float(o.get("xc3", 5.5)), w3=float(o.get("w3", 0.4)))


def ray_energy(M, Sp, xc3, w3):
    """Misner-Sharp M along the initial ray x- = 0 from the first two rows of the march (r_- one-sided, second order) and its jump
    across the third pulse, M(xc3 + 3 w3) - M(xc3 - 3 w3). The pulse's energy is this jump less the C = 0 run's at the same h and w3."""
    rows = [np.ascontiguousarray(Sp.copy())]
    old, dold = rows[0].copy(), np.zeros(M.Np + 1, np.uint8)
    for j in (1, 2):
        new, dnew = np.empty_like(old), np.zeros_like(dold)
        new[:, 0] = M.left(j * M.hp)
        sm.row_step2(old, new, dold, dnew, M.hp, M.hp, M.par, M.eps, M.rcut, 1e300)
        rows.append(new.copy())
        old, dold = new, dnew
    r0, r1, r2 = rows[0][0], rows[1][0], rows[2][0]
    rm = (-3 * r0 + 4 * r1 - r2) / (2 * M.hp)
    rp = np.gradient(r0, M.hp, edge_order=2)
    Mr = 0.5 * r0 * (1 + 2 * np.exp(rows[0][1]) * rp * rm)
    i_lo, i_hi = int(round((xc3 - 3 * w3) / M.hp)), int(round((xc3 + 3 * w3) / M.hp))
    return float(Mr[i_hi] - Mr[i_lo]), float(Mr[i_lo])


def cmd_energy(o):
    """The jump of M across the third pulse on the initial ray, for --C and --w3 at --h, less the C = 0 jump: the pulse's energy E."""
    h = float(o.get("h", 0.0003125))
    XP = float(o.get("XP", 14.0))
    Np = int(round(XP / h))
    out = {}
    for C in (0.0, float(o["C"])):
        oo = dict(o, C=str(C))
        d, eps, meta = g_data(oo, Np, 8, h)
        M = March(2, eps, h, Np, cubic_left(d.Sm, h), 0.02)
        out[C] = ray_energy(M, d.Sp[:, :Np + 1], meta["xc3"], meta["w3"])
    E = out[float(o["C"])][0] - out[0.0][0]
    print(f"energy C {float(o['C']):g} eps3 {float(o.get('eps3', -1)):+g} w3 {float(o.get('w3', 0.4)):g} h {h:g}: jump {out[float(o['C'])][0]:+.6f}, "
          f"C = 0 jump {out[0.0][0]:+.6f}, E = {E:+.6f}")
    return 0


def cmd_run(o):
    h = float(o.get("h", 0.000625))
    XP, YM = float(o.get("XP", 14.0)), float(o.get("YM", 3.0))
    R, levels, rcut = int(o.get("R", 16)), int(o.get("levels", 6)), float(o.get("rcut", 0.02))
    Np, Nm = int(round(XP / h)), int(round(YM / h))
    t0 = time.time()
    d, eps, meta = g_data(o, Np, Nm, h)
    M = March(2, eps, h, Np, cubic_left(d.Sm, h), rcut)
    print(f"run C {meta['C']:g} eps3 {meta['eps3']:+g} h {h:g} XP {XP:g} rcut {rcut:g} R {R} levels {levels} w3 {meta['w3']:g}", flush=True)
    jump, m_lo = ray_energy(M, d.Sp[:, :Np + 1], meta["xc3"], meta["w3"])
    lev = zoom(M, d.Sp[:, :Np + 1], YM, R, levels)
    rd = readings(lev)
    rd["class"], rd["why"] = classify(rd)
    dump = None
    if "dump" in o and lev[-1].get("_row") is not None:          # #516: r and r_+ along the deepest last ESC ray, x+ in [XLO, XHI]
        xlo, xhi = (float(v) for v in o["dump"].split(","))
        row = lev[-1]["_row"]
        i0, i1 = int(round(xlo / h)), min(Np, int(round(xhi / h)))
        rr = row[0]
        rp = np.gradient(rr, h, edge_order=2)
        dump = dict(x_esc=lev[-1]["boundary"]["x_esc"], xp0=i0 * h, dxp=h, r=[float(v) for v in rr[i0:i1 + 1]], rp=[float(v) for v in rp[i0:i1 + 1]],
                    f=[float(v) for v in row[1][i0:i1 + 1]])
    for L in lev:
        L.pop("_row", None)
    rec = dict(meta, h=h, XP=XP, YM=YM, R=R, levels_n=levels, rcut=rcut, secs=time.time() - t0, readings=rd, ray_jump=jump, ray_M_before=m_lo, dump=dump,
               level0_rays=lev[0]["rays"][::max(1, int(round(0.005 / h)))], levels=[dict(L, rays=L["rays"] if L["level"] else []) for L in lev])
    json.dump(rec, open(o["out"], "w"), indent=0, default=float)
    f = rd.get("fit", {})
    print(f"  class {rd['class']} ({rd['why']}); x_c {rd.get('x_c', float('nan')):.13f}; ESC rmin {rd.get('rmin_seq', [None])[-1]}; T {rd.get('T_seq')}; b {f.get('b', float('nan')):.4f} "
          f"(n {f.get('n')}, rms {f.get('rms', float('nan')):.2e}); {rec['secs']:.0f} s", flush=True)
    return 0


def planted_run(h, lam=0.6, kp=2.0, xh=2.0, xs=3.0, XP=10.0, YM=2.6, R=16, levels=5, rcut=0.05):
    """Exact Schwarzschild (settled_mass.schw_exact: horizon x- = xh, radius lam, b = 1/kp) through March and zoom; its readings."""
    Np = int(round(XP / h))
    xp = np.arange(Np + 1) * h
    Sp = np.zeros((2, Np + 1))
    Sp[0], Sp[1] = sm.schw_exact(lam, kp, xh, xp, 0.0 * xp, xs)
    def left(x):
        r, f = sm.schw_exact(lam, kp, xh, 0.0, x, xs)
        return np.array([float(r), float(f)])
    M = March(2, [], h, Np, left, rcut)
    return readings(zoom(M, Sp, YM, R, levels, log=lambda *a, **k: None))


def cmd_planted(o):
    """PL1 to PL3 (revised 2026-12-01 before any run of record: PL1 was first a fixed bar of 2e-5 at h = 0.005 and failed at -2.72e-5,
    because the discrete horizon is offset at first order in h; it is now a convergence check over two h)."""
    global MUT
    MUT = o.get("mutate")
    lam, kp, xh = 0.6, 2.0, 2.0
    rds = {h: planted_run(h) for h in (0.005, 0.0025)}
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  {cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    if not all(r.get("boundary") for r in rds.values()):
        check("PL0", "a boundary is found", False, "none")
        return 1
    rd = rds[0.0025]
    f = rd["fit"]
    e1, e2 = rds[0.005]["x_c"] - xh, rd["x_c"] - xh
    check("PL1", "the boundary converges to the exact horizon x- = xh at first order", abs(e2) <= 0.01 * 0.0025 and abs(e1 / e2) >= 1.6,
          f"x_c - xh = {e1:+.3e} (h 0.005), {e2:+.3e} (h 0.0025); ratio {e1 / e2:.2f} (bars: |.| <= 0.01 h, ratio >= 1.6)")
    check("PL2", "the escaping rays' min r tends to the horizon radius lam", abs(rd["rmin_seq"][-1] - lam) <= 2e-4,
          f"last ESC rmin {rd['rmin_seq'][-1]:.6f}, lam {lam} (bar 2e-4)")
    check("PL3", "T = a - b ln(x- - x_c) over the zoom levels with b = 1/kp", abs(f["b"] * kp - 1) <= 0.02,
          f"b {f['b']:.4f} vs 1/kp = {1 / kp:.4f} (bar 2 %), n {f['n']}, rms {f.get('rms', float('nan')):.2e}, -ln d in {f.get('lnd')}")
    syn_H = dict(boundary=True, cls_seq=[CRASH], T_seq=[6.0, 6.5, 7.0], fit=dict(b=0.15, b_far=0.15, b_near=0.15, n=40, lnd=[9.0, 22.0]))
    syn_E = dict(boundary=True, cls_seq=[CRASH], T_seq=[6.00, 6.01, 6.01], fit=dict(b=0.02, b_far=0.04, b_near=0.001, n=40, lnd=[9.0, 22.0]))
    cH, cE, cP = classify(syn_H)[0], classify(syn_E)[0], classify(rd)[0]
    if MUT == "cls_flip":
        cH, cE = cE, cH
    check("PL4", "the declared rule classifies a synthetic horizon H, a synthetic finite endpoint E, and planted Schwarzschild H",
          (cH, cE, cP) == ("H", "E", "H"), f"{cH}, {cE}, {cP}")
    print(f"planted: {'PASS' if ok else 'FAIL'}" + (f" (mutation {MUT})" if MUT else ""))
    return 0 if ok else 1


def cmd_analyze(o):
    """The checks declared in the raw README (I513-win) over runs/*.json; exits 1 when one fails. Mutation `rmin_scale`: the finer h's
    r_min scaled by 1.05 (CONV fails)."""
    import glob
    mutate = o.get("mutate")
    runs = []
    for fn in sorted(glob.glob(os.path.join(o["raw"], "runs", "*.json"))):
        r = json.load(open(fn))
        rd = readings(r["levels"])
        cls, why = classify(rd)
        runs.append(dict(C=r["C"], e=int(r["eps3"]), h=r["h"], rcut=r["rcut"], cls=cls, why=why, rd=rd, file=os.path.basename(fn)))
    hs = sorted({r["h"] for r in runs}, reverse=True)
    if mutate == "rmin_scale":
        for r in runs:
            if r["h"] == hs[1] and r["rd"].get("boundary"):
                r["rd"]["rmin_seq"][-1] *= 1.05
    key = {(r["C"], r["e"], r["h"], r["rcut"]): r for r in runs}
    rmin = lambda r: r["rd"]["rmin_seq"][-1] if r["rd"].get("boundary") else float("nan")
    print("  C      sign  h          rcut   class  r_min      x+ at r_min  b        b_far    b_near   T (last 3 levels)")
    for r in sorted(runs, key=lambda r: (r["e"], r["C"], -r["h"], -r["rcut"])):
        rd, f = r["rd"], r["rd"].get("fit", {})
        print(f"  {r['C']:<6g} {r['e']:+d}    {r['h']:<10g} {r['rcut']:<6g} {r['cls']:<6} {rmin(r):<10.6f} {rd.get('xpmin_seq', [float('nan')])[-1]:<12.4f} "
              f"{f.get('b', float('nan')):<8.4f} {f.get('b_far', float('nan')):<8.4f} {f.get('b_near', float('nan')):<8.4f} "
              f"{[None if t is None else round(t, 3) for t in rd.get('T_seq', [])[-3:]]}")
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    rc0 = 0.02
    ctl = [r for r in runs if r["C"] == 0 and r["rcut"] == rc0]
    check("CTL", "C = 0 is H at every h with r_min >= 0.9", ctl and all(r["cls"] == "H" and rmin(r) >= 0.9 for r in ctl),
          ", ".join(f"h {r['h']:g}: {r['cls']} {rmin(r):.4f}" for r in ctl))
    nrm = [r for r in runs if r["e"] == 1 and r["C"] > 0 and r["rcut"] == rc0]
    base = {r["h"]: rmin(r) for r in ctl}
    check("NRM", "each normal control is H with r_min >= r_min(C = 0) - 0.01",
          nrm and all(r["cls"] == "H" and rmin(r) >= base.get(r["h"], 9) - 0.01 for r in nrm),
          ", ".join(f"C {r['C']:g} h {r['h']:g}: {r['cls']} {rmin(r):.4f}" for r in nrm))
    bad = []
    for r in runs:
        if r["rcut"] != rc0 or r["h"] == hs[0]:
            continue
        q = key.get((r["C"], r["e"], hs[hs.index(r["h"]) - 1], rc0))
        if q is None:
            continue
        if q["cls"] != r["cls"] or (r["cls"] == "H" and abs(rmin(r) / rmin(q) - 1) > 0.02):
            bad.append(f"C {r['C']:g} {r['e']:+d} h {q['h']:g}->{r['h']:g}: {q['cls']}->{r['cls']}, r_min {rmin(q):.5f}->{rmin(r):.5f}")
    check("CONV", "class equal and r_min within 2 % between consecutive h", not bad, "; ".join(bad) if bad else "all pairs agree")
    bad = []
    for r in runs:
        if r["rcut"] == rc0:
            continue
        q = key.get((r["C"], r["e"], r["h"], rc0))
        if q is None or q["cls"] != r["cls"] or (r["cls"] == "H" and abs(rmin(r) / rmin(q) - 1) > 0.02):
            bad.append(f"C {r['C']:g} {r['e']:+d} h {r['h']:g}: rcut {rc0} {None if q is None else q['cls']} -> {r['rcut']:g} {r['cls']}")
    check("RCUT", "class equal and r_min within 2 % at rcut 0.01", not bad, "; ".join(bad) if bad else "all agree")
    hb = hs[1] if len(hs) > 1 else hs[0]                          # the finest h that carries the whole scan
    ph = sorted([r for r in runs if r["e"] == -1 and r["C"] > 0 and r["rcut"] == rc0 and r["h"] == hb], key=lambda r: r["C"])
    E = [r["C"] for r in ph if r["cls"] == "E"]
    H = [r["C"] for r in ph if r["cls"] == "H"]
    if "raw508" in o:                                             # reported, not gated: the energy budget against #508's runs (h = 0.0025)
        b0 = json.load(open(os.path.join(o["raw508"], "runs", "hk3_C0.json")))
        m0 = [rmin(r) for r in runs if r["C"] == 0 and r["h"] == hb and r["rcut"] == rc0][0] / 2
        print(f"BUDGET (reported): #508 at h 0.0025: M_AH before the pulse {b0['M_before']:.4f}; C = 0 here: r_min/2 = {m0:.4f}; r_min at h {hb:g}")
        print("  C      E (#508)    r_min     r_min/2   M_before - 0.97|E|   r_min(0)/2 - 0.97|E|")
        for r in ph:
            fn = os.path.join(o["raw508"], "runs", f"hk3_C{r['C']:g}_e-1.json")
            if os.path.exists(fn):
                En = json.load(open(fn))["dM_ray"] - b0["dM_ray"]
                print(f"  {r['C']:<6g} {En:+.4f}     {rmin(r):.5f}   {rmin(r) / 2:.5f}   {b0['M_before'] - 0.97 * abs(En):+.5f}             {m0 - 0.97 * abs(En):+.5f}")
    print(f"BRACKET (reported): at h {hb:g}, phantom H at C = {H}; E at C = {E}; U at C = {[r['C'] for r in ph if r['cls'] == 'U']}")
    print(f"analyze: {'PASS' if ok else 'FAIL'}" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


TARGET515 = {-1: (-0.3, -0.6, -1.2, -2.4), 1: (0.6,)}
CUTS515 = (0.02, 0.01, 0.005)


def final_class(cls02, rms, cuts=CUTS515):
    """The class from the first cut's class and the least r at each cut (None where not run). H as #513. Otherwise: E (no horizon seen
    from outside) if the least r sits at the cut each time (rcut <= r_min <= 1.5 rcut); S (a horizon too small for the log slope:
    b < 0.02) if r_min at the two smallest cuts agree within 5 % and r_min >= twice the smallest cut; U otherwise. With #515's cuts
    (0.02, 0.01, 0.005) the S floor is 0.01."""
    if cls02 == "H":
        return "H"
    if any(v is None or not math.isfinite(v) for v in rms):
        return "U"
    if all(c <= v <= 1.5 * c for c, v in zip(cuts, rms)):
        return "E"
    if abs(rms[-1] / rms[-2] - 1) <= 0.05 and rms[-1] >= 2 * cuts[-1]:
        return "S"
    return "U"


def cmd_analyze515(o):
    """The checks declared in the raw README I515-win (pulse width w3 = 0.2, 0.1, 0.05) over runs/*.json; exits 1 when one fails.
    E per run = its ray_jump less the C = 0 run's at the same w3 and h. Mutation `rmin_scale` (the finer h's r_min x 1.05: CONV fails)."""
    import glob
    mutate = o.get("mutate")
    cuts = tuple(float(v) for v in o["cuts"].split(",")) if "cuts" in o else CUTS515
    targets = {-1: tuple(float(v) for v in o["targets"].split(",")), 1: (0.6,)} if "targets" in o else TARGET515
    runs = []
    for fn in sorted(glob.glob(os.path.join(o["raw"], "runs", "*.json"))):
        r = json.load(open(fn))
        if "width" in o and abs(r["w3"] - float(o["width"])) > 1e-12:
            continue
        rd = readings(r["levels"])
        cls, why = classify(rd)
        runs.append(dict(w=r["w3"], C=r["C"], e=int(r["eps3"]), h=r["h"], rcut=r["rcut"], jump=r["ray_jump"], cls=cls, why=why, rd=rd))
    key = {(r["w"], r["C"], r["e"], r["h"], r["rcut"]): r for r in runs}
    hs_w = {w: sorted({r["h"] for r in runs if r["w"] == w}, reverse=True) for w in {r["w"] for r in runs}}
    if mutate == "rmin_scale":
        for r in runs:
            if r["h"] == hs_w[r["w"]][-1] and r["rd"].get("boundary"):
                r["rd"]["rmin_seq"][-1] *= 1.05
    for r in runs:
        z = key.get((r["w"], 0.0, -1, r["h"], 0.02))
        r["E"] = r["jump"] - z["jump"] if z else float("nan")
    rmin = lambda r: r["rd"]["rmin_seq"][-1] if r["rd"].get("boundary") else float("nan")
    print("  w3     C      sign  E         h           rcut   class  r_min      x+ at r_min  b        b_near   T (last 3 levels)")
    for r in sorted(runs, key=lambda r: (-r["w"], r["e"], r["C"], -r["h"], -r["rcut"])):
        rd, f = r["rd"], r["rd"].get("fit", {})
        print(f"  {r['w']:<6g} {r['C']:<6g} {r['e']:+d}    {r['E']:+.4f}   {r['h']:<11g} {r['rcut']:<6g} {r['cls']:<6} {rmin(r):<10.6f} "
              f"{rd.get('xpmin_seq', [float('nan')])[-1]:<12.4f} {f.get('b', float('nan')):<8.4f} {f.get('b_near', float('nan')):<8.4f} "
              f"{[None if t is None else round(t, 3) for t in rd.get('T_seq', [])[-3:]]}")
    ok = True

    def check(cid, text, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"{cid} {'PASS' if cond else 'FAIL'}: {text}: {detail}")
    rc0 = cuts[0]
    ctl = [r for r in runs if r["C"] == 0 and r["rcut"] == rc0]
    check("CTL", "C = 0 is H at every (w3, h) with r_min >= 0.9", ctl and all(r["cls"] == "H" and rmin(r) >= 0.9 for r in ctl),
          ", ".join(f"w3 {r['w']:g} h {r['h']:g}: {r['cls']} {rmin(r):.4f}" for r in ctl))
    nrm = [r for r in runs if r["e"] == 1 and r["rcut"] == rc0]
    check("NRM", "each normal control is H with r_min >= r_min(C = 0) - 0.01",
          nrm and all(r["cls"] == "H" and rmin(r) >= rmin(key[(r["w"], 0.0, -1, r["h"], rc0)]) - 0.01 for r in nrm),
          ", ".join(f"w3 {r['w']:g} h {r['h']:g}: {r['cls']} {rmin(r):.4f}" for r in nrm))
    bad = []
    for r in runs:
        if r["C"] == 0:
            continue
        t = min(targets[r["e"]], key=lambda v: abs(v - r["E"]))
        if not abs(r["E"] / t - 1) <= 0.10:
            bad.append(f"w3 {r['w']:g} C {r['C']:g} h {r['h']:g}: E {r['E']:+.4f} vs {t:+g}")
    check("ENERGY", f"each pulse's measured E within 10 % of its target {targets[-1]}, normal +0.6", not bad, "; ".join(bad) if bad else "all")
    bad = []
    for r in runs:
        hs = hs_w[r["w"]]
        if r["rcut"] != rc0 or r["h"] != hs[-1] or len(hs) < 2:
            continue
        q = key.get((r["w"], r["C"], r["e"], hs[-2], rc0))
        if q is None:
            bad.append(f"w3 {r['w']:g} C {r['C']:g}: no h {hs[-2]:g} run")
        elif q["cls"] != r["cls"] or (r["cls"] == "H" and abs(rmin(r) / rmin(q) - 1) > 0.02):
            bad.append(f"w3 {r['w']:g} C {r['C']:g} {r['e']:+d}: {q['cls']}->{r['cls']}, r_min {rmin(q):.5f}->{rmin(r):.5f}")
    check("CONV", "class equal at the two h, and r_min within 2 % where H", not bad, "; ".join(bad) if bad else "all pairs agree")
    badH, track = [], []
    for r in runs:
        if r["rcut"] == rc0:
            continue
        q = key.get((r["w"], r["C"], r["e"], r["h"], rc0))
        if q is None:
            badH.append(f"w3 {r['w']:g} C {r['C']:g} rcut {r['rcut']:g}: no rcut {rc0} run")
            continue
        if q["cls"] == "H":
            if r["cls"] != "H" or abs(rmin(r) / rmin(q) - 1) > 0.02:
                badH.append(f"w3 {r['w']:g} C {r['C']:g} rcut {r['rcut']:g}: H -> {r['cls']}, r_min {rmin(q):.5f} -> {rmin(r):.5f}")
        else:
            track.append((r, q))
    check("RCUT-H", "where rcut 0.02 reads H, rcut 0.01 and 0.005 read H with r_min within 2 %", not badH, "; ".join(badH) if badH else "all agree")
    for r, q in sorted(track, key=lambda t: (-t[0]["w"], t[0]["C"], -t[0]["rcut"])):
        ratio = rmin(r) / rmin(q)
        print(f"TRACK (reported): w3 {r['w']:g} C {r['C']:g} E {r['E']:+.3f}: rcut {rc0} {q['cls']} r_min {rmin(q):.5f}; rcut {r['rcut']:g} "
              f"{r['cls']} r_min {rmin(r):.5f}, ratio {ratio:.3f} ({'follows the cut' if ratio <= 0.75 else 'does not follow the cut'})")
    for w in sorted(hs_w, reverse=True):
        hb = hs_w[w][-1]
        ph = sorted([r for r in runs if r["w"] == w and r["e"] == -1 and r["C"] > 0 and r["rcut"] == rc0 and r["h"] == hb], key=lambda r: r["E"], reverse=True)
        parts = []
        for r in ph:
            rms = [rmin(key[(w, r["C"], -1, hb, c)]) if (w, r["C"], -1, hb, c) in key else None for c in cuts]
            parts.append(f"E {r['E']:+.3f} {final_class(r['cls'], rms, cuts)} (r_min {', '.join('-' if v is None else f'{v:.4f}' for v in rms)})")
        print(f"CLASS (reported): w3 {w:g}, h {hb:g}: " + "; ".join(parts))
    syn = [final_class("E", [0.0201, 0.0102, 0.0051]), final_class("E", [0.0200, 0.0193, 0.0192]), final_class("U", [0.03, 0.02, 0.008]),
           final_class("H", [None, None, None])]
    if "pred" in o:                                               # a declared prediction: --pred=W3,E,LO,HI (final class S, floor in [LO, HI])
        pw, pe, lo, hi = (float(v) for v in o["pred"].split(","))
        hb = hs_w.get(pw, [None])[-1]
        cand = [r for r in runs if r["w"] == pw and r["e"] == -1 and r["rcut"] == rc0 and r["h"] == hb and abs(r["E"] / pe - 1) <= 0.1]
        if not cand:
            check("PRED", f"w3 {pw:g}, E {pe:g}: final class S with r_min in [{lo:g}, {hi:g}]", False, "no such run")
        else:
            r = cand[0]
            rms = [rmin(key[(pw, r["C"], -1, hb, c)]) if (pw, r["C"], -1, hb, c) in key else None for c in cuts]
            fc = final_class(r["cls"], rms, cuts)
            check("PRED", f"w3 {pw:g}, E {pe:g}: final class S with r_min in [{lo:g}, {hi:g}]",
                  fc == "S" and rms[-1] is not None and lo <= rms[-1] <= hi, f"class {fc}, r_min {rms}")
    syn.append(final_class("U", [0.0101, 0.0051, 0.0026, 0.0013], (0.01, 0.005, 0.0025, 0.00125)))
    syn.append(final_class("U", [0.0101, 0.0062, 0.0061, 0.0061], (0.01, 0.005, 0.0025, 0.00125)))
    check("RULE", "the final rule reads synthetic E, S, U, H, and with four cuts E and S", syn == ["E", "S", "U", "H", "E", "S"], f"{syn}")
    print(f"analyze515: {'PASS' if ok else 'FAIL'}" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    o = opts(sys.argv[2:])
    return {"run": cmd_run, "planted": cmd_planted, "analyze": cmd_analyze, "energy": cmd_energy, "analyze515": cmd_analyze515}[sys.argv[1]](o)


if __name__ == "__main__":
    sys.exit(main())
