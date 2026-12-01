#!/usr/bin/env python3
"""#508: a phantom scalar pulse sent into a black hole, and the apparent horizon's mass (coordinator's driver).

    python3 bh_phantom_pulse.py run --hk=K [--h=H] --dA=0.05 --C=0.05 --eps3=-1 [--B=0.1] [--fcut=25] [--xc3=12] [--w3=1] [--X=30] --out=FILE.json [--mutate=NAME]
    python3 bh_phantom_pulse.py analyze --raw=DIR [--mutate=NAME]
    python3 bh_phantom_pulse.py run ... --cols         (#513: also store per x+ column the trapped count, the r minimum and the excision edge)

The black hole: family G of #40 at D = 4 (ghost pulse A on field 0, normal pulse B = 0.1 on field 1, both at x+ = 3 on the '+' ray), with
A = p*_h (1 - dA) on the collapse side of #40's threshold (its bisection's lo), so the throat collapses early. A third field (eps3 = -1: a ghost, the phantom pulse; +1: a normal
field, the control) carries a Gaussian pulse of amplitude C at x+ = xc3 on the same ray, which falls in after the hole has formed.
dn.evolve stores the X x X grid. The reader follows the apparent horizon down each x+ column as #41's `track` defines it (the zero of
r_+ from + to - along x-, with r_- < -1e-2) and records r_AH(x+), M_AH = r_AH / 2, and the Misner-Sharp mass M(x+) on the initial ray
(dn.mass_nodes), whose jump across the third pulse is the pulse's energy dM_pulse.

Readings per run (the analysis's checks are in the raw README, declared before the runs):
  M_before   median of M_AH over x+ in [xc3 - 4 w3, xc3 - 2 w3]   (the hole before the pulse arrives)
  M_after    median of M_AH over the last 2 units of x+ with a horizon
  dM_AH      M_after - M_before
  dM_ray     M(xc3 + 3 w3) - M(xc3 - 3 w3) on the initial ray; the static wormhole's field changes it too, so the pulse's energy is
             dM_ray(C) - dM_ray(C = 0) at the same h (the analysis subtracts the C = 0 run)
  nolost     the x+ columns after the pulse where no horizon is found (a horizon that disappears)
Mutations: run `no_third` (C set to 0, so E = 0 and PL cannot pass), `eps_flip` (the third field's sign reversed in the data); analyze
`no_base` (M_AH(C) read without subtracting the C = 0 run: the base's own drift, about -0.07, makes PL fail).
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
import threshold as th                                    # noqa: E402
import throat_locus as tl                                 # noqa: E402
sys.argv = sys_argv

TOL = 1e-2


def opts(argv):
    return dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in argv)


def horizon(res):
    """r_AH per x+ column: the first zero of r_+ (+ to -) along x- with r_- < -TOL, linearly interpolated; NaN where none."""
    r = res.G[0]
    h = res.d.h
    dead = res.dead.astype(bool)
    rp = np.gradient(r, h, axis=0, edge_order=2)
    rm = np.gradient(r, h, axis=1, edge_order=2)
    N = r.shape[0] - 1
    out = np.full(N + 1, np.nan)
    for i in range(1, N + 1):
        ok = ~dead[i] & ~dead[i - 1]
        a, b = rp[i, :-1], rp[i, 1:]
        idx = np.where(ok[:-1] & ok[1:] & (a > 0) & (b <= 0) & (rm[i, 1:] < -TOL))[0]
        if len(idx):
            j = idx[0]
            t = a[j] / (a[j] - b[j])
            out[i] = r[i, j] + t * (r[i, j + 1] - r[i, j])
    return out


def columns(res, every):
    """Per x+ column (every `every` columns): the number of trapped live cells (r_+ < -TOL and r_- < -TOL), the minimum of r over the
    column's live cells and its x-, r_- just past an interior minimum (> 0 there: an untrapped throat), r_+ at the minimum, the number of
    live cells, and the first dead x- (excision: r < rcut or e^-f > fcut)."""
    r = res.G[0]
    h = res.d.h
    dead = res.dead.astype(bool)
    rp = np.gradient(r, h, axis=0, edge_order=2)
    rm = np.gradient(r, h, axis=1, edge_order=2)
    out = []
    for i in range(0, r.shape[0], every):
        al = ~dead[i]
        if not al.any():
            out.append(dict(i=i, live=0))
            continue
        tr = int(np.sum(al & (rp[i] < -TOL) & (rm[i] < -TOL)))
        jj = np.where(al)[0]
        k = jj[np.argmin(r[i, jj])]
        interior = bool(0 < k < jj[-1])
        out.append(dict(i=i, live=int(al.sum()), trapped=tr, rmin=float(r[i, k]), xm_min=float(k * h), interior_min=interior,
                        rm_after_min=float(rm[i, min(k + 1, r.shape[1] - 1)]) if interior else None,
                        rp_at_min=float(rp[i, k]), first_dead_xm=float(np.argmax(dead[i]) * h) if dead[i].any() else None))
    return out


def cmd_run(o):
    hk = int(o["hk"])
    h = float(o["h"]) if "h" in o else th.CRIT["H"][2][hk]      # --h: a finer h than #40's, with hk's p*_h (dA keeps A well inside collapse)
    X = float(o.get("X", 30.0))
    N = int(round(X / h))
    ps = tl.pstar_raw40(4, "G", min(hk, 2))[0]
    A = ps * (1.0 - float(o.get("dA", 0.05)))          # below p*_h: the collapse side of #40's bisection (lo)
    mut = o.get("mutate")
    C = 0.0 if mut == "no_third" else float(o["C"])
    eps3 = float(o.get("eps3", -1.0)) * (-1.0 if mut == "eps_flip" else 1.0)
    xc3, w3 = float(o.get("xc3", 12.0)), float(o.get("w3", 1.0))
    pu = th.CRIT["pulse"]
    pulses = [dict(field=0, ray="+", A=A, xc=pu["xc"], w=pu["w"]), dict(field=1, ray="+", A=float(o.get("B", th.CRIT["G_B"])), xc=pu["xc"], w=pu["w"])]
    if C != 0.0:
        pulses.append(dict(field=2, ray="+", A=C, xc=xc3, w=w3))
    t0 = time.time()
    d = dn.ellis_rays(2, N, h, pulses=pulses, symmetric=False, eps=(-1.0, 1.0, eps3))
    res = dn.evolve(d, store=True, stop=False, tol=th.CRIT["trap_tol"], rexp=th.CRIT["rexp"], rcut=th.CRIT["rcut"], fcut=float(o.get("fcut", th.CRIT["fcut"])))
    rah = horizon(res)
    M0 = dn.mass_nodes(res)[:, 0]
    xp = np.arange(N + 1) * h
    sel_b = (xp >= xc3 - 4 * w3) & (xp <= xc3 - 2 * w3) & np.isfinite(rah)
    have = np.where(np.isfinite(rah))[0]
    last = xp[have[-1]] if len(have) else float("nan")
    sel_a = (xp >= last - 2.0) & np.isfinite(rah)
    Mb = float(np.median(rah[sel_b]) / 2) if sel_b.any() else float("nan")
    Ma = float(np.median(rah[sel_a]) / 2) if sel_a.any() else float("nan")
    i_lo, i_hi = int(round((xc3 - 3 * w3) / h)), int(round((xc3 + 3 * w3) / h))
    dMp = float(M0[i_hi] - M0[i_lo])
    after = xp > xc3 + 3 * w3
    first_ah = xp[have[0]] if len(have) else float("nan")
    lost = int(np.sum(after & (xp > first_ah) & ~np.isfinite(rah)))
    rec = dict(hk=hk, h=h, X=X, N=N, pstar=ps, A=A, B=float(o.get("B", th.CRIT["G_B"])), fcut=float(o.get("fcut", th.CRIT["fcut"])), dA=float(o.get("dA", 0.05)), C=C, eps3=eps3, xc3=xc3, w3=w3, mutation=mut,
               events={k: list(map(float, v)) if hasattr(v, "__len__") else v for k, v in res.events.items()},
               first_ah_xp=float(first_ah), last_ah_xp=float(last), M_before=Mb, M_after=Ma, dM_AH=Ma - Mb, dM_ray=dMp, lost_cols=lost,
               M_ray_end=float(M0[-1]), secs=time.time() - t0,
               rah_xp=[float(x) for x in xp[::max(1, int(round(0.1 / h)))]], rah=[None if not math.isfinite(v) else float(v) for v in rah[::max(1, int(round(0.1 / h)))]],
               cols=columns(res, max(1, int(round(0.1 / h)))) if "cols" in o else None)
    json.dump(rec, open(o["out"], "w"), indent=1)
    print(f"run hk {hk} h {h:g} dA {rec['dA']:g} C {C:g} eps3 {eps3:+g}: first AH x+ {first_ah:.2f}, last {last:.2f}; M_before {Mb:.6f} "
          f"M_after {Ma:.6f} dM_AH {Ma - Mb:+.6f}; dM_ray {dMp:+.6f}; lost cols {lost}; {rec['secs']:.0f} s", flush=True)
    return 0


XREAD = (6.5, 7.0, 7.5)       # the x+ at which each run is compared with its C = 0 run (after the pulse, before the horizon is lost)


def m_at(rec, x):
    m = {round(a, 2): b for a, b in zip(rec["rah_xp"], rec["rah"])}
    v = m.get(round(x, 2))
    return None if v is None else v / 2.0


def cmd_analyze(o):
    """Each run against the C = 0 run of the same (h, dA, B, fcut, xc3, w3): dM = M_AH(C) - M_AH(0) at XREAD, the pulse energy
    E = dM_ray(C) - dM_ray(0), the absorbed share dM / E, and the antisymmetry of the eps3 = -1 and +1 runs at equal C.
    Checks as declared in the raw README (PL, AS, CONV); this prints the table and exits 1 when one fails."""
    import glob
    raw = o["raw"]
    mut = o.get("mutate")
    recs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(raw, "runs", "*.json")))]
    key = lambda r: (r["hk"], r["dA"], r["B"], r["fcut"], r["xc3"], r["w3"])
    base = {key(r): r for r in recs if r["C"] == 0.0}
    rows = {}
    for r in recs:
        if r["C"] == 0.0 or key(r) not in base:
            continue
        b = base[key(r)]
        E = r["dM_ray"] - b["dM_ray"]
        bm = (lambda x: 0.0) if mut == "no_base" else (lambda x: m_at(b, x))       # no_base: M_AH(C) read without the C = 0 run
        dm = [None if (m_at(r, x) is None or bm(x) is None) else m_at(r, x) - bm(x) for x in XREAD]
        eps3 = r["eps3"]
        rows[(r["hk"], r["C"], eps3)] = dict(h=r["h"], E=E, dm=dm, first=r["first_ah_xp"], last=r["last_ah_xp"], lost=r["lost_cols"])
    print("hk  h       C      eps3  E (pulse)    dM_AH - base at x+ " + ", ".join(f"{x:g}" for x in XREAD) + "    share at 7.0   last AH x+")
    for k in sorted(rows):
        v = rows[k]
        sh = v["dm"][1] / v["E"] if (v["dm"][1] is not None and v["E"]) else float("nan")
        print(f"{k[0]:<3d} {v['h']:<7g} {k[1]:<6g} {k[2]:+4.0f}  {v['E']:+.6f}   " + ", ".join("   n/a   " if d is None else f"{d:+.6f}" for d in v["dm"])
              + f"   {sh:.4f}        {v['last']:.2f}")
    bad = []
    fin = max(k[0] for k in rows)
    small = sorted({k[1] for k in rows if k[1] <= 0.03})
    for C in small:
        for e in (-1.0, 1.0):
            v = rows.get((fin, C, e))
            ok = v is not None and v["dm"][1] is not None and abs(v["dm"][1] / v["E"] - 1) <= 0.05
            print(f"[{'pass' if ok else 'FAIL'}] PL C {C:g} eps3 {e:+.0f} (h {v['h'] if v else '?'}): dM_AH / E at x+ 7.0 = " + (f"{v['dm'][1] / v['E']:.4f}" if ok or (v and v['dm'][1] is not None) else "n/a") + " (bar |share - 1| <= 0.05)")
            bad += [] if ok else [f"PL {C:g} {e:+.0f}"]
        a, b = rows.get((fin, C, -1.0)), rows.get((fin, C, 1.0))
        ok = a and b and a["dm"][1] is not None and b["dm"][1] is not None and abs(a["dm"][1] + b["dm"][1]) <= 0.05 * abs(b["E"])
        print(f"[{'pass' if ok else 'FAIL'}] AS C {C:g}: phantom + normal dM_AH at x+ 7.0 = " + (f"{a['dm'][1] + b['dm'][1]:+.2e}" if ok or (a and b) else "n/a") + f" (bar 5 % of |E|)")
        bad += [] if ok else [f"AS {C:g}"]
    hks = sorted({k[0] for k in rows})
    if len(hks) >= 2:
        for (C, e) in sorted({(k[1], k[2]) for k in rows}):
            f1, f2 = rows.get((hks[-1], C, e)), rows.get((hks[-2], C, e))
            if f1 and f2 and f1["dm"][1] is not None and f2["dm"][1] is not None:
                d = abs(f1["dm"][1] - f2["dm"][1])
                ok = d <= 0.01 * max(abs(f1["dm"][1]), 1e-12)
                print(f"[{'pass' if ok else 'FAIL'}] CONV C {C:g} eps3 {e:+.0f}: dM_AH at x+ 7.0, the two finest h differ by {d:.2e} ({d / abs(f1['dm'][1]):.2%}; bar 1 %)")
                bad += [] if ok else [f"CONV {C:g} {e:+.0f}"]
    print(f"\nfailed {bad}; mutation {mut}")
    return 1 if bad else 0


def main():
    o = opts(sys.argv[2:]) if len(sys.argv) > 1 else {}
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "run":
        sys.exit(cmd_run(o))
    if cmd == "analyze":
        sys.exit(cmd_analyze(o))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
