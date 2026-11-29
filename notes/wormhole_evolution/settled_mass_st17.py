#!/usr/bin/env python3
"""[ST17]'s own pulse through #246's chain at D = 5, 6 (#299).

    python3 settled_mass_st17.py calib [--h=0.01] [--mutate=NAME]         Delta E at x+ = 5 for every candidate convention, n = 3, 4
    python3 settled_mass_st17.py planted [--W1=0.8]                    #246's planted Tangherlini (PT1) through the chain at this box width
    python3 settled_mass_st17.py all --raw=ROOT                       calib, then every chain into ROOT/runs (skips finished ones)
    python3 settled_mass_st17.py analyze --raw=ROOT                   x-_H and E at x+ = 5 against [ST17], per convention
    python3 settled_mass_st17.py job --n=3 --c1=0.25 --h=0.01 --sx=SX --k=K [--W1=0.8] --out=DIR     the chain on [ST17]'s data (one convention)

[ST17] (arXiv:1706.02070) Table I: the static Ellis wormhole (a0 = 1) plus a pulse in the normal field's momentum on Sigma_+,
delta pi_+ = c1 exp(-c2 (x+ - c3)^2), pi_+ = r d_+ psi (their (2.22), (3.5)), c2 = 16, c3 = 0.7, c1 = 0.25 and 0.5; E_i, E_f at
x+ = 5, the injected Delta E, and x-_H where the theta_+ = 0 horizon turns null. Their coordinates and field normalization against
this code's are not fixed by the paper as read, so two scales are calibrated, as #41 calibrated [SH02]'s: x+_ST = sx x (x is this
code's ray coordinate) and psi_this = k psi_ST, which give d psi/dx = k sx c1 exp(-c2 (sx x - c3)^2) / r on the '+' ray. The ghost keeps
this code's static profile (dn.ellis_rays), and r is integrated with both fields by RK4, as dn does. `calib` reports Delta E =
c_D (M(x+ = 5) - M_static), c_D = (D - 2) V_(D-2) (the unit that makes [ST17]'s static throat E_f = 2 pi, pi^2; #246's CONV), from a
short evolution whose first row is the data. Mutations: k2 (k doubled: Delta E x 4), sx_off (sx x 1.1).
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
sys.argv = sys_argv

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
SQ2 = math.sqrt(2.0)
C2, C3 = 16.0, 0.7
ST17 = {3: {0.25: (0.15, 2.26), 0.5: (0.61, 1.66)}, 4: {0.25: (0.38, 1.92), 0.5: (1.50, 1.46)}}     # n: c1: (Delta E / a0, x-_H / a0)
CD = {3: 4.0 * math.pi, 4: 2.0 * math.pi ** 2}                                                      # (D - 2) V_(D-2)
SXS = (1.0, 1.0 / SQ2, SQ2)
KS = (1.0, SQ2, 1.0 / SQ2, 2.0, 0.5)


def st17_data(n, c1, h, N, sx, k):
    """Data with the static ghost on both rays and [ST17]'s normal pulse on '+': fields (ghost, normal), eps (-1, +1)."""
    if MUT == "k2":
        k = 2.0 * k
    if MUT == "sx_off":
        sx = 1.1 * sx
    d0 = dn.ellis_rays(n, N, h, pulses=[], eps=(-1.0, 1.0))           # the static wormhole, normal field 0
    sol, q = dn.ellis_dense(n, N * h / SQ2 + 1.0)

    def ghost_s(x):
        return q / sol(x / SQ2)[0] ** n / SQ2                         # dn's static ghost derivative on '+'

    def rhs(x, y):
        r, v, psi = y
        ps = k * sx * c1 * math.exp(-C2 * (sx * x - C3) ** 2) / r
        S = -ghost_s(x) ** 2 + ps ** 2
        return np.array([v, -(S / n) * r, ps])
    Sp = d0.Sp.copy()
    y = np.array([1.0, 0.0, 0.0])
    for i in range(N):
        x = i * h
        k1 = rhs(x, y)
        k2_ = rhs(x + 0.5 * h, y + 0.5 * h * k1)
        k3 = rhs(x + 0.5 * h, y + 0.5 * h * k2_)
        k4 = rhs(x + h, y + h * k3)
        y = y + h / 6.0 * (k1 + 2 * k2_ + 2 * k3 + k4)
        Sp[0, i + 1], Sp[3, i + 1] = y[0], y[2]
    return dn.Data(n, (-1.0, 1.0), N, h, Sp, d0.Sm, name="st17")


def delta_e(n, c1, h, sx, k, xplus=5.0):
    """c_D (M - M_static) at x+_ST = xplus on the first row (j = 0) of a short evolution."""
    xi = xplus / sx
    N = int(round((xi + 0.5) / h))
    out = []
    for amp in (c1, 0.0):
        res = dn.evolve(st17_data(n, amp, h, N, sx, k), stop=False)
        M = dn.mass_nodes(res)
        i = int(round(xi / h))
        out.append(float(M[i, 0]))
    return CD[n] * (out[0] - out[1])


def calib(h):
    print(f"settled_mass_st17.py calib: h {h:g}, numpy {np.__version__}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    print("  sx       k        n=3 c1=0.25  n=3 c1=0.5   n=4 c1=0.25  n=4 c1=0.5   worst |rel| against [ST17] (0.15, 0.61, 0.38, 1.50)")
    best = None
    rows = []
    for sx in SXS:
        for k in KS:
            v = [delta_e(n, c1, h, sx, k) for n in (3, 4) for c1 in (0.25, 0.5)]
            ref = [ST17[n][c1][0] for n in (3, 4) for c1 in (0.25, 0.5)]
            w = max(abs(a / b - 1) for a, b in zip(v, ref))
            rows.append(dict(sx=sx, k=k, dE=v, worst=w))
            print(f"  {sx:<8.4f} {k:<8.4f} " + "  ".join(f"{x:<11.4f}" for x in v) + f"  {w:.3f}", flush=True)
            if best is None or w < best[2]:
                best = (sx, k, w)
    print(f"\n  best: sx = {best[0]:.6f}, k = {best[1]:.6f}, worst relative difference {best[2]:.3f} (rule: used only if <= 0.05)")
    return rows, best


def job(n, c1, h, sx, k, out, W1=0.8):
    import resource
    sys_argv_, sys.argv = sys.argv, sys.argv[:1]
    import settled_mass as sm
    import settled_mass_d56 as d56
    sys.argv = sys_argv_
    os.makedirs(out, exist_ok=True)
    xH = ST17[n][c1][1] / sx
    Nc = d56.nc_of(h, W1)                              # level 1 is W1 wide in x-; #246's 2.4 does not fit [ST17]'s horizon near x- = 1 to 2
    Np = int(round((xH + 13.0) / h))
    nm0 = int(round((xH + 3.5 + Nc * h / 4) / h))
    N = max(Np, nm0)
    d = st17_data(n, c1, h, N, sx, k)
    c = d56.CRITD
    t0 = time.time()
    o = sm.chain(n, d.eps, h, d.Sp[:, :Np + 1], d.Sm, 0.0, 0.0, nm0, None, None, c["F1"], c["F1"] * 2.0 ** c["K"], Nc, tol=c["tol"], rcut=c["rcut"],
                 log=lambda m: print(m, flush=True))
    s = o["ser"]
    np.savez(os.path.join(out, "series.npz"), **s)
    summ = dict(n=n, D=n + 2, c1=c1, h=h, sx=sx, k=k, W1=W1, status=o["status"], Np=Np, nm0=nm0, Nc=Nc, cols=int(len(s["r"])),
                xp0=float(s["xp"][0]) if len(s["r"]) else None, xm_end=float(s["xm"][-1]) if len(s["r"]) else None,
                xH_ST17=ST17[n][c1][1], F_end=float(s["F"][-1]) if len(s["r"]) else None, M_start=float(s["M"][0]) if len(s["r"]) else None,
                M_end=float(s["M"][-1]) if len(s["r"]) else None, secs=round(time.time() - t0, 1),
                maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ), flush=True)


KFIT = {}                                                  # (sx, n) -> k, fitted to [ST17]'s two Delta E by `calib` (least squares in k^2)
HS = (0.01, 0.005, 0.0025)


def fit_k(calib_rows):
    out = {}
    for sx in SXS:
        r = [x for x in calib_rows if abs(x["sx"] - sx) < 1e-12 and abs(x["k"] - 1.0) < 1e-12][0]["dE"]
        for n, (a, b) in ((3, (r[0], r[1])), (4, (r[2], r[3]))):
            ref = ST17[n][0.25][0], ST17[n][0.5][0]
            out[(sx, n)] = math.sqrt((ref[0] * a + ref[1] * b) / (a * a + b * b))
    return out


def all_cmd(root):
    """calib, then every chain: three sx, n = 3, 4, c1 = 0.25, 0.5, h = 0.01, 0.005, 0.0025, each in root/runs/<tag>."""
    rows, _ = calib(0.01)
    json.dump(dict(rows=rows), open(os.path.join(root, "calib.json"), "w"), indent=1)
    kf = fit_k(rows)
    json.dump({f"{sx:.6f}_{n}": k for (sx, n), k in kf.items()}, open(os.path.join(root, "kfit.json"), "w"), indent=1)
    for h in HS:
        for sx in SXS:
            for n in (3, 4):
                for c1 in (0.25, 0.5):
                    tag = f"n{n}_c{c1:g}_sx{sx:.4f}_h{h:g}"
                    d = os.path.join(root, "runs", tag)
                    if os.path.exists(os.path.join(d, "summary.json")):
                        continue
                    try:
                        job(n, c1, h, sx, kf[(sx, n)], d)
                    except Exception as e:
                        os.makedirs(d, exist_ok=True)
                        json.dump(dict(error=repr(e)), open(os.path.join(d, "error.json"), "w"))
                        print(f"{tag}: {e!r}", flush=True)


def analyze_cmd(root):
    """x-_H (x sx, [ST17]'s units) against theirs, and E = c_D M at x+_ST = 5, at formation and settled, per convention."""
    print(f"settled_mass_st17.py analyze {root}: numpy {np.__version__}, {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print("  sx      n  c1    h       x-_H here  [ST17]  rel     E(x+=5)  E_form   E_settled  E_throat  status")
    best = {}
    for sx in SXS:
        ok_all = True
        for n in (3, 4):
            for c1 in (0.25, 0.5):
                for h in HS:
                    d = os.path.join(root, "runs", f"n{n}_c{c1:g}_sx{sx:.4f}_h{h:g}")
                    if not os.path.exists(os.path.join(d, "summary.json")):
                        print(f"  {sx:<7.4f} {n}  {c1:<5g} {h:<7g} (missing)")
                        ok_all = False
                        continue
                    sm_ = json.load(open(os.path.join(d, "summary.json")))
                    z = dict(np.load(os.path.join(d, "series.npz")))
                    xH = sm_["xm_end"] * sx
                    rel = xH / ST17[n][c1][1] - 1
                    xp, M = z["xp"], z["M"]
                    E5 = CD[n] * float(np.interp(5.0 / sx, xp, M)) if xp[0] <= 5.0 / sx <= xp[-1] else float("nan")
                    plat = float(M[xp > xp[-1] - 1.0].mean())
                    print(f"  {sx:<7.4f} {n}  {c1:<5g} {h:<7g} {xH:<10.4f} {ST17[n][c1][1]:<7.2f} {rel:+.3f}  {E5:<8.4f} {CD[n] * M[0]:<8.4f} {CD[n] * plat:<10.4f} {CD[n] * 0.5:<8.4f}  {sm_['status']}")
                    if h == HS[-1] and abs(rel) > 0.05:
                        ok_all = False
        best[sx] = ok_all
    print("\n  conventions whose x-_H is within 5 % of [ST17] for all four cases at the finest h: " + (", ".join(f"sx = {sx:.4f}" for sx, v in best.items() if v) or "none"))


def main():
    if os.name == "nt":
        import settled_mass_b_x40
        settled_mass_b_x40.win_resource()
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    o = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    if cmd == "calib":
        rows, best = calib(float(o.get("h", 0.01)))
        if "out" in o:
            json.dump(dict(rows=rows, best=best), open(o["out"], "w"), indent=1)
    elif cmd == "planted":
        sys_argv_, sys.argv = sys.argv, sys.argv[:1]
        import settled_mass_d56 as d56
        sys.argv = sys_argv_
        d56.CRITD["W1"] = float(o.get("W1", 0.8))                # #246's PT1 with this task's box width
        t0 = time.time()
        print(f"settled_mass_st17.py planted: #246's PT1 with W1 = {d56.CRITD['W1']}", flush=True)
        d56.planted_checks()
        sys.exit(d56.finish(t0))
    elif cmd == "all":
        all_cmd(o["raw"])
    elif cmd == "analyze":
        analyze_cmd(o["raw"])
    elif cmd == "job":
        job(int(o["n"]), float(o["c1"]), float(o["h"]), float(o["sx"]), float(o["k"]), o["out"], W1=float(o.get("W1", 0.8)))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
