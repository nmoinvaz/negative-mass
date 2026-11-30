#!/usr/bin/env python
"""#369, #370: the coordinator's reading of the laptop's compact-star scans (alpha_0 = 1.30), raw I370-win.

    python compact_polar_370.py [--raw=<negative-mass-raw>] [--mutate=NAME]

Stored data only (I370-win/data, I6-mac/data). #6's rules from compact_polar.py (its analyze, VARIANTS, bars), applied at l = 4, 5, 6 (#370):
S1 (100 points, reach >= REACH x gamma_PM, max |d ln|D|| <= JUMP, sign changes), C1 (sign over the variants, same-r_m spread <= CONV_SPREAD),
K1/K2 (kappa_eff identity, kappa_eff - kappa_ext > 0), and the stored mutations (jump fires JUMP, gmax fires REACH). At l = 2, 3 (#369), on
the 397-point grid: LEV (equal sign counts at the 199- and 397-point levels; 100 reported), REP (the 100-point subsample against #6's stored
scan, |relative difference| <= CTRL_D), PLP (a planted root pair 2.5 grid steps apart in ln gamma at three places: two sign changes at 397;
100 reported). Criteria in I370-win/README.md, declared before the runs. Mutation drop_pair (the planted factor's sign flipped beyond its upper root,
so that root no longer changes the sign of D) makes PLP fail. Exit 1 when a check fails.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import numpy as np                                        # noqa: E402
import compact_polar as cp                                # noqa: E402
sys.argv = sys_argv


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    D = os.path.join(raw, "I370-win", "data")
    print(f"compact_polar_370.py: raw {raw}, mutation {mut}")
    bad = []

    def chk(name, ok, detail):
        print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}")
        bad.extend([] if ok else [name])

    print("== #370, l = 4, 5, 6 (100 points)")
    for l in (4, 5, 6):
        j = json.load(open(os.path.join(D, f"scan_a1.30_l{l}.json")))
        ok = j["npts"] == 100 and j["reach"] >= cp.REACH and j["max_dln"] <= cp.JUMP
        chk(f"S1 l={l}", ok, f"{j['npts']} points, reach {j['reach']:.3g} x gamma_PM ({j['gamma_pm']:.4g}), max |d ln|D|| {j['max_dln']:.2f}; "
            f"sign changes {j['nchg']} (root-like {sum(1 for c in j['changes'] if c['root_like'])}); signs {j['sign_first']:+d}..{j['sign_last']:+d}")
        rows = [json.loads(x) for x in open(os.path.join(D, f"conv_a1.30_l{l}.jsonl"))]
        by = {}
        for r in rows:
            by.setdefault(r["gamma"], {})[r["variant"]] = r["value"]
        sgn_ok, worst = True, 0.0
        for g, v in by.items():
            ds = [v[k] for k in cp.VARIANTS if k in v]
            sgn_ok &= len(set(np.sign(ds))) == 1 and len(ds) == len(cp.VARIANTS)
            same = [v[k] for k in ("base", "rtol 1e-12", "R x1.25", "r0 = 3e-3") if k in v]
            worst = max(worst, (max(same) - min(same)) / abs(np.mean(same)))
        chk(f"C1 l={l}", sgn_ok and len(by) == len(cp.CONV_GAMMAS) and worst <= cp.CONV_SPREAD,
            f"sign unchanged over the variants at {len(by)} gamma; largest same-r_m spread {worst:.1e} (bar {cp.CONV_SPREAD:g})")
        k = np.loadtxt(os.path.join(D, f"kappa_a1.30_l{l}.csv"), delimiter=",", skiprows=1)
        kj = json.load(open(os.path.join(D, f"kappa_a1.30_l{l}.json")))
        d, ex = k[:, 8], k[:, 10]
        ident = float(np.max(np.abs(d / k[:, 9] - 1)))
        chk(f"K1 l={l}", ident <= cp.ID_TOL and abs(kj["kappa_c_R"] / kj["minus_g"] - 1) <= 1e-9, f"identity to {ident:.1e}; kappa_c = -g to {abs(kj['kappa_c_R'] / kj['minus_g'] - 1):.1e}")
        print(f"  (reported) K l={l}: kappa_eff - kappa_c > 0 at {int((d > 0).sum())} of {len(d)} gamma; kappa_eff - kappa_ext min {ex.min():+.3e} (#6's K2 asks > 0)")
    jm = json.load(open(os.path.join(D, "scan_a1.30_l4_mut_jump.json")))
    gm = json.load(open(os.path.join(D, "scan_a1.30_l4_mut_gmax.json")))
    chk("MUT jump", jm["max_dln"] > cp.JUMP, f"max |d ln|D|| {jm['max_dln']:.2f} > {cp.JUMP} (JUMP fires)")
    chk("MUT gmax", gm["reach"] < cp.REACH, f"reach {gm['reach']:.3g} < {cp.REACH} (REACH fires)")

    print("\n== #369, l = 2, 3 (397 points)")
    for l in (2, 3):
        a = np.loadtxt(os.path.join(D, f"scan_a1.30_l{l}_g397.csv"), delimiter=",", skiprows=1)
        g, v = a[:, 0], a[:, 1]

        def interp(gg, vv):
            return lambda x: float(np.interp(np.log(x), np.log(gg), vv))
        lev = {}
        for n, st in ((100, 4), (199, 2), (397, 1)):
            an = cp.analyze(g[::st], v[::st], interp(g[::st], v[::st]))
            lev[n] = an["nchg"]
        chk(f"LEV l={l}", lev[199] == lev[397], f"sign changes at 100, 199, 397 points: {lev[100]}, {lev[199]}, {lev[397]}")
        old = np.loadtxt(os.path.join(raw, "I6-mac", "data", f"scan_a1.30_l{l}.csv"), delimiter=",", skiprows=1)
        same_g = bool(np.all(old[:, 0] == g[::4]))
        rel = float(np.max(np.abs(v[::4] / old[:, 1] - 1)))
        chk(f"REP l={l}", same_g and rel <= cp.CTRL_D, f"gamma equal bit for bit {same_g}; D against #6's stored scan: max |relative difference| {rel:.2e} (bar {cp.CTRL_D:g}, another machine)")
        step = np.log(g[1] / g[0])
        ok_all, rep = True, []
        for centre in (0.01, 1.0, 100.0):
            i = int(np.argmin(np.abs(np.log(g / centre))))
            lo, hi = np.exp(np.log(g[i]) + 0.25 * step), np.exp(np.log(g[i]) + (2.75 + (1.0 if mut == "drop_pair" else 0.0)) * step)
            vp = v * (g - lo) * (g - hi) * (1.0 if mut != "drop_pair" else np.where(g > hi, -1.0, 1.0))
            n397 = cp.analyze(g, vp, interp(g, vp))["nchg"]
            n100 = cp.analyze(g[::4], vp[::4], interp(g[::4], vp[::4]))["nchg"]
            ok_all &= n397 == lev[397] + 2
            rep.append(f"pair at {lo:.4g}, {hi:.4g}: sign changes {n397} at 397, {n100} at 100")
        chk(f"PLP l={l}", ok_all, "; ".join(rep))
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
