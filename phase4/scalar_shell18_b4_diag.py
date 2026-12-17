"""Diagnosis of the Lemma A' residual of the static members (#18, B4b): what sets it.

Three scans on the search records of the raw folder (default targets 0.5 and 0.05), at nseg 3000, n_ext 2000, rtol 1e-12
unless varied:
  1. cutoff scan: residual at R = 1e3 ... 1e7 x 2.6, with resid R^2/|M|^3 (finite-R term -c M^3/R^2);
  2. resolution and ODE-tolerance scans at R = 2.6e6;
  3. start-radius scan r0 = 4e-3 ... 2.5e-5 at R = 2.6e6, with the Komar core 2 N0 V0 (4 pi/3) r0^3 that the solve omits;
  4. resolution scan of the a + b/R^2 fit over R = 1e3, 1e4, 1e5 |M| at r0 = 2.5e-5, nseg 1500 ... 12000.
Checks (pre-stated): 3. residual(r0 = 2e-3) / residual(1e-3) and residual(4e-3) / residual(2e-3) lie in [6, 12] for each
record (r0^3 scaling gives 8).  4. |a| falls with nseg (3000 > 6000 > 12000) and |a(12000)| <= 1e-6.  Exit 1 if not.
--mutate=r0 adds 1e-3 to every residual, which must fire both.
usage: python3 scalar_shell18_b4_diag.py [--raw=DIR] [--targets=0.5,0.05] [--mutate=r0]
"""
import json
import os
import sys
import warnings

import numpy as np

import scalar_shell18_lib as L
import scalar_shell18_search as S

warnings.simplefilter("ignore")
np.seterr(all="ignore")
OPT = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
RAW = os.path.expanduser(OPT.get("raw", "~/Source/negative-mass-raw/I18-rpi5"))
TARGETS = OPT.get("targets", "0.5,0.05").split(",")
MUT = OPT.get("mutate")


def solve(Vf, dVf, r0=None, rmax=2.6e6, nseg=3000, n_ext=2000, rtol=1e-12):
    out = L.solve_segments(-1, Vf, dVf, S.RN[1:], S.RN[0] if r0 is None else r0, rmax, nseg=nseg, n_ext=n_ext,
                           rtol=rtol)
    return None if out is None else L.diagnostics(out[0], out[1], Vf, rcut=rmax)


def main():
    bad = []
    for t in TARGETS:
        rec = [json.loads(line) for line in open(os.path.join(RAW, f"search_{t}.jsonl")) if line.strip()][-1]
        Vf, dVf = L.pl_profile(S.RN, np.array(rec["nodes_V"]))
        d = L.diagnostics(*L.solve_segments(-1, Vf, dVf, S.RN[1:], S.RN[0], 2.6e7, nseg=3000, n_ext=2000, rtol=1e-12),
                          Vf, rcut=2.6e7)
        M = abs(d["Madm"])
        print(f"== target {t}  |M| {M:.6g}")
        print("-- 1. cutoff scan (rmax 2.6e7)")
        out = L.solve_segments(-1, Vf, dVf, S.RN[1:], S.RN[0], 2.6e7, nseg=3000, n_ext=2000, rtol=1e-12)
        for R in 2.6 * np.geomspace(1e3, 1e7, 9):
            q = L.diagnostics(*out, Vf, rcut=R)
            print(f"   R {q['r'][-1]:10.4g}  R/|M| {q['r'][-1] / M:9.3g}  resid {q['resid']: .3e}  "
                  f"resid R^2/M^3 {q['resid'] * q['r'][-1] ** 2 / M**3: .3e}")
        print("-- 2. resolution and tolerance at R = 2.6e6")
        for nseg, nx in ((1500, 1000), (3000, 2000), (6000, 4000)):
            q = solve(Vf, dVf, nseg=nseg, n_ext=nx)
            print(f"   nseg {nseg:5d}  resid {q['resid']: .5e}  G {q['G']:.8g}  W- {q['Wm']:.8g}")
        for rtol in (1e-10, 1e-12, 1e-13):
            q = solve(Vf, dVf, rtol=rtol)
            print(f"   rtol {rtol:.0e}  resid {q['resid']: .5e}")
        print("-- 3. start radius r0 at R = 2.6e6")
        res = {}
        for r0 in (4e-3, 2e-3, 1e-3, 5e-4, 2.5e-4, 2.5e-5):
            q = solve(Vf, dVf, r0=r0)
            res[r0] = q["resid"] + (1e-3 if MUT == "r0" else 0.0)
            core = 2 * q["N"][0] * float(Vf(r0)) * 4 * np.pi / 3 * r0**3
            print(f"   r0 {r0:.1e}  resid {res[r0]: .5e}  Mk-Madm {q['Mk'] - q['Madm']: .4e}  Komar core {core:.3e}  "
                  f"Madm {q['Madm']:.8f}  J {abs(q['Madm']) / q['Em']:.6f}")
        for a, b in ((4e-3, 2e-3), (2e-3, 1e-3)):
            ratio = res[a] / res[b]
            ok = 6 <= ratio <= 12
            print(("PASS " if ok else "FAIL ") + f"target {t}: residual(r0 = {a:.0e}) / residual(r0 = {b:.0e}) in [6, 12] "
                  f"(r0^3 gives 8)  {ratio:.2f}")
            if not ok:
                bad.append(f"{t} {a}/{b}")
        print("-- 4. resolution of the a + b/R^2 fit at r0 = 2.5e-5, R = 1e3, 1e4, 1e5 |M|")
        av = {}
        for nseg, nx in ((1500, 1000), (3000, 2000), (6000, 4000), (12000, 8000)):
            out = L.solve_segments(-1, Vf, dVf, S.RN[1:], 2.5e-5, 1e5 * M, nseg=nseg, n_ext=nx, rtol=1e-12)
            qs = [L.diagnostics(*out, Vf, rcut=k * M) for k in (1e3, 1e4, 1e5)]
            Rs = np.array([q["r"][-1] for q in qs])
            rs = np.array([q["resid"] for q in qs]) + (1e-3 if MUT == "r0" else 0.0)
            (a_, b_), *_ = np.linalg.lstsq(np.vstack([np.ones(3), Rs**-2]).T, rs, rcond=None)
            av[nseg] = a_
            print(f"   nseg {nseg:6d}  resid {rs[0]: .3e} {rs[1]: .3e} {rs[2]: .3e}  a {a_: .3e}")
        ok = abs(av[3000]) > abs(av[6000]) > abs(av[12000]) and abs(av[12000]) <= 1e-6
        print(("PASS " if ok else "FAIL ") + f"target {t}: |a| falls with nseg and |a(12000)| <= 1e-6  {av[12000]:.2e}")
        if not ok:
            bad.append(f"{t} nseg scan")
    print("mutation:", MUT)
    print("FAILED: " + "; ".join(bad) if bad else "all diagnosis checks passed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
