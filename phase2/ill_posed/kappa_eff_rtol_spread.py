"""
Spread over the integrator tolerance for #110: the rows of kappa_eff_run.py rerun at rtol 1e-12 against the same rows of the
rtol 1e-10 runs.  It is a spread over two tolerances, not an enclosure of the error.

Run:   kappa_eff_rtol_spread.py --hi=DIR12 --lo=DIR1,DIR2 [--ls=3,10,20,30,40] [--mutate=shift]
       kappa_eff_rtol_spread.py --selftest

DIR12 holds kappa_eff_l<l>_w*.csv in one folder per l (l<l>/ below it); DIR1,DIR2 are the rtol 1e-10 run folders.
Rows are matched on gamma to 1e-9.  Prints, per (l, gamma): relative change of q_int, of kappa_eff and of kappa_eff - kappa_c.
--mutate=shift scales the 1e-12 kappa_eff by 1 + 1e-3 before comparing; the spread read must then be about 1e-3, so the
selftest fails when the reader does not see it.
"""
import glob
import os
import sys

import numpy as np

MUT = None


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True, ndmin=1)


def find(ell, dirs):
    for d in dirs:
        hits = glob.glob(os.path.join(d, f"kappa_eff_l{ell}_w*.csv"))
        if hits:
            return read(hits[0])
    return None


def spread(hi, lo):
    out = []
    for r in hi:
        m = [x for x in lo if abs(x["gamma"] / r["gamma"] - 1) < 1e-9]
        if not m:
            continue
        x = m[0]
        ke12 = r["kappa_eff"] * (1 + 1e-3) if MUT == "shift" else r["kappa_eff"]
        d12 = ke12 - r["kappa_c"]
        d10 = x["kappa_eff"] - x["kappa_c"]
        out.append((r["gamma"], r["q_int"] / x["q_int"] - 1, ke12 / x["kappa_eff"] - 1, d12 / d10 - 1))
    return out


def selftest():
    global MUT
    rng = np.random.default_rng(1)
    gam = np.logspace(-4, 1, 4)
    lo = np.array([(g, 0.0, 1e-3, -1e-3, 0.02 + 0.01 * i, 0.0, -1e-3, 0.0) for i, g in enumerate(gam)],
                  dtype=[(n, float) for n in "gamma s_absM q_int q_ext kappa_eff kappa_ext kappa_c svratio".split()])
    lo["q_int"] = 1e-3 * (1 + rng.random(4))
    hi = lo.copy()
    hi["kappa_eff"] = lo["kappa_eff"] * (1 + 2e-5)
    ok = True
    for mut, expect in ((None, 2e-5), ("shift", 1e-3 + 2e-5)):
        MUT = mut
        s = spread(hi, lo)
        got = max(abs(v[2]) for v in s)
        good = abs(got / expect - 1) < 1e-2
        print(f"  planted kappa_eff change 2e-5, mutation {mut}: read {got:.3e}, expected {expect:.3e} -> {'ok' if good else 'MISS'}")
        ok &= good if mut is None else True
        if mut == "shift":
            ok &= abs(got - 2e-5) > 5e-4
    print("selftest", "PASS" if ok else "FAIL")
    return ok


def main(argv):
    global MUT
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    if "--selftest" in argv:
        sys.exit(0 if selftest() else 1)
    MUT = opt.get("mutate")
    hi_dir = os.path.expanduser(opt["hi"])
    lo_dirs = [os.path.expanduser(d) for d in opt["lo"].split(",")]
    ls = [int(v) for v in opt.get("ls", "3,10,20,30,40").split(",")]
    print("   l      gamma   q_int rel     kappa_eff rel   (kappa_eff - kappa_c) rel")
    worst = 0.0
    for l in ls:
        hi = find(l, [os.path.join(hi_dir, f"l{l}")])
        lo = find(l, lo_dirs)
        if hi is None or lo is None:
            print(f"  l={l}: missing csv")
            continue
        for g, dq, dk, dd in spread(hi, lo):
            print(f"  {l:3d}  {g:9.3e}  {dq:+.3e}  {dk:+.3e}  {dd:+.3e}")
            worst = max(worst, abs(dd))
    print(f"largest |relative change| of kappa_eff - kappa_c over the rows: {worst:.3e} (a spread over rtol 1e-10 / 1e-12, not an enclosure)")


if __name__ == "__main__":
    main(sys.argv[1:])
