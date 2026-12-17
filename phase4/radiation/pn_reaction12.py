"""Checks for issue #12: radiation reaction on the +/- pair from the typed 3.5PN equations of motion.

  python pn_reaction12.py --check=p1 [--mutate=NAME]    general frame reduces to the CM frame
  python pn_reaction12.py --check=p2 [--mutate=NAME]    circular binary loses energy at the 1PN-corrected rate (as written)
  python pn_reaction12.py --check=p2n [--mutate=NAME]   numeric 1PN flux coefficient by extrapolation (replacement)
Each check exits 1 on failure. Criteria are in pn_reaction12.md section 3 and 4.
"""
import argparse
import random
import sys

import mpmath as mp

import pn_reaction12_eom as E

mp.mp.dps = 60


def rvec(rng, scale=1):
    return [mp.mpf(rng.uniform(-1, 1)) * scale for _ in range(3)]


def p1(mutation):
    N = E.Numeric(mutation)
    rng = random.Random(12)
    epss = [mp.mpf(1) / 2**k for k in (4, 5, 6, 7, 8)]
    ok = True
    worst_slope, worst_rho = 99, 0
    print(f"P1 mutation={mutation} dps={mp.mp.dps}; residual rho = |a1-a2 (typed 203) - relative acc (typed A,B)| / (G m/r^2)")
    for trial in range(12):
        ratio = mp.mpf(rng.uniform(0.2, 5))
        g = mp.mpf(rng.uniform(0.5, 1.5))
        x0 = rvec(rng)
        x0 = E.scal(mp.mpf(rng.uniform(0.7, 1.3)) / mp.sqrt(E.dot(x0, x0)), x0)
        u = rvec(rng)
        rhos = []
        for eps in epss:
            M = eps**2 * g * mp.sqrt(E.dot(x0, x0))
            ma, mb = M * ratio / (1 + ratio), M / (1 + ratio)
            v = E.scal(eps, u)
            v1, v2v, a = E.cm_state(N, 1, ma, mb, x0, v)
            a1, a2, args = E.general_acc(N, 1, ma, mb, x0, v1, v2v)
            lhs = E.add(a1, E.scal(-1, a2))
            res = E.add(lhs, E.scal(-1, a))
            scale = M / E.dot(x0, x0)
            rhos.append(mp.sqrt(E.dot(res, res)) / scale)
        slopes = [mp.log(rhos[i] / rhos[i + 1]) / mp.log(2) for i in range(len(rhos) - 1)]
        s_fine = min(slopes[-3:])
        worst_slope = min(worst_slope, s_fine)
        worst_rho = max(worst_rho, rhos[-1])
        good = s_fine >= 7.5 and rhos[-1] <= mp.mpf("1e-13")
        ok &= bool(good)
        print(f"  trial {trial:2d} ratio {float(ratio):5.2f} rho(1/16..1/256) = "
              + " ".join(mp.nstr(q, 3) for q in rhos) + "  slopes " + " ".join(mp.nstr(q, 4) for q in slopes)
              + ("" if good else "  FAIL"))
    print(f"P1 {'PASS' if ok else 'FAIL'}: min fine slope {mp.nstr(worst_slope, 4)} (need >= 7.5), "
          f"max rho(1/256) {mp.nstr(worst_rho, 3)} (need <= 1e-13)")
    return ok


def circular_state(N, gam, nu_):
    """CM circular data at m/r = gam (G = c = 1, m = 1): x = (r,0,0), v = (0,v,0), v solved from typed A."""
    M = mp.mpf(1)
    r_ = 1 / mp.mpf(gam)
    ma = (1 + mp.sqrt(1 - 4 * nu_)) / 2
    mb = 1 - ma

    def f(v2_):
        args = (1, M, r_, nu_, 0, v2_, 1, 1, 1)
        return v2_ - (M / r_) * (1 + N.Acm(*args))

    v2c = mp.findroot(f, M / r_)
    return ma, mb, [r_, mp.mpf(0), mp.mpf(0)], [mp.mpf(0), mp.sqrt(v2c), mp.mpf(0)]


def p2(mutation):
    N = E.Numeric(mutation)
    ok = True
    print(f"P2 mutation={mutation} dps={mp.mp.dps}; R = |(-dE/dt)/F_1PN(x) - 1|, F = 32/5 nu^2 x^5 [1 - (1247/336 + 35 nu/12) x]")
    for nu_ in (mp.mpf(1) / 4, mp.mpf("0.1")):
        Rs, Rx = {}, {}
        for gam in ("0.005", "0.01", "0.02", "0.04"):
            ma, mb, x, v = circular_state(N, gam, nu_)
            v1, v2v, a = E.cm_state(N, 1, ma, mb, x, v)
            a1, a2, args = E.general_acc(N, 1, ma, mb, x, v1, v2v)
            dEdt = E.energy_rate(N, 1, ma, mb, x, v1, v2v, a1, a2, args)
            om = mp.sqrt(E.dot(v, v)) / x[0]
            xx = om ** (mp.mpf(2) / 3)
            F = mp.mpf(32) / 5 * nu_**2 * xx**5 * (1 - (mp.mpf(1247) / 336 + 35 * nu_ / 12) * xx)
            F0 = mp.mpf(32) / 5 * nu_**2 * xx**5
            R = abs(-dEdt / F - 1)
            Rs[gam] = R
            Rx[gam] = R / xx**2
            print(f"  nu {mp.nstr(nu_, 3)} m/r {gam:>6s}  x {mp.nstr(xx, 6)}  -dE/dt {mp.nstr(-dEdt, 8)}  "
                  f"F_N {mp.nstr(F0, 8)}  F_1PN {mp.nstr(F, 8)}  R {mp.nstr(R, 4)}  R/x^2 {mp.nstr(R / xx**2, 4)}")
        g1, g2 = Rs["0.01"], Rs["0.02"]
        gs = [mp.mpf(k) for k in ("0.005", "0.01", "0.02", "0.04")]
        ls = [mp.log(Rs[k]) for k in ("0.005", "0.01", "0.02", "0.04")]
        slope = (ls[-1] - ls[0]) / (mp.log(gs[-1]) - mp.log(gs[0]))
        good = all(Rx[k] <= 30 for k in ("0.01", "0.02")) and slope >= 1.7
        ok &= bool(good)
        print(f"  nu {mp.nstr(nu_, 3)}: log-slope of R over m/r in [0.005, 0.04] = {mp.nstr(slope, 4)} (need >= 1.7)"
              f"  R(0.01) {mp.nstr(g1, 3)} R(0.02) {mp.nstr(g2, 3)}  {'ok' if good else 'FAIL'}")
    print(f"P2 {'PASS' if ok else 'FAIL'}")
    return ok


def a1_extrapolated(N, nu_, gams):
    """x -> 0 limit of (-dE/dt / F_N - 1)/x on circular CM data (Neville in x)."""
    xs, ys = [], []
    for gam in gams:
        ma, mb, x, v = circular_state(N, gam, nu_)
        v1, v2v, a = E.cm_state(N, 1, ma, mb, x, v)
        a1, a2, args = E.general_acc(N, 1, ma, mb, x, v1, v2v)
        dEdt = E.energy_rate(N, 1, ma, mb, x, v1, v2v, a1, a2, args)
        xx = (mp.sqrt(E.dot(v, v)) / x[0]) ** (mp.mpf(2) / 3)
        xs.append(xx)
        ys.append((-dEdt / (mp.mpf(32) / 5 * nu_**2 * xx**5) - 1) / xx)
    t = list(ys)
    for k in range(1, len(xs)):
        for i in range(len(xs) - k):
            t[i] = (xs[i + k] * t[i] - xs[i] * t[i + 1]) / (xs[i + k] - xs[i])
    return t[0]


def p2n(mutation):
    """Numeric replacement for P2: the 1PN flux coefficient from the typed general-frame data."""
    # resid_flux drops the 1PN term from the flux of the residual only: the residual then scales as x, not x^2
    N = E.Numeric(None if mutation == "resid_flux" else mutation)
    grids = (("0.0005", "0.001", "0.002", "0.004", "0.008"), ("0.001", "0.002", "0.004", "0.008", "0.016"))
    ok = True
    print(f"P2n mutation={mutation} dps={mp.mp.dps}; a1 = lim_(x->0) (-dE/dt / F_N - 1)/x, published -(1247/336 + 35 nu/12)")
    for nu_ in (mp.mpf(1) / 4, mp.mpf("0.1")):
        pub = -(mp.mpf(1247) / 336 + 35 * nu_ / 12)
        a = [a1_extrapolated(N, nu_, gl) for gl in grids]
        rel = [abs(q / pub - 1) for q in a]
        # residual after the 1PN-corrected flux must scale as x^2 (the missing 4.5PN term): log-slope 2 +- 0.2
        Rs, xs = [], []
        for gam in ("0.005", "0.01", "0.02", "0.04"):
            ma, mb, x, v = circular_state(N, gam, nu_)
            v1, v2v, a_ = E.cm_state(N, 1, ma, mb, x, v)
            a1_, a2_, args = E.general_acc(N, 1, ma, mb, x, v1, v2v)
            dEdt = E.energy_rate(N, 1, ma, mb, x, v1, v2v, a1_, a2_, args)
            xx = (mp.sqrt(E.dot(v, v)) / x[0]) ** (mp.mpf(2) / 3)
            c1 = 0 if mutation == "resid_flux" else mp.mpf(1247) / 336 + 35 * nu_ / 12
            F = mp.mpf(32) / 5 * nu_**2 * xx**5 * (1 - c1 * xx)
            xs.append(xx)
            Rs.append(abs(-dEdt / F - 1))
        slope = (mp.log(Rs[-1]) - mp.log(Rs[0])) / (mp.log(xs[-1]) - mp.log(xs[0]))
        good = (rel[0] <= mp.mpf("1e-3") and rel[1] <= mp.mpf("1e-3") and abs(a[0] - a[1]) <= mp.mpf("1e-4") * abs(pub)
                and abs(slope - 2) <= mp.mpf("0.2"))
        ok &= bool(good)
        print(f"  nu {mp.nstr(nu_, 3)}: a1 {mp.nstr(a[0], 10)} (grid 2: {mp.nstr(a[1], 10)}) published {mp.nstr(pub, 10)} "
              f"rel {mp.nstr(rel[0], 3)} / {mp.nstr(rel[1], 3)}; residual log-slope in x {mp.nstr(slope, 4)} (need 2 +- 0.2)  "
              f"{'ok' if good else 'FAIL'}")
    print(f"P2n {'PASS' if ok else 'FAIL'} (need rel <= 1e-3 on both grids, grids within 1e-4, residual slope 2 +- 0.2)")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", required=True, choices=["p1", "p2", "p2n"])
    ap.add_argument("--mutate", default=None, choices=list(E.MUTATIONS) + ["resid_flux"])
    a = ap.parse_args()
    ok = {"p1": p1, "p2": p2, "p2n": p2n}[a.check](a.mutate)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
