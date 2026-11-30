#!/usr/bin/env python3
"""#417 review: the series start against the solution through the series far out, by direct integration of N = 0 (coordinator).

    python3 conical_params_starts_ind.py [--raw=<negative-mass-raw>] [--mutate=shift_C] [--points=N]

For each point: start at eta_big = 10 L from conical_global.series_mp (through eta^-17), integrate N = 0 (det_classify.conical_N, F'' by Newton)
inward in t = ln eta by Gragg-Bulirsch-Stoer at 70 digits (F'' the root of the cubic nearest the previous one), and compare at L with S17 and S15 as #417 does: r = |mine - S17| / (|S17 - S15|
+ 1e-30 |S17|). Criteria in negative-mass-raw I417-mac-review/README.md. Shares N, the series table and mpmath with #417, not its germ or
integrator. Exit 1 when a check fails.
"""
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys_argv, sys.argv = sys.argv, sys.argv[:1]
import mpmath as mp                                       # noqa: E402
import sympy as sp                                        # noqa: E402
import conical_global as cg                               # noqa: E402
import det_classify as dc                                 # noqa: E402
sys.argv = sys_argv

DPS = 70
PTS = [("0.01", "-1000", 51200), ("0.002", "30", 12800), ("5", "-6256764444071811/35184372088832", 200), ("8", "-3000", 200),
       ("-128", "-100000000", 51200)]


def n_func():
    F0, F1, F2, E = dc.F0_, dc.F1_, dc.F2_, dc.ETA
    P = sp.Poly(sp.expand(dc.conical_N()), F2)
    co = [P.coeff_monomial(F2 ** k) for k in (3, 2, 1, 0)]
    return [sp.lambdify((F0, F1, E), c, "mpmath") for c in co]


COEF = n_func()


def f2_of(F, Fp, eta, guess):
    """F'' from N = 0: the root of the cubic in F'' nearest the guess (N has three roots of the same size at large eta)."""
    a = [c(F, Fp, eta) for c in COEF]
    roots = mp.polyroots(a, maxsteps=200, extraprec=2 * DPS)
    best = min(roots, key=lambda r: abs(r - guess))
    if abs(mp.im(best)) > mp.mpf(10) ** (-DPS // 2) * (abs(best) + mp.mpf(10) ** (-DPS)):
        raise RuntimeError("the nearest root of the cubic is not real")
    return mp.re(best)


class Rhs:
    def __init__(self, f2):
        self.f2 = f2

    def __call__(self, t, y):            # y = (F, F'), d/dt = eta d/deta
        eta = mp.exp(t)
        self.f2 = f2_of(y[0], y[1], eta, self.f2)
        return [eta * y[1], eta * self.f2]


def gbs_step(f, t, y, H, seq=(2, 4, 6, 8, 10, 12, 14, 16)):
    tab = []
    for n in seq:
        h = H / n
        z0, z1 = list(y), [y[i] + h * d for i, d in enumerate(f(t, y))]
        for m in range(1, n):
            d = f(t + m * h, z1)
            z0, z1 = z1, [z0[i] + 2 * h * d[i] for i in range(2)]
        d = f(t + H, z1)
        row = [[(z1[i] + z0[i] + h * d[i]) / 2 for i in range(2)]]
        for k, prev in enumerate(tab[-1] if tab else []):
            fac = (mp.mpf(n) / seq[len(tab) - 1 - k]) ** 2 - 1
            row.append([row[k][i] + (row[k][i] - prev[i]) / fac for i in range(2)])
        tab.append(row)
    return tab[-1][-1]


def series_state(fi, c, L, kmax):
    g, _ = cg.get_series()
    Fi, a4 = cg.cl.Fi, sp.Symbol("a4_0", real=True)
    sub = {Fi: sp.Rational(fi.numerator, fi.denominator), a4: sp.Rational(c.numerator, c.denominator)}
    nu, t = mp.mpf(1) / L, mp.log(L)
    G, p, q = mp.mpf(fi.numerator) / fi.denominator, mp.mpf(0), mp.mpf(0)
    for (n, j), v in g.d.items():
        if n > kmax:
            continue
        val = sp.Rational(v.subs(sub))
        val = mp.mpf(val.p) / val.q
        tj, tj1, tj2 = t ** j, (t ** (j - 1) if j >= 1 else 0), (t ** (j - 2) if j >= 2 else 0)
        G += val * nu ** n * tj
        p += val * nu ** n * (-n * tj + j * tj1)
        q += val * nu ** n * (n * n * tj - 2 * n * j * tj1 + j * (j - 1) * tj2)
    return [G, p * nu, (q - p) * nu ** 2]


def integrate(fi, c, L, nmac, mut):
    mp.mp.dps = DPS
    eb = mp.mpf(10) * L
    cs = c + (Fraction(1, 10 ** 20) * abs(c) + Fraction(1, 10 ** 20) if mut == "shift_C" else 0)
    s = series_state(fi, cs, eb, 17)
    f = Rhs(s[2])
    t0, t1 = mp.log(eb), mp.log(mp.mpf(L))
    H = (t1 - t0) / nmac
    y, t = [s[0], s[1]], t0
    for _ in range(nmac):
        y = gbs_step(f, t, y, H)
        t += H
    return [y[0], y[1], f2_of(y[0], y[1], mp.mpf(L), f.f2)]


def stored(raw, fi, c, L):
    for fn in ("pairs_0of2.jsonl", "pairs_1of2.jsonl"):
        for line in open(os.path.join(raw, "I417-rpi5", "results", fn)):
            r = json.loads(line)
            if Fraction(r["fi"]).limit_denominator(10 ** 6) == fi and Fraction(r["C"]) == c:
                for p in r["points"]:
                    if p["cls"] != "at200" and abs(p["L"] - L) < 1e-9:
                        return p
    return None


def main():
    o = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), True) for a in sys.argv[1:])
    raw = o.get("raw", os.path.expanduser("~/Source/negative-mass-raw"))
    mut = o.get("mutate")
    npts = int(o.get("points", len(PTS)))
    print(f"conical_params_starts_ind.py: raw {raw}, {DPS} digits, mutation {mut}", flush=True)
    bad = []
    for fs, cs_, L in PTS[:npts]:
        fi, c = Fraction(fs), Fraction(cs_)
        mp.mp.dps = DPS
        S17, S15 = series_state(fi, c, mp.mpf(L), 17), series_state(fi, c, mp.mpf(L), 15)
        st = stored(raw, fi, c, L)
        res = {}
        for nm in (184, 368):
            y = integrate(fi, c, L, nm, mut)
            res[nm] = [abs(y[i] - S17[i]) / (abs(S17[i] - S15[i]) + mp.mpf("1e-30") * abs(S17[i])) for i in range(3)]
        rm, rh = res[184], res[368]
        rs = st["r"] if st else [float("nan")] * 3
        dif = max(abs(float(rh[i]) - rs[i]) for i in range(3))
        ok = st is not None and dif <= 0.01 and max(float(x) for x in rh) <= 1
        oks = max(abs(float(rh[i] - rm[i])) for i in range(3)) <= 1e-3
        print(f"[{'pass' if ok else 'FAIL'}] IND F {fs} C {cs_} L {L} ({st['cls'] if st else 'not stored'}): r mine " + ", ".join(f"{float(x):.5f}" for x in rh)
              + " | stored " + ", ".join(f"{x:.5f}" for x in rs) + f" | max difference {dif:.2e} (bar 0.01)", flush=True)
        print(f"[{'pass' if oks else 'FAIL'}] STEP: r with 184 and 368 macro steps differ by {max(abs(float(rh[i] - rm[i])) for i in range(3)):.2e} (bar 1e-3)", flush=True)
        bad += ([] if ok else [f"IND {fs},{cs_},{L}"]) + ([] if oks else [f"STEP {fs},{cs_},{L}"])
    print(f"\nfailed {bad}; mutation {mut}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
