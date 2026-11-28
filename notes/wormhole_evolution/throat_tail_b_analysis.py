#!/usr/bin/env python3
"""The analysis of #304: the D = 4 throat tail of family G at B = 0.01, 0.014, 0.03 (#291's ensembles at three more B).

    python3 throat_tail_b_analysis.py planted [--mutate=NAME]            the planted t^-3 plus a constant through the estimator; must pass first
    python3 throat_tail_b_analysis.py analyze --raw=DIR [--mutate=NAME]  every table from the stored runs (DIR = negative-mass-raw/I304-win)

Declared in negative-mass-raw I304-win/README.md before the runs of record. #291's throat_tail.py supplies the loaders, the pair's mean,
the speed dr_th/dtau (#255's local fit), the ensemble mean and the window rule, unchanged; this script adds the B loop, rate x t with the
ensemble's standard error, and the fit v = A t^-p + c. Mutations: c_off (the constant dropped from the fit), t_not_tau (rate x t against
tau), noise10 (ten times #291's noise in the planted case). Status words as in AGENTS.md: every number is numerical evidence.
"""
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import throat_tail as tt  # noqa: E402

BS = (0.01, 0.014, 0.03)
HS = (0.01, 0.005)
C02 = 7.8e-6                                   # #291's constant at B = 0.02 scaled by #255's B^3.16 (#304)
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'pass' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def set_b(B):
    tt.B0, tt.TAG = B, f"G_B{B:g}"


def c_pred(B):
    return C02 * (B / 0.02) ** 3.16


def rate_t(S, T, w=0.5):
    """-t d ln|v| / dt (or d ln tau under t_not_tau) by a central difference over +- w."""
    G = np.array([T - w, T + w])
    v = tt.v_on(S, G)
    if not np.all(np.isfinite(v)) or np.any(v == 0):
        return float("nan")
    if MUT == "t_not_tau":
        x = np.log(np.interp(G, S["t"], S["tau"]))
        return -float((math.log(abs(v[1])) - math.log(abs(v[0]))) / (x[1] - x[0]))
    return -T * float((math.log(abs(v[1])) - math.log(abs(v[0]))) / (2 * w))


def model(t, A, p, c):
    return A * t ** (-p) + (0.0 if MUT == "c_off" else c)


def fit_tail(S, t0, t1):
    """v = A t^-p + c over [t0, t1] on a 0.05 grid; returns (A, p, c) and their OLS standard errors."""
    G = np.arange(t0, t1 + 1e-9, 0.05)
    v = tt.v_on(S, G)
    ok = np.isfinite(v)
    G, v = G[ok], v[ok]
    p0 = (float(v[0]) * t0 ** 3, 3.0, 0.0)
    par, cov = curve_fit(model, G, v, p0=p0, maxfev=20000)
    return par, np.sqrt(np.diag(cov)) if np.all(np.isfinite(cov)) else np.full(3, np.nan)


def planted_cmd():
    """#291's planted ensemble (throat_tail.planted_ensemble: the measured white noise and the pairs' offsets eps_k Q of spread 3.41e-14,
    on the unstable-mode profile of #291's stored B = 0.02 member, h = 0.005), with the speed -A (tau/15)^-3 plus the predicted constant c(B),
    A = |v(15)| of that member times (B/0.02)^2. Through the same window rule, ensemble mean and fit as the real data. No #304 run is read.
    Must recover p to 10 % and c to 25 % at every B."""
    rng = np.random.default_rng(304)
    raw291 = os.path.expanduser("~/Source/negative-mass-raw/I291-mac")
    set_b(0.02)
    base = tt.series_member(tt.load_member(raw291, 0.005, 0))
    sig_eps = 3.41e-14 * (10.0 if MUT == "noise10" else 1.0)     # #291's offset spread per pair (throat_tail_output.txt, PL1)
    ok_all = []
    for B in BS:
        cB = c_pred(B)
        scale = (B / 0.02) ** 2
        mem = tt.planted_ensemble(base, "pow", 3.0, rng, sig_eps)
        S = []
        for m in mem:
            msk = np.isfinite(m["r"])
            r = 1.0 + (m["r"] - 1.0) * scale + cB * (m["tau"] - 15.0)      # the tail scaled to B, plus the constant speed
            S.append(tt.series_of(m["t"], m["tau"], r, m["odd"] * scale, m["delta"]))
        W = tt.window(S)
        Sm = tt.ens_series(S)
        t1 = min(W["T_end"], 25.0)
        par, se = fit_tail(Sm, 10.0, t1)
        okp = abs(par[1] - 3.0) <= 0.3
        okc = abs(par[2] - cB) <= 0.25 * abs(cB)
        ok_all.append(okp and okc)
        print(f"  B = {B:g}: window [10, {W['T_end']:.2f}]; planted p 3, c {cB:+.3e}; fitted p {par[1]:.3f} +- {se[1]:.3f}, c {par[2]:+.3e} +- {se[2]:.1e} "
              f"({'ok' if okp and okc else 'OFF'})")
    check("PL", all(ok_all), "planted t^-3 plus the predicted constant (#291's noise and offsets): p within 10 % and c within 25 % at every B")


def analyze_cmd(raw):
    rows = []
    for B in BS:
        set_b(B)
        for h in HS:
            mem = [tt.load_member(raw, h, k) for k in range(8)]
            S = [tt.series_member(m) for m in mem]
            W = tt.window(S)
            Sm = tt.ens_series(S)
            T_end = W["T_end"]
            rt = {}
            for T in (10.0, 15.0):
                vals = [rate_t(s, T) for s in S]
                vals = [x for x in vals if np.isfinite(x)]
                rt[T] = (rate_t(Sm, T), np.std(vals, ddof=1) / math.sqrt(len(vals)) if len(vals) >= 3 else float("nan"))
            t1 = min(T_end, 25.0)
            par, se = fit_tail(Sm, 10.0, t1) if t1 > 12.0 else (np.full(3, np.nan), np.full(3, np.nan))
            cs = []
            for s in S:
                try:
                    cs.append(fit_tail(s, 10.0, t1)[0][2])
                except Exception:
                    pass
            c_ens = np.std(cs, ddof=1) / math.sqrt(len(cs)) if len(cs) >= 3 else float("nan")
            bis = [m["ps"]["hi"] - m["ps"]["lo"] for m in mem]
            rows.append((B, h, rt, par, se, c_ens, T_end, max(bis), [m["ps"].get("stopped") for m in mem]))
            print(f"  B = {B:g}, h = {h:g}: window [10, {T_end:.2f}]; rate x t at 10: {rt[10.0][0]:.3f} +- {rt[10.0][1]:.3f}, at 15: {rt[15.0][0]:.3f} +- {rt[15.0][1]:.3f}; "
                  f"fit p {par[1]:.3f} +- {se[1]:.3f}, c {par[2]:+.3e} (OLS {se[2]:.1e}, ensemble {c_ens:.1e}) against the B^3.16 prediction {c_pred(B):+.3e}; "
                  f"max hi - lo {max(bis):.2e}", flush=True)
    check("BR", all(r[7] <= 1e-14 and all(s is None for s in r[8]) for r in rows), "every bisection ends with hi - lo <= 1e-14 and no stop")
    print("\nB      h       rate x t (10)      rate x t (15)      p (fit)           c (fit)        c / prediction")
    for B, h, rt, par, se, c_ens, T_end, _, _ in rows:
        print(f"{B:<6g} {h:<7g} {rt[10.0][0]:6.3f} +- {rt[10.0][1]:5.3f}   {rt[15.0][0]:6.3f} +- {rt[15.0][1]:5.3f}   {par[1]:6.3f} +- {se[1]:5.3f}   "
              f"{par[2]:+.3e}     {par[2] / c_pred(B):6.2f}")


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "help"
    opts = dict(a.lstrip("-").split("=", 1) for a in sys.argv[2:] if "=" in a)
    t0 = time.time()
    print(f"throat_tail_b_analysis.py {cmd} {opts}: numpy {np.__version__}, mutation {MUT}, {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    if cmd == "planted":
        planted_cmd()
    elif cmd == "analyze":
        analyze_cmd(opts["raw"])
    else:
        raise SystemExit(__doc__)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s; mutation {MUT}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
