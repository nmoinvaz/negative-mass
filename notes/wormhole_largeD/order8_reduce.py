"""The by-hand reduction of G8 to masters (issue #316): driver, checks and controls.

Stage A: E1 .. E3 at k = 8, then the L rule (E2, E2W) and the Y rule (E3, E4, E5) level by level (order8_reduce_chain.py), each rule checked
symbolically (P' = alpha u, W' = beta, the constants and the orders at 0 and pi/2) and numerically on a hierarchy of method B that uses no closed form
of Y_k, L_k and no input value of Omega_k (order8_reduce_num.py).

    python3 order8_reduce.py sym rules stageA [--cgrid] [--mutate=NAME]

Parts:
    sym      TB: the table c_m/S (Laurent in u) against c_m of order8.py, m = 1 .. 8, symbolically
    rules    XS: the primitives of the L and Y rules at levels 7 .. 4, symbolically, and BND: the orders at the two ends
    stageA   E1_8, R_*, S_*: E1 and every rule on the hierarchy of one grid, at Omega_6 = its root, 0 and 1/2
Exit status 1 when a check fails. Mutations: --mutate=NAME (MUTATIONS below).
"""
import os
import sys
import time

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_reduce_chain as ch8  # noqa: E402
import order8_reduce_num as nm  # noqa: E402
import order4 as o4  # noqa: E402

MUTATIONS = tuple(["e1_sign", "l7_alpha", "cS_drop"] + [f"{k}{m}_{v}" for m in (7, 6, 5, 4) for k in ("P", "W") for v in ("const", "drop")])
MUTATE = None
CGRID_ON = False
PARTS = []
RESULTS = []
CGRID = (24, (1, 1), 12, 60)

report_bar = {"E": 30, "C": 12}


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    print(f"{'PASS' if ok else 'FAIL'}    {cid}: {text}", flush=True)


def parse(argv):
    global MUTATE, CGRID_ON, PARTS
    parts = []
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a == "--cgrid":
            CGRID_ON = True
        else:
            parts.append(a)
    PARTS = parts or ["sym", "rules", "stageA"]
    ch8.MUTATE = MUTATE


def build_chain(levels=(7, 6, 5, 4), upto=None, verbose=False):
    """the chain after E1 and the rules at the given levels; returns (chain, stages) with stages = [(name, snapshot of the weights)]"""
    ch = ch8.Chain(8, lambda kind, tg, m: ch8.make_prim(kind, tg, m, verbose=verbose))
    stages = [("E1", dict(alpha=dict(ch.alpha), beta=dict(ch.beta)))]
    for m in levels:
        for kind in ("L", "Y"):
            (ch.Lrule if kind == "L" else ch.Yrule)(m)
            stages.append((f"{kind}{m}", dict(alpha=dict(ch.alpha), beta=dict(ch.beta))))
    return ch, stages


# ---------------------------------------------------------------------------------------------------------------
def check_sym():
    """TB: S * (c_m/S) = c_m with S = u^2/(1+u^2), 1/R = 1/(1+u^2), l = -2 (lt - q), m = 1 .. 8"""
    t0 = time.time()
    u = ch8.U
    S = u**2 / (1 + u**2)
    res = []
    for m in range(1, 9):
        cS = ch8.c_over_S(m).subs(ch8.UI, 1 / u)
        c = ch8.c_plain(m)
        r = sp.symbols("r")
        c = c.subs(r, 1 / (1 + u**2)) if c.has(r) else c
        res.append(sp.simplify(sp.expand(S * cS - c)))
    report("TB", all(x == 0 for x in res), f"c_m/S (Laurent in u, 1/S = 1 + ui^2, 1/(R S) = ui^2) times S = c_m of order8.py's table, m = 1 .. 8: residuals "
           f"{[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")


def check_rules():
    """XS and BND on the chain of rules at levels 7 .. 4"""
    t0 = time.time()
    ch, stages = build_chain()
    kit = ch8.kit()
    ok_xs, ok_bnd, lines = True, True, []
    for kind, m, w, F in ch.log:
        if kind == "L":
            res = sp.expand(ch8.ddth(F) - sp.expand(ch8.norm_u(w * ch8.U)))
        else:
            res = sp.expand(ch8.ddth(F) - sp.expand(w))
        ok_xs &= (res == 0)
        # orders at the ends: L: P(0) = 0 and P = O(theta^2) (alpha regular at 0), no pole at pi/2; Y: W = O(1/theta) at 0 (Y_m = O(theta^2)), W = O(x l^s) at pi/2
        c0, d0 = ch8.endpoint_const(F, "zero")
        c1, d1 = ch8.endpoint_const(F, "pi2")
        s0 = ch8.endpoint_series(F, "zero")
        s1 = ch8.endpoint_series(F, "pi2")
        lo0 = min((n for (n, k_), v in s0.items() if v != 0), default=99)
        lo1 = min((n for (n, k_), v in s1.items() if v != 0), default=99)
        if kind == "L":
            good = (c0 == 0) and lo0 >= 2 and lo1 >= 0
            lines.append(f"P{m}: P(0) = {c0}, lowest power of theta {lo0}, lowest power of x at pi/2 {lo1}")
        else:
            good = (lo0 >= -1) and (lo1 >= 1)
            lines.append(f"W{m}: W(pi/2) = 0, lowest power of theta {lo0}, lowest power of x {lo1}")
        ok_bnd &= good
    report("XS", ok_xs, "the primitives P' = alpha u (L rule) and W' = beta (Y rule) at levels 7 .. 4: sympy residual 0 for each of the 8 (" + str(len(ch.log)) + " rules)")
    report("BND", ok_bnd, "the boundary terms vanish: " + "; ".join(lines) + f" ({time.time() - t0:.0f} s)")


def check_stageA():
    t0 = time.time()
    grid = CGRID if CGRID_ON else nm.EGRID
    bar = report_bar["C"] if CGRID_ON else report_bar["E"]
    N, w, V, dps = grid
    mp.mp.dps = 60
    ch, stages = build_chain()
    names = [n for n, _ in stages]
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(w[0]) / w[1], V)
        Om, slopes, secs, resid = nm.omega_chain(B, 8)
        cl = nm.closed_omegas()
        print(f"  grid N = {N}, w = {w[0]}/{w[1]}, V = {V}, dps {dps}, {B.P} panels; its Omega0 .. Omega5 meet the closed forms to "
              + ", ".join(f"{float(nm.digits(c, o)):.1f}" for c, o in zip(cl, Om)) + f" digits; Omega6 = {nm.nd(Om[6], 30)} ({time.time() - t0:.0f} s)", flush=True)
        K2f = lambda a: o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a  # noqa: E731
        Jn2 = mp.quad(K2f, [0, mp.pi / 2])
        res = {}
        for label, o6 in (("root", Om[6]), ("0", mp.mpf(0)), ("1/2", mp.mpf(1) / 2)):
            Om8 = list(Om[:6]) + [o6, mp.mpf(0)]
            fl = nm.Fields8(B, Om8, 8, jn=(Jn2, mp.mpf(0)))
            cache = {}
            vals, scales = [], []
            for name, snap in stages:
                tmp = type("T", (), {})()
                tmp.alpha, tmp.beta = snap["alpha"], snap["beta"]
                tot, parts = nm.functional(tmp, fl, cache)
                vals.append(tot)
                scales.append(max(abs(v) for v in parts.values()))
            res[label] = (fl.G[8], vals, scales)
            print(f"  Omega6 = {label}: G8 = {nm.nd(fl.G[8], 25)} ({time.time() - t0:.0f} s)", flush=True)
    # E1_8: the initial functional against G_8; R_x: each rule against the stage before; S_x: each stage against G_8
    def dg(a, b, sc):
        d = abs(a - b)
        return mp.mpf(99) if d == 0 else -mp.log10(d / sc)
    e1 = {lab: dg(v[1][0], v[0], v[2][0]) for lab, v in res.items()}
    report("E1_8", all(d >= bar for d in e1.values()), "G_8 of the hierarchy against E1's functional 4 int L_7 + 2 int (F_7 - L_7) + 2 int (S_8 - Omega_7)/S (c_m/S in its Laurent form): "
           + ", ".join(f"{float(d):.1f} digits at Omega6 = {lab}" for lab, d in e1.items()) + f" (bar {bar}, relative to the largest term)")
    for i in range(1, len(names)):
        loc = {lab: dg(v[1][i], v[1][i - 1], max(v[2][i], v[2][i - 1])) for lab, v in res.items()}
        cum = {lab: dg(v[1][i], v[0], v[2][i]) for lab, v in res.items()}
        kind, m = names[i][0], int(names[i][1:])
        what = ("L rule (E2" + ("" if m == 7 else "W") + ") at level " + str(m)) if kind == "L" else ("Y rule (E3" if m == 7 else "Y rule (E4/E5") + ") at level " + str(m)
        report(f"R_{names[i]}", all(d >= bar for d in loc.values()), f"{what}, the functional after against before: "
               + ", ".join(f"{float(d):.1f}" for d in loc.values()) + f" digits at Omega6 = root, 0, 1/2 (bar {bar})")
        report(f"S_{names[i]}", all(d >= bar for d in cum.values()), "the functional after this rule against G_8: " + ", ".join(f"{float(d):.1f}" for d in cum.values()) + " digits")
    print(f"  ({time.time() - t0:.0f} s)")


def main():
    parse(sys.argv[1:])
    mp.mp.dps = 60
    print(f"order8_reduce.py  mutate={MUTATE}  parts={PARTS}  cgrid={CGRID_ON}  mpmath {mp.__version__}  sympy {sp.__version__}", flush=True)
    t0 = time.time()
    if "sym" in PARTS:
        check_sym()
    if "rules" in PARTS:
        check_rules()
    if "stageA" in PARTS:
        check_stageA()
    nfail = sum(1 for _, ok in RESULTS if not ok)
    print(f"\n{len(RESULTS) - nfail} passed, {nfail} failed of {len(RESULTS)} checks; {time.time() - t0:.0f} s")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
