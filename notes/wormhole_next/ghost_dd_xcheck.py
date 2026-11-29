#!/usr/bin/env python3
"""Cross-check of the Rust double-double blocks against #36's float64 code (ghost_l1.py, imported read-only) on the same equations.

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_xcheck.py STATE.npz BG.npz --ell=1 [--kt=60] [--lam=-0.2,0.3]
                                                                         [--mutate=NAME] [--blocks=2,5,8]

BG.npz is #36's background table of the same state (`ghost_l1_export.py`, raw I36-mac/bg). Two comparisons, for random complex
input vectors (all harmonics, not only the smooth ones):
  Taylor blocks: the Rust block (q, y) at the end of a segment against DOP853 (rtol 1e-13) on the (q, y) system
    x q_x = y, y_x = N_p / (x (x - c)) + N_m / (x (x + c)) with p, m = (y +- (x / c)(T q + y)) / 2 (ghost_l1.rhs);
  the centre block: the Rust block from a random q_l at x = nodes[0] against ghost_l1's Frobenius start (`Solver.start(0, lam)`, K = 48
    terms from the numerical Laurent coefficients, at s0 = nodes[0], which must equal the state's first node).
The two share the equations and nothing else: the series and the Taylor steps (double-double, kt, kc) against the Frobenius start
and DOP853 (float64). At the state's own kt (36) the high harmonics of a random column are truncated in the Taylor steps (the
differences are then large for them); at kt = 60 they agree to the float64 side's accuracy. Exit 0 if the worst relative difference
is below --tol (default 1e-8).
"""
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402

G.boot()
import ghost_l1 as L1  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    from modecount_common import setup
    st = setup(args[0], threads=int(opts.get("threads", 2)), log=lambda m: None)
    kt = int(opts["kt"]) if "kt" in opts else None
    gd = G.make_gd(st, int(opts.get("threads", 2)), kt=kt)
    bg = L1.Bg(args[1])
    ell = int(opts.get("ell", 0))
    mutate = G.MUT[opts["mutate"]] if "mutate" in opts else 0
    lr, li = (float(v) for v in opts.get("lam", "-0.2,0.3").split(","))
    lam = lr + 1j * li
    M, K, nodes, segs = st.M, st.K, st.meta["nodes"], st.s.get_segs()
    T = bg.omega * bg.Dm + lam * np.eye(M)
    n, Lc = bg.n, ell * (ell + bg.n - 1)
    rng = np.random.default_rng(5)

    def dd(v):
        return (v.real.copy(), np.zeros(M), v.imag.copy(), np.zeros(M))

    def get(o):
        return [(np.asarray(a) + np.asarray(b)) + 1j * (np.asarray(c) + np.asarray(d)) for (a, b, c, d) in o]

    print(f"D {st.D} M {M} l {ell} kt {kt or st.meta.get('kt', 36)} lambda {lam} mutate {opts.get('mutate')}", flush=True)
    worst = 0.0
    for b in [int(v) for v in opts.get("blocks", "2,5,8").split(",")]:
        xs = segs[b - 1]
        x0, x1 = xs[0], xs[-1]
        q = rng.normal(size=M) + 1j * rng.normal(size=M)
        y = rng.normal(size=M) + 1j * rng.normal(size=M)

        def f(x, v):
            Y = v.reshape(2 * M, 1)
            c, a2 = bg.ac(x)
            dq, dy = L1.rhs(x, c, a2, T, n, Lc, Y[:M], Y[M:])
            return np.vstack([dq, dy]).ravel()

        sol = solve_ivp(f, (x0, x1), np.concatenate([q, y]).astype(complex), method="DOP853", rtol=1e-13, atol=1e-14)
        ref = sol.y[:, -1]
        qe, ye = get(gd.block_apply(st.zh, st.zl, lr, li, b, [dd(q), dd(y)], 1, ell, True, mutate))
        scale = np.abs(ref).max()
        d = max(np.abs(qe - ref[:M]).max(), np.abs(ye - ref[M:]).max()) / scale
        worst = max(worst, d)
        print(f"  Taylor block {b} ({x0} -> {x1}, {len(xs) - 1} steps): max |Rust - DOP853| / max|ref| = {d:.2e}", flush=True)
    # the centre block against the Frobenius start (columns = q_l = e_j)
    if abs(nodes[0] - bg.meta["s0"]) < 1e-12:
        sv = L1.Solver(bg, ell, K=48)
        Y0, _ = sv.start(0, lam)
        v = rng.normal(size=M) + 1j * rng.normal(size=M)
        qe, ye = get(gd.block_apply(st.zh, st.zl, lr, li, 0, [dd(v)], 1, ell, True, mutate))
        ref = (Y0 @ v) * nodes[0] ** ell   # ghost_l1's start omits the factor x^l of q = x^l (I + ...)
        d = max(np.abs(qe - ref[:M]).max(), np.abs(ye - ref[M:]).max()) / np.abs(ref).max()
        worst = max(worst, d)
        print(f"  centre block (x = {nodes[0]}) against the Frobenius start: max |Rust - f64| / max|f64| = {d:.2e}", flush=True)
    else:
        print(f"  centre block not compared: the first node {nodes[0]} is not the table's s0 {bg.meta['s0']}", flush=True)
    tol = float(opts.get("tol", 1e-8))
    print(f"worst {worst:.2e} (limit {tol:.0e}): {'ok' if worst < tol else 'FAILS'}", flush=True)
    sys.exit(0 if worst < tol else 1)


if __name__ == "__main__":
    main()
