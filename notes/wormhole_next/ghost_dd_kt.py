#!/usr/bin/env python3
"""The constraint T q + y - c (p - m) / x along the Taylor blocks of a state, against the Taylor order kt (issue #350).

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_kt.py STATE.npz --out=RAW/results/kt_constraint_D4_M64.jsonl
                                                                  [--kts=36,48,60] [--lam=-0.2,0.3] [--threads=2]

For each kt and each Taylor block b: a random complex (q, y) start (all harmonics), mapped to (p, m) = (y +- (x / c)(T q + y)) / 2 at
the block's first point; the crate's (p, m) form integrates it, and so does its (q, y) form from (q, y). The constraint at the end,
|T q_e + y_e - (c_e / x_e)(p_e - m_e)|, is zero for an exact flow (its x derivative vanishes identically given x c_x = G) and measures
the truncation of the Taylor series for the unit-vector columns of the matrix, whose high harmonics grow like (omega k h)^j / j!.
One JSON line per (kt, block): the block's end point, steps, the constraint relative to max |y_e|, and |y_e(q,y) - y_e(p,m)|.
"""
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402

G.boot()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    from modecount_common import setup
    from hpkernel.driver import dmat_odd
    st = setup(args[0], threads=int(opts.get("threads", 2)), log=lambda m: None)
    lr, li = (float(v) for v in opts.get("lam", "-0.2,0.3").split(","))
    M, K = st.M, st.K
    segs = st.s.get_segs()
    z = np.asarray(st.zh) + np.asarray(st.zl)
    dh, dl = dmat_odd(M)
    T = st.omega * (np.asarray(dh) + np.asarray(dl)) + (lr + 1j * li) * np.eye(M)
    rng = np.random.default_rng(3)
    start = {b: (rng.normal(size=M) + 1j * rng.normal(size=M), rng.normal(size=M) + 1j * rng.normal(size=M)) for b in range(1, K)}

    def dd(v):
        return (v.real.copy(), np.zeros(M), v.imag.copy(), np.zeros(M))

    def get(o):
        return [(np.asarray(a) + np.asarray(b)) + 1j * (np.asarray(c) + np.asarray(d)) for (a, b, c, d) in o]

    def cnode(i):
        return 2 * M + 4 * M * i

    os.makedirs(os.path.dirname(os.path.abspath(opts["out"])), exist_ok=True)
    out = open(opts["out"], "a")
    for kt in (int(v) for v in opts.get("kts", "36,48,60").split(",")):
        gd = G.make_gd(st, int(opts.get("threads", 2)), kt=kt)
        for b in range(1, K):
            xs = segs[b - 1]
            x0, xe = xs[0], xs[-1]
            cs_, ce = z[cnode(b - 1) + 3 * M:cnode(b - 1) + 4 * M], z[cnode(b) + 3 * M:cnode(b) + 4 * M]
            q, y = start[b]
            t0 = time.time()
            qe, ye = get(gd.block_apply(st.zh, st.zl, lr, li, b, [dd(q), dd(y)], 1, 0, True, 0))
            B = (x0 / cs_) * (T @ q + y)
            pe, me = get(gd.block_apply(st.zh, st.zl, lr, li, b, [dd((y + B) / 2), dd((y - B) / 2)], 1, 0, False, 0))
            C = T @ qe + ye - (ce / xe) * (pe - me)
            rec = dict(D=st.D, M=M, kt=kt, block=b, x0=x0, x1=xe, steps=len(xs) - 1, lam=[lr, li],
                       constraint=float(np.abs(C).max() / np.abs(ye).max()), dy=float(np.abs(ye - (pe + me)).max() / np.abs(ye).max()),
                       sec=round(time.time() - t0, 1))
            out.write(json.dumps(rec) + "\n")
            out.flush()
            print(f"kt {kt} block {b} x {x0} -> {xe} ({rec['steps']} steps): constraint {rec['constraint']:.2e}, y differs {rec['dy']:.1e}", flush=True)
    print("exit 0", flush=True)


if __name__ == "__main__":
    main()
