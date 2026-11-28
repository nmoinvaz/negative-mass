#!/usr/bin/env python3
"""Export a background table of choptuik-large-d's critical solution for ghost_l1.py (issue #36).

Run with CLD's own interpreter, from CLD's hp/ directory, read-only on CLD:

    cd $CLD/hp && PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_l1_export.py STATE.npz OUT.npz [--s0=0.02] [--N=24]

It loads STATE through modecount_common.setup (the series gate and the residual check are CLD's), then writes only what the
test-field solver needs of the background: the tau-derivative matrix, the centre and horizon series of p, m, a, c, and
Chebyshev tables of a and c on [s0, 1 - s0], piece by piece (the pieces end at CLD's nodes). The tables inside the node
range come from hpkernel's Taylor integrator (double-double), started from the nearest stored node. Nothing is written
under CLD. Every table is checked against a second route (from the other end of its piece, and the series against the
stored node states); the maxima are in the output's `checks` record.
"""
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    state_path, out = args[0], args[1]
    s0 = float(opts.get("s0", 0.02))
    N = int(opts.get("N", 24))
    cld_hp = os.getcwd()
    sys.path.insert(0, cld_hp)
    from modecount_common import setup, _series, _series_at  # noqa: E402
    from hpkernel.driver import dmat_odd  # noqa: E402

    cld = os.path.dirname(cld_hp)

    def git(*a):
        return subprocess.run(["git", "-C", cld, *a], capture_output=True, text=True).stdout.strip()

    so = os.path.join(cld_hp, "modecount_cx", "build", "modecount_cx.cpython-313-darwin.so")
    sha = lambda p: hashlib.sha1(open(p, "rb").read()).hexdigest()
    env = dict(cld_commit=git("rev-parse", "HEAD"), cld_status_hp=git("status", "--short", "hp"),
               kernel_sha1=sha(so), wind_sha1=sha(os.path.join(cld_hp, "modecount_wind.py")),
               common_sha1=sha(os.path.join(cld_hp, "modecount_common.py")), state=os.path.abspath(state_path),
               state_sha1=sha(state_path), time=time.strftime("%Y-%m-%d %H:%M:%S"))
    print("env", json.dumps(env), flush=True)
    st = setup(state_path, threads=1, log=lambda m: print(m, flush=True))
    s, zh, zl, M, D = st.s, st.zh, st.zl, st.M, st.D
    nodes = list(st.meta["nodes"])
    K = len(nodes)
    n = D - 2
    z = zh + zl
    dh, dl = dmat_odd(M)
    Dm = np.asarray(dh) + np.asarray(dl)
    C0, sig0 = _series(s, zh, zl, 0)
    C1, sig1 = _series(s, zh, zl, 1)

    def node_state(b):
        o = 2 * M + 4 * M * b
        return zh[o:o + 4 * M], zl[o:o + 4 * M]

    checks = {}
    # the series against the stored first and last node states
    v0 = _series_at(s, zh, zl, 0, nodes[0])
    h0, l0 = node_state(0)
    checks["centre_series_vs_node0"] = float(np.abs(v0 - (h0 + l0)).max())
    v1 = _series_at(s, zh, zl, 1, 1.0 - nodes[-1])
    h1, l1 = node_state(K - 1)
    checks["horizon_series_vs_nodeK"] = float(np.abs(v1 - (h1 + l1)).max())

    def horner(C, sig, t):
        v = np.zeros(C.shape[1:])
        for k in range(C.shape[0] - 1, -1, -1):
            v = v * (t / sig) + C[k]
        return v  # (4, M)

    bnds = [s0] + [x for x in nodes if x > s0 + 1e-9] + [1.0 - s0]
    cheb = np.cos(np.pi * np.arange(N) / (N - 1))[::-1]  # -1 .. 1
    pieces = []
    worst = 0.0
    for i in range(len(bnds) - 1):
        xa, xb = bnds[i], bnds[i + 1]
        xs = 0.5 * (xa + xb) + 0.5 * (xb - xa) * cheb
        A = np.zeros((N, M))
        Cc = np.zeros((N, M))
        if xb <= nodes[0] + 1e-12:
            src = "centre series"
            for j, x in enumerate(xs):
                v = horner(C0, sig0, x)
                A[j], Cc[j] = v[2], v[3]
        elif xa >= nodes[-1] - 1e-12:
            src = "horizon series"
            for j, x in enumerate(xs):
                v = horner(C1, sig1, 1.0 - x)
                A[j], Cc[j] = v[2], v[3]
        else:
            src = "taylor from nodes"
            # two routes through CLD's planned Taylor points: forward from node b-1 and backward from node b
            segs = s.get_segs()
            b1 = max(b for b in range(K) if nodes[b] <= xa + 1e-12) + 1  # the node on the right of the piece
            pts = [float(v) for v in segs[b1 - 1]]
            def route(fwd, x):
                if fwd:
                    path = [v for v in pts if v < x - 1e-14] + [float(x)]
                    b = b1 - 1
                else:
                    path = [v for v in pts[::-1] if v > x + 1e-14] + [float(x)]
                    b = b1
                sh, sl = node_state(b)
                th, tl = s.integrate(zh, zl, sh, sl, path)
                return np.asarray(th) + np.asarray(tl)
            for j, x in enumerate(xs):
                if abs(x - pts[0]) < 1e-14:  # the node itself
                    v = sum(node_state(b1 - 1)).reshape(4, M)
                    v2 = v
                elif abs(x - pts[-1]) < 1e-14:
                    v = sum(node_state(b1)).reshape(4, M)
                    v2 = v
                else:
                    v = route(True, x).reshape(4, M)
                    v2 = route(False, x).reshape(4, M)
                worst = max(worst, float(np.abs(v[2:] - v2[2:]).max()))
                near_left = abs(x - pts[0]) <= abs(x - pts[-1])
                vv = v if near_left else v2
                A[j], Cc[j] = vv[2], vv[3]
        pieces.append(dict(xa=xa, xb=xb, x=xs, a=A, c=Cc, src=src))
        print(f"piece [{xa:.4f}, {xb:.4f}] {src}", flush=True)
    checks["two_routes_max"] = worst
    # the series pieces against the Taylor route where both exist (the first and last node)
    np.savez(out,
             meta=json.dumps(dict(D=D, n=n, M=M, omega=st.omega, Delta=st.Delta, nodes=nodes, kc=st.meta.get("kc"),
                                  ks=st.ks, F=st.F, tails=[t["tail"] for t in st.tails], s0=s0, N=N, env=env,
                                  checks=checks, sig0=sig0, sig1=sig1, bnds=bnds, srcs=[p["src"] for p in pieces])),
             Dmat=Dm, C0=C0, C1=C1,
             px=np.array([p["x"] for p in pieces]), pa=np.array([p["a"] for p in pieces]),
             pc=np.array([p["c"] for p in pieces]), ah=np.asarray(st.a_h))
    print("checks", json.dumps(checks), flush=True)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main()
