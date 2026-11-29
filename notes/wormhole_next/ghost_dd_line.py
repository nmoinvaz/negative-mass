#!/usr/bin/env python3
"""Zeros of the determinant on the symmetry line Im lambda = omega (issue #350).

    PYTHONDONTWRITEBYTECODE=1 $CLD/.venv/bin/python ghost_dd_line.py STATE.npz --ell=2 --lo=-2.5 --hi=-0.4451 --h=0.1
                                                                       [--data=DIR --tag=TAG] [--tol=1e-12] [--threads=2] [--kt=N] [--qy] [--mutate=NAME] [--poleshift=X]

The map lambda -> conj(lambda) + 2 i omega fixes the line. If the determinant obeys det(conj(lambda) + 2 i omega) = c(lambda) conj(det(lambda))
with a smooth phase factor c, the raw determinant has a smooth phase mod pi along the line and a simple zero or pole is a jump of pi in it.
The script (1) evaluates ln|det| and arg det on the grid, (2) fits the phase drift s = median of wrap_pi(Delta arg) / h and checks that every other
step stays within 0.2 rad of it (else exit 1: the premise fails), (3) lists the steps with a jump of pi, assigns the ones that hold a candidate
horizon pole of the line to that pole, and refines every other one by the Illinois method on f = |det| cos(arg - theta(x)), theta the drift
line, to --tol: those are the zeros. An odd total of jumps is not the count; the count of the box is `ghost_dd.py --count`.
Evaluations are cached in DIR/TAG_raw.jsonl (a rerun appends nothing it has).
"""
import cmath
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ghost_dd as G  # noqa: E402

G.boot()


def wrap(x, period=2 * math.pi):
    return math.remainder(x, period)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    from modecount_common import setup, horizon_poles
    st = setup(args[0], threads=int(opts.get("threads", 2)), log=lambda m: None)
    ell = int(opts.get("ell", 2))
    kt = int(opts["kt"]) if "kt" in opts else None
    gd = G.make_gd(st, int(opts.get("threads", 2)), kt=kt)
    det = G.Det(st, gd, ell, True if "qy" in opts else None, G.MUT[opts["mutate"]] if "mutate" in opts else 0)
    w = st.omega
    lo, hi, h = float(opts["lo"]), float(opts["hi"]), float(opts.get("h", 0.1))
    tol = float(opts.get("tol", 1e-12))
    poles = sorted(p.real for _, p in horizon_poles(st) if abs(p.imag - w) < 1e-9 and lo < p.real < hi)
    poles = [p + float(opts.get("poleshift", 0.0)) for p in poles]       # --poleshift=X: a mutation, the candidate list moved by X
    cache = {}
    path = None
    if "data" in opts:
        os.makedirs(opts["data"], exist_ok=True)
        path = os.path.join(opts["data"], f"{opts['tag']}_raw.jsonl")
        if os.path.exists(path):
            for line in open(path):
                r = json.loads(line)
                cache[(r["re"], r["im"])] = r
    fo = open(path, "a") if path else None
    print(f"D {st.D:g} M {st.M} ell {ell} omega {w:.9f} kt {kt or st.meta.get('kt', 36)}: line Im = omega, Re in ({lo}, {hi}), step {h}; "
          f"candidate poles on it: " + ", ".join(f"{p:+.6f}" for p in poles), flush=True)

    def ev(re):
        key = (float(re), float(w))
        if key not in cache:
            t = time.time()
            la, arg, pmin, pmax = det(key[0], key[1])
            cache[key] = dict(re=key[0], im=key[1], lnabs=la, arg=arg, pmin=pmin, pmax=pmax, sec=round(time.time() - t, 2))
            if fo:
                fo.write(json.dumps(cache[key]) + "\n")
                fo.flush()
        return cache[key]

    n = int(round((hi - lo) / h))
    xs = [lo + i * h for i in range(n + 1)]
    rs = []
    for x in xs:
        r = ev(x)
        rs.append(r)
        print(f"  {x:+.6f} ln|det| {r['lnabs']:+.5f} arg det {r['arg']:+.6f}", flush=True)
    d = [wrap(b["arg"] - a["arg"], math.pi) for a, b in zip(rs, rs[1:])]             # mod pi
    s = sorted(d)[len(d) // 2] / h
    dev = max(abs(wrap(x - s * h, math.pi)) for x in d)
    print(f"phase drift {s:+.4f} rad per unit Re (mod pi); largest deviation of a step from it {dev:.3f} rad", flush=True)
    theta0 = rs[0]["arg"]

    def f(x):
        r = ev(x)
        return math.exp(min(r["lnabs"] - rs[0]["lnabs"], 600.0)) * math.cos(r["arg"] - theta0 - s * (x - xs[0]))

    jumps = []
    for i, (a, b) in enumerate(zip(rs, rs[1:])):
        if abs(wrap(b["arg"] - a["arg"] - s * h)) > math.pi / 2:
            jumps.append(i)
    zeros, held = [], []
    for i in jumps:
        a, b = xs[i], xs[i + 1]
        p = [q for q in poles if a < q < b]
        if p:
            held.append((a, b, p[0]))
            print(f"jump of pi in ({a:+.4f}, {b:+.4f}): the candidate pole {p[0]:+.10f}", flush=True)
            continue
        fa, fb, side = f(a), f(b), 0
        for _ in range(200):                       # Illinois
            c = (a * fb - b * fa) / (fb - fa)
            fc = f(c)
            if fc * fb > 0:
                b, fb = c, fc
                if side == -1:
                    fa /= 2
                side = -1
            else:
                a, fa = c, fc
                if side == 1:
                    fb /= 2
                side = 1
            if abs(b - a) < tol or fc == 0:
                break
        z = (a + b) / 2
        zeros.append(z)
        print(f"jump of pi in ({xs[i]:+.4f}, {xs[i + 1]:+.4f}): a zero on the line at {z:.13f} + i omega ({w:.9f}), bracket {abs(b - a):.1e}, ln|det| there {ev(z)['lnabs']:+.3f}", flush=True)
    missed = [p for p in poles if not any(a < p < b for a, b, _ in held)]
    print(f"{len(jumps)} jumps of pi: {len(held)} at candidate poles ({len(poles)} on the line in the range), {len(zeros)} zeros"
          + (f"; poles without a jump: {missed}" if missed else ""), flush=True)
    ok = dev < 0.2 and not missed
    print(f"exit {0 if ok else 1}", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
