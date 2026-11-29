"""The master integrals of issue #316: <lt^a th^j C^c D3^d K2^k K3^m N2^n> over (0, pi/2) at high precision by the panel quadrature of order4.py's PanelB
(the same nodes as the hierarchy, no hierarchy), saved as strings; and their identification (PSLQ) in the basis pi x (monomials of pi^2, zeta(3), zeta(5), zeta(7) of
the weight of the integrand).

    python3 order8_reduce_masters.py values --grid=N,wnum,wden,V,dps --out=FILE.json [--wmax=7]
    python3 order8_reduce_masters.py ident --in=FILE.json --out=FILE_ident.json [--digits=100]
"""
import itertools
import json
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8_reduce_num as nm  # noqa: E402
import order4 as o4  # noqa: E402

NAMES = ["lt", "u", "ui", "th", "C", "D3", "K2", "K3", "N2", "D4", "N3"]
WT = {"lt": 1, "th": 1, "C": 2, "D3": 3, "K2": 3, "K3": 4, "N2": 4}
PAR = {"lt": 0, "th": 1, "C": 1, "D3": 0, "K2": 1, "K3": 1, "N2": 0}


def key_of(ge):
    return ",".join(str(e) for e in ge)


def monomials(wmax=7):
    """exponent tuples (GN order) of the u-free monomials of weight <= wmax and even parity"""
    gens = list(WT)
    out = []
    ranges = [range(0, wmax // WT[g] + 1) for g in gens]
    for ex in itertools.product(*ranges):
        w = sum(WT[g] * e for g, e in zip(gens, ex))
        if w > wmax:
            continue
        if sum(PAR[g] * e for g, e in zip(gens, ex)) % 2:
            continue
        d = dict(zip(gens, ex))
        out.append(tuple(d.get(n, 0) for n in NAMES))
    return out


def weight(ge):
    return sum(WT.get(n, 0) * e for n, e in zip(NAMES, ge))


def compute(grid, wmax, out):
    N, wn, wd, V, dps = grid
    mp.mp.dps = 60
    t0 = time.time()
    with mp.workdps(dps):
        B = nm.PanelK(N, mp.mpf(wn) / wd, V)
        K2f = lambda a: o4.Lc2_poly(a) + mp.ln2 * mp.clsin(2, mp.pi - 2 * a) - mp.ln2**2 * a  # noqa: E731
        jn2 = mp.quad(K2f, [0, mp.pi / 2])
        nd = nm.Nodes8(B, jn=(jn2, mp.mpf(0)))
        # N2 tilde = N2 - c0, c0 = Jn2 - pi^4/160: the even generator with the nice Fourier series (the c0 terms cancel in G8: Q = 0, see the note)
        c0 = jn2 - mp.pi**4 / 160
        nd.gen["N2"] = [x - c0 for x in nd.gen["N2"]]
        nd.pw = {}
        print(f"nodes ready ({B.P} panels, {nd.M} nodes) {time.time() - t0:.0f} s", flush=True)
        res = {}
        for ge in monomials(wmax):
            arr = nd.monoval(ge, NAMES)
            val = nd.integral(arr) if arr is not None else nd.integral([mp.mpf(1)] * nd.M)
            res[key_of(ge)] = mp.nstr(val, dps - 5, min_fixed=-1000, max_fixed=1000)
        res["_grid"] = list(grid)
        json.dump(res, open(out, "w"))
    print(f"saved {len(res) - 1} masters to {out} ({time.time() - t0:.0f} s)")


def basis(w):
    """products of pi^2, zeta(3), zeta(5), zeta(7) of weight w: list of (name, exponent tuple (a, b, c, d))"""
    out = []
    for d in range(0, w // 7 + 1):
        for c in range(0, (w - 7 * d) // 5 + 1):
            for b in range(0, (w - 7 * d - 5 * c) // 3 + 1):
                rest = w - 7 * d - 5 * c - 3 * b
                if rest % 2 == 0:
                    out.append((rest // 2, b, c, d))
    return out


def bvalue(ex, dps):
    a, b, c, d = ex
    return mp.pi ** (2 * a) * mp.zeta(3) ** b * mp.zeta(5) ** c * mp.zeta(7) ** d


def ident(infile, outfile, digits=100):
    data = json.load(open(infile))
    mp.mp.dps = digits + 30
    res = {}
    for k, vs in data.items():
        if k.startswith("_"):
            continue
        ge = tuple(int(x) for x in k.split(","))
        w = weight(ge)
        v = mp.mpf(vs)
        if abs(v) < mp.mpf(10) ** (-(digits - 8)):
            res[k] = {"zero": True}
            continue
        bs = basis(w)
        if not bs:
            res[k] = None if abs(v) > mp.mpf(10) ** (-digits) else {"zero": True}
            continue
        vec = [v / mp.pi] + [bvalue(b, digits) for b in bs]
        rel = mp.pslq(vec, tol=mp.mpf(10) ** (-(digits - 10)), maxcoeff=10**15, maxsteps=10**6)
        if rel is None or rel[0] == 0:
            res[k] = None
            continue
        # value/pi = -sum rel[i] b_i / rel[0]
        res[k] = {"weight": w, "den": int(rel[0]), "coef": {str(b): int(-r) for b, r in zip(bs, rel[1:]) if r != 0}}
    json.dump(res, open(outfile, "w"), indent=1)
    nf = sum(1 for v in res.values() if v is None)
    print(f"identified {len(res) - nf} of {len(res)}; not found: {[k for k, v in res.items() if v is None][:20]}")


if __name__ == "__main__":
    args = sys.argv[1:]
    part = args[0]
    kv = dict(a.split("=", 1) for a in args[1:] if "=" in a)
    if part == "values":
        g = [int(x) for x in kv.get("--grid", "40,1,2,18,100").split(",")]
        compute(tuple(g), int(kv.get("--wmax", 7)), kv["--out"])
    elif part == "ident":
        ident(kv["--in"], kv["--out"], int(kv.get("--digits", 100)))


def master_expr(entry):
    """sympy expression of a master from an identification entry: pi * sum coef/den * b"""
    import sympy as sp
    if entry is None:
        return None
    if entry.get("zero"):
        return sp.Integer(0)
    pi, z3, z5, z7 = sp.Symbol("pi_"), sp.Symbol("z3"), sp.Symbol("z5"), sp.Symbol("z7")
    out = 0
    for b, c in entry["coef"].items():
        a, bb, cc, dd = eval(b)
        out += sp.Rational(c, entry["den"]) * pi ** (2 * a) * z3**bb * z5**cc * z7**dd
    return pi * out
