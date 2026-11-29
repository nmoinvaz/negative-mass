"""Quadrature side of the weight-8 reduction (issue #378): every generator of order9_reduce_mv.py at the nodes of order4.py's panel quadrature (the nodes of #316's masters), and the
master integrals <m> = int_0^{pi/2} m dtheta of every even monomial m of weight <= 8, saved as strings.

Definitions that share nothing with the exact tables of order9_reduce_mv.py (its derivative laws DER, its values VAL at pi/2, its A_n B_n polynomials AB):
  A_n + i B_n = Li_n(-e^{2 i th}) = clcos(n, a) - i clsin(n, a),  a = pi - 2 th = 2 atan(1/u);  C = clsin(2, a);  D3 = A_3 + eta(3);  G4 = B_4 + 2 eta(3) th;  G5 = A_5 + eta(5);
  G6 = B_6;  G7 = A_7 + eta(7);  G8 = B_8;  K2 = int_0^th lt^2;  S_{n,p}(-z) = S_{n,p}(1) - int_th^{pi/2} 2 i S_{n-1,p}(-z) dth with S_{0,p} = (-f)^p/p!, f = ln(1 + z),
  S_{n,p}(1) = zeta(n + 1, 1^(p-1)) from the iterated-integral evaluator of order8_masters_mzv.py.
The direct evaluators (`direct_gens`) use only mpmath's clcos, clsin and mp.quad of the integral representation of the Nielsen functions.

    python3 order9_reduce_num.py values --grid=N,wnum,wden,V,dps --out=FILE.json [--wmax=8] [--mutate=NAME]
MUTATE names break one step on purpose (nd_*: a node step; the others reach the exact tables through order9_reduce_mv.setup)."""
import json
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import order8 as o8  # noqa: E402
import order9_reduce_mv as X  # noqa: E402
import order9_reduce_mzv as M  # noqa: E402

PanelK = o8.PanelK
MUTATE = None
EGRID = (40, (1, 2), 18, 100)
NIELSEN = {"P12": (1, 2), "P13": (1, 3), "Q13": (1, 3), "P22": (2, 2), "Q22": (2, 2), "P14": (1, 4), "Q14": (1, 4), "P23": (2, 3), "Q23": (2, 3), "P32": (3, 2), "Q32": (3, 2)}
NIEL_FUNCS = [(1, 2), (1, 3), (2, 2), (1, 4), (2, 3), (3, 2)]


def setup(mutate=None):
    global MUTATE
    MUTATE = mutate


def eta(n):
    return (1 - mp.mpf(2) ** (1 - n)) * mp.zeta(n)


def nielsen_one(n, p):
    """S_{n,p}(1) = zeta(n + 1, 1^(p-1)) (real)"""
    return M.mzv_numeric((n + 1,) + (1,) * (p - 1))


# ---------------------------------------------------------------- direct evaluators (mpmath only)
_NCACHE = {}


def direct_nielsen(n, p, theta):
    key = (n, p, mp.nstr(theta, 60), mp.mp.dps, MUTATE)
    if key not in _NCACHE:
        _NCACHE[key] = _direct_nielsen(n, p, theta)
    return _NCACHE[key]


def _direct_nielsen(n, p, theta):
    return _nielsen_x(n, p, -mp.expjpi(2 * theta / mp.pi))


def _nielsen_x(n, p, x):
    """S_{n,p}(x) from (-1)^(n+p-1)/((n-1)! p!) int_0^1 ln^(n-1)(t) ln^p(1 - x t) dt/t, x = -e^{2 i theta} on the unit circle"""
    sgn = (-1) ** (n + p - 1)
    f = lambda t: mp.log(t) ** (n - 1) * mp.log(1 - x * t) ** p / t  # noqa: E731
    return sgn * mp.quad(f, [0, mp.mpf(1) / 2, 1]) / (mp.factorial(n - 1) * mp.factorial(p))


def direct_K2(theta):
    return mp.quad(lambda t: mp.log(2 * mp.cos(t)) ** 2, [0, theta])


def direct_gens(theta, lt_ok=True):
    """every generator of the ring and the holomorphic building blocks at theta (0 < theta <= pi/2) from mpmath alone"""
    a = mp.pi - 2 * theta
    g = {"th": theta}
    if lt_ok:
        g["lt"] = mp.log(2 * mp.cos(theta))
    g["C"] = mp.clsin(2, a)
    g["D3"] = mp.clcos(3, a) + eta(3)
    g["G4"] = -mp.clsin(4, a) + 2 * eta(3) * theta
    g["G5"] = mp.clcos(5, a) + eta(5)
    g["G6"] = -mp.clsin(6, a)
    g["G7"] = mp.clcos(7, a) + eta(7)
    g["G8"] = -mp.clsin(8, a)
    g["K2"] = direct_K2(theta)
    for (n, p) in NIEL_FUNCS:
        S = direct_nielsen(n, p, theta)
        g[f"P{n}{p}"] = S.real
        if f"Q{n}{p}" in X.GI:
            g[f"Q{n}{p}"] = S.imag
    return g


def direct_holo_s(s, names=None):
    """as direct_holo at theta = pi/2 - s, built from s itself (a = 2 s, x = e^{-2 i s}) so nothing cancels as s -> 0"""
    out = {"f": mp.log(-mp.expm1(-2j * s))}
    for n in range(2, 9):
        if names is None or f"L{n}" in names:
            out[f"L{n}"] = mp.mpc(mp.clcos(n, 2 * s), -mp.clsin(n, 2 * s))
    for (n, p) in NIEL_FUNCS:
        if names is None or f"S{n}{p}" in names:
            key = (n, p, "s", mp.nstr(s, 60), mp.mp.dps, MUTATE)
            if key not in _NCACHE:
                _NCACHE[key] = _nielsen_x(n, p, mp.expj(-2 * s))
            out[f"S{n}{p}"] = _NCACHE[key]
    return out


def direct_holo(theta, names=None):
    """the holomorphic building blocks at x = -e^{2 i theta} (complex numbers) from mpmath alone: f = ln(1 + z), L_n = Li_n(x), S_{n,p}(x)"""
    a = mp.pi - 2 * theta
    z = mp.expjpi(2 * theta / mp.pi)
    out = {"f": mp.log(1 + z)}
    for n in range(2, 9):
        if names is None or f"L{n}" in names:
            out[f"L{n}"] = mp.mpc(mp.clcos(n, a), -mp.clsin(n, a))
    for (n, p) in NIEL_FUNCS:
        if names is None or f"S{n}{p}" in names:
            out[f"S{n}{p}"] = direct_nielsen(n, p, theta)
    return out


def direct_one(name, theta):
    """one generator of the ring at theta from mpmath alone"""
    a = mp.pi - 2 * theta
    if name == "th":
        return theta
    if name == "lt":
        return mp.log(2 * mp.cos(theta))
    if name == "C":
        return mp.clsin(2, a)
    if name == "D3":
        return mp.clcos(3, a) + eta(3)
    if name == "G4":
        return -mp.clsin(4, a) + 2 * eta(3) * theta
    if name == "G5":
        return mp.clcos(5, a) + eta(5)
    if name == "G6":
        return -mp.clsin(6, a)
    if name == "G7":
        return mp.clcos(7, a) + eta(7)
    if name == "G8":
        return -mp.clsin(8, a)
    if name == "K2":
        return direct_K2(theta)
    n, p = int(name[1]), int(name[2:])
    S = direct_nielsen(n, p, theta)
    return S.real if name[0] == "P" else S.imag


def consts(dps):
    with mp.workdps(dps):
        return {"pi": mp.pi, "z3": mp.zeta(3), "z5": mp.zeta(5), "z7": mp.zeta(7), "z53": M.mzv_numeric((5, 3))}


def poly_eval(poly, gv, cv):
    """an exact polynomial of order9_reduce_mv at the generator values gv (name -> number) and constants cv"""
    tot = mp.mpf(0)
    for k, v in poly.items():
        t = mp.mpf(v.numerator) / v.denominator
        for i, e in enumerate(k[:X.NG]):
            if e:
                t *= gv[X.GEN[i][0]] ** e
        for i, e in enumerate(k[X.NG:]):
            if e:
                t *= cv[X.CONST[i][0]] ** e
        tot += t
    return tot


# ---------------------------------------------------------------- the nodes
class Nodes9:
    def __init__(self, grid, verbose=True):
        N, (wn, wd), V, dps = grid
        t0 = time.time()
        self.dps = dps
        B = PanelK(N, mp.mpf(wn) / wd, V)
        self.B = B
        g = B.grid
        flat = lambda a: [x for row in a for x in row]  # noqa: E731
        self.flat = flat
        q = mp.ln2
        ell = g(lambda p, i: -B.l[p][i] / 2)
        th = g(lambda p, i: mp.atan(B.u[p][i]))
        a2 = g(lambda p, i: 2 * mp.atan(1 / B.u[p][i]))
        dth = g(lambda p, i: B.v[p][i] / B.u[p][i])                       # dtheta = (v/u) dv
        lt = g(lambda p, i: ell[p][i] + q)
        z3, z5, z7 = mp.zeta(3), mp.zeta(5), mp.zeta(7)
        sgn6 = -1 if MUTATE == "nd_G6" else 1
        gen = {"lt": lt, "th": th}
        gen["C"] = g(lambda p, i: mp.clsin(2, a2[p][i]))
        gen["D3"] = g(lambda p, i: mp.clcos(3, a2[p][i]) + eta(3))
        gen["G4"] = g(lambda p, i: -mp.clsin(4, a2[p][i]) + 2 * eta(3) * th[p][i])
        gen["G5"] = g(lambda p, i: mp.clcos(5, a2[p][i]) + eta(5))
        gen["G6"] = g(lambda p, i: -sgn6 * mp.clsin(6, a2[p][i]))
        gen["G7"] = g(lambda p, i: mp.clcos(7, a2[p][i]) + eta(7))
        gen["G8"] = g(lambda p, i: -mp.clsin(8, a2[p][i]))
        Lc2 = B.cum_left(g(lambda p, i: ell[p][i] ** 2 * dth[p][i]))
        gen["K2"] = g(lambda p, i: Lc2[p][i] + q * gen["C"][p][i] - q**2 * th[p][i])
        if verbose:
            print(f"  clausen generators and K2 {time.time() - t0:.0f} s", flush=True)
        # Nielsen functions: S_{n,p}(th) = S_{n,p}(1) - int_th^{pi/2} 2 i S_{n-1,p} dth, S_{0,p} = (-f)^p/p!
        fz = g(lambda p, i: mp.mpc(lt[p][i], th[p][i]))
        S = {}
        sg = -1 if MUTATE == "nd_S22" else 1
        for (n, p) in sorted(NIEL_FUNCS, key=lambda t: t[0]):
            if n == 1:
                src = g(lambda pp, i: (-fz[pp][i]) ** p / mp.factorial(p))
            else:
                src = S[(n - 1, p)]
            one = nielsen_one(n, p)
            sign = sg if (n, p) == (2, 2) else 1
            Fre = g(lambda pp, i: (-2 * src[pp][i].imag) * dth[pp][i])                  # Re(2 i s) = -2 Im s
            Fim = g(lambda pp, i: (2 * src[pp][i].real) * dth[pp][i])
            cr, _ = B.cum_right(Fre)
            ci, _ = B.cum_right(Fim)
            S[(n, p)] = g(lambda pp, i: mp.mpc(one - sign * cr[pp][i], -sign * ci[pp][i]))
        for name, (n, p) in NIELSEN.items():
            gen[name] = g(lambda pp, i: S[(n, p)][pp][i].real if name[0] == "P" else S[(n, p)][pp][i].imag)
        self.S = S
        self.gen = {k: flat(v) for k, v in gen.items()}
        self.W = flat(g(lambda p, i: B.half * B.wend[i] * dth[p][i]))
        self.M = len(self.W)
        self.pw = {}
        self.cv = consts(dps)
        if verbose:
            print(f"nodes ready ({B.P} panels, {self.M} nodes) {time.time() - t0:.0f} s", flush=True)

    def power(self, name, e):
        key = (name, e)
        if key not in self.pw:
            if e == 1:
                self.pw[key] = self.gen[name]
            else:
                a = self.power(name, e - 1)
                self.pw[key] = [x * y for x, y in zip(a, self.gen[name])]
        return self.pw[key]

    def monoval(self, m):
        arr = None
        for i, e in enumerate(m):
            if e:
                pa = self.power(X.GEN[i][0], e)
                arr = pa if arr is None else [x * y for x, y in zip(arr, pa)]
        return arr

    def integral(self, arr):
        return mp.fdot(self.W, arr) if arr is not None else mp.fdot(self.W, [mp.mpf(1)] * self.M)

    def master(self, m):
        return self.integral(self.monoval(m))

    def at_node(self, j):
        """generator values at flat node j"""
        return {k: v[j] for k, v in self.gen.items()}


def all_masters(wmax=8):
    """the even monomials (exponent tuples over GEN) of weight <= wmax of the extended ring"""
    out = []
    for w in range(wmax + 1):
        out += [m for m in X.gen_monomials(w) if sum(p * e for p, e in zip(X.PAR, m)) % 2 == 0]
    return out


def compute(grid, wmax, out):
    mp.mp.dps = 60
    t0 = time.time()
    dps = grid[3]
    with mp.workdps(dps):
        nd = Nodes9(grid)
        res = {}
        for m in all_masters(wmax):
            res[X.master_name(m)] = mp.nstr(nd.master(m), dps - 5, min_fixed=-1000, max_fixed=1000)
        res["_grid"] = [grid[0], list(grid[1]), grid[2], grid[3]]
        res["_nodes"] = [{"j": j, **{k: mp.nstr(v[j], dps - 5, min_fixed=-1000, max_fixed=1000) for k, v in nd.gen.items()}} for j in [nd.M * k // 10 for k in (1, 3, 5, 6)]]
        res["_last"] = {k: mp.nstr(v[-1], dps - 5, min_fixed=-1000, max_fixed=1000) for k, v in nd.gen.items()}
        json.dump(res, open(out, "w"))
    print(f"saved {len(res) - 3} masters to {out} ({time.time() - t0:.0f} s)")
    return res


def main(argv):
    kv = dict(a.split("=", 1) for a in argv[1:] if "=" in a)
    setup(kv.get("--mutate"))
    X.setup(None)
    if argv[0] == "values":
        g = kv.get("--grid", "40,1,2,18,100").split(",")
        grid = (int(g[0]), (int(g[1]), int(g[2])), int(g[3]), int(g[4]))
        compute(grid, int(kv.get("--wmax", 8)), kv["--out"])


if __name__ == "__main__":
    main(sys.argv[1:])
