"""Order 10 of the matched expansion (matched.py, order3.py ... order9.py): Omega8 from G10 = 0 by method B, the structure of F at eps^9, and the checks of issue #440.

W^2 a^2 = s + Omega, s = 2(D - 3), eps = 1/s, Omega = Omega0 + Omega1 eps + Omega2 eps^2 + ..., R = r^s, l = ln R = -2 ln cos(theta).
The order equations are order8.py's, for k = 0 .. 10, with the new
  c_10 = Om0 l^9/9! + Om1 l^8/8! + ... + Om8 l + Om9 + l^10/7257600 + l^9/362880 - l^9/(362880 R)
(the coefficient of eps^10 of (1 + eps Om) e^{eps l} - (1/2 + eps)(1 - 1/R) e^{-eps l} - e^{-eps l}/(2R); check E0 derives it from the master equation).
G_k is affine in Omega_{k-2} with slope -4 pi: G2 = 0 gives Omega0, ..., G9 = 0 Omega7, **G10 = 0 gives Omega8**.
order9.py is imported, not copied (and through it order8.py and order4.py's PanelB): its table `cc9` (patched here to add m = 10), `PanelK`, the cached chain `omega_chain`
and the uncached `omega_chain_ref`, `run_B`, the W^2 readers, `refit_windows`, zeta(5,3) (`mzv2`, `zeta53`), the closed forms of Omega0 .. Omega6, the printed Omega6.
Omega0 .. Omega5 are planted at their closed forms (#26, #208, #220, #263), Omega6 against #282's computed value (430 digits) and its identified closed form, Omega7
against #315's computed value (593 digits) and its closed form, which is read from the displays of omega7.md (#315, derived again in #379) and not retyped.

The structure: F(eps) = exp(4 ln 2 eps)(1 + Omega0 eps + Omega1 eps^2 + ...) = 1 + f2 eps^2 + ...; f8 is ln 2-free by #315's identification, and
f9 = Omega8 + sum_{j<=7} Omega_j (4 ln 2)^(8-j)/(8-j)! + (4 ln 2)^9/9! (Omega0 .. Omega7 exact: closed forms) is PSLQ's target, in bases of ln 2-free monomials of
weight <= 9 (the 15 of order9.py and the five of weight 9: pi^6 zeta(3), pi^4 zeta(5), pi^2 zeta(7), zeta(3)^3, zeta(9); Zagier's dimension of weight 9 is 5, all products).

    python3 order10.py grid --grid=N,w,V,dps [--kmax=10]      (a development run of one grid; no gate)

Parts (the arguments of a run; the checks of omega8.md and of the raw README of #440 in parentheses):
    sym      E0, the table against the epsilon-expansion of the master equation, k <= 10
    cache    CACHE, the cached chain against the uncached chain on a small grid
    ckpt     CKPT, the chain with a checkpoint after each k, stopped and resumed, against order8.omega_chain (a run of record uses --ckpt-dir=DIR [--resume])
    struct   LN2 (order8.py's, f2 .. f6), TR6 and LN2b (order9.py's), TR7 (the printed Omega7 of omega7.md equals Omega7 from its f8 relation by exact algebra) and LN2c (f8 from the
             printed Omega7 is ln 2-free and equals the relation's f8)
    zv       ZV1 .. ZV4 (order9.py's, zeta(5,3)), ZV5 (no relation among the 20 constants of the ln 2-free basis), ZV6 (zeta(3), zeta(5), zeta(7), zeta(9) against direct sums)
    evals    the grids (--grids=G1,G2,B1,B2,B3 or --cgrids), --save=FILE.json
    values   PL0 .. PL7c, SL, RES, M8, RNG (--load=FILE.json,...; --ref282=FILE.json for PL6, --ref315=FILE.json for PL7)
    pslq     PQ(basis) and the real PSLQ of f9 in the bases F1 .. F8, F8m (ln 2-free) and X1, X2, X3 (with ln 2) (--bases=F8,X1 --no-real --no-planted --pslq-cap=D --save-rel=FILE)
    plant    writes --save=FILE.json: a planted f9 (a ln 2-free combination of the 18 monomials of weights 3 .. 9) as Omega8 of two "grids", for the structure controls
    closed8  ID8, ZL: the closed form of Omega8 from a PSLQ relation (--rel=FILE) against the grids, and zeros on the ln 2 monomials
    remainder R9, R10, X6 against #195's W^2 (--w2raw=inputs_w2_growthD.txt)
    table    the table of the bases (n, H, budget) for the raw README; --check=README.md compares it with the block between <!-- table --> and <!-- /table --> (TBL)
Mutations: --mutate=NAME (MUTATIONS below). Exit status 1 when a check fails.
"""
import json
import math
import os
import pickle
import random
import re
import sys
import tempfile
import time

import mpmath as mp
import sympy as sp
from sympy.parsing.sympy_parser import implicit_multiplication_application, parse_expr, standard_transformations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import order9 as o9  # noqa: E402

o8 = o9.o8
report, digits, nd = o8.report, o8.digits, o8.nd
O8_CHAIN = o8.omega_chain          # order8's cached chain, kept: --ckpt-dir replaces o8.omega_chain

MUTATIONS = ("wrong_h", "wrong_c6", "wrong_c7", "wrong_c8", "wrong_c9", "wrong_c10",
             "wrong_Om0", "wrong_Om1", "wrong_Om2", "wrong_Om3", "wrong_Om4", "wrong_Om5", "wrong_Om6", "wrong_Om7",
             "coarse_B", "short_tail", "stale_cache", "pslq_wrong_basis", "pslq_wrong_target", "wrong_Om8_series", "wrong_closed5", "wrong_closed6", "wrong_closed7",
             "ln2_leak", "f9_rel", "ln2_struct", "ln2_zl", "zeta53_wrong", "zeta9_wrong", "zv5_wrong", "md_f8_coeff", "stale_ckpt")
MUTATE = None
W2FILE = "w2_output.txt"
W2RAW = None
SAVE = None
LOAD = None
REF282 = None
REF315 = None
GRIDARG = None
GRIDSEL = None
CGRIDS_ON = False
KMAX = 10
PARTS = []
REAL = True
BASES_SEL = None
PSLQ_CAP = None
REL = None
SAVE_REL = None
CHECK_README = None
ZV_DPS = 700
CKPT_DIR = None
RESUME = False
NO_PLANTED = False


def parse(argv):
    global MUTATE, W2FILE, W2RAW, SAVE, LOAD, REF282, REF315, GRIDARG, GRIDSEL, CGRIDS_ON, KMAX, PARTS, REAL, BASES_SEL, PSLQ_CAP, REL, SAVE_REL, CHECK_README, ZV_DPS, CKPT_DIR, RESUME, NO_PLANTED
    parts = []
    for a in argv:
        if a.startswith("--mutate="):
            MUTATE = a.split("=", 1)[1]
            assert MUTATE in MUTATIONS, f"unknown mutation {MUTATE}; known: {MUTATIONS}"
        elif a.startswith("--w2="):
            W2FILE = a.split("=", 1)[1]
        elif a.startswith("--w2raw="):
            W2RAW = a.split("=", 1)[1]
        elif a.startswith("--rel="):
            REL = a.split("=", 1)[1]
        elif a.startswith("--save-rel="):
            SAVE_REL = a.split("=", 1)[1]
        elif a.startswith("--save="):
            SAVE = a.split("=", 1)[1]
        elif a.startswith("--load="):
            LOAD = a.split("=", 1)[1]
        elif a.startswith("--ref282="):
            REF282 = a.split("=", 1)[1]
        elif a.startswith("--ref315="):
            REF315 = a.split("=", 1)[1]
        elif a.startswith("--grid="):
            GRIDARG = a.split("=", 1)[1]
        elif a.startswith("--grids="):
            GRIDSEL = a.split("=", 1)[1].split(",")
        elif a.startswith("--bases="):
            BASES_SEL = a.split("=", 1)[1].split(",")
        elif a.startswith("--pslq-cap="):
            PSLQ_CAP = int(a.split("=", 1)[1])
        elif a.startswith("--check="):
            CHECK_README = a.split("=", 1)[1]
        elif a.startswith("--zv-dps="):
            ZV_DPS = int(a.split("=", 1)[1])
        elif a.startswith("--ckpt-dir="):
            CKPT_DIR = a.split("=", 1)[1]
        elif a == "--resume":
            RESUME = True
        elif a == "--no-planted":
            NO_PLANTED = True
        elif a == "--cgrids":
            CGRIDS_ON = True
        elif a == "--no-real":
            REAL = False
        elif a.startswith("--kmax="):
            KMAX = int(a.split("=", 1)[1])
        else:
            parts.append(a)
    PARTS = parts or ["sym", "struct", "evals", "values", "pslq", "remainder"]
    # the imported modules read their own copies of these
    o8.MUTATE = o9.MUTATE = MUTATE
    o8.W2FILE = o9.W2FILE = W2FILE
    o9.ZV_DPS = ZV_DPS
    o9.REF282 = REF282


# ---------------------------------------------------------------------------------------------------------------
# the table: c_10 added to order9.py's c_1 .. c_9
# ---------------------------------------------------------------------------------------------------------------
def cc10(m, Om, l, R):
    if m == 10:          # new at this order: Om_j l^(9-j)/(9-j)! (j = 0 .. 9), l^10/7257600 + l^9/362880 - l^9/(362880 R)
        return (Om[0] * l**9 / 362880 + Om[1] * l**8 / 40320 + Om[2] * l**7 / 5040 + Om[3] * l**6 / 720 + Om[4] * l**5 / 120 + Om[5] * l**4 / 24
                + Om[6] * l**3 / 6 + Om[7] * l**2 / 2 + Om[8] * l + Om[9] + l**10 / 7257600 + l**9 / 362880
                + (1 if MUTATE == "wrong_c10" else -1) * l**9 / (362880 * R))
    return o9.cc9(m, Om, l, R)


# ---------------------------------------------------------------------------------------------------------------
# the closed forms of Omega7 and f8: the displays of omega7.md, parsed
# ---------------------------------------------------------------------------------------------------------------
q, z3, z5, z7, z9, p2, z53 = sp.symbols("q z3 z5 z7 z9 p2 z53")
pi_ = sp.Symbol("pi_")
_LOC = {"q": q, "pi_": pi_, "z3": z3, "z5": z5, "z7": z7, "z53": z53}
_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")
_TR = standard_transformations + (implicit_multiplication_application,)
OMEGA7_MD = os.path.join(HERE, "omega7.md")
_MD = {}


def _to_py(s):
    s = re.sub(r"ln([⁰¹²³⁴⁵⁶⁷⁸⁹]+)2", lambda m: " q**" + m.group(1).translate(_SUP) + " ", s)
    s = s.replace("ln 2", " q ").replace("ζ(5,3)", " z53 ")
    for k, name in (("3", "z3"), ("5", "z5"), ("7", "z7")):
        s = s.replace(f"ζ({k})", f" {name} ")
    s = s.replace("π", " pi_ ").replace("−", "-")
    s = re.sub(r"([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: "**" + m.group(1).translate(_SUP) + " ", s)
    return parse_expr(re.sub(r"\s+", " ", s).strip(), local_dict=_LOC, transformations=_TR)


def _block(lines, start_pat):
    i = next(k for k, l in enumerate(lines) if re.match(start_pat, l.strip()))
    j = i
    while j < len(lines) and lines[j].strip():
        j += 1
    return " ".join(l.strip() for l in lines[i:j]).split("=", 1)[1]


def md_forms():
    """(f8, Omega7) of the displays of omega7.md ("The closed form of f8 and Omega7": the first display "f8 =" and the first "Omega7 = ("), as expressions of q = ln 2, z3, z5, z7, p2 = pi^2, z53"""
    if not _MD:
        text = open(OMEGA7_MD, encoding="utf-8").read()
        if MUTATE == "md_f8_coeff":
            assert text.count("413696ζ(5,3)") == 2
            text = text.replace("413696ζ(5,3)", "413697ζ(5,3)", 1)          # the f8 display only (it comes first)
        lines = text.split("\n")
        start = next(k for k, l in enumerate(lines) if l.startswith("## The closed form"))
        sub = lines[start:]
        out = []
        for pat in (r"f₈ =", r"Ω₇ = \("):
            e = sp.expand(_to_py(_block(sub, pat)).subs(pi_, sp.sqrt(p2)))
            out.append(e)
        _MD["f8"], _MD["om7"] = out
    return _MD["f8"], _MD["om7"]


def om7_from_f8():
    """Omega7 = f8 - sum_{j<=7} a_j (4 ln 2)^(8-j)/(8-j)!, a = 1, Omega0 .. Omega6 (Omega6 as printed in omega6.md): exact algebra on the f8 display"""
    f8, _ = md_forms()
    Om, _ = o9.sym_omegas()
    a = [sp.Integer(1)] + Om + [o9.om6_printed()]
    return sp.expand(f8 - sum(a[j] * (4 * q) ** (8 - j) / sp.factorial(8 - j) for j in range(8)))


_NUM = {}


def om7_closed():
    """Omega7 of the f8 display of omega7.md (identified in #315, derived in #379), evaluated at the working precision"""
    key = ("om7", mp.mp.prec, MUTATE)
    if key not in _NUM:
        expr = om7_from_f8()
        f = sp.lambdify((q, z3, z5, z7, p2, z53), expr, "mpmath")
        v = f(mp.ln2, mp.zeta(3), mp.zeta(5), mp.zeta(7), mp.pi**2, o9.zeta53())
        _NUM[key] = v + (mp.mpf(1) / 1000 if MUTATE == "wrong_closed7" else 0)
    return +_NUM[key]


def closed_omegas10():
    """Omega0 .. Omega7"""
    return o9.closed_omegas9() + [om7_closed()]


def f9_of(om8):
    """f9 from Omega8 and the exact Omega0 .. Omega7"""
    return o8.f_coeff(9, [mp.mpf(1)] + closed_omegas10() + [om8])


# ---------------------------------------------------------------------------------------------------------------
# E0 through k = 10, CACHE, TR7, LN2c
# ---------------------------------------------------------------------------------------------------------------
def check_sym10():
    t0 = time.time()
    R, eps, l = sp.symbols("R epsilon l", positive=True)
    kk = 10
    Om = sp.symbols("Omega0:10")
    Ys, Ls = sp.symbols("Y0:11"), sp.symbols("L0:11")
    r = sum((eps * l) ** j / sp.factorial(j) for j in range(kk + 1))          # exact through eps^10, which is all that is read
    rinv = sum((-eps * l) ** j / sp.factorial(j) for j in range(kk + 1))
    Y = sum(Ys[k] * eps**k for k in range(kk + 1))
    L = sum(Ls[k] * eps**k for k in range(kk + 1))
    O = sum(Om[k] * eps**k for k in range(kk))
    half = sp.Rational(1, 2)
    rhs = ((1 + eps * O) * r * Y + L / (2 * R) + (half + eps) * L * (R - 1) / R - (half + eps) * Y * (R - 1) / R * rinv - Y / (2 * R) * rinv)
    ser = sp.expand(rhs)
    yser = sp.expand(eps * L * r)
    res = []
    for k in range(kk + 1):
        res.append(sp.simplify(ser.coeff(eps, k) - Ls[k] / 2 - o8.hk(k, Om, l, R, Ys, Ls)))
        if k >= 1:
            res.append(sp.simplify(yser.coeff(eps, k) - o8.Fsum(k, Ls, l)))
    report("E0", all(x == 0 for x in res),
           f"h_k (k = 0 .. 10) and dY_k/dl (k = 1 .. 10) from the epsilon-expansion of the master equation against the table: "
           f"residuals {[str(x) for x in res if x != 0] or '0'} ({time.time() - t0:.1f} s)")


def check_cache10():
    N, w, V, dps = 24, (1, 2), 12, 60
    mp.mp.dps = 40
    a = o8.run_B(N, w, V, dps, kmax=10)
    b = o8.run_B(N, w, V, dps, kmax=10, cached=False)
    mp.mp.dps = dps
    worst = max(abs(a[f"Om{i}"] - b[f"Om{i}"]) / abs(b[f"Om{i}"]) for i in range(9))
    dig = [float(digits(b[f"Om{i}"], a[f"Om{i}"])) for i in range(9)]
    report("CACHE", worst <= mp.mpf(10) ** -(dps - 5),
           f"cached chain against the uncached chain on (N {N}, w 1/2, V {V}, {dps} digits): Omega0 .. Omega8 equal to "
           + ", ".join(f"{d:.1f}" for d in dig) + f" digits, worst relative difference {nd(worst, 3)} (bar 1e-{dps - 5}); times {a['secs']:.0f} s and {b['secs']:.0f} s")


def fsym(n, a):
    return sp.expand(sum(a[j] * (4 * q) ** (n - j) / sp.factorial(n - j) for j in range(n + 1)))


def check_struct10():
    o9.check_struct9()                                          # LN2, TR6, LN2b
    t0 = time.time()
    f8, om7_prn = md_forms()
    om7_rel = om7_from_f8()
    tr = sp.expand(om7_rel - om7_prn)
    n_prn, n_rel = len(sp.Add.make_args(om7_prn)), len(sp.Add.make_args(om7_rel))
    report("TR7", tr == 0, f"Omega7 printed in omega7.md ({n_prn} terms) minus Omega7 from its f8 display by exact algebra ({n_rel} terms): {tr if tr != 0 else '0'} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    Om, _ = o9.sym_omegas()
    a = [sp.Integer(1)] + Om + [o9.om6_printed(), om7_prn]
    f8p = fsym(8, a)
    dq = sp.expand(sp.diff(f8p, q))
    eq = sp.expand(f8p - f8)
    report("LN2c", dq == 0 and eq == 0,
           f"f8 = [eps^8] exp(4 ln 2 eps)(1 + Omega0 eps + ... + Omega7 eps^8) with the printed Omega7: d f8/d ln 2 = {dq if dq != 0 else '0'} and f8 minus the display's f8 = "
           f"{eq if eq != 0 else '0'} (sympy, {time.time() - t0:.1f} s)")


# ---------------------------------------------------------------------------------------------------------------
# zeta(5,3) (order9.py's ZV1 .. ZV4), the 20 constants (ZV5), the single zetas (ZV6)
# ---------------------------------------------------------------------------------------------------------------
def zf(s):
    """zeta(s) of the bases; `zeta9_wrong` multiplies zeta(9) by 1 + 1e-30"""
    v = mp.zeta(s)
    return v * (1 + mp.mpf(10) ** -30) if (MUTATE == "zeta9_wrong" and s == 9) else v


def free10():
    """the ln 2-free monomials of weight <= 9 (pi^2: 2, zeta(3): 3, zeta(5): 5, zeta(7): 7, zeta(9): 9, zeta(5,3): 8, products add): (name, weight, value); the 20 span the Euler sums
    of weight <= 9 (Zagier's dimensions 1, 0, 1, 1, 1, 2, 2, 3, 4, 5 for weights 0 .. 9; independence is conjectural; weight 9 has no new generator)"""
    p2v, z3v, z5v, z7v, z9v = mp.pi**2, mp.zeta(3), mp.zeta(5), mp.zeta(7), zf(9)
    return ([("pi^6 zeta(3)", 9, p2v**3 * z3v), ("pi^4 zeta(5)", 9, p2v**2 * z5v), ("pi^2 zeta(7)", 9, p2v * z7v), ("zeta(3)^3", 9, z3v**3), ("zeta(9)", 9, z9v)]
            + o9.free9())


def check_zv10():
    o9.check_zv()                                               # ZV1 .. ZV4 at ZV_DPS digits
    t0 = time.time()
    dps = ZV_DPS
    mp.mp.dps = dps + 10
    fr = free10()
    vals = [v for _, _, v in fr]
    if MUTATE == "zv5_wrong":                                   # a constant that is a rational combination of two others
        vals[1] = 3 * vals[0] + vals[3] / 2
    d = dps - 10
    with mp.workdps(d):
        tau = mp.mpf(10) ** -(d - o9.PSLQ_SLACK)
        r = mp.pslq([+v for v in vals], tol=tau, maxcoeff=10**16, maxsteps=o9.MAXSTEPS)
    budget = o9.budget_of(len(vals) - 1, 10**16)
    report("ZV5", r is None and budget + o9.PSLQ_SLACK < d,
           f"PSLQ at {d} digits, H = 1e16 (budget {budget:.1f} + {o9.PSLQ_SLACK} < {d}): the {len(vals)} ln 2-free constants of weight <= 9 have "
           f"{'no relation' if r is None else 'the relation ' + str(list(r))} ({time.time() - t0:.0f} s)")
    # ZV6: zeta(s) by mpmath against a direct sum and the Euler-Maclaurin tail of order9.py's `hz`
    t0 = time.time()
    mp.mp.dps = dps + 40
    eps = mp.mpf(10) ** -(dps + 25)
    N0 = 2000
    worst, rows = mp.mpf(0), []
    for s in (3, 5, 7, 9):
        direct = mp.fsum(mp.mpf(n) ** -s for n in range(1, N0 + 1)) + o9.hz(s, N0 + 1, eps)
        e = abs(zf(s) - direct) / direct
        worst = max(worst, e)
        rows.append(f"zeta({s}) {nd(e, 3)}")
    bar = mp.mpf(10) ** -(dps - 5)
    report("ZV6", worst <= bar, f"zeta(3), zeta(5), zeta(7), zeta(9) at {dps + 40} digits against sum_(n <= {N0}) n^-s + the asymptotic tail: relative differences " + ", ".join(rows)
           + f" (bar {nd(bar, 2)}, {time.time() - t0:.0f} s)")


# ---------------------------------------------------------------------------------------------------------------
# the cached chain with a checkpoint after every k (a run of record: --ckpt-dir=DIR [--resume]); order8.py's `omega_chain`, the same operations on the same numbers
# ---------------------------------------------------------------------------------------------------------------
CKPT = None            # checkpoint file of the grid being run (set by check_evals10 from --ckpt-dir)
CKPT_KEY = None        # the grid's N, w, V, dps and kmax: a checkpoint of another grid is refused
CK_STOP = None         # the CKPT control stops after this k


class Interrupted(Exception):
    pass


def _raw(arrs):
    return [[[x._mpf_ for x in row] for row in a] for a in arrs]


def _unraw(arrs):
    return [[[mp.make_mpf(t) for t in row] for row in a] for a in arrs]


def omega_chain_ck(B, kmax, log=None):
    """order8.omega_chain with the state (Om, slopes, resid, secs, Y_0 .. Y_{k-1}, L_0 .. L_{k-1}) pickled to CKPT after each k, as raw mpf tuples (exact), and, with RESUME, read back from it
    (the panel setup is repeated). Next to it CKPT.partial.json: the results so far at full digits. Returns (Om, slopes, secs, resid) as order8.omega_chain does."""
    assert MUTATE not in o8.WRONG_OM, "a wrong input must reach every level: order8.omega_chain_ref recomputes from level 0, without checkpoints"
    Om = [mp.mpf(0)] * kmax
    slopes, secs, resid = {}, {}, {}
    Y = [B.grid(lambda p, i: mp.mpf(1))]
    L, G = [], {}
    B.lk(0, Om, Y, L, G)
    start = 2
    if RESUME and CKPT and os.path.exists(CKPT):
        st = pickle.load(open(CKPT, "rb"))
        assert st["key"] == CKPT_KEY, f"checkpoint of another grid: {st['key']} against {CKPT_KEY}"
        Om = [mp.make_mpf(t) for t in st["Om"]]
        slopes, resid, secs = ({int(k): mp.make_mpf(t) for k, t in st["slopes"].items()}, {int(k): mp.make_mpf(t) for k, t in st["resid"].items()}, {int(k): v for k, v in st["secs"].items()})
        Y, L = _unraw(st["Y"]), _unraw(st["L"])
        start = st["k"] + 1
        if log:
            print(f"    resumed from {CKPT} after k = {st['k']} (Y {len(Y)} levels, L {len(L)} levels)", flush=True)
    for k in range(start, kmax + 1):
        t0 = time.time()
        Y.append(B.yk(k - 1, L))                                  # Y_{k-1}: from L_0 .. L_{k-2}, independent of Omega_{k-2}

        def trial(o):
            Omt = list(Om)
            Omt[k - 2] = o
            Yt, Lt, Gt = list(Y), list(L), {}
            B.lk(k - 1, Omt, Yt, Lt, Gt)
            Yt.append(B.yk(k, Lt))
            B.lk(k, Omt, Yt, Lt, Gt)
            return Gt[k], Lt[k - 1], Gt[k - 1]
        g0, l0, gm0 = trial(mp.mpf(0))
        g1 = trial(mp.mpf(1))[0]
        val, slope = -g0 / (g1 - g0), g1 - g0
        Om[k - 2] = val
        slopes[k] = slope
        B.lk(k - 1, Om, Y, L, G)                                  # level k - 1 at the root (G_{k-1} at the root is read below)
        if k >= 3:
            resid[k - 1] = abs(G[k - 1]) / abs(slopes[k - 1])
        if k == kmax:                                             # the last order: G_kmax at the root, through one more pair of levels
            Yt, Lt, Gt = list(Y), list(L), {}
            Yt.append(B.yk(k, Lt))
            B.lk(k, Om, Yt, Lt, Gt)
            resid[k] = abs(Gt[k]) / abs(slope)
        secs[k] = time.time() - t0
        if log:
            print(f"    k = {k}: Omega_{k - 2} = {nd(val, 30)}  slope {nd(slope, 20)}  ({secs[k]:.0f} s)", flush=True)
        if CKPT:
            Ys, Ls = list(Y), list(L)
            if MUTATE == "stale_ckpt":                            # the control: a checkpoint whose last L level is the one before
                Ls[-1] = Ls[-2]
            st = {"key": CKPT_KEY, "k": k, "Om": [x._mpf_ for x in Om], "slopes": {k_: v._mpf_ for k_, v in slopes.items()}, "resid": {k_: v._mpf_ for k_, v in resid.items()},
                  "secs": dict(secs), "Y": _raw(Ys), "L": _raw(Ls)}
            with open(CKPT + ".tmp", "wb") as f:
                pickle.dump(st, f, protocol=5)
            os.replace(CKPT + ".tmp", CKPT)
            part = {f"Om{i}": mp.nstr(Om[i], 900) for i in range(k - 1)}
            part.update({f"slope{k_}": mp.nstr(v, 900) for k_, v in slopes.items()})
            part.update({f"resid{k_}": mp.nstr(v, 10) for k_, v in resid.items()})
            part.update({"k": k, "key": CKPT_KEY, "secs": {str(k_): round(v, 1) for k_, v in secs.items()}})
            with open(CKPT + ".partial.json", "w") as f:
                json.dump(part, f, indent=1)
        if CK_STOP == k:
            raise Interrupted(k)
    return Om, slopes, secs, resid


def check_ckpt10():
    """CKPT: the checkpointed chain, stopped after k = 6 and resumed from its file, equals order8.omega_chain bit for bit (Om, slopes, residuals) on (24, 1/2, 12, 60 digits), kmax = 10"""
    global CKPT, CKPT_KEY, CK_STOP, RESUME
    N, w, V, dps = 24, 1 / 2, 12, 60
    t0 = time.time()
    saved = (CKPT, CKPT_KEY, CK_STOP, RESUME)
    with tempfile.TemporaryDirectory() as td, mp.workdps(dps):
        wq = mp.mpf(1) / 2
        ref = O8_CHAIN(o8.PanelK(N, wq, V), 10)
        CKPT, CKPT_KEY, CK_STOP, RESUME = os.path.join(td, "t.ckpt"), "test", 6, False
        try:
            omega_chain_ck(o8.PanelK(N, wq, V), 10)
            stopped = False
        except Interrupted:
            stopped = True
        CK_STOP, RESUME = None, True
        got = omega_chain_ck(o8.PanelK(N, wq, V), 10)
        size = os.path.getsize(CKPT)
    CKPT, CKPT_KEY, CK_STOP, RESUME = saved
    same = (all(a == b for a, b in zip(ref[0], got[0])) and all(ref[1][k] == got[1][k] for k in ref[1]) and all(ref[3][k] == got[3][k] for k in ref[3]) and set(ref[1]) == set(got[1])
            and set(ref[3]) == set(got[3]))
    dig = float(min(digits(a, b) for a, b in zip(ref[0], got[0]) if a != 0)) if not same else float(dps)
    report("CKPT", stopped and same, f"the checkpointed chain on (N {N}, w 1/2, V {V}, {dps} digits), stopped after k = 6 ({stopped}) and resumed from its file ({size} bytes), against "
           f"order8.omega_chain: Omega0 .. Omega8, slopes and residuals equal bit for bit: {same} (worst Omega agreement {dig:.1f} digits; {time.time() - t0:.0f} s)")


# ---------------------------------------------------------------------------------------------------------------
# the evaluations and their checks
# ---------------------------------------------------------------------------------------------------------------
GRIDS = {"G1": (460, (1, 4), 60, 712), "G2": (488, (3, 10), 60, 714)}                       # w as a fraction (num, den), evaluated at the working precision; declared in the raw README
REPORT_GRIDS = {"B1": (60, (2, 5), 26, 100), "B2": (100, (1, 4), 32, 170), "B3": (170, (1, 4), 40, 285)}
CGRIDS = {"G1": (90, (1, 4), 32, 160), "G2": (85, (3, 10), 31, 150)}


def save_ev10(ev, path):
    with open(path, "w") as f:
        json.dump({n: {k: (mp.nstr(v, 800) if isinstance(v, mp.mpf) else v) for k, v in e.items()} for n, e in ev.items()}, f, indent=1)


def check_grid10():
    N, w, V, dps = GRIDARG.split(",")
    mp.mp.dps = 60
    e = o8.run_B(int(N), tuple(int(t) for t in w.split("/")) if "/" in w else w, int(V), int(dps), kmax=KMAX, log=True)
    mp.mp.dps = int(dps)
    cl = closed_omegas10()
    print(f"  {e['grid']}  {e['secs']:.0f} s (panel setup {e['init_secs']:.0f} s)")
    for i in range(KMAX - 1):
        print(f"    Omega{i} = {nd(e[f'Om{i}'], int(dps) - 20)}")
    for i in range(min(8, KMAX - 1)):
        print(f"    Omega{i} against its closed form: {float(digits(cl[i], e[f'Om{i}'])):.1f} digits")
    for k in range(2, KMAX + 1):
        print(f"    slope G{k} against -4 pi: {float(digits(-4 * mp.pi, e[f'slope{k}'])):.1f} digits")
    for k, r in sorted((int(n[5:]), e[n]) for n in e if n.startswith("resid")):
        print(f"    |G{k}| at the root / |slope| = {nd(r, 3)}")
    if SAVE:                                                    # development: the one grid stands for both G1 and G2
        save_ev10({"G1": e, "G2": e}, SAVE)
    return e


def check_evals10():
    mp.mp.dps = 60
    ev = {}
    main_grids = CGRIDS if CGRIDS_ON else GRIDS
    todo = list(main_grids.items()) + ([] if CGRIDS_ON else list(REPORT_GRIDS.items()))
    if GRIDSEL:
        todo = [(n, g) for n, g in todo if n in GRIDSEL]
    global CKPT, CKPT_KEY
    if CKPT_DIR:
        o8.omega_chain = omega_chain_ck
    for name, (N, w, V, dps) in todo:
        if CKPT_DIR:
            CKPT, CKPT_KEY = os.path.join(CKPT_DIR, f"{name}.ckpt"), f"{name} N={N} w={w} V={V} dps={dps} kmax=10"
        ev[name] = o8.run_B(N, w, V, dps, kmax=10, log=True)
        e = ev[name]
        print(f"  {name}: {e['grid']}  {e['secs']:.0f} s (panel setup {e['init_secs']:.0f} s)\n    Omega0 = {nd(e['Om0'], 60)}\n    Omega1 = {nd(e['Om1'], 60)}"
              f"\n    Omega2 = {nd(e['Om2'], 60)}\n    Omega3 = {nd(e['Om3'], 110)}\n    Omega4 = {nd(e['Om4'], 200)}\n    Omega5 = {nd(e['Om5'], 200)}"
              f"\n    Omega6 = {nd(e['Om6'], dps - 40)}\n    Omega7 = {nd(e['Om7'], dps - 40)}\n    Omega8 = {nd(e['Om8'], dps - 40)}"
              "\n    slopes G2 .. G10 = " + " ".join(nd(e[f"slope{k}"], 20) for k in range(2, 11))
              + "\n    |G_k| at the root / |slope|, k = 2 .. 10 = " + " ".join(nd(e[f"resid{k}"], 3) for k in range(2, 11)), flush=True)
    if SAVE:
        save_ev10(ev, SAVE)
    return ev


OM8_REF = mp.mpf("-1.09e9")      # #315's two-point estimate (-1.0938e9), the reference of PLW for wrong_Om7; only a change of 1e-3 is read
RNG8 = (mp.mpf("-1.15e9"), mp.mpf("-1.05e9"))


def load_ref315():
    """Omega7 of #315's G1 and G2 (593.1 digits between them), from the saved JSON"""
    out = {}
    with mp.workdps(700):
        for path in REF315.split(","):
            out.update({n: mp.mpf(e["Om7"]) for n, e in json.load(open(path)).items() if "Om7" in e})
    return out


def check_values10(ev):
    mp.mp.dps = max(int(e["grid"].split("dps=")[1].split()[0]) for e in ev.values()) + 30
    cl = closed_omegas10()
    grids = ["G1", "G2"]
    for i in range(6):
        rows = {n: digits(cl[i], ev[n][f"Om{i}"]) for n in ev}
        ok = all(rows[n] >= 100 for n in grids)
        report(f"PL{i}", ok, f"planted: Omega{i} against its closed form, digits: " + ", ".join(f"{n} {float(d):.1f}" for n, d in rows.items()) + " (bar 100 on G1, G2; the others reported)")
    if REF282:
        ref = o9.load_ref282()
        rows = {n: digits(ref["G1"], ev[n]["Om6"]) for n in ev}
        report("PL6", all(rows[n] >= 100 for n in grids),
               "planted: Omega6 against #282's computed value (its G1; its G2 agrees to " + f"{float(digits(ref['G1'], ref['G2'])):.1f} digits), digits: "
               + ", ".join(f"{n} {float(d):.1f}" for n, d in rows.items()) + " (bar 100 on G1, G2; the others reported)")
    rows = {n: digits(cl[6], ev[n]["Om6"]) for n in ev}
    report("PL6c", all(rows[n] >= 100 for n in grids), "planted: Omega6 against its identified closed form (#282), digits: "
           + ", ".join(f"{n} {float(d):.1f}" for n, d in rows.items()) + " (bar 100 on G1, G2; the others reported)")
    if REF315:
        ref = load_ref315()
        rows = {n: digits(ref["G1"], ev[n]["Om7"]) for n in ev}
        report("PL7", all(rows[n] >= 100 for n in grids),
               "planted: Omega7 against #315's computed value (its G1; its G2 agrees to " + f"{float(digits(ref['G1'], ref['G2'])):.1f} digits), digits: "
               + ", ".join(f"{n} {float(d):.1f}" for n, d in rows.items()) + " (bar 100 on G1, G2; the others reported)")
    rows = {n: digits(cl[7], ev[n]["Om7"]) for n in ev}
    report("PL7c", all(rows[n] >= 100 for n in grids), "planted: Omega7 against its closed form (#315, #379), digits: "
           + ", ".join(f"{n} {float(d):.1f}" for n, d in rows.items()) + " (bar 100 on G1, G2; the others reported)")
    if MUTATE in o8.WRONG_OM:
        i = int(MUTATE[-1]) + 1
        ref_i = cl[i] if i < 8 else OM8_REF
        moved = all(abs(ev[n][f"Om{i}"] - ref_i) > mp.mpf(1) / 1000 for n in grids)
        report("PLW", moved, f"control {MUTATE} moves Omega{i} of " + ", ".join(f"{n} by {nd(ev[n][f'Om{i}'] - ref_i, 5)}" for n in grids))
    rows, ok = [], True
    for n in ev:
        ds = [digits(-4 * mp.pi, ev[n][f"slope{k}"]) for k in range(2, 11)]
        rows.append(f"{n} " + "/".join(f"{float(d):.1f}" for d in ds))
        ok = ok and (n not in grids or min(ds) >= 100)
    report("SL", ok, "slope of G_k in Omega_(k-2) against -4 pi, k = 2 .. 10, digits: " + ", ".join(rows) + " (bar 100 on G1, G2)")
    rs = {n: max(ev[n][f"resid{k}"] for k in range(2, 11)) for n in ev}
    report("RES", all(rs[n] <= mp.mpf(10) ** -100 for n in grids),
           "max over k = 2 .. 10 of |G_k at the chain's root| / |slope|: " + ", ".join(f"{n} {nd(r, 3)}" for n, r in rs.items()) + " (bar 1e-100 on G1, G2)")
    a, b = grids
    d8 = digits(ev[a]["Om8"], ev[b]["Om8"])
    report("M8", d8 >= 100, f"Omega8 of {a} against {b} (two grids, two precisions): {float(d8):.1f} digits (bar 100); |diff| = {nd(abs(ev[a]['Om8'] - ev[b]['Om8']), 3)}")
    report("RNG", all(RNG8[0] <= ev[n]["Om8"] <= RNG8[1] for n in grids), f"Omega8 between {nd(RNG8[0], 3)} and {nd(RNG8[1], 3)}: " + ", ".join(f"{n} {nd(ev[n]['Om8'], 12)}" for n in grids))
    others = [n for n in ev if n not in grids]
    print("  reported: digits between evaluations, Omega7 / Omega8: " + ", ".join(
        f"{x}-{y} " + "/".join(f"{float(digits(ev[x][f'Om{i}'], ev[y][f'Om{i}'])):.1f}" for i in (7, 8)) for x, y in [("G1", "G2")] + [(o, "G1") for o in others]))
    return d8


# ---------------------------------------------------------------------------------------------------------------
# PSLQ of f9
# ---------------------------------------------------------------------------------------------------------------
PSLQ_DIGITS = 640            # cap on the working digits; the digits the two grids share, less 32, if fewer
PSLQ_SLACK = 30              # tolerance 10^-(d - slack); the budget plus the slack must stay below d
VERIFY_EXTRA = 20            # a relation must hold at this many more digits than were used to find it
MAXSTEPS = 4 * 10**6

# basis -> (lowest weight of the ln 2-free monomials, highest power of ln 2, maxcoeff H, planted seed, drop zeta(5,3)); ln 2^j times the free monomials of weight <= 9 - j
PSLQ_BASES = {"F1": (9, 0, 10**18, 440001, False), "F2": (8, 0, 10**18, 440002, False), "F3": (7, 0, 10**18, 440003, False), "F4": (6, 0, 10**18, 440004, False),
              "F5": (5, 0, 10**18, 440005, False), "F6": (4, 0, 10**18, 440006, False), "F7": (3, 0, 10**18, 440007, False), "F8": (0, 0, 10**18, 440008, False),
              "F8m": (0, 0, 10**18, 440012, True),
              "X1": (0, 1, 10**16, 440009, False), "X2": (0, 2, 10**12, 440010, False), "X3": (0, 3, 10**10, 440011, False)}
NAMES10 = [("pi^6 zeta(3)", 9), ("pi^4 zeta(5)", 9), ("pi^2 zeta(7)", 9), ("zeta(3)^3", 9), ("zeta(9)", 9),
           ("pi^8", 8), ("pi^2 zeta(3)^2", 8), ("zeta(3) zeta(5)", 8), ("zeta(5,3)", 8), ("pi^4 zeta(3)", 7), ("pi^2 zeta(5)", 7), ("zeta(7)", 7), ("pi^6", 6), ("zeta(3)^2", 6),
           ("pi^2 zeta(3)", 5), ("zeta(5)", 5), ("pi^4", 4), ("zeta(3)", 3), ("pi^2", 2), ("1", 0)]


def constants(name):
    lo, jmax, _, _, drop = PSLQ_BASES[name]
    out = []
    fr = free10()
    for j in range(jmax + 1):
        for nm, wt, v in fr:
            if wt >= lo and wt <= 9 - j and not (drop and nm == "zeta(5,3)"):
                pw = "ln 2" if j == 1 else f"ln^{j} 2"
                out.append((nm if j == 0 else f"{pw} {nm}" if nm != "1" else pw, mp.ln2**j * v))
    return out


def basis_size(name):
    lo, jmax, _, _, drop = PSLQ_BASES[name]
    return sum(1 for j in range(jmax + 1) for nm, wt in NAMES10 if wt >= lo and wt <= 9 - j and not (drop and nm == "zeta(5,3)"))


def table_text():
    rows = ["| basis | constants besides f9 | n | H | budget | budget + slack |", "|---|---|---|---|---|---|"]
    desc = {"F1": "the 5 monomials of weight 9", "F2": "F1 and the 4 of weight 8", "F3": "F2 and the 3 of weight 7", "F4": "F3 and the 2 of weight 6", "F5": "F4 and the 2 of weight 5",
            "F6": "F5 and pi^4", "F7": "F6 and zeta(3)", "F8": "F7 and pi^2, 1 (the ln 2-free basis, weight <= 9)", "F8m": "F8 without zeta(5,3)",
            "X1": "F8 and ln 2 x the 15 monomials of weight <= 8", "X2": "X1 and ln^2 2 x the 11 of weight <= 7", "X3": "X2 and ln^3 2 x the 8 of weight <= 6"}
    for name, (lo, jmax, H, seed, drop) in PSLQ_BASES.items():
        n = basis_size(name)
        b = o9.budget_of(n, H)
        rows.append(f"| {name} | {desc[name]} | {n} | 1e{round(math.log10(H))} | {b:.1f} | {b + PSLQ_SLACK:.1f} |")
    return "\n".join(rows)


def check_table10():
    t = table_text()
    print(t)
    if CHECK_README:
        txt = open(CHECK_README).read()
        m = re.search(r"<!-- table -->\n(.*?)\n<!-- /table -->", txt, re.S)
        ok = bool(m) and m.group(1).strip() == t.strip()
        report("TBL", ok, f"the table of bases in {CHECK_README} equals the code's PSLQ_BASES (H, n, budgets): {ok}")


def f9_target(ev, g):
    """f9 of a grid; `ln2_leak` adds 1000 ln 2 zeta(3) zeta(5) (a ln 2 term in F at eps^9)"""
    f = f9_of(ev[g]["Om8"])
    if MUTATE == "ln2_leak":
        f = f + 1000 * mp.ln2 * mp.zeta(3) * mp.zeta(5)
    return f


def check_pslq10(ev):
    grids = ["G1", "G2"]
    mp.mp.dps = max(int(e["grid"].split("dps=")[1].split()[0]) for e in ev.values()) + 30
    agree = digits(ev[grids[0]]["Om8"], ev[grids[1]]["Om8"])
    cap = PSLQ_CAP or PSLQ_DIGITS
    d = int(max(30, min(cap, math.floor(agree) - 32)))
    pert = mp.sqrt(2) / 1000
    tau_digits = d - PSLQ_SLACK
    print(f"  PSLQ at {d} digits (the two grids share {float(agree):.1f}), tolerance 1e-{tau_digits}, verification at {d + VERIFY_EXTRA} digits, maxsteps {MAXSTEPS}", flush=True)
    mp.mp.dps = d + VERIFY_EXTRA + 40
    t0 = time.time()
    o9.zeta53(d + VERIFY_EXTRA + 40)                               # cached for every basis below
    print(f"  zeta(5,3) at {d + VERIFY_EXTRA + 40} digits: {time.time() - t0:.0f} s", flush=True)
    saved = {}
    for name, (_, _, H, seed, _) in PSLQ_BASES.items():
        if BASES_SEL and name not in BASES_SEL:
            continue
        with mp.workdps(d):
            tau = mp.mpf(10) ** (-tau_digits)
            names, cs = zip(*constants(name))
            cs_true = list(cs)
            cs = list(cs)
            if MUTATE == "pslq_wrong_basis":
                cs[0] = cs[0] + pert
            n = len(cs)
            if CGRIDS_ON or PSLQ_CAP:                  # a control run: d is small, so H is lowered until the budget plus the slack is below d - 5 (at least 10^4)
                H = 10 ** max(4, min(int(math.log10(H)), int((d - PSLQ_SLACK - 5) // (n + 1)) - 1))
            budget = o9.budget_of(n, H)
            f9 = +f9_target(ev, grids[1])
            if not NO_PLANTED:
                den, c = o9.planted(n, seed)
                xp = sum(ci * b for ci, b in zip(c, cs_true)) / den
                if MUTATE == "pslq_wrong_target":
                    xp = xp * (1 + mp.mpf(10) ** -20)
                rp, tp = o8.pslq_run([xp] + cs, tau, H)
                want = [den] + [-ci for ci in c]
                okp = rp is not None and (list(rp) == want or list(rp) == [-v for v in want])
                csp = list(cs)
                csp[1 if n > 1 else 0] = csp[1 if n > 1 else 0] + pert
                rpp, _ = o8.pslq_run([xp] + csp, tau, H)
                report("P" + name, okp and rpp is None,
                       f"{name} = {{f9, {', '.join(names)}}}, n = {n + 1}, H = {H}, d = {d}: planted relation (den {den}, seed {seed}) recovered: {okp} ({tp:.0f} s); "
                       f"perturbed basis on the planted target finds {'nothing' if rpp is None else list(rpp)}; budget (n + 1) log10(2H + 1) + 1 = {budget:.1f}")
            if not REAL:
                print(f"    REAL {name}: skipped (--no-real)", flush=True)
                continue
            rr, tr = o8.pslq_run([f9] + cs, tau, H)
            found, why = False, "not found"
            if rr is not None:
                res = o8.residual(rr, [f9] + cs)
                found = res <= tau and budget + PSLQ_SLACK < d and rr[0] != 0
                why = (f"relation {list(rr)}, residual {nd(res, 3)} (bar {nd(tau, 2)}), budget with H = {H}: {budget:.1f} + {PSLQ_SLACK} < {d}: {budget + PSLQ_SLACK < d}; "
                       f"f9 coefficient {rr[0]}")
                if found:
                    j = next(i for i in range(1, len(rr)) if rr[i] != 0)
                    csr = list(cs)
                    csr[j - 1] = csr[j - 1] + pert
                    rrp, _ = o8.pslq_run([f9] + csr, tau, H)
                    found = found and rrp is None
                    why += f"; perturbed basis (constant {names[j - 1]} + sqrt(2)/1000) finds {'nothing' if rrp is None else list(rrp)}"
                    with mp.workdps(d + VERIFY_EXTRA):
                        csv = [c_ for _, c_ in constants(name)]
                        tv = mp.mpf(10) ** -(d + VERIFY_EXTRA - PSLQ_SLACK)
                        vres = {g: o8.residual(rr, [f9_target(ev, g)] + csv) for g in grids}
                        vok = all(r_ <= tv for r_ in vres.values())
                        found = found and vok
                        why += f"; verified at {d + VERIFY_EXTRA} digits (bar {nd(tv, 2)}): " + ", ".join(f"{g} {nd(r_, 3)}" for g, r_ in vres.items()) + f" -> {vok}"
                    if found:
                        saved[name] = {"names": list(names), "rel": [int(v) for v in rr], "d": d, "H": H}
            print(f"    REAL {name}: " + (("FOUND (counts) " if found else "found but does not count ") + why if rr is not None else f"not found at H = {H} ({tr:.0f} s)"), flush=True)
    if SAVE_REL:
        with open(SAVE_REL, "w") as f:
            json.dump(saved, f, indent=1)


def check_plant10():
    """--save=FILE: two "grids" whose Omega0 .. Omega7 are the closed forms and whose Omega8 is built from a planted f9 (an invented ln 2-free combination of the
    18 monomials of weights 3 .. 9), 860 digits; the structure controls run on it (the real relation does not enter them)"""
    mp.mp.dps = 900
    r = random.Random(440999)
    den = 14175
    fr = [v for nm, wt, v in free10() if wt >= 3]
    coef = [r.choice([-1, 1]) * r.randint(10**4, 10**9) for _ in fr]
    f9 = sum(c * v for c, v in zip(coef, fr)) / den
    a = [mp.mpf(1)] + closed_omegas10()
    q4 = 4 * mp.ln2
    om8 = f9 - sum(a[j] * q4 ** (9 - j) / mp.factorial(9 - j) for j in range(9))
    cl = closed_omegas10()
    e = {f"Om{i}": cl[i] for i in range(8)}
    e["Om8"] = om8
    e["grid"] = "planted dps=860"
    out = {"G1": dict(e), "G2": dict(e)}
    with open(SAVE, "w") as f:
        json.dump({n: ({k: (mp.nstr(v, 880) if isinstance(v, mp.mpf) else v) for k, v in x.items()}) for n, x in out.items()}, f, indent=1)
    with open(SAVE + ".planted.json", "w") as f:
        json.dump({"den": den, "coef": coef, "names": [nm for nm, wt, v in free10() if wt >= 3]}, f, indent=1)
    print(f"  planted f9 = (sum c_i b_i)/{den} with c = {coef}; Omega8 = {nd(om8, 30)} written to {SAVE}")


# ---------------------------------------------------------------------------------------------------------------
# the closed form of Omega8 from a relation of f9, and the structure verdict
# ---------------------------------------------------------------------------------------------------------------
def sym_of():
    return {"pi^6 zeta(3)": p2**3 * z3, "pi^4 zeta(5)": p2**2 * z5, "pi^2 zeta(7)": p2 * z7, "zeta(3)^3": z3**3, "zeta(9)": z9,
            "pi^8": p2**4, "pi^2 zeta(3)^2": p2 * z3**2, "zeta(3) zeta(5)": z3 * z5, "zeta(5,3)": z53, "pi^4 zeta(3)": p2**2 * z3, "pi^2 zeta(5)": p2 * z5, "zeta(7)": z7,
            "pi^6": p2**3, "zeta(3)^2": z3**2, "pi^2 zeta(3)": p2 * z3, "zeta(5)": z5, "pi^4": p2**2, "zeta(3)": z3, "pi^2": p2, "1": sp.Integer(1)}


ID8_BAR = 600
_SUP_OUT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def pretty(expr, gens):
    """a polynomial of ln 2, pi^2, zeta(3), zeta(5), zeta(7), zeta(5,3), zeta(9) with rational coefficients as text: terms by weight (descending), then pi power, zeta powers, ln 2 power"""
    qq, pp, a3, a5, a7, a53, a9 = gens
    pol = sp.Poly(sp.expand(expr), *gens)
    rows = []
    for (a, b, c, d, e, f, g), co in pol.terms():
        w = a + 2 * b + 3 * c + 5 * d + 7 * e + 8 * f + 9 * g
        rows.append((-w, -b, -g, -f, -e, -d, -c, -a, (a, b, c, d, e, f, g), sp.Rational(co.p, co.q) if hasattr(co, "p") else sp.Rational(co)))
    rows.sort(key=lambda r: r[:8])
    txt = ""
    for *_, (a, b, c, d, e, f, g), co in rows:
        fac = ""
        pw = lambda n: "" if n == 1 else str(n).translate(_SUP_OUT)
        if b:
            fac += "π" + pw(2 * b)
        for n, nm in ((g, "ζ(9)"), (f, "ζ(5,3)"), (e, "ζ(7)"), (d, "ζ(5)"), (c, "ζ(3)")):
            if n:
                fac += nm + pw(n)
        if a:
            fac += "ln" + pw(a) + "2" if a > 1 else "ln 2"
        num = f"{abs(co.p)}" if co.q == 1 else f"({abs(co.p)}/{co.q})"
        if fac and co.q == 1 and abs(co.p) == 1:
            num = ""
        sign = "-" if co < 0 else "+"
        txt += (f" {sign} " if txt else ("-" if co < 0 else "")) + num + fac
    return txt


def check_closed8(ev):
    grids = ["G1", "G2"]
    saved = {}
    for path in REL.split(","):
        saved.update(json.load(open(path)))
    mp.mp.dps = 760
    have = "F8" in saved
    sof = sym_of()
    gens = (q, p2, z3, z5, z7, z53, z9)
    if have:
        rel = list(saved["F8"]["rel"])
        names = saved["F8"]["names"]
        if MUTATE == "f9_rel":
            rel[4] += 1
        f9s = -sum(sp.Rational(rel[1 + i], rel[0]) * sof[nm] for i, nm in enumerate(names))
        Om, _ = o9.sym_omegas()
        a = [sp.Integer(1)] + Om + [o9.om6_printed(), om7_from_f8()]
        om8 = sp.expand(f9s - sum(a[j] * (4 * q) ** (9 - j) / sp.factorial(9 - j) for j in range(9)))
        f = sp.lambdify((q, z3, z5, z7, z9, p2, z53), om8, "mpmath")
        zz = o9.zeta53(760)
        om8n = f(mp.ln2, mp.zeta(3), mp.zeta(5), mp.zeta(7), mp.zeta(9), mp.pi**2, zz)
        ds = {g: digits(om8n, ev[g]["Om8"]) for g in grids}
        report("ID8", all(d_ >= ID8_BAR for d_ in ds.values()),
               f"Omega8 from the ln 2-free relation of F8 (f9 = -sum c_i b_i / c_0, Omega8 = f9 - the exact ln 2 terms) = {nd(om8n, 60)} against the grids, digits: "
               + ", ".join(f"{g} {float(d_):.1f}" for g, d_ in ds.items()) + f" (bar {ID8_BAR}; the working precision here is 760 digits)")
        print("  f9 = " + pretty(f9s, gens))
        print("  Omega8 = " + str(om8))
        print("  Omega8 (formatted) = " + pretty(om8, gens))
        print("  Omega8/256 (formatted) = " + pretty(om8 / 256, gens))
        pol = sp.Poly(om8, *gens)
        byw = {}
        for mon, co in pol.terms():
            w_ = mon[0] + 2 * mon[1] + 3 * mon[2] + 5 * mon[3] + 7 * mon[4] + 8 * mon[5] + 9 * mon[6]
            byw.setdefault(w_, []).append((mon, co))
        for w_ in sorted(byw, reverse=True):
            part = sum(mp.mpf(co.p) / co.q * mp.ln2 ** m[0] * mp.pi ** (2 * m[1]) * mp.zeta(3) ** m[2] * mp.zeta(5) ** m[3] * mp.zeta(7) ** m[4] * zz ** m[5] * mp.zeta(9) ** m[6]
                       for m, co in byw[w_])
            print(f"    weight {w_}: {len(byw[w_])} terms, part {nd(part, 20)}")
        print(f"  Omega8: {len(pol.terms())} terms; f9: {len(sp.Add.make_args(f9s))} terms; coefficient of zeta(5,3) in f9: "
              f"{sp.Rational(-rel[1 + names.index('zeta(5,3)')], rel[0])}; coefficient of zeta(9): {sp.Rational(-rel[1 + names.index('zeta(9)')], rel[0])}; "
              f"height of the integer vector {max(abs(v) for v in rel)}; f9 coefficient {rel[0]}")
    else:
        report("ID8", False, "no relation of F8 was found (the file has " + (", ".join(saved) or "no relation") + "): f9 is not in the span of the ln 2-free monomials of weight <= 9 at these digits")
    bad = []
    for nm, r in saved.items():
        if nm.startswith("X"):
            nz = [r["names"][i] for i in range(len(r["names"])) if "ln" in r["names"][i] and r["rel"][1 + i] != 0]
            if nz:
                bad.append(f"{nm}: nonzero on {nz}")
    if MUTATE == "ln2_zl" and not bad:
        bad.append("ln2_zl: a nonzero coefficient on a ln 2 monomial put in by the control")
    ok = have and not bad
    report("ZL", ok, "F8 found: " + str(have) + "; relations found in the bases with ln 2 (" + (", ".join(n_ for n_ in saved if n_.startswith("X")) or "none") + "): "
           + ("all with zero coefficients on every ln 2 monomial" if not bad else "; ".join(bad)))


# ---------------------------------------------------------------------------------------------------------------
# the remainder against #195's W^2
# ---------------------------------------------------------------------------------------------------------------
X6_BAR = mp.mpf("1e-10")       # set knowing a development extrapolation of a 177-digit Omega8: 2.6e-15 .. 7.8e-13 on the windows K = 14 .. 44 (dev_07)
R9_BAR = mp.mpf("1e-5")        # set knowing dev_07: relative difference 5.7e-7 (an estimate)
R10_BAR = mp.mpf("2.5e7")      # set knowing dev_07: |rem10 s^9 (10^4) - rem10 s^9 (5103)| = 6.1e6


def check_remainder10(ev):
    mp.mp.dps = 80
    grids = ["G1", "G2"]
    om = [ev[grids[1]][f"Om{i}"] for i in range(1, 9)]
    if MUTATE == "wrong_Om8_series":
        om[7] = om[7] + 10**9
    lst = o8.read_w2(W2FILE)
    if W2RAW:
        lst.update(o8.read_w2raw(W2RAW))

    def x(D, nterms):
        s = mp.mpf(2 * (D - 3))
        rem = mp.mpf(lst[D]) - (s - 4 * mp.ln2 + sum(om[i] / s ** (i + 1) for i in range(nterms)))
        return rem, rem * s ** (nterms + 1)
    print("  W^2 (qd, w2_output.txt) against the series s - 4 ln 2 + Omega1/s + ... (Omega1 .. Omega8 of G2), s = 2(D - 3):")
    print("  D       s       rem9 s^8 (tends to Omega8)    (rem9 s^8 - Omega8) s (tends to Omega9)   rem10 s^9 (tends to Omega9)")
    xs9, xs10 = {}, {}
    for D in (1000, 2000, 5103, 10000):
        s = mp.mpf(2 * (D - 3))
        _, xs9[D] = x(D, 7)
        _, xs10[D] = x(D, 8)
        print(f"  {D:<6d} {2 * (D - 3):<7d} {nd(xs9[D], 14):<28s} {nd((xs9[D] - om[7]) * s, 12):<40s} {nd(xs10[D], 12)}")
    s1, s2 = mp.mpf(2 * (5103 - 3)), mp.mpf(2 * (10000 - 3))
    est9 = (s2 * xs9[10000] - s1 * xs9[5103]) / (s2 - s1)
    report("R9", abs(est9 - om[7]) <= R9_BAR * abs(om[7]), f"two-point extrapolation (s2 x2 - s1 x1)/(s2 - s1) of rem9 s^8 from D = 5103, 10^4: {nd(est9, 8)} against the computed "
           f"Omega8 {nd(om[7], 8)}, relative difference {nd((est9 - om[7]) / om[7], 3)} (bar {R9_BAR}: an estimate, not a bound)")
    est10 = (s2 * xs10[10000] - s1 * xs10[5103]) / (s2 - s1)
    print(f"  reported: two-point extrapolation of rem10 s^9 from D = 5103, 10^4: Omega9 ~ {nd(est10, 8)} (an estimate, not a bound)")
    report("R10", abs(xs10[10000] - xs10[5103]) <= R10_BAR, f"rem10 s^9 at D = 5103 and 10^4 differs by {nd(abs(xs10[10000] - xs10[5103]), 5)} (bar {R10_BAR}: a wrong Omega8 adds (error) s)")
    mp.mp.dps = 120
    est = o8.refit_windows(o8.read_w2(W2FILE), closed_omegas10(), 8)
    rows = {n: {K: abs(e - ev[n]["Om8"]) for K, e in est.items()} for n in grids}
    mx = max(max(r.values()) for r in rows.values())
    report("X6", mx <= X6_BAR, "Omega8 against the polynomial extrapolation in 1/s of #195's 64 W^2 values (Omega0 .. Omega7 fixed at the closed forms), "
           "windows of the K largest s, |difference| " + "; ".join(f"{n}: " + ", ".join(f"K = {K} {nd(d, 2)}" for K, d in r.items()) for n, r in rows.items())
           + f" (bar {X6_BAR} on every window; the spread over windows is an estimator range, {nd(mx, 2)}; not a bound)")


def main():
    parse(sys.argv[1:])
    o8.cc = cc10
    o8.closed_omegas = closed_omegas10
    o8.WRONG_OM = o8.WRONG_OM + ("wrong_Om6", "wrong_Om7")
    mp.mp.dps = 60
    print(f"order10.py  mutate={MUTATE}  parts={PARTS}  mpmath {mp.__version__}  sympy {sp.__version__}", flush=True)
    t0 = time.time()
    if "grid" in PARTS:
        check_grid10()
    if "cache" in PARTS:
        check_cache10()
    if "ckpt" in PARTS:
        check_ckpt10()
    if "sym" in PARTS:
        check_sym10()
    if "struct" in PARTS:
        check_struct10()
    if "zv" in PARTS:
        check_zv10()
    if "table" in PARTS:
        check_table10()
    if "plant" in PARTS:
        check_plant10()
    ev = None
    if "evals" in PARTS:
        ev = check_evals10()
        if "values" in PARTS or not GRIDSEL:
            check_values10(ev)
    elif LOAD and any(p in PARTS for p in ("values", "pslq", "remainder", "closed8")):
        mp.mp.dps = 900
        ev = o8.load_ev(LOAD)
        if "values" in PARTS:
            check_values10(ev)
    if "pslq" in PARTS:
        check_pslq10(ev)
    if "closed8" in PARTS:
        check_closed8(ev)
    if "remainder" in PARTS:
        check_remainder10(ev)
    nfail = sum(1 for _, ok in o8.RESULTS if not ok)
    print(f"\n{len(o8.RESULTS) - nfail} passed, {nfail} failed of {len(o8.RESULTS)} checks; {time.time() - t0:.0f} s")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
