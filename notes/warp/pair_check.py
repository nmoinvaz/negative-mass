#!/usr/bin/env python3
"""Is the complex pair that multisolver's `locate` reads at #207's kappa-curve records real? (issue #307)

The design, thresholds and predictions are in pair_check.md ("Design"), committed before any run of record. For each point the
state (F, F', F'') of the dd or qd lane at the step where the library first reads a pair comes from the traced scan in the raw
folder (trace/out/*.err). The solution of N = 0 through it is continued in mpmath: a real-axis ladder of Taylor discs, then the
series re-expanded at a centre off the axis, where the nearest singularity is read from the coefficient ratios. Im z_b ~ delta is a
pair, ~ 0 a real singularity. Shares with the crate the polynomial N and the start state; nothing of `locate`, multisolver or the
walker. Each reading is first made on planted equations with exactly known singularities.
  n_terms          the typed N against det_classify.conical_N
  trace_matches    each trace's ending, x_last and steps against the I207 dump
  state_on_n       N / sum |terms| at each lane state
  mirror           the traced states of (-2, -1e4), (-2, -3000) are exact negatives of (2, 1e4), (2, 3000)
  plants_exact     N of each plant's start state
  series_residual  N of each series' value at 0.3 R
  node_residual    N of each stepped state before projection
  plants_classified, plants_location, plants_circle   the planted pairs, fold and log, through the same code
  runs_agree       the four runs of a point agree
Usage: pair_check.py --raw=DIR [--mutate=NAME] [--only=a,b] [--points=a,b] [--plants=a,b] [--jobs=2] [--no-controls] [--controls-only] [--no-scan]
       [--dump=DIR] [--graph=FILE] [--from=pair_check.json [--run-sha=SHA]]. DIR is the raw folder I307-dh170. With no mutation: the plants, the points, then every control
       in its own process (declared failing set against the measured one). Exit 1 if a check fails or a control does not fire."""
import fnmatch
import hashlib
import json
import math
import os
import statistics
import struct
import subprocess
import sys
import time
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None
RAW = os.path.expanduser(OPTS["raw"]) if "raw" in OPTS else None
JOBS = int(OPTS.get("jobs", 1))

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402
from mpmath import mpc, mpf  # noqa: E402

_argv, sys.argv = sys.argv, [sys.argv[0]]  # det_classify parses sys.argv at import
sys.path.insert(0, HERE)
import det_classify as dc  # noqa: E402
sys.argv = _argv

N_TERMS = [  # (a, b, c, m, coef) for F^a F'^b F''^c eta^m, from conical_global/src/tables.rs
    (0, 2, 2, 2, -2), (0, 2, 2, 4, -3), (0, 2, 2, 6, -1), (0, 3, 1, 1, -4), (0, 3, 1, 3, -6), (0, 3, 1, 5, -2),
    (0, 4, 0, 0, -2), (0, 4, 0, 2, -3), (0, 4, 0, 4, -1), (0, 6, 0, 2, 4), (0, 6, 0, 4, 4), (0, 6, 0, 6, 1),
    (1, 0, 3, 2, -2), (1, 0, 3, 4, -2), (1, 1, 2, 1, -4), (1, 1, 2, 3, -6), (1, 2, 1, 0, -2), (1, 2, 1, 2, -6),
    (1, 3, 0, 1, -2), (1, 4, 1, 2, 8), (1, 4, 1, 4, 4), (1, 5, 0, 1, 8), (1, 5, 0, 3, 4), (2, 2, 2, 2, 6),
    (2, 2, 2, 4, 1), (2, 3, 1, 1, 12), (2, 3, 1, 3, 2), (2, 4, 0, 0, 2), (2, 4, 0, 2, 1), (3, 0, 3, 2, 2),
    (3, 1, 2, 1, 4), (3, 2, 1, 0, 2),
]

RUNS = {"A": (100, "0.4", 80), "B": (160, "0.3", 120)}  # K, ladder ratio, digits
VARIANTS = ("project", "raw")
HFRAC = "0.3"
PAIR_DELTAS = ("1e-9", "1e-11", "1e-13", "1e-15")
PLANTS = [f"pair{d}" for d in PAIR_DELTAS] + ["fold", "log"]
X0S = "1.7238817791851557"
SCAN_EPS = ["1e-32", "-1e-32", "1e-26", "-1e-26", "1e-20", "-1e-20", "1e-15", "-1e-15", "1e-12", "-1e-12", "1e-9", "-1e-9"]
# trace name: (label, fi, c, lane, mirror of)
POINTS = {
    "p2_1e4": ("(2, 1e4)", 2.0, 1e4, "dd", None), "m2_1e4": ("(-2, -1e4)", -2.0, -1e4, "dd", "p2_1e4"),
    "p4_3e4": ("(4, 3e4)", 4.0, 3e4, "dd", None), "p8_1e5": ("(8, 1e5)", 8.0, 1e5, "dd", None),
    "p128_m1e6": ("(128, -1e6)", 128.0, -1e6, "dd", None), "p5_3e4": ("(5, 3e4)", 5.0, 3e4, "dd", None),
    "p12_1e5": ("(12, 1e5)", 12.0, 1e5, "dd", None), "p24_3e5": ("(24, 3e5)", 24.0, 3e5, "dd", None),
    "p64_1e6": ("(64, 1e6)", 64.0, 1e6, "dd", None), "p128_m3e6": ("(128, -3e6)", 128.0, -3e6, "dd", None),
    "p2_3000": ("(2, 3000)", 2.0, 3000.0, "dd", None), "m2_m3000": ("(-2, -3000)", -2.0, -3000.0, "dd", "p2_3000"),
    "p1.5_1e4_dd": ("(1.5, 1e4) dd", 1.5, 1e4, "dd", None), "p1.5_1e4_qd": ("(1.5, 1e4) qd", 1.5, 1e4, "qd", None),
}
FULL = [n for n, v in POINTS.items() if n != "m2_m3000"]  # the points that get the four runs and the scan
REF_OF = {"p1.5_1e4_dd": "p1.5_1e4_qd"}  # the library's reference of (1.5, 1e4) is the qd lane's
DUMPS = ("dump_run_07_on_stage_a", "dump_run_08_on_stage_b")
TRACE_SWAP = "p4_3e4"

ALL_POINTS = list(POINTS)
POINT_NAMES = ",".join(ALL_POINTS)
CHECK_ORDER = ["n_terms", "trace_matches", "state_on_n", "mirror", "plants_exact", "series_residual", "node_residual",
               "plants_classified", "plants_location", "plants_circle", "runs_agree"]
PAIRS = [f"pair{d}" for d in PAIR_DELTAS]
# name: (checks it runs, {check: items}, checks that must fail (fnmatch on "check:item") and no others, what it does)
MUTATIONS = {
    "im-zero": ("plants_classified", {"plants_classified": PLANTS}, [f"plants_classified:{p}" for p in PAIRS],
                "the reader sets Im z_b := 0 (the control: a planted pair read as real)"),
    "h-zero": ("plants_classified", {"plants_classified": PLANTS}, [f"plants_classified:{p}" for p in PAIRS],
               "the reading centre on the real axis (h = 0)"),
    "q-scale": ("plants_location,plants_circle,plants_exact,plants_classified",
                {"plants_location": PAIRS, "plants_circle": PAIRS, "plants_exact": PAIRS, "plants_classified": PAIRS},
                [f"plants_location:{p}" for p in PAIRS] + [f"plants_circle:{p}" for p in PAIRS],
                "the pair table has delta^2 x 1.21 and its start state is on that root; the truth stays delta"),
    "k-small": ("plants_classified,plants_location", {"plants_classified": PAIRS, "plants_location": PAIRS},
                [f"plants_classified:{p}" for p in PAIRS] + [f"plants_location:{p}" for p in PAIRS], "K = 20"),
    "circle-b1": ("plants_circle", {"plants_circle": PAIRS}, [f"plants_circle:{p}" for p in PAIRS],
                  "the circle reading takes the radius constant b = 1"),
    "ratio-big": ("node_residual,plants_location", {"node_residual": ["pair1e-9"], "plants_location": ["pair1e-9"]},
                  ["node_residual:pair1e-9", "plants_location:pair1e-9"], "ladder ratio 0.9"),
    "gen-off": ("series_residual", {"series_residual": ["pair1e-9"]}, ["series_residual:pair1e-9"],
                "dN/dF'' x 1.001 in the series generator"),
    "plant-state": ("plants_exact", {"plants_exact": ["pair1e-9"]}, ["plants_exact:pair1e-9"],
                    "the pair plant's start state uses 1.1 delta in its root"),
    "n-sign": ("n_terms,state_on_n", {"state_on_n": ALL_POINTS}, ["n_terms:*"] + [f"state_on_n:{p}" for p in ALL_POINTS],
               "the coefficient of F F''^3 eta^2 (-2 -> +2) in the typed real table"),
    "n-coef": ("n_terms,state_on_n", {"state_on_n": ["p2_1e4"]}, ["n_terms:*", "state_on_n:p2_1e4"],
               "the same coefficient x (1 + 1e-6)"),
    "mirror-sign": ("mirror,state_on_n", {"mirror": ["m2_1e4", "m2_m3000"], "state_on_n": ["m2_1e4"]},
                    ["mirror:m2_1e4", "mirror:m2_m3000", "state_on_n:m2_1e4"], "the mirror points' F'' read with its sign flipped"),
    "trace-swap": ("trace_matches", {"trace_matches": ALL_POINTS}, [f"trace_matches:{p}" for p in ALL_POINTS if p != TRACE_SWAP],
                   "each trace compared with the I207 dump of (4, 3e4)"),
    "runs-state": ("runs_agree", {"runs_agree": ["p2_1e4"]}, ["runs_agree:p2_1e4"], "run B starts from F x (1 + 1e-9)"),
}

RESULTS = []
LOG = []
SHA = ""


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    LOG.append(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print(LOG[-1], flush=True)


def wanted(name, item=None):
    if ONLY is not None and name not in ONLY:
        return False
    if MUT in MUTATIONS and item is not None:
        items = MUTATIONS[MUT][1].get(name)
        if items is not None and item not in items:
            return False
    return True


def sel(key, default):
    return OPTS[key].split(",") if key in OPTS else default


# ------------------------------------------------------------------------------------------------------------------
# N
# ------------------------------------------------------------------------------------------------------------------
def real_terms():
    t = list(N_TERMS)
    if MUT == "n-sign":
        t = [(a, b, c, m, -co if (a, b, c, m) == (1, 0, 3, 2) else co) for a, b, c, m, co in t]
    if MUT == "n-coef":
        t = [(a, b, c, m, co * (1 + mpf("1e-6")) if (a, b, c, m) == (1, 0, 3, 2) else co) for a, b, c, m, co in t]
    return t


def check_n_terms():
    P = sp.Poly(sp.expand(dc.conical_N()), dc.F0_, dc.F1_, dc.F2_, dc.ETA)
    ref = {m: int(c) for m, c in zip(P.monoms(), P.coeffs())}
    got = {(a, b, c, m): co for a, b, c, m, co in real_terms()}
    bad = sorted(k for k in set(ref) | set(got) if ref.get(k) != got.get(k))
    check("n_terms:N", not bad, f"{len(got)} typed monomials, {len(ref)} in det_classify.conical_N, {len(bad)} differ {bad[:3]}")


def relN(terms, x, F, F1, F2):
    """N / sum |terms| at a state"""
    v = mp.fsum(co * F ** a * F1 ** b * F2 ** c * x ** m for a, b, c, m, co in terms)
    s = mp.fsum(abs(co * F ** a * F1 ** b * F2 ** c * x ** m) for a, b, c, m, co in terms)
    return abs(v) / s


def project(terms, x, F, F1, F2):
    """Newton on F'' onto N = 0, from the lane's F''"""
    for _ in range(100):
        v = mp.fsum(co * F ** a * F1 ** b * F2 ** c * x ** m for a, b, c, m, co in terms)
        d = mp.fsum(co * c * F ** a * F1 ** b * F2 ** (c - 1) * x ** m for a, b, c, m, co in terms if c > 0)
        dx = v / d
        F2 -= dx
        if abs(dx) <= mpf(10) ** (-mp.mp.dps + 8) * abs(F2):
            break
    return F2


# ------------------------------------------------------------------------------------------------------------------
# the series of the solution of N = 0 at a centre, order by order
# ------------------------------------------------------------------------------------------------------------------
def dot(A, B, n):
    return mp.fdot(zip(A[:n + 1], B[n::-1]))


def taylor(terms, K, xc, F0, F1, F2):
    """Coefficients (f, d1, d2) of F, F', F'' at xc, t = eta - xc, for the solution with the state (F0, F1, F2) at xc. Order n of N is
    linear in the new coefficient of F'': solved by one division by dN/dF''. A state off N = 0 gives the series of N = N(state)."""
    terms = [(a, b, c, m, mp.mpmathify(co)) for a, b, c, m, co in terms]
    amax = max(t[0] for t in terms)
    bmax = max(t[1] for t in terms)
    cmax = max(t[2] for t in terms)
    mmax = max(t[3] for t in terms)
    ep = []
    for m in range(mmax + 1):
        s = [mp.mpmathify(0)] * (K + 1)
        for j in range(min(m, K) + 1):
            s[j] = comb(m, j) * xc ** (m - j)
        ep.append(s)
    Z = mp.mpmathify(0) * xc
    zero = lambda: [Z] * (K + 1)  # noqa: E731
    f, d1, d2 = zero(), zero(), zero()
    f[0], d1[0], d2[0] = F0, F1, F2
    fp = {1: zero()}
    for a in range(2, amax + 1):
        fp[a] = zero()
    d1p = {b: zero() for b in range(1, bmax + 1)}
    f2p = {c: zero() for c in range(1, cmax + 1)}
    fp[1][0] = F0
    for a in range(2, amax + 1):
        fp[a][0] = fp[a - 1][0] * F0
    for b in range(1, bmax + 1):
        d1p[b][0] = F1 ** b
    for c in range(1, cmax + 1):
        f2p[c][0] = F2 ** c
    pq_keys = sorted({(t[0], t[1]) for t in terms})
    rm_keys = sorted({(t[2], t[3]) for t in terms})
    unit = zero()
    unit[0] = mpf(1) + Z
    PQ = {k: zero() for k in pq_keys}
    RM = {k: zero() for k in rm_keys}
    for (a, b) in pq_keys:
        A = unit if a == 0 else fp[a]
        B = unit if b == 0 else d1p[b]
        PQ[(a, b)][0] = A[0] * B[0]
    for (c, m) in rm_keys:
        C = unit if c == 0 else f2p[c]
        RM[(c, m)][0] = C[0] * ep[m][0]
    NF2 = sum(co * c * F0 ** a * F1 ** b * F2 ** (c - 1) * xc ** m for a, b, c, m, co in terms if c > 0)
    if MUT == "gen-off":
        NF2 = NF2 * mpf("1.001")

    def setrm(n):
        for (c, m) in rm_keys:
            if c == 0:
                RM[(c, m)][n] = ep[m][n]
            else:
                RM[(c, m)][n] = mp.fsum(f2p[c][n - j] * ep[m][j] for j in range(min(m, n) + 1))

    for n in range(1, K + 1):
        f[n] = d1[n - 1] / n
        d1[n] = d2[n - 1] / n
        fp[1][n] = f[n]
        for a in range(2, amax + 1):
            fp[a][n] = dot(fp[a - 1], f, n)
        d1p[1][n] = d1[n]
        for b in range(2, bmax + 1):
            d1p[b][n] = dot(d1p[b - 1], d1, n)
        for (a, b) in pq_keys:
            if a == 0 and b == 0:
                PQ[(a, b)][n] = Z
            elif a == 0:
                PQ[(a, b)][n] = d1p[b][n]
            elif b == 0:
                PQ[(a, b)][n] = fp[a][n]
            else:
                PQ[(a, b)][n] = dot(fp[a], d1p[b], n)
        d2[n] = Z
        for c in range(1, cmax + 1):
            f2p[c][n] = Z if c == 1 else dot(f2p[c - 1], d2, n)
        setrm(n)
        Np = Z
        for a, b, c, m, co in terms:
            Np += co * dot(PQ[(a, b)], RM[(c, m)], n)
        d2[n] = -Np / NF2
        f2p[1][n] = d2[n]
        for c in range(2, cmax + 1):
            f2p[c][n] = dot(f2p[c - 1], d2, n)
        setrm(n)
    return f, d1, d2


def horner(c, s):
    return mp.polyval(c[::-1], s)


def radius(f, d1, d2, K, last=6):
    """1 / max |c_n|^(1/n) over the last orders of the three series"""
    return 1 / max(abs(c[n]) ** (mpf(1) / n) for c in (f, d1, d2) for n in range(K - last + 1, K + 1))


# ------------------------------------------------------------------------------------------------------------------
# stage 1, the ladder on the real axis; stage 2, the reading at a centre off it
# ------------------------------------------------------------------------------------------------------------------
def ladder(terms, K, x, st, ratio, dirn, rstop, do_project, nmax=400, back=3):
    nodes = []
    F, F1, F2 = st
    nres = mpf(0)
    for _ in range(nmax):
        f, d1, d2 = taylor(terms, K, x, F, F1, F2)
        R = radius(f, d1, d2, K)
        t = dirn * mpf(HFRAC) * R
        sres = relN(terms, x + t, horner(f, t), horner(d1, t), horner(d2, t))
        nodes.append(dict(x=x, R=R, ser=(f, d1, d2), sres=sres, nres=nres))
        if R < rstop:
            return nodes, "rstop"
        Rs = [n["R"] for n in nodes]
        im = Rs.index(min(Rs))
        if len(Rs) > back + 1 and len(Rs) - 1 - im >= back and all(Rs[j + 1] > Rs[j] for j in range(len(Rs) - back - 1, len(Rs) - 1)):
            return nodes, "crossed"
        t = dirn * ratio * R
        F, F1, F2 = horner(f, t), horner(d1, t), horner(d2, t)
        x = x + t
        if do_project:
            nres = relN(terms, x, F, F1, F2)
            F2 = project(terms, x, F, F1, F2)
    return nodes, "nmax"


def fit_w(c, K):
    """(w, alpha) from r_k = c[k-1] / c[k] = w (1 + (1 + alpha) / k + ...), exact fits in u = 1/k through p + 1 orders, p = 2, 3, 4,
    over the last 0.4 K and 0.6 K orders"""
    out = []
    for span in (round(0.4 * K), round(0.6 * K)):
        for p in (2, 3, 4):
            ks = [K - round(j * span / p) for j in range(p + 1)]
            A = mp.matrix(p + 1, p + 1)
            for i, k in enumerate(ks):
                for j in range(p + 1):
                    A[i, j] = (mpf(1) / k) ** j
            co = mp.lu_solve(A, mp.matrix([c[k - 1] / c[k] for k in ks]))
            out.append((co[0], co[1] / co[0] - 1))
    return out


def read_node(terms, K, node, hfrac):
    """readings (field, z_b, alpha) at the centre x + i hfrac R"""
    f, d1, d2 = node["ser"]
    h = hfrac * node["R"]
    s = mpc(0, h)
    zc = mpc(node["x"], h)
    g = taylor(terms, K, zc, horner(f, s), horner(d1, s), horner(d2, s))
    res = []
    for fi, c in enumerate(g):
        for w, al in fit_w(c, K):
            zb = zc + w
            if MUT == "im-zero":
                zb = mpc(mp.re(zb), 0)
            res.append((fi, zb, mp.re(al)))
    return res


def circle_reading(nodes, Rmin):
    """x* and delta from R^2 = a u^2 + b u + c over the nodes with R <= 4 Rmin, u = (x - x_min) / Rmin: R = bh sqrt((x - x*)^2 + delta^2)"""
    sel_ = [n for n in nodes if n["R"] <= 4 * Rmin]
    if len(sel_) < 4:
        return None
    xr = min(sel_, key=lambda n: n["R"])["x"]
    U = [(n["x"] - xr) / Rmin for n in sel_]
    Y = [(n["R"] / Rmin) ** 2 for n in sel_]
    A = mp.matrix(len(U), 3)
    for i, u in enumerate(U):
        A[i, 0], A[i, 1], A[i, 2] = u * u, u, 1
    a, b, c = mp.lu_solve(A, mp.matrix(Y))
    if a <= 0 or c - b * b / (4 * a) <= 0:
        return None
    bh = mp.sqrt(a)
    if MUT == "circle-b1":
        bh = mpf(1)
    return xr + Rmin * (-b / (2 * a)), Rmin * mp.sqrt(c - b * b / (4 * a)) / bh, mp.sqrt(a), len(sel_)


def run_series(terms, run, st, xs, rstop, do_project, dirn=-1):
    """one run: ladder, then the readings. Returns a dict of floats and strings"""
    K, ratio, dps = RUNS[run]
    if MUT == "k-small":
        K = 20
    if MUT == "ratio-big":
        ratio = "0.9"
    mp.mp.dps = dps
    t0 = time.time()
    xs, st = mpf(xs), tuple(mpf(v) for v in st)
    if do_project:
        st = (st[0], st[1], project(terms, xs, *st))
    nodes, why = ladder(terms, K, xs, st, mpf(ratio), dirn, mpf(rstop), do_project)
    Rs = [n["R"] for n in nodes]
    Rmin = min(Rs)
    if why == "crossed":
        pick = sorted((n for n in nodes if n["R"] <= 2 * Rmin), key=lambda n: n["R"])[:5]
    else:
        pick = nodes[-5:]
    hfrac = mpf(0) if MUT == "h-zero" else mpf(HFRAC)
    Is, es, xsr, als = [], [], [], {0: [], 1: [], 2: []}
    for n in pick:
        res = read_node(terms, K, n, hfrac)
        ims = sorted(mp.im(z) for _, z, _ in res)
        Is.append(ims[len(ims) // 2])
        es.append(ims[-1] - ims[0])
        xsr += [mp.re(z) for _, z, _ in res]
        for fi, _, al in res:
            als[fi].append(al)
    I = sorted(Is)[len(Is) // 2]
    e = max(max(es), max(abs(i - I) for i in Is))
    xstar = sorted(xsr)[len(xsr) // 2]
    circ = circle_reading(nodes, Rmin) if why == "crossed" else None
    Rl = nodes[-1]["R"]
    out = dict(run=run, project=do_project, end=why, nodes=len(nodes), Rmin=float(Rmin), Rlast=float(Rl), I=float(I), e=float(e),
               xstar_off=float(xstar - xs), xstar=mp.nstr(xstar, 30), alpha=[float(statistics.median(als[i])) for i in range(3)],
               sres=float(max(n["sres"] for n in nodes)), nres=float(max(n["nres"] for n in nodes)), secs=round(time.time() - t0, 1),
               circ=None if circ is None else dict(xstar=mp.nstr(circ[0], 30), delta=float(circ[1]), b=float(circ[2]), n=circ[3]))
    return out


def classify(r):
    I, e = r["I"], r["e"]
    if r["end"] == "crossed" and I > 0 and I >= 10 * e and 0.8 <= r["Rmin"] / I <= 2.0:
        return "pair"
    if r["end"] == "rstop" and abs(I) <= 3 * e:
        return "real"
    return "unresolved"


# ------------------------------------------------------------------------------------------------------------------
# planted equations
# ------------------------------------------------------------------------------------------------------------------
_e, _F, _F1, _F2 = sp.symbols("e F F1 F2")


def terms_from(expr):
    P = sp.Poly(sp.expand(expr), _F, _F1, _F2, _e)
    out = []
    for (a, b, c, m), co in zip(P.monoms(), P.coeffs()):
        co = sp.Rational(co)
        out.append((a, b, c, m, mpf(co.p) / co.q))
    return out


def plant(name):
    """(terms, start x, start state, x0, delta, kind). Linear part L = F'' - F/3 - F'/2 - 5/2 - (3/7)(eta - x0); the table is (core) x
    (F'' - 1000). pair: core = L^2 - b0^2 ((eta - x0)^2 + delta^2), the solution of L = b0 sqrt(Q) has its singularities at the zeros of Q.
    fold: Q = eta - x0. log: (eta - x0) F'' - F' - (eta - x0)(1 + F/3)."""
    kind = "pair" if name.startswith("pair") else name
    ds = name[4:] if kind == "pair" else "1e-11"
    x0, d = sp.Rational(X0S), sp.Rational(ds)
    b0 = sp.Rational(1, 10 ** 8) / d
    qs = sp.Rational("1.21") if MUT == "q-scale" and kind == "pair" else 1
    L = _F2 - _F / 3 - _F1 / 2 - sp.Rational(5, 2) - sp.Rational(3, 7) * (_e - x0)
    if kind == "pair":
        core = L ** 2 - b0 ** 2 * ((_e - x0) ** 2 + qs * d ** 2)
    elif kind == "fold":
        core = L ** 2 - b0 ** 2 * (_e - x0)
    else:
        core = (_e - x0) * _F2 - _F1 - (_e - x0) * (1 + _F / 3)
    terms = terms_from(core * (_F2 - 1000))
    x0m, dm = mpf(x0.p) / x0.q, mpf(d.p) / d.q
    xs = x0m + (2000 * dm if kind == "pair" else mpf("2e-8"))
    dd = xs - x0m
    F0, F10 = mpf(1), mpf(1) / 3
    base = F0 / 3 + F10 / 2 + mpf(5) / 2 + mpf(3) / 7 * dd
    b0m = mpf(b0.p) / b0.q
    if kind == "pair":
        dr = dm * (mpf("1.1") if MUT == "plant-state" else 1) * (mp.sqrt(mpf("1.21")) if MUT == "q-scale" else 1)
        F2 = base + b0m * mp.sqrt(dd * dd + dr * dr)
    elif kind == "fold":
        F2 = base + b0m * mp.sqrt(dd)
    else:
        F2 = F10 / dd + 1 + F0 / 3
    return terms, xs, (F0, F10, F2), x0m, dm if kind == "pair" else mpf(0), kind


def plant_task(name):
    """all four runs of a plant"""
    mp.mp.dps = 120
    terms, xs, st, x0, delta, kind = plant(name)
    ex = relN(terms, xs, *st)
    rstop = (delta if kind == "pair" else mpf("1e-11")) * mpf("1e-3")
    runs = []
    for rn in RUNS:
        for var in VARIANTS:
            mp.mp.dps = RUNS[rn][2]
            r = run_series(terms, rn, st, xs, rstop, var == "project")
            r["verdict"] = classify(r)
            r["xstar_err"] = float(mpf(r["xstar"]) - x0)
            if r["circ"]:
                r["circ"]["xstar_err"] = float(mpf(r["circ"]["xstar"]) - x0)
            runs.append(r)
    return dict(name=name, kind=kind, delta=float(delta), exact=float(ex), runs=runs)


def judge_plant(p):
    n, kind, d = p["name"], p["kind"], p["delta"]
    want = "pair" if kind == "pair" else "real"
    if wanted("plants_exact", n):
        check(f"plants_exact:{n}", p["exact"] <= 1e-60, f"N/sum|terms| at the start state {p['exact']:.2e} (bound 1e-60)")
    if wanted("series_residual", n):
        w = max(r["sres"] for r in p["runs"])
        check(f"series_residual:{n}", w <= 1e-30, f"max N/sum|terms| of the series at 0.3 R {w:.2e} (bound 1e-30)")
    if wanted("node_residual", n):
        w = max(r["nres"] for r in p["runs"] if r["project"])
        check(f"node_residual:{n}", w <= 1e-30, f"max N/sum|terms| of the stepped states {w:.2e} (bound 1e-30)")
    if wanted("plants_classified", n):
        v = [f"{r['run']}{'p' if r['project'] else 'r'}:{r['verdict']}" for r in p["runs"]]
        check(f"plants_classified:{n}", all(r["verdict"] == want for r in p["runs"]), f"want {want}: {' '.join(v)}")
    if wanted("plants_location", n):
        ok, det = True, []
        for r in p["runs"]:
            a0, a2 = r["alpha"][0], r["alpha"][2]
            if kind == "pair":
                t = [abs(r["I"] / d - 1) <= 1e-3, abs(r["xstar_err"]) <= 1e-3 * d, abs(a2 - 0.5) <= 0.02, abs(a0 - 2.5) <= 0.05]
                det.append(f"{r['run']}{'p' if r['project'] else 'r'} I/d-1 {r['I'] / d - 1:.1e} x*-x0 {r['xstar_err'] / d:.1e}d a {a0:.3f},{a2:.3f}")
            else:
                w2, w0 = (0.5, 2.5) if kind == "fold" else (0.0, 2.0)
                t = [r["end"] == "rstop", abs(r["xstar_err"]) <= 1e-2 * r["Rlast"], abs(a2 - w2) <= 0.02, abs(a0 - w0) <= 0.05]
                det.append(f"{r['run']}{'p' if r['project'] else 'r'} I {r['I']:.1e} e {r['e']:.1e} x*-x0 {r['xstar_err']:.1e} a {a0:.3f},{a2:.3f}")
            ok &= all(t)
        check(f"plants_location:{n}", ok, "; ".join(det))
    if kind == "pair" and wanted("plants_circle", n):
        ok, det = True, []
        for r in p["runs"]:
            c = r["circ"]
            if c is None:
                ok = False
                det.append(f"{r['run']}{'p' if r['project'] else 'r'} none")
                continue
            ok &= abs(c["delta"] / d - 1) <= 0.05 and abs(c["xstar_err"]) <= 0.01 * d
            det.append(f"{r['run']}{'p' if r['project'] else 'r'} delta {c['delta'] / d:.4f}d x*-x0 {c['xstar_err'] / d:.1e}d b {c['b']:.3f} n {c['n']}")
        check(f"plants_circle:{n}", ok, "; ".join(det))


# ------------------------------------------------------------------------------------------------------------------
# the traced states and the library's readings
# ------------------------------------------------------------------------------------------------------------------
def parse_trace(name):
    path = os.path.join(RAW, "trace", "out", f"{name}.err")
    states, locs = {}, {}
    for ln in open(path):
        if ln.startswith("STATE "):
            d = dict(tok.split("=", 1) for tok in ln.split()[1:])
            states[int(d["step"])] = dict(xbits=d["xbits"], F=d["F"], F1=d["F1"], F2=d["F2"])
        elif ln.startswith("LOC "):
            d = dict(tok.split("=", 1) for tok in ln.split()[1:])
            locs.setdefault(int(d["step"]), []).append(d)
    return states, locs, json.load(open(os.path.join(RAW, "trace", "out", f"{name}.json")))


def sum_parts(s, dps=120):
    mp.mp.dps = dps
    return mp.fsum(mpf(float(t)) for t in s.split(","))


def x_of(bits):
    return struct.unpack("<d", struct.pack("<Q", int(bits, 16)))[0]


def library_reading(locs):
    """(first step with a Pair field, first step with the three fields Pair, plateau steps, Im s median, x* median, min, max)"""
    sc = lambda d: float(d["rho"]) * float(d["l"])  # noqa: E731
    steps = sorted(locs)
    anyp = [s for s in steps if any(d["kind"] == "Pair" for d in locs[s])]
    sel_ = [s for s in steps if len(locs[s]) >= 3 and all(d["kind"] == "Pair" for d in locs[s][:3]) and 2.45 <= float(locs[s][0]["alpha"]) <= 2.55]
    if sel_:
        ims = [float(d["im"]) * sc(d) for s in sel_ for d in locs[s][:3]]
        xs = [float(locs[s][0]["x"]) + float(locs[s][0]["re"]) * sc(locs[s][0]) for s in sel_]
        return anyp[0], sel_[0], len(sel_), statistics.median(ims), statistics.median(xs), min(ims), max(ims)
    last = anyp[-10:]
    ims = [float(d["im"]) * sc(d) for s in last for d in locs[s] if d["kind"] == "Pair"]
    xs = [float(d["x"]) + float(d["re"]) * sc(d) for s in last for d in locs[s] if d["kind"] == "Pair"]
    return anyp[0], None, 0, statistics.median(ims), statistics.median(xs), min(ims), max(ims)


def i207_records():
    """(fi, c, prec) -> [(class, kind or tiny_kind, x_last, steps)] of the conserve-mode records of the I207 dumps"""
    out = {}
    for dd in DUMPS:
        d = os.path.join(os.path.dirname(RAW), "I207-mac", dd)
        for fn in sorted(os.listdir(d)):
            if not fn.startswith("offgrid_"):
                continue
            hdr = None
            for ln in open(os.path.join(d, fn)):
                ln = ln.strip()
                if not ln.startswith("{"):
                    hdr = ln
                    continue
                if hdr is None or "--mode conserve" not in hdr:
                    continue
                r = json.loads(ln)
                if not {"class", "fi", "c", "x_last", "steps"} <= r.keys():
                    continue
                c = r["c"][0] if isinstance(r["c"], list) else r["c"]
                prec = "qd" if "--prec qd" in hdr else "dd"
                out.setdefault((r["fi"], c, prec), []).append((r["class"], r.get("kind") or r.get("tiny_kind") or "", r["x_last"], r["steps"]))
    return out


def state_task(args):
    """the start state, the library's reading, state_on_n and the four runs and the scan of one point"""
    name, with_runs, scan = args
    label, fi, c, lane, mirror = POINTS[name]
    states, locs, js = parse_trace(name)
    first, first3, nplat, ref, xref, lo, hi = library_reading(locs)
    s = states[first]
    x = mpf(x_of(s["xbits"]))
    st = [sum_parts(s["F"]), sum_parts(s["F1"]), sum_parts(s["F2"])]
    if MUT == "mirror-sign" and mirror:
        st[2] = -st[2]
    terms = real_terms()
    mp.mp.dps = 120
    son = float(relN(terms, x, *st))
    rec = dict(name=name, label=label, lane=lane, first=first, first3=first3, nplat=nplat, ref=ref, xref=xref, lo=lo, hi=hi,
               state_on_n=son, xs=x_of(s["xbits"]), end=(js["class"], js.get("kind") or js.get("tiny_kind") or "", js["x_last"], js["steps"]),
               state=[mp.nstr(v, 70) for v in st], runs=[], scan=[])
    if not with_runs:
        return rec
    refim = rec["ref"] if name not in REF_OF else library_reading(parse_trace(REF_OF[name])[1])[3]
    rec["refim"] = refim
    rstop = refim * 1e-3
    for rn in RUNS:
        for var in VARIANTS:
            mp.mp.dps = RUNS[rn][2]
            stv = list(st)
            if MUT == "runs-state" and rn == "B":
                stv[0] = stv[0] * (1 + mpf("1e-9"))
            r = run_series(terms, rn, stv, x, rstop, var == "project")
            r["verdict"] = classify(r)
            rec["runs"].append(r)
            print(f"  {name} {rn} {var}: {r['verdict']} I {r['I']:.4e} e {r['e']:.1e} Rmin {r['Rmin']:.3e} {r['end']} {r['nodes']} nodes {r['secs']} s",
                  file=sys.stderr, flush=True)
    if scan:
        for eps in SCAN_EPS:
            mp.mp.dps = RUNS["A"][2]
            stv = [st[0] * (1 + mpf(eps)), st[1], st[2]]
            r = run_series(terms, "A", stv, x, rstop, True)
            r["verdict"] = classify(r)
            r["eps"] = eps
            rec["scan"].append(r)
            print(f"  {name} scan {eps}: {r['verdict']} I {r['I']:.4e} {r['end']} {r['secs']} s", file=sys.stderr, flush=True)
    return rec


def verdict_of(rec):
    runs = rec["runs"]
    vs = {r["verdict"] for r in runs}
    Is = [r["I"] for r in runs]
    med = statistics.median(Is)
    spread = (max(Is) - min(Is)) / abs(med) if med else float("inf")
    if vs == {"pair"} and spread <= 0.10:
        return "pair", med, spread
    if vs == {"real"}:
        return "real", med, spread
    return "unresolved", med, spread


def judge_point(rec, recs):
    n = rec["name"]
    label, fi, c, lane, mirror = POINTS[n]
    bound = 1e-28 if lane == "dd" else 1e-58
    if wanted("state_on_n", n):
        check(f"state_on_n:{n}", rec["state_on_n"] <= bound, f"{label}: lane state N/sum|terms| {rec['state_on_n']:.2e} (bound {bound:.0e}), step {rec['first']}")
    if wanted("trace_matches", n):
        got = rec["end"]
        i207 = I207.get((fi, c, lane), [])
        want = i207 if MUT != "trace-swap" else I207.get((POINTS[TRACE_SWAP][1], POINTS[TRACE_SWAP][2], "dd"), [])
        ok = any(g[0] == got[0] and g[1] == got[1] and g[2] == got[2] and g[3] == got[3] for g in want)
        check(f"trace_matches:{n}", ok, f"{label}: trace {got[0]} {got[1]} x_last {got[2]!r} steps {got[3]}; I207 dump has {len(i207)} conserve records, "
              f"{'one equal' if ok else 'none equal'}")
    if mirror and wanted("mirror", n):
        ok = True
        mstates, _, _ = parse_trace(n)
        pstates, _, _ = parse_trace(mirror)
        steps = sorted(set(mstates) | set(pstates))
        neg = 0
        for s_ in steps:
            if s_ not in mstates or s_ not in pstates:
                ok = False
                continue
            a, b = mstates[s_], pstates[s_]
            fl = -1 if MUT == "mirror-sign" else 1
            same_x = a["xbits"] == b["xbits"]
            same = all(sum_parts(a[k]) == -sum_parts(b[k]) * (fl if k == "F2" else 1) for k in ("F", "F1", "F2"))
            neg += same_x and same
        ok = ok and neg == len(steps)
        check(f"mirror:{n}", ok, f"{label}: {neg} of {len(steps)} traced steps have exactly the negated state of {POINTS[mirror][0]} at the same x")
    if rec["runs"]:
        v, med, spread = verdict_of(rec)
        rec["verdict"], rec["Imed"], rec["spread"] = v, med, spread
        if wanted("series_residual", n):
            w = max(r["sres"] for r in rec["runs"])
            check(f"series_residual:{n}", w <= 1e-30, f"max N/sum|terms| of the series at 0.3 R {w:.2e}")
        if wanted("node_residual", n):
            w = max(r["nres"] for r in rec["runs"] if r["project"])
            check(f"node_residual:{n}", w <= 1e-30, f"max N/sum|terms| of the stepped states {w:.2e}")
        if wanted("runs_agree", n):
            vs = [r["verdict"] for r in rec["runs"]]
            ok = len(set(vs)) == 1 and (vs[0] != "pair" or spread <= 0.10)
            check(f"runs_agree:{n}", ok, f"{label}: {' '.join(f'{r['run']}{'p' if r['project'] else 'r'}:{r['verdict']}' for r in rec['runs'])}; "
                  f"spread of I {spread:.1e}")


I207 = {}


# ------------------------------------------------------------------------------------------------------------------
# reports
# ------------------------------------------------------------------------------------------------------------------
def report_points(recs):
    print("\nTable 1. The library's reading and the independent reading (x units; I is a spread over fits and fields, not a bound)")
    print(f"{'point':14s} {'lane':4s} {'start':>5s} {'lib Im s':>10s} {'run':>5s} {'verdict':>10s} {'I':>11s} {'e':>9s} {'R_min':>10s} "
          f"{'ends':>7s} {'I/lib':>6s}")
    for n in FULL:
        rec = recs.get(n)
        if not rec or not rec["runs"]:
            continue
        for r in rec["runs"]:
            print(f"{rec['label']:14s} {rec['lane']:4s} {rec['first']:5d} {rec['refim']:10.4e} {r['run'] + ('p' if r['project'] else 'r'):>5s} "
                  f"{r['verdict']:>10s} {r['I']:11.4e} {r['e']:9.1e} {r['Rmin']:10.3e} {r['end']:>7s} {r['I'] / rec['refim']:6.3f}")
    print("\nTable 2. The verdict of each point")
    print(f"{'point':14s} {'verdict':>10s} {'median I':>11s} {'spread':>7s} {'library':>10s} {'I/lib':>6s} {'vs library':>10s} {'alpha F,F1,F2 (A project)':>26s} "
          f"{'x* own - lib':>13s} {'circle d/I':>10s}")
    for n in FULL:
        rec = recs.get(n)
        if not rec or not rec["runs"]:
            continue
        v, med, spread = rec["verdict"], rec["Imed"], rec["spread"]
        ratio = med / rec["refim"]
        agree = "agrees" if v == "pair" and 0.5 <= ratio <= 2 else ("differs" if v == "pair" else "-")
        a = rec["runs"][0]
        xd = "-"
        if rec["xref"] is not None and a["end"] == "crossed":
            mp.mp.dps = 60
            xd = f"{float(mpf(a['xstar']) - mpf(repr(rec['xref']))):.2e}"
        circ = f"{a['circ']['delta'] / a['I']:.3f}" if a["circ"] else "-"
        print(f"{rec['label']:14s} {v:>10s} {med:11.4e} {spread:7.1e} {rec['refim']:10.4e} {ratio:6.3f} {agree:>10s} "
              f"{a['alpha'][0]:8.3f},{a['alpha'][1]:6.3f},{a['alpha'][2]:6.3f} {xd:>13s} {circ:>10s}")
    print("\nTable 3. The state scan: F x (1 + eps), run A, project (verdict, I)")
    cols = SCAN_EPS
    print(f"{'point':14s} " + " ".join(f"{e:>14s}" for e in cols))
    for n in FULL:
        rec = recs.get(n)
        if not rec or not rec["scan"]:
            continue
        print(f"{rec['label']:14s} " + " ".join(f"{(r['verdict'][:4] + ' ' + format(r['I'], '.3e')):>14s}" for r in rec["scan"]))
    print("\nTable 4. The library's reference reading, from the LOC lines of the traced scans")
    print(f"{'point':14s} {'lane':4s} {'first any Pair':>14s} {'first all 3':>11s} {'plateau':>7s} {'Im s median':>12s} {'[min, max]':>24s} {'x* (library)':>20s}")
    for n in ALL_POINTS:
        rec = recs.get(n)
        if not rec:
            continue
        print(f"{rec['label']:14s} {rec['lane']:4s} {rec['first']:14d} {str(rec['first3']):>11s} {rec['nplat']:7d} {rec['ref']:12.4e} "
              f"[{rec['lo']:.3e}, {rec['hi']:.3e}] {'-' if rec['xref'] is None else repr(rec['xref']):>20s}")


def report_plants(plants):
    print("\nTable 5. The planted equations (truth known exactly), four runs each")
    print(f"{'plant':12s} {'run':>4s} {'verdict':>10s} {'I/delta':>10s} {'e/I':>8s} {'x*-x0':>10s} {'alpha F,F2':>14s} {'circle d/delta':>14s} {'ends':>7s} {'s':>6s}")
    for p in plants:
        for r in p["runs"]:
            d = p["delta"]
            circ = f"{r['circ']['delta'] / d:.4f}" if r["circ"] and d else "-"
            ratio = f"{r['I'] / d:10.6f}" if d else f"{r['I']:10.1e}"
            ei = f"{r['e'] / r['I']:8.1e}" if r["I"] else "-"
            print(f"{p['name']:12s} {r['run'] + ('p' if r['project'] else 'r'):>4s} {r['verdict']:>10s} {ratio} {ei:>8s} {r['xstar_err']:10.2e} "
                  f"{r['alpha'][0]:7.3f},{r['alpha'][2]:6.3f} {circ:>14s} {r['end']:>7s} {r['secs']:6.1f}")


def graph(recs, path, run_sha=None):
    """Own Im s against the library's, per point, on log axes: a pair is a circle, real a square, unresolved a triangle; the band is the
    rule's factor 2 around the diagonal. The ring marks the dd lane of (1.5, 1e4) against the library's own dd reading."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "phase2", "nonradial"))  # in-repo copy of the skill's data_graphs.py
    import data_graphs as dg
    rows = [recs[n] for n in FULL if n in recs and recs[n].get("runs")]
    W, px, py, pw, ph = 720, 96, 84, 520, 520
    svg = dg.Svg(W)
    svg.text(16, 24, "Im s of the nearest singularity pair: this reader against the library's locate", size=14, fill=dg.INK, weight="bold")
    svg.text(16, 42, "The point is the median of four runs; the spread over the runs is at most 1e-7 relative, not a bound. "
             "Inside the band: agrees (0.5 to 2).", size=11)
    lo, hi = 1e-15, 1e-10
    xmap, ymap = dg.axes(svg, px, py, pw, ph, (lo, hi, "log"), (lo, hi, "log"), "library's Im s (x units)", "own Im s (x units)",
                         xfmt=lambda v: "%g" % v, yfmt=lambda v: "%g" % v)
    band = [(lo, 2 * lo), (hi / 2, hi), (hi, hi), (hi, hi / 2), (2 * lo, lo), (lo, lo)]
    pts = " ".join(f"{xmap(x):.1f},{ymap(y):.1f}" for x, y in band)
    svg.add(f'<polygon points="{pts}" fill="{dg.SERIES[2]}" fill-opacity="0.15"/>')
    svg.line(xmap(lo), ymap(lo), xmap(hi), ymap(hi), dg.INK, 1.5)
    shape = dict(pair="circle", real="square", unresolved="triangle")
    col = dict(pair=dg.SERIES[0], real=dg.SERIES[1], unresolved=dg.SERIES[3])
    for r in rows:
        v = r["verdict"]
        if r["Imed"] > 0:
            dg.marker(svg, shape[v], xmap(r["refim"]), ymap(r["Imed"]), col[v],
                      f"{r['label']}: {v}, own {r['Imed']:.4e}, library {r['refim']:.4e}, ratio {r['Imed'] / r['refim']:.3f}")
    dd = recs.get("p1.5_1e4_dd")
    if dd and dd.get("runs") and dd["Imed"] > 0:
        dg.callout(svg, xmap(dd["ref"]), ymap(dd["Imed"]), "(1.5, 1e4) dd lane against the library's dd reading: 1.11", dx=70, dy=-8)
    dg.legend(svg, px + pw, py + ph + 52, [(k, col[k]) for k in ("pair", "real", "unresolved")])
    height = dg.footnote(svg, [f"numbers from pair_check.py {(run_sha or SHA)[:12]}, drawn by {SHA[:12]}"], dg.host_specs(),
                         ["the 13 points sit on the diagonal to 4 digits, so the markers overlap; the hover text gives each value"], py + ph + 60,
                         repo_url="https://github.com/nmoinvaz/negative-mass")
    with open(path, "w") as fh:
        fh.write(svg.finish(height))


# ------------------------------------------------------------------------------------------------------------------
# controls
# ------------------------------------------------------------------------------------------------------------------
def control_task(name):
    only, items, fails, what = MUTATIONS[name]
    plants = sorted({i for k, v in items.items() for i in v if i in PLANTS})
    pts = sorted({i for k, v in items.items() for i in v if i in POINTS})
    cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", f"--only={only}", "--no-scan", f"--raw={RAW}"]
    if plants:
        cmd.append("--plants=" + ",".join(plants))
    if pts:
        cmd.append("--points=" + ",".join(pts))
    t0 = time.time()
    p = subprocess.run(["nice", "-n", "19"] + cmd, capture_output=True, text=True)
    measured = sorted(ln[7:].split(": ", 1)[0] for ln in p.stdout.splitlines() if ln.startswith("[FAIL] "))
    miss = [pat for pat in fails if not any(fnmatch.fnmatch(m, pat) for m in measured)]
    stray = [m for m in measured if not any(fnmatch.fnmatch(m, pat) for pat in fails)]
    ok = not miss and not stray and bool(measured) and "Traceback" not in p.stderr
    line = (f"[{'PASS' if ok else 'FAIL'}] control {name} ({what}): {len(measured)} checks fail {measured[:12]}{'...' if len(measured) > 12 else ''}; "
            f"declared and not failing {miss}; failing and not declared {stray}; {time.time() - t0:.0f} s")
    if "Traceback" in p.stderr:
        line += "\n" + p.stderr[-1500:]
    return ok, line


def run_controls():
    names = [MUT] if MUT in MUTATIONS else list(MUTATIONS)
    print(f"\n{len(names)} controls: each in its own process, {JOBS} at a time; the declared failing set against the measured one", flush=True)
    from concurrent.futures import ThreadPoolExecutor
    n_on = 0
    with ThreadPoolExecutor(JOBS) as ex:
        for ok, line in ex.map(control_task, names):
            print(line, flush=True)
            n_on += ok
    print(f"{n_on} of {len(names)} controls fire on target", flush=True)
    return n_on == len(names)


# ------------------------------------------------------------------------------------------------------------------
def pool_map(fn, tasks):
    if JOBS <= 1 or len(tasks) <= 1:
        return [fn(t) for t in tasks]
    import multiprocessing as mpc_
    with mpc_.get_context("fork").Pool(JOBS, initializer=lambda: os.nice(19)) as pool:
        return pool.map(fn, tasks, chunksize=1)


def main():
    t0 = time.time()
    global SHA
    sha = SHA = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()
    try:
        import gmpy2
        gv = gmpy2.version()
    except ImportError:
        gv = "none"
    print(f"pair_check.py sha256 {sha}; python {sys.version.split()[0]}, mpmath {mp.__version__} backend {mp.libmp.BACKEND}, gmpy2 {gv}, "
          f"sympy {sp.__version__}; mutate = {MUT}", flush=True)
    if MUT is not None and MUT not in MUTATIONS:
        print(f"unknown mutation {MUT}")
        return 2
    if "controls-only" in OPTS:
        return 0 if run_controls() else 1
    if "from" in OPTS:
        data = json.load(open(OPTS["from"]))
        report_plants(data["plants"])
        report_points(data["points"])
        if "graph" in OPTS:
            graph(data["points"], OPTS["graph"], data.get("sha") or OPTS.get("run-sha"))
        return 0
    if RAW is None or not os.path.isdir(os.path.join(RAW, "trace", "out")):
        print("--raw=DIR (the raw folder I307-dh170) is required")
        return 2
    I207.update(i207_records() if (wanted("trace_matches")) else {})
    if wanted("n_terms"):
        check_n_terms()
    pts = [p for p in sel("points", ALL_POINTS) if p in POINTS]
    plant_names = [p for p in sel("plants", PLANTS) if p in PLANTS]
    runs_wanted = any(wanted(c) for c in ("series_residual", "node_residual", "runs_agree"))
    need_plants = any(wanted(c) for c in ("plants_exact", "series_residual", "node_residual", "plants_classified", "plants_location", "plants_circle"))
    plants = []
    if need_plants and (MUT is None or any(k in MUTATIONS[MUT][1] for k in ("plants_exact", "series_residual", "node_residual", "plants_classified",
                                                                        "plants_location", "plants_circle"))):
        plants = pool_map(plant_task, plant_names)
        for p in plants:
            judge_plant(p)
        if MUT is None:
            report_plants(plants)
    recs = {}
    need_points = any(wanted(c) for c in ("state_on_n", "trace_matches", "mirror", "runs_agree"))
    if pts and need_points and (MUT is None or any(k in ("state_on_n", "trace_matches", "mirror", "runs_agree") for k in MUTATIONS[MUT][1])):
        scan = "no-scan" not in OPTS and MUT is None
        tasks = [(p, runs_wanted and p in FULL and (MUT is None or "runs_agree" in MUTATIONS[MUT][1]), scan and p in FULL) for p in pts]
        for rec in pool_map(state_task, tasks):
            recs[rec["name"]] = rec
        for p in pts:
            judge_point(recs[p], recs)
        if MUT is None:
            report_points(recs)
    bad = [n for n, ok in RESULTS if not ok]
    print(f"\n{len(RESULTS)} checks, {len(bad)} failed {bad}; {time.time() - t0:.0f} s", flush=True)
    if "dump" in OPTS:
        os.makedirs(OPTS["dump"], exist_ok=True)
        json.dump(dict(sha=sha, plants=plants, points=recs, results=RESULTS), open(os.path.join(OPTS["dump"], "pair_check.json"), "w"), indent=1, default=str)
    if "graph" in OPTS and MUT is None:
        graph(recs, OPTS["graph"])
    rc = 1 if bad else 0
    if MUT is None and ONLY is None and "no-controls" not in OPTS:
        rc |= 0 if run_controls() else 1
    return rc if MUT is None else 0


if __name__ == "__main__":
    sys.exit(main())
