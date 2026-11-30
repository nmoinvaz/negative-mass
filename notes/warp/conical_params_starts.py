#!/usr/bin/env python3
"""#417: the series starts of #167 and #183 against #180's certified germs.

The certified germ of (F_inf, C) is #180's Theorem D solution on [eta_R, inf) (data (G_0, zeta_0) at eta_0 = eta_R, Phi = (F_inf, c*)).
This script builds it at 60 digits (mpmath port of #180's reduced system, Gragg-Bulirsch-Stoer steps, chord Newton on Phi started from
#180's float64 solve), integrates it to the start eta = L_s that a scan used, and compares (F, F', F'') with the n <= 17 series at L_s.
conical_params.py and conical_global.py are imported unchanged.
"""
import glob
import hashlib
import json
import math
import os
import pickle
import signal
import subprocess
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPTS.get("mutate")
ONLY = OPTS["only"].split(",") if "only" in OPTS else None

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

# conical_params and conical_global parse sys.argv at import; hide ours
_argv, sys.argv = sys.argv, [sys.argv[0]]
import conical_global as cg  # noqa: E402
import conical_params as cp  # noqa: E402
sys.argv = _argv

DPS0 = DPS = int(OPTS.get("dps", 44))   # working digits of the certified germ
SIG_END = mp.mpf(10) ** -(DPS - 4)   # the integration to infinity stops at sigma = eta^-2 = SIG_END
GBS_TOL = mp.mpf(10) ** -(DPS - 10)
KMAX = 10
RAW = os.path.expanduser(OPTS.get("raw", "~/Source/negative-mass-raw/I183-rpi5"))
LADDER = [200 * 4 ** k for k in range(7)]
RESULTS = []
STEP_MIN = mp.mpf(10) ** -10   # an accepted step below this stops the integration (ContinuationStop)
CAP = float(OPTS.get("cap", 600))       # wall seconds for one pair; a pair over it is a "timeout" row, not covered
CAP200 = float(OPTS.get("cap200", 120))  # wall seconds for the inward continuation to 200 (no bar); over it is stored as inward_error


class PairTimeout(Exception):
    pass


class ContinuationStop(RuntimeError):
    """the reduced system's integration cannot advance: the controller shrinks the accepted step with the distance to a
    divergence of the reduced variables (z = zeta/sigma) and never arrives. A statement about the reduced continuation
    (below eta_R, uncertified), not about F."""

    def __init__(self, t, y):
        super().__init__(f"step below {mp.nstr(STEP_MIN, 2)} at t = {mp.nstr(t, 15)}, y = {[mp.nstr(v, 5) for v in y]}")
        self.t = t


def _on_alarm(sig, frm):
    raise PairTimeout("wall cap")


signal.signal(signal.SIGALRM, _on_alarm)


def arm(sec):
    """raise PairTimeout in the main thread after sec wall seconds (0 disarms); --mutate=no-cap makes it a no-op."""
    if MUT != "no-cap":
        signal.setitimer(signal.ITIMER_REAL, max(sec, 0))


def check(name, ok, detail):
    RESULTS.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)


def wanted(name):
    return ONLY is None or name in ONLY


def fr_mp(x):
    x = Fr(x)
    return mp.mpf(x.numerator) / x.denominator


# ---------------------------------------------------------------------------------------------------------------
# the reduced system of #180 at 60 digits
# ---------------------------------------------------------------------------------------------------------------
def e_solve(G, sg, y):
    """e = 1 - 2 a x of the huge root x of P(-x) = 0, by the fixed point of (1-e)^2 (km - kap e) = 4 a^2 Q (conical_params.md, algebra (a))."""
    om = 2 / y
    b, a = G * G * sg, G * sg
    kap = 1 - b + sg
    c = 1 + 2 * sg
    km = -(2 * sg + 2 * sg * sg - 6 * b * sg) - (b - sg) * om
    if MUT == "port-km":
        km = -km
    e = km / kap
    tol = mp.mpf(10) ** -(DPS + 5)
    for _ in range(200):
        Q = om * om + 2 * c * (1 - e) - c * c
        en = (km - 4 * a * a * Q / (1 - e) ** 2) / kap
        if abs(en - e) <= tol * abs(en):
            return en, a
        e = en
    raise RuntimeError("e_solve did not converge")


def rhs_factory(s0):
    def rhs(tau, Y):
        L, z = Y
        sg = s0 * mp.exp(-2 * tau)
        zeta = sg * z
        y = 4 + zeta
        e, _ = e_solve(mp.exp(L), sg, y)
        f = -zeta ** 2 / 2 + y * y * e / 2 - sg * y * y
        return [sg * y, f / sg]
    return rhs


class IntLog:
    def __init__(self):
        self.steps = self.evals = self.rejected = 0
        self.maxerr = mp.mpf(0)


def gbs_step(f, t, y, H, kmax, log):
    """modified midpoint with n_j = 2j substeps, extrapolated in h^2 (the scheme of #372); returns the value and an error estimate."""
    nv = len(y)
    f0 = f(t, y)
    log.evals += 1
    rows = []
    for j in range(1, kmax + 1):
        n = 2 * j
        h = H / n
        z0 = list(y)
        z1 = [y[i] + h * f0[i] for i in range(nv)]
        for m in range(1, n):
            fz = f(t + m * h, z1)
            log.evals += 1
            z2 = [z0[i] + 2 * h * fz[i] for i in range(nv)]
            z0, z1 = z1, z2
        fn = f(t + H, z1)
        log.evals += 1
        row = [[(z0[i] + z1[i] + h * fn[i]) / 2 for i in range(nv)]]
        for c in range(1, j):
            r = mp.mpf(n) ** 2 / mp.mpf(2 * (j - c)) ** 2 - 1
            prev = rows[j - 2][c - 1]
            row.append([row[c - 1][i] + (row[c - 1][i] - prev[i]) / r for i in range(nv)])
        rows.append(row)
    best, prev = rows[-1][-1], rows[-1][-2]
    err = max(abs(best[i] - prev[i]) / (1 + abs(best[i])) for i in range(nv))
    return best, err


def integrate(f, t0, y0, t1, tol, kmax=KMAX, H0=mp.mpf("0.5"), Hmax=mp.mpf(3), log=None):
    """y(t1) from y(t0); step halved until the extrapolation error is below tol, grown x1.5 when it is below tol/1e6."""
    log = log if log is not None else IntLog()
    t, y = mp.mpf(t0), list(y0)
    t1 = mp.mpf(t1)
    if t1 == t:
        return y, log
    sgn = 1 if t1 > t else -1
    H = H0
    while sgn * (t1 - t) > 0:
        clipped = not (H < sgn * (t1 - t))
        Hs = sgn * (t1 - t) if clipped else H
        while True:
            ynew, err = gbs_step(f, t, y, sgn * Hs, kmax, log)
            if err <= tol:
                break
            Hs /= 2
            log.rejected += 1
            if Hs < mp.mpf(10) ** -10:
                raise RuntimeError("step size underflow")
        log.steps += 1
        log.maxerr = max(log.maxerr, err)
        t, y = t + sgn * Hs, ynew
        if Hs < STEP_MIN and not clipped and MUT != "no-guard":
            raise ContinuationStop(t, y)
        fac = mp.mpf("0.8") * (tol / err) ** (mp.mpf(1) / (2 * kmax - 1)) if err > 0 else 2
        H = min(Hmax, Hs * min(mp.mpf(2), max(mp.mpf("0.5"), fac)))
    return y, log


def set_dps(d):
    """switch the working precision of the germ (the precision check runs the same code at a second value)."""
    global DPS, SIG_END, GBS_TOL
    DPS = d
    SIG_END = mp.mpf(10) ** -(d - 4)
    GBS_TOL = mp.mpf(10) ** -(d - 10)
    if MUT == "prec-low" and d == DPS0:
        SIG_END = mp.mpf(10) ** -12   # the tail of the integration to infinity cut early
    mp.mp.dps = d


def phi_mp(G0, zeta0, eta0, log=None):
    """(G_inf, c) of the solution with data (G_0, zeta_0) at eta_0, as conical_params.phi but at DPS digits."""
    eta0 = mp.mpf(eta0)
    s0 = 1 / eta0 ** 2
    T = mp.log(s0 / SIG_END) / 2
    z0 = zeta0 * eta0 ** 2
    if MUT == "phi-z":
        z0 = zeta0 * eta0
    (L, z), log = integrate(rhs_factory(s0), 0, [mp.log(G0), z0], T, GBS_TOL, log=log)
    sg = s0 * mp.exp(-2 * T)
    Linf = L + 2 * sg
    Ginf = mp.exp(Linf)
    return Ginf, z + 4 * (Ginf ** 2 + 7) * (mp.log(eta0) + T), log


def state_from(G, zeta, eta):
    """(F, F', F'') of the solution at eta from G = F and zeta = y - 4, y = eta^3 F'/F, through the huge root: q = -x p^2, F'' = (q - p)/eta^2."""
    eta = mp.mpf(eta)
    sg = 1 / eta ** 2
    y = 4 + zeta
    e, a = e_solve(G, sg, y)
    x = (1 - e) / (2 * a)
    p = sg * y * G
    q = -x * p * p
    if MUT == "q-sign":
        q = -q
    return [G, p / eta, (q - p) * sg]


# ---------------------------------------------------------------------------------------------------------------
# the certified germ: (G_0, zeta_0) at eta_0 = eta_R with Phi = (F_inf, c*), chord Newton at DPS digits
# ---------------------------------------------------------------------------------------------------------------
def fd_jacobian(f, v, eta0):
    """float64 Jacobian of (G_inf, (c - c*)/eta0^2) in (G_0, zeta_0), as inside conical_params.newton_solve."""
    Gi, c, _, _ = cp.phi("real", v[0], v[1], float(eta0))
    h0, h1 = 1e-7 * v[0], 1e-8
    G1, c1, _, _ = cp.phi("real", v[0] + h0, v[1], float(eta0))
    G2, c2, _, _ = cp.phi("real", v[0], v[1] + h1, float(eta0))
    return np.array([[(G1 - Gi) / h0, (G2 - Gi) / h1], [(c1 - c) / eta0 ** 2 / h0, (c2 - c) / eta0 ** 2 / h1]])


def germ(f, C, eta0, log=None):
    """f > 0. Returns dict(G0, zeta0, iters, resG, resc, phis) with Phi(G0, zeta0) = (f, c*) to 10^-(DPS-12)."""
    log = log if log is not None else IntLog()
    fm = fr_mp(f)
    cs = cp.c_from_C(f, C)
    cstar = fr_mp(cs)
    v64, it64, _, _ = cp.newton_solve(float(f), float(cs), eta0, cp.initial_guess(f, C, eta0))
    if it64 >= 25:
        raise RuntimeError(f"float64 start did not converge for F {float(f)} C {float(C)} eta0 {eta0}")
    J = fd_jacobian(f, v64, eta0)
    Jinv = np.linalg.inv(J)
    Jm = [[mp.mpf(Jinv[i][k]) for k in range(2)] for i in range(2)]
    e2 = mp.mpf(eta0) ** 2
    v = [mp.mpf(v64[0]), mp.mpf(v64[1])]
    tol = mp.mpf(10) ** -(DPS - 12)
    for it in range(30):
        Gi, c, _ = phi_mp(v[0], v[1], eta0, log)
        r0, r1 = (Gi - fm) / fm, (c - cstar) / (1 + abs(cstar))
        if abs(r0) <= tol and abs(r1) <= tol:
            return dict(G0=v[0], zeta0=v[1], iters=it, resG=r0, resc=r1, float_iters=it64)
        s0_, s1_ = Gi - fm, (c - cstar) / e2
        v = [v[0] - (Jm[0][0] * s0_ + Jm[0][1] * s1_), v[1] - (Jm[1][0] * s0_ + Jm[1][1] * s1_)]
    raise RuntimeError(f"chord Newton did not converge: F {float(f)} C {float(C)} eta0 {eta0} residuals {mp.nstr(r0, 3)} {mp.nstr(r1, 3)}")


def sweep(G0, zeta0, eta0, Ls, log=None):
    """(F, F', F'') of the germ at each L in Ls (ascending or not), by outward and inward integration of the reduced system from eta_0."""
    log = log if log is not None else IntLog()
    eta0m = mp.mpf(eta0)
    s0 = 1 / eta0m ** 2
    out = {}
    rhs = rhs_factory(s0)
    for side in (1, -1):
        todo = sorted([L for L in Ls if (L >= eta0) == (side == 1)], reverse=(side == -1))
        t, Y = mp.mpf(0), [mp.log(G0), zeta0 * eta0m ** 2]
        for L in todo:
            tau = mp.log(mp.mpf(L) / eta0m)
            Y, log = integrate(rhs, t, Y, tau, GBS_TOL, log=log)
            t = tau
            sg = s0 * mp.exp(-2 * tau)
            out[L] = state_from(mp.exp(Y[0]), sg * Y[1], L)
    return out, log


# ---------------------------------------------------------------------------------------------------------------
# the series at a start, in mpmath, from the pickled coefficients of conical_global.py (n <= 17)
# ---------------------------------------------------------------------------------------------------------------
_COEF = {}


def ser_coefs(fi, c):
    key = (Fr(fi), Fr(c))
    if key not in _COEF:
        g, _ = cg.get_series()
        Fi, a4 = cg.cl.Fi, sp.Symbol("a4_0", real=True)
        sub = {Fi: sp.Rational(key[0].numerator, key[0].denominator), a4: sp.Rational(key[1].numerator, key[1].denominator)}
        out = {}
        for (n, j), v in g.d.items():
            val = sp.Rational(v.subs(sub))
            out[(n, j)] = mp.mpf(val.p) / val.q
        _COEF[key] = out
    return _COEF[key]


def ser_state(fi, c, L, kmax=17):
    """(F, F', F'') of the series through eta^-kmax at eta = L > 0."""
    co = ser_coefs(fi, c)
    if MUT == "ser-k13":
        kmax = min(kmax, 13)
    nu, t = 1 / mp.mpf(L), mp.log(mp.mpf(L))
    G, p, q = fr_mp(fi), mp.mpf(0), mp.mpf(0)
    for (n, j), val in co.items():
        if n > kmax:
            continue
        tj = t ** j
        tj1 = t ** (j - 1) if j >= 1 else 0
        tj2 = t ** (j - 2) if j >= 2 else 0
        G += val * nu ** n * tj
        p += val * nu ** n * (-n * tj + j * tj1)
        q += val * nu ** n * (n * n * tj - 2 * n * j * tj1 + j * (j - 1) * tj2)
    return [G, p * nu, (q - p) * nu ** 2]


_NMON = []


def n_resid(F, F1, F2, eta):
    """|N| / sum |terms| of det_classify's N at the state, in mpmath."""
    if not _NMON:
        _NMON.extend(cg.n_monomials())
    v = s = mp.mpf(0)
    eta = mp.mpf(eta)
    for a, b, c, m, co in _NMON:
        t = co * F ** a * F1 ** b * F2 ** c * eta ** m
        v += t
        s += abs(t)
    return abs(v) / s


def start_rung(fi, c, bar=None, ladder=LADDER):
    """the scans' start rule: the smallest rung of the ladder 200 4^k whose series state has |N| / sum|terms| <= 1e-20; None if none."""
    bar = bar if bar is not None else (mp.mpf(10) ** -10 if MUT == "start-bar" else mp.mpf(10) ** -20)
    for L in ladder:
        S = ser_state(fi, c, L)
        if n_resid(S[0], S[1], S[2], L) <= bar:
            return L
    return None


# ---------------------------------------------------------------------------------------------------------------
# the scans' pairs and starts (the dumps of #183's run of record; #167's 187 grid points are among them)
# ---------------------------------------------------------------------------------------------------------------
FLOOR = mp.mpf(10) ** -30   # relative floor of the comparison: the scans' dd start state rounds at ~5e-32, the germ at ~1e-37
GRID167_F = [0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, -0.5, -1, -2]
GRID167_C = [-3000, -1000, -300, -100, -30, -10, -3, -1, 0, 1, 3, 10, 30, 100, 300, 1000, 3000]


def load_universe():
    """{(fi, c_hi, c_lo): [records with a start]}; a record keeps the start L and the residuals the crate stored."""
    U = {}
    for d in ("dump_run_03a", "dump_run_03b"):
        for fn in sorted(glob.glob(f"{RAW}/{d}/*.jsonl")):
            for ln in open(fn):
                if not ln.startswith("{"):
                    continue
                r = json.loads(ln)
                if "fi" not in r or "c" not in r or r["fi"] == 0:
                    continue
                L = r.get("l", r.get("start_l"))
                if not L:
                    continue
                cc = r["c"]
                c0, c1 = (cc[0], cc[1]) if isinstance(cc, list) else (cc, 0.0)
                U.setdefault((r["fi"], c0, c1), []).append(dict(L=L, resid=r.get("resid", r.get("n_rel_start")), resids=r.get("resids"),
                                                                 n200=r.get("n_rel_200"), file=os.path.basename(fn)))
    return U


def pair_exact(key):
    return Fr(key[0]), Fr(key[1]) + Fr(key[2])


def eta_R_pair(f, C):
    """eta_R of #180 for (f, C); f < 0 through (f, C) -> (-f, -C), as in #180's table."""
    return cp.eta_R(-f, -C) if f < 0 else cp.eta_R(f, C)


def universe_table(U):
    """list of dict(key, f, C, etaR, Ls) sorted by key"""
    out = []
    for key in sorted(U):
        f, C = pair_exact(key)
        out.append(dict(key=key, f=f, C=C, etaR=eta_R_pair(f, C), Ls=sorted({r["L"] for r in U[key]})))
    return out


def klass(etaR, L):
    return "planted" if etaR <= 200 else ("scan" if L >= etaR else "outside")


def sample_pairs(tab):
    """six pairs by a fixed rule: in each class (planted, scan) the F > 0 pairs at quantiles 0.1 and 0.9 of eta_R and the F < 0 pair at 0.5."""
    out = []
    for cls in ("planted", "scan"):
        rows = sorted([t for t in tab if klass(t["etaR"], t["Ls"][0]) == cls], key=lambda t: (t["etaR"], t["key"]))
        pos, neg = [t for t in rows if t["f"] > 0], [t for t in rows if t["f"] < 0]
        out += [pos[int(0.1 * (len(pos) - 1))], pos[int(0.9 * (len(pos) - 1))], neg[int(0.5 * (len(neg) - 1))]]
    return out


# ---------------------------------------------------------------------------------------------------------------
# the comparison
# ---------------------------------------------------------------------------------------------------------------
def compare(cert, S17, S15):
    """per component c: d = |cert - S17|, tau = |S17 - S15| (the series truncation estimate), allowed = tau + FLOOR |S17|, r = d / allowed."""
    rows = []
    comps = (0,) if MUT == "cmp-F-only" else (0, 1, 2)
    for c in comps:
        d = abs(cert[c] - S17[c])
        tau = abs(S17[c] - S15[c])
        allowed = tau + FLOOR * abs(S17[c])
        rows.append(dict(d=d, tau=tau, allowed=allowed, r=d / allowed))
    return rows


def ser_c(C):
    return C + 1 if MUT == "shift-C" else C


def process_pair(t, extra200=True, log=None):
    """certified germ of the pair and its comparison with the series at each scanned start; returns a dict (json-ready)."""
    f, C, eta0 = t["f"], t["C"], t["etaR"]
    sg = -1 if f < 0 else 1
    fa, Ca = abs(f), sg * C
    log = log if log is not None else IntLog()
    t0 = time.time()
    arm(CAP)
    try:
        return _process_pair(t, extra200, log, t0, f, C, eta0, sg, fa, Ca)
    finally:
        arm(0)


def _process_pair(t, extra200, log, t0, f, C, eta0, sg, fa, Ca):
    g = germ(fa, Ca, eta0, log)
    Ls = list(t["Ls"])
    inward200 = extra200 and eta0 > 200 and 200 not in Ls
    want = Ls + ([200] if inward200 else [])
    st, log = sweep(g["G0"], g["zeta0"], eta0, Ls, log)
    err = None
    eta_stop = None
    if inward200:
        arm(min(CAP200, max(CAP - (time.time() - t0), 1)))
        try:   # the continuation below eta_R is not certified and may leave the regular region
            st2, log = sweep(g["G0"], g["zeta0"], eta0, [200], log)
            st.update(st2)
        except Exception as e:
            err = f"{type(e).__name__}: {e}"
            if isinstance(e, ContinuationStop):
                eta_stop = float(mp.mpf(eta0) * mp.exp(e.t))
        arm(max(CAP - (time.time() - t0), 1))
    out = dict(fi=float(f), C=str(C), etaR=eta0, germ_iters=g["iters"], resG=float(g["resG"]), resc=float(g["resc"]), steps=log.steps, evals=log.evals,
               rejected=log.rejected, secs=round(time.time() - t0, 2), points=[], inward_error=err, inward_eta_stop=eta_stop)
    for L in want:
        if L not in st:
            continue
        cert = [sg * x for x in st[L]]
        if MUT == "mirror-sign":
            cert = [x for x in st[L]]
        S17, S15 = ser_state(f, ser_c(C), L), ser_state(f, ser_c(C), L, 15)
        cmpr = compare(cert, S17, S15)
        out["points"].append(dict(L=L, cls=("at200" if L == 200 and inward200 else klass(eta0, L)),
                                  r=[float(x["r"]) for x in cmpr], d=[float(x["d"] / abs(S17[i])) for i, x in enumerate(cmpr)],
                                  tau=[float(x["tau"] / abs(S17[i])) for i, x in enumerate(cmpr)],
                                  nser=float(n_resid(*S17, L)), ncert=float(n_resid(*cert, L)),
                                  dC=float(abs(cert[0] - S17[0]) * mp.mpf(L) ** 4)))
    return out


# ---------------------------------------------------------------------------------------------------------------
# checks that need no pair run
# ---------------------------------------------------------------------------------------------------------------
def c_port():
    worst = mp.mpf(0)
    for G, sg, y in [(1.0, 1 / 45 ** 2, 4.2), (0.5, 1 / 60 ** 2, 3.8), (2.0, 1e-4, 4.0), (0.1, 1e-6, 4.01), (8.0, 1e-5, 4.001), (0.25, 1e-8, 3.99)]:
        _, eh = cp.huge_state(G, sg, y)
        e, _ = e_solve(mp.mpf(G), mp.mpf(sg), mp.mpf(y))
        worst = max(worst, abs(mp.mpf(y) ** 2 * e - eh) / abs(eh))
    check("port", worst <= 1e-12, f"e-hat of the mpmath port against conical_params.huge_state (float64) at 6 states: worst relative difference {mp.nstr(worst, 3)} (bar 1e-12)")


def c_phi_f64():
    worst = [mp.mpf(0), mp.mpf(0)]
    for G0, z0, e0 in [(1.0, 0.2, 45.0), (0.5, -0.2, 60.0), (2.0, 0.05, 120.0)]:
        Gi, c, _ = phi_mp(mp.mpf(G0), mp.mpf(z0), e0)
        gf, cf, _, _ = cp.phi("real", G0, z0, e0)
        worst[0] = max(worst[0], abs(Gi - gf) / gf)
        worst[1] = max(worst[1], abs(c - cf) / (1 + abs(cf)))
    check("phi_f64", worst[0] <= 1e-12 and worst[1] <= 1e-9,
          f"Phi of the mpmath integrator against conical_params.phi (float64) at 3 data: G_inf {mp.nstr(worst[0], 3)} (bar 1e-12), c {mp.nstr(worst[1], 3)} (bar 1e-9; float64's tail)")


def c_state_def():
    worst = mp.mpf(0)
    for G, zeta, eta in [(1.0, 0.2, 45), (0.5, -0.2, 60), (2.0, 0.05, 120), (0.3, 0.1, 5000)]:
        S = state_from(mp.mpf(G), mp.mpf(zeta), eta)
        worst = max(worst, n_resid(S[0], S[1], S[2], eta))
    check("state_def", worst <= 1e-30, f"N(F, F', F''; eta) of the state built from (G, zeta, eta) at 4 data: worst |N| / sum |terms| {mp.nstr(worst, 3)} (bar 1e-30)")


def c_series_odd():
    worst = mp.mpf(0)
    for f, C in [(Fr(1, 4), Fr(-3000)), (Fr(3, 2), Fr(7, 3)), (Fr(8), Fr(-3000))]:
        for L in (200, 3200):
            a = ser_state(f, ser_c(C), L)
            b = ser_state(-f, -C, L)
            worst = max(worst, max(abs(a[i] + b[i]) / abs(a[i]) for i in range(3)))
    check("series_odd", worst <= 1e-38, f"series at (F, C) and (-F, -C): sum / value, 3 pairs x 2 L: worst {mp.nstr(worst, 3)} (bar 1e-38)")


def c_records(tab, U):
    """the stored residuals and starts of the scans against the recomputed ones (series_on_N, start_rule) and #167's start counts."""
    bad_n = bad_r = n_n = n_r = n_extra = 0
    worst = mp.mpf(0)
    ex = []
    for t in tab:
        f, C = t["f"], t["C"]
        for r in U[t["key"]]:
            L = r["L"]
            mine = n_resid(*ser_state(f, C, L), L)
            if r["resid"] is not None:
                n_n += 1
                ok = abs(mine / r["resid"] - 1) <= 1e-3 if r["resid"] >= 1e-26 else mine <= 1e-20
                if r["resid"] >= 1e-26:
                    worst = max(worst, abs(mine / r["resid"] - 1))
                if not ok:
                    bad_n += 1
                    ex.append((float(f), float(C), L, r["resid"], float(mine)))
            if r["resids"]:
                for k, rr in enumerate(r["resids"]):
                    n_n += 1
                    m = n_resid(*ser_state(f, C, LADDER[k]), LADDER[k])
                    ok = abs(m / rr - 1) <= 1e-3 if rr >= 1e-26 else m <= 1e-20
                    if rr >= 1e-26:
                        worst = max(worst, abs(m / rr - 1))
                    if not ok:
                        bad_n += 1
                        ex.append((float(f), float(C), LADDER[k], rr, float(m)))
            n_r += 1
            rung = start_rung(f, C)
            want = LADDER[len(r["resids"]) - 1] if r["resids"] else L   # a record with resids ends at the first rung under the bar
            if r["resids"] and L != want:
                n_extra += 1
            if rung != want or L < want:
                bad_r += 1
                ex.append(("rung", float(f), float(C), L, want, rung))
    check("series_on_N", bad_n == 0, f"{n_n} stored |N|/sum|terms| of the scans (at the start and at each rung) against the recomputed one, mpmath: {bad_n} differ "
          f"(bar: relative 1e-3 where the stored value is >= 1e-26, else <= 1e-20); worst relative difference {mp.nstr(worst, 3)}; {ex[:3] if bad_n else ''}")
    check("start_rule", bad_r == 0, f"smallest rung of 200 4^k with |N|/sum|terms| <= 1e-20 against the stored start (the last rung of the stored residual list where there is one), "
          f"{n_r} records: {bad_r} differ {ex[:3] if bad_r else ''}; {n_extra} records start above that rung (runs with --lk extra rungs)")


def c_grid167(tab):
    keys = {(t["key"][0], t["key"][1] + t["key"][2]): t for t in tab}
    miss, cnt = 0, {}
    for f in GRID167_F:
        for c in GRID167_C:
            t = keys.get((float(f), float(c)))
            if t is None:
                miss += 1
                continue
            L = start_rung(t["f"], t["C"])
            cnt[L] = cnt.get(L, 0) + 1
    want = {200: 115, 800: 58, 3200: 14}
    check("grid167", miss == 0 and cnt == want, f"#167's 187 grid points: {187 - miss} in the scans' dumps; recomputed starts {dict(sorted(cnt.items()))}, #167 logged {want}")


def c_stall_guard():
    """planted pole: y' = y^2, y(0) = 1 has y = 1/(1 - t); integrating to t = 2 must stop with ContinuationStop near t = 1, not hang."""
    mp.mp.dps = DPS
    f = lambda t, y: [y[0] * y[0]]
    stop = None
    t0 = time.time()
    arm(8)
    try:
        integrate(f, 0, [mp.mpf(1)], 2, GBS_TOL)
        what = "returned without stopping"
    except ContinuationStop as e:
        stop, what = e.t, f"ContinuationStop at t = {mp.nstr(e.t, 12)}"
    except PairTimeout:
        what = "still running after 8 s (no guard)"
    finally:
        arm(0)
    check("stall_guard", stop is not None and abs(stop - 1) < 1e-6,
          f"y' = y^2, y(0) = 1, pole at t = 1, integrated to t = 2 with the controller of Phi: {what} in {time.time() - t0:.1f} s (bar: stops with |t - 1| < 1e-6 within 8 s)")


def c_cap_timer():
    """the wall cap: arm(1) must interrupt a 4 s busy loop after about 1 s with PairTimeout."""
    t0 = time.time()
    hit = False
    arm(1)
    try:
        while time.time() - t0 < 4:
            pass
    except PairTimeout:
        hit = True
    finally:
        arm(0)
    dt = time.time() - t0
    check("cap_timer", hit and 0.9 <= dt <= 2.0, f"arm(1) around a 4 s busy loop: {'PairTimeout' if hit else 'no interruption'} after {dt:.2f} s (bar: PairTimeout between 0.9 and 2 s)")


def c_planted_noise(tab):
    """the comparison on a state with a known offset: S = cert + s allowed in one component; r must come out s, and the verdict follow."""
    t = [x for x in tab if klass(x["etaR"], x["Ls"][0]) == "planted" and x["f"] > 0][0]
    f, C, eta0 = t["f"], t["C"], t["etaR"]
    g = germ(f, C, eta0)
    L = 200
    st, _ = sweep(g["G0"], g["zeta0"], eta0, [L])
    cert = st[L]
    S15 = [x * (1 + mp.mpf(10) ** -10) for x in cert]
    tau = [abs(x - y) for x, y in zip(cert, S15)]
    bad = []
    for s in (mp.mpf("0.5"), mp.mpf(2)):
        for c in range(3):
            S = list(cert)
            S[c] = cert[c] + s * (abs(cert[c] - S15[c]) + FLOOR * abs(cert[c]))
            rows = compare(cert, S, [S[i] - (cert[i] - S15[i]) for i in range(3)])
            if len(rows) <= c:
                bad.append((float(s), c, "component not compared"))
                continue
            if abs(rows[c]["r"] / s - 1) > 1e-3 or (rows[c]["r"] <= 1) != (s < 1):
                bad.append((float(s), c, mp.nstr(rows[c]["r"], 5)))
    check("planted_noise", not bad, f"offsets 0.5 and 2 times the allowed difference in each of F, F', F'' of the certified state of (F {float(f)}, C {float(C)}), "
          f"same compare(): r equals the offset to 1e-3 and the verdict follows (pass below 1, fail above): {len(bad)} of 6 wrong {bad}")


def c_prec(sample):
    worst = mp.mpf(0)
    for t in sample[:3]:
        f, C, eta0 = abs(t["f"]), (-1 if t["f"] < 0 else 1) * t["C"], t["etaR"]
        L = max(200, int(eta0)) * 4
        res = []
        for d in (DPS0, DPS0 + 8):
            set_dps(d)
            g = germ(f, C, eta0)
            res.append(sweep(g["G0"], g["zeta0"], eta0, [L])[0])
        set_dps(DPS0)
        a, b = res
        worst = max(worst, max(abs(a[L][i] - b[L][i]) / abs(b[L][i]) for i in range(3)))
    check("prec", worst <= 1e-28, f"certified (F, F', F'') of 3 sample pairs at {DPS0} and {DPS0 + 8} digits: worst relative difference {mp.nstr(worst, 3)} (bar 1e-28)")


def c_indep(sample):
    """F of the germ by conical_params.direct_run (float64 RK4 on the cubic N = 0, no reduced variables) against the reduced-system value."""
    worst = mp.mpf(0)
    n = 0
    for t in sample:
        if t["f"] < 0:
            continue
        eta0 = t["etaR"]
        g = germ(t["f"], t["C"], eta0)
        L = max(200, eta0) * (2 if eta0 >= 200 else 1)
        L = min(L, eta0 * 20)
        st, _ = sweep(g["G0"], g["zeta0"], eta0, [L])
        Fd, _ = cp.direct_run(float(g["G0"]), float(g["zeta0"]), float(eta0), float(L))
        worst = max(worst, abs(mp.mpf(Fd) - st[L][0]) / abs(st[L][0]))
        n += 1
    check("indep", worst <= 1e-11, f"F(L) of the germ by direct float64 RK4 on N = 0 (conical_params.direct_run, h = 1e-3) against the reduced system, {n} sample pairs: worst relative difference {mp.nstr(worst, 3)} (bar 1e-11)")


# ---------------------------------------------------------------------------------------------------------------
# checks on the pair runs
# ---------------------------------------------------------------------------------------------------------------
def summarize(rows, cls):
    pts = [(r, p) for r in rows for p in r["points"] if p["cls"] == cls]
    if not pts:
        return 0, [0, 0, 0], [0, 0, 0], [], [0, 0, 0]
    mx = [max(p["r"][c] for _, p in pts if len(p["r"]) > c) if any(len(p["r"]) > c for _, p in pts) else float("nan") for c in range(3)]
    over = [sum(1 for _, p in pts if len(p["r"]) > c and p["r"][c] > 1) for c in range(3)]
    worst = sorted(pts, key=lambda rp: -max(rp[1]["r"]))[:3]
    mxd = [max(p["d"][c] for _, p in pts if len(p["d"]) > c) if any(len(p["d"]) > c for _, p in pts) else float("nan") for c in range(3)]
    return len(pts), mx, over, [(rp[0]["fi"], rp[0]["C"], rp[1]["L"], round(max(rp[1]["r"]), 4)) for rp in worst], mxd


def c_pairs(rows):
    bad = [r for r in rows if abs(r["resG"]) > 1e-30 or abs(r["resc"]) > 1e-30]
    check("germ_resid", rows and not bad, f"{len(rows)} germs: Phi(germ) = (F_inf, c*) with relative residuals G {max((abs(r['resG']) for r in rows), default=0):.1e}, "
          f"c {max((abs(r['resc']) for r in rows), default=0):.1e} (bar 1e-30)")
    for cls, name in (("planted", "planted_pairs"), ("scan", "scan_starts"), ("outside", "outside")):
        n, mx, over, worst, mxd = summarize(rows, cls)
        if n == 0 and cls == "outside":
            print("[----] outside: no point of the run lies below its pair's eta_R")
            continue
        what = {"planted": "pairs with eta_R <= 200 (the scan's start inside the certified region by the issue's own reckoning)",
                "scan": "pairs with eta_R > 200 and the scan's start L >= eta_R", "outside": "pairs with eta_R > L, the start below the certified region (cert continued inward)"}[cls]
        check(name, n > 0 and all(o == 0 for o in over),
              f"{what}: {n} (pair, start) points, ratio r = |cert - series| / (|S17 - S15| + 1e-30 |S|) per component F, F', F'': max r {[round(x, 4) for x in mx]}; "
              f"points with r > 1: {over}; largest {worst}; max relative |cert - series| {['%.1e' % x for x in mxd]}")


def report_at200(rows):
    pts = [(r, p) for r in rows for p in r["points"] if p["cls"] == "at200"]
    bad = [r for r in rows if r.get("inward_error")]
    print(f"  at 200 (descriptive, no bar): {len(pts)} pairs with eta_R > 200 and every scan start above 200, certified state continued inward to 200 "
          f"(below eta_R, not certified); {len(bad)} inward continuations did not reach 200")
    for kind, sel in (("the reduced continuation stops (ContinuationStop)", lambda r: r["inward_error"].startswith("ContinuationStop")),
                      ("wall cap of the continuation", lambda r: r["inward_error"].startswith("PairTimeout")),
                      ("other error", lambda r: not r["inward_error"].startswith(("ContinuationStop", "PairTimeout")))):
        sub = [r for r in bad if sel(r)]
        if not sub:
            continue
        for pc in ("scan", "outside"):
            ss = [r for r in sub if (any(p["cls"] == "outside" for p in r["points"]) == (pc == "outside"))]
            if not ss:
                continue
            et = sorted(r["inward_eta_stop"] for r in ss if r.get("inward_eta_stop") is not None)
            rng = f"; eta* (where the reduced continuation stops) min {et[0]:.1f}, median {et[len(et) // 2]:.1f}, max {et[-1]:.1f}" if et else ""
            print(f"    {kind}, pair class {pc}: {len(ss)} pairs, F > 0: {sum(1 for r in ss if r['fi'] > 0)}, F < 0: {sum(1 for r in ss if r['fi'] < 0)}{rng}")
    ok = [p for _, p in pts if p["nser"] <= 1e-20]
    print(f"    series |N|/sum|terms| at 200 <= 1e-20: {len(ok)} of {len(pts)}; those with max r > 1: {sum(1 for p in ok if max(p['r']) > 1)}")
    big = [p for _, p in pts if p["nser"] > 1e-20]
    if big:
        print(f"    series at 200 not within 1e-20 of N = 0: {len(big)}; cert-vs-series relative difference in F: min {min(p['d'][0] for p in big):.2e}, "
              f"median {sorted(p['d'][0] for p in big)[len(big) // 2]:.2e}, max {max(p['d'][0] for p in big):.2e}")


def c_dC(rows):
    pts = [p for r in rows for p in r["points"] if p["cls"] in ("planted", "scan", "outside")]
    print(f"  the difference in F as an equivalent shift of C (|dF| L^4, absolute): max {max(p['dC'] for p in pts):.2e}, median {sorted(p['dC'] for p in pts)[len(pts) // 2]:.2e} over {len(pts)} points")


# ---------------------------------------------------------------------------------------------------------------
# controls
# ---------------------------------------------------------------------------------------------------------------
# Declared targets are the checks that fail in the development runs (raw dev_ctl_*.log), which also fix what a failure
# through an exception (the germ does not converge, so a pair or a check raises) counts as: the same failed check.
MUTATIONS = {
    "port-km": ("the sign of km in the mpmath port",
                ["port", "phi_f64", "state_def", "prec", "indep", "coverage", "planted_pairs", "scan_starts"]),
    "phi-z": ("z_0 = zeta_0 eta_0 instead of zeta_0 eta_0^2 in Phi",
              ["phi_f64", "planted_noise", "prec", "indep", "coverage", "germ_resid", "planted_pairs", "scan_starts"]),
    "q-sign": ("q = +x p^2 instead of -x p^2 in the state", ["state_def", "planted_pairs", "scan_starts"]),
    "start-bar": ("start rule bar 1e-10 instead of 1e-20", ["start_rule", "grid167"]),
    "ser-k13": ("series through eta^-13 in place of 17",
                ["series_on_N", "start_rule", "grid167", "planted_pairs", "scan_starts"]),
    "shift-C": ("C + 1 in the series of the comparison", ["series_odd", "planted_pairs", "scan_starts"]),
    "mirror-sign": ("the certified state of F < 0 pairs not negated", ["planted_pairs", "scan_starts"]),
    "cmp-F-only": ("compare() looks at F only", ["planted_noise"]),
    "prec-low": ("integration to infinity stopped at sigma = 1e-12", ["prec", "planted_pairs", "scan_starts"]),
    "no-guard": ("no floor on an accepted step in integrate()", ["stall_guard"]),
    "no-cap": ("arm() does nothing: no wall cap", ["cap_timer"]),
}


def run_controls(declared=None):
    declared = declared or {k: v[1] for k, v in MUTATIONS.items()}
    hit = 0
    for name in MUTATIONS:
        t0 = time.time()
        cmd = [sys.executable, os.path.abspath(__file__), f"--mutate={name}", "--sample", "--no-controls"]
        env = dict(os.environ, OMP_NUM_THREADS="1")
        pr = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True, env=env)
        failed = [ln.split("]")[1].split(":")[0].strip() for ln in pr.stdout.splitlines() if ln.startswith("[FAIL]")]
        crashed = pr.returncode not in (0, 1)
        ok = sorted(failed) == sorted(declared[name]) and not crashed
        hit += ok
        print(f"[{'PASS' if ok else 'FAIL'}] control {name} ({MUTATIONS[name][0]}): fires {sorted(failed)}, declared {sorted(declared[name])}"
              f"{', CRASHED rc ' + str(pr.returncode) if crashed else ''}  ({time.time() - t0:.0f} s)", flush=True)
        if crashed:
            print("    " + pr.stderr.strip().splitlines()[-1][:300] if pr.stderr.strip() else "    (no stderr)")
        RESULTS.append((f"control_{name}", ok))
    print(f"controls: {hit} of {len(MUTATIONS)} fire on the declared targets only")


# ---------------------------------------------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------------------------------------------
def guard(names, fn, *a):
    """run a check; an exception is a failed check under each of its names."""
    try:
        fn(*a)
    except Exception as e:
        for nm in names.split(","):
            check(nm, False, f"raised {type(e).__name__}: {str(e)[:160]}")


def library_checks(tab, U, sample, full):
    sub = tab if full else (sample + tab[::56])
    for names, fn, args in [("port", c_port, ()), ("phi_f64", c_phi_f64, ()), ("state_def", c_state_def, ()), ("series_odd", c_series_odd, ()),
                            ("series_on_N,start_rule", c_records, (sub, U)), ("grid167", c_grid167, (tab,)), ("planted_noise", c_planted_noise, (tab,)),
                            ("prec", c_prec, (sample,)), ("indep", c_indep, (sample,)), ("stall_guard", c_stall_guard, ()), ("cap_timer", c_cap_timer, ())]:
        if any(wanted(n) for n in names.split(",")):
            guard(names, fn, *args)


def main():
    set_dps(DPS0)
    t0 = time.time()
    U = load_universe()
    tab = universe_table(U)
    print(f"universe: {len(tab)} pairs, {sum(len(t['Ls']) for t in tab)} (pair, start) points; eta_R > 200 for {sum(1 for t in tab if t['etaR'] > 200)} pairs; "
          f"sha256 of the series table {hashlib.sha256(open(os.path.join(HERE, 'conical_global', 'target', 'series_k17.pkl'), 'rb').read()).hexdigest()}  ({time.time() - t0:.0f} s)", flush=True)
    sample = sample_pairs(tab)
    outdir = os.path.expanduser(OPTS.get("out", "~/Source/negative-mass-raw/I417-rpi5/results"))
    if "run" in OPTS:
        i, n = (int(x) for x in OPTS["run"].split("/"))
        os.makedirs(outdir, exist_ok=True)
        fn = os.path.join(outdir, f"pairs_{i}of{n}.jsonl")
        done = set()
        if os.path.exists(fn):
            done = {(json.loads(ln)["fi"], json.loads(ln)["C"]) for ln in open(fn) if ln.startswith("{")}
        todo = [t for k, t in enumerate(tab) if k % n == i and (float(t["f"]), str(t["C"])) not in done]
        lim = int(OPTS.get("limit", 0))
        todo = todo[:lim] if lim else todo
        print(f"run {i}/{n}: {len(todo)} pairs to do, {len(done)} done, output {fn}", flush=True)
        for k, t in enumerate(todo):
            try:
                r = process_pair(t)
            except Exception as e:
                r = dict(fi=float(t["f"]), C=str(t["C"]), etaR=t["etaR"], error=f"{type(e).__name__}: {e}", points=[], resG=1.0, resc=1.0)
            with open(fn, "a") as fh:
                fh.write(json.dumps(r) + "\n")
            if k % 20 == 0:
                print(f"  {k + 1}/{len(todo)} F {r['fi']} C {r['C']} eta_R {r['etaR']} {r.get('secs')} s  (load {os.getloadavg()[0]:.2f})", flush=True)
        print(f"run {i}/{n} done, {time.time() - t0:.0f} s")
        return 0
    full = "sample" not in OPTS
    library_checks(tab, U, sample, full)
    rows = []
    if full:
        for fn in sorted(glob.glob(os.path.join(outdir, "pairs_*of*.jsonl"))):
            rows += [json.loads(ln) for ln in open(fn) if ln.startswith("{")]
        want_n = len(tab)
    else:
        for t in sample:
            try:
                rows.append(process_pair(t))
            except Exception as e:
                rows.append(dict(fi=float(t["f"]), C=str(t["C"]), etaR=t["etaR"], error=f"{type(e).__name__}: {str(e)[:120]}", points=[], resG=1.0, resc=1.0))
        want_n = len(sample)
    errs = [r for r in rows if r.get("error")]
    check("coverage", len(rows) == want_n and not errs, f"{len(rows)} of {want_n} pairs have a result, {len(errs)} raised {[(r['fi'], r['C'], r['error'][:80]) for r in errs[:3]]}")
    rows = [r for r in rows if not r.get("error")]
    c_pairs(rows)
    if full:
        report_at200(rows)
        c_dC(rows)
    if full and "no-controls" not in OPTS:
        run_controls()
    nfail = sum(1 for _, ok in RESULTS if not ok)
    print(f"{len(RESULTS) - nfail} of {len(RESULTS)} checks pass  ({time.time() - t0:.0f} s)")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
